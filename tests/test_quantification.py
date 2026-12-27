import sys
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

import h5py
import numpy as np
import pandas as pd
import tifffile
from skimage.measure import regionprops_table

from mcquant.cli import main


class QuantificationTests(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)

    def quantify(self, image, markers, masks, *options):
        names = self.root / "markers.csv"
        names.write_text("marker_name\n" + "\n".join(markers) + "\n")
        paths = []
        for name, mask in masks.items():
            path = self.root / f"{name}.tif"
            tifffile.imwrite(path, mask)
            paths.append(str(path))
        with TemporaryDirectory(dir=self.root) as output:
            args = ["mcquant", "--image", str(image), "--channel_names", str(names),
                    "--output", output, "--masks", *paths, *options]
            with patch.object(sys, "argv", args):
                main()
            return {
                name: pd.read_csv(Path(output) / f"slide_{name}.csv", float_precision="round_trip")
                for name in masks
            }

    def test_default_matches_regionprops(self):
        planes = np.random.default_rng(42).integers(65536, size=(2, 269, 271), dtype=np.uint16)
        planes[0] = 65535  # Sum over the full mask exceeds uint32.
        mask = np.zeros(planes.shape[1:], dtype=np.uint32)
        mask[12:20, 14:21] = 1001  # Spans four tiles.
        mask[22:25, 26:29] = 1001  # Same cell, disconnected component.
        mask[2:6, 3:9] = 2
        masks = {"cells": mask, "full": np.ones_like(mask), "empty": np.zeros_like(mask)}
        tiff = self.root / "slide.ome.tif"
        tifffile.imwrite(tiff, planes, photometric="minisblack", metadata={"axes": "CYX"},
                         tile=(16, 16), compression="deflate")
        hdf = self.root / "slide.h5"
        with h5py.File(hdf, "w") as f:
            f.create_dataset("image", data=planes.transpose(1, 2, 0)[None],
                             chunks=(1, 16, 16, 1))

        columns = ["CellID", "DNA_1", "DNA_2", "X_centroid", "Y_centroid", "Area",
                   "MajorAxisLength", "MinorAxisLength", "Eccentricity", "Solidity",
                   "Extent", "Orientation"]
        for image in (tiff, hdf):
            with self.subTest(image=image.name):
                with patch("mcquant._means._BLOCK_PIXELS", 4096):
                    tables = self.quantify(image, ["DNA", "DNA"], masks)
                self.assertEqual(list(tables["empty"]), columns)
                self.assertTrue(tables["empty"].empty)
                for name in ("cells", "full"):
                    ref = regionprops_table(
                        masks[name], planes.transpose(1, 2, 0),
                        properties=("label", "intensity_mean", "centroid", "area",
                                    "axis_major_length", "axis_minor_length", "eccentricity",
                                    "solidity", "extent", "orientation"),
                    )
                    # skimage reports centroids in Y, X order.
                    ref["centroid-0"], ref["centroid-1"] = ref["centroid-1"], ref["centroid-0"]
                    expected = pd.DataFrame(ref)
                    expected.columns = columns
                    pd.testing.assert_frame_equal(tables[name], expected, check_exact=True)

    def test_float_input_and_extra_mask_property(self):
        image = self.root / "slide.tif"
        pixels = np.arange(48, dtype=np.float32).reshape(6, 8) / 7
        mask = np.ones_like(pixels, dtype=np.uint16)
        mask[1:3, 5:] = 2
        tifffile.imwrite(image, pixels)
        table = self.quantify(image, ["CD3"], {"cells": mask}, "--mask_props", "perimeter")["cells"]
        ref = regionprops_table(mask, pixels, properties=("intensity_mean", "perimeter"))
        np.testing.assert_array_equal(table["CD3"], ref["intensity_mean"])
        np.testing.assert_array_equal(table["perimeter"], ref["perimeter"])

    def test_round_intensity_only(self):
        image = self.root / "slide.tif"
        mask = np.repeat(np.arange(1, 5, dtype=np.uint32).reshape(2, 2), 2, axis=1)
        values = np.array([[0, 1, 1, 2], [2, 3, 65535, 65535]], dtype=np.uint16)
        tifffile.imwrite(image, values)
        rounded = self.quantify(image, ["CD3"], {"cells": mask}, "--round-intensity")["cells"]
        self.assertEqual(rounded["CD3"].dtype.kind, "i")
        self.assertEqual(rounded["CD3"].tolist(), [0, 2, 2, 65535])

        signed = np.array([[-1, -2, -2, -3], [70000, 70001, 70001, 70002]], dtype=np.int32)
        tifffile.imwrite(image, signed)
        result = self.quantify(image, ["CD3"], {"cells": mask}, "--round-intensity",
                               "--intensity_props", "intensity_median")["cells"]
        self.assertEqual(result["CD3"].tolist(), [-2, -2, 70000, 70002])
        self.assertEqual(result["CD3_intensity_median"].tolist(), [-1.5, -2.5, 70000.5, 70001.5])
        self.assertEqual(result["X_centroid"].tolist(), [0.5, 2.5, 0.5, 2.5])

    def test_nonpositive_background_and_sparse_ids(self):
        image = self.root / "slide.tif"
        pixels = np.arange(35, dtype=np.int16).reshape(5, 7) - 15
        tifffile.imwrite(image, pixels, compression="deflate", rowsperstrip=2)
        mask = np.zeros_like(pixels, dtype=np.int32)
        mask[0] = -1
        mask[1:3] = 4
        mask[3:, :3] = 9
        sparse = mask.copy()
        sparse[mask == 9] = 2_000_000_000
        tables = self.quantify(image, ["CD8"], {"cells": mask, "sparse": sparse})
        for name, last_id in (("cells", 9), ("sparse", 2_000_000_000)):
            self.assertEqual(tables[name]["CellID"].tolist(), [4, last_id])
            self.assertEqual(tables[name]["CD8"].tolist(),
                             [pixels[mask == i].mean() for i in (4, 9)])

    def test_invalid_rounding_and_shape_mismatch(self):
        image = self.root / "slide.tif"
        mask = np.ones((3, 5), dtype=np.uint8)
        tifffile.imwrite(image, np.full(mask.shape, np.nan, dtype=np.float32))
        with self.assertRaisesRegex(ValueError, "finite"):
            self.quantify(image, ["CD3"], {"cells": mask}, "--round-intensity")
        tifffile.imwrite(image, mask.T)
        with self.assertRaisesRegex(ValueError, "matching dimensions"):
            self.quantify(image, ["CD3"], {"cells": mask})
