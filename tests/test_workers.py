import contextlib
import io
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

import numpy as np
import pandas as pd
import tifffile

from mcquant.ParseInput import ParseInputDataExtract
from mcquant.SingleCellDataExtraction import MaskIDs, MaskZstack


class WorkerTests(unittest.TestCase):
    def test_worker_count(self):
        args = ["mcquant", "--image", "image.tif", "--masks", "mask.tif",
                "--channel_names", "markers.csv", "--output", "."]
        with patch.object(sys, "argv", args), contextlib.redirect_stdout(io.StringIO()):
            self.assertEqual(ParseInputDataExtract()["workers"], 1)
        for value in ("0", "-1", "1.5"):
            with self.subTest(value=value), patch.object(sys, "argv", args + ["--workers", value]):
                with contextlib.redirect_stderr(io.StringIO()), self.assertRaises(SystemExit) as err:
                    ParseInputDataExtract()
                self.assertEqual(err.exception.code, 2)

    def test_cli_parallel_matches_serial_csv(self):
        # Gapped labels in reverse spatial order, enough cells for multiple batches.
        y, x = np.indices((125, 125))
        labels = 2 * (625 - 25 * (y // 5) - x // 5)
        mask = np.where((y % 5 < 3) & (x % 5 < 4), labels, -1).astype(np.int32)
        # A disconnected fragment puts other cells inside label 2's bounding box.
        mask[4, 4] = 2
        image = np.stack((x + 3 * y, 5 * x + y)).astype(np.uint16)
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            tifffile.imwrite(root / "slide.ome.tif", image, photometric="minisblack",
                             metadata={"axes": "CYX"})
            tifffile.imwrite(root / "cells.tif", mask)
            tifffile.imwrite(root / "compressed.tif", mask, compression="deflate")
            tifffile.imwrite(root / "empty.tif", np.zeros_like(mask))
            (root / "markers.csv").write_text("marker_name\nDNA\nCD3\n")
            for workers in ("1", "2"):
                out = root / workers
                out.mkdir()
                subprocess.run([
                    sys.executable, "-m", "mcquant.cli", "--image", root / "slide.ome.tif",
                    "--masks", root / "cells.tif", root / "compressed.tif", root / "empty.tif",
                    "--channel_names", root / "markers.csv", "--output", out,
                    "--workers", workers, "--intensity_props", "intensity_sum",
                ], check=True, cwd=Path(__file__).resolve().parents[1], timeout=120)
            for name in ("slide_cells.csv", "slide_compressed.csv", "slide_empty.csv"):
                self.assertEqual((root / "1" / name).read_bytes(), (root / "2" / name).read_bytes())
            self.assertTrue(pd.read_csv(out / "slide_empty.csv").empty)
            cells = pd.read_csv(out / "slide_cells.csv")
            np.testing.assert_array_equal(cells.CellID, np.arange(2, 1251, 2))
            self.assertEqual(cells.Area[0], 13)
            self.assertEqual(cells.CD3_intensity_sum[0], image[1][mask == 2].sum())
            self.assertAlmostEqual(cells.X_centroid[0], x[mask == 2].mean())

    def test_noncontiguous_view_and_custom_properties(self):
        mask = np.array([[5, 5, 0, -1], [0, 5, 0, 7], [0, 0, 0, 7]], dtype=np.int32).T
        serial = MaskIDs(mask)
        parallel = MaskIDs(mask, workers=2)
        for key, values in serial.items():
            np.testing.assert_array_equal(parallel[key], values)
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "image.tif"
            tifffile.imwrite(path, np.arange(mask.size, dtype=np.uint16).reshape(mask.shape))
            args = ({"cells": mask}, path, ["DNA"])
            kwargs = dict(mask_props=["perimeter"],
                          intensity_props=["intensity_mean", "intensity_median"])
            expected = MaskZstack(*args, **kwargs)["cells"]
            actual = MaskZstack(*args, workers=2, **kwargs)["cells"]
            self.assertIn("perimeter", actual)
            self.assertIn("DNA_intensity_median", actual)
            pd.testing.assert_frame_equal(actual, expected, check_exact=True)
