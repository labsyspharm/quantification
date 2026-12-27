import sys
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

import numpy as np
import pandas as pd
import tifffile

from mcquant.cli import main
from mcquant.SingleCellDataExtraction import MaskIDs


class MorphologyTests(unittest.TestCase):
    def setUp(self):
        self.mask = np.zeros((9, 12), dtype=np.int32)
        self.mask[:2, 1:3] = -1
        self.mask[1:4, 4:9] = 7
        self.mask[6:8, 1:3] = 7  # Disconnected pixels belong to the same cell.
        self.mask[4:8, 8:11] = 2
        self.pixels = np.arange(216, dtype=np.uint16).reshape(2, 9, 12)

    def quantify(self, *options):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            tifffile.imwrite(root / "cells.tif", self.mask)
            tifffile.imwrite(root / "slide.tif", self.pixels, photometric="minisblack")
            (root / "markers.csv").write_text("marker_name\nDNA\nCD3\n")
            args = ["mcquant", "--image", str(root / "slide.tif"), "--output", tmp,
                    "--masks", str(root / "cells.tif"),
                    "--channel_names", str(root / "markers.csv"), *options]
            with patch.object(sys, "argv", args):
                main()
            return pd.read_csv(root / "slide_cells.csv", float_precision="round_trip")

    def test_basic_matches_default_and_full(self):
        default = self.quantify()
        pd.testing.assert_frame_equal(default, self.quantify("--morphology", "full"),
                                      check_exact=True)
        basic_columns = ["CellID", "DNA", "CD3", "X_centroid", "Y_centroid", "Area"]
        self.assertEqual(list(default), basic_columns + [
            "MajorAxisLength", "MinorAxisLength", "Eccentricity", "Solidity", "Extent",
            "Orientation",
        ])
        with patch("mcquant._morphology._BLOCK_PIXELS", 24):
            basic = self.quantify("--morphology", "basic")
        self.assertEqual(basic["CellID"].tolist(), [2, 7])
        pd.testing.assert_frame_equal(basic, default[basic_columns], check_exact=True)

    def test_custom_metrics_with_sparse_ids(self):
        options = ("--intensity_props", "intensity_median", "--mask_props", "perimeter")
        full = self.quantify(*options)
        self.mask[self.mask == 7] = 2_000_000_000
        basic = self.quantify("--morphology", "basic", *options, "extent", "axis_minor_length")
        expected = full.drop(columns=["MajorAxisLength", "Eccentricity", "Solidity", "Orientation"])
        expected["CellID"] = [2, 2_000_000_000]
        pd.testing.assert_frame_equal(basic, expected, check_exact=True)

    def test_empty_mask(self):
        self.mask.fill(0)
        basic = self.quantify("--morphology", "basic")
        self.assertTrue(basic.empty)
        self.assertEqual(list(basic), ["CellID", "DNA", "CD3", "X_centroid", "Y_centroid", "Area"])

    def test_invalid_morphology(self):
        with self.assertRaisesRegex(ValueError, "morphology"):
            MaskIDs(self.mask, morphology="invalid")
        with self.assertRaises(SystemExit) as error:
            self.quantify("--morphology", "invalid")
        self.assertEqual(error.exception.code, 2)
