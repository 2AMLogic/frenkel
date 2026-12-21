"""Regression for the two output files of scripts/sio2-wu2002-fig4-extract.py (#807).

The extractor writes the digitized symbols to a CSV and the axis calibration of
both panels to a JSON file whose path is derived from the CSV path. That
derivation was `out_csv.replace(".csv", ".calib.json")`, which is the CSV path
itself for `fig4.CSV` and for a name without a `.csv` suffix, so the calibration
silently replaced the measured data. Each test writes one synthetic row and a
synthetic calibration through the extractor's writer and reads both files back.
No source PDF, numpy or Pillow is needed.

Usage: python3 scripts/tests/test_sio2_wu2002_fig4_outputs.py
"""

import csv
import json
import os
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import sio2_wu2002_fig4_outputs as fig4_outputs

ROW = {
    "panel": "a",
    "shape": "open_square",
    "area_cm2": 1e-8,
    "x": 700.25,
    "y": 512.5,
    "V": 4.1234,
    "log10T63": 1.23456,
    "corner_ur": 0.03,
    "corner_ll": 0.07,
    "w": 23,
    "h": 23,
    "white_frac": 0.96,
    "nseed": 1,
}
CSV_ROW = {
    "panel": "a",
    "shape": "open_square",
    "area_cm2": "1.0e-08",
    "x": "700.2500",
    "y": "512.5000",
    "V": "4.1234",
    "log10T63": "1.2346",
    "corner_ur": "0.0300",
    "corner_ll": "0.0700",
    "w": "23",
    "h": "23",
    "white_frac": "0.9600",
    "nseed": "1",
}
CALIB = {
    "a": {
        "yticks": [39.5, 130.1],
        "xticks": [325.5],
        "ym": -0.01106,
        "yc": 10.43,
        "xm": 233.1,
        "xc": -473.9,
    }
}
OUTPUTS = (
    ("fig4.csv", "fig4.calib.json"),
    ("fig4.CSV", "fig4.calib.json"),
    ("fig4", "fig4.calib.json"),
    ("fig4.dat", "fig4.dat.calib.json"),
    ("out/fig4.Csv", "out/fig4.calib.json"),
    ("run.csv/fig4.csv", "run.csv/fig4.calib.json"),
    ("fig4.csv.csv", "fig4.csv.calib.json"),
)


class Fig4OutputsTest(unittest.TestCase):
    def write_and_read_back(self, out_csv):
        """Write to `<tmp>/<out_csv>`; return `(csv rows, calibration, files beside the CSV)`."""
        with tempfile.TemporaryDirectory() as tmp:
            csv_path = os.path.join(tmp, out_csv)
            os.makedirs(os.path.dirname(csv_path), exist_ok=True)
            with open(fig4_outputs.write_outputs(csv_path, [ROW], CALIB)) as fh:
                calib = json.load(fh)
            with open(csv_path, newline="") as fh:
                rows = list(csv.DictReader(fh))
            files = sorted(os.listdir(os.path.dirname(csv_path)))
        return rows, calib, files

    def test_calibration_path(self):
        for out_csv, calib_path in OUTPUTS:
            with self.subTest(out_csv=out_csv):
                self.assertEqual(
                    fig4_outputs.output_paths(out_csv), (out_csv, calib_path)
                )

    def test_both_files_survive_every_output_name(self):
        for out_csv, calib_path in OUTPUTS:
            with self.subTest(out_csv=out_csv):
                rows, calib, files = self.write_and_read_back(out_csv)
                self.assertEqual(
                    files,
                    sorted([os.path.basename(out_csv), os.path.basename(calib_path)]),
                )
                self.assertEqual(rows, [CSV_ROW])
                self.assertEqual(calib, CALIB)


if __name__ == "__main__":
    unittest.main()
