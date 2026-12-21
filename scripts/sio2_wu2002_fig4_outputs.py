"""Output files of scripts/sio2-wu2002-fig4-extract.py: the digitized symbols as
CSV and the axis calibration of both panels as JSON.

The calibration file sits beside the CSV as `<stem>.calib.json`, where `<stem>` is
the CSV file name without its `.csv` suffix (any letter case); a name without that
suffix keeps it whole (`fig4` -> `fig4.calib.json`, `fig4.dat` ->
`fig4.dat.calib.json`). Only the file name is inspected, so a directory called
`run.csv` stays as it is. The two paths never name the same file, where an earlier
`out_csv.replace(".csv", ".calib.json")` returned the CSV path itself for `fig4.CSV`
and `fig4` and let the calibration overwrite the measured data (#807).

Standard library only, so the regression in scripts/tests/ runs without numpy,
Pillow or the source PDF.
"""

import csv
import json
import os

CALIB_SUFFIX = ".calib.json"


def output_paths(out_csv):
    """`(csv_path, calib_path)` for a requested CSV path."""
    directory, name = os.path.split(out_csv)
    stem, suffix = os.path.splitext(name)
    if suffix.lower() != ".csv":
        stem = name
    return out_csv, os.path.join(directory, stem + CALIB_SUFFIX)


def write_outputs(out_csv, rows, calib):
    """Write `rows` (one dict per symbol) to the CSV and `calib` to the JSON beside it.

    Returns the calibration path.
    """
    csv_path, calib_path = output_paths(out_csv)
    with open(csv_path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        for r in rows:
            record = {
                k: (f"{v:.4f}" if isinstance(v, float) else v) for k, v in r.items()
            }
            record["area_cm2"] = f"{r['area_cm2']:.1e}"
            w.writerow(record)
    with open(calib_path, "w") as fh:
        json.dump(calib, fh, indent=1)
    return calib_path
