"""Extract SiO2 data for leakage report #360 with numpy and Pillow.

python3 scripts/conduction-sio2-extract.py fig4.png page764.png docs/validation

Use the native one-bit images from PDF page 4 in both cases, with no
resampling (e.g. pdfimages -f 4 -l 4 -png <pdf> out). Either polarity works.
  fig4.png: Takagi et al. 1999, doi:10.1109/16.740901, 812 x 784 image
  page764.png: Schuegraf and Hu 1994, doi:10.1109/16.285029, full page

Pixel (0,0) is at top left. Calibration marks and coarse search windows
were picked by hand on these images. Only numerical readings are exported.
"""

import csv
import sys
from pathlib import Path

import numpy as np
from PIL import Image


def bitmap(path, width, height, count):
    with Image.open(path) as image:
        ink = np.asarray(image.convert("L")) < 128
    if ink.sum() > ink.size // 2:
        ink = ~ink  # inverted image mask
    if ink.shape != (height, width) or ink.sum() != count:
        raise ValueError(f"unexpected bitmap in {path}")
    return ink


def axis(values, pixels):
    slope, offset = np.polyfit(values, pixels, 1)
    error = max(abs(slope * np.array(values) + offset - pixels))
    print(f"px = {slope:.4f} * value {offset:+.4f}, max tick error {error:.2f} px")
    return slope, offset


def takagi(path):
    # Fig. 4, p. 351. Average opposite frame/tick centres. x is |Vg| in V,
    # y is log10(J in A/m^2). The circles overlap into one thick trace.
    ink = bitmap(path, 812, 784, 41400)
    dx, x0 = axis(range(3, 8), [135, 300, 464, 629.75, 793.5])
    dy, y0 = axis(range(-1, -8, -1), [19.5, 130.25, 240, 348.75, 456.75, 565.25, 676])
    # Sample the centre of the ridge every 0.1 V. Require a full disc
    # of ink (radius 5 px) to reject the thin solid and dashed models.
    # Below |Vg| = 3.8 the circles scatter into multiple rows. Above 5.2
    # we are outside the SILC-dominated region (p. 351, discussion of Fig. 5).
    offsets = np.arange(-5, 6)
    disc = offsets[:, None] ** 2 + offsets**2 <= 25
    for k in range(38, 61):
        x = round(x0 + dx * k / 10)
        rows = [y for y in range(180, 480) if ink[y - 5 : y + 6, x - 5 : x + 6][disc].all()]
        if not rows or rows[-1] - rows[0] + 1 != len(rows):
            raise ValueError(f"ambiguous ridge at x={x}: {rows}")
        y = (rows[0] + rows[-1]) / 2
        j = 10 ** ((y - y0) / dy) * 1e-4
        yield "5.8", f"{-k / 10:.1f}", f"{j:.3e}", x, y, "ok" if k <= 52 else "baseline"


# Schuegraf & Hu Fig. 11, p. 764. Coarse waypoints (tenths of a volt,
# approximate row) along each sequence of open squares. Interpolation
# only positions the search box. It never supplies a measured ordinate.
TRACKS = {
    "2.5": [
        (1, 1665),
        (3, 1617),
        (6, 1569),
        (10, 1525),
        (15, 1485),
        (20, 1456),
        (30, 1412),
        (40, 1378),
        (45, 1366),
    ],
    "3.0": [
        (5, 1712),
        (8, 1672),
        (12, 1637),
        (17, 1604),
        (25, 1561),
        (35, 1509),
        (40, 1479),
        (44, 1446),
        (48, 1412),
    ],
    "3.5": [
        (11, 1725),
        (12, 1712),
        (13, 1712),
        (14, 1699),
        (20, 1664),
        (30, 1608),
        (35, 1577),
        (40, 1540),
        (45, 1484),
        (50, 1431),
    ],
    "5.1": [
        (38, 1725),
        (39, 1711),
        (40, 1688),
        (44, 1644),
        (49, 1584),
        (55, 1531),
        (60, 1491),
        (65, 1458),
        (73, 1418),
    ],
    "7.6": [(58, 1725), (62, 1682), (70, 1613), (80, 1540), (87, 1500), (95, 1468), (104, 1446)],
}


def schuegraf(path):
    ink = bitmap(path, 2904, 3746, 555196)
    dx, x0 = axis(
        range(13),
        [1728, 1778, 1828.5, 1879, 1929.5, 1980, 2030.5, 2080, 2131, 2180.5, 2231, 2281, 2331],
    )
    dy, y0 = axis(
        range(3, -8, -1),
        [1335.5, 1379, 1422.5, 1466, 1509.5, 1552.5, 1595.5, 1639, 1682, 1725.5, 1769],
    )
    for thickness, track in TRACKS.items():
        ks, ys = zip(*track)
        points = []
        for k in range(ks[0], ks[-1] + 1):
            cx = round(x0 + dx * k / 10)
            cy = round(np.interp(k, ks, ys))
            # The legend square is 13 px wide with a 2 px border. Favour
            # ink on its rim and penalize ink inside (adjacent symbols and
            # the model often cross the interior). Lines alone cannot pass.
            patch = ink[cy - 14 : cy + 15, cx - 8 : cx + 9]
            boxes = np.lib.stride_tricks.sliding_window_view(patch, (13, 13))
            centre = boxes[:, :, 2:-2, 2:-2].sum(axis=(2, 3))
            rim = boxes.sum(axis=(2, 3)) - centre
            score = rim - 0.18 * centre
            iy, ix = np.unravel_index(score.argmax(), score.shape)
            x, y = cx + ix - 2, cy + iy - 8
            j = 10 ** ((y - y0) / dy)
            points.append((k, x, y, j, rim[iy, ix]))
        # Exclude the two lowest common levels (~1 and 2 microA/cm^2).
        # Require 3/4 of the rim and a distinct row from the next square
        # where the curves flatten onto overlapping symbols at the top.
        for i, (k, x, y, j, border) in enumerate(points):
            if j < 2.5e-6:
                flag = "floor"
            elif border < 0.75 * 88 or (i + 1 < len(points) and points[i + 1][2] == y):
                flag = "overlap"
            else:
                flag = "ok"
            yield thickness, f"{k / 10:.1f}", f"{j:.3e}", x, y, flag


if __name__ == "__main__":
    fig4, page764, output = sys.argv[1:]
    # Check both bitmaps before replacing either set of readings.
    for name, rows in [
        ("takagi1999", list(takagi(fig4))),
        ("schuegraf1994", list(schuegraf(page764))),
    ]:
        with (Path(output) / f"conduction-leakage-{name}.csv").open("w", newline="") as f:
            writer = csv.writer(f, lineterminator="\n")
            writer.writerow(["tox_nm", "v_gate_V", "j_A_per_cm2", "x_px", "y_px", "flag"])
            writer.writerows(rows)
