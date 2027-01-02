"""Fig. 2 (Lo et al. 1997, IEEE EDL 18, 209): extract the measured gate current
density of the four nMOSFETs (solid dots) from the embedded 1-bit figure.

Usage: python3 scripts/conduction-lo1997-fig2-extract.py <fig2_native.png> <out.csv>

Input: the bitmap embedded in page 2 (p. 210) of doi:10.1109/55.568766, at the
top of the right column above the "Fig. 2." caption, exported without
resampling as ink-black-on-white (it is an image mask, so `pdfimages -png -f 2
-l 2 <pdf> out` writes it inverted; with PyMuPDF, `Pixmap(doc, xref)` of the
979 x 905 image gives the mask as alpha). Needs numpy and Pillow.
Fingerprint of the figure this script was written against: 979 x 905 px,
86298 ink pixels (< 128).

Only the measured points (legend: solid dot, "Measurement") are read. The
solid lines are the paper's own simulation and are not data.

Pipeline (native figure pixels, 300 dpi):
  1. Axis calibration by least squares on the tick marks: the eleven decade
     ticks of the left axis plus the two frame lines (1e4 at the top, 1e-8 at
     the bottom A/cm^2), and the 0.1 V ticks of the top axis (0 to 3 V).
  2. Dots: the ink that survives an erosion by a disc of squared radius 12 px
     (the simulation lines are about 5 px thick and vanish, the dots are about
     10 px across). Each connected core is one candidate; its centre is the
     core's centroid.
  3. The dots sit on a 0.05 V grid. A candidate is kept when it lies within
     2.5 px of a grid abscissa and its core has at least two pixels.
  4. Chains: the four dots at 2.95 V start the four devices (top to bottom:
     29, 32, 35 and 36 angstrom, the labels printed on the curves). Each chain
     is followed towards low voltage by linear extrapolation, taking the
     nearest candidate within 8 px.
  5. Flags. `floor`: below 3e-8 A/cm^2, where every chain flattens onto a
     common level of 1e-8 to 2e-8 A/cm^2 (the bottom of the plot). `double`:
     at 0.55 to 0.65 V the figure shows two dots per abscissa near the
     29 angstrom curve; both are listed, the chain one as `double` and the
     other as `double-second`, and neither is used in a comparison. `ok`:
     everything else.
"""
import csv
import sys

import numpy as np
from PIL import Image

path, out_csv = sys.argv[1], sys.argv[2]
ink = np.asarray(Image.open(path).convert("L")) < 128
H, W = ink.shape
if (W, H) != (979, 905):
    sys.exit(f"unexpected figure size {W} x {H}")
print(f"{W} x {H} px, {int(ink.sum())} ink pixels")

ERODE_D2, GRID_TOL, MIN_CORE, TRACK_TOL = 12, 2.5, 2, 8.0
FLOOR = 3e-8
LABELS = ["29", "32", "35", "36"]


def runs(mask):
    out, s = [], None
    for i, v in enumerate(mask):
        if v and s is None:
            s = i
        elif not v and s is not None:
            out.append((s, i - 1))
            s = None
    if s is not None:
        out.append((s, len(mask) - 1))
    return out


def longest(mask):
    r = max(runs(mask), key=lambda ab: ab[1] - ab[0])
    return r


# --- 1. frame and ticks ---------------------------------------------------
rows, cols = ink.sum(axis=1), ink.sum(axis=0)
frame_rows = [y for y in range(H) if rows[y] > 0.6 * W]
frame_cols = [x for x in range(W) if cols[x] > 0.6 * H]
top = np.mean([y for y in frame_rows if y < H / 2])
bottom = np.mean([y for y in frame_rows if y > H / 2])
left = np.mean([x for x in frame_cols if x < W / 2])
right = np.mean([x for x in frame_cols if x > W / 2])
xl, xr = int(round(left)) + 4, int(round(right)) - 4
yt, yb = int(round(top)) + 4, int(round(bottom)) - 4

# decade ticks: short horizontal strokes leaving the left frame
tick_band = ink[:, xl : xl + 18].all(axis=1)
y_ticks = [0.5 * (a + b) for a, b in runs(tick_band) if b - a < 5 and yt < a and b < yb]
decade_px = (bottom - top) / 12.0
ys = [top] + y_ticks + [bottom]
ns = [round((y - top) / decade_px) for y in ys]
if sorted(set(ns)) != sorted(ns) or len(y_ticks) < 9:
    sys.exit(f"decade ticks not resolved: {y_ticks}")
by, ay = np.polyfit(ns, ys, 1)  # y = ay + by * n, n decades below 1e4
res_y = max(abs(ay + by * n - y) for n, y in zip(ns, ys))

# 0.1 V ticks: short vertical strokes leaving the top frame
tick_band = ink[yt : yt + 8, :].all(axis=0)
x_ticks = [0.5 * (a + b) for a, b in runs(tick_band) if b - a < 5 and xl < a and b < xr]
volt_px = (right - left) / 30.0
xs = [left] + x_ticks + [right]
ks = [round((x - left) / volt_px) for x in xs]
if sorted(set(ks)) != sorted(ks) or len(x_ticks) < 25:
    sys.exit(f"voltage ticks not resolved: {x_ticks}")
bx, ax = np.polyfit(ks, xs, 1)  # x = ax + bx * k, k tenths of a volt
res_x = max(abs(ax + bx * k - x) for k, x in zip(ks, xs))
print(f"frame x {left:.1f}..{right:.1f}, y {top:.1f}..{bottom:.1f}")
print(f"y: {len(ys)} marks, {by:.3f} px/decade, max residual {res_y:.2f} px")
print(f"x: {len(xs)} marks, {10 * bx:.2f} px/V, max residual {res_x:.2f} px")


def volts(x):
    return (x - ax) / (10.0 * bx)


def log10_j(y):
    return 4.0 - (y - ay) / by


# --- 2. dots: erosion by a disc --------------------------------------------
core = ink.copy()
r = int(ERODE_D2**0.5)
for dy in range(-r, r + 1):
    for dx in range(-r, r + 1):
        if dx * dx + dy * dy <= ERODE_D2 and (dx or dy):
            shifted = np.zeros_like(ink)
            ys0, ys1 = max(0, dy), min(H, H + dy)
            xs0, xs1 = max(0, dx), min(W, W + dx)
            shifted[ys0:ys1, xs0:xs1] = ink[ys0 - dy : ys1 - dy, xs0 - dx : xs1 - dx]
            core &= shifted
core[:, : xl + 2] = False
core[:, xr - 1 :] = False
core[: yt + 2, :] = False
core[yb - 1 :, :] = False

# connected components (8-neighbour), by flood fill
seen = np.zeros_like(core)
cands = []
for y0, x0 in zip(*np.nonzero(core)):
    if seen[y0, x0]:
        continue
    stack, pts = [(y0, x0)], []
    seen[y0, x0] = True
    while stack:
        y, x = stack.pop()
        pts.append((y, x))
        for dy in (-1, 0, 1):
            for dx in (-1, 0, 1):
                yy, xx = y + dy, x + dx
                if 0 <= yy < H and 0 <= xx < W and core[yy, xx] and not seen[yy, xx]:
                    seen[yy, xx] = True
                    stack.append((yy, xx))
    py, px = np.array(pts).T
    cands.append((float(px.mean()), float(py.mean()), len(pts)))

# --- 3. the 0.05 V grid -----------------------------------------------------
step = bx / 2.0
grid = {}
for cx, cy, n in cands:
    k = round((cx - ax) / step)
    if n >= MIN_CORE and abs(cx - (ax + k * step)) <= GRID_TOL and 1 <= k <= 59:
        grid.setdefault(k, []).append((cy, cx))
for k in grid:
    grid[k].sort()

# --- 4. chains ----------------------------------------------------------------
start = grid[59][-4:]  # the four lowest dots at 2.95 V; legend and labels lie above
if len(start) != 4:
    sys.exit("expected four dots at 2.95 V")
chains = [[(59, cy, cx)] for cy, cx in start]
used = {(59, cy) for cy, _ in start}
for chain in chains:
    k = 58
    while k >= 1:
        if len(chain) >= 2:
            pred = chain[-1][1] + (chain[-1][1] - chain[-2][1]) / (chain[-2][0] - chain[-1][0])
        else:
            pred = chain[-1][1]
        best = min(grid.get(k, []), key=lambda c: abs(c[0] - pred), default=None)
        if best is None or abs(best[0] - pred) > TRACK_TOL or (k, best[0]) in used:
            break
        chain.append((k, best[0], best[1]))
        used.add((k, best[0]))
        k -= 1

# --- 5. flags and output --------------------------------------------------------
rows_out = []
for label, chain in zip(LABELS, chains):
    for k, cy, cx in chain:
        j = 10.0 ** log10_j(cy)
        flag = "ok" if j >= FLOOR else "floor"
        rows_out.append([label, k, cx, cy, j, flag])
# second dots beside the 29 angstrom chain: above the floor, unassigned, and
# within 45 px below a chain point at the same abscissa
first = {k: cy for k, cy, _ in chains[0]}
doubles = set()
for k, items in grid.items():
    for cy, cx in items:
        if (k, cy) in used or k not in first:
            continue
        j = 10.0 ** log10_j(cy)
        if 0 < cy - first[k] < 45 and j >= 1.5e-8:
            rows_out.append([LABELS[0], k, cx, cy, j, "double-second"])
            doubles.add(k)
for row in rows_out:
    if row[0] == LABELS[0] and row[1] in doubles and row[5] != "double-second":
        row[5] = "double"
rows_out.sort(key=lambda r: (r[0], r[1], r[3]))

with open(out_csv, "w", newline="") as f:
    w = csv.writer(f, lineterminator="\n")
    w.writerow(["tox_label_angstrom", "v_gate_V", "j_A_per_cm2", "log10_j", "x_px", "y_px", "flag"])
    for label, k, cx, cy, j, flag in rows_out:
        w.writerow([label, f"{0.05 * k:.2f}", f"{j:.3e}", f"{log10_j(cy):.3f}", f"{cx:.1f}", f"{cy:.1f}", flag])
worst = max(abs(volts(cx) - 0.05 * k) for _, k, cx, _, _, _ in rows_out)
print(f"{len(rows_out)} rows; largest distance of a dot from its 0.05 V abscissa {worst:.4f} V")
for label in LABELS:
    sel = [r for r in rows_out if r[0] == label and r[5] == "ok"]
    lj = [np.log10(r[4]) for r in sel]
    print(
        f"  {label} A: {len(sel)} ok points, V_G {0.05 * min(r[1] for r in sel):.2f}"
        f"..{0.05 * max(r[1] for r in sel):.2f} V, log10 J {min(lj):.2f}..{max(lj):.2f}"
        f" ({max(lj) - min(lj):.2f} decades)"
    )
