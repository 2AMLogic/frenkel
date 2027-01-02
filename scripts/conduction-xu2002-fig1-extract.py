"""Fig. 1 (Xu et al. 2002, Appl. Phys. Lett. 80, 1975): extract the measured gate
leakage of the TiN / 4 nm HfO2 / 1 nm SiO2 / Si capacitors at 25 and 125 C
from the embedded 1-bit figure.

Usage: python3 scripts/conduction-xu2002-fig1-extract.py <fig1_native.png> <out.csv>

Input: the bitmap embedded in page 3 (p. 1976) of doi:10.1063/1.1435411, at the
top of the left column above the "FIG. 1." caption, exported without
resampling (`pdfimages -png -f 3 -l 3 <pdf> out`, the 630 x 945 image). Needs
numpy and Pillow. Fingerprint of the figure this script was written against:
630 x 945 px, 56420 ink pixels (< 128).

The figure has two panels, each with two series on a 0.05 V grid:
(a) n-substrate, positive gate voltage (substrate injection), 0 to 5 V,
    1e-7 to 1e4 mA/cm^2;
(b) p-substrate, negative gate voltage (gate injection), 0 to -5 V,
    1e-7 to 1e2 mA/cm^2.
Legend (read on the figure): solid squares 25 C, open triangles 125 C.

Pipeline (native figure pixels):
  1. Axes. The frame lines give the decade scale (top and bottom labels as
     above); the 1 V ticks of the bottom axis give the voltage scale by least
     squares.
  2. Open triangles: enclosed white regions of 3 to 20 px inside the plot.
  3. Solid squares: the ink that survives an erosion by a disc of squared
     radius 8 px (the squares are 10 px wide; lines and triangle outlines
     vanish). Neighbouring squares overlap, so the cores merge into a band:
     at each 0.05 V abscissa the core pixels of the three nearest columns are
     split into vertical runs, and a run 3 to 8 px high is one candidate.
  4. Series: from the single candidate at 1.5 V each series is followed in
     both directions along the 0.05 V grid by linear extrapolation, taking
     the nearest candidate within 6 px and stopping after three empty
     abscissae.
  5. Flag `floor` below 1e-8 A/cm^2 (2 pA on the 200 x 100 um^2 capacitor),
     where the series scatter; `ok` otherwise.
Output current density is in A/cm^2 (the figure's axis is in mA/cm^2).
"""
import csv
import sys

import numpy as np
from PIL import Image

path, out_csv = sys.argv[1], sys.argv[2]
ink = np.asarray(Image.open(path).convert("L")) < 128
H, W = ink.shape
if (W, H) != (630, 945):
    sys.exit(f"unexpected figure size {W} x {H}")
print(f"{W} x {H} px, {int(ink.sum())} ink pixels")

ERODE_D2, HOLE_MIN, HOLE_MAX, TRACK_TOL, SEED_TOL, MAX_GAP = 8, 3, 20, 6.0, 12.0, 3
VOLT_PX = 106.0  # nominal pitch of the 1 V ticks, used only to tell ticks from guide lines
FLOOR = 1e-8  # A/cm^2
PANELS = {"a": (4.0, -7.0, +1.0), "b": (2.0, -7.0, -1.0)}  # top, bottom decade; sign of V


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


def components(mask):
    """8-neighbour for ink cores, 4-neighbour for holes is not needed here: holes
    are separated by ink, so 4-neighbour flood fill is used for both."""
    seen = np.zeros_like(mask)
    out = []
    hh, ww = mask.shape
    for y0, x0 in zip(*np.nonzero(mask)):
        if seen[y0, x0]:
            continue
        stack, pts = [(y0, x0)], []
        seen[y0, x0] = True
        while stack:
            y, x = stack.pop()
            pts.append((y, x))
            for yy, xx in ((y - 1, x), (y + 1, x), (y, x - 1), (y, x + 1)):
                if 0 <= yy < hh and 0 <= xx < ww and mask[yy, xx] and not seen[yy, xx]:
                    seen[yy, xx] = True
                    stack.append((yy, xx))
        out.append(np.array(pts))
    return out


def follow(cands, k0, step_sign):
    """Follow a series from grid index k0 in one direction."""
    chain = []
    k, gap = k0, 0
    while 1 <= k <= 99 and gap <= MAX_GAP:
        if len(chain) >= 2:
            (ka, ya), (kb, yb) = chain[-2], chain[-1]
            pred = yb + (yb - ya) / (kb - ka) * (k - kb)
        elif chain:
            pred = chain[-1][1]
        else:
            pred = None
        opts = cands.get(k, [])
        if pred is None:
            if len(opts) != 1:
                sys.exit(f"expected one candidate at the seed abscissa, got {opts}")
            best = opts[0]
        else:
            # no slope is known for the second point: allow one grid step of the
            # steepest series (about 10 px per 0.05 V)
            tol = TRACK_TOL * (1 + gap) if len(chain) >= 2 else SEED_TOL
            best = min(opts, key=lambda y: abs(y - pred), default=None)
            if best is not None and abs(best - pred) > tol:
                best = None
        if best is None:
            gap += 1
        else:
            chain.append((k, best))
            gap = 0
        k += step_sign
    return chain


frame_rows = [y for y in range(H) if ink[y].sum() > 0.6 * W]
groups = []
for y in frame_rows:
    if groups and y - groups[-1][-1] <= 2:
        groups[-1].append(y)
    else:
        groups.append([y])
if len(groups) != 4:
    sys.exit(f"expected four horizontal frame lines, got {groups}")
edges = [float(np.mean(g)) for g in groups]

rows_out = []
for name, (top, bottom) in zip("ab", ((edges[0], edges[1]), (edges[2], edges[3]))):
    dec_top, dec_bottom, sign = PANELS[name]
    px_per_decade = (bottom - top) / (dec_top - dec_bottom)
    yt, yb = int(round(top)) + 2, int(round(bottom)) - 2
    # left frame: the longest vertical run between the two frame lines
    col_ink = ink[yt:yb, : W // 2].sum(axis=0)
    left = float(np.mean([x for x in range(W // 2) if col_ink[x] > 0.9 * (yb - yt)]))
    # 1 V ticks on the bottom axis
    tick_row = ink[yb - 3 : yb, :].all(axis=0)
    ticks = [0.5 * (a + b) for a, b in runs(tick_row) if b - a < 4 and a > left + 20]
    ticks = [t for t in ticks if abs((t - left) / VOLT_PX - round((t - left) / VOLT_PX)) * VOLT_PX < 4.0]
    if len(ticks) != 5:
        sys.exit(f"panel {name}: expected five 1 V ticks, got {ticks}")
    bx, ax = np.polyfit([1, 2, 3, 4, 5], ticks, 1)
    res = max(abs(ax + bx * (i + 1) - t) for i, t in enumerate(ticks))
    print(
        f"panel {name}: frame y {top:.1f}..{bottom:.1f} ({px_per_decade:.2f} px/decade), left frame x {left:.1f}, "
        f"0 V at x {ax:.1f}, {bx:.2f} px/V, tick residual {res:.2f} px"
    )
    step = bx / 20.0
    x_lo, x_hi = int(round(left)) + 2, int(round(ax + 5 * bx)) - 2
    sub = ink[yt:yb, x_lo:x_hi]

    def log10_ma(y, top=top, ppd=px_per_decade, d=dec_top):
        return d - (y - top) / ppd

    # open triangles
    open_c = {}
    for pts in components(~sub):
        ys, xs = pts[:, 0], pts[:, 1]
        if not HOLE_MIN <= len(pts) <= HOLE_MAX:
            continue
        if ys.min() == 0 or xs.min() == 0 or ys.max() == sub.shape[0] - 1 or xs.max() == sub.shape[1] - 1:
            continue
        cx, cy = xs.mean() + x_lo, ys.mean() + yt
        k = round((cx - ax) / step)
        if abs(cx - (ax + k * step)) <= 1.5:
            open_c.setdefault(k, []).append(float(cy))

    # solid squares
    core = sub.copy()
    r = int(ERODE_D2**0.5)
    hh, ww = sub.shape
    for dy in range(-r, r + 1):
        for dx in range(-r, r + 1):
            if dx * dx + dy * dy <= ERODE_D2 and (dx or dy):
                sh = np.zeros_like(sub)
                y0, y1 = max(0, dy), min(hh, hh + dy)
                x0, x1 = max(0, dx), min(ww, ww + dx)
                sh[y0:y1, x0:x1] = sub[y0 - dy : y1 - dy, x0 - dx : x1 - dx]
                core &= sh
    solid_c = {}
    for k in range(1, 100):
        xc = int(round(ax + k * step)) - x_lo
        if not 1 <= xc < ww - 1:
            continue
        col = core[:, xc - 1 : xc + 2].any(axis=1)
        for a, b in runs(col):
            if 3 <= b - a + 1 <= 8:
                solid_c.setdefault(k, []).append(0.5 * (a + b) + yt)

    for temp, cands in ((25, solid_c), (125, open_c)):
        chain = follow(cands, 30, -1)[::-1] + follow(cands, 30, +1)[1:]
        for k, y in chain:
            j = 10.0 ** log10_ma(y) * 1e-3
            rows_out.append([name, temp, sign * 0.05 * k, j, ax + k * step, y, "ok" if j >= FLOOR else "floor"])
        ok = [r for r in rows_out if r[0] == name and r[1] == temp and r[6] == "ok"]
        lj = [np.log10(r[3]) for r in ok]
        print(
            f"  {temp:3d} C: {len(chain)} points, {len(ok)} ok, |V| {min(abs(r[2]) for r in ok):.2f}"
            f"..{max(abs(r[2]) for r in ok):.2f} V, log10 J(A/cm^2) {min(lj):.2f}..{max(lj):.2f}"
        )

with open(out_csv, "w", newline="") as f:
    w = csv.writer(f, lineterminator="\n")
    w.writerow(["panel", "temperature_C", "v_gate_V", "j_A_per_cm2", "log10_j", "x_px", "y_px", "flag"])
    for name, temp, v, j, x, y, flag in rows_out:
        w.writerow([name, temp, f"{v:.2f}", f"{j:.3e}", f"{np.log10(j):.3f}", f"{x:.1f}", f"{y:.1f}", flag])
print(f"{len(rows_out)} rows")
