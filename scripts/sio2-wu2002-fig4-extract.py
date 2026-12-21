"""Fig. 4 (Wu et al. 2002, IEEE TED 49, 2244): extract the T_BD(V_G) symbols of the
2.67 nm p+poly/n capacitors (four areas, 140 C) from the embedded 1-bit figure.

Usage: python3 scripts/sio2-wu2002-fig4-extract.py <fig4_native.png> <out.csv>

Input: the bitmap embedded in page 3 (p. 2246) of doi:10.1109/TED.2002.805606,
exported without resampling: `pdfimages -png -f 3 -l 3 <pdf> out` (take the
1720 x 1112 image above the "Fig. 4." caption, right column) or, with pypdfium2,
`page.get_objects()` image at the top of the right column, `get_bitmap(render=False)`.
Needs numpy and Pillow. Output: one CSV row per symbol and panel with the pixel
centre, the shape, the area it stands for (legend), `V_G` and `log10 T_63`.
Fingerprint of the figure this script was written against: 1720 x 1112 px,
135764 ink pixels (< 128), 34 symbols (17 in each panel).

Pipeline (all in native figure pixels, 1720 x 1112, 600 dpi):
  1. Tick marks along each frame -> axis calibration (least squares on the 11 decade
     ticks and the five inner voltage ticks).
  2. Candidate symbol centres: (i) cores left by a square erosion (half-width 6 px) of
     the ink, which removes the ~5 px series lines and keeps the ~25 px filled symbols
     -> type "filled"; (ii) enclosed white holes of 20..600 px, the interiors of the
     open symbols -> type "open".  Seeds within 16 px are merged (a connecting-line
     stub splits an interior).
  3. Centre: offset search (+/-9 px) maximising the overlap with the legend glyph of
     the same type (square templates, which also cover the circles).
  4. Circle or square: ink fraction of the two corner regions (|dx|, |dy| in [9, 13])
     at the upper-right and lower-left corners, which no connecting line touches
     (lines run upper-left to lower-right).  The smaller of the two fractions is
     ~0.7 for a square and ~0 for a circle. Resolve an intermediate score from
     the unique corresponding symbol in the other panel.
  5. (x, y) -> (V_G, T_63).  Panel (a) is linear-V / log-T, panel (b) log-V / log-T;
     the same symbols in both panels give an independent cross-check of the calibration.
"""
import csv
import json
import sys
from collections import Counter, deque
import numpy as np
from PIL import Image

path, out_csv = sys.argv[1], sys.argv[2]
ink = np.asarray(Image.open(path).convert("L")) < 128
H, W = ink.shape
R_ERODE, HOLE_MIN, HOLE_MAX, MERGE, WIN = 6, 20, 600, 16, 22


def runs(mask):
    out, s = [], None
    for i, v in enumerate(mask):
        if v and s is None:
            s = i
        elif not v and s is not None:
            out.append((s, i - 1)); s = None
    if s is not None:
        out.append((s, len(mask) - 1))
    return out


def erode(m, r):
    e = m.copy()
    for d in range(1, r + 1):
        e[d:, :] &= m[:-d, :]; e[:-d, :] &= m[d:, :]
        e[:, d:] &= m[:, :-d]; e[:, :-d] &= m[:, d:]
    return e


def dilate(m, r):
    e = m.copy()
    for d in range(1, r + 1):
        e[d:, :] |= m[:-d, :]; e[:-d, :] |= m[d:, :]
        e[:, d:] |= m[:, :-d]; e[:, :-d] |= m[:, d:]
    return e


def label_from(mask, seeds):
    lab = np.zeros(mask.shape, dtype=np.int32)
    comps, n = [], 0
    for (y0, x0) in seeds:
        if lab[y0, x0]:
            continue
        n += 1
        lab[y0, x0] = n
        q = deque([(y0, x0)])
        pts = []
        while q:
            y, x = q.popleft()
            pts.append((y, x))
            for dy, dx in ((1, 0), (-1, 0), (0, 1), (0, -1)):
                yy, xx = y + dy, x + dx
                if 0 <= yy < H and 0 <= xx < W and mask[yy, xx] and not lab[yy, xx]:
                    lab[yy, xx] = n
                    q.append((yy, xx))
        comps.append(np.array(pts))
    return comps


def enclosed_white(m):
    """White pixels of `m` not connected to the border of `m` (4-neighbour)."""
    white = ~m
    reach = np.zeros_like(white)
    reach[0, :] = white[0, :]; reach[-1, :] = white[-1, :]
    reach[:, 0] |= white[:, 0]; reach[:, -1] |= white[:, -1]
    while True:
        g = dilate(reach, 1) & white
        if np.array_equal(g, reach):
            return white & ~reach
        reach = g


# ------------------------------------------------------------------ 1. ticks
def ticks(xl, xr, yt, yb, depth=12, min_len=8):
    left = ink[:, xl[1] + 1: xl[1] + 1 + depth].sum(axis=1) >= min_len
    right = ink[:, xr[0] - depth: xr[0]].sum(axis=1) >= min_len
    ys = [(s + e) / 2 for s, e in runs(left | right)]
    bottom = ink[yb[0] - depth: yb[0], xl[1] + 1: xr[0]].sum(axis=0) >= min_len
    top = ink[yt[1] + 1: yt[1] + 1 + depth, xl[1] + 1: xr[0]].sum(axis=0) >= min_len
    xs = [(s + e) / 2 + xl[1] + 1 for s, e in runs(bottom | top)]
    return ys, xs


PANELS = {
    "a": dict(frame=dict(xl=(207, 211), xr=(898, 902), yt=(39, 44), yb=(955, 959)),
              exclude=lambda x, y: (x >= 560 and y <= 410) or (x <= 355 and y >= 815),
              xtop=[325.5, 442.0, 558.0, 671.5, 787.0]),
    "b": dict(frame=dict(xl=(969, 972), xr=(1673, 1676), yt=(40, 44), yb=(955, 959)),
              exclude=lambda x, y: (x >= 1325 and y <= 410) or (x <= 1140 and y >= 815),
              xtop=[1134.5, 1272.0, 1391.0, 1497.0, 1591.5]),
}
DECADE = np.arange(10, -1, -1, dtype=float)     # 10^10 s at the top frame line ... 10^0 s at the bottom
VOLTS = np.array([3.0, 3.5, 4.0, 4.5, 5.0])
LEGEND_AREA = {"filled_circle": 1e-2, "open_circle": 1e-4, "filled_square": 2.5e-7, "open_square": 1e-8}

# ------------------------------------------------------------------ templates (legend glyphs of panel b)
LEGEND = {"filled_circle": (1345, 1368, 180, 202), "open_circle": (1346, 1370, 242, 265),
          "filled_square": (1349, 1372, 303, 325), "open_square": (1348, 1372, 365, 389)}
TEMPL = {}
for name, (x0, x1, y0, y1) in LEGEND.items():
    pad = 3
    sub = ink[y0 - pad:y1 + 1 + pad, x0 - pad:x1 + 1 + pad]
    TEMPL[name] = dict(ink=sub, hole=enclosed_white(sub), cx=(x1 + x0) / 2 - (x0 - pad), cy=(y1 + y0) / 2 - (y0 - pad))

yy, xx = np.mgrid[-WIN:WIN + 1, -WIN:WIN + 1]
CORNER = (np.abs(xx) >= 9) & (np.abs(xx) <= 13) & (np.abs(yy) >= 9) & (np.abs(yy) <= 13)
CORNER_UR = CORNER & (xx > 0) & (yy < 0)
CORNER_LL = CORNER & (xx < 0) & (yy > 0)

rows, calib = [], {}
for pname, P in PANELS.items():
    f = P["frame"]
    ys, xs = ticks(f["xl"], f["xr"], f["yt"], f["yb"])
    assert len(ys) == 11, (pname, ys)
    ym, yc = np.polyfit(np.array(ys), DECADE, 1)              # log10 T = ym*y + yc
    sel = []
    for e in P["xtop"]:
        near = [n for n in sorted(xs, key=lambda v: abs(v - e))[:2] if abs(n - e) <= 6]
        sel.append(float(np.mean(near)))
    xv = VOLTS if pname == "a" else np.log(VOLTS)
    xm, xc = np.polyfit(xv, np.array(sel), 1)                 # x = xm*V + xc  (a)   x = xm*ln V + xc  (b)
    calib[pname] = dict(yticks=ys, xticks=sel, ym=float(ym), yc=float(yc), xm=float(xm), xc=float(xc))
    print(f"panel {pname}: y ticks {ys}")
    print(f"   log10T = {ym:.6f} y + {yc:.4f}  ({-1/ym:.1f} px/decade); tick residuals {np.round(np.array(ys) - (DECADE - yc) / ym, 2)}")
    print(f"   x ticks {sel}; residuals {np.round(np.array(sel) - (xm * xv + xc), 2)} px; {xm:.1f} px per {'V' if pname=='a' else 'ln-unit'}")

    iy0, iy1, ix0, ix1 = f["yt"][1] + 3, f["yb"][0] - 3, f["xl"][1] + 3, f["xr"][0] - 3
    interior = np.zeros_like(ink)
    interior[iy0:iy1 + 1, ix0:ix1 + 1] = True
    er = erode(ink & interior, R_ERODE)
    cores = [c for c in label_from(er, list(zip(*np.where(er)))) if len(c) >= 4]
    holes = (~ink) & interior & (~enclosed_white(interior))
    hcomps = [c for c in label_from(holes, list(zip(*np.where(holes)))) if HOLE_MIN <= len(c) <= HOLE_MAX]
    seeds = [(c[:, 1].mean(), c[:, 0].mean(), "filled") for c in cores] + [(c[:, 1].mean(), c[:, 0].mean(), "open") for c in hcomps]
    merged = []
    for sx, sy, kind in seeds:
        for g in merged:
            if abs(g[0] - sx) <= MERGE and abs(g[1] - sy) <= MERGE:
                g[2].append(kind); g[0] = float(np.mean([p[0] for p in g[3]])); g[1] = float(np.mean([p[1] for p in g[3]]))
                g[3].append((sx, sy))
                break
        else:
            merged.append([sx, sy, [kind], [(sx, sy)]])
    print(f"   {len(cores)} cores, {len(hcomps)} holes -> {len(merged)} candidates")

    for cx, cy, kinds, grp in merged:
        if P["exclude"](cx, cy):
            continue
        kind = "filled" if "filled" in kinds else "open"
        T = TEMPL[kind + "_square"]
        t, hm = T["ink"], T["hole"]
        th, tw = t.shape
        best = None
        for dy in range(-9, 10):
            for dx in range(-9, 10):
                x0 = int(round(cx - T["cx"])) + dx; y0 = int(round(cy - T["cy"])) + dy
                if y0 < 0 or x0 < 0 or y0 + th > H or x0 + tw > W:
                    continue
                patch = ink[y0:y0 + th, x0:x0 + tw]
                sc = int((patch & t).sum()) + int((~patch & hm).sum())
                if best is None or sc > best[0]:
                    best = (sc, cx + dx, cy + dy)
        sc, Xt, Yt = best
        # morphological centre: filled -> bounding box of opening(ink, 8); open -> bounding box of the
        # closed interior (closing radius 4 fills the ~5 px line stub)
        xi0, yi0 = int(round(Xt)), int(round(Yt))
        win = ink[yi0 - WIN:yi0 + WIN + 1, xi0 - WIN:xi0 + WIN + 1]
        if kind == "filled":
            body = dilate(erode(win, 8), 8)
            if body.sum() < 50:
                continue
            ys_, xs_ = np.where(body)
            X, Y = xi0 - WIN + (xs_.min() + xs_.max()) / 2, yi0 - WIN + (ys_.min() + ys_.max()) / 2
            wh = (int(xs_.max() - xs_.min() + 1), int(ys_.max() - ys_.min() + 1))
            white_frac = float("nan")
        else:
            inner = erode(dilate(enclosed_white(win), 4), 4)
            if inner.sum() < 60:
                continue
            ys_, xs_ = np.where(inner)
            X, Y = xi0 - WIN + (xs_.min() + xs_.max()) / 2, yi0 - WIN + (ys_.min() + ys_.max()) / 2
            wh = (int(xs_.max() - xs_.min() + 1), int(ys_.max() - ys_.min() + 1))
            # interior must be mostly white under the open-square template at the matched centre
            T0 = TEMPL["open_square"]
            x0 = int(round(Xt - T0["cx"])); y0 = int(round(Yt - T0["cy"]))
            patch0 = ink[y0:y0 + T0["ink"].shape[0], x0:x0 + T0["ink"].shape[1]]
            white_frac = float((~patch0 & T0["hole"]).sum() / T0["hole"].sum())
            if white_frac < 0.5:
                continue
        if abs(X - Xt) > 4 or abs(Y - Yt) > 4:
            print(f"   note: template centre ({Xt:.1f},{Yt:.1f}) vs morphological centre ({X:.1f},{Y:.1f}) differ by more than 4 px")
        xi, yi = int(round(X)), int(round(Y))
        patch = ink[yi - WIN:yi + WIN + 1, xi - WIN:xi + WIN + 1]
        f_ur = patch[CORNER_UR].mean(); f_ll = patch[CORNER_LL].mean()
        fmin = min(f_ur, f_ll)
        if fmin >= 0.4:
            shape = "square"
        elif fmin <= 0.2:
            shape = "circle"
        else:
            shape = "ambiguous"
        shape = kind + "_" + shape
        if pname == "a":
            v, lt = (X - xc) / xm, ym * Y + yc
        else:
            v, lt = float(np.exp((X - xc) / xm)), ym * Y + yc
        rows.append(dict(panel=pname, shape=shape, area_cm2=LEGEND_AREA.get(shape), x=X, y=Y, V=v, log10T63=lt,
                         corner_ur=f_ur, corner_ll=f_ll, w=wh[0], h=wh[1], white_frac=white_frac, nseed=len(grp)))

# Match ambiguous glyphs only to independently classified symbols of the same fill.
# Each panel reads V within 0.009 V of nominal, and log10(T) agrees within 0.04.
classified = [r for r in rows if r["shape"] in LEGEND_AREA]
for row in rows:
    if row["shape"] in LEGEND_AREA:
        continue
    fill = row["shape"].split("_")[0]
    matches = [
        r for r in classified
        if r["panel"] != row["panel"] and r["shape"].startswith(fill + "_")
        and abs(r["V"] - row["V"]) <= 0.02
        and abs(r["log10T63"] - row["log10T63"]) <= 0.04
    ]
    if len(matches) != 1:
        raise ValueError(f"panel {row['panel']} at {row['V']:.4f} V: {len(matches)} matching symbols")
    row["shape"] = matches[0]["shape"]
    row["area_cm2"] = LEGEND_AREA[row["shape"]]

expected = {1e-2: 4, 1e-4: 4, 2.5e-7: 4, 1e-8: 5}
for panel in PANELS:
    counts = Counter(r["area_cm2"] for r in rows if r["panel"] == panel)
    if counts != expected:
        raise ValueError(f"panel {panel}: expected {expected} observations by area, found {counts}")

with open(out_csv, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
    w.writeheader()
    for r in rows:
        record = {k: (f"{v:.4f}" if isinstance(v, float) else v) for k, v in r.items()}
        record["area_cm2"] = f"{r['area_cm2']:.1e}"
        w.writerow(record)
with open(out_csv.replace(".csv", ".calib.json"), "w") as fh:
    json.dump(calib, fh, indent=1)

rows.sort(key=lambda r: (r["shape"], r["V"], r["panel"]))
print(f"\n{len(rows)} symbols -> {out_csv}\n")
print(f"{'shape':14s} {'area cm2':>9s} pn {'x':>7s} {'y':>7s} {'V_G':>6s} {'log10T63':>9s} {'T63 s':>10s}  cUR   cLL  wxh  white seeds")
for r in rows:
    print(f"{r['shape']:14s} {r['area_cm2']:9.1e} {r['panel']}  {r['x']:7.1f} {r['y']:7.1f} {r['V']:6.3f} {r['log10T63']:9.3f} {10**r['log10T63']:10.3e}  {r['corner_ur']:.2f} {r['corner_ll']:.2f} {r['w']:2d}x{r['h']:<2d} {r['white_frac']:.2f} {r['nseed']}")
