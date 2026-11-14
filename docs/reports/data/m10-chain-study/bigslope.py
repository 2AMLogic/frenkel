"""The 1e8 point with an error bar (issue #317, operator ruling of 2026-11-10,
item 3).

Reads `bigrep/bigrep.txt` — three passes under each THP setting, with 4.7e7 and
1e8 cells measured inside the SAME pass, so the local slope between them never
spans two passes — and prints the local slope per pass, its mean and spread,
under both of the report's slope measures.

Run from the repository root:  python3 -I docs/reports/data/m10-chain-study/bigslope.py
"""

import math
import os
import re
import statistics

HERE = os.path.dirname(os.path.abspath(__file__))

# `| 1000 x 1000 x 47 | 47000000 | Face | 3 | 7.5215 | 7.1357 | 7.9228 | 0.27859 | 624 |`
ROW = re.compile(
    r"\|\s*\d+ x \d+ x \d+\s*\|\s*(\d+)\s*\|\s*\w+\s*\|\s*(\d+)\s*\|"
    r"\s*([\d.]+)\s*\|\s*([\d.]+)\s*\|\s*([\d.]+)\s*\|\s*([\d.]+)\s*\|\s*(\d+)\s*\|"
)

runs = {}  # (thp, pass) -> {cells: (mean_s, frac, rss)}
fracs = {}  # cells -> set of defect fractions seen
cur = None
with open(os.path.join(HERE, "bigrep", "bigrep.txt")) as fh:
    for line in fh:
        head = re.match(r"pass=(\d+) thp=(\w+)", line)
        if head:
            cur = (head.group(2), int(head.group(1)))
            runs.setdefault(cur, {})
            continue
        m = ROW.match(line)
        if m and cur:
            cells, _samples, mean_s, _lo, _hi, frac, rss = m.groups()
            runs[cur][int(cells)] = (float(mean_s), float(frac), int(rss))
            fracs.setdefault(int(cells), set()).add(frac)

SMALL, BIG = 47_000_000, 100_000_000

print("Defect fraction per size, over every pass and both THP settings:")
for cells in (SMALL, BIG):
    seen = fracs[cells]
    print(f"  {cells:>11}: {sorted(seen)}  -> {'IDENTICAL' if len(seen) == 1 else 'DIFFERS'}")
print()

print("Per pass: seconds per sample, us per defect, and the local slope 4.7e7 -> 1e8")
print(
    "thp".ljust(8),
    "pass".rjust(5),
    "s(4.7e7)".rjust(10),
    "s(1e8)".rjust(10),
    "us/def(4.7e7)".rjust(14),
    "us/def(1e8)".rjust(12),
    "slope_def".rjust(10),
    "slope_cells".rjust(12),
)
slopes = {}
for thp in ("never", "always"):
    for p in (1, 2, 3):
        r = runs.get((thp, p))
        if not r or SMALL not in r or BIG not in r:
            continue
        t_s, f_s, _ = r[SMALL]
        t_b, f_b, _ = r[BIG]
        d_s, d_b = SMALL * f_s, BIG * f_b
        # measure 1: wall clock per sample against defects at breakdown
        slope_def = math.log(t_b / t_s) / math.log(d_b / d_s)
        # measure 2: 1 + ln(cost-per-defect ratio) / ln(cells ratio)
        c_s, c_b = t_s / d_s * 1e6, t_b / d_b * 1e6
        slope_cells = 1 + math.log(c_b / c_s) / math.log(BIG / SMALL)
        slopes.setdefault((thp, "def"), []).append(slope_def)
        slopes.setdefault((thp, "cells"), []).append(slope_cells)
        print(
            thp.ljust(8),
            str(p).rjust(5),
            f"{t_s:.4f}".rjust(10),
            f"{t_b:.4f}".rjust(10),
            f"{c_s:.4f}".rjust(14),
            f"{c_b:.4f}".rjust(12),
            f"{slope_def:.4f}".rjust(10),
            f"{slope_cells:.4f}".rjust(12),
        )
print()

print("Local slope, mean over the 3 passes (+/- the sample standard deviation):")
for thp in ("never", "always"):
    for measure in ("def", "cells"):
        v = slopes.get((thp, measure), [])
        if len(v) < 2:
            continue
        print(
            f"  THP {thp:<6} measure={measure:<5} "
            f"{statistics.mean(v):.4f} +/- {statistics.stdev(v):.4f}"
            f"   (min {min(v):.4f}, max {max(v):.4f})"
        )
print()
print("#340 measured this local slope as 1.32 (never) / 1.31 (always) from 2")
print("samples in a single pass; the comparison is in the report.")
print()
print("THP always against never, at each size (mean over the 3 passes):")
for cells in (SMALL, BIG):
    n = [runs[("never", p)][cells][0] for p in (1, 2, 3)]
    a = [runs[("always", p)][cells][0] for p in (1, 2, 3)]
    mn, ma = statistics.mean(n), statistics.mean(a)
    print(
        f"  {cells:>11}: never {mn:.4f} +/- {statistics.stdev(n):.4f} s, "
        f"always {ma:.4f} +/- {statistics.stdev(a):.4f} s, "
        f"always is {100 * (mn - ma) / mn:.1f} % faster"
    )
print()
print("Peak resident set (MiB), by size and setting:")
for cells in (SMALL, BIG):
    for thp in ("never", "always"):
        rss = sorted({runs[(thp, p)][cells][2] for p in (1, 2, 3)})
        print(f"  {cells:>11} thp={thp:<6}: {rss}")
