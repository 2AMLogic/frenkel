"""Per-part counters of the M10 percolation study (issue #317 follow-up).

Reads what `scripts/m10-study/run.sh perfparts` wrote and prints, per THP
setting, one table per event: the count per defect for each breakdown part at
each lattice size.

The driver and the example's `part` subcommand have since been removed from
`main`; both are available at commit `dd50fbc`.

`perf stat` counts a whole process, so each part ran alone in its own process
with the counters gated to the measured region (`--delay=-1` plus `--control`).
The `none` row is the control: the same setup with an empty gated region, so it
is the gate's own overhead and every other row should be read above it.

Run from the repository root:  python3 -I docs/reports/data/m10-chain-study/perfparts.py
"""

import collections
import glob
import os
import re

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "perfparts")
SIZES = ["1000 10", "1000 47", "1000 100"]
LABEL = {"1000 10": "1e7", "1000 47": "4.7e7", "1000 100": "1e8"}
PARTS = [
    "none",
    "order",
    "add",
    "nb",
    "hash-lookup",
    "hash-full",
    "dense-lookup",
    "dense-full",
]

# ---- the programs' own lines: defects, seconds, and whether the gate armed ----
# part=add size=1000x1000x47 cells=47000000 samples=1 defects=... secs=... gated=yes
timing = {}  # (mode, part, size_label) -> dict of fields
ungated = []
for path in sorted(glob.glob(os.path.join(ROOT, "parts-thp-*.txt"))):
    mode = re.search(r"parts-thp-(\w+)-set", os.path.basename(path)).group(1)
    with open(path) as fh:
        for line in fh:
            if not line.startswith("part="):
                continue
            f = dict(kv.split("=", 1) for kv in line.split() if "=" in kv)
            lateral, _, layers = f["size"].split("x")
            label = LABEL.get(f"{lateral} {layers}", f["size"])
            timing[(mode, f["part"], label)] = f
            if f.get("gated") != "yes":
                ungated.append((mode, f["part"], label))

if ungated:
    print("!! ungated runs (counters cover the whole process; subtract `none`):")
    for u in ungated:
        print("    ", u)
    print()

# ---- the counters, attributed by the marker line that precedes each block ----
counts = collections.defaultdict(dict)  # (mode, event) -> (part, label) -> value
for path in sorted(glob.glob(os.path.join(ROOT, "perf-thp-*-set*.csv"))):
    mode = re.search(r"perf-thp-(\w+)-set", os.path.basename(path)).group(1)
    key = None
    with open(path) as fh:
        for line in fh:
            marker = re.match(r"# part=(\S+) size=(\d+ \d+) thp=(\w+) set=", line)
            if marker:
                key = (marker.group(1), LABEL.get(marker.group(2), marker.group(2)))
                continue
            if line.startswith("#") or key is None:
                continue
            p = line.strip().split(",")
            if len(p) < 3 or not p[2]:
                continue
            try:
                value = float(p[0])
            except ValueError:
                value = None  # <not supported> / <not counted>
            counts[(mode, p[2])][key] = value

events = sorted({e for _, e in counts})
for mode in ("never", "always"):
    rows = [e for e in events if (mode, e) in counts]
    if not rows:
        continue
    print(f"=== THP {mode}: counts per defect ===")
    for event in rows:
        print(f"-- {event}")
        print("part".ljust(14), *[LABEL[s].rjust(12) for s in SIZES])
        for part in PARTS:
            out = []
            for s in SIZES:
                label = LABEL[s]
                v = counts[(mode, event)].get((part, label))
                t = timing.get((mode, part, label))
                if v is None or t is None:
                    out.append("n/a".rjust(12))
                else:
                    out.append(f"{v / float(t['defects']):.4f}".rjust(12))
            print(part.ljust(14), *out)
        print()

print("=== seconds and us/defect, as measured in the gated region ===")
for mode in ("never", "always"):
    present = [p for p in PARTS if any((mode, p, LABEL[s]) in timing for s in SIZES)]
    if not present:
        continue
    print(f"-- THP {mode}")
    print("part".ljust(14), *[LABEL[s].rjust(12) for s in SIZES])
    for part in present:
        out = []
        for s in SIZES:
            t = timing.get((mode, part, LABEL[s]))
            out.append(("n/a" if t is None else t["us_per_defect"]).rjust(12))
        print(part.ljust(14), *out)
    print()
