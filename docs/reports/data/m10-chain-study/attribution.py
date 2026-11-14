"""Derived attribution of the M10 per-part counter study (issue #317 follow-up).

Every number the report's follow-up section quotes is computed here from the
raw files beside this script, so none of them is hand-carried:

  perfparts/perf-thp-<mode>-set<n>.csv   `perf stat -x,` blocks, one per part
  perfparts/parts-thp-<mode>-set<n>.txt  each run's own defects/seconds/gated
  chain/chain.txt                        `find` hops per defect

The union-find's own share is the `hash-full` minus `hash-lookup` difference:
the same node map and the same inserts, with the unions and the spanning test
switched on. That is the split `docs/reports/m10-baseline.md` already uses for
the #260 table.

Run from the repository root:  python3 -I docs/reports/data/m10-chain-study/attribution.py
"""

import glob
import os
import re

HERE = os.path.dirname(os.path.abspath(__file__))
LABEL = {"1000 10": "1e7", "1000 47": "4.7e7", "1000 100": "1e8"}
ORDER = ["1e7", "4.7e7", "1e8"]

# ---- raw ------------------------------------------------------------------
defects = {}  # label -> defects in the measured run
secs = {}  # (mode, part, label) -> seconds of the gated region
for path in sorted(glob.glob(os.path.join(HERE, "perfparts", "parts-thp-*.txt"))):
    mode = re.search(r"parts-thp-(\w+)-set", os.path.basename(path)).group(1)
    with open(path) as fh:
        for line in fh:
            if not line.startswith("part="):
                continue
            f = dict(kv.split("=", 1) for kv in line.split() if "=" in kv)
            lateral, _, layers = f["size"].split("x")
            label = LABEL[f"{lateral} {layers}"]
            defects[label] = int(f["defects"])
            secs[(mode, f["part"], label)] = float(f["secs"])
            assert f["gated"] == "yes", f"ungated run: {line}"

counts = {}  # (mode, event, part, label) -> count
for path in sorted(glob.glob(os.path.join(HERE, "perfparts", "perf-thp-*-set*.csv"))):
    mode = re.search(r"perf-thp-(\w+)-set", os.path.basename(path)).group(1)
    key = None
    with open(path) as fh:
        for line in fh:
            m = re.match(r"# part=(\S+) size=(\d+ \d+) thp=", line)
            if m:
                key = (m.group(1), LABEL[m.group(2)])
                continue
            if line.startswith("#") or key is None:
                continue
            p = line.strip().split(",")
            if len(p) < 3 or not p[2]:
                continue
            try:
                counts[(mode, p[2], key[0], key[1])] = float(p[0])
            except ValueError:
                pass  # <not supported> / <not counted>

hops = {}  # label -> hops per defect (mean)
with open(os.path.join(HERE, "chain", "chain.txt")) as fh:
    for line in fh:
        if not line.startswith("chain=hash"):
            continue
        f = dict(kv.split("=", 1) for kv in line.split() if "=" in kv)
        lateral, _, layers = f["size"].split("x")
        hops[LABEL[f"{lateral} {layers}"]] = float(f["steps_per_defect_mean"])


def per(mode, event, part, label):
    v = counts.get((mode, event, part, label))
    return None if v is None else v / defects[label]


def row(name, values, fmt="{:.1f}"):
    out = [(fmt.format(v) if v is not None else "n/a").rjust(11) for v in values]
    print(name.ljust(30), *out)


CYC, INS = "cycles", "instructions"
STALL = "cycle_activity.stalls_l2_miss"
WALK = "dtlb_load_misses.walk_completed"
PARTS = ["order", "add", "nb", "hash-lookup", "hash-full", "dense-lookup", "dense-full"]

print("defects in the measured sample:", {k: defects[k] for k in ORDER})
print()

for mode in ("never", "always"):
    print(f"################ THP {mode} ################")
    for event, fmt in ((CYC, "{:.1f}"), (INS, "{:.1f}"), (STALL, "{:.1f}"), (WALK, "{:.3f}")):
        print(f"-- {event} per defect")
        print("part".ljust(30), *[s.rjust(11) for s in ORDER])
        for part in PARTS:
            row(part, [per(mode, event, part, s) for s in ORDER], fmt)
        # the union-find's own share
        diff = []
        for s in ORDER:
            a, b = per(mode, event, "hash-full", s), per(mode, event, "hash-lookup", s)
            diff.append(None if a is None or b is None else a - b)
        row("union-find (full - lookup)", diff, fmt)
        print()

    print("-- growth of `add` from 1e7 to 1e8, in cycles per defect")
    g_cyc = per(mode, CYC, "add", "1e8") - per(mode, CYC, "add", "1e7")
    g_stall = per(mode, STALL, "add", "1e8") - per(mode, STALL, "add", "1e7")
    g_ins = per(mode, INS, "add", "1e8") - per(mode, INS, "add", "1e7")
    print(f"   cycles            +{g_cyc:9.1f}")
    print(f"   L2-miss stalls    +{g_stall:9.1f}  ({100 * g_stall / g_cyc:.0f} % of the cycle growth)")
    print(f"   instructions      +{g_ins:9.1f}  ({100 * g_ins / g_cyc:.0f} % of the cycle growth, at ~1 IPC)")
    print()

    print("-- union-find: cycles per `find` hop (its own share / hops per defect)")
    print("size".ljust(30), *[s.rjust(11) for s in ORDER])
    uf = [per(mode, CYC, "hash-full", s) - per(mode, CYC, "hash-lookup", s) for s in ORDER]
    row("union-find cycles/defect", uf)
    row("hops/defect (measured)", [hops[s] for s in ORDER], "{:.4f}")
    row("cycles per hop", [u / hops[s] for u, s in zip(uf, ORDER)])
    print()

print("################ THP always against never ################")
print("part".ljust(30), *[s.rjust(11) for s in ORDER])
for part in PARTS:
    saved = [per("never", CYC, part, s) - per("always", CYC, part, s) for s in ORDER]
    row(f"{part}: cycles saved", saved)
for part in ("add",):
    w = [per("never", WALK, part, s) - per("always", WALK, part, s) for s in ORDER]
    row(f"{part}: walks removed", w, "{:.3f}")
    saved = [per("never", CYC, part, s) - per("always", CYC, part, s) for s in ORDER]
    row(f"{part}: cycles per walk removed", [s / x for s, x in zip(saved, w)])
    pct = [
        100 * (per("never", CYC, part, s) - per("always", CYC, part, s)) / per("never", CYC, part, s)
        for s in ORDER
    ]
    row(f"{part}: per cent of cycles saved", pct, "{:.1f}")
print()

print("################ the bench replica against the library detector ################")
print("part".ljust(30), *[s.rjust(11) for s in ORDER])
for mode in ("never", "always"):
    rel = [
        100 * (per(mode, CYC, "hash-full", s) - per(mode, CYC, "add", s)) / per(mode, CYC, "add", s)
        for s in ORDER
    ]
    row(f"hash-full vs add, THP {mode} (%)", rel, "{:+.1f}")
print()

print("################ page walks by part, THP never (per defect) ################")
print("part".ljust(30), *[s.rjust(11) for s in ORDER])
for part in ("order", "add", "hash-lookup"):
    row(part, [per("never", WALK, part, s) for s in ORDER], "{:.3f}")
row(
    "union-find (full - lookup)",
    [per("never", WALK, "hash-full", s) - per("never", WALK, "hash-lookup", s) for s in ORDER],
    "{:.3f}",
)
row(
    "order + add (one defect, total)",
    [per("never", WALK, "order", s) + per("never", WALK, "add", s) for s in ORDER],
    "{:.3f}",
)
print()

print("################ seconds per defect in the gated region (us) ################")
for mode in ("never", "always"):
    print(f"-- THP {mode}")
    print("part".ljust(30), *[s.rjust(11) for s in ORDER])
    for part in PARTS:
        row(part, [secs[(mode, part, s)] / defects[s] * 1e6 for s in ORDER], "{:.4f}")
    print()
