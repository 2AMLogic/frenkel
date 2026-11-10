import glob, re, collections
root = "docs/reports/data/m10-slope-study/perf/"
DEF = [21880.0 * 20, 187900.0 * 10, 1.535e6 * 8, 4.845e6 * 4, 1.320e7 * 6]  # defects/sample x samples (approx, from timing frac*cells)
# exact: frac*cells
cells = [1e5, 998560, 1e7, 2e7, 4.7e7]; frac = [0.2188, 0.18818, 0.15352, 0.24224, 0.28087]; ns = [20, 10, 8, 4, 6]
DEF = [c * f * n for c, f, n in zip(cells, frac, ns)]
labels = ["1e5", "1e6", "1e7", "2e7", "4.7e7"]
res = collections.defaultdict(dict)  # (mode,event) -> size idx -> count
for f in sorted(glob.glob(root + "perf-thp-*-set*.csv")):
    mode = re.search(r"thp-(\w+)-set", f).group(1)
    i = -1
    for line in open(f):
        if line.startswith("# started"):
            i += 1; continue
        p = line.strip().split(",")
        if len(p) < 3 or not p[2]: continue
        ev = p[2]
        try: v = float(p[0])
        except ValueError: v = None  # <not supported> / <not counted>
        res[(mode, ev)][i] = (v, p[0])
evs = sorted({e for _, e in res})
for mode in ("never", "always"):
    print("==", mode, "(counts per defect; defects = sum over samples of frac*cells)")
    print("event".ljust(36), *[l.rjust(10) for l in labels])
    for e in evs:
        row = res.get((mode, e), {})
        cells_ = []
        for i in range(5):
            v = row.get(i)
            cells_.append(("n/a" if v is None or v[0] is None else f"{v[0]/DEF[i]:.3f}").rjust(10))
        print(e.ljust(36), *cells_)
