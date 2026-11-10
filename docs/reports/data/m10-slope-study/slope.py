import glob, math, re, statistics, sys

root = "docs/reports/data/m10-slope-study/timing/"
rows = {}
for f in sorted(glob.glob(root + "thp-*-pass*.txt")):
    m = re.search(r"thp-(\w+)-pass(\d)", f)
    mode, p = m.group(1), int(m.group(2))
    data = []
    for line in open(f):
        if line.startswith("|"):
            c = [x.strip() for x in line.strip().strip("|").split("|")]
            cells = float(c[1]); t = float(c[4]); frac = float(c[7]); peak = c[8]
            data.append((cells, t, cells * frac, frac, peak, c[0]))
    rows[(mode, p)] = data

def endpoints(d):
    (c0, t0, d0, *_), (c1, t1, d1, *_) = d[0], d[-1]
    # slope of ln(time/sample) against ln(defects)
    s_def = math.log(t1 / t0) / math.log(d1 / d0)
    # per-defect cost against cells: 1 + ln(cost ratio)/ln(cells ratio)
    s_cells = 1 + math.log((t1 / d1) / (t0 / d0)) / math.log(c1 / c0)
    return s_def, s_cells

def ols(d):
    xs = [math.log(x[2]) for x in d]; ys = [math.log(x[1]) for x in d]
    mx, my = statistics.mean(xs), statistics.mean(ys)
    return sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sum((x - mx) ** 2 for x in xs)

print("mode pass | slope(time~defects, endpoints) slope(1+ln cost-ratio/ln cells-ratio) OLS-5pt")
by = {}
for k, d in sorted(rows.items()):
    a, b = endpoints(d); o = ols(d)
    by.setdefault(k[0], []).append((a, b, o))
    print(k, f"{a:.3f} {b:.3f} {o:.3f}")
for m, v in by.items():
    for i, name in enumerate(["endpoints(defects)", "endpoints(cells)", "OLS"]):
        xs = [x[i] for x in v]
        sd = statistics.stdev(xs) if len(xs) > 1 else float("nan")
        print(m, name, f"mean {statistics.mean(xs):.3f} sd {sd:.3f} range {min(xs):.3f}-{max(xs):.3f} n={len(xs)}")

print("\nus per defect, by size (mean of passes; min-max)")
for m in ("never", "always", "madvise"):
    ks = [k for k in rows if k[0] == m]
    print(m)
    for i in range(5):
        v = [rows[k][i][1] / rows[k][i][2] * 1e6 for k in ks]
        d0 = rows[ks[0]][i]
        print(f"  {d0[5]:>18} cells {d0[0]:.2e} defects/sample {d0[2]:.3e} us/defect {statistics.mean(v):.4f} ({min(v):.4f}-{max(v):.4f}) peakMiB {d0[4]}")

print("\nbit-identity (defect fraction column, THP never vs always, each pass):")
for p in (1, 2, 3):
    a = [x[3] for x in rows[("never", p)]]; b = [x[3] for x in rows[("always", p)]]
    print(p, a == b, a if a == b else (a, b))
a = [x[3] for x in rows[("never", 1)]]; c = [x[3] for x in rows[("madvise", 1)]]
print("madvise vs never", a == c)
# across passes also
print("all passes equal:", all([x[3] for x in rows[k]] == a for k in rows))
