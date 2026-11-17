//! M10 baseline (issue #214): the percolation occupation sweep, and an
//! independent 2-D site-percolation threshold check.
//!
//! ```text
//! # one lattice size per process, so the peak resident set (VmHWM) is the
//! # size's own; prints one table row
//! cargo run --release --example m10_percolation_sweep -- sweep LATERAL LAYERS SAMPLES [face|edge|corner]
//!
//! # bench-local Newman-Ziff on the 2-D square lattice, threshold 0.592746
//! cargo run --release --example m10_percolation_sweep -- threshold RUNS [L ...]
//! ```
//!
//! `sweep` runs `frenkel::percolation::run_sample` on one thread
//! (`a0` = 1 nm, `Source::Assumed`, `docs/data-provenance.md`) and reports wall
//! clock per sample, defects at breakdown and peak memory read from
//! `/proc/self/status` (Linux only; `n/a` elsewhere). A lattice the library
//! refuses (`LatticeError::TooManyCells`) is printed as refused.
//!
//! `breakdown` (issue #260) splits the per-defect cost of one sample into the
//! defect order (`DefectOrder`), the node-map lookups and the union-find, by
//! replaying the same defect order through bench-local copies of the detector
//! with the node map as a hash map (the library's) or as a dense array, with
//! and without the union-find. See `docs/reports/m10-baseline.md`.
//!
//! ```text
//! cargo run --release --example m10_percolation_sweep -- breakdown LATERAL LAYERS SAMPLES
//! ```
//!
//! `defects`, `part` and `chain` (issue #317, operator ruling of 2026-11-10)
//! serve the per-part counter study. `perf stat` counts a whole process, so
//! `breakdown` — setup plus seven parts in one process — cannot attribute a
//! counter to a part. `part` runs one part alone in its process and gates the
//! counters to it through `perf stat --control=fifo:... --delay=-1`, whose
//! FIFOs it reads from `PERF_CTL_FIFO` and `PERF_ACK_FIFO`; with those unset it
//! simply times the part and reports `gated=no`. `chain` counts the union-find
//! `find` hops per defect (mean, p99 and the whole histogram) on both node
//! maps. `defects` prints the per-sample defect counts so that `part` and
//! `chain` need not run a full sample before measuring; the parts that reach
//! breakdown assert the count they were handed.
//!
//! ```text
//! cargo run --release --example m10_percolation_sweep -- defects LATERAL LAYERS SAMPLES
//! cargo run --release --example m10_percolation_sweep -- part LATERAL LAYERS SAMPLES PART [DEFECTS_CSV]
//! cargo run --release --example m10_percolation_sweep -- chain LATERAL LAYERS SAMPLES [DEFECTS_CSV]
//! ```
//!
//! `PART` is `order`, `add`, `nb`, `hash-lookup`, `hash-full`, `dense-lookup`
//! or `dense-full`. See `docs/reports/m10-baseline.md`.
//!
//! `variants` (issue #317) times bench-local alternatives (interleaved
//! `parent`/`size`, a union-find indexed by cell with no node map, in row-major,
//! 4x4x4-tiled, 8x8x8-tiled and Morton layouts, software prefetch (of the
//! slot, and of it and its neighbours) along the known defect order, and the
//! defect order on an open-addressing swap table with its buckets prefetched)
//! and asserts each gives the library's breakdown defect and order.
//!
//! ```text
//! cargo run --release --example m10_percolation_sweep -- variants LATERAL LAYERS SAMPLES [D1,D2,D3]
//! ```
//!
//! `landed` (issue #334) times the two detector paths that
//! `frenkel::percolation::run_sample` chooses between, each as a whole sample
//! (order, detector and breakdown path), on one lattice, and asserts that the
//! results are identical. It is how the crossover `PREFETCH_MIN_CELLS` was
//! measured.
//!
//! ```text
//! cargo run --release --example m10_percolation_sweep -- landed LATERAL LAYERS SAMPLES
//! ```
//!
//! `threshold` does not use the library: `Lattice` has no 2-D spanning case.
//! It adds sites to an `L x L` square lattice in random order (Newman and
//! Ziff, Phys. Rev. Lett. 85, 4104 (2000), arXiv:cond-mat/0005264), joins
//! nearest neighbours with union-find, and records the occupation fraction
//! `n / L^2` at which the top and bottom rows first connect. The mean over
//! runs estimates `p_c(L)`; `p_c(L) - p_c = A L^(-1/nu)` with the exact 2-D
//! `nu = 4/3`, so a weighted straight-line fit of the means against
//! `L^(-3/4)` has the extrapolated threshold as its intercept.
//! The random numbers are `frenkel::rng` streams: one per run, keyed on
//! `(seed, run, 0)` with a seed derived from `L`, so no two sizes share a stream.

use std::collections::HashMap;
use std::fs::{File, OpenOptions};
use std::hash::{BuildHasherDefault, Hasher};
use std::hint::black_box;
use std::io::{BufRead, BufReader, Write};
use std::time::Instant;

use frenkel::lattice::{Lattice, NeighbourRule};
use frenkel::percolation::{run_sample, run_sample_on, DefectOrder, Detector, DetectorPath};
use frenkel::rng::{self, ParticleRng};
use frenkel::stats::summary::mean_and_standard_error;
use frenkel::testing::lattice_with;

mod m10_common;
use m10_common::peak_rss_mib;

/// Published 2-D site-percolation threshold, square lattice, nearest
/// neighbours. Newman and Ziff (2000) and later work; see
/// `docs/data-provenance.md`.
const PC_2D: f64 = 0.592_746;
const NU_2D: f64 = 4.0 / 3.0;

fn lattice(lateral: u32, layers: u32) -> Result<Lattice, frenkel::lattice::LatticeError> {
    lattice_with(1.0e-9, lateral, layers)
}

fn sweep(args: &[String]) {
    let lateral: u32 = args[0].parse().expect("lateral");
    let layers: u32 = args[1].parse().expect("layers");
    let samples: u32 = args[2].parse().expect("samples");
    let rule = match args.get(3).map_or("face", String::as_str) {
        "face" => NeighbourRule::Face,
        "edge" => NeighbourRule::ALL[1],
        "corner" => NeighbourRule::ALL[2],
        other => panic!("unknown rule {other}"),
    };
    let l = match lattice(lateral, layers) {
        Ok(l) => l,
        Err(e) => {
            println!("{lateral} x {lateral} x {layers}: refused: {e}");
            return;
        }
    };
    let cells = u64::from(l.cell_count());
    let mut secs = Vec::new();
    let mut defects = 0u64;
    for s in 0..samples {
        let t = Instant::now();
        let r = run_sample(&l, rule, 1, s);
        secs.push(t.elapsed().as_secs_f64());
        defects += u64::from(r.defects);
    }
    #[allow(clippy::cast_precision_loss)]
    let mean = secs.iter().sum::<f64>() / secs.len() as f64;
    let min = secs.iter().copied().fold(f64::INFINITY, f64::min);
    let max = secs.iter().copied().fold(0.0, f64::max);
    #[allow(clippy::cast_precision_loss)]
    let frac = defects as f64 / f64::from(samples) / cells as f64;
    let rss = peak_rss_mib().map_or("n/a".to_string(), |m| format!("{m:.0}"));
    println!(
        "| {lateral} x {lateral} x {layers} | {cells} | {rule:?} | {samples} | {mean:.4} | \
         {min:.4} | {max:.4} | {frac:.5} | {rss} |"
    );
}

/// Bench-local copy of the library's `CellHasher` (Fibonacci hashing).
#[derive(Default, Clone, Copy)]
struct CellHasher(u64);

impl Hasher for CellHasher {
    fn write(&mut self, bytes: &[u8]) {
        for &b in bytes {
            self.write_u64(u64::from(b));
        }
    }
    fn write_u32(&mut self, n: u32) {
        self.write_u64(u64::from(n));
    }
    fn write_u64(&mut self, n: u64) {
        self.0 = (self.0 ^ n).wrapping_mul(0x9E37_79B9_7F4A_7C15);
    }
    fn finish(&self) -> u64 {
        self.0 ^ (self.0 >> 32)
    }
}

/// Cell -> node storage of the bench-local detector.
trait NodeStore {
    fn get(&self, cell: u32) -> Option<u32>;
    fn insert(&mut self, cell: u32, id: u32);
}

struct HashNodes(HashMap<u32, u32, BuildHasherDefault<CellHasher>>);

impl NodeStore for HashNodes {
    fn get(&self, cell: u32) -> Option<u32> {
        self.0.get(&cell).copied()
    }
    fn insert(&mut self, cell: u32, id: u32) {
        self.0.insert(cell, id);
    }
}

/// One `u32` per cell, `u32::MAX` for "not defective". Node ids are defects
/// plus 2, so they stay below `u32::MAX` for every size measured here.
struct DenseNodes(Vec<u32>);

impl NodeStore for DenseNodes {
    fn get(&self, cell: u32) -> Option<u32> {
        let v = self.0[cell as usize];
        (v != u32::MAX).then_some(v)
    }
    fn insert(&mut self, cell: u32, id: u32) {
        self.0[cell as usize] = id;
    }
}

fn uf_find(parent: &mut [u32], mut x: u32) -> u32 {
    while parent[x as usize] != x {
        let g = parent[parent[x as usize] as usize];
        parent[x as usize] = g;
        x = g;
    }
    x
}

fn uf_union(parent: &mut [u32], size: &mut [u32], a: u32, b: u32) {
    let (ra, rb) = (uf_find(parent, a), uf_find(parent, b));
    if ra != rb {
        let (big, small) = if size[ra as usize] >= size[rb as usize] {
            (ra, rb)
        } else {
            (rb, ra)
        };
        parent[small as usize] = big;
        size[big as usize] += size[small as usize];
    }
}

/// The library's detector over a chosen node store; `uf` false skips every
/// union and the spanning test (lookups and inserts only). Returns seconds
/// and whether the electrodes ended connected.
fn replay<N: NodeStore>(
    lattice: &Lattice,
    rule: NeighbourRule,
    mut node: N,
    order: &[u32],
    uf: bool,
    gate: &mut PerfGate,
) -> (f64, bool) {
    let mut parent: Vec<u32> = vec![0, 1];
    let mut size: Vec<u32> = vec![1, 1];
    let mut broken = false;
    let mut sink = 0u32;
    gate.enable();
    let t = Instant::now();
    for &cell in order {
        let id = u32::try_from(parent.len()).expect("ids");
        parent.push(id);
        size.push(1);
        node.insert(cell, id);
        if uf && lattice.touches_top(cell) {
            uf_union(&mut parent, &mut size, id, 0);
        }
        if uf && lattice.touches_bottom(cell) {
            uf_union(&mut parent, &mut size, id, 1);
        }
        for nb in lattice.neighbours(cell, rule) {
            if let Some(other) = node.get(nb) {
                if uf {
                    uf_union(&mut parent, &mut size, id, other);
                } else {
                    sink ^= other;
                }
            }
        }
        if uf && !broken {
            broken = uf_find(&mut parent, 0) == uf_find(&mut parent, 1);
        }
    }
    black_box(sink);
    let secs = t.elapsed().as_secs_f64();
    gate.disable();
    (secs, broken)
}

fn breakdown(args: &[String]) {
    let lateral: u32 = args[0].parse().expect("lateral");
    let layers: u32 = args[1].parse().expect("layers");
    let samples: u32 = args[2].parse().expect("samples");
    let rule = NeighbourRule::Face;
    let l = lattice(lateral, layers).expect("lattice");
    let cells = l.cell_count();
    // seconds summed over samples, per part
    let mut sum = [0.0f64; 8];
    let mut defects = 0u64;
    for s in 0..samples {
        let t = Instant::now();
        let r = run_sample(&l, rule, 1, s);
        sum[0] += t.elapsed().as_secs_f64();
        let full = r.defects;
        defects += u64::from(full);
        // 1: defect order alone, k draws, stored
        let mut order = Vec::with_capacity(full as usize);
        let t = Instant::now();
        order.extend(DefectOrder::new(1, s, cells).take(full as usize));
        sum[1] += t.elapsed().as_secs_f64();
        // 2: library Detector::add over the stored order
        let mut d = Detector::new(l, rule);
        let t = Instant::now();
        for &c in &order {
            d.add(c);
        }
        sum[2] += t.elapsed().as_secs_f64();
        assert!(d.is_broken_down() && d.defect_count() == full);
        // 3: neighbour enumeration only (no node storage, no union-find)
        let t = Instant::now();
        let mut acc = 0u32;
        for &c in &order {
            for nb in l.neighbours(c, rule) {
                acc ^= nb;
            }
            acc ^= u32::from(l.touches_top(c)) ^ u32::from(l.touches_bottom(c));
        }
        black_box(acc);
        sum[3] += t.elapsed().as_secs_f64();
        // 4/5: hash node map, lookups only / full; 6/7: dense, lookups only / full
        let hash = || HashNodes(HashMap::default());
        let dense = || DenseNodes(vec![u32::MAX; cells as usize]);
        let off = &mut PerfGate::off();
        sum[4] += replay(&l, rule, hash(), &order, false, off).0;
        let (t5, b5) = replay(&l, rule, hash(), &order, true, off);
        sum[5] += t5;
        sum[6] += replay(&l, rule, dense(), &order, false, off).0;
        let (t7, b7) = replay(&l, rule, dense(), &order, true, off);
        sum[7] += t7;
        assert!(b5 && b7, "replay must reach breakdown");
    }
    #[allow(clippy::cast_precision_loss)]
    let per = |x: f64| x / defects as f64 * 1e6;
    let rss = peak_rss_mib().map_or("n/a".to_string(), |m| format!("{m:.0}"));
    println!(
        "| {lateral} x {lateral} x {layers} | {cells} | {samples} | {defects} | {:.4} | {:.4} | \
         {:.4} | {:.4} | {:.4} | {:.4} | {:.4} | {:.4} | {rss} |",
        per(sum[0]),
        per(sum[1]),
        per(sum[2]),
        per(sum[3]),
        per(sum[4]),
        per(sum[5]),
        per(sum[6]),
        per(sum[7]),
    );
}

// ---------------------------------------------------------------------------
// Issue #317, operator ruling of 2026-11-10: per-part counters, and the
// union-find chain length. Both live here and not in `src/`: the ruling is a
// measurement, and nothing under `crates/*/src` changes for it.
// ---------------------------------------------------------------------------

/// A `perf stat --control=fifo:<ctl>,<ack> --delay=-1` gate.
///
/// `perf stat` counts a whole process, so a `breakdown` run that does its
/// setup and then seven parts in one process cannot attribute a counter to one
/// part. With the driver's FIFOs named in `PERF_CTL_FIFO` and `PERF_ACK_FIFO`
/// the measured region turns the counters on and off itself, and the setup
/// around it (the defect order, and `run_sample` when the defect counts are not
/// supplied) is not counted. Each FIFO is opened read-write, which never blocks
/// on a FIFO, so a driver that failed to start `perf` cannot wedge the run; with
/// the variables unset the gate does nothing and the caller reports `gated=no`.
struct PerfGate {
    ctl: Option<File>,
    ack: Option<BufReader<File>>,
}

impl PerfGate {
    fn from_env() -> Self {
        let open = |var: &str| {
            let path = std::env::var(var).ok()?;
            match OpenOptions::new().read(true).write(true).open(&path) {
                Ok(f) => Some(f),
                Err(e) => {
                    eprintln!("perf gate: {var}={path} not usable: {e}");
                    None
                }
            }
        };
        let ctl = open("PERF_CTL_FIFO");
        let ack = open("PERF_ACK_FIFO").map(BufReader::new);
        PerfGate { ctl, ack }
    }

    /// A gate that is never armed, for the callers that are not under `perf`.
    fn off() -> Self {
        PerfGate {
            ctl: None,
            ack: None,
        }
    }

    fn gated(&self) -> bool {
        self.ctl.is_some()
    }

    /// Send one command and wait for `perf`'s `ack`, so counting is already on
    /// (or already off) by the time this returns.
    fn send(&mut self, cmd: &str) {
        let Some(ctl) = self.ctl.as_mut() else {
            return;
        };
        if let Err(e) = writeln!(ctl, "{cmd}").and_then(|()| ctl.flush()) {
            eprintln!("perf gate: could not send {cmd}: {e}");
            return;
        }
        if let Some(ack) = self.ack.as_mut() {
            let mut line = String::new();
            match ack.read_line(&mut line) {
                Ok(0) => eprintln!("perf gate: ack fifo closed on {cmd}"),
                Ok(_) => {}
                Err(e) => eprintln!("perf gate: no ack for {cmd}: {e}"),
            }
        }
    }

    fn enable(&mut self) {
        self.send("enable");
    }

    fn disable(&mut self) {
        self.send("disable");
    }
}

/// Defects at breakdown for each of `samples` samples of one lattice.
///
/// `run_sample` is deterministic in `(seed, sample)`, so the driver reads these
/// once per size and passes them to `part` and `chain`, which then do not pay
/// for a full sample before measuring their own part. The parts that reach
/// breakdown themselves (`add`, `hash-full`, `dense-full`, and `chain`) assert
/// the count they were given, so a stale number fails the run rather than
/// quietly shortening the order.
fn defect_counts(args: &[String]) {
    let lateral: u32 = args[0].parse().expect("lateral");
    let layers: u32 = args[1].parse().expect("layers");
    let samples: u32 = args[2].parse().expect("samples");
    let l = lattice(lateral, layers).expect("lattice");
    let counts: Vec<String> = (0..samples)
        .map(|s| {
            run_sample(&l, NeighbourRule::Face, 1, s)
                .defects
                .to_string()
        })
        .collect();
    println!("{}", counts.join(","));
}

/// Per-sample defect counts, from the driver's CSV when it supplied one.
fn resolve_defects(l: &Lattice, samples: u32, csv: Option<&String>) -> Vec<u32> {
    match csv {
        Some(c) => {
            let v: Vec<u32> = c
                .split(',')
                .map(|x| x.trim().parse().expect("defect count"))
                .collect();
            assert_eq!(
                v.len(),
                samples as usize,
                "one defect count per sample is needed"
            );
            v
        }
        None => (0..samples)
            .map(|s| run_sample(l, NeighbourRule::Face, 1, s).defects)
            .collect(),
    }
}

/// One part of the `breakdown` split, alone in its process, with the counters
/// gated to the part (issue #317, operator ruling of 2026-11-10, item 1).
///
/// The parts are the columns of the report's "Percolation cost per defect, by
/// part" table, so a counter here is comparable with the timing there:
///
/// | part | what is measured |
/// |---|---|
/// | `order` | the `DefectOrder` draws alone |
/// | `add` | the library `Detector::add` over the stored order |
/// | `nb` | neighbour enumeration alone, no node map and no union-find |
/// | `hash-lookup` / `hash-full` | bench-local detector on the hash node map, lookups only / with the union-find |
/// | `dense-lookup` / `dense-full` | the same on a dense node map |
///
/// Allocation of the node map and of the detector happens outside the gate,
/// exactly as it happens outside `breakdown`'s timers.
fn part(args: &[String]) {
    let lateral: u32 = args[0].parse().expect("lateral");
    let layers: u32 = args[1].parse().expect("layers");
    let samples: u32 = args[2].parse().expect("samples");
    let which = args[3].as_str();
    let rule = NeighbourRule::Face;
    let l = lattice(lateral, layers).expect("lattice");
    let cells = l.cell_count();
    let counts = resolve_defects(&l, samples, args.get(4));
    let mut gate = PerfGate::from_env();
    let mut secs = 0.0f64;
    let mut defects = 0u64;
    // Samples whose defect count the part itself confirmed by reaching breakdown.
    let mut verified = 0u32;

    for (s, &full) in (0..samples).zip(counts.iter()) {
        defects += u64::from(full);
        let mut order = Vec::with_capacity(full as usize);
        order.extend(DefectOrder::new(1, s, cells).take(full as usize));
        assert_eq!(
            order.len(),
            full as usize,
            "the order is shorter than the defect count"
        );
        match which {
            // Control: the setup runs, the gated region is empty. Under a
            // working gate its counts are the gate's own overhead (near zero);
            // with no gate they are the setup cost, which is then the
            // subtrahend that recovers a part from its whole-process counts.
            "none" => {
                gate.enable();
                gate.disable();
            }
            "order" => {
                let mut buf = Vec::with_capacity(full as usize);
                gate.enable();
                let t = Instant::now();
                buf.extend(DefectOrder::new(1, s, cells).take(full as usize));
                secs += t.elapsed().as_secs_f64();
                gate.disable();
                assert_eq!(buf, order, "the draws must be reproducible");
            }
            "add" => {
                let mut d = Detector::new(l, rule);
                gate.enable();
                let t = Instant::now();
                for &c in &order {
                    d.add(c);
                }
                secs += t.elapsed().as_secs_f64();
                gate.disable();
                assert!(
                    d.is_broken_down() && d.defect_count() == full,
                    "the supplied defect count does not reach breakdown"
                );
                verified += 1;
            }
            "nb" => {
                gate.enable();
                let t = Instant::now();
                let mut acc = 0u32;
                for &c in &order {
                    for nb in l.neighbours(c, rule) {
                        acc ^= nb;
                    }
                    acc ^= u32::from(l.touches_top(c)) ^ u32::from(l.touches_bottom(c));
                }
                black_box(acc);
                secs += t.elapsed().as_secs_f64();
                gate.disable();
            }
            "hash-lookup" | "hash-full" => {
                let uf = which.ends_with("full");
                let node = HashNodes(HashMap::default());
                let (t, broken) = replay(&l, rule, node, &order, uf, &mut gate);
                secs += t;
                if uf {
                    assert!(broken, "the replay must reach breakdown");
                    verified += 1;
                }
            }
            "dense-lookup" | "dense-full" => {
                let uf = which.ends_with("full");
                let node = DenseNodes(vec![u32::MAX; cells as usize]);
                let (t, broken) = replay(&l, rule, node, &order, uf, &mut gate);
                secs += t;
                if uf {
                    assert!(broken, "the replay must reach breakdown");
                    verified += 1;
                }
            }
            _ => {
                eprintln!(
                    "unknown part {which}: none | order | add | nb | \
                     hash-lookup | hash-full | dense-lookup | dense-full"
                );
                return;
            }
        }
    }

    #[allow(clippy::cast_precision_loss)]
    let per = secs / defects as f64 * 1e6;
    let rss = peak_rss_mib().map_or("n/a".to_string(), |m| format!("{m:.0}"));
    println!(
        "part={which} size={lateral}x{lateral}x{layers} cells={cells} samples={samples} \
         defects={defects} secs={secs:.4} us_per_defect={per:.4} rss_mib={rss} gated={} \
         verified={verified}",
        if gate.gated() { "yes" } else { "no" }
    );
}

/// Histograms of the union-find `find` hops (issue #317, operator ruling of
/// 2026-11-10, item 2).
#[derive(Default)]
struct ChainStats {
    /// `h[v]` = defects whose insertion walked `v` parent hops in total.
    per_defect: Vec<u64>,
    /// `h[v]` = `find` calls that walked `v` parent hops.
    per_find: Vec<u64>,
    finds: u64,
    steps: u64,
    broken: bool,
}

fn bump(h: &mut Vec<u64>, v: usize) {
    if v >= h.len() {
        h.resize(v + 1, 0);
    }
    h[v] += 1;
}

#[allow(clippy::cast_precision_loss)]
fn hist_mean(h: &[u64], total: u64) -> f64 {
    if total == 0 {
        return 0.0;
    }
    let sum: u64 = h
        .iter()
        .enumerate()
        .map(|(v, &c)| u64::try_from(v).expect("bucket") * c)
        .sum();
    sum as f64 / total as f64
}

/// Nearest-rank `q`-quantile of a histogram indexed by its value.
#[allow(
    clippy::cast_precision_loss,
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss
)]
fn hist_quantile(h: &[u64], total: u64, q: f64) -> usize {
    if total == 0 {
        return 0;
    }
    let want = (((total as f64) * q).ceil() as u64).max(1);
    let mut acc = 0u64;
    for (v, &c) in h.iter().enumerate() {
        acc += c;
        if acc >= want {
            return v;
        }
    }
    h.len().saturating_sub(1)
}

/// `uf_find`'s loop, returning the hops it walked as well as the root. The
/// hops, the path-halving writes and their order are `uf_find`'s exactly, so
/// counting them does not change the structure being measured.
fn uf_find_hops(parent: &mut [u32], mut x: u32) -> (u32, usize) {
    let mut hops = 0usize;
    while parent[x as usize] != x {
        let g = parent[parent[x as usize] as usize];
        parent[x as usize] = g;
        x = g;
        hops += 1;
    }
    (x, hops)
}

fn find_counted(parent: &mut [u32], x: u32, st: &mut ChainStats, acc: &mut usize) -> u32 {
    let (root, hops) = uf_find_hops(parent, x);
    st.finds += 1;
    st.steps += hops as u64;
    bump(&mut st.per_find, hops);
    *acc += hops;
    root
}

fn union_counted(
    parent: &mut [u32],
    size: &mut [u32],
    a: u32,
    b: u32,
    st: &mut ChainStats,
    acc: &mut usize,
) {
    let ra = find_counted(parent, a, st, acc);
    let rb = find_counted(parent, b, st, acc);
    if ra != rb {
        let (big, small) = if size[ra as usize] >= size[rb as usize] {
            (ra, rb)
        } else {
            (rb, ra)
        };
        parent[small as usize] = big;
        size[big as usize] += size[small as usize];
    }
}

/// `replay` with `uf` true and the `find` hops counted. The union order is
/// `replay`'s, so the histograms describe the library's union-find too: a chain
/// length follows from the union order, which the defect order and the lattice
/// fix, and not from the node map. `chain` reports both node maps so that
/// identity is measured and not merely argued.
fn replay_counted<N: NodeStore>(
    lattice: &Lattice,
    rule: NeighbourRule,
    mut node: N,
    order: &[u32],
) -> ChainStats {
    let mut st = ChainStats::default();
    let mut parent: Vec<u32> = vec![0, 1];
    let mut size: Vec<u32> = vec![1, 1];
    for &cell in order {
        let mut acc = 0usize;
        let id = u32::try_from(parent.len()).expect("ids");
        parent.push(id);
        size.push(1);
        node.insert(cell, id);
        if lattice.touches_top(cell) {
            union_counted(&mut parent, &mut size, id, 0, &mut st, &mut acc);
        }
        if lattice.touches_bottom(cell) {
            union_counted(&mut parent, &mut size, id, 1, &mut st, &mut acc);
        }
        for nb in lattice.neighbours(cell, rule) {
            if let Some(other) = node.get(nb) {
                union_counted(&mut parent, &mut size, id, other, &mut st, &mut acc);
            }
        }
        if !st.broken {
            let r0 = find_counted(&mut parent, 0, &mut st, &mut acc);
            let r1 = find_counted(&mut parent, 1, &mut st, &mut acc);
            st.broken = r0 == r1;
        }
        bump(&mut st.per_defect, acc);
    }
    st
}

/// Union-find chain length per defect (issue #317, operator ruling of
/// 2026-11-10, item 2): the mean and p99 of the parent hops walked, per defect
/// and per `find` call, at one lattice size. A count, not a time, so it does
/// not depend on the huge-page setting or on the host being quiet.
fn chain(args: &[String]) {
    let lateral: u32 = args[0].parse().expect("lateral");
    let layers: u32 = args[1].parse().expect("layers");
    let samples: u32 = args[2].parse().expect("samples");
    let rule = NeighbourRule::Face;
    let l = lattice(lateral, layers).expect("lattice");
    let cells = l.cell_count();
    let counts = resolve_defects(&l, samples, args.get(3));

    for map in ["hash", "dense"] {
        let mut total = ChainStats::default();
        let mut defects = 0u64;
        for (s, &full) in (0..samples).zip(counts.iter()) {
            defects += u64::from(full);
            let mut order = Vec::with_capacity(full as usize);
            order.extend(DefectOrder::new(1, s, cells).take(full as usize));
            let st = if map == "hash" {
                replay_counted(&l, rule, HashNodes(HashMap::default()), &order)
            } else {
                replay_counted(&l, rule, DenseNodes(vec![u32::MAX; cells as usize]), &order)
            };
            assert!(
                st.broken,
                "the replay must reach breakdown: the supplied defect count is wrong"
            );
            total.finds += st.finds;
            total.steps += st.steps;
            total.broken = true;
            for (v, &c) in st.per_defect.iter().enumerate() {
                if c > 0 {
                    if v >= total.per_defect.len() {
                        total.per_defect.resize(v + 1, 0);
                    }
                    total.per_defect[v] += c;
                }
            }
            for (v, &c) in st.per_find.iter().enumerate() {
                if c > 0 {
                    if v >= total.per_find.len() {
                        total.per_find.resize(v + 1, 0);
                    }
                    total.per_find[v] += c;
                }
            }
        }
        #[allow(clippy::cast_precision_loss)]
        let finds_per_defect = total.finds as f64 / defects as f64;
        let rss = peak_rss_mib().map_or("n/a".to_string(), |m| format!("{m:.0}"));
        println!(
            "chain={map} size={lateral}x{lateral}x{layers} cells={cells} samples={samples} \
             defects={defects} finds={} steps={} \
             steps_per_defect_mean={:.4} steps_per_defect_p99={} steps_per_defect_max={} \
             steps_per_find_mean={:.4} steps_per_find_p99={} steps_per_find_max={} \
             finds_per_defect_mean={finds_per_defect:.4} rss_mib={rss}",
            total.finds,
            total.steps,
            hist_mean(&total.per_defect, defects),
            hist_quantile(&total.per_defect, defects, 0.99),
            total.per_defect.len().saturating_sub(1),
            hist_mean(&total.per_find, total.finds),
            hist_quantile(&total.per_find, total.finds, 0.99),
            total.per_find.len().saturating_sub(1),
        );
        // The full histogram, so the report is not limited to two quantiles.
        let hist: Vec<String> = total
            .per_defect
            .iter()
            .enumerate()
            .filter(|(_, &c)| c > 0)
            .map(|(v, &c)| format!("{v}:{c}"))
            .collect();
        println!("chain_hist={map} per_defect {}", hist.join(" "));
    }
}

/// Cell -> slot of the bench-local cell-indexed detector. Every layout is
/// `slot = tx[x] + ty[y] + tz[z]` (three small, cache-resident tables), so the
/// index cost is the same for all of them and only the placement differs.
struct Layout {
    tx: Vec<usize>,
    ty: Vec<usize>,
    tz: Vec<usize>,
    slots: usize,
}

/// Placement of the cells in the slot array.
#[derive(Clone, Copy)]
enum Place {
    /// `x` fastest, then `y`, then `z` (the library's cell index).
    Row,
    /// Blocks of `2^b` per axis, `8^b` consecutive slots each, row-major
    /// inside a block and across blocks.
    Tile(u32),
    /// Bit-interleaved (Z-order) with each axis contributing only as many
    /// bits as its extent needs, so the slot count is the product of the
    /// extents rounded up to powers of two.
    Morton,
}

impl Layout {
    fn new(dims: (u32, u32, u32), place: Place) -> Self {
        let (nx, ny, nz) = dims;
        let (nxu, nyu, nzu) = (nx as usize, ny as usize, nz as usize);
        match place {
            Place::Row => Layout {
                tx: (0..nxu).collect(),
                ty: (0..nyu).map(|y| y * nxu).collect(),
                tz: (0..nzu).map(|z| z * nxu * nyu).collect(),
                slots: nxu * nyu * nzu,
            },
            Place::Tile(b) => {
                let (nbx, nby, nbz) = (
                    nxu.div_ceil(1 << b),
                    nyu.div_ceil(1 << b),
                    nzu.div_ceil(1 << b),
                );
                let blk = 1usize << (3 * b);
                let m = (1usize << b) - 1;
                Layout {
                    tx: (0..nxu).map(|x| (x >> b) * blk + (x & m)).collect(),
                    ty: (0..nyu)
                        .map(|y| (y >> b) * nbx * blk + ((y & m) << b))
                        .collect(),
                    tz: (0..nzu)
                        .map(|z| (z >> b) * nbx * nby * blk + ((z & m) << (2 * b)))
                        .collect(),
                    slots: nbx * nby * nbz * blk,
                }
            }
            Place::Morton => {
                let bits = |n: u32| (u32::BITS - (n - 1).leading_zeros()) as usize;
                let nb = [bits(nx), bits(ny), bits(nz)];
                // Output bit position of bit `b` of each axis, round-robin
                // over the axes that still have bits left.
                let mut pos = [Vec::new(), Vec::new(), Vec::new()];
                let mut next = 0usize;
                for b in 0..nb.iter().copied().max().unwrap_or(0) {
                    for a in 0..3 {
                        if b < nb[a] {
                            pos[a].push(next);
                            next += 1;
                        }
                    }
                }
                let spread = |a: usize, v: usize| -> usize {
                    (0..nb[a])
                        .filter(|&b| (v >> b) & 1 == 1)
                        .map(|b| 1usize << pos[a][b])
                        .sum()
                };
                Layout {
                    tx: (0..nxu).map(|x| spread(0, x)).collect(),
                    ty: (0..nyu).map(|y| spread(1, y)).collect(),
                    tz: (0..nzu).map(|z| spread(2, z)).collect(),
                    slots: 1usize << next,
                }
            }
        }
    }
    #[inline(always)]
    fn slot(&self, x: u32, y: u32, z: u32) -> usize {
        self.tx[x as usize] + self.ty[y as usize] + self.tz[z as usize]
    }
}

/// Face neighbours of `(x, y, z)` as slots, inside the lattice only.
fn face_slots(
    lay: &Layout,
    dims: (u32, u32, u32),
    x: u32,
    y: u32,
    z: u32,
    out: &mut [usize; 6],
) -> usize {
    let (nx, ny, nz) = dims;
    let mut n = 0;
    if x > 0 {
        out[n] = lay.slot(x - 1, y, z);
        n += 1;
    }
    if x + 1 < nx {
        out[n] = lay.slot(x + 1, y, z);
        n += 1;
    }
    if y > 0 {
        out[n] = lay.slot(x, y - 1, z);
        n += 1;
    }
    if y + 1 < ny {
        out[n] = lay.slot(x, y + 1, z);
        n += 1;
    }
    if z > 0 {
        out[n] = lay.slot(x, y, z - 1);
        n += 1;
    }
    if z + 1 < nz {
        out[n] = lay.slot(x, y, z + 1);
        n += 1;
    }
    n
}

/// Non-binding software prefetch of the line holding `p` into all cache
/// levels. It never faults and holds no load-buffer or reorder-buffer entry
/// once issued. On x86_64 it is `_mm_prefetch` with `T0`; on aarch64 it is
/// `PRFM PLDL1KEEP` (Arm Architecture Reference Manual, A64 `PRFM`; the
/// stable `core::arch::aarch64` prefetch intrinsic does not exist yet, hence
/// the inline assembly). Elsewhere it does nothing, and the prefetch columns
/// then measure no prefetch.
#[inline(always)]
fn prefetch<T>(p: *const T) {
    #[cfg(target_arch = "x86_64")]
    // SAFETY: a prefetch is a hint; it reads nothing and cannot fault.
    unsafe {
        core::arch::x86_64::_mm_prefetch::<{ core::arch::x86_64::_MM_HINT_T0 }>(p.cast::<i8>());
    }
    #[cfg(target_arch = "aarch64")]
    // SAFETY: PRFM is a hint; it changes no register or memory, does not
    // fault on any address, and touches no stack.
    unsafe {
        core::arch::asm!(
            "prfm pldl1keep, [{0}]",
            in(reg) p,
            options(nostack, preserves_flags, readonly)
        );
    }
    #[cfg(not(any(target_arch = "x86_64", target_arch = "aarch64")))]
    let _ = p;
}

/// How `replay_cells` uses its knowledge of the defect order.
#[derive(Clone, Copy, PartialEq)]
enum Ahead {
    None,
    /// A demand load of the slot of the defect `d` places later (it holds a
    /// load-buffer entry until the data arrives).
    Demand(usize),
    /// A software prefetch of that slot.
    Prefetch(usize),
    /// A software prefetch of that slot and of its face neighbours, which
    /// are the other slots the update reads.
    PrefetchNb(usize),
}

fn aos_find(e: &mut [[u32; 2]], mut x: u32, full: bool) -> u32 {
    if full {
        let mut r = x;
        while e[r as usize][0] != r {
            r = e[r as usize][0];
        }
        while e[x as usize][0] != r {
            let next = e[x as usize][0];
            e[x as usize][0] = r;
            x = next;
        }
        r
    } else {
        while e[x as usize][0] != x {
            let g = e[e[x as usize][0] as usize][0];
            e[x as usize][0] = g;
            x = g;
        }
        x
    }
}

fn aos_union(e: &mut [[u32; 2]], a: u32, b: u32, full: bool) {
    let (ra, rb) = (aos_find(e, a, full), aos_find(e, b, full));
    if ra != rb {
        let (big, small) = if e[ra as usize][1] >= e[rb as usize][1] {
            (ra, rb)
        } else {
            (rb, ra)
        };
        e[small as usize][0] = big;
        e[big as usize][1] += e[small as usize][1];
    }
}

/// Variant: hash node map (the library's) with `parent` and `size`
/// interleaved in one array. Returns (seconds, index of the defect at which
/// the electrodes first connect).
fn replay_hash_aos(lattice: &Lattice, rule: NeighbourRule, order: &[u32]) -> (f64, usize) {
    let mut node = HashNodes(HashMap::default());
    let mut e: Vec<[u32; 2]> = vec![[0, 1], [1, 1]];
    let mut first = usize::MAX;
    let t = Instant::now();
    for (i, &cell) in order.iter().enumerate() {
        let id = u32::try_from(e.len()).expect("ids");
        e.push([id, 1]);
        node.insert(cell, id);
        if lattice.touches_top(cell) {
            aos_union(&mut e, id, 0, false);
        }
        if lattice.touches_bottom(cell) {
            aos_union(&mut e, id, 1, false);
        }
        for nb in lattice.neighbours(cell, rule) {
            if let Some(other) = node.get(nb) {
                aos_union(&mut e, id, other, false);
            }
        }
        if first == usize::MAX && aos_find(&mut e, 0, false) == aos_find(&mut e, 1, false) {
            first = i;
        }
    }
    (t.elapsed().as_secs_f64(), first)
}

/// Variant: union-find indexed by cell slot, no node map. `parent`/`size`
/// interleaved; size 0 marks a vacant slot. `ahead` reads or prefetches the
/// slot of a later defect of the (known) order. `full` selects full path
/// compression over halving. Face rule only.
fn replay_cells(
    lattice: &Lattice,
    lay: &Layout,
    order: &[u32],
    full: bool,
    ahead: Ahead,
) -> (f64, usize) {
    let dims = lattice.dims();
    let top = u32::try_from(lay.slots).expect("slots");
    let bottom = top + 1;
    let mut e: Vec<[u32; 2]> = vec![[0, 0]; lay.slots + 2];
    e[top as usize] = [top, 1];
    e[bottom as usize] = [bottom, 1];
    let mut first = usize::MAX;
    let mut sink = 0u32;
    let mut nb = [0usize; 6];
    let t = Instant::now();
    for (i, &cell) in order.iter().enumerate() {
        match ahead {
            Ahead::None => {}
            Ahead::Demand(d) | Ahead::Prefetch(d) | Ahead::PrefetchNb(d) => {
                if let Some(&f) = order.get(i + d) {
                    let (x, y, z) = lattice.coords(f);
                    let s = lay.slot(x, y, z);
                    if matches!(ahead, Ahead::Demand(_)) {
                        sink ^= e[s][0];
                    } else {
                        prefetch(e.as_ptr().wrapping_add(s));
                    }
                    if matches!(ahead, Ahead::PrefetchNb(_)) {
                        let n = face_slots(lay, dims, x, y, z, &mut nb);
                        for &ns in &nb[..n] {
                            prefetch(e.as_ptr().wrapping_add(ns));
                        }
                    }
                }
            }
        }
        let (x, y, z) = lattice.coords(cell);
        let s = lay.slot(x, y, z);
        let id = u32::try_from(s).expect("slot");
        e[s] = [id, 1];
        if z == 0 {
            aos_union(&mut e, id, top, full);
        }
        if z == dims.2 - 1 {
            aos_union(&mut e, id, bottom, full);
        }
        let n = face_slots(lay, dims, x, y, z, &mut nb);
        for &ns in &nb[..n] {
            if e[ns][1] != 0 {
                aos_union(&mut e, id, u32::try_from(ns).expect("slot"), full);
            }
        }
        if first == usize::MAX && aos_find(&mut e, top, full) == aos_find(&mut e, bottom, full) {
            first = i;
        }
    }
    black_box(sink);
    (t.elapsed().as_secs_f64(), first)
}

/// Open-addressing (linear probing, backward-shift deletion) `u32 -> u32`
/// map with the library's Fibonacci hash, so the address of a key's first
/// bucket is known and can be prefetched. `u32::MAX` marks an empty bucket
/// (cells are below `u32::MAX - 1`). Load factor at most 1/2, allocated
/// before timing.
struct SwapTable {
    e: Vec<[u32; 2]>,
    mask: usize,
    shift: u32,
}

impl SwapTable {
    const EMPTY: u32 = u32::MAX;
    fn new(max_live: usize) -> Self {
        let cap = (2 * max_live.max(8)).next_power_of_two();
        SwapTable {
            e: vec![[Self::EMPTY, 0]; cap],
            mask: cap - 1,
            shift: 64 - cap.trailing_zeros(),
        }
    }
    #[inline(always)]
    fn home(&self, key: u32) -> usize {
        (u64::from(key).wrapping_mul(0x9E37_79B9_7F4A_7C15) >> self.shift) as usize
    }
    #[inline(always)]
    fn prefetch(&self, key: u32) {
        prefetch(self.e.as_ptr().wrapping_add(self.home(key)));
    }
    fn get(&self, key: u32) -> Option<u32> {
        let mut i = self.home(key);
        loop {
            let [k, v] = self.e[i];
            if k == key {
                return Some(v);
            }
            if k == Self::EMPTY {
                return None;
            }
            i = (i + 1) & self.mask;
        }
    }
    fn insert(&mut self, key: u32, val: u32) {
        let mut i = self.home(key);
        loop {
            let k = self.e[i][0];
            if k == key || k == Self::EMPTY {
                self.e[i] = [key, val];
                return;
            }
            i = (i + 1) & self.mask;
        }
    }
    fn remove(&mut self, key: u32) {
        let mut i = self.home(key);
        loop {
            let k = self.e[i][0];
            if k == Self::EMPTY {
                return;
            }
            if k == key {
                break;
            }
            i = (i + 1) & self.mask;
        }
        let mut j = i;
        loop {
            j = (j + 1) & self.mask;
            let kj = self.e[j][0];
            if kj == Self::EMPTY {
                break;
            }
            let h = self.home(kj);
            if (j.wrapping_sub(h) & self.mask) >= (j.wrapping_sub(i) & self.mask) {
                self.e[i] = self.e[j];
                i = j;
            }
        }
        self.e[i][0] = Self::EMPTY;
    }
}

/// Variant of `DefectOrder` on the open-addressing `SwapTable`: the same
/// sequence. With `ahead` > 0 the position `j` of draw `i + ahead` (which
/// depends only on its stream, not on the swaps) is computed `ahead` draws
/// early, and the buckets of `j` and of `i + ahead` (read at that draw, then
/// removed) are software-prefetched then. `ahead` = 0 is the table alone.
fn order_oa(seed: u64, sample: u32, n: u32, k: usize, ahead: usize) -> (f64, Vec<u32>) {
    let pick = |i: u32| -> u32 {
        let span = n - i;
        let u = rng::uniform(&mut rng::stream(seed, sample, i));
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        let offset = ((u * f64::from(span)) as u32).min(span - 1);
        i + offset
    };
    let mut swaps = SwapTable::new(k);
    let mut out = Vec::with_capacity(k);
    let mut ring = std::collections::VecDeque::with_capacity(ahead + 1);
    let au = u32::try_from(ahead).expect("ahead");
    let t = Instant::now();
    for i in 0..ahead.min(k) {
        let j = pick(u32::try_from(i).expect("i"));
        swaps.prefetch(j);
        swaps.prefetch(u32::try_from(i).expect("i"));
        ring.push_back(j);
    }
    for i in 0..k {
        let iu = u32::try_from(i).expect("i");
        if ahead > 0 && i + ahead < k {
            let j = pick(iu + au);
            swaps.prefetch(j);
            swaps.prefetch(iu + au);
            ring.push_back(j);
        }
        let j = if ahead > 0 {
            ring.pop_front().expect("ring")
        } else {
            pick(iu)
        };
        let picked = swaps.get(j).unwrap_or(j);
        if j != iu {
            let displaced = swaps.get(iu).unwrap_or(iu);
            swaps.insert(j, displaced);
        }
        swaps.remove(iu);
        out.push(picked);
    }
    (t.elapsed().as_secs_f64(), out)
}

/// `landed` (issue #334): whole-sample cost of `DetectorPath::Library` and
/// `DetectorPath::Prefetch` in microseconds per defect, asserting identical
/// results. The two paths alternate within a sample (library first on even
/// samples, prefetch first on odd) so that neither always runs on a cold or a
/// warm allocator. Prints one row on stdout.
fn landed(args: &[String]) {
    let lateral: u32 = args[0].parse().expect("lateral");
    let layers: u32 = args[1].parse().expect("layers");
    let samples: u32 = args[2].parse().expect("samples");
    let rule = NeighbourRule::Face;
    let l = lattice(lateral, layers).expect("lattice");
    let (mut lib, mut pf) = (0.0f64, 0.0f64);
    let mut defects = 0u64;
    for s in 0..samples {
        let time = |path| {
            let t = Instant::now();
            let r = run_sample_on(&l, rule, 1, s, path);
            (t.elapsed().as_secs_f64(), r)
        };
        let ((tl, a), (tp, b)) = if s % 2 == 0 {
            let x = time(DetectorPath::Library);
            (x, time(DetectorPath::Prefetch))
        } else {
            let y = time(DetectorPath::Prefetch);
            (time(DetectorPath::Library), y)
        };
        assert_eq!(a, b, "the two paths must give identical results");
        lib += tl;
        pf += tp;
        defects += u64::from(a.defects);
    }
    #[allow(clippy::cast_precision_loss)]
    let per = |x: f64| x / defects as f64 * 1e6;
    println!(
        "| {lateral} x {lateral} x {layers} | {} | {samples} | {defects} | {:.4} | {:.4} | {:.3} |",
        l.cell_count(),
        per(lib),
        per(pf),
        pf / lib
    );
}

/// `variants` (issue #317): bench-local alternatives for the detector's
/// layout and the defect order, replayed over the library's own order. Each
/// must break down at the same defect as the library and each order variant
/// must equal `DefectOrder`; the program asserts it. Prints the column names
/// on stderr and one row of microseconds per defect on stdout.
fn variants(args: &[String]) {
    let lateral: u32 = args[0].parse().expect("lateral");
    let layers: u32 = args[1].parse().expect("layers");
    let samples: u32 = args[2].parse().expect("samples");
    let dists: Vec<usize> = args.get(3).map_or(vec![4, 16, 64], |a| {
        a.split(',').map(|d| d.parse().expect("distance")).collect()
    });
    let rule = NeighbourRule::Face;
    let l = lattice(lateral, layers).expect("lattice");
    let cells = l.cell_count();
    let dims = l.dims();
    let lay_row = Layout::new(dims, Place::Row);
    let lay_t4 = Layout::new(dims, Place::Tile(2));
    let lay_t8 = Layout::new(dims, Place::Tile(3));
    let lay_mo = Layout::new(dims, Place::Morton);

    let mut names: Vec<String> = vec!["order".into(), "order table".into()];
    names.extend(dists.iter().map(|d| format!("order table pf{d}")));
    names.extend(
        [
            "lib add",
            "hash AoS",
            "cell rm",
            "cell rm full",
            "cell tile4",
            "cell tile8",
            "cell morton",
        ]
        .map(String::from),
    );
    names.push(format!("cell rm demand{}", dists[1.min(dists.len() - 1)]));
    names.extend(dists.iter().map(|d| format!("cell rm pf{d}")));
    names.extend(dists.iter().map(|d| format!("cell morton pf{d}")));
    names.extend(dists.iter().map(|d| format!("cell rm pfn{d}")));
    names.extend(dists.iter().map(|d| format!("cell morton pfn{d}")));
    let mut sum = vec![0.0f64; names.len()];
    let mut defects = 0u64;
    for s in 0..samples {
        let full = run_sample(&l, rule, 1, s).defects as usize;
        defects += full as u64;
        let order: Vec<u32> = DefectOrder::new(1, s, cells).take(full).collect();
        let want = full - 1;
        let mut c = 0;
        // library order alone
        let t = Instant::now();
        let again: Vec<u32> = DefectOrder::new(1, s, cells).take(full).collect();
        sum[c] += t.elapsed().as_secs_f64();
        assert_eq!(again, order);
        c += 1;
        // the order on the open-addressing table, without and with prefetch
        for ahead in std::iter::once(0).chain(dists.iter().copied()) {
            let (secs, o) = order_oa(1, s, cells, full, ahead);
            assert_eq!(
                o, order,
                "order variant (ahead {ahead}) must equal DefectOrder"
            );
            sum[c] += secs;
            c += 1;
        }
        // library detector
        let t = Instant::now();
        let mut d = Detector::new(l, rule);
        for &x in &order {
            d.add(x);
        }
        sum[c] += t.elapsed().as_secs_f64();
        assert!(d.is_broken_down());
        c += 1;
        let mut check = |c: &mut usize, (secs, first): (f64, usize)| {
            assert_eq!(
                first, want,
                "variant {} must break down at the same defect",
                names[*c]
            );
            sum[*c] += secs;
            *c += 1;
        };
        check(&mut c, replay_hash_aos(&l, rule, &order));
        check(
            &mut c,
            replay_cells(&l, &lay_row, &order, false, Ahead::None),
        );
        check(
            &mut c,
            replay_cells(&l, &lay_row, &order, true, Ahead::None),
        );
        check(
            &mut c,
            replay_cells(&l, &lay_t4, &order, false, Ahead::None),
        );
        check(
            &mut c,
            replay_cells(&l, &lay_t8, &order, false, Ahead::None),
        );
        check(
            &mut c,
            replay_cells(&l, &lay_mo, &order, false, Ahead::None),
        );
        let demand = dists[1.min(dists.len() - 1)];
        check(
            &mut c,
            replay_cells(&l, &lay_row, &order, false, Ahead::Demand(demand)),
        );
        for &d in &dists {
            check(
                &mut c,
                replay_cells(&l, &lay_row, &order, false, Ahead::Prefetch(d)),
            );
        }
        for &d in &dists {
            check(
                &mut c,
                replay_cells(&l, &lay_mo, &order, false, Ahead::Prefetch(d)),
            );
        }
        for &d in &dists {
            check(
                &mut c,
                replay_cells(&l, &lay_row, &order, false, Ahead::PrefetchNb(d)),
            );
        }
        for &d in &dists {
            check(
                &mut c,
                replay_cells(&l, &lay_mo, &order, false, Ahead::PrefetchNb(d)),
            );
        }
        assert_eq!(c, names.len());
    }
    #[allow(clippy::cast_precision_loss)]
    let per = |x: f64| x / defects as f64 * 1e6;
    let cols: Vec<String> = sum.iter().map(|&x| format!("{:.4}", per(x))).collect();
    eprintln!("columns: {}", names.join(" | "));
    println!(
        "| {lateral} x {lateral} x {layers} | {cells} | {samples} | {defects} | {} |",
        cols.join(" | ")
    );
}

/// Uniform in `0 .. n` from one 53-bit uniform draw (bias below `n * 2^-53`).
fn below(rng: &mut ParticleRng, n: usize) -> usize {
    #[allow(
        clippy::cast_precision_loss,
        clippy::cast_possible_truncation,
        clippy::cast_sign_loss
    )]
    let k = (rng::uniform(rng) * n as f64) as usize;
    k.min(n - 1)
}

fn find(parent: &mut [u32], mut x: u32) -> u32 {
    while parent[x as usize] != x {
        let p = parent[x as usize];
        parent[x as usize] = parent[p as usize];
        x = parent[x as usize];
    }
    x
}

fn union(parent: &mut [u32], a: u32, b: u32) {
    let (ra, rb) = (find(parent, a), find(parent, b));
    if ra != rb {
        parent[ra as usize] = rb;
    }
}

/// Occupation fraction at which an `l x l` square lattice first spans top to
/// bottom, sites added in random order.
fn spanning_fraction(l: usize, seed: u64, run: u32) -> f64 {
    let mut rng = rng::stream(seed, run, 0);
    let n = l * l;
    // nodes 0..n are sites, n = top, n + 1 = bottom
    let mut parent: Vec<u32> = (0..u32::try_from(n + 2).expect("size")).collect();
    let mut occupied = vec![false; n];
    let mut order: Vec<u32> = (0..u32::try_from(n).expect("size")).collect();
    for i in 0..n {
        let j = i + below(&mut rng, n - i);
        order.swap(i, j);
    }
    let (top, bottom) = (
        u32::try_from(n).expect("size"),
        u32::try_from(n + 1).expect("size"),
    );
    for (k, &site) in order.iter().enumerate() {
        let s = site as usize;
        occupied[s] = true;
        let (x, y) = (s % l, s / l);
        if y == 0 {
            union(&mut parent, site, top);
        }
        if y == l - 1 {
            union(&mut parent, site, bottom);
        }
        let mut join = |nx: usize, ny: usize| {
            let m = ny * l + nx;
            if occupied[m] {
                union(&mut parent, site, u32::try_from(m).expect("size"));
            }
        };
        if x > 0 {
            join(x - 1, y);
        }
        if x + 1 < l {
            join(x + 1, y);
        }
        if y > 0 {
            join(x, y - 1);
        }
        if y + 1 < l {
            join(x, y + 1);
        }
        if find(&mut parent, top) == find(&mut parent, bottom) {
            #[allow(clippy::cast_precision_loss)]
            return (k + 1) as f64 / n as f64;
        }
    }
    1.0
}

fn threshold(args: &[String]) {
    let runs: usize = args[0].parse().expect("runs");
    let sizes: Vec<usize> = if args.len() > 1 {
        args[1..].iter().map(|s| s.parse().expect("L")).collect()
    } else {
        vec![32, 64, 128, 256, 512, 1024]
    };
    println!("| L | runs | mean spanning fraction | standard error | wall s |");
    println!("|---|---|---|---|---|");
    let mut points = Vec::new();
    for &l in &sizes {
        let seed = 0x6672_656e_6b65_6c00 ^ l as u64;
        let t = Instant::now();
        let v: Vec<f64> = (0..runs)
            .map(|r| spanning_fraction(l, seed, u32::try_from(r).expect("runs")))
            .collect();
        let (mean, se) = mean_and_standard_error(&v);
        println!(
            "| {l} | {runs} | {mean:.6} | {se:.6} | {:.1} |",
            t.elapsed().as_secs_f64()
        );
        #[allow(clippy::cast_precision_loss)]
        points.push(((l as f64).powf(-1.0 / NU_2D), mean, se));
    }
    // weighted least squares: mean = p_inf + a x, x = L^(-1/nu)
    let (mut s, mut sx, mut sy, mut sxx, mut sxy) = (0.0, 0.0, 0.0, 0.0, 0.0);
    for &(x, y, e) in &points {
        let w = 1.0 / (e * e);
        s += w;
        sx += w * x;
        sy += w * y;
        sxx += w * x * x;
        sxy += w * x * y;
    }
    let det = s * sxx - sx * sx;
    let p_inf = (sxx * sy - sx * sxy) / det;
    let a = (s * sxy - sx * sy) / det;
    let se = (sxx / det).sqrt();
    let chi2: f64 = points
        .iter()
        .map(|&(x, y, e)| ((y - p_inf - a * x) / e).powi(2))
        .sum();
    println!();
    println!("estimator: mean spanning occupation, fit p(L) = p_inf + a L^(-1/nu), nu = 4/3");
    println!(
        "p_inf = {p_inf:.6} +/- {se:.6} (a = {a:.4}, chi2 = {chi2:.2} for {} dof)",
        points.len() - 2
    );
    println!(
        "published {PC_2D}: difference {:+.6} = {:.2} standard errors -> {}",
        p_inf - PC_2D,
        (p_inf - PC_2D) / se,
        if (p_inf - PC_2D).abs() <= 3.0 * se {
            "PASS (within 3 SE)"
        } else {
            "FAIL (outside 3 SE)"
        }
    );
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    match args.first().map(String::as_str) {
        Some("sweep") if args.len() >= 4 => sweep(&args[1..]),
        Some("breakdown") if args.len() >= 4 => breakdown(&args[1..]),
        Some("defects") if args.len() >= 4 => defect_counts(&args[1..]),
        Some("part") if args.len() >= 5 => part(&args[1..]),
        Some("chain") if args.len() >= 4 => chain(&args[1..]),
        Some("variants") if args.len() >= 4 => variants(&args[1..]),
        Some("landed") if args.len() >= 4 => landed(&args[1..]),
        Some("threshold") if args.len() >= 2 => threshold(&args[1..]),
        _ => eprintln!("usage: sweep LATERAL LAYERS SAMPLES [rule] | breakdown LATERAL LAYERS SAMPLES | defects LATERAL LAYERS SAMPLES | part LATERAL LAYERS SAMPLES PART [DEFECTS_CSV] | chain LATERAL LAYERS SAMPLES [DEFECTS_CSV] | variants LATERAL LAYERS SAMPLES [D1,D2,D3] | landed LATERAL LAYERS SAMPLES | threshold RUNS [L ...]"),
    }
}
