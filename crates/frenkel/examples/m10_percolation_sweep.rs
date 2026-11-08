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
//! `variants` (issue #317) times bench-local alternatives (interleaved
//! `parent`/`size`, a union-find indexed by cell with no node map, a 4x4x4
//! tiled cell layout, look-ahead along the known defect order, a defect order
//! with a look-ahead of its swap map) and asserts each gives the library's
//! breakdown defect and order.
//!
//! ```text
//! cargo run --release --example m10_percolation_sweep -- variants LATERAL LAYERS SAMPLES [AHEAD]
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
use std::hash::{BuildHasherDefault, Hasher};
use std::hint::black_box;
use std::time::Instant;

use frenkel::lattice::{Lattice, NeighbourRule};
use frenkel::parameter::{Parameter, Source};
use frenkel::percolation::{run_sample, DefectOrder, Detector};
use frenkel::rng::{self, ParticleRng};
use frenkel::stats::summary::mean_and_standard_error;

mod m10_common;
use m10_common::peak_rss_mib;

/// Published 2-D site-percolation threshold, square lattice, nearest
/// neighbours. Newman and Ziff (2000) and later work; see
/// `docs/data-provenance.md`.
const PC_2D: f64 = 0.592_746;
const NU_2D: f64 = 4.0 / 3.0;

fn lattice(lateral: u32, layers: u32) -> Result<Lattice, frenkel::lattice::LatticeError> {
    let a0 = 1.0e-9;
    let side = f64::from(lateral) * a0;
    Lattice::from_parameters(
        Parameter::new(a0, "m", Source::Assumed, None),
        Parameter::new(side * side, "m^2", Source::Assumed, None),
        Parameter::new(f64::from(layers) * a0, "m", Source::Assumed, None),
    )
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
) -> (f64, bool) {
    let mut parent: Vec<u32> = vec![0, 1];
    let mut size: Vec<u32> = vec![1, 1];
    let mut broken = false;
    let mut sink = 0u32;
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
    (t.elapsed().as_secs_f64(), broken)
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
        sum[4] += replay(&l, rule, hash(), &order, false).0;
        let (t5, b5) = replay(&l, rule, hash(), &order, true);
        sum[5] += t5;
        sum[6] += replay(&l, rule, dense(), &order, false).0;
        let (t7, b7) = replay(&l, rule, dense(), &order, true);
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

/// Cell -> slot of the bench-local cell-indexed detector: row-major (the
/// library's cell index), or 4 x 4 x 4 blocks of 64 consecutive slots.
#[derive(Clone, Copy)]
struct Layout {
    nx: u32,
    ny: u32,
    nbx: u32,
    nby: u32,
    tiled: bool,
}

impl Layout {
    fn slot(&self, x: u32, y: u32, z: u32) -> usize {
        if self.tiled {
            let block = (x >> 2) + self.nbx * ((y >> 2) + self.nby * (z >> 2));
            let within = (x & 3) | ((y & 3) << 2) | ((z & 3) << 4);
            (block as usize) * 64 + within as usize
        } else {
            (x + self.nx * (y + self.ny * z)) as usize
        }
    }
    fn slots(&self, nz: u32) -> usize {
        if self.tiled {
            (self.nbx * self.nby * nz.div_ceil(4)) as usize * 64
        } else {
            (self.nx * self.ny * nz) as usize
        }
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
/// interleaved; size 0 marks a vacant slot. `ahead` > 0 touches the slot of
/// the defect `ahead` places later in the (known) order, and its face
/// neighbours if `nbrs`, before processing the current one. `full` selects
/// full path compression over halving. Face rule only.
fn replay_cells(
    lattice: &Lattice,
    lay: Layout,
    order: &[u32],
    full: bool,
    ahead: usize,
    nbrs: bool,
) -> (f64, usize) {
    let dims = lattice.dims();
    let nslots = lay.slots(dims.2);
    let top = u32::try_from(nslots).expect("slots");
    let bottom = top + 1;
    let mut e: Vec<[u32; 2]> = vec![[0, 0]; nslots + 2];
    e[top as usize] = [top, 1];
    e[bottom as usize] = [bottom, 1];
    let mut first = usize::MAX;
    let mut sink = 0u32;
    let mut nb = [0usize; 6];
    let t = Instant::now();
    for (i, &cell) in order.iter().enumerate() {
        if ahead > 0 {
            if let Some(&f) = order.get(i + ahead) {
                let (x, y, z) = lattice.coords(f);
                sink ^= e[lay.slot(x, y, z)][0];
                if nbrs {
                    let n = face_slots(&lay, dims, x, y, z, &mut nb);
                    for &s in &nb[..n] {
                        sink ^= e[s][0];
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
        let n = face_slots(&lay, dims, x, y, z, &mut nb);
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

/// Variant of `DefectOrder`: the same sequence, but the position `j` of draw
/// `i + ahead` (which depends only on its stream, not on the swaps) is
/// computed `ahead` draws early and its swap-map entry is touched then.
fn order_ahead(seed: u64, sample: u32, n: u32, k: usize, ahead: usize) -> (f64, Vec<u32>) {
    let pick = |i: u32| -> u32 {
        let span = n - i;
        let u = rng::uniform(&mut rng::stream(seed, sample, i));
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        let offset = ((u * f64::from(span)) as u32).min(span - 1);
        i + offset
    };
    let mut swaps: HashMap<u32, u32, BuildHasherDefault<CellHasher>> = HashMap::default();
    let mut out = Vec::with_capacity(k);
    let mut ring = std::collections::VecDeque::with_capacity(ahead + 1);
    let mut sink = 0u32;
    let t = Instant::now();
    for i in 0..ahead.min(k) {
        let j = pick(u32::try_from(i).expect("i"));
        sink ^= swaps.get(&j).copied().unwrap_or(0);
        ring.push_back(j);
    }
    for i in 0..k {
        let iu = u32::try_from(i).expect("i");
        if ahead > 0 && i + ahead < k {
            let j = pick(iu + u32::try_from(ahead).expect("ahead"));
            sink ^= swaps.get(&j).copied().unwrap_or(0);
            ring.push_back(j);
        }
        let j = if ahead > 0 {
            ring.pop_front().expect("ring")
        } else {
            pick(iu)
        };
        let picked = swaps.get(&j).copied().unwrap_or(j);
        if j != iu {
            let displaced = swaps.get(&iu).copied().unwrap_or(iu);
            swaps.insert(j, displaced);
        }
        swaps.remove(&iu);
        out.push(picked);
    }
    black_box(sink);
    (t.elapsed().as_secs_f64(), out)
}

/// `variants` (issue #317): bench-local alternatives for the detector's
/// layout and the defect order, replayed over the library's own order. Each
/// must break down at the same defect as the library; the program asserts it.
fn variants(args: &[String]) {
    let lateral: u32 = args[0].parse().expect("lateral");
    let layers: u32 = args[1].parse().expect("layers");
    let samples: u32 = args[2].parse().expect("samples");
    let ahead: usize = args.get(3).map_or(16, |a| a.parse().expect("ahead"));
    let rule = NeighbourRule::Face;
    let l = lattice(lateral, layers).expect("lattice");
    let cells = l.cell_count();
    let (nx, ny, _) = l.dims();
    let row = Layout {
        nx,
        ny,
        nbx: nx.div_ceil(4),
        nby: ny.div_ceil(4),
        tiled: false,
    };
    let tile = Layout { tiled: true, ..row };
    const N: usize = 11;
    let mut sum = [0.0f64; N];
    let mut defects = 0u64;
    for s in 0..samples {
        let full = run_sample(&l, rule, 1, s).defects as usize;
        defects += full as u64;
        let order: Vec<u32> = DefectOrder::new(1, s, cells).take(full).collect();
        let want = full - 1;
        // 0: library order alone
        let t = Instant::now();
        let again: Vec<u32> = DefectOrder::new(1, s, cells).take(full).collect();
        sum[0] += t.elapsed().as_secs_f64();
        assert_eq!(again, order);
        // 1: order with look-ahead of the swap-map entry
        let (t1, o1) = order_ahead(1, s, cells, full, ahead);
        sum[1] += t1;
        assert_eq!(o1, order, "look-ahead order must equal DefectOrder");
        // 2: baseline, hash node map, separate parent/size (bench copy of the library)
        let t = Instant::now();
        let mut d = Detector::new(l, rule);
        for &c in &order {
            d.add(c);
        }
        sum[2] += t.elapsed().as_secs_f64();
        assert!(d.is_broken_down());
        // 3..: variants
        let runs: [(usize, (f64, usize)); N - 3] = [
            (3, replay_hash_aos(&l, rule, &order)),
            (4, replay_cells(&l, row, &order, false, 0, false)),
            (5, replay_cells(&l, row, &order, true, 0, false)),
            (6, replay_cells(&l, tile, &order, false, 0, false)),
            (7, replay_cells(&l, row, &order, false, ahead, false)),
            (8, replay_cells(&l, tile, &order, false, ahead, false)),
            (9, replay_cells(&l, tile, &order, false, ahead, true)),
            (10, replay_cells(&l, row, &order, false, ahead, true)),
        ];
        for (col, (secs, first)) in runs {
            assert_eq!(
                first, want,
                "variant {col} must break down at the same defect"
            );
            sum[col] += secs;
        }
    }
    #[allow(clippy::cast_precision_loss)]
    let per = |x: f64| x / defects as f64 * 1e6;
    let cols: Vec<String> = sum.iter().map(|&x| format!("{:.4}", per(x))).collect();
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
        Some("variants") if args.len() >= 4 => variants(&args[1..]),
        Some("threshold") if args.len() >= 2 => threshold(&args[1..]),
        _ => eprintln!("usage: sweep LATERAL LAYERS SAMPLES [rule] | breakdown LATERAL LAYERS SAMPLES | variants LATERAL LAYERS SAMPLES [AHEAD] | threshold RUNS [L ...]"),
    }
}
