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
//! `sparse` (issue #317, second pass) keeps the library's sparse detector (a
//! cell -> node map that grows with the defects) on a bench-local
//! open-addressing map, and prefetches the map buckets of later defects and
//! their neighbours, and then the union-find entries of those neighbours,
//! along the known defect order. It asserts the library's breakdown defect.
//!
//! ```text
//! cargo run --release --example m10_percolation_sweep -- sparse LATERAL LAYERS SAMPLES [D1,D2,D3]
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
use std::hash::{BuildHasherDefault, Hasher};
use std::hint::black_box;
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

/// Bucket choice of the sparse node map `NodeTable`.
#[derive(Clone, Copy, PartialEq)]
enum NodeHash {
    /// The library's Fibonacci hash, top bits (Knuth vol. 3, section 6.4).
    Fib,
    /// The low bits of the cell index (`cell mod capacity`). Defects are a
    /// uniformly random subset of the cells, so the buckets stay evenly
    /// loaded, and the `x` neighbours of a cell fall in adjacent buckets.
    Low,
}

/// Sparse cell -> node map (the library's `node` map) on open addressing
/// with linear probing, so the bucket address of a key is known and can be
/// prefetched. It grows like the library's map: it starts at 16 buckets and
/// doubles (rehashing every entry, inside the timer) whenever an insert would
/// take the load factor above 1/2, so its size follows the defects drawn,
/// not the lattice. `u32::MAX` marks an empty bucket (cells are below
/// `u32::MAX - 1`). Only inserts of new keys and lookups, as in `Detector`.
struct NodeTable {
    e: Vec<[u32; 2]>,
    mask: usize,
    shift: u32,
    len: usize,
    hash: NodeHash,
}

impl NodeTable {
    const EMPTY: u32 = u32::MAX;
    fn new(hash: NodeHash) -> Self {
        Self::with_capacity(16, hash)
    }
    fn with_capacity(cap: usize, hash: NodeHash) -> Self {
        NodeTable {
            e: vec![[Self::EMPTY, 0]; cap],
            mask: cap - 1,
            shift: 64 - cap.trailing_zeros(),
            len: 0,
            hash,
        }
    }
    #[inline(always)]
    fn home(&self, key: u32) -> usize {
        match self.hash {
            NodeHash::Fib => {
                (u64::from(key).wrapping_mul(0x9E37_79B9_7F4A_7C15) >> self.shift) as usize
            }
            NodeHash::Low => key as usize & self.mask,
        }
    }
    #[inline(always)]
    fn prefetch(&self, key: u32) {
        prefetch(self.e.as_ptr().wrapping_add(self.home(key)));
    }
    #[inline(always)]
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
    /// Inserts a key that is not yet present.
    fn insert_new(&mut self, key: u32, val: u32) {
        if 2 * (self.len + 1) > self.e.len() {
            let mut bigger = Self::with_capacity(2 * self.e.len(), self.hash);
            for &[k, v] in &self.e {
                if k != Self::EMPTY {
                    bigger.insert_new(k, v);
                }
            }
            *self = bigger;
        }
        let mut i = self.home(key);
        while self.e[i][0] != Self::EMPTY {
            i = (i + 1) & self.mask;
        }
        self.e[i] = [key, val];
        self.len += 1;
    }
}

/// Look-ahead of `replay_sparse` along the known defect order.
#[derive(Clone, Copy)]
struct SparseAhead {
    /// At defect `i`, prefetch the home buckets of defect `i + buckets` and
    /// of its face neighbours (0: off).
    buckets: usize,
    /// At defect `i`, look up the face neighbours of defect `i + nodes` in
    /// the map (their buckets were prefetched `buckets - nodes` defects
    /// earlier) and prefetch the union-find entries of those already
    /// defective (0: off).
    nodes: usize,
}

/// Variant: the library's sparse detector (cell -> node map, node ids in
/// insertion order, union by size, path halving) with the map on the
/// bench-local `NodeTable` and `parent`/`size` interleaved. Every structure
/// grows with the defects drawn; nothing is indexed by cell. Returns
/// (seconds, index of the defect at which the electrodes first connect).
fn replay_sparse(
    lattice: &Lattice,
    order: &[u32],
    hash: NodeHash,
    ahead: SparseAhead,
) -> (f64, usize) {
    let rule = NeighbourRule::Face;
    let mut node = NodeTable::new(hash);
    let mut e: Vec<[u32; 2]> = vec![[0, 1], [1, 1]];
    let mut first = usize::MAX;
    let t = Instant::now();
    for (i, &cell) in order.iter().enumerate() {
        if ahead.buckets > 0 {
            if let Some(&f) = order.get(i + ahead.buckets) {
                node.prefetch(f);
                for nb in lattice.neighbours(f, rule) {
                    node.prefetch(nb);
                }
            }
        }
        if ahead.nodes > 0 {
            if let Some(&f) = order.get(i + ahead.nodes) {
                for nb in lattice.neighbours(f, rule) {
                    if let Some(id) = node.get(nb) {
                        prefetch(e.as_ptr().wrapping_add(id as usize));
                    }
                }
            }
        }
        let id = u32::try_from(e.len()).expect("ids");
        e.push([id, 1]);
        node.insert_new(cell, id);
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

/// `sparse` (issue #317, operator ruling of 2026-11-08): neighbour prefetch
/// on the **sparse** node map. Times the library order and detector, the
/// prefetched order on the open-addressing swap table, and `replay_sparse`
/// with the Fibonacci and the low-bits bucket choice, without look-ahead, with
/// the buckets prefetched `D` defects ahead (`pfnD`), and with the buckets
/// prefetched `D` ahead and the union-find entries `D/2` ahead (`pfnuD`).
/// Asserts that every detector variant breaks down at the library's defect
/// and every order variant equals `DefectOrder`. Column names on stderr, one
/// row of microseconds per defect on stdout.
fn sparse(args: &[String]) {
    let lateral: u32 = args[0].parse().expect("lateral");
    let layers: u32 = args[1].parse().expect("layers");
    let samples: u32 = args[2].parse().expect("samples");
    let dists: Vec<usize> = args.get(3).map_or(vec![4, 16, 64], |a| {
        a.split(',').map(|d| d.parse().expect("distance")).collect()
    });
    let rule = NeighbourRule::Face;
    let l = lattice(lateral, layers).expect("lattice");
    let cells = l.cell_count();

    let mut names: Vec<String> = vec!["order".into()];
    names.extend(dists.iter().map(|d| format!("order table pf{d}")));
    names.push("lib add".into());
    let mut configs: Vec<(NodeHash, SparseAhead)> = Vec::new();
    for (hash, tag) in [(NodeHash::Fib, "fib"), (NodeHash::Low, "low")] {
        let off = SparseAhead {
            buckets: 0,
            nodes: 0,
        };
        names.push(format!("sparse {tag}"));
        configs.push((hash, off));
        for &d in &dists {
            names.push(format!("sparse {tag} pfn{d}"));
            configs.push((
                hash,
                SparseAhead {
                    buckets: d,
                    nodes: 0,
                },
            ));
        }
        for &d in &dists {
            names.push(format!("sparse {tag} pfnu{d}"));
            configs.push((
                hash,
                SparseAhead {
                    buckets: d,
                    nodes: (d / 2).max(1),
                },
            ));
        }
    }
    let mut sum = vec![0.0f64; names.len()];
    let mut defects = 0u64;
    for s in 0..samples {
        let full = run_sample(&l, rule, 1, s).defects as usize;
        defects += full as u64;
        let order: Vec<u32> = DefectOrder::new(1, s, cells).take(full).collect();
        let mut c = 0;
        let t = Instant::now();
        let again: Vec<u32> = DefectOrder::new(1, s, cells).take(full).collect();
        sum[c] += t.elapsed().as_secs_f64();
        assert_eq!(again, order);
        c += 1;
        for &ahead in &dists {
            let (secs, o) = order_oa(1, s, cells, full, ahead);
            assert_eq!(
                o, order,
                "order variant (ahead {ahead}) must equal DefectOrder"
            );
            sum[c] += secs;
            c += 1;
        }
        let t = Instant::now();
        let mut d = Detector::new(l, rule);
        for &x in &order {
            d.add(x);
        }
        sum[c] += t.elapsed().as_secs_f64();
        assert!(d.is_broken_down() && d.defect_count() as usize == full);
        c += 1;
        for &(hash, ahead) in &configs {
            let (secs, first) = replay_sparse(&l, &order, hash, ahead);
            assert_eq!(
                first,
                full - 1,
                "variant {} must break down at the library's defect",
                names[c]
            );
            sum[c] += secs;
            c += 1;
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
        Some("variants") if args.len() >= 4 => variants(&args[1..]),
        Some("sparse") if args.len() >= 4 => sparse(&args[1..]),
        Some("landed") if args.len() >= 4 => landed(&args[1..]),
        Some("threshold") if args.len() >= 2 => threshold(&args[1..]),
        _ => eprintln!("usage: sweep LATERAL LAYERS SAMPLES [rule] | breakdown LATERAL LAYERS SAMPLES | variants LATERAL LAYERS SAMPLES [D1,D2,D3] | sparse LATERAL LAYERS SAMPLES [D1,D2,D3] | landed LATERAL LAYERS SAMPLES | threshold RUNS [L ...]"),
    }
}
