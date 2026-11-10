//! Defect generation and breakdown detection on the cell lattice (M1).
//!
//! The cell-based percolation model of oxide breakdown (Degraeve et al., IEEE
//! Trans. Electron Devices 45, 904 (1998), doi:10.1109/16.662800; Stathis,
//! J. Appl. Phys. 86, 5757 (1999), doi:10.1063/1.371590; both
//! **\[unchecked\]**, see [`crate::lattice`]): cells of the oxide become
//! defective at random, and the oxide breaks down when a cluster of
//! defective cells first connects the two electrodes. The number of defects
//! at that moment, `k`, gives the critical defect density
//! `N_BD = k / (nx ny nz a0^3)` (m^-3). No number is taken from the papers.
//!
//! # Defect order
//!
//! Generation is uniform in space and has no time axis: cells become
//! defective one at a time in a uniformly random order without replacement
//! ([`DefectOrder`]). The order is a partial Fisher-Yates shuffle (Knuth, The
//! Art of Computer Programming vol. 2, section 3.4.2, Algorithm P) whose swaps
//! are kept in a sparse map, so memory grows with the number of defects drawn,
//! not with the lattice size.
//!
//! Draw `i` (0-based) uses one uniform variate `u` from
//! `frenkel::rng::stream(seed, sample, i)` and picks position
//! `j = i + floor(u (N - i))`, clamped to `N - 1`. The variate has 53 random
//! bits, so each of the `N - i` positions gets a contiguous run of the `2^53`
//! equally likely values of `u`; the runs differ in length by at most a
//! couple of values, so each position's probability differs from `1/(N - i)`
//! by at most a few times `2^-53`.
//!
//! # Detection
//!
//! [`Detector`] keeps an incremental union-find (disjoint-set forest with
//! union by size and path halving; R. E. Tarjan, "Efficiency of a good but
//! not linear set union algorithm", J. ACM 22, 215 (1975),
//! doi:10.1145/321879.321884, **\[textbook\]**) over the defective cells, plus
//! two virtual nodes for the top and bottom electrodes. A defect in layer 0
//! joins the top node, one in layer `nz - 1` joins the bottom node, and each
//! defect joins its defective neighbours under the
//! [`NeighbourRule`]. Breakdown is `find(top) == find(bottom)`. With one layer,
//! the first defect breaks down. The union-find is sparse (a map from cell to
//! node), like the shuffle.
//!
//! # Detector paths
//!
//! [`run_sample`] picks one of two detectors by the lattice's cell count
//! alone ([`detector_path`], [`PREFETCH_MIN_CELLS`] = 4e6), so the choice is a
//! function of the inputs and never of timing or the host. Both give
//! bit-identical results (tested), because the prefetch path is the same
//! algorithm: the same node ids, union by size and path halving, and the same
//! [`Detector::breakdown_path`] search.
//!
//! - [`DetectorPath::Library`] is [`Detector`]: a `HashMap` node map.
//! - [`DetectorPath::Prefetch`] keeps the same sparse memory contract (its
//!   map grows with the defects drawn, never with the lattice) on open
//!   addressing with the low bits of the cell index as the bucket, so the
//!   bucket address is known. The defect order is drawn [`LOOKAHEAD`] = 4
//!   defects early, and the buckets of that defect and of its neighbours are
//!   prefetched (`crate::mem::prefetch_read`, a hint that cannot change a
//!   result). It is bench experiment `pfn4` of `docs/reports/m10-baseline.md`
//!   (issue #317), ported by issue #334; the open-addressing map alone is no
//!   faster than the library's, only the prefetch it enables is.
//!
//! The crossover was measured with `m10_percolation_sweep -- landed` (release,
//! one thread, whole samples, two passes; `docs/reports/m10-baseline.md`):
//! the prefetch path is slower up to 1.6e6 cells and faster from 3.1e6 cells
//! up on the measuring host, so the gate is set at 4e6. The crossover depends
//! on the host's caches; the constant is a measured default, not a physical
//! quantity.
//!
//! # Breakdown path
//!
//! After breakdown, [`Detector::breakdown_path`] returns one shortest chain of
//! defective cells (in cells) from layer 0 to layer `nz - 1`, contiguous under
//! the rule. It is a breadth-first search from the defective top-layer cells
//! in increasing index order, visiting neighbours in the fixed order of
//! [`Lattice::neighbours`], so the path is a deterministic function of the
//! defect set. No spanning path existed before the last defect, so every
//! spanning path, and in particular the returned one, contains it.
//!
//! # Weighted order
//!
//! [`WeightedOrder`] draws the cells without replacement with probability
//! proportional to a per-cell weight (sequential weighted sampling: each draw
//! picks among the remaining cells in proportion to weight). Draw `i` uses the
//! one uniform variate of `(seed, sample, i)` and walks a binary sum tree
//! from the root, so a draw costs `O(log N)` and the order is a pure function
//! of the weights and the key. Memory is `O(N)`, unlike the sparse
//! [`DefectOrder`]. Sequential weighted sampling is a modelling choice here:
//! the cells' defect rates stand in the ratio of their weights, and a cell
//! that is drawn cannot be drawn again. It is not taken from a paper.
//!
//! # Conductors
//!
//! [`Detector::with_conductors`] replaces the two electrode nodes by `K`
//! conductor nodes. A conductor is a set of lattice cells that are metal, so
//! they are never defective; a defective cell touches conductor `k` when a
//! neighbour of it under the [`NeighbourRule`] is a cell of `k`. Two
//! conductors are connected when a chain of defective cells, contiguous under
//! the rule, touches both. The definition and its limits are in
//! `docs/design/m7-growth.md`, section 7.
//!
//! # Parallelism and determinism
//!
//! [`run`] maps samples in parallel. Sample `s` draws only from the streams
//! `(seed, s, i)`, so its [`SampleResult`] is a pure function of the seed, the
//! sample index, the lattice and the rule. Results come back in sample order
//! and nothing is reduced in parallel, so the output is bit-identical on any
//! thread count (`docs/architecture.md`, "Parallelism model"; tested in
//! `crates/frenkel/tests/percolation_determinism.rs`).
//!
//! # Performance
//!
//! Measured with `cargo run --release --example percolation_bench -- 2` (two
//! rayon threads) on an Apple M3 Ultra under macOS 27, seed 1:
//!
//! | Lattice | Rule | Samples/s | Mean `k` |
//! |---|---|---|---|
//! | 16 x 16 x 5 | `Face` | 2.7e4 | 273 |
//! | 16 x 16 x 5 | `FaceEdge` | 4.6e4 | 116 |
//! | 16 x 16 x 5 | `FaceEdgeCorner` | 6.1e4 | 83 |
//! | 100 x 100 x 10 | `Face` | 3.7e2 | 21 510 |
//! | 100 x 100 x 10 | `FaceEdge` | 7.0e2 | 8 299 |
//! | 100 x 100 x 10 | `FaceEdgeCorner` | 9.4e2 | 5 596 |
//!
//! The cost per sample grows with `k`, the defects drawn before breakdown.
//! These are reported figures on a shared host, not tested thresholds.

pub mod splitting;

use std::collections::{HashMap, VecDeque};
use std::fmt;
use std::hash::{BuildHasherDefault, Hasher};

use crate::lattice::{Lattice, NeighbourRule};
use crate::rng::{run_samples, stream, uniform, TooManySamples};

/// Multiplicative (Fibonacci) hashing of cell indices: multiply by `2^64/φ`
/// and fold the high half down (Knuth, The Art of Computer Programming vol.
/// 3, section 6.4). Deterministic, unlike the standard library's randomly
/// keyed hasher; no result depends on map iteration order either way, since
/// the maps here are only ever looked up, never iterated.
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

type CellMap<V> = HashMap<u32, V, BuildHasherDefault<CellHasher>>;

/// The cells of a lattice of `cell_count` cells in uniformly random order
/// without replacement, for one `(seed, sample)`. See the module
/// documentation for the draw and its bias.
///
/// Draw `i` consumes the stream `(seed, sample, i)` for `i < N`, where `N` is
/// `cell_count`. The stream key has no purpose field, so a `DefectOrder` must be
/// the only consumer of its `(seed, sample)`: any other sampler keyed on the
/// same triple would receive identical streams. A second consumer must derive a
/// distinct seed. See the `# Keying` section of [`crate::rng`].
///
/// ```
/// use frenkel::percolation::DefectOrder;
///
/// let mut order: Vec<u32> = DefectOrder::new(7, 0, 10).collect();
/// order.sort_unstable();
/// assert_eq!(order, (0..10).collect::<Vec<_>>());
/// ```
#[derive(Debug, Clone)]
pub struct DefectOrder {
    seed: u64,
    sample: u32,
    n: u32,
    i: u32,
    /// Position -> value, for positions whose value is not the identity.
    swaps: CellMap<u32>,
}

impl DefectOrder {
    /// The order for `cell_count` cells, keyed on `(seed, sample)`.
    #[must_use]
    pub fn new(seed: u64, sample: u32, cell_count: u32) -> Self {
        Self {
            seed,
            sample,
            n: cell_count,
            i: 0,
            swaps: CellMap::default(),
        }
    }

    fn value_at(&self, position: u32) -> u32 {
        self.swaps.get(&position).copied().unwrap_or(position)
    }
}

impl Iterator for DefectOrder {
    type Item = u32;

    fn next(&mut self) -> Option<u32> {
        if self.i >= self.n {
            return None;
        }
        let i = self.i;
        let span = self.n - i;
        let u = uniform(&mut stream(self.seed, self.sample, i));
        // u in [0, 1) and span < 2^32, so the product is in [0, span] after
        // rounding; the clamp handles the rounding edge.
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        let offset = ((u * f64::from(span)) as u32).min(span - 1);
        let j = i + offset;
        let picked = self.value_at(j);
        if j != i {
            let displaced = self.value_at(i);
            self.swaps.insert(j, displaced);
        }
        self.swaps.remove(&i);
        self.i += 1;
        Some(picked)
    }

    fn size_hint(&self) -> (usize, Option<usize>) {
        let left = (self.n - self.i) as usize;
        (left, Some(left))
    }
}

/// The cells of a lattice in a random order without replacement in which each
/// draw picks a remaining cell with probability proportional to its weight,
/// for one `(seed, sample)`. Cells of weight 0 are never drawn, so the
/// iterator ends when the remaining weight is 0. See the module
/// documentation, "Weighted order".
///
/// Draw `i` consumes the stream `(seed, sample, i)` and nothing else, as
/// [`DefectOrder`] does, so the same `# Keying` rule applies: a
/// `WeightedOrder` and a `DefectOrder` must not share a `(seed, sample)`.
/// With equal positive weights every remaining cell is equally likely, as in
/// [`DefectOrder`], but the draws map to cells differently, so the two
/// orders are not the same sequence.
///
/// ```
/// use frenkel::percolation::WeightedOrder;
///
/// let weights = [1.0, 0.0, 3.0, 2.0];
/// let mut order: Vec<u32> = WeightedOrder::new(7, 0, &weights).collect();
/// order.sort_unstable();
/// assert_eq!(order, vec![0, 2, 3]); // the zero-weight cell is never drawn
/// ```
#[derive(Debug, Clone)]
pub struct WeightedOrder {
    seed: u64,
    sample: u32,
    i: u32,
    /// Leaves `cap .. 2 cap` hold the weights; node `k` holds the sum of its
    /// children `2k` and `2k + 1`, recomputed (never decremented) on every
    /// removal, so the tree carries no rounding drift.
    tree: Vec<f64>,
    cap: usize,
}

impl WeightedOrder {
    /// The order over the cells `0 .. weights.len()`.
    ///
    /// # Panics
    ///
    /// Panics if a weight is negative or not finite, or if there are more
    /// than `u32::MAX` weights.
    #[must_use]
    pub fn new(seed: u64, sample: u32, weights: &[f64]) -> Self {
        assert!(u32::try_from(weights.len()).is_ok(), "too many cells");
        assert!(
            weights.iter().all(|w| w.is_finite() && *w >= 0.0),
            "weights must be finite and non-negative"
        );
        let cap = weights.len().next_power_of_two().max(1);
        let mut tree = vec![0.0; 2 * cap];
        tree[cap..cap + weights.len()].copy_from_slice(weights);
        for k in (1..cap).rev() {
            tree[k] = tree[2 * k] + tree[2 * k + 1];
        }
        Self {
            seed,
            sample,
            i: 0,
            tree,
            cap,
        }
    }

    /// The weight not yet drawn.
    #[must_use]
    pub fn remaining_weight(&self) -> f64 {
        self.tree[1]
    }
}

impl Iterator for WeightedOrder {
    type Item = u32;

    fn next(&mut self) -> Option<u32> {
        let total = self.tree[1];
        if total <= 0.0 {
            return None;
        }
        let u = uniform(&mut stream(self.seed, self.sample, self.i));
        self.i += 1;
        let mut target = u * total;
        let mut node = 1;
        while node < self.cap {
            let (l, r) = (self.tree[2 * node], self.tree[2 * node + 1]);
            if r <= 0.0 || (l > 0.0 && target < l) {
                node *= 2;
            } else {
                target -= l;
                node = 2 * node + 1;
            }
        }
        self.tree[node] = 0.0;
        let mut k = node / 2;
        while k >= 1 {
            self.tree[k] = self.tree[2 * k] + self.tree[2 * k + 1];
            k /= 2;
        }
        // The leaf index is below cap + weights.len() <= cap + u32::MAX.
        Some(u32::try_from(node - self.cap).expect("cell index fits u32"))
    }
}

/// Union-find node of the top electrode.
const TOP: u32 = 0;
/// Union-find node of the bottom electrode.
const BOTTOM: u32 = 1;

/// Incremental breakdown detector: add defective cells one at a time and ask
/// whether a defective cluster connects the electrodes. See the module
/// documentation.
///
/// ```
/// use frenkel::lattice::{Lattice, NeighbourRule};
/// use frenkel::parameter::{Parameter, Source};
/// use frenkel::percolation::Detector;
///
/// let a0 = Parameter::new(1.0e-9, "m", Source::Assumed, None);
/// let area = Parameter::new(4.0e-18, "m^2", Source::Assumed, None);
/// let t_ox = Parameter::new(2.0e-9, "m", Source::Assumed, None);
/// let lattice = Lattice::from_parameters(a0, area, t_ox).unwrap(); // 2 x 2 x 2
///
/// let mut d = Detector::new(lattice, NeighbourRule::Face);
/// assert!(!d.add(lattice.index(0, 0, 0).unwrap()));
/// assert!(d.add(lattice.index(0, 0, 1).unwrap()));
/// assert_eq!(d.breakdown_path().unwrap().len(), 2);
/// ```
#[derive(Debug, Clone)]
pub struct Detector {
    lattice: Lattice,
    rule: NeighbourRule,
    /// Cell -> union-find node (nodes 0 and 1 are the electrodes).
    node: CellMap<u32>,
    parent: Vec<u32>,
    size: Vec<u32>,
    /// Defective cells in the order they were added.
    cells: Vec<u32>,
    broken: bool,
    /// Conductor cell -> conductor index; empty unless built by
    /// [`Detector::with_conductors`].
    conductor_of: CellMap<u32>,
    /// Number of conductor nodes (ids `2 .. 2 + conductor_count`).
    conductor_count: u32,
}

impl Detector {
    /// An empty detector (no defects) for `lattice` under `rule`.
    #[must_use]
    pub fn new(lattice: Lattice, rule: NeighbourRule) -> Self {
        Self {
            lattice,
            rule,
            node: CellMap::default(),
            parent: vec![TOP, BOTTOM],
            size: vec![1, 1],
            cells: Vec::new(),
            broken: false,
            conductor_of: CellMap::default(),
            conductor_count: 0,
        }
    }

    /// A detector that starts from the defective `cells` (a starting
    /// population, [`crate::initial_defects`]): the same as [`Detector::new`]
    /// followed by [`Detector::add`] for each cell in order, so with no cells
    /// it is [`Detector::new`]. Check [`Detector::is_broken_down`]: seeded
    /// cells may already connect the electrodes.
    ///
    /// # Panics
    ///
    /// Panics if a cell is not a cell of the lattice.
    #[must_use]
    pub fn seeded(lattice: Lattice, rule: NeighbourRule, cells: &[u32]) -> Self {
        let mut d = Self::new(lattice, rule);
        for &c in cells {
            d.add(c);
        }
        d
    }

    /// An empty detector in **conductor mode**: `conductors[k]` is a set of
    /// lattice cells that are metal, not oxide (never defective), and a
    /// defective cell touches conductor `k` when a neighbour of it under the
    /// rule is a cell of `k`. The top and bottom electrode nodes are not used,
    /// so [`Detector::is_broken_down`] stays false; ask
    /// [`Detector::conductors_connected`] instead. See the module
    /// documentation, "Conductors".
    ///
    /// # Panics
    ///
    /// Panics if a conductor cell is outside the lattice or in two
    /// conductors.
    #[must_use]
    pub fn with_conductors(lattice: Lattice, rule: NeighbourRule, conductors: &[Vec<u32>]) -> Self {
        let mut d = Self::new(lattice, rule);
        d.conductor_count = u32::try_from(conductors.len()).expect("conductor count fits u32");
        for (k, cells) in conductors.iter().enumerate() {
            let id = u32::try_from(d.parent.len()).expect("node count fits u32");
            d.parent.push(id);
            d.size.push(1);
            let k = u32::try_from(k).expect("conductor count fits u32");
            for &c in cells {
                assert!(
                    c < lattice.cell_count(),
                    "conductor cell {c} outside lattice"
                );
                assert!(
                    d.conductor_of.insert(c, k).is_none(),
                    "cell {c} is in two conductors"
                );
            }
        }
        d
    }

    /// True if conductors `a` and `b` (indices into the slice given to
    /// [`Detector::with_conductors`]) are joined by a chain of defective cells.
    ///
    /// # Panics
    ///
    /// Panics if an index is not a conductor.
    pub fn conductors_connected(&mut self, a: u32, b: u32) -> bool {
        assert!(a < self.conductor_count && b < self.conductor_count);
        self.find(2 + a) == self.find(2 + b)
    }

    /// The lattice.
    #[must_use]
    pub const fn lattice(&self) -> &Lattice {
        &self.lattice
    }

    /// The neighbour rule.
    #[must_use]
    pub const fn rule(&self) -> NeighbourRule {
        self.rule
    }

    /// Number of defective cells.
    #[must_use]
    pub fn defect_count(&self) -> u32 {
        // At most Lattice::cell_count() <= u32::MAX - 1 distinct cells (the
        // lattice cap), so the count fits u32.
        u32::try_from(self.cells.len()).expect("defect count fits u32")
    }

    /// The defective cells, in the order they were added.
    #[must_use]
    pub fn defects(&self) -> &[u32] {
        &self.cells
    }

    /// True if `cell` is defective.
    #[must_use]
    pub fn is_defective(&self, cell: u32) -> bool {
        self.node.contains_key(&cell)
    }

    /// True once a defective cluster connects the two electrodes.
    #[must_use]
    pub const fn is_broken_down(&self) -> bool {
        self.broken
    }

    fn find(&mut self, mut x: u32) -> u32 {
        // Path halving.
        while self.parent[x as usize] != x {
            let grandparent = self.parent[self.parent[x as usize] as usize];
            self.parent[x as usize] = grandparent;
            x = grandparent;
        }
        x
    }

    fn union(&mut self, a: u32, b: u32) {
        let (ra, rb) = (self.find(a), self.find(b));
        if ra == rb {
            return;
        }
        let (big, small) = if self.size[ra as usize] >= self.size[rb as usize] {
            (ra, rb)
        } else {
            (rb, ra)
        };
        self.parent[small as usize] = big;
        self.size[big as usize] += self.size[small as usize];
    }

    /// Makes `cell` defective and returns [`Detector::is_broken_down`]. Adding
    /// a cell that is already defective changes nothing.
    ///
    /// # Panics
    ///
    /// Panics if `cell` is not a cell of the lattice.
    pub fn add(&mut self, cell: u32) -> bool {
        assert!(
            cell < self.lattice.cell_count(),
            "cell {cell} outside lattice"
        );
        if self.node.contains_key(&cell) {
            return self.broken;
        }
        assert!(
            !self.conductor_of.contains_key(&cell),
            "cell {cell} is a conductor cell, not oxide"
        );
        // Node ids are defects + 2 + conductors (TOP and BOTTOM take 0 and 1). The lattice
        // caps cells at u32::MAX - 1, so the largest id, u32::MAX, fits u32.
        let id = u32::try_from(self.parent.len()).expect("node count fits u32");
        self.parent.push(id);
        self.size.push(1);
        self.node.insert(cell, id);
        self.cells.push(cell);
        let conductor_mode = self.conductor_count > 0;
        if !conductor_mode {
            if self.lattice.touches_top(cell) {
                self.union(id, TOP);
            }
            if self.lattice.touches_bottom(cell) {
                self.union(id, BOTTOM);
            }
        }
        let lattice = self.lattice;
        for nb in lattice.neighbours(cell, self.rule) {
            if let Some(&other) = self.node.get(&nb) {
                self.union(id, other);
            }
            if let Some(&k) = self.conductor_of.get(&nb) {
                self.union(id, 2 + k);
            }
        }
        if !self.broken && !conductor_mode {
            self.broken = self.find(TOP) == self.find(BOTTOM);
        }
        self.broken
    }

    /// One shortest chain of defective cells from layer 0 to layer `nz - 1`,
    /// ordered top to bottom, or `None` before breakdown. Deterministic; see
    /// the module documentation.
    #[must_use]
    pub fn breakdown_path(&self) -> Option<Vec<u32>> {
        if !self.broken {
            return None;
        }
        Some(shortest_path(&self.lattice, self.rule, &self.cells, |c| {
            self.is_defective(c)
        }))
    }
}

/// The breadth-first shortest path of [`Detector::breakdown_path`], over the
/// defective `cells` (with `is_defective` their membership test). Shared by
/// both detector paths, so the path is the same function of the defect set.
fn shortest_path(
    lattice: &Lattice,
    rule: NeighbourRule,
    cells: &[u32],
    is_defective: impl Fn(u32) -> bool,
) -> Vec<u32> {
    let mut sources: Vec<u32> = cells
        .iter()
        .copied()
        .filter(|&c| lattice.touches_top(c))
        .collect();
    sources.sort_unstable();
    let mut prev: CellMap<Option<u32>> = CellMap::default();
    let mut queue = VecDeque::new();
    for s in sources {
        prev.insert(s, None);
        queue.push_back(s);
    }
    while let Some(c) = queue.pop_front() {
        if lattice.touches_bottom(c) {
            let mut path = vec![c];
            let mut at = c;
            while let Some(p) = prev[&at] {
                path.push(p);
                at = p;
            }
            path.reverse();
            return path;
        }
        for nb in lattice.neighbours(c, rule) {
            if is_defective(nb) && !prev.contains_key(&nb) {
                prev.insert(nb, Some(c));
                queue.push_back(nb);
            }
        }
    }
    unreachable!("union-find reports breakdown but no spanning path was found")
}

/// The breakdown of one Monte Carlo sample.
#[derive(Debug, Clone, PartialEq)]
pub struct SampleResult {
    /// The sample index.
    pub sample: u32,
    /// `k`: the number of defective cells at breakdown.
    pub defects: u32,
    /// `N_BD = k / (nx ny nz a0^3)`, the critical defect density, in m^-3.
    pub n_bd: f64,
    /// The cell whose defect caused breakdown. It lies on `path`.
    pub last_defect: u32,
    /// One shortest breakdown path, top layer to bottom layer.
    pub path: Vec<u32>,
}

/// Which detector [`run_sample`] uses. Both give bit-identical results; they
/// differ only in speed and constant memory. See the module documentation,
/// "Detector paths".
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum DetectorPath {
    /// [`Detector`]: a `HashMap` node map, no look-ahead.
    Library,
    /// A sparse open-addressing node map whose buckets are prefetched
    /// [`LOOKAHEAD`] defects ahead along the defect order.
    Prefetch,
}

/// The smallest lattice, in cells, on which [`run_sample`] uses
/// [`DetectorPath::Prefetch`]. A function of the lattice alone, so a result
/// never depends on timing or the host. Measured on one host, see "Detector
/// paths" in the module documentation: the prefetch path was 9 to 27 % slower
/// at 1e5 to 1.6e6 cells and 3 to 16 % faster from 3.1e6 cells up.
pub const PREFETCH_MIN_CELLS: u32 = 4_000_000;

/// How many defects ahead the prefetch path prefetches (`pf4` in
/// `docs/reports/m10-baseline.md`; 4, 16 and 64 differ by about the
/// pass-to-pass scatter).
pub const LOOKAHEAD: usize = 4;

/// The path [`run_sample`] takes on `lattice`: [`DetectorPath::Prefetch`] from
/// [`PREFETCH_MIN_CELLS`] cells up, else [`DetectorPath::Library`]. The gate is
/// on the cell count, which is an input, not on the defect count at
/// breakdown, which is an outcome.
#[must_use]
pub fn detector_path(lattice: &Lattice) -> DetectorPath {
    if lattice.cell_count() >= PREFETCH_MIN_CELLS {
        DetectorPath::Prefetch
    } else {
        DetectorPath::Library
    }
}

/// Sparse cell -> node-id map on open addressing with linear probing, so that
/// the bucket of a key is known and can be prefetched (the `hashbrown`-based
/// map of [`Detector`] hides it). The bucket is the low bits of the cell index
/// (`cell mod capacity`): defects are a uniformly random subset of the cells,
/// so the buckets stay evenly loaded, and the `x` neighbours of a cell fall in
/// adjacent buckets. Starts at 16 buckets and doubles, rehashing, whenever an
/// insert would take the load factor above 1/2, so its size follows the
/// defects drawn, not the lattice. `u32::MAX` marks an empty bucket (a cell
/// index is below `u32::MAX - 1`). Only lookups and inserts of absent keys.
#[derive(Debug, Clone)]
struct NodeTable {
    /// `[cell, node id]`, interleaved so a probe touches one cache line.
    e: Vec<[u32; 2]>,
    mask: usize,
    len: usize,
}

impl NodeTable {
    const EMPTY: u32 = u32::MAX;

    fn new() -> Self {
        Self::with_capacity(16)
    }

    fn with_capacity(cap: usize) -> Self {
        Self {
            e: vec![[Self::EMPTY, 0]; cap],
            mask: cap - 1,
            len: 0,
        }
    }

    #[inline(always)]
    const fn home(&self, key: u32) -> usize {
        key as usize & self.mask
    }

    #[inline(always)]
    fn prefetch(&self, key: u32) {
        crate::mem::prefetch_read(&self.e[self.home(key)]);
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

    /// Inserts a key that is not present.
    fn insert_new(&mut self, key: u32, val: u32) {
        if 2 * (self.len + 1) > self.e.len() {
            let mut bigger = Self::with_capacity(2 * self.e.len());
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

/// [`Detector`]'s algorithm on a [`NodeTable`], with `parent` and `size`
/// interleaved, for [`DetectorPath::Prefetch`]. Node ids, union by size (ties
/// to the first root) and path halving are the same, so it breaks down at the
/// same defect, and its path is computed by the same [`shortest_path`].
struct PrefetchDetector {
    lattice: Lattice,
    rule: NeighbourRule,
    node: NodeTable,
    /// `[parent, size]` per node (nodes 0 and 1 are the electrodes).
    e: Vec<[u32; 2]>,
    cells: Vec<u32>,
}

impl PrefetchDetector {
    fn new(lattice: Lattice, rule: NeighbourRule) -> Self {
        Self {
            lattice,
            rule,
            node: NodeTable::new(),
            e: vec![[TOP, 1], [BOTTOM, 1]],
            cells: Vec::new(),
        }
    }

    fn find(&mut self, mut x: u32) -> u32 {
        // Path halving.
        while self.e[x as usize][0] != x {
            let grandparent = self.e[self.e[x as usize][0] as usize][0];
            self.e[x as usize][0] = grandparent;
            x = grandparent;
        }
        x
    }

    fn union(&mut self, a: u32, b: u32) {
        let (ra, rb) = (self.find(a), self.find(b));
        if ra == rb {
            return;
        }
        let (big, small) = if self.e[ra as usize][1] >= self.e[rb as usize][1] {
            (ra, rb)
        } else {
            (rb, ra)
        };
        self.e[small as usize][0] = big;
        self.e[big as usize][1] += self.e[small as usize][1];
    }

    /// Prefetches the buckets that adding `cell` will probe.
    fn prefetch_for(&self, cell: u32) {
        self.node.prefetch(cell);
        for nb in self.lattice.neighbours(cell, self.rule) {
            self.node.prefetch(nb);
        }
    }

    /// [`Detector::add`] for a cell not yet defective (a [`DefectOrder`]
    /// never repeats a cell); returns whether the lattice has broken down.
    fn add_new(&mut self, cell: u32) -> bool {
        let id = u32::try_from(self.e.len()).expect("node count fits u32");
        self.e.push([id, 1]);
        self.node.insert_new(cell, id);
        self.cells.push(cell);
        if self.lattice.touches_top(cell) {
            self.union(id, TOP);
        }
        if self.lattice.touches_bottom(cell) {
            self.union(id, BOTTOM);
        }
        let lattice = self.lattice;
        for nb in lattice.neighbours(cell, self.rule) {
            if let Some(other) = self.node.get(nb) {
                self.union(id, other);
            }
        }
        self.find(TOP) == self.find(BOTTOM)
    }
}

/// Runs sample `sample` of the run `seed` on the path chosen by
/// [`detector_path`]: draws defects in [`DefectOrder`] until breakdown. Every
/// lattice breaks down at the latest when all cells are defective.
#[must_use]
pub fn run_sample(lattice: &Lattice, rule: NeighbourRule, seed: u64, sample: u32) -> SampleResult {
    run_sample_on(lattice, rule, seed, sample, detector_path(lattice))
}

/// [`run_sample`] on a chosen [`DetectorPath`]. The result is bit-identical on
/// either path (tested in `crates/frenkel/tests/percolation_determinism.rs`);
/// this exists to test and to time each path.
#[must_use]
pub fn run_sample_on(
    lattice: &Lattice,
    rule: NeighbourRule,
    seed: u64,
    sample: u32,
    path: DetectorPath,
) -> SampleResult {
    let order = DefectOrder::new(seed, sample, lattice.cell_count());
    let (defects, last_defect, path) = match path {
        DetectorPath::Library => run_library(lattice, rule, order),
        DetectorPath::Prefetch => run_prefetch(lattice, rule, order),
    };
    SampleResult {
        sample,
        defects,
        n_bd: f64::from(defects) / lattice.volume(),
        last_defect,
        path,
    }
}

fn run_library(lattice: &Lattice, rule: NeighbourRule, order: DefectOrder) -> (u32, u32, Vec<u32>) {
    let mut detector = Detector::new(*lattice, rule);
    let mut last_defect = None;
    for cell in order {
        last_defect = Some(cell);
        if detector.add(cell) {
            break;
        }
    }
    (
        detector.defect_count(),
        last_defect.expect("a lattice has at least one cell"),
        detector
            .breakdown_path()
            .expect("a fully defective lattice is broken down"),
    )
}

/// The look-ahead only draws the order earlier: [`DefectOrder`] is a pure
/// function of `(seed, sample, i)`, so pulling [`LOOKAHEAD`] draws early (and
/// dropping the unused ones at breakdown) changes no value.
fn run_prefetch(
    lattice: &Lattice,
    rule: NeighbourRule,
    mut order: DefectOrder,
) -> (u32, u32, Vec<u32>) {
    let mut detector = PrefetchDetector::new(*lattice, rule);
    // Cells i ..= i + LOOKAHEAD of the order, the current one first.
    let mut window: VecDeque<u32> = order.by_ref().take(LOOKAHEAD).collect();
    let mut last_defect = None;
    loop {
        if let Some(next) = order.next() {
            detector.prefetch_for(next);
            window.push_back(next);
        }
        let Some(cell) = window.pop_front() else {
            break;
        };
        last_defect = Some(cell);
        if detector.add_new(cell) {
            break;
        }
    }
    let defects = u32::try_from(detector.cells.len()).expect("defect count fits u32");
    let path = shortest_path(&detector.lattice, detector.rule, &detector.cells, |c| {
        detector.node.get(c).is_some()
    });
    (
        defects,
        last_defect.expect("a lattice has at least one cell"),
        path,
    )
}

/// Why [`run`] refused a run.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PercolationError {
    /// The sample indices `first .. first + count` go past `u32::MAX`
    /// (`frenkel::rng` keys at most 2^32 samples).
    TooManySamples {
        /// First sample index.
        first: u32,
        /// Number of samples asked for.
        count: u64,
    },
}

impl fmt::Display for PercolationError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match *self {
            Self::TooManySamples { first, count } => TooManySamples { first, count }.fmt(f),
        }
    }
}

impl std::error::Error for PercolationError {}

/// Runs samples `first .. first + count` in parallel on the current rayon
/// pool and returns their results in sample order. Bit-identical on any
/// thread count.
///
/// # Errors
///
/// Returns [`PercolationError::TooManySamples`] if a sample index would
/// exceed `u32::MAX`.
pub fn run(
    lattice: &Lattice,
    rule: NeighbourRule,
    seed: u64,
    first: u32,
    count: u64,
) -> Result<Vec<SampleResult>, PercolationError> {
    run_samples(first, count, |s| run_sample(lattice, rule, seed, s)).map_err(
        |TooManySamples { first, count }| PercolationError::TooManySamples { first, count },
    )
}

#[cfg(test)]
mod tests {
    use super::{DefectOrder, NodeTable};

    #[test]
    fn swap_storage_stays_sparse() {
        let mut order = DefectOrder::new(3, 0, u32::MAX);
        for _ in 0..1000 {
            order.next().unwrap();
        }
        assert!(order.swaps.len() <= 1000);
    }

    #[test]
    fn node_table_stays_sparse_and_finds_keys() {
        // Keys spread over the whole u32 range, as on a lattice at the cell
        // cap: the table is sized by the keys inserted, never by their range.
        let key = |i: u32| i.wrapping_mul(2_654_435_761) % (u32::MAX - 1);
        let mut t = NodeTable::new();
        for i in 0..1000 {
            t.insert_new(key(i), i);
        }
        assert!(t.e.len() <= 4096);
        for i in 0..1000 {
            assert_eq!(t.get(key(i)), Some(i));
        }
        assert_eq!(t.get(key(1000)), None);
    }
}
