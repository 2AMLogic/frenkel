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

use std::collections::{HashMap, VecDeque};
use std::fmt;
use std::hash::{BuildHasherDefault, Hasher};

use rayon::prelude::*;

use crate::lattice::{Lattice, NeighbourRule};
use crate::rng::{stream, uniform};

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
        }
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
        // Node ids are defects + 2 (TOP and BOTTOM take 0 and 1). The lattice
        // caps cells at u32::MAX - 1, so the largest id, u32::MAX, fits u32.
        let id = u32::try_from(self.parent.len()).expect("node count fits u32");
        self.parent.push(id);
        self.size.push(1);
        self.node.insert(cell, id);
        self.cells.push(cell);
        if self.lattice.touches_top(cell) {
            self.union(id, TOP);
        }
        if self.lattice.touches_bottom(cell) {
            self.union(id, BOTTOM);
        }
        let lattice = self.lattice;
        for nb in lattice.neighbours(cell, self.rule) {
            if let Some(&other) = self.node.get(&nb) {
                self.union(id, other);
            }
        }
        if !self.broken {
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
        let mut sources: Vec<u32> = self
            .cells
            .iter()
            .copied()
            .filter(|&c| self.lattice.touches_top(c))
            .collect();
        sources.sort_unstable();
        let mut prev: CellMap<Option<u32>> = CellMap::default();
        let mut queue = VecDeque::new();
        for s in sources {
            prev.insert(s, None);
            queue.push_back(s);
        }
        while let Some(c) = queue.pop_front() {
            if self.lattice.touches_bottom(c) {
                let mut path = vec![c];
                let mut at = c;
                while let Some(p) = prev[&at] {
                    path.push(p);
                    at = p;
                }
                path.reverse();
                return Some(path);
            }
            for nb in self.lattice.neighbours(c, self.rule) {
                if self.is_defective(nb) && !prev.contains_key(&nb) {
                    prev.insert(nb, Some(c));
                    queue.push_back(nb);
                }
            }
        }
        unreachable!("union-find reports breakdown but no spanning path was found")
    }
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

/// Runs sample `sample` of the run `seed`: draws defects in [`DefectOrder`]
/// until breakdown. Every lattice breaks down at the latest when all cells
/// are defective.
#[must_use]
pub fn run_sample(lattice: &Lattice, rule: NeighbourRule, seed: u64, sample: u32) -> SampleResult {
    let mut detector = Detector::new(*lattice, rule);
    let mut last_defect = None;
    for cell in DefectOrder::new(seed, sample, lattice.cell_count()) {
        last_defect = Some(cell);
        if detector.add(cell) {
            break;
        }
    }
    let defects = detector.defect_count();
    SampleResult {
        sample,
        defects,
        n_bd: f64::from(defects) / lattice.volume(),
        last_defect: last_defect.expect("a lattice has at least one cell"),
        path: detector
            .breakdown_path()
            .expect("a fully defective lattice is broken down"),
    }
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
        match self {
            Self::TooManySamples { first, count } => write!(
                f,
                "{count} samples from index {first} go past the last sample index {}",
                u32::MAX
            ),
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
    if count == 0 {
        return Ok(Vec::new());
    }
    let last = u64::from(first) + (count - 1);
    let last =
        u32::try_from(last).map_err(|_| PercolationError::TooManySamples { first, count })?;
    Ok((first..=last)
        .into_par_iter()
        .map(|s| run_sample(lattice, rule, seed, s))
        .collect())
}

#[cfg(test)]
mod tests {
    use super::{run, DefectOrder, PercolationError};
    use crate::lattice::{Lattice, NeighbourRule};
    use crate::parameter::{Parameter, Source};

    fn lattice(lateral: u32, layers: u32) -> Lattice {
        let a0 = 1.0e-9;
        let side = f64::from(lateral) * a0;
        Lattice::from_parameters(
            Parameter::new(a0, "m", Source::Assumed, None),
            Parameter::new(side * side, "m^2", Source::Assumed, None),
            Parameter::new(f64::from(layers) * a0, "m", Source::Assumed, None),
        )
        .unwrap()
    }

    #[test]
    fn sample_count_limit() {
        let l = lattice(2, 2);
        assert_eq!(
            run(&l, NeighbourRule::Face, 0, u32::MAX, 2),
            Err(PercolationError::TooManySamples {
                first: u32::MAX,
                count: 2
            })
        );
        assert_eq!(
            run(&l, NeighbourRule::Face, 0, 0, (1 << 32) + 1).unwrap_err(),
            PercolationError::TooManySamples {
                first: 0,
                count: (1 << 32) + 1
            }
        );
        assert_eq!(
            run(&l, NeighbourRule::Face, 0, u32::MAX, 1).unwrap().len(),
            1
        );
        assert!(run(&l, NeighbourRule::Face, 0, 5, 0).unwrap().is_empty());
    }

    #[test]
    fn swap_storage_stays_sparse() {
        let mut order = DefectOrder::new(3, 0, u32::MAX);
        for _ in 0..1000 {
            order.next().unwrap();
        }
        assert!(order.swaps.len() <= 1000);
    }
}
