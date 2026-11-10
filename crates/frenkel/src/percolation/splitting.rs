//! Rare-event estimate of the breakdown probability by multilevel splitting
//! (M11): `P(N_BD ≤ k)` at per-device probabilities far below what brute-force
//! [`run`](super::run) can sample.
//!
//! # Method
//!
//! The estimand is `P_k`, the probability that a lattice has broken down
//! within its first `k` defects. The method is fixed-effort multilevel
//! splitting: Glasserman, Heidelberger, Shahabuddin and Zajic, "Multilevel
//! splitting for estimating rare event probabilities", Operations Research 47,
//! 585 (1999), and Cérou and Guyader, "Adaptive multilevel splitting for rare
//! event analysis", Stochastic Analysis and Applications 25, 417 (2007), both
//! **\[unchecked\]**: the method is taken as the abstracts state it (the
//! rare event is reached through a chain of nested, less rare events; at each
//! level the trajectories that reached it are cloned and continued with fresh
//! randomness; the probability is the product of the per-level conditional
//! fractions). No code is ported.
//!
//! Progress is scored by the **layer extent** of a cluster: the number of
//! layers between the lowest and highest defective cell of one union-find
//! component (the electrodes count as nodes of their components, as in
//! [`Detector`]). It never decreases as defects are added, it equals the layer
//! count `nz` exactly when the lattice has broken down, and a component of
//! extent `e` needs at least `e` defects. Level `j` is "extent at least
//! `θ_j` within the first `k` defects"; the thresholds are strictly
//! increasing, the last level is breakdown itself, so the events are nested
//! and `P_k = ∏ P(level j | level j-1)`.
//!
//! One *root* (an independent replicate) runs `particles` trajectories per
//! level. Level 0 starts them from empty lattices. Level `j` clones, round
//! robin in particle order, the states of the level `j - 1` particles at the
//! step they first reached `θ_{j-1}`, and continues each clone with fresh
//! draws up to step `k`. The root's estimate is `∏ s_j / particles` with `s_j`
//! the number of level-`j` survivors (`0` if a level has none). It is unbiased
//! for `P_k`. The reported value is the mean over the `roots` replicates and
//! the interval is the normal interval of that mean from the replicate
//! variance (`z` = 1.96 \[textbook\]).
//!
//! The continuation of a clone is exact: given its first `i` defects, the
//! rest of a [`DefectOrder`] is a uniform draw of the remaining cells, so
//! re-keying the order at step `i` changes the draw but not its law.
//!
//! The lattice-only levels are bounded by `nz`, so per-level conditional
//! probabilities, not the number of levels, set the reachable rarity; the
//! caller places levels with [`SplittingConfig::levels`].
//!
//! # Keying
//!
//! `DefectOrder` draws from `stream(seed, sample, i)`, which has no purpose
//! field (`# Keying` in [`crate::rng`]). The splitting never keys a stream on
//! the run seed itself: every particle's order is re-keyed on
//! [`particle_seed`]`(seed, root, level, child)`, a mix of the run seed, a
//! fixed domain tag and the three indices, with sample index `0`. So no
//! splitting stream equals a `(seed, sample)` stream of [`run`](super::run) or
//! of the integrator, and no two levels of a root share one.
//!
//! # Determinism
//!
//! A root's whole tree is a pure function of `(seed, root, config, lattice,
//! rule)`. Roots run in parallel through [`run_samples`] and come back in root
//! order, and the mean and variance are summed sequentially in that order, so
//! the result is bit-identical on any thread count (tested in
//! `crates/frenkel/tests/splitting.rs`).

use std::fmt;

use crate::lattice::{Lattice, NeighbourRule};
use crate::rng::{mix64, run_samples};
use crate::stats::low_tail::{LowTail, RegimeWarning, METHOD_MULTILEVEL_SPLITTING};
use crate::stats::weibull::Interval;

use super::{DefectOrder, Detector, BOTTOM, TOP};

/// Normal quantile for a two-sided 95 % interval \[textbook\].
const Z_95: f64 = 1.959_963_984_540_054;

/// Fewer survivors than this at some level of some root raises
/// [`RegimeWarning::SparseLevels`]: the per-level fraction is then a count of
/// a handful of particles and the replicate variance understates the error.
pub const MIN_SURVIVORS: usize = 5;

/// Domain tag of the splitting seeds (ASCII `SPLITTNG`), so they cannot equal
/// the run seed or another consumer's derived seed.
const TAG: u64 = 0x5350_4C49_5454_4E47;

/// What to estimate and how hard to try.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SplittingConfig {
    /// `k`: the event is breakdown within the first `k` defects.
    pub defects: u32,
    /// Independent replicates; at least 2 (the variance needs two).
    pub roots: u32,
    /// Trajectories per level per root; at least 1.
    pub particles: u32,
    /// Extent thresholds of the intermediate levels, strictly increasing, in
    /// `2 .. nz`. Breakdown is always the last level. Empty: one level, which
    /// is brute force.
    pub levels: Vec<u32>,
}

impl SplittingConfig {
    /// Every intermediate extent `2 .. nz` of `lattice`.
    #[must_use]
    pub fn default_levels(lattice: &Lattice) -> Vec<u32> {
        (2..lattice.layers()).collect()
    }
}

/// Why [`estimate`] refused a request.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SplittingError {
    /// An argument is out of range; the text names it.
    InvalidArgument(&'static str),
}

impl fmt::Display for SplittingError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidArgument(m) => write!(f, "invalid argument: {m}"),
        }
    }
}

impl std::error::Error for SplittingError {}

/// The seed of the particle `child` of `level` of replicate `root`: a
/// bijection-mixed chain of the run seed, [`TAG`] and the indices. Pure in its
/// arguments. See "Keying" in the module documentation.
#[must_use]
pub const fn particle_seed(seed: u64, root: u32, level: u32, child: u32) -> u64 {
    let mut s = mix64(seed ^ TAG);
    s = mix64(s ^ root as u64);
    s = mix64(s ^ level as u64);
    mix64(s ^ child as u64)
}

/// One trajectory: a detector, the order still being drawn, and the layer
/// extent of each union-find component.
#[derive(Clone)]
struct Particle {
    det: Detector,
    order: DefectOrder,
    /// `[lowest, highest]` layer per union-find node id, valid at roots; an
    /// empty range is `[u32::MAX, 0]`.
    range: Vec<[u32; 2]>,
    /// Largest extent of any component so far.
    best: u32,
    steps: u32,
}

const EMPTY: [u32; 2] = [u32::MAX, 0];

impl Particle {
    fn fresh(lattice: &Lattice, rule: NeighbourRule, seed: u64) -> Self {
        Self {
            det: Detector::new(*lattice, rule),
            order: DefectOrder::new(seed, 0, lattice.cell_count()),
            range: vec![EMPTY, EMPTY],
            best: 0,
            steps: 0,
        }
    }

    /// Continues the order with fresh draws from step `steps` on.
    fn rekey(&mut self, seed: u64) {
        self.order.seed = seed;
        self.order.sample = 0;
    }

    fn step(&mut self) {
        let cell = self.order.next().expect("k does not exceed the cell count");
        self.steps += 1;
        let lattice = *self.det.lattice();
        let z = lattice.coords(cell).2;
        let mut roots = Vec::with_capacity(28);
        for nb in lattice.neighbours(cell, self.det.rule()) {
            if let Some(&id) = self.det.node.get(&nb) {
                roots.push(self.det.find(id));
            }
        }
        if lattice.touches_top(cell) {
            roots.push(self.det.find(TOP));
        }
        if lattice.touches_bottom(cell) {
            roots.push(self.det.find(BOTTOM));
        }
        roots.sort_unstable();
        roots.dedup();
        let (mut lo, mut hi) = (z, z);
        for r in roots {
            let [a, b] = self.range[r as usize];
            lo = lo.min(a);
            hi = hi.max(b);
        }
        self.det.add(cell);
        self.range.push(EMPTY);
        let id = self.det.node[&cell];
        let root = self.det.find(id);
        self.range[root as usize] = [lo, hi];
        self.best = self.best.max(hi - lo + 1);
    }

    fn reached(&self, stage: Stage) -> bool {
        match stage {
            Stage::Extent(t) => self.best >= t || self.det.is_broken_down(),
            Stage::Breakdown => self.det.is_broken_down(),
        }
    }

    /// Draws until `stage` is reached or `k` defects are in; true if reached.
    fn advance(&mut self, k: u32, stage: Stage) -> bool {
        while !self.reached(stage) {
            if self.steps >= k {
                return false;
            }
            self.step();
        }
        true
    }
}

#[derive(Clone, Copy)]
enum Stage {
    Extent(u32),
    Breakdown,
}

/// One replicate: its estimate and the fewest survivors at any level.
fn run_root(
    lattice: &Lattice,
    rule: NeighbourRule,
    seed: u64,
    root: u32,
    cfg: &SplittingConfig,
    stages: &[Stage],
) -> (f64, usize) {
    let n = cfg.particles as usize;
    let mut parents: Vec<Particle> = Vec::new();
    let mut p = 1.0;
    let mut fewest = n;
    for (j, &stage) in stages.iter().enumerate() {
        let level = u32::try_from(j).expect("level count fits u32");
        let last = j + 1 == stages.len();
        let mut survivors: Vec<Particle> = Vec::new();
        let mut count = 0usize;
        for c in 0..cfg.particles {
            let s = particle_seed(seed, root, level, c);
            let mut particle = if j == 0 {
                Particle::fresh(lattice, rule, s)
            } else {
                let mut q = parents[c as usize % parents.len()].clone();
                q.rekey(s);
                q
            };
            if particle.advance(cfg.defects, stage) {
                count += 1;
                if !last {
                    survivors.push(particle);
                }
            }
        }
        fewest = fewest.min(count);
        if count == 0 {
            return (0.0, 0);
        }
        p *= count as f64 / n as f64;
        parents = survivors;
    }
    (p, fewest)
}

/// Estimates `P(N_BD ≤ k)` of `lattice` under `rule` by multilevel splitting,
/// with a 95 % interval, as a [`LowTail`] with method
/// [`METHOD_MULTILEVEL_SPLITTING`]. `effective_samples` is
/// `p (1 - p) / se²`, the size of the plain binomial sample that would give
/// the same standard error (`roots * particles` when the error is zero).
/// `extrapolated` is set, with [`RegimeWarning::SparseLevels`], when some
/// level of some root kept fewer than [`MIN_SURVIVORS`] particles; it then
/// says the target lies beyond what the levels support. When no root reaches
/// breakdown the estimate is `0` and the interval `[0, 1]`: no information.
///
/// ```
/// use frenkel::lattice::{Lattice, NeighbourRule};
/// use frenkel::parameter::{Parameter, Source};
/// use frenkel::percolation::splitting::{estimate, SplittingConfig};
///
/// let a0 = Parameter::new(1.0e-9, "m", Source::Assumed, None);
/// let area = Parameter::new(6.4e-17, "m^2", Source::Assumed, None);
/// let t_ox = Parameter::new(4.0e-9, "m", Source::Assumed, None);
/// let lattice = Lattice::from_parameters(a0, area, t_ox).unwrap(); // 8 x 8 x 4
/// let cfg = SplittingConfig {
///     defects: 8,
///     roots: 4,
///     particles: 50,
///     levels: SplittingConfig::default_levels(&lattice),
/// };
/// let tail = estimate(&lattice, NeighbourRule::Face, 1, &cfg).unwrap();
/// assert!((0.0..=1.0).contains(&tail.probability));
/// ```
///
/// # Errors
///
/// [`SplittingError::InvalidArgument`] if `defects` is `0` or above the cell
/// count, `roots < 2`, `particles == 0`, or `levels` is not strictly
/// increasing inside `2 .. nz`.
pub fn estimate(
    lattice: &Lattice,
    rule: NeighbourRule,
    seed: u64,
    cfg: &SplittingConfig,
) -> Result<LowTail, SplittingError> {
    let nz = lattice.layers();
    if cfg.defects == 0 || cfg.defects > lattice.cell_count() {
        return Err(SplittingError::InvalidArgument(
            "defects must be in 1 ..= cell count",
        ));
    }
    if cfg.roots < 2 {
        return Err(SplittingError::InvalidArgument(
            "roots must be at least 2 (the variance needs two replicates)",
        ));
    }
    if cfg.particles == 0 {
        return Err(SplittingError::InvalidArgument(
            "particles must be at least 1",
        ));
    }
    let mut previous = 1;
    for &t in &cfg.levels {
        if t <= previous || t >= nz {
            return Err(SplittingError::InvalidArgument(
                "levels must be strictly increasing inside 2 .. nz",
            ));
        }
        previous = t;
    }
    let stages: Vec<Stage> = cfg
        .levels
        .iter()
        .map(|&t| Stage::Extent(t))
        .chain([Stage::Breakdown])
        .collect();

    let roots = run_samples(0, u64::from(cfg.roots), |r| {
        run_root(lattice, rule, seed, r, cfg, &stages)
    })
    .expect("root indices fit u32");

    // Sequential in root order: independent of the thread count.
    let r = f64::from(cfg.roots);
    let mean = roots.iter().map(|&(p, _)| p).sum::<f64>() / r;
    let var = roots
        .iter()
        .map(|&(p, _)| (p - mean) * (p - mean))
        .sum::<f64>()
        / (r - 1.0);
    let se = (var / r).sqrt();
    let interval = if mean > 0.0 {
        Interval {
            lower: (mean - Z_95 * se).max(0.0),
            upper: (mean + Z_95 * se).min(1.0),
        }
    } else {
        Interval {
            lower: 0.0,
            upper: 1.0,
        }
    };
    let effective_samples = if mean <= 0.0 {
        0.0
    } else if se > 0.0 {
        mean * (1.0 - mean) / (se * se)
    } else {
        r * f64::from(cfg.particles)
    };
    let sparse = roots.iter().any(|&(_, fewest)| fewest < MIN_SURVIVORS);
    Ok(LowTail {
        probability: mean,
        interval,
        method: METHOD_MULTILEVEL_SPLITTING,
        effective_samples,
        extrapolated: sparse,
        warnings: if sparse {
            vec![RegimeWarning::SparseLevels]
        } else {
            Vec::new()
        },
    })
}
