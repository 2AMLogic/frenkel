//! Time integration of defect generation (M2): from a per-cell rate to the
//! time to breakdown `t_BD` and the charge to breakdown `Q_BD` of each Monte
//! Carlo sample.
//!
//! Design: `docs/design/m2-kinetics.md`, section 5. Kinetic Monte Carlo of
//! the Gillespie family (D. T. Gillespie, J. Comput. Phys. 22, 403 (1976),
//! doi:10.1016/0021-9991(76)90041-3) in the next-reaction form (M. A. Gibson
//! and J. Bruck, J. Phys. Chem. A 104, 1876 (2000), doi:10.1021/jp993732q),
//! with one counter-addressed unit-exponential variate per cell. Both papers
//! are **\[unchecked\]**: neither could be opened when this module was
//! written; the algorithm below is the one stated in the design note, and
//! the tests check it against textbook order statistics of exponentials
//! instead of against a number from either paper.
//!
//! # Variates
//!
//! Cell `i` of sample `s` gets one unit-exponential variate
//!
//! ```text
//! E_i = -ln(1 - u),   u = rng::uniform(&mut rng::stream(seed, s, i))  (first draw)
//! ```
//!
//! ([`variate`]), a pure function of `(seed, s, i)`. `u` has 53 random bits,
//! so `1 - u >= 2^-53` and `E_i <= 53 ln 2 ≈ 36.7`, always finite. No cut-off
//! in `E_i` is applied: all `K` variates are held (design note 5.2 allows a
//! cut-off only if holding them is infeasible).
//!
//! **This module never calls [`crate::percolation::DefectOrder`].** That
//! shuffle keys draw `i` on the same `(seed, sample, i)`, so mixing the two in
//! one sample would make cell `i`'s variate equal to draw `i` of the shuffle.
//! In M2 the defect order is the sort of the `E_i`.
//!
//! # Separable path (exact time change)
//!
//! When the law is separable ([`GenerationRate::is_separable`]) and the
//! stress does not depend on the defect state, the rate of every vacant cell
//! is `g(t) = rate(drive(t))` (M2: `shape ≡ 1`). With `Γ(t) = ∫₀ᵗ g`, cell `i`
//! becomes a defect at the `τ_i` solving `Γ(τ_i) = E_i` (design note 5.2).
//! `Γ` is increasing, so the event order is the order of `(E_i, i)`: the
//! variates are sorted, fed to the [`Detector`] in that order, and
//! `t_BD = Γ⁻¹(E_(k))` for the event `k` that first connects the electrodes.
//! That is one root solve per sample, not one per cell.
//!
//! `Γ` is either a caller-supplied closed form ([`Problem::with_cumulative`])
//! or a fixed-order composite Gauss–Legendre integral of `g`
//! ([`QUADRATURE_ORDER`] nodes on each of [`QUADRATURE_PANELS`] panels per
//! stress segment). The inverse is a bracket search (halving or doubling
//! from `E/g(0)`) followed by [`bisect`] to the relative tolerance
//! [`TIME_REL_TOL`].
//!
//! # Next-reaction path
//!
//! Otherwise (a non-separable law such as hydrogen release, or a stress whose
//! drive depends on the defect state), the drive must be constant between
//! stress breakpoints and events ([`Stress::is_piecewise_constant`]), and a
//! next-reaction loop runs. In Gibson and Bruck's form each vacant cell has a
//! putative time `τ_i`; when its rate changes from `r_old` to `r_new` at
//! time `t`, it is rescaled to `t + (r_old/r_new)(τ_i - t)`, which keeps the
//! unconsumed hazard `r (τ_i - t) = E_i - H_i(t)` invariant. Under the
//! uniform M2 drive every vacant cell has the same rate, so every vacant cell
//! is affected by every drive change and all share one consumed hazard
//! `H(t) = ∫₀ᵗ r`. The loop therefore stores `H` once and rescales all cells
//! in O(1) by changing `r`: cell `i` fires when `H` reaches `E_i`, the order
//! is again the order of `(E_i, i)`, and the time between events is
//! `ΔH / r`. The same variates and the same `(time, cell)` tie-break are used
//! as on the separable path. `crates/frenkel/tests/integrator_analytic.rs`
//! checks this against a brute-force reference that keeps every cell's
//! putative time and rescales all of them at every event.
//!
//! The loop keeps the defect cells in event order and asks the stress for
//! the drive through [`Stress::try_drive_at`] at `t = 0`, at each breakpoint
//! and, for a state-dependent stress, after each event. A stress that cannot
//! supply a drive for the present defect set (constant current with no
//! operating point) stops the sample there: it is reported in
//! [`SampleResult::stress_failure`] with `t_bd = None`, never clamped and
//! never a panic.
//!
//! # Charge, validity and calibration
//!
//! `Q_BD = ∫₀^{t_BD} J dt` with `J` the stress's current density. It is
//! accumulated in one thread, in event order (next-reaction path) or by the
//! same fixed quadrature over the stress segments (separable path), so it is
//! a fixed function of the sample. A stress that sets no current density
//! gives no `Q_BD`.
//!
//! [`Validity::check`] allocates, so it is called once per drive change: on
//! the separable path at `t = 0`, at each stress
//! breakpoint before `t_BD` and at `t_BD` (the drive is monotone between
//! breakpoints, [`Stress::breakpoints`], so the ends of a segment bound it).
//! A breakpoint is checked at both limits: [`Stress::drive`] gives the right
//! limit, the start of the next segment, and [`Stress::drive_before`] the
//! left limit, the end of the segment that finishes there, which a segment
//! ending in a jump reaches only as `t → b⁻` (#141). The left limit is
//! checked only when it differs from the right one, so a stress without
//! jumps is checked as often as before. On the next-reaction path the check
//! runs whenever the drive differs from the last one checked (the drive is
//! constant between breakpoints there, so each left limit was already
//! checked as the start of its segment). Only a state-dependent stress can change the drive at an event,
//! and then the check costs far less than the stress's own update (a stack
//! solve, for constant current). Each quantity found out of range is reported once per sample in
//! [`SampleResult::out_of_range`], together with the oxide thickness if it
//! is outside [`Validity::oxide_thickness`] (design note sections 4 and 7:
//! extrapolation is reported, not silent).
//!
//! Absolute times are only as good as the law's `λ_ref`, which is `assumed`
//! until calibration (M6; design note section 3).
//! [`SampleResult::time_calibrated`] records this per result.
//!
//! # Parallelism and determinism
//!
//! [`run`] maps samples in parallel, exactly as [`crate::percolation::run`]
//! does: sample `s` reads only the streams `(seed, s, cell)` and is processed
//! in one thread, results are collected in sample order and nothing is
//! reduced in parallel. `t_BD` and `Q_BD` are bit-identical on any thread
//! count (`crates/frenkel/tests/integrator_determinism.rs`).

use std::fmt;

use rayon::prelude::*;

use crate::kinetics::{Drive, GenerationRate, MissingDrive, OutOfRange, Validity};
use crate::lattice::{Lattice, NeighbourRule};
use crate::numerics::{bisect, GaussLegendre};
use crate::percolation::Detector;
use crate::rng::{stream, uniform};

/// Gauss–Legendre order of each quadrature panel for `Γ(t)` and `Q_BD`.
/// Numerical parameter, `assumed` (`docs/data-provenance.md`): exact for
/// polynomial integrands up to degree 31 on each panel.
pub const QUADRATURE_ORDER: usize = 16;

/// Equal-width panels per stress segment for `Γ(t)` and `Q_BD`. Numerical
/// parameter, `assumed` (`docs/data-provenance.md`).
pub const QUADRATURE_PANELS: usize = 8;

/// Relative tolerance of the root solve `Γ(t_BD) = E_(k)`, as a fraction of
/// the bracket's upper end. Numerical parameter, `assumed`
/// (`docs/data-provenance.md`).
pub const TIME_REL_TOL: f64 = 1.0e-13;

/// Iteration cap of the bisection (far above the ~45 halvings that
/// [`TIME_REL_TOL`] needs).
const MAX_BISECTIONS: usize = 200;

/// Cap on the halving or doubling steps of the bracket search; `2^±2100`
/// spans every positive finite `f64`.
const MAX_BRACKET_STEPS: usize = 2100;

/// The unit-exponential variate `E = -ln(1 - u)` of `cell` in `sample` of the
/// run `seed`, from the first uniform draw of `rng::stream(seed, sample,
/// cell)`. Finite and at most `53 ln 2 ≈ 36.74`.
///
/// ```
/// let e = frenkel::integrator::variate(7, 0, 3);
/// assert!(e >= 0.0 && e < 36.8);
/// assert_eq!(e.to_bits(), frenkel::integrator::variate(7, 0, 3).to_bits());
/// ```
#[must_use]
pub fn variate(seed: u64, sample: u32, cell: u32) -> f64 {
    let u = uniform(&mut stream(seed, sample, cell));
    // ln(1 - u) via ln_1p for accuracy at small u.
    -(-u).ln_1p()
}

/// A stress profile: the drive applied to every cell (uniform in M2) as a
/// function of time and, for state-dependent stresses, of the defect set
/// ([`Stress::drive_at`]). The stress modes of design note section 6,
/// constant voltage, voltage ramp and constant current, are in
/// [`crate::stress`]; [`ConstantStress`] is the minimal one.
pub trait Stress: Send + Sync {
    /// The drive at time `t` (s) with `defects` defective cells. A stress
    /// that is not state-dependent ignores `defects`. A state-dependent stress
    /// may need the cells, not a bare count, and may refuse (panic on) a
    /// positive `defects`; call [`Stress::drive_at`] for it.
    ///
    /// Whether [`Drive::current_density`] is set should not change with `t`
    /// or `defects`. The integrator reads it once, from `drive_at(0.0, &[])`, to
    /// decide whether a sample reports `Q_BD`. A drive that leaves it unset at
    /// a later time contributes `J = 0` to `Q_BD` there; one that sets it only
    /// after `t = 0` gives no `Q_BD`. Neither panics.
    fn drive(&self, t: f64, defects: u32) -> Drive;

    /// The left limit of the drive at `t` (s), `lim_{s→t⁻} drive(s)`, with
    /// `defects` defective cells. [`Stress::drive`] is right-continuous at a
    /// breakpoint: `drive(b)` is the value after a jump at `b`. A segment
    /// that ends in a jump reaches its end value only in the limit `b⁻`, so
    /// the separable path checks validity at `drive_before(b)` as well as
    /// `drive(b)` (#141). A stress whose drive can jump at a breakpoint
    /// while it varies across the segment before it overrides this to return
    /// that segment's end value. Default: `self.drive(t, defects)`, exact
    /// for a stress that is continuous or constant between breakpoints
    /// (the start value of a constant segment is already checked).
    ///
    /// Away from the breakpoints the drive is continuous, so an override
    /// should return `drive(t, defects)` there.
    fn drive_before(&self, t: f64, defects: u32) -> Drive {
        self.drive(t, defects)
    }

    /// The drive at time `t` (s) with the defective cells `defects` (M1
    /// cell indices, in the order they became defects). The next-reaction
    /// path calls this (through [`Stress::try_drive_at`]) rather than
    /// [`Stress::drive`], so a stress that needs the defect *set*, not only
    /// its size, can read it. Default: `self.drive(t, defects.len())`, so a
    /// stress that does not override it behaves exactly as before.
    ///
    /// # Panics
    ///
    /// The default panics if `defects.len()` exceeds `u32::MAX`, which no
    /// lattice reaches.
    fn drive_at(&self, t: f64, defects: &[u32]) -> Drive {
        self.drive(
            t,
            u32::try_from(defects.len()).expect("defect count fits u32"),
        )
    }

    /// The fallible form of [`Stress::drive_at`], for a state-dependent
    /// stress whose drive may not exist for some defect set (constant
    /// current with no operating point, [`crate::stress::ConstantCurrent`]).
    /// Default: `Ok(self.drive_at(t, defects))`.
    ///
    /// # Errors
    ///
    /// [`StressFailure`] when the stress cannot be applied to this defect
    /// set. The integrator then stops the sample at this point:
    /// [`SampleResult::t_bd`] is `None` and [`SampleResult::stress_failure`]
    /// records the failure.
    fn try_drive_at(&self, t: f64, defects: &[u32]) -> Result<Drive, StressFailure> {
        Ok(self.drive_at(t, defects))
    }

    /// True if [`Stress::drive`] (or [`Stress::drive_at`]) reads `defects`.
    /// Such a stress always runs on the next-reaction path.
    fn is_state_dependent(&self) -> bool {
        false
    }

    /// True if the drive is constant in `t` between consecutive
    /// [`Stress::breakpoints`]. Required by the next-reaction path.
    fn is_piecewise_constant(&self) -> bool;

    /// Times (s), strictly increasing and positive, at which the drive may
    /// jump or change direction. Between breakpoints every drive entry must
    /// be monotone in `t`, so that checking validity at the segment ends
    /// covers the segment. Default: none.
    fn breakpoints(&self) -> &[f64] {
        &[]
    }

    /// The time (s) at which the stress stops. A sample that has not broken
    /// down by then is reported as not broken down. Default: never.
    fn end_time(&self) -> f64 {
        f64::INFINITY
    }
}

/// A drive held constant for all time.
///
/// ```
/// use frenkel::integrator::{ConstantStress, Stress};
/// use frenkel::kinetics::Drive;
///
/// let s = ConstantStress(Drive::new(300.0).with_field(1.0e9));
/// assert_eq!(s.drive(5.0, 3).field, Some(1.0e9));
/// assert!(s.is_piecewise_constant());
/// ```
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ConstantStress(pub Drive);

impl Stress for ConstantStress {
    fn drive(&self, _t: f64, _defects: u32) -> Drive {
        self.0
    }

    fn is_piecewise_constant(&self) -> bool {
        true
    }
}

/// Why a state-dependent stress could not supply a drive
/// ([`Stress::try_drive_at`]). A sample that meets one stops there and
/// reports it in [`SampleResult::stress_failure`]; it is never a panic and
/// never a clamped drive.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum StressFailure {
    /// The stress has no operating point with this many defects (constant
    /// current: the target current is not reached within the voltage bound,
    /// or the solve ends on a jump of the stack current). Any refusal of the
    /// stack is mapped to this variant, whichever `StackError` it was.
    NoOperatingPoint {
        /// Defective cells when the failure occurred.
        defects: u32,
    },
}

impl fmt::Display for StressFailure {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NoOperatingPoint { defects } => {
                write!(
                    f,
                    "the stress has no operating point with {defects} defects"
                )
            }
        }
    }
}

impl std::error::Error for StressFailure {}

/// A closed-form `Γ(t) = ∫₀ᵗ g` for the separable path.
pub type Cumulative<'a> = &'a (dyn Fn(f64) -> f64 + Sync);

/// Which integration path a [`Problem`] runs.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Path {
    /// Exact time change with one `Γ⁻¹` solve per sample.
    TimeChange,
    /// Next-reaction loop with rate updates at each drive change.
    NextReaction,
}

/// Why a [`Problem`] or a [`run`] was refused.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum IntegratorError {
    /// The stress's drive lacks an entry the law reads
    /// ([`crate::kinetics::DriveKind::check`], run once up front).
    MissingDrive(MissingDrive),
    /// The next-reaction path needs a piecewise-constant drive, and the
    /// stress is not.
    NotPiecewiseConstant,
    /// The sample indices `first .. first + count` go past `u32::MAX`.
    TooManySamples {
        /// First sample index.
        first: u32,
        /// Number of samples asked for.
        count: u64,
    },
}

impl fmt::Display for IntegratorError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::MissingDrive(m) => write!(f, "{m}"),
            Self::NotPiecewiseConstant => f.write_str(
                "the next-reaction path needs a stress that is constant between breakpoints",
            ),
            Self::TooManySamples { first, count } => write!(
                f,
                "{count} samples from index {first} go past the last sample index {}",
                u32::MAX
            ),
        }
    }
}

impl std::error::Error for IntegratorError {}

impl From<MissingDrive> for IntegratorError {
    fn from(m: MissingDrive) -> Self {
        Self::MissingDrive(m)
    }
}

/// A law under a stress on a lattice: everything a sample needs except the
/// seed and sample index.
#[derive(Clone, Copy)]
pub struct Problem<'a> {
    lattice: Lattice,
    rule: NeighbourRule,
    law: &'a dyn GenerationRate,
    stress: &'a dyn Stress,
    cumulative: Option<Cumulative<'a>>,
    path: Path,
}

impl fmt::Debug for Problem<'_> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("Problem")
            .field("lattice", &self.lattice)
            .field("rule", &self.rule)
            .field("law", &self.law.name())
            .field("closed_form_cumulative", &self.cumulative.is_some())
            .field("path", &self.path)
            .finish()
    }
}

impl<'a> Problem<'a> {
    /// Sets up `law` under `stress` on `lattice` with neighbour rule `rule`,
    /// and picks the [`Path`]: [`Path::TimeChange`] for a separable law under
    /// a stress that is not state-dependent, [`Path::NextReaction`]
    /// otherwise.
    ///
    /// # Errors
    ///
    /// [`IntegratorError::MissingDrive`] if the drive at `t = 0` lacks an
    /// entry the law reads (checked once, here);
    /// [`IntegratorError::NotPiecewiseConstant`] if the next-reaction path
    /// is needed and the stress is not piecewise constant.
    pub fn new(
        lattice: Lattice,
        rule: NeighbourRule,
        law: &'a dyn GenerationRate,
        stress: &'a dyn Stress,
    ) -> Result<Self, IntegratorError> {
        law.drive_kind().check(&stress.drive_at(0.0, &[]))?;
        let path = if law.is_separable() && !stress.is_state_dependent() {
            Path::TimeChange
        } else {
            Path::NextReaction
        };
        if path == Path::NextReaction && !stress.is_piecewise_constant() {
            return Err(IntegratorError::NotPiecewiseConstant);
        }
        Ok(Self {
            lattice,
            rule,
            law,
            stress,
            cumulative: None,
            path,
        })
    }

    /// Uses the closed form `gamma(t) = ∫₀ᵗ rate(drive(t')) dt'` instead of
    /// quadrature on the [`Path::TimeChange`] path. `gamma` must be
    /// non-decreasing with `gamma(0) = 0`. Ignored on the next-reaction path.
    #[must_use]
    pub fn with_cumulative(mut self, gamma: Cumulative<'a>) -> Self {
        self.cumulative = Some(gamma);
        self
    }

    /// The path [`run`] takes.
    #[must_use]
    pub const fn path(&self) -> Path {
        self.path
    }

    /// The lattice.
    #[must_use]
    pub const fn lattice(&self) -> &Lattice {
        &self.lattice
    }
}

/// One defect event of a sample.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Event {
    /// Time (s) at which the cell became a defect.
    pub time: f64,
    /// The cell.
    pub cell: u32,
}

/// The outcome of one Monte Carlo sample.
#[derive(Debug, Clone, PartialEq)]
pub struct SampleResult {
    /// The sample index.
    pub sample: u32,
    /// Time to breakdown (s), or `None` if the sample did not break down
    /// before [`Stress::end_time`] or the rate stayed zero.
    pub t_bd: Option<f64>,
    /// Charge to breakdown `∫₀^{t_BD} J dt` (C/m²), or `None` without
    /// breakdown or when the stress sets no current density.
    pub q_bd: Option<f64>,
    /// Defective cells at breakdown (`k`), or at the end of the stress.
    pub defects: u32,
    /// The cell whose defect caused breakdown.
    pub last_defect: Option<u32>,
    /// Every quantity found outside the law's [`Validity`] in this sample
    /// (the first violation of each quantity, in the order found).
    pub out_of_range: Vec<OutOfRange>,
    /// False when the law's `lambda_ref` is `assumed` (or absent), so the
    /// absolute times and charges are uncalibrated and only ratios between
    /// conditions are meaningful (design note section 3; M6 calibrates).
    pub time_calibrated: bool,
    /// Set when the stress could not supply a drive
    /// ([`Stress::try_drive_at`]); the sample stopped there, with
    /// [`SampleResult::t_bd`] `None` and [`SampleResult::defects`] the
    /// defects present at that point. `None` otherwise.
    pub stress_failure: Option<StressFailure>,
}

/// Collects out-of-range reports, one per quantity.
struct Report {
    validity: Validity,
    found: Vec<OutOfRange>,
}

impl Report {
    fn new(validity: Validity, lattice: &Lattice) -> Self {
        let found = validity
            .check_thickness(lattice.thickness().value())
            .into_iter()
            .collect();
        Self { validity, found }
    }

    /// Runs [`Validity::check`], which allocates. Called once per drive
    /// change (see the module documentation).
    fn check(&mut self, drive: &Drive) {
        for o in self.validity.check(drive) {
            if !self.found.iter().any(|f| f.quantity == o.quantity) {
                self.found.push(o);
            }
        }
    }
}

/// The segments `[a, b]` of `[0, t]` cut at the stress breakpoints.
fn segments(breakpoints: &[f64], t: f64) -> impl Iterator<Item = (f64, f64)> + '_ {
    let inner = breakpoints
        .iter()
        .copied()
        .filter(move |&b| b > 0.0 && b < t);
    std::iter::once(0.0)
        .chain(inner.clone())
        .zip(inner.chain(std::iter::once(t)))
}

/// Composite fixed-order Gauss–Legendre integral of `f` over `[0, t]`,
/// summed in a fixed order.
fn integrate<F: FnMut(f64) -> f64>(
    gl: &GaussLegendre,
    breakpoints: &[f64],
    t: f64,
    mut f: F,
) -> f64 {
    if t <= 0.0 {
        return 0.0;
    }
    let mut sum = 0.0;
    for (a, b) in segments(breakpoints, t) {
        #[allow(clippy::cast_precision_loss)]
        let width = (b - a) / QUADRATURE_PANELS as f64;
        for p in 0..QUADRATURE_PANELS {
            #[allow(clippy::cast_precision_loss)]
            let lo = a + width * p as f64;
            let hi = if p + 1 == QUADRATURE_PANELS {
                b
            } else {
                lo + width
            };
            sum += gl.integrate(&mut f, lo, hi);
        }
    }
    sum
}

fn time_calibrated(law: &dyn GenerationRate) -> bool {
    law.parameters()
        .iter()
        .find(|p| p.name == "lambda_ref")
        .is_some_and(|p| !p.parameter.is_assumed())
}

/// The variates of every cell, sorted by `(E, cell)`.
fn sorted_variates<V: Fn(u32) -> f64>(cells: u32, variates: V) -> Vec<(f64, u32)> {
    let mut order: Vec<(f64, u32)> = (0..cells).map(|c| (variates(c), c)).collect();
    order.sort_unstable_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
    order
}

/// Solves `Γ(t) = e` for `t` on `[0, end]`; `None` if `Γ(end) < e` or `Γ`
/// never reaches `e`.
fn invert<G: Fn(f64) -> f64>(gamma: G, g0: f64, e: f64, end: f64) -> Option<f64> {
    if e <= 0.0 {
        return Some(0.0);
    }
    // Γ may overflow far past the root; clamp so the bracket stays finite.
    let f = |t: f64| {
        let v = gamma(t);
        assert!(!v.is_nan(), "cumulative rate is NaN at t = {t}");
        v.min(f64::MAX) - e
    };
    if end.is_finite() && f(end) < 0.0 {
        return None;
    }
    let mut h = if g0 > 0.0 && (e / g0).is_finite() {
        e / g0
    } else {
        1.0
    };
    if end.is_finite() {
        h = h.min(end);
    }
    let (lo, hi) = if f(h) >= 0.0 {
        let mut hi = h;
        let mut lo = 0.5 * h;
        let mut steps = 0;
        while lo > 0.0 && f(lo) >= 0.0 && steps < MAX_BRACKET_STEPS {
            hi = lo;
            lo *= 0.5;
            steps += 1;
        }
        (lo, hi)
    } else {
        let mut lo = h;
        let mut hi = 2.0 * h;
        let mut steps = 0;
        loop {
            if end.is_finite() && hi >= end {
                hi = end;
                break;
            }
            if !hi.is_finite() || steps >= MAX_BRACKET_STEPS {
                return None;
            }
            if f(hi) >= 0.0 {
                break;
            }
            lo = hi;
            hi *= 2.0;
            steps += 1;
        }
        (lo, hi)
    };
    let tol = (hi * TIME_REL_TOL).max(f64::MIN_POSITIVE);
    Some(bisect(f, lo, hi, tol, MAX_BISECTIONS).expect("Γ is continuous and bracketed"))
}

/// The integration of one sample with the variates supplied by `variates`
/// (the seam the tie-break test uses). Records the events if `events` is
/// `Some`.
fn integrate_sample<V: Fn(u32) -> f64>(
    problem: &Problem<'_>,
    gl: &GaussLegendre,
    sample: u32,
    variates: V,
    mut events: Option<&mut Vec<Event>>,
) -> SampleResult {
    let Problem {
        lattice,
        rule,
        law,
        stress,
        cumulative,
        path,
    } = *problem;
    let order = sorted_variates(lattice.cell_count(), variates);
    let mut report = Report::new(law.validity(), &lattice);
    let mut detector = Detector::new(lattice, rule);
    let breakpoints = stress.breakpoints();
    let end = stress.end_time();
    let has_current = stress.drive_at(0.0, &[]).current_density.is_some();

    let mut result = SampleResult {
        sample,
        t_bd: None,
        q_bd: None,
        defects: 0,
        last_defect: None,
        out_of_range: Vec::new(),
        time_calibrated: time_calibrated(law),
        stress_failure: None,
    };

    match path {
        Path::TimeChange => {
            let g = |t: f64| law.rate(&stress.drive(t, 0));
            let gamma = |t: f64| match cumulative {
                Some(c) => c(t),
                None => integrate(gl, breakpoints, t, g),
            };
            // Drive at t = 0: one validity check.
            report.check(&stress.drive(0.0, 0));
            let mut k = None;
            for (i, &(_, cell)) in order.iter().enumerate() {
                if detector.add(cell) {
                    k = Some(i);
                    break;
                }
            }
            let k = k.expect("a fully defective lattice is broken down");
            let e_k = order[k].0;
            let t_bd = invert(gamma, g(0.0), e_k, end);
            // Defects that occur by the time the sample stops.
            let stop = t_bd.unwrap_or(end);
            let defects = match t_bd {
                Some(_) => k + 1,
                None if stop.is_finite() => {
                    let gamma_end = gamma(stop);
                    order.partition_point(|&(e, _)| e <= gamma_end).min(k)
                }
                None => 0,
            };
            result.defects = u32::try_from(defects).expect("defect count fits u32");
            // Validity at each breakpoint passed, at both limits, and at
            // the stop time. The left limit is the end of the segment that
            // finishes at `b` (#141); it is checked only when it differs
            // from `drive(b)`, so a stress without jumps calls
            // `Validity::check` exactly as often as before.
            let mut check_both = |t: f64| {
                let right = stress.drive(t, 0);
                let left = stress.drive_before(t, 0);
                if left != right {
                    report.check(&left);
                }
                report.check(&right);
            };
            for &b in breakpoints.iter().filter(|&&b| b > 0.0 && b < stop) {
                check_both(b);
            }
            if stop.is_finite() {
                check_both(stop);
            }
            if let Some(ev) = events.as_deref_mut() {
                for &(e, cell) in &order[..defects] {
                    let time = if e == e_k {
                        t_bd.expect("recorded events precede breakdown")
                    } else {
                        invert(gamma, g(0.0), e, end).expect("an earlier event precedes stop")
                    };
                    ev.push(Event { time, cell });
                }
            }
            if let Some(t) = t_bd {
                result.t_bd = Some(t);
                result.last_defect = Some(order[k].1);
                if has_current {
                    // J unset at a later time counts as zero, as on the
                    // next-reaction path ([`Stress::drive`]).
                    result.q_bd = Some(integrate(gl, breakpoints, t, |s| {
                        stress.drive(s, 0).current_density.unwrap_or(0.0)
                    }));
                }
            }
        }
        Path::NextReaction => {
            let mut t = 0.0_f64;
            let mut h = 0.0_f64; // consumed hazard, shared by every vacant cell
            let mut q = 0.0_f64;
            let mut n = 0_u32;
            // The defect cells in event order, the defect set that
            // [`Stress::drive_at`] reads. Event order is the `(E_i, i)`
            // order, so it does not depend on the thread count.
            let state_dependent = stress.is_state_dependent();
            let mut cells: Vec<u32> = Vec::new();
            let mut next_bp = breakpoints.iter().copied().filter(|&b| b > 0.0).peekable();
            let mut drive = match stress.try_drive_at(t, &cells) {
                Ok(d) => d,
                Err(f) => {
                    result.stress_failure = Some(f);
                    result.out_of_range = report.found;
                    return result;
                }
            };
            // Drive change: one validity check and one rate evaluation.
            report.check(&drive);
            let mut r = law.rate(&drive);
            let mut j = drive.current_density.unwrap_or(0.0);
            'events: for &(e, cell) in &order {
                // Advance H to E_i, crossing breakpoints as needed.
                loop {
                    let barrier = next_bp.peek().copied().unwrap_or(f64::INFINITY).min(end);
                    let need = (e - h).max(0.0);
                    if r > 0.0 {
                        let dt = need / r;
                        if t + dt <= barrier {
                            t += dt;
                            q += j * dt;
                            h = e;
                            break;
                        }
                    } else if need == 0.0 {
                        break;
                    }
                    if barrier >= end {
                        // The stress stops (or the rate is zero forever)
                        // before this event.
                        if barrier.is_finite() {
                            match stress.try_drive_at(barrier, &cells) {
                                Ok(d) => report.check(&d),
                                Err(f) => result.stress_failure = Some(f),
                            }
                        }
                        break 'events;
                    }
                    h += r * (barrier - t);
                    q += j * (barrier - t);
                    t = barrier;
                    next_bp.next();
                    let d = match stress.try_drive_at(t, &cells) {
                        Ok(d) => d,
                        Err(f) => {
                            result.stress_failure = Some(f);
                            break 'events;
                        }
                    };
                    if d != drive {
                        drive = d;
                        report.check(&drive);
                        r = law.rate(&drive);
                        j = drive.current_density.unwrap_or(0.0);
                    }
                }
                n += 1;
                cells.push(cell);
                if let Some(ev) = events.as_deref_mut() {
                    ev.push(Event { time: t, cell });
                }
                if detector.add(cell) {
                    result.t_bd = Some(t);
                    result.last_defect = Some(cell);
                    if has_current {
                        result.q_bd = Some(q);
                    }
                    break;
                }
                if state_dependent {
                    let d = match stress.try_drive_at(t, &cells) {
                        Ok(d) => d,
                        Err(f) => {
                            // No drive for this defect set: the sample stops
                            // here, not broken down.
                            result.stress_failure = Some(f);
                            break;
                        }
                    };
                    if d != drive {
                        // Gibson–Bruck rescaling of every vacant cell, done
                        // lazily: the unconsumed hazard E_i - H is kept and
                        // only the common rate changes.
                        drive = d;
                        report.check(&drive);
                        r = law.rate(&drive);
                        j = drive.current_density.unwrap_or(0.0);
                    }
                }
            }
            result.defects = n;
        }
    }
    result.out_of_range = report.found;
    result
}

fn gauss_legendre() -> GaussLegendre {
    GaussLegendre::new(QUADRATURE_ORDER).expect("fixed order is valid")
}

/// Runs sample `sample` of the run `seed`.
#[must_use]
pub fn run_sample(problem: &Problem<'_>, seed: u64, sample: u32) -> SampleResult {
    integrate_sample(
        problem,
        &gauss_legendre(),
        sample,
        |c| variate(seed, sample, c),
        None,
    )
}

/// Runs sample `sample` of the run `seed` and also returns its defect
/// events in order, up to and including the one that broke down.
#[must_use]
pub fn run_sample_with_events(
    problem: &Problem<'_>,
    seed: u64,
    sample: u32,
) -> (SampleResult, Vec<Event>) {
    let mut events = Vec::new();
    let r = integrate_sample(
        problem,
        &gauss_legendre(),
        sample,
        |c| variate(seed, sample, c),
        Some(&mut events),
    );
    (r, events)
}

/// Runs samples `first .. first + count` in parallel on the current rayon
/// pool and returns their results in sample order. Bit-identical on any
/// thread count.
///
/// # Errors
///
/// [`IntegratorError::TooManySamples`] if a sample index would exceed
/// `u32::MAX`.
pub fn run(
    problem: &Problem<'_>,
    seed: u64,
    first: u32,
    count: u64,
) -> Result<Vec<SampleResult>, IntegratorError> {
    if count == 0 {
        return Ok(Vec::new());
    }
    let last = u64::from(first) + (count - 1);
    let last = u32::try_from(last).map_err(|_| IntegratorError::TooManySamples { first, count })?;
    let gl = gauss_legendre();
    Ok((first..=last)
        .into_par_iter()
        .map(|s| integrate_sample(problem, &gl, s, |c| variate(seed, s, c), None))
        .collect())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::kinetics::{Bounds, DriveKind, NamedParameter, Quantity};
    use crate::parameter::{Parameter, Source};

    fn reported_quantities(result: &SampleResult) -> Vec<Quantity> {
        result.out_of_range.iter().map(|o| o.quantity).collect()
    }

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

    /// rate = λ, read from the field (separable or not, as flagged).
    struct Flat {
        lambda: f64,
        separable: bool,
        params: [NamedParameter; 1],
    }

    impl Flat {
        fn new(lambda: f64, separable: bool) -> Self {
            Self {
                lambda,
                separable,
                params: [NamedParameter {
                    name: "lambda_ref",
                    parameter: Parameter::new(lambda, "1/s", Source::Assumed, None),
                }],
            }
        }
    }

    impl GenerationRate for Flat {
        fn name(&self) -> &'static str {
            "flat"
        }
        fn drive_kind(&self) -> DriveKind {
            DriveKind::Field
        }
        fn rate(&self, drive: &Drive) -> f64 {
            self.lambda * drive.field.expect("checked") / 1.0e9
        }
        fn is_separable(&self) -> bool {
            self.separable
        }
        fn parameters(&self) -> &[NamedParameter] {
            &self.params
        }
        fn validity(&self) -> Validity {
            Validity {
                field: Bounds::new(None, Some(1.5e9)),
                ..Validity::UNBOUNDED
            }
        }
    }

    fn stress() -> ConstantStress {
        ConstantStress(
            Drive::new(300.0)
                .with_field(1.0e9)
                .with_current_density(2.0),
        )
    }

    #[test]
    fn variates_are_finite_and_keyed() {
        for c in 0..1000 {
            let e = variate(3, 4, c);
            assert!(e.is_finite() && (0.0..36.8).contains(&e));
        }
        assert_ne!(variate(3, 4, 5).to_bits(), variate(3, 5, 4).to_bits());
    }

    #[test]
    fn ties_break_by_cell_index_on_both_paths() {
        let l = lattice(3, 2);
        let gl = gauss_legendre();
        for separable in [true, false] {
            let law = Flat::new(2.0, separable);
            let s = stress();
            let p = Problem::new(l, NeighbourRule::Face, &law, &s).unwrap();
            let mut ev = Vec::new();
            let r = integrate_sample(&p, &gl, 0, |_| 0.5, Some(&mut ev));
            let cells: Vec<u32> = ev.iter().map(|e| e.cell).collect();
            // Cells 0..9 in index order: layer 0 is cells 0..9, so cell 9
            // (layer 1, x = 0, y = 0) completes the first column.
            assert_eq!(cells, (0..10).collect::<Vec<_>>());
            assert_eq!(r.last_defect, Some(9));
            let t = r.t_bd.unwrap();
            assert!((t - 0.25).abs() < 1e-12, "{t}");
        }
    }

    #[test]
    fn zero_rate_reports_no_breakdown() {
        let l = lattice(2, 2);
        let s = ConstantStress(Drive::new(300.0).with_field(0.0));
        for separable in [true, false] {
            let law = Flat::new(1.0, separable);
            let p = Problem::new(l, NeighbourRule::Face, &law, &s).unwrap();
            let r = run_sample(&p, 1, 0);
            assert_eq!(r.t_bd, None);
            assert_eq!(r.q_bd, None);
            assert_eq!(r.defects, 0);
        }
    }

    #[test]
    fn end_time_censors() {
        struct Short(ConstantStress);
        impl Stress for Short {
            fn drive(&self, t: f64, n: u32) -> Drive {
                self.0.drive(t, n)
            }
            fn is_piecewise_constant(&self) -> bool {
                true
            }
            fn end_time(&self) -> f64 {
                1.0e-6
            }
        }
        let l = lattice(4, 4);
        let s = Short(stress());
        for separable in [true, false] {
            let law = Flat::new(1.0, separable);
            let p = Problem::new(l, NeighbourRule::Face, &law, &s).unwrap();
            let r = run_sample(&p, 2, 0);
            assert_eq!(r.t_bd, None);
            assert!(r.defects < 4);
        }
    }

    #[test]
    fn out_of_range_drive_is_reported() {
        let l = lattice(2, 2);
        let s = ConstantStress(Drive::new(300.0).with_field(2.0e9));
        for separable in [true, false] {
            let law = Flat::new(1.0, separable);
            let p = Problem::new(l, NeighbourRule::Face, &law, &s).unwrap();
            let r = run_sample(&p, 0, 0);
            assert!(r.t_bd.is_some());
            assert_eq!(reported_quantities(&r), [Quantity::Field]);
            assert!(!r.time_calibrated);
        }
        let s = stress();
        let law = Flat::new(1.0, true);
        let p = Problem::new(l, NeighbourRule::Face, &law, &s).unwrap();
        assert!(run_sample(&p, 0, 0).out_of_range.is_empty());
    }

    #[test]
    fn problem_checks_drive_and_path() {
        let l = lattice(2, 2);
        let law = Flat::new(1.0, true);
        let empty = ConstantStress(Drive::new(300.0));
        assert!(matches!(
            Problem::new(l, NeighbourRule::Face, &law, &empty),
            Err(IntegratorError::MissingDrive(_))
        ));
        struct Ramp;
        impl Stress for Ramp {
            fn drive(&self, t: f64, _: u32) -> Drive {
                Drive::new(300.0).with_field(1.0e9 * t)
            }
            fn is_piecewise_constant(&self) -> bool {
                false
            }
        }
        let p = Problem::new(l, NeighbourRule::Face, &law, &Ramp).unwrap();
        assert_eq!(p.path(), Path::TimeChange);
        let nonsep = Flat::new(1.0, false);
        assert_eq!(
            Problem::new(l, NeighbourRule::Face, &nonsep, &Ramp).unwrap_err(),
            IntegratorError::NotPiecewiseConstant
        );
        let s = stress();
        assert_eq!(
            Problem::new(l, NeighbourRule::Face, &nonsep, &s)
                .unwrap()
                .path(),
            Path::NextReaction
        );
    }

    #[test]
    fn breakpoints_switch_the_rate() {
        // Field 1e9 until t = 0.1, then 2e9 (out of range): rate 1 then 2.
        struct Step;
        impl Stress for Step {
            fn drive(&self, t: f64, _: u32) -> Drive {
                let f = if t < 0.1 { 1.0e9 } else { 2.0e9 };
                Drive::new(300.0).with_field(f).with_current_density(1.0)
            }
            fn is_piecewise_constant(&self) -> bool {
                true
            }
            fn breakpoints(&self) -> &[f64] {
                &[0.1]
            }
        }
        let l = lattice(1, 1);
        let gl = gauss_legendre();
        for separable in [true, false] {
            let law = Flat::new(1.0, separable);
            let p = Problem::new(l, NeighbourRule::Face, &law, &Step).unwrap();
            // E = 0.3: H(0.1) = 0.1, then 0.2 more at rate 2 -> t = 0.2.
            let r = integrate_sample(&p, &gl, 0, |_| 0.3, None);
            let t = r.t_bd.unwrap();
            assert!((t - 0.2).abs() < 1e-12, "separable {separable}: {t}");
            assert!((r.q_bd.unwrap() - 0.2).abs() < 1e-12);
            assert_eq!(reported_quantities(&r), [Quantity::Field]);
            // E = 0.05: before the breakpoint, nothing out of range.
            let r = integrate_sample(&p, &gl, 0, |_| 0.05, None);
            assert!((r.t_bd.unwrap() - 0.05).abs() < 1e-12);
            assert!(r.out_of_range.is_empty());
        }
    }

    #[test]
    fn current_density_that_comes_or_goes_after_t0_does_not_panic() {
        // Field 1e9 throughout; J set only on one side of t = 0.1.
        struct Switch {
            j_first: bool,
        }
        impl Stress for Switch {
            fn drive(&self, t: f64, _: u32) -> Drive {
                let d = Drive::new(300.0).with_field(1.0e9);
                if (t < 0.1) == self.j_first {
                    d.with_current_density(2.0)
                } else {
                    d
                }
            }
            fn is_piecewise_constant(&self) -> bool {
                true
            }
            fn breakpoints(&self) -> &[f64] {
                &[0.1]
            }
        }
        let l = lattice(1, 1);
        let gl = gauss_legendre();
        for separable in [true, false] {
            let law = Flat::new(1.0, separable);
            // J only before 0.1: Q_BD = 2 * 0.1, the unset part counts as 0.
            let s = Switch { j_first: true };
            let p = Problem::new(l, NeighbourRule::Face, &law, &s).unwrap();
            let r = integrate_sample(&p, &gl, 0, |_| 0.3, None);
            assert!((r.t_bd.unwrap() - 0.3).abs() < 1e-12);
            let q = r.q_bd.unwrap();
            assert!((q - 0.2).abs() < 1e-12, "separable {separable}: {q}");
            // J only after 0.1: unset at t = 0, so no Q_BD is reported.
            let s = Switch { j_first: false };
            let p = Problem::new(l, NeighbourRule::Face, &law, &s).unwrap();
            let r = integrate_sample(&p, &gl, 0, |_| 0.3, None);
            assert!((r.t_bd.unwrap() - 0.3).abs() < 1e-12);
            assert_eq!(r.q_bd, None);
        }
    }

    #[test]
    fn default_drive_at_reads_the_count() {
        struct Count;
        impl Stress for Count {
            fn drive(&self, _t: f64, n: u32) -> Drive {
                Drive::new(300.0).with_field(f64::from(n))
            }
            fn is_piecewise_constant(&self) -> bool {
                true
            }
        }
        assert_eq!(Count.drive_at(1.0, &[4, 9, 2]), Count.drive(1.0, 3));
        assert_eq!(Count.try_drive_at(1.0, &[]), Ok(Count.drive(1.0, 0)));
        // The left limit defaults to the drive itself.
        for t in [0.0, 1.0, 2.5] {
            assert_eq!(Count.drive_before(t, 3), Count.drive(t, 3));
        }
    }

    #[test]
    fn left_limit_peak_at_a_breakpoint_is_reported() {
        // Field 1e9 + 1e10 t on [0, 0.1), rising to 2e9 (out of range) as
        // t -> 0.1⁻, then 1e9 (in range) from 0.1 on (#141).
        struct Sawtooth {
            left_limit: bool,
        }
        impl Stress for Sawtooth {
            fn drive(&self, t: f64, _: u32) -> Drive {
                let f = if t < 0.1 { 1.0e9 + 1.0e10 * t } else { 1.0e9 };
                Drive::new(300.0).with_field(f)
            }
            fn drive_before(&self, t: f64, n: u32) -> Drive {
                if self.left_limit && t == 0.1 {
                    Drive::new(300.0).with_field(2.0e9)
                } else {
                    self.drive(t, n)
                }
            }
            fn is_piecewise_constant(&self) -> bool {
                false
            }
            fn breakpoints(&self) -> &[f64] {
                &[0.1]
            }
        }
        let l = lattice(1, 1);
        let gl = gauss_legendre();
        let law = Flat::new(1.0, true);
        let with = Sawtooth { left_limit: true };
        let p = Problem::new(l, NeighbourRule::Face, &law, &with).unwrap();
        // E = 0.3: Γ(0.1) = 0.15, then rate 1 -> t_BD = 0.25, past the jump.
        let r = integrate_sample(&p, &gl, 0, |_| 0.3, None);
        assert!((r.t_bd.unwrap() - 0.25).abs() < 1e-12);
        assert_eq!(reported_quantities(&r), [Quantity::Field]);
        assert_eq!(r.out_of_range[0].value, 2.0e9);
        // E = 0.05: breakdown before the breakpoint, peak never reached.
        let r = integrate_sample(&p, &gl, 0, |_| 0.05, None);
        assert!(r.t_bd.unwrap() < 0.1);
        assert!(r.out_of_range.is_empty());
        // The default (right limit only) misses it, which is why a stress
        // with such a jump overrides `drive_before`.
        let without = Sawtooth { left_limit: false };
        let p = Problem::new(l, NeighbourRule::Face, &law, &without).unwrap();
        let r = integrate_sample(&p, &gl, 0, |_| 0.3, None);
        assert!(r.out_of_range.is_empty());
    }

    #[test]
    fn stress_failure_stops_the_sample() {
        // Rate 1 per cell; the stress has no drive once two cells are
        // defects. A 2 x 2 x 2 lattice needs at least 2 defects to break
        // down along a column, so with cells 0 and 1 first (distinct columns)
        // the sample stops at the second event.
        struct Fails;
        impl Stress for Fails {
            fn drive(&self, _t: f64, _n: u32) -> Drive {
                Drive::new(300.0)
                    .with_field(1.0e9)
                    .with_current_density(1.0)
            }
            fn try_drive_at(&self, t: f64, cells: &[u32]) -> Result<Drive, StressFailure> {
                if cells.len() >= 2 {
                    Err(StressFailure::NoOperatingPoint {
                        defects: u32::try_from(cells.len()).unwrap(),
                    })
                } else {
                    Ok(self.drive_at(t, cells))
                }
            }
            fn is_state_dependent(&self) -> bool {
                true
            }
            fn is_piecewise_constant(&self) -> bool {
                true
            }
        }
        let l = lattice(2, 2);
        let law = Flat::new(1.0, true);
        let p = Problem::new(l, NeighbourRule::Face, &law, &Fails).unwrap();
        assert_eq!(p.path(), Path::NextReaction);
        let gl = gauss_legendre();
        let mut ev = Vec::new();
        let r = integrate_sample(&p, &gl, 0, |c| 0.1 * f64::from(c + 1), Some(&mut ev));
        assert_eq!(r.t_bd, None);
        assert_eq!(r.q_bd, None);
        assert_eq!(r.last_defect, None);
        assert_eq!(r.defects, 2);
        assert_eq!(
            r.stress_failure,
            Some(StressFailure::NoOperatingPoint { defects: 2 })
        );
        assert_eq!(ev.iter().map(|e| e.cell).collect::<Vec<_>>(), [0, 1]);
        assert!(r.stress_failure.unwrap().to_string().contains("2 defects"));
        // The default path never fails.
        let s = stress();
        let p = Problem::new(l, NeighbourRule::Face, &law, &s).unwrap();
        assert_eq!(run_sample(&p, 0, 0).stress_failure, None);
    }

    #[test]
    fn sample_count_limit() {
        let l = lattice(2, 2);
        let law = Flat::new(1.0, true);
        let s = stress();
        let p = Problem::new(l, NeighbourRule::Face, &law, &s).unwrap();
        assert!(matches!(
            run(&p, 0, u32::MAX, 2),
            Err(IntegratorError::TooManySamples { .. })
        ));
        assert_eq!(run(&p, 0, u32::MAX, 1).unwrap().len(), 1);
        assert!(run(&p, 0, 0, 0).unwrap().is_empty());
    }
}
