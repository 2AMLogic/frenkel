//! Compliance: the stop criterion of spot growth and the final spot
//! resistance, on top of M4's circuit (milestone M5).
//!
//! Implements section 4 ("Compliance") of `docs/design/m5-thermal.md`, scoped
//! by decision #41 (the note's ownership paragraphs): the circuit that turns
//! an applied voltage or current, `R_s`, `G_P` and the spot conductance into
//! a spot current and voltage is **M4's**, [`crate::conduction::stack`]. This
//! module builds no divider and no clamp solve. It adds three things:
//!
//! - [`StackCircuit`]: the adapter from [`StackIv::solve`] to the
//!   [`CircuitState`] closure that [`crate::growth::GrowthLaw::simulate`]
//!   takes.
//! - [`StopCriterion`] / [`stop_index`]: growth has stopped at the first
//!   sample where `alpha t_obs < eps` (note section 4, "Compliance", item 1).
//! - [`final_spot`]: the spot at the stop, re-solved by M4's circuit, and its
//!   final resistance `R_spot,final = V_spot / I_BD`.
//!
//! # Names in the two modules
//!
//! The growth law and the stack were written against different halves of the
//! design notes, and name the same quantities differently. They map one to
//! one; nothing is converted except `G_S = 1 / R_s`:
//!
//! | [`crate::growth`] | [`crate::conduction::stack`] | Quantity |
//! |---|---|---|
//! | `g_bd`, `G_BD` | [`Spot::g_spot`] | spot conductance, S |
//! | [`CircuitState::i_bd`], `I_BD` | [`IvPoint::i_spot`] | spot current, A |
//! | [`CircuitState::v_spot`], `V_spot = V − I / G_S` | [`IvPoint::v_c`], `V_c = V − I R_s` | voltage across the spot, V |
//! | `G_S` ([`crate::growth::OhmicDivider`]) | `1 / r_series` ([`SeriesCircuit::r_series`]) | series element |
//! | `G_P` | [`SeriesCircuit::g_parallel`] | parallel leakage, S |
//! | `I` (Eq. M total current) | [`IvPoint::i_total`] | terminal current, A |
//!
//! `V − I / G_S` and `V − I · R_s` are the same quantity: the stack solves
//! for `V_c` directly, and the growth law reads it as `V_spot`. The spot sits
//! in parallel with the intact columns and `G_P`, so the voltage across the
//! spot is the voltage across the stack.
//!
//! # The conduction branch: where the "ohmic only" check lives
//!
//! M4 picks a conduction *branch* for the spot, QPC or ohmic, from its
//! conductance ([`IvPoint::branch`], #16's selector). [`CircuitState`] does
//! not carry it, and this module does **not** add it there. Decision #41
//! keeps the regime rule ([`crate::growth::classify`]) and the growth law
//! blind to the branch: the branch is a choice of formula in M4, not a
//! regime. The one place in M5 where the branch matters is the final
//! resistance, so it is checked here, at the stop only:
//!
//! - `R_spot,final` is reported as `V_spot / I_BD`, the spot's chord
//!   resistance at the stop. That is defined on either branch.
//! - The note's closed forms, `R_spot,final = 1 / G_BD`, `V / I_final − R_S`
//!   (series resistor) and `V_spot / I_c` (current clamp), are derived for an
//!   **ohmic** spot (note section 4, "Ownership"). [`FinalSpot`] carries the
//!   branch M4 used at the stop, and [`FinalSpot::is_ohmic`] tells the caller
//!   whether those forms apply. On the QPC branch the chord resistance is the
//!   contact's, and [`Spot::g_spot`] only selected the branch (see
//!   [`crate::conduction::stack`], "Spot").
//!
//! A trajectory may cross the cut-off during growth (QPC at small `G_BD`,
//! ohmic later). That is allowed: each [`StackCircuit::state`] call is M4's
//! solve at that conductance, on whichever branch M4 selects.
//!
//! # Final resistance and compliance
//!
//! With the stop at spot conductance `G_BD`, M4's circuit gives `V_spot` and
//! `I_BD`, and
//!
//! `R_spot,final = V_spot / I_BD`.
//!
//! For an ohmic spot with no column current and `G_P = 0` this equals the
//! note's forms: `V / I_final − R_S` under a voltage drive through a series
//! resistor `R_S` (Ohm's law on the series circuit), and `V_spot / I_c` under
//! a current clamp `I_c`. The tests check both against M4's solve. With
//! leakage (`G_P > 0` or column current) the terminal current is not the spot
//! current, the note's forms are approximations, and `V_spot / I_BD` is the
//! spot's own resistance. The note's earlier `V / I_inf − R_S_eff` (flagged
//! in the issue as reading `1 / G_S − R_S_eff`) is not used: the merged note
//! replaced it with `V / I_final − R_S`.
//!
//! The trend the M5 done-when asks for, "lower compliance current gives
//! higher final spot resistance", is the model's own consequence (note
//! section 4, "Compliance", and section 10, open question 1: no source read
//! gives numbers for it). It is checked by automated tests in both drive
//! modes; comparison with a published trend is #33.
//!
//! # Sources
//!
//! The stop criterion and the final-resistance expressions:
//! `docs/design/m5-thermal.md` section 4, the note's own derivations on the
//! circuit of E. Miranda, D. Jiménez and J. Suñé, Appl. Phys. Lett. 98,
//! 253504 (2011), Fig. 1 (marked \[read\] in the note; this module was written
//! from the note, not the paper). Ohm's law: \[textbook\]. This module
//! introduces no physical constant; `t_obs` and `eps` are caller inputs (note
//! section 7).
//!
//! # Ensembles: quantiles, regime fractions, read-out (issue #351)
//!
//! [`summarise`] reduces an ensemble of seeded runs ([`EnsembleMember`]) to
//! quantiles of `R_spot,final` ([`quantile`], Hyndman and Fan type 7) and the
//! fractions of the three regimes of [`crate::growth::classify`].
//! [`read_out`] gives M4's operating point of a final spot at a low (read)
//! and a high (re-stress) bias, from the existing
//! [`SpotModel`](crate::conduction::stack::SpotModel) on either branch.
//!
//! **Source of the spread.** No source read gives a width or a shape for the
//! distribution of the final resistance (`docs/literature/m5-compliance-trend.md`,
//! "Search for magnitude and spread"; Alam2000 is the unread candidate). The
//! spread of an ensemble is therefore only what the model itself varies from
//! run to run: the caller's choice of what differs between members (for the
//! CLI, the M1 breakdown path of each seeded percolation sample, so the
//! number of columns the spot replaces). It is not calibrated to any
//! measured distribution.
//!
//! # Capacitive discharge through a growing spot (issue #371)
//!
//! [`discharge`] steps a [`CapacitiveSource`] and `ln G_BD` together, with the
//! spot as the loop's load; see [`discharge_with`] for the model and what is
//! assumed. [`governing_limit`] compares `R C` with `1 / alpha`. Every result
//! is labelled [`MODEL_PREDICTION`].
//!
//! # Continued stress across a segment boundary (issue #345)
//!
//! [`CoupledState`] is the transient's state at one sample: the spot
//! conductance `G_BD`, the capacitor voltage and the inductor current (the
//! stored source energy), and the cumulative energy account.
//! [`continue_discharge_with`] and [`continue_discharge_spot_with`] start a
//! later stress segment from it through the **same** RK4 step, so no
//! conductance and no stored energy resets at the boundary; the state a
//! segment ends in is [`CoupledDischarge::end`]. The lumped spot temperature
//! is quasi-steady (no retained heat), so the spatial heat field
//! ([`crate::thermal::field`]) is a separate observable that never feeds
//! back into this transient. Design note:
//! `docs/design/m7-continued-stress.md`.
//!
//! # Determinism
//!
//! This module draws no random numbers. [`StackIv::solve`] is bit-identical
//! on any thread count, and everything here is sequential, so equal inputs
//! give equal bits. An ensemble is thread-count independent when its members
//! come from [`crate::rng::run_samples`] (a per-run seed from the run index)
//! and are reduced in index order, as [`summarise`] does.

use core::fmt;

use crate::conduction::post_breakdown::{BarrierTable, PathBarrierSpot, PostBreakdownError};
use crate::conduction::qpc::SpotBranch;
use crate::conduction::stack::{
    Drive, IvPoint, SeriesCircuit, Spot, StackError, StackIv, StackState, SOLVE_ABSOLUTE_FLOOR,
    SOLVE_MAX_ITER, SOLVE_RELATIVE_TOLERANCE,
};
use crate::growth::{
    CircuitState, GrowthError, GrowthLaw, SpotHeating, Trajectory, ValidityLimits,
};
use crate::numerics::{bisect_rel, RootError};
use crate::stress::capacitive::{CapacitiveError, CapacitiveSource};

/// M4's stack circuit, held at one defect set, breakdown path and drive, as
/// a function of the spot conductance.
///
/// Pass `|g| circuit.state(g)` to [`crate::growth::GrowthLaw::simulate`].
/// The defect set and the path are fixed over the growth run: M5 grows the
/// spot, M1 does not add defects during it.
pub struct StackCircuit<'s, 'a> {
    stack: &'s StackIv,
    defects: &'a [u32],
    path: &'a [u32],
    drive: Drive,
}

impl fmt::Debug for StackCircuit<'_, '_> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("StackCircuit")
            .field("stack", self.stack)
            .field("defects", &self.defects.len())
            .field("path", &self.path.len())
            .field("drive", &self.drive)
            .finish()
    }
}

impl<'s, 'a> StackCircuit<'s, 'a> {
    /// The circuit of `stack` with the M1 `defects`, the breakdown `path`
    /// (the spot's cells, see [`Spot::path`]) and the `drive`.
    ///
    /// Nothing is checked here: [`StackIv::solve`] checks the state and the
    /// drive at every call, and its errors come back from [`Self::point`] and
    /// [`Self::state`].
    #[must_use]
    pub const fn new(
        stack: &'s StackIv,
        defects: &'a [u32],
        path: &'a [u32],
        drive: Drive,
    ) -> Self {
        Self {
            stack,
            defects,
            path,
            drive,
        }
    }

    /// The drive.
    #[must_use]
    pub const fn drive(&self) -> Drive {
        self.drive
    }

    /// M4's series element and leakage.
    #[must_use]
    pub const fn circuit(&self) -> SeriesCircuit {
        self.stack.circuit()
    }

    /// M4's full operating point with a spot of conductance `g_bd` (S),
    /// including the branch.
    ///
    /// # Errors
    ///
    /// Whatever [`StackIv::solve`] returns, unchanged.
    pub fn point(&self, g_bd: f64) -> Result<IvPoint, StackError> {
        let state = StackState {
            defects: self.defects,
            spot: Some(Spot {
                path: self.path,
                g_spot: g_bd,
            }),
        };
        self.stack.solve(&state, self.drive)
    }

    /// The growth law's view of [`Self::point`]: `i_bd = i_spot`,
    /// `v_spot = v_c` (module docs, "Names in the two modules"). The spot
    /// radius is not known to M4, so it is `None`.
    ///
    /// # Errors
    ///
    /// [`GrowthError::Circuit`] wrapping the [`StackError`] of
    /// [`Self::point`].
    pub fn state(&self, g_bd: f64) -> Result<CircuitState, GrowthError> {
        let p = self.point(g_bd)?;
        Ok(CircuitState {
            i_bd: p.i_spot,
            v_spot: p.v_c,
            spot_radius: None,
        })
    }
}

/// When growth counts as stopped: `alpha t_obs < eps` (note section 4,
/// "Compliance", item 1).
///
/// `t_obs` (s) and `eps` (dimensionless) are caller inputs with no default
/// (note section 7). The same pair appears in [`crate::growth::RegimeCriteria`]
/// as `t_obs` and `stall_eps`; using the same values there keeps "stopped"
/// here and "stalled" there consistent.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct StopCriterion {
    t_obs: f64,
    eps: f64,
}

impl StopCriterion {
    /// Builds the criterion from the observation window `t_obs` (s) and the
    /// threshold `eps`; both finite and positive.
    ///
    /// # Errors
    ///
    /// [`GrowthError::NotFinite`] / [`GrowthError::NotPositive`].
    pub fn new(t_obs: f64, eps: f64) -> Result<Self, GrowthError> {
        for (name, x) in [("t_obs", t_obs), ("eps", eps)] {
            if !x.is_finite() {
                return Err(GrowthError::NotFinite(name));
            }
            if x <= 0.0 {
                return Err(GrowthError::NotPositive(name));
            }
        }
        Ok(Self { t_obs, eps })
    }

    /// The observation window, s.
    #[must_use]
    pub const fn t_obs(&self) -> f64 {
        self.t_obs
    }

    /// The threshold on `alpha t_obs`.
    #[must_use]
    pub const fn eps(&self) -> f64 {
        self.eps
    }

    /// True if a growth rate `alpha` (1/s) counts as stopped.
    #[must_use]
    pub fn is_stopped(&self, alpha: f64) -> bool {
        alpha * self.t_obs < self.eps
    }
}

/// Index of the first sample of `traj` at which growth has stopped, or
/// `None` if it has not stopped within the trajectory (extend it).
///
/// The search covers the whole trajectory; its length is the caller's
/// choice. A first sample that already satisfies the criterion is the
/// low-power limit of the note ("no growth"), and gives index 0.
///
/// # Errors
///
/// [`GrowthError::TrajectoryTooShort`] for a trajectory with no samples.
pub fn stop_index(traj: &Trajectory, stop: &StopCriterion) -> Result<Option<usize>, GrowthError> {
    if traj.samples.is_empty() {
        return Err(GrowthError::TrajectoryTooShort);
    }
    Ok(traj.samples.iter().position(|s| stop.is_stopped(s.alpha)))
}

/// The spot at the stop of growth.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FinalSpot {
    /// Index of the stop sample in the trajectory.
    pub index: usize,
    /// Time of the stop, s.
    pub t_stop: f64,
    /// Spot conductance at the stop, `G_BD`, S.
    pub g_bd: f64,
    /// M4's operating point at the stop (re-solved, with the branch).
    pub point: IvPoint,
    /// `R_spot,final = V_spot / I_BD = v_c / i_spot`, ohm.
    pub r_spot: f64,
}

impl FinalSpot {
    /// The spot's conduction branch at the stop.
    #[must_use]
    pub const fn branch(&self) -> Option<SpotBranch> {
        self.point.branch
    }

    /// True if the spot is on M4's ohmic branch at the stop, so the note's
    /// closed forms for `R_spot,final` apply (module docs, "The conduction
    /// branch").
    #[must_use]
    pub fn is_ohmic(&self) -> bool {
        self.point.branch == Some(SpotBranch::Ohmic)
    }
}

/// The final spot: the first stopped sample of `traj` ([`stop_index`]),
/// re-solved by `circuit`, and `R_spot,final = V_spot / I_BD`.
///
/// `traj` must come from the same `circuit` (for example
/// `law.simulate(&heating, |g| circuit.state(g), ...)`); the re-solve is
/// then the same pure function at the same `G_BD` and returns the sample's
/// `I_BD` and `V_spot` bit for bit, plus the branch and the terminal values
/// the trajectory does not keep. `Ok(None)` if growth has not stopped
/// within `traj`.
///
/// # Errors
///
/// - [`GrowthError::TrajectoryTooShort`] for an empty trajectory;
/// - [`GrowthError::Circuit`] for an error of M4's solve;
/// - [`GrowthError::NotPositive`] (`"I_BD at the stop"`) if the spot carries
///   no current at the stop (a zero drive), or `"V_spot / I_BD at the stop"`
///   if the ratio is not positive and finite. No resistance is invented.
pub fn final_spot(
    traj: &Trajectory,
    stop: &StopCriterion,
    circuit: &StackCircuit<'_, '_>,
) -> Result<Option<FinalSpot>, GrowthError> {
    let Some(index) = stop_index(traj, stop)? else {
        return Ok(None);
    };
    let s = traj.samples[index];
    let point = circuit.point(s.g_bd)?;
    if point.i_spot == 0.0 {
        return Err(GrowthError::NotPositive("I_BD at the stop"));
    }
    let r_spot = point.v_c / point.i_spot;
    if !(r_spot.is_finite() && r_spot > 0.0) {
        return Err(GrowthError::NotPositive("V_spot / I_BD at the stop"));
    }
    Ok(Some(FinalSpot {
        index,
        t_stop: s.t,
        g_bd: s.g_bd,
        point,
        r_spot,
    }))
}

// ---------------------------------------------------------------------------
// Ensemble statistics (issue #351)
// ---------------------------------------------------------------------------

/// The outcome of one member of an ensemble of seeded spot runs: its regime
/// ([`crate::growth::classify`]) and, if growth stopped within the run, its
/// final spot.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct EnsembleMember {
    /// The regime of the run.
    pub regime: crate::growth::Regime,
    /// The final spot, `None` if growth had not stopped within the run.
    pub spot: Option<FinalSpot>,
}

/// The quantile levels of [`summarise`]'s default report: 5, 50 and 95 %.
pub const DEFAULT_QUANTILES: [f64; 3] = [0.05, 0.5, 0.95];

/// The quantile of probability `p` of `sorted` (ascending, finite), by
/// linear interpolation between order statistics: the sample quantile of
/// type 7 in R. J. Hyndman and Y. Fan, Am. Stat. 50, 361 (1996), Eq. 1
/// (`h = (n − 1) p`, `Q = x_⌊h⌋ + (h − ⌊h⌋)(x_⌊h⌋+1 − x_⌊h⌋)`).
///
/// Returns `None` for an empty slice or `p` outside `[0, 1]`.
#[must_use]
pub fn quantile(sorted: &[f64], p: f64) -> Option<f64> {
    if sorted.is_empty() || !(0.0..=1.0).contains(&p) {
        return None;
    }
    let h = (sorted.len() - 1) as f64 * p;
    let lo = h.floor();
    // `h` is in [0, n − 1], so the casts are exact.
    let i = lo as usize;
    let frac = h - lo;
    let hi = sorted[(i + 1).min(sorted.len() - 1)];
    Some(frac.mul_add(hi - sorted[i], sorted[i]))
}

/// The statistics of an ensemble of final-spot resistances.
#[derive(Debug, Clone, PartialEq)]
pub struct EnsembleSummary {
    /// Members in the ensemble.
    pub runs: usize,
    /// Members whose growth stopped (they have a final resistance).
    pub stopped: usize,
    /// `(p, R_spot,final quantile)` for each requested level, over the
    /// stopped members; empty if none stopped.
    pub resistance_quantiles: Vec<(f64, f64)>,
    /// Fraction of all members in [`crate::growth::Regime::StableSoft`].
    pub fraction_soft: f64,
    /// Fraction in [`crate::growth::Regime::Progressive`].
    pub fraction_progressive: f64,
    /// Fraction in [`crate::growth::Regime::Hard`].
    pub fraction_hard: f64,
    /// Index of the member whose resistance is the median of the stopped
    /// members (the lower middle one for an even count; ties by index), the
    /// one whose spot a read-out I–V is taken from. `None` if none stopped.
    pub median_member: Option<usize>,
}

/// Reduces `members` (in index order) to an [`EnsembleSummary`] with
/// quantiles at `levels`.
///
/// Everything here is sequential and sorts by `(resistance, index)`, so the
/// result depends on the members and their order only: with members produced
/// by [`crate::rng::run_samples`] (per-run seeds derived from the run index,
/// results returned in index order) it is bit-identical on any thread count.
///
/// # Errors
///
/// [`GrowthError::TrajectoryTooShort`] for an empty ensemble;
/// [`GrowthError::NotFinite`] (`"quantile level"`) for a level outside
/// `[0, 1]`.
pub fn summarise(
    members: &[EnsembleMember],
    levels: &[f64],
) -> Result<EnsembleSummary, GrowthError> {
    use crate::growth::Regime;

    if members.is_empty() {
        return Err(GrowthError::TrajectoryTooShort);
    }
    if levels.iter().any(|p| !(0.0..=1.0).contains(p)) {
        return Err(GrowthError::NotFinite("quantile level"));
    }
    let n = members.len();
    let count = |r: Regime| members.iter().filter(|m| m.regime == r).count() as f64 / n as f64;
    let mut ranked: Vec<(f64, usize)> = members
        .iter()
        .enumerate()
        .filter_map(|(i, m)| m.spot.map(|s| (s.r_spot, i)))
        .collect();
    ranked.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
    let sorted: Vec<f64> = ranked.iter().map(|r| r.0).collect();
    let resistance_quantiles = levels
        .iter()
        .filter_map(|&p| quantile(&sorted, p).map(|q| (p, q)))
        .collect();
    Ok(EnsembleSummary {
        runs: n,
        stopped: ranked.len(),
        resistance_quantiles,
        fraction_soft: count(Regime::StableSoft),
        fraction_progressive: count(Regime::Progressive),
        fraction_hard: count(Regime::Hard),
        median_member: ranked.get(ranked.len().saturating_sub(1) / 2).map(|r| r.1),
    })
}

/// M4's operating point of the final spot at each bias in `voltages`: the
/// spot of conductance `g_bd` on `path`, driven at each terminal voltage.
///
/// This is the read-out of a broken spot: a low bias for the read and a high
/// bias for a re-stress. It calls [`StackIv::solve`] and so uses M4's
/// [`SpotModel`](crate::conduction::stack::SpotModel) on whichever branch
/// (QPC or ohmic) it selects at `g_bd`; no conduction is modelled here.
///
/// # Errors
///
/// Whatever [`StackIv::solve`] returns, unchanged.
pub fn read_out(
    stack: &StackIv,
    defects: &[u32],
    path: &[u32],
    g_bd: f64,
    voltages: &[f64],
) -> Result<Vec<IvPoint>, StackError> {
    voltages
        .iter()
        .map(|&v| StackCircuit::new(stack, defects, path, Drive::Voltage(v)).point(g_bd))
        .collect()
}

// ---------------------------------------------------------------------------
// Capacitive discharge through a growing spot (issue #371)
// ---------------------------------------------------------------------------

/// Why a coupled discharge was refused.
#[derive(Debug, Clone, PartialEq)]
pub enum CoupledError {
    /// The growth law, heating model or stop criterion refused an input.
    Growth(GrowthError),
    /// The capacitive source refused an input.
    Capacitive(CapacitiveError),
    /// The surviving barrier refused a state: a voltage outside its table
    /// bounds is an error, never an extrapolation
    /// ([`PostBreakdownError::OutOfDomain`]; `v` is the table bound the solve
    /// ran into).
    Barrier(PostBreakdownError),
    /// A stress segment cannot start from the given [`CoupledState`]
    /// (issue #345).
    Continuation(ContinuationError),
}

impl fmt::Display for CoupledError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Growth(e) => write!(f, "{e}"),
            Self::Capacitive(e) => write!(f, "{e}"),
            Self::Barrier(e) => write!(f, "{e}"),
            Self::Continuation(e) => write!(f, "{e}"),
        }
    }
}

impl std::error::Error for CoupledError {}

impl From<GrowthError> for CoupledError {
    fn from(e: GrowthError) -> Self {
        Self::Growth(e)
    }
}

impl From<PostBreakdownError> for CoupledError {
    fn from(e: PostBreakdownError) -> Self {
        Self::Barrier(e)
    }
}

impl From<CapacitiveError> for CoupledError {
    fn from(e: CapacitiveError) -> Self {
        Self::Capacitive(e)
    }
}

impl From<ContinuationError> for CoupledError {
    fn from(e: ContinuationError) -> Self {
        Self::Continuation(e)
    }
}

/// Why a stress segment could not be continued from a [`CoupledState`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ContinuationError {
    /// The state carries an inductor current but the segment's source has
    /// `L = 0`, whose loop current is algebraic (`i = v / R_t`): there is no
    /// state to carry the current into, and its energy `L i^2 / 2` would be
    /// dropped without a trace. Set `inductor_current` to zero explicitly
    /// when that energy is negligible.
    CurrentWithoutInductance,
}

impl fmt::Display for ContinuationError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::CurrentWithoutInductance => write!(
                f,
                "the state carries an inductor current but the source has no inductance"
            ),
        }
    }
}

impl std::error::Error for ContinuationError {}

/// The state of the coupled transient at one sample: what a later stress
/// segment starts from (issue #345, `docs/design/m7-continued-stress.md`).
///
/// It is the RK4 state of [`discharge_with`] with the time added: the spot
/// conductance `G_BD`, the capacitor voltage and the inductor current (the
/// stored source energy `C v^2 / 2 + L i^2 / 2`), and the energy account,
/// cumulative over every segment run so far. No defect set is part of it:
/// the transient has none (the spot is the lumped path, module docs of
/// [`discharge_with`]), and the defects a [`StackCircuit`] holds are its
/// caller's and are not touched by a segment.
///
/// Every field is public, so a segment boundary is the caller's to write.
/// The named boundary changes are [`Self::after_pause`] (time passes,
/// nothing else) and [`Self::recharged`] (the source is recharged for a
/// later pulse). An ideal path is not a state: `g_bd` is positive and
/// finite, or the segment is refused.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CoupledState {
    /// Time since the first segment began, s.
    pub t: f64,
    /// Spot conductance `G_BD`, S.
    pub g_bd: f64,
    /// Capacitor voltage, V: the potential difference the source holds.
    pub cap_voltage: f64,
    /// Inductor current, A: a state only when the source has `L > 0`, zero
    /// otherwise. The loop current of a segment is
    /// [`CoupledDischarge::source_current`].
    pub inductor_current: f64,
    /// Energy delivered to the spot since the first segment, J.
    pub delivered: f64,
    /// Energy dissipated in the series resistance since the first segment,
    /// J.
    pub series: f64,
    /// Energy drawn from the recharge supply since the first segment, J.
    pub supplied: f64,
    /// Energy dissipated in `R_charge` since the first segment, J.
    pub charge: f64,
}

impl CoupledState {
    /// A freshly charged source at `v0` (V) with a spot of conductance
    /// `g_bd` (S): the start of a first segment, or of a later pulse from a
    /// source recharged after a spot formed elsewhere (a stated resistance
    /// `R` is `g_bd = 1 / R`). The energy account starts at zero. A zero
    /// `v0` is the zero-drive state: no energy, no growth.
    ///
    /// # Errors
    ///
    /// [`GrowthError::NotFinite`] / [`GrowthError::NotPositive`] for `g_bd`;
    /// [`GrowthError::NotFinite`] for `v0`.
    pub fn charged(g_bd: f64, v0: f64) -> Result<Self, GrowthError> {
        if !g_bd.is_finite() {
            return Err(GrowthError::NotFinite("G_BD"));
        }
        if g_bd <= 0.0 {
            return Err(GrowthError::NotPositive("G_BD"));
        }
        if !v0.is_finite() {
            return Err(GrowthError::NotFinite("V0"));
        }
        Ok(Self {
            t: 0.0,
            g_bd,
            cap_voltage: v0,
            inductor_current: 0.0,
            delivered: 0.0,
            series: 0.0,
            supplied: 0.0,
            charge: 0.0,
        })
    }

    /// The same state after a pause of `pause` (s): nothing has changed but
    /// the clock. With the source disconnected the electrical state is
    /// frozen. The lumped spot temperature has no transient (the quasi-steady
    /// approximation in the docs of [`discharge_with`]), so the growth law
    /// reads `T0` at the resume; the spatial heat field is a separate
    /// observable, and that one does cool ([`crate::thermal::field`]).
    ///
    /// # Errors
    ///
    /// [`GrowthError::NotFinite`] / [`GrowthError::Negative`] for `pause`.
    pub fn after_pause(self, pause: f64) -> Result<Self, GrowthError> {
        if !pause.is_finite() {
            return Err(GrowthError::NotFinite("pause"));
        }
        if pause < 0.0 {
            return Err(GrowthError::Negative("pause"));
        }
        Ok(Self {
            t: self.t + pause,
            ..self
        })
    }

    /// The state with its source recharged to `v0` (V) after a pause of
    /// `pause` (s): a later pulse starts from here. The spot and the
    /// inductor current are kept. The stored energy changes by
    /// `C (v0^2 - v^2) / 2`; that is source work the caller has added, and
    /// it enters the account as the stored energy at the start of the next
    /// segment ([`CoupledDischarge::initial_energy`]).
    ///
    /// # Errors
    ///
    /// As [`Self::after_pause`]; [`GrowthError::NotFinite`] for `v0`.
    pub fn recharged(self, v0: f64, pause: f64) -> Result<Self, GrowthError> {
        if !v0.is_finite() {
            return Err(GrowthError::NotFinite("V0"));
        }
        Ok(Self {
            cap_voltage: v0,
            ..self.after_pause(pause)?
        })
    }
}

/// Checks that `start` can be carried into a segment on `source`: every
/// field finite, the conductance positive (an ideal path is refused, never
/// treated as a short), the dissipated energies non-negative, and no inductor
/// current into a source without inductance. The supplied energy is signed
/// and only finite: `V_s i_s` is negative whenever the capacitor sits above
/// the supply and returns charge to it.
fn check_continuation(start: &CoupledState, source: &CapacitiveSource) -> Result<(), CoupledError> {
    for (name, x) in [
        ("t", start.t),
        ("cap_voltage", start.cap_voltage),
        ("inductor_current", start.inductor_current),
        ("G_BD", start.g_bd),
        ("delivered energy", start.delivered),
        ("series dissipation", start.series),
        ("supplied energy", start.supplied),
        ("charge dissipation", start.charge),
    ] {
        if !x.is_finite() {
            return Err(GrowthError::NotFinite(name).into());
        }
    }
    if start.t < 0.0 {
        return Err(GrowthError::Negative("t").into());
    }
    if start.g_bd <= 0.0 {
        return Err(GrowthError::NotPositive("G_BD").into());
    }
    for (name, x) in [
        ("delivered energy", start.delivered),
        ("series dissipation", start.series),
        ("charge dissipation", start.charge),
    ] {
        if x < 0.0 {
            return Err(GrowthError::Negative(name).into());
        }
    }
    if source.l().value() == 0.0 && start.inductor_current != 0.0 {
        return Err(ContinuationError::CurrentWithoutInductance.into());
    }
    Ok(())
}

/// The coupled transient of a capacitive source discharging through a spot
/// whose conductance `G_BD` evolves under the growth law.
///
/// # The model
///
/// The spot is an ohmic resistance `R_spot = 1 / G_BD` in the loop of
/// [`CapacitiveSource`], in series with its `R` and `L` (`R_t = R + 1 /
/// G_BD`; the module docs of [`crate::stress::capacitive`] give the loop
/// equations, **\[textbook\]**). `ln G_BD` is advanced together with the
/// capacitor voltage, the loop current and the energy accumulators in **one**
/// RK4 step ([`crate::numerics::ode::integrate_rk4`]), so the capacitor state
/// is advanced inside every RK4 stage and `R_t` follows `G_BD` at every
/// stage. The growth law is the one of [`crate::growth`]: `d ln G_BD / dt =
/// alpha(T_spot, |V_spot|)` with `V_spot = i / G_BD` and `T_spot` from
/// [`SpotHeating::t_spot`] at `|V_spot|` and `|i|`; there is no second law.
///
/// [`crate::growth::simulate_with`] is not wrapped because its `circuit(G_BD)`
/// closure is stateless: the capacitor state would have to live in captured
/// mutable state, outside the RK4 stages.
///
/// # What is assumed
///
/// - The growth law is evaluated at `|V_spot|`, so a ringing (underdamped)
///   loop that reverses the current keeps growing the spot in both
///   polarities. This is the model's choice, not a sourced result.
/// - The spot is on its ohmic branch for the whole run: M4's QPC branch
///   ([`crate::conduction::stack`]) is not consulted, and there is no parallel
///   leakage `G_P`. [`CoupledReport::r_spot_final`] is `1 / G_BD`.
/// - `C`, `R`, `L` and `V0` are caller inputs; no source read fixes them
///   (`docs/literature/m5-compliance-trend.md`, "Model inputs").
///
/// # Time step
///
/// RK4 is explicit, so `dt` must resolve the fastest time scale of the loop
/// over the whole run: `(R + 1/G_BD) C` at the largest `G_BD` reached,
/// `L / (R + 1/G_BD)` at the smallest (the start, `G_BD0`: a high spot
/// resistance makes the inductive time constant short) and `sqrt(L C)`; and
/// keep `dt * alpha` well below 1. A step that is too large shows up as a
/// large [`CoupledDischarge::energy_residual`] or as an error (a
/// non-finite state, or [`crate::thermal::ThermalError`] through
/// [`GrowthError::Thermal`]).
///
/// # Errors
///
/// [`CoupledError::Growth`] for `g_bd0` or `dt` not positive and finite,
/// whatever `rate` returns, and a non-finite state;
/// [`CoupledError::Capacitive`] if `V0` is not positive.
pub fn discharge_with<R>(
    source: &CapacitiveSource,
    rate: R,
    heating: &SpotHeating,
    g_bd0: f64,
    dt: f64,
    steps: usize,
    limits: &ValidityLimits,
) -> Result<CoupledDischarge, CoupledError>
where
    R: FnMut(f64, f64) -> Result<f64, GrowthError>,
{
    if !g_bd0.is_finite() {
        return Err(GrowthError::NotFinite("G_BD0").into());
    }
    if g_bd0 <= 0.0 {
        return Err(GrowthError::NotPositive("G_BD0").into());
    }
    require_charged_source(source)?;
    let start = CoupledState::charged(g_bd0, source.v0().value())?;
    discharge_core(start, source, rate, heating, None, 0.0, dt, steps, limits)
}

/// [`discharge_with`] continued from `start`: a later stress segment of the
/// same sample under `source` (issue #345).
///
/// The segment begins at the state `start` (the [`CoupledDischarge::end`]
/// of an earlier segment, or a [`CoupledState::charged`] source behind a
/// spot that formed elsewhere) and steps the same RK4 state on. The
/// capacitor voltage and the inductor current are those of `start`, not
/// `V0`: the source's `V0` is the charge a *fresh* run starts from and is
/// not read here. `C`, `R`, `L` and the recharge branch are `source`'s, so a
/// later segment may use another circuit; one that drops the inductance
/// while `start` carries a current is refused
/// ([`ContinuationError::CurrentWithoutInductance`]).
///
/// The samples are at `start.t + k dt`. The reported energies are this
/// segment's (the account in [`CoupledDischarge::end`] is cumulative), and
/// [`CoupledDischarge::initial_energy`] is the stored energy at `start`,
/// `C v^2 / 2 + L i^2 / 2`.
///
/// With the source and the step unchanged, the continued trajectory is the
/// uninterrupted one to rounding: only `ln G_BD` makes the round trip
/// through `exp` and `ln`, the other components are carried bit for bit.
///
/// # Errors
///
/// [`CoupledError::Continuation`] as above; [`CoupledError::Growth`] for a
/// field of `start` out of range (`"G_BD"` for a conductance that is not
/// positive and finite: an ideal path is refused, never a short), for `dt`
/// not positive and finite, whatever `rate` returns, and a non-finite
/// state.
pub fn continue_discharge_with<R>(
    start: &CoupledState,
    source: &CapacitiveSource,
    rate: R,
    heating: &SpotHeating,
    dt: f64,
    steps: usize,
    limits: &ValidityLimits,
) -> Result<CoupledDischarge, CoupledError>
where
    R: FnMut(f64, f64) -> Result<f64, GrowthError>,
{
    check_continuation(start, source)?;
    discharge_core(*start, source, rate, heating, None, 0.0, dt, steps, limits)
}

/// `V0 > 0` for a fresh discharge. A continued segment starts from the
/// state's voltage, which may be zero (the zero-drive state).
fn require_charged_source(source: &CapacitiveSource) -> Result<(), CoupledError> {
    if source.v0().value() <= 0.0 {
        return Err(
            CapacitiveError::Parameter(crate::kinetics::InvalidParameter {
                name: "V0",
                reason: "must be positive for a coupled discharge",
            })
            .into(),
        );
    }
    Ok(())
}

/// [`discharge_with`] with a surviving barrier and a parallel leakage `G_P`,
/// the spot being a [`PathBarrierSpot`] (issue #596, Stage 3a).
///
/// The path of `spot` starts at `R_path = 1 / G_BD0` (`spot.r_path()`) and
/// then follows the growth law, `G_BD = 1 / R_path` (the path is what grows,
/// `docs/design/m4-post-breakdown-barrier.md` section 8); the barrier table of
/// `spot` stays fixed. The same state, `(R_path, table, G_BD)`, is read at
/// stress (every sample), during relaxation (a run with a zero rate) and at a
/// later low-bias read (`PathBarrierSpot::new(1 / g_final, barrier).at(v)`):
/// all three go through [`BarrierTable`]'s one series solve.
///
/// `g_parallel` (`G_P`, S, `>= 0`) is a linear leakage **across the spot**
/// (path plus barrier), the placement of [`crate::conduction::stack`]. The
/// source current `i_s` splits as `i_s = i_path + G_P V_spot`; `R` and `L`
/// carry `i_s`, the growth law and the Joule heating see the path current
/// `i_path` ([`crate::growth::Sample::i_bd`]) at the spot voltage `V_spot`.
/// With a barrier the loop is nonlinear in `i_s`; it is advanced through the
/// **secant** resistance `V_spot / i_s` (the chord, not the differential
/// resistance), so `R_t i_s = R i_s + V_spot` holds exactly and the energy
/// account closes. `V_spot` is the root of a monotone function found with
/// [`crate::numerics::bisect_rel`] at the tolerances of
/// [`crate::conduction::stack`].
///
/// With `spot` carrying no barrier and `g_parallel = 0` the result is that of
/// [`discharge_with`] bit for bit.
///
/// # Errors
///
/// As [`discharge_with`]; [`CoupledError::Barrier`] with
/// [`PostBreakdownError::OutOfDomain`] if the transient needs a spot voltage
/// outside the barrier table; [`GrowthError`] for a `g_parallel` that is not
/// finite and non-negative.
#[allow(clippy::too_many_arguments)]
pub fn discharge_spot_with<R>(
    source: &CapacitiveSource,
    rate: R,
    heating: &SpotHeating,
    spot: &PathBarrierSpot,
    g_parallel: f64,
    dt: f64,
    steps: usize,
    limits: &ValidityLimits,
) -> Result<CoupledDischarge, CoupledError>
where
    R: FnMut(f64, f64) -> Result<f64, GrowthError>,
{
    require_charged_source(source)?;
    let start = CoupledState::charged(1.0 / spot.r_path(), source.v0().value())?;
    discharge_core(
        start,
        source,
        rate,
        heating,
        spot.barrier(),
        g_parallel,
        dt,
        steps,
        limits,
    )
}

/// [`discharge_spot_with`] continued from `start`: a later stress segment
/// of the same sample under `source`, the spot being a [`PathBarrierSpot`]
/// (issue #345; the model and the barrier solve are those of
/// [`discharge_spot_with`]).
///
/// As [`continue_discharge_with`], with two differences. The path of `spot`
/// is *not* where the segment starts: `G_BD` is `start.g_bd`, so the path
/// keeps the conductance the earlier segments grew it to (`spot` supplies
/// the barrier table only, and its `r_path` is not read; use
/// `PathBarrierSpot::new(1 / start.g_bd, table)` if you want the two to
/// agree). And a spot voltage the transient needs outside the barrier table
/// is [`CoupledError::Barrier`] with [`PostBreakdownError::OutOfDomain`],
/// never an extrapolation.
///
/// # Errors
///
/// As [`continue_discharge_with`]; [`CoupledError::Barrier`] as above;
/// [`CoupledError::Growth`] for a `g_parallel` that is not finite and
/// non-negative.
#[allow(clippy::too_many_arguments)]
pub fn continue_discharge_spot_with<R>(
    start: &CoupledState,
    source: &CapacitiveSource,
    rate: R,
    heating: &SpotHeating,
    spot: &PathBarrierSpot,
    g_parallel: f64,
    dt: f64,
    steps: usize,
    limits: &ValidityLimits,
) -> Result<CoupledDischarge, CoupledError>
where
    R: FnMut(f64, f64) -> Result<f64, GrowthError>,
{
    check_continuation(start, source)?;
    discharge_core(
        *start,
        source,
        rate,
        heating,
        spot.barrier(),
        g_parallel,
        dt,
        steps,
        limits,
    )
}

#[allow(clippy::too_many_arguments)]
fn discharge_core<R>(
    start: CoupledState,
    source: &CapacitiveSource,
    mut rate: R,
    heating: &SpotHeating,
    barrier: Option<&BarrierTable>,
    g_p: f64,
    dt: f64,
    steps: usize,
    limits: &ValidityLimits,
) -> Result<CoupledDischarge, CoupledError>
where
    R: FnMut(f64, f64) -> Result<f64, GrowthError>,
{
    use crate::numerics::ode::{integrate_rk4, OdeError};
    use crate::stress::capacitive as cap;

    if !dt.is_finite() {
        return Err(GrowthError::NotFinite("dt").into());
    }
    if dt <= 0.0 {
        return Err(GrowthError::NotPositive("dt").into());
    }
    if !g_p.is_finite() {
        return Err(GrowthError::NotFinite("G_P").into());
    }
    if g_p < 0.0 {
        return Err(GrowthError::Negative("G_P").into());
    }

    // Combined state: [ln G_BD, v, i, E_load, E_R, E_supply, E_R_charge].
    const M: usize = cap::N + 1;
    let r_series = source.r().value();
    let split = |y: &[f64; M]| -> (f64, [f64; cap::N]) {
        let mut s = [0.0; cap::N];
        s.copy_from_slice(&y[1..]);
        (y[0], s)
    };
    // The loop at state `y`: source current, spot voltage, path current and
    // the loop's total (secant) resistance `R + V_spot / i_s`.
    let inductive = source.l().value() > 0.0;
    let loop_state = |y: &[f64; M]| -> Result<LoopState, CoupledError> {
        let (ln_g, s) = split(y);
        let non_finite = || CoupledError::Growth(GrowthError::Ode(OdeError::NonFinite));
        let r_path = (-ln_g).exp();
        if !r_path.is_finite() {
            return Err(non_finite());
        }
        let Some(table) = barrier else {
            // Ohmic spot. With no leakage this is the original arithmetic.
            let r_spot = if g_p == 0.0 {
                r_path
            } else {
                1.0 / (ln_g.exp() + g_p)
            };
            let rt = r_series + r_spot;
            if !(r_spot.is_finite() && rt.is_finite()) {
                return Err(non_finite());
            }
            let i_s = source.current(Some(rt), &s);
            let v_spot = i_s * r_spot;
            let i_path = if g_p == 0.0 { i_s } else { v_spot * ln_g.exp() };
            return Ok(LoopState {
                i_s,
                v_spot,
                i_path,
                rt,
            });
        };
        // Barrier: solve for the voltage across path + barrier. The spot's
        // total current is `F(V) = i_path(V) + G_P V`.
        let v_spot = if inductive {
            // `i_s` is the state: `F(V) = i_s`.
            solve_spot_voltage(table, r_path, g_p, (1.0, 0.0), s[cap::I])?
        } else {
            // `L = 0`: `v = R F(V) + V`.
            solve_spot_voltage(table, r_path, g_p, (r_series, 1.0), s[cap::V])?
        };
        let (i_path, _) = table.series_at(r_path, v_spot)?;
        let i_s = i_path + g_p * v_spot;
        let secant = if i_s == 0.0 {
            1.0 / (ln_g.exp() + g_p)
        } else {
            v_spot / i_s
        };
        let rt = r_series + secant;
        if !(i_s.is_finite() && rt.is_finite()) {
            return Err(non_finite());
        }
        Ok(LoopState {
            i_s,
            v_spot,
            i_path,
            rt,
        })
    };
    // (loop state, T_spot, alpha) of a state.
    let mut eval = |y: &[f64; M]| -> Result<(LoopState, f64, f64), CoupledError> {
        let st = loop_state(y)?;
        let t_spot = heating.t_spot(st.v_spot.abs(), st.i_path.abs())?;
        let alpha = rate(t_spot, st.v_spot.abs())?;
        Ok((st, t_spot, alpha))
    };

    let mut first_error: Option<CoupledError> = None;
    // The RK4 state of `start`, the state vector of the comment above.
    let mut y0 = [0.0; M];
    y0[0] = start.g_bd.ln();
    y0[1 + cap::V] = start.cap_voltage;
    y0[1 + cap::I] = start.inductor_current;
    y0[1 + cap::E_LOAD] = start.delivered;
    y0[1 + cap::E_SERIES] = start.series;
    y0[1 + cap::E_SUPPLY] = start.supplied;
    y0[1 + cap::E_CHARGE] = start.charge;
    let states = integrate_rk4(
        |_, y: &[f64; M]| {
            let mut d = [f64::NAN; M];
            match eval(y) {
                Ok((st, _, alpha)) => {
                    let (_, s) = split(y);
                    d[0] = alpha;
                    d[1..].copy_from_slice(&source.state_derivative(Some(st.rt), &s));
                }
                Err(e) => {
                    first_error.get_or_insert(e);
                }
            }
            d
        },
        start.t,
        y0,
        dt,
        steps,
    );
    let states = match states {
        Ok(s) => s,
        Err(e) => {
            return Err(first_error.unwrap_or(CoupledError::Growth(GrowthError::Ode(e))));
        }
    };

    let mut samples = Vec::with_capacity(states.len());
    let mut cap_voltage = Vec::with_capacity(states.len());
    let mut source_current = Vec::with_capacity(states.len());
    let mut path_current = Vec::with_capacity(states.len());
    let mut peak_current = 0.0_f64;
    let mut peak_path_current = 0.0_f64;
    let mut worst_split = 0.0_f64;
    for (k, y) in states.iter().enumerate() {
        let (st, t_spot, alpha) = eval(y)?;
        peak_current = peak_current.max(st.i_s.abs());
        peak_path_current = peak_path_current.max(st.i_path.abs());
        worst_split = worst_split.max((st.i_s - st.i_path - g_p * st.v_spot).abs());
        cap_voltage.push(y[1 + cap::V]);
        source_current.push(st.i_s);
        path_current.push(st.i_path);
        samples.push(crate::growth::Sample {
            t: start.t + (k as f64) * dt,
            g_bd: y[0].exp(),
            i_bd: st.i_path,
            v_spot: st.v_spot,
            t_spot,
            alpha,
            flags: crate::growth::Flags {
                near_melting: t_spot >= limits.t_warn,
                over_runaway: st.i_path.abs() >= limits.i_runaway,
                radius_near_t_ox: false,
            },
        });
    }
    let last = states[steps];
    let (st_end, ..) = eval(&last)?;
    let i_end = st_end.i_s;
    let (c, l) = (source.c().value(), source.l().value());
    let (v0, i0) = (start.cap_voltage, start.inductor_current);
    let (v_end, i_state) = (last[1 + cap::V], last[1 + cap::I]);
    let (delivered, series, supplied, charge) = (
        last[1 + cap::E_LOAD],
        last[1 + cap::E_SERIES],
        last[1 + cap::E_SUPPLY],
        last[1 + cap::E_CHARGE],
    );
    Ok(CoupledDischarge {
        start,
        end: CoupledState {
            t: start.t + (steps as f64) * dt,
            g_bd: last[0].exp(),
            cap_voltage: v_end,
            inductor_current: i_state,
            delivered,
            series,
            supplied,
            charge,
        },
        trajectory: Trajectory { samples },
        cap_voltage,
        source_current,
        path_current,
        peak_current,
        peak_path_current,
        continuity_residual: if peak_current > 0.0 {
            worst_split / peak_current
        } else {
            0.0
        },
        delivered_energy: delivered - start.delivered,
        series_dissipation: series - start.series,
        supplied_energy: supplied - start.supplied,
        charge_dissipation: charge - start.charge,
        remaining_energy: 0.5 * c * v_end * v_end,
        inductor_energy: 0.5 * l * i_end * i_end,
        initial_energy: 0.5 * c * v0 * v0 + 0.5 * l * i0 * i0,
    })
}

/// The loop at one state of the coupled transient.
#[derive(Clone, Copy)]
struct LoopState {
    /// The source (loop) current, A.
    i_s: f64,
    /// The voltage across path and barrier, V.
    v_spot: f64,
    /// The current through the path and barrier, A.
    i_path: f64,
    /// `R + V_spot / i_s`, ohm.
    rt: f64,
}

/// The root `V` of `a F(V) + b V = target`, `F(V) = I_path(V) + G_P V`, for a
/// path of resistance `r_path` in series with `table`. `F` is strictly
/// increasing and piecewise linear, so the root is unique; it is bracketed by
/// the table's terminal-voltage bounds and found by bisection at the
/// tolerances of [`crate::conduction::stack`].
fn solve_spot_voltage(
    table: &BarrierTable,
    r_path: f64,
    g_p: f64,
    (a, b): (f64, f64),
    target: f64,
) -> Result<f64, PostBreakdownError> {
    if target == 0.0 {
        return Ok(0.0);
    }
    let (lo, hi) = table.series_bounds(r_path);
    let h = |v: f64| {
        table
            .series_at(r_path, v)
            .map(|(i, _)| a.mul_add(g_p.mul_add(v, i), b * v) - target)
    };
    let mut stored: Option<PostBreakdownError> = None;
    let root = bisect_rel(
        |v| {
            h(v).unwrap_or_else(|e| {
                stored.get_or_insert(e);
                f64::NAN
            })
        },
        lo,
        hi,
        SOLVE_ABSOLUTE_FLOOR,
        SOLVE_RELATIVE_TOLERANCE,
        SOLVE_MAX_ITER,
    );
    match root {
        Ok(v) => Ok(v),
        // The target is beyond the table: report the bound it ran into.
        Err(RootError::NotBracketed) => {
            let v = if h(hi).map_or(true, |x| x < 0.0) {
                hi
            } else {
                lo
            };
            Err(PostBreakdownError::OutOfDomain { v, lo, hi })
        }
        Err(_) => Err(stored.unwrap_or(PostBreakdownError::InvalidVoltage(target))),
    }
}

/// [`discharge_with`] with the growth rate of `law`, [`GrowthLaw::alpha`].
///
/// # Errors
///
/// As [`discharge_with`].
pub fn discharge(
    source: &CapacitiveSource,
    law: &GrowthLaw,
    heating: &SpotHeating,
    g_bd0: f64,
    dt: f64,
    steps: usize,
    limits: &ValidityLimits,
) -> Result<CoupledDischarge, CoupledError> {
    discharge_with(
        source,
        |t, v| law.alpha(t, v),
        heating,
        g_bd0,
        dt,
        steps,
        limits,
    )
}

/// The result of [`discharge`]: the spot trajectory and the energy account.
///
/// The energies are this segment's: what was delivered, dissipated or drawn
/// between [`Self::start`] and [`Self::end`]. The account in those states is
/// cumulative over every segment (issue #345).
#[derive(Debug, Clone, PartialEq)]
pub struct CoupledDischarge {
    /// The state the segment started from: for a fresh run a charged source
    /// at `t = 0` ([`CoupledState::charged`]), otherwise the
    /// [`Self::end`] of the earlier segment.
    pub start: CoupledState,
    /// The state at the last sample: what a later segment starts from
    /// ([`continue_discharge_with`]).
    pub end: CoupledState,
    /// The spot at `start.t + k dt`: `i_bd` is the current through the path
    /// and barrier (signed; the loop current when `G_P = 0`), `v_spot` the
    /// voltage across them (`i_bd / G_BD` with no barrier and `G_P = 0`).
    /// Usable with [`crate::growth::classify`] and [`stop_index`], which read
    /// absolute time: for a history of segments join the trajectories first.
    pub trajectory: Trajectory,
    /// The capacitor voltage at each sample, V.
    pub cap_voltage: Vec<f64>,
    /// The source (loop) current at each sample, signed, A. It splits as
    /// `source = path + G_P V_spot` ([`Self::continuity_residual`]).
    pub source_current: Vec<f64>,
    /// The current through the path and barrier at each sample, signed, A
    /// (equal to [`Self::source_current`] when `G_P = 0`).
    pub path_current: Vec<f64>,
    /// Largest `|i_source|` over the samples, A.
    pub peak_current: f64,
    /// Largest `|i_path|` over the samples, A.
    pub peak_path_current: f64,
    /// `max |i_source - i_path - G_P V_spot|` over the samples, relative to
    /// `peak_current`: current continuity at the spot node. In both branches the
    /// split is an algebraic identity that holds to floating-point roundoff,
    /// whatever the accuracy of the voltage solve: with a barrier the source
    /// current is built from the path and leakage currents at the returned
    /// `V_spot`, and without one it follows from the ohmic algebra. It is
    /// therefore not a check on the bisection tolerance, which governs the
    /// loop equation instead.
    pub continuity_residual: f64,
    /// Energy delivered to the spot during the segment, J.
    pub delivered_energy: f64,
    /// Energy dissipated in the series resistance `R` during the segment, J.
    pub series_dissipation: f64,
    /// Energy drawn from the recharge supply during the segment (zero with
    /// the recharge off), J.
    pub supplied_energy: f64,
    /// Energy dissipated in `R_charge` during the segment (zero with the
    /// recharge off), J.
    pub charge_dissipation: f64,
    /// Energy left in the capacitor at the end, J.
    pub remaining_energy: f64,
    /// Energy left in the inductor at the end, J.
    pub inductor_energy: f64,
    /// The stored energy at the start, `C v^2 / 2 + L i^2 / 2` at
    /// [`Self::start`]: `C V0^2 / 2` for a fresh run, and zero for a
    /// zero-drive state. J.
    pub initial_energy: f64,
}

impl CoupledDischarge {
    /// `initial + supplied - (delivered + series + charge + remaining +
    /// inductor)`, J: zero in exact arithmetic. The delivered energy is
    /// integrated as its own state (`i^2 R_spot`), so this is a check on the
    /// integration, not true by construction.
    #[must_use]
    pub fn energy_residual(&self) -> f64 {
        self.initial_energy + self.supplied_energy
            - (self.delivered_energy
                + self.series_dissipation
                + self.charge_dissipation
                + self.remaining_energy
                + self.inductor_energy)
    }

    /// Delivered energy as a fraction of the stored energy at the start;
    /// zero when there was none (the zero-drive state).
    #[must_use]
    pub fn delivered_fraction(&self) -> f64 {
        if self.initial_energy == 0.0 {
            0.0
        } else {
            self.delivered_energy / self.initial_energy
        }
    }

    /// The reduction to the quantities #357 asks for: delivered energy, peak
    /// current, final spot resistance and regime.
    ///
    /// The final resistance is `1 / G_BD` at the first stopped sample
    /// ([`stop_index`], the same criterion as [`final_spot`]); it is `None` if
    /// growth has not stopped within the run. The regime is
    /// [`crate::growth::classify`] on the trajectory, with the loop current
    /// as the spot current.
    ///
    /// # Errors
    ///
    /// Whatever [`stop_index`] and [`crate::growth::classify`] return.
    pub fn report(
        &self,
        stop: &StopCriterion,
        criteria: &crate::growth::RegimeCriteria,
    ) -> Result<CoupledReport, GrowthError> {
        let class = crate::growth::classify(&self.trajectory, criteria)?;
        let r_spot_final =
            stop_index(&self.trajectory, stop)?.map(|k| 1.0 / self.trajectory.samples[k].g_bd);
        Ok(CoupledReport {
            delivered_energy: self.delivered_energy,
            peak_current: self.peak_current,
            peak_path_current: self.peak_path_current,
            continuity_residual: self.continuity_residual,
            r_spot_final,
            regime: class.regime,
            t_fail: class.t_fail,
            label: MODEL_PREDICTION,
            validation: ANALYTIC_REGRESSION_ONLY,
        })
    }
}

/// The label every result of the coupled discharge carries: no source read
/// gives a magnitude for the final resistance against the stored energy
/// (`docs/literature/m5-compliance-trend.md`, "Model inputs: fixed by sources
/// and assumed (#366)"). Only the direction is published (Tomita1999).
pub const MODEL_PREDICTION: &str = "model prediction";

/// The validation status of every barrier result (issue #596, Stage 4): no
/// measured I-V set with its breakdown conditions is in the tree (the source
/// values are on #289), so the barrier transient is checked against analytic
/// limits only (ohmic, series RC/RLC, current continuity, step-size
/// convergence), never against data. `docs/data-provenance.md` has the row.
pub const ANALYTIC_REGRESSION_ONLY: &str = "analytic regression only";

/// The reduction of a [`CoupledDischarge`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CoupledReport {
    /// Energy delivered to the spot, J.
    pub delivered_energy: f64,
    /// Largest `|i_source|`, A.
    pub peak_current: f64,
    /// Largest `|i_path|`, A (equal to `peak_current` when `G_P = 0`).
    pub peak_path_current: f64,
    /// Current continuity at the spot node, relative
    /// ([`CoupledDischarge::continuity_residual`]).
    pub continuity_residual: f64,
    /// Final spot resistance `1 / G_BD` at the stop, ohm; `None` if growth
    /// has not stopped within the run.
    pub r_spot_final: Option<f64>,
    /// Soft, progressive or hard ([`crate::growth::classify`]).
    pub regime: crate::growth::Regime,
    /// Time at which the spot current first reaches `I_fail`, s.
    pub t_fail: Option<f64>,
    /// Always [`MODEL_PREDICTION`]: this is not a reproduction of data.
    pub label: &'static str,
    /// Always [`ANALYTIC_REGRESSION_ONLY`].
    pub validation: &'static str,
}

/// Which limit sets the final spot of a capacitive discharge.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum GoverningLimit {
    /// The capacitor is drained before the spot has grown to the point where
    /// the current limit would act: the final resistance is set by the stored
    /// energy.
    StoredEnergy,
    /// The capacitor holds its charge over the growth time: it is an ideal
    /// source and the current limit (a series resistance `R`, the ceiling
    /// `V0 / R` of [`crate::growth::OhmicDivider::i_inf`]) governs.
    CurrentLimit,
}

/// The comparison that decides [`GoverningLimit`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct LimitComparison {
    /// The discharge time constant `tau_C = R C`, s.
    pub tau_c: f64,
    /// The growth time scale `1 / alpha`, s.
    pub tau_growth: f64,
    /// `tau_C / tau_growth = R C alpha`.
    pub ratio: f64,
    /// The limit that governs.
    pub governing: GoverningLimit,
}

/// Which limit governs, from the time-constant ratio `R C alpha`.
///
/// Growth changes `G_BD` on the time scale `1 / alpha` (`d ln G_BD / dt =
/// alpha`). The current limit is the series resistance `R`: it acts once the
/// spot resistance has fallen to about `R`, and from then on the capacitor
/// discharges through a loop of resistance of order `R`, with time constant
/// `tau_C = R C`. (The loop resistance at the start, `R + 1 / G_BD0`, is not
/// the relevant one: it is the spot's, and the spot is about to fall away.)
///
/// - `tau_C < 1 / alpha`: the capacitor is drained before the spot reaches the
///   current limit, so the stored energy sets where growth stops
///   ([`GoverningLimit::StoredEnergy`]).
/// - `tau_C > 1 / alpha`: the capacitor holds its voltage while the spot
///   grows, the source is effectively ideal, and the series resistance (the
///   ceiling `V0 / R` of [`crate::growth::OhmicDivider::i_inf`]) governs
///   ([`GoverningLimit::CurrentLimit`]).
///
/// The threshold, a ratio of 1, is an order-of-magnitude statement of this
/// two-time-scale argument, not a fitted value. A ratio within a factor of a
/// few of 1 is a crossover: read the result from the transient. `alpha` is
/// the growth rate at the start of the run (for example
/// `trajectory.samples[0].alpha`). This is the model's own argument: no source
/// read gives it (`docs/literature/m5-compliance-trend.md`).
///
/// # Errors
///
/// [`GrowthError::NotPositive`] / [`GrowthError::NotFinite`] for `r_series`,
/// `c` or `alpha` that is not positive and finite. With `R = 0` there is no
/// current limit to compare with.
pub fn governing_limit(r_series: f64, c: f64, alpha: f64) -> Result<LimitComparison, GrowthError> {
    for (name, x) in [("R", r_series), ("C", c), ("alpha", alpha)] {
        if !x.is_finite() {
            return Err(GrowthError::NotFinite(name));
        }
        if x <= 0.0 {
            return Err(GrowthError::NotPositive(name));
        }
    }
    let tau_c = r_series * c;
    let tau_growth = 1.0 / alpha;
    let ratio = tau_c / tau_growth;
    Ok(LimitComparison {
        tau_c,
        tau_growth,
        ratio,
        governing: if ratio < 1.0 {
            GoverningLimit::StoredEnergy
        } else {
            GoverningLimit::CurrentLimit
        },
    })
}

#[cfg(test)]
mod ensemble_tests {
    use super::{quantile, summarise, EnsembleMember};
    use crate::growth::Regime;

    #[test]
    fn quantile_interpolates_type_7() {
        let x = [1.0, 2.0, 3.0, 4.0, 5.0];
        assert_eq!(quantile(&x, 0.0), Some(1.0));
        assert_eq!(quantile(&x, 0.5), Some(3.0));
        assert_eq!(quantile(&x, 1.0), Some(5.0));
        assert!((quantile(&x, 0.25).unwrap() - 2.0).abs() < 1e-15);
        assert!((quantile(&x, 0.1).unwrap() - 1.4).abs() < 1e-12);
        assert_eq!(quantile(&[], 0.5), None);
        assert_eq!(quantile(&x, 1.5), None);
    }

    #[test]
    fn regime_fractions_sum_to_one_without_spots() {
        let m = |regime| EnsembleMember { regime, spot: None };
        let s = summarise(
            &[m(Regime::Hard), m(Regime::StableSoft), m(Regime::Hard)],
            &[0.5],
        )
        .unwrap();
        assert_eq!(s.stopped, 0);
        assert!(s.resistance_quantiles.is_empty());
        assert!(s.median_member.is_none());
        let sum = s.fraction_soft + s.fraction_progressive + s.fraction_hard;
        assert!((sum - 1.0).abs() < 1e-15);
        assert!(summarise(&[], &[0.5]).is_err());
        assert!(summarise(&[m(Regime::Hard)], &[1.5]).is_err());
    }
}
