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
//!   [`crate::conduction::stack`], "Spot"). With the opt-in coupled contact
//!   of #857 ([`crate::conduction::stack::SpotModel::coupled`],
//!   `docs/design/m5-coupled-spot.md`) the
//!   QPC branch takes `g_spot` as its zero-bias conductance, so `1 / G_BD`
//!   is its slope at zero bias, but its chord resistance `V_spot / I_BD` at
//!   the stop is still below `1 / G_BD` by the contact's shape factor, and
//!   `is_ohmic` still says which form applies.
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
//! [`discharge`] steps a
//! [`CapacitiveSource`](crate::stress::capacitive::CapacitiveSource) and
//! `ln G_BD` together, with the spot as the loop's load; see
//! [`discharge_with`] for the model and what is assumed. [`governing_limit`]
//! compares `R C` with `1 / alpha`. Every result is labelled
//! [`MODEL_PREDICTION`].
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
//! ([`crate::thermal::field`]) never feeds back into this transient. Design
//! note: `docs/design/m7-continued-stress.md`.
//!
//! # Spatial transient heat coupling (issue #751)
//!
//! [`discharge_thermal`], [`discharge_thermal_with`],
//! [`discharge_spot_thermal_with`], [`continue_discharge_thermal_with`] and
//! [`continue_discharge_spot_thermal_with`] couple the circuit transient
//! **one-way** into a multi-material [`crate::thermal::field::HeatField`] via
//! [`ThermalCoupling`] and [`crate::thermal::field::ThermalTransient`]. Each
//! circuit step's RK4 load (`E_load`) and series (`E_series`) Joule-energy
//! increments are divided by `dt` and mapped uniformly by volume onto their
//! designated medium cell sets (`spot_cells` and `series_cells`), advancing
//! the backward-Euler heat solve alongside the discharge while
//! recording per-region peak temperatures (`region_peaks`) and the closed
//! backward-Euler thermal energy balance ([`CoupledThermalDischarge`]). The
//! quasi-steady lumped spot temperature continues to drive the growth law, so
//! the electrical trajectory is bit-identical to the uncoupled discharge. When
//! parallel leakage `G_P > 0` is present, `E_load` includes both the path/barrier
//! and parallel leakage dissipation across the spot node (`V_spot * i_source`).
//!
//! # Determinism
//!
//! This module draws no random numbers. [`StackIv::solve`] is bit-identical
//! on any thread count, and everything here is sequential, so equal inputs
//! give equal bits. An ensemble is thread-count independent when its members
//! come from [`crate::rng::run_samples`] (a per-run seed from the run index)
//! and are reduced in index order, as [`summarise`] does.

use core::fmt;

use crate::conduction::qpc::SpotBranch;
use crate::conduction::stack::{
    Drive, IvPoint, SeriesCircuit, Spot, StackError, StackIv, StackState,
};
use crate::growth::{CircuitState, GrowthError, Regime, Trajectory};

mod capacitive;

pub use capacitive::{
    continue_discharge_spot_thermal_with, continue_discharge_spot_with,
    continue_discharge_thermal_with, continue_discharge_with, discharge,
    discharge_spot_thermal_with, discharge_spot_with, discharge_thermal, discharge_thermal_with,
    discharge_with, governing_limit, ContinuationError, CoupledDischarge, CoupledError,
    CoupledReport, CoupledState, CoupledThermalDischarge, GoverningLimit, LimitComparison,
    ThermalContinuation, ThermalCoupling, ANALYTIC_REGRESSION_ONLY, MODEL_PREDICTION,
};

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
    /// Fraction of all members whose exposure was too short to assign a regime.
    pub fraction_unclassified: f64,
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
    summarise_outcomes(members.iter().map(|m| (Some(m.regime), m.spot)), levels)
}

/// Reduce regime observations and final spots independently. A run can have
/// a final resistance even when its exposure ends before the regime window.
pub(crate) fn summarise_outcomes(
    members: impl ExactSizeIterator<Item = (Option<Regime>, Option<FinalSpot>)>,
    levels: &[f64],
) -> Result<EnsembleSummary, GrowthError> {
    let n = members.len();
    if n == 0 {
        return Err(GrowthError::TrajectoryTooShort);
    }
    if levels.iter().any(|p| !(0.0..=1.0).contains(p)) {
        return Err(GrowthError::NotFinite("quantile level"));
    }
    let mut soft = 0usize;
    let mut progressive = 0usize;
    let mut hard = 0usize;
    let mut unclassified = 0usize;
    let mut ranked = Vec::new();
    for (i, (regime, spot)) in members.enumerate() {
        match regime {
            Some(Regime::StableSoft) => soft += 1,
            Some(Regime::Progressive) => progressive += 1,
            Some(Regime::Hard) => hard += 1,
            None => unclassified += 1,
        }
        if let Some(spot) = spot {
            ranked.push((spot.r_spot, i));
        }
    }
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
        fraction_soft: soft as f64 / n as f64,
        fraction_progressive: progressive as f64 / n as f64,
        fraction_hard: hard as f64 / n as f64,
        fraction_unclassified: unclassified as f64 / n as f64,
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

#[cfg(test)]
mod ensemble_tests {
    use super::{quantile, summarise, summarise_outcomes, EnsembleMember};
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
        assert_eq!(s.fraction_unclassified, 0.0);
        let sum = s.fraction_soft + s.fraction_progressive + s.fraction_hard;
        assert!((sum - 1.0).abs() < 1e-15);
        assert!(summarise(&[], &[0.5]).is_err());
        assert!(summarise(&[m(Regime::Hard)], &[1.5]).is_err());
    }

    #[test]
    fn unclassified_members_share_the_regime_fraction_denominator() {
        let outcomes = [(Some(Regime::Hard), None), (None, None)];
        let s = summarise_outcomes(outcomes.into_iter(), &[]).unwrap();
        assert_eq!(s.runs, 2);
        assert_eq!(s.fraction_hard, 0.5);
        assert_eq!(s.fraction_unclassified, 0.5);
        assert_eq!((s.fraction_progressive, s.fraction_soft), (0.0, 0.0));
    }
}
