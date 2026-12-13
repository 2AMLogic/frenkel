//! The coupled capacitive discharge through a growing spot (issue #371): the
//! transient of [`discharge_with`] and [`discharge_spot_with`], stepped with
//! the RK4 of the growth law while the spot is the loop's load; its
//! continuation across a stress-segment boundary ([`continue_discharge_with`],
//! [`continue_discharge_spot_with`], issue #345); the solve for the spot
//! voltage behind a surviving barrier ([`discharge_spot_with`], issue #596);
//! one-way coupling of the transient Joule power into a spatial
//! [`HeatField`] ([`discharge_thermal`], [`discharge_thermal_with`],
//! [`discharge_spot_thermal_with`], [`continue_discharge_thermal_with`],
//! [`continue_discharge_spot_thermal_with`], issue #751); and the `R C alpha`
//! rule for which limit governs ([`governing_limit`]).
//!
//! This is a private submodule of [`super`]: every public item here is
//! re-exported there, so the public paths stay `crate::compliance::*`. The
//! model, what it assumes and its sources are in the parent module's docs
//! ("Capacitive discharge through a growing spot", "Continued stress across a
//! segment boundary", "Spatial transient heat coupling"). Design notes:
//! `docs/design/m5-thermal.md` section 4, "Capacitive discharge through a
//! growing spot"; `docs/design/m4-post-breakdown-barrier.md` section 8 (the
//! barrier transient); and `docs/design/m7-continued-stress.md`.
//!
//! No source read gives a magnitude for the final resistance against the
//! stored energy, so nothing here is calibrated to data: every result carries
//! the label [`MODEL_PREDICTION`], and the barrier transient
//! [`ANALYTIC_REGRESSION_ONLY`]. `docs/data-provenance.md` has the rows.

use core::fmt;

use super::{stop_index, StopCriterion};
use crate::conduction::post_breakdown::{BarrierTable, PathBarrierSpot, PostBreakdownError};
use crate::conduction::stack::{SOLVE_ABSOLUTE_FLOOR, SOLVE_MAX_ITER, SOLVE_RELATIVE_TOLERANCE};
use crate::growth::{GrowthError, GrowthLaw, SpotHeating, Trajectory, ValidityLimits};
use crate::numerics::{bisect_rel, RootError};
use crate::stress::capacitive::{CapacitiveError, CapacitiveSource};
use crate::thermal::field::{HeatField, HeatFieldError, ThermalBalance, ThermalTransient};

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
    /// The spatial heat field refused an input or a thermal step failed
    /// (issue #751).
    ThermalField(HeatFieldError),
}

impl fmt::Display for CoupledError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Growth(e) => write!(f, "{e}"),
            Self::Capacitive(e) => write!(f, "{e}"),
            Self::Barrier(e) => write!(f, "{e}"),
            Self::Continuation(e) => write!(f, "{e}"),
            Self::ThermalField(e) => write!(f, "{e}"),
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

impl From<HeatFieldError> for CoupledError {
    fn from(e: HeatFieldError) -> Self {
        Self::ThermalField(e)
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
/// [`discharge_with`]), and the defects a [`super::StackCircuit`] holds are its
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
    rate: R,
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
    Ok(discharge_core_states(
        start, source, rate, heating, barrier, g_p, dt, steps, limits,
    )?
    .0)
}

#[allow(clippy::too_many_arguments)]
fn discharge_core_states<R>(
    start: CoupledState,
    source: &CapacitiveSource,
    mut rate: R,
    heating: &SpotHeating,
    barrier: Option<&BarrierTable>,
    g_p: f64,
    dt: f64,
    steps: usize,
    limits: &ValidityLimits,
) -> Result<
    (
        CoupledDischarge,
        Vec<[f64; crate::stress::capacitive::N + 1]>,
    ),
    CoupledError,
>
where
    R: FnMut(f64, f64) -> Result<f64, GrowthError>,
{
    use crate::numerics::ode::{integrate_rk4_with_step_integrals, OdeError};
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
    // Voltage, current and conductance carry across steps. The last four
    // components integrate powers over a single interval, starting from zero.
    let mut y0 = [0.0; M];
    y0[0] = start.g_bd.ln();
    y0[1 + cap::V] = start.cap_voltage;
    y0[1 + cap::I] = start.inductor_current;
    let states = integrate_rk4_with_step_integrals(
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
        1 + cap::E_LOAD,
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
    let mut segment_energy = [0.0; 4];
    for (k, y) in states.iter().enumerate() {
        for (sum, de) in segment_energy.iter_mut().zip(&y[1 + cap::E_LOAD..]) {
            *sum += de;
        }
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
    let [delivered_energy, series_dissipation, supplied_energy, charge_dissipation] =
        segment_energy;
    let delivered = start.delivered + delivered_energy;
    let series = start.series + series_dissipation;
    let supplied = start.supplied + supplied_energy;
    let charge = start.charge + charge_dissipation;
    if ![delivered, series, supplied, charge]
        .iter()
        .all(|e| e.is_finite())
    {
        return Err(GrowthError::Ode(OdeError::NonFinite).into());
    }
    Ok((
        CoupledDischarge {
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
            delivered_energy,
            series_dissipation,
            supplied_energy,
            charge_dissipation,
            remaining_energy: 0.5 * c * v_end * v_end,
            inductor_energy: 0.5 * l * i_end * i_end,
            initial_energy: 0.5 * c * v0 * v0 + 0.5 * l * i0 * i0,
        },
        states,
    ))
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
    /// ([`stop_index`], the same criterion as [`super::final_spot`]); it is `None` if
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

/// Spatial heat-field coupling for a capacitive discharge transient
/// (issue #751).
///
/// # Source mapping and one-way coupling
///
/// Over each circuit interval `[t_k, t_k + dt]`, RK4 integrates the load
/// and series powers to obtain `dE_spot` and `dE_series` directly. The average
/// powers `P_spot = dE_spot / dt` and `P_series = dE_series / dt` are distributed
/// uniformly by volume onto `spot_cells` and `series_cells`.
/// Each cell `c` in a channel of `K` cells receives volumetric power density
/// `P / (K h^3)` (W/m^3), so summing `q_c h^3 dt` over the channel recovers
/// its RK4 energy increment identically. Distinct channels may overlap (their
/// densities add), while duplicate cells within one channel, out-of-range
/// indices, and [`crate::thermal::field::Cell::Sink`] cells are rejected.
///
/// The spot source channel uses the circuit's full electrical load energy
/// `E_load` (`V_spot * i_source`, matching
/// [`CoupledDischarge::delivered_energy`]). When parallel leakage `G_P > 0` is
/// present (`i_source = i_path + G_P V_spot`), `E_load` includes **both** the
/// breakdown path/barrier dissipation (`V_spot * i_path`) and the parallel
/// leakage dissipation across the spot node (`G_P V_spot^2`), so
/// `E_load + E_series` closes the circuit-to-grid Joule energy balance.
///
/// Coupling is strictly one-way from the circuit to [`HeatField`]: the
/// existing quasi-steady lumped spot temperature ([`SpotHeating::t_spot`],
/// driven by `f2 * |V_spot * i_path|`) continues to drive the growth law, so
/// the electrical trajectory is bit-identical to the uncoupled discharge.
#[derive(Debug, Clone, Copy)]
pub struct ThermalCoupling<'a> {
    /// The multi-material finite-volume heat grid.
    pub field: &'a HeatField,
    /// Initial temperature of every cell, K (length
    /// `field.grid().cell_count()`). Sink cells are pinned to their
    /// [`crate::thermal::field::Cell::Sink`] temperatures regardless of what
    /// `initial` holds there.
    pub initial: &'a [f64],
    /// Designated medium cells receiving the spot (load) Joule power
    /// `P_spot(t)`. Must be non-empty, in-bounds, distinct, and contain no
    /// sink cells.
    pub spot_cells: &'a [usize],
    /// Designated medium cells receiving the series-resistance Joule power
    /// `P_series(t)`. Must be in-bounds, distinct, and contain no sink cells;
    /// may be empty only when `source.r() == 0`.
    pub series_cells: &'a [usize],
    /// Cell sets whose maximum transient temperature `max_t T_region(t)` is
    /// tracked across the initial field and every accepted thermal step. Each
    /// region must be non-empty and in-bounds.
    pub regions: &'a [&'a [usize]],
}

impl<'a> ThermalCoupling<'a> {
    /// Starts the next segment on the same cell layout using the previous
    /// segment's final temperatures and their sub-step rounding remainders.
    /// The source and monitor regions come from this coupling. Pass the
    /// result to either thermal continuation function with `&previous.discharge.end`.
    #[must_use]
    pub fn resume_from(self, previous: &'a CoupledThermalDischarge) -> ThermalContinuation<'a> {
        ThermalContinuation {
            coupling: Self {
                initial: &previous.final_temperature,
                ..self
            },
            initial_remainder: Some(&previous.final_remainder),
        }
    }
}

/// Thermal inputs for a continuation segment. Pass `&coupling` for a new
/// temperature field or `coupling.resume_from(&previous)` for a restart that
/// preserves sub-step heat. Each segment reports its own peaks and balance.
#[derive(Debug, Clone, Copy)]
pub struct ThermalContinuation<'a> {
    coupling: ThermalCoupling<'a>,
    initial_remainder: Option<&'a [f64]>,
}

impl<'a> From<&ThermalCoupling<'a>> for ThermalContinuation<'a> {
    fn from(coupling: &ThermalCoupling<'a>) -> Self {
        Self {
            coupling: *coupling,
            initial_remainder: None,
        }
    }
}

/// The result of a capacitive discharge coupled one-way into a spatial
/// [`HeatField`] (issue #751).
#[derive(Debug, Clone, PartialEq)]
pub struct CoupledThermalDischarge {
    /// The electrical capacitive-discharge trajectory and energy account
    /// (bit-identical to the uncoupled discharge).
    pub discharge: CoupledDischarge,
    /// Final temperature of every cell after the last step, K (sink cells hold
    /// their [`crate::thermal::field::Cell::Sink`] temperatures). To retain
    /// sub-step heat across segments, use [`ThermalCoupling::resume_from`].
    pub final_temperature: Vec<f64>,
    final_remainder: Vec<f64>,
    /// Maximum cell temperature reached in each requested region across the
    /// initial field and every accepted thermal step, K, in the order of
    /// [`ThermalCoupling::regions`].
    pub region_peaks: Vec<f64>,
    /// Total Joule energy mapped into [`ThermalCoupling::spot_cells`], J
    /// (sum of per-step RK4 `E_load` increments; agrees with
    /// [`CoupledDischarge::delivered_energy`] to rounding).
    pub spot_energy: f64,
    /// Total Joule energy mapped into [`ThermalCoupling::series_cells`], J
    /// (sum of per-step RK4 `E_series` increments; agrees with
    /// [`CoupledDischarge::series_dissipation`] to rounding).
    pub series_energy: f64,
    /// Closed backward-Euler thermal energy balance of the spatial grid:
    /// deposited energy, medium stored-energy change `Delta U_grid`, and
    /// cumulative end-of-step sink heat flow.
    pub thermal_balance: ThermalBalance,
}

impl CoupledThermalDischarge {
    /// `(discharge.delivered_energy + discharge.series_dissipation) -
    /// (thermal_balance.stored_energy_change + thermal_balance.sink_energy)`,
    /// J: zero in exact arithmetic.
    #[must_use]
    pub fn thermal_energy_residual(&self) -> f64 {
        (self.discharge.delivered_energy + self.discharge.series_dissipation)
            - (self.thermal_balance.stored_energy_change + self.thermal_balance.sink_energy)
    }

    /// `|thermal_energy_residual| / discharge.initial_energy`, or `None` when
    /// `discharge.initial_energy == 0.0`.
    #[must_use]
    pub fn relative_thermal_energy_residual(&self) -> Option<f64> {
        if self.discharge.initial_energy == 0.0 {
            None
        } else {
            Some(self.thermal_energy_residual().abs() / self.discharge.initial_energy)
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn discharge_thermal_core<R>(
    start: CoupledState,
    source: &CapacitiveSource,
    rate: R,
    heating: &SpotHeating,
    barrier: Option<&BarrierTable>,
    g_p: f64,
    dt: f64,
    steps: usize,
    limits: &ValidityLimits,
    continuation: ThermalContinuation<'_>,
) -> Result<CoupledThermalDischarge, CoupledError>
where
    R: FnMut(f64, f64) -> Result<f64, GrowthError>,
{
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
    let thermal = continuation.coupling;
    if thermal.spot_cells.is_empty() {
        return Err(HeatFieldError::EmptyCellSet { name: "spot_cells" }.into());
    }
    if source.r().value() > 0.0 && thermal.series_cells.is_empty() {
        return Err(HeatFieldError::EmptyCellSet {
            name: "series_cells",
        }
        .into());
    }

    let mut transient = ThermalTransient::with_initial_remainder(
        thermal.field,
        thermal.initial,
        continuation.initial_remainder,
        &[thermal.spot_cells, thermal.series_cells],
        thermal.regions,
    )?;

    let (discharge, states) = discharge_core_states(
        start, source, rate, heating, barrier, g_p, dt, steps, limits,
    )?;

    for y in &states[1..] {
        transient.step_energies(dt, &[y[1 + cap::E_LOAD], y[1 + cap::E_SERIES]])?;
    }

    let thermal_balance = transient.balance();
    let spot_energy = transient.channel_energies()[0];
    let series_energy = transient.channel_energies()[1];
    let region_peaks = transient.region_peaks().to_vec();
    let (final_temperature, final_remainder) = transient.into_temperature_parts();
    Ok(CoupledThermalDischarge {
        discharge,
        final_temperature,
        final_remainder,
        region_peaks,
        spot_energy,
        series_energy,
        thermal_balance,
    })
}

/// [`discharge_with`] coupled one-way into a spatial [`HeatField`]
/// (issue #751).
///
/// Advances the coupled capacitive discharge through the exact same RK4 step
/// as [`discharge_with`], then advances [`ThermalTransient`] over each interval
/// using the per-step RK4 load and series energy increments divided by `dt`.
/// See [`ThermalCoupling`] for the volume-weighted source mapping, one-way
/// coupling contract, and parallel-leakage accounting.
///
/// # Errors
///
/// As [`discharge_with`], and [`CoupledError::ThermalField`] for invalid
/// source cells, regions, initial temperatures, or a failed thermal solve.
#[allow(clippy::too_many_arguments)]
pub fn discharge_thermal_with<R>(
    source: &CapacitiveSource,
    rate: R,
    heating: &SpotHeating,
    g_bd0: f64,
    dt: f64,
    steps: usize,
    limits: &ValidityLimits,
    thermal: &ThermalCoupling<'_>,
) -> Result<CoupledThermalDischarge, CoupledError>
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
    discharge_thermal_core(
        start,
        source,
        rate,
        heating,
        None,
        0.0,
        dt,
        steps,
        limits,
        thermal.into(),
    )
}

/// [`discharge`] coupled one-way into a spatial [`HeatField`] (issue #751).
///
/// # Errors
///
/// As [`discharge_thermal_with`].
#[allow(clippy::too_many_arguments)]
pub fn discharge_thermal(
    source: &CapacitiveSource,
    law: &GrowthLaw,
    heating: &SpotHeating,
    g_bd0: f64,
    dt: f64,
    steps: usize,
    limits: &ValidityLimits,
    thermal: &ThermalCoupling<'_>,
) -> Result<CoupledThermalDischarge, CoupledError> {
    discharge_thermal_with(
        source,
        |t, v| law.alpha(t, v),
        heating,
        g_bd0,
        dt,
        steps,
        limits,
        thermal,
    )
}

/// [`continue_discharge_with`] coupled one-way into a spatial [`HeatField`]
/// (issue #751).
///
/// Starts the circuit from `start`. Use `coupling.resume_from(&previous)` to
/// carry all stored heat across the boundary, or pass `&coupling` to supply
/// a new starting temperature field (for example, after external cooling).
///
/// # Errors
///
/// As [`continue_discharge_with`], and [`CoupledError::ThermalField`].
#[allow(clippy::too_many_arguments)]
pub fn continue_discharge_thermal_with<'a, R>(
    start: &CoupledState,
    source: &CapacitiveSource,
    rate: R,
    heating: &SpotHeating,
    dt: f64,
    steps: usize,
    limits: &ValidityLimits,
    thermal: impl Into<ThermalContinuation<'a>>,
) -> Result<CoupledThermalDischarge, CoupledError>
where
    R: FnMut(f64, f64) -> Result<f64, GrowthError>,
{
    check_continuation(start, source)?;
    discharge_thermal_core(
        *start,
        source,
        rate,
        heating,
        None,
        0.0,
        dt,
        steps,
        limits,
        thermal.into(),
    )
}

/// [`discharge_spot_with`] coupled one-way into a spatial [`HeatField`]
/// (issue #751).
///
/// The spot channel receives the full electrical load energy `E_load`
/// (`V_spot * i_source = V_spot * i_path + G_P V_spot^2`), which includes
/// parallel leakage dissipation across the spot node when `g_parallel > 0`
/// (see [`ThermalCoupling`]).
///
/// # Errors
///
/// As [`discharge_spot_with`], and [`CoupledError::ThermalField`].
#[allow(clippy::too_many_arguments)]
pub fn discharge_spot_thermal_with<R>(
    source: &CapacitiveSource,
    rate: R,
    heating: &SpotHeating,
    spot: &PathBarrierSpot,
    g_parallel: f64,
    dt: f64,
    steps: usize,
    limits: &ValidityLimits,
    thermal: &ThermalCoupling<'_>,
) -> Result<CoupledThermalDischarge, CoupledError>
where
    R: FnMut(f64, f64) -> Result<f64, GrowthError>,
{
    require_charged_source(source)?;
    let start = CoupledState::charged(1.0 / spot.r_path(), source.v0().value())?;
    discharge_thermal_core(
        start,
        source,
        rate,
        heating,
        spot.barrier(),
        g_parallel,
        dt,
        steps,
        limits,
        thermal.into(),
    )
}

/// [`continue_discharge_spot_with`] coupled one-way into a spatial
/// [`HeatField`] (issue #751).
/// Use [`ThermalCoupling::resume_from`] for a continuous thermal history as
/// in [`continue_discharge_thermal_with`].
///
/// # Errors
///
/// As [`continue_discharge_spot_with`], and [`CoupledError::ThermalField`].
#[allow(clippy::too_many_arguments)]
pub fn continue_discharge_spot_thermal_with<'a, R>(
    start: &CoupledState,
    source: &CapacitiveSource,
    rate: R,
    heating: &SpotHeating,
    spot: &PathBarrierSpot,
    g_parallel: f64,
    dt: f64,
    steps: usize,
    limits: &ValidityLimits,
    thermal: impl Into<ThermalContinuation<'a>>,
) -> Result<CoupledThermalDischarge, CoupledError>
where
    R: FnMut(f64, f64) -> Result<f64, GrowthError>,
{
    check_continuation(start, source)?;
    discharge_thermal_core(
        *start,
        source,
        rate,
        heating,
        spot.barrier(),
        g_parallel,
        dt,
        steps,
        limits,
        thermal.into(),
    )
}
