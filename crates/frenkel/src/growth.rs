//! Progressive-breakdown growth law and the soft/progressive/hard regime rule.
//!
//! Implements section 4 of `docs/design/m5-thermal.md` (issue #12): the spot
//! conductance grows as `d ln G_BD / dt = alpha`, with
//!
//! `alpha(T, V_spot) = (q V_spot / (k_B T)) f1 D(T) / t_ox^2`,
//! `D(T) = D0 exp(-E_a / (k_B T))`.
//!
//! This is the rate of F. Palumbo, S. Lombardo and M. Eizenberg, J. Appl.
//! Phys. 115, 224101 (2014), doi:10.1063/1.4882116, Eqs. (3) and (6), adapted
//! in two ways that are the design note's and not the paper's: the voltage is
//! the voltage across the spot, `V_spot`, and the spot temperature comes from
//! the lumped model of [`crate::thermal`]. The exponential-in-time form of the
//! conductance is that of E. Miranda, D. Jiménez and J. Suñé, Appl. Phys.
//! Lett. 98, 253504 (2011) (their Eq. 1).
//!
//! **Typeset check of Eq. (3): done, no difference.** The form of `alpha` was
//! first reconstructed from a text extraction. It was then compared term by
//! term with the typeset equation in the open repository copy of the paper
//! (CONICET Digital, hdl:11336/35508, 8 pages): Eq. (3) reads
//! `dI_BD/dt = (q V / (k_B T)) (f1 / t_ox^2) D I_BD`, with `f1 = n_e lambda_e
//! sigma_e` and `D = D0 exp(-E_act / (k_B T))` in the text after Eq. (6). The
//! prefactor, the `1 / t_ox^2` and the `q V / (k_B T)` factor agree with
//! [`GrowthLaw::alpha`]. The paper's Table I lists only permittivity, thermal
//! conductivity, melting temperature, substrate and gate; the fit parameters
//! are in its text (`E_act` 0.3 to 0.7 eV, `D` of the order of `1e-13 cm^2/s`
//! at 1000 K, `f1` = 1, `f2` = 0.5 or 0.25), as quoted below, and no value of
//! `D0`, `E_a`, `f1` or `f2` is shipped as a default.
//!
//! # What is here
//!
//! - [`GrowthLaw`]: `alpha(T, V_spot)` and the sign factor `g` of the heating
//!   feedback.
//! - [`SpotHeating`]: `T_spot = T0 + f2 V_spot I_BD R_th`
//!   ([`crate::thermal::steady_temperature`]).
//! - [`GrowthLaw::simulate`] / [`simulate_with`]: deterministic time stepping
//!   of `ln G_BD` with the shared [`crate::numerics::ode`] stepper. The
//!   circuit comes in by closure (a [`CircuitState`] from `G_BD`); this module
//!   builds no divider or clamp solve of its own (decision #41). The
//!   [`OhmicDivider`] is the note's Eq. M, provided as an independent check.
//!   [`crate::compliance::StackCircuit`] is the adapter that supplies the
//!   closure from M4's [`crate::conduction::stack::StackIv`].
//! - [`classify`]: the one rule for stable soft, progressive and hard
//!   (decision #41). It reads only the integrated trajectory, never the
//!   applied voltage or M4's conduction branch.
//! - [`Flags`]: the validity flags, with caller-set [`ValidityLimits`].
//!
//! Everything is a pure function of its inputs: no random numbers, so equal
//! inputs give bit-identical output.

use core::fmt;

use crate::conduction::stack::StackError;
use crate::constants::{BOLTZMANN, ELEMENTARY_CHARGE};
use crate::numerics::ode::{integrate_rk4, OdeError};
use crate::parameter::{Parameter, UnitMismatch};
use crate::thermal::{self, steady_temperature, ThermalError};

/// Unit label required of `D0`.
pub const DIFFUSIVITY_UNIT: &str = "m^2/s";
/// Unit label required of `E_a` (joules, not eV).
pub const ENERGY_UNIT: &str = "J";
/// Unit label required of the dimensionless factors `f1` and `f2`.
pub const DIMENSIONLESS_UNIT: &str = "1";

/// Why a growth quantity could not be computed.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum GrowthError {
    /// The named input is NaN or infinite.
    NotFinite(&'static str),
    /// The named input must be strictly positive and is not.
    NotPositive(&'static str),
    /// The named input must not be negative and is.
    Negative(&'static str),
    /// A [`Parameter`] carries a different unit label from the one required.
    WrongUnit(UnitMismatch),
    /// The regime criteria are inconsistent (the name says which field).
    InvalidCriteria(&'static str),
    /// The trajectory does not reach the observation window.
    TrajectoryTooShort,
    /// An error from the thermal model.
    Thermal(ThermalError),
    /// An error from the time stepper.
    Ode(OdeError),
    /// An error from M4's stack circuit ([`crate::conduction::stack`]),
    /// raised when that circuit supplies the [`CircuitState`] (for example
    /// through [`crate::compliance::StackCircuit`]).
    Circuit(StackError),
}

impl fmt::Display for GrowthError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NotFinite(n) => write!(f, "{n} must be finite"),
            Self::NotPositive(n) => write!(f, "{n} must be positive"),
            Self::Negative(n) => write!(f, "{n} must not be negative"),
            Self::WrongUnit(e) => fmt::Display::fmt(&e, f),
            Self::InvalidCriteria(n) => write!(f, "invalid regime criterion: {n}"),
            Self::TrajectoryTooShort => {
                f.write_str("trajectory ends before the observation window")
            }
            Self::Thermal(e) => write!(f, "thermal model: {e}"),
            Self::Ode(e) => write!(f, "time stepper: {e}"),
            Self::Circuit(e) => write!(f, "stack circuit: {e}"),
        }
    }
}

impl std::error::Error for GrowthError {}

impl From<UnitMismatch> for GrowthError {
    fn from(e: UnitMismatch) -> Self {
        Self::WrongUnit(e)
    }
}

impl From<ThermalError> for GrowthError {
    fn from(e: ThermalError) -> Self {
        Self::Thermal(e)
    }
}

impl From<OdeError> for GrowthError {
    fn from(e: OdeError) -> Self {
        Self::Ode(e)
    }
}

impl From<StackError> for GrowthError {
    fn from(e: StackError) -> Self {
        Self::Circuit(e)
    }
}

/// Map a shared input-check failure from [`crate::thermal`] onto the
/// same-named [`GrowthError`] variant, so the finite / positive /
/// non-negative predicates have one definition.
fn from_input_check(e: ThermalError) -> GrowthError {
    match e {
        ThermalError::NotFinite(n) => GrowthError::NotFinite(n),
        ThermalError::NotPositive(n) => GrowthError::NotPositive(n),
        ThermalError::Negative(n) => GrowthError::Negative(n),
        other => GrowthError::Thermal(other),
    }
}

fn positive(name: &'static str, x: f64) -> Result<f64, GrowthError> {
    thermal::positive(name, x).map_err(from_input_check)
}

fn non_negative(name: &'static str, x: f64) -> Result<f64, GrowthError> {
    thermal::non_negative(name, x).map_err(from_input_check)
}

/// The growth law `d ln G_BD / dt = alpha(T, V_spot)`.
///
/// `D0`, `E_a` and `f1` are [`Parameter`]s with a source; none has a default.
/// Palumbo et al. 2014 report `E_a` of 0.3 to 0.7 eV and `D` of about
/// `1e-13 cm^2/s` at 1000 K at order-of-magnitude accuracy only.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct GrowthLaw {
    d0: Parameter,
    e_a: Parameter,
    f1: Parameter,
    t_ox: f64,
}

impl GrowthLaw {
    /// Builds the law from `D0` (m^2/s), `E_a` (J), `f1` (1) and the film
    /// thickness `t_ox` (m).
    ///
    /// # Errors
    ///
    /// [`GrowthError::WrongUnit`] for a wrong unit label;
    /// [`GrowthError::NotPositive`] or [`GrowthError::NotFinite`] for a
    /// `D0`, `f1` or `t_ox` that is not positive and finite, or an `E_a`
    /// that is negative or not finite.
    pub fn new(
        d0: Parameter,
        e_a: Parameter,
        f1: Parameter,
        t_ox: f64,
    ) -> Result<Self, GrowthError> {
        positive("D0", d0.expect_unit("D0", DIFFUSIVITY_UNIT)?)?;
        non_negative("E_a", e_a.expect_unit("E_a", ENERGY_UNIT)?)?;
        positive("f1", f1.expect_unit("f1", DIMENSIONLESS_UNIT)?)?;
        positive("t_ox", t_ox)?;
        Ok(Self { d0, e_a, f1, t_ox })
    }

    /// The parameters, for provenance reporting.
    #[must_use]
    pub const fn parameters(&self) -> [Parameter; 3] {
        [self.d0, self.e_a, self.f1]
    }

    /// Diffusivity `D(T) = D0 exp(-E_a / (k_B T))`, m^2/s.
    ///
    /// # Errors
    ///
    /// [`GrowthError::NotPositive`] or [`GrowthError::NotFinite`] for a `t`
    /// that is not positive and finite.
    pub fn diffusivity(&self, t: f64) -> Result<f64, GrowthError> {
        positive("T", t)?;
        Ok(self.d0.value() * (-self.e_a.value() / (BOLTZMANN.value() * t)).exp())
    }

    /// The rate `alpha(T, V_spot)`, 1/s.
    ///
    /// Zero when `v_spot` is zero (no power, no growth).
    ///
    /// # Errors
    ///
    /// As [`GrowthLaw::diffusivity`] for `t`; [`GrowthError::Negative`] for a
    /// negative `v_spot`.
    pub fn alpha(&self, t: f64, v_spot: f64) -> Result<f64, GrowthError> {
        non_negative("V_spot", v_spot)?;
        let d = self.diffusivity(t)?;
        let kt = BOLTZMANN.value() * t;
        Ok(ELEMENTARY_CHARGE.value() * v_spot / kt * self.f1.value() * d / (self.t_ox * self.t_ox))
    }

    /// The heating-feedback exponent `g_ln = d ln alpha / d ln I_BD` at fixed
    /// `V_spot`, with `T = T0 + R_th f2 V_spot I_BD`:
    /// `(T - T0)(E_a / (k_B T^2) - 1 / T)`.
    ///
    /// Positive whenever `E_a > k_B T` (design note section 4). It is the
    /// sign that makes `d alpha / dt = g alpha^2` a runaway.
    ///
    /// # Errors
    ///
    /// [`GrowthError::NotPositive`] / [`GrowthError::NotFinite`] for `t` or
    /// `t0`; [`GrowthError::Negative`] if `t < t0`.
    pub fn feedback_exponent(&self, t: f64, t0: f64) -> Result<f64, GrowthError> {
        positive("T", t)?;
        positive("T0", t0)?;
        if t < t0 {
            return Err(GrowthError::Negative("T - T0"));
        }
        let kb = BOLTZMANN.value();
        Ok((t - t0) * (self.e_a.value() / (kb * t * t) - 1.0 / t))
    }

    /// Steps `ln G_BD` with [`simulate_with`], using this law's `alpha`.
    ///
    /// # Errors
    ///
    /// As [`simulate_with`].
    pub fn simulate<C>(
        &self,
        heating: &SpotHeating,
        circuit: C,
        g_bd0: f64,
        dt: f64,
        steps: usize,
        limits: &ValidityLimits,
    ) -> Result<Trajectory, GrowthError>
    where
        C: FnMut(f64) -> Result<CircuitState, GrowthError>,
    {
        simulate_with(
            |t, v| self.alpha(t, v),
            heating,
            circuit,
            g_bd0,
            dt,
            steps,
            limits,
        )
    }
}

/// Lumped heating of the spot: `T_spot = T0 + f2 V_spot I_BD R_th`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SpotHeating {
    t0: f64,
    r_th: f64,
    f2: Parameter,
}

impl SpotHeating {
    /// Builds the heating model from the ambient `t0` (K), the thermal
    /// resistance `r_th` (K/W, for example from [`crate::thermal`]) and the
    /// heat fraction `f2` (unit `"1"`, in `(0, 1]`).
    ///
    /// # Errors
    ///
    /// [`GrowthError::NotPositive`] / [`GrowthError::NotFinite`] for `t0`,
    /// `r_th` or `f2` out of range; [`GrowthError::WrongUnit`] for `f2`.
    pub fn new(t0: f64, r_th: f64, f2: Parameter) -> Result<Self, GrowthError> {
        positive("T0", t0)?;
        positive("r_th", r_th)?;
        let v = positive("f2", f2.expect_unit("f2", DIMENSIONLESS_UNIT)?)?;
        if v > 1.0 {
            return Err(GrowthError::InvalidCriteria("f2 above 1"));
        }
        Ok(Self { t0, r_th, f2 })
    }

    /// The heat fraction parameter, for provenance reporting.
    #[must_use]
    pub const fn f2(&self) -> Parameter {
        self.f2
    }

    /// Ambient temperature `T0`, K.
    #[must_use]
    pub const fn t0(&self) -> f64 {
        self.t0
    }

    /// Spot temperature for the given spot voltage (V) and current (A), K.
    ///
    /// # Errors
    ///
    /// [`GrowthError::Thermal`] for a negative or non-finite power.
    pub fn t_spot(&self, v_spot: f64, i_bd: f64) -> Result<f64, GrowthError> {
        let power = self.f2.value() * v_spot * i_bd;
        Ok(steady_temperature(self.t0, power, self.r_th)?)
    }
}

/// What the circuit reports for a given spot conductance.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CircuitState {
    /// Spot current `I_BD`, A.
    pub i_bd: f64,
    /// Voltage across the spot, `V_spot = V - I / G_S`, V.
    pub v_spot: f64,
    /// Spot radius `a`, m, if the circuit knows it (for the `a` against
    /// `t_ox` flag).
    pub spot_radius: Option<f64>,
}

/// The ohmic series/parallel divider of design note Eq. M.
///
/// Spot and parallel conductances `G_BD + G_P` in series with `G_S`, driven at
/// `V`. This is the note's derivation from the circuit of Miranda et al.
/// 2011 (their Fig. 1), kept as an independent check of the circuit that M4
/// supplies. It is not the implementation of the circuit.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct OhmicDivider {
    v: f64,
    g_s: f64,
    g_p: f64,
}

impl OhmicDivider {
    /// Builds the divider for applied voltage `v` (V, not negative), series
    /// conductance `g_s` (S, positive) and parallel conductance `g_p` (S, not
    /// negative).
    ///
    /// # Errors
    ///
    /// [`GrowthError::NotPositive`] for a `g_s` that is not positive;
    /// [`GrowthError::Negative`] for a negative `v` or `g_p`;
    /// [`GrowthError::NotFinite`] for any NaN or infinity.
    pub fn new(v: f64, g_s: f64, g_p: f64) -> Result<Self, GrowthError> {
        non_negative("V", v)?;
        positive("G_S", g_s)?;
        non_negative("G_P", g_p)?;
        Ok(Self { v, g_s, g_p })
    }

    /// The ceiling `I_inf = G_S V`, A.
    #[must_use]
    pub fn i_inf(&self) -> f64 {
        self.g_s * self.v
    }

    /// Total current, Eq. M: `I = I_inf / (1 + G_S / (G_BD + G_P))`, A.
    ///
    /// # Errors
    ///
    /// [`GrowthError::NotPositive`] / [`GrowthError::NotFinite`] if `g_bd` is
    /// not positive and finite.
    pub fn total_current(&self, g_bd: f64) -> Result<f64, GrowthError> {
        positive("G_BD", g_bd)?;
        Ok(self.i_inf() / (1.0 + self.g_s / (g_bd + self.g_p)))
    }

    /// The circuit state at spot conductance `g_bd`:
    /// `V_spot = G_S V / (G_S + G_BD + G_P)`, `I_BD = G_BD V_spot`.
    ///
    /// # Errors
    ///
    /// As [`OhmicDivider::total_current`].
    pub fn state(&self, g_bd: f64) -> Result<CircuitState, GrowthError> {
        positive("G_BD", g_bd)?;
        let v_spot = self.g_s * self.v / (self.g_s + g_bd + self.g_p);
        Ok(CircuitState {
            i_bd: g_bd * v_spot,
            v_spot,
            spot_radius: None,
        })
    }
}

/// Caller-set limits of the model's validity (design note section 4).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ValidityLimits {
    /// Spot temperature at and above which the model is flagged, K (near the
    /// melting point of the film).
    pub t_warn: f64,
    /// Spot current at and above which the model is flagged, A (the runaway
    /// level; 1 to 10 uA in the metal-gate stacks of Palumbo et al. 2014).
    pub i_runaway: f64,
    /// Spot radius `a` at and above which the model is flagged, m (a
    /// fraction of `t_ox` chosen by the caller). Only checked when the
    /// circuit reports a radius.
    pub max_radius: f64,
}

impl ValidityLimits {
    /// Builds the limits; each must be positive and finite.
    ///
    /// # Errors
    ///
    /// [`GrowthError::NotPositive`] / [`GrowthError::NotFinite`].
    pub fn new(t_warn: f64, i_runaway: f64, max_radius: f64) -> Result<Self, GrowthError> {
        positive("t_warn", t_warn)?;
        positive("i_runaway", i_runaway)?;
        positive("max_radius", max_radius)?;
        Ok(Self {
            t_warn,
            i_runaway,
            max_radius,
        })
    }
}

/// Validity flags on one state. A set flag means the law is being used
/// outside its published range; the state is still reported.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct Flags {
    /// `T_spot` has reached the caller's melting warning level.
    pub near_melting: bool,
    /// `I_BD` has reached the caller's runaway level.
    pub over_runaway: bool,
    /// The spot radius has reached the caller's fraction of `t_ox`.
    pub radius_near_t_ox: bool,
}

impl Flags {
    /// True if any flag is set.
    #[must_use]
    pub const fn any(&self) -> bool {
        self.near_melting || self.over_runaway || self.radius_near_t_ox
    }
}

/// One point of a growth trajectory.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Sample {
    /// Time, s.
    pub t: f64,
    /// Spot conductance `G_BD`, S.
    pub g_bd: f64,
    /// Spot current, A.
    pub i_bd: f64,
    /// Voltage across the spot, V.
    pub v_spot: f64,
    /// Spot temperature, K.
    pub t_spot: f64,
    /// Growth rate `alpha`, 1/s.
    pub alpha: f64,
    /// Validity flags at this state.
    pub flags: Flags,
}

/// A growth trajectory: samples at `t = k * dt`, `k = 0..=steps`.
#[derive(Debug, Clone, PartialEq)]
pub struct Trajectory {
    /// The samples, in time order.
    pub samples: Vec<Sample>,
}

/// Steps `ln G_BD` from `g_bd0` for `steps` steps of `dt`.
///
/// `rate(T_spot, V_spot)` gives `alpha` (use [`GrowthLaw::alpha`], or a
/// constant for a check against Eq. M). `circuit(G_BD)` gives the spot current
/// and voltage. The step is the explicit RK4 of [`crate::numerics::ode`]; the
/// caller keeps `dt * alpha` well below 1.
///
/// # Errors
///
/// [`GrowthError::NotPositive`] / [`GrowthError::NotFinite`] for a `g_bd0` or
/// `dt` that is not positive and finite; whatever `rate` or `circuit` return;
/// [`GrowthError::Ode`] if the state becomes non-finite.
pub fn simulate_with<R, C>(
    mut rate: R,
    heating: &SpotHeating,
    mut circuit: C,
    g_bd0: f64,
    dt: f64,
    steps: usize,
    limits: &ValidityLimits,
) -> Result<Trajectory, GrowthError>
where
    R: FnMut(f64, f64) -> Result<f64, GrowthError>,
    C: FnMut(f64) -> Result<CircuitState, GrowthError>,
{
    positive("G_BD0", g_bd0)?;
    positive("dt", dt)?;

    let mut eval = |ln_g: f64| -> Result<(CircuitState, f64, f64), GrowthError> {
        let g = ln_g.exp();
        if !g.is_finite() {
            return Err(GrowthError::Ode(OdeError::NonFinite));
        }
        let st = circuit(g)?;
        let t_spot = heating.t_spot(st.v_spot, st.i_bd)?;
        let alpha = rate(t_spot, st.v_spot)?;
        Ok((st, t_spot, alpha))
    };

    let mut first_error: Option<GrowthError> = None;
    let states = integrate_rk4(
        |_, y: &[f64; 1]| match eval(y[0]) {
            Ok((_, _, alpha)) => [alpha],
            Err(e) => {
                first_error.get_or_insert(e);
                [f64::NAN]
            }
        },
        0.0,
        [g_bd0.ln()],
        dt,
        steps,
    );
    let states = match states {
        Ok(s) => s,
        Err(e) => return Err(first_error.unwrap_or(GrowthError::Ode(e))),
    };

    let mut samples = Vec::with_capacity(states.len());
    for (k, y) in states.iter().enumerate() {
        let (st, t_spot, alpha) = eval(y[0])?;
        let flags = Flags {
            near_melting: t_spot >= limits.t_warn,
            over_runaway: st.i_bd >= limits.i_runaway,
            radius_near_t_ox: st.spot_radius.is_some_and(|a| a >= limits.max_radius),
        };
        samples.push(Sample {
            t: (k as f64) * dt,
            g_bd: y[0].exp(),
            i_bd: st.i_bd,
            v_spot: st.v_spot,
            t_spot,
            alpha,
            flags,
        });
    }
    Ok(Trajectory { samples })
}

/// The three outcomes of the one regime rule (decision #41).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Regime {
    /// Growth stalls before the failure current is reached.
    StableSoft,
    /// Growth continues over the window; failure, if reached, is late in it.
    Progressive,
    /// The failure current is reached early in the window.
    Hard,
}

/// Caller-set criteria for [`classify`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RegimeCriteria {
    /// Failure current `I_fail`, A (application dependent; Suñé and Wu 2005).
    pub i_fail: f64,
    /// Observation window `t_obs`, s.
    pub t_obs: f64,
    /// Failure before `hard_fraction * t_obs` is hard. In `(0, 1)`.
    pub hard_fraction: f64,
    /// Growth is stalled if `alpha * t_obs` at the end of the window is below
    /// this.
    pub stall_eps: f64,
}

/// Outcome of [`classify`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Classification {
    /// The regime.
    pub regime: Regime,
    /// Time at which `I_BD` first reaches `I_fail` within the window, s, by
    /// linear interpolation between samples. `None` if it does not.
    pub t_fail: Option<f64>,
}

/// Sorts a trajectory into stable soft, progressive or hard.
///
/// The one rule: find the time `t_fail` for `I_BD` to reach `I_fail` within
/// `t_obs`. If it does so before `hard_fraction * t_obs` the outcome is
/// [`Regime::Hard`]; if later in the window, [`Regime::Progressive`]. If it
/// never does, growth that has stalled (`alpha * t_obs < stall_eps` at the
/// end of the window) is [`Regime::StableSoft`] and growth still under way is
/// [`Regime::Progressive`]. No applied voltage and no conductance threshold
/// is read.
///
/// # Errors
///
/// [`GrowthError::InvalidCriteria`] for criteria out of range;
/// [`GrowthError::TrajectoryTooShort`] if the last sample is before `t_obs`
/// or there are no samples.
pub fn classify(traj: &Trajectory, c: &RegimeCriteria) -> Result<Classification, GrowthError> {
    positive("i_fail", c.i_fail)?;
    positive("t_obs", c.t_obs)?;
    non_negative("stall_eps", c.stall_eps)?;
    if !(c.hard_fraction.is_finite() && c.hard_fraction > 0.0 && c.hard_fraction < 1.0) {
        return Err(GrowthError::InvalidCriteria("hard_fraction"));
    }
    let s = &traj.samples;
    match s.last() {
        Some(last) if last.t >= c.t_obs => {}
        _ => return Err(GrowthError::TrajectoryTooShort),
    }

    let mut t_fail = None;
    if s[0].i_bd >= c.i_fail {
        t_fail = Some(s[0].t);
    } else {
        for w in s.windows(2) {
            if w[1].i_bd >= c.i_fail {
                let f = (c.i_fail - w[0].i_bd) / (w[1].i_bd - w[0].i_bd);
                t_fail = Some(w[0].t + f * (w[1].t - w[0].t));
                break;
            }
        }
    }
    let t_fail = t_fail.filter(|&t| t <= c.t_obs);

    let regime = match t_fail {
        Some(t) if t < c.hard_fraction * c.t_obs => Regime::Hard,
        Some(_) => Regime::Progressive,
        None => {
            let end = s.iter().rev().find(|x| x.t <= c.t_obs).unwrap_or(&s[0]);
            if end.alpha * c.t_obs < c.stall_eps {
                Regime::StableSoft
            } else {
                Regime::Progressive
            }
        }
    };
    Ok(Classification { regime, t_fail })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::parameter::Source;

    const EV: f64 = 1.602_176_634e-19;
    const KB: f64 = 1.380_649e-23;
    const QE: f64 = 1.602_176_634e-19;

    // Test inputs only, all `assumed`: order-of-magnitude values in the
    // ranges Palumbo et al. 2014 report (E_a 0.3 to 0.7 eV, D about
    // 1e-13 cm^2/s = 1e-17 m^2/s at 1000 K). Never library defaults.
    fn law(e_a_ev: f64) -> GrowthLaw {
        let d0 = 1e-17 * (e_a_ev * EV / (KB * 1000.0)).exp();
        GrowthLaw::new(
            Parameter::new(d0, DIFFUSIVITY_UNIT, Source::Assumed, None),
            Parameter::new(e_a_ev * EV, ENERGY_UNIT, Source::Assumed, None),
            Parameter::new(1.0, DIMENSIONLESS_UNIT, Source::Assumed, None),
            2e-9,
        )
        .unwrap()
    }

    fn heating(r_th: f64) -> SpotHeating {
        SpotHeating::new(
            300.0,
            r_th,
            Parameter::new(0.5, DIMENSIONLESS_UNIT, Source::Assumed, None),
        )
        .unwrap()
    }

    fn limits() -> ValidityLimits {
        ValidityLimits::new(1500.0, 1e-5, 1e-9).unwrap()
    }

    fn run(v: f64, steps: usize) -> Trajectory {
        let div = OhmicDivider::new(v, 1e-5, 0.0).unwrap();
        law(0.5)
            .simulate(
                &heating(2e8),
                |g| div.state(g),
                1e-7,
                1e-2,
                steps,
                &limits(),
            )
            .unwrap()
    }

    fn constant_rate_run(alpha: f64, g_p: f64) -> (OhmicDivider, Trajectory) {
        let div = OhmicDivider::new(1.0, 1e-3, g_p).unwrap();
        let tr = simulate_with(
            |_, _| Ok(alpha),
            &heating(1e6),
            |g| div.state(g),
            1e-6,
            1e-2,
            2000,
            &limits(),
        )
        .unwrap();
        (div, tr)
    }

    #[test]
    fn alpha_matches_the_formula() {
        let l = law(0.5);
        let (t, v) = (1000.0, 1.0);
        let d = 1e-17; // fixed by the construction of `law` at 1000 K
        let expect = QE * v / (KB * t) * d / (2e-9 * 2e-9);
        let got = l.alpha(t, v).unwrap();
        assert!((got / expect - 1.0).abs() < 1e-12, "{got} vs {expect}");
        assert!((l.diffusivity(t).unwrap() / d - 1.0).abs() < 1e-12);
        // Order of magnitude of the paper's regime: tens per second.
        assert!(got > 1.0 && got < 1e3);
    }

    #[test]
    fn no_power_no_growth() {
        let l = law(0.5);
        assert_eq!(l.alpha(500.0, 0.0).unwrap(), 0.0);
        let div = OhmicDivider::new(0.0, 1e-5, 0.0).unwrap();
        let tr = l
            .simulate(&heating(2e8), |g| div.state(g), 1e-7, 1e-2, 500, &limits())
            .unwrap();
        for s in &tr.samples {
            assert_eq!(s.g_bd.to_bits(), tr.samples[0].g_bd.to_bits());
            assert_eq!(s.t_spot, 300.0);
        }
    }

    #[test]
    fn constant_alpha_reproduces_eq_m() {
        for g_p in [0.0, 2e-7] {
            let (div, tr) = constant_rate_run(1.0, g_p);
            for s in &tr.samples {
                let g_exact = 1e-6 * s.t.exp();
                assert!((s.g_bd / g_exact - 1.0).abs() < 1e-12);
                let total = s.i_bd + s.v_spot * g_p;
                let eq_m = div.total_current(g_exact).unwrap();
                assert!(
                    (total / eq_m - 1.0).abs() < 1e-9,
                    "t={} {total} {eq_m}",
                    s.t
                );
                // V_spot = V - I / G_S.
                assert!((s.v_spot - (1.0 - total / 1e-3)).abs() < 1e-9);
            }
            let last = tr.samples.last().unwrap();
            assert!((last.i_bd + last.v_spot * g_p) / div.i_inf() > 0.999);
        }
    }

    #[test]
    fn spot_power_rises_to_a_maximum_then_falls_to_zero() {
        let (_, tr) = constant_rate_run(1.0, 0.0);
        let p: Vec<f64> = tr.samples.iter().map(|s| s.v_spot * s.i_bd).collect();
        let (k, &pmax) = p
            .iter()
            .enumerate()
            .max_by(|a, b| a.1.partial_cmp(b.1).unwrap())
            .unwrap();
        assert!(k > 0 && k < p.len() - 1, "maximum at the end, k={k}");
        assert!(p[0] < 0.1 * pmax);
        assert!(p.last().unwrap() < &(1e-3 * pmax));
        assert!(p[k..].windows(2).all(|w| w[1] <= w[0]));
        // Maximum of V_spot I_BD for the divider is at G_BD = G_S.
        assert!((tr.samples[k].g_bd / 1e-3 - 1.0).abs() < 0.05);
    }

    #[test]
    fn feedback_exponent_matches_a_finite_difference() {
        let (t0, r_th, f2, v) = (300.0, 2e8, 0.5, 2.0);
        for e_ev in [0.3, 0.5, 0.7] {
            let l = law(e_ev);
            let ln_alpha = |ln_i: f64| {
                let t = t0 + r_th * f2 * v * ln_i.exp();
                l.alpha(t, v).unwrap().ln()
            };
            for i in [1e-7_f64, 1e-6, 1e-5] {
                let x = i.ln();
                let h = 1e-5;
                let fd = (ln_alpha(x + h) - ln_alpha(x - h)) / (2.0 * h);
                let t = t0 + r_th * f2 * v * i;
                let g = l.feedback_exponent(t, t0).unwrap();
                assert!(g > 0.0);
                assert!(
                    (fd - g).abs() <= 1e-6 * g.abs().max(1.0),
                    "{e_ev} {i}: {fd} vs {g}"
                );
            }
        }
        // E_a below k_B T flips the sign.
        let weak = law(0.01);
        assert!(weak.feedback_exponent(500.0, 300.0).unwrap() < 0.0);
        assert_eq!(law(0.5).feedback_exponent(300.0, 300.0).unwrap(), 0.0);
    }

    fn traj(points: &[(f64, f64, f64)]) -> Trajectory {
        Trajectory {
            samples: points
                .iter()
                .map(|&(t, i_bd, alpha)| Sample {
                    t,
                    g_bd: 1.0,
                    i_bd,
                    v_spot: 1.0,
                    t_spot: 300.0,
                    alpha,
                    flags: Flags::default(),
                })
                .collect(),
        }
    }

    fn criteria() -> RegimeCriteria {
        RegimeCriteria {
            i_fail: 1e-5,
            t_obs: 100.0,
            hard_fraction: 0.1,
            stall_eps: 0.01,
        }
    }

    #[test]
    fn classifier_separates_the_three_regimes() {
        // Stable soft: current creeps up and growth has stalled.
        let soft = traj(&[
            (0.0, 1e-7, 1e-4),
            (50.0, 1.1e-7, 1e-5),
            (100.0, 1.1e-7, 1e-6),
        ]);
        let c = classify(&soft, &criteria()).unwrap();
        assert_eq!((c.regime, c.t_fail), (Regime::StableSoft, None));

        // Progressive: still growing at the end, below I_fail.
        let prog = traj(&[(0.0, 1e-7, 0.05), (50.0, 1e-6, 0.05), (100.0, 5e-6, 0.05)]);
        let c = classify(&prog, &criteria()).unwrap();
        assert_eq!((c.regime, c.t_fail), (Regime::Progressive, None));

        // Progressive, failing late in the window (interpolated crossing).
        let late = traj(&[(0.0, 1e-7, 0.05), (50.0, 5e-6, 0.05), (100.0, 1.5e-5, 0.05)]);
        let c = classify(&late, &criteria()).unwrap();
        assert_eq!(c.regime, Regime::Progressive);
        assert!((c.t_fail.unwrap() - 75.0).abs() < 1e-12);

        // Hard: fails within the first tenth of the window.
        let hard = traj(&[(0.0, 1e-7, 1.0), (5.0, 2e-5, 1.0), (100.0, 3e-5, 0.0)]);
        let c = classify(&hard, &criteria()).unwrap();
        assert_eq!(c.regime, Regime::Hard);
        assert!(c.t_fail.unwrap() < 5.0);
    }

    #[test]
    fn classifier_ignores_failure_after_the_window() {
        let t = traj(&[(0.0, 1e-7, 0.05), (100.0, 5e-6, 0.05), (200.0, 5e-5, 0.05)]);
        let c = classify(&t, &criteria()).unwrap();
        assert_eq!((c.regime, c.t_fail), (Regime::Progressive, None));
    }

    #[test]
    fn residual_time_to_failure_grows_as_stress_voltage_falls() {
        let mut prev = 0.0;
        let mut regimes = Vec::new();
        for v in [4.0, 3.5, 3.0, 2.5] {
            let c = classify(&run(v, 10_000), &criteria()).unwrap();
            let t_fail = c.t_fail.expect("reaches I_fail inside the window");
            assert!(t_fail > prev, "V={v}: {t_fail} not above {prev}");
            prev = t_fail;
            regimes.push(c.regime);
        }
        // One rule covers the range: hard at the top, progressive below.
        assert_eq!(regimes[0], Regime::Hard);
        assert_eq!(regimes[3], Regime::Progressive);
    }

    #[test]
    fn low_voltage_stays_soft_with_the_same_rule() {
        // Stalled: less than 10% further growth over the window.
        let stall = RegimeCriteria {
            stall_eps: 0.1,
            ..criteria()
        };
        let c = classify(&run(1.0, 10_000), &stall).unwrap();
        assert_eq!(c.regime, Regime::StableSoft);
        assert_eq!(c.t_fail, None);
    }

    #[test]
    fn classifier_rejects_bad_criteria_and_short_trajectories() {
        let t = traj(&[(0.0, 1e-7, 0.0), (10.0, 1e-7, 0.0)]);
        assert_eq!(
            classify(&t, &criteria()),
            Err(GrowthError::TrajectoryTooShort)
        );
        let long = traj(&[(0.0, 1e-7, 0.0), (100.0, 1e-7, 0.0)]);
        for bad in [
            RegimeCriteria {
                hard_fraction: 1.0,
                ..criteria()
            },
            RegimeCriteria {
                hard_fraction: 0.0,
                ..criteria()
            },
        ] {
            assert_eq!(
                classify(&long, &bad),
                Err(GrowthError::InvalidCriteria("hard_fraction"))
            );
        }
        assert!(classify(
            &long,
            &RegimeCriteria {
                i_fail: 0.0,
                ..criteria()
            }
        )
        .is_err());
        assert!(classify(
            &long,
            &RegimeCriteria {
                t_obs: -1.0,
                ..criteria()
            }
        )
        .is_err());
    }

    #[test]
    fn flags_fire_at_the_caller_set_limits() {
        let tr = run(4.0, 1000);
        let first = tr.samples[0];
        let last = tr.samples.last().unwrap();
        assert!(!first.flags.any());
        // After the runaway: current above 1e-5 A and T above 500 K at the peak.
        assert!(last.flags.over_runaway);
        let tight = ValidityLimits::new(500.0, 1.0, 1.0).unwrap();
        let div = OhmicDivider::new(4.0, 1e-5, 0.0).unwrap();
        let tr = law(0.5)
            .simulate(&heating(2e8), |g| div.state(g), 1e-7, 1e-2, 1000, &tight)
            .unwrap();
        assert!(tr.samples.iter().any(|s| s.flags.near_melting));
        assert!(tr.samples.iter().all(|s| !s.flags.over_runaway));
        // Radius flag follows the circuit's reported radius.
        let limits = ValidityLimits::new(5000.0, 1.0, 1e-9).unwrap();
        let tr = law(0.5)
            .simulate(
                &heating(2e8),
                |g| {
                    let mut st = div.state(g)?;
                    st.spot_radius = Some(g * 1e-3);
                    Ok(st)
                },
                1e-7,
                1e-2,
                1000,
                &limits,
            )
            .unwrap();
        assert!(!tr.samples[0].flags.radius_near_t_ox);
        assert!(tr.samples.last().unwrap().flags.radius_near_t_ox);
    }

    #[test]
    fn invalid_inputs_return_defined_errors() {
        for g_s in [0.0, -1.0] {
            assert_eq!(
                OhmicDivider::new(1.0, g_s, 0.0),
                Err(GrowthError::NotPositive("G_S"))
            );
        }
        assert_eq!(
            OhmicDivider::new(1.0, f64::NAN, 0.0),
            Err(GrowthError::NotFinite("G_S"))
        );
        assert!(OhmicDivider::new(-1.0, 1.0, 0.0).is_err());
        assert!(OhmicDivider::new(1.0, 1.0, -1.0).is_err());
        let div = OhmicDivider::new(1.0, 1e-3, 0.0).unwrap();
        let l = law(0.5);
        for g0 in [0.0, -1e-6, f64::NAN] {
            assert!(l
                .simulate(&heating(1e6), |g| div.state(g), g0, 1e-2, 10, &limits())
                .is_err());
        }
        assert_eq!(
            l.simulate(&heating(1e6), |g| div.state(g), 1e-6, 0.0, 10, &limits()),
            Err(GrowthError::NotPositive("dt"))
        );
        assert!(l
            .simulate(&heating(1e6), |g| div.state(g), 1e-6, -1.0, 10, &limits())
            .is_err());
        assert!(l.alpha(0.0, 1.0).is_err());
        assert!(l.alpha(300.0, -1.0).is_err());
        // Wrong unit on a parameter.
        let bad = Parameter::new(1.0, "eV", Source::Assumed, None);
        assert!(matches!(
            GrowthLaw::new(
                Parameter::new(1e-15, DIFFUSIVITY_UNIT, Source::Assumed, None),
                bad,
                Parameter::new(1.0, DIMENSIONLESS_UNIT, Source::Assumed, None),
                2e-9
            ),
            Err(GrowthError::WrongUnit(UnitMismatch { name: "E_a", .. }))
        ));
    }

    #[test]
    fn circuit_errors_propagate_and_overflow_is_reported() {
        let l = law(0.5);
        let err = l
            .simulate(
                &heating(1e6),
                |_| Err(GrowthError::NotPositive("circuit")),
                1e-6,
                1e-2,
                10,
                &limits(),
            )
            .unwrap_err();
        assert_eq!(err, GrowthError::NotPositive("circuit"));
        // A step far too large for the rate overflows exp(ln G) and is an error.
        let div = OhmicDivider::new(1.0, 1e-3, 0.0).unwrap();
        let r = simulate_with(
            |_, _| Ok(1e6),
            &heating(1e6),
            |g| div.state(g),
            1e-6,
            1.0,
            5,
            &limits(),
        );
        assert!(r.is_err());
    }

    #[test]
    fn stepping_is_bit_identical_across_runs() {
        let (a, b) = (run(3.0, 3000), run(3.0, 3000));
        for (x, y) in a.samples.iter().zip(&b.samples) {
            assert_eq!(x.g_bd.to_bits(), y.g_bd.to_bits());
            assert_eq!(x.t_spot.to_bits(), y.t_spot.to_bits());
        }
    }
}
