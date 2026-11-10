//! The stress modes: constant voltage and voltage ramp (M2), unipolar pulsed
//! stress ([`PulsedStress`], M9), and constant
//! current (M4, [`ConstantCurrent`]).
//!
//! Design: `docs/design/m2-kinetics.md`, section 6. A stress mode is an
//! [`integrator::Stress`](crate::integrator::Stress): it supplies the
//! [`Drive`] every cell sees at time `t` (uniform in M2) and, for a separable
//! law, the cumulative factor `Γ(t) = ∫₀ᵗ g(t′) dt′` that the integrator's
//! exact time change inverts (note section 5.2). Constant current takes its
//! voltage from the stack I–V, [`crate::conduction::stack`], after every
//! defect event (#45, decision #39); see [`ConstantCurrent`].
//!
//! # What is held fixed
//!
//! | Mode | Held fixed | Moves |
//! |---|---|---|
//! | [`ConstantVoltage`] | `V`, `T` (and the static `J`, if set) | nothing in M2 |
//! | [`VoltageRamp`] | ramp rate `R = dV/dt`, `T` (and the static `J`, if set) | `V(t) = V₀ + R t` |
//! | [`ConstantCurrent`] | `I`, so `J = I / A`, and `T` | `V_c`, the stack voltage, falls as defects raise conduction |
//!
//! The field is uniform, `E = V / t_ox`, with no correction (note section
//! 4). Conduction feedback, in which defects raise `J` at fixed `V`, is M4
//! and enters through the integrator's next-reaction path, not here.
//!
//! # Current density
//!
//! M2 has no `J(V)`. A mode may carry a static current density, set at
//! construction and the same for every `t`, so that a current-driven law
//! (hydrogen release) can run and the integrator reports
//! `Q_BD = ∫₀^{t_BD} J dt = J t_BD`. It is either set at every `t` or at none:
//! no drive of these modes adds or drops it after `t = 0`
//! ([`integrator::Stress::drive`](crate::integrator::Stress::drive)).
//!
//! # `Γ(t)` per law
//!
//! A law reads the drive, so `g(t) = rate(drive(t))`. Under constant voltage
//! the drive is constant and `Γ(t) = g t` for every separable law
//! ([`ConstantVoltage::cumulative`]). Under a ramp, the two closed forms below
//! are **\[textbook\]** integrals of the law's own rate along `V(t)`; nothing
//! is taken from a paper beyond each law's rate, which its module cites.
//!
//! - **Power law** (Wu et al. 2002, [`PowerLaw`]): `g(V) = c Vⁿ` at fixed
//!   `T`, so with `x = R t / V₀`
//!
//!   ```text
//!   Γ(t) = [V(t) g(V(t)) − V₀ g(V₀)] / (R (n + 1))
//!        = V₀ g(V₀) · expm1((n + 1) ln(1 + x)) / (R (n + 1))
//!   ```
//!
//!   ([`VoltageRamp::power_law_cumulative`]).
//! - **Thermochemical E model** (McPherson and Mogul 1998,
//!   [`ThermochemicalE`]): `ln g` is linear in `E` at fixed `T` with slope
//!   `γ(T) = p_eff / kT`, and `E(t) = E₀ + (R / t_ox) t`, so with
//!   `c = γ R / t_ox`
//!
//!   ```text
//!   Γ(t) = [g(t) − g(0)] / c = g(0) · expm1(c t) / c
//!   ```
//!
//!   ([`VoltageRamp::thermochemical_e_cumulative`]).
//! - **1/E** (Chen, Holland and Hu 1985): `∫ exp(−G / E) dE` has no
//!   elementary closed form. `Γ` is the integrator's fixed-order
//!   Gauss–Legendre quadrature from the shared numerics (#49): build the
//!   [`Problem`](crate::integrator::Problem) without
//!   [`with_cumulative`](crate::integrator::Problem::with_cumulative). The
//!   order is fixed, so the result is deterministic.
//!
//! Each closed form uses the expm1 form while its exponent is at most 1,
//! where the difference form would cancel, and the difference form above
//! that, where it cannot cancel badly and the expm1 form could give
//! `0 · ∞`. A ramp with `R = 0` gives `g(V₀) t`, bit for bit the constant-
//! voltage `Γ`. `crates/frenkel/tests/stress_modes.rs` compares each closed
//! form with the quadrature.
//!
//! A closed form is only right for the law it was built from, under this
//! stress: pass the same law to [`Problem::new`](crate::integrator::Problem::new).
//!
//! # Non-separable laws
//!
//! A non-separable law runs on the next-reaction path, which needs a drive
//! that is constant between breakpoints. Constant voltage is; a ramp with
//! `R > 0` is not, so [`Problem::new`](crate::integrator::Problem::new)
//! refuses a current-driven law under a ramp
//! ([`IntegratorError::NotPiecewiseConstant`](crate::integrator::IntegratorError::NotPiecewiseConstant)).
//! Current-driven laws are first exercised under constant current in M4
//! (note section 6).
//!
//! # Calibration
//!
//! Absolute times, and so `V_BD` under a ramp, are only as good as the law's
//! `λ_ref`, which is `assumed` until M6 (note section 3).
//! [`SampleResult::time_calibrated`] records this per result.
//!
//! # Determinism
//!
//! Both modes are plain `Copy` data with no interior mutability and draw no
//! random numbers, so sharing one across sample threads cannot change a
//! result (`crates/frenkel/tests/stress_modes.rs` checks 1, 2 and 8 threads).

pub mod capacitive;
pub mod closed_loop;
pub mod schedule;

use std::fmt;

use crate::conduction::stack::{self, IvPoint, StackError, StackIv, StackState};
use crate::integrator::{SampleResult, Stress, StressFailure};
use crate::kinetics::power_law::PowerLaw;
use crate::kinetics::thermochemical_e::ThermochemicalE;
use crate::kinetics::{Drive, DriveKind, GenerationRate, InvalidParameter};
use crate::parameter::{Parameter, Source};

fn require(ok: bool, name: &'static str, reason: &'static str) -> Result<(), InvalidParameter> {
    if ok {
        Ok(())
    } else {
        Err(InvalidParameter { name, reason })
    }
}

fn check_common(oxide_thickness: f64, temperature: f64) -> Result<(), InvalidParameter> {
    require(
        oxide_thickness.is_finite() && oxide_thickness > 0.0,
        "t_ox",
        "must be finite and positive",
    )?;
    require(
        temperature.is_finite() && temperature > 0.0,
        "T",
        "must be finite and positive",
    )
}

fn check_current_density(j: f64) -> Result<(), InvalidParameter> {
    require(
        j.is_finite() && j >= 0.0,
        "J",
        "must be finite and non-negative",
    )
}

/// `Γ(t)` of a ramp from the rate at `t = 0`, `g0`, the rate at `t`, `g_t`
/// (evaluated only when needed), the growth exponent `x` (the closed form is
/// `g0 · expm1(x) / scale`) and `scale`. See the module documentation.
fn ramp_gamma(g0: f64, x: f64, scale: f64, g_t: impl FnOnce() -> f64) -> f64 {
    if x <= 1.0 {
        g0 * x.exp_m1() / scale
    } else {
        (g_t() - g0) / scale
    }
}

/// Constant-voltage stress (CV): `V` and `T` held fixed, uniform field
/// `E = V / t_ox` (note section 6).
///
/// ```
/// use frenkel::integrator::Stress;
/// use frenkel::stress::ConstantVoltage;
///
/// let cv = ConstantVoltage::new(3.0, 2.0e-9, 300.0);
/// let d = cv.drive(10.0, 5);
/// assert_eq!(d.voltage, Some(3.0));
/// assert_eq!(d.field, Some(1.5e9));
/// assert_eq!(d.current_density, None);
/// assert!(cv.is_piecewise_constant());
/// ```
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ConstantVoltage {
    drive: Drive,
}

impl ConstantVoltage {
    /// Voltage `voltage` (V, the stress magnitude) across an oxide of
    /// thickness `oxide_thickness` (m) at temperature `temperature` (K).
    ///
    /// # Panics
    ///
    /// Where [`ConstantVoltage::try_new`] returns an error.
    #[must_use]
    pub fn new(voltage: f64, oxide_thickness: f64, temperature: f64) -> Self {
        Self::try_new(voltage, oxide_thickness, temperature)
            .unwrap_or_else(|e| panic!("{} {}", e.name, e.reason))
    }

    /// The fallible form of [`ConstantVoltage::new`].
    ///
    /// # Errors
    ///
    /// [`InvalidParameter`] for the first of `V`, `t_ox`, `T` that is not
    /// finite, or is negative (`V`) or not positive (`t_ox`, `T`). Polarity
    /// is not modelled in M2: the laws read the magnitude.
    pub fn try_new(
        voltage: f64,
        oxide_thickness: f64,
        temperature: f64,
    ) -> Result<Self, InvalidParameter> {
        require(
            voltage.is_finite() && voltage >= 0.0,
            "V",
            "must be finite and non-negative",
        )?;
        check_common(oxide_thickness, temperature)?;
        Ok(Self {
            drive: Drive::new(temperature)
                .with_voltage(voltage)
                .with_field(voltage / oxide_thickness),
        })
    }

    /// Adds a static current density `j` (A/m²), the same at every `t`.
    ///
    /// # Panics
    ///
    /// Where [`ConstantVoltage::try_with_current_density`] returns an error.
    #[must_use]
    pub fn with_current_density(self, j: f64) -> Self {
        self.try_with_current_density(j)
            .unwrap_or_else(|e| panic!("{} {}", e.name, e.reason))
    }

    /// The fallible form of [`ConstantVoltage::with_current_density`].
    ///
    /// # Errors
    ///
    /// [`InvalidParameter`] named `J` unless `j` is finite and non-negative.
    pub fn try_with_current_density(self, j: f64) -> Result<Self, InvalidParameter> {
        check_current_density(j)?;
        Ok(Self {
            drive: self.drive.with_current_density(j),
        })
    }

    /// The drive, the same at every `t`.
    #[must_use]
    pub const fn fixed_drive(&self) -> Drive {
        self.drive
    }

    /// The closed form `Γ(t) = g t` with `g = law.rate(drive)`, for
    /// [`Problem::with_cumulative`](crate::integrator::Problem::with_cumulative).
    /// Valid for every separable law (note section 6).
    pub fn cumulative(&self, law: &dyn GenerationRate) -> impl Fn(f64) -> f64 + Sync + Copy {
        let g = law.rate(&self.drive);
        move |t: f64| g * t.max(0.0)
    }
}

impl Stress for ConstantVoltage {
    fn drive(&self, _t: f64, _defects: u32) -> Drive {
        self.drive
    }

    fn is_piecewise_constant(&self) -> bool {
        true
    }
}

/// Voltage-ramp stress: `V(t) = V₀ + R t` with the ramp rate `R` and `T`
/// held fixed, uniform field `E(t) = V(t) / t_ox` (note section 6). The
/// breakdown voltage is `V_BD = V(t_BD)`
/// ([`VoltageRamp::breakdown_voltage`]).
///
/// ```
/// use frenkel::integrator::Stress;
/// use frenkel::stress::VoltageRamp;
///
/// let ramp = VoltageRamp::new(1.0, 0.5, 2.0e-9, 300.0);
/// let d = ramp.drive(4.0, 0);
/// assert_eq!(d.voltage, Some(3.0));
/// assert_eq!(d.field, Some(1.5e9));
/// assert!(!ramp.is_piecewise_constant());
/// ```
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct VoltageRamp {
    v0: f64,
    ramp_rate: f64,
    oxide_thickness: f64,
    temperature: f64,
    current_density: Option<f64>,
}

impl VoltageRamp {
    /// A ramp from `v0` (V) at `ramp_rate` (V/s) across an oxide of
    /// thickness `oxide_thickness` (m) at temperature `temperature` (K).
    ///
    /// # Panics
    ///
    /// Where [`VoltageRamp::try_new`] returns an error.
    #[must_use]
    pub fn new(v0: f64, ramp_rate: f64, oxide_thickness: f64, temperature: f64) -> Self {
        Self::try_new(v0, ramp_rate, oxide_thickness, temperature)
            .unwrap_or_else(|e| panic!("{} {}", e.name, e.reason))
    }

    /// The fallible form of [`VoltageRamp::new`].
    ///
    /// # Errors
    ///
    /// [`InvalidParameter`] for the first of `V0`, `R`, `t_ox`, `T` that is
    /// not finite, or is negative (`V0`, `R`) or not positive (`t_ox`, `T`).
    /// A falling ramp is refused: the voltage would cross zero, and polarity
    /// is not modelled in M2.
    pub fn try_new(
        v0: f64,
        ramp_rate: f64,
        oxide_thickness: f64,
        temperature: f64,
    ) -> Result<Self, InvalidParameter> {
        require(
            v0.is_finite() && v0 >= 0.0,
            "V0",
            "must be finite and non-negative",
        )?;
        require(
            ramp_rate.is_finite() && ramp_rate >= 0.0,
            "R",
            "must be finite and non-negative",
        )?;
        check_common(oxide_thickness, temperature)?;
        Ok(Self {
            v0,
            ramp_rate,
            oxide_thickness,
            temperature,
            current_density: None,
        })
    }

    /// Adds a static current density `j` (A/m²), the same at every `t`.
    ///
    /// # Panics
    ///
    /// Where [`VoltageRamp::try_with_current_density`] returns an error.
    #[must_use]
    pub fn with_current_density(self, j: f64) -> Self {
        self.try_with_current_density(j)
            .unwrap_or_else(|e| panic!("{} {}", e.name, e.reason))
    }

    /// The fallible form of [`VoltageRamp::with_current_density`].
    ///
    /// # Errors
    ///
    /// [`InvalidParameter`] named `J` unless `j` is finite and non-negative.
    pub fn try_with_current_density(mut self, j: f64) -> Result<Self, InvalidParameter> {
        check_current_density(j)?;
        self.current_density = Some(j);
        Ok(self)
    }

    /// The ramp rate `R`, V/s.
    #[must_use]
    pub const fn ramp_rate(&self) -> f64 {
        self.ramp_rate
    }

    /// The voltage `V(t) = V₀ + R t`, V.
    #[must_use]
    pub fn voltage(&self, t: f64) -> f64 {
        self.v0 + self.ramp_rate * t
    }

    /// The breakdown voltage `V_BD = V(t_BD)` of a sample, V, or `None` if
    /// it did not break down. As uncalibrated as `t_BD`
    /// ([`SampleResult::time_calibrated`]).
    #[must_use]
    pub fn breakdown_voltage(&self, result: &SampleResult) -> Option<f64> {
        result.t_bd.map(|t| self.voltage(t))
    }

    /// The closed-form `Γ(t)` of the power law under this ramp (module
    /// documentation), for
    /// [`Problem::with_cumulative`](crate::integrator::Problem::with_cumulative).
    pub fn power_law_cumulative<'a>(&self, law: &'a PowerLaw) -> impl Fn(f64) -> f64 + Sync + 'a {
        let ramp = *self;
        let g0 = law.rate(&ramp.drive_at(0.0));
        let n1 = law.exponent() + 1.0;
        move |t: f64| {
            if t <= 0.0 {
                return 0.0;
            }
            if ramp.ramp_rate == 0.0 {
                return g0 * t;
            }
            // x = (n + 1) ln(1 + R t / V0); infinite for V0 = 0. The clamp
            // at -1 is a no-op for R >= 0; it keeps a falling schedule
            // segment (`schedule`) that ends at 0 V from rounding past -1.
            let x = n1 * (ramp.ramp_rate * t / ramp.v0).max(-1.0).ln_1p();
            ramp_gamma(ramp.v0 * g0, x, ramp.ramp_rate * n1, || {
                let v = ramp.voltage(t);
                v * law.rate(&ramp.drive_at(t))
            })
        }
    }

    /// The closed-form `Γ(t)` of the thermochemical E model under this ramp
    /// (module documentation), for
    /// [`Problem::with_cumulative`](crate::integrator::Problem::with_cumulative).
    pub fn thermochemical_e_cumulative<'a>(
        &self,
        law: &'a ThermochemicalE,
    ) -> impl Fn(f64) -> f64 + Sync + 'a {
        let ramp = *self;
        let g0 = law.rate(&ramp.drive_at(0.0));
        let c = law.gamma(ramp.temperature) * ramp.ramp_rate / ramp.oxide_thickness;
        move |t: f64| {
            if t <= 0.0 {
                return 0.0;
            }
            if c == 0.0 {
                return g0 * t;
            }
            ramp_gamma(g0, c * t, c, || law.rate(&ramp.drive_at(t)))
        }
    }

    fn drive_at(&self, t: f64) -> Drive {
        let v = self.voltage(t);
        let d = Drive::new(self.temperature)
            .with_voltage(v)
            .with_field(v / self.oxide_thickness);
        match self.current_density {
            Some(j) => d.with_current_density(j),
            None => d,
        }
    }
}

impl Stress for VoltageRamp {
    fn drive(&self, t: f64, _defects: u32) -> Drive {
        self.drive_at(t)
    }

    /// True only for `R = 0`, when the ramp is a constant voltage.
    fn is_piecewise_constant(&self) -> bool {
        self.ramp_rate == 0.0
    }
}

/// The most breakpoints (on and off edges) a [`PulsedStress`] will
/// precompute. `assumed`: a numerical guard against a horizon that is many
/// orders of magnitude longer than the period, not a physical quantity.
pub const MAX_PULSE_EDGES: usize = 100_000;

/// Citation key of McPherson, AIP Advances 13, 055217 (2023).
pub const MCPHERSON2023: &str = "doi:10.1063/5.0150268";

/// `p0 = 6.8 e·Å` in C m: the bond dipole moment of the thermochemical-E law
/// for the frequency term, from refs. 38 and 39 of McPherson, AIP Advances
/// 13, 055217 (2023), as stated in the issue that scopes it (#235; the
/// equations are verified on #213). Build the law with this `p0` and with
/// [`FrequencyTerm::reference_local_field_factor`] as `L`, so that
/// `p_eff = p0 L = 13.6 e·Å`.
pub const MCPHERSON2023_P0: Parameter = Parameter::new(
    6.8 * 1.602_176_634e-29,
    "C m",
    Source::Citation("doi:10.1063/5.0150268 (refs. 38, 39)"),
    None,
);

/// The frequency term of McPherson, "Physical model for the frequency
/// dependence of time-dependent dielectric breakdown (TDDB)", *AIP Advances*
/// 13, 055217 (2023), doi:10.1063/5.0150268 (**\[read\]**), Eqs. (16),
/// (18)–(19), as a scale factor on the on-state field of a
/// [`PulsedStress`].
///
/// The permittivity falls with frequency as a fractional power law,
/// Eq. (16): `ε_r(f) = ε_r(f0) (f0 / f)^n`. The local field of Eqs.
/// (18)–(19) is `E_loc = L E_ox` with `L = (2 + ε_r) / 3`, so against a law
/// built with `L(f0)` the on-state field is scaled by
///
/// ```text
/// s(f) = L(f) / L(f0) = (2 + ε_r(f)) / (2 + ε_r(f0)).
/// ```
///
/// Eq. (20)'s exponential factor is **not** coded: it emerges from the
/// law's `exp(p0 L E / kT)` at the scaled field,
/// `p_eff (1 − s) = p0 ε_r(f0) (1 − (f0/f)^n) / 3`.
///
/// The parameters are `n = 0.01` (calibrated to Arabi 2022, **\[secondhand\]**,
/// the only data the paper compares with), `ε_r(f0) = 4` (Table I) and
/// `f0 = 1 kHz` (read from Fig. 19). Because `n` is calibrated to that
/// data, a comparison with Fig. 19 checks the implementation, not the
/// physics.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FrequencyTerm {
    eps_r: Parameter,
    f0: Parameter,
    n: Parameter,
}

impl FrequencyTerm {
    /// The top of the fitted range, Hz (McPherson 2023 Fig. 19, 1 GHz).
    pub const MAX_FREQUENCY: f64 = 1.0e9;

    /// A term from `ε_r(f0)` (unit `"1"`, `> 0`), `f0` (unit `"Hz"`, `> 0`)
    /// and `n` (unit `"1"`, `≥ 0`).
    ///
    /// # Errors
    ///
    /// [`InvalidParameter`] naming the first parameter with a wrong unit
    /// label or an out-of-range value.
    pub fn new(eps_r: Parameter, f0: Parameter, n: Parameter) -> Result<Self, InvalidParameter> {
        for (name, unit, p, ok) in [
            ("eps_r", "1", eps_r, eps_r.value() > 0.0),
            ("f0", "Hz", f0, f0.value() > 0.0),
            ("n", "1", n, n.value() >= 0.0),
        ] {
            require(
                p.unit() == unit,
                name,
                "unit label differs from the expected",
            )?;
            require(ok, name, "out of range")?;
        }
        Ok(Self { eps_r, f0, n })
    }

    /// The values of McPherson 2023: `ε_r(f0) = 4`, `f0 = 1 kHz`,
    /// `n = 0.01`.
    #[must_use]
    pub const fn mcpherson_2023() -> Self {
        Self {
            eps_r: Parameter::new(
                4.0,
                "1",
                Source::Citation("doi:10.1063/5.0150268 (Table I)"),
                None,
            ),
            f0: Parameter::new(
                1.0e3,
                "Hz",
                Source::Citation("doi:10.1063/5.0150268 (read from Fig. 19)"),
                None,
            ),
            n: Parameter::new(
                0.01,
                "1",
                Source::Citation("doi:10.1063/5.0150268 (calibrated to Arabi 2022)"),
                None,
            ),
        }
    }

    /// `f0`, Hz.
    #[must_use]
    pub const fn f0(&self) -> f64 {
        self.f0.value()
    }

    /// The exponent `n`.
    #[must_use]
    pub const fn n(&self) -> f64 {
        self.n.value()
    }

    /// `ε_r(f0)`.
    #[must_use]
    pub const fn eps_r_f0(&self) -> f64 {
        self.eps_r.value()
    }

    /// Eq. (16): `ε_r(f) = ε_r(f0) (f0 / f)^n`.
    #[must_use]
    pub fn permittivity(&self, frequency: f64) -> f64 {
        self.eps_r.value() * (self.f0.value() / frequency).powf(self.n.value())
    }

    /// `L(f) = (2 + ε_r(f)) / 3` (Eqs. (18)–(19)).
    #[must_use]
    pub fn local_field_factor(&self, frequency: f64) -> f64 {
        (2.0 + self.permittivity(frequency)) / 3.0
    }

    /// `L(f0)`, the `L` parameter of the [`ThermochemicalE`] the term scales
    /// (2 for `ε_r = 4`).
    #[must_use]
    pub fn reference_local_field_factor(&self) -> Parameter {
        Parameter::new(
            self.local_field_factor(self.f0.value()),
            "1",
            Source::Formula("doi:10.1063/5.0150268 Eqs. (18)-(19): (2 + eps_r(f0)) / 3"),
            None,
        )
    }

    /// `s(f) = L(f) / L(f0)`, the factor on the on-state field.
    #[must_use]
    pub fn field_scale(&self, frequency: f64) -> f64 {
        self.local_field_factor(frequency) / self.local_field_factor(self.f0.value())
    }
}

/// Unipolar pulsed stress: a square wave of period `P`, duty cycle `D`
/// (the on fraction), on voltage `V_on` and off voltage `V_off`, held at
/// temperature `T` over a finite horizon. The wave starts on at `t = 0`.
///
/// The drive is piecewise constant, so the integrator needs no time step:
/// every edge is a breakpoint ([`Stress::breakpoints`]) and `Γ` is integrated
/// (separable path) or the clock rescaled (next-reaction path) exactly per
/// segment. The edges are `k P` (rising, `k ≥ 1`) and `k P + D P` (falling),
/// each computed by one multiplication and one addition from the integer `k`,
/// so no rounding accumulates across periods.
///
/// [`Stress::drive`] is right-continuous (the value after the edge);
/// [`Stress::drive_before`] returns the left limit.
///
/// # Duty-cycle factor
///
/// With no recovery and no frequency term, and a law with `g(V_off) = 0`,
/// only the on time accumulates damage: `Γ(t) = g_on · t_on(t)`, so for
/// `P ≪ t_DC / D` the time to failure is `t_DC / D`, where `t_DC` is the
/// constant-voltage value at `V_on`. This is the first factor of McPherson,
/// "Physical model for the frequency dependence of time-dependent dielectric
/// breakdown (TDDB)", *AIP Advances* 13, 055217 (2023),
/// doi:10.1063/5.0150268, Eq. (20), `(t_on + t_off) / t_on = 1 / D`
/// (**\[read\]**: the paper is recorded as read in `docs/roadmap.md`,
/// reference list, for Eqs. (16)–(21); the factor itself is
/// **\[textbook\]**, derived here). The frequency term of
/// that equation and any recovery kinetics are not modelled. With a nonzero
/// off rate the exact factor is `1 / (D + (1 − D) g_off / g_on)`.
///
/// Within one period `Γ` is a sawtooth about the line `g_on D t`, so a
/// breakdown time differs from `t_DC / D` by at most `(1 − D) P`.
///
/// ```
/// use frenkel::integrator::Stress;
/// use frenkel::stress::PulsedStress;
///
/// let s = PulsedStress::new(1.0, 0.25, 4.0, 0.0, 2.0e-9, 300.0, 10.0).unwrap();
/// assert_eq!(s.drive(0.1, 0).voltage, Some(4.0));
/// assert_eq!(s.drive(0.25, 0).voltage, Some(0.0)); // right-continuous
/// assert_eq!(s.drive_before(0.25, 0).voltage, Some(4.0)); // left limit
/// assert_eq!(&s.breakpoints()[..3], &[0.25, 1.0, 1.25]);
/// assert!(s.is_piecewise_constant());
/// ```
#[derive(Debug, Clone, PartialEq)]
pub struct PulsedStress {
    period: f64,
    duty: f64,
    on: Drive,
    off: Drive,
    horizon: f64,
    /// Strictly increasing edges in `(0, horizon)`, alternating falling,
    /// rising, falling, ... (the wave starts on). Empty for `duty = 1`, and
    /// empty (not materialised) for [`PulsedStress::without_edges`].
    edges: Vec<f64>,
    /// False for [`PulsedStress::without_edges`]: the phase is then computed
    /// from `t`, and `edges` is empty whatever the horizon.
    materialised: bool,
    frequency: Option<FrequencyTerm>,
}

impl PulsedStress {
    /// A pulsed stress of period `period` (s), duty cycle `duty` in `(0, 1]`,
    /// on and off voltages `v_on`, `v_off` (V), across an oxide of thickness
    /// `oxide_thickness` (m) at temperature `temperature` (K), ending at
    /// `horizon` (s).
    ///
    /// # Errors
    ///
    /// [`InvalidParameter`] for the first of `period` (not finite and
    /// positive), `duty` (outside `(0, 1]`), `V_on`, `V_off` (not finite and
    /// non-negative), `t_ox`, `T`, `horizon` (not finite and positive) that
    /// is out of range; for a horizon that gives more than
    /// [`MAX_PULSE_EDGES`] edges; and for edges that do not resolve in `f64`
    /// (`D P` or `(1 − D) P` too small against `k P` to give distinct,
    /// increasing edges). Nothing is clamped. `duty = 1` has no edges and is
    /// the constant voltage `V_on`.
    pub fn new(
        period: f64,
        duty: f64,
        v_on: f64,
        v_off: f64,
        oxide_thickness: f64,
        temperature: f64,
        horizon: f64,
    ) -> Result<Self, InvalidParameter> {
        Self::build(
            period,
            duty,
            v_on,
            v_off,
            oxide_thickness,
            temperature,
            horizon,
            true,
        )
    }

    /// As [`PulsedStress::new`], but the edges are not materialised: there is
    /// no [`MAX_PULSE_EDGES`] limit and [`Stress::breakpoints`] is empty, so
    /// a horizon of any number of periods is cheap. The phase of
    /// [`Stress::drive`] is computed from `t` as `r = t − ⌊t/P⌋ P`, on while
    /// `r < D P`, so at an edge it can differ from [`PulsedStress::new`]'s by
    /// the rounding of that subtraction.
    ///
    /// This is for a run with the closed form
    /// [`PulsedStress::cumulative`], passed to
    /// [`Problem::with_cumulative`](crate::integrator::Problem::with_cumulative),
    /// on the separable path. Without the closed form the integrator would integrate `Γ`
    /// over no breakpoints and get a wrong answer, so do not omit it.
    /// [`Stress::is_piecewise_constant`] is false, so the next-reaction and
    /// per-cell-hazard paths, which need the edges, refuse this stress.
    ///
    /// # Errors
    ///
    /// As [`PulsedStress::new`], without the edge-count and edge-resolution
    /// errors.
    pub fn without_edges(
        period: f64,
        duty: f64,
        v_on: f64,
        v_off: f64,
        oxide_thickness: f64,
        temperature: f64,
        horizon: f64,
    ) -> Result<Self, InvalidParameter> {
        Self::build(
            period,
            duty,
            v_on,
            v_off,
            oxide_thickness,
            temperature,
            horizon,
            false,
        )
    }

    #[allow(clippy::too_many_arguments)]
    fn build(
        period: f64,
        duty: f64,
        v_on: f64,
        v_off: f64,
        oxide_thickness: f64,
        temperature: f64,
        horizon: f64,
        materialise: bool,
    ) -> Result<Self, InvalidParameter> {
        require(
            period.is_finite() && period > 0.0,
            "period",
            "must be finite and positive",
        )?;
        require(
            duty.is_finite() && duty > 0.0 && duty <= 1.0,
            "duty",
            "must be in (0, 1]",
        )?;
        require(
            v_on.is_finite() && v_on >= 0.0,
            "V_on",
            "must be finite and non-negative",
        )?;
        require(
            v_off.is_finite() && v_off >= 0.0,
            "V_off",
            "must be finite and non-negative",
        )?;
        check_common(oxide_thickness, temperature)?;
        require(
            horizon.is_finite() && horizon > 0.0,
            "horizon",
            "must be finite and positive",
        )?;
        let drive = |v: f64| {
            Drive::new(temperature)
                .with_voltage(v)
                .with_field(v / oxide_thickness)
        };
        let edges = if duty == 1.0 || !materialise {
            Vec::new()
        } else {
            Self::edges(period, duty, horizon)?
        };
        Ok(Self {
            period,
            duty,
            on: drive(v_on),
            off: drive(v_off),
            horizon,
            edges,
            materialised: materialise,
            frequency: None,
        })
    }

    /// Turns the frequency term on, at the frequency `1 / P`.
    ///
    /// The on-state field becomes `s(f) E_ox` with `E_ox = V_on / t_ox` and
    /// `s(f) = `[`FrequencyTerm::field_scale`]; the off state and the
    /// voltage are unchanged. The wave is a field, so this is for a law that
    /// reads [`Drive::field`] built with the local-field factor
    /// [`FrequencyTerm::reference_local_field_factor`]; a law that reads
    /// only the voltage (the power law) is not affected by the term, and
    /// [`PulsedStress::cumulative`] refuses it. [`Drive::field`] then holds
    /// the *effective* field `s(f) V_on / t_ox`, and the validity of the law
    /// is checked against that.
    ///
    /// # Errors
    ///
    /// [`InvalidParameter`] if a term is already set, or `1 / P` is outside
    /// `f0 ≤ f ≤` [`FrequencyTerm::MAX_FREQUENCY`] (to a relative `1e-9`):
    /// Eq. (16) is fitted only from 1 kHz to 1 GHz, and below `f0`
    /// `s > 1`, which nothing supports.
    pub fn with_frequency_term(mut self, term: FrequencyTerm) -> Result<Self, InvalidParameter> {
        require(
            self.frequency.is_none(),
            "frequency",
            "a frequency term is already set",
        )?;
        let f = 1.0 / self.period;
        let slack = 1.0e-9;
        require(
            f >= term.f0() * (1.0 - slack) && f <= FrequencyTerm::MAX_FREQUENCY * (1.0 + slack),
            "period",
            "1 / period must lie in [f0, 1 GHz], the range of McPherson 2023 Fig. 19",
        )?;
        let scale = term.field_scale(f.clamp(term.f0(), FrequencyTerm::MAX_FREQUENCY));
        self.on.field = self.on.field.map(|e| e * scale);
        self.frequency = Some(term);
        Ok(self)
    }

    /// The frequency term, if set.
    #[must_use]
    pub const fn frequency_term(&self) -> Option<&FrequencyTerm> {
        self.frequency.as_ref()
    }

    /// The edges below `horizon`: falling `k P + D P`, rising `(k + 1) P`.
    fn edges(period: f64, duty: f64, horizon: f64) -> Result<Vec<f64>, InvalidParameter> {
        let too_many = InvalidParameter {
            name: "horizon",
            reason: "gives more than MAX_PULSE_EDGES edges",
        };
        let unresolved = InvalidParameter {
            name: "duty",
            reason: "on and off times must resolve against the period in f64",
        };
        let on_time = duty * period;
        let mut edges = Vec::new();
        let mut k = 0.0_f64;
        loop {
            // Counted in f64 so that a huge horizon cannot overflow an
            // integer; the loop stops at the cap long before `k` loses
            // integer resolution.
            for edge in [k * period + on_time, (k + 1.0) * period] {
                if edge >= horizon {
                    return Ok(edges);
                }
                if edges.len() == MAX_PULSE_EDGES {
                    return Err(too_many);
                }
                if edges.last().is_some_and(|&last| edge <= last) || edge <= 0.0 {
                    return Err(unresolved);
                }
                edges.push(edge);
            }
            k += 1.0;
        }
    }

    /// The period, s.
    #[must_use]
    pub const fn period(&self) -> f64 {
        self.period
    }

    /// The duty cycle (on fraction).
    #[must_use]
    pub const fn duty(&self) -> f64 {
        self.duty
    }

    /// True if the wave is on just after `t` (right-continuous).
    fn is_on_after(&self, t: f64) -> bool {
        if self.materialised {
            self.edges.partition_point(|&e| e <= t) % 2 == 0
        } else {
            self.duty == 1.0 || self.phase(t) < self.duty * self.period
        }
    }

    /// `t − ⌊t/P⌋ P`, for the stress without materialised edges.
    fn phase(&self, t: f64) -> f64 {
        let t = t.max(0.0);
        t - (t / self.period).floor() * self.period
    }

    /// The closed form `Γ(t)` of any separable `law` under this stress,
    /// for [`Problem::with_cumulative`](crate::integrator::Problem::with_cumulative):
    /// with `n = ⌊t / P⌋` whole periods and `r = t − n P`,
    ///
    /// ```text
    /// Γ(t) = g_on (n D P + min(r, D P)) + g_off (n (1 − D) P + max(r − D P, 0))
    /// ```
    ///
    /// For `duty = 1` it is `g_on t`, bit for bit [`ConstantVoltage`]'s.
    /// It is continuous in `t`; its value at an edge differs from the
    /// integrator's quadrature only by rounding. With the frequency term on,
    /// `g_on` is the law's rate at the scaled field.
    ///
    /// # Panics
    ///
    /// If the frequency term is on and `law` does not read the field
    /// ([`DriveKind::Field`] or [`DriveKind::FieldAndCurrent`]): the term
    /// scales only the field, so such a law would silently ignore it.
    pub fn cumulative(&self, law: &dyn GenerationRate) -> impl Fn(f64) -> f64 + Sync + Copy {
        assert!(
            self.frequency.is_none()
                || matches!(
                    law.drive_kind(),
                    DriveKind::Field | DriveKind::FieldAndCurrent
                ),
            "the frequency term scales the field; this law does not read it"
        );
        let g_on = law.rate(&self.on);
        let g_off = law.rate(&self.off);
        let (period, duty) = (self.period, self.duty);
        let on_time = duty * period;
        move |t: f64| {
            let t = t.max(0.0);
            if duty == 1.0 {
                return g_on * t;
            }
            let n = (t / period).floor();
            let r = t - n * period;
            g_on * (n * on_time + r.min(on_time))
                + g_off * (n * (period - on_time) + (r - on_time).max(0.0))
        }
    }
}

impl Stress for PulsedStress {
    fn drive(&self, t: f64, _defects: u32) -> Drive {
        if self.is_on_after(t) {
            self.on
        } else {
            self.off
        }
    }

    /// At an edge, the value before it; elsewhere [`Stress::drive`].
    fn drive_before(&self, t: f64, _defects: u32) -> Drive {
        if !self.materialised {
            let r = self.phase(t);
            let on = self.duty == 1.0 || t <= 0.0 || (r > 0.0 && r <= self.duty * self.period);
            return if on { self.on } else { self.off };
        }
        let n = self.edges.partition_point(|&e| e <= t);
        let before = if n > 0 && self.edges[n - 1] == t {
            n - 1
        } else {
            n
        };
        if before % 2 == 0 {
            self.on
        } else {
            self.off
        }
    }

    fn is_piecewise_constant(&self) -> bool {
        self.materialised
    }

    fn breakpoints(&self) -> &[f64] {
        &self.edges
    }

    fn end_time(&self) -> f64 {
        self.horizon
    }
}

/// Why a [`ConstantCurrent`] could not be built.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum ConstantCurrentError {
    /// An input is out of range.
    Parameter(InvalidParameter),
    /// The stack has no operating point at the target current without
    /// defects ([`StackError::TargetUnreachable`] within `v_max`, or
    /// [`StackError::NoRoot`]), or refused for another reason, unchanged.
    Stack(StackError),
}

impl fmt::Display for ConstantCurrentError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Parameter(e) => write!(f, "{e}"),
            Self::Stack(e) => write!(f, "constant current without defects: {e}"),
        }
    }
}

impl std::error::Error for ConstantCurrentError {}

impl From<InvalidParameter> for ConstantCurrentError {
    fn from(e: InvalidParameter) -> Self {
        Self::Parameter(e)
    }
}

impl From<StackError> for ConstantCurrentError {
    fn from(e: StackError) -> Self {
        Self::Stack(e)
    }
}

/// Constant-current stress (CC): the terminal current `I` and `T` held
/// fixed, the stack voltage the unknown (note section 6; M4 note section 4).
///
/// At every query the defect set is handed to the stack's current-driven
/// solve, [`StackIv::solve`] with [`stack::Drive::Current`], and the drive is
///
/// - `current_density = I / A`, with `A` the lattice area: the held-fixed
///   quantity, the same bits at every `t` and every defect set;
/// - `voltage = V_c`, the voltage across the stack ([`IvPoint::v_c`]); the
///   drop across the series resistance `R_s` is not seen by the oxide;
/// - `field = V_c / t_ox`, the uniform field of [`ConstantVoltage`] (note
///   section 4);
/// - `temperature = T`.
///
/// It re-implements neither the Fowler–Nordheim `J(V)` (M4 note section 2.1)
/// nor the current-driven solve: it calls the stack, once per defect event
/// on the integrator's next-reaction path ([`Stress::try_drive_at`]). The
/// stress is state-dependent and constant between events, so every law runs
/// on the next-reaction path, separable or not, and
/// [`with_cumulative`](crate::integrator::Problem::with_cumulative) has no
/// effect. As defects raise the stack's conduction, `V_c` falls to hold `I`,
/// and field- and voltage-driven rates fall with it. `J` is constant, so
/// `Q_BD = J t_BD` for every law.
///
/// # Defect set
///
/// The stack needs the defect cells, not only their number, so
/// [`Stress::drive`] with a non-zero count panics; the integrator calls
/// [`Stress::try_drive_at`] with the cells in event order. A target that the
/// stack cannot meet for the present defect set stops the sample with
/// [`SampleResult::stress_failure`] set and `t_bd = None`; it is never
/// clamped to `v_max`. [`ConstantCurrent::operating_point`] gives the stack's
/// own error for a defect set.
///
/// # Limit of the TAT channel (#131)
///
/// Since #131 the trap-assisted tunnelling channel carries the electrode
/// occupation factor, so it is zero and continuous at `V_c = 0`: there is no
/// low-bias plateau and no jump in `I_tot`
/// ([`crate::conduction::stack`], "Continuity and monotonicity of the
/// channels"). It is still not guaranteed monotone: with deep, conducting
/// traps `I_tot` can fall over a bias range, so a target in that range has
/// several roots and the solve returns one of them (which one is not
/// specified). [`StackError::NoRoot`] stays as the guard if a solve ends away
/// from a root, and a failure later in a run is reported through
/// [`SampleResult::stress_failure`], not clamped. Tiny roots can be
/// misreported as `NoRoot` (#148), which can affect very small targets. In
/// the measured 1 nA example on the #138 stack, `V_c` moves from 3.799779 V
/// to 3.799766 V over 15 defects.
///
/// # Cost and determinism
///
/// One stack solve per event (a profile build and about 50 bisection steps
/// over the defective columns); the defect-free drive is solved once, at
/// construction. Nothing is cached between events: skipping a solve would
/// change the result. The stress is immutable data, draws no random numbers,
/// and the stack sums its columns in a fixed order, so a run is bit-identical
/// on any thread count (`crates/frenkel/tests/stress_constant_current.rs`).
pub struct ConstantCurrent<'a> {
    stack: &'a StackIv,
    i_target: f64,
    v_max: f64,
    oxide_thickness: f64,
    temperature: f64,
    current_density: f64,
    fresh: Drive,
}

impl fmt::Debug for ConstantCurrent<'_> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("ConstantCurrent")
            .field("i_target", &self.i_target)
            .field("v_max", &self.v_max)
            .field("oxide_thickness", &self.oxide_thickness)
            .field("temperature", &self.temperature)
            .field("current_density", &self.current_density)
            .finish_non_exhaustive()
    }
}

impl<'a> ConstantCurrent<'a> {
    /// A current `i_target` (A, the stress magnitude) through `stack`,
    /// searched for with `V_c` up to `v_max` (V), across an oxide of
    /// thickness `oxide_thickness` (m) at temperature `temperature` (K).
    ///
    /// # Panics
    ///
    /// Where [`ConstantCurrent::try_new`] returns an error.
    #[must_use]
    pub fn new(
        stack: &'a StackIv,
        i_target: f64,
        v_max: f64,
        oxide_thickness: f64,
        temperature: f64,
    ) -> Self {
        Self::try_new(stack, i_target, v_max, oxide_thickness, temperature)
            .unwrap_or_else(|e| panic!("{e}"))
    }

    /// The fallible form of [`ConstantCurrent::new`]. Solves the
    /// defect-free state once, so a target the stack cannot reach is refused
    /// here rather than in every sample.
    ///
    /// # Errors
    ///
    /// - [`ConstantCurrentError::Parameter`] for the first of `I`, `v_max`,
    ///   `t_ox`, `T` that is not finite, or is negative (`I`) or not positive
    ///   (`v_max`, `t_ox`, `T`), and for a `T` that is not the stack's own
    ///   temperature ([`StackIv::temperature`]; the conduction channels are
    ///   evaluated there). Polarity is not modelled: the laws read the
    ///   magnitude.
    /// - [`ConstantCurrentError::Stack`] when the defect-free solve fails:
    ///   [`StackError::TargetUnreachable`] (the target is not reached within
    ///   `v_max`), [`StackError::NoRoot`], or any other stack error,
    ///   unchanged.
    pub fn try_new(
        stack: &'a StackIv,
        i_target: f64,
        v_max: f64,
        oxide_thickness: f64,
        temperature: f64,
    ) -> Result<Self, ConstantCurrentError> {
        require(
            i_target.is_finite() && i_target >= 0.0,
            "I",
            "must be finite and non-negative",
        )?;
        require(
            v_max.is_finite() && v_max > 0.0,
            "v_max",
            "must be finite and positive",
        )?;
        check_common(oxide_thickness, temperature)?;
        require(
            temperature == stack.temperature(),
            "T",
            "must equal the stack's temperature",
        )?;
        let mut cc = Self {
            stack,
            i_target,
            v_max,
            oxide_thickness,
            temperature,
            current_density: i_target / stack.lattice().area().value(),
            fresh: Drive::new(temperature),
        };
        let fresh = cc.operating_point(&[])?;
        cc.fresh = cc.drive_from(&fresh);
        Ok(cc)
    }

    /// The target terminal current `I`, A.
    #[must_use]
    pub const fn current(&self) -> f64 {
        self.i_target
    }

    /// The held-fixed current density `J = I / A`, A/m², with `A` the
    /// lattice area.
    #[must_use]
    pub const fn current_density(&self) -> f64 {
        self.current_density
    }

    /// The bound on `V_c` of every solve, V.
    #[must_use]
    pub const fn v_max(&self) -> f64 {
        self.v_max
    }

    /// The stack.
    #[must_use]
    pub const fn stack(&self) -> &'a StackIv {
        self.stack
    }

    /// The stack's operating point at the target current with the defect
    /// cells `defects` (M1 cells, distinct, in insertion order), the solve
    /// every drive of this stress is built from.
    ///
    /// # Errors
    ///
    /// The stack's error, unchanged ([`StackIv::solve`]).
    pub fn operating_point(&self, defects: &[u32]) -> Result<IvPoint, StackError> {
        self.stack.solve(
            &StackState {
                defects,
                spot: None,
            },
            stack::Drive::Current {
                i_target: self.i_target,
                v_max: self.v_max,
            },
        )
    }

    fn drive_from(&self, point: &IvPoint) -> Drive {
        Drive::new(self.temperature)
            .with_voltage(point.v_c)
            .with_field(point.v_c / self.oxide_thickness)
            .with_current_density(self.current_density)
    }
}

impl Stress for ConstantCurrent<'_> {
    /// The defect-free drive for `defects = 0`.
    ///
    /// # Panics
    ///
    /// For `defects > 0`: the stack needs the defect cells, so use
    /// [`Stress::drive_at`] or [`Stress::try_drive_at`] (the integrator
    /// does).
    fn drive(&self, _t: f64, defects: u32) -> Drive {
        assert!(
            defects == 0,
            "ConstantCurrent needs the defect cells; call drive_at or try_drive_at"
        );
        self.fresh
    }

    /// # Panics
    ///
    /// Where [`Stress::try_drive_at`] returns an error.
    fn drive_at(&self, t: f64, defects: &[u32]) -> Drive {
        self.try_drive_at(t, defects)
            .unwrap_or_else(|e| panic!("{e}"))
    }

    fn try_drive_at(&self, _t: f64, defects: &[u32]) -> Result<Drive, StressFailure> {
        if defects.is_empty() {
            return Ok(self.fresh);
        }
        self.operating_point(defects)
            .map(|p| self.drive_from(&p))
            .map_err(|_| StressFailure::NoOperatingPoint {
                defects: u32::try_from(defects.len()).unwrap_or(u32::MAX),
            })
    }

    fn is_state_dependent(&self) -> bool {
        true
    }

    /// True: the drive changes only at defect events.
    fn is_piecewise_constant(&self) -> bool {
        true
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn constructors_refuse_bad_inputs() {
        let name = |r: Result<ConstantVoltage, InvalidParameter>| r.unwrap_err().name;
        assert_eq!(name(ConstantVoltage::try_new(-1.0, 2e-9, 300.0)), "V");
        assert_eq!(name(ConstantVoltage::try_new(f64::NAN, 2e-9, 300.0)), "V");
        assert_eq!(name(ConstantVoltage::try_new(1.0, 0.0, 300.0)), "t_ox");
        assert_eq!(name(ConstantVoltage::try_new(1.0, 2e-9, 0.0)), "T");
        let cv = ConstantVoltage::new(1.0, 2e-9, 300.0);
        assert_eq!(cv.try_with_current_density(-1.0).unwrap_err().name, "J");
        let name = |r: Result<VoltageRamp, InvalidParameter>| r.unwrap_err().name;
        assert_eq!(name(VoltageRamp::try_new(-1.0, 1.0, 2e-9, 300.0)), "V0");
        assert_eq!(name(VoltageRamp::try_new(1.0, -1.0, 2e-9, 300.0)), "R");
        assert_eq!(
            name(VoltageRamp::try_new(1.0, f64::INFINITY, 2e-9, 300.0)),
            "R"
        );
        assert_eq!(name(VoltageRamp::try_new(1.0, 1.0, -2e-9, 300.0)), "t_ox");
        let ramp = VoltageRamp::new(1.0, 1.0, 2e-9, 300.0);
        assert_eq!(
            ramp.try_with_current_density(f64::NAN).unwrap_err().name,
            "J"
        );
    }

    #[test]
    fn current_density_is_set_at_every_time_or_at_none() {
        let times = [0.0, 1e-9, 0.5, 1.0, 1e3, 1e9];
        let cv = ConstantVoltage::new(2.0, 2e-9, 300.0);
        let ramp = VoltageRamp::new(2.0, 0.1, 2e-9, 300.0);
        for (j, want) in [(None, None), (Some(4.0), Some(4.0))] {
            let (cv, ramp) = match j {
                Some(j) => (cv.with_current_density(j), ramp.with_current_density(j)),
                None => (cv, ramp),
            };
            for &t in &times {
                for n in [0, 7] {
                    assert_eq!(cv.drive(t, n).current_density, want);
                    assert_eq!(Stress::drive(&ramp, t, n).current_density, want);
                }
            }
        }
    }

    fn shunt_stack() -> StackIv {
        use crate::conduction::stack::SeriesCircuit;
        use crate::conduction::{
            ColumnDefect, Conduction, ConductionError, ConductionLayer, PotentialProfile,
        };
        use crate::fields::Layer;
        use crate::lattice::Lattice;
        use crate::parameter::{Parameter, Source};
        /// Test fixture: an ohmic column, `J = 1e16 |V|` A/m².
        struct Ohmic;
        impl Conduction for Ohmic {
            fn current_density_checked(
                &self,
                profile: &PotentialProfile,
                _defects: &[ColumnDefect],
                _temperature: f64,
            ) -> Result<f64, ConductionError> {
                Ok(1e16 * profile.applied_voltage().abs())
            }
        }
        let p = |v, u| Parameter::new(v, u, Source::Assumed, None);
        let lattice =
            Lattice::from_parameters(p(1e-9, "m"), p(4e-18, "m^2"), p(2e-9, "m")).unwrap();
        let layer = ConductionLayer::from_ev(
            Layer::new(2e-9, 3.9),
            3.0,
            Source::Assumed,
            0.5,
            Source::Assumed,
        )
        .unwrap();
        let circuit = SeriesCircuit::new(p(0.0, "ohm"), p(0.0, "S")).unwrap();
        StackIv::new(vec![layer], lattice, vec![Box::new(Ohmic)], 300.0, circuit).unwrap()
    }

    #[test]
    fn constant_current_drive_fields() {
        // Four columns of 1 nm^2: I = 4e-18 * 1e16 * V = 0.04 V A.
        let s = shunt_stack();
        let cc = ConstantCurrent::new(&s, 0.02, 1.0, 2e-9, 300.0);
        let d = cc.drive(0.0, 0);
        let v = d.voltage.unwrap();
        assert!((v - 0.5).abs() < 1e-12, "{v}");
        assert_eq!(d.field, Some(v / 2e-9));
        assert_eq!(d.current_density, Some(0.02 / 4e-18));
        assert_eq!(cc.current_density().to_bits(), (0.02_f64 / 4e-18).to_bits());
        assert_eq!(d.temperature, 300.0);
        assert!(cc.is_state_dependent() && cc.is_piecewise_constant());
        assert!(cc.breakpoints().is_empty());
        // The ohmic fixture ignores defects, so the drive is the same.
        assert_eq!(cc.try_drive_at(1.0, &[0, 5]), Ok(d));
        // A bad cell is a failure, not a panic.
        assert_eq!(
            cc.try_drive_at(1.0, &[99]),
            Err(StressFailure::NoOperatingPoint { defects: 1 })
        );
    }

    #[test]
    fn constant_current_constructor_errors() {
        let s = shunt_stack();
        let err = ConstantCurrent::try_new(&s, 0.1, 1.0, 2e-9, 300.0).unwrap_err();
        assert!(matches!(
            err,
            ConstantCurrentError::Stack(StackError::TargetUnreachable { .. })
        ));
        assert!(err.to_string().contains("without defects"));
        let err = ConstantCurrent::try_new(&s, 0.01, 1.0, 2e-9, 301.0).unwrap_err();
        assert_eq!(
            err,
            ConstantCurrentError::Parameter(InvalidParameter {
                name: "T",
                reason: "must equal the stack's temperature"
            })
        );
    }

    #[test]
    #[should_panic(expected = "needs the defect cells")]
    fn constant_current_drive_needs_the_cells() {
        let s = shunt_stack();
        let cc = ConstantCurrent::new(&s, 0.01, 1.0, 2e-9, 300.0);
        let _ = cc.drive(0.0, 1);
    }

    #[test]
    fn breakdown_voltage_is_the_ramp_at_t_bd() {
        let ramp = VoltageRamp::new(1.5, 0.25, 2e-9, 300.0);
        let mut r = SampleResult {
            sample: 0,
            t_bd: Some(4.0),
            q_bd: None,
            defects: 1,
            last_defect: Some(0),
            out_of_range: Vec::new(),
            time_calibrated: false,
            stress_failure: None,
        };
        assert_eq!(ramp.breakdown_voltage(&r), Some(2.5));
        r.t_bd = None;
        assert_eq!(ramp.breakdown_voltage(&r), None);
    }
}
