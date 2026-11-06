//! The M2 stress modes: constant voltage and voltage ramp.
//!
//! Design: `docs/design/m2-kinetics.md`, section 6. A stress mode is an
//! [`integrator::Stress`](crate::integrator::Stress): it supplies the
//! [`Drive`] every cell sees at time `t` (uniform in M2) and, for a separable
//! law, the cumulative factor `Γ(t) = ∫₀ᵗ g(t′) dt′` that the integrator's
//! exact time change inverts (note section 5.2). Constant current is not
//! here: it needs the stack's `J(V)` and is built in M4 (#45, decision #39).
//!
//! # What is held fixed
//!
//! | Mode | Held fixed | Moves |
//! |---|---|---|
//! | [`ConstantVoltage`] | `V`, `T` (and the static `J`, if set) | nothing in M2 |
//! | [`VoltageRamp`] | ramp rate `R = dV/dt`, `T` (and the static `J`, if set) | `V(t) = V₀ + R t` |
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

pub mod schedule;

use crate::integrator::{SampleResult, Stress};
use crate::kinetics::power_law::PowerLaw;
use crate::kinetics::thermochemical_e::ThermochemicalE;
use crate::kinetics::{Drive, GenerationRate, InvalidParameter};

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
        };
        assert_eq!(ramp.breakdown_voltage(&r), Some(2.5));
        r.t_bd = None;
        assert_eq!(ramp.breakdown_voltage(&r), None);
    }
}
