//! The impact-damage model of breakdown in a low-k inter-level dielectric
//! (Lloyd et al. 2006), as a field-driven [`GenerationRate`].
//!
//! Design: `docs/design/m2-kinetics.md`, sections 2.6 and 3.
//!
//! # Source and verification status
//!
//! J. R. Lloyd, C. E. Murray, S. Ponoth, S. Cohen and E. Liniger, "The
//! effect of Cu diffusion on the TDDB behavior in a low-k interlevel
//! dielectrics," Microelectron. Reliab. 46, 1643 (2006),
//! doi:10.1016/j.microrel.2006.08.003 (key [`LLOYD2006`]). **\[read\]** for
//! #372: all five pages (pp. 1643–1647). Eq. (2) was checked on the page
//! image, where the text layer loses the radicals; Fig. 3 was read from
//! the figure's own vector data.
//!
//! # Equations, as the paper prints them
//!
//! The time to failure `t_f` follows from a defect-generation rate `R`
//! (p. 1645):
//!
//! ```text
//! N_f − N_0 = ∫₀^{t_f} R dt                              Eq. (1)
//! R = A Φ exp(γ √Φ − a/Φ)                               Eq. (2)
//! ```
//!
//! `Φ` is the electric field and `A`, `γ` and `a` (the paper's `α`, "a
//! model parameter representing the damage induced by the colliding
//! electrons") are constants. At a constant field, Eq. (1) gives
//! `t_f = (N_f − N_0) / R`.
//!
//! # The law in this crate's notation
//!
//! With `E` the field magnitude and `R` the rate of one vacant cell:
//!
//! ```text
//! R(E)    = A · E · exp(γ √E − a / E)
//! t_f(E)  ∝ E^(−1) · exp(−γ √E + a / E)
//! ln AF   = ln(E / E_ref) + γ (√E − √E_ref) + a (1/E_ref − 1/E)
//! ```
//!
//! The per-cell rate is `λ = λ_ref · AF` (note, section 3); `A` and
//! `N_f − N_0` cancel. The field dependence the paper states for this
//! form is the pair of terms in the exponent: "the failure time depends on
//! `e^−√E` at higher voltages" (p. 1644) and, of the `a/Φ` term,
//! "the second term in the equation dominates at low voltages" (p. 1645).
//! The two are equal at [`ImpactDamage::crossover_field`].
//!
//! # What the paper states for the slope, and what was checked
//!
//! The paper gives no value of `A`, `γ` or `a`. Its Fig. 3 (p. 1645) is
//! a simulation with unstated constants: the impact-damage, √E and E
//! models fitted to "simulated data taken between 2 and 5 MV/cm" and
//! extrapolated to lower fields. The nine square markers of its
//! impact-damage curve follow Eq. (1) with Eq. (2), `log10 MTF = c −
//! log10 E − γ' √E + a'/E`, within 0.04 decade over 31 decades of
//! arbitrary time-to-failure units, with `γ = 1.3865e-3 (m/V)^(1/2)` and
//! `a = 2.947e9 V/m`. The tests use these figure-read constants and
//! reproduce the markers within 0.05 decade. They are the constants of an
//! illustration, not material data, and are not shipped as library
//! constants.
//!
//! # Temperature
//!
//! Eq. (2) reads no temperature, so the rate does not depend on it. The
//! paper's Cu-diffusion extension (its Eqs. (3)–(8b): the effective
//! spacing shrinks as Cu drifts, which flattens the lifetime curve at low
//! field and removes the long low-field lifetimes of Eq. (2) alone)
//! depends on the stress history and is not modelled here.
//!
//! # Drive
//!
//! [`DriveKind::Field`]: the law reads [`Drive::field`] as the field
//! magnitude. For `E ≤ 0` (or NaN) the rate is `0.0`, the limit of
//! `A E exp(−a/E)` as `E → 0⁺`.
//!
//! # Example
//!
//! ```
//! use frenkel::kinetics::impact_damage::ImpactDamage;
//! use frenkel::kinetics::{Drive, GenerationRate};
//! use frenkel::parameter::Parameter;
//!
//! // Illustrative constants, assumed: the paper states none.
//! let law = ImpactDamage::new(
//!     Parameter::assumed(1.0e-6, "1/s"),
//!     Parameter::assumed(4.0e8, "V/m"),
//!     Parameter::assumed(1.0e-3, "(m/V)^(1/2)"),
//!     Parameter::assumed(3.0e9, "V/m"),
//! )
//! .unwrap();
//!
//! // The rate rises with the field, and is the same at every temperature.
//! let at = |e| law.rate(&Drive::new(300.0).with_field(e));
//! assert!(at(2.0e8) < at(4.0e8) && at(4.0e8) < at(5.0e8));
//! assert_eq!(at(5.0e8), law.rate(&Drive::new(500.0).with_field(5.0e8)));
//! ```
//!
//! # Reference
//!
//! - Lloyd et al., Microelectron. Reliab. 46, 1643 (2006),
//!   doi:10.1016/j.microrel.2006.08.003. Citation mark \[read\].

use super::{
    Bounds, Drive, DriveKind, GenerationRate, InvalidParameter, NamedParameter, TemperatureScaling,
    Validity,
};
use crate::parameter::Parameter;

/// Citation key of Lloyd et al., Microelectron. Reliab. 46, 1643 (2006).
/// It appears verbatim in the Source cell of each cited row in
/// `docs/data-provenance.md`.
pub const LLOYD2006: &str = "doi:10.1016/j.microrel.2006.08.003";

/// The field range over which the paper compares the impact-damage model
/// with data: the "simulated data taken between 2 and 5 MV/cm" of its
/// Fig. 3 (p. 1645), 2.0e8 to 5.0e8 V/m. The paper's own stress ran at
/// 4.0 to 6.6 MV/cm (abstract). A range of the paper's data and
/// illustration, not a proven limit of the law.
pub const TDDB_FIELD_RANGE: Validity = Validity {
    field: Bounds::new(Some(2.0e8), Some(5.0e8)),
    ..Validity::UNBOUNDED
};

/// Index, symbol and unit of each parameter, in the order of
/// [`ImpactDamage::new`] and [`GenerationRate::parameters`].
const NAMES: [(&str, &str); 4] = [
    ("lambda_ref", "1/s"),
    ("E_ref", "V/m"),
    ("gamma", "(m/V)^(1/2)"),
    ("a", "V/m"),
];

/// The impact-damage model (Lloyd et al. 2006) as a [`GenerationRate`]
/// driven by the field magnitude.
///
/// See the module documentation for the equations, their verification
/// status and where the parameters come from.
#[derive(Debug, Clone, PartialEq)]
pub struct ImpactDamage {
    params: [NamedParameter; 4],
    validity: Validity,
}

impl ImpactDamage {
    /// Builds the law from its parameters.
    ///
    /// - `lambda_ref`: rate per vacant cell at the reference field, 1/s,
    ///   non-negative. Calibration constant, `Assumed` until M11 (note,
    ///   section 3).
    /// - `field_ref` (`E_ref`): reference field, V/m, positive.
    /// - `gamma` (`γ`): coefficient of `√E` in the exponent, in
    ///   `(m/V)^(1/2)`, positive. The paper's constant of Eq. (2); it
    ///   states no value.
    /// - `a` (`α`): coefficient of `1/E` in the exponent, V/m, positive.
    ///   The paper's "damage induced by the colliding electrons".
    ///
    /// The unit label of each parameter must be the one given, so a value
    /// in other units is refused rather than silently misread.
    ///
    /// The validity starts as [`ImpactDamage::model_validity`]; replace it
    /// with [`ImpactDamage::with_validity`], for example with
    /// [`TDDB_FIELD_RANGE`].
    ///
    /// # Errors
    ///
    /// [`InvalidParameter`] names the first parameter, in the order above,
    /// whose unit label is wrong or whose sign is not as stated.
    pub fn new(
        lambda_ref: Parameter,
        field_ref: Parameter,
        gamma: Parameter,
        a: Parameter,
    ) -> Result<Self, InvalidParameter> {
        let values = [lambda_ref, field_ref, gamma, a];
        // Sign each value must have: lambda_ref >= 0, the rest > 0.
        let sign_ok = [
            lambda_ref.value() >= 0.0,
            field_ref.value() > 0.0,
            gamma.value() > 0.0,
            a.value() > 0.0,
        ];
        for ((&(name, unit), parameter), ok) in NAMES.iter().zip(&values).zip(sign_ok) {
            if parameter.unit() != unit {
                return Err(InvalidParameter {
                    name,
                    reason: "unit label differs from the SI unit the law expects",
                });
            }
            if !ok {
                return Err(InvalidParameter {
                    name,
                    reason: if name == "lambda_ref" {
                        "must not be negative"
                    } else {
                        "must be positive"
                    },
                });
            }
        }
        let params = [0, 1, 2, 3].map(|i| NamedParameter {
            name: NAMES[i].0,
            parameter: values[i],
        });
        let mut law = Self {
            params,
            validity: Validity::UNBOUNDED,
        };
        law.validity = law.model_validity();
        Ok(law)
    }

    /// Replaces the validity limits, for example with
    /// [`TDDB_FIELD_RANGE`] (the field range of the paper's Fig. 3) or a
    /// caller's own cited range. The new limits replace the form's own
    /// limits of [`ImpactDamage::model_validity`] rather than narrow them.
    #[must_use]
    pub const fn with_validity(mut self, validity: Validity) -> Self {
        self.validity = validity;
        self
    }

    /// The limits the model's own form imposes, with no tested range taken
    /// from the paper: field strictly positive (the smallest positive `f64`
    /// as an inclusive lower bound), since `R = A E exp(−a/E)` is `0` at
    /// `E = 0`, which is no stress. Temperature, voltage, current density
    /// and oxide thickness are unbounded: the law does not read them.
    #[must_use]
    pub const fn model_validity(&self) -> Validity {
        Validity {
            field: Bounds::new(Some(f64::MIN_POSITIVE), None),
            ..Validity::UNBOUNDED
        }
    }

    fn value(&self, i: usize) -> f64 {
        self.params[i].parameter.value()
    }

    /// `ln AF` for field magnitude `field` (V/m), relative to the
    /// reference field. `-∞` at `field = 0`, where the rate vanishes.
    #[must_use]
    pub fn ln_acceleration(&self, field: f64) -> f64 {
        let e_ref = self.value(1);
        (field / e_ref).ln()
            + self.value(2) * (field.sqrt() - e_ref.sqrt())
            + self.value(3) * (1.0 / e_ref - 1.0 / field)
    }

    /// The acceleration factor `AF = R(E) / R(E_ref)` (note, section 3),
    /// dimensionless. `0.0` for a field that is negative, zero or NaN.
    ///
    /// The result is finite while `ln AF < ln f64::MAX ≈ 709`; a drive far
    /// outside [`GenerationRate::validity`] can exceed it.
    #[must_use]
    pub fn acceleration_factor(&self, field: f64) -> f64 {
        if field.is_nan() || field <= 0.0 {
            return 0.0;
        }
        self.ln_acceleration(field).exp()
    }

    /// The field at which the two terms of the exponent are equal,
    /// `γ √E = a / E`, that is `(a / γ)^(2/3)`, in V/m. Above it the `√E`
    /// term dominates, below it the `1/E` term (p. 1644 and p. 1645).
    /// This crate's derived quantity: the paper writes the two regimes in
    /// words and gives no constants.
    #[must_use]
    pub fn crossover_field(&self) -> f64 {
        (self.value(3) / self.value(2)).powf(2.0 / 3.0)
    }
}

impl GenerationRate for ImpactDamage {
    fn name(&self) -> &'static str {
        "impact-damage"
    }

    fn drive_kind(&self) -> DriveKind {
        DriveKind::Field
    }

    /// `λ_ref · AF(E)`, 1/s. Reads [`Drive::field`] as the field
    /// magnitude; [`Drive::temperature`] is not read.
    ///
    /// # Panics
    ///
    /// If [`Drive::field`] is `None`, which [`DriveKind::check`] rules out.
    fn rate(&self, drive: &Drive) -> f64 {
        let field = drive.field.expect("checked by DriveKind::check");
        self.value(0) * self.acceleration_factor(field)
    }

    /// True under the M2 contract: the law does not read
    /// [`Drive::current_density`], so for a field uniform over the cells
    /// its rate is `g(t)` with `shape ≡ 1`. It makes no per-cell claim:
    /// `exp(γ (√(c E) − √E))` is not `h(c) · g(t)` for differing cell
    /// factors `c`.
    fn is_separable(&self) -> bool {
        true
    }

    /// `Arrhenius { activation_energy: 0.0 }`: the rate reads no
    /// temperature (module documentation), so a per-cell temperature gives
    /// every cell the weight `1` (issue #66). Monotonicity in `T` is not
    /// declared: the rate is `0` at zero field.
    fn temperature_scaling(&self) -> TemperatureScaling {
        TemperatureScaling::Arrhenius {
            activation_energy: 0.0,
        }
    }

    fn parameters(&self) -> &[NamedParameter] {
        &self.params
    }

    fn validity(&self) -> Validity {
        self.validity
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::constants::BOLTZMANN;
    use crate::kinetics::sqrt_e::{IonFlux, SqrtE};
    use crate::kinetics::Quantity;
    use crate::parameter::Source;
    use crate::testing::within_ref as close;

    // Illustrative numbers, not material data (all `Assumed`), chosen so
    // the expected values work out by hand: with E = φ · (1 MV/cm),
    // γ √E = √φ and a / E = 5 / φ, for E_ref = 2 MV/cm.
    const LAMBDA_REF: f64 = 1.0e-6;
    const E_REF: f64 = 2.0e8;
    const GAMMA: f64 = 1.0e-4;
    const A: f64 = 5.0e8;
    const GAMMA_UNIT: &str = "(m/V)^(1/2)";
    const MV_CM: f64 = 1.0e8;

    fn law() -> ImpactDamage {
        ImpactDamage::new(
            Parameter::assumed(LAMBDA_REF, "1/s"),
            Parameter::assumed(E_REF, "V/m"),
            Parameter::assumed(GAMMA, GAMMA_UNIT),
            Parameter::assumed(A, "V/m"),
        )
        .unwrap()
    }

    fn ln_af(law: &ImpactDamage, e: f64) -> f64 {
        let drive = Drive::new(300.0).with_field(e);
        law.drive_kind().check(&drive).unwrap();
        (law.rate(&drive) / LAMBDA_REF).ln()
    }

    #[test]
    fn identity_drive_and_separability() {
        let law = law();
        assert_eq!(law.name(), "impact-damage");
        assert_eq!(law.drive_kind(), DriveKind::Field);
        assert!(law.is_separable());
        assert_eq!(law.field_scaling(), crate::kinetics::FieldScaling::General);
        assert!(!law.monotone_in_temperature());
        let bare = Drive::new(300.0).with_field(4.0e8);
        let full = bare.with_voltage(40.0).with_current_density(1.0e4);
        law.drive_kind().check(&bare).unwrap();
        assert_eq!(law.rate(&bare), law.rate(&full));
        let boxed: Box<dyn GenerationRate> = Box::new(law);
        assert!(boxed.rate(&bare).is_finite());
    }

    // Eq. (2) reads no temperature: the rate is the same at every T, which
    // is the Arrhenius declaration with E_a = 0.
    #[test]
    fn temperature_is_not_read_and_the_helper_agrees() {
        let law = law();
        assert_eq!(
            law.temperature_scaling(),
            TemperatureScaling::Arrhenius {
                activation_energy: 0.0
            }
        );
        let drives = [2.0e8, 4.0e8, 6.0e8].map(|e| Drive::new(300.0).with_field(e));
        crate::kinetics::tests::assert_declared_temperature_scaling(&law, &drives);
        for e in [2.0e8, 4.0e8, 6.0e8] {
            assert_eq!(
                law.rate(&Drive::new(200.0).with_field(e)),
                law.rate(&Drive::new(600.0).with_field(e))
            );
        }
    }

    #[test]
    fn parameters_are_named_and_assumed() {
        let law = law();
        let names: Vec<_> = law.parameters().iter().map(|p| p.name).collect();
        assert_eq!(names, ["lambda_ref", "E_ref", "gamma", "a"]);
        let units: Vec<_> = law
            .parameters()
            .iter()
            .map(|p| p.parameter.unit())
            .collect();
        assert_eq!(units, ["1/s", "V/m", GAMMA_UNIT, "V/m"]);
        let values: Vec<_> = law
            .parameters()
            .iter()
            .map(|p| p.parameter.value())
            .collect();
        assert_eq!(values, [LAMBDA_REF, E_REF, GAMMA, A]);
        assert!(law.parameters().iter().all(|p| p.parameter.is_assumed()));
    }

    #[test]
    fn af_is_one_at_the_reference_field() {
        let law = law();
        assert!(close(
            law.rate(&Drive::new(300.0).with_field(E_REF)),
            LAMBDA_REF,
            1e-12
        ));
        assert!(law.ln_acceleration(E_REF).abs() < 1e-12);
    }

    // Eq. (2) with note section 3:
    // ln AF = ln(φ/2) + (√φ − √2) + 5 (1/2 − 1/φ), for E = φ MV/cm.
    #[test]
    fn hand_worked_acceleration_factors() {
        let law = law();
        let expected =
            |phi: f64| (phi / 2.0).ln() + (phi.sqrt() - 2.0f64.sqrt()) + 5.0 * (0.5 - 1.0 / phi);
        assert!(close(expected(4.0), 2.528_933_6, 1e-6));
        assert!(close(expected(8.0), 4.675_508_0, 1e-6));
        assert!(close(expected(1.0), -3.607_360_8, 1e-6));
        assert!(close(expected(0.5), -9.593_401_2, 1e-6));
        for phi in [0.5, 1.0, 4.0, 8.0] {
            let got = ln_af(&law, phi * MV_CM);
            assert!(close(got, expected(phi), 1e-12), "φ = {phi}: {got}");
        }
    }

    // Eq. (1) at a constant field: t_f = (N_f − N_0) / R, so the lifetime
    // ratio between two fields is the inverse rate ratio.
    #[test]
    fn lifetime_is_the_inverse_rate() {
        let law = law();
        let (e1, e2) = (1.0 * MV_CM, 4.0 * MV_CM);
        let expected =
            |phi: f64| -(phi / 2.0).ln() - (phi.sqrt() - 2.0f64.sqrt()) - 5.0 * (0.5 - 1.0 / phi);
        let ln_t1 = expected(1.0);
        let ln_t2 = expected(4.0);
        assert!(close(
            -(ln_af(&law, e1) - ln_af(&law, e2)),
            ln_t1 - ln_t2,
            1e-12
        ));
        // At the reference field the lifetime ratio is 1 for any drive.
        assert!((-(ln_af(&law, e2) - ln_af(&law, e2))).abs() < 1e-12);
    }

    // "the failure time depends on e-√E at higher voltages" (p. 1644) and
    // "the second term in the equation dominates at low voltages" (p. 1645):
    // the exponent of t_f is −γ √E + a/E. The terms are equal at the
    // crossover field (a/γ)^(2/3); away from it one or the other dominates
    // as (E/E_x)^(3/2).
    #[test]
    fn sqrt_e_term_dominates_above_the_crossover_and_inverse_field_below() {
        let law = law();
        let crossover = law.crossover_field();
        assert!(close(crossover, (A / GAMMA).powf(2.0 / 3.0), 1e-12));
        let sqrt_term = |e: f64| GAMMA * e.sqrt();
        let inverse_term = |e: f64| A / e;
        assert!(close(sqrt_term(crossover), inverse_term(crossover), 1e-12));
        for factor in [4.0, 8.0, 27.0] {
            let above = factor * crossover;
            assert!(close(
                sqrt_term(above) / inverse_term(above),
                factor.powf(1.5),
                1e-12
            ));
            let below = crossover / factor;
            assert!(close(
                inverse_term(below) / sqrt_term(below),
                factor.powf(1.5),
                1e-12
            ));
        }
        // The local slope of ln t_f against √E is −γ − 2/√E − 2a/E^(3/2):
        // the √E term's −γ, the E^(−1) prefactor's −2/√E and the 1/E term's
        // −2a/E^(3/2). The lifetime falls with the field everywhere.
        let ln_t = |e: f64| -law.ln_acceleration(e);
        let slope = |e: f64| {
            let h = e * 1e-5;
            (ln_t(e + h) - ln_t(e - h)) / ((e + h).sqrt() - (e - h).sqrt())
        };
        for e in [crossover, 4.0 * crossover, 8.0 * crossover, crossover / 8.0] {
            assert!(
                close(
                    slope(e),
                    -GAMMA - 2.0 / e.sqrt() - 2.0 * A / e.powf(1.5),
                    1e-6
                ),
                "{e}"
            );
            assert!(slope(e) < 0.0);
        }
    }

    // The rate rises with the field at every field: d(ln AF)/dE =
    // 1/E + γ/(2√E) + a/E² > 0.
    #[test]
    fn rate_rises_with_the_field() {
        let law = law();
        let rates: Vec<f64> = (0..=20)
            .map(|i| law.rate(&Drive::new(300.0).with_field(0.1e8 * 1.25f64.powi(i))))
            .collect();
        assert!(rates.windows(2).all(|w| w[1] > w[0]), "{rates:?}");
        assert!(rates.iter().all(|r| r.is_finite() && *r >= 0.0));
    }

    #[test]
    fn zero_and_negative_field_give_no_rate_and_are_flagged() {
        let law = law();
        for e in [0.0, -1.0e8, f64::NAN] {
            assert_eq!(law.rate(&Drive::new(300.0).with_field(e)), 0.0);
        }
        assert_eq!(law.ln_acceleration(0.0), f64::NEG_INFINITY);
        let flagged = |d: Drive| {
            law.validity()
                .check(&d)
                .iter()
                .map(|o| o.quantity)
                .collect::<Vec<_>>()
        };
        assert_eq!(
            flagged(Drive::new(300.0).with_field(0.0)),
            [Quantity::Field]
        );
        assert_eq!(
            flagged(Drive::new(300.0).with_field(-1.0e8)),
            [Quantity::Field]
        );
        assert!(flagged(Drive::new(0.0).with_field(1.0e8)).is_empty());
        assert!(law.validity().check_thickness(1.0e-6).is_none());
    }

    #[test]
    fn caller_supplied_validity_is_reported() {
        let law = law().with_validity(TDDB_FIELD_RANGE);
        assert_eq!(law.validity(), TDDB_FIELD_RANGE);
        assert!(law
            .validity()
            .check(&Drive::new(300.0).with_field(4.0e8))
            .is_empty());
        assert!(law
            .validity()
            .check(&Drive::new(300.0).with_field(0.5e8))
            .iter()
            .any(|o| o.quantity == Quantity::Field && o.value == 0.5e8));
    }

    #[test]
    fn invalid_parameters_are_rejected() {
        let assumed = Parameter::assumed;
        let build = |lambda: f64, e_ref: f64, gamma: Parameter, a: Parameter| {
            ImpactDamage::new(assumed(lambda, "1/s"), assumed(e_ref, "V/m"), gamma, a)
        };
        let gamma = assumed(GAMMA, GAMMA_UNIT);
        let a = assumed(A, "V/m");
        assert!(build(LAMBDA_REF, E_REF, gamma, a).is_ok());
        // Wrong unit labels are refused, not misread.
        assert!(matches!(
            build(LAMBDA_REF, E_REF, assumed(GAMMA, "(V/m)^(1/2)"), a),
            Err(InvalidParameter { name: "gamma", .. })
        ));
        assert!(matches!(
            build(LAMBDA_REF, E_REF, gamma, assumed(A, "MV/cm")),
            Err(InvalidParameter { name: "a", .. })
        ));
        // Signs: lambda_ref >= 0, the rest > 0. `Parameter` itself refuses
        // NaN and infinities.
        assert!(build(-1.0, E_REF, gamma, a).is_err());
        assert!(build(LAMBDA_REF, 0.0, gamma, a).is_err());
        assert!(build(LAMBDA_REF, -E_REF, gamma, a).is_err());
        assert!(build(LAMBDA_REF, E_REF, assumed(0.0, GAMMA_UNIT), a).is_err());
        assert!(build(LAMBDA_REF, E_REF, gamma, assumed(0.0, "V/m")).is_err());
        // lambda_ref = 0 is allowed and gives no generation.
        let off = build(0.0, E_REF, gamma, a).unwrap();
        assert_eq!(off.rate(&Drive::new(300.0).with_field(4.0e8)), 0.0);
    }

    // Lloyd et al. 2006, Fig. 3 (p. 1645): the Impact Model curve. The
    // paper states no constants; its curve is nine square markers at 0.5
    // to 4 MV/cm on a log scale from 1e-5 to 1e35 (arbitrary MTF units).
    // Read from the figure's vector data, in (MV/cm, log10 MTF):
    const FIG_3: [(f64, f64); 9] = [
        (0.5058, 31.946),
        (0.6072, 27.255),
        (0.7079, 23.823),
        (0.8067, 21.154),
        (0.9079, 19.024),
        (1.0090, 17.279),
        (2.0128, 8.159),
        (3.0144, 3.937),
        (4.0179, 1.151),
    ];
    // A least-squares fit of Eq. (1) with Eq. (2) to those markers, in the
    // law's units: `ln t_f = c − ln E − γ √E + a/E`. Largest residual
    // 0.036 decade.
    const FIG_3_GAMMA: f64 = 1.38646e-3;
    const FIG_3_A: f64 = 2.94700e9;

    fn fig_3_law() -> ImpactDamage {
        ImpactDamage::new(
            Parameter::assumed(LAMBDA_REF, "1/s"),
            Parameter::assumed(FIG_3[8].0 * MV_CM, "V/m"),
            Parameter::assumed(FIG_3_GAMMA, GAMMA_UNIT),
            Parameter::assumed(FIG_3_A, "V/m"),
        )
        .unwrap()
    }

    /// `log10` of the lifetime of `law` at `field`, relative to its
    /// value at the reference field.
    fn log_lifetime_ratio(law: &ImpactDamage, field: f64) -> f64 {
        -law.ln_acceleration(field) / std::f64::consts::LN_10
    }

    // The law with the figure-read constants reproduces the nine markers
    // of Fig. 3 within 0.05 decade (the largest residual is 0.036).
    #[test]
    fn lloyd_2006_fig_3_impact_model_curve() {
        let law = fig_3_law();
        let (e_ref, log_ref) = FIG_3[8];
        assert_eq!(law.parameters()[1].parameter.value(), e_ref * MV_CM);
        for &(e_mv_cm, log_mtf) in &FIG_3 {
            let got = log_lifetime_ratio(&law, e_mv_cm * MV_CM);
            assert!(
                (got - (log_mtf - log_ref)).abs() <= 0.05,
                "{e_mv_cm} MV/cm: {got} vs {}",
                log_mtf - log_ref
            );
        }
        // The exponent's crossover for these constants is 1.65 MV/cm.
        assert!(close(law.crossover_field(), 1.6525e8, 1e-3));
    }

    // Lloyd et al. 2006, p. 1645 and Fig. 3: the impact-damage, √E and E
    // models "all fit the data quite well at the higher fields typically
    // used in TDDB experiments, but differ by orders of magnitude at use
    // conditions below 1 MV/cm". With the constants read from Fig. 3 for
    // its two other curves (`log10 MTF = 23.693 − 11.744 √E` and
    // `14.226 − 3.335 E`, E in MV/cm), the impact-damage and √E curves
    // are within 0.7 decade of each other from 2 to 5 MV/cm and 4.5
    // decades apart at 1 MV/cm, 16 at 0.5 MV/cm.
    #[test]
    fn lloyd_2006_fig_3_impact_and_sqrt_e_diverge_below_1_mv_cm() {
        let impact = fig_3_law();
        let e_ref = FIG_3[8].0 * MV_CM;
        // The √E curve of Fig. 3: slope 11.744 decades per √(MV/cm).
        let t_ref = 300.0;
        let g = 11.744 * std::f64::consts::LN_10 / 1.0e4 * BOLTZMANN.value() * t_ref;
        let sqrt_e = SqrtE::new(
            Parameter::assumed(LAMBDA_REF, "1/s"),
            Parameter::assumed(e_ref, "V/m"),
            Parameter::assumed(t_ref, "K"),
            Parameter::assumed(BOLTZMANN.value() * t_ref, "J"),
            Parameter::assumed(g, "J (m/V)^(1/2)"),
        )
        .unwrap();
        assert_eq!(sqrt_e.ion_flux(), IonFlux::Schottky);
        let sqrt_e_log_ratio = |e: f64| -sqrt_e.ln_acceleration(e, t_ref) / std::f64::consts::LN_10;
        // The √E law reproduces its own curve's markers within 0.05 decade.
        for (e_mv_cm, log_mtf) in [
            (0.1061, 19.903),
            (1.0090, 11.894),
            (2.0128, 7.048),
            (4.0179, 0.152),
        ] {
            let got = sqrt_e_log_ratio(e_mv_cm * MV_CM);
            assert!((got - (log_mtf - 0.152)).abs() <= 0.05, "{e_mv_cm}: {got}");
        }
        // The lifetime of each law relative to the common reference field.
        let gap = |e_mv_cm: f64| {
            let e = e_mv_cm * MV_CM;
            log_lifetime_ratio(&impact, e) - sqrt_e_log_ratio(e)
        };
        for e_mv_cm in [2.0, 3.0, 4.0, 5.0] {
            assert!(
                gap(e_mv_cm).abs() < 1.0,
                "{e_mv_cm} MV/cm: {}",
                gap(e_mv_cm)
            );
        }
        assert!(gap(1.0) > 4.0, "{}", gap(1.0));
        assert!(gap(0.5) > 15.0, "{}", gap(0.5));
    }

    #[test]
    fn every_parameter_is_cited_formula_or_assumed_with_a_row() {
        let doc = include_str!("../../../../docs/data-provenance.md");
        let law = fig_3_law();
        for p in law.parameters() {
            let row = doc
                .lines()
                .find(|l| l.starts_with(&format!("| `ImpactDamage` `{}`", p.name)))
                .unwrap_or_else(|| panic!("no provenance row for {}", p.name));
            assert!(row.contains("impact_damage.rs"), "{row}");
            match p.parameter.source() {
                Source::Citation(key) => assert!(row.contains(key), "{row}"),
                Source::Formula(_) => assert!(row.contains("formula"), "{row}"),
                Source::Assumed => assert!(row.contains("assumed"), "{row}"),
            }
        }
        let row = doc
            .lines()
            .find(|l| l.starts_with("| `impact_damage::TDDB_FIELD_RANGE`"))
            .expect("no provenance row for TDDB_FIELD_RANGE");
        assert!(
            row.contains(LLOYD2006) && row.contains("impact_damage.rs"),
            "{row}"
        );
    }
}
