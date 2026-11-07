//! The thermochemical E model of field-driven defect generation.
//!
//! Source: J. W. McPherson and H. C. Mogul, "Underlying physics of the
//! thermochemical E model in describing low-field time-dependent dielectric
//! breakdown in SiO₂ thin films," J. Appl. Phys. 84, 1513 (1998),
//! doi:10.1063/1.368217. Design: `docs/design/m2-kinetics.md`, sections 2.1
//! and 3.
//!
//! # Verification status
//!
//! The full text could not be opened (publisher access refused, no open
//! copy) when this law was written. Only the abstract was read, so the
//! citation mark is **\[abstract\]** (`CONTRIBUTING.md`, "Citation marks"). No
//! equation number and no number is taken from the paper. The equations
//! below are **\[re-derived\]** from the mechanism the abstract states:
//! intrinsic defects carry a dipole that couples to the local field, and
//! this coupling lowers the activation energy of thermal bond breakage. The
//! abstract also states the two trends the tests check: for one defect type,
//! the field acceleration parameter `γ` goes as `1/T`, and the activation
//! energy falls linearly with field.
//!
//! # Equations
//!
//! A bond breaks thermally over a barrier that the dipole energy in the
//! local field lowers:
//!
//! ```text
//! ΔH(E_ox)   = ΔH₀ − p₀ E_loc,      E_loc = L E_ox
//! TF(E_ox,T) = A exp(ΔH(E_ox) / kT) = A exp(ΔH₀ / kT) exp(−γ E_ox)
//! γ(T)       = p_eff / kT,          p_eff = p₀ L
//! ```
//!
//! `p₀` is the dipole moment of the bond and `L` is the local-field factor.
//! For a Lorentz cavity in a dielectric of relative permittivity `κ`,
//! `L = (2 + κ)/3` \[textbook\]. Whether the paper uses exactly this form is
//! \[unchecked\], so `L` is a parameter and no relation to `κ` is coded.
//!
//! The per-cell rate is `λ = λ_ref · AF` with `AF = TF(E_ref, T_ref) /
//! TF(E_ox, T)` (note, section 3). The prefactor `A` cancels:
//!
//! ```text
//! ln AF = (ΔH₀ − p_eff E_ref) / (k T_ref) − (ΔH₀ − p_eff E_ox) / (k T)
//! ```
//!
//! `k` is [`crate::constants::BOLTZMANN`].
//!
//! # Parameters
//!
//! The law stores no numbers of its own. The caller supplies every
//! parameter as a [`Parameter`] with its source. With the paper unread, no
//! value of `ΔH₀`, `p₀` or `L` can be cited from it, so a caller's values
//! are `Assumed` unless they come from another source that was read.
//! `λ_ref` and the reference condition are `Assumed` until M6 calibrates
//! them (note, section 3).
//!
//! # Example
//!
//! ```
//! use frenkel::constants::BOLTZMANN;
//! use frenkel::kinetics::thermochemical_e::ThermochemicalE;
//! use frenkel::kinetics::{Drive, GenerationRate};
//! use frenkel::parameter::{Parameter, Source};
//!
//! let k = BOLTZMANN.value();
//! let p = |v, unit| Parameter::new(v, unit, Source::Assumed, None);
//! // Illustrative numbers, not material data.
//! let law = ThermochemicalE::new(
//!     p(1.0e-6, "1/s"),      // lambda_ref
//!     p(5.0e8, "V/m"),       // E_ref
//!     p(400.0, "K"),         // T_ref
//!     p(k * 2.0e4, "J"),     // dH0
//!     p(k * 1.0e-6, "C m"),  // p0
//!     p(1.0, "1"),           // L
//! )
//! .unwrap();
//! // At the reference condition the rate is lambda_ref.
//! let at_ref = law.rate(&Drive::new(400.0).with_field(5.0e8));
//! assert!((at_ref / 1.0e-6 - 1.0).abs() < 1e-12);
//! ```

use super::{Bounds, Drive, DriveKind, GenerationRate, NamedParameter, Validity};
use crate::constants::BOLTZMANN;
use crate::parameter::Parameter;

/// Index, symbol and unit of each parameter, in the order of
/// [`ThermochemicalE::new`] and [`GenerationRate::parameters`].
const NAMES: [(&str, &str); 6] = [
    ("lambda_ref", "1/s"),
    ("E_ref", "V/m"),
    ("T_ref", "K"),
    ("dH0", "J"),
    ("p0", "C m"),
    ("L", "1"),
];

pub use super::InvalidParameter;

/// The thermochemical E model (McPherson and Mogul 1998) as a
/// [`GenerationRate`] driven by the oxide field and temperature.
///
/// See the module documentation for the equations, their verification
/// status and where the parameters come from.
#[derive(Debug, Clone, PartialEq)]
pub struct ThermochemicalE {
    params: [NamedParameter; 6],
    validity: Validity,
}

impl ThermochemicalE {
    /// Builds the law from its parameters.
    ///
    /// - `lambda_ref`: rate per vacant cell at the reference condition, 1/s,
    ///   non-negative. Calibration constant, `Assumed` until M6 (note,
    ///   section 3).
    /// - `field_ref` (`E_ref`): reference oxide field, V/m.
    /// - `temperature_ref` (`T_ref`): reference temperature, K, positive.
    /// - `dh0` (`ΔH₀`): zero-field activation enthalpy of bond breakage, J,
    ///   positive.
    /// - `p0` (`p₀`): dipole moment of the bond, C m, positive.
    /// - `local_field_factor` (`L`): `E_loc = L E_ox`, dimensionless,
    ///   positive.
    ///
    /// The unit label of each parameter must be the one given above, so a
    /// value in eV or e·Å is refused rather than silently misread.
    ///
    /// The validity starts as [`ThermochemicalE::model_validity`]; replace it
    /// with [`ThermochemicalE::with_validity`] once the paper's tested ranges
    /// are known.
    ///
    /// # Errors
    ///
    /// [`InvalidParameter`] names the first parameter, in the order above,
    /// whose unit label is wrong or whose sign is not as stated.
    pub fn new(
        lambda_ref: Parameter,
        field_ref: Parameter,
        temperature_ref: Parameter,
        dh0: Parameter,
        p0: Parameter,
        local_field_factor: Parameter,
    ) -> Result<Self, InvalidParameter> {
        let values = [
            lambda_ref,
            field_ref,
            temperature_ref,
            dh0,
            p0,
            local_field_factor,
        ];
        // Sign each value must have: lambda_ref >= 0, E_ref any, the rest > 0.
        let sign_ok = [
            lambda_ref.value() >= 0.0,
            true,
            temperature_ref.value() > 0.0,
            dh0.value() > 0.0,
            p0.value() > 0.0,
            local_field_factor.value() > 0.0,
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
        let params = [0, 1, 2, 3, 4, 5].map(|i| NamedParameter {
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

    /// Replaces the validity limits, for example with the field,
    /// temperature and oxide-thickness ranges the paper tested.
    #[must_use]
    pub const fn with_validity(mut self, validity: Validity) -> Self {
        self.validity = validity;
        self
    }

    /// The limits the model's own form imposes, with nothing taken from the
    /// paper \[re-derived\]:
    ///
    /// - field `0 ≤ E_ox ≤ ΔH₀ / p_eff`: the law is written for the field
    ///   magnitude, and above the upper limit the lowered barrier
    ///   `ΔH₀ − p_eff E_ox` would be negative, which a thermally activated
    ///   picture cannot describe;
    /// - temperature `T > 0` (the smallest positive `f64` stands for the
    ///   exclusive limit, since [`Bounds`] are inclusive);
    /// - voltage, current density and oxide thickness unbounded, since the
    ///   law does not read them and the paper's thickness range is unread.
    #[must_use]
    pub fn model_validity(&self) -> Validity {
        Validity {
            field: Bounds::new(Some(0.0), Some(self.dh0() / self.p_eff())),
            temperature: Bounds::new(Some(f64::MIN_POSITIVE), None),
            ..Validity::UNBOUNDED
        }
    }

    fn value(&self, i: usize) -> f64 {
        self.params[i].parameter.value()
    }

    fn lambda_ref(&self) -> f64 {
        self.value(0)
    }

    fn field_ref(&self) -> f64 {
        self.value(1)
    }

    fn temperature_ref(&self) -> f64 {
        self.value(2)
    }

    fn dh0(&self) -> f64 {
        self.value(3)
    }

    /// `p_eff = p₀ L`, C m.
    #[must_use]
    pub fn p_eff(&self) -> f64 {
        self.value(4) * self.value(5)
    }

    /// Field acceleration parameter `γ(T) = p_eff / kT`, m/V: the slope of
    /// `ln AF` against `E_ox` at fixed `T`.
    #[must_use]
    pub fn gamma(&self, temperature: f64) -> f64 {
        self.p_eff() / (BOLTZMANN.value() * temperature)
    }

    /// Effective activation energy `ΔH(E_ox) = ΔH₀ − p_eff E_ox`, J: the
    /// Arrhenius slope `−k d(ln AF)/d(1/T)` at fixed field.
    #[must_use]
    pub fn activation_energy(&self, field: f64) -> f64 {
        self.dh0() - self.p_eff() * field
    }

    /// `ln AF` for oxide field `field` (V/m) and temperature `temperature`
    /// (K), relative to the reference condition. See the module
    /// documentation for the equation.
    #[must_use]
    pub fn ln_acceleration(&self, field: f64, temperature: f64) -> f64 {
        let k = BOLTZMANN.value();
        self.activation_energy(self.field_ref()) / (k * self.temperature_ref())
            - self.activation_energy(field) / (k * temperature)
    }
}

impl GenerationRate for ThermochemicalE {
    fn name(&self) -> &'static str {
        "thermochemical-e"
    }

    fn drive_kind(&self) -> DriveKind {
        DriveKind::Field
    }

    /// `λ_ref · exp(ln AF)`, 1/s. Reads [`Drive::field`] as the oxide field
    /// `E_ox` and [`Drive::temperature`].
    ///
    /// The result is finite while `ln λ_ref + ln AF` stays below
    /// `ln f64::MAX ≈ 709`; a drive far outside [`GenerationRate::validity`]
    /// (temperature near zero) can exceed it.
    ///
    /// # Panics
    ///
    /// If [`Drive::field`] is `None`, which [`DriveKind::check`] rules out.
    fn rate(&self, drive: &Drive) -> f64 {
        let field = drive.field.expect("checked by DriveKind::check");
        self.lambda_ref() * self.ln_acceleration(field, drive.temperature).exp()
    }

    /// True under the M2 contract: the law does not read
    /// [`Drive::current_density`], so for a field uniform over the cells its
    /// rate is `g(t)` with `shape ≡ 1`.
    ///
    /// Strictly, the rate does not factorise into `shape(cell) · g(t)` when
    /// cells see different fields `c_i E(t)` that vary in time:
    /// `rate(c E) / rate(E) = exp(γ (c − 1) E)` depends on `E`. That is the
    /// per-cell question M3 states separately; this flag claims nothing
    /// about it (trait documentation).
    fn is_separable(&self) -> bool {
        true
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
    use crate::kinetics::Quantity;
    use crate::parameter::Source;

    // Illustrative numbers, not material data (all `Assumed`). They are
    // chosen as multiples of k_B so the expected values can be worked by
    // hand: dH0 / k = 2.0e4 K, p0 / k = 1.0e-6 K m/V (p0 ≈ 1.38e-29 C m,
    // about 0.86 e·Å), E_ref = 5e8 V/m (5 MV/cm), T_ref = 400 K.
    const LAMBDA_REF: f64 = 1.0e-6;
    const E_REF: f64 = 5.0e8;
    const T_REF: f64 = 400.0;
    const DH0_OVER_K: f64 = 2.0e4;
    const P0_OVER_K: f64 = 1.0e-6;

    fn assumed(value: f64, unit: &'static str) -> Parameter {
        Parameter::new(value, unit, Source::Assumed, None)
    }

    fn law_with(l: f64) -> ThermochemicalE {
        let k = BOLTZMANN.value();
        ThermochemicalE::new(
            assumed(LAMBDA_REF, "1/s"),
            assumed(E_REF, "V/m"),
            assumed(T_REF, "K"),
            assumed(k * DH0_OVER_K, "J"),
            assumed(k * P0_OVER_K, "C m"),
            assumed(l, "1"),
        )
        .unwrap()
    }

    fn law() -> ThermochemicalE {
        law_with(1.0)
    }

    fn ln_af(law: &ThermochemicalE, e: f64, t: f64) -> f64 {
        let drive = Drive::new(t).with_field(e);
        law.drive_kind().check(&drive).unwrap();
        (law.rate(&drive) / LAMBDA_REF).ln()
    }

    fn close(a: f64, b: f64, rel: f64) -> bool {
        (a - b).abs() <= rel * b.abs().max(1e-300)
    }

    #[test]
    fn hand_worked_acceleration_factors() {
        // ln AF = (dH0 - p E_ref)/(k T_ref) - (dH0 - p E)/(k T), with the
        // k's cancelling: (2e4 - 1e-6 E_ref)/T_ref - (2e4 - 1e-6 E)/T.
        // Reference term: (2e4 - 500)/400 = 48.75.
        let law = law();
        let cases = [
            // (E, T, ln AF)
            (7.0e8, 400.0, 48.75 - 19_300.0 / 400.0), // 0.5
            (7.0e8, 500.0, 48.75 - 19_300.0 / 500.0), // 10.15
            (5.0e8, 500.0, 48.75 - 19_500.0 / 500.0), // 9.75
            (9.0e8, 350.0, 48.75 - 19_100.0 / 350.0), // -5.82142857...
        ];
        for (e, t, expected) in cases {
            assert!(
                close(ln_af(&law, e, t), expected, 1e-12),
                "E = {e}, T = {t}: {} vs {expected}",
                ln_af(&law, e, t)
            );
        }
        assert!(close(48.75 - 19_300.0 / 400.0, 0.5, 1e-15));
        assert!(close(48.75 - 19_300.0 / 500.0, 10.15, 1e-14));
    }

    #[test]
    fn af_is_one_at_the_reference_condition() {
        // (d): AF(E_ref, T_ref) = 1, so the rate is lambda_ref.
        let law = law();
        let rate = law.rate(&Drive::new(T_REF).with_field(E_REF));
        assert!(close(rate, LAMBDA_REF, 1e-12));
        assert!(law.ln_acceleration(E_REF, T_REF).abs() < 1e-12);
    }

    #[test]
    fn ln_af_is_linear_in_field_with_slope_gamma() {
        // (a): at fixed T, ln AF = const + gamma(T) E, gamma = p_eff / kT.
        // With p0/k = 1e-6: gamma(T) = 1e-6 / T m/V.
        let law = law();
        for t in [300.0, 400.0, 500.0] {
            let gamma = P0_OVER_K / t;
            assert!(close(law.gamma(t), gamma, 1e-12));
            let fields = [0.0, 2.0e8, 4.0e8, 7.0e8, 1.0e9];
            for pair in fields.windows(2) {
                let slope =
                    (ln_af(&law, pair[1], t) - ln_af(&law, pair[0], t)) / (pair[1] - pair[0]);
                assert!(close(slope, gamma, 1e-9), "T = {t}: {slope} vs {gamma}");
            }
        }
    }

    #[test]
    fn gamma_falls_as_one_over_t() {
        // (b): gamma(T1) / gamma(T2) = T2 / T1, so the field slope shrinks
        // with temperature.
        let law = law();
        let temps = [250.0, 300.0, 400.0, 500.0];
        for pair in temps.windows(2) {
            assert!(law.gamma(pair[1]) < law.gamma(pair[0]));
            assert!(close(
                law.gamma(pair[0]) / law.gamma(pair[1]),
                pair[1] / pair[0],
                1e-12
            ));
        }
    }

    #[test]
    fn activation_energy_falls_linearly_with_field() {
        // (c): at fixed E, ln AF is linear in 1/T with slope -dH(E)/k, and
        // dH(E) = dH0 - p_eff E. Two-point Arrhenius slope from the rate:
        // dH(E)/k = (ln AF(T2) - ln AF(T1)) / (1/T1 - 1/T2).
        let law = law();
        let (t1, t2) = (350.0, 450.0);
        let arrhenius = |e: f64| (ln_af(&law, e, t2) - ln_af(&law, e, t1)) / (1.0 / t1 - 1.0 / t2);
        let fields = [0.0, 3.0e8, 6.0e8, 9.0e8];
        for e in fields {
            // dH(E)/k = 2e4 - 1e-6 E: 20000, 19700, 19400, 19100 K.
            let expected = DH0_OVER_K - P0_OVER_K * e;
            assert!(close(arrhenius(e), expected, 1e-9), "E = {e}");
            assert!(close(
                law.activation_energy(e) / BOLTZMANN.value(),
                expected,
                1e-12
            ));
        }
        // Linear in E: equal field steps give equal drops (300 K per 3e8 V/m).
        for pair in fields.windows(2) {
            let drop = arrhenius(pair[0]) - arrhenius(pair[1]);
            assert!(close(drop, 300.0, 1e-6), "{drop}");
        }
    }

    #[test]
    fn field_and_temperature_do_not_separate() {
        // ln AF(E, T) is not f(E) + h(T): the mixed difference is
        // (p/k)(E2 - E1)(1/T2 - 1/T1) = 1e-6 * 4e8 * (1/500 - 1/300) != 0.
        let law = law();
        let (e1, e2, t1, t2) = (3.0e8, 7.0e8, 300.0, 500.0);
        let mixed =
            ln_af(&law, e2, t2) - ln_af(&law, e1, t2) - ln_af(&law, e2, t1) + ln_af(&law, e1, t1);
        let expected = P0_OVER_K * (e2 - e1) * (1.0 / t2 - 1.0 / t1);
        assert!(close(mixed, expected, 1e-9), "{mixed} vs {expected}");
        assert!(expected.abs() > 0.5);
    }

    #[test]
    fn edge_cases_zero_field_and_reference_temperature() {
        let law = law();
        // Zero field: ln AF = 48.75 - 2e4 / T.
        assert!(close(ln_af(&law, 0.0, 400.0), 48.75 - 50.0, 1e-12));
        // T = T_ref: ln AF = gamma(T_ref) (E - E_ref) = 2.5e-9 * (E - 5e8).
        assert!(close(ln_af(&law, 9.0e8, T_REF), 1.0, 1e-12));
    }

    #[test]
    fn only_the_product_p0_times_l_matters() {
        // p_eff = p0 L: doubling L doubles gamma and the field term.
        let (one, two) = (law_with(1.0), law_with(2.0));
        assert!(close(two.gamma(400.0), 2.0 * one.gamma(400.0), 1e-12));
        assert!(close(two.p_eff(), 2.0 * one.p_eff(), 1e-12));
        // At T_ref, ln AF = gamma (E - E_ref); with L = 2 that is 2 * 0.5.
        assert!(close(ln_af(&two, 7.0e8, T_REF), 1.0, 1e-12));
    }

    #[test]
    fn rate_is_finite_and_non_negative_in_range() {
        let law = law();
        let v = law.validity();
        for e in [0.0, 1.0e8, 5.0e8, 1.0e9, 1.5e9] {
            for t in [200.0, 300.0, 400.0, 500.0] {
                let drive = Drive::new(t).with_field(e);
                assert!(v.check(&drive).is_empty());
                let r = law.rate(&drive);
                assert!(r.is_finite() && r >= 0.0, "E = {e}, T = {t}: {r}");
            }
        }
        // lambda_ref = 0 is allowed and gives no generation.
        let k = BOLTZMANN.value();
        let off = ThermochemicalE::new(
            assumed(0.0, "1/s"),
            assumed(E_REF, "V/m"),
            assumed(T_REF, "K"),
            assumed(k * DH0_OVER_K, "J"),
            assumed(k * P0_OVER_K, "C m"),
            assumed(1.0, "1"),
        )
        .unwrap();
        assert_eq!(off.rate(&Drive::new(300.0).with_field(1.0e9)), 0.0);
    }

    #[test]
    fn model_validity_flags_drives_outside_the_form() {
        let law = law();
        let v = law.validity();
        // Upper field limit dH0 / p_eff = 2e4 / 1e-6 = 2e10 V/m.
        assert!(close(v.field.max.unwrap(), 2.0e10, 1e-12));
        assert!(v.check(&Drive::new(300.0).with_field(2.0e10)).is_empty());
        let flagged = |d: Drive| v.check(&d).iter().map(|o| o.quantity).collect::<Vec<_>>();
        assert_eq!(
            flagged(Drive::new(300.0).with_field(2.0e10 * (1.0 + 1e-12))),
            [Quantity::Field]
        );
        assert_eq!(
            flagged(Drive::new(300.0).with_field(-1.0)),
            [Quantity::Field]
        );
        assert_eq!(
            flagged(Drive::new(0.0).with_field(1.0e9)),
            [Quantity::Temperature]
        );
        // Thickness is unbounded until the paper's range is known.
        assert!(v.check_thickness(1.0e-6).is_none());
    }

    #[test]
    fn caller_supplied_validity_is_reported() {
        // Illustrative limits, not the paper's.
        let limits = Validity {
            field: Bounds::new(Some(4.0e8), Some(1.0e9)),
            temperature: Bounds::new(Some(300.0), Some(500.0)),
            oxide_thickness: Bounds::new(Some(5.0e-9), Some(2.0e-8)),
            ..Validity::UNBOUNDED
        };
        let law = law().with_validity(limits);
        assert_eq!(law.validity(), limits);
        let v = law.validity();
        assert!(v.check(&Drive::new(400.0).with_field(7.0e8)).is_empty());
        let out: Vec<_> = v
            .check(&Drive::new(500.1).with_field(1.0e9 + 1.0))
            .iter()
            .map(|o| o.quantity)
            .collect();
        assert_eq!(out, [Quantity::Field, Quantity::Temperature]);
        assert!(v.check_thickness(1.0e-8).is_none());
        assert_eq!(
            v.check_thickness(4.9e-9).map(|o| o.quantity),
            Some(Quantity::OxideThickness)
        );
    }

    #[test]
    fn missing_field_is_caught_by_the_drive_kind() {
        let law = law();
        assert_eq!(law.drive_kind(), DriveKind::Field);
        let err = law
            .drive_kind()
            .check(&Drive::new(300.0).with_voltage(3.0))
            .unwrap_err();
        assert_eq!(err.quantity, Quantity::Field);
    }

    #[test]
    fn trait_metadata() {
        let law = law();
        assert_eq!(law.name(), "thermochemical-e");
        assert!(law.is_separable());
        let names: Vec<_> = law.parameters().iter().map(|p| p.name).collect();
        assert_eq!(names, ["lambda_ref", "E_ref", "T_ref", "dH0", "p0", "L"]);
        let units: Vec<_> = law
            .parameters()
            .iter()
            .map(|p| p.parameter.unit())
            .collect();
        assert_eq!(units, ["1/s", "V/m", "K", "J", "C m", "1"]);
        assert!(law.parameters().iter().all(|p| p.parameter.is_assumed()));
        let boxed: Box<dyn GenerationRate> = Box::new(law);
        assert!(boxed.rate(&Drive::new(400.0).with_field(6.0e8)) > LAMBDA_REF);
    }

    #[test]
    fn per_cell_field_scaling_is_not_separable() {
        // Beyond the M2 flag: rate(cE) / rate(E) = exp(gamma (c - 1) E)
        // varies with E, so per-cell fields would not factorise (M3).
        let law = law();
        let ratio = |e: f64| {
            law.rate(&Drive::new(400.0).with_field(1.2 * e))
                / law.rate(&Drive::new(400.0).with_field(e))
        };
        // gamma(400) = 2.5e-9; (c - 1) E = 0.2 E: exp(0.5e-9 E).
        assert!(close(ratio(4.0e8), 0.2f64.exp(), 1e-12));
        assert!(close(ratio(8.0e8), 0.4f64.exp(), 1e-12));
    }

    #[test]
    fn keeps_the_general_temperature_scaling() {
        // dH(E) = dH0 - p_eff E: the ratio between two temperatures depends
        // on the field, so no constant E_a can be declared (issue #66).
        assert_eq!(
            law().temperature_scaling(),
            crate::kinetics::TemperatureScaling::General
        );
    }

    /// The law with a false declaration, `E_a = ΔH(E_ref)`: right at
    /// `E_ref`, wrong at every other field.
    struct WronglyArrhenius(ThermochemicalE);

    impl GenerationRate for WronglyArrhenius {
        fn name(&self) -> &'static str {
            "thermochemical-e, wrongly declared"
        }
        fn drive_kind(&self) -> DriveKind {
            self.0.drive_kind()
        }
        fn rate(&self, drive: &Drive) -> f64 {
            self.0.rate(drive)
        }
        fn is_separable(&self) -> bool {
            true
        }
        fn temperature_scaling(&self) -> crate::kinetics::TemperatureScaling {
            crate::kinetics::TemperatureScaling::Arrhenius {
                activation_energy: self.0.activation_energy(E_REF),
            }
        }
        fn parameters(&self) -> &[NamedParameter] {
            self.0.parameters()
        }
        fn validity(&self) -> Validity {
            self.0.validity()
        }
    }

    #[test]
    fn wrong_declaration_passes_only_at_the_reference_field() {
        let law = WronglyArrhenius(law());
        crate::kinetics::tests::assert_declared_temperature_scaling(
            &law,
            &[Drive::new(400.0).with_field(E_REF)],
        );
    }

    #[test]
    #[should_panic(expected = "declared")]
    fn wrong_declaration_fails_the_helper() {
        let law = WronglyArrhenius(law());
        crate::kinetics::tests::assert_declared_temperature_scaling(
            &law,
            &[Drive::new(400.0).with_field(7.0e8)],
        );
    }

    #[test]
    fn invalid_parameters_are_refused() {
        let k = BOLTZMANN.value();
        let good = [
            assumed(LAMBDA_REF, "1/s"),
            assumed(E_REF, "V/m"),
            assumed(T_REF, "K"),
            assumed(k * DH0_OVER_K, "J"),
            assumed(k * P0_OVER_K, "C m"),
            assumed(1.0, "1"),
        ];
        let build = |p: [Parameter; 6]| ThermochemicalE::new(p[0], p[1], p[2], p[3], p[4], p[5]);
        assert!(build(good).is_ok());

        let mut ev = good;
        ev[3] = assumed(1.7, "eV");
        let err = build(ev).unwrap_err();
        assert_eq!(err.name, "dH0");
        assert_eq!(
            err.to_string(),
            "rate-law parameter dH0: unit label differs from the SI unit the law expects"
        );

        let mut neg = good;
        neg[0] = assumed(-1.0, "1/s");
        assert_eq!(build(neg).unwrap_err().name, "lambda_ref");
        for (i, name) in [(2, "T_ref"), (3, "dH0"), (4, "p0"), (5, "L")] {
            let mut zero = good;
            zero[i] = assumed(0.0, NAMES[i].1);
            let err = build(zero).unwrap_err();
            assert_eq!(err.name, name);
            assert_eq!(err.reason, "must be positive");
        }
        // A negative reference field is allowed by the form.
        let mut e = good;
        e[1] = assumed(-1.0e8, "V/m");
        assert!(build(e).is_ok());
    }
}
