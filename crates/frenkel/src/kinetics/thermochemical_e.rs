//! The thermochemical E model of field-driven defect generation.
//!
//! Source: J. W. McPherson and H. C. Mogul, "Underlying physics of the
//! thermochemical E model in describing low-field time-dependent dielectric
//! breakdown in SiO₂ thin films," J. Appl. Phys. 84, 1513 (1998),
//! doi:10.1063/1.368217 (key [`MCPHERSON_MOGUL1998`]). Design:
//! `docs/design/m2-kinetics.md`, sections 2.1 and 3.
//!
//! # Verification status
//!
//! **\[read\]** (`CONTRIBUTING.md`, "Citation marks"): the full text, pp.
//! 1513–1523, was read for #96 from a licensed copy. The law was first
//! written (#23) from the abstract alone, with the equations
//! \[re-derived\]; the full read confirms that form, so neither the
//! equations nor the tests changed. Equation numbers below are the paper's.
//!
//! # Equations
//!
//! A bond breaks thermally over a barrier that the dipole energy in the
//! local field lowers. In the paper's notation:
//!
//! ```text
//! E_loc  = (1 + L_lor χ) E_ox = ((3 + χ)/3) E_ox     Eqs. (7), (18)
//! ΔH     = ΔH₀ − p E_loc                             Eq. (21)
//! k      = ν₀ exp(−(ΔH₀ − a E_ox) / kT),  a = (1 + L_lor χ) p    Eq. (24)
//! TF     = ln(1/f_c) / k = A₀ exp((ΔH₀ − a E_ox) / kT)            Eqs. (25), (27)
//! γ(T)   = a / kT                                    Fig. 10; Eq. (38)
//! ```
//!
//! `L_lor` is the paper's Lorentz factor (1/3 for cubic symmetry, "generally
//! assumed for SiO₂", p. 1515) and `χ` the electric susceptibility (2.9).
//! The quadratic (induced-dipole) term of Eqs. (19)–(20) is dropped, the
//! paper bounding it below 1 % of the linear term at 10 MV/cm (Eq. (22)).
//!
//! In this crate's notation the same law is
//!
//! ```text
//! ΔH(E_ox)   = ΔH₀ − p₀ L E_ox,     E_loc = L E_ox
//! TF(E_ox,T) = A exp(ΔH(E_ox) / kT) = A exp(ΔH₀ / kT) exp(−γ E_ox)
//! γ(T)       = p_eff / kT,          p_eff = p₀ L
//! ```
//!
//! so `p₀` is the paper's `p` and `p_eff` its effective dipole moment `a`.
//! **The parameter `L` here is not the paper's Lorentz factor:** it is the
//! whole local-field multiplier `1 + L_lor χ`. With `L_lor = 1/3` and
//! `χ = κ − 1` (the paper's `χ = 2.9` and `ε_r = 3.9`, Eq. (8)) this is
//! `L = (2 + κ)/3`, the \[textbook\] Lorentz relation, 1.967 for SiO₂.
//!
//! The paper's numbers for the Si–Si bond of an oxygen vacancy (Eq. (27),
//! Figs. 9 and 10) are `ΔH₀ = 1.15 eV` and `a = 7.2 e·Å`, from
//! `p = 3 (z* e)(1.2 Å)` with `z* ≈ 1` and the factor `(3 + χ)/3` rounded
//! to 2 (Fig. 10 writes `3·(1.2 e·Å)·2`; unrounded it gives 7.08 e·Å). The
//! law stores none of them; see "Parameters".
//!
//! The paper's disturbed-bond mixing (Eqs. (28)–(44)), in which two or more
//! defect types give a nearly temperature-independent `γ` and a
//! field-independent `ΔH`, is not modelled: this law is one defect type,
//! Eqs. (21)–(27).
//!
//! The per-cell rate is `λ = λ_ref · AF` with `AF = TF(E_ref, T_ref) /
//! TF(E_ox, T)` (note, section 3). The prefactor `A` (the paper's
//! `A₀ = ln(1/f_c)/ν₀`) cancels:
//!
//! ```text
//! ln AF = (ΔH₀ − p_eff E_ref) / (k T_ref) − (ΔH₀ − p_eff E_ox) / (k T)
//! ```
//!
//! `k` is [`crate::constants::BOLTZMANN`].
//!
//! # Validity
//!
//! By default the law carries only the limits its form imposes
//! ([`ThermochemicalE::model_validity`]). The range over which the paper
//! compares the law with data is [`FIGS_9_10_VALIDITY`]: that is the
//! TDDB data of M. Kimura (IRPS 1997, the paper's Ref. 15) **as reported in
//! McPherson and Mogul 1998, Figs. 9 and 10**, not an experiment of the
//! paper's own. Apply it with [`ThermochemicalE::with_validity`]. The paper
//! states no oxide thickness for those data, so that bound stays unbounded.
//!
//! # Parameters
//!
//! The law stores no numbers of its own. The caller supplies every
//! parameter as a [`Parameter`] with its source. A caller using the paper's
//! values cites them as `Source::Citation(MCPHERSON_MOGUL1998)` (rows in
//! `docs/data-provenance.md`). `λ_ref` and the reference condition are
//! `Assumed` until M6 calibrates them (note, section 3).
//!
//! # Example
//!
//! ```
//! use frenkel::constants::BOLTZMANN;
//! use frenkel::kinetics::thermochemical_e::{ThermochemicalE, FIGS_9_10_VALIDITY};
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
//!
//! // Flag drives outside the range the paper compared against data.
//! let law = law.with_validity(FIGS_9_10_VALIDITY);
//! assert!(law.validity().check(&Drive::new(348.0).with_field(1.0e9)).is_empty());
//! assert!(!law.validity().check(&Drive::new(348.0).with_field(5.0e8)).is_empty());
//! ```

use super::{Bounds, Drive, DriveKind, GenerationRate, NamedParameter, Validity};
use crate::constants::BOLTZMANN;
use crate::parameter::Parameter;

/// Citation key of McPherson and Mogul, J. Appl. Phys. 84, 1513 (1998).
pub const MCPHERSON_MOGUL1998: &str = "doi:10.1063/1.368217";

/// The range over which McPherson and Mogul (1998) compare the law with
/// data: Kimura's TDDB data (M. Kimura, IRPS 1997, p. 190; the paper's
/// Ref. 15, \[secondhand\]), **as reported in McPherson and Mogul 1998,
/// Figs. 9 and 10**. The paper states no other tested range and ran no
/// experiment of its own.
///
/// - Field 9 MV/cm to 11 MV/cm (9e8 to 1.1e9 V/m): the three Kimura points
///   of Fig. 9, read from the figure (±0.2 MV/cm). The model points
///   plotted beside them fall on `1.15 eV − 7.2 e·Å · E` at 9, 10 and
///   11 MV/cm, which confirms the reading.
/// - Temperature 298 K to 398 K: the three Kimura points of Fig. 10, read
///   from the figure at `1000/T` ≈ 3.37, 2.88 and 2.51 1/K (±0.03, about
///   ±3 K). The model points there match `7.2 e·Å / kT` at 298, 348 and
///   398 K. That these are nominal 25, 75 and 125 °C is consistent but
///   \[unchecked\] (Kimura's paper is not read).
/// - Oxide thickness: not stated in the paper, so unbounded. This means
///   "no bound known", not "valid at every thickness".
///
/// Voltage and current density are not read by the law and stay unbounded.
/// The paper's introduction calls `≤ 10 MV/cm` "low field" for the E model
/// in general; that is a regime label, not a tested range, and is not used.
pub const FIGS_9_10_VALIDITY: Validity = Validity {
    field: Bounds::new(Some(9.0e8), Some(1.1e9)),
    voltage: Bounds::UNBOUNDED,
    current_density: Bounds::UNBOUNDED,
    temperature: Bounds::new(Some(298.0), Some(398.0)),
    injected_flux: Bounds::UNBOUNDED,
    carrier_energy: Bounds::UNBOUNDED,
    oxide_thickness: Bounds::UNBOUNDED,
};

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
    /// - `p0` (`p₀`): dipole moment of the bond, C m, positive. The paper's
    ///   `p` (Eqs. (20), (21)).
    /// - `local_field_factor` (`L`): `E_loc = L E_ox`, dimensionless,
    ///   positive. The paper's whole factor `1 + L_lor χ = (3 + χ)/3`
    ///   (Eqs. (7), (18)), not its Lorentz factor `L_lor`.
    ///
    /// The unit label of each parameter must be the one given above, so a
    /// value in eV or e·Å is refused rather than silently misread.
    ///
    /// The validity starts as [`ThermochemicalE::model_validity`]; replace it
    /// with [`ThermochemicalE::with_validity`], for example with
    /// [`FIGS_9_10_VALIDITY`], the range the paper compares against data.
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

    /// Replaces the validity limits, for example with
    /// [`FIGS_9_10_VALIDITY`] (the field and temperature range of the data
    /// McPherson and Mogul compare the law with) or with a caller's own
    /// cited range. The new limits replace the form's own limits of
    /// [`ThermochemicalE::model_validity`] rather than narrowing them.
    #[must_use]
    pub const fn with_validity(mut self, validity: Validity) -> Self {
        self.validity = validity;
        self
    }

    /// The limits the model's own form imposes, with no tested range taken
    /// from the paper:
    ///
    /// - field `0 ≤ E_ox ≤ ΔH₀ / p_eff`: the law is written for the field
    ///   magnitude, and above the upper limit the lowered barrier
    ///   `ΔH₀ − p_eff E_ox` would be negative, which a thermally activated
    ///   picture cannot describe;
    /// - temperature `T > 0` (the smallest positive `f64` stands for the
    ///   exclusive limit, since [`Bounds`] are inclusive);
    /// - voltage, current density and oxide thickness unbounded, since the
    ///   law does not read them and the paper states no thickness range.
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

    /// `p_eff = p₀ L`, C m: the paper's effective dipole moment `a`
    /// (Eq. (24)).
    #[must_use]
    pub fn p_eff(&self) -> f64 {
        self.value(4) * self.value(5)
    }

    /// Field acceleration parameter `γ(T) = p_eff / kT`, m/V: the slope of
    /// `ln AF` against `E_ox` at fixed `T` (the paper's Fig. 10; Eq. (38)
    /// for one defect type).
    #[must_use]
    pub fn gamma(&self, temperature: f64) -> f64 {
        self.p_eff() / (BOLTZMANN.value() * temperature)
    }

    /// Effective activation energy `ΔH(E_ox) = ΔH₀ − p_eff E_ox`, J: the
    /// Arrhenius slope `−k d(ln AF)/d(1/T)` at fixed field (the paper's
    /// Eq. (21) and Fig. 9).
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

    /// True: for a fixed field, `rate = λ_ref exp(C − ΔH(E)/(k_B T))` with
    /// `C` independent of `T` (McPherson and Mogul 1998, J. Appl. Phys. 84,
    /// 1513, design note section 2.1), which is monotone in `T` for every
    /// `T > 0`: rising for `ΔH(E) > 0`, falling for `ΔH(E) < 0`. A sign
    /// flip of `ΔH(E)` part-way through a ramp is harmless, because the
    /// early-exit envelope is taken separately at each quadrature node.
    fn monotone_in_temperature(&self) -> bool {
        true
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
    use crate::testing::within_ref as close;

    // Illustrative numbers, not material data (all `Assumed`). They are
    // chosen as multiples of k_B so the expected values can be worked by
    // hand: dH0 / k = 2.0e4 K, p0 / k = 1.0e-6 K m/V (p0 ≈ 1.38e-29 C m,
    // about 0.86 e·Å), E_ref = 5e8 V/m (5 MV/cm), T_ref = 400 K.
    const LAMBDA_REF: f64 = 1.0e-6;
    const E_REF: f64 = 5.0e8;
    const T_REF: f64 = 400.0;
    const DH0_OVER_K: f64 = 2.0e4;
    const P0_OVER_K: f64 = 1.0e-6;

    fn law_with(l: f64) -> ThermochemicalE {
        let k = BOLTZMANN.value();
        ThermochemicalE::new(
            Parameter::assumed(LAMBDA_REF, "1/s"),
            Parameter::assumed(E_REF, "V/m"),
            Parameter::assumed(T_REF, "K"),
            Parameter::assumed(k * DH0_OVER_K, "J"),
            Parameter::assumed(k * P0_OVER_K, "C m"),
            Parameter::assumed(l, "1"),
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
            Parameter::assumed(0.0, "1/s"),
            Parameter::assumed(E_REF, "V/m"),
            Parameter::assumed(T_REF, "K"),
            Parameter::assumed(k * DH0_OVER_K, "J"),
            Parameter::assumed(k * P0_OVER_K, "C m"),
            Parameter::assumed(1.0, "1"),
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
        // Thickness is unbounded: the paper states no thickness range.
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
    fn figs_9_10_validity_flags_drives_outside_the_compared_range() {
        // McPherson and Mogul 1998, Figs. 9 and 10 (Kimura's data as
        // reported there): 9 to 11 MV/cm, 298 to 398 K, no thickness.
        let law = law().with_validity(FIGS_9_10_VALIDITY);
        let v = law.validity();
        assert_eq!(v, FIGS_9_10_VALIDITY);
        let flagged = |d: Drive| v.check(&d).iter().map(|o| o.quantity).collect::<Vec<_>>();
        for (e, t) in [(9.0e8, 298.0), (1.0e9, 348.0), (1.1e9, 398.0)] {
            assert!(flagged(Drive::new(t).with_field(e)).is_empty(), "{e}, {t}");
        }
        // 8.9 MV/cm and 11.1 MV/cm are outside; so is the default 5 MV/cm.
        for e in [8.9e8, 1.11e9, 5.0e8] {
            assert_eq!(flagged(Drive::new(348.0).with_field(e)), [Quantity::Field]);
        }
        for t in [297.0, 399.0, 413.15] {
            assert_eq!(
                flagged(Drive::new(t).with_field(1.0e9)),
                [Quantity::Temperature]
            );
        }
        // No thickness is stated, so none is flagged.
        assert!(v.check_thickness(1.0e-9).is_none());
        assert!(v.check_thickness(1.0e-6).is_none());
        // Voltage and current density are not bounded.
        assert_eq!(v.voltage, Bounds::UNBOUNDED);
        assert_eq!(v.current_density, Bounds::UNBOUNDED);
    }

    #[test]
    fn paper_values_reproduce_figs_9_and_10() {
        // McPherson and Mogul 1998, Eq. (27): dH0 = 1.15 eV and
        // a = 3 (z* e)(1.2 A) (3 + chi)/3 with z* = 1 and the factor rounded
        // to 2, so p0 = 3.6 e A and L = 2 give p_eff = 7.2 e A.
        let e = crate::constants::ELEMENTARY_CHARGE.value();
        let angstrom = 1.0e-10;
        let cited = |v: f64, unit: &'static str| {
            Parameter::new(v, unit, Source::Citation(MCPHERSON_MOGUL1998), None)
        };
        let law = ThermochemicalE::new(
            Parameter::assumed(LAMBDA_REF, "1/s"),
            Parameter::assumed(1.0e9, "V/m"),
            Parameter::assumed(348.0, "K"),
            cited(1.15 * e, "J"),
            cited(3.6 * e * angstrom, "C m"),
            cited(2.0, "1"),
        )
        .unwrap();
        assert!(close(law.p_eff(), 7.2 * e * angstrom, 1e-12));
        // Fig. 9 model line: dH = 1.15 eV - 7.2 e A * E. At 9, 10, 11
        // MV/cm (1 MV/cm = 1e8 V/m): 0.502, 0.430, 0.358 eV. The model
        // points of Fig. 9 sit at about 0.50, 0.43 and 0.36 eV.
        for (field, dh_ev) in [(9.0e8, 0.502), (1.0e9, 0.430), (1.1e9, 0.358)] {
            assert!(close(law.activation_energy(field) / e, dh_ev, 1e-12));
        }
        // Fig. 10 model line: gamma = 7.2 e A / kT. At 298, 348, 398 K this
        // is about 2.80, 2.40, 2.10 cm/MV, where the model points sit
        // (read from the figure, +-0.05 cm/MV). 1 cm/MV = 1e-8 m/V.
        for (t, gamma_cm_per_mv) in [(298.0, 2.80), (348.0, 2.40), (398.0, 2.10)] {
            let gamma = law.gamma(t) / 1.0e-8;
            assert!((gamma - gamma_cm_per_mv).abs() < 0.05, "T = {t}: {gamma}");
        }
        // Unrounded local-field factor (3 + 2.9)/3 = 1.9667 (Eq. (18),
        // chi = 2.9): a = 7.08 e A, 1.7 % below the paper's 7.2 e A.
        let exact = (3.0 + 2.9) / 3.0;
        assert!(close(3.6 * exact, 7.08, 1e-12));
        // The form's own field limit dH0 / a = 1.15 / 7.2 V/A = 16 MV/cm
        // lies above the compared range.
        let limit = law.model_validity().field.max.unwrap();
        assert!(close(limit, 1.15 / 7.2 / angstrom, 1e-12));
        assert!(limit > FIGS_9_10_VALIDITY.field.max.unwrap());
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
            Parameter::assumed(LAMBDA_REF, "1/s"),
            Parameter::assumed(E_REF, "V/m"),
            Parameter::assumed(T_REF, "K"),
            Parameter::assumed(k * DH0_OVER_K, "J"),
            Parameter::assumed(k * P0_OVER_K, "C m"),
            Parameter::assumed(1.0, "1"),
        ];
        let build = |p: [Parameter; 6]| ThermochemicalE::new(p[0], p[1], p[2], p[3], p[4], p[5]);
        assert!(build(good).is_ok());

        let mut ev = good;
        ev[3] = Parameter::assumed(1.7, "eV");
        let err = build(ev).unwrap_err();
        assert_eq!(err.name, "dH0");
        assert_eq!(
            err.to_string(),
            "rate-law parameter dH0: unit label differs from the SI unit the law expects"
        );

        let mut neg = good;
        neg[0] = Parameter::assumed(-1.0, "1/s");
        assert_eq!(build(neg).unwrap_err().name, "lambda_ref");
        for (i, name) in [(2, "T_ref"), (3, "dH0"), (4, "p0"), (5, "L")] {
            let mut zero = good;
            zero[i] = Parameter::assumed(0.0, NAMES[i].1);
            let err = build(zero).unwrap_err();
            assert_eq!(err.name, name);
            assert_eq!(err.reason, "must be positive");
        }
        // A negative reference field is allowed by the form.
        let mut e = good;
        e[1] = Parameter::assumed(-1.0e8, "V/m");
        assert!(build(e).is_ok());
    }
}
