//! The 1/E model of oxide breakdown (Chen, Holland and Hu 1985, 1986), as a
//! field-driven [`GenerationRate`].
//!
//! Design: `docs/design/m2-kinetics.md`, section 2.2 (the law) and section 3
//! (from an acceleration law to a per-cell rate).
//!
//! # The law
//!
//! The time to failure falls exponentially in the inverse oxide field,
//!
//! ```text
//! TF(E) = τ₀ · exp(G / E)                         (note, eq. in section 2.2)
//! ```
//!
//! so `ln TF` is linear in `1/E` with slope `G`. With the per-cell link of
//! note section 3, `λ = λ_ref · AF`, `AF = TF(E_ref) / TF(E)`, the prefactor
//! `τ₀` cancels and
//!
//! ```text
//! ln AF(E) = G · (1/E_ref − 1/E),     λ(E) = λ_ref · exp(G · (1/E_ref − 1/E)).
//! ```
//!
//! # What has been read
//!
//! Two papers from one group bear on this law.
//!
//! **The 1985 paper** (Chen, Holland and Hu, IEEE Trans. Electron Devices
//! 32, 413, doi:10.1109/T-ED.1985.21957) is **\[read\]** since #702
//! (2026-12-06, from the fleet paper library). It studies oxides of 7.9 to
//! 32 nm and gives the 1/E slope of the time to breakdown for one oxide:
//! "approximately 140 decades per centimeter per megavolt for the 7.9 nm
//! oxide, with approximately 25 percent of this coming from the field
//! dependence of the impact ionization coefficient" (abstract, p. 413;
//! Fig. 9). Its Eq. (15), `t_BD ≈ c/[J_w (M_w − 1)] ≈ c* exp((B + H)/E)`,
//! carries a prefactor `c*` and a Fowler–Nordheim `B` that the paper does
//! not print, and no temperature term; the 13 nm oxide is plotted against
//! `E_ox` only (Fig. 8), and the 17 and 32 nm oxides have no 1/E plot. The
//! form above is therefore the paper's, and still no number is taken from
//! it. Therefore:
//!
//! - `lambda_ref`, `E_ref` and `G` are [`Source::Assumed`](crate::parameter::Source::Assumed) and supplied by
//!   the caller. This module ships no value of them;
//! - the rate has **no temperature dependence**. The 1985 paper prints no
//!   temperature term for `t_BD`, so none is
//!   modelled, and [`Validity::temperature`] is unbounded;
//! - [`OneOverE::validity`] holds only the domain of the formula (positive
//!   field, positive thickness), not a field limit or thickness range: the
//!   paper's one slope belongs to a 7.9 nm oxide.
//!
//! **The 1986 letter** (Chen, Holland and Hu, IEEE Electron Device Lett.
//! 7(3), 164, doi:10.1109/EDL.1986.26332) was **read** (\[read\]). It
//! gives a field coefficient for the *hole-generation* form of the law, and
//! through its Eq. (4) for the charge to breakdown `Q_BD`, **not** for the
//! time to breakdown. See [`chen_1986`].
//!
//! # Q_BD is not t_BD
//!
//! [`OneOverE::G`](OneOverE) is the slope of `ln t_BD` against `1/E`. The
//! coefficient `H` of [`chen_1986`] is the slope of `ln(γα)`, the hole
//! generation, against `1/E` (Fig. 2(a)), and so of `ln Q_BD` through
//! Eq. (4). Since `t_BD = Q_BD / J`, a `t_BD` constant `G` also contains the
//! field dependence of the Fowler–Nordheim current `J`. **No `G` may be taken
//! from the 1986 letter.** A `G` built from `H` and a Fowler–Nordheim
//! coefficient would be a derived quantity, to be labelled derived, with the
//! Fowler–Nordheim source cited; none is shipped here, and no constructor
//! turns `H` into a `t_BD` law.
//!
//! # Drive
//!
//! [`DriveKind::Field`]: the law reads [`Drive::field`] only (and would read
//! [`Drive::temperature`] once a temperature term is entered). The physics
//! behind the law is driven by the Fowler–Nordheim current; a variant that
//! reads [`Drive::current_density`] ([`DriveKind::FieldAndCurrent`]) needs
//! the conduction model of M4 and is not built here.
//!
//! # Example
//!
//! ```
//! use frenkel::kinetics::one_over_e::OneOverE;
//! use frenkel::kinetics::{Drive, GenerationRate};
//!
//! // Illustrative, assumed values; not taken from any paper.
//! let law = OneOverE::new(1.0, 1.0e9, 3.0e10);
//! let at_ref = law.rate(&Drive::new(300.0).with_field(1.0e9));
//! let higher = law.rate(&Drive::new(300.0).with_field(1.2e9));
//! assert_eq!(at_ref, 1.0);
//! assert!(higher > at_ref);
//! ```
//!
//! # References
//!
//! - I. C. Chen, S. Holland and C. Hu, "Electrical breakdown in thin gate
//!   and tunneling oxides," IEEE Trans. Electron Devices 32, 413 (1985),
//!   doi:10.1109/T-ED.1985.21957. Citation mark \[read\] (#702): the 1/E
//!   slope of `t_BD` for a 7.9 nm oxide (abstract, p. 413; Fig. 9; Eq. (15)),
//!   with no prefactor, Fowler–Nordheim `B` or temperature term printed.
//! - K. F. Schuegraf and C. Hu, "Hole injection SiO2 breakdown model for
//!   very low voltage lifetime extrapolation," IEEE Trans. Electron Devices
//!   41, 761 (1994), doi:10.1109/16.285029. Citation mark \[read\] (#702):
//!   Eq. (9), p. 764, gives the 1/E extrapolation slope against oxide
//!   thickness, `G = 400 + 190 exp(-(X_ox - 39)/λ)` MV/cm above 39 Å with
//!   `λ = 15 Å`, and about 650 MV/cm below it. Not entered either.
//! - I. C. Chen, S. Holland and C. Hu, "Hole trapping and breakdown in thin
//!   SiO2," IEEE Electron Device Lett. 7(3), 164 (1986),
//!   doi:10.1109/EDL.1986.26332. Citation mark \[read\].

use super::{
    Bounds, Drive, DriveKind, GenerationRate, InvalidParameter, NamedParameter, TemperatureScaling,
    Validity,
};
use crate::parameter::Parameter;

/// Sourced reference values of the 1/E hole-generation law, from Chen,
/// Holland and Hu, "Hole trapping and breakdown in thin SiO2," IEEE Electron
/// Device Lett. 7(3), 164 (1986), doi:10.1109/EDL.1986.26332 (\[read\]).
///
/// These are the coefficient of the **hole-generation / `Q_BD`** form
/// `ln(γα) = const − H/E` (Fig. 2(a), p. 165), and through Eq. (4) (p. 166,
/// `Q_BD ∝ 1/(η α(E_ox))`) of `ln Q_BD`. They are **not** a `t_BD` constant
/// `G`: `t_BD = Q_BD / J` also carries the field dependence of the
/// Fowler–Nordheim current `J`, which the letter does not give. No `G` may be
/// taken from here. A `G` built from [`H`](chen_1986::H) and a
/// Fowler–Nordheim coefficient is derived, must be labelled so, and must cite
/// that coefficient's own source. None is shipped and no constructor builds
/// a [`OneOverE`] from these.
///
/// The validity range is metadata: [`OneOverE::validity`] does not enforce
/// it. The letter's `α = 3.2×10⁶ e^(−78 MV/cm / E)` cm⁻¹ prefactor is not
/// entered: it rests on `γ ≈ 0.08`, which the letter calls an "arbitrary but
/// reasonable choice", and only the product `γα` is measured. The 78 MV/cm
/// slope does not depend on `γ`.
///
/// Samples: n⁺ poly-gate MOS capacitors on p-type Si, oxides of 3.5 to
/// 20 nm, dry O₂ at 900 °C. Thin oxides (below about 8 nm) depart from the
/// law, through a low oxide voltage and through the process-dependent
/// "weakness factor" `η` (p. 166, Fig. 4); no `ΔV_FB` was detectable in the
/// 3.5 and 4.5 nm oxides.
pub mod chen_1986 {
    use crate::parameter::{Parameter, Source};

    /// Citation key: the DOI of the 1986 letter, the key of its row in
    /// `docs/data-provenance.md`.
    pub const SOURCE: &str = "doi:10.1109/EDL.1986.26332";

    /// `H`, the field coefficient of the hole-generation (`Q_BD`) form of the
    /// 1/E law: the slope of `log(γα)` against `1/E`, 78 MV/cm = 7.8e9 V/m
    /// (Fig. 2(a), p. 165; for the 13 and 20 nm oxides). Not a `t_BD` `G`
    /// (see the [module documentation](self)). No uncertainty is stated.
    pub const H: Parameter = Parameter::new(7.8e9, "V/m", Source::Citation(SOURCE), None);

    /// Lower end of the field range over which Fig. 2(a) is a straight line,
    /// 7.4 MV/cm in V/m (p. 165, "at least for the field range between 7.4
    /// and 14.2 MV/cm"; the abstract says "7 to 14 MV/cm"). A lower bound
    /// of the data, not a proven limit of the law.
    pub const FIELD_MIN: f64 = 7.4e8;

    /// Upper end of the same range, 14.2 MV/cm in V/m (p. 165).
    pub const FIELD_MAX: f64 = 14.2e8;

    /// Thinnest oxide of the two (13 nm and 20 nm) on which the straight
    /// line was found, in m (Fig. 2(a), p. 165).
    pub const OXIDE_THICKNESS_MIN: f64 = 13.0e-9;

    /// Thickest oxide of the same pair, in m (Fig. 2(a), p. 165).
    pub const OXIDE_THICKNESS_MAX: f64 = 20.0e-9;

    /// Oxide voltage above which the line holds, "about 9 V" (p. 165: the
    /// 7.9 nm oxide falls below the line at low field, attributed to an oxide
    /// voltage of 7 to 10 V), in V. An approximate figure.
    pub const OXIDE_VOLTAGE_MIN: f64 = 9.0;
}

/// The 1/E law: `λ(E) = λ_ref · exp(G · (1/E_ref − 1/E))`.
///
/// Parameters, in the order of [`GenerationRate::parameters`]:
///
/// | Name | Unit | Meaning | Source |
/// |---|---|---|---|
/// | `lambda_ref` | 1/s | per-cell rate at `E_ref` (note section 3) | assumed; calibrated in M6 |
/// | `E_ref` | V/m | reference oxide field | assumed |
/// | `G` | V/m | field constant, `ln TF` slope against `1/E` | assumed; the 1985 paper gives one slope, for a 7.9 nm oxide, and it is not entered |
///
/// # Rate outside the formula's domain
///
/// The formula is defined for `E > 0`. For `E ≤ 0` (and for a NaN field)
/// [`GenerationRate::rate`] returns `0.0`, the limit of `exp(−G/E)` as
/// `E → 0⁺`, so the output stays finite and non-negative as the trait
/// requires. Such a drive is outside [`OneOverE::validity`] and is flagged by
/// [`Validity::check`]; the caller decides what to do with it.
///
/// # Separability
///
/// [`GenerationRate::is_separable`] is `true`: the rate reads only the
/// field, which a stress profile fixes in advance, and not the current
/// density. For a uniform M2 field the integrator may use the exact time
/// change. For per-cell fields (M3) the law does **not** factorise:
/// `exp(−G / (c·E(t)))` is not `h(c) · g(t)` for differing cell factors `c`,
/// so the M3 integrator must not treat it as separable across cells.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct OneOverE {
    params: [NamedParameter; 3],
}

impl OneOverE {
    /// A 1/E law with rate `lambda_ref` (1/s) at the reference field `e_ref`
    /// (V/m) and field constant `g` (V/m). All three are recorded as
    /// [`Source::Assumed`](crate::parameter::Source::Assumed).
    ///
    /// Use [`OneOverE::try_new`] for values that come from outside the crate.
    ///
    /// # Panics
    ///
    /// Panics where [`OneOverE::try_new`] returns an error: unless
    /// `lambda_ref ≥ 0`, `e_ref > 0` and `g > 0` are finite, and the largest
    /// rate the law can return, `lambda_ref · exp(g/e_ref)` (reached as
    /// `E → ∞`), is finite. The last condition is what keeps
    /// [`GenerationRate::rate`] finite for every drive.
    #[must_use]
    pub fn new(lambda_ref: f64, e_ref: f64, g: f64) -> Self {
        Self::try_new(lambda_ref, e_ref, g).unwrap_or_else(|e| panic!("{} {}", e.name, e.reason))
    }

    /// The fallible form of [`OneOverE::new`].
    ///
    /// # Errors
    ///
    /// [`InvalidParameter`] names the first failing parameter, in the order
    /// `lambda_ref`, `E_ref`, `G`, then the product
    /// `lambda_ref * exp(G / E_ref)`, when it is not finite or not within
    /// the ranges `new` documents.
    pub fn try_new(lambda_ref: f64, e_ref: f64, g: f64) -> Result<Self, InvalidParameter> {
        if !(lambda_ref.is_finite() && lambda_ref >= 0.0) {
            return Err(InvalidParameter {
                name: "lambda_ref",
                reason: "must be finite and non-negative",
            });
        }
        if !(e_ref.is_finite() && e_ref > 0.0) {
            return Err(InvalidParameter {
                name: "E_ref",
                reason: "must be finite and positive",
            });
        }
        if !(g.is_finite() && g > 0.0) {
            return Err(InvalidParameter {
                name: "G",
                reason: "must be finite and positive",
            });
        }
        if !(lambda_ref * (g / e_ref).exp()).is_finite() {
            return Err(InvalidParameter {
                name: "lambda_ref * exp(G / E_ref)",
                reason: "overflows",
            });
        }
        Ok(Self {
            params: [
                NamedParameter {
                    name: "lambda_ref",
                    parameter: Parameter::assumed(lambda_ref, "1/s"),
                },
                NamedParameter {
                    name: "E_ref",
                    parameter: Parameter::assumed(e_ref, "V/m"),
                },
                NamedParameter {
                    name: "G",
                    parameter: Parameter::assumed(g, "V/m"),
                },
            ],
        })
    }

    /// Natural log of the acceleration factor relative to the reference
    /// field. Returns negative infinity for a nonpositive or NaN field.
    #[must_use]
    pub(crate) fn ln_acceleration(&self, field: f64) -> f64 {
        if field.is_nan() || field <= 0.0 {
            return f64::NEG_INFINITY;
        }
        let [_, e_ref, g] = self.params.map(|p| p.parameter.value());
        g / e_ref - g / field
    }

    /// The acceleration factor `AF(E) = exp(G · (1/E_ref − 1/E))` relative to
    /// the reference field (note section 3), `0.0` for `E ≤ 0` or NaN.
    #[must_use]
    pub fn acceleration_factor(&self, field: f64) -> f64 {
        self.ln_acceleration(field).exp()
    }
}

impl GenerationRate for OneOverE {
    fn name(&self) -> &'static str {
        "one-over-e"
    }

    fn drive_kind(&self) -> DriveKind {
        DriveKind::Field
    }

    /// `λ_ref · AF(E)`. Temperature is not read (see the module
    /// documentation).
    ///
    /// # Panics
    ///
    /// Panics if [`Drive::field`] is `None`, which [`DriveKind::check`]
    /// rules out.
    fn rate(&self, drive: &Drive) -> f64 {
        let field = drive
            .field
            .expect("1/E law needs Drive::field; run DriveKind::check first");
        self.params[0].parameter.value() * self.acceleration_factor(field)
    }

    fn is_separable(&self) -> bool {
        true
    }

    /// `Arrhenius { activation_energy: 0.0 }`: the rate reads no
    /// temperature (module documentation), so a per-cell temperature gives
    /// every cell the weight `1` (issue #66).
    fn temperature_scaling(&self) -> TemperatureScaling {
        TemperatureScaling::Arrhenius {
            activation_energy: 0.0,
        }
    }

    fn parameters(&self) -> &[NamedParameter] {
        &self.params
    }

    /// The domain of the formula only: field and oxide thickness strictly
    /// positive (the smallest positive `f64` as an inclusive lower bound).
    /// The 1985 paper's one slope belongs to a single oxide thickness, its
    /// field range is not entered, and it prints no temperature range
    /// (module documentation).
    fn validity(&self) -> Validity {
        Validity {
            field: Bounds::new(Some(f64::MIN_POSITIVE), None),
            oxide_thickness: Bounds::new(Some(f64::MIN_POSITIVE), None),
            ..Validity::UNBOUNDED
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::kinetics::Quantity;
    use crate::parameter::Source;

    // Illustrative values for checking the closed form; assumed, not taken
    // from any paper (row in docs/data-provenance.md).
    const LAMBDA_REF: f64 = 2.0;
    const E_REF: f64 = 1.0e9;
    const G: f64 = 3.0e10;

    fn law() -> OneOverE {
        OneOverE::new(LAMBDA_REF, E_REF, G)
    }

    fn ln_af(law: &OneOverE, e: f64) -> f64 {
        (law.rate(&Drive::new(300.0).with_field(e)) / LAMBDA_REF).ln()
    }

    #[test]
    fn identity_and_drive_kind() {
        let law = law();
        assert_eq!(law.name(), "one-over-e");
        assert_eq!(law.drive_kind(), DriveKind::Field);
        assert!(law.is_separable());
        let drive = Drive::new(300.0).with_field(1.0e9);
        law.drive_kind().check(&drive).unwrap();
    }

    #[test]
    fn parameters_are_named_and_assumed() {
        let law = law();
        let names: Vec<_> = law.parameters().iter().map(|p| p.name).collect();
        assert_eq!(names, ["lambda_ref", "E_ref", "G"]);
        let values: Vec<_> = law
            .parameters()
            .iter()
            .map(|p| p.parameter.value())
            .collect();
        assert_eq!(values, [LAMBDA_REF, E_REF, G]);
        let units: Vec<_> = law
            .parameters()
            .iter()
            .map(|p| p.parameter.unit())
            .collect();
        assert_eq!(units, ["1/s", "V/m", "V/m"]);
        assert!(law.parameters().iter().all(|p| p.parameter.is_assumed()));
    }

    // (a) Note section 2.2 with section 3: ln AF = G (1/E_ref - 1/E), exactly
    // linear in 1/E with slope -G.
    #[test]
    fn ln_af_is_linear_in_inverse_field_with_slope_minus_g() {
        let law = law();
        let fields = [0.6e9, 0.8e9, 1.0e9, 1.25e9, 1.5e9, 2.0e9];
        for e in fields {
            let expected = G * (1.0 / E_REF - 1.0 / e);
            let got = ln_af(&law, e);
            assert!(
                (got - expected).abs() <= 1e-12 * expected.abs().max(1.0),
                "E = {e}: ln AF = {got}, expected {expected}"
            );
        }
        // Slope between any two points, in 1/E, is -G.
        for w in fields.windows(2) {
            let (e1, e2) = (w[0], w[1]);
            let slope = (ln_af(&law, e2) - ln_af(&law, e1)) / (1.0 / e2 - 1.0 / e1);
            assert!((slope / -G - 1.0).abs() < 1e-9, "slope {slope}");
        }
    }

    // (a, contrast) The same points are not linear in E: for equally spaced
    // fields the second difference of ln AF in E is far from zero, while
    // for equally spaced 1/E it vanishes.
    #[test]
    fn ln_af_is_not_linear_in_field() {
        let law = law();
        let (e0, h) = (1.0e9, 0.25e9);
        let [a, b, c] = [e0 - h, e0, e0 + h].map(|e| ln_af(&law, e));
        let second_diff_e = a - 2.0 * b + c;
        // Analytic: G (-1/(e0-h) + 2/e0 - 1/(e0+h)) = -2 G h^2 / (e0 (e0^2 - h^2)).
        let expected = -2.0 * G * h * h / (e0 * (e0 * e0 - h * h));
        assert!((second_diff_e / expected - 1.0).abs() < 1e-9);
        assert!(second_diff_e.abs() > 1.0, "{second_diff_e}");

        let (x0, dx) = (1.0 / e0, 0.2 / e0);
        let [p, q, r] = [x0 - dx, x0, x0 + dx].map(|x| ln_af(&law, 1.0 / x));
        let second_diff_inv = p - 2.0 * q + r;
        assert!(second_diff_inv.abs() < 1e-9, "{second_diff_inv}");
    }

    // (b) AF = 1 at the reference field, exactly.
    #[test]
    fn rate_at_reference_is_lambda_ref() {
        let law = law();
        assert_eq!(law.acceleration_factor(E_REF), 1.0);
        assert_eq!(law.rate(&Drive::new(300.0).with_field(E_REF)), LAMBDA_REF);
    }

    // (c) AF increases monotonically with E_ox, and is bounded above by
    // exp(G / E_ref) as E -> infinity.
    #[test]
    fn rate_increases_monotonically_with_field() {
        let law = law();
        // From 1e8 V/m up: below that exp(G (1/E_ref - 1/E)) underflows to 0
        // in f64 for these illustrative values, which is still monotone but
        // not strictly.
        let mut previous = 0.0;
        for i in 10..=400 {
            let e = f64::from(i) * 1.0e7;
            let r = law.rate(&Drive::new(300.0).with_field(e));
            assert!(r.is_finite() && r > previous, "E = {e}: {r} <= {previous}");
            previous = r;
        }
        let ceiling = LAMBDA_REF * (G / E_REF).exp();
        let huge = law.rate(&Drive::new(300.0).with_field(f64::MAX));
        assert!(huge <= ceiling && (huge / ceiling - 1.0).abs() < 1e-12);
    }

    // (d) The 1985 paper prints no temperature term, so none is modelled: the
    // rate does not depend on temperature.
    #[test]
    fn declares_no_temperature_activation_and_the_helper_agrees() {
        let law = law();
        assert_eq!(
            law.temperature_scaling(),
            TemperatureScaling::Arrhenius {
                activation_energy: 0.0
            }
        );
        let drives = [0.8e9, 1.3e9, 2.0e9].map(|e| Drive::new(300.0).with_field(e));
        crate::kinetics::tests::assert_declared_temperature_scaling(&law, &drives);
    }

    #[test]
    fn rate_does_not_depend_on_temperature() {
        let law = law();
        let at = |t: f64| law.rate(&Drive::new(t).with_field(1.3e9));
        assert_eq!(at(250.0), at(300.0));
        assert_eq!(at(300.0), at(450.0));
    }

    // Edge cases: zero, negative and NaN fields give a zero rate, the
    // E -> 0+ limit, and are outside validity.
    #[test]
    fn non_positive_field_gives_zero_rate_and_is_flagged() {
        let law = law();
        let v = law.validity();
        for e in [0.0, -1.0e9, f64::NAN] {
            let drive = Drive::new(300.0).with_field(e);
            assert_eq!(law.rate(&drive), 0.0, "E = {e}");
            let out = v.check(&drive);
            assert_eq!(out.len(), 1, "E = {e}");
            assert_eq!(out[0].quantity, Quantity::Field);
        }
        // Just above zero: tiny but in range and non-negative.
        let tiny = Drive::new(300.0).with_field(f64::MIN_POSITIVE);
        assert!(v.check(&tiny).is_empty());
        assert_eq!(law.rate(&tiny), 0.0);
        let small = Drive::new(300.0).with_field(1.0e8);
        assert!(law.rate(&small) > 0.0);
    }

    #[test]
    fn validity_flags_non_physical_thickness_only() {
        let v = law().validity();
        assert!(v.check_thickness(5.0e-9).is_none());
        assert!(v.check_thickness(1.0).is_none());
        for t in [0.0, -1.0e-9] {
            assert_eq!(
                v.check_thickness(t).map(|o| o.quantity),
                Some(Quantity::OxideThickness)
            );
        }
        // Temperature, voltage and current density are not limited.
        let drive = Drive::new(1.0e4)
            .with_field(1.0e9)
            .with_voltage(-5.0)
            .with_current_density(1.0e6);
        assert!(v.check(&drive).is_empty());
    }

    #[test]
    fn usable_as_a_trait_object() {
        let boxed: Box<dyn GenerationRate> = Box::new(law());
        let drive = Drive::new(300.0).with_field(E_REF);
        assert_eq!(boxed.rate(&drive), LAMBDA_REF);
    }

    #[test]
    #[should_panic(expected = "G must be finite and positive")]
    fn rejects_non_positive_g() {
        let _ = OneOverE::new(1.0, 1.0e9, 0.0);
    }

    #[test]
    #[should_panic(expected = "E_ref must be finite and positive")]
    fn rejects_non_positive_reference_field() {
        let _ = OneOverE::new(1.0, -1.0e9, 3.0e10);
    }

    #[test]
    #[should_panic(expected = "lambda_ref must be finite and non-negative")]
    fn rejects_negative_lambda_ref() {
        let _ = OneOverE::new(-1.0, 1.0e9, 3.0e10);
    }

    #[test]
    #[should_panic(expected = "overflows")]
    fn rejects_a_ceiling_that_overflows() {
        let _ = OneOverE::new(1.0, 1.0e9, 1.0e12);
    }

    #[test]
    fn is_not_scale_separable_and_claims_no_field_scaling() {
        use crate::kinetics::FieldScaling;
        let law = OneOverE::new(1.0, 1.0e9, 3.0e9);
        assert_eq!(law.field_scaling(), FieldScaling::General);
        // rate(2E) / rate(E) differs between fields, so no power law holds.
        let ratio = |e: f64| {
            law.rate(&Drive::new(300.0).with_field(2.0 * e))
                / law.rate(&Drive::new(300.0).with_field(e))
        };
        assert!((ratio(1.0e9) - ratio(5.0e9)).abs() > 0.1 * ratio(1.0e9));
    }

    #[test]
    fn try_new_reports_each_invalid_parameter() {
        let name = |l, e, g| OneOverE::try_new(l, e, g).unwrap_err().name;
        assert_eq!(name(-1.0, 1.0e9, 3.0e10), "lambda_ref");
        assert_eq!(name(f64::NAN, 1.0e9, 3.0e10), "lambda_ref");
        assert_eq!(name(f64::INFINITY, 1.0e9, 3.0e10), "lambda_ref");
        assert_eq!(name(1.0, 0.0, 3.0e10), "E_ref");
        assert_eq!(name(1.0, -1.0e9, 3.0e10), "E_ref");
        assert_eq!(name(1.0, f64::NAN, 3.0e10), "E_ref");
        assert_eq!(name(1.0, 1.0e9, 0.0), "G");
        assert_eq!(name(1.0, 1.0e9, -3.0), "G");
        assert_eq!(name(1.0, 1.0e9, f64::INFINITY), "G");
        let err = OneOverE::try_new(1.0, 1.0e9, 1.0e12).unwrap_err();
        assert_eq!(err.reason, "overflows");
        assert_eq!(
            err.to_string(),
            "rate-law parameter lambda_ref * exp(G / E_ref): overflows"
        );
    }

    #[test]
    fn try_new_accepts_zero_lambda_ref_and_matches_new() {
        let zero = OneOverE::try_new(0.0, 1.0e9, 3.0e10).unwrap();
        assert_eq!(zero.parameters()[0].parameter.value(), 0.0);
        assert_eq!(
            OneOverE::try_new(1.0, 1.0e9, 3.0e10).unwrap(),
            OneOverE::new(1.0, 1.0e9, 3.0e10)
        );
    }

    // Chen, Holland and Hu 1986, Fig. 2(a): H is the slope of ln(gamma alpha)
    // (and, through Eq. (4), of ln Q_BD) against 1/E. Q_BD ~ exp(+H/E)/eta
    // here, so d ln(Q_BD) / d(1/E) = H = 78 MV/cm.
    #[test]
    fn q_bd_form_built_from_h_has_slope_h_in_inverse_field() {
        let h = chen_1986::H.value();
        let ln_q_bd = |e: f64| h / e; // ln Q_BD up to a constant (eta, units)
        let fields = [
            chen_1986::FIELD_MIN,
            9.0e8,
            1.1e9,
            1.25e9,
            chen_1986::FIELD_MAX,
        ];
        for w in fields.windows(2) {
            let (e1, e2) = (w[0], w[1]);
            let slope = (ln_q_bd(e2) - ln_q_bd(e1)) / (1.0 / e2 - 1.0 / e1);
            // Closed form to rounding error; 78 MV/cm to 1e-12 relative.
            assert!((slope / 78.0e6 / 100.0 - 1.0).abs() < 1e-12, "{slope}");
        }
    }

    // Guards the MV/cm -> V/m conversion (1 MV/cm = 1e8 V/m) and the
    // citation, unit and validity metadata.
    #[test]
    fn chen_1986_h_carries_citation_unit_and_validity_in_si() {
        let h = chen_1986::H;
        assert_eq!(h.value(), 78.0 * 1.0e8);
        assert_eq!(h.unit(), "V/m");
        assert_eq!(h.source(), Source::Citation("doi:10.1109/EDL.1986.26332"));
        assert!(!h.is_assumed());
        assert!(h.uncertainty().is_none());

        use chen_1986::{FIELD_MAX, FIELD_MIN, OXIDE_THICKNESS_MAX, OXIDE_THICKNESS_MIN};
        assert_eq!(FIELD_MIN, 7.4 * 1.0e8);
        assert_eq!(FIELD_MAX, 14.2 * 1.0e8);
        const { assert!(0.0 < FIELD_MIN && FIELD_MIN < FIELD_MAX) };
        const { assert!(0.0 < OXIDE_THICKNESS_MIN && OXIDE_THICKNESS_MIN < OXIDE_THICKNESS_MAX) };
        assert_eq!(OXIDE_THICKNESS_MIN, 13.0e-9);
        assert_eq!(OXIDE_THICKNESS_MAX, 20.0e-9);
        assert_eq!(chen_1986::OXIDE_VOLTAGE_MIN, 9.0);
    }

    // The law's own G, reference field and rate stay assumed: H is not a
    // t_BD constant and is not wired into the constructor.
    #[test]
    fn shipping_h_does_not_make_any_one_over_e_parameter_sourced() {
        let law = OneOverE::new(1.0, 1.0e9, 3.0e10);
        assert!(law.parameters().iter().all(|p| p.parameter.is_assumed()));
        assert!(law
            .parameters()
            .iter()
            .all(|p| p.parameter.value() != chen_1986::H.value()));
    }
}
