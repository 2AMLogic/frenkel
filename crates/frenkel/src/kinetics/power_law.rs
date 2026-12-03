//! Power-law voltage acceleration of oxide breakdown (note, section 2.3).
//!
//! # Sources and what was read
//!
//! - E. Y. Wu, E. J. Nowak, A. Vayshenker, W. L. Lai and D. L. Harmon, "CMOS
//!   scaling beyond the 100-nm node with silicon-dioxide-based gate
//!   dielectrics," IBM J. Res. Dev. 46(2/3), 287 (2002),
//!   doi:10.1147/rd.462.0287 (key [`WU2002`]). **\[read\]**: section 4
//!   (voltage dependence), section 6 (temperature dependence), section 8,
//!   Eqs. (4) to (6), Figs. 6 to 8. Its figures are reprinted from Wu et al.,
//!   IEDM 2000 and IEEE Trans. Device Mater. Reliab. 1, 69 (2001), which are
//!   \[unchecked\].
//! - E. Y. Wu and J. Suñé, Microelectron. Reliab. 45, 1809 (2005),
//!   doi:10.1016/j.microrel.2005.04.004, the paper the design note names.
//!   **\[read\]**: sections 3 to 8 (pp. 1812–1829), Eqs. (4) to (15), Figs. 3,
//!   4, 10 to 17, 22 and 25. Confirms `T_BD ∝ V_G^(−n)` with `γ(V) = n / V` and
//!   `n ≈ 44` (`43.4, 44.0, 42.9, 41.6 ± 3` in Fig. 12 for 1.67 and 2.45 nm
//!   NFET inversion; `n = 44` line in Fig. 13 across 1.2 to 5.0 nm NFET and
//!   1.6 to 5.0 nm PFET at 140 °C), `n` constant within ~10 % across `T_OX` to
//!   first order (Fig. 11, p. 1817), and non-Arrhenius temperature dependence
//!   (Figs. 14 to 17, 30 to 200 °C) with no single `E_a` quoted. Stored
//!   constants stay keyed to [`WU2002`], where they were first read.
//!
//! # The law
//!
//! Wu et al. (2002), Eq. (4): `(V / T_BD) ∂T_BD/∂V = const = n(T)` (the
//! paper prints the magnitude; `T_BD` falls with `V`). At fixed temperature
//! this is the power law `T_BD ∝ V^(−n)`. Its local exponential slope
//! `γ(V) = −∂ ln T_BD/∂V = n / V` is linear in `1/V`, which is how Fig. 6
//! tests it across oxides from 1.2 nm to 5.0 nm. The temperature factor is
//! the Arrhenius form `exp(E_a / k_B T)` of the design note, section 2.3.
//! With `AF = TF(ref) / TF(V, T)` (note, section 3):
//!
//! ```text
//! rate = λ_ref · (V / V_ref)^n · exp[(E_a / k_B) (1/T_ref − 1/T)]
//! ```
//!
//! # Thickness dependence
//!
//! `n(t_ox) = n_ref + (dn/dt_ox)(t_ox − t_ox,ref)` and
//! `E_a(t_ox) = E_a,ref + (dE_a/dt_ox)(t_ox − t_ox,ref)`, evaluated once by
//! [`PowerLaw::new`] or [`PowerLaw::with_activation_energy`]. Wu et al. (2002) give both slopes as zero inside
//! 1.2 nm to 5.0 nm: Eq. (5) and the text under it (p. 294) state that the
//! voltage acceleration at a fixed `T_BD` is the same "irrespective of
//! temperature or `T_OX`", Fig. 6 puts every thickness on one power law, and
//! p. 291 calls the apparent thickness dependence of an exponential-law
//! acceleration "an artifact" of stressing thinner oxides at lower voltage.
//! Section 6 (p. 293) attributes the strong temperature dependence of thin
//! oxides "not \[to\] the small value of `T_OX` ... but rather \[to\] the low
//! stress voltage". The linear form is a first-order expansion about the
//! thickness at which `n` was read; the paper fixes its slope, not the form.
//!
//! # Simplifications against the paper
//!
//! Wu et al. (2002) report more than this law models. Stated here so that an
//! output can say so:
//!
//! - `n` depends on temperature, `n(T)` in Eq. (4): about a fixed voltage the
//!   acceleration is larger at lower temperature (section 6, finding 3).
//!   Here `n` is constant, read at 140 °C (Fig. 7).
//! - The temperature dependence is non-Arrhenius, Eq. (6):
//!   `T_BD = T_BD0(V) exp(a(V)/T + b(V)/T²)`, with voltage-dependent `a`,
//!   `b`. The paper gives no values for them. Here `E_a` is a single
//!   constant: by default the `Assumed` placeholder [`E_A_REF`], or the
//!   caller's own via [`PowerLaw::with_activation_energy`]. Only its sign is
//!   taken from the paper (Fig. 8: `T_BD` is shorter at higher temperature).
//!
//! # Voltage sign
//!
//! The rate reads `V` as the stress magnitude: Fig. 6 puts both gate
//! polarities on one line, so a caller passes `|V|`. For `V ≤ 0` the rate is
//! `0.0`, the limit of `V^n` as `V → 0⁺`. [`PowerLaw::validity`] excludes
//! such a drive, so `Validity::check` flags it.

use crate::constants::{BOLTZMANN, ELEMENTARY_CHARGE};
use crate::kinetics::InvalidParameter;
use crate::kinetics::{
    Bounds, Drive, DriveKind, GenerationRate, NamedParameter, OutOfRange, TemperatureScaling,
    Validity,
};
use crate::parameter::{Parameter, Source};
use std::fmt;

/// Citation key of Wu et al., IBM J. Res. Dev. 46(2/3), 287 (2002). It
/// appears verbatim in the Source cell of each cited row in
/// `docs/data-provenance.md`.
pub const WU2002: &str = "doi:10.1147/rd.462.0287";

/// Formula reference of the thickness-dependent parameters `n` and `E_a`.
const THICKNESS_FORMULA: &str =
    "first-order expansion about t_ox_ref, crates/frenkel/src/kinetics/power_law.rs";

/// Absolute rate scale at the reference condition, 1/s. Assumed: no
/// acceleration paper supplies it; calibrated in M6 (note, section 3).
pub const LAMBDA_REF: Parameter = Parameter::assumed(1.0, "1/s");

/// Reference voltage `V_ref`, V. Assumed: a point inside the validated
/// voltage range, at which `AF = 1`.
pub const V_REF: Parameter = Parameter::assumed(4.0, "V");

/// Reference temperature `T_ref`, K. Assumed: 140 °C, the temperature at
/// which [`N_REF`] was read (Wu et al. 2002, Fig. 7), so `AF` at `T_ref`
/// uses `n` at the temperature it was measured.
pub const T_REF: Parameter = Parameter::assumed(413.15, "K");

/// Oxide thickness `t_ox,ref` at which [`N_REF`] was read, m. Wu et al.
/// (2002), Fig. 7 caption: "2.67-nm oxides".
pub const T_OX_REF: Parameter = Parameter::new(2.67e-9, "m", Source::Citation(WU2002), None);

/// Power-law exponent `n` at `t_ox,ref`, dimensionless. Wu et al. (2002),
/// Fig. 7 caption: `T_BD` fitted with `V^(−n)`, "n = 44", for 2.67-nm
/// oxides at 140 °C. No uncertainty is stated.
pub const N_REF: Parameter = Parameter::new(44.0, "1", Source::Citation(WU2002), None);

/// Thickness slope `dn/dt_ox` of the exponent, 1/m. Zero: Wu et al. (2002),
/// Eq. (5) and the text under it (p. 294), and Fig. 6 (one power law for
/// 1.2 nm to 5.0 nm). The paper's statement, not a fit.
pub const DN_DTOX: Parameter = Parameter::new(0.0, "1/m", Source::Citation(WU2002), None);

/// Default activation energy `E_a` at `t_ox,ref`, J (1.0 eV), used by
/// [`PowerLaw::new`]. Overridable: [`PowerLaw::with_activation_energy`] takes
/// the caller's own value. Assumed: a placeholder. Wu et al. (2002) give no activation energy (Eq. (6) is
/// non-Arrhenius, with unstated voltage-dependent coefficients); only the
/// sign, `T_BD` shorter at higher `T` (Fig. 8), is taken from the paper.
pub const E_A_REF: Parameter = Parameter::assumed(ELEMENTARY_CHARGE.value(), "J");

/// Thickness slope `dE_a/dt_ox`, J/m. Zero: Wu et al. (2002), section 6
/// (p. 293), the strong temperature dependence of thin oxides is due to
/// the low stress voltage, not to `T_OX`. The paper's statement, not a fit.
pub const DEA_DTOX: Parameter = Parameter::new(0.0, "J/m", Source::Citation(WU2002), None);

/// The validated range of Wu et al. (2002).
///
/// - Oxide thickness 1.2 nm to 5.0 nm: Fig. 6 caption.
/// - Voltage 1.9 V to 6.0 V: the span of the Fig. 6 data, `1/V_G` from about
///   0.167 to 0.527 1/V (digitized, ±0.01 1/V).
/// - Temperature 303.15 K to 473.15 K: Fig. 8, 30 °C to 200 °C.
///
/// Field and current density are not read and stay unbounded.
pub const VALIDITY: Validity = Validity {
    field: Bounds::UNBOUNDED,
    voltage: Bounds::new(Some(1.9), Some(6.0)),
    current_density: Bounds::UNBOUNDED,
    temperature: Bounds::new(Some(303.15), Some(473.15)),
    injected_flux: Bounds::UNBOUNDED,
    carrier_energy: Bounds::UNBOUNDED,
    oxide_thickness: Bounds::new(Some(1.2e-9), Some(5.0e-9)),
};

/// Why a [`PowerLaw`] could not be built.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum PowerLawError {
    /// The oxide thickness is outside the validated range (or NaN).
    Thickness(OutOfRange),
    /// The caller-supplied activation energy has the wrong unit label or is
    /// not finite and positive.
    ActivationEnergy(InvalidParameter),
}

impl fmt::Display for PowerLawError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Thickness(e) => e.fmt(f),
            Self::ActivationEnergy(e) => e.fmt(f),
        }
    }
}

impl std::error::Error for PowerLawError {}

/// Power-law voltage acceleration for one oxide thickness.
///
/// Reads [`Drive::voltage`] and [`Drive::temperature`] only
/// ([`DriveKind::Voltage`]). The module documentation gives the law, its
/// sources and what it leaves out.
#[derive(Debug, Clone, PartialEq)]
pub struct PowerLaw {
    t_ox: f64,
    params: [NamedParameter; 10],
}

impl PowerLaw {
    /// The law for an oxide of thickness `t_ox` (m), with `n(t_ox)` and
    /// `E_a(t_ox)` evaluated here.
    ///
    /// # Errors
    ///
    /// Returns the [`OutOfRange`] from [`Validity::check_thickness`] when
    /// `t_ox` is outside the validated 1.2 nm to 5.0 nm (or is NaN). The law
    /// does not extrapolate in thickness.
    pub fn new(t_ox: f64) -> Result<Self, OutOfRange> {
        Self::build(t_ox, E_A_REF)
    }

    /// As [`PowerLaw::new`], with the caller's activation energy `e_a_ref`
    /// (at `t_ox,ref`, J) in place of the `Assumed` default [`E_A_REF`].
    /// The supplied [`Parameter`], with its own source, is recorded as the
    /// `"E_a_ref"` entry of [`GenerationRate::parameters`].
    ///
    /// # Errors
    ///
    /// [`PowerLawError::Thickness`] as for [`PowerLaw::new`];
    /// [`PowerLawError::ActivationEnergy`] when `e_a_ref` is not labelled
    /// `"J"` (an eV value is refused, not misread) or is not finite and
    /// strictly positive.
    pub fn with_activation_energy(t_ox: f64, e_a_ref: Parameter) -> Result<Self, PowerLawError> {
        let v = e_a_ref.value();
        let reason = if e_a_ref.unit() != "J" {
            Some("unit label differs from the SI unit the law expects")
        } else if !(v.is_finite() && v > 0.0) {
            Some("must be finite and positive")
        } else {
            None
        };
        if let Some(reason) = reason {
            return Err(PowerLawError::ActivationEnergy(InvalidParameter {
                name: "E_a_ref",
                reason,
            }));
        }
        Self::build(t_ox, e_a_ref).map_err(PowerLawError::Thickness)
    }

    fn build(t_ox: f64, e_a_ref: Parameter) -> Result<Self, OutOfRange> {
        if let Some(out) = VALIDITY.check_thickness(t_ox) {
            return Err(out);
        }
        let dt = t_ox - T_OX_REF.value();
        let n = N_REF.value() + DN_DTOX.value() * dt;
        let e_a = e_a_ref.value() + DEA_DTOX.value() * dt;
        let named = |name, parameter| NamedParameter { name, parameter };
        Ok(Self {
            t_ox,
            params: [
                named("lambda_ref", LAMBDA_REF),
                named("V_ref", V_REF),
                named("T_ref", T_REF),
                named("t_ox_ref", T_OX_REF),
                named("n_ref", N_REF),
                named("dn/dt_ox", DN_DTOX),
                named("E_a_ref", e_a_ref),
                named("dE_a/dt_ox", DEA_DTOX),
                named(
                    "n",
                    Parameter::new(n, "1", Source::Formula(THICKNESS_FORMULA), None),
                ),
                named(
                    "E_a",
                    Parameter::new(e_a, "J", Source::Formula(THICKNESS_FORMULA), None),
                ),
            ],
        })
    }

    /// The oxide thickness the law was built for, m.
    #[must_use]
    pub const fn oxide_thickness(&self) -> f64 {
        self.t_ox
    }

    /// The power-law exponent `n(t_ox)`, dimensionless.
    #[must_use]
    pub const fn exponent(&self) -> f64 {
        self.params[8].parameter.value()
    }

    /// The activation energy `E_a(t_ox)`, J.
    #[must_use]
    pub const fn activation_energy(&self) -> f64 {
        self.params[9].parameter.value()
    }

    /// The acceleration factor `AF = TF(ref) / TF(V, T)` (note, section 3),
    /// dimensionless. `0.0` for `V ≤ 0` (module documentation).
    #[must_use]
    pub fn acceleration_factor(&self, voltage: f64, temperature: f64) -> f64 {
        if voltage <= 0.0 {
            return 0.0;
        }
        let voltage_factor = (voltage / V_REF.value()).powf(self.exponent());
        let inv_t = 1.0 / T_REF.value() - 1.0 / temperature;
        let thermal_factor = (self.activation_energy() / BOLTZMANN.value() * inv_t).exp();
        voltage_factor * thermal_factor
    }
}

impl GenerationRate for PowerLaw {
    fn name(&self) -> &'static str {
        "power-law"
    }

    fn drive_kind(&self) -> DriveKind {
        DriveKind::Voltage
    }

    /// `λ_ref · AF(V, T)`, 1/s.
    ///
    /// # Panics
    ///
    /// If [`Drive::voltage`] is `None` (a drive that has not passed
    /// [`DriveKind::check`]).
    fn rate(&self, drive: &Drive) -> f64 {
        let voltage = drive.voltage.expect("checked by DriveKind::check");
        LAMBDA_REF.value() * self.acceleration_factor(voltage, drive.temperature)
    }

    /// `true`. The law reads no current density, so for a uniform M2 drive
    /// its rate is `g(t)` alone. It also factorises per cell:
    /// `rate(c·V) = c^n · rate(V)`, so a per-cell scale enters as `c_i^n`.
    fn is_separable(&self) -> bool {
        true
    }

    /// `Arrhenius { activation_energy: E_a(t_ox) }`. The law is exactly
    /// `(V part) × exp[(E_a/k_B)(1/T_ref − 1/T)]` with a constant `n` and one
    /// `E_a` fixed at construction, so the ratio between two temperatures
    /// is the same for every voltage (issue #66). A zero rate (`V ≤ 0`)
    /// stays zero at every temperature.
    fn temperature_scaling(&self) -> TemperatureScaling {
        TemperatureScaling::Arrhenius {
            activation_energy: self.activation_energy(),
        }
    }

    fn parameters(&self) -> &[NamedParameter] {
        &self.params
    }

    fn validity(&self) -> Validity {
        VALIDITY
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::kinetics::Quantity;
    use crate::testing::within_ref as close;

    // Expected values below are computed from Wu et al. (2002), Eq. (4)
    // (power law in V) and the Arrhenius factor of note section 2.3.

    const T_OX: f64 = 2.0e-9;

    fn law() -> PowerLaw {
        PowerLaw::new(T_OX).unwrap()
    }

    #[test]
    fn declares_its_activation_energy_and_the_helper_agrees() {
        let law = law();
        assert_eq!(
            law.temperature_scaling(),
            TemperatureScaling::Arrhenius {
                activation_energy: law.activation_energy()
            }
        );
        let drives = [1.5, 2.0, 3.0, 0.0].map(|v| Drive::new(300.0).with_voltage(v));
        crate::kinetics::tests::assert_declared_temperature_scaling(&law, &drives);
    }

    #[test]
    fn af_is_one_at_the_reference() {
        let law = law();
        let drive = Drive::new(T_REF.value()).with_voltage(V_REF.value());
        law.drive_kind().check(&drive).unwrap();
        assert!(close(
            law.acceleration_factor(V_REF.value(), T_REF.value()),
            1.0,
            1e-15
        ));
        assert!(close(law.rate(&drive), LAMBDA_REF.value(), 1e-15));
    }

    // (a) Eq. (4): AF(V2)/AF(V1) = (V2/V1)^n at fixed T, so ln AF is linear in
    // ln V with slope n.
    #[test]
    fn af_ratio_is_the_voltage_ratio_to_the_n() {
        let law = law();
        let t = 350.0;
        for (v1, v2) in [(2.0, 3.0), (3.0, 5.5), (4.0, 6.0)] {
            let ratio = law.acceleration_factor(v2, t) / law.acceleration_factor(v1, t);
            assert!(close(ratio, (v2 / v1).powf(44.0), 1e-12), "{v1} {v2}");
        }
        let ln_af = |v: f64| law.acceleration_factor(v, t).ln();
        let vs = [2.0_f64, 2.5, 3.2, 4.1, 5.3, 6.5];
        for w in vs.windows(2) {
            let slope = (ln_af(w[1]) - ln_af(w[0])) / (w[1].ln() - w[0].ln());
            assert!(close(slope, 44.0, 1e-10), "slope {slope}");
        }
    }

    // (b) Fig. 8: T_BD is shorter at higher T, so AF rises with T, and the
    // Arrhenius form makes ln AF linear in 1/T with slope −E_a/k_B.
    #[test]
    fn temperature_factor_is_arrhenius_with_the_papers_sign() {
        let law = law();
        let v = 3.0;
        let temps = [303.15, 350.0, 413.15, 473.15];
        let af: Vec<f64> = temps
            .iter()
            .map(|&t| law.acceleration_factor(v, t))
            .collect();
        assert!(af.windows(2).all(|w| w[1] > w[0]), "{af:?}");
        let expected = -law.activation_energy() / BOLTZMANN.value();
        for i in 1..temps.len() {
            let slope = (af[i].ln() - af[i - 1].ln()) / (1.0 / temps[i] - 1.0 / temps[i - 1]);
            assert!(close(slope, expected, 1e-9), "slope {slope}");
        }
        // 1 eV over 303.15 K -> 473.15 K: exp[(q/k_B)(1/303.15 − 1/473.15)].
        let q_over_k = ELEMENTARY_CHARGE.value() / BOLTZMANN.value();
        let want = (q_over_k * (1.0 / 303.15 - 1.0 / 473.15)).exp();
        assert!(close(af[3] / af[0], want, 1e-12));
    }

    // (c) Eq. (5), Fig. 6 and p. 293: n and E_a do not depend on t_ox in
    // 1.2 nm to 5.0 nm. Both ends of the range give the read values.
    #[test]
    fn exponent_is_thickness_independent_as_the_paper_reports() {
        let thin = PowerLaw::new(1.2e-9).unwrap();
        let thick = PowerLaw::new(5.0e-9).unwrap();
        for law in [&thin, &thick, &law()] {
            assert_eq!(law.exponent(), N_REF.value());
            assert_eq!(law.activation_energy(), E_A_REF.value());
        }
        assert_eq!(thin.oxide_thickness(), 1.2e-9);
        assert_eq!(
            thin.acceleration_factor(2.5, 330.0),
            thick.acceleration_factor(2.5, 330.0)
        );
    }

    // (e) A power law is not an exponential: γ(V) = d ln AF / dV = n / V, so
    // γ is linear in 1/V (Fig. 6) and ln AF is concave in V.
    #[test]
    fn power_law_is_not_exponential_in_v() {
        let law = law();
        let ln_af = |v: f64| law.acceleration_factor(v, T_REF.value()).ln();
        let h = 1e-4;
        for v in [2.0, 3.0, 4.0, 5.0, 6.0] {
            let gamma = (ln_af(v + h) - ln_af(v - h)) / (2.0 * h);
            assert!(close(gamma * v, 44.0, 1e-6), "gamma {gamma} at {v}");
        }
        // Equal steps in V: an exponential law would give equal increments.
        let inc: Vec<f64> = [2.0_f64, 3.0, 4.0, 5.0, 6.0]
            .windows(2)
            .map(|w| ln_af(w[1]) - ln_af(w[0]))
            .collect();
        for (w, want) in inc.windows(2).zip([3.0_f64 / 2.0, 4.0 / 3.0, 5.0 / 4.0]) {
            assert!(w[1] < w[0]);
            // n ln(v2/v1) for consecutive steps: 44 ln(3/2), 44 ln(4/3), ...
            assert!(close(w[0], 44.0 * want.ln(), 1e-10));
        }
    }

    // The caller's E_a replaces the default: ln AF slope in 1/T is -E_a/k_B.
    #[test]
    fn supplied_activation_energy_is_used_and_recorded() {
        let (t1, t2, v) = (320.0_f64, 440.0_f64, 3.0);
        let base = law().acceleration_factor(v, t1) / law().acceleration_factor(v, t2);
        assert!(close(
            base,
            ((E_A_REF.value() / BOLTZMANN.value()) * (1.0 / t2 - 1.0 / t1)).exp(),
            1e-12
        ));
        for ev in [0.4_f64, 0.7, 1.3] {
            let e = ev * ELEMENTARY_CHARGE.value();
            let given = Parameter::new(e, "J", Source::Citation("doi:test"), None);
            let law = PowerLaw::with_activation_energy(T_OX, given).unwrap();
            assert_eq!(law.activation_energy(), e);
            let ratio = law.acceleration_factor(v, t1) / law.acceleration_factor(v, t2);
            let want = ((e / BOLTZMANN.value()) * (1.0 / t2 - 1.0 / t1)).exp();
            assert!(close(ratio, want, 1e-12), "{ev} eV");
            let rec = law
                .parameters()
                .iter()
                .find(|p| p.name == "E_a_ref")
                .unwrap();
            assert_eq!(rec.parameter, given);
            assert!(!rec.parameter.is_assumed());
        }
    }

    #[test]
    fn default_construction_is_the_assumed_e_a() {
        let a = PowerLaw::new(T_OX).unwrap();
        let b = PowerLaw::with_activation_energy(T_OX, E_A_REF).unwrap();
        assert_eq!(a, b);
        assert_eq!(a.activation_energy(), E_A_REF.value());
    }

    #[test]
    fn invalid_activation_energy_is_rejected() {
        let ev = ELEMENTARY_CHARGE.value();
        // `Parameter` itself refuses NaN and infinities.
        for v in [0.0, -ev] {
            let err =
                PowerLaw::with_activation_energy(T_OX, Parameter::assumed(v, "J")).unwrap_err();
            assert!(
                matches!(err, PowerLawError::ActivationEnergy(e) if e.name == "E_a_ref"),
                "{v}"
            );
        }
        // An eV-labelled value is refused, not misread.
        let in_ev = Parameter::assumed(1.0, "eV");
        assert!(matches!(
            PowerLaw::with_activation_energy(T_OX, in_ev),
            Err(PowerLawError::ActivationEnergy(_))
        ));
        // Thickness still checked, at both ends with an override.
        let ok = Parameter::assumed(ev, "J");
        for t in [1.2e-9, 5.0e-9] {
            assert!(PowerLaw::with_activation_energy(t, ok).is_ok());
        }
        assert!(matches!(
            PowerLaw::with_activation_energy(6.0e-9, ok),
            Err(PowerLawError::Thickness(_))
        ));
    }

    #[test]
    fn non_positive_voltage_gives_no_rate_and_is_flagged() {
        let law = law();
        for v in [0.0, -3.0] {
            let drive = Drive::new(300.0).with_voltage(v);
            assert_eq!(law.rate(&drive), 0.0);
            let q: Vec<_> = law
                .validity()
                .check(&drive)
                .iter()
                .map(|o| o.quantity)
                .collect();
            assert!(q.contains(&Quantity::Voltage));
        }
    }

    #[test]
    fn drive_and_thickness_outside_the_paper_are_flagged() {
        let law = law();
        let v = law.validity();
        assert!(v.check(&Drive::new(350.0).with_voltage(3.0)).is_empty());
        let out = v.check(&Drive::new(500.0).with_voltage(1.0));
        let q: Vec<_> = out.iter().map(|o| o.quantity).collect();
        assert_eq!(q, [Quantity::Voltage, Quantity::Temperature]);
        assert!(v.check_thickness(T_OX).is_none());
        for t_ox in [1.0e-9, 6.0e-9, f64::NAN] {
            assert_eq!(
                v.check_thickness(t_ox).map(|o| o.quantity),
                Some(Quantity::OxideThickness)
            );
            let err = PowerLaw::new(t_ox).unwrap_err();
            assert_eq!(err.quantity, Quantity::OxideThickness);
        }
    }

    #[test]
    fn reads_voltage_only_and_is_separable() {
        let law = law();
        assert_eq!(law.name(), "power-law");
        assert_eq!(law.drive_kind(), DriveKind::Voltage);
        assert!(law.is_separable());
        let bare = Drive::new(350.0).with_voltage(3.0);
        let full = bare.with_field(1.0e9).with_current_density(1.0e4);
        assert_eq!(law.rate(&bare), law.rate(&full));
        // Per-cell scale c enters as c^n.
        let c: f64 = 1.1;
        let scaled = Drive::new(350.0).with_voltage(c * 3.0);
        assert!(close(
            law.rate(&scaled),
            c.powf(44.0) * law.rate(&bare),
            1e-12
        ));
        let boxed: Box<dyn GenerationRate> = Box::new(law);
        assert!(boxed.rate(&bare).is_finite());
    }

    #[test]
    fn every_parameter_is_cited_formula_or_assumed_with_a_row() {
        let doc = include_str!("../../../../docs/data-provenance.md");
        let law = law();
        let names: Vec<_> = law.parameters().iter().map(|p| p.name).collect();
        assert_eq!(
            names,
            [
                "lambda_ref",
                "V_ref",
                "T_ref",
                "t_ox_ref",
                "n_ref",
                "dn/dt_ox",
                "E_a_ref",
                "dE_a/dt_ox",
                "n",
                "E_a"
            ]
        );
        for p in law.parameters() {
            let row = doc
                .lines()
                .find(|l| l.starts_with(&format!("| `power_law` `{}`", p.name)))
                .unwrap_or_else(|| panic!("no provenance row for {}", p.name));
            assert!(row.contains("power_law.rs"), "{row}");
            match p.parameter.source() {
                Source::Citation(key) => assert!(row.contains(key), "{row}"),
                Source::Formula(_) => assert!(row.contains("formula"), "{row}"),
                Source::Assumed => assert!(row.contains("assumed"), "{row}"),
            }
        }
        for name in ["lambda_ref", "V_ref", "T_ref", "E_a_ref"] {
            let p = law.parameters().iter().find(|p| p.name == name).unwrap();
            assert!(p.parameter.is_assumed(), "{name}");
        }
    }
}
