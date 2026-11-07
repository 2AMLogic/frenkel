//! Hydrogen release from the anode interface: a current-driven generation law.
//!
//! Source: J. Suñé and E. Y. Wu, "Hydrogen-release mechanisms in the
//! breakdown of thin SiO₂ films", Phys. Rev. Lett. 92, 087601 (2004),
//! doi:10.1103/PhysRevLett.92.087601 **\[read\]** (open copy in the UAB
//! repository, record 114408). Design: `docs/design/m2-kinetics.md`,
//! section 2.4.
//!
//! # What the paper gives
//!
//! - The **defect generation efficiency** `ζ` is "the number of generated
//!   defects per injected carrier" (p. 087601-1). The paper extracts it from
//!   charge-to-breakdown statistics through the percolation model, Eq. (1).
//!   Defects are therefore generated at a rate proportional to the injected
//!   electron flux `J/q` times `ζ`.
//! - `ζ` depends on the maximum energy of the injected electrons at the anode,
//!   `E_max`, and **not on the current**: plotted against `E_max`, the data
//!   for all thicknesses fall on one curve (Fig. 2 and its discussion on
//!   p. 087601-2 and -3), and at fixed voltage `ζ` is almost independent of
//!   `T_ox` (Fig. 3). The multiple-electron (current-dependent) mechanism is
//!   rejected for the range studied, "down to 1.9 V and `T_ox` ≥ 1.4 nm".
//! - "Only in the ballistic regime (`T_ox` < 3 nm) and when a FET is biased in
//!   accumulation, `E_max` is precisely equal to `V_G`" (p. 087601-2). This law
//!   is written for that regime, so `E_max = q|V|`.
//! - In the low-energy region `ζ` follows a power law in `E_max` with exponent
//!   38 (Fig. 2 caption, "The solid line is a power law fit (exponent equal
//!   to 38) in the low energy region").
//!
//! # The law
//!
//! With the ratio to a reference condition (note, section 3):
//!
//! ```text
//! λ = λ_ref · (|J| / J_ref) · ζ(|V|) / ζ(V_ref),   ζ(V) ∝ V^m,  m = 38
//!   = λ_ref · (|J| / J_ref) · (|V| / V_ref)^m
//! ```
//!
//! The carrier flux per cell and the defect-per-cell conversion are absorbed
//! in `λ_ref` (`assumed`, calibrated in M6). Magnitudes are used because the
//! paper's `E_max` "allows one to cancel the polarity dependence" of `Q_BD`
//! (p. 087601-2): the yield is set by the energy, not by the sign of the bias.
//! `|V|` equals the electron energy only for the accumulation polarity, where
//! the source gives `E_max = qV_G`; the law reads `|V|` as that energy and
//! does not check the polarity.
//!
//! # No zero-yield threshold
//!
//! The paper's "energy threshold of about 5–6 eV" (Fig. 2 inset, linear
//! scale) is where `ζ` becomes large: the onset of direct electronic
//! excitation of the Si–H bond. Below it `ζ` is the steep power law above,
//! not zero. So the law has **no cut-off**: the rate is zero only when no
//! current flows (`J = 0`) or no energy is delivered (`V = 0`). Below the
//! lowest stressed voltage, 1.9 V, the law is an extrapolation and
//! [`GenerationRate::validity`] flags it (`voltage.min`).
//!
//! # Temperature
//!
//! The paper stresses at one temperature, 140 °C. It says both the release
//! and the bulk reaction depend on temperature but gives no form, so this law
//! has no temperature dependence and its validity range in temperature is
//! the single point 413.15 K. Any other temperature is reported by
//! [`Validity::check`].
//!
//! # Relation to the other M2 laws
//!
//! - **1/E (anode hole injection, #25):** a different released species
//!   (holes; the paper says "recent results raise serious doubts about the
//!   role of holes") and a different yield form (`exp(−G/E)` against a power
//!   law in energy).
//! - **Power law (Wu and Suñé 2005, #26):** the same physical picture stated
//!   per unit time. The paper notes `T_BD ∼ V_G^−44` (p. 087601-2) while
//!   `ζ ∼ E_max^38`; the difference is the voltage dependence of `J`, which
//!   this law takes as a drive instead of folding into the exponent.

use crate::kinetics::{
    Bounds, Drive, DriveKind, GenerationRate, NamedParameter, TemperatureScaling, Validity,
};
use crate::parameter::{Parameter, Source};

/// Citation key of Suñé and Wu (2004); appears verbatim in
/// `docs/data-provenance.md`.
const SUNE_WU_2004: &str = "doi:10.1103/PhysRevLett.92.087601";

/// Lowest stressed gate voltage of the paper, V: "down to 1.9 V"
/// (p. 087601-3).
const V_MIN: f64 = 1.9;

/// Upper end of the low-energy power-law region, V, read by eye from Fig. 2
/// (the data leave the exponent-38 line at about 3.5 eV). Not digitized.
const V_MAX: f64 = 3.5;

/// Current-density range of the ballistic (`T_ox` < 3 nm) data in Fig. 1(a),
/// A/m², read by eye from the axis (about 10^−2.2 to 10^2.5 A/cm²).
const J_MIN: f64 = 6.0e1;
/// See [`J_MIN`].
const J_MAX: f64 = 3.0e6;

/// Stress temperature of all the paper's data, 140 °C, in K (p. 087601-1).
const T_STRESS: f64 = 413.15;

/// Thinnest oxide of Figs. 1(a) and 2, m (captions: "1.4 to 5 nm").
const TOX_MIN: f64 = 1.4e-9;
/// Upper end of the ballistic regime in which `E_max = qV`, m
/// ("`T_ox` < 3 nm", p. 087601-2). [`Bounds`] are inclusive, so 3 nm itself
/// is accepted.
const TOX_MAX: f64 = 3.0e-9;

/// The hydrogen-release law of Suñé and Wu (2004); see the module
/// documentation for the equation and its source.
#[derive(Debug, Clone, PartialEq)]
pub struct HydrogenRelease {
    params: [NamedParameter; 4],
}

impl HydrogenRelease {
    const LAMBDA_REF: usize = 0;
    const J_REF: usize = 1;
    const V_REF: usize = 2;
    const M: usize = 3;

    /// The law with the paper's exponent and assumed reference condition.
    ///
    /// - `lambda_ref` = 1 1/s: the rate per vacant cell at the reference,
    ///   `assumed` until calibrated (M6, note section 3).
    /// - `J_ref` = 1·10⁴ A/m² (1 A/cm²), `V_ref` = 2.5 V: an `assumed`
    ///   reference inside the paper's range. They fix where `AF = 1` and do
    ///   not change any ratio between conditions.
    /// - `m` = 38: the power-law exponent of `ζ(E_max)`, Suñé and Wu (2004),
    ///   Fig. 2 caption. No uncertainty is stated.
    #[must_use]
    pub const fn new() -> Self {
        Self {
            params: [
                NamedParameter {
                    name: "lambda_ref",
                    parameter: Parameter::new(1.0, "1/s", Source::Assumed, None),
                },
                NamedParameter {
                    name: "J_ref",
                    parameter: Parameter::new(1.0e4, "A/m^2", Source::Assumed, None),
                },
                NamedParameter {
                    name: "V_ref",
                    parameter: Parameter::new(2.5, "V", Source::Assumed, None),
                },
                NamedParameter {
                    name: "m",
                    parameter: Parameter::new(38.0, "1", Source::Citation(SUNE_WU_2004), None),
                },
            ],
        }
    }

    fn value(&self, index: usize) -> f64 {
        self.params[index].parameter.value()
    }

    /// The generation efficiency relative to the reference voltage,
    /// `ζ(|V|) / ζ(V_ref) = (|V| / V_ref)^m` (Suñé and Wu 2004, Fig. 2).
    #[must_use]
    pub fn relative_yield(&self, voltage: f64) -> f64 {
        (voltage.abs() / self.value(Self::V_REF)).powf(self.value(Self::M))
    }
}

impl Default for HydrogenRelease {
    fn default() -> Self {
        Self::new()
    }
}

impl GenerationRate for HydrogenRelease {
    fn name(&self) -> &'static str {
        "hydrogen-release"
    }

    fn drive_kind(&self) -> DriveKind {
        DriveKind::VoltageAndCurrent
    }

    /// `λ_ref · (|J| / J_ref) · (|V| / V_ref)^m`, 1/s. Reads
    /// [`Drive::voltage`] and [`Drive::current_density`]; panics if either
    /// is unset (the caller runs [`DriveKind::check`] first).
    fn rate(&self, drive: &Drive) -> f64 {
        let voltage = drive
            .voltage
            .expect("hydrogen release reads the voltage; run DriveKind::check first");
        let current_density = drive
            .current_density
            .expect("hydrogen release reads the current density; run DriveKind::check first");
        self.value(Self::LAMBDA_REF)
            * (current_density.abs() / self.value(Self::J_REF))
            * self.relative_yield(voltage)
    }

    /// `false`: the rate reads [`Drive::current_density`], which defects
    /// change once conduction feedback exists (M4), so the rate is not fixed
    /// in advance by the stress profile (trait documentation; note, section
    /// 6, "current-driven laws ... become non-separable").
    fn is_separable(&self) -> bool {
        false
    }

    /// `Arrhenius { activation_energy: 0.0 }`: the paper gives one
    /// temperature and no temperature dependence, so the rate reads none
    /// and every cell of a temperature field has the weight `1` (issue
    /// #66). A cell away from 140 °C is reported by
    /// [`GenerationRate::validity`], not modelled.
    fn temperature_scaling(&self) -> TemperatureScaling {
        TemperatureScaling::Arrhenius {
            activation_energy: 0.0,
        }
    }

    fn parameters(&self) -> &[NamedParameter] {
        &self.params
    }

    /// The paper's range: 1.9 to 3.5 V (ballistic, low-energy region),
    /// the ballistic current densities of Fig. 1(a), 140 °C only, and
    /// `T_ox` from 1.4 to 3 nm. No field limit is stated; the law does not
    /// read the field.
    fn validity(&self) -> Validity {
        Validity {
            voltage: Bounds::new(Some(V_MIN), Some(V_MAX)),
            current_density: Bounds::new(Some(J_MIN), Some(J_MAX)),
            temperature: Bounds::new(Some(T_STRESS), Some(T_STRESS)),
            oxide_thickness: Bounds::new(Some(TOX_MIN), Some(TOX_MAX)),
            ..Validity::UNBOUNDED
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::kinetics::Quantity;
    use crate::testing::within_ref;

    fn drive(voltage: f64, current_density: f64) -> Drive {
        Drive::new(T_STRESS)
            .with_voltage(voltage)
            .with_current_density(current_density)
    }

    fn close(a: f64, b: f64) -> bool {
        within_ref(a, b, 1e-12)
    }

    #[test]
    fn declares_a_current_driven_non_separable_law() {
        let law = HydrogenRelease::new();
        assert_eq!(law.drive_kind(), DriveKind::VoltageAndCurrent);
        assert!(!law.is_separable());
        assert_eq!(law.name(), "hydrogen-release");
    }

    #[test]
    fn missing_current_density_is_caught_by_the_drive_check() {
        let law = HydrogenRelease::new();
        let err = law
            .drive_kind()
            .check(&Drive::new(T_STRESS).with_voltage(2.5))
            .unwrap_err();
        assert_eq!(err.quantity, Quantity::CurrentDensity);
    }

    // (e) AF = 1 at the reference: λ = λ_ref.
    #[test]
    fn reference_condition_gives_lambda_ref() {
        let law = HydrogenRelease::new();
        assert_eq!(law.rate(&drive(2.5, 1.0e4)), 1.0);
    }

    // (a) The rate is linear in J at fixed V and T: ζ does not depend on the
    // current (Suñé and Wu 2004, Fig. 2 and p. 087601-3).
    #[test]
    fn rate_is_linear_in_current_density() {
        let law = HydrogenRelease::new();
        let r1 = law.rate(&drive(2.2, 1.0e3));
        for k in [3.0, 10.0, 1.0e3] {
            assert!(close(law.rate(&drive(2.2, k * 1.0e3)), k * r1));
        }
    }

    // (b) The yield follows ζ ∝ E_max^38 with E_max = qV (Fig. 2 caption,
    // ballistic regime). Expected ratios computed analytically:
    // 1.1^38 = 37.404_343_444_773_63, 1.2^38 = 1020.674_699_978_530_8,
    // (2.0 / 2.5)^38 = 2.076_918_743_413_935_3e-4.
    #[test]
    fn voltage_dependence_is_the_papers_power_law() {
        let law = HydrogenRelease::new();
        let j = 1.0e4;
        let r = |v: f64| law.rate(&drive(v, j));
        assert!(close(r(2.2) / r(2.0), 37.404_343_444_773_63));
        assert!(close(r(2.4) / r(2.0), 1_020.674_699_978_530_8));
        assert!(close(r(2.0), 2.076_918_743_413_935_3e-4));
        // The log-log slope is the exponent at every voltage in range.
        for v in [1.9, 2.3, 3.0, 3.5] {
            let slope = (r(v * 1.01) / r(v)).ln() / 1.01_f64.ln();
            assert!((slope - 38.0).abs() < 1e-9);
        }
        // Polarity: the yield is set by |V| (E_max cancels the polarity).
        assert!(close(law.rate(&drive(-2.2, -1.0e4)), r(2.2)));
    }

    // (c) Zero without current or without energy, never negative or
    // non-finite; there is no cut-off above V = 0 (module docs).
    #[test]
    fn zero_without_current_or_voltage_and_never_negative() {
        let law = HydrogenRelease::new();
        assert_eq!(law.rate(&drive(2.5, 0.0)), 0.0);
        assert_eq!(law.rate(&drive(0.0, 1.0e4)), 0.0);
        let below = law.rate(&drive(1.0, 1.0e4));
        assert!(below > 0.0 && below < law.rate(&drive(1.9, 1.0e4)));
        for v in [-5.0, -1.9, 0.0, 0.5, 1.9, 2.5, 3.5, 6.0, 10.0] {
            for j in [-1.0e6, 0.0, 1.0, 1.0e4, 1.0e7] {
                let r = law.rate(&drive(v, j));
                assert!(r.is_finite() && r >= 0.0, "rate({v}, {j}) = {r}");
            }
        }
    }

    // (d) The paper gives no temperature dependence (one temperature,
    // 140 °C): the rate ignores T, and validity flags any other T.
    #[test]
    fn no_temperature_dependence_and_only_140_c_is_in_range() {
        let law = HydrogenRelease::new();
        let at = |t: f64| Drive::new(t).with_voltage(2.5).with_current_density(1.0e4);
        assert_eq!(law.rate(&at(300.0)), law.rate(&at(T_STRESS)));
        assert!(law.validity().check(&at(T_STRESS)).is_empty());
        let out = law.validity().check(&at(300.0));
        assert_eq!(out.len(), 1);
        assert_eq!(out[0].quantity, Quantity::Temperature);
    }

    #[test]
    fn declares_no_temperature_activation_and_the_helper_agrees() {
        let law = HydrogenRelease::new();
        assert_eq!(
            law.temperature_scaling(),
            TemperatureScaling::Arrhenius {
                activation_energy: 0.0
            }
        );
        // J = 0 gives a zero rate at every temperature (0/0 is skipped).
        let drives = [drive(2.0, 1.0e4), drive(3.0, 1.0e5), drive(2.5, 0.0)];
        crate::kinetics::tests::assert_declared_temperature_scaling(&law, &drives);
    }

    #[test]
    fn drives_and_thicknesses_outside_the_paper_are_flagged() {
        let v = HydrogenRelease::new().validity();
        // Inclusive bounds: the lowest stressed voltage itself is in range.
        assert!(v.check(&drive(V_MIN, 1.0e4)).is_empty());
        let below = v.check(&drive(1.8, 1.0e4));
        assert_eq!(below.len(), 1);
        assert_eq!(below[0].quantity, Quantity::Voltage);
        let q: Vec<_> = v
            .check(&drive(4.0, 1.0e7))
            .iter()
            .map(|o| o.quantity)
            .collect();
        assert_eq!(q, [Quantity::Voltage, Quantity::CurrentDensity]);
        assert!(v.check_thickness(2.0e-9).is_none());
        assert!(v.check_thickness(TOX_MAX).is_none());
        assert_eq!(
            v.check_thickness(4.2e-9).map(|o| o.quantity),
            Some(Quantity::OxideThickness)
        );
        assert!(v.check_thickness(1.0e-9).is_some());
    }

    #[test]
    fn parameters_are_cited_or_assumed() {
        let law = HydrogenRelease::new();
        let names: Vec<_> = law.parameters().iter().map(|p| p.name).collect();
        assert_eq!(names, ["lambda_ref", "J_ref", "V_ref", "m"]);
        for p in &law.parameters()[..3] {
            assert!(p.parameter.is_assumed());
        }
        let m = law.parameters()[3].parameter;
        assert_eq!(m.source(), Source::Citation(SUNE_WU_2004));
        assert_eq!(m.value(), 38.0);
    }
}
