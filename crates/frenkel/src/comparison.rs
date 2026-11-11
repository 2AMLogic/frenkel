//! Model comparison (M2): the four rate laws extrapolated from stress to use
//! conditions on one grid.
//!
//! Design: `docs/design/m2-kinetics.md`, section 7. Report:
//! `docs/reports/m2-model-comparison.md`, whose table is
//! [`render_markdown`] of [`table`] byte for byte
//! (`crates/frenkel/tests/m2_model_comparison.rs`).
//!
//! # What is compared
//!
//! For a separable law the shape of the `t_BD` distribution does not depend
//! on the stress, and only the scale moves (note, section 7):
//!
//! ```text
//! t_BD(use) = t_BD(stress) · AF(stress → use),   AF(stress → use) = λ(stress) / λ(use)
//! ```
//!
//! with `λ = λ_ref · AF` the per-cell rate of note section 3. `λ_ref`
//! cancels, so the ratio `t_use / t_stress` is meaningful while absolute times
//! are not (`λ_ref` is `assumed` for every law until M6). Nothing here
//! computes or prints an absolute time. Every rate is evaluated through
//! [`GenerationRate::rate`], the call the integrator makes, not through the
//! per-law `acceleration_factor` helpers.
//!
//! # The anchor
//!
//! The four laws share one sourced number: the power-law exponent `n = 44`
//! for 2.67 nm SiO₂ at 140 °C (Wu et al. 2002, Fig. 7 caption,
//! [`power_law::N_REF`]). The E model's `γ` and the 1/E law's `G` have no
//! sourced value here (the E model's paper is \[read\] and gives
//! `a = 7.2 e·Å`, but it is not used, so that every law shares the one
//! anchor; the 1/E paper is \[abstract\]), and the hydrogen-release law
//! reads a current density that M2 does not model. So the laws are anchored
//! by matching their local logarithmic voltage slope at the stress voltage
//! `V_s` to that number, [`ANCHOR_SLOPE`]:
//!
//! ```text
//! d ln λ / d ln V |_(V_s) = 44   for every law
//! E model:           γ E_s = 44,  so  p_eff = 44 k T / E_s
//! 1/E:               G / E_s = 44, so G = 44 E_s
//! power law:         n = 44 (as shipped)
//! hydrogen release:  m + k = 44 with m = 38 (the power-law branch only,
//!                    `HydrogenRelease::low_energy_only`) and J ∝ V^k, k = 6
//! ```
//!
//! with the uniform field `E = V / t_ox` of M2. The E-model and 1/E
//! constants therefore depend on `V_s`: each stress voltage gets its own
//! anchored pair ([`AnchoredLaws::new`]). With the slopes matched at `V_s`,
//! any divergence at the use voltage comes from the functional form alone
//! (log-linear in `E`, in `1/E`, or in `ln V`), not from calibration.
//!
//! The hydrogen-release current `J(V) = J₀ (V / V₀)^k` ([`current_density`])
//! is **not a conduction model**: it is the voltage dependence that makes the
//! law's slope 44, which is how the design note (section 2.4) reads the
//! paper's `T_BD ∼ V_G^−44` against `ζ ∼ E_max^38`. That reading is the
//! note's own reasoning, so `k = 6` is `assumed`. A consequence the report
//! states: with a constant `k`, hydrogen release extrapolates exactly as the
//! power law does, and only its validity flags differ.
//!
//! # Validity
//!
//! Each point is checked with [`Validity::check`](crate::kinetics::Validity::check) at both the stress and the
//! use drive, and with [`Validity::check_thickness`](crate::kinetics::Validity::check_thickness). A point outside a law's
//! validity is flagged and still shows its computed value; nothing is clamped
//! or dropped. Whether a law is checked against bounds read from its paper
//! is [`Law::bounds_read`]: for the E model and 1/E it is not, so "no flag"
//! there means "no bound applied", not "valid". (The E model's compared
//! range is read, [`FIGS_9_10_VALIDITY`](crate::kinetics::thermochemical_e::FIGS_9_10_VALIDITY),
//! but the anchored law here keeps the form's own limit; see
//! [`Law::bounds_read`].)
//!
//! Every grid and anchor value is a [`Parameter`] with a row in
//! `docs/data-provenance.md`.

use std::fmt::Write as _;

use crate::constants::{BOLTZMANN, ELEMENTARY_CHARGE};
use crate::kinetics::hydrogen_release::HydrogenRelease;
use crate::kinetics::one_over_e::OneOverE;
use crate::kinetics::power_law::{self, PowerLaw};
use crate::kinetics::thermochemical_e::ThermochemicalE;
use crate::kinetics::{Drive, GenerationRate, OutOfRange};
use crate::parameter::{Parameter, Source};

/// Oxide thickness of the grid, m: the thickness at which `n = 44` was read
/// (Wu et al. 2002, Fig. 7 caption; [`power_law::T_OX_REF`]). It lies inside
/// the power-law (1.2–5.0 nm) and hydrogen-release (1.4–3 nm) ranges.
pub const OXIDE_THICKNESS: Parameter = power_law::T_OX_REF;

/// Temperature of the grid, K. Assumed: 140 °C, the temperature of `n = 44`
/// (Wu et al. 2002, Fig. 7) and of every hydrogen-release datum (Suñé and Wu
/// 2004), the one temperature at which that law is in range. The grid is
/// isothermal, so no activation energy or `ΔH₀` thermal term enters a ratio.
pub const TEMPERATURE: Parameter = Parameter::new(413.15, "K", Source::Assumed, None);

/// Stress voltages `V_s`, V. Assumed. 4.5 V is above the hydrogen-release
/// power-law range (1.9–3.5 V, [`HydrogenRelease::low_energy_only`]), so its
/// stress point is flagged for that law.
pub const STRESS_VOLTAGES: [f64; 3] = [3.0, 3.5, 4.5];

/// Use voltages `V_u`, V. Assumed. Every value below 1.9 V is outside the
/// power-law and hydrogen-release voltage ranges.
pub const USE_VOLTAGES: [f64; 6] = [1.0, 1.2, 1.5, 1.8, 2.0, 2.5];

/// The local slope `d ln λ / d ln V` every law is given at `V_s`: the
/// sourced power-law exponent [`power_law::N_REF`] (Wu et al. 2002).
pub const ANCHOR_SLOPE: Parameter = power_law::N_REF;

/// Exponent `k` of the hydrogen-release current `J ∝ V^k`, dimensionless.
/// Assumed: `k = 44 − 38`, the design note's own reading (section 2.4) of
/// the paper's `T_BD ∼ V_G^−44` against `ζ ∼ E_max^38`; the paper does not
/// state it.
pub const CURRENT_EXPONENT: Parameter = Parameter::new(6.0, "1", Source::Assumed, None);

/// Current density `J₀` at [`CURRENT_ANCHOR_VOLTAGE`], A/m². Assumed: chosen
/// inside the hydrogen-release range (6e1–3e6 A/m²) so that the current
/// bound is exercised; it cancels in every ratio. Not a conduction model.
pub const CURRENT_ANCHOR: Parameter = Parameter::new(1.0e4, "A/m^2", Source::Assumed, None);

/// Voltage `V₀` at which `J = J₀`, V. Assumed: the hydrogen-release
/// `V_ref` (2.5 V), a point inside the law's range.
pub const CURRENT_ANCHOR_VOLTAGE: Parameter = Parameter::new(2.5, "V", Source::Assumed, None);

/// Zero-field activation enthalpy `ΔH₀` of the anchored E model, J (2.0 eV).
/// Assumed. It cancels in every isothermal ratio, but it sets the model's
/// own field limit `ΔH₀ / p_eff` ([`ThermochemicalE::model_validity`]); the
/// anchor gives `p_eff E_s = 44 k T ≈ 1.567 eV`, so any `ΔH₀` above that
/// keeps every grid field inside the limit.
pub const DH0: Parameter =
    Parameter::new(2.0 * ELEMENTARY_CHARGE.value(), "J", Source::Assumed, None);

/// Local-field factor `L` of the anchored E model, dimensionless. Assumed:
/// only `p_eff = p₀ L` enters the rate, so `L = 1` puts all of `p_eff` in
/// `p₀`.
pub const LOCAL_FIELD_FACTOR: Parameter = Parameter::new(1.0, "1", Source::Assumed, None);

/// Relative step `h` of the central difference in [`local_log_slope`]:
/// `V e^(±h)`. Numerical parameter, assumed.
pub const SLOPE_STEP: f64 = 1.0e-4;

/// Relative difference below which two ratios are printed as tied in the
/// ordering column. Assumed: far above the rounding of the rate evaluations
/// (about 1e-14) and far below any functional-form difference on the grid.
pub const TIE_REL_TOL: f64 = 1.0e-9;

/// Tolerance on the central-difference slope `d ln λ / d ln V` against
/// [`ANCHOR_SLOPE`]. Assumed: the truncation error of a step of
/// [`SLOPE_STEP`] is about 1e-7 for these laws and the rounding about 1e-10.
/// Shared by `crates/frenkel/tests/m2_model_comparison.rs` and
/// [`crate::validation_report`].
pub const SLOPE_TOL: f64 = 1.0e-5;

/// Relative tolerance on the hydrogen-release to power-law ratio, which the
/// two laws share analytically (`h / p = 1`). Assumed: far above the
/// rounding of the rate evaluations (about 1e-14). Shared by the same test
/// and [`crate::validation_report`].
pub const ORDER_TOL: f64 = 1.0e-12;

/// The four M2 laws, in table order.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Law {
    /// Thermochemical E model (McPherson and Mogul 1998).
    ThermochemicalE,
    /// 1/E model (Chen, Holland and Hu 1985).
    OneOverE,
    /// Power-law voltage acceleration (Wu et al. 2002).
    PowerLaw,
    /// Hydrogen release (Suñé and Wu 2004).
    HydrogenRelease,
}

impl Law {
    /// All four, in table order.
    pub const ALL: [Self; 4] = [
        Self::ThermochemicalE,
        Self::OneOverE,
        Self::PowerLaw,
        Self::HydrogenRelease,
    ];

    /// Short label used in the ordering column.
    #[must_use]
    pub const fn short(self) -> &'static str {
        match self {
            Self::ThermochemicalE => "E",
            Self::OneOverE => "1/E",
            Self::PowerLaw => "P",
            Self::HydrogenRelease => "H",
        }
    }

    /// Column heading.
    #[must_use]
    pub const fn heading(self) -> &'static str {
        match self {
            Self::ThermochemicalE => "E model",
            Self::OneOverE => "1/E",
            Self::PowerLaw => "power law",
            Self::HydrogenRelease => "hydrogen release",
        }
    }

    /// Whether the law, as built here, is checked against validity bounds
    /// read from its paper. The power law and hydrogen release ship ranges
    /// read from \[read\] papers (note, sections 2.3 and 2.4). The 1/E law
    /// ships only the domain of its formula (its paper is \[abstract\],
    /// section 2.2). The E model's paper is \[read\] (section 2.1) and its
    /// compared range is available as
    /// [`FIGS_9_10_VALIDITY`](crate::kinetics::thermochemical_e::FIGS_9_10_VALIDITY),
    /// but the anchored E model of this comparison and of the rating keeps
    /// [`ThermochemicalE::model_validity`]. That range (9 to 11 MV/cm, 298
    /// to 398 K) is where the paper compares its own `ΔH₀` and `a` with
    /// data; the anchored law has a different `p_eff`, and the grid
    /// (413.15 K) lies outside it everywhere. Whether to flag the anchored
    /// law against it is a separate decision (#96 leaves the tables
    /// unchanged), so this is false for the E model.
    #[must_use]
    pub const fn bounds_read(self) -> bool {
        matches!(self, Self::PowerLaw | Self::HydrogenRelease)
    }

    /// Whether [`GenerationRate::is_separable`] holds for the law.
    #[must_use]
    pub const fn is_separable(self) -> bool {
        !matches!(self, Self::HydrogenRelease)
    }
}

/// The hydrogen-release current density `J(V) = J₀ (V / V₀)^k`, A/m², from
/// [`CURRENT_ANCHOR`], [`CURRENT_ANCHOR_VOLTAGE`] and [`CURRENT_EXPONENT`].
/// An anchor for the comparison, not a conduction model.
#[must_use]
pub fn current_density(voltage: f64) -> f64 {
    CURRENT_ANCHOR.value()
        * (voltage / CURRENT_ANCHOR_VOLTAGE.value()).powf(CURRENT_EXPONENT.value())
}

/// The drive at gate voltage `voltage`: voltage, uniform field
/// `V / t_ox`, the anchored [`current_density`] and [`TEMPERATURE`]. Every
/// law reads its own entries from it.
#[must_use]
pub fn drive(voltage: f64) -> Drive {
    Drive::new(TEMPERATURE.value())
        .with_voltage(voltage)
        .with_field(voltage / OXIDE_THICKNESS.value())
        .with_current_density(current_density(voltage))
}

/// The four laws, anchored at one stress voltage.
#[derive(Debug, Clone, PartialEq)]
pub struct AnchoredLaws {
    stress_voltage: f64,
    e_model: ThermochemicalE,
    one_over_e: OneOverE,
    power_law: PowerLaw,
    hydrogen_release: HydrogenRelease,
}

impl AnchoredLaws {
    /// The laws anchored at `stress_voltage` (V): `λ_ref = 1` 1/s at the
    /// stress field for the E model and 1/E (so their rate at `V_s` is 1),
    /// `p_eff = 44 k T / E_s`, `G = 44 E_s`; the power law as shipped and
    /// hydrogen release on its exponent-38 branch only
    /// ([`HydrogenRelease::low_energy_only`]: the comparison is of the
    /// functional forms, and the tabulated branch above 3.5 V is not one).
    ///
    /// # Panics
    ///
    /// If `stress_voltage` is not finite and positive.
    #[must_use]
    pub fn new(stress_voltage: f64) -> Self {
        assert!(
            stress_voltage.is_finite() && stress_voltage > 0.0,
            "stress voltage must be finite and positive"
        );
        let field = stress_voltage / OXIDE_THICKNESS.value();
        let slope = ANCHOR_SLOPE.value();
        let assumed = |v, unit| Parameter::new(v, unit, Source::Assumed, None);
        let e_model = ThermochemicalE::new(
            assumed(1.0, "1/s"),
            assumed(field, "V/m"),
            TEMPERATURE,
            DH0,
            assumed(p_eff(stress_voltage) / LOCAL_FIELD_FACTOR.value(), "C m"),
            LOCAL_FIELD_FACTOR,
        )
        .expect("anchored E-model parameters are valid");
        Self {
            stress_voltage,
            e_model,
            one_over_e: OneOverE::new(1.0, field, slope * field),
            power_law: PowerLaw::new(OXIDE_THICKNESS.value())
                .expect("2.67 nm is inside the power-law range"),
            hydrogen_release: HydrogenRelease::low_energy_only(),
        }
    }

    /// The stress voltage the laws are anchored at, V.
    #[must_use]
    pub const fn stress_voltage(&self) -> f64 {
        self.stress_voltage
    }

    /// The anchored E model.
    #[must_use]
    pub const fn e_model(&self) -> &ThermochemicalE {
        &self.e_model
    }

    /// The anchored 1/E law.
    #[must_use]
    pub const fn one_over_e(&self) -> &OneOverE {
        &self.one_over_e
    }

    /// The power law, as shipped.
    #[must_use]
    pub const fn power_law(&self) -> &PowerLaw {
        &self.power_law
    }

    /// Hydrogen release, as shipped.
    #[must_use]
    pub const fn hydrogen_release(&self) -> &HydrogenRelease {
        &self.hydrogen_release
    }

    /// `law` as the trait object the integrator consumes.
    #[must_use]
    pub fn get(&self, law: Law) -> &dyn GenerationRate {
        match law {
            Law::ThermochemicalE => &self.e_model,
            Law::OneOverE => &self.one_over_e,
            Law::PowerLaw => &self.power_law,
            Law::HydrogenRelease => &self.hydrogen_release,
        }
    }
}

/// The anchored effective dipole moment `p_eff = 44 k T / E_s`, C m, for the
/// E model at `stress_voltage` (V).
#[must_use]
pub fn p_eff(stress_voltage: f64) -> f64 {
    ANCHOR_SLOPE.value() * BOLTZMANN.value() * TEMPERATURE.value()
        / (stress_voltage / OXIDE_THICKNESS.value())
}

/// `p_eff E_s = 44 k T`, in eV: the dipole energy at the stress field the
/// anchor implies. Independent of `V_s`.
#[must_use]
pub fn dipole_energy_ev() -> f64 {
    ANCHOR_SLOPE.value() * BOLTZMANN.value() * TEMPERATURE.value() / ELEMENTARY_CHARGE.value()
}

/// The local slope `d ln λ / d ln V` of `law` at `voltage`, by a central
/// difference over `V e^(±h)`, `h =` [`SLOPE_STEP`], on
/// [`GenerationRate::rate`] at [`drive`].
#[must_use]
pub fn local_log_slope(law: &dyn GenerationRate, voltage: f64) -> f64 {
    let up = law.rate(&drive(voltage * SLOPE_STEP.exp())).ln();
    let down = law.rate(&drive(voltage * (-SLOPE_STEP).exp())).ln();
    (up - down) / (2.0 * SLOPE_STEP)
}

/// One law at one (stress, use) pair.
#[derive(Debug, Clone, PartialEq)]
pub struct Point {
    /// The law.
    pub law: Law,
    /// `t_use / t_stress = AF(stress → use) = λ(V_s) / λ(V_u)`.
    pub ratio: f64,
    /// Entries of the stress drive (and the oxide thickness) outside the
    /// law's validity.
    pub out_at_stress: Vec<OutOfRange>,
    /// Entries of the use drive (and the oxide thickness) outside the law's
    /// validity.
    pub out_at_use: Vec<OutOfRange>,
}

impl Point {
    /// True if either drive is outside the law's validity.
    #[must_use]
    pub fn is_flagged(&self) -> bool {
        !(self.out_at_stress.is_empty() && self.out_at_use.is_empty())
    }
}

/// One (stress, use) pair, with a [`Point`] per law in [`Law::ALL`] order.
#[derive(Debug, Clone, PartialEq)]
pub struct Row {
    /// Stress voltage `V_s`, V.
    pub stress_voltage: f64,
    /// Use voltage `V_u`, V.
    pub use_voltage: f64,
    /// One point per law, in [`Law::ALL`] order.
    pub points: [Point; 4],
}

impl Row {
    /// The point of `law`.
    #[must_use]
    pub fn point(&self, law: Law) -> &Point {
        &self.points[Law::ALL.iter().position(|&l| l == law).expect("in ALL")]
    }

    /// The laws ordered by `t_use / t_stress`, shortest first, with ties
    /// (relative difference below [`TIE_REL_TOL`]) joined by `=` and listed
    /// in [`Law::ALL`] order, e.g. `E < P = H < 1/E`. Listing a tie in a
    /// fixed order keeps the text independent of the last bits of the
    /// tied values.
    #[must_use]
    pub fn ordering(&self) -> String {
        let mut sorted: Vec<&Point> = self.points.iter().collect();
        sorted.sort_by(|a, b| a.ratio.total_cmp(&b.ratio));
        let mut groups: Vec<Vec<&Point>> = Vec::new();
        for point in sorted {
            let tied = groups.last().and_then(|g| g.last()).is_some_and(|last| {
                (point.ratio - last.ratio).abs()
                    <= TIE_REL_TOL * point.ratio.abs().max(last.ratio.abs())
            });
            if tied {
                groups.last_mut().expect("non-empty").push(point);
            } else {
                groups.push(vec![point]);
            }
        }
        let index = |p: &&Point| Law::ALL.iter().position(|&l| l == p.law);
        groups
            .into_iter()
            .map(|mut g| {
                g.sort_by_key(index);
                g.iter()
                    .map(|p| p.law.short())
                    .collect::<Vec<_>>()
                    .join(" = ")
            })
            .collect::<Vec<_>>()
            .join(" < ")
    }

    /// `log10` of the 1/E ratio over the E-model ratio: how many decades
    /// apart the two exponential-family laws extrapolate.
    #[must_use]
    pub fn e_spread_decades(&self) -> f64 {
        (self.point(Law::OneOverE).ratio / self.point(Law::ThermochemicalE).ratio).log10()
    }
}

fn out_of_range(law: &dyn GenerationRate, voltage: f64) -> Vec<OutOfRange> {
    let validity = law.validity();
    let mut out = validity.check(&drive(voltage));
    out.extend(validity.check_thickness(OXIDE_THICKNESS.value()));
    out
}

/// The comparison of one (stress, use) pair, with the laws anchored at
/// `stress_voltage`.
#[must_use]
pub fn compare(stress_voltage: f64, use_voltage: f64) -> Row {
    let laws = AnchoredLaws::new(stress_voltage);
    let stress = drive(stress_voltage);
    let usage = drive(use_voltage);
    let points = Law::ALL.map(|law| {
        let rate = laws.get(law);
        rate.drive_kind()
            .check(&stress)
            .expect("the comparison drive sets every entry");
        Point {
            law,
            ratio: rate.rate(&stress) / rate.rate(&usage),
            out_at_stress: out_of_range(rate, stress_voltage),
            out_at_use: out_of_range(rate, use_voltage),
        }
    });
    Row {
        stress_voltage,
        use_voltage,
        points,
    }
}

/// The full grid, [`STRESS_VOLTAGES`] × [`USE_VOLTAGES`], in that order.
/// Serial and a fixed function of the constants above.
#[must_use]
pub fn table() -> Vec<Row> {
    STRESS_VOLTAGES
        .iter()
        .flat_map(|&vs| USE_VOLTAGES.iter().map(move |&vu| compare(vs, vu)))
        .collect()
}

fn flags(list: &[OutOfRange]) -> String {
    list.iter()
        .map(|o| o.quantity.symbol())
        .collect::<Vec<_>>()
        .join(", ")
}

fn cell(point: &Point) -> String {
    let mut s = format!("{:.3e}", point.ratio);
    let mut parts = Vec::new();
    if !point.out_at_use.is_empty() {
        parts.push(format!("use {}", flags(&point.out_at_use)));
    }
    if !point.out_at_stress.is_empty() {
        parts.push(format!("stress {}", flags(&point.out_at_stress)));
    }
    if !parts.is_empty() {
        let _ = write!(s, " **OUT: {}**", parts.join("; "));
    }
    s
}

/// The Markdown the report embeds between its marker comments: the anchor
/// table (per `V_s`: the derived constants and each law's measured local
/// slope) and the comparison table of `rows` (`t_use / t_stress` per law,
/// flags, the 1/E-over-E spread and the ordering).
#[must_use]
pub fn render_markdown(rows: &[Row]) -> String {
    let mut s = String::new();
    let _ = writeln!(
        s,
        "Anchor at each stress voltage (`p_eff E_s = 44 k T = {:.4} eV` at {} K for every `V_s`):\n",
        dipole_energy_ev(),
        TEMPERATURE.value()
    );
    s.push_str(
        "| `V_s` (V) | `E_s` (V/m) | `p_eff` (C m) | `G` (V/m) | `J(V_s)` (A/m^2) \
         | slope E | slope 1/E | slope P | slope H |\n",
    );
    s.push_str("|---|---|---|---|---|---|---|---|---|\n");
    let mut stress_voltages: Vec<f64> = rows.iter().map(|r| r.stress_voltage).collect();
    stress_voltages.dedup();
    for vs in stress_voltages {
        let laws = AnchoredLaws::new(vs);
        let e_s = vs / OXIDE_THICKNESS.value();
        let _ = write!(
            s,
            "| {vs} | {e_s:.4e} | {:.4e} | {:.4e} | {:.4e} |",
            p_eff(vs),
            ANCHOR_SLOPE.value() * e_s,
            current_density(vs)
        );
        for law in Law::ALL {
            let _ = write!(s, " {:.4} |", local_log_slope(laws.get(law), vs));
        }
        s.push('\n');
    }
    s.push_str(
        "\n`t_use / t_stress` (= `AF(stress -> use)`; ratios only, no absolute time). \
         **OUT** marks a point outside the law's `Validity`, at the use or the stress \
         drive, with the quantity (`V`, `J`, `E`, `T`, `t_ox`); the value is still the \
         computed one.\n\n",
    );
    let _ = write!(s, "| `V_s` (V) | `V_u` (V) | `V_u / V_s` |");
    for law in Law::ALL {
        let _ = write!(s, " {} |", law.heading());
    }
    s.push_str(" 1/E over E (decades) | shortest to longest |\n");
    s.push_str("|---|---|---|---|---|---|---|---|---|\n");
    for row in rows {
        let _ = write!(
            s,
            "| {} | {} | {:.4} |",
            row.stress_voltage,
            row.use_voltage,
            row.use_voltage / row.stress_voltage
        );
        for point in &row.points {
            let _ = write!(s, " {} |", cell(point));
        }
        let _ = writeln!(s, " {:.1} | {} |", row.e_spread_decades(), row.ordering());
    }
    s
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn dipole_energy_is_44_kt() {
        // 44 * 8.617333e-5 eV/K * 413.15 K = 1.5665 eV.
        assert!((dipole_energy_ev() - 1.5665).abs() < 1e-4);
        assert!(DH0.value() / ELEMENTARY_CHARGE.value() > dipole_energy_ev());
    }

    #[test]
    fn current_exponent_closes_the_hydrogen_slope() {
        let m = HydrogenRelease::low_energy_only()
            .parameters()
            .iter()
            .find(|p| p.name == "m")
            .unwrap()
            .parameter
            .value();
        assert_eq!(m + CURRENT_EXPONENT.value(), ANCHOR_SLOPE.value());
    }

    #[test]
    fn current_density_is_j0_at_v0() {
        assert_eq!(
            current_density(CURRENT_ANCHOR_VOLTAGE.value()),
            CURRENT_ANCHOR.value()
        );
    }

    #[test]
    fn ordering_marks_ties() {
        let row = compare(3.0, 3.0);
        assert_eq!(row.ordering(), "E = 1/E = P = H");
    }
}
