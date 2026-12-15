//! Model comparison (M2): rate laws extrapolated from stress to use
//! conditions. Two comparisons: the four gate-oxide laws on one voltage grid
//! ([`table`]) and, for the dielectric between neighbouring conductors
//! (#769), the √E and impact-damage laws with the E model and 1/E as
//! comparators at one field point ([`interconductor_comparison`]).
//!
//! Design: `docs/design/m2-kinetics.md`, section 7. Report:
//! `docs/reports/m2-model-comparison.md`, whose tables are
//! [`render_markdown`] of [`table`] byte for byte
//! (`crates/frenkel/tests/m2_model_comparison.rs`): the gate-oxide tables,
//! then the inter-conductor table.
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
//! # The anchor of the gate-oxide laws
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
//! is [`Law::bounds_read`]. For the E model and 1/E, a point passes when it
//! satisfies the model domain. (The E model's compared
//! range is read, [`FIGS_9_10_VALIDITY`](crate::kinetics::thermochemical_e::FIGS_9_10_VALIDITY),
//! but the anchored law here keeps the form's own limit; see
//! [`Law::bounds_read`].)
//!
//! # Inter-conductor comparison
//!
//! The second comparison is for the dielectric between neighbouring
//! conductors (#769): the √E law ([`SqrtE`], Chen et al. 2006, \[read\]) and
//! the impact-damage law ([`ImpactDamage`], Lloyd et al. 2006, \[read\]) at
//! one stress field, one use field and one temperature, with the E model and
//! 1/E as comparators ([`InterconductorLaw`]). The point is that of section 5
//! of `docs/reports/m8-interconductor.md`: stress 5.0 MV/cm, use 0.5 MV/cm,
//! 150 °C ([`INTERCONDUCTOR_STRESS_FIELD`], [`INTERCONDUCTOR_USE_FIELD`],
//! [`INTERCONDUCTOR_TEMPERATURE`]). The drive is the field alone
//! ([`interconductor_drive`]); nothing reads a voltage or a current.
//!
//! - √E law: Chen's Fig. 3 fit, `Ea = 2.38 eV − 0.26 eV/V^(1/2) · √V` at
//!   the paper's 0.1 µm spacing ([`chen_2006::EA0`], [`chen_2006::g_fit`]),
//!   Schottky form, checked against the measured stress matrix of Table 1
//!   ([`chen_2006::VALIDITY`]: 2.25 to 5.5 MV/cm, 75 to 295 °C).
//! - Impact damage: the fit to the Impact Model curve of Lloyd et al.'s
//!   Fig. 3 ([`LLOYD_FIG3_GAMMA`], [`LLOYD_FIG3_A`]), checked against that
//!   figure's simulated 2 to 5 MV/cm fit range ([`TDDB_FIELD_RANGE`]). The
//!   paper states no constants: these are figure-fit illustration inputs of
//!   a simulation in arbitrary time units, not material data.
//! - E model and 1/E comparators: anchored as the gate-oxide laws are, by
//!   matching their local logarithmic field slope at `E_s` to that of the √E
//!   law, `s = g √E_s / (2 k T)` ([`interconductor_anchor_slope`]), so
//!   `p_eff = s k T / E_s` and `G = s E_s` ([`InterconductorLaws::new`]).
//!   Neither paper gives a range for a low-k dielectric, so neither
//!   comparator is checked against source bounds
//!   ([`InterconductorLaw::bounds_applied`]). Both retain their model-domain checks.
//!
//! With `r = E_u / E_s` the exponents of `t_use / t_stress` under that
//! anchor are `s (1 − r)` (E), `2 s (1 − √r)` (√E) and `s (1/r − 1)` (1/E),
//! so for `r < 1` the order E < √E < 1/E is the functional form alone. The
//! impact-damage law brings its own constants; its two exponent terms are
//! equal at [`ImpactDamage::crossover_field`], and below it the `a / E` term
//! steepens the law as the field falls. Ratios are evaluated through
//! [`GenerationRate::rate`]. The ordering and decades use the log ratios
//! directly so they can distinguish ratios that overflow. A use field
//! outside a law's source field range is flagged as an extrapolation
//! ([`InterconductorPoint::extrapolates`]).
//!
//! Every grid and anchor value is a [`Parameter`] with a row in
//! `docs/data-provenance.md`.

use std::f64::consts::LN_10;
use std::fmt::Write as _;

use crate::constants::{BOLTZMANN, ELEMENTARY_CHARGE};
use crate::kinetics::hydrogen_release::HydrogenRelease;
use crate::kinetics::impact_damage::{self, ImpactDamage, TDDB_FIELD_RANGE};
use crate::kinetics::one_over_e::OneOverE;
use crate::kinetics::power_law::{self, PowerLaw};
use crate::kinetics::sqrt_e::{self, chen_2006, SqrtE};
use crate::kinetics::thermochemical_e::ThermochemicalE;
use crate::kinetics::{Bounds, Drive, GenerationRate, OutOfRange, Quantity, Validity};
use crate::parameter::{Parameter, Source};

/// Oxide thickness of the grid, m: the thickness at which `n = 44` was read
/// (Wu et al. 2002, Fig. 7 caption; [`power_law::T_OX_REF`]). It lies inside
/// the power-law (1.2–5.0 nm) and hydrogen-release (1.4–3 nm) ranges.
pub const OXIDE_THICKNESS: Parameter = power_law::T_OX_REF;

/// Temperature of the grid, K. Assumed: 140 °C, the temperature of `n = 44`
/// (Wu et al. 2002, Fig. 7) and of every hydrogen-release datum (Suñé and Wu
/// 2004), the one temperature at which that law is in range. The grid is
/// isothermal, so no activation energy or `ΔH₀` thermal term enters a ratio.
pub const TEMPERATURE: Parameter = Parameter::assumed(413.15, "K");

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
pub const CURRENT_EXPONENT: Parameter = Parameter::assumed(6.0, "1");

/// Current density `J₀` at [`CURRENT_ANCHOR_VOLTAGE`], A/m². Assumed: chosen
/// inside the hydrogen-release range (6e1–3e6 A/m²) so that the current
/// bound is exercised; it cancels in every ratio. Not a conduction model.
pub const CURRENT_ANCHOR: Parameter = Parameter::assumed(1.0e4, "A/m^2");

/// Voltage `V₀` at which `J = J₀`, V. Assumed: the hydrogen-release
/// `V_ref` (2.5 V), a point inside the law's range.
pub const CURRENT_ANCHOR_VOLTAGE: Parameter = Parameter::assumed(2.5, "V");

/// Zero-field activation enthalpy `ΔH₀` of the anchored E model, J (2.0 eV).
/// Assumed. It cancels in every isothermal ratio, but it sets the model's
/// own field limit `ΔH₀ / p_eff` ([`ThermochemicalE::model_validity`]); the
/// anchor gives `p_eff E_s = 44 k T ≈ 1.567 eV`, so any `ΔH₀` above that
/// keeps every grid field inside the limit.
pub const DH0: Parameter = Parameter::assumed(2.0 * ELEMENTARY_CHARGE.value(), "J");

/// Local-field factor `L` of the anchored E model, dimensionless. Assumed:
/// only `p_eff = p₀ L` enters the rate, so `L = 1` puts all of `p_eff` in
/// `p₀`.
pub const LOCAL_FIELD_FACTOR: Parameter = Parameter::assumed(1.0, "1");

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
        let assumed = Parameter::assumed;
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
    /// joined by `=`, e.g. `E < P = H < 1/E`, as [`InterconductorComparison::ordering`]
    /// does for the inter-conductor laws.
    #[must_use]
    pub fn ordering(&self) -> String {
        ordering(
            self.points.iter().map(|p| (p.ratio, p.law.short())),
            |a, b| {
                a == b
                    || (a.is_finite()
                        && b.is_finite()
                        && (a - b).abs() <= TIE_REL_TOL * a.abs().max(b.abs()))
            },
        )
    }

    /// `log10` of the 1/E ratio over the E-model ratio: how many decades
    /// apart the two exponential-family laws extrapolate.
    #[must_use]
    pub fn e_spread_decades(&self) -> f64 {
        (self.point(Law::OneOverE).ratio / self.point(Law::ThermochemicalE).ratio).log10()
    }
}

/// Laws ordered by increasing value, with ties joined by `=` in input order
/// to keep the text independent of the last bits of tied values.
fn ordering<'a>(
    laws: impl Iterator<Item = (f64, &'a str)>,
    is_tie: impl Fn(f64, f64) -> bool,
) -> String {
    let entries: Vec<(f64, &str)> = laws.collect();
    let mut sorted: Vec<usize> = (0..entries.len()).collect();
    sorted.sort_by(|&a, &b| entries[a].0.total_cmp(&entries[b].0));
    let mut groups: Vec<Vec<usize>> = Vec::new();
    for i in sorted {
        let tied = groups
            .last()
            .and_then(|g| g.last())
            .is_some_and(|&last| is_tie(entries[i].0, entries[last].0));
        if tied {
            groups.last_mut().expect("non-empty").push(i);
        } else {
            groups.push(vec![i]);
        }
    }
    groups
        .into_iter()
        .map(|mut g| {
            g.sort_unstable();
            g.iter()
                .map(|&i| entries[i].1)
                .collect::<Vec<_>>()
                .join(" = ")
        })
        .collect::<Vec<_>>()
        .join(" < ")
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

/// Temperature of the inter-conductor comparison, K: 150 °C, the 150 °C
/// column of Chen et al. 2006 Table 2 (p. 50), the 150 °C point of their
/// Fig. 4 (p. 48) and the temperature of Lloyd et al.'s stress (abstract).
/// Inside the Chen stress matrix ([`chen_2006::VALIDITY`], 75 to 295 °C).
pub const INTERCONDUCTOR_TEMPERATURE: Parameter =
    Parameter::new(423.15, "K", Source::Citation(sqrt_e::CHEN2006), None);

/// Stress field `E_s` of the inter-conductor comparison, V/m: 5.0 MV/cm,
/// the 50 V over Chen's 0.1 µm spacing ([`chen_2006::SPACING`]): the "At
/// 5.0MV/cm" column of Table 2 (p. 50) and a stress of Table 1 (p. 47).
/// Inside the Table 1 range and at the top of the Lloyd Fig. 3 fit range.
pub const INTERCONDUCTOR_STRESS_FIELD: Parameter =
    Parameter::new(5.0e8, "V/m", Source::Citation(sqrt_e::CHEN2006), None);

/// Use field `E_u` of the inter-conductor comparison, V/m: 0.5 MV/cm,
/// approximately the lowest Impact Model marker in Lloyd et al. 2006,
/// Fig. 3 (p. 1645). Assumed as the use condition, as in the #374 preset: below
/// the source range of both low-k laws, so both ratios are extrapolations.
pub const INTERCONDUCTOR_USE_FIELD: Parameter = Parameter::assumed(5.0e7, "V/m");

/// `γ` of the impact-damage law of the inter-conductor comparison,
/// (m/V)^(1/2): the least-squares fit of Lloyd et al. 2006 Eq. (1) with
/// Eq. (2) to the Impact Model markers of their Fig. 3 (p. 1645), a
/// simulation in arbitrary time units. **Figure-fit illustration input**
/// with [`LLOYD_FIG3_A`]: the paper states no constants, and these are not
/// material data.
pub const LLOYD_FIG3_GAMMA: Parameter = Parameter::new(
    1.38646e-3,
    "(m/V)^(1/2)",
    Source::Citation(impact_damage::LLOYD2006),
    None,
);

/// `a` (the paper's `α`) of the same Fig. 3 curve, V/m. Figure-fit
/// illustration input, with [`LLOYD_FIG3_GAMMA`].
pub const LLOYD_FIG3_A: Parameter = Parameter::new(
    2.947e9,
    "V/m",
    Source::Citation(impact_damage::LLOYD2006),
    None,
);

/// The four laws of the inter-conductor comparison, in table order: the
/// two low-k laws, then the two comparators.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum InterconductorLaw {
    /// √E law on Chen's Fig. 3 fit (Chen et al. 2006, \[read\]).
    SqrtE,
    /// Impact-damage model on the Lloyd Fig. 3 fit (Lloyd et al. 2006,
    /// \[read\]).
    ImpactDamage,
    /// Thermochemical E model, slope-anchored comparator.
    ThermochemicalE,
    /// 1/E model, slope-anchored comparator.
    OneOverE,
}

impl InterconductorLaw {
    /// All four, in table order.
    pub const ALL: [Self; 4] = [
        Self::SqrtE,
        Self::ImpactDamage,
        Self::ThermochemicalE,
        Self::OneOverE,
    ];

    /// Short label used in the ordering line.
    #[must_use]
    pub const fn short(self) -> &'static str {
        match self {
            Self::SqrtE => "√E",
            Self::ImpactDamage => "ID",
            Self::ThermochemicalE => "E",
            Self::OneOverE => "1/E",
        }
    }

    /// Row label: the law and where its constants come from.
    #[must_use]
    pub const fn label(self) -> &'static str {
        match self {
            Self::SqrtE => "√E (Chen et al. 2006, Fig. 3 fit)",
            Self::ImpactDamage => "impact damage (Lloyd et al. 2006, Fig. 3 fit)",
            Self::ThermochemicalE => "E model (comparator)",
            Self::OneOverE => "1/E (comparator)",
        }
    }

    /// Whether the law, as built here, is checked against bounds from its
    /// paper. The √E law against Chen's measured stress matrix, the
    /// impact-damage law against the simulated fit range of Lloyd's Fig. 3.
    /// Neither comparator paper gives a range for a low-k dielectric: the
    /// E model's read range (9 to 11 MV/cm, SiO₂) is opt-in and the 1/E
    /// paper states none, so false for both.
    #[must_use]
    pub const fn bounds_applied(self) -> bool {
        matches!(self, Self::SqrtE | Self::ImpactDamage)
    }

    /// What the source range behind the law's bounds is: measured data, a
    /// simulation, or none applicable.
    #[must_use]
    pub const fn source_range(self) -> &'static str {
        match self {
            Self::SqrtE => "measured, Chen et al. 2006 Table 1 (stress matrix)",
            Self::ImpactDamage => "simulated, Lloyd et al. 2006 Fig. 3 (fit range)",
            Self::ThermochemicalE => {
                "none applicable for low-k (the read range, 9 to 11 MV/cm in SiO₂, is opt-in)"
            }
            Self::OneOverE => "none applicable (the paper gives no range)",
        }
    }
}

/// The drive at field magnitude `field`, V/m, and
/// [`INTERCONDUCTOR_TEMPERATURE`]: no voltage, no current density.
#[must_use]
pub fn interconductor_drive(field: f64) -> Drive {
    Drive::new(INTERCONDUCTOR_TEMPERATURE.value()).with_field(field)
}

/// The local logarithmic field slope of the √E law at `stress_field`, V/m:
/// `s = d ln λ / d ln E = g √E_s / (2 k T)` for the Schottky form (no field
/// prefactor), with `g` of Chen's Fig. 3 fit. It is the anchor of the
/// E-model and 1/E comparators ([`InterconductorLaws::new`]).
#[must_use]
pub fn interconductor_anchor_slope(stress_field: f64) -> f64 {
    chen_2006::g_fit().value() * stress_field.sqrt()
        / (2.0 * BOLTZMANN.value() * INTERCONDUCTOR_TEMPERATURE.value())
}

/// The anchored effective dipole moment `p_eff = s k T / E_s`, C m, of the
/// E-model comparator at `stress_field` (V/m), with `s` the
/// [`interconductor_anchor_slope`]. Equals `g / (2 √E_s)`.
#[must_use]
pub fn interconductor_p_eff(stress_field: f64) -> f64 {
    interconductor_anchor_slope(stress_field)
        * BOLTZMANN.value()
        * INTERCONDUCTOR_TEMPERATURE.value()
        / stress_field
}

/// The anchored 1/E constant `G = s E_s`, V/m, at `stress_field` (V/m),
/// with `s` the [`interconductor_anchor_slope`].
#[must_use]
pub fn interconductor_g(stress_field: f64) -> f64 {
    interconductor_anchor_slope(stress_field) * stress_field
}

/// The local slope `d ln λ / d ln E` of `law` at field magnitude `field`
/// (V/m), by a central difference over `E e^(±h)`, `h =` [`SLOPE_STEP`], on
/// [`GenerationRate::rate`] at [`interconductor_drive`].
#[must_use]
pub fn local_log_field_slope(law: &dyn GenerationRate, field: f64) -> f64 {
    let up = law
        .rate(&interconductor_drive(field * SLOPE_STEP.exp()))
        .ln();
    let down = law
        .rate(&interconductor_drive(field * (-SLOPE_STEP).exp()))
        .ln();
    (up - down) / (2.0 * SLOPE_STEP)
}

/// The four inter-conductor laws, anchored at one stress field.
#[derive(Debug, Clone, PartialEq)]
pub struct InterconductorLaws {
    stress_field: f64,
    sqrt_e: SqrtE,
    impact_damage: ImpactDamage,
    e_model: ThermochemicalE,
    one_over_e: OneOverE,
}

impl InterconductorLaws {
    /// The laws anchored at `stress_field` (V/m): `λ_ref = 1` 1/s at the
    /// stress field and [`INTERCONDUCTOR_TEMPERATURE`] for every law, so
    /// each rate at `E_s` is 1. The √E law on Chen's Fig. 3 fit with the
    /// Table 1 stress matrix as validity; impact damage on the Lloyd Fig. 3
    /// fit with that figure's fit range as validity; the E model with
    /// `p_eff = s k T / E_s` and 1/E with `G = s E_s`, `s` the √E law's
    /// slope at `E_s` ([`interconductor_anchor_slope`]), on the assumed
    /// [`DH0`] and [`LOCAL_FIELD_FACTOR`].
    ///
    /// # Panics
    ///
    /// If `stress_field` is not finite and positive.
    #[must_use]
    pub fn new(stress_field: f64) -> Self {
        assert!(
            stress_field.is_finite() && stress_field > 0.0,
            "stress field must be finite and positive"
        );
        let assumed = Parameter::assumed;
        let sqrt_e = SqrtE::new(
            assumed(1.0, "1/s"),
            assumed(stress_field, "V/m"),
            INTERCONDUCTOR_TEMPERATURE,
            chen_2006::EA0,
            chen_2006::g_fit(),
        )
        .expect("Chen's Fig. 3 constants are valid")
        .with_validity(chen_2006::VALIDITY);
        let impact_damage = ImpactDamage::new(
            assumed(1.0, "1/s"),
            assumed(stress_field, "V/m"),
            LLOYD_FIG3_GAMMA,
            LLOYD_FIG3_A,
        )
        .expect("Lloyd's Fig. 3 constants are valid")
        .with_validity(TDDB_FIELD_RANGE);
        let e_model = ThermochemicalE::new(
            assumed(1.0, "1/s"),
            assumed(stress_field, "V/m"),
            INTERCONDUCTOR_TEMPERATURE,
            DH0,
            assumed(
                interconductor_p_eff(stress_field) / LOCAL_FIELD_FACTOR.value(),
                "C m",
            ),
            LOCAL_FIELD_FACTOR,
        )
        .expect("anchored E-model parameters are valid");
        Self {
            stress_field,
            sqrt_e,
            impact_damage,
            e_model,
            one_over_e: OneOverE::new(1.0, stress_field, interconductor_g(stress_field)),
        }
    }

    /// The stress field the laws are anchored at, V/m.
    #[must_use]
    pub const fn stress_field(&self) -> f64 {
        self.stress_field
    }

    /// The √E law.
    #[must_use]
    pub const fn sqrt_e(&self) -> &SqrtE {
        &self.sqrt_e
    }

    /// The impact-damage law.
    #[must_use]
    pub const fn impact_damage(&self) -> &ImpactDamage {
        &self.impact_damage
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

    /// `law` as the trait object the integrator consumes.
    #[must_use]
    pub fn get(&self, law: InterconductorLaw) -> &dyn GenerationRate {
        match law {
            InterconductorLaw::SqrtE => &self.sqrt_e,
            InterconductorLaw::ImpactDamage => &self.impact_damage,
            InterconductorLaw::ThermochemicalE => &self.e_model,
            InterconductorLaw::OneOverE => &self.one_over_e,
        }
    }
}

/// One inter-conductor law at one (stress, use) field pair.
#[derive(Debug, Clone, PartialEq)]
pub struct InterconductorPoint {
    /// The law.
    pub law: InterconductorLaw,
    /// `t_use / t_stress = AF(stress → use) = λ(E_s) / λ(E_u)`.
    /// Use [`Self::decades`] when this ratio is outside the range of `f64`.
    pub ratio: f64,
    /// Entries of the stress drive outside the law's validity.
    pub out_at_stress: Vec<OutOfRange>,
    /// Entries of the use drive outside the law's validity.
    pub out_at_use: Vec<OutOfRange>,
    ln_ratio: f64,
}

impl InterconductorPoint {
    /// Base-10 log of the lifetime ratio, computed from the logarithmic
    /// rate law. It can be finite when [`Self::ratio`] overflows.
    #[must_use]
    pub fn decades(&self) -> f64 {
        self.ln_ratio / LN_10
    }

    /// True if either drive is outside the law's validity.
    #[must_use]
    pub fn is_flagged(&self) -> bool {
        !(self.out_at_stress.is_empty() && self.out_at_use.is_empty())
    }

    /// True if the use field is outside the measured or simulated source range.
    #[must_use]
    pub fn extrapolates(&self) -> bool {
        self.law.bounds_applied()
            && self
                .out_at_use
                .iter()
                .any(|o| o.quantity == Quantity::Field)
    }
}

/// The inter-conductor comparison of one (stress, use) field pair, with an
/// [`InterconductorPoint`] per law in [`InterconductorLaw::ALL`] order.
#[derive(Debug, Clone, PartialEq)]
pub struct InterconductorComparison {
    /// Stress field `E_s`, V/m.
    pub stress_field: f64,
    /// Use field `E_u`, V/m.
    pub use_field: f64,
    /// One point per law, in [`InterconductorLaw::ALL`] order.
    pub points: [InterconductorPoint; 4],
}

impl InterconductorComparison {
    /// The point of `law`.
    #[must_use]
    pub fn point(&self, law: InterconductorLaw) -> &InterconductorPoint {
        &self.points[InterconductorLaw::ALL
            .iter()
            .position(|&l| l == law)
            .expect("in ALL")]
    }

    /// The laws ordered by `t_use / t_stress`, shortest first, with ties
    /// joined by `=`, as [`Row::ordering`] does for the gate-oxide laws.
    /// Reports an indeterminate order if multiple log ratios overflow at a
    /// positive use field.
    #[must_use]
    pub fn ordering(&self) -> String {
        if self.use_field > 0.0
            && self
                .points
                .iter()
                .filter(|p| p.ln_ratio == f64::INFINITY)
                .count()
                > 1
        {
            return "indeterminate (multiple log ratios overflow)".to_owned();
        }
        // For a <= b, the relative difference 1 - a/b is within tolerance
        // when ln(b) - ln(a) <= -ln(1 - tolerance).
        let log_tie_tol = -(-TIE_REL_TOL).ln_1p();
        ordering(
            self.points.iter().map(|p| (p.ln_ratio, p.law.short())),
            |a, b| a == b || (a - b).abs() <= log_tie_tol,
        )
    }
}

fn interconductor_out_of_range(law: &dyn GenerationRate, field: f64) -> Vec<OutOfRange> {
    law.validity().check(&interconductor_drive(field))
}

/// The inter-conductor comparison of one (stress, use) field pair in V/m,
/// at [`INTERCONDUCTOR_TEMPERATURE`], with the laws anchored at
/// `stress_field`. Ratios through [`GenerationRate::rate`]; flags, not
/// clamps.
#[must_use]
pub fn compare_interconductor(stress_field: f64, use_field: f64) -> InterconductorComparison {
    let laws = InterconductorLaws::new(stress_field);
    let stress = interconductor_drive(stress_field);
    let usage = interconductor_drive(use_field);
    let temperature = INTERCONDUCTOR_TEMPERATURE.value();
    let points = InterconductorLaw::ALL.map(|law| {
        let rate = laws.get(law);
        rate.drive_kind()
            .check(&stress)
            .expect("the inter-conductor drive sets every entry");
        let ratio = rate.rate(&stress) / rate.rate(&usage);
        // The reference is the stress field, so ln(t_use / t_stress) = -ln AF.
        // Keep the rate evaluation's handling of negative and NaN fields.
        let ln_ratio = if use_field >= 0.0 {
            let field = use_field.abs(); // Treat signed zero as zero field.
            -match law {
                InterconductorLaw::SqrtE => laws.sqrt_e().ln_acceleration(field, temperature),
                InterconductorLaw::ImpactDamage => laws.impact_damage().ln_acceleration(field),
                InterconductorLaw::ThermochemicalE => {
                    laws.e_model().ln_acceleration(field, temperature)
                }
                InterconductorLaw::OneOverE => laws.one_over_e().ln_acceleration(field),
            }
        } else {
            ratio.ln()
        };
        InterconductorPoint {
            law,
            ratio,
            out_at_stress: interconductor_out_of_range(rate, stress_field),
            out_at_use: interconductor_out_of_range(rate, use_field),
            ln_ratio,
        }
    });
    InterconductorComparison {
        stress_field,
        use_field,
        points,
    }
}

/// The reported inter-conductor comparison: stress
/// [`INTERCONDUCTOR_STRESS_FIELD`], use [`INTERCONDUCTOR_USE_FIELD`].
/// Serial and a fixed function of the constants above.
#[must_use]
pub fn interconductor_comparison() -> InterconductorComparison {
    compare_interconductor(
        INTERCONDUCTOR_STRESS_FIELD.value(),
        INTERCONDUCTOR_USE_FIELD.value(),
    )
}

/// `v` in its shorter spelling: plain (`348.15`) or exponential (`2.25e8`).
fn number(v: f64) -> String {
    let plain = format!("{v}");
    let exponential = format!("{v:e}");
    if plain.len() <= exponential.len() {
        plain
    } else {
        exponential
    }
}

/// The limits of one quantity in a bounds cell, e.g.
/// `E 2.25e8 to 5.5e8 V/m` or `T unbounded`.
fn limits(name: &str, unit: &str, bounds: &Bounds) -> String {
    match (bounds.min, bounds.max) {
        (None, None) => format!("{name} unbounded"),
        (Some(lo), Some(hi)) => format!("{name} {} to {} {unit}", number(lo), number(hi)),
        (Some(f64::MIN_POSITIVE), None) => format!("{name} > 0 {unit} (positive normal values)"),
        (Some(lo), None) => format!("{name} {} {unit} and above", number(lo)),
        (None, Some(hi)) => format!("{name} {} {unit} and below", number(hi)),
    }
}

/// The source of the range and the field and temperature limits actually checked.
fn interconductor_bounds(law: InterconductorLaw, validity: &Validity) -> String {
    let kind = law.source_range();
    let domain = if law.bounds_applied() {
        ""
    } else {
        ". Model domain"
    };
    format!(
        "{kind}{domain}: {}, {}",
        limits("E", "V/m", &validity.field),
        limits("T", "K", &validity.temperature)
    )
}

/// The `Flags` cell of `point`: the out-of-range entries, with
/// `extrapolation` when the use field is outside the law's source range.
fn interconductor_flags(point: &InterconductorPoint) -> String {
    let mut parts = Vec::new();
    if !point.out_at_use.is_empty() {
        let mut use_flags = format!("use {}", flags(&point.out_at_use));
        if point.extrapolates() {
            use_flags.push_str(", extrapolation");
        }
        parts.push(use_flags);
    }
    if !point.out_at_stress.is_empty() {
        parts.push(format!("stress {}", flags(&point.out_at_stress)));
    }
    if parts.is_empty() {
        if point.law.bounds_applied() {
            "inside the source bounds".to_owned()
        } else {
            "inside the model domain".to_owned()
        }
    } else {
        let warning = format!("**OUT: {}**", parts.join("; "));
        if point.law.bounds_applied() {
            warning
        } else {
            format!("{warning} (model domain)")
        }
    }
}

/// The Markdown of the inter-conductor comparison: the condition and the
/// anchor of the comparators, then one row per law (`t_use / t_stress`, its
/// decades, the measured local slope at `E_s`, the source bounds and the
/// flags) and the ordering.
#[must_use]
pub fn render_interconductor_markdown(comparison: &InterconductorComparison) -> String {
    let e_s = comparison.stress_field;
    let e_u = comparison.use_field;
    let laws = InterconductorLaws::new(e_s);
    let slope = interconductor_anchor_slope(e_s);
    let mut s = String::new();
    s.push_str(
        "\nInter-conductor comparison (the dielectric between neighbouring conductors; \
         `t_use / t_stress` = `AF(stress -> use)`, ratios only, no absolute time). \
         **OUT** marks a point outside the law's `Validity`, at the use or the stress \
         drive, with the quantity (`E`, `T`); the value is still the computed one, and \
         `extrapolation` marks a use field outside the law's source field range. \
         Slopes are the central-difference `d ln λ / d ln E` of each law's `rate()` at \
         `E_s` (step `e^(±1e-4)`).\n\n",
    );
    let _ = write!(
        s,
        "Stress `E_s` = {e_s:.4e} V/m, use `E_u` = {e_u:.4e} V/m (`E_u / E_s` = {:.4}), \
         `T` = {} K. The E-model and 1/E comparators are anchored to the √E law's slope \
         at `E_s`, `d ln λ / d ln E` = {slope:.2} (`p_eff = s k T / E_s` = {:.4e} C m, \
         `G = s E_s` = {:.4e} V/m).\n\n",
        e_u / e_s,
        INTERCONDUCTOR_TEMPERATURE.value(),
        interconductor_p_eff(e_s),
        interconductor_g(e_s),
    );
    s.push_str("| Law | `t_use / t_stress` | decades | slope at `E_s` | Source bounds or model domain | Flags |\n");
    s.push_str("|---|---|---|---|---|---|\n");
    for point in &comparison.points {
        let rate = laws.get(point.law);
        let _ = writeln!(
            s,
            "| {} | {:.3e} | {:.2} | {:.2} | {} | {} |",
            point.law.label(),
            point.ratio,
            point.decades(),
            local_log_field_slope(rate, e_s),
            interconductor_bounds(point.law, &rate.validity()),
            interconductor_flags(point),
        );
    }
    let _ = writeln!(s, "\nShortest to longest: {}.", comparison.ordering());
    s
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

/// The Markdown the report embeds between its marker comments: the
/// gate-oxide tables of `rows` (the anchor table, per `V_s`: the derived
/// constants and each law's measured local slope; then the comparison
/// table: `t_use / t_stress` per law, flags, the 1/E-over-E spread and the
/// ordering), followed by the inter-conductor table
/// ([`render_interconductor_markdown`] of [`interconductor_comparison`]),
/// which does not depend on `rows`.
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
    s.push_str(&render_interconductor_markdown(&interconductor_comparison()));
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

    #[test]
    fn interconductor_anchor_is_the_sqrt_e_slope() {
        let e_s = INTERCONDUCTOR_STRESS_FIELD.value();
        // 0.26 eV/V^0.5 * sqrt(50 V) / (2 * 8.617333e-5 eV/K * 423.15 K).
        let slope = interconductor_anchor_slope(e_s);
        assert!((slope - 25.209).abs() < 1e-3, "{slope}");
        // p_eff = s k T / E_s = g / (2 sqrt(E_s)): half the field lowering at E_s.
        assert!(
            (interconductor_p_eff(e_s) - chen_2006::g_fit().value() / (2.0 * e_s.sqrt())).abs()
                < 1e-42
        );
        let laws = InterconductorLaws::new(e_s);
        for law in [
            InterconductorLaw::SqrtE,
            InterconductorLaw::ThermochemicalE,
            InterconductorLaw::OneOverE,
        ] {
            let measured = local_log_field_slope(laws.get(law), e_s);
            assert!((measured - slope).abs() < SLOPE_TOL, "{law:?}: {measured}");
        }
        // The assumed DH0 keeps the E model's own limit above the stress field.
        assert!(laws.e_model().model_validity().field.max.unwrap() > e_s);
    }
}
