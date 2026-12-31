//! The versioned TOML input of `frenkel-cli run` (schema version 1).
//!
//! Field meanings and units are frozen for `schema_version = 1`
//! (`docs/design/m6-cli.md`). Unknown keys are rejected, so a typo never
//! silently changes a run.

use std::collections::BTreeMap;
use std::fmt;

use frenkel::comparison::Law;
use serde::de::{self, MapAccess, Visitor};
use serde::Deserialize;

use crate::error::CliError;

mod capacitive;
mod growth;
mod network;
pub(crate) mod recovery;
mod validate;

pub use capacitive::{BarrierSection, CapacitiveSection, PulseSection, RechargeSection};
pub use growth::{GrowthChannel, GrowthConductor, GrowthSection};
pub use network::{
    CapacityInput, NetworkSection, ShuntInput, ShuntLaw, DEFAULT_N_LIMIT, MAX_N_LIMIT,
};
pub use recovery::RecoverySection;

pub(crate) use validate::parse_ion_flux;
use validate::{
    check_number, ion_flux_name, parse_gap_geometry, parse_geometry, parse_law, parse_mode,
    parse_table, quantile_capacity,
};

/// The schema versions this build reads.
pub const SUPPORTED_VERSIONS: [u32; 1] = [1];

/// A number as the user writes it: a bare value, or a table with an
/// uncertainty, `{ value = 1.0e-9, uncertainty = 1.0e-10 }`.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct Number {
    /// The value, in the field's SI unit.
    pub value: f64,
    /// The standard uncertainty, if given.
    pub uncertainty: Option<f64>,
}

impl<'de> Deserialize<'de> for Number {
    fn deserialize<D: de::Deserializer<'de>>(d: D) -> Result<Self, D::Error> {
        struct V;
        impl<'de> Visitor<'de> for V {
            type Value = Number;
            fn expecting(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
                f.write_str("a number or a table { value = ..., uncertainty = ... }")
            }
            fn visit_f64<E: de::Error>(self, v: f64) -> Result<Number, E> {
                Ok(Number {
                    value: v,
                    uncertainty: None,
                })
            }
            fn visit_i64<E: de::Error>(self, v: i64) -> Result<Number, E> {
                // Integers are accepted where a float is expected; values
                // beyond 2^53 are not a physical input.
                #[allow(clippy::cast_precision_loss)]
                self.visit_f64(v as f64)
            }
            fn visit_u64<E: de::Error>(self, v: u64) -> Result<Number, E> {
                #[allow(clippy::cast_precision_loss)]
                self.visit_f64(v as f64)
            }
            fn visit_map<A: MapAccess<'de>>(self, map: A) -> Result<Number, A::Error> {
                #[derive(Deserialize)]
                #[serde(deny_unknown_fields)]
                struct Table {
                    value: f64,
                    uncertainty: Option<f64>,
                }
                let t = Table::deserialize(de::value::MapAccessDeserializer::new(map))?;
                Ok(Number {
                    value: t.value,
                    uncertainty: t.uncertainty,
                })
            }
        }
        d.deserialize_any(V)
    }
}

/// Which cells touch (`frenkel::lattice::NeighbourRule`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum NeighbourRule {
    /// 6 neighbours.
    Face,
    /// 18 neighbours.
    FaceEdge,
    /// 26 neighbours.
    FaceEdgeCorner,
}

impl NeighbourRule {
    /// The library rule.
    #[must_use]
    pub const fn to_library(self) -> frenkel::lattice::NeighbourRule {
        match self {
            Self::Face => frenkel::lattice::NeighbourRule::Face,
            Self::FaceEdge => frenkel::lattice::NeighbourRule::FaceEdge,
            Self::FaceEdgeCorner => frenkel::lattice::NeighbourRule::FaceEdgeCorner,
        }
    }

    /// The name used in the input and the summary.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::Face => "face",
            Self::FaceEdge => "face_edge",
            Self::FaceEdgeCorner => "face_edge_corner",
        }
    }
}

/// `[lattice]`: the cell lattice (M1).
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct LatticeSection {
    /// Cell edge `a0` (m). Optional: the default is
    /// `frenkel::validation::SWEEP_A0`, which is `assumed`.
    pub a0: Option<Number>,
    /// Area `A` (m^2).
    pub area: Number,
    /// Oxide thickness `t_ox` (m).
    pub thickness: Number,
    /// Which cells touch. Default `face`.
    pub neighbour_rule: Option<NeighbourRule>,
}

/// `[percolation]`: the Monte Carlo run (M1).
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct PercolationSection {
    /// Random seed (a TOML integer, so at most `2^63 - 1`).
    pub seed: u64,
    /// Number of samples, at least one.
    pub samples: u64,
    /// Index of the first sample. Default 0.
    pub first_sample: Option<u32>,
}

/// The quantity a Weibull fit is of.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Deserialize)]
pub enum Quantity {
    /// Time to breakdown (s).
    #[serde(rename = "t_BD")]
    TBd,
    /// Charge to breakdown (C/m^2).
    #[serde(rename = "Q_BD")]
    QBd,
    /// Critical defect density (m^-3).
    #[serde(rename = "N_BD")]
    NBd,
}

impl Quantity {
    /// The column name.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::TBd => "t_BD",
            Self::QBd => "Q_BD",
            Self::NBd => "N_BD",
        }
    }

    /// The SI unit.
    #[must_use]
    pub const fn unit(self) -> &'static str {
        match self {
            Self::TBd => "s",
            Self::QBd => "C/m^2",
            Self::NBd => "m^-3",
        }
    }
}

/// `[weibull]`: a maximum-likelihood Weibull fit (M1).
///
/// With `samples` the fit is of the user's data; without it, of the `N_BD`
/// of `[percolation]`.
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct WeibullSection {
    /// Observed values, in the unit of `quantity`.
    pub samples: Option<Vec<f64>>,
    /// `true` for a sample stopped before breakdown. Default: none censored.
    pub censored: Option<Vec<bool>>,
    /// What `samples` are. Default `t_BD`.
    pub quantity: Option<Quantity>,
}

/// `[mixture]` (M11, #882): a two-mode censored Weibull mixture fit,
/// `frenkel::stats::mixture::fit_bimodal`.
///
/// With `samples` the fit is of the user's data; without it, of the `t_BD`
/// and `censored` columns of `[integrator]`.
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct MixtureSection {
    /// Observed values, in the unit of `quantity`.
    pub samples: Option<Vec<f64>>,
    /// `true` for a sample stopped before breakdown. Default: none censored.
    pub censored: Option<Vec<bool>>,
    /// What `samples` are. Default `t_BD`, the only value without `samples`.
    pub quantity: Option<Quantity>,
    /// `[mixture.area_scaling]`, optional.
    pub area_scaling: Option<MixtureScalingSection>,
}

/// `[mixture.area_scaling]`: per-mode area scaling,
/// `frenkel::stats::mixture::scale_modes_to_area`. Exactly one of
/// `area_ratio` and the pair `source_area`, `target_area`. No area is
/// defaulted from `[lattice]`.
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct MixtureScalingSection {
    /// `A2/A1`: target area over the area of the fitted samples.
    pub area_ratio: Option<f64>,
    /// Area `A1` of the fitted samples (m^2).
    pub source_area: Option<f64>,
    /// Area `A2` to scale to (m^2).
    pub target_area: Option<f64>,
    /// Values (in the unit of `quantity`) at which to report the failure
    /// fraction at `A2`.
    pub values: Option<Vec<f64>>,
    /// Failure fractions in `(0, 1)` at which to report the value at `A2`.
    pub quantiles: Option<Vec<f64>>,
}

impl MixtureScalingSection {
    /// The ratio `A2/A1`, once [`Input::parse`] has validated the section.
    ///
    /// # Panics
    ///
    /// If called on a section that did not pass validation.
    #[must_use]
    pub fn ratio(&self) -> f64 {
        self.area_ratio.unwrap_or_else(|| {
            let given = "validated by Input::parse";
            self.target_area.expect(given) / self.source_area.expect(given)
        })
    }
}

/// `[model_selection]` (M11 clause (b), #899). Row i of the three arrays is
/// one observation.
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ModelSelectionSection {
    /// Failure or censoring times in one common unit.
    pub times: Vec<f64>,
    /// True for a right-censored observation.
    pub censored: Vec<bool>,
    /// Stress voltage of each observation (V).
    pub voltage: Vec<f64>,
    /// Rate laws to compare, by name; all four of [`Law::ALL`] when absent.
    pub laws: Option<Vec<String>>,
}

impl ModelSelectionSection {
    /// The requested laws, in the order given.
    ///
    /// # Errors
    ///
    /// [`CliError::Invalid`] for an empty list or an unknown or repeated name.
    pub(crate) fn selected_laws(&self) -> Result<Vec<Law>, CliError> {
        let Some(names) = &self.laws else {
            return Ok(Law::ALL.to_vec());
        };
        if names.is_empty() {
            return Err(CliError::Invalid(
                "model_selection.laws must not be empty (omit it to compare all four)".into(),
            ));
        }
        let mut laws = Vec::with_capacity(names.len());
        for (i, name) in names.iter().enumerate() {
            let Some(law) = Law::ALL
                .into_iter()
                .find(|&l| comparison_law_name(l) == name)
            else {
                return Err(CliError::Invalid(format!(
                    "model_selection.laws[{i}]: unknown law `{name}`; expected one of {}",
                    Law::ALL.map(comparison_law_name).join(", ")
                )));
            };
            if laws.contains(&law) {
                return Err(CliError::Invalid(format!(
                    "model_selection.laws[{i}]: `{name}` is given more than once"
                )));
            }
            laws.push(law);
        }
        Ok(laws)
    }
}

/// The input and report name of a law of `frenkel::comparison`.
pub(crate) fn comparison_law_name(law: Law) -> &'static str {
    match law {
        Law::ThermochemicalE => LawName::ThermochemicalE,
        Law::OneOverE => LawName::OneOverE,
        Law::PowerLaw => LawName::PowerLaw,
        Law::HydrogenRelease => LawName::HydrogenRelease,
    }
    .name()
}

/// `[projection]` (M11). Row i of the three arrays is one observation.
/// The use condition is exactly one of `use_voltage` and `levels`.
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ProjectionSection {
    /// Failure or censoring times in one common unit.
    pub times: Vec<f64>,
    /// True for a right-censored observation.
    pub censored: Vec<bool>,
    /// Stress voltage of each observation (V).
    pub voltage: Vec<f64>,
    /// Constant voltage at which to project life (V).
    pub use_voltage: Option<f64>,
    /// Levels of a periodic use profile.
    pub levels: Option<Vec<ProfileLevel>>,
    /// Profile period, in the unit of `times`; only with `levels`.
    pub period: Option<f64>,
    /// Use area divided by test area.
    pub area_ratio: f64,
    /// Caller-supplied ratio of Weibull scales at use and stress temperatures.
    pub temperature_factor: f64,
    /// Cumulative failure fraction at the use area.
    pub target_fraction: f64,
    /// Life required for the maximum voltage, in the unit of `times`.
    /// Required with `use_voltage`; unused with `levels`.
    pub target_life: Option<f64>,
    /// `[projection.uncertainty]`: declared uncertainty of
    /// `temperature_factor` and `target_fraction`.
    pub uncertainty: Option<ProjectionUncertaintySection>,
}

/// `[projection.uncertainty]` (#871): declared uncertainty of the two inputs
/// the fit interval holds exact, propagated by
/// `frenkel::stats::projection_uncertainty`. At least one key.
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ProjectionUncertaintySection {
    /// Uncertainty of `projection.temperature_factor`.
    pub temperature_factor: Option<ValueUncertainty>,
    /// Uncertainty of `projection.target_fraction`.
    pub target_fraction: Option<ValueUncertainty>,
}

/// One entry of `projection.levels`, as `frenkel::stats::projection_profile::Level`.
#[derive(Debug, Clone, Copy, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ProfileLevel {
    /// Voltage (V); zero is an off state.
    pub voltage: f64,
    /// Fraction of the period spent at `voltage`.
    pub fraction: f64,
}

/// The route of `[low_tail]`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Deserialize)]
pub enum LowTailMethod {
    /// Weibull fit of the user's `t_BD` samples, extrapolated (#352).
    #[serde(rename = "weibull-analytic")]
    WeibullAnalytic,
    /// Multilevel splitting on the percolation lattice (#353).
    #[serde(rename = "multilevel-splitting")]
    MultilevelSplitting,
}

/// `[low_tail]`: failure probability of a small device. With the default
/// `method = "weibull-analytic"`, at a stated time and area from the
/// `[weibull]` fit of the user's `t_BD` samples (M1, M11). With
/// `method = "multilevel-splitting"`, the probability of breakdown within `k`
/// defects on the `[lattice]`, by `frenkel::percolation::splitting`.
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct LowTailSection {
    /// Route. Default `weibull-analytic`.
    pub method: Option<LowTailMethod>,
    /// Time `t > 0` (s) at which the probability is wanted
    /// (`weibull-analytic`: required).
    pub time: Option<f64>,
    /// `A2/A1`: the device area over the area of the fitted samples.
    /// Default 1.
    pub area_ratio: Option<f64>,
    /// Oxide thickness (m); only selects the regime warnings.
    pub thickness: Option<f64>,
    /// Number of layers of the stack; only selects the regime warnings.
    pub layers: Option<u32>,
    /// `multilevel-splitting`: random seed (a TOML integer, so at most
    /// `2^63 - 1`). Required there.
    pub seed: Option<u64>,
    /// `multilevel-splitting`: `k`, the event is breakdown within the first
    /// `k` defects. Required there.
    pub defects: Option<u32>,
    /// `multilevel-splitting`: independent replicates, at least 2. Default 40.
    pub roots: Option<u32>,
    /// `multilevel-splitting`: trajectories per level per replicate.
    /// Default 1000.
    pub particles: Option<u32>,
    /// `multilevel-splitting`: extent thresholds of the intermediate levels,
    /// strictly increasing in `2 .. nz`. Default: every extent `2 .. nz`.
    pub levels: Option<Vec<u32>>,
}

impl LowTailSection {
    /// The route, defaulted.
    #[must_use]
    pub fn method(&self) -> LowTailMethod {
        self.method.unwrap_or(LowTailMethod::WeibullAnalytic)
    }
}

/// One sourced alternative value of a [`ValueUncertainty`].
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct AlternativeEntry {
    /// The value, in the unit of the input.
    pub value: Option<f64>,
    /// Citation key of where the value comes from (`CONTRIBUTING.md`,
    /// "Data"). Required and not empty.
    pub source: Option<String>,
}

/// An input's uncertainty, stated as an absolute 1-sigma (in the unit of the
/// value) and/or sourced alternatives: `[uncertainty.extension-slope]` (the
/// Weibull slope used to extend the fit to the target area and time) and the
/// tables of `[projection.uncertainty]`.
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ValueUncertainty {
    /// Absolute standard uncertainty, `>= 0`; `0` declares the input exact.
    pub sigma: Option<f64>,
    /// Alternative sourced values; at least one when the key is present.
    pub alternatives: Option<Vec<AlternativeEntry>>,
}

/// `[uncertainty.area-ratio]` and `[uncertainty.time]`: a relative 1-sigma
/// (a fraction of the stated value).
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct RelativeUncertainty {
    /// Relative standard uncertainty, `>= 0`; `0` declares the input exact.
    pub relative_sigma: Option<f64>,
}

/// `[uncertainty]` (#406): declared uncertainty of the inputs of
/// `[low_tail]` (`weibull-analytic`), propagated by
/// `frenkel::stats::low_tail_uncertainty`. Additive under
/// `schema_version = 1`. Every input not declared is reported as
/// assumed-without-uncertainty. The inputs are taken as independent.
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct UncertaintySection {
    /// Anchor quantile in `(0, 1)` of the extension. Default 0.1.
    pub anchor_quantile: Option<f64>,
    /// The extension slope (absolute sigma, or alternatives).
    #[serde(rename = "extension-slope")]
    pub extension_slope: Option<ValueUncertainty>,
    /// The area ratio (relative sigma).
    #[serde(rename = "area-ratio")]
    pub area_ratio: Option<RelativeUncertainty>,
    /// The time (relative sigma).
    pub time: Option<RelativeUncertainty>,
}

/// `[rating]` (M2/M11, #877): the voltage rating of the four anchored laws,
/// `frenkel::rating::rate`, at the anchored oxide thickness and temperature
/// (`frenkel::comparison::OXIDE_THICKNESS` and `TEMPERATURE`), which are not
/// inputs.
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct RatingSection {
    /// Weibull slope `beta`, the same for reference and target.
    pub beta: f64,
    /// Area of the rated parts (m^2).
    pub area: f64,
    /// Allowed failure fraction at the end of the budget, in (0, 1).
    pub fraction: f64,
    /// `[rating.reference]`: the anchor.
    pub reference: RatingReference,
    /// The stress budget as a bias shape, in the entry form of
    /// `stress.segments` with a finite `duration` everywhere and no
    /// `temperature`.
    pub segments: Vec<SegmentInput>,
    /// `[rating.uncertainty]`, optional.
    pub uncertainty: Option<RatingUncertaintySection>,
}

/// `[rating.reference]`: a constant `voltage` held for `time` on `area`
/// fails a fraction `fraction`.
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct RatingReference {
    /// Constant bias (V).
    pub voltage: f64,
    /// Duration (s).
    pub time: f64,
    /// Area (m^2).
    pub area: f64,
    /// Fraction failed, in (0, 1).
    pub fraction: f64,
    /// Where the point comes from. Absent: reported as `assumed`.
    pub source: Option<String>,
}

/// `[rating.uncertainty]`: declared uncertainty of the reference fraction
/// and of the power-law exponent (`frenkel::rating_uncertainty`). `sigma` is
/// absolute.
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct RatingUncertaintySection {
    /// Uncertainty of `rating.reference.fraction`.
    pub reference_fraction: Option<ValueUncertainty>,
    /// Uncertainty of the power-law exponent `n`; needs a budget of one held
    /// segment.
    pub exponent: Option<ValueUncertainty>,
}

/// A rate law of `frenkel::kinetics` (M2), as named by `rate_law.law`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum LawName {
    /// `frenkel::kinetics::power_law::PowerLaw` (Wu et al. 2002).
    PowerLaw,
    /// `frenkel::kinetics::thermochemical_e::ThermochemicalE` (McPherson
    /// and Mogul 1998).
    ThermochemicalE,
    /// `frenkel::kinetics::one_over_e::OneOverE` (Chen, Holland and Hu
    /// 1985).
    OneOverE,
    /// `frenkel::kinetics::hydrogen_release::HydrogenRelease` (Suñé and Wu
    /// 2004).
    HydrogenRelease,
    /// `frenkel::kinetics::injection_energy::InjectionEnergy` (Suñé and Wu
    /// 2004): the polarity-dependent law, fed by the conduction solve of
    /// `[stack_mc.conduction]`.
    InjectionEnergy,
    /// `frenkel::kinetics::sqrt_e::SqrtE` (Chen et al. 2006; Suzumura et
    /// al. 2006).
    SqrtE,
    /// `frenkel::kinetics::impact_damage::ImpactDamage` (Lloyd et al. 2006).
    ImpactDamage,
}

impl LawName {
    /// Every law, in the order the error message lists them.
    pub const ALL: [Self; 7] = [
        Self::PowerLaw,
        Self::ThermochemicalE,
        Self::OneOverE,
        Self::HydrogenRelease,
        Self::InjectionEnergy,
        Self::SqrtE,
        Self::ImpactDamage,
    ];

    /// The name used in the input.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::PowerLaw => "power_law",
            Self::ThermochemicalE => "thermochemical_e",
            Self::OneOverE => "one_over_e",
            Self::HydrogenRelease => "hydrogen_release",
            Self::InjectionEnergy => "injection_energy",
            Self::SqrtE => "sqrt_e",
            Self::ImpactDamage => "impact_damage",
        }
    }

    /// The numeric `[rate_law]` keys this law takes, with `true` for a required one.
    /// Every key is the parameter's name in the library law
    /// (`GenerationRate::parameters`), so the input and the report agree.
    /// The keys are in the order of the library constructor's arguments.
    /// `ion_flux` of `sqrt_e` is a name, not a number, and is not listed.
    #[must_use]
    pub const fn keys(self) -> &'static [(&'static str, bool)] {
        match self {
            Self::PowerLaw => &[("E_a_ref", false)],
            Self::ThermochemicalE => &[
                ("lambda_ref", true),
                ("E_ref", true),
                ("T_ref", true),
                ("dH0", true),
                ("p0", true),
                ("L", true),
            ],
            Self::OneOverE => &[("lambda_ref", true), ("E_ref", true), ("G", true)],
            Self::HydrogenRelease | Self::InjectionEnergy => &[],
            Self::SqrtE => &[
                ("lambda_ref", true),
                ("E_ref", true),
                ("T_ref", true),
                ("Ea0", true),
                ("g", true),
            ],
            Self::ImpactDamage => &[
                ("lambda_ref", true),
                ("E_ref", true),
                ("gamma", true),
                ("a", true),
            ],
        }
    }
}

/// `[rate_law]`: the defect-generation law (M2). Which keys apply depends
/// on `law` ([`LawName::keys`]); a key that does not apply is refused.
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct RateLawSection {
    /// `power_law`, `thermochemical_e`, `one_over_e`, `hydrogen_release`,
    /// `injection_energy`, `sqrt_e` or `impact_damage`.
    pub law: Option<String>,
    /// Rate per vacant cell at the reference condition (1/s).
    pub lambda_ref: Option<Number>,
    /// Reference oxide field (V/m).
    #[serde(rename = "E_ref")]
    pub e_ref: Option<Number>,
    /// Reference temperature (K).
    #[serde(rename = "T_ref")]
    pub t_ref: Option<Number>,
    /// Zero-field activation enthalpy (J).
    #[serde(rename = "dH0")]
    pub dh0: Option<Number>,
    /// Bond dipole moment (C m).
    pub p0: Option<Number>,
    /// Local-field factor (dimensionless).
    #[serde(rename = "L")]
    pub l: Option<Number>,
    /// Field constant of the 1/E law (V/m).
    #[serde(rename = "G")]
    pub g: Option<Number>,
    /// Activation energy of the power law at `t_ox,ref` (J).
    #[serde(rename = "E_a_ref")]
    pub e_a_ref: Option<Number>,
    /// Zero-field activation energy of the square-root-E law (J).
    #[serde(rename = "Ea0")]
    pub ea0: Option<Number>,
    /// Coefficient of `sqrt(E)` in the activation energy of the
    /// square-root-E law (J (m/V)^(1/2)). Not the `G` of the 1/E law.
    #[serde(rename = "g")]
    pub g_sqrt: Option<Number>,
    /// Coefficient of `sqrt(E)` of the impact-damage law ((m/V)^(1/2)).
    pub gamma: Option<Number>,
    /// Coefficient of `1/E` of the impact-damage law (V/m).
    pub a: Option<Number>,
    /// Ion-flux form of the square-root-E law: `schottky` (default) or
    /// `poole_frenkel`. Refused with any other law.
    pub ion_flux: Option<String>,
}

impl RateLawSection {
    /// Every numeric key with its unit and value, in a fixed order.
    #[must_use]
    pub const fn entries(&self) -> [(&'static str, &'static str, Option<Number>); 12] {
        [
            ("lambda_ref", "1/s", self.lambda_ref),
            ("E_ref", "V/m", self.e_ref),
            ("T_ref", "K", self.t_ref),
            ("dH0", "J", self.dh0),
            ("p0", "C m", self.p0),
            ("L", "1", self.l),
            ("G", "V/m", self.g),
            ("E_a_ref", "J", self.e_a_ref),
            ("Ea0", "J", self.ea0),
            ("g", "J (m/V)^(1/2)", self.g_sqrt),
            ("gamma", "(m/V)^(1/2)", self.gamma),
            ("a", "V/m", self.a),
        ]
    }

    /// The value of `key`, if given.
    #[must_use]
    pub fn get(&self, key: &str) -> Option<(&'static str, Number)> {
        self.entries()
            .into_iter()
            .find(|(k, _, _)| *k == key)
            .and_then(|(_, unit, n)| n.map(|n| (unit, n)))
    }

    /// The ion-flux form of the square-root-E law, `schottky` when the key
    /// is absent.
    ///
    /// # Panics
    ///
    /// If called on a section that did not pass validation.
    #[must_use]
    pub fn ion_flux_name(&self) -> &'static str {
        ion_flux_name(parse_ion_flux("rate_law", self.ion_flux.as_deref()).expect("validated"))
    }

    /// The law, once [`Input::parse`] has validated the section.
    ///
    /// # Panics
    ///
    /// If called on a section that did not pass validation.
    #[must_use]
    pub fn law_name(&self) -> LawName {
        parse_law(self.law.as_deref()).expect("validated by Input::parse")
    }
}

/// A stress mode of `frenkel::stress` (M2), as named by `stress.mode`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum StressMode {
    /// `frenkel::stress::ConstantVoltage`.
    ConstantVoltage,
    /// `frenkel::stress::VoltageRamp`.
    VoltageRamp,
    /// `frenkel::stress::schedule::ScheduledStress`.
    Schedule,
    /// `frenkel::stress::PulsedStress`.
    Pulsed,
    /// `frenkel::stress::closed_loop`: pulse, read the low-bias current,
    /// then stop, repeat or step the voltage (#414).
    ClosedLoop,
    /// `frenkel::stress::ConstantCurrent`: the current held fixed and the
    /// stack voltage solved for (#921).
    ConstantCurrent,
}

impl StressMode {
    /// Every mode, in the order the error message lists them.
    pub const ALL: [Self; 6] = [
        Self::ConstantVoltage,
        Self::VoltageRamp,
        Self::Schedule,
        Self::Pulsed,
        Self::ClosedLoop,
        Self::ConstantCurrent,
    ];

    /// The name used in the input and the summary.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::ConstantVoltage => "constant_voltage",
            Self::VoltageRamp => "voltage_ramp",
            Self::Schedule => "schedule",
            Self::Pulsed => "pulsed",
            Self::ClosedLoop => "closed_loop",
            Self::ConstantCurrent => "constant_current",
        }
    }

    /// The `[stress]` keys this mode takes besides `temperature` and
    /// `current_density`, with `true` for a required one.
    #[must_use]
    pub const fn keys(self) -> &'static [(&'static str, bool)] {
        match self {
            Self::ConstantVoltage => &[("voltage", true)],
            Self::VoltageRamp => &[("v0", true), ("ramp_rate", true)],
            Self::Schedule => &[("segments", true)],
            Self::Pulsed => &[
                ("period", true),
                ("duty", true),
                ("v_on", true),
                ("v_off", true),
                ("horizon", true),
                ("frequency_term", false),
            ],
            Self::ClosedLoop => &[
                ("on", true),
                ("off", true),
                ("v_first", true),
                ("v_step", false),
                ("v_max", true),
                ("v_read", true),
                ("threshold", true),
                ("cap", true),
                ("termination", false),
                ("delay", false),
            ],
            Self::ConstantCurrent => &[("current", true), ("v_max", true), ("conduction", true)],
        }
    }
}

/// One entry of a `schedule` stress: either a segment (conductor 0 against
/// conductor 1 held at 0 V, the two-conductor stack M2 runs) or a group of
/// entries (`segments`) that is written `repeat` times. `repeat` also
/// applies to a single segment. The keys `temperature`, `repeat` and
/// `segments` were added to `schema_version = 1` as optional keys (#341): an
/// input without them reads as before.
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SegmentInput {
    /// Duration (s). Required except on the last segment, which without it
    /// runs until breakdown.
    pub duration: Option<Number>,
    /// Bias at the start of the segment (V). Required for a segment, not
    /// allowed on a group.
    pub start: Option<Number>,
    /// Bias at the end of the segment (V): linear across the segment.
    pub end: Option<Number>,
    /// Rate of change of the bias (V/s), in place of `end`.
    pub rate: Option<Number>,
    /// Temperature of the segment (K), in place of `stress.temperature`.
    pub temperature: Option<Number>,
    /// How many times the segment, or the group, is written in a row: a
    /// positive integer, default 1.
    pub repeat: Option<Number>,
    /// A group: the entries that `repeat` writes, in order. Nests.
    pub segments: Option<Vec<SegmentInput>>,
}

/// `[stress.frequency_term]`: the frequency term of pulsed stress,
/// `frenkel::stress::FrequencyTerm` (McPherson 2023). Its presence turns the
/// term on; each key defaults to the published value
/// (`FrequencyTerm::mcpherson_2023`).
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct FrequencyTermSection {
    /// `ε_r(f0)` (dimensionless, > 0).
    pub eps_r: Option<Number>,
    /// Reference frequency `f0` (Hz, 0 < `f0` ≤ 1e9).
    pub f0: Option<Number>,
    /// Exponent `n` of the permittivity power law (dimensionless, >= 0).
    pub n: Option<Number>,
}

impl FrequencyTermSection {
    /// A derived struct also accepts positional sequences. Only named TOML
    /// table entries can override the published parameters.
    fn from_table<'de, D: de::Deserializer<'de>>(d: D) -> Result<Option<Self>, D::Error> {
        struct TermTable;
        impl<'de> Visitor<'de> for TermTable {
            type Value = FrequencyTermSection;

            fn expecting(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
                f.write_str("a table for stress.frequency_term")
            }

            fn visit_map<A: MapAccess<'de>>(self, map: A) -> Result<Self::Value, A::Error> {
                FrequencyTermSection::deserialize(de::value::MapAccessDeserializer::new(map))
            }
        }
        d.deserialize_map(TermTable).map(Some)
    }

    /// The keys with their units and values, in the order of
    /// `FrequencyTerm::parameters`.
    #[must_use]
    pub const fn entries(&self) -> [(&'static str, &'static str, Option<Number>); 3] {
        [
            ("eps_r", "1", self.eps_r),
            ("f0", "Hz", self.f0),
            ("n", "1", self.n),
        ]
    }

    /// The library term.
    ///
    /// # Errors
    ///
    /// [`CliError::Invalid`] naming `stress.frequency_term.<key>` for a value
    /// or uncertainty that is not finite or is out of range.
    pub fn to_library(&self) -> Result<frenkel::stress::FrequencyTerm, CliError> {
        use frenkel::parameter::{Parameter, Source};
        let mut p = frenkel::stress::FrequencyTerm::mcpherson_2023()
            .parameters()
            .map(|(_, p)| p);
        for (slot, (key, unit, n)) in p.iter_mut().zip(self.entries()) {
            if let Some(n) = n {
                let path = format!("stress.frequency_term.{key}");
                check_number(&path, n)?;
                *slot = Parameter::try_new(n.value, unit, Source::Assumed, n.uncertainty)
                    .map_err(|e| CliError::Invalid(format!("{path}: {e}")))?;
            }
        }
        frenkel::stress::FrequencyTerm::new(p[0], p[1], p[2]).map_err(|e| {
            CliError::Invalid(format!("stress.frequency_term.{}: {}", e.name, e.reason))
        })
    }
}

/// `[stress.conduction]`: the single uniform film that carries the current of
/// a `constant_current` stress. Its thickness, `a0` and area are those of
/// `[lattice]`.
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct FilmConductionInput {
    /// Relative permittivity (dimensionless).
    pub eps_r: Number,
    /// Barrier offset (eV).
    pub barrier_offset: Number,
    /// Tunnelling mass (ratio to the free-electron mass).
    pub mass_ratio: Number,
    /// Conduction mechanisms, at least one, with the keys of
    /// `[stack_mc.conduction].mechanisms`.
    pub mechanisms: Vec<MechanismInput>,
}

/// `[stress]`: the stress profile (M2). Which keys apply depends on `mode`
/// ([`StressMode::keys`]); a key that does not apply is refused.
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct StressSection {
    /// One of the names of [`StressMode::ALL`].
    pub mode: Option<String>,
    /// Temperature (K), every mode.
    pub temperature: Option<Number>,
    /// Static current density (A/m^2), every mode, optional.
    pub current_density: Option<Number>,
    /// Voltage (V), `constant_voltage`.
    pub voltage: Option<Number>,
    /// Start voltage (V), `voltage_ramp`.
    pub v0: Option<Number>,
    /// Ramp rate (V/s), `voltage_ramp`.
    pub ramp_rate: Option<Number>,
    /// Segments, `schedule`.
    pub segments: Option<Vec<SegmentInput>>,
    /// Pulse period (s), `pulsed`.
    pub period: Option<Number>,
    /// Fraction of the period spent on, in (0, 1], `pulsed`.
    pub duty: Option<Number>,
    /// Voltage while on (V), `pulsed`.
    pub v_on: Option<Number>,
    /// Voltage while off (V), `pulsed`.
    pub v_off: Option<Number>,
    /// End of the stress (s), `pulsed`: samples without breakdown by then
    /// are censored at it.
    pub horizon: Option<Number>,
    /// `[stress.frequency_term]`, `pulsed`, optional: turns on the frequency
    /// term of the on-state field.
    #[serde(default, deserialize_with = "FrequencyTermSection::from_table")]
    pub frequency_term: Option<FrequencyTermSection>,
    /// On-time of a pulse (s, > 0), `closed_loop`.
    pub on: Option<Number>,
    /// Rest at 0 V after each pulse (s, >= 0), `closed_loop`.
    pub off: Option<Number>,
    /// Voltage of the first pulse (V, > 0), `closed_loop`.
    pub v_first: Option<Number>,
    /// Additive step of the pulse voltage after a pulse that did not detect
    /// (V), `closed_loop`. Default 0: constant pulses.
    pub v_step: Option<Number>,
    /// Ceiling on a pulse voltage (V, > 0), `closed_loop`. A step past it is
    /// an error, not a clamp. With `constant_current`, the bound on the stack
    /// voltage searched for.
    pub v_max: Option<Number>,
    /// Terminal current held fixed (A, >= 0), `constant_current`.
    pub current: Option<Number>,
    /// `[stress.conduction]`: the film and its conduction mechanisms,
    /// `constant_current`.
    pub conduction: Option<FilmConductionInput>,
    /// Read bias across the stack (V, > 0), `closed_loop`.
    pub v_read: Option<Number>,
    /// Detection threshold on the read current (A, > 0), `closed_loop`.
    pub threshold: Option<Number>,
    /// Cap on the number of pulses (a positive integer), `closed_loop`.
    pub cap: Option<u64>,
    /// In-pulse termination, `closed_loop`: `end_of_pulse` (default; the
    /// read after the pulse detects the crossing) or `after_crossing` (the
    /// pulse is cut `delay` after the current crosses the threshold).
    pub termination: Option<String>,
    /// Delay after the crossing (s, >= 0), `closed_loop` with
    /// `termination = "after_crossing"`.
    pub delay: Option<Number>,
}

impl StressSection {
    /// The mode, once [`Input::parse`] has validated the section.
    ///
    /// # Panics
    ///
    /// If called on a section that did not pass validation.
    #[must_use]
    pub fn mode_name(&self) -> StressMode {
        parse_mode(self.mode.as_deref()).expect("validated by Input::parse")
    }
}

/// The per-sample table an `[integrator]` run keeps (`integrator.table`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum IntegratorTable {
    /// `samples`: one row per sample in `samples.csv`.
    Samples,
    /// `quantiles` (#697): no per-sample table; `t_bd_quantiles` in the
    /// `integrator` block of `summary.json` instead.
    Quantiles,
}

impl IntegratorTable {
    /// Every table, in the order the error message lists them.
    pub const ALL: [Self; 2] = [Self::Samples, Self::Quantiles];

    /// The name used in the input.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::Samples => "samples",
            Self::Quantiles => "quantiles",
        }
    }
}

/// The compactor capacity of the quantile sketch when
/// `integrator.quantile_capacity` is absent (#697). Numerical parameter,
/// `assumed` (`docs/data-provenance.md`): the round capacity at or above
/// the smallest one whose stated rank error is 1 % of `n` at `n` = 1e6.
const DEFAULT_QUANTILE_CAPACITY: usize = 1024;

/// `[integrator]`: the time-integrated Monte Carlo run (M2).
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct IntegratorSection {
    /// Random seed (a TOML integer, so at most `2^63 - 1`).
    pub seed: u64,
    /// Number of samples, at least one.
    pub samples: u64,
    /// Index of the first sample. Default 0.
    pub first_sample: Option<u32>,
    /// `samples` (default) or `quantiles` (#697): what the run keeps per
    /// sample. A quantile run holds no per-sample table, so its memory does
    /// not grow with `samples`; it reports `t_bd_quantiles` instead.
    pub table: Option<String>,
    /// Compactor capacity of the quantile sketch, an even integer of at
    /// least 2: its accuracy setting. Default 1024; with
    /// `table = "quantiles"` only (#697).
    pub quantile_capacity: Option<Number>,
}

impl IntegratorSection {
    /// The table, once [`Input::parse`] has validated the section.
    ///
    /// # Panics
    ///
    /// If called on a section that did not pass validation.
    #[must_use]
    pub fn table_name(&self) -> IntegratorTable {
        parse_table(self.table.as_deref()).expect("validated by Input::parse")
    }

    /// The compactor capacity of the quantile sketch: `quantile_capacity`,
    /// or its default.
    ///
    /// # Panics
    ///
    /// If called on a section that did not pass validation.
    #[must_use]
    pub fn capacity(&self) -> usize {
        self.quantile_capacity
            .map_or(DEFAULT_QUANTILE_CAPACITY, |n| {
                quantile_capacity(n).expect("validated by Input::parse")
            })
    }
}

/// `[population]`: dimensionless variation about the nominal film or stack.
/// Omitted values give the uniform population, with no report times.
#[derive(Debug, Clone, Default, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct PopulationSection {
    /// Relative standard deviation of thickness.
    pub thickness_spread: Number,
    /// Relative standard deviation of area before rounding to cells.
    pub area_spread: Number,
    /// Half-normal scale of the excess edge field factor.
    pub edge_spread: Number,
    /// Half-normal scale of the local thinning per column.
    pub roughness: Number,
    /// Probability that a sample is extrinsic.
    pub extrinsic_fraction: Number,
    /// Effective fractional thinning of an extrinsic sample.
    pub extrinsic_thinning: Number,
    /// Times (s) at which to report the failure fractions, in input order.
    pub report_times: Vec<f64>,
}

impl PopulationSection {
    pub(crate) fn spec(&self) -> frenkel::population::PopulationSpec {
        frenkel::population::PopulationSpec {
            thickness_spread: self.thickness_spread.value,
            area_spread: self.area_spread.value,
            edge_spread: self.edge_spread.value,
            roughness: self.roughness.value,
            extrinsic_fraction: self.extrinsic_fraction.value,
            extrinsic_thinning: self.extrinsic_thinning.value,
        }
    }

    pub(crate) fn entries(&self) -> [(&'static str, Number); 6] {
        [
            ("population.thickness_spread", self.thickness_spread),
            ("population.area_spread", self.area_spread),
            ("population.edge_spread", self.edge_spread),
            ("population.roughness", self.roughness),
            ("population.extrinsic_fraction", self.extrinsic_fraction),
            ("population.extrinsic_thinning", self.extrinsic_thinning),
        ]
    }
}

/// `[initial_defects]`: the starting defect population of `[integrator]`
/// (`frenkel::initial_defects`). Exactly one of `density`, `layer_density`
/// and `cells`.
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct InitialDefectsSection {
    /// `neutral_trap` (default) or `trapped_charge`.
    pub kind: Option<String>,
    /// A uniform density, m^-3.
    pub density: Option<Number>,
    /// One density per lattice layer, m^-3, layer 0 at the top electrode.
    pub layer_density: Option<Vec<f64>>,
    /// Defective cells, as lattice indices.
    pub cells: Option<Vec<u32>>,
}

impl InitialDefectsSection {
    /// The library input, or the reason the section is not one.
    ///
    /// # Errors
    ///
    /// [`CliError::Invalid`] for an unknown `kind` or not exactly one of
    /// `density`, `layer_density` and `cells`.
    pub fn to_library(&self) -> Result<frenkel::initial_defects::InitialDefects, CliError> {
        use frenkel::initial_defects::{DefectKind, InitialDefects};
        let kind = match self.kind.as_deref() {
            None | Some("neutral_trap") => DefectKind::NeutralTrap,
            Some("trapped_charge") => DefectKind::TrappedCharge,
            Some(other) => {
                return Err(CliError::Invalid(format!(
                    "initial_defects.kind `{other}` is not one of neutral_trap, trapped_charge"
                )))
            }
        };
        match (&self.density, &self.layer_density, &self.cells) {
            (Some(d), None, None) => {
                check_number("initial_defects.density", *d)?;
                Ok(InitialDefects::uniform(kind, d.value))
            }
            (None, Some(v), None) => {
                if let Some(x) = v.iter().find(|x| !x.is_finite()) {
                    return Err(CliError::Invalid(format!(
                        "initial_defects.layer_density has the non-finite value {x}"
                    )));
                }
                Ok(InitialDefects::by_layer(kind, v.clone()))
            }
            (None, None, Some(c)) => Ok(InitialDefects::cells(kind, c.clone())),
            _ => Err(CliError::Invalid(
                "[initial_defects] needs exactly one of `density`, `layer_density` and `cells`"
                    .into(),
            )),
        }
    }
}

/// `[radiation]`: an absorbed dose per layer turned into the starting defect
/// population of `[integrator]` (`frenkel::radiation`). The doses come from
/// exactly one of `dose_gy` and `damage_export` with `film_top_m`. There is no
/// built-in yield: `yield_per_gy` is required and is reported as a user value.
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct RadiationSection {
    /// `neutral_trap` (default) or `trapped_charge`.
    pub kind: Option<String>,
    /// Absorbed dose per lattice layer, Gy, layer 0 at the top electrode.
    pub dose_gy: Option<Vec<f64>>,
    /// Path of a `# damage export v2` file, relative to the input file's
    /// directory.
    pub damage_export: Option<String>,
    /// Absolute `x` coordinate of the film top in the export's frame, m.
    pub film_top_m: Option<f64>,
    /// Generated traps per cubic metre per gray, m^-3 Gy^-1.
    pub yield_per_gy: Number,
    /// Fraction of the generated population removed by an anneal, in [0, 1].
    /// Default 0.
    pub anneal_fraction: Option<f64>,
}

/// Where the doses of `[radiation]` come from.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum DoseSource<'a> {
    /// `dose_gy`.
    List(&'a [f64]),
    /// `damage_export` with `film_top_m`.
    Export {
        /// The path as written.
        path: &'a str,
        /// The film top, m.
        film_top_m: f64,
    },
}

impl RadiationSection {
    /// The one dose source the section gives.
    ///
    /// # Errors
    ///
    /// [`CliError::Invalid`] for both sources, neither, an export without its
    /// film top (or the reverse), or a film top that is not finite.
    pub fn dose_source(&self) -> Result<DoseSource<'_>, CliError> {
        let refuse = |reason: &str| Err(CliError::Invalid(format!("[radiation] {reason}")));
        match (&self.dose_gy, &self.damage_export, self.film_top_m) {
            (Some(d), None, None) => Ok(DoseSource::List(d)),
            (None, Some(path), Some(film_top_m)) if film_top_m.is_finite() => {
                Ok(DoseSource::Export { path, film_top_m })
            }
            (None, Some(_), Some(_)) => refuse("film_top_m must be finite"),
            (None, Some(_), None) => refuse("damage_export needs film_top_m"),
            (None, None, Some(_)) => refuse("film_top_m needs damage_export"),
            (None, None, None) => refuse("needs dose_gy, or damage_export with film_top_m"),
            (Some(_), _, _) => refuse("takes dose_gy, or damage_export with film_top_m, not both"),
        }
    }

    /// The library input for the per-layer doses `dose_gy`, or the reason the
    /// section is not one.
    ///
    /// # Errors
    ///
    /// [`CliError::Invalid`] for an unknown `kind` or a refused dose, yield or
    /// anneal fraction.
    pub fn to_library(
        &self,
        dose_gy: &[f64],
    ) -> Result<frenkel::initial_defects::InitialDefects, CliError> {
        use frenkel::initial_defects::DefectKind;
        use frenkel::radiation::{initial_defects, LayerDose, Yield, YIELD_UNIT};
        let kind = match self.kind.as_deref() {
            None | Some("neutral_trap") => DefectKind::NeutralTrap,
            Some("trapped_charge") => DefectKind::TrappedCharge,
            Some(other) => {
                return Err(CliError::Invalid(format!(
                    "radiation.kind `{other}` is not one of neutral_trap, trapped_charge"
                )))
            }
        };
        check_number("radiation.yield_per_gy", self.yield_per_gy)?;
        let y = Yield::new(frenkel::parameter::Parameter::new(
            self.yield_per_gy.value,
            YIELD_UNIT,
            frenkel::parameter::Source::Assumed,
            self.yield_per_gy.uncertainty,
        ))
        .map_err(|e| CliError::Invalid(format!("radiation.yield_per_gy: {e}")))?;
        let layers: Vec<LayerDose> = dose_gy
            .iter()
            .map(|&dose_gy| LayerDose {
                dose_gy,
                field: 0.0,
                yield_: Some(y.clone()),
            })
            .collect();
        initial_defects(kind, &layers, self.anneal_fraction.unwrap_or(0.0))
            .map_err(|e| CliError::Invalid(format!("[radiation]: {e}")))
    }
}

/// One layer of `[stack]`.
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct LayerInput {
    /// Thickness (m).
    pub thickness: Number,
    /// Relative permittivity (dimensionless).
    pub eps_r: Number,
}

/// Coordinate geometry of a `[stack]` solve (`stack.geometry`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum StackGeometry {
    /// `planar`: parallel-plate stack with uniform field in each layer
    /// (default).
    Planar,
    /// `coaxial_cylindrical`: charge-free concentric cylindrical shells
    /// ordered from inner to outer around an inner electrode of radius
    /// `stack.r_inner`.
    CoaxialCylindrical,
}

impl StackGeometry {
    /// Every geometry, in the order the error message lists them.
    pub const ALL: [Self; 2] = [Self::Planar, Self::CoaxialCylindrical];

    /// The name used in the input and the summary.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::Planar => "planar",
            Self::CoaxialCylindrical => "coaxial_cylindrical",
        }
    }
}

/// `[stack]`: a 1-D dielectric stack solved electrostatically (M3).
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct StackSection {
    /// Applied voltage (V) on the electrode before the first layer (inner
    /// electrode for `geometry = "coaxial_cylindrical"`).
    pub voltage: Number,
    /// Layers (or concentric shells from inner to outer), from the electrode
    /// at `voltage` to the grounded electrode at 0 V.
    /// Present only for inline input.
    pub layers: Option<Vec<LayerInput>>,
    /// Path of a structure file (`frenkel::structure`), relative to the input
    /// file's directory, giving the layers in place of `layers`.
    pub structure: Option<String>,
    /// Sheet charge density at each interface (C/m^2): none, or one fewer
    /// than the layers. Default none. Nonzero sheet charge is refused for
    /// `geometry = "coaxial_cylindrical"`.
    pub sheet_charge: Option<Vec<Number>>,
    /// Coordinate geometry: `"planar"` (default) or `"coaxial_cylindrical"`.
    pub geometry: Option<String>,
    /// Inner electrode radius `r_inner` (m, finite and strictly positive);
    /// required for `geometry = "coaxial_cylindrical"`, refused for planar.
    pub r_inner: Option<Number>,
}

impl StackSection {
    /// The coordinate geometry, once [`Input::parse`] has validated the
    /// section.
    ///
    /// # Panics
    ///
    /// If called on a section that did not pass validation.
    #[must_use]
    pub fn geometry_name(&self) -> StackGeometry {
        parse_geometry("stack", self.geometry.as_deref()).expect("validated by Input::parse")
    }
}

/// One layer of `[stack_mc]`: its own lattice and permittivity.
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct StackMcLayerInput {
    /// Cell edge `a0` (m). Optional: the default is
    /// `frenkel::validation::SWEEP_A0`, which is `assumed`.
    pub a0: Option<Number>,
    /// Area `A` (m^2).
    pub area: Number,
    /// Thickness (m).
    pub thickness: Number,
    /// Relative permittivity (dimensionless).
    pub eps_r: Number,
    /// This layer's own rate law, with the keys and checks of the top-level
    /// `[rate_law]`. Absent: the layer uses `[rate_law]`.
    pub rate_law: Option<RateLawSection>,
    /// Barrier offset of the layer (eV): conduction input, needed with
    /// `[stack_mc.conduction]` unless `grading.barrier_offset` is given.
    pub barrier_offset: Option<Number>,
    /// Tunnelling mass (ratio to the free-electron mass): conduction input,
    /// needed with `[stack_mc.conduction]` unless `grading.mass_ratio` is
    /// given.
    pub mass_ratio: Option<Number>,
    /// Grading of the conduction quantities across the layer.
    pub grading: Option<GradingInput>,
}

/// `[stack_mc.layer_settings.<name>]`: the keys of a `[stack_mc]` layer that a
/// structure file does not carry, as [`StackMcLayerInput`] takes them.
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct StackMcLayerSettings {
    /// The layer's own rate law.
    pub rate_law: Option<RateLawSection>,
    /// Barrier offset (eV).
    pub barrier_offset: Option<Number>,
    /// Tunnelling mass (ratio to the free-electron mass).
    pub mass_ratio: Option<Number>,
    /// Grading of the conduction quantities.
    pub grading: Option<GradingInput>,
}

/// A quantity varying across a layer as a quadratic in the fractional
/// position (`frenkel::conduction::Grading`): `start` at the face nearer the
/// electrode at `voltage`, `end` at the other, and `bow` the departure from
/// the straight line at the middle (default 0).
#[derive(Debug, Clone, Copy, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct GradingKeys {
    /// Value at the first face of the layer.
    pub start: Number,
    /// Value at the last face of the layer.
    pub end: Number,
    /// Parabolic part. Default 0.
    pub bow: Option<Number>,
}

/// `[stack_mc].layers[i].grading`: the layer is expanded into `sub_pieces`
/// uniform sub-layers of the conduction stack (`frenkel::conduction::GradedLayer`).
/// A quantity not graded here is the layer's uniform one.
#[derive(Debug, Clone, Copy, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct GradingInput {
    /// Number of uniform sub-layers, at least one.
    pub sub_pieces: u64,
    /// Grading of the barrier offset (eV).
    pub barrier_offset: Option<GradingKeys>,
    /// Grading of the tunnelling mass (ratio to the free-electron mass).
    pub mass_ratio: Option<GradingKeys>,
    /// Grading of the relative permittivity.
    pub eps_r: Option<GradingKeys>,
}

/// One conduction mechanism of `[stack_mc.conduction].mechanisms`.
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct MechanismInput {
    /// `direct_tunnelling`, `poole_frenkel` or `trap_assisted_tunnelling`.
    pub kind: String,
    /// Direct tunnelling: Fermi energy of the electrodes (J).
    pub fermi_energy: Option<Number>,
    /// Direct tunnelling: transverse mass (kg).
    pub transverse_mass: Option<Number>,
    /// Direct tunnelling: energy-window cut-off, in `k_B T` above the
    /// cathode Fermi level. Given: the window is exact, the integral stops
    /// there and the summary reports whether the part above it was shown
    /// negligible. Absent: the window extends (adapts) until the omitted
    /// part is negligible. Finite and positive.
    pub window_kt: Option<Number>,
    /// Poole-Frenkel and trap-assisted: trap depth (J).
    pub trap_depth: Option<Number>,
    /// Poole-Frenkel: optical relative permittivity (dimensionless).
    pub optical_permittivity: Option<Number>,
    /// Poole-Frenkel: `mu N_c` (1/(V m s)).
    pub mobility_dos: Option<Number>,
    /// Poole-Frenkel: `coulomb_centre` (default) or `schottky`.
    pub lowering: Option<String>,
    /// Trap-assisted: attempt frequency (1/s).
    pub attempt_frequency: Option<Number>,
}

/// Image-force lowering of the barrier (`frenkel::conduction::ImageForce`).
#[derive(Debug, Clone, Copy, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ImageForceInput {
    /// Optical relative permittivity (dimensionless).
    pub optical_permittivity: Number,
    /// Number of piecewise-linear pieces of the lowered profile, at least
    /// 2. A numerical setting, not physics. Default
    /// [`DEFAULT_IMAGE_FORCE_PIECES`].
    pub pieces: Option<u64>,
}

/// Default pieces of the image-force profile: the order the library's own
/// convergence tests use (`tests/conduction_barrier.rs`). Not physics.
pub const DEFAULT_IMAGE_FORCE_PIECES: u64 = 120;

/// `[stack_mc.conduction]`: the conduction solve that feeds the laws. With
/// it the run solves the stack at the signed `stack_mc.voltage` once, and
/// every layer's field, the injected flux, the delivered energy and the
/// current density come from that solve (`frenkel::conduction::StackIv`).
/// Needs every layer's `barrier_offset` and `mass_ratio` (or their grading),
/// and one `a0` and `area` for the whole stack.
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct StackConductionInput {
    /// Pre-breakdown conduction mechanisms, at least one.
    pub mechanisms: Vec<MechanismInput>,
    /// Barrier shift (eV) of the electrode at the voltage and of the
    /// grounded one, in this order. Default `[0, 0]`.
    pub electrodes: Option<[Number; 2]>,
    /// Image force. Absent: off.
    pub image_force: Option<ImageForceInput>,
}

/// `[stack_mc]`: the layered-stack Monte Carlo (`frenkel::stack`, M8).
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct StackMcSection {
    /// Applied voltage (V) on the electrode before the first layer.
    pub voltage: Number,
    /// Temperature (K).
    pub temperature: Number,
    /// Censoring time (s). Absent: no end (`f64::INFINITY`).
    pub end_time: Option<Number>,
    /// Random seed (a TOML integer, so at most `2^63 - 1`).
    pub seed: u64,
    /// Number of samples, at least one.
    pub samples: u64,
    /// Index of the first sample. Default 0.
    pub first_sample: Option<u32>,
    /// Which cells touch, in every layer. Default `face`.
    pub neighbour_rule: Option<NeighbourRule>,
    /// Layers, from the electrode at `voltage` to the electrode at 0 V.
    /// Present only for inline input.
    pub layers: Option<Vec<StackMcLayerInput>>,
    /// Path of a structure file (`frenkel::structure`), relative to the input
    /// file's directory, giving the layers in place of `layers`.
    pub structure: Option<String>,
    /// With `structure`: the run settings the file does not carry, by layer
    /// name.
    pub layer_settings: Option<BTreeMap<String, StackMcLayerSettings>>,
    /// The conduction solve. Absent: the fields are those of the uncharged
    /// stack and the laws get no flux or energy.
    pub conduction: Option<StackConductionInput>,
    /// Coordinate geometry: `"planar"` (default) or `"coaxial_cylindrical"`
    /// (the spelling of `[stack]`). Coaxial, the layers are concentric
    /// shells and every cell layer of a layer is a sub-slab of its shell
    /// under its local radial field, potential drop and volume.
    pub geometry: Option<String>,
    /// Inner electrode radius `r_inner` (m, finite and strictly positive);
    /// required for `geometry = "coaxial_cylindrical"`, refused for planar.
    pub r_inner: Option<Number>,
}

impl StackMcSection {
    /// The coordinate geometry, once [`Input::parse`] has validated the
    /// section.
    ///
    /// # Panics
    ///
    /// If called on a section that did not pass validation.
    #[must_use]
    pub fn geometry_name(&self) -> StackGeometry {
        parse_geometry("stack_mc", self.geometry.as_deref()).expect("validated by Input::parse")
    }
}

/// The geometry of a `[gap]` (`gap.geometry`), as named in the input.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum GapGeometryKind {
    /// `lateral`: between neighbouring lines, uniform field `V / s`.
    Lateral,
    /// `vertical`: between levels, the 1-D field of the dielectric.
    Vertical,
}

impl GapGeometryKind {
    /// Every geometry, in the order the error message lists them.
    pub const ALL: [Self; 2] = [Self::Lateral, Self::Vertical];

    /// The name used in the input and the summary.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::Lateral => "lateral",
            Self::Vertical => "vertical",
        }
    }

    /// The `[gap]` keys this geometry takes besides the common ones, with
    /// `true` for a required one.
    #[must_use]
    pub const fn keys(self) -> &'static [(&'static str, bool)] {
        match self {
            Self::Lateral => &[("length", true), ("thickness", true)],
            Self::Vertical => &[("area", true), ("eps_r", true)],
        }
    }
}

/// `[gap]`: breakdown across a gap between conductors (`frenkel::gap`, M8,
/// `docs/design/m8-gaps.md`). The facing area is cut into square tiles, each
/// a lattice whose thickness is the local spacing, and the gap breaks down
/// when its first tile does. One constant voltage and temperature, with an
/// optional end time. The gap has its own tiles and its own stress, so it
/// takes no `[lattice]` and no `[stress]`; it needs `[rate_law]` with a law
/// the gap drive can run (`thermochemical_e`, `one_over_e`).
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct GapSection {
    /// `lateral` or `vertical`. Required.
    pub geometry: Option<String>,
    /// Cell edge `a0` (m). Optional: the default is
    /// `frenkel::validation::SWEEP_A0`, which is `assumed`.
    pub a0: Option<Number>,
    /// Mean spacing `s` of the gap (m): a whole number of cells.
    pub spacing: Number,
    /// Standard deviation `sigma` of the spacing (m), the roughness
    /// amplitude: each tile draws its spacing from a Gaussian of mean
    /// `spacing`, rounded to whole cells. Default 0 (uniform). The form is
    /// `assumed` and reported as such. Not above `spacing`.
    pub spread: Option<Number>,
    /// Tile side `T` in cells, at least 1: each tile is a `T x T` lattice of
    /// columns.
    pub tile_cells: u32,
    /// Lateral: length `L` along the lines (m). `length * thickness` is the
    /// facing area.
    pub length: Option<Number>,
    /// Lateral: line thickness `h` (m).
    pub thickness: Option<Number>,
    /// Vertical: overlap area `A` (m^2), the facing area.
    pub area: Option<Number>,
    /// Vertical: relative permittivity of the dielectric (dimensionless).
    pub eps_r: Option<Number>,
    /// Constant voltage `V` across the gap (V), not negative.
    pub voltage: Number,
    /// Temperature (K).
    pub temperature: Number,
    /// End of the stress (s), positive. Absent: no end, and a sample that
    /// never breaks down is `t_BD = inf`, `censored = true`.
    pub end_time: Option<Number>,
    /// Random seed (a TOML integer, so at most `2^63 - 1`).
    pub seed: u64,
    /// Number of samples, at least one.
    pub samples: u64,
    /// Index of the first sample. Default 0.
    pub first_sample: Option<u32>,
    /// Which cells touch, in every tile. Default `face`.
    pub neighbour_rule: Option<NeighbourRule>,
}

impl GapSection {
    /// The geometry, once [`Input::parse`] has validated the section.
    ///
    /// # Panics
    ///
    /// If called on a section that did not pass validation.
    #[must_use]
    pub fn geometry_name(&self) -> GapGeometryKind {
        parse_gap_geometry(self.geometry.as_deref()).expect("validated by Input::parse")
    }
}

/// The contact law on the QPC branch of a `[circuit]` spot.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Deserialize, serde::Serialize)]
#[serde(rename_all = "snake_case")]
pub enum CircuitSpotLaw {
    /// Use the supplied contact mode count.
    #[default]
    Fixed,
    /// Derive the mode count from the spot conductance.
    Coupled,
}

impl CircuitSpotLaw {
    /// Resolve the mode count argument to the QPC constructor.
    pub(crate) fn qpc_constructor_modes(self, modes: Option<f64>) -> Result<f64, CliError> {
        match (self, modes) {
            (Self::Fixed, Some(modes)) => Ok(modes),
            (Self::Fixed, None) => Err(CliError::Invalid(
                "`circuit.qpc_modes` is required when `circuit.series_resistance` or \
                 `circuit.compliance_current` is given"
                    .into(),
            )),
            // The coupled contact derives its mode count and ignores this argument.
            (Self::Coupled, None) => Ok(1.0),
            (Self::Coupled, Some(_)) => Err(CliError::Invalid(
                "omit `circuit.qpc_modes` when `circuit.spot_law` is \"coupled\": \
                 the spot conductance sets the mode count"
                    .into(),
            )),
        }
    }
}

// TOML also accepts a table as an externally tagged enum. The schema
// specifies a string, so deserialize the variant from that string alone.
fn deserialize_spot_law<'de, D: de::Deserializer<'de>>(
    d: D,
) -> Result<Option<CircuitSpotLaw>, D::Error> {
    use serde::de::IntoDeserializer;
    let name = String::deserialize(d)?;
    CircuitSpotLaw::deserialize(name.into_deserializer()).map(Some)
}

/// `[circuit]`: the stress delivered through a source resistance or a current
/// limit, and the spot that grows under it (M5, `frenkel::compliance`).
///
/// The caller supplies the physical parameters. With neither `series_resistance`
/// nor `compliance_current` the source is ideal and the section does
/// nothing. Needs `[lattice]` (the film's cells and thickness).
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct CircuitSection {
    /// Series resistance `R_s` (ohm, > 0). Absent: none.
    pub series_resistance: Option<Number>,
    /// Compliance (current limit) `I_c` (A, > 0). Absent: a voltage drive.
    pub compliance_current: Option<Number>,
    /// Source voltage (V, > 0): the drive, or with a compliance the bound
    /// on the voltage across the film.
    pub voltage: Option<Number>,
    /// Temperature (K).
    pub temperature: Option<Number>,
    /// Relative permittivity of the film (dimensionless).
    pub eps_r: Option<Number>,
    /// Barrier offset of the film (eV).
    pub barrier_offset: Option<Number>,
    /// Effective mass of the film (ratio to the free-electron mass).
    pub mass_ratio: Option<Number>,
    /// Growth law `D0` (m^2/s).
    #[serde(rename = "D0")]
    pub d0: Option<Number>,
    /// Growth law activation energy `E_a` (J).
    #[serde(rename = "E_a")]
    pub e_a: Option<Number>,
    /// Growth law factor `f1` (dimensionless).
    pub f1: Option<Number>,
    /// Spot thermal resistance `R_th` (K/W).
    pub r_th: Option<Number>,
    /// Heat fraction `f2`, in (0, 1] (dimensionless).
    pub f2: Option<Number>,
    /// QPC law. Omission selects the fixed contact.
    #[serde(default, deserialize_with = "deserialize_spot_law")]
    pub spot_law: Option<CircuitSpotLaw>,
    /// Fixed-contact mode count `N` (dimensionless).
    pub qpc_modes: Option<Number>,
    /// Contact barrier above the Fermi level (J).
    pub qpc_phi: Option<Number>,
    /// Contact transmission curvature (1/J).
    pub qpc_alpha: Option<Number>,
    /// Branch cut-off, in units of the conductance quantum.
    pub branch_cutoff: Option<Number>,
    /// Initial spot conductance (S).
    pub g_initial: Option<Number>,
    /// Growth time step (s).
    pub dt: Option<Number>,
    /// Number of growth steps, at least one.
    pub steps: Option<u64>,
    /// Ensemble: number of seeded spots (at least one). Absent: one spot.
    pub ensemble_samples: Option<u64>,
    /// Ensemble: seed of the percolation run whose breakdown paths the
    /// members grow on. Required with `ensemble_samples`.
    pub ensemble_seed: Option<u64>,
    /// Read bias (V, > 0) of the final spot's I-V; with `read_voltage_high`.
    pub read_voltage_low: Option<Number>,
    /// Re-stress bias (V, > 0) of the final spot's I-V.
    pub read_voltage_high: Option<Number>,
    /// Observation window `t_obs` (s), for the stop and the regime.
    pub t_obs: Option<Number>,
    /// Growth stops when `alpha t_obs` is below this (dimensionless).
    pub stop_eps: Option<Number>,
    /// Failure current `I_fail` (A).
    pub i_fail: Option<Number>,
    /// Failure before this fraction of `t_obs` is hard, in (0, 1).
    pub hard_fraction: Option<Number>,
    /// Spot temperature that flags the model as out of range (K).
    pub t_warn: Option<Number>,
    /// Spot current that flags the model as out of range (A).
    pub i_runaway: Option<Number>,
    /// Spot radius that flags the model as out of range (m).
    pub max_radius: Option<Number>,
}

impl CircuitSection {
    /// Every numeric key with its unit, in a fixed order. A key marked
    /// `true` is required once `series_resistance` or `compliance_current`
    /// is given.
    #[must_use]
    pub const fn entries(&self) -> [(&'static str, &'static str, bool, Option<Number>); 25] {
        [
            ("series_resistance", "ohm", false, self.series_resistance),
            ("compliance_current", "A", false, self.compliance_current),
            ("voltage", "V", true, self.voltage),
            ("temperature", "K", true, self.temperature),
            ("eps_r", "1", true, self.eps_r),
            ("barrier_offset", "eV", true, self.barrier_offset),
            ("mass_ratio", "1", true, self.mass_ratio),
            ("D0", "m^2/s", true, self.d0),
            ("E_a", "J", true, self.e_a),
            ("f1", "1", true, self.f1),
            ("r_th", "K/W", true, self.r_th),
            ("f2", "1", true, self.f2),
            (
                "qpc_modes",
                "1",
                !matches!(self.spot_law, Some(CircuitSpotLaw::Coupled)),
                self.qpc_modes,
            ),
            ("qpc_phi", "J", true, self.qpc_phi),
            ("qpc_alpha", "1/J", true, self.qpc_alpha),
            ("branch_cutoff", "1", true, self.branch_cutoff),
            ("g_initial", "S", true, self.g_initial),
            ("dt", "s", true, self.dt),
            ("t_obs", "s", true, self.t_obs),
            ("stop_eps", "1", true, self.stop_eps),
            ("i_fail", "A", true, self.i_fail),
            ("hard_fraction", "1", true, self.hard_fraction),
            ("t_warn", "K", true, self.t_warn),
            ("i_runaway", "A", true, self.i_runaway),
            ("max_radius", "m", true, self.max_radius),
        ]
    }

    /// True if the source is not ideal, so the spot is grown.
    #[must_use]
    pub const fn is_active(&self) -> bool {
        self.series_resistance.is_some() || self.compliance_current.is_some()
    }
}

/// A whole input file.
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Input {
    /// The schema version.
    pub schema_version: u32,
    /// `[lattice]`.
    pub lattice: Option<LatticeSection>,
    /// `[percolation]`.
    pub percolation: Option<PercolationSection>,
    /// `[weibull]`.
    pub weibull: Option<WeibullSection>,
    /// `[mixture]`: two-mode Weibull mixture fit (M11, #882).
    pub mixture: Option<MixtureSection>,
    /// `[projection]`.
    pub projection: Option<ProjectionSection>,
    /// `[model_selection]`.
    pub model_selection: Option<ModelSelectionSection>,
    /// `[low_tail]`.
    pub low_tail: Option<LowTailSection>,
    /// `[uncertainty]`: declared uncertainty of the `[low_tail]` inputs.
    pub uncertainty: Option<UncertaintySection>,
    /// `[rating]`: voltage rating of the anchored laws.
    pub rating: Option<RatingSection>,
    /// `[rate_law]`.
    pub rate_law: Option<RateLawSection>,
    /// `[stress]`.
    pub stress: Option<StressSection>,
    /// `[integrator]`.
    pub integrator: Option<IntegratorSection>,
    /// `[population]`, with `[integrator]` or `[stack_mc]`.
    pub population: Option<PopulationSection>,
    /// `[initial_defects]`, with `[integrator]`.
    pub initial_defects: Option<InitialDefectsSection>,
    /// `[radiation]`, with `[integrator]`; not together with `[initial_defects]`.
    pub radiation: Option<RadiationSection>,
    /// The directory of the input file, against which a relative
    /// `radiation.damage_export` or `structure` path is resolved. Not part of the input text: the
    /// caller that read the file sets it (`crate::run::run_text_in`).
    #[serde(skip)]
    pub base_dir: Option<std::path::PathBuf>,
    /// `[stack]`.
    pub stack: Option<StackSection>,
    /// `[stack_mc]`.
    pub stack_mc: Option<StackMcSection>,
    /// `[gap]`: breakdown across a lateral or vertical gap.
    pub gap: Option<GapSection>,
    /// `[growth]`.
    pub growth: Option<GrowthSection>,
    /// `[circuit]`.
    pub circuit: Option<CircuitSection>,
    /// `[capacitive]`: discharge through a growing spot; runs alone.
    pub capacitive: Option<CapacitiveSection>,
    /// `[network]`: the supply line, alone or driving `[integrator]`.
    pub network: Option<NetworkSection>,
    /// `[recovery]`: pulsed stress with recovery, on `[lattice]` alone.
    pub recovery: Option<RecoverySection>,
}
