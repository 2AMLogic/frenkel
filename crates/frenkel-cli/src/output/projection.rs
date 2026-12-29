//! The `projection` block of `summary.json`, in the time unit of the observations.

use serde::Serialize;

use super::{Bounds, Origin, UncertainInputSummary};

/// The `projection` block: a constant use voltage or a duty-cycled profile.
/// Serialised as the block itself, without a tag.
#[derive(Debug, Clone, PartialEq, Serialize)]
#[serde(untagged)]
pub enum ProjectionReport {
    /// `projection.use_voltage`.
    Scalar(ProjectionSummary),
    /// `projection.levels`.
    Profile(ProfileSummary),
}

impl ProjectionReport {
    /// The statement under the spread rule, for either kind of use condition.
    #[must_use]
    pub fn statement(&self) -> &Statement {
        match self {
            Self::Scalar(s) => &s.statement,
            Self::Profile(p) => &p.statement,
        }
    }
}

/// The use condition, target and library results in law order.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct ProjectionSummary {
    pub use_voltage: f64,
    pub area_ratio: f64,
    pub temperature_factor: TemperatureFactor,
    pub target_fraction: f64,
    pub target_life: f64,
    pub laws: Vec<LawSummary>,
    pub statement: Statement,
    pub extrapolation: Extrapolation,
    /// How the declared inputs were combined; present with
    /// `[projection.uncertainty]`.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub independence: Option<&'static str>,
}

/// One scale ratio shared by the four laws and held fixed in the fit interval.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct TemperatureFactor {
    pub value: f64,
    pub source: Origin,
    pub treated_exact: bool,
}

/// One fitted law, including laws outside the candidate set.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct LawSummary {
    pub law: &'static str,
    pub fit: StressFit,
    pub delta_aic: f64,
    pub candidate: bool,
    pub life: f64,
    pub interval_95: Bounds,
    pub life_over_longest: f64,
    pub max_voltage: MaxVoltage,
    /// Present with `[projection.uncertainty]`; `interval_95` stays the fit
    /// (sampling) interval.
    #[serde(flatten, skip_serializing_if = "Option::is_none")]
    pub uncertainty: Option<LawUncertainty>,
}

/// The declared uncertainty of `temperature_factor` and `target_fraction` in
/// one law's life. Inputs carry the library's names, `temperature factor`
/// and `fraction`.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct LawUncertainty {
    /// 95 % interval from the declared `sigma`s alone; omitted when none is
    /// positive.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub parameter_interval: Option<Bounds>,
    /// Sampling and parameter parts combined; `interval_95` when no `sigma`
    /// is positive.
    pub combined_interval: Bounds,
    /// The input with the largest parameter variance.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub dominant_input: Option<&'static str>,
    /// Inputs with no positive `sigma` and no alternative.
    pub treated_exact: Vec<&'static str>,
    /// Sensitivity rows, one per input, of `ln life`.
    pub inputs: Vec<UncertainInputSummary>,
    /// Range of the life over each input's alternatives, not in the intervals.
    pub alternatives: Vec<AlternativeRange>,
    /// `false` when a curvature ratio exceeds 0.2.
    pub first_order_adequate: bool,
}

/// The range of one law's life over one input's alternatives.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct AlternativeRange {
    pub input: &'static str,
    pub low: AlternativeLife,
    pub high: AlternativeLife,
}

/// The life at one alternative value.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct AlternativeLife {
    pub life: f64,
    pub value: f64,
    pub source: String,
}

/// Weibull log scale = intercept + slope times the law's covariate
/// (field, inverse field or ln(V)).
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct StressFit {
    pub beta: f64,
    pub intercept: f64,
    pub slope: f64,
    pub log_likelihood: f64,
    pub n: usize,
    pub failures: usize,
    pub levels: usize,
}

/// Maximum use voltage in volts or the reason there is no limit.
#[derive(Debug, Clone, PartialEq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum MaxVoltage {
    Limit(f64),
    NoLimit(&'static str),
}

/// A single projected life exists only when the candidates agree.
#[derive(Debug, Clone, PartialEq, Serialize)]
#[serde(tag = "kind", rename_all = "snake_case")]
pub enum Statement {
    Agree {
        law: &'static str,
        life: f64,
        low: f64,
        high: f64,
    },
    Disagree {
        lives: Vec<CandidateLife>,
        ratio: f64,
    },
}

/// One candidate in the library's best-first order.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct CandidateLife {
    pub law: &'static str,
    pub life: f64,
}

/// Distance from the tested voltages, observation times and failure fractions.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Extrapolation {
    pub voltage_over_highest: f64,
    pub voltage_over_lowest: f64,
    pub longest_observed: f64,
    pub fraction_at_test_area: f64,
    pub lowest_observed_fraction: f64,
    pub fraction_over_lowest: f64,
}

/// The use profile, target fraction and library results in law order.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct ProfileSummary {
    pub levels: Vec<ProfileLevel>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub period: Option<f64>,
    pub area_ratio: f64,
    pub temperature_factor: TemperatureFactor,
    pub target_fraction: f64,
    /// The life the voltage-scale solve meets, in the unit of `times`; absent
    /// when `projection.target_life` is.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub target_life: Option<f64>,
    pub laws: Vec<ProfileLawSummary>,
    pub statement: Statement,
    pub extrapolation: ProfileExtrapolation,
}

/// One supplied level: volts and fraction of the period.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct ProfileLevel {
    pub voltage: f64,
    pub fraction: f64,
}

/// One fitted law under the profile.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct ProfileLawSummary {
    pub law: &'static str,
    pub fit: StressFit,
    pub delta_aic: f64,
    pub candidate: bool,
    /// Weibull scale under the profile, before the temperature, area and
    /// fraction factors.
    pub effective_scale: f64,
    pub life: f64,
    pub interval_95: Bounds,
    pub life_over_longest: f64,
    /// Relative to `life`; absent without a period.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub period_average_bound: Option<f64>,
    /// Present with `projection.target_life`.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub max_voltage: Option<ProfileMaxVoltage>,
}

/// The largest common scale of the level voltages meeting the target life, at
/// fixed duty fractions, or the reason there is no limit.
#[derive(Debug, Clone, PartialEq, Serialize)]
#[serde(untagged)]
pub enum ProfileMaxVoltage {
    Limit {
        /// Peak active voltage of the scaled profile, V.
        limit: f64,
        /// `limit` over the highest supplied active voltage.
        scale: f64,
    },
    NoLimit {
        no_limit: &'static str,
    },
}

/// Distance from the data, over the levels that add damage.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct ProfileExtrapolation {
    pub highest_over_highest: f64,
    pub lowest_over_lowest: f64,
    pub longest_observed: f64,
    pub fraction_at_test_area: f64,
    pub lowest_observed_fraction: f64,
    pub fraction_over_lowest: f64,
}
