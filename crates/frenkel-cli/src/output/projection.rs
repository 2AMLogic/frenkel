//! The `projection` block of `summary.json`, in the time unit of the observations.

use serde::Serialize;

use super::{Bounds, Origin};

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
}

/// One scale ratio shared by the four laws and held fixed in the intervals.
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
