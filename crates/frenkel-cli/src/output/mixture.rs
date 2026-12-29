//! The `mixture` block of `summary.json` (#882):
//! `frenkel::stats::mixture`.

use serde::Serialize;

/// The provenance of the extrinsic-weight rule `p' = 1 - (1-p)^r`: assumed,
/// not traced to a paper (`docs/weibull-statistics.md`, section 8). The
/// library carries no provenance field, so the report states it.
pub const WEIGHT_RULE_SOURCE: &str = "assumed";

/// The rule itself.
pub const WEIGHT_RULE: &str = "p_scaled = 1 - (1 - p)^area_ratio";

/// A 95 % profile-likelihood interval. `upper` is `null` when the data do not
/// bound that side (`+inf`); JSON has no infinity. It is never omitted.
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
pub struct MixtureBounds {
    /// Lower bound; `0` when the data do not bound that side.
    pub lower: f64,
    /// Upper bound, or `None` for `+inf`.
    pub upper: Option<f64>,
}

impl From<frenkel::stats::weibull::Interval> for MixtureBounds {
    fn from(i: frenkel::stats::weibull::Interval) -> Self {
        Self {
            lower: i.lower,
            upper: i.upper.is_finite().then_some(i.upper),
        }
    }
}

/// One mode of the fitted mixture.
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
pub struct MixtureMode {
    /// Shape (dimensionless).
    pub beta: f64,
    /// 95 % bounds on `beta`.
    pub beta_bounds_95: MixtureBounds,
    /// Scale, in the unit of the quantity.
    pub eta: f64,
    /// 95 % bounds on `eta`.
    pub eta_bounds_95: MixtureBounds,
}

/// The one-Weibull fit reported for a `not_bimodal` verdict.
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
pub struct MixtureSingle {
    /// Shape (dimensionless).
    pub beta: f64,
    /// 95 % bounds on `beta`.
    pub beta_bounds_95: MixtureBounds,
    /// Scale, in the unit of the quantity.
    pub eta: f64,
    /// 95 % bounds on `eta`.
    pub eta_bounds_95: MixtureBounds,
    /// Log-likelihood at the maximum.
    pub log_likelihood: f64,
}

/// A mode at the target area.
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
pub struct ScaledMode {
    /// Shape (unchanged by scaling).
    pub beta: f64,
    /// Scale at the target area.
    pub eta: f64,
}

/// The failure fraction at one value, at the target area.
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
pub struct MixtureAtValue {
    /// In the unit of the quantity.
    pub value: f64,
    /// Cumulative failure fraction.
    pub probability: f64,
}

/// The value at one failure fraction, at the target area.
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
pub struct MixtureAtQuantile {
    /// Cumulative failure fraction.
    pub p: f64,
    /// In the unit of the quantity.
    pub value: f64,
}

/// The scaled mixture. Point values only: no interval is propagated.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct ScaledMixture {
    /// Extrinsic fraction at the target area.
    pub p: f64,
    /// [`WEIGHT_RULE`].
    pub weight_rule: String,
    /// [`WEIGHT_RULE_SOURCE`].
    pub weight_rule_source: String,
    /// Intrinsic mode at the target area.
    pub intrinsic: ScaledMode,
    /// Extrinsic mode at the target area.
    pub extrinsic: ScaledMode,
    /// One entry per requested value, in input order.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub at_values: Vec<MixtureAtValue>,
    /// One entry per requested level, in input order.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub at_quantiles: Vec<MixtureAtQuantile>,
}

/// `mixture.area_scaling`, present when scaling was requested.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct MixtureScaling {
    /// `A2/A1`.
    pub area_ratio: f64,
    /// `false` for a `not_bimodal` verdict: there are no modes to scale.
    pub available: bool,
    /// Why not, when `available` is false.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub reason: Option<String>,
    /// Present when `available`.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub scaled: Option<ScaledMixture>,
}

/// `summary.mixture`.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct MixtureSummary {
    /// `t_BD`, `Q_BD` or `N_BD`.
    pub quantity: String,
    /// Unit of `quantity` (and of every `eta`).
    pub unit: String,
    /// `user` or `integrator`.
    pub data_source: String,
    /// Samples, censored included.
    pub n: usize,
    /// Uncensored samples.
    pub failures: usize,
    /// `bimodal` or `not_bimodal`.
    pub verdict: String,
    /// `not_bimodal` only: `no_admissible_fit` or `selection_prefers_single`.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub reason: Option<String>,
    /// `bimodal` only: the extrinsic fraction.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub p: Option<f64>,
    /// `bimodal` only.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub p_bounds_95: Option<MixtureBounds>,
    /// `bimodal` only: the mode with the larger scale.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub intrinsic: Option<MixtureMode>,
    /// `bimodal` only: the mode with the smaller scale.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub extrinsic: Option<MixtureMode>,
    /// `bimodal` only: `false` when a bound is unbounded, and then the
    /// intervals are not 95 % intervals.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub bounds_regular: Option<bool>,
    /// `bimodal` only: the mixture's maximised log-likelihood.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub log_likelihood: Option<f64>,
    /// AIC of the mixture; absent when there was no admissible mixture.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub mixture_aic: Option<f64>,
    /// AIC of the one-Weibull fit.
    pub single_aic: f64,
    /// `not_bimodal` only: the one-Weibull fit.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub single: Option<MixtureSingle>,
    /// Present when `[mixture.area_scaling]` was given.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub area_scaling: Option<MixtureScaling>,
}
