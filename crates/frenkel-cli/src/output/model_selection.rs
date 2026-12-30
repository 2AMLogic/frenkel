//! The `model_selection` block of `summary.json` (#899):
//! `frenkel::stats::model_selection`.

use serde::Serialize;

/// The fit of one rate law.
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
pub struct ModelSelectionRow {
    /// The law's name.
    pub law: &'static str,
    /// Weibull shape.
    pub beta: f64,
    /// `a` of `ln η = a + b x`, `x` the law's covariate.
    pub intercept: f64,
    /// `b` of `ln η = a + b x`.
    pub slope: f64,
    /// Number of fitted parameters.
    pub k: usize,
    /// Observations, censored included.
    pub n: usize,
    /// Failures.
    pub failures: usize,
    /// Maximised log-likelihood (density form).
    pub log_likelihood: f64,
    /// `2k - 2 ln L`.
    pub aic: f64,
    /// `aic` minus the smallest `aic` of the requested laws.
    pub delta_aic: f64,
    /// `k ln n - 2 ln L`.
    pub bic: f64,
    /// `bic` minus the smallest `bic` of the requested laws.
    pub delta_bic: f64,
}

/// `summary.model_selection`.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct ModelSelectionSummary {
    /// Every law within [`Self::tie_tolerance`] of the smallest AIC.
    pub best: Vec<&'static str>,
    /// `frenkel::stats::model_selection::TIE_TOL`.
    pub tie_tolerance: f64,
    /// One entry per requested law, in the order requested.
    pub laws: Vec<ModelSelectionRow>,
}
