//! The `rating` block of `summary.json` (#877): `frenkel::rating` and
//! `frenkel::rating_uncertainty`, in SI units.

use serde::Serialize;

use super::{Bounds, Origin};

/// The request and the four ratings, in the order of `Law::ALL`.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct RatingSummary {
    /// Anchored oxide thickness, m.
    pub oxide_thickness: f64,
    /// Anchored temperature, K.
    pub temperature: f64,
    /// Weibull slope.
    pub beta: f64,
    /// Rated area, m^2.
    pub area: f64,
    /// Allowed failure fraction.
    pub fraction: f64,
    /// The anchor point.
    pub reference: ReferenceSummary,
    /// One entry per law.
    pub laws: Vec<LawRating>,
    /// How the declared inputs are combined; present with
    /// `[rating.uncertainty]`.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub independence: Option<&'static str>,
}

/// The reference failure point.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct ReferenceSummary {
    /// Bias, V.
    pub voltage: f64,
    /// Time, s.
    pub time: f64,
    /// Area, m^2.
    pub area: f64,
    /// Failed fraction.
    pub fraction: f64,
    /// `citation` when `rating.reference.source` is given, else `assumed`.
    pub source: Origin,
    /// `rating.reference.source` as written.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub reference: Option<String>,
}

/// One law's rating.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct LawRating {
    /// The law, as `rate_law.law` names it.
    pub law: &'static str,
    /// The maximum rated peak bias, or why there is none.
    pub limit: Limit,
    /// Quantities outside the law's validity at the peak bias.
    pub out_of_range: Vec<String>,
    /// Whether the validity bounds were read from the law's paper.
    pub bounds_read: bool,
    /// Present with `[rating.uncertainty]`.
    #[serde(flatten)]
    pub uncertainty: Option<LawUncertainty>,
}

/// `{"found": {...}}` or `{"no_limit": "bracket_top"}`.
#[derive(Debug, Clone, PartialEq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum Limit {
    /// A root was found.
    Found {
        /// Factor applied to the budget's bias shape.
        scale: f64,
        /// Maximum rated peak bias, V.
        peak_bias: f64,
        /// `peak_bias / oxide_thickness`, V/m.
        field: f64,
    },
    /// `bracket_top`, `bracket_bottom` or `field_limit`.
    NoLimit(&'static str),
}

/// The effect of the declared inputs on one law's rated bias.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct LawUncertainty {
    /// `null` for a law with no limit.
    pub propagation: Option<PropagationSummary>,
    /// 95 % interval of the rated peak bias, V, from the sigmas; `null`
    /// without a positive propagated variance.
    pub parameter_interval: Option<Bounds>,
    /// Declarations the law does not use.
    pub unused: Vec<&'static str>,
}

/// First-order propagation to the rated bias.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct PropagationSummary {
    /// The rated bias at the nominal inputs, V.
    pub nominal: f64,
    /// One entry per input of the law.
    pub inputs: Vec<InputSummary>,
    /// Variance of `ln V` from the sigmas.
    pub parameter_variance: f64,
    /// The input with the largest variance.
    pub dominant: Option<&'static str>,
    /// Inputs counted as exact.
    pub treated_exact: Vec<&'static str>,
    /// Whether the curvature is small enough for first order.
    pub first_order_adequate: bool,
    /// Range over each input's sourced alternatives; not in the interval.
    pub alternatives: Vec<SpreadSummary>,
}

/// One input's sensitivity and variance.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct InputSummary {
    /// The input's name.
    pub name: &'static str,
    /// `declared`, `exact` or `assumed-no-uncertainty`.
    pub status: &'static str,
    /// `linear` (`dln V/dx`) or `log` (`dln V/dln x`).
    pub scale: &'static str,
    /// The derivative named by `scale`.
    pub sensitivity: f64,
    /// Contribution to `Var(ln V)`.
    pub variance: f64,
}

/// The lowest and highest rated bias over one input's alternatives.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct SpreadSummary {
    /// The input's name.
    pub input: &'static str,
    /// The lowest.
    pub low: AlternativeRating,
    /// The highest.
    pub high: AlternativeRating,
}

/// The rated bias with one alternative value.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct AlternativeRating {
    /// Rated peak bias, V.
    pub rated_bias: f64,
    /// The alternative input value.
    pub value: f64,
    /// Its source.
    pub source: String,
}
