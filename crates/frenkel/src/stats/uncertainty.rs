//! First-order propagation of parameter uncertainty into a derived output (M11).
//!
//! A model output `y = f(x_1, …, x_k)` depends on declared inputs, each a
//! [`Parameter`] with an optional absolute standard uncertainty. The sampling
//! uncertainty of a fit (what the stats modules report today) is one thing;
//! the uncertainty of the inputs the model was *given* is another. This module
//! computes the second and reports it apart from the first. Method, limits and
//! the two design questions: `docs/design/m11-parameter-uncertainty.md`.
//!
//! # Method
//!
//! The delta method in log space, with independent inputs (\[textbook\], derived
//! in the note, section 2):
//!
//! ```text
//! Var(ln y) = Σ_i (∂ln y/∂x_i)² σ_i²
//! ```
//!
//! The derivative is a deterministic central difference (a four-point
//! Richardson stencil), or analytic where the caller knows it in closed form,
//! so the result does not depend on thread count; no parallelism is used. The variance is split into **sampling** (supplied by
//! the caller), **parameter** (this module) and **combined** (their sum, the
//! two being independent), with the input of the largest parameter share
//! named.
//!
//! # Sensitivity scale
//!
//! The reported sensitivity row is `∂ln y/∂x_i` for a [`Scale::Linear`] input
//! and `∂ln y/∂ln x_i` for a [`Scale::Log`] input (which must be strictly
//! positive). The contribution to the variance is the same either way,
//! `(∂ln y/∂x_i)² σ_i²`, because `∂ln y/∂ln x = x ∂ln y/∂x` and the log-scale
//! uncertainty is `σ/x`.
//!
//! # Input status
//!
//! Every input is reported as [`InputStatus::Declared`] (a positive standard
//! uncertainty or at least one alternative), [`InputStatus::Exact`]
//! (`Some(0.0)`) or [`InputStatus::AssumedNoUncertainty`] (`None`). The last
//! is never turned into an interval: it is counted as exact and said so
//! ([`Propagation::treated_exact`]).
//!
//! # Alternatives
//!
//! A finite set of alternative sourced values (each with a citation key) is
//! propagated by evaluating the output at each alternative with the other
//! inputs at their nominal values, not by a derivative. The result is the
//! min–max range, with the alternative responsible for each end. A range is
//! not a variance, so it is reported apart and is not added into the variance
//! split.

use crate::parameter::Parameter;
use std::fmt;

/// The statement every result carries about how the inputs were combined.
pub const INDEPENDENCE: &str = "inputs are taken independent (no correlation term)";

/// Largest `|∂²ln y/∂x²| σ / |∂ln y/∂x|` at which first order is called adequate.
///
/// For a Gaussian input, the second-order term adds a fraction `r²/2` to the
/// variance (note, section 3), so 0.2 is a 2 % correction.
pub const LINEARITY_LIMIT: f64 = 0.2;

/// Finite-difference step as a fraction of the input scale.
const STEP: f64 = 1.0e-3;

/// The variable the sensitivity is taken against.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Scale {
    /// `∂ln y/∂x`, in the unit of `x`.
    Linear,
    /// `∂ln y/∂ln x`, dimensionless. The value must be strictly positive.
    Log,
}

/// What is known about one input's uncertainty.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum InputStatus {
    /// A positive standard uncertainty, or at least one alternative.
    Declared,
    /// The standard uncertainty is exactly zero.
    Exact,
    /// No uncertainty stated (`None`). Treated as exact, and said so.
    AssumedNoUncertainty,
}

impl InputStatus {
    /// Label used in reports.
    pub const fn label(self) -> &'static str {
        match self {
            Self::Declared => "declared",
            Self::Exact => "exact",
            Self::AssumedNoUncertainty => "assumed-no-uncertainty",
        }
    }
}

/// An alternative sourced value of an input.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Alternative<'a> {
    /// The value, in the input's unit.
    pub value: f64,
    /// Citation key (`CONTRIBUTING.md`, "Data"). Not empty.
    pub citation: &'a str,
}

/// Why a propagation was refused.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum UncertaintyError {
    /// No inputs were given.
    NoInputs,
    /// A standard uncertainty is NaN, infinite or negative.
    InvalidUncertainty(&'static str),
    /// A [`Scale::Log`] input is zero or negative.
    NonPositiveForLog(&'static str),
    /// An alternative has a non-finite value.
    NonFiniteAlternative(&'static str),
    /// An alternative has an empty citation key.
    EmptyCitation(&'static str),
    /// The sampling variance is NaN, infinite or negative.
    InvalidSamplingVariance,
    /// The function returned a value that is not finite and positive, so
    /// `ln y` is undefined. The value is the offending output.
    NonPositiveOutput(f64),
    /// The sensitivity to an input is too large to represent.
    NonFiniteSensitivity(&'static str),
}

impl fmt::Display for UncertaintyError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NoInputs => f.write_str("no inputs declared"),
            Self::InvalidUncertainty(n) => {
                write!(f, "{n}: uncertainty must be finite and non-negative")
            }
            Self::NonPositiveForLog(n) => {
                write!(
                    f,
                    "{n}: log-scale sensitivity needs a strictly positive value"
                )
            }
            Self::NonFiniteAlternative(n) => write!(f, "{n}: alternative value must be finite"),
            Self::EmptyCitation(n) => write!(f, "{n}: alternative needs a citation key"),
            Self::InvalidSamplingVariance => {
                f.write_str("sampling variance must be finite and non-negative")
            }
            Self::NonFiniteSensitivity(n) => write!(f, "{n}: sensitivity is not finite"),
            Self::NonPositiveOutput(y) => {
                write!(
                    f,
                    "output {y} is not finite and positive, ln y is undefined"
                )
            }
        }
    }
}

impl std::error::Error for UncertaintyError {}

/// One declared input of a propagation.
#[derive(Debug, Clone)]
pub struct Input<'a> {
    name: &'static str,
    parameter: Parameter,
    sigma: Option<f64>,
    scale: Scale,
    /// Analytic `(sensitivity on the input's scale, ∂²ln y/∂x² / ∂ln y/∂x)`,
    /// the second against `x` itself and used for a [`Scale::Linear`] input.
    analytic: Option<(f64, f64)>,
    alternatives: Vec<Alternative<'a>>,
}

impl<'a> Input<'a> {
    /// An input taking its value and standard uncertainty from `parameter`.
    pub fn new(name: &'static str, parameter: Parameter) -> Self {
        Self {
            name,
            sigma: parameter.uncertainty(),
            parameter,
            scale: Scale::Linear,
            analytic: None,
            alternatives: Vec::new(),
        }
    }

    /// Override the absolute standard uncertainty (the unit of the value).
    #[must_use]
    pub fn with_standard_uncertainty(mut self, sigma: f64) -> Self {
        self.sigma = Some(sigma);
        self
    }

    /// Report the sensitivity against `ln x` instead of `x`.
    #[must_use]
    pub fn log_scale(mut self) -> Self {
        self.scale = Scale::Log;
        self
    }

    /// A log-scale input in which `ln y` is known to be linear in `ln x` with
    /// slope `s`: `s` is used as is, with no finite difference (a perturbed
    /// value or output may not be distinguishable from the nominal one).
    #[must_use]
    pub(crate) fn power_law(mut self, s: f64) -> Self {
        self.scale = Scale::Log;
        self.analytic = Some((s, 0.0));
        self
    }

    /// A linear-scale input with known derivatives of `ln y`: `slope` is
    /// `∂ln y/∂x` and `relative_curvature` is `(∂²ln y/∂x²) / slope`. No
    /// finite difference is taken, so the accuracy does not depend on how
    /// close the value is to the edge of the function's domain. A declared
    /// `σ` must still leave `ln y` defined a few thousandths of `σ` to either
    /// side.
    #[must_use]
    pub(crate) fn derivatives(mut self, slope: f64, relative_curvature: f64) -> Self {
        self.scale = Scale::Linear;
        self.analytic = Some((slope, relative_curvature));
        self
    }

    /// Add alternative sourced values, evaluated one at a time.
    #[must_use]
    pub fn with_alternatives(mut self, alternatives: &[Alternative<'a>]) -> Self {
        self.alternatives.extend_from_slice(alternatives);
        self
    }

    fn validate(&self) -> Result<(), UncertaintyError> {
        if let Some(s) = self.sigma {
            if !s.is_finite() || s < 0.0 {
                return Err(UncertaintyError::InvalidUncertainty(self.name));
            }
        }
        if self.scale == Scale::Log && self.parameter.value() <= 0.0 {
            return Err(UncertaintyError::NonPositiveForLog(self.name));
        }
        for a in &self.alternatives {
            if !a.value.is_finite() {
                return Err(UncertaintyError::NonFiniteAlternative(self.name));
            }
            if a.citation.trim().is_empty() {
                return Err(UncertaintyError::EmptyCitation(self.name));
            }
        }
        Ok(())
    }

    fn status(&self) -> InputStatus {
        match self.sigma {
            _ if !self.alternatives.is_empty() => InputStatus::Declared,
            None => InputStatus::AssumedNoUncertainty,
            Some(0.0) => InputStatus::Exact,
            Some(_) => InputStatus::Declared,
        }
    }
}

/// The range of the output over one input's alternatives.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct AlternativeSpread<'a> {
    /// The input.
    pub input: &'static str,
    /// Smallest output, and the alternative that gives it.
    pub low: (f64, Alternative<'a>),
    /// Largest output, and the alternative that gives it.
    pub high: (f64, Alternative<'a>),
}

/// What the propagation says about one input.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct InputReport {
    /// The input's name.
    pub name: &'static str,
    /// Its status.
    pub status: InputStatus,
    /// The scale of [`Self::sensitivity`].
    pub scale: Scale,
    /// `∂ln y/∂x` or `∂ln y/∂ln x`, by [`Self::scale`].
    pub sensitivity: f64,
    /// This input's contribution to `Var(ln y)`.
    pub variance: f64,
    /// `|∂²ln y/∂x²| σ / |∂ln y/∂x|` (0 when `σ` or the slope is 0).
    pub curvature_ratio: f64,
}

/// The result of [`propagate`].
#[derive(Debug, Clone, PartialEq)]
pub struct Propagation<'a> {
    /// `f` at the nominal inputs.
    pub nominal: f64,
    /// One report per input, in input order.
    pub inputs: Vec<InputReport>,
    /// `Var(ln y)` from sampling, as supplied (`None` if not supplied).
    pub sampling_variance: Option<f64>,
    /// `Var(ln y)` from the declared parameter uncertainties.
    pub parameter_variance: f64,
    /// Sampling plus parameter (independent), with an unsupplied sampling
    /// variance counted as zero.
    pub combined_variance: f64,
    /// The input with the largest parameter variance, if any is positive
    /// (the first one on a tie).
    pub dominant: Option<&'static str>,
    /// Output range over each input that has alternatives.
    pub spreads: Vec<AlternativeSpread<'a>>,
}

impl Propagation<'_> {
    /// Standard deviation of `ln y` from the parameters.
    pub fn parameter_sd(&self) -> f64 {
        self.parameter_variance.sqrt()
    }

    /// Standard deviation of `ln y` from sampling, if supplied.
    pub fn sampling_sd(&self) -> Option<f64> {
        self.sampling_variance.map(f64::sqrt)
    }

    /// Standard deviation of `ln y`, combined.
    pub fn combined_sd(&self) -> f64 {
        self.combined_variance.sqrt()
    }

    /// The interval `y·exp(∓k·sd)` for a standard deviation of `ln y`.
    pub fn interval(&self, sd_ln: f64, k: f64) -> (f64, f64) {
        (
            self.nominal * (-k * sd_ln).exp(),
            self.nominal * (k * sd_ln).exp(),
        )
    }

    /// Names of the inputs counted as exact: status exact or
    /// assumed-no-uncertainty.
    pub fn treated_exact(&self) -> Vec<&'static str> {
        self.inputs
            .iter()
            .filter(|r| r.status != InputStatus::Declared)
            .map(|r| r.name)
            .collect()
    }

    /// True when every input with a positive uncertainty has a curvature
    /// ratio within [`LINEARITY_LIMIT`].
    pub fn first_order_adequate(&self) -> bool {
        self.inputs
            .iter()
            .all(|r| r.curvature_ratio <= LINEARITY_LIMIT)
    }
}

/// Propagate the declared input uncertainties through `f`.
///
/// `f` takes the input values in the order of `inputs` and must return a
/// finite positive number at the nominal point, at the finite-difference
/// points (a few thousandths of the input scale away) and at every
/// alternative. `sampling_variance` is `Var(ln y)` from the caller's own
/// sampling, if any.
///
/// # Errors
///
/// See [`UncertaintyError`].
pub fn propagate<'a, F>(
    inputs: &[Input<'a>],
    f: F,
    sampling_variance: Option<f64>,
) -> Result<Propagation<'a>, UncertaintyError>
where
    F: Fn(&[f64]) -> f64,
{
    let value = |x: &[f64]| positive(f(x));
    let ln_value = |x: &[f64]| value(x).map(f64::ln);
    propagate_with(inputs, ln_value, value, sampling_variance)
}

/// [`propagate`] for a function given as `ln y`, so that neither `y` nor an
/// intermediate has to be representable at the nominal and finite-difference
/// points. [`Propagation::nominal`] is `exp(ln y)` and may then be zero or
/// infinite. An alternative's output is reported as `y` and must still be
/// finite and positive.
pub(crate) fn propagate_ln<'a, F>(
    inputs: &[Input<'a>],
    ln_f: F,
    sampling_variance: Option<f64>,
) -> Result<Propagation<'a>, UncertaintyError>
where
    F: Fn(&[f64]) -> f64,
{
    let checked = |x: &[f64]| {
        let l = ln_f(x);
        if l.is_finite() {
            Ok(l)
        } else {
            Err(UncertaintyError::NonPositiveOutput(l.exp()))
        }
    };
    let value = |x: &[f64]| positive(ln_f(x).exp());
    propagate_with(inputs, checked, value, sampling_variance)
}

fn positive(y: f64) -> Result<f64, UncertaintyError> {
    if y.is_finite() && y > 0.0 {
        Ok(y)
    } else {
        Err(UncertaintyError::NonPositiveOutput(y))
    }
}

/// The body of [`propagate`]: `ln_f` is evaluated at the nominal and
/// finite-difference points, `value` at the alternatives.
fn propagate_with<'a, L, V>(
    inputs: &[Input<'a>],
    ln_f: L,
    value: V,
    sampling_variance: Option<f64>,
) -> Result<Propagation<'a>, UncertaintyError>
where
    L: Fn(&[f64]) -> Result<f64, UncertaintyError>,
    V: Fn(&[f64]) -> Result<f64, UncertaintyError>,
{
    if inputs.is_empty() {
        return Err(UncertaintyError::NoInputs);
    }
    if let Some(s) = sampling_variance {
        if !s.is_finite() || s < 0.0 {
            return Err(UncertaintyError::InvalidSamplingVariance);
        }
    }
    for i in inputs {
        i.validate()?;
    }
    let x0: Vec<f64> = inputs.iter().map(|i| i.parameter.value()).collect();
    let l0 = ln_f(&x0)?;
    let nominal = value(&x0).unwrap_or_else(|_| l0.exp());

    let mut reports = Vec::with_capacity(inputs.len());
    let mut spreads = Vec::new();
    let mut parameter_variance = 0.0;
    let mut dominant: Option<(&'static str, f64)> = None;
    for (k, input) in inputs.iter().enumerate() {
        let x = x0[k];
        let sigma = input.sigma.unwrap_or(0.0);
        // For g = ln y against ln x, d ln y/dx = g'/x and d²ln y/dx² =
        // (g'' - g')/x². Use the relative sigma directly so neither x² nor
        // (g'/x)² has to be representable.
        let scaled_sigma = match input.scale {
            Scale::Linear => sigma,
            Scale::Log => sigma / x,
        };
        // `relative_curvature` is `(d²ln y/dx²)/(dln y/dx)`, times `x` for a
        // log input, so that it times `scaled_sigma` is the curvature ratio.
        let at = |t: f64| -> Result<f64, UncertaintyError> {
            let mut xs = x0.clone();
            xs[k] = match input.scale {
                Scale::Log => x * t.exp(),
                Scale::Linear => x + t,
            };
            ln_f(&xs)
        };
        let (slope, relative_curvature) = match input.analytic {
            Some((slope, linear)) => {
                if !slope.is_finite() {
                    return Err(UncertaintyError::NonFiniteSensitivity(input.name));
                }
                match input.scale {
                    Scale::Linear => {
                        if sigma > 0.0 {
                            at(2.0 * STEP * sigma)?;
                            at(-2.0 * STEP * sigma)?;
                        }
                        (slope, linear)
                    }
                    // `ln y` linear in `ln x`: g'' = 0.
                    Scale::Log => (slope, -1.0),
                }
            }
            None => {
                // Step in the sensitivity variable: ln x for Log, x for Linear.
                let h = match input.scale {
                    Scale::Log => STEP,
                    Scale::Linear => STEP * x.abs().max(sigma).max(f64::MIN_POSITIVE.sqrt()),
                };
                let (p1, m1, p2, m2) = (at(h)?, at(-h)?, at(2.0 * h)?, at(-2.0 * h)?);
                // Four-point central difference, error O(h^4); and the three-point
                // second difference.
                let slope = (8.0 * (p1 - m1) - (p2 - m2)) / (12.0 * h);
                let curv = (p1 - 2.0 * l0 + m1) / (h * h);
                let curvature_term = match input.scale {
                    Scale::Linear => curv,
                    Scale::Log => curv - slope,
                };
                (slope, curvature_term / slope)
            }
        };
        let (variance, ratio) = if sigma > 0.0 && slope != 0.0 {
            (
                (slope * scaled_sigma).powi(2),
                relative_curvature.abs() * scaled_sigma,
            )
        } else {
            (0.0, 0.0)
        };
        parameter_variance += variance;
        if variance > 0.0 && dominant.is_none_or(|(_, v)| variance > v) {
            dominant = Some((input.name, variance));
        }
        reports.push(InputReport {
            name: input.name,
            status: input.status(),
            scale: input.scale,
            sensitivity: slope,
            variance,
            curvature_ratio: ratio,
        });
        if !input.alternatives.is_empty() {
            let mut lo: Option<(f64, Alternative<'_>)> = None;
            let mut hi: Option<(f64, Alternative<'_>)> = None;
            for a in &input.alternatives {
                let mut xs = x0.clone();
                xs[k] = a.value;
                let y = value(&xs)?;
                if lo.is_none_or(|(v, _)| y < v) {
                    lo = Some((y, *a));
                }
                if hi.is_none_or(|(v, _)| y > v) {
                    hi = Some((y, *a));
                }
            }
            if let (Some(low), Some(high)) = (lo, hi) {
                spreads.push(AlternativeSpread {
                    input: input.name,
                    low,
                    high,
                });
            }
        }
    }
    Ok(Propagation {
        nominal,
        inputs: reports,
        sampling_variance,
        parameter_variance,
        combined_variance: sampling_variance.unwrap_or(0.0) + parameter_variance,
        dominant: dominant.map(|(n, _)| n),
        spreads,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::parameter::Source;
    use crate::testing::within_ref;

    const SRC: Source = Source::Citation("doi:10.1147/rd.462.0287");
    const V1: f64 = 5.0;
    const V2: f64 = 3.5;

    fn ratio(x: &[f64]) -> f64 {
        // t2/t1 = (V1/V2)^n, inputs ordered [n, V1, V2].
        (x[1] / x[2]).powf(x[0])
    }

    fn power_law_inputs(sigma_n: Option<f64>) -> Vec<Input<'static>> {
        vec![
            Input::new("n", Parameter::new(44.0, "1", SRC, sigma_n)),
            Input::new("V1", Parameter::assumed(V1, "V")).log_scale(),
            Input::new("V2", Parameter::assumed(V2, "V")).log_scale(),
        ]
    }

    #[test]
    fn power_law_intervals_match_the_analytic_result() {
        let sigma_n = 1.5;
        let p = propagate(&power_law_inputs(Some(sigma_n)), ratio, Some(0.04)).unwrap();
        let c = (V1 / V2).ln();
        let analytic = c.abs() * sigma_n;
        assert!(
            within_ref(p.parameter_sd(), analytic, 1e-12),
            "{} {analytic}",
            p.parameter_sd()
        );
        let combined = (0.04 + analytic * analytic).sqrt();
        assert!(within_ref(p.combined_sd(), combined, 1e-12));
        let (lo, hi) = p.interval(p.parameter_sd(), 1.0);
        let y = (V1 / V2).powf(44.0);
        assert!(
            within_ref(lo, y * (-analytic).exp(), 1e-12)
                && within_ref(hi, y * analytic.exp(), 1e-12)
        );
        assert_eq!(p.dominant, Some("n"));
    }

    #[test]
    fn power_law_sensitivity_row_is_closed_form() {
        let p = propagate(&power_law_inputs(Some(1.0)), ratio, None).unwrap();
        assert!(within_ref(p.inputs[0].sensitivity, (V1 / V2).ln(), 1e-12));
        assert!(within_ref(p.inputs[1].sensitivity, 44.0, 1e-12));
        assert!(within_ref(p.inputs[2].sensitivity, -44.0, 1e-12));
        // ln y is linear in each: first order is exact.
        assert!(p.first_order_adequate());
    }

    #[test]
    fn nothing_declared_is_bit_identical_and_all_treated_exact() {
        let p = propagate(&power_law_inputs(None), ratio, Some(0.09)).unwrap();
        assert_eq!(p.nominal.to_bits(), ratio(&[44.0, V1, V2]).to_bits());
        assert_eq!(p.parameter_variance.to_bits(), 0.0f64.to_bits());
        assert_eq!(p.combined_variance.to_bits(), 0.09f64.to_bits());
        assert_eq!(p.dominant, None);
        assert_eq!(p.treated_exact(), ["n", "V1", "V2"]);
        assert!(p
            .inputs
            .iter()
            .all(|r| r.status == InputStatus::AssumedNoUncertainty));
    }

    #[test]
    fn assumed_without_uncertainty_is_never_an_interval() {
        let p = propagate(&power_law_inputs(None), ratio, None).unwrap();
        assert_eq!(p.inputs[0].status.label(), "assumed-no-uncertainty");
        assert_eq!(p.interval(p.parameter_sd(), 1.0), (p.nominal, p.nominal));
        // Exact is distinct from assumed.
        let q = propagate(&power_law_inputs(Some(0.0)), ratio, None).unwrap();
        assert_eq!(q.inputs[0].status, InputStatus::Exact);
        assert_eq!(q.inputs[1].status, InputStatus::AssumedNoUncertainty);
    }

    #[test]
    fn alternatives_give_min_max_and_name_each_end() {
        let alts = [
            Alternative {
                value: 40.0,
                citation: "doi:alt-a",
            },
            Alternative {
                value: 48.0,
                citation: "doi:alt-b",
            },
            Alternative {
                value: 44.5,
                citation: "doi:alt-c",
            },
        ];
        let mut inputs = power_law_inputs(None);
        inputs[0] = inputs[0].clone().with_alternatives(&alts);
        let p = propagate(&inputs, ratio, None).unwrap();
        assert_eq!(p.inputs[0].status, InputStatus::Declared);
        let s = p.spreads[0];
        assert_eq!(s.input, "n");
        assert_eq!(s.low.1.citation, "doi:alt-a");
        assert_eq!(s.high.1.citation, "doi:alt-b");
        assert_eq!(s.low.0, ratio(&[40.0, V1, V2]));
        assert_eq!(s.high.0, ratio(&[48.0, V1, V2]));
        // A range is not a variance.
        assert_eq!(p.parameter_variance, 0.0);
        // A single alternative is a zero-width range.
        inputs[0] =
            Input::new("n", Parameter::new(44.0, "1", SRC, None)).with_alternatives(&alts[..1]);
        let one = propagate(&inputs, ratio, None).unwrap();
        assert_eq!(one.spreads[0].low.1, one.spreads[0].high.1);
    }

    #[test]
    fn zero_sigma_is_exact_with_zero_variance() {
        let p = propagate(&power_law_inputs(Some(0.0)), ratio, None).unwrap();
        assert_eq!(p.parameter_variance, 0.0);
    }

    #[test]
    fn invalid_declarations_are_refused() {
        let ok = power_law_inputs(Some(1.0));
        for bad in [f64::NAN, -1.0, f64::INFINITY] {
            let mut v = ok.clone();
            v[0] = v[0].clone().with_standard_uncertainty(bad);
            assert_eq!(
                propagate(&v, ratio, None).unwrap_err(),
                UncertaintyError::InvalidUncertainty("n")
            );
        }
        assert_eq!(
            propagate(&ok, ratio, Some(-0.1)).unwrap_err(),
            UncertaintyError::InvalidSamplingVariance
        );
        let zero = vec![Input::new("x", Parameter::new(0.0, "1", SRC, Some(0.1))).log_scale()];
        assert_eq!(
            propagate(&zero, |x| x[0] + 1.0, None).unwrap_err(),
            UncertaintyError::NonPositiveForLog("x")
        );
        assert_eq!(
            propagate(&[], |_| 1.0, None).unwrap_err(),
            UncertaintyError::NoInputs
        );
        let blank = Alternative {
            value: 1.0,
            citation: " ",
        };
        let v =
            vec![Input::new("x", Parameter::new(1.0, "1", SRC, None)).with_alternatives(&[blank])];
        assert_eq!(
            propagate(&v, |x| x[0], None).unwrap_err(),
            UncertaintyError::EmptyCitation("x")
        );
        let one = vec![Input::new("x", Parameter::new(1.0, "1", SRC, None))];
        assert!(matches!(
            propagate(&one, |_| -1.0, None).unwrap_err(),
            UncertaintyError::NonPositiveOutput(_)
        ));
    }

    #[test]
    fn strong_curvature_is_flagged_not_hidden() {
        // y = x^2 about x = 1 with sigma = 0.5: ln y = 2 ln x, curvature -2/x^2
        // against slope 2/x, ratio 0.5: first order is not adequate.
        let v = vec![Input::new("x", Parameter::new(1.0, "1", SRC, Some(0.5)))];
        let p = propagate(&v, |x| x[0] * x[0], None).unwrap();
        assert!(!p.first_order_adequate(), "{}", p.inputs[0].curvature_ratio);
        // The three-point second difference has O(h^2) error, about 1e-6 here.
        assert!((p.inputs[0].curvature_ratio - 0.5).abs() < 1e-5);
    }

    #[test]
    fn result_is_deterministic_and_independent_of_threads() {
        // No parallelism is used, so the result is the same on any thread count;
        // running it from several threads gives the same bits.
        let a = propagate(&power_law_inputs(Some(1.5)), ratio, Some(0.04)).unwrap();
        let hs: Vec<_> = (0..4)
            .map(|_| {
                std::thread::spawn(|| {
                    propagate(&power_law_inputs(Some(1.5)), ratio, Some(0.04)).unwrap()
                })
            })
            .collect();
        for h in hs {
            assert_eq!(h.join().unwrap(), a);
        }
    }
}
