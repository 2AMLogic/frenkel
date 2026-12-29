//! Two-parameter Weibull statistics of breakdown samples.
//!
//! The method, its derivations and the sample-size note are in
//! `docs/weibull-statistics.md`. Citation marks follow `CONTRIBUTING.md`
//! ("Citation marks").
//!
//! # Distribution
//!
//! ```text
//! F(x) = 1 - exp(-(x/η)^β),   x > 0,  β > 0 (slope),  η > 0 (scale)
//! ```
//!
//! `η` is the 63.2 % point, `F(η) = 1 - 1/e`. Source of the form: W. Weibull,
//! "A statistical distribution function of wide applicability," *J. Appl.
//! Mech.* 18, 293 (1951) \[unchecked\]. In a Weibull plot,
//! `ln(-ln(1-F)) = β ln x - β ln η` is a straight line of slope `β`.
//!
//! # Fit
//!
//! [`fit`] maximises the likelihood of a sample in which each value is either
//! a failure (an observed breakdown) or right-censored (a run stopped at that
//! value before breakdown). The score equations and their closed form for `η`
//! given `β` are derived in `docs/weibull-statistics.md` section 2 \[textbook\];
//! the usual reference for the censored case is A. C. Cohen, "Maximum
//! likelihood estimation in the Weibull distribution based on complete and on
//! censored samples," *Technometrics* 7, 579 (1965) \[unchecked\]. The profile
//! score for `β` is strictly increasing, so `β̂` is the unique root, found by
//! the shared bisection [`crate::numerics::bisect`] on `ln β`.
//!
//! Left- and interval-censoring are out of scope: nothing in M1 or M2
//! produces them.
//!
//! # Confidence bounds
//!
//! Two-sided 95 % profile-likelihood-ratio bounds: the set of `β` (or `η`)
//! whose profile log-likelihood lies within `χ²₁(0.95)/2` of the maximum
//! (Wilks' theorem; for the Weibull case see J. F. Lawless, *Statistical
//! Models and Methods for Lifetime Data*, Wiley, and W. Q. Meeker and L. A.
//! Escobar, *Statistical Methods for Reliability Data*, Wiley 1998, chapter 8;
//! both \[unchecked\]). Fisher-matrix (Wald) bounds were rejected for their poor
//! coverage at the `n ≈ 10–30` of expensive runs; bootstrap bounds were
//! rejected because they need resamples and drag the RNG into the estimator.
//! The coverage actually achieved is measured by the seeded sweep in
//! `crates/frenkel/tests/weibull.rs` and quoted in the doc note.
//!
//! # Weibull plot
//!
//! [`weibull_plot`] gives Benard's median-rank plotting position
//! `F = (i - 0.3)/(n + 0.4)` (A. Benard and E. C. Bos-Levenbach, *Statistica
//! Neerlandica* 7, 163 (1953) \[unchecked\]) and, with right-censored values,
//! Johnson's adjusted ranks (L. G. Johnson, *The Statistical Treatment of
//! Fatigue Experiments*, Elsevier 1964 \[unchecked\]) substituted for `i`.
//! [`write_plot_csv`] writes it as CSV.
//!
//! # Area scaling
//!
//! Under the Poisson (weakest-link) assumption an area `A2` survives only if
//! each of `A2/A1` independent copies of area `A1` survives, so
//! `1 - F_A2 = (1 - F_A1)^(A2/A1)` \[textbook, derived in the doc note\]. For a
//! Weibull this keeps `β` and moves the scale to `η2 = η1 (A1/A2)^(1/β)`.
//! See [`scale_cdf_to_area`] and [`Weibull::scaled_to_area`].

use core::fmt;
use std::io::{self, Write};

use crate::numerics::{bisect, expand_bracket, saturate_inf, RootError};

/// Confidence level of every bound this module reports. Fixed: there is no
/// confidence-level argument (issue scope).
pub const CONFIDENCE_LEVEL: f64 = 0.95;

/// `χ²₁(0.95)`, the 95 % quantile of the chi-square distribution with one
/// degree of freedom, equal to `z²` with `z = 1.959963984540054` the 97.5 %
/// standard-normal quantile \[textbook\]. The profile-likelihood bound is where
/// the log-likelihood has dropped by half of this.
pub const CHI2_1_95: f64 = 3.841_458_820_694_124;

/// Absolute tolerance on `ln β` for the point estimate.
const TOL_POINT: f64 = 1e-13;
/// Absolute tolerance on `ln β` for the inner maximisation of the `η` profile.
const TOL_INNER: f64 = 1e-11;
/// Absolute tolerance on `ln β` or `ln η` for a confidence bound.
const TOL_BOUND: f64 = 1e-10;
/// Iteration cap handed to [`bisect`]; far above what the tolerances need.
const MAX_ITER: usize = 400;
/// Largest distance in `ln β` or `ln η` searched for a bracket. Beyond it a
/// point estimate is declared degenerate and a bound is reported as `0` or
/// `+∞` (the data do not bound the parameter on that side).
const MAX_SPAN: f64 = 40.0;

/// Error returned by the fitting and plotting functions.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum WeibullError {
    /// Fewer samples than the function needs (2 for a fit, 1 for a plot).
    TooFewSamples {
        /// Number of samples given.
        n: usize,
    },
    /// `samples` and `censored` have different lengths.
    LengthMismatch {
        /// Length of `samples`.
        samples: usize,
        /// Length of `censored`.
        censored: usize,
    },
    /// A sample is zero, negative, NaN or infinite.
    InvalidSample {
        /// Index of the first offending sample.
        index: usize,
    },
    /// Every sample is censored, so the likelihood has no failure term and no
    /// maximum.
    AllCensored,
    /// The likelihood has no finite maximum: every failure sits at the largest
    /// value (for example all values equal), so `β̂ → ∞`.
    Degenerate,
    /// A scalar argument is outside its domain (named in the payload).
    InvalidArgument(&'static str),
    /// The root finder failed (should not happen on validated input).
    Root(RootError),
}

impl fmt::Display for WeibullError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::TooFewSamples { n } => write!(f, "too few samples ({n})"),
            Self::LengthMismatch { samples, censored } => {
                write!(f, "{samples} samples but {censored} censoring flags")
            }
            Self::InvalidSample { index } => {
                write!(f, "sample {index} is not positive and finite")
            }
            Self::AllCensored => f.write_str("every sample is censored"),
            Self::Degenerate => f.write_str("likelihood has no finite maximum"),
            Self::InvalidArgument(what) => write!(f, "invalid argument: {what}"),
            Self::Root(e) => write!(f, "root finder failed: {e}"),
        }
    }
}

impl std::error::Error for WeibullError {}

impl From<RootError> for WeibullError {
    fn from(e: RootError) -> Self {
        Self::Root(e)
    }
}

/// A two-parameter Weibull distribution `F(x) = 1 - exp(-(x/η)^β)`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Weibull {
    /// Slope (shape) `β > 0`.
    pub beta: f64,
    /// Scale `η > 0`, the 63.2 % point.
    pub eta: f64,
}

impl Weibull {
    /// A Weibull with slope `beta` and scale `eta`.
    ///
    /// # Errors
    ///
    /// [`WeibullError::InvalidArgument`] unless both are positive and finite.
    pub fn new(beta: f64, eta: f64) -> Result<Self, WeibullError> {
        if !(beta.is_finite() && beta > 0.0) {
            return Err(WeibullError::InvalidArgument(
                "beta must be positive and finite",
            ));
        }
        if !(eta.is_finite() && eta > 0.0) {
            return Err(WeibullError::InvalidArgument(
                "eta must be positive and finite",
            ));
        }
        Ok(Self { beta, eta })
    }

    /// Cumulative failure fraction `F(x)`; `0` for `x <= 0`.
    #[must_use]
    pub fn cdf(&self, x: f64) -> f64 {
        if x <= 0.0 {
            return 0.0;
        }
        -(-(x / self.eta).powf(self.beta)).exp_m1()
    }

    /// Inverse CDF, `x = η (-ln(1-p))^(1/β)` for `p` in `[0, 1]`.
    ///
    /// Mapping a uniform variate through this is the inverse-transform draw.
    #[must_use]
    pub fn quantile(&self, p: f64) -> f64 {
        self.eta * (-(-p).ln_1p()).powf(1.0 / self.beta)
    }

    /// The distribution of an area `area_ratio = A2/A1` times this one's,
    /// under the weakest-link assumption: same `β`, `η2 = η (A1/A2)^(1/β)`.
    ///
    /// Agrees with [`scale_cdf_to_area`] applied to [`Weibull::cdf`].
    ///
    /// # Errors
    ///
    /// [`WeibullError::InvalidArgument`] unless `area_ratio` is positive and
    /// finite.
    pub fn scaled_to_area(&self, area_ratio: f64) -> Result<Self, WeibullError> {
        check_area_ratio(area_ratio)?;
        Self::new(self.beta, self.eta * area_ratio.powf(-1.0 / self.beta))
    }
}

fn check_area_ratio(area_ratio: f64) -> Result<(), WeibullError> {
    if area_ratio.is_finite() && area_ratio > 0.0 {
        Ok(())
    } else {
        Err(WeibullError::InvalidArgument(
            "area ratio must be positive and finite",
        ))
    }
}

/// Weakest-link area scaling of a failure fraction:
/// `F_A2 = 1 - (1 - F_A1)^(A2/A1)` with `area_ratio = A2/A1`.
///
/// Derived in `docs/weibull-statistics.md` section 5 from independent
/// (Poisson) failure of disjoint sub-areas \[textbook\]. Evaluated as
/// `-expm1(r · ln1p(-F))` so small fractions keep their precision.
///
/// ```
/// use frenkel::stats::weibull::scale_cdf_to_area;
/// let f2 = scale_cdf_to_area(0.1, 2.0).unwrap();
/// assert!((f2 - (1.0 - 0.9f64 * 0.9)).abs() < 1e-15);
/// ```
///
/// # Errors
///
/// [`WeibullError::InvalidArgument`] unless `f_a1` is in `[0, 1]` and
/// `area_ratio` is positive and finite.
pub fn scale_cdf_to_area(f_a1: f64, area_ratio: f64) -> Result<f64, WeibullError> {
    if !(0.0..=1.0).contains(&f_a1) {
        return Err(WeibullError::InvalidArgument("F must lie in [0, 1]"));
    }
    check_area_ratio(area_ratio)?;
    // The identity, exactly: the round trip through the logarithm can move
    // `F` by one rounding step, which a flat CDF turns into a large quantile
    // shift.
    #[allow(clippy::float_cmp)]
    if area_ratio == 1.0 {
        return Ok(f_a1);
    }
    Ok(-(area_ratio * (-f_a1).ln_1p()).exp_m1())
}

/// A two-sided confidence interval. A side the data do not bound is `0` (lower)
/// or `+∞` (upper).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Interval {
    /// Lower bound.
    pub lower: f64,
    /// Upper bound.
    pub upper: f64,
}

impl Interval {
    /// Whether `value` lies in `[lower, upper]`.
    #[must_use]
    pub fn contains(&self, value: f64) -> bool {
        self.lower <= value && value <= self.upper
    }
}

/// Result of [`fit`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct WeibullFit {
    /// Maximum-likelihood estimate `β̂`.
    pub beta: f64,
    /// Maximum-likelihood estimate `η̂`.
    pub eta: f64,
    /// 95 % profile-likelihood bounds on `β`.
    pub beta_bounds: Interval,
    /// 95 % profile-likelihood bounds on `η`.
    pub eta_bounds: Interval,
    /// `true` when the data bound a side of `η` but the bound is outside the
    /// floating-point range, so [`WeibullFit::eta_bounds`] holds `0` or `+∞`
    /// there although that side is not unbounded.
    pub eta_bounds_out_of_range: bool,
    /// Log-likelihood at the maximum (density form, including the
    /// `-Σ ln x` of the failures).
    pub log_likelihood: f64,
    /// Number of samples (failures and censored).
    pub n: usize,
    /// Number of failures (uncensored samples).
    pub failures: usize,
}

impl WeibullFit {
    /// The fitted distribution `(β̂, η̂)`.
    #[must_use]
    pub fn distribution(&self) -> Weibull {
        Weibull {
            beta: self.beta,
            eta: self.eta,
        }
    }
}

/// Checks lengths, minimum size and positivity. `censored` may be empty,
/// meaning a complete sample.
fn validate(samples: &[f64], censored: &[bool], min_n: usize) -> Result<(), WeibullError> {
    if !censored.is_empty() && censored.len() != samples.len() {
        return Err(WeibullError::LengthMismatch {
            samples: samples.len(),
            censored: censored.len(),
        });
    }
    if samples.len() < min_n {
        return Err(WeibullError::TooFewSamples { n: samples.len() });
    }
    if let Some(index) = samples.iter().position(|&x| !(x.is_finite() && x > 0.0)) {
        return Err(WeibullError::InvalidSample { index });
    }
    Ok(())
}

/// The sample in the form the likelihood uses.
struct Data {
    /// `ln x_i - ln x_max` (all `<= 0`), every sample.
    y: Vec<f64>,
    /// Whether sample `i` is a failure.
    failed: Vec<bool>,
    /// `ln x_max`.
    ln_max: f64,
    /// Number of failures `r`, as `f64`.
    r: f64,
    /// `Σ_fail ln x_i`.
    sum_ln_fail: f64,
    /// `D = ln x_max - (1/r) Σ_fail ln x_i >= 0`. A finite MLE exists iff
    /// `D > 0`.
    d: f64,
}

impl Data {
    fn new(samples: &[f64], censored: &[bool]) -> Self {
        let mut ln_x: Vec<f64> = samples.iter().map(|x| x.ln()).collect();
        let ln_max = ln_x.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        let failed: Vec<bool> = (0..samples.len())
            .map(|i| !censored.get(i).copied().unwrap_or(false))
            .collect();
        let mut r = 0usize;
        let mut sum_ln_fail = 0.0;
        let mut sum_y_fail = 0.0;
        for (i, lx) in ln_x.iter_mut().enumerate() {
            let y = *lx - ln_max;
            if failed[i] {
                r += 1;
                sum_ln_fail += *lx;
                sum_y_fail += y;
            }
            *lx = y;
        }
        let r = r as f64;
        Self {
            y: ln_x,
            failed,
            ln_max,
            r,
            sum_ln_fail,
            d: -sum_y_fail / r,
        }
    }

    /// `A(β) = Σ exp(β y_i)` and `B(β) = Σ y_i exp(β y_i)`.
    fn sums(&self, beta: f64) -> (f64, f64) {
        let mut a = 0.0;
        let mut b = 0.0;
        for &y in &self.y {
            let w = (beta * y).exp();
            a += w;
            b += y * w;
        }
        (a, b)
    }

    /// Profile score for `β` (the `η` score eliminated):
    /// `g(β) = B/A + D - 1/β`. Strictly increasing in `β`.
    fn profile_score(&self, beta: f64) -> f64 {
        let (a, b) = self.sums(beta);
        b / a + self.d - 1.0 / beta
    }

    /// `ln η̂(β) = ln x_max + (1/β) ln(A(β)/r)`.
    fn ln_eta_given_beta(&self, beta: f64) -> f64 {
        let (a, _) = self.sums(beta);
        self.ln_max + (a / self.r).ln() / beta
    }

    /// Profile log-likelihood of `β`:
    /// `r ln β - r ln(A/r) - β r D - Σ_fail ln x - r`.
    fn profile_loglik_beta(&self, beta: f64) -> f64 {
        let (a, _) = self.sums(beta);
        self.r * beta.ln()
            - self.r * (a / self.r).ln()
            - beta * self.r * self.d
            - self.sum_ln_fail
            - self.r
    }

    /// Full log-likelihood at `(β, ln η)`:
    /// `r ln β + β Σ_fail z - Σ_fail ln x - Σ exp(β z)`, `z = ln x - ln η`.
    fn loglik(&self, beta: f64, ln_eta: f64) -> f64 {
        let shift = self.ln_max - ln_eta;
        let mut sum_fail_z = 0.0;
        let mut sum_exp = 0.0;
        for (&y, &f) in self.y.iter().zip(&self.failed) {
            let z = y + shift;
            if f {
                sum_fail_z += z;
            }
            sum_exp += (beta * z).exp();
        }
        saturate_inf(self.r * beta.ln() + beta * sum_fail_z - self.sum_ln_fail - sum_exp)
    }

    /// `∂ℓ/∂β` at fixed `ln η`: `r/β + Σ_fail z - Σ z exp(β z)`. Strictly
    /// decreasing in `β`.
    fn score_beta_at_eta(&self, beta: f64, ln_eta: f64) -> f64 {
        let shift = self.ln_max - ln_eta;
        let mut sum_fail_z = 0.0;
        let mut sum_zexp = 0.0;
        for (&y, &f) in self.y.iter().zip(&self.failed) {
            let z = y + shift;
            if f {
                sum_fail_z += z;
            }
            sum_zexp += z * (beta * z).exp();
        }
        saturate_inf(self.r / beta + sum_fail_z - sum_zexp)
    }
}

/// Maximum-likelihood fit of a two-parameter Weibull to a sample that may be
/// right-censored, with 95 % profile-likelihood bounds on `β` and `η`.
///
/// `censored[i] == true` marks sample `i` as a run stopped at `samples[i]`
/// before breakdown. An empty `censored` means a complete sample.
///
/// Method: `docs/weibull-statistics.md` and the module documentation.
///
/// ```
/// use frenkel::stats::weibull::fit;
/// let x = [0.8, 1.1, 0.95, 1.3, 0.7, 1.05];
/// let f = fit(&x, &[]).unwrap();
/// assert!(f.beta_bounds.contains(f.beta) && f.eta_bounds.contains(f.eta));
/// ```
///
/// # Errors
///
/// - [`WeibullError::LengthMismatch`] if `censored` is non-empty and of a
///   different length from `samples`;
/// - [`WeibullError::TooFewSamples`] if `n < 2`;
/// - [`WeibullError::InvalidSample`] for a value that is not positive and
///   finite;
/// - [`WeibullError::AllCensored`] if no sample is a failure;
/// - [`WeibullError::Degenerate`] if the likelihood has no finite maximum
///   (every failure at the largest value, e.g. all values equal).
pub fn fit(samples: &[f64], censored: &[bool]) -> Result<WeibullFit, WeibullError> {
    validate(samples, censored, 2)?;
    let data = Data::new(samples, censored);
    if data.r == 0.0 {
        return Err(WeibullError::AllCensored);
    }
    if data.d <= 0.0 {
        return Err(WeibullError::Degenerate);
    }

    // Point estimate: root of the increasing profile score in t = ln β.
    // Start from the complete-sample moment estimate β ≈ π/(√6 · sd(ln x))
    // of the failures [textbook: sd of ln x is π/(β√6) for a Weibull].
    let t0 = initial_ln_beta(samples, &data.failed);
    let mut g = |t: f64| saturate_inf(data.profile_score(t.exp()));
    let g0 = g(t0);
    let beta_hat = if g0 == 0.0 {
        t0.exp()
    } else {
        let dir = if g0 < 0.0 { 1.0 } else { -1.0 };
        let (a, b) = expand_bracket(&mut g, t0, g0 > 0.0, dir, 1.0, MAX_SPAN)
            .ok_or(WeibullError::Degenerate)?;
        bisect(&mut g, a, b, TOL_POINT, MAX_ITER)?.exp()
    };
    let ln_eta_hat = data.ln_eta_given_beta(beta_hat);
    let ll_max = data.loglik(beta_hat, ln_eta_hat);
    let threshold = ll_max - 0.5 * CHI2_1_95;

    // β bounds: the profile log-likelihood crosses the threshold once on
    // each side of β̂.
    let t_hat = beta_hat.ln();
    let mut fb = |t: f64| saturate_inf(data.profile_loglik_beta(t.exp())) - threshold;
    let beta_lower = match expand_bracket(&mut fb, t_hat, true, -1.0, 0.05, MAX_SPAN) {
        Some((a, b)) => bisect(&mut fb, a, b, TOL_BOUND, MAX_ITER)?.exp(),
        None => 0.0,
    };
    let beta_upper = match expand_bracket(&mut fb, t_hat, true, 1.0, 0.05, MAX_SPAN) {
        Some((a, b)) => bisect(&mut fb, a, b, TOL_BOUND, MAX_ITER)?.exp(),
        None => f64::INFINITY,
    };

    // η bounds: profile over β at each fixed ln η.
    let mut fe = |s: f64| profile_loglik_eta(&data, s, t_hat) - threshold;
    let step = 0.25 / beta_hat;
    let mut out_of_range = false;
    let eta_lower = match expand_bracket(&mut fe, ln_eta_hat, true, -1.0, step, MAX_SPAN) {
        Some((a, b)) => {
            let bound = bisect(&mut fe, a, b, TOL_BOUND, MAX_ITER)?.exp();
            out_of_range |= !(bound > 0.0 && bound.is_finite());
            bound
        }
        None => 0.0,
    };
    let eta_upper = match expand_bracket(&mut fe, ln_eta_hat, true, 1.0, step, MAX_SPAN) {
        Some((a, b)) => {
            let bound = bisect(&mut fe, a, b, TOL_BOUND, MAX_ITER)?.exp();
            out_of_range |= !(bound > 0.0 && bound.is_finite());
            bound
        }
        None => f64::INFINITY,
    };

    Ok(WeibullFit {
        beta: beta_hat,
        eta: ln_eta_hat.exp(),
        beta_bounds: Interval {
            lower: beta_lower,
            upper: beta_upper,
        },
        eta_bounds: Interval {
            lower: eta_lower,
            upper: eta_upper,
        },
        eta_bounds_out_of_range: out_of_range,
        log_likelihood: ll_max,
        n: samples.len(),
        failures: data.r as usize,
    })
}

/// The censored Weibull log-likelihood of one sample, for callers that
/// need the likelihood surface itself (for example the joint `(β, η)` region
/// of [`crate::stats::low_tail`]). Same likelihood as [`fit`], so
/// `log_likelihood(β̂, η̂)` equals [`WeibullFit::log_likelihood`].
pub struct Likelihood {
    data: Data,
}

impl Likelihood {
    /// Prepares the likelihood of a sample that may be right-censored.
    ///
    /// # Errors
    ///
    /// As [`fit`], except that a degenerate sample is accepted: only
    /// [`WeibullError::LengthMismatch`], [`WeibullError::TooFewSamples`],
    /// [`WeibullError::InvalidSample`] and [`WeibullError::AllCensored`].
    pub fn new(samples: &[f64], censored: &[bool]) -> Result<Self, WeibullError> {
        validate(samples, censored, 2)?;
        let data = Data::new(samples, censored);
        if data.r == 0.0 {
            return Err(WeibullError::AllCensored);
        }
        Ok(Self { data })
    }

    /// `ℓ(β, ln η)`, in the density form of [`WeibullFit::log_likelihood`].
    #[must_use]
    pub fn log_likelihood(&self, beta: f64, ln_eta: f64) -> f64 {
        self.data.loglik(beta, ln_eta)
    }

    /// `ln η̂(β)`, the maximiser of `ℓ(β, ·)` at fixed `β` (closed form).
    #[must_use]
    pub fn ln_eta_given_beta(&self, beta: f64) -> f64 {
        self.data.ln_eta_given_beta(beta)
    }

    /// Profile log-likelihood of `β`, `max_η ℓ(β, η)`.
    #[must_use]
    pub fn profile_log_likelihood_beta(&self, beta: f64) -> f64 {
        self.data.profile_loglik_beta(beta)
    }
}

/// Profile log-likelihood of `ln η`: `max_β ℓ(β, ln η)`. The `β` score at
/// fixed `η` is strictly decreasing, so its root is the maximiser; it is
/// bracketed outward from `t_start = ln β̂`.
fn profile_loglik_eta(data: &Data, ln_eta: f64, t_start: f64) -> f64 {
    let mut h = |t: f64| data.score_beta_at_eta(t.exp(), ln_eta);
    let h0 = h(t_start);
    let t = if h0 == 0.0 || h0.is_nan() {
        t_start
    } else {
        let dir = if h0 > 0.0 { 1.0 } else { -1.0 };
        match expand_bracket(&mut h, t_start, h0 > 0.0, dir, 0.5, MAX_SPAN) {
            Some((a, b)) => bisect(&mut h, a, b, TOL_INNER, MAX_ITER).unwrap_or(b),
            // The score keeps one sign over the whole span: the supremum is at
            // the end of the span.
            None => t_start + dir * MAX_SPAN,
        }
    };
    data.loglik(t.exp(), ln_eta)
}

/// `ln` of the moment estimate `π/(√6 · sd(ln x))` over the failures, or `0`
/// (`β = 1`) when it is not usable (one failure, or zero spread).
fn initial_ln_beta(samples: &[f64], failed: &[bool]) -> f64 {
    let ln_fail: Vec<f64> = samples
        .iter()
        .zip(failed)
        .filter(|(_, &f)| f)
        .map(|(x, _)| x.ln())
        .collect();
    let m = ln_fail.len() as f64;
    if ln_fail.len() < 2 {
        return 0.0;
    }
    let mean = ln_fail.iter().sum::<f64>() / m;
    let var = ln_fail.iter().map(|v| (v - mean).powi(2)).sum::<f64>() / (m - 1.0);
    let sd = var.sqrt();
    let guess = core::f64::consts::PI / (6f64.sqrt() * sd);
    if guess.is_finite() && guess > 0.0 {
        guess.ln()
    } else {
        0.0
    }
}

/// One row of a Weibull plot.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PlotPoint {
    /// The sample value.
    pub x: f64,
    /// Rank used for the plotting position: the order `i` for a complete
    /// sample, Johnson's adjusted rank with censoring. `None` for a censored
    /// row.
    pub rank: Option<f64>,
    /// Benard plotting position `(rank - 0.3)/(n + 0.4)`. `None` for a
    /// censored row.
    pub f: Option<f64>,
    /// `ln x`.
    pub ln_x: f64,
    /// `ln(-ln(1 - F))`. `None` for a censored row.
    pub ln_neg_ln_1mf: Option<f64>,
    /// Whether the sample is right-censored.
    pub censored: bool,
}

/// Weibull-plot positions for a sample that may be right-censored.
///
/// Rows are sorted by `x` (ascending; a failure precedes a censored value it
/// ties with, the usual convention that a run stopped at `x` survived a
/// failure at the same `x`; equal failures keep their input order). For each
/// failure the adjusted rank is Johnson's
///
/// ```text
/// rank_j = rank_{j-1} + (n + 1 - rank_{j-1}) / (1 + k),   rank_0 = 0,
/// ```
///
/// with `k` the reverse rank (`n` for the smallest value, `1` for the largest)
/// of that failure among all `n` rows \[unchecked, see the module docs\]. With
/// no censoring this reduces to `rank = i`. The plotting position is Benard's
/// `F = (rank - 0.3)/(n + 0.4)` \[unchecked\].
///
/// ```
/// use frenkel::stats::weibull::weibull_plot;
/// let p = weibull_plot(&[2.0, 1.0], &[]).unwrap();
/// assert_eq!(p[0].x, 1.0);
/// assert!((p[0].f.unwrap() - 0.7 / 2.4).abs() < 1e-15);
/// ```
///
/// # Errors
///
/// [`WeibullError::LengthMismatch`], [`WeibullError::TooFewSamples`] (empty
/// input) or [`WeibullError::InvalidSample`], as for [`fit`].
pub fn weibull_plot(samples: &[f64], censored: &[bool]) -> Result<Vec<PlotPoint>, WeibullError> {
    validate(samples, censored, 1)?;
    let is_cens = |i: usize| censored.get(i).copied().unwrap_or(false);
    let mut order: Vec<usize> = (0..samples.len()).collect();
    // Stable sort: ties keep input order after failure-before-censored.
    order.sort_by(|&i, &j| {
        samples[i]
            .total_cmp(&samples[j])
            .then(is_cens(i).cmp(&is_cens(j)))
    });
    let n = samples.len() as f64;
    let mut prev_rank = 0.0;
    let mut out = Vec::with_capacity(samples.len());
    for (pos, &i) in order.iter().enumerate() {
        let x = samples[i];
        let c = is_cens(i);
        let (rank, f, lnl) = if c {
            (None, None, None)
        } else {
            let reverse_rank = n - pos as f64;
            let rank = prev_rank + (n + 1.0 - prev_rank) / (1.0 + reverse_rank);
            prev_rank = rank;
            let f = (rank - 0.3) / (n + 0.4);
            (Some(rank), Some(f), Some((-(-f).ln_1p()).ln()))
        };
        out.push(PlotPoint {
            x,
            rank,
            f,
            ln_x: x.ln(),
            ln_neg_ln_1mf: lnl,
            censored: c,
        });
    }
    Ok(out)
}

/// Header line written by [`write_plot_csv`].
pub const PLOT_CSV_HEADER: &str = "x,rank,F,ln_x,ln_neg_ln_1mF,censored";

/// Writes Weibull-plot rows as CSV: the [`PLOT_CSV_HEADER`] line, then one
/// line per row. Numbers use Rust's shortest round-trip formatting; `rank`,
/// `F` and `ln_neg_ln_1mF` are empty on a censored row; `censored` is `0` or
/// `1`.
///
/// # Errors
///
/// Any error from `out`.
pub fn write_plot_csv<W: Write>(points: &[PlotPoint], mut out: W) -> io::Result<()> {
    fn opt(v: Option<f64>) -> String {
        v.map(|v| v.to_string()).unwrap_or_default()
    }
    writeln!(out, "{PLOT_CSV_HEADER}")?;
    for p in points {
        writeln!(
            out,
            "{},{},{},{},{},{}",
            p.x,
            opt(p.rank),
            opt(p.f),
            p.ln_x,
            opt(p.ln_neg_ln_1mf),
            u8::from(p.censored)
        )?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn chi2_constant_is_the_squared_normal_quantile() {
        let z = 1.959_963_984_540_054_f64;
        assert!((z * z - CHI2_1_95).abs() < 1e-12);
    }

    #[test]
    fn cdf_and_quantile_are_inverse() {
        let w = Weibull::new(2.5, 3.0).unwrap();
        for p in [1e-9, 0.01, 0.5, 0.632, 0.99] {
            assert!((w.cdf(w.quantile(p)) - p).abs() < 1e-12 * p.max(1e-3));
        }
        assert!((w.cdf(3.0) - (1.0 - (-1.0f64).exp())).abs() < 1e-15);
    }

    #[test]
    fn score_is_zero_and_bounds_bracket_the_estimate() {
        let x = [3.1, 0.9, 2.2, 1.7, 2.8, 1.2, 2.0, 1.5];
        let f = fit(&x, &[]).unwrap();
        let d = Data::new(&x, &[]);
        assert!(d.profile_score(f.beta).abs() < 1e-10);
        assert!(f.beta_bounds.lower < f.beta && f.beta < f.beta_bounds.upper);
        assert!(f.eta_bounds.lower < f.eta && f.eta < f.eta_bounds.upper);
        // At a bound the profile has dropped by χ²/2.
        let drop = f.log_likelihood - d.profile_loglik_beta(f.beta_bounds.upper);
        assert!((drop - 0.5 * CHI2_1_95).abs() < 1e-6, "drop={drop}");
        let drop = f.log_likelihood - profile_loglik_eta(&d, f.eta_bounds.lower.ln(), f.beta.ln());
        assert!((drop - 0.5 * CHI2_1_95).abs() < 1e-6, "drop={drop}");
    }

    #[test]
    fn profile_eta_at_the_estimate_is_the_maximum() {
        let x = [3.1, 0.9, 2.2, 1.7, 2.8, 1.2, 2.0, 1.5];
        let c = [false, false, true, false, true, false, false, false];
        let f = fit(&x, &c).unwrap();
        let d = Data::new(&x, &c);
        let p = profile_loglik_eta(&d, f.eta.ln(), f.beta.ln());
        assert!((p - f.log_likelihood).abs() < 1e-9);
    }

    /// The two-pass preparation that in-place centering replaced: the raw
    /// logs, the failure statistics over them, then a second vector of the
    /// shifted logs.
    fn two_pass_data(samples: &[f64], censored: &[bool]) -> Data {
        let ln_x: Vec<f64> = samples.iter().map(|x| x.ln()).collect();
        let ln_max = ln_x.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        let failed: Vec<bool> = (0..samples.len())
            .map(|i| !censored.get(i).copied().unwrap_or(false))
            .collect();
        let mut r = 0usize;
        let mut sum_ln_fail = 0.0;
        let mut sum_y_fail = 0.0;
        for (i, &lx) in ln_x.iter().enumerate() {
            if failed[i] {
                r += 1;
                sum_ln_fail += lx;
                sum_y_fail += lx - ln_max;
            }
        }
        let r = r as f64;
        Data {
            y: ln_x.iter().map(|lx| lx - ln_max).collect(),
            failed,
            ln_max,
            r,
            sum_ln_fail,
            d: -sum_y_fail / r,
        }
    }

    fn same_bits(a: f64, b: f64) -> bool {
        (a.is_nan() && b.is_nan()) || a.to_bits() == b.to_bits()
    }

    #[test]
    fn data_new_matches_the_two_pass_preparation_bit_for_bit() {
        let sub = f64::from_bits(1);
        let cases: &[(&[f64], &[bool])] = &[
            (&[1e-300, 2.5e-150, sub, 1.0, 3.0, 7.5e200, 1e300], &[]),
            (
                &[1e-300, 2.5e-150, sub, 1.0, 3.0, 7.5e200, 1e300],
                &[false, true, false, false, true, false, false],
            ),
            (&[1e-200, 5.0, 1e150, 3.0], &[false, true, true, true]),
            (&[1e-200, 5.0, 1e150], &[true, true, false]),
            (&[3.0, 7.0, 7.0, 1.0, 7.0], &[]),
            (&[3.0, 7.0, 7.0, 1.0], &[false, true, false, false]),
            (&[1.0, 2.0, 3.0], &[true, true, true]),
        ];
        for (samples, censored) in cases {
            let before: Vec<u64> = samples.iter().map(|x| x.to_bits()).collect();
            let expected = two_pass_data(samples, censored);
            let got = Data::new(samples, censored);
            assert_eq!(got.y.len(), expected.y.len(), "{samples:?}");
            for (g, e) in got.y.iter().zip(&expected.y) {
                assert!(same_bits(*g, *e), "y {g} vs {e} for {samples:?}");
            }
            assert_eq!(got.failed, expected.failed, "failed for {samples:?}");
            for (what, g, e) in [
                ("ln_max", got.ln_max, expected.ln_max),
                ("r", got.r, expected.r),
                ("sum_ln_fail", got.sum_ln_fail, expected.sum_ln_fail),
                ("d", got.d, expected.d),
            ] {
                assert!(same_bits(g, e), "{what} {g} vs {e} for {samples:?}");
            }
            assert_eq!(
                samples.iter().map(|x| x.to_bits()).collect::<Vec<_>>(),
                before,
                "input changed for {samples:?}"
            );
        }
        let all_censored = Data::new(&[1.0, 2.0, 3.0], &[true, true, true]);
        assert!(all_censored.r == 0.0 && all_censored.d.is_nan());
    }
}
