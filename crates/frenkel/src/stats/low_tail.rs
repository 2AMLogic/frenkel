//! Low-percentile failure probability of a small device from a Weibull fit
//! (M1, M11): the analytic route.
//!
//! A fitted Weibull `(β, η)` of a sample measured on area `A1`, and the
//! weakest-link area law, give the failure probability at time `t` of a
//! device of area `A2 = ρ A1` (`ρ` = `area_ratio`):
//!
//! ```text
//! F(t, A2) = 1 - exp(-ρ (t/η)^β)
//! ```
//!
//! evaluated as `-expm1(-ρ (t/η)^β)` so a probability of `1e-9` keeps full
//! precision. This is [`crate::stats::weibull::scale_cdf_to_area`] applied to
//! [`crate::stats::weibull::Weibull::cdf`], with the cumulative hazard formed
//! directly. Derivation and method: `docs/weibull-statistics.md`, section
//! "Low-percentile failure probability".
//!
//! # Interval
//!
//! The 95 % interval on `F` is the **profile-likelihood interval of `F`**:
//! the range of `F(t, ρ; β, η)` over the likelihood region
//! `{(β, η): 2(ℓ̂ - ℓ(β, η)) ≤ χ²₁(0.95)}` (Wilks' theorem for the scalar of
//! interest `F` \[unchecked, as in [`crate::stats::weibull`]\]). The min and
//! max of `F` over that region are found on its boundary: for each `β` the
//! `η` range of the region is bracketed and bisected (`ℓ` is concave in
//! `ln η`), `F` is monotone decreasing in `η`, and the resulting one-variable
//! extremum over `β` is scanned on a grid and refined by golden section.
//! Because `F` is one number, the 1-degree-of-freedom threshold is the
//! correct one; the 2-degree-of-freedom region `χ²₂(0.95)` is the
//! *simultaneous* region of `(β, η)` and its projection over-covers
//! (conservative). It is available as [`IntervalBasis::JointRegion`].
//! A delta-method interval on `ln F` was rejected: the Weibull-plot `β`-`η`
//! correlation and the heavy tails at `1e-9` make it poor.
//!
//! Where the region is unbounded in `β` (a data set that does not bound the
//! slope on one side), the scan is extended geometrically out to
//! `|ln β - ln β̂| = 20`; beyond it `F` has reached its limit `0` or `1` to
//! machine precision for any `t`, `ρ` of practical interest.
//!
//! # Support flag
//!
//! `extrapolated = true` when the point estimate satisfies `F < 1/n`, with `n`
//! the number of samples of the fit (censored included). Below `1/n` no
//! sample is expected to have failed, so the value rests on the Weibull form
//! alone. The smallest Benard plotting position is `0.7/(n + 0.4)`, which is
//! at most `1/n` for every `n ≥ 1`, so the `1/n` rule is the more cautious
//! of the two.
//!
//! # Regime warnings
//!
//! [`regime_warnings`] flags stated oxide thickness, stack layer count and
//! slope that fall in regimes where the measured `β(t_ox)` trend, and so the
//! single-Weibull extrapolation, bends. The regimes and their sources are the
//! table in `docs/literature/weibull-thickness.md`, section "Regimes that
//! bend the low-tail extrapolation". Only that note's sources are used. Wu,
//! Stathis and Han 2000 and Wu and Suñé 2005 were read (#683) and supplied no
//! threshold, so no regime here is taken from them. A warning is a flag, not
//! a correction: the model for the regime is out of scope.

use crate::numerics::{bisect, expand_bracket, saturate_inf};
use crate::stats::weibull::{
    fit, Interval, Likelihood, Weibull, WeibullError, WeibullFit, CHI2_1_95,
};

/// `χ²₂(0.95) = -2 ln 0.05`, the 95 % quantile of the chi-square
/// distribution with two degrees of freedom \[textbook\].
pub const CHI2_2_95: f64 = 5.991_464_547_107_979;

/// `method` of a [`LowTail`] from this route.
pub const METHOD_WEIBULL_ANALYTIC: &str = "weibull-analytic";

/// `method` of a [`LowTail`] from
/// [`crate::percolation::splitting::estimate`].
pub const METHOD_MULTILEVEL_SPLITTING: &str = "multilevel-splitting";

/// Largest `|ln β - ln β̂|` scanned when the region is unbounded in `β`.
const UNBOUNDED_SPAN: f64 = 20.0;
/// Largest distance in `ln η` searched for the edge of the region at fixed `β`.
const MAX_SPAN: f64 = 40.0;
/// Grid points in `ln β` over each bounded half of the region.
const HALF_GRID: usize = 24;
/// Golden-section iterations of the refinement.
const REFINE_ITERS: usize = 60;
/// Absolute tolerance on `ln η` of the region edge at fixed `β`.
const TOL_EDGE: f64 = 1e-11;
const MAX_ITER: usize = 400;

/// Smallest oxide thickness at which `β` is above `1` by more than the
/// plotted uncertainty: below it the measured slope is `β ≈ 1` or less.
/// Wu2002 Fig. 2 (1.18 nm: 0.91, bar 0.57–1.31; 1.83–1.90 nm: 1.17–1.29), and
/// "approaching β = 1 for t_ox ≲ 2 nm" in Stathis2002 p. 276 \[read\].
pub const THIN_OXIDE_M: f64 = 2.0e-9;
/// Largest thickness of any measured series in the note: 10.80 nm, the last
/// point of Degraeve1995 as replotted in OConnor2005 Fig. 3.8
/// (\[secondhand\]; the largest Wu2002 point is 4.95 nm). Above it the note
/// records no measured series (section "Gaps", "Thick oxides"), and
/// Cheung2022 \[read\] reports the literature β for thick oxides spanning
/// "less than 2 to more than 10".
pub const THICK_OXIDE_M: f64 = 10.8e-9;
/// Stack layer count at and above which the single thickness `t_ox` is not
/// a unique predictor of `β`: Nicollian2007 §4.8.4 (note: "Nicollian2007,
/// Fig. 4.53") states the dependence "is not unique because both the
/// physical thickness and nitrogen profiles are modified to scale EOT"
/// \[read\].
pub const MULTILAYER_MIN_LAYERS: usize = 2;
/// Slope below which a fit lies outside every measured series. The lowest
/// digitized value is Wu2002 Fig. 2, 0.91 (bar 0.57–1.31) at 1.18 nm; the
/// slope below 1 is also what OConnor2005 §4.4 / Fig. 4.8 measured when the
/// breakdown trigger was lowered (about 2 to about 0.8) \[read\].
pub const BETA_FLOOR: f64 = 1.0;
/// Slope above which a fit lies above every measured series: the largest
/// digitized value is 10.00 at 10.80 nm (Degraeve1995 replotted in
/// OConnor2005 Fig. 3.8, \[secondhand\]).
pub const BETA_CEILING: f64 = 10.0;

/// A regime in which the measured `β(t_ox)` trend bends.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum RegimeWarning {
    /// `t_ox < 2 nm` ([`THIN_OXIDE_M`]): `β` approaches `1`, and the sources
    /// disagree on how fast (Wu2002 Fig. 2; Stathis2002 p. 276; note,
    /// "Consensus and spread" item 4).
    ThinOxide,
    /// `t_ox > 10.8 nm` ([`THICK_OXIDE_M`]): beyond every measured series in
    /// the note (Degraeve1995 replotted, \[secondhand\]; Cheung2022; note,
    /// "Gaps").
    ThickOxide,
    /// Two or more layers ([`MULTILAYER_MIN_LAYERS`]): thickness is an
    /// equivalent thickness and `β(t_ox)` is not unique (Nicollian2007
    /// §4.8.4).
    MultilayerStack,
    /// `β̂ < 1` ([`BETA_FLOOR`]): below every measured series; a trigger or
    /// mixed-population effect (OConnor2005 §4.4; Wu2002 Fig. 2).
    BetaBelowMeasured,
    /// `β̂ > 10` ([`BETA_CEILING`]): above every measured series
    /// (Degraeve1995 replotted, \[secondhand\]).
    BetaAboveMeasured,
    /// Some level of the multilevel-splitting estimator kept too few
    /// survivors: the target lies beyond what its levels support
    /// ([`crate::percolation::splitting::MIN_SURVIVORS`]).
    SparseLevels,
}

impl RegimeWarning {
    /// Stable machine-readable code.
    #[must_use]
    pub const fn code(self) -> &'static str {
        match self {
            Self::ThinOxide => "thin-oxide",
            Self::ThickOxide => "thick-oxide",
            Self::MultilayerStack => "multilayer-stack",
            Self::BetaBelowMeasured => "beta-below-measured",
            Self::BetaAboveMeasured => "beta-above-measured",
            Self::SparseLevels => "sparse-levels",
        }
    }

    /// One-line human-readable message, with the source section.
    #[must_use]
    pub const fn message(self) -> &'static str {
        match self {
            Self::ThinOxide => {
                "t_ox below 2 nm: the measured slope approaches 1 and sources disagree on \
                 how fast (Wu2002 Fig. 2; Stathis2002 p. 276)"
            }
            Self::ThickOxide => {
                "t_ox above 10.8 nm: beyond every measured series in \
                 docs/literature/weibull-thickness.md (Degraeve1995 replot, secondhand; \
                 Cheung2022)"
            }
            Self::MultilayerStack => {
                "stack of two or more layers: thickness is an equivalent thickness and the \
                 slope-thickness dependence is not unique (Nicollian2007 section 4.8.4)"
            }
            Self::BetaBelowMeasured => {
                "fitted beta below 1: below every measured series; check the breakdown \
                 trigger and for a mixed population (OConnor2005 section 4.4)"
            }
            Self::BetaAboveMeasured => {
                "fitted beta above 10: above every measured series (Degraeve1995 replot, \
                 secondhand)"
            }
            Self::SparseLevels => {
                "a splitting level kept too few survivors: the target probability lies beyond \
                 the support of the levels and the interval understates the error"
            }
        }
    }
}

/// The regime warnings that apply to a stated thickness (m), layer count and
/// fitted slope. A `None` input raises no warning for that input. The
/// thresholds are the constants of this module, each with its source.
#[must_use]
pub fn regime_warnings(t_ox: Option<f64>, layers: Option<usize>, beta: f64) -> Vec<RegimeWarning> {
    let mut out = Vec::new();
    if let Some(t) = t_ox {
        if t < THIN_OXIDE_M {
            out.push(RegimeWarning::ThinOxide);
        }
        if t > THICK_OXIDE_M {
            out.push(RegimeWarning::ThickOxide);
        }
    }
    if layers.is_some_and(|l| l >= MULTILAYER_MIN_LAYERS) {
        out.push(RegimeWarning::MultilayerStack);
    }
    if beta < BETA_FLOOR {
        out.push(RegimeWarning::BetaBelowMeasured);
    }
    if beta > BETA_CEILING {
        out.push(RegimeWarning::BetaAboveMeasured);
    }
    out
}

/// Which likelihood region the interval on `F` is taken over.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum IntervalBasis {
    /// `2(ℓ̂ - ℓ) ≤ χ²₁(0.95)`: the profile-likelihood interval of `F`.
    /// Nominal 95 % coverage. The default.
    #[default]
    Profile,
    /// `2(ℓ̂ - ℓ) ≤ χ²₂(0.95)`: the simultaneous `(β, η)` region, projected.
    /// Conservative (coverage above 95 %).
    JointRegion,
}

impl IntervalBasis {
    fn drop(self) -> f64 {
        match self {
            Self::Profile => CHI2_1_95,
            Self::JointRegion => CHI2_2_95,
        }
    }
}

/// The question: failure probability at `time` on `area_ratio` times the
/// fitted area, with the optional context for the regime warnings.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Query {
    /// Time `t > 0`, in the unit of the fitted sample.
    pub time: f64,
    /// `A2/A1 > 0`; may be below `1` (a smaller device).
    pub area_ratio: f64,
    /// Oxide thickness (m), for the regime warnings.
    pub t_ox: Option<f64>,
    /// Number of layers of the stack, for the regime warnings.
    pub layers: Option<usize>,
}

/// Result of a low-percentile estimate; one shape for every route (the
/// analytic route here and the splitting estimator).
#[derive(Debug, Clone, PartialEq)]
pub struct LowTail {
    /// Point estimate of the failure probability.
    pub probability: f64,
    /// 95 % interval on it.
    pub interval: Interval,
    /// Route: [`METHOD_WEIBULL_ANALYTIC`] or [`METHOD_MULTILEVEL_SPLITTING`].
    pub method: &'static str,
    /// Number of independent samples behind the estimate: the fit's `n` for
    /// the analytic route.
    pub effective_samples: f64,
    /// `probability < 1/n`: the value rests on the Weibull form alone (see
    /// the module documentation).
    pub extrapolated: bool,
    /// Regime warnings.
    pub warnings: Vec<RegimeWarning>,
}

fn check_query(q: &Query) -> Result<(), WeibullError> {
    if !(q.time.is_finite() && q.time > 0.0) {
        return Err(WeibullError::InvalidArgument(
            "time must be positive and finite",
        ));
    }
    if !(q.area_ratio.is_finite() && q.area_ratio > 0.0) {
        return Err(WeibullError::InvalidArgument(
            "area ratio must be positive and finite",
        ));
    }
    if q.t_ox.is_some_and(|t| !(t.is_finite() && t > 0.0)) {
        return Err(WeibullError::InvalidArgument(
            "thickness must be positive and finite",
        ));
    }
    Ok(())
}

/// `F` from the log of the cumulative hazard `u = ln(ρ (t/η)^β)`:
/// `-expm1(-e^u)`. Exact at both ends (`u → -∞` gives `0`, `u → +∞` gives `1`).
fn f_from_ln_hazard(u: f64) -> f64 {
    -(-u.exp()).exp_m1()
}

/// `F(t, A2)` of a Weibull for the area ratio `ρ`, to full precision at
/// small `F`.
///
/// ```
/// use frenkel::stats::low_tail::failure_probability;
/// use frenkel::stats::weibull::Weibull;
/// let w = Weibull::new(2.0, 1.0).unwrap();
/// // (t/η)^β = 1e-9 at t = sqrt(1e-9): F = 1e-9 - 5e-19 + ...
/// let f = failure_probability(&w, 1e-9f64.sqrt(), 1.0).unwrap();
/// assert!((f - 1e-9).abs() < 1e-18);
/// ```
///
/// # Errors
///
/// [`WeibullError::InvalidArgument`] unless `time` and `area_ratio` are
/// positive and finite.
pub fn failure_probability(w: &Weibull, time: f64, area_ratio: f64) -> Result<f64, WeibullError> {
    check_query(&Query {
        time,
        area_ratio,
        t_ox: None,
        layers: None,
    })?;
    Ok(f_from_ln_hazard(
        area_ratio.ln() + w.beta * (time.ln() - w.eta.ln()),
    ))
}

/// The `η` range `[s_lo, s_hi]` (in `s = ln η`) of the region at fixed `β`,
/// or `None` if `β` is outside the region.
fn eta_range(lik: &Likelihood, beta: f64, threshold: f64) -> Option<(f64, f64)> {
    let s0 = lik.ln_eta_given_beta(beta);
    let mut f = |s: f64| saturate_inf(lik.log_likelihood(beta, s)) - threshold;
    let f0 = f(s0);
    if f0.is_nan() || f0 < 0.0 {
        return None;
    }
    let step = 0.25 / beta;
    let mut edge = |dir: f64| match expand_bracket(&mut f, s0, true, dir, step, MAX_SPAN) {
        Some((a, b)) => bisect(&mut f, a, b, TOL_EDGE, MAX_ITER).ok(),
        None => Some(dir * f64::INFINITY),
    };
    Some((edge(-1.0)?, edge(1.0)?))
}

/// Extremum of an objective on a grid, refined by golden section around the
/// best grid point. `None` values (outside the region) rank last.
fn extremum<F: FnMut(f64) -> Option<f64>>(grid: &[f64], mut obj: F, maximize: bool) -> Option<f64> {
    let sign = if maximize { 1.0 } else { -1.0 };
    let mut best: Option<(usize, f64)> = None;
    for (i, &t) in grid.iter().enumerate() {
        if let Some(v) = obj(t) {
            let v = sign * v;
            if best.is_none_or(|(_, b)| v > b) {
                best = Some((i, v));
            }
        }
    }
    let (i, mut best_v) = best?;
    let mut a = grid[i.saturating_sub(1)];
    let mut b = grid[(i + 1).min(grid.len() - 1)];
    let phi = 0.5 * (3.0 - 5f64.sqrt());
    let mut eval = |t: f64| obj(t).map_or(f64::NEG_INFINITY, |v| sign * v);
    let (mut x1, mut x2) = (a + phi * (b - a), b - phi * (b - a));
    let (mut f1, mut f2) = (eval(x1), eval(x2));
    for _ in 0..REFINE_ITERS {
        if f1 > f2 {
            b = x2;
            x2 = x1;
            f2 = f1;
            x1 = a + phi * (b - a);
            f1 = eval(x1);
        } else {
            a = x1;
            x1 = x2;
            f1 = f2;
            x2 = b - phi * (b - a);
            f2 = eval(x2);
        }
    }
    best_v = best_v.max(f1).max(f2);
    Some(sign * best_v)
}

/// The grid of `ln β` over the region: uniform over each bounded half,
/// geometric out to [`UNBOUNDED_SPAN`] over an unbounded one. Ascending.
fn beta_grid(t_hat: f64, lower: Option<f64>, upper: Option<f64>) -> Vec<f64> {
    let half = |edge: Option<f64>, dir: f64| -> Vec<f64> {
        match edge {
            Some(e) => (0..=HALF_GRID)
                .map(|k| {
                    // Pull the end a hair inside the region.
                    let w = (k as f64 / HALF_GRID as f64).min(1.0 - 1e-9);
                    t_hat + (e - t_hat) * w
                })
                .collect(),
            None => {
                let mut v = vec![t_hat];
                let mut d = 0.25;
                while d < UNBOUNDED_SPAN {
                    v.push(t_hat + dir * d);
                    d *= 2.0;
                }
                v.push(t_hat + dir * UNBOUNDED_SPAN);
                v
            }
        }
    };
    let mut g: Vec<f64> = half(lower, -1.0);
    g.extend(half(upper, 1.0));
    g.sort_by(f64::total_cmp);
    g.dedup();
    g
}

/// `(u_min, u_max)` of `u = ln ρ + β (ln t - ln η)` over the region
/// `ℓ ≥ ℓ̂ - drop/2`.
fn ln_hazard_range(lik: &Likelihood, f: &WeibullFit, q: &Query, drop: f64) -> Option<(f64, f64)> {
    let threshold = f.log_likelihood - 0.5 * drop;
    let t_hat = f.beta.ln();
    let ln_t = q.time.ln();
    let ln_r = q.area_ratio.ln();

    // β range of the region: where the profile log-likelihood of β is above
    // the threshold; the same bracketing as the bounds of `weibull::fit`.
    let mut g = |t: f64| saturate_inf(lik.profile_log_likelihood_beta(t.exp())) - threshold;
    let mut side = |dir: f64| {
        expand_bracket(&mut g, t_hat, true, dir, 0.05, UNBOUNDED_SPAN)
            .and_then(|(a, b)| bisect(&mut g, a, b, 1e-10, MAX_ITER).ok())
    };
    let (lower, upper) = (side(-1.0), side(1.0));
    let grid = beta_grid(t_hat, lower, upper);

    let u_at = |t: f64, pick_hi: bool| -> Option<f64> {
        let beta = t.exp();
        let (lo, hi) = eta_range(lik, beta, threshold)?;
        let s = if pick_hi { hi } else { lo };
        let u = ln_r + beta * (ln_t - s);
        (!u.is_nan()).then_some(u)
    };
    let u_max = extremum(&grid, |t| u_at(t, false), true)?;
    let u_min = extremum(&grid, |t| u_at(t, true), false)?;
    Some((u_min, u_max))
}

/// Failure probability with its 95 % interval, from a fit already made and
/// its likelihood.
///
/// # Errors
///
/// [`WeibullError::InvalidArgument`] for a `query` outside its domain;
/// [`WeibullError::Degenerate`] if the region search finds no point (not
/// the case for a successful [`fit`]).
pub fn low_tail_from_fit(
    fit_result: &WeibullFit,
    likelihood: &Likelihood,
    query: &Query,
    basis: IntervalBasis,
) -> Result<LowTail, WeibullError> {
    check_query(query)?;
    let w = fit_result.distribution();
    let probability = failure_probability(&w, query.time, query.area_ratio)?;
    let (u_min, u_max) = ln_hazard_range(likelihood, fit_result, query, basis.drop())
        .ok_or(WeibullError::Degenerate)?;
    // The estimate is in the region, so the interval must contain it; the
    // clamp absorbs only the grid's discretisation.
    let interval = Interval {
        lower: f_from_ln_hazard(u_min).min(probability),
        upper: f_from_ln_hazard(u_max).max(probability),
    };
    Ok(LowTail {
        probability,
        interval,
        method: METHOD_WEIBULL_ANALYTIC,
        effective_samples: fit_result.n as f64,
        extrapolated: probability < 1.0 / fit_result.n as f64,
        warnings: regime_warnings(query.t_ox, query.layers, fit_result.beta),
    })
}

/// Fits `samples` (right-censored where `censored` is `true`; empty `censored`
/// means complete) and returns the failure probability of `query` with its
/// 95 % interval, support flag and regime warnings.
///
/// # Errors
///
/// Any error of [`fit`], and those of [`low_tail_from_fit`].
pub fn low_tail(
    samples: &[f64],
    censored: &[bool],
    query: &Query,
    basis: IntervalBasis,
) -> Result<LowTail, WeibullError> {
    check_query(query)?;
    let f = fit(samples, censored)?;
    let lik = Likelihood::new(samples, censored)?;
    low_tail_from_fit(&f, &lik, query, basis)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn q(time: f64, area_ratio: f64) -> Query {
        Query {
            time,
            area_ratio,
            t_ox: None,
            layers: None,
        }
    }

    #[test]
    fn chi2_2_is_minus_two_ln_alpha() {
        assert!((CHI2_2_95 + 2.0 * 0.05f64.ln()).abs() < 1e-14);
    }

    #[test]
    fn warnings_fire_by_regime() {
        assert!(regime_warnings(Some(5e-9), Some(1), 2.5).is_empty());
        assert_eq!(
            regime_warnings(Some(1.5e-9), None, 2.5),
            [RegimeWarning::ThinOxide]
        );
        assert_eq!(
            regime_warnings(Some(12e-9), None, 2.5),
            [RegimeWarning::ThickOxide]
        );
        assert_eq!(
            regime_warnings(None, Some(2), 2.5),
            [RegimeWarning::MultilayerStack]
        );
        assert_eq!(
            regime_warnings(None, None, 0.8),
            [RegimeWarning::BetaBelowMeasured]
        );
        assert_eq!(
            regime_warnings(None, None, 11.0),
            [RegimeWarning::BetaAboveMeasured]
        );
    }

    #[test]
    fn rejects_bad_query() {
        let x = [3.1, 0.9, 2.2, 1.7, 2.8, 1.2, 2.0, 1.5];
        for bad in [
            q(0.0, 1.0),
            q(1.0, 0.0),
            q(f64::NAN, 1.0),
            q(1.0, f64::INFINITY),
        ] {
            assert!(low_tail(&x, &[], &bad, IntervalBasis::Profile).is_err());
        }
    }
}
