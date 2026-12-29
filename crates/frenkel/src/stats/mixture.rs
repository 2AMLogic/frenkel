//! Two-mode (intrinsic plus extrinsic) Weibull mixture: censored
//! maximum-likelihood fit with profile-likelihood bounds, and per-mode area
//! scaling (milestone M11). Method, derivations and the measured coverage:
//! `docs/weibull-statistics.md` section 8. Citation marks follow
//! `CONTRIBUTING.md` ("Citation marks").
//!
//! # Model
//!
//! The **sample mixture** `F(t) = (1-p) F_i(t) + p F_e(t)`: a fraction `p` of
//! the samples carries the extrinsic mechanism, the rest the intrinsic one,
//! each a two-parameter Weibull ([`weibull::Weibull`]). The extrinsic mode is
//! the one with the **smaller scale** `η`; this fixes the label switching of
//! the mixture likelihood (the likelihood is invariant under swapping the two
//! modes and `p ↔ 1-p`).
//!
//! # Fit
//!
//! The censored log-likelihood is `Σ_fail ln f(x) + Σ_cens ln S(x)` with the
//! mixture density `f` and survival `S`. It is maximised by EM (the standard
//! algorithm for mixtures; A. P. Dempster, N. M. Laird and D. B. Rubin, *J.
//! R. Stat. Soc. B* 39, 1 (1977), and G. McLachlan and D. Peel, *Finite
//! Mixture Models*, Wiley 2000, both \[unchecked\]). With latent mode labels
//! the E-step weights are `w_k = π_k f_k / f` for a failure and
//! `π_k S_k / S` for a censored value, and the M-step is a *weighted*
//! censored Weibull fit per mode (`p` is the mean weight). The weighted
//! profile score for `β` has the same form as the unweighted one in
//! `docs/weibull-statistics.md` section 2 \[textbook\]; with unit weights it
//! is the score `weibull::fit` solves. It is strictly increasing in `β`, so
//! the root is found by [`bisect`] on `ln β`, as there.
//!
//! The mixture likelihood is **unbounded** (a mode with `β → ∞` centred on one
//! observation), so a fit is accepted only if every mode carries at least
//! [`MIN_EFFECTIVE_FAILURES`] failures' worth of weight, and `β` is kept in
//! `[`[`BETA_MIN`]`, `[`BETA_MAX`]`]`. EM is started from a fixed grid of
//! splits of the sorted sample ([`SPLITS`]); the accepted fit of highest
//! likelihood wins. There is no random number in the estimator.
//!
//! # Bounds
//!
//! 95 % profile-likelihood bounds on each of the five parameters, as in
//! [`weibull::fit`]: the set of values whose profile log-likelihood is within
//! `χ²₁(0.95)/2` of the maximum, the profile being maximised by EM with the
//! parameter held fixed, warm-started at the fit. `p` is searched on the logit
//! scale, `β` and `η` on the log scale. Wilks' theorem does **not** hold when
//! the parameter sits on the boundary of the parameter space (`p = 0` or `1`,
//! where the other mode is unidentified): D. Self and K.-Y. Liang, *J. Am.
//! Stat. Assoc.* 82, 605 (1987) \[unchecked\]. [`BimodalFit::bounds_regular`] is
//! `false` whenever a bound is unbounded (`0`, `1` or `+∞`), and is the
//! flag a caller must read before trusting the intervals.
//!
//! # Not bimodal
//!
//! [`fit_bimodal`] returns [`MixtureError::NotBimodal`], carrying the
//! one-Weibull fit, unless the mixture beats it by AIC
//! (`AIC = 2k - 2 ln L`, `k = 5` against `2`; the criterion of
//! [`crate::stats::model_selection`]) *and* the fit is accepted as above.
//!
//! # Area scaling
//!
//! [`scale_modes_to_area`]: each mode follows the weakest-link rule of
//! `docs/weibull-statistics.md` section 5, and the extrinsic weight follows
//! the Poisson argument for defects, `p' = 1 - (1-p)^r` for `r = A2/A1`
//! (see section 8 of the note). The weight rule is an **assumed model**
//! (derived there under the sample-mixture reading, not traced to a paper);
//! the competing-risks form `1-F = (1-F_i)(1-F_e)` is a different model and is
//! not offered.

use core::fmt;

use crate::numerics::{bisect, expand_bracket, saturate_inf};
use crate::stats::weibull::{
    self, scale_cdf_to_area, Interval, Weibull, WeibullError, WeibullFit, CHI2_1_95,
};

/// Smallest `β` an EM step may return.
pub const BETA_MIN: f64 = 0.05;
/// Largest `β` an EM step may return (bounds the otherwise unbounded
/// likelihood).
pub const BETA_MAX: f64 = 100.0;
/// A fit is accepted only if each mode has at least this much failure weight.
pub const MIN_EFFECTIVE_FAILURES: f64 = 2.0;
/// Fewest failures [`fit_bimodal`] accepts: two modes of two failures each,
/// with room to tell them apart.
pub const MIN_FAILURES: usize = 8;
/// Quantiles at which the sorted sample is split to start EM: values below
/// the quantile start as extrinsic.
pub const SPLITS: [f64; 4] = [0.1, 0.2, 0.35, 0.5];
/// Soft initial weight given to the side of a split a value is not on.
const INIT_SOFT: f64 = 0.05;
/// EM iteration cap for the point estimate.
const MAX_EM: usize = 3000;
/// EM stops when the log-likelihood gains less than this in one iteration.
const EM_TOL: f64 = 1e-10;
/// Looser EM tolerance for a profile evaluation (it is only compared with a
/// threshold, and bisection is stopped at [`TOL_BOUND`]).
const EM_TOL_PROFILE: f64 = 1e-8;
/// Tolerance of the `ln β` root inside an M-step.
const TOL_M: f64 = 1e-10;
/// Absolute tolerance on `ln x` in [`ScaledModes::quantile`].
const TOL_QUANTILE: f64 = 1e-12;
/// Absolute tolerance on a bound in its search variable.
const TOL_BOUND: f64 = 1e-5;
const MAX_ITER: usize = 200;
/// Longest distance searched for a bound, in `ln` (or logit) units.
const MAX_SPAN: f64 = 12.0;

/// Error from [`fit_bimodal`] and [`scale_modes_to_area`].
#[derive(Debug, Clone, PartialEq)]
pub enum MixtureError {
    /// The single-Weibull machinery refused the input (length mismatch,
    /// invalid sample, all censored, ...).
    Weibull(WeibullError),
    /// Fewer than [`MIN_FAILURES`] failures.
    TooFewFailures {
        /// Failures given.
        failures: usize,
    },
    /// The data do not support two modes; the one-Weibull fit is attached.
    NotBimodal(Box<NotBimodal>),
    /// A scalar argument is outside its domain.
    InvalidArgument(&'static str),
}

impl fmt::Display for MixtureError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Weibull(e) => write!(f, "{e}"),
            Self::TooFewFailures { failures } => {
                write!(f, "{failures} failures, need at least {MIN_FAILURES}")
            }
            Self::NotBimodal(n) => write!(f, "not bimodal: {}", n.reason),
            Self::InvalidArgument(what) => write!(f, "invalid argument: {what}"),
        }
    }
}

impl std::error::Error for MixtureError {}

impl From<WeibullError> for MixtureError {
    fn from(e: WeibullError) -> Self {
        Self::Weibull(e)
    }
}

/// Why a sample is reported as not bimodal.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum NotBimodalReason {
    /// No EM start gave a fit in which both modes carry
    /// [`MIN_EFFECTIVE_FAILURES`] of weight.
    NoAdmissibleFit,
    /// The mixture does not lower the AIC below the one-Weibull fit's.
    SelectionPrefersSingle,
}

impl fmt::Display for NotBimodalReason {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::NoAdmissibleFit => "no fit with two identifiable modes",
            Self::SelectionPrefersSingle => "one Weibull is preferred by AIC",
        })
    }
}

/// The payload of [`MixtureError::NotBimodal`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct NotBimodal {
    /// The reason.
    pub reason: NotBimodalReason,
    /// The one-Weibull fit of the same sample, to report instead.
    pub single: WeibullFit,
    /// AIC of the one-Weibull fit.
    pub single_aic: f64,
    /// AIC of the best admissible mixture, if there was one.
    pub mixture_aic: Option<f64>,
}

/// A fitted two-mode mixture. The extrinsic mode has the smaller scale.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct BimodalFit {
    /// Extrinsic fraction `p`.
    pub p: f64,
    /// Intrinsic mode `(β_i, η_i)`.
    pub intrinsic: Weibull,
    /// Extrinsic mode `(β_e, η_e)`, `η_e < η_i`.
    pub extrinsic: Weibull,
    /// 95 % profile bounds on `p`.
    pub p_bounds: Interval,
    /// 95 % profile bounds on `β_i`.
    pub beta_i_bounds: Interval,
    /// 95 % profile bounds on `η_i`.
    pub eta_i_bounds: Interval,
    /// 95 % profile bounds on `β_e`.
    pub beta_e_bounds: Interval,
    /// 95 % profile bounds on `η_e`.
    pub eta_e_bounds: Interval,
    /// `false` when any bound is unbounded (`p` side `0`/`1`, `β` or `η` side
    /// `0`/`+∞`): Wilks' theorem is then not established and the intervals
    /// must not be read as 95 % intervals.
    pub bounds_regular: bool,
    /// `true` when the data bound a side of some `β` or `η` but the bound is
    /// outside the floating-point range, so its interval holds `0` or `+∞`
    /// there although that side is not unbounded.
    pub bounds_out_of_range: bool,
    /// Maximised log-likelihood (density form, as `WeibullFit`).
    pub log_likelihood: f64,
    /// AIC of this fit, `10 - 2 ln L`.
    pub aic: f64,
    /// AIC of the one-Weibull fit of the same sample.
    pub single_aic: f64,
    /// Observations, censored included.
    pub n: usize,
    /// Failures.
    pub failures: usize,
}

impl BimodalFit {
    /// The mixture CDF `(1-p) F_i(x) + p F_e(x)`.
    #[must_use]
    pub fn cdf(&self, x: f64) -> f64 {
        mixture_cdf(self.p, &self.intrinsic, &self.extrinsic, x)
    }

    /// The five parameters `(p, β_i, η_i, β_e, η_e)`.
    #[must_use]
    pub fn parameters(&self) -> (f64, f64, f64, f64, f64) {
        (
            self.p,
            self.intrinsic.beta,
            self.intrinsic.eta,
            self.extrinsic.beta,
            self.extrinsic.eta,
        )
    }
}

fn mixture_cdf(p: f64, intrinsic: &Weibull, extrinsic: &Weibull, x: f64) -> f64 {
    (1.0 - p) * intrinsic.cdf(x) + p * extrinsic.cdf(x)
}

/// The mixture of [`scale_modes_to_area`]: weight and both modes at the new
/// area.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ScaledModes {
    /// Area ratio `r = A2/A1` applied.
    pub area_ratio: f64,
    /// Extrinsic weight `p' = 1 - (1-p)^r`.
    pub p: f64,
    /// Intrinsic mode at `A2`.
    pub intrinsic: Weibull,
    /// Extrinsic mode at `A2`.
    pub extrinsic: Weibull,
}

impl ScaledModes {
    /// The combined curve rebuilt from the two scaled modes,
    /// `(1-p') F_i' + p' F_e'`.
    #[must_use]
    pub fn cdf(&self, x: f64) -> f64 {
        mixture_cdf(self.p, &self.intrinsic, &self.extrinsic, x)
    }

    /// Inverse of [`ScaledModes::cdf`]: the value `x` with `cdf(x) = level`.
    ///
    /// The mixture CDF is a weighted mean of the two mode CDFs, so the root
    /// lies between the two modes' quantiles at `level`; it is bisected there
    /// on `ln x`, to a relative tolerance of `1e-12`. The residual is the
    /// one of log tail sums `ln P - ln N`, where `cdf(x) - level = P - N`, not
    /// `cdf(x) - level` itself, which
    /// rounds to zero over a range of `x` between well separated modes.
    ///
    /// # Errors
    ///
    /// [`MixtureError::InvalidArgument`] unless `level` is in `(0, 1)` and the
    /// two mode quantiles are positive and finite.
    pub fn quantile(&self, level: f64) -> Result<f64, MixtureError> {
        if !(level > 0.0 && level < 1.0) {
            return Err(MixtureError::InvalidArgument(
                "quantile level must be in (0, 1)",
            ));
        }
        let (a, b) = (
            self.intrinsic.quantile(level),
            self.extrinsic.quantile(level),
        );
        let (lo, hi) = (a.min(b), a.max(b));
        if !(lo > 0.0 && hi.is_finite()) {
            return Err(MixtureError::InvalidArgument(
                "mode quantile is outside the floating-point range",
            ));
        }
        let g = |t: f64| self.quantile_residual(t, level);
        let (t_lo, t_hi) = (lo.ln(), hi.ln());
        // Rounding can leave no sign change when an end is itself the root
        // (equal modes, or a weight of 0 or 1).
        if g(t_lo) >= 0.0 {
            return Ok(lo);
        }
        if g(t_hi) <= 0.0 {
            return Ok(hi);
        }
        bisect(g, t_lo, t_hi, TOL_QUANTILE, MAX_ITER)
            .map(f64::exp)
            .map_err(|_| MixtureError::InvalidArgument("quantile root search failed"))
    }

    /// `ln P - ln N` at `ln x = t`, where `cdf(x) - level = P - N` with `P`,
    /// `N` non-negative: increasing in `t`, with the sign of
    /// `cdf(x) - level`, saturated to the finite range.
    ///
    /// Each mode enters by the smaller of its two tails, `π F` or
    /// `π - π S`, and the constants left over are collected with `level`
    /// first. So a small tail is never added to a number near one, and at
    /// `p' = level = 1/2` the root is `F_i(x) = S_e(x)` itself. The terms are
    /// summed as logarithms, so tails below the floating-point range still
    /// count.
    fn quantile_residual(&self, t: f64, level: f64) -> f64 {
        // `ln` of the smaller tail of a mode, and whether it is the survival.
        let tail = |w: &Weibull| {
            let ln_hazard = w.beta * (t - w.eta.ln());
            let hazard = ln_hazard.exp();
            if hazard > core::f64::consts::LN_2 {
                (-hazard, true)
            } else if hazard < 1e-20 {
                // `F` is the hazard to rounding.
                (ln_hazard, false)
            } else {
                ((-(-hazard).exp_m1()).ln(), false)
            }
        };
        let p = self.p;
        let (ln_i, upper_i) = tail(&self.intrinsic);
        let (ln_e, upper_e) = tail(&self.extrinsic);
        let constant = match (upper_i, upper_e) {
            (false, false) => -level,
            (false, true) => p - level,
            (true, false) => {
                // `1 - p = s + err` exactly.
                let s = 1.0 - p;
                let err = (1.0 - s) - p;
                (s - level) + err
            }
            (true, true) => 1.0 - level,
        };
        // `[P, N]`, each as a logarithm.
        let mut sides = [f64::NEG_INFINITY; 2];
        sides[usize::from(constant < 0.0)] = constant.abs().ln();
        for (ln_term, upper) in [((-p).ln_1p() + ln_i, upper_i), (p.ln() + ln_e, upper_e)] {
            let side = &mut sides[usize::from(upper)];
            *side = ln_add(*side, ln_term);
        }
        (sides[0] - sides[1]).clamp(f64::MIN, f64::MAX)
    }

    /// Scales again by `r2`; equals scaling once by `r1 r2`.
    ///
    /// # Errors
    ///
    /// [`MixtureError::InvalidArgument`] unless `r2` is positive and finite.
    pub fn scaled(&self, r2: f64) -> Result<Self, MixtureError> {
        scale_parts(
            self.p,
            &self.intrinsic,
            &self.extrinsic,
            self.area_ratio * r2,
            r2,
        )
    }
}

/// `ln(e^a + e^b)`.
fn ln_add(a: f64, b: f64) -> f64 {
    let m = a.max(b);
    if m == f64::NEG_INFINITY {
        m
    } else {
        m + ((a - m).exp() + (b - m).exp()).ln()
    }
}

/// Weakest-link area scaling of a fitted mixture to the area ratio
/// `r = A2/A1`: each mode by [`Weibull::scaled_to_area`], the extrinsic
/// weight by `p' = 1 - (1-p)^r`, the curve rebuilt from the scaled modes.
///
/// The weight rule is assumed (module docs, note section 8). Each mode's
/// scaling is the textbook weakest-link rule, and `r = 1` is the identity.
///
/// # Errors
///
/// [`MixtureError::InvalidArgument`] unless `area_ratio` is positive and
/// finite.
pub fn scale_modes_to_area(fit: &BimodalFit, area_ratio: f64) -> Result<ScaledModes, MixtureError> {
    scale_parts(
        fit.p,
        &fit.intrinsic,
        &fit.extrinsic,
        area_ratio,
        area_ratio,
    )
}

fn scale_parts(
    p: f64,
    intrinsic: &Weibull,
    extrinsic: &Weibull,
    total_ratio: f64,
    step_ratio: f64,
) -> Result<ScaledModes, MixtureError> {
    // `scale_cdf_to_area(p, r)` is `1 - (1-p)^r`, the weight rule.
    let p2 = scale_cdf_to_area(p, step_ratio).map_err(invalid_ratio)?;
    Ok(ScaledModes {
        area_ratio: total_ratio,
        p: p2,
        intrinsic: intrinsic
            .scaled_to_area(step_ratio)
            .map_err(invalid_ratio)?,
        extrinsic: extrinsic
            .scaled_to_area(step_ratio)
            .map_err(invalid_ratio)?,
    })
}

fn invalid_ratio(_: WeibullError) -> MixtureError {
    MixtureError::InvalidArgument("area ratio must be positive and finite")
}

// ---------------------------------------------------------------------------
// Likelihood and EM
// ---------------------------------------------------------------------------

#[derive(Debug, Clone, Copy)]
struct Params {
    p: f64,
    /// `[intrinsic, extrinsic]`, each `(β, ln η)`.
    mode: [(f64, f64); 2],
}

/// Which parameter a profile holds fixed. Mode index `0` is the first mode
/// slot (intrinsic), `1` the second (extrinsic).
#[derive(Debug, Clone, Copy, PartialEq)]
enum Fixed {
    P(f64),
    Beta(usize, f64),
    LnEta(usize, f64),
}

struct Sample {
    ln_x: Vec<f64>,
    failed: Vec<bool>,
    n: usize,
}

impl Sample {
    fn new(samples: &[f64], censored: &[bool]) -> Self {
        Self {
            ln_x: samples.iter().map(|x| x.ln()).collect(),
            failed: (0..samples.len())
                .map(|i| !censored.get(i).copied().unwrap_or(false))
                .collect(),
            n: samples.len(),
        }
    }

    /// `ln f_k(x)` for a failure, `ln S_k(x)` for a censored value, in mode
    /// `(β, ln η)`.
    fn ln_term(&self, j: usize, beta: f64, ln_eta: f64) -> f64 {
        let z = self.ln_x[j] - ln_eta;
        let hazard = (beta * z).exp();
        if self.failed[j] {
            beta.ln() + beta * z - self.ln_x[j] - hazard
        } else {
            -hazard
        }
    }

    /// Log-likelihood and, when `w` is given, the extrinsic-slot
    /// responsibilities (`w[j]` is the weight of mode slot 1).
    fn loglik(&self, q: &Params, mut w: Option<&mut Vec<f64>>) -> f64 {
        let (lp0, lp1) = ((1.0 - q.p).ln(), q.p.ln());
        let mut total = 0.0;
        if let Some(w) = w.as_deref_mut() {
            w.clear();
        }
        for j in 0..self.n {
            let a0 = lp0 + self.ln_term(j, q.mode[0].0, q.mode[0].1);
            let a1 = lp1 + self.ln_term(j, q.mode[1].0, q.mode[1].1);
            let m = a0.max(a1);
            let lse = if m == f64::NEG_INFINITY {
                m
            } else {
                m + ((a0 - m).exp() + (a1 - m).exp()).ln()
            };
            total += lse;
            if let Some(w) = w.as_deref_mut() {
                w.push(if lse == f64::NEG_INFINITY {
                    0.5
                } else {
                    (a1 - lse).exp()
                });
            }
        }
        saturate_inf(total)
    }

    /// Weighted failure mass `Σ_fail w`.
    fn failure_mass(&self, w: &[f64]) -> f64 {
        self.failed
            .iter()
            .zip(w)
            .filter(|(&f, _)| f)
            .map(|(_, &w)| w)
            .sum()
    }

    /// Weighted censored Weibull M-step with weights `w` on every value.
    /// `fixed_beta` / `fixed_ln_eta` hold one parameter. `None` if the weight
    /// carries no failure (the mode is not updated).
    fn m_step(
        &self,
        w: &[f64],
        fixed_beta: Option<f64>,
        fixed_ln_eta: Option<f64>,
    ) -> Option<(f64, f64)> {
        let r = self.failure_mass(w);
        if r < 1e-12 {
            return None;
        }
        let ln_max = self.ln_x.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        let sum_y_fail: f64 = (0..self.n)
            .filter(|&j| self.failed[j])
            .map(|j| w[j] * (self.ln_x[j] - ln_max))
            .sum();
        let d = -sum_y_fail / r;
        let (lo, hi) = (BETA_MIN.ln(), BETA_MAX.ln());
        let beta = if let Some(b) = fixed_beta {
            b
        } else if let Some(ln_eta) = fixed_ln_eta {
            // ∂ℓ/∂β at fixed η, strictly decreasing in β.
            let score = |t: f64| {
                let beta = t.exp();
                let mut s = r / beta;
                for ((&lx, &wj), &fail) in self.ln_x.iter().zip(w).zip(&self.failed) {
                    let z = lx - ln_eta;
                    if fail {
                        s += wj * z;
                    }
                    s -= wj * z * (beta * z).exp();
                }
                saturate_inf(s)
            };
            root_in(score, lo, hi, false)
        } else {
            // Weighted profile score, strictly increasing in β.
            let score = |t: f64| {
                let beta = t.exp();
                let (mut a, mut b) = (0.0, 0.0);
                for (&lx, &wj) in self.ln_x.iter().zip(w) {
                    let y = lx - ln_max;
                    let e = wj * (beta * y).exp();
                    a += e;
                    b += y * e;
                }
                saturate_inf(b / a + d - 1.0 / beta)
            };
            root_in(score, lo, hi, true)
        };
        let ln_eta = match fixed_ln_eta {
            Some(v) => v,
            None => {
                let mut a = 0.0;
                for (&lx, &wj) in self.ln_x.iter().zip(w) {
                    a += wj * (beta * (lx - ln_max)).exp();
                }
                ln_max + (a / r).ln() / beta
            }
        };
        Some((beta, ln_eta))
    }

    /// One EM run from `start`, holding `fixed` if given. Returns the final
    /// parameters, log-likelihood and the extrinsic-slot failure mass and
    /// intrinsic-slot failure mass.
    fn em(&self, start: Params, fixed: Option<Fixed>, tol: f64) -> (Params, f64, [f64; 2]) {
        let mut q = start;
        let mut w = Vec::with_capacity(self.n);
        let mut w0 = vec![0.0; self.n];
        let mut ll = self.loglik(&q, Some(&mut w));
        for _ in 0..MAX_EM {
            // M-step from the weights of the current parameters.
            let n = self.n as f64;
            let p = match fixed {
                Some(Fixed::P(v)) => v,
                _ => (w.iter().sum::<f64>() / n).clamp(1e-12, 1.0 - 1e-12),
            };
            for (a, b) in w0.iter_mut().zip(&w) {
                *a = 1.0 - b;
            }
            let fb = |k: usize| match fixed {
                Some(Fixed::Beta(m, v)) if m == k => Some(v),
                _ => None,
            };
            let fe = |k: usize| match fixed {
                Some(Fixed::LnEta(m, v)) if m == k => Some(v),
                _ => None,
            };
            let m0 = self.m_step(&w0, fb(0), fe(0)).unwrap_or(q.mode[0]);
            let m1 = self.m_step(&w, fb(1), fe(1)).unwrap_or(q.mode[1]);
            q = Params { p, mode: [m0, m1] };
            let new = self.loglik(&q, Some(&mut w));
            let gain = new - ll;
            ll = new;
            if gain.abs() < tol {
                break;
            }
        }
        let m1 = self.failure_mass(&w);
        let total_failures = self.failed.iter().filter(|&&f| f).count() as f64;
        (q, ll, [total_failures - m1, m1])
    }
}

/// Root of a monotone `g` of `t` in `[lo, hi]`; `increasing` is its
/// direction. The end of the interval is returned if there is no sign change
/// (the constrained maximiser sits at the cap).
fn root_in<F: FnMut(f64) -> f64>(mut g: F, lo: f64, hi: f64, increasing: bool) -> f64 {
    let (glo, ghi) = (g(lo), g(hi));
    let (neg_lo, neg_hi) = (glo < 0.0, ghi < 0.0);
    if neg_lo == neg_hi {
        // No sign change: the maximiser is at the end the sign points to.
        return if neg_lo == increasing { hi } else { lo }.exp();
    }
    bisect(g, lo, hi, TOL_M, MAX_ITER).map_or(f64::NAN, f64::exp)
}

/// Failures `x` below `quantile` of the sorted sample start in slot 1
/// (extrinsic); the rest in slot 0. Returns starting responsibilities.
fn initial_weights(sample: &Sample, order: &[usize], quantile: f64) -> Vec<f64> {
    let cut = ((quantile * sample.n as f64).round() as usize).clamp(1, sample.n - 1);
    let mut w = vec![INIT_SOFT; sample.n];
    for &j in &order[..cut] {
        w[j] = 1.0 - INIT_SOFT;
    }
    w
}

fn params_from_weights(sample: &Sample, w: &[f64]) -> Option<Params> {
    let w0: Vec<f64> = w.iter().map(|x| 1.0 - x).collect();
    let n = sample.n as f64;
    let m0 = sample.m_step(&w0, None, None)?;
    let m1 = sample.m_step(w, None, None)?;
    if !(m0.0.is_finite() && m0.1.is_finite() && m1.0.is_finite() && m1.1.is_finite()) {
        return None;
    }
    Some(Params {
        p: (w.iter().sum::<f64>() / n).clamp(1e-12, 1.0 - 1e-12),
        mode: [m0, m1],
    })
}

/// AIC `2k - 2 ln L` (the criterion of
/// [`crate::stats::model_selection::StressFit::aic`]).
fn aic(k: usize, log_likelihood: f64) -> f64 {
    2.0 * k as f64 - 2.0 * log_likelihood
}

/// Maximum-likelihood fit of a two-mode Weibull mixture to a sample that may
/// be right-censored, with 95 % profile-likelihood bounds and a model
/// selection against one Weibull. `censored` is as in [`weibull::fit`].
///
/// Deterministic: no random number, a fixed grid of starts ([`SPLITS`]).
///
/// # Errors
///
/// - [`MixtureError::Weibull`] for the input errors of [`weibull::fit`]
///   (length mismatch, invalid sample, all censored, degenerate);
/// - [`MixtureError::TooFewFailures`] below [`MIN_FAILURES`] failures;
/// - [`MixtureError::NotBimodal`] when the data do not support two modes
///   (carries the one-Weibull fit).
pub fn fit_bimodal(samples: &[f64], censored: &[bool]) -> Result<BimodalFit, MixtureError> {
    let single = weibull::fit(samples, censored)?;
    if single.failures < MIN_FAILURES {
        return Err(MixtureError::TooFewFailures {
            failures: single.failures,
        });
    }
    let sample = Sample::new(samples, censored);
    let single_aic = aic(2, single.log_likelihood);
    let not_bimodal = |reason, mixture_aic| {
        MixtureError::NotBimodal(Box::new(NotBimodal {
            reason,
            single,
            single_aic,
            mixture_aic,
        }))
    };

    let mut order: Vec<usize> = (0..sample.n).collect();
    order.sort_by(|&a, &b| sample.ln_x[a].total_cmp(&sample.ln_x[b]));

    let mut best: Option<(Params, f64)> = None;
    for &q in &SPLITS {
        let w = initial_weights(&sample, &order, q);
        let Some(start) = params_from_weights(&sample, &w) else {
            continue;
        };
        let (fit, ll, mass) = sample.em(start, None, EM_TOL);
        let admissible = ll.is_finite()
            && mass.iter().all(|&m| m >= MIN_EFFECTIVE_FAILURES)
            && fit.mode.iter().all(|m| m.0.is_finite() && m.1.is_finite());
        if admissible && best.is_none_or(|(_, b)| ll > b) {
            best = Some((fit, ll));
        }
    }
    let Some((mut q, ll)) = best else {
        return Err(not_bimodal(NotBimodalReason::NoAdmissibleFit, None));
    };
    let mixture_aic = aic(5, ll);
    if mixture_aic >= single_aic {
        return Err(not_bimodal(
            NotBimodalReason::SelectionPrefersSingle,
            Some(mixture_aic),
        ));
    }
    // Label rule: the extrinsic mode (slot 1) has the smaller scale.
    if q.mode[1].1 > q.mode[0].1 {
        q.mode.swap(0, 1);
        q.p = 1.0 - q.p;
    }
    // Bounds are computed on the slot layout [intrinsic, extrinsic] (slot 1 is
    // the extrinsic mode and carries `p`).
    let threshold = ll - 0.5 * CHI2_1_95;
    let profile = |fixed: Fixed| -> f64 {
        let mut s = q;
        match fixed {
            Fixed::P(v) => s.p = v,
            Fixed::Beta(k, v) => s.mode[k].0 = v,
            Fixed::LnEta(k, v) => s.mode[k].1 = v,
        }
        sample.em(s, Some(fixed), EM_TOL_PROFILE).1
    };

    let logit = |p: f64| (p / (1.0 - p)).ln();
    let expit = |s: f64| 1.0 / (1.0 + (-s).exp());
    // Set by a `β` or `η` side that is bounded but not representable; `p` is
    // not concerned, its ends `0` and `1` are its limits.
    let mut out_of_range = false;
    let mut positive = |t0: f64, f: &mut dyn FnMut(f64) -> f64| {
        search_bounds(
            t0,
            0.1,
            f,
            |t| {
                let bound = t.exp();
                out_of_range |= !(bound > 0.0 && bound.is_finite());
                bound
            },
            (0.0, f64::INFINITY),
        )
    };
    let p_bounds = search_bounds(
        logit(q.p),
        0.5,
        |s| profile(Fixed::P(expit(s))) - threshold,
        expit,
        (0.0, 1.0),
    );
    let beta_i = positive(q.mode[0].0.ln(), &mut |t| {
        profile(Fixed::Beta(0, t.exp())) - threshold
    });
    let eta_i = positive(q.mode[0].1, &mut |t| {
        profile(Fixed::LnEta(0, t)) - threshold
    });
    let beta_e = positive(q.mode[1].0.ln(), &mut |t| {
        profile(Fixed::Beta(1, t.exp())) - threshold
    });
    let eta_e = positive(q.mode[1].1, &mut |t| {
        profile(Fixed::LnEta(1, t)) - threshold
    });
    let regular = p_bounds.lower > 0.0
        && p_bounds.upper < 1.0
        && [beta_i, eta_i, beta_e, eta_e]
            .iter()
            .all(|b| b.lower > 0.0 && b.upper.is_finite());

    Ok(BimodalFit {
        p: q.p,
        intrinsic: Weibull {
            beta: q.mode[0].0,
            eta: q.mode[0].1.exp(),
        },
        extrinsic: Weibull {
            beta: q.mode[1].0,
            eta: q.mode[1].1.exp(),
        },
        p_bounds,
        beta_i_bounds: beta_i,
        eta_i_bounds: eta_i,
        beta_e_bounds: beta_e,
        eta_e_bounds: eta_e,
        bounds_regular: regular,
        bounds_out_of_range: out_of_range,
        log_likelihood: ll,
        aic: mixture_aic,
        single_aic,
        n: samples.len(),
        failures: single.failures,
    })
}

/// Two-sided bound search on the variable `t0` (the estimate), where `f(t)` is
/// profile log-likelihood minus threshold (positive at `t0`). `map` takes the
/// search variable to the parameter; a side with no sign change within
/// [`MAX_SPAN`] is reported as `limits` (`(0, +∞)` or `(0, 1)`).
fn search_bounds<F, M>(t0: f64, step: f64, mut f: F, mut map: M, limits: (f64, f64)) -> Interval
where
    F: FnMut(f64) -> f64,
    M: FnMut(f64) -> f64,
{
    let mut side = |dir: f64, limit: f64| -> f64 {
        match expand_bracket(&mut f, t0, true, dir, step, MAX_SPAN) {
            Some((a, b)) => bisect(&mut f, a, b, TOL_BOUND, MAX_ITER).map_or(limit, &mut map),
            None => limit,
        }
    };
    Interval {
        lower: side(-1.0, limits.0),
        upper: side(1.0, limits.1),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn quantile_sample(p: f64, e: Weibull, i: Weibull, n: usize) -> Vec<f64> {
        // A deterministic closed-form mixture: the n quantiles of the CDF.
        (0..n)
            .map(|k| {
                let u = (k as f64 + 0.5) / n as f64;
                invert(p, &e, &i, u)
            })
            .collect()
    }

    fn invert(p: f64, e: &Weibull, i: &Weibull, u: f64) -> f64 {
        let (mut lo, mut hi) = (1e-12_f64, 1e6_f64);
        for _ in 0..200 {
            let m = (lo * hi).sqrt();
            if mixture_cdf(p, i, e, m) < u {
                lo = m;
            } else {
                hi = m;
            }
        }
        (lo * hi).sqrt()
    }

    #[test]
    fn unit_weights_reproduce_the_single_weibull_fit() {
        let x = [3.1, 0.9, 2.2, 1.7, 2.8, 1.2, 2.0, 1.5];
        let c = [false, false, true, false, true, false, false, false];
        let single = weibull::fit(&x, &c).unwrap();
        let s = Sample::new(&x, &c);
        let (beta, ln_eta) = s.m_step(&[1.0; 8], None, None).unwrap();
        assert!((beta - single.beta).abs() < 1e-8 * single.beta);
        assert!((ln_eta.exp() - single.eta).abs() < 1e-8 * single.eta);
    }

    #[test]
    fn mixture_loglik_at_p_zero_is_the_single_loglik() {
        let x = [3.1, 0.9, 2.2, 1.7, 2.8, 1.2, 2.0, 1.5];
        let single = weibull::fit(&x, &[]).unwrap();
        let s = Sample::new(&x, &[]);
        let q = Params {
            p: 1e-300,
            mode: [(single.beta, single.eta.ln()), (3.0, 0.0)],
        };
        assert!((s.loglik(&q, None) - single.log_likelihood).abs() < 1e-9);
    }

    #[test]
    fn closed_form_mixture_is_recovered() {
        let e = Weibull::new(1.5, 1.0).unwrap();
        let i = Weibull::new(4.0, 10.0).unwrap();
        let x = quantile_sample(0.25, e, i, 200);
        let f = fit_bimodal(&x, &[]).unwrap();
        assert!(f.extrinsic.eta < f.intrinsic.eta);
        assert!(f.p_bounds.contains(0.25), "{:?}", f.p_bounds);
        assert!(f.eta_e_bounds.contains(1.0));
        assert!(f.eta_i_bounds.contains(10.0));
        assert!(f.aic < f.single_aic);
    }

    #[test]
    fn single_weibull_sample_is_not_bimodal() {
        let w = Weibull::new(3.0, 5.0).unwrap();
        let x: Vec<f64> = (0..60)
            .map(|k| w.quantile((k as f64 + 0.5) / 60.0))
            .collect();
        match fit_bimodal(&x, &[]) {
            Err(MixtureError::NotBimodal(n)) => assert!(n.single.beta > 0.0),
            other => panic!("expected NotBimodal, got {other:?}"),
        }
    }

    #[test]
    fn scaled_quantile_inverts_the_scaled_cdf() {
        let e = Weibull::new(1.5, 1.0).unwrap();
        let i = Weibull::new(4.0, 10.0).unwrap();
        for p in [0.0, 0.25, 1.0] {
            for r in [1e-3, 1.0, 1e3] {
                let s = scale_parts(p, &i, &e, r, r).unwrap();
                for u in [1e-6, 0.01, 0.25, 0.632, 0.99] {
                    let x = s.quantile(u).unwrap();
                    assert!((s.cdf(x) - u).abs() < 1e-9 * u.max(1e-3), "{p} {r} {u}");
                }
            }
        }
        // Weight zero: the intrinsic mode's own quantile.
        let s = scale_parts(0.0, &i, &e, 1.0, 1.0).unwrap();
        assert!((s.quantile(0.5).unwrap() / i.quantile(0.5) - 1.0).abs() < 1e-9);
        for bad in [0.0, 1.0, -0.1, f64::NAN] {
            assert!(s.quantile(bad).is_err());
        }
    }

    #[test]
    fn quantile_between_separated_modes_keeps_both_tails() {
        // Two equal clusters a factor 1000 apart: between them the CDF
        // rounds to 0.5. The reference is the fitted modes evaluated in
        // 80-digit arithmetic.
        let w = Weibull::new(8.0, 1.0).unwrap();
        let low: Vec<f64> = (0..32)
            .map(|k| w.quantile((f64::from(k) + 0.5) / 32.0))
            .collect();
        let x: Vec<f64> = low
            .iter()
            .copied()
            .chain(low.iter().map(|v| 1000.0 * v))
            .collect();
        let fit = fit_bimodal(&x, &[]).unwrap();
        let s = scale_modes_to_area(&fit, 1.0).unwrap();
        let q = s.quantile(0.5).unwrap();
        assert!((q / 1.623_072_457 - 1.0).abs() < 1e-8, "{q}");

        // Both tails far below the floating-point range: at equal weights
        // `F_i = S_e`, here `x^100 = 100 ln(1e6 / x)`.
        let e = Weibull::new(100.0, 1.0).unwrap();
        let i = Weibull::new(100.0, 1e6).unwrap();
        let s = scale_parts(0.5, &i, &e, 1.0, 1.0).unwrap();
        let want = (0..50).fold(1.0_f64, |x, _| (100.0 * (1e6 / x).ln()).powf(0.01));
        let q = s.quantile(0.5).unwrap();
        assert!((q / want - 1.0).abs() < 1e-11, "{q} {want}");
    }

    #[test]
    fn too_few_failures_and_all_censored_are_refused() {
        let x = [1.0, 2.0, 3.0, 4.0, 5.0];
        assert!(matches!(
            fit_bimodal(&x, &[]),
            Err(MixtureError::TooFewFailures { failures: 5 })
        ));
        assert!(matches!(
            fit_bimodal(&x, &[true; 5]),
            Err(MixtureError::Weibull(WeibullError::AllCensored))
        ));
    }
}
