//! Model selection among the four M2 rate laws by AIC and BIC on synthetic
//! censored data (milestone M11, clause (b), `docs/roadmap.md`), and the text
//! of `docs/reports/m11-model-selection.md`.
//!
//! # The stress-dependent fit
//!
//! A sample is a set of failure or right-censoring times `t_i`, each taken at
//! a stress covariate `x_i` (a function `g` of the voltage). The model is a
//! Weibull whose scale moves with the covariate and whose shape does not,
//! the separable case of `comparison.rs`:
//!
//! ```text
//! F(t | x) = 1 - exp(-(t / η(x))^β),     ln η(x) = a + b x
//! ```
//!
//! [`fit`] maximises the censored log-likelihood (density form, including the
//! `-Σ ln t` of the failures, so a one-level fit equals
//! [`crate::stats::weibull::fit`])
//!
//! ```text
//! ℓ = r ln β + Σ_fail [β (ln t_i - a - b x_i) - ln t_i] - Σ_all exp(β (ln t_i - a - b x_i))
//! ```
//!
//! over `(β, a, b)`, `r` being the number of failures. In the parameters
//! `(β, βa, βb)` the log-likelihood is concave (a linear form inside `-exp`
//! and `r ln β`), so the maximum is unique when it exists. It is found by
//! nested one-dimensional bisection ([`crate::numerics::bisect`]), not by a
//! general optimiser:
//!
//! 1. For fixed `(β, b)` the score in `a` is solved in closed form,
//!    `exp(βa) = Σ exp(β ln t_i - βb x_i) / r`.
//! 2. For fixed `β` the score in `b` is `r · mean_w(u) - Σ_fail u_i`, where
//!    `u` is the covariate rescaled to `[0, 1]` and `mean_w` is its mean under
//!    the weights `exp(-βb u_i) Σ_(level) exp(β ln t_i)`. It decreases in
//!    `b`, so it has one root.
//! 3. The profile score of `β` (envelope theorem) decreases in `β`; its root
//!    is the maximum-likelihood shape.
//!
//! Observations are grouped by exact covariate value (a stress *level*), so
//! each evaluation costs `O(levels)` after one `O(n)` pass per `β`.
//!
//! **Errors are returned, never dropped.** A level with no failure
//! ([`FitError::LevelAllCensored`]) is an error, which also covers a sample
//! whose failures sit at one level only (then `b` is not identified), and a
//! sample with no finite maximum is [`FitError::Degenerate`].
//!
//! # AIC and BIC
//!
//! `AIC = 2k - 2 ln L` and `BIC = k ln n - 2 ln L` with `k` the number of fitted
//! parameters (`β`, `a`, `b`: three, or two for one level where `b` drops out)
//! and `n` the number of observations **including censored ones**. The
//! formulas are standard \[textbook\]; the sources are Akaike, *IEEE Trans.
//! Autom. Control* 19, 716 (1974) (**\[abstract\]**) and Schwarz, *Ann. Stat.*
//! 6, 461 (1978), doi:10.1214/aos/1176344136 (**\[read\]**). Schwarz (p. 461)
//! chooses the model with the largest `ln M_j - (1/2) k_j ln n`, `M_j` being
//! the maximised likelihood and `k_j` the dimension of model `j`; times `-2`
//! that is `BIC = k ln n - 2 ln L`, the form used here. The lower value wins.
//!
//! **The convention for `n` is an assumption beyond Schwarz.** His result is
//! for independent, identically distributed observations from an
//! exponential-family density (pp. 461-462) and says nothing about censored
//! data, or about whether `n` should count all units or only failures. Taking
//! `n` as all observations is this module's choice, not the paper's.
//!
//! **In this design AIC and BIC rank the candidates identically.** Every
//! candidate has the same `k` and the same `n`, so the two criteria differ from
//! `-2 ln L` by the same constant. The report gives both columns because the
//! roadmap asks for both. No extra parameter is added to separate them.
//!
//! # The study
//!
//! Each cell is a generating law, a stress range (ratio of the highest to the
//! lowest voltage) and a sample size per level. Three stress levels are spaced
//! geometrically about [`ANCHOR_VOLTAGE`], which is also the voltage at which
//! [`AnchoredLaws`] matches the four laws' local log-slope. The Weibull scale
//! at each level is `η = η_ref λ(V_s) / λ(V)` with the law's rate through
//! [`GenerationRate::rate`](crate::kinetics::GenerationRate::rate), the call `comparison.rs` makes, and `η_ref = 1`
//! at `V_s` (only ratios carry meaning, `λ_ref` being assumed). Times are
//! drawn by inverse transform from `rng::stream(SEED, replicate, cell)`.
//! Type I censoring stops each level at its own `1 - q` quantile,
//! `η(-ln q)^(1/β)`, so every level has the same expected censored fraction
//! [`CENSOR_FRACTION`]. Temperature is fixed at the comparison's value.
//!
//! Candidates are the four laws as covariates: the field `V / t_ox` (E model),
//! `t_ox / V` (1/E) and `ln V` (power law and hydrogen release). With the
//! constant current exponent of `comparison.rs`, hydrogen release has exactly
//! the power law's `η(V)` curve ([`hydrogen_power_law_gap`] measures it). The
//! power-law form is therefore fitted once and shared, and the two candidates
//! tie exactly. A pick of the pair is a **tie**, never a hit or a miss between
//! them.
//!
//! Each replicate draws only from its own stream and the tallies are integers,
//! so the result is bit-identical on any thread count. Fit errors count in
//! their own column. Every seed, ratio, size and fraction is an `assumed`
//! test input (`docs/data-provenance.md`, row "`model_selection` inputs").

use std::fmt::Write as _;

use crate::comparison::{drive, AnchoredLaws, Law, OXIDE_THICKNESS};
use crate::numerics::{bisect, RootError};
use crate::rng::{run_samples, stream, uniform};

/// Study seed ("MODELSEL" in ASCII bytes).
pub const SEED: u64 = 0x4d4f_4445_4c53_454c;
/// Voltage at which the four laws are anchored and the middle stress level,
/// V. Assumed; one of the comparison's stress voltages.
pub const ANCHOR_VOLTAGE: f64 = 3.0;
/// Stress ranges: highest voltage over lowest. Assumed.
pub const RATIOS: [f64; 3] = [1.05, 1.2, 1.5];
/// Observations per stress level. Assumed.
pub const SIZES: [usize; 3] = [10, 30, 100];
/// Number of stress levels: the lowest, the anchor and the highest.
pub const LEVELS: usize = 3;
/// True Weibull shape, the same for every law and level. Assumed.
pub const BETA: f64 = 2.0;
/// Expected censored fraction at every level (Type I). Assumed.
pub const CENSOR_FRACTION: f64 = 0.2;
/// Replicates per cell. Assumed.
pub const REPLICATES: u32 = 500;
/// Two criterion values closer than this are a tie. Assumed: far above the
/// rounding of a fit (about 1e-9 relative to a log-likelihood of order 1e2)
/// and far below any real difference between forms.
pub const TIE_TOL: f64 = 1.0e-9;
/// A cell is "indistinguishable" when its right-class fraction exceeds the
/// largest rate at which data from another class pick the same class by less
/// than this many two-sample standard errors. A fixed baseline of one third
/// is the wrong null: with no curvature information in the data, E and 1/E
/// split the picks between them and the pair is rarely picked.
pub const SEPARATION_SIGMAS: f64 = 3.0;
/// A cell is "resolved" when the right class is picked at least this often.
pub const RESOLVED: f64 = 0.9;

/// Largest `|ln β|` searched for a bracket; beyond it the fit is degenerate.
const MAX_SPAN: f64 = 40.0;
/// Largest `|βb|` searched for a bracket (rescaled covariate).
const MAX_SLOPE: f64 = 1.0e6;
/// Absolute tolerance on `ln β`.
const TOL_BETA: f64 = 1e-12;
/// Absolute tolerance on `βb`.
const TOL_SLOPE: f64 = 1e-12;
/// Iteration cap for each bisection.
const MAX_ITER: usize = 400;

/// Why a fit failed.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum FitError {
    /// Lengths differ, fewer than 2 observations, or a value is not positive
    /// and finite (the payload says which).
    InvalidInput(&'static str),
    /// A stress level has no failure. With one level this is "every sample
    /// is censored"; with several it includes failures at one level only.
    LevelAllCensored,
    /// The likelihood has no finite maximum.
    Degenerate,
    /// The root finder failed (should not happen on validated input).
    Root(RootError),
}

impl std::fmt::Display for FitError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::InvalidInput(what) => write!(f, "invalid input: {what}"),
            Self::LevelAllCensored => f.write_str("a stress level has no failure"),
            Self::Degenerate => f.write_str("likelihood has no finite maximum"),
            Self::Root(e) => write!(f, "root finder failed: {e}"),
        }
    }
}

impl std::error::Error for FitError {}

impl From<RootError> for FitError {
    fn from(e: RootError) -> Self {
        Self::Root(e)
    }
}

/// Result of [`fit`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct StressFit {
    /// Shape `β̂`.
    pub beta: f64,
    /// Intercept `â` of `ln η = a + b x` in the covariate as given. With one
    /// level, `ln η̂` of that level.
    pub intercept: f64,
    /// Slope `b̂` of `ln η` per unit covariate (0 with one level).
    pub slope: f64,
    /// Maximised log-likelihood (density form).
    pub log_likelihood: f64,
    /// Observations, censored included.
    pub n: usize,
    /// Failures.
    pub failures: usize,
    /// Distinct covariate values.
    pub levels: usize,
}

impl StressFit {
    /// Fitted parameters: `β`, `a` and, with more than one level, `b`.
    #[must_use]
    pub const fn parameters(&self) -> usize {
        if self.levels > 1 {
            3
        } else {
            2
        }
    }

    /// `AIC = 2k - 2 ln L`.
    #[must_use]
    pub fn aic(&self) -> f64 {
        2.0 * self.parameters() as f64 - 2.0 * self.log_likelihood
    }

    /// `BIC = k ln n - 2 ln L`, `n` counting censored observations.
    #[must_use]
    pub fn bic(&self) -> f64 {
        self.parameters() as f64 * (self.n as f64).ln() - 2.0 * self.log_likelihood
    }
}

/// One stress level of a sample.
struct Level {
    /// Covariate value.
    x: f64,
    /// Rescaled covariate in `[0, 1]`.
    u: f64,
    /// `ln t_i - ln t_max` of every observation of the level.
    d: Vec<f64>,
    /// Failures of the level.
    failures: usize,
}

struct Prepared {
    levels: Vec<Level>,
    ln_max: f64,
    n: usize,
    r: f64,
    /// `Σ_fail (ln t_i - ln t_max)`.
    sum_fail_d: f64,
    /// Mean rescaled covariate of the failures.
    mean_u_fail: f64,
}

fn prepare(samples: &[f64], censored: &[bool], covariate: &[f64]) -> Result<Prepared, FitError> {
    if samples.len() != censored.len() || samples.len() != covariate.len() {
        return Err(FitError::InvalidInput("lengths differ"));
    }
    if samples.len() < 2 {
        return Err(FitError::InvalidInput("fewer than 2 observations"));
    }
    if samples.iter().any(|t| !(t.is_finite() && *t > 0.0)) {
        return Err(FitError::InvalidInput("time not positive and finite"));
    }
    if covariate.iter().any(|x| !x.is_finite()) {
        return Err(FitError::InvalidInput("covariate not finite"));
    }
    let mut xs: Vec<f64> = covariate.to_vec();
    xs.sort_by(f64::total_cmp);
    xs.dedup_by(|a, b| a.to_bits() == b.to_bits());
    let span = xs[xs.len() - 1] - xs[0];
    let mut levels: Vec<Level> = xs
        .iter()
        .map(|&x| Level {
            x,
            u: if span > 0.0 { (x - xs[0]) / span } else { 0.0 },
            d: Vec::new(),
            failures: 0,
        })
        .collect();
    let ln_t: Vec<f64> = samples.iter().map(|t| t.ln()).collect();
    let ln_max = ln_t.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let mut r = 0usize;
    let mut sum_fail_d = 0.0;
    let mut sum_fail_u = 0.0;
    for i in 0..samples.len() {
        let j = levels
            .binary_search_by(|l| l.x.total_cmp(&covariate[i]))
            .expect("every covariate is a level");
        let d = ln_t[i] - ln_max;
        levels[j].d.push(d);
        if !censored[i] {
            levels[j].failures += 1;
            r += 1;
            sum_fail_d += d;
            sum_fail_u += levels[j].u;
        }
    }
    if levels.iter().any(|l| l.failures == 0) {
        return Err(FitError::LevelAllCensored);
    }
    Ok(Prepared {
        levels,
        ln_max,
        n: samples.len(),
        r: r as f64,
        sum_fail_d,
        mean_u_fail: sum_fail_u / r as f64,
    })
}

fn clamp(v: f64) -> f64 {
    if v == f64::INFINITY {
        f64::MAX
    } else if v == f64::NEG_INFINITY {
        -f64::MAX
    } else {
        v
    }
}

/// `A_j(β) = Σ exp(β d_i)`, `B_j(β) = Σ d_i exp(β d_i)` per level.
fn level_sums(p: &Prepared, beta: f64) -> Vec<(f64, f64)> {
    p.levels
        .iter()
        .map(|l| {
            let (mut a, mut b) = (0.0, 0.0);
            for &d in &l.d {
                let w = (beta * d).exp();
                a += w;
                b += d * w;
            }
            (a, b)
        })
        .collect()
}

/// Inner solve at fixed `β`: the root `c = βb` of the covariate score, and
/// `ln S`, `Q` at that root, with `S = Σ_j e^(-c u_j) A_j` and
/// `Q = Σ_j e^(-c u_j) B_j / S`.
fn solve_slope(p: &Prepared, sums: &[(f64, f64)]) -> Result<(f64, f64, f64), FitError> {
    let log_weights = |c: f64| -> (f64, Vec<f64>) {
        let v: Vec<f64> = p
            .levels
            .iter()
            .zip(sums)
            .map(|(l, s)| {
                if s.0 > 0.0 {
                    s.0.ln() - c * l.u
                } else {
                    f64::NEG_INFINITY
                }
            })
            .collect();
        let m = v.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        (m, v)
    };
    let score = |c: f64| -> f64 {
        let (m, v) = log_weights(c);
        let (mut num, mut den) = (0.0, 0.0);
        for (l, vj) in p.levels.iter().zip(&v) {
            let w = (vj - m).exp();
            num += l.u * w;
            den += w;
        }
        num / den - p.mean_u_fail
    };
    let c = if p.levels.len() == 1 {
        0.0
    } else {
        // Decreasing in c: positive at very negative c, negative at large c.
        let (mut lo, mut hi) = (-1.0_f64, 1.0_f64);
        while score(lo) < 0.0 {
            lo *= 2.0;
            if lo < -MAX_SLOPE {
                return Err(FitError::Degenerate);
            }
        }
        while score(hi) > 0.0 {
            hi *= 2.0;
            if hi > MAX_SLOPE {
                return Err(FitError::Degenerate);
            }
        }
        bisect(score, lo, hi, TOL_SLOPE, MAX_ITER)?
    };
    // ln S and Q at c, computed without overflow.
    let m = p
        .levels
        .iter()
        .zip(sums)
        .filter(|(_, s)| s.0 > 0.0)
        .map(|(l, s)| s.0.ln() - c * l.u)
        .fold(f64::NEG_INFINITY, f64::max);
    let (mut den, mut num) = (0.0, 0.0);
    for (l, s) in p.levels.iter().zip(sums) {
        if s.0 > 0.0 {
            let e = (-c * l.u - m).exp();
            den += s.0 * e;
            num += s.1 * e;
        }
    }
    Ok((c, m + den.ln(), num / den))
}

/// Maximum-likelihood fit of `ln η = a + b x` with a shared shape `β` to a
/// right-censored sample (`censored[i] == true` is a run stopped at
/// `samples[i]`) with covariate `covariate[i]`. Method: the module
/// documentation.
///
/// With one distinct covariate value the slope drops out and the result
/// equals [`crate::stats::weibull::fit`] (`β`, `ln η = a`, log-likelihood).
///
/// # Errors
///
/// [`FitError`]: invalid input, a level with no failure, no finite maximum.
pub fn fit(samples: &[f64], censored: &[bool], covariate: &[f64]) -> Result<StressFit, FitError> {
    let p = prepare(samples, censored, covariate)?;
    let score = |t: f64| -> f64 {
        let beta = t.exp();
        let sums = level_sums(&p, beta);
        match solve_slope(&p, &sums) {
            Ok((_, _, q)) => clamp(p.r / beta + p.sum_fail_d - p.r * q),
            Err(_) => f64::NAN,
        }
    };
    let g0 = score(0.0);
    if g0.is_nan() {
        return Err(FitError::Degenerate);
    }
    let t = if g0 == 0.0 {
        0.0
    } else {
        // Decreasing in ln β: walk up if positive, down if negative.
        let dir = if g0 > 0.0 { 1.0 } else { -1.0 };
        let mut prev = 0.0_f64;
        let mut step = 1.0_f64;
        loop {
            let span = step.min(MAX_SPAN);
            let t = dir * span;
            let v = score(t);
            if v.is_nan() {
                return Err(FitError::Degenerate);
            }
            if (v > 0.0) != (g0 > 0.0) || v == 0.0 {
                break bisect(score, prev.min(t), prev.max(t), TOL_BETA, MAX_ITER)?;
            }
            if span >= MAX_SPAN {
                return Err(FitError::Degenerate);
            }
            prev = t;
            step *= 2.0;
        }
    };
    let beta = t.exp();
    let sums = level_sums(&p, beta);
    let (c, ln_s, _) = solve_slope(&p, &sums)?;
    let ln_s_over_r = ln_s - p.r.ln();
    let sum_fail_ln_t = p.sum_fail_d + p.r * p.ln_max;
    let log_likelihood = p.r * beta.ln() + beta * p.sum_fail_d
        - p.r * ln_s_over_r
        - c * p.r * p.mean_u_fail
        - p.r
        - sum_fail_ln_t;
    // ln η = a' + b' u with a' = ln t_max + ln(S/r)/β, b' = c/β; then back to x.
    let a_u = p.ln_max + ln_s_over_r / beta;
    let b_u = c / beta;
    let x0 = p.levels[0].x;
    let span = p.levels[p.levels.len() - 1].x - x0;
    let (intercept, slope) = if p.levels.len() > 1 {
        (a_u - b_u * x0 / span, b_u / span)
    } else {
        (a_u, 0.0)
    };
    Ok(StressFit {
        beta,
        intercept,
        slope,
        log_likelihood,
        n: p.n,
        failures: p.r as usize,
        levels: p.levels.len(),
    })
}

/// The log-likelihood (density form) of `Weibull(β)` with `ln η = a + b x`
/// at the given parameters. For checking [`fit`] against perturbations.
///
/// # Panics
///
/// If the slices differ in length.
#[must_use]
pub fn log_likelihood(
    samples: &[f64],
    censored: &[bool],
    covariate: &[f64],
    beta: f64,
    intercept: f64,
    slope: f64,
) -> f64 {
    assert!(samples.len() == censored.len() && samples.len() == covariate.len());
    let mut ll = 0.0;
    for ((&t, &c), &x) in samples.iter().zip(censored).zip(covariate) {
        let w = beta * (t.ln() - intercept - slope * x);
        if !c {
            ll += beta.ln() + w - t.ln();
        }
        ll -= w.exp();
    }
    ll
}

// ---------------------------------------------------------------- study

/// One cell of the study.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Cell {
    /// Stream key (its index in [`cells`]).
    pub id: u32,
    /// The generating law.
    pub law: Law,
    /// Highest over lowest voltage.
    pub ratio: f64,
    /// Observations per level.
    pub n: usize,
}

/// Every cell, in report order (law, then ratio, then size); `Cell::id` is the
/// index.
#[must_use]
pub fn cells() -> Vec<Cell> {
    let mut out = Vec::new();
    for &law in &Law::ALL {
        for &ratio in &RATIOS {
            for &n in &SIZES {
                let id = u32::try_from(out.len()).expect("cell count fits u32");
                out.push(Cell { id, law, ratio, n });
            }
        }
    }
    out
}

/// The three stress voltages of a range: `V_s / √ratio`, `V_s`, `V_s √ratio`.
#[must_use]
pub fn voltages(ratio: f64) -> [f64; LEVELS] {
    let h = ratio.sqrt();
    [ANCHOR_VOLTAGE / h, ANCHOR_VOLTAGE, ANCHOR_VOLTAGE * h]
}

/// `η(V) = λ(V_s) / λ(V)` of `law` at the voltages of `ratio`, through
/// [`GenerationRate::rate`](crate::kinetics::GenerationRate::rate) (so `η = 1` at the anchor).
#[must_use]
pub fn scales(law: Law, ratio: f64) -> [f64; LEVELS] {
    let laws = AnchoredLaws::new(ANCHOR_VOLTAGE);
    let rate = laws.get(law);
    let at_anchor = rate.rate(&drive(ANCHOR_VOLTAGE));
    voltages(ratio).map(|v| at_anchor / rate.rate(&drive(v)))
}

/// The largest `|ln η_H - ln η_P|` over every stress range of [`RATIOS`]:
/// how far hydrogen release is from the power law on the study's grid.
#[must_use]
pub fn hydrogen_power_law_gap() -> f64 {
    let mut gap = 0.0_f64;
    for &ratio in &RATIOS {
        let h = scales(Law::HydrogenRelease, ratio);
        let p = scales(Law::PowerLaw, ratio);
        for (a, b) in h.iter().zip(&p) {
            gap = gap.max((a.ln() - b.ln()).abs());
        }
    }
    gap
}

/// The covariate `g(V)` of the candidate form of `law`. Hydrogen release
/// shares the power law's form (see the module documentation).
#[must_use]
pub fn covariate(law: Law, voltage: f64) -> f64 {
    match law {
        Law::ThermochemicalE => voltage / OXIDE_THICKNESS.value(),
        Law::OneOverE => OXIDE_THICKNESS.value() / voltage,
        Law::PowerLaw | Law::HydrogenRelease => voltage.ln(),
    }
}

/// A censored synthetic sample: times, censoring flags and the voltage of
/// each observation (level-major order).
#[derive(Debug, Clone, PartialEq)]
pub struct Sample {
    /// Times (failure or censoring).
    pub times: Vec<f64>,
    /// `true` = censored.
    pub censored: Vec<bool>,
    /// Voltage of each observation.
    pub voltage: Vec<f64>,
}

/// The sample of `replicate` in `cell`, by inverse transform from
/// `stream(SEED, replicate, cell.id)`, Type I censored at each level's
/// `1 - q` quantile.
#[must_use]
pub fn draw(cell: &Cell, replicate: u32) -> Sample {
    draw_with(cell, replicate, &scales(cell.law, cell.ratio))
}

fn draw_with(cell: &Cell, replicate: u32, eta: &[f64; LEVELS]) -> Sample {
    let volts = voltages(cell.ratio);
    let mut rng = stream(SEED, replicate, cell.id);
    let mut s = Sample {
        times: Vec::with_capacity(LEVELS * cell.n),
        censored: Vec::with_capacity(LEVELS * cell.n),
        voltage: Vec::with_capacity(LEVELS * cell.n),
    };
    let stop_factor = (-CENSOR_FRACTION.ln()).powf(1.0 / BETA);
    for (&v, &e) in volts.iter().zip(eta) {
        let stop = e * stop_factor;
        for _ in 0..cell.n {
            // Midpoint of the 2^-53 grid cell: p in (0, 1).
            let p = uniform(&mut rng) + f64::EPSILON / 4.0;
            let t = e * (-(1.0 - p).ln()).powf(1.0 / BETA);
            let (t, c) = if t > stop { (stop, true) } else { (t, false) };
            s.times.push(t);
            s.censored.push(c);
            s.voltage.push(v);
        }
    }
    s
}

/// Bit of `law` in a pick mask: its index in [`Law::ALL`].
#[must_use]
pub fn bit(law: Law) -> u8 {
    1 << Law::ALL.iter().position(|&l| l == law).expect("in ALL")
}

const E_BIT: u8 = 1;
const OE_BIT: u8 = 2;
const PH_BITS: u8 = 4 | 8;

/// Outcome of one replicate.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Outcome {
    /// All fits succeeded: the set of laws with the lowest criterion, as a
    /// bit mask over [`Law::ALL`].
    Picked {
        /// Lowest AIC.
        aic: u8,
        /// Lowest BIC.
        bic: u8,
    },
    /// A level had no failure.
    LevelAllCensored,
    /// No finite maximum.
    Degenerate,
    /// Any other fit error.
    OtherError,
}

fn lowest(values: &[f64; 4]) -> u8 {
    let min = values.iter().copied().fold(f64::INFINITY, f64::min);
    let mut mask = 0;
    for (i, v) in values.iter().enumerate() {
        if *v <= min + TIE_TOL {
            mask |= 1 << i;
        }
    }
    mask
}

/// Fits the four candidates (power law and hydrogen release share one fit)
/// to `sample` and classifies the picks.
#[must_use]
pub fn classify(sample: &Sample) -> Outcome {
    let mut aic = [0.0; 4];
    let mut bic = [0.0; 4];
    let mut shared: Option<StressFit> = None;
    for (i, &law) in Law::ALL.iter().enumerate() {
        let f = if law == Law::HydrogenRelease {
            shared.expect("power law precedes hydrogen release in ALL")
        } else {
            let x: Vec<f64> = sample.voltage.iter().map(|&v| covariate(law, v)).collect();
            match fit(&sample.times, &sample.censored, &x) {
                Ok(f) => f,
                Err(FitError::LevelAllCensored) => return Outcome::LevelAllCensored,
                Err(FitError::Degenerate) => return Outcome::Degenerate,
                Err(_) => return Outcome::OtherError,
            }
        };
        if law == Law::PowerLaw {
            shared = Some(f);
        }
        aic[i] = f.aic();
        bic[i] = f.bic();
    }
    Outcome::Picked {
        aic: lowest(&aic),
        bic: lowest(&bic),
    }
}

/// The outcomes of replicates `0 .. replicates` of `cell`, in order.
///
/// # Panics
///
/// Never in practice: `replicates` is a `u32`.
#[must_use]
pub fn run_outcomes(cell: &Cell, replicates: u32) -> Vec<Outcome> {
    let eta = scales(cell.law, cell.ratio);
    run_samples(0, u64::from(replicates), |r| {
        classify(&draw_with(cell, r, &eta))
    })
    .expect("replicate index within u32")
}

/// Picks of one criterion in one cell, by what was picked.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct Picks {
    /// The generating law alone had the lowest criterion.
    pub hit: u32,
    /// The generating law was tied for lowest with another law (for a
    /// power-law or hydrogen-release cell, with the other of the pair).
    pub tie: u32,
    /// Only the E model was lowest (a miss unless it generated the data).
    pub to_e: u32,
    /// Only the 1/E law was lowest (a miss unless it generated the data).
    pub to_one_over_e: u32,
    /// Only the power-law/hydrogen-release pair was lowest, and the data
    /// came from the E model or 1/E.
    pub to_pair: u32,
    /// Any other wrong set (tied wrong laws other than the pair).
    pub other: u32,
}

impl Picks {
    fn add(&mut self, law: Law, mask: u8) {
        let own = bit(law);
        if mask & own != 0 {
            if mask == own {
                self.hit += 1;
            } else {
                self.tie += 1;
            }
        } else if mask == E_BIT {
            self.to_e += 1;
        } else if mask == OE_BIT {
            self.to_one_over_e += 1;
        } else if mask & !PH_BITS == 0 {
            self.to_pair += 1;
        } else {
            self.other += 1;
        }
    }

    /// Picks, for data from `data`, that named exactly the class of
    /// `class`: E alone, 1/E alone, or the power-law/hydrogen-release pair
    /// alone. For `data` in that class this is [`Picks::class_correct`].
    #[must_use]
    pub fn class_picked(&self, data: Law, class: Law) -> u32 {
        let same = |a: Law, b: Law| {
            let pair = |l: Law| matches!(l, Law::PowerLaw | Law::HydrogenRelease);
            a == b || (pair(a) && pair(b))
        };
        if same(data, class) {
            return self.class_correct(data);
        }
        match class {
            Law::ThermochemicalE => self.to_e,
            Law::OneOverE => self.to_one_over_e,
            _ => self.to_pair,
        }
    }

    /// Picks that named the right class: a hit, or for the pair a tie
    /// between the two (and only those).
    #[must_use]
    pub fn class_correct(&self, law: Law) -> u32 {
        match law {
            Law::PowerLaw | Law::HydrogenRelease => self.tie,
            _ => self.hit,
        }
    }
}

/// Tallies of one cell.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CellResult {
    /// The cell.
    pub cell: Cell,
    /// Replicates run.
    pub replicates: u32,
    /// AIC picks.
    pub aic: Picks,
    /// BIC picks.
    pub bic: Picks,
    /// Replicates in which the AIC and BIC picks differ.
    pub criteria_differ: u32,
    /// Replicates with a level without failure.
    pub level_all_censored: u32,
    /// Replicates with no finite maximum.
    pub degenerate: u32,
    /// Replicates with any other fit error.
    pub other_errors: u32,
}

impl CellResult {
    /// Fit errors in total.
    #[must_use]
    pub fn fit_errors(&self) -> u32 {
        self.level_all_censored + self.degenerate + self.other_errors
    }

    /// Fraction of replicates (errors included in the denominator) whose AIC
    /// pick named the right class.
    #[must_use]
    pub fn class_fraction(&self) -> f64 {
        f64::from(self.aic.class_correct(self.cell.law)) / f64::from(self.replicates)
    }
}

/// The largest rate, among the cells at the same range and sample size whose
/// data come from another class, at which the AIC picks name `r`'s class,
/// with that cell's replicate count. `None` if there is no such cell.
fn strongest_rival(results: &[CellResult], r: &CellResult) -> Option<(f64, u32)> {
    let pair = |l: Law| matches!(l, Law::PowerLaw | Law::HydrogenRelease);
    results
        .iter()
        .filter(|o| o.cell.ratio == r.cell.ratio && o.cell.n == r.cell.n)
        .filter(|o| o.cell.law != r.cell.law && !(pair(o.cell.law) && pair(r.cell.law)))
        .map(|o| {
            let k = o.aic.class_picked(o.cell.law, r.cell.law);
            (f64::from(k) / f64::from(o.replicates), o.replicates)
        })
        .max_by(|a, b| a.0.total_cmp(&b.0))
}

/// Verdict on cell `r` among `results`, from [`SEPARATION_SIGMAS`] and
/// [`RESOLVED`]: "resolved" when the right class is picked at least
/// [`RESOLVED`] of the time; "indistinguishable" when its right-class
/// fraction does not exceed the strongest rival rate (see
/// [`SEPARATION_SIGMAS`]) by that many two-sample standard errors; otherwise
/// "weakly separated".
#[must_use]
pub fn verdict(results: &[CellResult], r: &CellResult) -> &'static str {
    let f = r.class_fraction();
    if f >= RESOLVED {
        return "resolved";
    }
    let Some((rival, rival_n)) = strongest_rival(results, r) else {
        return "weakly separated";
    };
    let se = (f * (1.0 - f) / f64::from(r.replicates.max(1))
        + rival * (1.0 - rival) / f64::from(rival_n.max(1)))
    .sqrt();
    if f - rival > SEPARATION_SIGMAS * se {
        "weakly separated"
    } else {
        "indistinguishable"
    }
}

/// Reduces outcomes to tallies, sequentially in replicate order.
#[must_use]
pub fn tally(cell: &Cell, outcomes: &[Outcome]) -> CellResult {
    let mut r = CellResult {
        cell: *cell,
        replicates: u32::try_from(outcomes.len()).expect("replicate count fits u32"),
        aic: Picks::default(),
        bic: Picks::default(),
        criteria_differ: 0,
        level_all_censored: 0,
        degenerate: 0,
        other_errors: 0,
    };
    for o in outcomes {
        match *o {
            Outcome::Picked { aic, bic } => {
                r.aic.add(cell.law, aic);
                r.bic.add(cell.law, bic);
                r.criteria_differ += u32::from(aic != bic);
            }
            Outcome::LevelAllCensored => r.level_all_censored += 1,
            Outcome::Degenerate => r.degenerate += 1,
            Outcome::OtherError => r.other_errors += 1,
        }
    }
    r
}

/// Runs one cell.
#[must_use]
pub fn run_cell(cell: &Cell, replicates: u32) -> CellResult {
    tally(cell, &run_outcomes(cell, replicates))
}

/// Runs every cell of [`cells`].
#[must_use]
pub fn run_study(replicates: u32) -> Vec<CellResult> {
    cells().iter().map(|c| run_cell(c, replicates)).collect()
}

fn law_name(law: Law) -> &'static str {
    match law {
        Law::ThermochemicalE => "E model",
        Law::OneOverE => "1/E",
        Law::PowerLaw => "power law",
        Law::HydrogenRelease => "hydrogen release",
    }
}

/// Which criterion a table lists.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Criterion {
    /// Akaike.
    Aic,
    /// Schwarz.
    Bic,
}

/// The per-cell table of one criterion (Markdown): fractions of replicates.
#[must_use]
pub fn render_table(results: &[CellResult], criterion: Criterion) -> String {
    let mut s = String::new();
    s.push_str(
        "| generating law | V max / V min | n per level | picks it alone | tie with it | E only | 1/E only | P/H pair only | other | fit errors |\n",
    );
    s.push_str("|---|---|---|---|---|---|---|---|---|---|\n");
    for r in results {
        let p = match criterion {
            Criterion::Aic => r.aic,
            Criterion::Bic => r.bic,
        };
        let f = |c: u32| f64::from(c) / f64::from(r.replicates);
        let _ = writeln!(
            s,
            "| {} | {} | {} | {:.3} | {:.3} | {:.3} | {:.3} | {:.3} | {:.3} | {} |",
            law_name(r.cell.law),
            r.cell.ratio,
            r.cell.n,
            f(p.hit),
            f(p.tie),
            f(p.to_e),
            f(p.to_one_over_e),
            f(p.to_pair),
            f(p.other),
            r.fit_errors(),
        );
    }
    s
}

/// The regime table: the AIC (equal to the BIC pick) right-class fraction per
/// generating law and stress range, one column per sample size, each with its
/// verdict.
#[must_use]
pub fn render_regimes(results: &[CellResult]) -> String {
    let mut s = String::new();
    s.push_str("| generating law | V max / V min |");
    for n in SIZES {
        let _ = write!(s, " n = {n} per level |");
    }
    s.push_str("\n|---|---|");
    for _ in SIZES {
        s.push_str("---|");
    }
    s.push('\n');
    for &law in &Law::ALL {
        for &ratio in &RATIOS {
            let _ = write!(s, "| {} | {} |", law_name(law), ratio);
            for &n in &SIZES {
                let r = results
                    .iter()
                    .find(|r| r.cell.law == law && r.cell.ratio == ratio && r.cell.n == n);
                match r {
                    Some(r) => {
                        let _ = write!(s, " {:.3} ({}) |", r.class_fraction(), verdict(results, r));
                    }
                    None => s.push_str(" - |"),
                }
            }
            s.push('\n');
        }
    }
    s
}

/// The summary: design counts, the hydrogen/power-law check, the AIC/BIC
/// coincidence and the verdict counts.
#[must_use]
pub fn render_summary(results: &[CellResult]) -> String {
    let reps = results.first().map_or(0, |r| r.replicates);
    let count = |v: &str| results.iter().filter(|r| verdict(results, r) == v).count();
    let differ: u32 = results.iter().map(|r| r.criteria_differ).sum();
    let total: u64 = results.iter().map(|r| u64::from(r.replicates)).sum();
    let errors: u32 = results.iter().map(CellResult::fit_errors).sum();
    let gap = hydrogen_power_law_gap();
    let mut s = String::new();
    let _ = writeln!(
        s,
        "{} cells, {reps} replicates each, seed `{SEED:#018x}`, anchor voltage {ANCHOR_VOLTAGE} V, \
         {LEVELS} levels, β = {BETA}, Type I censored fraction {CENSOR_FRACTION}.",
        results.len(),
    );
    let _ = writeln!(
        s,
        "Hydrogen release and the power law give the same η(V) curve on this grid: the largest \
         difference in ln η is {} (limit {TIE_TOL:e}).",
        if gap <= TIE_TOL {
            "below the limit"
        } else {
            "ABOVE the limit"
        },
    );
    let _ = writeln!(
        s,
        "AIC and BIC picked a different set of laws in {differ} of {total} replicates."
    );
    let _ = writeln!(s, "Fit errors in total: {errors}.");
    let _ = writeln!(
        s,
        "Right-class fraction: {} cells resolved (at least {RESOLVED}), {} weakly separated, {} \
         indistinguishable (within {SEPARATION_SIGMAS} standard errors of the rate at which data \
         from another class pick the same class).",
        count("resolved"),
        count("weakly separated"),
        count("indistinguishable"),
    );
    s
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::stats::weibull;

    fn quantile_sample(beta: f64, a: f64, b: f64, xs: &[f64], n: usize) -> (Vec<f64>, Vec<f64>) {
        let mut t = Vec::new();
        let mut x = Vec::new();
        for &xl in xs {
            let eta = (a + b * xl).exp();
            for i in 0..n {
                let p = (i as f64 + 0.5) / n as f64;
                t.push(eta * (-(1.0 - p).ln()).powf(1.0 / beta));
                x.push(xl);
            }
        }
        (t, x)
    }

    #[test]
    fn one_level_equals_weibull_fit() {
        let t = [0.8, 1.1, 0.95, 1.3, 0.7, 1.05, 1.4, 0.9];
        let c = [false, false, true, false, false, false, true, false];
        let x = [2.0; 8];
        let f = fit(&t, &c, &x).unwrap();
        let w = weibull::fit(&t, &c).unwrap();
        assert!(
            (f.beta - w.beta).abs() < 1e-9 * w.beta,
            "{} {}",
            f.beta,
            w.beta
        );
        assert!((f.intercept - w.eta.ln()).abs() < 1e-9);
        assert!((f.log_likelihood - w.log_likelihood).abs() < 1e-8);
        assert_eq!((f.levels, f.parameters(), f.slope), (1, 2, 0.0));
    }

    #[test]
    fn noiseless_sample_is_recovered() {
        let (a, b, beta) = (0.3, -2.5, 2.0);
        let (t, x) = quantile_sample(beta, a, b, &[0.0, 0.5, 1.0], 400);
        let c = vec![false; t.len()];
        let f = fit(&t, &c, &x).unwrap();
        assert!((f.beta - beta).abs() < 0.03 * beta, "beta {}", f.beta);
        assert!((f.slope - b).abs() < 0.03 * b.abs(), "slope {}", f.slope);
        assert!((f.intercept - a).abs() < 0.05, "intercept {}", f.intercept);
    }

    #[test]
    fn fit_is_a_maximum_and_matches_the_likelihood_function() {
        let (t, x) = quantile_sample(1.7, 1.0, 3.0, &[1.0, 1.5, 2.5], 40);
        // Censor the longest quarter of every level.
        let mut c = vec![false; t.len()];
        for (i, flag) in c.iter_mut().enumerate() {
            *flag = i % 40 >= 30;
        }
        let mut t = t;
        for i in 0..t.len() {
            if c[i] {
                t[i] = t[i - (i % 40) + 29];
            }
        }
        let f = fit(&t, &c, &x).unwrap();
        let ll = log_likelihood(&t, &c, &x, f.beta, f.intercept, f.slope);
        assert!((ll - f.log_likelihood).abs() < 1e-8 * ll.abs().max(1.0));
        for (db, da, ds) in [
            (1.0 + 1e-3, 0.0, 0.0),
            (1.0 - 1e-3, 0.0, 0.0),
            (1.0, 1e-3, 0.0),
            (1.0, -1e-3, 0.0),
            (1.0, 0.0, 1e-3),
            (1.0, 0.0, -1e-3),
        ] {
            let other = log_likelihood(&t, &c, &x, f.beta * db, f.intercept + da, f.slope + ds);
            assert!(other < f.log_likelihood, "{db} {da} {ds}");
        }
    }

    #[test]
    fn aic_and_bic_formulas() {
        let f = StressFit {
            beta: 1.0,
            intercept: 0.0,
            slope: 1.0,
            log_likelihood: -10.0,
            n: 30,
            failures: 20,
            levels: 3,
        };
        assert!((f.aic() - 26.0).abs() < 1e-12);
        assert!((f.bic() - (3.0 * 30f64.ln() + 20.0)).abs() < 1e-12);
    }

    #[test]
    fn failures_at_one_level_or_none_are_errors() {
        let t = [1.0, 2.0, 3.0, 4.0];
        let x = [0.0, 0.0, 1.0, 1.0];
        assert_eq!(
            fit(&t, &[false, false, true, true], &x),
            Err(FitError::LevelAllCensored)
        );
        assert_eq!(fit(&t, &[true; 4], &x), Err(FitError::LevelAllCensored));
        assert_eq!(
            fit(&t, &[false; 2], &x),
            Err(FitError::InvalidInput("lengths differ"))
        );
    }

    #[test]
    fn hydrogen_release_and_power_law_have_one_curve() {
        assert!(
            hydrogen_power_law_gap() <= TIE_TOL,
            "{}",
            hydrogen_power_law_gap()
        );
    }

    #[test]
    fn tied_candidates_are_ties_not_hits() {
        let mut p = Picks::default();
        p.add(
            Law::PowerLaw,
            bit(Law::PowerLaw) | bit(Law::HydrogenRelease),
        );
        p.add(
            Law::HydrogenRelease,
            bit(Law::PowerLaw) | bit(Law::HydrogenRelease),
        );
        p.add(
            Law::ThermochemicalE,
            bit(Law::PowerLaw) | bit(Law::HydrogenRelease),
        );
        p.add(Law::ThermochemicalE, bit(Law::ThermochemicalE));
        p.add(Law::OneOverE, bit(Law::ThermochemicalE));
        p.add(Law::ThermochemicalE, 0b0110);
        assert_eq!((p.hit, p.tie, p.to_pair, p.to_e, p.other), (1, 2, 1, 1, 1));
        assert_eq!(p.class_correct(Law::PowerLaw), 2);
        assert_eq!(lowest(&[1.0, 1.0 + 1e-12, 5.0, 1.0]), 0b1011);
    }

    #[test]
    fn draw_censors_each_level_at_its_own_quantile() {
        let cell = Cell {
            id: 3,
            law: Law::PowerLaw,
            ratio: 1.5,
            n: 200,
        };
        let eta = scales(cell.law, cell.ratio);
        let s = draw(&cell, 1);
        assert_eq!(s.times.len(), LEVELS * 200);
        for (j, &e) in eta.iter().enumerate() {
            let stop = e * (-CENSOR_FRACTION.ln()).powf(1.0 / BETA);
            let range = j * 200..(j + 1) * 200;
            let flagged = s.censored[range.clone()].iter().filter(|c| **c).count();
            assert!((15..=70).contains(&flagged), "{flagged}");
            for i in range {
                assert!(s.times[i] <= stop);
                assert_eq!(s.censored[i], s.times[i] == stop);
            }
        }
        assert!((eta[1] - 1.0).abs() < 1e-12);
    }

    #[test]
    fn cell_ids_are_their_indices() {
        for (i, c) in cells().iter().enumerate() {
            assert_eq!(c.id as usize, i);
        }
        assert_eq!(cells().len(), 4 * 3 * 3);
    }
}
