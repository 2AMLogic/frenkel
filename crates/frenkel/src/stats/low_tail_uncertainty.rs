//! Parameter uncertainty of the analytic low-percentile result (M11).
//!
//! [`crate::stats::low_tail`] reports the failure probability `F` of a small
//! device with a 95 % profile-likelihood interval. That interval is the
//! **sampling** uncertainty of the Weibull fit. This module adds the
//! uncertainty of the inputs the extrapolation was *given*, reports it apart,
//! and combines the two. [`crate::stats::low_tail`] is not changed: the
//! result wraps its unchanged [`LowTail`].
//!
//! # What the uncertain input is
//!
//! Settled in `docs/design/m11-parameter-uncertainty.md`, section 6. The data
//! fix the scale at an **anchor**: the fitted `p_a` quantile of the sample
//! (`p_a` = [`DEFAULT_ANCHOR_QUANTILE`], a well-sampled part of the
//! distribution). From the anchor `(t_a, H_a = -ln(1 - p_a))` the cumulative
//! hazard is carried down to the query by a slope `b`:
//!
//! ```text
//! H(t, ρ) = ρ H_a (t / t_a)^b,        F = 1 - exp(-H)
//! ```
//!
//! At `b = β̂` this is the fitted Weibull exactly. The slope `b` is the
//! declared input: a standard uncertainty `σ_b` on the departure of the tail
//! slope from the fitted one, or alternative sourced slopes (published
//! `β(t_ox)` lines). The fitted slope's own sampling error stays in the
//! profile interval, so the two parts are independent and add
//! ([`crate::stats::uncertainty`]). No `β(t_ox)` model is built here.
//!
//! # Combination
//!
//! With `dl = ln(F/L)` and `du = ln(U/F)` the log half-widths of the sampling
//! interval `[L, U]`, and `dp = 1.96 sd_par` that of the parameter part
//! ([`Z95`] times the standard deviation of `ln F` from
//! [`crate::stats::uncertainty::propagate`]), the combined interval is
//!
//! ```text
//! [ F exp(-(√(dl² + dp²) + a_lo)),  F exp(√(du² + dp²) + a_hi) ]
//! ```
//!
//! Variances add in quadrature (independent sources, derived in the note).
//! `a_lo`, `a_hi` are the extra log distances to the smallest and largest `F`
//! over the alternative slopes: a set of alternatives is a range, not a
//! distribution, so it widens the interval linearly (the range is covered
//! whatever the weights of the alternatives). With nothing declared
//! the combined interval is the sampling interval, bit for bit.
//!
//! # Coverage
//!
//! [`run_study`] checks the combined interval on synthetic data whose tail
//! slope is drawn from the declared distribution per replicate.

use std::fmt::Write as _;

use crate::parameter::{Parameter, ParameterError, Source};
use crate::rng::{run_samples, standard_normal, stream, uniform};
use crate::stats::low_tail::{low_tail_from_fit, IntervalBasis, LowTail, Query};
use crate::stats::uncertainty::{
    propagate, Alternative, AlternativeSpread, Input, Propagation, UncertaintyError,
};
use crate::stats::weibull::{fit, Interval, Likelihood, WeibullError, WeibullFit};

/// Anchor quantile `p_a`. Assumed convention: the lowest decile of the
/// fitted distribution, which holds `0.1 n` failures.
pub const DEFAULT_ANCHOR_QUANTILE: f64 = 0.1;

/// Standard normal quantile of a two-sided 95 % interval, `Φ⁻¹(0.975)`
/// \[textbook\].
pub const Z95: f64 = 1.959_963_984_540_054;

/// Name of the extension-slope input in a [`Propagation`].
pub const INPUT_SLOPE: &str = "extension-slope";
/// Name of the area-ratio input.
pub const INPUT_AREA_RATIO: &str = "area-ratio";
/// Name of the time input.
pub const INPUT_TIME: &str = "time";

/// What is declared about the inputs of the extrapolation. The default
/// declares nothing: every input is `assumed-no-uncertainty`.
#[derive(Debug, Clone, Default)]
pub struct Declarations {
    /// Standard uncertainty of the extension slope `b` (absolute).
    pub slope_sigma: Option<f64>,
    /// Alternative sourced extension slopes, each with a citation key.
    pub slope_alternatives: Vec<Alternative>,
    /// Relative standard uncertainty of the area ratio.
    pub area_ratio_relative: Option<f64>,
    /// Relative standard uncertainty of the time.
    pub time_relative: Option<f64>,
    /// Anchor quantile; [`DEFAULT_ANCHOR_QUANTILE`] if `None`.
    pub anchor_quantile: Option<f64>,
}

/// Why a result could not be produced.
#[derive(Debug, Clone, PartialEq)]
pub enum ExtensionError {
    /// The fit or the query was refused by [`crate::stats::low_tail`].
    LowTail(WeibullError),
    /// The propagation was refused.
    Uncertainty(UncertaintyError),
    /// A declared value is not a valid parameter.
    Parameter(ParameterError),
    /// The anchor quantile is not in `(0, 1)`.
    InvalidAnchor,
}

impl From<WeibullError> for ExtensionError {
    fn from(e: WeibullError) -> Self {
        Self::LowTail(e)
    }
}
impl From<UncertaintyError> for ExtensionError {
    fn from(e: UncertaintyError) -> Self {
        Self::Uncertainty(e)
    }
}
impl From<ParameterError> for ExtensionError {
    fn from(e: ParameterError) -> Self {
        Self::Parameter(e)
    }
}

/// The range of `F` over the alternative slopes.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct AlternativeRange {
    /// Smallest `F` and the alternative that gives it.
    pub low: (f64, Alternative),
    /// Largest `F` and the alternative that gives it.
    pub high: (f64, Alternative),
}

/// A low-tail result with its parameter uncertainty reported apart.
#[derive(Debug, Clone, PartialEq)]
pub struct LowTailUncertainty {
    /// The unchanged result of [`crate::stats::low_tail`], including its
    /// sampling interval (`base.interval`).
    pub base: LowTail,
    /// Anchor quantile used.
    pub anchor_quantile: f64,
    /// Failures expected below the anchor, `p_a n`.
    pub failures_below_anchor: f64,
    /// Interval from the declared parameter uncertainty alone, about `F`.
    pub parameter_interval: Interval,
    /// Sampling and parameter parts combined.
    pub combined_interval: Interval,
    /// Range of `F` over the alternative slopes, if any.
    pub alternatives: Option<AlternativeRange>,
    /// The propagation (sensitivities, variances, curvature check).
    pub propagation: Propagation,
    /// The input contributing most to the parameter interval, if any.
    pub dominant: Option<&'static str>,
    /// Inputs counted as exact (`exact` or `assumed-no-uncertainty`).
    pub treated_exact: Vec<&'static str>,
}

impl LowTailUncertainty {
    /// The sampling interval (the profile interval of the fit).
    #[must_use]
    pub fn sampling_interval(&self) -> Interval {
        self.base.interval
    }

    /// One-sentence statement of what was treated as exact.
    #[must_use]
    pub fn exactness_statement(&self) -> String {
        if self.treated_exact.is_empty() {
            "every input has a declared uncertainty".to_string()
        } else {
            format!(
                "treated as exact, no uncertainty declared or declared zero: {}",
                self.treated_exact.join(", ")
            )
        }
    }
}

fn hazard_anchor(p_a: f64) -> f64 {
    -(-p_a).ln_1p()
}

/// `F` from the log cumulative hazard; exact at both ends.
fn f_of(u: f64) -> f64 {
    -(-u.exp()).exp_m1()
}

fn log_dist(a: f64, b: f64) -> f64 {
    // ln(a / b) for 0 < b <= a, infinite if b is not positive.
    if b > 0.0 {
        (a / b).ln().max(0.0)
    } else {
        f64::INFINITY
    }
}

/// Combines a fit's low-tail result with declared input uncertainty.
///
/// # Errors
///
/// [`ExtensionError`]: the query or fit is refused, a declaration is invalid,
/// or `F` is not positive and finite at the nominal point (then `ln F`, and so
/// the propagation, is undefined).
pub fn low_tail_with_uncertainty(
    fit_result: &WeibullFit,
    likelihood: &Likelihood,
    query: &Query,
    basis: IntervalBasis,
    decl: &Declarations,
) -> Result<LowTailUncertainty, ExtensionError> {
    let base = low_tail_from_fit(fit_result, likelihood, query, basis)?;
    let p_a = decl.anchor_quantile.unwrap_or(DEFAULT_ANCHOR_QUANTILE);
    if !(p_a > 0.0 && p_a < 1.0) {
        return Err(ExtensionError::InvalidAnchor);
    }
    let h_a = hazard_anchor(p_a);
    let ln_h_a = h_a.ln();
    let ln_t_a = fit_result.eta.ln() + h_a.ln() / fit_result.beta;

    let slope = Parameter::try_new(
        fit_result.beta,
        "1",
        Source::Formula("stats::weibull::fit"),
        None,
    )?;
    let mut s_in = Input::new(INPUT_SLOPE, slope);
    if let Some(s) = decl.slope_sigma {
        s_in = s_in.with_standard_uncertainty(s);
    }
    s_in = s_in.with_alternatives(&decl.slope_alternatives);
    let mut rho_in = Input::new(
        INPUT_AREA_RATIO,
        Parameter::try_new(query.area_ratio, "1", Source::Assumed, None)?,
    )
    .log_scale();
    if let Some(r) = decl.area_ratio_relative {
        rho_in = rho_in.with_standard_uncertainty(r * query.area_ratio);
    }
    let mut t_in = Input::new(
        INPUT_TIME,
        Parameter::try_new(query.time, "time", Source::Assumed, None)?,
    )
    .log_scale();
    if let Some(r) = decl.time_relative {
        t_in = t_in.with_standard_uncertainty(r * query.time);
    }

    let [l, u] = [base.interval.lower, base.interval.upper];
    let sampling_variance = (l > 0.0 && u > 0.0 && u >= l)
        .then(|| ((u / l).ln() / (2.0 * Z95)).powi(2))
        .filter(|v| v.is_finite());
    let prop = propagate(
        &[s_in, rho_in, t_in],
        |x| f_of(ln_h_a + x[1].ln() + x[0] * (x[2].ln() - ln_t_a)),
        sampling_variance,
    )?;

    let f = base.probability;
    let alternatives =
        prop.spreads
            .iter()
            .find(|s| s.input == INPUT_SLOPE)
            .map(|s: &AlternativeSpread| AlternativeRange {
                low: (f * s.low.0 / prop.nominal, s.low.1),
                high: (f * s.high.0 / prop.nominal, s.high.1),
            });
    let (a_lo, a_hi) = alternatives.map_or((0.0, 0.0), |r| {
        (log_dist(f, r.low.0), log_dist(r.high.0, f))
    });
    let dp = Z95 * prop.parameter_sd();

    let parameter_interval = Interval {
        lower: if dp + a_lo > 0.0 {
            f * (-(dp + a_lo)).exp()
        } else {
            f
        },
        upper: if dp + a_hi > 0.0 {
            (f * (dp + a_hi).exp()).min(1.0).max(f)
        } else {
            f
        },
    };
    let lower = if dp + a_lo > 0.0 && l > 0.0 {
        let dl = log_dist(f, l);
        (f * (-((dl * dl + dp * dp).sqrt() + a_lo)).exp()).min(l)
    } else if dp + a_lo > 0.0 {
        0.0
    } else {
        l
    };
    let upper = if dp + a_hi > 0.0 {
        let du = log_dist(u, f);
        (f * ((du * du + dp * dp).sqrt() + a_hi).exp())
            .min(1.0)
            .max(u)
    } else {
        u
    };

    // Dominant input: the larger of its variance half-width and its
    // alternative log range.
    let dominant = prop
        .inputs
        .iter()
        .map(|r| {
            let alt = if r.name == INPUT_SLOPE {
                a_lo.max(a_hi)
            } else {
                0.0
            };
            (r.name, Z95 * r.variance.sqrt() + alt)
        })
        .filter(|(_, c)| *c > 0.0)
        .fold(None::<(&'static str, f64)>, |best, cur| match best {
            Some(b) if b.1 >= cur.1 => Some(b),
            _ => Some(cur),
        })
        .map(|(n, _)| n);
    let treated_exact = prop.treated_exact();

    Ok(LowTailUncertainty {
        failures_below_anchor: p_a * fit_result.n as f64,
        anchor_quantile: p_a,
        base,
        parameter_interval,
        combined_interval: Interval { lower, upper },
        alternatives,
        propagation: prop,
        dominant,
        treated_exact,
    })
}

/// Fits `samples` and returns the low-tail result with its parameter
/// uncertainty. See [`low_tail_with_uncertainty`].
///
/// # Errors
///
/// As [`low_tail_with_uncertainty`], and any error of [`fit`].
pub fn low_tail_uncertainty(
    samples: &[f64],
    censored: &[bool],
    query: &Query,
    basis: IntervalBasis,
    decl: &Declarations,
) -> Result<LowTailUncertainty, ExtensionError> {
    let f = fit(samples, censored)?;
    let lik = Likelihood::new(samples, censored)?;
    low_tail_with_uncertainty(&f, &lik, query, basis, decl)
}

// ---------------------------------------------------------------------------
// Published slope lines
// ---------------------------------------------------------------------------

/// Citation key of the Wu et al. line.
pub const KEY_WU2002: &str = "Wu2002";
/// Citation key of the Degraeve et al. line, as replotted.
pub const KEY_DEGRAEVE1995: &str = "Degraeve1995 (replotted in OConnor2005 Fig. 3.8)";

/// Straight-line fit `β = intercept + slope · t_ox[nm]` of Wu2002, all 15
/// digitized points, 1.2–5.0 nm: `(slope per nm, intercept)`. Derived in
/// `docs/literature/weibull-thickness.md`, "Consensus and spread" item 2;
/// our arithmetic on digitized points, not a literature value.
pub const LINE_WU2002: (f64, f64) = (0.47, 0.39);
/// The same for Degraeve1995 as replotted in OConnor2005 Fig. 3.8
/// (\[secondhand\]), 2.2–10.8 nm.
pub const LINE_DEGRAEVE1995: (f64, f64) = (1.05, -1.6);

/// The two published slope lines evaluated at `t_ox_nm`, as alternatives.
/// The thickness should lie in both series' range (2.2–5.0 nm).
#[must_use]
pub fn published_slope_alternatives(t_ox_nm: f64) -> [Alternative; 2] {
    [
        Alternative {
            value: LINE_WU2002.1 + LINE_WU2002.0 * t_ox_nm,
            citation: KEY_WU2002,
        },
        Alternative {
            value: LINE_DEGRAEVE1995.1 + LINE_DEGRAEVE1995.0 * t_ox_nm,
            citation: KEY_DEGRAEVE1995,
        },
    ]
}

// ---------------------------------------------------------------------------
// Coverage study
// ---------------------------------------------------------------------------

/// Seed of the coverage study.
pub const SEED: u64 = 0x0404_0000_0000_0001;
/// Replicates per cell. Assumed.
pub const REPLICATES: u32 = 1000;
/// Half-width of the required coverage band around 95 %.
pub const BAND: f64 = 0.02;
/// Cells with at least this many failures must lie in the band.
pub const REQUIRED_FAILURES: f64 = 30.0;
/// Body slope of the generating law. Assumed.
pub const STUDY_BETA: f64 = 2.0;
/// Scale of the generating law (the unit of time). Assumed.
pub const STUDY_ETA: f64 = 1.0;
/// Query time of the study: `F = (t/η)^β = 1e-6` on the body law. Assumed.
pub const STUDY_TIME: f64 = 1.0e-3;
/// Sample sizes of the study (complete samples, so failures = `n`).
pub const STUDY_SIZES: [usize; 4] = [10, 30, 100, 400];
/// Declared `σ_b` of the study.
pub const STUDY_SIGMAS: [f64; 2] = [0.2, 0.5];
/// Floor on the drawn true tail slope (a slope must stay positive; the
/// floor is reached with probability about 1e-4 at `σ_b = 0.5`).
const SLOPE_FLOOR: f64 = 0.1;

/// One cell of the coverage study.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Cell {
    /// Stream key.
    pub id: u32,
    /// Sample size.
    pub n: usize,
    /// Declared (and true) standard deviation of the tail slope.
    pub sigma: f64,
}

/// Every cell, in report order.
#[must_use]
pub fn cells() -> Vec<Cell> {
    let mut v = Vec::new();
    for &sigma in &STUDY_SIGMAS {
        for &n in &STUDY_SIZES {
            v.push(Cell {
                id: v.len() as u32,
                n,
                sigma,
            });
        }
    }
    v
}

/// Tallies of one cell.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CoverageResult {
    /// The cell.
    pub cell: Cell,
    /// Replicates run.
    pub replicates: u32,
    /// Combined interval contained the true `F`.
    pub covered: u32,
    /// Sampling interval alone contained the true `F`.
    pub covered_sampling: u32,
    /// Replicates whose fit or interval failed.
    pub errors: u32,
}

impl CoverageResult {
    fn successes(&self) -> f64 {
        f64::from((self.replicates - self.errors).max(1))
    }
    /// Coverage of the combined interval.
    #[must_use]
    pub fn coverage(&self) -> f64 {
        f64::from(self.covered) / self.successes()
    }
    /// Coverage of the sampling interval alone.
    #[must_use]
    pub fn coverage_sampling(&self) -> f64 {
        f64::from(self.covered_sampling) / self.successes()
    }
    /// The band is required of this cell (at least 30 failures).
    #[must_use]
    pub fn required(&self) -> bool {
        self.cell.n as f64 >= REQUIRED_FAILURES
    }
    /// Combined coverage lies in `0.95 ± BAND`.
    #[must_use]
    pub fn in_band(&self) -> bool {
        (self.coverage() - 0.95).abs() <= BAND
    }
}

/// The body-law sample and the true `F` of one replicate: the hazard follows
/// `H_a (t/t_a)^β` above the anchor and `H_a (t/t_a)^b` below it, `b` drawn
/// from `N(β, σ²)`.
fn draw(cell: &Cell, replicate: u32) -> (Vec<f64>, f64) {
    let mut rng = stream(SEED, replicate, cell.id);
    let b = (STUDY_BETA + cell.sigma * standard_normal(&mut rng)).max(SLOPE_FLOOR);
    let h_a = hazard_anchor(DEFAULT_ANCHOR_QUANTILE);
    let t_a = STUDY_ETA * h_a.powf(1.0 / STUDY_BETA);
    let x = (0..cell.n)
        .map(|_| {
            let p = uniform(&mut rng) + f64::EPSILON / 4.0;
            let h = -(-p).ln_1p();
            let e = if h >= h_a { STUDY_BETA } else { b };
            t_a * (h / h_a).powf(1.0 / e)
        })
        .collect();
    let truth = f_of(h_a.ln() + b * (STUDY_TIME.ln() - t_a.ln()));
    (x, truth)
}

fn replicate(cell: &Cell, r: u32) -> Option<(bool, bool)> {
    let (x, truth) = draw(cell, r);
    let q = Query {
        time: STUDY_TIME,
        area_ratio: 1.0,
        t_ox: None,
        layers: None,
    };
    let decl = Declarations {
        slope_sigma: Some(cell.sigma),
        ..Declarations::default()
    };
    let res = low_tail_uncertainty(&x, &[], &q, IntervalBasis::Profile, &decl).ok()?;
    Some((
        res.combined_interval.contains(truth),
        res.sampling_interval().contains(truth),
    ))
}

/// Runs one cell.
///
/// # Panics
///
/// Never in practice: `replicates` is a `u32`.
#[must_use]
pub fn run_cell(cell: &Cell, replicates: u32) -> CoverageResult {
    let out = run_samples(0, u64::from(replicates), |r| replicate(cell, r))
        .expect("replicate index within u32");
    let mut res = CoverageResult {
        cell: *cell,
        replicates,
        covered: 0,
        covered_sampling: 0,
        errors: 0,
    };
    for o in out {
        match o {
            Some((c, s)) => {
                res.covered += u32::from(c);
                res.covered_sampling += u32::from(s);
            }
            None => res.errors += 1,
        }
    }
    res
}

/// Runs every cell.
#[must_use]
pub fn run_study(replicates: u32) -> Vec<CoverageResult> {
    cells().iter().map(|c| run_cell(c, replicates)).collect()
}

/// The coverage table (Markdown).
#[must_use]
pub fn render_table(results: &[CoverageResult]) -> String {
    let mut s = String::new();
    s.push_str(
        "| declared σ_b | n (= failures) | combined coverage | in 95 ± 2 % | required | sampling-only coverage | fit errors |\n",
    );
    s.push_str("|---|---|---|---|---|---|---|\n");
    for r in results {
        let _ = writeln!(
            s,
            "| {} | {} | {:.3} | {} | {} | {:.3} | {} |",
            r.cell.sigma,
            r.cell.n,
            r.coverage(),
            if r.in_band() { "yes" } else { "no" },
            if r.required() { "yes" } else { "no" },
            r.coverage_sampling(),
            r.errors,
        );
    }
    s
}

/// The summary lines of the coverage study (Markdown).
#[must_use]
pub fn render_summary(results: &[CoverageResult]) -> String {
    let reps = results.first().map_or(0, |r| r.replicates);
    let required: Vec<&CoverageResult> = results.iter().filter(|r| r.required()).collect();
    let pass = required.iter().filter(|r| r.in_band()).count();
    let small = results.len() - required.len();
    let small_pass = results
        .iter()
        .filter(|r| !r.required() && r.in_band())
        .count();
    let mut s = String::new();
    let _ = writeln!(
        s,
        "{} cells, {reps} replicates each, seed `{SEED:#018x}`, body law Weibull(β = {STUDY_BETA}, \
         η = {STUDY_ETA}), anchor quantile {DEFAULT_ANCHOR_QUANTILE}, query time {STUDY_TIME:e}, \
         area ratio 1.",
        results.len(),
    );
    let _ = writeln!(
        s,
        "Cells with at least {REQUIRED_FAILURES} failures: {pass} of {} inside 0.95 ± {BAND}.",
        required.len(),
    );
    let _ = writeln!(
        s,
        "Smaller cells (reported, not required): {small_pass} of {small} inside the band.",
    );
    s
}

// ---------------------------------------------------------------------------
// Worked case
// ---------------------------------------------------------------------------

/// Samples of the worked case.
pub const WORKED_SAMPLES: u64 = 2000;
/// Failure probability of the worked case's query on the fitted law.
pub const WORKED_F: f64 = 1.0e-12;
/// Oxide thickness (nm) at which the published lines are evaluated. Assumed
/// illustrative: both series are measured there and the note records the
/// sources differing by about 0.5. The test lattice is a stub (`a0` = 1 nm,
/// assumed) and is not mapped to a real oxide.
pub const WORKED_T_OX_NM: f64 = 2.5;

/// The worked case: the two-layer stack of
/// [`crate::stack_validation`], fitted, extrapolated, with the two published
/// slope lines declared.
#[derive(Debug, Clone, PartialEq)]
pub struct WorkedCase {
    /// The fit.
    pub beta: f64,
    /// Its profile bounds on `β`.
    pub beta_bounds: Interval,
    /// Result with the two published lines declared.
    pub with_lines: LowTailUncertainty,
    /// Result with `σ_b = 0.5` declared.
    pub with_sigma: LowTailUncertainty,
    /// The query.
    pub query: Query,
}

/// Regenerates the worked case: [`WORKED_SAMPLES`] stack breakdown times
/// (seed [`crate::stack_validation::STACK_SEED`]), a Weibull fit, and the
/// query at `F` = [`WORKED_F`] on the fitted law.
///
/// # Errors
///
/// A description of the library call that failed.
pub fn worked_case() -> Result<WorkedCase, String> {
    use crate::lattice::NeighbourRule;
    use crate::stack::{run, Stack, StackLayer};
    use crate::stack_validation::{lattice, power_law, SIDE, STACK_SEED, TEMPERATURE, VOLTAGE};
    let layers = [
        StackLayer {
            lattice: lattice(SIDE, 1),
            eps_r: 8.0,
        },
        StackLayer {
            lattice: lattice(SIDE, 4),
            eps_r: 4.0,
        },
    ];
    let law = power_law();
    let stack = Stack::new(
        &layers,
        NeighbourRule::Face,
        &law,
        VOLTAGE,
        TEMPERATURE,
        f64::INFINITY,
    )
    .map_err(|e| format!("stack: {e:?}"))?;
    let t: Vec<f64> = run(&stack, STACK_SEED, 0, WORKED_SAMPLES)
        .map_err(|e| format!("run: {e:?}"))?
        .into_iter()
        .map(|s| s.t_bd.ok_or_else(|| "sample without breakdown".to_string()))
        .collect::<Result<_, _>>()?;
    let f = fit(&t, &[]).map_err(|e| format!("fit: {e:?}"))?;
    let lik = Likelihood::new(&t, &[]).map_err(|e| format!("likelihood: {e:?}"))?;
    let query = Query {
        time: f.eta * (-(-WORKED_F).ln_1p()).powf(1.0 / f.beta),
        area_ratio: 1.0,
        t_ox: None,
        layers: Some(2),
    };
    let lines = Declarations {
        slope_alternatives: published_slope_alternatives(WORKED_T_OX_NM).to_vec(),
        ..Declarations::default()
    };
    let sigma = Declarations {
        slope_sigma: Some(0.5),
        ..Declarations::default()
    };
    let go = |d: &Declarations| {
        low_tail_with_uncertainty(&f, &lik, &query, IntervalBasis::Profile, d)
            .map_err(|e| format!("{e:?}"))
    };
    Ok(WorkedCase {
        beta: f.beta,
        beta_bounds: f.beta_bounds,
        with_lines: go(&lines)?,
        with_sigma: go(&sigma)?,
        query,
    })
}

fn interval_row(label: &str, i: &Interval) -> String {
    format!("| {label} | {:.3e} | {:.3e} |\n", i.lower, i.upper)
}

/// The worked-case block (Markdown).
#[must_use]
pub fn render_worked(w: &WorkedCase) -> String {
    let mut s = String::new();
    let _ = writeln!(
        s,
        "{WORKED_SAMPLES} stack breakdown times (`stack_validation::STACK_SEED`), fitted β̂ = {:.3} \
         (profile bounds {:.3}–{:.3}); query at F = {WORKED_F:e} on the fitted law, area ratio 1; \
         anchor quantile {DEFAULT_ANCHOR_QUANTILE}. Point estimate F = {:.3e}.\n",
        w.beta, w.beta_bounds.lower, w.beta_bounds.upper, w.with_lines.base.probability,
    );
    s.push_str("| interval on F | lower | upper |\n|---|---|---|\n");
    s.push_str(&interval_row(
        "sampling (profile)",
        &w.with_lines.base.interval,
    ));
    s.push_str(&interval_row(
        "parameter, two published lines",
        &w.with_lines.parameter_interval,
    ));
    s.push_str(&interval_row(
        "combined, two published lines",
        &w.with_lines.combined_interval,
    ));
    s.push_str(&interval_row(
        "parameter, σ_b = 0.5",
        &w.with_sigma.parameter_interval,
    ));
    s.push_str(&interval_row(
        "combined, σ_b = 0.5",
        &w.with_sigma.combined_interval,
    ));
    if let Some(a) = w.with_lines.alternatives {
        let _ = writeln!(
            s,
            "\nPublished lines at t_ox = {WORKED_T_OX_NM} nm: F = {:.3e} for b = {:.3} ({}), \
             F = {:.3e} for b = {:.3} ({}).",
            a.low.0, a.low.1.value, a.low.1.citation, a.high.0, a.high.1.value, a.high.1.citation,
        );
    }
    let _ = writeln!(
        s,
        "Dominant input (two lines): {}. Dominant input (σ_b): {}. {}.",
        w.with_lines.dominant.unwrap_or("none"),
        w.with_sigma.dominant.unwrap_or("none"),
        w.with_lines.exactness_statement(),
    );
    s
}

#[cfg(test)]
mod tests {
    use super::*;

    const X: [f64; 12] = [3.1, 0.9, 2.2, 1.7, 2.8, 1.2, 2.0, 1.5, 2.5, 1.1, 1.9, 2.4];

    fn q() -> Query {
        Query {
            time: 0.05,
            area_ratio: 1.0,
            t_ox: None,
            layers: None,
        }
    }

    #[test]
    fn nothing_declared_leaves_the_result_bit_identical() {
        let r = low_tail_uncertainty(
            &X,
            &[],
            &q(),
            IntervalBasis::Profile,
            &Declarations::default(),
        )
        .unwrap();
        let plain =
            crate::stats::low_tail::low_tail(&X, &[], &q(), IntervalBasis::Profile).unwrap();
        assert_eq!(r.base, plain);
        assert_eq!(r.combined_interval, plain.interval);
        assert_eq!(r.dominant, None);
        assert_eq!(r.treated_exact, [INPUT_SLOPE, INPUT_AREA_RATIO, INPUT_TIME]);
    }

    #[test]
    fn declared_sigma_widens_and_contains_the_sampling_interval() {
        let d = Declarations {
            slope_sigma: Some(0.4),
            ..Declarations::default()
        };
        let r = low_tail_uncertainty(&X, &[], &q(), IntervalBasis::Profile, &d).unwrap();
        let s = r.sampling_interval();
        assert!(r.combined_interval.lower < s.lower && r.combined_interval.upper > s.upper);
        assert_eq!(r.dominant, Some(INPUT_SLOPE));
        assert_eq!(r.treated_exact, [INPUT_AREA_RATIO, INPUT_TIME]);
    }

    #[test]
    fn alternative_equal_to_the_fit_adds_nothing() {
        let f = fit(&X, &[]).unwrap();
        let d = Declarations {
            slope_alternatives: vec![Alternative {
                value: f.beta,
                citation: "fit",
            }],
            ..Declarations::default()
        };
        let r = low_tail_uncertainty(&X, &[], &q(), IntervalBasis::Profile, &d).unwrap();
        assert_eq!(r.combined_interval, r.sampling_interval());
    }

    #[test]
    fn invalid_anchor_is_refused() {
        let d = Declarations {
            anchor_quantile: Some(1.0),
            ..Declarations::default()
        };
        assert_eq!(
            low_tail_uncertainty(&X, &[], &q(), IntervalBasis::Profile, &d).unwrap_err(),
            ExtensionError::InvalidAnchor
        );
    }
}
