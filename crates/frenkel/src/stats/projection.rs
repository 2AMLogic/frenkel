//! Lifetime projection from accelerated stress to a use condition, with the
//! spread across the rate laws the data cannot reject (milestone M11, issue
//! #362), and the text of `docs/reports/m11-projection.md`.
//!
//! # What is projected
//!
//! Each of the four M2 laws is fitted by [`model_selection::fit`]:
//! `F(t | x) = 1 - exp(-(t / η(x))^β)`, `ln η = a + b x`, with the covariate
//! `x` of the law ([`model_selection::covariate`]). At a use voltage `V_u`,
//! use area `A_u = ρ A_test` (`ρ` = `area_ratio`) and a temperature factor
//! `τ` the life at cumulative failure fraction `F` is
//!
//! ```text
//! t_F = τ · exp(a + b x_u) · c^(1/β),      c = -ln(1 - F) / ρ
//! ```
//!
//! The area enters by the weakest-link rule of [`crate::stats::weibull`]
//! (`η_A = η ρ^(-1/β)` is [`crate::stats::weibull::Weibull::scaled_to_area`]; the form above is the
//! same relation solved for `t`). **Temperature is a caller-supplied
//! multiplier**, `τ = η(use T) / η(stress T)`: the stress data are taken at one
//! temperature, so `τ` is the law's own acceleration factor and carries no
//! uncertainty here. One `τ` is applied to all four laws. No new physics.
//!
//! # The interval
//!
//! [`model_selection::StressFit`] carries no covariance, so the interval is
//! built here by the **delta method** on the maximum-likelihood estimate
//! \[textbook\] (Lawless 2002 and Meeker and Escobar 1998, **\[unchecked\]**,
//! name it for censored location-scale models; nothing from them is used
//! beyond that). Let `x̄` be the mean stress covariate and `a_ref = a + b x̄`.
//! In coordinates `θ = (ln β, a_ref, b)` with `d_i = x_i − x̄`, the
//! log-likelihood of [`model_selection`] is, for `w_i = β (ln t_i − a_ref − b d_i)`,
//!
//! ```text
//! ℓ = r ln β + Σ_fail (w_i - ln t_i) - Σ_all e^(w_i)
//! ```
//!
//! and the observed information `-∂²ℓ/∂θ∂θᵀ` is evaluated in closed form at the
//! estimate (`information`, private). The projected log-life is
//! `ψ = ln τ + a_ref + b (x_u − x̄) + ln(c) / β`, with gradient
//! `(−ln(c)/β, 1, x_u − x̄)` in `θ`, so
//! `Var ψ = gᵀ I⁻¹ g` and the 95 % interval is `exp(ψ ± z Var(ψ)^½)` with
//! [`Z_95`]. Centring on the observations keeps the information independent
//! of how far the use voltage extrapolates. It is a Wald interval: the
//! coverage study (`docs/reports/m11-projection.md`) is the check of how far it
//! holds, not a proof.
//!
//! # Which laws are candidates, and when to refuse one number
//!
//! The AIC of [`model_selection::StressFit::aic`] is compared across the four
//! laws. A law is a **candidate** when its ΔAIC to the best is at most
//! [`CANDIDATE_DELTA_AIC`]; the others are listed as rejected with their ΔAIC.
//! When the largest ratio between candidate projected lives exceeds
//! [`SPREAD_FACTOR`], [`Statement::Disagree`] holds the per-law values and the
//! ratio and **has no single-number accessor**. Otherwise [`Statement::Agree`]
//! holds one number (the best law's) with the range of the candidates. Model
//! averaging is deliberately absent: it would hide the spread.
//!
//! # The maximum use voltage
//!
//! The largest `V` with `t_F(V) ≥ t` is found by [`bisect`] on `V` over
//! `[V_min / BRACKET_FACTOR, V_max · BRACKET_FACTOR]` ([`MaxVoltage`]). A
//! bracket without a root is a typed [`NoLimit`], never a clamped number, as in
//! [`crate::rating`].
//!
//! # Duty-cycled use
//!
//! A use voltage that cycles between levels is [`super::projection_profile`]:
//! the same fits, factors, interval and rules, with the use scale replaced by
//! an effective scale. That module holds the general life and interval, and
//! the one-voltage case here is its one-level case, bit for bit.

use std::fmt::Write as _;

use crate::comparison::{drive, AnchoredLaws, Law};
use crate::numerics::{bisect, cholesky, forward_substitute, saturate_inf, RootError};
use crate::rng::run_samples;
use crate::stats::model_selection::{self, Cell, FitError, StressFit};
use crate::stats::projection_profile::life_under_levels;
use crate::stats::weibull::{scale_cdf_to_area, weibull_plot, Interval, WeibullError};
use crate::stats::{in_band, BAND, REQUIRED_FAILURES};

pub use crate::dbm_stats::Z_95;
/// A law is a candidate when its AIC is within this of the best. A
/// convention, not a derived value (**\[unchecked\]**); Akaike 1974 is
/// **\[abstract\]**. Assumed.
pub const CANDIDATE_DELTA_AIC: f64 = 2.0;
/// Candidate lives differing by more than this factor (largest over smallest)
/// are never printed as one number. Assumed.
pub const SPREAD_FACTOR: f64 = 2.0;
/// The voltage bracket of the maximum-voltage search extends this factor below
/// the lowest and above the highest tested voltage. Assumed.
pub const BRACKET_FACTOR: f64 = 4.0;
/// Absolute tolerance on `V` (volts) of the maximum-voltage bisection.
const VOLTAGE_TOL: f64 = 1.0e-12;
/// Iteration cap of that bisection.
const MAX_ITER: usize = 400;

/// Why a projection failed.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum ProjectionError {
    /// An argument is out of range (the payload says which).
    InvalidInput(&'static str),
    /// A law could not be fitted.
    Fit(FitError),
    /// The observed information is not positive definite: the data do not
    /// identify the parameters.
    Singular,
    /// Area scaling refused its argument.
    Area(WeibullError),
    /// The root finder failed (should not happen on validated input).
    Root(RootError),
}

impl std::fmt::Display for ProjectionError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::InvalidInput(what) => write!(f, "invalid input: {what}"),
            Self::Fit(e) => write!(f, "fit failed: {e}"),
            Self::Singular => f.write_str("observed information is not positive definite"),
            Self::Area(e) => write!(f, "area scaling failed: {e}"),
            Self::Root(e) => write!(f, "root finder failed: {e}"),
        }
    }
}

impl std::error::Error for ProjectionError {}

impl From<FitError> for ProjectionError {
    fn from(e: FitError) -> Self {
        Self::Fit(e)
    }
}

/// A right-censored sample at several stress voltages.
#[derive(Debug, Clone, Copy)]
pub struct Observations<'a> {
    /// Failure or censoring times.
    pub times: &'a [f64],
    /// `true` = censored.
    pub censored: &'a [bool],
    /// Stress voltage of each observation, V.
    pub voltage: &'a [f64],
}

/// The use condition.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct UseCondition {
    /// Use voltage, V.
    pub voltage: f64,
    /// `η(use T) / η(stress T)`, the law's acceleration factor between the
    /// stress and use temperatures; 1 when they are equal.
    pub temperature_factor: f64,
    /// Use area over the tested area (weakest-link scaling).
    pub area_ratio: f64,
}

/// What the projection is for.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Target {
    /// Cumulative failure fraction at the use area, in `(0, 1)`.
    pub fraction: f64,
    /// Target life, in the unit of the times, for the maximum use voltage.
    pub life: f64,
}

/// Why a maximum use voltage does not exist.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum NoLimit {
    /// The life meets the target at the top of the bracket: no limit below it.
    BracketTop,
    /// The life misses the target even at the bottom of the bracket.
    BracketBottom,
    /// The fitted life does not decrease with voltage, so there is no maximum.
    NotDecreasing,
}

/// The maximum use voltage of one law.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum MaxVoltage {
    /// The largest voltage (V) whose projected life at `F` is at least `t`.
    Limit(f64),
    /// No such voltage in the bracket.
    NoLimit(NoLimit),
}

/// The projection of one law.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct LawProjection {
    /// The law.
    pub law: Law,
    /// Its fit (power law and hydrogen release share one).
    pub fit: StressFit,
    /// AIC minus the best AIC over the four laws.
    pub delta_aic: f64,
    /// Whether the law is within [`CANDIDATE_DELTA_AIC`] of the best.
    pub candidate: bool,
    /// Projected life at the target fraction.
    pub life: f64,
    /// 95 % interval of that life (delta method).
    pub interval: Interval,
    /// Projected life over the longest observed time.
    pub life_over_longest: f64,
    /// Maximum use voltage for the target life.
    pub max_voltage: MaxVoltage,
}

/// How far the projection extrapolates from the data.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Extrapolation {
    /// Use voltage over the highest tested voltage.
    pub voltage_over_highest: f64,
    /// Use voltage over the lowest tested voltage.
    pub voltage_over_lowest: f64,
    /// Longest observed time (failure or censoring).
    pub longest_observed: f64,
    /// The target fraction expressed at the tested area, `1 - (1 - F)^(1/ρ)`.
    pub fraction_at_test_area: f64,
    /// Lowest observed failure fraction: the smallest Benard plotting
    /// position of any level ([`weibull_plot`]).
    pub lowest_observed_fraction: f64,
    /// `fraction_at_test_area / lowest_observed_fraction`. A value below
    /// one means the target percentile is below the observed range.
    pub fraction_over_lowest: f64,
}

/// The statement of the projected life: one number only where the candidate
/// laws agree.
#[derive(Debug, Clone, PartialEq)]
pub enum Statement {
    /// Candidates agree within [`SPREAD_FACTOR`].
    Agree {
        /// The best-AIC law.
        law: Law,
        /// Its projected life.
        life: f64,
        /// Smallest candidate life.
        low: f64,
        /// Largest candidate life.
        high: f64,
    },
    /// Candidates differ by more than [`SPREAD_FACTOR`]: no single number.
    Disagree {
        /// Every candidate with its life, best first.
        lives: Vec<(Law, f64)>,
        /// Largest over smallest candidate life.
        ratio: f64,
    },
}

/// The whole projection.
#[derive(Debug, Clone, PartialEq)]
pub struct Projection {
    /// The four laws in [`Law::ALL`] order.
    pub laws: Vec<LawProjection>,
    /// The statement under the spread rule.
    pub statement: Statement,
    /// Distance from the data.
    pub extrapolation: Extrapolation,
}

fn validate(data: &Observations<'_>, use_cond: &UseCondition) -> Result<(), ProjectionError> {
    validate_common(data)?;
    let pos = |x: f64| x.is_finite() && x > 0.0;
    if !pos(use_cond.voltage) {
        return Err(ProjectionError::InvalidInput("use voltage not positive"));
    }
    if !pos(use_cond.temperature_factor) {
        return Err(ProjectionError::InvalidInput(
            "temperature factor not positive",
        ));
    }
    if !pos(use_cond.area_ratio) {
        return Err(ProjectionError::InvalidInput("area ratio not positive"));
    }
    Ok(())
}

/// The checks on `data` alone: equal lengths and positive, finite stress
/// voltages.
pub(super) fn validate_common(data: &Observations<'_>) -> Result<(), ProjectionError> {
    let n = data.times.len();
    if data.censored.len() != n || data.voltage.len() != n {
        return Err(ProjectionError::InvalidInput("lengths differ"));
    }
    if data.voltage.iter().any(|v| !(v.is_finite() && *v > 0.0)) {
        return Err(ProjectionError::InvalidInput("stress voltage not positive"));
    }
    Ok(())
}

/// `ln c` with `c = -ln(1 - F) / ρ`.
pub(super) fn ln_c(fraction: f64, area_ratio: f64) -> Result<f64, ProjectionError> {
    if !(fraction > 0.0 && fraction < 1.0) {
        return Err(ProjectionError::InvalidInput("fraction not in (0, 1)"));
    }
    let cumulative_hazard = -(-fraction).ln_1p();
    Ok(cumulative_hazard.ln() - area_ratio.ln())
}

/// Observed information `-∂²ℓ/∂θ∂θᵀ` for `θ = (ln β, a_ref, b)` at the fit,
/// with the covariate centred at `x_ref` (module documentation).
pub(super) fn information(
    fit: &StressFit,
    x: &[f64],
    x_ref: f64,
    times: &[f64],
    censored: &[bool],
) -> [[f64; 3]; 3] {
    let beta = fit.beta;
    let a_ref = fit.intercept + fit.slope * x_ref;
    let (mut r, mut sum_fail_w, mut sum_fail_d) = (0.0, 0.0, 0.0);
    let (mut e0, mut e1, mut e2) = (0.0, 0.0, 0.0); // Σ e^w, Σ d e^w, Σ d² e^w
    let mut f0 = 0.0; // Σ w (1+w) e^w
    let (mut g0, mut g1) = (0.0, 0.0); // Σ (1+w) e^w, Σ d (1+w) e^w
    for ((&t, &c), &xi) in times.iter().zip(censored).zip(x) {
        let d = xi - x_ref;
        let w = beta * (t.ln() - a_ref - fit.slope * d);
        let ew = w.exp();
        e0 += ew;
        e1 += d * ew;
        e2 += d * d * ew;
        f0 += w * (1.0 + w) * ew;
        g0 += (1.0 + w) * ew;
        g1 += d * (1.0 + w) * ew;
        if !c {
            r += 1.0;
            sum_fail_w += w;
            sum_fail_d += d;
        }
    }
    let ipp = -sum_fail_w + f0;
    let ipa = beta * (r - g0);
    let ipb = beta * (sum_fail_d - g1);
    let iaa = beta * beta * e0;
    let iab = beta * beta * e1;
    let ibb = beta * beta * e2;
    [[ipp, ipa, ipb], [ipa, iaa, iab], [ipb, iab, ibb]]
}

/// `gᵀ M⁻¹ g` for a symmetric positive definite 3×3 `M` by Cholesky, or
/// `None` if a pivot is not positive.
pub(super) fn quadratic_form_inverse(m: &[[f64; 3]; 3], g: &[f64; 3]) -> Option<f64> {
    let l = cholesky(3, |i, j| m[i][j], 0.0).ok()?;
    // Solve L y = g; gᵀ M⁻¹ g = |y|².
    let y = forward_substitute(&l, g);
    Some(y.iter().map(|v| v * v).sum())
}

/// The point estimate `ln t_F` at the log effective scale.
pub(super) fn ln_life_at_scale(fit: &StressFit, ln_eta: f64, ln_tau: f64, ln_c: f64) -> f64 {
    ln_tau + ln_eta + ln_c / fit.beta
}

/// The projected life of one fitted law with its 95 % interval, the delta
/// method of the module documentation. It is the one-level case of
/// [`super::projection_profile`]: the life and interval of
/// [`super::projection_profile::project_profile`] at a profile of this
/// voltage alone, bit for bit.
///
/// # Errors
///
/// [`ProjectionError::InvalidInput`] for an argument out of range;
/// [`ProjectionError::Singular`] if the information is not positive definite
/// (for example a single stress level).
pub fn life_with_interval(
    law: Law,
    fit: &StressFit,
    data: &Observations<'_>,
    use_cond: &UseCondition,
    fraction: f64,
) -> Result<(f64, Interval), ProjectionError> {
    validate(data, use_cond)?;
    let ln_c = ln_c(fraction, use_cond.area_ratio)?;
    let x_u = model_selection::covariate(law, use_cond.voltage);
    let estimate = life_under_levels(
        law,
        fit,
        data,
        &[(x_u, 1.0)],
        use_cond.temperature_factor.ln(),
        ln_c,
    )?;
    Ok((estimate.ln_life.exp(), estimate.interval))
}

fn max_voltage(
    law: Law,
    fit: &StressFit,
    use_cond: &UseCondition,
    target: &Target,
    ln_c: f64,
    v_range: (f64, f64),
) -> Result<MaxVoltage, ProjectionError> {
    let ln_tau = use_cond.temperature_factor.ln();
    let ln_life = |v| {
        let ln_eta = fit.intercept + fit.slope * model_selection::covariate(law, v);
        ln_life_at_scale(fit, ln_eta, ln_tau, ln_c)
    };
    solve_max_voltage(ln_life, target.life, v_range)
}

/// The maximum-voltage search shared with
/// [`super::projection_profile::max_profile_voltage`]: `ln_life(v)` is
/// the projected log lifetime at voltage `v` (volts), monotone in `v`, and
/// `v_range` the lowest and highest tested voltage.
pub(super) fn solve_max_voltage(
    ln_life: impl Fn(f64) -> f64,
    target_life: f64,
    v_range: (f64, f64),
) -> Result<MaxVoltage, ProjectionError> {
    // Check the direction in log space, even if the reported lives overflow.
    let (lo, hi) = (v_range.0 / BRACKET_FACTOR, v_range.1 * BRACKET_FACTOR);
    let (ln_lo, ln_hi) = (ln_life(lo), ln_life(hi));
    if ln_lo.partial_cmp(&ln_hi) != Some(std::cmp::Ordering::Greater) {
        return Ok(MaxVoltage::NoLimit(NoLimit::NotDecreasing));
    }
    // Compare in reported life units: distinct f64 targets can have the same log.
    if ln_lo.exp() < target_life {
        return Ok(MaxVoltage::NoLimit(NoLimit::BracketBottom));
    }
    if ln_hi.exp() >= target_life {
        return Ok(MaxVoltage::NoLimit(NoLimit::BracketTop));
    }
    let excess = |v| saturate_inf(ln_life(v).exp() - target_life);
    bisect(excess, lo, hi, VOLTAGE_TOL, MAX_ITER)
        .map(MaxVoltage::Limit)
        .map_err(ProjectionError::Root)
}

/// The smallest Benard plotting position of any stress level, `None` if no
/// level has a failure.
pub(super) fn lowest_observed_fraction(data: &Observations<'_>) -> Option<f64> {
    let mut volts: Vec<f64> = data.voltage.to_vec();
    volts.sort_by(f64::total_cmp);
    volts.dedup_by(|a, b| a.to_bits() == b.to_bits());
    let mut lowest: Option<f64> = None;
    for v in volts {
        let (t, c): (Vec<f64>, Vec<bool>) = data
            .times
            .iter()
            .zip(data.censored)
            .zip(data.voltage)
            .filter(|(_, &vi)| vi.to_bits() == v.to_bits())
            .map(|((&t, &c), _)| (t, c))
            .unzip();
        let Ok(points) = weibull_plot(&t, &c) else {
            continue;
        };
        for f in points.iter().filter_map(|p| p.f) {
            lowest = Some(lowest.map_or(f, |l| l.min(f)));
        }
    }
    lowest
}

/// The four fits of `data`, in [`Law::ALL`] order: the power law's curve and
/// form are hydrogen release's, so that law reuses the power-law fit.
pub(super) fn fit_all(data: &Observations<'_>) -> Result<Vec<(Law, StressFit)>, ProjectionError> {
    let mut fits: Vec<(Law, StressFit)> = Vec::with_capacity(4);
    for &law in &Law::ALL {
        let f = if law == Law::HydrogenRelease {
            // One `η(V)` curve with the power law (model_selection docs).
            fits.iter()
                .find(|(l, _)| *l == Law::PowerLaw)
                .map(|(_, f)| *f)
                .expect("power law precedes hydrogen release in ALL")
        } else {
            let x: Vec<f64> = data
                .voltage
                .iter()
                .map(|&v| model_selection::covariate(law, v))
                .collect();
            model_selection::fit(data.times, data.censored, &x)?
        };
        fits.push((law, f));
    }
    Ok(fits)
}

/// Projects `data` to `use_cond` under each of the four laws and applies the
/// candidate and spread rules.
///
/// # Errors
///
/// [`ProjectionError`]: an argument out of range, a law that cannot be
/// fitted, or an unidentified parameter.
///
/// # Panics
///
/// Never in practice: the four fits always contain a best law.
pub fn project(
    data: &Observations<'_>,
    use_cond: &UseCondition,
    target: &Target,
) -> Result<Projection, ProjectionError> {
    validate(data, use_cond)?;
    if !(target.life.is_finite() && target.life > 0.0) {
        return Err(ProjectionError::InvalidInput("target life not positive"));
    }
    let ln_c = ln_c(target.fraction, use_cond.area_ratio)?;
    let fits = fit_all(data)?;
    let best = fits
        .iter()
        .map(|(_, f)| f.aic())
        .fold(f64::INFINITY, f64::min);
    let v_min = data.voltage.iter().copied().fold(f64::INFINITY, f64::min);
    let v_max = data.voltage.iter().copied().fold(0.0, f64::max);
    let longest = data.times.iter().copied().fold(0.0, f64::max);
    let mut laws = Vec::with_capacity(4);
    for (law, fit) in fits {
        let (life, interval) = life_with_interval(law, &fit, data, use_cond, target.fraction)?;
        let delta_aic = fit.aic() - best;
        laws.push(LawProjection {
            law,
            fit,
            delta_aic,
            candidate: delta_aic <= CANDIDATE_DELTA_AIC,
            life,
            interval,
            life_over_longest: life / longest,
            max_voltage: max_voltage(law, &fit, use_cond, target, ln_c, (v_min, v_max))?,
        });
    }
    let statement = statement(
        laws.iter()
            .map(|l| (l.law, l.delta_aic, l.candidate, l.life)),
    );
    let fraction_at_test_area = scale_cdf_to_area(target.fraction, 1.0 / use_cond.area_ratio)
        .map_err(ProjectionError::Area)?;
    let lowest_observed_fraction =
        lowest_observed_fraction(data).ok_or(ProjectionError::Fit(FitError::LevelAllCensored))?;
    Ok(Projection {
        laws,
        statement,
        extrapolation: Extrapolation {
            voltage_over_highest: use_cond.voltage / v_max,
            voltage_over_lowest: use_cond.voltage / v_min,
            longest_observed: longest,
            fraction_at_test_area,
            lowest_observed_fraction,
            fraction_over_lowest: fraction_at_test_area / lowest_observed_fraction,
        },
    })
}

/// The statement under the spread rule from `(law, ΔAIC, candidate, life)` of
/// every law: candidates agree within [`SPREAD_FACTOR`] or there is no single
/// number.
pub(super) fn statement(laws: impl IntoIterator<Item = (Law, f64, bool, f64)>) -> Statement {
    let mut cands: Vec<(Law, f64, f64)> = laws
        .into_iter()
        .filter(|(_, _, candidate, _)| *candidate)
        .map(|(law, delta_aic, _, life)| (law, delta_aic, life))
        .collect();
    cands.sort_by(|a, b| a.1.total_cmp(&b.1));
    let low = cands.iter().map(|l| l.2).fold(f64::INFINITY, f64::min);
    let high = cands.iter().map(|l| l.2).fold(0.0, f64::max);
    let ratio = high / low;
    if ratio > SPREAD_FACTOR {
        Statement::Disagree {
            lives: cands.iter().map(|l| (l.0, l.2)).collect(),
            ratio,
        }
    } else {
        let best = cands[0];
        Statement::Agree {
            law: best.0,
            life: best.2,
            low,
            high,
        }
    }
}

fn max_voltage_text(m: MaxVoltage) -> String {
    match m {
        MaxVoltage::Limit(v) => format!("{v:.3} V"),
        MaxVoltage::NoLimit(NoLimit::BracketTop) => "no limit (bracket top)".to_string(),
        MaxVoltage::NoLimit(NoLimit::BracketBottom) => "unreachable (bracket bottom)".to_string(),
        MaxVoltage::NoLimit(NoLimit::NotDecreasing) => {
            "none (life does not fall with V)".to_string()
        }
    }
}

/// The plain-text report of a projection: the statement under the spread rule,
/// the per-law table (candidates and rejected laws), and the extrapolation
/// statement, which is always printed.
#[must_use]
pub fn render_projection(p: &Projection, target: &Target) -> String {
    let mut s = String::new();
    match &p.statement {
        Statement::Agree {
            law,
            life,
            low,
            high,
        } => {
            let _ = writeln!(
                s,
                "Projected life at F = {}: {life:.4e} ({}), candidate laws span {low:.4e} to {high:.4e} \
                 (ratio {:.2}, within the factor {SPREAD_FACTOR}).",
                target.fraction,
                law.heading(),
                high / low,
            );
        }
        Statement::Disagree { lives, ratio } => {
            let _ = writeln!(
                s,
                "No single projected life at F = {}: the candidate laws differ by a factor {ratio:.2} \
                 (more than {SPREAD_FACTOR}).",
                target.fraction,
            );
            for (law, life) in lives {
                let _ = writeln!(s, "  {}: {life:.4e}", law.heading());
            }
        }
    }
    let _ = writeln!(s);
    let _ = writeln!(
        s,
        "| law | ΔAIC | status | life at F | 95 % interval | maximum use voltage for t = {:.4e} |",
        target.life
    );
    let _ = writeln!(s, "|---|---|---|---|---|---|");
    for l in &p.laws {
        let _ = writeln!(
            s,
            "| {} | {:.2} | {} | {:.4e} | {:.4e} to {:.4e} | {} |",
            l.law.heading(),
            l.delta_aic,
            if l.candidate { "candidate" } else { "rejected" },
            l.life,
            l.interval.lower,
            l.interval.upper,
            max_voltage_text(l.max_voltage),
        );
    }
    let e = &p.extrapolation;
    let _ = writeln!(s);
    let _ = writeln!(
        s,
        "Extrapolation: use voltage is {:.3} of the highest and {:.3} of the lowest tested voltage; \
         the projected life of the best law is {:.3} of the longest observed time ({:.4e}); the target \
         fraction at the tested area is {:.3e}, {:.3} of the lowest observed failure fraction ({:.3e}).",
        e.voltage_over_highest,
        e.voltage_over_lowest,
        p.laws
            .iter()
            .filter(|l| l.candidate)
            .min_by(|a, b| a.delta_aic.total_cmp(&b.delta_aic))
            .map_or(f64::NAN, |l| l.life_over_longest),
        e.longest_observed,
        e.fraction_at_test_area,
        e.fraction_over_lowest,
        e.lowest_observed_fraction,
    );
    s
}

// ---------------------------------------------------------------- study

/// Target fraction of the coverage study. Assumed.
pub const STUDY_FRACTION: f64 = 0.01;
/// Use voltage of the coverage study, V: below every stress voltage of the
/// grid (the lowest is `3/√1.5` = 2.45 V). Assumed.
pub const STUDY_USE_VOLTAGE: f64 = 2.0;
/// Replicates per cell. Assumed.
pub const REPLICATES: u32 = 1000;

/// Tallies of one cell of the coverage study.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CoverageResult {
    /// The cell (generating law, range, size).
    pub cell: Cell,
    /// Replicates run.
    pub replicates: u32,
    /// Replicates whose interval contained the true life.
    pub covered: u32,
    /// Replicates whose fit or interval failed.
    pub errors: u32,
    /// Failures summed over the successful replicates.
    pub failures: u64,
}

impl CoverageResult {
    /// Successful replicates.
    #[must_use]
    pub fn successes(&self) -> u32 {
        self.replicates - self.errors
    }

    /// Covered fraction of the successful replicates.
    #[must_use]
    pub fn coverage(&self) -> f64 {
        f64::from(self.covered) / f64::from(self.successes().max(1))
    }

    /// Mean failures per successful replicate.
    #[must_use]
    pub fn mean_failures(&self) -> f64 {
        self.failures as f64 / f64::from(self.successes().max(1))
    }

    /// Whether the cell is one the band is required of.
    #[must_use]
    pub fn required(&self) -> bool {
        self.mean_failures() >= REQUIRED_FAILURES
    }

    /// Whether the coverage lies in `0.95 ± BAND`.
    #[must_use]
    pub fn in_band(&self) -> bool {
        in_band(self.coverage())
    }
}

/// The true life of `law` at [`STUDY_USE_VOLTAGE`] and [`STUDY_FRACTION`]:
/// `η(V_u) (-ln(1 - F))^(1/β)` with `η = λ(V_s)/λ(V_u)` as in
/// [`model_selection::scales`].
#[must_use]
pub fn true_life(law: Law) -> f64 {
    let laws = AnchoredLaws::new(model_selection::ANCHOR_VOLTAGE);
    let rate = laws.get(law);
    let eta =
        rate.rate(&drive(model_selection::ANCHOR_VOLTAGE)) / rate.rate(&drive(STUDY_USE_VOLTAGE));
    eta * (-(-STUDY_FRACTION).ln_1p()).powf(1.0 / model_selection::BETA)
}

/// One replicate: `Some(covered)`, or `None` on any failure. `interval` is the
/// projection interval of the fit of the generating law's form.
fn replicate(
    cell: &Cell,
    truth: f64,
    r: u32,
    interval: &impl Fn(&StressFit, &Observations<'_>) -> Option<Interval>,
) -> Option<(bool, usize)> {
    let sample = model_selection::draw(cell, r);
    let x: Vec<f64> = sample
        .voltage
        .iter()
        .map(|&v| model_selection::covariate(cell.law, v))
        .collect();
    let fit = model_selection::fit(&sample.times, &sample.censored, &x).ok()?;
    let data = Observations {
        times: &sample.times,
        censored: &sample.censored,
        voltage: &sample.voltage,
    };
    Some((interval(&fit, &data)?.contains(truth), fit.failures))
}

/// Runs one cell: the interval is that of the generating law's own form, so
/// the study measures the interval, not the model selection.
///
/// # Panics
///
/// Never in practice: `replicates` is a `u32`.
#[must_use]
pub fn run_cell(cell: &Cell, replicates: u32) -> CoverageResult {
    let use_cond = UseCondition {
        voltage: STUDY_USE_VOLTAGE,
        temperature_factor: 1.0,
        area_ratio: 1.0,
    };
    tally_cell(cell, replicates, true_life(cell.law), |fit, data| {
        life_with_interval(cell.law, fit, data, &use_cond, STUDY_FRACTION)
            .ok()
            .map(|(_, interval)| interval)
    })
}

/// The tallies of `replicates` samples of `cell` against the true life
/// `truth`, shared with the profile study of
/// [`super::projection_profile::run_profile_cell`].
pub(super) fn tally_cell(
    cell: &Cell,
    replicates: u32,
    truth: f64,
    interval: impl Fn(&StressFit, &Observations<'_>) -> Option<Interval> + Sync,
) -> CoverageResult {
    let out = run_samples(0, u64::from(replicates), |r| {
        replicate(cell, truth, r, &interval)
    })
    .expect("replicate index within u32");
    let mut res = CoverageResult {
        cell: *cell,
        replicates,
        covered: 0,
        errors: 0,
        failures: 0,
    };
    for o in out {
        match o {
            Some((c, k)) => {
                res.covered += u32::from(c);
                res.failures += k as u64;
            }
            None => res.errors += 1,
        }
    }
    res
}

/// The cells of the coverage studies: every cell of
/// [`model_selection::cells`] that is not hydrogen release (which has the
/// power law's curve and form, so its cells repeat it).
pub(super) fn study_cells() -> impl Iterator<Item = Cell> {
    model_selection::cells()
        .into_iter()
        .filter(|c| c.law != Law::HydrogenRelease)
}

/// Runs every cell of the coverage study.
#[must_use]
pub fn run_study(replicates: u32) -> Vec<CoverageResult> {
    study_cells().map(|c| run_cell(&c, replicates)).collect()
}

/// The coverage table (Markdown).
#[must_use]
pub fn render_table(results: &[CoverageResult]) -> String {
    let mut s = String::new();
    s.push_str(
        "| generating law | V max / V min | n per level | mean failures | coverage | in 95 ± 2 % | required | fit errors |\n",
    );
    s.push_str("|---|---|---|---|---|---|---|---|\n");
    for r in results {
        let _ = writeln!(
            s,
            "| {} | {} | {} | {:.1} | {:.3} | {} | {} | {} |",
            r.cell.law.heading(),
            r.cell.ratio,
            r.cell.n,
            r.mean_failures(),
            r.coverage(),
            if r.in_band() { "yes" } else { "no" },
            if r.required() { "yes" } else { "no" },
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
    let small_pass = results
        .iter()
        .filter(|r| !r.required() && r.in_band())
        .count();
    let small = results.len() - required.len();
    let mut s = String::new();
    let _ = writeln!(
        s,
        "{} cells, {reps} replicates each, seed `{:#018x}`, use voltage {STUDY_USE_VOLTAGE} V, \
         target fraction {STUDY_FRACTION}, area ratio 1, temperature factor 1.",
        results.len(),
        model_selection::SEED,
    );
    let _ = writeln!(
        s,
        "Cells with at least {REQUIRED_FAILURES} mean failures: {pass} of {} inside 0.95 ± {BAND}.",
        required.len(),
    );
    let _ = writeln!(
        s,
        "Smaller cells (reported, not required): {small_pass} of {small} inside the band.",
    );
    s
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn max_voltage_with_unrepresentable_endpoint_lives() {
        // At the 0.25 V and 8 V endpoints these lives can round to infinity or zero.
        let solve = |offset| solve_max_voltage(|v| 1000.0 * (1.0 - v) + offset, 1.0, (1.0, 2.0));
        assert_eq!(solve(8000.0), Ok(MaxVoltage::NoLimit(NoLimit::BracketTop)));
        assert_eq!(
            solve(-2000.0),
            Ok(MaxVoltage::NoLimit(NoLimit::BracketBottom))
        );
        let MaxVoltage::Limit(v) = solve(0.0).expect("bracketed") else {
            panic!("expected an interior root");
        };
        assert!((v - 1.0).abs() <= VOLTAGE_TOL, "{v}");
    }
}
