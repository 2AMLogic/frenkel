//! Lifetime projection under a **duty-cycled use voltage**: a periodic
//! profile of voltage levels with additive damage and no recovery (milestone
//! M11, issue #858), and the text of sections 5 and 6 of
//! `docs/reports/m11-projection.md`.
//!
//! [`super::projection`] projects to one use voltage held for the whole life.
//! This module replaces that voltage by a profile: levels `(V_i, f_i)`, level
//! `i` held for the fraction `f_i` of every period, `Σ f_i = 1`. The fits, the
//! failure fraction, the area and temperature factors, the interval method and
//! the candidate and spread rules are those of [`super::projection`]; nothing
//! is fitted here.
//!
//! # What is projected
//!
//! Each law is fitted as `F(t | x) = 1 − exp(−(t / η(x))^β)` with
//! `ln η = a + b x` ([`super::model_selection`]). Writing `g(x) = 1 / η(x)`
//! for its damage rate, the life under a constant stress is the first time the
//! cumulative damage `Γ(t) = g t` reaches a unit-Weibull variate `W`
//! (`t_BD = W / g`), and a stress that changes in time makes
//! `Γ(t) = ∫₀ᵗ g(t′) dt′`: the exact time change of the integrator under a
//! separable law ([`crate::stress::PulsedStress`]). **Additive damage, no
//! recovery** is what lets `Γ` be an integral: the damage of a level does not
//! depend on what came before it.
//!
//! Over a periodic profile `Γ` is exactly `n P ḡ` at the end `t = n P` of
//! every period, `ḡ = Σ_i f_i g_i`, and between two period ends it runs
//! through a sawtooth about the line `ḡ t`. When many periods fit within the
//! projected life the sawtooth is dropped (**period-average approximation**):
//! `Γ(t) ≈ ḡ t`, so the life under the profile is again Weibull, with the
//! fitted shape `β` and the **effective scale**
//!
//! ```text
//! 1 / η_eff = Σ_i f_i / η(V_i)
//! ```
//!
//! and the life at failure fraction `F`, use area ratio `ρ` and temperature
//! factor `τ` is the formula of [`super::projection`] with `η(V_u)` replaced
//! by `η_eff`:
//!
//! ```text
//! t_F = τ · η_eff · c^(1/β),      c = -ln(1 - F) / ρ
//! ```
//!
//! The sum is **\[textbook\]** (the damage of a period is the sum of the
//! damage of its parts). Its one-on-level case, an on level at duty `D` and
//! an off level of zero rate, is `t_F = t_F(on) / D`, the duty-cycle factor
//! of [`crate::stress::PulsedStress`] (the first factor of McPherson, *AIP
//! Advances* 13, 055217 (2023), doi:10.1063/5.0150268, Eq. (20), **\[read\]**
//! there).
//!
//! # Zero voltage
//!
//! A level at `0 V` adds nothing to `1 / η_eff`: it is an off state with no
//! field and no damage. The fitted line could not be evaluated there for two
//! of the laws (the 1/E covariate `t_ox / V` and the power law's `ln V` are
//! undefined at `V = 0`), and for the E model it would give the line's value
//! at zero field, an extrapolation far outside any data. One rule is applied
//! to every law, so that the four differ only in their fitted curves. A
//! profile whose positive fractions all sit at `0 V` is refused: its life is
//! infinite and there is nothing to project.
//!
//! # The interval
//!
//! The delta-method interval of [`super::projection`] propagates the **joint**
//! fit uncertainty of `(ln β, a, b)` through the combined rate. With the
//! covariate centred at the fraction-weighted mean `x̄` of the active levels
//! (`a_u = a + b x̄`, `d_i = x_i − x̄`) and `S = Σ_i f_i exp(−b d_i)`,
//!
//! ```text
//! ψ = ln t_F = ln τ + a_u + ln(c) / β − ln S
//! ∂ψ/∂(ln β, a_u, b) = ( −ln(c) / β,  1,  Σ_i ω_i d_i ),    ω_i = f_i exp(−b d_i) / S
//! ```
//!
//! and `Var ψ = gᵀ I⁻¹ g` with the same observed information `I` as in
//! [`super::projection`]. The third component is new: the slope `b` moves the
//! levels relative to each other, so it enters the combined rate with the
//! weighted mean of their covariates (positive: a less negative `b` lengthens
//! the life at the high-rate levels that carry the weights). With one level
//! `d = 0`, `S = 1`, and the gradient, the life and the interval are those of
//! [`super::projection`] at that voltage, bit for bit
//! (`crates/frenkel/tests/projection_profile.rs`, which also checks the
//! variance against numerical differences of the likelihood and of `ψ`).
//!
//! # The error of period averaging
//!
//! Within a period `Γ(t) − ḡ t` rises by `(g_i − ḡ) f_i P` over level `i` and
//! is back to zero at the period end, so
//! `ḡ t ≤ Γ(t) ≤ ḡ t + P Σ_i f_i (g_i − ḡ)₊`. Since `t_BD = Γ⁻¹(W)` with
//! `Γ⁻¹` increasing, every breakdown time lies in `[W / ḡ − B, W / ḡ]` with
//! `B = P Σ_i f_i (η_eff / η(V_i) − 1)₊`, and so does every quantile: **the
//! period-average life overestimates the breakdown time by at most `B`** (for
//! the on/off profile, `(1 − D) P`). A profile that carries its period gets
//! `B / t_F` per law as [`ProfileLawProjection::period_average_bound`]. A
//! partial cycle at the end of a life, or a period that is not small against
//! the life, is where the approximation is felt; the Monte Carlo check of the
//! limit is section 5 of `docs/reports/m11-projection.md`.
//!
//! # What is not modelled
//!
//! - **Recovery.** With recovery between pulses ([`crate::recovery`]) the
//!   damage of a level depends on the history, `Γ` is not an integral and
//!   `1 / η_eff` is not a sum of rates. Nothing here detects or corrects that:
//!   a profile with recovery is outside this projection.
//! - A non-separable law (hydrogen release as a physical law) is projected by
//!   its fitted separable form, as in [`super::projection`].
//! - A maximum use voltage, which would need a rule for how a profile scales.

use std::fmt::Write as _;

use crate::comparison::Law;
use crate::stats::model_selection::{self, StressFit};
use crate::stats::projection::{
    fit_all, information, lowest_observed_fraction, quadratic_form_inverse, statement,
    validate_common, Observations, ProjectionError, Statement, CANDIDATE_DELTA_AIC, SPREAD_FACTOR,
};
use crate::stats::weibull::{scale_cdf_to_area, Interval};

pub use crate::stats::projection::Z_95;

/// The fractions of a profile must sum to 1 within this absolute tolerance.
/// Loose enough for fractions entered in decimal (`0.3 + 0.35 + 0.35` is
/// `1 − 1.1e-16` in binary64), tight enough to refuse a missing level.
/// Assumed.
pub const FRACTION_SUM_TOL: f64 = 1.0e-9;

/// One level of a use profile: a voltage and the fraction of the period it is
/// held for.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Level {
    /// Voltage, V. Zero is an off state and adds no damage.
    pub voltage: f64,
    /// Fraction of the period at `voltage`, in `[0, 1]`.
    pub fraction: f64,
}

/// A periodic use profile.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct UseProfile<'a> {
    /// The levels, in any order. Their fractions sum to 1 within
    /// [`FRACTION_SUM_TOL`]; a zero fraction drops its level.
    pub levels: &'a [Level],
    /// The period, in the unit of the times. With it each law reports the
    /// bound on its period-average error; `None` reports none.
    pub period: Option<f64>,
    /// `η(use T) / η(stress T)`, as in [`super::projection::UseCondition`].
    pub temperature_factor: f64,
    /// Use area over the tested area (weakest-link scaling).
    pub area_ratio: f64,
}

/// The projection of one law under a use profile.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ProfileLawProjection {
    /// The law.
    pub law: Law,
    /// Its fit (power law and hydrogen release share one).
    pub fit: StressFit,
    /// AIC minus the best AIC over the four laws.
    pub delta_aic: f64,
    /// Whether the law is within [`CANDIDATE_DELTA_AIC`] of the best.
    pub candidate: bool,
    /// The effective scale `η_eff` of the profile, in the unit of the times,
    /// before the temperature, area and fraction factors.
    pub effective_scale: f64,
    /// Projected life at the target fraction.
    pub life: f64,
    /// 95 % interval of that life (delta method through the combined rate).
    pub interval: Interval,
    /// Projected life over the longest observed time.
    pub life_over_longest: f64,
    /// The most the period-average life can exceed a breakdown time, as a
    /// fraction of `life` (module documentation); `None` without a period.
    pub period_average_bound: Option<f64>,
}

/// How far the projection is from the data, under a profile.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ProfileExtrapolation {
    /// Highest active level voltage over the highest tested voltage.
    pub highest_over_highest: f64,
    /// Lowest active level voltage over the lowest tested voltage.
    pub lowest_over_lowest: f64,
    /// Longest observed time (failure or censoring).
    pub longest_observed: f64,
    /// The target fraction expressed at the tested area, `1 - (1 - F)^(1/ρ)`.
    pub fraction_at_test_area: f64,
    /// Lowest observed failure fraction: the smallest Benard plotting
    /// position of any level.
    pub lowest_observed_fraction: f64,
    /// `fraction_at_test_area / lowest_observed_fraction`; below 1 the
    /// percentile is inside what was observed.
    pub fraction_over_lowest: f64,
}

/// The whole projection under a profile.
#[derive(Debug, Clone, PartialEq)]
pub struct ProfileProjection {
    /// The four laws in [`Law::ALL`] order.
    pub laws: Vec<ProfileLawProjection>,
    /// The statement under the spread rule.
    pub statement: Statement,
    /// Distance from the data.
    pub extrapolation: ProfileExtrapolation,
}

/// Whether `l` is active: it adds damage.
fn is_active(l: &Level) -> bool {
    l.fraction > 0.0 && l.voltage > 0.0
}

fn validate(profile: &UseProfile<'_>) -> Result<(), ProjectionError> {
    let pos = |x: f64| x.is_finite() && x > 0.0;
    if profile.levels.is_empty() {
        return Err(ProjectionError::InvalidInput("profile has no level"));
    }
    if profile
        .levels
        .iter()
        .any(|l| !(l.voltage.is_finite() && l.voltage >= 0.0))
    {
        return Err(ProjectionError::InvalidInput(
            "level voltage negative or not finite",
        ));
    }
    if profile
        .levels
        .iter()
        .any(|l| !(l.fraction.is_finite() && l.fraction >= 0.0))
    {
        return Err(ProjectionError::InvalidInput(
            "level fraction negative or not finite",
        ));
    }
    let sum: f64 = profile.levels.iter().map(|l| l.fraction).sum();
    if !sum.is_finite() || (sum - 1.0).abs() > FRACTION_SUM_TOL {
        return Err(ProjectionError::InvalidInput(
            "level fractions do not sum to 1",
        ));
    }
    if !profile.levels.iter().any(is_active) {
        return Err(ProjectionError::InvalidInput(
            "no level adds damage: every positive fraction is at 0 V",
        ));
    }
    if profile.period.is_some_and(|p| !pos(p)) {
        return Err(ProjectionError::InvalidInput("period not positive"));
    }
    if !pos(profile.temperature_factor) {
        return Err(ProjectionError::InvalidInput(
            "temperature factor not positive",
        ));
    }
    if !pos(profile.area_ratio) {
        return Err(ProjectionError::InvalidInput("area ratio not positive"));
    }
    Ok(())
}

/// `ln S` and `Σ_i ω_i d_i`, the weighted mean of `d_i = x_i − x̄` over the
/// active levels `(x_i, f_i)`, with `S = Σ_i f_i exp(−b d_i)`,
/// `ω_i = f_i exp(−b d_i) / S` and `x̄` the fraction-weighted mean of their
/// covariates: `ln S` is the last term of `ψ` and the mean is `∂ψ/∂b` (module
/// documentation). `S` is summed about its largest exponent, so no `exp`
/// overflows. With one level both are `0` exactly.
fn combined(fit: &StressFit, levels: &[(f64, f64)], x_bar: f64) -> (f64, f64) {
    let exponents: Vec<f64> = levels
        .iter()
        .map(|&(x, _)| -fit.slope * (x - x_bar))
        .collect();
    let m = exponents.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let weights: Vec<f64> = exponents.iter().map(|e| (e - m).exp()).collect();
    let s: f64 = levels.iter().zip(&weights).map(|(&(_, f), &w)| f * w).sum();
    let mean_d: f64 = levels
        .iter()
        .zip(&weights)
        .map(|(&(x, f), &w)| (f * w / s) * (x - x_bar))
        .sum();
    (m + s.ln(), mean_d)
}

/// The projected life of a fitted law under the active `levels` `(x_i, f_i)`
/// (covariate, positive fraction): the life, `η_eff`, and the 95 % interval,
/// by the delta method of the module documentation. `x` is the law's
/// covariate of every observation. The one-voltage projection of
/// [`super::projection`] is the case `levels = [(x_u, 1)]`.
pub(super) fn life_under_levels(
    fit: &StressFit,
    x: &[f64],
    times: &[f64],
    censored: &[bool],
    levels: &[(f64, f64)],
    ln_tau: f64,
    ln_c: f64,
) -> Result<(f64, f64, Interval), ProjectionError> {
    if fit.levels < 2 {
        return Err(ProjectionError::Singular);
    }
    let sum_f: f64 = levels.iter().map(|l| l.1).sum();
    let x_bar = levels.iter().map(|&(x, f)| f * x).sum::<f64>() / sum_f;
    let (ln_s, mean_d) = combined(fit, levels, x_bar);
    let info = information(fit, x, x_bar, times, censored);
    let g = [-ln_c / fit.beta, 1.0, mean_d];
    let var = quadratic_form_inverse(&info, &g).ok_or(ProjectionError::Singular)?;
    let psi = ln_tau + fit.intercept + fit.slope * x_bar + ln_c / fit.beta - ln_s;
    let half = Z_95 * var.sqrt();
    let ln_eta_eff = fit.intercept + fit.slope * x_bar - ln_s;
    Ok((
        psi.exp(),
        ln_eta_eff.exp(),
        Interval {
            lower: (psi - half).exp(),
            upper: (psi + half).exp(),
        },
    ))
}

/// `ln η(V)` of the fitted law.
fn ln_eta(fit: &StressFit, x: f64) -> f64 {
    fit.intercept + fit.slope * x
}

/// The most the period-average life can exceed a breakdown time, as a
/// fraction of the projected life: `B / t_F` with
/// `B = P Σ_i f_i (η_eff / η(V_i) − 1)₊` (module documentation). `None`
/// without a period.
fn period_average_bound(
    fit: &StressFit,
    law: Law,
    levels: &[Level],
    ln_eta_eff: f64,
    period: Option<f64>,
    life: f64,
) -> Option<f64> {
    let period = period?;
    let excess: f64 = levels
        .iter()
        .filter(|l| is_active(l))
        .map(|l| {
            let ln_ratio = ln_eta_eff - ln_eta(fit, model_selection::covariate(law, l.voltage));
            l.fraction * ln_ratio.max(0.0).exp_m1()
        })
        .sum();
    Some(period * excess / life)
}

/// The active `(covariate, fraction)` levels of `law`, in the profile's order.
fn active_levels(law: Law, levels: &[Level]) -> Vec<(f64, f64)> {
    levels
        .iter()
        .filter(|l| is_active(l))
        .map(|l| (model_selection::covariate(law, l.voltage), l.fraction))
        .collect()
}

fn extrapolation(
    data: &Observations<'_>,
    levels: &[Level],
    fraction: f64,
    area_ratio: f64,
) -> Result<ProfileExtrapolation, ProjectionError> {
    let v_min = data.voltage.iter().copied().fold(f64::INFINITY, f64::min);
    let v_max = data.voltage.iter().copied().fold(0.0, f64::max);
    let (mut hi, mut lo) = (0.0_f64, f64::INFINITY);
    for v in levels.iter().filter(|l| is_active(l)).map(|l| l.voltage) {
        hi = hi.max(v);
        lo = lo.min(v);
    }
    let fraction_at_test_area =
        scale_cdf_to_area(fraction, 1.0 / area_ratio).map_err(ProjectionError::Area)?;
    let lowest_observed_fraction = lowest_observed_fraction(data).ok_or(ProjectionError::Fit(
        model_selection::FitError::LevelAllCensored,
    ))?;
    Ok(ProfileExtrapolation {
        highest_over_highest: hi / v_max,
        lowest_over_lowest: lo / v_min,
        longest_observed: data.times.iter().copied().fold(0.0, f64::max),
        fraction_at_test_area,
        lowest_observed_fraction,
        fraction_over_lowest: fraction_at_test_area / lowest_observed_fraction,
    })
}

/// Projects `data` to the use `profile` at failure fraction `fraction` under
/// each of the four laws and applies the candidate and spread rules of
/// [`super::projection::project`]. A profile of one level is that projection
/// at the level's voltage, bit for bit.
///
/// # Errors
///
/// [`ProjectionError`]: an argument out of range (an empty profile, a level
/// with a negative or non-finite voltage or fraction, fractions not summing
/// to 1 within [`FRACTION_SUM_TOL`], no level adding damage, a non-positive
/// period, temperature factor or area ratio, a `fraction` outside `(0, 1)`),
/// a law that cannot be fitted, or an unidentified parameter.
///
/// # Panics
///
/// Never in practice: the four fits always contain a best law.
pub fn project_profile(
    data: &Observations<'_>,
    profile: &UseProfile<'_>,
    fraction: f64,
) -> Result<ProfileProjection, ProjectionError> {
    validate_common(data)?;
    validate(profile)?;
    let ln_c = super::projection::ln_c(fraction, profile.area_ratio)?;
    let fits = fit_all(data)?;
    let best = fits
        .iter()
        .map(|(_, f)| f.aic())
        .fold(f64::INFINITY, f64::min);
    let longest = data.times.iter().copied().fold(0.0, f64::max);
    let mut laws = Vec::with_capacity(fits.len());
    for (law, fit) in &fits {
        let x: Vec<f64> = data
            .voltage
            .iter()
            .map(|&v| model_selection::covariate(*law, v))
            .collect();
        let (life, effective_scale, interval) = life_under_levels(
            fit,
            &x,
            data.times,
            data.censored,
            &active_levels(*law, profile.levels),
            profile.temperature_factor.ln(),
            ln_c,
        )?;
        let delta_aic = fit.aic() - best;
        laws.push(ProfileLawProjection {
            law: *law,
            fit: *fit,
            delta_aic,
            candidate: delta_aic <= CANDIDATE_DELTA_AIC,
            effective_scale,
            life,
            interval,
            life_over_longest: life / longest,
            period_average_bound: period_average_bound(
                fit,
                *law,
                profile.levels,
                effective_scale.ln(),
                profile.period,
                life,
            ),
        });
    }
    let extrapolation = extrapolation(data, profile.levels, fraction, profile.area_ratio)?;
    Ok(ProfileProjection {
        statement: statement(
            laws.iter()
                .map(|l| (l.law, l.delta_aic, l.candidate, l.life)),
        ),
        laws,
        extrapolation,
    })
}

/// The plain-text report of a profile projection: the profile, the statement
/// under the spread rule, the per-law table with the effective scale and the
/// period-average bound, and the extrapolation statement, which is always
/// printed.
#[must_use]
pub fn render_profile_projection(
    p: &ProfileProjection,
    profile: &UseProfile<'_>,
    fraction: f64,
) -> String {
    let mut s = String::new();
    let _ = write!(s, "Use profile:");
    for l in profile.levels {
        let _ = write!(s, " {:.4} V for {:.4};", l.voltage, l.fraction);
    }
    let _ = writeln!(s);
    match &p.statement {
        Statement::Agree {
            law,
            life,
            low,
            high,
        } => {
            let _ = writeln!(
                s,
                "Projected life at F = {fraction}: {life:.4e} ({}), candidate laws span {low:.4e} to {high:.4e} \
                 (ratio {:.2}, within the factor {SPREAD_FACTOR}).",
                law.heading(),
                high / low,
            );
        }
        Statement::Disagree { lives, ratio } => {
            let _ = writeln!(
                s,
                "No single projected life at F = {fraction}: the candidate laws differ by a factor {ratio:.2} \
                 (more than {SPREAD_FACTOR}).",
            );
            for (law, life) in lives {
                let _ = writeln!(s, "  {}: {life:.4e}", law.heading());
            }
        }
    }
    let _ = writeln!(s);
    let _ = writeln!(
        s,
        "| law | ΔAIC | status | effective scale | life at F | 95 % interval | life over longest | period-average bound |"
    );
    let _ = writeln!(s, "|---|---|---|---|---|---|---|---|");
    for l in &p.laws {
        let bound = match l.period_average_bound {
            Some(b) => format!("{b:.3e}"),
            None => "none (no period)".to_string(),
        };
        let _ = writeln!(
            s,
            "| {} | {:.2} | {} | {:.4e} | {:.4e} | {:.4e} to {:.4e} | {:.3} | {} |",
            l.law.heading(),
            l.delta_aic,
            if l.candidate { "candidate" } else { "rejected" },
            l.effective_scale,
            l.life,
            l.interval.lower,
            l.interval.upper,
            l.life_over_longest,
            bound,
        );
    }
    let e = &p.extrapolation;
    let _ = writeln!(s);
    let _ = writeln!(
        s,
        "Extrapolation: the highest active level is {:.3} of the highest and the lowest {:.3} of the lowest tested voltage; \
         the projected life of the best law is {:.3} of the longest observed time ({:.4e}); the target \
         fraction at the tested area is {:.3e}, {:.3} of the lowest observed failure fraction ({:.3e}).",
        e.highest_over_highest,
        e.lowest_over_lowest,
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
