//! Lifetime projection under a **duty-cycled use voltage**: a periodic
//! profile of voltage levels with additive damage and no recovery (milestone
//! M11, issue #858), and the text of sections 5, 6 and 8 (the coverage study,
//! issue #888) of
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
//! covariate centred at the mean `x̄` of the **stress observations**, write
//! `a_ref = a + b x̄`, `d_i = x_i − x̄` for each active use level, and
//! `S = Σ_i f_i exp(−b d_i)`. Then
//!
//! ```text
//! ψ = ln t_F = ln τ + a_ref + ln(c) / β − ln S
//! ∂ψ/∂(ln β, a_ref, b) = ( −ln(c) / β,  1,  Σ_i ω_i d_i ),    ω_i = f_i g_i / ḡ
//! ```
//!
//! and `Var ψ = gᵀ I⁻¹ g` with the observed information `I` in the same
//! coordinates. The stress reference keeps `I` independent of the use profile.
//! Each level's share of damage `ω_i` weights its contribution to the slope
//! derivative. With one level its share is one and the slope derivative is
//! `x_u − x̄`, as in [`super::projection`] at that voltage.
//!
//! # The error of period averaging
//!
//! Within one period the deviation `Γ(t) − ḡ t` starts and ends at zero.
//! Its total rise equals its total fall in magnitude, `P Σ_i f_i (g_i − ḡ)₊`,
//! which bounds its absolute value at every phase. At the first crossing
//! `Γ(t_BD) = W`, this gives `|t_BD − W / ḡ| ≤ B`, where
//! `B = P Σ_i (ω_i − f_i)₊`. The same bound holds for each quantile.
//! For an on/off wave of duty `D`, `B = (1 − D) P`. With the on level first,
//! damage stays at or above its average line and breakdown is at or before
//! `W / ḡ`. Starting with the off level reverses the inequality.
//! A profile with a period reports `B / t_F` for each law in
//! [`ProfileLawProjection::period_average_bound`]. Section 5 of
//! `docs/reports/m11-projection.md` compares the approximation with Monte Carlo
//! breakdown times for four duty-cycled profiles.
//!
//! # What is not modelled
//!
//! - **Recovery.** With recovery between pulses ([`crate::recovery`]) the
//!   damage of a level depends on the history, `Γ` is not an integral and
//!   `1 / η_eff` is not a sum of rates. Nothing here detects or corrects that:
//!   a profile with recovery is outside this projection.
//! - A non-separable law (hydrogen release as a physical law) is projected by
//!   its fitted separable form, as in [`super::projection`].
//!
//! # The maximum voltage scale
//!
//! [`max_profile_voltage`] solves for the highest voltages that meet a target
//! life `t` at `F`. **The profile scales in voltage only**: every level becomes
//! `s V_i`, `s > 0`, with its fraction `f_i` unchanged. A 0 V level stays an
//! off state and a zero fraction stays dropped. The result is reported as the
//! **peak active voltage** `v = s max_active(V_i)` in volts, so
//! `s = v / max_active(V_i)`, and solves the point estimate
//!
//! ```text
//! t = τ · η_eff(s) · c^(1/β),      1 / η_eff(s) = Σ_active f_i / η(s V_i)
//! ```
//!
//! The bracket for `v`, the bisection tolerance and the typed outcomes
//! ([`MaxVoltage`], [`crate::stats::projection::NoLimit`]) are those of the
//! one-voltage solve of [`super::projection`]. The covariate of every law is
//! monotone in the voltage and all levels move together, so `η_eff(s)` is
//! monotone in `s`.

use std::fmt::Write as _;

use crate::comparison::{drive, AnchoredLaws, Law};
use crate::stats::model_selection::{self, Cell, StressFit};
use crate::stats::projection::{
    fit_all, information, ln_life_at_scale, lowest_observed_fraction, quadratic_form_inverse,
    solve_max_voltage, statement, study_cells, tally_cell, validate_common, CoverageResult,
    MaxVoltage, Observations, ProjectionError, Statement, Target, CANDIDATE_DELTA_AIC,
    SPREAD_FACTOR, STUDY_FRACTION, STUDY_USE_VOLTAGE,
};
use crate::stats::weibull::{scale_cdf_to_area, Interval};
use crate::stats::{BAND, REQUIRED_FAILURES};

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
    /// before the temperature, area and fraction factors. It can overflow
    /// even when the projected life and its period-average bound are finite.
    pub effective_scale: f64,
    /// Projected life at the target fraction.
    pub life: f64,
    /// 95 % interval of that life (delta method through the combined rate).
    pub interval: Interval,
    /// Projected life over the longest observed time.
    pub life_over_longest: f64,
    /// Bound on the absolute difference between the exact and period-average
    /// quantiles, as a fraction of `life`. `None` without a period.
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
    /// `fraction_at_test_area / lowest_observed_fraction`. A value below
    /// one means the target percentile is below the observed range.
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

/// The projected log-life and its interval, with the effective scale.
pub(super) struct LevelLife {
    pub(super) ln_life: f64,
    /// Standard error of `ln_life`, kept because the interval bounds may not
    /// be representable.
    pub(super) sd_ln: f64,
    pub(super) interval: Interval,
    effective_scale: f64,
}

/// The combined damage rate `ḡ = Σ_i f_i g_i = e^reference · total` of active
/// levels, with `terms[i] = f_i g_i e^(-reference)`.
struct CombinedRate {
    reference: f64,
    total: f64,
    terms: Vec<f64>,
}

impl CombinedRate {
    fn ln_eta_eff(&self) -> f64 {
        -(self.reference + self.total.ln())
    }
}

/// The combined rate of a fitted law over the active `levels` `(x_i, f_i)`.
fn combined_rate(fit: &StressFit, levels: &[(f64, f64)]) -> CombinedRate {
    // Scale rates relative to the fastest level, so equal rates give
    // weights exactly equal to their time fractions. If even the largest
    // weighted term would be subnormal, lower the reference just enough
    // to keep that term in the normal range.
    let mut rates: Vec<f64> = levels
        .iter()
        .map(|&(xi, _)| -(fit.intercept + fit.slope * xi))
        .collect();
    let max_log_rate = rates.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let max_log_term = rates
        .iter()
        .zip(levels)
        .map(|(&rate, &(_, fraction))| rate + fraction.ln())
        .fold(f64::NEG_INFINITY, f64::max);
    let reference = max_log_rate.min(max_log_term - f64::MIN_POSITIVE.ln());
    for (rate, &(_, fraction)) in rates.iter_mut().zip(levels) {
        *rate = fraction * (*rate - reference).exp();
    }
    CombinedRate {
        reference,
        total: rates.iter().sum(),
        terms: rates,
    }
}

/// `Σ_i (ω_i − f_i)₊`, the damage share of the faster levels in excess of
/// their time fraction: the dimensionless `B / P` of the module documentation.
///
/// `ω_i − f_i` is not formed by subtraction: for a level holding nearly the
/// whole period it rounds to zero although `B` is a large part of the life.
/// Instead each rate is taken as its difference `d_i = g_i − g_p` from the
/// level with the largest fraction, and `ω_i − f_i = f_i (d_i − d̄) / ḡ`,
/// with `d̄` the time mean of `d`. `levels` are the active ones and `idle` is
/// the fraction of the period that adds no damage (`g = 0`).
fn excess_share(fit: &StressFit, levels: &[(f64, f64)], idle: f64) -> f64 {
    let rate = combined_rate(fit, levels);
    let Some(&(x_p, _)) = levels.iter().max_by(|a, b| a.1.total_cmp(&b.1)) else {
        return 0.0;
    };
    let ln_g_p = -(fit.intercept + fit.slope * x_p) - rate.reference;
    let differences: Vec<f64> = levels
        .iter()
        .map(|&(xi, _)| {
            // ln g_i − ln g_p. `exp_m1` takes the non-positive one of the two
            // signs, so it cannot overflow.
            let step = -fit.slope * (xi - x_p);
            if step > 0.0 {
                -(ln_g_p + step).exp() * (-step).exp_m1()
            } else {
                ln_g_p.exp() * step.exp_m1()
            }
        })
        .collect();
    let time = idle + levels.iter().map(|&(_, f)| f).sum::<f64>();
    let mean: f64 = (levels
        .iter()
        .zip(&differences)
        .map(|(&(_, f), &d)| f * d)
        .sum::<f64>()
        - idle * ln_g_p.exp())
        / time;
    let excess: f64 = levels
        .iter()
        .zip(&differences)
        .map(|(&(_, f), &d)| (f * (d - mean)).max(0.0))
        .sum();
    excess / rate.total
}

/// The projected life of a fitted law under the active `levels` `(x_i, f_i)`
/// (covariate, positive fraction), with its scale and 95 % interval
/// by the delta method of the module documentation. The one-voltage projection of
/// [`super::projection`] is the case `levels = [(x_u, 1)]`.
pub(super) fn life_under_levels(
    law: Law,
    fit: &StressFit,
    data: &Observations<'_>,
    levels: &[(f64, f64)],
    ln_tau: f64,
    ln_c: f64,
) -> Result<LevelLife, ProjectionError> {
    if fit.levels < 2 {
        return Err(ProjectionError::Singular);
    }
    // Centre the information and its gradient in the observed stress data.
    // An extrapolated use voltage can be far outside the fitted range.
    let x: Vec<f64> = data
        .voltage
        .iter()
        .map(|&v| model_selection::covariate(law, v))
        .collect();
    let x_ref = x.iter().sum::<f64>() / x.len() as f64;
    let info = information(fit, &x, x_ref, data.times, data.censored);

    let rate = combined_rate(fit, levels);
    let ln_eta_eff = rate.ln_eta_eff();
    let CombinedRate { total, terms, .. } = rate;
    let mut mean_offset = 0.0;
    for (&(xi, _), rate) in levels.iter().zip(terms) {
        let share = rate / total;
        if share > 0.0 {
            mean_offset += share * (xi - x_ref);
        }
    }

    let g = [-ln_c / fit.beta, 1.0, mean_offset];
    let var = quadratic_form_inverse(&info, &g).ok_or(ProjectionError::Singular)?;
    let ln_life = ln_life_at_scale(fit, ln_eta_eff, ln_tau, ln_c);
    let sd_ln = var.sqrt();
    let half = Z_95 * sd_ln;
    Ok(LevelLife {
        ln_life,
        sd_ln,
        interval: Interval {
            lower: (ln_life - half).exp(),
            upper: (ln_life + half).exp(),
        },
        effective_scale: ln_eta_eff.exp(),
    })
}

/// Active `(covariate, fraction)` pairs at the requested voltages, in profile order.
fn active_levels(
    law: Law,
    levels: &[Level],
    scaled_voltage: impl Fn(f64) -> f64,
) -> Vec<(f64, f64)> {
    levels
        .iter()
        .filter(|l| is_active(l))
        .map(|l| {
            let x = model_selection::covariate(law, scaled_voltage(l.voltage));
            (x, l.fraction)
        })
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
    let idle: f64 = profile
        .levels
        .iter()
        .filter(|l| !is_active(l))
        .map(|l| l.fraction)
        .sum();
    let mut laws = Vec::with_capacity(fits.len());
    for (law, fit) in &fits {
        let levels = active_levels(*law, profile.levels, |v| v);
        let estimate = life_under_levels(
            *law,
            fit,
            data,
            &levels,
            profile.temperature_factor.ln(),
            ln_c,
        )?;
        let life = estimate.ln_life.exp();
        let delta_aic = fit.aic() - best;
        laws.push(ProfileLawProjection {
            law: *law,
            fit: *fit,
            delta_aic,
            candidate: delta_aic <= CANDIDATE_DELTA_AIC,
            effective_scale: estimate.effective_scale,
            life,
            interval: estimate.interval,
            life_over_longest: life / longest,
            period_average_bound: profile.period.map(|period| {
                let excess = excess_share(fit, &levels, idle);
                (period.ln() + excess.ln() - estimate.ln_life).exp()
            }),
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

/// The maximum voltage of one law under a scaled profile.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ProfileLawMaxVoltage {
    /// The law.
    pub law: Law,
    /// Its fit (power law and hydrogen release share one).
    pub fit: StressFit,
    /// AIC minus the best AIC over the four laws.
    pub delta_aic: f64,
    /// Whether the law is within [`CANDIDATE_DELTA_AIC`] of the best.
    pub candidate: bool,
    /// [`MaxVoltage::Limit`] holds the **peak active voltage** `s max_active(V_i)`
    /// in volts of the largest scale `s` whose projected life at `F` is at
    /// least the target life.
    pub max_voltage: MaxVoltage,
}

/// For each of the four laws, in [`Law::ALL`] order, the largest voltage scale
/// of `profile` that meets `target` under the period-average point estimate
/// (module documentation), reported as the peak active voltage in volts.
/// Every law has a result, so that all can be compared with
/// [`super::projection::project`]; `candidate` marks those the data do not
/// reject. No single number is chosen across laws. The bracket is in peak
/// volts, from the lowest tested voltage over
/// [`super::projection::BRACKET_FACTOR`] to the highest times it.
///
/// The absolute voltages of `profile` fix only the ratios between levels. Its
/// `period` is validated and otherwise unused: the solve does not report or
/// apply the period-average error bound. Call [`project_profile`] at the scaled
/// levels for that bound.
///
/// # Errors
///
/// [`ProjectionError`]: the profile and fraction errors of
/// [`project_profile`], a target life not positive and finite, a law that
/// cannot be fitted, or (as [`ProjectionError::Singular`]) fewer than two
/// stress levels.
pub fn max_profile_voltage(
    data: &Observations<'_>,
    profile: &UseProfile<'_>,
    target: &Target,
) -> Result<Vec<ProfileLawMaxVoltage>, ProjectionError> {
    validate_common(data)?;
    validate(profile)?;
    if !(target.life.is_finite() && target.life > 0.0) {
        return Err(ProjectionError::InvalidInput("target life not positive"));
    }
    let ln_c = super::projection::ln_c(target.fraction, profile.area_ratio)?;
    let ln_tau = profile.temperature_factor.ln();
    let fits = fit_all(data)?;
    let best = fits
        .iter()
        .map(|(_, f)| f.aic())
        .fold(f64::INFINITY, f64::min);
    let v_min = data.voltage.iter().copied().fold(f64::INFINITY, f64::min);
    let v_max = data.voltage.iter().copied().fold(0.0, f64::max);

    fits.into_iter()
        .map(|(law, fit)| {
            if fit.levels < 2 {
                return Err(ProjectionError::Singular);
            }
            let delta_aic = fit.aic() - best;
            Ok(ProfileLawMaxVoltage {
                law,
                fit,
                delta_aic,
                candidate: delta_aic <= CANDIDATE_DELTA_AIC,
                max_voltage: max_peak_voltage(
                    law,
                    &fit,
                    profile.levels,
                    (ln_tau, ln_c),
                    target.life,
                    (v_min, v_max),
                )?,
            })
        })
        .collect()
}

/// The largest peak voltage of one fitted law that meets the target `life`.
/// `levels` are the original profile, the log factors are `(ln τ, ln c)` and
/// `v_range` is the tested voltage range.
fn max_peak_voltage(
    law: Law,
    fit: &StressFit,
    levels: &[Level],
    (ln_tau, ln_c): (f64, f64),
    life: f64,
    v_range: (f64, f64),
) -> Result<MaxVoltage, ProjectionError> {
    let peak = levels
        .iter()
        .filter(|l| is_active(l))
        .map(|l| l.voltage)
        .fold(0.0, f64::max);
    let ln_life = |v: f64| {
        let scale = v / peak;
        let covariates = active_levels(law, levels, |original| {
            if original == peak {
                v
            } else if scale.is_normal() {
                // At scale one this preserves every original level exactly.
                scale * original
            } else {
                // The scale can overflow or underflow even for finite trial voltages.
                v * (original / peak)
            }
        });
        let ln_eta_eff = combined_rate(fit, &covariates).ln_eta_eff();
        ln_life_at_scale(fit, ln_eta_eff, ln_tau, ln_c)
    };
    solve_max_voltage(ln_life, life, v_range)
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

// ---------------------------------------------------------------- study

/// A use profile of the coverage study.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct StudyProfile {
    /// Name in the report.
    pub name: &'static str,
    /// Its levels.
    pub levels: &'static [Level],
}

/// The profiles of the coverage study (issue #888), chosen before any result
/// from the true damage rates alone: every level is below the lowest stress
/// voltage (2.45 V), and at least two active levels each carry a substantial
/// share of the damage under every generating law in profile A, and under the
/// E model and the power law in profile B (under 1/E its 2.2 V level
/// dominates). `assumed` test inputs.
pub const STUDY_PROFILES: [StudyProfile; 2] = [
    StudyProfile {
        name: "A",
        levels: &[
            Level {
                voltage: 2.0,
                fraction: 0.1,
            },
            Level {
                voltage: 1.9,
                fraction: 0.9,
            },
        ],
    },
    StudyProfile {
        name: "B",
        levels: &[
            Level {
                voltage: 2.2,
                fraction: 0.01,
            },
            Level {
                voltage: 2.0,
                fraction: 0.19,
            },
            Level {
                voltage: 1.9,
                fraction: 0.5,
            },
            Level {
                voltage: 0.0,
                fraction: 0.3,
            },
        ],
    },
];

/// The true life at [`STUDY_FRACTION`] of data generated by `law` under the
/// profile `levels`: `η_eff (-ln(1 - F))^(1/β)` with
/// `1 / η_eff = Σ_i f_i / η(V_i)` over the active levels and
/// `η(V) = λ(V_s)/λ(V)` as in [`model_selection::scales`]. From the known
/// parameters, not from a fit.
///
/// `η_eff` can overflow while the life, a fraction of it, is representable;
/// the product is then formed from logarithms. A life beyond `f64` is returned
/// as infinity.
#[must_use]
pub fn true_profile_life(law: Law, levels: &[Level]) -> f64 {
    let laws = AnchoredLaws::new(model_selection::ANCHOR_VOLTAGE);
    let rate = laws.get(law);
    let combined: f64 = levels
        .iter()
        .filter(|l| is_active(l))
        .map(|l| l.fraction * rate.rate(&drive(l.voltage)))
        .sum();
    let at_anchor = rate.rate(&drive(model_selection::ANCHOR_VOLTAGE));
    let eta = at_anchor / combined;
    let factor = (-(-STUDY_FRACTION).ln_1p()).powf(1.0 / model_selection::BETA);
    if combined.is_normal() && eta.is_finite() {
        return eta * factor;
    }
    // Each generating law has `ln η = a + b x` with `η = 1` at the anchor.
    // `b` is read from the rates at the study use voltage, where they are
    // representable, and the levels are then combined as fitted ones are.
    let x = |v: f64| model_selection::covariate(law, v);
    let x_anchor = x(model_selection::ANCHOR_VOLTAGE);
    let slope =
        (at_anchor / rate.rate(&drive(STUDY_USE_VOLTAGE))).ln() / (x(STUDY_USE_VOLTAGE) - x_anchor);
    let generating = StressFit {
        beta: model_selection::BETA,
        intercept: -slope * x_anchor,
        slope,
        log_likelihood: 0.0,
        n: 0,
        levels: 0,
        failures: 0,
    };
    let active = active_levels(law, levels, |v| v);
    (combined_rate(&generating, &active).ln_eta_eff() + factor.ln()).exp()
}

/// One cell of the coverage study under the profile `levels`, at
/// [`STUDY_FRACTION`], area ratio 1 and temperature factor 1. The samples are
/// those of [`super::projection::run_cell`] and only the generating law's form
/// is fitted, as there, so a one-level profile at
/// [`super::projection::STUDY_USE_VOLTAGE`] reproduces that cell exactly.
///
/// # Errors
///
/// [`ProjectionError::InvalidInput`] for a profile that
/// [`project_profile`] would refuse, or whose true life is not a positive
/// finite `f64` (no interval can be scored against it).
pub fn run_profile_cell(
    cell: &Cell,
    levels: &[Level],
    replicates: u32,
) -> Result<CoverageResult, ProjectionError> {
    validate(&UseProfile {
        levels,
        period: None,
        temperature_factor: 1.0,
        area_ratio: 1.0,
    })?;
    let ln_c = super::projection::ln_c(STUDY_FRACTION, 1.0)?;
    let active = active_levels(cell.law, levels, |v| v);
    let truth = true_profile_life(cell.law, levels);
    if !(truth.is_finite() && truth > 0.0) {
        return Err(ProjectionError::InvalidInput("true life not representable"));
    }
    Ok(tally_cell(cell, replicates, truth, |fit, data| {
        life_under_levels(cell.law, fit, data, &active, 0.0, ln_c)
            .ok()
            .map(|l| l.interval)
    }))
}

/// Runs every profile of [`STUDY_PROFILES`] over every cell of
/// [`super::projection::run_study`], profile by profile.
///
/// # Panics
///
/// Never in practice: the study profiles are valid.
#[must_use]
pub fn run_profile_study(replicates: u32) -> Vec<(StudyProfile, CoverageResult)> {
    STUDY_PROFILES
        .iter()
        .flat_map(|p| {
            study_cells().map(move |c| {
                let r = run_profile_cell(&c, p.levels, replicates).expect("valid study profile");
                (*p, r)
            })
        })
        .collect()
}

/// The standard error of a cell's coverage, `√(p (1 - p) / n)`.
fn coverage_se(r: &CoverageResult) -> f64 {
    let p = r.coverage();
    (p * (1.0 - p) / f64::from(r.successes().max(1))).sqrt()
}

/// The coverage table of the profile study (Markdown).
#[must_use]
pub fn render_profile_table(results: &[(StudyProfile, CoverageResult)]) -> String {
    let mut s = String::new();
    s.push_str(
        "| profile | generating law | V max / V min | n per level | mean failures | coverage | standard error | in 95 ± 2 % | required | fit errors |\n",
    );
    s.push_str("|---|---|---|---|---|---|---|---|---|---|\n");
    for (p, r) in results {
        let _ = writeln!(
            s,
            "| {} | {} | {} | {} | {:.1} | {:.3} | {:.4} | {} | {} | {} |",
            p.name,
            r.cell.law.heading(),
            r.cell.ratio,
            r.cell.n,
            r.mean_failures(),
            r.coverage(),
            coverage_se(r),
            if r.in_band() { "yes" } else { "no" },
            if r.required() { "yes" } else { "no" },
            r.errors,
        );
    }
    s
}

/// The summary lines of the profile study (Markdown): the profiles of
/// `results` in order of first appearance, the pass
/// count and every required cell outside the band.
#[must_use]
pub fn render_profile_summary(results: &[(StudyProfile, CoverageResult)]) -> String {
    let reps = results.first().map_or(0, |(_, r)| r.replicates);
    let mut s = String::new();
    let _ = writeln!(
        s,
        "{} cells, {reps} replicates each, seed `{:#018x}`, target fraction {STUDY_FRACTION}, area ratio 1, temperature factor 1.",
        results.len(),
        model_selection::SEED,
    );
    let mut profiles: Vec<StudyProfile> = Vec::new();
    for (p, _) in results {
        if !profiles.contains(p) {
            profiles.push(*p);
        }
    }
    for p in &profiles {
        let _ = write!(s, "Profile {}:", p.name);
        for l in p.levels {
            let _ = write!(s, " {} V for {};", l.voltage, l.fraction);
        }
        let _ = writeln!(s);
    }
    let required = results.iter().filter(|(_, r)| r.required()).count();
    let outside: Vec<_> = results
        .iter()
        .filter(|(_, r)| r.required() && !r.in_band())
        .collect();
    let _ = writeln!(
        s,
        "Cells with at least {REQUIRED_FAILURES} mean failures: {} of {required} inside 0.95 ± {BAND}.",
        required - outside.len(),
    );
    for (p, r) in outside {
        let _ = writeln!(
            s,
            "FAILED: profile {}, {}, V max / V min {}, n {}: coverage {:.3}.",
            p.name,
            r.cell.law.heading(),
            r.cell.ratio,
            r.cell.n,
            r.coverage(),
        );
    }
    let small = results.len() - required;
    let small_pass = results
        .iter()
        .filter(|(_, r)| !r.required() && r.in_band())
        .count();
    let _ = writeln!(
        s,
        "Smaller cells (reported, not required): {small_pass} of {small} inside the band.",
    );
    s
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::stats::projection::NoLimit;

    /// A flat and an increasing fit have no maximum. Set here by hand: a fit
    /// to flat data has a slope that is zero only to the fit's tolerance.
    #[test]
    fn a_flat_or_increasing_fit_has_no_maximum() {
        let levels = [
            Level {
                voltage: 1.0,
                fraction: 0.3,
            },
            Level {
                voltage: 0.5,
                fraction: 0.7,
            },
        ];
        for law in Law::ALL {
            // ln V and V rise with the voltage, t_ox / V falls.
            let rising =
                model_selection::covariate(law, 3.0) - model_selection::covariate(law, 2.0);
            for slope in [0.0, rising.signum()] {
                let fit = StressFit {
                    beta: 2.0,
                    intercept: 1.0,
                    slope,
                    log_likelihood: 0.0,
                    n: 30,
                    levels: 3,
                    failures: 30,
                };
                for life in [1.0e-300, 1.0, 1.0e300] {
                    let got = max_peak_voltage(law, &fit, &levels, (0.0, 0.0), life, (2.0, 3.0));
                    assert_eq!(
                        got,
                        Ok(MaxVoltage::NoLimit(NoLimit::NotDecreasing)),
                        "{law:?}, slope {slope}"
                    );
                }
            }
        }
    }
}
