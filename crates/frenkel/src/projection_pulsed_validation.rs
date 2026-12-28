//! The duty-cycled lifetime projection against `PulsedStress` Monte Carlo
//! (M11, issue #858): the generated block of section 5 of
//! `docs/reports/m11-projection.md`, shared by
//! `crates/frenkel/tests/projection_profile.rs` and the `m11_projection`
//! example.
//!
//! # The check
//!
//! `stats::projection_profile` projects a fitted law to a periodic profile
//! with the period-average approximation. Here the stress data are simulated
//! rather than drawn from a Weibull: [`STRESS_SAMPLES`] constant-voltage
//! breakdown times of the integrator at each of [`STRESS_VOLTAGES`], the
//! power law on the `6 x 6 x 2` test lattice of [`crate::pulsed_validation`]
//! at [`crate::pulsed_validation::T_HOT`]. No law is given a recovery model
//! (the integrator's time-change path has none: damage is additive, the
//! assumption of the projection). The four laws are fitted to these data and
//! projected under each [`Case`] of [`CASES`]: a square wave of period
//! [`crate::pulsed_validation::PERIOD`] at [`crate::pulsed_validation::V_ON`],
//! with the off voltage and duty of the case.
//!
//! The same law is then run under that wave as a
//! `PulsedStress` ([`crate::stress::PulsedStress`]), [`PULSED_SAMPLES`] samples
//! per case from its own seed, and the empirical life at the failure
//! fraction [`FRACTION`] (the type-7 quantile of the breakdown times) is
//! compared with the projected life. The two agree when
//!
//! ```text
//! |ln q̂_F − ln t_F| ≤ Z · sqrt(sd_emp² + sd_fit²) + B / t_F
//! ```
//!
//! with, all fixed before the run:
//!
//! - `Z` = [`Z`], the level of the M9 duty-cycle check (two-sided about 5e-4
//!   per case), `assumed`;
//! - `sd_fit`, the standard deviation of `ln t_F` of the best law's fit,
//!   recovered from its 95 % interval as `(ln upper − ln lower) / (2 z)`;
//! - `sd_emp`, the sampling standard deviation of the log quantile of `m`
//!   Weibull times of the fitted shape `β`. The sample quantile is
//!   asymptotically normal, `Var(q̂_F) = F (1 − F) / (m f(q_F)²)` **\[textbook\]**,
//!   and for a Weibull `f(q_F) = (β / q_F) (−ln(1 − F)) (1 − F)`, so
//!   `sd_emp² = F / (m β² (−ln(1 − F))² (1 − F))`;
//! - `B / t_F`, the period-average bound of the best law
//!   ([`crate::stats::projection_profile`]): the sawtooth makes every
//!   breakdown time at most `B` shorter than the period-average value, and
//!   the check must not count that as a disagreement.
//!
//! The functions return the observables ([`PulsedCase`]); the test asserts
//! [`PulsedCase::agrees`] of every case and the report block. The lattice's
//! breakdown times are not exactly Weibull, so a quantile of a fitted law
//! carries a shape error that is in neither `sd`: the report states it
//! (section 5). Every voltage, sample count, seed, duty, period and fraction
//! is an `assumed` test input (`docs/data-provenance.md`, row "duty-cycled
//! projection test inputs (#858)").

use std::fmt::Write as _;

use crate::compliance::quantile;
use crate::pulsed_validation::{
    breakdown_times, err, power_law, PulsedError, PERIOD, T_HOT, T_OX, V_ON,
};
use crate::stats::model_selection::Sample;
use crate::stats::projection::{Observations, Statement, Z_95};
use crate::stats::projection_profile::{project_profile, Level, UseProfile};
use crate::stats::weibull::Interval;
use crate::stress::{ConstantVoltage, PulsedStress};

/// Stress voltages of the simulated stress data, V: the on voltage and the
/// ones a ratio 1.3 below and above it (the on level lies inside the data).
/// Illustrative, `assumed`.
pub const STRESS_VOLTAGES: [f64; 3] = [3.5, V_ON, 4.5];

/// Breakdown times per stress voltage. Illustrative, `assumed`.
pub const STRESS_SAMPLES: u64 = 400;

/// First seed of the stress runs; voltage `i` of [`STRESS_VOLTAGES`] runs from
/// `SEED_STRESS + i`. `assumed`.
pub const SEED_STRESS: u64 = 21;

/// First seed of the pulsed runs; case `i` of [`CASES`] runs from
/// `SEED_PULSED + i`. `assumed`.
pub const SEED_PULSED: u64 = 31;

/// Breakdown times per pulsed case. Illustrative, `assumed`: with the fitted
/// shape near 1.8 it puts the empirical log quantile within about 1.2 % (one
/// standard deviation) of its expectation.
pub const PULSED_SAMPLES: u64 = 20_000;

/// Failure fraction at which the lives are compared. Illustrative, `assumed`:
/// low enough to be a life of interest, high enough for the empirical
/// quantile to be precise at [`PULSED_SAMPLES`].
pub const FRACTION: f64 = 0.1;

/// Horizon of every pulsed run, s: far past every breakdown time (the
/// longest is well under 10 s). Illustrative, `assumed`.
pub const PULSED_HORIZON: f64 = 1.0e4;

/// The tolerance in standard deviations of `ln life` per case (module
/// documentation). `assumed`, fixed before the run.
pub const Z: f64 = 3.5;

/// The largest period-average bound, as a fraction of the life, that a case
/// may have to count as a check of the period-average approximation: above
/// it the sawtooth is part of the answer, not a rounding. `assumed`.
pub const PERIOD_BOUND_MAX: f64 = 0.01;

/// One pulsed case: a square wave of duty `duty` between [`V_ON`] and
/// `off_voltage`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Case {
    /// On fraction of the period.
    pub duty: f64,
    /// Voltage of the off fraction, V (0: no damage off).
    pub off_voltage: f64,
}

/// Every case, in report order: three partial duties with an off state, and
/// one wave with both levels active. Illustrative, `assumed`.
pub const CASES: [Case; 4] = [
    Case {
        duty: 0.2,
        off_voltage: 0.0,
    },
    Case {
        duty: 0.5,
        off_voltage: 0.0,
    },
    Case {
        duty: 0.8,
        off_voltage: 0.0,
    },
    Case {
        duty: 0.5,
        off_voltage: 3.9,
    },
];

/// The levels of a case: the on and the off state over one period.
fn levels(case: &Case) -> [Level; 2] {
    [
        Level {
            voltage: V_ON,
            fraction: case.duty,
        },
        Level {
            voltage: case.off_voltage,
            fraction: 1.0 - case.duty,
        },
    ]
}

/// The result of one case.
#[derive(Debug, Clone, PartialEq)]
pub struct PulsedCase {
    /// The case.
    pub case: Case,
    /// Its index in [`CASES`].
    pub index: usize,
    /// The seed of its pulsed run.
    pub seed: u64,
    /// Breakdown times of the pulsed run.
    pub samples: u64,
    /// The projected life at [`FRACTION`] (the best law's; the candidates
    /// agree).
    pub predicted: f64,
    /// The best law's 95 % interval of it.
    pub interval: Interval,
    /// `sd_fit`, the standard deviation of the log projected life.
    pub fit_sd: f64,
    /// The empirical life at [`FRACTION`] of the pulsed run.
    pub empirical: f64,
    /// `sd_emp`, the sampling standard deviation of its logarithm.
    pub empirical_sd: f64,
    /// `B / t_F`, the period-average bound of the best law.
    pub period_bound: f64,
    /// `|ln q̂_F − ln t_F|`.
    pub deviation: f64,
    /// `Z · sqrt(sd_emp² + sd_fit²) + B / t_F`.
    pub tolerance: f64,
    /// `deviation <= tolerance`.
    pub agrees: bool,
}

/// The simulated stress data: [`STRESS_SAMPLES`] constant-voltage breakdown
/// times at each of [`STRESS_VOLTAGES`], none censored, in level-major order.
///
/// # Errors
///
/// [`PulsedError`] if a library call fails.
pub fn stress_sample() -> Result<Sample, PulsedError> {
    let law = power_law()?;
    let mut s = Sample {
        times: Vec::new(),
        censored: Vec::new(),
        voltage: Vec::new(),
    };
    for (i, &v) in STRESS_VOLTAGES.iter().enumerate() {
        let cv = ConstantVoltage::new(v, T_OX, T_HOT);
        let times = breakdown_times(
            &cv,
            &law,
            &cv.cumulative(&law),
            SEED_STRESS + i as u64,
            STRESS_SAMPLES,
        )?;
        s.times.extend(times);
        s.censored
            .extend(std::iter::repeat_n(false, STRESS_SAMPLES as usize));
        s.voltage
            .extend(std::iter::repeat_n(v, STRESS_SAMPLES as usize));
    }
    Ok(s)
}

/// The stress data as the observations of a projection.
fn observations(s: &Sample) -> Observations<'_> {
    Observations {
        times: &s.times,
        censored: &s.censored,
        voltage: &s.voltage,
    }
}

/// Runs case `index` of [`CASES`] against the stress `sample` of
/// [`stress_sample`]: the projection under the case's profile and the
/// `PulsedStress` Monte Carlo of the generating law, compared at
/// [`FRACTION`] (module documentation).
///
/// # Errors
///
/// [`PulsedError`] if a library call fails, or if the candidate laws
/// disagree at the profile: the check is of the period-average rule and
/// needs one number.
///
/// # Panics
///
/// If `index` is not an index of [`CASES`].
pub fn run_case(index: usize, sample: &Sample) -> Result<PulsedCase, PulsedError> {
    let case = CASES[index];
    let levels = levels(&case);
    let profile = UseProfile {
        levels: &levels,
        period: Some(PERIOD),
        temperature_factor: 1.0,
        area_ratio: 1.0,
    };
    let projection = project_profile(&observations(sample), &profile, FRACTION)
        .map_err(|e| err("profile projection", e))?;
    let Statement::Agree { life, .. } = projection.statement else {
        return Err(PulsedError(
            "the candidate laws disagree at the profile; no single predicted life".into(),
        ));
    };
    let best = projection
        .laws
        .iter()
        .filter(|l| l.candidate)
        .min_by(|a, b| a.delta_aic.total_cmp(&b.delta_aic))
        .expect("a statement of agreed candidates has a best law");
    let law = power_law()?;
    let stress = PulsedStress::without_edges(
        PERIOD,
        case.duty,
        V_ON,
        case.off_voltage,
        T_OX,
        T_HOT,
        PULSED_HORIZON,
    )
    .map_err(|e| err("stress", e))?;
    let seed = SEED_PULSED + index as u64;
    let times = breakdown_times(
        &stress,
        &law,
        &stress.cumulative(&law),
        seed,
        PULSED_SAMPLES,
    )?;
    let mut sorted = times;
    sorted.sort_by(f64::total_cmp);
    let empirical =
        quantile(&sorted, FRACTION).ok_or_else(|| PulsedError("no empirical quantile".into()))?;
    let fit_sd = (best.interval.upper / best.interval.lower).ln() / (2.0 * Z_95);
    let l1 = -(-FRACTION).ln_1p();
    let empirical_sd = (FRACTION / (1.0 - FRACTION)).sqrt()
        / (best.fit.beta * l1 * (PULSED_SAMPLES as f64).sqrt());
    let period_bound = best
        .period_average_bound
        .expect("the profile carries its period");
    let deviation = (empirical.ln() - life.ln()).abs();
    let tolerance = Z * (empirical_sd * empirical_sd + fit_sd * fit_sd).sqrt() + period_bound;
    Ok(PulsedCase {
        case,
        index,
        seed,
        samples: PULSED_SAMPLES,
        predicted: life,
        interval: best.interval,
        fit_sd,
        empirical,
        empirical_sd,
        period_bound,
        deviation,
        tolerance,
        agrees: deviation <= tolerance,
    })
}

/// Runs every case of [`CASES`] on one stress sample, in order.
///
/// # Errors
///
/// [`PulsedError`] as [`stress_sample`] and [`run_case`].
pub fn run_cases() -> Result<Vec<PulsedCase>, PulsedError> {
    let sample = stress_sample()?;
    (0..CASES.len()).map(|i| run_case(i, &sample)).collect()
}

/// The report block: the inputs, then one row per case (Markdown).
#[must_use]
pub fn render_pulsed(cases: &[PulsedCase]) -> String {
    let mut s = String::new();
    let _ = writeln!(
        s,
        "{} cases, {} samples each, seeds {} to {}, period {} s, on voltage {} V, failure fraction {}, tolerance {} standard deviations; \
         stress data: {} breakdown times per level at {}, {} and {} V (seed {} + level), power law on the 6 x 6 x 2 test lattice at {} K, no recovery.",
        cases.len(),
        PULSED_SAMPLES,
        SEED_PULSED,
        SEED_PULSED + cases.len() as u64 - 1,
        PERIOD,
        V_ON,
        FRACTION,
        Z,
        STRESS_SAMPLES,
        STRESS_VOLTAGES[0],
        STRESS_VOLTAGES[1],
        STRESS_VOLTAGES[2],
        SEED_STRESS,
        T_HOT,
    );
    let _ = writeln!(
        s,
        "| duty | off voltage (V) | predicted life at F | 95 % interval | empirical life at F | fit sd | empirical sd | period-average bound | deviation | tolerance | agrees |"
    );
    let _ = writeln!(s, "|---|---|---|---|---|---|---|---|---|---|---|");
    for c in cases {
        let _ = writeln!(
            s,
            "| {} | {} | {:.4e} | {:.4e} to {:.4e} | {:.4e} | {:.3} | {:.3} | {:.1e} | {:.3} | {:.3} | {} |",
            c.case.duty,
            c.case.off_voltage,
            c.predicted,
            c.interval.lower,
            c.interval.upper,
            c.empirical,
            c.fit_sd,
            c.empirical_sd,
            c.period_bound,
            c.deviation,
            c.tolerance,
            if c.agrees { "yes" } else { "NO" },
        );
    }
    s
}
