//! The M9 pulsed-stress cases: the duty-cycle factor and the frequency term,
//! shared by `crates/frenkel/tests/pulsed_stress.rs`,
//! `crates/frenkel/tests/pulsed_frequency.rs` and the validation report
//! ([`crate::validation_report`]).
//!
//! Source: McPherson, AIP Advances 13, 055217 (2023),
//! doi:10.1063/5.0150268, Eqs. (16) to (21) and Fig. 19 (mark `[read]`, see
//! `docs/data-provenance.md`, the rows "`PulsedStress` duty-cycle test inputs
//! (#213)" and "Frequency-term test inputs (#235)"). The duty-cycle factor
//! `1 / D` is the first factor of Eq. (20). No number is taken from the paper
//! except the Fig. 19 slopes, which are read from a figure. The stress
//! values, the period, the horizon and the sample counts are illustrative
//! (`assumed`). The frequency-term exponent is calibrated to data the paper
//! compares with at second hand, so these cases check the implementation,
//! not the physics.
//!
//! The functions return the observables, not a pass or fail: the tolerance
//! belongs to the caller ([`Z`] for the statistical check, the constants
//! named below for the others). The test lattice and the breakdown-time
//! helper are shared with [`crate::projection_pulsed_validation`], the M11
//! check of the duty-cycled projection.

use std::fmt;

use crate::constants::{BOLTZMANN, ELEMENTARY_CHARGE};
use crate::integrator::{run, Problem, Stress};
use crate::kinetics::power_law::PowerLaw;
use crate::kinetics::thermochemical_e::ThermochemicalE;
use crate::kinetics::GenerationRate;
use crate::lattice::{Lattice, NeighbourRule};
use crate::parameter::Parameter;
use crate::stats::summary::mean_and_standard_error;
use crate::stress::{ConstantVoltage, FrequencyTerm, PulsedStress, MCPHERSON2023_P0};
use crate::testing::rel_err;

/// Oxide thickness of both cases, in m. Illustrative, `assumed`.
pub const T_OX: f64 = 2.0e-9;

/// Temperature of the duty-cycle case, in K (140 C). Illustrative, `assumed`.
pub const T_HOT: f64 = 413.15;

/// On voltage of the duty-cycle case, in V. Illustrative, `assumed`.
pub const V_ON: f64 = 4.0;

/// Period of the duty-cycle case, in s, small against `t_DC / D` (`t_DC` is
/// 0.05 to 0.5 s here). Illustrative, `assumed`.
pub const PERIOD: f64 = 1.0e-3;

/// Horizon of the duty-cycle case, in s: far past every breakdown time, and
/// 60 000 edges at [`PERIOD`]. Illustrative, `assumed`.
pub const HORIZON: f64 = 30.0;

/// Samples per run of the duty-cycle case. Illustrative, `assumed`.
pub const SAMPLES: u64 = 400;

/// Confidence of the statistical checks: 3.5 standard errors of the
/// difference (two-sided level about 5e-4 per duty). Illustrative, `assumed`.
pub const Z: f64 = 3.5;

/// Duty cycles of the duty-cycle case. Illustrative, `assumed`.
pub const DUTIES: [f64; 5] = [0.1, 0.3, 0.5, 0.7, 0.9];

/// Seed of the DC runs that the per-sample bound compares with, and of the
/// pulsed runs that share their random numbers.
pub const SEED_SHARED: u64 = 11;

/// Seed of the independent DC runs the mean is compared with.
pub const SEED_DC: u64 = 12;

/// Seed of the independent pulsed runs the mean is compared with.
pub const SEED_PULSED: u64 = 13;

/// Temperature of the frequency case, in K (125 C), the condition of
/// McPherson 2023, Fig. 19.
pub const T: f64 = 398.15;

/// Duty cycle of the frequency case, McPherson 2023, Fig. 19.
pub const DUTY: f64 = 0.5;

/// Lower end of the fitted frequency range, in Hz (Eq. (16)'s `f_0`).
pub const F0: f64 = 1.0e3;

/// Upper end of the fitted frequency range, in Hz.
pub const F_MAX: f64 = 1.0e9;

/// Horizon of the frequency case, in s: far past every breakdown time (the
/// longest is well under 1e4 s). Illustrative, `assumed`.
pub const FREQUENCY_HORIZON: f64 = 1.0e6;

/// Fields of the frequency case, in MV/cm (McPherson 2023, Fig. 19).
pub const FIELDS_MV_CM: [f64; 4] = [6.0, 8.0, 10.0, 12.0];

/// Frequencies at which the code's lifetime ratio is compared with Eq. (20),
/// in Hz.
pub const RATIO_FREQUENCIES: [f64; 5] = [1.0e3, 1.0e4, 1.0e6, 1.0e8, F_MAX];

/// Fig. 19's slopes at [`FIELDS_MV_CM`], read from the figure (`[read]`).
pub const FIG19_M: [f64; 4] = [0.14, 0.19, 0.24, 0.29];

/// Eq. (20)'s slopes as the issue states them (hand arithmetic, checked
/// against the formula by [`eq20_slope_vs_stated`]).
pub const EQ20_M: [f64; 4] = [0.148, 0.197, 0.247, 0.296];

/// Samples per end of the Monte Carlo slope test. `assumed`: from a measured
/// spread, see `sample_spread_is_measured` in `pulsed_frequency.rs`.
pub const FREQUENCY_SAMPLES: u64 = 400;

/// Reference for [`code_ratio_error`]: the code's ratio is Eq. (20) to
/// rounding.
pub const CODE_RATIO_TOL: f64 = 1e-10;

/// Reference for [`eq20_slope_vs_fig19`]: the band stated by the roadmap
/// clause for a figure read.
pub const FIG19_TOL: f64 = 0.01;

/// Reference for [`eq20_slope_vs_stated`].
pub const EQ20_TOL: f64 = 5e-4;

/// Why a case could not be evaluated (a library call failed).
#[derive(Debug, Clone, PartialEq)]
pub struct PulsedError(pub String);

impl fmt::Display for PulsedError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.0)
    }
}

impl std::error::Error for PulsedError {}

pub(crate) fn err(what: &str, e: impl fmt::Debug) -> PulsedError {
    PulsedError(format!("{what}: {e:?}"))
}

/// The `6 x 6 x 2` test lattice, `a0` = 1 nm (`assumed`).
pub(crate) fn lattice() -> Result<Lattice, PulsedError> {
    crate::testing::lattice_with(1.0e-9, 6, 2).map_err(|e| err("lattice", e))
}

/// The breakdown times of `samples` samples of `stress` under `law`, with the
/// closed-form cumulative `gamma`. Shared with
/// [`crate::projection_pulsed_validation`].
pub(crate) fn breakdown_times(
    stress: &dyn Stress,
    law: &dyn GenerationRate,
    gamma: &(dyn Fn(f64) -> f64 + Sync),
    seed: u64,
    samples: u64,
) -> Result<Vec<f64>, PulsedError> {
    let p = Problem::new(lattice()?, NeighbourRule::Face, law, stress)
        .map_err(|e| err("problem", e))?
        .with_cumulative(gamma);
    run(&p, seed, 0, samples)
        .map_err(|e| err("run", e))?
        .iter()
        .map(|r| {
            r.t_bd
                .ok_or_else(|| PulsedError("a sample did not break down before the horizon".into()))
        })
        .collect()
}

/// The unipolar pulsed stress of the duty-cycle case at `duty`.
///
/// # Errors
///
/// [`PulsedError`] if the stress is refused.
pub fn pulsed(duty: f64) -> Result<PulsedStress, PulsedError> {
    PulsedStress::new(PERIOD, duty, V_ON, 0.0, T_OX, T_HOT, HORIZON).map_err(|e| err("stress", e))
}

/// The power law of the duty-cycle case.
///
/// # Errors
///
/// [`PulsedError`] if the law is refused.
pub fn power_law() -> Result<PowerLaw, PulsedError> {
    PowerLaw::new(T_OX).map_err(|e| err("power law", e))
}

/// `t_BD` of [`SAMPLES`] samples of the constant-voltage reference (the DC
/// time `t_DC`) at `seed`.
///
/// # Errors
///
/// [`PulsedError`] if a library call fails.
pub fn dc_times(seed: u64) -> Result<Vec<f64>, PulsedError> {
    let law = power_law()?;
    let cv = ConstantVoltage::new(V_ON, T_OX, T_HOT);
    breakdown_times(&cv, &law, &cv.cumulative(&law), seed, SAMPLES)
}

/// `t_BD` of [`SAMPLES`] samples at `duty` and `seed`.
///
/// # Errors
///
/// [`PulsedError`] if a library call fails.
pub fn pulsed_times(duty: f64, seed: u64) -> Result<Vec<f64>, PulsedError> {
    let law = power_law()?;
    let s = pulsed(duty)?;
    breakdown_times(&s, &law, &s.cumulative(&law), seed, SAMPLES)
}

/// The mean duty-cycle factor at `duty`, in standard errors: mean `D t_pulsed`
/// (seed [`SEED_PULSED`]) against `dc_other`, the independent DC times (seed
/// [`SEED_DC`], from [`dc_times`]), as
/// `(|D mean(t_pulsed) - mean(t_DC)| - D (1 - D) P) / SE`, where `SE` is the
/// standard error of the difference. The band `D (1 - D) P` is the largest
/// per-sample sawtooth excess. The reference is [`Z`].
///
/// # Errors
///
/// [`PulsedError`] if a library call fails.
pub fn duty_mean_excess(duty: f64, dc_other: &[f64]) -> Result<f64, PulsedError> {
    let (mp, sp) = mean_and_standard_error(&pulsed_times(duty, SEED_PULSED)?);
    let (md, sd) = mean_and_standard_error(dc_other);
    let se = (duty * duty * sp * sp + sd * sd).sqrt();
    Ok(((duty * mp - md).abs() - duty * (1.0 - duty) * PERIOD) / se)
}

/// The worst [`duty_mean_excess`] over [`DUTIES`]. The reference is [`Z`].
///
/// # Errors
///
/// [`PulsedError`] if a library call fails.
pub fn duty_factor_worst() -> Result<f64, PulsedError> {
    let dc_other = dc_times(SEED_DC)?;
    DUTIES.iter().try_fold(f64::NEG_INFINITY, |worst, &d| {
        Ok(worst.max(duty_mean_excess(d, &dc_other)?))
    })
}

/// The voltage of `mv_cm` MV/cm across [`T_OX`], in V.
#[must_use]
pub fn volts(mv_cm: f64) -> f64 {
    mv_cm * 1.0e8 * T_OX
}

fn dh0() -> f64 {
    // 2.4 eV, the value of McPherson 2023 as recorded on #213.
    2.4 * ELEMENTARY_CHARGE.value()
}

/// The law for the frequency term: `L = L(f0)`, `p0` of the paper.
/// `lambda_ref` is a calibration constant that cancels in every ratio
/// (`assumed`, 1/s) and `E_ref`, `T_ref` are set to the test condition so the
/// rate at `f0` is `lambda_ref`.
///
/// # Errors
///
/// [`PulsedError`] if the law is refused.
pub fn frequency_law(term: &FrequencyTerm, field: f64) -> Result<ThermochemicalE, PulsedError> {
    ThermochemicalE::new(
        Parameter::assumed(1.0, "1/s"),
        Parameter::assumed(field, "V/m"),
        Parameter::assumed(T, "K"),
        Parameter::assumed(dh0(), "J"),
        MCPHERSON2023_P0,
        term.reference_local_field_factor(),
    )
    .map_err(|e| err("thermochemical-E law", e))
}

/// Pulsed stress at `freq` and `duty` and `mv_cm`, without edges, with the
/// frequency term `term`.
///
/// # Errors
///
/// [`PulsedError`] if the stress or the term is refused.
pub fn frequency_stress(
    freq: f64,
    duty: f64,
    mv_cm: f64,
    term: &FrequencyTerm,
) -> Result<PulsedStress, PulsedError> {
    PulsedStress::without_edges(
        1.0 / freq,
        duty,
        volts(mv_cm),
        0.0,
        T_OX,
        T,
        FREQUENCY_HORIZON,
    )
    .map_err(|e| err("stress", e))?
    .with_frequency_term(*term)
    .map_err(|e| err("frequency term", e))
}

/// Eq. (20)'s exponential, coded from the paper independently of the
/// library: `exp{eps_r [1 - (f0/f)^n] p0 E / (3 kT)}`.
#[must_use]
pub fn eq20_factor(freq: f64, mv_cm: f64) -> f64 {
    let (eps, n) = (4.0, 0.01);
    let p0_e = MCPHERSON2023_P0.value() * mv_cm * 1.0e8;
    (eps * (1.0 - (F0 / freq).powf(n)) * p0_e / (3.0 * BOLTZMANN.value() * T)).exp()
}

/// Eq. (20)'s log-log slope from [`F0`] to [`F_MAX`] at `mv_cm`.
#[must_use]
pub fn eq20_slope(mv_cm: f64) -> f64 {
    eq20_factor(F_MAX, mv_cm).ln() / (F_MAX / F0).ln()
}

/// `t_BD` of [`FREQUENCY_SAMPLES`] samples of `stress` under `law`, at
/// `seed`.
///
/// # Errors
///
/// [`PulsedError`] if a library call fails.
pub fn frequency_times(
    stress: &PulsedStress,
    law: &ThermochemicalE,
    seed: u64,
) -> Result<Vec<f64>, PulsedError> {
    breakdown_times(
        stress,
        law,
        &stress.cumulative(law),
        seed,
        FREQUENCY_SAMPLES,
    )
}

/// The worst relative difference, over [`FIELDS_MV_CM`] and
/// [`RATIO_FREQUENCIES`], between the lifetime ratio `t(f) / t(f0)` the code
/// gives (the thermochemical-E rate at the scaled field) and [`eq20_factor`].
/// The reference is [`CODE_RATIO_TOL`].
///
/// # Errors
///
/// [`PulsedError`] if a library call fails.
pub fn code_ratio_error() -> Result<f64, PulsedError> {
    let term = FrequencyTerm::mcpherson_2023();
    let mut worst = 0.0_f64;
    for mv_cm in FIELDS_MV_CM {
        let law = frequency_law(&term, mv_cm * 1.0e8)?;
        let g_f0 = law.rate(&frequency_stress(F0, DUTY, mv_cm, &term)?.drive(0.0, 0));
        for f in RATIO_FREQUENCIES {
            let g_f = law.rate(&frequency_stress(f, DUTY, mv_cm, &term)?.drive(0.0, 0));
            worst = worst.max(rel_err(g_f0 / g_f, eq20_factor(f, mv_cm)));
        }
    }
    Ok(worst)
}

/// The worst `|m - fig|` over [`FIELDS_MV_CM`], `m` being [`eq20_slope`] and
/// `fig` [`FIG19_M`]. The reference is [`FIG19_TOL`].
#[must_use]
pub fn eq20_slope_vs_fig19() -> f64 {
    worst_slope_difference(&FIG19_M)
}

/// The worst `|m - stated|` over [`FIELDS_MV_CM`], `stated` being
/// [`EQ20_M`]. The reference is [`EQ20_TOL`].
#[must_use]
pub fn eq20_slope_vs_stated() -> f64 {
    worst_slope_difference(&EQ20_M)
}

fn worst_slope_difference(want: &[f64; 4]) -> f64 {
    FIELDS_MV_CM
        .iter()
        .zip(want)
        .map(|(&mv_cm, &w)| (eq20_slope(mv_cm) - w).abs())
        .fold(0.0, f64::max)
}
