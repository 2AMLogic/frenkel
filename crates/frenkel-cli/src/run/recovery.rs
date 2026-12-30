//! `[recovery]`: the runs of `frenkel::recovery` under the input's wave and
//! under its duty-identity reference. Nothing of the model is computed here.

use std::borrow::Cow;

use frenkel::compliance::quantile;
use frenkel::lattice::Lattice;
use frenkel::recovery::{self, Cycle, RecoverySample, DH0_1, DH0_2, EPS_R, NU0, P0_1, P0_2};

use super::user_parameter;
use crate::error::CliError;
use crate::input::recovery::reversed_field_name;
use crate::input::{NeighbourRule, RecoverySection};
use crate::output::recovery::{RecoveryQuantile, RecoverySummary, DUTY_IDENTITY};
use crate::output::{Column, ReportedParameter, T_BD_QUANTILE_LEVELS};

/// Sorted times, the never-percolating samples as infinity.
fn sorted_times(samples: &[RecoverySample], scale: f64) -> Vec<f64> {
    let mut t: Vec<f64> = samples
        .iter()
        .map(|s| s.t_bd.map_or(f64::INFINITY, |t| t / scale))
        .collect();
    t.sort_by(f64::total_cmp);
    t
}

/// The type-7 quantile of `sorted`, `None` if it rests on an infinite order
/// statistic.
fn finite_quantile(sorted: &[f64], p: f64) -> Option<f64> {
    // The rank is that of the whole cohort.
    let h = (sorted.len().checked_sub(1)?) as f64 * p;
    let lo = h.floor();
    // The highest order statistic the interpolation reads with a weight.
    let top = h.ceil() as usize;
    if !sorted[top].is_finite() {
        return None;
    }
    // Pass only the order statistics with a weight (one or two), so that
    // `0 * inf` cannot arise.
    quantile(&sorted[lo as usize..=top], h - lo)
}

fn never(samples: &[RecoverySample]) -> u64 {
    samples.iter().filter(|s| s.t_bd.is_none()).count() as u64
}

type RecoveryOutput = (
    RecoverySummary,
    Vec<ReportedParameter>,
    Vec<(Cow<'static, str>, Column)>,
);

/// Runs `[recovery]`.
pub(super) fn run_recovery(
    r: &RecoverySection,
    lattice: Lattice,
    rule: NeighbourRule,
) -> Result<RecoveryOutput, CliError> {
    let built = r.build()?;

    let mut reported = Vec::new();
    // The capture rate has no measured source: `assumed`, not `user`.
    let c = user_parameter("recovery.capture_rate", r.capture_rate, "1/s")?;
    reported.push(ReportedParameter::library("recovery.capture_rate", &c));
    for (key, n, unit) in [
        ("on_field", Some(r.on_field), "V/m"),
        ("off_field", Some(r.off_field), "V/m"),
        ("on_time", r.on_time, "s"),
        ("off_time", r.off_time, "s"),
        ("period", r.period, "s"),
        ("duty", r.duty, "1"),
        ("temperature", Some(r.temperature), "K"),
    ] {
        if let Some(n) = n {
            let key = format!("recovery.{key}");
            let p = user_parameter(&key, n, unit)?;
            reported.push(ReportedParameter::user(&key, &p));
        }
    }
    for (name, p) in [
        ("nu0", NU0),
        ("dH0_1", DH0_1),
        ("p0_1", P0_1),
        ("dH0_2", DH0_2),
        ("p0_2", P0_2),
        ("eps_r", EPS_R),
    ] {
        reported.push(ReportedParameter::library(&format!("recovery.{name}"), &p));
    }

    let first = r.first_sample.unwrap_or(0);
    let run = |cycle: &Cycle| {
        recovery::run(&lattice, rule.to_library(), cycle, r.seed, first, r.samples)
            .map_err(|e| CliError::Run(format!("[recovery] samples: {e}")))
    };
    let pulsed = run(&built.pulsed)?;
    let constant_on = run(&built.constant_on)?;

    let t = sorted_times(&pulsed, 1.0);
    let identity = sorted_times(&constant_on, built.duty);
    let quantiles = T_BD_QUANTILE_LEVELS
        .iter()
        .map(|&p| {
            let t_bd = finite_quantile(&t, p);
            let duty_identity_t_bd = finite_quantile(&identity, p);
            RecoveryQuantile {
                p,
                t_bd,
                duty_identity_t_bd,
                ratio_to_duty_identity: t_bd
                    .zip(duty_identity_t_bd)
                    .map(|(a, b)| a / b)
                    .filter(|x| x.is_finite()),
            }
        })
        .collect();

    let never_percolated = never(&pulsed);
    let (nx, ny, nz) = lattice.dims();
    let summary = RecoverySummary {
        seed: r.seed,
        first_sample: first,
        samples: r.samples,
        neighbour_rule: rule.name().to_owned(),
        cells: [nx, ny, nz],
        period: built.period,
        duty: built.duty,
        reversed_field: reversed_field_name(built.model.reversed).to_owned(),
        reversed_field_source: "assumed".to_owned(),
        reference: DUTY_IDENTITY.to_owned(),
        percolated: pulsed.len() as u64 - never_percolated,
        never_percolated,
        duty_identity_never_percolated: never(&constant_on),
        quantiles,
    };
    let columns = vec![
        (
            "sample".into(),
            Column::Index(pulsed.iter().map(|s| s.sample).collect()),
        ),
        (
            "defects".into(),
            Column::Count(pulsed.iter().map(|s| s.defects).collect()),
        ),
        (
            "t_BD".into(),
            Column::Float(
                pulsed
                    .iter()
                    .map(|s| s.t_bd.unwrap_or(f64::INFINITY))
                    .collect(),
            ),
        ),
        (
            "duty_identity_t_BD".into(),
            Column::OptionalFloat(
                constant_on
                    .iter()
                    .map(|s| s.t_bd.map(|t| t / built.duty))
                    .collect(),
            ),
        ),
        (
            "censored".into(),
            Column::Flag(pulsed.iter().map(|s| s.t_bd.is_none()).collect()),
        ),
    ];
    Ok((summary, reported, columns))
}

#[cfg(test)]
mod tests {
    use super::finite_quantile;

    #[test]
    fn a_quantile_on_a_never_percolating_sample_is_absent() {
        let t = [1.0, 2.0, 3.0, f64::INFINITY, f64::INFINITY];
        assert_eq!(finite_quantile(&t, 0.0), Some(1.0));
        assert_eq!(finite_quantile(&t, 0.125), Some(1.5));
        assert_eq!(finite_quantile(&t, 0.5), Some(3.0));
        assert_eq!(finite_quantile(&t, 0.51), None);
        assert_eq!(finite_quantile(&t, 1.0), None);
        assert_eq!(finite_quantile(&[], 0.5), None);
    }
}
