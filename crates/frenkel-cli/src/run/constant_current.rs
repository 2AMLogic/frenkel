//! `stress.mode = "constant_current"` (#921) on
//! `frenkel::stress::ConstantCurrent`: the film of `[stress.conduction]` on
//! the `[lattice]`, and the sample runner that also recovers the stack
//! voltage at breakdown.

use std::collections::BTreeMap;

use frenkel::conduction::stack::{SeriesCircuit, StackIv};
use frenkel::conduction::ConductionLayer;
use frenkel::fields::Layer;
use frenkel::integrator::{self, Problem, SampleResult, StressFailure};
use frenkel::lattice::Lattice;
use frenkel::parameter::{Parameter, Source};
use frenkel::rng::{run_samples, TooManySamples};
use frenkel::stress::{ConstantCurrent, ConstantCurrentError};

use super::stack::{build_mechanisms, paired_windows, window_summaries};
use super::{reported_user, stress_refused};
use crate::error::CliError;
use crate::input::{IntegratorSection, Number, StressSection};
use crate::output::{ReportedParameter, StackMechanismWindow};

/// The film a constant current flows through, with the stress numbers.
pub(super) struct Film {
    stack: StackIv,
    current: f64,
    v_max: f64,
    thickness: f64,
    temperature: f64,
    /// Every `[stress]` number, as `user`.
    pub(super) reported: Vec<ReportedParameter>,
    /// The `direct_tunnelling` energy windows at the defect-free operating
    /// point.
    pub(super) windows: BTreeMap<String, StackMechanismWindow>,
}

impl Film {
    /// Builds the film and solves its defect-free operating point, so an
    /// unreachable target is refused before any sample runs.
    pub(super) fn build(s: &StressSection, lattice: Lattice) -> Result<Self, CliError> {
        let given = "checked by Input::parse";
        let c = s.conduction.as_ref().expect(given);
        let mut reported = Vec::new();
        let mut user = |key: &str, n: Number, unit: &'static str| {
            reported_user(&mut reported, key, n, unit).map(|p| p.value())
        };
        let temperature = user("stress.temperature", s.temperature.expect(given), "K")?;
        let current = user("stress.current", s.current.expect(given), "A")?;
        let v_max = user("stress.v_max", s.v_max.expect(given), "V")?;
        let eps_r = user("stress.conduction.eps_r", c.eps_r, "1")?;
        let offset = user("stress.conduction.barrier_offset", c.barrier_offset, "eV")?;
        let mass = user("stress.conduction.mass_ratio", c.mass_ratio, "1")?;
        let mechanisms = build_mechanisms(
            "stress.conduction",
            &c.mechanisms,
            lattice.a0(),
            &mut reported,
        )?;
        let invalid = |what: &str, e: &dyn std::fmt::Display| {
            CliError::Invalid(format!("[stress.conduction] {what}: {e}"))
        };
        let thickness = lattice.thickness().value();
        let film = ConductionLayer::from_ev(
            Layer::new(thickness, eps_r),
            offset,
            Source::Assumed,
            mass,
            Source::Assumed,
        )
        .map_err(|e| invalid("film", &e))?;
        let zero = |unit| Parameter::assumed(0.0, unit);
        // The terminal is the film: no series resistance, no shunt.
        let circuit =
            SeriesCircuit::new(zero("ohm"), zero("S")).map_err(|e| invalid("circuit", &e))?;
        let stack = StackIv::new(vec![film], lattice, mechanisms, temperature, circuit)
            .map_err(|e| invalid("stack", &e))?;
        let mut out = Self {
            stack,
            current,
            v_max,
            thickness,
            temperature,
            reported,
            windows: BTreeMap::new(),
        };
        let v = out.stress()?.operating_point(&[]).map_err(refused)?.v_c;
        let windows = out
            .stack
            .mechanism_windows(v, &[1])
            .map_err(|e| CliError::Run(format!("[stress.conduction]: {e}")))?;
        out.windows = window_summaries(paired_windows(windows, &c.mechanisms));
        Ok(out)
    }

    /// The library stress on this film.
    pub(super) fn stress(&self) -> Result<ConstantCurrent<'_>, CliError> {
        ConstantCurrent::try_new(
            &self.stack,
            self.current,
            self.v_max,
            self.thickness,
            self.temperature,
        )
        .map_err(|e| match e {
            ConstantCurrentError::Parameter(p) => stress_refused(p),
            ConstantCurrentError::Stack(e) => refused(e),
        })
    }
}

/// The stack's refusal of the defect-free target.
fn refused(e: frenkel::conduction::stack::StackError) -> CliError {
    CliError::Invalid(format!(
        "stress.current / stress.v_max: constant current without defects: {e}"
    ))
}

/// The samples of `integrator::run`, each with the stack voltage `V_c` in
/// effect at its breakdown: the operating point of the defects before the
/// last one (`None` without breakdown). The run starts without defects.
pub(super) fn run_samples_with_voltage(
    problem: &Problem<'_>,
    cc: &ConstantCurrent<'_>,
    i: &IntegratorSection,
    first: u32,
) -> Result<(Vec<SampleResult>, Vec<Option<f64>>), CliError> {
    let samples = run_samples(first, i.samples, |sample| {
        let (result, events) = integrator::run_sample_with_events(problem, i.seed, sample);
        let v_bd = result.t_bd.map(|_| {
            let before: Vec<u32> = events[..events.len() - 1].iter().map(|e| e.cell).collect();
            // The integrator already solved this defect set.
            cc.operating_point(&before).map(|p| p.v_c)
        });
        (result, v_bd.transpose())
    })
    .map_err(|TooManySamples { first, count }| {
        CliError::Run(format!(
            "[integrator]: {}",
            integrator::IntegratorError::TooManySamples { first, count }
        ))
    })?;
    let mut results = Vec::with_capacity(samples.len());
    let mut voltages = Vec::with_capacity(samples.len());
    for (result, v_bd) in samples {
        voltages.push(v_bd.map_err(|e| CliError::Run(format!("[integrator]: V_BD: {e}")))?);
        results.push(result);
    }
    Ok((results, voltages))
}

/// Samples stopped by a stress failure.
pub(super) fn failures(results: &[SampleResult]) -> u64 {
    results
        .iter()
        .filter(|r| r.stress_failure.is_some())
        .count() as u64
}

/// The `stress_failure` cell of `samples.csv`.
pub(super) fn failure_name(f: StressFailure) -> String {
    match f {
        StressFailure::NoOperatingPoint { .. } => "no_operating_point",
        // The other variants belong to paths a constant current does not take.
        _ => "stress_failure",
    }
    .to_owned()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::run::outcome_columns;

    // No CLI input reaches a mid-run failure (the mechanisms of the input
    // only raise conduction with defects), so the reporting is tested here.
    #[test]
    fn a_stress_failure_is_reported_without_a_time() {
        let broke = SampleResult {
            sample: 0,
            t_bd: Some(2.0),
            q_bd: Some(6.0),
            defects: 3,
            last_defect: Some(1),
            out_of_range: Vec::new(),
            time_calibrated: false,
            stress_failure: None,
        };
        let failed = SampleResult {
            sample: 1,
            t_bd: None,
            q_bd: None,
            defects: 2,
            last_defect: None,
            stress_failure: Some(StressFailure::NoOperatingPoint { defects: 2 }),
            ..broke.clone()
        };
        let results = [broke, failed];
        assert_eq!(failures(&results), 1);
        let columns = outcome_columns(&results, f64::INFINITY, true, Some(vec![Some(1.5), None]));
        let table = crate::output::SampleTable { columns };
        let report = |t: &crate::output::SampleTable| {
            let mut names = Vec::new();
            let mut cells = Vec::new();
            for (name, column) in &t.columns {
                names.push(name.to_string());
                cells.push(format!("{column:?}"));
            }
            (names, cells)
        };
        let (names, cells) = report(&table);
        assert_eq!(
            names,
            ["t_BD", "Q_BD", "V_BD", "censored", "stress_failure"]
        );
        assert_eq!(cells[0], "OptionalFloat([Some(2.0), None])");
        assert_eq!(cells[1], "OptionalFloat([Some(6.0), None])");
        assert_eq!(cells[2], "OptionalFloat([Some(1.5), None])");
        assert_eq!(cells[3], "Flag([false, true])");
        assert_eq!(cells[4], "Text([None, Some(\"no_operating_point\")])");
    }
}
