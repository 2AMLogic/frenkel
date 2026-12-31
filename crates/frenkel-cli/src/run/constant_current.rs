//! `stress.mode = "constant_current"` (#921) on
//! `frenkel::stress::ConstantCurrent`: the film of `[stress.conduction]` on
//! the `[lattice]`, and the sample runner that also recovers the stack
//! voltage at breakdown.

use std::sync::Mutex;

use frenkel::conduction::stack::{SeriesCircuit, StackError, StackIv};
use frenkel::conduction::{ConductionError, ConductionLayer};
use frenkel::fields::Layer;
use frenkel::integrator::{self, Problem, SampleResult, Stress, StressFailure};
use frenkel::kinetics::{Drive, GenerationRate};
use frenkel::lattice::{Lattice, NeighbourRule};
use frenkel::parameter::{Parameter, Source};
use frenkel::rng::{run_samples, TooManySamples};
use frenkel::stress::{ConstantCurrent, ConstantCurrentError};

use super::stack::{build_mechanisms, paired_windows, MechanismWindows};
use super::{reported_user, stress_refused};
use crate::error::CliError;
use crate::input::{IntegratorSection, MechanismInput, Number, StressSection};
use crate::output::{ReportedParameter, WindowProvenance};

/// The film a constant current flows through, with the stress numbers.
pub(super) struct Film<'a> {
    stack: StackIv,
    current: f64,
    v_max: f64,
    mechanisms: &'a [MechanismInput],
}

impl<'a> Film<'a> {
    pub(super) fn build(
        s: &'a StressSection,
        lattice: Lattice,
        reported: &mut Vec<ReportedParameter>,
    ) -> Result<Self, CliError> {
        let given = "checked by Input::parse";
        let c = s.conduction.as_ref().expect(given);
        let mut user = |key: &str, n: Number, unit: &'static str| {
            reported_user(reported, key, n, unit).map(|p| p.value())
        };
        let temperature = user("stress.temperature", s.temperature.expect(given), "K")?;
        let current = user("stress.current", s.current.expect(given), "A")?;
        let v_max = user("stress.v_max", s.v_max.expect(given), "V")?;
        let eps_r = user("stress.conduction.eps_r", c.eps_r, "1")?;
        let offset = user("stress.conduction.barrier_offset", c.barrier_offset, "eV")?;
        let mass = user("stress.conduction.mass_ratio", c.mass_ratio, "1")?;
        let mechanisms =
            build_mechanisms("stress.conduction", &c.mechanisms, lattice.a0(), reported)?;
        let thickness = lattice.thickness().value();
        let film = ConductionLayer::from_ev(
            Layer::new(thickness, eps_r),
            offset,
            Source::Assumed,
            mass,
            Source::Assumed,
        )
        .map_err(|e| match e {
            ConductionError::InvalidEffectiveMass(_) => CliError::Invalid(format!(
                "stress.conduction.mass_ratio: {mass} must give a finite, positive effective mass"
            )),
            ConductionError::InvalidAffinityOffset(_) => {
                CliError::Invalid(format!("stress.conduction.barrier_offset: {e}"))
            }
            _ => CliError::Invalid(format!("[stress.conduction]: {e}")),
        })?;
        let zero = |unit| Parameter::assumed(0.0, unit);
        // The terminal is the film: no series resistance, no shunt.
        let circuit = SeriesCircuit::new(zero("ohm"), zero("S"))
            .map_err(|e| CliError::Run(format!("[stress.conduction] circuit: {e}")))?;
        let stack = StackIv::new(vec![film], lattice, mechanisms, temperature, circuit).map_err(
            |e| match e {
                StackError::Conduction(ConductionError::InvalidTemperature(t)) => {
                    CliError::Invalid(format!("stress.temperature: {t} K must be positive"))
                }
                _ => CliError::Invalid(format!("[stress.conduction]: {e}")),
            },
        )?;
        Ok(Self {
            stack,
            current,
            v_max,
            mechanisms: &c.mechanisms,
        })
    }

    /// The constructor solves the defect-free operating point once.
    pub(super) fn stress(&self) -> Result<ConstantCurrent<'_>, CliError> {
        ConstantCurrent::try_new(
            &self.stack,
            self.current,
            self.v_max,
            self.stack.lattice().thickness().value(),
            self.stack.temperature(),
        )
        .map_err(|e| match e {
            ConstantCurrentError::Parameter(p) => stress_refused(p),
            ConstantCurrentError::Stack(e) => self.refused(e),
        })
    }

    /// The window report belongs to the cached defect-free drive.
    pub(super) fn windows(&self, cc: &ConstantCurrent<'_>) -> Result<MechanismWindows, CliError> {
        let v = cc
            .drive(0.0, 0)
            .voltage
            .expect("constant current sets voltage");
        let windows = self
            .stack
            .mechanism_windows(v, &[1])
            .map_err(window_error)?;
        Ok(paired_windows(windows, self.mechanisms))
    }

    fn refused(&self, e: StackError) -> CliError {
        let mut message = match e {
            StackError::TargetUnreachable { .. } | StackError::NoRoot { .. } => {
                format!("stress.current / stress.v_max: constant current without defects: {e}")
            }
            _ => return CliError::Invalid(format!("[stress.conduction]: {e}")),
        };
        // A failed solve has no operating voltage. Inspect the current at
        // the bound that was actually compared with the target.
        if matches!(e, StackError::TargetUnreachable { .. })
            && self.mechanisms.iter().any(|m| m.window_kt.is_some())
        {
            match first_truncated(&self.stack, self.v_max) {
                Ok(Some(j)) => message.push_str(&format!(
                    "; stress.conduction.mechanisms[{j}].window_kt truncated direct tunnelling \
                     at stress.v_max = {} V. The current at the bound is only a lower bound",
                    self.v_max
                )),
                Ok(None) => {}
                Err(e) => return window_error(e),
            }
        }
        CliError::Invalid(message)
    }
}

fn window_error(e: StackError) -> CliError {
    CliError::Run(format!("[stress.conduction] mechanism windows: {e}"))
}

/// Direct tunnelling ignores defects, so its window at the voltage the
/// integrator used is the same in every column of this uniform film.
fn first_truncated(stack: &StackIv, v: f64) -> Result<Option<usize>, StackError> {
    Ok(stack
        .mechanism_windows(v, &[1])?
        .iter()
        .position(|w| w.is_some_and(|w| w.truncated)))
}

/// The last successful drive and the first truncated window of one sample.
struct Observation {
    voltage: f64,
    truncated: Result<Option<(usize, f64)>, StackError>,
}

/// Observe the drives already solved by the integrator. The next-reaction
/// path stops before asking for a drive with the breakdown defect, so its
/// last voltage is V_BD. Each sample owns its observer. Stress requires Sync.
struct SampleStress<'a> {
    cc: &'a ConstantCurrent<'a>,
    check_windows: bool,
    observation: Mutex<Observation>,
}

impl Stress for SampleStress<'_> {
    fn drive(&self, t: f64, defects: u32) -> Drive {
        self.cc.drive(t, defects)
    }

    fn try_drive_at(&self, t: f64, defects: &[u32]) -> Result<Drive, StressFailure> {
        let drive = self.cc.try_drive_at(t, defects)?;
        let v = drive.voltage.expect("constant current sets voltage");
        let mut observed = self.observation.lock().unwrap();
        // The fresh point is checked once for the run. Only an explicit
        // window can truncate, and one hit suffices to flag this sample.
        if self.check_windows && v != observed.voltage && observed.truncated == Ok(None) {
            observed.truncated = first_truncated(self.cc.stack(), v).map(|j| j.map(|j| (j, v)));
        }
        observed.voltage = v;
        Ok(drive)
    }

    fn is_state_dependent(&self) -> bool {
        self.cc.is_state_dependent()
    }

    fn is_piecewise_constant(&self) -> bool {
        self.cc.is_piecewise_constant()
    }
}

pub(super) struct Samples {
    pub results: Vec<SampleResult>,
    pub voltages: Vec<Option<f64>>,
    pub truncated_samples: u64,
}

pub(super) fn run_samples_with_voltage(
    rule: NeighbourRule,
    law: &dyn GenerationRate,
    cc: &ConstantCurrent<'_>,
    windows: &MechanismWindows,
    i: &IntegratorSection,
    first: u32,
) -> Result<Samples, CliError> {
    let fresh = cc
        .drive(0.0, 0)
        .voltage
        .expect("constant current sets voltage");
    let check_windows = windows
        .iter()
        .flatten()
        .any(|(_, p)| *p == WindowProvenance::Given);
    let truncated = windows
        .iter()
        .position(|w| w.is_some_and(|(w, _)| w.truncated));
    let samples = run_samples(first, i.samples, |sample| {
        let stress = SampleStress {
            cc,
            check_windows,
            observation: Mutex::new(Observation {
                voltage: fresh,
                truncated: Ok(truncated.map(|j| (j, fresh))),
            }),
        };
        let problem = Problem::new(*cc.stack().lattice(), rule, law, &stress)
            .expect("the problem was checked before the run");
        let result = integrator::run_sample(&problem, i.seed, sample);
        (result, stress.observation.into_inner().unwrap())
    })
    .map_err(|TooManySamples { first, count }| {
        CliError::Run(format!(
            "[integrator]: {}",
            integrator::IntegratorError::TooManySamples { first, count }
        ))
    })?;
    let mut out = Samples {
        results: Vec::with_capacity(samples.len()),
        voltages: Vec::with_capacity(samples.len()),
        truncated_samples: 0,
    };
    let mut warning = None;
    for (result, observed) in samples {
        if let Some((j, v)) = observed.truncated.map_err(window_error)? {
            out.truncated_samples += 1;
            warning.get_or_insert((result.sample, j, v));
        }
        out.voltages.push(result.t_bd.map(|_| observed.voltage));
        out.results.push(result);
    }
    if let Some((sample, j, v)) = warning {
        eprintln!(
            "warning: {} of {} samples used a truncated direct-tunnelling current. \
             In sample {sample} at {v} V, stress.conduction.mechanisms[{j}].window_kt \
             gave only a lower bound on the current",
            out.truncated_samples, i.samples
        );
    }
    Ok(out)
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
