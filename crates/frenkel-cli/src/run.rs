//! Runs the sections of a parsed [`Input`] on the library.

use std::borrow::Cow;
use std::path::Path;

use frenkel::compliance::{
    final_spot, read_out, summarise, EnsembleMember, FinalSpot, StackCircuit, StopCriterion,
    DEFAULT_QUANTILES,
};
use frenkel::conduction::qpc::{BranchThreshold, QuantumPointContact, SpotBranch};
use frenkel::conduction::stack::{
    Drive, GroupInjection, SeriesCircuit, Spot, SpotModel, StackIv, StackState,
};
use frenkel::conduction::{
    Conduction, ConductionLayer, DirectTunnelling, DtQuadrature, DtWindow, ElectrodeOffsets,
    GradedLayer, Grading, ImageForce, Lowering, PooleFrenkel, TrapAssistedTunnelling,
};
use frenkel::fields::{self, Layer};
use frenkel::growth::{classify, GrowthLaw, Regime, RegimeCriteria, SpotHeating, ValidityLimits};
use frenkel::integrator::{self, Path as IntegrationPath, Problem, Stress};
use frenkel::kinetics::hydrogen_release::HydrogenRelease;
use frenkel::kinetics::injection_energy::InjectionEnergy;
use frenkel::kinetics::one_over_e::OneOverE;
use frenkel::kinetics::power_law::PowerLaw;
use frenkel::kinetics::thermochemical_e::ThermochemicalE;
use frenkel::kinetics::{GenerationRate, InvalidParameter, OutOfRange, YieldBranch};
use frenkel::lattice::Lattice;
use frenkel::parameter::{Parameter, Source};
use frenkel::percolation::{self, splitting};
use frenkel::rng::run_samples;
use frenkel::stack::{self, Stack, StackError, StackLayer};
use frenkel::stats::low_tail::{self, IntervalBasis};
use frenkel::stats::low_tail_uncertainty::{self as lt_unc, Declarations};
use frenkel::stats::uncertainty::{Alternative, Scale};
use frenkel::stats::weibull::{self, WeibullFit};
use frenkel::stress::closed_loop::{
    delivered_energy, run_closed_loop, summarise as summarise_loop, LoopConfig, LoopError,
    LoopOutcome, Termination,
};
use frenkel::stress::schedule::{
    failure_by_segment, repeat, Schedule, ScheduledStress, Segment, Terminal,
};
use frenkel::stress::{ConstantVoltage, PulsedStress, VoltageRamp};
use frenkel::validation::SWEEP_A0;

use crate::error::CliError;
use crate::input::{
    CircuitSection, GradingKeys, InitialDefectsSection, Input, IntegratorSection, LatticeSection,
    LawName, LowTailMethod, Number, Quantity, RadiationSection, RateLawSection, SegmentInput,
    StackConductionInput, StackMcSection, StackSection, StressMode, StressSection,
    DEFAULT_IMAGE_FORCE_PIECES,
};
use crate::output::{
    AlternativeBound, AlternativesSummary, Bounds, CircuitSummary, ClosedLoopSummary, Column,
    EnsembleSummary, IntegratorSummary, InterfaceField, LowTailSummary, Origin, PercolationSummary,
    Quantile, ReadOut, ReadOutPoint, Report, ReportedParameter, SampleTable, ScheduleSummary,
    SegmentFailureSummary, StackConductionSummary, StackLayerConduction, StackMcSummary,
    StackMechanismWindow, StackSummary, Summary, UncertainInputSummary, UncertaintySummary,
    WarningSummary, WeibullSummary, WindowProvenance,
};

/// A user number as a library parameter. The library `Source` has no user
/// variant, so the parameter says `Assumed` and the report layer says `user`.
fn user_parameter(key: &str, n: Number, unit: &'static str) -> Result<Parameter, CliError> {
    Parameter::try_new(n.value, unit, Source::Assumed, n.uncertainty)
        .map_err(|e| CliError::Invalid(format!("{key}: {e}")))
}

/// The lattice and the parameters reported for it.
fn build_lattice(l: &LatticeSection) -> Result<(Lattice, Vec<ReportedParameter>), CliError> {
    let mut reported = Vec::new();
    let a0 = match l.a0 {
        Some(n) => {
            let p = user_parameter("lattice.a0", n, "m")?;
            reported.push(ReportedParameter::user("lattice.a0", &p));
            p
        }
        None => {
            reported.push(ReportedParameter::library("lattice.a0", &SWEEP_A0));
            SWEEP_A0
        }
    };
    let area = user_parameter("lattice.area", l.area, "m^2")?;
    reported.push(ReportedParameter::user("lattice.area", &area));
    let thickness = user_parameter("lattice.thickness", l.thickness, "m")?;
    reported.push(ReportedParameter::user("lattice.thickness", &thickness));
    let lattice = Lattice::from_parameters(a0, area, thickness)
        .map_err(|e| CliError::Run(format!("[lattice]: {e}")))?;
    Ok((lattice, reported))
}

/// A user number reported as `user`, returned as a library parameter.
fn reported_user(
    reported: &mut Vec<ReportedParameter>,
    key: &str,
    n: Number,
    unit: &'static str,
) -> Result<Parameter, CliError> {
    let p = user_parameter(key, n, unit)?;
    reported.push(ReportedParameter::user(key, &p));
    Ok(p)
}

/// The rate law of `[rate_law]` for an oxide of thickness `t_ox` (m), and
/// its parameters: the user's as `user`, every other one the law holds with
/// its own source.
fn build_law(
    r: &RateLawSection,
    t_ox: f64,
) -> Result<(Box<dyn GenerationRate>, Vec<ReportedParameter>), CliError> {
    build_law_in("rate_law", r, t_ox)
}

/// [`build_law`] for the rate-law table at `section` (`rate_law`, or the
/// `rate_law` of a `[stack_mc]` layer), which names the parameters and the
/// messages.
fn build_law_in(
    section: &str,
    r: &RateLawSection,
    t_ox: f64,
) -> Result<(Box<dyn GenerationRate>, Vec<ReportedParameter>), CliError> {
    let law = r.law_name();
    let mut reported = Vec::new();
    let mut user = |key: &str| -> Result<Option<Parameter>, CliError> {
        r.get(key)
            .map(|(unit, n)| reported_user(&mut reported, &format!("{section}.{key}"), n, unit))
            .transpose()
    };
    let refused = |e: InvalidParameter| {
        if law.keys().iter().any(|(k, _)| *k == e.name) {
            CliError::Invalid(format!("{section}.{}: {}", e.name, e.reason))
        } else {
            CliError::Invalid(format!(
                "[{section}] {}: {} {}",
                law.name(),
                e.name,
                e.reason
            ))
        }
    };
    let thickness = |e: OutOfRange| {
        CliError::Run(format!(
            "[rate_law] {} at lattice.thickness: {e}",
            law.name()
        ))
    };
    // A required key is present: `Input::parse` checked it.
    let required = "required key checked by Input::parse";
    let boxed: Box<dyn GenerationRate> = match law {
        LawName::PowerLaw => match user("E_a_ref")? {
            None => Box::new(PowerLaw::new(t_ox).map_err(thickness)?),
            Some(e_a) => Box::new(PowerLaw::with_activation_energy(t_ox, e_a).map_err(
                |e| match e {
                    frenkel::kinetics::power_law::PowerLawError::Thickness(o) => thickness(o),
                    frenkel::kinetics::power_law::PowerLawError::ActivationEnergy(p) => refused(p),
                },
            )?),
        },
        LawName::ThermochemicalE => {
            let mut p = Vec::with_capacity(6);
            for (key, _) in law.keys() {
                p.push(user(key)?.expect(required));
            }
            Box::new(ThermochemicalE::new(p[0], p[1], p[2], p[3], p[4], p[5]).map_err(refused)?)
        }
        LawName::OneOverE => {
            let mut v = Vec::with_capacity(3);
            for (key, _) in law.keys() {
                v.push(user(key)?.expect(required).value());
            }
            Box::new(OneOverE::try_new(v[0], v[1], v[2]).map_err(refused)?)
        }
        LawName::HydrogenRelease => Box::new(HydrogenRelease::new()),
        LawName::InjectionEnergy => Box::new(InjectionEnergy::new()),
    };
    for p in boxed.parameters() {
        if r.get(p.name).is_none() {
            reported.push(ReportedParameter::library(
                &format!("{section}.{}", p.name),
                &p.parameter,
            ));
        }
    }
    Ok((boxed, reported))
}

/// The input key of a stress parameter the library refused.
fn stress_key(name: &str) -> &'static str {
    match name {
        "V" => "stress.voltage",
        "V0" => "stress.v0",
        "R" => "stress.ramp_rate",
        "t_ox" => "lattice.thickness",
        "T" => "stress.temperature",
        "period" => "stress.period",
        "duty" => "stress.duty",
        "V_on" => "stress.v_on",
        "V_off" => "stress.v_off",
        "horizon" => "stress.horizon",
        "J" => "stress.current_density",
        _ => "[stress]",
    }
}

fn stress_refused(e: InvalidParameter) -> CliError {
    CliError::Invalid(format!("{}: {}", stress_key(e.name), e.reason))
}

/// A stress, its reported parameters and, for a schedule, the schedule.
type BuiltStress = (Box<dyn Stress>, Vec<ReportedParameter>, Option<Schedule>);

/// A user number as a value in `unit`, reported as `user`.
type UserNumber<'a> = dyn FnMut(&str, Number, &'static str) -> Result<f64, CliError> + 'a;

/// The entries of `stress.segments` as library segments: a segment (or a
/// group) written `repeat` times is expanded in place. `path` names the
/// array in messages.
fn flatten_segments(
    path: &str,
    entries: &[SegmentInput],
    user: &mut UserNumber<'_>,
) -> Result<Vec<Segment>, CliError> {
    let invalid = |e| CliError::Invalid(format!("stress.segments: {e}"));
    let mut out = Vec::new();
    for (i, seg) in entries.iter().enumerate() {
        let here = format!("{path}[{i}]");
        let key = |k: &str| format!("{here}.{k}");
        // `Input::parse` checked that `repeat` is a positive integer.
        let count = match seg.repeat {
            Some(n) => {
                user(&key("repeat"), n, "1")?;
                n.value as u64
            }
            None => 1,
        };
        let body = if let Some(group) = &seg.segments {
            flatten_segments(&key("segments"), group, user)?
        } else {
            let duration = match seg.duration {
                Some(n) => user(&key("duration"), n, "s")?,
                None => f64::INFINITY,
            };
            let start = user(
                &key("start"),
                seg.start.expect("checked by Input::parse"),
                "V",
            )?;
            let terminal = match (seg.end, seg.rate) {
                (Some(e), _) => Terminal::Driven {
                    start,
                    end: user(&key("end"), e, "V")?,
                },
                (None, Some(r)) => Terminal::Ramping {
                    start,
                    rate: user(&key("rate"), r, "V/s")?,
                },
                (None, None) => Terminal::held(start),
            };
            let mut segment = Segment::new(duration, [terminal, Terminal::held(0.0)]);
            if let Some(t) = seg.temperature {
                segment = segment.with_temperature(user(&key("temperature"), t, "K")?);
            }
            vec![segment]
        };
        out.extend(repeat(&body, count).map_err(invalid)?);
    }
    Ok(out)
}

/// The stress of `[stress]` across an oxide of thickness `t_ox` (m), and
/// its parameters (all `user`).
fn build_stress(s: &StressSection, t_ox: f64) -> Result<BuiltStress, CliError> {
    let mut reported = Vec::new();
    let mut user = |key: &str, n: Number, unit: &'static str| -> Result<f64, CliError> {
        reported_user(&mut reported, key, n, unit).map(|p| p.value())
    };
    let given = "checked by Input::parse";
    let temperature = user("stress.temperature", s.temperature.expect(given), "K")?;
    let j = s
        .current_density
        .map(|n| user("stress.current_density", n, "A/m^2"))
        .transpose()?;
    let mut kept = None;
    let boxed: Box<dyn Stress> = match s.mode_name() {
        StressMode::ConstantVoltage => {
            let v = user("stress.voltage", s.voltage.expect(given), "V")?;
            let cv = ConstantVoltage::try_new(v, t_ox, temperature).map_err(stress_refused)?;
            Box::new(match j {
                Some(j) => cv.try_with_current_density(j).map_err(stress_refused)?,
                None => cv,
            })
        }
        StressMode::VoltageRamp => {
            let v0 = user("stress.v0", s.v0.expect(given), "V")?;
            let rate = user("stress.ramp_rate", s.ramp_rate.expect(given), "V/s")?;
            let ramp = VoltageRamp::try_new(v0, rate, t_ox, temperature).map_err(stress_refused)?;
            Box::new(match j {
                Some(j) => ramp.try_with_current_density(j).map_err(stress_refused)?,
                None => ramp,
            })
        }
        StressMode::Schedule => {
            let entries = s.segments.as_deref().expect(given);
            let built = flatten_segments("stress.segments", entries, &mut user)?;
            let schedule_error = |e| CliError::Invalid(format!("stress.segments: {e}"));
            let schedule = Schedule::new(built).map_err(schedule_error)?;
            let stress =
                ScheduledStress::new(&schedule, t_ox, temperature).map_err(schedule_error)?;
            kept = Some(schedule);
            Box::new(match j {
                Some(j) => stress
                    .try_with_current_density(j)
                    .map_err(|e| CliError::Invalid(format!("stress.current_density: {e}")))?,
                None => stress,
            })
        }
        StressMode::ClosedLoop => {
            return Err(CliError::Run(
                "stress.mode = \"closed_loop\" emits its own schedule: run it with run_loop".into(),
            ))
        }
        StressMode::Pulsed => {
            let period = user("stress.period", s.period.expect(given), "s")?;
            let duty = user("stress.duty", s.duty.expect(given), "1")?;
            let v_on = user("stress.v_on", s.v_on.expect(given), "V")?;
            let v_off = user("stress.v_off", s.v_off.expect(given), "V")?;
            let horizon = user("stress.horizon", s.horizon.expect(given), "s")?;
            Box::new(
                PulsedStress::new(period, duty, v_on, v_off, t_ox, temperature, horizon)
                    .map_err(stress_refused)?,
            )
        }
    };
    Ok((boxed, reported, kept))
}

const fn path_name(path: IntegrationPath) -> &'static str {
    match path {
        IntegrationPath::TimeChange => "time_change",
        IntegrationPath::NextReaction => "next_reaction",
        IntegrationPath::PerCellHazards => "per_cell_hazards",
        IntegrationPath::PerCellTimeChange => "per_cell_time_change",
        IntegrationPath::BinnedHazards => "binned_hazards",
    }
}

/// What `[integrator]` adds to the report: its summary, its parameters and
/// its CSV columns.
type IntegratorOutput = (
    IntegratorSummary,
    Vec<ReportedParameter>,
    Vec<(Cow<'static, str>, Column)>,
);

/// Runs `[integrator]`.
fn run_integrator(
    lattice: Lattice,
    rule: crate::input::NeighbourRule,
    r: &RateLawSection,
    s: &StressSection,
    i: &IntegratorSection,
    initial: Option<&InitialDefectsSection>,
    radiation: Option<&RadiationSection>,
) -> Result<IntegratorOutput, CliError> {
    let t_ox = lattice.thickness().value();
    let (law, mut reported) = build_law(r, t_ox)?;
    let (stress, stress_reported, schedule) = build_stress(s, t_ox)?;
    reported.extend(stress_reported);
    let mut problem = Problem::new(lattice, rule.to_library(), law.as_ref(), stress.as_ref())
        .map_err(|e| CliError::Run(format!("[integrator]: {e}")))?;
    let initial_defects = match (initial, radiation) {
        (Some(d), _) => Some(d.to_library()?),
        (None, Some(r)) => Some(r.to_library()?),
        (None, None) => None,
    };
    if let Some(d) = &initial_defects {
        problem = problem
            .with_initial_defects(d)
            .map_err(|e| CliError::Run(format!("[initial_defects]: {e}")))?;
    }
    if let Some(r) = radiation {
        reported.push(ReportedParameter {
            name: "radiation.yield_per_gy".into(),
            value: r.yield_per_gy.value,
            unit: "1/m^3/Gy".into(),
            uncertainty: r.yield_per_gy.uncertainty,
            source: Origin::User,
            reference: None,
        });
    }
    if let Some(n) = initial.and_then(|d| d.density) {
        reported.push(ReportedParameter {
            name: "initial_defects.density".into(),
            value: n.value,
            unit: "1/m^3".into(),
            uncertainty: n.uncertainty,
            source: Origin::User,
            reference: None,
        });
    }
    let first = i.first_sample.unwrap_or(0);
    let results = integrator::run(&problem, i.seed, first, i.samples)
        .map_err(|e| CliError::Run(format!("[integrator]: {e}")))?;

    let end = stress.end_time();
    let volume = lattice.volume();
    let mut out_of_range: Vec<OutOfRange> = Vec::new();
    for o in results.iter().flat_map(|r| &r.out_of_range) {
        if !out_of_range.iter().any(|f| f.quantity == o.quantity) {
            out_of_range.push(*o);
        }
    }
    let mut columns: Vec<(Cow<'static, str>, Column)> = vec![
        (
            "sample".into(),
            Column::Index(results.iter().map(|r| r.sample).collect()),
        ),
        (
            "defects".into(),
            Column::Count(results.iter().map(|r| r.defects).collect()),
        ),
        (
            "N_BD".into(),
            Column::Float(
                results
                    .iter()
                    .map(|r| f64::from(r.defects) / volume)
                    .collect(),
            ),
        ),
        // A sample with no breakdown is censored at the stress end time. An
        // open-ended stress whose rate stays zero (a rest at 0 V, a constant
        // 0 V) ends at `f64::INFINITY`: the sample never breaks down, and
        // the cell is `inf` with `censored = true`, the documented encoding
        // (docs/design/m6-cli.md, Output).
        (
            "t_BD".into(),
            Column::Float(results.iter().map(|r| r.t_bd.unwrap_or(end)).collect()),
        ),
    ];
    if stress.drive_at(0.0, &[]).current_density.is_some() {
        columns.push((
            "Q_BD".into(),
            Column::OptionalFloat(results.iter().map(|r| r.q_bd).collect()),
        ));
    }
    columns.push((
        "censored".into(),
        Column::Flag(results.iter().map(|r| r.t_bd.is_none()).collect()),
    ));
    let schedule_summary = schedule.map(|sched| {
        let t_bd: Vec<Option<f64>> = results.iter().map(|r| r.t_bd).collect();
        let (rows, failing) = failure_by_segment(&sched, &t_bd);
        columns.push(("segment".into(), Column::OptionalIndex(failing)));
        ScheduleSummary {
            interval: "wilson_95".to_owned(),
            censored_at: end.is_finite().then_some(end),
            segments: rows
                .iter()
                .map(|r| SegmentFailureSummary {
                    segment: r.segment,
                    end: r.end.is_finite().then_some(r.end),
                    failed: r.failed,
                    samples: r.samples,
                    fraction: r.fraction,
                    lower: r.interval.map(|i| i.lower),
                    upper: r.interval.map(|i| i.upper),
                })
                .collect(),
        }
    });
    let (nx, ny, nz) = lattice.dims();
    let summary = IntegratorSummary {
        law: r.law_name().name().to_owned(),
        stress: s.mode_name().name().to_owned(),
        path: path_name(problem.path()).to_owned(),
        seed: i.seed,
        first_sample: first,
        samples: i.samples,
        neighbour_rule: rule.name().to_owned(),
        cells: [nx, ny, nz],
        broken_down: results.iter().filter(|r| r.t_bd.is_some()).count() as u64,
        time_calibrated: results.iter().all(|r| r.time_calibrated),
        out_of_range: out_of_range.iter().map(ToString::to_string).collect(),
        schedule: schedule_summary,
    };
    Ok((summary, reported, columns))
}

/// A grown spot: its regime class, its final spot and whether a validity flag was set.
type Grown = (frenkel::growth::Classification, Option<FinalSpot>, bool);

/// A user number with a name under `circuit.`, reported as a user parameter.
fn get_opt(
    n: Option<Number>,
    key: &str,
    reported: &mut Vec<ReportedParameter>,
) -> Result<f64, CliError> {
    let n = n.expect("checked by the caller");
    let unit = if key.starts_with("read_voltage") {
        "V"
    } else {
        "1"
    };
    reported_user(reported, &format!("circuit.{key}"), n, unit).map(|p| p.value())
}

/// Runs `count` seeded spots of `[circuit]`, one per sample of the M1
/// percolation run `seed`: sample `i` grows the spot on that sample's
/// breakdown path. The only thing that differs between members is that path
/// (`frenkel::compliance`, "Ensembles"). Members are returned in sample
/// order by `frenkel::rng::run_samples` and reduced sequentially, so the
/// summary is identical on any thread count.
fn run_ensemble<G>(
    lattice: &Lattice,
    rule: crate::input::NeighbourRule,
    seed: u64,
    count: u64,
    grow: &G,
    stack: &StackIv,
    read_voltages: Option<[f64; 2]>,
) -> Result<EnsembleSummary, CliError>
where
    G: Fn(&[u32]) -> Result<Grown, CliError> + Sync,
{
    let results = frenkel::rng::run_samples(0, count, |i| {
        let sample = percolation::run_sample(lattice, rule.to_library(), seed, i);
        grow(&sample.path).map(|(class, spot, _)| (sample.path, class, spot))
    })
    .map_err(|e| CliError::Invalid(format!("circuit.ensemble_samples: {e}")))?;
    let mut paths = Vec::with_capacity(results.len());
    let mut members = Vec::with_capacity(results.len());
    for r in results {
        let (path, class, spot) = r?;
        paths.push(path);
        members.push(EnsembleMember {
            regime: class.regime,
            spot,
        });
    }
    let s = summarise(&members, &DEFAULT_QUANTILES)
        .map_err(|e| CliError::Run(format!("[circuit] ensemble: {e}")))?;
    let read = match (read_voltages, s.median_member) {
        (Some(v), Some(i)) => {
            let spot = members[i].spot.expect("the median member stopped");
            let pts = read_out(stack, &[], &paths[i], spot.g_bd, &v)
                .map_err(|e| CliError::Run(format!("[circuit] read-out: {e}")))?;
            let point = |bias: f64, p: &frenkel::conduction::stack::IvPoint| ReadOutPoint {
                voltage: bias,
                total_current: p.i_total,
                spot_current: p.i_spot,
                spot_voltage: p.v_c,
                branch: p.branch.map(|b| {
                    match b {
                        SpotBranch::Qpc => "qpc",
                        SpotBranch::Ohmic => "ohmic",
                    }
                    .to_owned()
                }),
            };
            Some(ReadOut {
                member: i as u64,
                low: point(v[0], &pts[0]),
                high: point(v[1], &pts[1]),
            })
        }
        _ => None,
    };
    Ok(EnsembleSummary {
        seed,
        runs: s.runs as u64,
        stopped: s.stopped as u64,
        quantiles: s
            .resistance_quantiles
            .iter()
            .map(|&(p, r)| Quantile { p, resistance: r })
            .collect(),
        fraction_stable_soft: s.fraction_soft,
        fraction_progressive: s.fraction_progressive,
        fraction_hard: s.fraction_hard,
        read_out: read,
    })
}

/// The conduction model of a `[circuit]`: its film, series resistor and
/// spot contact, as the numbers the section gives. Built once for the spot
/// growth of `[circuit]` and for the read current of a `closed_loop` stress,
/// so the two cannot disagree about the stack.
#[derive(Debug, Clone, Copy)]
struct ReadStack {
    temperature: f64,
    eps_r: f64,
    barrier_offset: f64,
    mass_ratio: f64,
    series_resistance: f64,
    qpc_modes: f64,
    qpc_phi: f64,
    qpc_alpha: f64,
    branch_cutoff: f64,
}

impl ReadStack {
    /// The stack on `lattice`. The film carries no conduction mechanism of
    /// its own, as in `[circuit]`: current flows through the spot.
    fn build(&self, lattice: Lattice) -> Result<StackIv, CliError> {
        let assumed = |v: f64, u: &'static str| Parameter::assumed(v, u);
        let invalid = |what: &str, e: &dyn std::fmt::Display| {
            CliError::Invalid(format!("[circuit] {what}: {e}"))
        };
        let film = ConductionLayer::from_ev(
            Layer::new(lattice.thickness().value(), self.eps_r),
            self.barrier_offset,
            Source::Assumed,
            self.mass_ratio,
            Source::Assumed,
        )
        .map_err(|e| invalid("film", &e))?;
        let circuit = SeriesCircuit::new(assumed(self.series_resistance, "ohm"), assumed(0.0, "S"))
            .map_err(|e| invalid("series_resistance", &e))?;
        let qpc = QuantumPointContact::new(
            assumed(self.qpc_modes, "1"),
            assumed(self.qpc_phi, "J"),
            assumed(self.qpc_alpha, "1/J"),
        )
        .map_err(|e| invalid("qpc", &e))?;
        let threshold = BranchThreshold::new(assumed(self.branch_cutoff, "1"))
            .map_err(|e| invalid("branch_cutoff", &e))?;
        Ok(
            StackIv::new(vec![film], lattice, Vec::new(), self.temperature, circuit)
                .map_err(|e| invalid("stack", &e))?
                .with_spot_model(SpotModel::new(qpc, threshold)),
        )
    }
}

/// Runs `[circuit]`: grows a spot in column (0, 0) of the lattice through the
/// source resistance or current limit, and reports it at the stop.
///
/// The film has no pre-breakdown channel and no defects other than the
/// spot's own column, so the resistance is the spot's alone.
fn run_circuit(
    c: &CircuitSection,
    lattice: Lattice,
    rule: crate::input::NeighbourRule,
) -> Result<(CircuitSummary, Vec<ReportedParameter>), CliError> {
    let mut reported = Vec::new();
    let mut get = |key: &str| -> Result<f64, CliError> {
        let (_, unit, _, n) = c
            .entries()
            .into_iter()
            .find(|e| e.0 == key)
            .expect("a key of the section");
        let n = n.expect("checked by Input::parse");
        reported_user(&mut reported, &format!("circuit.{key}"), n, unit).map(|p| p.value())
    };
    let voltage = get("voltage")?;
    let temperature = get("temperature")?;
    let eps_r = get("eps_r")?;
    let barrier = get("barrier_offset")?;
    let mass = get("mass_ratio")?;
    let (d0, e_a, f1) = (get("D0")?, get("E_a")?, get("f1")?);
    let (r_th, f2) = (get("r_th")?, get("f2")?);
    let (modes, phi, alpha, cutoff) = (
        get("qpc_modes")?,
        get("qpc_phi")?,
        get("qpc_alpha")?,
        get("branch_cutoff")?,
    );
    let (g0, dt) = (get("g_initial")?, get("dt")?);
    let (t_obs, stop_eps) = (get("t_obs")?, get("stop_eps")?);
    let (i_fail, hard_fraction) = (get("i_fail")?, get("hard_fraction")?);
    let (t_warn, i_runaway, max_radius) = (get("t_warn")?, get("i_runaway")?, get("max_radius")?);
    let r_s = if c.series_resistance.is_some() {
        get("series_resistance")?
    } else {
        0.0
    };
    let compliance = if c.compliance_current.is_some() {
        Some(get("compliance_current")?)
    } else {
        None
    };
    let steps = usize::try_from(c.steps.expect("checked by Input::parse"))
        .map_err(|_| CliError::Invalid("circuit.steps is too large".into()))?;
    let read_voltages = match (c.read_voltage_low, c.read_voltage_high) {
        (Some(_), Some(_)) => Some([
            get_opt(c.read_voltage_low, "read_voltage_low", &mut reported)?,
            get_opt(c.read_voltage_high, "read_voltage_high", &mut reported)?,
        ]),
        _ => None,
    };

    let assumed = |v: f64, u: &'static str| Parameter::assumed(v, u);
    let invalid =
        |what: &str, e: &dyn std::fmt::Display| CliError::Invalid(format!("[circuit] {what}: {e}"));
    let t_ox = lattice.thickness().value();
    let stack = ReadStack {
        temperature,
        eps_r,
        barrier_offset: barrier,
        mass_ratio: mass,
        series_resistance: r_s,
        qpc_modes: modes,
        qpc_phi: phi,
        qpc_alpha: alpha,
        branch_cutoff: cutoff,
    }
    .build(lattice)?;
    let (_, _, nz) = lattice.dims();
    let path: Vec<u32> = (0..nz)
        .map(|k| {
            lattice
                .index(0, 0, k)
                .expect("column (0, 0) is in the lattice")
        })
        .collect();
    let drive = match compliance {
        Some(i_target) => Drive::Current {
            i_target,
            v_max: voltage,
        },
        None => Drive::Voltage(voltage),
    };
    let law = GrowthLaw::new(
        assumed(d0, "m^2/s"),
        assumed(e_a, "J"),
        assumed(f1, "1"),
        t_ox,
    )
    .map_err(|e| invalid("growth law", &e))?;
    let heating = SpotHeating::new(temperature, r_th, assumed(f2, "1"))
        .map_err(|e| invalid("heating", &e))?;
    let limits = ValidityLimits::new(t_warn, i_runaway, max_radius)
        .map_err(|e| invalid("validity limits", &e))?;
    let run = |e: frenkel::growth::GrowthError| CliError::Run(format!("[circuit]: {e}"));
    let criteria = RegimeCriteria {
        i_fail,
        t_obs,
        hard_fraction,
        stall_eps: stop_eps,
    };
    let stop = StopCriterion::new(t_obs, stop_eps).map_err(|e| invalid("stop", &e))?;
    // One spot, grown on `path` through the circuit: its class and final spot.
    let grow = |path: &[u32]| -> Result<Grown, CliError> {
        let sc = StackCircuit::new(&stack, &[], path, drive);
        let traj = law
            .simulate(&heating, |g| sc.state(g), g0, dt, steps, &limits)
            .map_err(run)?;
        let class = classify(&traj, &criteria).map_err(|e| {
            CliError::Run(format!(
                "[circuit]: {e} (the run must last at least t_obs = {t_obs} s: raise steps or dt)"
            ))
        })?;
        let spot = final_spot(&traj, &stop, &sc).map_err(run)?;
        let flagged = traj.samples.iter().any(|s| s.flags.any());
        Ok((class, spot, flagged))
    };
    let (class, spot, out_of_range) = grow(&path)?;
    let ensemble = match (c.ensemble_samples, c.ensemble_seed) {
        (Some(count), Some(seed)) => Some(run_ensemble(
            &lattice,
            rule,
            seed,
            count,
            &grow,
            &stack,
            read_voltages,
        )?),
        _ => None,
    };
    let regime = match class.regime {
        Regime::StableSoft => "stable_soft",
        Regime::Progressive => "progressive",
        Regime::Hard => "hard",
    };
    let summary = CircuitSummary {
        drive: if compliance.is_some() {
            "compliance"
        } else {
            "voltage"
        }
        .to_owned(),
        series_resistance: r_s,
        compliance_current: compliance,
        regime: regime.to_owned(),
        t_fail: class.t_fail,
        stopped: spot.is_some(),
        t_stop: spot.map(|f| f.t_stop),
        final_spot_conductance: spot.map(|f| f.g_bd),
        final_spot_resistance: spot.map(|f| f.r_spot),
        final_spot_current: spot.map(|f| f.point.i_spot),
        final_spot_voltage: spot.map(|f| f.point.v_c),
        branch: spot.and_then(|f| f.branch()).map(|b| {
            match b {
                SpotBranch::Qpc => "qpc",
                SpotBranch::Ohmic => "ohmic",
            }
            .to_owned()
        }),
        steps: steps as u64,
        out_of_range,
        ensemble,
    };
    Ok((summary, reported))
}

/// What a `closed_loop` stress adds to the report: its summary, its
/// parameters and its CSV columns.
type LoopOutput = (
    ClosedLoopSummary,
    Vec<ReportedParameter>,
    Vec<(Cow<'static, str>, Column)>,
);

/// The input key a [`LoopError`] is about.
fn loop_error(e: &LoopError) -> CliError {
    match e {
        LoopError::CapZero => CliError::Invalid("stress.cap: must be at least 1".into()),
        LoopError::Parameter(name) => {
            CliError::Invalid(format!("stress.{name}: `{name}` is out of range"))
        }
        LoopError::VoltageCeiling { pulse } => CliError::Invalid(format!(
            "stress.v_max: pulse {pulse} would leave (0, v_max]: check stress.v_first, \
             stress.v_step and stress.cap"
        )),
        LoopError::ThresholdBelowBackground => CliError::Invalid(
            "stress.threshold: at or below the read current of the undamaged stack".into(),
        ),
        LoopError::Read(m) => CliError::Run(format!("[circuit] read current: {m}")),
        LoopError::Schedule(e) => CliError::Run(format!("stress: {e}")),
    }
}

/// Runs `stress.mode = "closed_loop"`: per sample, pulse, read the current of
/// the `[circuit]` stack and spot, then stop, repeat or step the voltage.
///
/// Samples run in parallel and are reduced in sample order, so the report is
/// the same on any thread count.
fn run_loop(
    lattice: Lattice,
    rule: crate::input::NeighbourRule,
    r: &RateLawSection,
    s: &StressSection,
    i: &IntegratorSection,
    c: &CircuitSection,
) -> Result<LoopOutput, CliError> {
    let t_ox = lattice.thickness().value();
    let (law, mut reported) = build_law(r, t_ox)?;
    let given = "checked by Input::parse";
    let mut user = |key: &str, n: Option<Number>, unit: &'static str| -> Result<f64, CliError> {
        reported_user(&mut reported, key, n.expect(given), unit).map(|p| p.value())
    };
    let temperature = user("stress.temperature", s.temperature, "K")?;
    let on = user("stress.on", s.on, "s")?;
    let off = user("stress.off", s.off, "s")?;
    let v_first = user("stress.v_first", s.v_first, "V")?;
    let v_step = match s.v_step {
        Some(n) => user("stress.v_step", Some(n), "V")?,
        None => 0.0,
    };
    let v_max = user("stress.v_max", s.v_max, "V")?;
    let v_read = user("stress.v_read", s.v_read, "V")?;
    let threshold = user("stress.threshold", s.threshold, "A")?;
    let cap = s.cap.expect(given);
    let termination = match s.termination.as_deref() {
        Some("after_crossing") => Termination::AfterCrossing {
            delay: user("stress.delay", s.delay, "s")?,
        },
        _ => Termination::EndOfPulse,
    };
    let cfg = LoopConfig {
        on,
        off,
        v_first,
        v_step,
        v_max,
        v_read,
        threshold,
        cap,
        termination,
    };

    // The read current: the stack of `[circuit]` with the defects present and,
    // once they percolate, the spot at its initial conductance.
    let value = |key: &str| -> f64 {
        c.entries()
            .into_iter()
            .find(|e| e.0 == key)
            .and_then(|e| e.3)
            .expect(given)
            .value
    };
    let stack = ReadStack {
        temperature: value("temperature"),
        eps_r: value("eps_r"),
        barrier_offset: value("barrier_offset"),
        mass_ratio: value("mass_ratio"),
        series_resistance: c.series_resistance.map_or(0.0, |n| n.value),
        qpc_modes: value("qpc_modes"),
        qpc_phi: value("qpc_phi"),
        qpc_alpha: value("qpc_alpha"),
        branch_cutoff: value("branch_cutoff"),
    }
    .build(lattice)?;
    let g_spot = value("g_initial");
    fn state<'a>(defects: &'a [u32], spot: Option<&'a [u32]>, g_spot: f64) -> StackState<'a> {
        StackState {
            defects,
            spot: spot.map(|path| Spot { path, g_spot }),
        }
    }
    let read = |d: &[u32], sp: Option<&[u32]>, v: f64| {
        stack
            .at_stack_voltage(&state(d, sp, g_spot), v)
            .map(|pt| pt.i_total.abs())
            .map_err(|e| e.to_string())
    };
    // The terminal current at a pulse voltage, through the series resistor.
    let terminal = |d: &[u32], sp: Option<&[u32]>, v: f64| {
        stack
            .solve(&state(d, sp, g_spot), Drive::Voltage(v))
            .map(|pt| pt.i_total.abs())
            .map_err(|e| e.to_string())
    };

    // Refuse what the integrator would refuse before the samples run, so the
    // closure below cannot fail on it. The loop's own pulses are held
    // segments like this one; their values are checked, with the key named,
    // by `run_closed_loop`.
    let probe = Schedule::new(vec![held(1.0, 1.0)])
        .map_err(|e| CliError::Invalid(format!("stress: {e}")))?;
    let refused = |e: &dyn std::fmt::Display| CliError::Invalid(format!("stress: {e}"));
    ScheduledStress::new(&probe, t_ox, temperature)
        .map_err(|e| refused(&e))
        .and_then(|st| {
            Problem::new(lattice, rule.to_library(), law.as_ref(), &st)
                .map(|_| ())
                .map_err(|e| CliError::Run(format!("[integrator]: {e}")))
        })?;

    let first = i.first_sample.unwrap_or(0);
    let lib_rule = rule.to_library();
    let run_one = |sample: u32| -> Result<(LoopOutcome, f64), LoopError> {
        let run = |schedule: &Schedule| {
            let st = ScheduledStress::new(schedule, t_ox, temperature)
                .expect("the stress was checked before the run");
            let problem = Problem::new(lattice, lib_rule, law.as_ref(), &st)
                .expect("the problem was checked before the run");
            integrator::run_sample_with_events(&problem, i.seed, sample)
        };
        let outcome = run_closed_loop(&cfg, lattice, lib_rule, &run, &read)?;
        let energy = delivered_energy(&outcome, lattice, lib_rule, &terminal)?;
        Ok((outcome, energy))
    };
    let runs = run_samples(first, i.samples, run_one)
        .map_err(|e| CliError::Run(format!("[integrator]: {e}")))?;
    // The first error in sample order, whatever the thread count.
    let runs = runs
        .into_iter()
        .collect::<Result<Vec<_>, _>>()
        .map_err(|e| loop_error(&e))?;
    let (outcomes, energies): (Vec<LoopOutcome>, Vec<f64>) = runs.into_iter().unzip();

    let levels = DEFAULT_QUANTILES;
    let sum = summarise_loop(&outcomes, &levels).map_err(|e| loop_error(&e))?;
    let count = outcomes.len() as f64;
    // Sequential, in sample order: independent of the thread count.
    let mean_delivered_energy = energies.iter().sum::<f64>() / count;
    let summary = ClosedLoopSummary {
        law: r.law_name().name().to_owned(),
        seed: i.seed,
        first_sample: first,
        samples: sum.samples,
        cap,
        read_voltage: v_read,
        threshold,
        termination: s
            .termination
            .clone()
            .unwrap_or_else(|| "end_of_pulse".to_owned()),
        detected: sum.detected,
        undetected_fraction: sum.undetected_fraction,
        interval: "wilson_95".to_owned(),
        undetected_lower: sum.undetected_interval.map(|i| i.lower),
        undetected_upper: sum.undetected_interval.map(|i| i.upper),
        pulses_to_detection: sum.pulses_to_detection,
        resistance_quantiles: sum
            .resistance_quantiles
            .iter()
            .map(|&(p, resistance)| Quantile { p, resistance })
            .collect(),
        full_cap_stress_time: sum.full_cap_stress_time,
        mean_delivered_energy,
    };

    // The columns of an open-loop run, so that the report of a threshold no
    // current reaches can be read against the schedule report, then the
    // loop's own. A sample without breakdown is censored at the end of the
    // emitted schedule.
    let volume = lattice.volume();
    let end_of = |o: &LoopOutcome| {
        if o.detected_at.is_some() {
            o.end_of_stress
        } else {
            cap as f64 * (on + off)
        }
    };
    let columns: Vec<(Cow<'static, str>, Column)> = vec![
        (
            "sample".into(),
            Column::Index(outcomes.iter().map(|o| o.result.sample).collect()),
        ),
        (
            "defects".into(),
            Column::Count(outcomes.iter().map(|o| o.result.defects).collect()),
        ),
        (
            "N_BD".into(),
            Column::Float(
                outcomes
                    .iter()
                    .map(|o| f64::from(o.result.defects) / volume)
                    .collect(),
            ),
        ),
        (
            "t_BD".into(),
            Column::Float(
                outcomes
                    .iter()
                    .map(|o| o.result.t_bd.unwrap_or_else(|| end_of(o)))
                    .collect(),
            ),
        ),
        (
            "censored".into(),
            Column::Flag(outcomes.iter().map(|o| o.result.t_bd.is_none()).collect()),
        ),
        (
            "pulses".into(),
            Column::OptionalIndex(
                outcomes
                    .iter()
                    .map(|o| {
                        o.detected_at
                            .map(|k| usize::try_from(k).unwrap_or(usize::MAX))
                    })
                    .collect(),
            ),
        ),
        (
            "stress_time".into(),
            Column::Float(outcomes.iter().map(|o| o.stress_time).collect()),
        ),
        (
            "read_resistance".into(),
            Column::OptionalFloat(outcomes.iter().map(|o| o.resistance).collect()),
        ),
        ("delivered_energy".into(), Column::Float(energies)),
    ];
    Ok((summary, reported, columns))
}

/// A held pulse (conductor 0 at `v`, conductor 1 at 0 V) of `duration` s.
fn held(v: f64, duration: f64) -> Segment {
    Segment::new(duration, [Terminal::held(v), Terminal::held(0.0)])
}

/// Solves `[stack]`: its summary and its parameters.
fn run_stack(s: &StackSection) -> Result<(StackSummary, Vec<ReportedParameter>), CliError> {
    let mut reported = Vec::new();
    let voltage = reported_user(&mut reported, "stack.voltage", s.voltage, "V")?.value();
    let mut layers = Vec::with_capacity(s.layers.len());
    for (i, l) in s.layers.iter().enumerate() {
        let t = reported_user(
            &mut reported,
            &format!("stack.layers[{i}].thickness"),
            l.thickness,
            "m",
        )?;
        let e = reported_user(
            &mut reported,
            &format!("stack.layers[{i}].eps_r"),
            l.eps_r,
            "1",
        )?;
        layers.push(Layer::new(t.value(), e.value()));
    }
    let mut sheet = Vec::new();
    for (j, &q) in s.sheet_charge.iter().flatten().enumerate() {
        let p = reported_user(
            &mut reported,
            &format!("stack.sheet_charge[{j}]"),
            q,
            "C/m^2",
        )?;
        sheet.push(p.value());
    }
    let sol = fields::solve_stack(&layers, voltage, &sheet)
        .map_err(|e| CliError::Run(format!("[stack]: {e}")))?;
    let summary = StackSummary {
        voltage,
        field: sol.field,
        voltage_drop: sol.voltage_drop,
        interface_field: sol
            .interface_field
            .iter()
            .map(|f| InterfaceField {
                below: f.below,
                above: f.above,
            })
            .collect(),
        capacitance_per_area: sol.capacitance_per_area,
    };
    Ok((summary, reported))
}

/// Why a stack could not be set up, as the CLI reports it (the library error
/// has no message of its own).
fn stack_error(e: &StackError) -> CliError {
    CliError::Run(match e {
        StackError::Field(f) => format!("[stack_mc]: {f}"),
        StackError::Integrator { layer, error } => {
            format!("[stack_mc].layers[{layer}]: {error}")
        }
        StackError::TooManySamples(t) => format!("[stack_mc]: {t:?}"),
        StackError::LawCount { laws, layers } => {
            format!("[stack_mc]: {laws} rate laws for {layers} layers")
        }
        StackError::InjectionCount { energies, layers } => {
            format!("[stack_mc]: {energies} carrier energies for {layers} layers")
        }
        // The one-lattice model is not reachable from the input (library
        // level, #468; the input is #467).
        StackError::DepthCount { drives, depths } => {
            format!("[stack_mc]: {drives} depth drives for {depths} cell layers")
        }
        StackError::LayersDiffer { layer } => {
            format!("[stack_mc].layers[{layer}]: cell size or lateral size differs from layer 0")
        }
    })
}

/// What `[stack_mc]` adds to the report: its summary, its parameters and
/// its CSV columns.
type StackMcOutput = (
    StackMcSummary,
    Vec<ReportedParameter>,
    Vec<(Cow<'static, str>, Column)>,
);

/// Each mechanism's energy-window report paired with where its window came
/// from (`None` for a mechanism without an energy window), in mechanism
/// order (issues #521, #584).
type MechanismWindows = Vec<Option<(DtWindow, WindowProvenance)>>;

/// The conduction solve of `[stack_mc.conduction]` at the signed `voltage`:
/// one call of `StackIv::injection_by_group`, whose flux, energies, fields
/// and current density feed the laws and the Monte Carlo.
fn solve_stack_conduction(
    c: &StackConductionInput,
    m: &StackMcSection,
    layers: &[StackLayer],
    voltage: f64,
    temperature: f64,
    reported: &mut Vec<ReportedParameter>,
) -> Result<(GroupInjection, MechanismWindows), CliError> {
    let invalid = |what: &str, e: &dyn std::fmt::Display| {
        CliError::Invalid(format!("[stack_mc.conduction] {what}: {e}"))
    };
    let assumed = |v: f64, u: &'static str| Parameter::assumed(v, u);
    // One lattice for the conduction solve: the layers share the cell edge
    // and the area, so the flux and the current density are one number each.
    let first = &layers[0].lattice;
    let (a0, area) = (first.a0(), first.area());
    let mut total = 0.0;
    for (i, l) in layers.iter().enumerate() {
        if l.lattice.a0().value() != a0.value() || l.lattice.area().value() != area.value() {
            return Err(CliError::Invalid(format!(
                "stack_mc.layers[{i}]: `[stack_mc.conduction]` solves one column lattice, so \
                 every layer needs the same `a0` and `area` as layer 0"
            )));
        }
        total += l.lattice.thickness().value();
    }
    let lattice = Lattice::from_parameters(a0, area, assumed(total, "m"))
        .map_err(|e| invalid("lattice", &e))?;

    let mut conduction_layers = Vec::new();
    let mut groups = Vec::with_capacity(layers.len());
    for (i, (l, stack_layer)) in m.layers.iter().zip(layers).enumerate() {
        let key = |k: &str| format!("stack_mc.layers[{i}].{k}");
        let thickness = stack_layer.lattice.thickness().value();
        let mut quantity = |name: &str,
                            unit: &'static str,
                            uniform: Option<Number>,
                            graded: Option<GradingKeys>|
         -> Result<Grading, CliError> {
            if let Some(n) = uniform {
                return Ok(Grading::uniform(
                    reported_user(reported, &key(name), n, unit)?.value(),
                ));
            }
            let g = graded.expect("checked by Input::parse");
            let base = key(&format!("grading.{name}"));
            let start = reported_user(reported, &format!("{base}.start"), g.start, unit)?.value();
            let end = reported_user(reported, &format!("{base}.end"), g.end, unit)?.value();
            let bow = match g.bow {
                Some(b) => reported_user(reported, &format!("{base}.bow"), b, unit)?.value(),
                None => 0.0,
            };
            Ok(Grading { start, end, bow })
        };
        match &l.grading {
            None => {
                let offset = quantity("barrier_offset", "eV", l.barrier_offset, None)?;
                let mass = quantity("mass_ratio", "1", l.mass_ratio, None)?;
                conduction_layers.push(
                    ConductionLayer::from_ev(
                        Layer::new(thickness, stack_layer.eps_r),
                        offset.start,
                        Source::Assumed,
                        mass.start,
                        Source::Assumed,
                    )
                    .map_err(|e| invalid(&format!("layer {i}"), &e))?,
                );
                groups.push(1);
            }
            Some(g) => {
                let offset = quantity("barrier_offset", "eV", l.barrier_offset, g.barrier_offset)?;
                let mass = quantity("mass_ratio", "1", l.mass_ratio, g.mass_ratio)?;
                let eps = match g.eps_r {
                    Some(k) => {
                        let base = key("grading.eps_r");
                        let start =
                            reported_user(reported, &format!("{base}.start"), k.start, "1")?
                                .value();
                        let end =
                            reported_user(reported, &format!("{base}.end"), k.end, "1")?.value();
                        let bow = match k.bow {
                            Some(b) => {
                                reported_user(reported, &format!("{base}.bow"), b, "1")?.value()
                            }
                            None => 0.0,
                        };
                        Grading { start, end, bow }
                    }
                    None => Grading::uniform(stack_layer.eps_r),
                };
                let pieces = usize::try_from(g.sub_pieces)
                    .map_err(|_| CliError::Invalid(key("grading.sub_pieces is too large")))?;
                let graded =
                    GradedLayer::new(thickness, offset, mass, eps, pieces, Source::Assumed)
                        .map_err(|e| invalid(&format!("layer {i} grading"), &e))?;
                let expanded = graded
                    .expand()
                    .map_err(|e| invalid(&format!("layer {i} grading"), &e))?;
                groups.push(expanded.len());
                conduction_layers.extend(expanded);
            }
        }
    }

    let mut mechanisms: Vec<Box<dyn Conduction>> = Vec::new();
    for (j, mech) in c.mechanisms.iter().enumerate() {
        let base = format!("stack_mc.conduction.mechanisms[{j}]");
        let mut get = |name: &str, unit: &'static str, n: Option<Number>| {
            reported_user(
                reported,
                &format!("{base}.{name}"),
                n.expect("checked by Input::parse"),
                unit,
            )
        };
        let built: Box<dyn Conduction> = match mech.kind.as_str() {
            "direct_tunnelling" => {
                let dt = DirectTunnelling::new(
                    get("fermi_energy", "J", mech.fermi_energy)?,
                    get("transverse_mass", "kg", mech.transverse_mass)?,
                )
                .map_err(|e| invalid(&base, &e))?;
                // A `window_kt` in the input makes the window exact
                // (`with_quadrature`, issue #521); without one the window
                // adapts. Finite and positive: checked by `Input::parse`.
                let dt = match mech.window_kt {
                    Some(n) => dt
                        .with_quadrature(DtQuadrature {
                            window_kt: n.value,
                            ..DtQuadrature::default()
                        })
                        .map_err(|e| invalid(&base, &e))?,
                    None => dt,
                };
                Box::new(dt)
            }
            "poole_frenkel" => {
                let lowering = match mech.lowering.as_deref() {
                    Some("schottky") => Lowering::Schottky,
                    _ => Lowering::CoulombCentre,
                };
                Box::new(
                    PooleFrenkel::new(
                        get("trap_depth", "J", mech.trap_depth)?,
                        get("optical_permittivity", "1", mech.optical_permittivity)?,
                        get("mobility_dos", "1/(V m s)", mech.mobility_dos)?,
                        lowering,
                    )
                    .map_err(|e| invalid(&base, &e))?,
                )
            }
            _ => Box::new(
                TrapAssistedTunnelling::new(
                    get("trap_depth", "J", mech.trap_depth)?,
                    get("attempt_frequency", "1/s", mech.attempt_frequency)?,
                    a0,
                )
                .map_err(|e| invalid(&base, &e))?,
            ),
        };
        mechanisms.push(built);
    }

    // The terminal is the stack: no series resistance, no shunt.
    let circuit = SeriesCircuit::new(assumed(0.0, "ohm"), assumed(0.0, "S"))
        .map_err(|e| invalid("circuit", &e))?;
    let mut iv = StackIv::new(conduction_layers, lattice, mechanisms, temperature, circuit)
        .map_err(|e| invalid("stack", &e))?;
    if let Some(e) = &c.electrodes {
        let origin = reported_user(reported, "stack_mc.conduction.electrodes[0]", e[0], "eV")?;
        let far = reported_user(reported, "stack_mc.conduction.electrodes[1]", e[1], "eV")?;
        iv = iv.with_electrodes(
            ElectrodeOffsets::from_ev(
                origin.value(),
                Source::Assumed,
                far.value(),
                Source::Assumed,
            )
            .map_err(|e| invalid("electrodes", &e))?,
        );
    }
    if let Some(f) = &c.image_force {
        let eps = reported_user(
            reported,
            "stack_mc.conduction.image_force.optical_permittivity",
            f.optical_permittivity,
            "1",
        )?;
        let pieces = f.pieces.unwrap_or(DEFAULT_IMAGE_FORCE_PIECES);
        let pieces = usize::try_from(pieces)
            .map_err(|_| CliError::Invalid("image_force.pieces is too large".into()))?;
        iv = iv.with_image_force(
            ImageForce::new(eps.value()).map_err(|e| invalid("image_force", &e))?,
            pieces,
        );
    }
    let fresh = StackState {
        defects: &[],
        spot: None,
    };
    let injection = iv
        .injection_by_group(&fresh, voltage, &groups)
        .map_err(|e| CliError::Run(format!("[stack_mc.conduction]: {e}")))?;
    // The energy-window report of each mechanism behind that current
    // (issue #521): the summary carries it so a truncated current cannot be
    // read as a result. Paired with where each window came from (issue
    // #584): a mechanism with a report is `direct_tunnelling`, the only
    // kind that takes `window_kt` (validation refuses it on the others), so
    // its window was `given` when the key was present and `adaptive`
    // otherwise.
    let windows = iv
        .mechanism_windows(voltage, &groups)
        .map_err(|e| CliError::Run(format!("[stack_mc.conduction]: {e}")))?;
    let windows = windows
        .into_iter()
        .zip(c.mechanisms.iter())
        .map(|(w, mech)| {
            w.map(|w| {
                let provenance = if mech.window_kt.is_some() {
                    WindowProvenance::Given
                } else {
                    WindowProvenance::Adaptive
                };
                (w, provenance)
            })
        })
        .collect::<Vec<_>>();
    Ok((injection, windows))
}

/// Runs `[stack_mc]`.
fn run_stack_mc(r: &RateLawSection, m: &StackMcSection) -> Result<StackMcOutput, CliError> {
    let mut reported = Vec::new();
    // The power law needs one thickness and `Input::parse` refused it, so
    // no law built here reads `t_ox`; NaN makes a slip fail loudly.
    let (law, law_reported) = build_law(r, f64::NAN)?;
    reported.extend(law_reported);
    let voltage = reported_user(&mut reported, "stack_mc.voltage", m.voltage, "V")?.value();
    let temperature =
        reported_user(&mut reported, "stack_mc.temperature", m.temperature, "K")?.value();
    let end_time = match m.end_time {
        Some(n) => reported_user(&mut reported, "stack_mc.end_time", n, "s")?.value(),
        None => f64::INFINITY,
    };
    let mut layers = Vec::with_capacity(m.layers.len());
    // A layer's own law, if it has one; the others use the top-level `law`.
    let mut own_laws: Vec<Option<Box<dyn GenerationRate>>> = Vec::with_capacity(m.layers.len());
    let mut law_names = Vec::with_capacity(m.layers.len());
    for (i, l) in m.layers.iter().enumerate() {
        let key = |k: &str| format!("stack_mc.layers[{i}].{k}");
        if let Some(own) = &l.rate_law {
            let (built, own_reported) =
                build_law_in(&format!("stack_mc.layers[{i}].rate_law"), own, f64::NAN)?;
            reported.extend(own_reported);
            own_laws.push(Some(built));
            law_names.push(own.law_name().name().to_owned());
        } else {
            own_laws.push(None);
            law_names.push(r.law_name().name().to_owned());
        }
        let a0 = match l.a0 {
            Some(n) => reported_user(&mut reported, &key("a0"), n, "m")?,
            None => {
                reported.push(ReportedParameter::library(&key("a0"), &SWEEP_A0));
                SWEEP_A0
            }
        };
        let area = reported_user(&mut reported, &key("area"), l.area, "m^2")?;
        let thickness = reported_user(&mut reported, &key("thickness"), l.thickness, "m")?;
        let eps_r = reported_user(&mut reported, &key("eps_r"), l.eps_r, "1")?;
        let lattice = Lattice::from_parameters(a0, area, thickness)
            .map_err(|e| CliError::Run(format!("[stack_mc].layers[{i}]: {e}")))?;
        layers.push(StackLayer {
            lattice,
            eps_r: eps_r.value(),
        });
    }
    let rule = m
        .neighbour_rule
        .unwrap_or(crate::input::NeighbourRule::Face);
    let laws: Vec<&dyn GenerationRate> = own_laws
        .iter()
        .map(|o| o.as_deref().unwrap_or(law.as_ref()))
        .collect();
    let stack = Stack::new(
        &layers,
        rule.to_library(),
        &laws,
        voltage,
        temperature,
        end_time,
    )
    .map_err(|e| stack_error(&e))?;
    let (stack, solve) = match &m.conduction {
        Some(c) => {
            let (solve, windows) =
                solve_stack_conduction(c, m, &layers, voltage, temperature, &mut reported)?;
            for (j, w) in windows
                .iter()
                .enumerate()
                .filter_map(|(j, w)| w.as_ref().map(|(w, _)| (j, w)))
                .filter(|(_, w)| w.truncated)
            {
                eprintln!(
                    "warning: [stack_mc.conduction] mechanism {j} (kind = \"{}\") integrated to \
                     {} k_B T above the cathode Fermi level with the part above it not shown \
                     negligible; its current is a lower bound, not a result",
                    c.mechanisms[j].kind, w.window_kt_used
                );
            }
            let stack = stack.with_conduction(&solve).map_err(|e| stack_error(&e))?;
            (stack, Some((solve, windows)))
        }
        None => (stack, None),
    };
    let paths: Vec<String> = stack
        .problems()
        .map_err(|e| stack_error(&e))?
        .iter()
        .map(|p| path_name(p.path()).to_owned())
        .collect();
    let first = m.first_sample.unwrap_or(0);
    let results = stack::run(&stack, m.seed, first, m.samples).map_err(|e| stack_error(&e))?;

    let n_layers = layers.len();
    let fractions = stack::layer_fractions(n_layers, results.iter().map(|r| r.layer));
    let mut out_of_range: Vec<OutOfRange> = Vec::new();
    for o in results
        .iter()
        .flat_map(|r| &r.layer_results)
        .flat_map(|r| &r.out_of_range)
    {
        if !out_of_range.iter().any(|f| f.quantity == o.quantity) {
            out_of_range.push(*o);
        }
    }
    // As for the integrator: a sample with no breakdown is `censored` at the
    // end time, `inf` when there is none.
    let mut columns: Vec<(Cow<'static, str>, Column)> = vec![
        (
            "sample".into(),
            Column::Index(results.iter().map(|r| r.sample).collect()),
        ),
        (
            "layer".into(),
            Column::OptionalIndex(results.iter().map(|r| r.layer).collect()),
        ),
        (
            "t_BD".into(),
            Column::Float(results.iter().map(|r| r.t_bd.unwrap_or(end_time)).collect()),
        ),
        (
            "censored".into(),
            Column::Flag(results.iter().map(|r| r.t_bd.is_none()).collect()),
        ),
    ];
    for i in 0..n_layers {
        columns.push((
            Cow::Owned(format!("defects_{i}")),
            Column::Count(results.iter().map(|r| r.layer_results[i].defects).collect()),
        ));
    }
    let conduction = solve.map(|(solve, windows)| {
        let mut times: Vec<f64> = results.iter().filter_map(|r| r.t_bd).collect();
        times.sort_by(f64::total_cmp);
        let failing_layer = fractions
            .counts
            .iter()
            .enumerate()
            .filter(|&(_, &c)| c > 0)
            .fold(None, |best: Option<(usize, u64)>, (i, &c)| match best {
                Some((_, b)) if b >= c => best,
                _ => Some((i, c)),
            })
            .map(|(i, _)| i);
        let layer_conduction = (0..n_layers)
            .map(|i| {
                let drive = &stack.drives()[i];
                let law = stack.laws()[i];
                let flags: Vec<String> = law
                    .validity()
                    .check(drive)
                    .iter()
                    .map(ToString::to_string)
                    .collect();
                (
                    format!("layer_{i}"),
                    StackLayerConduction {
                        field: stack.layer_fields()[i],
                        energy: solve.energy[i],
                        rate: law.rate(drive),
                        yield_branch: law.yield_branch(drive).map(yield_branch_token),
                        out_of_range_count: flags.len(),
                        out_of_range: flags,
                    },
                )
            })
            .collect();
        let mechanism_windows: std::collections::BTreeMap<String, StackMechanismWindow> = windows
            .into_iter()
            .enumerate()
            .filter_map(|(j, w)| {
                w.map(|(w, provenance)| {
                    (
                        format!("mechanism_{j}"),
                        StackMechanismWindow {
                            window_kt_used: w.window_kt_used,
                            truncated: w.truncated,
                            provenance,
                        },
                    )
                })
            })
            .collect();
        StackConductionSummary {
            current_density: solve.current_density,
            injected_flux: solve.flux,
            fields_include_builtin_field: true,
            median_t_bd: times.get(times.len() / 2).copied(),
            failing_layer,
            layers: layer_conduction,
            mechanism_windows,
            not_in_effect: not_in_effect(&ConductionModels::STACK_MC),
        }
    });
    let summary = StackMcSummary {
        law: r.law_name().name().to_owned(),
        voltage,
        layer_field: stack.layer_fields().to_vec(),
        paths,
        seed: m.seed,
        first_sample: first,
        samples: m.samples,
        neighbour_rule: rule.name().to_owned(),
        cells: layers
            .iter()
            .map(|l| {
                let (nx, ny, nz) = l.lattice.dims();
                [nx, ny, nz]
            })
            .collect(),
        broken_down: results.iter().filter(|r| r.t_bd.is_some()).count() as u64,
        failing_layer_counts: fractions.counts,
        failing_layer_fractions: fractions.of_samples,
        // The summary holds finite numbers only: 0 when nothing broke down
        // (`broken_down` says so).
        failing_layer_fractions_of_broken_down: fractions
            .of_broken_down
            .iter()
            .map(|f| f.unwrap_or(0.0))
            .collect(),
        layer_laws: law_names,
        time_calibrated: results
            .iter()
            .flat_map(|r| &r.layer_results)
            .all(|r| r.time_calibrated),
        out_of_range: out_of_range.iter().map(ToString::to_string).collect(),
        conduction,
    };
    Ok((summary, reported, columns))
}

/// The models of the conduction and breakdown chain that a `[stack_mc]` run
/// can use beyond the ones it always uses. Each flag says whether the run
/// used that model; [`not_in_effect`] lists the names of those it did not.
/// A model that reaches `[stack_mc]` is switched on here and drops out of the
/// report without any edit to the list.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct ConductionModels {
    /// Breakdown of a graded film as one percolating film (`OneLattice`).
    one_lattice: bool,
    /// Delivery of carriers that is not ballistic.
    non_ballistic_delivery: bool,
    /// Hole conduction (`with_holes`).
    holes: bool,
    /// The interface step (`with_interface_steps`).
    interface_step: bool,
    /// A semiconductor electrode (`with_semiconductor`).
    semiconductor_electrode: bool,
}

impl ConductionModels {
    /// What the `[stack_mc.conduction]` run builds today: one lattice per
    /// layer, ballistic delivery, electrons only, no interface step, metal
    /// electrodes. The yield above 3.5 eV is not a flag: it is a branch of
    /// the law, reported per layer as `yield_branch`.
    const STACK_MC: Self = Self {
        one_lattice: false,
        non_ballistic_delivery: false,
        holes: false,
        interface_step: false,
        semiconductor_electrode: false,
    };
}

/// The names of the models in `used` that the run did not use, for
/// `stack_mc.conduction.not_in_effect`.
fn not_in_effect(used: &ConductionModels) -> Vec<String> {
    [
        (used.one_lattice, "graded_film_as_one_percolating_film"),
        (used.non_ballistic_delivery, "non_ballistic_delivery"),
        (used.holes, "hole_conduction"),
        (used.interface_step, "interface_step"),
        (used.semiconductor_electrode, "semiconductor_electrode"),
    ]
    .into_iter()
    .filter(|&(in_use, _)| !in_use)
    .map(|(_, name)| name.to_owned())
    .collect()
}

/// The stable output token of a yield branch.
fn yield_branch_token(branch: YieldBranch) -> String {
    match branch {
        YieldBranch::PowerLaw => "power_law",
        YieldBranch::TabulatedHighEnergy => "tabulated_high_energy",
    }
    .to_owned()
}

/// The route-independent part of a [`LowTailSummary`]; the caller fills the
/// keys of its route.
fn low_tail_summary(lt: &low_tail::LowTail) -> LowTailSummary {
    LowTailSummary {
        time: None,
        area_ratio: None,
        defects: None,
        roots: None,
        particles: None,
        probability: lt.probability,
        interval_95: Bounds {
            lower: lt.interval.lower,
            upper: lt.interval.upper,
        },
        method: lt.method.to_owned(),
        effective_samples: lt.effective_samples,
        extrapolated: lt.extrapolated,
        warnings: lt
            .warnings
            .iter()
            .map(|w| WarningSummary {
                code: w.code().to_owned(),
                message: w.message().to_owned(),
            })
            .collect(),
        uncertainty: None,
    }
}

/// The library declarations of `[uncertainty]`. A citation key must be
/// `'static` in the library; the CLI runs once and exits, so the few keys of
/// one input file are leaked.
fn declarations(u: &crate::input::UncertaintySection) -> Declarations {
    let slope = u.extension_slope.as_ref();
    Declarations {
        slope_sigma: slope.and_then(|s| s.sigma),
        slope_alternatives: slope
            .and_then(|s| s.alternatives.as_ref())
            .map(|alts| {
                alts.iter()
                    .map(|a| Alternative {
                        value: a.value.expect("validated: alternative has a value"),
                        citation: Box::leak(
                            a.source
                                .clone()
                                .expect("validated: alternative has a source")
                                .into_boxed_str(),
                        ),
                    })
                    .collect()
            })
            .unwrap_or_default(),
        area_ratio_relative: u.area_ratio.as_ref().and_then(|r| r.relative_sigma),
        time_relative: u.time.as_ref().and_then(|r| r.relative_sigma),
        anchor_quantile: u.anchor_quantile,
    }
}

/// A refusal of the uncertainty propagation, as a message that names the
/// input. The library's invalid-declaration errors carry the input name.
fn extension_error(e: lt_unc::ExtensionError) -> CliError {
    use lt_unc::ExtensionError as E;
    match e {
        E::LowTail(e) => CliError::Run(format!("[low_tail]: {e}")),
        E::Uncertainty(e) => CliError::Run(format!("[uncertainty]: {e}")),
        E::Parameter(e) => CliError::Run(format!("[uncertainty]: {e}")),
        E::InvalidAnchor => {
            CliError::Invalid("uncertainty.anchor_quantile must be in (0, 1)".into())
        }
    }
}

fn bounds(i: frenkel::stats::weibull::Interval) -> Bounds {
    Bounds {
        lower: i.lower,
        upper: i.upper,
    }
}

/// The block of a `[low_tail]` run that declares nothing: every input is
/// counted as exact, and the report says so.
fn assumed_exact_summary() -> UncertaintySummary {
    let names = [
        lt_unc::INPUT_SLOPE,
        lt_unc::INPUT_AREA_RATIO,
        lt_unc::INPUT_TIME,
    ];
    UncertaintySummary {
        statement: format!(
            "treated as exact, no uncertainty declared or declared zero: {}",
            names.join(", ")
        ),
        treated_exact: names.iter().map(ToString::to_string).collect(),
        independence: None,
        anchor_quantile: None,
        sampling_interval_95: None,
        parameter_interval_95: None,
        combined_interval_95: None,
        dominant_input: None,
        alternatives: None,
        inputs: Vec::new(),
        first_order_adequate: None,
    }
}

fn uncertainty_summary(u: &lt_unc::LowTailUncertainty) -> UncertaintySummary {
    let bound = |(p, a): (f64, Alternative)| AlternativeBound {
        probability: p,
        value: a.value,
        source: a.citation.to_owned(),
    };
    UncertaintySummary {
        treated_exact: u.treated_exact.iter().map(ToString::to_string).collect(),
        statement: u.exactness_statement(),
        independence: Some(frenkel::stats::uncertainty::INDEPENDENCE.to_owned()),
        anchor_quantile: Some(u.anchor_quantile),
        sampling_interval_95: Some(bounds(u.sampling_interval())),
        parameter_interval_95: Some(bounds(u.parameter_interval)),
        combined_interval_95: Some(bounds(u.combined_interval)),
        dominant_input: u.dominant.map(ToOwned::to_owned),
        alternatives: u.alternatives.map(|r| AlternativesSummary {
            low: bound(r.low),
            high: bound(r.high),
        }),
        inputs: u
            .propagation
            .inputs
            .iter()
            .map(|r| UncertainInputSummary {
                name: r.name.to_owned(),
                status: r.status.label().to_owned(),
                scale: match r.scale {
                    Scale::Log => "log",
                    Scale::Linear => "linear",
                }
                .to_owned(),
                sensitivity: r.sensitivity,
                variance: r.variance,
                curvature_ratio: r.curvature_ratio,
            })
            .collect(),
        first_order_adequate: Some(u.propagation.first_order_adequate()),
    }
}

/// `[low_tail]` with `method = "multilevel-splitting"` on the `[lattice]`.
fn run_splitting(
    lattice: &Lattice,
    rule: crate::input::NeighbourRule,
    l: &crate::input::LowTailSection,
) -> Result<LowTailSummary, CliError> {
    let config = splitting::SplittingConfig {
        defects: l.defects.expect("validated: splitting has defects"),
        roots: l.roots.unwrap_or(40),
        particles: l.particles.unwrap_or(1000),
        levels: l
            .levels
            .clone()
            .unwrap_or_else(|| splitting::SplittingConfig::default_levels(lattice)),
    };
    let seed = l.seed.expect("validated: splitting has a seed");
    let lt = splitting::estimate(lattice, rule.to_library(), seed, &config)
        .map_err(|e| CliError::Run(format!("[low_tail]: {e}")))?;
    Ok(LowTailSummary {
        defects: Some(config.defects),
        roots: Some(config.roots),
        particles: Some(config.particles),
        ..low_tail_summary(&lt)
    })
}

fn weibull_summary(fit: &WeibullFit, quantity: Quantity, data_source: &str) -> WeibullSummary {
    WeibullSummary {
        quantity: quantity.name().to_owned(),
        unit: quantity.unit().to_owned(),
        data_source: data_source.to_owned(),
        n: fit.n,
        failures: fit.failures,
        beta: fit.beta,
        beta_bounds_95: Bounds {
            lower: fit.beta_bounds.lower,
            upper: fit.beta_bounds.upper,
        },
        eta: fit.eta,
        eta_bounds_95: Bounds {
            lower: fit.eta_bounds.lower,
            upper: fit.eta_bounds.upper,
        },
        log_likelihood: fit.log_likelihood,
    }
}

/// Runs the sections present in `input` on the current rayon pool.
///
/// # Errors
///
/// [`CliError::Run`] if the library refuses the lattice, the run or the fit;
/// [`CliError::Invalid`] if a user value is not a valid parameter.
pub fn execute(input: &Input) -> Result<Report, CliError> {
    if input.uncertainty.is_some()
        && !input
            .low_tail
            .as_ref()
            .is_some_and(|l| l.method() == LowTailMethod::WeibullAnalytic)
    {
        eprintln!(
            "warning: [uncertainty] declares inputs of [low_tail] with \
             method = \"weibull-analytic\"; the run has none, so it is ignored"
        );
    }
    let mut parameters = Vec::new();
    let mut percolation_summary = None;
    let mut weibull_summary_out = None;
    let mut low_tail_summary_out = None;
    let mut columns: Vec<(Cow<'static, str>, Column)> = Vec::new();
    let mut n_bd: Vec<f64> = Vec::new();
    let mut integrator_summary = None;
    let mut stack_summary = None;
    let mut stack_mc_summary = None;
    let mut circuit_summary = None;
    let mut closed_loop_summary = None;

    // The lattice is built, and its parameters reported, exactly once — here,
    // above every branch that samples it. With one build site the report-once
    // rule holds by construction; it used to be four hand-written guards that
    // had drifted into three policies, and an inactive `[circuit]` fell
    // through all of them and dropped the `lattice.*` provenance rows
    // (issue #549). `Input::validate` accepts a `[lattice]` only alongside a
    // section that uses it, so building it here reports nothing extra.
    // `Lattice` is `Copy` (dimensions and parameters, no per-cell state), so
    // each branch takes a copy and nothing is allocated.
    let lattice = match &input.lattice {
        Some(l) => {
            let (lattice, reported) = build_lattice(l)?;
            parameters.extend(reported);
            let rule = l
                .neighbour_rule
                .unwrap_or(crate::input::NeighbourRule::Face);
            Some((lattice, rule))
        }
        None => None,
    };

    if let (Some((lattice, rule)), Some(r), Some(s), Some(i)) =
        (lattice, &input.rate_law, &input.stress, &input.integrator)
    {
        if s.mode_name() == StressMode::ClosedLoop {
            let c = input.circuit.as_ref().expect("checked by Input::parse");
            let (summary, reported, cols) = run_loop(lattice, rule, r, s, i, c)?;
            parameters.extend(reported);
            closed_loop_summary = Some(summary);
            columns = cols;
        } else {
            let (summary, reported, cols) = run_integrator(
                lattice,
                rule,
                r,
                s,
                i,
                input.initial_defects.as_ref(),
                input.radiation.as_ref(),
            )?;
            parameters.extend(reported);
            integrator_summary = Some(summary);
            columns = cols;
        }
    }

    if let (Some((lattice, rule)), Some(p)) = (lattice, &input.percolation) {
        let first = p.first_sample.unwrap_or(0);
        let results = percolation::run(&lattice, rule.to_library(), p.seed, first, p.samples)
            .map_err(|e| CliError::Run(format!("[percolation]: {e}")))?;
        let count = results.len();
        let defects: Vec<u32> = results.iter().map(|r| r.defects).collect();
        n_bd = results.iter().map(|r| r.n_bd).collect();
        // Sequential sums in sample order: independent of the thread count.
        let denom = count as f64;
        let mean_defects = defects.iter().map(|&d| f64::from(d)).sum::<f64>() / denom;
        let mean_n_bd = n_bd.iter().sum::<f64>() / denom;
        let (nx, ny, nz) = lattice.dims();
        percolation_summary = Some(PercolationSummary {
            seed: p.seed,
            first_sample: first,
            samples: p.samples,
            neighbour_rule: rule.name().to_owned(),
            cells: [nx, ny, nz],
            mean_defects,
            mean_n_bd,
        });
        columns.push((
            "sample".into(),
            Column::Index(results.iter().map(|r| r.sample).collect()),
        ));
        columns.push(("defects".into(), Column::Count(defects)));
        columns.push(("N_BD".into(), Column::Float(n_bd.clone())));
    }

    if let (Some((lattice, rule)), Some(lt)) = (
        lattice,
        input
            .low_tail
            .as_ref()
            .filter(|l| l.method() == LowTailMethod::MultilevelSplitting),
    ) {
        low_tail_summary_out = Some(run_splitting(&lattice, rule, lt)?);
    }

    if let Some(w) = &input.weibull {
        match &w.samples {
            None => {
                let fit = weibull::fit(&n_bd, &[])
                    .map_err(|e| CliError::Run(format!("[weibull]: {e}")))?;
                weibull_summary_out = Some(weibull_summary(&fit, Quantity::NBd, "percolation"));
            }
            Some(samples) => {
                let quantity = w.quantity.unwrap_or(Quantity::TBd);
                let censored = w
                    .censored
                    .clone()
                    .unwrap_or_else(|| vec![false; samples.len()]);
                let fit = weibull::fit(samples, &censored)
                    .map_err(|e| CliError::Run(format!("[weibull]: {e}")))?;
                weibull_summary_out = Some(weibull_summary(&fit, quantity, "user"));
                if let Some(l) = input
                    .low_tail
                    .as_ref()
                    .filter(|l| l.method() == LowTailMethod::WeibullAnalytic)
                {
                    let query = low_tail::Query {
                        time: l.time.expect("validated: weibull-analytic has a time"),
                        area_ratio: l.area_ratio.unwrap_or(1.0),
                        t_ox: l.thickness,
                        layers: l.layers.map(|n| n as usize),
                    };
                    let decl = input.uncertainty.as_ref().map(declarations);
                    let (lt, uncertainty) = match decl {
                        Some(decl) => {
                            let u = lt_unc::low_tail_uncertainty(
                                samples,
                                &censored,
                                &query,
                                IntervalBasis::Profile,
                                &decl,
                            )
                            .map_err(extension_error)?;
                            let summary = uncertainty_summary(&u);
                            (u.base, summary)
                        }
                        None => {
                            let lt = low_tail::low_tail(
                                samples,
                                &censored,
                                &query,
                                IntervalBasis::Profile,
                            )
                            .map_err(|e| CliError::Run(format!("[low_tail]: {e}")))?;
                            (lt, assumed_exact_summary())
                        }
                    };
                    low_tail_summary_out = Some(LowTailSummary {
                        time: Some(query.time),
                        area_ratio: Some(query.area_ratio),
                        defects: None,
                        roots: None,
                        particles: None,
                        uncertainty: Some(uncertainty),
                        ..low_tail_summary(&lt)
                    });
                }
                #[allow(clippy::cast_possible_truncation)]
                let index = (0..samples.len() as u32).collect();
                columns.push(("sample".into(), Column::Index(index)));
                columns.push((quantity.name().into(), Column::Float(samples.clone())));
                columns.push(("censored".into(), Column::Flag(censored)));
            }
        }
    }

    if let (Some(r), Some(m)) = (&input.rate_law, &input.stack_mc) {
        let (summary, reported, cols) = run_stack_mc(r, m)?;
        parameters.extend(reported);
        stack_mc_summary = Some(summary);
        columns = cols;
    }

    if let (Some((lattice, rule)), Some(c)) = (
        lattice,
        // An inactive circuit grows no spot: there is nothing to run.
        input.circuit.as_ref().filter(|c| c.is_active()),
    ) {
        let (summary, reported) = run_circuit(c, lattice, rule)?;
        parameters.extend(reported);
        circuit_summary = Some(summary);
    }

    if let Some(st) = &input.stack {
        let (summary, reported) = run_stack(st)?;
        parameters.extend(reported);
        stack_summary = Some(summary);
    }

    Ok(Report {
        summary: Summary {
            frenkel_version: frenkel::version().to_owned(),
            schema_version: input.schema_version,
            parameters,
            percolation: percolation_summary,
            integrator: integrator_summary,
            weibull: weibull_summary_out,
            low_tail: low_tail_summary_out,
            stack: stack_summary,
            stack_mc: stack_mc_summary,
            circuit: circuit_summary,
            closed_loop: closed_loop_summary,
        },
        samples: SampleTable { columns },
    })
}

/// Parses `text`, runs it and returns the report.
///
/// # Errors
///
/// Any [`CliError`] from parsing or running.
pub fn run_text(text: &str) -> Result<Report, CliError> {
    execute(&Input::parse(text)?)
}

/// Like [`run_text`], on a dedicated thread pool of `threads` workers
/// (`None`: the global pool). Results do not depend on the thread count.
///
/// # Errors
///
/// Any [`CliError`] from parsing or running; [`CliError::Run`] if the pool
/// cannot be built or `threads == Some(0)`.
pub fn run_text_threads(text: &str, threads: Option<usize>) -> Result<Report, CliError> {
    match threads {
        None => run_text(text),
        Some(0) => Err(CliError::Run(
            "threads must be a positive integer".to_owned(),
        )),
        Some(n) => rayon::ThreadPoolBuilder::new()
            .num_threads(n)
            .build()
            .map_err(|e| CliError::Run(format!("thread pool: {e}")))?
            .install(|| run_text(text)),
    }
}

/// Writes `summary.json` and `samples.csv` into `dir`, creating it. A run
/// with no per-sample rows (`[stack]` alone) writes no `samples.csv`.
///
/// # Errors
///
/// [`CliError::Io`] if a file or directory cannot be written.
pub fn write_report(report: &Report, dir: &Path) -> Result<(), CliError> {
    let io = |what: &Path, e: std::io::Error| CliError::Io(format!("{}: {e}", what.display()));
    std::fs::create_dir_all(dir).map_err(|e| io(dir, e))?;
    let summary = dir.join("summary.json");
    std::fs::write(&summary, report.summary_json()).map_err(|e| io(&summary, e))?;
    if !report.samples.columns.is_empty() {
        let samples = dir.join("samples.csv");
        std::fs::write(&samples, report.samples_csv()).map_err(|e| io(&samples, e))?;
    }
    Ok(())
}

#[cfg(test)]
mod not_in_effect_tests {
    use super::*;

    #[test]
    fn the_yield_above_3_5_ev_is_never_listed_as_absent() {
        let names = not_in_effect(&ConductionModels::STACK_MC);
        assert!(names.iter().all(|n| !n.contains("yield")), "{names:?}");
        assert!(names.contains(&"non_ballistic_delivery".to_owned()));
    }

    #[test]
    fn a_model_the_run_used_is_not_listed() {
        let used = ConductionModels {
            holes: true,
            semiconductor_electrode: true,
            ..ConductionModels::STACK_MC
        };
        let names = not_in_effect(&used);
        assert!(!names.contains(&"hole_conduction".to_owned()));
        assert!(!names.contains(&"semiconductor_electrode".to_owned()));
        assert_eq!(names.len(), 3);
    }
}
