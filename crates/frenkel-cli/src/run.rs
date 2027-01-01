//! Runs the sections of a parsed [`Input`] on the library.

use std::borrow::Cow;
use std::path::{Path, PathBuf};

use frenkel::initial_defects::InitialDefects;
use frenkel::integrator::{self, Path as IntegrationPath, Problem, SampleResult, Stress};
use frenkel::kinetics::hydrogen_release::HydrogenRelease;
use frenkel::kinetics::impact_damage::ImpactDamage;
use frenkel::kinetics::injection_energy::InjectionEnergy;
use frenkel::kinetics::one_over_e::OneOverE;
use frenkel::kinetics::power_law::PowerLaw;
use frenkel::kinetics::sqrt_e::SqrtE;
use frenkel::kinetics::thermochemical_e::ThermochemicalE;
use frenkel::kinetics::{GenerationRate, InvalidParameter, OutOfRange};
use frenkel::lattice::Lattice;
use frenkel::parameter::{Parameter, Source};
use frenkel::percolation::{self, splitting};
use frenkel::population::{self, FailureFractions, Population, SampleDraw};
use frenkel::radiation::{film_layer_doses, read_damage_export};
use frenkel::stats::low_tail::{self, IntervalBasis};
use frenkel::stats::low_tail_uncertainty::{self as lt_unc, Declarations};
use frenkel::stats::streaming_quantile::StreamingQuantile;
use frenkel::stats::uncertainty::{Alternative, InputReport, Scale};
use frenkel::stats::weibull::{self, WeibullFit};
use frenkel::stress::schedule::{
    failure_by_segment, repeat, Schedule, ScheduledStress, Segment, Terminal,
};
use frenkel::stress::{ConstantVoltage, FrequencyTerm, PulsedStress, VoltageRamp};
use frenkel::validation::SWEEP_A0;

use crate::error::CliError;
use crate::input::{
    parse_ion_flux, DoseSource, FrequencyTermSection, Input, IntegratorSection, IntegratorTable,
    LatticeSection, LawName, LowTailMethod, Number, Quantity, RateLawSection, SegmentInput,
    StressMode, StressSection, ValueUncertainty,
};
use crate::output::{
    AlternativeBound, AlternativesSummary, Bounds, Column, DamageExportSummary, IntegratorSummary,
    LowTailSummary, Origin, PercolationSummary, PopulationSummary, Report, ReportedParameter,
    SampleTable, ScheduleSummary, SegmentFailureSummary, Summary, TBdQuantilesSummary,
    TimeQuantile, UncertainInputSummary, UncertaintySummary, WarningSummary, WeibullSummary,
    DAMAGE_EXPORT_ASSUMPTIONS, T_BD_QUANTILE_LEVELS,
};

mod capacitive;
mod circuit;
mod constant_current;
mod gap;
mod growth;
mod mixture;
mod model_selection;
mod network;
mod projection;
mod rating;
mod recovery;
mod stack;
pub(crate) mod structure;

use capacitive::run_capacitive;
use circuit::{run_circuit, run_loop};
use constant_current::Film;
use gap::run_gap;
use network::run_network;
use recovery::run_recovery;
use stack::{run_stack, run_stack_mc};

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
        LawName::SqrtE => {
            let mut p = Vec::with_capacity(5);
            for (key, _) in law.keys() {
                p.push(user(key)?.expect(required));
            }
            let flux = parse_ion_flux(section, r.ion_flux.as_deref())?;
            Box::new(
                SqrtE::new(p[0], p[1], p[2], p[3], p[4])
                    .map_err(refused)?
                    .with_ion_flux(flux),
            )
        }
        LawName::ImpactDamage => {
            let mut p = Vec::with_capacity(4);
            for (key, _) in law.keys() {
                p.push(user(key)?.expect(required));
            }
            Box::new(ImpactDamage::new(p[0], p[1], p[2], p[3]).map_err(refused)?)
        }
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
        "I" => "stress.current",
        "v_max" => "stress.v_max",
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
    root: &str,
    path: &str,
    entries: &[SegmentInput],
    user: &mut UserNumber<'_>,
) -> Result<Vec<Segment>, CliError> {
    let invalid = |e| CliError::Invalid(format!("{root}: {e}"));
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
            flatten_segments(root, &key("segments"), group, user)?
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

/// The three effective values of the frequency term, each `user` or with the
/// library's citation, and the factor applied to the on-state field.
fn report_frequency_term(
    section: &FrequencyTermSection,
    term: &FrequencyTerm,
    period: f64,
) -> Vec<ReportedParameter> {
    let mut reported: Vec<ReportedParameter> = term
        .parameters()
        .iter()
        .zip(section.entries())
        .map(|((key, p), (_, _, given))| {
            let name = format!("stress.frequency_term.{key}");
            match given {
                Some(_) => ReportedParameter::user(&name, p),
                None => ReportedParameter::library(&name, p),
            }
        })
        .collect();
    // The frequency as `PulsedStress::with_frequency_term` takes it: within
    // its boundary slack it is clamped to the fitted range.
    let f = (1.0 / period).clamp(term.f0(), FrequencyTerm::MAX_FREQUENCY);
    let scale = Parameter::new(
        term.field_scale(f),
        "1",
        Source::Formula("doi:10.1063/5.0150268 Eqs. (16), (18)-(19): L(1 / period) / L(f0)"),
        None,
    );
    reported.push(ReportedParameter::library(
        "stress.frequency_term.field_scale",
        &scale,
    ));
    reported
}

/// The stress of `[stress]` across an oxide of thickness `t_ox` (m), and
/// its parameters (all `user`). `delivered` is the voltage a `[network]`
/// delivers, which then stands for `stress.voltage`.
fn build_stress(
    s: &StressSection,
    t_ox: f64,
    delivered: Option<f64>,
) -> Result<BuiltStress, CliError> {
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
    let mut frequency = None;
    let boxed: Box<dyn Stress> = match s.mode_name() {
        StressMode::ConstantVoltage => {
            let v = match delivered {
                Some(v) => v,
                None => user("stress.voltage", s.voltage.expect(given), "V")?,
            };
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
            let built = flatten_segments("stress.segments", "stress.segments", entries, &mut user)?;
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
        StressMode::ConstantCurrent => {
            return Err(CliError::Run(
                "stress.mode = \"constant_current\" borrows its stack: run it with run_integrator"
                    .into(),
            ))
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
            let mut stress =
                PulsedStress::new(period, duty, v_on, v_off, t_ox, temperature, horizon)
                    .map_err(stress_refused)?;
            if let Some(section) = &s.frequency_term {
                let term = section.to_library()?;
                stress = stress.with_frequency_term(term).map_err(stress_refused)?;
                frequency = Some(report_frequency_term(section, &term, period));
            }
            Box::new(stress)
        }
    };
    reported.extend(frequency.into_iter().flatten());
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

/// Both sample runners return the usual table and, when requested, the
/// population that produced it. Append the draws after the last column.
struct PopulationOutput {
    draws: Vec<SampleDraw>,
    fractions: FailureFractions,
}

impl PopulationOutput {
    fn append_to(self, columns: &mut Vec<(Cow<'static, str>, Column)>) -> PopulationSummary {
        let draws = self.draws;
        columns.extend([
            (
                "thickness_ratio".into(),
                Column::Float(draws.iter().map(|d| d.thickness_ratio).collect()),
            ),
            (
                "area_ratio".into(),
                Column::Float(draws.iter().map(|d| d.area_ratio).collect()),
            ),
            (
                "edge_enhancement".into(),
                Column::Float(draws.iter().map(|d| d.edge_enhancement).collect()),
            ),
            (
                "extrinsic".into(),
                Column::Flag(draws.iter().map(|d| d.extrinsic).collect()),
            ),
        ]);
        self.fractions.into()
    }
}

type SampleOutput<T> = (
    T,
    Vec<ReportedParameter>,
    Vec<(Cow<'static, str>, Column)>,
    Option<PopulationOutput>,
);

/// The `t_bd_quantiles` block of a quantile table run (#697): the sketch's
/// realised bounds, and its answer at every reported level it has one for
/// (none when no sample broke down).
fn t_bd_quantiles_of(sketch: &StreamingQuantile) -> TBdQuantilesSummary {
    TBdQuantilesSummary {
        capacity: sketch.capacity(),
        rank_error_bound: sketch.rank_error_bound(),
        quantile_rank_error_bound: sketch.quantile_rank_error_bound(),
        quantiles: T_BD_QUANTILE_LEVELS
            .iter()
            .filter_map(|&p| {
                let t_bd = sketch.quantile(p)?;
                Some(TimeQuantile { p, t_bd })
            })
            .collect(),
    }
}

/// Read the original UTF-8 bytes, resolving the path against its input file.
pub(crate) fn read_export_file(path: &str, base_dir: Option<&Path>) -> Result<String, CliError> {
    read_referenced_file("[radiation] damage_export", "damage export", path, base_dir)
}

/// [`read_export_file`] for the file of the input key `key`.
pub(crate) fn read_referenced_file(
    key: &str,
    what: &str,
    path: &str,
    base_dir: Option<&Path>,
) -> Result<String, CliError> {
    let resolved = match base_dir {
        Some(dir) => dir.join(path),
        None if Path::new(path).is_absolute() => PathBuf::from(path),
        None => {
            return Err(CliError::Invalid(format!(
                "{key} `{path}` is relative and this input has no file \
                 directory to resolve it against: \
                 give an absolute path"
            )))
        }
    };
    std::fs::read_to_string(&resolved)
        .map_err(|e| CliError::Io(format!("{what} {}: {e}", resolved.display())))
}

/// Map the same bytes that identify the source in the report.
fn map_export(
    text: &str,
    path: &str,
    film_top_m: f64,
    lattice: &Lattice,
) -> Result<DamageExportSummary, CliError> {
    let refuse = |e: &dyn std::fmt::Display| {
        CliError::Invalid(format!("[radiation] damage export {path}: {e}"))
    };
    let (dose, provenance) = read_damage_export(text).map_err(|e| refuse(&e))?;
    let layers = film_layer_doses(&dose, film_top_m, lattice).map_err(|e| refuse(&e))?;
    Ok(DamageExportSummary {
        path: path.to_owned(),
        sha256: crate::sha256_hex(text.as_bytes()),
        producer: provenance.producer,
        engine: provenance.engine,
        lindhard_version: provenance.lindhard_version,
        seed: provenance.seed,
        input_sha256: provenance.input_sha256,
        film_top_m,
        dose_gy: layers.iter().map(|l| l.dose_gy).collect(),
        assumptions: DAMAGE_EXPORT_ASSUMPTIONS.to_owned(),
    })
}

/// Construct the exact population passed to the integrator and its optional export record.
fn starting_defects<'a>(
    input: &Input,
    lattice: &Lattice,
    read_export: impl FnOnce(&str) -> Result<Cow<'a, str>, CliError>,
) -> Result<(Option<InitialDefects>, Option<DamageExportSummary>), CliError> {
    if let Some(d) = &input.initial_defects {
        return Ok((Some(d.to_library()?), None));
    }
    let Some(r) = &input.radiation else {
        return Ok((None, None));
    };
    match r.dose_source()? {
        DoseSource::List(doses) => Ok((Some(r.to_library(doses)?), None)),
        DoseSource::Export { path, film_top_m } => {
            let export = map_export(&read_export(path)?, path, film_top_m, lattice)?;
            Ok((Some(r.to_library(&export.dose_gy)?), Some(export)))
        }
    }
}

/// The outcome columns of an `[integrator]` run, after `N_BD`. `v_bd`, the
/// stack voltage at breakdown of each sample, is given for a constant-current
/// stress only, which also adds the `stress_failure` column.
///
/// A sample with no breakdown is censored at the stress end time. An
/// open-ended stress whose rate stays zero (a rest at 0 V, a constant 0 V)
/// ends at `f64::INFINITY`: the sample never breaks down, and the cell is
/// `inf` with `censored = true`, the documented encoding
/// (docs/design/m6-cli.md, Output). A sample stopped by a stress failure did
/// not reach the end time, so its `t_BD` is empty.
fn outcome_columns(
    results: &[SampleResult],
    end: f64,
    has_charge: bool,
    v_bd: Option<Vec<Option<f64>>>,
) -> Vec<(Cow<'static, str>, Column)> {
    let t_bd = results.iter().map(|r| r.t_bd.unwrap_or(end));
    let t_bd = if v_bd.is_some() {
        Column::OptionalFloat(
            t_bd.zip(results)
                .map(|(t, r)| r.stress_failure.is_none().then_some(t))
                .collect(),
        )
    } else {
        Column::Float(t_bd.collect())
    };
    let mut columns: Vec<(Cow<'static, str>, Column)> = vec![("t_BD".into(), t_bd)];
    if has_charge {
        columns.push((
            "Q_BD".into(),
            Column::OptionalFloat(results.iter().map(|r| r.q_bd).collect()),
        ));
    }
    let constant_current = v_bd.is_some();
    if let Some(v) = v_bd {
        columns.push(("V_BD".into(), Column::OptionalFloat(v)));
    }
    columns.push((
        "censored".into(),
        Column::Flag(results.iter().map(|r| r.t_bd.is_none()).collect()),
    ));
    if constant_current {
        columns.push((
            "stress_failure".into(),
            Column::Text(
                results
                    .iter()
                    .map(|r| r.stress_failure.map(constant_current::failure_name))
                    .collect(),
            ),
        ));
    }
    columns
}

/// Runs `[integrator]`.
fn run_integrator(
    (lattice, rule): (Lattice, crate::input::NeighbourRule),
    r: &RateLawSection,
    s: &StressSection,
    i: &IntegratorSection,
    input: &Input,
    initial_defects: Option<&InitialDefects>,
    delivered: Option<f64>,
) -> Result<SampleOutput<IntegratorSummary>, CliError> {
    let initial = input.initial_defects.as_ref();
    let radiation = input.radiation.as_ref();
    let t_ox = lattice.thickness().value();
    let (law, mut reported) = build_law(r, t_ox)?;
    // A constant current borrows the film's stack, so it is built here.
    let film = (s.mode_name() == StressMode::ConstantCurrent)
        .then(|| Film::build(s, lattice, &mut reported))
        .transpose()?;
    let constant_current = film.as_ref().map(Film::stress).transpose()?;
    let mut windows = Vec::new();
    let other;
    let (stress, schedule): (&dyn Stress, _) = match (&film, &constant_current) {
        (Some(film), Some(cc)) => {
            windows = film.windows(cc)?;
            (cc, None)
        }
        _ => {
            let (built, stress_reported, schedule) = build_stress(s, t_ox, delivered)?;
            reported.extend(stress_reported);
            other = built;
            (other.as_ref(), schedule)
        }
    };
    let mut problem = Problem::new(lattice, rule.to_library(), law.as_ref(), stress)
        .map_err(|e| CliError::Run(format!("[integrator]: {e}")))?;
    if let Some(d) = initial_defects {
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
    let end = stress.end_time();
    let volume = lattice.volume();
    let mut columns: Vec<(Cow<'static, str>, Column)> = Vec::new();
    let mut schedule_summary = None;
    let mut t_bd_quantiles = None;
    let mut population = None;
    let mut stress_failures = None;
    let mut truncated_samples = None;
    // What both tables report of the run. `integrator.table` picks what else
    // it keeps: a row per sample, or the quantile sketch and no table (#697).
    let table = i.table_name();
    let (broken_down, time_calibrated, out_of_range): (u64, bool, Vec<OutOfRange>) = match table {
        IntegratorTable::Samples => {
            let mut v_bd = None;
            let results = if let Some(cc) = &constant_current {
                let samples = constant_current::run_samples_with_voltage(
                    rule.to_library(),
                    law.as_ref(),
                    cc,
                    &windows,
                    i,
                    first,
                )?;
                stress_failures = Some(constant_current::failures(&samples.results));
                if samples.truncated_samples > 0 {
                    truncated_samples = Some(samples.truncated_samples);
                }
                v_bd = Some(samples.voltages);
                samples.results
            } else if let Some(p) = &input.population {
                let runner = Population::new(
                    p.spec(),
                    lattice,
                    rule.to_library(),
                    law.as_ref(),
                    stress.drive_at(0.0, &[]),
                    end,
                )?;
                let samples = runner.run(i.seed, first, i.samples)?;
                let fractions = population::failure_fractions(&samples, &p.report_times);
                let (draws, results) = samples.into_iter().map(|s| (s.draw, s.result)).unzip();
                population = Some(PopulationOutput { draws, fractions });
                results
            } else {
                integrator::run(&problem, i.seed, first, i.samples)
                    .map_err(|e| CliError::Run(format!("[integrator]: {e}")))?
            };
            let mut out_of_range: Vec<OutOfRange> = Vec::new();
            OutOfRange::keep_first(
                &mut out_of_range,
                results.iter().flat_map(|r| &r.out_of_range),
            );
            // Area changes the integer lateral size. Thickness variation
            // acts on the field only, so the layer count stays fixed.
            let sample_volume = |index: usize| {
                population.as_ref().map_or(volume, |p| {
                    let n = p.draws[index].lateral_cells.expect("realised sample");
                    Lattice::from_cells(n, n, lattice.layers(), lattice.a0())
                        .expect("the population ran on this lattice")
                        .volume()
                })
            };
            columns = vec![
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
                            .enumerate()
                            .map(|(index, r)| f64::from(r.defects) / sample_volume(index))
                            .collect(),
                    ),
                ),
            ];
            let has_charge = stress.drive_at(0.0, &[]).current_density.is_some();
            columns.extend(outcome_columns(&results, end, has_charge, v_bd));
            schedule_summary = schedule.map(|sched| {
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
            let broken_down = results.iter().filter(|r| r.t_bd.is_some()).count() as u64;
            let time_calibrated = results.iter().all(|r| r.time_calibrated);
            (broken_down, time_calibrated, out_of_range)
        }
        IntegratorTable::Quantiles => {
            // No per-sample table: each sample is folded into the
            // sketch as it comes out of the integrator.
            let run = integrator::run_quantiles(&problem, i.seed, first, i.samples, i.capacity())
                .map_err(|e| CliError::Run(format!("[integrator]: {e}")))?;
            t_bd_quantiles = Some(t_bd_quantiles_of(&run.sketch));
            (run.broken_down, run.time_calibrated, run.out_of_range)
        }
    };
    let (nx, ny, nz) = lattice.dims();
    let summary = IntegratorSummary {
        law: r.law_name().name().to_owned(),
        stress: s.mode_name().name().to_owned(),
        stress_failures,
        mechanism_windows: stack::window_summaries(windows),
        truncated_samples,
        path: population
            .is_none()
            .then(|| path_name(problem.path()).to_owned()),
        seed: i.seed,
        first_sample: first,
        samples: i.samples,
        neighbour_rule: rule.name().to_owned(),
        cells: [nx, ny, nz],
        broken_down,
        time_calibrated,
        out_of_range: out_of_range.iter().map(ToString::to_string).collect(),
        schedule: schedule_summary,
        t_bd_quantiles,
    };
    Ok((summary, reported, columns, population))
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

/// The library form of validated alternatives, borrowing their source text.
fn alternatives(u: Option<&ValueUncertainty>) -> Vec<Alternative<'_>> {
    u.and_then(|u| u.alternatives.as_deref())
        .unwrap_or_default()
        .iter()
        .map(|a| Alternative {
            value: a.value.expect("validated: alternative has a value"),
            citation: a
                .source
                .as_deref()
                .expect("validated: alternative has a source"),
        })
        .collect()
}

/// The library declarations of `[uncertainty]`.
fn declarations(u: &crate::input::UncertaintySection) -> Declarations<'_> {
    let slope = u.extension_slope.as_ref();
    Declarations {
        slope_sigma: slope.and_then(|s| s.sigma),
        slope_alternatives: alternatives(slope),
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

/// One sensitivity row of a propagation.
fn input_row(r: &InputReport) -> UncertainInputSummary {
    UncertainInputSummary {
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
    }
}

fn uncertainty_summary(u: &lt_unc::LowTailUncertainty<'_>) -> UncertaintySummary {
    let bound = |(p, a): (f64, Alternative<'_>)| AlternativeBound {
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
        inputs: u.propagation.inputs.iter().map(input_row).collect(),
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
    execute_with_files(
        input,
        |path| read_export_file(path, input.base_dir.as_deref()).map(Cow::Owned),
        |path| structure::read_structure_file(path, input.base_dir.as_deref()).map(Cow::Owned),
    )
}

/// The sweep driver supplies the files captured with its resolved input.
pub(crate) fn execute_with_files<'a, 'b>(
    input: &Input,
    read_export: impl FnOnce(&str) -> Result<Cow<'a, str>, CliError>,
    read_structure: impl Fn(&str) -> Result<Cow<'b, str>, CliError>,
) -> Result<Report, CliError> {
    // Layers from structure files are filled in first, so everything below
    // sees the input the files stand for.
    let loaded = structure::load(input, read_structure)?;
    let input = loaded.input.as_ref().map_or(input, |i| i);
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
    let mut integrator_summary = None;
    let mut damage_export_summary = None;
    let mut stack_summary = None;
    let mut stack_mc_summary = None;
    let mut gap_summary = None;
    let mut population = None;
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

    // Before the integrator, which runs at the delivered voltage. The ladder
    // stays at this pre-breakdown state for the whole stress.
    let network_summary = input
        .network
        .as_ref()
        .map(|n| run_network(n, &mut parameters))
        .transpose()?;
    let delivered = network_summary
        .as_ref()
        .and_then(|n| n.solve.as_ref())
        .map(|s| s.delivered_voltage);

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
            let (defects, export) = starting_defects(input, &lattice, read_export)?;
            let (summary, reported, cols, pop) =
                run_integrator((lattice, rule), r, s, i, input, defects.as_ref(), delivered)?;
            damage_export_summary = export;
            parameters.extend(reported);
            integrator_summary = Some(summary);
            columns = cols;
            population = pop;
        }
    }

    if let (Some((lattice, rule)), Some(p)) = (lattice, &input.percolation) {
        let first = p.first_sample.unwrap_or(0);
        let results = percolation::run(&lattice, rule.to_library(), p.seed, first, p.samples)
            .map_err(|e| CliError::Run(format!("[percolation]: {e}")))?;
        let count = results.len();
        let defects: Vec<u32> = results.iter().map(|r| r.defects).collect();
        let n_bd: Vec<f64> = results.iter().map(|r| r.n_bd).collect();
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
        columns.push(("N_BD".into(), Column::Float(n_bd)));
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
                let n_bd = columns
                    .iter()
                    .find_map(|(h, c)| match c {
                        Column::Float(v) if h == "N_BD" => Some(v.as_slice()),
                        _ => None,
                    })
                    .expect("validated: [weibull] without samples needs [percolation]");
                let fit = weibull::fit(n_bd, &[])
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
                    let likelihood = weibull::Likelihood::new(samples, &censored)
                        .map_err(|e| CliError::Run(format!("[low_tail]: {e}")))?;
                    let decl = input.uncertainty.as_ref().map(declarations);
                    let (lt, uncertainty) = match decl {
                        Some(decl) => {
                            let u = lt_unc::low_tail_with_uncertainty(
                                &fit,
                                &likelihood,
                                &query,
                                IntervalBasis::Profile,
                                &decl,
                            )
                            .map_err(extension_error)?;
                            let summary = uncertainty_summary(&u);
                            (u.base, summary)
                        }
                        None => {
                            let lt = low_tail::low_tail_from_fit(
                                &fit,
                                &likelihood,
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

    let mixture_summary_out = match &input.mixture {
        // The `[integrator]` columns are in `columns` by now.
        Some(m) => {
            let (summary, table) = mixture::run(m, &columns)?;
            columns.extend(table);
            Some(summary)
        }
        None => None,
    };

    if let (Some(r), Some(m)) = (&input.rate_law, &input.stack_mc) {
        let (summary, reported, cols, pop) =
            run_stack_mc(r, m, input.population.as_ref(), &loaded.stack_mc)?;
        parameters.extend(reported);
        stack_mc_summary = Some(summary);
        columns = cols;
        population = pop;
    }

    if let (Some(r), Some(g)) = (&input.rate_law, &input.gap) {
        let (summary, reported, cols, pop) = run_gap(r, g)?;
        parameters.extend(reported);
        gap_summary = Some(summary);
        columns = cols;
        population = pop;
    }

    if let Some(p) = &input.population {
        // Even an explicitly supplied spread is an assumed model parameter.
        for (key, number) in p.entries() {
            let value = user_parameter(key, number, "1")?;
            parameters.push(ReportedParameter::library(key, &value));
        }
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
        let (summary, reported) = run_stack(st, &loaded.stack_library)?;
        parameters.extend(reported);
        stack_summary = Some(summary);
    }

    let (growth, grown) = if let Some(g) = &input.growth {
        let output = growth::run_growth(g, &mut parameters)?;
        columns = output.samples.columns;
        (Some(output.summary), output.grown)
    } else {
        (None, None)
    };

    let mut recovery_summary = None;
    if let (Some((lattice, rule)), Some(r)) = (lattice, &input.recovery) {
        let (summary, reported, cols) = run_recovery(r, lattice, rule)?;
        parameters.extend(reported);
        recovery_summary = Some(summary);
        columns = cols;
    }

    let mut capacitive_summary = None;
    if let Some(c) = &input.capacitive {
        let (summary, reported, cols) = run_capacitive(c)?;
        parameters.extend(reported);
        capacitive_summary = Some(summary);
        columns = cols;
    }

    let rating = input
        .rating
        .as_ref()
        .map(|r| rating::run(r, &mut parameters))
        .transpose()?;

    let (model_selection, model_selection_table) = input
        .model_selection
        .as_ref()
        .map(model_selection::run)
        .transpose()?
        .unzip();

    let population = population.map(|p| p.append_to(&mut columns));
    Ok(Report {
        summary: Summary {
            frenkel_version: frenkel::version().to_owned(),
            schema_version: input.schema_version,
            parameters,
            percolation: percolation_summary,
            integrator: integrator_summary,
            weibull: weibull_summary_out,
            mixture: mixture_summary_out,
            projection: input.projection.as_ref().map(projection::run).transpose()?,
            model_selection,
            rating,
            low_tail: low_tail_summary_out,
            stack: stack_summary,
            stack_mc: stack_mc_summary,
            gap: gap_summary,
            growth,
            population,
            capacitive: capacitive_summary,
            circuit: circuit_summary,
            closed_loop: closed_loop_summary,
            damage_export: damage_export_summary,
            structure_files: loaded.summaries,
            network: network_summary,
            recovery: recovery_summary,
        },
        samples: SampleTable { columns },
        grown,
        model_selection_table,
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
    crate::threads::run_on(threads, || run_text(text))
}

/// Like [`run_text_threads`] for the text of a file in `base_dir`, against
/// which a relative `radiation.damage_export` is resolved. [`run_text`] and
/// [`run_text_threads`] have no directory and refuse a relative one.
///
/// # Errors
///
/// As [`run_text_threads`].
pub fn run_text_in(
    text: &str,
    base_dir: &Path,
    threads: Option<usize>,
) -> Result<Report, CliError> {
    crate::threads::run_on(threads, || {
        let mut input = Input::parse(text)?;
        input.base_dir = Some(base_dir.to_owned());
        execute(&input)
    })
}

/// Writes the summary, samples, optional grown cells and the
/// `[model_selection]` comparison table into `dir`. A run
/// with no per-sample rows (`[stack]` alone) writes no `samples.csv`.
/// A run without `[model_selection]` removes any previous comparison table.
///
/// # Errors
///
/// [`CliError::Io`] if writing the report or removing the previous table fails.
pub fn write_report(report: &Report, dir: &Path) -> Result<(), CliError> {
    let io = |what: &Path, e: std::io::Error| CliError::Io(format!("{}: {e}", what.display()));
    std::fs::create_dir_all(dir).map_err(|e| io(dir, e))?;
    let summary = dir.join("summary.json");
    std::fs::write(&summary, report.summary_json()).map_err(|e| io(&summary, e))?;
    if !report.samples.columns.is_empty() {
        let samples = dir.join("samples.csv");
        std::fs::write(&samples, report.samples_csv()).map_err(|e| io(&samples, e))?;
    }
    if let Some(table) = &report.grown {
        let grown = dir.join("grown.csv");
        std::fs::write(&grown, table.to_csv()).map_err(|e| io(&grown, e))?;
    }
    let path = dir.join("model_selection.csv");
    if let Some(table) = &report.model_selection_table {
        return std::fs::write(&path, table.to_csv()).map_err(|e| io(&path, e));
    }
    match std::fs::remove_file(&path) {
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => Ok(()),
        result => result.map_err(|e| io(&path, e)),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn uniform_export_seeds_the_same_cells_as_explicit_doses() {
        let input = Input::parse(include_str!("../../../examples/radiation_export.toml")).unwrap();
        let (lattice, _) = build_lattice(input.lattice.as_ref().unwrap()).unwrap();
        let (mapped, _) = starting_defects(&input, &lattice, |_| {
            Ok(Cow::Borrowed(include_str!(
                "../../../examples/radiation_export.csv"
            )))
        })
        .unwrap();
        let mut explicit = input.clone();
        let radiation = explicit.radiation.as_mut().unwrap();
        radiation.damage_export = None;
        radiation.film_top_m = None;
        radiation.dose_gy = Some(vec![10.0; lattice.dims().2 as usize]);
        let (listed, _) = starting_defects(&explicit, &lattice, |_| unreachable!()).unwrap();

        let (mapped, listed) = (mapped.unwrap(), listed.unwrap());
        let run = input.integrator.unwrap();
        let first = run.first_sample.unwrap_or(0);
        let mut total = 0;
        for sample in (first..).take(usize::try_from(run.samples).unwrap()) {
            let cells = mapped.resolve(&lattice, run.seed, sample).unwrap();
            assert_eq!(
                cells,
                listed.resolve(&lattice, run.seed, sample).unwrap(),
                "sample {sample}"
            );
            total += cells.len();
        }
        assert!(total > 0);
    }
}
