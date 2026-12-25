//! Translate the named TOML conductors to DBM indices and back at the report boundary.

use std::collections::BTreeMap;

use frenkel::compliance::{quantile, DEFAULT_QUANTILES};
use frenkel::dbm::{
    Budget, Channel, Conductor, DbmError, DbmOptions, DbmRecord, DbmSpec, Floating, StopReason,
    StopSet,
};
use frenkel::dbm_stats::{self, Interval, Proportion, StatsError, Z_95};
use frenkel::numerics::stencil::{Settings, StencilError};
use frenkel::parameter::{unit, Parameter};

use super::reported_user;
use crate::input::{GrowthSection, Number};
use crate::output::{
    Bounds, Column, ContactEstimate, GrowthOutcome, GrowthSummary, ReportedParameter, SampleTable,
};
use crate::CliError;

pub(super) struct GrowthOutput {
    pub summary: GrowthSummary,
    pub samples: SampleTable,
    pub grown: Option<SampleTable>,
}

fn build(
    g: &GrowthSection,
    names: &[&str],
    reported: &mut Vec<ReportedParameter>,
) -> Result<(DbmSpec, DbmOptions), CliError> {
    let index = |key: &str, name: &str| {
        names
            .binary_search(&name)
            .map_err(|_| CliError::Invalid(format!("growth.{key}: unknown conductor `{name}`")))
    };
    let origin = index("origin", &g.origin)?;
    let stop_on = match &g.stop_on {
        None => StopSet::AllButOrigin,
        Some(list) => StopSet::Only(
            list.iter()
                .map(|name| index("stop_on", name))
                .collect::<Result<_, _>>()?,
        ),
    };

    let mut parameter =
        |key: &str, n: Number, unit| reported_user(reported, &format!("growth.{key}"), n, unit);
    let grid = g.grid()?;
    parameter("h", g.h, unit::LENGTH)?;
    let mut solver = Settings::default();
    if let Some(t) = g.tolerance {
        solver.tolerance = parameter("tolerance", t, unit::DIMENSIONLESS)?.value();
    }

    let mut conductors = Vec::new();
    let mut floating: Option<Floating> = None;
    // Refuse an overlap as we expand it. Even malformed inputs can then
    // allocate at most one conductor cell per grid cell.
    let mut owner = vec![None; grid.cell_count()];
    for (i, (name, c)) in g.conductors.iter().enumerate() {
        let key = format!("conductors.{name}");
        let voltage = if let Some(v) = c.voltage {
            parameter(&format!("{key}.voltage"), v, unit::VOLTAGE)?
        } else {
            if let Some(f) = floating {
                return Err(CliError::Invalid(format!(
                    "growth.{key}.charge and growth.conductors.{}.charge: only one conductor can float",
                    names[f.conductor]
                )));
            }
            floating = Some(Floating {
                conductor: i,
                charge: parameter(
                    &format!("{key}.charge"),
                    c.charge.expect("validated charge"),
                    unit::CHARGE,
                )?,
            });
            // DBM ignores this slot and solves for the floating potential.
            Parameter::assumed(0.0, unit::VOLTAGE)
        };
        let mut cells = Vec::new();
        for z in c.min[2]..c.max[2] {
            for y in c.min[1]..c.max[1] {
                for x in c.min[0]..c.max[0] {
                    let cell = grid.index(x, y, z).expect("validated box");
                    if let Some(first) = owner[cell].replace(i) {
                        return Err(CliError::Invalid(format!(
                            "growth.conductors.{} and growth.{key} overlap at cell {cell}",
                            names[first]
                        )));
                    }
                    cells.push(cell as u32);
                }
            }
        }
        conductors.push(Conductor { cells, voltage });
    }
    let spec = DbmSpec {
        grid,
        conductors,
        origin,
        eta: parameter("eta", g.eta, unit::DIMENSIONLESS)?,
        threshold: g
            .threshold
            .map(|n| parameter("threshold", n, unit::FIELD))
            .transpose()?,
        max_steps: g.max_steps,
        stop_on,
        solver,
    };
    let options = DbmOptions {
        channel: match &g.channel {
            None => Channel::Ideal,
            Some(c) => Channel::Finite {
                channel: parameter(
                    "channel.conductivity",
                    c.conductivity,
                    unit::ELECTRICAL_CONDUCTIVITY,
                )?,
                dielectric: parameter(
                    "channel.dielectric_conductivity",
                    c.dielectric_conductivity,
                    unit::ELECTRICAL_CONDUCTIVITY,
                )?,
            },
        },
        budget: Budget {
            charge: g
                .charge_budget
                .map(|n| parameter("charge_budget", n, unit::CHARGE))
                .transpose()?,
            energy: g
                .energy_budget
                .map(|n| parameter("energy_budget", n, unit::ENERGY))
                .transpose()?,
        },
        permittivity: g
            .permittivity
            .map(|n| parameter("permittivity", n, unit::PERMITTIVITY))
            .transpose()?,
        floating,
    };
    Ok((spec, options))
}

/// Keep the library's numerical diagnostics while identifying the TOML keys.
/// Index-bearing errors reachable from a valid box need the name instead.
fn refusal(e: StatsError, names: &[&str], options: &DbmOptions) -> CliError {
    use DbmError as E;
    let StatsError::Run { sample, error } = e else {
        return CliError::Run(format!("growth.samples, growth.first_sample: {e}"));
    };
    let floating = || {
        let f = options.floating.expect("floating conductor error");
        format!("growth.conductors.{}.charge", names[f.conductor])
    };
    let channel = "growth.channel.conductivity, growth.channel.dielectric_conductivity";
    let budget = match options.budget {
        Budget {
            charge: Some(_),
            energy: None,
        } => "growth.charge_budget",
        Budget {
            charge: None,
            energy: Some(_),
        } => "growth.energy_budget",
        _ => "growth.charge_budget, growth.energy_budget",
    };
    let key = match error {
        E::InvalidStopConductor { conductor } => {
            return CliError::Invalid(format!(
                "growth.stop_on cannot include the origin `{}`",
                names[conductor]
            ))
        }
        E::InvalidFloatingConductor { .. } => {
            return CliError::Invalid(format!("{}: growth.origin cannot float", floating()))
        }
        E::InvalidEta(_) => "growth.eta".into(),
        E::NegativeThreshold(_) => "growth.threshold".into(),
        E::ZeroMaxSteps => "growth.max_steps".into(),
        E::InvalidConductivity(_) => match options.channel {
            Channel::Finite { channel, .. } if channel.value() <= 0.0 => {
                "growth.channel.conductivity".into()
            }
            _ => "growth.channel.dielectric_conductivity".into(),
        },
        E::ConductivityRatioOutOfRange(_) | E::ConductivityRatioAboveCeiling(_) => channel.into(),
        E::RatioToleranceProductAboveCeiling { .. } => format!("{channel}, growth.tolerance"),
        E::NonPositivePermittivity(_) => "growth.permittivity".into(),
        E::NonPositiveBudget(_) if options.budget.charge.is_some_and(|q| q.value() <= 0.0) => {
            "growth.charge_budget".into()
        }
        E::NonPositiveBudget(_) => "growth.energy_budget".into(),
        E::BudgetNeedsIdealPath => format!("{budget}, growth.channel"),
        E::BudgetNeedsPermittivity => format!("{budget}, growth.permittivity"),
        E::PermittivityNeedsIdealPath => "growth.permittivity, growth.channel".into(),
        E::FloatingNeedsIdealPath => format!("{}, growth.channel", floating()),
        E::FloatingChargeNeedsPermittivity => format!("{}, growth.permittivity", floating()),
        E::NonFiniteFloatingCharge(_) | E::Stencil(StencilError::InvalidFloating) => floating(),
        E::Stencil(_) => "growth.tolerance, growth.conductors".into(),
        // The CLI constructs the units, cell indices and non-overlapping
        // conductors itself and never calls candidate_fields.
        E::GridTooLarge { .. }
        | E::EmptyConductor { .. }
        | E::CellOutsideGrid { .. }
        | E::OverlappingConductors { .. }
        | E::OriginNotConductor { .. }
        | E::WrongUnit(_)
        | E::InvalidGrownSet { .. } => "[growth]".into(),
    };
    CliError::Run(format!("{key}: sample {sample}: {error}"))
}

fn estimate(p: Proportion, interval: Interval) -> ContactEstimate {
    ContactEstimate {
        count: p.successes,
        probability: p.estimate().expect("positive sample count"),
        interval_95: Bounds {
            lower: interval.lower,
            upper: interval.upper,
        },
    }
}

fn stop_name(reason: StopReason) -> &'static str {
    match reason {
        StopReason::Contact => "contact",
        StopReason::StepLimit => "step_limit",
        StopReason::NoCandidate => "no_candidate",
        StopReason::ChargeBudget => "charge_budget",
        StopReason::EnergyBudget => "energy_budget",
    }
}

fn grown_table(records: &[DbmRecord], first: u32) -> SampleTable {
    let mut samples = Vec::new();
    let mut steps = Vec::new();
    let mut cells = Vec::new();
    for (i, r) in records.iter().enumerate() {
        samples.extend(std::iter::repeat_n(first + i as u32, r.grown.len()));
        steps.extend(1..=r.steps);
        cells.extend_from_slice(&r.grown);
    }
    SampleTable {
        columns: vec![
            ("sample".into(), Column::Index(samples)),
            ("step".into(), Column::Count(steps)),
            ("cell".into(), Column::Index(cells)),
        ],
    }
}

pub(super) fn run_growth(
    g: &GrowthSection,
    reported: &mut Vec<ReportedParameter>,
) -> Result<GrowthOutput, CliError> {
    let names: Vec<_> = g.conductors.keys().map(String::as_str).collect();
    let (spec, options) = build(g, &names, reported)?;
    let records = dbm_stats::run_ensemble_with(&spec, &options, g.seed, g.first_sample, g.samples)
        .map_err(|e| refusal(e, &names, &options))?;
    let stats =
        dbm_stats::contact_statistics(&records).map_err(|e| refusal(e, &names, &options))?;
    let outcomes = stats
        .outcomes
        .iter()
        .map(|o| GrowthOutcome {
            conductors: o
                .conductors
                .iter()
                .map(|&i| names[i as usize].to_owned())
                .collect(),
            estimate: estimate(o.proportion, o.interval),
        })
        .collect();
    let touched = names
        .iter()
        .enumerate()
        .filter(|(i, _)| *i != spec.origin)
        .map(|(i, &name)| {
            let p = dbm_stats::touched(&records, i as u32);
            let interval = p.wilson(Z_95).expect("positive sample count");
            (name.to_owned(), estimate(p, interval))
        })
        .collect();

    use StopReason::*;
    let mut stop_reasons: BTreeMap<_, _> =
        [Contact, StepLimit, NoCandidate, ChargeBudget, EnergyBudget]
            .into_iter()
            .map(|r| (stop_name(r), 0))
            .collect();
    let mut stops = Vec::new();
    let mut contacts = Vec::new();
    let mut contact_steps = Vec::new();
    let mut resistances = Vec::new();
    for record in &records {
        let stop = stop_name(record.stop);
        *stop_reasons.entry(stop).or_default() += 1;
        stops.push(Some(stop.to_owned()));
        // DBM orders by (step, index) and aligns finite resistances to contacts.
        let first = record.contacts.first();
        contacts.push(first.map(|c| names[c.conductor as usize].to_owned()));
        contact_steps.push(first.map(|c| c.step as usize));
        resistances.push(record.path_resistance.first().map(|&(_, r)| r));
    }
    let mut steps: Vec<_> = records.iter().map(|r| f64::from(r.steps)).collect();
    steps.sort_by(f64::total_cmp);
    let step_quantiles = ["p05", "p50", "p95"]
        .into_iter()
        .zip(DEFAULT_QUANTILES)
        .map(|(key, p)| (key, quantile(&steps, p).expect("nonempty ensemble")))
        .collect();
    let summary = GrowthSummary {
        seed: g.seed,
        first_sample: g.first_sample,
        samples: g.samples,
        cells: [g.nx, g.ny, g.nz],
        origin: g.origin.clone(),
        outcomes,
        touched,
        stop_reasons,
        step_quantiles,
    };
    let indices = (0..records.len())
        .map(|i| g.first_sample + i as u32)
        .collect();
    let samples = SampleTable {
        columns: vec![
            ("sample".into(), Column::Index(indices)),
            ("stop_reason".into(), Column::Text(stops)),
            (
                "steps".into(),
                Column::Count(records.iter().map(|r| r.steps).collect()),
            ),
            ("first_contact".into(), Column::Text(contacts)),
            (
                "first_contact_step".into(),
                Column::OptionalIndex(contact_steps),
            ),
            ("path_resistance".into(), Column::OptionalFloat(resistances)),
        ],
    };
    let grown = (g.save_paths > 0).then(|| grown_table(&records[..g.save_paths], g.first_sample));
    Ok(GrowthOutput {
        summary,
        samples,
        grown,
    })
}
