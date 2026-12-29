//! `[network]`: the ladder solve and the capacity search of
//! `frenkel::network`. Nothing of the circuit is computed here.

use frenkel::conduction::qpc::QuantumPointContact;
use frenkel::conduction::stack::SeriesCircuit;
use frenkel::network::{Ladder, NetworkError, SamplePosition, Shunt, UniformLine};
use frenkel::parameter::{Parameter, Source};

use super::user_parameter;
use crate::error::CliError;
use crate::input::{NetworkSection, Number, ShuntInput, ShuntLaw, DEFAULT_N_LIMIT};
use crate::output::{NetworkCapacity, NetworkSolve, NetworkSummary, ReportedParameter};

/// The pointer of the computed `network.delivered_voltage` row.
const DELIVERED_REFERENCE: &str =
    "computed: resistor-ladder Kirchhoff solve [textbook], frenkel::network";

fn failed(e: impl std::fmt::Display) -> CliError {
    CliError::Run(format!("[network]: {e}"))
}

/// A network input, reported with `assumed` provenance.
fn assumed(
    reported: &mut Vec<ReportedParameter>,
    key: &str,
    n: Number,
    unit: &'static str,
) -> Result<Parameter, CliError> {
    let p = user_parameter(key, n, unit)?;
    reported.push(ReportedParameter::library(key, &p));
    Ok(p)
}

fn shunt(
    reported: &mut Vec<ReportedParameter>,
    path: &str,
    input: &ShuntInput,
) -> Result<Shunt<'static>, CliError> {
    let law = input.law_at(path)?;
    let mut p = Vec::with_capacity(3);
    for &(key, unit) in law.keys() {
        let n = input.get(key).expect("checked by Input::parse");
        p.push(assumed(reported, &format!("{path}.{key}"), n, unit)?);
    }
    Ok(match law {
        ShuntLaw::Linear => Shunt::Linear(p[0].value()),
        ShuntLaw::Ohmic => Shunt::Ohmic(p[0].value()),
        ShuntLaw::Qpc => Shunt::Qpc(QuantumPointContact::new(p[0], p[1], p[2]).map_err(failed)?),
    })
}

/// Solves `ladder` and reads the currents at the solution.
fn solve(
    ladder: &Ladder<'_>,
    sample: usize,
    v_src: f64,
    leakage: f64,
) -> Result<NetworkSolve, CliError> {
    let s = ladder.solve(v_src).map_err(failed)?;
    let shunt_currents = ladder.shunt_currents(&s).map_err(failed)?;
    let parallel_current = leakage * s.delivered;
    let delivered_fraction = s.delivered / v_src;
    if !(parallel_current.is_finite() && delivered_fraction.is_finite()) {
        return Err(failed(NetworkError::NonFinite));
    }
    Ok(NetworkSolve {
        sample: sample as u64,
        node_voltages: s.voltages,
        delivered_voltage: s.delivered,
        delivered_fraction,
        shunt_currents,
        parallel_current,
    })
}

/// Runs `[network]`.
pub(super) fn run_network(
    n: &NetworkSection,
    reported: &mut Vec<ReportedParameter>,
) -> Result<NetworkSummary, CliError> {
    let v_src = assumed(reported, "network.source_voltage", n.source_voltage, "V")?.value();
    let r_source = assumed(
        reported,
        "network.source_resistance",
        n.source_resistance,
        "ohm",
    )?;
    let r_segment = assumed(
        reported,
        "network.segment_resistance",
        n.segment_resistance,
        "ohm",
    )?;
    let leakage = assumed(
        reported,
        "network.parallel_conductance",
        n.parallel_conductance.unwrap_or_default(),
        "S",
    )?;
    let circuit = SeriesCircuit::new(r_source, leakage).map_err(failed)?;
    let leakage = leakage.value();

    let summary = if let Some(c) = &n.capacity {
        let target = assumed(
            reported,
            "network.capacity.target_fraction",
            c.target_fraction,
            "1",
        )?
        .value();
        let position = c.sample_position()?;
        let n_limit = c.n_limit.unwrap_or(DEFAULT_N_LIMIT);
        let line = UniformLine {
            circuit,
            r_segment,
            sample: shunt(reported, "network.capacity.sample", &c.sample)?,
            spot: shunt(reported, "network.capacity.spot", &c.spot)?,
            position,
            v_src,
        };
        let limit = usize::try_from(n_limit).map_err(failed)?;
        let largest = line.largest_n(target, limit).map_err(failed)?;
        let solved = largest
            .map(|count| {
                let at = match position {
                    SamplePosition::Near => 0,
                    SamplePosition::Far => count,
                };
                solve(&line.ladder(count).map_err(failed)?, at, v_src, leakage)
            })
            .transpose()?;
        NetworkSummary {
            mode: "capacity".to_owned(),
            capacity: Some(NetworkCapacity {
                outcome: if largest.is_some() {
                    "maximum"
                } else {
                    "target_missed_without_spots"
                }
                .to_owned(),
                max_spots: largest.map(|count| count as u64),
                position: match position {
                    SamplePosition::Near => "near",
                    SamplePosition::Far => "far",
                }
                .to_owned(),
                target_fraction: target,
                n_limit,
            }),
            solve: solved,
        }
    } else {
        let inputs = n.shunts.as_deref().expect("checked by Input::parse");
        let sample = n.sample.expect("checked by Input::parse");
        let sample = usize::try_from(sample).map_err(failed)?;
        let shunts = inputs
            .iter()
            .enumerate()
            .map(|(i, s)| shunt(reported, &format!("network.shunts[{i}]"), s))
            .collect::<Result<Vec<_>, _>>()?;
        let ladder = Ladder::new(circuit, r_segment, shunts, sample).map_err(failed)?;
        NetworkSummary {
            mode: "ladder".to_owned(),
            capacity: None,
            solve: Some(solve(&ladder, sample, v_src, leakage)?),
        }
    };

    if let Some(s) = &summary.solve {
        let computed = Parameter::new(
            s.delivered_voltage,
            "V",
            Source::Formula(DELIVERED_REFERENCE),
            None,
        );
        reported.push(ReportedParameter::library(
            "network.delivered_voltage",
            &computed,
        ));
    }
    Ok(summary)
}
