//! Fixtures shared by the integration tests (`mod common;`).
//!
//! Every geometry here is illustrative test geometry (`a0` = 1 nm,
//! `Source::Assumed`), not material data; see `docs/data-provenance.md`.
//! Each test crate compiles this module on its own and uses a subset.
#![allow(dead_code)]

use frenkel::integrator::{Event, SampleResult};
use frenkel::integrator_validation::TestLaw;
use frenkel::lattice::Lattice;
use frenkel::parameter::{Parameter, Source};
use frenkel::stress::VoltageRamp;

/// Lattice constant of the test geometry (m).
pub const A0: f64 = 1.0e-9;

/// An `Assumed` parameter.
pub fn p(v: f64, unit: &'static str) -> Parameter {
    Parameter::assumed(v, unit)
}

#[allow(unused_imports)] // each test crate uses a subset
pub use frenkel::testing::{rel_err as rel, rel_err_ref as rel_to};

/// `lateral x lateral` columns of `layers` cells of side [`A0`].
pub fn lattice(lateral: u32, layers: u32) -> Lattice {
    lattice_with(A0, lateral, layers)
}

/// `lateral x lateral` columns of `layers` cells of side `a0` (m).
pub fn lattice_with(a0: f64, lateral: u32, layers: u32) -> Lattice {
    frenkel::testing::lattice_with(a0, lateral, layers).unwrap()
}

/// Everything a sample result and its event log carry, as bits.
pub fn result_bits(r: &SampleResult, events: &[Event]) -> Vec<u64> {
    let mut v = vec![
        u64::from(r.sample),
        r.t_bd.map_or(u64::MAX, f64::to_bits),
        r.q_bd.map_or(u64::MAX, f64::to_bits),
        u64::from(r.defects),
        r.last_defect.map_or(u64::MAX, u64::from),
    ];
    v.extend(r.out_of_range.iter().map(|o| o.value.to_bits()));
    v.extend(
        events
            .iter()
            .flat_map(|e| [e.time.to_bits(), u64::from(e.cell)]),
    );
    v
}

/// Per sample: index, `k`, last defect, `t_BD`, `Q_BD` and `V_BD` (from `ramp`, if
/// given), `-1` for none.
pub fn flatten(rs: &[SampleResult], ramp: Option<&VoltageRamp>) -> Vec<f64> {
    rs.iter()
        .flat_map(|r| {
            [
                f64::from(r.sample),
                f64::from(r.defects),
                r.last_defect.map_or(-1.0, f64::from),
                r.t_bd.unwrap_or(-1.0),
                r.q_bd.unwrap_or(-1.0),
                ramp.and_then(|s| s.breakdown_voltage(r)).unwrap_or(-1.0),
            ]
        })
        .collect()
}

/// `rate = 2 (E / 1e9)^n` per second, declared as a field power law. Assumed
/// constants; a test law, not a physics model.
#[must_use]
pub fn field_power(exponent: f64) -> TestLaw {
    TestLaw::power_law(exponent, 1.0e9, 2.0)
}

/// One conduction layer of relative permittivity 3.9: thickness `t` (m),
/// barrier offset `phi_ev` (eV), effective mass `m` (m0), all `Assumed`.
pub fn layer(t: f64, phi_ev: f64, m: f64) -> frenkel::conduction::ConductionLayer {
    frenkel::conduction::ConductionLayer::from_ev(
        frenkel::fields::Layer::new(t, 3.9),
        phi_ev,
        Source::Assumed,
        m,
        Source::Assumed,
    )
    .unwrap()
}

/// The uncharged-stack potential profile of `layers` at bias `v` (V).
pub fn profile(
    layers: &[frenkel::conduction::ConductionLayer],
    v: f64,
) -> frenkel::conduction::PotentialProfile {
    let geo: Vec<frenkel::fields::Layer> = layers
        .iter()
        .map(frenkel::conduction::ConductionLayer::layer)
        .collect();
    let sol = frenkel::fields::solve_stack_uncharged(&geo, v).unwrap();
    frenkel::conduction::PotentialProfile::new(layers, &sol).unwrap()
}

/// Split a table line into trimmed cells. Pipes inside backticks or escaped
/// as `\|` do not split.
pub fn table_cells(line: &str) -> Vec<String> {
    let line = line.trim();
    let inner = line.strip_prefix('|').unwrap_or(line);
    let inner = inner.strip_suffix('|').unwrap_or(inner);
    let mut out = Vec::new();
    let mut cur = String::new();
    let mut in_code = false;
    let mut chars = inner.chars().peekable();
    while let Some(c) = chars.next() {
        match c {
            '\\' if chars.peek() == Some(&'|') => {
                cur.push('|');
                chars.next();
            }
            '`' => {
                in_code = !in_code;
                cur.push(c);
            }
            '|' if !in_code => out.push(std::mem::take(&mut cur).trim().to_string()),
            _ => cur.push(c),
        }
    }
    out.push(cur.trim().to_string());
    out
}
