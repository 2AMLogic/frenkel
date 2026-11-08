//! Fixtures shared by the integration tests (`mod common;`).
//!
//! Every geometry here is illustrative test geometry (`a0` = 1 nm,
//! `Source::Assumed`), not material data; see `docs/data-provenance.md`.
//! Each test crate compiles this module on its own and uses a subset.
#![allow(dead_code)]

use frenkel::constants::BOLTZMANN;
use frenkel::integrator::{Event, SampleResult};
use frenkel::kinetics::thermochemical_e::ThermochemicalE;
use frenkel::lattice::Lattice;
use frenkel::parameter::{Parameter, Source};
use frenkel::stress::VoltageRamp;

/// Lattice constant of the test geometry (m).
pub const A0: f64 = 1.0e-9;

/// An `Assumed` parameter.
pub fn p(v: f64, unit: &'static str) -> Parameter {
    Parameter::new(v, unit, Source::Assumed, None)
}

#[allow(unused_imports)] // each test crate uses a subset
pub use frenkel::testing::{rel_err as rel, rel_err_ref as rel_to};

/// The shared thermochemical-E reference law (`Assumed` parameters):
/// `nu0 = 1 1/s`, `E0 = 5e8 V/m`, `T_ref = 400 K`, `dH0 = 2e4 k_B`,
/// Phys. 84, 1513 (1998), see `frenkel::kinetics::thermochemical_e`.
/// Phys. 84, 1513 (1998);/// `frenkel::kinetics::thermochemical_e`).
pub fn thermochemical() -> ThermochemicalE {
    let k = BOLTZMANN.value();
    ThermochemicalE::new(
        p(1.0, "1/s"),
        p(5.0e8, "V/m"),
        p(400.0, "K"),
        p(k * 2.0e4, "J"),
        p(k * 1.0e-6, "C m"),
        p(1.0, "1"),
    )
    .unwrap()
}

/// `lateral x lateral` columns of `layers` cells of side [`A0`].
pub fn lattice(lateral: u32, layers: u32) -> Lattice {
    lattice_with(A0, lateral, layers)
}

/// `lateral x lateral` columns of `layers` cells of side `a0` (m).
pub fn lattice_with(a0: f64, lateral: u32, layers: u32) -> Lattice {
    let side = f64::from(lateral) * a0;
    Lattice::from_parameters(
        p(a0, "m"),
        p(side * side, "m^2"),
        p(f64::from(layers) * a0, "m"),
    )
    .unwrap()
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

/// Per sample: `k`, last defect, `t_BD`, `Q_BD` and `V_BD` (from `ramp`, if
/// given), `-1` for none.
pub fn flatten(rs: &[SampleResult], ramp: Option<&VoltageRamp>) -> Vec<f64> {
    rs.iter()
        .flat_map(|r| {
            [
                f64::from(r.defects),
                r.last_defect.map_or(-1.0, f64::from),
                r.t_bd.unwrap_or(-1.0),
                r.q_bd.unwrap_or(-1.0),
                ramp.and_then(|s| s.breakdown_voltage(r)).unwrap_or(-1.0),
            ]
        })
        .collect()
}
