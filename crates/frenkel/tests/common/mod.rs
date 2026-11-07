//! Fixtures shared by the integration tests (`mod common;`).
//!
//! Every geometry here is illustrative test geometry (`a0` = 1 nm,
//! `Source::Assumed`), not material data; see `docs/data-provenance.md`.
//! Each test crate compiles this module on its own and uses a subset.
#![allow(dead_code)]

use frenkel::integrator::SampleResult;
use frenkel::lattice::Lattice;
use frenkel::parameter::{Parameter, Source};
use frenkel::stress::VoltageRamp;

/// Lattice constant of the test geometry (m).
pub const A0: f64 = 1.0e-9;

/// An `Assumed` parameter.
pub fn p(v: f64, unit: &'static str) -> Parameter {
    Parameter::new(v, unit, Source::Assumed, None)
}

/// Symmetric relative difference `|a − b| / max(|a|, |b|)`, `0` when `a == b`.
pub fn rel(a: f64, b: f64) -> f64 {
    if a == b {
        0.0
    } else {
        (a - b).abs() / a.abs().max(b.abs())
    }
}

/// Relative difference to the reference `b` alone: `|a − b| / |b|`.
pub fn rel_to(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs()
}

/// `lateral x lateral` columns of `layers` cells of side [`A0`].
pub fn lattice(lateral: u32, layers: u32) -> Lattice {
    let side = f64::from(lateral) * A0;
    Lattice::from_parameters(
        p(A0, "m"),
        p(side * side, "m^2"),
        p(f64::from(layers) * A0, "m"),
    )
    .unwrap()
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
