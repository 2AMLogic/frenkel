//! Fixtures shared by the integration tests (`mod common;`).
//!
//! Every geometry here is illustrative test geometry (`a0` = 1 nm,
//! `Source::Assumed`), not material data; see `docs/data-provenance.md`.
//! Each test crate compiles this module on its own and uses a subset.
#![allow(dead_code)]

use frenkel::integrator::{Event, SampleResult};
use frenkel::kinetics::{
    Bounds, Drive, DriveKind, FieldScaling, GenerationRate, NamedParameter, Validity,
};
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

/// `rate = 2 (E / 1e9)^n` per second, declared as a field power law. Assumed
/// constants; a test stub, not a physics model.
pub struct FieldPower {
    pub exponent: f64,
}

impl GenerationRate for FieldPower {
    fn name(&self) -> &'static str {
        "field-power"
    }
    fn drive_kind(&self) -> DriveKind {
        DriveKind::Field
    }
    fn rate(&self, drive: &Drive) -> f64 {
        2.0 * (drive.field.unwrap() / 1.0e9).powf(self.exponent)
    }
    fn is_separable(&self) -> bool {
        true
    }
    fn field_scaling(&self) -> FieldScaling {
        FieldScaling::PowerLaw {
            exponent: self.exponent,
        }
    }
    fn parameters(&self) -> &[NamedParameter] {
        &[]
    }
    fn validity(&self) -> Validity {
        Validity {
            field: Bounds::UNBOUNDED,
            ..Validity::UNBOUNDED
        }
    }
}
