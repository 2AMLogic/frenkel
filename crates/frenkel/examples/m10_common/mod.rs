//! Shared inputs and helpers of the `m10_*` example programs (issue #253).
//!
//! The `m10_*` programs share one set of `Source::Assumed` inputs
//! (`docs/data-provenance.md`); keeping them here stops the cost and memory
//! reports from drifting onto different problems. Each program includes this
//! module with `mod m10_common;` and uses a subset of it.
#![allow(dead_code, unused_imports)]

use frenkel::integrator::Stress;
use frenkel::kinetics::Drive;
use frenkel::parameter::{Parameter, Source};

// The fixtures shared with the library validation cases and the thermal
// tests: one copy of each (`frenkel::integrator_validation`).
pub use frenkel::integrator_validation::{hot_spot, thermochemical as law, A0, T_REF};

pub const SEED: u64 = 31;

pub fn assumed(v: f64, unit: &'static str) -> Parameter {
    Parameter::new(v, unit, Source::Assumed, None)
}

/// The field rises with the defect count: `E = 6e8 + 0.8e8 n / K` V/m.
pub struct Rising {
    pub cells: u32,
}

impl Stress for Rising {
    fn drive(&self, _t: f64, n: u32) -> Drive {
        Drive::new(T_REF)
            .with_field(6.0e8 + 0.8e8 * f64::from(n) / f64::from(self.cells))
            .with_current_density(1.0)
    }
    fn is_state_dependent(&self) -> bool {
        true
    }
    fn is_piecewise_constant(&self) -> bool {
        true
    }
}

/// A linear field ramp: not piecewise constant.
pub struct Ramp;

impl Stress for Ramp {
    fn drive(&self, t: f64, _: u32) -> Drive {
        Drive::new(T_REF)
            .with_field(6.0e8 + 1.0e8 * t)
            .with_current_density(1.0)
    }
    fn is_piecewise_constant(&self) -> bool {
        false
    }
}

pub fn peak_rss_mib() -> Option<f64> {
    let s = std::fs::read_to_string("/proc/self/status").ok()?;
    let kb: f64 = s
        .lines()
        .find(|l| l.starts_with("VmHWM:"))?
        .split_whitespace()
        .nth(1)?
        .parse()
        .ok()?;
    Some(kb / 1024.0)
}
