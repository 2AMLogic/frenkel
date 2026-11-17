//! Shared inputs and helpers of the `m10_*` example programs (issue #253).
//!
//! The `m10_*` programs share one set of `Source::Assumed` inputs
//! (`docs/data-provenance.md`); keeping them here stops the cost and memory
//! reports from drifting onto different problems. Each program includes this
//! module with `mod m10_common;` and uses a subset of it.
#![allow(dead_code, unused_imports)]

use frenkel::integrator::Stress;
use frenkel::kinetics::Drive;
use frenkel::parameter::Parameter;

// The fixtures shared with the library validation cases and the thermal
// tests: one copy of each (`frenkel::integrator_validation`).
pub use frenkel::integrator_validation::{hot_spot, thermochemical as law, A0, T_REF};
use frenkel::integrator_validation::{FieldFeedback, FieldRamp};

/// The field rises with the defect count: `E = 6e8 + 0.8e8 n / K` V/m.
pub fn rising(cells: u32) -> FieldFeedback {
    FieldFeedback::new(cells, 6.0e8, 0.8e8)
}

/// A linear field ramp, `E = 6e8 + 1e8 t` V/m: not piecewise constant.
pub fn ramp() -> FieldRamp {
    FieldRamp {
        j: Some(1.0),
        ..FieldRamp::new(6.0e8, 1.0e8)
    }
}

pub const SEED: u64 = 31;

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
