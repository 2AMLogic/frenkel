//! The circuit and growth fixtures shared by `compliance.rs`,
//! `compliance_capacitive.rs`, `compliance_continuation.rs` and
//! `compliance_post_breakdown.rs`, and the `limits` of
//! `m5_published_trends.rs` (`#[path]` modules, not part of
//! `common/mod.rs`). `compliance.rs` keeps its own `heating(r_th)`, which
//! takes the thermal resistance as an argument, and `compliance_thermal.rs`
//! its own growth law.
//!
//! Every input is illustrative (`Source::Assumed`), not material data; the
//! rows "Compliance test inputs", "Capacitive-discharge test inputs (#371)",
//! "Barrier-transient test inputs (#596)" and "Continued-stress test inputs
//! (#345)" of `docs/data-provenance.md`.
#![allow(dead_code)]

use crate::common::p;
use frenkel::constants::ELEMENTARY_CHARGE;
use frenkel::growth::{GrowthLaw, SpotHeating, ValidityLimits};
use frenkel::parameter::unit;
use frenkel::stress::capacitive::{CapacitiveSource, CAPACITANCE_UNIT, INDUCTANCE_UNIT};

pub const Q: f64 = ELEMENTARY_CHARGE.value();
pub const KB: f64 = 1.380_649e-23;
pub const T_OX: f64 = 2e-9;
pub const V0: f64 = 2.0;
pub const G0: f64 = 1e-6;
pub const R_TH: f64 = 2e8;

pub fn source(c: f64, r: f64, l: f64) -> CapacitiveSource {
    CapacitiveSource::new(
        p(c, CAPACITANCE_UNIT),
        p(V0, unit::VOLTAGE),
        p(r, unit::RESISTANCE),
        p(l, INDUCTANCE_UNIT),
        None,
    )
    .unwrap()
}

/// Growth inputs inside the ranges of Palumbo et al. 2014 (`E_a` 0.5 eV,
/// `D(1000 K)` = 1e-17 m^2/s, `f1` = 1, `f2` = 0.5); test inputs only.
pub fn law() -> GrowthLaw {
    let e_a = 0.5 * Q;
    let d0 = 1e-17 * (e_a / (KB * 1000.0)).exp();
    GrowthLaw::new(p(d0, "m^2/s"), p(e_a, "J"), p(1.0, "1"), T_OX).unwrap()
}

pub fn heating() -> SpotHeating {
    SpotHeating::new(300.0, R_TH, p(0.5, "1")).unwrap()
}

/// A heating so weak that temperature plays no part (fixed-spot checks).
pub fn cold() -> SpotHeating {
    SpotHeating::new(300.0, 1e-3, p(0.5, "1")).unwrap()
}

pub fn limits() -> ValidityLimits {
    ValidityLimits::new(1500.0, 1e-3, 1e-9).unwrap()
}
