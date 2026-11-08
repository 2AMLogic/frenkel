//! Shared inputs and helpers of the `m10_*` example programs (issue #253).
//!
//! The `m10_*` programs share one set of `Source::Assumed` inputs
//! (`docs/data-provenance.md`); keeping them here stops the cost and memory
//! reports from drifting onto different problems. Each program includes this
//! module with `mod m10_common;` and uses a subset of it.
#![allow(dead_code)]

use frenkel::constants::BOLTZMANN;
use frenkel::integrator::Stress;
use frenkel::kinetics::thermochemical_e::ThermochemicalE;
use frenkel::kinetics::Drive;
use frenkel::lattice::Lattice;
use frenkel::parameter::{Parameter, Source};

pub const A0: f64 = 0.5e-9;
pub const T_REF: f64 = 400.0;
pub const SEED: u64 = 31;

pub fn assumed(v: f64, unit: &'static str) -> Parameter {
    Parameter::new(v, unit, Source::Assumed, None)
}

pub fn law() -> ThermochemicalE {
    let k = BOLTZMANN.value();
    ThermochemicalE::new(
        assumed(1.0, "1/s"),
        assumed(5.0e8, "V/m"),
        assumed(400.0, "K"),
        assumed(k * 2.0e4, "J"),
        assumed(k * 1.0e-6, "C m"),
        assumed(1.0, "1"),
    )
    .expect("law")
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

/// `T = T_REF - 20 + 90 / (1 + r^2)`, `r` the distance from the centre in
/// cells: 380 K to 470 K.
pub fn hot_spot(l: &Lattice) -> Vec<f64> {
    let (nx, ny, nz) = l.dims();
    let centre = |n: u32| f64::from(n - 1) / 2.0;
    (0..l.cell_count())
        .map(|c| {
            let (x, y, z) = l.coords(c);
            let r2 = (f64::from(x) - centre(nx)).powi(2)
                + (f64::from(y) - centre(ny)).powi(2)
                + (f64::from(z) - centre(nz)).powi(2);
            T_REF - 20.0 + 90.0 / (1.0 + r2)
        })
        .collect()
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
