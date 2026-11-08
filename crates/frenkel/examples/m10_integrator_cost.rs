//! M10 baseline (issue #214): integrator cost per sample and per event.
//!
//! ```text
//! cargo run --release --example m10_integrator_cost -- PATH LATERAL LAYERS SAMPLES
//! ```
//!
//! `PATH` selects the integration path (`frenkel::integrator::Path`) by the
//! problem that picks it, all with the thermochemical E model and
//! illustrative `Source::Assumed` inputs (`docs/data-provenance.md`):
//!
//! | `PATH` | problem | resulting `Path` |
//! |---|---|---|
//! | `timechange` | constant field, no temperature field | `TimeChange` |
//! | `nrm` | field rising with the defect count, no temperature field | `NextReaction` |
//! | `hazards` | constant field, hot-spot temperature field | `PerCellHazards` |
//! | `hazards-fb` | rising field, hot-spot temperature field | `PerCellHazards` |
//! | `hazards-fb-binned` | as `hazards-fb`, with `Problem::with_binned_selection` (#243) | `BinnedHazards` |
//! | `percell-tc` | linear field ramp, hot-spot temperature field | `PerCellTimeChange` |
//!
//! One lattice size per process, one thread, so the peak resident set
//! (`VmHWM` of `/proc/self/status`, Linux only; elsewhere `n/a`, and the
//! report takes it from `/usr/bin/time -l`) is the case's own. It prints
//! one table row: wall clock per sample, defects (events) per sample, time
//! per event, proposals per event (`BinnedHazards` only, from
//! `run_sample_with_proposals`; `n/a` on the other paths), peak memory. The
//! integrator exposes no root-solve counter, so this program does not
//! report one (the report says so). Setting up the temperature field is not
//! timed; it is part of the peak memory.

use std::time::Instant;

use frenkel::constants::BOLTZMANN;
use frenkel::integrator::{run_sample_with_proposals, ConstantStress, Path, Problem, Stress};
use frenkel::kinetics::thermochemical_e::ThermochemicalE;
use frenkel::kinetics::Drive;
use frenkel::lattice::{Lattice, NeighbourRule};
use frenkel::parameter::{Parameter, Source};

const A0: f64 = 0.5e-9;
const T_REF: f64 = 400.0;
const SEED: u64 = 31;

fn assumed(v: f64, unit: &'static str) -> Parameter {
    Parameter::new(v, unit, Source::Assumed, None)
}

fn law() -> ThermochemicalE {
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
struct Rising {
    cells: u32,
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
struct Ramp;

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
fn hot_spot(l: &Lattice) -> Vec<f64> {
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

fn peak_rss_mib() -> Option<f64> {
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

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    if a.len() != 4 {
        eprintln!("usage: PATH LATERAL LAYERS SAMPLES");
        return;
    }
    let kind = a[0].as_str();
    let lateral: u32 = a[1].parse().expect("lateral");
    let layers: u32 = a[2].parse().expect("layers");
    let samples: u32 = a[3].parse().expect("samples");
    let side = f64::from(lateral) * A0;
    let l = match Lattice::from_parameters(
        assumed(A0, "m"),
        assumed(side * side, "m^2"),
        assumed(f64::from(layers) * A0, "m"),
    ) {
        Ok(l) => l,
        Err(e) => {
            println!("{lateral} x {lateral} x {layers}: refused: {e}");
            return;
        }
    };
    let cells = l.cell_count();
    let law = law();
    let constant = ConstantStress(
        Drive::new(T_REF)
            .with_field(6.0e8)
            .with_current_density(1.0),
    );
    let rising = Rising { cells };
    let temps = if kind.starts_with("hazards") || kind == "percell-tc" {
        hot_spot(&l)
    } else {
        Vec::new()
    };
    let stress: &dyn Stress = match kind {
        "timechange" | "hazards" => &constant,
        "nrm" | "hazards-fb" | "hazards-fb-binned" => &rising,
        "percell-tc" => &Ramp,
        other => panic!("unknown PATH {other}"),
    };
    let mut p = Problem::new(l, NeighbourRule::Face, &law, stress).expect("problem");
    if !temps.is_empty() {
        p = p.with_temperatures(&temps).expect("temperatures");
    }
    if kind == "hazards-fb-binned" {
        p = p.with_binned_selection().expect("binned selection");
    }
    let path: Path = p.path();
    let mut secs = Vec::new();
    let (mut events, mut broke, mut proposals) = (0u64, 0u32, None::<u64>);
    for s in 0..samples {
        let t = Instant::now();
        let (r, n) = run_sample_with_proposals(&p, SEED, s);
        secs.push(t.elapsed().as_secs_f64());
        events += u64::from(r.defects);
        broke += u32::from(r.t_bd.is_some());
        if let Some(n) = n {
            proposals = Some(proposals.unwrap_or(0) + n);
        }
    }
    #[allow(clippy::cast_precision_loss)]
    let mean = secs.iter().sum::<f64>() / secs.len() as f64;
    #[allow(clippy::cast_precision_loss)]
    let ev = events as f64 / f64::from(samples);
    let rss = peak_rss_mib().map_or("n/a".to_string(), |m| format!("{m:.0}"));
    #[allow(clippy::cast_precision_loss)]
    let per_event = proposals.map_or("n/a".to_string(), |n| {
        format!("{:.3}", n as f64 / events as f64)
    });
    println!(
        "| {kind} | {path:?} | {cells} | {samples} ({broke} broke down) | {mean:.4} | {ev:.1} | \
         {:.3e} | {per_event} | {rss} |",
        mean / ev
    );
}
