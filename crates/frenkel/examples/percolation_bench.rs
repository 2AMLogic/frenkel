//! Throughput of the M1 percolation run, in samples per second.
//!
//! ```text
//! cargo run --release --example percolation_bench -- [threads]
//! ```
//!
//! Runs on a rayon pool of `threads` threads (default 2). The lattices are
//! illustrative (`a0` = 1 nm, `Source::Assumed`; `docs/data-provenance.md`).
//! The figures quoted in `crates/frenkel/src/percolation.rs` come from this
//! program.

use std::time::Instant;

use frenkel::lattice::{Lattice, NeighbourRule};
use frenkel::parameter::{Parameter, Source};
use frenkel::percolation::run;
use frenkel::testing::on_threads;

fn lattice(lateral: u32, layers: u32) -> Lattice {
    let a0 = 1.0e-9;
    let side = f64::from(lateral) * a0;
    Lattice::from_parameters(
        Parameter::new(a0, "m", Source::Assumed, None),
        Parameter::new(side * side, "m^2", Source::Assumed, None),
        Parameter::new(f64::from(layers) * a0, "m", Source::Assumed, None),
    )
    .expect("valid lattice")
}

fn main() {
    let threads: usize = std::env::args()
        .nth(1)
        .map_or(2, |s| s.parse().expect("thread count"));
    for (lateral, layers, samples) in [(16, 5, 20_000u64), (100, 10, 1_000)] {
        let l = lattice(lateral, layers);
        for rule in NeighbourRule::ALL {
            let start = Instant::now();
            let results = on_threads(threads, || run(&l, rule, 1, 0, samples).expect("run"));
            let secs = start.elapsed().as_secs_f64();
            #[allow(clippy::cast_precision_loss)]
            let mean_k =
                results.iter().map(|r| f64::from(r.defects)).sum::<f64>() / results.len() as f64;
            #[allow(clippy::cast_precision_loss)]
            let rate = samples as f64 / secs;
            println!(
                "{lateral} x {lateral} x {layers}, {rule:?}, {threads} threads: \
                 {rate:.3e} samples/s, mean k = {mean_k:.1}"
            );
        }
    }
}
