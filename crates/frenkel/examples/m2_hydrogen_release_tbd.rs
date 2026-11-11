//! Prints the voltage dependence of the breakdown time of the extended
//! hydrogen-release law, the table in
//! `docs/reports/m2-hydrogen-release-high-energy.md`.
//!
//! ```text
//! cargo run --example m2_hydrogen_release_tbd
//! ```
//!
//! For a single film `t_BD ∝ 1/λ` (the rate is the only voltage-dependent
//! factor), so the local exponent is `n(V) = −d ln t_BD / d ln V =
//! d ln λ / d ln V`, from `frenkel::comparison::local_log_slope`. The current
//! density is the anchored `J ∝ V^k` of `frenkel::comparison`, an assumption,
//! not a conduction model. Output is ratios and exponents; no absolute time.

use frenkel::comparison::{drive, local_log_slope};
use frenkel::kinetics::hydrogen_release::HydrogenRelease;
use frenkel::kinetics::GenerationRate;

fn main() {
    let law = HydrogenRelease::new();
    let ln_rate = |v: f64| law.rate(&drive(v)).ln();
    println!("| V (V) | branch | t_BD(V) / t_BD(2 V) | local n = -dln t_BD/dln V |");
    println!("|---|---|---|---|");
    let base = ln_rate(2.0);
    let mut v = 2.0;
    while v <= 7.0 + 1e-9 {
        let n = local_log_slope(&law, v);
        let ratio = (base - ln_rate(v)).exp();
        println!("| {v:.1} | {:?} | {ratio:.3e} | {n:.1} |", law.branch_at(v));
        v += 0.5;
    }
}
