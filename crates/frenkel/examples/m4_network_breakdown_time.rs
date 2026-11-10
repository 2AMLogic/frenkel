//! Breakdown time of a power-law film against the number `N` of shunts on its
//! supply line, and the largest `N` for a target delivered fraction.
//!
//! ```text
//! cargo run --release --example m4_network_breakdown_time
//! ```
//!
//! A stressed film shares a driven line with `N` broken spots. The line
//! delivers `V = f V_src` to the film (`frenkel::network`), and the integrator
//! then runs the film at that constant voltage with the rate law
//! `rate = lambda (V / 1 V)^p`, for which `t_BD ∝ V^-p` (a power-law
//! acceleration). Every input is `assumed` (`docs/data-provenance.md`, row
//! "network worked-example inputs"): the numbers show the mechanism and are not
//! material data. The output is the same on any thread count.

use frenkel::conduction::stack::SeriesCircuit;
use frenkel::integrator::{run, ConstantStress, Problem};
use frenkel::kinetics::{Drive, DriveKind, GenerationRate, NamedParameter, Validity};
use frenkel::lattice::NeighbourRule;
use frenkel::network::{SamplePosition, Shunt, UniformLine};
use frenkel::parameter::{Parameter, Source};

/// Source voltage (V), `assumed`.
const V_SRC: f64 = 5.0;
/// Source resistance (ohm), `assumed`.
const R_SOURCE: f64 = 100.0;
/// Line resistance between adjacent shunts (ohm), `assumed`.
const R_SEGMENT: f64 = 5.0;
/// Resistance of one broken spot (ohm), `assumed`.
const R_SPOT: f64 = 1.0e4;
/// Voltage exponent `p` of the film, `assumed`.
const EXPONENT: f64 = 20.0;
/// Rate at 1 V (1/s), `assumed`.
const LAMBDA: f64 = 1.0e-4;
/// Samples per row, `assumed`.
const SAMPLES: u64 = 4000;
/// Seed, `assumed`.
const SEED: u64 = 346;

struct PowerOfVoltage {
    params: [NamedParameter; 1],
}

impl GenerationRate for PowerOfVoltage {
    fn name(&self) -> &'static str {
        "power-of-voltage"
    }
    fn drive_kind(&self) -> DriveKind {
        DriveKind::Voltage
    }
    fn rate(&self, drive: &Drive) -> f64 {
        LAMBDA * drive.voltage.unwrap().powf(EXPONENT)
    }
    fn is_separable(&self) -> bool {
        true
    }
    fn parameters(&self) -> &[NamedParameter] {
        &self.params
    }
    fn validity(&self) -> Validity {
        Validity::UNBOUNDED
    }
}

fn assumed(v: f64, unit: &'static str) -> Parameter {
    Parameter::new(v, unit, Source::Assumed, None)
}

fn line(r_segment: f64, r_spot: f64) -> UniformLine<'static> {
    UniformLine {
        circuit: SeriesCircuit::new(assumed(R_SOURCE, "ohm"), assumed(0.0, "S")).unwrap(),
        r_segment: assumed(r_segment, "ohm"),
        sample: Shunt::Open,
        spot: Shunt::Ohmic(r_spot),
        position: SamplePosition::Far,
        v_src: V_SRC,
    }
}

fn main() {
    let law = PowerOfVoltage {
        params: [NamedParameter {
            name: "lambda_ref",
            parameter: assumed(LAMBDA, "1/s"),
        }],
    };
    let lat = frenkel::testing::lattice_with(1.0e-9, 6, 1).unwrap();
    let cells = f64::from(lat.cell_count());
    let l = line(R_SEGMENT, R_SPOT);
    println!("| N | delivered fraction | V (V) | mean t_BD (s) | t_BD / t_BD(N=0) | f^-p |");
    println!("|---|---|---|---|---|---|");
    let mut t0 = None;
    for n in [0usize, 1, 2, 4, 8, 16, 32] {
        let f = l.delivered_fraction(n).unwrap();
        let v = f * V_SRC;
        let stress = ConstantStress(Drive::new(300.0).with_voltage(v));
        let problem = Problem::new(lat, NeighbourRule::Face, &law, &stress).unwrap();
        let t = run(&problem, SEED, 0, SAMPLES)
            .unwrap()
            .iter()
            .map(|r| r.t_bd.unwrap())
            .sum::<f64>()
            / SAMPLES as f64;
        let base = *t0.get_or_insert(t);
        println!(
            "| {n} | {f:.6} | {v:.4} | {t:.4e} | {:.3} | {:.3} |",
            t / base,
            f.powf(-EXPONENT)
        );
    }
    println!(
        "\nOne cell would give t_BD = 1/(lambda V^p); {cells} cells give 1/({cells} lambda V^p)."
    );

    println!("\nLargest N with delivered fraction >= 0.9:\n");
    println!("| R_spot (ohm) \\ r_segment (ohm) | 0 | 1 | 5 | 20 |");
    println!("|---|---|---|---|---|");
    for r_spot in [1.0e3, 1.0e4, 1.0e5] {
        let cols: Vec<String> = [0.0, 1.0, 5.0, 20.0]
            .iter()
            .map(|&r| match line(r, r_spot).largest_n(0.9, 1_000_000) {
                Ok(Some(n)) => n.to_string(),
                Ok(None) => "none".to_string(),
                Err(e) => format!("{e}"),
            })
            .collect();
        println!("| {r_spot:.0e} | {} |", cols.join(" | "));
    }
}
