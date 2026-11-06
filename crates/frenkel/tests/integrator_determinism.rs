//! Thread-count determinism of the M2 time integrator.
//!
//! 512 samples on a 6 x 6 x 6 lattice must give the same `t_BD` and `Q_BD`
//! bits on 1, 2 and 8 threads (`docs/architecture.md`, "Parallelism model"),
//! on both integration paths, for seeds 0, 1 and `u64::MAX` and for a sample
//! range ending at `u32::MAX`. The geometry and law constants are
//! illustrative and `assumed` (`docs/data-provenance.md`).

use frenkel::integrator::{run, ConstantStress, Path, Problem, SampleResult};
use frenkel::kinetics::hydrogen_release::HydrogenRelease;
use frenkel::kinetics::one_over_e::OneOverE;
use frenkel::kinetics::{Drive, GenerationRate};
use frenkel::lattice::{Lattice, NeighbourRule};
use frenkel::parameter::{Parameter, Source};
use frenkel::testing::assert_f64_bits_identical_across_threads;

const SAMPLES: u64 = 512;
const SEEDS: [u64; 3] = [0, 1, u64::MAX];
const FIRSTS: [u32; 2] = [0, u32::MAX - (SAMPLES as u32 - 1)];

fn lattice(side: u32) -> Lattice {
    let a0 = 1.0e-9;
    let s = f64::from(side) * a0;
    Lattice::from_parameters(
        Parameter::new(a0, "m", Source::Assumed, None),
        Parameter::new(s * s, "m^2", Source::Assumed, None),
        Parameter::new(s, "m", Source::Assumed, None),
    )
    .unwrap()
}

/// Per sample: index, `k` and last defect (exact in `f64`), then `t_BD` and
/// `Q_BD`; `-1` for none.
fn flatten(results: &[SampleResult]) -> Vec<f64> {
    results
        .iter()
        .flat_map(|r| {
            [
                f64::from(r.sample),
                f64::from(r.defects),
                r.last_defect.map_or(-1.0, f64::from),
                r.t_bd.unwrap_or(-1.0),
                r.q_bd.unwrap_or(-1.0),
            ]
        })
        .collect()
}

fn check(problem: &Problem<'_>, seed: u64, first: u32, samples: u64) {
    let values = assert_f64_bits_identical_across_threads(|| {
        flatten(&run(problem, seed, first, samples).unwrap())
    });
    assert_eq!(values.len(), 5 * samples as usize);
    assert!(values.chunks(5).all(|r| r[3] > 0.0 && r[4] > 0.0));
    assert_eq!(values[0], f64::from(first));
    assert_eq!(
        values[values.len() - 5],
        f64::from(first + (samples as u32 - 1))
    );
}

#[test]
fn time_change_path_is_bit_identical_on_1_2_and_8_threads() {
    let law = OneOverE::new(1.0, 1.0e9, 5.0e9);
    let s = ConstantStress(
        Drive::new(300.0)
            .with_field(1.0e9)
            .with_current_density(1.0),
    );
    let lambda = law.rate(&s.0);
    let gamma = move |t: f64| lambda * t;
    let p = Problem::new(lattice(6), NeighbourRule::Face, &law, &s)
        .unwrap()
        .with_cumulative(&gamma);
    assert_eq!(p.path(), Path::TimeChange);
    for seed in SEEDS {
        for first in FIRSTS {
            check(&p, seed, first, SAMPLES);
        }
    }
}

#[test]
fn quadrature_is_bit_identical_too() {
    let law = OneOverE::new(1.0, 1.0e9, 5.0e9);
    let s = ConstantStress(
        Drive::new(300.0)
            .with_field(0.8e9)
            .with_current_density(1.0),
    );
    let p = Problem::new(lattice(4), NeighbourRule::Face, &law, &s).unwrap();
    check(&p, 1, 0, 128);
}

#[test]
fn next_reaction_path_is_bit_identical_on_1_2_and_8_threads() {
    let law = HydrogenRelease::new();
    let s = ConstantStress(
        Drive::new(413.15)
            .with_voltage(2.5)
            .with_current_density(1.0e4),
    );
    let p = Problem::new(lattice(6), NeighbourRule::Face, &law, &s).unwrap();
    assert_eq!(p.path(), Path::NextReaction);
    for seed in SEEDS {
        for first in FIRSTS {
            check(&p, seed, first, SAMPLES);
        }
    }
}

#[test]
fn different_seeds_give_different_runs() {
    let law = OneOverE::new(1.0, 1.0e9, 5.0e9);
    let s = ConstantStress(Drive::new(300.0).with_field(1.0e9));
    let p = Problem::new(lattice(4), NeighbourRule::Face, &law, &s).unwrap();
    let a = flatten(&run(&p, 0, 0, 16).unwrap());
    let b = flatten(&run(&p, 1, 0, 16).unwrap());
    assert_ne!(a, b);
}
