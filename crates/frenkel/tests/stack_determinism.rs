//! Thread-count determinism of the two-layer stack Monte Carlo: `t_BD`, the
//! first layer to break down and each layer's `t_BD` must have the same bits
//! on 1, 2 and 8 threads (`docs/architecture.md`, "Parallelism model").
//! Geometry, field law and voltage are illustrative and `assumed`
//! (`docs/data-provenance.md`, "stack test inputs").

mod common;
#[path = "common/interlayer.rs"]
mod interlayer;

use common::lattice;
use frenkel::lattice::NeighbourRule;
use frenkel::stack::{run, run_problems, Stack, StackLayer};
use frenkel::stack_validation::{
    power_law, DETERMINISM_SAMPLES as SAMPLES, DETERMINISM_SEEDS as SEEDS,
};
use frenkel::testing::{
    assert_f64_bits_identical_across_threads, assert_identical_across_threads,
    DEFAULT_THREAD_COUNTS,
};

/// `(sample, layer, t_BD bits, per-layer t_BD bits)` per sample, `u64::MAX`
/// standing for none.
type Rows = Vec<(u32, Option<usize>, u64, Vec<u64>)>;

fn rows(seed: u64, first: u32, end: f64) -> Rows {
    let law = power_law();
    let layers = [
        StackLayer {
            lattice: lattice(6, 1),
            eps_r: 8.0,
        },
        StackLayer {
            lattice: lattice(6, 4),
            eps_r: 4.0,
        },
    ];
    let stack = Stack::new(&layers, NeighbourRule::Face, &[&law, &law], 5.0, 300.0, end).unwrap();
    let bits = |t: Option<f64>| t.map_or(u64::MAX, f64::to_bits);
    run(&stack, seed, first, SAMPLES)
        .unwrap()
        .into_iter()
        .map(|s| {
            (
                s.sample,
                s.layer,
                bits(s.t_bd),
                s.layer_results.iter().map(|r| bits(r.t_bd)).collect(),
            )
        })
        .collect()
}

fn t_bd(seed: u64, first: u32) -> Vec<f64> {
    rows(seed, first, f64::INFINITY)
        .into_iter()
        .map(|r| f64::from_bits(r.2))
        .collect()
}

#[test]
fn stack_samples_are_bit_identical_on_1_2_and_8_threads() {
    for seed in SEEDS {
        for first in [0, u32::MAX - (SAMPLES as u32 - 1)] {
            for end in [f64::INFINITY, 0.25] {
                let r = assert_identical_across_threads(&DEFAULT_THREAD_COUNTS, || {
                    rows(seed, first, end)
                });
                assert_eq!(r.len(), SAMPLES as usize);
                assert_eq!(r[0].0, first);
            }
            let t = assert_f64_bits_identical_across_threads(|| t_bd(seed, first));
            assert_eq!(t.len(), SAMPLES as usize);
        }
    }
}

#[test]
fn different_seeds_give_different_runs() {
    let a = rows(0, 0, f64::INFINITY);
    assert_ne!(a, rows(1, 0, f64::INFINITY));
    assert_ne!(a, rows(u64::MAX, 0, f64::INFINITY));
}

/// `(sample, layer, t_BD bits)` of the interlayer sweep's bilayer with the
/// thin layer's relative permittivity `eps_0`, `u64::MAX` standing for none.
fn interlayer_rows(eps_0: f64, seed: u64, end: f64) -> Vec<(u32, Option<usize>, u64)> {
    let law = interlayer::power_law();
    let s = interlayer::stack(&law, eps_0, interlayer::THICK_CELLS, end);
    run(&s, seed, 0, SAMPLES)
        .unwrap()
        .into_iter()
        .map(|r| (r.sample, r.layer, r.t_bd.map_or(u64::MAX, f64::to_bits)))
        .collect()
}

#[test]
fn interlayer_sweep_samples_are_bit_identical_on_1_2_and_8_threads() {
    for eps_0 in [32.0, 16.0, 9.0] {
        for seed in SEEDS {
            for end in [f64::INFINITY, 0.25] {
                let r = assert_identical_across_threads(&DEFAULT_THREAD_COUNTS, || {
                    interlayer_rows(eps_0, seed, end)
                });
                assert_eq!(r.len(), SAMPLES as usize);
            }
        }
    }
}

#[test]
fn run_problems_samples_are_bit_identical_on_1_2_and_8_threads() {
    let law = power_law();
    let layers = [
        StackLayer {
            lattice: lattice(6, 1),
            eps_r: 8.0,
        },
        StackLayer {
            lattice: lattice(6, 4),
            eps_r: 4.0,
        },
    ];
    let bits = |t: Option<f64>| t.map_or(u64::MAX, f64::to_bits);
    for seed in SEEDS {
        for first in [0, u32::MAX - (SAMPLES as u32 - 1)] {
            for end in [f64::INFINITY, 0.25] {
                let stack =
                    Stack::new(&layers, NeighbourRule::Face, &[&law, &law], 5.0, 300.0, end)
                        .unwrap();
                let problems = stack.problems().unwrap();
                let r = assert_identical_across_threads(&DEFAULT_THREAD_COUNTS, || {
                    run_problems(&problems, seed, first, SAMPLES)
                        .unwrap()
                        .into_iter()
                        .map(|s| {
                            (
                                s.sample,
                                s.layer,
                                bits(s.t_bd),
                                s.layer_results.iter().map(|lr| bits(lr.t_bd)).collect(),
                            )
                        })
                        .collect::<Rows>()
                });
                assert_eq!(r, rows(seed, first, end));
            }
        }
    }
}
