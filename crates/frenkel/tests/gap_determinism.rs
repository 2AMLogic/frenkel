//! Thread-count determinism of the gap Monte Carlo, with and without a
//! spacing spread: every bit of a sample must agree on 1, 2 and 8 threads
//! (`docs/architecture.md`, "Parallelism model"). Inputs are illustrative and
//! `assumed` (`docs/data-provenance.md`, "gap test inputs").

use frenkel::gap::{run, Gap, GapGeometry};
use frenkel::lattice::NeighbourRule;
use frenkel::stack_validation::{
    power_law, DETERMINISM_SAMPLES as SAMPLES, DETERMINISM_SEEDS as SEEDS, TEMPERATURE, VOLTAGE,
};
use frenkel::testing::{assert_identical_across_threads, DEFAULT_THREAD_COUNTS};

type Rows = Vec<(u32, Option<usize>, Vec<u32>, Vec<u64>)>;

fn rows(seed: u64, first: u32, spread: f64, end: f64) -> Rows {
    let law = power_law();
    let a0 = 1.0e-9;
    let geometry = GapGeometry::lateral(a0, 4.0 * a0, 12.0 * a0, 4.0 * a0, 4, spread).unwrap();
    let gap = Gap::new(
        geometry,
        NeighbourRule::Face,
        &law,
        VOLTAGE,
        TEMPERATURE,
        end,
    )
    .unwrap();
    let bits = |t: Option<f64>| t.map_or(u64::MAX, f64::to_bits);
    run(&gap, seed, first, SAMPLES)
        .unwrap()
        .into_iter()
        .map(|s| {
            let mut b = vec![bits(s.t_bd)];
            b.extend(s.tile_t_bd.iter().map(|&t| bits(t)));
            (s.sample, s.tile, s.spacing_cells, b)
        })
        .collect()
}

#[test]
fn gap_samples_are_bit_identical_on_1_2_and_8_threads() {
    for seed in SEEDS {
        for first in [0, u32::MAX - (SAMPLES as u32 - 1)] {
            for spread in [0.0, 1.0e-9] {
                for end in [f64::INFINITY, 0.25] {
                    let r = assert_identical_across_threads(&DEFAULT_THREAD_COUNTS, || {
                        rows(seed, first, spread, end)
                    });
                    assert_eq!(r.len(), SAMPLES as usize);
                    assert_eq!(r[0].0, first);
                }
            }
        }
    }
}

#[test]
fn spacing_draws_vary_with_a_spread_and_not_without() {
    let flat = rows(1, 0, 0.0, f64::INFINITY);
    assert!(flat.iter().all(|r| r.2.iter().all(|&c| c == 4)));
    let rough = rows(1, 0, 1.0e-9, f64::INFINITY);
    assert!(rough.iter().any(|r| r.2.iter().any(|&c| c != 4)));
    assert_ne!(rough, rows(2, 0, 1.0e-9, f64::INFINITY));
}
