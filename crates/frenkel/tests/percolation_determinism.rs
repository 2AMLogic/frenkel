//! Thread-count determinism of the M1 percolation run.
//!
//! A run of 512 samples on an 8 x 8 x 8 lattice must give the same `k`,
//! the same paths and the same `N_BD` bits on 1, 2 and 8 threads
//! (`docs/architecture.md`, "Parallelism model"). The geometry is
//! illustrative (`a0` = 1 nm, `Source::Assumed`; `docs/data-provenance.md`).

use frenkel::lattice::{Lattice, NeighbourRule};
use frenkel::parameter::{Parameter, Source};
use frenkel::percolation::run;
use frenkel::testing::{
    assert_f64_bits_identical_across_threads, assert_identical_across_threads,
    DEFAULT_THREAD_COUNTS,
};

const SAMPLES: u64 = 512;
const SEEDS: [u64; 3] = [0, 1, u64::MAX];
/// Sample index ranges: from 0, and ending at `u32::MAX`.
const FIRSTS: [u32; 2] = [0, u32::MAX - (SAMPLES as u32 - 1)];

fn lattice() -> Lattice {
    Lattice::from_parameters(
        Parameter::new(1.0e-9, "m", Source::Assumed, None),
        Parameter::new(64.0e-18, "m^2", Source::Assumed, None),
        Parameter::new(8.0e-9, "m", Source::Assumed, None),
    )
    .unwrap()
}

/// `(sample, k, last defect, path)` per sample.
type Discrete = Vec<(u32, u32, u32, Vec<u32>)>;

fn discrete(seed: u64, first: u32, rule: NeighbourRule) -> Discrete {
    run(&lattice(), rule, seed, first, SAMPLES)
        .unwrap()
        .into_iter()
        .map(|r| (r.sample, r.defects, r.last_defect, r.path))
        .collect()
}

fn n_bd(seed: u64, first: u32, rule: NeighbourRule) -> Vec<f64> {
    run(&lattice(), rule, seed, first, SAMPLES)
        .unwrap()
        .into_iter()
        .map(|r| r.n_bd)
        .collect()
}

#[test]
fn n_bd_k_and_paths_are_bit_identical_on_1_2_and_8_threads() {
    let l = lattice();
    assert_eq!(l.dims(), (8, 8, 8));
    for seed in SEEDS {
        for first in FIRSTS {
            let rule = NeighbourRule::Face;
            let d = assert_identical_across_threads(&DEFAULT_THREAD_COUNTS, || {
                discrete(seed, first, rule)
            });
            assert_eq!(d.len(), SAMPLES as usize);
            assert_eq!(d[0].0, first);
            let n = assert_f64_bits_identical_across_threads(|| n_bd(seed, first, rule));
            assert_eq!(n.len(), SAMPLES as usize);
            if first != 0 {
                assert_eq!(d.last().unwrap().0, u32::MAX);
            }
        }
    }
}

#[test]
fn other_rules_are_bit_identical_too() {
    for rule in [NeighbourRule::FaceEdge, NeighbourRule::FaceEdgeCorner] {
        assert_identical_across_threads(&DEFAULT_THREAD_COUNTS, || discrete(1, 0, rule));
        assert_f64_bits_identical_across_threads(|| n_bd(1, 0, rule));
    }
}

#[test]
fn different_seeds_give_different_runs() {
    let runs: Vec<Discrete> = SEEDS
        .iter()
        .map(|&s| discrete(s, 0, NeighbourRule::Face))
        .collect();
    assert_ne!(runs[0], runs[1]);
    assert_ne!(runs[1], runs[2]);
    assert_ne!(runs[0], runs[2]);
    // Samples within one run differ too.
    let ks: std::collections::HashSet<u32> = runs[0].iter().map(|r| r.1).collect();
    assert!(ks.len() > 1);
}
