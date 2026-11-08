//! Thread-count determinism of the M1 percolation run.
//!
//! A run of 512 samples on an 8 x 8 x 8 lattice must give the same `k`,
//! the same paths and the same `N_BD` bits on 1, 2 and 8 threads
//! (`docs/architecture.md`, "Parallelism model"). The geometry is
//! illustrative (`a0` = 1 nm, `Source::Assumed`; `docs/data-provenance.md`).

mod common;

use common::lattice;
use frenkel::lattice::NeighbourRule;
use frenkel::percolation::run;
use frenkel::testing::{
    assert_f64_bits_identical_across_threads, assert_identical_across_threads,
    DEFAULT_THREAD_COUNTS,
};

const SAMPLES: u64 = 512;
const SEEDS: [u64; 3] = [0, 1, u64::MAX];
/// Sample index ranges: from 0, and ending at `u32::MAX`.
const FIRSTS: [u32; 2] = [0, u32::MAX - (SAMPLES as u32 - 1)];

/// `(sample, k, last defect, path)` per sample.
type Discrete = Vec<(u32, u32, u32, Vec<u32>)>;

fn discrete(seed: u64, first: u32, rule: NeighbourRule) -> Discrete {
    run(&lattice(8, 8), rule, seed, first, SAMPLES)
        .unwrap()
        .into_iter()
        .map(|r| (r.sample, r.defects, r.last_defect, r.path))
        .collect()
}

fn n_bd(seed: u64, first: u32, rule: NeighbourRule) -> Vec<f64> {
    run(&lattice(8, 8), rule, seed, first, SAMPLES)
        .unwrap()
        .into_iter()
        .map(|r| r.n_bd)
        .collect()
}

#[test]
fn n_bd_k_and_paths_are_bit_identical_on_1_2_and_8_threads() {
    let l = lattice(8, 8);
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

mod detector_paths {
    use super::lattice;
    use frenkel::lattice::NeighbourRule;
    use frenkel::percolation::{
        detector_path, run_sample, run_sample_on, DetectorPath, PREFETCH_MIN_CELLS,
    };
    use frenkel::testing::lattice_with;

    const RULES: [NeighbourRule; 3] = [
        NeighbourRule::Face,
        NeighbourRule::FaceEdge,
        NeighbourRule::FaceEdgeCorner,
    ];

    /// The prefetch path (look-ahead, open-addressing node map) gives the
    /// same `k`, last defect, path and `N_BD` bits as the library path on the
    /// same `(seed, sample)`. The lattices include 1 x 1 x 1 (breaks down at
    /// the first defect, before the look-ahead window fills) and thin and
    /// tall shapes, so both ends of the window and the table's growth are hit.
    #[test]
    fn both_detector_paths_are_identical() {
        let lattices = [
            lattice(1, 1),
            lattice(2, 1),
            lattice(1, 6),
            lattice(3, 2),
            lattice(8, 8),
            lattice(20, 5),
        ];
        for l in lattices {
            for rule in RULES {
                for seed in [0u64, 1, u64::MAX] {
                    for sample in [0u32, 1, 2, 17, u32::MAX] {
                        let a = run_sample_on(&l, rule, seed, sample, DetectorPath::Library);
                        let b = run_sample_on(&l, rule, seed, sample, DetectorPath::Prefetch);
                        assert_eq!(a, b, "{:?} {rule:?} seed {seed} sample {sample}", l.dims());
                        assert_eq!(a.n_bd.to_bits(), b.n_bd.to_bits());
                    }
                }
            }
        }
    }

    /// The gate depends on the cell count alone, on either side of the
    /// crossover, and `run_sample` follows it.
    #[test]
    fn gate_is_a_function_of_the_cell_count() {
        let small = lattice(8, 8);
        assert_eq!(detector_path(&small), DetectorPath::Library);
        // 1000 x 1000 x 4 = 4e6 cells: exactly the crossover.
        let at = lattice_with(1.0e-9, 1000, 4).unwrap();
        assert_eq!(at.cell_count(), PREFETCH_MIN_CELLS);
        assert_eq!(detector_path(&at), DetectorPath::Prefetch);
        let below = lattice_with(1.0e-9, 1000, 3).unwrap();
        assert_eq!(detector_path(&below), DetectorPath::Library);
        assert_eq!(
            run_sample(&small, NeighbourRule::Face, 1, 0),
            run_sample_on(&small, NeighbourRule::Face, 1, 0, DetectorPath::Library)
        );
    }
}
