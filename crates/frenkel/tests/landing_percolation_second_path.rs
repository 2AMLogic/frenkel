//! M7 landing statistics for the percolation model and a second growth after
//! a first (issue #368): the weighted draw, the N-conductor detector, the
//! uniform-field limit, the tie and empty edge cases, the second-path
//! construction and thread-count determinism.
//!
//! The generated blocks of `docs/reports/m7-landing-percolation-second-path.md`
//! are compared with the library's output by an `#[ignore]`d test. Every input
//! is test-only and `assumed` (`docs/data-provenance.md`, rows
//! "`percolation_landing` inputs" and "`dbm_second_path` inputs").

use frenkel::dbm::{self, DbmOptions, StopReason, StopSet};
use frenkel::dbm_landing::{
    base_geometry, first_contact, landing_spec, mirrored_geometry, LandingGeometry, Outcome,
    COUNTER, THIRD,
};
use frenkel::dbm_second_path::{self, derived_seed, second_spec};
use frenkel::lattice::{Lattice, NeighbourRule};
use frenkel::parameter::{Parameter, Source};
use frenkel::percolation::WeightedOrder;
use frenkel::percolation_landing::{
    self, lattice_field, run_ensemble, run_sample, weights, FieldModel, Setup,
};
use frenkel::testing::{
    assert_embedded_block, assert_identical_across_threads, DEFAULT_THREAD_COUNTS,
};

const REPORT: &str = include_str!("../../../docs/reports/m7-landing-percolation-second-path.md");
const RUNS: u64 = 2000;

fn a0() -> Parameter {
    Parameter::new(1e-9, "m", Source::Assumed, None)
}

// ---- WeightedOrder -------------------------------------------------------

#[test]
fn weighted_order_is_a_permutation_of_the_positive_weight_cells() {
    let w = [0.5, 0.0, 2.0, 1.0, 0.0, 3.0, 0.25];
    for sample in 0..20 {
        let mut order: Vec<u32> = WeightedOrder::new(11, sample, &w).collect();
        assert_eq!(order.len(), 5);
        order.sort_unstable();
        assert_eq!(order, vec![0, 2, 3, 5, 6]);
    }
}

#[test]
fn weighted_order_is_a_pure_function_of_the_key() {
    let w = [1.0; 12];
    let a: Vec<u32> = WeightedOrder::new(5, 3, &w).collect();
    let b: Vec<u32> = WeightedOrder::new(5, 3, &w).collect();
    let c: Vec<u32> = WeightedOrder::new(5, 4, &w).collect();
    assert_eq!(a, b);
    assert_ne!(a, c, "a different sample draws a different order");
}

#[test]
fn first_draw_follows_the_weights() {
    // Weights 1 : 3 : 0 : 6 -> first-draw probabilities 0.1, 0.3, 0, 0.6.
    let w = [1.0, 3.0, 0.0, 6.0];
    let n = 4000u32;
    let mut hits = [0u32; 4];
    for s in 0..n {
        hits[WeightedOrder::new(21, s, &w).next().unwrap() as usize] += 1;
    }
    assert_eq!(hits[2], 0);
    for (cell, p) in [(0, 0.1), (1, 0.3), (3, 0.6)] {
        let got = f64::from(hits[cell]) / f64::from(n);
        let sd = (p * (1.0 - p) / f64::from(n)).sqrt();
        assert!((got - p).abs() < 5.0 * sd, "cell {cell}: {got} vs {p}");
    }
}

#[test]
fn equal_weights_draw_every_cell_equally() {
    let w = [1.0; 5];
    let n = 5000u32;
    let mut hits = [0u32; 5];
    for s in 0..n {
        hits[WeightedOrder::new(22, s, &w).next().unwrap() as usize] += 1;
    }
    let sd = (0.2f64 * 0.8 / f64::from(n)).sqrt();
    for (cell, &h) in hits.iter().enumerate() {
        let got = f64::from(h) / f64::from(n);
        assert!((got - 0.2).abs() < 5.0 * sd, "cell {cell}: {got}");
    }
}

// ---- edge cases of the outcome ------------------------------------------

/// 3 x 3 x 1: the origin on the left edge, the counter on the right edge, the
/// third on the top edge; the centre cell touches all three.
fn cross() -> (Lattice, Vec<Vec<u32>>) {
    let lattice = Lattice::from_cells(3, 3, 1, a0()).unwrap();
    let at = |x, y| lattice.index(x, y, 0).unwrap();
    let conductors = vec![vec![at(0, 1)], vec![at(2, 1)], vec![at(1, 0)]];
    (lattice, conductors)
}

#[test]
fn a_defect_touching_all_three_is_reported_as_both() {
    let (lattice, conductors) = cross();
    let centre = lattice.index(1, 1, 0).unwrap() as usize;
    let mut w = vec![0.0; 9];
    w[centre] = 1.0;
    let setup = Setup::from_parts(lattice, NeighbourRule::Face, conductors, w);
    let r = run_sample(&setup, 1, 0);
    assert_eq!((r.outcome, r.defects), (Outcome::Both, 1));
}

#[test]
fn no_defect_anywhere_is_neither() {
    let (lattice, conductors) = cross();
    let setup = Setup::from_parts(lattice, NeighbourRule::Face, conductors, vec![0.0; 9]);
    let r = run_sample(&setup, 1, 0);
    assert_eq!((r.outcome, r.defects), (Outcome::Neither, 0));
}

#[test]
fn defects_touching_only_non_origin_conductors_are_not_an_outcome() {
    // Only the cell between the third conductor and the counter electrode has
    // weight: it touches T and C but not O, so there is no chain from O.
    let lattice = Lattice::from_cells(5, 1, 1, a0()).unwrap();
    let at = |x| lattice.index(x, 0, 0).unwrap();
    let conductors = vec![vec![at(0)], vec![at(4)], vec![at(2)]];
    let mut w = vec![0.0; 5];
    w[at(3) as usize] = 1.0;
    let setup = Setup::from_parts(lattice, NeighbourRule::Face, conductors, w);
    let r = run_sample(&setup, 1, 0);
    assert_eq!((r.outcome, r.defects), (Outcome::Neither, 1));
}

#[test]
fn a_chain_is_needed_not_one_touch() {
    // O at 0, T at 4 on a line: cells 1, 2, 3 must all be defective.
    let lattice = Lattice::from_cells(5, 1, 1, a0()).unwrap();
    let at = |x| lattice.index(x, 0, 0).unwrap();
    let conductors = vec![vec![at(0)], vec![], vec![at(4)]];
    let setup = Setup::from_parts(lattice, NeighbourRule::Face, conductors, vec![1.0; 5]);
    let r = run_sample(&setup, 3, 0);
    assert_eq!((r.outcome, r.defects), (Outcome::Third, 3));
}

// ---- the field and the uniform limit ------------------------------------

#[test]
fn the_laplace_field_is_largest_next_to_the_conductors() {
    let g = base_geometry();
    let field = lattice_field(&g).unwrap();
    let spec = landing_spec(&g).unwrap();
    let grid = spec.grid;
    let mid_gap = field[grid.index(30, 4, 0).unwrap()];
    let by_origin = field[grid.index(30, 1, 0).unwrap()];
    assert!(by_origin > mid_gap, "{by_origin} vs {mid_gap}");
    assert!(field.iter().all(|e| e.is_finite() && *e >= 0.0));
}

#[test]
fn weights_are_one_at_eta_zero_and_normalised_otherwise() {
    let f = [0.0, 2.0, 4.0];
    assert_eq!(weights(&f, 0.0), vec![1.0, 1.0, 1.0]);
    assert_eq!(weights(&f, 1.0), vec![0.0, 0.5, 1.0]);
    assert_eq!(weights(&f, 2.0), vec![0.0, 0.25, 1.0]);
}

#[test]
fn a_constant_field_is_the_uniform_model_bit_for_bit() {
    let g = base_geometry();
    let uniform = Setup::new(&g, FieldModel::Uniform).unwrap();
    let eta0 = Setup::new(&g, FieldModel::Laplace { eta: 0.0 }).unwrap();
    assert_eq!(uniform.weights(), eta0.weights());
    assert_eq!(run_ensemble(&uniform, 7, 200), run_ensemble(&eta0, 7, 200));
}

fn symmetric(g: &LandingGeometry, model: FieldModel, seed: u64) {
    let r = run_ensemble(&Setup::new(g, model).unwrap(), seed, RUNS);
    let (t, c) = (
        r.third.successes as f64,
        (r.counter_only.successes + r.both.successes) as f64,
    );
    let n = RUNS as f64;
    let sd = ((t + c) / (n * n)).sqrt();
    assert!(
        ((t - c) / n).abs() < 4.0 * sd,
        "mirrored {model:?}: P(T) = {}, P(C) = {}",
        t / n,
        c / n
    );
}

#[test]
fn uniform_field_in_a_mirrored_geometry_is_symmetric() {
    symmetric(&mirrored_geometry(1.0), FieldModel::Uniform, 368_001);
}

#[test]
fn laplace_field_in_a_mirrored_geometry_is_symmetric() {
    symmetric(
        &mirrored_geometry(1.0),
        FieldModel::Laplace { eta: 1.0 },
        368_002,
    );
}

#[test]
fn a_distant_third_conductor_wins_less_often_in_the_uniform_model() {
    let p = |dx| {
        let g = LandingGeometry {
            dx,
            ..base_geometry()
        };
        run_ensemble(&Setup::new(&g, FieldModel::Uniform).unwrap(), 368_003, RUNS).third
    };
    let (near, far) = (p(4), p(20));
    assert!(
        near.wilson(1.96).unwrap().lower > far.wilson(1.96).unwrap().upper,
        "near {near:?}, far {far:?}"
    );
}

// ---- the second path ----------------------------------------------------

fn small() -> LandingGeometry {
    LandingGeometry {
        nx: 21,
        ny: 7,
        origin_y: 0,
        origin_width: 3,
        dx: 4,
        dy: 1,
        third_width: 3,
        max_steps: 100,
        ..base_geometry()
    }
}

#[test]
fn derived_seeds_differ_from_the_seed_and_from_each_other() {
    assert_ne!(derived_seed(5), 5);
    assert_ne!(derived_seed(5), derived_seed(6));
}

#[test]
fn the_second_spec_seeds_the_origin_with_the_first_path() {
    let g = small();
    let spec = landing_spec(&g).unwrap();
    let options = DbmOptions::default();
    let first = dbm::run_with(&spec, &options, 368_010, 0).unwrap();
    let landed = match first_contact(&first) {
        Outcome::Third => THIRD,
        Outcome::Counter => COUNTER,
        other => panic!("expected a single landing, got {other:?}"),
    };
    let target = if landed == THIRD { COUNTER } else { THIRD };
    let next = second_spec(&spec, &first.grown, target);
    assert_eq!(
        next.conductors[0].cells.len(),
        spec.conductors[0].cells.len() + first.grown.len()
    );
    assert_eq!(next.stop_on, StopSet::Only(vec![target as usize]));
    // The landed conductor is already touched at step 0 and does not stop the run.
    let second = dbm::run_with(&next, &options, derived_seed(368_010), 0).unwrap();
    assert!(second
        .contacts
        .iter()
        .any(|c| c.conductor == landed && c.step == 0));
    assert!(second.grown.iter().all(|c| !first.grown.contains(c)));
    assert!(second.steps > 0 || second.stop == StopReason::Contact);
}

#[test]
fn the_second_path_bookkeeping_is_consistent() {
    let r = dbm_second_path::run_second_path(&small(), None, 368_011, 40).unwrap();
    assert_eq!(
        r.first_third.successes
            + r.first_counter.successes
            + r.first_both.successes
            + r.first_neither.successes,
        40
    );
    assert_eq!(r.after_third.first_runs, r.first_third.successes);
    assert_eq!(r.after_counter.first_runs, r.first_counter.successes);
    assert!(r.after_third.reached.successes <= r.after_third.first_runs);
    assert!(r.after_counter.reached.successes <= r.after_counter.first_runs);
}

#[test]
fn without_a_threshold_the_second_path_always_reaches_the_other_conductor() {
    let r = dbm_second_path::run_second_path(&small(), None, 368_012, 60).unwrap();
    assert_eq!(r.after_third.reached.successes, r.after_third.first_runs);
    assert_eq!(
        r.after_counter.reached.successes,
        r.after_counter.first_runs
    );
    assert!(r.after_third.first_runs + r.after_counter.first_runs > 0);
}

#[test]
fn an_unreachable_threshold_stops_the_first_growth() {
    let r = dbm_second_path::run_second_path(&small(), Some(1e3), 368_013, 20).unwrap();
    assert_eq!(r.first_neither.successes, 20);
    assert_eq!(r.after_third.first_runs + r.after_counter.first_runs, 0);
}

// ---- determinism --------------------------------------------------------

#[test]
fn percolation_landing_is_bit_identical_on_1_2_and_8_threads() {
    assert_identical_across_threads(&DEFAULT_THREAD_COUNTS, || {
        let g = LandingGeometry {
            dx: 8,
            ..base_geometry()
        };
        let setup = Setup::new(&g, FieldModel::Laplace { eta: 1.5 }).unwrap();
        format!("{:?}", run_ensemble(&setup, 368_020, 300))
    });
}

#[test]
fn second_path_is_bit_identical_on_1_2_and_8_threads() {
    assert_identical_across_threads(&DEFAULT_THREAD_COUNTS, || {
        format!(
            "{:?}",
            dbm_second_path::run_second_path(&small(), Some(2.0), 368_021, 24).unwrap()
        )
    });
}

#[test]
#[ignore = "a few minutes on 2 threads in a release build"]
fn embedded_report_blocks_equal_the_library_output() {
    let blocks = percolation_landing::REPORT_BLOCKS
        .iter()
        .map(|n| (*n, percolation_landing::report_block(n).unwrap().unwrap()))
        .chain(
            dbm_second_path::REPORT_BLOCKS
                .iter()
                .map(|n| (*n, dbm_second_path::report_block(n).unwrap().unwrap())),
        );
    for (name, generated) in blocks {
        assert_embedded_block(
            REPORT,
            "m7-",
            "m7_landing_percolation",
            "docs/reports/m7-landing-percolation-second-path.md",
            name,
            &generated,
        );
    }
}
