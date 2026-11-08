//! M3 done-when, second clause (issue #210): on a geometry with an edge, the
//! breakdown statistics shift toward the enhanced-field region by the amount
//! the field ratio and the rate law predict.
//!
//! **Observable: the first defect of each sample.** With a static per-cell
//! field map the cells are independent exponential clocks, cell `i` with rate
//! `lambda w_i`, `w_i = (E_i / E_ref)^n`. The first clock to ring is cell `i`
//! with probability `w_i / sum_j w_j` exactly (the minimum of independent
//! exponentials, **\[textbook\]**), whatever the percolation criterion. The
//! last defect is not used: under percolation it is biased toward the cell
//! that completes the path, and no closed form applies.
//!
//! The prediction takes the weights from the map's own cell fields and the
//! law's declared exponent, never from simulator output; the fraction of
//! first defects in a region is compared with `sum_{i in R} w_i / sum_i w_i`
//! at a 95 % Wilson interval. Inputs are `assumed`
//! (`docs/data-provenance.md`, "M3 edge localisation inputs").

use frenkel::dbm_stats::Z_95;
use frenkel::edge_validation::{
    first_defects, observed, predicted, spec, EXPONENT, FLAT_TOL, RUNS, WRONG_EXPONENT_OFFSETS,
};
use frenkel::testing::assert_identical_across_threads;
use frenkel::testing::DEFAULT_THREAD_COUNTS;

#[test]
fn breakdown_shifts_toward_the_enhanced_field_region() {
    let s = spec(true);
    let cells = first_defects(&s).unwrap();
    let obs = observed(&cells);
    let iv = obs.wilson(Z_95).unwrap();
    let want = predicted(&s, EXPONENT).unwrap();
    println!(
        "observed {:?} = {:.4} in [{:.4}, {:.4}], predicted {want:.4}",
        obs,
        obs.estimate().unwrap(),
        iv.lower,
        iv.upper
    );
    assert!(iv.lower <= want && want <= iv.upper);
    // A deliberately wrong exponent is rejected by the same check.
    for off in WRONG_EXPONENT_OFFSETS {
        let wrong = EXPONENT + off;
        let w = predicted(&s, wrong).unwrap();
        println!("wrong exponent {wrong}: predicted {w:.4}");
        assert!(w < iv.lower || w > iv.upper, "exponent {wrong}: {w}");
    }
    // Without the recess the cell-count fraction is exactly one half.
    let flat = predicted(&spec(false), EXPONENT).unwrap();
    println!("flat map predicted {flat:.4}");
    assert!((flat - 0.5).abs() < FLAT_TOL, "{flat}");
}

#[test]
fn a_flat_map_gives_the_cell_count_fraction() {
    let s = spec(false);
    let obs = observed(&first_defects(&s).unwrap());
    let iv = obs.wilson(Z_95).unwrap();
    assert!(iv.lower <= 0.5 && 0.5 <= iv.upper, "{iv:?}");
}

#[test]
fn the_record_set_is_bit_identical_across_thread_counts() {
    let s = spec(true);
    let out =
        assert_identical_across_threads(&DEFAULT_THREAD_COUNTS, || first_defects(&s).unwrap());
    assert_eq!(out.len() as u64, RUNS);
}
