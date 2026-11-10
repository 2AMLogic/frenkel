//! Parameter uncertainty of the low-tail result (milestone M11, issue #404):
//! no declarations leave the result bit-identical; the combined interval
//! contains the sampling interval and spans the range of the two published
//! slope lines on the worked case; an input without a stated uncertainty is
//! named; the coverage of the combined interval holds 95 ± 2 % on cells with at
//! least 30 failures; the result is bit-identical on 1, 2 and 8 threads.
//!
//! The 1000-replicate study takes minutes, so the test that compares the
//! embedded `summary` and `table` blocks with it is `#[ignore]`d; run it with
//! `cargo test --release --test low_tail_uncertainty -- --ignored`. The CI-sized
//! check runs [`CI_REPLICATES`] replicates on the 100-failure cells.
//!
//! Regenerate a stale block with
//! `cargo run --release --example m11_parameter_coverage -- <block>`.

use std::sync::OnceLock;

use frenkel::stats::low_tail::{low_tail, IntervalBasis, Query};
use frenkel::stats::low_tail_uncertainty::{
    cells, low_tail_uncertainty, published_slope_alternatives, render_summary, render_table,
    render_worked, run_cell, run_study, worked_case, Declarations, WorkedCase, INPUT_AREA_RATIO,
    INPUT_SLOPE, INPUT_TIME, KEY_DEGRAEVE1995, KEY_WU2002, REPLICATES, WORKED_T_OX_NM,
};
use frenkel::stats::uncertainty::Alternative;
use frenkel::testing::{assert_embedded_block, assert_f64_bits_identical_across_threads};

const REPORT: &str = include_str!("../../../docs/reports/m11-parameter-uncertainty.md");

/// Replicates of the CI-sized coverage check.
const CI_REPLICATES: u32 = 200;

fn assert_block(name: &str, generated: &str) {
    assert_embedded_block(
        REPORT,
        "m11-pu-",
        "m11_parameter_coverage",
        "docs/reports/m11-parameter-uncertainty.md",
        name,
        generated,
    );
}

fn worked() -> &'static WorkedCase {
    static W: OnceLock<WorkedCase> = OnceLock::new();
    W.get_or_init(|| worked_case().expect("worked case"))
}

const X: [f64; 12] = [3.1, 0.9, 2.2, 1.7, 2.8, 1.2, 2.0, 1.5, 2.5, 1.1, 1.9, 2.4];

fn query(time: f64, area_ratio: f64) -> Query {
    Query {
        time,
        area_ratio,
        t_ox: None,
        layers: None,
    }
}

#[test]
fn worked_block_matches_the_library() {
    assert_block("worked", &render_worked(worked()));
}

#[test]
#[ignore = "1000 replicates x 8 cells: minutes; run with --ignored"]
fn study_blocks_match_the_library_and_hold_the_band() {
    let results = run_study(REPLICATES);
    assert_block("summary", &render_summary(&results));
    assert_block("table", &render_table(&results));
    for r in results.iter().filter(|r| r.required()) {
        assert!(
            r.in_band(),
            "sigma {} n {}: coverage {}",
            r.cell.sigma,
            r.cell.n,
            r.coverage()
        );
    }
}

#[test]
fn ci_sized_coverage_is_near_nominal_on_the_100_failure_cells() {
    // 200 replicates have a standard error of 1.5 %, so only a wide band is
    // checkable here; the 95 +- 2 % band is the ignored test above.
    for cell in cells().iter().filter(|c| c.n == 100) {
        let r = run_cell(cell, CI_REPLICATES);
        assert_eq!(r.errors, 0);
        assert!(
            r.coverage() >= 0.90,
            "sigma {}: coverage {}",
            cell.sigma,
            r.coverage()
        );
        // The declared part matters: the sampling interval alone misses.
        assert!(r.coverage() > r.coverage_sampling());
    }
}

#[test]
fn no_declarations_leave_low_tail_bit_identical() {
    let q = query(0.05, 1.0);
    let r = low_tail_uncertainty(
        &X,
        &[],
        &q,
        IntervalBasis::Profile,
        &Declarations::default(),
    )
    .unwrap();
    let plain = low_tail(&X, &[], &q, IntervalBasis::Profile).unwrap();
    assert_eq!(r.base, plain);
    assert_eq!(
        r.combined_interval.lower.to_bits(),
        plain.interval.lower.to_bits()
    );
    assert_eq!(
        r.combined_interval.upper.to_bits(),
        plain.interval.upper.to_bits()
    );
    assert!(r.exactness_statement().contains("treated as exact"));
}

#[test]
fn inputs_without_uncertainty_are_named() {
    let d = Declarations {
        slope_sigma: Some(0.3),
        ..Declarations::default()
    };
    let r = low_tail_uncertainty(&X, &[], &query(0.05, 1.0), IntervalBasis::Profile, &d).unwrap();
    assert_eq!(r.treated_exact, [INPUT_AREA_RATIO, INPUT_TIME]);
    let s = r.exactness_statement();
    assert!(
        s.contains(INPUT_AREA_RATIO) && s.contains(INPUT_TIME),
        "{s}"
    );
    assert!(!s.contains(INPUT_SLOPE));
    // Declaring the area ratio moves it out of the list and widens the result.
    let d2 = Declarations {
        area_ratio_relative: Some(0.2),
        ..d.clone()
    };
    let r2 = low_tail_uncertainty(&X, &[], &query(0.05, 1.0), IntervalBasis::Profile, &d2).unwrap();
    assert_eq!(r2.treated_exact, [INPUT_TIME]);
    assert!(r2.combined_interval.upper > r.combined_interval.upper);
}

#[test]
fn combined_interval_contains_the_sampling_interval() {
    for sigma in [0.05, 0.3, 1.0] {
        let d = Declarations {
            slope_sigma: Some(sigma),
            ..Declarations::default()
        };
        let r =
            low_tail_uncertainty(&X, &[], &query(0.05, 0.01), IntervalBasis::Profile, &d).unwrap();
        let (s, c, p) = (
            r.sampling_interval(),
            r.combined_interval,
            r.parameter_interval,
        );
        assert!(
            c.lower <= s.lower && c.upper >= s.upper,
            "{sigma}: {c:?} {s:?}"
        );
        assert!(c.lower <= p.lower && c.upper >= p.upper, "{sigma}");
        assert_eq!(r.dominant, Some(INPUT_SLOPE));
    }
}

#[test]
fn combined_interval_spans_the_two_published_lines() {
    // Lines: Wu2002 b = 0.39 + 0.47 t and Degraeve1995 (replotted in
    // OConnor2005 Fig. 3.8) b = -1.6 + 1.05 t, both from
    // docs/literature/weibull-thickness.md "Consensus and spread" item 2,
    // at t = 2.5 nm: b = 1.565 and b = 1.025.
    let alts = published_slope_alternatives(WORKED_T_OX_NM);
    assert_eq!(alts[0].citation, KEY_WU2002);
    assert_eq!(alts[1].citation, KEY_DEGRAEVE1995);
    assert!((alts[0].value - 1.565).abs() < 1e-12);
    assert!((alts[1].value - 1.025).abs() < 1e-12);

    let r = &worked().with_lines;
    let range = r.alternatives.expect("alternatives declared");
    // The range implied by the two lines is [F(Wu2002), F(Degraeve1995)] and
    // the combined interval contains it and the sampling interval.
    assert_eq!(range.low.1.citation, KEY_WU2002);
    assert_eq!(range.high.1.citation, KEY_DEGRAEVE1995);
    assert!(range.low.0 < range.high.0);
    let c = r.combined_interval;
    assert!(
        c.contains(range.low.0) && c.contains(range.high.0),
        "{c:?} {range:?}"
    );
    let s = r.sampling_interval();
    assert!(c.lower <= s.lower && c.upper >= s.upper);
    assert_eq!(r.dominant, Some(INPUT_SLOPE));
    // The lines move F by more than the sampling interval alone does.
    assert!(range.high.0 > s.upper, "{range:?} {s:?}");
}

#[test]
fn an_alternative_equal_to_the_fit_contributes_nothing() {
    let r = low_tail_uncertainty(
        &X,
        &[],
        &query(0.05, 1.0),
        IntervalBasis::Profile,
        &Declarations::default(),
    )
    .unwrap();
    let beta = frenkel::stats::weibull::fit(&X, &[]).unwrap().beta;
    let d = Declarations {
        slope_alternatives: vec![Alternative {
            value: beta,
            citation: "fit",
        }],
        ..Declarations::default()
    };
    let r2 = low_tail_uncertainty(&X, &[], &query(0.05, 1.0), IntervalBasis::Profile, &d).unwrap();
    assert_eq!(r2.combined_interval, r.combined_interval);
}

#[test]
fn f_near_one_keeps_the_interval_inside_zero_one() {
    let d = Declarations {
        slope_sigma: Some(0.5),
        ..Declarations::default()
    };
    // A time far above every sample: F is 1 to machine precision.
    let r = low_tail_uncertainty(&X, &[], &query(1.0e3, 1.0), IntervalBasis::Profile, &d).unwrap();
    let c = r.combined_interval;
    assert!(c.lower > 0.0 && c.upper <= 1.0 && c.lower <= r.base.probability);
}

#[test]
fn an_interval_unbounded_in_beta_does_not_break_the_combination() {
    // Four samples, two censored: the data do not bound the slope above.
    let x = [1.0, 2.0, 3.0, 3.0];
    let c = [false, false, true, true];
    let d = Declarations {
        slope_sigma: Some(0.5),
        ..Declarations::default()
    };
    let r = low_tail_uncertainty(&x, &c, &query(0.01, 1.0), IntervalBasis::Profile, &d).unwrap();
    let (s, cmb) = (r.sampling_interval(), r.combined_interval);
    assert!(cmb.lower <= s.lower && cmb.upper >= s.upper);
    assert!(cmb.lower >= 0.0 && cmb.upper <= 1.0);
    assert!(cmb.lower.is_finite() && cmb.upper.is_finite());
}

#[test]
fn result_is_bit_identical_across_threads() {
    assert_f64_bits_identical_across_threads(|| {
        let r = &worked_case().unwrap().with_lines;
        vec![
            r.combined_interval.lower,
            r.combined_interval.upper,
            r.parameter_interval.lower,
            r.parameter_interval.upper,
        ]
    });
}
