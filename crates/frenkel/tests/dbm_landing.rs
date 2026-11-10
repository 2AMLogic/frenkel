//! M7 three-conductor landing (issue #355): the limits, the growth-exponent
//! dependence, the symmetric case, the outcome bookkeeping, the
//! permittivity statement and thread-count determinism.
//!
//! The generated blocks of `docs/reports/m7-three-conductor-landing.md` are
//! compared with the library's output by an `#[ignore]`d test (about 10
//! minutes on 2 threads in a release build). Every input is test-only and
//! `assumed` (`docs/data-provenance.md`, row "`dbm_landing` inputs").

use frenkel::dbm::DbmOptions;
use frenkel::dbm_landing::{
    base_geometry, estimate_third, landing_spec, mirrored_geometry, report_block, run_landing,
    LandingGeometry, Outcome, PERMITTIVITY, REPORT_BLOCKS,
};
use frenkel::dbm_stats::{run_ensemble_with, Z_95};
use frenkel::parameter::{unit, Parameter, Source};
use frenkel::testing::{
    assert_embedded_block, assert_identical_across_threads, DEFAULT_THREAD_COUNTS,
};

const REPORT: &str = include_str!("../../../docs/reports/m7-three-conductor-landing.md");
const RUNS: u64 = 100;

#[test]
fn distant_third_conductor_recovers_the_two_electrode_outcome() {
    let g = LandingGeometry {
        dx: 28,
        ..base_geometry()
    };
    let r = run_landing(&g, 355_001, RUNS).unwrap();
    assert_eq!(r.third.successes, 0, "P(third) is zero in {RUNS} runs");
    assert_eq!(
        r.counter_only.successes, RUNS,
        "the counter electrode is reached"
    );
}

#[test]
fn a_nearer_third_conductor_wins_more_than_half_at_every_eta() {
    for (i, eta) in [0.5, 1.0, 2.0].into_iter().enumerate() {
        let g = LandingGeometry {
            dx: 4,
            dy: 1,
            eta,
            ..base_geometry()
        };
        let r = run_landing(&g, 355_010 + i as u64, RUNS).unwrap();
        let lower = r.third.wilson(Z_95).unwrap().lower;
        assert!(lower > 0.5, "eta {eta}: P(third) lower bound {lower}");
    }
}

#[test]
fn eta_changes_the_cost_to_contact() {
    // The steps to contact fall as the growth gets more path-like; the
    // landing probability itself is flat within error at these geometries
    // (report, section 3).
    let steps = |eta: f64, seed: u64| {
        let g = LandingGeometry {
            eta,
            ..base_geometry()
        };
        let r = run_landing(&g, seed, RUNS).unwrap();
        r.costs[&Outcome::Third].steps.unwrap().0
    };
    assert!(steps(0.5, 355_020) > steps(2.0, 355_021) + 2.0);
}

#[test]
fn mirrored_geometry_splits_evenly() {
    let r = run_landing(&mirrored_geometry(1.0), 355_030, 200).unwrap();
    let (p3, pc) = (
        r.third.estimate().unwrap(),
        r.counter_only.estimate().unwrap(),
    );
    // Difference of two proportions that sum to 1: standard error
    // 2 sqrt(p q / n) <= 1 / sqrt(n); allow 3 of them.
    assert!((p3 - pc).abs() <= 3.0 / (200f64).sqrt(), "{p3} vs {pc}");
}

#[test]
fn outcomes_partition_the_runs_and_eden_has_no_estimate() {
    let g = LandingGeometry {
        eta: 0.0,
        ..base_geometry()
    };
    assert_eq!(estimate_third(&g), None);
    let r = run_landing(&g, 355_040, 50).unwrap();
    let total =
        r.third_only.successes + r.counter_only.successes + r.both.successes + r.neither.successes;
    assert_eq!(total, 50);
}

#[test]
fn a_same_step_contact_is_reported_as_both() {
    // The third conductor beside the row next to the counter electrode:
    // a grown cell there touches both.
    let g = LandingGeometry {
        nx: 7,
        ny: 5,
        origin_y: 0,
        origin_width: 3,
        dx: 2,
        dy: 3,
        third_width: 1,
        v_origin: 1.0,
        v_counter: 0.0,
        v3: 0.0,
        third_charge: None,
        eta: 1.0,
        max_steps: 100,
    };
    let r = run_landing(&g, 355_050, 400).unwrap();
    assert!(r.both.successes > 0, "no same-step contact in 400 runs");
}

#[test]
fn landing_columns_lie_on_the_conductors() {
    let r = run_landing(&base_geometry(), 355_060, RUNS).unwrap();
    let on_third: u64 = r.third_columns.values().sum();
    assert_eq!(on_third, r.third.successes);
    // The third conductor spans columns +5 to +7 from the centre column.
    assert!(r.third_columns.keys().all(|c| (5..=7).contains(c)));
}

#[test]
fn growth_does_not_depend_on_the_permittivity_and_charge_scales_with_it() {
    let spec = landing_spec(&base_geometry()).unwrap();
    let with = |eps: f64| {
        let options = DbmOptions {
            permittivity: Some(Parameter::new(
                eps,
                unit::PERMITTIVITY,
                Source::Assumed,
                None,
            )),
            ..DbmOptions::default()
        };
        run_ensemble_with(&spec, &options, 355_070, 0, 8).unwrap()
    };
    let (a, b) = (with(PERMITTIVITY), with(2.0 * PERMITTIVITY));
    for (x, y) in a.iter().zip(&b) {
        assert_eq!(x.grown, y.grown);
        assert_eq!(x.contacts, y.contacts);
        for (qx, qy) in x.terminal_charge.iter().zip(&y.terminal_charge) {
            assert!((qy - 2.0 * qx).abs() <= 1e-12 * qy.abs().max(1e-30));
        }
    }
}

#[test]
fn results_are_bit_identical_on_1_2_and_8_threads() {
    assert_identical_across_threads(&DEFAULT_THREAD_COUNTS, || {
        let g = LandingGeometry {
            dx: 8,
            ..base_geometry()
        };
        // Debug prints an f64 so that it parses back to the same bits.
        format!("{:?}", run_landing(&g, 355_080, 24).unwrap())
    });
}

#[test]
#[ignore = "about 10 minutes on 2 threads in a release build"]
fn embedded_report_blocks_equal_the_library_output() {
    for name in REPORT_BLOCKS {
        let generated = report_block(name).unwrap().unwrap();
        assert_embedded_block(
            REPORT,
            "m7-",
            "m7_dbm_landing",
            "docs/reports/m7-three-conductor-landing.md",
            name,
            &generated,
        );
    }
}
