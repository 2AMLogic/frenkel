//! Model selection among the M2 laws (milestone M11, clause b): the generated
//! blocks of `docs/reports/m11-model-selection.md` equal the library's output
//! byte for byte, AIC and BIC rank alike, and a reduced run is bit-identical
//! on 1, 2 and 8 threads.
//!
//! Regenerate a stale block with
//! `cargo run --release --example m11_model_selection -- <block>`.

use std::sync::OnceLock;

use frenkel::stats::model_selection::{
    cells, draw, fit, hydrogen_power_law_gap, render_regimes, render_summary, render_table,
    run_outcomes, run_study, CellResult, Criterion, Outcome, REPLICATES, TIE_TOL,
};
use frenkel::testing::{assert_embedded_block, assert_f64_bits_identical_across_threads};

const REPORT: &str = include_str!("../../../docs/reports/m11-model-selection.md");

fn assert_block(name: &str, generated: &str) {
    assert_embedded_block(
        REPORT,
        "m11-ms-",
        "m11_model_selection",
        "docs/reports/m11-model-selection.md",
        name,
        generated,
    );
}

fn study() -> &'static [CellResult] {
    static STUDY: OnceLock<Vec<CellResult>> = OnceLock::new();
    STUDY.get_or_init(|| run_study(REPLICATES))
}

#[test]
fn summary_block_matches_the_library() {
    assert_block("summary", &render_summary(study()));
}

#[test]
fn regimes_block_matches_the_library() {
    assert_block("regimes", &render_regimes(study()));
}

#[test]
fn aic_block_matches_the_library() {
    assert_block("aic", &render_table(study(), Criterion::Aic));
}

#[test]
fn bic_block_matches_the_library() {
    assert_block("bic", &render_table(study(), Criterion::Bic));
}

#[test]
fn every_cell_runs_the_full_replicate_count() {
    assert_eq!(study().len(), cells().len());
    assert!(study().iter().all(|r| r.replicates == 500));
}

#[test]
fn aic_and_bic_pick_alike_because_every_candidate_has_three_parameters() {
    for r in study() {
        assert_eq!(r.criteria_differ, 0, "{:?}", r.cell);
        assert_eq!(r.aic, r.bic, "{:?}", r.cell);
    }
}

#[test]
fn hydrogen_release_and_the_power_law_are_one_curve_on_the_grid() {
    assert!(hydrogen_power_law_gap() <= TIE_TOL);
}

#[test]
fn reduced_study_is_bit_identical_on_1_2_and_8_threads() {
    let picks = [0usize, 7, 12, 20, 27, 35];
    let all = cells();
    let out = assert_f64_bits_identical_across_threads(|| {
        let mut v = Vec::new();
        for &i in &picks {
            for o in run_outcomes(&all[i], 24) {
                match o {
                    Outcome::Picked { aic, bic } => {
                        v.extend([f64::from(aic), f64::from(bic), 0.0]);
                    }
                    Outcome::LevelAllCensored => v.extend([f64::NAN, f64::NAN, 1.0]),
                    Outcome::Degenerate => v.extend([f64::NAN, f64::NAN, 2.0]),
                    Outcome::OtherError => v.extend([f64::NAN, f64::NAN, 3.0]),
                }
            }
            // The fit itself, not only the pick: shape, intercept, slope and
            // log-likelihood of a few replicates.
            for rep in 0..4 {
                let sample = draw(&all[i], rep);
                let x: Vec<f64> = sample.voltage.iter().map(|v| v.ln()).collect();
                let f = fit(&sample.times, &sample.censored, &x).expect("fit converges");
                v.extend([f.beta, f.intercept, f.slope, f.log_likelihood]);
            }
        }
        v
    });
    assert_eq!(out.len(), picks.len() * (24 * 3 + 4 * 4));
}
