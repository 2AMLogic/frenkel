//! Coverage study of the Weibull bounds (milestone M11): the generated blocks
//! of `docs/reports/m11-coverage.md` equal the library's output byte for byte,
//! and a reduced run is bit-identical on 1, 2 and 8 threads.
//!
//! Regenerate a stale block with
//! `cargo run --release --example m11_weibull_coverage -- <block>`.

use std::sync::OnceLock;

use frenkel::stats::weibull_coverage::{
    cells, render_summary, render_table, run_outcomes, run_study, CellResult, Outcome, REPLICATES,
};
use frenkel::testing::{assert_embedded_block, assert_f64_bits_identical_across_threads};

const REPORT: &str = include_str!("../../../docs/reports/m11-coverage.md");

fn assert_block(name: &str, generated: &str) {
    assert_embedded_block(
        REPORT,
        "m11-",
        "m11_weibull_coverage",
        "docs/reports/m11-coverage.md",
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
fn table_block_matches_the_library() {
    assert_block("table", &render_table(study()));
}

#[test]
fn every_cell_runs_the_full_replicate_count() {
    assert_eq!(study().len(), cells().len());
    assert!(study().iter().all(|r| r.replicates == REPLICATES));
}

#[test]
fn reduced_study_is_bit_identical_on_1_2_and_8_threads() {
    let picks = [0usize, 4, 10, 15, 18, 36];
    let all = cells();
    let out = assert_f64_bits_identical_across_threads(|| {
        let mut v = Vec::new();
        for &i in &picks {
            for o in run_outcomes(&all[i], 40) {
                match o {
                    Outcome::Fitted {
                        beta,
                        eta,
                        covers_beta,
                        covers_eta,
                    } => v.extend([
                        beta,
                        eta,
                        f64::from(u8::from(covers_beta)),
                        f64::from(u8::from(covers_eta)),
                        0.0,
                    ]),
                    Outcome::AllCensored => v.extend([f64::NAN, f64::NAN, 0.0, 0.0, 1.0]),
                    Outcome::Degenerate => v.extend([f64::NAN, f64::NAN, 0.0, 0.0, 2.0]),
                    Outcome::OtherError => v.extend([f64::NAN, f64::NAN, 0.0, 0.0, 3.0]),
                }
            }
        }
        v
    });
    assert_eq!(out.len(), picks.len() * 40 * 5);
}
