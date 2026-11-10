//! Lifetime projection (milestone M11, issue #362): the coverage study of
//! `docs/reports/m11-projection.md` equals the library's output byte for byte
//! and holds the 95 ± 2 % band on cells with at least 30 failures; the spread
//! rule refuses one number; a bracket without a root is a typed `NoLimit`; the
//! projection is bit-identical on 1, 2 and 8 threads.
//!
//! Regenerate a stale block with
//! `cargo run --release --example m11_projection -- <block>`.

use std::sync::OnceLock;

use frenkel::comparison::Law;
use frenkel::stats::model_selection::{cells, draw, Cell, Sample};
use frenkel::stats::projection::{
    project, render_projection, render_summary, render_table, run_cell, run_study, MaxVoltage,
    NoLimit, Observations, Projection, ProjectionError, Statement, Target, UseCondition,
    CANDIDATE_DELTA_AIC, REPLICATES, SPREAD_FACTOR,
};
use frenkel::testing::{assert_embedded_block, assert_f64_bits_identical_across_threads};

const REPORT: &str = include_str!("../../../docs/reports/m11-projection.md");

fn assert_block(name: &str, generated: &str) {
    assert_embedded_block(
        REPORT,
        "m11-pj-",
        "m11_projection",
        "docs/reports/m11-projection.md",
        name,
        generated,
    );
}

fn study() -> &'static [frenkel::stats::projection::CoverageResult] {
    static STUDY: OnceLock<Vec<frenkel::stats::projection::CoverageResult>> = OnceLock::new();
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
fn cells_with_at_least_30_failures_cover_in_the_band() {
    let required: Vec<_> = study().iter().filter(|r| r.required()).collect();
    assert!(!required.is_empty());
    for r in required {
        assert!(r.replicates >= 1000);
        assert!(r.in_band(), "{:?}: coverage {}", r.cell, r.coverage());
    }
}

fn cell(law: Law, ratio: f64, n: usize) -> Cell {
    cells()
        .into_iter()
        .find(|c| c.law == law && c.ratio == ratio && c.n == n)
        .expect("cell exists")
}

fn use_at(voltage: f64) -> UseCondition {
    UseCondition {
        voltage,
        temperature_factor: 1.0,
        area_ratio: 1.0,
    }
}

fn run(s: &Sample, u: &UseCondition, t: &Target) -> Result<Projection, ProjectionError> {
    project(
        &Observations {
            times: &s.times,
            censored: &s.censored,
            voltage: &s.voltage,
        },
        u,
        t,
    )
}

const TARGET: Target = Target {
    fraction: 0.01,
    life: 0.1,
};

#[test]
fn indistinguishable_laws_far_from_the_data_refuse_one_number() {
    // Range 1.05: the laws cannot be told apart (model-selection report), so
    // all are candidates, and at 1 V they extrapolate far apart.
    let s = draw(&cell(Law::PowerLaw, 1.05, 30), 3);
    let p = run(&s, &use_at(1.0), &TARGET).expect("projects");
    assert!(p.laws.iter().all(|l| l.candidate));
    match &p.statement {
        Statement::Disagree { lives, ratio } => {
            assert!(*ratio > SPREAD_FACTOR);
            assert_eq!(lives.len(), 4);
        }
        Statement::Agree { .. } => panic!("one number printed for diverging laws"),
    }
    let text = render_projection(&p, &TARGET);
    assert!(text.starts_with("No single projected life"), "{text}");
    for name in ["E model", "1/E", "power law", "hydrogen release"] {
        assert!(text.contains(name));
    }
}

#[test]
fn a_use_voltage_inside_the_data_gives_one_number_and_a_range() {
    let s = draw(&cell(Law::OneOverE, 1.5, 100), 1);
    let p = run(&s, &use_at(3.0), &TARGET).expect("projects");
    let Statement::Agree {
        life, low, high, ..
    } = p.statement
    else {
        panic!("laws should agree inside the data");
    };
    assert!(low <= life && life <= high && high / low <= SPREAD_FACTOR);
    // Inside the tested range the voltage ratios are not extrapolations.
    assert!(p.extrapolation.voltage_over_lowest > 1.0);
    assert!(p.extrapolation.voltage_over_highest < 1.0);
    for l in &p.laws {
        assert!(l.interval.lower < l.life && l.life < l.interval.upper);
        assert_eq!(l.candidate, l.delta_aic <= CANDIDATE_DELTA_AIC);
    }
}

#[test]
fn rejected_laws_are_listed_with_their_delta_aic() {
    let s = draw(&cell(Law::OneOverE, 1.5, 100), 1);
    let p = run(&s, &use_at(2.0), &TARGET).expect("projects");
    assert!(p.laws.iter().any(|l| !l.candidate), "some law is rejected");
    let text = render_projection(&p, &TARGET);
    assert!(text.contains("rejected") && text.contains("candidate"));
    assert!(text.contains("Extrapolation:"));
}

#[test]
fn maximum_voltage_is_typed_when_the_bracket_has_no_root() {
    let s = draw(&cell(Law::PowerLaw, 1.5, 30), 0);
    let top = Target {
        fraction: 0.01,
        life: 1.0e-100,
    };
    let bottom = Target {
        fraction: 0.01,
        life: 1.0e100,
    };
    let u = use_at(2.0);
    for l in run(&s, &u, &top).expect("projects").laws {
        assert_eq!(l.max_voltage, MaxVoltage::NoLimit(NoLimit::BracketTop));
    }
    for l in run(&s, &u, &bottom).expect("projects").laws {
        assert_eq!(l.max_voltage, MaxVoltage::NoLimit(NoLimit::BracketBottom));
    }
}

#[test]
fn maximum_voltage_is_the_voltage_whose_life_meets_the_target() {
    let s = draw(&cell(Law::PowerLaw, 1.5, 100), 2);
    let base = run(&s, &use_at(2.0), &TARGET).expect("projects");
    let l = base.laws[2];
    // Ask for the life this law projects at 2 V: its limit must be 2 V.
    let t = Target {
        fraction: TARGET.fraction,
        life: l.life,
    };
    let p = run(&s, &use_at(2.5), &t).expect("projects");
    let MaxVoltage::Limit(v) = p.laws[2].max_voltage else {
        panic!("expected a limit");
    };
    assert!((v - 2.0).abs() < 1e-6, "{v}");
}

#[test]
fn area_and_temperature_scale_the_life_exactly() {
    let s = draw(&cell(Law::PowerLaw, 1.5, 100), 2);
    let a = run(&s, &use_at(2.0), &TARGET).expect("projects");
    let u = UseCondition {
        voltage: 2.0,
        temperature_factor: 10.0,
        area_ratio: 4.0,
    };
    let b = run(&s, &u, &TARGET).expect("projects");
    for (x, y) in a.laws.iter().zip(&b.laws) {
        // Weakest link: η_A = η ρ^(-1/β); the temperature factor multiplies.
        let want = x.life * 10.0 * 4.0_f64.powf(-1.0 / x.fit.beta);
        assert!((y.life / want - 1.0).abs() < 1e-12, "{} {}", y.life, want);
    }
}

#[test]
fn target_below_the_lowest_observed_percentile_is_stated() {
    let s = draw(&cell(Law::PowerLaw, 1.5, 100), 2);
    let t = Target {
        fraction: 1.0e-6,
        life: 1.0,
    };
    let p = run(&s, &use_at(2.0), &t).expect("projects");
    assert!(p.extrapolation.fraction_over_lowest < 1.0e-3);
    assert!(p.extrapolation.voltage_over_lowest < 1.0);
}

#[test]
fn heavy_censoring_is_an_error_not_a_number() {
    let s = draw(&cell(Law::PowerLaw, 1.5, 10), 0);
    // Censor every observation of the lowest level.
    let lo = s.voltage.iter().copied().fold(f64::INFINITY, f64::min);
    let censored: Vec<bool> = s
        .censored
        .iter()
        .zip(&s.voltage)
        .map(|(&c, &v)| c || v == lo)
        .collect();
    let r = project(
        &Observations {
            times: &s.times,
            censored: &censored,
            voltage: &s.voltage,
        },
        &use_at(2.0),
        &TARGET,
    );
    assert!(matches!(r, Err(ProjectionError::Fit(_))), "{r:?}");
}

#[test]
fn invalid_arguments_are_refused() {
    let s = draw(&cell(Law::PowerLaw, 1.5, 10), 0);
    for u in [
        use_at(0.0),
        UseCondition {
            temperature_factor: -1.0,
            ..use_at(2.0)
        },
        UseCondition {
            area_ratio: 0.0,
            ..use_at(2.0)
        },
    ] {
        assert!(matches!(
            run(&s, &u, &TARGET),
            Err(ProjectionError::InvalidInput(_))
        ));
    }
    for f in [0.0, 1.0, f64::NAN] {
        let t = Target {
            fraction: f,
            life: 1.0,
        };
        assert!(run(&s, &use_at(2.0), &t).is_err());
    }
}

#[test]
fn projection_and_a_study_cell_are_bit_identical_on_1_2_and_8_threads() {
    let c = cell(Law::PowerLaw, 1.2, 30);
    let s = draw(&c, 5);
    let out = assert_f64_bits_identical_across_threads(|| {
        let p = run(&s, &use_at(2.0), &TARGET).expect("projects");
        let mut v = Vec::new();
        for l in &p.laws {
            v.extend([l.life, l.interval.lower, l.interval.upper, l.delta_aic]);
        }
        let r = run_cell(&c, 24);
        v.extend([f64::from(r.covered), f64::from(r.errors), r.failures as f64]);
        v
    });
    assert_eq!(out.len(), 4 * 4 + 3);
}
