//! The M5 compliance magnitude case against the Fig. 6 table of Linder et al.
//! 2001 (`docs/validation/m5-linder2001.md`, issue #851;
//! `frenkel::compliance_validation`).
//!
//! - The three generated blocks of the report equal the library's output byte
//!   for byte, and are the same on 1, 2 and 8 threads.
//! - The baseline verdict is above the measured entry at all five limits,
//!   and the parameter-free floor (an ohmic spot that has not grown since
//!   the limiter engaged) is already above every entry.
//! - The stopped ohmic spot sits where its growth rate falls below the stop
//!   criterion, and the staged run is a uniform fine run to within the coarse
//!   stage's step.
//! - The one-sided comparison, the degenerate ensemble and the single-member
//!   reduction the sensitivity study relies on.
//! - The provenance rows exist.

use std::sync::OnceLock;

use frenkel::compliance_validation::{
    baseline, floor, lattice, member, member_in, render_limits, render_sensitivity, render_slope,
    run_limit, sensitivity, slope, Availability, Inputs, Limit, LimitResult, Quantiles, Verdict,
    LIMITS, SAMPLES, SEED, T_STRESS, V_ENGAGE, V_READ,
};
use frenkel::conduction::qpc::SpotBranch;
use frenkel::markdown_table::table_cells;
use frenkel::testing::{
    assert_embedded_block, assert_f64_bits_identical_across_threads, within_ref,
};

const REPORT: &str = include_str!("../../../docs/validation/m5-linder2001.md");
const PROVENANCE: &str = include_str!("../../../docs/data-provenance.md");

fn assert_block(name: &str, generated: &str) {
    assert_embedded_block(
        REPORT,
        "m5-linder-",
        "m5_linder2001",
        "docs/validation/m5-linder2001.md",
        name,
        generated,
    );
}

fn study() -> &'static Vec<LimitResult> {
    static BASE: OnceLock<Vec<LimitResult>> = OnceLock::new();
    BASE.get_or_init(baseline)
}

fn variants() -> &'static Vec<frenkel::compliance_validation::Variant> {
    static VARIANTS: OnceLock<Vec<frenkel::compliance_validation::Variant>> = OnceLock::new();
    VARIANTS.get_or_init(|| sensitivity(study()))
}

#[test]
fn report_blocks_match_the_library() {
    assert_block("limits", &render_limits(study()));
    assert_block("slope", &render_slope(study()));
    assert_block("sensitivity", &render_sensitivity(study(), variants()));
}

#[test]
fn every_limit_is_above_the_measured_entry() {
    for r in study() {
        let q = r.leakage.expect("every baseline run stops");
        assert_eq!((r.runs, r.stopped, r.unfinished, r.failed), (8, 8, 0, 0));
        assert_eq!(q.qpc, 0, "{}: ohmic at the read", r.i_lim());
        assert_eq!(q.availability(), Availability::Degenerate);
        match r.limit.p90 {
            Some(p90) => {
                assert!(matches!(r.verdict(), Verdict::Above(x) if q.p50 > p90 && x > 1.0))
            }
            None => assert!(matches!(r.verdict(), Verdict::ExceedsBound(x) if x > 1.0)),
        }
        assert!(
            q.p50 > floor(r.i_lim(), &Inputs::BASELINE),
            "grown past the engagement"
        );
    }
    let slope = slope(study()).expect("five points");
    assert!(
        slope.points == 5 && (1.5..2.5).contains(&slope.slope),
        "{slope:?}"
    );
}

/// The parameter-free statement: an ohmic spot that passes the limit at the
/// engagement voltage and has not grown since leaks `V_READ I_lim / V_engage`
/// at the read bias, and that is above every entry of the table.
#[test]
fn the_engagement_floor_is_above_every_entry() {
    for lim in LIMITS {
        let f = floor(lim.i_lim, &Inputs::BASELINE);
        let nearest = lim.p90.unwrap_or(lim.p10);
        assert!(f / nearest >= 1.9, "{}: {f} against {nearest}", lim.i_lim);
        assert!(within_ref(f / lim.i_lim, V_READ / V_ENGAGE, 1e-12));
    }
}

/// Where the run stops: the growth rate at the stopped state is below the
/// criterion, and a hair more spot voltage (a hair less grown spot) is above
/// it. The margin is the coarse stage's step.
#[test]
fn the_stop_sits_where_the_rate_falls_below_the_criterion() {
    let inputs = Inputs::BASELINE;
    let setup = frenkel::compliance_validation::Setup::new(inputs, lattice());
    let law = inputs.law();
    let (eps, t_obs) = (inputs.eps, inputs.t_obs);
    let pth = frenkel::percolation::run_sample(
        &lattice(),
        frenkel::lattice::NeighbourRule::Face,
        SEED,
        0,
    );
    for lim in LIMITS {
        let m = member(&setup, &pth.path, lim.i_lim);
        let spot = m.spot.expect("stops");
        let v = spot.point.v_c;
        let alpha = |v: f64| law.alpha(setup.t_spot(v, lim.i_lim), v).unwrap();
        assert!(alpha(v) * t_obs < eps, "{}: {v} V", lim.i_lim);
        assert!(alpha(v * 1.01) * t_obs > eps, "{}: {v} V", lim.i_lim);
        assert!(
            within_ref(spot.point.i_spot, lim.i_lim, 1e-9),
            "the clamp at the stop"
        );
        assert!(
            within_ref(m.read.unwrap().i_spot, V_READ / spot.r_spot, 1e-12),
            "ohmic read"
        );
    }
}

/// The staged run is the uniform run to within the coarse stage's step.
#[test]
fn the_staged_run_is_a_uniform_fine_run() {
    let setup = frenkel::compliance_validation::Setup::new(Inputs::BASELINE, lattice());
    let l = lattice();
    let pth = frenkel::percolation::run_sample(&l, frenkel::lattice::NeighbourRule::Face, SEED, 1);
    for i_lim in [10e-6, 65e-6] {
        let staged = member(&setup, &pth.path, i_lim).read.unwrap().i_spot;
        let fine = member_in(&setup, &pth.path, i_lim, &[(1.0, 5.0)])
            .read
            .unwrap()
            .i_spot;
        assert!(
            within_ref(staged, fine, 3e-3),
            "{i_lim}: {staged} vs {fine}"
        );
    }
}

#[test]
fn the_ensemble_is_degenerate_and_the_same_on_every_thread_count() {
    let lim = LIMITS[4];
    let setup = frenkel::compliance_validation::Setup::new(Inputs::BASELINE, lattice());
    let out = assert_f64_bits_identical_across_threads(|| {
        let r = run_limit(&setup, &lattice(), lim, SAMPLES, SEED);
        let q = r.leakage.unwrap();
        vec![q.p10, q.p50, q.p90, r.t_stop, r.t_spot]
    });
    assert_eq!(out[0].to_bits(), out[2].to_bits(), "P10 = P90");
    assert!(out[3] < T_STRESS, "stops inside the run");
}

/// One member carries the median: the sensitivity study runs one per limit.
#[test]
fn a_single_member_is_the_ensemble_median() {
    let setup = frenkel::compliance_validation::Setup::new(Inputs::BASELINE, lattice());
    let lim = LIMITS[1];
    let many = run_limit(&setup, &lattice(), lim, SAMPLES, SEED);
    let one = run_limit(&setup, &lattice(), lim, 1, SEED);
    assert_eq!(
        many.leakage.unwrap().p50.to_bits(),
        one.leakage.unwrap().p50.to_bits()
    );
    assert_eq!(one.leakage.unwrap().availability(), Availability::Single);
}

#[test]
fn no_variant_enters_a_measured_interval() {
    let base = study();
    for v in variants() {
        for (r, b) in v.results.iter().zip(base) {
            if let Some(q) = r.leakage {
                assert!(
                    q.p50 > floor(r.i_lim(), &v.inputs),
                    "{}: {}",
                    v.name,
                    r.i_lim()
                );
                let above = match r.verdict() {
                    Verdict::Above(x) | Verdict::ExceedsBound(x) => x > 1.0,
                    Verdict::Inside | Verdict::Below(_) | Verdict::BelowBound(_) => false,
                    Verdict::Unavailable => false,
                };
                assert!(above, "{}: {} {:?}", v.name, r.i_lim(), r.verdict());
                let _ = b;
            }
        }
    }
    // The criterion reads eps / t_obs only, so a tenfold rate is a tenfold
    // window, and the two stop at the same spot to within the coarse
    // stage's step (the crossing falls in different stages).
    let get = |name: &str| {
        variants()
            .iter()
            .find(|v| v.name == name)
            .unwrap_or_else(|| panic!("no variant {name:?}"))
    };
    for (a, b) in [
        ("D(1000 K) x10", "t_obs = 10 s"),
        ("D(1000 K) /10", "t_obs = 0.1 s"),
    ] {
        for (x, y) in get(a).results.iter().zip(&get(b).results) {
            let (x, y) = (x.leakage.unwrap().p50, y.leakage.unwrap().p50);
            assert!(within_ref(x, y, 2e-4), "{a} against {b}: {x} vs {y}");
        }
    }
    // The cut-off variant: a QPC read at the lowest limit, a failed run at
    // 130 µA (the example's contact cannot carry the limit), the baseline
    // elsewhere.
    let g = get("g_c = 1 G0");
    assert_eq!(g.results[0].leakage.unwrap().qpc, 1);
    assert_eq!((g.results[2].failed, g.results[2].stopped), (1, 0));
    assert!(g.results[2].leakage.is_none());
    assert_eq!(g.results[2].summary, None);
    assert_eq!(
        g.results[4].leakage.unwrap().p50.to_bits(),
        base[4].leakage.unwrap().p50.to_bits()
    );
}

#[test]
fn the_one_sided_and_two_sided_comparisons() {
    let q = |p10, p50, p90| {
        Some(Quantiles {
            n: 8,
            p10,
            p50,
            p90,
            qpc: 0,
        })
    };
    let two = Limit {
        i_lim: 1e-4,
        limiter: "",
        p10: 1e-6,
        p90: Some(1e-5),
    };
    assert_eq!(Verdict::of(q(0.0, 5e-6, 0.0), &two), Verdict::Inside);
    assert_eq!(Verdict::of(q(0.0, 2e-5, 0.0), &two), Verdict::Above(2.0));
    assert_eq!(Verdict::of(q(0.0, 5e-7, 0.0), &two), Verdict::Below(2.0));
    assert_eq!(Verdict::of(None, &two), Verdict::Unavailable);
    let one = Limit {
        i_lim: 1e-3,
        limiter: "",
        p10: 1e-3,
        p90: None,
    };
    assert_eq!(
        Verdict::of(q(0.0, 45.0, 0.0), &one),
        Verdict::ExceedsBound(45e3)
    );
    assert_eq!(
        Verdict::of(q(0.0, 1e-4, 0.0), &one),
        Verdict::BelowBound(0.1)
    );
    assert_eq!(Verdict::ExceedsBound(45e3).factor(), 45e3);
    assert!(Verdict::Unavailable.factor().is_nan());
}

#[test]
fn the_read_branch_is_reported_and_the_ohmic_read_is_the_chord() {
    let setup = frenkel::compliance_validation::Setup::new(Inputs::BASELINE, lattice());
    let l = lattice();
    let pth = frenkel::percolation::run_sample(&l, frenkel::lattice::NeighbourRule::Face, SEED, 2);
    let m = member(&setup, &pth.path, LIMITS[0].i_lim);
    let (spot, read) = (m.spot.unwrap(), m.read.unwrap());
    assert_eq!(read.branch, Some(SpotBranch::Ohmic));
    assert_eq!(read.i_spot, V_READ * spot.g_bd);
    assert_eq!(read.v_c, V_READ);
    assert_eq!(read.i_columns, 0.0);
    assert!(!m.flagged_any, "the 10 µA run stays below the melting flag");
    let hotter = member(&setup, &pth.path, LIMITS[1].i_lim);
    assert!(
        hotter.flagged_any && !hotter.flagged,
        "65 µA: flagged in the transient, not at the stop"
    );
}

#[test]
fn the_provenance_rows_exist() {
    let row = |prefix: &str| {
        PROVENANCE
            .lines()
            .find(|l| l.starts_with(prefix))
            .unwrap_or_else(|| panic!("no row starting {prefix:?}"))
    };
    let table = row("| Linder et al. 2001 Fig. 6 table");
    let cells = table_cells(table);
    assert_eq!(cells.len(), 7, "{cells:?}");
    assert!(cells[4].contains("doi:10.1109/VLSIT.2001.934965"));
    assert!(cells[4].contains("Fig. 6 table"));
    let inputs = table_cells(row("| M5 Linder 2001 comparison inputs (#851)"));
    assert!(inputs[4].starts_with("assumed:"), "{inputs:?}");
    assert!(inputs[4].contains("KAPPA_SIO2"), "{inputs:?}");
    // The measured entries are in the provenance row.
    for needle in [
        "1.6e-8 to 9.4e-7",
        "4.5e-7 to 9.0e-6",
        "9.5e-7 to 8.0e-6",
        "8.4e-5 to 2.3e-4",
        "3.0e-2",
    ] {
        assert!(cells[1].contains(needle), "{needle}: {}", cells[1]);
    }
}
