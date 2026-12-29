//! The M5 compliance magnitude case against the Fig. 6 table of Linder et al.
//! 2001 (`docs/validation/m5-linder2001.md`, issue #851;
//! `frenkel::compliance_validation`).
//!
//! - The four generated blocks of the report equal the library's output byte
//!   for byte, and are the same on 1, 2 and 8 threads.
//! - The baseline and the ohmic floor exceed P90 at four limits and satisfy
//!   the strict lower bound at the fifth.
//! - The stopped ohmic spot sits where its growth rate falls below the stop
//!   criterion, and the staged run is a uniform fine run to within the coarse
//!   stage's step.
//! - The one-sided comparison, the degenerate ensemble and the single-member
//!   reduction the sensitivity study relies on.
//! - The opt-in coupled spot law (#857, `docs/design/m5-coupled-spot.md`):
//!   its block, that it leaves the ohmic baseline bit-identical when no spot
//!   reaches the QPC branch, which limits it carries and where they cross
//!   the cut-off, and its bit identity on 1, 2 and 8 threads.
//! - The provenance rows exist.

use std::sync::OnceLock;

use frenkel::compliance_validation::{
    amps, baseline, coupled_runs, floor, lattice, member, member_in, render_coupled, render_limits,
    render_sensitivity, render_slope, run_case, run_limit, sensitivity, slope, summarise_members,
    Availability, Branches, Inputs, Limit, LimitResult, MemberError, Quantiles, Setup, Verdict,
    COUPLED_G_C, LIMITS, SAMPLES, SEED, STAGES, SWEEP_G_C, T_STRESS, V_ENGAGE, V_READ,
};
use frenkel::conduction::qpc::{SpotBranch, CONDUCTANCE_QUANTUM};
use frenkel::conduction::stack::SpotLaw;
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

type CoupledRun = (&'static str, Inputs, Vec<LimitResult>);

/// The two coupled runs of #857, computed once.
fn coupled() -> &'static [CoupledRun] {
    static COUPLED: OnceLock<Vec<CoupledRun>> = OnceLock::new();
    COUPLED.get_or_init(coupled_runs)
}

#[test]
fn report_blocks_match_the_library() {
    assert_block("limits", &render_limits(study()));
    assert_block("slope", &render_slope(study()));
    assert_block("sensitivity", &render_sensitivity(study(), variants()));
    assert_block("coupled", &render_coupled(study(), coupled()));
}

#[test]
fn baseline_exceeds_four_upper_endpoints_and_satisfies_the_lower_bound() {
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

/// The ohmic read at the engagement conductance is `V_READ I_lim / V_engage`.
#[test]
fn the_ohmic_floor_exceeds_each_reported_endpoint() {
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
    let setup = Setup::new(inputs, lattice());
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
    let setup = Setup::new(Inputs::BASELINE, lattice());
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
fn a_stop_after_the_stress_endpoint_supplies_no_leakage() {
    let setup = Setup::new(Inputs::BASELINE, lattice());
    let path = frenkel::percolation::run_sample(
        &lattice(),
        frenkel::lattice::NeighbourRule::Face,
        SEED,
        0,
    )
    .path;
    let limit = LIMITS[3];
    let run_until = |last_duration| {
        let stages = [STAGES[0], STAGES[1], STAGES[2], (10.0, last_duration)];
        member_in(&setup, &path, limit.i_lim, &stages)
    };
    let short = summarise_members(limit, &[run_until(2.0776)]);
    assert_eq!((short.stopped, short.unfinished, short.failed), (0, 1, 0));
    assert_eq!(short.leakage, None);
    // A stage shorter than one nominal step still samples its endpoint.
    // Here the last 6 ms carry the spot across the stopping threshold.
    let stages = [
        STAGES[0],
        STAGES[1],
        STAGES[2],
        (10.0, 2.075),
        (50.0, 0.006),
    ];
    let partial = member_in(&setup, &path, limit.i_lim, &stages);
    assert_eq!(partial.spot.unwrap().t_stop, 2.0 + 2.075 + 0.006);
    assert!(partial.read.is_some());
    let at_stop = run_until(2.08);
    assert_eq!(at_stop.spot.unwrap().t_stop, 4.08);
    assert!(at_stop.read.is_some());
}

#[test]
fn short_exposure_preserves_unfinished_and_stopped_members() {
    let limit = LIMITS[0];
    let short_exposure = &[STAGES[0], STAGES[1], (1.0, 0.3)];
    let run = |kappa| {
        let setup = Setup::new(
            Inputs {
                kappa,
                stages: short_exposure,
                ..Inputs::BASELINE
            },
            lattice(),
        );
        run_limit(&setup, &lattice(), limit, 1, SEED)
    };

    let unfinished = run(Inputs::BASELINE.kappa);
    assert_eq!(
        (unfinished.stopped, unfinished.unfinished, unfinished.failed),
        (0, 1, 0)
    );
    assert_eq!(unfinished.leakage, None);

    let stopped = run(10.0 * Inputs::BASELINE.kappa);
    assert_eq!(
        (stopped.stopped, stopped.unfinished, stopped.failed),
        (1, 0, 0)
    );
    assert_eq!(stopped.no_growth, 1);
    assert_eq!(stopped.t_stop, 0.0);
    assert_eq!(stopped.median_member, Some(0));
    assert!(within_ref(stopped.leakage.unwrap().p50, 4.8e-6, 1e-12));

    for result in [unfinished, stopped] {
        let summary = result.summary.unwrap();
        assert_eq!((summary.runs, summary.stopped), (1, result.stopped));
        assert_eq!(summary.fraction_unclassified, 1.0);
        assert_eq!(
            (
                summary.fraction_soft,
                summary.fraction_progressive,
                summary.fraction_hard
            ),
            (0.0, 0.0, 0.0)
        );
        assert_eq!(summary.resistance_quantiles.is_empty(), result.stopped == 0);
    }
}

#[test]
fn current_units_are_preserved_outside_the_prefix_table() {
    assert_eq!(amps(1e-18), "1.00e-18 A");
    assert_eq!(amps(1e-15), "1.00 fA");
    assert_eq!(amps(1e12), "1.00 TA");
    assert_eq!(amps(1e15), "1.00e15 A");
    assert_eq!(amps(-1e-18), "-1.00e-18 A");
}

#[test]
fn the_ensemble_is_degenerate_and_the_same_on_every_thread_count() {
    let lim = LIMITS[4];
    let setup = Setup::new(Inputs::BASELINE, lattice());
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
    let setup = Setup::new(Inputs::BASELINE, lattice());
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
fn median_member_indexes_the_original_run_list() {
    let lim = LIMITS[2];
    let path = frenkel::percolation::run_sample(
        &lattice(),
        frenkel::lattice::NeighbourRule::Face,
        SEED,
        0,
    )
    .path;
    let contact = Setup::new(
        Inputs {
            g_c: 1.0,
            ..Inputs::BASELINE
        },
        lattice(),
    );
    let failed = member(&contact, &path, lim.i_lim);
    let stopped = member(&Setup::new(Inputs::BASELINE, lattice()), &path, lim.i_lim);
    let result = summarise_members(lim, &[failed, stopped]);
    assert_eq!((result.failed, result.stopped), (1, 1));
    assert_eq!(result.median_member, Some(1));
    assert_eq!(result.t_stop, stopped.spot.unwrap().t_stop);
    assert_eq!(result.t_spot, stopped.t_spot);
    assert_eq!(result.v_start, stopped.v_start);
}

#[test]
fn sensitivity_respects_the_ohmic_floor_and_the_measured_bounds() {
    let base = study();
    for v in variants() {
        for r in &v.results {
            let Some(q) = r.leakage else {
                assert_eq!(r.verdict(), Verdict::Unavailable);
                continue;
            };
            assert!(
                matches!(r.verdict(), Verdict::Above(x) | Verdict::ExceedsBound(x) if x > 1.0),
                "{}: {} {:?}",
                v.name,
                r.i_lim(),
                r.verdict()
            );
            if q.qpc == 0 {
                let initial = floor(r.i_lim(), &v.inputs);
                if r.no_growth == r.stopped {
                    assert!(
                        within_ref(q.p50, initial, 1e-12),
                        "{}: {}",
                        v.name,
                        r.i_lim()
                    );
                } else {
                    assert!(q.p50 > initial, "{}: {}", v.name, r.i_lim());
                }
            }
        }
    }
    let get = |name: &str| {
        variants()
            .iter()
            .find(|v| v.name == name)
            .unwrap_or_else(|| panic!("no variant {name:?}"))
    };
    // Scaling the rate or the window gives the same continuous stop
    // condition, but the sampled crossings can fall in different stages.
    for (a, b) in [
        ("D(1000 K) x10", "t_obs = 10 s"),
        ("D(1000 K) /10", "t_obs = 0.1 s"),
    ] {
        for (x, y) in get(a).results.iter().zip(&get(b).results) {
            let (x, y) = (x.leakage.unwrap().p50, y.leakage.unwrap().p50);
            assert!(within_ref(x, y, 2e-4), "{a} against {b}: {x} vs {y}");
        }
    }
    // Changing eps alone gives the same stopping rule on the same trajectory.
    for (threshold, window) in [
        ("eps = 0.5", "t_obs = 0.1 s"),
        ("eps = 0.005", "t_obs = 10 s"),
    ] {
        let variant = get(threshold);
        assert_eq!(
            variant.inputs,
            Inputs {
                eps: variant.inputs.eps,
                ..Inputs::BASELINE
            }
        );
        for (x, y) in variant.results.iter().zip(&get(window).results) {
            assert_eq!(x.leakage, y.leakage);
            assert_eq!(x.t_stop, y.t_stop);
        }
    }
    let no_growth = &get("kappa x10").results[0];
    assert_eq!((no_growth.stopped, no_growth.no_growth), (1, 1));
    assert_eq!(no_growth.t_stop, 0.0);

    // The cut-off variant: a QPC read at the lowest limit, a failed run at
    // 130 µA (the example's contact cannot carry the limit), the baseline
    // elsewhere.
    let g = get("g_c = 1 G0");
    assert_eq!(g.results[0].leakage.unwrap().qpc, 1);
    assert!(within_ref(g.results[0].v_start.unwrap(), 0.45042, 1e-5));
    assert!(within_ref(g.results[1].v_start.unwrap(), 1.87783, 1e-5));
    assert_eq!(g.results[2].v_start, None);
    for r in &g.results[3..] {
        assert!(within_ref(r.v_start.unwrap(), V_ENGAGE, 1e-12));
    }
    assert_eq!((g.results[2].failed, g.results[2].stopped), (1, 0));
    assert!(g.results[2].leakage.is_none());
    assert_eq!(g.results[2].summary, None);
    assert_eq!(
        g.results[4].leakage.unwrap().p50.to_bits(),
        base[4].leakage.unwrap().p50.to_bits()
    );
}

#[test]
fn shortening_only_the_exposure_preserves_early_stops() {
    let short = variants()
        .iter()
        .find(|v| v.name == "stress duration = 4 s")
        .unwrap();
    assert_eq!(short.inputs.stages.iter().map(|s| s.1).sum::<f64>(), 4.0);
    assert_eq!(
        short.inputs,
        Inputs {
            stages: short.inputs.stages,
            ..Inputs::BASELINE
        }
    );
    for (i, (r, baseline)) in short.results.iter().zip(study()).enumerate() {
        assert_eq!(r.limit, baseline.limit);
        if i < 3 {
            assert_eq!((r.stopped, r.unfinished, r.failed), (1, 0, 0));
            assert_eq!(r.t_stop, baseline.t_stop);
            assert_eq!(r.leakage.unwrap().p50, baseline.leakage.unwrap().p50);
        } else {
            assert!(baseline.t_stop > 4.0);
            assert_eq!((r.stopped, r.unfinished, r.failed), (0, 1, 0));
            assert_eq!(r.leakage, None);
        }
    }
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
    let one = LIMITS[4];
    let equal = Verdict::of(q(0.0, one.p10, 0.0), &one);
    assert_eq!(equal, Verdict::EqualBound);
    assert_eq!(equal.factor(), 1.0);
    assert_eq!(equal.cell(), "equals the bound, 1.00x");
    assert_eq!(equal.short(), "equals the bound 1.00x");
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
    let setup = Setup::new(Inputs::BASELINE, lattice());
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

// ---------------------------------------------------------------------------
// The coupled spot law (#857)
// ---------------------------------------------------------------------------

fn branches(
    start: Option<SpotBranch>,
    stop: Option<SpotBranch>,
    read: Option<SpotBranch>,
) -> Branches {
    Branches { start, stop, read }
}

const QPC: Option<SpotBranch> = Some(SpotBranch::Qpc);
const OHMIC: Option<SpotBranch> = Some(SpotBranch::Ohmic);

/// The opt-in law changes nothing when no spot reaches the QPC branch: with
/// the baseline cut-off every spot is ohmic from its first sample, so the
/// coupled model reproduces the baseline bit for bit.
#[test]
fn the_coupled_law_is_bit_identical_to_the_baseline_below_its_cut_off() {
    let inputs = Inputs {
        law: SpotLaw::Coupled,
        ..Inputs::BASELINE
    };
    assert_eq!(
        (inputs.law, inputs.g_c),
        (SpotLaw::Coupled, Inputs::BASELINE.g_c)
    );
    for (r, b) in run_case(inputs, 1).iter().zip(study()) {
        assert_eq!(
            r.leakage.unwrap().p50.to_bits(),
            b.leakage.unwrap().p50.to_bits(),
            "{}",
            r.i_lim()
        );
        assert_eq!(r.t_stop.to_bits(), b.t_stop.to_bits(), "{}", r.i_lim());
        assert_eq!(r.branches, branches(OHMIC, OHMIC, OHMIC), "{}", r.i_lim());
        assert!(!r.branches.crossed());
    }
}

/// The coupled runs change `law` and `g_c` and nothing else; the median
/// member's path through the branches is the one the block reports.
#[test]
fn the_coupled_runs_carry_every_limit_and_cross_at_the_sweeps_cut_off() {
    let [every, sweep] = coupled() else {
        panic!("two coupled runs");
    };
    let base = study();
    for (name, inputs, results) in [every, sweep] {
        assert_eq!(inputs.law, SpotLaw::Coupled, "{name}");
        assert_eq!(
            Inputs {
                law: Inputs::BASELINE.law,
                g_c: Inputs::BASELINE.g_c,
                ..*inputs
            },
            Inputs::BASELINE,
            "{name}: only `law` and `g_c` differ from the baseline"
        );
        for (r, b) in results.iter().zip(base) {
            assert_eq!(r.limit, b.limit);
            assert_eq!(
                (r.runs, r.stopped, r.unfinished, r.failed),
                (8, 8, 0, 0),
                "{name}: {}",
                r.i_lim()
            );
            assert_eq!(r.no_growth, 0, "{name}: {}", r.i_lim());
            assert_eq!(
                r.leakage.unwrap().qpc,
                if r.branches.read == QPC { 8 } else { 0 }
            );
        }
    }
    assert_eq!(
        (every.0, every.1.g_c),
        ("every limit on the coupled branch", COUPLED_G_C)
    );
    assert_eq!(
        (sweep.0, sweep.1.g_c),
        ("the sweep's cut-off, with crossings", SWEEP_G_C)
    );
    assert_eq!(SWEEP_G_C, 1.0);

    // Every limit on the coupled branch from the first sample to the read.
    for (r, b) in every.2.iter().zip(base) {
        assert_eq!(r.branches, branches(QPC, QPC, QPC), "{}", r.i_lim());
        assert!(!r.branches.crossed());
        let (c, o) = (r.leakage.unwrap().p50, b.leakage.unwrap().p50);
        assert!(
            c > o,
            "{}: the coupled median {c} against the ohmic {o}",
            r.i_lim()
        );
        match b.verdict() {
            Verdict::Above(x) => assert!(
                matches!(r.verdict(), Verdict::Above(y) if y > x),
                "{}",
                r.i_lim()
            ),
            Verdict::ExceedsBound(x) => {
                assert!(matches!(r.verdict(), Verdict::ExceedsBound(y) if y > x))
            }
            v => panic!("unexpected ohmic verdict {v:?}"),
        }
    }

    // The sweep's cut-off: the three lowest limits start on the coupled
    // branch. The first never reaches the cut-off; the next two cross to
    // ohmic and stop where the ohmic run stops; the two largest start ohmic.
    let expected = [
        branches(QPC, QPC, QPC),
        branches(QPC, OHMIC, OHMIC),
        branches(QPC, OHMIC, OHMIC),
        branches(OHMIC, OHMIC, OHMIC),
        branches(OHMIC, OHMIC, OHMIC),
    ];
    for (i, (r, e)) in sweep.2.iter().zip(expected).enumerate() {
        assert_eq!(r.branches, e, "{}", r.i_lim());
        assert_eq!(r.branches.crossed(), (1..=2).contains(&i), "{}", r.i_lim());
    }
    assert_eq!(sweep.2[0].v_start, every.2[0].v_start);
    assert_eq!(
        sweep.2[0].leakage.unwrap().p50.to_bits(),
        every.2[0].leakage.unwrap().p50.to_bits(),
        "10 µA does not reach 1 G0: the same run as with every limit coupled"
    );
    for i in [1, 2] {
        let (crossed, ohmic) = (
            sweep.2[i].leakage.unwrap().p50,
            base[i].leakage.unwrap().p50,
        );
        assert!(
            within_ref(crossed, ohmic, 2e-4),
            "{}: {crossed} vs {ohmic}",
            sweep.2[i].i_lim()
        );
        assert!(sweep.2[i].branches.stop == OHMIC && sweep.2[i].leakage.unwrap().qpc == 0);
    }
    for i in [3, 4] {
        assert_eq!(
            sweep.2[i].leakage.unwrap().p50.to_bits(),
            base[i].leakage.unwrap().p50.to_bits(),
            "{}: ohmic throughout, the baseline",
            sweep.2[i].i_lim()
        );
        assert_eq!(sweep.2[i].t_stop, base[i].t_stop);
    }
    assert!(within_ref(sweep.2[3].v_start.unwrap(), V_ENGAGE, 1e-12));
    assert!(within_ref(sweep.2[4].v_start.unwrap(), V_ENGAGE, 1e-12));
}

/// Through the stress solve and the read: the coupled spot carries the clamp
/// at the stop on the QPC branch, and at the read it carries the coupled
/// current of its grown conductance, more than an ohmic spot of the same
/// zero-bias conductance because the example's barrier is above `E_F`.
#[test]
fn the_coupled_spot_carries_the_clamp_at_the_stop_and_the_grown_conductance_at_the_read() {
    let ev = frenkel::constants::ELEMENTARY_CHARGE.value();
    let qpc = frenkel::conduction::qpc::QuantumPointContact::new(
        frenkel::parameter::Parameter::assumed(1.0, "1"),
        frenkel::parameter::Parameter::assumed(0.1 * ev, "J"),
        frenkel::parameter::Parameter::assumed(20.0 / ev, "1/J"),
    )
    .unwrap();
    for inputs in [Inputs::COUPLED, Inputs::COUPLED_1_G0] {
        let setup = Setup::new(inputs, lattice());
        assert_eq!(setup.inputs().law, SpotLaw::Coupled);
        let l = lattice();
        let pth =
            frenkel::percolation::run_sample(&l, frenkel::lattice::NeighbourRule::Face, SEED, 2);
        for (i, lim) in LIMITS.iter().enumerate() {
            let m = member(&setup, &pth.path, lim.i_lim);
            let (spot, read) = (m.spot.expect("stops"), m.read.unwrap());
            let every_limit = inputs.g_c == COUPLED_G_C;
            assert_eq!(
                m.branch_start,
                if every_limit || i < 3 { QPC } else { OHMIC },
                "{}",
                lim.i_lim
            );
            assert_eq!(spot.point.branch, read.branch, "{}", lim.i_lim);
            assert!(
                within_ref(spot.point.i_spot, lim.i_lim, 1e-9),
                "the clamp at the stop"
            );
            if every_limit || i == 0 {
                assert_eq!(m.branch_start, QPC);
                assert_eq!(read.branch, QPC);
                assert_eq!(read.v_c, V_READ);
                assert_eq!(read.i_columns, 0.0);
                assert_eq!(
                    read.i_spot.to_bits(),
                    qpc.coupled_current(spot.g_bd, V_READ).unwrap().to_bits()
                );
                assert!(read.i_spot > spot.g_bd * V_READ, "supra-ohmic at the read");
                assert!(
                    spot.r_spot < 1.0 / spot.g_bd,
                    "the chord resistance is below 1 / G_BD"
                );
                assert!(spot.r_spot > 0.0);
            } else {
                assert_eq!(read.branch, OHMIC);
                assert_eq!(read.i_spot, V_READ * spot.g_bd);
            }
            if m.branch_start == QPC {
                assert!(m.v_start.unwrap() < V_ENGAGE);
            } else {
                assert!(within_ref(m.v_start.unwrap(), V_ENGAGE, 1e-12));
            }
        }
    }
}

#[test]
fn the_coupled_runs_are_the_same_on_every_thread_count() {
    for inputs in [Inputs::COUPLED, Inputs::COUPLED_1_G0] {
        let out = assert_f64_bits_identical_across_threads(|| {
            run_case(inputs, 1)
                .iter()
                .flat_map(|r| {
                    let q = r.leakage.unwrap();
                    [q.p10, q.p50, q.p90, r.t_stop, r.t_spot, r.v_start.unwrap()]
                })
                .collect::<Vec<f64>>()
        });
        assert_eq!(out.len(), 30);
    }
}

#[test]
fn a_member_without_a_stop_or_that_failed_reports_no_stop_or_read_branch() {
    let setup = Setup::new(Inputs::COUPLED, lattice());
    let l = lattice();
    let path =
        frenkel::percolation::run_sample(&l, frenkel::lattice::NeighbourRule::Face, SEED, 0).path;
    let unfinished = member_in(
        &setup,
        &path,
        LIMITS[3].i_lim,
        &[STAGES[0], STAGES[1], (1.0, 0.3)],
    );
    assert_eq!(unfinished.spot, None);
    assert_eq!(unfinished.branch_start, QPC);
    assert_eq!(Branches::of(&unfinished), branches(QPC, None, None));
    assert!(!Branches::of(&unfinished).crossed());
    let result = summarise_members(LIMITS[3], &[unfinished]);
    assert_eq!(
        result.branches,
        branches(None, None, None),
        "no median member"
    );
    assert_eq!(result.median_member, None);
    assert_eq!(result.leakage, None);
    // A failed member supplies no branch at all, and is not the median.
    let fixed = Setup::new(
        Inputs {
            g_c: 1.0,
            ..Inputs::BASELINE
        },
        l,
    );
    let failed = member(&fixed, &path, LIMITS[2].i_lim);
    assert!(failed.error.is_some() && failed.branch_start.is_none());
    let stopped = member(&setup, &path, LIMITS[2].i_lim);
    let mixed = summarise_members(LIMITS[2], &[failed, stopped]);
    assert_eq!(mixed.branches, branches(QPC, QPC, QPC));
    assert_eq!(mixed.median_member, Some(1));
}

/// A limit without a median reports its run outcomes and the reason, in
/// the cells under the block's header: the outcome stands in for the coupled
/// median, the ratio and the verdict are unavailable, and the branch cell
/// is "none" for a member that never selected one. The other rows keep
/// their medians, and every row has the header's ten cells.
#[test]
fn a_coupled_limit_without_a_median_reports_its_outcomes_and_the_reason() {
    let l = lattice();
    let path =
        frenkel::percolation::run_sample(&l, frenkel::lattice::NeighbourRule::Face, SEED, 0).path;
    // The fixed contact at the sweep's cut-off cannot carry 130 µA
    // (section 6 of the report).
    let fixed = Setup::new(
        Inputs {
            g_c: 1.0,
            ..Inputs::BASELINE
        },
        l,
    );
    let failed = summarise_members(LIMITS[2], &[member(&fixed, &path, LIMITS[2].i_lim)]);
    assert_eq!(
        (failed.runs, failed.failed, failed.stopped, failed.leakage),
        (1, 1, 0, None),
        "{failed:?}"
    );
    let setup = Setup::new(Inputs::COUPLED, l);
    let mut results: Vec<LimitResult> = LIMITS
        .iter()
        .map(|lim| {
            let m = member(&setup, &path, lim.i_lim);
            summarise_members(*lim, std::slice::from_ref(&m))
        })
        .collect();
    results[2] = failed;
    let text = render_coupled(study(), &[("a run", Inputs::COUPLED, results)]);
    let cells = |prefix: &str| {
        table_cells(
            text.lines()
                .find(|l| l.starts_with(prefix))
                .unwrap_or_else(|| panic!("no row {prefix} in\n{text}")),
        )
    };
    assert_eq!(cells("| Limit |").len(), 10);
    let row = cells("| 130.00 µA |");
    assert_eq!(row.len(), 10, "{row:?}");
    assert_eq!(row[2], amps(study()[2].leakage.unwrap().p50));
    assert_eq!(row[3], "failed: target current not reached");
    assert_eq!(
        (row[4].as_str(), row[5].as_str()),
        ("unavailable", "unavailable")
    );
    assert_eq!(row[6], "none / none / none");
    assert_eq!((row[7].as_str(), row[8].as_str()), ("none", "none"));
    assert_eq!(row[9], "0 / 0 / 1");
    for prefix in [
        "| 10.00 µA |",
        "| 65.00 µA |",
        "| 950.00 µA |",
        "| 30.00 mA |",
    ] {
        let row = cells(prefix);
        assert_eq!(row.len(), 10, "{prefix}: {row:?}");
        assert_ne!(row[3], "unavailable", "{prefix}");
        assert_ne!(row[4], "unavailable", "{prefix}");
    }
}

#[test]
fn the_provenance_rows_exist() {
    let row = |prefix: &str| {
        PROVENANCE
            .lines()
            .find(|l| l.starts_with(prefix))
            .unwrap_or_else(|| panic!("no row starting {prefix:?}"))
    };
    let datum = |name: &str, unit: &str| {
        let cells = table_cells(row(&format!("| Linder et al. 2001 {name} |")));
        assert_eq!(cells.len(), 7, "{cells:?}");
        assert_eq!(cells[2], unit);
        assert!(cells[4].contains(frenkel::compliance_validation::LINDER_2001));
        assert!(cells[4].contains("Fig. 6 table, p. 94"));
        cells[1].clone()
    };
    for (lim, label) in LIMITS
        .iter()
        .zip(["10 µA", "65 µA", "130 µA", "0.95 mA", "30 mA"])
    {
        let current = |name: &str| datum(&format!("{label} {name}"), "A");
        assert_eq!(
            current("effective limit").parse::<f64>().unwrap(),
            lim.i_lim
        );
        let gate = datum(&format!("{label} PFET gate"), "V");
        assert!(lim.limiter.ends_with(&format!("{gate} V")));
        if let Some(p90) = lim.p90 {
            assert_eq!(current("leakage P10").parse::<f64>().unwrap(), lim.p10);
            assert_eq!(current("leakage P90").parse::<f64>().unwrap(), p90);
        } else {
            let bound = current("leakage bound");
            assert_eq!(
                bound.strip_prefix("> ").unwrap().parse::<f64>().unwrap(),
                lim.p10
            );
        }
    }
    let inputs = table_cells(row("| M5 Linder 2001 comparison inputs (#851)"));
    assert!(inputs[4].starts_with("assumed:"), "{inputs:?}");
    assert!(inputs[4].contains("KAPPA_SIO2"), "{inputs:?}");
    let coupled = table_cells(row("| M5 Linder 2001 coupled-spot inputs (#857)"));
    assert_eq!(coupled.len(), 7, "{coupled:?}");
    assert!(coupled[4].starts_with("assumed:"), "{coupled:?}");
    assert!(
        coupled[0].contains("COUPLED_G_C") && coupled[0].contains("SWEEP_G_C"),
        "{coupled:?}"
    );
    assert!(coupled[4].contains("m5-coupled-spot.md"), "{coupled:?}");
}

/// The starting branch is that of the first sample the growth run solved.
/// With the cut-off at the engagement conductance, `exp(ln g0)` falls below
/// it although `g0` does not.
#[test]
fn the_starting_branch_is_that_of_the_first_sample() {
    let l = lattice();
    let path =
        frenkel::percolation::run_sample(&l, frenkel::lattice::NeighbourRule::Face, SEED, 0).path;
    let i_lim = LIMITS[3].i_lim;
    let g_c = (i_lim / Inputs::COUPLED.v_engage) / CONDUCTANCE_QUANTUM.value();
    let setup = Setup::new(
        Inputs {
            g_c,
            ..Inputs::COUPLED
        },
        l,
    );
    let m = member(&setup, &path, i_lim);
    assert_eq!(m.branch_start, QPC);
    assert!(m.v_start.unwrap() < 1.0, "{:?}", m.v_start);
}

/// An invalid limit is a failed member with the growth run's error, not a
/// panic, with the coupled law absent or present.
#[test]
fn an_invalid_limit_is_a_growth_error() {
    for inputs in [Inputs::BASELINE, Inputs::COUPLED] {
        let l = lattice();
        let path =
            frenkel::percolation::run_sample(&l, frenkel::lattice::NeighbourRule::Face, SEED, 0)
                .path;
        let setup = Setup::new(inputs, l);
        for i_lim in [-1e-6, f64::NAN] {
            let m = member(&setup, &path, i_lim);
            assert!(
                matches!(m.error, Some(MemberError::Growth(_))),
                "{i_lim}: {:?}",
                m.error
            );
            assert_eq!(m.branch_start, None);
        }
    }
}
