//! M3 crossed strips (#347): the 3-D map of two strip conductors over a thin
//! film, its limits, refinement, partial stress, where breakdown lands, and
//! thread-count identity. Report: `docs/reports/m3-crossed-strips.md`
//! (numbers are printed here; run with `--nocapture`). Inputs are `assumed`
//! (`docs/data-provenance.md`, "M3 crossed strips inputs").
//!
//! The location prediction is the first-defect result of
//! `tests/fieldmap_breakdown_location.rs`: cell `i` rings first with
//! probability `w_i / sum_j w_j`, `w_i = (E_i / E_ref)^n` from the map's own
//! cell fields. The run is on the film lattice (the film cells alone), since
//! breakdown is across the film.

use frenkel::dbm_stats::{Proportion, Z_95};
use frenkel::fieldmap::crossed_strips::{
    crossed_strips_map, CrossedStripsError, CrossedStripsMap, CrossedStripsSpec, Region,
    SecondStrip,
};
use frenkel::integrator::{run_sample_with_events, ConstantStress, Problem};
use frenkel::integrator_validation::TestLaw;
use frenkel::kinetics::Drive;
use frenkel::lattice::NeighbourRule;
use frenkel::rng::run_samples;
use frenkel::testing::{
    assert_f64_bits_identical_across_threads, assert_identical_across_threads,
    DEFAULT_THREAD_COUNTS,
};

const A0: f64 = 1.0e-9;
const V: f64 = 1.0;
/// Exponent of the power-law stub and the reference field: V / (2 nm).
const EXPONENT: f64 = 6.0;
const E_REF: f64 = 5.0e8;
const RUNS: u64 = 4000;
const SEED: u64 = 347_001;
/// Tolerance for the exact 1-D limit: solver rounding.
const LIMIT_TOL: f64 = 1e-9;
/// Largest change of a peak ratio between `refine` 2 and 4 that the report
/// accepts as "converged to a stated tolerance". Numerical, not physical:
/// the corner field is singular, so the cell average keeps creeping.
const REFINE_TOL: f64 = 0.02;
/// Normal quantile for the radius sweep, which makes 6 radii x 4 regions = 24
/// comparisons: Bonferroni at a family-wise 5 %, `0.05 / 24 = 0.0021` per
/// interval, two-sided `z = 3.07`; 3.1 is used. At the single-comparison 95 %
/// level one miss in 24 is expected by chance.
const Z_SWEEP: f64 = 3.1;

fn spec(second: SecondStrip) -> CrossedStripsSpec {
    // The study case: 16 x 16 columns, 10-cell strips, 2-cell film.
    CrossedStripsSpec::new(A0, 16, 10, 10, 2, 2, 2, 2, 3.9, 3.9, V, second).with_refine(2)
}

fn full() -> SecondStrip {
    SecondStrip::Driven { potential: 0.0 }
}

fn map_of(s: &CrossedStripsSpec) -> CrossedStripsMap {
    crossed_strips_map(s).unwrap()
}

fn first_defects(map: &CrossedStripsMap) -> Vec<u32> {
    let law = TestLaw::power_law(EXPONENT, E_REF, 1.0);
    let stress = ConstantStress(Drive::new(300.0).with_field(E_REF));
    let fields = map.film_fields();
    let problem = Problem::new(*map.film_lattice(), NeighbourRule::Face, &law, &stress)
        .unwrap()
        .with_fields(&fields)
        .unwrap();
    run_samples(0, RUNS, |s| {
        run_sample_with_events(&problem, SEED, s)
            .1
            .first()
            .expect("every sample has a defect")
            .cell
    })
    .unwrap()
}

fn observed(map: &CrossedStripsMap, cells: &[u32]) -> [Proportion; 4] {
    Region::ALL.map(|r| Proportion {
        successes: cells.iter().filter(|&&c| map.region(c) == r).count() as u64,
        trials: cells.len() as u64,
    })
}

#[test]
fn wide_strips_give_the_parallel_plate_field_everywhere() {
    for refine in [1, 2] {
        // Strips as wide as the lattice: exactly 1-D, whatever surrounds.
        let s = CrossedStripsSpec::new(A0, 6, 6, 6, 2, 2, 2, 2, 3.9, 1.5, V, full())
            .with_refine(refine);
        let m = map_of(&s);
        assert!((m.reference_field() - E_REF).abs() < 1e-6 * E_REF);
        for r in [Region::Corner, Region::Edge, Region::Interior] {
            for ratio in [m.peak_ratio(r), m.min_ratio(r)].into_iter().flatten() {
                assert!(
                    (ratio - 1.0).abs() < LIMIT_TOL,
                    "{r:?} refine {refine}: {ratio}"
                );
            }
        }
    }
}

#[test]
fn wide_strips_scale_with_the_potential_across_the_film() {
    for f in [0.25, 0.5] {
        let s = CrossedStripsSpec::new(
            A0,
            6,
            6,
            6,
            2,
            2,
            2,
            2,
            3.9,
            3.9,
            V,
            SecondStrip::Driven { potential: f * V },
        );
        let m = map_of(&s);
        for e in m.film_fields().into_iter().flatten() {
            let want = (1.0 - f) * E_REF;
            assert!((e - want).abs() < LIMIT_TOL * want, "f {f}: {e} vs {want}");
        }
    }
}

#[test]
fn the_overlap_is_enhanced_at_its_edges_and_converges_under_refinement() {
    // A smaller case, so refine 4 stays cheap.
    let base = CrossedStripsSpec::new(A0, 12, 6, 6, 2, 2, 2, 2, 3.9, 3.9, V, full());
    let rows: Vec<[f64; 3]> = [1, 2, 4]
        .into_iter()
        .map(|refine| {
            let m = map_of(&base.clone().with_refine(refine));
            let p =
                [Region::Corner, Region::Edge, Region::Interior].map(|r| m.peak_ratio(r).unwrap());
            println!(
                "refine {refine}: peak/parallel-plate corner {:.4} edge {:.4} interior {:.4}",
                p[0], p[1], p[2]
            );
            p
        })
        .collect();
    for (k, name) in ["corner", "edge", "interior"].iter().enumerate() {
        let (d12, d24) = (
            (rows[1][k] - rows[0][k]).abs(),
            (rows[2][k] - rows[1][k]).abs(),
        );
        println!("{name}: change 1->2 {d12:.4}, 2->4 {d24:.4}");
        assert!(d24 < REFINE_TOL, "{name}: {d24}");
        assert!(d24 < d12, "{name}: the change did not shrink");
    }
    // The edge is enhanced over the interior, and nothing falls below the
    // parallel-plate value by more than the fringe allows.
    assert!(rows[2][1] > rows[2][2] && rows[2][1] > 1.0);
}

#[test]
fn a_partly_stressed_and_a_floating_second_strip_report_the_same_outputs() {
    let full_ref = map_of(&spec(full())).reference_field();
    assert!((full_ref - E_REF).abs() < 1e-6 * E_REF);
    for (name, second) in [
        ("B at 0", full()),
        ("B at V/2", SecondStrip::Driven { potential: 0.5 * V }),
        ("B floating", SecondStrip::Floating),
    ] {
        let m = map_of(&spec(second));
        let vb = m.map().potentials()[1];
        // The reference is the potential across the film, whatever holds B.
        let want = (V - vb).abs() / (2.0 * A0);
        assert!((m.reference_field() - want).abs() < 1e-9 * want);
        assert!((0.0..V).contains(&vb), "{name}: V_B = {vb}");
        let (qa, qb) = (m.map().charges()[0], m.map().charges()[1]);
        if matches!(second, SecondStrip::Floating) {
            assert!(qb.abs() < 1e-6 * qa.abs(), "charge on B {qb}");
        }
        let p = [Region::Corner, Region::Edge, Region::Interior].map(|r| m.peak_ratio(r).unwrap());
        println!(
            "{name}: V_B {vb:.4} V, peak/ref corner {:.4} edge {:.4} interior {:.4}",
            p[0], p[1], p[2]
        );
        // The interior still follows the potential across the film.
        assert!((p[2] - 1.0).abs() < 0.03, "{name}: {}", p[2]);
    }
    // Both strips at V: no field across the film, so no ratio is defined.
    let m = map_of(&spec(SecondStrip::Driven { potential: V }));
    assert!(m.reference_field() == 0.0 && m.peak_ratio(Region::Edge).is_none());
}

fn check_fractions(label: &str, s: &CrossedStripsSpec) -> [f64; 4] {
    let m = map_of(s);
    let obs = observed(&m, &first_defects(&m));
    let want = m.fractions(EXPONENT, E_REF);
    for (k, r) in Region::ALL.iter().enumerate() {
        let iv = obs[k].wilson(Z_95).unwrap();
        println!(
            "{label} {r:?}: predicted {:.4}, observed {:.4} in [{:.4}, {:.4}]",
            want[k],
            obs[k].estimate().unwrap(),
            iv.lower,
            iv.upper
        );
        assert!(iv.lower <= want[k] && want[k] <= iv.upper, "{label} {r:?}");
    }
    // A wrong exponent is rejected by some region's interval.
    for off in [-3.0, 3.0] {
        let wrong = m.fractions(EXPONENT + off, E_REF);
        let rejected = (0..4).any(|k| {
            let iv = obs[k].wilson(Z_95).unwrap();
            wrong[k] < iv.lower || wrong[k] > iv.upper
        });
        println!("{label} wrong exponent {}: {wrong:.4?}", EXPONENT + off);
        assert!(
            rejected,
            "{label}: exponent {} not rejected",
            EXPONENT + off
        );
    }
    want
}

#[test]
fn breakdown_lands_where_the_field_ratio_and_the_exponent_predict() {
    let want = check_fractions("fully stressed", &spec(full()));
    // The enhanced edge carries far more than its cell-count share. The
    // Outside share (most of the film) is small, so the overlap dominates.
    assert!(want[Region::Edge.index()] > 0.0 && want[Region::Interior.index()] > 0.0);
    check_fractions(
        "B at V/2",
        &spec(SecondStrip::Driven { potential: 0.5 * V }),
    );
    check_fractions("B floating", &spec(SecondStrip::Floating));
}

#[test]
fn the_edge_radius_sweep_is_reported() {
    // Strips 6 cells thick so the radius runs from sharp to 3 film
    // thicknesses (film = 2 cells, so up to 6 cells) on one lattice.
    println!(
        "radius (cells of {A0} m), enhancement, corner peak, edge peak, \
              interior peak, landing corner/edge/interior/outside"
    );
    let mut enhancement = Vec::new();
    for radius in [0, 1, 2, 3, 4, 6] {
        let s = CrossedStripsSpec::new(A0, 24, 16, 16, 6, 6, 2, 2, 3.9, 3.9, V, full())
            .with_radius(radius)
            .with_refine(2);
        let m = map_of(&s);
        let peaks = Region::ALL.map(|r| m.peak_ratio(r).unwrap());
        let top = peaks.iter().copied().fold(0.0, f64::max);
        let obs = observed(&m, &first_defects(&m));
        let want = m.fractions(EXPONENT, E_REF);
        let in_interval = (0..4).all(|k| {
            let iv = obs[k].wilson(Z_SWEEP).unwrap();
            iv.lower <= want[k] && want[k] <= iv.upper
        });
        println!(
            "{radius}: {top:.4}, {:.4}, {:.4}, {:.4}; predicted {want:.4?}; \
                  observed {:.4?}; inside the Bonferroni interval: {in_interval}",
            peaks[0],
            peaks[1],
            peaks[2],
            obs.map(|p| p.estimate().unwrap())
        );
        assert!(in_interval, "radius {radius}");
        enhancement.push(top);
    }
    // A rounder edge lowers the enhancement.
    assert!(enhancement[5] < enhancement[0], "{enhancement:?}");
}

#[test]
fn the_records_and_the_map_are_bit_identical_across_thread_counts() {
    let m = map_of(&spec(full()));
    let cells = assert_identical_across_threads(&DEFAULT_THREAD_COUNTS, || first_defects(&m));
    assert_eq!(cells.len() as u64, RUNS);
    // The map itself, solved on each pool size.
    assert_f64_bits_identical_across_threads(|| {
        map_of(&spec(full()))
            .film_fields()
            .into_iter()
            .flatten()
            .collect()
    });
}

#[test]
fn bad_geometry_is_refused() {
    let base = CrossedStripsSpec::new(A0, 8, 4, 4, 2, 2, 2, 1, 3.9, 3.9, V, full());
    let wide = CrossedStripsSpec {
        width_a: 9,
        ..base.clone()
    };
    assert_eq!(
        crossed_strips_map(&wide).unwrap_err(),
        CrossedStripsError::StripWiderThanLattice
    );
    let zero = CrossedStripsSpec {
        film: 0,
        ..base.clone()
    };
    assert_eq!(
        crossed_strips_map(&zero).unwrap_err(),
        CrossedStripsError::ZeroSize
    );
    let round = base.clone().with_radius(3);
    assert_eq!(
        crossed_strips_map(&round).unwrap_err(),
        CrossedStripsError::RadiusTooLarge
    );
    let float = CrossedStripsSpec {
        below: 0,
        second: SecondStrip::Floating,
        ..base
    };
    assert_eq!(
        crossed_strips_map(&float).unwrap_err(),
        CrossedStripsError::FloatingNeedsGround
    );
}
