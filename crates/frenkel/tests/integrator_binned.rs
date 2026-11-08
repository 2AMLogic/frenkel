//! The opt-in binned selection, `Path::BinnedHazards` (issue #243; design
//! `docs/design/m10-events.md`, sections 5 and 7).
//!
//! The method is exact in distribution and not bit-identical to
//! `Path::PerCellHazards`, so it is tested against distributions:
//!
//! - a two-sample Kolmogorov-Smirnov test of `t_BD` and `Q_BD` against the
//!   default path on case (b), with disjoint seeds for the two paths (the
//!   binned path keys event `n` on the triple the default path uses for cell
//!   `n`'s variate, design section 5.5);
//! - the first event against the textbook minimum of independent
//!   exponentials: cell `i` first with probability `r_i / Σ r`, mean time
//!   `1 / Σ r`;
//! - thread-count determinism and strictly increasing event times;
//! - the guard against a false monotonicity declaration, and every refusal
//!   of `Problem::with_binned_selection`.
//!
//! Two edge cases are tested on their helpers in `src/integrator/binned.rs`, not
//! here: the one-ulp move of a tied event and its refusal at a breakpoint
//! (forcing a tie through a full run is impractical), and the unbiased
//! integer draw of the cell. Every significance level below is that of one
//! test with a fixed sample count and fixed seeds, so each test is a fixed
//! computation that passes or fails the same way on every run.
//!
//! Every constant is illustrative and `assumed` (`docs/data-provenance.md`,
//! "thermal coupling test inputs").

mod common;

use common::lattice_with;
use frenkel::integrator::{
    run, run_sample_with_events, run_sample_with_proposals, BinnedRefusal, ConstantStress, Event,
    IntegratorError, JouleFeedback, Path, Problem, SampleResult, Stress, StressFailure,
};
use frenkel::integrator_validation::{
    self as case, hot_spot, ks_critical, quartic, thermochemical, FirstEvents, Rising, TestLaw, A0,
    CHI_SQUARE_7_CRITICAL, KS_SAMPLES, T_REF, Z_CRITICAL,
};
use frenkel::kinetics::power_law::PowerLaw;
use frenkel::kinetics::{Drive, GenerationRate};
use frenkel::lattice::{Lattice, NeighbourRule};
use frenkel::testing::assert_f64_bits_identical_across_threads;

/// A linear field ramp: not piecewise constant.
struct Ramp;

impl Stress for Ramp {
    fn drive(&self, t: f64, _: u32) -> Drive {
        Drive::new(T_REF).with_field(6.0e8 * (1.0 + t))
    }
    fn is_piecewise_constant(&self) -> bool {
        false
    }
}

/// A narrow peak at 304 K: not monotone in `T`.
fn peak_304(t: f64) -> f64 {
    (-((t - 304.0) / 3.0).powi(2)).exp()
}

fn binned<'a>(
    l: Lattice,
    law: &'a dyn GenerationRate,
    stress: &'a dyn Stress,
    temps: &'a [f64],
) -> Problem<'a> {
    case::binned(l, law, stress, temps).unwrap()
}

/// Case (b) on 6 x 6 x 4 cells, hot-spot temperatures and the rising field:
/// 3000 samples on each path, the default `PerCellHazards` with seed 1 and
/// the binned path with seed 2 (disjoint, design section 5.5). Two-sample
/// KS at alpha = 0.001 on `t_BD` and on `Q_BD`: the critical value is
/// `c sqrt((n + m) / (n m))` with `c = sqrt(-ln(alpha / 2) / 2) = 1.9495`,
/// 0.0503 here.
#[test]
fn binned_matches_per_cell_hazards_in_distribution_ks() {
    let d = case::binned_vs_per_cell_ks().unwrap();
    let critical = ks_critical(KS_SAMPLES);
    assert!(d < critical, "D = {d}, critical {critical}");
}

/// Which cell fires first, over 20 000 samples, against `r_i / Σ r`:
/// chi-square with 7 degrees of freedom at alpha = 0.001 (critical value
/// 24.322). The smallest expected count is about 190.
#[test]
fn binned_first_event_cell_frequencies_match_rates_chi_square() {
    let first = FirstEvents::run().unwrap();
    let chi2 = first.chi_square();
    assert!(
        chi2 < CHI_SQUARE_7_CRITICAL,
        "chi-square {chi2}, counts {:?}",
        first.counts()
    );
}

/// The mean first-event time over 20 000 samples against `1 / Σ r`: the
/// time is `Exp(Σ r)`, whose standard deviation is its mean, so
/// `z = (mean − μ) / (μ / sqrt(N))`, two-sided at alpha = 0.001
/// (`|z| < 3.2905`).
#[test]
fn binned_first_event_mean_time_matches() {
    let first = FirstEvents::run().unwrap();
    let (mu, mean) = first.mean_time();
    let z = first.mean_time_z();
    assert!(z.abs() < Z_CRITICAL, "mean {mean}, expected {mu}, z {z}");
}

const SEEDS: [u64; 3] = [0, 1, u64::MAX];

/// 64 samples of case (b) on 6 x 6 x 4, with their event lists.
fn case_b_runs(seed: u64) -> Vec<(SampleResult, Vec<Event>)> {
    let l = lattice_with(A0, 6, 4);
    let temps = hot_spot(&l);
    let law = thermochemical();
    let s = Rising {
        cells: l.cell_count(),
        e0: 6.0e8,
    };
    let p = binned(l, &law, &s, &temps);
    frenkel::rng::run_samples(0, 64, |sample| run_sample_with_events(&p, seed, sample)).unwrap()
}

#[test]
fn binned_results_are_bit_identical_across_threads() {
    for seed in SEEDS {
        let v = assert_f64_bits_identical_across_threads(|| {
            let mut out = Vec::new();
            for (r, events) in case_b_runs(seed) {
                out.extend([
                    f64::from(r.sample),
                    f64::from(r.defects),
                    r.last_defect.map_or(-1.0, f64::from),
                    r.t_bd.unwrap_or(-1.0),
                    r.q_bd.unwrap_or(-1.0),
                ]);
                out.extend(events.iter().flat_map(|e| [e.time, f64::from(e.cell)]));
            }
            out
        });
        assert!(v.iter().all(|x| x.is_finite()));
    }
}

#[test]
fn binned_event_list_is_strictly_increasing_in_time() {
    for seed in SEEDS {
        for (r, events) in case_b_runs(seed) {
            assert!(r.t_bd.is_some() && r.stress_failure.is_none());
            assert_eq!(events.len(), r.defects as usize);
            assert_eq!(events.last().map(|e| e.time), r.t_bd);
            for w in events.windows(2) {
                assert!(w[0].time < w[1].time, "seed {seed}: {w:?}");
            }
        }
    }
}

/// A law that declares monotonicity falsely: a narrow peak at 304 K, inside
/// the coldest bin (300 to 310 K over 300 to 460 K, 16 bins). The bottom
/// layer holds 300, 304 and 308 K, so no event among them breaks down, and
/// every other cell's rate is below 1e-60: the 304 K cell (cell 1) is
/// proposed before any breakdown, its rate is above the bin's bound, and
/// the sample must stop there, never clamp.
#[test]
fn binned_stops_on_a_false_monotonicity_declaration() {
    let l = lattice_with(A0, 2, 2);
    let temps = [300.0, 304.0, 308.0, 340.0, 380.0, 420.0, 460.0, 460.0];
    let law = TestLaw::new(peak_304, true);
    let s = Rising {
        cells: l.cell_count(),
        e0: 6.0e8,
    };
    let p = binned(l, &law, &s, &temps);
    for sample in 0..32 {
        let (r, events) = run_sample_with_events(&p, 5, sample);
        assert!(
            matches!(
                r.stress_failure,
                Some(StressFailure::FalseMonotonicity { cell: 1, .. })
            ),
            "{r:?}"
        );
        assert_eq!(r.t_bd, None);
        assert_eq!(r.q_bd, None);
        assert_eq!(r.defects as usize, events.len());
        assert!(events.iter().all(|e| e.cell != 1));
    }
}

/// The thermochemical E model's declaration is true: over fields from
/// 2e8 to 2.5e10 V/m (`ΔH(E)` changes sign at 2e10 V/m, so the rate falls
/// with `T` at the last), no sample meets the guard and every one breaks
/// down.
#[test]
fn binned_accepts_a_true_declaration_without_guard_error() {
    let l = lattice_with(A0, 6, 4);
    let temps = hot_spot(&l);
    let law = thermochemical();
    for e0 in [2.0e8, 6.0e8, 1.0e9, 5.0e9, 2.5e10] {
        let s = Rising {
            cells: l.cell_count(),
            e0,
        };
        let p = binned(l, &law, &s, &temps);
        for r in run(&p, 9, 0, 64).unwrap() {
            assert_eq!(r.stress_failure, None, "E0 {e0}");
            assert!(r.t_bd.is_some(), "E0 {e0}");
        }
    }
}

fn refusal(r: Result<Problem<'_>, IntegratorError>) -> BinnedRefusal {
    match r {
        Err(IntegratorError::BinnedSelection(why)) => why,
        other => panic!("expected a binned refusal, got {other:?}"),
    }
}

/// Case (b) set up to just before the opt-in.
fn case_b<'a>(l: Lattice, law: &'a dyn GenerationRate, s: &'a dyn Stress) -> Problem<'a> {
    Problem::new(l, NeighbourRule::Face, law, s).unwrap()
}

#[test]
fn binned_refuses_uniform_temperature() {
    let l = lattice_with(A0, 3, 2);
    let law = thermochemical();
    let s = Rising {
        cells: l.cell_count(),
        e0: 6.0e8,
    };
    // No temperature field at all.
    let why = refusal(case_b(l, &law, &s).with_binned_selection());
    assert_eq!(why, BinnedRefusal::UniformTemperature);
    // A uniform one, in both call orders.
    let flat = vec![410.0; l.cell_count() as usize];
    let p = case_b(l, &law, &s).with_temperatures(&flat).unwrap();
    assert_eq!(
        refusal(p.with_binned_selection()),
        BinnedRefusal::UniformTemperature
    );
    let temps = hot_spot(&l);
    let p = binned(l, &law, &s, &temps);
    assert_eq!(
        refusal(p.with_temperatures(&flat)),
        BinnedRefusal::UniformTemperature
    );
}

#[test]
fn binned_refuses_non_monotone_law() {
    let l = lattice_with(A0, 3, 2);
    let temps = hot_spot(&l);
    let law = TestLaw::new(quartic, false);
    let s = Rising {
        cells: l.cell_count(),
        e0: 6.0e8,
    };
    let p = case_b(l, &law, &s).with_temperatures(&temps).unwrap();
    assert_eq!(p.path(), Path::PerCellHazards);
    assert_eq!(
        refusal(p.with_binned_selection()),
        BinnedRefusal::NotMonotone
    );
}

#[test]
fn binned_refuses_arrhenius_law() {
    let l = lattice_with(A0, 3, 2);
    let temps = hot_spot(&l);
    let law = PowerLaw::new(2.0e-9).unwrap();
    struct Voltage(u32);
    impl Stress for Voltage {
        fn drive(&self, _t: f64, n: u32) -> Drive {
            Drive::new(T_REF).with_voltage(3.4 + 0.4 * f64::from(n) / f64::from(self.0))
        }
        fn is_state_dependent(&self) -> bool {
            true
        }
        fn is_piecewise_constant(&self) -> bool {
            true
        }
    }
    let s = Voltage(l.cell_count());
    let p = case_b(l, &law, &s).with_temperatures(&temps).unwrap();
    assert_eq!(p.path(), Path::NextReaction);
    assert_eq!(
        refusal(p.with_binned_selection()),
        BinnedRefusal::ArrheniusLaw
    );
}

#[test]
fn binned_refuses_stress_not_state_dependent() {
    let l = lattice_with(A0, 3, 2);
    let temps = hot_spot(&l);
    let law = thermochemical();
    let s = ConstantStress(Drive::new(T_REF).with_field(6.0e8));
    let p = case_b(l, &law, &s).with_temperatures(&temps).unwrap();
    assert_eq!(p.path(), Path::PerCellHazards);
    assert_eq!(
        refusal(p.with_binned_selection()),
        BinnedRefusal::NotStateDependent
    );
}

#[test]
fn binned_refuses_ramp_stress() {
    let l = lattice_with(A0, 3, 2);
    let temps = hot_spot(&l);
    let law = thermochemical();
    let p = case_b(l, &law, &Ramp).with_temperatures(&temps).unwrap();
    assert_eq!(p.path(), Path::PerCellTimeChange);
    assert_eq!(
        refusal(p.with_binned_selection()),
        BinnedRefusal::NotPiecewiseConstant
    );
}

/// A feedback model that never changes the temperature.
struct NoHeat;

impl JouleFeedback for NoHeat {
    fn power(&self, _: &Drive, _: &[u32]) -> Result<f64, StressFailure> {
        Ok(0.0)
    }
    fn temperatures(&self, _: &Drive, _: &[u32], _: &mut [f64]) -> Result<(), StressFailure> {
        Ok(())
    }
}

#[test]
fn binned_refuses_joule_feedback() {
    let l = lattice_with(A0, 3, 2);
    let temps = hot_spot(&l);
    let law = thermochemical();
    let s = Rising {
        cells: l.cell_count(),
        e0: 6.0e8,
    };
    let with_temps = || case_b(l, &law, &s).with_temperatures(&temps).unwrap();
    // Feedback first, then the opt-in.
    let p = with_temps().with_joule_feedback(&NoHeat, 0.0).unwrap();
    assert_eq!(
        refusal(p.with_binned_selection()),
        BinnedRefusal::JouleFeedback
    );
    // The opt-in first, then feedback.
    let p = with_temps().with_binned_selection().unwrap();
    assert_eq!(
        refusal(p.with_joule_feedback(&NoHeat, 0.0)),
        BinnedRefusal::JouleFeedback
    );
}

#[test]
fn binned_refuses_positive_refresh_tolerance() {
    let l = lattice_with(A0, 3, 2);
    let temps = hot_spot(&l);
    let law = thermochemical();
    let s = Rising {
        cells: l.cell_count(),
        e0: 6.0e8,
    };
    let with_temps = || case_b(l, &law, &s).with_temperatures(&temps).unwrap();
    let p = with_temps().with_refresh_tolerance(1.0e-3).unwrap();
    assert_eq!(
        refusal(p.with_binned_selection()),
        BinnedRefusal::RefreshTolerance
    );
    let p = with_temps().with_binned_selection().unwrap();
    assert_eq!(
        refusal(p.with_refresh_tolerance(1.0e-3)),
        BinnedRefusal::RefreshTolerance
    );
    // `δ = 0` is the exact default and keeps the opt-in.
    let p = with_temps().with_binned_selection().unwrap();
    let p = p.with_refresh_tolerance(0.0).unwrap();
    assert_eq!(p.path(), Path::BinnedHazards);
}

#[test]
fn binned_refuses_non_uniform_field_map() {
    let l = lattice_with(A0, 3, 2);
    let temps = hot_spot(&l);
    let s = Rising {
        cells: l.cell_count(),
        e0: 6.0e8,
    };
    let fields: Vec<Option<f64>> = (0..l.cell_count())
        .map(|c| Some(6.0e8 * (1.0 + 0.01 * f64::from(c))))
        .collect();
    // The thermochemical E model: `with_fields` already refuses the map
    // under a state-dependent stress, before or after the opt-in.
    let law = thermochemical();
    let with_temps = || case_b(l, &law, &s).with_temperatures(&temps).unwrap();
    assert_eq!(
        with_temps().with_fields(&fields).unwrap_err(),
        IntegratorError::NonUniformField
    );
    let p = with_temps().with_binned_selection().unwrap();
    assert_eq!(
        p.with_fields(&fields).unwrap_err(),
        IntegratorError::NonUniformField
    );
    // A law with a power-law field scaling takes the map on a weighted
    // clock; the opt-in refuses it in either order.
    let mut law = TestLaw::new(quartic, true);
    law.field_power = Some(2.0);
    let with_temps = || case_b(l, &law, &s).with_temperatures(&temps).unwrap();
    let p = with_temps().with_fields(&fields).unwrap();
    assert_eq!(
        refusal(p.with_binned_selection()),
        BinnedRefusal::NonUniformField
    );
    let p = with_temps().with_binned_selection().unwrap();
    assert_eq!(
        refusal(p.with_fields(&fields)),
        BinnedRefusal::NonUniformField
    );
}

/// A uniform map at the stress's field with every third cell a conductor:
/// accepted in either order, and no conductor ever fires.
#[test]
fn binned_accepts_a_uniform_field_map_with_conductors() {
    let l = lattice_with(A0, 6, 4);
    let temps = hot_spot(&l);
    let law = thermochemical();
    let s = Rising {
        cells: l.cell_count(),
        e0: 6.0e8,
    };
    let fields: Vec<Option<f64>> = (0..l.cell_count())
        .map(|c| (c % 3 != 0).then_some(6.0e8))
        .collect();
    let with_temps = || case_b(l, &law, &s).with_temperatures(&temps).unwrap();
    let a = with_temps()
        .with_fields(&fields)
        .unwrap()
        .with_binned_selection()
        .unwrap();
    let b = with_temps()
        .with_binned_selection()
        .unwrap()
        .with_fields(&fields)
        .unwrap();
    for p in [a, b] {
        assert_eq!(p.path(), Path::BinnedHazards);
        for sample in 0..32 {
            let (r, events) = run_sample_with_events(&p, 4, sample);
            assert_eq!(r.stress_failure, None);
            assert_eq!(r.defects as usize, events.len());
            assert!(events.iter().all(|e| e.cell % 3 != 0));
        }
    }
}

/// The opt-in reports its own path, case (b) without it keeps
/// `PerCellHazards`, and the proposal count is reported on the binned path
/// only (at least one proposal per event).
#[test]
fn binned_reports_binned_hazards_path() {
    let l = lattice_with(A0, 6, 4);
    let temps = hot_spot(&l);
    let law = thermochemical();
    let s = Rising {
        cells: l.cell_count(),
        e0: 6.0e8,
    };
    let default = case_b(l, &law, &s).with_temperatures(&temps).unwrap();
    assert_eq!(default.path(), Path::PerCellHazards);
    assert_eq!(run_sample_with_proposals(&default, 3, 0).1, None);
    let p = binned(l, &law, &s, &temps);
    assert_eq!(p.path(), Path::BinnedHazards);
    let (r, proposals) = run_sample_with_proposals(&p, 3, 0);
    assert!(proposals.unwrap() >= u64::from(r.defects));
}
