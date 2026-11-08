//! Recovery of metastable defects (`frenkel::recovery`, M9 clause c).
//!
//! Checked here: the rates at E = 0 against McPherson 2023 Eq. (21); the
//! slow-frequency limit; the off-time direction across a sweep of the
//! assumed capture rate `c`; the bipolar direction (measured, and reported
//! in `docs/design/m9-recovery.md`: under Eq. (11) as printed it does NOT
//! lengthen the lifetime); the no-recovery regression to the duty-cycle
//! identity; and bit-identity on 1, 2 and 8 threads.
//!
//! The lattice and wave values are illustrative and `assumed`
//! (`docs/data-provenance.md`). Samples share random numbers across the
//! compared settings, so each comparison is paired and exact per sample.

mod common;

use frenkel::lattice::NeighbourRule;
use frenkel::recovery::{
    derived_seed, run, Cycle, CycleError, RecoveryModel, RecoveryStress, ReversedField,
};
use frenkel::testing::assert_f64_bits_identical_across_threads;

const T: f64 = 398.15; // 125 C
const T_ON: f64 = 2.0e-11; // about 0.6 / k_BA(0)
const SAMPLES: u64 = 100;
const SWEEP_C: [f64; 4] = [1.0e5, 1.0e8, 1.0e11, 1.0e13];
const FIELDS: [f64; 2] = [3.0e8, 1.0e9]; // 3 and 10 MV/cm
const OFF_TIMES: [f64; 4] = [5.0e-12, 2.0e-11, 1.0e-10, 1.0e-9];

fn cycle(model: &RecoveryModel, e_on: f64, e_off: f64, t_on: f64, t_off: f64) -> Cycle {
    let period = t_on + t_off;
    let s = RecoveryStress::new(period, t_on / period, e_on, e_off, T).unwrap();
    Cycle::new(model, &s).unwrap()
}

fn t_bds(cycle: &Cycle, seed: u64) -> Vec<f64> {
    let lat = common::lattice(6, 3);
    run(&lat, NeighbourRule::Face, cycle, seed, 0, SAMPLES)
        .unwrap()
        .into_iter()
        .map(|s| s.t_bd.expect("breaks down"))
        .collect()
}

fn mean(v: &[f64]) -> f64 {
    v.iter().sum::<f64>() / v.len() as f64
}

#[test]
fn rate_at_zero_field_is_near_30_ghz() {
    // Eq. (21): k_BA = 1e13/s exp(-0.2 eV / kT) = 30 GHz at 125 C.
    let k = RecoveryModel::new(1.0e8).unwrap().rates(0.0, T).k_ba;
    assert!((2.5e10..3.5e10).contains(&k), "{k:e}");
}

#[test]
fn slow_frequency_limit() {
    // Period 1 us, 20 000 times 1/k_BA(0): B is in equilibrium at the end of
    // every off time, and the lifetime is t_DC / D.
    let model = RecoveryModel::new(1.0e8).unwrap();
    let c = cycle(&model, 1.0e9, 0.0, 5.0e-7, 5.0e-7);
    let (p, eq) = (c.occupancy_at_period_start(), c.off_equilibrium());
    assert!((p / eq - 1.0).abs() < 1.0e-9, "{p:e} vs {eq:e}");

    let dc = cycle(&model, 1.0e9, 0.0, 1.0e-6, 0.0);
    let (a, b) = (t_bds(&c, 5), t_bds(&dc, 5));
    for (pulsed, constant) in a.iter().zip(&b) {
        // 1 / D = 2, up to the capture of B while it decays in the off
        // phase: a relative 3e-5 here (c p_on / k_BA(0) against c p_on t_on).
        assert!((pulsed / constant / 2.0 - 1.0).abs() < 1.0e-4);
    }
    // Closed form for one cell: mean = 1 / (c pi_on D).
    let r = model.rates(1.0e9, T);
    let rate = r.capture * r.k_ab / (r.k_ab + r.k_ba + r.capture);
    assert!((c.mean_cell_lifetime() * 0.5 * rate - 1.0).abs() < 1.0e-4);
}

#[test]
fn off_time_lengthens_the_lifetime_across_the_c_sweep() {
    for e in FIELDS {
        for c in SWEEP_C {
            let model = RecoveryModel::new(c).unwrap();
            let runs: Vec<Vec<f64>> = OFF_TIMES
                .iter()
                .map(|&off| t_bds(&cycle(&model, e, 0.0, T_ON, off), 7))
                .collect();
            for w in runs.windows(2) {
                assert!(mean(&w[1]) > mean(&w[0]), "E={e:e} c={c:e}");
                assert!(w[0].iter().zip(&w[1]).all(|(a, b)| b > a), "paired");
            }
        }
    }
}

#[test]
fn off_time_capture_of_built_up_b_shortens_the_lifetime_against_the_duty_factor() {
    // B built up in the on phase is still captured at rate c while it decays
    // in the off phase (p_on / k_BA(0) of extra exposure per period), so the
    // lifetime is below the duty-cycle identity P / t_on times the DC value.
    // That excess exposure per period is fixed, so the ratio stops depending
    // on the off time once the off time exceeds 1/k_BA(0).
    let model = RecoveryModel::new(1.0e8).unwrap();
    let dc = cycle(&model, 1.0e9, 0.0, T_ON, 0.0).mean_cell_lifetime();
    let ratio = |off: f64| {
        cycle(&model, 1.0e9, 0.0, T_ON, off).mean_cell_lifetime() * T_ON / ((T_ON + off) * dc)
    };
    assert!(ratio(5.0e-12) < 1.0 && ratio(5.0e-12) > 0.5);
    assert!((ratio(1.0e-9) / ratio(2.0e-10) - 1.0).abs() < 0.02);
}

#[test]
fn bipolar_does_not_lengthen_the_lifetime_under_eq_11_as_printed() {
    // Reported, not tuned (design note, section 5): reversed field raises
    // the barrier of Eq. (11), so B persists into the next on phase.
    for e in FIELDS {
        for c in [1.0e5, 1.0e8, 1.0e11] {
            for off in OFF_TIMES {
                let m = RecoveryModel::new(c).unwrap();
                let zero = cycle(&m, e, 0.0, T_ON, off).mean_cell_lifetime();
                for rev in [ReversedField::Literal, ReversedField::Magnitude] {
                    let m = m.with_reversed(rev);
                    let bip = cycle(&m, e, -e, T_ON, off).mean_cell_lifetime();
                    assert!(bip < zero, "E={e:e} c={c:e} off={off:e} {rev:?}");
                }
            }
        }
        // c large: B is captured at once; the difference is only the
        // off-state generation at E = 0 (a relative 1e-4 at most).
        let m = RecoveryModel::new(1.0e13).unwrap();
        let zero = cycle(&m, e, 0.0, T_ON, 1.0e-10).mean_cell_lifetime();
        let bip = cycle(&m, e, -e, T_ON, 1.0e-10).mean_cell_lifetime();
        assert!((bip / zero - 1.0).abs() < 1.0e-3);
    }
}

#[test]
fn recovery_off_gives_the_duty_cycle_identity() {
    let model = RecoveryModel::new(1.0e11).unwrap().with_recovery(false);
    let k_ab = model.rates(1.0e9, T).k_ab;
    let dc = cycle(&model, 1.0e9, 0.0, 1.0e-6, 0.0);
    assert!((dc.mean_cell_lifetime() * k_ab - 1.0).abs() < 1.0e-9);
    for duty in [0.1, 0.5, 0.9] {
        let p = cycle(&model, 1.0e9, 0.0, duty * 1.0e-6, (1.0 - duty) * 1.0e-6);
        let (a, b) = (t_bds(&p, 3), t_bds(&dc, 3));
        for (x, y) in a.iter().zip(&b) {
            assert!((x * duty / y - 1.0).abs() < 1.0e-3, "duty {duty}");
        }
    }
}

#[test]
fn refuses_without_time_scale_separation() {
    let model = RecoveryModel::new(1.0).unwrap().with_recovery(false);
    let s = RecoveryStress::new(1.0e-9, 0.5, 1.0e9, 0.0, T).unwrap();
    assert!(matches!(
        Cycle::new(&model, &s),
        Err(CycleError::NoSeparation { .. })
    ));
    assert!(RecoveryModel::new(0.0).is_err());
    assert!(RecoveryStress::new(1.0, 0.0, 1.0, 0.0, T).is_err());
}

#[test]
fn hazard_and_its_inverse_agree() {
    let model = RecoveryModel::new(1.0e8).unwrap();
    let c = cycle(&model, 1.0e9, -1.0e9, T_ON, 3.0e-11);
    for e in [1.0e-3, 0.5, 2.0, 30.0] {
        let t = c.invert(e);
        assert!((c.cumulative_hazard(t) / e - 1.0).abs() < 1.0e-9, "{e}");
    }
    // Continuous across the period edge.
    let p = T_ON + 3.0e-11;
    let (below, above) = (
        c.cumulative_hazard(p * (1.0 - 1e-12)),
        c.cumulative_hazard(p),
    );
    assert!((above / below - 1.0).abs() < 1.0e-9);
}

#[test]
fn recovery_draws_use_a_derived_seed() {
    assert_ne!(derived_seed(1), 1);
    assert_ne!(derived_seed(1), derived_seed(2));
}

#[test]
fn bit_identical_on_1_2_and_8_threads() {
    let model = RecoveryModel::new(1.0e8).unwrap();
    let c = cycle(&model, 1.0e9, 0.0, T_ON, 1.0e-10);
    assert_f64_bits_identical_across_threads(|| t_bds(&c, 11));
}
