//! Per-cell hazard weights (issue #754): `Problem::with_cell_weights`
//! multiplies the rate of each cell by its weight, on the per-cell hazards
//! path.
//!
//! References, all computed in the test: a map that is all `1` is the run
//! without one; a uniform weight `w` divides every sample's time by `w`; on
//! a single column every cell fires at `E_i / (w_i r_i)`, its variate over
//! its weighted rate, read from the event list. The rate law is the test
//! stub `rate = 2 (E / 1e9)^n` per second, not a physics model; every
//! constant is illustrative and `assumed`.

mod common;

use common::{field_power, lattice};
use frenkel::constants::ELEMENTARY_CHARGE;
use frenkel::initial_defects::{DefectKind, InitialDefects};
use frenkel::integrator::{
    run, run_sample_with_events, variate, ConstantStress, IntegratorError, Path, Problem, Stress,
    StressFailure,
};
use frenkel::integrator_validation::{hot_spot, thermochemical, FieldRamp, Rising, Step};
use frenkel::kinetics::injection_energy::InjectionEnergy;
use frenkel::kinetics::{Drive, GenerationRate};
use frenkel::lattice::NeighbourRule;
use frenkel::testing::within_ref as close;

const SEED: u64 = 754;

fn constant() -> ConstantStress {
    ConstantStress(Drive::new(400.0).with_field(1.0e9))
}

#[test]
fn a_map_of_ones_is_no_map_bit_for_bit() {
    let law = field_power(4.0);
    let l = lattice(4, 3);
    let stress = constant();
    let plain = Problem::new(l, NeighbourRule::Face, &law, &stress).unwrap();
    assert_eq!(plain.path(), Path::TimeChange);
    let ones = vec![1.0; l.cell_count() as usize];
    let ones = plain.with_cell_weights(&ones).unwrap();
    assert_eq!(ones.path(), Path::TimeChange);
    assert!(!format!("{ones:?}").contains("CellWeights"));
    assert_eq!(
        run(&plain, SEED, 0, 32).unwrap(),
        run(&ones, SEED, 0, 32).unwrap()
    );
}

#[test]
fn clearing_weights_restores_the_path_for_the_remaining_options() {
    let l = lattice(1, 2);
    let law = field_power(4.0);
    let stress = constant();
    let plain = Problem::new(l, NeighbourRule::Face, &law, &stress).unwrap();
    let weighted = plain.with_cell_weights(&[2.0, 2.0]).unwrap();
    let cleared = weighted.with_cell_weights(&[1.0, 1.0]).unwrap();
    assert_eq!(cleared.path(), Path::TimeChange);
    let initial = InitialDefects::cells(DefectKind::NeutralTrap, vec![0]);
    let seeded = plain.with_initial_defects(&initial).unwrap();
    let cleared_seeded = cleared.with_initial_defects(&initial).unwrap();
    assert_eq!(
        run(&cleared_seeded, SEED, 0, 32).unwrap(),
        run(&seeded, SEED, 0, 32).unwrap()
    );

    let drives = [stress.0, stress.0.with_field(2.0e9)];
    let mapped = plain.with_cell_drives(&drives).unwrap();
    let cleared_mapped = weighted
        .with_cell_drives(&drives)
        .unwrap()
        .with_cell_weights(&[1.0, 1.0])
        .unwrap();
    assert_eq!(cleared_mapped.path(), Path::PerCellHazards);
    assert_eq!(
        run(&cleared_mapped, SEED, 0, 32).unwrap(),
        run(&mapped, SEED, 0, 32).unwrap()
    );
}

#[test]
fn a_weighted_cell_stops_before_firing_when_the_initial_stress_fails() {
    struct NoOperatingPoint;

    impl Stress for NoOperatingPoint {
        fn drive(&self, _time: f64, _defects: u32) -> Drive {
            Drive::new(400.0).with_field(5.0e8)
        }

        fn try_drive_at(&self, time: f64, defects: &[u32]) -> Result<Drive, StressFailure> {
            assert_eq!(time, 0.0);
            assert!(defects.is_empty());
            Err(StressFailure::NoOperatingPoint { defects: 0 })
        }

        fn is_piecewise_constant(&self) -> bool {
            true
        }

        fn is_state_dependent(&self) -> bool {
            true
        }
    }

    let law = thermochemical();
    let plain = Problem::new(lattice(1, 1), NeighbourRule::Face, &law, &NoOperatingPoint).unwrap();
    let weighted = plain.with_cell_weights(&[2.0]).unwrap();
    assert_eq!(weighted.path(), Path::PerCellHazards);
    let (result, events) = run_sample_with_events(&weighted, SEED, 0);
    assert_eq!(
        result.stress_failure,
        Some(StressFailure::NoOperatingPoint { defects: 0 })
    );
    assert_eq!(result.defects, 0);
    assert_eq!(result.t_bd, None);
    assert!(events.is_empty());
}

struct InjectionStep {
    before: Drive,
    after: Drive,
}

impl Stress for InjectionStep {
    fn drive(&self, _time: f64, defects: u32) -> Drive {
        if defects == 0 {
            self.before
        } else {
            self.after
        }
    }

    fn is_piecewise_constant(&self) -> bool {
        true
    }

    fn is_state_dependent(&self) -> bool {
        true
    }
}

#[test]
fn a_weighted_hazard_refreshes_when_flux_or_carrier_energy_changes() {
    let law = InjectionEnergy::new();
    let l = lattice(1, 2);
    let before = Drive::new(413.15)
        .with_injected_flux(1.0e24)
        .with_carrier_energy(3.0 * ELEMENTARY_CHARGE.value());
    for after in [
        before.with_injected_flux(0.0),
        before.with_carrier_energy(0.0),
    ] {
        let stress = InjectionStep { before, after };
        let plain = Problem::new(l, NeighbourRule::Face, &law, &stress).unwrap();
        let weighted = plain.with_cell_weights(&[2.0, 2.0]).unwrap();
        let (result, events) = run_sample_with_events(&weighted, SEED, 0);
        let (_, plain_events) = run_sample_with_events(&plain, SEED, 0);
        assert_eq!(result.t_bd, None, "{after:?}");
        assert_eq!(events.len(), 1);
        assert_eq!(events[0].cell, plain_events[0].cell);
        assert!(close(events[0].time * 2.0, plain_events[0].time, 1.0e-13));
        assert_eq!(
            weighted.with_cell_weights(&[1.0, 1.0]).unwrap().path(),
            Path::NextReaction
        );
    }
}

#[test]
fn a_uniform_weight_runs_the_clock_faster_by_itself() {
    let law = field_power(4.0);
    let l = lattice(5, 2);
    let w = 2.5;
    let weights = vec![w; l.cell_count() as usize];
    // Under a constant stress the weighted hazard is `w` times the plain
    // one at every time, so every sample's time divides by `w`.
    let stress = constant();
    let plain = Problem::new(l, NeighbourRule::Face, &law, &stress).unwrap();
    let weighted = plain.with_cell_weights(&weights).unwrap();
    assert_eq!(weighted.path(), Path::PerCellHazards);
    assert!(format!("{weighted:?}").contains("CellWeights"));
    let a = run(&plain, SEED, 0, 64).unwrap();
    let b = run(&weighted, SEED, 0, 64).unwrap();
    assert!(a.iter().all(|r| r.t_bd.is_some()));
    for (x, y) in a.iter().zip(&b) {
        // The same variates reach the same cell in the same order; only
        // the clock runs `w` times faster.
        assert_eq!(x.defects, y.defects);
        assert_eq!(x.last_defect, y.last_defect);
        assert!(
            close(y.t_bd.unwrap() * w, x.t_bd.unwrap(), 1.0e-12),
            "{} vs {}",
            y.t_bd.unwrap() * w,
            x.t_bd.unwrap()
        );
    }
    // Across a breakpoint the weighted cumulative hazard is still `w` times
    // the plain one, segment by segment; the times no longer divide by `w`.
    let (tau, g1, g2) = (3.0e-10, 2.0, 2.0 * 16.0);
    let step = Step {
        a: Drive::new(400.0).with_field(1.0e9),
        b: Drive::new(400.0).with_field(2.0e9),
        at: [tau],
    };
    let gamma = |t: f64| {
        if t < tau {
            g1 * t
        } else {
            g1 * tau + g2 * (t - tau)
        }
    };
    let plain = Problem::new(l, NeighbourRule::Face, &law, &step).unwrap();
    let weighted = plain.with_cell_weights(&weights).unwrap();
    assert_eq!(weighted.path(), Path::PerCellHazards);
    let a = run(&plain, SEED, 0, 64).unwrap();
    let b = run(&weighted, SEED, 0, 64).unwrap();
    assert!(a.iter().any(|r| r.t_bd.unwrap() > tau) && b.iter().any(|r| r.t_bd.unwrap() > tau));
    for (x, y) in a.iter().zip(&b) {
        assert_eq!(x.defects, y.defects);
        assert_eq!(x.last_defect, y.last_defect);
        assert!(
            close(w * gamma(y.t_bd.unwrap()), gamma(x.t_bd.unwrap()), 1.0e-12),
            "{} vs {}",
            w * gamma(y.t_bd.unwrap()),
            gamma(x.t_bd.unwrap())
        );
    }
}

#[test]
fn a_column_fires_each_cell_at_its_variate_over_its_weighted_rate() {
    // One column of four cells at one field: every rate is 2 /s before the
    // weight, and the column breaks down at its fourth (last) event.
    let law = field_power(1.0);
    let l = lattice(1, 4);
    let weights = [1.0, 2.0, 0.5, 4.0];
    let stress = constant();
    let p = Problem::new(l, NeighbourRule::Face, &law, &stress)
        .unwrap()
        .with_cell_weights(&weights)
        .unwrap();
    assert_eq!(p.path(), Path::PerCellHazards);
    let rate = law.rate(&stress.drive(0.0, 0));
    assert_eq!(rate, 2.0);
    for sample in 0..16 {
        let (r, events) = run_sample_with_events(&p, SEED, sample);
        assert_eq!(r.t_bd, Some(events[3].time));
        let mut want: Vec<(f64, u32)> = (0..4u32)
            .map(|c| (variate(SEED, sample, c) / (weights[c as usize] * rate), c))
            .collect();
        want.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
        assert_eq!(events.len(), 4);
        for (e, (t, c)) in events.iter().zip(want) {
            assert_eq!(e.cell, c);
            assert!(close(e.time, t, 1.0e-13), "{} vs {t}", e.time);
        }
    }
}

#[test]
fn bad_weight_maps_are_typed_errors() {
    let law = field_power(4.0);
    let l = lattice(3, 2);
    let n = l.cell_count() as usize;
    let stress = constant();
    let p = Problem::new(l, NeighbourRule::Face, &law, &stress).unwrap();
    assert!(matches!(
        p.with_cell_weights(&vec![1.0; n - 1]),
        Err(IntegratorError::CellWeightCount { expected, found })
            if expected == n && found == n - 1
    ));
    for bad in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        let mut weights = vec![1.0; n];
        weights[4] = bad;
        assert!(matches!(
            p.with_cell_weights(&weights),
            Err(IntegratorError::BadCellWeight { cell, value })
                if cell == 4 && (value == bad || (bad.is_nan() && value.is_nan()))
        ));
    }
    // A ramp takes no weight map that is not all `1`; one that is all `1`
    // changes nothing.
    let ramp = FieldRamp::new(1.0e9, 1.0e9);
    let p = Problem::new(l, NeighbourRule::Face, &law, &ramp).unwrap();
    assert_eq!(p.path(), Path::TimeChange);
    assert_eq!(
        p.with_cell_weights(&vec![2.0; n]).unwrap_err(),
        IntegratorError::CellWeightsStress
    );
    let ones = vec![1.0; n];
    assert_eq!(p.with_cell_weights(&ones).unwrap().path(), Path::TimeChange);
    // The binned selection reads no weight per cell: refused in either order.
    let temps = hot_spot(&l);
    let thermo = thermochemical();
    let state = Rising {
        cells: l.cell_count(),
        e0: 6.0e8,
    };
    let binned = Problem::new(l, NeighbourRule::Face, &thermo, &state)
        .unwrap()
        .with_temperatures(&temps)
        .unwrap()
        .with_binned_selection()
        .unwrap();
    assert_eq!(binned.path(), Path::BinnedHazards);
    assert_eq!(
        binned.with_cell_weights(&vec![2.0; n]).unwrap_err(),
        IntegratorError::CellWeightsPath(Path::BinnedHazards)
    );
    let weights = vec![2.0; n];
    let weighted = Problem::new(l, NeighbourRule::Face, &thermo, &state)
        .unwrap()
        .with_temperatures(&temps)
        .unwrap()
        .with_cell_weights(&weights)
        .unwrap();
    // A state-dependent piecewise-constant stress takes the weights, and
    // refreshes the weighted rates at every event.
    assert_eq!(weighted.path(), Path::PerCellHazards);
    assert_eq!(
        weighted.with_binned_selection().unwrap_err(),
        IntegratorError::CellWeightsPath(Path::BinnedHazards)
    );
}
