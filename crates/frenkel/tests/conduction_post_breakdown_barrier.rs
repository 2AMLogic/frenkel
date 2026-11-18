//! Invariants of the series path-plus-barrier spot law (#590, Stages 1-2).
//! The tables are synthetic analytic fixtures labelled `assumed`; they are
//! not measurements and carry no material meaning.

use frenkel::conduction::post_breakdown::{BarrierTable, PathBarrierSpot, PostBreakdownError};
use frenkel::conduction::qpc::ohmic_current;

const R: f64 = 2.0e3;

/// `I = i0 sinh(v / vs)` on `[-vmax, vmax]`: odd.
fn odd_table() -> BarrierTable {
    let pts = (-20..=20)
        .map(|k| {
            let v = f64::from(k) * 0.05;
            (v, 1.0e-6 * (v / 0.3).sinh())
        })
        .collect();
    BarrierTable::new(pts, "assumed: synthetic sinh fixture", 0.1).unwrap()
}

/// A diode-like asymmetric table: `I = i0 (exp(v/vs) - 1)`.
fn diode_table() -> BarrierTable {
    let pts = (-20..=20)
        .map(|k| {
            let v = f64::from(k) * 0.05;
            (v, 1.0e-6 * ((v / 0.3).exp() - 1.0))
        })
        .collect();
    BarrierTable::new(pts, "assumed: synthetic diode fixture", 0.1).unwrap()
}

#[test]
fn symmetric_parameters_give_an_odd_iv() {
    let s = PathBarrierSpot::new(R, Some(odd_table())).unwrap();
    for &v in &[0.013, 0.2, 0.77, 0.95] {
        let (p, m) = (s.at(v).unwrap(), s.at(-v).unwrap());
        assert!(
            (p.current + m.current).abs() <= 1e-12 * p.current.abs(),
            "v={v}"
        );
    }
}

#[test]
fn asymmetric_barrier_rectifies() {
    let s = PathBarrierSpot::new(R, Some(diode_table())).unwrap();
    let r = s.polarity_report(0.8).unwrap();
    assert!(r.plus.current > 0.0 && r.minus.current < 0.0);
    assert!(r.ratio.unwrap() > 5.0, "ratio {:?}", r.ratio);
    assert_eq!(
        r.provenance.as_deref(),
        Some("assumed: synthetic diode fixture")
    );
    assert_eq!(r.rel_uncertainty, Some(0.1));
}

#[test]
fn no_barrier_is_the_ohmic_limit_exactly() {
    let s = PathBarrierSpot::new(R, None).unwrap();
    for &v in &[-3.0, -0.1, 0.0, 0.5, 9.0] {
        let p = s.at(v).unwrap();
        assert_eq!(p.current, ohmic_current(R, v).unwrap());
        assert_eq!(p.v_barrier, 0.0);
        assert_eq!(p.power_barrier, 0.0);
    }
}

#[test]
fn a_nearly_transparent_barrier_approaches_the_ohmic_limit() {
    // 1 mohm barrier: I_b = v_b / 1e-3.
    let pts = vec![(-1.0e-3, -1.0), (0.0, 0.0), (1.0e-3, 1.0)];
    let t = BarrierTable::new(pts, "assumed: near-short fixture", 0.0).unwrap();
    let s = PathBarrierSpot::new(R, Some(t)).unwrap();
    let p = s.at(1.0).unwrap();
    assert!((p.current / ohmic_current(R, 1.0).unwrap() - 1.0).abs() < 1e-6);
}

#[test]
fn swapping_electrodes_and_bias_mirrors_the_result() {
    let s = PathBarrierSpot::new(R, Some(diode_table())).unwrap();
    let m = s.mirrored();
    for &v in &[0.05, 0.4, 0.9] {
        let (a, b) = (s.at(v).unwrap(), m.at(-v).unwrap());
        assert!((a.current + b.current).abs() <= 1e-12 * a.current.abs());
        assert!((a.v_barrier + b.v_barrier).abs() <= 1e-12 * a.v_barrier.abs());
    }
}

#[test]
fn zero_bias_carries_no_current() {
    for t in [odd_table(), diode_table()] {
        let p = PathBarrierSpot::new(R, Some(t)).unwrap().at(0.0).unwrap();
        assert_eq!(p.current, 0.0);
        assert_eq!(p.power_path + p.power_barrier, 0.0);
    }
}

#[test]
fn continuity_division_and_energy_balance() {
    let s = PathBarrierSpot::new(R, Some(diode_table())).unwrap();
    for &v in &[-0.95, -0.3, 0.02, 0.6, 1.0] {
        let p = s.at(v).unwrap();
        // Voltage division: the elements add up to the terminal voltage.
        assert!((p.v_path + p.v_barrier - v).abs() <= 1e-12 * v.abs());
        // Continuity: the path current is the table current at v_barrier.
        assert!((p.v_path / R - p.current).abs() <= 1e-12 * p.current.abs());
        // Energy: elements dissipate what the source supplies.
        let supplied = p.current * v;
        assert!((p.power_path + p.power_barrier - supplied).abs() <= 1e-12 * supplied.abs());
        // Passive: no element supplies power.
        assert!(p.power_path >= 0.0 && p.power_barrier >= 0.0);
        assert!(p.barrier_in_range && p.path_in_range);
    }
}

#[test]
fn leaving_the_table_is_an_error_not_an_extrapolation() {
    let s = PathBarrierSpot::new(R, Some(odd_table())).unwrap();
    assert!(matches!(
        s.at(50.0),
        Err(PostBreakdownError::OutOfDomain { .. })
    ));
    assert!(matches!(
        s.at(-50.0),
        Err(PostBreakdownError::OutOfDomain { .. })
    ));
    assert!(matches!(
        s.polarity_report(50.0),
        Err(PostBreakdownError::OutOfDomain { .. })
    ));
}

#[test]
fn invalid_inputs_are_refused() {
    assert!(matches!(
        PathBarrierSpot::new(0.0, None),
        Err(PostBreakdownError::InvalidPathResistance(_))
    ));
    let s = PathBarrierSpot::new(R, None).unwrap();
    assert!(matches!(
        s.at(f64::NAN),
        Err(PostBreakdownError::InvalidVoltage(_))
    ));
    let bad = |pts: Vec<(f64, f64)>| BarrierTable::new(pts, "x", 0.0).unwrap_err();
    assert!(matches!(
        bad(vec![(0.0, 0.0)]),
        PostBreakdownError::TableTooShort(1)
    ));
    assert!(matches!(
        bad(vec![(0.0, 0.0), (0.0, 1.0)]),
        PostBreakdownError::VoltagesNotIncreasing
    ));
    assert!(matches!(
        bad(vec![(-1.0, 1.0), (0.0, 0.0), (1.0, 2.0)]),
        PostBreakdownError::CurrentsNotIncreasing
    ));
    assert!(matches!(
        bad(vec![(0.5, 1.0), (1.0, 2.0)]),
        PostBreakdownError::NoEquilibriumPoint
    ));
    assert!(matches!(
        bad(vec![(0.0, 0.0), (f64::NAN, 2.0)]),
        PostBreakdownError::NonFiniteEntry
    ));
    assert!(matches!(
        BarrierTable::new(vec![(0.0, 0.0), (1.0, 1.0)], " ", 0.0),
        Err(PostBreakdownError::EmptyProvenance)
    ));
    assert!(matches!(
        BarrierTable::new(vec![(0.0, 0.0), (1.0, 1.0)], "x", -1.0),
        Err(PostBreakdownError::InvalidUncertainty(_))
    ));
}
