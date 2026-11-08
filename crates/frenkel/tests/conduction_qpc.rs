//! Trend tests for the post-breakdown spot (#16): the quantum point contact
//! of `docs/design/m4-conduction.md` section 3.1 and the `Qpc`/`Ohmic` branch
//! choice of section 3.2.
//!
//! Every reference value is computed here from the closed form or from
//! `G0 = 2 q^2 / h` with `q` and `h = 2 pi hbar` from `frenkel::constants`,
//! never from a simulator. All parameter values are illustrative and
//! `assumed` (provenance row in `docs/data-provenance.md`).

use std::f64::consts::PI;

use frenkel::conduction::qpc::{
    ohmic_current, BranchThreshold, QpcError, QuantumPointContact, SpotBranch, CONDUCTANCE_QUANTUM,
    CONDUCTANCE_QUANTUM_REL_TOL, ZERO_BIAS_ALPHA_PER_EV, ZERO_BIAS_MODES, ZERO_BIAS_REL_TOL,
    ZERO_BIAS_U, ZERO_BIAS_X,
};
use frenkel::constants::{ELEMENTARY_CHARGE, HBAR};
use frenkel::parameter::{Parameter, Source, UnitMismatch};

fn q() -> f64 {
    ELEMENTARY_CHARGE.value()
}

/// `G0 = 2 q^2 / h`, computed independently of the library constant.
fn g0() -> f64 {
    let h = 2.0 * PI * HBAR.value();
    2.0 * q() * q() / h
}

fn sigma(x: f64) -> f64 {
    1.0 / (1.0 + (-x).exp())
}

/// A contact with `N` modes, curvature `alpha_per_ev` (1/eV) and
/// `x = alpha (E_F - Phi)`; `phi_rel = -x / alpha`.
fn contact(n: f64, alpha_per_ev: f64, x: f64) -> QuantumPointContact {
    let alpha = alpha_per_ev / q();
    QuantumPointContact::new(
        Parameter::new(n, "1", Source::Assumed, None),
        Parameter::new(-x / alpha, "J", Source::Assumed, None),
        Parameter::new(alpha, "1/J", Source::Assumed, None),
    )
    .unwrap()
}

/// The contact voltage at which `u = alpha q V / 2` takes the given value.
fn volts_for_u(alpha_per_ev: f64, u: f64) -> f64 {
    2.0 * u / alpha_per_ev
}

const ALPHA: f64 = ZERO_BIAS_ALPHA_PER_EV; // 1/eV, illustrative

#[test]
fn qpc_conductance_quantum_matches_two_q_squared_over_h() {
    assert!((CONDUCTANCE_QUANTUM.value() / g0() - 1.0).abs() < CONDUCTANCE_QUANTUM_REL_TOL);
    assert!(!CONDUCTANCE_QUANTUM.is_assumed());
}

#[test]
fn qpc_zero_bias_conductance_is_n_g0_sigma() {
    // I(V)/V at u = 1e-6 differs from the slope at 0 by O(u^2) relative.
    let tol = ZERO_BIAS_REL_TOL;
    for &n in &ZERO_BIAS_MODES {
        for &x in &ZERO_BIAS_X {
            let c = contact(n, ALPHA, x);
            let expected = n * g0() * sigma(x);
            let v = volts_for_u(ALPHA, ZERO_BIAS_U);
            let g = c.current(v).unwrap() / v;
            assert!(
                (g / expected - 1.0).abs() < tol,
                "N={n} x={x}: {g} vs {expected}"
            );
            let g_api = c.zero_bias_conductance();
            assert!((g_api / expected - 1.0).abs() < 1e-14, "N={n} x={x}");
        }
    }
    // Open barrier, alpha (E_F - Phi) large and positive: exactly N G0 to
    // rounding (sigma(40) = 1 - 4e-18).
    for &n in &[1.0, 2.0, 3.0] {
        let c = contact(n, ALPHA, 40.0);
        let v = volts_for_u(ALPHA, 1e-6);
        let g = c.current(v).unwrap() / v;
        assert!((g / (n * g0()) - 1.0).abs() < 1e-12, "N={n}: {g}");
    }
}

#[test]
fn qpc_conductance_staircase_steps_by_g0_per_mode() {
    // A sharp barrier: alpha = 1e4 per eV, so 1/alpha = 0.1 meV. Sweep
    // phi_rel = Phi - E_F through zero; G/G0 goes from 0 to N with a 10-90%
    // width of 2 ln 9 / alpha.
    let alpha_ev = 1e4;
    let alpha = alpha_ev / q();
    let v = volts_for_u(alpha_ev, 1e-7);
    let g_over_g0 = |n: f64, phi_rel: f64| {
        let c = QuantumPointContact::new(
            Parameter::new(n, "1", Source::Assumed, None),
            Parameter::new(phi_rel, "J", Source::Assumed, None),
            Parameter::new(alpha, "1/J", Source::Assumed, None),
        )
        .unwrap();
        c.current(v).unwrap() / v / g0()
    };
    let width = 2.0 * 9f64.ln() / alpha; // J
    for &n in &[1.0, 2.0, 3.0] {
        // Closed (barrier 30/alpha above E_F) and open (30/alpha below).
        assert!(g_over_g0(n, 30.0 / alpha) < n * 1e-12);
        assert!((g_over_g0(n, -30.0 / alpha) - n).abs() < n * 1e-9);
        // Mid-step and the 10% and 90% points.
        assert!((g_over_g0(n, 0.0) - n / 2.0).abs() < n * 1e-9);
        assert!((g_over_g0(n, width / 2.0) - 0.1 * n).abs() < n * 1e-9);
        assert!((g_over_g0(n, -width / 2.0) - 0.9 * n).abs() < n * 1e-9);
        // The sweep is monotone: G rises as the barrier drops.
        let mut last = -1.0;
        for k in -40..=40 {
            let g = g_over_g0(n, -f64::from(k) * 0.5 / alpha);
            assert!(g > last, "N={n} k={k}");
            last = g;
        }
    }
    // Each mode adds one G0 to the open conductance.
    let open = |n| g_over_g0(n, -30.0 / alpha);
    assert!((open(2.0) - open(1.0) - 1.0).abs() < 1e-9);
    assert!((open(3.0) - open(2.0) - 1.0).abs() < 1e-9);
}

#[test]
fn qpc_iv_is_exactly_odd_and_zero_at_zero() {
    for &x in &[-30.0, -8.0, -1.0, 0.0, 2.0, 30.0] {
        let c = contact(2.0, ALPHA, x);
        assert_eq!(c.current(0.0).unwrap(), 0.0);
        assert_eq!(c.current(-0.0).unwrap(), 0.0);
        for k in 1..=300 {
            let v = f64::from(k) * 0.01;
            let i = c.current(v).unwrap();
            assert!(i > 0.0);
            assert_eq!(
                c.current(-v).unwrap().to_bits(),
                (-i).to_bits(),
                "x={x} v={v}"
            );
        }
    }
}

#[test]
fn qpc_iv_is_strictly_increasing() {
    for &x in &[-20.0, -10.0, -2.0, 0.0, 3.0, 15.0, 40.0] {
        let c = contact(1.0, ALPHA, x);
        let mut last = f64::NEG_INFINITY;
        for k in -500..=500 {
            let v = f64::from(k) * 0.004;
            let i = c.current(v).unwrap();
            assert!(i > last, "x={x} v={v}: {i} <= {last}");
            last = i;
        }
    }
}

#[test]
fn qpc_deep_barrier_is_superlinear() {
    // alpha (E_F - Phi) = -10 <= -8: the differential conductance rises with
    // |V| on both sides.
    let c = contact(1.0, ALPHA, -10.0);
    let h = 1e-5;
    let dg = |v: f64| (c.current(v + h).unwrap() - c.current(v - h).unwrap()) / (2.0 * h);
    let mut last = dg(0.0);
    for k in 1..=10 {
        let v = f64::from(k) * 0.05;
        let (gp, gn) = (dg(v), dg(-v));
        assert!(gp > last * 1.01, "v={v}: {gp} vs {last}");
        assert!(
            (gn / gp - 1.0).abs() < 1e-6,
            "even differential conductance"
        );
        last = gp;
    }
    // And the chord conductance I/V rises too.
    let chord = |v: f64| c.current(v).unwrap() / v;
    assert!(chord(0.5) > 2.0 * chord(0.05));
}

#[test]
fn qpc_open_barrier_tends_to_ohmic_n_g0() {
    // x = 40, u up to 5: the window stays far below the barrier top's
    // opposite side, and I = N G0 V to within e^{-(x-u)}.
    for &n in &[1.0, 3.0] {
        let c = contact(n, ALPHA, 40.0);
        for k in 1..=10 {
            let v = f64::from(k) * 0.05;
            let i = c.current(v).unwrap();
            assert!((i / (n * g0() * v) - 1.0).abs() < 1e-12, "N={n} v={v}");
        }
    }
    // Ohmic-like versus superlinear: the chord conductance of an open
    // barrier is flat, that of a deep one is not.
    let open = contact(1.0, ALPHA, 40.0);
    let ratio_open = (open.current(0.5).unwrap() / 0.5) / (open.current(0.05).unwrap() / 0.05);
    assert!((ratio_open - 1.0).abs() < 1e-12);
}

/// The `sinh` form of design note 3.1 with the mapping settled in #37:
/// `I0 = (4 q N / (h alpha)) e^x`, `alpha_V = alpha q / 2`.
fn sinh_form(n: f64, alpha_per_ev: f64, x: f64, v: f64) -> f64 {
    let alpha = alpha_per_ev / q();
    let h = 2.0 * PI * HBAR.value();
    let i0 = 4.0 * q() * n / (h * alpha) * x.exp();
    i0 * (alpha * q() / 2.0 * v).sinh()
}

#[test]
fn qpc_sinh_limit_matches_design_note_check_values() {
    let n = 1.0;
    let rel = |x: f64, u: f64| {
        let v = volts_for_u(ALPHA, u);
        let landauer = contact(n, ALPHA, x).current(v).unwrap();
        sinh_form(n, ALPHA, x, v) / landauer - 1.0
    };
    // Deep tunnelling: relative error first order in e^{x+u}, the leading
    // term being e^{x+u} / 2 for e^{-2u} << 1.
    let e1 = rel(-8.0, 2.0);
    let e2 = rel(-8.0, 5.0);
    eprintln!("sinh limit: x=-8,u=2 rel err {e1:.6e}; x=-8,u=5 rel err {e2:.6e}");
    for (e, x, u) in [(e1, -8.0f64, 2.0f64), (e2, -8.0, 5.0)] {
        let first_order = (x + u).exp() / 2.0;
        assert!(e > 0.0);
        assert!(
            (e / first_order - 1.0).abs() < 0.05,
            "x={x} u={u}: {e} vs {first_order}"
        );
    }
    // The note's figures: about 0.1% and 2.5%.
    assert!(e1 > 0.001 && e1 < 0.0015, "{e1}");
    assert!(e2 > 0.024 && e2 < 0.026, "{e2}");
    // Far below the barrier the two agree closely.
    assert!(rel(-20.0, 1.0).abs() < 1e-8);
    // Once the window reaches the barrier they diverge: about 6.7 at x=0, u=3.
    let ratio = rel(0.0, 3.0) + 1.0;
    eprintln!("sinh/Landauer at x=0,u=3: {ratio:.6}");
    assert!(ratio > 6.6 && ratio < 6.8, "{ratio}");
}

#[test]
fn qpc_edge_cases() {
    // N = 0 gives exactly zero current.
    let c = contact(0.0, ALPHA, -1.0);
    for &v in &[-1.0, 0.0, 0.3, 50.0] {
        assert_eq!(c.current(v).unwrap(), 0.0);
    }
    // Very large |alpha (E_F - Phi)|: no overflow, no NaN, right limits.
    for &x in &[-1e5, -800.0, 800.0, 1e5] {
        let c = contact(1.0, ALPHA, x);
        for &v in &[-10.0, -1e-9, 1e-9, 1.0, 10.0] {
            let i = c.current(v).unwrap();
            assert!(
                i.is_finite() && (i == 0.0 || i.signum() == v.signum()),
                "x={x} v={v}: {i}"
            );
        }
    }
    let open = contact(1.0, ALPHA, 1e5);
    assert!((open.current(1.0).unwrap() / g0() - 1.0).abs() < 1e-12);
    assert_eq!(contact(1.0, ALPHA, -1e5).current(1.0).unwrap(), 0.0);
    // Non-finite voltage.
    let c = contact(1.0, ALPHA, 0.0);
    assert!(matches!(
        c.current(f64::NAN),
        Err(QpcError::InvalidVoltage(_))
    ));
    assert!(matches!(
        c.current(f64::INFINITY),
        Err(QpcError::InvalidVoltage(_))
    ));
}

#[test]
fn qpc_parameters_are_validated() {
    let p = |v, u| Parameter::new(v, u, Source::Assumed, None);
    let ok = QuantumPointContact::new(p(1.0, "1"), p(0.0, "J"), p(1e20, "1/J")).unwrap();
    assert!(ok.modes().is_assumed() && ok.phi_rel().is_assumed() && ok.alpha().is_assumed());
    assert!(matches!(
        QuantumPointContact::new(p(-1.0, "1"), p(0.0, "J"), p(1e20, "1/J")),
        Err(QpcError::InvalidModes(_))
    ));
    for a in [0.0, -1e20] {
        assert!(matches!(
            QuantumPointContact::new(p(1.0, "1"), p(0.0, "J"), p(a, "1/J")),
            Err(QpcError::InvalidCurvature(_))
        ));
    }
    assert!(matches!(
        QuantumPointContact::new(p(1.0, "1"), p(0.1, "eV"), p(1e20, "1/J")),
        Err(QpcError::WrongUnit(UnitMismatch {
            name: "phi_rel",
            ..
        }))
    ));
    assert!(matches!(
        QuantumPointContact::new(p(1.0, "1"), p(0.0, "J"), p(20.0, "1/eV")),
        Err(QpcError::WrongUnit(UnitMismatch { name: "alpha", .. }))
    ));
}

#[test]
fn qpc_branch_selector_at_the_cutoff() {
    for &g_c in &[0.5, 1.0, 3.7] {
        let cut = BranchThreshold::new(Parameter::new(g_c, "1", Source::Assumed, None)).unwrap();
        assert!(cut.g_c().is_assumed());
        let threshold = cut.conductance();
        assert!((threshold / (g_c * g0()) - 1.0).abs() < 1e-15);
        assert_eq!(cut.select(threshold.next_down()).unwrap(), SpotBranch::Qpc);
        // The exact boundary selects Ohmic.
        assert_eq!(cut.select(threshold).unwrap(), SpotBranch::Ohmic);
        assert_eq!(cut.select(threshold.next_up()).unwrap(), SpotBranch::Ohmic);
        assert_eq!(cut.select(0.0).unwrap(), SpotBranch::Qpc);
        assert_eq!(cut.select(1e3).unwrap(), SpotBranch::Ohmic);
        for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY, -1e-30] {
            assert!(matches!(
                cut.select(bad),
                Err(QpcError::InvalidSpotConductance(_))
            ));
        }
    }
    for bad in [0.0, -1.0] {
        assert!(matches!(
            BranchThreshold::new(Parameter::new(bad, "1", Source::Assumed, None)),
            Err(QpcError::InvalidCutoff(_))
        ));
    }
    assert!(matches!(
        BranchThreshold::new(Parameter::new(1.0, "S", Source::Assumed, None)),
        Err(QpcError::WrongUnit(UnitMismatch { name: "g_c", .. }))
    ));
}

#[test]
fn qpc_ohmic_branch_is_v_over_r() {
    for &r in &[1e2, 12_906.4, 1e6] {
        for &v in &[-1.0, 0.0, 0.25, 3.0] {
            assert_eq!(ohmic_current(r, v).unwrap(), v / r);
        }
    }
    for bad in [0.0, -5.0, f64::NAN, f64::INFINITY] {
        assert!(matches!(
            ohmic_current(bad, 1.0),
            Err(QpcError::InvalidSpotResistance(_))
        ));
    }
    assert!(matches!(
        ohmic_current(1e3, f64::NAN),
        Err(QpcError::InvalidVoltage(_))
    ));
    assert!(matches!(
        ohmic_current(f64::MIN_POSITIVE, f64::MAX),
        Err(QpcError::NonFiniteResult)
    ));
}
