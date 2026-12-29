//! Trend tests for the post-breakdown spot (#16): the quantum point contact
//! of `docs/design/m4-conduction.md` section 3.1 and the `Qpc`/`Ohmic` branch
//! choice of section 3.2; and its opt-in coupling to a grown conductance
//! (#857, `docs/design/m5-coupled-spot.md`).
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
use frenkel::parameter::{Parameter, UnitMismatch};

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
        Parameter::assumed(n, "1"),
        Parameter::assumed(-x / alpha, "J"),
        Parameter::assumed(alpha, "1/J"),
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
            Parameter::assumed(n, "1"),
            Parameter::assumed(phi_rel, "J"),
            Parameter::assumed(alpha, "1/J"),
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
    let p = Parameter::assumed;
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
        let cut = BranchThreshold::new(Parameter::assumed(g_c, "1")).unwrap();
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
            BranchThreshold::new(Parameter::assumed(bad, "1")),
            Err(QpcError::InvalidCutoff(_))
        ));
    }
    assert!(matches!(
        BranchThreshold::new(Parameter::assumed(1.0, "S")),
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

// ---------------------------------------------------------------------------
// The coupled contact (#857, `docs/design/m5-coupled-spot.md`)
// ---------------------------------------------------------------------------

/// Grown conductances in units of `G0`: from a thousandth of a mode to the
/// `4.8e5 G0` the Linder case reaches at `30 mA` and beyond. Illustrative.
const GROWN_G0: [f64; 9] = [0.0, 1e-6, 1e-3, 0.1, 0.5, 1.0, 3.0, 1e3, 1e6];

/// The slope at zero contact voltage is the grown conductance: exactly so
/// from the differential conductance, and within [`ZERO_BIAS_REL_TOL`] as
/// `I / V` at [`ZERO_BIAS_U`] and as a central difference, over the barrier
/// arguments of [`ZERO_BIAS_X`].
#[test]
fn coupled_slope_at_zero_bias_is_the_grown_conductance() {
    let g0 = CONDUCTANCE_QUANTUM.value();
    let h = 1e-5;
    for &x in &ZERO_BIAS_X {
        let c = contact(1.0, ALPHA, x);
        for &grown in &GROWN_G0 {
            let g = grown * g0;
            assert_eq!(
                c.coupled_differential_conductance(g, 0.0).unwrap(),
                g,
                "x={x} g={grown}"
            );
            let v = volts_for_u(ALPHA, ZERO_BIAS_U);
            let slope = c.coupled_current(g, v).unwrap() / v;
            let finite =
                (c.coupled_current(g, h).unwrap() - c.coupled_current(g, -h).unwrap()) / (2.0 * h);
            let analytic = c.coupled_differential_conductance(g, h).unwrap();
            if g == 0.0 {
                // The lower boundary: no modes, no current, no slope.
                assert_eq!(
                    (slope, finite, analytic, c.coupled_modes(g).unwrap()),
                    (0.0, 0.0, 0.0, 0.0)
                );
                continue;
            }
            assert!(
                (slope / g - 1.0).abs() < ZERO_BIAS_REL_TOL,
                "x={x} g={grown}: {slope} vs {g}"
            );
            assert!(
                (finite / g - 1.0).abs() < 1e-7,
                "x={x} g={grown}: {finite} vs {g}"
            );
            assert!((finite / analytic - 1.0).abs() < 1e-7, "x={x} g={grown}");
            // The mode count that gives it.
            assert!(
                (c.coupled_modes(g).unwrap() * g0 * sigma(x) / g - 1.0).abs() < 1e-14,
                "x={x} g={grown}"
            );
        }
    }
}

/// Zero current at zero bias, exact odd symmetry and a strictly increasing
/// current across biases of both signs at fixed conductance, for several
/// conductances and barriers.
#[test]
fn coupled_iv_is_zero_at_zero_odd_and_monotone() {
    let g0 = CONDUCTANCE_QUANTUM.value();
    for &x in &[-30.0, -8.0, -2.0, -0.3, 0.0, 0.7, 3.0, 15.0, 40.0] {
        let c = contact(2.5, ALPHA, x);
        for &grown in &[0.0, 1e-3, 0.5, 3.0, 1e6] {
            let g = grown * g0;
            assert_eq!(c.coupled_current(g, 0.0).unwrap(), 0.0);
            assert_eq!(c.coupled_current(g, -0.0).unwrap(), 0.0);
            let mut last = f64::NEG_INFINITY;
            for k in -500..=500 {
                let v = f64::from(k) * 0.004;
                let i = c.coupled_current(g, v).unwrap();
                if g == 0.0 {
                    assert_eq!(i, 0.0, "x={x} v={v}: no current without conductance");
                } else {
                    assert!(i > last, "x={x} g={grown} v={v}: {i} then {last}");
                }
                last = i;
            }
            for k in 1..=300 {
                let v = f64::from(k) * 0.01;
                let i = c.coupled_current(g, v).unwrap();
                assert_eq!(c.coupled_current(g, -v).unwrap().to_bits(), (-i).to_bits());
                assert_eq!(i * v > 0.0, g > 0.0);
            }
            // The even differential conductance is the slope of the current.
            let h = 1e-6;
            for k in 1..=(if g == 0.0 { 0 } else { 10 }) {
                let v = f64::from(k) * 0.25;
                let slope = (c.coupled_current(g, v + h).unwrap()
                    - c.coupled_current(g, v - h).unwrap())
                    / (2.0 * h);
                assert!(
                    (slope / c.coupled_differential_conductance(g, v).unwrap() - 1.0).abs() < 1e-7
                );
                assert_eq!(
                    c.coupled_differential_conductance(g, v).unwrap(),
                    c.coupled_differential_conductance(g, -v).unwrap()
                );
            }
        }
    }
}

/// The coupled contact is the fixed contact with `N = G_BD / (G0 sigma(x))`
/// modes, to rounding, so the two laws agree wherever both are defined.
#[test]
fn coupled_current_is_the_fixed_contact_at_the_derived_mode_count() {
    let g0 = CONDUCTANCE_QUANTUM.value();
    for &x in &ZERO_BIAS_X {
        let c = contact(1.0, ALPHA, x);
        for &grown in &[1e-3, 0.5, 3.0, 250.0, 1e6] {
            let g = grown * g0;
            let rescaled = contact(c.coupled_modes(g).unwrap(), ALPHA, x);
            assert!((rescaled.zero_bias_conductance() / g - 1.0).abs() < 1e-14);
            for &v in &[1e-3, 0.05, 0.2, 1.0, 2.5, -1.3] {
                let (a, b) = (
                    c.coupled_current(g, v).unwrap(),
                    rescaled.current(v).unwrap(),
                );
                assert!(
                    (a / b - 1.0).abs() < 1e-13,
                    "x={x} g={grown} v={v}: {a} vs {b}"
                );
            }
        }
    }
}

/// The boundaries of the design note. `G_BD = 0`: no current. The current is
/// exactly proportional to `G_BD`. The shape depends on the barrier alone:
/// a closed barrier gives the `sinh` law, an open one and a barrier top at
/// `E_F` the ohmic law, all with the slope `G_BD` at zero bias. Where the
/// fixed contact cannot go, because its mode count would not be finite, the
/// coupled current is still defined.
#[test]
fn coupled_contact_at_the_boundaries_of_the_design() {
    let g0 = CONDUCTANCE_QUANTUM.value();
    let g = 3.0 * g0;
    for &x in &ZERO_BIAS_X {
        let c = contact(1.0, ALPHA, x);
        assert_eq!(c.coupled_current(0.0, 2.0).unwrap(), 0.0);
        assert_eq!(c.coupled_modes(0.0).unwrap(), 0.0);
        let i = c.coupled_current(g, 0.7).unwrap();
        assert_eq!(c.coupled_current(4.0 * g, 0.7).unwrap(), 4.0 * i);
        assert_eq!(c.coupled_current(g / 1024.0, 0.7).unwrap(), i / 1024.0);
        // Supra-ohmic under a barrier above E_F, sub-ohmic under one below,
        // ohmic at the top.
        let chord = i / 0.7 / g;
        if x < 0.0 {
            assert!(chord > 1.0 + 1e-12, "x={x}: {chord}");
        } else if x > 0.0 {
            assert!(chord < 1.0 - 1e-12, "x={x}: {chord}");
        } else {
            assert!((chord - 1.0).abs() < 1e-14, "x={x}: {chord}");
        }
    }
    // Closed barrier: I = G V sinh(u) / u, the sinh limit of the design note
    // with I0 = G / alpha_V, where sigma(x) has underflowed.
    let deep = contact(1.0, ALPHA, -1e5);
    let v = 0.3;
    let u = ALPHA * v / 2.0;
    let sinh = g * v * u.sinh() / u;
    assert!((deep.coupled_current(g, v).unwrap() / sinh - 1.0).abs() < 1e-12);
    assert!(deep.coupled_modes(g).unwrap().is_infinite());
    assert_eq!(deep.coupled_differential_conductance(g, 0.0).unwrap(), g);
    assert!(
        (deep.coupled_differential_conductance(g, v).unwrap() / (g * u.cosh()) - 1.0).abs() < 1e-12
    );
    // Open barrier: ohmic at the grown conductance, whatever the bias.
    let open = contact(1.0, ALPHA, 1e5);
    for &v in &[0.1, 1.0, 2.5, -1.3] {
        assert_eq!(open.coupled_current(g, v).unwrap(), g * v);
        assert_eq!(open.coupled_differential_conductance(g, v).unwrap(), g);
    }
    assert!((open.coupled_modes(g).unwrap() * g0 / g - 1.0).abs() < 1e-14);
    // Invalid inputs are errors, never a value; an overflowing current too.
    let c = contact(1.0, ALPHA, -2.0);
    for (g, v) in [(-1.0, 0.1), (f64::NAN, 0.1), (f64::INFINITY, 0.1)] {
        assert!(
            matches!(c.coupled_current(g, v), Err(QpcError::InvalidSpotConductance(x)) if x.to_bits() == g.to_bits())
        );
        assert!(
            matches!(c.coupled_differential_conductance(g, v), Err(QpcError::InvalidSpotConductance(x)) if x.to_bits() == g.to_bits())
        );
    }
    assert!(
        matches!(c.coupled_current(1e-6, f64::NAN), Err(QpcError::InvalidVoltage(v)) if v.is_nan())
    );
    assert_eq!(
        c.coupled_differential_conductance(1e-6, f64::INFINITY),
        Err(QpcError::InvalidVoltage(f64::INFINITY))
    );
    assert_eq!(
        deep.coupled_current(1e300, 3.0),
        Err(QpcError::NonFiniteResult)
    );
}

/// Beyond the overflow of `e^u` (`u > 709`): the differential conductance is
/// the slope of the current, finite where that is finite, and an error where
/// the ratio itself overflows (`sigma(x)` underflowed). The lower boundary
/// `G_BD = 0` gives no mode count on a closed barrier either, not `0 / 0`.
#[test]
fn coupled_contact_beyond_the_overflow_of_the_exponential() {
    let g0 = CONDUCTANCE_QUANTUM.value();
    let g = 3.0 * g0;
    let v = 1.4;
    for &x in &[-20.0, -2.0, -0.3] {
        for &u in &[600.0, 709.0, 712.0, 800.0, 2000.0] {
            // A curvature that puts `u = alpha_per_ev V / 2` here at `v`.
            let c = contact(1.0, 2.0 * u / v, x);
            let i = c.coupled_current(g, v).unwrap();
            assert!(i.is_finite() && i > g * v, "x={x} u={u}: {i}");
            let d = c.coupled_differential_conductance(g, v).unwrap();
            let truth = g * 0.5 * (sigma(x + u) + sigma(x - u)) / sigma(x);
            assert!(
                (d / truth - 1.0).abs() < 1e-13,
                "x={x} u={u}: {d} vs {truth}"
            );
            assert_eq!(c.coupled_differential_conductance(g, -v).unwrap(), d);
            // The slope of the current, to a central difference.
            let h = 1e-7;
            let slope = (c.coupled_current(g, v + h).unwrap()
                - c.coupled_current(g, v - h).unwrap())
                / (2.0 * h);
            assert!(
                (slope / d - 1.0).abs() < 1e-6,
                "x={x} u={u}: {slope} vs {d}"
            );
            assert_eq!(c.coupled_current(0.0, v).unwrap(), 0.0);
            assert_eq!(c.coupled_differential_conductance(0.0, v).unwrap(), 0.0);
        }
    }
    // A closed barrier at a large bias: the sinh law up to the overflow of
    // the current, then an error on both, on either sign.
    let deep = contact(1.0, 2.0 * 800.0 / 1.0, -1000.0);
    for &v in &[1.0, -1.0] {
        assert_eq!(deep.coupled_current(g, v), Err(QpcError::NonFiniteResult));
        assert_eq!(
            deep.coupled_differential_conductance(g, v),
            Err(QpcError::NonFiniteResult)
        );
        assert_eq!(deep.coupled_current(0.0, v), Ok(0.0));
        assert_eq!(deep.coupled_differential_conductance(0.0, v), Ok(0.0));
    }
    let (u, v) = (300.0, 0.3);
    let closed = contact(1.0, 2.0 * u / v, -1e5);
    let sinh = g * v * u.sinh() / u;
    assert!((closed.coupled_current(g, v).unwrap() / sinh - 1.0).abs() < 1e-12);
    let cosh = g * u.cosh();
    assert!((closed.coupled_differential_conductance(g, v).unwrap() / cosh - 1.0).abs() < 1e-12);
    // The mode count at `G_BD = 0` is `0`, whatever the barrier.
    for &x in &[-12.0, -800.0, -1e5, 0.0, 1e5] {
        let c = contact(1.0, ALPHA, x);
        assert_eq!(c.coupled_modes(0.0).unwrap(), 0.0, "x={x}");
    }
    assert!(deep.coupled_modes(g).unwrap().is_infinite());
}

/// A narrow window at the barrier top: the two terms of the window are each
/// about `ln 2`, and the current must not be their rounded difference. The
/// independent slope is `G_BD`, the contact being ohmic to `O(u^2)` here.
#[test]
fn coupled_current_keeps_its_slope_in_a_narrow_window_at_the_barrier_top() {
    let g = 1e-6;
    for &phi_ev in &[0.0, 5e-20, -5e-20, 1e-12, -1e-12] {
        let c = contact(1.0, 20.0, -20.0 * phi_ev);
        for &v in &[1e-18, 1e-15, 1e-12, 1e-9, 1e-6] {
            for &v in &[v, -v] {
                let i = c.coupled_current(g, v).unwrap();
                assert!((i / (g * v) - 1.0).abs() < 1e-9, "{phi_ev} {v}: {i}");
            }
        }
    }
}

/// `x = -710`, `u = 710`, `G_BD = 1e-300 S`: `e^u` and `1 / sigma(x)` are
/// beyond `f64`, the current and the slope are not. There `x + u = 0`, so
/// `L = ln 2` and `sigma(x + u) = 1/2` to within `e^{-700}`, and
/// `1 / sigma(x) = e^{710}`. With `G_BD = 1e4 S` both do overflow.
#[test]
fn coupled_contact_overflows_only_where_the_result_does() {
    let c = contact(1.0, 1420.0, -710.0);
    let g: f64 = 1e-300;
    // `g e^{710}`, in logarithms.
    let scale = (g.ln() + 710.0).exp();
    let current = scale * std::f64::consts::LN_2 / 1420.0;
    let slope = scale / 4.0;
    for &v in &[1.0, -1.0] {
        let i = c.coupled_current(g, v).unwrap();
        assert!((i / (current * v) - 1.0).abs() < 1e-10, "{i}");
        let d = c.coupled_differential_conductance(g, v).unwrap();
        assert!((d / slope - 1.0).abs() < 1e-10, "{d}");
        assert_eq!(c.coupled_current(1e4, v), Err(QpcError::NonFiniteResult));
        assert_eq!(
            c.coupled_differential_conductance(1e4, v),
            Err(QpcError::NonFiniteResult)
        );
    }
    // The mode count, `g e^{800} / G0` for a barrier this closed.
    let closed = contact(1.0, ALPHA, -800.0);
    let n = closed.coupled_modes(1e-100).unwrap();
    let truth = (800.0 + (1e-100 / CONDUCTANCE_QUANTUM.value()).ln()).exp();
    assert!((n / truth - 1.0).abs() < 1e-10, "{n} vs {truth}");
    assert!(closed.coupled_modes(1.0).unwrap().is_infinite());
}

/// No intermediate product loses the scale of the result. At `x = -740`,
/// `u = 740` the smallest subnormal `G_BD` carries microamperes: `x + u = 0`,
/// so `L = ln 2`, `sigma(x + u) = 1/2` and `1 / sigma(x) = e^{740}`. At the
/// other end `G_BD V` overflows while the current, `G_BD V F`, does not.
#[test]
fn coupled_contact_keeps_the_scale_of_the_whole_product() {
    let c = contact(1.0, 1480.0, -740.0);
    let g = f64::from_bits(1);
    let scale = (g.ln() + 740.0).exp();
    let i = c.coupled_current(g, 1.0).unwrap();
    assert!((i / (scale * std::f64::consts::LN_2 / 1480.0) - 1.0).abs() < 1e-10);
    assert!((i / 5.524144e-6 - 1.0).abs() < 1e-6, "{i}");
    let d = c.coupled_differential_conductance(g, 1.0).unwrap();
    assert!((d / (scale / 4.0) - 1.0).abs() < 1e-10, "{d}");

    // At the same edge, g exp(740)/4 can overflow while the current
    // g exp(740) ln(2)/1480 still fits. Scale before exponentiating.
    let g: f64 = 1e-12;
    let expected = (g.ln() + 740.0 - 1480.0_f64.ln()).exp() * std::f64::consts::LN_2;
    for v in [1.0, -1.0] {
        let current = c.coupled_current(g, v).unwrap();
        assert!((current / (v * expected) - 1.0).abs() < 1e-10);
        assert_eq!(
            c.coupled_differential_conductance(g, v),
            Err(QpcError::NonFiniteResult)
        );
    }
    // `x = 5`, `u = 20`.
    let c = contact(1.0, 20.0, 5.0);
    let i = c.coupled_current(1e308, 2.0).unwrap();
    assert!((i / 1.2584224e308 - 1.0).abs() < 1e-7, "{i}");
    assert_eq!(c.coupled_current(1e308, -2.0).unwrap(), -i);

    for bad in [-1.0, f64::NAN, f64::INFINITY] {
        assert!(matches!(
            c.coupled_modes(bad),
            Err(QpcError::InvalidSpotConductance(_))
        ));
    }
}

#[test]
fn coupled_contact_keeps_a_finite_current_across_extreme_bias_windows() {
    let g = 1e-309;
    for x in [-2.0, 2.0] {
        let c = contact(1.0, ALPHA, x);
        // At these voltages L/u rounds to one. First only 2u overflows,
        // then u itself overflows. The current still fits in both cases.
        for v in [1e307, 1e308] {
            let expected = (g * v) / (2.0 * sigma(x));
            let i = c.coupled_current(g, v).unwrap();
            assert!((i / expected - 1.0).abs() < 1e-14, "x={x} v={v}: {i}");
            assert_eq!(c.coupled_current(g, -v), Ok(-i));
            let slope = c.coupled_differential_conductance(g, v).unwrap();
            assert!((slope / (g / (2.0 * sigma(x))) - 1.0).abs() < 1e-14);
            assert_eq!(c.coupled_current(100.0, v), Err(QpcError::NonFiniteResult));
        }
    }
}

#[test]
fn an_extreme_window_retains_the_fraction_above_the_barrier() {
    // A power of two makes qV/2 exact at the lower-edge case.
    let v = 2.0_f64.powi(1023);
    let g = 1e-308;
    let half_energy = (q() / 2.0) * v;
    // Curvature cancels from x/u. A barrier half a window below the Fermi
    // level transmits three quarters of the window. A full window below
    // transmits the whole window, even when both x and u overflow.
    for (depth, fraction, edge_mean) in [(0.5, 0.75, 0.5), (1.0, 1.0, 0.75), (2.0, 1.0, 1.0)] {
        let c = QuantumPointContact::new(
            Parameter::assumed(1.0, "1"),
            Parameter::assumed(-depth * half_energy, "J"),
            Parameter::assumed(ALPHA / q(), "1/J"),
        )
        .unwrap();
        let i = c.coupled_current(g, v).unwrap();
        assert!((i / (g * v * fraction) - 1.0).abs() < 1e-14);
        assert_eq!(c.coupled_differential_conductance(g, v), Ok(edge_mean * g));
    }

    // With the barrier at the upper edge the scaled current overflows even
    // for the smallest positive conductance.
    let closed = QuantumPointContact::new(
        Parameter::assumed(1.0, "1"),
        Parameter::assumed(half_energy, "J"),
        Parameter::assumed(ALPHA / q(), "1/J"),
    )
    .unwrap();
    assert_eq!(
        closed.coupled_current(f64::from_bits(1), v),
        Err(QpcError::NonFiniteResult)
    );
    assert_eq!(closed.coupled_current(0.0, v), Ok(0.0));
}

/// At `x = 0` the coupled contact is exactly ohmic, so `G_BD = f64::MAX` at
/// `1 V` is representable and must not round past it.
#[test]
fn coupled_contact_is_exactly_ohmic_at_the_largest_conductance() {
    let c = contact(1.0, 0.002, 0.0);
    for &v in &[1.0, -1.0] {
        assert_eq!(c.coupled_current(f64::MAX, v), Ok(f64::MAX * v));
        assert_eq!(
            c.coupled_differential_conductance(f64::MAX, v),
            Ok(f64::MAX)
        );
    }
}

/// The two halves of the differential conductance are summed before the
/// scale of `G_BD` is applied: with both transmission ratios `1`, the
/// smallest subnormal conductance is its own derivative.
#[test]
fn coupled_differential_conductance_keeps_a_subnormal_sum() {
    let c = contact(1.0, 20.0, 50.0);
    let g = f64::from_bits(1);
    for &v in &[0.1, -0.1] {
        assert_eq!(c.coupled_differential_conductance(g, v), Ok(g));
    }
}
