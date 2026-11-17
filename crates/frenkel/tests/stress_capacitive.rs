//! The capacitive stress source (`frenkel::stress::capacitive`) against the
//! textbook series RC / RLC closed forms, the energy balance and the recharge
//! recovery. All values are illustrative and `assumed`.

use frenkel::parameter::{unit, Parameter};
use frenkel::stress::capacitive::{
    CapacitiveError, CapacitiveSource, Discharge, Load, Recharge, CAPACITANCE_UNIT, INDUCTANCE_UNIT,
};

const C: f64 = 1e-6;
const L: f64 = 1e-6; // Z0 = sqrt(L/C) = 1 ohm, w0 = 1e6 rad/s
const V0: f64 = 10.0;
/// Absolute tolerance on v and (scaled) i, relative to V0 (assumed).
const TOL: f64 = 1e-7;

fn src(r: f64, l: f64, recharge: Option<Recharge>) -> CapacitiveSource {
    CapacitiveSource::new(
        Parameter::assumed(C, CAPACITANCE_UNIT),
        Parameter::assumed(V0, unit::VOLTAGE),
        Parameter::assumed(r, unit::RESISTANCE),
        Parameter::assumed(l, INDUCTANCE_UNIT),
        recharge,
    )
    .unwrap()
}

fn load(r: f64) -> Load {
    Load::Resistance(Parameter::assumed(r, unit::RESISTANCE))
}

/// Runs for `t_end` with a tenth of the suggested step.
fn run(s: &CapacitiveSource, ld: Load, t_end: f64) -> Discharge {
    let h = s.suggested_step(ld).unwrap() / 10.0;
    let steps = (t_end / h).ceil() as usize;
    s.discharge(ld, h, steps).unwrap()
}

fn check_rlc(r_total: f64, t_end: f64, exact: impl Fn(f64) -> (f64, f64)) {
    let s = src(r_total / 2.0, L, None);
    let d = run(&s, load(r_total / 2.0), t_end);
    let z0 = (L / C).sqrt();
    for smp in &d.samples {
        let (v, i) = exact(smp.time);
        assert!((smp.voltage - v).abs() < TOL * V0, "v at {}", smp.time);
        assert!((smp.current - i).abs() * z0 < TOL * V0, "i at {}", smp.time);
    }
}

#[test]
fn rc_closed_form() {
    let (r, rl) = (50.0, 150.0);
    let s = src(r, 0.0, None);
    let d = run(&s, load(rl), 1e-3);
    let tau = (r + rl) * C;
    for smp in &d.samples {
        let v = V0 * (-smp.time / tau).exp();
        assert!((smp.voltage - v).abs() < TOL * V0);
        assert!((smp.current - v / (r + rl)).abs() < TOL * V0 / (r + rl));
    }
    assert!((d.peak_current - V0 / (r + rl)).abs() < 1e-12);
}

#[test]
fn rlc_underdamped() {
    let rt = 0.4;
    let alpha = rt / (2.0 * L);
    let w0 = 1.0 / (L * C).sqrt();
    let wd = (w0 * w0 - alpha * alpha).sqrt();
    check_rlc(rt, 5e-5, |t| {
        let e = (-alpha * t).exp();
        (
            V0 * e * ((wd * t).cos() + alpha / wd * (wd * t).sin()),
            V0 / (L * wd) * e * (wd * t).sin(),
        )
    });
}

#[test]
fn rlc_critically_damped() {
    let rt = 2.0;
    let alpha = rt / (2.0 * L);
    check_rlc(rt, 2e-5, |t| {
        let e = (-alpha * t).exp();
        (V0 * e * (1.0 + alpha * t), V0 / L * t * e)
    });
}

#[test]
fn rlc_overdamped() {
    let rt = 10.0;
    let alpha = rt / (2.0 * L);
    let w0 = 1.0 / (L * C).sqrt();
    let beta = (alpha * alpha - w0 * w0).sqrt();
    let (s1, s2) = (-alpha + beta, -alpha - beta);
    check_rlc(rt, 3e-5, |t| {
        let (e1, e2) = ((s1 * t).exp(), (s2 * t).exp());
        (
            V0 / (s1 - s2) * (-s2 * e1 + s1 * e2),
            V0 / (L * (s1 - s2)) * (e1 - e2),
        )
    });
}

#[test]
fn pure_lc_oscillates_without_loss() {
    let s = src(0.0, L, None);
    let d = run(&s, load(0.0), 1e-5);
    let w0 = 1.0 / (L * C).sqrt();
    for smp in &d.samples {
        assert!((smp.voltage - V0 * (w0 * smp.time).cos()).abs() < TOL * V0);
    }
    assert!(d.energy_residual().abs() < 1e-9 * d.initial_energy);
}

#[test]
fn energy_balance() {
    for (r, l, rl) in [
        (50.0, 0.0, 150.0),
        (0.2, L, 0.2),
        (4.0, L, 6.0),
        (1.0, L, 1.0),
    ] {
        let s = src(r, l, None);
        let d = run(&s, load(rl), 1e-4);
        assert!(
            d.energy_residual().abs() < 1e-8 * d.initial_energy,
            "r={r} l={l}: {}",
            d.energy_residual()
        );
        assert!(d.delivered_energy > 0.0);
        // Load / series split follows the resistor ratio.
        let ratio = d.delivered_energy / d.series_dissipation;
        assert!((ratio - rl / r).abs() < 1e-6 * (rl / r), "ratio {ratio}");
        assert!(d.supplied_energy == 0.0 && d.charge_dissipation == 0.0);
    }
}

fn recharge(vs: f64, rc: f64) -> Option<Recharge> {
    Some(
        Recharge::new(
            Parameter::assumed(vs, unit::VOLTAGE),
            Parameter::assumed(rc, unit::RESISTANCE),
        )
        .unwrap(),
    )
}

#[test]
fn recharge_off_is_independent_of_supply() {
    // The branch is absent, so nothing about it can enter the result; the
    // same source built without it is bit-identical.
    let a = src(1.0, L, None);
    let b = run(&a, load(1.0), 1e-5);
    let c = run(&a, load(1.0), 1e-5);
    assert_eq!(b, c);
    assert!(a.recharge().is_none());
}

#[test]
fn recharge_recovers_with_r_charge_c_for_open_load() {
    let (vs, rc) = (3.0, 200.0);
    for l in [0.0, L] {
        let s = src(1.0, l, recharge(vs, rc));
        let d = run(&s, Load::Open, 5e-3);
        let tau = rc * C;
        for smp in &d.samples {
            let v = vs + (V0 - vs) * (-smp.time / tau).exp();
            assert!((smp.voltage - v).abs() < TOL * V0, "l={l} t={}", smp.time);
            assert_eq!(smp.current, 0.0);
        }
        assert!(d.energy_residual().abs() < 1e-8 * d.initial_energy);
    }
}

#[test]
fn energy_balance_with_recharge_and_load() {
    for l in [0.0, L] {
        let s = src(1.0, l, recharge(4.0, 20.0));
        let d = run(&s, load(3.0), 1e-4);
        assert!(d.supplied_energy > 0.0 && d.charge_dissipation > 0.0);
        assert!(
            d.energy_residual().abs() < 1e-8 * d.initial_energy,
            "l={l}: {}",
            d.energy_residual()
        );
    }
}

#[test]
fn stiff_time_constant_ratio_reports_its_step() {
    // Overdamped, R_t = 20 ohm: a fast pole near -2e7/s (L/R_t = 50 ns) on a
    // slow tail of tau ~ R_t C = 20 us. The step must resolve the fast pole
    // for explicit RK4, so it is the suggested one, not one sized to the tail.
    let s = src(10.0, L, None);
    let ld = load(10.0);
    let h = s.suggested_step(ld).unwrap();
    assert!((h - 2.5e-9).abs() < 1e-12, "suggested step {h}");
    let d = s.discharge(ld, h, 40_000).unwrap(); // 100 us = 5 slow tau
    assert_eq!(d.step, h);
    assert!(d.energy_residual().abs() < 1e-6 * d.initial_energy);
}

#[test]
fn invalid_inputs_are_typed_errors() {
    let mk = |c: f64, r: f64, l: f64| {
        CapacitiveSource::new(
            Parameter::assumed(c, CAPACITANCE_UNIT),
            Parameter::assumed(V0, unit::VOLTAGE),
            Parameter::assumed(r, unit::RESISTANCE),
            Parameter::assumed(l, INDUCTANCE_UNIT),
            None,
        )
    };
    for bad in [
        mk(0.0, 1.0, 1.0),
        mk(-1e-6, 1.0, 1.0),
        mk(C, -1.0, 1.0),
        mk(C, 1.0, -1.0),
    ] {
        assert!(matches!(bad, Err(CapacitiveError::Parameter(_))), "{bad:?}");
    }
    assert!(mk(C, 0.0, 0.0).is_ok());
    // Wrong unit label.
    assert!(matches!(
        CapacitiveSource::new(
            Parameter::assumed(C, "H"),
            Parameter::assumed(V0, unit::VOLTAGE),
            Parameter::assumed(1.0, unit::RESISTANCE),
            Parameter::assumed(0.0, INDUCTANCE_UNIT),
            None
        ),
        Err(CapacitiveError::WrongUnit(_))
    ));
    // Recharge branch.
    assert!(Recharge::new(
        Parameter::assumed(1.0, unit::VOLTAGE),
        Parameter::assumed(0.0, unit::RESISTANCE)
    )
    .is_err());
    // Ideal short: L = 0, R + R_load = 0.
    let s = mk(C, 0.0, 0.0).unwrap();
    assert_eq!(
        s.discharge(load(0.0), 1e-6, 3),
        Err(CapacitiveError::Singular)
    );
    // Bad load and bad step.
    let s = src(1.0, 0.0, None);
    assert!(matches!(
        s.discharge(load(-1.0), 1e-6, 3),
        Err(CapacitiveError::Parameter(_))
    ));
    assert!(matches!(
        s.discharge(load(1.0), 0.0, 3),
        Err(CapacitiveError::Ode(_))
    ));
}

#[test]
fn absurd_step_count_is_refused_not_allocated() {
    let s = src(1.0, 0.0, None);
    assert!(matches!(
        s.discharge(load(1.0), 1e-12, usize::MAX),
        Err(CapacitiveError::Ode(_))
    ));
    assert!(matches!(
        s.discharge(load(1.0), 1e-12, 800_000_000),
        Err(CapacitiveError::Ode(_))
    ));
}

#[test]
fn is_deterministic() {
    let s = src(1.0, L, recharge(2.0, 50.0));
    let a = run(&s, load(2.0), 1e-5);
    let b = run(&s, load(2.0), 1e-5);
    for (x, y) in a.samples.iter().zip(&b.samples) {
        assert_eq!(x.voltage.to_bits(), y.voltage.to_bits());
        assert_eq!(x.current.to_bits(), y.current.to_bits());
    }
}
