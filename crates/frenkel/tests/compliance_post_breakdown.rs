//! The coupled capacitive transient with a surviving barrier and a parallel
//! leakage (`frenkel::compliance::discharge_spot_with`, issue #596, Stages
//! 3-4; `docs/design/m4-post-breakdown-barrier.md` section 8).
//!
//! References are closed forms computed in the test (series RC), the existing
//! `discharge_with` (the ohmic limit) and the barrier's own series solve
//! (`PathBarrierSpot::at`), never simulator output. The barrier tables are
//! synthetic analytic fixtures labelled `assumed` and carry no material
//! meaning. No measured I-V set is in the tree, so every result is "analytic
//! regression only" (`ANALYTIC_REGRESSION_ONLY`).

mod common;

use common::p;
use frenkel::compliance::{
    discharge_spot_with, discharge_with, CoupledDischarge, CoupledError, StopCriterion,
    ANALYTIC_REGRESSION_ONLY,
};
use frenkel::conduction::post_breakdown::{BarrierTable, PathBarrierSpot, PostBreakdownError};
use frenkel::constants::ELEMENTARY_CHARGE;
use frenkel::growth::{GrowthError, GrowthLaw, RegimeCriteria, SpotHeating, ValidityLimits};
use frenkel::parameter::unit;
use frenkel::stress::capacitive::{CapacitiveSource, CAPACITANCE_UNIT, INDUCTANCE_UNIT};

const Q: f64 = ELEMENTARY_CHARGE.value();
const KB: f64 = 1.380_649e-23;
const T_OX: f64 = 2e-9;
const V0: f64 = 2.0;
const G0: f64 = 1e-6;
const R_TH: f64 = 2e8;

fn source(c: f64, r: f64, l: f64) -> CapacitiveSource {
    CapacitiveSource::new(
        p(c, CAPACITANCE_UNIT),
        p(V0, unit::VOLTAGE),
        p(r, unit::RESISTANCE),
        p(l, INDUCTANCE_UNIT),
        None,
    )
    .unwrap()
}

/// Growth inputs as in `tests/compliance_capacitive.rs`; test inputs only.
fn law() -> GrowthLaw {
    let e_a = 0.5 * Q;
    let d0 = 1e-17 * (e_a / (KB * 1000.0)).exp();
    GrowthLaw::new(p(d0, "m^2/s"), p(e_a, "J"), p(1.0, "1"), T_OX).unwrap()
}

fn heating() -> SpotHeating {
    SpotHeating::new(300.0, R_TH, p(0.5, "1")).unwrap()
}

/// A heating so weak that temperature plays no part (fixed-spot checks).
fn cold() -> SpotHeating {
    SpotHeating::new(300.0, 1e-3, p(0.5, "1")).unwrap()
}

fn limits() -> ValidityLimits {
    ValidityLimits::new(1500.0, 1e-3, 1e-9).unwrap()
}

/// `I = i0 sinh(v / 0.3)` on `[-2, 2]` V: odd, strictly increasing.
fn sinh_table() -> BarrierTable {
    let pts = (-40..=40)
        .map(|k| {
            let v = f64::from(k) * 0.05;
            (v, 1.0e-6 * (v / 0.3).sinh())
        })
        .collect();
    BarrierTable::new(pts, "assumed: synthetic sinh fixture", 0.1).unwrap()
}

/// The sinh table on `[-6, 6]` V, for runs that carry milliamps.
fn wide_table() -> BarrierTable {
    let pts = (-120..=120)
        .map(|k| {
            let v = f64::from(k) * 0.05;
            (v, 1.0e-6 * (v / 0.3).sinh())
        })
        .collect();
    BarrierTable::new(pts, "assumed: synthetic wide sinh fixture", 0.1).unwrap()
}

/// `(C, R, L, G_BD0, heating, dt, steps)`: a capacitive case without
/// inductance and one with it (the step resolves `L / R_t` at the start, 1 ns
/// for RK4, so the run starts from a lower spot resistance and a weaker
/// heating, as in `tests/compliance_capacitive.rs`).
fn cases() -> Vec<(f64, f64, f64, f64, SpotHeating, f64, usize)> {
    vec![
        (1e-5, 1e2, 0.0, G0, heating(), 3e-4, 600),
        (
            1e-4,
            10.0,
            1e-3,
            1e-3,
            SpotHeating::new(300.0, 2e5, p(0.5, "1")).unwrap(),
            3e-7,
            600,
        ),
    ]
}

/// `I = v / r_b` on `[-20, 20]` V: a linear barrier.
fn linear_table(r_b: f64) -> BarrierTable {
    BarrierTable::new(
        vec![(-20.0, -20.0 / r_b), (0.0, 0.0), (20.0, 20.0 / r_b)],
        "assumed: synthetic linear fixture",
        0.0,
    )
    .unwrap()
}

fn spot(r_path: f64, table: Option<BarrierTable>) -> PathBarrierSpot {
    PathBarrierSpot::new(r_path, table).unwrap()
}

fn zero_rate(_: f64, _: f64) -> Result<f64, frenkel::growth::GrowthError> {
    Ok(0.0)
}

fn g_end(d: &CoupledDischarge) -> f64 {
    d.trajectory.samples.last().unwrap().g_bd
}

fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs().max(f64::MIN_POSITIVE)
}

// --- Limit: no barrier is today's ohmic transient, bit for bit --------------

#[test]
fn no_barrier_reproduces_the_ohmic_transient_bit_for_bit() {
    for (c, r, l, g0, hot, dt, steps) in cases() {
        let r_path = 1.0 / g0;
        let s = source(c, r, l);
        let g0 = 1.0 / r_path;
        let a =
            discharge_with(&s, |t, v| law().alpha(t, v), &hot, g0, dt, steps, &limits()).unwrap();
        let b = discharge_spot_with(
            &s,
            |t, v| law().alpha(t, v),
            &hot,
            &spot(r_path, None),
            0.0,
            dt,
            steps,
            &limits(),
        )
        .unwrap();
        assert_eq!(a.trajectory.samples.len(), b.trajectory.samples.len());
        for (x, y) in a.trajectory.samples.iter().zip(&b.trajectory.samples) {
            assert_eq!(x.g_bd.to_bits(), y.g_bd.to_bits());
            assert_eq!(x.i_bd.to_bits(), y.i_bd.to_bits());
            assert_eq!(x.v_spot.to_bits(), y.v_spot.to_bits());
        }
        assert_eq!(a.delivered_energy.to_bits(), b.delivered_energy.to_bits());
        assert_eq!(a.continuity_residual, 0.0);
        assert_eq!(b.continuity_residual, 0.0);
        assert_eq!(b.source_current, b.path_current);
    }
}

// --- Limit: a linear barrier is an extra series resistance ------------------

#[test]
fn a_linear_barrier_is_a_series_resistance_in_the_rc_closed_form() {
    let (c, r, r_path, r_b) = (1e-6, 50.0, 100.0, 60.0);
    let tau = (r + r_path + r_b) * c;
    let dt = tau / 200.0;
    let d = discharge_spot_with(
        &source(c, r, 0.0),
        zero_rate,
        &cold(),
        &spot(r_path, Some(linear_table(r_b))),
        0.0,
        dt,
        2000,
        &limits(),
    )
    .unwrap();
    for (k, smp) in d.trajectory.samples.iter().enumerate() {
        let v = V0 * (-smp.t / tau).exp();
        let i = v / (r + r_path + r_b);
        assert!((d.cap_voltage[k] - v).abs() < 1e-9 * V0, "v at {}", smp.t);
        assert!((smp.i_bd - i).abs() < 1e-9 * V0 / (r + r_path), "i");
        // The spot voltage is path plus barrier.
        assert!(
            (smp.v_spot - i * (r_path + r_b)).abs() < 1e-9 * V0,
            "v_spot"
        );
    }
    assert!(d.energy_residual().abs() < 1e-9 * d.initial_energy);
}

// --- The same spot state at stress, relaxation and read ----------------------

#[test]
fn the_spot_state_is_the_same_at_stress_relaxation_and_read() {
    let table = sinh_table();
    let sp = spot(1.0 / G0, Some(table.clone()));
    let d = discharge_spot_with(
        &source(1e-5, 1e2, 0.0),
        |t, v| law().alpha(t, v),
        &heating(),
        &sp,
        0.0,
        3e-4,
        1500,
        &limits(),
    )
    .unwrap();
    assert!(g_end(&d) > 1.5 * G0, "the path must have grown");
    // Stress: every sample's (G_BD, V_spot) gives its current through the
    // barrier's own series solve at that path resistance.
    for s in &d.trajectory.samples {
        let here = spot(1.0 / s.g_bd, Some(table.clone()))
            .at(s.v_spot)
            .unwrap();
        assert!(rel(s.i_bd, here.current) < 1e-9, "t = {}", s.t);
    }
    // Relaxation: from the final state, a run with a zero rate holds G_BD and
    // reads the same table.
    let g_f = g_end(&d);
    let relaxed = discharge_spot_with(
        &source(1e-5, 1e2, 0.0),
        zero_rate,
        &cold(),
        &spot(1.0 / g_f, Some(table.clone())),
        0.0,
        3e-4,
        200,
        &limits(),
    )
    .unwrap();
    for s in &relaxed.trajectory.samples {
        assert_eq!(s.g_bd.to_bits(), g_f.to_bits());
        let here = spot(1.0 / g_f, Some(table.clone())).at(s.v_spot).unwrap();
        assert!(rel(s.i_bd, here.current) < 1e-9);
    }
    // Read: the low-bias point of the final state is the same solve, and its
    // provenance is the table's.
    let read = spot(1.0 / g_f, Some(table)).polarity_report(0.1).unwrap();
    assert!(read.plus.current > 0.0 && read.minus.current < 0.0);
    assert_eq!(
        read.provenance.as_deref(),
        Some("assumed: synthetic sinh fixture")
    );
}

// --- Leakage and current continuity -------------------------------------------

#[test]
fn source_and_path_currents_split_with_continuity() {
    let g_p = 2e-6;
    // A barrier and an ohmic spot, with and without inductance.
    for with_barrier in [true, false] {
        for (c, r, l, g0, hot, dt, steps) in cases() {
            let table = with_barrier.then(wide_table);
            let d = discharge_spot_with(
                &source(c, r, l),
                |t, v| law().alpha(t, v),
                &hot,
                &spot(1.0 / g0, table.clone()),
                g_p,
                dt,
                steps,
                &limits(),
            )
            .unwrap();
            // i_source = i_path + G_P V_spot is an algebraic identity in both
            // branches, so it holds to roundoff; 1e-9 (relative to the peak
            // source current) is a generous bound, independent of the
            // bisection tolerance.
            assert!(
                d.continuity_residual < 1e-9,
                "residual {} (barrier {}, L {l})",
                d.continuity_residual,
                with_barrier
            );
            // The leakage carries current: the two currents differ.
            let k = 1;
            assert!(d.source_current[k].abs() > d.path_current[k].abs());
            let leak = d.source_current[k] - d.path_current[k];
            assert!(
                rel(leak, g_p * d.trajectory.samples[k].v_spot) < 1e-6,
                "leak {leak}"
            );
            assert!(d.peak_current > d.peak_path_current);
            assert!(
                d.energy_residual().abs() < 1e-6 * d.initial_energy,
                "energy {}",
                d.energy_residual()
            );
            let rep = d
                .report(
                    &StopCriterion::new(1e-4, 5e-2).unwrap(),
                    &RegimeCriteria {
                        i_fail: 1e-4,
                        t_obs: 1e-4,
                        hard_fraction: 0.5,
                        stall_eps: 5e-2,
                    },
                )
                .unwrap();
            assert_eq!(rep.validation, ANALYTIC_REGRESSION_ONLY);
            assert_eq!(rep.peak_path_current, d.peak_path_current);
        }
    }
}

#[test]
fn without_leakage_the_source_current_is_the_path_current() {
    let d = discharge_spot_with(
        &source(1e-5, 1e2, 0.0),
        |t, v| law().alpha(t, v),
        &heating(),
        &spot(1.0 / G0, Some(sinh_table())),
        0.0,
        3e-4,
        300,
        &limits(),
    )
    .unwrap();
    assert!(d.continuity_residual < 1e-9);
    for (a, b) in d.source_current.iter().zip(&d.path_current) {
        assert!(rel(*a, *b) < 1e-9);
    }
}

// --- The table bound is an error, never an extrapolation ----------------------

#[test]
fn a_voltage_outside_the_table_is_an_error() {
    // A table that ends at 0.5 V: the 2 V capacitor needs more across the
    // spot at the start, with the path at 1 ohm.
    let pts = (-10..=10)
        .map(|k| {
            let v = f64::from(k) * 0.05;
            (v, 1.0e-6 * (v / 0.3).sinh())
        })
        .collect();
    let narrow = BarrierTable::new(pts, "assumed: narrow synthetic table", 0.1).unwrap();
    for l in [0.0, 1e-3] {
        let e = discharge_spot_with(
            &source(1e-6, 1.0, l),
            zero_rate,
            &cold(),
            &spot(1.0, Some(narrow.clone())),
            0.0,
            1e-8,
            20_000,
            &limits(),
        );
        assert!(
            matches!(
                e,
                Err(CoupledError::Barrier(
                    PostBreakdownError::OutOfDomain { .. }
                ))
            ),
            "L = {l}: {e:?}"
        );
    }
    // A negative or non-finite G_P is refused too.
    for (g, want, shown) in [
        (
            -1.0,
            GrowthError::Negative("G_P"),
            "G_P must not be negative",
        ),
        (
            f64::NAN,
            GrowthError::NotFinite("G_P"),
            "G_P must be finite",
        ),
    ] {
        let e = discharge_spot_with(
            &source(1e-6, 1e2, 0.0),
            zero_rate,
            &cold(),
            &spot(1e3, None),
            g,
            1e-6,
            3,
            &limits(),
        )
        .unwrap_err();
        assert!(
            matches!(&e, CoupledError::Growth(w) if *w == want),
            "G_P = {g}: {e:?}"
        );
        assert!(e.to_string().contains(shown), "G_P = {g}: {e}");
    }
}

// --- Stage 3b: step-size convergence -------------------------------------------

/// `(ln G_BD, delivered energy / initial energy, |energy residual| / initial)`
/// at `t_end` with step `dt`.
fn at_t_end(c: f64, r: f64, dt: f64, t_end: f64) -> (f64, f64, f64) {
    let d = discharge_spot_with(
        &source(c, r, 0.0),
        |t, v| law().alpha(t, v),
        &heating(),
        &spot(1.0 / G0, Some(sinh_table())),
        0.0,
        dt,
        (t_end / dt).round() as usize,
        &limits(),
    )
    .unwrap();
    (
        g_end(&d).ln(),
        d.delivered_fraction(),
        d.energy_residual().abs() / d.initial_energy,
    )
}

fn convergence(name: &str, c: f64, r: f64, dt: f64, t_end: f64) {
    let runs: Vec<_> = [dt, dt / 2.0, dt / 4.0]
        .iter()
        .map(|&h| at_t_end(c, r, h, t_end))
        .collect();
    println!("{name}: dt, dt/2, dt/4 (ln G_BD, delivered fraction, |energy_residual|/E0)");
    for (h, x) in [dt, dt / 2.0, dt / 4.0].iter().zip(&runs) {
        println!("  dt = {h:.3e}: {:.12e} {:.12e} {:.3e}", x.0, x.1, x.2);
    }
    for (q, label) in [(0, "ln G_BD"), (1, "delivered fraction")] {
        let pick = |x: &(f64, f64, f64)| if q == 0 { x.0 } else { x.1 };
        let d1 = (pick(&runs[0]) - pick(&runs[1])).abs();
        let d2 = (pick(&runs[1]) - pick(&runs[2])).abs();
        println!("  {label}: |x(dt) - x(dt/2)| = {d1:.3e}, |x(dt/2) - x(dt/4)| = {d2:.3e}");
        // Converged: the successive differences shrink by at least 4 per
        // halving (second order or better), or are at the rounding floor.
        assert!(
            d2 <= d1 / 4.0 || d2 < 1e-12 * pick(&runs[2]).abs().max(1.0),
            "{name} {label}: {d1:e} then {d2:e}"
        );
    }
    assert!(runs[2].2 <= runs[0].2.max(1e-12), "{name}: energy residual");
    assert!(runs[2].2 < 1e-6, "{name}: energy residual {:e}", runs[2].2);
}

#[test]
fn the_storage_capacitance_discharge_converges_with_the_step() {
    // C = 10 uF behind 100 ohm: the capacitor is drained while the path grows.
    convergence("storage capacitance", 1e-5, 1e2, 3e-4, 0.45);
}

#[test]
fn the_current_limit_response_converges_with_the_step() {
    // C = 0.1 F behind 10 kohm: the capacitor holds, the series resistance
    // limits the current.
    convergence("current limit", 1e-1, 1e4, 1e-3, 0.5);
}
