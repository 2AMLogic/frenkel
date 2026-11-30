//! Continued stress of an already-conducting spot across a segment boundary
//! (`frenkel::compliance::continue_discharge_with`, issue #345;
//! `docs/design/m7-continued-stress.md`).
//!
//! References are the textbook series RC / RLC closed forms and the energy
//! balance of the loop, computed in the test, never simulator output; the
//! heat checks take the existing spatial heat field (`frenkel::thermal::field`)
//! as their reference. Every input is illustrative (`Source::Assumed`); every
//! result is a model prediction (`frenkel::compliance::MODEL_PREDICTION`),
//! not a reproduction of data.

mod common;

use common::p;
use frenkel::compliance::{
    continue_discharge_spot_with, continue_discharge_with, discharge, discharge_spot_with,
    stop_index, ContinuationError, CoupledDischarge, CoupledError, CoupledState, StopCriterion,
    MODEL_PREDICTION,
};
use frenkel::conduction::post_breakdown::{BarrierTable, PathBarrierSpot};
use frenkel::constants::ELEMENTARY_CHARGE;
use frenkel::growth::{
    classify, GrowthError, GrowthLaw, Regime, RegimeCriteria, SpotHeating, Trajectory,
    ValidityLimits,
};
use frenkel::numerics::stencil::{Grid, Settings};
use frenkel::parameter::{unit, Parameter, Source};
use frenkel::stress::capacitive::{CapacitiveSource, Recharge, CAPACITANCE_UNIT, INDUCTANCE_UNIT};
use frenkel::testing::{assert_f64_bits_identical_across_threads, rel_err_ref};
use frenkel::thermal::damage::{isotherm, Radius};
use frenkel::thermal::field::{diffusion_time, Cell, HeatField, Material};
use frenkel::thermal::ThermalError;

const Q: f64 = ELEMENTARY_CHARGE.value();
const KB: f64 = 1.380_649e-23;
const T_OX: f64 = 2e-9;
const V0: f64 = 2.0;
const G0: f64 = 1e-6;
const R_TH: f64 = 2e8;

/// The generic example: `C = 10 uF` behind `R = 100 ohm` at `2 V` into an
/// already-conducting spot, steps of `3e-4 s` (the storage-capacitance case
/// of `tests/compliance_capacitive.rs`).
const C: f64 = 1e-5;
const R: f64 = 1e2;
const DT: f64 = 3e-4;
const STEPS: usize = 1500;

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

/// Growth inputs as in `tests/compliance.rs` (`E_a` 0.5 eV, `D(1000 K)` =
/// 1e-17 m^2/s, `f1` = 1, `f2` = 0.5); test inputs only.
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

/// The weaker heating of the inductive cases (`tests/compliance_capacitive.rs`).
fn weak() -> SpotHeating {
    SpotHeating::new(300.0, 2e5, p(0.5, "1")).unwrap()
}

fn limits() -> ValidityLimits {
    ValidityLimits::new(1500.0, 1e-3, 1e-9).unwrap()
}

fn start(g: f64) -> CoupledState {
    CoupledState::charged(g, V0).unwrap()
}

/// One stress segment of `steps` of `dt` from `start` on `source`, the spot
/// growing under [`law`].
fn segment(
    start: &CoupledState,
    source: &CapacitiveSource,
    hot: &SpotHeating,
    dt: f64,
    steps: usize,
) -> CoupledDischarge {
    continue_discharge_with(
        start,
        source,
        |t, v| law().alpha(t, v),
        hot,
        dt,
        steps,
        &limits(),
    )
    .unwrap()
}

/// A spot held at fixed resistance: the growth rate is zero.
fn fixed(start: &CoupledState, s: &CapacitiveSource, dt: f64, steps: usize) -> CoupledDischarge {
    continue_discharge_with(start, s, |_, _| Ok(0.0), &cold(), dt, steps, &limits()).unwrap()
}

fn close(a: f64, b: f64, tol: f64) -> bool {
    (a - b).abs() <= tol * a.abs().max(b.abs())
}

/// The samples of the `parts` in sequence (each part's first sample is the
/// previous part's last), against the `whole` run sample by sample, to a
/// relative `tol`. Time is compared absolutely.
fn assert_same_history(whole: &CoupledDischarge, parts: &[&CoupledDischarge], tol: f64) {
    let mut joined: Vec<frenkel::growth::Sample> = Vec::new();
    for (n, d) in parts.iter().enumerate() {
        if n > 0 {
            assert_eq!(
                d.start,
                parts[n - 1].end,
                "segment {n} must start where the last ended"
            );
        }
        joined.extend(
            d.trajectory
                .samples
                .iter()
                .skip(if n > 0 { 1 } else { 0 })
                .copied(),
        );
    }
    assert_eq!(joined.len(), whole.trajectory.samples.len());
    for (k, (a, b)) in joined.iter().zip(&whole.trajectory.samples).enumerate() {
        assert!(
            (a.t - b.t).abs() < 1e-12,
            "t at sample {k}: {} vs {}",
            a.t,
            b.t
        );
        for (name, x, y) in [
            ("G_BD", a.g_bd, b.g_bd),
            ("I_BD", a.i_bd, b.i_bd),
            ("V_spot", a.v_spot, b.v_spot),
            ("T_spot", a.t_spot, b.t_spot),
            ("alpha", a.alpha, b.alpha),
        ] {
            assert!(
                close(x, y, tol),
                "{name} at sample {k} (t = {}): {x} vs {y}",
                a.t
            );
        }
        assert_eq!(a.flags, b.flags, "flags at sample {k}");
    }
    // The energy account telescopes: the segments' energies sum to the whole.
    let sum = |f: fn(&CoupledDischarge) -> f64| parts.iter().map(|d| f(d)).sum::<f64>();
    for (name, whole_e, parts_e) in [
        (
            "delivered",
            whole.delivered_energy,
            sum(|d| d.delivered_energy),
        ),
        (
            "series",
            whole.series_dissipation,
            sum(|d| d.series_dissipation),
        ),
    ] {
        assert!(
            rel_err_ref(parts_e, whole_e) < tol,
            "{name}: {parts_e} vs {whole_e}"
        );
    }
    let last = parts.last().unwrap();
    assert!(rel_err_ref(last.end.delivered, whole.end.delivered) < tol);
    assert!(rel_err_ref(last.end.series, whole.end.series) < tol);
}

// --- An unchanged state continued is the uninterrupted trajectory -----------

#[test]
fn an_unchanged_state_continued_reproduces_the_uninterrupted_trajectory() {
    let (s, hot) = (source(C, R, 0.0), heating());
    let whole = segment(&start(G0), &s, &hot, DT, STEPS);
    // Two segments, the boundary anywhere.
    for split in [1_usize, 500, 700, STEPS - 1] {
        let one = segment(&start(G0), &s, &hot, DT, split);
        let two = segment(&one.end, &s, &hot, DT, STEPS - split);
        assert_eq!(two.start, one.end);
        assert_same_history(&whole, &[&one, &two], 1e-12);
    }
    // Three.
    let one = segment(&start(G0), &s, &hot, DT, 300);
    let two = segment(&one.end, &s, &hot, DT, 500);
    let three = segment(&two.end, &s, &hot, DT, 700);
    assert_same_history(&whole, &[&one, &two, &three], 1e-12);

    // With inductance, the inductor carries its current across the boundary.
    let (s, hot) = (source(1e-4, 10.0, 1e-3), weak());
    let first = segment(&start(1e-3), &s, &hot, 3e-7, 20_000);
    let one = segment(&start(1e-3), &s, &hot, 3e-7, 7000);
    assert!(
        one.end.inductor_current > 1e-3 * one.peak_current && one.end.inductor_current > 0.0,
        "the boundary must fall inside the current: {}",
        one.end.inductor_current
    );
    let two = segment(&one.end, &s, &hot, 3e-7, 13_000);
    assert_eq!(two.start, one.end);
    assert_same_history(&first, &[&one, &two], 1e-12);
}

#[test]
fn a_fresh_state_through_the_continuation_is_the_fresh_discharge_bit_for_bit() {
    let cases: Vec<(f64, f64, f64, f64, SpotHeating, f64, usize)> = vec![
        (C, R, 0.0, G0, heating(), DT, 600),
        (1e-4, 10.0, 1e-3, 1e-3, weak(), 3e-7, 600),
    ];
    for (c, r, l, g0, hot, dt, steps) in cases {
        let s = source(c, r, l);
        let fresh = discharge(&s, &law(), &hot, g0, dt, steps, &limits()).unwrap();
        let continued = continue_discharge_with(
            &start(g0),
            &s,
            |t, v| law().alpha(t, v),
            &hot,
            dt,
            steps,
            &limits(),
        )
        .unwrap();
        assert_eq!(fresh, continued, "C = {c}, L = {l}");
        assert_eq!(fresh.start, start(g0));
        assert_eq!(fresh.end.t, (steps as f64) * dt);
        assert_eq!(fresh.end.delivered, fresh.delivered_energy);
    }
    // With a surviving barrier and a parallel leakage.
    let pts = (-40..=40)
        .map(|k| {
            let v = f64::from(k) * 0.05;
            (v, 1.0e-6 * (v / 0.3).sinh())
        })
        .collect();
    let table = BarrierTable::new(pts, "assumed: synthetic sinh fixture", 0.1).unwrap();
    let spot = PathBarrierSpot::new(1.0 / G0, Some(table)).unwrap();
    let s = source(1e-5, 1e2, 0.0);
    let fresh = discharge_spot_with(
        &s,
        |t, v| law().alpha(t, v),
        &heating(),
        &spot,
        2e-6,
        DT,
        600,
        &limits(),
    )
    .unwrap();
    let continued = continue_discharge_spot_with(
        &start(G0),
        &s,
        |t, v| law().alpha(t, v),
        &heating(),
        &spot,
        2e-6,
        DT,
        600,
        &limits(),
    )
    .unwrap();
    assert_eq!(fresh, continued);
}

// --- Fixed path resistance: the RC / RLC closed forms across the boundary ---

#[test]
fn a_fixed_spot_continued_reproduces_the_rc_closed_form() {
    let (r, r_spot, c) = (50.0, 150.0, 1e-6);
    let tau = (r + r_spot) * c;
    let dt = tau / 200.0;
    let s = source(c, r, 0.0);
    let one = fixed(
        &CoupledState::charged(1.0 / r_spot, V0).unwrap(),
        &s,
        dt,
        500,
    );
    let two = fixed(&one.end, &s, dt, 1500);
    assert_eq!(two.start, one.end);
    assert_eq!(
        two.initial_energy,
        one.remaining_energy + one.inductor_energy
    );
    let e0 = 0.5 * c * V0 * V0;
    for (k, smp) in two.trajectory.samples.iter().enumerate() {
        let t = smp.t;
        let v = V0 * (-t / tau).exp();
        assert!((two.cap_voltage[k] - v).abs() < 1e-9 * V0, "v at {t}");
        assert!(
            (smp.i_bd - v / (r + r_spot)).abs() < 1e-9 * V0 / (r + r_spot),
            "i at {t}"
        );
        assert!(
            (smp.v_spot - v * r_spot / (r + r_spot)).abs() < 1e-9 * V0,
            "v_spot at {t}"
        );
        assert!((smp.g_bd - 1.0 / r_spot).abs() < 1e-12 / r_spot);
    }
    // The segment starts from the energy stored at the boundary and delivers
    // the spot's share of what drains after it.
    let t_b = one.end.t;
    let stored_b = e0 * (-2.0 * t_b / tau).exp();
    assert!(rel_err_ref(two.initial_energy, stored_b) < 1e-9);
    let t_end = two.end.t;
    let exact = stored_b * r_spot / (r + r_spot) * (1.0 - (-2.0 * (t_end - t_b) / tau).exp());
    assert!(rel_err_ref(two.delivered_energy, exact) < 1e-8);
    assert!(two.energy_residual().abs() < 1e-9 * e0);
    assert_eq!(two.end.inductor_current, 0.0);
}

#[test]
fn a_fixed_spot_continued_reproduces_the_underdamped_rlc_closed_form() {
    // R_t = 1 ohm, L = C = 1e-6: alpha = 5e5 /s < w0 = 1e6 rad/s.
    let (r, r_spot, l, c): (f64, f64, f64, f64) = (0.5, 0.5, 1e-6, 1e-6);
    let alpha = (r + r_spot) / (2.0 * l);
    let w0 = 1.0 / (l * c).sqrt();
    let wd = (w0 * w0 - alpha * alpha).sqrt();
    let closed = |t: f64| {
        let env = (-alpha * t).exp();
        (
            V0 * env * ((wd * t).cos() + alpha / wd * (wd * t).sin()),
            V0 / (l * wd) * env * (wd * t).sin(),
        )
    };
    let dt = 2e-9;
    let s = source(c, r, l);
    let one = fixed(
        &CoupledState::charged(1.0 / r_spot, V0).unwrap(),
        &s,
        dt,
        1700,
    );
    let two = fixed(&one.end, &s, dt, 3300);
    assert_eq!(two.start, one.end);
    assert!(one.end.inductor_current > 1e-2, "the boundary rings");
    let z0 = (l / c).sqrt();
    for (k, smp) in two.trajectory.samples.iter().enumerate() {
        let (v, i) = closed(smp.t);
        assert!((two.cap_voltage[k] - v).abs() < 1e-7 * V0, "v at {}", smp.t);
        assert!((smp.i_bd - i).abs() * z0 < 1e-7 * V0, "i at {}", smp.t);
        // With `L > 0` the loop current is the inductor's, the carried state.
        assert_eq!(two.source_current[k], smp.i_bd);
    }
    let (v_b, i_b) = closed(one.end.t);
    assert!(rel_err_ref(one.end.inductor_current, i_b) < 1e-6);
    assert!(rel_err_ref(one.end.cap_voltage, v_b) < 1e-6);
    let stored_b = 0.5 * c * v_b * v_b + 0.5 * l * i_b * i_b;
    assert!(rel_err_ref(two.initial_energy, stored_b) < 1e-6);
    assert_eq!(two.end.inductor_current, two.source_current[3300]);
    assert_eq!(one.end.inductor_current, one.source_current[1700]);
    assert!(two.energy_residual().abs() < 1e-9 * 0.5 * c * V0 * V0);
}

// --- The energy account across boundaries -----------------------------------

#[test]
fn source_work_reconciles_with_stored_energy_and_dissipation_across_segments() {
    // The step resolves `R C = 1 ms` a hundred times over, so the RK4 energy
    // account of a full drain through the series resistance is below 1e-7.
    let dt = 1e-5;
    let hot = heating();
    // 1. The capacitor drains into the growing spot.
    let one = segment(&start(G0), &source(C, R, 0.0), &hot, dt, 15_000);
    // 2. The recharge branch on: the supply refills the capacitor while the
    //    spot keeps growing.
    let rc = Recharge::new(p(V0, unit::VOLTAGE), p(1e3, unit::RESISTANCE)).unwrap();
    let recharging = CapacitiveSource::new(
        p(C, CAPACITANCE_UNIT),
        p(V0, unit::VOLTAGE),
        p(R, unit::RESISTANCE),
        p(0.0, INDUCTANCE_UNIT),
        Some(rc),
    )
    .unwrap();
    let two = segment(&one.end, &recharging, &hot, dt, 9_000);
    assert!(two.supplied_energy > 0.0 && two.charge_dissipation > 0.0);
    // 3. A later pulse: the source recharged to V0 after a pause of 1 s.
    let three_start = two.end.recharged(V0, 1.0).unwrap();
    let three = segment(&three_start, &source(C, R, 0.0), &hot, dt, 3_000);
    let parts = [&one, &two, &three];

    // Per segment: stored at the start + supplied = dissipated + stored at the end.
    for (n, d) in parts.iter().enumerate() {
        let scale = d.initial_energy + d.supplied_energy;
        println!(
            "segment {}: |energy_residual| / (stored + supplied) = {:.3e}, G_BD at the end {:.3e} S",
            n + 1,
            d.energy_residual().abs() / scale,
            d.end.g_bd
        );
        assert!(
            d.energy_residual().abs() < 1e-6 * scale,
            "segment {}: {}",
            n + 1,
            d.energy_residual()
        );
    }
    // Nothing resets: the account is cumulative, and each segment starts
    // where the last ended.
    assert_eq!(two.start, one.end);
    assert_eq!(three.start, three_start);
    let sum = |f: fn(&CoupledDischarge) -> f64| parts.iter().map(|d| f(d)).sum::<f64>();
    for (name, total, s) in [
        (
            "delivered",
            three.end.delivered,
            sum(|d| d.delivered_energy),
        ),
        ("series", three.end.series, sum(|d| d.series_dissipation)),
        ("supplied", three.end.supplied, sum(|d| d.supplied_energy)),
        ("charge", three.end.charge, sum(|d| d.charge_dissipation)),
    ] {
        assert!(rel_err_ref(s, total) < 1e-12, "{name}: {s} vs {total}");
    }
    // An unchanged boundary carries the stored energy bit for bit.
    assert_eq!(
        two.initial_energy,
        one.remaining_energy + one.inductor_energy
    );
    // A recharge is source work the caller added, and it is visible.
    let stored_end = |d: &CoupledDischarge| d.remaining_energy + d.inductor_energy;
    assert_eq!(two.initial_energy - stored_end(&one), 0.0);
    let recharge = three.initial_energy - stored_end(&two);
    assert!(recharge > 0.0);
    assert!(
        rel_err_ref(
            recharge,
            0.5 * C * (V0 * V0 - two.end.cap_voltage * two.end.cap_voltage)
        ) < 1e-12
    );
    // Over the whole history the source work is the dissipation plus what is stored.
    let work = one.initial_energy + sum(|d| d.supplied_energy) + recharge;
    let spent = sum(|d| d.delivered_energy + d.series_dissipation + d.charge_dissipation)
        + stored_end(&three);
    assert!(rel_err_ref(spent, work) < 1e-6, "{spent} vs {work}");
}

#[test]
fn a_segment_ending_with_negative_supplied_energy_can_be_continued() {
    // A recharge supply well below the capacitor voltage: the capacitor
    // pushes charge back into it, so the supplied energy `V_s i_s` is
    // negative. The segment balances, and the handoff must not refuse it.
    let rc = Recharge::new(p(0.1, unit::VOLTAGE), p(1e3, unit::RESISTANCE)).unwrap();
    let src = CapacitiveSource::new(
        p(C, CAPACITANCE_UNIT),
        p(V0, unit::VOLTAGE),
        p(R, unit::RESISTANCE),
        p(0.0, INDUCTANCE_UNIT),
        Some(rc),
    )
    .unwrap();
    let one = fixed(&start(G0), &src, 1e-5, 200);
    assert!(one.supplied_energy < 0.0 && one.end.supplied < 0.0);
    assert!(one.end.cap_voltage > 0.1);
    assert!(one.energy_residual().abs() < 1e-6 * one.initial_energy);
    let two = fixed(&one.end, &src, 1e-5, 200);
    assert_eq!(two.start, one.end);
    assert!(
        two.energy_residual().abs() < 1e-6 * (two.initial_energy + two.supplied_energy.abs()),
        "{}",
        two.energy_residual()
    );
    assert!(rel_err_ref(one.supplied_energy + two.supplied_energy, two.end.supplied) < 1e-12);
    // A negative dissipated energy is still refused.
    let bad = CoupledState {
        charge: -1.0,
        ..one.end
    };
    assert!(matches!(
        continue_discharge_with(&bad, &src, |_, _| Ok(0.0), &cold(), 1e-5, 1, &limits()),
        Err(CoupledError::Growth(GrowthError::Negative(
            "charge dissipation"
        )))
    ));
}

// --- Zero drive and the sub-threshold spot ----------------------------------

#[test]
fn zero_drive_gives_zero_input_energy_and_the_spot_does_not_change() {
    let zero = CoupledState::charged(G0, 0.0).unwrap();
    let d = segment(&zero, &source(C, R, 0.0), &heating(), DT, 1000);
    for e in [
        d.initial_energy,
        d.delivered_energy,
        d.series_dissipation,
        d.supplied_energy,
        d.charge_dissipation,
        d.remaining_energy,
        d.inductor_energy,
        d.delivered_fraction(),
        d.energy_residual(),
    ] {
        assert_eq!(e, 0.0);
    }
    assert_eq!(d.end.t, 1000.0 * DT);
    assert_eq!(d.end.cap_voltage, 0.0);
    assert!((d.end.g_bd / G0 - 1.0).abs() < 1e-15);
    for s in &d.trajectory.samples {
        assert_eq!(s.g_bd.to_bits(), d.trajectory.samples[0].g_bd.to_bits());
        assert_eq!(s.i_bd, 0.0);
        assert_eq!(s.v_spot, 0.0);
        assert_eq!(s.t_spot, 300.0);
        assert_eq!(s.alpha, 0.0);
    }
    assert!(!d.trajectory.samples[0].flags.any());

    // Below a stated threshold the spot does not change within the window.
    // The threshold is read off the law: `alpha(T0, V_th) t_obs < eps`, the
    // stop criterion, so growth is stopped from the first sample, and the
    // growth over the window is bounded by `alpha(T0, V_th) t_obs`.
    let (v_th, t_obs, eps) = (1e-6, 1.0, 1e-9);
    let a_th = law().alpha(300.0, v_th).unwrap();
    assert!(a_th > 0.0 && a_th * t_obs < 0.2 * eps);
    let stop = StopCriterion::new(t_obs, eps).unwrap();
    assert!(stop.is_stopped(a_th));
    let d = segment(
        &CoupledState::charged(G0, v_th).unwrap(),
        &source(C, R, 0.0),
        &heating(),
        1e-3,
        1000,
    );
    assert_eq!(stop_index(&d.trajectory, &stop).unwrap(), Some(0));
    assert_eq!(d.end.t, t_obs);
    // `V_spot <= V_th` and `T_spot - T0` is 1e-10 K, so the growth is bounded.
    let grown = (d.end.g_bd / G0).ln();
    assert!((0.0..=1.01 * a_th * t_obs).contains(&grown), "{grown}");
    assert!(grown < eps, "{grown}");
}

// --- Circuit equations after contact, and what is refused -------------------

#[test]
fn the_loop_equations_hold_after_contact_in_every_segment() {
    // A step that resolves `R C` a hundred times over, so the second-order
    // trapezoid check on the capacitor is sharp.
    let dt = DT / 10.0;
    let (s, hot) = (source(C, R, 0.0), heating());
    let one = segment(&start(G0), &s, &hot, dt, 4_000);
    let two = segment(&one.end, &s, &hot, dt, 11_000);
    for d in [&one, &two] {
        for k in 0..d.trajectory.samples.len() {
            let smp = &d.trajectory.samples[k];
            let (v, i) = (d.cap_voltage[k], d.source_current[k]);
            // Kirchhoff's voltage law: v = R i + V_spot.
            assert!(
                (v - R * i - smp.v_spot).abs() < 1e-9 * V0,
                "KVL at sample {k}"
            );
            // The ohmic path: V_spot = i_path / G_BD.
            assert!((smp.v_spot * smp.g_bd - d.path_current[k]).abs() < 1e-9 * d.peak_current);
            // `L = 0`: the loop is algebraic, i = v / (R + 1 / G_BD).
            let rt = R + 1.0 / smp.g_bd;
            assert!((i * rt - v).abs() < 1e-9 * V0, "loop at sample {k}");
        }
        // The capacitor: C dv/dt = -i, by the trapezoid rule between samples.
        // For a current moving like exp(+-rate t) the rule's relative error
        // is (rate dt)^2 / 12; the two rates are the growth `alpha` and the
        // loop's `1 / (R_t C)`, and the heating feedback makes the growth
        // faster than exponential, so the bound is six times that estimate
        // (measured maximum 0.68 of it over the samples of this run).
        for k in 0..d.cap_voltage.len() - 1 {
            let i = 0.5 * (d.source_current[k] + d.source_current[k + 1]);
            let lhs = C * (d.cap_voltage[k + 1] - d.cap_voltage[k]);
            let rhs = -dt * i;
            let smp = &d.trajectory.samples[k];
            let rate_dt = (smp.alpha + 1.0 / ((R + 1.0 / smp.g_bd) * C)) * dt;
            assert!(
                close(lhs, rhs, 1e-7 + rate_dt * rate_dt / 2.0),
                "C dv/dt = -i near sample {k}: {lhs} vs {rhs}"
            );
        }
    }

    // With inductance the loop equation is differential,
    // L di/dt = v - R i - V_spot, so `v = R i + V_spot` is no longer an
    // identity. It is checked by the trapezoid rule on the fixed-spot RLC
    // run of the closed-form test, whose step resolves `L / R_t` five
    // hundred times over, on both sides of its boundary.
    let (r, r_spot, l, c): (f64, f64, f64, f64) = (0.5, 0.5, 1e-6, 1e-6);
    let dt = 2e-9;
    let s = source(c, r, l);
    let one = fixed(
        &CoupledState::charged(1.0 / r_spot, V0).unwrap(),
        &s,
        dt,
        1700,
    );
    let two = fixed(&one.end, &s, dt, 3300);
    for d in [&one, &two] {
        let inductor_voltage =
            |k: usize| d.cap_voltage[k] - r * d.source_current[k] - d.trajectory.samples[k].v_spot;
        for k in 0..d.source_current.len() - 1 {
            let lhs = l * (d.source_current[k + 1] - d.source_current[k]);
            let rhs = dt * 0.5 * (inductor_voltage(k) + inductor_voltage(k + 1));
            // The rule's error is `V0 dt (w_d dt)^2 / 12` in absolute terms,
            // so the bound has an absolute part for the zero crossings.
            assert!(
                (lhs - rhs).abs() <= 1e-5 * rhs.abs() + 1e-6 * V0 * dt,
                "L di/dt near sample {k}: {lhs} vs {rhs}"
            );
        }
        // The loop current is the inductor's, the state carried across.
        assert_eq!(
            d.end.inductor_current,
            d.source_current[d.source_current.len() - 1]
        );
    }
    // A growing spot with inductance carries the same algebraic facts.
    let (s, hot) = (source(1e-4, 10.0, 1e-3), weak());
    let one = segment(&start(1e-3), &s, &hot, 3e-7, 3000);
    let two = segment(&one.end, &s, &hot, 3e-7, 3000);
    for d in [&one, &two] {
        for k in 0..d.trajectory.samples.len() {
            let smp = &d.trajectory.samples[k];
            assert!((smp.v_spot * smp.g_bd - d.path_current[k]).abs() < 1e-9 * d.peak_current);
            assert_eq!(d.source_current[k], d.path_current[k]);
        }
        assert_eq!(
            d.end.inductor_current,
            d.source_current[d.source_current.len() - 1]
        );
    }
}

#[test]
fn an_ideal_path_and_a_dropped_inductor_current_are_refused_not_shorted() {
    let s = source(C, R, 0.0);
    let go = |st: &CoupledState| {
        continue_discharge_with(
            st,
            &s,
            |t, v| law().alpha(t, v),
            &heating(),
            DT,
            10,
            &limits(),
        )
    };
    // An ideal path is not a state.
    for (g, want) in [
        (f64::INFINITY, GrowthError::NotFinite("G_BD")),
        (0.0, GrowthError::NotPositive("G_BD")),
        (f64::NAN, GrowthError::NotFinite("G_BD")),
    ] {
        let e = go(&CoupledState {
            g_bd: g,
            ..start(G0)
        })
        .unwrap_err();
        assert_eq!(e, CoupledError::Growth(want), "G_BD = {g}");
    }
    // An almost ideal path shorting an ideal source (R = 0, L = 0) is an
    // error, never a silent short.
    let bare = source(C, 0.0, 0.0);
    let e = continue_discharge_with(
        &CoupledState::charged(f64::MAX, V0).unwrap(),
        &bare,
        |t, v| law().alpha(t, v),
        &heating(),
        DT,
        10,
        &limits(),
    )
    .unwrap_err();
    assert_eq!(
        e,
        CoupledError::Growth(GrowthError::Thermal(ThermalError::NotFinite("power")))
    );
    // Behind a series resistance the same path is a finite current, V_spot -> 0.
    let d = continue_discharge_with(
        &CoupledState::charged(f64::MAX, V0).unwrap(),
        &s,
        |t, v| law().alpha(t, v),
        &heating(),
        DT,
        10,
        &limits(),
    )
    .unwrap();
    assert!(rel_err_ref(d.trajectory.samples[0].i_bd, V0 / R) < 1e-12);
    assert!(d.trajectory.samples[0].v_spot.abs() < 1e-300);

    // Other fields out of range.
    for (st, want) in [
        (
            CoupledState {
                t: -1.0,
                ..start(G0)
            },
            GrowthError::Negative("t"),
        ),
        (
            CoupledState {
                t: f64::NAN,
                ..start(G0)
            },
            GrowthError::NotFinite("t"),
        ),
        (
            CoupledState {
                cap_voltage: f64::NAN,
                ..start(G0)
            },
            GrowthError::NotFinite("cap_voltage"),
        ),
        (
            CoupledState {
                delivered: -1.0,
                ..start(G0)
            },
            GrowthError::Negative("delivered energy"),
        ),
        (
            CoupledState {
                supplied: f64::INFINITY,
                ..start(G0)
            },
            GrowthError::NotFinite("supplied energy"),
        ),
    ] {
        let e = go(&st).unwrap_err();
        assert_eq!(e, CoupledError::Growth(want));
    }

    // An inductor current carried into a source without inductance: the
    // energy L i^2 / 2 would be dropped, so it is refused until the caller
    // drops it explicitly.
    let (s, hot) = (source(1e-4, 10.0, 1e-3), weak());
    let one = segment(&start(1e-3), &s, &hot, 3e-7, 7000);
    assert!(one.end.inductor_current > 0.0);
    let no_l = source(1e-4, 10.0, 0.0);
    let e = continue_discharge_with(
        &one.end,
        &no_l,
        |t, v| law().alpha(t, v),
        &hot,
        3e-7,
        10,
        &limits(),
    )
    .unwrap_err();
    assert_eq!(
        e,
        CoupledError::Continuation(ContinuationError::CurrentWithoutInductance)
    );
    assert!(e.to_string().contains("no inductance"), "{e}");
    let explicit = CoupledState {
        inductor_current: 0.0,
        ..one.end
    };
    assert!(continue_discharge_with(
        &explicit,
        &no_l,
        |t, v| law().alpha(t, v),
        &hot,
        3e-7,
        10,
        &limits()
    )
    .is_ok());
    // Into an inductive source it is carried.
    assert!(continue_discharge_with(
        &one.end,
        &s,
        |t, v| law().alpha(t, v),
        &hot,
        3e-7,
        10,
        &limits()
    )
    .is_ok());

    // The boundary helpers.
    assert!(matches!(
        start(G0).after_pause(-1.0),
        Err(GrowthError::Negative("pause"))
    ));
    assert!(matches!(
        start(G0).recharged(f64::NAN, 0.0),
        Err(GrowthError::NotFinite("V0"))
    ));
    assert!(matches!(
        CoupledState::charged(0.0, V0),
        Err(GrowthError::NotPositive("G_BD"))
    ));
    let later = start(G0).recharged(1.0, 2.0).unwrap();
    assert_eq!(later.t, 2.0);
    assert_eq!(later.cap_voltage, 1.0);
    assert_eq!(later.g_bd, G0);
}

// --- Heat: the spatial field is a separate observable ------------------------

/// A 9 x 9 x 9 cube of 0.5 nm cells, the outer layer a 300 K sink (the
/// module doc example of `thermal::field`); returns the field and its centre.
fn heat_field() -> (HeatField, usize) {
    let kappa = Parameter::new(
        1.4,
        "W/(m K)",
        Source::Citation("doi:10.1063/1.4882116"),
        None,
    );
    let rho_c = Parameter::assumed(2.0e6, "J/(m^3 K)");
    let film = Material::new(kappa, rho_c).unwrap();
    let n = 9;
    let grid = Grid::new(n, n, n, 0.5e-9).unwrap();
    let cells = (0..grid.cell_count())
        .map(|i| {
            let (x, y, z) = grid.coords(i);
            if [x, y, z].iter().any(|&v| v == 0 || v == n - 1) {
                Cell::Sink(300.0)
            } else {
                Cell::Medium(0)
            }
        })
        .collect();
    let field = HeatField::new(grid, vec![film], cells).unwrap();
    let centre = field.grid().index(4, 4, 4).unwrap();
    (field, centre)
}

/// The heat (J) retained in the medium of `field` above its 300 K sinks.
fn retained(field: &HeatField, t: &[f64]) -> f64 {
    let h = field.grid().spacing();
    let rho_c = field.materials()[0].heat_capacity().value();
    field
        .cells()
        .iter()
        .zip(t)
        .filter(|(c, _)| matches!(c, Cell::Medium(_)))
        .map(|(_, &x)| rho_c * h * h * h * (x - 300.0))
        .sum()
}

#[test]
fn retained_heat_cools_through_the_sinks_and_a_held_power_is_the_spatial_reference() {
    let (field, centre) = heat_field();
    let (kappa, rho_c) = (
        field.materials()[0].kappa().value(),
        field.materials()[0].heat_capacity().value(),
    );
    // The Joule heat of the first sample of the generic example, held.
    let one = segment(&start(G0), &source(C, R, 0.0), &heating(), DT, 10);
    let first = one.trajectory.samples[0];
    let power = heating().f2().value() * first.v_spot * first.i_bd;
    assert!(power > 1e-6 && power < 3e-6, "{power}");
    // With zero electrical drive there is no heat to retain.
    let zero = segment(
        &CoupledState::charged(G0, 0.0).unwrap(),
        &source(C, R, 0.0),
        &heating(),
        DT,
        10,
    );
    assert_eq!(
        heating().f2().value()
            * zero.trajectory.samples[0].v_spot
            * zero.trajectory.samples[0].i_bd,
        0.0
    );
    let ambient = field
        .steady(&field.point_source(centre, 0.0).unwrap())
        .unwrap();
    assert!(ambient.iter().all(|&x| (x - 300.0).abs() < 1e-9));
    // Conducting and exposed are separate observables: the zero-drive spot
    // still conducts, and exposes nothing.
    assert!((zero.end.g_bd / G0 - 1.0).abs() < 1e-15);
    assert_eq!(
        isotherm(&field, &ambient, centre, 310.0).unwrap().cells(),
        0
    );

    // A held power: the transient reaches the existing reference, the steady
    // solve, and in it all the power leaves through the sinks.
    let q = field.point_source(centre, power).unwrap();
    let steady = field.steady(&q).unwrap();
    let l = 7.0 * field.grid().spacing();
    let t_diff = diffusion_time(l, kappa, rho_c).unwrap();
    let mut t = vec![300.0; field.grid().cell_count()];
    for _ in 0..40 {
        t = field.step(&t, &q, t_diff).unwrap();
    }
    for (a, b) in t.iter().zip(&steady) {
        assert!((a - b).abs() <= 1e-9 * (b - 300.0), "{a} vs {b}");
    }
    assert!(rel_err_ref(field.sink_heat_flow(&steady).unwrap(), power) < 1e-9);
    // Temperature exposure: the region above a threshold is a property of
    // the field, reported apart from the conducting spot.
    let warm = isotherm(&field, &steady, centre, 310.0).unwrap();
    assert!(
        warm.cells() > 0 && warm.radius(Radius::Reach) > 0.0,
        "{}",
        warm.cells()
    );

    // A pause with the drive off: the retained heat leaves through the sinks
    // and nothing else. Backward Euler gives the exact discrete balance
    // `E_old - E_new = dt * sink_flow(T_new)`, up to the stencil solver's
    // tolerance; that is relative to the whole temperature (a 300 K
    // baseline), not to the change, so it is an absolute floor of
    // `tolerance * (heat capacity of the medium) * 300 K`.
    let h = field.grid().spacing();
    let n_medium = field
        .cells()
        .iter()
        .filter(|c| matches!(c, Cell::Medium(_)))
        .count();
    let floor = Settings::default().tolerance * rho_c * h * h * h * n_medium as f64 * 300.0 * 4.0;
    let dt = t_diff / 8.0;
    let zero_q = vec![0.0; field.grid().cell_count()];
    let e0 = retained(&field, &steady);
    assert!(e0 > 0.0);
    let (mut t, mut e_prev, mut left) = (steady.clone(), e0, 0.0);
    let (mut first, mut worst, mut steps) = (0.0_f64, 0.0_f64, 0_usize);
    while e_prev > 1e-6 * e0 {
        let next = field.step(&t, &zero_q, dt).unwrap();
        let out = field.sink_heat_flow(&next).unwrap();
        let e_new = retained(&field, &next);
        assert!(out > 0.0, "heat must keep leaving");
        assert!(e_new < e_prev, "the medium must keep cooling");
        let err = ((e_prev - e_new) - dt * out).abs();
        if steps == 0 {
            first = err / (dt * out);
        }
        worst = worst.max(err);
        assert!(
            err <= 1e-9 * dt * out + floor,
            "cooling balance: {} vs {}",
            e_prev - e_new,
            dt * out
        );
        left += dt * out;
        e_prev = e_new;
        t = next;
        steps += 1;
    }
    println!(
        "cooling: {steps} steps of t_diff / 8 down to 1e-6 of the retained heat; the balance \
         holds to {first:.3e} of dt * sink_flow on the first step, and the error stays below \
         {worst:.3e} J (floor {floor:.3e} J) while the heat that leaves falls six decades"
    );
    assert!(
        rel_err_ref(left, e0 - e_prev) < 1e-9,
        "all the heat that left the medium went through the sinks"
    );
    // On to ambient: the field cools to the sink temperature through them.
    for _ in 0..40 {
        t = field.step(&t, &zero_q, t_diff).unwrap();
    }
    assert!(t.iter().all(|&x| (x - 300.0) < 1e-9 && (300.0 - x) < 1e-6));
    assert!(retained(&field, &t).abs() < 1e-9 * e0);

    // The field never feeds back: with the same electrical state the
    // continued transient is the same bits whether a field was heated or not.
    let s = source(C, R, 0.0);
    let hot = heating();
    let a = segment(&one.end, &s, &hot, DT, 100);
    let _ = field.step(&steady, &q, dt).unwrap();
    let b = segment(&one.end, &s, &hot, DT, 100);
    assert_eq!(a, b);
    assert_eq!(a.start, one.end);
}

// --- Restart in the soft and in the hard regime -----------------------------

fn criteria() -> RegimeCriteria {
    RegimeCriteria {
        i_fail: 1e-4,
        t_obs: 0.1,
        hard_fraction: 0.5,
        stall_eps: 5e-2,
    }
}

#[test]
fn a_restart_from_a_soft_and_from_a_hard_spot_keeps_its_regime() {
    let stop = StopCriterion::new(0.1, 5e-2).unwrap();
    let hot = heating();
    // Energy governed (C = 10 nF behind 10 kohm): the spot stays soft.
    // Current governed (C = 0.1 F behind 10 kohm): the failure current is
    // reached early. Each as two segments; the regime is read on the joined
    // trajectory, whose time is continuous from zero.
    for (c, soft) in [(1e-8_f64, true), (1e-1, false)] {
        let dt = (1.0e4 * c / 3.0).min(1e-3);
        let steps = (0.5 / dt).round() as usize;
        let s = source(c, 1e4, 0.0);
        let one = segment(&start(G0), &s, &hot, dt, steps / 5);
        let two = segment(&one.end, &s, &hot, dt, steps - steps / 5);
        assert_eq!(two.start, one.end);
        let mut samples = one.trajectory.samples.clone();
        samples.extend(two.trajectory.samples.iter().skip(1).copied());
        let joined = Trajectory { samples };
        let class = classify(&joined, &criteria()).unwrap();
        let k_stop = stop_index(&joined, &stop).unwrap();
        if soft {
            assert_eq!(class.regime, Regime::StableSoft, "C = {c}");
            assert!(class.t_fail.is_none());
            let r = 1.0 / joined.samples[k_stop.unwrap()].g_bd;
            assert!(rel_err_ref(r, 1.0 / G0) < 2e-2, "{r}");
        } else {
            assert_eq!(class.regime, Regime::Hard, "C = {c}");
            assert!(class.t_fail.unwrap() < 0.05);
        }
        // The segment's own report reads its stop on its own trajectory.
        let rep = two.report(&stop, &criteria()).unwrap();
        assert_eq!(
            rep.r_spot_final,
            stop_index(&two.trajectory, &stop)
                .unwrap()
                .map(|k| 1.0 / two.trajectory.samples[k].g_bd)
        );
        assert_eq!(rep.label, MODEL_PREDICTION);
    }
}

// --- Step refinement and deterministic replay -------------------------------

/// `ln G_BD` and the cumulative delivered energy at `t_end` of the generic
/// example run as two segments with the boundary at three tenths, at step `h`.
fn at_t_end(h: f64, t_end: f64) -> (f64, f64) {
    let steps = (t_end / h).round() as usize;
    let (s, hot) = (source(C, R, 0.0), heating());
    let one = segment(&start(G0), &s, &hot, h, steps * 3 / 10);
    let two = segment(&one.end, &s, &hot, h, steps - steps * 3 / 10);
    assert_eq!(two.start, one.end);
    (two.end.g_bd.ln(), two.end.delivered)
}

#[test]
fn the_continued_trajectory_converges_with_the_step() {
    let t_end = 0.45;
    let runs: Vec<_> = [DT, DT / 2.0, DT / 4.0]
        .iter()
        .map(|&h| at_t_end(h, t_end))
        .collect();
    println!("continued, dt, dt/2, dt/4 (ln G_BD, delivered J)");
    for (h, x) in [DT, DT / 2.0, DT / 4.0].iter().zip(&runs) {
        println!("  dt = {h:.3e}: {:.12e} {:.12e}", x.0, x.1);
    }
    for q in 0..2 {
        let pick = |x: &(f64, f64)| if q == 0 { x.0 } else { x.1 };
        let d1 = (pick(&runs[0]) - pick(&runs[1])).abs();
        let d2 = (pick(&runs[1]) - pick(&runs[2])).abs();
        println!("  quantity {q}: |x(dt) - x(dt/2)| = {d1:.3e}, |x(dt/2) - x(dt/4)| = {d2:.3e}");
        // Fourth order: the successive differences shrink by at least 4 per
        // halving (second order or better), or are at the rounding floor.
        assert!(
            d2 <= d1 / 4.0 || d2 < 1e-12 * pick(&runs[2]).abs().max(1.0),
            "quantity {q}: {d1:e} then {d2:e}"
        );
    }
    // The step may change at the boundary: a coarser first segment followed
    // by a finer second agrees with the uniform fine run to the coarse error.
    let (s, hot) = (source(C, R, 0.0), heating());
    let one = segment(&start(G0), &s, &hot, DT, 450);
    let mixed = segment(&one.end, &s, &hot, DT / 2.0, 2100);
    let fine = at_t_end(DT / 2.0, t_end);
    let coarse = at_t_end(DT, t_end);
    assert!((mixed.end.g_bd.ln() - fine.0).abs() <= (coarse.0 - fine.0).abs() * 1.01 + 1e-15);
}

#[test]
fn a_continued_sweep_is_bit_identical_on_1_2_and_8_threads() {
    let out = assert_f64_bits_identical_across_threads(|| {
        frenkel::rng::run_samples(0, 8, |k| {
            let c = 1e-8 * 10f64.powf(f64::from(k) * 0.5);
            let dt = (1.0e4 * c / 3.0).min(1e-3);
            let steps = (0.5 / dt).round() as usize;
            let s = source(c, 1e4, 0.0);
            let one = segment(&start(G0), &s, &heating(), dt, steps / 5);
            let two = segment(&one.end, &s, &heating(), dt, steps - steps / 5);
            vec![
                two.end.t,
                two.end.g_bd,
                two.end.cap_voltage,
                two.end.delivered,
                two.peak_current,
                two.energy_residual(),
            ]
        })
        .unwrap()
        .concat()
    });
    assert_eq!(out.len(), 8 * 6);
}
