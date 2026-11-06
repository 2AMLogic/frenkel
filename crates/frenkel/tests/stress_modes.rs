//! The M2 stress modes (`frenkel::stress`) through the time integrator.
//!
//! Design note `docs/design/m2-kinetics.md`, section 6. Checked here:
//!
//! - what each mode holds fixed (voltage and temperature under constant
//!   voltage, bit for bit over a run; ramp rate and temperature under a
//!   ramp);
//! - every mode runs end to end with every M2 law it supports, and a ramp
//!   reports `V_BD = V(t_BD)`;
//! - the closed-form ramp `Γ(t)` of the power law and the E model against
//!   the integrator's fixed-order Gauss–Legendre quadrature, directly and
//!   through `t_BD`, to the relative tolerance [`CLOSED_VS_QUADRATURE`]
//!   (assumed);
//! - a ramp with `R = 0` is the constant-voltage stress, bit for bit;
//! - out-of-range drives are reported, and a current-driven law under a
//!   ramp is refused;
//! - results are bit-identical on 1, 2 and 8 threads.
//!
//! Every law parameter and stress value here is illustrative and `assumed`
//! (`docs/data-provenance.md`), except those the power-law and
//! hydrogen-release modules ship with their own provenance.

use frenkel::constants::BOLTZMANN;
use frenkel::integrator::{
    run, run_sample_with_events, IntegratorError, Path, Problem, SampleResult, Stress,
    QUADRATURE_ORDER, QUADRATURE_PANELS,
};
use frenkel::kinetics::hydrogen_release::HydrogenRelease;
use frenkel::kinetics::one_over_e::OneOverE;
use frenkel::kinetics::power_law::PowerLaw;
use frenkel::kinetics::thermochemical_e::ThermochemicalE;
use frenkel::kinetics::{GenerationRate, Quantity};
use frenkel::lattice::{Lattice, NeighbourRule};
use frenkel::numerics::GaussLegendre;
use frenkel::parameter::{Parameter, Source};
use frenkel::stress::{ConstantVoltage, VoltageRamp};
use frenkel::testing::assert_f64_bits_identical_across_threads;

/// Relative agreement required between a closed-form ramp `Γ` (or the
/// `t_BD` it gives) and the fixed-order quadrature. Assumed: the
/// quadrature is not exact for these integrands, and this bounds its error
/// with about a hundredfold margin: measured agreement is 6e-15 for `Γ` and
/// 1.2e-13 for `t_BD`, where the root solve (`TIME_REL_TOL`) dominates.
const CLOSED_VS_QUADRATURE: f64 = 1.0e-11;

/// Oxide thickness, m: 2 layers of 1 nm cells (exact in `f64`).
const T_OX: f64 = 2.0e-9;

/// Temperature of the power law and hydrogen release, K: their `T_ref`.
const T_HOT: f64 = 413.15;

/// Temperature of the E model, K: its `T_ref` below.
const T_E: f64 = 400.0;

fn lattice(lateral: u32) -> Lattice {
    let a0 = 1.0e-9;
    let side = f64::from(lateral) * a0;
    Lattice::from_parameters(
        Parameter::new(a0, "m", Source::Assumed, None),
        Parameter::new(side * side, "m^2", Source::Assumed, None),
        Parameter::new(T_OX, "m", Source::Assumed, None),
    )
    .unwrap()
}

fn power_law() -> PowerLaw {
    PowerLaw::new(T_OX).unwrap()
}

/// Illustrative E-model parameters: `λ_ref` = 1 1/s at 5e8 V/m and 400 K,
/// `γ(400 K)` = 2.5e-9 m/V.
fn e_model() -> ThermochemicalE {
    let k = BOLTZMANN.value();
    let p = |v, unit| Parameter::new(v, unit, Source::Assumed, None);
    ThermochemicalE::new(
        p(1.0, "1/s"),
        p(5.0e8, "V/m"),
        p(T_E, "K"),
        p(k * 2.0e4, "J"),
        p(k * 1.0e-6, "C m"),
        p(1.0, "1"),
    )
    .unwrap()
}

/// Illustrative 1/E parameters: 1 1/s at 1e9 V/m, `G` = 5e9 V/m.
fn one_over_e() -> OneOverE {
    OneOverE::new(1.0, 1.0e9, 5.0e9)
}

fn power_ramp() -> VoltageRamp {
    VoltageRamp::new(2.0, 0.5, T_OX, T_HOT)
}

fn e_ramp() -> VoltageRamp {
    VoltageRamp::new(0.6, 0.2, T_OX, T_E)
}

fn one_over_e_ramp() -> VoltageRamp {
    VoltageRamp::new(1.0, 0.5, T_OX, 300.0)
}

/// Composite Gauss–Legendre over `[0, t]` with the integrator's order and
/// panel count.
fn quadrature(g: impl Fn(f64) -> f64, t: f64) -> f64 {
    let gl = GaussLegendre::new(QUADRATURE_ORDER).unwrap();
    #[allow(clippy::cast_precision_loss)]
    let w = t / QUADRATURE_PANELS as f64;
    (0..QUADRATURE_PANELS)
        .map(|p| {
            #[allow(clippy::cast_precision_loss)]
            let lo = w * p as f64;
            gl.integrate(&g, lo, lo + w)
        })
        .sum()
}

fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs()
}

#[test]
fn constant_voltage_drive_is_bit_constant_over_a_run() {
    let law = power_law();
    let cv = ConstantVoltage::new(4.0, T_OX, T_HOT);
    let p = Problem::new(lattice(6), NeighbourRule::Face, &law, &cv).unwrap();
    let d0 = cv.drive(0.0, 0);
    assert_eq!(d0.voltage, Some(4.0));
    assert_eq!(d0.field, Some(4.0 / T_OX));
    let bits = |d: frenkel::kinetics::Drive| {
        [
            d.field.unwrap().to_bits(),
            d.voltage.unwrap().to_bits(),
            d.temperature.to_bits(),
        ]
    };
    for seed in 0..4 {
        let (r, events) = run_sample_with_events(&p, seed, 0);
        assert!(r.t_bd.is_some());
        for (n, e) in (0_u32..).zip(&events) {
            assert_eq!(bits(cv.drive(e.time, n)), bits(d0));
        }
    }
}

#[test]
fn ramp_holds_its_rate_and_temperature() {
    let law = power_law();
    let ramp = power_ramp();
    let p = Problem::new(lattice(6), NeighbourRule::Face, &law, &ramp).unwrap();
    let (r, events) = run_sample_with_events(&p, 5, 0);
    let t_bd = r.t_bd.unwrap();
    assert!(events.len() > 1);
    for e in &events {
        let d = ramp.drive(e.time, 0);
        let v = d.voltage.unwrap();
        assert_eq!(d.temperature.to_bits(), T_HOT.to_bits());
        assert!((v - (2.0 + 0.5 * e.time)).abs() <= 1e-15 * v);
        assert_eq!(d.field.unwrap(), v / T_OX);
    }
    // dV/dt = R between any two event times.
    let (a, b) = (events[0].time, t_bd);
    let slope = (ramp.voltage(b) - ramp.voltage(a)) / (b - a);
    assert!((slope - ramp.ramp_rate()).abs() <= 1e-12, "{slope}");
    assert_eq!(ramp.breakdown_voltage(&r), Some(ramp.voltage(t_bd)));
}

#[test]
fn closed_form_ramp_gamma_matches_quadrature() {
    // Power law: Γ from about 1e-3 to past breakdown.
    let law = power_law();
    let ramp = power_ramp();
    let gamma = ramp.power_law_cumulative(&law);
    for t in [1e-3, 0.1, 0.5, 1.0, 2.0, 3.0, 4.0, 5.0] {
        let q = quadrature(|s| law.rate(&ramp.drive(s, 0)), t);
        let c = gamma(t);
        assert!(rel(c, q) <= CLOSED_VS_QUADRATURE, "power t {t}: {c} vs {q}");
    }
    // E model: c t = 0.25 t, so t = 4 is where the closed form switches
    // from the expm1 form to the difference form; both sides are checked.
    let law = e_model();
    let ramp = e_ramp();
    let gamma = ramp.thermochemical_e_cumulative(&law);
    for t in [1e-6, 1e-3, 0.5, 2.0, 3.99, 4.0, 4.01, 10.0, 40.0] {
        let q = quadrature(|s| law.rate(&ramp.drive(s, 0)), t);
        let c = gamma(t);
        assert!(rel(c, q) <= CLOSED_VS_QUADRATURE, "E t {t}: {c} vs {q}");
    }
    // The E model's own exponential, written out: g0 expm1(c t) / c.
    let g0 = law.rate(&ramp.drive(0.0, 0));
    let c = law.gamma(T_E) * 0.2 / T_OX;
    assert!((c - 0.25).abs() < 1e-15);
    let t = 1.0;
    assert!(rel(gamma(t), g0 * (c * t).exp_m1() / c) <= 1e-14);
    // A ramp from zero volts: the power law's closed form still holds.
    let law = power_law();
    let ramp = VoltageRamp::new(0.0, 1.0, T_OX, T_HOT);
    let gamma = ramp.power_law_cumulative(&law);
    assert_eq!(gamma(0.0), 0.0);
    for t in [1.0, 4.0, 5.0] {
        let q = quadrature(|s| law.rate(&ramp.drive(s, 0)), t);
        assert!(rel(gamma(t), q) <= CLOSED_VS_QUADRATURE, "zero start t {t}");
    }
}

#[test]
fn closed_form_and_quadrature_give_the_same_breakdowns() {
    let l = lattice(6);
    let check = |p_closed: &Problem<'_>, p_quad: &Problem<'_>, what: &str| {
        let a = run(p_closed, 11, 0, 64).unwrap();
        let b = run(p_quad, 11, 0, 64).unwrap();
        for (x, y) in a.iter().zip(&b) {
            assert_eq!(x.defects, y.defects, "{what}");
            assert_eq!(x.last_defect, y.last_defect, "{what}");
            let (tx, ty) = (x.t_bd.unwrap(), y.t_bd.unwrap());
            assert!(rel(ty, tx) <= CLOSED_VS_QUADRATURE, "{what}: {tx} vs {ty}");
        }
    };
    let law = power_law();
    let ramp = power_ramp();
    let gamma = ramp.power_law_cumulative(&law);
    let quad = Problem::new(l, NeighbourRule::Face, &law, &ramp).unwrap();
    check(&quad.with_cumulative(&gamma), &quad, "power law");
    let law = e_model();
    let ramp = e_ramp();
    let gamma = ramp.thermochemical_e_cumulative(&law);
    let quad = Problem::new(l, NeighbourRule::Face, &law, &ramp).unwrap();
    check(&quad.with_cumulative(&gamma), &quad, "E model");
}

/// Every sample broke down, at a positive finite time, uncalibrated.
fn all_broke_down(results: &[SampleResult]) {
    for r in results {
        let t = r.t_bd.unwrap();
        assert!(t.is_finite() && t > 0.0);
        assert!(!r.time_calibrated, "lambda_ref is assumed");
    }
}

#[test]
fn every_mode_runs_end_to_end_with_each_law() {
    let l = lattice(6);
    let face = NeighbourRule::Face;
    let pl = power_law();
    let em = e_model();
    let oe = one_over_e();
    let hr = HydrogenRelease::new();

    // Constant voltage, separable laws, closed-form Γ = g t.
    let cases: [(&dyn GenerationRate, ConstantVoltage); 3] = [
        (&pl, ConstantVoltage::new(4.0, T_OX, T_HOT)),
        (&em, ConstantVoltage::new(1.0, T_OX, T_E)),
        (&oe, ConstantVoltage::new(2.0, T_OX, 300.0)),
    ];
    for (law, cv) in cases {
        let cv = cv.with_current_density(5.0);
        let gamma = cv.cumulative(law);
        let p = Problem::new(l, face, law, &cv)
            .unwrap()
            .with_cumulative(&gamma);
        assert_eq!(p.path(), Path::TimeChange);
        let rs = run(&p, 2, 0, 32).unwrap();
        all_broke_down(&rs);
        for r in &rs {
            // Q_BD = J t_BD under a fixed J.
            let (t, q) = (r.t_bd.unwrap(), r.q_bd.unwrap());
            assert!(rel(q, 5.0 * t) <= 1e-12, "{}: {q} vs {t}", law.name());
            assert!(r.out_of_range.is_empty(), "{}", law.name());
        }
    }

    // Constant voltage, current-driven hydrogen release: next-reaction
    // path with the static J.
    let cv = ConstantVoltage::new(2.5, T_OX, T_HOT).with_current_density(1.0e4);
    let p = Problem::new(l, face, &hr, &cv).unwrap();
    assert_eq!(p.path(), Path::NextReaction);
    let rs = run(&p, 2, 0, 32).unwrap();
    all_broke_down(&rs);
    for r in &rs {
        let (t, q) = (r.t_bd.unwrap(), r.q_bd.unwrap());
        assert!(rel(q, 1.0e4 * t) <= 1e-12, "{q} vs {t}");
    }

    // Ramp: closed form for the power law and the E model, quadrature for
    // 1/E. V_BD = V(t_BD) lies above the start voltage.
    let pl_ramp = power_ramp();
    let em_ramp = e_ramp();
    let oe_ramp = one_over_e_ramp();
    let pl_gamma = pl_ramp.power_law_cumulative(&pl);
    let em_gamma = em_ramp.thermochemical_e_cumulative(&em);
    let runs = [
        (
            pl_ramp,
            Problem::new(l, face, &pl, &pl_ramp)
                .unwrap()
                .with_cumulative(&pl_gamma),
        ),
        (
            em_ramp,
            Problem::new(l, face, &em, &em_ramp)
                .unwrap()
                .with_cumulative(&em_gamma),
        ),
        (oe_ramp, Problem::new(l, face, &oe, &oe_ramp).unwrap()),
    ];
    for (ramp, p) in &runs {
        assert_eq!(p.path(), Path::TimeChange);
        let rs = run(p, 3, 0, 32).unwrap();
        all_broke_down(&rs);
        for r in &rs {
            let v_bd = ramp.breakdown_voltage(r).unwrap();
            assert_eq!(v_bd, ramp.voltage(r.t_bd.unwrap()));
            assert!(v_bd > ramp.voltage(0.0));
            assert_eq!(r.q_bd, None, "no current density set");
        }
    }
}

#[test]
fn zero_rate_ramp_is_constant_voltage_bit_for_bit() {
    let l = lattice(6);
    let face = NeighbourRule::Face;
    let pl = power_law();
    let em = e_model();
    let flatten = |rs: Vec<SampleResult>| -> Vec<u64> {
        rs.iter()
            .flat_map(|r| [r.t_bd.unwrap().to_bits(), u64::from(r.defects)])
            .collect()
    };
    for (law, v, t) in [
        (&pl as &dyn GenerationRate, 4.0, T_HOT),
        (&em as &dyn GenerationRate, 1.0, T_E),
    ] {
        let cv = ConstantVoltage::new(v, T_OX, t);
        let ramp = VoltageRamp::new(v, 0.0, T_OX, t);
        assert!(ramp.is_piecewise_constant());
        // Quadrature on both.
        let a = run(&Problem::new(l, face, law, &cv).unwrap(), 4, 0, 32).unwrap();
        let b = run(&Problem::new(l, face, law, &ramp).unwrap(), 4, 0, 32).unwrap();
        assert_eq!(flatten(a), flatten(b), "{}", law.name());
    }
    // Closed forms on both.
    let cv = ConstantVoltage::new(4.0, T_OX, T_HOT);
    let ramp = VoltageRamp::new(4.0, 0.0, T_OX, T_HOT);
    let (g_cv, g_ramp) = (cv.cumulative(&pl), ramp.power_law_cumulative(&pl));
    let a = Problem::new(l, face, &pl, &cv)
        .unwrap()
        .with_cumulative(&g_cv);
    let b = Problem::new(l, face, &pl, &ramp)
        .unwrap()
        .with_cumulative(&g_ramp);
    assert_eq!(
        flatten(run(&a, 4, 0, 32).unwrap()),
        flatten(run(&b, 4, 0, 32).unwrap())
    );
    let cv = ConstantVoltage::new(1.0, T_OX, T_E);
    let ramp = VoltageRamp::new(1.0, 0.0, T_OX, T_E);
    let (g_cv, g_ramp) = (cv.cumulative(&em), ramp.thermochemical_e_cumulative(&em));
    let a = Problem::new(l, face, &em, &cv)
        .unwrap()
        .with_cumulative(&g_cv);
    let b = Problem::new(l, face, &em, &ramp)
        .unwrap()
        .with_cumulative(&g_ramp);
    assert_eq!(
        flatten(run(&a, 4, 0, 32).unwrap()),
        flatten(run(&b, 4, 0, 32).unwrap())
    );
}

#[test]
fn out_of_range_drive_is_reported_and_ramp_refuses_current_driven_laws() {
    let l = lattice(6);
    let face = NeighbourRule::Face;
    // The power law's validated voltage starts at 1.9 V; a ramp from 1 V
    // starts outside it, and that is reported.
    let pl = power_law();
    let ramp = VoltageRamp::new(1.0, 0.5, T_OX, T_HOT);
    let gamma = ramp.power_law_cumulative(&pl);
    let p = Problem::new(l, face, &pl, &ramp)
        .unwrap()
        .with_cumulative(&gamma);
    let r = &run(&p, 0, 0, 1).unwrap()[0];
    assert!(r.t_bd.is_some());
    assert!(r
        .out_of_range
        .iter()
        .any(|o| o.quantity == Quantity::Voltage));
    // A constant voltage inside the range reports nothing.
    let cv = ConstantVoltage::new(4.0, T_OX, T_HOT);
    let p = Problem::new(l, face, &pl, &cv).unwrap();
    assert!(run(&p, 0, 0, 1).unwrap()[0].out_of_range.is_empty());
    // Hydrogen release under a rising ramp needs the next-reaction path,
    // which a continuously varying drive cannot use.
    let hr = HydrogenRelease::new();
    let ramp = VoltageRamp::new(2.0, 0.1, T_OX, T_HOT).with_current_density(1.0e4);
    assert_eq!(
        Problem::new(l, face, &hr, &ramp).unwrap_err(),
        IntegratorError::NotPiecewiseConstant
    );
    // A ramp without J lacks the drive hydrogen release reads.
    let ramp = VoltageRamp::new(2.0, 0.0, T_OX, T_HOT);
    assert!(matches!(
        Problem::new(l, face, &hr, &ramp),
        Err(IntegratorError::MissingDrive(_))
    ));
}

/// Per sample: `k`, last defect, `t_BD`, `Q_BD` and `V_BD`, `-1` for none.
fn flatten(rs: &[SampleResult], ramp: Option<&VoltageRamp>) -> Vec<f64> {
    rs.iter()
        .flat_map(|r| {
            [
                f64::from(r.defects),
                r.last_defect.map_or(-1.0, f64::from),
                r.t_bd.unwrap_or(-1.0),
                r.q_bd.unwrap_or(-1.0),
                ramp.and_then(|s| s.breakdown_voltage(r)).unwrap_or(-1.0),
            ]
        })
        .collect()
}

#[test]
fn modes_are_bit_identical_on_1_2_and_8_threads() {
    const SAMPLES: u64 = 256;
    let l = lattice(6);
    let face = NeighbourRule::Face;
    let pl = power_law();
    let em = e_model();
    let oe = one_over_e();
    let hr = HydrogenRelease::new();

    let cv = ConstantVoltage::new(4.0, T_OX, T_HOT).with_current_density(2.0);
    let g = cv.cumulative(&pl);
    let p = Problem::new(l, face, &pl, &cv).unwrap().with_cumulative(&g);
    assert_f64_bits_identical_across_threads(|| flatten(&run(&p, 7, 0, SAMPLES).unwrap(), None));

    let cv = ConstantVoltage::new(2.5, T_OX, T_HOT).with_current_density(1.0e4);
    let p = Problem::new(l, face, &hr, &cv).unwrap();
    assert_f64_bits_identical_across_threads(|| flatten(&run(&p, 7, 0, SAMPLES).unwrap(), None));

    let ramp = power_ramp().with_current_density(2.0);
    let g = ramp.power_law_cumulative(&pl);
    let p = Problem::new(l, face, &pl, &ramp)
        .unwrap()
        .with_cumulative(&g);
    let v = assert_f64_bits_identical_across_threads(|| {
        flatten(&run(&p, u64::MAX, 0, SAMPLES).unwrap(), Some(&ramp))
    });
    assert!(v.chunks(5).all(|r| r[4] > 2.0));

    let ramp = e_ramp();
    let g = ramp.thermochemical_e_cumulative(&em);
    let p = Problem::new(l, face, &em, &ramp)
        .unwrap()
        .with_cumulative(&g);
    assert_f64_bits_identical_across_threads(|| {
        flatten(&run(&p, 0, u32::MAX - 255, SAMPLES).unwrap(), Some(&ramp))
    });

    let ramp = one_over_e_ramp();
    let p = Problem::new(l, face, &oe, &ramp).unwrap();
    assert_f64_bits_identical_across_threads(|| {
        flatten(&run(&p, 1, 0, SAMPLES).unwrap(), Some(&ramp))
    });
}
