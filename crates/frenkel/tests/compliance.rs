//! Tests of `frenkel::compliance` (#24; `docs/design/m5-thermal.md` section
//! 4, "Compliance").
//!
//! The circuit is M4's `StackIv`; reference values are the M5 note's closed
//! forms (Eq. M, `V / I_final − R_S`, `V_spot / I_c`) and Ohm's law,
//! computed in the test, never simulator output. Every input is illustrative
//! (`Source::Assumed`), not material data (`docs/data-provenance.md`).

use frenkel::compliance::{final_spot, stop_index, FinalSpot, StackCircuit, StopCriterion};
use frenkel::conduction::qpc::{BranchThreshold, QuantumPointContact, SpotBranch};
use frenkel::conduction::stack::{Drive, SeriesCircuit, SpotModel, StackError, StackIv};
use frenkel::conduction::{Conduction, ConductionLayer, DirectTunnelling, DtQuadrature};
use frenkel::constants::{ELECTRON_MASS, ELEMENTARY_CHARGE};
use frenkel::fields::Layer;
use frenkel::growth::{
    GrowthError, GrowthLaw, OhmicDivider, Sample, SpotHeating, Trajectory, ValidityLimits,
};
use frenkel::lattice::Lattice;
use frenkel::parameter::{Parameter, Source};
use frenkel::testing::assert_f64_bits_identical_across_threads;

const Q: f64 = ELEMENTARY_CHARGE.value();
const KB: f64 = 1.380_649e-23;
const A0: f64 = 1e-9;
const T_OX: f64 = 2e-9;

fn p(v: f64, unit: &'static str) -> Parameter {
    Parameter::new(v, unit, Source::Assumed, None)
}

fn rel(a: f64, b: f64) -> f64 {
    if a == b {
        0.0
    } else {
        (a - b).abs() / a.abs().max(b.abs())
    }
}

/// 2 x 2 columns of two 1 nm cells: `t_ox` = 2 nm.
fn lattice() -> Lattice {
    Lattice::from_parameters(p(A0, "m"), p(4.0 * A0 * A0, "m^2"), p(T_OX, "m")).unwrap()
}

fn layers() -> Vec<ConductionLayer> {
    vec![ConductionLayer::from_ev(
        Layer::new(T_OX, 3.9),
        3.0,
        Source::Assumed,
        0.5,
        Source::Assumed,
    )
    .unwrap()]
}

/// QPC with one mode, 0.1 eV barrier, 20 per eV (as the stack tests).
fn spot_model(g_c: f64) -> SpotModel {
    let qpc = QuantumPointContact::new(p(1.0, "1"), p(0.1 * Q, "J"), p(20.0 / Q, "1/J")).unwrap();
    SpotModel::new(qpc, BranchThreshold::new(p(g_c, "1")).unwrap())
}

/// A stack with no pre-breakdown channel: the spot and `G_P` carry all the
/// current, so the note's closed forms are exact. Cut-off `g_c` = 1e-4 G0
/// (about 7.7e-9 S): every spot conductance below is on the ohmic branch.
fn bare_stack(r_s: f64, g_p: f64) -> StackIv {
    StackIv::new(
        layers(),
        lattice(),
        Vec::new(),
        300.0,
        SeriesCircuit::new(p(r_s, "ohm"), p(g_p, "S")).unwrap(),
    )
    .unwrap()
    .with_spot_model(spot_model(1e-4))
}

/// The breakdown path: both cells of column (0, 0).
fn path(l: &Lattice) -> Vec<u32> {
    vec![l.index(0, 0, 0).unwrap(), l.index(0, 0, 1).unwrap()]
}

/// Growth inputs inside the ranges of Palumbo et al. 2014 (`E_a` 0.5 eV,
/// `D(1000 K)` = 1e-17 m^2/s, `f1` = 1, `f2` = 0.5); test inputs only.
fn law() -> GrowthLaw {
    let e_a = 0.5 * Q;
    let d0 = 1e-17 * (e_a / (KB * 1000.0)).exp();
    GrowthLaw::new(p(d0, "m^2/s"), p(e_a, "J"), p(1.0, "1"), T_OX).unwrap()
}

fn heating(r_th: f64) -> SpotHeating {
    SpotHeating::new(300.0, r_th, p(0.5, "1")).unwrap()
}

fn limits() -> ValidityLimits {
    ValidityLimits::new(1500.0, 1e-3, 1e-9).unwrap()
}

/// `t_obs` = 1 s, `eps` = 5e-2: stopped once `alpha < 0.05 / s`.
fn stop() -> StopCriterion {
    StopCriterion::new(1.0, 5e-2).unwrap()
}

const G0: f64 = 1e-6;
const DT: f64 = 5e-4;
const STEPS: usize = 20_000;

fn grow(circuit: &StackCircuit<'_, '_>, r_th: f64) -> Trajectory {
    law()
        .simulate(
            &heating(r_th),
            |g| circuit.state(g),
            G0,
            DT,
            STEPS,
            &limits(),
        )
        .unwrap()
}

fn finish(c: &StackCircuit<'_, '_>, r_th: f64) -> (Trajectory, FinalSpot) {
    let tr = grow(c, r_th);
    let f = final_spot(&tr, &stop(), c).unwrap().expect("growth stops");
    (tr, f)
}

/// Final spot under a voltage drive `v` through a series resistor `r_s`
/// (`G_P` = 0), with `R_th` = 2e8 K/W.
fn final_series(v: f64, r_s: f64) -> (Trajectory, FinalSpot) {
    let stack = bare_stack(r_s, 0.0);
    let pth = path(&lattice());
    finish(
        &StackCircuit::new(&stack, &[], &pth, Drive::Voltage(v)),
        2e8,
    )
}

/// Final spot under a current clamp `i_c` (`R_s` = 0, `G_P` = 0), with
/// `R_th` = 2e7 K/W.
fn final_clamp(i_c: f64) -> (Trajectory, FinalSpot) {
    let stack = bare_stack(0.0, 0.0);
    let pth = path(&lattice());
    let drive = Drive::Current {
        i_target: i_c,
        v_max: 100.0,
    };
    finish(&StackCircuit::new(&stack, &[], &pth, drive), 2e7)
}

fn sample(g_bd: f64, alpha: f64) -> Sample {
    Sample {
        t: 0.0,
        g_bd,
        i_bd: 0.0,
        v_spot: 0.0,
        t_spot: 300.0,
        alpha,
        flags: Default::default(),
    }
}

#[test]
fn adapter_matches_eq_m_with_leakage() {
    // Eq. M (`OhmicDivider`) is the note's closed form for an ohmic spot;
    // M4's solve must reproduce it through the adapter. Bisection on V_c has
    // a relative tolerance of 1e-15 of V, so 1e-9 is loose.
    let (v, r_s, g_p) = (2.0, 1e5, 1e-7);
    let stack = bare_stack(r_s, g_p);
    let pth = path(&lattice());
    let c = StackCircuit::new(&stack, &[], &pth, Drive::Voltage(v));
    let div = OhmicDivider::new(v, 1.0 / r_s, g_p).unwrap();
    for k in 0..=12 {
        let g = 1e-8 * 10f64.powf(f64::from(k) / 2.0);
        let st = c.state(g).unwrap();
        let reference = div.state(g).unwrap();
        assert!(rel(st.v_spot, reference.v_spot) < 1e-9, "g {g}");
        assert!(rel(st.i_bd, reference.i_bd) < 1e-9, "g {g}");
        assert_eq!(st.spot_radius, None);
        let pt = c.point(g).unwrap();
        assert!(rel(pt.i_total, div.total_current(g).unwrap()) < 1e-9);
        // The name map of the module docs: i_bd = i_spot, v_spot = v_c, and
        // V - I / G_S = V - I R_s = v_c.
        assert_eq!(st.i_bd.to_bits(), pt.i_spot.to_bits());
        assert_eq!(st.v_spot.to_bits(), pt.v_c.to_bits());
        assert!(rel(v - pt.i_total * r_s, pt.v_c) < 1e-9);
        assert_eq!(pt.branch, Some(SpotBranch::Ohmic));
    }
}

#[test]
fn stack_errors_reach_the_growth_law_as_circuit_errors() {
    let no_model = StackIv::new(
        layers(),
        lattice(),
        Vec::new(),
        300.0,
        SeriesCircuit::new(p(1e5, "ohm"), p(0.0, "S")).unwrap(),
    )
    .unwrap();
    let pth = path(&lattice());
    let c = StackCircuit::new(&no_model, &[], &pth, Drive::Voltage(2.0));
    assert_eq!(
        c.state(G0),
        Err(GrowthError::Circuit(StackError::NoSpotModel))
    );
    let err = law()
        .simulate(&heating(2e8), |g| c.state(g), G0, DT, 4, &limits())
        .unwrap_err();
    assert_eq!(err, GrowthError::Circuit(StackError::NoSpotModel));
    assert!(err.to_string().contains("stack circuit"));
    // A spot conductance M4 refuses, through `From<StackError>`.
    let stack = bare_stack(1e5, 0.0);
    let c = StackCircuit::new(&stack, &[], &pth, Drive::Voltage(2.0));
    assert!(matches!(
        c.state(f64::NAN),
        Err(GrowthError::Circuit(StackError::Qpc(_)))
    ));
}

#[test]
fn series_resistor_final_resistance_matches_ohms_law() {
    let (v, r_s) = (2.0, 1e5);
    let (tr, f) = final_series(v, r_s);
    assert!(f.index > 0, "growth ran before stopping");
    assert!(f.g_bd > G0);
    assert!(f.is_ohmic());
    assert_eq!(f.branch(), Some(SpotBranch::Ohmic));
    // Stopped here, not before.
    assert!(tr.samples[f.index].alpha * 1.0 < 5e-2);
    assert!(tr.samples[f.index - 1].alpha * 1.0 >= 5e-2);
    assert_eq!(stop_index(&tr, &stop()).unwrap(), Some(f.index));
    // The re-solve is the sample's state, bit for bit.
    let s = tr.samples[f.index];
    assert_eq!(f.t_stop, s.t);
    assert_eq!(f.point.i_spot.to_bits(), s.i_bd.to_bits());
    assert_eq!(f.point.v_c.to_bits(), s.v_spot.to_bits());
    // Ohmic spot, G_P = 0, no columns: the note's closed forms.
    assert!(rel(f.r_spot, 1.0 / f.g_bd) < 1e-9);
    assert!(rel(f.r_spot, v / f.point.i_total - r_s) < 1e-9);
    // Below the ceiling I_inf = V / R_s.
    assert!(f.point.i_total < v / r_s);
}

#[test]
fn current_clamp_final_resistance_is_v_spot_over_i_c() {
    let i_c = 6e-6;
    let (_, f) = final_clamp(i_c);
    assert!(f.index > 0);
    assert!(f.is_ohmic());
    assert!(rel(f.point.i_total, i_c) < 1e-6);
    assert!(rel(f.r_spot, f.point.v_c / i_c) < 1e-6);
    assert!(rel(f.r_spot, 1.0 / f.g_bd) < 1e-9);
    // R_s = 0: the terminal voltage is the spot voltage.
    assert_eq!(f.point.v_terminal, f.point.v_c);
}

#[test]
fn lower_series_compliance_gives_higher_final_resistance() {
    // Compliance current I_inf = V / R_s: 40, 20 and 10 uA at V = 2 V.
    let v = 2.0;
    let r: Vec<f64> = [5e4, 1e5, 2e5]
        .iter()
        .map(|&r_s| {
            let (_, f) = final_series(v, r_s);
            assert!(f.index > 0 && f.is_ohmic(), "R_s {r_s}");
            f.r_spot
        })
        .collect();
    assert!(r[0] < r[1] && r[1] < r[2], "{r:?}");
}

#[test]
fn lower_clamp_current_gives_higher_final_resistance() {
    let r: Vec<f64> = [8e-6, 6e-6, 4e-6]
        .iter()
        .map(|&i_c| {
            let (_, f) = final_clamp(i_c);
            assert!(f.index > 0 && f.is_ohmic(), "I_c {i_c}");
            f.r_spot
        })
        .collect();
    assert!(r[0] < r[1] && r[1] < r[2], "{r:?}");
    // At 2 uA the spot is in the low-power limit: alpha t_obs is below eps
    // from the start, so it never grows and keeps R = 1 / G0, higher still.
    let (_, f) = final_clamp(2e-6);
    assert_eq!(f.index, 0);
    assert!(rel(f.r_spot, 1.0 / G0) < 1e-9);
    assert!(f.r_spot > r[2]);
}

#[test]
fn qpc_branch_is_reported_and_the_ohmic_forms_do_not_apply() {
    // Cut-off 1e3 G0 (about 0.08 S): every spot here is on the QPC branch,
    // whose current does not depend on g_spot.
    let stack = StackIv::new(
        layers(),
        lattice(),
        Vec::new(),
        300.0,
        SeriesCircuit::new(p(1e3, "ohm"), p(0.0, "S")).unwrap(),
    )
    .unwrap()
    .with_spot_model(spot_model(1e3));
    let pth = path(&lattice());
    let c = StackCircuit::new(&stack, &[], &pth, Drive::Voltage(0.5));
    let tr = Trajectory {
        samples: vec![sample(1e-6, 0.0)],
    };
    let f = final_spot(&tr, &stop(), &c).unwrap().unwrap();
    assert_eq!(f.branch(), Some(SpotBranch::Qpc));
    assert!(!f.is_ohmic());
    assert!(rel(f.r_spot, f.point.v_c / f.point.i_spot) < 1e-15);
    assert!(rel(f.r_spot, 1.0 / f.g_bd) > 1e-2);
}

#[test]
fn growth_that_has_not_stopped_gives_none() {
    let stack = bare_stack(1e5, 0.0);
    let pth = path(&lattice());
    let c = StackCircuit::new(&stack, &[], &pth, Drive::Voltage(2.0));
    let tr = Trajectory {
        samples: vec![sample(1e-6, 1.0), sample(2e-6, 0.06)],
    };
    assert_eq!(stop_index(&tr, &stop()).unwrap(), None);
    assert_eq!(final_spot(&tr, &stop(), &c).unwrap(), None);
}

#[test]
fn invalid_inputs_are_errors() {
    for (t, e, name) in [
        (0.0, 1e-2, "t_obs"),
        (-1.0, 1e-2, "t_obs"),
        (1.0, 0.0, "eps"),
    ] {
        assert_eq!(
            StopCriterion::new(t, e),
            Err(GrowthError::NotPositive(name))
        );
    }
    assert_eq!(
        StopCriterion::new(f64::INFINITY, 1e-2),
        Err(GrowthError::NotFinite("t_obs"))
    );
    assert_eq!(
        StopCriterion::new(1.0, f64::NAN),
        Err(GrowthError::NotFinite("eps"))
    );
    let empty = Trajectory { samples: vec![] };
    assert_eq!(
        stop_index(&empty, &stop()),
        Err(GrowthError::TrajectoryTooShort)
    );
    // A zero drive: the spot carries no current, so no resistance is
    // reported.
    let stack = bare_stack(1e5, 0.0);
    let pth = path(&lattice());
    let c = StackCircuit::new(&stack, &[], &pth, Drive::Voltage(0.0));
    let tr = Trajectory {
        samples: vec![sample(1e-6, 0.0)],
    };
    assert_eq!(
        final_spot(&tr, &stop(), &c),
        Err(GrowthError::NotPositive("I_BD at the stop"))
    );
    assert_eq!(
        final_spot(&empty, &stop(), &c),
        Err(GrowthError::TrajectoryTooShort)
    );
}

#[test]
fn final_spot_is_bit_identical_on_1_2_and_8_threads() {
    // With a direct-tunnelling channel and defects in the intact columns,
    // the stack's per-column sum runs on rayon (`StackIv` determinism).
    let q = Q;
    let mechanisms = || -> Vec<Box<dyn Conduction>> {
        vec![Box::new(
            DirectTunnelling::new(p(5.0 * q, "J"), p(ELECTRON_MASS.value(), "kg"))
                .unwrap()
                // A coarse energy rule (as the stack tests' many-sample
                // check): the test compares the run with itself.
                .with_quadrature(DtQuadrature {
                    energy_order: 4,
                    space_order: 8,
                    panel_width: 0.2 * q,
                    window_kt: 40.0,
                })
                .unwrap(),
        )]
    };
    let out = assert_f64_bits_identical_across_threads(|| {
        let l = lattice();
        let stack = StackIv::new(
            layers(),
            l,
            mechanisms(),
            300.0,
            SeriesCircuit::new(p(1e5, "ohm"), p(1e-9, "S")).unwrap(),
        )
        .unwrap()
        .with_spot_model(spot_model(1e-4));
        let defects = [l.index(1, 0, 0).unwrap(), l.index(1, 1, 1).unwrap()];
        let pth = path(&l);
        let c = StackCircuit::new(&stack, &defects, &pth, Drive::Voltage(2.0));
        let tr = law()
            .simulate(&heating(2e8), |g| c.state(g), G0, 1e-2, 4, &limits())
            .unwrap();
        let crit = StopCriterion::new(1.0, 10.0).unwrap();
        let f = final_spot(&tr, &crit, &c).unwrap().unwrap();
        let mut v: Vec<f64> = tr
            .samples
            .iter()
            .flat_map(|s| [s.g_bd, s.i_bd, s.v_spot, s.alpha])
            .collect();
        v.extend([f.r_spot, f.point.i_total, f.point.i_columns]);
        v
    });
    assert_eq!(out.len(), 4 * 5 + 3);
}
