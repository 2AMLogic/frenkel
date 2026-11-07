//! Tests of the constant-current stress, `frenkel::stress::ConstantCurrent`
//! (#45; design note `docs/design/m2-kinetics.md` section 6,
//! `docs/design/m4-conduction.md` section 4).
//!
//! Every reference is computed in the test from the stack itself
//! (`StackIv::solve`, `StackIv::at_stack_voltage`) or from the identity
//! `Q_BD = J t_BD`, never from a simulator. Barrier offsets, masses,
//! thicknesses, mechanism parameters, currents and the circuit are
//! illustrative (`Source::Assumed`), not material data; the helpers are
//! copied from `tests/conduction_stack.rs`. The `Shunt` channel below is a
//! test fixture, not a physical model: an ohmic column current that falls
//! with the column's defect count, so that a target reachable without
//! defects becomes unreachable within `v_max` mid-run without relying on the
//! trap-assisted tunnelling channel (#131).

use std::sync::Mutex;

use frenkel::conduction::stack::{
    Drive as StackDrive, SeriesCircuit, StackError, StackIv, StackState, RESIDUAL_TOLERANCE,
};
use frenkel::conduction::{
    ColumnDefect, Conduction, ConductionError, ConductionLayer, DirectTunnelling, DtQuadrature,
    Lowering, PooleFrenkel, PotentialProfile, TrapAssistedTunnelling,
};
use frenkel::constants::{ELECTRON_MASS, ELEMENTARY_CHARGE};
use frenkel::fields::Layer;
use frenkel::integrator::{
    run, run_sample, run_sample_with_events, Path, Problem, SampleResult, Stress, StressFailure,
};
use frenkel::kinetics::hydrogen_release::HydrogenRelease;
use frenkel::kinetics::{Drive, GenerationRate};
use frenkel::lattice::{Lattice, NeighbourRule};
use frenkel::parameter::{Parameter, Source};
use frenkel::stress::{ConstantCurrent, ConstantCurrentError};
use frenkel::testing::assert_f64_bits_identical_across_threads;
use rayon::prelude::*;

const Q: f64 = ELEMENTARY_CHARGE.value();
const M0: f64 = ELECTRON_MASS.value();
const A0: f64 = 1e-9;
const T: f64 = 300.0;
const T_OX: f64 = 3e-9;
/// With the 1 eV traps of `tat()` on this 3 nm, 3 eV layer, TAT is orders of
/// magnitude below direct tunnelling and Poole–Frenkel and `I_tot` is
/// strictly increasing for every defect count (stack module docs,
/// "Continuity and monotonicity of the channels"), so the root is unique.
const I_TARGET: f64 = 1e-9;
/// Inside the Poole–Frenkel regime of `pf()`, and above the 1e-9 A point.
const V_MAX: f64 = 4.0;
const FACE: NeighbourRule = NeighbourRule::Face;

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

/// `n x n` columns of `nz` layers of 1 nm cells.
fn lattice(n: u32, nz: u32) -> Lattice {
    let side = f64::from(n) * A0;
    Lattice::from_parameters(
        p(A0, "m"),
        p(side * side, "m^2"),
        p(f64::from(nz) * A0, "m"),
    )
    .unwrap()
}

/// One 3 nm layer: 3 eV barrier, 0.5 m0.
fn single() -> Vec<ConductionLayer> {
    vec![ConductionLayer::from_ev(
        Layer::new(T_OX, 3.9),
        3.0,
        Source::Assumed,
        0.5,
        Source::Assumed,
    )
    .unwrap()]
}

/// The coarse energy rule of `tests/conduction_stack.rs`: one stack solve
/// per event is many direct-tunnelling integrals, and these tests compare
/// the stack against itself, so the rule only has to be fixed.
fn dt() -> DirectTunnelling {
    DirectTunnelling::new(p(5.0 * Q, "J"), p(M0, "kg"))
        .unwrap()
        .with_quadrature(DtQuadrature {
            energy_order: 4,
            space_order: 8,
            panel_width: 0.2 * Q,
            window_kt: 40.0,
        })
        .unwrap()
}

fn pf() -> PooleFrenkel {
    PooleFrenkel::new(
        p(1.5 * Q, "J"),
        p(4.0, "1"),
        p(1e20, "1/(V m s)"),
        Lowering::CoulombCentre,
    )
    .unwrap()
}

fn tat() -> TrapAssistedTunnelling {
    TrapAssistedTunnelling::new(p(1.0 * Q, "J"), p(1e13, "1/s"), p(A0, "m")).unwrap()
}

fn circuit(r: f64, g: f64) -> SeriesCircuit {
    SeriesCircuit::new(p(r, "ohm"), p(g, "S")).unwrap()
}

/// Direct tunnelling, Poole–Frenkel and TAT on a 4 x 4 x 3 lattice.
fn stack(r_s: f64) -> StackIv {
    let mechanisms: Vec<Box<dyn Conduction>> =
        vec![Box::new(dt()), Box::new(pf()), Box::new(tat())];
    StackIv::new(single(), lattice(4, 3), mechanisms, T, circuit(r_s, 0.0)).unwrap()
}

/// Test fixture (not a physical model): `J = G |V| / (1 + n)` for a column
/// with `n` defects.
struct Shunt {
    g: f64,
}

impl Conduction for Shunt {
    fn current_density_checked(
        &self,
        profile: &PotentialProfile,
        defects: &[ColumnDefect],
        _temperature: f64,
    ) -> Result<f64, ConductionError> {
        #[allow(clippy::cast_precision_loss)]
        let n = defects.len() as f64;
        Ok(self.g * profile.applied_voltage().abs() / (1.0 + n))
    }
}

/// Forwards to a `ConstantCurrent` and logs each drive the integrator asks
/// for, with the defect count. Used on one sample, in one thread.
struct Recorder<'a> {
    inner: &'a ConstantCurrent<'a>,
    log: Mutex<Vec<(usize, Drive)>>,
}

impl<'a> Recorder<'a> {
    fn new(inner: &'a ConstantCurrent<'a>) -> Self {
        Self {
            inner,
            log: Mutex::new(Vec::new()),
        }
    }
}

impl Stress for Recorder<'_> {
    fn drive(&self, t: f64, defects: u32) -> Drive {
        self.inner.drive(t, defects)
    }
    fn try_drive_at(&self, t: f64, defects: &[u32]) -> Result<Drive, StressFailure> {
        let d = self.inner.try_drive_at(t, defects)?;
        self.log.lock().unwrap().push((defects.len(), d));
        Ok(d)
    }
    fn is_state_dependent(&self) -> bool {
        self.inner.is_state_dependent()
    }
    fn is_piecewise_constant(&self) -> bool {
        self.inner.is_piecewise_constant()
    }
}

#[test]
fn hydrogen_release_runs_end_to_end_with_j_and_t_held_fixed() {
    let s = stack(0.0);
    let cc = ConstantCurrent::new(&s, I_TARGET, V_MAX, T_OX, T);
    let area = s.lattice().area().value();
    let j = I_TARGET / area;
    assert_eq!(cc.current_density().to_bits(), j.to_bits());
    let law = HydrogenRelease::new();
    for seed in [0, 7] {
        let rec = Recorder::new(&cc);
        let problem = Problem::new(s.lattice().to_owned(), FACE, &law, &rec).unwrap();
        assert_eq!(problem.path(), Path::NextReaction);
        let (r, events) = run_sample_with_events(&problem, seed, 0);
        let t_bd = r.t_bd.expect("breaks down");
        assert_eq!(r.stress_failure, None);
        assert_eq!(r.defects as usize, events.len());
        let log = rec.log.into_inner().unwrap();
        // One query at t = 0 and one after every event but the last.
        let counts: Vec<usize> = log.iter().map(|(n, _)| *n).collect();
        assert_eq!(counts, (0..events.len()).collect::<Vec<_>>());
        let cells: Vec<u32> = events.iter().map(|e| e.cell).collect();
        for (n, d) in &log {
            assert_eq!(d.current_density.unwrap().to_bits(), j.to_bits());
            assert_eq!(d.temperature.to_bits(), T.to_bits());
            let v_c = d.voltage.unwrap();
            assert_eq!(d.field.unwrap().to_bits(), (v_c / T_OX).to_bits());
            // The stack at the returned V_c carries the target current.
            let state = StackState {
                defects: &cells[..*n],
                spot: None,
            };
            let i = s.at_stack_voltage(&state, v_c).unwrap().i_total;
            assert!(rel(i, I_TARGET) <= RESIDUAL_TOLERANCE, "{n}: {i:e}");
        }
        // Q_BD = J t_BD: J is constant, whatever the rate does.
        let q = r.q_bd.unwrap();
        assert!(rel(q, j * t_bd) <= 1e-12, "{q:e} vs {:e}", j * t_bd);
    }
}

#[test]
fn voltage_and_rate_fall_as_defects_raise_conduction() {
    let s = stack(0.0);
    let cc = ConstantCurrent::new(&s, I_TARGET, V_MAX, T_OX, T);
    let law = HydrogenRelease::new();
    for seed in [0, 1] {
        let rec = Recorder::new(&cc);
        let problem = Problem::new(*s.lattice(), FACE, &law, &rec).unwrap();
        let r = run_sample(&problem, seed, 0);
        assert!(r.t_bd.is_some());
        let log = rec.log.into_inner().unwrap();
        let v: Vec<f64> = log.iter().map(|(_, d)| d.voltage.unwrap()).collect();
        let rate: Vec<f64> = log.iter().map(|(_, d)| law.rate(d)).collect();
        assert!(v.windows(2).all(|w| w[1] <= w[0]), "{v:?}");
        assert!(rate.windows(2).all(|w| w[1] <= w[0]), "{rate:?}");
        assert!(v.last() < v.first(), "{v:?}");
        assert!(rate.last() < rate.first());
    }
}

#[test]
fn unreachable_target_is_refused_up_front() {
    let s = stack(0.0);
    // Without defects I(1 V) is ~1e-19 A: a 1e-9 A target is not reached.
    let got = ConstantCurrent::try_new(&s, I_TARGET, 1.0, T_OX, T).unwrap_err();
    assert!(
        matches!(
            got,
            ConstantCurrentError::Stack(StackError::TargetUnreachable { .. })
        ),
        "{got:?}"
    );
    let name = |e: ConstantCurrentError| match e {
        ConstantCurrentError::Parameter(p) => p.name,
        ConstantCurrentError::Stack(e) => panic!("{e:?}"),
    };
    let e = |i, v, t_ox, temp| ConstantCurrent::try_new(&s, i, v, t_ox, temp).unwrap_err();
    assert_eq!(name(e(-1e-9, V_MAX, T_OX, T)), "I");
    assert_eq!(name(e(f64::NAN, V_MAX, T_OX, T)), "I");
    assert_eq!(name(e(I_TARGET, 0.0, T_OX, T)), "v_max");
    assert_eq!(name(e(I_TARGET, f64::INFINITY, T_OX, T)), "v_max");
    assert_eq!(name(e(I_TARGET, V_MAX, 0.0, T)), "t_ox");
    assert_eq!(name(e(I_TARGET, V_MAX, T_OX, 0.0)), "T");
    assert_eq!(name(e(I_TARGET, V_MAX, T_OX, 350.0)), "T");
}

#[test]
fn target_unreachable_mid_run_stops_the_sample() {
    // 16 columns of 1 nm^2 with G = 1e16 A/(m^2 V): each carries 0.01 A at
    // 1 V, and a column with n defects carries 0.01/(1+n). One defect gives
    // 15(0.01) + 0.005 = 0.155 A at least. Two defects give at most
    // 15(0.01) + 0.01/3 = 0.1533 A (same column; two columns give 0.15 A). A
    // target of 0.154 A at v_max = 1 V is therefore met by the defect-free
    // stack and by every one-defect set, and missed by every two-defect set,
    // with margin and no rounding tie.
    let g = 1e16;
    let mechanisms: Vec<Box<dyn Conduction>> = vec![Box::new(Shunt { g })];
    let s = StackIv::new(single(), lattice(4, 3), mechanisms, T, circuit(0.0, 0.0)).unwrap();
    let cc = ConstantCurrent::new(&s, 0.154, 1.0, T_OX, T);
    let law = HydrogenRelease::new();
    let problem = Problem::new(*s.lattice(), FACE, &law, &cc).unwrap();
    for seed in (0..200).chain([u64::MAX]) {
        let (r, events) = run_sample_with_events(&problem, seed, 0);
        assert_eq!(r.t_bd, None);
        assert_eq!(r.q_bd, None);
        assert_eq!(r.last_defect, None);
        assert_eq!(r.defects, 2);
        assert_eq!(
            r.stress_failure,
            Some(StressFailure::NoOperatingPoint { defects: 2 })
        );
        let cells: Vec<u32> = events.iter().map(|e| e.cell).collect();
        assert!(matches!(
            cc.operating_point(&cells),
            Err(StackError::TargetUnreachable { .. })
        ));
        assert!(cc.operating_point(&cells[..1]).is_ok());
    }
}

/// Per sample: `k`, last defect, `t_BD`, `Q_BD`, and the `V_c` in effect at
/// breakdown (the operating point of the defects before the last one), `-1`
/// for none.
fn flatten(cc: &ConstantCurrent<'_>, problem: &Problem<'_>, seed: u64, n: u32) -> Vec<f64> {
    let results: Vec<SampleResult> = run(problem, seed, 0, u64::from(n)).unwrap();
    let v_bd: Vec<f64> = (0..n)
        .into_par_iter()
        .map(|sample| {
            let (r, events) = run_sample_with_events(problem, seed, sample);
            if r.t_bd.is_none() {
                return -1.0;
            }
            let cells: Vec<u32> = events.iter().map(|e| e.cell).collect();
            cc.operating_point(&cells[..cells.len() - 1]).unwrap().v_c
        })
        .collect();
    results
        .iter()
        .zip(v_bd)
        .flat_map(|(r, v)| {
            [
                f64::from(r.defects),
                r.last_defect.map_or(-1.0, f64::from),
                r.t_bd.unwrap_or(-1.0),
                r.q_bd.unwrap_or(-1.0),
                v,
            ]
        })
        .collect()
}

#[test]
fn constant_current_is_bit_identical_on_1_2_and_8_threads() {
    let s = stack(0.0);
    let cc = ConstantCurrent::new(&s, I_TARGET, V_MAX, T_OX, T);
    let law = HydrogenRelease::new();
    let problem = Problem::new(*s.lattice(), FACE, &law, &cc).unwrap();
    for seed in [0, 7, 1, u64::MAX] {
        let v = assert_f64_bits_identical_across_threads(|| flatten(&cc, &problem, seed, 4));
        assert!(v.chunks(5).all(|r| r[2] > 0.0 && r[4] > 0.0), "{v:?}");
    }
}

#[test]
fn edge_cases() {
    let s = stack(0.0);
    let law = HydrogenRelease::new();
    let none = StackState {
        defects: &[],
        spot: None,
    };

    // Zero current: V_c = 0, J = 0, rate zero, no breakdown.
    let cc = ConstantCurrent::new(&s, 0.0, V_MAX, T_OX, T);
    let d = cc.drive(0.0, 0);
    assert_eq!(d.voltage, Some(0.0));
    assert_eq!(d.current_density, Some(0.0));
    assert_eq!(law.rate(&d), 0.0);
    let problem = Problem::new(*s.lattice(), FACE, &law, &cc).unwrap();
    let r = run_sample(&problem, 0, 0);
    assert_eq!((r.t_bd, r.defects, r.stress_failure), (None, 0, None));

    // No defects: CC is the background voltage, and a voltage-driven solve
    // at that voltage gives back the target.
    let cc = ConstantCurrent::new(&s, I_TARGET, V_MAX, T_OX, T);
    let v_c = cc.drive(0.0, 0).voltage.unwrap();
    let back = s.solve(&none, StackDrive::Voltage(v_c)).unwrap().i_total;
    assert!(rel(back, I_TARGET) <= RESIDUAL_TOLERANCE);
    assert_eq!(cc.try_drive_at(5.0, &[]), Ok(cc.drive(0.0, 0)));

    // Target at the bracket limit: the current at v_max itself.
    let i_max = s.at_stack_voltage(&none, V_MAX).unwrap().i_total;
    let cc = ConstantCurrent::new(&s, i_max, V_MAX, T_OX, T);
    let v_c = cc.drive(0.0, 0).voltage.unwrap();
    assert!(rel(v_c, V_MAX) <= 1e-9, "{v_c}");

    // R_s > 0: the oxide sees V_c, not the terminal voltage.
    let s_r = stack(1e9);
    let cc = ConstantCurrent::new(&s_r, I_TARGET, V_MAX, T_OX, T);
    let point = cc.operating_point(&[]).unwrap();
    assert!(point.v_terminal > point.v_c + 0.5, "{point:?}");
    let d = cc.drive(0.0, 0);
    assert_eq!(d.voltage, Some(point.v_c));
    assert_eq!(d.field, Some(point.v_c / T_OX));
    // The same V_c as without R_s: the current fixes it.
    let plain = ConstantCurrent::new(&s, I_TARGET, V_MAX, T_OX, T);
    assert_eq!(d.voltage, plain.drive(0.0, 0).voltage);
}
