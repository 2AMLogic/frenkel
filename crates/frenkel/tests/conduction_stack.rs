//! Tests of the stack I–V, `frenkel::conduction::stack` (#18; design note
//! `docs/design/m4-conduction.md` section 4).
//!
//! Every reference value is computed in the test, from a closed form (the M5
//! note's Eq. M for the ohmic divider) or from direct calls to one mechanism
//! on one column, never from a simulator. All barrier offsets, masses,
//! thicknesses, biases, mechanism parameters, series and parallel
//! conductances and spot values are illustrative (`Source::Assumed`), not
//! material data (`docs/data-provenance.md`).

mod common;

use common::{lattice, layer, p, profile, rel, rel_to};
use frenkel::compliance::{read_out, StackCircuit};
use frenkel::conduction::fowler_nordheim::{FN_FORMULA, FN_RADIAL_FORMULA};
use frenkel::conduction::qpc::{
    BranchThreshold, QpcError, QuantumPointContact, SpotBranch, CONDUCTANCE_QUANTUM,
    ZERO_BIAS_ALPHA_PER_EV, ZERO_BIAS_REL_TOL, ZERO_BIAS_U,
};
use frenkel::conduction::semiconductor::{Doping, SemiconductorElectrode, DENSITY_UNIT};
use frenkel::conduction::stack::{
    cell_column_defect, Drive, EnergyLoss, IvPoint, SemiconductorSide, SeriesCircuit, Spot,
    SpotLaw, SpotModel, StackError, StackIv, StackState, RESIDUAL_TOLERANCE,
};
use frenkel::conduction::{
    ColumnDefect, Conduction, ConductionError, ConductionLayer, DirectTunnelling, DtQuadrature,
    ElectrodeOffsets, FowlerNordheim, ImageForce, InterfaceSteps, Lowering, PooleFrenkel,
    PotentialProfile, SupplyContacts, TrapAssistedTunnelling,
};
use frenkel::constants::{ELECTRON_MASS, ELEMENTARY_CHARGE, HBAR};
use frenkel::fields::{
    solve_coaxial_stack_uncharged, solve_stack_uncharged, CoaxialStackSolution, FieldError,
    Geometry, GeometrySolution, Layer,
};
use frenkel::lattice::{Lattice, NeighbourRule};
use frenkel::numerics::GaussLegendre;
use frenkel::parameter::{Parameter, Source, UnitMismatch};
use frenkel::percolation::{run_sample, DefectOrder};
use frenkel::rng::run_samples;
use frenkel::stats::summary::mean_and_standard_error;
use frenkel::testing::assert_f64_bits_identical_across_threads;
use std::f64::consts::TAU;

const Q: f64 = ELEMENTARY_CHARGE.value();
const M0: f64 = ELECTRON_MASS.value();
const A0: f64 = 1e-9;
const T: f64 = 300.0;

/// One layer of `nz` nm: 3 eV barrier, 0.5 m0.
fn single(nz: u32) -> Vec<ConductionLayer> {
    vec![ConductionLayer::from_ev(
        Layer::new(f64::from(nz) * A0, 3.9),
        3.0,
        Source::Assumed,
        0.5,
        Source::Assumed,
    )
    .unwrap()]
}

/// Two 2 nm layers with different barriers, masses and permittivities.
fn asymmetric() -> Vec<ConductionLayer> {
    vec![
        ConductionLayer::from_ev(
            Layer::new(2e-9, 3.9),
            3.0,
            Source::Assumed,
            0.5,
            Source::Assumed,
        )
        .unwrap(),
        ConductionLayer::from_ev(
            Layer::new(2e-9, 20.0),
            1.5,
            Source::Assumed,
            0.3,
            Source::Assumed,
        )
        .unwrap(),
    ]
}

fn dt() -> DirectTunnelling {
    DirectTunnelling::new(p(5.0 * Q, "J"), p(M0, "kg")).unwrap()
}

/// A coarser energy rule for the many-sample test only (fewer panels); the
/// test compares the stack against itself, so the rule only has to be fixed.
fn dt_coarse() -> DirectTunnelling {
    dt().with_quadrature(DtQuadrature {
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

/// TAT with 1 eV traps, the example of #131. In a 3 eV barrier the traps
/// sit about 2 eV above the cathode Fermi level, so with the occupation
/// factor (#131) they carry almost no current and `I_tot` stays monotone.
fn tat() -> TrapAssistedTunnelling {
    TrapAssistedTunnelling::new(p(1.0 * Q, "J"), p(1e13, "1/s"), p(A0, "m")).unwrap()
}

/// TAT with 2.5 eV traps: within about 0.5 eV of the cathode Fermi level in
/// a 3 eV barrier, so they enter the bias window at the biases tested and
/// the channel dominates the background. Used where leakage must rise with
/// defects.
fn tat_deep() -> TrapAssistedTunnelling {
    TrapAssistedTunnelling::new(p(2.5 * Q, "J"), p(1e13, "1/s"), p(A0, "m")).unwrap()
}

/// Direct tunnelling, Poole–Frenkel and TAT, the single-layer set.
fn all_single() -> Vec<Box<dyn Conduction>> {
    vec![Box::new(dt()), Box::new(pf()), Box::new(tat())]
}

/// QPC with one mode, barrier 0.1 eV above `E_F`, curvature 20 per eV.
fn qpc() -> QuantumPointContact {
    QuantumPointContact::new(p(1.0, "1"), p(0.1 * Q, "J"), p(20.0 / Q, "1/J")).unwrap()
}

fn spot_model(g_c: f64) -> SpotModel {
    SpotModel::new(qpc(), BranchThreshold::new(p(g_c, "1")).unwrap())
}

/// The same model with the opt-in coupled contact (#857).
fn coupled_model(g_c: f64) -> SpotModel {
    SpotModel::coupled(qpc(), BranchThreshold::new(p(g_c, "1")).unwrap())
}

/// A barrier with x = -740 and u = 740 at 1 V.
fn steep_coupled_model() -> SpotModel {
    let contact =
        QuantumPointContact::new(p(1.0, "1"), p(0.5 * Q, "J"), p(1480.0 / Q, "1/J")).unwrap();
    SpotModel::coupled(contact, BranchThreshold::new(p(1.0, "1")).unwrap())
}

fn coupled_stack(
    layers: Vec<ConductionLayer>,
    lat: Lattice,
    mechanisms: Vec<Box<dyn Conduction>>,
    r: f64,
    g: f64,
) -> StackIv {
    StackIv::new(layers, lat, mechanisms, T, circuit(r, g))
        .unwrap()
        .with_spot_model(coupled_model(1.0))
}

/// The bias at which `u = alpha q V / 2` is `u` for the test contact.
fn volts_for_u(u: f64) -> f64 {
    2.0 * u / ZERO_BIAS_ALPHA_PER_EV
}

fn spot_state<'a>(path: &'a [u32], g: f64) -> StackState<'a> {
    StackState {
        defects: &[],
        spot: Some(Spot { path, g_spot: g }),
    }
}

fn circuit(r: f64, g: f64) -> SeriesCircuit {
    SeriesCircuit::new(p(r, "ohm"), p(g, "S")).unwrap()
}

fn stack(
    layers: Vec<ConductionLayer>,
    lat: Lattice,
    mechanisms: Vec<Box<dyn Conduction>>,
    r: f64,
    g: f64,
) -> StackIv {
    StackIv::new(layers, lat, mechanisms, T, circuit(r, g))
        .unwrap()
        .with_spot_model(spot_model(1.0))
}

fn none(defects: &[u32]) -> StackState<'_> {
    StackState {
        defects,
        spot: None,
    }
}

fn volt(s: &StackIv, state: &StackState<'_>, v: f64) -> IvPoint {
    s.solve(state, Drive::Voltage(v)).unwrap()
}

/// The column current computed in the test, independently of the stack:
/// group the cells by column with the documented bridge, call each mechanism
/// on each column, sum, apply `sign(V)`. Columns in `skip` are left out.
fn direct_columns(
    layers: &[ConductionLayer],
    lat: &Lattice,
    mechanisms: &[Box<dyn Conduction>],
    defects: &[u32],
    skip: &[(u32, u32)],
    v: f64,
) -> f64 {
    let prof = profile(layers, v);
    let (nx, ny, _) = lat.dims();
    let mut total = 0.0;
    for iy in 0..ny {
        for ix in 0..nx {
            if skip.contains(&(ix, iy)) {
                continue;
            }
            let col: Vec<ColumnDefect> = defects
                .iter()
                .filter_map(|&c| {
                    let (x, y, k) = lat.coords(c);
                    ((x, y) == (ix, iy)).then(|| ColumnDefect::new((f64::from(k) + 0.5) * A0))
                })
                .collect();
            for m in mechanisms {
                total += A0 * A0 * m.current_density(&prof, &col, T).unwrap();
            }
        }
    }
    total * v.signum()
}

fn path_columns(lat: &Lattice, path: &[u32]) -> Vec<(u32, u32)> {
    let mut cols: Vec<(u32, u32)> = path
        .iter()
        .map(|&c| {
            let (x, y, _) = lat.coords(c);
            (x, y)
        })
        .collect();
    cols.sort_unstable();
    cols.dedup();
    cols
}

/// A straight path through column `(ix, iy)`.
fn column_path(lat: &Lattice, ix: u32, iy: u32) -> Vec<u32> {
    (0..lat.layers())
        .map(|k| lat.index(ix, iy, k).unwrap())
        .collect()
}

#[test]
fn zero_defect_stack_is_the_background() {
    let lat = lattice(5, 4);
    let s = stack(single(4), lat, all_single(), 0.0, 0.0);
    for v in [0.3, 1.0, 2.0, -1.0, -2.5] {
        let pt = volt(&s, &none(&[]), v);
        let prof = profile(&single(4), v);
        let j = dt().current_density(&prof, &[], T).unwrap()
            + pf().current_density(&prof, &[], T).unwrap();
        let expected = 25.0 * A0 * A0 * j * v.signum();
        assert!(
            rel(pt.i_total, expected) <= 1e-12,
            "V={v}: {} vs {expected}",
            pt.i_total
        );
        assert_eq!(pt.i_spot, 0.0);
        assert_eq!(pt.branch, None);
        assert_eq!(pt.v_c, v);
        assert_eq!(pt.v_terminal, v);
        assert_eq!(pt.i_parallel, 0.0);
    }
}

#[test]
fn reclassifying_columns_that_carry_the_same_current_preserves_the_total() {
    let lat = lattice(4, 3);
    let s = stack(
        single(3),
        lat,
        vec![Box::new(pf()), Box::new(tat())],
        0.0,
        0.0,
    );
    // The first trap conducts. The others are in a layer where their
    // contribution is below the rounding of the Poole–Frenkel background.
    let mut defects = vec![lat.index(0, 0, 0).unwrap()];
    let v = 3.9;
    let mixed = volt(&s, &none(&defects), v).i_columns;
    assert!(mixed > volt(&s, &none(&[]), v).i_columns);
    for y in 0..4 {
        for x in 0..4 {
            if (x, y) != (0, 0) {
                defects.push(lat.index(x, y, 2).unwrap());
                assert_eq!(volt(&s, &none(&defects), v).i_columns, mixed);
            }
        }
    }
}

#[test]
fn leakage_rises_with_nested_defect_sets() {
    let lat = lattice(5, 4);
    // Conducting traps (#131): 1 eV traps add less than the rounding of the
    // background here.
    let mechanisms: Vec<Box<dyn Conduction>> =
        vec![Box::new(dt()), Box::new(pf()), Box::new(tat_deep())];
    let s = stack(single(4), lat, mechanisms, 0.0, 0.0);
    let bd = run_sample(&lat, NeighbourRule::Face, 11, 0);
    let order: Vec<u32> = DefectOrder::new(11, 0, lat.cell_count())
        .take(bd.defects as usize)
        .collect();
    // Before breakdown: every prefix short of the breaking defect.
    let currents: Vec<f64> = (0..bd.defects as usize)
        .map(|k| volt(&s, &none(&order[..k]), 1.5).i_total)
        .collect();
    assert!(currents.len() >= 3, "breakdown too early: {}", bd.defects);
    for w in currents.windows(2) {
        assert!(w[1] > w[0], "not strictly increasing: {currents:?}");
    }
}

#[test]
fn leakage_excess_is_linear_in_defect_count_and_thread_independent() {
    const SAMPLES: u32 = 64;
    const K: usize = 4;
    const V: f64 = 1.5;
    let lat = lattice(10, 4); // 400 cells; 4k = 16 defects is 4 %.
                              // Conducting traps (#131), as in `leakage_rises_with_nested_defect_sets`.
    let mechanisms: Vec<Box<dyn Conduction>> =
        vec![Box::new(dt_coarse()), Box::new(pf()), Box::new(tat_deep())];
    let s = stack(single(4), lat, mechanisms, 0.0, 0.0);
    let base = volt(&s, &none(&[]), V).i_total;

    // Per sample: the excess at k, 2k, 4k (nested prefixes of one draw).
    let workload = || -> Vec<f64> {
        run_samples(0, u64::from(SAMPLES), |sample| {
            let order: Vec<u32> = DefectOrder::new(2026, sample, lat.cell_count())
                .take(4 * K)
                .collect();
            [K, 2 * K, 4 * K]
                .map(|k| volt(&s, &none(&order[..k]), V).i_total - base)
                .to_vec()
        })
        .unwrap()
        .into_iter()
        .flatten()
        .collect()
    };
    let flat = assert_f64_bits_identical_across_threads(workload);

    let per_defect = |j: usize, k: usize| -> Vec<f64> {
        (0..SAMPLES as usize)
            .map(|i| flat[3 * i + j] / k as f64)
            .collect()
    };
    let (m1, s1) = mean_and_standard_error(&per_defect(0, K));
    let (m2, s2) = mean_and_standard_error(&per_defect(1, 2 * K));
    let (m4, s4) = mean_and_standard_error(&per_defect(2, 4 * K));
    eprintln!(
        "excess per defect at V = {V} V over {SAMPLES} samples: \
         k={K}: {m1:.4e} +- {s1:.2e} A; k={}: {m2:.4e} +- {s2:.2e} A; k={}: {m4:.4e} +- {s4:.2e} A; \
         background {base:.4e} A",
        2 * K,
        4 * K
    );
    assert!(m1 > 0.0 && m2 > 0.0 && m4 > 0.0);
    // Linear in k: the excess per defect is the same at k, 2k and 4k within
    // 4 combined standard errors (the prefixes are nested, so the estimates
    // are positively correlated and this is conservative).
    for (a, sa, b, sb) in [(m1, s1, m2, s2), (m2, s2, m4, s4), (m1, s1, m4, s4)] {
        let tol = 4.0 * (sa * sa + sb * sb).sqrt();
        assert!((a - b).abs() <= tol, "{a:e} vs {b:e}, tolerance {tol:e}");
    }
}

/// The breakdown sample used by the step tests: a 4 x 4 x 3 lattice.
struct Breakdown {
    lat: Lattice,
    order: Vec<u32>,
    path: Vec<u32>,
}

fn breakdown(seed: u64) -> Breakdown {
    let lat = lattice(4, 3);
    let bd = run_sample(&lat, NeighbourRule::Face, seed, 0);
    let order: Vec<u32> = DefectOrder::new(seed, 0, lat.cell_count())
        .take(bd.defects as usize)
        .collect();
    assert_eq!(*order.last().unwrap(), bd.last_defect);
    assert!(bd.path.contains(&bd.last_defect));
    Breakdown {
        lat,
        order,
        path: bd.path,
    }
}

#[test]
fn step_at_breakdown_is_the_spot_minus_the_removed_columns() {
    let b = breakdown(5);
    let k = b.order.len();
    let s = stack(single(3), b.lat, all_single(), 0.0, 0.0);
    let g_spot = qpc().zero_bias_conductance();
    let before_state = none(&b.order[..k - 1]);
    let after_state = StackState {
        defects: &b.order,
        spot: Some(Spot {
            path: &b.path,
            g_spot,
        }),
    };
    let spot_cols = path_columns(&b.lat, &b.path);
    for v in [1.0, -0.7] {
        let before = volt(&s, &before_state, v);
        let after = volt(&s, &after_state, v);
        assert_eq!(after.branch, Some(SpotBranch::Qpc));
        let i_spot = qpc().current(v).unwrap();
        assert_eq!(after.i_spot, i_spot);
        // The removed columns carried the first k - 1 defects (the last one
        // is on the path, so in a removed column).
        let all = direct_columns(&single(3), &b.lat, &all_single(), &b.order[..k - 1], &[], v);
        let kept = direct_columns(
            &single(3),
            &b.lat,
            &all_single(),
            &b.order[..k - 1],
            &spot_cols,
            v,
        );
        let removed = all - kept;
        let expected = i_spot - removed;
        let step = after.i_total - before.i_total;
        assert!(
            rel(step, expected) <= 1e-12,
            "V={v}: {step:e} vs {expected:e}"
        );
        // A conducting spot: the current steps up in magnitude.
        assert!(step * v > 0.0);
        eprintln!(
            "V = {v} V: before {:.4e} A, after {:.4e} A, spot {i_spot:.4e} A, removed {removed:.4e} A",
            before.i_total, after.i_total
        );
    }

    // Current-driven at the pre-breakdown current of 3.2 V (I_tot is
    // strictly increasing here; see `total_current_is_monotone_on_a_grid`):
    // the terminal voltage steps down. The bias is high enough that the
    // post-breakdown root (~1e-7 V) is resolved by the solve's absolute
    // tolerance of 1e-15 v_max; at the 2 V current used before #131 the
    // 1 eV traps no longer conduct and that root would be ~4e-11 V.
    let i_target = volt(&s, &before_state, 3.2).i_total;
    let drive = Drive::Current {
        i_target,
        v_max: 4.0,
    };
    let v_before = s.solve(&before_state, drive).unwrap().v_terminal;
    let v_after = s.solve(&after_state, drive).unwrap().v_terminal;
    assert!(rel(v_before, 3.2) < 1e-9, "{v_before}");
    assert!(v_after < v_before, "{v_after} vs {v_before}");
}

/// A root far below the bracket (here about 4e-11 V against `v_max = 3 V`) is
/// located to its own relative accuracy, not to a fraction of `v_max`: the
/// solve returns the point instead of a misreported `NoRoot` (`I_tot` is
/// continuous there; there is no jump).
#[test]
fn tiny_root_current_drive_is_solved() {
    let b = breakdown(5);
    let spot = Spot {
        path: &b.path,
        g_spot: qpc().zero_bias_conductance(),
    };
    let after = StackState {
        defects: &b.order,
        spot: Some(spot),
    };
    // Series resistance exercises the voltage-driven path as well.
    for (r, g) in [(0.0, 0.0), (2.0e4, 1e-12)] {
        let s = stack(single(3), b.lat, all_single(), r, g);
        for (v_c0, v_max) in [(4.0e-11, 3.0), (-4.0e-11, 3.0), (4.0e-11, 4.0)] {
            let i0 = s.at_stack_voltage(&after, v_c0).unwrap().i_total;
            let pt = s
                .solve(
                    &after,
                    Drive::Current {
                        i_target: i0,
                        v_max,
                    },
                )
                .unwrap();
            assert!(rel(pt.i_total, i0) <= 1e-6, "{:e} vs {i0:e}", pt.i_total);
            assert!(rel(pt.v_c, v_c0) <= 1e-6, "{:e} vs {v_c0:e}", pt.v_c);
            // The voltage drive at the resulting terminal voltage returns it.
            let back = volt(&s, &after, pt.v_terminal);
            assert!(
                rel(back.i_total, i0) <= 1e-6,
                "{:e} vs {i0:e}",
                back.i_total
            );
        }
    }
}

#[test]
fn series_circuit_matches_the_ohmic_divider() {
    let lat = lattice(3, 2);
    let path = column_path(&lat, 0, 0);
    let g0 = CONDUCTANCE_QUANTUM.value();
    let g_spot = 3.0 * g0;
    let state = StackState {
        defects: &[],
        spot: Some(Spot {
            path: &path,
            g_spot,
        }),
    };
    for r in [1e3, 4.7e4] {
        for g_p in [0.0, 1e-4] {
            let s = stack(single(2), lat, Vec::new(), r, g_p);
            for v in [0.5, 2.0, -1.3] {
                let pt = volt(&s, &state, v);
                assert_eq!(pt.branch, Some(SpotBranch::Ohmic));
                // M5 note, Eq. M: G_S in series with G_spot + G_P.
                let g_s = 1.0 / r;
                let den = g_s + g_spot + g_p;
                let i = g_s * v * (g_spot + g_p) / den;
                let v_c = g_s * v / den;
                assert!(rel(pt.i_total, i) <= 1e-9, "{} vs {i}", pt.i_total);
                assert!(rel(pt.v_c, v_c) <= 1e-9, "{} vs {v_c}", pt.v_c);
                assert!(rel(pt.i_spot, g_spot * pt.v_c) <= 1e-12);
                assert!(rel(pt.i_parallel, g_p * pt.v_c) <= 1e-15 || g_p == 0.0);
                assert_eq!(pt.i_columns, 0.0);
                assert!(pt.i_total.abs() < v.abs() / r);
                assert_eq!(pt.v_terminal, v);
            }
        }
    }
    // R_s = 0: no solve, V_c = V exactly.
    let s = stack(single(2), lat, Vec::new(), 0.0, 1e-4);
    let pt = volt(&s, &state, 1.7);
    assert_eq!(pt.v_c, 1.7);
    assert!(rel(pt.i_total, (g_spot + 1e-4) * 1.7) <= 1e-12);
}

#[test]
fn current_and_voltage_drives_round_trip() {
    let b = breakdown(9);
    let k = b.order.len();
    let s = stack(single(3), b.lat, all_single(), 2.0e4, 1e-12);
    let before = none(&b.order[..k - 1]);
    let after = StackState {
        defects: &b.order,
        spot: Some(Spot {
            path: &b.path,
            g_spot: qpc().zero_bias_conductance(),
        }),
    };
    // Before breakdown I_tot is strictly increasing (unique root, see
    // `total_current_is_monotone_on_a_grid`); after it the spot dominates at
    // any bias.
    for (state, biases) in [(&before, [2.0, -2.2]), (&after, [1.2, -0.9])] {
        for v0 in biases {
            let i0 = volt(&s, state, v0).i_total;
            let cur = s
                .solve(
                    state,
                    Drive::Current {
                        i_target: i0,
                        v_max: 3.0,
                    },
                )
                .unwrap();
            assert!(rel(cur.i_total, i0) <= 1e-9, "{} vs {i0}", cur.i_total);
            assert!(
                rel(cur.v_terminal, v0) <= 1e-9,
                "{} vs {v0}",
                cur.v_terminal
            );
            let back = volt(&s, state, cur.v_terminal);
            assert!(rel(back.i_total, i0) <= 1e-9, "{} vs {i0}", back.i_total);
            assert!(rel(back.v_c, cur.v_c) <= 1e-9);
        }
    }
    // Unreachable: just above the current at the bound, and just below it.
    let i_max = s.at_stack_voltage(&before, 3.0).unwrap().i_total;
    let above = s.solve(
        &before,
        Drive::Current {
            i_target: i_max * (1.0 + 1e-9),
            v_max: 3.0,
        },
    );
    assert!(matches!(above, Err(StackError::TargetUnreachable { .. })));
    let below = s
        .solve(
            &before,
            Drive::Current {
                i_target: i_max * (1.0 - 1e-9),
                v_max: 3.0,
            },
        )
        .unwrap();
    assert!(below.v_c > 2.9 && below.v_c <= 3.0);
    // Zero target: exactly zero.
    let zero = s
        .solve(
            &after,
            Drive::Current {
                i_target: 0.0,
                v_max: 3.0,
            },
        )
        .unwrap();
    assert_eq!((zero.i_total, zero.v_c, zero.v_terminal), (0.0, 0.0, 0.0));
}

#[test]
fn polarity_symmetric_and_asymmetric() {
    // Symmetric single layer, defect layers mirrored k -> nz - 1 - k.
    let lat = lattice(4, 4);
    let s = stack(single(4), lat, all_single(), 0.0, 0.0);
    let order: Vec<u32> = DefectOrder::new(3, 0, lat.cell_count()).take(6).collect();
    let mirrored: Vec<u32> = order
        .iter()
        .map(|&c| {
            let (x, y, k) = lat.coords(c);
            lat.index(x, y, 3 - k).unwrap()
        })
        .collect();
    for v in [0.8, 2.0] {
        let pos = volt(&s, &none(&order), v).i_total;
        let neg = volt(&s, &none(&mirrored), -v).i_total;
        assert!(pos > 0.0);
        assert!(rel(neg, -pos) <= 1e-12, "{neg:e} vs {:e}", -pos);
    }

    // Asymmetric two-layer stack: DT and TAT (Poole–Frenkel is single-layer).
    let mech = || -> Vec<Box<dyn Conduction>> { vec![Box::new(dt()), Box::new(tat())] };
    let s = stack(asymmetric(), lat, mech(), 0.0, 0.0);
    for v in [1.0, 2.0] {
        let pos = volt(&s, &none(&order), v).i_total;
        let neg = volt(&s, &none(&order), -v).i_total;
        assert!(pos > 0.0 && neg < 0.0);
        assert!(rel(pos, -neg) > 1e-3, "{pos:e} vs {neg:e}");
        let d_pos = direct_columns(&asymmetric(), &lat, &mech(), &order, &[], v);
        let d_neg = direct_columns(&asymmetric(), &lat, &mech(), &order, &[], -v);
        assert!(rel(pos, d_pos) <= 1e-12, "{pos:e} vs {d_pos:e}");
        assert!(rel(neg, d_neg) <= 1e-12, "{neg:e} vs {d_neg:e}");
    }
}

#[test]
fn spot_branch_follows_the_selector() {
    let lat = lattice(2, 2);
    let path = column_path(&lat, 1, 1);
    let s = stack(single(2), lat, Vec::new(), 0.0, 0.0);
    let cut = BranchThreshold::new(p(1.0, "1")).unwrap().conductance();
    let below = f64::from_bits(cut.to_bits() - 1);
    let above = f64::from_bits(cut.to_bits() + 1);
    for (g, branch) in [
        (below, SpotBranch::Qpc),
        (cut, SpotBranch::Ohmic),
        (above, SpotBranch::Ohmic),
    ] {
        let state = StackState {
            defects: &[],
            spot: Some(Spot {
                path: &path,
                g_spot: g,
            }),
        };
        for v in [0.4, -1.1] {
            let pt = volt(&s, &state, v);
            assert_eq!(pt.branch, Some(branch));
            match branch {
                SpotBranch::Qpc => assert_eq!(pt.i_spot, qpc().current(v).unwrap()),
                SpotBranch::Ohmic => assert!(rel(pt.i_spot, g * v) <= 1e-12),
            }
            assert_eq!(pt.i_total, pt.i_spot);
        }
    }
}

// ---------------------------------------------------------------------------
// The coupled spot law (#857, `docs/design/m5-coupled-spot.md`)
// ---------------------------------------------------------------------------

/// The opt-in is explicit and changes one thing: below the cut-off the spot
/// is the coupled contact at `g_spot`. The fixed law, the ohmic branch and
/// the selection give the bits they gave before.
#[test]
fn the_coupled_law_changes_only_the_qpc_branch() {
    let lat = lattice(2, 2);
    let path = column_path(&lat, 1, 1);
    let layers = single(2);
    let fixed = stack(layers, lat, Vec::new(), 0.0, 0.0);
    let coupled = coupled_stack(single(2), lat, Vec::new(), 0.0, 0.0);
    assert_eq!(fixed.spot_model().unwrap().law(), SpotLaw::Fixed);
    assert_eq!(coupled.spot_model().unwrap().law(), SpotLaw::Coupled);
    let model = coupled.spot_model().unwrap();
    assert_eq!(
        (model.qpc(), model.threshold()),
        (qpc(), spot_model(1.0).threshold())
    );
    let legacy = SpotModel::new(qpc(), model.threshold());
    assert_eq!(
        (legacy.law(), legacy.qpc(), legacy.threshold()),
        (SpotLaw::Fixed, qpc(), model.threshold())
    );

    let cut = BranchThreshold::new(p(1.0, "1")).unwrap().conductance();
    let below = f64::from_bits(cut.to_bits() - 1);
    // The ohmic branch: the same bits under both laws.
    for g in [cut, below + 1.0, 3.0 * cut] {
        assert_eq!(
            fixed.spot_model().unwrap().threshold().select(g),
            Ok(SpotBranch::Ohmic)
        );
        for v in [0.4, -1.1, 2.0] {
            let a = volt(&fixed, &spot_state(&path, g), v);
            let b = volt(&coupled, &spot_state(&path, g), v);
            assert_eq!(a.branch, Some(SpotBranch::Ohmic));
            assert_eq!(b.branch, Some(SpotBranch::Ohmic));
            assert_eq!(a.i_spot.to_bits(), b.i_spot.to_bits(), "g={g} v={v}");
            assert!(rel(a.i_spot, g * v) <= 1e-12);
        }
    }
    // The fixed law on the QPC branch: the contact's own current, as before.
    for g in [below, 0.1 * cut, 0.0] {
        for v in [0.4, -1.1, 2.0] {
            let a = volt(&fixed, &spot_state(&path, g), v);
            assert_eq!(a.branch, Some(SpotBranch::Qpc));
            assert_eq!(a.i_spot, qpc().current(v).unwrap());
        }
    }
    // The coupled law on the QPC branch: the coupled contact at `g_spot`.
    for g in [below, 0.1 * cut, 1e-4 * cut] {
        for v in [0.4, -1.1, 2.0] {
            let b = volt(&coupled, &spot_state(&path, g), v);
            assert_eq!(b.branch, Some(SpotBranch::Qpc));
            assert_eq!(b.i_spot, qpc().coupled_current(g, v).unwrap());
            assert!(
                rel(b.i_spot, g * v) > 1e-3,
                "not the ohmic current at finite bias"
            );
        }
    }
}

/// Through the stack solve, on both drive modes and with a series element:
/// below the cut-off the slope of the spot current at zero bias is `g_spot`
/// within [`ZERO_BIAS_REL_TOL`], the current is zero at zero bias and odd,
/// and the total current increases strictly through both signs of bias at a
/// fixed conductance, with the background columns around the spot.
#[test]
fn the_coupled_spot_has_its_grown_conductance_through_the_stack_solve() {
    let b = breakdown(5);
    let cut = CONDUCTANCE_QUANTUM.value(); // g_c = 1 of `coupled_stack`
    let conductances = [
        1e-3 * cut,
        0.1 * cut,
        0.5 * cut,
        f64::from_bits(cut.to_bits() - 1),
    ];
    for (r, g_p) in [(0.0, 0.0), (2.0e4, 1e-12)] {
        let s = coupled_stack(single(3), b.lat, all_single(), r, g_p);
        let path = &b.path;
        for g in conductances {
            let zero = volt(&s, &spot_state(path, g), 0.0);
            assert_eq!((zero.i_spot, zero.branch), (0.0, Some(SpotBranch::Qpc)));
            // The slope at zero bias through the voltage drive. With a series
            // element the spot sees `v_c < v`, so the slope is read against
            // `v_c`, which is the coupled contact's own.
            let v = volts_for_u(ZERO_BIAS_U);
            let near_zero = volt(&s, &spot_state(path, g), v);
            let slope = near_zero.i_spot / near_zero.v_c;
            assert!(
                (slope / g - 1.0).abs() < ZERO_BIAS_REL_TOL,
                "g={g}: {slope}"
            );
            assert_eq!(
                near_zero.i_spot.to_bits(),
                qpc().coupled_current(g, near_zero.v_c).unwrap().to_bits()
            );
            if r == 0.0 {
                assert_eq!(near_zero.v_c, v);
            } else {
                assert!(near_zero.v_c < v && near_zero.v_c > 0.0);
            }
            // ... and through the current drive: the spot carries the target,
            // and the voltage it sits at is the coupled contact's.
            let i_target = 0.5 * qpc().coupled_current(g, 1.0).unwrap();
            let pt = s
                .solve(
                    &spot_state(path, g),
                    Drive::Current {
                        i_target,
                        v_max: 3.0,
                    },
                )
                .unwrap();
            assert!(
                rel(pt.i_total, i_target) <= 1e-9,
                "g={g}: {} vs {i_target}",
                pt.i_total
            );
            // The spot's share of the target is the coupled law at its `v_c`.
            let expected = qpc().coupled_current(g, pt.v_c).unwrap();
            assert!(rel(expected, pt.i_spot) <= 1e-12);
            assert!(pt.i_spot <= i_target && pt.i_spot > 0.0);
            let tiny = i_target / g;
            assert!(
                pt.v_c > 0.0 && pt.v_c <= tiny,
                "g={g}: {} vs {tiny}",
                pt.v_c
            );
            // Strictly increasing and odd across both signs.
            let mut last = f64::NEG_INFINITY;
            for k in -40..=40 {
                let v = f64::from(k) * 0.1;
                let p = volt(&s, &spot_state(path, g), v);
                assert!(p.i_total > last, "g={g} v={v}: {} then {last}", p.i_total);
                assert!(p.i_spot * v > 0.0 || v == 0.0);
                last = p.i_total;
            }
            for k in 1..=40 {
                let v = f64::from(k) * 0.1;
                let (up, down) = (
                    volt(&s, &spot_state(path, g), v),
                    volt(&s, &spot_state(path, g), -v),
                );
                // The spot's own law is exactly odd at its `v_c`.
                assert_eq!(
                    up.i_spot.to_bits(),
                    qpc().coupled_current(g, up.v_c).unwrap().to_bits()
                );
                assert_eq!(
                    down.i_spot.to_bits(),
                    qpc().coupled_current(g, down.v_c).unwrap().to_bits()
                );
                assert_eq!(
                    down.i_spot.to_bits(),
                    (-up.i_spot).to_bits(),
                    "g={g} v={v} r={r}"
                );
                assert_eq!(down.v_c.to_bits(), (-up.v_c).to_bits(), "g={g} v={v} r={r}");
                if r > 0.0 {
                    assert!(up.v_c < v && up.v_c > 0.0);
                }
            }
        }
    }
}

/// The boundaries of the design note: at `g_spot = 0` the coupled spot
/// carries no current and a current target is unreachable; the current
/// scales exactly with `g_spot` (doubling it doubles the current); at the
/// cut-off the zero-bias conductance is continuous while the finite-bias
/// current steps by the shape factor, which exceeds one for the test
/// contact (barrier above `E_F`).
#[test]
fn the_coupled_spot_at_its_boundaries_and_the_cut_off() {
    let lat = lattice(2, 2);
    let path = column_path(&lat, 1, 1);
    let s = coupled_stack(single(2), lat, Vec::new(), 0.0, 0.0);
    let cut = CONDUCTANCE_QUANTUM.value();
    let below = f64::from_bits(cut.to_bits() - 1);
    let v = 0.7;
    // Zero conductance: no current, and nothing to carry a target.
    let zero = volt(&s, &spot_state(&path, 0.0), v);
    assert_eq!(
        (zero.i_spot, zero.i_total, zero.branch),
        (0.0, 0.0, Some(SpotBranch::Qpc))
    );
    assert!(matches!(
        s.solve(
            &spot_state(&path, 0.0),
            Drive::Current {
                i_target: 1e-12,
                v_max: 3.0
            }
        ),
        Err(StackError::TargetUnreachable { .. })
    ));
    // Exactly proportional to the grown conductance.
    let g = 0.3 * cut;
    let i = volt(&s, &spot_state(&path, g), v).i_spot;
    assert_eq!(2.0 * i, volt(&s, &spot_state(&path, 2.0 * g), v).i_spot);
    assert_eq!(i / 8.0, volt(&s, &spot_state(&path, g / 8.0), v).i_spot);
    // At the cut-off: continuous at zero bias, a step at finite bias.
    let tiny = volts_for_u(1e-6);
    let slope = |g| volt(&s, &spot_state(&path, g), tiny).i_spot / tiny;
    assert!(rel(slope(below), slope(cut)) < 1e-9);
    let (q, o) = (
        volt(&s, &spot_state(&path, below), v).i_spot,
        volt(&s, &spot_state(&path, cut), v).i_spot,
    );
    assert!(
        q > o,
        "the step up to ohmic at the cut-off is a step down: {q} vs {o}"
    );
    let shape = qpc().coupled_current(below, v).unwrap() / (below * v);
    assert!(rel(q / o, shape) < 1e-12 && shape > 1.0);
    // Under a clamp the step shows as a jump of the spot voltage.
    let i_target = 0.5 * o;
    let v_below = s
        .solve(
            &spot_state(&path, below),
            Drive::Current {
                i_target,
                v_max: 3.0,
            },
        )
        .unwrap()
        .v_c;
    let v_cut = s
        .solve(
            &spot_state(&path, cut),
            Drive::Current {
                i_target,
                v_max: 3.0,
            },
        )
        .unwrap()
        .v_c;
    assert!(v_below < v_cut, "{v_below} vs {v_cut}");
    // An invalid conductance is an error, never a branch.
    assert_eq!(
        s.at_stack_voltage(&spot_state(&path, -1.0), v).unwrap_err(),
        StackError::Qpc(QpcError::InvalidSpotConductance(-1.0))
    );
    assert!(qpc().coupled_modes(g).unwrap() * CONDUCTANCE_QUANTUM.value() > g);
}

#[test]
fn a_subnormal_cut_off_still_carries_ohmic_current() {
    let lat = lattice(2, 2);
    let path = column_path(&lat, 1, 1);
    let model = coupled_model(1e-305);
    let cut = model.threshold().conductance();
    assert!(cut.is_subnormal() && (1.0 / cut).is_infinite());
    let below = f64::from_bits(cut.to_bits() - 1);
    let s = stack(single(2), lat, Vec::new(), 0.0, 0.0).with_spot_model(model);
    for v in [1.0, -1.0] {
        let qpc = s.at_stack_voltage(&spot_state(&path, below), v).unwrap();
        assert_eq!(qpc.branch, Some(SpotBranch::Qpc));
        assert!(qpc.i_spot.abs() > cut);
        let ohmic = s.at_stack_voltage(&spot_state(&path, cut), v).unwrap();
        assert_eq!(ohmic.branch, Some(SpotBranch::Ohmic));
        assert_eq!(ohmic.i_spot, cut * v);
        assert_eq!(ohmic.i_total, ohmic.i_spot);
    }
}

/// A crossing of the cut-off under a current drive needs voltage headroom:
/// at the cut-off the spot is ohmic and carries at most `G_BD v_max`, while
/// just below it the supra-ohmic coupled contact carries more.
#[test]
fn crossing_the_cut_off_needs_voltage_headroom() {
    let lat = lattice(2, 2);
    let path = column_path(&lat, 1, 1);
    let s = coupled_stack(single(2), lat, Vec::new(), 0.0, 0.0);
    let cut = CONDUCTANCE_QUANTUM.value();
    let below = f64::from_bits(cut.to_bits() - 1);
    let drive = Drive::Current {
        i_target: 2.0 * cut,
        v_max: 1.0,
    };
    let v = s.solve(&spot_state(&path, below), drive).unwrap().v_c;
    assert!((v - 0.675974).abs() < 1e-6, "{v}");
    assert!(matches!(
        s.solve(&spot_state(&path, cut), drive),
        Err(StackError::TargetUnreachable { .. })
    ));
}

/// A clamp that the coupled contact reaches is not refused because a factor
/// of its current underflows: at `x = -740`, `alpha = 1480/eV`, the smallest
/// subnormal conductance carries `5.5 uA` at `1 V`.
#[test]
fn a_reachable_clamp_is_not_lost_to_underflow() {
    let lat = lattice(2, 2);
    let path = column_path(&lat, 1, 1);
    let s = stack(single(2), lat, Vec::new(), 0.0, 0.0).with_spot_model(steep_coupled_model());
    let solution = s
        .solve(
            &spot_state(&path, f64::from_bits(1)),
            Drive::Current {
                i_target: 1e-6,
                v_max: 1.0,
            },
        )
        .unwrap();
    assert!(solution.v_c > 0.9 && solution.v_c < 1.0, "{}", solution.v_c);
}

/// The coupled spot with defective columns, which the stack evaluates in
/// parallel: bit-identical on 1, 2 and 8 threads, on both drive modes.
#[test]
fn coupled_outputs_are_bit_identical_across_threads() {
    let b = breakdown(5);
    let s = coupled_stack(single(3), b.lat, all_single(), 2.0e4, 1e-12);
    let cut = CONDUCTANCE_QUANTUM.value();
    let g = 0.2 * cut;
    let i_target = 0.5 * qpc().coupled_current(g, 1.0).unwrap();
    let out = assert_f64_bits_identical_across_threads(|| {
        let pre = none(&b.order);
        let post = StackState {
            defects: &b.order,
            spot: Some(Spot {
                path: &b.path,
                g_spot: g,
            }),
        };
        [
            volt(&s, &pre, 1.5).i_total,
            volt(&s, &post, 1.5).i_total,
            volt(&s, &post, 1.5).i_spot,
            volt(&s, &post, -1.5).i_total,
            s.solve(
                &post,
                Drive::Current {
                    i_target,
                    v_max: 3.0,
                },
            )
            .unwrap()
            .v_c,
            s.read_resistance(&post, 0.5).unwrap(),
        ]
        .to_vec()
    });
    assert!(out[2] > 0.0 && out[4] > 0.0);
}

#[test]
fn total_current_is_monotone_on_a_grid() {
    let b = breakdown(5);
    let s = stack(single(3), b.lat, all_single(), 0.0, 0.0);
    let grid: Vec<f64> = (-30..=30).map(|i| f64::from(i) * 0.1).collect();
    let strictly_increasing = |xs: &[f64], what: &str| {
        for w in xs.windows(2) {
            assert!(w[1] > w[0], "{what}: {} then {}", w[0], w[1]);
        }
    };
    // Direct tunnelling and Poole–Frenkel (no defects): strictly increasing
    // through V_c = 0.
    let background: Vec<f64> = grid
        .iter()
        .map(|&v| s.at_stack_voltage(&none(&[]), v).unwrap().i_columns)
        .collect();
    strictly_increasing(&background, "background");
    // The spot on both branches, with the background columns around it.
    for g in [
        qpc().zero_bias_conductance(),
        5.0 * CONDUCTANCE_QUANTUM.value(),
    ] {
        let post = StackState {
            defects: &[],
            spot: Some(Spot {
                path: &b.path,
                g_spot: g,
            }),
        };
        let pts: Vec<IvPoint> = grid
            .iter()
            .map(|&v| s.at_stack_voltage(&post, v).unwrap())
            .collect();
        let spot: Vec<f64> = pts.iter().map(|p| p.i_spot).collect();
        let total: Vec<f64> = pts.iter().map(|p| p.i_total).collect();
        strictly_increasing(&spot, "spot");
        strictly_increasing(&total, "spot and background");
    }
    // With defects (TAT, #131): strictly increasing through V_c = 0 as well.
    // The #15 form fell with |V_c| below about 1.1 V and jumped at 0; the
    // occupation factor removed both. The TAT channel alone still dips at
    // higher bias (silc "Limitations"), far below the background here.
    let k = b.order.len();
    let pre = none(&b.order[..k - 1]);
    let defective: Vec<f64> = grid
        .iter()
        .map(|&v| s.at_stack_voltage(&pre, v).unwrap().i_columns)
        .collect();
    strictly_increasing(&defective, "defective columns");
    // With conducting traps the channel dominates and its dip survives in
    // I_tot (#131; silc "Limitations"): the trap rides the band, and once its
    // level is below E_F,c the cathode-to-trap barrier keeps growing.
    // Recorded, not hidden; if this starts failing, update the stack docs.
    let deep: Vec<Box<dyn Conduction>> = vec![Box::new(dt()), Box::new(pf()), Box::new(tat_deep())];
    let s_deep = stack(single(3), b.lat, deep, 0.0, 0.0);
    let deep_iv: Vec<f64> = grid
        .iter()
        .map(|&v| s_deep.at_stack_voltage(&pre, v).unwrap().i_columns)
        .collect();
    assert_eq!(s_deep.at_stack_voltage(&pre, 0.0).unwrap().i_columns, 0.0);
    assert!(
        deep_iv.windows(2).any(|w| w[1] < w[0]),
        "the deep-trap stack became monotone; update the stack docs"
    );
}

/// The TAT channel is continuous at `V_c = 0` (#131): with the electrode
/// occupation factor a trap carries no current at zero bias and its current
/// is linear through it, so `I_tot` does not jump. Before #131 the channel
/// tended to `q nu / 2` per trap as `V_c -> 0`, and a current target of the
/// 1.2 V point lay below `I(0+)`, so bisection ended on the jump and the
/// solve returned `StackError::NoRoot`. The same target now solves.
#[test]
fn tat_channel_is_continuous_at_zero_bias_and_low_targets_solve() {
    let b = breakdown(9);
    let k = b.order.len();
    let s = stack(single(3), b.lat, all_single(), 2.0e4, 1e-12);
    let pre = none(&b.order[..k - 1]);
    let clean = none(&[]);
    let at = |state: &StackState<'_>, v: f64| s.at_stack_voltage(state, v).unwrap().i_columns;
    assert_eq!(at(&pre, 0.0), 0.0);
    let near_zero = at(&pre, 1e-9);
    let at_one = at(&pre, 1.1);
    eprintln!("defective columns: I(1e-9 V) = {near_zero:.4e} A, I(1.1 V) = {at_one:.4e} A");
    // Far below one trap's q nu0 / 2 (the old limit), and below I(1.1 V).
    assert!(
        near_zero > 0.0 && near_zero < 1e-20 * Q * 1e13 / 2.0,
        "{near_zero:e}"
    );
    assert!(near_zero < at_one, "{near_zero:e} vs {at_one:e}");
    // Linear through the origin, as the background is.
    for v in [1e-9, -1e-9] {
        let ratio = (at(&pre, v) / v) / (at(&pre, 1e3 * v) / (1e3 * v));
        assert!((ratio - 1.0).abs() < 1e-3, "{ratio}");
    }
    // The target of the 1.2 V point solves, with and without defects.
    for state in [&pre, &clean] {
        let i_target = volt(&s, state, 1.2).i_total;
        let pt = s
            .solve(
                state,
                Drive::Current {
                    i_target,
                    v_max: 3.0,
                },
            )
            .unwrap();
        assert!(rel(pt.v_terminal, 1.2) <= 1e-9, "{}", pt.v_terminal);
    }

    // Conducting traps: defects add current at every bias, and a target in
    // the falling range of I_tot (several roots) still solves to a root: the
    // current is continuous, so bisection cannot end on a jump.
    let deep: Vec<Box<dyn Conduction>> = vec![Box::new(dt()), Box::new(pf()), Box::new(tat_deep())];
    let s_deep = stack(single(3), b.lat, deep, 2.0e4, 1e-12);
    let at_deep = |v: f64| s_deep.at_stack_voltage(&pre, v).unwrap().i_columns;
    let at_clean = |v: f64| s_deep.at_stack_voltage(&clean, v).unwrap().i_columns;
    for v in [1e-6, 0.5, 1.2, 2.5, -1.0] {
        assert!(at_deep(v).abs() > at_clean(v).abs(), "{v}");
    }
    assert!(at_deep(1.9) < at_deep(1.5), "expected the falling range");
    let i_target = volt(&s_deep, &pre, 1.8).i_total;
    let pt = s_deep
        .solve(
            &pre,
            Drive::Current {
                i_target,
                v_max: 3.0,
            },
        )
        .unwrap();
    eprintln!(
        "deep traps: target I(1.8 V) = {i_target:.4e} A solved at V = {:.4} V",
        pt.v_terminal
    );
    assert!(
        rel(pt.i_total, i_target) <= 1e-9,
        "{} vs {i_target}",
        pt.i_total
    );
}

#[test]
fn edge_cases() {
    let lat = lattice(4, 3);
    let s = stack(single(3), lat, all_single(), 1e3, 1e-9);
    let path = vec![
        lat.index(0, 0, 0).unwrap(),
        lat.index(1, 0, 0).unwrap(),
        lat.index(1, 0, 1).unwrap(),
        lat.index(1, 0, 2).unwrap(),
    ];
    // A path crossing two columns, one of which also holds an off-path defect.
    let defects = [
        path[0],
        path[1],
        lat.index(0, 0, 2).unwrap(),
        lat.index(3, 3, 1).unwrap(),
    ];
    let state = StackState {
        defects: &defects,
        spot: Some(Spot {
            path: &path,
            g_spot: qpc().zero_bias_conductance(),
        }),
    };
    // V = 0: exactly zero, with and without a series resistance.
    let z = volt(&s, &state, 0.0);
    assert_eq!(
        (z.i_total, z.i_columns, z.i_parallel, z.i_spot, z.v_c),
        (0.0, 0.0, 0.0, 0.0, 0.0)
    );
    // The two path columns are removed; only (3, 3) carries a defect.
    let s0 = stack(single(3), lat, all_single(), 0.0, 0.0);
    let pt = volt(&s0, &state, 1.0);
    let kept = direct_columns(
        &single(3),
        &lat,
        &all_single(),
        &defects,
        &[(0, 0), (1, 0)],
        1.0,
    );
    assert!(rel(pt.i_columns, kept) <= 1e-12);
    // Small and large biases: finite, or an error, never NaN.
    for v in [1e-6, -1e-6, 1e3, -1e3] {
        match s.solve(&state, Drive::Voltage(v)) {
            Ok(pt) => assert!(pt.i_total.is_finite() && pt.v_c.is_finite(), "V={v}"),
            Err(e) => assert!(!matches!(e, StackError::Root(_)), "V={v}: {e}"),
        }
    }
    // A single-layer lattice: the first defect breaks down.
    let thin = lattice(3, 1);
    let bd = run_sample(&thin, NeighbourRule::Face, 1, 0);
    assert_eq!(bd.defects, 1);
    let s1 = stack(single(1), thin, all_single(), 0.0, 0.0);
    let after = volt(
        &s1,
        &StackState {
            defects: &[bd.last_defect],
            spot: Some(Spot {
                path: &bd.path,
                g_spot: qpc().zero_bias_conductance(),
            }),
        },
        0.5,
    );
    let before = volt(&s1, &none(&[]), 0.5);
    assert!(after.i_total > before.i_total);
}

#[test]
fn errors_are_returned_not_panics() {
    let lat = lattice(3, 2);
    let s = stack(single(2), lat, all_single(), 1e3, 0.0);
    let ok = none(&[]);
    for v in [f64::NAN, f64::INFINITY] {
        assert!(matches!(
            s.solve(&ok, Drive::Voltage(v)),
            Err(StackError::InvalidVoltage(_))
        ));
        assert!(matches!(
            s.solve(
                &ok,
                Drive::Current {
                    i_target: v,
                    v_max: 1.0
                }
            ),
            Err(StackError::InvalidCurrent(_))
        ));
    }
    for v_max in [f64::NAN, f64::INFINITY, 0.0, -1.0] {
        assert!(matches!(
            s.solve(
                &ok,
                Drive::Current {
                    i_target: 1e-12,
                    v_max
                }
            ),
            Err(StackError::InvalidVoltageBound(_))
        ));
    }
    // Negative circuit values (a Parameter cannot hold a non-finite value).
    assert!(matches!(
        SeriesCircuit::new(p(-1.0, "ohm"), p(0.0, "S")),
        Err(StackError::InvalidSeriesResistance(_))
    ));
    assert!(matches!(
        SeriesCircuit::new(p(0.0, "ohm"), p(-1.0, "S")),
        Err(StackError::InvalidParallelConductance(_))
    ));
    assert!(Parameter::try_new(f64::NAN, "ohm", Source::Assumed, None).is_err());
    // Cells outside the lattice, in the defects and in the path.
    let n = lat.cell_count();
    assert_eq!(
        s.solve(&none(&[0, n]), Drive::Voltage(1.0)),
        Err(StackError::CellOutsideLattice {
            cell: n,
            cell_count: n
        })
    );
    let bad_path = [0, n + 5];
    assert!(matches!(
        s.solve(
            &StackState {
                defects: &[],
                spot: Some(Spot {
                    path: &bad_path,
                    g_spot: 1e-5
                })
            },
            Drive::Voltage(1.0)
        ),
        Err(StackError::CellOutsideLattice { .. })
    ));
    assert_eq!(
        s.solve(&none(&[2, 2]), Drive::Voltage(1.0)),
        Err(StackError::DuplicateDefect(2))
    );
    let spot = |path: &'static [u32], g: f64| StackState {
        defects: &[],
        spot: Some(Spot { path, g_spot: g }),
    };
    assert_eq!(
        s.solve(&spot(&[], 1e-5), Drive::Voltage(1.0)),
        Err(StackError::EmptySpotPath)
    );
    assert_eq!(
        s.solve(&spot(&[0, 9], -1e-5), Drive::Voltage(1.0)),
        Err(StackError::Qpc(QpcError::InvalidSpotConductance(-1e-5)))
    );
    let bare = StackIv::new(single(2), lat, Vec::new(), T, circuit(0.0, 0.0)).unwrap();
    assert_eq!(
        bare.solve(&spot(&[0, 9], 1e-5), Drive::Voltage(1.0)),
        Err(StackError::NoSpotModel)
    );
    // Stack thickness not the lattice's; no layers; bad temperature.
    assert!(matches!(
        StackIv::new(single(3), lat, Vec::new(), T, circuit(0.0, 0.0)),
        Err(StackError::ThicknessMismatch { .. })
    ));
    assert!(matches!(
        StackIv::new(Vec::new(), lat, Vec::new(), T, circuit(0.0, 0.0)),
        Err(StackError::EmptyStack)
    ));
    assert!(matches!(
        StackIv::new(single(2), lat, Vec::new(), -1.0, circuit(0.0, 0.0)),
        Err(StackError::Conduction(ConductionError::InvalidTemperature(
            _
        )))
    ));
    // An empty mechanism list is valid: no column current.
    assert_eq!(volt(&bare, &none(&[1, 4]), 1.0).i_total, 0.0);
    // A mechanism error is propagated unchanged, also from inside the solve:
    // Poole–Frenkel refuses a multilayer profile.
    let two = stack(
        asymmetric(),
        lattice(3, 4),
        vec![Box::new(pf()) as Box<dyn Conduction>],
        1e3,
        0.0,
    );
    let unchanged = StackError::Conduction(ConductionError::OutsideRegime {
        mechanism: "Poole-Frenkel",
        reason: "single-layer profile required",
    });
    assert_eq!(two.solve(&ok, Drive::Voltage(1.0)), Err(unchanged));
    assert!(matches!(
        two.solve(
            &ok,
            Drive::Current {
                i_target: 1e-12,
                v_max: 1.0
            }
        ),
        Err(StackError::Conduction(
            ConductionError::OutsideRegime { .. }
        ))
    ));
}

#[test]
fn bridge_matches_the_documented_convention() {
    let lat = lattice(3, 5);
    for c in [0, 7, 22, lat.cell_count() - 1] {
        let ((ix, iy), d) = cell_column_defect(&lat, c).unwrap();
        let (x, y, k) = lat.coords(c);
        assert_eq!((ix, iy), (x, y));
        assert_eq!(d.z, (f64::from(k) + 0.5) * A0);
    }
    // Layer 0 (the lattice's top) is at the profile's z = 0 electrode.
    let top = lat.index(0, 0, 0).unwrap();
    assert!(lat.touches_top(top));
    assert_eq!(cell_column_defect(&lat, top).unwrap().1.z, 0.5 * A0);
}

// ---- Electrode offsets (#441) ------------------------------------------
// All offsets below are illustrative (`Source::Assumed`), not material data.

fn offsets(origin_ev: f64, far_ev: f64) -> ElectrodeOffsets {
    ElectrodeOffsets::from_ev(origin_ev, Source::Assumed, far_ev, Source::Assumed).unwrap()
}

fn electrode_profile(layers: &[ConductionLayer], v: f64, e: &ElectrodeOffsets) -> PotentialProfile {
    let geo: Vec<Layer> = layers.iter().map(ConductionLayer::layer).collect();
    let sol = solve_stack_uncharged(&geo, v).unwrap();
    PotentialProfile::with_electrodes(layers, &sol, e).unwrap()
}

fn dt_only() -> Vec<Box<dyn Conduction>> {
    vec![Box::new(dt())]
}

#[test]
fn zero_electrode_offsets_reproduce_the_default_profile() {
    for layers in [single(4), asymmetric()] {
        for v in [-2.0, 0.0, 1.5] {
            assert_eq!(
                electrode_profile(&layers, v, &offsets(0.0, 0.0)),
                profile(&layers, v)
            );
        }
    }
    let lat = lattice(4, 4);
    let plain = stack(single(4), lat, dt_only(), 0.0, 0.0);
    let zero = stack(single(4), lat, dt_only(), 0.0, 0.0).with_electrodes(offsets(0.0, 0.0));
    for v in [-2.0, 1.0] {
        let a = volt(&plain, &none(&[]), v).i_total;
        let b = volt(&zero, &none(&[]), v).i_total;
        assert_eq!(a.to_bits(), b.to_bits());
    }
}

#[test]
fn electrode_offsets_set_the_interface_barriers_and_keep_the_fermi_levels() {
    // Barrier 3 eV; electrode at z = 0 shifted by 0.2 eV, at z = L by 0.7 eV.
    let e = offsets(0.2, 0.7);
    let (v, t) = (1.0, 4e-9);
    let pro = electrode_profile(&single(4), v, &e);
    let seg = pro.segments()[0];
    // Barrier at each interface, from the Fermi level of its own electrode.
    assert!(rel(seg.u_end, 3.7 * Q) <= 1e-12);
    assert!(rel(seg.u_start + v * Q, 3.2 * Q) <= 1e-12);
    // The terminal voltage is unchanged by the built-in field.
    assert!(rel(pro.applied_voltage(), v) <= 1e-12);
    // The built-in field tilts U by (w_far - w_origin) on top of qV.
    let rise = seg.u_end - seg.u_start;
    assert!(rel(rise, v * Q + 0.5 * Q) <= 1e-12);
    assert!(rel(seg.slope(), rise / t) <= 1e-12);
}

#[test]
fn equal_electrodes_give_the_same_current_at_plus_and_minus_v() {
    let lat = lattice(4, 4);
    let s = stack(single(4), lat, dt_only(), 0.0, 0.0).with_electrodes(offsets(0.4, 0.4));
    for v in [0.8, 2.0] {
        let pos = volt(&s, &none(&[]), v).i_total;
        let neg = volt(&s, &none(&[]), -v).i_total;
        assert!(pos > 0.0);
        // Same bound as `polarity_symmetric_and_asymmetric`: the mirrored
        // arithmetic of the two cathodes agrees to a few ulp, not bit for bit,
        // with or without electrode offsets.
        assert!(rel(neg, -pos) <= 1e-12, "{neg:e} vs {:e}", -pos);
    }
}

#[test]
fn unequal_electrodes_make_the_current_depend_on_polarity() {
    let lat = lattice(4, 4);
    // Same single layer; the z = L electrode has the higher barrier. The
    // built-in field then points the way a V > 0 field does (the potential
    // energy rises from z = 0 to z = L), so at V > 0 it adds to the applied
    // field and at V < 0 it opposes it. The larger net field at V > 0 wins
    // over the higher cathode barrier there (3.8 eV against 3.0 eV).
    let high_far = stack(single(4), lat, dt_only(), 0.0, 0.0).with_electrodes(offsets(0.0, 0.8));
    for v in [1.0, 2.0] {
        let pos = volt(&high_far, &none(&[]), v).i_total;
        let neg = volt(&high_far, &none(&[]), -v).i_total;
        assert!(pos > 0.0 && neg < 0.0);
        assert!(pos > -neg, "{pos:e} vs {neg:e}");
    }
    // Swapping the electrodes swaps the polarity (mirror of the single layer).
    let high_origin = stack(single(4), lat, dt_only(), 0.0, 0.0).with_electrodes(offsets(0.8, 0.0));
    for v in [1.0, 2.0] {
        let a = volt(&high_far, &none(&[]), v).i_total;
        let b = volt(&high_origin, &none(&[]), -v).i_total;
        assert!(rel(a, -b) <= 1e-12, "{a:e} vs {b:e}");
    }
}

#[test]
fn zero_bias_returns_exactly_zero_with_a_built_in_field() {
    let lat = lattice(4, 4);
    let s = stack(single(4), lat, dt_only(), 0.0, 0.0).with_electrodes(offsets(0.0, 0.8));
    let z = volt(&s, &none(&[]), 0.0);
    assert_eq!((z.i_total, z.i_columns), (0.0, 0.0));
    // And at the mechanism level: no cathode at V = 0, so exactly 0.0.
    let pro = electrode_profile(&single(4), 0.0, &offsets(0.0, 0.8));
    assert_eq!(dt().current_density(&pro, &[], T).unwrap(), 0.0);
}

#[test]
fn electrode_offsets_reject_a_wrong_unit() {
    let ok = p(Q, "J");
    let bad = p(1.0, "kg");
    assert!(matches!(
        ElectrodeOffsets::new(ok, bad),
        Err(ConductionError::WrongUnit(_))
    ));
}

// ---- Polarity-dependent injection (#444) ----

use frenkel::kinetics::injection_energy::InjectionEnergy;
use frenkel::kinetics::GenerationRate;
use frenkel::stack::{Stack, StackLayer};

fn clean() -> StackState<'static> {
    none(&[])
}

#[test]
fn injection_is_identical_for_both_signs_of_a_symmetric_layer() {
    let s = stack(single(4), lattice(4, 4), vec![Box::new(dt())], 0.0, 0.0);
    for v in [0.8, 2.0] {
        let up = s.injection(&clean(), v).unwrap();
        let down = s.injection(&clean(), -v).unwrap();
        assert!(up.flux > 0.0);
        assert!(
            rel(up.flux, down.flux) <= 1e-12,
            "{} vs {}",
            up.flux,
            down.flux
        );
        assert_eq!(up.layer_energy.len(), 1);
        assert!(rel(up.layer_energy[0], v * Q) <= 1e-12);
        assert!(rel(up.layer_energy[0], down.layer_energy[0]) <= 1e-12);
    }
    let zero = s.injection(&clean(), 0.0).unwrap();
    assert_eq!((zero.flux, zero.layer_energy), (0.0, vec![0.0]));
}

#[test]
fn injection_depends_on_polarity_for_an_asymmetric_stack() {
    let s = stack(asymmetric(), lattice(4, 4), vec![Box::new(dt())], 0.0, 0.0);
    let (up, down) = (
        s.injection(&clean(), 2.0).unwrap(),
        s.injection(&clean(), -2.0).unwrap(),
    );
    // Flux: the cathode and its barrier differ between the signs.
    assert!(
        rel(up.flux, down.flux) > 1e-3,
        "{} vs {}",
        up.flux,
        down.flux
    );
    // The layer touching the anode gets q|V| (layer 0 for V > 0, layer 1 for
    // V < 0); the other layer's energy is set by the band edge it enters.
    assert!(rel(up.layer_energy[0], 2.0 * Q) <= 1e-12);
    assert!(rel(down.layer_energy[1], 2.0 * Q) <= 1e-12);
    assert!(rel(up.layer_energy[1], down.layer_energy[0]) > 1e-3);
    // Direct check of the internal interface for V > 0: the carriers enter
    // layer 0 at z = 2 nm, with kinetic energy E_F,c - U_0(z_end), E_F,c = 0.
    let prof = profile(&asymmetric(), 2.0);
    let expected = (-prof.segments()[0].u_end).max(0.0);
    assert!(rel(up.layer_energy[1], expected) <= 1e-12);
}

#[test]
fn polarity_law_changes_rate_and_failing_layer_with_the_sign() {
    // Two layers of 2 nm, as `asymmetric()`; 4 x 4 columns each.
    let layer = |eps_r| StackLayer {
        lattice: lattice(4, 2),
        eps_r,
    };
    let layers = [layer(3.9), layer(20.0)];
    let s = stack(asymmetric(), lattice(4, 4), vec![Box::new(dt())], 0.0, 0.0);
    let law = InjectionEnergy::new();
    let laws: [&dyn GenerationRate; 2] = [&law, &law];
    let rates = |v: f64| -> Vec<f64> {
        let inj = s.injection(&clean(), v).unwrap();
        let st = Stack::new(&layers, NeighbourRule::Face, &laws, v, T, f64::INFINITY)
            .unwrap()
            .with_injection(inj.flux, &inj.layer_energy)
            .unwrap();
        st.problems().unwrap();
        inj.layer_energy
            .iter()
            .map(|&e| {
                law.rate(
                    &frenkel::kinetics::Drive::new(413.15)
                        .with_carrier_energy(e)
                        .with_injected_flux(inj.flux),
                )
            })
            .collect()
    };
    let (up, down) = (rates(2.0), rates(-2.0));
    let argmax = |r: &[f64]| usize::from(r[1] > r[0]);
    assert_ne!(argmax(&up), argmax(&down), "{up:?} vs {down:?}");
    assert!(up != down);
    // A wrong length is refused.
    let st = Stack::new(&layers, NeighbourRule::Face, &laws, 2.0, T, 1.0).unwrap();
    assert!(matches!(
        st.with_injection(1.0, &[0.0]),
        Err(frenkel::stack::StackError::InjectionCount { .. })
    ));
}

#[test]
fn abs_v_laws_are_bit_identical_with_and_without_injection_entries() {
    use frenkel::kinetics::one_over_e::OneOverE;
    let layer = |eps_r| StackLayer {
        lattice: lattice(3, 2),
        eps_r,
    };
    let layers = [layer(3.9), layer(20.0)];
    let law = OneOverE::new(1.0e-3, 5.0e8, 3.0e9);
    let laws: [&dyn GenerationRate; 2] = [&law, &law];
    let run = |inject: bool, v: f64| {
        let mut st = Stack::new(&layers, NeighbourRule::Face, &laws, v, 398.15, 1.0e6).unwrap();
        if inject {
            st = st.with_injection(1.0e20, &[1.0 * Q, 2.0 * Q]).unwrap();
        }
        frenkel::stack::run(&st, 7, 0, 8)
            .unwrap()
            .iter()
            .map(|s| (s.t_bd.map(f64::to_bits), s.layer))
            .collect::<Vec<_>>()
    };
    for v in [2.0, -2.0] {
        assert_eq!(run(false, v), run(true, v));
    }
}

// Energy loss of the injected carriers (issue #476).

fn loss(lengths: &[f64], e_inf_ev: f64) -> EnergyLoss {
    EnergyLoss::new(
        lengths.iter().map(|&l| p(l, "m")).collect(),
        p(e_inf_ev * Q, "J"),
    )
    .unwrap()
}

#[test]
fn energy_loss_off_is_bit_identical_to_ballistic() {
    for layers in [single(4), asymmetric()] {
        let s = stack(layers, lattice(4, 4), vec![Box::new(dt())], 0.0, 0.0);
        for v in [-2.0, 0.0, 1.5] {
            let inj = s.injection(&clean(), v).unwrap();
            assert_eq!(inj.layer_energy, inj.ballistic_energy);
        }
    }
}

#[test]
fn film_thin_against_the_loss_length_is_ballistic() {
    let off = stack(single(4), lattice(4, 4), vec![Box::new(dt())], 0.0, 0.0);
    // d / l = 4e-9 / 4e-3 = 1e-6.
    let on = stack(single(4), lattice(4, 4), vec![Box::new(dt())], 0.0, 0.0)
        .with_energy_loss(loss(&[4e-3], 0.5))
        .unwrap();
    for v in [-2.0, 1.0, 2.0] {
        let a = off.injection(&clean(), v).unwrap();
        let b = on.injection(&clean(), v).unwrap();
        assert_eq!(a.layer_energy, b.ballistic_energy);
        assert!(rel(a.layer_energy[0], b.layer_energy[0]) <= 1e-5);
    }
}

#[test]
fn film_thick_against_the_loss_length_delivers_a_bias_independent_energy() {
    // d / l = 40 and E_inf = 0.5 eV, below every q|V| used.
    let s = stack(single(4), lattice(4, 4), vec![Box::new(dt())], 0.0, 0.0)
        .with_energy_loss(loss(&[1e-10], 0.5))
        .unwrap();
    for v in [1.0, 2.0, 3.0, -3.0] {
        let inj = s.injection(&clean(), v).unwrap();
        assert!(rel(inj.layer_energy[0], 0.5 * Q) <= 1e-12, "{v}");
        assert!(inj.ballistic_energy[0] > inj.layer_energy[0]);
    }
    // Loss never raises the energy: below E_inf the ballistic value stays.
    let inj = s.injection(&clean(), 0.3).unwrap();
    assert_eq!(inj.layer_energy, inj.ballistic_energy);
    // Zero bias delivers nothing.
    let zero = s.injection(&clean(), 0.0).unwrap();
    assert_eq!(zero.layer_energy, vec![0.0]);
}

#[test]
fn energy_loss_is_validated_and_accumulates_along_the_path() {
    let s = stack(asymmetric(), lattice(4, 4), vec![Box::new(dt())], 0.0, 0.0);
    assert!(matches!(
        s.with_energy_loss(loss(&[1e-9], 0.0)),
        Err(StackError::EnergyLossLayerCount {
            given: 1,
            layers: 2
        })
    ));
    assert!(EnergyLoss::new(vec![p(0.0, "m")], p(0.0, "J")).is_err());
    assert!(EnergyLoss::new(vec![p(1e-9, "J")], p(0.0, "J")).is_err());
    assert!(EnergyLoss::new(vec![p(1e-9, "m")], p(-Q, "J")).is_err());
    // Two layers of 2 nm, l = 2 nm each, E_inf = 0: V > 0 anodes at layer 0,
    // which is behind both layers (tau = 2 for the cathode-side layer 1 first).
    let s = stack(asymmetric(), lattice(4, 4), vec![Box::new(dt())], 0.0, 0.0)
        .with_energy_loss(loss(&[2e-9, 2e-9], 0.0))
        .unwrap();
    let inj = s.injection(&clean(), 2.0).unwrap();
    // V > 0: cathode at z = L; layer 0's anode interface is crossed after
    // both layers (tau = 2), layer 1's interface after layer 1 only (tau = 1).
    assert!(
        rel(
            inj.layer_energy[0],
            inj.ballistic_energy[0] * (-2.0f64).exp()
        ) <= 1e-12
    );
    assert!(
        rel(
            inj.layer_energy[1],
            inj.ballistic_energy[1] * (-1.0f64).exp()
        ) <= 1e-12
    );
}

/// Two equal 2 nm layers with a 3 eV barrier each: below the barrier the
/// carriers cross the cathode-side layer under it.
fn two_equal_barriers() -> Vec<ConductionLayer> {
    (0..2)
        .map(|_| {
            ConductionLayer::from_ev(
                Layer::new(2e-9, 3.9),
                3.0,
                Source::Assumed,
                0.5,
                Source::Assumed,
            )
            .unwrap()
        })
        .collect()
}

/// Issue #490, `docs/design/m8-stacks.md` section 12: a step whose
/// anode-side interface lies above the cathode Fermi level receives no
/// kinetic energy, so its rate is exactly zero. This is the ballistic picture,
/// not a bug, and it holds for both polarities, with energy loss on or off.
#[test]
fn a_step_behind_a_band_edge_above_the_cathode_fermi_level_gets_zero_energy() {
    let law = InjectionEnergy::new();
    let plain = stack(
        two_equal_barriers(),
        lattice(4, 4),
        vec![Box::new(dt())],
        0.0,
        0.0,
    );
    let lossy = stack(
        two_equal_barriers(),
        lattice(4, 4),
        vec![Box::new(dt())],
        0.0,
        0.0,
    )
    .with_energy_loss(loss(&[2e-9, 2e-9], 0.0))
    .unwrap();
    for (s, lossy) in [(&plain, false), (&lossy, true)] {
        // V > 0: the anode is layer 0; V < 0: layer 1.
        for (v, anode, other) in [(2.0, 0, 1), (-2.0, 1, 0)] {
            let inj = s.injection(&clean(), v).unwrap();
            assert!(inj.flux > 0.0);
            assert!(rel(inj.ballistic_energy[anode], 2.0 * Q) <= 1e-12);
            assert_eq!(inj.ballistic_energy[other], 0.0, "v={v}");
            assert_eq!(inj.layer_energy[other], 0.0, "v={v} loss={lossy}");
            // The law gives the zero-energy step no generation, not a floor.
            let d = |e: f64| {
                frenkel::kinetics::Drive::new(T)
                    .with_field(v.abs() / 4e-9)
                    .with_voltage(v.abs() / 2.0)
                    .with_injected_flux(inj.flux)
                    .with_carrier_energy(e)
            };
            assert_eq!(law.rate(&d(inj.layer_energy[other])), 0.0);
            assert!(law.rate(&d(inj.layer_energy[anode])) > 0.0);
        }
        let zero = s.injection(&clean(), 0.0).unwrap();
        assert_eq!(zero.layer_energy, vec![0.0, 0.0]);
    }
}

// ---- Coaxial cylindrical shells (#753) ----------------------------------
// Every value below is illustrative (`Source::Assumed`), not material data.

/// A coaxial geometry of inner radius `r` (m).
fn coaxial(r: f64) -> Geometry {
    Geometry::coaxial_cylindrical(p(r, "m"))
}

/// The shared radial solve of `layers` at bias `v` around radius `r`.
fn coaxial_solution(layers: &[ConductionLayer], r: f64, v: f64) -> CoaxialStackSolution {
    let geo: Vec<Layer> = layers.iter().map(ConductionLayer::layer).collect();
    solve_coaxial_stack_uncharged(&geo, p(r, "m"), v).unwrap()
}

/// The coaxial profile of `layers` at bias `v` around radius `r`.
fn radial(layers: &[ConductionLayer], r: f64, v: f64) -> PotentialProfile {
    PotentialProfile::coaxial(layers, &coaxial_solution(layers, r, v)).unwrap()
}

/// `2 ∫ κ dx` over the radial depth `[lo, hi]` at `energy`, an independent
/// numerical integral of the logarithmic barrier: `U` is read through the
/// shared solve's own shell query, and the integration is composite
/// Gauss–Legendre of order 8 in the radial offset, on 16 uniform panels or,
/// where a shell holds a turning point, on panels bisected 60 times toward
/// it. Nothing here is shared with the profile or the WKB module.
fn graded_action(
    layers: &[ConductionLayer],
    sol: &CoaxialStackSolution,
    energy: f64,
    lo: f64,
    hi: f64,
) -> f64 {
    let hbar = HBAR.value();
    let rule = GaussLegendre::new(8).unwrap();
    let mut total = 0.0;
    let mut depth = 0.0;
    for (j, l) in layers.iter().enumerate() {
        let d = l.layer().thickness;
        // The part of `[lo, hi]` in this shell, as offsets from its inner radius.
        let a = (lo - depth).clamp(0.0, d);
        let b = (hi - depth).clamp(0.0, d);
        depth += d;
        if b <= a {
            continue;
        }
        let g = |x: f64| {
            l.affinity_offset().value() - Q * sol.potential_in_shell(j, x).unwrap() - energy
        };
        let kappa = |x: f64| (2.0 * l.effective_mass().value() * g(x).max(0.0)).sqrt() / hbar;
        let (ga, gb) = (g(a), g(b));
        let mut nodes = vec![a];
        if ga * gb <= 0.0 {
            // The turning point: `U − E` is monotone in a shell, so bisection
            // on it finds the radius where it vanishes.
            let (mut xa, mut xb) = (a, b);
            for _ in 0..200 {
                let xm = 0.5 * (xa + xb);
                if g(xm) * ga > 0.0 {
                    xa = xm;
                } else {
                    xb = xm;
                }
            }
            let x_t = 0.5 * (xa + xb);
            for far in [a, b] {
                let step = (x_t - far).signum();
                let mut width = (x_t - far).abs() / 2.0;
                let mut x = far;
                for _ in 0..60 {
                    x += step * width;
                    nodes.push(x);
                    width /= 2.0;
                }
            }
        } else {
            for i in 1..16 {
                nodes.push(a + (b - a) * f64::from(i) / 16.0);
            }
        }
        nodes.push(b);
        nodes.sort_by(f64::total_cmp);
        total += nodes
            .windows(2)
            .map(|w| rule.integrate(kappa, w[0], w[1]))
            .sum::<f64>();
    }
    2.0 * total
}

#[test]
fn coaxial_profile_follows_the_shared_radial_solution() {
    // Two shells with a permittivity, a barrier and a mass jump around an
    // inner electrode of 20 nm radius.
    let layers = asymmetric();
    let r = 20e-9;
    let geo: Vec<Layer> = layers.iter().map(ConductionLayer::layer).collect();
    for v in [-1.5, 1.5, 0.0] {
        let sol = coaxial_solution(&layers, r, v);
        let profile = PotentialProfile::coaxial(&layers, &sol).unwrap();
        assert_eq!(profile.geometry(), coaxial(r));
        assert!(profile.is_coaxial());
        assert_eq!(profile.thickness(), 4e-9);
        assert_eq!(profile.boundaries(), [0.0, 2e-9, 4e-9].as_slice());
        assert!(rel(profile.applied_voltage(), v) <= 1e-15 || v == 0.0);

        // `U(z) = ΔE_j − q φ(r)` with `φ` from the solve's own query.
        for k in 0..=400 {
            let z = profile.thickness() * f64::from(k) / 400.0;
            let j = profile.layer_index(z).unwrap();
            let want = layers[j].affinity_offset().value() - Q * sol.potential_at_depth(z).unwrap();
            let got = profile.value(z).unwrap();
            assert!(
                (got - want).abs() <= 1e-12 * Q,
                "v = {v}, z = {z}: {got} vs {want}"
            );
        }
        if v == 0.0 {
            assert_eq!(profile.cathode_radius(), None);
            continue;
        }
        // The local slope is `q E_r(r)`, falling as 1/r inside a shell; the
        // slope of a shell is its mean over the radial path.
        for z in [0.0, 5e-10, 1e-9, 2e-9, 3e-9, 4e-9] {
            let local = profile.local_slope(z).unwrap();
            assert!(rel(local, Q * sol.field_at_depth(z).unwrap()) <= 1e-12);
        }
        for (j, seg) in profile.segments().iter().enumerate() {
            let mean = seg.slope() / Q;
            assert!(
                (mean - sol.voltage_drop[j] / geo[j].thickness).abs()
                    <= 1e-12 * (v.abs() / geo[j].thickness).max(1e-300)
            );
            let mid = profile.boundaries()[j] + 0.5 * geo[j].thickness;
            assert!(rel(mean, profile.local_slope(mid).unwrap() / Q) > 1e-4);
        }
        // Reference surface: the injecting electrode is the inner one at
        // `-V` and the outer one at `+V`.
        let expected = if v < 0.0 { r } else { r + 4e-9 };
        assert!(rel(profile.cathode_radius().unwrap(), expected) <= 1e-15);
    }

    // The geometry dispatcher gives the planar constructors bit for bit.
    let sol = solve_stack_uncharged(&geo, 1.5).unwrap();
    let planar = PotentialProfile::new(&layers, &sol).unwrap();
    assert_eq!(planar.geometry(), Geometry::Planar);
    assert_eq!(planar.cathode_radius(), None);
    let e = offsets(0.3, -0.2);
    assert_eq!(
        PotentialProfile::with_geometry(
            &layers,
            &GeometrySolution::Planar(sol.clone()),
            None,
            None
        )
        .unwrap(),
        planar
    );
    assert_eq!(
        PotentialProfile::with_geometry(
            &layers,
            &GeometrySolution::Planar(sol.clone()),
            Some(&e),
            None
        )
        .unwrap(),
        electrode_profile(&layers, 1.5, &e)
    );

    // A solution of another stack is refused.
    let other = vec![
        ConductionLayer::from_ev(
            Layer::new(2e-9, 3.9),
            3.0,
            Source::Assumed,
            0.5,
            Source::Assumed,
        )
        .unwrap(),
        ConductionLayer::from_ev(
            Layer::new(2e-9, 21.0),
            1.5,
            Source::Assumed,
            0.3,
            Source::Assumed,
        )
        .unwrap(),
    ];
    let sol = coaxial_solution(&layers, r, 1.5);
    assert_eq!(
        PotentialProfile::coaxial(&other, &sol),
        Err(ConductionError::InconsistentSolution { layer: 1 })
    );
    assert_eq!(
        PotentialProfile::coaxial(&other[..1], &sol),
        Err(ConductionError::LayerCountMismatch {
            layers: 1,
            fields: 2
        })
    );
}

#[test]
fn radial_wkb_action_matches_an_independent_integral_of_the_logarithmic_barrier() {
    // Two shells with a permittivity, a barrier and a mass jump around an
    // inner electrode of 20 nm radius, at both polarities: the inner
    // electrode injects at `-V` and the outer one at `+V`.
    let layers = asymmetric();
    let r = 20e-9;
    let v = 1.2;
    for v in [-v, v] {
        let sol = coaxial_solution(&layers, r, v);
        let profile = PotentialProfile::coaxial(&layers, &sol).unwrap();
        let segs = profile.segments();
        let ends: Vec<f64> = segs.iter().flat_map(|s| [s.u_start, s.u_end]).collect();
        // The cathode Fermi level on the profile's `U` scale: 0 for `V > 0`
        // (the electrode at `z = L`) and `q|V|` for `V < 0` (the electrode
        // at `z = 0`).
        let cathode_fermi = if v > 0.0 { 0.0 } else { -Q * v };
        let cases = [
            (
                ends.iter().copied().fold(f64::INFINITY, f64::min) - 0.5 * Q,
                "entirely forbidden path",
            ),
            (
                0.5 * (segs[0].u_start + segs[0].u_end),
                "turning point inside the first shell",
            ),
            (
                0.5 * (segs[1].u_start + segs[1].u_end),
                "turning point inside the second shell",
            ),
            (cathode_fermi, "cathode Fermi level"),
        ];
        for (energy, name) in cases {
            let got = dt().wkb_exponent(&profile, energy);
            let want = graded_action(&layers, &sol, energy, 0.0, profile.thickness());
            assert!(
                got > 0.0 && rel(got, want) <= 1e-11,
                "v = {v}, {name}: {got} vs {want}"
            );
            // A path cut inside a shell: each part is right on its own and
            // the two sum to the whole path.
            let cut = 1e-9;
            let low = tat().wkb_exponent(&profile, energy, 0.0, cut);
            let high = tat().wkb_exponent(&profile, energy, cut, profile.thickness());
            assert!(
                (low + high - got).abs() <= 1e-12 * got,
                "v = {v}, {name}: parts {low} + {high}"
            );
            assert!(rel(low, graded_action(&layers, &sol, energy, 0.0, cut)) <= 1e-11);
            assert!(
                rel(
                    high,
                    graded_action(&layers, &sol, energy, cut, profile.thickness())
                ) <= 1e-11
            );
        }
    }
}

#[test]
fn radial_action_and_cathode_depend_on_the_polarity() {
    // A symmetric single shell is its own mirror image in a planar stack and
    // is not in a coaxial one: the inner electrode sits where the field is
    // higher, so the same barrier is thinner when it injects.
    let layers = single(4);
    let v = 1.0;
    let up = profile(&layers, v);
    let down = profile(&layers, -v);
    // The cathode Fermi level on the profile's `U` scale: 0 for `V > 0`
    // (the electrode at `z = L`), `q|V|` for `V < 0` (the electrode at `z = 0`).
    let e_f = |bias: f64| if bias > 0.0 { 0.0 } else { Q * bias.abs() };
    let planar_up = dt().wkb_exponent(&up, e_f(v));
    let planar_down = dt().wkb_exponent(&down, e_f(-v));
    assert_eq!(planar_up.to_bits(), planar_down.to_bits());

    let r = 20e-9;
    let outer = radial(&layers, r, v);
    let inner = radial(&layers, r, -v);
    assert_eq!(inner.cathode_radius(), Some(r));
    assert_eq!(outer.cathode_radius(), Some(r + 4e-9));
    let s_outer = dt().wkb_exponent(&outer, e_f(v));
    let s_inner = dt().wkb_exponent(&inner, e_f(-v));
    assert!(
        s_inner < planar_up && planar_up < s_outer,
        "{s_inner} < {planar_up} < {s_outer}"
    );
    // Each against the independent integral, at the Fermi level of the
    // electrode that injects.
    for (sign, pr) in [(-v, &inner), (v, &outer)] {
        let sol = coaxial_solution(&layers, r, sign);
        let e = if sign < 0.0 { Q * v } else { 0.0 };
        let s = dt().wkb_exponent(pr, e);
        assert!(rel(s, graded_action(&layers, &sol, e, 0.0, pr.thickness())) <= 1e-11);
    }
}

#[test]
fn radial_current_densities_converge_to_planar_at_first_order() {
    // Two 4 nm shells in the direct-tunnelling regime. Each radial current
    // density is referred to its own injecting shell boundary (the reference
    // surface) and the planar one to any plane: that is the consistent
    // normalization. The difference is `O(L / r_inner)` of either sign and
    // halves when the radius doubles; the geometric mean of the two
    // polarities has no first-order term.
    let fixtures = [
        (vec![layer(4e-9, 3.0, 0.5)], 1.0, "3 eV, 0.5 m0 at 1 V"),
        (vec![layer(4e-9, 3.9, 0.4)], 2.0, "3.9 eV, 0.4 m0 at 2 V"),
    ];
    for (layers, v, name) in fixtures {
        let d = 4e-9;
        let j_planar = dt().current_density(&profile(&layers, v), &[], T).unwrap();
        let mut previous: Option<(f64, f64, f64)> = None;
        for k in 0..5 {
            let r = d * 20.0 * f64::from(1 << k);
            let inner = radial(&layers, r, -v);
            let outer = radial(&layers, r, v);
            assert_eq!(inner.cathode_radius(), Some(r));
            let j_inner = dt().current_density(&inner, &[], T).unwrap();
            let j_outer = dt().current_density(&outer, &[], T).unwrap();
            let (e_inner, e_outer) = (j_inner / j_planar - 1.0, j_outer / j_planar - 1.0);
            let e_mean = (j_inner * j_outer).sqrt() / j_planar - 1.0;
            // The current per unit axial length of the whole circumference
            // through the reference surface, `I/L = 2 π r_cathode J`.
            let per_length = TAU * inner.cathode_radius().unwrap() * j_inner;
            assert!(rel(per_length, TAU * r * j_inner) <= 1e-15);
            // The inner boundary has the higher field and the thinner barrier.
            assert!(
                e_inner > 0.0 && e_outer < 0.0,
                "{name}: {e_inner} {e_outer}"
            );
            if let Some((p_inner, p_outer, p_mean)) = previous {
                // A second-order term of about 2 % at `L / r = 0.05`; a
                // second-order deviation would not halve but quarter.
                assert!(
                    rel(0.5 * p_inner, e_inner) <= 0.05,
                    "{name}, inner: {p_inner} -> {e_inner}"
                );
                assert!(
                    rel(0.5 * p_outer, e_outer) <= 0.05,
                    "{name}, outer: {p_outer} -> {e_outer}"
                );
                assert!(
                    e_mean.abs() <= 0.3 * p_mean.abs(),
                    "{name}, mean: {p_mean} -> {e_mean}"
                );
            }
            assert!(
                e_mean.abs() < 0.01 * e_inner.abs(),
                "{name}: {e_mean} vs {e_inner}"
            );
            previous = Some((e_inner, e_outer, e_mean));
        }
        let (e_inner, _, _) = previous.unwrap();
        assert!(e_inner < 0.01, "{name}: {e_inner}");
    }
}

#[test]
fn fowler_nordheim_radial_path_uses_the_local_field_and_the_radial_action() {
    let layers = single(5);
    let t = 5e-9;
    let v = 6.0;
    let r = 20e-9;
    for v in [-v, v] {
        let sol = coaxial_solution(&layers, r, v);
        let profile = PotentialProfile::coaxial(&layers, &sol).unwrap();
        let c = FowlerNordheim.radial_coefficients(&profile).unwrap();
        assert_eq!(c.a.source(), Source::Formula(FN_RADIAL_FORMULA));
        assert!((c.barrier / Q - 3.0).abs() < 1e-12);
        assert_eq!(c.effective_mass, 0.5 * M0);
        // The local field at the injecting shell boundary: the inner one for
        // `-V`, the outer one for `+V`. Neither is the mean field.
        let at = if v < 0.0 { 0.0 } else { t };
        assert!(rel(c.field, sol.field_at_depth(at).unwrap().abs()) <= 1e-12);
        assert!(rel(c.field, sol.voltage_drop[0] / t) > 0.02);
        // The radial WKB action at the cathode Fermi level.
        let e_f = if v < 0.0 { -Q * v } else { 0.0 };
        assert!(rel(c.action, graded_action(&layers, &sol, e_f, 0.0, t)) <= 1e-11);
        let j = FowlerNordheim.current_density(&profile, &[], T).unwrap();
        assert!(rel(j, c.a.value() * c.field * c.field * (-c.action).exp()) <= 1e-12);
        // The closed form does not hold for a coaxial profile.
        assert!(matches!(
            FowlerNordheim.coefficients(&profile),
            Err(ConductionError::PlanarOnlyOption { .. })
        ));
    }
    // The planar single-layer regime of `coefficients` is untouched.
    let planar = profile(&layers, -v);
    let closed = FowlerNordheim.coefficients(&planar).unwrap();
    assert_eq!(closed.a.source(), Source::Formula(FN_FORMULA));
    let j_closed = FowlerNordheim.current_density(&planar, &[], T).unwrap();
    assert!(
        (j_closed
            - closed.a.value()
                * closed.field
                * closed.field
                * (-closed.b.value() / closed.field).exp())
        .abs()
            <= 1e-12 * j_closed
    );

    // As the radius grows the radial path tends to the closed form, the
    // action to `B / F`, with a first-order difference of either sign.
    let mut previous: Option<(f64, f64)> = None;
    for k in 0..4 {
        let r = t * 20.0 * f64::from(1 << k);
        let inner = radial(&layers, r, -v);
        let outer = radial(&layers, r, v);
        let (j_inner, j_outer) = (
            FowlerNordheim.current_density(&inner, &[], T).unwrap(),
            FowlerNordheim.current_density(&outer, &[], T).unwrap(),
        );
        assert!(
            j_inner > j_closed && j_closed > j_outer,
            "{j_inner} {j_closed} {j_outer}"
        );
        let (e_inner, e_outer) = (j_inner / j_closed - 1.0, j_outer / j_closed - 1.0);
        let (c_inner, c_outer) = (
            FowlerNordheim.radial_coefficients(&inner).unwrap(),
            FowlerNordheim.radial_coefficients(&outer).unwrap(),
        );
        assert!(c_inner.field > closed.field && closed.field > c_outer.field);
        let planar_action = closed.b.value() / closed.field;
        assert!(c_inner.action < planar_action && planar_action < c_outer.action);
        if let Some((p_inner, p_outer)) = previous {
            // Fowler–Nordheim is exponentially sensitive to the local field, so
            // the second-order term is still a few percent at `L / r = 0.05`.
            assert!(
                rel(0.5 * p_inner, e_inner) <= 0.15,
                "inner: {p_inner} -> {e_inner}"
            );
            assert!(
                rel(0.5 * p_outer, e_outer) <= 0.15,
                "outer: {p_outer} -> {e_outer}"
            );
        }
        previous = Some((e_inner, e_outer));
    }

    // The planar closed form still requires one layer.
    let planar_multi = profile(&asymmetric(), -v);
    assert!(matches!(
        FowlerNordheim.current_density(&planar_multi, &[], T),
        Err(ConductionError::OutsideRegime { .. })
    ));
    let trapezoid = radial(&layers, r, -2.0);
    assert!(matches!(
        FowlerNordheim.current_density(&trapezoid, &[], T),
        Err(ConductionError::OutsideRegime { .. })
    ));
    assert_eq!(
        FowlerNordheim.current_density(&radial(&layers, r, 0.0), &[], T),
        Ok(0.0)
    );
    assert!(matches!(
        FowlerNordheim.radial_coefficients(&planar),
        Err(ConductionError::OutsideRegime { .. })
    ));
}

#[test]
fn radial_fowler_nordheim_crosses_shell_boundaries_at_both_polarities() {
    let r = 20e-9;
    let whole = single(4);
    let split = vec![single(2)[0]; 2];
    let fresh = none(&[]);
    let stack = |layers: &[ConductionLayer]| {
        StackIv::new(
            layers.to_vec(),
            lattice(2, 4),
            vec![Box::new(FowlerNordheim)],
            T,
            circuit(0.0, 0.0),
        )
        .unwrap()
        .with_geometry(coaxial(r))
    };
    let whole_stack = stack(&whole);
    let split_stack = stack(&split);
    for v in [-6.0, 6.0] {
        let current = whole_stack
            .solve(&fresh, Drive::Voltage(v))
            .unwrap()
            .i_total;
        let divided = split_stack
            .solve(&fresh, Drive::Voltage(v))
            .unwrap()
            .i_total;
        assert_eq!(current.signum(), v.signum());
        assert!(rel(divided, current) <= 1e-12);
    }
    // Both shells contribute forbidden distance at the cathode Fermi level.
    let mut layers = split;
    layers[1] = ConductionLayer::from_ev(
        Layer::new(2e-9, 5.0),
        2.5,
        Source::Assumed,
        0.3,
        Source::Assumed,
    )
    .unwrap();
    let stack = stack(&layers);
    for v in [-3.2, 3.2] {
        let sol = coaxial_solution(&layers, r, v);
        let profile = PotentialProfile::coaxial(&layers, &sol).unwrap();
        let c = FowlerNordheim.radial_coefficients(&profile).unwrap();
        let (shell, field, ef) = if v < 0.0 {
            (0, sol.shell_boundary_field[0].inner, -Q * v)
        } else {
            (1, sol.shell_boundary_field[1].outer, 0.0)
        };
        let mass = layers[shell].effective_mass().value();
        let barrier = layers[shell].affinity_offset().value();
        let a = frenkel::conduction::fowler_nordheim::prefactor_a(barrier, mass);
        let inner = graded_action(&layers, &sol, ef, 0.0, 2e-9);
        let outer = graded_action(&layers, &sol, ef, 2e-9, 4e-9);
        assert!(inner > 0.0 && outer > 0.0);
        assert_eq!(c.effective_mass, mass);
        assert!(rel(c.barrier, barrier) <= 1e-12);
        assert!(rel(c.field, field.abs()) <= 1e-12);
        assert!(rel(c.action, inner + outer) <= 1e-11);
        let expected = v.signum() * (4.0 * A0 * A0) * a * field.powi(2) * (-(inner + outer)).exp();
        assert!(
            rel(
                stack.solve(&fresh, Drive::Voltage(v)).unwrap().i_total,
                expected
            ) <= 1e-10
        );
    }
}

#[test]
fn tiny_radial_bias_preserves_the_cathode_and_electric_field() {
    let layers = single(4);
    let r = 20e-9;
    let stack = StackIv::new(layers.clone(), lattice(2, 4), vec![], T, circuit(0.0, 0.0))
        .unwrap()
        .with_geometry(coaxial(r));
    for v in [-1e-16, 1e-16] {
        let sol = coaxial_solution(&layers, r, v);
        let profile = PotentialProfile::coaxial(&layers, &sol).unwrap();
        assert_eq!(profile.applied_voltage(), v);
        assert_eq!(
            profile.cathode_radius(),
            Some(if v < 0.0 { r } else { r + 4e-9 })
        );
        for z in [0.0, 2e-9, 4e-9] {
            assert!(
                rel(
                    profile.local_slope(z).unwrap() / Q,
                    sol.field_at_depth(z).unwrap()
                ) < 1e-14
            );
        }
        let injection = stack.injection(&none(&[]), v).unwrap();
        assert!(rel(injection.layer_field[0], sol.voltage_drop[0] / 4e-9) < 1e-14);
    }
}

#[test]
fn coaxial_profile_rejects_malformed_boundary_counts() {
    let layers = single(4);
    for count in [0, 1, 3] {
        let mut sol = coaxial_solution(&layers, 20e-9, 1.0);
        sol.boundary_potential.resize(count, 0.0);
        assert_eq!(
            PotentialProfile::coaxial(&layers, &sol),
            Err(ConductionError::BoundaryCountMismatch {
                expected: 2,
                actual: count
            })
        );
    }
}

#[test]
fn stack_carries_direct_and_fowler_nordheim_current_in_coaxial_geometry() {
    let layers = single(5);
    let lat = lattice(3, 5);
    let r = 20e-9;
    let (nx, ny, _) = lat.dims();
    let area = A0 * A0 * f64::from(nx * ny);
    let fresh = none(&[]);
    let build = |mechanisms: Vec<Box<dyn Conduction>>| {
        StackIv::new(layers.clone(), lat, mechanisms, T, circuit(0.0, 0.0))
            .unwrap()
            .with_geometry(coaxial(r))
    };
    // The signed-voltage stack entry point: the current of the intact
    // columns is the lattice area times the column density referred to the
    // cathode surface, with the sign of the stack voltage.
    let stack = build(vec![Box::new(dt())]);
    assert_eq!(stack.geometry(), coaxial(r));
    assert_eq!(
        stack.solve(&fresh, Drive::Voltage(0.0)).unwrap().i_total,
        0.0
    );
    for v in [-1.0, 1.0] {
        let point = stack.solve(&fresh, Drive::Voltage(v)).unwrap();
        let profile = radial(&layers, r, v);
        let j = dt().current_density(&profile, &[], T).unwrap();
        // The magnitude is the lattice area times the column density; the
        // sign is the stack voltage's.
        assert!(
            rel(point.i_columns.abs(), area * j) <= 1e-12,
            "v = {v}: {} vs {}",
            point.i_columns,
            area * j
        );
        assert_eq!(point.i_columns.signum(), v.signum());
        assert_eq!(point.i_total, point.i_columns);
        // `I/L = 2π r_cathode J`: the current per unit axial length of the
        // whole circumference through the reference surface.
        let per_length = TAU * profile.cathode_radius().unwrap() * j;
        assert!(
            (per_length - TAU * profile.cathode_radius().unwrap() / area * point.i_columns.abs())
                .abs()
                <= 1e-12 * per_length
        );
        let inj = stack.injection(&fresh, v).unwrap();
        assert_eq!(inj.cathode_at_far_end, v > 0.0);
        assert!(rel(inj.current_density, j) <= 1e-12);
        assert!(rel(inj.flux, j / Q) <= 1e-12);
        // The shell's field is reported as its mean over the radial path.
        let sol = coaxial_solution(&layers, r, v);
        assert!(rel(inj.layer_field[0], sol.voltage_drop[0] / 5e-9) <= 1e-12);
    }
    // The mirror shortcut is not taken: the inner electrode injects at `-V`
    // with the thinner barrier, so a symmetric layer is not symmetric here.
    let up = stack.solve(&fresh, Drive::Voltage(1.0)).unwrap().i_total;
    let down = stack.solve(&fresh, Drive::Voltage(-1.0)).unwrap().i_total;
    assert!(down.abs() > up && up > 0.0, "{down} vs {up}");

    // Fowler–Nordheim as a mechanism, in its triangular regime.
    let stack = build(vec![Box::new(FowlerNordheim)]);
    for v in [-6.0, 6.0] {
        let point = stack.solve(&fresh, Drive::Voltage(v)).unwrap();
        let profile = radial(&layers, r, v);
        let j = FowlerNordheim.current_density(&profile, &[], T).unwrap();
        assert!(rel(point.i_columns.abs(), area * j) <= 1e-12);
        assert_eq!(point.i_columns.signum(), v.signum());
    }
    // Below the triangular regime the mechanism refuses through the stack.
    assert!(matches!(
        stack.solve(&fresh, Drive::Voltage(-2.0)),
        Err(StackError::Conduction(
            ConductionError::OutsideRegime { .. }
        ))
    ));

    // Planar is the default, and saying so changes nothing bit for bit.
    let planar_stack =
        || StackIv::new(layers.clone(), lat, dt_only(), T, circuit(0.0, 0.0)).unwrap();
    let planar = planar_stack();
    assert_eq!(planar.geometry(), Geometry::Planar);
    let explicit = planar_stack().with_geometry(Geometry::Planar);
    for v in [-1.0, 0.5, 2.0] {
        let a = planar.solve(&fresh, Drive::Voltage(v)).unwrap();
        let b = explicit.solve(&fresh, Drive::Voltage(v)).unwrap();
        assert_eq!(a, b);
    }
    // With defects the defective columns are read in the same geometry.
    let stack = build(vec![Box::new(dt()), Box::new(tat_deep())]);
    let defect_state = StackState {
        defects: &[0, 4, 8],
        spot: None,
    };
    let stressed = stack
        .solve(&defect_state, Drive::Voltage(1.0))
        .unwrap()
        .i_total;
    let intact = stack.solve(&fresh, Drive::Voltage(1.0)).unwrap().i_total;
    assert!(stressed > intact);
}

#[test]
fn direct_mechanism_queries_check_geometry_before_evaluation() {
    struct PlanarOnly;

    impl Conduction for PlanarOnly {
        fn check_geometry(&self, geometry: Geometry) -> Result<(), ConductionError> {
            match geometry {
                Geometry::Planar => Ok(()),
                _ => Err(ConductionError::PlanarOnlyOption {
                    option: "test mechanism",
                }),
            }
        }

        fn current_density_checked(
            &self,
            _profile: &PotentialProfile,
            _defects: &[ColumnDefect],
            _temperature: f64,
        ) -> Result<f64, ConductionError> {
            Ok(1.0)
        }
    }

    let layers = single(4);
    let planar = profile(&layers, 1.0);
    let coaxial = radial(&layers, 20e-9, 1.0);
    let equilibrium = radial(&layers, 20e-9, 0.0);
    let mechanism: &dyn Conduction = &PlanarOnly;
    let contacts = SupplyContacts::default();
    let incompatible = Err(ConductionError::PlanarOnlyOption {
        option: "test mechanism",
    });
    for (profile, expected) in [
        (&planar, Ok(1.0)),
        (&coaxial, incompatible),
        (&equilibrium, incompatible),
    ] {
        assert_eq!(mechanism.current_density(profile, &[], T), expected);
        assert_eq!(
            mechanism.current_density_floored(profile, &[], T, Some(0.0)),
            expected
        );
        assert_eq!(
            mechanism.current_density_contacts(profile, &[], T, &contacts),
            expected
        );
        assert_eq!(
            mechanism.current_density_contacts_with_window(profile, &[], T, &contacts),
            expected.map(|current| (current, None))
        );
    }
}

#[test]
fn coaxial_stack_validates_radius_before_equilibrium_returns() {
    let film = single(4)[0]
        .with_valence_band_ev(3.0, Source::Assumed, 0.5, Source::Assumed)
        .unwrap();
    let fresh = none(&[]);
    let cases = [
        (
            p(20.0, "nm"),
            Err(StackError::Field(FieldError::WrongUnit(UnitMismatch {
                name: "r_inner",
                expected: "m",
                found: "nm",
            }))),
        ),
        (
            p(0.0, "m"),
            Err(StackError::Field(FieldError::InvalidInnerRadius(0.0))),
        ),
        (p(20e-9, "m"), Ok(())),
    ];
    for (radius, expected) in cases {
        let stack = stack(vec![film], lattice(2, 4), dt_only(), 0.0, 0.0)
            .with_holes(dt())
            .with_geometry(Geometry::coaxial_cylindrical(radius));
        for v in [0.0, 1.0] {
            assert_eq!(stack.solve(&fresh, Drive::Voltage(v)).map(drop), expected);
            assert_eq!(stack.at_stack_voltage(&fresh, v).map(drop), expected);
            assert_eq!(stack.hole_current_density(v).map(drop), expected);
            assert_eq!(stack.injection(&fresh, v).map(drop), expected);
            assert_eq!(
                stack.injection_by_group(&fresh, v, &[1]).map(drop),
                expected
            );
            assert_eq!(stack.mechanism_windows(v, &[1]).map(drop), expected);
        }
        let drive = Drive::Current {
            i_target: 0.0,
            v_max: 1.0,
        };
        assert_eq!(
            stack.solve(&fresh, drive).map(|point| point.i_total),
            expected.map(|()| 0.0),
        );
    }
}

#[test]
fn planar_only_options_are_refused_with_coaxial_geometry() {
    let layers = vec![single(5)[0]
        .with_valence_band_ev(3.0, Source::Assumed, 0.5, Source::Assumed)
        .unwrap()];
    let lat = lattice(3, 5);
    let fresh = none(&[]);
    let build = |mechanisms: Vec<Box<dyn Conduction>>| {
        StackIv::new(layers.clone(), lat, mechanisms, T, circuit(0.0, 0.0))
            .unwrap()
            .with_geometry(coaxial(20e-9))
            .with_holes(dt())
    };
    // Image-force lowering: the planar two-electrode image potential.
    let model = ImageForce::new(2.5).unwrap();
    let stack = build(dt_only()).with_image_force(model, 8);
    let image = Err(StackError::PlanarOnlyOption {
        option: "image-force lowering (StackIv::with_image_force)",
    });
    assert_eq!(
        stack.solve(&fresh, Drive::Voltage(1.0)).map(|p| p.i_total),
        image
    );
    assert_eq!(stack.at_stack_voltage(&fresh, 0.0).map(|p| p.v_c), image);
    assert!(matches!(
        stack.injection(&fresh, 1.0),
        Err(StackError::PlanarOnlyOption { .. })
    ));
    assert!(matches!(
        stack.mechanism_windows(1.0, &[1]),
        Err(StackError::PlanarOnlyOption { .. })
    ));
    assert!(matches!(
        stack.injection_by_group(&fresh, -1.0, &[1]),
        Err(StackError::PlanarOnlyOption { .. })
    ));
    for v in [0.0, 1.0] {
        assert_eq!(stack.hole_current_density(v), image);
    }
    // A semiconductor electrode: planar MIS electrostatics. Illustrative
    // silicon-like values, as in the unit tests of the stack.
    let si = SemiconductorElectrode::new(
        p(1.12 * Q, "J"),
        p(4.05 * Q, "J"),
        Doping::P,
        p(1e21, DENSITY_UNIT),
        p(11.7, "1"),
        p(1.0e16, DENSITY_UNIT),
    )
    .unwrap();
    let gate = p(si.work_function(T), "J");
    let stack = build(dt_only())
        .with_semiconductor(si, SemiconductorSide::AtFarEnd, gate, gate)
        .unwrap();
    assert!(matches!(
        stack.solve(&fresh, Drive::Voltage(1.0)),
        Err(StackError::PlanarOnlyOption {
            option: "semiconductor electrode (StackIv::with_semiconductor)"
        })
    ));
    for v in [0.0, 1.0] {
        assert!(matches!(
            stack.semiconductor_state(v),
            Err(StackError::PlanarOnlyOption { .. })
        ));
        assert!(matches!(
            stack.hole_current_density(v),
            Err(StackError::PlanarOnlyOption { .. })
        ));
    }
    // Poole–Frenkel: one uniform field per layer.
    let stack = build(vec![Box::new(pf())]);
    for v in [-1.0, 0.0, 1.0] {
        assert!(matches!(
            stack.solve(&fresh, Drive::Voltage(v)),
            Err(StackError::Conduction(
                ConductionError::PlanarOnlyOption { .. }
            ))
        ));
    }
    // The same options on the profile itself.
    let profile = radial(&layers, 20e-9, 1.0);
    assert!(matches!(
        profile.with_image_force(&model, 8),
        Err(ConductionError::PlanarOnlyOption { .. })
    ));
    assert!(matches!(
        model.try_barrier_heights(&profile),
        Err(ConductionError::PlanarOnlyOption { .. })
    ));
    // Nothing planar-only: electrode offsets and interface steps take the
    // built-in field from the same radial solve.
    let two = asymmetric();
    let steps = InterfaceSteps::from_ev(&[(0.2, Source::Assumed)]).unwrap();
    let sol = solve_coaxial_stack_uncharged(&[two[0].layer(), two[1].layer()], p(20e-9, "m"), 1.0)
        .unwrap();
    let boxed = GeometrySolution::CoaxialCylindrical(Box::new(sol));
    assert!(
        PotentialProfile::with_geometry(&two, &boxed, Some(&offsets(0.3, -0.2)), Some(&steps))
            .is_ok()
    );
    assert_eq!(
        PotentialProfile::with_geometry(
            &two,
            &boxed,
            None,
            Some(&InterfaceSteps::from_ev(&[]).unwrap())
        ),
        Err(ConductionError::InterfaceStepCount {
            interfaces: 1,
            steps: 0
        })
    );
    let message = StackError::PlanarOnlyOption {
        option: "image-force lowering (StackIv::with_image_force)",
    }
    .to_string();
    assert!(
        message.contains("planar") && message.contains("coaxial"),
        "{message}"
    );
}

#[test]
fn coaxial_profile_takes_electrode_offsets_and_the_hole_channel() {
    // Unequal electrodes add the built-in field of a second radial solve, so
    // the shell barriers at the two electrodes are the documented ones.
    let layers = asymmetric();
    let (r, v) = (20e-9, -1.5);
    let e = offsets(0.3, -0.2);
    let sol = coaxial_solution(&layers, r, v);
    let plain = PotentialProfile::coaxial(&layers, &sol).unwrap();
    let boxed = GeometrySolution::CoaxialCylindrical(Box::new(sol.clone()));
    assert_eq!(
        PotentialProfile::with_geometry(&layers, &boxed, Some(&offsets(0.0, 0.0)), None).unwrap(),
        plain
    );
    let with = PotentialProfile::with_geometry(&layers, &boxed, Some(&e), None).unwrap();
    let segs = with.segments();
    assert!(
        rel(
            segs[0].u_start + Q * v,
            layers[0].affinity_offset().value() + 0.3 * Q
        ) <= 1e-12
    );
    assert!(rel(segs[1].u_end, layers[1].affinity_offset().value() - 0.2 * Q) <= 1e-12);
    // The interior follows the one radial solve at `V − V_fb`.
    let geo: Vec<Layer> = layers.iter().map(ConductionLayer::layer).collect();
    let total = solve_coaxial_stack_uncharged(&geo, p(r, "m"), v - 0.5).unwrap();
    for k in 0..=200 {
        let z = with.thickness() * f64::from(k) / 200.0;
        let j = with.layer_index(z).unwrap();
        let want = layers[j].affinity_offset().value()
            - 0.2 * Q
            - Q * total.potential_at_depth(z).unwrap();
        assert!((with.value(z).unwrap() - want).abs() <= 1e-12 * Q);
        assert!(
            rel(
                with.local_slope(z).unwrap() / Q,
                total.field_at_depth(z).unwrap()
            ) <= 1e-12
        );
    }
    assert!(rel(with.applied_voltage(), v) <= 1e-15);

    // The hole channel of the stack is built in the same geometry: with
    // valence inputs equal to the conduction ones, the hole current at `-V`
    // is the electron current at `+V` (the hole problem is the electron
    // problem under the reversed voltage), and it is not the electron
    // current at the same voltage.
    let film = ConductionLayer::from_ev(
        Layer::new(4e-9, 3.9),
        3.0,
        Source::Assumed,
        0.5,
        Source::Assumed,
    )
    .unwrap()
    .with_valence_band_ev(3.0, Source::Assumed, 0.5, Source::Assumed)
    .unwrap();
    let stack = StackIv::new(vec![film], lattice(2, 4), Vec::new(), T, circuit(0.0, 0.0))
        .unwrap()
        .with_holes(dt())
        .with_geometry(coaxial(r));
    let j_hole_down = stack.hole_current_density(-1.0).unwrap();
    let j_hole_up = stack.hole_current_density(1.0).unwrap();
    let film = [film];
    let j_electron_up = dt()
        .current_density(&radial(&film, r, 1.0), &[], T)
        .unwrap();
    let j_electron_down = dt()
        .current_density(&radial(&film, r, -1.0), &[], T)
        .unwrap();
    assert!(rel(j_hole_down, -j_electron_up) <= 1e-12);
    assert!(rel(j_hole_up, j_electron_down) <= 1e-12);
    assert!(rel(j_hole_down.abs(), j_electron_down) > 1e-4);
    let inj = stack.injection(&none(&[]), -1.0).unwrap();
    assert!(rel(inj.hole_flux, j_electron_up / Q) <= 1e-12);
    assert_eq!(stack.hole_current_density(0.0), Ok(0.0));
}

#[test]
fn coaxial_injection_reports_built_in_shell_fields_at_equilibrium() {
    let r = 20e-9;
    let built_in_voltage = -0.5;
    let fresh = none(&[]);
    for layers in [single(4), asymmetric()] {
        let solution = coaxial_solution(&layers, r, built_in_voltage);
        let stack = stack(layers.clone(), lattice(2, 4), dt_only(), 0.0, 0.0)
            .with_electrodes(offsets(0.3, -0.2))
            .with_geometry(coaxial(r));
        let n = layers.len();
        let injection = stack.injection(&fresh, 0.0).unwrap();
        for (index, layer) in layers.iter().enumerate() {
            let expected = solution.voltage_drop[index] / layer.layer().thickness;
            assert!(rel(injection.layer_field[index], expected) <= 1e-12);
        }
        assert_eq!(injection.flux, 0.0);
        assert_eq!(injection.current_density, 0.0);
        assert_eq!(injection.hole_flux, 0.0);
        assert_eq!(injection.layer_energy, vec![0.0; n]);
        assert_eq!(injection.ballistic_energy, vec![0.0; n]);
        assert_eq!(injection.hole_layer_energy, vec![0.0; n]);

        let grouped = stack.injection_by_group(&fresh, 0.0, &[n]).unwrap();
        let thickness: f64 = layers.iter().map(|layer| layer.layer().thickness).sum();
        let expected = solution.voltage_drop.iter().sum::<f64>() / thickness;
        assert!(rel(grouped.field[0], expected) <= 1e-12);
        assert_eq!(grouped.flux, 0.0);
        assert_eq!(grouped.current_density, 0.0);
        assert_eq!(grouped.energy, vec![0.0]);

        let planar = stack.with_geometry(Geometry::Planar);
        assert_eq!(
            planar.injection(&fresh, 0.0).unwrap().layer_field,
            vec![0.0; n]
        );
    }
}

#[test]
fn coaxial_outputs_are_bit_identical_across_threads() {
    // A stack with defective columns in both tunnelling channels, and the
    // radial densities and actions on their own.
    let layers = single(3);
    let stack = StackIv::new(
        layers.clone(),
        lattice(4, 3),
        vec![Box::new(dt_coarse()), Box::new(tat_deep())],
        T,
        circuit(0.0, 0.0),
    )
    .unwrap()
    .with_geometry(coaxial(10e-9));
    let state = StackState {
        defects: &[0, 5, 9, 11],
        spot: None,
    };
    let out = assert_f64_bits_identical_across_threads(|| {
        let mut v: Vec<f64> = [-1.0, -0.5, 0.5, 1.0, 2.0]
            .iter()
            .map(|&x| stack.solve(&state, Drive::Voltage(x)).unwrap().i_total)
            .collect();
        let injection = stack.injection_by_group(&state, 1.0, &[1]).unwrap();
        v.extend([injection.flux, injection.field[0]]);
        for bias in [-1.0, 1.0] {
            let profile = radial(&layers, 10e-9, bias);
            let e_f = if bias > 0.0 { 0.0 } else { Q * bias.abs() };
            v.push(dt().wkb_exponent(&profile, e_f));
            v.push(dt().current_density(&profile, &[], T).unwrap());
        }
        let film = single(5);
        for bias in [-6.0, 6.0] {
            let profile = radial(&film, 10e-9, bias);
            let c = FowlerNordheim.radial_coefficients(&profile).unwrap();
            v.extend([
                c.field,
                c.action,
                FowlerNordheim.current_density(&profile, &[], T).unwrap(),
            ]);
        }
        v
    });
    assert_eq!(out.len(), 17);
    assert!(out.iter().all(|x| x.is_finite() && *x != 0.0), "{out:?}");
}

/// A voltage ceiling at which the coupled current overflows does not hide an
/// operating point below it: the clamp is solved as with a low ceiling. The
/// current at the ceiling itself is still an error.
#[test]
fn an_overflowing_ceiling_does_not_lose_a_reachable_clamp() {
    let lat = lattice(2, 2);
    let path = column_path(&lat, 1, 1);
    let spot = steep_coupled_model();
    let s = stack(single(2), lat, Vec::new(), 0.0, 0.0).with_spot_model(spot);
    let g = 1e-6;
    for sign in [1.0, -1.0] {
        let point = |v_max| {
            let drive = Drive::Current {
                i_target: sign * 1e-6,
                v_max,
            };
            StackCircuit::new(&s, &[], &path, drive).point(g).unwrap()
        };
        let (low, high) = (point(0.1), point(1.0));
        assert!((low.v_c - sign * 9.864_591_65e-3).abs() < 1e-10, "{low:?}");
        assert!(rel(high.v_c, low.v_c) < 1e-9, "{high:?} vs {low:?}");
        assert!(rel(high.i_total, sign * 1e-6) < 1e-9, "{high:?}");
    }
    assert_eq!(
        s.at_stack_voltage(&spot_state(&path, g), 1.0).unwrap_err(),
        StackError::Qpc(QpcError::NonFiniteResult)
    );
    // The same bracket behind a series resistance under a voltage drive.
    let series = stack(single(2), lat, Vec::new(), 1e6, 0.0).with_spot_model(spot);
    let solution = series
        .solve(&spot_state(&path, g), Drive::Voltage(1.0))
        .unwrap();
    assert!(rel(solution.v_c + 1e6 * solution.i_total, 1.0) < 1e-9);
}

/// A small positive residual in |I_tot| can overflow the series drop even
/// though the drop at the imposed current fits in f64.
#[test]
fn clamp_voltage_uses_the_imposed_current_at_the_limit_of_f64() {
    let lat = lattice(2, 2);
    let path = column_path(&lat, 1, 1);
    let state = spot_state(&path, 1e-6);
    let r_s = 8.988_465_674_311_57e307;
    let s = stack(single(2), lat, Vec::new(), r_s, 0.0).with_spot_model(steep_coupled_model());
    let overflow =
        stack(single(2), lat, Vec::new(), 1e308, 0.0).with_spot_model(steep_coupled_model());
    for i_target in [2.0, -2.0] {
        let drive = Drive::Current {
            i_target,
            v_max: 1.0,
        };
        let point = s.solve(&state, drive).unwrap();
        assert!(rel(point.i_total, i_target) < 1e-9);
        assert_eq!(point.i_total, point.i_spot);
        assert_eq!(point.v_terminal, point.v_c + r_s * i_target);
        assert!(point.v_terminal.is_finite());
        assert_eq!(
            overflow.solve(&state, drive),
            Err(StackError::InvalidVoltage(f64::INFINITY.copysign(i_target)))
        );
    }
}

#[test]
fn clamp_at_the_current_overflow_boundary_is_reachable_with_a_wider_ceiling() {
    let lat = lattice(2, 2);
    let path = column_path(&lat, 1, 1);
    let state = spot_state(&path, 1.607_811_778_388_101e-10);
    let stack = stack(single(2), lat, Vec::new(), 0.0, 0.0).with_spot_model(steep_coupled_model());
    for v_c in [-1.0, 1.0] {
        let target = stack.at_stack_voltage(&state, v_c).unwrap().i_total;
        assert!(target.abs() > 0.99 * f64::MAX);
        for v_max in [1.0, 1.4, 2.0, 3.4] {
            let p = stack
                .solve(
                    &state,
                    Drive::Current {
                        i_target: target,
                        v_max,
                    },
                )
                .unwrap();
            assert!(rel_to(p.v_c, v_c) <= RESIDUAL_TOLERANCE);
            assert!(rel_to(p.i_total, target) <= RESIDUAL_TOLERANCE);
            assert_eq!(p, stack.at_stack_voltage(&state, p.v_c).unwrap());
        }
    }
}

#[test]
fn read_out_at_the_terminal_voltage_overflow_boundary_recovers_a_finite_point() {
    let lat = lattice(2, 2);
    let path = column_path(&lat, 1, 1);
    let g = 1e-6;
    let state = spot_state(&path, g);
    let stack = coupled_stack(single(2), lat, Vec::new(), 1.0, 0.0);
    for sign in [-1.0, 1.0] {
        let expected = stack
            .at_stack_voltage(&state, sign * 1.797_685_594_419_665_7e308)
            .unwrap();
        assert_eq!(expected.v_terminal, sign * f64::MAX);
        let points = read_out(&stack, &[], &path, g, &[expected.v_terminal]).unwrap();
        let p = points[0];
        assert_eq!(p.v_terminal, expected.v_terminal);
        assert!(rel_to(p.i_total, expected.i_total) <= RESIDUAL_TOLERANCE);
        let terminal = p.v_c + p.i_total; // R_s = 1 ohm
        assert!(rel_to(terminal, expected.v_terminal) <= RESIDUAL_TOLERANCE);
    }
}

#[test]
fn a_voltage_drive_that_requires_an_overflowing_current_still_fails() {
    let lat = lattice(2, 2);
    // At the largest finite current the terminal voltage is only about MAX / 2.
    let stack = stack(single(2), lat, Vec::new(), f64::MIN_POSITIVE, 2.0);
    for v in [-f64::MAX, f64::MAX] {
        assert_eq!(
            stack.solve(&none(&[]), Drive::Voltage(v)),
            Err(StackError::NonFiniteCurrent)
        );
    }
}

#[test]
fn direct_stack_bias_distinguishes_current_from_an_overflowing_series_drop() {
    let lat = lattice(2, 2);
    let path = column_path(&lat, 1, 1);
    let state = spot_state(&path, 1e-12);
    let stack =
        stack(single(2), lat, Vec::new(), 355.0, 0.0).with_spot_model(steep_coupled_model());
    for v_c in [-1.0, 1.0] {
        let p = stack.at_stack_voltage(&state, v_c).unwrap();
        assert_eq!(p.v_terminal, f64::INFINITY.copysign(v_c));
        assert!(p.i_total.is_finite());
        assert_eq!(
            stack.read_resistance(&state, v_c).unwrap(),
            (v_c / p.i_total).abs()
        );
    }
}

#[test]
fn clamp_at_the_terminal_voltage_limit_respects_the_imposed_series_drop() {
    let stack = stack(single(2), lattice(2, 2), Vec::new(), 1.0, 1.0);
    let state = none(&[]);
    // With a 1 S shunt and 1 ohm in series, V_terminal = 2 * I_target.
    let largest = f64::MAX / 2.0;
    for sign in [-1.0, 1.0] {
        let drive = |i| Drive::Current {
            i_target: sign * i,
            v_max: 0.65 * f64::MAX,
        };
        let p = stack.solve(&state, drive(largest)).unwrap();
        assert!(rel_to(p.i_total, sign * largest) <= RESIDUAL_TOLERANCE);
        assert!(rel_to(p.v_terminal, sign * f64::MAX) <= RESIDUAL_TOLERANCE);
        assert_eq!(
            stack.solve(&state, drive(largest.next_up())),
            Err(StackError::InvalidVoltage(sign * f64::INFINITY))
        );
    }
}
