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

use common::{lattice, p, rel};
use frenkel::conduction::qpc::{
    BranchThreshold, QpcError, QuantumPointContact, SpotBranch, CONDUCTANCE_QUANTUM,
};
use frenkel::conduction::stack::{
    cell_column_defect, Drive, EnergyLoss, IvPoint, SeriesCircuit, Spot, SpotModel, StackError,
    StackIv, StackState,
};
use frenkel::conduction::{
    ColumnDefect, Conduction, ConductionError, ConductionLayer, DirectTunnelling, DtQuadrature,
    ElectrodeOffsets, Lowering, PooleFrenkel, PotentialProfile, TrapAssistedTunnelling,
};
use frenkel::constants::{ELECTRON_MASS, ELEMENTARY_CHARGE};
use frenkel::fields::{solve_stack_uncharged, Layer};
use frenkel::lattice::{Lattice, NeighbourRule};
use frenkel::parameter::{Parameter, Source};
use frenkel::percolation::{run_sample, DefectOrder};
use frenkel::stats::summary::mean_and_standard_error;
use frenkel::testing::assert_f64_bits_identical_across_threads;
use rayon::prelude::*;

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

fn profile(layers: &[ConductionLayer], v: f64) -> PotentialProfile {
    let geo: Vec<Layer> = layers.iter().map(ConductionLayer::layer).collect();
    PotentialProfile::new(layers, &solve_stack_uncharged(&geo, v).unwrap()).unwrap()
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
        (0..SAMPLES)
            .into_par_iter()
            .map(|sample| {
                let order: Vec<u32> = DefectOrder::new(2026, sample, lat.cell_count())
                    .take(4 * K)
                    .collect();
                [K, 2 * K, 4 * K]
                    .map(|k| volt(&s, &none(&order[..k]), V).i_total - base)
                    .to_vec()
            })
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
