//! Read-bias resistance of the M4 stack for intact, stressed and broken-down
//! films (#360; `docs/validation/conduction-leakage.md`).
//!
//! No measured reference curve is used: none could be fetched (listed on
//! #289). Every barrier, mass, trap depth and spot parameter is illustrative
//! (`Source::Assumed`), so the numbers below are model output, not a
//! calibration. The tests check what holds regardless of those values: the
//! resistance is finite for an intact film, falls with the defect count, and
//! the broken-down film sits below the stressed one; and the ensemble is
//! bit-identical across thread counts.

mod common;

use common::{lattice, p};
use frenkel::conduction::qpc::{BranchThreshold, QuantumPointContact};
use frenkel::conduction::stack::{SeriesCircuit, Spot, SpotModel, StackIv, StackState};
use frenkel::conduction::{
    Conduction, ConductionLayer, DirectTunnelling, DtQuadrature, Lowering, PooleFrenkel,
    TrapAssistedTunnelling,
};
use frenkel::constants::{ELECTRON_MASS, ELEMENTARY_CHARGE};
use frenkel::fields::Layer;
use frenkel::lattice::NeighbourRule;
use frenkel::parameter::Source;
use frenkel::percolation::{run_sample, DefectOrder};
use frenkel::testing::assert_f64_bits_identical_across_threads;
use rayon::prelude::*;

const Q: f64 = ELEMENTARY_CHARGE.value();
const M0: f64 = ELECTRON_MASS.value();
const A0: f64 = 1e-9;
const SAMPLES: u32 = 32;
/// Read bias, V: well below the barrier, in the direct-tunnelling range.
const V_READ: f64 = 0.5;

fn layers() -> Vec<ConductionLayer> {
    vec![ConductionLayer::from_ev(
        Layer::new(3.0 * A0, 3.9),
        3.0,
        Source::Assumed,
        0.5,
        Source::Assumed,
    )
    .unwrap()]
}

fn mechanisms() -> Vec<Box<dyn Conduction>> {
    let dt = DirectTunnelling::new(p(5.0 * Q, "J"), p(M0, "kg"))
        .unwrap()
        .with_quadrature(DtQuadrature {
            energy_order: 4,
            space_order: 8,
            panel_width: 0.2 * Q,
            window_kt: 40.0,
        })
        .unwrap();
    let pf = PooleFrenkel::new(
        p(1.5 * Q, "J"),
        p(4.0, "1"),
        p(1e20, "1/(V m s)"),
        Lowering::CoulombCentre,
    )
    .unwrap();
    // Traps 2.5 eV deep: inside the bias window, so a defect conducts.
    let tat = TrapAssistedTunnelling::new(p(2.5 * Q, "J"), p(1e13, "1/s"), p(A0, "m")).unwrap();
    vec![Box::new(dt), Box::new(pf), Box::new(tat)]
}

fn stack(lateral: u32) -> StackIv {
    let qpc = QuantumPointContact::new(p(1.0, "1"), p(0.1 * Q, "J"), p(20.0 / Q, "1/J")).unwrap();
    StackIv::new(
        layers(),
        lattice(lateral, 3),
        mechanisms(),
        300.0,
        SeriesCircuit::new(p(0.0, "ohm"), p(0.0, "S")).unwrap(),
    )
    .unwrap()
    .with_spot_model(SpotModel::new(
        qpc,
        BranchThreshold::new(p(1.0, "1")).unwrap(),
    ))
}

/// Per sample: `[R_stressed, R_broken]` at `V_READ`. Stressed is the film
/// with `k_b / 2` defects of the draw (no spot); broken is the film at its
/// first spanning path, with the spot at the QPC zero-bias conductance.
fn ensemble(s: &StackIv) -> Vec<f64> {
    let lat = *s.lattice();
    let g_spot = QuantumPointContact::new(p(1.0, "1"), p(0.1 * Q, "J"), p(20.0 / Q, "1/J"))
        .unwrap()
        .zero_bias_conductance();
    (0..SAMPLES)
        .into_par_iter()
        .flat_map(|sample| {
            let bd = run_sample(&lat, NeighbourRule::Face, 360, sample);
            let order: Vec<u32> = DefectOrder::new(360, sample, lat.cell_count())
                .take(bd.defects as usize)
                .collect();
            let half = &order[..order.len() / 2];
            let stressed = s
                .read_resistance(
                    &StackState {
                        defects: half,
                        spot: None,
                    },
                    V_READ,
                )
                .unwrap();
            let broken = s
                .read_resistance(
                    &StackState {
                        defects: &order,
                        spot: Some(Spot {
                            path: &bd.path,
                            g_spot,
                        }),
                    },
                    V_READ,
                )
                .unwrap();
            [stressed, broken]
        })
        .collect()
}

fn quantile(sorted: &[f64], q: f64) -> f64 {
    sorted[((sorted.len() - 1) as f64 * q).round() as usize]
}

#[test]
fn intact_is_finite_and_stressed_and_broken_fall_in_order() {
    let s = stack(4);
    let intact = s
        .read_resistance(
            &StackState {
                defects: &[],
                spot: None,
            },
            V_READ,
        )
        .unwrap();
    assert!(intact.is_finite() && intact > 0.0, "{intact}");
    // Both bias signs are finite (edge case of the issue).
    let neg = s
        .read_resistance(
            &StackState {
                defects: &[],
                spot: None,
            },
            -V_READ,
        )
        .unwrap();
    assert!(neg.is_finite() && neg > 0.0);

    let flat = assert_f64_bits_identical_across_threads(|| ensemble(&s));
    let mut st: Vec<f64> = flat.iter().step_by(2).copied().collect();
    let mut br: Vec<f64> = flat.iter().skip(1).step_by(2).copied().collect();
    st.sort_by(f64::total_cmp);
    br.sort_by(f64::total_cmp);
    let row = |name: &str, v: &[f64]| {
        eprintln!(
            "| {name} | {:.3e} | {:.3e} | {:.3e} |",
            quantile(v, 0.1),
            quantile(v, 0.5),
            quantile(v, 0.9)
        );
    };
    eprintln!("intact R_read = {intact:.3e} ohm at {V_READ} V");
    row("stressed", &st);
    row("broken-down", &br);
    assert!(quantile(&st, 0.9) < intact, "stress must lower R_read");
    assert!(
        quantile(&br, 0.9) < quantile(&st, 0.1),
        "a broken-down film sits below a stressed one"
    );
}

#[test]
fn read_resistance_rejects_a_zero_or_nonfinite_bias() {
    let s = stack(4);
    let st = StackState {
        defects: &[],
        spot: None,
    };
    assert!(s.read_resistance(&st, 0.0).is_err());
    assert!(s.read_resistance(&st, f64::NAN).is_err());
}
