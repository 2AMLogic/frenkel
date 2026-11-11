//! Graded layers in the tunnelling profile (#445, design note
//! `docs/design/m4-conduction.md` section 13).
//!
//! Every barrier, mass, permittivity, thickness and electrode value here is
//! illustrative (`Source::Assumed`), not material data
//! (`docs/data-provenance.md`). Reference values are closed forms or the
//! uniform-layer result of the same code, never simulator output.

mod common;

use common::rel;
use frenkel::conduction::silc::TrapAssistedTunnelling;
use frenkel::conduction::{
    ColumnDefect, Conduction, ConductionLayer, DirectTunnelling, DtQuadrature, GradedLayer,
    Grading, PotentialProfile,
};
use frenkel::constants::{ELECTRON_MASS, ELEMENTARY_CHARGE};
use frenkel::fields::{solve_stack_uncharged, Layer, EPS0};
use frenkel::parameter::{Parameter, Source};

const Q: f64 = ELEMENTARY_CHARGE.value();
const M0: f64 = ELECTRON_MASS.value();
const T: f64 = 300.0;

fn dt() -> DirectTunnelling {
    DirectTunnelling::new(
        Parameter::new(5.0 * Q, "J", Source::Assumed, None),
        Parameter::new(M0, "kg", Source::Assumed, None),
    )
    .unwrap()
    .with_quadrature(DtQuadrature {
        energy_order: 6,
        space_order: 8,
        panel_width: 0.1 * Q,
        window_kt: 40.0,
    })
    .unwrap()
}

fn profile(layers: &[ConductionLayer], v: f64) -> PotentialProfile {
    let geo: Vec<Layer> = layers.iter().map(ConductionLayer::layer).collect();
    let sol = solve_stack_uncharged(&geo, v).unwrap();
    PotentialProfile::new(layers, &sol).unwrap()
}

fn uniform(t: f64, eps: f64, phi_ev: f64, m: f64) -> ConductionLayer {
    ConductionLayer::from_ev(
        Layer::new(t, eps),
        phi_ev,
        Source::Assumed,
        m,
        Source::Assumed,
    )
    .unwrap()
}

fn graded(t: f64, phi: Grading, m: Grading, eps: Grading, n: usize) -> Vec<ConductionLayer> {
    GradedLayer::new(t, phi, m, eps, n, Source::Assumed)
        .unwrap()
        .expand()
        .unwrap()
}

fn j(layers: &[ConductionLayer], v: f64) -> f64 {
    dt().current_density(&profile(layers, v), &[], T).unwrap()
}

#[test]
fn zero_gradient_equals_uniform_layer() {
    let one = [uniform(3e-9, 5.0, 2.0, 0.4)];
    let g = graded(
        3e-9,
        Grading::uniform(2.0),
        Grading::uniform(0.4),
        Grading::uniform(5.0),
        7,
    );
    assert_eq!(g.len(), 7);
    for v in [0.5, 1.5, 3.0] {
        let (a, b) = (j(&one, v), j(&g, v));
        assert!(rel(a, b) < 1e-6, "V={v}: uniform {a} graded {b}");
    }
}

#[test]
fn field_integrates_to_voltage_and_d_is_constant() {
    // Permittivity varying by a factor 10, parabolic with a reversing gradient.
    let g = graded(
        4e-9,
        Grading::uniform(2.0),
        Grading::uniform(0.4),
        Grading {
            start: 2.0,
            end: 4.0,
            bow: 18.0,
        },
        40,
    );
    let geo: Vec<Layer> = g.iter().map(ConductionLayer::layer).collect();
    let v = 2.5;
    let sol = solve_stack_uncharged(&geo, v).unwrap();
    let drop: f64 = sol
        .field
        .iter()
        .zip(&geo)
        .map(|(e, l)| e * l.thickness)
        .sum();
    assert!(rel(drop, v) < 1e-12, "sum E dz = {drop}");
    let d0 = EPS0 * geo[0].eps_r * sol.field[0];
    for (e, l) in sol.field.iter().zip(&geo) {
        assert!(rel(EPS0 * l.eps_r * e, d0) < 1e-12);
    }
    let (lo, hi) = geo.iter().fold((f64::MAX, 0.0_f64), |(a, b), l| {
        (a.min(l.eps_r), b.max(l.eps_r))
    });
    assert!(hi / lo > 5.0, "permittivity spread {}", hi / lo);
}

#[test]
fn sub_piece_count_converges() {
    let crest = |n| {
        graded(
            4e-9,
            Grading::parabolic(1.0, 1.5),
            Grading::uniform(0.4),
            Grading::uniform(8.0),
            n,
        )
    };
    let ln: Vec<f64> = [8, 16, 32, 64, 128]
        .iter()
        .map(|&n| j(&crest(n), 3.0).ln())
        .collect();
    let d: Vec<f64> = ln.windows(2).map(|w| (w[1] - w[0]).abs()).collect();
    assert!(d[3] < d[0] && d[3] < d[1], "differences {d:?}");
    assert!(d[3] < 0.05, "ln J still moving by {} at 64 -> 128", d[3]);
}

#[test]
fn invalid_gradings_are_refused() {
    let u = Grading::uniform(1.0);
    assert!(GradedLayer::new(1e-9, u, u, u, 0, Source::Assumed).is_err());
    assert!(GradedLayer::new(0.0, u, u, u, 4, Source::Assumed).is_err());
    let neg = GradedLayer::new(
        1e-9,
        u,
        u,
        Grading::parabolic(1.0, -2.0),
        8,
        Source::Assumed,
    )
    .unwrap();
    assert!(neg.expand().is_err());
}

/// The four stacks of the Fig. 2.4 comparison, all 8 nm with the same
/// peak barrier height of 2.5 eV and lower electrode-side barriers.
fn four_stacks() -> [(&'static str, Vec<ConductionLayer>); 4] {
    let t = 8e-9;
    let (eps, m) = (10.0, 0.3);
    let step = |phis: &[f64]| -> Vec<ConductionLayer> {
        phis.iter()
            .map(|&p| uniform(t / phis.len() as f64, eps, p, m))
            .collect()
    };
    [
        ("square", step(&[2.5])),
        ("three-layer", step(&[0.5, 2.5, 0.5])),
        ("five-layer", step(&[0.3, 1.4, 2.5, 1.4, 0.3])),
        (
            "graded crest",
            graded(
                t,
                Grading::parabolic(0.3, 2.2),
                Grading::uniform(m),
                Grading::uniform(eps),
                60,
            ),
        ),
    ]
}

/// Among the crested stacks the steepening grows with the number of steps and
/// is largest for the graded crest. The square barrier is NOT the shallowest
/// here (it is the steepest, because its J at 2 V is the smallest); see
/// `docs/reports/m4-graded-barriers.md`. This test pins what holds.
#[test]
fn crested_barriers_steepen_in_order() {
    let r: Vec<f64> = four_stacks()
        .iter()
        .map(|(_, s)| (j(s, 4.0) / j(s, 2.0)).log10())
        .collect();
    assert!(r[1] < r[2] && r[2] < r[3], "ratios (decades) {r:?}");
}

/// Prints the report tables: `cargo test -p frenkel --test conduction_graded
/// -- --ignored --nocapture`.
#[test]
#[ignore = "prints the numbers of docs/reports/m4-graded-barriers.md"]
fn print_report() {
    let tat = TrapAssistedTunnelling::new(
        Parameter::new(1.0 * Q, "J", Source::Assumed, None),
        Parameter::new(1e13, "1/s", Source::Assumed, None),
        Parameter::new(1e-9, "m", Source::Assumed, None),
    )
    .unwrap();
    for (name, s) in four_stacks() {
        let volts = [2.0, 3.0, 4.0];
        let ideal: Vec<f64> = volts.iter().map(|&v| j(&s, v)).collect();
        let l: f64 = s.iter().map(|c| c.layer().thickness).sum();
        let trap: Vec<f64> = volts
            .iter()
            .map(|&v| {
                tat.current_density(&profile(&s, v), &[ColumnDefect::new(l / 2.0)], T)
                    .unwrap()
            })
            .collect();
        println!(
            "{name}: J(2,3,4V)={:.3e},{:.3e},{:.3e} ratio_ideal=1e{:.2} | trap={:.3e},{:.3e},{:.3e} ratio_trap=1e{:.2}",
            ideal[0],
            ideal[1],
            ideal[2],
            (ideal[2] / ideal[0]).log10(),
            trap[0],
            trap[1],
            trap[2],
            (trap[2] / trap[0]).log10()
        );
    }
}
