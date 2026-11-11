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

/// The four stacks of Casperson 2004, Fig. 2.4 and its text (Ch. 2, p. 31-32
/// of the thesis): square 2.5 eV x 8 nm; three-layer 1.4 / 2.5 / 1.4 eV with
/// 7 / 5 / 7 nm; five-layer 1.0 / 1.6 / 2.5 / 1.6 / 1.0 eV with 4 nm each; and
/// a continuously graded triangular crest of 2.5 eV peak and 20 nm. The text
/// gives neither the tunnelling mass, the permittivity nor the face offset of
/// the graded crest, so those are assumed (`mass` in m0, `eps`, `face_ev`).
fn casperson_stacks(
    mass: f64,
    eps: f64,
    face_ev: f64,
) -> [(&'static str, Vec<ConductionLayer>); 4] {
    let step = |phis: &[f64], ts: &[f64]| -> Vec<ConductionLayer> {
        phis.iter()
            .zip(ts)
            .map(|(&p, &t)| uniform(t * 1e-9, eps, p, mass))
            .collect()
    };
    let half = |a: f64, b: f64| {
        graded(
            10e-9,
            Grading::linear(a, b),
            Grading::uniform(mass),
            Grading::uniform(eps),
            40,
        )
    };
    let mut triangle = half(face_ev, 2.5);
    triangle.extend(half(2.5, face_ev));
    [
        ("square", step(&[2.5], &[8.0])),
        ("three-layer", step(&[1.4, 2.5, 1.4], &[7.0, 5.0, 7.0])),
        (
            "five-layer",
            step(&[1.0, 1.6, 2.5, 1.6, 1.0], &[4.0, 4.0, 4.0, 4.0, 4.0]),
        ),
        ("graded triangle", triangle),
    ]
}

/// What the rebuild of Casperson's Fig. 2.4 stacks gives, as a regression pin
/// (not a reproduction): at 4 V the graded triangle carries the most current
/// and the square barrier is above the three-layer one. The thesis text says
/// the square barrier is about 1e11 times lower than the graded one and that
/// the three- and five-layer stacks approximate it; this model gives a gap of
/// about 5 decades and a three-layer stack far below the graded one. The
/// digitised figure (`FIG_2_4`, table in `docs/reports/m4-graded-barriers.md`,
/// "Comparison with the digitised figure") gives 9.4 decades at 4 V and the
/// layered stacks 2.4 (five-layer) and 3.0 (three-layer) decades below graded.
#[test]
fn casperson_rebuild_pins_the_negative_result() {
    let s = casperson_stacks(0.3, 10.0, 0.0);
    let d: Vec<f64> = s.iter().map(|(_, l)| j(l, 4.0).log10()).collect();
    assert!(d[3] > d[0] && d[3] > d[1] && d[3] > d[2], "decades {d:?}");
    assert!(d[0] > d[1], "square above three-layer: {d:?}");
    let gap = d[3] - d[0];
    assert!((3.0..8.0).contains(&gap), "graded - square = {gap} decades");
    assert!(
        d[3] - d[1] > 8.0,
        "graded - three-layer = {} decades",
        d[3] - d[1]
    );
}

/// Prints the Fig. 2.4 rebuild of `docs/reports/m4-graded-barriers.md`.
#[test]
#[ignore = "prints the Fig. 2.4 rebuild numbers of docs/reports/m4-graded-barriers.md"]
fn print_casperson_rebuild() {
    for (mass, eps, face) in [
        (0.3, 10.0, 0.0),
        (0.3, 10.0, 1.0),
        (0.5, 10.0, 0.0),
        (0.3, 5.0, 0.0),
    ] {
        println!("-- mass {mass} m0, eps_r {eps}, graded face offset {face} eV");
        for (name, s) in casperson_stacks(mass, eps, face) {
            let js: Vec<f64> = [1.0, 2.0, 3.0, 4.0].iter().map(|&v| j(&s, v)).collect();
            println!(
                "{name}: J(1,2,3,4V)={:.2e},{:.2e},{:.2e},{:.2e} log10 J(4V)={:.2}",
                js[0],
                js[1],
                js[2],
                js[3],
                js[3].log10()
            );
        }
    }
}

/// `dt()` with a different electrode Fermi energy (eV), the transport-model
/// parameter the Casperson report names as untested (#458).
fn dt_with_fermi(ef_ev: f64) -> DirectTunnelling {
    DirectTunnelling::new(
        Parameter::new(ef_ev * Q, "J", Source::Assumed, None),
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

/// Sweeps electrode Fermi energy, mass and face offset for the Fig. 2.4
/// rebuild and prints log10 J(4 V) per stack and the square-to-graded gap in
/// decades (the sourced target is about 11, thesis p. 32). Nothing is tuned:
/// every combination is printed.
#[test]
#[ignore = "prints the transport-model sweep of docs/reports/m4-graded-barriers.md"]
fn print_casperson_transport_sweep() {
    for ef in [0.5, 5.0, 10.0] {
        for mass in [0.2, 0.3, 0.5, 0.7, 1.0] {
            for face in [0.0, 1.0] {
                let model = dt_with_fermi(ef);
                let d: Vec<f64> = casperson_stacks(mass, 10.0, face)
                    .iter()
                    .map(|(_, l)| {
                        model
                            .current_density(&profile(l, 4.0), &[], T)
                            .unwrap()
                            .log10()
                    })
                    .collect();
                println!(
                    "EF {ef} eV, m {mass}, face {face} eV: log10 J(4V) sq {:.2} 3L {:.2} 5L {:.2} gr {:.2} | gap gr-sq {:.2}",
                    d[0], d[1], d[2], d[3], d[3] - d[0]
                );
            }
        }
    }
}

/// Voltages (V) at which Fig. 2.4 of Casperson 2004 (thesis p. 32) was
/// digitised (#477).
const FIG_V: [f64; 12] = [0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 4.5, 5.0, 6.0, 8.0];

/// log10 of J in A/cm^2 read from Casperson 2004, Fig. 2.4 (thesis p. 32),
/// columns in the order of `casperson_stacks`: square, three-layer,
/// five-layer, graded triangle. Digitised from the printed raster against the
/// printed axis ticks; about 0.4 decade on a value. Imprecise readings: graded
/// at 2.0 V (hidden under the five-layer stroke, 0.5 either way), three-layer
/// at 4.5 V (on a vertical drop, 1.5 to 3.5), and the graded values at and
/// above 4.5 V (saturated). Comparison target only, never calibration data
/// (`docs/data-provenance.md`).
const FIG_2_4: [[f64; 4]; 12] = [
    [-29.8, -26.2, -25.3, -27.1],
    [-23.1, -19.7, -18.7, -20.5],
    [-20.7, -15.1, -13.8, -14.5],
    [-17.5, -11.7, -10.5, -10.5],
    [-13.3, -8.3, -6.8, -6.3],
    [-9.4, -4.5, -3.4, -2.6],
    [-6.6, -1.0, 0.5, 1.1],
    [-4.6, 1.8, 2.4, 4.8],
    [-3.3, 2.3, 5.4, 6.1],
    [-2.3, 2.9, 5.4, 6.1],
    [-0.6, 3.6, 5.4, 6.1],
    [1.1, 4.4, 5.7, 6.1],
];

/// log10 J in A/cm^2 of one rebuilt stack at one voltage (the model returns
/// A/m^2, which is 4 decades higher).
fn log_j_cm2(model: &DirectTunnelling, layers: &[ConductionLayer], v: f64) -> f64 {
    model
        .current_density(&profile(layers, v), &[], T)
        .unwrap()
        .log10()
        - 4.0
}

/// Root-mean-square of `x`.
fn rms(x: &[f64]) -> f64 {
    (x.iter().map(|d| d * d).sum::<f64>() / x.len() as f64).sqrt()
}

/// Prints the rebuild against the digitised Fig. 2.4 at the twelve voltages,
/// with the difference (model minus figure) in decades per point (#477).
#[test]
#[ignore = "prints the Fig. 2.4 point-by-point table of docs/reports/m4-graded-barriers.md"]
fn print_casperson_figure_comparison() {
    let model = dt();
    let stacks = casperson_stacks(0.3, 10.0, 0.0);
    println!("log10 J in A/cm^2, 0.3 m0, eps_r 10, 0 eV faces: model | figure | diff");
    for (i, &v) in FIG_V.iter().enumerate() {
        let mut row = format!("{v:.1} V");
        for (k, (_, l)) in stacks.iter().enumerate() {
            let m = log_j_cm2(&model, l, v);
            row += &format!(
                " | {m:.1} | {:.1} | {:+.1}",
                FIG_2_4[i][k],
                m - FIG_2_4[i][k]
            );
        }
        println!("{row}");
    }
}

/// The #458 sweep scored against every digitised point (#477). Prints, per
/// combination, the RMS difference in decades over 1 to 4 V per stack and over
/// all twelve voltages in total. Nothing is adopted as a calibration.
#[test]
#[ignore = "prints the scored transport-model sweep of docs/reports/m4-graded-barriers.md"]
fn print_casperson_figure_sweep() {
    for ef in [0.5, 5.0, 10.0] {
        let model = dt_with_fermi(ef);
        for mass in [0.2, 0.3, 0.5, 0.7, 1.0] {
            for face in [0.0, 1.0] {
                let stacks = casperson_stacks(mass, 10.0, face);
                let mut mid = [0.0; 4];
                let mut all: Vec<f64> = Vec::new();
                for (k, (_, l)) in stacks.iter().enumerate() {
                    let mut d_mid = Vec::new();
                    for (i, &v) in FIG_V.iter().enumerate() {
                        let d = log_j_cm2(&model, l, v) - FIG_2_4[i][k];
                        all.push(d);
                        if (1.0..=4.0).contains(&v) {
                            d_mid.push(d);
                        }
                    }
                    mid[k] = rms(&d_mid);
                }
                println!(
                    "EF {ef} eV, m {mass}, face {face} eV: rms 1-4 V sq {:.1} 3L {:.1} 5L {:.1} gr {:.1} | rms all {:.1}",
                    mid[0], mid[1], mid[2], mid[3], rms(&all)
                );
            }
        }
    }
}
