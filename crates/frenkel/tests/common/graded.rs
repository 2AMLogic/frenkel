//! Graded-barrier comparison fixtures shared with the well survey (#936).
//! Inputs and sources in `docs/reports/m4-graded-barriers.md`.

use frenkel::conduction::{ConductionLayer, GradedLayer, Grading};
use frenkel::fields::Layer;
use frenkel::parameter::Source;

pub fn uniform(t: f64, eps: f64, phi_ev: f64, m: f64) -> ConductionLayer {
    ConductionLayer::from_ev(
        Layer::new(t, eps),
        phi_ev,
        Source::Assumed,
        m,
        Source::Assumed,
    )
    .unwrap()
}

pub fn graded(t: f64, phi: Grading, m: Grading, eps: Grading, n: usize) -> Vec<ConductionLayer> {
    GradedLayer::new(t, phi, m, eps, n, Source::Assumed)
        .unwrap()
        .expand()
        .unwrap()
}

/// The four stacks of the Fig. 2.4 comparison, all 8 nm with the same
/// peak barrier height of 2.5 eV and lower electrode-side barriers.
pub fn four_stacks() -> [(&'static str, Vec<ConductionLayer>); 4] {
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

/// The four stacks of Casperson 2004, Fig. 2.4 and its text (Ch. 2, p. 31-32
/// of the thesis): square 2.5 eV x 8 nm; three-layer 1.4 / 2.5 / 1.4 eV with
/// 7 / 5 / 7 nm; five-layer 1.0 / 1.6 / 2.5 / 1.6 / 1.0 eV with 4 nm each; and
/// a continuously graded triangular crest of 2.5 eV peak and 20 nm. The text
/// gives neither the tunnelling mass, the permittivity nor the face offset of
/// the graded crest, so those are assumed (`mass` in m0, `eps`, `face_ev`).
pub fn casperson_stacks(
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

/// Voltages (V) at which Fig. 2.4 of Casperson 2004 (thesis p. 32) was
/// digitised (#477).
pub const FIG_V: [f64; 12] = [0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 4.5, 5.0, 6.0, 8.0];
