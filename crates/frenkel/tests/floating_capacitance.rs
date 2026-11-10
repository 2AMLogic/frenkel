//! Floating-conductor report, capacitance closed forms and the resistive tie
//! (#354). Reference values are closed forms (parallel plates, coaxial
//! cylinders, the RC step), never simulator output.

mod common;

use common::{lattice, lattice_with};
use frenkel::fieldmap::conductors::{Conductor, Plane, ResistiveTie};
use frenkel::fieldmap::multi_electrode::{
    multi_electrode_map, Face, MultiElectrodeError, MultiElectrodeMap, MultiElectrodeSpec,
};
use frenkel::fields::EPS0;
use frenkel::lattice::Lattice;
use frenkel::testing::{assert_f64_bits_identical_across_threads, within_ref as close};

const A0: f64 = 1.0e-9;
const N: u32 = 4;

fn layer(l: &Lattice, z: u32) -> Vec<u32> {
    let (nx, ny, _) = l.dims();
    (0..ny)
        .flat_map(|y| (0..nx).map(move |x| (x, y)))
        .map(|(x, y)| l.index(x, y, z).unwrap())
        .collect()
}

/// Top plane at `v`, a floating plate filling layer 1 of four (eps 3.9, 1,
/// 7.5, 7.5), bottom plane at 0. Gaps: 1 nm above the plate, 2 nm below.
fn plate_map(charge: f64, v: f64) -> MultiElectrodeMap {
    let l = lattice(N, 4);
    let conductors = vec![
        Conductor::driven("top", v).with_plane(Plane::Top),
        Conductor::floating("plate", charge).with_cells(layer(&l, 1)),
        Conductor::driven("bottom", 0.0).with_plane(Plane::Bottom),
    ];
    multi_electrode_map(&MultiElectrodeSpec::new(
        l,
        vec![3.9, 1.0, 7.5, 7.5],
        conductors,
    ))
    .unwrap()
}

fn area() -> f64 {
    (f64::from(N) * A0).powi(2)
}

fn c_top() -> f64 {
    EPS0 * 3.9 * area() / A0
}

fn c_bot() -> f64 {
    EPS0 * 7.5 * area() / (2.0 * A0)
}

#[test]
fn parallel_plate_capacitance_is_symmetric_and_matches_eps_a_over_d() {
    // The problem is exactly 1-D (the plate fills its layer), so only solver
    // rounding and the 6.8e-10 offset between geode-fem's CODATA 2018 eps0
    // and `EPS0` remain: 1e-8.
    let map = plate_map(0.0, 1.0);
    let c = map.capacitance().unwrap();
    for i in 0..3 {
        for j in 0..3 {
            let scale = c[i][i].abs().max(c[j][j].abs());
            assert!((c[i][j] - c[j][i]).abs() <= 1e-9 * scale, "C[{i}][{j}]");
        }
        // No separate ground: every row sums to zero.
        let row: f64 = c[i].iter().sum();
        assert!(row.abs() <= 1e-9 * c[i][i].abs(), "row {i} sums to {row}");
    }
    assert!(
        close(-c[0][1], c_top(), 1e-8),
        "{} vs {}",
        -c[0][1],
        c_top()
    );
    assert!(
        close(-c[1][2], c_bot(), 1e-8),
        "{} vs {}",
        -c[1][2],
        c_bot()
    );
    assert!(c[0][2].abs() < 1e-9 * c_top());
}

/// Coaxial cylinders on a staircase lattice, axis along `z` (one layer of
/// height `a0`, natural ends so the field is exactly 2-D): the inner
/// cylinder is floating, the outer one driven. The radii are `3k` and `6k`
/// cells of size `A0 / k`; returns the relative error of `C_inner,outer`
/// against `2 pi eps0 eps_r L / ln(b / a)` with the area-equivalent radii of
/// the staircase.
fn coax_error(k: u32) -> f64 {
    let (ra, rb) = (3.0 * f64::from(k), 6.0 * f64::from(k));
    let n = 12 * k + 2;
    let a0 = A0 / f64::from(k);
    let l = lattice_with(a0, n, 1);
    let centre = f64::from(n) / 2.0;
    let (mut inner, mut outer) = (Vec::new(), Vec::new());
    let (mut n_in, mut n_gap) = (0.0, 0.0);
    for y in 0..n {
        for x in 0..n {
            let r = (f64::from(x) + 0.5 - centre).hypot(f64::from(y) + 0.5 - centre);
            let cell = l.index(x, y, 0).unwrap();
            if r < ra {
                inner.push(cell);
                n_in += 1.0;
            } else if r > rb {
                outer.push(cell);
            } else {
                n_gap += 1.0;
            }
        }
    }
    let eps_r = 3.9;
    let conductors = vec![
        Conductor::floating("inner", 0.0).with_cells(inner),
        Conductor::driven("outer", 1.0).with_cells(outer),
    ];
    let map = multi_electrode_map(&MultiElectrodeSpec::new(l, vec![eps_r], conductors)).unwrap();
    let c = map.capacitance().unwrap();
    let a_eff = a0 * (n_in / std::f64::consts::PI).sqrt();
    let b_eff = a0 * ((n_in + n_gap) / std::f64::consts::PI).sqrt();
    let want = 2.0 * std::f64::consts::PI * EPS0 * eps_r * a0 / (b_eff / a_eff).ln();
    let got = -c[0][1];
    let err = (got - want).abs() / want;
    println!("k = {k}: C = {got:e} F, closed form {want:e} F, error {err:.3e}");
    assert!(
        (c[0][1] - c[1][0]).abs() <= 1e-9 * c[0][0].abs(),
        "C not symmetric"
    );
    err
}

/// Measured on this staircase (radii 3k and 6k cells, area-equivalent radii
/// in the closed form): errors 0.229, 0.106, 0.0505 at k = 1, 2, 4, so the
/// staircase converges at first order (each doubling halves the error).
/// The tolerances are the measured values with a small margin, and the
/// limit is recorded in `docs/design/m3-fields.md`.
#[test]
fn coaxial_cylinder_capacitance_converges_to_the_closed_form() {
    let errs: Vec<f64> = [1, 2, 4].into_iter().map(coax_error).collect();
    assert!(
        errs[0] < 0.24 && errs[1] < 0.11 && errs[2] < 0.053,
        "{errs:?}"
    );
    for w in errs.windows(2) {
        let ratio = w[0] / w[1];
        assert!((1.9..2.3).contains(&ratio), "convergence ratio {ratio}");
    }
}

#[test]
fn the_report_gives_potential_capacitance_row_and_gap_peaks() {
    let v = 2.0;
    let map = plate_map(0.0, v);
    let reports = map.floating_reports();
    assert_eq!(reports.len(), 1);
    let r = &reports[0];
    assert_eq!((r.conductor, r.name.as_str()), (1, "plate"));
    let v_f = v * c_top() / (c_top() + c_bot());
    assert!(close(r.potential, v_f, 1e-8));
    // The row to the driven conductors 0 (top) and 2 (bottom).
    assert_eq!(r.capacitance_to_driven.len(), 2);
    assert_eq!(r.capacitance_to_driven[0].0, 0);
    assert!(close(-r.capacitance_to_driven[0].1, c_top(), 1e-8));
    assert!(close(-r.capacitance_to_driven[1].1, c_bot(), 1e-8));
    // The plate fills its layer: only the layers above (NegZ) and below
    // (PosZ) are gaps.
    let faces: Vec<Face> = r.gaps.iter().map(|g| g.face).collect();
    assert_eq!(faces, [Face::NegZ, Face::PosZ]);
    let cells = (N * N) as usize;
    assert_eq!((r.gaps[0].cells, r.gaps[1].cells), (cells, cells));
    assert!(close(r.gaps[0].peak_field, (v - v_f) / A0, 1e-8));
    assert!(close(r.gaps[1].peak_field, v_f / (2.0 * A0), 1e-8));
    let l = *map.lattice();
    assert_eq!(l.coords(r.gaps[0].peak_cell).2, 0);
    assert_eq!(l.coords(r.gaps[1].peak_cell).2, 2);
    // Driven conductors get no report.
    assert!(multi_electrode_map(&MultiElectrodeSpec::new(
        lattice(N, 2),
        vec![3.9, 3.9],
        vec![
            Conductor::driven("top", 1.0).with_plane(Plane::Top),
            Conductor::driven("bottom", 0.0).with_plane(Plane::Bottom),
        ],
    ))
    .unwrap()
    .floating_reports()
    .is_empty());
}

fn tie_step(resistance: f64, c_g: f64) -> (MultiElectrodeMap, ResistiveTie) {
    let tie = ResistiveTie {
        potential: 0.3,
        resistance,
        ground_capacitance: c_g,
    };
    (plate_map(0.0, 1.0), tie)
}

#[test]
fn a_tied_plate_follows_the_rc_step_exponential() {
    let (map, tie) = tie_step(2.0e6, 0.5 * (c_top() + c_bot()));
    let c_tot = c_top() + c_bot() + tie.ground_capacitance;
    let tau = tie.resistance * c_tot;
    let dv = 1.5;
    let step = [(0.0, 0.0), (0.0, dv)];
    let k = c_top() / c_tot;
    for t in [0.1 * tau, tau, 3.0 * tau, 10.0 * tau] {
        let got = map.tie_response(1, &tie, 0, &step, t).unwrap();
        let want = tie.potential + k * dv * (-t / tau).exp();
        assert!((got - want).abs() < 1e-8 * dv, "{got} vs {want} at {t}");
    }
    // A step of 1 V on the top drive from 0, held: back at the tie level.
    let late = map.tie_response(1, &tie, 0, &step, 60.0 * tau).unwrap();
    assert!((late - tie.potential).abs() < 1e-12);
    // A pulse (0 -> dv -> 0): the falling edge kicks the node by -k dv.
    let pulse = [(0.0, 0.0), (0.0, dv), (tau, dv), (tau, 0.0)];
    let after = map.tie_response(1, &tie, 0, &pulse, 2.0 * tau).unwrap();
    let before_fall = k * dv * (-1.0f64).exp();
    let want = tie.potential + (before_fall - k * dv) * (-1.0f64).exp();
    assert!((after - want).abs() < 1e-8 * dv, "{after} vs {want}");
}

#[test]
fn a_linear_ramp_matches_its_closed_form() {
    // V_D = s t: x(t) = k s tau (1 - e^(-t/tau)).
    let (map, tie) = tie_step(1.0e6, 0.0);
    let c_tot = c_top() + c_bot();
    let tau = tie.resistance * c_tot;
    let s = 1.0 / tau;
    let ramp = [(0.0, 0.0), (5.0 * tau, 5.0)];
    let t = 2.0 * tau;
    let got = map.tie_response(1, &tie, 0, &ramp, t).unwrap();
    let want = tie.potential + (c_top() / c_tot) * s * tau * (1.0 - (-2.0f64).exp());
    assert!((got - want).abs() < 1e-8, "{got} vs {want}");
}

#[test]
fn the_tie_limits_are_the_tie_potential_and_the_floating_potential() {
    let step = [(0.0, 0.0), (0.0, 1.0)];
    // R -> 0: the node sits at the tie potential at any later time.
    let (map, tie) = tie_step(1.0e-3, 0.0);
    let t = 1.0e-9; // far above tau = 1e-3 * ~1e-17 s
    let got = map.tie_response(1, &tie, 0, &step, t).unwrap();
    assert!((got - tie.potential).abs() < 1e-9, "{got}");
    // R -> infinity (C_g = 0, tie at 0 V): the neutral floating potential.
    let (map, mut tie) = tie_step(1.0e30, 0.0);
    tie.potential = 0.0;
    let got = map.tie_response(1, &tie, 0, &step, 1.0e-3).unwrap();
    assert!(close(got, map.potentials()[1], 1e-8), "{got}");
}

#[test]
fn tie_misuse_is_a_typed_error() {
    let (map, tie) = tie_step(1.0e3, 0.0);
    let step = [(0.0, 0.0), (0.0, 1.0)];
    assert_eq!(
        map.tie_response(0, &tie, 0, &step, 1.0),
        Err(MultiElectrodeError::NotFloating { conductor: 0 })
    );
    assert_eq!(
        map.tie_response(1, &tie, 1, &step, 1.0),
        Err(MultiElectrodeError::NotDriven { conductor: 1 })
    );
    assert!(matches!(
        map.tie_response(1, &tie, 0, &[], 1.0),
        Err(MultiElectrodeError::Tie(_))
    ));
    assert!(matches!(
        map.tie_response(1, &tie, 0, &step, -1.0),
        Err(MultiElectrodeError::Tie(_))
    ));
    let bad = ResistiveTie {
        resistance: 0.0,
        ..tie
    };
    assert!(matches!(
        map.tie_response(1, &bad, 0, &step, 1.0),
        Err(MultiElectrodeError::Tie(_))
    ));
}

#[test]
fn report_and_tie_are_bit_identical_across_thread_counts() {
    let out = assert_f64_bits_identical_across_threads(|| {
        let map = plate_map(1.0e-19, 1.0);
        let tie = ResistiveTie {
            potential: 0.2,
            resistance: 1.0e6,
            ground_capacitance: 1.0e-18,
        };
        let mut v = vec![map
            .tie_response(1, &tie, 0, &[(0.0, 0.0), (0.0, 1.0)], 1.0e-12)
            .unwrap()];
        for r in map.floating_reports() {
            v.push(r.potential);
            v.extend(r.capacitance_to_driven.iter().map(|&(_, c)| c));
            v.extend(r.gaps.iter().map(|g| g.peak_field));
        }
        v
    });
    assert!(out.iter().any(|v| *v != 0.0));
}
