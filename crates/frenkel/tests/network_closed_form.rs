//! Closed-form checks of the external network (`frenkel::network`).
//!
//! References, all [textbook] and derived in the module documentation:
//!
//! - lumped divider `V = V_src / (1 + R_s G)`;
//! - the discrete uniform ladder with an open far end has nodes
//!   `v_k = C cosh(θ (M - k + 1/2))` with `cosh θ = 1 + g r / 2`, and
//!   `C = V_src / (c_0 + R_s [ (c_0 - c_1) / r + g c_0 ])`,
//!   `c_k = cosh(θ (M - k + 1/2))`;
//! - the continuous line `V(x) = V_0 cosh(γ (L - x)) / cosh(γ L)`.
//!
//! Every resistance, conductance and voltage here is illustrative and
//! `assumed` (`docs/data-provenance.md`, "network test inputs").

mod common;

use common::p;
use frenkel::conduction::qpc::QuantumPointContact;
use frenkel::conduction::stack::SeriesCircuit;
use frenkel::network::{Ladder, NetworkError, SamplePosition, Shunt, UniformLine};
use frenkel::testing::{assert_f64_bits_identical_across_threads, rel_err};

fn circuit(rs: f64, gp: f64) -> SeriesCircuit {
    SeriesCircuit::new(p(rs, "ohm"), p(gp, "S")).unwrap()
}

fn ohm(r: f64) -> frenkel::parameter::Parameter {
    p(r, "ohm")
}

#[test]
fn lumped_linear_is_the_divider() {
    let shunts = vec![
        Shunt::Linear(1.0e-3),
        Shunt::Ohmic(2.0e3),
        Shunt::Open,
        Shunt::Linear(4.0e-4),
    ];
    let (rs, gp, v) = (150.0, 2.0e-4, 7.5);
    let l = Ladder::new(circuit(rs, gp), ohm(0.0), shunts, 2).unwrap();
    let g = 1.0e-3 + 1.0 / 2.0e3 + 4.0e-4 + gp;
    let s = l.solve(v).unwrap();
    assert!(rel_err(s.delivered, v / (1.0 + rs * g)) <= 1e-12);
    assert!(s.voltages.iter().all(|x| *x == s.delivered));
}

fn ladder_reference(m: usize, rs: f64, r: f64, g: f64, v: f64) -> Vec<f64> {
    let theta = (1.0 + g * r / 2.0).acosh();
    let c = |k: usize| (theta * (m as f64 - k as f64 + 0.5)).cosh();
    let big_c = v / (c(0) + rs * ((c(0) - c(1)) / r + g * c(0)));
    (0..=m).map(|k| big_c * c(k)).collect()
}

#[test]
fn uniform_ladder_matches_the_cosh_recurrence() {
    for (m, rs, r, g) in [
        (1, 5.0, 2.0, 0.01),
        (10, 5.0, 2.0, 0.01),
        (50, 0.7, 0.3, 0.02),
        (200, 100.0, 0.05, 1.0e-3),
    ] {
        let l = Ladder::new(circuit(rs, 0.0), ohm(r), vec![Shunt::Linear(g); m + 1], m).unwrap();
        let s = l.solve(3.0).unwrap();
        let want = ladder_reference(m, rs, r, g, 3.0);
        for (a, b) in s.voltages.iter().zip(&want) {
            assert!(rel_err(*a, *b) <= 1e-10, "m {m}: {a} vs {b}");
        }
    }
}

#[test]
fn ladder_approaches_the_continuous_line_at_second_order() {
    // Total line resistance and shunt conductance fixed; the ladder has
    // M + 1 cells of width h = L / (M + 1), cell-centred nodes, and the
    // half-cell r/2 between the boundary and node 0 is the source resistance.
    let (r_tot, g_tot, v): (f64, f64, f64) = (10.0, 0.1, 1.0);
    let gamma_l = (r_tot * g_tot).sqrt();
    let mut errs = Vec::new();
    let ms = [3usize, 7, 15, 31, 63];
    for &m in &ms {
        let cells = (m + 1) as f64;
        let (r, g) = (r_tot / cells, g_tot / cells);
        let l = Ladder::new(
            circuit(r / 2.0, 0.0),
            ohm(r),
            vec![Shunt::Linear(g); m + 1],
            m,
        )
        .unwrap();
        let got = l.solve(v).unwrap().delivered;
        // Node M sits h/2 short of the open end: x_M = L - h/2.
        let half = 0.5 / cells;
        let want = v * (gamma_l * half).cosh() / gamma_l.cosh();
        errs.push((got - want).abs() / want);
    }
    for w in errs.windows(2) {
        let order = (w[0] / w[1]).log2();
        assert!(order > 1.8 && order < 2.2, "observed order {order}");
    }
}

fn film(g: f64) -> impl Fn(f64) -> Result<f64, NetworkError> + Sync {
    move |v| Ok(g * v)
}

#[test]
fn newton_with_constant_conductance_reproduces_the_linear_solve() {
    let law = film(2.0e-3);
    let mk = |film_shunts: bool| {
        let sh = if film_shunts {
            Shunt::Film(&law)
        } else {
            Shunt::Linear(2.0e-3)
        };
        Ladder::new(circuit(20.0, 0.0), ohm(1.5), vec![sh; 12], 11)
            .unwrap()
            .solve(5.0)
            .unwrap()
    };
    let (a, b) = (mk(true), mk(false));
    for (x, y) in a.voltages.iter().zip(&b.voltages) {
        assert!(rel_err(*x, *y) <= 1e-10, "{x} vs {y}");
    }
    // Lumped, nonlinear path: also the divider.
    let l = Ladder::new(circuit(20.0, 0.0), ohm(0.0), vec![Shunt::Film(&law); 4], 0).unwrap();
    let want = 5.0 / (1.0 + 20.0 * 4.0 * 2.0e-3);
    assert!(rel_err(l.solve(5.0).unwrap().delivered, want) <= 1e-12);
}

fn qpc() -> QuantumPointContact {
    let ev = 1.602_176_634e-19;
    QuantumPointContact::new(p(1.0, "1"), p(0.0, "J"), p(1.0 / (0.1 * ev), "1/J")).unwrap()
}

fn mixed_solution(r_seg: f64) -> Vec<f64> {
    let q = qpc();
    let mut shunts = Vec::new();
    for k in 0..9 {
        shunts.push(match k % 3 {
            0 => Shunt::Qpc(q),
            1 => Shunt::Ohmic(3.0e4 + 1.0e3 * f64::from(k)),
            _ => Shunt::Linear(1.0e-5),
        });
    }
    let l = Ladder::new(circuit(5.0e3, 1.0e-6), ohm(r_seg), shunts, 8).unwrap();
    let s = l.solve(2.0).unwrap();
    // Residual far below the source current scale (V_src / R_s = 4e-4 A).
    assert!(s.residual < 1e-12 * 4.0e-4 * 1e3, "residual {}", s.residual);
    let mut out = s.voltages;
    out.push(s.residual);
    out
}

#[test]
fn nonlinear_shunts_converge_and_are_thread_independent() {
    for r_seg in [0.0, 200.0] {
        let v = assert_f64_bits_identical_across_threads(|| mixed_solution(r_seg));
        assert!(v[..9].iter().all(|x| *x > 0.0 && *x <= 2.0));
    }
    // Voltages fall along the line.
    let v = mixed_solution(200.0);
    assert!(v[..9].windows(2).all(|w| w[1] <= w[0]));
}

#[test]
fn edge_cases() {
    // N = 0: the sample alone behind the source resistance.
    let line = UniformLine {
        circuit: circuit(100.0, 0.0),
        r_segment: ohm(3.0),
        sample: Shunt::Linear(1.0e-3),
        spot: Shunt::Linear(1.0e-2),
        position: SamplePosition::Far,
        v_src: 4.0,
    };
    assert!(rel_err(line.delivered_fraction(0).unwrap(), 1.0 / 1.1) <= 1e-12);
    // R_s = R_line = 0: the full source voltage.
    let l = Ladder::new(circuit(0.0, 0.0), ohm(0.0), vec![Shunt::Linear(1.0); 5], 3).unwrap();
    assert_eq!(l.solve(2.0).unwrap().delivered, 2.0);
    // A shunt with zero conductance changes nothing; zero source voltage.
    let l = Ladder::new(circuit(10.0, 0.0), ohm(1.0), vec![Shunt::Linear(0.0); 4], 3).unwrap();
    assert!(rel_err(l.solve(2.0).unwrap().delivered, 2.0) <= 1e-14);
    assert_eq!(l.solve(0.0).unwrap().delivered, 0.0);
    // Sample at either end of the line.
    let g = Shunt::Linear(1.0e-2);
    let near = UniformLine {
        position: SamplePosition::Near,
        sample: g,
        ..line
    };
    let far = UniformLine {
        position: SamplePosition::Far,
        sample: g,
        ..line
    };
    assert!(near.delivered_fraction(6).unwrap() > far.delivered_fraction(6).unwrap());
    // A failing shunt law is an error, never a value.
    let bad = |_: f64| -> Result<f64, NetworkError> { Ok(f64::NAN) };
    let l = Ladder::new(circuit(10.0, 0.0), ohm(1.0), vec![Shunt::Film(&bad); 3], 0).unwrap();
    assert!(l.solve(1.0).is_err());
    // A law Newton cannot follow is reported as an error or, if it lands,
    // with a small residual: never a wrong value without a residual.
    let wild = |v: f64| -> Result<f64, NetworkError> { Ok(1.0e-1 * (1.0e4 * v).sin()) };
    let l = Ladder::new(circuit(10.0, 0.0), ohm(1.0), vec![Shunt::Film(&wild); 3], 0).unwrap();
    match l.solve(1.0) {
        Err(_) => {}
        Ok(s) => assert!(s.residual < 1e-9, "residual {}", s.residual),
    }
}

#[test]
fn largest_n_matches_the_lumped_closed_form() {
    let (rs, g, f) = (37.0, 1.3e-4, 0.9);
    let line = UniformLine {
        circuit: circuit(rs, 0.0),
        r_segment: ohm(0.0),
        sample: Shunt::Open,
        spot: Shunt::Linear(g),
        position: SamplePosition::Far,
        v_src: 1.0,
    };
    let want = ((1.0 / f - 1.0) / (rs * g)).floor() as usize;
    assert_eq!(line.largest_n(f, 1_000_000).unwrap(), Some(want));
    assert!(line.delivered_fraction(want).unwrap() >= f);
    assert!(line.delivered_fraction(want + 1).unwrap() < f);
}

#[test]
fn largest_n_falls_with_line_resistance_and_refuses_at_the_bound() {
    let mk = |r: f64, g: f64| UniformLine {
        circuit: circuit(10.0, 0.0),
        r_segment: ohm(r),
        sample: Shunt::Open,
        spot: Shunt::Linear(g),
        position: SamplePosition::Far,
        v_src: 1.0,
    };
    let mut last = usize::MAX;
    for r in [0.0, 0.5, 2.0, 8.0] {
        let n = mk(r, 1.0e-3).largest_n(0.9, 100_000).unwrap().unwrap();
        assert!(n <= last, "r {r}: {n} > {last}");
        last = n;
    }
    // A less conductive spot carries more of them.
    let a = mk(1.0, 1.0e-3).largest_n(0.9, 100_000).unwrap().unwrap();
    let b = mk(1.0, 1.0e-4).largest_n(0.9, 100_000).unwrap().unwrap();
    assert!(b > a);
    // A target already missed at N = 0 gives None.
    let sample_leaky = UniformLine {
        sample: Shunt::Linear(1.0),
        ..mk(1.0, 1.0e-3)
    };
    assert_eq!(sample_leaky.largest_n(0.99, 100).unwrap(), None);
    // A target never missed within the bound is refused, not capped.
    assert!(matches!(
        mk(1.0, 0.0).largest_n(0.5, 64),
        Err(NetworkError::BoundReached { n_limit: 64 })
    ));
    assert!(mk(1.0, 1.0e-3).largest_n(0.0, 10).is_err());
}
