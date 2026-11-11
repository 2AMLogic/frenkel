//! Trend and closed-form tests of the elastic trap-assisted tunnelling (SILC)
//! channel, `frenkel::conduction::silc` (#15, net current with the electrode
//! occupation factor from #131; design note `docs/design/m4-conduction.md`
//! section 2.4).
//!
//! Every reference value is computed in the test from the closed forms of the
//! model, never from a simulator. All barrier offsets, masses, thicknesses,
//! biases, trap depths, attempt frequencies and cell sizes are illustrative
//! (`Source::Assumed`), not material data (`docs/data-provenance.md`).

mod common;

use common::rel;
use std::collections::BTreeMap;

use frenkel::conduction::silc::{TrapAssistedTunnelling, TrapRates, DEFAULT_QUADRATURE_ORDER};
use frenkel::conduction::{
    ColumnDefect, Conduction, ConductionError, ConductionLayer, PotentialProfile,
};
use frenkel::constants::{BOLTZMANN, ELECTRON_MASS, ELEMENTARY_CHARGE, HBAR};
use frenkel::fields::{solve_stack_uncharged, Layer};
use frenkel::lattice::Lattice;
use frenkel::parameter::{Parameter, Source, UnitMismatch};
use frenkel::percolation::DefectOrder;
use frenkel::stats::summary::mean_and_standard_error;
use frenkel::testing::assert_f64_bits_identical_across_threads;
use rayon::prelude::*;

const Q: f64 = ELEMENTARY_CHARGE.value();
const M0: f64 = ELECTRON_MASS.value();
const HB: f64 = HBAR.value();
const NU0: f64 = 1e13;
const A0: f64 = 1e-9;
const T: f64 = 300.0;

/// `(thickness m, relative permittivity, offset eV, mass / m0)`.
type L4 = (f64, f64, f64, f64);

fn profile(layers: &[L4], v: f64) -> PotentialProfile {
    let cl: Vec<ConductionLayer> = layers
        .iter()
        .map(|&(t, eps, phi, m)| {
            ConductionLayer::from_ev(Layer::new(t, eps), phi, Source::Assumed, m, Source::Assumed)
                .unwrap()
        })
        .collect();
    let geo: Vec<Layer> = cl.iter().map(ConductionLayer::layer).collect();
    let sol = solve_stack_uncharged(&geo, v).unwrap();
    PotentialProfile::new(&cl, &sol).unwrap()
}

fn tat(depth_ev: f64) -> TrapAssistedTunnelling {
    TrapAssistedTunnelling::new(
        Parameter::new(depth_ev * Q, "J", Source::Assumed, None),
        Parameter::new(NU0, "1/s", Source::Assumed, None),
        Parameter::new(A0, "m", Source::Assumed, None),
    )
    .unwrap()
}

fn rates(t: &TrapAssistedTunnelling, p: &PotentialProfile, z: f64) -> TrapRates {
    t.trap_rates(p, z).unwrap().expect("biased profile")
}

/// `∫_a^b sqrt(max(g, 0)) dz` for `g(z) = g0 + s (z − z0)`, `s ≠ 0`, from the
/// antiderivative `(2 / (3 s)) max(g, 0)^{3/2}`.
fn closed(g0: f64, z0: f64, s: f64, a: f64, b: f64) -> f64 {
    let big = |z: f64| 2.0 / (3.0 * s) * (g0 + s * (z - z0)).max(0.0).powf(1.5);
    big(b) - big(a)
}

const SINGLE: [L4; 1] = [(4e-9, 3.9, 3.0, 0.5)];

/// `f(x) = 1 / (1 + e^x)`, the Fermi function in units of `k_B T`.
fn fermi(x: f64) -> f64 {
    1.0 / (1.0 + x.exp())
}

/// `f_c − f_a` at trap energy `e_abs` (J) on a profile at bias `v` (V),
/// written out from the electrode levels of the module docs: `E_F,c = 0` for
/// `V > 0`, `q|V|` for `V < 0`, and `E_F,a = E_F,c − q|V|`.
fn occupation(e_abs: f64, v: f64, temperature: f64) -> f64 {
    let kt = BOLTZMANN.value() * temperature;
    let ef_c = if v > 0.0 { 0.0 } else { Q * v.abs() };
    let ef_a = ef_c - Q * v.abs();
    fermi((e_abs - ef_c) / kt) - fermi((e_abs - ef_a) / kt)
}

#[test]
fn silc_exponents_and_current_match_the_closed_form() {
    let l = 4e-9;
    let c = (2.0 * 0.5 * M0).sqrt() / HB;
    // (V, trap depth eV, z_t): no turning point; a turning point on the
    // anode side (V > 0); and the same two at V < 0.
    for &(v, depth, zt) in &[
        (0.5, 1.0, 1.5e-9),
        (2.0, 0.5, 2.0e-9),
        (-0.5, 1.0, 2.5e-9),
        (-2.0, 0.5, 2.0e-9),
    ] {
        let p = profile(&SINGLE, v);
        let t = tat(depth);
        // U(z) = phi - qV (1 - z/L): slope qV/L. g = U - E_abs = phi_t at z_t.
        let s = Q * v / l;
        let g0 = depth * Q;
        let low = 2.0 * c * closed(g0, zt, s, 0.0, zt);
        let high = 2.0 * c * closed(g0, zt, s, zt, l);
        // Cathode at z = L for V > 0, at z = 0 for V < 0 (design note s1).
        let (want_in, want_out) = if v > 0.0 { (high, low) } else { (low, high) };
        let r = rates(&t, &p, zt);
        let (e_in, e_out) = (rel(r.exponent_in, want_in), rel(r.exponent_out, want_out));
        println!("V = {v}: rel. error of exponent_in {e_in:.1e}, exponent_out {e_out:.1e}");
        assert!(e_in < 1e-12 && e_out < 1e-12);
        let nu_in = NU0 * (-want_in).exp();
        let nu_out = NU0 * (-want_out).exp();
        let supply = Q * nu_in * nu_out / (nu_in + nu_out);
        assert!(rel(r.current(), supply) < 1e-11);
        // Net current: the supply-limited form times f_c - f_a (#131). The
        // trap is above the cathode Fermi level here, so f_c - f_a is tiny
        // but representable, and the direct difference does not cancel.
        let e_abs = t.trap_energy(&p, zt).unwrap();
        let want_i = supply * occupation(e_abs, v, T);
        let e_i = rel(t.trap_current(&p, zt, T).unwrap(), want_i);
        println!("V = {v}: rel. error of i_trap {e_i:.1e}");
        assert!(e_i < 1e-10);
    }
}

#[test]
fn silc_injection_direction_swaps_with_the_sign_of_v() {
    // Asymmetric two-layer stack, trap off-centre in layer 0.
    let stack: [L4; 2] = [(2e-9, 3.9, 3.0, 0.5), (3e-9, 7.0, 2.0, 0.3)];
    let mirror: [L4; 2] = [stack[1], stack[0]];
    let l = 5e-9;
    let z = 1.2e-9;
    let t = tat(1.0);
    for v in [0.8, 2.5] {
        let pos = profile(&stack, v);
        let neg = profile(&stack, -v);
        // Which side each rate integrates over, in the profile coordinate.
        for (p, cathode_far) in [(&pos, true), (&neg, false)] {
            let e = t.trap_energy(p, z).unwrap();
            let low = t.wkb_exponent(p, e, 0.0, z);
            let high = t.wkb_exponent(p, e, z, l);
            let r = rates(&t, p, z);
            if cathode_far {
                assert_eq!((r.exponent_in, r.exponent_out), (high, low));
            } else {
                assert_eq!((r.exponent_in, r.exponent_out), (low, high));
            }
        }
        // -V on the stack with the trap at z is +V on the mirrored stack with
        // the trap at L - z: same rates in the same roles.
        let r_neg = rates(&t, &neg, z);
        let r_mir = rates(&t, &profile(&mirror, v), l - z);
        assert!(rel(r_neg.exponent_in, r_mir.exponent_in) < 1e-12);
        assert!(rel(r_neg.exponent_out, r_mir.exponent_out) < 1e-12);
        assert!(rel(r_neg.current(), r_mir.current()) < 1e-10);
        let (i_neg, i_mir) = (
            t.trap_current(&neg, z, T).unwrap(),
            t.trap_current(&profile(&mirror, v), l - z, T).unwrap(),
        );
        assert!(rel(i_neg, i_mir) < 1e-9, "{i_neg} vs {i_mir}");
        // A trap near the cathode fills faster than it empties, and vice versa.
        let near_cathode = rates(&t, &pos, 4.5e-9);
        assert!(near_cathode.exponent_in < near_cathode.exponent_out);
        let near_cathode = rates(&t, &neg, 0.5e-9);
        assert!(near_cathode.exponent_in < near_cathode.exponent_out);
    }
}

#[test]
fn silc_current_saturates_at_the_slower_step() {
    let l = 4e-9;
    let p = profile(&SINGLE, 1.0);
    let t = tat(2.0);
    let ratio = |z: f64| {
        let r = rates(&t, &p, z);
        r.current() / (Q * r.nu_in().min(r.nu_out()))
    };
    for i in 1..100 {
        let x = ratio(l * f64::from(i) / 100.0);
        assert!((0.5 - 1e-12..=1.0 + 1e-12).contains(&x), "{x}");
    }
    // Near either electrode one step is much faster: the slower one limits.
    for z in [0.02 * l, 0.98 * l] {
        let x = ratio(z);
        assert!(x > 1.0 - 1e-9 && x <= 1.0 + 1e-12, "{x}");
    }
}

#[test]
fn silc_current_peaks_at_the_midpoint_and_is_symmetric() {
    let l = 4e-9;
    // Near-flat barrier (V small but non-zero: at V = 0 no electrode injects).
    let p = profile(&SINGLE, 1e-6);
    let t = tat(1.0);
    let n = 20;
    let step = 0.45 * l / f64::from(n);
    let zs: Vec<f64> = (-n..=n).map(|i| 0.5 * l + f64::from(i) * step).collect();
    // The supply-limited factor: the occupation factor varies by ~4e-5 across
    // the layer at V = 1e-6 V and is tested separately.
    let i: Vec<f64> = zs.iter().map(|&z| rates(&t, &p, z).current()).collect();
    let peak = i
        .iter()
        .enumerate()
        .max_by(|a, b| a.1.total_cmp(b.1))
        .unwrap()
        .0;
    assert_eq!(peak, n as usize);
    for k in 1..=n as usize {
        let (a, b) = (i[n as usize + k], i[n as usize - k]);
        assert!(rel(a, b) < 1e-3, "asymmetric at {k}: {a} vs {b}");
        assert!(a < i[n as usize]);
    }
    // The sum of the two exponents (ln of nu_in nu_out) is constant.
    let total: Vec<f64> = zs
        .iter()
        .map(|&z| {
            let r = rates(&t, &p, z);
            r.exponent_in + r.exponent_out
        })
        .collect();
    for x in &total {
        assert!(rel(*x, total[n as usize]) < 1e-5);
    }
}

#[test]
fn silc_log_current_falls_with_thickness_at_slope_minus_kappa() {
    // Near-flat barrier, midpoint trap: ln i = ln(q nu0 / 2) - kappa d, half
    // the slope -2 kappa of the direct-tunnelling exponent at the same
    // energy, so TAT / DT grows as exp(kappa d). This is the supply-limited
    // factor; the occupation factor of a midpoint trap does not depend on d
    // at a near-flat barrier, so there is no 1/d prefactor term to separate
    // (unlike the DT channel).
    let depth = 1.0;
    let kappa = (2.0 * 0.5 * M0 * depth * Q).sqrt() / HB;
    let t = tat(depth);
    let ds = [3e-9, 4e-9, 5e-9, 6e-9];
    let ln_i: Vec<f64> = ds
        .iter()
        .map(|&d| {
            let p = profile(&[(d, 3.9, 3.0, 0.5)], 1e-6);
            rates(&t, &p, 0.5 * d).ln_current()
        })
        .collect();
    for w in 0..ds.len() - 1 {
        let slope = (ln_i[w + 1] - ln_i[w]) / (ds[w + 1] - ds[w]);
        let e = rel(slope, -kappa);
        println!(
            "slope {slope:.6e} 1/m vs -kappa {:.6e}: rel. error {e:.1e}",
            -kappa
        );
        assert!(e < 1e-4);
    }
    // Absolute level: ln(q nu0 / 2) - kappa d.
    let want = (Q * NU0 / 2.0).ln() - kappa * ds[0];
    assert!((ln_i[0] - want).abs() < 1e-4 * want.abs());
}

#[test]
fn silc_current_counts_defects() {
    let p = profile(&SINGLE, 1.0);
    let t = tat(1.0);
    assert_eq!(t.current_density(&p, &[], T), Ok(0.0));
    let one = t
        .current_density(&p, &[ColumnDefect::new(2e-9)], T)
        .unwrap();
    assert!(one > 0.0);
    let mut prev = 0.0;
    for k in 1..=10 {
        let d = vec![ColumnDefect::new(2e-9); k];
        let j = t.current_density(&p, &d, T).unwrap();
        assert!(rel(j, k as f64 * one) < 1e-14, "k = {k}");
        assert!(j > prev);
        prev = j;
    }
    // Defects at different positions add (independent channels).
    let (a, b) = (ColumnDefect::new(0.7e-9), ColumnDefect::new(3.1e-9));
    let ja = t.current_density(&p, &[a], T).unwrap();
    let jb = t.current_density(&p, &[b], T).unwrap();
    let jab = t.current_density(&p, &[a, b], T).unwrap();
    assert!(rel(jab, ja + jb) < 1e-15);
    assert!(jab > ja.max(jb));
    // J = i_trap / a0^2.
    let i = t.trap_current(&p, 2e-9, T).unwrap();
    assert!(rel(one, i / (A0 * A0)) < 1e-15);
}

/// Total current `Σ_columns J_col a0²` of the first `k` defects of one M1
/// sample, for each `k` in `ks`.
fn sample_currents(
    t: &TrapAssistedTunnelling,
    p: &PotentialProfile,
    lattice: &Lattice,
    seed: u64,
    sample: u32,
    ks: &[usize],
) -> Vec<f64> {
    let kmax = *ks.iter().max().unwrap();
    let cells: Vec<u32> = DefectOrder::new(seed, sample, lattice.cell_count())
        .take(kmax)
        .collect();
    ks.iter()
        .map(|&k| {
            // Group by column; layer k_z -> z = (k_z + 1/2) a0 (design note
            // s5, provisional bridge convention).
            let mut cols: BTreeMap<(u32, u32), Vec<ColumnDefect>> = BTreeMap::new();
            for &c in &cells[..k] {
                let (x, y, kz) = lattice.coords(c);
                cols.entry((x, y))
                    .or_default()
                    .push(ColumnDefect::new((f64::from(kz) + 0.5) * A0));
            }
            cols.values()
                .map(|d| t.current_density(p, d, T).unwrap() * A0 * A0)
                .sum()
        })
        .collect()
}

#[test]
fn silc_mean_leakage_is_linear_in_defect_count_and_thread_independent() {
    // 10 x 10 x 5 cells of 1 nm: 500 cells; k = 5, 10, 20 is small against it.
    let lattice = Lattice::from_parameters(
        Parameter::new(A0, "m", Source::Assumed, None),
        Parameter::new(100e-18, "m^2", Source::Assumed, None),
        Parameter::new(5e-9, "m", Source::Assumed, None),
    )
    .unwrap();
    let nz = lattice.layers();
    let t = tat(1.5);
    let ks = [5usize, 10, 20];
    let samples: u32 = 4000;
    for v in [1.0, -1.0] {
        let p = profile(&[(5e-9, 3.9, 3.0, 0.5)], v);
        let flat = assert_f64_bits_identical_across_threads(|| {
            let per: Vec<Vec<f64>> = (0..samples)
                .into_par_iter()
                .map(|s| sample_currents(&t, &p, &lattice, 42, s, &ks))
                .collect();
            per.into_iter().flatten().collect()
        });
        // Each defect's layer is uniform, so E[I(k)] = k * mean_layer i_trap.
        let i_bar: f64 = (0..nz)
            .map(|kz| t.trap_current(&p, (f64::from(kz) + 0.5) * A0, T).unwrap())
            .sum::<f64>()
            / f64::from(nz);
        for (j, &k) in ks.iter().enumerate() {
            let xs: Vec<f64> = flat.iter().skip(j).step_by(ks.len()).copied().collect();
            let (mean, se) = mean_and_standard_error(&xs);
            let want = k as f64 * i_bar;
            println!(
                "V = {v}, k = {k}: mean {mean:.4e} A, k * i_bar {want:.4e} A, {:.2} SE",
                (mean - want) / se
            );
            // Statistical tolerance: 5 standard errors.
            assert!((mean - want).abs() <= 5.0 * se);
        }
    }
}

#[test]
fn silc_opposite_bias_equals_mirrored_defects_on_a_symmetric_stack() {
    let l = 4e-9;
    let t = tat(1.0);
    let zs = [0.3e-9, 1.1e-9, 2.0e-9, 3.6e-9];
    for v in [0.5, 2.0] {
        let d: Vec<ColumnDefect> = zs.iter().map(|&z| ColumnDefect::new(z)).collect();
        let m: Vec<ColumnDefect> = zs.iter().map(|&z| ColumnDefect::new(l - z)).collect();
        let jn = t.current_density(&profile(&SINGLE, -v), &d, T).unwrap();
        let jp = t.current_density(&profile(&SINGLE, v), &m, T).unwrap();
        assert!(rel(jn, jp) < 1e-11, "{jn} vs {jp}");
    }
}

#[test]
fn silc_no_defects_or_no_bias_gives_exactly_zero() {
    // The background term (#14) is separate: the TAT term alone is exactly zero,
    // and #18 carries the combined background check.
    let t = tat(1.0);
    for v in [-2.0, 0.0, 0.1, 3.0] {
        assert_eq!(t.current_density(&profile(&SINGLE, v), &[], T), Ok(0.0));
    }
    let p0 = profile(&SINGLE, 0.0);
    assert_eq!(
        t.current_density(&p0, &[ColumnDefect::new(2e-9)], T),
        Ok(0.0)
    );
    assert_eq!(t.trap_rates(&p0, 2e-9), Ok(None));
}

#[test]
fn silc_quadrature_is_converged() {
    assert_eq!(tat(1.0).quadrature_order(), DEFAULT_QUADRATURE_ORDER);
    let stack: [L4; 2] = [(2e-9, 3.9, 3.0, 0.5), (3e-9, 7.0, 2.0, 0.3)];
    // Turning point inside the stack (V = 3), and a near-flat barrier.
    for (v, z) in [(3.0, 1.0e-9), (1e-6, 3.5e-9), (-1.5, 4.0e-9)] {
        let p = profile(&stack, v);
        let reference = tat(0.8).with_quadrature_order(64).unwrap();
        let r_ref = rates(&reference, &p, z);
        for order in [4, 8, DEFAULT_QUADRATURE_ORDER, 32] {
            let r = rates(&tat(0.8).with_quadrature_order(order).unwrap(), &p, z);
            let e =
                rel(r.exponent_in, r_ref.exponent_in).max(rel(r.exponent_out, r_ref.exponent_out));
            println!("V = {v}, order {order}: rel. diff from order 64 {e:.1e}");
            assert!(e < 1e-12);
        }
    }
}

#[test]
fn silc_edge_cases() {
    let t = tat(1.0);
    // Three layers: a trap in the first and in the last layer.
    let three: [L4; 3] = [
        (1.5e-9, 3.9, 3.0, 0.5),
        (2e-9, 20.0, 1.5, 0.2),
        (1.5e-9, 3.9, 3.0, 0.5),
    ];
    for v in [1.0, -1.0] {
        let p = profile(&three, v);
        for z in [0.4e-9, 4.6e-9] {
            assert_eq!(p.layer_index(z).unwrap(), if z < 1e-9 { 0 } else { 2 });
            let j = t.current_density(&p, &[ColumnDefect::new(z)], T).unwrap();
            assert!(j.is_finite() && j > 0.0);
        }
        // Both electrodes are valid trap positions.
        for z in [0.0, 5e-9] {
            assert!(t.trap_current(&p, z, T).unwrap().is_finite());
        }
    }

    // Very thick oxide: ln i is exact, i underflows to 0.0, never NaN.
    let d = 200e-9;
    let depth = 2.0;
    let thick = profile(&[(d, 3.9, 3.0, 0.5)], 1e-3);
    let td = tat(depth);
    let r = rates(&td, &thick, 0.5 * d);
    let kappa = (2.0 * 0.5 * M0 * depth * Q).sqrt() / HB;
    let want = (Q * NU0 / 2.0).ln() - kappa * d;
    assert!(r.ln_current().is_finite());
    assert!(rel(r.ln_current(), want) < 1e-5);
    assert_eq!(r.current(), 0.0);
    assert_eq!(
        td.current_density(&thick, &[ColumnDefect::new(0.5 * d)], T),
        Ok(0.0)
    );

    // E_abs above the barrier on a whole segment: kappa = 0 there.
    let low_second: [L4; 2] = [(2e-9, 3.9, 3.0, 0.5), (3e-9, 3.9, 0.2, 0.3)];
    let p = profile(&low_second, 1e-6);
    let z = 1e-9;
    let e = t.trap_energy(&p, z).unwrap();
    assert!(e > p.segments()[1].u_start.max(p.segments()[1].u_end));
    assert_eq!(t.wkb_exponent(&p, e, 2e-9, 5e-9), 0.0);
    let c = (2.0 * 0.5 * M0).sqrt() / HB;
    let first_part = 2.0 * c * (Q * 1.0f64).sqrt() * 1e-9;
    assert!(rel(t.wkb_exponent(&p, e, z, 5e-9), first_part) < 1e-5);

    // A defect exactly on the interface belongs to the layer above it.
    let stack: [L4; 2] = [(2e-9, 3.9, 3.0, 0.5), (3e-9, 7.0, 2.0, 0.3)];
    let p = profile(&stack, 1.0);
    assert_eq!(p.layer_index(2e-9).unwrap(), 1);
    assert_eq!(
        t.trap_energy(&p, 2e-9).unwrap(),
        p.segments()[1].u_start - Q
    );
    let j = t
        .current_density(&p, &[ColumnDefect::new(2e-9)], T)
        .unwrap();
    assert!(j.is_finite() && j > 0.0);
}

#[test]
fn silc_parameters_are_validated() {
    let ok_e = Parameter::new(Q, "J", Source::Assumed, None);
    let ok_f = Parameter::new(NU0, "1/s", Source::Assumed, None);
    let ok_a = Parameter::new(A0, "m", Source::Assumed, None);
    let ev = Parameter::new(1.0, "eV", Source::Assumed, None);
    assert_eq!(
        TrapAssistedTunnelling::new(ev, ok_f, ok_a),
        Err(ConductionError::WrongUnit(UnitMismatch {
            name: "trap_depth",
            expected: "J",
            found: "eV"
        }))
    );
    for bad in [0.0, -1.0] {
        let e = Parameter::new(bad, "J", Source::Assumed, None);
        assert!(matches!(
            TrapAssistedTunnelling::new(e, ok_f, ok_a),
            Err(ConductionError::InvalidParameter {
                name: "trap_depth",
                ..
            })
        ));
        let f = Parameter::new(bad, "1/s", Source::Assumed, None);
        assert!(matches!(
            TrapAssistedTunnelling::new(ok_e, f, ok_a),
            Err(ConductionError::InvalidParameter {
                name: "attempt_frequency",
                ..
            })
        ));
        let a = Parameter::new(bad, "m", Source::Assumed, None);
        assert!(matches!(
            TrapAssistedTunnelling::new(ok_e, ok_f, a),
            Err(ConductionError::InvalidParameter {
                name: "cell_size",
                ..
            })
        ));
    }
    let t = TrapAssistedTunnelling::new(ok_e, ok_f, ok_a).unwrap();
    assert!(t.trap_depth().is_assumed() && t.attempt_frequency().is_assumed());
    assert!(matches!(
        t.clone().with_quadrature_order(1),
        Err(ConductionError::InvalidParameter {
            name: "quadrature_order",
            ..
        })
    ));
    assert_eq!(
        ConductionError::InvalidParameter {
            name: "trap_depth",
            value: 0.0
        }
        .to_string(),
        "parameter trap_depth = 0 is out of range"
    );
    let p = profile(&SINGLE, 1.0);
    assert_eq!(
        t.trap_rates(&p, 5e-9),
        Err(ConductionError::OutsideStack(5e-9))
    );
    assert!(matches!(
        t.current_density(&p, &[ColumnDefect::new(-1e-10)], T),
        Err(ConductionError::InvalidDefect { index: 0, .. })
    ));
}

/// The trap of the issue's example (#131): a 3 nm, 3 eV, 0.5 m0 layer and a
/// 1 eV trap at mid-layer.
const EXAMPLE: [L4; 1] = [(3e-9, 3.9, 3.0, 0.5)];

#[test]
fn silc_current_is_zero_and_continuous_at_zero_bias() {
    let t = tat(1.0);
    let z = 1.5e-9;
    let q_nu_half = Q * NU0 / 2.0;
    for sign in [1.0, -1.0] {
        let at = |v: f64| t.trap_current(&profile(&EXAMPLE, sign * v), z, T).unwrap();
        assert_eq!(at(0.0), 0.0);
        let near = at(1e-9);
        println!(
            "V = {:+e} V: i_trap {near:.4e} A (q nu0 / 2 = {q_nu_half:.4e} A)",
            sign * 1e-9
        );
        assert!(near > 0.0 && near < 1e-30 * q_nu_half, "{near:e}");
        // Linear through the origin: i / V tends to a constant.
        let (g9, g6) = (near / 1e-9, at(1e-6) / 1e-6);
        assert!(rel(g9, g6) < 1e-3, "{g9:e} vs {g6:e}");
    }
    // The supply-limited (#15) form does not vanish: it tends to q nu / 2.
    let r = rates(&t, &profile(&EXAMPLE, 1e-9), z);
    assert!(rel(r.current(), Q * r.nu_in() / 2.0) < 1e-6);
}

#[test]
fn silc_full_cathode_and_empty_anode_give_the_supply_limited_form() {
    // V = 3 V on the example layer: a 2.5 eV trap at mid-layer sits at
    // E_abs = 1.5 - 2.5 = -1 eV, 1 eV inside the window [-3 eV, 0]. At 300 K
    // f_c = 1 and f_a = 0 to ~1e-17, so the net current is the #15 form.
    let p = profile(&EXAMPLE, 3.0);
    let t = tat(2.5);
    let z = 1.5e-9;
    assert!(rel(t.trap_energy(&p, z).unwrap(), -Q) < 1e-12);
    for (pp, zz) in [(p.clone(), z), (profile(&EXAMPLE, -3.0), z)] {
        let r = rates(&t, &pp, zz);
        let i = t.trap_current(&pp, zz, T).unwrap();
        assert!(rel(i, r.current()) < 1e-14, "{i:e} vs {:e}", r.current());
        assert_eq!(
            t.ln_occupation(&pp, zz, T)
                .unwrap()
                .map(|x| x.abs() < 1e-15),
            Some(true)
        );
    }
    // Below the anode level both electrodes are full: no net current. At
    // V = 3 V a 4 eV trap at z = 0.1 nm (anode side) sits at
    // E_abs = 0.1 - 4 = -3.9 eV, 0.9 eV below E_F,a = -3 eV.
    let below = tat(4.0);
    let zb = 0.1e-9;
    assert!(rel(below.trap_energy(&p, zb).unwrap(), -3.9 * Q) < 1e-12);
    let i = below.trap_current(&p, zb, T).unwrap();
    let supply = rates(&below, &p, zb).current();
    assert!(i < 1e-12 * supply, "{i:e} vs {supply:e}");
}

#[test]
fn silc_trap_far_above_the_cathode_fermi_level_carries_no_current() {
    // A shallow trap (0.1 eV) in a 3 eV barrier: E_abs about 2.85 eV above
    // E_F,c, so f_c ~ exp(-110) at 300 K.
    let t = tat(0.1);
    let p = profile(&EXAMPLE, 0.1);
    let z = 1.5e-9;
    let ln_occ = t.ln_occupation(&p, z, T).unwrap().unwrap();
    let kt = BOLTZMANN.value() * T;
    let x_c = t.trap_energy(&p, z).unwrap() / kt;
    assert!(ln_occ.is_finite() && ln_occ < -100.0);
    // ln(f_c - f_a) -> -x_c + ln(1 - e^{-delta}) for x_c >> 1.
    let delta = Q * 0.1 / kt;
    assert!(rel(ln_occ, -x_c + (-(-delta).exp()).ln_1p()) < 1e-12);
    let i = t.trap_current(&p, z, T).unwrap();
    assert!(i < 1e-40 * rates(&t, &p, z).current());
    // Thick oxide and a trap far above E_F,c: underflow to 0.0, never NaN.
    let thick = profile(&[(200e-9, 3.9, 3.0, 0.5)], 1e-3);
    let deep = tat(2.0);
    let ln_i = rates(&deep, &thick, 100e-9).ln_current()
        + deep.ln_occupation(&thick, 100e-9, T).unwrap().unwrap();
    assert!(ln_i.is_finite() && ln_i < -745.0, "{ln_i}");
    assert_eq!(deep.trap_current(&thick, 100e-9, T).unwrap(), 0.0);
    // Bad temperatures are refused.
    assert!(matches!(
        t.trap_current(&p, z, 0.0),
        Err(ConductionError::InvalidTemperature(_))
    ));
    assert!(matches!(
        t.trap_current(&p, z, f64::NAN),
        Err(ConductionError::InvalidTemperature(_))
    ));
}

#[test]
fn silc_low_bias_dip_is_gone_but_a_dip_survives_where_traps_enter_the_window() {
    // Measured on the 4 x 4 x 3 example of #131: the three trap layers of a
    // 3 nm layer, 1 eV deep. The #15 form fell with |V| from V -> 0; the net
    // current rises from zero. Recorded here, not hidden (design note s2.4):
    // once a trap's level falls below E_F,c its occupation factor saturates
    // at 1 and the #15 fall with |V| returns, so the channel alone is not
    // monotone at higher bias. If this assert starts failing, update the
    // silc "Limitations" and the design note.
    let t = tat(1.0);
    let zs = [0.5e-9, 1.5e-9, 2.5e-9];
    let sum = |v: f64| -> f64 {
        let p = profile(&EXAMPLE, v);
        zs.iter().map(|&z| t.trap_current(&p, z, T).unwrap()).sum()
    };
    let old = |v: f64| -> f64 {
        let p = profile(&EXAMPLE, v);
        zs.iter().map(|&z| rates(&t, &p, z).current()).sum()
    };
    let grid: Vec<f64> = (1..=40).map(|i| f64::from(i) * 0.1).collect();
    let new: Vec<f64> = grid.iter().map(|&v| sum(v)).collect();
    for (v, i) in grid.iter().zip(&new) {
        println!(
            "V = {v:.1} V: net {i:.4e} A, supply-limited {:.4e} A",
            old(*v)
        );
    }
    // Rising from zero up to 2.4 V (the old form fell over 0 to 1.1 V).
    assert!(new[..24].windows(2).all(|w| w[1] > w[0]));
    assert!(old(1e-9) > old(1.1));
    // Then a dip: the anode-side trap enters the window near 2.4 V.
    assert!(
        new[24..].windows(2).any(|w| w[1] < w[0]),
        "the TAT channel became monotone on the example; update the docs"
    );
}

#[test]
fn silc_fall_from_3_v_to_4_v_is_the_cathode_step_not_the_occupation_factor() {
    // A uniform 8 nm square stack (eps 3.9, 2.5 eV barrier, 0.3 m0, all
    // assumed) with a trap 1 eV deep at mid-thickness, 300 K, as in the
    // question of #451. Measured: the trap current falls from 3 V to 4 V
    // although the occupation factor f_c - f_a rises. The fall is the
    // cathode-to-trap step: its barrier grows with |V|, so exponent_in rises
    // and nu_in (the slower step) falls. The assertions pin the direction of
    // each factor, not exact values; 3 V sits at x_c = 0 (E_abs = E_F,c).
    let stack: [L4; 1] = [(8e-9, 3.9, 2.5, 0.3)];
    let t = tat(1.0);
    let z = 4e-9;
    let kt = BOLTZMANN.value() * T;
    let at = |v: f64| {
        let p = profile(&stack, v);
        let r = rates(&t, &p, z);
        let occ = t.ln_occupation(&p, z, T).unwrap().unwrap().exp();
        let x_c = t.trap_energy(&p, z).unwrap() / kt;
        let i = t.trap_current(&p, z, T).unwrap();
        println!(
            "V = {v} V: x_c {x_c:.3}, exponent_in {:.3}, exponent_out {:.3}, \
             nu_in {:.4e}, nu_out {:.4e}, f_c - f_a {occ:.4}, trap_current {i:.4e} A",
            r.exponent_in,
            r.exponent_out,
            r.nu_in(),
            r.nu_out(),
        );
        (r, occ, i)
    };
    let (r3, occ3, i3) = at(3.0);
    let (r4, occ4, i4) = at(4.0);
    assert!(i4 < i3, "current should fall: {i3:e} -> {i4:e}");
    assert!(r4.exponent_in > r3.exponent_in);
    assert!(r4.nu_in() < r3.nu_in());
    assert!(occ4 > occ3, "occupation should rise: {occ3} -> {occ4}");
    // nu_in is the limiting step at both biases, so the supply-limited
    // factor tracks it.
    assert!(r3.nu_in() < r3.nu_out() && r4.nu_in() < r4.nu_out());
}
