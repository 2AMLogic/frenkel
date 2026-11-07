//! Conducting-path solve (#58). Reference values come from closed forms (the
//! linear drop of a bridging resistor, the 1-D series stack, a symmetry) and
//! from frenkel's own recess field map, never from simulator output. The
//! closed forms are derived in `docs/design/m3-conducting-path.md`.

use frenkel::fieldmap::conducting::{
    conducting_map, ConductingError, ConductingSolution, ConductingSpec, Terminal,
};
use frenkel::fieldmap::{field_map, FieldMapError, FieldMapSpec};
use frenkel::kinetics::one_over_e::OneOverE;
use frenkel::lattice::Lattice;
use frenkel::parameter::{Parameter, Source};
use frenkel::testing::assert_f64_bits_identical_across_threads;

const A0: f64 = 1.0e-9;
/// Leak conductivity of the intact dielectric in these tests, S/m. Only the
/// ratio to the channel value enters the field; the value is `assumed`.
const SIGMA_D: f64 = 1.0;

fn lattice(n: u32, layers: u32) -> Lattice {
    let p = |v, u| Parameter::new(v, u, Source::Assumed, None);
    let side = f64::from(n) * A0;
    Lattice::from_parameters(
        p(A0, "m"),
        p(side * side, "m^2"),
        p(f64::from(layers) * A0, "m"),
    )
    .unwrap()
}

fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs()
}

/// `sigma_c` in the cells where `channel(x, y, z)` holds, `SIGMA_D` elsewhere.
fn sigma_map(l: &Lattice, sigma_c: f64, channel: impl Fn(u32, u32, u32) -> bool) -> Vec<f64> {
    (0..l.cell_count())
        .map(|i| {
            let (x, y, z) = l.coords(i);
            if channel(x, y, z) {
                sigma_c
            } else {
                SIGMA_D
            }
        })
        .collect()
}

/// A one-cell-wide channel down the centre column, layers `0..depth`.
fn centre_channel(n: u32, layers: u32, depth: u32, ratio: f64, refine: u32) -> ConductingSpec {
    let l = lattice(n, layers);
    let c = n / 2;
    let sigma = sigma_map(&l, ratio * SIGMA_D, |x, y, z| x == c && y == c && z < depth);
    ConductingSpec::new(l, sigma, 1.0).with_refine(refine)
}

fn balance(sol: &ConductingSolution) -> f64 {
    let bottom = sol.current_into(Terminal::Bottom);
    (sol.current_into(Terminal::Top) + bottom).abs() / bottom.abs()
}

#[test]
fn bridging_channel_has_a_linear_drop_and_carries_v_over_r() {
    let (n, layers, m, v) = (5, 4, 2, 2.0);
    let l = lattice(n, layers);
    let sigma_c = 1.0e3;
    let sigma = sigma_map(&l, sigma_c, |x, y, _| x == 2 && y == 2);
    let sol = conducting_map(&ConductingSpec::new(l, sigma, v).with_refine(m)).unwrap();
    // Down the axis of the channel: phi = V (1 - z / d) at every fine node.
    let fz = (layers * m) as usize;
    for k in 0..=fz {
        let phi = sol.node_potential(5, 5, k).unwrap();
        let want = v * (1.0 - k as f64 / fz as f64);
        assert!((phi - want).abs() < 1e-12 * v, "k {k}: {phi} vs {want}");
    }
    // Parallel conductances: one channel cell and 24 dielectric cells per layer.
    let d = f64::from(layers) * A0;
    let g = (sigma_c + 24.0 * SIGMA_D) * A0 * A0 / d;
    assert!(rel(sol.current_into(Terminal::Bottom), v * g) < 1e-9);
    assert!(rel(-sol.current_into(Terminal::Top), v * g) < 1e-9);
    // The field is V/d everywhere, channel included.
    assert!(sol.fields().iter().all(|e| rel(*e, v / d) < 1e-9));
}

#[test]
fn full_width_channel_tip_field_matches_the_1d_series_stack() {
    // Layers 0..2 conduct (sigma_c), layers 2..4 are dielectric: a planar
    // tip, where E_d = V / (d_c sigma_d / sigma_c + d_d) exactly.
    let (n, layers, depth, m, v) = (3, 4, 2, 2, 1.0);
    let l = lattice(n, layers);
    let (d_c, d_d) = (f64::from(depth) * A0, f64::from(layers - depth) * A0);
    for ratio in [1.0, 10.0, 1.0e3, 1.0e6] {
        let sigma = sigma_map(&l, ratio * SIGMA_D, |_, _, z| z < depth);
        let sol = conducting_map(&ConductingSpec::new(l, sigma, v).with_refine(m)).unwrap();
        let e_d = v / (d_c / ratio + d_d);
        let e_c = e_d / ratio;
        for i in 0..l.cell_count() {
            let want = if l.coords(i).2 < depth { e_c } else { e_d };
            // Relative to E_d: in the channel the field is a small difference
            // of nearly equal potentials.
            assert!(
                (sol.field(i) - want).abs() < 1e-9 * e_d,
                "ratio {ratio}, cell {i}"
            );
        }
        let tip = sol.node_potential(1, 1, (depth * m) as usize).unwrap();
        assert!(rel(tip, v - e_c * d_c) < 1e-9, "ratio {ratio}: tip {tip}");
        let area = f64::from(n * n) * A0 * A0;
        assert!(rel(sol.current_into(Terminal::Bottom), SIGMA_D * e_d * area) < 1e-9);
        // Round-off in the terminal current grows as about 1e-16 ratio
        // (design note, "Usable ratio range").
        assert!(balance(&sol) < 1e-12 + 1e-14 * ratio, "ratio {ratio}");
    }
}

#[test]
fn large_ratio_recovers_the_equipotential_extension() {
    let (n, layers, depth, m) = (9, 4, 2, 2);
    let c = n / 2;
    let recess = (0..n * n)
        .map(|i| if i == c + n * c { depth } else { 0 })
        .collect();
    let reference = field_map(
        &FieldMapSpec::new(lattice(n, layers), vec![1.0; layers as usize], 1.0)
            .with_refine(m)
            .with_recess(recess),
    )
    .unwrap();
    let mut last = f64::INFINITY;
    for e in [2, 4, 6, 8, 10, 12, 16] {
        let ratio = 10f64.powi(e);
        let sol = conducting_map(&centre_channel(n, layers, depth, ratio, m)).unwrap();
        let err = (0..sol.lattice().cell_count())
            .filter_map(|i| reference.get(i).map(|r| rel(sol.field(i), r)))
            .fold(0.0, f64::max);
        // Measured: err = 12 / ratio for ratio <= 1e12 (design note table).
        assert!(err <= 20.0 / ratio + 1e-12, "ratio 1e{e}: {err}");
        assert!(err < last, "ratio 1e{e}: {err} after {last}");
        last = err;
        // The channel tip is at the electrode potential to the same order.
        let tip = sol.lattice().index(c, c, depth - 1).unwrap();
        assert!((sol.potential(tip) - 1.0).abs() < 20.0 / ratio + 1e-12);
        // Terminal currents balance only while sigma_c * (phi_top - phi_tip)
        // keeps its digits: ratio <= 1e10 (design note).
        if e <= 10 {
            assert!(balance(&sol) < 1e-6, "ratio 1e{e}: {}", balance(&sol));
        }
    }
}

#[test]
fn tip_field_converges_under_refinement() {
    // The cell under the tip of a channel with ratio 1e2; refine 1..4.
    let below = lattice(7, 4).index(3, 3, 2).unwrap();
    let values: Vec<f64> = (1..=4)
        .map(|m| {
            conducting_map(&centre_channel(7, 4, 2, 1.0e2, m))
                .unwrap()
                .field(below)
        })
        .collect();
    let diffs: Vec<f64> = values.windows(2).map(|w| (w[1] - w[0]).abs()).collect();
    assert!(diffs.windows(2).all(|d| d[1] < d[0]), "{values:?}");
    assert!(diffs[2] < 0.02 * values[3], "{values:?}");
}

#[test]
fn equal_conductivity_is_a_parallel_plate() {
    let sol = conducting_map(&centre_channel(4, 3, 2, 1.0, 1)).unwrap();
    let e = 1.0 / (3.0 * A0);
    assert!(sol.fields().iter().all(|f| rel(*f, e) < 1e-9));
}

#[test]
fn floating_island_sits_at_mid_potential_and_conserves_current() {
    // One conducting cell in the middle of five layers, touching neither
    // electrode. The discrete problem is symmetric under point inversion
    // through the centre, (x, y, z) -> (n - x, n - y, d - z) with
    // phi -> V - phi, which maps the six Kuhn tetrahedra onto themselves (a
    // plain z -> d - z mirror does not).
    let l = lattice(5, 5);
    let sigma = sigma_map(&l, 1.0e6, |x, y, z| (x, y, z) == (2, 2, 2));
    let sol = conducting_map(&ConductingSpec::new(l, sigma, 1.0).with_refine(2)).unwrap();
    let island = l.index(2, 2, 2).unwrap();
    // Exact by symmetry; the solve carries round-off of order 1e-16 ratio.
    assert!((sol.potential(island) - 0.5).abs() < 1e-9);
    assert!(sol.field(island) < 1e-5 * (1.0 / (5.0 * A0)));
    assert!(balance(&sol) < 1e-9, "{}", balance(&sol));
}

#[test]
fn dielectric_fields_feed_the_rate_law() {
    let spec = centre_channel(5, 3, 1, 1.0e3, 1);
    let sol = conducting_map(&spec).unwrap();
    let cells = sol.dielectric_fields(1.0e3 * SIGMA_D);
    let tip = spec.lattice.index(2, 2, 0).unwrap();
    assert_eq!(cells.get(tip), None);
    let rates = cells
        .rates(&OneOverE::new(2.0, 1.0e9, 3.0e9), 300.0)
        .unwrap();
    assert_eq!(rates.iter().filter(|r| r.is_none()).count(), 1);
    assert!(rates.iter().flatten().all(|r| *r > 0.0));
}

#[test]
fn invalid_specifications_are_rejected() {
    let ok = centre_channel(2, 2, 1, 10.0, 1);
    let mut short = ok.clone();
    short.sigma.pop();
    assert_eq!(
        conducting_map(&short).unwrap_err(),
        ConductingError::ConductivityCount { got: 7, cells: 8 }
    );
    for bad in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        let mut s = ok.clone();
        s.sigma[3] = bad;
        assert!(matches!(
            conducting_map(&s).unwrap_err(),
            ConductingError::BadConductivity { index: 3, .. }
        ));
    }
    assert_eq!(
        conducting_map(&ok.clone().with_refine(0)).unwrap_err(),
        ConductingError::FieldMap(FieldMapError::ZeroRefine)
    );
    let mut nan_v = ok;
    nan_v.voltage = f64::NAN;
    assert!(matches!(
        conducting_map(&nan_v).unwrap_err(),
        ConductingError::FieldMap(FieldMapError::BadVoltage(_))
    ));
}

#[test]
fn conducting_map_is_bit_identical_across_thread_counts() {
    let spec = centre_channel(8, 3, 2, 1.0e4, 2);
    let out = assert_f64_bits_identical_across_threads(|| {
        let sol = conducting_map(&spec).unwrap();
        let mut v = sol.fields().to_vec();
        v.extend((0..spec.lattice.cell_count()).map(|i| sol.potential(i)));
        v.push(sol.current_into(Terminal::Top));
        v.push(sol.current_into(Terminal::Bottom));
        v
    });
    assert!(out.iter().any(|v| *v > 0.0));
}
