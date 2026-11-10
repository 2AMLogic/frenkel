//! Gap geometries (`docs/design/m8-gaps.md`): length scaling, the spacing
//! distribution, the reduction to a uniform gap and lateral/vertical
//! agreement. Geometry, rate law and voltage are illustrative and `assumed`
//! (`docs/data-provenance.md`, "gap test inputs").

use frenkel::gap::{run, Gap, GapGeometry};
use frenkel::integrator;
use frenkel::lattice::NeighbourRule;
use frenkel::stack_validation::{power_law, rate_of, TEMPERATURE, VOLTAGE, Z_MAX};
use frenkel::stats::weibull::fit;

const A0: f64 = 1.0e-9;
/// Tile side in cells.
const TILE: u32 = 4;
const SAMPLES: u64 = 4000;

fn side() -> f64 {
    f64::from(TILE) * A0
}

/// Lateral gap of `tiles` tiles along the line.
fn lateral(spacing_cells: u32, tiles: u32, spread: f64) -> GapGeometry {
    GapGeometry::lateral(
        A0,
        f64::from(spacing_cells) * A0,
        f64::from(tiles) * side(),
        side(),
        TILE,
        spread,
    )
    .unwrap()
}

fn times(geometry: GapGeometry, seed: u64, samples: u64) -> Vec<f64> {
    let law = power_law();
    let gap = Gap::new(
        geometry,
        NeighbourRule::Face,
        &law,
        VOLTAGE,
        TEMPERATURE,
        f64::INFINITY,
    )
    .unwrap();
    let mut t: Vec<f64> = run(&gap, seed, 0, samples)
        .unwrap()
        .into_iter()
        .map(|s| s.t_bd.expect("no end time"))
        .collect();
    t.sort_by(f64::total_cmp);
    t
}

fn survival(sorted: &[f64], t: f64) -> f64 {
    1.0 - sorted.partition_point(|&x| x <= t) as f64 / sorted.len() as f64
}

fn se(s: f64, n: usize) -> f64 {
    (s * (1.0 - s) / n as f64).sqrt()
}

/// A one-cell gap breaks down at its first defect: exponential with rate
/// `n_tiles * columns * g(E)`, so doubling the length halves `eta` exactly.
#[test]
fn doubling_the_length_halves_eta_of_the_exact_one_cell_gap() {
    let g = rate_of(VOLTAGE / A0);
    let columns = f64::from(TILE * TILE);
    let mut etas = Vec::new();
    for (tiles, seed) in [(1u32, 373_001u64), (2, 373_002), (4, 373_003)] {
        let t = times(lateral(1, tiles, 0.0), seed, SAMPLES);
        let f = fit(&t, &[]).unwrap();
        let eta = 1.0 / (f64::from(tiles) * columns * g);
        assert!(
            f.eta_bounds.contains(eta),
            "{tiles} tiles: eta {eta}, fit {f:?}"
        );
        assert!(f.beta_bounds.contains(1.0), "{tiles} tiles: {f:?}");
        etas.push(f.eta);
    }
    assert!(etas[1] < etas[0] && etas[2] < etas[1]);
}

/// A 3-cell gap has no closed form; independent tiles still give
/// `S_n = S_1^n`, checked at seven quantiles against an independent run.
#[test]
fn survival_of_a_longer_gap_is_a_power_of_the_shorter() {
    let one = times(lateral(3, 1, 0.0), 373_011, SAMPLES);
    for (tiles, seed) in [(2u32, 373_012u64), (4, 373_013)] {
        let many = times(lateral(3, tiles, 0.0), seed, SAMPLES);
        let n = SAMPLES as usize;
        for q in [0.05, 0.1, 0.25, 0.5, 0.75, 0.9, 0.95] {
            let t = many[(q * n as f64) as usize];
            let (s_n, s_1) = (survival(&many, t), survival(&one, t));
            let predicted = s_1.powi(tiles as i32);
            let err = (se(s_n, n).powi(2)
                + (f64::from(tiles) * s_1.powi(tiles as i32 - 1) * se(s_1, n)).powi(2))
            .sqrt();
            let z = (s_n - predicted) / err;
            assert!(z.abs() < Z_MAX, "{tiles} tiles, q = {q}: z = {z}");
        }
    }
}

/// With a spread, one tile's survival is the mixture over its spacing
/// classes of the class survivals. The class weights are the frequencies of
/// the run's own spacing draws; the class survivals come from independent
/// uniform-gap runs.
#[test]
fn spread_gap_survival_is_the_mixture_of_the_spacing_classes() {
    let spread = 1.0 * A0;
    let geometry = lateral(4, 1, spread);
    let law = power_law();
    let gap = Gap::new(
        geometry,
        NeighbourRule::Face,
        &law,
        VOLTAGE,
        TEMPERATURE,
        f64::INFINITY,
    )
    .unwrap();
    let samples = run(&gap, 373_021, 0, 8000).unwrap();
    let n = samples.len();
    let mut t_spread: Vec<f64> = samples.iter().map(|s| s.t_bd.unwrap()).collect();
    t_spread.sort_by(f64::total_cmp);
    let mut counts = vec![0usize; geometry.max_cells() as usize + 1];
    for s in &samples {
        counts[s.spacing_cells[0] as usize] += 1;
    }
    // Classes with weight, each with its own independent uniform run.
    let classes: Vec<(f64, Vec<f64>)> = (1..=geometry.max_cells())
        .filter(|&m| counts[m as usize] >= 40)
        .map(|m| {
            (
                counts[m as usize] as f64 / n as f64,
                times(lateral(m, 1, 0.0), 373_100 + u64::from(m), 4000),
            )
        })
        .collect();
    let wsum: f64 = classes.iter().map(|c| c.0).sum();
    assert!(wsum > 0.99, "classes cover {wsum}");
    for q in [0.05, 0.1, 0.25, 0.5, 0.75, 0.9, 0.95] {
        let t = t_spread[(q * n as f64) as usize];
        let s_spread = survival(&t_spread, t);
        let predicted: f64 = classes
            .iter()
            .map(|(w, ts)| w * survival(ts, t))
            .sum::<f64>()
            / wsum;
        let var_pred: f64 = classes
            .iter()
            .map(|(w, ts)| (w * se(survival(ts, t), ts.len())).powi(2))
            .sum();
        let z = (s_spread - predicted) / (se(s_spread, n).powi(2) + var_pred).sqrt();
        assert!(z.abs() < Z_MAX, "q = {q}: z = {z}");
    }
}

/// The effect of the spread on the characteristic life and the slope of a
/// 4-tile gap (figures in `docs/design/m8-gaps.md`, section 4).
#[test]
fn spacing_spread_shortens_life_and_lowers_the_slope() {
    let mut prev: Option<(f64, f64)> = None;
    for (i, spread_cells) in [0.0, 0.5, 1.0].into_iter().enumerate() {
        let t = times(
            lateral(4, 4, spread_cells * A0),
            373_031 + i as u64,
            SAMPLES,
        );
        let f = fit(&t, &[]).unwrap();
        let t63 = f.eta;
        eprintln!(
            "spread {spread_cells} cells: eta {t63:e} beta {:.3} {:?}",
            f.beta, f.beta_bounds
        );
        if let Some((p_eta, p_beta)) = prev {
            assert!(t63 < p_eta, "eta {t63} not below {p_eta}");
            assert!(f.beta < p_beta, "beta {} not below {p_beta}", f.beta);
        }
        prev = Some((t63, f.beta));
    }
}

/// Zero spread on one tile is the plain integrator run on the same lattice.
#[test]
fn zero_spread_one_tile_is_the_plain_integrator_run() {
    let law = power_law();
    let geometry = lateral(3, 1, 0.0);
    let gap = Gap::new(
        geometry,
        NeighbourRule::Face,
        &law,
        VOLTAGE,
        TEMPERATURE,
        f64::INFINITY,
    )
    .unwrap();
    let got = run(&gap, 373_041, 0, 200).unwrap();
    let problems = gap.problems().unwrap();
    let want = integrator::run(&problems[2], 373_041, 0, 200).unwrap();
    for (g, w) in got.iter().zip(&want) {
        assert_eq!(g.t_bd.map(f64::to_bits), w.t_bd.map(f64::to_bits));
    }
}

/// A vertical gap of the same spacing and area has the same field (the 1-D
/// solution of one layer is `V / s`) and the same samples.
#[test]
fn vertical_gap_matches_the_lateral_gap_of_equal_facing_area() {
    let law = power_law();
    let lat = lateral(3, 2, 0.0);
    let vert = GapGeometry::vertical(A0, 3.0 * A0, 2.0 * side() * side(), 7.5, TILE, 0.0).unwrap();
    assert_eq!(vert.tiles(), 2);
    let mk = |g| {
        Gap::new(
            g,
            NeighbourRule::Face,
            &law,
            VOLTAGE,
            TEMPERATURE,
            f64::INFINITY,
        )
        .unwrap()
    };
    let (gl, gv) = (mk(lat), mk(vert));
    let e = gv.field_of(3).unwrap();
    assert!((e - VOLTAGE / (3.0 * A0)).abs() < 1e-6 * e, "field {e}");
    let a = run(&gl, 373_051, 0, 100).unwrap();
    let b = run(&gv, 373_051, 0, 100).unwrap();
    for (x, y) in a.iter().zip(&b) {
        assert_eq!(x.t_bd.map(f64::to_bits), y.t_bd.map(f64::to_bits));
    }
}
