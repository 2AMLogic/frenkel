//! The two-layer weakest-link Monte Carlo against the product rule
//! `S_stack(t) = prod_i S_i(t)` (`docs/design/m8-stacks.md`, section 3).
//!
//! The reference is built from independent pieces, never from the stack's own
//! layer samples:
//!
//! - a layer one cell thick breaks down at its first defect, so its survival
//!   is exact: `S(t) = exp(-N g t)` for `N` columns and a constant per-cell
//!   rate `g` (section 4 of the note);
//! - a thicker layer has no closed form here (the column model of
//!   `docs/validation/percolation.md` is a bound), so its survival is that of
//!   a single-layer Monte Carlo under a **different seed** (a second,
//!   independent run of the integrator on the same layer).
//!
//! The rate law is a test stub, `rate = (E / 1 GV/m)^n` per second: a power
//! law in the field, not a physics model. Every number here is illustrative
//! and `assumed` (`docs/data-provenance.md`, "stack test inputs").

mod common;

use common::{lattice, p};
use frenkel::integrator;
use frenkel::kinetics::{Drive, DriveKind, GenerationRate, NamedParameter, Validity};
use frenkel::lattice::NeighbourRule;
use frenkel::stack::{run, Stack, StackLayer};
use frenkel::stats::weibull::{fit, weibull_plot};

const EXPONENT: f64 = 4.0;
const VOLTAGE: f64 = 5.0;
const TEMPERATURE: f64 = 300.0;
const SIDE: u32 = 6;
const SAMPLES: u64 = 4000;
const STACK_SEED: u64 = 212_001;
const LAYER_SEED: u64 = 212_002;
/// Largest accepted |z| of a survival difference, in standard errors.
const Z_MAX: f64 = 4.0;

struct PowerLaw {
    params: [NamedParameter; 1],
}

impl PowerLaw {
    fn new() -> Self {
        Self {
            params: [NamedParameter {
                name: "lambda_ref",
                parameter: p(1.0, "1/s"),
            }],
        }
    }
}

fn rate_of(field: f64) -> f64 {
    (field / 1.0e9).powf(EXPONENT)
}

impl GenerationRate for PowerLaw {
    fn name(&self) -> &'static str {
        "field power-law stub"
    }
    fn drive_kind(&self) -> DriveKind {
        DriveKind::Field
    }
    fn rate(&self, d: &Drive) -> f64 {
        rate_of(d.field.expect("checked"))
    }
    fn is_separable(&self) -> bool {
        true
    }
    fn parameters(&self) -> &[NamedParameter] {
        &self.params
    }
    fn validity(&self) -> Validity {
        Validity::UNBOUNDED
    }
}

/// A thin layer of 1 cell (permittivity 8) on a layer of 4 cells (4).
fn bilayer() -> [StackLayer; 2] {
    [
        StackLayer {
            lattice: lattice(SIDE, 1),
            eps_r: 8.0,
        },
        StackLayer {
            lattice: lattice(SIDE, 4),
            eps_r: 4.0,
        },
    ]
}

fn survival(sorted: &[f64], t: f64) -> f64 {
    let below = sorted.partition_point(|&x| x <= t);
    1.0 - below as f64 / sorted.len() as f64
}

fn se(s: f64, n: usize) -> f64 {
    (s * (1.0 - s) / n as f64).sqrt()
}

/// Least-squares slope of `y` on `x`.
fn slope(pts: &[(f64, f64)]) -> f64 {
    let n = pts.len() as f64;
    let mx = pts.iter().map(|q| q.0).sum::<f64>() / n;
    let my = pts.iter().map(|q| q.1).sum::<f64>() / n;
    let sxy: f64 = pts.iter().map(|q| (q.0 - mx) * (q.1 - my)).sum();
    let sxx: f64 = pts.iter().map(|q| (q.0 - mx).powi(2)).sum();
    sxy / sxx
}

struct Bilayer {
    /// Sorted stack `t_BD`.
    stack: Vec<f64>,
    /// Sorted `t_BD` of the second, independent run of the thick layer.
    thick: Vec<f64>,
    /// `N g` of the thin layer: its survival is `exp(-lambda_a t)`.
    lambda_a: f64,
}

fn bilayer_run() -> Bilayer {
    let law = PowerLaw::new();
    let layers = bilayer();
    let stack = Stack::new(
        &layers,
        NeighbourRule::Face,
        &law,
        VOLTAGE,
        TEMPERATURE,
        f64::INFINITY,
    )
    .unwrap();
    let lambda_a = f64::from(SIDE * SIDE) * rate_of(stack.layer_fields()[0]);
    let mut t_stack: Vec<f64> = run(&stack, STACK_SEED, 0, SAMPLES)
        .unwrap()
        .into_iter()
        .map(|s| s.t_bd.expect("no end time: every sample breaks down"))
        .collect();
    t_stack.sort_by(f64::total_cmp);
    let problems = stack.problems().unwrap();
    let mut t_thick: Vec<f64> = integrator::run(&problems[1], LAYER_SEED, 0, SAMPLES)
        .unwrap()
        .into_iter()
        .map(|s| s.t_bd.expect("breaks down"))
        .collect();
    t_thick.sort_by(f64::total_cmp);
    Bilayer {
        stack: t_stack,
        thick: t_thick,
        lambda_a,
    }
}

#[test]
fn stack_survival_is_the_product_of_the_layer_survivals() {
    let b = bilayer_run();
    let n = SAMPLES as usize;
    for q in [0.05, 0.1, 0.25, 0.5, 0.75, 0.9, 0.95] {
        let t = b.stack[(q * n as f64) as usize];
        let s_stack = survival(&b.stack, t);
        let s_a = (-b.lambda_a * t).exp();
        let s_b = survival(&b.thick, t);
        let predicted = s_a * s_b;
        // The thin layer is exact; the thick one carries its own error.
        let err = (se(s_stack, n).powi(2) + (s_a * se(s_b, n)).powi(2)).sqrt();
        let z = (s_stack - predicted) / err;
        assert!(
            z.abs() < Z_MAX,
            "q = {q}: stack {s_stack}, product {predicted}, z = {z}"
        );
    }
}

#[test]
fn the_bilayer_weibull_plot_is_curved_as_the_product_rule_says() {
    let b = bilayer_run();
    let n = SAMPLES as usize;
    let plot = weibull_plot(&b.stack, &[]).unwrap();
    // y = ln(-ln(1 - F)) at the plotted points, and the product-rule
    // prediction at the same times: ln Lambda_a + Lambda_b combined as
    // ln(-ln(S_a S_b)) = ln(lambda_a t - ln S_b).
    let mut low = Vec::new();
    let mut high = Vec::new();
    let mut low_pred = Vec::new();
    let mut high_pred = Vec::new();
    for pt in &plot {
        let (f, y) = (pt.f.unwrap(), pt.ln_neg_ln_1mf.unwrap());
        let s_b = survival(&b.thick, pt.x);
        if s_b <= 0.0 {
            continue;
        }
        let y_pred = (b.lambda_a * pt.x - s_b.ln()).ln();
        if (0.02..=0.2).contains(&f) {
            low.push((pt.ln_x, y));
            low_pred.push((pt.ln_x, y_pred));
        } else if (0.8..=0.98).contains(&f) {
            high.push((pt.ln_x, y));
            high_pred.push((pt.ln_x, y_pred));
        }
    }
    assert!(low.len() > n / 10 && high.len() > n / 10);
    let (s_lo, s_hi) = (slope(&low), slope(&high));
    let (p_lo, p_hi) = (slope(&low_pred), slope(&high_pred));
    println!("slopes: low {s_lo} (pred {p_lo}), high {s_hi} (pred {p_hi})");
    // Curvature: a straight Weibull line would have equal slopes. The thin
    // layer alone has slope 1; the thick layer is steeper, and the stack
    // goes from one towards the other.
    assert!(s_hi - s_lo > CURVATURE_MIN, "low {s_lo}, high {s_hi}");
    assert!(
        p_hi - p_lo > CURVATURE_MIN,
        "predicted low {p_lo}, high {p_hi}"
    );
    assert!((s_lo - p_lo).abs() < SLOPE_TOL, "low {s_lo} vs {p_lo}");
    assert!((s_hi - p_hi).abs() < SLOPE_TOL, "high {s_hi} vs {p_hi}");
}

/// Smallest accepted rise of the plot slope from the 2-20 % to the 80-98 %
/// range of the failures.
const CURVATURE_MIN: f64 = 1.0;
/// Largest accepted difference between measured and predicted plot slope.
const SLOPE_TOL: f64 = 0.15;

#[test]
fn equal_layers_keep_the_slope_and_scale_eta_by_the_product_rule() {
    // Two identical one-cell layers carry the same field and each breaks
    // down at its first defect, so the stack is exponential (beta = 1) with
    // rate 2 N g: eta = 1 / (2 N g), half the single layer's.
    let law = PowerLaw::new();
    let one = StackLayer {
        lattice: lattice(SIDE, 1),
        eps_r: 8.0,
    };
    let stack = Stack::new(
        &[one, one],
        NeighbourRule::Face,
        &law,
        VOLTAGE,
        TEMPERATURE,
        f64::INFINITY,
    )
    .unwrap();
    let g = rate_of(stack.layer_fields()[0]);
    assert_eq!(g.to_bits(), rate_of(stack.layer_fields()[1]).to_bits());
    let eta_single = 1.0 / (f64::from(SIDE * SIDE) * g);
    let t: Vec<f64> = run(&stack, STACK_SEED, 0, SAMPLES)
        .unwrap()
        .into_iter()
        .map(|s| s.t_bd.unwrap())
        .collect();
    let f = fit(&t, &[]).unwrap();
    assert!(f.beta_bounds.contains(1.0), "beta {:?}", f.beta_bounds);
    assert!(
        f.eta_bounds.contains(eta_single / 2.0),
        "eta {:?} vs {}",
        f.eta_bounds,
        eta_single / 2.0
    );
    assert!(!f.eta_bounds.contains(eta_single));
}

#[test]
fn a_layer_that_does_not_break_down_censors_correctly() {
    // End the stress inside the distribution: some samples break down in
    // some layer, some in none.
    let law = PowerLaw::new();
    let layers = bilayer();
    let end = 0.25;
    let stack = Stack::new(
        &layers,
        NeighbourRule::Face,
        &law,
        VOLTAGE,
        TEMPERATURE,
        end,
    )
    .unwrap();
    let rs = run(&stack, STACK_SEED, 0, 500).unwrap();
    let (mut censored, mut broke) = (0, 0);
    for s in &rs {
        let times: Vec<f64> = s.layer_results.iter().filter_map(|r| r.t_bd).collect();
        assert!(times.iter().all(|&t| t <= end));
        match s.t_bd {
            None => {
                assert!(times.is_empty() && s.layer.is_none());
                censored += 1;
            }
            Some(t) => {
                assert_eq!(
                    t.to_bits(),
                    times
                        .iter()
                        .copied()
                        .fold(f64::INFINITY, f64::min)
                        .to_bits()
                );
                assert_eq!(s.layer_results[s.layer.unwrap()].t_bd, Some(t));
                broke += 1;
            }
        }
    }
    assert!(
        censored > 0 && broke > 0,
        "{censored} censored, {broke} broke"
    );
}

#[test]
fn a_one_layer_stack_is_the_plain_integrator_run() {
    let law = PowerLaw::new();
    let layers = [StackLayer {
        lattice: lattice(SIDE, 4),
        eps_r: 4.0,
    }];
    let stack = Stack::new(
        &layers,
        NeighbourRule::Face,
        &law,
        VOLTAGE,
        TEMPERATURE,
        f64::INFINITY,
    )
    .unwrap();
    let a = run(&stack, STACK_SEED, 0, 200).unwrap();
    let problems = stack.problems().unwrap();
    let b = integrator::run(&problems[0], STACK_SEED, 0, 200).unwrap();
    for (x, y) in a.iter().zip(&b) {
        assert_eq!(x.t_bd.unwrap().to_bits(), y.t_bd.unwrap().to_bits());
        assert_eq!(x.layer_results[0], *y);
    }
}
