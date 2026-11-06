//! Analytic checks of the M2 time integrator (`frenkel::integrator`).
//!
//! The reference formulas are textbook order statistics of independent
//! exponentials; no paper value is used. With `K` cells of constant rate `λ`
//! the defect times are iid `Exp(λ)`, so
//!
//! - one layer (`nz = 1`): the first defect breaks down, `t_BD ~ Exp(Kλ)`,
//!   a Weibull with `β = 1`, `η = 1/(Kλ)`;
//! - `nz > 1`: `t_BD` is the `k`-th smallest defect time, and given `k`,
//!   `λ t_BD = Σ_{j<k} X_j/(K - j)` with iid unit exponentials `X_j`, so
//!   `E[λ t_BD | k] = Σ_{j<k} 1/(K - j)` and `Var = Σ_{j<k} 1/(K - j)²`;
//! - a ramp `g(t) = λ (t/t0)^p` with `nz = 1`: `P(t_BD > t) = exp(-K Γ(t))`
//!   with `Γ = λ t0 (t/t0)^{p+1}/(p+1)`, a Weibull with `β = p + 1`.
//!
//! Every constant here is illustrative and `assumed` (`a0` = 1 nm,
//! `λ_ref`, `E_ref`, `G`, `t0`); see `docs/data-provenance.md`.

use frenkel::integrator::{
    run, run_sample_with_events, variate, ConstantStress, Path, Problem, Stress,
};
use frenkel::kinetics::one_over_e::OneOverE;
use frenkel::kinetics::{Drive, DriveKind, GenerationRate, NamedParameter, Validity};
use frenkel::lattice::{Lattice, NeighbourRule};
use frenkel::parameter::{Parameter, Source};
use frenkel::stats::weibull::fit;

const LAMBDA: f64 = 0.5;
const E_REF: f64 = 1.0e9;

fn lattice(lateral: u32, layers: u32) -> Lattice {
    let a0 = 1.0e-9;
    let side = f64::from(lateral) * a0;
    Lattice::from_parameters(
        Parameter::new(a0, "m", Source::Assumed, None),
        Parameter::new(side * side, "m^2", Source::Assumed, None),
        Parameter::new(f64::from(layers) * a0, "m", Source::Assumed, None),
    )
    .unwrap()
}

/// The 1/E law at its reference field: rate exactly `LAMBDA`.
fn one_over_e() -> OneOverE {
    OneOverE::new(LAMBDA, E_REF, 5.0e9)
}

fn constant() -> ConstantStress {
    ConstantStress(
        Drive::new(300.0)
            .with_field(E_REF)
            .with_current_density(1.0),
    )
}

fn t_bd(results: &[frenkel::integrator::SampleResult]) -> Vec<f64> {
    results.iter().map(|r| r.t_bd.unwrap()).collect()
}

#[test]
fn one_layer_constant_stress_is_exponential_with_rate_k_lambda() {
    let law = one_over_e();
    assert_eq!(law.rate(&constant().0), LAMBDA);
    let l = lattice(8, 1);
    let k = f64::from(l.cell_count());
    let s = constant();
    let gamma = |t: f64| LAMBDA * t;
    let closed = Problem::new(l, NeighbourRule::Face, &law, &s)
        .unwrap()
        .with_cumulative(&gamma);
    let quad = Problem::new(l, NeighbourRule::Face, &law, &s).unwrap();
    assert_eq!(closed.path(), Path::TimeChange);
    let n = 4000;
    let a = run(&closed, 11, 0, n).unwrap();
    let b = run(&quad, 11, 0, n).unwrap();
    for (x, y) in a.iter().zip(&b) {
        assert_eq!(x.defects, 1);
        assert_eq!(x.last_defect, y.last_defect);
        let (tx, ty) = (x.t_bd.unwrap(), y.t_bd.unwrap());
        assert!((tx - ty).abs() <= 1e-12 * tx, "{tx} vs {ty}");
        // Q_BD = J t_BD with J = 1 A/m^2.
        assert!((x.q_bd.unwrap() - tx).abs() <= 1e-12 * tx);
        assert!(!x.time_calibrated);
    }
    let t = t_bd(&a);
    #[allow(clippy::cast_precision_loss)]
    let nf = n as f64;
    let mean = t.iter().sum::<f64>() / nf;
    let mu = 1.0 / (k * LAMBDA);
    // Exp: sd = mean, so the standard error of the mean is mu / sqrt(n).
    let z = (mean - mu) / (mu / nf.sqrt());
    assert!(z.abs() < 4.0, "z = {z}, mean {mean}, expected {mu}");
    let f = fit(&t, &[]).unwrap();
    assert!(f.beta_bounds.contains(1.0), "beta {:?}", f.beta_bounds);
    assert!(f.eta_bounds.contains(mu), "eta {:?} vs {mu}", f.eta_bounds);
}

fn harmonic_tail(cells: u32, k: u32) -> (f64, f64) {
    (0..k).fold((0.0, 0.0), |(m, v), j| {
        let r = 1.0 / f64::from(cells - j);
        (m + r, v + r * r)
    })
}

#[test]
fn many_layers_t_bd_is_the_kth_order_statistic() {
    let law = one_over_e();
    let l = lattice(4, 3);
    let cells = l.cell_count();
    let s = constant();
    let gamma = |t: f64| LAMBDA * t;
    let p = Problem::new(l, NeighbourRule::Face, &law, &s)
        .unwrap()
        .with_cumulative(&gamma);
    let seed = 5;
    // Exactly the k-th smallest tau_i = E_(k) / lambda, with events in order.
    for sample in 0..50 {
        let (r, events) = run_sample_with_events(&p, seed, sample);
        let mut e: Vec<f64> = (0..cells).map(|c| variate(seed, sample, c)).collect();
        e.sort_unstable_by(f64::total_cmp);
        let k = r.defects as usize;
        assert_eq!(events.len(), k);
        let t = r.t_bd.unwrap();
        let expected = e[k - 1] / LAMBDA;
        assert!(
            (t - expected).abs() <= 1e-12 * expected,
            "{t} vs {expected}"
        );
        assert_eq!(events.last().unwrap().time, t);
        assert_eq!(events.last().unwrap().cell, r.last_defect.unwrap());
        assert!(events.windows(2).all(|w| w[0].time <= w[1].time));
    }
    // E[lambda t_BD | k] = sum_{j<k} 1/(K - j): mean standardized residual.
    let n = 3000;
    let results = run(&p, seed, 0, n).unwrap();
    let mut zsum = 0.0;
    for r in &results {
        let (m, v) = harmonic_tail(cells, r.defects);
        zsum += (LAMBDA * r.t_bd.unwrap() - m) / v.sqrt();
    }
    #[allow(clippy::cast_precision_loss)]
    let nf = n as f64;
    let z = zsum / nf.sqrt();
    assert!(z.abs() < 4.0, "z = {z}");
}

/// rate = λ (V / V0)^p: under `V = V0 t / t0` this is `g = λ (t/t0)^p`.
struct PowerOfVoltage {
    p: f64,
    params: [NamedParameter; 1],
}

impl PowerOfVoltage {
    fn new(p: f64) -> Self {
        Self {
            p,
            params: [NamedParameter {
                name: "lambda_ref",
                parameter: Parameter::new(LAMBDA, "1/s", Source::Assumed, None),
            }],
        }
    }
}

impl GenerationRate for PowerOfVoltage {
    fn name(&self) -> &'static str {
        "power-of-voltage"
    }
    fn drive_kind(&self) -> DriveKind {
        DriveKind::Voltage
    }
    fn rate(&self, drive: &Drive) -> f64 {
        LAMBDA * drive.voltage.unwrap().powf(self.p)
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

const T0: f64 = 2.0;

/// `V = t / t0` (V0 = 1 V), with a constant 3 A/m^2.
struct Ramp;

impl Stress for Ramp {
    fn drive(&self, t: f64, _: u32) -> Drive {
        Drive::new(300.0)
            .with_voltage(t / T0)
            .with_current_density(3.0)
    }
    fn is_piecewise_constant(&self) -> bool {
        false
    }
}

#[test]
fn ramp_gives_weibull_slope_p_plus_one() {
    let l = lattice(8, 1);
    let k = f64::from(l.cell_count());
    for p in [1.0, 2.0] {
        let law = PowerOfVoltage::new(p);
        let gamma = move |t: f64| LAMBDA * T0 * (t / T0).powf(p + 1.0) / (p + 1.0);
        let closed = Problem::new(l, NeighbourRule::Face, &law, &Ramp)
            .unwrap()
            .with_cumulative(&gamma);
        let quad = Problem::new(l, NeighbourRule::Face, &law, &Ramp).unwrap();
        let a = run(&closed, 3, 0, 3000).unwrap();
        let b = run(&quad, 3, 0, 300).unwrap();
        for (x, y) in a.iter().zip(&b) {
            let (tx, ty) = (x.t_bd.unwrap(), y.t_bd.unwrap());
            assert!((tx - ty).abs() <= 1e-11 * tx, "p {p}: {tx} vs {ty}");
            assert!((x.q_bd.unwrap() - 3.0 * tx).abs() <= 1e-12 * tx);
        }
        let f = fit(&t_bd(&a), &[]).unwrap();
        let beta = p + 1.0;
        // K Γ(η) = 1.
        let eta = T0 * ((p + 1.0) / (k * LAMBDA * T0)).powf(1.0 / (p + 1.0));
        assert!(f.beta_bounds.contains(beta), "p {p}: {:?}", f.beta_bounds);
        assert!(
            f.eta_bounds.contains(eta),
            "p {p}: {:?} vs {eta}",
            f.eta_bounds
        );
    }
}

#[test]
fn fractional_ramp_quadrature_matches_closed_form() {
    let l = lattice(4, 2);
    let p = 1.5;
    let law = PowerOfVoltage::new(p);
    let gamma = move |t: f64| LAMBDA * T0 * (t / T0).powf(p + 1.0) / (p + 1.0);
    let closed = Problem::new(l, NeighbourRule::Face, &law, &Ramp)
        .unwrap()
        .with_cumulative(&gamma);
    let quad = Problem::new(l, NeighbourRule::Face, &law, &Ramp).unwrap();
    let a = run(&closed, 9, 0, 200).unwrap();
    let b = run(&quad, 9, 0, 200).unwrap();
    for (x, y) in a.iter().zip(&b) {
        assert_eq!(x.defects, y.defects);
        let (tx, ty) = (x.t_bd.unwrap(), y.t_bd.unwrap());
        assert!((tx - ty).abs() <= 1e-9 * tx, "{tx} vs {ty}");
    }
}

/// A current-driven synthetic rate, flagged not separable:
/// `rate = λ J / J_ref`.
struct CurrentDriven {
    params: [NamedParameter; 1],
}

impl CurrentDriven {
    fn new() -> Self {
        Self {
            params: [NamedParameter {
                name: "lambda_ref",
                parameter: Parameter::new(LAMBDA, "1/s", Source::Assumed, None),
            }],
        }
    }
}

impl GenerationRate for CurrentDriven {
    fn name(&self) -> &'static str {
        "current-driven"
    }
    fn drive_kind(&self) -> DriveKind {
        DriveKind::FieldAndCurrent
    }
    fn rate(&self, drive: &Drive) -> f64 {
        LAMBDA * drive.current_density.unwrap()
    }
    fn is_separable(&self) -> bool {
        false
    }
    fn parameters(&self) -> &[NamedParameter] {
        &self.params
    }
    fn validity(&self) -> Validity {
        Validity::UNBOUNDED
    }
}

/// The current rises with the defect count: `J = 1 + 4 n / K` A/m^2.
struct Feedback {
    cells: u32,
}

impl Stress for Feedback {
    fn drive(&self, _t: f64, defects: u32) -> Drive {
        Drive::new(300.0)
            .with_field(E_REF)
            .with_current_density(1.0 + 4.0 * f64::from(defects) / f64::from(self.cells))
    }
    fn is_state_dependent(&self) -> bool {
        true
    }
    fn is_piecewise_constant(&self) -> bool {
        true
    }
}

/// Brute-force Gibson–Bruck reference: every vacant cell keeps an explicit
/// putative time; after each event every cell is recomputed (rescaled to the
/// new rate) and the minimum `(time, cell)` is the next event.
fn brute_force(
    l: Lattice,
    law: &dyn GenerationRate,
    stress: &dyn Stress,
    seed: u64,
    sample: u32,
) -> (Vec<u32>, f64, f64) {
    let cells = l.cell_count();
    let mut detector = frenkel::percolation::Detector::new(l, NeighbourRule::Face);
    let mut t = 0.0;
    let mut q = 0.0;
    let mut n = 0;
    let mut r = law.rate(&stress.drive(0.0, 0));
    let mut tau: Vec<Option<f64>> = (0..cells)
        .map(|c| Some(variate(seed, sample, c) / r))
        .collect();
    let mut order = Vec::new();
    loop {
        let (cell, next) = tau
            .iter()
            .enumerate()
            .filter_map(|(c, x)| x.map(|x| (c, x)))
            .min_by(|a, b| a.1.total_cmp(&b.1).then(a.0.cmp(&b.0)))
            .unwrap();
        let j = stress.drive(t, n).current_density.unwrap();
        q += j * (next - t);
        t = next;
        tau[cell] = None;
        let cell = u32::try_from(cell).unwrap();
        order.push(cell);
        n += 1;
        if detector.add(cell) {
            return (order, t, q);
        }
        let r_new = law.rate(&stress.drive(t, n));
        for x in tau.iter_mut().flatten() {
            *x = t + (r / r_new) * (*x - t);
        }
        r = r_new;
    }
}

#[test]
fn next_reaction_matches_brute_force_reference() {
    let l = lattice(4, 3);
    let law = CurrentDriven::new();
    let s = Feedback {
        cells: l.cell_count(),
    };
    let p = Problem::new(l, NeighbourRule::Face, &law, &s).unwrap();
    assert_eq!(p.path(), Path::NextReaction);
    for sample in 0..40 {
        let (r, events) = run_sample_with_events(&p, 21, sample);
        let (order, t, q) = brute_force(l, &law, &s, 21, sample);
        let cells: Vec<u32> = events.iter().map(|e| e.cell).collect();
        assert_eq!(cells, order, "sample {sample}");
        let tr = r.t_bd.unwrap();
        assert!((tr - t).abs() <= 1e-12 * t, "{tr} vs {t}");
        assert!((r.q_bd.unwrap() - q).abs() <= 1e-12 * q);
    }
}

#[test]
fn non_separable_flag_at_constant_drive_reproduces_the_time_change() {
    struct Unflagged(OneOverE);
    impl GenerationRate for Unflagged {
        fn name(&self) -> &'static str {
            "one-over-e-unflagged"
        }
        fn drive_kind(&self) -> DriveKind {
            self.0.drive_kind()
        }
        fn rate(&self, drive: &Drive) -> f64 {
            self.0.rate(drive)
        }
        fn is_separable(&self) -> bool {
            false
        }
        fn parameters(&self) -> &[NamedParameter] {
            self.0.parameters()
        }
        fn validity(&self) -> Validity {
            self.0.validity()
        }
    }
    let l = lattice(4, 4);
    let s = constant();
    let sep_law = one_over_e();
    let nr_law = Unflagged(one_over_e());
    let sep = Problem::new(l, NeighbourRule::Face, &sep_law, &s).unwrap();
    let nr = Problem::new(l, NeighbourRule::Face, &nr_law, &s).unwrap();
    assert_eq!(sep.path(), Path::TimeChange);
    assert_eq!(nr.path(), Path::NextReaction);
    for sample in 0..40 {
        let (a, ea) = run_sample_with_events(&sep, 8, sample);
        let (b, eb) = run_sample_with_events(&nr, 8, sample);
        let ca: Vec<u32> = ea.iter().map(|e| e.cell).collect();
        let cb: Vec<u32> = eb.iter().map(|e| e.cell).collect();
        assert_eq!(ca, cb);
        assert_eq!(a.defects, b.defects);
        let (ta, tb) = (a.t_bd.unwrap(), b.t_bd.unwrap());
        assert!((ta - tb).abs() <= 1e-11 * ta, "{ta} vs {tb}");
        assert!((a.q_bd.unwrap() - b.q_bd.unwrap()).abs() <= 1e-11 * ta);
    }
}

#[test]
fn hydrogen_release_at_zero_current_does_not_break_down() {
    use frenkel::kinetics::hydrogen_release::HydrogenRelease;
    let law = HydrogenRelease::new();
    let l = lattice(3, 2); // t_ox = 2 nm, inside the law's 1.4-3 nm
    let s = ConstantStress(
        Drive::new(413.15)
            .with_voltage(2.5)
            .with_current_density(0.0),
    );
    let p = Problem::new(l, NeighbourRule::Face, &law, &s).unwrap();
    assert_eq!(p.path(), Path::NextReaction);
    let r = run(&p, 0, 0, 4).unwrap();
    assert!(r.iter().all(|r| r.t_bd.is_none() && r.defects == 0));
    // J = 0 is below the law's validated current range: reported.
    assert!(!r[0].out_of_range.is_empty());
    // At a constant current in range the rate is constant: Q_BD = J t_BD.
    let s = ConstantStress(
        Drive::new(413.15)
            .with_voltage(2.5)
            .with_current_density(1.0e4),
    );
    let p = Problem::new(l, NeighbourRule::Face, &law, &s).unwrap();
    for r in run(&p, 0, 0, 20).unwrap() {
        let t = r.t_bd.unwrap();
        assert!((r.q_bd.unwrap() - 1.0e4 * t).abs() <= 1e-12 * 1.0e4 * t);
        assert!(r.out_of_range.is_empty(), "{:?}", r.out_of_range);
    }
}
