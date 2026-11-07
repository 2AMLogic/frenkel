//! The M2 integrator under a static per-cell temperature (issue #66).
//!
//! References, all computed in the test:
//!
//! - a brute-force per-cell reference: every vacant cell keeps its own rate
//!   `law.rate(drive(t, n) at T_i)` and its own unconsumed hazard, and the
//!   whole lattice is advanced to the next event or breakpoint (the
//!   reference of `integrator_analytic.rs`, extended to per-cell rates);
//! - the weighted key order `(E_i / h_i, i)` from the variates;
//! - the textbook minimum of independent exponentials: with one layer the
//!   first defect breaks down and `t_BD ~ Exp(g Σ h_i)`.
//!
//! The temperature profile, geometry, voltages and fields are illustrative
//! and `assumed` (`docs/data-provenance.md`, "thermal coupling test inputs").

use frenkel::constants::BOLTZMANN;
use frenkel::integrator::{
    run, run_sample, run_sample_with_events, variate, ConstantStress, Event, IntegratorError, Path,
    Problem, SampleResult, Stress, BOUND_BINS, CUMULATIVE_REL_TOL,
};
use frenkel::kinetics::hydrogen_release::HydrogenRelease;
use frenkel::kinetics::one_over_e::OneOverE;
use frenkel::kinetics::power_law::PowerLaw;
use frenkel::kinetics::thermochemical_e::ThermochemicalE;
use frenkel::kinetics::{Drive, GenerationRate, Quantity, TemperatureScaling};
use frenkel::lattice::{Lattice, NeighbourRule};
use frenkel::parameter::{Parameter, Source};
use frenkel::percolation::Detector;
use frenkel::stress::schedule::{Schedule, ScheduledStress, Segment, Terminal};
use frenkel::stress::VoltageRamp;
use frenkel::testing::within_ref as close;

const A0: f64 = 0.5e-9;
const T_REF: f64 = 400.0;
const SEED: u64 = 31;

fn assumed(v: f64, unit: &'static str) -> Parameter {
    Parameter::new(v, unit, Source::Assumed, None)
}

fn lattice(side: u32, layers: u32) -> Lattice {
    let s = f64::from(side) * A0;
    Lattice::from_parameters(
        assumed(A0, "m"),
        assumed(s * s, "m^2"),
        assumed(f64::from(layers) * A0, "m"),
    )
    .unwrap()
}

/// A hot spot in the middle of the lattice: `T = T_REF − 20 + 90 / (1 + r²)`
/// with `r` the distance from the centre in cells, so the field spans
/// 380 K to 470 K and some cells are colder than the reference.
fn hot_spot(l: &Lattice) -> Vec<f64> {
    let (nx, ny, nz) = l.dims();
    let centre = |n: u32| f64::from(n - 1) / 2.0;
    (0..l.cell_count())
        .map(|c| {
            let (x, y, z) = l.coords(c);
            let r2 = (f64::from(x) - centre(nx)).powi(2)
                + (f64::from(y) - centre(ny)).powi(2)
                + (f64::from(z) - centre(nz)).powi(2);
            T_REF - 20.0 + 90.0 / (1.0 + r2)
        })
        .collect()
}

fn power_law() -> PowerLaw {
    PowerLaw::new(2.0e-9).unwrap()
}

fn thermochemical() -> ThermochemicalE {
    let k = BOLTZMANN.value();
    ThermochemicalE::new(
        assumed(1.0, "1/s"),
        assumed(5.0e8, "V/m"),
        assumed(400.0, "K"),
        assumed(k * 2.0e4, "J"),
        assumed(k * 1.0e-6, "C m"),
        assumed(1.0, "1"),
    )
    .unwrap()
}

/// Constant drive `a` until `at`, then `b`: a piecewise-constant stress
/// with one breakpoint.
struct Step {
    a: Drive,
    b: Drive,
    at: [f64; 1],
}

impl Stress for Step {
    fn drive(&self, t: f64, _: u32) -> Drive {
        if t < self.at[0] {
            self.a
        } else {
            self.b
        }
    }
    fn is_piecewise_constant(&self) -> bool {
        true
    }
    fn breakpoints(&self) -> &[f64] {
        &self.at
    }
}

/// The voltage rises with the defect count: `V = 3.4 + 0.4 n / K`.
struct Feedback {
    cells: u32,
}

impl Stress for Feedback {
    fn drive(&self, _t: f64, n: u32) -> Drive {
        Drive::new(T_REF)
            .with_voltage(3.4 + 0.4 * f64::from(n) / f64::from(self.cells))
            .with_current_density(1.0)
    }
    fn is_state_dependent(&self) -> bool {
        true
    }
    fn is_piecewise_constant(&self) -> bool {
        true
    }
}

/// The field rises with the defect count: `E = 6e8 + 0.8e8 n / K` V/m.
/// State-dependent, and read by the thermochemical E model (which needs a
/// field, not a voltage).
struct FieldFeedback {
    cells: u32,
}

impl Stress for FieldFeedback {
    fn drive(&self, _t: f64, n: u32) -> Drive {
        Drive::new(T_REF)
            .with_field(6.0e8 + 0.8e8 * f64::from(n) / f64::from(self.cells))
            .with_current_density(1.0)
    }
    fn is_state_dependent(&self) -> bool {
        true
    }
    fn is_piecewise_constant(&self) -> bool {
        true
    }
}

/// A linear voltage ramp: not piecewise constant.
struct Ramp;

impl Stress for Ramp {
    fn drive(&self, t: f64, _: u32) -> Drive {
        Drive::new(T_REF).with_field(1.0e8 * (1.0 + t))
    }
    fn is_piecewise_constant(&self) -> bool {
        false
    }
}

/// Brute force: every vacant cell has its own rate at its own temperature
/// and its own unconsumed hazard; all are advanced to the next event or
/// breakpoint. Returns the cells in event order, `t_BD` and `Q_BD`.
fn brute_force(
    l: Lattice,
    law: &dyn GenerationRate,
    stress: &dyn Stress,
    temps: &[f64],
    sample: u32,
) -> (Vec<u32>, f64, f64) {
    let cells = l.cell_count() as usize;
    let mut detector = Detector::new(l, NeighbourRule::Face);
    let mut left: Vec<Option<f64>> = (0..l.cell_count())
        .map(|c| Some(variate(SEED, sample, c)))
        .collect();
    let (mut t, mut q, mut n) = (0.0_f64, 0.0_f64, 0_u32);
    let mut order = Vec::new();
    loop {
        let drive = stress.drive(t, n);
        let j = drive.current_density.unwrap_or(0.0);
        let rates: Vec<f64> = (0..cells)
            .map(|c| {
                law.rate(&Drive {
                    temperature: temps[c],
                    ..drive
                })
            })
            .collect();
        let barrier = stress
            .breakpoints()
            .iter()
            .copied()
            .find(|&b| b > t)
            .unwrap_or(f64::INFINITY);
        let next = left
            .iter()
            .enumerate()
            .filter_map(|(c, x)| x.filter(|_| rates[c] > 0.0).map(|x| (c, t + x / rates[c])))
            .min_by(|a, b| a.1.total_cmp(&b.1).then(a.0.cmp(&b.0)))
            .expect("a vacant cell with a positive rate");
        let (stop, fires) = if next.1 <= barrier {
            (next.1, Some(next.0))
        } else {
            (barrier, None)
        };
        for (c, x) in left.iter_mut().enumerate() {
            if let Some(x) = x {
                *x = (*x - rates[c] * (stop - t)).max(0.0);
            }
        }
        q += j * (stop - t);
        t = stop;
        if let Some(c) = fires {
            left[c] = None;
            n += 1;
            let c = u32::try_from(c).unwrap();
            order.push(c);
            if detector.add(c) {
                return (order, t, q);
            }
        }
    }
}

fn check_against_brute_force(
    p: &Problem<'_>,
    l: Lattice,
    law: &dyn GenerationRate,
    stress: &dyn Stress,
    temps: &[f64],
) {
    for sample in 0..25 {
        let (r, events) = run_sample_with_events(p, SEED, sample);
        let (order, t, q) = brute_force(l, law, stress, temps, sample);
        let cells: Vec<u32> = events.iter().map(|e| e.cell).collect();
        assert_eq!(cells, order, "sample {sample}");
        let tr = r.t_bd.unwrap();
        assert!(close(tr, t, 1e-12), "sample {sample}: {tr} vs {t}");
        assert!(close(r.q_bd.unwrap(), q, 1e-12));
        assert!(events.windows(2).all(|w| w[0].time <= w[1].time));
    }
}

/// The median `t_BD` of a few samples, to place a breakpoint inside the
/// range of breakdown times.
fn typical_t_bd(p: &Problem<'_>) -> f64 {
    let mut t: Vec<f64> = run(p, SEED, 0, 25)
        .unwrap()
        .iter()
        .map(|r| r.t_bd.unwrap())
        .collect();
    t.sort_unstable_by(f64::total_cmp);
    t[t.len() / 2]
}

#[test]
fn weighted_time_change_matches_brute_force_and_orders_by_e_over_h() {
    let l = lattice(4, 3);
    let temps = hot_spot(&l);
    let law = power_law();
    let base = Drive::new(T_REF)
        .with_voltage(3.6)
        .with_current_density(1.0);
    let constant = ConstantStress(base);
    let p0 = Problem::new(l, NeighbourRule::Face, &law, &constant)
        .unwrap()
        .with_temperatures(&temps)
        .unwrap();
    let step = Step {
        a: base,
        b: base.with_voltage(3.8).with_current_density(2.0),
        at: [0.5 * typical_t_bd(&p0)],
    };
    let p = Problem::new(l, NeighbourRule::Face, &law, &step)
        .unwrap()
        .with_temperatures(&temps)
        .unwrap();
    assert_eq!(p.path(), Path::TimeChange);
    assert_eq!(p.reference_temperature(), Some(T_REF));
    let h = p.weights().expect("non-uniform Arrhenius weights");
    // Weights from the declared E_a, never from a rate ratio.
    let TemperatureScaling::Arrhenius { activation_energy } = law.temperature_scaling() else {
        panic!()
    };
    for (&hi, &ti) in h.iter().zip(&temps) {
        let want = (activation_energy / BOLTZMANN.value() * (1.0 / T_REF - 1.0 / ti)).exp();
        assert!(close(hi, want, 1e-15));
    }
    check_against_brute_force(&p, l, &law, &step, &temps);
    // Event order is (E_i / h_i, i).
    for sample in 0..10 {
        let (_, events) = run_sample_with_events(&p0, SEED, sample);
        let mut keys: Vec<(f64, u32)> = (0..l.cell_count())
            .map(|c| (variate(SEED, sample, c) / h[c as usize], c))
            .collect();
        keys.sort_unstable_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
        let cells: Vec<u32> = events.iter().map(|e| e.cell).collect();
        let want: Vec<u32> = keys[..cells.len()].iter().map(|k| k.1).collect();
        assert_eq!(cells, want);
    }
}

#[test]
fn weighted_next_reaction_matches_brute_force() {
    let l = lattice(4, 3);
    let temps = hot_spot(&l);
    let law = power_law();
    let s = Feedback {
        cells: l.cell_count(),
    };
    let p = Problem::new(l, NeighbourRule::Face, &law, &s)
        .unwrap()
        .with_temperatures(&temps)
        .unwrap();
    assert_eq!(p.path(), Path::NextReaction);
    assert!(p.weights().is_some());
    check_against_brute_force(&p, l, &law, &s, &temps);
}

#[test]
fn per_cell_hazards_match_brute_force_across_a_breakpoint() {
    let l = lattice(4, 3);
    let temps = hot_spot(&l);
    let law = thermochemical();
    let base = Drive::new(T_REF)
        .with_field(6.0e8)
        .with_current_density(1.0);
    let constant = ConstantStress(base);
    let p0 = Problem::new(l, NeighbourRule::Face, &law, &constant)
        .unwrap()
        .with_temperatures(&temps)
        .unwrap();
    assert_eq!(p0.path(), Path::PerCellHazards);
    assert_eq!(p0.weights(), None);
    check_against_brute_force(&p0, l, &law, &constant, &temps);
    let step = Step {
        a: base,
        b: base.with_field(7.0e8).with_current_density(3.0),
        at: [0.5 * typical_t_bd(&p0)],
    };
    let p = Problem::new(l, NeighbourRule::Face, &law, &step)
        .unwrap()
        .with_temperatures(&temps)
        .unwrap();
    assert_eq!(p.path(), Path::PerCellHazards);
    check_against_brute_force(&p, l, &law, &step, &temps);
}

#[test]
fn per_cell_hazards_under_a_state_dependent_stress_match_brute_force() {
    let l = lattice(4, 3);
    let temps = hot_spot(&l);
    let law = thermochemical();
    let fb = FieldFeedback {
        cells: l.cell_count(),
    };
    // delta = 0 (the default): the exact per-event update.
    let p = Problem::new(l, NeighbourRule::Face, &law, &fb)
        .unwrap()
        .with_temperatures(&temps)
        .unwrap();
    assert_eq!(p.path(), Path::PerCellHazards);
    check_against_brute_force(&p, l, &law, &fb, &temps);
    // The feedback is real: the same problem at a constant field is slower
    // to break down than with the field rising.
    let constant = ConstantStress(fb.drive(0.0, 0));
    let p0 = Problem::new(l, NeighbourRule::Face, &law, &constant)
        .unwrap()
        .with_temperatures(&temps)
        .unwrap();
    assert!(typical_t_bd(&p) < typical_t_bd(&p0));
}

/// Mean relative error of `t_BD` against the brute-force reference, over
/// 25 samples.
fn mean_t_bd_error(
    p: &Problem<'_>,
    l: Lattice,
    law: &dyn GenerationRate,
    s: &dyn Stress,
    temps: &[f64],
) -> f64 {
    let mut total = 0.0;
    for sample in 0..25 {
        let t = run_sample(p, SEED, sample).t_bd.unwrap();
        let (_, want, _) = brute_force(l, law, s, temps, sample);
        total += (t - want).abs() / want;
    }
    total / 25.0
}

#[test]
fn lagged_refresh_error_shrinks_with_the_tolerance() {
    let l = lattice(4, 3);
    let temps = hot_spot(&l);
    let law = thermochemical();
    let fb = FieldFeedback {
        cells: l.cell_count(),
    };
    let base = Problem::new(l, NeighbourRule::Face, &law, &fb)
        .unwrap()
        .with_temperatures(&temps)
        .unwrap();
    let err = |delta: f64| {
        let p = base.with_refresh_tolerance(delta).unwrap();
        mean_t_bd_error(&p, l, &law, &fb, &temps)
    };
    let coarse = err(0.08);
    let mid = err(0.04);
    let fine = err(0.02);
    assert!(
        coarse > mid && mid > fine && fine > 0.0,
        "{coarse} {mid} {fine}"
    );
    assert!(err(0.0) < 1e-12);
    // A tolerance wider than the whole drive's range never refreshes: it is
    // still a valid run.
    assert!(
        run_sample(&base.with_refresh_tolerance(10.0).unwrap(), SEED, 0)
            .t_bd
            .is_some()
    );
}

#[test]
fn refresh_tolerance_is_validated() {
    let l = lattice(4, 3);
    let law = thermochemical();
    let fb = FieldFeedback {
        cells: l.cell_count(),
    };
    let p = Problem::new(l, NeighbourRule::Face, &law, &fb).unwrap();
    for bad in [-1.0, f64::NAN, f64::INFINITY] {
        assert!(matches!(
            p.with_refresh_tolerance(bad),
            Err(IntegratorError::BadRefreshTolerance(_))
        ));
    }
    assert!(p.with_refresh_tolerance(0.0).is_ok());
}

#[test]
fn general_law_runs_a_state_dependent_stress_and_a_ramp() {
    let l = lattice(4, 3);
    let temps = hot_spot(&l);
    let law = thermochemical();
    // A ramp runs on the per-cell time change (#173), behind the bound.
    let p = Problem::new(l, NeighbourRule::Face, &law, &Ramp)
        .unwrap()
        .with_temperatures(&temps)
        .unwrap();
    assert_eq!(p.path(), Path::PerCellTimeChange);
    assert!(p.early_exit());
    assert_eq!(p.weights(), None);
    // A state-dependent stress runs on the per-cell hazards (#180).
    let fb = FieldFeedback { cells: 12 };
    let p = Problem::new(l, NeighbourRule::Face, &law, &fb)
        .unwrap()
        .with_temperatures(&temps)
        .unwrap();
    assert_eq!(p.path(), Path::PerCellHazards);
    // A uniform field is always accepted: every cell shares one clock.
    let warm = vec![450.0; l.cell_count() as usize];
    let p = Problem::new(l, NeighbourRule::Face, &law, &Ramp)
        .unwrap()
        .with_temperatures(&warm)
        .unwrap();
    assert_eq!(p.path(), Path::TimeChange);
    assert!(!p.early_exit());
    assert_eq!(p.reference_temperature(), Some(450.0));
}

/// A field ramp with one kink: `E = e0 + s0 t` up to `at`, then slope `s1`
/// (negative allowed: the drive is monotone on each segment), and
/// `J = 1 + t / at`. Not piecewise constant, not state-dependent.
struct LinearRamp {
    e0: f64,
    s0: f64,
    s1: f64,
    at: [f64; 1],
    end: f64,
}

impl LinearRamp {
    fn field(&self, t: f64) -> f64 {
        if t < self.at[0] {
            self.e0 + self.s0 * t
        } else {
            self.e0 + self.s0 * self.at[0] + self.s1 * (t - self.at[0])
        }
    }
}

impl Stress for LinearRamp {
    fn drive(&self, t: f64, _: u32) -> Drive {
        Drive::new(T_REF)
            .with_field(self.field(t))
            .with_current_density(1.0 + t / self.at[0])
    }
    fn is_piecewise_constant(&self) -> bool {
        false
    }
    fn breakpoints(&self) -> &[f64] {
        &self.at
    }
    fn end_time(&self) -> f64 {
        self.end
    }
}

/// The closed-form firing time of one cell under [`LinearRamp`], from the
/// thermochemical E model's own form `ΔH(E) = ΔH₀ − p_eff E` (design note
/// 2.1): at temperature `T` the rate is `R₀ exp(β (E − e0))` with
/// `β = p_eff / k_B T` (`p_eff / k_B` = 1e-6 K m/V for [`thermochemical`])
/// and `R₀` the rate at `e0`. On a linear segment of slope `s` the hazard
/// is `(R₀ / β s) [exp(β (E_b − e0)) − exp(β (E_a − e0))]`, inverted in
/// closed form. No quadrature and no root solve.
fn ramp_firing_time(
    law: &dyn GenerationRate,
    ramp: &LinearRamp,
    temperature: f64,
    e: f64,
) -> Option<f64> {
    let beta = 1.0e-6 / temperature;
    let r0 = law.rate(&Drive::new(temperature).with_field(ramp.e0));
    let at = ramp.at[0];
    let x_at = beta * ramp.s0 * at; // β (E(at) − e0)
    let gamma_at = r0 / (beta * ramp.s0) * x_at.exp_m1();
    let tau = if e <= gamma_at {
        (e * beta * ramp.s0 / r0).ln_1p() / (beta * ramp.s0)
    } else {
        let rest = e - gamma_at;
        let arg = rest * beta * ramp.s1 / (r0 * x_at.exp());
        if arg <= -1.0 {
            return None; // a falling field whose hazard never reaches e
        }
        at + arg.ln_1p() / (beta * ramp.s1)
    };
    (tau <= ramp.end).then_some(tau)
}

/// The per-cell reference: every cell's closed-form firing time, ordered by
/// `(time, cell)` and fed to the detector until breakdown.
fn ramp_reference(
    l: Lattice,
    law: &dyn GenerationRate,
    ramp: &LinearRamp,
    temps: &[f64],
    sample: u32,
) -> (Vec<(f64, u32)>, bool) {
    let mut fire: Vec<(f64, u32)> = (0..l.cell_count())
        .filter_map(|c| {
            ramp_firing_time(law, ramp, temps[c as usize], variate(SEED, sample, c)).map(|t| (t, c))
        })
        .collect();
    fire.sort_unstable_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
    let mut detector = Detector::new(l, NeighbourRule::Face);
    for (i, &(_, c)) in fire.iter().enumerate() {
        if detector.add(c) {
            fire.truncate(i + 1);
            return (fire, true);
        }
    }
    (fire, false)
}

fn check_ramp_against_reference(
    l: Lattice,
    law: &dyn GenerationRate,
    ramp: &LinearRamp,
    temps: &[f64],
) -> usize {
    let p = Problem::new(l, NeighbourRule::Face, law, ramp)
        .unwrap()
        .with_temperatures(temps)
        .unwrap();
    assert_eq!(p.path(), Path::PerCellTimeChange);
    let mut broken = 0;
    for sample in 0..25 {
        let (r, events) = run_sample_with_events(&p, SEED, sample);
        let (want, broke) = ramp_reference(l, law, ramp, temps, sample);
        let cells: Vec<u32> = events.iter().map(|e| e.cell).collect();
        let want_cells: Vec<u32> = want.iter().map(|w| w.1).collect();
        assert_eq!(cells, want_cells, "sample {sample}");
        for (ev, w) in events.iter().zip(&want) {
            assert!(
                close(ev.time, w.0, 1e-12),
                "sample {sample}: {} vs {}",
                ev.time,
                w.0
            );
        }
        assert_eq!(r.defects as usize, want.len());
        assert_eq!(r.t_bd.is_some(), broke, "sample {sample}");
        if let Some(t) = r.t_bd {
            broken += 1;
            let w = want.last().unwrap().0;
            assert!(close(t, w, 1e-12), "sample {sample}: {t} vs {w}");
            assert_eq!(r.last_defect, Some(want.last().unwrap().1));
            let at = ramp.at[0];
            assert!(close(r.q_bd.unwrap(), t + t * t / (2.0 * at), 1e-12));
        } else {
            assert_eq!(r.q_bd, None);
        }
    }
    broken
}

/// The ramp of the per-cell time change: slope `e0 / t_typ`, a kink at
/// `t_typ / 2` to slope `s1_fraction · s0`, with `t_typ` the median
/// constant-field `t_BD`.
fn ramp_for(
    l: Lattice,
    law: &dyn GenerationRate,
    temps: &[f64],
    s1_fraction: f64,
    end: f64,
) -> LinearRamp {
    let e0 = 6.0e8;
    let constant = ConstantStress(Drive::new(T_REF).with_field(e0).with_current_density(1.0));
    let p0 = Problem::new(l, NeighbourRule::Face, law, &constant)
        .unwrap()
        .with_temperatures(temps)
        .unwrap();
    let t_typ = typical_t_bd(&p0);
    let s0 = e0 / t_typ;
    LinearRamp {
        e0,
        s0,
        s1: s1_fraction * s0,
        at: [0.5 * t_typ],
        end: end * t_typ,
    }
}

#[test]
fn per_cell_time_change_matches_the_closed_form_reference() {
    let l = lattice(4, 3);
    let temps = hot_spot(&l);
    let law = thermochemical();
    // Rising after the kink, and falling after it; no end time.
    for s1 in [2.0, -0.5] {
        let ramp = ramp_for(l, &law, &temps, s1, f64::INFINITY);
        assert_eq!(check_ramp_against_reference(l, &law, &ramp, &temps), 25);
    }
}

#[test]
fn per_cell_time_change_censors_at_the_end_time() {
    let l = lattice(4, 3);
    let temps = hot_spot(&l);
    let law = thermochemical();
    let ramp = ramp_for(l, &law, &temps, 1.0, 0.6);
    let broken = check_ramp_against_reference(l, &law, &ramp, &temps);
    assert!(broken > 0 && broken < 25, "{broken} of 25 broke down");
}

/// A `General` law whose rate peaks at `centre`, so it is not monotone in
/// `T` over the hot spot: `rate = λ (E / 1e9) exp(−((T − centre) / 20 K)²)`.
/// Separable in `E` and `T`, so on a single linear segment the result has
/// the closed form `Γ_i = c_i (e0 t + s t² / 2)`. Whether the bound may be
/// used depends on where the peak falls among the bins: centred on a cell
/// temperature strictly inside a bin it breaks that bin's envelope and the
/// bound is refused; elsewhere the envelope may hold.
struct Peaked {
    centre: f64,
    params: [frenkel::kinetics::NamedParameter; 1],
}

impl GenerationRate for Peaked {
    fn name(&self) -> &'static str {
        "peaked"
    }
    fn drive_kind(&self) -> frenkel::kinetics::DriveKind {
        frenkel::kinetics::DriveKind::Field
    }
    fn rate(&self, d: &Drive) -> f64 {
        d.field.unwrap() / 1.0e9 * (-((d.temperature - self.centre) / 20.0).powi(2)).exp()
    }
    fn is_separable(&self) -> bool {
        true
    }
    fn monotone_in_temperature(&self) -> bool {
        // A declaration, possibly false: the spot check is the guard.
        true
    }
    fn parameters(&self) -> &[frenkel::kinetics::NamedParameter] {
        &self.params
    }
    fn validity(&self) -> frenkel::kinetics::Validity {
        frenkel::kinetics::Validity::UNBOUNDED
    }
}

/// A single linear field segment `E = 6·10⁸ V/m (1 + t / 1 s)`.
const LINEAR: LinearRamp = LinearRamp {
    e0: 6.0e8,
    s0: 6.0e8,
    s1: 6.0e8,
    at: [1.0e9],
    end: f64::INFINITY,
};

/// The cell temperature nearest `near` that has both a colder and a hotter
/// cell in its own bound bin (equal-width bins in `T`, as the integrator
/// builds them), and the hottest cell temperature.
fn inside_a_bin(temps: &[f64], near: f64) -> (f64, f64) {
    let (min, max) = temps.iter().fold((f64::INFINITY, 0.0_f64), |(lo, hi), &t| {
        (lo.min(t), hi.max(t))
    });
    #[allow(
        clippy::cast_possible_truncation,
        clippy::cast_sign_loss,
        clippy::cast_precision_loss
    )]
    let bin_of =
        |t: f64| (((t - min) / (max - min) * BOUND_BINS as f64) as usize).min(BOUND_BINS - 1);
    let inner = temps
        .iter()
        .copied()
        .filter(|&t| {
            let b = bin_of(t);
            temps.iter().any(|&u| bin_of(u) == b && u < t)
                && temps.iter().any(|&u| bin_of(u) == b && u > t)
        })
        .min_by(|a, b| (a - near).abs().total_cmp(&(b - near).abs()))
        .expect("a bin with three distinct temperatures");
    (inner, max)
}

#[test]
fn a_law_not_monotone_in_temperature_still_matches_with_or_without_the_bound() {
    let l = lattice(8, 4);
    let temps = hot_spot(&l);
    let (inner, _) = inside_a_bin(&temps, 420.0);
    // Peak at 420 K: no cell lies strictly inside a bin above both of its
    // bin's endpoints, so the envelope holds and the bound is used.
    // Peak on a cell temperature inside a bin: that bin's envelope misses
    // it, the bound is refused and every cell is solved.
    for (centre, bound) in [(420.0, true), (inner, false)] {
        let law = Peaked {
            centre,
            params: [frenkel::kinetics::NamedParameter {
                name: "lambda_ref",
                parameter: assumed(1.0, "1/s"),
            }],
        };
        assert_eq!(law.temperature_scaling(), TemperatureScaling::General);
        let p = Problem::new(l, NeighbourRule::Face, &law, &LINEAR)
            .unwrap()
            .with_temperatures(&temps)
            .unwrap();
        assert_eq!(p.path(), Path::PerCellTimeChange);
        assert_eq!(p.early_exit(), bound, "peak at {centre} K");
        check_single_segment_closed_form(&p, l, &law, &temps, LINEAR.e0, LINEAR.s0, 10);
    }
}

/// Checks `samples` samples of `p` (a separable `General` law of the form
/// `rate = k(T) E / 1e9` under the single linear segment `E = e0 + s t`)
/// against the closed form `Γ_i = c_i (e0 t + s t² / 2)`, `c_i = k(T_i) / 1e9`:
/// events, their times and `t_BD`.
fn check_single_segment_closed_form(
    p: &Problem<'_>,
    l: Lattice,
    law: &dyn GenerationRate,
    temps: &[f64],
    e0: f64,
    s: f64,
    samples: u32,
) {
    for sample in 0..samples {
        let (r, events) = run_sample_with_events(p, SEED, sample);
        let mut fire: Vec<(f64, u32)> = (0..l.cell_count())
            .map(|c| {
                let k = law.rate(&Drive::new(temps[c as usize]).with_field(1.0e9));
                let e = variate(SEED, sample, c);
                // c (e0 t + s t² / 2) = E with c = k / 1e9: the positive root.
                let (a, b) = (0.5 * s * k / 1.0e9, e0 * k / 1.0e9);
                (2.0 * e / (b + (b * b + 4.0 * a * e).sqrt()), c)
            })
            .collect();
        fire.sort_unstable_by(|x, y| x.0.total_cmp(&y.0).then(x.1.cmp(&y.1)));
        let mut detector = Detector::new(l, NeighbourRule::Face);
        let k = fire.iter().position(|f| detector.add(f.1)).unwrap();
        assert_eq!(events.len(), k + 1, "sample {sample}");
        for (ev, w) in events.iter().zip(&fire) {
            assert_eq!(ev.cell, w.1, "sample {sample}");
            assert!(close(ev.time, w.0, 1e-12), "{} vs {}", ev.time, w.0);
        }
        assert!(
            close(r.t_bd.unwrap(), fire[k].0, 1e-12),
            "sample {sample}: {} vs {}",
            r.t_bd.unwrap(),
            fire[k].0
        );
    }
}

/// A `General` law whose rate lies between its rates at the coldest and the
/// hottest cell but is not monotone in `T`: `rate = (E / 1e9) w(T)` with
/// `w = 100` at the hottest cell temperature, `w = 50` at one temperature
/// inside a bound bin (a bin with both colder and hotter cells) and `w = 1`
/// elsewhere. A check against the global extremes alone passes it, yet the
/// per-bin envelope misses the `w = 50` cells (the Judge's reproducer on
/// PR #181).
struct Sandwiched {
    hottest: f64,
    inner: f64,
    params: [frenkel::kinetics::NamedParameter; 1],
}

impl GenerationRate for Sandwiched {
    fn name(&self) -> &'static str {
        "sandwiched"
    }
    fn drive_kind(&self) -> frenkel::kinetics::DriveKind {
        frenkel::kinetics::DriveKind::Field
    }
    fn rate(&self, d: &Drive) -> f64 {
        let w = if d.temperature == self.hottest {
            100.0
        } else if d.temperature == self.inner {
            50.0
        } else {
            1.0
        };
        d.field.unwrap() / 1.0e9 * w
    }
    fn is_separable(&self) -> bool {
        true
    }
    fn monotone_in_temperature(&self) -> bool {
        // A declaration, possibly false: the spot check is the guard.
        true
    }
    fn parameters(&self) -> &[frenkel::kinetics::NamedParameter] {
        &self.params
    }
    fn validity(&self) -> frenkel::kinetics::Validity {
        frenkel::kinetics::Validity::UNBOUNDED
    }
}

#[test]
fn a_law_sandwiched_but_not_monotone_inside_a_bin_still_matches() {
    let l = lattice(8, 4);
    let temps = hot_spot(&l);
    let (inner, hottest) = inside_a_bin(&temps, 383.495);
    assert!((inner - 383.495).abs() < 0.01, "inner {inner}");
    let law = Sandwiched {
        hottest,
        inner,
        params: [frenkel::kinetics::NamedParameter {
            name: "lambda_ref",
            parameter: assumed(1.0, "1/s"),
        }],
    };
    assert_eq!(law.temperature_scaling(), TemperatureScaling::General);
    let p = Problem::new(l, NeighbourRule::Face, &law, &LINEAR)
        .unwrap()
        .with_temperatures(&temps)
        .unwrap();
    assert_eq!(p.path(), Path::PerCellTimeChange);
    // Every rate lies between those at the coldest and the hottest cell, but
    // the bin envelope does not hold, so the bound must be refused.
    assert!(!p.early_exit());
    check_single_segment_closed_form(&p, l, &law, &temps, LINEAR.e0, LINEAR.s0, 20);
}

/// Everything a result carries, as bits.
fn bits(r: &SampleResult, events: &[Event]) -> Vec<u64> {
    let mut v = vec![
        u64::from(r.sample),
        r.t_bd.map_or(u64::MAX, f64::to_bits),
        r.q_bd.map_or(u64::MAX, f64::to_bits),
        u64::from(r.defects),
        r.last_defect.map_or(u64::MAX, u64::from),
    ];
    v.extend(r.out_of_range.iter().map(|o| o.value.to_bits()));
    v.extend(
        events
            .iter()
            .flat_map(|e| [e.time.to_bits(), u64::from(e.cell)]),
    );
    v
}

fn assert_bit_identical(a: &Problem<'_>, b: &Problem<'_>) {
    for sample in 0..40 {
        let (ra, ea) = run_sample_with_events(a, SEED, sample);
        let (rb, eb) = run_sample_with_events(b, SEED, sample);
        assert_eq!(bits(&ra, &ea), bits(&rb, &eb), "sample {sample}");
        assert_eq!(ra.out_of_range, rb.out_of_range);
    }
}

#[test]
fn uniform_field_at_the_reference_is_bit_identical_to_no_field() {
    let l = lattice(4, 3);
    let k = l.cell_count() as usize;
    let face = NeighbourRule::Face;
    // Time change: power law (with quadrature and with a closed form),
    // 1/E and the thermochemical E model.
    let pl = power_law();
    let v = ConstantStress(
        Drive::new(T_REF)
            .with_voltage(3.6)
            .with_current_density(1.0),
    );
    let g = pl.rate(&v.0);
    let gamma = move |t: f64| g * t;
    let em = thermochemical();
    let oe = OneOverE::new(1.0, 1.0e9, 5.0e9);
    let f = ConstantStress(
        Drive::new(T_REF)
            .with_field(6.0e8)
            .with_current_density(1.0),
    );
    let cases: [(&dyn GenerationRate, &dyn Stress); 3] = [(&pl, &v), (&em, &f), (&oe, &f)];
    let at_ref = vec![T_REF; k];
    let at_hr = vec![413.15; k];
    for (law, s) in cases {
        let plain = Problem::new(l, face, law, s).unwrap();
        let field = plain.with_temperatures(&at_ref).unwrap();
        assert_eq!(field.weights(), None);
        assert_eq!(field.path(), plain.path());
        assert_bit_identical(&plain, &field);
    }
    let plain = Problem::new(l, face, &pl, &v)
        .unwrap()
        .with_cumulative(&gamma);
    let field = plain.with_temperatures(&at_ref).unwrap();
    assert_bit_identical(&plain, &field);
    // Next reaction: hydrogen release at its one temperature, and the power
    // law under a state-dependent stress.
    let hr = HydrogenRelease::new();
    let h = ConstantStress(
        Drive::new(413.15)
            .with_voltage(2.5)
            .with_current_density(1.0e4),
    );
    let plain = Problem::new(l, face, &hr, &h).unwrap();
    assert_eq!(plain.path(), Path::NextReaction);
    let field = plain.with_temperatures(&at_hr).unwrap();
    assert_bit_identical(&plain, &field);
    let fb = Feedback {
        cells: l.cell_count(),
    };
    let plain = Problem::new(l, face, &pl, &fb).unwrap();
    let field = plain.with_temperatures(&at_ref).unwrap();
    assert_bit_identical(&plain, &field);
    // Non-uniform, but every weight is 1 (hydrogen release reads no T): the
    // events and times are those of the uniform run; only validity differs.
    let hot = hot_spot(&l);
    let field = Problem::new(l, face, &hr, &h)
        .unwrap()
        .with_temperatures(&hot)
        .unwrap();
    assert_eq!(field.weights(), None);
    for sample in 0..10 {
        let (ra, ea) = run_sample_with_events(&plain_hr(l, &hr, &h), SEED, sample);
        let (rb, eb) = run_sample_with_events(&field, SEED, sample);
        assert_eq!(ea, eb);
        assert_eq!(ra.t_bd.map(f64::to_bits), rb.t_bd.map(f64::to_bits));
    }
}

fn plain_hr<'a>(l: Lattice, hr: &'a HydrogenRelease, s: &'a ConstantStress) -> Problem<'a> {
    Problem::new(l, NeighbourRule::Face, hr, s).unwrap()
}

#[test]
fn uniform_field_at_another_temperature_equals_the_uniform_run_there() {
    let l = lattice(4, 3);
    let k = l.cell_count() as usize;
    let pl = power_law();
    let em = thermochemical();
    let at_ref = |d: Drive| ConstantStress(d.with_current_density(1.0));
    for t in [350.0, 450.0] {
        for (law, d) in [
            (
                &pl as &dyn GenerationRate,
                Drive::new(T_REF).with_voltage(3.6),
            ),
            (&em, Drive::new(T_REF).with_field(6.0e8)),
        ] {
            let s_ref = at_ref(d);
            let s_t = at_ref(Drive {
                temperature: t,
                ..d
            });
            let uniform = vec![t; k];
            let field = Problem::new(l, NeighbourRule::Face, law, &s_ref)
                .unwrap()
                .with_temperatures(&uniform)
                .unwrap();
            let direct = Problem::new(l, NeighbourRule::Face, law, &s_t).unwrap();
            for (a, b) in run(&field, SEED, 0, 30)
                .unwrap()
                .iter()
                .zip(&run(&direct, SEED, 0, 30).unwrap())
            {
                assert_eq!(a.last_defect, b.last_defect);
                assert!(close(a.t_bd.unwrap(), b.t_bd.unwrap(), 1e-12));
                assert!(close(a.q_bd.unwrap(), b.q_bd.unwrap(), 1e-12));
            }
        }
    }
}

#[test]
fn one_layer_t_bd_is_exponential_with_the_summed_weighted_rate() {
    // nz = 1: the first defect breaks down, and the first of independent
    // exponentials with rates h_i g is Exp(g Σ h_i).
    let l = lattice(8, 1);
    let temps = hot_spot(&l);
    let law = power_law();
    let s = ConstantStress(Drive::new(T_REF).with_voltage(3.6));
    let p = Problem::new(l, NeighbourRule::Face, &law, &s)
        .unwrap()
        .with_temperatures(&temps)
        .unwrap();
    let total: f64 = p.weights().unwrap().iter().sum::<f64>() * law.rate(&s.0);
    let n = 3000;
    let t: Vec<f64> = run(&p, SEED, 0, n)
        .unwrap()
        .iter()
        .map(|r| r.t_bd.unwrap())
        .collect();
    #[allow(clippy::cast_precision_loss)]
    let nf = n as f64;
    let mean = t.iter().sum::<f64>() / nf;
    let mu = 1.0 / total;
    let z = (mean - mu) / (mu / nf.sqrt());
    assert!(z.abs() < 4.0, "z = {z}, mean {mean}, expected {mu}");
}

#[test]
fn temperatures_outside_validity_are_reported_once_per_sample() {
    let l = lattice(4, 3);
    let temps = hot_spot(&l); // 380 K to 440 K on this lattice
                              // Hydrogen release is valid at 413.15 K only: both ends are out.
    let hr = HydrogenRelease::new();
    let h = ConstantStress(
        Drive::new(413.15)
            .with_voltage(2.5)
            .with_current_density(1.0e4),
    );
    let p = Problem::new(l, NeighbourRule::Face, &hr, &h)
        .unwrap()
        .with_temperatures(&temps)
        .unwrap();
    for r in run(&p, SEED, 0, 20).unwrap() {
        assert!(r.t_bd.is_some());
        let t: Vec<_> = r
            .out_of_range
            .iter()
            .filter(|o| o.quantity == Quantity::Temperature)
            .collect();
        assert_eq!(t.len(), 1, "{:?}", r.out_of_range);
        let lo = temps.iter().copied().fold(f64::INFINITY, f64::min);
        assert_eq!(t[0].value, lo);
    }
    // The power law is valid to 473.15 K; a field reaching 500 K is
    // reported at its maximum, which the stress temperature alone misses.
    let pl = power_law();
    let v = ConstantStress(Drive::new(T_REF).with_voltage(3.6));
    let hotter: Vec<f64> = temps.iter().map(|t| t + 60.0).collect();
    let p = Problem::new(l, NeighbourRule::Face, &pl, &v)
        .unwrap()
        .with_temperatures(&hotter)
        .unwrap();
    let hi = hotter.iter().copied().fold(0.0, f64::max);
    for r in run(&p, SEED, 0, 5).unwrap() {
        let t: Vec<_> = r
            .out_of_range
            .iter()
            .filter(|o| o.quantity == Quantity::Temperature)
            .collect();
        assert_eq!(t.len(), 1);
        assert_eq!(t[0].value, hi);
    }
    let plain = Problem::new(l, NeighbourRule::Face, &pl, &v).unwrap();
    assert!(run(&plain, SEED, 0, 1).unwrap()[0]
        .out_of_range
        .iter()
        .all(|o| o.quantity != Quantity::Temperature));
}

#[test]
fn bad_fields_are_typed_errors() {
    let l = lattice(3, 2);
    let k = l.cell_count() as usize;
    let pl = power_law();
    let v = ConstantStress(Drive::new(T_REF).with_voltage(3.6));
    let p = || Problem::new(l, NeighbourRule::Face, &pl, &v).unwrap();
    assert_eq!(
        p().with_temperatures(&vec![T_REF; k - 1]).unwrap_err(),
        IntegratorError::TemperatureCount {
            expected: k,
            found: k - 1
        }
    );
    for bad in [f64::NAN, f64::INFINITY, 0.0, -5.0] {
        let mut t = vec![T_REF; k];
        t[3] = bad;
        assert!(matches!(
            p().with_temperatures(&t),
            Err(IntegratorError::BadTemperature { cell: Some(3), .. })
        ));
    }
    // A cell at 1 K: its weight underflows to zero, refused, not silently 0.
    let mut t = vec![T_REF; k];
    t[5] = 1.0;
    let err = p().with_temperatures(&t).unwrap_err();
    assert_eq!(
        err,
        IntegratorError::WeightOutOfRange {
            cell: 5,
            temperature: 1.0
        }
    );
    assert!(err.to_string().contains("cell 5"));
}

#[test]
fn zero_rate_under_weights_never_breaks_down() {
    // The power law at V = 0 has rate zero: every key is infinite.
    let l = lattice(3, 2);
    let temps = hot_spot(&l);
    let pl = power_law();
    let s = ConstantStress(Drive::new(T_REF).with_voltage(0.0));
    let p = Problem::new(l, NeighbourRule::Face, &pl, &s)
        .unwrap()
        .with_temperatures(&temps)
        .unwrap();
    let r = run(&p, SEED, 0, 3).unwrap();
    assert!(r.iter().all(|r| r.t_bd.is_none() && r.defects == 0));
}

/// Measurement behind design note section 5.4, case 4 (run with
/// `cargo test --release --test integrator_thermal -- --ignored --nocapture
/// lagged_refresh_cost`): wall time per sample and the mean relative `t_BD`
/// error against `delta = 0`, for the field-feedback stress.
#[test]
#[ignore = "measurement, not a check"]
fn lagged_refresh_cost_and_error() {
    for (side, layers) in [(4, 3), (8, 4), (12, 6)] {
        let l = lattice(side, layers);
        let temps = hot_spot(&l);
        let law = thermochemical();
        let fb = FieldFeedback {
            cells: l.cell_count(),
        };
        let base = Problem::new(l, NeighbourRule::Face, &law, &fb)
            .unwrap()
            .with_temperatures(&temps)
            .unwrap();
        let samples = 8;
        let exact: Vec<f64> = (0..samples)
            .map(|s| run_sample(&base, SEED, s).t_bd.unwrap())
            .collect();
        for delta in [0.0, 0.01, 0.02, 0.04, 0.08] {
            let p = base.with_refresh_tolerance(delta).unwrap();
            let start = std::time::Instant::now();
            let mut events = 0;
            let mut err = 0.0;
            for s in 0..samples {
                let (r, ev) = run_sample_with_events(&p, SEED, s);
                events += ev.len();
                err += (r.t_bd.unwrap() - exact[s as usize]).abs() / exact[s as usize];
            }
            let ms = start.elapsed().as_secs_f64() * 1e3 / f64::from(samples);
            println!(
                "K = {:5} delta = {delta:4}: {ms:9.3} ms/sample, {:6} events/sample, mean rel. t_BD error {:.2e}",
                l.cell_count(),
                events / samples as usize,
                err / f64::from(samples)
            );
        }
    }
}

/// A `General` law that makes no declaration (the trait default) never uses
/// the early-exit bound, even though its rate is in fact monotone in `T` and
/// would pass the spot check; every cell is solved and the result is exact.
struct Undeclared {
    params: [frenkel::kinetics::NamedParameter; 1],
}

impl GenerationRate for Undeclared {
    fn name(&self) -> &'static str {
        "undeclared"
    }
    fn drive_kind(&self) -> frenkel::kinetics::DriveKind {
        frenkel::kinetics::DriveKind::Field
    }
    fn rate(&self, d: &Drive) -> f64 {
        d.field.unwrap() / 1.0e9 * (d.temperature / 300.0)
    }
    fn is_separable(&self) -> bool {
        true
    }
    fn parameters(&self) -> &[frenkel::kinetics::NamedParameter] {
        &self.params
    }
    fn validity(&self) -> frenkel::kinetics::Validity {
        frenkel::kinetics::Validity::UNBOUNDED
    }
}

#[test]
fn a_general_law_without_the_declaration_does_not_use_the_bound() {
    let l = lattice(8, 4);
    let temps = hot_spot(&l);
    let law = Undeclared {
        params: [frenkel::kinetics::NamedParameter {
            name: "lambda_ref",
            parameter: assumed(1.0, "1/s"),
        }],
    };
    assert_eq!(law.temperature_scaling(), TemperatureScaling::General);
    assert!(!law.monotone_in_temperature());
    let p = Problem::new(l, NeighbourRule::Face, &law, &LINEAR)
        .unwrap()
        .with_temperatures(&temps)
        .unwrap();
    assert_eq!(p.path(), Path::PerCellTimeChange);
    assert!(!p.early_exit());
    check_single_segment_closed_form(&p, l, &law, &temps, LINEAR.e0, LINEAR.s0, 10);
}

#[test]
fn only_the_thermochemical_e_model_declares_monotonicity() {
    assert!(thermochemical().monotone_in_temperature());
    assert!(!power_law().monotone_in_temperature());
}

/// `run` returns `Ok` and the same bits as `run_sample` (which does not
/// probe), so the probes change no result of a matching closed form.
fn runs_unchanged(p: &Problem<'_>) {
    let r = run(p, SEED, 0, 8).expect("closed form at the reference");
    for (sample, a) in (0..).zip(&r) {
        let b = run_sample(p, SEED, sample);
        assert_eq!(a.t_bd.map(f64::to_bits), b.t_bd.map(f64::to_bits));
        assert_eq!(a.q_bd.map(f64::to_bits), b.q_bd.map(f64::to_bits));
        assert_eq!((a.defects, a.last_defect), (b.defects, b.last_defect));
    }
}

fn refused_at(p: &Problem<'_>, reference: f64) {
    match run(p, SEED, 0, 8).unwrap_err() {
        IntegratorError::CumulativeReference {
            expected_k,
            field_scale,
            relative_error,
        } => {
            assert_eq!(expected_k, Some(reference));
            assert_eq!(field_scale, 1.0);
            assert!(relative_error > CUMULATIVE_REL_TOL, "{relative_error}");
        }
        e => panic!("{e}"),
    }
}

#[test]
fn closed_form_off_the_shared_clock_is_refused() {
    let l = lattice(4, 3);
    let k = l.cell_count() as usize;
    let pl = power_law();
    let at = |t: f64| Drive::new(t).with_voltage(3.6).with_current_density(1.0);
    let s = ConstantStress(at(T_REF));
    let g_ref = pl.rate(&at(T_REF));
    let g_hot = pl.rate(&at(450.0));
    let gamma_ref = move |t: f64| g_ref * t;
    let gamma_hot = move |t: f64| g_hot * t;
    let base = Problem::new(l, NeighbourRule::Face, &pl, &s).unwrap();
    // Non-uniform field: T_ref is the stress's temperature. No breakpoint
    // and no end, so the probe is where the clock's Γ reaches about 1.
    let hot = hot_spot(&l);
    let field = base.with_temperatures(&hot).unwrap();
    assert_eq!(field.reference_temperature(), Some(T_REF));
    runs_unchanged(&field.with_cumulative(&gamma_ref));
    refused_at(&field.with_cumulative(&gamma_hot), T_REF);
    // Uniform field at 450 K under a stress at T_REF: T_ref is the field's
    // value, so the stress's own Γ is the wrong one.
    let uniform = vec![450.0; k];
    let field = base.with_temperatures(&uniform).unwrap();
    assert_eq!(field.reference_temperature(), Some(450.0));
    runs_unchanged(&field.with_cumulative(&gamma_hot));
    let err = run(&field.with_cumulative(&gamma_ref), SEED, 0, 1).unwrap_err();
    refused_at(&field.with_cumulative(&gamma_ref), 450.0);
    assert!(err.to_string().contains("450 K"), "{err}");
    // Without a field a closed form is not probed.
    assert!(run(&base.with_cumulative(&gamma_hot), SEED, 0, 1).is_ok());
    // A step: a probe is at the breakpoint and the quadrature crosses the
    // first segment, so a Γ that misses the step's lower rate is refused.
    let step = Step {
        a: at(T_REF),
        b: at(T_REF).with_voltage(3.8),
        at: [2.0 / g_ref],
    };
    let (ga, gb, t1) = (pl.rate(&step.a), pl.rate(&step.b), step.at[0]);
    let gamma_step = move |t: f64| {
        if t < t1 {
            ga * t
        } else {
            ga * t1 + gb * (t - t1)
        }
    };
    let gamma_b = move |t: f64| gb * t;
    let field = Problem::new(l, NeighbourRule::Face, &pl, &step)
        .unwrap()
        .with_temperatures(&hot)
        .unwrap();
    assert_eq!(field.path(), Path::TimeChange);
    runs_unchanged(&field.with_cumulative(&gamma_step));
    refused_at(&field.with_cumulative(&gamma_b), T_REF);
    // A field map alone, uniform at 0.9 E_ref: the clock's field is scaled
    // by E_u / E_ref (`Problem::clock`), so the Γ at the scaled field runs
    // and the stress's own Γ, which ignores the scale, is refused.
    let em = thermochemical();
    let e_ref = 6.0e8;
    let s_ref = ConstantStress(
        Drive::new(T_REF)
            .with_field(e_ref)
            .with_current_density(1.0),
    );
    let e_u = 0.9 * e_ref;
    let g_u = em.rate(&s_ref.0.with_field(e_u));
    let g_e = em.rate(&s_ref.0);
    assert_ne!(g_u, g_e);
    let gamma_u = move |t: f64| g_u * t;
    let gamma_e = move |t: f64| g_e * t;
    let uniform = vec![Some(e_u); k];
    let field = Problem::new(l, NeighbourRule::Face, &em, &s_ref)
        .unwrap()
        .with_fields(&uniform)
        .unwrap();
    assert_eq!(field.path(), Path::TimeChange);
    assert_eq!(field.reference_temperature(), None);
    runs_unchanged(&field.with_cumulative(&gamma_u));
    match run(&field.with_cumulative(&gamma_e), SEED, 0, 8).unwrap_err() {
        IntegratorError::CumulativeReference {
            expected_k,
            field_scale,
            relative_error,
        } => {
            assert_eq!(expected_k, None);
            assert_eq!(field_scale, e_u / e_ref);
            assert!(relative_error > CUMULATIVE_REL_TOL, "{relative_error}");
        }
        e => panic!("{e}"),
    }
}

/// #206 review, case 1: a ramp from a starting voltage far below breakdown
/// (`g(0)` about 1e-39 under the power law, so `1 / g(0)` is past every
/// finite `Γ`) and a ramp from `0 V` (`g(0) = 0`). The probe is where the
/// clock's `Γ` reaches about 1, so the ramp's own closed form at the
/// stress's 400 K is refused under a uniform 450 K field, and the one at
/// 450 K runs with the bits of `run_sample`. Both shipped ramp closed forms.
#[test]
fn ramp_closed_form_off_the_shared_clock_is_refused() {
    let l = lattice(4, 3);
    let k = l.cell_count() as usize;
    let uniform = vec![450.0; k];
    let pl = power_law();
    let em = thermochemical();
    for v0 in [0.5, 0.0] {
        let ramp = VoltageRamp::new(v0, 0.5, 2.0e-9, T_REF);
        let hot = VoltageRamp::new(v0, 0.5, 2.0e-9, 450.0);
        let field = Problem::new(l, NeighbourRule::Face, &pl, &ramp)
            .unwrap()
            .with_temperatures(&uniform)
            .unwrap();
        assert_eq!(field.path(), Path::TimeChange);
        let (right, wrong) = (
            hot.power_law_cumulative(&pl),
            ramp.power_law_cumulative(&pl),
        );
        runs_unchanged(&field.with_cumulative(&right));
        refused_at(&field.with_cumulative(&wrong), 450.0);
        let field = Problem::new(l, NeighbourRule::Face, &em, &ramp)
            .unwrap()
            .with_temperatures(&uniform)
            .unwrap();
        assert_eq!(field.path(), Path::TimeChange);
        let right = hot.thermochemical_e_cumulative(&em);
        let wrong = ramp.thermochemical_e_cumulative(&em);
        runs_unchanged(&field.with_cumulative(&right));
        refused_at(&field.with_cumulative(&wrong), 450.0);
    }
}

/// #206 review, case 3: the last segment is probed. (a) A step held at
/// `0 V` and then at 3.6 V, whose `Γ` is `0` at the breakpoint: `0 == 0`
/// is no match, so a closed form at 450 K after the step is refused.
/// (b) A step with no end whose closed form is right on the first segment
/// and at 450 K on the last. (c) A finite schedule (`ScheduledStress`,
/// whose breakpoints leave out the end time) with the same mix. A hot-spot
/// field, so `T_ref` is the stress's 400 K.
#[test]
fn closed_form_wrong_on_the_last_segment_is_refused() {
    let l = lattice(4, 3);
    let hot = hot_spot(&l);
    let pl = power_law();
    let at = |t: f64, v: f64| Drive::new(t).with_voltage(v).with_current_density(1.0);
    // (a) A hold at 0 V, then 3.6 V.
    let g_on = pl.rate(&at(T_REF, 3.6));
    let g_on_hot = pl.rate(&at(450.0, 3.6));
    assert_eq!(pl.rate(&at(T_REF, 0.0)), 0.0);
    let t1 = 1.0 / g_on;
    let step = Step {
        a: at(T_REF, 0.0),
        b: at(T_REF, 3.6),
        at: [t1],
    };
    let after = move |g: f64| move |t: f64| if t < t1 { 0.0 } else { g * (t - t1) };
    let p = Problem::new(l, NeighbourRule::Face, &pl, &step)
        .unwrap()
        .with_temperatures(&hot)
        .unwrap();
    assert_eq!(p.path(), Path::TimeChange);
    runs_unchanged(&p.with_cumulative(&after(g_on)));
    refused_at(&p.with_cumulative(&after(g_on_hot)), T_REF);
    // (b) Right on the first segment, at 450 K on the last.
    let (ga, gb) = (pl.rate(&at(T_REF, 3.6)), pl.rate(&at(T_REF, 3.8)));
    let gb_hot = pl.rate(&at(450.0, 3.8));
    let t1 = 2.0 / ga;
    let step = Step {
        a: at(T_REF, 3.6),
        b: at(T_REF, 3.8),
        at: [t1],
    };
    let two = move |g: f64| {
        move |t: f64| {
            if t < t1 {
                ga * t
            } else {
                ga * t1 + g * (t - t1)
            }
        }
    };
    let p = Problem::new(l, NeighbourRule::Face, &pl, &step)
        .unwrap()
        .with_temperatures(&hot)
        .unwrap();
    runs_unchanged(&p.with_cumulative(&two(gb)));
    refused_at(&p.with_cumulative(&two(gb_hot)), T_REF);
    // (c) A finite schedule: a ramp 0 to 3.6 V, then a hold at 3.8 V that
    // ends. Only its last segment's closed form is at 450 K.
    let held = |v: f64| [Terminal::held(v), Terminal::held(0.0)];
    let ramp_up = [
        Terminal::Driven {
            start: 0.0,
            end: 3.6,
        },
        Terminal::held(0.0),
    ];
    let t1 = 4.0;
    let schedule = Schedule::new(vec![
        Segment::new(t1, ramp_up),
        Segment::new(4.0 / gb, held(3.8)),
    ])
    .unwrap();
    let stress = ScheduledStress::new(&schedule, 2.0e-9, T_REF).unwrap();
    let stress_hot = ScheduledStress::new(&schedule, 2.0e-9, 450.0).unwrap();
    assert!(stress.end_time().is_finite());
    assert_eq!(stress.breakpoints(), &[t1]);
    let right = stress.power_law_cumulative(&pl);
    let hot_gamma = stress_hot.power_law_cumulative(&pl);
    let r1 = right(t1);
    let h1 = hot_gamma(t1);
    let mixed = move |t: f64| {
        if t < t1 {
            right(t)
        } else {
            r1 + (hot_gamma(t) - h1)
        }
    };
    let right = stress.power_law_cumulative(&pl);
    let p = Problem::new(l, NeighbourRule::Face, &pl, &stress)
        .unwrap()
        .with_temperatures(&hot)
        .unwrap();
    assert_eq!(p.path(), Path::TimeChange);
    runs_unchanged(&p.with_cumulative(&right));
    refused_at(&p.with_cumulative(&mixed), T_REF);
}

/// #217: a finite ramp whose exponent `γ E` spans 500 or more puts the end
/// probe at a `Γ` (1e200 and above) that no cell can reach, where the fixed
/// quadrature is worse than `CUMULATIVE_REL_TOL`. The probes are capped, so
/// the shipped closed form runs (with the bits of `run_sample`) at every
/// ramp, while the same ramp's closed form at the wrong temperature is still
/// refused. A uniform field at `T_REF`; `ThermochemicalE` as in the report.
#[test]
fn extreme_ramp_closed_form_is_checked_below_the_cap() {
    let l = lattice(4, 3);
    let uniform = vec![T_REF; l.cell_count() as usize];
    let em = thermochemical();
    for volts in [300.0, 400.0, 500.0, 800.0, 1000.0] {
        for duration in [1.0, 1.0e6] {
            let ramp = [
                Terminal::Driven {
                    start: 0.0,
                    end: volts,
                },
                Terminal::held(0.0),
            ];
            let schedule = Schedule::new(vec![Segment::new(duration, ramp)]).unwrap();
            let stress = ScheduledStress::new(&schedule, 2.0e-9, T_REF).unwrap();
            let stress_hot = ScheduledStress::new(&schedule, 2.0e-9, 450.0).unwrap();
            assert!(stress.end_time().is_finite());
            let p = Problem::new(l, NeighbourRule::Face, &em, &stress)
                .unwrap()
                .with_temperatures(&uniform)
                .unwrap();
            assert_eq!(p.path(), Path::TimeChange);
            let right = stress.thermochemical_e_cumulative(&em);
            let wrong = stress_hot.thermochemical_e_cumulative(&em);
            runs_unchanged(&p.with_cumulative(&right));
            refused_at(&p.with_cumulative(&wrong), T_REF);
        }
    }
}
