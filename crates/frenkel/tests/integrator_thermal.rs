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
    Problem, SampleResult, Stress, CUMULATIVE_REL_TOL,
};
use frenkel::kinetics::hydrogen_release::HydrogenRelease;
use frenkel::kinetics::one_over_e::OneOverE;
use frenkel::kinetics::power_law::PowerLaw;
use frenkel::kinetics::thermochemical_e::ThermochemicalE;
use frenkel::kinetics::{Drive, GenerationRate, Quantity, TemperatureScaling};
use frenkel::lattice::{Lattice, NeighbourRule};
use frenkel::parameter::{Parameter, Source};
use frenkel::percolation::Detector;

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

fn close(a: f64, b: f64, rel: f64) -> bool {
    (a - b).abs() <= rel * b.abs()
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
fn general_law_with_a_ramp_or_state_dependent_stress_is_refused() {
    let l = lattice(4, 3);
    let temps = hot_spot(&l);
    let law = thermochemical();
    let refused = Problem::new(l, NeighbourRule::Face, &law, &Ramp)
        .unwrap()
        .with_temperatures(&temps);
    assert_eq!(refused.unwrap_err(), IntegratorError::NonUniformTemperature);
    struct Counting;
    impl Stress for Counting {
        fn drive(&self, _t: f64, n: u32) -> Drive {
            Drive::new(T_REF).with_field(6.0e8 + 1.0e6 * f64::from(n))
        }
        fn is_state_dependent(&self) -> bool {
            true
        }
        fn is_piecewise_constant(&self) -> bool {
            true
        }
    }
    let refused = Problem::new(l, NeighbourRule::Face, &law, &Counting)
        .unwrap()
        .with_temperatures(&temps);
    assert_eq!(refused.unwrap_err(), IntegratorError::NonUniformTemperature);
    // A uniform field is always accepted: every cell shares one clock.
    let warm = vec![450.0; l.cell_count() as usize];
    let p = Problem::new(l, NeighbourRule::Face, &law, &Ramp)
        .unwrap()
        .with_temperatures(&warm)
        .unwrap();
    assert_eq!(p.path(), Path::TimeChange);
    assert_eq!(p.reference_temperature(), Some(450.0));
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

/// `run` returns `Ok` and the same bits as `run_sample` (which does not
/// probe), so the probe changes no result of a matching closed form.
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
            relative_error,
        } => {
            assert_eq!(expected_k, reference);
            assert!(relative_error > CUMULATIVE_REL_TOL, "{relative_error}");
        }
        e => panic!("{e}"),
    }
}

#[test]
fn closed_form_at_another_temperature_is_refused() {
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
    // and no end, so the probe is at 1 / g(0).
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
    // A step: the probe is at the breakpoint and the quadrature crosses the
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
}
