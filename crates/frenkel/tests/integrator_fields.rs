//! The M2 integrator under a static per-cell field (issue #174).
//!
//! References, all computed in the test:
//!
//! - a brute-force per-cell reference: every vacant dielectric cell keeps its
//!   own rate `law.rate(drive(t, n))` with the field `E(t) · E_i / E_ref`
//!   and its own temperature, and its own unconsumed hazard, and the whole
//!   lattice is advanced to the next event or breakpoint (the reference of
//!   `integrator_thermal.rs`, extended to per-cell fields and conductors);
//! - the run without a field, for a uniform field at the reference;
//! - the weights `(E_i / E_ref)^n · h_T,i` written out from their formula.
//!
//! The last tests (issue #207) cover a field map together with the Joule
//! feedback of #172 and with the state-dependent refresh of #180, against a
//! brute force that recomputes the temperatures at every event.
//!
//! The rate law here is a test stub, `rate = λ (E/E_0)^n exp[(E_a/k)(1/T_0 −
//! 1/T)]`, not a physics model: the shape of a power law in the field with
//! an Arrhenius factor, so that it can declare both
//! [`FieldScaling::PowerLaw`] and [`TemperatureScaling::Arrhenius`]. Every
//! constant, field profile and stress is illustrative and `assumed`
//! (`docs/data-provenance.md`, "field weight test inputs").

use frenkel::constants::BOLTZMANN;
use frenkel::fieldmap::{field_map, FieldMapSpec};
use frenkel::integrator::{
    run, run_sample_with_events, variate, ConstantStress, Event, IntegratorError, JouleFeedback,
    Path, Problem, SampleResult, Stress, StressFailure,
};
use frenkel::kinetics::one_over_e::OneOverE;
use frenkel::kinetics::thermochemical_e::ThermochemicalE;
use frenkel::kinetics::{
    Bounds, Drive, DriveKind, FieldScaling, GenerationRate, NamedParameter, Quantity,
    TemperatureScaling, Validity,
};
use frenkel::lattice::{Lattice, NeighbourRule};
use frenkel::parameter::{Parameter, Source};
use frenkel::percolation::Detector;
use frenkel::testing::assert_f64_bits_identical_across_threads;

const A0: f64 = 0.5e-9;
const T_REF: f64 = 400.0;
/// The stress's field at `t = 0`, V/m: `E_ref` of every map here.
const E_REF: f64 = 1.0e9;
const SEED: u64 = 47;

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

/// The test stub: `λ (E/E_0)^n exp[(E_a/k)(1/T_0 − 1/T)]`, field-driven and
/// separable. `general` drops both scaling declarations (same rates).
struct Stub {
    exponent: f64,
    activation: f64,
    general: bool,
    params: [NamedParameter; 1],
}

impl Stub {
    fn new(exponent: f64) -> Self {
        Self {
            exponent,
            activation: BOLTZMANN.value() * 3000.0,
            general: false,
            params: [NamedParameter {
                name: "lambda_ref",
                parameter: assumed(1.0, "1/s"),
            }],
        }
    }

    fn general(mut self) -> Self {
        self.general = true;
        self
    }
}

impl GenerationRate for Stub {
    fn name(&self) -> &'static str {
        "field power-law stub"
    }
    fn drive_kind(&self) -> DriveKind {
        DriveKind::Field
    }
    fn rate(&self, d: &Drive) -> f64 {
        let e = d.field.expect("checked");
        (e / E_REF).powf(self.exponent)
            * (self.activation / BOLTZMANN.value() * (1.0 / T_REF - 1.0 / d.temperature)).exp()
    }
    fn is_separable(&self) -> bool {
        true
    }
    fn field_scaling(&self) -> FieldScaling {
        if self.general {
            FieldScaling::General
        } else {
            FieldScaling::PowerLaw {
                exponent: self.exponent,
            }
        }
    }
    fn temperature_scaling(&self) -> TemperatureScaling {
        if self.general {
            TemperatureScaling::General
        } else {
            TemperatureScaling::Arrhenius {
                activation_energy: self.activation,
            }
        }
    }
    fn parameters(&self) -> &[NamedParameter] {
        &self.params
    }
    fn validity(&self) -> Validity {
        Validity {
            field: Bounds::new(Some(0.1 * E_REF), Some(1.05 * E_REF)),
            ..Validity::UNBOUNDED
        }
    }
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

/// True for the conductor cells of [`field_profile`]: the top layer of the
/// `x = 0` row, a ridge of the top electrode.
fn is_conductor(l: &Lattice, c: u32) -> bool {
    let (x, _, z) = l.coords(c);
    x == 0 && z + 1 == l.dims().2
}

/// A field peak in the middle of the lattice, `E_REF (0.7 + 0.6 / (1 + r²))`
/// with `r` the distance from the centre in cells, so some cells are below
/// and some above `E_ref`; `None` on the conductor ridge.
fn field_profile(l: &Lattice) -> Vec<Option<f64>> {
    let (nx, ny, nz) = l.dims();
    let centre = |n: u32| f64::from(n - 1) / 2.0;
    (0..l.cell_count())
        .map(|c| {
            if is_conductor(l, c) {
                return None;
            }
            let (x, y, z) = l.coords(c);
            let r2 = (f64::from(x) - centre(nx)).powi(2)
                + (f64::from(y) - centre(ny)).powi(2)
                + (f64::from(z) - centre(nz)).powi(2);
            Some(E_REF * (0.7 + 0.6 / (1.0 + r2)))
        })
        .collect()
}

/// A temperature gradient along `y`, 380 K to 440 K.
fn temperature_profile(l: &Lattice) -> Vec<f64> {
    let ny = f64::from(l.dims().1 - 1);
    (0..l.cell_count())
        .map(|c| 380.0 + 60.0 * f64::from(l.coords(c).1) / ny)
        .collect()
}

/// Constant drive `a` until `at`, then `b`.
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

/// The field rises with the defect count: `E = E_ref (1 + 0.2 n / K)`.
struct Feedback {
    cells: u32,
}

impl Stress for Feedback {
    fn drive(&self, _t: f64, n: u32) -> Drive {
        Drive::new(T_REF)
            .with_field(E_REF * (1.0 + 0.2 * f64::from(n) / f64::from(self.cells)))
            .with_current_density(1.0)
    }
    fn is_state_dependent(&self) -> bool {
        true
    }
    fn is_piecewise_constant(&self) -> bool {
        true
    }
}

/// A linear field ramp: not piecewise constant.
struct Ramp;

impl Stress for Ramp {
    fn drive(&self, t: f64, _: u32) -> Drive {
        Drive::new(T_REF).with_field(E_REF * (1.0 + t))
    }
    fn is_piecewise_constant(&self) -> bool {
        false
    }
}

fn constant() -> ConstantStress {
    ConstantStress(
        Drive::new(T_REF)
            .with_field(E_REF)
            .with_current_density(1.0),
    )
}

/// Brute force: every vacant dielectric cell has its own rate, at its own
/// field `E(t) · E_i / E_ref` and temperature, and its own unconsumed
/// hazard; all are advanced to the next event or breakpoint. A conductor
/// never fires. Returns the cells in event order, `t_BD` and `Q_BD`.
fn brute_force(
    l: Lattice,
    law: &dyn GenerationRate,
    stress: &dyn Stress,
    fields: &[Option<f64>],
    e_ref: f64,
    temps: Option<&[f64]>,
    sample: u32,
) -> (Vec<u32>, f64, f64) {
    let cells = l.cell_count() as usize;
    let mut detector = Detector::new(l, NeighbourRule::Face);
    let mut left: Vec<Option<f64>> = (0..l.cell_count())
        .map(|c| fields[c as usize].map(|_| variate(SEED, sample, c)))
        .collect();
    let (mut t, mut q, mut n) = (0.0_f64, 0.0_f64, 0_u32);
    let mut order = Vec::new();
    loop {
        let drive = stress.drive(t, n);
        let j = drive.current_density.unwrap_or(0.0);
        let rates: Vec<f64> = (0..cells)
            .map(|c| {
                fields[c].map_or(0.0, |e| {
                    law.rate(&Drive {
                        field: Some(drive.field.unwrap() * (e / e_ref)),
                        temperature: temps.map_or(drive.temperature, |t| t[c]),
                        ..drive
                    })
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
    law: &dyn GenerationRate,
    stress: &dyn Stress,
    fields: &[Option<f64>],
    temps: Option<&[f64]>,
) {
    let l = *p.lattice();
    let e_ref = p.reference_field().expect("a field map");
    for sample in 0..25 {
        let (r, events) = run_sample_with_events(p, SEED, sample);
        let (order, t, q) = brute_force(l, law, stress, fields, e_ref, temps, sample);
        let cells: Vec<u32> = events.iter().map(|e| e.cell).collect();
        assert_eq!(cells, order, "sample {sample}");
        assert_eq!(r.defects as usize, order.len());
        let tr = r.t_bd.unwrap();
        assert!(close(tr, t, 1e-12), "sample {sample}: {tr} vs {t}");
        assert!(close(r.q_bd.unwrap(), q, 1e-12));
        assert!(events.windows(2).all(|w| w[0].time <= w[1].time));
        assert!(cells.iter().all(|&c| fields[c as usize].is_some()));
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
    let uniform = vec![Some(E_REF); k];
    let stub = Stub::new(4.0);
    let em = thermochemical();
    let oe = OneOverE::new(1.0, 1.0e9, 5.0e9);
    let c = constant();
    let step = Step {
        a: c.0,
        b: c.0.with_field(1.1 * E_REF).with_current_density(2.0),
        at: [0.3],
    };
    let fb = Feedback {
        cells: l.cell_count(),
    };
    let g = stub.rate(&c.0);
    let gamma = move |t: f64| g * t;
    let temps = temperature_profile(&l);
    let cases: [(&dyn GenerationRate, &dyn Stress, Path); 6] = [
        (&stub, &c, Path::TimeChange),
        (&stub, &step, Path::TimeChange),
        (&stub, &fb, Path::NextReaction),
        (&em, &c, Path::TimeChange),
        (&em, &step, Path::TimeChange),
        (&oe, &c, Path::TimeChange),
    ];
    for (law, s, path) in cases {
        let plain = Problem::new(l, face, law, s).unwrap();
        assert_eq!(plain.path(), path);
        let field = plain.with_fields(&uniform).unwrap();
        assert_eq!(field.path(), path);
        assert_eq!(field.weights(), None);
        assert_eq!(field.reference_field(), Some(E_REF));
        assert_bit_identical(&plain, &field);
    }
    // A closed-form Γ.
    let plain = Problem::new(l, face, &stub, &c)
        .unwrap()
        .with_cumulative(&gamma);
    assert_bit_identical(&plain, &plain.with_fields(&uniform).unwrap());
    // With a temperature field, set before or after the field map: the
    // weights and every bit are those of the temperature alone.
    for (law, s) in [
        (&stub as &dyn GenerationRate, &c as &dyn Stress),
        (&stub, &fb),
        (&em, &c),
    ] {
        let thermal = Problem::new(l, face, law, s)
            .unwrap()
            .with_temperatures(&temps)
            .unwrap();
        let after = thermal.with_fields(&uniform).unwrap();
        let before = Problem::new(l, face, law, s)
            .unwrap()
            .with_fields(&uniform)
            .unwrap()
            .with_temperatures(&temps)
            .unwrap();
        for p in [&after, &before] {
            assert_eq!(p.path(), thermal.path());
            assert_eq!(
                p.weights()
                    .map(|w| w.iter().map(|x| x.to_bits()).collect::<Vec<_>>()),
                thermal
                    .weights()
                    .map(|w| w.iter().map(|x| x.to_bits()).collect::<Vec<_>>())
            );
            assert_bit_identical(&thermal, p);
        }
    }
}

#[test]
fn weights_are_the_field_weight_times_the_temperature_weight() {
    let l = lattice(4, 3);
    let fields = field_profile(&l);
    let temps = temperature_profile(&l);
    let stub = Stub::new(4.0);
    let c = constant();
    let field_only = Problem::new(l, NeighbourRule::Face, &stub, &c)
        .unwrap()
        .with_fields(&fields)
        .unwrap();
    let both = field_only.with_temperatures(&temps).unwrap();
    let swapped = Problem::new(l, NeighbourRule::Face, &stub, &c)
        .unwrap()
        .with_temperatures(&temps)
        .unwrap()
        .with_fields(&fields)
        .unwrap();
    let ea_over_k = stub.activation / BOLTZMANN.value();
    let he = field_only.weights().expect("non-uniform power-law weights");
    let h = both.weights().expect("weights");
    for (i, f) in fields.iter().enumerate() {
        let want_e = f.map_or(0.0, |e| (e / E_REF).powf(4.0));
        assert!(close(he[i], want_e, 1e-15), "cell {i}");
        let want_t = (ea_over_k * (1.0 / T_REF - 1.0 / temps[i])).exp();
        assert!(close(h[i], want_e * want_t, 1e-14), "cell {i}");
        if f.is_none() {
            assert_eq!(h[i], 0.0);
        }
    }
    assert_eq!(swapped.weights(), both.weights());
    assert_bit_identical(&both, &swapped);
}

#[test]
fn power_law_field_matches_brute_force_on_both_shared_clock_paths() {
    let l = lattice(4, 3);
    let fields = field_profile(&l);
    let temps = temperature_profile(&l);
    let stub = Stub::new(4.0);
    let c = constant();
    let p0 = Problem::new(l, NeighbourRule::Face, &stub, &c)
        .unwrap()
        .with_fields(&fields)
        .unwrap();
    let step = Step {
        a: c.0,
        b: c.0.with_field(1.15 * E_REF).with_current_density(3.0),
        at: [0.5 * typical_t_bd(&p0)],
    };
    let fb = Feedback {
        cells: l.cell_count(),
    };
    for (s, path) in [
        (&c as &dyn Stress, Path::TimeChange),
        (&step, Path::TimeChange),
        (&fb, Path::NextReaction),
    ] {
        let p = Problem::new(l, NeighbourRule::Face, &stub, s)
            .unwrap()
            .with_fields(&fields)
            .unwrap();
        assert_eq!(p.path(), path);
        check_against_brute_force(&p, &stub, s, &fields, None);
        let p = p.with_temperatures(&temps).unwrap();
        assert_eq!(p.path(), path);
        check_against_brute_force(&p, &stub, s, &fields, Some(&temps));
    }
}

#[test]
fn general_field_law_takes_per_cell_hazards_or_is_refused() {
    let l = lattice(4, 3);
    let fields = field_profile(&l);
    let temps = temperature_profile(&l);
    let em = thermochemical();
    let general = Stub::new(4.0).general();
    let c = ConstantStress(
        Drive::new(T_REF)
            .with_field(6.0e8)
            .with_current_density(1.0),
    );
    // The map holds at the stress's field: rescale the profile to 6e8 V/m.
    let em_fields: Vec<Option<f64>> = fields.iter().map(|f| f.map(|e| e * 0.6)).collect();
    let p0 = Problem::new(l, NeighbourRule::Face, &em, &c)
        .unwrap()
        .with_fields(&em_fields)
        .unwrap();
    assert_eq!(p0.path(), Path::PerCellHazards);
    assert_eq!(p0.weights(), None);
    let step = Step {
        a: c.0,
        b: c.0.with_field(7.0e8).with_current_density(3.0),
        at: [0.5 * typical_t_bd(&p0)],
    };
    for s in [&c as &dyn Stress, &step] {
        let p = Problem::new(l, NeighbourRule::Face, &em, s)
            .unwrap()
            .with_fields(&em_fields)
            .unwrap();
        assert_eq!(p.reference_field(), Some(6.0e8));
        check_against_brute_force(&p, &em, s, &em_fields, None);
        let p = p.with_temperatures(&temps).unwrap();
        assert_eq!(p.path(), Path::PerCellHazards);
        check_against_brute_force(&p, &em, s, &em_fields, Some(&temps));
    }
    // A power-law stub without the declaration takes the same path and
    // agrees with the weighted run of the declared one.
    let stub = Stub::new(4.0);
    let s = constant();
    let per_cell = Problem::new(l, NeighbourRule::Face, &general, &s)
        .unwrap()
        .with_fields(&fields)
        .unwrap();
    assert_eq!(per_cell.path(), Path::PerCellHazards);
    check_against_brute_force(&per_cell, &general, &s, &fields, None);
    let weighted = Problem::new(l, NeighbourRule::Face, &stub, &s)
        .unwrap()
        .with_fields(&fields)
        .unwrap();
    for (a, b) in run(&per_cell, SEED, 0, 20)
        .unwrap()
        .iter()
        .zip(&run(&weighted, SEED, 0, 20).unwrap())
    {
        assert_eq!(a.last_defect, b.last_defect);
        assert_eq!(a.defects, b.defects);
        assert!(close(a.t_bd.unwrap(), b.t_bd.unwrap(), 1e-12));
    }
    // A ramp or a state-dependent stress is refused under a non-uniform field.
    for s in [
        &Ramp as &dyn Stress,
        &Feedback {
            cells: l.cell_count(),
        },
    ] {
        let refused = Problem::new(l, NeighbourRule::Face, &general, s)
            .unwrap()
            .with_fields(&fields);
        assert_eq!(refused.unwrap_err(), IntegratorError::NonUniformField);
    }
    // A uniform dielectric field is always accepted, conductors included:
    // every dielectric cell shares one clock and a conductor has weight 0.
    let masked: Vec<Option<f64>> = fields.iter().map(|f| f.map(|_| E_REF)).collect();
    let p = Problem::new(l, NeighbourRule::Face, &general, &Ramp)
        .unwrap()
        .with_fields(&masked)
        .unwrap();
    assert_eq!(p.path(), Path::TimeChange);
    let w = p.weights().unwrap();
    assert!(w
        .iter()
        .zip(&masked)
        .all(|(&h, f)| h == if f.is_some() { 1.0 } else { 0.0 }));
}

#[test]
fn uniform_field_off_the_reference_equals_the_run_at_that_field() {
    let l = lattice(4, 3);
    let k = l.cell_count() as usize;
    let em = thermochemical();
    let stub = Stub::new(4.0);
    for (law, e_ref) in [(&em as &dyn GenerationRate, 6.0e8), (&stub, E_REF)] {
        for factor in [0.9, 1.1] {
            let s_ref = ConstantStress(
                Drive::new(T_REF)
                    .with_field(e_ref)
                    .with_current_density(1.0),
            );
            let s_at = ConstantStress(s_ref.0.with_field(e_ref * factor));
            let uniform = vec![Some(e_ref * factor); k];
            let field = Problem::new(l, NeighbourRule::Face, law, &s_ref)
                .unwrap()
                .with_fields(&uniform)
                .unwrap();
            assert_eq!(field.weights(), None);
            let direct = Problem::new(l, NeighbourRule::Face, law, &s_at).unwrap();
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

/// [`Path::PerCellTimeChange`] (#173) reads only the temperatures, so a
/// field map there is accepted only when it changes nothing (no conductor,
/// every cell at `E_ref`): bit-identical to the run without it. Any other
/// map is refused in both call orders, never silently dropped, so a
/// conductor cell can never fire on that path.
#[test]
fn per_cell_time_change_takes_only_a_no_op_field_map() {
    let l = lattice(4, 3);
    let k = l.cell_count() as usize;
    let face = NeighbourRule::Face;
    let temps = temperature_profile(&l);
    let fields = field_profile(&l);
    assert!(fields.iter().any(Option::is_none));
    let general = Stub::new(4.0).general();
    let em = thermochemical();
    let at_ref = vec![Some(E_REF); k];
    let masked: Vec<Option<f64>> = fields.iter().map(|f| f.map(|_| E_REF)).collect();
    let off_ref = vec![Some(0.8 * E_REF); k];
    let all_conductor = vec![None; k];
    // The bit-identity runs use the stub only (the thermochemical law is
    // checked for the path choice).
    for (law, run_it) in [(&general as &dyn GenerationRate, true), (&em, false)] {
        let thermal = Problem::new(l, face, law, &Ramp)
            .unwrap()
            .with_temperatures(&temps)
            .unwrap();
        assert_eq!(thermal.path(), Path::PerCellTimeChange);
        // Conductor cells (with a uniform dielectric field at E_ref, or
        // every cell a conductor), and a uniform field off E_ref: refused
        // in both orders.
        for map in [&masked, &off_ref, &all_conductor] {
            assert_eq!(
                thermal.with_fields(map).unwrap_err(),
                IntegratorError::FieldOnPerCellTimeChange
            );
            let fields_first = Problem::new(l, face, law, &Ramp)
                .unwrap()
                .with_fields(map)
                .unwrap();
            assert_ne!(fields_first.path(), Path::PerCellTimeChange);
            assert_eq!(
                fields_first.with_temperatures(&temps).unwrap_err(),
                IntegratorError::FieldOnPerCellTimeChange
            );
        }
        // A non-uniform field under a ramp is refused in both orders too
        // (a `General` field law: `NonUniformField`, as without a
        // temperature field).
        assert_eq!(
            thermal.with_fields(&fields).unwrap_err(),
            IntegratorError::NonUniformField
        );
        assert_eq!(
            Problem::new(l, face, law, &Ramp)
                .unwrap()
                .with_fields(&fields)
                .unwrap_err(),
            IntegratorError::NonUniformField
        );
        // A uniform map at E_ref with no conductor is accepted in both
        // orders and changes nothing.
        let after = thermal.with_fields(&at_ref).unwrap();
        let before = Problem::new(l, face, law, &Ramp)
            .unwrap()
            .with_fields(&at_ref)
            .unwrap()
            .with_temperatures(&temps)
            .unwrap();
        for p in [&after, &before] {
            assert_eq!(p.path(), Path::PerCellTimeChange);
            assert_eq!(p.early_exit(), thermal.early_exit());
            assert_eq!(p.weights(), None);
            assert_eq!(p.reference_field(), Some(E_REF));
        }
        if run_it {
            assert_bit_identical(&thermal, &after);
            assert_bit_identical(&thermal, &before);
        }
    }
    // A field map on a path other than the per-cell time change is
    // unaffected: the same conductor map under a uniform temperature (the
    // shared clock) is accepted, and its conductors never fire.
    let warm = vec![T_REF; k];
    let p = Problem::new(l, face, &general, &Ramp)
        .unwrap()
        .with_fields(&masked)
        .unwrap()
        .with_temperatures(&warm)
        .unwrap();
    assert_eq!(p.path(), Path::TimeChange);
    for sample in 0..10 {
        let (_, events) = run_sample_with_events(&p, SEED, sample);
        assert!(events.iter().all(|e| !is_conductor(&l, e.cell)));
    }
}

#[test]
fn conductor_cells_never_fire_and_are_not_defects() {
    // A real field map: a recessed top electrode puts conductor cells in
    // the top layer of the lattice, and the map is solved at 1 V, the
    // stress's field V / gap at t = 0.
    let (n, layers) = (5, 4);
    let a0 = 1.0e-9;
    let side = f64::from(n) * a0;
    let lat = Lattice::from_parameters(
        assumed(a0, "m"),
        assumed(side * side, "m^2"),
        assumed(f64::from(layers) * a0, "m"),
    )
    .unwrap();
    let recess = (0..n * n).map(|c| u32::from(c % n >= 3)).collect();
    let map = field_map(
        &FieldMapSpec::new(lat, vec![3.9; layers as usize], 1.0)
            .with_refine(2)
            .with_recess(recess),
    )
    .unwrap();
    let fields = map.as_slice();
    let conductors: Vec<u32> = (0..lat.cell_count())
        .filter(|&c| fields[c as usize].is_none())
        .collect();
    assert!(!conductors.is_empty());
    let gap = f64::from(layers) * a0;
    let stub = Stub::new(4.0);
    let c = ConstantStress(
        Drive::new(T_REF)
            .with_field(1.0 / gap)
            .with_current_density(1.0),
    );
    let p = Problem::new(lat, NeighbourRule::Face, &stub, &c)
        .unwrap()
        .with_fields(fields)
        .unwrap();
    assert_eq!(p.reference_field(), Some(1.0 / gap));
    let w = p.weights().unwrap();
    assert!(conductors.iter().all(|&c| w[c as usize] == 0.0));
    let mut total_defects = 0;
    for sample in 0..40 {
        let (r, events) = run_sample_with_events(&p, SEED, sample);
        assert!(r.t_bd.is_some());
        assert_eq!(r.defects as usize, events.len());
        assert!(events.iter().all(|e| fields[e.cell as usize].is_some()));
        total_defects += r.defects;
    }
    assert!(total_defects > 0);
    // A stress that stops early: the defects counted at the end are
    // dielectric cells whose key was reached, never a conductor.
    struct Until(ConstantStress, f64);
    impl Stress for Until {
        fn drive(&self, t: f64, n: u32) -> Drive {
            self.0.drive(t, n)
        }
        fn is_piecewise_constant(&self) -> bool {
            true
        }
        fn end_time(&self) -> f64 {
            self.1
        }
    }
    let t_typ = typical_t_bd(&p);
    let early = Until(c, 0.2 * t_typ);
    let p = Problem::new(lat, NeighbourRule::Face, &stub, &early)
        .unwrap()
        .with_fields(fields)
        .unwrap();
    for sample in 0..40 {
        let (r, events) = run_sample_with_events(&p, SEED, sample);
        assert_eq!(r.defects as usize, events.len());
        assert!(events.iter().all(|e| fields[e.cell as usize].is_some()));
    }
    // Every cell a conductor: nothing ever fires.
    let none = vec![None; lat.cell_count() as usize];
    let p = Problem::new(lat, NeighbourRule::Face, &stub, &c)
        .unwrap()
        .with_fields(&none)
        .unwrap();
    for r in run(&p, SEED, 0, 3).unwrap() {
        assert_eq!((r.t_bd, r.defects), (None, 0));
    }
}

#[test]
fn fields_outside_validity_are_reported_at_their_extremes() {
    let l = lattice(4, 3);
    let fields = field_profile(&l); // 0.7 E_ref to 1.1 E_ref on this lattice
    let stub = Stub::new(4.0);
    let c = constant();
    let p = Problem::new(l, NeighbourRule::Face, &stub, &c)
        .unwrap()
        .with_fields(&fields)
        .unwrap();
    let hi = fields.iter().flatten().copied().fold(0.0, f64::max);
    assert!(hi > 1.05 * E_REF);
    for r in run(&p, SEED, 0, 5).unwrap() {
        let f: Vec<_> = r
            .out_of_range
            .iter()
            .filter(|o| o.quantity == Quantity::Field)
            .collect();
        assert_eq!(f.len(), 1, "{:?}", r.out_of_range);
        assert_eq!(f[0].value, E_REF * (hi / E_REF));
    }
    let plain = Problem::new(l, NeighbourRule::Face, &stub, &c).unwrap();
    assert!(run(&plain, SEED, 0, 1).unwrap()[0].out_of_range.is_empty());
}

#[test]
fn bad_fields_are_typed_errors() {
    let l = lattice(3, 2);
    let k = l.cell_count() as usize;
    let stub = Stub::new(4.0);
    let c = constant();
    let p = || Problem::new(l, NeighbourRule::Face, &stub, &c).unwrap();
    assert_eq!(
        p().with_fields(&vec![Some(E_REF); k + 1]).unwrap_err(),
        IntegratorError::FieldCount {
            expected: k,
            found: k + 1
        }
    );
    for bad in [f64::NAN, f64::INFINITY, 0.0, -5.0] {
        let mut f = vec![Some(E_REF); k];
        f[3] = Some(bad);
        assert!(matches!(
            p().with_fields(&f),
            Err(IntegratorError::BadField { cell: Some(3), .. })
        ));
    }
    // A stress that sets no field has no reference.
    let v = ConstantStress(Drive::new(T_REF).with_voltage(1.0));
    let pl = frenkel::kinetics::power_law::PowerLaw::new(2.0e-9).unwrap();
    let err = Problem::new(l, NeighbourRule::Face, &pl, &v)
        .unwrap()
        .with_fields(&vec![Some(E_REF); k])
        .unwrap_err();
    assert!(matches!(
        err,
        IntegratorError::BadField {
            cell: None,
            value
        } if value.is_nan()
    ));
    assert!(err.to_string().contains("reference field"));
    // A field weight that overflows: refused, not silently infinite.
    let steep = Stub::new(400.0);
    let mut f = vec![Some(E_REF); k];
    f[5] = Some(100.0 * E_REF);
    let err = Problem::new(l, NeighbourRule::Face, &steep, &c)
        .unwrap()
        .with_fields(&f)
        .unwrap_err();
    assert_eq!(
        err,
        IntegratorError::FieldWeightOutOfRange {
            cell: 5,
            field: 100.0 * E_REF
        }
    );
    assert!(err.to_string().contains("cell 5"));
    // Each weight in range, the product out of range: refused whichever of
    // the two maps comes last.
    let mut f = vec![Some(E_REF); k];
    f[2] = Some(1.0e-75 * E_REF); // h_E = 1e-300
    let mut t = vec![T_REF; k];
    t[2] = 20.0; // h_T = exp(3000 (1/400 − 1/20)) ≈ 1.6e-62; product 0
    let fields_last = Problem::new(l, NeighbourRule::Face, &stub, &c)
        .unwrap()
        .with_temperatures(&t)
        .unwrap()
        .with_fields(&f);
    let temps_last = Problem::new(l, NeighbourRule::Face, &stub, &c)
        .unwrap()
        .with_fields(&f)
        .unwrap()
        .with_temperatures(&t);
    for r in [fields_last, temps_last] {
        assert_eq!(
            r.unwrap_err(),
            IntegratorError::FieldWeightOutOfRange {
                cell: 2,
                field: 1.0e-75 * E_REF
            }
        );
    }
}

fn workload(law: &dyn GenerationRate, stress: &dyn Stress, path: Path, seed: u64) -> Vec<f64> {
    let l = lattice(6, 6);
    let fields = field_profile(&l);
    let temps = temperature_profile(&l);
    let p = Problem::new(l, NeighbourRule::Face, law, stress)
        .unwrap()
        .with_fields(&fields)
        .unwrap()
        .with_temperatures(&temps)
        .unwrap();
    assert_eq!(p.path(), path);
    let mut out: Vec<f64> = p.weights().unwrap_or_default();
    for r in run(&p, seed, 0, 128).unwrap() {
        out.extend([
            f64::from(r.sample),
            f64::from(r.defects),
            r.last_defect.map_or(-1.0, f64::from),
            r.t_bd.unwrap_or(-1.0),
            r.q_bd.unwrap_or(-1.0),
        ]);
    }
    out
}

#[test]
fn field_weighted_runs_are_bit_identical_on_1_2_and_8_threads() {
    let stub = Stub::new(4.0);
    let general = Stub::new(4.0).general();
    let c = constant();
    let fb = Feedback { cells: 6 * 6 * 6 };
    let cases: [(&dyn GenerationRate, &dyn Stress, Path); 3] = [
        (&stub, &c, Path::TimeChange),
        (&stub, &fb, Path::NextReaction),
        (&general, &c, Path::PerCellHazards),
    ];
    for (law, s, path) in cases {
        for seed in [0, 1, u64::MAX] {
            let v = assert_f64_bits_identical_across_threads(|| workload(law, s, path, seed));
            assert!(v.iter().all(|x| x.is_finite()));
        }
    }
}

// ---------------------------------------------------------------------------
// A field map with Joule feedback (#172) and with the state-dependent refresh
// (#180), issue #207.
// ---------------------------------------------------------------------------

/// A pure stand-in for the electro-thermal loop: the injected power grows by
/// 5% per defect and every cell's temperature by 15% of its start value per
/// `K` defects, `T_i(n) = T_i(0) (1 + 0.15 n / K)`. At zero defects it is the
/// start field, as `with_joule_feedback` requires.
struct Joule {
    start: Vec<f64>,
}

impl Joule {
    fn temperatures_at(&self, defects: usize) -> Vec<f64> {
        let k = self.start.len() as f64;
        self.start
            .iter()
            .map(|t| t * (1.0 + 0.15 * defects as f64 / k))
            .collect()
    }
}

impl JouleFeedback for Joule {
    fn power(&self, _: &Drive, defects: &[u32]) -> Result<f64, StressFailure> {
        Ok(1.0e-7 * (1.0 + 0.05 * defects.len() as f64))
    }
    fn temperatures(
        &self,
        _: &Drive,
        defects: &[u32],
        out: &mut [f64],
    ) -> Result<(), StressFailure> {
        out.copy_from_slice(&self.temperatures_at(defects.len()));
        Ok(())
    }
}

/// Brute force for the fully coupled case `epsilon_P = 0`: as
/// [`brute_force`], but the temperature field is recomputed from the defect
/// set at every event. Returns the cells in event order and `t_BD`.
fn brute_force_joule(
    l: Lattice,
    law: &dyn GenerationRate,
    drive: Drive,
    fields: &[Option<f64>],
    e_ref: f64,
    joule: &Joule,
    sample: u32,
) -> (Vec<u32>, f64) {
    let mut detector = Detector::new(l, NeighbourRule::Face);
    let mut left: Vec<Option<f64>> = (0..l.cell_count())
        .map(|c| fields[c as usize].map(|_| variate(SEED, sample, c)))
        .collect();
    let (mut t, mut order) = (0.0_f64, Vec::new());
    loop {
        let temps = joule.temperatures_at(order.len());
        let rates: Vec<f64> = (0..l.cell_count() as usize)
            .map(|c| {
                fields[c].map_or(0.0, |e| {
                    law.rate(&Drive {
                        field: Some(drive.field.unwrap() * (e / e_ref)),
                        temperature: temps[c],
                        ..drive
                    })
                })
            })
            .collect();
        let (c, at) = left
            .iter()
            .enumerate()
            .filter_map(|(c, x)| x.filter(|_| rates[c] > 0.0).map(|x| (c, t + x / rates[c])))
            .min_by(|a, b| a.1.total_cmp(&b.1).then(a.0.cmp(&b.0)))
            .expect("a vacant cell with a positive rate");
        for (i, x) in left.iter_mut().enumerate() {
            if let Some(x) = x {
                *x = (*x - rates[i] * (at - t)).max(0.0);
            }
        }
        t = at;
        left[c] = None;
        let c = u32::try_from(c).unwrap();
        order.push(c);
        if detector.add(c) {
            return (order, t);
        }
    }
}

/// A map that is `E_ref` on every dielectric cell and `None` on the ridge.
fn uniform_masked(l: &Lattice) -> Vec<Option<f64>> {
    field_profile(l).iter().map(|f| f.map(|_| E_REF)).collect()
}

/// Both call orders of `with_fields` and `with_joule_feedback` against the
/// brute force and against each other, on `fields`.
fn check_joule_with_fields(l: Lattice, law: &dyn GenerationRate, fields: &[Option<f64>]) {
    let c = constant();
    let joule = Joule {
        start: temperature_profile(&l),
    };
    let base = Problem::new(l, NeighbourRule::Face, law, &c)
        .unwrap()
        .with_temperatures(&joule.start)
        .unwrap();
    let fields_first = base
        .with_fields(fields)
        .unwrap()
        .with_joule_feedback(&joule, 0.0)
        .unwrap();
    let feedback_first = base
        .with_joule_feedback(&joule, 0.0)
        .unwrap()
        .with_fields(fields)
        .unwrap();
    for p in [&fields_first, &feedback_first] {
        assert_eq!(p.path(), Path::PerCellHazards);
        assert_eq!(p.reference_field(), Some(E_REF));
    }
    assert_bit_identical(&fields_first, &feedback_first);
    for sample in 0..40 {
        let (r, events) = run_sample_with_events(&fields_first, SEED, sample);
        let (order, t) = brute_force_joule(l, law, c.0, fields, E_REF, &joule, sample);
        let cells: Vec<u32> = events.iter().map(|e| e.cell).collect();
        assert_eq!(cells, order, "sample {sample}");
        let tr = r.t_bd.unwrap();
        assert!(close(tr, t, 1e-9), "sample {sample}: {tr} vs {t}");
        // No event lands on a conductor.
        assert!(cells.iter().all(|&x| fields[x as usize].is_some()));
        assert!(events.windows(2).all(|w| w[0].time <= w[1].time));
    }
}

#[test]
fn joule_feedback_with_a_field_map_matches_the_fully_coupled_brute_force() {
    let l = lattice(4, 3);
    let non_uniform = field_profile(&l);
    let uniform = uniform_masked(&l);
    // PowerLaw law: the feedback still forces per-cell hazards.
    let power_law = Stub::new(4.0);
    check_joule_with_fields(l, &power_law, &non_uniform);
    check_joule_with_fields(l, &power_law, &uniform);
    // General law, under a conductor-masked non-uniform map and a uniform one.
    let general = Stub::new(4.0).general();
    check_joule_with_fields(l, &general, &non_uniform);
    check_joule_with_fields(l, &general, &uniform);
}

#[test]
fn joule_feedback_with_one_dielectric_cell_among_conductors() {
    // 2 x 2 x 1, every cell a conductor but one: the only cell that can fire
    // does so first, and that is breakdown.
    let l = lattice(2, 1);
    let general = Stub::new(4.0).general();
    for live in 0..l.cell_count() {
        let fields: Vec<Option<f64>> = (0..l.cell_count())
            .map(|c| (c == live).then_some(E_REF))
            .collect();
        let c = constant();
        let joule = Joule {
            start: temperature_profile(&l),
        };
        let p = Problem::new(l, NeighbourRule::Face, &general, &c)
            .unwrap()
            .with_temperatures(&joule.start)
            .unwrap()
            .with_fields(&fields)
            .unwrap()
            .with_joule_feedback(&joule, 0.0)
            .unwrap();
        for sample in 0..10 {
            let (r, events) = run_sample_with_events(&p, SEED, sample);
            let cells: Vec<u32> = events.iter().map(|e| e.cell).collect();
            assert_eq!(cells, vec![live], "sample {sample}");
            let (order, t) = brute_force_joule(l, &general, c.0, &fields, E_REF, &joule, sample);
            assert_eq!(order, cells);
            assert!(close(r.t_bd.unwrap(), t, 1e-9));
        }
    }
}

/// A state-dependent stress with a general law, a non-uniform temperature
/// and a conductor-masked uniform map at `scale E_ref`.
fn masked_uniform(l: &Lattice, scale: f64) -> Vec<Option<f64>> {
    uniform_masked(l)
        .iter()
        .map(|f| f.map(|e| e * scale))
        .collect()
}

#[test]
fn state_dependent_refresh_with_a_field_map_matches_brute_force() {
    let l = lattice(4, 3);
    let temps = temperature_profile(&l);
    let general = Stub::new(4.0).general();
    let fb = Feedback {
        cells: l.cell_count(),
    };
    // At E_ref and off it: the map is uniform, so off E_ref every cell sees
    // the same scaled field, and the stress's own field at t = 0 is E_ref.
    for scale in [1.0, 0.85, 1.1] {
        let fields = masked_uniform(&l, scale);
        let p = Problem::new(l, NeighbourRule::Face, &general, &fb)
            .unwrap()
            .with_fields(&fields)
            .unwrap()
            .with_temperatures(&temps)
            .unwrap()
            .with_refresh_tolerance(0.0)
            .unwrap();
        assert_eq!(p.path(), Path::PerCellHazards);
        check_against_brute_force(&p, &general, &fb, &fields, Some(&temps));
        // delta > 0: an approximation, so only that the run completes and no
        // conductor fires.
        let lagged = p.with_refresh_tolerance(0.05).unwrap();
        for sample in 0..25 {
            let (r, events) = run_sample_with_events(&lagged, SEED, sample);
            assert!(r.t_bd.is_some(), "sample {sample}");
            assert!(events.iter().all(|e| fields[e.cell as usize].is_some()));
        }
    }
}

fn joule_workload(law: &dyn GenerationRate, eps: f64, seed: u64) -> Vec<f64> {
    let l = lattice(6, 6);
    let fields = field_profile(&l);
    let joule = Joule {
        start: temperature_profile(&l),
    };
    let c = constant();
    let p = Problem::new(l, NeighbourRule::Face, law, &c)
        .unwrap()
        .with_temperatures(&joule.start)
        .unwrap()
        .with_fields(&fields)
        .unwrap()
        .with_joule_feedback(&joule, eps)
        .unwrap();
    let mut out = Vec::new();
    for r in run(&p, seed, 0, 64).unwrap() {
        out.extend([
            f64::from(r.sample),
            f64::from(r.defects),
            r.last_defect.map_or(-1.0, f64::from),
            r.t_bd.unwrap_or(-1.0),
            r.q_bd.unwrap_or(-1.0),
        ]);
    }
    out
}

fn refresh_workload(delta: f64, seed: u64) -> Vec<f64> {
    let l = lattice(6, 6);
    let fields = masked_uniform(&l, 0.9);
    let temps = temperature_profile(&l);
    let general = Stub::new(4.0).general();
    let fb = Feedback {
        cells: l.cell_count(),
    };
    let p = Problem::new(l, NeighbourRule::Face, &general, &fb)
        .unwrap()
        .with_fields(&fields)
        .unwrap()
        .with_temperatures(&temps)
        .unwrap()
        .with_refresh_tolerance(delta)
        .unwrap();
    let mut out = Vec::new();
    for r in run(&p, seed, 0, 64).unwrap() {
        out.extend([
            f64::from(r.sample),
            f64::from(r.defects),
            r.last_defect.map_or(-1.0, f64::from),
            r.t_bd.unwrap_or(-1.0),
            r.q_bd.unwrap_or(-1.0),
        ]);
    }
    out
}

#[test]
fn joule_and_refresh_with_fields_are_bit_identical_on_1_2_and_8_threads() {
    let power_law = Stub::new(4.0);
    let general = Stub::new(4.0).general();
    for seed in [0, 1, u64::MAX] {
        for eps in [0.0, 0.05] {
            for law in [&power_law, &general] {
                let v = assert_f64_bits_identical_across_threads(|| joule_workload(law, eps, seed));
                assert!(v.iter().all(|x| x.is_finite()));
            }
        }
        for delta in [0.0, 0.05] {
            let v = assert_f64_bits_identical_across_threads(|| refresh_workload(delta, seed));
            assert!(v.iter().all(|x| x.is_finite()));
        }
    }
}
