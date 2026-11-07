//! N-conductor field map (#57). Reference values come from the series
//! capacitor formula, `fields::solve_stack` with sheet charges, and the rate
//! laws applied to analytic field ratios, never from simulator output.
//!
//! Tolerances. Where a plate fills a whole layer the problem is exactly 1-D
//! (natural side walls), and the potential is linear in `z` inside each
//! layer. P1 elements on a mesh aligned with the layers represent that
//! exactly, so the only error is solver rounding: `1e-9` relative. Where a
//! conductor covers part of a layer, cells at least six gaps from its edge
//! are compared to the 1-D values at `1e-3`, as the stepped-electrode test
//! of `tests/fieldmap.rs` does. A charged plate's potential carries the
//! relative offset `6.8e-10` between `geode-fem`'s CODATA 2018 `eps0` and
//! `fields::EPS0` (CODATA 2022), so the charge-dependent comparisons allow
//! `1e-8` on the shift itself (module documentation of
//! `fieldmap::multi_electrode`).

use frenkel::fieldmap::conductors::{Conductor, FloatingSolveError, Plane};
use frenkel::fieldmap::multi_electrode::{
    multi_electrode_map, MultiElectrodeError, MultiElectrodeMap, MultiElectrodeSpec,
    CHARGE_TOLERANCE,
};
use frenkel::fieldmap::FieldMapError;
use frenkel::fields::{solve_stack, Layer, EPS0};
use frenkel::kinetics::one_over_e::OneOverE;
use frenkel::kinetics::power_law::PowerLaw;
use frenkel::kinetics::{
    Bounds, Drive, DriveKind, FieldScaling, GenerationRate, NamedParameter, Validity,
};
use frenkel::lattice::Lattice;
use frenkel::parameter::{Parameter, Source};
use frenkel::testing::assert_f64_bits_identical_across_threads;

const A0: f64 = 1.0e-9;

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

fn area(n: u32) -> f64 {
    (f64::from(n) * A0).powi(2)
}

/// Every cell of layer `z`.
fn layer(l: &Lattice, z: u32) -> Vec<u32> {
    let (nx, ny, _) = l.dims();
    (0..ny)
        .flat_map(|y| (0..nx).map(move |x| (x, y)))
        .map(|(x, y)| l.index(x, y, z).unwrap())
        .collect()
}

fn close(a: f64, b: f64, tol: f64) -> bool {
    (a - b).abs() <= tol * b.abs()
}

fn at(map: &MultiElectrodeMap, x: u32, y: u32, z: u32) -> Option<f64> {
    map.get(map.lattice().index(x, y, z).unwrap())
}

/// Every dielectric cell of layer `z` has field `want`.
fn layer_field_is(map: &MultiElectrodeMap, z: u32, want: f64, tol: f64) {
    let l = *map.lattice();
    for c in layer(&l, z) {
        let got = map.get(c).unwrap();
        assert!(close(got, want, tol), "layer {z}: {got} vs {want}");
    }
}

/// Top plane at `v`, bottom plane at 0, plates as given, `n x n` columns.
fn stack(n: u32, eps_r: &[f64], v: f64, plates: Vec<(u32, Conductor)>) -> MultiElectrodeSpec {
    let l = lattice(n, eps_r.len() as u32);
    let mut conductors = vec![Conductor::driven("top", v).with_plane(Plane::Top)];
    conductors.extend(plates.into_iter().map(|(z, c)| c.with_cells(layer(&l, z))));
    conductors.push(Conductor::driven("bottom", 0.0).with_plane(Plane::Bottom));
    MultiElectrodeSpec::new(l, eps_r.to_vec(), conductors)
}

// Floating plate in layer 1 of four: d_top = 1 nm (eps 3.9), d_bot = 2 nm
// (eps 7.5). The plate's own permittivity entry is unused.
const EPS: [f64; 4] = [3.9, 1.0, 7.5, 7.5];
const V: f64 = 1.2;
const N: u32 = 4;

fn c_top() -> f64 {
    EPS0 * 3.9 / A0
}

fn c_bot() -> f64 {
    EPS0 * 7.5 / (2.0 * A0)
}

fn floating_plate(sigma: f64) -> MultiElectrodeMap {
    let q = sigma * area(N);
    multi_electrode_map(&stack(
        N,
        &EPS,
        V,
        vec![(1, Conductor::floating("plate", q))],
    ))
    .unwrap()
}

#[test]
fn neutral_floating_plate_is_the_series_capacitor_divider() {
    let map = floating_plate(0.0);
    let v_f = V * c_top() / (c_top() + c_bot());
    println!("V_F = {} V, analytic {v_f} V", map.potentials()[1]);
    assert!(close(map.potentials()[1], v_f, 1e-9));
    layer_field_is(&map, 0, (V - v_f) / A0, 1e-9);
    layer_field_is(&map, 2, v_f / (2.0 * A0), 1e-9);
    layer_field_is(&map, 3, v_f / (2.0 * A0), 1e-9);
    // The plate cells are conductor.
    assert!(layer(map.lattice(), 1)
        .iter()
        .all(|&c| map.get(c).is_none()));

    // Cross-check: the 1-D stack solver, plate as a zero-thickness interface.
    let s = solve_stack(&[Layer::new(A0, 3.9), Layer::new(2.0 * A0, 7.5)], V, &[]).unwrap();
    layer_field_is(&map, 0, s.field[0], 1e-9);
    layer_field_is(&map, 2, s.field[1], 1e-9);
}

#[test]
fn a_charged_plate_shifts_by_q_over_the_total_capacitance() {
    let neutral = floating_plate(0.0).potentials()[1];
    for sigma in [0.01, -0.01] {
        let map = floating_plate(sigma);
        let shift = sigma / (c_top() + c_bot());
        let v_f = map.potentials()[1];
        println!(
            "sigma {sigma}: V_F = {v_f} V, analytic {} V",
            neutral + shift
        );
        assert!(
            close(v_f - neutral, shift, 1e-8),
            "{} vs {shift}",
            v_f - neutral
        );

        // 1-D stack with the plate's charge as an interface sheet charge.
        let s = solve_stack(
            &[Layer::new(A0, 3.9), Layer::new(2.0 * A0, 7.5)],
            V,
            &[sigma],
        )
        .unwrap();
        layer_field_is(&map, 0, s.field[0], 1e-9);
        layer_field_is(&map, 3, s.field[1], 1e-9);
        assert!(close(v_f, s.voltage_drop[1], 1e-9));
    }
}

#[test]
fn the_floating_charge_is_read_back_from_the_final_solve() {
    for sigma in [0.0, 0.01, -0.02] {
        let q = sigma * area(N);
        let map = floating_plate(sigma);
        let charges = map.charges();
        // Scale of the cancelling terms: the top plate's charge.
        let scale = c_top() * V * area(N);
        assert!(
            (charges[1] - q).abs() <= CHARGE_TOLERANCE * scale,
            "{} vs {q}",
            charges[1]
        );
        // The top plate carries C_top (V - V_F) A; all charges sum to zero.
        let top = c_top() * (V - map.potentials()[1]) * area(N);
        assert!(close(charges[0], top, 1e-9));
        assert!(charges.iter().sum::<f64>().abs() <= 1e-9 * scale);
        // The Maxwell matrix is symmetric with zero row sums (no ground).
        let c = map.capacitance().unwrap();
        for (i, row) in c.iter().enumerate() {
            assert!(row.iter().sum::<f64>().abs() <= 1e-9 * row[i]);
        }
    }
}

#[test]
fn two_floating_plates_match_the_stack_with_two_sheet_charges() {
    // Layers: dielectric 3.9 | plate 1 | dielectric 5.0 | plate 2 | dielectric 7.5.
    let eps = [3.9, 1.0, 5.0, 1.0, 7.5];
    let n = 3;
    let sigma = [0.015, -0.005];
    let spec = stack(
        n,
        &eps,
        V,
        vec![
            (1, Conductor::floating("p1", sigma[0] * area(n))),
            (3, Conductor::floating("p2", sigma[1] * area(n))),
        ],
    );
    let map = multi_electrode_map(&spec).unwrap();
    assert_eq!(map.capacitance().unwrap().len(), 4);
    let layers = [
        Layer::new(A0, 3.9),
        Layer::new(A0, 5.0),
        Layer::new(A0, 7.5),
    ];
    let s = solve_stack(&layers, V, &sigma).unwrap();
    for (z, e) in [0, 2, 4].into_iter().zip(&s.field) {
        layer_field_is(&map, z, *e, 1e-9);
    }
    let p = map.potentials();
    assert!(close(p[1], V - s.voltage_drop[0], 1e-9));
    assert!(close(p[2], s.voltage_drop[2], 1e-9));
}

#[test]
fn a_driven_third_conductor_sets_the_layer_fields() {
    let v3 = 0.3;
    let map =
        multi_electrode_map(&stack(N, &EPS, V, vec![(1, Conductor::driven("mid", v3))])).unwrap();
    assert_eq!(map.potentials(), &[V, v3, 0.0]);
    assert!(map.capacitance().is_none());
    layer_field_is(&map, 0, (V - v3) / A0, 1e-9);
    layer_field_is(&map, 2, v3 / (2.0 * A0), 1e-9);
    layer_field_is(&map, 3, v3 / (2.0 * A0), 1e-9);
}

/// `rate = 2 (E / 1e9)^n`, declared as a field power law. Assumed constants.
struct FieldPower {
    exponent: f64,
}

impl GenerationRate for FieldPower {
    fn name(&self) -> &'static str {
        "field-power"
    }
    fn drive_kind(&self) -> DriveKind {
        DriveKind::Field
    }
    fn rate(&self, drive: &Drive) -> f64 {
        2.0 * (drive.field.unwrap() / 1.0e9).powf(self.exponent)
    }
    fn is_separable(&self) -> bool {
        true
    }
    fn field_scaling(&self) -> FieldScaling {
        FieldScaling::PowerLaw {
            exponent: self.exponent,
        }
    }
    fn parameters(&self) -> &[NamedParameter] {
        &[]
    }
    fn validity(&self) -> Validity {
        Validity {
            field: Bounds::UNBOUNDED,
            ..Validity::UNBOUNDED
        }
    }
}

#[test]
fn rates_follow_the_third_conductor_bias_by_the_field_ratio() {
    // 2 nm over and 2 nm under a driven plate in layer 2 of five.
    let eps = [3.9; 5];
    let v = 4.0;
    let run = |v3| {
        multi_electrode_map(&stack(N, &eps, v, vec![(2, Conductor::driven("mid", v3))])).unwrap()
    };
    let (v3a, v3b) = (1.0, 1.5);
    let (a, b) = (run(v3a), run(v3b));
    let ratio_top = (v - v3b) / (v - v3a);
    let ratio_bot = v3b / v3a;
    let field_ratio = |z: u32| if z < 2 { ratio_top } else { ratio_bot };

    // A field power law, through the map's own coupling: cell by cell.
    let n = 3.0;
    let law = FieldPower { exponent: n };
    let (ra, rb) = (a.rates(&law, 300.0).unwrap(), b.rates(&law, 300.0).unwrap());
    // The 1/E law, against the law applied to the analytic fields.
    let one_over_e = OneOverE::new(2.0, 1.0e9, 3.0e9);
    let (oa, ob) = (
        a.rates(&one_over_e, 300.0).unwrap(),
        b.rates(&one_over_e, 300.0).unwrap(),
    );
    let direct = |e: f64| one_over_e.rate(&Drive::new(300.0).with_field(e));
    for z in [0, 1, 3, 4] {
        let (e_a, e_b) = if z < 2 {
            ((v - v3a) / (2.0 * A0), (v - v3b) / (2.0 * A0))
        } else {
            (v3a / (2.0 * A0), v3b / (2.0 * A0))
        };
        for c in layer(a.lattice(), z) {
            let c = c as usize;
            let got = rb[c].unwrap() / ra[c].unwrap();
            assert!(close(got, field_ratio(z).powf(n), 1e-8), "{z}: {got}");
            let got = ob[c].unwrap() / oa[c].unwrap();
            assert!(close(got, direct(e_b) / direct(e_a), 1e-8), "{z}: {got}");
        }
    }
    // The plate cells have no rate.
    assert!(layer(a.lattice(), 2)
        .iter()
        .all(|&c| ra[c as usize].is_none()));

    // The power law of #26 reads a voltage. The map refuses it (no single
    // stack voltage); with each layer's own voltage E d it gives the closed
    // form (V_b / V_a)^n of Wu et al. (2002), Eq. (4).
    let power = PowerLaw::new(2.0 * A0).unwrap();
    assert_eq!(
        a.rates(&power, 400.0),
        Err(MultiElectrodeError::NoStackVoltage)
    );
    for z in [0, 4] {
        for c in layer(a.lattice(), z) {
            let layer_v = |m: &MultiElectrodeMap| m.get(c).unwrap() * 2.0 * A0;
            let rate =
                |m: &MultiElectrodeMap| power.rate(&Drive::new(400.0).with_voltage(layer_v(m)));
            let got = rate(&b) / rate(&a);
            let want = field_ratio(z).powf(power.exponent());
            assert!(close(got, want, 1e-7), "{z}: {got} vs {want}");
        }
    }
}

#[test]
fn a_partial_third_conductor_shifts_rates_only_under_itself() {
    // A driven plate in layer 1 under the half x < 16 of a 32 x 32 stack of
    // four 1 nm layers. Cells far from its edge see the 1-D fields: under
    // the plate (V - V3)/1 nm above and V3/2 nm below; beside it V/4 nm.
    // The probes are 12 cells (three times the 4 nm gap) from the edge, where
    // the edge perturbation, decaying about as exp(-pi x / gap), is ~1e-4.
    let n = 32;
    let l = lattice(n, 4);
    let v = 2.0;
    let plate: Vec<u32> = layer(&l, 1)
        .into_iter()
        .filter(|&c| l.coords(c).0 < 16)
        .collect();
    let run = |v3| {
        let conductors = vec![
            Conductor::driven("top", v).with_plane(Plane::Top),
            Conductor::driven("mid", v3).with_cells(plate.clone()),
            Conductor::driven("bottom", 0.0).with_plane(Plane::Bottom),
        ];
        multi_electrode_map(&MultiElectrodeSpec::new(l, vec![3.9; 4], conductors)).unwrap()
    };
    let (v3a, v3b) = (0.5, 0.8);
    let (a, b) = (run(v3a), run(v3b));
    let (under, beside) = (4, 28);
    for (m, v3) in [(&a, v3a), (&b, v3b)] {
        assert!(close(at(m, under, 16, 0).unwrap(), (v - v3) / A0, 1e-3));
        assert!(close(at(m, under, 16, 3).unwrap(), v3 / (2.0 * A0), 1e-3));
        for z in 0..4 {
            assert!(close(at(m, beside, 16, z).unwrap(), v / (4.0 * A0), 1e-3));
        }
    }
    let law = FieldPower { exponent: 3.0 };
    let (ra, rb) = (a.rates(&law, 300.0).unwrap(), b.rates(&law, 300.0).unwrap());
    let ratio = |x, z| {
        let c = l.index(x, 16, z).unwrap() as usize;
        rb[c].unwrap() / ra[c].unwrap()
    };
    assert!(close(
        ratio(under, 0),
        ((v - v3b) / (v - v3a)).powi(3),
        3e-3
    ));
    assert!(close(ratio(under, 3), (v3b / v3a).powi(3), 3e-3));
    assert!(close(ratio(beside, 0), 1.0, 3e-3));
}

#[test]
fn invalid_conductor_sets_are_typed_errors() {
    let l = lattice(2, 3);
    let spec = |conductors| MultiElectrodeSpec::new(l, vec![3.9; 3], conductors);
    let top = || Conductor::driven("top", 1.0).with_plane(Plane::Top);
    let bottom = || Conductor::driven("bottom", 0.0).with_plane(Plane::Bottom);

    // A plate in layer 0 touches the top plane.
    let r = multi_electrode_map(&spec(vec![
        top(),
        Conductor::floating("p", 0.0).with_cells(layer(&l, 0)),
        bottom(),
    ]));
    assert_eq!(
        r,
        Err(MultiElectrodeError::ConductorsTouch {
            first: 0,
            second: 1
        })
    );
    assert_eq!(
        multi_electrode_map(&spec(vec![top(), Conductor::floating("p", 0.0), bottom()])),
        Err(MultiElectrodeError::EmptyConductor { conductor: 1 })
    );
    assert_eq!(
        multi_electrode_map(&spec(vec![
            top(),
            Conductor::driven("b", 0.0).with_cells([12])
        ])),
        Err(MultiElectrodeError::CellOutOfRange {
            conductor: 1,
            cell: 12
        })
    );
    assert_eq!(
        multi_electrode_map(&spec(vec![
            top(),
            Conductor::driven("b", f64::NAN).with_cells([4])
        ])),
        Err(MultiElectrodeError::BadValue { conductor: 1 })
    );
    // Nothing driven: no potential is fixed.
    assert_eq!(
        multi_electrode_map(&spec(vec![
            Conductor::floating("a", 0.0).with_plane(Plane::Top),
            Conductor::floating("b", 0.0).with_plane(Plane::Bottom),
        ])),
        Err(MultiElectrodeError::Floating(FloatingSolveError::NoDriven))
    );
    // A floating conductor filling the whole lattice touches no dielectric.
    let all: Vec<u32> = (0..l.cell_count()).collect();
    assert_eq!(
        multi_electrode_map(&spec(vec![Conductor::floating("f", 0.0).with_cells(all)])),
        Err(MultiElectrodeError::NoCapacitivePath { conductor: 0 })
    );
    assert_eq!(
        multi_electrode_map(&MultiElectrodeSpec::new(
            l,
            vec![3.9; 2],
            vec![top(), bottom()]
        )),
        Err(MultiElectrodeError::Map(FieldMapError::PermittivityCount {
            got: 2,
            layers: 3
        }))
    );
    assert_eq!(
        multi_electrode_map(&spec(vec![top(), bottom()]).with_refine(0)),
        Err(MultiElectrodeError::Map(FieldMapError::ZeroRefine))
    );
}

#[test]
fn two_driven_planes_reproduce_the_two_electrode_map() {
    use frenkel::fieldmap::{field_map, FieldMapSpec};
    let l = lattice(3, 2);
    let eps = vec![1.0, 4.0];
    let two = field_map(&FieldMapSpec::new(l, eps.clone(), 1.0).with_refine(2)).unwrap();
    let conductors = vec![
        Conductor::driven("top", 1.0).with_plane(Plane::Top),
        Conductor::driven("bottom", 0.0).with_plane(Plane::Bottom),
    ];
    let many =
        multi_electrode_map(&MultiElectrodeSpec::new(l, eps, conductors).with_refine(2)).unwrap();
    for (x, y) in two.as_slice().iter().zip(many.as_slice()) {
        assert!(close(y.unwrap(), x.unwrap(), 1e-12));
    }
}

#[test]
fn the_n_conductor_map_is_bit_identical_across_thread_counts() {
    let n = 12;
    let l = lattice(n, 4);
    let plate: Vec<u32> = layer(&l, 1)
        .into_iter()
        .filter(|&c| l.coords(c).0 < 6)
        .collect();
    let conductors = vec![
        Conductor::driven("top", 1.0).with_plane(Plane::Top),
        Conductor::floating("plate", 1.0e-19).with_cells(plate),
        Conductor::driven("bottom", 0.0).with_plane(Plane::Bottom),
    ];
    let spec = MultiElectrodeSpec::new(l, vec![3.9, 1.0, 7.5, 7.5], conductors).with_refine(2);
    let law = OneOverE::new(2.0, 1.0e9, 3.0e9);
    let out = assert_f64_bits_identical_across_threads(|| {
        let map = multi_electrode_map(&spec).unwrap();
        let rates = map.rates(&law, 300.0).unwrap();
        map.potentials()
            .iter()
            .chain(map.charges())
            .copied()
            .chain(
                map.as_slice()
                    .iter()
                    .chain(rates.iter())
                    .map(|v| v.unwrap_or(-1.0)),
            )
            .collect()
    });
    assert!(out.iter().any(|v| *v > 0.0));
}

/// `scales_linearly` (the precondition of `integrator::Problem::with_fields`)
/// holds for neutral floating plates and one non-zero driven potential, and
/// fails for a charged plate or a second non-zero driven potential.
#[test]
fn scales_linearly_flags_charged_plates_and_second_biases() {
    assert!(floating_plate(0.0).scales_linearly());
    assert!(!floating_plate(0.01).scales_linearly());
    let mid = |v3| {
        multi_electrode_map(&stack(N, &EPS, V, vec![(1, Conductor::driven("mid", v3))])).unwrap()
    };
    assert!(mid(0.0).scales_linearly());
    assert!(!mid(0.3).scales_linearly());

    // The `true` case is what it claims: doubling the one bias doubles
    // every cell field (rounding level, the problem is exactly 1-D).
    let neutral = floating_plate(0.0);
    let doubled = multi_electrode_map(&stack(
        N,
        &EPS,
        2.0 * V,
        vec![(1, Conductor::floating("plate", 0.0))],
    ))
    .unwrap();
    for (a, b) in neutral.as_slice().iter().zip(doubled.as_slice()) {
        if let (Some(a), Some(b)) = (a, b) {
            assert!(close(*b, 2.0 * a, 1e-9));
        }
    }
    // And the `false` case fails it: a charged plate does not double.
    let q = 0.01 * area(N);
    let charged = |v| {
        multi_electrode_map(&stack(
            N,
            &EPS,
            v,
            vec![(1, Conductor::floating("plate", q))],
        ))
        .unwrap()
    };
    let (one, two) = (charged(V), charged(2.0 * V));
    let c0 = layer(one.lattice(), 0)[0];
    assert!(!close(
        two.get(c0).unwrap(),
        2.0 * one.get(c0).unwrap(),
        1e-3
    ));
}
