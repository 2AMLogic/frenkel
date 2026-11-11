//! Field map: reference values come from `V/gap`, `fields::solve_stack` and
//! the rate law applied to the field ratio, never from simulator output.

mod common;

use common::{field_power, lattice};
use frenkel::fieldmap::{field_map, CellFields, FieldMapError, FieldMapSpec};
use frenkel::fields::{solve_stack, Layer};
use frenkel::kinetics::one_over_e::OneOverE;
use frenkel::kinetics::power_law::PowerLaw;
use frenkel::kinetics::{Drive, DriveKind, GenerationRate, NamedParameter, Validity};
use frenkel::testing::within_ref as close;

const A0: f64 = 1.0e-9;

/// A stepped top electrode: columns with `x >= step` are recessed by `depth`.
fn stepped(n: u32, layers: u32, step: u32, depth: u32, refine: u32) -> FieldMapSpec {
    let recess = (0..n * n)
        .map(|c| if c % n >= step { depth } else { 0 })
        .collect();
    FieldMapSpec::new(lattice(n, layers), vec![3.9; layers as usize], 1.0)
        .with_refine(refine)
        .with_recess(recess)
}

fn at(map: &CellFields, x: u32, y: u32, z: u32) -> Option<f64> {
    map.get(map.lattice().index(x, y, z).unwrap())
}

#[test]
fn parallel_plate_is_v_over_gap_in_every_cell() {
    let map = field_map(&FieldMapSpec::new(lattice(4, 3), vec![3.9; 3], 1.5)).unwrap();
    let want = 1.5 / (3.0 * A0);
    assert!(map.as_slice().iter().all(|f| close(f.unwrap(), want, 1e-9)));
}

#[test]
fn two_layers_agree_with_the_1d_stack() {
    let spec = FieldMapSpec::new(lattice(3, 2), vec![1.0, 4.0], 1.0).with_refine(2);
    let map = field_map(&spec).unwrap();
    let stack = solve_stack(&[Layer::new(A0, 1.0), Layer::new(A0, 4.0)], 1.0, &[]).unwrap();
    for (z, want) in stack.field.iter().enumerate() {
        for c in 0..9 {
            assert!(close(
                at(&map, c % 3, c / 3, z as u32).unwrap(),
                *want,
                1e-9
            ));
        }
    }
}

#[test]
fn stepped_electrode_far_field_is_v_over_gap() {
    // Gap 2 cells for x < 12, gap 1 cell for x >= 12.
    let map = field_map(&stepped(24, 2, 12, 1, 1)).unwrap();
    // Cells at least two gaps from the step and from the lateral walls.
    let wide = at(&map, 5, 12, 0).unwrap();
    let narrow = at(&map, 18, 12, 1).unwrap();
    assert!(close(wide, 1.0 / (2.0 * A0), 1e-3), "{wide}");
    assert!(close(narrow, 1.0 / A0, 1e-3), "{narrow}");
    assert!(close(narrow / wide, 2.0, 1e-3));
    // The recessed cells are conductor.
    assert_eq!(at(&map, 18, 12, 0), None);
}

#[test]
fn corner_cell_averages_converge_while_the_point_maximum_grows() {
    let run = |m| field_map(&stepped(8, 2, 4, 1, m)).unwrap();
    let maps = [run(1), run(2), run(4)];
    // A cell touching the convex corner (x = 3 next to the recessed block).
    let corner: Vec<f64> = maps.iter().map(|m| at(m, 3, 4, 1).unwrap()).collect();
    assert!(corner.iter().all(|v| v.is_finite() && *v > 0.0));
    let (d12, d24) = ((corner[1] - corner[0]).abs(), (corner[2] - corner[1]).abs());
    assert!(d24 < d12, "differences {d12} then {d24} do not shrink");
    // The point value keeps growing (|E| ~ r^(-1/3)).
    let peak: Vec<f64> = maps.iter().map(CellFields::max_tet_field).collect();
    assert!(peak[0] < peak[1] && peak[1] < peak[2], "{peak:?}");
    // Far-field averages converge too: the P1 discretisation error falls.
    let far: Vec<f64> = maps.iter().map(|m| at(m, 0, 4, 1).unwrap()).collect();
    assert!((far[2] - far[1]).abs() < (far[1] - far[0]).abs(), "{far:?}");
    assert!(close(far[1], far[2], 1e-2), "{far:?}");
}

struct CurrentStub;

impl GenerationRate for CurrentStub {
    fn name(&self) -> &'static str {
        "current-stub"
    }
    fn drive_kind(&self) -> DriveKind {
        DriveKind::FieldAndCurrent
    }
    fn rate(&self, _: &Drive) -> f64 {
        1.0
    }
    fn is_separable(&self) -> bool {
        false
    }
    fn parameters(&self) -> &[NamedParameter] {
        &[]
    }
    fn validity(&self) -> Validity {
        Validity::UNBOUNDED
    }
}

#[test]
fn rates_shift_with_the_field_ratio() {
    let map = field_map(&stepped(24, 2, 12, 1, 1)).unwrap();
    let (wide, narrow) = (at(&map, 5, 12, 0).unwrap(), at(&map, 18, 12, 1).unwrap());
    let idx = |x: usize, y: usize, z: usize| x + 24 * (y + 24 * z);
    let (iw, inw) = (idx(5, 12, 0), idx(18, 12, 1));

    let rates = map.rates(&field_power(3.0), 300.0).unwrap();
    assert!(close(
        rates[inw].unwrap() / rates[iw].unwrap(),
        (narrow / wide).powi(3),
        1e-9
    ));

    let law = OneOverE::new(2.0, 1.0e9, 3.0e9);
    let rates = map.rates(&law, 300.0).unwrap();
    let direct = |e| law.rate(&Drive::new(300.0).with_field(e));
    assert!(close(
        rates[inw].unwrap() / rates[iw].unwrap(),
        direct(narrow) / direct(wide),
        1e-9
    ));

    // A conductor cell has no rate.
    assert_eq!(rates[18 + 24 * 12], None);
}

#[test]
fn a_law_needing_a_current_is_an_error() {
    let map = field_map(&FieldMapSpec::new(lattice(2, 2), vec![3.9; 2], 1.0)).unwrap();
    assert!(matches!(
        map.rates(&CurrentStub, 300.0),
        Err(FieldMapError::MissingDrive(_))
    ));
}

#[test]
fn invalid_specifications_are_typed_errors() {
    let base = || FieldMapSpec::new(lattice(2, 2), vec![3.9; 2], 1.0);
    assert_eq!(
        field_map(&base().with_refine(0)),
        Err(FieldMapError::ZeroRefine)
    );
    assert!(matches!(
        field_map(&FieldMapSpec::new(lattice(2, 2), vec![3.9], 1.0)),
        Err(FieldMapError::PermittivityCount { .. })
    ));
    assert!(matches!(
        field_map(&base().with_recess(vec![0; 3])),
        Err(FieldMapError::RecessCount { .. })
    ));
    // A recess of every layer leaves no dielectric.
    assert!(matches!(
        field_map(&base().with_recess(vec![0, 0, 2, 0])),
        Err(FieldMapError::NoDielectric { column: 2 })
    ));
    assert!(matches!(
        field_map(&FieldMapSpec::new(lattice(2, 2), vec![3.9, -1.0], 1.0)),
        Err(FieldMapError::BadPermittivity(_))
    ));
}

/// The map holds `|E|` and no polarity-dependent input enters it, so the
/// sign of the applied voltage carries no physics (#466): the fields, the
/// drives and the rates at `-V` are bit-identical to those at `+V`, for a
/// law that reads the field and for one that reads the voltage. `PowerLaw`
/// rates a voltage `V <= 0` as zero, so a signed voltage in the drive would
/// give an all-zero map with no error.
#[test]
fn the_sign_of_the_voltage_does_not_change_fields_drives_or_rates() {
    let bits =
        |s: &[Option<f64>]| -> Vec<Option<u64>> { s.iter().map(|f| f.map(f64::to_bits)).collect() };
    let (pos, neg) = (stepped(6, 2, 3, 1, 1), stepped(6, 2, 3, 1, 1));
    let mut neg = neg;
    neg.voltage = -pos.voltage;
    let (pos, neg) = (field_map(&pos).unwrap(), field_map(&neg).unwrap());
    assert_eq!(bits(pos.as_slice()), bits(neg.as_slice()));
    assert_eq!(pos.max_tet_field().to_bits(), neg.max_tet_field().to_bits());

    let laws: [(&str, Box<dyn GenerationRate>); 2] = [
        ("one_over_e", Box::new(OneOverE::new(2.0, 1.0e9, 3.0e9))),
        ("power_law", Box::new(PowerLaw::new(2.0e-9).unwrap())),
    ];
    for (name, law) in laws {
        let (p, n) = (
            pos.rates(law.as_ref(), 300.0).unwrap(),
            neg.rates(law.as_ref(), 300.0).unwrap(),
        );
        assert_eq!(bits(&p), bits(&n), "{name}");
        assert!(p.iter().flatten().all(|&r| r > 0.0), "{name}: a zero rate");
    }
}
