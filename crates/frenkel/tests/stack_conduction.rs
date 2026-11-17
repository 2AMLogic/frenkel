//! The one conduction solve behind a polarity-dependent stack run:
//! `StackIv::injection_by_group` and `Stack::with_conduction`.

use frenkel::conduction::semiconductor::{Doping, SemiconductorElectrode, DENSITY_UNIT};
use frenkel::conduction::stack::{
    SemiconductorSide, SeriesCircuit, StackError, StackIv, StackState,
};
use frenkel::conduction::{
    Conduction, ConductionLayer, DirectTunnelling, ElectrodeOffsets, GradedLayer, Grading,
    InterfaceSteps,
};
use frenkel::constants::{ELECTRON_MASS, ELEMENTARY_CHARGE};
use frenkel::fields::Layer;
use frenkel::kinetics::injection_energy::InjectionEnergy;
use frenkel::kinetics::GenerationRate;
use frenkel::lattice::NeighbourRule;
use frenkel::parameter::{Parameter, Source};
use frenkel::stack::{Stack, StackLayer};
use frenkel::testing::lattice_with;

const FRESH: StackState<'static> = StackState {
    defects: &[],
    spot: None,
};

fn layer(t: f64, eps: f64, phi_ev: f64, m: f64) -> ConductionLayer {
    ConductionLayer::from_ev(
        Layer::new(t, eps),
        phi_ev,
        Source::Assumed,
        m,
        Source::Assumed,
    )
    .unwrap()
}

fn iv(layers: Vec<ConductionLayer>, cells: u32) -> StackIv {
    let q = ELEMENTARY_CHARGE.value();
    let dt = DirectTunnelling::new(
        Parameter::assumed(5.0 * q, "J"),
        Parameter::assumed(ELECTRON_MASS.value(), "kg"),
    )
    .unwrap();
    let mechanisms: Vec<Box<dyn Conduction>> = vec![Box::new(dt)];
    StackIv::new(
        layers,
        lattice_with(1e-9, 4, cells).unwrap(),
        mechanisms,
        413.15,
        SeriesCircuit::new(Parameter::assumed(0.0, "ohm"), Parameter::assumed(0.0, "S")).unwrap(),
    )
    .unwrap()
}

#[test]
fn the_built_in_field_enters_the_layer_fields() {
    let t = 3e-9;
    let plain = iv(vec![layer(t, 3.9, 3.0, 0.5)], 3);
    let shifted = iv(vec![layer(t, 3.9, 3.0, 0.5)], 3).with_electrodes(
        ElectrodeOffsets::from_ev(0.0, Source::Assumed, 0.6, Source::Assumed).unwrap(),
    );
    let field = |s: &StackIv, v| s.injection_by_group(&FRESH, v, &[1]).unwrap().field[0];
    // Without electrodes the field is antisymmetric in the voltage; with
    // unequal ones the two signs differ by the built-in field of 0.6 V over
    // the layer.
    assert!((field(&plain, 1.0) + field(&plain, -1.0)).abs() < 1e-6 * field(&plain, 1.0));
    let sum = field(&shifted, 1.0) + field(&shifted, -1.0);
    let built_in = 0.6 / t;
    assert!(
        (sum.abs() - 2.0 * built_in).abs() < 1e-6 * built_in,
        "{sum:e} {built_in:e}"
    );
}

#[test]
fn a_mirror_symmetric_stack_is_bit_identical_at_both_signs() {
    let a = layer(1e-9, 3.9, 3.0, 0.5);
    let b = layer(2e-9, 20.0, 1.5, 0.3);
    let s = iv(vec![a, b, a], 4);
    let plus = s.injection_by_group(&FRESH, 2.0, &[1, 1, 1]).unwrap();
    let minus = s.injection_by_group(&FRESH, -2.0, &[1, 1, 1]).unwrap();
    assert_eq!(plus.flux.to_bits(), minus.flux.to_bits());
    assert_eq!(
        plus.current_density.to_bits(),
        minus.current_density.to_bits()
    );
    for k in 0..3 {
        assert_eq!(plus.energy[k].to_bits(), minus.energy[2 - k].to_bits());
        assert_eq!(plus.field[k].to_bits(), (-minus.field[2 - k]).to_bits());
    }
}

/// `-V` must be evaluated, not read as the mirrored `+V`, when the stack has a
/// signed interface step: its layers are symmetric but it is not.
#[test]
fn an_interface_step_breaks_the_mirror_shortcut() {
    let a = layer(2e-9, 3.9, 3.0, 0.5);
    let s = iv(vec![a, a], 4)
        .with_interface_steps(InterfaceSteps::from_ev(&[(0.8, Source::Assumed)]).unwrap())
        .unwrap();
    let plus = s.injection_by_group(&FRESH, 2.0, &[1, 1]).unwrap();
    let minus = s.injection_by_group(&FRESH, -2.0, &[1, 1]).unwrap();
    assert_ne!(plus.flux.to_bits(), minus.flux.to_bits());
}

/// The same for a semiconductor electrode whose work function equals the
/// gate's: the electrodes compare equal, but accumulation and depletion
/// differ.
#[test]
fn a_semiconductor_electrode_breaks_the_mirror_shortcut() {
    let q = ELEMENTARY_CHARGE.value();
    let si = SemiconductorElectrode::new(
        Parameter::assumed(1.12 * q, "J"),
        Parameter::assumed(4.05 * q, "J"),
        Doping::P,
        Parameter::assumed(1e21, DENSITY_UNIT), // non-degenerate at 413 K: the Fermi level is >= 3 kT inside the gap
        Parameter::assumed(11.7, "1"),
        Parameter::assumed(1.0e16, DENSITY_UNIT),
    )
    .unwrap();
    let gate = Parameter::assumed(si.work_function(413.15), "J");
    let a = layer(2e-9, 3.9, 3.0, 0.5);
    let s = iv(vec![a, a], 4)
        .with_semiconductor(si, SemiconductorSide::AtFarEnd, gate, gate)
        .unwrap();
    let plus = s.injection_by_group(&FRESH, 2.0, &[1, 1]).unwrap();
    let minus = s.injection_by_group(&FRESH, -2.0, &[1, 1]).unwrap();
    assert_ne!(plus.flux.to_bits(), minus.flux.to_bits());
}

#[test]
fn graded_sub_layers_are_one_group() {
    let g = GradedLayer::new(
        2e-9,
        Grading::uniform(3.0),
        Grading::uniform(0.5),
        Grading::uniform(3.9),
        4,
        Source::Assumed,
    )
    .unwrap();
    let mut layers = g.expand().unwrap();
    layers.push(layer(2e-9, 20.0, 1.5, 0.3));
    let graded = iv(layers, 4);
    let uniform = iv(
        vec![layer(2e-9, 3.9, 3.0, 0.5), layer(2e-9, 20.0, 1.5, 0.3)],
        4,
    );
    let (a, b) = (
        graded.injection_by_group(&FRESH, 2.0, &[4, 1]).unwrap(),
        uniform.injection_by_group(&FRESH, 2.0, &[1, 1]).unwrap(),
    );
    for k in 0..2 {
        assert!((a.field[k] - b.field[k]).abs() <= 1e-9 * b.field[k].abs());
        assert!((a.energy[k] - b.energy[k]).abs() <= 1e-6 * b.energy[k].abs().max(1e-30));
    }
    assert!((a.current_density - b.current_density).abs() <= 1e-4 * b.current_density);
    // Groups that do not add up are refused.
    assert!(matches!(
        graded.injection_by_group(&FRESH, 2.0, &[4]),
        Err(StackError::GroupMismatch { .. })
    ));
}

#[test]
fn the_stack_takes_its_drives_from_the_solve() {
    let s = iv(
        vec![layer(2e-9, 3.9, 3.0, 0.5), layer(2e-9, 20.0, 1.5, 0.3)],
        4,
    );
    let solve = s.injection_by_group(&FRESH, -2.0, &[1, 1]).unwrap();
    let sl = |eps_r| StackLayer {
        lattice: lattice_with(1e-9, 4, 2).unwrap(),
        eps_r,
    };
    let law = InjectionEnergy::new();
    let laws: [&dyn GenerationRate; 2] = [&law, &law];
    let st = Stack::new(
        &[sl(3.9), sl(20.0)],
        NeighbourRule::Face,
        &laws,
        -2.0,
        413.15,
        f64::INFINITY,
    )
    .unwrap()
    .with_conduction(&solve)
    .unwrap();
    assert_eq!(st.layer_fields(), solve.field.as_slice());
    for (d, (&e, &f)) in st
        .drives()
        .iter()
        .zip(solve.energy.iter().zip(&solve.field))
    {
        assert_eq!(d.carrier_energy, Some(e));
        assert_eq!(d.injected_flux, Some(solve.flux));
        assert_eq!(d.current_density, Some(solve.current_density));
        // The laws read magnitudes: the sign of the voltage is not in them.
        assert_eq!(d.field, Some(f.abs()));
    }
}
