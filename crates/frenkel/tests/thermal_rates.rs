//! Per-cell temperature in the generation-rate laws (issue #66).
//!
//! Reference values are computed in the test from the published formulas:
//! the Arrhenius factor `exp[(E_a/k_B)(1/T_b − 1/T_a)]` of the power law
//! (Wu et al. 2002, through `kinetics::power_law`; design note
//! `docs/design/m2-kinetics.md` section 2.3) and `exp[(ΔH(E)/k_B)(1/T_b −
//! 1/T_a)]` with `ΔH(E) = ΔH₀ − p_eff E` of the thermochemical E model
//! (McPherson and Mogul 1998, through `kinetics::thermochemical_e`). The
//! temperature field is a real `HeatField::steady` solve. No simulator
//! output is used. Every geometry, material and law constant here is
//! illustrative and `assumed` (`docs/data-provenance.md`, "thermal coupling
//! test inputs").

use frenkel::constants::BOLTZMANN;
use frenkel::kinetics::hydrogen_release::HydrogenRelease;
use frenkel::kinetics::one_over_e::OneOverE;
use frenkel::kinetics::power_law::PowerLaw;
use frenkel::kinetics::thermochemical_e::ThermochemicalE;
use frenkel::kinetics::{Drive, GenerationRate, TemperatureScaling};
use frenkel::lattice::Lattice;
use frenkel::numerics::stencil::Grid;
use frenkel::parameter::{Parameter, Source};
use frenkel::thermal::coupling::{CouplingError, LatticeOnGrid};
use frenkel::thermal::field::{Cell, HeatField, Material};

const A0: f64 = 0.5e-9;
const SIDE: u32 = 7;
const LAYERS: u32 = 5;
const T_SINK: f64 = 300.0;
const POWER: f64 = 2.0e-7;

fn assumed(v: f64, unit: &'static str) -> Parameter {
    Parameter::new(v, unit, Source::Assumed, None)
}

fn lattice() -> Lattice {
    let s = f64::from(SIDE) * A0;
    Lattice::from_parameters(
        assumed(A0, "m"),
        assumed(s * s, "m^2"),
        assumed(f64::from(LAYERS) * A0, "m"),
    )
    .unwrap()
}

/// The film between two electrode planes held at `T_SINK`: the grid is the
/// lattice plus one sink layer above and one below.
fn heat_field() -> HeatField {
    let n = SIDE as usize;
    let nz = LAYERS as usize + 2;
    let grid = Grid::new(n, n, nz, A0).unwrap();
    let plane = n * n;
    let cells = (0..grid.cell_count())
        .map(|i| {
            if i < plane || i >= plane * (nz - 1) {
                Cell::Sink(T_SINK)
            } else {
                Cell::Medium(0)
            }
        })
        .collect();
    let film = Material::new(assumed(1.4, "W/(m K)"), assumed(2.0e6, "J/(m^3 K)")).unwrap();
    HeatField::new(grid, vec![film], cells).unwrap()
}

/// The steady field of `POWER` in the centre cell of the film.
fn heated() -> (LatticeOnGrid, Vec<f64>) {
    let heat = heat_field();
    let map = LatticeOnGrid::new(lattice(), &heat, 1).unwrap();
    let c = SIDE / 2;
    let centre = map.grid_index(lattice().index(c, c, LAYERS / 2).unwrap());
    let t = heat
        .steady(&heat.point_source(centre, POWER).unwrap())
        .unwrap();
    (map, t)
}

fn power_law() -> PowerLaw {
    PowerLaw::new(2.0e-9).unwrap()
}

// Thermochemical E constants as multiples of k_B: dH0/k = 2e4 K,
// p0/k = 1e-6 K m/V, E_ref = 5e8 V/m, T_ref = 400 K.
const DH0_OVER_K: f64 = 2.0e4;
const P0_OVER_K: f64 = 1.0e-6;

fn thermochemical() -> ThermochemicalE {
    let k = BOLTZMANN.value();
    ThermochemicalE::new(
        assumed(1.0e-6, "1/s"),
        assumed(5.0e8, "V/m"),
        assumed(400.0, "K"),
        assumed(k * DH0_OVER_K, "J"),
        assumed(k * P0_OVER_K, "C m"),
        assumed(1.0, "1"),
    )
    .unwrap()
}

fn close(a: f64, b: f64, rel: f64) -> bool {
    (a - b).abs() <= rel * b.abs()
}

#[test]
fn declarations_of_the_four_laws() {
    let pl = power_law();
    assert_eq!(
        pl.temperature_scaling(),
        TemperatureScaling::Arrhenius {
            activation_energy: pl.activation_energy()
        }
    );
    let none = TemperatureScaling::Arrhenius {
        activation_energy: 0.0,
    };
    assert_eq!(OneOverE::new(1.0, 1.0e9, 5.0e9).temperature_scaling(), none);
    assert_eq!(HydrogenRelease::new().temperature_scaling(), none);
    assert_eq!(
        thermochemical().temperature_scaling(),
        TemperatureScaling::General
    );
    // The flag of M2 is unchanged.
    assert!(pl.is_separable() && thermochemical().is_separable());
    assert!(!HydrogenRelease::new().is_separable());
}

#[test]
fn power_law_ratio_between_two_cells_is_the_arrhenius_formula() {
    let law = power_law();
    let e_a = law.activation_energy();
    let k = BOLTZMANN.value();
    for (t_a, t_b) in [(300.0, 380.0), (350.0, 600.0), (413.15, 300.0)] {
        for v in [1.5, 2.0, 3.0] {
            let rate = |t: f64| law.rate(&Drive::new(t).with_voltage(v));
            let got = rate(t_a) / rate(t_b);
            let want = (e_a / k * (1.0 / t_b - 1.0 / t_a)).exp();
            assert!(
                close(got, want, 1e-12),
                "{t_a} K / {t_b} K at {v} V: {got} vs {want}"
            );
        }
    }
}

#[test]
fn thermochemical_ratio_at_fixed_field_uses_the_field_lowered_barrier() {
    let law = thermochemical();
    for (t_a, t_b) in [(300.0, 380.0), (400.0, 550.0)] {
        for e in [3.0e8, 6.0e8, 9.0e8] {
            let rate = |t: f64| law.rate(&Drive::new(t).with_field(e));
            // dH(E)/k = dH0/k - (p0/k) E, from the published form.
            let dh_over_k = DH0_OVER_K - P0_OVER_K * e;
            let want = (dh_over_k * (1.0 / t_b - 1.0 / t_a)).exp();
            let got = rate(t_a) / rate(t_b);
            assert!(close(got, want, 1e-12), "{e} V/m: {got} vs {want}");
        }
    }
}

#[test]
fn hot_cell_next_to_a_cold_one_on_a_steady_field() {
    let (map, t) = heated();
    let l = lattice();
    let temps = map.temperatures(&t).unwrap();
    let law = power_law();
    let drive = Drive::new(T_SINK).with_voltage(2.0);
    let rates = map.rates(&t, &law, &drive).unwrap();
    let c = SIDE / 2;
    let z = LAYERS / 2;
    let hot = l.index(c, c, z).unwrap() as usize;
    let cold = l.index(c + 1, c, z).unwrap() as usize;
    let (t_hot, t_cold) = (temps[hot].unwrap(), temps[cold].unwrap());
    assert!(t_hot > t_cold && t_cold > T_SINK, "{t_hot} {t_cold}");
    let k = BOLTZMANN.value();
    let want = (law.activation_energy() / k * (1.0 / t_cold - 1.0 / t_hot)).exp();
    let got = rates[hot].unwrap() / rates[cold].unwrap();
    assert!(close(got, want, 1e-12), "{got} vs {want}");
    assert!(got > 1.0);
    // The weights against the sink temperature give the same ratio.
    let w = map.weights(&t, &law, T_SINK).unwrap();
    assert!(close(w[hot].unwrap() / w[cold].unwrap(), want, 1e-12));
    // And each rate is its weight times the rate at the reference.
    let reference = law.rate(&drive);
    for (r, h) in rates.iter().zip(&w) {
        assert!(close(r.unwrap(), h.unwrap() * reference, 1e-12));
    }
}

#[test]
fn rate_falls_monotonically_with_distance_from_the_source() {
    // The reach of the heating: along +x from the source, in its layer.
    let (map, t) = heated();
    let l = lattice();
    let law = power_law();
    let rates = map
        .rates(&t, &law, &Drive::new(T_SINK).with_voltage(2.0))
        .unwrap();
    let c = SIDE / 2;
    let along: Vec<f64> = (c..SIDE)
        .map(|x| rates[l.index(x, c, LAYERS / 2).unwrap() as usize].unwrap())
        .collect();
    assert!(along.windows(2).all(|w| w[0] > w[1]), "{along:?}");
    // Every heated cell is faster than at the sink temperature.
    let base = law.rate(&Drive::new(T_SINK).with_voltage(2.0));
    assert!(along.iter().all(|&r| r > base));
}

#[test]
fn uniform_temperature_gives_unit_weights_and_the_uniform_rate() {
    let heat = heat_field();
    let map = LatticeOnGrid::new(lattice(), &heat, 1).unwrap();
    let flat = vec![T_SINK; heat.grid().cell_count()];
    let law = power_law();
    let w = map.weights(&flat, &law, T_SINK).unwrap();
    assert!(w.iter().all(|h| *h == Some(1.0)));
    let drive = Drive::new(T_SINK).with_voltage(2.0);
    let want = law.rate(&drive);
    let rates = map.rates(&flat, &law, &drive).unwrap();
    assert!(rates.iter().all(|r| r.unwrap().to_bits() == want.to_bits()));
    // At another uniform temperature: the uniform rate at that temperature.
    let warm = vec![350.0; heat.grid().cell_count()];
    let at = law.rate(&Drive::new(350.0).with_voltage(2.0));
    let rates = map.rates(&warm, &law, &drive).unwrap();
    assert!(rates.iter().all(|r| close(r.unwrap(), at, 1e-12)));
    let w = map.weights(&warm, &law, T_SINK).unwrap();
    assert!(w.iter().all(|h| close(h.unwrap() * want, at, 1e-12)));
}

#[test]
fn sink_cells_have_no_rate_and_the_offset_is_respected() {
    // Place the lattice over the top sink plane: layer 0 is a sink.
    let heat = heat_field();
    let shallow = Lattice::from_parameters(
        assumed(A0, "m"),
        assumed((f64::from(SIDE) * A0).powi(2), "m^2"),
        assumed(2.0 * A0, "m"),
    )
    .unwrap();
    let map = LatticeOnGrid::new(shallow, &heat, 0).unwrap();
    let t = vec![T_SINK; heat.grid().cell_count()];
    let rates = map
        .rates(&t, &power_law(), &Drive::new(T_SINK).with_voltage(2.0))
        .unwrap();
    let plane = (SIDE * SIDE) as usize;
    assert!(rates[..plane].iter().all(Option::is_none));
    assert!(rates[plane..].iter().all(Option::is_some));
    assert_eq!(
        map.lattice_temperatures(&t),
        Err(CouplingError::SinkInLattice { cell: 0 })
    );
}

#[test]
fn mismatches_and_bad_temperatures_are_typed_errors() {
    let heat = heat_field();
    // Different cell edge.
    let s = f64::from(SIDE) * 1.0e-9;
    let coarse = Lattice::from_parameters(
        assumed(1.0e-9, "m"),
        assumed(s * s, "m^2"),
        assumed(f64::from(LAYERS) * 1.0e-9, "m"),
    )
    .unwrap();
    assert!(matches!(
        LatticeOnGrid::new(coarse, &heat, 1),
        Err(CouplingError::SpacingMismatch { .. })
    ));
    // Too deep for the grid at this offset.
    assert!(matches!(
        LatticeOnGrid::new(lattice(), &heat, 3),
        Err(CouplingError::ExtentMismatch { .. })
    ));
    // Different lateral size.
    let narrow = Lattice::from_parameters(
        assumed(A0, "m"),
        assumed((3.0 * A0).powi(2), "m^2"),
        assumed(f64::from(LAYERS) * A0, "m"),
    )
    .unwrap();
    assert!(matches!(
        LatticeOnGrid::new(narrow, &heat, 1),
        Err(CouplingError::ExtentMismatch { .. })
    ));

    let map = LatticeOnGrid::new(lattice(), &heat, 1).unwrap();
    let n = heat.grid().cell_count();
    assert_eq!(
        map.temperatures(&vec![T_SINK; n - 1]),
        Err(CouplingError::TemperatureCount {
            expected: n,
            found: n - 1
        })
    );
    let mut t = vec![T_SINK; n];
    t[map.grid_index(4)] = f64::NAN;
    assert!(matches!(
        map.temperatures(&t),
        Err(CouplingError::BadTemperature { cell: 4, .. })
    ));
    let t = vec![T_SINK; n];
    assert_eq!(
        map.weights(&t, &thermochemical(), T_SINK),
        Err(CouplingError::NoTemperatureScaling)
    );
    assert!(matches!(
        map.rates(&t, &power_law(), &Drive::new(T_SINK)),
        Err(CouplingError::MissingDrive(_))
    ));
    // A weight that underflows at an extreme temperature.
    let mut cold = vec![T_SINK; n];
    cold[map.grid_index(2)] = 1.0;
    assert!(matches!(
        map.weights(&cold, &power_law(), T_SINK),
        Err(CouplingError::WeightOutOfRange { cell: 2, .. })
    ));
}
