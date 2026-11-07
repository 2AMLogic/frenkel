//! The whole map is bit-identical at 1, 2 and 8 rayon threads. The knob is
//! the rayon pool that `frenkel::testing` installs. `field_map` runs assembly,
//! solve and recovery on a one-thread pool of its own, because faer's parallel
//! sparse LU (`geode-core`'s default `faer-parallel` feature) is not
//! bit-reproducible across thread counts on larger meshes.

use frenkel::fieldmap::{field_map, FieldMapSpec};
use frenkel::kinetics::one_over_e::OneOverE;
use frenkel::lattice::Lattice;
use frenkel::parameter::{Parameter, Source};
use frenkel::testing::assert_f64_bits_identical_across_threads;

/// A 12 x 12 lattice of `layers` layers (a0 = 1 nm), stepped recess.
fn stepped_spec(layers: u32, refine: u32) -> FieldMapSpec {
    let p = |v, u| Parameter::new(v, u, Source::Assumed, None);
    let lattice = Lattice::from_parameters(
        p(1.0e-9, "m"),
        p(1.44e-16, "m^2"),
        p(f64::from(layers) * 1.0e-9, "m"),
    )
    .unwrap();
    let recess = (0..144).map(|c| u32::from(c % 12 >= 6)).collect();
    FieldMapSpec::new(lattice, vec![3.9; layers as usize], 1.0)
        .with_refine(refine)
        .with_recess(recess)
}

/// 12 x 12 x 4, `refine = 2` (5625 nodes): the size at which faer's parallel
/// LU diverged between 1 and 2 threads (#167).
#[test]
fn field_map_is_bit_identical_on_the_larger_mesh() {
    let spec = stepped_spec(4, 2);
    let out = assert_f64_bits_identical_across_threads(|| {
        field_map(&spec)
            .unwrap()
            .as_slice()
            .iter()
            .map(|v| v.unwrap_or(-1.0))
            .collect()
    });
    assert!(out.iter().any(|v| *v > 0.0));
}

#[test]
fn field_map_and_rates_are_bit_identical_across_thread_counts() {
    let spec = stepped_spec(2, 2);
    let law = OneOverE::new(2.0, 1.0e9, 3.0e9);
    let out = assert_f64_bits_identical_across_threads(|| {
        let map = field_map(&spec).unwrap();
        let rates = map.rates(&law, 300.0).unwrap();
        map.as_slice()
            .iter()
            .chain(rates.iter())
            .map(|v| v.unwrap_or(-1.0))
            .collect()
    });
    assert!(out.iter().any(|v| *v > 0.0));
}
