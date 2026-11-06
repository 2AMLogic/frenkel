//! The whole map is bit-identical at 1, 2 and 8 rayon threads. The knob is
//! the rayon pool that `frenkel::testing` installs; `geode-core` (default
//! `faer-parallel` feature) assembles and factorises on the current pool.

use frenkel::fieldmap::{field_map, FieldMapSpec};
use frenkel::kinetics::one_over_e::OneOverE;
use frenkel::lattice::Lattice;
use frenkel::parameter::{Parameter, Source};
use frenkel::testing::assert_f64_bits_identical_across_threads;

#[test]
fn field_map_and_rates_are_bit_identical_across_thread_counts() {
    let p = |v, u| Parameter::new(v, u, Source::Assumed, None);
    let lattice =
        Lattice::from_parameters(p(1.0e-9, "m"), p(1.44e-16, "m^2"), p(2.0e-9, "m")).unwrap();
    let recess = (0..144).map(|c| u32::from(c % 12 >= 6)).collect();
    let spec = FieldMapSpec::new(lattice, vec![3.9, 3.9], 1.0)
        .with_refine(2)
        .with_recess(recess);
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
