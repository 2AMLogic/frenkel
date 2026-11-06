//! Bit-identical growth stepping across thread counts.
//!
//! The growth stepper is single-threaded and has no random stream. This runs
//! it inside rayon pools of 1, 2 and 8 threads and requires identical bits,
//! the invariant `CLAUDE.md` asks every deterministic module to keep.

use frenkel::growth::{GrowthLaw, OhmicDivider, SpotHeating, ValidityLimits};
use frenkel::parameter::{Parameter, Source};
use frenkel::testing::assert_f64_bits_identical_across_threads;

// Test inputs only, all assumed (see the unit tests in `growth.rs`).
fn trajectory(v: f64) -> Vec<f64> {
    let law = GrowthLaw::new(
        Parameter::new(3.3e-15, "m^2/s", Source::Assumed, None),
        Parameter::new(0.5 * 1.602_176_634e-19, "J", Source::Assumed, None),
        Parameter::new(1.0, "1", Source::Assumed, None),
        2e-9,
    )
    .unwrap();
    let heating =
        SpotHeating::new(300.0, 2e8, Parameter::new(0.5, "1", Source::Assumed, None)).unwrap();
    let limits = ValidityLimits::new(1500.0, 1e-5, 1e-9).unwrap();
    let div = OhmicDivider::new(v, 1e-5, 1e-9).unwrap();
    let tr = law
        .simulate(&heating, |g| div.state(g), 1e-7, 1e-2, 5000, &limits)
        .unwrap();
    tr.samples
        .iter()
        .flat_map(|s| [s.g_bd, s.i_bd, s.v_spot, s.t_spot, s.alpha])
        .collect()
}

#[test]
fn growth_trajectory_is_bit_identical_on_1_2_and_8_threads() {
    for v in [2.5, 3.0, 4.0] {
        let out = assert_f64_bits_identical_across_threads(|| trajectory(v));
        assert_eq!(out.len(), 5 * 5001);
    }
}
