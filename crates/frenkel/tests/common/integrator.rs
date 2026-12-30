//! Helpers shared by `integrator_fields.rs` and `integrator_thermal.rs`
//! (`#[path]` modules, not part of `common/mod.rs`). Each file passes its
//! own seed.

use frenkel::integrator::{run, run_sample_with_events, Problem};

use crate::common::result_bits;

/// The median `t_BD` of a few samples, to place a breakpoint inside the
/// range of breakdown times.
pub fn typical_t_bd(p: &Problem<'_>, seed: u64) -> f64 {
    let mut t: Vec<f64> = run(p, seed, 0, 25)
        .unwrap()
        .iter()
        .map(|r| r.t_bd.unwrap())
        .collect();
    t.sort_unstable_by(f64::total_cmp);
    t[t.len() / 2]
}

/// The first 40 samples of `a` and `b` carry the same bits and the same
/// out-of-range flags.
pub fn assert_bit_identical(a: &Problem<'_>, b: &Problem<'_>, seed: u64) {
    for sample in 0..40 {
        let (ra, ea) = run_sample_with_events(a, seed, sample);
        let (rb, eb) = run_sample_with_events(b, seed, sample);
        assert_eq!(
            result_bits(&ra, &ea),
            result_bits(&rb, &eb),
            "sample {sample}"
        );
        assert_eq!(ra.out_of_range, rb.out_of_range);
    }
}
