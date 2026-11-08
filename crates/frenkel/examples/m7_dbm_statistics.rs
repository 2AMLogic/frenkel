//! Prints the generated blocks of `docs/reports/m7-dbm-statistics.md`.
//!
//! ```text
//! cargo run --release --example m7_dbm_statistics            # every block
//! cargo run --release --example m7_dbm_statistics -- sweep   # one block
//! ```
//!
//! Blocks: `sweep` (the three-conductor sweep), `radial-ci` (the reduced
//! radial case of the CI test), `rim-check` (the same window with two rim
//! radii, about 2 minutes), `radial-full` (the full radial case, about
//! 13 minutes on 16 threads in a release build) and `radial-size` (the
//! size, anisotropy and matched-DLA analysis of the same records, issue
//! #188). `radial-full` and `radial-size` share one ensemble. Each is printed
//! between the marker comments the report embeds it in, and
//! `crates/frenkel/tests/dbm_stats.rs` fails if an embedded block differs
//! from the library's output by one byte (the `rim-check`, `radial-full`
//! and `radial-size` checks are `#[ignore]`d for their cost). The output is the same on any thread count.
//! Every input is a constant of `frenkel::dbm_validation`, `assumed`
//! (`docs/data-provenance.md`, row "`dbm_validation` inputs").

use frenkel::dbm_validation::{
    render_radial, render_rim_check, render_size, render_sweep, run_radial, run_radial_with_size,
    run_sweep, sweep_case, RADIAL_CI, RADIAL_FULL, RIM_CHECK, SIZE_FULL,
};
use frenkel::testing::render_block;

fn block(name: &str, body: &str) {
    print!("{}", render_block("m7-", "m7_dbm_statistics", name, body));
}

fn main() {
    let only = std::env::args().nth(1);
    let want = |name: &str| only.as_deref().is_none_or(|o| o == name);
    if want("sweep") {
        block(
            "sweep",
            &render_sweep(&run_sweep(&sweep_case()).expect("sweep")),
        );
    }
    if want("radial-ci") {
        block(
            "radial-ci",
            &render_radial(&run_radial(&RADIAL_CI).expect("radial CI case")),
        );
    }
    if want("rim-check") {
        let results: Vec<_> = RIM_CHECK
            .iter()
            .map(|c| run_radial(c).expect("rim check"))
            .collect();
        block("rim-check", &render_rim_check(&results));
    }
    if want("radial-full") || want("radial-size") {
        let t = std::time::Instant::now();
        let (full, size) =
            run_radial_with_size(&RADIAL_FULL, &SIZE_FULL).expect("radial full case");
        eprintln!("full radial ensemble: {:.0} s", t.elapsed().as_secs_f64());
        if want("radial-full") {
            block("radial-full", &render_radial(&full));
        }
        if want("radial-size") {
            block("radial-size", &render_size(&size));
        }
    }
}
