//! Prints the generated blocks of
//! `docs/reports/m7-landing-percolation-second-path.md`.
//!
//! ```text
//! cargo run --release --example m7_landing_percolation                # every block
//! cargo run --release --example m7_landing_percolation -- perc_eta    # one block
//! ```
//!
//! Blocks: `perc_dx`, `perc_eta`, `perc_mirrored` (percolation landing,
//! `frenkel::percolation_landing`) and `second_path` (a second growth after a
//! first, `frenkel::dbm_second_path`). Each is printed between the marker
//! comments the report embeds it in;
//! `crates/frenkel/tests/landing_percolation_second_path.rs` fails
//! (`#[ignore]`d for its cost) if an embedded block differs from the
//! library's output by one byte. The output is the same on any thread count.
//! Every input is a constant of those modules, `assumed`
//! (`docs/data-provenance.md`).

use frenkel::testing::render_block;
use frenkel::{dbm_second_path, percolation_landing};

fn main() {
    let only = std::env::args().nth(1);
    let wanted = |name: &str| only.as_deref().is_none_or(|o| o == name);
    for name in percolation_landing::REPORT_BLOCKS {
        if wanted(name) {
            let body = percolation_landing::report_block(name)
                .expect("run")
                .expect("known block");
            print!(
                "{}",
                render_block("m7-", "m7_landing_percolation", name, &body)
            );
        }
    }
    for name in dbm_second_path::REPORT_BLOCKS {
        if wanted(name) {
            let body = dbm_second_path::report_block(name)
                .expect("run")
                .expect("known block");
            print!(
                "{}",
                render_block("m7-", "m7_landing_percolation", name, &body)
            );
        }
    }
}
