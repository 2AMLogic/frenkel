//! Prints the generated blocks of `docs/reports/m7-three-conductor-landing.md`.
//!
//! ```text
//! cargo run --release --example m7_dbm_landing            # every block
//! cargo run --release --example m7_dbm_landing -- dx      # one block
//! ```
//!
//! Blocks: `dx`, `dy`, `v3` and `eta` (probabilities and costs of the
//! sweeps), `mirrored` (the symmetric check) and `histogram` (landing
//! columns of the base geometry) and `floating` (the third conductor floating,
//! issue #365). Each is printed between the marker
//! comments the report embeds it in, and
//! `crates/frenkel/tests/dbm_landing.rs` fails (`#[ignore]`d for its cost,
//! about 10 minutes on 2 threads in a release build) if an embedded block
//! differs from the library's output by one byte. The output is the same on
//! any thread count. Every input is a constant of `frenkel::dbm_landing`,
//! `assumed` (`docs/data-provenance.md`, row "`dbm_landing` inputs").

use frenkel::dbm_landing::{report_block, REPORT_BLOCKS};
use frenkel::testing::render_block;

fn main() {
    let only = std::env::args().nth(1);
    for name in REPORT_BLOCKS {
        if only.as_deref().is_none_or(|o| o == name) {
            let body = report_block(name).expect("run").expect("known block");
            print!("{}", render_block("m7-", "m7_dbm_landing", name, &body));
        }
    }
}
