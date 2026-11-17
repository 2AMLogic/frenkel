//! Prints the generated blocks of `docs/reports/m11-projection.md`.
//!
//! ```text
//! cargo run --release --example m11_projection            # every block
//! cargo run --release --example m11_projection -- table   # one block
//! ```
//!
//! Blocks: `summary` and `table`. Each is printed between the marker comments
//! the report embeds it in, and `crates/frenkel/tests/projection.rs` fails if
//! an embedded block differs from the library's output by one byte. The output
//! is the same on any thread count. Every input is a constant of
//! `frenkel::stats::projection` or `frenkel::stats::model_selection`,
//! `assumed` (`docs/data-provenance.md`, row "`model_selection` inputs").

use frenkel::stats::projection::{render_summary, render_table, run_study, REPLICATES};
use frenkel::testing::render_block;

fn block(name: &str, body: &str) {
    print!("{}", render_block("m11-pj-", "m11_projection", name, body));
}

fn main() {
    let only = std::env::args().nth(1);
    let want = |name: &str| only.as_deref().is_none_or(|o| o == name);
    let results = run_study(REPLICATES);
    if want("summary") {
        block("summary", &render_summary(&results));
    }
    if want("table") {
        block("table", &render_table(&results));
    }
}
