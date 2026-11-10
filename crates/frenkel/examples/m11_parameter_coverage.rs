//! Prints the generated blocks of `docs/reports/m11-parameter-uncertainty.md`.
//!
//! ```text
//! cargo run --release --example m11_parameter_coverage            # every block
//! cargo run --release --example m11_parameter_coverage -- table   # one block
//! ```
//!
//! Blocks: `worked`, `summary` and `table`. Each is printed between the marker
//! comments the report embeds it in, and
//! `crates/frenkel/tests/low_tail_uncertainty.rs` fails if an embedded block
//! differs from the library's output by one byte. The output is the same on
//! any thread count. Every input is a constant of
//! `frenkel::stats::low_tail_uncertainty`, `assumed`
//! (`docs/data-provenance.md`, rows "low-tail uncertainty inputs").

use frenkel::stats::low_tail_uncertainty::{
    render_summary, render_table, render_worked, run_study, worked_case, REPLICATES,
};
use frenkel::testing::render_block;

fn block(name: &str, body: &str) {
    print!(
        "{}",
        render_block("m11-pu-", "m11_parameter_coverage", name, body)
    );
}

fn main() {
    let only = std::env::args().nth(1);
    let want = |name: &str| only.as_deref().is_none_or(|o| o == name);
    if want("worked") {
        let w = worked_case().expect("worked case");
        block("worked", &render_worked(&w));
    }
    if want("summary") || want("table") {
        let results = run_study(REPLICATES);
        if want("summary") {
            block("summary", &render_summary(&results));
        }
        if want("table") {
            block("table", &render_table(&results));
        }
    }
}
