//! Prints the generated blocks of `docs/reports/m11-model-selection.md`.
//!
//! ```text
//! cargo run --release --example m11_model_selection            # every block
//! cargo run --release --example m11_model_selection -- aic     # one block
//! ```
//!
//! Blocks: `summary`, `regimes`, `aic` and `bic`. Each is printed between the
//! marker comments the report embeds it in, and
//! `crates/frenkel/tests/model_selection.rs` fails if an embedded block
//! differs from the library's output by one byte. The output is the same on
//! any thread count. Every input is a constant of
//! `frenkel::stats::model_selection`, `assumed` (`docs/data-provenance.md`,
//! row "`model_selection` inputs").

use frenkel::stats::model_selection::{
    render_regimes, render_summary, render_table, run_study, Criterion, REPLICATES,
};
use frenkel::testing::render_block;

fn block(name: &str, body: &str) {
    print!(
        "{}",
        render_block("m11-ms-", "m11_model_selection", name, body)
    );
}

fn main() {
    let only = std::env::args().nth(1);
    let want = |name: &str| only.as_deref().is_none_or(|o| o == name);
    let results = run_study(REPLICATES);
    if want("summary") {
        block("summary", &render_summary(&results));
    }
    if want("regimes") {
        block("regimes", &render_regimes(&results));
    }
    if want("aic") {
        block("aic", &render_table(&results, Criterion::Aic));
    }
    if want("bic") {
        block("bic", &render_table(&results, Criterion::Bic));
    }
}
