//! Prints the generated blocks of `docs/reports/m11-projection.md`.
//!
//! ```text
//! cargo run --release --example m11_projection            # every block
//! cargo run --release --example m11_projection -- table   # one block
//! ```
//!
//! Blocks: `summary` and `table` (the coverage study), `pulsed` (the
//! duty-cycled projection against `PulsedStress` Monte Carlo, #858), and
//! `profile-summary` and `profile-table` (the coverage study under a use
//! profile, #888). Each is
//! printed between the marker comments the report embeds it in, and
//! `crates/frenkel/tests/projection.rs` and `projection_profile.rs` fail if an
//! embedded block differs from the library's output by one byte. The output is
//! the same on any thread count. Every input is a constant of
//! `frenkel::stats::projection`, `frenkel::stats::model_selection` or
//! `frenkel::projection_pulsed_validation`, `assumed`
//! (`docs/data-provenance.md`, rows "`model_selection` inputs" and
//! "duty-cycled projection test inputs (#858)").

use frenkel::projection_pulsed_validation::{render_pulsed, run_cases};
use frenkel::stats::projection::{render_summary, render_table, run_study, REPLICATES};
use frenkel::stats::projection_profile::{
    render_profile_summary, render_profile_table, run_profile_study,
};
use frenkel::testing::render_block;

fn block(name: &str, body: &str) {
    print!("{}", render_block("m11-pj-", "m11_projection", name, body));
}

fn main() {
    let only = std::env::args().nth(1);
    let want = |name: &str| only.as_deref().is_none_or(|o| o == name);
    if want("summary") || want("table") {
        let results = run_study(REPLICATES);
        if want("summary") {
            block("summary", &render_summary(&results));
        }
        if want("table") {
            block("table", &render_table(&results));
        }
    }
    if want("pulsed") {
        let cases = run_cases().expect("the pulsed validation runs");
        block("pulsed", &render_pulsed(&cases));
    }
    if want("profile-summary") || want("profile-table") {
        let results = run_profile_study(REPLICATES);
        if want("profile-summary") {
            block("profile-summary", &render_profile_summary(&results));
        }
        if want("profile-table") {
            block("profile-table", &render_profile_table(&results));
        }
    }
}
