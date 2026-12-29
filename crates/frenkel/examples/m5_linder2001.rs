//! Prints the generated blocks of `docs/validation/m5-linder2001.md`: the
//! model's post-breakdown leakage at `1.2 V` against the Fig. 6 table of
//! Linder et al. 2001 (`frenkel::compliance_validation`, issue #851), and the
//! ohmic spot against the opt-in coupled contact (#857).
//!
//! ```text
//! cargo run --release --example m5_linder2001              # every block
//! cargo run --release --example m5_linder2001 -- limits    # one block
//! ```
//!
//! Blocks: `limits`, `slope`, `sensitivity` and `coupled`. Each is printed
//! between the marker comments the report embeds it in, and
//! `crates/frenkel/tests/m5_linder2001.rs` fails if an embedded block
//! differs from the library's output by one byte. The seed
//! (`compliance_validation::SEED`) and the ensemble size
//! (`compliance_validation::SAMPLES`) are fixed, and the output is the same
//! on any thread count.

use frenkel::compliance_validation::{
    baseline, coupled_runs, render_coupled, render_limits, render_sensitivity, render_slope,
    sensitivity,
};
use frenkel::testing::render_block;

fn block(name: &str, body: &str) {
    print!(
        "{}",
        render_block("m5-linder-", "m5_linder2001", name, body)
    );
}

fn main() {
    let only = std::env::args().nth(1);
    let want = |name: &str| only.as_deref().is_none_or(|o| o == name);
    if want("limits") || want("slope") || want("coupled") {
        let results = baseline();
        if want("limits") {
            block("limits", &render_limits(&results));
        }
        if want("slope") {
            block("slope", &render_slope(&results));
        }
        if want("coupled") {
            block("coupled", &render_coupled(&results, &coupled_runs()));
        }
    }
    if want("sensitivity") {
        let results = baseline();
        block(
            "sensitivity",
            &render_sensitivity(&results, &sensitivity(&results)),
        );
    }
}
