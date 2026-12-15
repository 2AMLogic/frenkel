//! Prints the M2 model-comparison tables of
//! `docs/reports/m2-model-comparison.md`.
//!
//! ```text
//! cargo run --example m2_model_comparison
//! ```
//!
//! The output is [`frenkel::comparison::render_markdown`] of
//! [`frenkel::comparison::table`], the same text the report embeds between
//! its marker comments: the gate-oxide tables, then the inter-conductor
//! table of [`frenkel::comparison::interconductor_comparison`]. Every input
//! is a fixed constant of `frenkel::comparison` with a row in
//! `docs/data-provenance.md`. Results are ratios between conditions; no
//! absolute time is printed.

fn main() {
    print!(
        "{}",
        frenkel::comparison::render_markdown(&frenkel::comparison::table())
    );
}
