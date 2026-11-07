//! Prints the M2 rating table of `docs/reports/m2-rating.md`.
//!
//! ```text
//! cargo run --example m2_rating
//! ```
//!
//! The output is [`frenkel::rating::render_markdown`] of
//! [`frenkel::rating::table`], the same text the report embeds between its
//! marker comments. Every input is a fixed constant of `frenkel::rating` or
//! `frenkel::comparison` with a row in `docs/data-provenance.md`. Rated
//! biases are relative to the stated reference; no absolute time is
//! computed.

fn main() {
    print!(
        "{}",
        frenkel::rating::render_markdown(&frenkel::rating::table())
    );
}
