//! Helpers of the M11 projection tests, shared by `projection.rs`,
//! `projection_profile.rs` and `parameter_uncertainty_projection.rs`
//! (`#[path]` modules, not part of `common/mod.rs`).
#![allow(dead_code)] // each test crate uses a subset

use frenkel::comparison::Law;
use frenkel::stats::model_selection::{cells, Cell};
use frenkel::testing::assert_embedded_block;

const REPORT: &str = include_str!("../../../../docs/reports/m11-projection.md");

/// The block `name` of the M11 projection report equals `generated`.
pub fn assert_block(name: &str, generated: &str) {
    assert_embedded_block(
        REPORT,
        "m11-pj-",
        "m11_projection",
        "docs/reports/m11-projection.md",
        name,
        generated,
    );
}

/// The model-selection study cell with this law, range ratio and size.
pub fn cell(law: Law, ratio: f64, n: usize) -> Cell {
    cells()
        .into_iter()
        .find(|c| c.law == law && c.ratio == ratio && c.n == n)
        .expect("cell exists")
}
