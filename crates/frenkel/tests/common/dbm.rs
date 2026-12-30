//! What the DBM tests compare between two growth records, shared by
//! `dbm_stats.rs` and `dbm_determinism.rs` (`#[path]` modules, not part of
//! `common/mod.rs`).

use frenkel::dbm::{Contact, DbmRecord, StopReason};

pub type Key = (StopReason, u32, Vec<u32>, Vec<Contact>, Vec<u64>);

/// The compared fields of a record, with the chosen fields as bits.
pub fn key(r: &DbmRecord) -> Key {
    (
        r.stop,
        r.steps,
        r.grown.clone(),
        r.contacts.clone(),
        r.chosen_field.iter().map(|e| e.to_bits()).collect(),
    )
}
