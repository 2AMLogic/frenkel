//! Command-line front end for frenkel.
//!
//! The input schema, the runner and the writers live here so tests call them
//! without spawning a process; `main.rs` only parses arguments. The design is
//! in `docs/design/m6-cli.md`.

#![forbid(unsafe_code)]

pub mod error;
pub mod input;
pub mod output;
pub mod run;
pub mod sweep;
mod threads;
pub mod validate;

pub use error::CliError;

fn sha256_hex(bytes: &[u8]) -> String {
    use sha2::{Digest, Sha256};

    Sha256::digest(bytes)
        .iter()
        .map(|b| format!("{b:02x}"))
        .collect()
}
