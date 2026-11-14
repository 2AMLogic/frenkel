//! Keeps `docs/usage.md` and the repository-root `examples/` directory in
//! agreement, in both directions: every committed example is named in the
//! guide, and every example the guide names exists.
//!
//! The guide refers to an example by its path from the repository root
//! (`examples/percolation.toml`), so that prefixed form is what both
//! directions compare. Scanning for the prefix rather than for a bare file
//! name is what lets the check be exact: `<input.toml>` in the guide's usage
//! block, and `Cargo.toml` / `rust-toolchain.toml` / `pyproject.toml` in its
//! build section, are not example files and are not claims about `examples/`.
//! A mention anywhere in the guide counts, fenced code included; a separate
//! test requires the Markdown table row the acceptance criteria ask for.
//!
//! Scope: the repository-root `examples/` tree of TOML CLI inputs only.
//! `crates/frenkel/examples/` is a different tree — Rust `cargo` examples
//! that regenerate `docs/reports/` — and the guide does not document it.
//! This checks names, never runs: `tests/examples.rs` runs the inputs, and
//! `examples/sweep.toml` is a `sweep` file rather than a `run` input.

use std::collections::BTreeSet;
use std::path::{Path, PathBuf};

/// Characters that may appear in a file name the guide mentions.
fn is_name_char(c: char) -> bool {
    c.is_ascii_alphanumeric() || matches!(c, '.' | '_' | '-')
}

fn repo_root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../")
}

fn read(path: &Path) -> String {
    std::fs::read_to_string(path).unwrap_or_else(|e| panic!("{}: {e}", path.display()))
}

/// The names of every entry of the repository-root `examples/`, whatever the
/// extension: a non-TOML file added there must be documented too.
fn committed_examples() -> BTreeSet<String> {
    let dir = repo_root().join("examples");
    let entries = std::fs::read_dir(&dir).unwrap_or_else(|e| panic!("{}: {e}", dir.display()));
    let names: BTreeSet<String> = entries
        .map(|e| e.expect("a readable directory entry"))
        .map(|e| e.file_name().to_string_lossy().into_owned())
        .collect();
    assert!(
        !names.is_empty(),
        "{} has no entries; the check would pass vacuously",
        dir.display()
    );
    names
}

fn guide() -> String {
    read(&repo_root().join("docs/usage.md"))
}

/// The file names the guide mentions as `examples/<name>`, with an extension.
///
/// An occurrence preceded by `/` is skipped, so `crates/frenkel/examples/`
/// contributes nothing. A prefix followed by no name char — `` `examples/` ``
/// in prose, or `examples/*.toml` as a glob — contributes nothing either.
fn examples_named_in(text: &str) -> BTreeSet<String> {
    let mut named = BTreeSet::new();
    for (at, _) in text.match_indices("examples/") {
        if text[..at].ends_with('/') {
            continue;
        }
        let name: String = text[at + "examples/".len()..]
            .chars()
            .take_while(|c| is_name_char(*c))
            .collect();
        if name.contains('.') {
            named.insert(name);
        }
    }
    named
}

#[test]
fn every_example_is_named_in_the_guide() {
    let named = examples_named_in(&guide());
    let committed = committed_examples();
    let missing: Vec<&String> = committed.iter().filter(|n| !named.contains(*n)).collect();
    assert!(
        missing.is_empty(),
        "docs/usage.md does not name these files of examples/: {missing:?}"
    );
}

#[test]
fn the_guide_names_no_example_that_does_not_exist() {
    let committed = committed_examples();
    let named = examples_named_in(&guide());
    let absent: Vec<&String> = named.iter().filter(|n| !committed.contains(*n)).collect();
    assert!(
        absent.is_empty(),
        "docs/usage.md names these files, which are not in examples/: {absent:?}"
    );
}

/// The acceptance criteria ask for a *table* mapping every example to its
/// milestone, so a mention in a command alone is not enough: each example
/// must appear on a Markdown table row.
#[test]
fn every_example_has_a_row_in_the_guides_table() {
    let text = guide();
    let rows: String = text
        .lines()
        .filter(|l| l.trim_start().starts_with('|'))
        .collect::<Vec<&str>>()
        .join("\n");
    let in_a_row = examples_named_in(&rows);
    let committed = committed_examples();
    let missing: Vec<&String> = committed
        .iter()
        .filter(|n| !in_a_row.contains(*n))
        .collect();
    assert!(
        missing.is_empty(),
        "docs/usage.md has no table row naming these files of examples/: {missing:?}"
    );
}

/// The extraction itself, so a change to it cannot quietly stop biting.
#[test]
fn the_scan_reads_prefixed_names_and_ignores_the_other_tree() {
    let named = examples_named_in(
        "run `examples/percolation.toml`, see crates/frenkel/examples/m2_rating.rs,\n\
         every file in `examples/` and the glob examples/*.toml, plus\n\
         | examples/sweep.toml | M6 |",
    );
    assert_eq!(
        named,
        ["percolation.toml", "sweep.toml"]
            .iter()
            .map(|s| (*s).to_owned())
            .collect::<BTreeSet<String>>()
    );
}
