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

/// The names of every file of the repository-root `examples/`, whatever the
/// extension: a non-TOML file added there must be documented too.
///
/// The tree is required to be flat. The guide documents `examples/` as TOML
/// inputs handed to the CLI by path, and names each one as `examples/<file>`,
/// so a subdirectory is not something any wording of the guide could satisfy
/// — it is reported as a breach of the flat-tree contract rather than
/// silently dropped, which would let an undocumented subtree in unremarked.
fn committed_examples() -> BTreeSet<String> {
    let dir = repo_root().join("examples");
    let entries = std::fs::read_dir(&dir).unwrap_or_else(|e| panic!("{}: {e}", dir.display()));
    let mut names = BTreeSet::new();
    let mut nested = BTreeSet::new();
    for entry in entries {
        let entry = entry.expect("a readable directory entry");
        let name = entry.file_name().to_string_lossy().into_owned();
        if entry.file_type().expect("a readable entry type").is_dir() {
            nested.insert(name);
        } else {
            names.insert(name);
        }
    }
    assert!(
        nested.is_empty(),
        "{} must be a flat directory of files: docs/usage.md names each example \
         as `examples/<file>`, which no subdirectory can satisfy. These are \
         directories: {nested:?}. Documenting a subtree takes a wider guide \
         and a wider check, not a deeper examples/.",
        dir.display()
    );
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
/// An occurrence whose prefix is a *path segment* is skipped, so
/// `crates/frenkel/examples/` contributes nothing. Leading `./` and `../`
/// segments are not such a prefix: they are how a Markdown link in `docs/`
/// points back at the repository root, so `[…](../examples/sweep.toml)` names
/// `sweep.toml` exactly as the link text `` `examples/sweep.toml` `` does. The
/// names are collected into a set, so the two forms of one table row collapse.
/// A prefix followed by no name char — `` `examples/` `` in prose, or
/// `examples/*.toml` as a glob — contributes nothing either.
fn examples_named_in(text: &str) -> BTreeSet<String> {
    let mut named = BTreeSet::new();
    for (at, _) in text.match_indices("examples/") {
        // Relative segments are transparent, so `a/b/../examples/` is still
        // read as a longer path and skipped, while a bare `../examples/` is not.
        let mut before = &text[..at];
        while let Some(shorter) = before
            .strip_suffix("../")
            .or_else(|| before.strip_suffix("./"))
        {
            before = shorter;
        }
        if before.ends_with('/') {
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
///
/// `sweep.toml` is carried in all three forms the guide's table uses — link
/// text, `../` target and `./` target — and must still appear once, which is
/// the set doing the deduplication.
#[test]
fn the_scan_reads_prefixed_names_and_ignores_the_other_tree() {
    let named = examples_named_in(
        "run `examples/percolation.toml`, see crates/frenkel/examples/m2_rating.rs,\n\
         every file in `examples/` and the glob examples/*.toml, plus\n\
         | [`examples/sweep.toml`](../examples/sweep.toml) | M6 |\n\
         and once more as [sweep](./examples/sweep.toml)",
    );
    assert_eq!(
        named,
        ["percolation.toml", "sweep.toml"]
            .iter()
            .map(|s| (*s).to_owned())
            .collect::<BTreeSet<String>>()
    );
}

/// A relative link target is the only place the guide names the *file* a table
/// row links to, so the scan must read it — while a relative segment in the
/// middle of a longer path must stay as skipped as any other longer path.
///
/// Each accepted name here appears in exactly one form, so the test fails if
/// either relative prefix stops being read: `circuit.toml` only as a `../`
/// target, `schedule.toml` only as a `./` target.
#[test]
fn the_scan_reads_relative_link_targets_but_not_a_longer_path() {
    let named = examples_named_in(
        "[`examples/sweep.toml`](../examples/sweep.toml), [circuit](../examples/circuit.toml),\n\
         [schedule](./examples/schedule.toml), but not a/b/../examples/elsewhere.toml\n\
         nor ./crates/frenkel/examples/m2_rating.rs nor ../crates/frenkel/examples/m6.rs",
    );
    assert_eq!(
        named,
        ["circuit.toml", "schedule.toml", "sweep.toml"]
            .iter()
            .map(|s| (*s).to_owned())
            .collect::<BTreeSet<String>>()
    );
}
