//! Structural guard for `docs/data-provenance.md`.
//!
//! `.gitattributes` merges that file with `merge=union`, so two branches that
//! edit the same row or the same header merge cleanly and leave both versions
//! behind. The per-parameter tests only look up the first matching line, so
//! they cannot see that. This test checks the shape of every table instead:
//!
//! - each table has exactly one header line and exactly one `|---|` separator,
//!   directly under the header, and no header appears in two tables;
//! - every row has the header's column count;
//! - no row key repeats. The key is the Name cell alone, so a union merge of
//!   two Value edits to one row (same Name, different Value) is caught. Rows
//!   that share a digitized abscissa carry an ordinal suffix in the Name
//!   (`, point 1 of 2`).

use std::collections::HashSet;

const DOC: &str = include_str!("../../../docs/data-provenance.md");

/// Split a table line into trimmed cells. Pipes inside backticks or escaped
/// as `\|` do not split.
fn cells(line: &str) -> Vec<String> {
    let line = line.trim();
    let inner = line.strip_prefix('|').unwrap_or(line);
    let inner = inner.strip_suffix('|').unwrap_or(inner);
    let mut out = Vec::new();
    let mut cur = String::new();
    let mut in_code = false;
    let mut chars = inner.chars().peekable();
    while let Some(c) = chars.next() {
        match c {
            '\\' if chars.peek() == Some(&'|') => {
                cur.push('|');
                chars.next();
            }
            '`' => {
                in_code = !in_code;
                cur.push(c);
            }
            '|' if !in_code => out.push(std::mem::take(&mut cur).trim().to_string()),
            _ => cur.push(c),
        }
    }
    out.push(cur.trim().to_string());
    out
}

fn is_separator(line: &str) -> bool {
    let cs = cells(line);
    !cs.is_empty()
        && cs
            .iter()
            .all(|c| !c.is_empty() && c.contains('-') && c.chars().all(|ch| ch == '-' || ch == ':'))
}

/// Contiguous runs of lines that start with `|`, with 1-based line numbers.
fn tables(doc: &str) -> Vec<Vec<(usize, &str)>> {
    let mut out: Vec<Vec<(usize, &str)>> = Vec::new();
    let mut prev_was_row = false;
    for (i, line) in doc.lines().enumerate() {
        if line.trim_start().starts_with('|') {
            if !prev_was_row {
                out.push(Vec::new());
            }
            out.last_mut().unwrap().push((i + 1, line));
            prev_was_row = true;
        } else {
            prev_was_row = false;
        }
    }
    out
}

/// Every structural problem in `doc`, as human-readable messages.
fn problems(doc: &str) -> Vec<String> {
    let mut errs = Vec::new();
    let tabs = tables(doc);
    if tabs.is_empty() {
        errs.push("no tables found".to_string());
    }
    let mut headers_seen: HashSet<String> = HashSet::new();
    for table in &tabs {
        let (hl, header) = table[0];
        let ncols = cells(header).len();
        if !headers_seen.insert(header.trim().to_string()) {
            errs.push(format!("line {hl}: duplicate header {header:?}"));
        }
        match table.get(1) {
            Some(&(sl, sep)) if is_separator(sep) => {
                if cells(sep).len() != ncols {
                    errs.push(format!(
                        "line {sl}: separator column count differs from header"
                    ));
                }
            }
            _ => errs.push(format!(
                "line {hl}: header is not followed by a |---| separator"
            )),
        }
        let mut keys: HashSet<String> = HashSet::new();
        for &(ln, line) in table.iter().skip(2) {
            if line.trim() == header.trim() {
                errs.push(format!("line {ln}: header repeated inside table"));
                continue;
            }
            if is_separator(line) {
                errs.push(format!("line {ln}: extra |---| separator"));
                continue;
            }
            let cs = cells(line);
            if cs.len() != ncols {
                errs.push(format!(
                    "line {ln}: {} columns, header has {ncols}",
                    cs.len()
                ));
            }
            let key = cs[0].clone();
            if !keys.insert(key.clone()) {
                errs.push(format!("line {ln}: repeated row key {key:?}"));
            }
        }
    }
    errs
}

#[test]
fn provenance_tables_are_well_formed() {
    let errs = problems(DOC);
    assert!(
        errs.is_empty(),
        "docs/data-provenance.md is malformed:\n{}",
        errs.join("\n")
    );
}

#[test]
fn detects_duplicated_row() {
    let row = DOC
        .lines()
        .find(|l| l.starts_with("| `BOLTZMANN`"))
        .unwrap();
    let bad = DOC.replacen(row, &format!("{row}\n{row}"), 1);
    assert!(problems(&bad)
        .iter()
        .any(|e| e.contains("repeated row key")));
}

#[test]
fn detects_value_edit_union_merge() {
    // A union merge of two Value edits to one row keeps both versions: same
    // Name, different Value. Use a renamed Nicollian row and a unique one.
    for prefix in [
        "| β(t_ox) Nicollian2007, EOT = 31.9 Å, point 2 of 2",
        "| `BOLTZMANN`",
    ] {
        let row = DOC.lines().find(|l| l.starts_with(prefix)).unwrap();
        let value = &cells(row)[1];
        let edited = row.replacen(&format!("| {value} |"), "| 9.99 |", 1);
        assert_ne!(edited, row);
        let bad = DOC.replacen(row, &format!("{row}\n{edited}"), 1);
        assert!(problems(&bad)
            .iter()
            .any(|e| e.contains("repeated row key")));
    }
}

#[test]
fn detects_duplicated_header() {
    let header = "| Name | Value | Unit | Where used | Source | Uncertainty | Notes |";
    let bad = DOC.replacen(header, &format!("{header}\n{header}"), 1);
    assert!(!problems(&bad).is_empty());
}

#[test]
fn detects_wrong_column_count() {
    let row = DOC
        .lines()
        .find(|l| l.starts_with("| `BOLTZMANN`"))
        .unwrap();
    let bad = DOC.replacen(row, &format!("{row} extra |"), 1);
    assert!(problems(&bad).iter().any(|e| e.contains("columns")));
}
