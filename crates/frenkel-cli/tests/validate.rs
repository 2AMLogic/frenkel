//! `frenkel-cli validate` at the CI budget: the report is bit-identical on
//! 1, 2 and 8 threads, every check passes, every provenance key names one
//! row of `docs/data-provenance.md`, ids are unique, and a check on a row
//! whose `Name` cell holds a pipe is given that row's standing.

use std::collections::HashSet;

use frenkel::testing::{assert_identical_across_threads, DEFAULT_THREAD_COUNTS};
use frenkel::validation_report::{standing, Standing, PROVENANCE};
use frenkel_cli::validate::{validate, write_validation, Format};

#[test]
fn ci_report_is_identical_on_1_2_and_8_threads_and_passes() {
    let md = assert_identical_across_threads(&DEFAULT_THREAD_COUNTS, || {
        let v = validate(Format::Markdown).unwrap();
        (v.text, v.failed)
    });
    assert_eq!(md.1, 0, "a check failed:\n{}", md.0);
    for milestone in ["M1", "M2", "M3", "M4", "M5", "M7", "M8", "M9", "M10"] {
        assert!(md.0.contains(&format!("| {milestone} |")), "{milestone}");
    }
    assert!(md.0.contains("Not covered yet: none."));

    // The JSON report parses, agrees with the Markdown on the check ids, and
    // every provenance key resolves to exactly one row.
    let v = validate(Format::Json).unwrap();
    assert_eq!(v.failed, 0);
    let json: serde_json::Value = serde_json::from_str(&v.text).unwrap();
    assert_eq!(json["failed"], 0);
    let checks = json["checks"].as_array().unwrap();
    assert!(checks.len() >= 18, "{}", checks.len());
    let mut ids = HashSet::new();
    for c in checks {
        let id = c["id"].as_str().unwrap();
        assert!(ids.insert(id), "duplicate check id {id}");
        assert!(
            md.0.contains(&format!("`{id}`")),
            "{id} missing in Markdown"
        );
        let key = c["provenance"].as_str().unwrap();
        assert_ne!(standing(PROVENANCE, key), Standing::Unresolved, "{key}");
        for f in ["clause", "observed", "reference", "tolerance", "verdict"] {
            assert!(!c[f].is_null(), "{id}: {f}");
        }
        assert_eq!(c["verdict"], "PASS", "{id}");
    }
    // Open standings are shown next to a PASS, not hidden.
    assert!(checks.iter().any(|c| c["standing"] == "assumed"));
    assert!(checks.iter().any(|c| c["standing"] == "cited"));

    let piped_rows = [
        "`stack` test inputs (#212)",
        "M10 integrator validation inputs",
        "M10 one-layer exponential inputs",
    ];
    let on_piped_rows: Vec<&serde_json::Value> = checks
        .iter()
        .filter(|c| piped_rows.contains(&c["provenance"].as_str().unwrap()))
        .collect();
    assert_eq!(on_piped_rows.len(), 10, "{on_piped_rows:?}");
    for c in on_piped_rows {
        let id = c["id"].as_str().unwrap();
        let key = c["provenance"].as_str().unwrap();
        assert_eq!(c["standing"], "assumed", "{id}");
        let row =
            md.0.lines()
                .find(|l| l.starts_with(&format!("| `{id}` |")))
                .unwrap_or_else(|| panic!("{id} missing in Markdown"));
        let cells = gfm_cells(row);
        assert_eq!(cells.len(), 9, "{id}: {row}");
        assert_eq!(cells[8], format!("{key} (assumed)"), "{id}");
    }

    let dir = std::env::temp_dir().join(format!("frenkel-validate-{}", std::process::id()));
    write_validation(&v, Format::Json, &dir).unwrap();
    let written = std::fs::read_to_string(dir.join("validation-report.json")).unwrap();
    assert_eq!(written, v.text);
    let _ = std::fs::remove_dir_all(&dir);
}

/// The cells of one GFM table row: split on `|` that is not escaped as `\|`.
fn gfm_cells(row: &str) -> Vec<String> {
    let inner = row
        .trim()
        .strip_prefix('|')
        .unwrap()
        .strip_suffix('|')
        .unwrap();
    let mut cells = vec![String::new()];
    let mut chars = inner.chars().peekable();
    while let Some(ch) = chars.next() {
        match ch {
            '\\' if chars.peek() == Some(&'|') => {
                cells.last_mut().unwrap().push('|');
                chars.next();
            }
            '|' => cells.push(String::new()),
            _ => cells.last_mut().unwrap().push(ch),
        }
    }
    cells.iter().map(|c| c.trim().to_owned()).collect()
}
