//! `frenkel-cli validate` at the CI budget: the report is bit-identical on
//! 1, 2 and 8 threads, every check passes, every provenance key names one
//! row of `docs/data-provenance.md`, and ids are unique.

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

    let dir = std::env::temp_dir().join(format!("frenkel-validate-{}", std::process::id()));
    write_validation(&v, Format::Json, &dir).unwrap();
    let written = std::fs::read_to_string(dir.join("validation-report.json")).unwrap();
    assert_eq!(written, v.text);
    let _ = std::fs::remove_dir_all(&dir);
}
