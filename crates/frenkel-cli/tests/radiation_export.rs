//! `[radiation]` with `damage_export` (#865): the example run against explicit
//! doses, path resolution, the summary record and the refusals.

use std::path::{Path, PathBuf};
use std::process::Command;

use frenkel_cli::run::{run_text, run_text_in};
use sha2::{Digest, Sha256};

fn examples() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples")
}

fn read(name: &str) -> String {
    let p = examples().join(name);
    std::fs::read_to_string(&p).unwrap_or_else(|e| panic!("{}: {e}", p.display()))
}

const EXPORT_KEYS: &str = "damage_export = \"radiation_export.csv\"   # relative to this file\n\
                           film_top_m = 1.1e-8                      # m, x of the film top in the export\n";

/// The example with its dose source replaced by `keys`.
fn with_source(keys: &str) -> String {
    let text = read("radiation_export.toml");
    assert!(text.contains(EXPORT_KEYS), "the example changed");
    text.replace(EXPORT_KEYS, keys)
}

fn error(text: &str) -> String {
    run_text_in(text, &examples(), None)
        .expect_err(text)
        .to_string()
}

#[test]
fn the_export_run_matches_explicit_doses_and_records_the_file() {
    let from_export = run_text_in(&read("radiation_export.toml"), &examples(), None).unwrap();
    let explicit = run_text(&with_source("dose_gy = [10.0, 10.0, 10.0]\n")).unwrap();
    // The starting population (the `defects` column) and the breakdown results.
    assert_eq!(from_export.samples_csv(), explicit.samples_csv());
    // And the doses did something.
    let none = run_text(&with_source("dose_gy = [0.0, 0.0, 0.0]\n")).unwrap();
    assert_ne!(from_export.samples_csv(), none.samples_csv());

    let json: serde_json::Value = serde_json::from_str(&from_export.summary_json()).unwrap();
    let e = &json["damage_export"];
    let sha: String =
        Sha256::digest(std::fs::read(examples().join("radiation_export.csv")).unwrap())
            .iter()
            .map(|b| format!("{b:02x}"))
            .collect();
    assert_eq!(e["sha256"], sha);
    assert_eq!(e["path"], "radiation_export.csv");
    assert_eq!(e["producer"], "hand-written");
    assert_eq!(e["engine"], "ion");
    assert_eq!(e["lindhard_version"], "0.0.1");
    assert_eq!(e["seed"], 1);
    assert_eq!(e["input_sha256"], "0".repeat(64));
    assert_eq!(e["film_top_m"], 1.1e-8);
    for d in e["dose_gy"].as_array().unwrap() {
        // Stated rounding of the mapping.
        assert!((d.as_f64().unwrap() / 10.0 - 1.0).abs() < 1e-12, "{d}");
    }
    let note = e["assumptions"].as_str().unwrap();
    assert!(note.contains("averaged out"), "{note}");
    assert!(note.contains("uniform density and energy"), "{note}");
    assert!(!explicit.summary_json().contains("damage_export"));
}

#[test]
fn a_relative_export_path_is_relative_to_the_input_file() {
    let dir = std::env::temp_dir().join(format!("frenkel-cli-export-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    // The working directory holds neither the input nor the export.
    let status = Command::new(env!("CARGO_BIN_EXE_frenkel-cli"))
        .current_dir(&dir)
        .arg("run")
        .arg(
            examples()
                .canonicalize()
                .unwrap()
                .join("radiation_export.toml"),
        )
        .args(["-o", "out"])
        .status()
        .unwrap();
    assert!(status.success());
    let summary = std::fs::read_to_string(dir.join("out/summary.json")).unwrap();
    assert!(summary.contains("\"damage_export\""), "{summary}");
    std::fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn text_without_a_directory_needs_an_absolute_path() {
    let e = run_text(&read("radiation_export.toml"))
        .unwrap_err()
        .to_string();
    assert!(e.contains("give an absolute path"), "{e}");
    let abs = examples()
        .canonicalize()
        .unwrap()
        .join("radiation_export.csv");
    let text = with_source(&format!(
        "damage_export = {:?}\nfilm_top_m = 1.1e-8\n",
        abs.display().to_string()
    ));
    run_text(&text).unwrap();
}

#[test]
fn mixed_missing_and_incomplete_dose_sources_are_refused() {
    let list = "dose_gy = [1.0, 1.0, 1.0]\n";
    let path = "damage_export = \"radiation_export.csv\"\n";
    let top = "film_top_m = 1.1e-8\n";
    for (keys, want) in [
        (String::new(), "needs dose_gy, or damage_export"),
        (path.to_owned(), "needs film_top_m"),
        (top.to_owned(), "needs damage_export"),
        (format!("{list}{path}"), "not both"),
        (format!("{list}{top}"), "not both"),
        (format!("{list}{path}{top}"), "not both"),
        (format!("{path}film_top_m = nan\n"), "must be finite"),
    ] {
        let e = error(&with_source(&keys));
        assert!(e.contains(want), "{keys:?}: {e}");
    }
}

#[test]
fn file_and_mapping_failures_name_the_file_and_the_reason() {
    for (keys, want) in [
        (
            "damage_export = \"absent.csv\"\nfilm_top_m = 1.1e-8\n",
            "absent.csv",
        ),
        (
            "damage_export = \"integrator.toml\"\nfilm_top_m = 1.1e-8\n",
            "cannot read the damage export",
        ),
        (
            "damage_export = \"radiation_export.csv\"\nfilm_top_m = 0.9e-8\n",
            "does not cover the film top",
        ),
        (
            "damage_export = \"radiation_export.csv\"\nfilm_top_m = 1.2e-8\n",
            "does not cover the film bottom",
        ),
    ] {
        let e = error(&with_source(keys));
        assert!(e.contains(want), "{keys:?}: {e}");
    }
}

#[test]
fn the_other_radiation_restrictions_hold_for_an_export() {
    let base = read("radiation_export.toml");
    for (from, to) in [
        ("yield_per_gy = 1.0e24", "yield_per_gy = -1.0"),
        (
            "yield_per_gy = 1.0e24",
            "yield_per_gy = 1.0e24\nanneal_fraction = 1.5",
        ),
        (
            "yield_per_gy = 1.0e24",
            "yield_per_gy = 1.0e24\nkind = \"charged\"",
        ),
        (
            "yield_per_gy = 1.0e24",
            "yield_per_gy = 1.0e24\n[initial_defects]\ndensity = 1.0e24",
        ),
    ] {
        error(&base.replace(from, to));
    }
}
