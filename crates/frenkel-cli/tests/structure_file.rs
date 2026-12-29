//! `stack.structure` and `stack_mc.structure`
//! (`docs/design/m6-cli.md`, "Structure files").

use std::path::PathBuf;

use frenkel_cli::error::CliError;
use frenkel_cli::input::Input;
use frenkel_cli::run::{execute, run_text, run_text_in, write_report};
use frenkel_cli::sweep;

const A0: f64 = 0.5 * 1e-9;

/// Bottom to top: SiO2 under HfO2, asymmetric in permittivity and thickness.
const FILE: &str = r#"{
  "format_version": 1, "length_unit_m": 1e-9, "entry_face": "top",
  "lattice_constant": 0.5, "lateral_extent": 4,
  "layers": [
    {"name": "il", "thickness": 1, "eps_r": [3.9, 0]},
    {"name": "hk", "thickness": 2, "material": {"key": "HfO2", "phase": "unspecified"}}
  ]
}"#;

const HEAD: &str = r#"schema_version = 1

[rate_law]
law = "injection_energy"

[stack_mc]
voltage = 2.0
temperature = 413.15
seed = 7
samples = 48
"#;

const CONDUCTION: &str = r#"
[stack_mc.conduction]
mechanisms = [
  { kind = "direct_tunnelling", fermi_energy = 8.01088317e-19, transverse_mass = 9.1093837139e-31 },
]
"#;

const SETTINGS: &str = r#"
[stack_mc.layer_settings.hk]
barrier_offset = 1.5
mass_ratio = 0.3

[stack_mc.layer_settings.il]
barrier_offset = 3.0
mass_ratio = 0.5
"#;

fn from_file() -> String {
    format!("{HEAD}structure = \"s.json\"\n{CONDUCTION}{SETTINGS}")
}

/// The inline input the file stands for: top layer first, thickness `nz a0`,
/// area `nx ny a0^2`.
fn inline() -> String {
    let area = 8.0 * 8.0 * A0 * A0;
    let layer = |nz: f64, eps: f64, barrier: f64, mass: f64| {
        format!(
            "  {{ a0 = {A0:e}, area = {area:e}, thickness = {:e}, eps_r = {eps:e}, \
             barrier_offset = {barrier:e}, mass_ratio = {mass:e} }},\n",
            nz * A0
        )
    };
    format!(
        "{HEAD}layers = [\n{}{}]\n{CONDUCTION}",
        layer(4.0, 25.0, 1.5, 0.3),
        layer(2.0, 3.9, 3.0, 0.5)
    )
}

fn dir(name: &str, file: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("frenkel-structure-{name}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    std::fs::write(d.join("s.json"), file).unwrap();
    d
}

#[test]
fn a_file_run_matches_the_inline_run_bit_for_bit() {
    let d = dir("bits", FILE);
    let inline = inline();
    let reference = run_text_in(&inline, &d, Some(1)).unwrap();
    assert!(!reference.summary_json().contains("structure_files"));
    for threads in [1, 2, 8] {
        let got = run_text_in(&from_file(), &d, Some(threads)).unwrap();
        assert_eq!(got.samples_csv(), reference.samples_csv(), "{threads}");
        assert_eq!(got.summary.stack_mc, reference.summary.stack_mc);
        // Every parameter has the same name and value; only the source of
        // the catalog's permittivity differs.
        let values = |r: &frenkel_cli::output::Report| -> Vec<(String, u64)> {
            r.summary
                .parameters
                .iter()
                .map(|p| (p.name.clone(), p.value.to_bits()))
                .collect()
        };
        assert_eq!(values(&got), values(&reference));
    }
}

#[test]
fn the_summary_reports_the_permittivity_provenance() {
    let d = dir("provenance", FILE);
    let report = run_text_in(&from_file(), &d, None).unwrap();
    let json: serde_json::Value = serde_json::from_str(&report.summary_json()).unwrap();
    let file = &json["structure_files"][0];
    assert_eq!(file["section"], "stack_mc");
    assert_eq!(file["entry_face"], "top");
    assert_eq!(file["layers"][0]["name"], "hk");
    assert_eq!(file["layers"][0]["permittivity"]["source"], "library");
    assert_eq!(file["layers"][0]["permittivity"]["set"], "HfO2");
    assert_eq!(file["layers"][0]["permittivity"]["kind"], "reviewed");
    assert_eq!(file["layers"][1]["permittivity"]["source"], "inline");
    let eps = |i: usize| {
        let name = format!("stack_mc.layers[{i}].eps_r");
        let p = report.summary.parameters.iter().find(|p| p.name == name);
        serde_json::to_value(p.unwrap()).unwrap()["source"].clone()
    };
    assert_eq!((eps(0), eps(1)), ("citation".into(), "user".into()));
}

/// Choice 3: the file's top layer is at the `voltage` electrode.
#[test]
fn a_stack_solve_runs_from_the_top_of_the_file() {
    let d = dir("order", FILE);
    let input = "schema_version = 1\n[stack]\nvoltage = 1.0\nstructure = \"s.json\"\n";
    let report = run_text_in(input, &d, None).unwrap();
    let stack = report.summary.stack.unwrap();
    // HfO2 first: the thick high-permittivity layer has the low field.
    assert!(stack.field[0] < stack.field[1], "{:?}", stack.field);
    assert_eq!(
        report.summary.structure_files[0].layers[0].thickness,
        4.0 * A0
    );
    // Without a lattice the field solve still runs (choice 1).
    std::fs::write(d.join("s.json"), FILE.replace("\"lateral_extent\": 4,", "")).unwrap();
    let report = run_text_in(input, &d, None).unwrap();
    assert_eq!(
        report.summary.structure_files[0].layers[0].thickness,
        2.0 * 1e-9
    );
    assert_eq!(report.summary.structure_files[0].layers[0].cells, None);
}

#[test]
fn each_section_requires_exactly_one_layer_source_at_parse_time() {
    for (section, head) in [
        ("stack", "schema_version = 1\n[stack]\nvoltage = 1.0\n"),
        ("stack_mc", HEAD),
    ] {
        for (keys, expected) in [
            (
                "",
                format!("give `{section}.layers` or `{section}.structure`"),
            ),
            (
                "layers = []",
                format!("[{section}] requires a non-empty `{section}.layers` array"),
            ),
            ("structure = 's.json'\nlayers = []", "not both".to_owned()),
        ] {
            let e = Input::parse(&format!("{head}{keys}"))
                .unwrap_err()
                .to_string();
            assert!(e.contains(&expected), "{section}: {e}");
        }
    }
}

#[test]
fn execute_checks_layer_sources_before_opening_files() {
    let field = "schema_version = 1\n[stack]\nvoltage = 1.0\n\
                 layers = [{ thickness = 1e-9, eps_r = 4 }]";
    let mut stack = Input::parse(field).unwrap();
    stack.stack.as_mut().unwrap().structure = Some("unresolved.json".to_owned());
    let mut stack_mc = Input::parse(&inline()).unwrap();
    stack_mc.stack_mc.as_mut().unwrap().structure = Some("unresolved.json".to_owned());

    for (section, input) in [("stack", stack), ("stack_mc", stack_mc)] {
        let error = execute(&input).expect_err("conflicting layer sources");
        assert!(
            matches!(&error, CliError::Invalid(message)
                if message.contains(&format!("`{section}.layers` or `{section}.structure`, not both"))),
            "{error}"
        );
    }
}

#[test]
fn execute_refuses_named_settings_on_inline_layers() {
    let mut input = Input::parse(include_str!("../../../examples/stack_mc.toml")).unwrap();
    let settings = toml::from_str(
        r#"
        [hk.rate_law]
        law = "one_over_e"
        lambda_ref = 1e3
        E_ref = 5e8
        G = 3e9
        "#,
    )
    .unwrap();
    input.stack_mc.as_mut().unwrap().layer_settings = Some(settings);
    let error = execute(&input).expect_err("named settings require a structure file");
    assert!(
        matches!(&error, CliError::Invalid(message)
            if message.contains("stack_mc.layer_settings goes with stack_mc.structure")),
        "{error}"
    );
}

#[test]
fn refusals_name_the_section_and_the_cause() {
    let d = dir("refusals", FILE);
    let refused = |input: &str, what: &str| {
        let e = run_text_in(input, &d, None).unwrap_err().to_string();
        assert!(e.contains(what), "{what}: {e}");
    };
    let both = format!(
        "{}layers = [{{ area = 1.0, thickness = 1.0, eps_r = 1.0 }}]\n",
        { format!("{HEAD}structure = \"s.json\"\n") }
    );
    refused(&both, "not both");
    refused(
        &from_file().replace("layer_settings.il", "layer_settings.other"),
        "no layer of that name",
    );
    // Choice 5: the settings go through the checks of inline layers.
    refused(
        &format!("{HEAD}structure = \"s.json\"\n{CONDUCTION}"),
        "barrier_offset",
    );
    refused(
        &format!("{}{SETTINGS}", inline()),
        "goes with stack_mc.structure",
    );
    let e = run_text(&from_file()).unwrap_err().to_string();
    assert!(e.contains("relative"), "{e}");

    for (file, what) in [
        // Choice 1.
        (FILE.replace("\"lattice_constant\": 0.5,", ""), "no lattice"),
        // Choice 2.
        (FILE.replace("\"thickness\": 1, ", ""), "layer `il`"),
        // Choice 4.
        (FILE.replace("unspecified", "cubic"), "phase `cubic`"),
    ] {
        std::fs::write(d.join("s.json"), file).unwrap();
        refused(&from_file(), what);
    }
}

#[test]
fn the_structure_file_is_part_of_a_sweep_run_id() {
    let d = dir("sweep", FILE);
    std::fs::write(d.join("base.toml"), from_file()).unwrap();
    let spec = "schema_version = 1\nbase = \"base.toml\"\n\
                [[axis]]\nkey = \"stack_mc.samples\"\nvalues = [4, 8]\n";
    let before = sweep::plan_from_text(spec, &d).unwrap();
    let out = d.join("out");
    let (manifest, outcome) = sweep::execute(&before, &out, Some(2), &mut |_| {}).unwrap();
    assert!(outcome.failed.is_empty(), "{:?}", outcome.failed);
    assert_eq!(manifest.structure_files.len(), 1);
    // A run in the sweep is the standalone run.
    let single = run_text_in(&before.runs[0].input, &d, None).unwrap();
    write_report(&single, &d.join("single")).unwrap();
    assert_eq!(
        std::fs::read(d.join("single/summary.json")).unwrap(),
        std::fs::read(
            out.join("runs")
                .join(&before.runs[0].id)
                .join("summary.json")
        )
        .unwrap()
    );

    std::fs::write(d.join("s.json"), FILE.replace("3.9", "4.0")).unwrap();
    let after = sweep::plan_from_text(spec, &d).unwrap();
    assert_ne!(before.sweep_hash, after.sweep_hash);
    for (a, b) in before.runs.iter().zip(&after.runs) {
        assert_ne!(a.id, b.id);
    }
    // A replay uses the captured file, not the one now on disk.
    std::fs::remove_file(d.join("s.json")).unwrap();
    let replay = sweep::replay(
        &out.join("manifest.json"),
        &d.join("replay"),
        Some(1),
        &mut |_| {},
    )
    .unwrap();
    assert!(replay.mismatches.is_empty(), "{:?}", replay.mismatches);
}

#[test]
fn a_sweep_axis_can_set_the_rate_of_a_layer_named_with_a_period() {
    let d = dir("dotted-layer", &FILE.replace("\"hk\"", "\"high.k\""));
    let base = r#"
        schema_version = 1

        [rate_law]
        law = "one_over_e"
        lambda_ref = 1e-3
        E_ref = 5e8
        G = 3e9

        [stack_mc]
        voltage = 2
        temperature = 300
        seed = 7
        samples = 2
        structure = "s.json"

        [stack_mc.layer_settings."high.k".rate_law]
        law = "one_over_e"
        lambda_ref = 2e-3
        E_ref = 5e8
        G = 3e9
    "#;
    std::fs::write(d.join("base.toml"), base).unwrap();
    for (name, axis) in [
        (
            "basic",
            r#"key = 'stack_mc.layer_settings."high.k".rate_law.lambda_ref'"#,
        ),
        (
            "literal",
            r#"key = "stack_mc.layer_settings.'high.k'.rate_law.lambda_ref""#,
        ),
    ] {
        let spec = format!(
            "schema_version = 1\nbase = 'base.toml'\n[[axis]]\n{axis}\nvalues = [0.004, 0.008]"
        );
        let plan = sweep::plan_from_text(&spec, &d).unwrap();
        let out = d.join(name);
        let (manifest, outcome) = sweep::execute(&plan, &out, Some(1), &mut |_| {}).unwrap();
        assert!(outcome.failed.is_empty(), "{:?}", outcome.failed);
        assert_eq!(manifest.runs.len(), 2);
        for (run, expected) in manifest.runs.iter().zip([0.004, 0.008]) {
            let summary: serde_json::Value = serde_json::from_slice(
                &std::fs::read(out.join("runs").join(&run.id).join("summary.json")).unwrap(),
            )
            .unwrap();
            assert_eq!(summary["structure_files"][0]["layers"][0]["name"], "high.k");
            let parameters = summary["parameters"].as_array().unwrap();
            let rate = |name| {
                parameters.iter().find(|p| p["name"] == name).unwrap()["value"]
                    .as_f64()
                    .unwrap()
            };
            assert_eq!(rate("stack_mc.layers[0].rate_law.lambda_ref"), expected);
            assert_eq!(rate("rate_law.lambda_ref"), 1e-3);
        }
    }
}
