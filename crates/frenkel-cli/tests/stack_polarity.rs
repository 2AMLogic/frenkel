//! `[stack_mc.conduction]` (M8 + M6): the polarity-dependent stack run from
//! a TOML file. The reference rows are those of
//! `crates/frenkel/examples/m8_polarity.rs`.

use std::fs;
use std::path::Path;

use frenkel::testing::{assert_identical_across_threads, rel_err};
use frenkel_cli::run::run_text;
use frenkel_cli::sweep;
use serde_json::Value;

fn example() -> String {
    let p = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples/stack_mc_polarity.toml");
    fs::read_to_string(&p).unwrap_or_else(|e| panic!("{}: {e}", p.display()))
}

fn with_voltage(text: &str, v: f64) -> String {
    text.replace("voltage = 2.0 ", &format!("voltage = {v:?} "))
}

fn summary(text: &str) -> Value {
    serde_json::from_str(&run_text(text).unwrap().summary_json()).unwrap()
}

fn stack(text: &str) -> Value {
    summary(text)["stack_mc"].clone()
}

fn f(v: &Value) -> f64 {
    v.as_f64().unwrap()
}

const MECH: &str = "[stack_mc.conduction]\nmechanisms = [{ kind = \"direct_tunnelling\", \
fermi_energy = 8.01088317e-19, transverse_mass = 9.1093837139e-31 }]\n";

/// A `[stack_mc]` text with `layers` (the inline tables) and `extra` lines in
/// the conduction table, under the injection-energy law.
fn text(voltage: f64, layers: &[&str], conduction_extra: &str, samples: u32) -> String {
    format!(
        "schema_version = 1\n[rate_law]\nlaw = \"injection_energy\"\n[stack_mc]\n\
         voltage = {voltage:?}\ntemperature = 413.15\nseed = 1\nsamples = {samples}\n\
         layers = [\n{}\n]\n{MECH}{conduction_extra}",
        layers.join(",\n")
    )
}

const A: &str =
    "{ area = 1.6e-17, thickness = 2.0e-9, eps_r = 3.9, barrier_offset = 3.0, mass_ratio = 0.5 }";
const B: &str =
    "{ area = 1.6e-17, thickness = 2.0e-9, eps_r = 20.0, barrier_offset = 1.5, mass_ratio = 0.3 }";

#[test]
fn the_examples_two_rows_are_reproduced_from_toml() {
    let plus = stack(&with_voltage(&example(), 2.0));
    let c = &plus["conduction"];
    assert!(rel_err(f(&c["median_t_bd"]), 6.09e8) <= 5e-3, "{c}");
    assert_eq!(c["failing_layer"], 0);
    let minus = stack(&with_voltage(&example(), -2.0));
    let c = &minus["conduction"];
    assert!(rel_err(f(&c["median_t_bd"]), 5.17e3) <= 5e-3, "{c}");
    assert_eq!(c["failing_layer"], 1);
    assert_eq!(c["fields_include_builtin_field"], true);
    // The output carries every quantity the issue lists.
    for key in ["current_density", "injected_flux"] {
        assert!(f(&c[key]) > 0.0, "{key}");
    }
    for l in ["layer_0", "layer_1"] {
        let layer = &c["layers"][l];
        for key in ["field", "energy", "rate", "out_of_range_count"] {
            assert!(layer.get(key).is_some(), "{l}.{key}");
        }
    }
}

#[test]
fn a_single_layer_between_equal_electrodes_is_bit_identical_at_both_signs() {
    let run = |v| run_text(&text(v, &[A], "", 16)).unwrap();
    let (p, m) = (run(2.0), run(-2.0));
    assert_eq!(p.samples_csv(), m.samples_csv());
    let (sp, sm) = (
        stack(&text(2.0, &[A], "", 16)),
        stack(&text(-2.0, &[A], "", 16)),
    );
    assert_eq!(
        sp["conduction"]["current_density"],
        sm["conduction"]["current_density"]
    );
    assert_eq!(
        sp["conduction"]["layers"]["layer_0"]["rate"],
        sm["conduction"]["layers"]["layer_0"]["rate"]
    );
}

#[test]
fn a_symmetric_three_layer_stack_has_one_current_and_agreeing_medians() {
    let run = |v| stack(&text(v, &[A, B, A], "", 256));
    let (p, m) = (run(2.0), run(-2.0));
    assert!(
        rel_err(
            f(&p["conduction"]["current_density"]),
            f(&m["conduction"]["current_density"])
        ) <= 1e-9
    );
    // The anode layer fails: layer 0 at -V, layer 2 at +V.
    assert_eq!(p["conduction"]["failing_layer"], 0);
    assert_eq!(m["conduction"]["failing_layer"], 2);
    // Medians of 256 draws of one distribution with a spread of about a
    // factor 1.1 (the layer's Weibull shape is large): well inside 20 %.
    let (tp, tm) = (
        f(&p["conduction"]["median_t_bd"]),
        f(&m["conduction"]["median_t_bd"]),
    );
    assert!(rel_err(tp, tm) <= 0.2, "{tp:e} {tm:e}");
}

#[test]
fn reversing_the_layer_order_and_the_sign_reproduces_the_run() {
    let a = stack(&text(2.0, &[A, B], "", 256));
    let b = stack(&text(-2.0, &[B, A], "", 256));
    let (ca, cb) = (&a["conduction"], &b["conduction"]);
    assert!(rel_err(f(&ca["current_density"]), f(&cb["current_density"])) <= 1e-9);
    assert!(rel_err(f(&ca["injected_flux"]), f(&cb["injected_flux"])) <= 1e-9);
    for (i, j) in [(0, 1), (1, 0)] {
        let (la, lb) = (
            &ca["layers"][format!("layer_{i}")],
            &cb["layers"][format!("layer_{j}")],
        );
        assert!(
            rel_err(f(&la["energy"]), f(&lb["energy"])) <= 1e-9,
            "energy {i}"
        );
        assert!(rel_err(f(&la["rate"]), f(&lb["rate"])) <= 1e-9, "rate {i}");
        assert!(
            rel_err(f(&la["field"]), -f(&lb["field"])) <= 1e-9,
            "field {i}"
        );
    }
    assert_eq!(ca["failing_layer"], 0);
    assert_eq!(cb["failing_layer"], 1);
    let (ta, tb) = (f(&ca["median_t_bd"]), f(&cb["median_t_bd"]));
    assert!(rel_err(ta, tb) <= 0.2, "{ta:e} {tb:e}");
}

#[test]
fn a_graded_layer_with_equal_ends_reproduces_the_uniform_layer() {
    let graded = "{ area = 1.6e-17, thickness = 2.0e-9, eps_r = 3.9, grading = { sub_pieces = 4, \
barrier_offset = { start = 3.0, end = 3.0 }, mass_ratio = { start = 0.5, end = 0.5 } } }";
    let u = stack(&text(2.0, &[A, B], "", 64));
    let g = stack(&text(2.0, &[graded, B], "", 64));
    let (cu, cg) = (&u["conduction"], &g["conduction"]);
    assert!(rel_err(f(&cu["current_density"]), f(&cg["current_density"])) <= 1e-4);
    for l in ["layer_0", "layer_1"] {
        assert!(
            rel_err(f(&cu["layers"][l]["rate"]), f(&cg["layers"][l]["rate"])) <= 1e-4,
            "{l}"
        );
        assert!(
            rel_err(f(&cu["layers"][l]["field"]), f(&cg["layers"][l]["field"])) <= 1e-9,
            "{l}"
        );
    }
    assert!(rel_err(f(&cu["median_t_bd"]), f(&cg["median_t_bd"])) <= 1e-3);
}

#[test]
fn the_built_in_field_of_unequal_electrodes_reaches_the_layer_field() {
    let plain = stack(&text(2.0, &[A, B], "", 4));
    let shifted = stack(&text(2.0, &[A, B], "electrodes = [0.0, 0.5]\n", 4));
    let (fp, fs) = (
        f(&plain["conduction"]["layers"]["layer_0"]["field"]),
        f(&shifted["conduction"]["layers"]["layer_0"]["field"]),
    );
    assert!((fp - fs).abs() > 1e6, "{fp:e} {fs:e}");
    assert_eq!(plain["layer_field"].as_array().unwrap().len(), 2);
}

#[test]
fn hydrogen_release_reads_the_current_density_of_the_conduction_solve() {
    let t = text(2.0, &[A, B], "", 4).replace("injection_energy", "hydrogen_release");
    let s = stack(&t);
    assert!(f(&s["conduction"]["current_density"]) > 0.0);
    assert_eq!(s["law"], "hydrogen_release");
    // Without the conduction table the law still has no current density.
    let bare = "schema_version = 1\n[rate_law]\nlaw = \"hydrogen_release\"\n[stack_mc]\n\
        voltage = 2.0\ntemperature = 413.15\nseed = 1\nsamples = 1\n\
        layers = [{ area = 1.6e-17, thickness = 2.0e-9, eps_r = 3.9 }]\n";
    assert!(run_text(bare).is_err());
}

#[test]
fn an_input_without_conduction_keys_has_no_conduction_output() {
    let p = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples/stack_mc.toml");
    let s = stack(&fs::read_to_string(p).unwrap());
    assert!(s.get("conduction").is_none());
}

#[test]
fn conduction_keys_without_the_table_and_the_law_without_the_table_are_refused() {
    let no_table = "schema_version = 1\n[rate_law]\nlaw = \"one_over_e\"\nlambda_ref = 1.0e-3\n\
        E_ref = 5.0e8\nG = 3.0e9\n[stack_mc]\nvoltage = 2.0\ntemperature = 300.0\nseed = 1\n\
        samples = 1\nlayers = [{ area = 1.6e-17, thickness = 2.0e-9, eps_r = 3.9, \
        barrier_offset = 3.0 }]\n";
    let e = run_text(no_table).unwrap_err().to_string();
    assert!(
        e.contains("barrier_offset") && e.contains("[stack_mc.conduction]"),
        "{e}"
    );
    let law = no_table.replace(", barrier_offset = 3.0", "").replace(
        "law = \"one_over_e\"\nlambda_ref = 1.0e-3\nE_ref = 5.0e8\nG = 3.0e9",
        "law = \"injection_energy\"",
    );
    let e = run_text(&law).unwrap_err().to_string();
    assert!(e.contains("injection_energy"), "{e}");
    // A layer needs both its offset and its mass.
    let missing = text(
        2.0,
        &["{ area = 1.6e-17, thickness = 2.0e-9, eps_r = 3.9, barrier_offset = 3.0 }"],
        "",
        1,
    );
    assert!(run_text(&missing)
        .unwrap_err()
        .to_string()
        .contains("mass_ratio"));
}

#[test]
fn the_conduction_run_is_identical_across_thread_counts() {
    let t = text(2.0, &[A, B], "", 32);
    // 1 and 2 threads: the host is shared (`DEFAULT_THREAD_COUNTS` adds 8).
    assert_identical_across_threads(&[1, 2], || {
        let r = run_text(&t).unwrap();
        (r.summary_json(), r.samples_csv())
    });
}

#[test]
fn a_sweep_over_voltage_and_sign_has_one_row_per_run_with_the_columns() {
    let d = std::env::temp_dir().join(format!("frenkel-polarity-sweep-{}", std::process::id()));
    let _ = fs::remove_dir_all(&d);
    fs::create_dir_all(&d).unwrap();
    fs::write(d.join("base.toml"), example()).unwrap();
    fs::write(
        d.join("sweep.toml"),
        "schema_version = 1\nbase = \"base.toml\"\n[[axis]]\nkey = \"stack_mc.voltage\"\n\
         values = [-2.0, -1.5, 1.5, 2.0]\n",
    )
    .unwrap();
    let plan = sweep::plan_from_file(&d.join("sweep.toml")).unwrap();
    let out = d.join("out");
    let outcome = sweep::execute(&plan, &out, None, &mut |_| {}).unwrap().1;
    assert!(outcome.failed.is_empty(), "{:?}", outcome.failed);
    let csv = fs::read_to_string(out.join("results.csv")).unwrap();
    let mut lines = csv.lines();
    let header: Vec<&str> = lines.next().unwrap().split(',').collect();
    assert_eq!(lines.count(), 4);
    for col in [
        "stack_mc.conduction.current_density",
        "stack_mc.conduction.injected_flux",
        "stack_mc.conduction.median_t_bd",
        "stack_mc.conduction.failing_layer",
        "stack_mc.conduction.layers.layer_0.field",
        "stack_mc.conduction.layers.layer_1.energy",
        "stack_mc.conduction.layers.layer_1.rate",
        "stack_mc.conduction.layers.layer_1.out_of_range_count",
    ] {
        assert!(header.contains(&col), "{col} in {header:?}");
    }
}

/// Run the injection-energy stack at `v` volts and read the conduction block.
fn conduction_at(v: f64) -> Value {
    stack(&text(v, &[A], "", 16))["conduction"].clone()
}

#[test]
fn the_report_names_the_yield_branch_each_layer_uses() {
    // The delivered energy is the layer's anode-side energy; read it back and
    // check the branch against the 3.5 eV join.
    let mut seen = [false; 2];
    for v in [1.5, 2.0, 3.0, 4.0, 5.0, 6.0] {
        let c = conduction_at(v);
        let layer = &c["layers"]["layer_0"];
        let ev = f(&layer["energy"]) / 1.602_176_634e-19;
        let want = if ev <= 3.5 {
            "power_law"
        } else {
            "tabulated_high_energy"
        };
        assert_eq!(layer["yield_branch"], want, "V = {v}, E = {ev} eV");
        seen[usize::from(ev > 3.5)] = true;
    }
    assert!(seen[0] && seen[1], "the voltages must reach both branches");
}

#[test]
fn a_model_the_run_used_is_not_in_not_in_effect() {
    for v in [1.5, 5.0] {
        let c = conduction_at(v);
        let names: Vec<&str> = c["not_in_effect"]
            .as_array()
            .unwrap()
            .iter()
            .map(|n| n.as_str().unwrap())
            .collect();
        assert!(c["layers"]["layer_0"].get("yield_branch").is_some());
        assert!(names.iter().all(|n| !n.contains("yield")), "{names:?}");
        assert!(names.contains(&"non_ballistic_delivery"), "{names:?}");
    }
}

#[test]
fn conduction_summary_paths_match_prepared_problems_in_layer_order() {
    let base = stack(&example());
    assert_eq!(
        base["paths"],
        serde_json::json!(["next_reaction", "next_reaction"])
    );

    let one_over_e = "{ area = 1.6e-17, thickness = 2.0e-9, eps_r = 3.9, \
        barrier_offset = 3.0, mass_ratio = 0.5, \
        rate_law = { law = \"one_over_e\", lambda_ref = 1.0e-3, E_ref = 5.0e8, G = 3.0e9 } }";
    let mixed_01 = stack(&text(2.0, &[one_over_e, B], "", 4));
    assert_eq!(
        mixed_01["paths"],
        serde_json::json!(["time_change", "next_reaction"])
    );
    let mixed_10 = stack(&text(2.0, &[B, one_over_e], "", 4));
    assert_eq!(
        mixed_10["paths"],
        serde_json::json!(["next_reaction", "time_change"])
    );
}
