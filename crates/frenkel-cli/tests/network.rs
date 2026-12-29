//! `[network]` (M4/M6): the ladder solve, the capacity search and the
//! integrator run at the delivered voltage, checked against closed forms and
//! `frenkel::network`.

use std::path::Path;

use frenkel::conduction::qpc::{ohmic_current, QuantumPointContact};
use frenkel::conduction::stack::SeriesCircuit;
use frenkel::network::{Ladder, SamplePosition, Shunt, UniformLine};
use frenkel::parameter::Parameter;
use frenkel::testing::{assert_identical_across_threads, DEFAULT_THREAD_COUNTS};
use frenkel_cli::run::{run_text, write_report};
use frenkel_cli::CliError;
use serde_json::Value;

fn example(name: &str) -> String {
    let p = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../examples")
        .join(name);
    std::fs::read_to_string(&p).unwrap_or_else(|e| panic!("{}: {e}", p.display()))
}

fn summary(text: &str) -> Value {
    serde_json::from_str(&run_text(text).unwrap().summary_json()).unwrap()
}

fn floats(v: &Value) -> Vec<f64> {
    v.as_array()
        .unwrap()
        .iter()
        .map(|x| x.as_f64().unwrap())
        .collect()
}

fn bits(v: &[f64]) -> Vec<u64> {
    v.iter().map(|x| x.to_bits()).collect()
}

fn head(v_src: f64, rs: f64, r_seg: f64, gp: f64) -> String {
    format!(
        "schema_version = 1\n[network]\nsource_voltage = {v_src:?}\nsource_resistance = {rs:?}\n\
         segment_resistance = {r_seg:?}\nparallel_conductance = {gp:?}\n"
    )
}

const QPC: &str = "law = \"qpc\"\nqpc_modes = 1.0\nqpc_phi = 1.6e-20\nqpc_alpha = 1.25e20\n";

fn contact() -> QuantumPointContact {
    QuantumPointContact::new(
        Parameter::assumed(1.0, "1"),
        Parameter::assumed(1.6e-20, "J"),
        Parameter::assumed(1.25e20, "1/J"),
    )
    .unwrap()
}

fn circuit(rs: f64, gp: f64) -> SeriesCircuit {
    SeriesCircuit::new(Parameter::assumed(rs, "ohm"), Parameter::assumed(gp, "S")).unwrap()
}

/// A three-node ladder: ohmic, QPC and a linear sample at node 2.
fn ladder_text(r_seg: f64) -> String {
    head(3.0, 200.0, r_seg, 2.0e-5)
        + "sample = 2\n[[network.shunts]]\nlaw = \"ohmic\"\nresistance = 5.0e3\n\
           [[network.shunts]]\n"
        + QPC
        + "[[network.shunts]]\nlaw = \"linear\"\nconductance = 3.0e-5\n"
}

#[test]
fn a_shared_node_is_the_divider_with_the_leakage_once() {
    let text = head(3.0, 200.0, 0.0, 2.0e-4)
        + "sample = 1\n[[network.shunts]]\nlaw = \"ohmic\"\nresistance = 1.0e3\n\
           [[network.shunts]]\nlaw = \"linear\"\nconductance = 5.0e-4\n";
    let n = &summary(&text)["network"];
    let want = 3.0 / (1.0 + 200.0 * (1.0e-3 + 5.0e-4 + 2.0e-4));
    let v = n["delivered_voltage"].as_f64().unwrap();
    assert!((v / want - 1.0).abs() < 1.0e-12, "{v} {want}");
    assert_eq!(n["delivered_fraction"].as_f64().unwrap(), v / 3.0);
    assert_eq!(floats(&n["node_voltages"]), vec![v; 2]);
    assert_eq!(
        floats(&n["shunt_currents"]),
        vec![ohmic_current(1.0e3, v).unwrap(), 5.0e-4 * v]
    );
    assert_eq!(n["parallel_current"].as_f64().unwrap(), 2.0e-4 * v);
}

#[test]
fn a_distributed_ladder_is_the_library_solve_bit_for_bit() {
    let lib = Ladder::new(
        circuit(200.0, 2.0e-5),
        Parameter::assumed(50.0, "ohm"),
        vec![
            Shunt::Ohmic(5.0e3),
            Shunt::Qpc(contact()),
            Shunt::Linear(3.0e-5),
        ],
        2,
    )
    .unwrap()
    .solve(3.0)
    .unwrap();
    let n = &summary(&ladder_text(50.0))["network"];
    let v = floats(&n["node_voltages"]);
    assert_eq!(bits(&v), bits(&lib.voltages));
    assert!(v[0] > v[1] && v[1] > v[2]);
    let delivered = n["delivered_voltage"].as_f64().unwrap();
    assert_eq!(delivered.to_bits(), lib.delivered.to_bits());
    assert_eq!(n["delivered_fraction"].as_f64().unwrap(), delivered / 3.0);
    assert_eq!(
        bits(&floats(&n["shunt_currents"])),
        bits(&[
            ohmic_current(5.0e3, v[0]).unwrap(),
            contact().current(v[1]).unwrap(),
            3.0e-5 * v[2],
        ])
    );
}

fn shunt_table(name: &str, g: f64) -> String {
    format!("[network.capacity.{name}]\nlaw = \"linear\"\nconductance = {g:?}\n")
}

fn capacity(r_seg: f64, position: &str, target: f64, sample_g: f64, extra: &str) -> String {
    head(1.0, 10.0, r_seg, 0.0)
        + &format!(
            "[network.capacity]\nposition = \"{position}\"\ntarget_fraction = {target:?}\n{extra}"
        )
        + &shunt_table("sample", sample_g)
        + &shunt_table("spot", 1.0e-3)
}

#[test]
fn lumped_capacity_is_the_closed_form() {
    // (1/0.7 - 1) / (10 * 1e-3) = 42.857...
    let n = &summary(&capacity(0.0, "far", 0.7, 0.0, ""))["network"];
    assert_eq!(n["mode"], "capacity");
    assert_eq!(n["capacity"]["outcome"], "maximum");
    assert_eq!(n["capacity"]["max_spots"], 42);
    assert_eq!(n["sample"], 42);
    assert_eq!(floats(&n["node_voltages"]).len(), 43);
}

#[test]
fn distributed_capacity_matches_uniform_line_near_and_far() {
    let mut counts = Vec::new();
    for (name, position) in [("near", SamplePosition::Near), ("far", SamplePosition::Far)] {
        let line = UniformLine {
            circuit: circuit(10.0, 0.0),
            r_segment: Parameter::assumed(1.0, "ohm"),
            sample: Shunt::Linear(1.0e-4),
            spot: Shunt::Linear(1.0e-3),
            position,
            v_src: 1.0,
        };
        let want = line.largest_n(0.8, 10_000).unwrap().unwrap();
        let n = &summary(&capacity(1.0, name, 0.8, 1.0e-4, ""))["network"];
        assert_eq!(n["capacity"]["max_spots"], want as u64);
        let fraction = n["delivered_fraction"].as_f64().unwrap();
        assert_eq!(
            fraction.to_bits(),
            line.delivered_fraction(want).unwrap().to_bits()
        );
        assert!(fraction >= 0.8);
        assert!(line.delivered_fraction(want + 1).unwrap() < 0.8);
        counts.push(want);
    }
    assert!(counts[1] < counts[0], "{counts:?}");
}

#[test]
fn capacity_outcomes_are_distinct() {
    // Without spots the fraction is 1 / (1 + 10 * 1e-2) = 0.909.
    let missed = &summary(&capacity(0.0, "near", 0.95, 1.0e-2, ""))["network"];
    assert_eq!(missed["capacity"]["outcome"], "target_missed_without_spots");
    assert!(missed["capacity"].get("max_spots").is_none());
    assert!(missed.get("delivered_voltage").is_none());
    // One spot gives 1 / (1 + 10 * 1.1e-2) = 0.901.
    let zero = &summary(&capacity(0.0, "near", 0.905, 1.0e-2, ""))["network"];
    assert_eq!(zero["capacity"]["outcome"], "maximum");
    assert_eq!(zero["capacity"]["max_spots"], 0);
    assert_eq!(floats(&zero["node_voltages"]).len(), 1);
    let e = run_text(&capacity(0.0, "near", 0.5, 0.0, "n_limit = 8\n")).unwrap_err();
    assert!(matches!(e, CliError::Run(_)), "{e:?}");
    assert!(e.to_string().contains("N = 8"), "{e}");
    // Near end of a resistive line: the fraction levels off (here near
    // 0.76), so a lower target is met at every bound.
    let e = run_text(&capacity(1.0, "near", 0.7, 0.0, "")).unwrap_err();
    assert!(e.to_string().contains("N = 10000"), "{e}");
}

/// The example's integrator run at a literal `stress.voltage`, without the
/// network.
fn literal(voltage: f64) -> String {
    let text = example("network.toml");
    let (lattice, rest) = text.split_once("\n[network]").unwrap();
    let rest = &rest[rest.find("[rate_law]").unwrap()..];
    let rest = rest.replace(
        "mode = \"constant_voltage\"",
        &format!("mode = \"constant_voltage\"\nvoltage = {voltage:?}"),
    );
    format!("{lattice}{rest}")
}

#[test]
fn the_integrator_runs_at_the_delivered_voltage() {
    let coupled = run_text(&example("network.toml")).unwrap();
    let delivered = coupled
        .summary
        .network
        .as_ref()
        .unwrap()
        .solve
        .as_ref()
        .unwrap()
        .delivered_voltage;
    let direct = run_text(&literal(delivered)).unwrap();
    assert_eq!(coupled.samples_csv(), direct.samples_csv());
    assert_eq!(coupled.summary.integrator, direct.summary.integrator);
    let unloaded = run_text(&literal(5.0)).unwrap();
    assert_ne!(coupled.samples_csv(), unloaded.samples_csv());
    // The voltage is reported as computed, not as an input.
    let s = summary(&example("network.toml"));
    let row = |name: &str| {
        s["parameters"]
            .as_array()
            .unwrap()
            .iter()
            .find(|p| p["name"] == name)
            .cloned()
    };
    assert!(row("stress.voltage").is_none());
    assert_eq!(
        row("network.delivered_voltage").unwrap()["source"],
        "formula"
    );
    let source = row("network.source_voltage").unwrap();
    assert_eq!(source["source"], "assumed");
    assert_eq!(source["unit"], "V");
    assert_eq!(row("network.shunts[1].qpc_phi").unwrap()["unit"], "J");
}

#[test]
fn a_declared_uncertainty_is_kept() {
    let text = ladder_text(0.0).replace(
        "source_voltage = 3.0",
        "source_voltage = { value = 3.0, uncertainty = 0.1 }",
    );
    let s = summary(&text);
    let p = s["parameters"]
        .as_array()
        .unwrap()
        .iter()
        .find(|p| p["name"] == "network.source_voltage")
        .unwrap();
    assert_eq!(p["uncertainty"], 0.1);
}

#[test]
fn outputs_are_identical_on_1_2_and_8_threads() {
    for text in [
        ladder_text(50.0),
        capacity(1.0, "far", 0.7, 0.0, ""),
        example("network.toml"),
    ] {
        assert_identical_across_threads(&DEFAULT_THREAD_COUNTS, || {
            let r = run_text(&text).unwrap();
            (r.summary_json(), r.samples_csv())
        });
    }
}

#[test]
fn a_network_alone_writes_no_sample_table() {
    let dir = std::env::temp_dir().join(format!("frenkel-cli-network-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    write_report(&run_text(&ladder_text(50.0)).unwrap(), &dir).unwrap();
    assert!(dir.join("summary.json").exists());
    assert!(!dir.join("samples.csv").exists());
    std::fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn inputs_without_a_network_have_no_network_block() {
    for name in ["integrator.toml", "percolation.toml", "circuit.toml"] {
        assert!(summary(&example(name)).get("network").is_none(), "{name}");
    }
}

fn refused(text: &str, needle: &str) {
    let e = run_text(text).unwrap_err();
    assert!(matches!(e, CliError::Invalid(_)), "{needle}: {e:?}");
    assert!(e.to_string().contains(needle), "{needle}: {e}");
}

#[test]
fn a_network_rejects_stack_sections_before_validating_their_layers() {
    let ladder = ladder_text(0.0);
    for (section, keys) in [
        ("stack", "voltage = 1.0\n"),
        (
            "stack_mc",
            "voltage = 1.0\ntemperature = 300.0\nseed = 1\nsamples = 1\n",
        ),
    ] {
        let text = format!("{ladder}[{section}]\n{keys}");
        refused(
            &text,
            &format!("[network] cannot be combined with [{section}]"),
        );
    }
}

#[test]
fn bad_inputs_name_the_key_or_section() {
    let l = ladder_text(0.0);
    let swap = |from: &str, to: &str| {
        assert!(l.contains(from), "{from}");
        l.replacen(from, to, 1)
    };
    for v in ["0.0", "-1.0", "inf", "nan"] {
        refused(
            &swap("source_voltage = 3.0", &format!("source_voltage = {v}")),
            "network.source_voltage",
        );
    }
    refused(
        &swap("source_resistance = 200.0", "source_resistance = -1.0"),
        "network.source_resistance",
    );
    refused(&swap("sample = 2", "sample = 3"), "network.sample");
    refused(&swap("sample = 2\n", ""), "network.sample");
    let empty = head(1.0, 1.0, 0.0, 0.0) + "sample = 0\nshunts = []\n";
    refused(&empty, "network.shunts");
    refused(&head(1.0, 1.0, 0.0, 0.0), "[network] needs");
    refused(
        &swap("resistance = 5.0e3", "resistance = 0.0"),
        "network.shunts[0].resistance",
    );
    refused(
        &swap("qpc_alpha = 1.25e20", "qpc_alpha = 0.0"),
        "network.shunts[1].qpc_alpha",
    );
    refused(
        &swap("conductance = 3.0e-5", "conductance = -1.0"),
        "network.shunts[2].conductance",
    );
    refused(
        &swap("law = \"ohmic\"", "law = \"diode\""),
        "network.shunts[0].law",
    );
    refused(
        &swap("law = \"ohmic\"", "law = \"linear\""),
        "network.shunts[0].conductance",
    );
    for f in ["0.0", "1.0", "1.5", "nan"] {
        let t = capacity(0.0, "far", 0.5, 0.0, "")
            .replace("target_fraction = 0.5", &format!("target_fraction = {f}"));
        refused(&t, "network.capacity.target_fraction");
    }
    refused(
        &capacity(0.0, "middle", 0.5, 0.0, ""),
        "network.capacity.position",
    );
    refused(
        &capacity(0.0, "far", 0.5, 0.0, "n_limit = 1000000\n"),
        "network.capacity.n_limit",
    );
    let both = head(1.0, 10.0, 0.0, 0.0)
        + "sample = 0\n[network.capacity]\nposition = \"far\"\ntarget_fraction = 0.5\n"
        + &shunt_table("sample", 0.0)
        + &shunt_table("spot", 1.0e-3);
    refused(&both, "network.sample");

    let c = example("network.toml");
    refused(
        &c.replace(
            "temperature = 398.15",
            "temperature = 398.15\nvoltage = 5.0",
        ),
        "stress.voltage",
    );
    refused(
        &c.replace("\"constant_voltage\"", "\"voltage_ramp\""),
        "constant_voltage",
    );
    refused(
        &c.replace("[integrator]\nseed = 1\nsamples = 16\n", ""),
        "[integrator]",
    );
    refused(&(l.clone() + "[stress]\ntemperature = 300.0\n"), "[stress]");
    refused(&(c.clone() + "[circuit]\n"), "[circuit]");
    refused(&(l.clone() + "[circuit]\n"), "[circuit]");
    refused(
        &(capacity(0.0, "far", 0.5, 0.0, "") + "[integrator]\nseed = 1\nsamples = 1\n"),
        "[integrator]",
    );

    for unknown in [
        swap("sample = 2", "sample = 2\nsampel = 2"),
        swap("law = \"ohmic\"", "law = \"ohmic\"\nohms = 1.0"),
        capacity(0.0, "far", 0.5, 0.0, "limit = 3\n"),
    ] {
        let e = run_text(&unknown).unwrap_err();
        assert!(matches!(e, CliError::Parse(_)), "{e:?}");
    }
}
