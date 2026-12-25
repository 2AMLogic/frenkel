//! The growth input and reports, compared with the underlying DBM ensemble.

use std::fs;

use frenkel::dbm::{
    Budget, Channel, Conductor, DbmOptions, DbmSpec, Floating, StopReason, StopSet,
};
use frenkel::dbm_stats::{contact_statistics, run_ensemble_with, touched, Proportion, Z_95};
use frenkel::numerics::stencil::{Grid, Settings};
use frenkel::parameter::Parameter;
use frenkel_cli::run::{run_text_threads, write_report};
use serde_json::{json, Value};

const EXAMPLE: &str = include_str!("../../../examples/growth.toml");

#[test]
fn growth_example_is_deterministic() {
    let one = run_text_threads(EXAMPLE, Some(1)).unwrap();
    assert!(one.samples_csv().starts_with(
        "sample,stop_reason,steps,first_contact,first_contact_step,path_resistance\n"
    ));
    for threads in [2, 8] {
        let other = run_text_threads(EXAMPLE, Some(threads)).unwrap();
        assert_eq!(one.summary_json(), other.summary_json());
        assert_eq!(one.samples_csv(), other.samples_csv());
        assert_eq!(
            one.grown.as_ref().unwrap().to_csv(),
            other.grown.unwrap().to_csv()
        );
    }
}

// Construct the example independently of the CLI. The order is alphabetical,
// deliberately different from the input file.
const NAMES: [&str; 3] = ["left", "needle", "right"];

fn spec() -> DbmSpec {
    let conductor = |cells, v| Conductor {
        cells,
        voltage: Parameter::assumed(v, "V"),
    };
    DbmSpec {
        grid: Grid::new(9, 7, 1, 1e-9).unwrap(),
        conductors: vec![
            conductor((0..7).map(|y| 9 * y).collect(), 1.0),
            conductor(vec![31], 0.0),
            conductor((0..7).map(|y| 8 + 9 * y).collect(), -1.0),
        ],
        origin: 1,
        eta: Parameter::assumed(2.0, "1"),
        threshold: None,
        max_steps: 20,
        stop_on: StopSet::AllButOrigin,
        solver: Settings::default(),
    }
}

fn check_probability(row: &Value, p: Proportion) {
    let interval = p.wilson(Z_95).unwrap();
    assert_eq!(row["count"], p.successes);
    for (v, expected) in [
        (&row["probability"], p.estimate().unwrap()),
        (&row["interval_95"]["lower"], interval.lower),
        (&row["interval_95"]["upper"], interval.upper),
    ] {
        assert_eq!(v.as_f64().unwrap().to_bits(), expected.to_bits());
    }
}

fn compare(case: &str, input: &str, spec: DbmSpec, options: DbmOptions) {
    let records = run_ensemble_with(&spec, &options, 42, 7, 32).unwrap();
    let text = input.replace("seed = 42", "seed = 42\nfirst_sample = 7");
    let dir = std::env::temp_dir().join(format!("frenkel-growth-{case}-{}", std::process::id()));
    let report = run_text_threads(&text, Some(2)).unwrap();
    write_report(&report, &dir).unwrap();
    let read = |name: &str| fs::read_to_string(dir.join(name)).unwrap();
    let summary: Value = serde_json::from_str(&read("summary.json")).unwrap();
    let samples = read("samples.csv");
    let grown = read("grown.csv");
    fs::remove_dir_all(&dir).unwrap();

    let mut rows = samples.lines().skip(1);
    let mut cells = String::from("sample,step,cell\n");
    let mut counts = json!({
        "contact": 0, "step_limit": 0, "no_candidate": 0, "charge_budget": 0, "energy_budget": 0
    });
    for (index, r) in records.iter().enumerate() {
        let sample = index + 7;
        let reason = match r.stop {
            StopReason::Contact => "contact",
            StopReason::StepLimit => "step_limit",
            StopReason::NoCandidate => "no_candidate",
            StopReason::ChargeBudget => "charge_budget",
            StopReason::EnergyBudget => "energy_budget",
        };
        counts[reason] = (counts[reason].as_u64().unwrap() + 1).into();
        let row: Vec<_> = rows.next().unwrap().split(',').collect();
        assert_eq!(row.len(), 6);
        assert_eq!(row[0], sample.to_string());
        assert_eq!(row[1], reason);
        assert_eq!(row[2], r.steps.to_string());
        let first = r.contacts.first();
        assert_eq!(row[3], first.map_or("", |c| NAMES[c.conductor as usize]));
        assert_eq!(
            row[4],
            first.map(|c| c.step.to_string()).unwrap_or_default()
        );
        match r.path_resistance.first() {
            Some((_, ohms)) => assert_eq!(row[5].parse::<f64>().unwrap().to_bits(), ohms.to_bits()),
            None => assert!(row[5].is_empty()),
        }
        if index < 3 {
            for (i, cell) in r.grown.iter().enumerate() {
                cells.push_str(&format!("{sample},{},{cell}\n", i + 1));
            }
        }
    }
    assert!(rows.next().is_none());
    assert_eq!(grown, cells);
    let s = &summary["growth"];
    assert_eq!(s["stop_reasons"], counts);
    let stats = contact_statistics(&records).unwrap();
    let outcomes = s["outcomes"].as_array().unwrap();
    assert_eq!(outcomes.len(), stats.outcomes.len());
    for (row, o) in outcomes.iter().zip(stats.outcomes) {
        let names: Vec<_> = o.conductors.iter().map(|&i| NAMES[i as usize]).collect();
        assert_eq!(row["conductors"], json!(names));
        check_probability(row, o.proportion);
    }
    for i in [0, 2] {
        check_probability(&s["touched"][NAMES[i]], touched(&records, i as u32));
    }
    let mut steps: Vec<_> = records.iter().map(|r| f64::from(r.steps)).collect();
    steps.sort_by(f64::total_cmp);
    for (name, p) in [("p05", 0.05), ("p50", 0.5), ("p95", 0.95)] {
        assert_eq!(
            s["step_quantiles"][name].as_f64(),
            frenkel::compliance::quantile(&steps, p)
        );
    }
}

fn with_keys(keys: &str) -> String {
    EXAMPLE.replace("[growth]", &format!("[growth]\n{keys}"))
}

const FINITE: &str = "channel = { conductivity = 3.0, dielectric_conductivity = 0.01 }";

#[test]
fn three_conductors_match_the_library() {
    compare("default", EXAMPLE, spec(), DbmOptions::default());
    compare(
        "finite",
        &with_keys(FINITE),
        spec(),
        DbmOptions {
            channel: Channel::Finite {
                channel: Parameter::assumed(3.0, "S/m"),
                dielectric: Parameter::assumed(0.01, "S/m"),
            },
            ..DbmOptions::default()
        },
    );
    compare(
        "threshold",
        &with_keys("threshold = 1e12"),
        DbmSpec {
            threshold: Some(Parameter::assumed(1e12, "V/m")),
            ..spec()
        },
        DbmOptions::default(),
    );
    let permittivity = Some(Parameter::assumed(2e-11, "F/m"));
    compare(
        "charge",
        &with_keys("permittivity = 2e-11\ncharge_budget = 1e-24"),
        spec(),
        DbmOptions {
            permittivity,
            budget: Budget {
                charge: Some(Parameter::assumed(1e-24, "C")),
                energy: None,
            },
            ..DbmOptions::default()
        },
    );
    compare(
        "energy",
        &with_keys("permittivity = 2e-11\nenergy_budget = 1e-24"),
        spec(),
        DbmOptions {
            permittivity,
            budget: Budget {
                charge: None,
                energy: Some(Parameter::assumed(1e-24, "J")),
            },
            ..DbmOptions::default()
        },
    );
    let input = with_keys("permittivity = 2e-11").replace("voltage = -1.0", "charge = 1e-21");
    compare(
        "floating",
        &input,
        spec(),
        DbmOptions {
            permittivity,
            floating: Some(Floating {
                conductor: 2,
                charge: Parameter::assumed(1e-21, "C"),
            }),
            ..DbmOptions::default()
        },
    );
    compare(
        "continue",
        &with_keys("stop_on = []"),
        DbmSpec {
            stop_on: StopSet::Only(vec![]),
            ..spec()
        },
        DbmOptions::default(),
    );
}

fn refused(text: &str, keys: &[&str]) {
    let error = run_text_threads(text, Some(1)).unwrap_err().to_string();
    for key in keys {
        assert!(error.contains(key), "missing {key} in {error}");
    }
}

#[test]
fn refusals_name_the_input() {
    for (keys, expected) in [
        ("threshold = -1", "growth.threshold"),
        ("stop_on = ['needle']", "growth.stop_on"),
        ("stop_on = ['absent']", "absent"),
        ("charge_budget = 1", "growth.permittivity"),
        ("energy_budget = 0", "growth.energy_budget"),
        ("permittivity = -1", "growth.permittivity"),
        ("tolerance = 0", "growth.tolerance"),
        ("first_sample = 4294967295", "growth.first_sample"),
        ("typo = 0", "typo"),
    ] {
        refused(&with_keys(keys), &[expected]);
    }
    for (from, to, expected) in [
        ("[4, 3, 0]", "[5, 3, 0]", "growth.conductors.needle"),
        ("[9, 7, 1]", "[10, 7, 1]", "growth.conductors.right"),
        (
            "voltage = -1.0",
            "voltage = nan",
            "growth.conductors.right.voltage",
        ),
        (
            "voltage = -1.0",
            "charge = 0\nvoltage = 2",
            "growth.conductors.right",
        ),
        ("voltage = -1.0", "unknown = 1", "unknown"),
        ("voltage = 0.0", "charge = 0", "growth.conductors.needle"),
        ("origin = \"needle\"", "origin = 'absent'", "growth.origin"),
        ("conductors.right", "conductors.'a.b'", "a.b"),
        ("eta = 2.0", "eta = -1", "growth.eta"),
        ("max_steps = 20", "max_steps = 0", "growth.max_steps"),
        ("samples = 32", "samples = 0", "growth.samples"),
        ("save_paths = 3", "save_paths = 17", "growth.save_paths"),
        ("samples = 32", "samples = 2", "growth.save_paths"),
        ("h = 1e-9", "h = 0", "growth.h"),
    ] {
        refused(&EXAMPLE.replace(from, to), &[expected]);
    }
    refused(
        &EXAMPLE.replace("[8, 0, 0]", "[4, 0, 0]"),
        &["growth.conductors.needle", "growth.conductors.right"],
    );
    refused(
        &with_keys(&FINITE.replace("0.01", "0.0")),
        &["growth.channel.dielectric_conductivity"],
    );
    refused(
        &with_keys(&FINITE.replace("3.0", "-1")),
        &["growth.channel.conductivity"],
    );
    refused(
        &with_keys(&FINITE.replace("0.01", "1e-320")),
        &["growth.channel.dielectric_conductivity", "ratio"],
    );
    refused(
        &with_keys(&FINITE.replace("0.01", "1, typo = 0")),
        &["typo"],
    );
    let floating = EXAMPLE.replace("voltage = -1.0", "charge = 1e-20");
    refused(
        &floating.replace("voltage = 1.0", "charge = 0"),
        &[
            "growth.conductors.left.charge",
            "growth.conductors.right.charge",
        ],
    );
    refused(
        &floating,
        &["growth.conductors.right.charge", "growth.permittivity"],
    );
    refused(
        &with_keys(FINITE).replace("voltage = -1.0", "charge = 0"),
        &["growth.channel", "growth.conductors.right"],
    );
    for key in ["permittivity", "energy_budget", "charge_budget"] {
        refused(
            &with_keys(&format!("{FINITE}\n{key} = 1")),
            &["growth.channel", key],
        );
    }
    refused(
        &with_keys(&FINITE.replace("3.0", "1e6")),
        &["growth.channel.conductivity", "ceiling"],
    );
    refused(
        &with_keys(&format!("{FINITE}\ntolerance = 1e-6")),
        &["growth.channel.conductivity", "growth.tolerance"],
    );
}

#[test]
fn parse_rejects_large_and_overflowing_grids_before_running() {
    for nx in ["262145", "9223372036854775807"] {
        let text = EXAMPLE.replace("nx = 9", &format!("nx = {nx}"));
        let msg = frenkel_cli::input::Input::parse(&text)
            .unwrap_err()
            .to_string();
        assert!(msg.contains("growth.nx") && msg.contains("262144"), "{msg}");
    }
}

#[test]
fn simultaneous_contacts_at_step_zero_use_the_first_name_and_resistance() {
    let text = with_keys(&format!("{FINITE}\nstop_on = ['right']"))
        .replace("[1, 7, 1]", "[4, 7, 1]")
        .replace("[8, 0, 0]", "[5, 0, 0]");
    let report = run_text_threads(&text, Some(2)).unwrap();
    let summary = report.summary.growth.as_ref().unwrap();
    assert_eq!(summary.outcomes.len(), 1);
    assert_eq!(summary.outcomes[0].conductors, ["left", "right"]);
    assert_eq!(summary.outcomes[0].estimate.count, 32);
    assert_eq!(
        report.samples_csv().lines().nth(1),
        Some("0,contact,0,left,0,0e0")
    );
    assert_eq!(report.grown.unwrap().to_csv(), "sample,step,cell\n");
}

#[test]
fn growth_respects_the_single_sample_table_rule() {
    let combine = |base: &str| format!("{EXAMPLE}\n{}", base.replace("schema_version = 1", ""));
    let integrator = include_str!("../../../examples/integrator.toml");
    for (base, key) in [
        (integrator, "[integrator]"),
        (
            include_str!("../../../examples/percolation.toml"),
            "[percolation]",
        ),
        (
            include_str!("../../../examples/stack_mc.toml"),
            "[stack_mc]",
        ),
        (
            include_str!("../../../examples/weibull.toml"),
            "weibull.samples",
        ),
    ] {
        refused(&combine(base), &["[growth]", key, "samples.csv"]);
    }
    let combined = combine(&format!("{integrator}\ntable = 'quantiles'\n"));
    let report = run_text_threads(&combined, Some(1)).unwrap();
    assert!(report.summary.integrator.unwrap().t_bd_quantiles.is_some());
    assert_eq!(
        report.samples.to_csv(),
        run_text_threads(EXAMPLE, Some(1)).unwrap().samples_csv()
    );
}

#[test]
fn growth_preserves_values_units_and_uncertainty() {
    let input = EXAMPLE.replace(
        "voltage = -1.0",
        "voltage = {value = -1.0, uncertainty = 0.01}",
    );
    let report = run_text_threads(&input, Some(1)).unwrap();
    let p = report
        .summary
        .parameters
        .iter()
        .find(|p| p.name == "growth.conductors.right.voltage")
        .unwrap();
    assert_eq!(p.source, frenkel_cli::output::Origin::User);
    assert_eq!(p.value, -1.0);
    assert_eq!(p.unit, "V");
    assert_eq!(p.uncertainty, Some(0.01));
}
