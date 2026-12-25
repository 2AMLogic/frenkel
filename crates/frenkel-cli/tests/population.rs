//! Population runs through the schema, the library and the two output files.

use frenkel::kinetics::one_over_e::OneOverE;
use frenkel::lattice::{Lattice, NeighbourRule};
use frenkel::parameter::Parameter;
use frenkel::population::{Population, PopulationSpec, SampleDraw};
use frenkel::stack::{StackLayer, StackPopulation};
use frenkel::stress::ConstantVoltage;
use frenkel::testing::{assert_identical_across_threads, DEFAULT_THREAD_COUNTS};
use frenkel_cli::input::Input;
use frenkel_cli::run::run_text;
use serde_json::Value;

const FILM: &str = include_str!("../../../examples/integrator.toml");
const STACK: &str = include_str!("../../../examples/stack_mc.toml");
const EXAMPLE: &str = include_str!("../../../examples/population.toml");
const SPEC: PopulationSpec = PopulationSpec {
    thickness_spread: 0.04,
    area_spread: 0.10,
    edge_spread: 0.05,
    roughness: 0.02,
    extrinsic_fraction: 0.2,
    extrinsic_thinning: 0.15,
};

fn stack_input() -> String {
    let (_, keys) = EXAMPLE.split_once("[population]").unwrap();
    // Stop some samples before the last report, and start at a nonzero index.
    format!(
        "{}\nfirst_sample = 11\n[population]{keys}",
        STACK
            .replace("1.0e6", "300.0")
            .replace("6.4e-17, thickness = 3.0e-9", "2.5e-17, thickness = 3.0e-9")
    )
}

fn lattice(area: f64, thickness: f64) -> Lattice {
    Lattice::from_parameters(
        Parameter::assumed(1e-9, "m"),
        Parameter::assumed(area, "m^2"),
        Parameter::assumed(thickness, "m"),
    )
    .unwrap()
}

fn outputs(text: &str) -> (Value, String) {
    let (json, csv) = assert_identical_across_threads(&DEFAULT_THREAD_COUNTS, || {
        let report = run_text(text).unwrap();
        (report.summary_json(), report.samples_csv())
    });
    (serde_json::from_str(&json).unwrap(), csv)
}

fn check_draw(row: &[&str], draw: SampleDraw) {
    assert_eq!(row[0].parse::<u32>().unwrap(), draw.sample);
    for (cell, expected) in
        row[6..9]
            .iter()
            .zip([draw.thickness_ratio, draw.area_ratio, draw.edge_enhancement])
    {
        assert_eq!(cell.parse::<f64>().unwrap().to_bits(), expected.to_bits());
    }
    assert_eq!(row[9].parse::<bool>().unwrap(), draw.extrinsic);
}

#[test]
fn film_matches_the_library_including_realised_volume_and_charge() {
    let (json, csv) = outputs(EXAMPLE);
    assert!(json["integrator"].get("path").is_none());
    let parameters = json["parameters"].as_array().unwrap();
    for (name, parameter) in SPEC.parameters() {
        let key = format!("population.{name}");
        let entry = parameters.iter().find(|p| p["name"] == key).unwrap();
        assert_eq!(entry["source"], "assumed");
        assert_eq!(entry["value"], parameter.value());
    }
    let law = OneOverE::new(1e-3, 5e8, 3e9);
    let drive = ConstantVoltage::new(1.5, 3e-9, 398.15)
        .with_current_density(100.0)
        .fixed_drive();
    let nominal = lattice(6.4e-17, 3e-9);
    let samples = Population::new(
        SPEC,
        nominal,
        NeighbourRule::Face,
        &law,
        drive,
        f64::INFINITY,
    )
    .unwrap()
    .run(1, 0, 64)
    .unwrap();
    let mut rows = csv.lines();
    assert_eq!(rows.next().unwrap(), "sample,defects,N_BD,t_BD,Q_BD,censored,thickness_ratio,area_ratio,edge_enhancement,extrinsic");
    assert_eq!(rows.clone().count(), samples.len());
    assert!(samples.iter().any(|s| s.draw.area_ratio != 1.0));
    for (line, sample) in rows.zip(samples) {
        let row: Vec<_> = line.split(',').collect();
        check_draw(&row, sample.draw);
        let r = sample.result;
        let n = sample.draw.lateral_cells.unwrap();
        let volume = Lattice::from_cells(n, n, nominal.layers(), nominal.a0())
            .unwrap()
            .volume();
        assert_eq!(row[1].parse::<u32>().unwrap(), r.defects);
        for (cell, expected) in row[2..5].iter().zip([
            f64::from(r.defects) / volume,
            r.t_bd.unwrap(),
            r.q_bd.unwrap(),
        ]) {
            assert_eq!(cell.parse::<f64>().unwrap().to_bits(), expected.to_bits());
        }
        assert_eq!(row[5], "false");
    }
    check_fractions(&json, &csv);
}

#[test]
fn stack_matches_the_library_including_censoring() {
    let (json, csv) = outputs(&stack_input());
    assert!(json["stack_mc"].get("paths").is_none());
    let layers = [
        StackLayer {
            lattice: lattice(6.4e-17, 2e-9),
            eps_r: 5.0,
        },
        StackLayer {
            lattice: lattice(2.5e-17, 3e-9),
            eps_r: 3.9,
        },
    ];
    let law = OneOverE::new(1e-3, 5e8, 3e9);
    let samples = StackPopulation::new(
        SPEC,
        &layers,
        NeighbourRule::Face,
        &[&law, &law],
        2.0,
        398.15,
        300.0,
    )
    .unwrap()
    .run(1, 11, 64)
    .unwrap();
    let mut rows = csv.lines();
    assert_eq!(rows.next().unwrap(), "sample,layer,t_BD,censored,defects_0,defects_1,thickness_ratio,area_ratio,edge_enhancement,extrinsic");
    assert_eq!(rows.clone().count(), samples.len());
    assert!(samples.iter().any(|s| s.stack.t_bd.is_none()));
    assert!(samples.iter().any(|s| s.stack.t_bd.is_some()));
    assert!(samples
        .iter()
        .any(|s| s.draw.area_ratio != s.realised[1].area_ratio));
    for (line, sample) in rows.zip(samples) {
        let row: Vec<_> = line.split(',').collect();
        check_draw(&row, sample.draw);
        let r = sample.stack;
        assert_eq!(row[1], r.layer.map(|i| i.to_string()).unwrap_or_default());
        assert_eq!(
            row[2].parse::<f64>().unwrap().to_bits(),
            r.t_bd.unwrap_or(300.0).to_bits()
        );
        assert_eq!(row[3].parse::<bool>().unwrap(), r.t_bd.is_none());
        for (cell, layer) in row[4..6].iter().zip(r.layer_results) {
            assert_eq!(cell.parse::<u32>().unwrap(), layer.defects);
        }
    }
    check_fractions(&json, &csv);
}

// Recompute solely from the CSV. A censored stack row has t_BD = 300 s,
// inside the report window, but must never enter a numerator.
fn check_fractions(json: &Value, csv: &str) {
    let mut lines = csv.lines();
    let header: Vec<_> = lines.next().unwrap().split(',').collect();
    let col = |key: &str| header.iter().position(|h| *h == key).unwrap();
    let rows: Vec<Vec<_>> = lines.map(|line| line.split(',').collect()).collect();
    let pop = &json["population"];
    let fractions = pop["failure_fractions"].as_array().unwrap();
    assert_eq!(fractions.len(), 4);
    for (name, flag) in [
        ("intrinsic", Some("false")),
        ("extrinsic", Some("true")),
        ("combined", None),
    ] {
        let group: Vec<_> = rows
            .iter()
            .filter(|r| flag.is_none_or(|f| r[col("extrinsic")] == f))
            .collect();
        assert!(!group.is_empty());
        if flag.is_some() {
            assert_eq!(pop[format!("{name}_count")], group.len());
        }
        for (point, time) in fractions.iter().zip([50.0, 100.0, 200.0, 400.0]) {
            assert_eq!(point["time"], time);
            let failed = group
                .iter()
                .filter(|r| {
                    r[col("censored")] == "false" && r[col("t_BD")].parse::<f64>().unwrap() <= time
                })
                .count();
            assert_eq!(point[name], failed as f64 / group.len() as f64);
        }
    }
}

#[test]
fn uniform_population_preserves_every_existing_column() {
    for input in [FILM, STACK] {
        let plain = run_text(input).unwrap();
        let uniform = run_text(&format!("{input}\n[population]\n")).unwrap();
        let n = plain.samples.columns.len();
        assert_eq!(uniform.samples.columns.len(), n + 4);
        let csv = uniform.samples_csv();
        let original = plain.samples_csv();
        assert_eq!(csv.lines().count(), original.lines().count());
        for (line, prefix) in csv.lines().zip(original.lines()) {
            assert!(line.strip_prefix(prefix).unwrap().starts_with(','));
        }
        let json: serde_json::Value = serde_json::from_str(&uniform.summary_json()).unwrap();
        assert_eq!(json["population"]["intrinsic_count"], 64);
        assert_eq!(json["population"]["extrinsic_count"], 0);
        assert_eq!(
            json["population"]["failure_fractions"],
            serde_json::json!([])
        );
    }
}

#[test]
fn absent_mode_has_no_failure_fraction() {
    for (fraction, present, absent) in
        [(0, "intrinsic", "extrinsic"), (1, "extrinsic", "intrinsic")]
    {
        let input =
            format!("{FILM}\n[population]\nextrinsic_fraction = {fraction}\nreport_times = [0]");
        let json: Value = serde_json::from_str(&run_text(&input).unwrap().summary_json()).unwrap();
        let point = &json["population"]["failure_fractions"][0];
        assert_eq!(point[present], 0.0);
        assert_eq!(point["combined"], 0.0);
        assert!(point.get(absent).is_none());
    }
}

#[test]
fn supplied_uncertainty_is_preserved_on_an_assumed_spread() {
    let input =
        format!("{FILM}\n[population]\narea_spread = {{ value = 0.03, uncertainty = 0.01 }}");
    let report = run_text(&input).unwrap();
    let spread = report
        .summary
        .parameters
        .iter()
        .find(|p| p.name == "population.area_spread")
        .unwrap();
    assert_eq!(spread.source, frenkel_cli::output::Origin::Assumed);
    assert_eq!(spread.uncertainty, Some(0.01));
}

#[test]
fn refuses_unsupported_combinations_by_key() {
    let ramp = FILM
        .replace("mode = \"constant_voltage\"", "mode = \"voltage_ramp\"")
        .replace("voltage = 4.5", "v0 = 1.0\nramp_rate = 1.0");
    for (base, key) in [
        (include_str!("../../../examples/pulsed.toml"), "stress.mode"),
        (
            include_str!("../../../examples/schedule.toml"),
            "stress.mode",
        ),
        (
            include_str!("../../../examples/closed_loop.toml"),
            "stress.mode",
        ),
        (&ramp, "stress.mode"),
        (
            &format!("{FILM}\n[initial_defects]\ncells = [1]"),
            "initial_defects",
        ),
        (
            &format!("{FILM}\n[radiation]\ndose_gy = [1, 1, 1]\nyield_per_gy = 1"),
            "radiation",
        ),
        (
            &format!("{FILM}\ntable = \"quantiles\""),
            "integrator.table",
        ),
        (
            include_str!("../../../examples/stack_mc_polarity.toml"),
            "stack_mc.conduction",
        ),
        (
            &format!("{STACK}\ngeometry = \"coaxial_cylindrical\"\nr_inner = 1e-8"),
            "stack_mc.geometry",
        ),
        (
            include_str!("../../../examples/percolation.toml"),
            "integrator",
        ),
    ] {
        Input::parse(base).unwrap();
        let error = Input::parse(&format!("{base}\n[population]"))
            .unwrap_err()
            .to_string();
        assert!(
            error.contains("population") && error.contains(key),
            "{error}"
        );
    }
}

#[test]
fn refused_values_name_the_input() {
    for (key, value) in [
        ("thickness_spread", "0.12"),
        ("area_spread", "0.12"),
        ("roughness", "0.12"),
        ("extrinsic_thinning", "1"),
        ("extrinsic_fraction", "-0.01"),
        ("edge_spread", "nan"),
        ("report_times", "[0.0, -1]"),
        ("report_times", "[inf]"),
    ] {
        let error = Input::parse(&format!("{FILM}\n[population]\n{key} = {value}")).unwrap_err();
        assert!(
            error.to_string().contains(&format!("population.{key}")),
            "{error}"
        );
    }
    let zero = FILM.replace("voltage = 4.5", "voltage = 0.0");
    let error = run_text(&format!("{zero}\n[population]\nextrinsic_thinning = 0.1")).unwrap_err();
    assert!(error.to_string().contains("stress.voltage"), "{error}");
}
