//! `stress.mode = "constant_current"` (#921): the CLI against the library on
//! the same problem (`examples/constant_current.toml`), and its refusals.
//! All film and conduction values are the example's illustrative inputs.

use frenkel::conduction::stack::{SeriesCircuit, StackIv};
use frenkel::conduction::{
    Conduction, ConductionLayer, Lowering, PooleFrenkel, TrapAssistedTunnelling,
};
use frenkel::fields::Layer;
use frenkel::integrator::{self, Problem};
use frenkel::kinetics::hydrogen_release::HydrogenRelease;
use frenkel::lattice::{Lattice, NeighbourRule};
use frenkel::parameter::{Parameter, Source};
use frenkel::stress::ConstantCurrent;
use frenkel::testing::assert_identical_across_threads;
use frenkel_cli::run::run_text;
use frenkel_cli::CliError;

mod common;
use common::{column, err, example, param, summary};

const CURRENT: f64 = 1.0e-9;
const V_MAX: f64 = 4.0;
const T: f64 = 300.0;

fn p(v: f64, unit: &'static str) -> Parameter {
    Parameter::assumed(v, unit)
}

fn input() -> String {
    example("constant_current.toml")
}

fn edit(from: &str, to: &str) -> String {
    let text = input();
    assert!(text.contains(from), "{from}");
    text.replacen(from, to, 1)
}

/// The film of the example, built directly on the library.
fn stack() -> StackIv {
    let lattice =
        Lattice::from_parameters(p(1e-9, "m"), p(1.6e-17, "m^2"), p(3.0e-9, "m")).unwrap();
    let film = ConductionLayer::from_ev(
        Layer::new(lattice.thickness().value(), 3.9),
        3.0,
        Source::Assumed,
        0.5,
        Source::Assumed,
    )
    .unwrap();
    let mechanisms: Vec<Box<dyn Conduction>> = vec![
        Box::new(
            PooleFrenkel::new(
                p(2.403264951e-19, "J"),
                p(4.0, "1"),
                p(1.0e20, "1/(V m s)"),
                Lowering::CoulombCentre,
            )
            .unwrap(),
        ),
        Box::new(
            TrapAssistedTunnelling::new(p(1.602176634e-19, "J"), p(1.0e13, "1/s"), lattice.a0())
                .unwrap(),
        ),
    ];
    let circuit = SeriesCircuit::new(p(0.0, "ohm"), p(0.0, "S")).unwrap();
    StackIv::new(vec![film], lattice, mechanisms, T, circuit).unwrap()
}

#[test]
fn each_sample_matches_the_library() {
    let report = run_text(&input()).unwrap();
    let csv = report.samples_csv();
    let s = stack();
    let cc = ConstantCurrent::new(&s, CURRENT, V_MAX, s.lattice().thickness().value(), T);
    let law = HydrogenRelease::new();
    let problem = Problem::new(*s.lattice(), NeighbourRule::Face, &law, &cc).unwrap();
    let results = integrator::run(&problem, 1, 0, 16).unwrap();
    let j = CURRENT / s.lattice().area().value();

    let t_bd = column(&csv, "t_BD");
    let q_bd = column(&csv, "Q_BD");
    let v_bd = column(&csv, "V_BD");
    let mut broken = 0;
    for (i, r) in results.iter().enumerate() {
        let (_, events) = integrator::run_sample_with_events(&problem, 1, r.sample);
        let want = r.t_bd.expect("every sample of the example breaks down");
        broken += 1;
        let t: f64 = t_bd[i].parse().unwrap();
        assert_eq!(t.to_bits(), want.to_bits());
        let q: f64 = q_bd[i].parse().unwrap();
        assert!((q - j * t).abs() <= 1e-12 * q, "{q:e} vs {:e}", j * t);
        let before: Vec<u32> = events[..events.len() - 1].iter().map(|e| e.cell).collect();
        let v: f64 = v_bd[i].parse().unwrap();
        let point = cc.operating_point(&before).unwrap();
        assert_eq!(v.to_bits(), point.v_c.to_bits());
        assert_eq!(column(&csv, "censored")[i], "false");
        assert_eq!(column(&csv, "stress_failure")[i], "");
    }
    let json = summary(&input());
    assert_eq!(json["integrator"]["stress"], "constant_current");
    assert_eq!(json["integrator"]["broken_down"], broken);
    assert_eq!(json["integrator"]["stress_failures"], 0);
    for name in [
        "stress.current",
        "stress.v_max",
        "stress.conduction.barrier_offset",
        "stress.conduction.mechanisms[1].trap_depth",
    ] {
        assert_eq!(param(&json, name)["source"], "user", "{name}");
    }
}

#[test]
fn a_mid_run_stress_failure_is_reported_separately_from_ordinary_censoring() {
    let text = edit("current = 1.0e-9", "current = 1.0e-21")
        .replace("barrier_offset = 3.0", "barrier_offset = 1.0");
    let (csv, json) = assert_identical_across_threads(&[1, 8], || {
        let report = run_text(&text).unwrap();
        (report.samples_csv(), report.summary_json())
    });

    // Ordinary censoring under this open-ended stress records an infinite t_BD.
    // A failed solve stops the sample early and leaves t_BD empty.
    assert_eq!(column(&csv, "censored"), ["true"; 16]);
    assert_eq!(column(&csv, "Q_BD"), [""; 16]);
    assert_eq!(column(&csv, "V_BD"), [""; 16]);
    let defects = column(&csv, "defects");
    let times = column(&csv, "t_BD");
    let mut failed = 0;
    for (sample, reason) in column(&csv, "stress_failure").iter().enumerate() {
        match reason.as_str() {
            "no_operating_point" => {
                assert_eq!(defects[sample], "1", "sample {sample}");
                assert_eq!(times[sample], "", "sample {sample}");
                failed += 1;
            }
            "" => assert_eq!(times[sample], "inf", "sample {sample}"),
            _ => panic!("unexpected stress_failure {reason:?} in sample {sample}"),
        }
    }
    assert_eq!(failed, 6);
    let json: serde_json::Value = serde_json::from_str(&json).unwrap();
    assert_eq!(json["integrator"]["stress_failures"], failed);
    assert_eq!(json["integrator"]["broken_down"], 0);

    let e = err(&format!("{text}\n[mixture]\n"));
    assert!(
        e.contains("[mixture]") && e.contains("stress_failure"),
        "{e}"
    );
}

#[test]
fn a_defect_independent_current_at_the_ceiling_stays_reachable() {
    // Poole–Frenkel ignores defects. The target is exactly the current of
    // the 16 identical columns at 3.9 V, including after reclassification.
    let text = input();
    let (pf, tat) = text
        .split_once("\n[[stress.conduction.mechanisms]]\nkind = \"trap_assisted_tunnelling\"")
        .unwrap();
    let (_, integrator) = tat.split_once("[integrator]").unwrap();
    let target = 2.0348143544751555e-9_f64;
    let at_ceiling = format!("{pf}\n[integrator]{integrator}")
        .replace("v_max = 4.0", "v_max = 3.9")
        .replace("current = 1.0e-9", &format!("current = {target}"));
    let csv = assert_reachable_at_ceiling(&at_ceiling, target);
    for v in column(&csv, "V_BD") {
        assert_eq!(v.parse::<f64>().unwrap(), 3.9);
    }
}

#[test]
fn a_more_conductive_column_keeps_the_ceiling_reachable() {
    // At 0.73 V a middle-layer trap raises one column's current by only
    // a few ulps. The other 35 columns still carry the fresh density.
    let target = 7.806481479051258e-23_f64;
    let at_ceiling = edit("area = 1.6e-17", "area = 3.6e-17")
        .replace("v_max = 4.0", "v_max = 0.73")
        .replace("current = 1.0e-9", &format!("current = {target}"));
    assert_reachable_at_ceiling(&at_ceiling, target);
}

fn assert_reachable_at_ceiling(at_ceiling: &str, target: f64) -> String {
    let (csv, json) = assert_identical_across_threads(&[1, 8], || {
        let report = run_text(at_ceiling).unwrap();
        (report.samples_csv(), report.summary_json())
    });
    let json: serde_json::Value = serde_json::from_str(&json).unwrap();
    assert_eq!(json["integrator"]["broken_down"], 16, "{csv}");
    assert_eq!(json["integrator"]["stress_failures"], 0);
    let above = at_ceiling.replace(&target.to_string(), &target.next_up().to_string());
    let e = err(&above);
    assert!(
        e.contains("stress.current") && e.contains("stress.v_max"),
        "{e}"
    );
    assert!(e.contains("not reached"), "{e}");
    csv
}

#[test]
fn direct_tunnelling_reports_its_window() {
    let text = edit(
        "kind = \"poole_frenkel\"\n\
         trap_depth = 2.403264951e-19     # J (1.5 eV)\n\
         optical_permittivity = 4.0\n\
         mobility_dos = 1.0e20            # 1/(V m s)",
        "kind = \"direct_tunnelling\"\n\
         fermi_energy = 8.01088317e-19\n\
         transverse_mass = 9.1093837e-31\n\
         window_kt = 40.0",
    )
    .replace("samples = 16", "samples = 1")
    // Direct tunnelling alone carries far less than Poole-Frenkel.
    .replace("current = 1.0e-9", "current = 1.0e-18");
    let json = summary(&text);
    let window = &json["integrator"]["mechanism_windows"]["mechanism_0"];
    assert_eq!(window["provenance"], "given");
    assert_eq!(window["window_kt_used"], 40.0);
}

/// A 9 nm film with a single column. The cell size sets the number of
/// layers, so the one-cell run sees only the fresh operating point.
fn tunnelling_film(a0: f64, current: f64, v_max: f64) -> String {
    format!(
        r#"schema_version = 1
[lattice]
a0 = {a0}
area = {area}
thickness = 9e-9
[rate_law]
law = "hydrogen_release"
[stress]
mode = "constant_current"
current = {current}
v_max = {v_max}
temperature = 300.0
[stress.conduction]
eps_r = 3.9
barrier_offset = 1.0
mass_ratio = 0.5
[[stress.conduction.mechanisms]]
kind = "direct_tunnelling"
fermi_energy = 8.01088317e-19
transverse_mass = 9.1093837e-31
window_kt = 20
[integrator]
seed = 1
samples = 1
"#,
        area = a0 * a0,
    )
}

#[test]
fn a_truncated_ceiling_qualifies_the_refusal() {
    let text = tunnelling_film(9e-9, 8.1e-20, 1.0);
    let e = err(&text);
    for key in [
        "stress.current",
        "stress.v_max",
        "stress.conduction.mechanisms[0].window_kt",
        "truncated",
        "lower bound",
    ] {
        assert!(e.contains(key), "missing {key} in {e}");
    }
    let adaptive = run_text(&text.replace("window_kt = 20", "")).unwrap();
    let csv = adaptive.samples_csv();
    let voltage: f64 = column(&csv, "V_BD")[0].parse().unwrap();
    assert!((voltage - 0.9250791).abs() < 1e-6, "{csv}");
    assert!(adaptive
        .summary
        .integrator
        .unwrap()
        .truncated_samples
        .is_none());
    let clear = err(&text
        .replace("window_kt = 20", "window_kt = 120")
        .replace("v_max = 1", "v_max = 0.5"));
    assert!(
        clear.contains("not reached") && !clear.contains("lower bound"),
        "{clear}"
    );
}

#[test]
fn a_truncated_fresh_current_counts_each_sample_once() {
    let text = tunnelling_film(9e-9, 1e-20, 1.0).replace("samples = 1", "samples = 4");
    let json = summary(&text);
    let run = &json["integrator"];
    assert_eq!(run["mechanism_windows"]["mechanism_0"]["truncated"], true);
    assert_eq!(
        run["mechanism_windows"]["mechanism_0"]["window_kt_used"],
        20.0
    );
    assert_eq!(run["truncated_samples"], 4);
    assert_eq!(run["broken_down"], 4);
}

#[test]
fn a_sample_can_use_a_truncated_current_after_a_clear_fresh_window() {
    let text = tunnelling_film(3e-9, 9e-14, 3.0)
        .replace(
            "[integrator]",
            "[[stress.conduction.mechanisms]]\n\
         kind = \"trap_assisted_tunnelling\"\n\
         trap_depth = 1.602176634e-19\n\
         attempt_frequency = 1e15\n\
         [integrator]",
        )
        .replace("samples = 1", "samples = 4");
    let dir = std::env::temp_dir().join(format!("frenkel-constant-current-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    std::fs::write(dir.join("input.toml"), &text).unwrap();
    let out = std::process::Command::new(env!("CARGO_BIN_EXE_frenkel-cli"))
        .current_dir(&dir)
        .args(["run", "input.toml", "--threads", "8"])
        .output()
        .unwrap();
    let stderr = String::from_utf8(out.stderr).unwrap();
    assert!(out.status.success(), "{stderr}");
    let csv = std::fs::read_to_string(dir.join("samples.csv")).unwrap();
    let json: serde_json::Value =
        serde_json::from_slice(&std::fs::read(dir.join("summary.json")).unwrap()).unwrap();
    std::fs::remove_dir_all(dir).unwrap();
    let voltage: f64 = column(&csv, "V_BD")[0].parse().unwrap();
    assert!((voltage - 2.03744).abs() < 1e-5, "{csv}");
    assert_eq!(
        json["integrator"]["mechanism_windows"]["mechanism_0"]["truncated"],
        false
    );
    assert_eq!(json["integrator"]["truncated_samples"], 4);
    assert_eq!(stderr.lines().count(), 1, "{stderr}");
    for word in [
        "warning",
        "truncated",
        "lower bound",
        "stress.conduction.mechanisms[0].window_kt",
    ] {
        assert!(stderr.contains(word), "missing {word} in {stderr}");
    }
}

#[test]
fn refusals_name_the_input_that_the_library_rejected() {
    for (from, to, key) in [
        ("eps_r = 3.9", "eps_r = -1", "stress.conduction.eps_r"),
        (
            "temperature = 300.0",
            "temperature = 0",
            "stress.temperature",
        ),
        (
            "mass_ratio = 0.5",
            "mass_ratio = -1",
            "stress.conduction.mass_ratio",
        ),
        (
            "mobility_dos = 1.0e20",
            "mobility_dos = 0",
            "stress.conduction.mechanisms[0].mobility_dos",
        ),
        (
            "attempt_frequency = 1.0e13",
            "attempt_frequency = -1",
            "stress.conduction.mechanisms[1].attempt_frequency",
        ),
        ("v_max = 4.0", "v_max = 0", "stress.v_max"),
    ] {
        let e = err(&edit(from, to));
        assert!(e.starts_with(key), "{e}");
    }
    let zero = edit("eps_r = 3.9", "eps_r = 0").replace("current = 1.0e-9", "current = 0");
    assert!(err(&zero).starts_with("stress.conduction.eps_r"));
}

#[test]
fn an_unreachable_target_is_refused() {
    let Err(e) = run_text(&edit("v_max = 4.0", "v_max = 0.5")) else {
        panic!("expected a refusal");
    };
    assert!(matches!(e, CliError::Invalid(_)), "{e:?}");
    let e = e.to_string();
    assert!(
        e.contains("stress.v_max") && e.contains("stress.current"),
        "{e}"
    );
}

#[test]
fn keys_and_combinations_are_refused() {
    let with = |line: &str| edit("v_max = 4.0", &format!("v_max = 4.0\n{line}"));
    let e = err(&with("current_density = 1.0"));
    assert!(e.contains("stress.current_density"), "{e}");
    let e = err(&edit("current = 1.0e-9", "# current"));
    assert!(e.contains("`stress.current` is required"), "{e}");
    let e = err(&edit("v_max = 4.0", "# v_max"));
    assert!(e.contains("`stress.v_max` is required"), "{e}");
    let e = err(&edit("current = 1.0e-9", "current = -1.0e-9"));
    assert!(e.contains("stress.current"), "{e}");
    let e = err(&edit("trap_depth = 2.403264951e-19", "# trap_depth"));
    assert!(
        e.contains("stress.conduction.mechanisms[0].trap_depth"),
        "{e}"
    );
    let e = err(&format!("{}table = \"quantiles\"\n", input()));
    assert!(e.contains("integrator.table"), "{e}");
    let e = err(&format!("{}\n[population]\n", input()));
    assert!(e.contains("constant_voltage"), "{e}");
    for section in [
        "[initial_defects]\ncells = [0]",
        "[radiation]\nyield_per_gy = 1.0e20\ndose_gy = [1.0, 1.0, 1.0]",
    ] {
        let e = err(&format!("{}\n{section}\n", input()));
        assert!(
            e.contains("cannot be combined") && e.contains("constant_current"),
            "{e}"
        );
    }
    // The mode's keys belong to it alone.
    let cv = example("integrator.toml");
    let e = err(&cv.replace("voltage = 4.5", "voltage = 4.5\ncurrent = 1.0e-9"));
    assert!(e.contains("`stress.current` does not apply"), "{e}");
}

#[test]
fn output_is_bit_identical_across_threads() {
    let text = input();
    assert_identical_across_threads(&[1, 8], || {
        let report = run_text(&text).unwrap();
        (report.samples_csv(), report.summary_json())
    });
}

#[test]
fn a_mixture_fits_the_times_of_a_constant_current() {
    let json = summary(&format!("{}\n[mixture]\n", input()));
    assert_eq!(json["mixture"]["n"], 16);
}
