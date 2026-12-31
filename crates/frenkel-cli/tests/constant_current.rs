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
