//! The square-root-E and impact-damage laws through the input file (#863):
//! the schema refusals, the three sections that read `rate_law` against the
//! library calls, and the range warnings of `[gap]`. Geometry, law constants
//! and voltages are illustrative and `assumed` (`docs/data-provenance.md`,
//! "CLI square-root-E example").

use frenkel::gap::{self, Gap, GapGeometry};
use frenkel::integrator::{self, Problem};
use frenkel::kinetics::impact_damage::{ImpactDamage, LLOYD2006};
use frenkel::kinetics::sqrt_e::{IonFlux, SqrtE, CHEN2006};
use frenkel::kinetics::GenerationRate;
use frenkel::lattice::{Lattice, NeighbourRule};
use frenkel::parameter::Parameter;
use frenkel::stack::{self, Stack, StackLayer};
use frenkel::stress::ConstantVoltage;
use frenkel::testing::{assert_identical_across_threads, DEFAULT_THREAD_COUNTS};
use frenkel_cli::run::run_text;
use serde_json::Value;

const SQRT_E: &str = "law = \"sqrt_e\"\nlambda_ref = 1.0e-3\nE_ref = 5.0e8\nT_ref = 423.15\n\
                      Ea0 = 3.81318e-19\ng = 1.3173e-23\n";
const SQRT_E_PF: &str = "law = \"sqrt_e\"\nion_flux = \"poole_frenkel\"\nlambda_ref = 1.0e-3\n\
                         E_ref = 5.0e8\nT_ref = 423.15\nEa0 = 3.81318e-19\ng = 1.3173e-23\n";
const IMPACT: &str = "law = \"impact_damage\"\nlambda_ref = 1.0e-3\nE_ref = 5.0e8\n\
                      gamma = 1.0e-3\na = 3.0e9\n";
const ONE_OVER_E: &str = "law = \"one_over_e\"\nlambda_ref = 1.0e-3\nE_ref = 5.0e8\nG = 3.0e9\n";

fn sqrt_e(flux: IonFlux) -> SqrtE {
    SqrtE::new(
        Parameter::assumed(1.0e-3, "1/s"),
        Parameter::assumed(5.0e8, "V/m"),
        Parameter::assumed(423.15, "K"),
        Parameter::assumed(3.81318e-19, "J"),
        Parameter::assumed(1.3173e-23, "J (m/V)^(1/2)"),
    )
    .unwrap()
    .with_ion_flux(flux)
}

fn impact() -> ImpactDamage {
    ImpactDamage::new(
        Parameter::assumed(1.0e-3, "1/s"),
        Parameter::assumed(5.0e8, "V/m"),
        Parameter::assumed(1.0e-3, "(m/V)^(1/2)"),
        Parameter::assumed(3.0e9, "V/m"),
    )
    .unwrap()
}

/// Every law form of the issue: its input table and the library law.
fn laws() -> Vec<(&'static str, Box<dyn GenerationRate>)> {
    vec![
        (SQRT_E, Box::new(sqrt_e(IonFlux::Schottky))),
        (SQRT_E_PF, Box::new(sqrt_e(IonFlux::PooleFrenkel))),
        (IMPACT, Box::new(impact())),
    ]
}

fn gap_text(law: &str, spread: f64, voltage: f64, temperature: f64) -> String {
    format!(
        "schema_version = 1\n[rate_law]\n{law}[gap]\ngeometry = \"lateral\"\n\
         spacing = 4.0e-9\nspread = {spread:e}\ntile_cells = 4\nlength = 1.2e-8\n\
         thickness = 4.0e-9\nvoltage = {voltage:?}\ntemperature = {temperature:?}\n\
         end_time = 1.0e30\nseed = 1\nsamples = 32\n"
    )
}

fn integrator_text(law: &str) -> String {
    format!(
        "schema_version = 1\n[lattice]\narea = 1.6e-17\nthickness = 4.0e-9\n[rate_law]\n{law}\
         [stress]\nmode = \"constant_voltage\"\nvoltage = 1.8\ntemperature = 423.15\n\
         [integrator]\nseed = 3\nsamples = 16\n"
    )
}

fn stack_text(top: &str, second: Option<&str>) -> String {
    let own = second.map_or_else(String::new, |law| {
        format!("[stack_mc.layers.rate_law]\n{law}")
    });
    format!(
        "schema_version = 1\n[rate_law]\n{top}[stack_mc]\nvoltage = 2.0\n\
         temperature = 423.15\nseed = 1\nsamples = 16\n\
         [[stack_mc.layers]]\narea = 1.6e-17\nthickness = 2.0e-9\neps_r = 5.0\n\
         [[stack_mc.layers]]\narea = 1.6e-17\nthickness = 3.0e-9\neps_r = 3.9\n{own}"
    )
}

fn summary(text: &str) -> Value {
    serde_json::from_str(&run_text(text).unwrap().summary_json()).unwrap()
}

fn err(text: &str) -> String {
    match run_text(text) {
        Ok(_) => panic!("expected an error"),
        Err(e) => e.to_string(),
    }
}

fn column(csv: &str, name: &str) -> Vec<String> {
    let mut lines = csv.lines();
    let col = lines
        .next()
        .unwrap()
        .split(',')
        .position(|h| h == name)
        .unwrap_or_else(|| panic!("no column {name}"));
    lines
        .map(|l| l.split(',').nth(col).unwrap().to_owned())
        .collect()
}

fn bits(csv: &str) -> Vec<u64> {
    column(csv, "t_BD")
        .iter()
        .map(|c| c.parse::<f64>().unwrap().to_bits())
        .collect()
}

fn param<'a>(json: &'a Value, name: &str) -> &'a Value {
    json["parameters"]
        .as_array()
        .unwrap()
        .iter()
        .find(|p| p["name"] == name)
        .unwrap_or_else(|| panic!("no parameter {name}"))
}

/// The gap warnings of `law` at `spread`, `voltage` (4 nm mean spacing) and
/// `temperature`.
fn warnings(law: &str, spread: f64, voltage: f64, temperature: f64) -> Vec<String> {
    summary(&gap_text(law, spread, voltage, temperature))["gap"]["out_of_range"]
        .as_array()
        .unwrap()
        .iter()
        .map(|v| v.as_str().unwrap().to_owned())
        .collect()
}

#[test]
fn every_missing_foreign_and_refused_key_is_named() {
    let base = |law: &str| gap_text(law, 0.0, 1.6, 423.15);
    for (law, keys) in [
        (SQRT_E, &["lambda_ref", "E_ref", "T_ref", "Ea0", "g"][..]),
        (IMPACT, &["lambda_ref", "E_ref", "gamma", "a"][..]),
    ] {
        for key in keys {
            let line = law
                .lines()
                .find(|l| l.starts_with(&format!("{key} =")))
                .unwrap();
            // Missing.
            let e = err(&base(&law.replace(&format!("{line}\n"), "")));
            assert!(
                e.contains(&format!("`rate_law.{key}` is required")),
                "{key}: {e}"
            );
            // Refused by the library (a negative value), and non-finite.
            for bad in ["-1.0", "nan"] {
                let e = err(&base(&law.replace(line, &format!("{key} = {bad}"))));
                assert!(e.contains(&format!("rate_law.{key}")), "{key} {bad}: {e}");
            }
        }
    }
    // Keys of another law.
    for (law, foreign) in [
        (SQRT_E, "G"),
        (SQRT_E, "gamma"),
        (SQRT_E, "a"),
        (IMPACT, "g"),
        (IMPACT, "Ea0"),
        (IMPACT, "T_ref"),
        (ONE_OVER_E, "g"),
        (ONE_OVER_E, "gamma"),
    ] {
        let e = err(&base(&format!("{law}{foreign} = 1.0\n")));
        assert!(
            e.contains(&format!("`rate_law.{foreign}` does not apply")),
            "{foreign}: {e}"
        );
    }
    // The flux selector.
    for law in [IMPACT, ONE_OVER_E] {
        let e = err(&base(&format!("{law}ion_flux = \"schottky\"\n")));
        assert!(e.contains("`rate_law.ion_flux` does not apply"), "{e}");
    }
    let e = err(&base(&SQRT_E_PF.replace("poole_frenkel", "hopping")));
    assert!(
        e.contains("rate_law.ion_flux") && e.contains("schottky, poole_frenkel"),
        "{e}"
    );
    // A layer's own table has the same checks under its own path.
    let e = err(&stack_text(
        ONE_OVER_E,
        Some(&format!("{IMPACT}ion_flux = \"schottky\"\n")),
    ));
    assert!(
        e.contains("`stack_mc.layers[1].rate_law.ion_flux` does not apply"),
        "{e}"
    );
}

#[test]
fn gap_samples_are_the_library_on_every_thread_count() {
    let geometry = GapGeometry::lateral(1.0e-9, 4.0e-9, 1.2e-8, 4.0e-9, 4, 5.0e-10).unwrap();
    let mut all = Vec::new();
    for (table, law) in laws() {
        let text = gap_text(table, 5.0e-10, 1.6, 423.15);
        let (_, csv) = assert_identical_across_threads(&DEFAULT_THREAD_COUNTS, || {
            let r = run_text(&text).unwrap();
            (r.summary_json(), r.samples_csv())
        });
        let g = Gap::new(
            geometry,
            NeighbourRule::Face,
            law.as_ref(),
            1.6,
            423.15,
            1.0e30,
        )
        .unwrap();
        let lib = gap::run(&g, 1, 0, 32).unwrap();
        let want: Vec<u64> = lib
            .iter()
            .map(|s| s.t_bd.unwrap_or(1.0e30).to_bits())
            .collect();
        assert_eq!(bits(&csv), want, "{table}");
        all.push(want);
    }
    // The flux form changes the samples.
    assert_ne!(all[0], all[1]);
}

#[test]
fn gap_reports_parameters_flux_and_calibration() {
    let json = summary(&gap_text(SQRT_E, 0.0, 1.6, 423.15));
    assert_eq!(json["gap"]["ion_flux"], "schottky");
    assert_eq!(json["gap"]["time_calibrated"], false);
    for (key, unit) in [("Ea0", "J"), ("g", "J (m/V)^(1/2)"), ("T_ref", "K")] {
        let p = param(&json, &format!("rate_law.{key}"));
        assert_eq!(p["source"], "user");
        assert_eq!(p["unit"], unit);
    }
    let json = summary(&gap_text(SQRT_E_PF, 0.0, 1.6, 423.15));
    assert_eq!(json["gap"]["ion_flux"], "poole_frenkel");
    let json = summary(&gap_text(IMPACT, 0.0, 1.6, 423.15));
    assert!(json["gap"].get("ion_flux").is_none());
    assert_eq!(json["gap"]["time_calibrated"], false);
    for (key, unit) in [("gamma", "(m/V)^(1/2)"), ("a", "V/m")] {
        let p = param(&json, &format!("rate_law.{key}"));
        assert_eq!(p["source"], "user");
        assert_eq!(p["unit"], unit);
    }
}

#[test]
fn a_gap_in_range_reports_no_warning() {
    for law in [SQRT_E, SQRT_E_PF, IMPACT] {
        assert!(warnings(law, 0.0, 1.6, 423.15).is_empty(), "{law}");
    }
    // Fields equal to the paper's limits, up to the rounding of V / (n a0).
    assert!(warnings(IMPACT, 0.0, 0.8, 423.15).is_empty());
    assert!(warnings(IMPACT, 0.0, 2.0, 423.15).is_empty());
    assert!(warnings(SQRT_E, 0.0, 0.9, 348.15).is_empty());
    assert!(warnings(SQRT_E, 0.0, 2.2, 568.15).is_empty());
}

#[test]
fn a_drive_outside_the_paper_data_is_reported_with_its_source() {
    // Field above (6e8 V/m) and below (1.5e8 V/m).
    for voltage in [2.4, 0.6] {
        for (law, source) in [(SQRT_E, CHEN2006), (IMPACT, LLOYD2006)] {
            let w = warnings(law, 0.0, voltage, 423.15);
            assert_eq!(w.len(), 1, "{w:?}");
            assert!(w[0].contains("field") && w[0].contains(source), "{w:?}");
        }
    }
    // Temperature, for the square-root law only: impact damage reads none.
    let w = warnings(SQRT_E, 0.0, 1.6, 300.0);
    assert_eq!(w.len(), 1, "{w:?}");
    assert!(
        w[0].contains("temperature") && w[0].contains(CHEN2006),
        "{w:?}"
    );
    assert!(warnings(IMPACT, 0.0, 1.6, 300.0).is_empty());
}

#[test]
fn only_some_spacing_classes_out_of_range_are_reported() {
    // The mean spacing (4 cells) is inside. At 1.6 V (4e8 V/m) only the
    // thinnest tiles of a 1 nm spread leave the paper's range.
    for (law, source) in [(SQRT_E, CHEN2006), (IMPACT, LLOYD2006)] {
        assert!(warnings(law, 0.0, 1.6, 423.15).is_empty());
        let w = warnings(law, 1.0e-9, 1.6, 423.15);
        let data: Vec<&String> = w.iter().filter(|w| w.contains(source)).collect();
        assert_eq!(data.len(), 1, "{w:?}");
        assert!(data[0].starts_with("spacing of 1 cells"), "{w:?}");
    }
    // At 1.2 V (3e8 V/m) thin tiles are above and thick tiles below it: one
    // entry for each side.
    let w = warnings(SQRT_E, 1.0e-9, 1.2, 423.15);
    let data: Vec<&String> = w.iter().filter(|w| w.contains(CHEN2006)).collect();
    assert_eq!(data.len(), 2, "{w:?}");
    assert!(
        data.iter().all(|w| !w.starts_with("spacing of 4 ")),
        "{w:?}"
    );
}

#[test]
fn a_drive_outside_the_laws_own_validity_is_reported() {
    // Above (Ea0/g)^2 = 8.4e8 V/m, and at zero field for impact damage.
    for (law, voltage) in [(SQRT_E, 3.6), (IMPACT, 0.0)] {
        let w = warnings(law, 0.0, voltage, 423.15);
        assert!(
            w.iter().any(|w| w.contains("the law's own validity")),
            "{w:?}"
        );
    }
}

#[test]
fn integrator_runs_the_laws_as_the_library_does() {
    let lattice = Lattice::from_parameters(
        Parameter::assumed(1.0e-9, "m"),
        Parameter::assumed(1.6e-17, "m^2"),
        Parameter::assumed(4.0e-9, "m"),
    )
    .unwrap();
    let stress = ConstantVoltage::new(1.8, 4.0e-9, 423.15);
    for (table, law) in laws() {
        let csv = run_text(&integrator_text(table)).unwrap().samples_csv();
        let problem = Problem::new(lattice, NeighbourRule::Face, law.as_ref(), &stress).unwrap();
        let want: Vec<u64> = integrator::run(&problem, 3, 0, 16)
            .unwrap()
            .iter()
            .map(|r| r.t_bd.unwrap().to_bits())
            .collect();
        assert_eq!(bits(&csv), want, "{table}");
    }
}

#[test]
fn stack_mc_runs_the_laws_as_the_library_does() {
    let layer = |t: f64, eps_r: f64| StackLayer {
        lattice: Lattice::from_parameters(
            Parameter::assumed(1.0e-9, "m"),
            Parameter::assumed(1.6e-17, "m^2"),
            Parameter::assumed(t, "m"),
        )
        .unwrap(),
        eps_r,
    };
    let layers = [layer(2.0e-9, 5.0), layer(3.0e-9, 3.9)];
    let check = |text: &str, laws: &[&dyn GenerationRate]| {
        let csv = run_text(text).unwrap().samples_csv();
        let s = Stack::new(
            &layers,
            NeighbourRule::Face,
            laws,
            2.0,
            423.15,
            f64::INFINITY,
        )
        .unwrap();
        let want: Vec<u64> = stack::run(&s, 1, 0, 16)
            .unwrap()
            .iter()
            .map(|r| r.t_bd.unwrap().to_bits())
            .collect();
        assert_eq!(bits(&csv), want, "{text}");
    };
    let one = frenkel::kinetics::one_over_e::OneOverE::try_new(1.0e-3, 5.0e8, 3.0e9).unwrap();
    for (table, law) in laws() {
        // Top level, then as one layer's own law.
        check(&stack_text(table, None), &[law.as_ref(), law.as_ref()]);
        check(&stack_text(ONE_OVER_E, Some(table)), &[&one, law.as_ref()]);
    }
}

#[test]
fn a_stack_refusal_lists_the_laws_that_run_there() {
    for text in [
        stack_text("law = \"power_law\"\n", None),
        stack_text(SQRT_E, Some("law = \"power_law\"\n")),
    ] {
        let e = err(&text);
        for law in ["thermochemical_e", "one_over_e", "sqrt_e", "impact_damage"] {
            assert!(e.contains(law), "{law}: {e}");
        }
    }
}
