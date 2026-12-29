//! `[stress.frequency_term]` of a pulsed stress (#864): the library's
//! McPherson 2023 frequency term, AIP Advances 13, 055217 (2023),
//! doi:10.1063/5.0150268, from a CLI input.
//!
//! The inputs are illustrative and `assumed` (`docs/data-provenance.md`). The
//! exponent `n = 0.01` is calibrated to the data the paper compares with, so
//! the slope check is a check of the implementation, not of the physics.

use std::fs;

use frenkel::integrator::{self, Problem};
use frenkel::kinetics::thermochemical_e::ThermochemicalE;
use frenkel::lattice::{Lattice, NeighbourRule};
use frenkel::parameter::Parameter;
use frenkel::pulsed_validation::{eq20_factor, Z};
use frenkel::stats::summary::mean_and_standard_error;
use frenkel::stress::{FrequencyTerm, PulsedStress};
use frenkel_cli::run::run_text;
use frenkel_cli::sweep;

/// 125 °C.
const TEMPERATURE: f64 = 398.15;
/// Oxide thickness, m; 2 nm, as the library's frequency check.
const T_OX: f64 = 2.0e-9;
/// On voltage, V: 6 MV/cm across [`T_OX`].
const V_ON: f64 = 1.2;
const DUTY: f64 = 0.5;
/// `ΔH0` = 2.4 eV in J, and `p0` = 6.8 e·Å in C m (McPherson 2023).
const DH0: f64 = 3.845_223_921_6e-19;
const P0: f64 = 1.089_480_111_12e-28;
/// Rate at `f0` and 6 MV/cm, 1/s: a calibration constant that cancels in the
/// slope, chosen so that breakdown takes some twenty periods at 10 kHz.
const LAMBDA_REF: f64 = 200.0;

/// A pulsed input on the library check's `6 x 6 x 2` lattice. `term` is the
/// `[stress.frequency_term]` text, or empty.
fn input(l: f64, period: f64, horizon: f64, samples: u64, term: &str) -> String {
    format!(
        "schema_version = 1\n\
         [lattice]\na0 = 1.0e-9\narea = 3.6e-17\nthickness = {T_OX:e}\n\
         [rate_law]\nlaw = \"thermochemical_e\"\nlambda_ref = {LAMBDA_REF:e}\n\
         E_ref = 6.0e8\nT_ref = {TEMPERATURE}\ndH0 = {DH0:e}\np0 = {P0:e}\nL = {l}\n\
         [stress]\nmode = \"pulsed\"\ntemperature = {TEMPERATURE}\nperiod = {period:e}\n\
         duty = {DUTY}\nv_on = {V_ON}\nv_off = 0.0\nhorizon = {horizon:e}\n\
         {term}\n\
         [integrator]\nseed = 31\nsamples = {samples}\n"
    )
}

const DEFAULT_TERM: &str = "[stress.frequency_term]";

fn column(csv: &str, name: &str) -> Vec<f64> {
    let mut lines = csv.lines();
    let i = lines
        .next()
        .unwrap()
        .split(',')
        .position(|h| h == name)
        .unwrap();
    lines
        .map(|l| l.split(',').nth(i).unwrap().parse().unwrap())
        .collect()
}

fn bits(v: &[f64]) -> Vec<u64> {
    v.iter().map(|x| x.to_bits()).collect()
}

/// The library run of [`input`] with `term`, seed 31: `t_BD` of each sample.
fn on_the_library(
    term: FrequencyTerm,
    period: f64,
    horizon: f64,
    first: u32,
    samples: u64,
) -> Vec<f64> {
    let lattice = Lattice::from_parameters(
        Parameter::assumed(1.0e-9, "m"),
        Parameter::assumed(3.6e-17, "m^2"),
        Parameter::assumed(T_OX, "m"),
    )
    .unwrap();
    let law = ThermochemicalE::new(
        Parameter::assumed(LAMBDA_REF, "1/s"),
        Parameter::assumed(6.0e8, "V/m"),
        Parameter::assumed(TEMPERATURE, "K"),
        Parameter::assumed(DH0, "J"),
        Parameter::assumed(P0, "C m"),
        term.reference_local_field_factor(),
    )
    .unwrap();
    let stress = PulsedStress::new(period, DUTY, V_ON, 0.0, T_OX, TEMPERATURE, horizon)
        .unwrap()
        .with_frequency_term(term)
        .unwrap();
    let problem = Problem::new(lattice, NeighbourRule::Face, &law, &stress).unwrap();
    integrator::run(&problem, 31, first, samples)
        .unwrap()
        .iter()
        .map(|r| r.t_bd.expect("breaks down before the horizon"))
        .collect()
}

#[test]
fn cli_matches_the_library_bit_for_bit() {
    // 100 kHz, above both reference frequencies.
    let (period, horizon, samples) = (1.0e-5, 0.05, 16);
    let p = |v, unit| Parameter::assumed(v, unit);
    let custom = FrequencyTerm::new(p(3.9, "1"), p(2.0e3, "Hz"), p(0.02, "1")).unwrap();
    let custom_text = "[stress.frequency_term]\neps_r = 3.9\nf0 = 2.0e3\nn = 0.02";
    let mut seen = Vec::new();
    for (term, text, l) in [
        (FrequencyTerm::mcpherson_2023(), DEFAULT_TERM, 2.0),
        // `(2 + 3.9) / 3`.
        (custom, custom_text, 1.966_666_666_666_666_7),
    ] {
        let text = input(l, period, horizon, samples, text);
        let csv = run_text(&text).unwrap().samples_csv();
        let t_bd = column(&csv, "t_BD");
        let want = on_the_library(term, period, horizon, 0, samples);
        assert_eq!(bits(&t_bd), bits(&want));
        // A nonzero `first_sample` selects the same range.
        let tail = run_text(&format!("{text}first_sample = 5\n")).unwrap();
        let want = on_the_library(term, period, horizon, 5, samples);
        assert_eq!(bits(&column(&tail.samples_csv(), "t_BD")), bits(&want));
        seen.push(t_bd);
    }
    assert_ne!(seen[0], seen[1], "the custom term changes the run");
}

#[test]
fn summary_records_the_effective_values_and_the_applied_scale() {
    let term = "[stress.frequency_term]\nf0 = { value = 2.0e3, uncertainty = 100.0 }";
    let json: serde_json::Value = serde_json::from_str(
        &run_text(&input(2.0, 1.0e-5, 0.05, 4, term))
            .unwrap()
            .summary_json(),
    )
    .unwrap();
    let param = |name: &str| {
        let all = json["parameters"].as_array().unwrap();
        let mut found = all.iter().filter(|p| p["name"] == name);
        let p = found.next().unwrap_or_else(|| panic!("no {name}")).clone();
        assert!(found.next().is_none(), "{name} reported twice");
        p
    };
    for (key, value, unit, source) in [
        ("eps_r", 4.0, "1", "citation"),
        ("f0", 2.0e3, "Hz", "user"),
        ("n", 0.01, "1", "citation"),
    ] {
        let p = param(&format!("stress.frequency_term.{key}"));
        assert_eq!(p["value"].as_f64(), Some(value), "{key}");
        assert_eq!(p["unit"], unit, "{key}");
        assert_eq!(p["source"], source, "{key}");
        assert_eq!(p["reference"].is_string(), source == "citation", "{key}");
    }
    assert_eq!(param("stress.frequency_term.f0")["uncertainty"], 100.0);
    let scale = param("stress.frequency_term.field_scale");
    assert_eq!(scale["source"], "formula");
    assert_eq!(scale["unit"], "1");
    // Eqs. (16), (18)-(19) at 100 kHz with f0 = 2 kHz.
    let want = (2.0 + 4.0 * (2.0e3_f64 / 1.0e5).powf(0.01)) / 6.0;
    let got = scale["value"].as_f64().unwrap();
    assert!((got / want - 1.0).abs() < 1e-14, "{got} vs {want}");
    // Off by default: nothing about the term is reported.
    let off = run_text(&input(2.0, 1.0e-5, 0.05, 4, ""))
        .unwrap()
        .summary_json();
    assert!(!off.contains("frequency_term"), "{off}");
}

#[test]
fn pulsed_stress_and_projection_use_their_own_periods() {
    let profile = "
[projection]
times = [2.0, 4.0, 6.0, 1.0, 2.0, 3.0]
censored = [false, false, false, false, false, false]
voltage = [2.9, 2.9, 2.9, 3.1, 3.1, 3.1]
levels = [{ voltage = 3.0, fraction = 0.25 }, { voltage = 0.0, fraction = 0.75 }]
period = 0.01
area_ratio = 1.0
temperature_factor = 1.0
target_fraction = 0.1
";
    let pulse = input(2.0, 1.0e-5, 0.05, 4, DEFAULT_TERM);
    let combined = run_text(&format!("{pulse}{profile}")).unwrap();
    let projection = run_text(&format!("schema_version = 1\n{profile}")).unwrap();
    assert_eq!(
        combined.samples_csv(),
        run_text(&pulse).unwrap().samples_csv()
    );
    assert_eq!(
        combined.summary.projection.unwrap(),
        projection.summary.projection.unwrap()
    );
}

#[test]
fn reference_frequency_has_an_inclusive_one_ghz_limit() {
    let run = |term| run_text(&input(2.0, 1.0e-9, 2.0e-8, 2, term));
    run("frequency_term = { f0 = 1000000000.0 }").unwrap();
    let err = run("frequency_term = { f0 = 1000000000.5 }")
        .unwrap_err()
        .to_string();
    assert!(err.starts_with("stress.frequency_term.f0:"), "{err}");
}

#[test]
fn frequency_term_requires_a_table() {
    let parse = |term| frenkel_cli::input::Input::parse(&input(2.0, 1.0e-5, 0.01, 2, term));
    for term in [
        DEFAULT_TERM,
        "frequency_term = {}",
        "frequency_term = { f0 = 2000.0 }",
    ] {
        parse(term).unwrap();
    }
    for term in [
        "frequency_term = [4.0, 1000.0, 0.01, 99.0]",
        "frequency_term = [4.0, 1000.0, 0.01]",
        "frequency_term = []",
    ] {
        let err = parse(term).unwrap_err().to_string();
        assert!(
            err.contains("stress.frequency_term") && err.contains("table"),
            "{err}"
        );
    }
}

#[test]
fn refusals_name_the_input_key() {
    let err = |text: String| run_text(&text).unwrap_err().to_string();
    let with = |l, period, term: &str| input(l, period, 20.0 * period, 2, term);
    let term = |body: &str| format!("{DEFAULT_TERM}\n{body}");

    // Invalid term parameters.
    for (body, key) in [
        ("eps_r = 0.0", "eps_r"),
        ("eps_r = inf", "eps_r"),
        ("f0 = -1.0", "f0"),
        ("n = -0.1", "n"),
        ("n = { value = 0.01, uncertainty = -1.0 }", "n"),
    ] {
        let e = err(with(2.0, 1.0e-5, &term(body)));
        assert!(e.contains(&format!("stress.frequency_term.{key}")), "{e}");
    }
    let e = err(with(2.0, 1.0e-5, &term("m = 1.0")));
    assert!(e.contains('m'), "{e}");

    // The frequency range, with the library's boundary slack.
    for period in [2.0e-3, 0.5e-9] {
        let e = err(with(2.0, period, DEFAULT_TERM));
        assert!(e.starts_with("stress.period:"), "{e}");
    }
    let e = err(with(2.0, 1.0e-5, &term("f0 = 2.0e5")));
    assert!(e.starts_with("stress.period:"), "{e}");
    for period in [1.0e-3 * (1.0 + 1.0e-12), 1.0e-9 * (1.0 - 1.0e-12)] {
        // Accepted: a run error, if any, is not the period's.
        if let Err(e) = run_text(&with(2.0, period, DEFAULT_TERM)) {
            panic!("{period:e}: {e}");
        }
    }

    // A local-field factor that does not match.
    for (l, body) in [(1.0, ""), (2.0, "eps_r = 3.9")] {
        let e = err(with(l, 1.0e-5, &term(body)));
        assert!(e.starts_with("rate_law.L:"), "{e}");
    }

    // Laws without the local-field factor.
    let base = with(2.0, 1.0e-5, DEFAULT_TERM);
    let start = base.find("law = ").unwrap();
    let end = base.find("[stress]").unwrap();
    for law in [
        "law = \"power_law\"\n",
        "law = \"one_over_e\"\nlambda_ref = 1.0\nE_ref = 6.0e8\nG = 3.0e10\n",
        "law = \"hydrogen_release\"\n",
    ] {
        let e = err(format!("{}{law}{}", &base[..start], &base[end..]));
        assert!(e.contains("rate_law.law"), "{e}");
        assert!(e.contains("stress.frequency_term"), "{e}");
    }

    // Other stress modes.
    for stress in [
        "mode = \"constant_voltage\"\nvoltage = 1.2",
        "mode = \"voltage_ramp\"\nv0 = 1.0\nramp_rate = 1.0",
        "mode = \"schedule\"\nsegments = [{ start = 1.2 }]",
    ] {
        let start = base.find("mode = ").unwrap();
        let end = base.find(DEFAULT_TERM).unwrap();
        let text = format!(
            "{}{stress}\ntemperature = 398.15\n{}",
            &base[..start],
            &base[end..]
        );
        let e = err(text);
        assert!(e.contains("`stress.frequency_term` does not apply"), "{e}");
    }
}

/// The implementation check of Eq. (20) through the CLI: a `sweep` over
/// `stress.period`, at 6 MV/cm, 125 °C and 50 % duty.
///
/// Frequencies 10 kHz and 1 MHz; 200 samples each, seed 31 at 10 kHz and 32
/// at 1 MHz (independent, as in the library check); horizon 0.02 s (40 000
/// edges at 1 MHz). Measured: slope 0.1486 with standard error 0.0122,
/// against 0.1514 of Eq. (20); finite-period bound 0.0091.
#[test]
fn sweep_slope_matches_eq_20() {
    const FREQUENCIES: [f64; 2] = [1.0e4, 1.0e6];
    const SEEDS: [i64; 2] = [31, 32];
    const HORIZON: f64 = 0.02;
    const SAMPLES: u64 = 200;
    let dir = std::env::temp_dir().join(format!("frenkel-frequency-{}", std::process::id()));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();
    let base = input(2.0, 1.0 / FREQUENCIES[0], HORIZON, SAMPLES, DEFAULT_TERM);
    fs::write(dir.join("base.toml"), base).unwrap();
    // The grid is Cartesian; each frequency uses the run of its own seed.
    let spec = format!(
        "schema_version = 1\nbase = \"base.toml\"\n\
         [[axis]]\nkey = \"stress.period\"\nvalues = [{:e}, {:e}]\n\
         [[axis]]\nkey = \"integrator.seed\"\nvalues = {SEEDS:?}\n",
        1.0 / FREQUENCIES[0],
        1.0 / FREQUENCIES[1],
    );
    let mut plan = sweep::plan_from_text(&spec, &dir).unwrap();
    plan.runs.retain(|r| r.index == 0 || r.index == 3);
    let out = dir.join("out");
    let outcome = sweep::execute(&plan, &out, None, &mut |_| {}).unwrap().1;
    assert!(outcome.failed.is_empty(), "{:?}", outcome.failed);

    let stats: Vec<(f64, f64)> = plan
        .runs
        .iter()
        .map(|r| {
            let path = out.join("runs").join(&r.id).join("samples.csv");
            let csv = fs::read_to_string(path).unwrap();
            assert!(!csv.contains("true"), "censored samples");
            let t = column(&csv, "t_BD");
            assert_eq!(t.len() as u64, SAMPLES);
            mean_and_standard_error(&t)
        })
        .collect();
    fs::remove_dir_all(&dir).unwrap();

    let ((m1, s1), (m2, s2)) = (stats[0], stats[1]);
    let ln_f = (FREQUENCIES[1] / FREQUENCIES[0]).ln();
    let slope = (m2 / m1).ln() / ln_f;
    let se = ((s1 / m1).powi(2) + (s2 / m2).powi(2)).sqrt() / ln_f;
    // `eq20_factor` takes the field in MV/cm and is relative to 1 kHz.
    let want = (eq20_factor(FREQUENCIES[1], 6.0) / eq20_factor(FREQUENCIES[0], 6.0)).ln() / ln_f;
    println!("slope {slope:.4} +- {se:.4}, Eq. (20) {want:.4}");
    assert!((slope - want).abs() <= Z * se, "{slope} vs {want}, se {se}");
    // The finite period moves a breakdown time by at most `(1 - D) P / D`
    // from the duty-cycle value: the bound on the slope is small against the
    // tolerance.
    let shift = |m: f64, f: f64| (1.0 - DUTY) / DUTY / f / m;
    let bound = (shift(m1, FREQUENCIES[0]) + shift(m2, FREQUENCIES[1])) / ln_f;
    println!("finite-period bound {bound:.4}, tolerance {:.4}", Z * se);
    assert!(bound < 0.25 * Z * se, "finite-period bound {bound}");
}
