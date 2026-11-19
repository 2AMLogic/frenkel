//! `window_kt` on a `[stack_mc.conduction].mechanisms` entry of
//! `kind = "direct_tunnelling"` (issue #521): the key reaches the integral
//! (`with_quadrature`, exact window), its absence leaves the adaptive
//! window, and `summary.json` reports the window used, the truncation
//! indicator and the provenance — given or adaptive (issue #584) — per
//! mechanism.
//!
//! The film is the issue's 1.0 eV-face case: 20 nm, two graded halves
//! (1.0 eV at each electrode rising to 2.5 eV at mid-thickness, 80
//! sub-pieces each), mass 0.3 `m0`, relative permittivity 10, `E_F` 5 eV,
//! transverse mass `m0`, 300 K, 1 V. The 40 `k_B T` window is low by 9
//! decades there and the default (adaptive) recovers the converged value,
//! so the summary numbers distinguish every mode. Geometry and electrode
//! values are illustrative (`Source::Assumed`), not material data
//! (`docs/data-provenance.md`); the reference currents are the issue's
//! converged 120 `k_B T` values, which agree with an independent
//! continuous-profile WKB calculation to 0.068 decades (the layering
//! residual).

use frenkel::testing::rel_err_ref;
use frenkel_cli::run::run_text;
use serde_json::Value;

const EF: f64 = 5.0 * 1.602176634e-19;
const M0: f64 = 9.1093837139e-31;

fn mechanism(window_kt: Option<f64>) -> String {
    mechanism_text(&window_kt.map_or_else(String::new, |w| format!("window_kt = {w:?}")))
}

/// The mechanisms section, with the window key spelled by the caller: the
/// forms the `mechanism` helper does not spell (the input's table form)
/// come through here. An empty key gives a mechanism without one.
fn mechanism_text(window: &str) -> String {
    let key = if window.is_empty() {
        String::new()
    } else {
        format!(", {window}")
    };
    format!(
        "[stack_mc.conduction]\nmechanisms = [{{ kind = \"direct_tunnelling\", \
         fermi_energy = {EF:e}, transverse_mass = {M0:e}{key} }}]\n"
    )
}

/// The issue's symmetric 1.0 eV-face film, and the zero-face one, at the
/// given `voltage`.
fn film(face: f64, voltage: f64) -> String {
    let half = |a: f64, b: f64| {
        format!(
            "{{ area = 1.6e-17, thickness = 10.0e-9, eps_r = 10.0, mass_ratio = 0.3, \
             grading = {{ sub_pieces = 80, barrier_offset = {{ start = {a:?}, end = {b:?} }} }} }}"
        )
    };
    format!(
        "schema_version = 1\n[rate_law]\nlaw = \"injection_energy\"\n[stack_mc]\n\
         voltage = {voltage:?}\ntemperature = 300.0\nseed = 1\nsamples = 1\nlayers = [\n{}, {}\n]\n",
        half(face, 2.5),
        half(2.5, face)
    )
}

/// One uniform 20 nm layer, for the mechanism kinds without an energy
/// window (Poole-Frenkel takes a single-layer profile).
fn single_layer() -> String {
    "schema_version = 1\n[rate_law]\nlaw = \"injection_energy\"\n[stack_mc]\n\
     voltage = 1.0\ntemperature = 300.0\nseed = 1\nsamples = 1\nlayers = [\n\
     { area = 1.6e-17, thickness = 20.0e-9, eps_r = 10.0, barrier_offset = 1.0, \
     mass_ratio = 0.3 }\n]\n"
        .to_owned()
}

fn summary(text: String) -> Value {
    serde_json::from_str(&run_text(&text).unwrap().summary_json()).unwrap()
}

fn f(v: &Value) -> f64 {
    v.as_f64().unwrap()
}

#[test]
fn the_adaptive_default_recovers_the_converged_current_and_reports_it() {
    let text = format!("{}{}", film(1.0, 1.0), mechanism(None));
    let s = summary(text)["stack_mc"]["conduction"].clone();
    assert!(rel_err_ref(f(&s["current_density"]), 4.155_571_854_439_29e-21) < 1e-2);
    let w = &s["mechanism_windows"]["mechanism_0"];
    assert!(f(&w["window_kt_used"]) > 40.0, "{w}");
    assert_eq!(w["truncated"], false);
    assert_eq!(w["provenance"], "adaptive");
}

#[test]
fn the_converged_zero_face_film_matches_the_table_under_the_default() {
    let text = format!("{}{}", film(0.0, 1.0), mechanism(None));
    let s = summary(text)["stack_mc"]["conduction"].clone();
    assert!(rel_err_ref(f(&s["current_density"]), 3.359_315_020_151_354e-18) < 1e-2);
    assert_eq!(s["mechanism_windows"]["mechanism_0"]["truncated"], false);
}

#[test]
fn an_exact_window_is_reported_and_flagged_when_truncated() {
    let text = format!("{}{}", film(1.0, 1.0), mechanism(Some(40.0)));
    let s = summary(text)["stack_mc"]["conduction"].clone();
    // The silent truncation the issue starts from: 9 decades low, but now
    // visible.
    assert!(rel_err_ref(f(&s["current_density"]), 2.998_182_106_475_436e-30) < 1e-9);
    let w = &s["mechanism_windows"]["mechanism_0"];
    assert_eq!(f(&w["window_kt_used"]), 40.0);
    assert_eq!(w["truncated"], true);
    assert_eq!(w["provenance"], "given");

    let text = format!("{}{}", film(1.0, 1.0), mechanism(Some(120.0)));
    let s = summary(text)["stack_mc"]["conduction"].clone();
    assert!(rel_err_ref(f(&s["current_density"]), 4.155_571_854_439_29e-21) < 1e-9);
    let w = &s["mechanism_windows"]["mechanism_0"];
    assert_eq!(f(&w["window_kt_used"]), 120.0);
    assert_eq!(w["truncated"], false);
    assert_eq!(w["provenance"], "given");
}

#[test]
fn the_window_key_is_validated() {
    for w in [0.0, -40.0] {
        let text = format!("{}{}", film(1.0, 1.0), mechanism(Some(w)));
        let e = run_text(&text).unwrap_err().to_string();
        assert!(e.contains("window_kt"), "{w}: {e}");
    }
    // The key does not apply to another kind.
    let pf = "trap_depth = 1.0e-19, optical_permittivity = 10.0, mobility_dos = 1.0e20";
    let text = format!(
        "{}[stack_mc.conduction]\nmechanisms = [{{ kind = \"poole_frenkel\", {pf}, \
         window_kt = 40.0 }}]\n",
        film(1.0, 1.0)
    );
    let e = run_text(&text).unwrap_err().to_string();
    assert!(e.contains("window_kt"), "{e}");
}

#[test]
fn a_run_without_direct_tunnelling_has_no_mechanism_windows() {
    // Poole-Frenkel takes a single-layer profile, so one uniform layer here.
    let text = format!(
        "{}[stack_mc.conduction]\nmechanisms = [{{ kind = \"poole_frenkel\", \
         trap_depth = 1.0e-19, optical_permittivity = 10.0, mobility_dos = 1.0e20 }}]\n",
        single_layer()
    );
    let s = summary(text)["stack_mc"]["conduction"].clone();
    assert!(s.get("mechanism_windows").is_none(), "{s}");
}

#[test]
fn a_pinned_and_an_adaptive_window_on_the_same_top_are_distinguishable() {
    // At 0.5 V the adaptive window stops at 160 `k_B T`, so pinning 160.0
    // gives the two runs the same `window_kt_used` and only the provenance
    // tells them apart (issue #584).
    let adaptive = summary(format!("{}{}", film(1.0, 0.5), mechanism(None)))["stack_mc"]
        ["conduction"]["mechanism_windows"]["mechanism_0"]
        .clone();
    let pinned = summary(format!("{}{}", film(1.0, 0.5), mechanism(Some(160.0))))["stack_mc"]
        ["conduction"]["mechanism_windows"]["mechanism_0"]
        .clone();
    assert_eq!(f(&adaptive["window_kt_used"]), f(&pinned["window_kt_used"]));
    assert_eq!(f(&pinned["window_kt_used"]), 160.0);
    assert_eq!(adaptive["provenance"], "adaptive", "{adaptive}");
    assert_eq!(pinned["provenance"], "given", "{pinned}");
}

#[test]
fn an_uncertainty_on_the_window_key_is_refused() {
    // A cut-off is a numerical choice, not a measured quantity: refuse
    // rather than accept and drop (issue #584).
    let text = format!(
        "{}{}",
        film(1.0, 1.0),
        mechanism_text("window_kt = { value = 80.0, uncertainty = 5.0 }")
    );
    let e = run_text(&text).unwrap_err().to_string();
    assert!(e.contains("window_kt"), "{e}");
    // The bare form is still accepted.
    let text = format!("{}{}", film(1.0, 1.0), mechanism(Some(80.0)));
    assert!(run_text(&text).is_ok());
}

#[test]
fn a_zero_drive_adaptive_run_reports_the_default_window_as_adaptive() {
    // Zero drive: nothing extends the window, so the run reports the
    // default 40 `k_B T` — from the adaptive path, not a pinned key
    // (issue #584).
    let w = &summary(format!("{}{}", film(1.0, 0.0), mechanism(None)))["stack_mc"]["conduction"]
        ["mechanism_windows"]["mechanism_0"];
    assert_eq!(f(&w["window_kt_used"]), 40.0, "{w}");
    assert_eq!(w["provenance"], "adaptive", "{w}");
}
