//! The sign of a voltage in an input file (#466). No input has an electrode
//! work function, charge or polarity-dependent law, so the two signs describe
//! the same physical situation. Every key that reaches a magnitude law either
//! refuses a negative value with an error naming the key, or gives results
//! bit-identical to the positive value. Nothing returns a different number
//! with exit 0.

use std::path::Path;

use frenkel_cli::run::run_text;

fn example(name: &str) -> String {
    let p = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../examples")
        .join(name);
    std::fs::read_to_string(&p).unwrap_or_else(|e| panic!("{}: {e}", p.display()))
}

/// `example` with the first `from` replaced by `to`; `from` must be there.
fn with(name: &str, from: &str, to: &str) -> String {
    let text = example(name);
    assert!(text.contains(from), "{name} has no `{from}`");
    text.replacen(from, to, 1)
}

/// The message of a refused input; panics if the run succeeds.
fn refused(text: &str) -> String {
    match run_text(text) {
        Ok(_) => panic!("a negative voltage was accepted"),
        Err(e) => e.to_string(),
    }
}

#[test]
fn a_negative_voltage_is_refused_naming_the_key() {
    for (file, from, to, key) in [
        (
            "integrator.toml",
            "voltage = 4.5 ",
            "voltage = -4.5 ",
            "stress.voltage",
        ),
        ("pulsed.toml", "v_on = 4.5 ", "v_on = -4.5 ", "stress.v_on"),
        (
            "pulsed.toml",
            "v_off = 0.0 ",
            "v_off = -0.5 ",
            "stress.v_off",
        ),
        (
            "closed_loop.toml",
            "v_first = 4.0",
            "v_first = -4.0",
            "stress.v_first",
        ),
        (
            "closed_loop.toml",
            "v_max = 6.0 ",
            "v_max = -6.0 ",
            "stress.v_max",
        ),
        (
            "closed_loop.toml",
            "v_read = 1.0 ",
            "v_read = -1.0 ",
            "stress.v_read",
        ),
        (
            "stack_mc.toml",
            "voltage = 2.0",
            "voltage = -2.0",
            "stack_mc.voltage",
        ),
    ] {
        let msg = refused(&with(file, from, to));
        assert!(msg.contains(key), "{file}: `{msg}` does not name {key}");
    }
}

#[test]
fn a_negative_ramp_start_is_refused_naming_the_key() {
    let text = example("integrator.toml").replace(
        "mode = \"constant_voltage\"     # constant_voltage, voltage_ramp, schedule\nvoltage = 4.5                 # V\n",
        "mode = \"voltage_ramp\"\nv0 = -1.0\nramp_rate = 1.0\n",
    );
    assert!(text.contains("voltage_ramp"), "the replacement missed");
    assert!(refused(&text).contains("stress.v0"));
}

/// A schedule folds the sign of a segment to a magnitude (the schedule
/// document, "polarity convention"): the samples are bit-identical.
#[test]
fn a_schedule_at_negative_voltage_equals_the_positive_one_bit_for_bit() {
    let pos = run_text(&example("schedule.toml")).unwrap();
    for (from, to) in [
        ("start = 3.5", "start = -3.5"),
        ("start = 4.5 }", "start = -4.5 }"),
    ] {
        let neg = run_text(&with("schedule.toml", from, to)).unwrap();
        assert_eq!(pos.samples_csv(), neg.samples_csv(), "{to}");
    }
}

/// A ramp that starts at 0 V and falls is the mirror of one that rises.
#[test]
fn a_falling_ramp_from_zero_equals_a_rising_one() {
    let at = |rate: &str| {
        let text = with(
            "schedule.toml",
            "{ duration = 40.0, start = 3.5, temperature = 408.15 }",
            &format!("{{ duration = 40.0, start = 0.0, rate = {rate}, temperature = 408.15 }}"),
        );
        run_text(&text).unwrap().samples_csv()
    };
    assert_eq!(at("0.1"), at("-0.1"));
}

/// A segment that crosses 0 V is refused, not folded to a different stress.
#[test]
fn a_segment_that_changes_sign_is_refused() {
    let msg = refused(&with(
        "schedule.toml",
        "start = 4.5 }",
        "start = 4.5, end = -4.5 }",
    ));
    assert!(
        msg.contains("stress.segments") && msg.contains("changes sign"),
        "{msg}"
    );
}

/// A step that would take a closed-loop pulse below 0 V is refused.
#[test]
fn a_closed_loop_step_below_zero_is_refused() {
    let msg = refused(&with("closed_loop.toml", "v_step = 0.0 ", "v_step = -3.0 "));
    assert!(msg.contains("stress.v_max"), "{msg}");
}
