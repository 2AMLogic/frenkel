//! Lifetime projection under a duty-cycled use voltage (milestone M11, issue
//! #858): `frenkel::stats::projection_profile`.
//!
//! Checked here:
//!
//! - invalid profiles are refused and the constant-voltage calls are untouched;
//! - a two-active-level profile equals independent arithmetic for every law:
//!   `1 / η_eff = Σ f_i / η(V_i)`, then the failure fraction, area and
//!   temperature factors; splitting a level into equal-voltage segments
//!   preserves the result;
//! - one level is `stats::projection::project` at that voltage, bit for bit,
//!   with its interval and its statement; an on level at duty `D` with a
//!   zero off state gives `t_F(on) / D`, for every law;
//! - the interval is the joint fit uncertainty through the combined rate:
//!   the variance recovered from it equals `gᵀ I⁻¹ g` with `g` and `I` taken
//!   by numerical differences of the likelihood and of the projected life,
//!   written here;
//! - the candidate and spread rules hold under a profile (agreement and
//!   refusal of one number), and the report names the profile;
//! - the maximum peak voltage of a scaled profile (issue #872): one level and
//!   an on/off wave against `stats::projection::project`, two active levels
//!   against independent arithmetic, the three no-limit cases and the bracket
//!   ends, and refused arguments;
//! - the `PulsedStress` Monte Carlo of `projection_pulsed_validation` agrees
//!   with the projection at every duty within its prespecified tolerance, the
//!   report block equals the library's output byte for byte, and the run is
//!   bit-identical on 1, 2 and 8 threads.
//! - the coverage study of the interval under a profile (issue #888): the
//!   report blocks equal the library's output byte for byte, the required
//!   cells outside the band are exactly the recorded ones, a one-level profile
//!   reproduces the one-voltage cells, and a cell is identical on 1, 2 and 8
//!   threads.
//!
//! Regenerate a stale block with
//! `cargo run --release --example m11_projection -- <block>`.
//!
//! Tolerances: 1e-12 relative against independent arithmetic in `f64`
//! (summation order differs); 1e-4 relative for the numerical Hessian of the
//! likelihood (central differences at `h = 3e-4`).

use frenkel::comparison::Law;
use frenkel::numerics::solve_spd;
use frenkel::projection_pulsed_validation::{
    render_pulsed, run_cases, CASES, PERIOD_BOUND_MAX, SEED_PULSED,
};
use frenkel::stats::model_selection::{cells, covariate, draw, log_likelihood, Cell, Sample};
use frenkel::stats::projection::{
    project, run_study, true_life, MaxVoltage, NoLimit, Observations, Projection, ProjectionError,
    Statement, Target, UseCondition, BRACKET_FACTOR, CANDIDATE_DELTA_AIC, REPLICATES,
    SPREAD_FACTOR, STUDY_USE_VOLTAGE, Z_95,
};
use frenkel::stats::projection_profile::{
    max_profile_voltage, project_profile, render_profile_projection, render_profile_summary,
    render_profile_table, run_profile_cell, run_profile_study, true_profile_life, Level,
    UseProfile, FRACTION_SUM_TOL, STUDY_PROFILES,
};
use frenkel::testing::{assert_embedded_block, assert_f64_bits_identical_across_threads};

const REPORT: &str = include_str!("../../../docs/reports/m11-projection.md");

fn assert_block(name: &str, generated: &str) {
    assert_embedded_block(
        REPORT,
        "m11-pj-",
        "m11_projection",
        "docs/reports/m11-projection.md",
        name,
        generated,
    );
}

fn cell(law: Law, ratio: f64, n: usize) -> Cell {
    cells()
        .into_iter()
        .find(|c| c.law == law && c.ratio == ratio && c.n == n)
        .expect("cell exists")
}

fn observations(s: &Sample) -> Observations<'_> {
    Observations {
        times: &s.times,
        censored: &s.censored,
        voltage: &s.voltage,
    }
}

fn level(voltage: f64, fraction: f64) -> Level {
    Level { voltage, fraction }
}

fn profile(levels: &[Level], temperature_factor: f64, area_ratio: f64) -> UseProfile<'_> {
    UseProfile {
        levels,
        period: None,
        temperature_factor,
        area_ratio,
    }
}

/// Index of `law` in the laws of a projection.
fn index(law: Law) -> usize {
    Law::ALL.iter().position(|&x| x == law).expect("in ALL")
}

/// Relative difference of `a` to the reference `b`.
fn rel(a: f64, b: f64) -> f64 {
    ((a - b) / b).abs()
}

const TARGET: Target = Target {
    fraction: 0.01,
    life: 0.1,
};

#[test]
fn invalid_profiles_are_refused() {
    let s = draw(&cell(Law::PowerLaw, 1.5, 10), 0);
    let data = observations(&s);
    let run = |p: &UseProfile<'_>, f: f64| project_profile(&data, p, f);
    for (levels, what) in [
        (vec![], "profile has no level"),
        (
            vec![level(2.0, 1.0), level(-1.0, 0.0)],
            "level voltage negative",
        ),
        (
            vec![level(f64::NAN, 1.0)],
            "level voltage negative or not finite",
        ),
        (
            vec![level(2.0, 1.0), level(3.0, -0.1)],
            "level fraction negative",
        ),
        (
            vec![level(2.0, f64::INFINITY)],
            "level fraction negative or not finite",
        ),
        (vec![level(2.0, 0.5), level(3.0, 0.4)], "do not sum to 1"),
        (vec![level(2.0, 0.3), level(3.0, 0.3)], "do not sum to 1"),
        (vec![level(2.0, 0.0)], "do not sum to 1"),
        (vec![level(2.0, 0.0), level(3.0, 0.0)], "do not sum to 1"),
        (
            vec![level(0.0, 0.6), level(0.0, 0.4)],
            "no level adds damage",
        ),
        (vec![level(0.0, 1.0)], "no level adds damage"),
        (
            vec![level(0.0, 0.6), level(3.0, 0.0), level(0.0, 0.4)],
            "no level adds damage",
        ),
    ] {
        let p = profile(&levels, 1.0, 1.0);
        match run(&p, 0.01) {
            Err(ProjectionError::InvalidInput(m)) => {
                assert!(m.contains(what), "{m:?} for {levels:?}")
            }
            other => panic!("{levels:?}: {other:?}"),
        }
    }
    let one = [level(2.0, 1.0)];
    for (p, what) in [
        (
            UseProfile {
                period: Some(0.0),
                ..profile(&one, 1.0, 1.0)
            },
            "period not positive",
        ),
        (
            UseProfile {
                period: Some(f64::NAN),
                ..profile(&one, 1.0, 1.0)
            },
            "period not positive",
        ),
        (profile(&one, -1.0, 1.0), "temperature factor not positive"),
        (profile(&one, 1.0, 0.0), "area ratio not positive"),
    ] {
        assert!(
            matches!(run(&p, 0.01), Err(ProjectionError::InvalidInput(m)) if m == what),
            "{what}"
        );
    }
    for f in [0.0, 1.0, f64::NAN] {
        assert!(run(&profile(&one, 1.0, 1.0), f).is_err());
    }
    // The fractions are checked to FRACTION_SUM_TOL, not to the last bit:
    // 0.3 + 0.35 + 0.35 is 1 - 1.1e-16 in binary64.
    let decimal = [level(2.0, 0.3), level(2.5, 0.35), level(3.0, 0.35)];
    let sum: f64 = decimal.iter().map(|l| l.fraction).sum();
    assert!((sum - 1.0).abs() > 0.0 && (sum - 1.0).abs() <= FRACTION_SUM_TOL);
    assert!(run(&profile(&decimal, 1.0, 1.0), 0.01).is_ok());
    assert_eq!(FRACTION_SUM_TOL, 1.0e-9);
    // The data are checked as before.
    let bad = Observations {
        times: &s.times[..3],
        censored: &s.censored,
        voltage: &s.voltage,
    };
    assert!(matches!(
        project_profile(&bad, &profile(&one, 1.0, 1.0), 0.01),
        Err(ProjectionError::InvalidInput("lengths differ"))
    ));
}

#[test]
fn two_active_levels_match_independent_arithmetic_for_every_law() {
    let s = draw(&cell(Law::OneOverE, 1.5, 100), 1);
    let data = observations(&s);
    let (tau, rho, f) = (2.0, 4.0, 0.05);
    let levels = [level(2.5, 0.3), level(3.5, 0.7)];
    let p = project_profile(&data, &profile(&levels, tau, rho), f).expect("projects");
    let c = -(-f).ln_1p() / rho;
    for l in &p.laws {
        // Independent arithmetic: η(V) = exp(a + b g(V)) of the fit, the
        // harmonic sum of the scales, then the three factors.
        let eta = |v: f64| (l.fit.intercept + l.fit.slope * covariate(l.law, v)).exp();
        let inverse = 0.3 / eta(2.5) + 0.7 / eta(3.5);
        let life = tau * c.powf(1.0 / l.fit.beta) / inverse;
        assert!(rel(l.effective_scale * inverse, 1.0) < 1e-12, "{:?}", l.law);
        assert!(
            rel(l.life, life) < 1e-12,
            "{:?}: {} vs {life}",
            l.law,
            l.life
        );
        assert!(l.interval.lower < l.life && l.life < l.interval.upper);
        // The area factor is the weakest link, the temperature factor a
        // multiplier: the same laws as the one-voltage projection.
        let plain = project_profile(&data, &profile(&levels, 1.0, 1.0), f).expect("projects");
        let q = &plain.laws[index(l.law)];
        let want = q.life * tau * rho.powf(-1.0 / l.fit.beta);
        assert!(rel(l.life, want) < 1e-12, "{:?}", l.law);
    }
    // Splitting a level into equal-voltage segments preserves the result; so
    // do a dropped level, and the order of the levels.
    let split = [level(2.5, 0.15), level(2.5, 0.15), level(3.5, 0.7)];
    let dropped = [level(2.5, 0.3), level(3.5, 0.7), level(1.0, 0.0)];
    let reversed = [level(3.5, 0.7), level(2.5, 0.3)];
    for other in [&split[..], &dropped[..], &reversed[..]] {
        let q = project_profile(&data, &profile(other, tau, rho), f).expect("projects");
        for (a, b) in p.laws.iter().zip(&q.laws) {
            assert!(rel(b.life, a.life) < 1e-12, "{:?} of {other:?}", a.law);
            assert!(rel(b.interval.upper, a.interval.upper) < 1e-12);
            assert!(rel(b.interval.lower, a.interval.lower) < 1e-12);
        }
        assert_eq!(q.statement, p.statement);
    }
}

#[test]
fn one_level_is_the_constant_projection_bit_for_bit() {
    let s = draw(&cell(Law::PowerLaw, 1.5, 100), 2);
    let data = observations(&s);
    let u = UseCondition {
        voltage: 2.0,
        temperature_factor: 3.0,
        area_ratio: 4.0,
    };
    let a: Projection = project(&data, &u, &TARGET).expect("projects");
    let levels = [level(2.0, 1.0)];
    let b = project_profile(
        &data,
        &UseProfile {
            period: Some(1.0e-3),
            ..profile(&levels, u.temperature_factor, u.area_ratio)
        },
        TARGET.fraction,
    )
    .expect("projects");
    assert_eq!(a.statement, b.statement);
    for (x, y) in a.laws.iter().zip(&b.laws) {
        assert_eq!(x.law, y.law);
        assert_eq!(x.fit, y.fit);
        assert_eq!(x.delta_aic.to_bits(), y.delta_aic.to_bits(), "{:?}", x.law);
        assert_eq!(x.candidate, y.candidate);
        assert_eq!(x.life.to_bits(), y.life.to_bits(), "{:?}", x.law);
        assert_eq!(x.interval.lower.to_bits(), y.interval.lower.to_bits());
        assert_eq!(x.interval.upper.to_bits(), y.interval.upper.to_bits());
        assert_eq!(x.life_over_longest.to_bits(), y.life_over_longest.to_bits());
        // η_eff of one level is η(V_u), and there is no sawtooth.
        let eta = (y.fit.intercept + y.fit.slope * covariate(y.law, u.voltage)).exp();
        assert_eq!(y.effective_scale.to_bits(), eta.to_bits(), "{:?}", y.law);
        assert_eq!(y.period_average_bound, Some(0.0));
    }
    let (ea, eb) = (&a.extrapolation, &b.extrapolation);
    assert_eq!(
        ea.voltage_over_highest.to_bits(),
        eb.highest_over_highest.to_bits()
    );
    assert_eq!(
        ea.voltage_over_lowest.to_bits(),
        eb.lowest_over_lowest.to_bits()
    );
    assert_eq!(ea.longest_observed.to_bits(), eb.longest_observed.to_bits());
    assert_eq!(
        ea.fraction_at_test_area.to_bits(),
        eb.fraction_at_test_area.to_bits()
    );
    assert_eq!(
        ea.lowest_observed_fraction.to_bits(),
        eb.lowest_observed_fraction.to_bits()
    );
    assert_eq!(
        ea.fraction_over_lowest.to_bits(),
        eb.fraction_over_lowest.to_bits()
    );
    // A fraction within FRACTION_SUM_TOL of one is accepted and moves the
    // life by its own amount: nothing is renormalised.
    let nearly = [level(2.0, 1.0 - 1e-12)];
    let c = project_profile(&data, &profile(&nearly, 3.0, 4.0), TARGET.fraction).expect("projects");
    for (x, y) in a.laws.iter().zip(&c.laws) {
        assert!(rel(y.life, x.life / (1.0 - 1e-12)) < 1e-12, "{:?}", x.law);
    }
    // The one-voltage calls are untouched.
    let d = project(&data, &u, &TARGET).expect("projects");
    assert_eq!(d.statement, a.statement);
    for (x, y) in a.laws.iter().zip(&d.laws) {
        assert_eq!(x.life.to_bits(), y.life.to_bits());
    }
}

#[test]
fn an_on_level_at_duty_d_with_a_zero_off_state_divides_the_on_life() {
    let s = draw(&cell(Law::PowerLaw, 1.5, 100), 2);
    let data = observations(&s);
    let period = 1.0e-3;
    let on = [level(3.0, 1.0)];
    let a = project_profile(&data, &profile(&on, 1.0, 1.0), TARGET.fraction).expect("projects");
    for duty in [0.2, 0.5, 0.8] {
        // The 0 V level is an off state: it adds nothing, for every law,
        // including 1/E and the power law whose covariate is undefined at
        // 0 V (module documentation).
        let levels = [level(3.0, duty), level(0.0, 1.0 - duty)];
        let b = project_profile(
            &data,
            &UseProfile {
                period: Some(period),
                ..profile(&levels, 1.0, 1.0)
            },
            TARGET.fraction,
        )
        .expect("projects");
        for (x, y) in a.laws.iter().zip(&b.laws) {
            assert!(rel(y.life, x.life / duty) < 1e-12, "{:?} at {duty}", x.law);
            assert!(rel(y.interval.lower, x.interval.lower / duty) < 1e-12);
            assert!(rel(y.interval.upper, x.interval.upper / duty) < 1e-12);
            // The sawtooth: a breakdown time is at most (1 - D) P below the
            // period-average value.
            let bound = (1.0 - duty) * period / y.life;
            assert!(rel(y.period_average_bound.unwrap(), bound) < 1e-12);
        }
        // The decision is the one-voltage decision: the same best law and
        // candidates, every life over D.
        let Statement::Agree { law, life, .. } = b.statement else {
            panic!("the statement is unchanged by the duty")
        };
        let Statement::Agree { law: law_on, .. } = a.statement else {
            panic!("the on state agrees with itself")
        };
        assert_eq!(law, law_on);
        assert!(rel(life, a.laws[index(law)].life / duty) < 1e-12);
        for (x, y) in a.laws.iter().zip(&b.laws) {
            assert_eq!(x.candidate, y.candidate);
        }
    }
}

#[test]
fn low_positive_idle_recovers_the_one_over_e_on_off_limit() {
    let s = draw(&cell(Law::OneOverE, 1.05, 100), 1);
    let data = observations(&s);
    let run = |idle| {
        let levels = [level(3.0, 0.5), level(idle, 0.5)];
        project_profile(&data, &profile(&levels, 1.0, 1.0), 0.05)
            .expect("identifiable stress fit")
            .laws[index(Law::OneOverE)]
    };
    let off = run(0.0);
    let idle = run(1.0e-6);
    assert!(rel(idle.life, off.life) < 1e-12);
    assert!(rel(idle.interval.lower, off.interval.lower) < 1e-12);
    assert!(rel(idle.interval.upper, off.interval.upper) < 1e-12);
}

#[test]
fn a_rare_pulse_and_a_slow_idle_level_keep_their_relative_damage() {
    let s = draw(&cell(Law::OneOverE, 1.5, 100), 1);
    let data = observations(&s);
    let v = 3.0;
    let on = project_profile(&data, &profile(&[level(v, 1.0)], 1.0, 1.0), 0.05)
        .expect("projects")
        .laws[index(Law::OneOverE)];
    // The pulse occupies the smallest positive fraction. Choose the idle
    // voltage for a rate half that fraction of the on rate, so the pulse
    // and idle contribute damage in a 2:1 ratio.
    let duty = f64::from_bits(1);
    let x_on = covariate(Law::OneOverE, v);
    let x_idle = x_on + (2.0_f64.ln() - duty.ln()) / on.fit.slope;
    let levels = [level(v, duty), level(v * x_on / x_idle, 1.0 - duty)];
    // τ = duty keeps the life representable even though η_eff overflows.
    let p = UseProfile {
        period: Some(1.0),
        ..profile(&levels, duty, 1.0)
    };
    let law = project_profile(&data, &p, 0.05).expect("projects").laws[index(Law::OneOverE)];
    assert!(rel(law.life, on.life * 2.0 / 3.0) < 1e-12);
    assert!(rel(law.period_average_bound.unwrap() * law.life, 2.0 / 3.0) < 1e-12);
}

#[test]
fn period_bound_survives_an_unrepresentable_effective_scale() {
    let s = draw(&cell(Law::OneOverE, 1.5, 100), 1);
    let v = 0.17625;
    for (levels, duty, period) in [
        ([level(v, 1.0), level(0.0, 0.0)], 1.0, 0.001),
        ([level(v, 0.75), level(0.0, 0.25)], 0.75, 0.001),
        ([level(v, 0.3), level(v, 0.7)], 1.0, 1.0),
    ] {
        let p = UseProfile {
            period: Some(period),
            ..profile(&levels, 1.0, 1.0)
        };
        let result = project_profile(&observations(&s), &p, 0.05).expect("projects");
        let law = &result.laws[index(Law::OneOverE)];
        assert!(law.effective_scale.is_infinite());
        assert!(law.life.is_finite() && law.life > 0.0);
        let bound = law.period_average_bound.unwrap();
        if duty == 1.0 {
            assert_eq!(bound, 0.0);
        } else {
            assert!(rel(bound * law.life, (1.0 - duty) * period) < 1e-12);
        }
    }
}

#[test]
fn period_bound_covers_exact_crossings_in_both_starting_phases() {
    let s = draw(&cell(Law::OneOverE, 1.5, 100), 1);
    let data = observations(&s);
    let on = level(3.0, 0.5);
    let off = level(0.0, 0.5);
    let (period, on_rate, threshold) = (1.0, 0.02, 1.0025_f64);
    let law = &project_profile(&data, &profile(&[level(on.voltage, 1.0)], 1.0, 1.0), 0.05)
        .expect("projects")
        .laws[index(Law::OneOverE)];
    // Choose the temperature factor for the specified on-rate and the
    // Weibull fraction whose damage threshold is W = 1.0025.
    let tau = 1.0 / (law.effective_scale * on_rate);
    let fraction = -(-threshold.powf(law.fit.beta)).exp_m1();
    let damage_per_period = period * on.fraction * on_rate;
    let cycles = (threshold / damage_per_period).floor();
    let residual_on_time = (threshold - cycles * damage_per_period) / on_rate;
    for (levels, expected_crossing) in [([on, off], 100.125), ([off, on], 100.625)] {
        let p = UseProfile {
            period: Some(period),
            ..profile(&levels, tau, 1.0)
        };
        let result = project_profile(&data, &p, fraction).expect("projects");
        let law = &result.laws[index(Law::OneOverE)];
        let wait = if levels[0] == off {
            off.fraction * period
        } else {
            0.0
        };
        let crossing = cycles * period + wait + residual_on_time;
        assert!(rel(crossing, expected_crossing) < 1e-12);
        assert!(rel(law.life, 100.25) < 1e-12);
        let bound = law.period_average_bound.unwrap() * law.life;
        assert!(rel(bound, 0.5) < 1e-12);
        assert!((crossing - law.life).abs() <= bound);
    }
}

#[test]
fn interval_is_the_joint_fit_uncertainty_through_the_combined_rate() {
    let s = draw(&cell(Law::OneOverE, 1.5, 100), 1);
    let data = observations(&s);
    let levels = [level(2.5, 0.3), level(3.5, 0.7)];
    let (tau, rho, f) = (2.0, 4.0, 0.05);
    let p = project_profile(&data, &profile(&levels, tau, rho), f).expect("projects");
    let fr: Vec<f64> = levels.iter().map(|l| l.fraction).collect();
    let ln_c = (-(-f).ln_1p() / rho).ln();
    for l in &p.laws {
        let x: Vec<f64> = s.voltage.iter().map(|&v| covariate(l.law, v)).collect();
        let xl: Vec<f64> = levels
            .iter()
            .map(|lv| covariate(l.law, lv.voltage))
            .collect();
        // Dimensionless slope c = b Δ, Δ the covariate span of the data.
        let delta = x.iter().copied().fold(f64::NEG_INFINITY, f64::max)
            - x.iter().copied().fold(f64::INFINITY, f64::min);
        // Centre this independent numerical check on the use levels. The
        // resulting variance must agree with the stress-centred calculation.
        let x_bar: f64 = fr.iter().zip(&xl).map(|(&a, &b)| a * b).sum();
        // ln t_F in the coordinates θ = (ln β, a_u, c), written here.
        let psi = |t: f64, a_u: f64, c: f64| -> f64 {
            let b = c / delta;
            let sum: f64 = fr
                .iter()
                .zip(&xl)
                .map(|(&fi, &xi)| fi * (-b * (xi - x_bar)).exp())
                .sum();
            tau.ln() + a_u + ln_c / t.exp() - sum.ln()
        };
        let ll = |t: f64, a_u: f64, c: f64| -> f64 {
            let b = c / delta;
            log_likelihood(&s.times, &s.censored, &x, t.exp(), a_u - b * x_bar, b)
        };
        let th = [
            l.fit.beta.ln(),
            l.fit.intercept + l.fit.slope * x_bar,
            l.fit.slope * delta,
        ];
        assert!(
            rel(psi(th[0], th[1], th[2]).exp(), l.life) < 1e-12,
            "{:?}",
            l.law
        );
        // Gradient of ln t_F by central differences.
        let h = 1.0e-6;
        let mut g = [0.0; 3];
        for (i, gi) in g.iter_mut().enumerate() {
            let (mut plus, mut minus) = (th, th);
            plus[i] += h;
            minus[i] -= h;
            *gi = (psi(plus[0], plus[1], plus[2]) - psi(minus[0], minus[1], minus[2])) / (2.0 * h);
        }
        // Observed information, the negative Hessian of the log-likelihood.
        let h2 = 3.0e-4;
        let mut info = [[0.0; 3]; 3];
        for i in 0..3 {
            for j in 0..3 {
                let at = |si: f64, sj: f64| {
                    let mut q = th;
                    q[i] += si * h2;
                    q[j] += sj * h2;
                    ll(q[0], q[1], q[2])
                };
                info[i][j] = -(at(1.0, 1.0) - at(1.0, -1.0) - at(-1.0, 1.0) + at(-1.0, -1.0))
                    / (4.0 * h2 * h2);
            }
        }
        let y = solve_spd(&g, |i, j| info[i][j], 0.0).expect("information is positive definite");
        let var: f64 = g.iter().zip(&y).map(|(a, b)| a * b).sum();
        let half = (l.interval.upper / l.interval.lower).ln() / (2.0 * Z_95);
        assert!(
            rel(half * half, var) < 1.0e-4,
            "{:?}: {} vs {var}",
            l.law,
            half * half
        );
        // The slope enters the combined rate: the third gradient component,
        // in the units of c, is Σ_i ω_i (x_i − x̄) with the rate weights
        // ω_i ∝ f_i exp(−b (x_i − x̄)) (module documentation), which is not
        // zero for two levels.
        let b = l.fit.slope;
        let w: Vec<f64> = fr
            .iter()
            .zip(&xl)
            .map(|(&fi, &xi)| fi * (-b * (xi - x_bar)).exp())
            .collect();
        let sw: f64 = w.iter().sum();
        let mean_d: f64 = w
            .iter()
            .zip(&xl)
            .map(|(&wi, &xi)| (wi / sw) * (xi - x_bar))
            .sum();
        assert!(
            (g[2] - mean_d / delta).abs() < 1e-7,
            "{:?}: {} vs {}",
            l.law,
            g[2],
            mean_d / delta
        );
        assert!(mean_d.abs() > 0.0);
    }
}

#[test]
fn candidates_agree_inside_the_data_and_refuse_one_number_far_from_it() {
    let f = 0.01;
    let s = draw(&cell(Law::OneOverE, 1.5, 100), 1);
    let data = observations(&s);
    let inside = [level(2.8, 0.5), level(3.2, 0.5)];
    let p = project_profile(&data, &profile(&inside, 1.0, 1.0), f).expect("projects");
    let Statement::Agree {
        law,
        life,
        low,
        high,
    } = p.statement
    else {
        panic!("laws should agree inside the data")
    };
    assert!(low <= life && life <= high && high / low <= SPREAD_FACTOR);
    // The statement's number is the best law's, a candidate; every
    // candidate life is inside the range, every life inside its interval.
    let best = p
        .laws
        .iter()
        .min_by(|a, b| a.delta_aic.total_cmp(&b.delta_aic))
        .unwrap();
    assert!(best.candidate);
    assert_eq!((best.law, best.life.to_bits()), (law, life.to_bits()));
    for l in &p.laws {
        assert_eq!(l.candidate, l.delta_aic <= CANDIDATE_DELTA_AIC);
        if l.candidate {
            assert!(low <= l.life && l.life <= high, "{:?}", l.law);
        }
        assert!(l.interval.lower < l.life && l.life < l.interval.upper);
    }
    let text = render_profile_projection(&p, &profile(&inside, 1.0, 1.0), f);
    assert!(
        text.starts_with("Use profile: 2.8000 V for 0.5000; 3.2000 V for 0.5000;\n"),
        "{text}"
    );
    assert!(text.contains("Projected life at F = 0.01"), "{text}");
    assert!(
        text.contains("| law | ΔAIC | status | effective scale |"),
        "{text}"
    );
    assert!(text.contains("Extrapolation:"), "{text}");
    assert!(text.contains("none (no period)"), "{text}");

    let far = draw(&cell(Law::PowerLaw, 1.05, 30), 3);
    let data = observations(&far);
    let outside = [level(1.0, 0.5), level(1.2, 0.5)];
    let p = project_profile(&data, &profile(&outside, 1.0, 1.0), f).expect("projects");
    let Statement::Disagree { lives, ratio } = &p.statement else {
        panic!("one number printed for diverging laws")
    };
    assert!(*ratio > SPREAD_FACTOR);
    assert_eq!(lives.len(), 4);
    assert!(p.laws.iter().all(|l| l.candidate));
    // The ratio is of the profile lives, which are not the lives at any
    // one voltage of the profile: the harmonic sum sits between them.
    for l in &p.laws {
        let single = |v: f64| {
            project_profile(&data, &profile(&[level(v, 1.0)], 1.0, 1.0), f)
                .expect("projects")
                .laws[index(l.law)]
            .life
        };
        let (a, b) = (single(1.0), single(1.2));
        let (lo, hi) = (a.min(b), a.max(b));
        assert!(
            l.life >= lo * (1.0 - 1e-12) && l.life <= hi * (1.0 + 1e-12),
            "{:?}: {} not in [{lo}, {hi}]",
            l.law,
            l.life
        );
    }
    let text = render_profile_projection(&p, &profile(&outside, 1.0, 1.0), f);
    assert!(
        text.contains("No single projected life at F = 0.01"),
        "{text}"
    );
    for name in ["E model", "1/E", "power law", "hydrogen release"] {
        assert!(text.contains(name), "{text}");
    }
}

#[test]
fn period_average_bound_is_the_sum_of_the_positive_excesses() {
    let s = draw(&cell(Law::PowerLaw, 1.5, 100), 2);
    let data = observations(&s);
    let (period, f) = (2.0e-3, 0.01);
    let levels = [level(3.0, 0.5), level(2.5, 0.25), level(0.0, 0.25)];
    let p = project_profile(
        &data,
        &UseProfile {
            period: Some(period),
            ..profile(&levels, 1.0, 1.0)
        },
        f,
    )
    .expect("projects");
    for l in &p.laws {
        // B = P Σ f_i (η_eff / η(V_i) − 1)₊ over the active levels.
        let eta = |v: f64| (l.fit.intercept + l.fit.slope * covariate(l.law, v)).exp();
        let b: f64 = [(3.0, 0.5), (2.5, 0.25)]
            .iter()
            .map(|&(v, fi)| fi * (l.effective_scale / eta(v) - 1.0).max(0.0))
            .sum::<f64>()
            * period;
        assert!(
            rel(l.period_average_bound.unwrap(), b / l.life) < 1e-12,
            "{:?}",
            l.law
        );
        // 3 V is the most stressing level, so its excess is positive and the
        // bound is positive.
        assert!(l.period_average_bound.unwrap() > 0.0);
    }
    // Without a period there is no bound.
    let q = project_profile(&data, &profile(&levels, 1.0, 1.0), f).expect("projects");
    assert!(q.laws.iter().all(|l| l.period_average_bound.is_none()));
}

#[test]
fn pulsed_stress_monte_carlo_agrees_at_every_duty_within_tolerance() {
    let cases = run_cases().expect("the validation runs");
    assert_eq!(cases.len(), CASES.len());
    assert!(
        cases.iter().filter(|c| c.case.duty < 1.0).count() >= 2,
        "two or more distinct partial duties"
    );
    let duties: Vec<f64> = cases.iter().map(|c| c.case.duty).collect();
    let distinct = duties
        .iter()
        .filter(|d| cases.iter().filter(|c| c.case.duty == **d).count() == 1)
        .count();
    assert!(distinct >= 2, "distinct duties: {duties:?}");
    for c in &cases {
        assert!(c.case.duty > 0.0 && c.case.duty < 1.0, "a partial duty");
        assert!(c.samples >= 1000);
        assert_eq!(c.seed, SEED_PULSED + c.index as u64);
        assert!(
            c.agrees,
            "{:?}: deviation {} > tolerance {}",
            c.case, c.deviation, c.tolerance
        );
        assert_eq!(c.agrees, c.deviation <= c.tolerance);
        // Many periods fit within the life: the period-average error is
        // small against the statistical tolerance.
        assert!(c.period_bound <= PERIOD_BOUND_MAX, "{}", c.period_bound);
        assert!(c.period_bound < 0.1 * c.tolerance);
        assert!(c.predicted.is_finite() && c.empirical.is_finite());
        assert!(c.fit_sd > 0.0 && c.empirical_sd > 0.0);
    }
    assert_block("pulsed", &render_pulsed(&cases));
}

#[test]
fn pulsed_validation_is_bit_identical_on_1_2_and_8_threads() {
    let out = assert_f64_bits_identical_across_threads(|| {
        run_cases()
            .expect("the validation runs")
            .iter()
            .flat_map(|c| {
                [
                    c.predicted,
                    c.interval.lower,
                    c.interval.upper,
                    c.empirical,
                    c.fit_sd,
                    c.empirical_sd,
                    c.period_bound,
                    c.deviation,
                    c.tolerance,
                ]
            })
            .collect::<Vec<_>>()
    });
    assert_eq!(out.len(), 9 * CASES.len());
}

/// Agreement in volts of a solved peak with its reference, from the bisection
/// tolerance of `1e-12 V` on each side.
const PEAK_TOL: f64 = 2.0e-12;

fn limit(m: MaxVoltage) -> f64 {
    match m {
        MaxVoltage::Limit(v) => v,
        MaxVoltage::NoLimit(why) => panic!("no limit: {why:?}"),
    }
}

fn assert_same_max(a: MaxVoltage, b: MaxVoltage, law: Law) {
    match (a, b) {
        (MaxVoltage::Limit(a), MaxVoltage::Limit(b)) => {
            assert!((a - b).abs() <= PEAK_TOL, "{law:?}: {a} vs {b}");
        }
        _ => assert_eq!(a, b, "{law:?}"),
    }
}

#[test]
fn max_voltage_of_one_level_and_an_on_off_wave_matches_dc() {
    let s = draw(&cell(Law::PowerLaw, 1.5, 100), 2);
    let data = observations(&s);
    let u = UseCondition {
        voltage: 2.0,
        temperature_factor: 3.0,
        area_ratio: 4.0,
    };
    // In-bracket, above the bracket's lives and below them.
    let mut finite = 0;
    for life in [1.0e3, 1.0e-300, 1.0e300] {
        let target = Target { life, ..TARGET };
        for duty in [1.0, 0.25] {
            // The level voltage sets no scale of the answer.
            for v in [0.7, 2.0] {
                let levels = [level(v, duty), level(0.0, 1.0 - duty), level(50.0, 0.0)];
                let p = profile(&levels, u.temperature_factor, u.area_ratio);
                let got = max_profile_voltage(&data, &p, &target).expect("solves");
                let dc_target = Target {
                    life: duty * life,
                    ..target
                };
                let dc = project(&data, &u, &dc_target).expect("projects");
                assert_eq!(got.len(), 4);
                for (g, d) in got.iter().zip(&dc.laws) {
                    assert_eq!((g.law, g.fit, g.candidate), (d.law, d.fit, d.candidate));
                    assert_eq!(g.delta_aic.to_bits(), d.delta_aic.to_bits());
                    assert_same_max(g.max_voltage, d.max_voltage, g.law);
                    finite += usize::from(matches!(g.max_voltage, MaxVoltage::Limit(_)));
                }
            }
        }
    }
    // Every law, both duties and both level voltages have an in-bracket case.
    assert_eq!(finite, 16);
}

#[test]
fn max_voltage_recovers_the_peak_of_two_active_levels() {
    let s = draw(&cell(Law::OneOverE, 1.5, 100), 1);
    let data = observations(&s);
    let (tau, rho, f, peak) = (2.0, 4.0, 0.05_f64, 3.2);
    let c = -(-f).ln_1p() / rho;
    // Peak 5 V as given, listed second; the other level at 0.8 of it.
    let levels = [level(4.0, 0.3), level(5.0, 0.2), level(0.0, 0.5)];
    let p = profile(&levels, tau, rho);
    // The same ratios at subnormal voltages require a scale larger than f64::MAX.
    let tiny = levels.map(|l| level(l.voltage * f64::from_bits(1), l.fraction));
    let fits = project_profile(&data, &p, f).expect("projects");
    for l in &fits.laws {
        let eta = |v: f64| (l.fit.intercept + l.fit.slope * covariate(l.law, v)).exp();
        let inverse = 0.3 / eta(0.8 * peak) + 0.2 / eta(peak);
        let target = Target {
            fraction: f,
            life: tau * c.powf(1.0 / l.fit.beta) / inverse,
        };
        for input in [&p, &profile(&tiny, tau, rho)] {
            let got = max_profile_voltage(&data, input, &target).expect("solves")[index(l.law)];
            let v = limit(got.max_voltage);
            assert!((v - peak).abs() <= PEAK_TOL, "{:?}: {v}", l.law);
        }
    }
}

#[test]
fn max_voltage_recovers_a_root_when_the_area_adjusted_hazard_underflows() {
    let s = draw(&cell(Law::PowerLaw, 1.5, 100), 2);
    let data = observations(&s);
    let levels = [level(3.0, 1.0)];
    let fraction = 1.0e-320;
    let area_ratio = 1.0e4_f64;
    let at_test_area = project_profile(&data, &profile(&levels, 1.0, 1.0), fraction)
        .expect("projects at test area");
    let p = profile(&levels, 1.0, area_ratio);
    let at_use_area = project_profile(&data, &p, fraction).expect("projects at use area");
    for law in &at_test_area.laws {
        // Apply the area factor to the lifetime, where it is representable.
        let life = law.life / area_ratio.powf(1.0 / law.fit.beta);
        let i = index(law.law);
        let projected = at_use_area.laws[i].life;
        assert!(
            rel(projected, life) < 1.0e-12,
            "{:?}: projected {projected}, expected {life}",
            law.law
        );
        let max = max_profile_voltage(&data, &p, &Target { fraction, life }).expect("solves");
        assert_same_max(max[i].max_voltage, MaxVoltage::Limit(3.0), law.law);
    }
}

#[test]
fn max_voltage_at_unit_scale_preserves_each_level() {
    let s = draw(&cell(Law::PowerLaw, 1.5, 100), 2);
    let data = observations(&s);
    let lo = s.voltage.iter().copied().fold(f64::INFINITY, f64::min) / BRACKET_FACTOR;
    // Dividing 0.376 V by this peak and multiplying back changes it by one ULP.
    let levels = [level(lo, 0.125), level(0.376, 0.875)];
    let p = profile(&levels, 1.0, 1.0);
    let lives = project_profile(&data, &p, TARGET.fraction).expect("projects");
    for l in lives.laws {
        let target = Target {
            life: l.life,
            ..TARGET
        };
        let got = max_profile_voltage(&data, &p, &target).expect("solves");
        assert_eq!(
            got[index(l.law)].max_voltage,
            MaxVoltage::Limit(lo),
            "{:?}",
            l.law
        );
    }
}

#[test]
fn max_voltage_bracket_ends_are_typed() {
    let s = draw(&cell(Law::PowerLaw, 1.5, 100), 2);
    let data = observations(&s);
    let v_min = s.voltage.iter().copied().fold(f64::INFINITY, f64::min);
    let v_max = s.voltage.iter().copied().fold(0.0, f64::max);
    let (lo, hi) = (v_min / BRACKET_FACTOR, v_max * BRACKET_FACTOR);
    let solve = |levels: &[Level], life: f64| {
        let target = Target { life, ..TARGET };
        max_profile_voltage(&data, &profile(levels, 1.0, 1.0), &target).expect("solves")
    };
    let two = |peak: f64| [level(peak, 0.4), level(0.5 * peak, 0.6)];
    for (end, at_end) in [
        (lo, MaxVoltage::Limit(lo)),
        (hi, MaxVoltage::NoLimit(NoLimit::BracketTop)),
    ] {
        let levels = two(end);
        let lives =
            project_profile(&data, &profile(&levels, 1.0, 1.0), TARGET.fraction).expect("projects");
        for l in &lives.laws {
            let solve_at = |life| solve(&levels, life)[index(l.law)].max_voltage;
            assert_eq!(solve_at(l.life), at_end, "{:?}", l.law);
            let below = solve_at(l.life.next_down());
            let above = solve_at(l.life.next_up());
            let interior = if end == lo {
                assert_eq!(
                    above,
                    MaxVoltage::NoLimit(NoLimit::BracketBottom),
                    "{:?}",
                    l.law
                );
                limit(below)
            } else {
                assert_eq!(
                    below,
                    MaxVoltage::NoLimit(NoLimit::BracketTop),
                    "{:?}",
                    l.law
                );
                limit(above)
            };
            assert!(lo < interior && interior < hi, "{:?}: {interior}", l.law);
            assert!(
                (interior - end).abs() <= PEAK_TOL,
                "{:?}: {interior}",
                l.law
            );
        }
    }
    for (life, why) in [
        (1.0e-300, NoLimit::BracketTop),
        (1.0e300, NoLimit::BracketBottom),
    ] {
        for l in solve(&two(2.0), life) {
            assert_eq!(l.max_voltage, MaxVoltage::NoLimit(why), "{:?}", l.law);
        }
    }
}

#[test]
fn max_voltage_of_lives_rising_with_voltage_is_typed() {
    let mut times = Vec::new();
    let mut voltage = Vec::new();
    for (v, k) in [(2.0, 1.0), (2.5, 10.0), (3.0, 100.0)] {
        for t in [0.5, 0.8, 1.0, 1.2, 1.5] {
            times.push(k * t);
            voltage.push(v);
        }
    }
    let censored = vec![false; times.len()];
    let data = Observations {
        times: &times,
        censored: &censored,
        voltage: &voltage,
    };
    let levels = [level(2.0, 0.5), level(3.0, 0.5)];
    let got = max_profile_voltage(&data, &profile(&levels, 1.0, 1.0), &TARGET).expect("solves");
    for l in got {
        let not_decreasing = MaxVoltage::NoLimit(NoLimit::NotDecreasing);
        assert_eq!(l.max_voltage, not_decreasing, "{:?}", l.law);
    }
}

#[test]
fn max_voltage_refuses_bad_arguments() {
    let s = draw(&cell(Law::PowerLaw, 1.5, 10), 0);
    let data = observations(&s);
    let one = [level(2.0, 1.0)];
    let off = [level(0.0, 1.0)];
    let refused = |levels: &[Level], fraction: f64, life: f64| {
        let target = Target { fraction, life };
        match max_profile_voltage(&data, &profile(levels, 1.0, 1.0), &target) {
            Err(ProjectionError::InvalidInput(m)) => m,
            other => panic!("{other:?}"),
        }
    };
    for life in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        assert_eq!(refused(&one, 0.01, life), "target life not positive");
    }
    for fraction in [0.0, 1.0, f64::NAN] {
        assert_eq!(refused(&one, fraction, 1.0), "fraction not in (0, 1)");
    }
    assert!(refused(&off, 0.01, 1.0).contains("no level adds damage"));
}

/// A level holding nearly the whole period has a damage share that rounds to
/// its time fraction; the bound must not cancel to zero with it (issue #870).
/// The quantile falls within the first level, held at 2.95 V, so the exact
/// profile life is the constant-voltage life there.
#[test]
fn period_bound_survives_a_dominant_level_whose_share_rounds_to_its_fraction() {
    let s = draw(&cell(Law::OneOverE, 1.5, 100), 1);
    let data = observations(&s);
    let rare = level(2.95, f64::EPSILON / 2.0);
    let main = level(3.0, 1.0 - f64::EPSILON / 2.0);
    let first =
        project_profile(&data, &profile(&[level(2.95, 1.0)], 1.0, 1.0), 0.01).expect("projects");
    // The first level outlasts the slowest law's life at 2.95 V.
    let period = 100.0 * first.laws.iter().map(|l| l.life).fold(0.0, f64::max) / rare.fraction;
    for levels in [[rare, main], [main, rare]] {
        let p = project_profile(
            &data,
            &UseProfile {
                period: Some(period),
                ..profile(&levels, 1.0, 1.0)
            },
            0.01,
        )
        .expect("projects");
        for (l, constant) in p.laws.iter().zip(&first.laws) {
            let exact = constant.life;
            assert!(exact < period * rare.fraction, "{:?}", l.law);
            let bound = l.period_average_bound.unwrap();
            let error = (exact - l.life).abs() / l.life;
            assert!(error > 0.1, "{:?}: {error}", l.law);
            assert!(bound >= error, "{:?}: {bound} < {error}", l.law);
            // B = P f (1 - f) (g_main - g_rare) / g_eff.
            let g = |v: f64| (-(l.fit.intercept + l.fit.slope * covariate(l.law, v))).exp();
            let b = period * rare.fraction * main.fraction * (g(3.0) - g(2.95))
                / (rare.fraction * g(2.95) + main.fraction * g(3.0));
            assert!(rel(bound * l.life, b) < 1e-12, "{:?}", l.law);
        }
    }
}

#[test]
fn profile_coverage_blocks_match_the_library_and_record_every_failed_cell() {
    let results = run_profile_study(REPLICATES);
    assert_eq!(results.len(), 2 * 27);
    assert_block("profile-summary", &render_profile_summary(&results));
    assert_block("profile-table", &render_profile_table(&results));
    // The pass rule, fixed before the run. One required cell fails it; it is
    // recorded here and in the report, not tuned away.
    let outside: Vec<_> = results
        .iter()
        .filter(|(_, r)| r.required() && !r.in_band())
        .map(|(p, r)| (p.name, r.cell.law, r.cell.ratio, r.cell.n, r.covered))
        .collect();
    assert_eq!(outside, [("A", Law::ThermochemicalE, 1.2, 30, 929)]);
}

#[test]
fn a_one_level_profile_reproduces_the_one_voltage_study() {
    let levels = [level(STUDY_USE_VOLTAGE, 1.0)];
    let dc = run_study(REPLICATES);
    assert_eq!(dc.len(), 27);
    for want in dc {
        let got = run_profile_cell(&want.cell, &levels, REPLICATES).expect("valid profile");
        // Covered, fit-error and failure counts.
        assert_eq!(got, want);
        assert_eq!(
            true_profile_life(want.cell.law, &levels).to_bits(),
            true_life(want.cell.law).to_bits()
        );
    }
}

#[test]
fn the_true_profile_life_is_the_harmonic_sum_of_the_scales() {
    for law in Law::ALL {
        // η(V) t_F-factor of each active level from the one-level case.
        let life = |v| true_profile_life(law, &[level(v, 1.0)]);
        for p in STUDY_PROFILES {
            let rate: f64 = p
                .levels
                .iter()
                .filter(|l| l.voltage > 0.0)
                .map(|l| l.fraction / life(l.voltage))
                .sum();
            assert!(rel(true_profile_life(law, p.levels), 1.0 / rate) < 1e-12);
            let active = p.levels.iter().filter(|l| l.voltage > 0.0).count();
            assert!(active >= 2);
        }
    }
}

#[test]
fn a_profile_study_cell_is_identical_on_1_2_and_8_threads() {
    let c = cell(Law::PowerLaw, 1.2, 30);
    let out = assert_f64_bits_identical_across_threads(|| {
        STUDY_PROFILES
            .iter()
            .flat_map(|p| {
                let r = run_profile_cell(&c, p.levels, 48).expect("valid profile");
                [f64::from(r.covered), f64::from(r.errors), r.failures as f64]
            })
            .collect()
    });
    assert_eq!(out.len(), 2 * 3);
}

#[test]
fn a_true_life_below_an_overflowing_scale_is_scored() {
    let levels = [level(0.175, 1.0)];
    // η = exp(44 (3 / 0.175 - 1)) exceeds f64; the life at F does not.
    let ln_want = 44.0 * (3.0 / 0.175 - 1.0) + (-(0.99_f64).ln()).ln() / 2.0;
    let truth = true_profile_life(Law::OneOverE, &levels);
    assert!(truth.is_finite(), "{truth}");
    assert!(rel(truth, ln_want.exp()) < 1e-10, "{truth}");

    let got = run_profile_cell(&cell(Law::OneOverE, 1.2, 30), &levels, REPLICATES).unwrap();
    assert_eq!((got.errors, got.covered), (0, 952));

    // A life beyond f64 cannot be scored.
    let lower = [level(0.17, 1.0)];
    assert!(true_profile_life(Law::OneOverE, &lower).is_infinite());
    assert!(matches!(
        run_profile_cell(&cell(Law::OneOverE, 1.2, 30), &lower, 1),
        Err(ProjectionError::InvalidInput(_))
    ));
}

#[test]
fn the_summary_describes_only_the_profiles_of_its_rows() {
    let results = run_profile_study(1);
    for (rows, shown, absent) in [
        (&results[..1], "Profile A:", "Profile B:"),
        (&results[27..28], "Profile B:", "Profile A:"),
    ] {
        let s = render_profile_summary(rows);
        assert!(s.contains(shown) && !s.contains(absent), "{s}");
    }
}
