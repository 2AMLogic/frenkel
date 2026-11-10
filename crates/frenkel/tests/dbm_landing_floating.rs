//! M7 floating third conductor (issue #365): the lattice floating constraint
//! against the capacitive divider, the charge it holds, the far-third limit
//! and thread-count determinism. Every input is test-only and `assumed`
//! (`docs/data-provenance.md`, row "`dbm_landing` inputs").

use frenkel::dbm::{run_with, DbmError, DbmOptions, Floating};
use frenkel::dbm_landing::{
    base_geometry, landing_spec, run_landing, LandingGeometry, CELL_EDGE, COUNTER, ORIGIN,
    PERMITTIVITY, THIRD,
};
use frenkel::numerics::stencil::{solve, solve_floating, Problem, Settings};
use frenkel::parameter::{unit, Parameter, Source};
use frenkel::testing::{assert_identical_across_threads, DEFAULT_THREAD_COUNTS};

fn p(v: f64, u: &'static str) -> Parameter {
    Parameter::new(v, u, Source::Assumed, None)
}

fn floating(q: f64) -> Option<Floating> {
    Some(Floating {
        conductor: THIRD as usize,
        charge: p(q, unit::CHARGE),
    })
}

fn options(q: f64) -> DbmOptions {
    DbmOptions {
        permittivity: Some(p(PERMITTIVITY, unit::PERMITTIVITY)),
        floating: floating(q),
        ..DbmOptions::default()
    }
}

/// The charge unit `eps h (V_O - V_C)` of the base geometry.
fn charge_unit() -> f64 {
    PERMITTIVITY * CELL_EDGE
}

#[test]
fn lattice_floating_potential_equals_the_capacitive_divider() {
    // No growth yet: the three conductors of the base geometry alone.
    let g = base_geometry();
    let spec = landing_spec(&g).unwrap();
    let n = spec.grid.cell_count();
    let ones = vec![1.0; n];
    let zeros = vec![0.0; n];
    let settings = Settings::default();
    let owner = |i: usize| {
        spec.conductors
            .iter()
            .position(|c| c.cells.contains(&(i as u32)))
    };
    let pins =
        |v: [f64; 3]| -> Vec<Option<f64>> { (0..n).map(|i| owner(i).map(|k| v[k])).collect() };
    // Charge on conductor `k`: face flux into the free cells.
    let charge_on = |u: &[f64], k: usize| -> f64 {
        let mut q = 0.0;
        for &c in &spec.conductors[k].cells {
            let c = c as usize;
            for j in spec.grid.neighbours(c) {
                if owner(j).is_none() {
                    q += u[c] - u[j];
                }
            }
        }
        q
    };
    let solve_fixed = |v: [f64; 3]| {
        let pinned = pins(v);
        solve(
            &spec.grid,
            &Problem {
                coefficient: &ones,
                shift: None,
                source: &zeros,
                pinned: &pinned,
            },
            None,
            settings,
        )
        .unwrap()
        .values
    };
    // C_FF: charge on T with T at 1 V and the others grounded. C_FD V_D:
    // charge on T with T grounded and O, C at their voltages.
    let c_ff = charge_on(&solve_fixed([0.0, 0.0, 1.0]), THIRD as usize);
    let q_drive = charge_on(&solve_fixed([g.v_origin, g.v_counter, 0.0]), THIRD as usize);
    let divider = -q_drive / c_ff;

    let pinned = pins([g.v_origin, g.v_counter, 123.0]);
    let sol = solve_floating(
        &spec.grid,
        &Problem {
            coefficient: &ones,
            shift: None,
            source: &zeros,
            pinned: &pinned,
        },
        &spec.conductors[THIRD as usize]
            .cells
            .iter()
            .map(|&c| c as usize)
            .collect::<Vec<_>>(),
        0.0,
        None,
        settings,
    )
    .unwrap();
    assert!(
        (sol.potential - divider).abs() < 1e-9,
        "{} vs {divider}",
        sol.potential
    );
    assert!(sol.potential > g.v_counter && sol.potential < g.v_origin);
    // The lattice analogue of the divider is a proper potential: it sits
    // between the electrodes and the solved charge on T is zero.
    assert!(charge_on(&sol.solution.values, THIRD as usize).abs() < 1e-9);
}

#[test]
fn the_floating_conductor_holds_its_charge_along_a_run() {
    let g = LandingGeometry {
        third_charge: Some(0.0),
        ..base_geometry()
    };
    let spec = landing_spec(&g).unwrap();
    for q_units in [0.0, 1.5, -1.5] {
        let q = q_units * charge_unit();
        let r = run_with(&spec, &options(q), 365_001, 0).unwrap();
        assert!(r.steps >= 1);
        let held = r.terminal_charge[THIRD as usize];
        assert!(
            (held - q).abs() <= 1e-6 * charge_unit(),
            "Q3 {q}: terminal charge {held}"
        );
        // The path is the origin's, the counter takes the opposite sign.
        assert!(r.terminal_charge[ORIGIN as usize] != 0.0);
        assert!(r.terminal_charge[COUNTER as usize] != 0.0);
    }
}

#[test]
fn a_far_floating_third_conductor_recovers_the_two_electrode_outcome() {
    let g = LandingGeometry {
        dx: 28,
        third_charge: Some(0.0),
        ..base_geometry()
    };
    let runs = 100;
    let r = run_landing(&g, 365_010, runs).unwrap();
    assert_eq!(r.third.successes, 0);
    assert_eq!(r.counter_only.successes, runs);
    assert_eq!(r.estimate, None);
}

#[test]
fn a_floating_conductor_attracts_less_than_a_grounded_one() {
    // A floating conductor takes a potential between the electrodes, so its
    // field to the origin is weaker than a grounded conductor's.
    let near = LandingGeometry {
        dx: 4,
        dy: 1,
        ..base_geometry()
    };
    let grounded = run_landing(&near, 365_020, 100).unwrap();
    let floating = run_landing(
        &LandingGeometry {
            third_charge: Some(0.0),
            ..near
        },
        365_020,
        100,
    )
    .unwrap();
    assert!(floating.third.successes < grounded.third.successes);
}

#[test]
fn invalid_floating_inputs_are_refused() {
    let spec = landing_spec(&base_geometry()).unwrap();
    let run = |o: DbmOptions| run_with(&spec, &o, 0, 0).unwrap_err();
    assert_eq!(
        run(DbmOptions {
            floating: Some(Floating {
                conductor: ORIGIN as usize,
                charge: p(0.0, unit::CHARGE),
            }),
            ..options(0.0)
        }),
        DbmError::InvalidFloatingConductor { conductor: 0 }
    );
    assert_eq!(
        run(DbmOptions {
            permittivity: None,
            ..options(1e-20)
        }),
        DbmError::FloatingChargeNeedsPermittivity
    );
}

#[test]
fn floating_results_are_bit_identical_on_1_2_and_8_threads() {
    assert_identical_across_threads(&DEFAULT_THREAD_COUNTS, || {
        let g = LandingGeometry {
            dx: 8,
            third_charge: Some(0.0),
            ..base_geometry()
        };
        format!("{:?}", run_landing(&g, 365_030, 24).unwrap())
    });
}

#[test]
fn a_floating_conductor_next_to_the_counter_electrode_holds_its_charge() {
    let g = LandingGeometry {
        dy: 7,
        dx: 4,
        third_charge: Some(0.0),
        ..base_geometry()
    };
    let spec = landing_spec(&g).unwrap();
    let r = run_with(&spec, &options(0.0), 365_040, 0).unwrap();
    assert!(r.steps >= 1);
    assert!(r.terminal_charge[THIRD as usize].abs() <= 1e-6 * charge_unit());
}
