//! Coupled capacitive-discharge and spatial transient heat-field tests
//! (`frenkel::compliance::discharge_thermal*`,
//! `frenkel::thermal::field::ThermalTransient`, issue #751).
//!
//! References are the discrete backward-Euler finite-volume conservation law
//! (Patankar 1980, chapter 4 \[textbook\]), the adiabatic calorimetry limit
//! `Delta T = Delta E / (rho c V)` \[textbook\], and `HeatField::steady` on the
//! same grid and power density. Every circuit input is illustrative
//! (`Source::Assumed`); thermal conductivities cite Palumbo et al. 2014 Table I.

mod common;

use common::p;
use frenkel::compliance::{
    continue_discharge_spot_thermal_with, continue_discharge_thermal_with, discharge,
    discharge_spot_thermal_with, discharge_spot_with, discharge_thermal, discharge_thermal_with,
    CoupledError, CoupledState, ThermalCoupling,
};
use frenkel::conduction::post_breakdown::{BarrierTable, PathBarrierSpot};
use frenkel::constants::ELEMENTARY_CHARGE;
use frenkel::growth::{GrowthLaw, SpotHeating, ValidityLimits};
use frenkel::numerics::stencil::{Grid, StencilError};
use frenkel::parameter::{unit, Parameter, Source};
use frenkel::stress::capacitive::{CapacitiveSource, CAPACITANCE_UNIT, INDUCTANCE_UNIT};
use frenkel::testing::{assert_f64_bits_identical_across_threads, rel_err_ref};
use frenkel::thermal::field::{
    diffusion_time, Cell, HeatField, HeatFieldError, Material, ThermalTransient,
};

const PALUMBO_2014: &str = "doi:10.1063/1.4882116";
const KAPPA_SIO2: Parameter = Parameter::new(
    1.4,
    unit::THERMAL_CONDUCTIVITY,
    Source::Citation(PALUMBO_2014),
    None,
);
const KAPPA_AL2O3: Parameter = Parameter::new(
    30.0,
    unit::THERMAL_CONDUCTIVITY,
    Source::Citation(PALUMBO_2014),
    None,
);
const KAPPA_HFO2: Parameter = Parameter::new(
    1.1,
    unit::THERMAL_CONDUCTIVITY,
    Source::Citation(PALUMBO_2014),
    None,
);

const Q: f64 = ELEMENTARY_CHARGE.value();
const KB: f64 = 1.380_649e-23;
const T0: f64 = 300.0;
const T_OX: f64 = 2.0e-9;

struct MultiMaterialFixture {
    field: HeatField,
    initial: Vec<f64>,
    spot_cells: Vec<usize>,
    series_cells: Vec<usize>,
    adjacent_cells: Vec<usize>,
    sink_cell: usize,
}

fn multi_material_fixture(h: f64) -> MultiMaterialFixture {
    let sio2 = Material::new(
        KAPPA_SIO2,
        Parameter::assumed(2.0e6, unit::VOLUMETRIC_HEAT_CAPACITY),
    )
    .unwrap();
    let al2o3 = Material::new(
        KAPPA_AL2O3,
        Parameter::assumed(3.0e6, unit::VOLUMETRIC_HEAT_CAPACITY),
    )
    .unwrap();
    let hfo2 = Material::new(
        KAPPA_HFO2,
        Parameter::assumed(2.5e6, unit::VOLUMETRIC_HEAT_CAPACITY),
    )
    .unwrap();

    let (nx, ny, nz) = (5, 5, 7);
    let grid = Grid::new(nx, ny, nz, h).unwrap();
    let cells = (0..grid.cell_count())
        .map(|i| {
            let (_, _, z) = grid.coords(i);
            match z {
                0 | 6 => Cell::Sink(T0),
                1 | 2 => Cell::Medium(0),
                3 | 4 => Cell::Medium(1),
                5 => Cell::Medium(2),
                _ => unreachable!(),
            }
        })
        .collect();
    let field = HeatField::new(grid, vec![sio2, al2o3, hfo2], cells).unwrap();
    let initial = vec![T0; grid.cell_count()];
    let spot_cells = vec![grid.index(2, 2, 1).unwrap(), grid.index(2, 2, 2).unwrap()];
    let series_cells = vec![grid.index(2, 2, 3).unwrap(), grid.index(2, 2, 4).unwrap()];
    let mut adjacent_cells = Vec::new();
    for y in 1..=3 {
        for x in 1..=3 {
            adjacent_cells.push(grid.index(x, y, 5).unwrap());
        }
    }
    let sink_cell = grid.index(2, 2, 0).unwrap();
    MultiMaterialFixture {
        field,
        initial,
        spot_cells,
        series_cells,
        adjacent_cells,
        sink_cell,
    }
}

fn source(c: f64, v0: f64, r: f64, l: f64) -> CapacitiveSource {
    CapacitiveSource::new(
        p(c, CAPACITANCE_UNIT),
        p(v0, unit::VOLTAGE),
        p(r, unit::RESISTANCE),
        p(l, INDUCTANCE_UNIT),
        None,
    )
    .unwrap()
}

fn fast_law() -> GrowthLaw {
    let e_a = 0.5 * Q;
    let d0 = 1.0e-8 * (e_a / (KB * 1000.0)).exp();
    GrowthLaw::new(p(d0, "m^2/s"), p(e_a, "J"), p(1.0, "1"), T_OX).unwrap()
}

fn heating() -> SpotHeating {
    SpotHeating::new(T0, 2.0e6, p(0.5, "1")).unwrap()
}

fn limits() -> ValidityLimits {
    ValidityLimits::new(1500.0, 1.0e-2, 1.0e-9).unwrap()
}

fn region_max(field_t: &[f64], cells: &[usize]) -> f64 {
    cells
        .iter()
        .map(|&c| field_t[c])
        .fold(f64::NEG_INFINITY, f64::max)
}

#[test]
fn multi_material_coupled_discharge_conserves_thermal_energy_and_tracks_peaks() {
    let fx = multi_material_fixture(5.0e-9);
    let src = source(5.0e-15, 2.0, 2.0e3, 0.0);
    let law = fast_law();
    let hot = heating();
    let lim = limits();
    let g_bd0 = 2.0e-4;
    let dt = 1.0e-12;
    let steps = 400;

    let regions: [&[usize]; 3] = [&fx.spot_cells, &fx.series_cells, &fx.adjacent_cells];
    let coupling = ThermalCoupling {
        field: &fx.field,
        initial: &fx.initial,
        spot_cells: &fx.spot_cells,
        series_cells: &fx.series_cells,
        regions: &regions,
    };

    let uncoupled = discharge(&src, &law, &hot, g_bd0, dt, steps, &lim).unwrap();
    let coupled = discharge_thermal(&src, &law, &hot, g_bd0, dt, steps, &lim, &coupling).unwrap();

    assert_eq!(coupled.discharge, uncoupled);
    assert!(coupled.discharge.initial_energy > 0.0);
    assert!(
        coupled.discharge.end.g_bd > g_bd0,
        "spot should grow during the discharge"
    );

    assert!(coupled.spot_energy > 0.0);
    assert!(coupled.series_energy > 0.0);
    assert!(rel_err_ref(coupled.spot_energy, coupled.discharge.delivered_energy) < 1e-13);
    assert!(rel_err_ref(coupled.series_energy, coupled.discharge.series_dissipation) < 1e-13);

    // Reconstruct storage independently from the rounded kelvin output.
    let stored_check = fx
        .field
        .stored_energy_change(&fx.initial, &coupled.final_temperature)
        .unwrap();
    assert!(
        coupled.thermal_balance.sink_energy > 0.0,
        "heat must reach the fixed-temperature sinks"
    );
    let rel_res = coupled.relative_thermal_energy_residual().unwrap();
    assert!(
        rel_res < 1e-10,
        "thermal energy conservation residual {rel_res:e} exceeded 1e-10"
    );
    let direct_residual = ((coupled.discharge.delivered_energy
        + coupled.discharge.series_dissipation)
        - (stored_check + coupled.thermal_balance.sink_energy))
        .abs()
        / coupled.discharge.initial_energy;
    assert!(
        direct_residual < 1e-10,
        "direct residual {direct_residual:e} exceeded 1e-10"
    );

    assert_eq!(coupled.region_peaks.len(), 3);
    for (idx, region) in regions.iter().enumerate() {
        let peak = coupled.region_peaks[idx];
        let final_max = region_max(&coupled.final_temperature, region);
        assert!(peak > T0, "region {idx} peak {peak} must exceed T0");
        assert!(
            peak > final_max,
            "region {idx} peak {peak} should exceed cooled final max {final_max}"
        );
    }
    assert_eq!(coupled.final_temperature[fx.sink_cell], T0);
}

#[test]
fn coupled_discharge_with_barrier_leakage_and_continuation_conserves_energy() {
    let fx = multi_material_fixture(5.0e-9);
    let barrier = BarrierTable::new(
        vec![(-4.0, -8.0e-3), (0.0, 0.0), (4.0, 8.0e-3)],
        "assumed: synthetic linear 500 ohm barrier for coupled thermal test",
        0.0,
    )
    .unwrap();
    let spot = PathBarrierSpot::new(500.0, Some(barrier)).unwrap();
    let g_parallel = 5.0e-4;
    let src = source(5.0e-15, 2.0, 1.0e3, 5.0e-8);
    let law = fast_law();
    let hot = heating();
    let lim = limits();
    let dt = 5.0e-13;
    let steps = 120;

    let regions: [&[usize]; 3] = [&fx.spot_cells, &fx.series_cells, &fx.adjacent_cells];
    let coupling = ThermalCoupling {
        field: &fx.field,
        initial: &fx.initial,
        spot_cells: &fx.spot_cells,
        series_cells: &fx.series_cells,
        regions: &regions,
    };

    let uncoupled = discharge_spot_with(
        &src,
        |t, v| law.alpha(t, v),
        &hot,
        &spot,
        g_parallel,
        dt,
        steps,
        &lim,
    )
    .unwrap();
    let coupled = discharge_spot_thermal_with(
        &src,
        |t, v| law.alpha(t, v),
        &hot,
        &spot,
        g_parallel,
        dt,
        steps,
        &lim,
        &coupling,
    )
    .unwrap();
    assert_eq!(coupled.discharge, uncoupled);

    let path_only_approx: f64 = coupled
        .discharge
        .trajectory
        .samples
        .windows(2)
        .map(|w| 0.5 * (w[0].v_spot * w[0].i_bd + w[1].v_spot * w[1].i_bd) * (w[1].t - w[0].t))
        .sum();
    assert!(coupled.spot_energy > path_only_approx);
    assert!(rel_err_ref(coupled.spot_energy, coupled.discharge.delivered_energy) < 1e-13);
    assert!(coupled.relative_thermal_energy_residual().unwrap() < 1e-10);

    let split = 50;
    let seg1 = discharge_spot_thermal_with(
        &src,
        |t, v| law.alpha(t, v),
        &hot,
        &spot,
        g_parallel,
        dt,
        split,
        &lim,
        &coupling,
    )
    .unwrap();
    let seg2 = continue_discharge_spot_thermal_with(
        &seg1.discharge.end,
        &src,
        |t, v| law.alpha(t, v),
        &hot,
        &spot,
        g_parallel,
        dt,
        steps - split,
        &lim,
        coupling.resume_from(&seg1),
    )
    .unwrap();
    for (a, b) in seg2
        .final_temperature
        .iter()
        .zip(&coupled.final_temperature)
    {
        assert!((a - b).abs() < 1e-10 * a.abs().max(1.0), "{a} vs {b}");
    }
    for r in 0..regions.len() {
        let joined_peak = seg1.region_peaks[r].max(seg2.region_peaks[r]);
        assert!(
            (joined_peak - coupled.region_peaks[r]).abs() < 1e-10 * joined_peak,
            "region {r}: {joined_peak} vs {}",
            coupled.region_peaks[r]
        );
    }

    let ohmic_start = CoupledState::charged(2.0e-4, 2.0).unwrap();
    let ohmic_cont = continue_discharge_thermal_with(
        &ohmic_start,
        &source(5.0e-15, 2.0, 2.0e3, 0.0),
        |t, v| law.alpha(t, v),
        &hot,
        dt,
        80,
        &lim,
        &coupling,
    )
    .unwrap();
    assert!(ohmic_cont.relative_thermal_energy_residual().unwrap() < 1e-10);

    let zero_drive = CoupledState::charged(2.0e-4, 0.0).unwrap();
    let zero_cont = continue_discharge_thermal_with(
        &zero_drive,
        &source(5.0e-15, 2.0, 2.0e3, 0.0),
        |t, v| law.alpha(t, v),
        &hot,
        dt,
        10,
        &lim,
        &coupling,
    )
    .unwrap();
    assert_eq!(zero_cont.relative_thermal_energy_residual(), None);
    assert_eq!(zero_cont.thermal_energy_residual(), 0.0);
    assert_eq!(zero_cont.final_temperature, fx.initial);
}

#[test]
fn small_discharge_heating_is_independent_of_prior_energy_counters() {
    let fx = multi_material_fixture(5.0e-9);
    let src = source(5.0e-15, 2.0e-3, 2.0e3, 0.0);
    let regions: [&[usize]; 1] = [&fx.spot_cells];
    let coupling = ThermalCoupling {
        field: &fx.field,
        initial: &fx.initial,
        spot_cells: &fx.spot_cells,
        series_cells: &fx.series_cells,
        regions: &regions,
    };
    let start = CoupledState::charged(2.0e-4, 2.0e-3).unwrap();
    for (dt, steps) in [(1.0e-15, 10_000), (1.0e-14, 4000)] {
        let run = |s: &CoupledState| {
            continue_discharge_thermal_with(
                s,
                &src,
                |_, _| Ok(0.0),
                &heating(),
                dt,
                steps,
                &limits(),
                &coupling,
            )
            .unwrap()
        };
        let fresh = run(&start);
        let prior = CoupledState {
            delivered: 1.0e-8,
            series: 1.0e-8,
            ..start
        };
        let continued = run(&prior);
        assert!(fresh.spot_energy > 0.0 && fresh.series_energy > 0.0);
        assert!(fresh.region_peaks[0] > T0);
        assert_eq!(continued.spot_energy, fresh.spot_energy);
        assert_eq!(continued.series_energy, fresh.series_energy);
        assert_eq!(continued.final_temperature, fresh.final_temperature);
        assert_eq!(continued.region_peaks, fresh.region_peaks);
        assert_eq!(continued.thermal_balance, fresh.thermal_balance);
        assert_eq!(continued.discharge.delivered_energy, fresh.spot_energy);
        assert_eq!(continued.discharge.series_dissipation, fresh.series_energy);
        assert_eq!(
            continued.discharge.end.delivered,
            prior.delivered + fresh.spot_energy
        );
        assert_eq!(
            continued.discharge.end.series,
            prior.series + fresh.series_energy
        );
        let released = fresh.discharge.initial_energy - fresh.discharge.remaining_energy;
        assert!(rel_err_ref(fresh.spot_energy + fresh.series_energy, released) < 1e-10);
        let residual = continued.relative_thermal_energy_residual().unwrap();
        assert!(
            residual < 1e-10,
            "relative thermal energy residual {residual:e}"
        );
    }
}

#[test]
fn restart_preserves_heat_across_the_segment_boundary() {
    let material = Material::new(KAPPA_SIO2, p(2.0e6, unit::VOLUMETRIC_HEAT_CAPACITY)).unwrap();
    let field = HeatField::new(
        Grid::new(2, 1, 1, 20.0e-9).unwrap(),
        vec![material],
        vec![Cell::Medium(0), Cell::Sink(T0)],
    )
    .unwrap();
    let coupling = ThermalCoupling {
        field: &field,
        initial: &[T0; 2],
        spot_cells: &[0],
        series_cells: &[],
        regions: &[&[0]],
    };
    let src = source(5.0e-15, 2.0e-4, 0.0, 0.0);
    let g = 2.0e-4;
    let spot = PathBarrierSpot::new(1.0 / g, None).unwrap();
    let dt = 1.0e-12;
    let fixed = |_, _| Ok(0.0);
    let run = |steps| {
        discharge_thermal_with(&src, fixed, &heating(), g, dt, steps, &limits(), &coupling).unwrap()
    };
    let steps = 20_000;
    let split = 100;
    let whole = run(steps);
    let first = run(split);
    assert!(whole.relative_thermal_energy_residual().unwrap() < 1e-10);
    assert!(first.thermal_balance.stored_energy_change > 0.0);
    let resumed = coupling.resume_from(&first);
    let start = &first.discharge.end;
    let ohmic = continue_discharge_thermal_with(
        start,
        &src,
        fixed,
        &heating(),
        dt,
        steps - split,
        &limits(),
        resumed,
    )
    .unwrap();
    // A zero-step handoff must carry the state while booking zero energy.
    let handoff =
        continue_discharge_thermal_with(start, &src, fixed, &heating(), dt, 0, &limits(), resumed)
            .unwrap();
    assert_eq!(handoff.thermal_balance.stored_energy_change, 0.0);
    assert_eq!(handoff.thermal_balance.deposited, 0.0);
    assert_eq!(handoff.thermal_balance.sink_energy, 0.0);
    let path = continue_discharge_spot_thermal_with(
        &handoff.discharge.end,
        &src,
        fixed,
        &heating(),
        &spot,
        0.0,
        dt,
        steps - split,
        &limits(),
        coupling.resume_from(&handoff),
    )
    .unwrap();
    for (driver, second) in [("ohmic", &ohmic), ("path", &path)] {
        assert_eq!(second.final_temperature, whole.final_temperature);
        // After this cooldown the cell has returned to ambient. Compute the
        // joined balance from its endpoints independently of the segment reports.
        assert_eq!(second.final_temperature, coupling.initial);
        let deposited = first.discharge.delivered_energy + second.discharge.delivered_energy;
        let sink = first.thermal_balance.sink_energy + second.thermal_balance.sink_energy;
        let scale = whole.discharge.initial_energy;
        assert!((deposited - whole.discharge.delivered_energy).abs() / scale < 1e-10);
        let joined_residual = (deposited - sink).abs() / scale;
        println!("{driver} restart relative residual {joined_residual:e}");
        assert!(
            joined_residual < 1e-10,
            "joined residual {joined_residual:e}"
        );
        let stored = first.thermal_balance.stored_energy_change
            + second.thermal_balance.stored_energy_change;
        assert!((stored - whole.thermal_balance.stored_energy_change).abs() / scale < 1e-10);
    }
}

#[test]
fn warm_initial_field_conserves_energy_during_a_small_discharge() {
    let mut fx = multi_material_fixture(5.0e-9);
    fx.initial[fx.spot_cells[0]] = 350.0;
    let coupling = ThermalCoupling {
        field: &fx.field,
        initial: &fx.initial,
        spot_cells: &fx.spot_cells,
        series_cells: &fx.series_cells,
        regions: &[&fx.spot_cells],
    };
    let result = discharge_thermal_with(
        &source(5.0e-15, 2.0e-3, 2.0e3, 0.0),
        |_, _| Ok(0.0),
        &heating(),
        2.0e-4,
        1.0e-13,
        400,
        &limits(),
        &coupling,
    )
    .unwrap();
    assert!(result.thermal_balance.stored_energy_change < 0.0);
    let residual = result.relative_thermal_energy_residual().unwrap();
    println!("warm-start relative residual {residual:e}");
    assert!(residual < 1e-10, "warm-start residual {residual:e}");
}

#[test]
fn warm_film_cooling_over_a_long_run_conserves_energy() {
    // Every medium cell starts warm while the sinks stay at ambient, so the
    // stored and conducted energies nearly cancel over 10,000 steps.
    let mut fx = multi_material_fixture(5.0e-9);
    let grid = fx.field.grid();
    for (i, t) in fx.initial.iter_mut().enumerate() {
        let (_, _, z) = grid.coords(i);
        if (1..=5).contains(&z) {
            *t = 350.0;
        }
    }
    let coupling = ThermalCoupling {
        field: &fx.field,
        initial: &fx.initial,
        spot_cells: &fx.spot_cells,
        series_cells: &fx.series_cells,
        regions: &[&fx.spot_cells],
    };
    let result = discharge_thermal_with(
        &source(5.0e-15, 2.0e-3, 2.0e3, 0.0),
        |_, _| Ok(0.0),
        &heating(),
        2.0e-4,
        1.0e-13,
        10_000,
        &limits(),
        &coupling,
    )
    .unwrap();
    assert!(result.thermal_balance.stored_energy_change < 0.0);
    let residual = result.relative_thermal_energy_residual().unwrap();
    assert!(residual < 1e-10, "warm-film residual {residual:e}");
}

#[test]
fn sub_ulp_heat_deposits_accumulate_and_conduct_to_sinks() {
    let h: f64 = 100.0e-9;
    let rho_c = 2.0e6;
    let material = Material::new(KAPPA_SIO2, p(rho_c, unit::VOLUMETRIC_HEAT_CAPACITY)).unwrap();
    let capacity = rho_c * h.powi(3);
    let dt = 1.0e-15;
    let power = 4.0e-14;
    let energy = power * dt;
    let insulated = HeatField::new(
        Grid::new(1, 1, 1, h).unwrap(),
        vec![material],
        vec![Cell::Medium(0)],
    )
    .unwrap();
    let mut tr = ThermalTransient::new(&insulated, &[T0], &[&[0]], &[&[0]]).unwrap();
    for _ in 0..1000 {
        tr.step_powers(dt, &[power]).unwrap();
    }
    let deposited = 1000.0 * energy;
    assert_eq!(tr.temperature()[0], T0 + deposited / capacity);
    assert_eq!(tr.region_peaks(), tr.temperature());
    assert!(rel_err_ref(tr.balance().stored_energy_change, deposited) < 1e-12);
    assert_eq!(tr.balance().sink_energy, 0.0);

    // A fixed sink conducts even before the first rise rounds to a new kelvin value.
    let cooled = HeatField::new(
        Grid::new(2, 1, 1, h).unwrap(),
        vec![material],
        vec![Cell::Medium(0), Cell::Sink(T0)],
    )
    .unwrap();
    let mut tr = ThermalTransient::new(&cooled, &[T0; 2], &[&[0]], &[]).unwrap();
    tr.step_energies(dt, &[energy]).unwrap();
    let conductance = KAPPA_SIO2.value() * h;
    let rise = energy / (capacity + dt * conductance);
    assert_eq!(tr.temperature(), &[T0; 2]);
    assert!(rel_err_ref(tr.balance().sink_energy, dt * conductance * rise) < 1e-12);
    assert!(rel_err_ref(tr.balance().stored_energy_change, capacity * rise) < 1e-12);
}

#[test]
fn sub_picosecond_steps_match_adiabatic_calorimetry_limit() {
    let h = 10.0e-9;
    let vol = h * h * h;
    let rho_c_spot = 2.0e6;
    let rho_c_series = 2.5e6;
    let sio2 = Material::new(
        KAPPA_SIO2,
        Parameter::assumed(rho_c_spot, unit::VOLUMETRIC_HEAT_CAPACITY),
    )
    .unwrap();
    let hfo2 = Material::new(
        KAPPA_HFO2,
        Parameter::assumed(rho_c_series, unit::VOLUMETRIC_HEAT_CAPACITY),
    )
    .unwrap();
    let grid = Grid::new(5, 5, 7, h).unwrap();
    let cells = (0..grid.cell_count())
        .map(|i| {
            let (_, _, z) = grid.coords(i);
            match z {
                0 | 6 => Cell::Sink(T0),
                1..=3 => Cell::Medium(0),
                4..=5 => Cell::Medium(1),
                _ => unreachable!(),
            }
        })
        .collect();
    let field = HeatField::new(grid, vec![sio2, hfo2], cells).unwrap();
    let initial = vec![T0; grid.cell_count()];
    let spot_cell = grid.index(2, 2, 2).unwrap();
    let series_cell = grid.index(2, 2, 4).unwrap();
    let spot_cells = [spot_cell];
    let series_cells = [series_cell];
    let regions: [&[usize]; 2] = [&spot_cells, &series_cells];
    let coupling = ThermalCoupling {
        field: &field,
        initial: &initial,
        spot_cells: &spot_cells,
        series_cells: &series_cells,
        regions: &regions,
    };

    let src = source(1.0e-12, 2.0, 200.0, 0.0);
    let hot = heating();
    let lim = limits();
    let g_spot = 1.0 / 300.0;

    let run = |dt: f64| {
        discharge_thermal_with(&src, |_, _| Ok(0.0), &hot, g_spot, dt, 1, &lim, &coupling).unwrap()
    };

    let coarse = run(1.0e-14);
    let fine = run(1.0e-15);

    let spot_err_coarse = rel_err_ref(
        coarse.final_temperature[spot_cell] - T0,
        coarse.spot_energy / (rho_c_spot * vol),
    );
    let spot_err_fine = rel_err_ref(
        fine.final_temperature[spot_cell] - T0,
        fine.spot_energy / (rho_c_spot * vol),
    );
    let series_err_fine = rel_err_ref(
        fine.final_temperature[series_cell] - T0,
        fine.series_energy / (rho_c_series * vol),
    );

    assert!(
        spot_err_coarse < 1e-3,
        "10 fs spot adiabatic error {spot_err_coarse:e}"
    );
    assert!(
        spot_err_fine < 1e-4,
        "1 fs spot adiabatic error {spot_err_fine:e}"
    );
    assert!(
        series_err_fine < 1e-4,
        "1 fs series adiabatic error {series_err_fine:e}"
    );
    assert!(
        spot_err_fine < spot_err_coarse / 5.0,
        "adiabatic error must shrink as dt shrinks: {spot_err_fine:e} vs {spot_err_coarse:e}"
    );
    assert!(coarse.relative_thermal_energy_residual().unwrap() < 1e-10);
    assert!(fine.relative_thermal_energy_residual().unwrap() < 1e-10);
}

#[test]
fn sustained_constant_power_converges_to_steady_state() {
    let fx = multi_material_fixture(5.0e-9);
    let regions: [&[usize]; 3] = [&fx.spot_cells, &fx.series_cells, &fx.adjacent_cells];

    let p_spot = 4.0e-4;
    let p_series = 1.6e-4;
    let mut transient = ThermalTransient::new(
        &fx.field,
        &fx.initial,
        &[&fx.spot_cells, &fx.series_cells],
        &regions,
    )
    .unwrap();
    let q = transient.power_density(&[p_spot, p_series]).unwrap();
    let steady = fx.field.steady(&q).unwrap();

    let l = 6.0 * fx.field.grid().spacing();
    let t_diff = diffusion_time(l, KAPPA_HFO2.value(), 2.5e6).unwrap();
    for _ in 0..40 {
        transient.step_powers(t_diff, &[p_spot, p_series]).unwrap();
    }
    for (i, (&got, &want)) in transient.temperature().iter().zip(&steady).enumerate() {
        assert!(
            (got - want).abs() <= 1e-9 * (want - T0).max(1.0),
            "cell {i}: {got} vs {want}"
        );
    }
    for (r, region) in regions.iter().enumerate() {
        let steady_peak = region_max(&steady, region);
        assert!(
            (transient.region_peaks()[r] - steady_peak).abs() <= 1e-9 * (steady_peak - T0),
            "region {r} peak {} vs steady {steady_peak}",
            transient.region_peaks()[r]
        );
    }
    let bal = transient.balance();
    assert!(bal.residual().abs() / bal.deposited < 1e-10);

    let r_series = 200.0;
    let r_spot = 500.0;
    let v0 = 2.0;
    let i_const = v0 / (r_series + r_spot);
    let p_spot_const = i_const * i_const * r_spot;
    let p_series_const = i_const * i_const * r_series;
    let q_const = transient
        .power_density(&[p_spot_const, p_series_const])
        .unwrap();
    let steady_const = fx.field.steady(&q_const).unwrap();

    let huge_cap = source(1.0, v0, r_series, 0.0);
    let coupling = ThermalCoupling {
        field: &fx.field,
        initial: &fx.initial,
        spot_cells: &fx.spot_cells,
        series_cells: &fx.series_cells,
        regions: &regions,
    };
    let coupled = discharge_thermal_with(
        &huge_cap,
        |_, _| Ok(0.0),
        &heating(),
        1.0 / r_spot,
        t_diff,
        40,
        &limits(),
        &coupling,
    )
    .unwrap();
    for (i, (&got, &want)) in coupled
        .final_temperature
        .iter()
        .zip(&steady_const)
        .enumerate()
    {
        assert!(
            (got - want).abs() <= 1e-8 * (want - T0).max(1.0),
            "coupled steady cell {i}: {got} vs {want}"
        );
    }
}

#[test]
fn coupled_thermal_discharge_is_bit_identical_across_threads() {
    let fx = multi_material_fixture(5.0e-9);
    let src = source(5.0e-15, 2.0, 2.0e3, 2.0e-7);
    let law = fast_law();
    let hot = heating();
    let lim = limits();
    let regions: [&[usize]; 3] = [&fx.spot_cells, &fx.series_cells, &fx.adjacent_cells];

    assert_f64_bits_identical_across_threads(|| {
        let coupling = ThermalCoupling {
            field: &fx.field,
            initial: &fx.initial,
            spot_cells: &fx.spot_cells,
            series_cells: &fx.series_cells,
            regions: &regions,
        };
        let res =
            discharge_thermal(&src, &law, &hot, 2.0e-4, 1.0e-12, 120, &lim, &coupling).unwrap();
        let mut out = res.final_temperature.clone();
        out.extend_from_slice(&res.region_peaks);
        out.extend_from_slice(&[
            res.spot_energy,
            res.series_energy,
            res.thermal_balance.deposited,
            res.thermal_balance.stored_energy_change,
            res.thermal_balance.sink_energy,
            res.thermal_energy_residual(),
            res.discharge.delivered_energy,
            res.discharge.series_dissipation,
            res.discharge.end.g_bd,
        ]);
        out
    });
}

#[test]
fn invalid_source_cells_regions_and_edge_cases_are_handled() {
    let fx = multi_material_fixture(5.0e-9);
    let n = fx.field.grid().cell_count();
    let src = source(5.0e-15, 2.0, 2.0e3, 0.0);
    let hot = heating();
    let lim = limits();
    let regions: [&[usize]; 1] = [&fx.adjacent_cells];

    let run = |spot: &[usize], series: &[usize], regs: &[&[usize]], init: &[f64]| {
        let coupling = ThermalCoupling {
            field: &fx.field,
            initial: init,
            spot_cells: spot,
            series_cells: series,
            regions: regs,
        };
        discharge_thermal_with(
            &src,
            |_, _| Ok(0.0),
            &hot,
            2.0e-4,
            1.0e-12,
            5,
            &lim,
            &coupling,
        )
    };

    assert_eq!(
        run(&[n], &fx.series_cells, &regions, &fx.initial),
        Err(CoupledError::ThermalField(HeatFieldError::CellOutOfRange {
            name: "source_cells",
            cell: n,
            cell_count: n,
        }))
    );
    assert_eq!(
        run(&fx.spot_cells, &[n + 3], &regions, &fx.initial),
        Err(CoupledError::ThermalField(HeatFieldError::CellOutOfRange {
            name: "source_cells",
            cell: n + 3,
            cell_count: n,
        }))
    );

    assert_eq!(
        run(&[fx.sink_cell], &fx.series_cells, &regions, &fx.initial),
        Err(CoupledError::ThermalField(HeatFieldError::SourceOnSink {
            cell: fx.sink_cell
        }))
    );
    assert_eq!(
        run(&fx.spot_cells, &[fx.sink_cell], &regions, &fx.initial),
        Err(CoupledError::ThermalField(HeatFieldError::SourceOnSink {
            cell: fx.sink_cell
        }))
    );

    let dup = fx.spot_cells[0];
    assert_eq!(
        run(&[dup, dup], &fx.series_cells, &regions, &fx.initial),
        Err(CoupledError::ThermalField(HeatFieldError::DuplicateCell {
            name: "source_cells",
            cell: dup
        }))
    );
    let dup_s = fx.series_cells[0];
    assert_eq!(
        run(&fx.spot_cells, &[dup_s, dup_s], &regions, &fx.initial),
        Err(CoupledError::ThermalField(HeatFieldError::DuplicateCell {
            name: "source_cells",
            cell: dup_s
        }))
    );

    assert_eq!(
        run(&[], &fx.series_cells, &regions, &fx.initial),
        Err(CoupledError::ThermalField(HeatFieldError::EmptyCellSet {
            name: "spot_cells"
        }))
    );
    assert_eq!(
        run(&fx.spot_cells, &[], &regions, &fx.initial),
        Err(CoupledError::ThermalField(HeatFieldError::EmptyCellSet {
            name: "series_cells"
        }))
    );

    let no_series_src = source(5.0e-15, 2.0, 0.0, 0.0);
    let coupling_no_series = ThermalCoupling {
        field: &fx.field,
        initial: &fx.initial,
        spot_cells: &fx.spot_cells,
        series_cells: &[],
        regions: &regions,
    };
    let res_no_series = discharge_thermal_with(
        &no_series_src,
        |_, _| Ok(0.0),
        &hot,
        2.0e-4,
        1.0e-12,
        10,
        &lim,
        &coupling_no_series,
    )
    .unwrap();
    assert_eq!(res_no_series.series_energy, 0.0);
    assert!(res_no_series.relative_thermal_energy_residual().unwrap() < 1e-10);

    let empty_region: [&[usize]; 1] = [&[]];
    assert_eq!(
        run(&fx.spot_cells, &fx.series_cells, &empty_region, &fx.initial),
        Err(CoupledError::ThermalField(HeatFieldError::EmptyCellSet {
            name: "region"
        }))
    );
    let bad_region_cells = [n];
    let bad_region: [&[usize]; 1] = [&bad_region_cells];
    assert_eq!(
        run(&fx.spot_cells, &fx.series_cells, &bad_region, &fx.initial),
        Err(CoupledError::ThermalField(HeatFieldError::CellOutOfRange {
            name: "region",
            cell: n,
            cell_count: n,
        }))
    );

    assert!(matches!(
        run(&fx.spot_cells, &fx.series_cells, &regions, &[T0; 2]),
        Err(CoupledError::ThermalField(HeatFieldError::LengthMismatch {
            name: "temperature",
            ..
        }))
    ));
    let mut nan_init = fx.initial.clone();
    nan_init[fx.spot_cells[0]] = f64::NAN;
    assert_eq!(
        run(&fx.spot_cells, &fx.series_cells, &regions, &nan_init),
        Err(CoupledError::ThermalField(HeatFieldError::Stencil(
            StencilError::NotFinite {
                name: "temperature",
                cell: fx.spot_cells[0],
            }
        )))
    );

    let overlap = run(&fx.spot_cells, &fx.spot_cells, &regions, &fx.initial).unwrap();
    assert!(overlap.relative_thermal_energy_residual().unwrap() < 1e-10);

    let mut custom_init = fx.initial.clone();
    custom_init[fx.adjacent_cells[0]] = 345.0;
    custom_init[fx.sink_cell] = 999.0;
    let sink_region = [fx.sink_cell];
    let two_regions: [&[usize]; 2] = [&fx.adjacent_cells, &sink_region];
    let zero_coupling = ThermalCoupling {
        field: &fx.field,
        initial: &custom_init,
        spot_cells: &fx.spot_cells,
        series_cells: &fx.series_cells,
        regions: &two_regions,
    };
    let zero = discharge_thermal_with(
        &src,
        |_, _| Ok(0.0),
        &hot,
        2.0e-4,
        1.0e-12,
        0,
        &lim,
        &zero_coupling,
    )
    .unwrap();
    assert_eq!(zero.region_peaks, vec![345.0, T0]);
    assert_eq!(zero.final_temperature[fx.sink_cell], T0);
    assert_eq!(zero.spot_energy, 0.0);
    assert_eq!(zero.series_energy, 0.0);
    assert_eq!(zero.thermal_energy_residual(), 0.0);

    let mut transient = ThermalTransient::new(
        &fx.field,
        &fx.initial,
        &[&fx.spot_cells, &fx.series_cells],
        &regions,
    )
    .unwrap();
    transient.step_powers(1.0e-12, &[1.0e-4, 5.0e-5]).unwrap();
    let snap_t = transient.temperature().to_vec();
    let snap_peaks = transient.region_peaks().to_vec();
    let snap_bal = transient.balance();
    assert!(transient.step_powers(-1.0, &[1.0e-4, 5.0e-5]).is_err());
    assert!(transient.step_powers(1.0e-12, &[-1.0, 0.0]).is_err());
    assert!(transient.step_energies(1.0e-12, &[1.0]).is_err());
    assert_eq!(transient.temperature(), snap_t.as_slice());
    assert_eq!(transient.region_peaks(), snap_peaks.as_slice());
    assert_eq!(transient.balance(), snap_bal);
}
