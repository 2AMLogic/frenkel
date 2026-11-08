//! DBM growth slice 2 (issue #178): finite channel conductivity, path
//! resistance, terminal charge and energy, and the budget stops.
//!
//! Every conductivity, permittivity, budget, ratio, voltage, grid and seed
//! here is a test input (`Source::Assumed`; `docs/data-provenance.md`, row
//! "`dbm` slice-2 test inputs").

mod common;

use common::p;
use frenkel::dbm::{
    candidate_fields, run, run_with, Budget, Channel, Conductor, Contact, DbmError, DbmOptions,
    DbmSpec, StopReason, StopSet, MAX_CONDUCTIVITY_RATIO, MAX_RATIO_TOLERANCE_PRODUCT,
};
use frenkel::numerics::stencil::{self, Grid, Problem, Settings};
use frenkel::parameter::{unit, Parameter, ParameterError, Source};

const H: f64 = 1e-9;
const SEED: u64 = 178_001;
/// The dielectric conductivity (S/m); the channel's is `ratio` times it.
const SIGMA_D: f64 = 1e-6;
/// The permittivity (F/m) of the charge and energy tests.
const EPS: f64 = 1e-11;

fn conductor(cells: Vec<u32>, v: f64) -> Conductor {
    Conductor {
        cells,
        voltage: p(v, unit::VOLTAGE),
    }
}

fn idx(grid: &Grid, x: usize, y: usize) -> u32 {
    grid.index(x, y, 0).unwrap() as u32
}

fn spec(grid: Grid, conductors: Vec<Conductor>, max_steps: u32) -> DbmSpec {
    DbmSpec {
        grid,
        conductors,
        origin: 0,
        eta: p(1.0, unit::DIMENSIONLESS),
        threshold: None,
        max_steps,
        stop_on: StopSet::AllButOrigin,
        solver: Settings::default(),
    }
}

fn finite(ratio: f64) -> DbmOptions {
    DbmOptions {
        channel: Channel::Finite {
            channel: p(ratio * SIGMA_D, unit::ELECTRICAL_CONDUCTIVITY),
            dielectric: p(SIGMA_D, unit::ELECTRICAL_CONDUCTIVITY),
        },
        ..DbmOptions::default()
    }
}

fn with_charge() -> DbmOptions {
    DbmOptions {
        permittivity: Some(p(EPS, unit::PERMITTIVITY)),
        ..DbmOptions::default()
    }
}

/// `len` cells in a row: origin cell 0 at 1 V, counter-electrode at the end.
fn line(len: usize, max_steps: u32) -> DbmSpec {
    let grid = Grid::new(len, 1, 1, H).unwrap();
    spec(
        grid,
        vec![
            conductor(vec![0], 1.0),
            conductor(vec![len as u32 - 1], 0.0),
        ],
        max_steps,
    )
}

/// A point origin (1 V) at `(c, 1)` of a `w x w` grid, with a grounded
/// counter-electrode on the row `y = w - 1`, and the straight path
/// `(c, 2..2 + n)` from the origin towards it.
fn point_over_plate(w: usize, n: usize) -> (DbmSpec, Vec<u32>, u32) {
    let grid = Grid::new(w, w, 1, H).unwrap();
    let c = w / 2;
    let plate = conductor((0..w).map(|x| idx(&grid, x, w - 1)).collect(), 0.0);
    let path = (2..2 + n).map(|y| idx(&grid, c, y)).collect();
    let tip = idx(&grid, c, 2 + n);
    (
        spec(grid, vec![conductor(vec![idx(&grid, c, 1)], 1.0), plate], 1),
        path,
        tip,
    )
}

fn field_of(cands: &[(u32, f64)], cell: u32) -> f64 {
    cands
        .iter()
        .find(|c| c.0 == cell)
        .unwrap_or_else(|| panic!("cell {cell} is not a candidate"))
        .1
}

/// Largest relative difference of two candidate lists over the same cells.
fn max_rel(a: &[(u32, f64)], b: &[(u32, f64)]) -> f64 {
    let ca: Vec<u32> = a.iter().map(|c| c.0).collect();
    let cb: Vec<u32> = b.iter().map(|c| c.0).collect();
    assert_eq!(ca, cb, "candidate sets differ");
    a.iter()
        .zip(b)
        .map(|(x, y)| (x.1 - y.1).abs() / y.1)
        .fold(0.0, f64::max)
}

/// Issue #178 asked that the fields at `ratio = 1e6` match the ideal path.
/// They converge, but to the limit of a channel that fills its cells to
/// their faces, not to the ideal path held at the cell centres (module
/// documentation of `dbm`, "Large-ratio limit"). This test checks the
/// convergence in `ratio` on a forced 3-cell path and pins the measured
/// offset to the ideal path.
#[test]
fn large_ratio_fields_converge_and_their_offset_to_ideal_is_stated() {
    let (s, path, _) = point_over_plate(15, 3);
    let at = |r: f64| candidate_fields(&s, &finite(r), &path).unwrap();
    let (f2, f4, f6) = (at(1e2), at(1e4), at(1e6));
    let (d2, d4) = (max_rel(&f2, &f6), max_rel(&f4, &f6));
    // About 1 / ratio: 0.114 and 1.18e-3 measured.
    assert!(d2 > 10.0 * d4, "{d2:e} vs {d4:e}");
    assert!(d4 < LARGE_RATIO_TOLERANCE, "{d4:e}");
    // The half-cell offset to the ideal path: 0.2846 measured, at the cells
    // beside the origin. It does not shrink with the ratio.
    let ideal = candidate_fields(&s, &DbmOptions::default(), &path).unwrap();
    let offset = max_rel(&f6, &ideal);
    assert!((0.25..0.32).contains(&offset), "{offset}");
    assert!((max_rel(&f4, &ideal) - offset).abs() < 1e-2);
}

/// The stated tolerance between `ratio = 1e4` and `ratio = 1e6`.
const LARGE_RATIO_TOLERANCE: f64 = 2e-3;

/// The finite-mode tip field on a line of `len` cells (origin cell 0 at
/// 1 V, counter-electrode at `len - 1`) after `k` grown cells, from the
/// series resistances in units of `h / sigma_d`: `len - 2 - k` dielectric
/// faces, the tip face `(1 + r) / (2 r)` (harmonic mean) and `k` channel
/// faces `1 / r` (the origin's face uses the grown cell's coefficient).
fn line_tip_field(len: usize, k: usize, r: f64) -> f64 {
    1.0 / (H * ((len - 2 - k) as f64 + (1.0 + r) / (2.0 * r) + k as f64 / r))
}

#[test]
fn line_tip_field_matches_the_series_resistance_value() {
    let len = 12;
    for r in [1.0, 10.0, 1e2, 1e4, 1e6] {
        for k in [1, 3, 6] {
            let grown: Vec<u32> = (1..=k as u32).collect();
            let cands = candidate_fields(&line(len, 1), &finite(r), &grown).unwrap();
            let e = field_of(&cands, k as u32 + 1);
            let want = line_tip_field(len, k, r);
            assert!(
                (e - want).abs() <= 1e-9 * want,
                "r {r}, k {k}: {e} vs {want}"
            );
        }
    }
    // The ideal path holds the potential at the cell centres, a full cell
    // from the tip; the finite limit fills the grown cells to their faces,
    // half a cell from it: 1 / ((len - 1 - k) h) against
    // 1 / ((len - 1.5 - k) h).
    let ideal = candidate_fields(&line(len, 1), &DbmOptions::default(), &[1, 2, 3]).unwrap();
    let e_ideal = field_of(&ideal, 4);
    assert!((e_ideal * H * 8.0 - 1.0).abs() < 1e-9);
    assert!((line_tip_field(len, 3, 1e12) * H * 7.5 - 1.0).abs() < 1e-9);
}

#[test]
fn tip_field_ratio_falls_along_the_path() {
    for ratio in [1.0, 10.0] {
        let mut ratios = Vec::new();
        for n in [2, 4, 8, 16] {
            let (s, path, tip) = point_over_plate(41, n);
            let e_i = field_of(
                &candidate_fields(&s, &DbmOptions::default(), &path).unwrap(),
                tip,
            );
            let e_f = field_of(&candidate_fields(&s, &finite(ratio), &path).unwrap(), tip);
            ratios.push(e_f / e_i);
        }
        assert!(
            ratios.windows(2).all(|w| w[1] < w[0]),
            "ratio {ratio}: {ratios:?}"
        );
    }
}

/// 16 x 16 grid: a 1 V point at the centre, grounded rim.
fn radial(max_steps: u32) -> DbmSpec {
    let n = 16;
    let grid = Grid::new(n, n, 1, H).unwrap();
    let rim = (0..grid.cell_count())
        .filter(|&i| {
            let (x, y, _) = grid.coords(i);
            x == 0 || y == 0 || x == n - 1 || y == n - 1
        })
        .map(|i| i as u32)
        .collect();
    spec(
        grid,
        vec![conductor(vec![idx(&grid, 8, 8)], 1.0), conductor(rim, 0.0)],
        max_steps,
    )
}

#[test]
fn ratio_one_runs_like_a_dielectric_and_terminates() {
    for sample in 0..4 {
        let mut s = radial(30);
        s.stop_on = StopSet::Only(vec![]);
        let rec = run_with(&s, &finite(1.0), SEED, sample).unwrap();
        assert!(
            matches!(rec.stop, StopReason::StepLimit | StopReason::NoCandidate),
            "{:?}",
            rec.stop
        );
        assert!(rec.steps > 0);
    }
    // At ratio 1 a grown cell changes nothing in the solve: the tip field
    // equals |u_tip - u_last| / h of an independent solve with no path.
    let (s, path, tip) = point_over_plate(15, 3);
    let e_path = field_of(&candidate_fields(&s, &finite(1.0), &path).unwrap(), tip);
    let grid = s.grid;
    let n = grid.cell_count();
    let mut pinned = vec![None; n];
    for c in &s.conductors {
        for &i in &c.cells {
            pinned[i as usize] = Some(c.voltage.value());
        }
    }
    let u = stencil::solve(
        &grid,
        &Problem {
            coefficient: &vec![1.0; n],
            shift: None,
            source: &vec![0.0; n],
            pinned: &pinned,
        },
        None,
        Settings::default(),
    )
    .unwrap()
    .values;
    let last = *path.last().unwrap() as usize;
    let want = (u[tip as usize] - u[last]).abs() / H;
    assert!((e_path - want).abs() <= 1e-9 * want, "{e_path} vs {want}");
}

/// `n_path` grown cells give `n_path + 1` series faces in the stencil's
/// network: origin to the first cell, the internal faces, and the last cell
/// to the counter-electrode, each `h / (sigma_ch h^2)` (module
/// documentation of `dbm`, "Path resistance"). On a line there is no
/// parallel path, so `R` is exactly the network resistance, which an
/// independent stencil solve of the grown line confirms.
#[test]
fn path_resistance_counts_the_faces_of_a_straight_path() {
    let ratio = 1e3;
    let sigma = ratio * SIGMA_D;
    let len = 10;
    let rec = run_with(&line(len, 50), &finite(ratio), SEED, 0).unwrap();
    assert_eq!(rec.stop, StopReason::Contact);
    assert_eq!(rec.steps, 8);
    assert_eq!(rec.path_resistance.len(), 1);
    let (k, r) = rec.path_resistance[0];
    assert_eq!(k, 1);
    let want = 9.0 * H / (sigma * H * H);
    assert!((r - want).abs() <= want * f64::EPSILON, "{r} vs {want}");

    // The network the engine solves at contact: cells 1..=8 grown
    // (coefficient `ratio`), origin at 1 V, counter-electrode at 0 V. The
    // current through the last face is sigma_d * ratio * h^2 * u_8 / h.
    let grid = Grid::new(len, 1, 1, H).unwrap();
    let mut coefficient = vec![1.0; len];
    for c in coefficient.iter_mut().take(len - 1).skip(1) {
        *c = ratio;
    }
    let mut pinned = vec![None; len];
    pinned[0] = Some(1.0);
    pinned[len - 1] = Some(0.0);
    let u = stencil::solve(
        &grid,
        &Problem {
            coefficient: &coefficient,
            shift: None,
            source: &vec![0.0; len],
            pinned: &pinned,
        },
        None,
        Settings::default(),
    )
    .unwrap()
    .values;
    let current = SIGMA_D * ratio * H * H * u[len - 2] / H;
    let network = 1.0 / current;
    assert!(
        (r - network).abs() <= 1e-9 * network,
        "{r} vs network {network}"
    );
    // Empty in ideal mode.
    assert!(run(&line(10, 50), SEED, 0)
        .unwrap()
        .path_resistance
        .is_empty());
}

#[test]
fn two_branches_use_their_own_path_length() {
    // 9 x 1: A (0 V) at x = 0, origin (1 V) at x = 3, B (0 V) at x = 8.
    // Nothing stops on contact, so both branches grow: A is reached through
    // cells 2, 1 (3 faces) and B through cells 4..=7 (5 faces).
    let grid = Grid::new(9, 1, 1, H).unwrap();
    let mut s = spec(
        grid,
        vec![
            conductor(vec![3], 1.0),
            conductor(vec![0], 0.0),
            conductor(vec![8], 0.0),
        ],
        6,
    );
    s.stop_on = StopSet::Only(vec![]);
    let sigma = 10.0 * SIGMA_D;
    let rec = run_with(&s, &finite(10.0), SEED, 0).unwrap();
    assert_eq!(rec.steps, 6);
    let r = |n: f64| n * H / (sigma * H * H);
    let mut got = rec.path_resistance.clone();
    got.sort_by_key(|c| c.0);
    assert_eq!(got.len(), 2);
    assert_eq!(got[0].0, 1);
    assert_eq!(got[1].0, 2);
    assert!(
        (got[0].1 - r(3.0)).abs() <= r(3.0) * f64::EPSILON,
        "{got:?}"
    );
    assert!(
        (got[1].1 - r(5.0)).abs() <= r(5.0) * f64::EPSILON,
        "{got:?}"
    );
    // Aligned with the contacts.
    let conductors: Vec<u32> = rec.path_resistance.iter().map(|c| c.0).collect();
    let contacts: Vec<u32> = rec.contacts.iter().map(|c| c.conductor).collect();
    assert_eq!(conductors, contacts);
}

#[test]
fn terminal_charge_matches_the_parallel_plate_value() {
    // An empty line between two pinned plates: Q = eps V A / d with
    // A = h^2 and d = (n - 1) h. max_steps = 1: the record's charges are
    // from the step-0 solve, before any growth.
    let n = 11;
    let rec = run_with(&line(n, 1), &with_charge(), SEED, 0).unwrap();
    let q = &rec.terminal_charge;
    assert_eq!(q.len(), 2);
    let want = EPS * 1.0 * H * H / ((n - 1) as f64 * H);
    // Solver tolerance scaled by |b| = 1 V / h^2: |du| <= tol V n^2 on
    // this line (the inverse of the 1-D operator), so
    // |dQ| <= 2 eps h tol V n^2.
    let tol = 2.0 * EPS * H * Settings::default().tolerance * (n * n) as f64;
    assert!((q[0] - want).abs() <= tol, "{} vs {want}", q[0]);
    assert!((q[1] + want).abs() <= tol, "{} vs {}", q[1], -want);
    let w = rec.energy.unwrap();
    assert!((w - 0.5 * want).abs() <= tol, "{w}");
}

#[test]
fn terminal_charges_sum_to_zero_on_a_grown_2d_configuration() {
    let rec = run_with(&radial(20), &with_charge(), SEED, 1).unwrap();
    assert!(rec.steps >= 10);
    let q = &rec.terminal_charge;
    let sum: f64 = q.iter().sum();
    assert!(q[0] > 0.0 && q[1] < 0.0);
    assert!(sum.abs() <= 1e-9 * q[0], "sum {sum:e} vs Q0 {:e}", q[0]);
}

/// `(|Q_origin|, W)` after the solve with `k` cells grown on a 12-cell
/// line (the record of a run limited to `k + 1` steps).
fn line_budget_state(k: u32) -> (f64, f64) {
    let rec = run_with(&line(12, k + 1), &with_charge(), SEED, 0).unwrap();
    (rec.terminal_charge[0].abs(), rec.energy.unwrap())
}

fn budget(charge: Option<f64>, energy: Option<f64>) -> DbmOptions {
    DbmOptions {
        budget: Budget {
            charge: charge.map(|c| p(c, unit::CHARGE)),
            energy: energy.map(|e| p(e, unit::ENERGY)),
        },
        ..with_charge()
    }
}

#[test]
fn charge_and_energy_budgets_stop_a_run() {
    let states: Vec<(f64, f64)> = (0..5).map(line_budget_state).collect();
    // On the line both rise as the gap closes.
    assert!(states
        .windows(2)
        .all(|w| w[1].0 > w[0].0 && w[1].1 > w[0].1));
    let mid = |a: f64, b: f64| 0.5 * (a + b);

    let charge = mid(states[2].0, states[3].0);
    let rec = run_with(&line(12, 50), &budget(Some(charge), None), SEED, 0).unwrap();
    assert_eq!(rec.stop, StopReason::ChargeBudget);
    assert_eq!(rec.steps, 3);
    assert!(rec.terminal_charge[0].abs() >= charge);

    let energy = mid(states[1].1, states[2].1);
    let rec = run_with(&line(12, 50), &budget(None, Some(energy)), SEED, 0).unwrap();
    assert_eq!(rec.stop, StopReason::EnergyBudget);
    assert_eq!(rec.steps, 2);

    // Crossed at step 0.
    let rec = run_with(
        &line(12, 50),
        &budget(Some(0.5 * states[0].0), None),
        SEED,
        0,
    )
    .unwrap();
    assert_eq!(rec.stop, StopReason::ChargeBudget);
    assert_eq!(rec.steps, 0);
    assert!(rec.grown.is_empty());

    // Crossed only by the last permitted cell: that state is not solved.
    let rec = run_with(&line(12, 3), &budget(Some(charge), None), SEED, 0).unwrap();
    assert_eq!(rec.stop, StopReason::StepLimit);
    assert_eq!(rec.steps, 3);
    let rec = run_with(&line(12, 2), &budget(None, Some(energy)), SEED, 0).unwrap();
    assert_eq!(rec.stop, StopReason::StepLimit);

    // Contact is still checked after each step: a budget never reached
    // leaves the slice-1 stop.
    let rec = run_with(&line(12, 50), &budget(Some(1.0), Some(1.0)), SEED, 0).unwrap();
    assert_eq!(rec.stop, StopReason::Contact);
    assert_eq!(rec.steps, 10);
    assert_eq!(
        rec.contacts,
        [Contact {
            conductor: 1,
            step: 10
        }]
    );
}

#[test]
fn slice_2_inputs_are_refused_with_typed_errors() {
    let s = line(6, 10);
    let err = |o: &DbmOptions| run_with(&s, o, 0, 0).unwrap_err();

    let mut o = finite(10.0);
    o.budget.charge = Some(p(1e-18, unit::CHARGE));
    assert_eq!(err(&o), DbmError::BudgetNeedsIdealPath);

    let o = DbmOptions {
        budget: Budget {
            charge: None,
            energy: Some(p(1e-18, unit::ENERGY)),
        },
        ..DbmOptions::default()
    };
    assert_eq!(err(&o), DbmError::BudgetNeedsPermittivity);

    assert_eq!(
        err(&budget(Some(0.0), None)),
        DbmError::NonPositiveBudget(0.0)
    );
    assert_eq!(
        err(&budget(None, Some(-1.0))),
        DbmError::NonPositiveBudget(-1.0)
    );

    let mut o = finite(10.0);
    o.channel = Channel::Finite {
        channel: p(0.0, unit::ELECTRICAL_CONDUCTIVITY),
        dielectric: p(SIGMA_D, unit::ELECTRICAL_CONDUCTIVITY),
    };
    assert_eq!(err(&o), DbmError::InvalidConductivity(0.0));
    o.channel = Channel::Finite {
        channel: p(1.0, unit::ELECTRICAL_CONDUCTIVITY),
        dielectric: p(-1.0, unit::ELECTRICAL_CONDUCTIVITY),
    };
    assert_eq!(err(&o), DbmError::InvalidConductivity(-1.0));
    // A non-finite conductivity cannot be built as a Parameter at all.
    assert_eq!(
        Parameter::try_new(
            f64::INFINITY,
            unit::ELECTRICAL_CONDUCTIVITY,
            Source::Assumed,
            None
        ),
        Err(ParameterError::NonFiniteValue)
    );
    o.channel = Channel::Finite {
        channel: p(1e300, unit::ELECTRICAL_CONDUCTIVITY),
        dielectric: p(1e-300, unit::ELECTRICAL_CONDUCTIVITY),
    };
    assert_eq!(
        err(&o),
        DbmError::ConductivityRatioOutOfRange(f64::INFINITY)
    );

    let mut o = with_charge();
    o.permittivity = Some(p(0.0, unit::PERMITTIVITY));
    assert_eq!(err(&o), DbmError::NonPositivePermittivity(0.0));
    let mut o = finite(10.0);
    o.permittivity = Some(p(EPS, unit::PERMITTIVITY));
    assert_eq!(err(&o), DbmError::PermittivityNeedsIdealPath);

    // Wrong unit labels, one per new quantity.
    let wrong = |o: DbmOptions| matches!(err(&o), DbmError::WrongUnit(_));
    assert!(wrong(DbmOptions {
        channel: Channel::Finite {
            channel: p(1.0, "S"),
            dielectric: p(SIGMA_D, unit::ELECTRICAL_CONDUCTIVITY),
        },
        ..DbmOptions::default()
    }));
    assert!(wrong(DbmOptions {
        permittivity: Some(p(EPS, "F")),
        ..DbmOptions::default()
    }));
    let mut o = with_charge();
    o.budget.charge = Some(p(1.0, "A"));
    assert!(wrong(o));
    let mut o = with_charge();
    o.budget.energy = Some(p(1.0, "eV"));
    assert!(wrong(o));
}

/// Finite mode refuses a ratio above [`MAX_CONDUCTIVITY_RATIO`] (module
/// documentation of `dbm`, "Conductivity-ratio ceiling"): above about
/// `1e8` at the default tolerance the field cutoff drops real candidates
/// and a run would end as `NoCandidate` without an error. At the ceiling a
/// run still grows to contact with every candidate kept.
#[test]
fn ratio_above_the_ceiling_is_refused_and_the_ceiling_runs() {
    assert_eq!(MAX_CONDUCTIVITY_RATIO, 1e6);

    // At the ceiling, built as a user would: ceiling times sigma_d.
    let at = finite(MAX_CONDUCTIVITY_RATIO);
    for sample in 0..4 {
        let rec = run_with(&radial(200), &at, SEED, sample).unwrap();
        assert_eq!(rec.stop, StopReason::Contact, "sample {sample}");
        assert_eq!(rec.path_resistance.len(), rec.contacts.len());
    }
    // Every face neighbour of a forced path is a candidate at the ceiling,
    // as at ratio 10: nothing is cut.
    let (s, path, _) = point_over_plate(15, 3);
    let n_at = candidate_fields(&s, &at, &path).unwrap().len();
    let n_low = candidate_fields(&s, &finite(10.0), &path).unwrap().len();
    assert_eq!(n_at, n_low);

    // Above it: refused, with a typed error, by both entry points.
    for ratio in [2.0 * MAX_CONDUCTIVITY_RATIO, 1e8, 1e12, 1e15] {
        let o = finite(ratio);
        match run_with(&radial(200), &o, SEED, 0) {
            Err(DbmError::ConductivityRatioAboveCeiling(r)) => {
                assert!((r - ratio).abs() <= 1e-12 * ratio, "{r} vs {ratio}");
            }
            other => panic!("ratio {ratio}: {other:?}"),
        }
        assert!(matches!(
            candidate_fields(&s, &o, &path),
            Err(DbmError::ConductivityRatioAboveCeiling(_))
        ));
    }
}

/// Finite mode also refuses `ratio * tol` above
/// [`MAX_RATIO_TOLERANCE_PRODUCT`] (module documentation of `dbm`,
/// "Conductivity-ratio ceiling"). The cutoff scales with the product: at
/// ratio `1e6`, `tol = 1e-9` keeps 7 of 79 candidates on a plate origin and
/// `tol = 1e-8` silently changes the growth, and at ratio `1e3`,
/// `tol = 1e-6` also keeps 7. A lower ratio with a coarser tolerance whose
/// product is within the bound runs with every candidate kept.
#[test]
fn ratio_times_tolerance_above_the_bound_is_refused() {
    assert_eq!(MAX_RATIO_TOLERANCE_PRODUCT, 1e-6);
    let with_tol = |s: &DbmSpec, tol: f64| DbmSpec {
        solver: Settings {
            tolerance: tol,
            ..s.solver
        },
        ..s.clone()
    };
    let (plate, path, _) = point_over_plate(15, 3);
    let n_ref = candidate_fields(&plate, &finite(10.0), &path)
        .unwrap()
        .len();

    // Accepted: the ceiling at the default tolerance (the bound itself),
    // and a lower ratio at a coarser tolerance with the same product.
    for (ratio, tol) in [(1e6, 1e-12), (1e4, 1e-10)] {
        let o = finite(ratio);
        let rad = with_tol(&radial(200), tol);
        for sample in 0..4 {
            let rec = run_with(&rad, &o, SEED, sample).unwrap();
            assert_eq!(rec.stop, StopReason::Contact, "({ratio}, {tol}) {sample}");
        }
        let n = candidate_fields(&with_tol(&plate, tol), &o, &path)
            .unwrap()
            .len();
        assert_eq!(n, n_ref, "({ratio}, {tol}): a candidate was cut");
    }

    // Refused, by both entry points, with the ratio and the tolerance.
    for (ratio, tol) in [
        (1e6, 1e-9),
        (1e6, 1e-8),
        (1e6, 1e-6),
        (1e3, 1e-6),
        (1e5, 1e-10),
    ] {
        let o = finite(ratio);
        match run_with(&with_tol(&radial(200), tol), &o, SEED, 0) {
            Err(DbmError::RatioToleranceProductAboveCeiling {
                ratio: r,
                tolerance: t,
            }) => {
                assert!((r - ratio).abs() <= 1e-12 * ratio, "{r} vs {ratio}");
                assert_eq!(t, tol);
            }
            other => panic!("({ratio}, {tol}): {other:?}"),
        }
        assert!(matches!(
            candidate_fields(&with_tol(&plate, tol), &o, &path),
            Err(DbmError::RatioToleranceProductAboveCeiling { .. })
        ));
    }

    // Ideal mode has no such bound.
    let rec = run_with(
        &with_tol(&radial(200), 1e-6),
        &DbmOptions::default(),
        SEED,
        0,
    )
    .unwrap();
    assert_eq!(rec.stop, StopReason::Contact);
}

/// A contact the origin already has at step 0 records path resistance 0 in
/// finite mode (`n_path = 0`; module documentation of `dbm`, "Path
/// resistance").
#[test]
fn step_0_contact_records_zero_path_resistance() {
    // Origin cell 0 is a face neighbour of the counter-electrode, cell 1.
    let rec = run_with(&line(2, 10), &finite(10.0), SEED, 0).unwrap();
    assert_eq!(rec.stop, StopReason::Contact);
    assert_eq!(rec.steps, 0);
    assert!(rec.grown.is_empty());
    assert_eq!(
        rec.contacts,
        [Contact {
            conductor: 1,
            step: 0
        }]
    );
    assert_eq!(rec.path_resistance, [(1, 0.0)]);
}
