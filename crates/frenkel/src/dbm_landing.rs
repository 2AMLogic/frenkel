//! M7: where a growing breakdown path lands when a third conductor stands
//! beside the stressed gap (issue #355).
//!
//! A path grows from the origin conductor `O` (an electrode of
//! [`LandingGeometry::origin_width`] cells on the row `origin_y`) across a
//! film towards the counter electrode `C` (the full top row). A third
//! conductor `T`, a segment of [`LandingGeometry::third_width`] cells, stands
//! at the lateral offset `dx` and the vertical offset `dy` (cells, from the
//! centre column and the row of `O`) at the fixed potential `V3`. Which of
//! `T` and `C` the path touches first, where on the conductor, and at what
//! cost, are the outputs. Nothing here is a new solver or growth loop: the
//! spec is an ordinary [`DbmSpec`] and the runs are
//! [`dbm_stats::run_ensemble_with`].
//!
//! # Floating third conductor (issue #365)
//!
//! With [`LandingGeometry::third_charge`] set, `T` is not held at `V3` but
//! floats: at every growth step its potential is the one that gives it the
//! net charge `Q3` (`dbm::Floating`, solved by
//! `numerics::stencil::solve_floating`), so it moves as the path grows. The
//! sweep, outcomes and statistics are those of the fixed case, unchanged; the
//! leading-order estimate does not apply (no fixed `V3`) and is `None`. The
//! charge `Q3` is in the units of the other charges here, so the sweep
//! reports it as `Q3 / (eps h (V_O - V_C))`.
//!
//! # Outcome, landing position and cost
//!
//! - **Outcome.** The first contact: `T` alone, `C` alone, both in the same
//!   step ([`Outcome::Both`]), or neither (step limit or no candidate). Runs
//!   stop on the first contact (`StopSet::AllButOrigin`), so this is the
//!   touched set of [`dbm_stats::contact_statistics`]. "Bridges both" is
//!   only the same-step tie: growth does not continue past a first contact.
//! - **Landing position.** The grown cell that first touched the conductor
//!   is `record.grown[step - 1]`; the position is the column, relative to
//!   the centre column, of the conductor cell it touches (the lowest cell
//!   index if it touches several). A contact at step 0 has no grown cell and
//!   is left out of the histogram.
//! - **Cost.** The steps to contact, and the terminal charge of the origin
//!   (`Q_0`, from the last solve, ideal mode with a permittivity) in units of
//!   `eps h (V_O - V_C)`, so it does not depend on the cell edge or the
//!   permittivity. DBM has no time axis: no time to contact is defined.
//!
//! # The estimate
//!
//! [`estimate_third`] is the leading-order estimate derived in
//! `docs/design/m7-growth.md`, section 6: `P_3 ~ r^eta / (1 + r^eta)` with
//! `r` the ratio of the uniform-gap fields `Delta V / d` towards `T` and `C`.
//! It is an estimate, printed next to the observed probability; no source
//! read for this project gives the exact probability.
//!
//! # Permittivity
//!
//! [`DbmSpec`] has no permittivity per region (the stencil is uniform), so
//! growth cannot depend on the film or surrounding permittivity; the single
//! [`PERMITTIVITY`] only scales the charges. `crates/frenkel/tests/dbm_landing.rs`
//! checks that statement.
//!
//! Every geometry, voltage, seed and run count is a test input, `assumed`
//! (`docs/data-provenance.md`, row "`dbm_landing` inputs").

use std::collections::BTreeMap;
use std::fmt::{self, Write as _};

use crate::dbm::{Conductor, DbmOptions, DbmRecord, DbmSpec, Floating, StopSet};
use crate::dbm_stats::{self, contact_statistics, touched, Proportion, StatsError, Z_95};
use crate::numerics::stencil::{Grid, Settings};
use crate::parameter::{unit, Parameter, Source};
use crate::stats::summary::mean_and_standard_error;

/// The cell edge (m). Assumed; the growth does not depend on it.
pub const CELL_EDGE: f64 = 1e-9;

/// The permittivity (F/m) that switches the terminal charges on. Assumed;
/// it only scales the charges (module documentation, "Permittivity").
pub const PERMITTIVITY: f64 = 1e-11;

/// Index of the origin conductor in the spec.
pub const ORIGIN: u32 = 0;
/// Index of the counter electrode in the spec.
pub const COUNTER: u32 = 1;
/// Index of the third conductor in the spec.
pub const THIRD: u32 = 2;

/// The three-conductor geometry (module documentation).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct LandingGeometry {
    /// Cells along `x`; the grid is `nx x ny x 1`.
    pub nx: usize,
    /// Cells along `y`. The counter electrode is the full row `y = ny - 1`.
    pub ny: usize,
    /// The row of the origin electrode.
    pub origin_y: usize,
    /// Cells of the origin electrode, centred on column `nx / 2`.
    pub origin_width: usize,
    /// Lateral offset (cells) of the third conductor's centre from column
    /// `nx / 2`.
    pub dx: i64,
    /// Vertical offset (cells) of the third conductor's row from
    /// `origin_y`. Its row must lie below the counter row.
    pub dy: i64,
    /// Cells of the third conductor, centred on its column.
    pub third_width: usize,
    /// The origin's potential (V).
    pub v_origin: f64,
    /// The counter electrode's potential (V).
    pub v_counter: f64,
    /// The third conductor's potential (V). Not read when `third_charge`
    /// is set.
    pub v3: f64,
    /// `Some(Q3)` leaves the third conductor floating with net charge `Q3`
    /// (C; zero for an isolated conductor) instead of fixed at `v3` (issue
    /// #365, module documentation, "Floating third conductor").
    pub third_charge: Option<f64>,
    /// The growth exponent `eta >= 0`.
    pub eta: f64,
    /// The step limit.
    pub max_steps: u32,
}

/// Why a landing case could not be built or run.
#[derive(Debug, Clone, PartialEq)]
pub enum LandingError {
    /// The geometry is invalid.
    Geometry(String),
    /// An ensemble run failed.
    Stats(StatsError),
}

impl fmt::Display for LandingError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Geometry(why) => write!(f, "invalid landing geometry: {why}"),
            Self::Stats(e) => write!(f, "landing ensemble failed: {e:?}"),
        }
    }
}

impl std::error::Error for LandingError {}

impl From<StatsError> for LandingError {
    fn from(e: StatsError) -> Self {
        Self::Stats(e)
    }
}

fn param(v: f64, u: &'static str) -> Parameter {
    Parameter::new(v, u, Source::Assumed, None)
}

/// The cells `x0 .. x0 + width` of row `y`, `x0` such that the segment is
/// centred on `centre` (the lower middle for an even width).
fn segment(
    grid: &Grid,
    y: usize,
    centre: i64,
    width: usize,
    what: &str,
) -> Result<Vec<u32>, LandingError> {
    let w = i64::try_from(width).map_err(|_| LandingError::Geometry(format!("{what} width")))?;
    let x0 = centre - (w - 1) / 2;
    (x0..x0 + w)
        .map(|x| {
            usize::try_from(x)
                .ok()
                .and_then(|x| grid.index(x, y, 0))
                .map(|i| i as u32)
                .ok_or_else(|| LandingError::Geometry(format!("{what} leaves the grid")))
        })
        .collect()
}

/// The conductors `[origin, counter, third]` of `g`, in that order.
fn conductors(g: &LandingGeometry) -> Result<(Grid, Vec<Vec<u32>>), LandingError> {
    if g.nx == 0 || g.origin_width == 0 || g.third_width == 0 {
        return Err(LandingError::Geometry("empty conductor or grid".into()));
    }
    if g.ny < 3 || g.origin_y + 2 > g.ny - 1 {
        return Err(LandingError::Geometry(
            "the origin row needs at least one free row below the counter row".into(),
        ));
    }
    let grid = Grid::new(g.nx, g.ny, 1, CELL_EDGE)
        .map_err(|_| LandingError::Geometry("invalid grid".into()))?;
    let xc = i64::try_from(g.nx / 2).expect("small");
    let y3 = i64::try_from(g.origin_y).expect("small") + g.dy;
    let y3 = usize::try_from(y3)
        .ok()
        .filter(|&y| y < g.ny - 1)
        .ok_or_else(|| LandingError::Geometry("third row outside 0 .. ny - 1".into()))?;
    let origin = segment(&grid, g.origin_y, xc, g.origin_width, "origin")?;
    let counter = segment(&grid, g.ny - 1, xc, g.nx, "counter")?;
    let third = segment(&grid, y3, xc + g.dx, g.third_width, "third")?;
    if third.iter().any(|c| origin.contains(c)) {
        return Err(LandingError::Geometry("third overlaps the origin".into()));
    }
    Ok((grid, vec![origin, counter, third]))
}

/// The spec of `g`: conductor 0 the origin electrode, 1 the counter
/// electrode, 2 the third conductor; no threshold; stopping on contact with
/// either of the last two.
///
/// # Errors
///
/// [`LandingError::Geometry`] for an empty or overlapping conductor, a
/// conductor outside the grid, or an origin row without a free row below
/// the counter row.
pub fn landing_spec(g: &LandingGeometry) -> Result<DbmSpec, LandingError> {
    let (grid, cells) = conductors(g)?;
    let volts = [g.v_origin, g.v_counter, g.v3];
    Ok(DbmSpec {
        grid,
        conductors: cells
            .into_iter()
            .zip(volts)
            .map(|(cells, v)| Conductor {
                cells,
                voltage: param(v, unit::VOLTAGE),
            })
            .collect(),
        origin: 0,
        eta: param(g.eta, unit::DIMENSIONLESS),
        threshold: None,
        max_steps: g.max_steps,
        stop_on: StopSet::AllButOrigin,
        solver: Settings::default(),
    })
}

/// The smallest centre-to-centre distance (cells) between two cell sets.
fn nearest(grid: &Grid, a: &[u32], b: &[u32]) -> f64 {
    let mut best = f64::INFINITY;
    for &i in a {
        let (xi, yi, _) = grid.coords(i as usize);
        for &j in b {
            let (xj, yj, _) = grid.coords(j as usize);
            let (dx, dy) = (xi as f64 - xj as f64, yi as f64 - yj as f64);
            best = best.min(dx.hypot(dy));
        }
    }
    best
}

/// The field ratio `r = (|V_O - V_3| / d_3) / (|V_O - V_C| / d_C)` of the
/// estimate, with `d_k` the nearest-cell distance from the origin.
///
/// # Errors
///
/// [`LandingError::Geometry`] for an invalid geometry or `V_O = V_C`.
pub fn field_ratio(g: &LandingGeometry) -> Result<f64, LandingError> {
    let (grid, c) = conductors(g)?;
    let dv_c = (g.v_origin - g.v_counter).abs();
    if dv_c == 0.0 {
        return Err(LandingError::Geometry("V_O = V_C: no counter field".into()));
    }
    let e3 = (g.v_origin - g.v3).abs() / nearest(&grid, &c[0], &c[2]);
    let ec = dv_c / nearest(&grid, &c[0], &c[1]);
    Ok(e3 / ec)
}

/// The leading-order estimate `r^eta / (1 + r^eta)` of the probability that
/// the path touches `T` (module documentation), or `None` where it does not
/// apply: `eta = 0` (field-independent growth) or an invalid geometry.
#[must_use]
pub fn estimate_third(g: &LandingGeometry) -> Option<f64> {
    if g.eta == 0.0 || g.third_charge.is_some() {
        return None;
    }
    let r = field_ratio(g).ok()?;
    let w = r.powf(g.eta);
    Some(w / (1.0 + w))
}

/// The first-contact outcome of one run.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum Outcome {
    /// Only the third conductor.
    Third,
    /// Only the counter electrode.
    Counter,
    /// Both, in the same step.
    Both,
    /// Neither.
    Neither,
}

/// The first contact of `record` with the counter electrode or the third
/// conductor: the set of them touched at the earliest step.
#[must_use]
pub fn first_contact(record: &DbmRecord) -> Outcome {
    let hits: Vec<_> = record
        .contacts
        .iter()
        .filter(|c| c.conductor == COUNTER || c.conductor == THIRD)
        .collect();
    let Some(first) = hits.iter().map(|c| c.step).min() else {
        return Outcome::Neither;
    };
    let third = hits.iter().any(|c| c.step == first && c.conductor == THIRD);
    let counter = hits
        .iter()
        .any(|c| c.step == first && c.conductor == COUNTER);
    match (third, counter) {
        (true, true) => Outcome::Both,
        (true, false) => Outcome::Third,
        _ => Outcome::Counter,
    }
}

/// The column, relative to `centre`, of the conductor-`k` cell that the
/// grown cell of `k`'s first contact touches; `None` for a contact at step
/// 0 or when `k` was not touched.
fn landing_column(spec: &DbmSpec, record: &DbmRecord, k: u32, centre: i64) -> Option<i64> {
    let step = record
        .contacts
        .iter()
        .filter(|c| c.conductor == k)
        .map(|c| c.step)
        .min()?;
    let cell = *record
        .grown
        .get(usize::try_from(step).ok()?.checked_sub(1)?)?;
    let cells = &spec.conductors[k as usize].cells;
    let touched = spec
        .grid
        .neighbours(cell as usize)
        .filter(|&n| cells.contains(&(n as u32)))
        .min()?;
    Some(spec.grid.coords(touched).0 as i64 - centre)
}

/// The mean and standard error of `x`, or `None` for fewer than two values.
fn mean_se(x: &[f64]) -> Option<(f64, f64)> {
    (x.len() >= 2).then(|| mean_and_standard_error(x))
}

/// The cost of the runs with one outcome.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Cost {
    /// Runs with the outcome.
    pub runs: u64,
    /// Steps to contact: mean and standard error (`None` below two runs).
    pub steps: Option<(f64, f64)>,
    /// `Q_0 / (eps h (V_O - V_C))` at the contact: mean and standard error.
    pub charge: Option<(f64, f64)>,
}

/// The reduced ensemble of one geometry.
#[derive(Debug, Clone, PartialEq)]
pub struct LandingResult {
    /// The geometry.
    pub geometry: LandingGeometry,
    /// Runs.
    pub runs: u64,
    /// The path touched `T` alone.
    pub third_only: Proportion,
    /// The path touched `C` alone.
    pub counter_only: Proportion,
    /// Both in the same step.
    pub both: Proportion,
    /// Neither.
    pub neither: Proportion,
    /// `T` touched, alone or with `C`: the `P_3` of the estimate.
    pub third: Proportion,
    /// Landing columns on `T`, relative to the centre column.
    pub third_columns: BTreeMap<i64, u64>,
    /// Landing columns on `C`.
    pub counter_columns: BTreeMap<i64, u64>,
    /// Cost per outcome.
    pub costs: BTreeMap<Outcome, Cost>,
    /// The leading-order estimate of `P_3` ([`estimate_third`]).
    pub estimate: Option<f64>,
}

impl LandingResult {
    /// Whether the estimate lies inside the 95 % Wilson interval of
    /// `P_3`; `None` without an estimate.
    #[must_use]
    pub fn estimate_in_interval(&self) -> Option<bool> {
        let e = self.estimate?;
        let i = self.third.wilson(Z_95)?;
        Some(i.lower <= e && e <= i.upper)
    }
}

/// Runs samples `0 .. runs` of `seed` on `g` and reduces them.
///
/// # Errors
///
/// A [`LandingError`] for an invalid geometry or a failed run.
pub fn run_landing(
    g: &LandingGeometry,
    seed: u64,
    runs: u64,
) -> Result<LandingResult, LandingError> {
    let spec = landing_spec(g)?;
    let options = DbmOptions {
        permittivity: Some(param(PERMITTIVITY, unit::PERMITTIVITY)),
        floating: g.third_charge.map(|q| Floating {
            conductor: THIRD as usize,
            charge: param(q, unit::CHARGE),
        }),
        ..DbmOptions::default()
    };
    let records = dbm_stats::run_ensemble_with(&spec, &options, seed, 0, runs)?;
    let stats = contact_statistics(&records)?;
    let centre = i64::try_from(g.nx / 2).expect("small");
    let norm = PERMITTIVITY * CELL_EDGE * (g.v_origin - g.v_counter);

    let mut third_columns = BTreeMap::new();
    let mut counter_columns = BTreeMap::new();
    let mut steps: BTreeMap<Outcome, Vec<f64>> = BTreeMap::new();
    let mut charge: BTreeMap<Outcome, Vec<f64>> = BTreeMap::new();
    for r in &records {
        let o = first_contact(r);
        steps.entry(o).or_default().push(f64::from(r.steps));
        if let Some(q) = r.terminal_charge.first() {
            charge.entry(o).or_default().push(q / norm);
        }
        if matches!(o, Outcome::Third | Outcome::Both) {
            if let Some(c) = landing_column(&spec, r, THIRD, centre) {
                *third_columns.entry(c).or_insert(0) += 1;
            }
        }
        if matches!(o, Outcome::Counter | Outcome::Both) {
            if let Some(c) = landing_column(&spec, r, COUNTER, centre) {
                *counter_columns.entry(c).or_insert(0) += 1;
            }
        }
    }
    let costs = steps
        .iter()
        .map(|(&o, s)| {
            let cost = Cost {
                runs: s.len() as u64,
                steps: mean_se(s),
                charge: charge.get(&o).and_then(|q| mean_se(q)),
            };
            (o, cost)
        })
        .collect();
    let count = |o: Outcome| Proportion {
        successes: records.iter().filter(|r| first_contact(r) == o).count() as u64,
        trials: runs,
    };
    Ok(LandingResult {
        geometry: *g,
        runs,
        third_only: count(Outcome::Third),
        counter_only: count(Outcome::Counter),
        both: count(Outcome::Both),
        neither: stats.outcome(&[]),
        third: touched(&records, THIRD),
        third_columns,
        counter_columns,
        costs,
        estimate: estimate_third(g),
    })
}

/// A labelled point of a sweep.
pub type SweepPoint = (String, LandingGeometry);

/// The base geometry of the sweeps: a 61 x 9 grid (counter row at `y = 8`),
/// a 3-cell origin electrode on row 0, a 3-cell third conductor at
/// `dx = 6`, `dy = 2` held at 0 V (the counter electrode's potential), the
/// origin at 1 V, `eta = 1`, 300 steps.
#[must_use]
pub fn base_geometry() -> LandingGeometry {
    LandingGeometry {
        nx: 61,
        ny: 9,
        origin_y: 0,
        origin_width: 3,
        dx: 6,
        dy: 2,
        third_width: 3,
        v_origin: 1.0,
        v_counter: 0.0,
        v3: 0.0,
        third_charge: None,
        eta: 1.0,
        max_steps: 300,
    }
}

/// The sweep over the lateral offset `dx`.
#[must_use]
pub fn sweep_dx() -> Vec<SweepPoint> {
    [4, 6, 8, 12, 20, 28]
        .into_iter()
        .map(|dx| {
            (
                format!("dx = {dx}"),
                LandingGeometry {
                    dx,
                    ..base_geometry()
                },
            )
        })
        .collect()
}

/// The sweep over the vertical offset `dy`.
#[must_use]
pub fn sweep_dy() -> Vec<SweepPoint> {
    [0, 2, 4, 6]
        .into_iter()
        .map(|dy| {
            (
                format!("dy = {dy}"),
                LandingGeometry {
                    dy,
                    ..base_geometry()
                },
            )
        })
        .collect()
}

/// The sweep over the third conductor's potential `V3`.
#[must_use]
pub fn sweep_v3() -> Vec<SweepPoint> {
    [1.0, 0.5, 0.0, -0.5, -1.0]
        .into_iter()
        .map(|v3| {
            (
                format!("V3 = {v3}"),
                LandingGeometry {
                    v3,
                    ..base_geometry()
                },
            )
        })
        .collect()
}

/// The sweep over the growth exponent, at the base geometry and at a
/// nearer third conductor (`dx = 4`, `dy = 1`).
#[must_use]
pub fn sweep_eta() -> Vec<SweepPoint> {
    let mut points = Vec::new();
    for (name, dx, dy) in [("base", 6, 2), ("near", 4, 1)] {
        for eta in [0.0, 0.5, 1.0, 2.0] {
            points.push((
                format!("{name}, eta = {eta}"),
                LandingGeometry {
                    dx,
                    dy,
                    eta,
                    ..base_geometry()
                },
            ));
        }
    }
    points
}

/// The mirrored geometry: a 31 x 13 grid, the origin on the middle row, the
/// counter electrode the top row and the third conductor the full bottom
/// row at the counter electrode's potential. `P_3 = P_C` by symmetry.
#[must_use]
pub fn mirrored_geometry(eta: f64) -> LandingGeometry {
    LandingGeometry {
        nx: 31,
        ny: 13,
        origin_y: 6,
        origin_width: 3,
        dx: 0,
        dy: -6,
        third_width: 31,
        v_origin: 1.0,
        v_counter: 0.0,
        v3: 0.0,
        third_charge: None,
        eta,
        max_steps: 300,
    }
}

/// The floating third conductor (issue #365): the lateral offset `dx` at
/// zero net charge, then the net charge `Q3` at the base offset, in units of
/// `eps h (V_O - V_C)`.
#[must_use]
pub fn sweep_floating() -> Vec<SweepPoint> {
    let base = base_geometry();
    let unit = PERMITTIVITY * CELL_EDGE * (base.v_origin - base.v_counter);
    let mut points: Vec<SweepPoint> = [4, 6, 8, 12, 20, 28]
        .into_iter()
        .map(|dx| {
            (
                format!("floating, Q3 = 0, dx = {dx}"),
                LandingGeometry {
                    dx,
                    third_charge: Some(0.0),
                    ..base
                },
            )
        })
        .collect();
    points.extend([-2.0, -1.0, 1.0, 2.0].map(|q| {
        (
            format!("floating, Q3 = {q}, dx = 6"),
            LandingGeometry {
                third_charge: Some(q * unit),
                ..base
            },
        )
    }));
    points
}

/// Runs every point of a sweep; point `i` uses seed `seed + i`.
///
/// # Errors
///
/// As [`run_landing`].
pub fn run_sweep(
    points: &[SweepPoint],
    seed: u64,
    runs: u64,
) -> Result<Vec<(String, LandingResult)>, LandingError> {
    points
        .iter()
        .enumerate()
        .map(|(i, (label, g))| Ok((label.clone(), run_landing(g, seed + i as u64, runs)?)))
        .collect()
}

/// Runs per point of the report's sweeps.
pub const REPORT_RUNS: u64 = 200;

/// The blocks of `docs/reports/m7-three-conductor-landing.md`, in order.
pub const REPORT_BLOCKS: [&str; 7] = ["dx", "dy", "v3", "eta", "mirrored", "histogram", "floating"];

/// The Markdown body of report block `name` (one of [`REPORT_BLOCKS`]):
/// seeds `355_100 ..` are fixed per block, [`REPORT_RUNS`] runs per point.
/// `None` for an unknown name.
///
/// # Errors
///
/// As [`run_landing`].
pub fn report_block(name: &str) -> Result<Option<String>, LandingError> {
    let sweep = |points: Vec<SweepPoint>, seed| -> Result<Option<String>, LandingError> {
        let rows = run_sweep(&points, seed, REPORT_RUNS)?;
        Ok(Some(format!(
            "{}\n{}",
            render_probabilities(&rows),
            render_costs(&rows)
        )))
    };
    match name {
        "dx" => sweep(sweep_dx(), 355_100),
        "dy" => sweep(sweep_dy(), 355_200),
        "v3" => sweep(sweep_v3(), 355_300),
        "eta" => sweep(sweep_eta(), 355_400),
        "floating" => sweep(sweep_floating(), 365_100),
        "mirrored" => {
            let rows = run_sweep(
                &[0.5, 1.0, 2.0].map(|eta| (format!("eta = {eta}"), mirrored_geometry(eta))),
                355_500,
                REPORT_RUNS,
            )?;
            Ok(Some(render_probabilities(&rows)))
        }
        "histogram" => Ok(Some(render_landing_histogram(&run_landing(
            &base_geometry(),
            355_600,
            REPORT_RUNS,
        )?))),
        _ => Ok(None),
    }
}

fn wilson(p: Proportion) -> String {
    let i = p.wilson(Z_95).expect("trials > 0");
    format!(
        "{:.3} [{:.3}, {:.3}]",
        p.estimate().expect("trials > 0"),
        i.lower,
        i.upper
    )
}

/// The Markdown table of outcome probabilities (Wilson intervals), the
/// field ratio and the estimate of a sweep.
#[must_use]
pub fn render_probabilities(rows: &[(String, LandingResult)]) -> String {
    let mut s = String::from(
        "| point | runs | `P(third)` | `P(counter only)` | `P(both)` | `P(neither)` | `r` | estimate | estimate inside interval |\n\
         |---|---|---|---|---|---|---|---|---|\n",
    );
    for (label, r) in rows {
        // The ratio uses the fixed V3, which a floating conductor does not have.
        let ratio = field_ratio(&r.geometry)
            .ok()
            .filter(|_| r.geometry.third_charge.is_none())
            .map_or("n/a".to_string(), |x| format!("{x:.2}"));
        let est = r.estimate.map_or("n/a".to_string(), |x| format!("{x:.3}"));
        let inside = r
            .estimate_in_interval()
            .map_or("n/a", |b| if b { "yes" } else { "no" });
        writeln!(
            s,
            "| {label} | {} | {} | {} | {} | {} | {ratio} | {est} | {inside} |",
            r.runs,
            wilson(r.third),
            wilson(r.counter_only),
            wilson(r.both),
            wilson(r.neither),
        )
        .unwrap();
    }
    s
}

fn cost_cell(c: Option<&Cost>, pick: fn(&Cost) -> Option<(f64, f64)>) -> String {
    c.and_then(pick)
        .map_or("n/a".to_string(), |(m, se)| format!("{m:.2} ± {se:.2}"))
}

/// The Markdown table of the cost of each outcome: steps to contact and the
/// origin's terminal charge in units of `eps h (V_O - V_C)`.
#[must_use]
pub fn render_costs(rows: &[(String, LandingResult)]) -> String {
    let mut s = String::from(
        "| point | steps, third | steps, counter | `Q_0`, third | `Q_0`, counter |\n|---|---|---|---|---|\n",
    );
    for (label, r) in rows {
        let t = r.costs.get(&Outcome::Third);
        let c = r.costs.get(&Outcome::Counter);
        writeln!(
            s,
            "| {label} | {} | {} | {} | {} |",
            cost_cell(t, |x| x.steps),
            cost_cell(c, |x| x.steps),
            cost_cell(t, |x| x.charge),
            cost_cell(c, |x| x.charge),
        )
        .unwrap();
    }
    s
}

/// The Markdown table of the landing columns of one result: per column
/// relative to the centre column, the runs that landed there on `T` and on
/// `C`.
#[must_use]
pub fn render_landing_histogram(result: &LandingResult) -> String {
    let mut columns: Vec<i64> = result
        .third_columns
        .keys()
        .chain(result.counter_columns.keys())
        .copied()
        .collect();
    columns.sort_unstable();
    columns.dedup();
    let mut s =
        String::from("| column | landings on third | landings on counter |\n|---|---|---|\n");
    for c in columns {
        writeln!(
            s,
            "| {c:+} | {} | {} |",
            result.third_columns.get(&c).copied().unwrap_or(0),
            result.counter_columns.get(&c).copied().unwrap_or(0)
        )
        .unwrap();
    }
    s
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn base_spec_has_three_disjoint_conductors() {
        let spec = landing_spec(&base_geometry()).unwrap();
        assert_eq!(spec.conductors.len(), 3);
        assert_eq!(spec.conductors[0].cells.len(), 3);
        assert_eq!(spec.conductors[1].cells.len(), 61);
        assert_eq!(spec.conductors[2].cells.len(), 3);
    }

    #[test]
    fn invalid_geometries_are_refused() {
        let g = base_geometry();
        let bad = [
            LandingGeometry { dx: 0, dy: 0, ..g },
            LandingGeometry { dy: 8, ..g },
            LandingGeometry { dy: -1, ..g },
            LandingGeometry { dx: 40, ..g },
            LandingGeometry { origin_y: 8, ..g },
            LandingGeometry {
                third_width: 0,
                ..g
            },
        ];
        for b in bad {
            assert!(
                matches!(landing_spec(&b), Err(LandingError::Geometry(_))),
                "{b:?}"
            );
        }
    }

    fn record(contacts: &[(u32, u32)]) -> DbmRecord {
        DbmRecord {
            stop: crate::dbm::StopReason::Contact,
            steps: 0,
            grown: Vec::new(),
            chosen_field: Vec::new(),
            contacts: contacts
                .iter()
                .map(|&(conductor, step)| crate::dbm::Contact { conductor, step })
                .collect(),
            path_resistance: Vec::new(),
            terminal_charge: Vec::new(),
            energy: None,
        }
    }

    #[test]
    fn first_contact_is_the_earliest_set() {
        assert_eq!(first_contact(&record(&[(THIRD, 4)])), Outcome::Third);
        assert_eq!(first_contact(&record(&[(COUNTER, 4)])), Outcome::Counter);
        assert_eq!(
            first_contact(&record(&[(COUNTER, 4), (THIRD, 4)])),
            Outcome::Both
        );
        assert_eq!(
            first_contact(&record(&[(THIRD, 3), (COUNTER, 4)])),
            Outcome::Third
        );
        assert_eq!(first_contact(&record(&[])), Outcome::Neither);
        // The origin's own contacts are not a landing.
        assert_eq!(first_contact(&record(&[(ORIGIN, 0)])), Outcome::Neither);
    }

    #[test]
    fn estimate_matches_its_formula() {
        // Mirrored: equal distances and potentials, r = 1, estimate 1/2.
        let m = mirrored_geometry(1.0);
        assert!((field_ratio(&m).unwrap() - 1.0).abs() < 1e-12);
        assert!((estimate_third(&m).unwrap() - 0.5).abs() < 1e-12);
        // Eden-like growth is outside the estimate.
        assert_eq!(estimate_third(&mirrored_geometry(0.0)), None);
        // A third conductor at the origin's potential has no field.
        let g = LandingGeometry {
            v3: 1.0,
            ..base_geometry()
        };
        assert_eq!(estimate_third(&g), Some(0.0));
    }
}
