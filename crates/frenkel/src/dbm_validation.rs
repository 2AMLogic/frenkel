//! M7 validation cases for DBM growth statistics (issue #64), and the text of
//! `docs/reports/m7-dbm-statistics.md`.
//!
//! Two published-physics checks close M7 (`docs/roadmap.md`):
//!
//! 1. **Fractal dimension at `eta = 1` in 2-D.** [`radial_spec`] grows a
//!    cluster from one cell at the centre of a disc-shaped grid whose rim
//!    is a grounded conductor, the radial geometry of the dielectric
//!    breakdown model. [`crate::dbm_stats::gyration_dimension`] estimates
//!    `D` from the radius of gyration. The reference is the 2-D
//!    diffusion-limited-aggregation (DLA) value [`D_DLA`], with the
//!    identification of DBM at `eta = 1` with DLA stated in the same paper
//!    (see [`D_DLA`]).
//! 2. **Contact probability against a third conductor's bias.**
//!    [`three_conductor_spec`] grows from a point electrode between a
//!    grounded counter electrode and a third, driven electrode at `V3`; the
//!    probability that the path reaches the third electrode must rise
//!    monotonically as `V3` moves away from the origin's potential
//!    ([`crate::dbm_stats::monotone_increase`]).
//!
//! The floating third conductor is **not available**: see
//! [`FLOATING_UNAVAILABLE`].
//!
//! **Outcome (issue #64).** The sweep meets its criterion. The full radial
//! case ([`RADIAL_FULL`]) gives `D = 1.752 +- 0.010` and **fails** the
//! dimension criterion against [`D_DLA`] by about 4 standard errors; the
//! rim check ([`RIM_CHECK`]) rules out the grounded rim as the cause. The
//! numbers and the discussion are in `docs/reports/m7-dbm-statistics.md`.
//!
//! Every geometry, voltage, seed and run count here is a test input,
//! `assumed` (`docs/data-provenance.md`, row "`dbm_validation` inputs").

use std::fmt::Write as _;

use crate::dbm::{Conductor, DbmSpec, StopSet, EXPONENT_UNIT, VOLTAGE_UNIT};
use crate::dbm_stats::{
    self, contact_statistics, gyration_dimension, monotone_increase, touched, DimensionEstimate,
    GyrationWindow, MonotoneCheck, Proportion, StatsError, Z_95,
};
use crate::numerics::stencil::{Grid, Settings};
use crate::parameter::{Parameter, Source};

/// The 2-D DLA fractal dimension, `D = 1.712`.
///
/// E. Somfai, R. C. Ball, J. P. DeVita and L. M. Sander, "Diffusion-limited
/// aggregation in channel geometry", Phys. Rev. E 68, 020401(R) (2003),
/// doi:10.1103/PhysRevE.68.020401, arXiv:cond-mat/0304458v2. Citation mark
/// **\[read\]** (the arXiv full text, v2): the abstract and text give
/// `D = 1.712 +- 0.002` for off-lattice DLA in a channel and state that it
/// is the same as in radial geometry; the introduction states that DBM
/// "allows growth proportional to the field gradient to the exponent eta"
/// and that "DLA is regained for eta = 1". The value is an asymptotic
/// (large-cluster, off-lattice) one; see [`D_DLA_UNCERTAINTY`] and the
/// report for what that means at lattice cluster sizes.
///
/// The value usually quoted for the model itself, "about 1.7" from
/// L. Niemeyer, L. Pietronero and H. J. Wiesmann, Phys. Rev. Lett. 52, 1033
/// (1984), doi:10.1103/PhysRevLett.52.1033, is **\[abstract\]** only: the
/// publisher's full text returned HTTP 401 and no open copy is listed
/// (OpenAlex and Semantic Scholar report it closed), so no number is taken
/// from it.
pub const D_DLA: f64 = 1.712;

/// The standard uncertainty `0.002` the same paper quotes on [`D_DLA`]
/// (Somfai et al. 2003, **\[read\]**).
pub const D_DLA_UNCERTAINTY: f64 = 0.002;

/// Why the floating third conductor cannot be run (issue #64).
pub const FLOATING_UNAVAILABLE: &str = "unavailable: `dbm::run` solves with \
`numerics::stencil`, which has no zero-net-charge constraint for a floating \
conductor; #57 added that constraint to the field-map solve, not to the lattice \
stencil";

/// The cell edge of the validation grids (m). Assumed; the growth and the
/// statistics do not depend on it (every field scales by `1 / h`).
pub const CELL_EDGE: f64 = 1e-9;

fn volts(v: f64) -> Parameter {
    Parameter::new(v, VOLTAGE_UNIT, Source::Assumed, None)
}

fn eta_one() -> Parameter {
    Parameter::new(1.0, EXPONENT_UNIT, Source::Assumed, None)
}

/// A radial fractal-dimension case.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct RadialCase {
    /// Radius `R` (cells) of the grounded rim: the grid is
    /// `(2R + 1) x (2R + 1) x 1` and every cell whose centre is at least `R`
    /// from the centre cell's is in the rim conductor.
    pub outer_radius: usize,
    /// The mass window of the fit; `n_max - 1` cells are grown.
    pub window: GyrationWindow,
    /// The growth seed.
    pub seed: u64,
    /// Runs (samples `0 .. runs`).
    pub runs: u64,
}

/// The reduced case of the CI test (`crates/frenkel/tests/dbm_stats.rs`):
/// a rim of radius 24, masses 10 to 80, 24 runs. Sized for a debug build
/// (about 7 s of CPU per run); its standard error is about three times the
/// full case's.
pub const RADIAL_CI: RadialCase = RadialCase {
    outer_radius: 24,
    window: GyrationWindow {
        n_min: 10,
        n_max: 80,
        points: 10,
    },
    seed: 64_001,
    runs: 24,
};

/// The full case of the report (`cargo run --release --example
/// m7_dbm_statistics`): a rim of radius 100, masses 50 to 1000, 64 runs.
pub const RADIAL_FULL: RadialCase = RadialCase {
    outer_radius: 100,
    window: GyrationWindow {
        n_min: 50,
        n_max: 1000,
        points: 16,
    },
    seed: 64_002,
    runs: 64,
};

/// The rim check of the report: the same window (masses 20 to 200) and
/// seed with the rim at 30 and at 100 cells, 32 runs each. It tests whether
/// the grounded rim, not the growth itself, sets the measured dimension.
pub const RIM_CHECK: [RadialCase; 2] = [
    RadialCase {
        outer_radius: 30,
        window: GyrationWindow {
            n_min: 20,
            n_max: 200,
            points: 12,
        },
        seed: 64_500,
        runs: 32,
    },
    RadialCase {
        outer_radius: 100,
        window: GyrationWindow {
            n_min: 20,
            n_max: 200,
            points: 12,
        },
        seed: 64_500,
        runs: 32,
    },
];

/// The Markdown block of the rim check: one line per case.
#[must_use]
pub fn render_rim_check(results: &[RadialResult]) -> String {
    let mut s = String::from(
        "| rim radius (cells) | runs | masses | `D` | SE_D |\n|---|---|---|---|---|\n",
    );
    for r in results {
        let e = &r.estimate;
        writeln!(
            s,
            "| {} | {} | {} to {} | {:.3} | {:.3} |",
            r.case.outer_radius,
            e.runs(),
            r.case.window.n_min,
            r.case.window.n_max,
            e.dimension,
            e.dimension_standard_error
        )
        .unwrap();
    }
    s
}

/// The radial spec of `case`: a 1 V centre cell (the origin), a 0 V rim at
/// radius `outer_radius`, `eta = 1`, no threshold, `n_max - 1` steps,
/// stopping on contact with the rim, and the default solver settings.
///
/// # Panics
///
/// Panics if `outer_radius` is zero or `window.n_max` is below 2.
#[must_use]
pub fn radial_spec(case: &RadialCase) -> DbmSpec {
    let r = case.outer_radius;
    assert!(r > 0 && case.window.n_max >= 2);
    let side = 2 * r + 1;
    let grid = Grid::new(side, side, 1, CELL_EDGE).expect("valid grid");
    let centre = grid.index(r, r, 0).expect("centre") as u32;
    let r2 = (r * r) as i64;
    let rim = (0..grid.cell_count())
        .filter(|&i| {
            let (x, y, _) = grid.coords(i);
            let (dx, dy) = (x as i64 - r as i64, y as i64 - r as i64);
            dx * dx + dy * dy >= r2
        })
        .map(|i| i as u32)
        .collect();
    DbmSpec {
        grid,
        conductors: vec![
            Conductor {
                cells: vec![centre],
                voltage: volts(1.0),
            },
            Conductor {
                cells: rim,
                voltage: volts(0.0),
            },
        ],
        origin: 0,
        eta: eta_one(),
        threshold: None,
        max_steps: case.window.n_max - 1,
        stop_on: StopSet::AllButOrigin,
        solver: Settings::default(),
    }
}

/// The result of a radial case.
#[derive(Debug, Clone, PartialEq)]
pub struct RadialResult {
    /// The case.
    pub case: RadialCase,
    /// The estimate.
    pub estimate: DimensionEstimate,
}

impl RadialResult {
    /// The pass criterion of issue #64:
    /// `|D - D_DLA| <= 2 sqrt(SE_D^2 + sigma^2)` with `sigma` =
    /// [`D_DLA_UNCERTAINTY`]. Returns `(|D - D_DLA|, bound)`.
    #[must_use]
    pub fn criterion(&self) -> (f64, f64) {
        let se = self.estimate.dimension_standard_error;
        let bound = 2.0 * (se * se + D_DLA_UNCERTAINTY * D_DLA_UNCERTAINTY).sqrt();
        ((self.estimate.dimension - D_DLA).abs(), bound)
    }
}

/// Runs a radial case and estimates its fractal dimension.
///
/// # Errors
///
/// A [`StatsError`] if a run fails or does not reach `n_max` cells (it
/// touched the rim first).
pub fn run_radial(case: &RadialCase) -> Result<RadialResult, StatsError> {
    let spec = radial_spec(case);
    let records = dbm_stats::run_ensemble(&spec, case.seed, 0, case.runs)?;
    let estimate = gyration_dimension(
        &spec.grid,
        &spec.conductors[spec.origin].cells,
        &records,
        case.window,
    )?;
    Ok(RadialResult {
        case: *case,
        estimate,
    })
}

/// The three-conductor sweep.
#[derive(Debug, Clone, PartialEq)]
pub struct SweepCase {
    /// The values of `V3` (V), in the order the probability should rise.
    pub v3: Vec<f64>,
    /// The seed of point `i` is `seed + i`.
    pub seed: u64,
    /// Runs per point.
    pub runs: u64,
}

/// The sweep of the CI test and the report: `V3` = 1, 0.5, 0, -0.5, -1 V,
/// 400 runs each.
#[must_use]
pub fn sweep_case() -> SweepCase {
    SweepCase {
        v3: vec![1.0, 0.5, 0.0, -0.5, -1.0],
        seed: 64_100,
        runs: 400,
    }
}

/// Grid of the three-conductor case: 21 x 13 cells.
pub const SWEEP_NX: usize = 21;
/// See [`SWEEP_NX`].
pub const SWEEP_NY: usize = 13;

/// The three-conductor spec at `v3`: on a `21 x 13 x 1` grid, the origin is
/// the centre cell `(10, 6)` at 1 V, conductor 1 is the top row (`y = 12`)
/// at 0 V and conductor 2 is the bottom row (`y = 0`) at `v3`. `eta = 1`,
/// no threshold, 200 steps, stopping on contact with either row. The two
/// rows are 6 cells from the origin, so at `v3 = 0` the case is symmetric.
#[must_use]
pub fn three_conductor_spec(v3: f64) -> DbmSpec {
    let grid = Grid::new(SWEEP_NX, SWEEP_NY, 1, CELL_EDGE).expect("valid grid");
    let row = |y| {
        (0..SWEEP_NX)
            .map(|x| grid.index(x, y, 0).expect("in grid") as u32)
            .collect::<Vec<u32>>()
    };
    let origin = grid.index(SWEEP_NX / 2, SWEEP_NY / 2, 0).expect("centre") as u32;
    DbmSpec {
        grid,
        conductors: vec![
            Conductor {
                cells: vec![origin],
                voltage: volts(1.0),
            },
            Conductor {
                cells: row(SWEEP_NY - 1),
                voltage: volts(0.0),
            },
            Conductor {
                cells: row(0),
                voltage: volts(v3),
            },
        ],
        origin: 0,
        eta: eta_one(),
        threshold: None,
        max_steps: 200,
        stop_on: StopSet::AllButOrigin,
        solver: Settings::default(),
    }
}

/// One point of the sweep.
#[derive(Debug, Clone, PartialEq)]
pub struct SweepPoint {
    /// `V3` (V).
    pub v3: f64,
    /// Runs whose path touched the third conductor (index 2).
    pub third: Proportion,
    /// Runs whose path touched the counter electrode (index 1).
    pub counter: Proportion,
    /// Runs that touched neither (step limit or no candidate).
    pub neither: Proportion,
}

/// The result of the sweep.
#[derive(Debug, Clone, PartialEq)]
pub struct SweepResult {
    /// The case.
    pub case: SweepCase,
    /// One point per `V3`, in sweep order.
    pub points: Vec<SweepPoint>,
    /// The monotone check on `third`.
    pub monotone: MonotoneCheck,
}

/// Runs the sweep.
///
/// # Errors
///
/// A [`StatsError`] if a run fails, or for fewer than two sweep points.
pub fn run_sweep(case: &SweepCase) -> Result<SweepResult, StatsError> {
    let mut points = Vec::with_capacity(case.v3.len());
    for (i, &v3) in case.v3.iter().enumerate() {
        let spec = three_conductor_spec(v3);
        let records = dbm_stats::run_ensemble(&spec, case.seed + i as u64, 0, case.runs)?;
        let stats = contact_statistics(&records)?;
        points.push(SweepPoint {
            v3,
            third: touched(&records, 2),
            counter: touched(&records, 1),
            neither: stats.outcome(&[]),
        });
    }
    let monotone = monotone_increase(&points.iter().map(|p| p.third).collect::<Vec<_>>())?;
    Ok(SweepResult {
        case: case.clone(),
        points,
        monotone,
    })
}

fn wilson_cell(p: Proportion) -> String {
    let i = p.wilson(Z_95).expect("trials > 0");
    format!(
        "{:.4} | [{:.4}, {:.4}]",
        p.estimate().expect("trials > 0"),
        i.lower,
        i.upper
    )
}

/// The Markdown block of the sweep in the report.
#[must_use]
pub fn render_sweep(result: &SweepResult) -> String {
    let mut s = String::new();
    let c = &result.case;
    writeln!(
        s,
        "Grid {SWEEP_NX} x {SWEEP_NY} x 1, origin 1 V at the centre, counter \
         electrode 0 V (top row), third electrode at `V3` (bottom row), \
         `eta` = 1, {} runs per point, seed {} + point index.\n",
        c.runs, c.seed
    )
    .unwrap();
    s.push_str(
        "| `V3` (V) | third: k | P(third) | 95 % Wilson | counter: k | P(counter) | 95 % Wilson | neither: k |\n",
    );
    s.push_str("|---|---|---|---|---|---|---|---|\n");
    for p in &result.points {
        writeln!(
            s,
            "| {:+.2} | {} | {} | {} | {} | {} |",
            p.v3,
            p.third.successes,
            wilson_cell(p.third),
            p.counter.successes,
            wilson_cell(p.counter),
            p.neither.successes
        )
        .unwrap();
    }
    writeln!(
        s,
        "| floating | - | - | - | - | - | - | - |\n\nFloating third conductor: {FLOATING_UNAVAILABLE}.\n"
    )
    .unwrap();
    let z: Vec<String> = result
        .monotone
        .adjacent_z
        .iter()
        .map(|z| format!("{z:.2}"))
        .collect();
    writeln!(
        s,
        "Monotone check on P(third): adjacent rises in standard errors of the \
         difference {}; first to last {:.2}; criterion (no adjacent fall beyond \
         -2, first to last above 3) {}.",
        z.join(", "),
        result.monotone.overall_z,
        if result.monotone.holds {
            "holds"
        } else {
            "fails"
        }
    )
    .unwrap();
    s
}

/// The Markdown block of a radial case in the report.
#[must_use]
pub fn render_radial(result: &RadialResult) -> String {
    let mut s = String::new();
    let c = &result.case;
    let e = &result.estimate;
    let side = 2 * c.outer_radius + 1;
    writeln!(
        s,
        "Grid {side} x {side} x 1, rim radius {} cells, `eta` = 1, seed {}, \
         {} runs, masses {} to {} cells ({} log-spaced points).\n",
        c.outer_radius,
        c.seed,
        e.runs(),
        c.window.n_min,
        c.window.n_max,
        e.masses.len()
    )
    .unwrap();
    s.push_str("| N (cells) | mean R_g (cell edges) |\n|---|---|\n");
    for (m, r) in e.masses.iter().zip(&e.mean_radius) {
        writeln!(s, "| {m} | {r:.3} |").unwrap();
    }
    let (dev, bound) = result.criterion();
    writeln!(
        s,
        "\n`nu` = {:.4} +- {:.4} (standard error over runs); \
         `D` = 1 / `nu` = {:.3} +- {:.3}. Reference {D_DLA} +- {D_DLA_UNCERTAINTY}; \
         |D - D_ref| = {:.3}, bound 2 sqrt(SE^2 + sigma^2) = {:.3}: {}.",
        e.nu,
        e.nu_standard_error,
        e.dimension,
        e.dimension_standard_error,
        dev,
        bound,
        if dev <= bound { "passes" } else { "fails" }
    )
    .unwrap();
    s
}
