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
//! The floating third conductor is not part of this sweep: it runs in the
//! landing sweep ([`FLOATING_IN_LANDING`], issue #365).
//!
//! **Outcome (issue #64).** The sweep meets its criterion. The full radial
//! case ([`RADIAL_FULL`]) gives `D = 1.752 +- 0.010` and **fails** the
//! dimension criterion against [`D_DLA`] by about 4 standard errors; the
//! rim check ([`RIM_CHECK`]) rules out the grounded rim as the cause. The
//! numbers and the discussion are in `docs/reports/m7-dbm-statistics.md`.
//!
//! **Outcome (issue #188).** [`analyse_size`] re-reduces the same records.
//! Off-lattice DLA measured with the same estimator over the same masses
//! would give 1.713 ([`dla_effective_dimension`], from the published
//! correction-to-scaling fits [`DLA_CORRECTIONS`]), so the excess belongs to
//! the lattice model at these sizes. The finite-size extrapolation at the
//! published exponent [`DLA_CORRECTION_EXPONENT`] gives `D_inf = 1.723 +-
//! 0.046`, consistent with [`D_DLA`]. Lattice anisotropy and the rim are
//! ruled out as the cause. The restated criterion is a written decision in
//! `docs/roadmap.md`.
//!
//! Every geometry, voltage, seed and run count here is a test input,
//! `assumed` (`docs/data-provenance.md`, row "`dbm_validation` inputs").

use std::fmt::Write as _;

use crate::dbm::{Conductor, DbmRecord, DbmSpec, StopReason, StopSet};
use crate::dbm_stats::{
    self, contact_statistics, fourfold_harmonic, gyration_dimension, largest_extent,
    local_dimensions, monotone_increase, rms_gyration_dimension, touched, CorrectionExponent,
    DimensionEstimate, FourfoldHarmonic, GyrationCentre, GyrationWindow, LocalDimensions,
    MonotoneCheck, Proportion, RmsDimension, SizeExtrapolation, StatsError,
};
use crate::numerics::line_fit;
use crate::numerics::stencil::{Grid, Settings};
use crate::parameter::{unit, Parameter};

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

/// Where the floating third conductor is run (issues #64, #365): the lattice
/// stencil now has the zero-net-charge constraint
/// (`numerics::stencil::solve_floating`), used by `dbm_landing`.
pub const FLOATING_IN_LANDING: &str = "run in the three-conductor landing sweep, not here: see `docs/reports/m7-three-conductor-landing.md` (issue #365)";

/// The cell edge of the validation grids (m). Assumed; the growth and the
/// statistics do not depend on it (every field scales by `1 / h`).
pub const CELL_EDGE: f64 = 1e-9;

fn volts(v: f64) -> Parameter {
    Parameter::assumed(v, unit::VOLTAGE)
}

fn eta_one() -> Parameter {
    Parameter::assumed(1.0, unit::DIMENSIONLESS)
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

/// Ceiling on the standard error of `D` for [`RADIAL_CI`]. The reduced case's
/// standard error is about 0.044, so 0.06 leaves about 35 % margin while
/// still failing a pipeline whose error has blown up: without it the
/// [`RadialResult::criterion`] could pass vacuously. Shared by
/// `crates/frenkel/tests/dbm_stats.rs` and [`crate::validation_report`].
pub const RADIAL_CI_MAX_SE: f64 = 0.06;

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
    p.wilson_cell(4, " | ").expect("trials > 0")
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
        "| floating | - | - | - | - | - | - | - |\n\nFloating third conductor: {FLOATING_IN_LANDING}.\n"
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

// ---------------------------------------------------------------------------
// Issue #188: why the full radial case exceeds D_DLA.
// ---------------------------------------------------------------------------

/// The correction-to-scaling exponent of 2-D DLA, `nu = 0.33 +- 0.06`.
///
/// R. C. Ball, N. E. Bowler, L. M. Sander and E. Somfai, Phys. Rev. E 66,
/// 026109 (2002), doi:10.1103/PhysRevE.66.026109, arXiv:cond-mat/0108252v2,
/// **\[read\]**: Fig. 3 gives `nu = 0.33 +- 0.06` from the slope of
/// `dXi / d ln N` against `Xi`, and the text states that all lengths share
/// it. The same value is used by E. Somfai, R. C. Ball, N. E. Bowler and
/// L. M. Sander, "Correction to scaling analysis of diffusion-limited
/// aggregation", Physica A 325, 19 (2003), doi:10.1016/S0378-4371(03)00178-X,
/// arXiv:cond-mat/0210637v2, **\[read\]**, and by the channel paper of
/// [`D_DLA`] (its Fig. 1).
pub const DLA_CORRECTION_EXPONENT: f64 = 0.33;

/// The uncertainty `0.06` on [`DLA_CORRECTION_EXPONENT`] (Ball et al. 2002,
/// Fig. 3 caption, **\[read\]**).
pub const DLA_CORRECTION_EXPONENT_UNCERTAINTY: f64 = 0.06;

/// The coefficients of the fits `R(N) = R_hat N^(1/D) (1 + R_tilde N^-nu)`
/// of off-lattice DLA, with `D = 1.711` and `nu = 0.33`, for the seed-origin
/// gyration radius `R_gyr` and the seed-to-centre-of-mass distance `R_M`.
///
/// `R_gyr`: `R_hat = 0.501(1)`, `R_tilde = 0.12(2)`; Ball et al. (2002),
/// Table II, and Somfai et al. (2003), Table 1, both **\[read\]**.
/// `R_M = sqrt(<|(1/N) sum r_N'|^2>)`: `R_hat = 0.016(1)`, `R_tilde = 22(6)`;
/// Somfai et al. (2003), Table 1, **\[read\]**. Only the ratios
/// `R_hat_M / R_hat_gyr` and the `R_tilde`, `nu` and `D` enter
/// [`dla_effective_dimension`], so the particle-size unit of the paper does
/// not matter.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct DlaCorrections {
    /// `D` of the fits.
    pub dimension: f64,
    /// `nu` of the fits.
    pub exponent: f64,
    /// `R_hat` of `R_gyr`.
    pub gyration_amplitude: f64,
    /// `R_tilde` of `R_gyr`.
    pub gyration_correction: f64,
    /// `R_hat` of `R_M`.
    pub offset_amplitude: f64,
    /// `R_tilde` of `R_M`.
    pub offset_correction: f64,
}

/// The published central values (see [`DlaCorrections`]).
pub const DLA_CORRECTIONS: DlaCorrections = DlaCorrections {
    dimension: 1.711,
    exponent: DLA_CORRECTION_EXPONENT,
    gyration_amplitude: 0.501,
    gyration_correction: 0.12,
    offset_amplitude: 0.016,
    offset_correction: 22.0,
};

/// The quoted uncertainties of the [`DLA_CORRECTIONS`] coefficients that
/// [`dla_effective_dimension_range`] varies, in the order exponent,
/// `R_tilde_gyr`, `R_hat_M`, `R_tilde_M` (Ball et al. 2002 and Somfai et al.
/// 2003, **\[read\]**).
pub const DLA_CORRECTION_UNCERTAINTIES: [f64; 4] = [0.06, 0.02, 0.001, 6.0];

impl DlaCorrections {
    /// `R_gyr(N)` and `R_M(N)` of the fits.
    fn radii(&self, n: f64) -> (f64, f64) {
        let s = n.powf(1.0 / self.dimension);
        let c = n.powf(-self.exponent);
        (
            self.gyration_amplitude * s * (1.0 + self.gyration_correction * c),
            self.offset_amplitude * s * (1.0 + self.offset_correction * c),
        )
    }
}

/// The dimension that off-lattice DLA, as fitted by [`DLA_CORRECTIONS`],
/// gives for [`dbm_stats::rms_gyration_dimension`] over `masses`: `1 / slope`
/// of `ln R` on `ln N`, with `R = R_gyr` about the seed, or
/// `R = sqrt(R_gyr^2 - R_M^2)` about the centre of mass (for each cluster
/// `|r - r_cm|^2` averages to `|r|^2 - |r_cm|^2`, **\[textbook\]**).
///
/// The fits of Ball et al. reach down to about `N = 66` (`N^-0.33 = 0.25`,
/// the edge of their Fig. 6), so a window from 50 cells extrapolates them
/// slightly.
#[must_use]
pub fn dla_effective_dimension(
    c: &DlaCorrections,
    masses: &[u32],
    centre: dbm_stats::GyrationCentre,
) -> f64 {
    let ln_n: Vec<f64> = masses.iter().map(|&m| f64::from(m).ln()).collect();
    let ln_r: Vec<f64> = masses
        .iter()
        .map(|&m| {
            let (g, o) = c.radii(f64::from(m));
            match centre {
                dbm_stats::GyrationCentre::Seed => g.ln(),
                dbm_stats::GyrationCentre::CentreOfMass => 0.5 * (g * g - o * o).ln(),
            }
        })
        .collect();
    line_fit(&ln_n, &ln_r).map_or(f64::NAN, |f| 1.0 / f.slope)
}

/// The range of [`dla_effective_dimension`] when each coefficient of
/// [`DLA_CORRECTION_UNCERTAINTIES`] moves by its quoted uncertainty, one at a
/// time: `(lowest, highest)`.
#[must_use]
pub fn dla_effective_dimension_range(
    masses: &[u32],
    centre: dbm_stats::GyrationCentre,
) -> (f64, f64) {
    let mut lo = f64::INFINITY;
    let mut hi = f64::NEG_INFINITY;
    for (i, u) in DLA_CORRECTION_UNCERTAINTIES.iter().enumerate() {
        for sign in [-1.0, 1.0] {
            let mut c = DLA_CORRECTIONS;
            let field = match i {
                0 => &mut c.exponent,
                1 => &mut c.gyration_correction,
                2 => &mut c.offset_amplitude,
                _ => &mut c.offset_correction,
            };
            *field += sign * u;
            let d = dla_effective_dimension(&c, masses, centre);
            lo = lo.min(d);
            hi = hi.max(d);
        }
    }
    (lo, hi)
}

/// The size analysis of a radial case (issue #188).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct SizeCase {
    /// Windows of the lower and upper cut-off table.
    pub cutoffs: &'static [GyrationWindow],
    /// The ladder of sub-windows of the extrapolation.
    pub ladder: &'static [GyrationWindow],
    /// The masses at which the 4-fold harmonic is reported.
    pub harmonic_masses: &'static [u32],
    /// The masses at which `R_M / R_gyr` is compared with DLA.
    pub offset_masses: &'static [u32],
}

const fn w(n_min: u32, n_max: u32, points: u32) -> GyrationWindow {
    GyrationWindow {
        n_min,
        n_max,
        points,
    }
}

/// The size analysis of [`RADIAL_FULL`] (`docs/reports/m7-dbm-statistics.md`,
/// block `radial-size`): six cut-off windows, ten factor-2 sub-windows from
/// 25 to 1000 cells, the harmonic at 200 and 1000 cells, and `R_M / R_gyr`
/// at five masses.
pub const SIZE_FULL: SizeCase = SizeCase {
    cutoffs: &[
        w(50, 200, 12),
        w(50, 500, 12),
        w(100, 400, 12),
        w(100, 1000, 12),
        w(200, 1000, 12),
        w(500, 1000, 12),
    ],
    ladder: &[
        w(25, 50, 8),
        w(35, 70, 8),
        w(50, 100, 8),
        w(70, 140, 8),
        w(100, 200, 8),
        w(140, 280, 8),
        w(200, 400, 8),
        w(280, 560, 8),
        w(400, 800, 8),
        w(500, 1000, 8),
    ],
    harmonic_masses: &[200, 1000],
    offset_masses: &[50, 111, 202, 450, 1000],
};

/// The free-exponent range of the extrapolation: `x` from 0.05 to 2.00 in
/// steps of 0.01.
pub const FREE_EXPONENT: CorrectionExponent = CorrectionExponent::Free {
    lo: 0.05,
    hi: 2.0,
    points: 196,
};

/// The result of [`analyse_size`].
#[derive(Debug, Clone, PartialEq)]
pub struct SizeAnalysis {
    /// The radial case.
    pub case: RadialCase,
    /// The estimate on each cut-off window.
    pub cutoffs: Vec<DimensionEstimate>,
    /// The local dimensions on the ladder.
    pub local: LocalDimensions,
    /// The extrapolation at `x` = [`DLA_CORRECTION_EXPONENT`].
    pub fixed: SizeExtrapolation,
    /// The extrapolation at a least-squares `x` ([`FREE_EXPONENT`]).
    pub free: SizeExtrapolation,
    /// The ensemble-rms dimension about the seed, on the case's window.
    pub seed_rms: RmsDimension,
    /// The same about the centre of mass.
    pub centre_rms: RmsDimension,
    /// `(N, R_M / R_gyr measured, R_M / R_gyr of DLA)` at the offset masses.
    pub offsets: Vec<(u32, f64, f64)>,
    /// The 4-fold harmonic at each harmonic mass.
    pub harmonics: Vec<FourfoldHarmonic>,
    /// The largest distance of a grown cell from the seed, over all runs.
    pub extent: f64,
}

impl SizeAnalysis {
    /// The criterion of issue #64 applied to the extrapolated `D_inf` at
    /// the fixed exponent: `(|D_inf - D_DLA|, 2 sqrt(SE^2 + sigma^2))`.
    #[must_use]
    pub fn extrapolated_criterion(&self) -> (f64, f64) {
        let se = self.fixed.dimension_standard_error;
        (
            (self.fixed.dimension - D_DLA).abs(),
            2.0 * (se * se + D_DLA_UNCERTAINTY * D_DLA_UNCERTAINTY).sqrt(),
        )
    }
}

/// Analyses the records of a radial case for the causes of issue #188.
///
/// # Errors
///
/// A [`StatsError`] from any estimator (a window outside the runs' reach,
/// too few runs).
pub fn analyse_size(
    case: &RadialCase,
    size: &SizeCase,
    records: &[DbmRecord],
) -> Result<SizeAnalysis, StatsError> {
    let spec = radial_spec(case);
    let grid = &spec.grid;
    let origin = &spec.conductors[spec.origin].cells;
    let cutoffs = size
        .cutoffs
        .iter()
        .map(|w| gyration_dimension(grid, origin, records, *w))
        .collect::<Result<Vec<_>, _>>()?;
    let local = local_dimensions(grid, origin, records, size.ladder)?;
    let fixed = local.extrapolate(CorrectionExponent::Fixed(DLA_CORRECTION_EXPONENT))?;
    let free = local.extrapolate(FREE_EXPONENT)?;
    let masses = case.window.masses()?;
    let seed_rms = rms_gyration_dimension(grid, origin, records, &masses, GyrationCentre::Seed)?;
    let centre_rms =
        rms_gyration_dimension(grid, origin, records, &masses, GyrationCentre::CentreOfMass)?;
    let offset_rms = |m: u32, c| rms_gyration_dimension(grid, origin, records, &[m - 1, m], c);
    let mut offsets = Vec::with_capacity(size.offset_masses.len());
    for &m in size.offset_masses {
        let g = offset_rms(m, GyrationCentre::Seed)?.rms_radius[1];
        let c = offset_rms(m, GyrationCentre::CentreOfMass)?.rms_radius[1];
        let (dg, dm) = DLA_CORRECTIONS.radii(f64::from(m));
        offsets.push((m, (g * g - c * c).max(0.0).sqrt() / g, dm / dg));
    }
    let harmonics = size
        .harmonic_masses
        .iter()
        .map(|&m| fourfold_harmonic(grid, origin, records, m))
        .collect::<Result<Vec<_>, _>>()?;
    Ok(SizeAnalysis {
        case: *case,
        cutoffs,
        local,
        fixed,
        free,
        seed_rms,
        centre_rms,
        offsets,
        harmonics,
        extent: largest_extent(grid, origin, records, case.window.n_max),
    })
}

/// Runs a radial case once and returns both its dimension estimate and its
/// size analysis (one ensemble serves both report blocks).
///
/// # Errors
///
/// As [`run_radial`] and [`analyse_size`].
pub fn run_radial_with_size(
    case: &RadialCase,
    size: &SizeCase,
) -> Result<(RadialResult, SizeAnalysis), StatsError> {
    let spec = radial_spec(case);
    let records = dbm_stats::run_ensemble(&spec, case.seed, 0, case.runs)?;
    let estimate = gyration_dimension(
        &spec.grid,
        &spec.conductors[spec.origin].cells,
        &records,
        case.window,
    )?;
    let analysis = analyse_size(case, size, &records)?;
    Ok((
        RadialResult {
            case: *case,
            estimate,
        },
        analysis,
    ))
}

fn pm(x: f64, se: f64) -> String {
    format!("{x:.3} +- {se:.3}")
}

/// The Markdown block of the size analysis in the report.
#[must_use]
pub fn render_size(a: &SizeAnalysis) -> String {
    let mut s = String::new();
    let c = &a.case;
    writeln!(
        s,
        "Records of the full case (seed {}, {} runs, rim radius {} cells).\n",
        c.seed, c.runs, c.outer_radius
    )
    .unwrap();
    s.push_str("**Cut-offs.**\n\n| masses | `D` | SE_D |\n|---|---|---|\n");
    for e in &a.cutoffs {
        writeln!(
            s,
            "| {} to {} | {:.3} | {:.3} |",
            e.masses[0],
            e.masses[e.masses.len() - 1],
            e.dimension,
            e.dimension_standard_error
        )
        .unwrap();
    }
    s.push_str(
        "\n**Local dimensions** (factor-2 sub-windows, 8 masses each).\n\n\
         | masses | N_k (geometric mean) | `D_k` | SE |\n|---|---|---|---|\n",
    );
    for ((w, m), (d, se)) in a
        .local
        .windows
        .iter()
        .zip(&a.local.mass)
        .zip(a.local.dimensions())
    {
        writeln!(
            s,
            "| {} to {} | {m:.1} | {d:.3} | {se:.3} |",
            w.n_min, w.n_max
        )
        .unwrap();
    }
    let (dev, bound) = a.extrapolated_criterion();
    let f = &a.free;
    writeln!(
        s,
        "\n**Extrapolation** `D_k = D_inf + a N_k^-x` (least squares over the \
         sub-windows, jackknife errors over runs). `x` = {DLA_CORRECTION_EXPONENT} \
         fixed: `D_inf` = {}, `a` = {}; |D_inf - {D_DLA}| = {dev:.3}, bound \
         2 sqrt(SE^2 + sigma^2) = {bound:.3}: {}. `x` free (0.05 to 2.00): \
         `x` = {:.2} +- {:.2}{}, `D_inf` = {}.",
        pm(a.fixed.dimension, a.fixed.dimension_standard_error),
        pm(a.fixed.amplitude, a.fixed.amplitude_standard_error),
        if dev <= bound { "passes" } else { "fails" },
        f.exponent,
        f.exponent_standard_error.unwrap_or(0.0),
        if f.exponent_at_bound {
            " (at an end of the range)"
        } else {
            ""
        },
        pm(f.dimension, f.dimension_standard_error),
    )
    .unwrap();
    let m = &a.seed_rms.masses;
    let seed_dla = dla_effective_dimension(&DLA_CORRECTIONS, m, GyrationCentre::Seed);
    let seed_rng = dla_effective_dimension_range(m, GyrationCentre::Seed);
    let cm_dla = dla_effective_dimension(&DLA_CORRECTIONS, m, GyrationCentre::CentreOfMass);
    let cm_rng = dla_effective_dimension_range(m, GyrationCentre::CentreOfMass);
    s.push_str(
        "\n**Matched comparison** (ensemble-rms radius, masses of the full case; \
         DLA: the published correction-to-scaling fits over the same masses, \
         range from moving one coefficient by its quoted error).\n\n\
         | centre | `D` here | SE | off-lattice DLA | DLA range |\n|---|---|---|---|---|\n",
    );
    for (name, r, d, rng) in [
        ("seed", &a.seed_rms, seed_dla, seed_rng),
        ("centre of mass", &a.centre_rms, cm_dla, cm_rng),
    ] {
        writeln!(
            s,
            "| {name} | {:.3} | {:.3} | {d:.3} | {:.3} to {:.3} |",
            r.dimension, r.dimension_standard_error, rng.0, rng.1
        )
        .unwrap();
    }
    s.push_str("\n| N | `R_M / R_gyr` here | off-lattice DLA |\n|---|---|---|\n");
    for (n, ours, dla) in &a.offsets {
        writeln!(s, "| {n} | {ours:.3} | {dla:.3} |").unwrap();
    }
    s.push_str("\n**Anisotropy and rim.** ");
    let h: Vec<String> = a
        .harmonics
        .iter()
        .map(|h| format!("{:.3} +- {:.3} at N = {}", h.mean, h.standard_error, h.mass))
        .collect();
    let rg_max = a
        .cutoffs
        .last()
        .map_or(0.0, |e| e.mean_radius[e.mean_radius.len() - 1]);
    writeln!(
        s,
        "`<cos 4 theta>` of the grown cells about the seed: {}. Largest distance \
         of a grown cell from the seed: {:.1} cells; rim radius / that distance = \
         {:.2}; rim radius / mean R_g at N = {} = {:.2}.",
        h.join("; "),
        a.extent,
        c.outer_radius as f64 / a.extent,
        c.window.n_max,
        c.outer_radius as f64 / rg_max
    )
    .unwrap();
    s
}

// ---------------------------------------------------------------------------
// Issue #196: the 20-fold ensemble that tells D_inf = 1.712 from 1.752.
// ---------------------------------------------------------------------------

/// The lattice model's full-window effective dimension at 50 to 1000 cells,
/// `1.752 +- 0.010`.
///
/// This is frenkel's own measurement of [`RADIAL_FULL`]
/// (`docs/reports/m7-dbm-statistics.md`, section 3, block `radial-full`). It
/// is not a published value and not reference data: it is the *alternative*
/// hypothesis that [`RADIAL_RESOLVE`]'s ensemble has to tell apart from
/// [`D_DLA`]. At 64 runs the extrapolated `D_inf = 1.723 +- 0.046` is
/// consistent with both, which is why M7's dimension clause stayed open
/// (issue #188, `docs/roadmap.md`).
pub const D_EFFECTIVE_LATTICE: f64 = 1.752;

/// The standard error `0.010` of [`D_EFFECTIVE_LATTICE`], from the same block.
pub const D_EFFECTIVE_LATTICE_UNCERTAINTY: f64 = 0.010;

/// The 20-fold ensemble of issue #196: [`RADIAL_FULL`]'s geometry and mass
/// window exactly, a fresh seed and 1300 runs.
///
/// **Why 1300 runs.** The standard error of `D_inf` falls as `1 / sqrt(runs)`,
/// so 1300 runs shrink 64 runs' `0.046` by `sqrt(64 / 1300) = 0.222`, to about
/// `0.010` — the resolution report section 3.1 says the test needs. The
/// criterion bound `2 sqrt(SE^2 + sigma^2)` is then about `0.020`, while
/// [`D_DLA`] and [`D_EFFECTIVE_LATTICE`] are `0.040` apart, so the test
/// separates them unless `D_inf` lands near their midpoint 1.732. That
/// inconclusive branch is a real outcome, reported by [`Discrimination`]
/// rather than left to the reader.
///
/// **Why the geometry is taken from [`RADIAL_FULL`] instead of repeated.** The
/// operator ruling of 2026-11-13 fixes "the same spec and rim radius as
/// `radial-full`"; reading the fields from that constant is how the two cannot
/// drift apart.
///
/// The ensemble is longer than any single machine wants to hold, so it is run
/// in shards of a sample sub-range ([`run_shard`]) and merged
/// ([`merge_shards`]). The split is exact: sample `s` is a pure function of
/// `(seed, s)` (`dbm_stats::run_ensemble`), which is the same property the
/// thread-count determinism rests on.
pub const RADIAL_RESOLVE: RadialCase = RadialCase {
    outer_radius: RADIAL_FULL.outer_radius,
    window: RADIAL_FULL.window,
    seed: 196_001,
    runs: 1300,
};

/// Why a shard of a radial ensemble could not be run, read or merged.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum ShardError {
    /// The ensemble itself failed.
    Stats(StatsError),
    /// The sample range is empty, or runs past the case's `runs`.
    Range {
        /// First sample of the shard.
        first: u32,
        /// Samples asked for.
        count: u64,
        /// Samples the case has.
        runs: u64,
    },
    /// A run stopped before the window's largest mass. For a radial case that
    /// means its path reached the rim, which is an error and not a dropped
    /// sample (`docs/reports/m7-dbm-statistics.md`, section 3).
    StoppedEarly {
        /// The sample index, so the run can be reproduced on its own.
        sample: u32,
        /// Cells the run grew.
        grown: usize,
        /// Cells the window needs.
        needed: u32,
    },
    /// The text is not a shard record file of a known format version.
    NotShardRecords,
    /// A header or record line is missing or malformed; 1-based.
    Line(usize),
    /// Shards of different radial cases were merged.
    CaseMismatch,
    /// No shard covers this sample.
    Gap(u32),
    /// Two shards cover this sample.
    Overlap(u32),
}

impl std::fmt::Display for ShardError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Stats(e) => write!(f, "{e}"),
            Self::Range { first, count, runs } => write!(
                f,
                "sample range {first} .. {} is empty or past the case's {runs} runs",
                u64::from(*first) + count
            ),
            Self::StoppedEarly {
                sample,
                grown,
                needed,
            } => write!(
                f,
                "sample {sample} grew {grown} cells, the window needs {needed}: \
                 its path reached the rim"
            ),
            Self::NotShardRecords => f.write_str("not shard records of a known format version"),
            Self::Line(n) => write!(f, "malformed line {n}"),
            Self::CaseMismatch => f.write_str("the shards are of different radial cases"),
            Self::Gap(s) => write!(f, "no shard covers sample {s}"),
            Self::Overlap(s) => write!(f, "two shards cover sample {s}"),
        }
    }
}

impl std::error::Error for ShardError {}

impl From<StatsError> for ShardError {
    fn from(e: StatsError) -> Self {
        Self::Stats(e)
    }
}

/// The first line of a shard record file: the format name and its version.
const SHARD_FORMAT: &str = "frenkel-m7-radial-shard 1";

/// One shard's growth records: the case, the first sample, and the grown-cell
/// list of each run in sample order.
///
/// The transport carries cell indices (`u32`) and nothing else. Every
/// reduction the radial case uses — [`crate::dbm_stats::gyration_dimension`],
/// [`crate::dbm_stats::local_dimensions`],
/// [`crate::dbm_stats::rms_gyration_dimension`],
/// [`crate::dbm_stats::fourfold_harmonic`] and
/// [`crate::dbm_stats::largest_extent`] — reads only `DbmRecord::grown`, so no
/// floating-point value crosses the shard boundary and there is no round-trip
/// to get wrong. The fields a reduction never reads (`chosen_field`,
/// `contacts`, `path_resistance`, `terminal_charge`, `energy`) belong to the
/// three-conductor sweep and are not carried.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ShardRecords {
    /// The case the shard is of.
    pub case: RadialCase,
    /// The shard's first sample index.
    pub first: u32,
    /// The grown cells of each run, in sample order from `first`.
    pub grown: Vec<Vec<u32>>,
}

/// The cells a run of `case` must grow for the window's largest mass: the
/// origin conductor is one cell, so `n_max - 1`.
fn cells_needed(case: &RadialCase) -> u32 {
    case.window.n_max - 1
}

/// Checks that `first .. first + count` is a non-empty range inside
/// `case.runs`.
fn check_range(case: &RadialCase, first: u32, count: u64) -> Result<(), ShardError> {
    let end = u64::from(first) + count;
    if count == 0 || end > case.runs {
        return Err(ShardError::Range {
            first,
            count,
            runs: case.runs,
        });
    }
    Ok(())
}

/// Runs samples `first .. first + count` of `case` and renders them as shard
/// records ([`parse_shard`] reads them back).
///
/// This is the whole of what a shard does: no reduction runs here, so a shard
/// never produces a number, only the growth records the merge reduces.
///
/// # Errors
///
/// [`ShardError::Range`] for an empty or out-of-range sample range,
/// [`ShardError::Stats`] if a run fails, and [`ShardError::StoppedEarly`],
/// naming the sample, if a run's path reached the rim.
pub fn run_shard(case: &RadialCase, first: u32, count: u64) -> Result<String, ShardError> {
    check_range(case, first, count)?;
    let spec = radial_spec(case);
    let records = dbm_stats::run_ensemble(&spec, case.seed, first, count)?;
    render_shard(case, first, &records)
}

/// Renders `records`, the runs of samples `first ..`, as shard records.
///
/// # Errors
///
/// As [`run_shard`], less the ensemble's own failures.
pub fn render_shard(
    case: &RadialCase,
    first: u32,
    records: &[DbmRecord],
) -> Result<String, ShardError> {
    check_range(case, first, records.len() as u64)?;
    let needed = cells_needed(case);
    // One line of about 6 characters per cell, plus the header.
    let mut s = String::with_capacity(records.len() * (needed as usize) * 6 + 256);
    writeln!(s, "{SHARD_FORMAT}").unwrap();
    for (key, value) in [
        ("outer_radius", case.outer_radius as u64),
        ("n_min", u64::from(case.window.n_min)),
        ("n_max", u64::from(case.window.n_max)),
        ("points", u64::from(case.window.points)),
        ("seed", case.seed),
        ("runs", case.runs),
        ("first", u64::from(first)),
        ("count", records.len() as u64),
    ] {
        writeln!(s, "{key} {value}").unwrap();
    }
    for (i, r) in records.iter().enumerate() {
        // A radial run that reached the window ends on the step limit; one
        // that reached the rim ends on contact, with too few cells. Refusing
        // here names the sample, which the reduction's RunTooShort cannot.
        if r.grown.len() < needed as usize || r.stop != StopReason::StepLimit {
            return Err(ShardError::StoppedEarly {
                sample: first + i as u32,
                grown: r.grown.len(),
                needed,
            });
        }
        write!(s, "{}", first + i as u32).unwrap();
        for c in &r.grown {
            write!(s, " {c}").unwrap();
        }
        s.push('\n');
    }
    Ok(s)
}

/// Reads shard records written by [`render_shard`].
///
/// # Errors
///
/// [`ShardError::NotShardRecords`] for text that is not this format,
/// [`ShardError::Line`] for a missing or malformed line, and
/// [`ShardError::Range`] if the header's sample range is empty or past the
/// case's run count.
pub fn parse_shard(text: &str) -> Result<ShardRecords, ShardError> {
    let mut lines = text.lines().enumerate();
    let (_, first_line) = lines.next().ok_or(ShardError::NotShardRecords)?;
    if first_line.trim_end() != SHARD_FORMAT {
        return Err(ShardError::NotShardRecords);
    }
    let mut header = [0_u64; 8];
    for (slot, key) in header.iter_mut().zip([
        "outer_radius",
        "n_min",
        "n_max",
        "points",
        "seed",
        "runs",
        "first",
        "count",
    ]) {
        let (n, line) = lines.next().ok_or(ShardError::Line(2))?;
        let value = line
            .strip_prefix(key)
            .and_then(|rest| rest.strip_prefix(' '))
            .and_then(|v| v.trim().parse::<u64>().ok())
            .ok_or(ShardError::Line(n + 1))?;
        *slot = value;
    }
    let to_u32 = |v: u64, n: usize| u32::try_from(v).map_err(|_| ShardError::Line(n));
    let case = RadialCase {
        outer_radius: usize::try_from(header[0]).map_err(|_| ShardError::Line(2))?,
        window: GyrationWindow {
            n_min: to_u32(header[1], 3)?,
            n_max: to_u32(header[2], 4)?,
            points: to_u32(header[3], 5)?,
        },
        seed: header[4],
        runs: header[5],
    };
    let first = to_u32(header[6], 8)?;
    let count = header[7];
    check_range(&case, first, count)?;
    let mut grown = Vec::with_capacity(count as usize);
    for i in 0..count {
        let (n, line) = lines.next().ok_or(ShardError::Line(10 + i as usize))?;
        let mut fields = line.split_ascii_whitespace();
        let sample: u32 = fields
            .next()
            .and_then(|f| f.parse().ok())
            .ok_or(ShardError::Line(n + 1))?;
        if u64::from(sample) != u64::from(first) + i {
            return Err(ShardError::Line(n + 1));
        }
        let cells = fields
            .map(|f| f.parse::<u32>().map_err(|_| ShardError::Line(n + 1)))
            .collect::<Result<Vec<u32>, _>>()?;
        if cells.len() < cells_needed(&case) as usize {
            return Err(ShardError::StoppedEarly {
                sample,
                grown: cells.len(),
                needed: cells_needed(&case),
            });
        }
        grown.push(cells);
    }
    Ok(ShardRecords { case, first, grown })
}

/// Concatenates shards into the records of one whole ensemble, in sample
/// order.
///
/// The shards may be given in any order and need not be of equal length, but
/// together they must cover `0 .. case.runs` exactly once: a gap, an overlap
/// or a short set is refused, never silently reduced as a smaller ensemble.
///
/// The records returned carry the grown cells and nothing else
/// ([`ShardRecords`]), which is all the radial reductions read.
///
/// # Errors
///
/// [`ShardError::CaseMismatch`] for shards of different cases,
/// [`ShardError::Overlap`] and [`ShardError::Gap`] for a cover that is not
/// exact.
pub fn merge_shards(shards: Vec<ShardRecords>) -> Result<(RadialCase, Vec<DbmRecord>), ShardError> {
    let mut shards = shards;
    let case = shards.first().ok_or(ShardError::Gap(0))?.case;
    if shards.iter().any(|s| s.case != case) {
        return Err(ShardError::CaseMismatch);
    }
    shards.sort_by_key(|s| s.first);
    let mut cursor = 0_u64;
    let mut records = Vec::with_capacity(case.runs as usize);
    for s in shards {
        let first = u64::from(s.first);
        if first < cursor {
            return Err(ShardError::Overlap(s.first));
        }
        if first > cursor {
            return Err(ShardError::Gap(cursor as u32));
        }
        cursor += s.grown.len() as u64;
        records.extend(s.grown.into_iter().map(|grown| DbmRecord {
            stop: StopReason::StepLimit,
            steps: grown.len() as u32,
            grown,
            chosen_field: Vec::new(),
            contacts: Vec::new(),
            path_resistance: Vec::new(),
            terminal_charge: Vec::new(),
            energy: None,
        }));
    }
    if cursor != case.runs {
        return Err(ShardError::Gap(cursor as u32));
    }
    Ok((case, records))
}

/// Reduces records that are already in hand — merged shards, or an ensemble
/// run in one piece — exactly as [`run_radial_with_size`] reduces the ones it
/// runs itself.
///
/// # Errors
///
/// As [`run_radial`] and [`analyse_size`].
pub fn reduce_radial_with_size(
    case: &RadialCase,
    size: &SizeCase,
    records: &[DbmRecord],
) -> Result<(RadialResult, SizeAnalysis), StatsError> {
    let spec = radial_spec(case);
    let estimate = gyration_dimension(
        &spec.grid,
        &spec.conductors[spec.origin].cells,
        records,
        case.window,
    )?;
    let analysis = analyse_size(case, size, records)?;
    Ok((
        RadialResult {
            case: *case,
            estimate,
        },
        analysis,
    ))
}

/// Which of [`D_DLA`] and [`D_EFFECTIVE_LATTICE`] the extrapolated `D_inf` is
/// consistent with, each at the criterion's `2 sqrt(SE^2 + sigma^2)`.
///
/// This is the question the operator ruling of 2026-11-13 asks the ensemble to
/// answer, and all four answers are results. Only [`Self::DlaOnly`] closes
/// M7's dimension clause.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Discrimination {
    /// 1.712 is supported and 1.752 is excluded: the dimension criterion
    /// holds.
    DlaOnly,
    /// 1.752 is supported and 1.712 is excluded: the criterion fails at a
    /// resolved error, which is a result and not a failure to deliver.
    EffectiveOnly,
    /// Neither is excluded. `D_inf` sits near the midpoint 1.732, where the
    /// interval reaches both, so the ensemble does not separate them.
    Inconclusive,
    /// Both are excluded: `D_inf` agrees with neither value.
    Neither,
}

impl Discrimination {
    /// The verdict as a sentence, for the report.
    #[must_use]
    pub fn verdict(self) -> &'static str {
        match self {
            Self::DlaOnly => {
                "1.712 is supported and 1.752 is excluded, so the dimension criterion holds"
            }
            Self::EffectiveOnly => {
                "1.752 is supported and 1.712 is excluded, so the dimension criterion fails at \
                 a resolved error"
            }
            Self::Inconclusive => {
                "neither is excluded, so the ensemble does not tell 1.712 from 1.752"
            }
            Self::Neither => "both are excluded, so D_inf agrees with neither value",
        }
    }
}

/// The two-sided test of `D_inf` against both hypotheses.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct DiscriminationTest {
    /// `(|D_inf - D_DLA|, 2 sqrt(SE^2 + D_DLA_UNCERTAINTY^2))`.
    pub dla: (f64, f64),
    /// `(|D_inf - D_EFFECTIVE_LATTICE|, 2 sqrt(SE^2 + D_EFFECTIVE_LATTICE_UNCERTAINTY^2))`.
    pub effective: (f64, f64),
    /// Which hypotheses survive.
    pub outcome: Discrimination,
}

/// Tests an extrapolated `D_inf` and its standard error against [`D_DLA`] and
/// [`D_EFFECTIVE_LATTICE`] (issue #196).
///
/// Each half is the criterion of issue #64 applied to one reference value,
/// `|D_inf - value| <= 2 sqrt(SE^2 + sigma^2)`, which is what the operator
/// ruling's "distinguished at 2 sigma" asks for. The two halves share the same
/// `D_inf` and the same standard error, so they are not independent tests of
/// independent quantities: they are one interval read against two values.
#[must_use]
pub fn discriminate(dimension: f64, standard_error: f64) -> DiscriminationTest {
    let se = standard_error;
    let against = |value: f64, sigma: f64| {
        (
            (dimension - value).abs(),
            2.0 * (se * se + sigma * sigma).sqrt(),
        )
    };
    let dla = against(D_DLA, D_DLA_UNCERTAINTY);
    let effective = against(D_EFFECTIVE_LATTICE, D_EFFECTIVE_LATTICE_UNCERTAINTY);
    let outcome = match (dla.0 <= dla.1, effective.0 <= effective.1) {
        (true, false) => Discrimination::DlaOnly,
        (false, true) => Discrimination::EffectiveOnly,
        (true, true) => Discrimination::Inconclusive,
        (false, false) => Discrimination::Neither,
    };
    DiscriminationTest {
        dla,
        effective,
        outcome,
    }
}

impl SizeAnalysis {
    /// [`discriminate`] applied to this analysis's fixed-exponent
    /// extrapolation (issue #196).
    #[must_use]
    pub fn discrimination(&self) -> DiscriminationTest {
        discriminate(self.fixed.dimension, self.fixed.dimension_standard_error)
    }
}

/// The Markdown block of the discriminating ensemble in the report
/// (issue #196).
///
/// `result` and `a` must be the two halves of one
/// [`reduce_radial_with_size`] of the same records.
#[must_use]
pub fn render_resolve(result: &RadialResult, a: &SizeAnalysis) -> String {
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
    writeln!(
        s,
        "**Full window.** `nu` = {:.4} +- {:.4} (standard error over runs); \
         `D` = 1 / `nu` = {:.3} +- {:.3}.\n",
        e.nu, e.nu_standard_error, e.dimension, e.dimension_standard_error
    )
    .unwrap();
    s.push_str(
        "**Local dimensions** (factor-2 sub-windows, 8 masses each).\n\n\
         | masses | N_k (geometric mean) | `D_k` | SE |\n|---|---|---|---|\n",
    );
    for ((w, m), (d, se)) in a
        .local
        .windows
        .iter()
        .zip(&a.local.mass)
        .zip(a.local.dimensions())
    {
        writeln!(
            s,
            "| {} to {} | {m:.1} | {d:.3} | {se:.3} |",
            w.n_min, w.n_max
        )
        .unwrap();
    }
    let f = &a.free;
    writeln!(
        s,
        "\n**Extrapolation** `D_k = D_inf + a N_k^-x` (least squares over the \
         sub-windows, jackknife errors over runs). `x` = {DLA_CORRECTION_EXPONENT} \
         fixed: `D_inf` = {}, `a` = {}. `x` free (0.05 to 2.00): `x` = {:.2} \
         +- {:.2}{}, `D_inf` = {}.\n",
        pm(a.fixed.dimension, a.fixed.dimension_standard_error),
        pm(a.fixed.amplitude, a.fixed.amplitude_standard_error),
        f.exponent,
        f.exponent_standard_error.unwrap_or(0.0),
        if f.exponent_at_bound {
            " (at an end of the range)"
        } else {
            ""
        },
        pm(f.dimension, f.dimension_standard_error),
    )
    .unwrap();
    let t = a.discrimination();
    let say = |(dev, bound): (f64, f64)| {
        if dev <= bound {
            "supported"
        } else {
            "excluded"
        }
    };
    writeln!(
        s,
        "**Discrimination at 2 sigma.** {D_DLA} +- {:.3} (2-D DLA, Somfai et al. \
         2003): |D_inf - {D_DLA}| = {:.3}, bound 2 sqrt(SE^2 + sigma^2) = \
         {:.3}: {}. {D_EFFECTIVE_LATTICE} +- {:.3} (the lattice model's \
         full-window effective value at 50 to 1000 cells, section 3): \
         |D_inf - {D_EFFECTIVE_LATTICE}| = {:.3}, bound {:.3}: {}. \
         Verdict: {}.\n",
        D_DLA_UNCERTAINTY,
        t.dla.0,
        t.dla.1,
        say(t.dla),
        D_EFFECTIVE_LATTICE_UNCERTAINTY,
        t.effective.0,
        t.effective.1,
        say(t.effective),
        t.outcome.verdict()
    )
    .unwrap();
    write!(
        s,
        "**Rim.** Largest distance of a grown cell from the seed over the {} \
         runs: {:.1} cells; rim radius / that distance = {:.2}. No run reached \
         the rim (one that did would be an error, not a dropped sample).",
        e.runs(),
        a.extent,
        c.outer_radius as f64 / a.extent
    )
    .unwrap();
    s.push('\n');
    s
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn dla_prediction_without_correction_is_the_dimension() {
        let masses = GyrationWindow {
            n_min: 50,
            n_max: 1000,
            points: 16,
        }
        .masses()
        .unwrap();
        let mut c = DLA_CORRECTIONS;
        c.gyration_correction = 0.0;
        let seed = dla_effective_dimension(&c, &masses, GyrationCentre::Seed);
        assert!((seed - c.dimension).abs() < 1e-12, "{seed}");
        c.offset_correction = 0.0;
        let cm = dla_effective_dimension(&c, &masses, GyrationCentre::CentreOfMass);
        assert!((cm - c.dimension).abs() < 1e-12, "{cm}");
        // A positive R_tilde lowers the local slope of ln R, raising D.
        let full = dla_effective_dimension(&DLA_CORRECTIONS, &masses, GyrationCentre::Seed);
        assert!(full > DLA_CORRECTIONS.dimension);
        let (lo, hi) = dla_effective_dimension_range(&masses, GyrationCentre::Seed);
        assert!(lo < full && full < hi);
    }
}
