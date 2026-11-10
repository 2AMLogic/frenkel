//! M7: where the percolation model's first conducting chain lands when a
//! third conductor stands beside the stressed gap (issue #368, part 1).
//!
//! The geometry is that of [`crate::dbm_landing`]: the origin electrode `O`,
//! the counter electrode `C` and a third conductor `T`, on a 2-D grid of
//! cells. The percolation model of [`crate::percolation`] has no growth from
//! a conductor, so this module fixes what "lands on a conductor" means there
//! (`docs/design/m7-growth.md`, section 7, which also marks which parts are a
//! modelling choice and which are standard):
//!
//! - **Outcome.** Defects are added one at a time. The run ends at the first
//!   defect after which a chain of defective cells joins `O` to `T`, to `C`,
//!   or to both ([`Outcome::Both`], the same defect). A chain joining `T` to
//!   `C` without `O` is not an outcome. If the cells are exhausted first
//!   (a conductor with no oxide neighbour, or no cell with weight), the
//!   outcome is [`Outcome::Neither`].
//! - **Touching.** The conductors are metal: their cells are never defective.
//!   A defective cell touches a conductor when a face neighbour of it is a
//!   cell of that conductor ([`crate::percolation::Detector::with_conductors`]).
//! - **Field.** Defect `i` is drawn with probability proportional to the weight
//!   `w_i = (E_i / E_max)^eta` of the oxide cell ([`weights`]), `E_i` the field
//!   magnitude of the lattice Laplace solution with the three conductors
//!   pinned and no grown path ([`lattice_field`]). The field model
//!   [`FieldModel::Uniform`] sets every weight to 1: the field-independent
//!   limit, in which the outcome follows the geometry alone.
//!
//! No source read for this project gives a per-cell defect rate law for a
//! non-uniform field, so the power-law weight is a modelling choice (it has
//! the form of the DBM growth weight, so one exponent `eta` serves both
//! models); the published E-model and power-law forms of the generation rate
//! are not used (`docs/design/m7-growth.md`, section 7). The draw is
//! [`crate::percolation::WeightedOrder`], keyed `(seed, sample, draw)`.
//!
//! Every geometry, potential, seed and run count is a test input, `assumed`
//! (`docs/data-provenance.md`, row "`percolation_landing` inputs").

use std::fmt::Write as _;

use crate::dbm_landing::{
    landing_spec, LandingError, LandingGeometry, Outcome, CELL_EDGE, COUNTER, ORIGIN, THIRD,
};
use crate::dbm_stats::{Proportion, Z_95};
use crate::lattice::{Lattice, NeighbourRule};
use crate::numerics::stencil::{solve, Problem, Settings};
use crate::parameter::{Parameter, Source};
use crate::percolation::{Detector, WeightedOrder};
use crate::rng::run_samples;

/// How the per-cell defect weights are set.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum FieldModel {
    /// Every oxide cell has weight 1: the field-independent limit.
    Uniform,
    /// `w_i = (E_i / E_max)^eta` with `E_i` the Laplace-solution field
    /// magnitude ([`lattice_field`]) and `eta >= 0` (`eta = 0` is
    /// [`FieldModel::Uniform`]).
    Laplace {
        /// The weight exponent.
        eta: f64,
    },
}

/// A percolation landing problem: the lattice, the conductors (index 0 the
/// origin, 1 the counter electrode, 2 the third, as in
/// [`crate::dbm_landing`]) and the per-cell weights.
#[derive(Debug, Clone, PartialEq)]
pub struct Setup {
    lattice: Lattice,
    rule: NeighbourRule,
    conductors: Vec<Vec<u32>>,
    weights: Vec<f64>,
}

impl Setup {
    /// A setup from its parts. `weights` has one entry per cell; the entries
    /// of conductor cells are ignored (set to 0).
    ///
    /// # Panics
    ///
    /// Panics if `weights` has the wrong length or a weight is negative or
    /// not finite, or if a conductor cell is outside the lattice.
    #[must_use]
    pub fn from_parts(
        lattice: Lattice,
        rule: NeighbourRule,
        conductors: Vec<Vec<u32>>,
        mut weights: Vec<f64>,
    ) -> Self {
        assert_eq!(weights.len(), lattice.cell_count() as usize);
        for cells in &conductors {
            for &c in cells {
                weights[c as usize] = 0.0;
            }
        }
        Self {
            lattice,
            rule,
            conductors,
            weights,
        }
    }

    /// The setup of the three-conductor geometry `g` under `model`, with
    /// face-sharing neighbours.
    ///
    /// # Errors
    ///
    /// A [`LandingError`] for an invalid geometry or a failed field solve.
    pub fn new(g: &LandingGeometry, model: FieldModel) -> Result<Self, LandingError> {
        let spec = landing_spec(g)?;
        let (nx, ny, nz) = spec.grid.dims();
        let dim = |n: usize| LandingError::Geometry(format!("dimension {n} too large"));
        let lattice = Lattice::from_cells(
            u32::try_from(nx).map_err(|_| dim(nx))?,
            u32::try_from(ny).map_err(|_| dim(ny))?,
            u32::try_from(nz).map_err(|_| dim(nz))?,
            Parameter::new(CELL_EDGE, "m", Source::Assumed, None),
        )
        .map_err(|e| LandingError::Geometry(e.to_string()))?;
        let conductors: Vec<Vec<u32>> = spec.conductors.iter().map(|c| c.cells.clone()).collect();
        let weights = match model {
            FieldModel::Uniform => vec![1.0; lattice.cell_count() as usize],
            FieldModel::Laplace { eta } => weights(&lattice_field(g)?, eta),
        };
        Ok(Self::from_parts(
            lattice,
            NeighbourRule::Face,
            conductors,
            weights,
        ))
    }

    /// The per-cell weights (0 on conductor cells).
    #[must_use]
    pub fn weights(&self) -> &[f64] {
        &self.weights
    }
}

/// `w_i = (E_i / E_max)^eta` for each cell of `field` (0 where `E_max` is 0:
/// then every weight is 1 for `eta = 0` and the field carries no
/// information). `eta = 0` gives weight 1 everywhere.
///
/// # Panics
///
/// Panics if `eta` is negative or not finite.
#[must_use]
pub fn weights(field: &[f64], eta: f64) -> Vec<f64> {
    assert!(eta.is_finite() && eta >= 0.0, "eta must be >= 0");
    let max = field.iter().copied().fold(0.0, f64::max);
    field
        .iter()
        .map(|&e| {
            if eta == 0.0 {
                1.0
            } else if max > 0.0 {
                (e / max).powf(eta)
            } else {
                0.0
            }
        })
        .collect()
}

/// The field magnitude `E_i` (V/m) at every cell of the three-conductor grid
/// of `g`: the Laplace solution of the lattice stencil
/// ([`crate::numerics::stencil`], coefficient 1, the conductors pinned at
/// their potentials, no flux through the outer faces), differentiated by the
/// central difference over the face neighbours of each axis
/// `g_axis = (u_+ - u_-) / (2 h)`, with a missing neighbour replaced by the
/// cell's own value (the no-flux face). `E = |grad u|`. A conductor cell gets
/// the same expression from its neighbours (its value is not used as a
/// weight).
///
/// # Errors
///
/// A [`LandingError`] for an invalid geometry or a failed solve.
pub fn lattice_field(g: &LandingGeometry) -> Result<Vec<f64>, LandingError> {
    let spec = landing_spec(g)?;
    let grid = spec.grid;
    let n = grid.cell_count();
    let mut pinned = vec![None; n];
    for c in &spec.conductors {
        for &cell in &c.cells {
            pinned[cell as usize] = Some(c.voltage.value());
        }
    }
    let coefficient = vec![1.0; n];
    let source = vec![0.0; n];
    let solution = solve(
        &grid,
        &Problem {
            coefficient: &coefficient,
            shift: None,
            source: &source,
            pinned: &pinned,
        },
        None,
        Settings::default(),
    )
    .map_err(|e| LandingError::Geometry(format!("field solve failed: {e}")))?;
    let u = &solution.values;
    let (nx, ny, nz) = grid.dims();
    let h = grid.spacing();
    let at = |x: usize, y: usize, z: usize| grid.index(x, y, z).map(|i| u[i]);
    let mut field = vec![0.0; n];
    for (i, e) in field.iter_mut().enumerate() {
        let (x, y, z) = grid.coords(i);
        let centre = u[i];
        let d = |lo: Option<f64>, hi: Option<f64>| {
            (hi.unwrap_or(centre) - lo.unwrap_or(centre)) / (2.0 * h)
        };
        let gx = d(
            x.checked_sub(1).and_then(|x| at(x, y, z)),
            (x + 1 < nx).then(|| at(x + 1, y, z)).flatten(),
        );
        let gy = d(
            y.checked_sub(1).and_then(|y| at(x, y, z)),
            (y + 1 < ny).then(|| at(x, y + 1, z)).flatten(),
        );
        let gz = d(
            z.checked_sub(1).and_then(|z| at(x, y, z)),
            (z + 1 < nz).then(|| at(x, y, z + 1)).flatten(),
        );
        *e = gx.hypot(gy).hypot(gz);
    }
    Ok(field)
}

/// The outcome of one sample.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct SampleOutcome {
    /// Which conductors the first chain from the origin reached.
    pub outcome: Outcome,
    /// The number of defects at that moment.
    pub defects: u32,
}

/// Runs sample `sample` of `seed`: draws defects in [`WeightedOrder`] until a
/// chain joins the origin to the counter electrode or the third conductor.
#[must_use]
pub fn run_sample(setup: &Setup, seed: u64, sample: u32) -> SampleOutcome {
    let mut detector = Detector::with_conductors(setup.lattice, setup.rule, &setup.conductors);
    for cell in WeightedOrder::new(seed, sample, &setup.weights) {
        detector.add(cell);
        let third = detector.conductors_connected(ORIGIN, THIRD);
        let counter = detector.conductors_connected(ORIGIN, COUNTER);
        let outcome = match (third, counter) {
            (true, true) => Outcome::Both,
            (true, false) => Outcome::Third,
            (false, true) => Outcome::Counter,
            (false, false) => continue,
        };
        return SampleOutcome {
            outcome,
            defects: detector.defect_count(),
        };
    }
    SampleOutcome {
        outcome: Outcome::Neither,
        defects: detector.defect_count(),
    }
}

/// The reduced ensemble of one geometry and field model.
#[derive(Debug, Clone, PartialEq)]
pub struct PercolationLandingResult {
    /// Samples.
    pub runs: u64,
    /// The chain reached `T` alone.
    pub third_only: Proportion,
    /// The chain reached `C` alone.
    pub counter_only: Proportion,
    /// Both, with the same defect.
    pub both: Proportion,
    /// Neither.
    pub neither: Proportion,
    /// `T` reached, alone or with `C`.
    pub third: Proportion,
    /// Mean defects at the first contact (all samples).
    pub mean_defects: f64,
}

/// Runs samples `0 .. runs` of `seed` on `setup` in parallel and reduces
/// them. Bit-identical on any thread count: the samples are reduced in
/// sample order.
///
/// # Panics
///
/// Panics if `runs` is 0 or above `u32::MAX`.
#[must_use]
pub fn run_ensemble(setup: &Setup, seed: u64, runs: u64) -> PercolationLandingResult {
    assert!(runs > 0, "at least one run");
    let samples = run_samples(0, runs, |s| run_sample(setup, seed, s)).expect("sample count");
    let count = |o: Outcome| Proportion {
        successes: samples.iter().filter(|s| s.outcome == o).count() as u64,
        trials: runs,
    };
    let third_only = count(Outcome::Third);
    let both = count(Outcome::Both);
    let total: u64 = samples.iter().map(|s| u64::from(s.defects)).sum();
    PercolationLandingResult {
        runs,
        third_only,
        counter_only: count(Outcome::Counter),
        both,
        neither: count(Outcome::Neither),
        third: Proportion {
            successes: third_only.successes + both.successes,
            trials: runs,
        },
        mean_defects: total as f64 / runs as f64,
    }
}

/// A labelled point of a sweep.
pub type Point = (String, LandingGeometry, FieldModel);

/// Samples per report point (the percolation runs are cheap).
pub const REPORT_RUNS: u64 = 2000;

fn base() -> LandingGeometry {
    crate::dbm_landing::base_geometry()
}

/// The `dx` sweep at `eta = 1` and the field-independent limit.
#[must_use]
pub fn sweep_dx() -> Vec<Point> {
    let mut points = Vec::new();
    for dx in [4, 6, 8, 12, 20] {
        let g = LandingGeometry { dx, ..base() };
        points.push((format!("dx = {dx}, uniform"), g, FieldModel::Uniform));
        points.push((
            format!("dx = {dx}, eta = 1"),
            g,
            FieldModel::Laplace { eta: 1.0 },
        ));
    }
    points
}

/// The `eta` sweep at two geometries.
#[must_use]
pub fn sweep_eta() -> Vec<Point> {
    let mut points = Vec::new();
    for (name, dx, dy) in [("base", 6, 2), ("near", 4, 1)] {
        for eta in [0.0, 0.5, 1.0, 2.0, 4.0] {
            let g = LandingGeometry { dx, dy, ..base() };
            points.push((
                format!("{name}, eta = {eta}"),
                g,
                FieldModel::Laplace { eta },
            ));
        }
    }
    points
}

/// The mirrored geometry ([`crate::dbm_landing::mirrored_geometry`]) under
/// the two field models: `P_3 = P_C` by symmetry.
#[must_use]
pub fn sweep_mirrored() -> Vec<Point> {
    let g = crate::dbm_landing::mirrored_geometry(1.0);
    vec![
        ("mirrored, uniform".to_string(), g, FieldModel::Uniform),
        (
            "mirrored, eta = 1".to_string(),
            g,
            FieldModel::Laplace { eta: 1.0 },
        ),
        (
            "mirrored, eta = 2".to_string(),
            g,
            FieldModel::Laplace { eta: 2.0 },
        ),
    ]
}

/// Runs every point; point `i` uses seed `seed + i`.
///
/// # Errors
///
/// A [`LandingError`] for an invalid geometry or a failed field solve.
pub fn run_sweep(
    points: &[Point],
    seed: u64,
    runs: u64,
) -> Result<Vec<(String, PercolationLandingResult)>, LandingError> {
    points
        .iter()
        .enumerate()
        .map(|(i, (label, g, model))| {
            let setup = Setup::new(g, *model)?;
            Ok((label.clone(), run_ensemble(&setup, seed + i as u64, runs)))
        })
        .collect()
}

/// The blocks of `docs/reports/m7-landing-percolation-second-path.md` that
/// this module generates, in order.
pub const REPORT_BLOCKS: [&str; 3] = ["perc_dx", "perc_eta", "perc_mirrored"];

/// The Markdown body of report block `name` (one of [`REPORT_BLOCKS`]):
/// seeds `368_100 ..` per block, [`REPORT_RUNS`] samples per point. `None`
/// for an unknown name.
///
/// # Errors
///
/// As [`run_sweep`].
pub fn report_block(name: &str) -> Result<Option<String>, LandingError> {
    let (points, seed) = match name {
        "perc_dx" => (sweep_dx(), 368_100),
        "perc_eta" => (sweep_eta(), 368_200),
        "perc_mirrored" => (sweep_mirrored(), 368_300),
        _ => return Ok(None),
    };
    Ok(Some(render(&run_sweep(&points, seed, REPORT_RUNS)?)))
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

/// The Markdown table of the outcomes of a sweep (Wilson 95 % intervals).
#[must_use]
pub fn render(rows: &[(String, PercolationLandingResult)]) -> String {
    let mut s = String::from(
        "| point | runs | `P(third)` | `P(counter only)` | `P(both)` | `P(neither)` | mean defects |\n\
         |---|---|---|---|---|---|---|\n",
    );
    for (label, r) in rows {
        writeln!(
            s,
            "| {label} | {} | {} | {} | {} | {} | {:.1} |",
            r.runs,
            wilson(r.third),
            wilson(r.counter_only),
            wilson(r.both),
            wilson(r.neither),
            r.mean_defects,
        )
        .unwrap();
    }
    s
}
