//! Dielectric-breakdown-model (DBM) growth on the cell grid: one run with an
//! ideal-conductor path (M7, slice 1; issue #63).
//!
//! The breakdown path grows one cell per step from an origin conductor. Each
//! step re-solves the potential with the grown cells held at the origin's
//! voltage, weights every boundary cell by its field, and adds one of them,
//! drawn at random with probability proportional to the weight. The design
//! decisions are in `docs/design/m7-growth.md`; this module applies them.
//!
//! # Model
//!
//! - **Growth probability.** Boundary cell `i` is added with probability
//!   `p_i = E_i^eta / sum_j E_j^eta`, `eta >= 0`. This is the usual statement
//!   of the dielectric breakdown model of L. Niemeyer, L. Pietronero and
//!   H. J. Wiesmann, "Fractal dimension of dielectric breakdown", Phys. Rev.
//!   Lett. 52, 1033 (1984), doi:10.1103/PhysRevLett.52.1033. Citation mark
//!   **\[abstract\]**: only the bibliographic record and abstract were seen
//!   (the publisher's full text returned HTTP 401 in the session that wrote
//!   this module; the DOI, volume and pages were checked against the Crossref
//!   record). The form above is therefore **\[unchecked\]** against the
//!   paper's equations, and no number is taken from the paper. `eta = 0`
//!   weights every candidate equally; a large `eta` concentrates the growth
//!   on the highest-field candidate.
//! - **Optional threshold.** With a threshold `E_c` set, a cell is a
//!   candidate only if `E_i >= E_c`. H. J. Wiesmann and H. R. Zeller, "A
//!   fractal model of dielectric breakdown and prebreakdown in solid
//!   dielectrics", J. Appl. Phys. 60, 1770 (1986), doi:10.1063/1.337219.
//!   Citation mark **\[abstract\]** (breakdown voltage, stable prebreakdown
//!   structures; DOI checked against the Crossref record, full text not
//!   reachable); attributing a threshold field of this form to the paper is
//!   **\[unchecked\]**. `E_c` has no default.
//!
//! # Lattice form (frenkel's model choices, not the papers')
//!
//! - The **grown set** is the origin conductor's cells plus every grown cell.
//!   All of them are pinned at the origin's voltage (the ideal-conductor
//!   limit). Every other conductor is pinned at its own voltage. The
//!   dielectric is uniform (coefficient 1 on every free cell) and the outer
//!   faces of the grid carry no flux, as in [`crate::numerics::stencil`].
//! - A **candidate** is a free cell (in no conductor, not grown) that shares
//!   a face with the grown set. Its field is
//!   `E_i = max_j |u_i - u_j| / h` over its face neighbours `j` in the grown
//!   set: the stencil's distance from a free centre to a pinned centre is the
//!   cell edge `h`. A candidate needs `E_i > E_cut`, the field cutoff below,
//!   so a cell the solver cannot tell apart from the origin's potential
//!   never grows, whatever `eta`.
//! - The weights are computed as `(E_i / E_max)^eta`, with `E_max` the largest
//!   candidate field, so a large `eta` cannot overflow. The weight of the
//!   strongest candidate is exactly 1, so the sum is at least 1.
//! - **Selection.** One uniform `u` on `[0, 1)` per step; the chosen cell is
//!   the first candidate, in ascending cell index, whose cumulative weight
//!   exceeds `u * sum`.
//!
//! # Field cutoff (a numerical choice, not physics)
//!
//! `E_i` is computed from the solver's potential, not the exact one, so a
//! raw `E_i > 0` lets rounding decide whether a cell at the origin's
//! potential grows. The case that matters is a screened pocket: a free cell
//! whose face neighbours are all in the grown set (a hole in a compact
//! cluster). Its exact potential is `v_origin`, but the solve leaves it a few
//! ulps off (on a 7 x 7 grid, `E = 2.2e-7 V/m` at `h = 1 nm`), and at
//! `eta = 0` it would weigh as much as any other candidate. A step therefore
//! treats every field `E_i <= E_cut` as zero, with
//!
//! `E_cut = c (tol beta + (k + 1) eps V_max) / h`,
//!
//! where `tol` is [`Settings::tolerance`], `k` the iterations of this step's
//! solve, `eps` = [`f64::EPSILON`], `V_max = max |V|` over the conductors,
//! `beta = sqrt(sum_j s_j^2)` with `s_j` the sum of the pinned voltages on
//! the faces of free cell `j`, and `c` = [`CUTOFF_FACTOR`] = 16.
//!
//! **Derivation.** With coefficient 1 and no source the stencil row of a
//! free cell is `d_i u_i - sum_{free j} u_j / h^2 = b_i`, with
//! `d_i = m_i / h^2` (`m_i` in-grid faces) and `b_i = s_i / h^2`, so
//! `|b| = beta / h^2`. The solver stops when `|r| <= tol |b|`. For a
//! screened pocket every face is pinned at `v_origin`, so its row reads
//! `d_i (u_i - v_origin) = -r_i` and
//! `|u_i - v_origin| <= |r| / d_i <= tol beta`, independent of the grid and
//! of `h`. The second term bounds the rounding in forming `u_i`: each of the
//! `k` conjugate-gradient updates (and the final one) rounds once, by at most
//! `eps |u_i| <= eps V_max` in the standard model of floating-point
//! arithmetic (N. J. Higham, *Accuracy and Stability of Numerical
//! Algorithms*, 2nd ed. (SIAM, 2002), section 2.2 **\[textbook\]**; `|u_i|`
//! stays within the conductor voltages by the discrete maximum principle).
//! The factor `c = 16` covers what the two terms leave out: the gap between
//! the solver's recursively updated residual and the true `b - A u`, and
//! the constants of the rounding model. It lifts the cutoff about one decade
//! above the bound.
//!
//! **What it costs.** A cell whose true potential differs from `v_origin` by
//! no more than `c (tol beta + (k + 1) eps V_max)` is dropped too. At the
//! default `tol = 1e-12` that is about `1.6e-11 beta`. For a general free
//! cell the residual bounds the error only up to the condition number of the
//! operator, which is larger than 1, so the solver does not resolve the sign
//! of such a difference either. Decide it by the cutoff, which is stated and
//! deterministic, not by rounding. A coarser `tol` raises the cutoff in
//! proportion. A multi-cell enclosed pocket has the same exact potential, but
//! its error bound carries the inverse of the pocket's own operator, so the
//! guarantee above is stated for single-cell pockets. Larger ones are
//! covered only as far as the factor `c` reaches.
//!
//! # Blocks reused (`CLAUDE.md`, "a block is designed once")
//!
//! - The per-step solve is [`crate::numerics::stencil::solve`], warm-started
//!   from the previous step's potential (`docs/design/m7-growth.md`
//!   section 2). No growth-local solver exists.
//! - The draw of step `k` (counted from 0) is the first
//!   [`crate::rng::uniform`] of [`crate::rng::stream`]`(seed, sample, k)`
//!   (note section 3: address `(seed, sample, step)`, no generator state
//!   carried between steps). See [`run`] for the rule on sharing a
//!   `(seed, sample)` with another consumer.
//!
//! # Stopping
//!
//! Checked after each step, in this order: [`StopReason::Contact`] when the
//! new cell shares a face with a conductor of the stop set,
//! [`StopReason::StepLimit`] when `max_steps` cells have grown. Before a step,
//! [`StopReason::NoCandidate`] when no candidate qualifies. A contact on the
//! step that also reaches `max_steps` reports `Contact`.
//!
//! # Determinism
//!
//! A run is single-threaded and a pure function of `(seed, sample, spec)`:
//! the stencil solver runs sequentially in a fixed order and every draw is
//! addressed by its step. Parallelism across samples (through
//! [`crate::rng::run_samples`]) therefore gives bit-identical records on any
//! thread count.

use std::fmt;

use crate::numerics::stencil::{self, Grid, Problem, Settings, StencilError};
use crate::parameter::{Parameter, UnitMismatch};
use crate::rng;

/// Unit label required of a conductor voltage.
pub const VOLTAGE_UNIT: &str = "V";
/// Unit label required of the threshold field `E_c`.
pub const FIELD_UNIT: &str = "V/m";
/// Unit label required of the growth exponent `eta`.
pub const EXPONENT_UNIT: &str = "1";

/// Why a growth run was refused or failed.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum DbmError {
    /// The grid has more cells than a `u32` cell index holds.
    GridTooLarge {
        /// The number of cells.
        cells: usize,
    },
    /// A conductor has no cell.
    EmptyConductor {
        /// The conductor.
        conductor: usize,
    },
    /// A conductor names a cell outside the grid.
    CellOutsideGrid {
        /// The conductor.
        conductor: usize,
        /// The cell index.
        cell: u32,
    },
    /// Two conductors claim the same cell.
    OverlappingConductors {
        /// The shared cell.
        cell: u32,
        /// The first conductor that names it.
        first: usize,
        /// The second conductor that names it.
        second: usize,
    },
    /// The origin index names no conductor.
    OriginNotConductor {
        /// The origin index given.
        origin: usize,
        /// The number of conductors.
        conductors: usize,
    },
    /// A stop-set entry names no conductor, or names the origin (whose
    /// neighbours every step touches).
    InvalidStopConductor {
        /// The entry.
        conductor: usize,
    },
    /// `eta` is negative (or not a number).
    InvalidEta(f64),
    /// The threshold field is negative.
    NegativeThreshold(f64),
    /// `max_steps` is zero.
    ZeroMaxSteps,
    /// A [`Parameter`] carries the wrong unit label.
    WrongUnit(UnitMismatch),
    /// The per-step stencil solve failed.
    Stencil(StencilError),
}

impl fmt::Display for DbmError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::GridTooLarge { cells } => {
                write!(f, "grid has {cells} cells, more than a u32 index holds")
            }
            Self::EmptyConductor { conductor } => write!(f, "conductor {conductor} has no cell"),
            Self::CellOutsideGrid { conductor, cell } => {
                write!(
                    f,
                    "conductor {conductor} names cell {cell} outside the grid"
                )
            }
            Self::OverlappingConductors {
                cell,
                first,
                second,
            } => write!(f, "conductors {first} and {second} both claim cell {cell}"),
            Self::OriginNotConductor { origin, conductors } => write!(
                f,
                "origin {origin} names no conductor (there are {conductors})"
            ),
            Self::InvalidStopConductor { conductor } => write!(
                f,
                "stop-set entry {conductor} is not a conductor other than the origin"
            ),
            Self::InvalidEta(eta) => write!(f, "eta = {eta} must be finite and non-negative"),
            Self::NegativeThreshold(e) => write!(f, "threshold field {e} V/m is negative"),
            Self::ZeroMaxSteps => f.write_str("max_steps must be at least 1"),
            Self::WrongUnit(m) => write!(
                f,
                "{}: unit is \"{}\", expected \"{}\"",
                m.name, m.found, m.expected
            ),
            Self::Stencil(e) => write!(f, "field solve: {e}"),
        }
    }
}

impl std::error::Error for DbmError {}

impl From<UnitMismatch> for DbmError {
    fn from(m: UnitMismatch) -> Self {
        Self::WrongUnit(m)
    }
}

impl From<StencilError> for DbmError {
    fn from(e: StencilError) -> Self {
        Self::Stencil(e)
    }
}

/// A set of cells held at one voltage (an electrode).
#[derive(Debug, Clone, PartialEq)]
pub struct Conductor {
    /// Cell indices `x + nx (y + ny z)` of the grid. Repeats are allowed.
    pub cells: Vec<u32>,
    /// The voltage, unit [`VOLTAGE_UNIT`].
    pub voltage: Parameter,
}

/// Which conductors end the run when the path touches them.
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub enum StopSet {
    /// Every conductor except the origin.
    #[default]
    AllButOrigin,
    /// Only these conductors (indices into [`DbmSpec::conductors`]); the
    /// origin must not be among them. An empty list never stops on contact.
    Only(Vec<usize>),
}

/// The inputs of one growth run, apart from `(seed, sample)`.
#[derive(Debug, Clone, PartialEq)]
pub struct DbmSpec {
    /// The cell grid; its spacing `h` (m) turns potential differences into
    /// fields. A 2-D run uses `nz = 1`.
    pub grid: Grid,
    /// The conductors, pairwise disjoint.
    pub conductors: Vec<Conductor>,
    /// The conductor the path grows from (index into `conductors`).
    pub origin: usize,
    /// The growth exponent `eta >= 0`, unit [`EXPONENT_UNIT`]. No default.
    pub eta: Parameter,
    /// The threshold field `E_c >= 0`, unit [`FIELD_UNIT`], or `None` for no
    /// threshold. No default.
    pub threshold: Option<Parameter>,
    /// The step limit, at least 1. No default.
    pub max_steps: u32,
    /// The conductors whose contact ends the run.
    pub stop_on: StopSet,
    /// The stencil solver's stopping rule for each per-step solve.
    pub solver: Settings,
}

/// Why a run ended.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum StopReason {
    /// The path touched a conductor of the stop set.
    Contact,
    /// `max_steps` cells grew without a contact in the stop set.
    StepLimit,
    /// No candidate cell had a field above the cutoff `E_cut` (module
    /// documentation, "Field cutoff") and at or above the threshold.
    NoCandidate,
}

/// A conductor the path touched, and the step it was first touched.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Contact {
    /// Index into [`DbmSpec::conductors`].
    pub conductor: u32,
    /// The number of grown cells when the contact formed: 1 for the first
    /// grown cell, 0 if the origin conductor already touches it.
    pub step: u32,
}

/// The record of one run.
#[derive(Debug, Clone, PartialEq)]
pub struct DbmRecord {
    /// Why the run ended.
    pub stop: StopReason,
    /// The number of cells grown.
    pub steps: u32,
    /// The grown cells, in the order added.
    pub grown: Vec<u32>,
    /// The field `E` (V/m) of the chosen cell at each step, aligned with
    /// `grown`.
    pub chosen_field: Vec<f64>,
    /// Every conductor touched, with the step it was first touched, ordered
    /// by `(step, conductor)`. Conductors outside the stop set appear too.
    pub contacts: Vec<Contact>,
}

/// The checked spec, as the loop uses it.
struct Checked {
    owner: Vec<Option<usize>>,
    voltages: Vec<f64>,
    stops: Vec<bool>,
    eta: f64,
    threshold: Option<f64>,
}

fn check(spec: &DbmSpec) -> Result<Checked, DbmError> {
    let n = spec.grid.cell_count();
    if u32::try_from(n).is_err() {
        return Err(DbmError::GridTooLarge { cells: n });
    }
    let count = spec.conductors.len();
    if spec.origin >= count {
        return Err(DbmError::OriginNotConductor {
            origin: spec.origin,
            conductors: count,
        });
    }
    let mut owner: Vec<Option<usize>> = vec![None; n];
    let mut voltages = Vec::with_capacity(count);
    for (k, c) in spec.conductors.iter().enumerate() {
        if c.cells.is_empty() {
            return Err(DbmError::EmptyConductor { conductor: k });
        }
        for &cell in &c.cells {
            let i = cell as usize;
            if i >= n {
                return Err(DbmError::CellOutsideGrid { conductor: k, cell });
            }
            match owner[i] {
                Some(first) if first != k => {
                    return Err(DbmError::OverlappingConductors {
                        cell,
                        first,
                        second: k,
                    })
                }
                _ => owner[i] = Some(k),
            }
        }
        voltages.push(c.voltage.expect_unit("conductor voltage", VOLTAGE_UNIT)?);
    }
    let stops = match &spec.stop_on {
        StopSet::AllButOrigin => (0..count).map(|k| k != spec.origin).collect(),
        StopSet::Only(list) => {
            let mut stops = vec![false; count];
            for &k in list {
                if k >= count || k == spec.origin {
                    return Err(DbmError::InvalidStopConductor { conductor: k });
                }
                stops[k] = true;
            }
            stops
        }
    };
    let eta = spec.eta.expect_unit("eta", EXPONENT_UNIT)?;
    if !(eta.is_finite() && eta >= 0.0) {
        return Err(DbmError::InvalidEta(eta));
    }
    let threshold = match spec.threshold {
        None => None,
        Some(p) => {
            let e = p.expect_unit("threshold field", FIELD_UNIT)?;
            if e < 0.0 {
                return Err(DbmError::NegativeThreshold(e));
            }
            Some(e)
        }
    };
    if spec.max_steps == 0 {
        return Err(DbmError::ZeroMaxSteps);
    }
    Ok(Checked {
        owner,
        voltages,
        stops,
        eta,
        threshold,
    })
}

/// Records first contacts of `cell`'s face neighbours with conductors other
/// than the origin; returns whether one of them is in the stop set.
fn touch(
    grid: &Grid,
    checked: &Checked,
    origin: usize,
    cell: usize,
    step: u32,
    first_touch: &mut [bool],
    contacts: &mut Vec<Contact>,
) -> bool {
    let start = contacts.len();
    let mut stop = false;
    for j in grid.neighbours(cell) {
        if let Some(k) = checked.owner[j] {
            if k != origin && !first_touch[k] {
                first_touch[k] = true;
                stop |= checked.stops[k];
                contacts.push(Contact {
                    // k < conductor count <= cell count <= u32::MAX (checked).
                    conductor: k as u32,
                    step,
                });
            }
        }
    }
    contacts[start..].sort_by_key(|c| c.conductor);
    stop
}

/// The safety factor `c` of the field cutoff (module documentation, "Field
/// cutoff"). A numerical choice, not physics.
pub const CUTOFF_FACTOR: f64 = 16.0;

/// The field cutoff `E_cut = c (tol beta + (k + 1) eps V_max) / h` of one
/// step (module documentation, "Field cutoff"), with
/// `beta = sqrt(sum_j (sum_{pinned faces of j} V)^2)` over the free cells
/// `j`, summed sequentially in cell-index order.
fn field_cutoff(
    grid: &Grid,
    pinned: &[Option<f64>],
    v_max: f64,
    tolerance: f64,
    iterations: usize,
) -> f64 {
    let mut beta2 = 0.0_f64;
    for (j, p) in pinned.iter().enumerate() {
        if p.is_some() {
            continue;
        }
        let mut s = 0.0_f64;
        for k in grid.neighbours(j) {
            if let Some(v) = pinned[k] {
                s += v;
            }
        }
        beta2 += s * s;
    }
    let rounding = (iterations as f64 + 1.0) * f64::EPSILON * v_max;
    CUTOFF_FACTOR * (tolerance * beta2.sqrt() + rounding) / grid.spacing()
}

/// One DBM growth run: a pure function of `(seed, sample, spec)`.
///
/// See the module documentation for the model, the stopping rules and the
/// record. Step `k` (counted from 0) draws the first uniform of
/// `rng::stream(seed, sample, k)`.
///
/// **Sharing a `(seed, sample)`.** Streams carry no purpose field
/// (`crate::rng`), so a run draws the same numbers as any other consumer of
/// `(seed, sample, k)`. In particular [`crate::percolation::DefectOrder`]
/// draws `(seed, sample, i)`, and [`crate::integrator::variate`] draws
/// `(seed, sample, cell)`: a caller that also generates defects or
/// per-cell variates for the same sample must pass a distinct growth seed.
///
/// # Errors
///
/// A [`DbmError`] for an invalid spec (overlapping conductors, an origin or
/// stop entry that names no conductor, an empty conductor, a cell outside
/// the grid, a negative `eta` or threshold, a wrong unit, `max_steps = 0`),
/// and [`DbmError::Stencil`] if a per-step solve fails.
pub fn run(spec: &DbmSpec, seed: u64, sample: u32) -> Result<DbmRecord, DbmError> {
    let checked = check(spec)?;
    let grid = &spec.grid;
    let n = grid.cell_count();
    let h = grid.spacing();
    let origin = spec.origin;
    let v_origin = checked.voltages[origin];
    let v_max = checked.voltages.iter().fold(0.0_f64, |m, v| m.max(v.abs()));

    let mut pinned: Vec<Option<f64>> = checked
        .owner
        .iter()
        .map(|o| o.map(|k| checked.voltages[k]))
        .collect();
    // In the grown set: the origin's cells and every grown cell.
    let mut in_path: Vec<bool> = checked.owner.iter().map(|&o| o == Some(origin)).collect();
    let coefficient = vec![1.0; n];
    let source = vec![0.0; n];

    let mut record = DbmRecord {
        stop: StopReason::StepLimit,
        steps: 0,
        grown: Vec::new(),
        chosen_field: Vec::new(),
        contacts: Vec::new(),
    };
    let mut first_touch = vec![false; spec.conductors.len()];

    // Contacts the origin already has, at step 0.
    let mut stop = false;
    for i in 0..n {
        if checked.owner[i] == Some(origin) {
            stop |= touch(
                grid,
                &checked,
                origin,
                i,
                0,
                &mut first_touch,
                &mut record.contacts,
            );
        }
    }
    record.contacts.sort_by_key(|c| c.conductor);
    if stop {
        record.stop = StopReason::Contact;
        return Ok(record);
    }

    let mut potential: Option<Vec<f64>> = None;
    let mut candidates: Vec<(usize, f64)> = Vec::new();
    for k in 0..spec.max_steps {
        let solution = stencil::solve(
            grid,
            &Problem {
                coefficient: &coefficient,
                shift: None,
                source: &source,
                pinned: &pinned,
            },
            potential.as_deref(),
            spec.solver,
        )?;
        let e_cut = field_cutoff(
            grid,
            &pinned,
            v_max,
            spec.solver.tolerance,
            solution.iterations,
        );
        let u = solution.values;

        candidates.clear();
        let mut e_max = 0.0_f64;
        for i in 0..n {
            if pinned[i].is_some() {
                continue;
            }
            let mut e = None::<f64>;
            for j in grid.neighbours(i) {
                if in_path[j] {
                    let ej = (u[i] - u[j]).abs() / h;
                    e = Some(e.map_or(ej, |m| m.max(ej)));
                }
            }
            let Some(e) = e else { continue };
            if e > e_cut && checked.threshold.is_none_or(|ec| e >= ec) {
                e_max = e_max.max(e);
                candidates.push((i, e));
            }
        }
        if candidates.is_empty() {
            record.stop = StopReason::NoCandidate;
            return Ok(record);
        }

        // (E / E_max)^eta: the strongest candidate weighs exactly 1.
        let weight = |e: f64| (e / e_max).powf(checked.eta);
        let total: f64 = candidates.iter().map(|&(_, e)| weight(e)).sum();
        let target = rng::uniform(&mut rng::stream(seed, sample, k)) * total;
        let mut chosen = None;
        let mut cumulative = 0.0;
        for &(i, e) in &candidates {
            let w = weight(e);
            cumulative += w;
            if cumulative > target {
                chosen = Some((i, e));
                break;
            }
            if w > 0.0 {
                // Fallback if rounding leaves the target at the very top.
                chosen = Some((i, e));
            }
        }
        let (cell, field) = chosen.expect("the strongest candidate has weight 1");

        pinned[cell] = Some(v_origin);
        in_path[cell] = true;
        // cell < n <= u32::MAX (checked).
        record.grown.push(cell as u32);
        record.chosen_field.push(field);
        record.steps = k + 1;
        potential = Some(u);

        if touch(
            grid,
            &checked,
            origin,
            cell,
            record.steps,
            &mut first_touch,
            &mut record.contacts,
        ) {
            record.stop = StopReason::Contact;
            return Ok(record);
        }
    }
    record.stop = StopReason::StepLimit;
    Ok(record)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::parameter::Source;

    // Test inputs only, all assumed (`docs/data-provenance.md`, "dbm test
    // inputs").
    fn volts(v: f64) -> Parameter {
        Parameter::new(v, VOLTAGE_UNIT, Source::Assumed, None)
    }

    fn line_spec(len: usize) -> DbmSpec {
        let grid = Grid::new(len, 1, 1, 1e-9).unwrap();
        DbmSpec {
            grid,
            conductors: vec![
                Conductor {
                    cells: vec![0],
                    voltage: volts(1.0),
                },
                Conductor {
                    cells: vec![(len - 1) as u32],
                    voltage: volts(0.0),
                },
            ],
            origin: 0,
            eta: Parameter::new(1.0, EXPONENT_UNIT, Source::Assumed, None),
            threshold: None,
            max_steps: 100,
            stop_on: StopSet::AllButOrigin,
            solver: Settings::default(),
        }
    }

    #[test]
    fn a_line_grows_straight_to_the_counter_electrode() {
        let rec = run(&line_spec(6), 1, 0).unwrap();
        assert_eq!(rec.stop, StopReason::Contact);
        assert_eq!(rec.grown, [1, 2, 3, 4]);
        assert_eq!(rec.steps, 4);
        assert_eq!(
            rec.contacts,
            [Contact {
                conductor: 1,
                step: 4
            }]
        );
        // On a line the field at the tip is (1 V) / (remaining gap).
        let h = 1e-9;
        for (k, e) in rec.chosen_field.iter().enumerate() {
            let want = 1.0 / (5 - k) as f64 / h;
            assert!((e - want).abs() < 1e-9 * want, "step {k}: {e} vs {want}");
        }
    }

    #[test]
    fn units_are_checked() {
        let mut spec = line_spec(4);
        spec.eta = Parameter::new(1.0, "V", Source::Assumed, None);
        assert!(matches!(run(&spec, 0, 0), Err(DbmError::WrongUnit(_))));
    }
}
