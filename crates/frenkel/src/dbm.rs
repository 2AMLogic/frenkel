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
//!   cell edge `h`. A candidate needs `E_i > 0`, so a cell at the origin's
//!   potential never grows, whatever `eta`.
//! - The weights are computed as `(E_i / E_max)^eta`, with `E_max` the largest
//!   candidate field, so a large `eta` cannot overflow. The weight of the
//!   strongest candidate is exactly 1, so the sum is at least 1.
//! - **Selection.** One uniform `u` on `[0, 1)` per step; the chosen cell is
//!   the first candidate, in ascending cell index, whose cumulative weight
//!   exceeds `u * sum`.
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
    /// No candidate cell had a positive field at or above the threshold.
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

/// One DBM growth run: a pure function of `(seed, sample, spec)`.
///
/// See the module documentation for the model, the stopping rules and the
/// record. Step `k` (counted from 0) draws the first uniform of
/// `rng::stream(seed, sample, k)`.
///
/// **Sharing a `(seed, sample)`.** Streams carry no purpose field
/// (`crate::rng`), so a run draws the same numbers as any other consumer of
/// `(seed, sample, k)`. In particular [`crate::percolation::DefectOrder`]
/// draws `(seed, sample, i)`: a caller that also generates defects for the
/// same sample must pass a distinct growth seed.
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
            if e > 0.0 && checked.threshold.is_none_or(|ec| e >= ec) {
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
