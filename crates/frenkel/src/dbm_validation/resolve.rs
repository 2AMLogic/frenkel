//! The 20-fold ensemble of issue #196: the sharded transport of a radial
//! ensemble too long for one machine to hold ([`run_shard`], [`render_shard`],
//! [`parse_shard`] and [`merge_shards`]), the reduction of the merged records
//! ([`reduce_radial_with_size`]), the two-sided test of the extrapolated
//! `D_inf` against [`D_DLA`] and [`D_EFFECTIVE_LATTICE`] ([`discriminate`],
//! [`Discrimination`]) and the report block that renders it
//! ([`render_resolve`]).
//!
//! This is a slice of the module-directory split of `dbm_validation.rs`
//! (issue #665). It is a private submodule of [`super`]: every public item
//! here is re-exported there, so the public paths stay
//! `frenkel::dbm_validation::*`. The items moved here are verbatim, and
//! [`SizeAnalysis::discrimination`] is an inherent method of
//! [`SizeAnalysis`] as before. As a child of [`super`], the module reads the
//! parent's private helper `pm` directly; no visibility is widened. The
//! cases, the estimators and their sources are documented in the parent
//! module and on the items.

use std::fmt::Write as _;

use super::{
    analyse_size, pm, radial_spec, RadialCase, RadialResult, SizeAnalysis, SizeCase,
    DLA_CORRECTION_EXPONENT, D_DLA, D_DLA_UNCERTAINTY, RADIAL_FULL,
};
use crate::dbm::{DbmRecord, StopReason};
use crate::dbm_stats::{self, gyration_dimension, GyrationWindow, StatsError};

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
/// run in one piece — exactly as [`super::run_radial_with_size`] reduces the ones it
/// runs itself.
///
/// # Errors
///
/// As [`super::run_radial`] and [`analyse_size`].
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
