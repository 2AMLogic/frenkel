//! Coverage study of the 95 % profile-likelihood bounds of
//! [`crate::stats::weibull::fit`] on synthetic censored samples (milestone
//! M11, `docs/roadmap.md`), and the text of `docs/reports/m11-coverage.md`.
//!
//! For each cell (censoring scheme, sample size, true `β`) the study draws
//! [`REPLICATES`] samples from `Weibull(β, η)` by inverse transform from the
//! keyed stream `rng::stream(SEED, replicate, cell)`, censors them, fits them
//! with `weibull::fit`, and counts how often the reported bounds contain the
//! true `β` and `η`. Each replicate draws only from its own stream and the
//! tallies are integers, so the result is bit-identical on any thread count.
//!
//! **Censoring.** Type I: the test stops at the fixed time
//! `c = η(-ln q)^(1/β)`, the `1 - q` quantile (so `q` is the expected censored
//! fraction); values above `c` are recorded at `c` and flagged. Type II: the
//! test stops at the `r`-th failure, `r = round((1 - q) n)`; the `r` smallest
//! values are failures and the other `n - r` are censored at the `r`-th order
//! statistic. `q = 0` is the complete sample. Both schemes are the standard
//! definitions of right censoring (Lawless, *Statistical Models and Methods
//! for Lifetime Data*, 2nd ed., Wiley 2002, doi:10.1002/9781118033005,
//! **\[abstract\]**: no equation or number is taken from it).
//!
//! **Fit errors are counted, not dropped.** A Type I sample can have no
//! failure ([`WeibullError::AllCensored`]) and a sample can have no finite
//! maximum ([`WeibullError::Degenerate`]). Such a replicate yields no bounds,
//! so it counts as **not covering**; dropping it would bias coverage upward.
//!
//! **Verdict.** A cell passes when both coverages lie in
//! [`PASS_LOW`]`..=`[`PASS_HIGH`] (95 ± 2 %). The Monte Carlo standard error
//! of a coverage at the nominal level is `sqrt(0.95 · 0.05 / 1000)`, about
//! 0.7 %. A failing cell is reported, never excused by widening the band.
//!
//! Every seed, parameter, size and fraction here is an `assumed` test input
//! (`docs/data-provenance.md`, row "`weibull_coverage` inputs").

use std::fmt::Write;

use crate::rng::{run_samples, stream, uniform};
use crate::stats::weibull::{fit, Interval, Weibull, WeibullError, CONFIDENCE_LEVEL};

/// Study seed ("COVERAGE" in ASCII bytes, truncated to 64 bits).
pub const SEED: u64 = 0x434f_5645_5241_4745;
/// True scale parameter of every cell.
pub const ETA: f64 = 2.0;
/// True shape parameters: a reference value and a second, as a cheap check
/// that coverage does not depend on `β` (location-scale invariance of the
/// log-lifetime for complete and Type II samples).
pub const BETAS: [f64; 2] = [2.0, 5.0];
/// Sample sizes.
pub const SIZES: [usize; 3] = [10, 30, 100];
/// Expected censored fractions of the censored schemes.
pub const FRACTIONS: [f64; 3] = [0.1, 0.3, 0.5];
/// Replicates per cell.
pub const REPLICATES: u32 = 1000;
/// Lower edge of the pass band (0.95 - 2 %).
pub const PASS_LOW: f64 = 0.93;
/// Upper edge of the pass band (0.95 + 2 %).
pub const PASS_HIGH: f64 = 0.97;

/// Censoring scheme of a cell.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Scheme {
    /// No censoring.
    Complete,
    /// Type I: fixed stop time at the `1 - q` quantile.
    TypeI {
        /// Expected censored fraction.
        q: f64,
    },
    /// Type II: stop at the `r`-th failure, `r = round((1 - q) n)`.
    TypeII {
        /// Censored fraction.
        q: f64,
    },
}

impl Scheme {
    fn name(self) -> &'static str {
        match self {
            Self::Complete => "complete",
            Self::TypeI { .. } => "I",
            Self::TypeII { .. } => "II",
        }
    }

    fn fraction(self) -> f64 {
        match self {
            Self::Complete => 0.0,
            Self::TypeI { q } | Self::TypeII { q } => q,
        }
    }
}

/// One cell of the study.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Cell {
    /// Stream key of the cell (its index in [`cells`]).
    pub id: u32,
    /// Censoring scheme.
    pub scheme: Scheme,
    /// Sample size.
    pub n: usize,
    /// True shape parameter.
    pub beta: f64,
}

/// Every cell of the study, in report order; `Cell::id` is the index.
#[must_use]
pub fn cells() -> Vec<Cell> {
    let mut schemes = vec![Scheme::Complete];
    schemes.extend(FRACTIONS.iter().map(|&q| Scheme::TypeI { q }));
    schemes.extend(FRACTIONS.iter().map(|&q| Scheme::TypeII { q }));
    let mut out = Vec::new();
    for &beta in &BETAS {
        for &scheme in &schemes {
            for &n in &SIZES {
                let id = u32::try_from(out.len()).expect("cell count fits u32");
                out.push(Cell {
                    id,
                    scheme,
                    n,
                    beta,
                });
            }
        }
    }
    out
}

/// A censored sample: values and censoring flags (`true` = censored).
pub type Sample = (Vec<f64>, Vec<bool>);

/// Number of failures of a Type II sample of size `n` with censored fraction
/// `q`: `round((1 - q) n)`, at least 1.
#[must_use]
pub fn type_ii_failures(n: usize, q: f64) -> usize {
    (((1.0 - q) * n as f64).round() as usize).clamp(1, n)
}

/// The synthetic sample of `replicate` in `cell`, drawn by inverse transform
/// from `stream(SEED, replicate, cell.id)`.
///
/// # Panics
///
/// Panics if `cell.beta` is not a valid shape (not the case for [`cells`]).
#[must_use]
pub fn draw(cell: &Cell, replicate: u32) -> Sample {
    let w = Weibull::new(cell.beta, ETA).expect("valid Weibull parameters");
    let mut rng = stream(SEED, replicate, cell.id);
    let mut x: Vec<f64> = (0..cell.n)
        .map(|_| {
            // Midpoint of the 2^-53 grid cell: p in (0, 1), never 0 or 1.
            let p = uniform(&mut rng) + f64::EPSILON / 4.0;
            w.quantile(p)
        })
        .collect();
    match cell.scheme {
        Scheme::Complete => {
            let n = x.len();
            (x, vec![false; n])
        }
        Scheme::TypeI { q } => {
            let stop = w.quantile(1.0 - q);
            let mut c = vec![false; x.len()];
            for (v, flag) in x.iter_mut().zip(&mut c) {
                if *v > stop {
                    *v = stop;
                    *flag = true;
                }
            }
            (x, c)
        }
        Scheme::TypeII { q } => {
            x.sort_by(f64::total_cmp);
            let r = type_ii_failures(x.len(), q);
            let stop = x[r - 1];
            let mut c = vec![false; x.len()];
            for (v, flag) in x.iter_mut().zip(&mut c).skip(r) {
                *v = stop;
                *flag = true;
            }
            (x, c)
        }
    }
}

/// Outcome of one replicate.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Outcome {
    /// The fit succeeded.
    Fitted {
        /// `β̂`.
        beta: f64,
        /// `η̂`.
        eta: f64,
        /// The `β` bounds contain the true `β`.
        covers_beta: bool,
        /// The `η` bounds contain the true `η`.
        covers_eta: bool,
    },
    /// No failure in the sample.
    AllCensored,
    /// The likelihood has no finite maximum.
    Degenerate,
    /// Any other fit error.
    OtherError,
}

/// Whether `bounds` cover `value`; an unbounded side (`0` or `+∞`) covers,
/// exactly as [`Interval::contains`] does.
#[must_use]
pub fn covers(bounds: &Interval, value: f64) -> bool {
    bounds.contains(value)
}

/// Fits one sample and classifies the result against the true `(β, η)`.
#[must_use]
pub fn classify(sample: &Sample, beta: f64) -> Outcome {
    match fit(&sample.0, &sample.1) {
        Ok(f) => Outcome::Fitted {
            beta: f.beta,
            eta: f.eta,
            covers_beta: covers(&f.beta_bounds, beta),
            covers_eta: covers(&f.eta_bounds, ETA),
        },
        Err(WeibullError::AllCensored) => Outcome::AllCensored,
        Err(WeibullError::Degenerate) => Outcome::Degenerate,
        Err(_) => Outcome::OtherError,
    }
}

/// The outcomes of replicates `0 .. replicates` of `cell`, in replicate order.
///
/// # Panics
///
/// Never in practice: `replicates` is a `u32`, within the stream index range.
#[must_use]
pub fn run_outcomes(cell: &Cell, replicates: u32) -> Vec<Outcome> {
    run_samples(0, u64::from(replicates), |r| {
        classify(&draw(cell, r), cell.beta)
    })
    .expect("replicate index within u32")
}

/// Tallies of one cell.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CellResult {
    /// The cell.
    pub cell: Cell,
    /// Replicates run.
    pub replicates: u32,
    /// Replicates whose `β` bounds covered the truth.
    pub covered_beta: u32,
    /// Replicates whose `η` bounds covered the truth.
    pub covered_eta: u32,
    /// Replicates with no failure.
    pub all_censored: u32,
    /// Replicates with a degenerate likelihood.
    pub degenerate: u32,
    /// Replicates with any other fit error.
    pub other_errors: u32,
}

impl CellResult {
    /// Coverage of `β`; fit errors count as not covering.
    #[must_use]
    pub fn coverage_beta(&self) -> f64 {
        f64::from(self.covered_beta) / f64::from(self.replicates)
    }

    /// Coverage of `η`; fit errors count as not covering.
    #[must_use]
    pub fn coverage_eta(&self) -> f64 {
        f64::from(self.covered_eta) / f64::from(self.replicates)
    }

    /// Total fit errors.
    #[must_use]
    pub fn fit_errors(&self) -> u32 {
        self.all_censored + self.degenerate + self.other_errors
    }

    /// Whether both coverages lie in `[PASS_LOW, PASS_HIGH]`.
    #[must_use]
    pub fn passes(&self) -> bool {
        // Counts are integers; compare with a rounding margin on the edges.
        let eps = 1e-9;
        [self.coverage_beta(), self.coverage_eta()]
            .iter()
            .all(|c| *c >= PASS_LOW - eps && *c <= PASS_HIGH + eps)
    }
}

/// Reduces outcomes to tallies, sequentially in replicate order.
#[must_use]
pub fn tally(cell: &Cell, outcomes: &[Outcome]) -> CellResult {
    let mut r = CellResult {
        cell: *cell,
        replicates: u32::try_from(outcomes.len()).expect("replicate count fits u32"),
        covered_beta: 0,
        covered_eta: 0,
        all_censored: 0,
        degenerate: 0,
        other_errors: 0,
    };
    for o in outcomes {
        match *o {
            Outcome::Fitted {
                covers_beta,
                covers_eta,
                ..
            } => {
                r.covered_beta += u32::from(covers_beta);
                r.covered_eta += u32::from(covers_eta);
            }
            Outcome::AllCensored => r.all_censored += 1,
            Outcome::Degenerate => r.degenerate += 1,
            Outcome::OtherError => r.other_errors += 1,
        }
    }
    r
}

/// Runs one cell with `replicates` replicates.
#[must_use]
pub fn run_cell(cell: &Cell, replicates: u32) -> CellResult {
    tally(cell, &run_outcomes(cell, replicates))
}

/// Runs every cell of [`cells`] with `replicates` replicates.
#[must_use]
pub fn run_study(replicates: u32) -> Vec<CellResult> {
    cells().iter().map(|c| run_cell(c, replicates)).collect()
}

/// Monte Carlo standard error of a coverage at the nominal level.
#[must_use]
pub fn nominal_standard_error(replicates: u32) -> f64 {
    (CONFIDENCE_LEVEL * (1.0 - CONFIDENCE_LEVEL) / f64::from(replicates)).sqrt()
}

/// The per-cell table of the report (Markdown).
#[must_use]
pub fn render_table(results: &[CellResult]) -> String {
    let mut s = String::new();
    s.push_str(
        "| scheme | q | n | β | cover β | cover η | fit errors (all-censored / degenerate / other) | verdict |\n",
    );
    s.push_str("|---|---|---|---|---|---|---|---|\n");
    for r in results {
        let _ = writeln!(
            s,
            "| {} | {:.1} | {} | {} | {:.3} | {:.3} | {} ({} / {} / {}) | {} |",
            r.cell.scheme.name(),
            r.cell.scheme.fraction(),
            r.cell.n,
            r.cell.beta,
            r.coverage_beta(),
            r.coverage_eta(),
            r.fit_errors(),
            r.all_censored,
            r.degenerate,
            r.other_errors,
            if r.passes() { "PASS" } else { "FAIL" },
        );
    }
    s
}

/// The summary of the report: counts and the list of failing cells.
#[must_use]
pub fn render_summary(results: &[CellResult]) -> String {
    let reps = results.first().map_or(0, |r| r.replicates);
    let failing: Vec<&CellResult> = results.iter().filter(|r| !r.passes()).collect();
    let mut s = String::new();
    let _ = writeln!(
        s,
        "{} cells, {reps} replicates each, seed `{SEED:#018x}`, η = {ETA}. Pass band \
         [{PASS_LOW}, {PASS_HIGH}] on both coverages; Monte Carlo standard error at \
         the nominal level {:.4}.",
        results.len(),
        nominal_standard_error(reps.max(1)),
    );
    let _ = writeln!(
        s,
        "{} cells PASS and {} cells FAIL.",
        results.len() - failing.len(),
        failing.len()
    );
    if !failing.is_empty() {
        s.push_str("\nFailing cells:\n\n");
        for r in failing {
            let _ = writeln!(
                s,
                "- {} q = {:.1}, n = {}, β = {}: cover β {:.3}, cover η {:.3}, {} fit errors",
                r.cell.scheme.name(),
                r.cell.scheme.fraction(),
                r.cell.n,
                r.cell.beta,
                r.coverage_beta(),
                r.coverage_eta(),
                r.fit_errors()
            );
        }
    }
    s
}

#[cfg(test)]
mod tests {
    use super::*;

    fn cell(scheme: Scheme, n: usize) -> Cell {
        Cell {
            id: 7,
            scheme,
            n,
            beta: 2.0,
        }
    }

    #[test]
    fn type_ii_has_exactly_r_failures_censored_at_the_rth_order_statistic() {
        for (n, q) in [(10, 0.1), (10, 0.3), (10, 0.5), (30, 0.3), (100, 0.5)] {
            let c = cell(Scheme::TypeII { q }, n);
            let r = type_ii_failures(n, q);
            for rep in 0..20 {
                let (x, flags) = draw(&c, rep);
                assert_eq!(flags.iter().filter(|f| !**f).count(), r);
                let stop = x[r - 1];
                assert!(!flags[r - 1]);
                assert!(x[..r].windows(2).all(|w| w[0] <= w[1]));
                assert!(x[r..].iter().all(|v| *v == stop));
                assert!(flags[r..].iter().all(|f| *f));
            }
        }
        assert_eq!(type_ii_failures(10, 0.1), 9);
        assert_eq!(type_ii_failures(10, 0.3), 7);
        assert_eq!(type_ii_failures(10, 0.5), 5);
    }

    #[test]
    fn type_i_censors_at_the_fixed_stop() {
        let q = 0.3;
        let c = cell(Scheme::TypeI { q }, 200);
        let stop = Weibull::new(2.0, ETA).unwrap().quantile(1.0 - q);
        let (x, flags) = draw(&c, 3);
        for (v, f) in x.iter().zip(&flags) {
            if *f {
                assert_eq!(*v, stop);
            } else {
                assert!(*v <= stop);
            }
        }
        let censored = flags.iter().filter(|f| **f).count();
        assert!((20..=100).contains(&censored), "{censored}");
    }

    #[test]
    fn zero_fraction_is_the_complete_sample() {
        let complete = cell(Scheme::Complete, 30);
        for scheme in [Scheme::TypeI { q: 0.0 }, Scheme::TypeII { q: 0.0 }] {
            let c = cell(scheme, 30);
            for rep in 0..5 {
                let (xc, fc) = draw(&complete, rep);
                let (mut x, f) = draw(&c, rep);
                assert!(f.iter().all(|f| !*f));
                x.sort_by(f64::total_cmp);
                let mut xs = xc.clone();
                xs.sort_by(f64::total_cmp);
                assert_eq!(x, xs);
                assert!(fc.iter().all(|f| !*f));
            }
        }
    }

    #[test]
    fn fit_errors_are_classified_and_count_as_not_covering() {
        assert_eq!(
            classify(&(vec![1.0, 2.0], vec![true, true]), 2.0),
            Outcome::AllCensored
        );
        assert_eq!(
            classify(&(vec![1.5; 5], vec![false; 5]), 2.0),
            Outcome::Degenerate
        );
        let outcomes = [
            Outcome::AllCensored,
            Outcome::Degenerate,
            Outcome::OtherError,
            Outcome::Fitted {
                beta: 2.0,
                eta: 2.0,
                covers_beta: true,
                covers_eta: false,
            },
        ];
        let r = tally(&cell(Scheme::Complete, 10), &outcomes);
        assert_eq!((r.all_censored, r.degenerate, r.other_errors), (1, 1, 1));
        assert_eq!((r.covered_beta, r.covered_eta), (1, 0));
        assert_eq!(r.fit_errors(), 3);
        assert!((r.coverage_beta() - 0.25).abs() < 1e-15);
    }

    #[test]
    fn unbounded_sides_cover() {
        let open = Interval {
            lower: 0.0,
            upper: f64::INFINITY,
        };
        assert!(covers(&open, 1e300));
        assert!(!covers(
            &Interval {
                lower: 1.0,
                upper: 2.0
            },
            3.0
        ));
    }

    #[test]
    fn pass_band_edges() {
        let mut r = tally(&cell(Scheme::Complete, 10), &[]);
        r.replicates = 1000;
        r.covered_beta = 930;
        r.covered_eta = 970;
        assert!(r.passes());
        r.covered_eta = 971;
        assert!(!r.passes());
        r.covered_eta = 950;
        r.covered_beta = 929;
        assert!(!r.passes());
    }

    #[test]
    fn cell_ids_are_their_indices() {
        for (i, c) in cells().iter().enumerate() {
            assert_eq!(c.id as usize, i);
        }
        assert_eq!(cells().len(), 2 * 7 * 3);
    }
}
