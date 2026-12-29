//! Statistics of breakdown samples.
//!
//! - [`summary`]: sample mean and standard error of the mean.
//! - [`streaming_quantile`]: quantiles of a run too large to keep every
//!   sample, in bounded memory (M10 clause (d)) — a deterministic compactor
//!   hierarchy whose rank error is bounded for every stream and every thread
//!   count, answering on the same type-7 convention as
//!   [`crate::compliance::quantile`]. Not an input to the fits below: those
//!   need the whole sample.
//! - [`weibull`]: maximum-likelihood Weibull fit of a (possibly right-censored)
//!   sample with profile-likelihood confidence bounds, Weibull-plot positions
//!   and CSV output, and weakest-link area scaling. Method and sources:
//!   `docs/weibull-statistics.md`.
//! - [`mixture`]: two-mode (intrinsic plus extrinsic) Weibull mixture fit with
//!   profile-likelihood bounds and per-mode area scaling (M11); see
//!   `docs/weibull-statistics.md` section 8.
//! - [`model_selection`]: stress-dependent censored Weibull fit and AIC/BIC
//!   selection among the four M2 rate laws on synthetic data (M11, clause
//!   b); report `docs/reports/m11-model-selection.md`.
//! - [`low_tail`]: analytic low-percentile failure probability from a Weibull
//!   fit with area scaling, a profile-likelihood interval, a support flag and
//!   regime warnings (M1, M11).
//! - [`low_tail_uncertainty`]: parameter uncertainty of the low-tail result
//!   (extension slope), reported apart from the sampling interval and combined
//!   with it (M11); report `docs/reports/m11-parameter-uncertainty.md`.
//! - [`projection`]: lifetime projection to a use condition with intervals and the
//!   spread across rate laws the data cannot reject (M11); report
//!   `docs/reports/m11-projection.md`.
//! - [`projection_profile`]: the same projection under a periodic profile of
//!   voltage levels, additive damage and no recovery (M11, #858); report
//!   `docs/reports/m11-projection.md`, section 5.
//! - [`projection_uncertainty`]: declared uncertainty of the temperature factor
//!   and the target fraction in a lifetime projection, beside the fit interval
//!   (M11, #405).
//! - [`uncertainty`]: first-order propagation of declared parameter uncertainty
//!   into a derived output, split from sampling uncertainty (M11); note
//!   `docs/design/m11-parameter-uncertainty.md`.
//! - [`weibull_coverage`]: coverage study of those bounds on synthetic Type I
//!   and Type II censored samples (M11); report `docs/reports/m11-coverage.md`.

pub mod low_tail;
pub mod low_tail_uncertainty;
pub mod mixture;
pub mod model_selection;
pub mod projection;
pub mod projection_profile;
pub mod projection_uncertainty;
pub mod streaming_quantile;
pub mod summary;
pub mod uncertainty;
pub mod weibull;
pub mod weibull_coverage;

/// Half-width of the required coverage band around 95 %. Shared by the
/// coverage studies so their tables stay comparable.
pub const BAND: f64 = 0.02;

/// Cells with at least this many (expected or actual) failures must lie in
/// the band; smaller ones are reported only (roadmap M11 (a)). Each study
/// decides what counts as a cell's failures.
pub const REQUIRED_FAILURES: f64 = 30.0;

/// Rounding allowance at the edges of the band: `0.97 - 0.95` exceeds `0.02`
/// in `f64`. Far below the step of a coverage, one over the replicates.
const BAND_ROUNDING: f64 = 1.0e-12;

/// Whether `coverage` lies in `0.95 ± BAND`, both edges included.
#[must_use]
pub fn in_band(coverage: f64) -> bool {
    (coverage - 0.95).abs() <= BAND + BAND_ROUNDING
}

#[cfg(test)]
mod tests {
    use super::in_band;

    #[test]
    fn the_band_includes_its_edges_and_nothing_beyond() {
        for n in [100_u32, 1000, 100_000] {
            let at = |percent: u32| n / 100 * percent;
            let inside = |k: u32| in_band(f64::from(k) / f64::from(n));
            assert!(inside(at(93)) && inside(at(97)), "edges, n = {n}");
            assert!(inside(at(93) + 1) && inside(at(97) - 1), "within, n = {n}");
            assert!(
                !inside(at(93) - 1) && !inside(at(97) + 1),
                "beyond, n = {n}"
            );
        }
    }
}
