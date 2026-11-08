//! Statistics of breakdown samples.
//!
//! - [`summary`]: sample mean and standard error of the mean.
//! - [`weibull`]: maximum-likelihood Weibull fit of a (possibly right-censored)
//!   sample with profile-likelihood confidence bounds, Weibull-plot positions
//!   and CSV output, and weakest-link area scaling. Method and sources:
//!   `docs/weibull-statistics.md`.
//! - [`weibull_coverage`]: coverage study of those bounds on synthetic Type I
//!   and Type II censored samples (M11); report `docs/reports/m11-coverage.md`.

pub mod summary;
pub mod weibull;
pub mod weibull_coverage;
