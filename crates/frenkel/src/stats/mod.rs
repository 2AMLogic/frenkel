//! Statistics of breakdown samples.
//!
//! - [`summary`]: sample mean and standard error of the mean.
//! - [`weibull`]: maximum-likelihood Weibull fit of a (possibly right-censored)
//!   sample with profile-likelihood confidence bounds, Weibull-plot positions
//!   and CSV output, and weakest-link area scaling. Method and sources:
//!   `docs/weibull-statistics.md`.
//! - [`model_selection`]: stress-dependent censored Weibull fit and AIC/BIC
//!   selection among the four M2 rate laws on synthetic data (M11, clause
//!   b); report `docs/reports/m11-model-selection.md`.
//! - [`projection`]: lifetime projection to a use condition with intervals and the
//!   spread across rate laws the data cannot reject (M11); report
//!   `docs/reports/m11-projection.md`.
//! - [`weibull_coverage`]: coverage study of those bounds on synthetic Type I
//!   and Type II censored samples (M11); report `docs/reports/m11-coverage.md`.

pub mod model_selection;
pub mod projection;
pub mod summary;
pub mod weibull;
pub mod weibull_coverage;
