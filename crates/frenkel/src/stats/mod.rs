//! Statistics of breakdown samples.
//!
//! - [`weibull`]: maximum-likelihood Weibull fit of a (possibly right-censored)
//!   sample with profile-likelihood confidence bounds, Weibull-plot positions
//!   and CSV output, and weakest-link area scaling. Method and sources:
//!   `docs/weibull-statistics.md`.

pub mod weibull;
