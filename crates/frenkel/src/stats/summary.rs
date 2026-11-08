//! Sample mean and standard error of the mean.
//!
//! The textbook estimator for `n` independent samples `x_i` (see any
//! introductory statistics text, e.g. J. R. Taylor, *An Introduction to Error
//! Analysis*, 2nd ed., University Science Books, 1997, ch. 4): the mean
//! `m = (1/n) sum x_i`, the unbiased sample variance
//! `s^2 = sum (x_i - m)^2 / (n - 1)`, and the standard error of the mean
//! `s / sqrt(n)`.

/// Sample mean and standard error of the mean of `x`.
///
/// Returns `(m, se)` with `m = sum(x) / n`, the unbiased sample variance
/// `s^2 = sum((x_i - m)^2) / (n - 1)` and `se = sqrt(s^2 / n)`. Both sums run
/// left to right, so the result is reproducible bit for bit.
///
/// Needs `n >= 2`. For `n == 1` the variance is `0 / 0` and the result is
/// NaN; for an empty slice the mean is NaN as well.
#[must_use]
pub fn mean_and_standard_error(x: &[f64]) -> (f64, f64) {
    #[allow(clippy::cast_precision_loss)]
    let n = x.len() as f64;
    let m = x.iter().sum::<f64>() / n;
    let var = x.iter().map(|v| (v - m) * (v - m)).sum::<f64>() / (n - 1.0);
    (m, (var / n).sqrt())
}

#[cfg(test)]
mod tests {
    use super::mean_and_standard_error;

    #[test]
    fn matches_a_hand_worked_value() {
        // x = 2, 4, 4, 4, 5, 5, 7, 9: m = 5, sum (x - m)^2 = 32,
        // s^2 = 32 / 7, se = sqrt(32 / 56) = sqrt(4 / 7).
        let (m, se) = mean_and_standard_error(&[2.0, 4.0, 4.0, 4.0, 5.0, 5.0, 7.0, 9.0]);
        assert_eq!(m, 5.0);
        assert!((se - (4.0_f64 / 7.0).sqrt()).abs() < 1e-15, "{se}");
    }

    #[test]
    fn a_constant_sample_has_zero_error() {
        assert_eq!(mean_and_standard_error(&[3.0, 3.0, 3.0]), (3.0, 0.0));
    }
}
