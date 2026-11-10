//! Unweighted least-squares line fit and the tridiagonal (Thomas) solve, the
//! single owner of that arithmetic.
//!
//! The validation tables of the percolation (M3) and the DBM (M7) statistics
//! take the slope from here rather than keeping private copies (`CLAUDE.md`,
//! "A block is designed once").
//!
//! Pure function of its inputs: the means and the centred sums are
//! accumulated in input order, so equal inputs give bit-identical outputs on
//! any thread count.

/// An unweighted least-squares line `y = slope x + intercept`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct LineFit {
    /// Slope.
    pub slope: f64,
    /// Intercept.
    pub intercept: f64,
    /// Number of points.
    pub points: usize,
    /// Smallest `x`.
    pub x_min: f64,
    /// Largest `x`.
    pub x_max: f64,
}

impl LineFit {
    /// Where the line crosses `y = 0`, `-intercept/slope`.
    #[must_use]
    pub fn x_intercept(&self) -> f64 {
        -self.intercept / self.slope
    }
}

/// Unweighted least squares \[textbook\], summed in input order. `None`
/// for fewer than two points, mismatched lengths or no spread in `x`.
#[must_use]
pub fn line_fit(xs: &[f64], ys: &[f64]) -> Option<LineFit> {
    if xs.len() != ys.len() || xs.len() < 2 {
        return None;
    }
    #[allow(clippy::cast_precision_loss)]
    let n = xs.len() as f64;
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let sxx: f64 = xs.iter().map(|x| (x - mx) * (x - mx)).sum();
    let sxy: f64 = xs.iter().zip(ys).map(|(x, y)| (x - mx) * (y - my)).sum();
    if sxx <= 0.0 {
        return None;
    }
    let slope = sxy / sxx;
    Some(LineFit {
        slope,
        intercept: my - slope * mx,
        points: xs.len(),
        x_min: xs.iter().copied().fold(f64::INFINITY, f64::min),
        x_max: xs.iter().copied().fold(f64::NEG_INFINITY, f64::max),
    })
}

/// Solves a tridiagonal system `A x = rhs` by the Thomas algorithm
/// \[textbook\] (Gaussian elimination without pivoting), `O(n)`.
///
/// `lower[i]` is `A[i+1][i]`, `diag[i]` is `A[i][i]` and `upper[i]` is
/// `A[i][i+1]`. Without pivoting the elimination is stable for a
/// diagonally dominant matrix, which every caller here supplies (a resistor
/// ladder with non-negative shunt conductance). Returns `None` for
/// inconsistent lengths, an empty system or a zero or non-finite pivot.
/// Operations run in index order, so equal inputs give bit-identical outputs.
#[must_use]
pub fn solve_tridiagonal(
    lower: &[f64],
    diag: &[f64],
    upper: &[f64],
    rhs: &[f64],
) -> Option<Vec<f64>> {
    let n = diag.len();
    if n == 0 || rhs.len() != n || lower.len() + 1 != n || upper.len() + 1 != n {
        return None;
    }
    let mut c = vec![0.0; n];
    let mut d = vec![0.0; n];
    let mut pivot = diag[0];
    if pivot == 0.0 || !pivot.is_finite() {
        return None;
    }
    if n > 1 {
        c[0] = upper[0] / pivot;
    }
    d[0] = rhs[0] / pivot;
    for i in 1..n {
        pivot = diag[i] - lower[i - 1] * c[i - 1];
        if pivot == 0.0 || !pivot.is_finite() {
            return None;
        }
        if i + 1 < n {
            c[i] = upper[i] / pivot;
        }
        d[i] = (rhs[i] - lower[i - 1] * d[i - 1]) / pivot;
    }
    for i in (0..n - 1).rev() {
        d[i] -= c[i] * d[i + 1];
    }
    Some(d)
}

#[cfg(test)]
mod tests {
    use super::{line_fit, solve_tridiagonal};

    #[test]
    fn tridiagonal_matches_known_solution() {
        // Discrete -u'' = 1 with u = 0 ends, n = 4, h = 1/5: exact solution
        // of the difference equations is x(1-x)/2 at the nodes.
        let n = 4;
        let h = 0.2;
        let lower = vec![-1.0; n - 1];
        let upper = vec![-1.0; n - 1];
        let diag = vec![2.0; n];
        let rhs = vec![h * h; n];
        let u = solve_tridiagonal(&lower, &diag, &upper, &rhs).unwrap();
        for (i, v) in u.iter().enumerate() {
            let x = (i as f64 + 1.0) * h;
            assert!((v - x * (1.0 - x) / 2.0).abs() < 1e-14);
        }
        assert_eq!(solve_tridiagonal(&[], &[4.0], &[], &[2.0]).unwrap(), [0.5]);
        assert!(solve_tridiagonal(&[], &[0.0], &[], &[2.0]).is_none());
        assert!(solve_tridiagonal(&[1.0], &[1.0], &[], &[1.0]).is_none());
        assert!(solve_tridiagonal(&[], &[], &[], &[]).is_none());
    }

    #[test]
    fn recovers_a_line() {
        let xs = [0.0, 1.0, 2.0, 3.0];
        let ys = [1.0, 3.0, 5.0, 7.0];
        let f = line_fit(&xs, &ys).unwrap();
        assert!((f.slope - 2.0).abs() < 1e-12);
        assert!((f.intercept - 1.0).abs() < 1e-12);
        assert_eq!(f.points, 4);
        assert!((f.x_intercept() + 0.5).abs() < 1e-12);
    }

    #[test]
    fn degenerate_input_is_none() {
        assert!(line_fit(&[1.0], &[1.0]).is_none());
        assert!(line_fit(&[1.0, 1.0], &[1.0, 2.0]).is_none());
        assert!(line_fit(&[1.0, 2.0], &[1.0]).is_none());
    }
}
