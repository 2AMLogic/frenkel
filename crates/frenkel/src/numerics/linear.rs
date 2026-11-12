//! Unweighted least-squares line fit, the tridiagonal (Thomas) solve and the
//! dense symmetric positive definite (Cholesky) solve, the single owner of
//! that arithmetic.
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

/// Cholesky factor `L` (`A = L Lᵀ`, lower triangle, row-major `n × n`) of the
/// symmetric positive definite matrix whose entry `(i, j)`, `j <= i`, is
/// `a(i, j)` \[textbook\].
///
/// A pivot is rejected, and its row index returned as the error, when it is
/// not finite or does not exceed `pivot_floor` (`0.0` means "not positive";
/// a caller wanting a relative test passes `floor * scale`). Operations run in
/// index order, so equal inputs give bit-identical outputs.
///
/// # Errors
///
/// `Err(i)` with the row `i` of the first rejected pivot.
pub fn cholesky(
    n: usize,
    a: impl Fn(usize, usize) -> f64,
    pivot_floor: f64,
) -> Result<Vec<Vec<f64>>, usize> {
    let mut l = vec![vec![0.0; n]; n];
    for i in 0..n {
        for j in 0..=i {
            let dot: f64 = l[i][..j].iter().zip(&l[j][..j]).map(|(p, q)| p * q).sum();
            let s = a(i, j) - dot;
            if i == j {
                if !s.is_finite() || s <= pivot_floor {
                    return Err(i);
                }
                l[i][i] = s.sqrt();
            } else {
                l[i][j] = s / l[j][j];
            }
        }
    }
    Ok(l)
}

/// Solves `L y = b` for the lower-triangular `l` of [`cholesky`] by forward
/// substitution. `gᵀ A⁻¹ g = |y|²` for `b = g`.
#[must_use]
pub fn forward_substitute(l: &[Vec<f64>], b: &[f64]) -> Vec<f64> {
    let mut y = vec![0.0; b.len()];
    for i in 0..b.len() {
        let s: f64 = (0..i).map(|k| l[i][k] * y[k]).sum();
        y[i] = (b[i] - s) / l[i][i];
    }
    y
}

/// Solves `A x = b` for a symmetric positive definite `A` by [`cholesky`]
/// then forward and back substitution.
///
/// # Errors
///
/// `Err(i)` with the row of the first rejected pivot, see [`cholesky`].
pub fn solve_spd(
    b: &[f64],
    a: impl Fn(usize, usize) -> f64,
    pivot_floor: f64,
) -> Result<Vec<f64>, usize> {
    let m = b.len();
    let l = cholesky(m, a, pivot_floor)?;
    let y = forward_substitute(&l, b);
    let mut x = vec![0.0; m];
    for i in (0..m).rev() {
        let s: f64 = (i + 1..m).map(|k| l[k][i] * x[k]).sum();
        x[i] = (y[i] - s) / l[i][i];
    }
    Ok(x)
}

#[cfg(test)]
mod tests {
    use super::{cholesky, forward_substitute, line_fit, solve_spd, solve_tridiagonal};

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
    fn spd_solve_matches_known_solution() {
        let m = [[4.0, 2.0, 0.0], [2.0, 5.0, 1.0], [0.0, 1.0, 3.0]];
        let x = [1.0, -2.0, 0.5];
        let b: Vec<f64> = (0..3)
            .map(|i| (0..3).map(|j| m[i][j] * x[j]).sum())
            .collect();
        let got = solve_spd(&b, |i, j| m[i][j], 0.0).unwrap();
        for (g, w) in got.iter().zip(&x) {
            assert!((g - w).abs() < 1e-14);
        }
        // gT M^-1 g = |L^-1 g|^2.
        let l = cholesky(3, |i, j| m[i][j], 0.0).unwrap();
        let y = forward_substitute(&l, &b);
        let q: f64 = y.iter().map(|v| v * v).sum();
        let want: f64 = b.iter().zip(&x).map(|(p, q)| p * q).sum();
        assert!((q - want).abs() < 1e-12);
    }

    #[test]
    fn spd_rejects_bad_pivots() {
        // Second pivot is zero.
        let m = [[1.0, 1.0], [1.0, 1.0]];
        assert_eq!(cholesky(2, |i, j| m[i][j], 0.0).unwrap_err(), 1);
        assert_eq!(solve_spd(&[1.0, 1.0], |i, j| m[i][j], 0.0), Err(1));
        // A relative floor rejects a small positive pivot.
        assert_eq!(cholesky(1, |_, _| 1e-12, 1e-10).unwrap_err(), 0);
        assert!(cholesky(1, |_, _| f64::NAN, 0.0).is_err());
        assert!(cholesky(1, |_, _| f64::INFINITY, 0.0).is_err());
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
