//! Unweighted least-squares line fit, the single owner of that arithmetic.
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

#[cfg(test)]
mod tests {
    use super::line_fit;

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
