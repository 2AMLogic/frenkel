//! Fixed-order Gauss–Legendre quadrature.
//!
//! Nodes and weights are computed, not tabulated: each node is a root of the
//! Legendre polynomial `P_n`, found by Newton iteration, and the weight is
//! `2 / ((1 - x²) P_n'(x)²)`. This is the textbook construction; see Press et
//! al., *Numerical Recipes* ("gauleg"), as an algorithm reference only, and
//! Abramowitz & Stegun, section 25.4. Nothing is copied from any source.

use core::fmt;

/// Maximum Newton iterations per node. Convergence takes a handful of steps
/// from the starting guess used here; the cap only guards against a hang.
const MAX_NEWTON_ITERATIONS: usize = 100;

/// Error returned when a Gauss–Legendre rule cannot be built.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum QuadratureError {
    /// The requested order was zero. A rule needs at least one node.
    ZeroOrder,
    /// Newton iteration for a node did not converge within the iteration cap.
    NoConvergence,
}

impl fmt::Display for QuadratureError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::ZeroOrder => f.write_str("Gauss-Legendre order must be at least 1"),
            Self::NoConvergence => {
                f.write_str("Newton iteration for a Legendre root did not converge")
            }
        }
    }
}

impl std::error::Error for QuadratureError {}

/// An `n`-point Gauss–Legendre rule on `[-1, 1]`.
///
/// The rule integrates polynomials of degree up to `2n - 1` exactly (up to
/// rounding). Nodes are in ascending order and symmetric about zero; for odd
/// `n` the middle node is exactly `0.0`.
#[derive(Debug, Clone, PartialEq)]
pub struct GaussLegendre {
    nodes: Vec<f64>,
    weights: Vec<f64>,
}

impl GaussLegendre {
    /// Builds the `n`-point rule.
    ///
    /// # Errors
    ///
    /// Returns [`QuadratureError::ZeroOrder`] if `n == 0`, and
    /// [`QuadratureError::NoConvergence`] if Newton iteration fails to
    /// converge for some node (not expected for any practical order).
    pub fn new(n: usize) -> Result<Self, QuadratureError> {
        if n == 0 {
            return Err(QuadratureError::ZeroOrder);
        }
        let mut nodes = vec![0.0_f64; n];
        let mut weights = vec![0.0_f64; n];
        let nf = n as f64;
        // Roots are symmetric: solve for the positive half and mirror.
        for i in 0..n / 2 {
            // Standard starting guess for the (i+1)-th largest root.
            let mut x = (core::f64::consts::PI * (i as f64 + 0.75) / (nf + 0.5)).cos();
            let mut converged = false;
            for _ in 0..MAX_NEWTON_ITERATIONS {
                let (p, d) = legendre_and_derivative(n, x);
                let dx = p / d;
                x -= dx;
                if dx.abs() <= 4.0 * f64::EPSILON * x.abs().max(1.0) {
                    converged = true;
                    break;
                }
            }
            if !converged {
                return Err(QuadratureError::NoConvergence);
            }
            // Re-evaluate the derivative at the converged root for the weight.
            let (_, dp) = legendre_and_derivative(n, x);
            let w = 2.0 / ((1.0 - x * x) * dp * dp);
            nodes[i] = -x;
            nodes[n - 1 - i] = x;
            weights[i] = w;
            weights[n - 1 - i] = w;
        }
        if n % 2 == 1 {
            // P_n is odd for odd n, so zero is exactly a root; P_n'(0) is
            // computed from the recurrence for the weight.
            let (_, d) = legendre_and_derivative(n, 0.0);
            nodes[n / 2] = 0.0;
            weights[n / 2] = 2.0 / (d * d);
        }
        Ok(Self { nodes, weights })
    }

    /// The order `n` (number of nodes) of the rule.
    #[must_use]
    pub fn order(&self) -> usize {
        self.nodes.len()
    }

    /// The nodes on `[-1, 1]`, in ascending order.
    #[must_use]
    pub fn nodes(&self) -> &[f64] {
        &self.nodes
    }

    /// The weights matching [`nodes`](Self::nodes); they sum to 2.
    #[must_use]
    pub fn weights(&self) -> &[f64] {
        &self.weights
    }

    /// Integrates `f` over `[a, b]` by mapping the rule to that interval.
    ///
    /// A reversed interval (`a > b`) gives the negated integral, as usual.
    /// The result is NaN if `f` returns NaN or an endpoint is non-finite;
    /// no error is raised.
    pub fn integrate<F: FnMut(f64) -> f64>(&self, mut f: F, a: f64, b: f64) -> f64 {
        let half = 0.5 * (b - a);
        let mid = 0.5 * (b + a);
        let sum: f64 = self
            .nodes
            .iter()
            .zip(&self.weights)
            .map(|(&x, &w)| w * f(mid + half * x))
            .sum();
        half * sum
    }
}

/// The edges `(lo, hi)` of `panels` equal panels that tile `[a, b]`, in
/// ascending panel order, for a composite Gauss–Legendre rule.
///
/// Panel `p` runs from `lo = a + width * p` to `hi = lo + width`, where
/// `width = (b - a) / panels`; the last panel's upper edge is `b` exactly, so
/// the tiling closes with no rounding gap. The first lower edge is `a`
/// exactly. Only the edges are produced: integrating each panel with
/// [`GaussLegendre::integrate`] and summing the results is left to the caller,
/// which keeps its own accumulation order. The composite rule is the standard
/// one (any numerical-analysis text); it adds no model and no constant.
///
/// `panels = 0` yields nothing. A reversed or zero-width interval gives
/// negative or zero-width panels, with the same edge arithmetic.
#[allow(clippy::cast_precision_loss)]
pub fn panel_edges(a: f64, b: f64, panels: usize) -> impl Iterator<Item = (f64, f64)> {
    let width = (b - a) / panels as f64;
    (0..panels).map(move |p| {
        let lo = a + width * p as f64;
        let hi = if p + 1 == panels { b } else { lo + width };
        (lo, hi)
    })
}

/// Returns `(P_n(x), P_n'(x))` by the three-term recurrence.
fn legendre_and_derivative(n: usize, x: f64) -> (f64, f64) {
    let mut p0 = 1.0_f64;
    let mut p1 = x;
    for k in 2..=n {
        let kf = k as f64;
        let p2 = ((2.0 * kf - 1.0) * x * p1 - (kf - 1.0) * p0) / kf;
        p0 = p1;
        p1 = p2;
    }
    let p = if n == 0 { 1.0 } else { p1 };
    // (x² - 1) P_n' = n (x P_n - P_{n-1}); at x = ±1 this form degenerates,
    // but nodes are strictly interior.
    let d = if n == 0 {
        0.0
    } else {
        n as f64 * (x * p1 - p0) / (x * x - 1.0)
    };
    (p, d)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn close(a: f64, b: f64, rel: f64) -> bool {
        (a - b).abs() <= rel * b.abs().max(1.0)
    }

    #[test]
    fn zero_order_is_rejected() {
        assert_eq!(GaussLegendre::new(0), Err(QuadratureError::ZeroOrder));
    }

    #[test]
    fn order_one_is_midpoint_rule() {
        let g = GaussLegendre::new(1).unwrap();
        assert_eq!(g.order(), 1);
        assert_eq!(g.nodes(), &[0.0]);
        assert!(close(g.weights()[0], 2.0, 1e-15));
    }

    #[test]
    fn weights_sum_to_two_and_nodes_are_symmetric() {
        for n in [1, 2, 3, 5, 8, 16, 33, 64] {
            let g = GaussLegendre::new(n).unwrap();
            let s: f64 = g.weights().iter().sum();
            assert!(close(s, 2.0, 1e-13), "n={n} sum={s}");
            for i in 0..n {
                assert_eq!(g.nodes()[i], -g.nodes()[n - 1 - i]);
                assert!(g.weights()[i] > 0.0);
            }
            assert!(g.nodes().windows(2).all(|w| w[0] < w[1]));
        }
    }

    #[test]
    fn exact_to_degree_2n_minus_1() {
        // ∫_{-1}^{1} x^k dx = 2/(k+1) for even k, 0 for odd k.
        for n in [1, 2, 3, 4, 7, 12, 20] {
            let g = GaussLegendre::new(n).unwrap();
            for k in 0..2 * n {
                let got = g.integrate(|x| x.powi(k as i32), -1.0, 1.0);
                let want = if k % 2 == 0 {
                    2.0 / (k as f64 + 1.0)
                } else {
                    0.0
                };
                assert!(
                    (got - want).abs() <= 1e-13,
                    "n={n} k={k} got={got} want={want}"
                );
            }
        }
    }

    #[test]
    fn exact_on_shifted_interval() {
        // ∫_1^3 (x³ - 2x) dx = [x⁴/4 - x²]_1^3 = (81/4 - 9) - (1/4 - 1) = 12
        let g = GaussLegendre::new(2).unwrap();
        let got = g.integrate(|x| x * x * x - 2.0 * x, 1.0, 3.0);
        assert!(close(got, 12.0, 1e-13), "got={got}");
        // Reversed interval negates.
        let rev = g.integrate(|x| x * x * x - 2.0 * x, 3.0, 1.0);
        assert!(close(rev, -12.0, 1e-13));
    }

    #[test]
    fn large_order_still_exact_for_low_degree() {
        let g = GaussLegendre::new(64).unwrap();
        let got = g.integrate(|x| 3.0 * x * x + x, -1.0, 2.0);
        // [x³ + x²/2] from -1 to 2 = (8 + 2) - (-1 + 0.5) = 10.5
        assert!(close(got, 10.5, 1e-13), "got={got}");
    }

    #[test]
    fn integrates_sin_over_zero_to_pi() {
        let g = GaussLegendre::new(10).unwrap();
        let got = g.integrate(f64::sin, 0.0, core::f64::consts::PI);
        assert!((got - 2.0).abs() <= 1e-13, "got={got}");
    }

    #[test]
    fn construction_is_deterministic() {
        assert_eq!(
            GaussLegendre::new(37).unwrap(),
            GaussLegendre::new(37).unwrap()
        );
    }

    #[test]
    fn panel_edges_tile_the_interval_exactly() {
        for &(a, b, n) in &[(0.0, 1.0, 8_usize), (0.3, 7.7, 16), (-2.0, 5.5, 3)] {
            let edges: Vec<_> = panel_edges(a, b, n).collect();
            assert_eq!(edges.len(), n);
            assert_eq!(edges[0].0.to_bits(), a.to_bits());
            assert_eq!(edges[n - 1].1.to_bits(), b.to_bits());
        }
    }

    #[test]
    fn panel_edges_one_panel_is_the_whole_interval() {
        let edges: Vec<_> = panel_edges(0.25, 3.5, 1).collect();
        assert_eq!(edges, vec![(0.25, 3.5)]);
        let g = GaussLegendre::new(6).unwrap();
        let whole = g.integrate(|x| x.exp(), 0.25, 3.5);
        let (lo, hi) = edges[0];
        assert_eq!(g.integrate(|x| x.exp(), lo, hi).to_bits(), whole.to_bits());
    }

    #[test]
    fn panel_edges_zero_panels_is_empty() {
        assert_eq!(panel_edges(0.0, 1.0, 0).count(), 0);
    }

    #[test]
    fn panel_edges_sum_gives_exact_constant_and_polynomial() {
        let g = GaussLegendre::new(4).unwrap();
        let (a, b) = (0.5, 2.5);
        let constant: f64 = panel_edges(a, b, 8)
            .map(|(lo, hi)| g.integrate(|_| 3.0, lo, hi))
            .sum();
        assert!(close(constant, 3.0 * (b - a), 1e-14), "{constant}");
        // Degree 7 is integrated exactly by a 4-point rule on each panel.
        let poly: f64 = panel_edges(a, b, 8)
            .map(|(lo, hi)| g.integrate(|x| x.powi(7) - 2.0 * x, lo, hi))
            .sum();
        let want = (b.powi(8) - a.powi(8)) / 8.0 - (b * b - a * a);
        assert!(close(poly, want, 1e-12), "{poly} vs {want}");
    }
}
