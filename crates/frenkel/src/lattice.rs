//! The oxide as a lattice of cubic cells (milestone M1).
//!
//! The cell-based percolation picture of oxide breakdown divides the oxide
//! into cubic cells of edge `a0` between two electrodes. Defects are generated
//! in cells, and breakdown is the first cluster of defective cells that
//! connects the two electrodes:
//!
//! - R. Degraeve, G. Groeseneken, R. Bellens, J. L. Ogier, M. Depas,
//!   P. J. Roussel and H. E. Maes, "New insights in the relation between
//!   electron trap generation and the statistical properties of oxide
//!   breakdown", IEEE Trans. Electron Devices 45, 904 (1998),
//!   doi:10.1109/16.662800. **\[unchecked\]**: bibliographic record checked,
//!   full text not read.
//! - J. H. Stathis, "Percolation models for gate oxide breakdown", J. Appl.
//!   Phys. 86, 5757 (1999), doi:10.1063/1.371590. **\[read\]** (#702, text in
//!   full): sites of a cubic lattice are occupied at random and breakdown is
//!   a cluster that joins both faces (Sec. IV, pp. 5759–5760). Its defect
//!   size fits (`a0 = 2.7 ± 0.3 nm`, p. 5762; `3.5 nm`, p. 5763) are in
//!   `docs/literature/weibull-thickness.md`.
//!
//! No number is taken from either paper; this module only builds the
//! geometry. The marks are those of `CONTRIBUTING.md`, "Citation marks".
//!
//! # Geometry
//!
//! A [`Lattice`] covers a square area `A` and a thickness `t_ox` with
//! `nx = ny = sqrt(A)/a0` cells laterally and `nz = t_ox/a0` layers. Both
//! ratios must be integers to within a relative tolerance of
//! [`INTEGER_TOLERANCE`]; the constructor refuses other inputs rather than
//! rounding them silently. Lateral boundaries are **open** (no periodic wrap).
//! Layer `z = 0` touches the top electrode and layer `z = nz - 1` the bottom
//! electrode.
//!
//! Cells are numbered `index = x + nx * (y + ny * z)` as `u32`, so a lattice
//! holds at most `u32::MAX - 1` cells. The limit is one below the `u32` index
//! range so that the percolation detector's node ids (defects + 2, for the two
//! electrode nodes) also fit `u32`; it stays within the per-sample draw index
//! of `frenkel::rng` (one stream per draw, `docs/architecture.md`).
//!
//! # Neighbour rule
//!
//! Which cells count as touching is a modelling choice, not a sourced number.
//! [`NeighbourRule`] offers face-sharing cells (6 neighbours, the default),
//! face or edge sharing (18) and face, edge or corner sharing (26). The rule
//! changes the statistics: a larger neighbourhood connects every defect set
//! at least as early, so it lowers the defect count at breakdown (`N_BD`) and
//! changes its spread and hence the Weibull slope. The rule is part of the
//! public API so that later comparisons can state and match it.

use std::fmt;

use crate::parameter::Parameter;

/// Relative tolerance within which `sqrt(A)/a0` and `t_ox/a0` must be
/// integers.
pub const INTEGER_TOLERANCE: f64 = 1e-6;

/// Which cells are neighbours of a cell.
///
/// See the module documentation: the rule is a modelling choice and it shifts
/// the breakdown statistics.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
pub enum NeighbourRule {
    /// Cells that share a face: 6 neighbours in the interior.
    #[default]
    Face,
    /// Cells that share a face or an edge: 18 neighbours in the interior.
    FaceEdge,
    /// Cells that share a face, an edge or a corner: 26 neighbours in the
    /// interior.
    FaceEdgeCorner,
}

impl NeighbourRule {
    /// All three rules, in increasing neighbourhood size.
    pub const ALL: [Self; 3] = [Self::Face, Self::FaceEdge, Self::FaceEdgeCorner];

    /// Number of neighbours of an interior cell.
    #[must_use]
    pub const fn interior_count(self) -> usize {
        match self {
            Self::Face => 6,
            Self::FaceEdge => 18,
            Self::FaceEdgeCorner => 26,
        }
    }

    /// Largest number of non-zero components an offset may have.
    const fn max_nonzero(self) -> u8 {
        match self {
            Self::Face => 1,
            Self::FaceEdge => 2,
            Self::FaceEdgeCorner => 3,
        }
    }
}

/// The 26 offsets `(dx, dy, dz)` in a fixed order (`dz`, then `dy`, then
/// `dx`, each from -1 to 1). The order fixes the order of
/// [`Lattice::neighbours`], which makes path extraction deterministic.
const OFFSETS: [(i8, i8, i8); 26] = {
    let mut out = [(0i8, 0i8, 0i8); 26];
    let mut n = 0;
    let mut dz = -1i8;
    while dz <= 1 {
        let mut dy = -1i8;
        while dy <= 1 {
            let mut dx = -1i8;
            while dx <= 1 {
                if !(dx == 0 && dy == 0 && dz == 0) {
                    out[n] = (dx, dy, dz);
                    n += 1;
                }
                dx += 1;
            }
            dy += 1;
        }
        dz += 1;
    }
    out
};

/// The geometric quantity an error refers to.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Quantity {
    /// The cell edge `a0`.
    CellSize,
    /// The area `A`.
    Area,
    /// The oxide thickness `t_ox`.
    Thickness,
}

impl fmt::Display for Quantity {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::CellSize => "cell size a0",
            Self::Area => "area A",
            Self::Thickness => "thickness t_ox",
        })
    }
}

/// Why a [`Lattice`] was refused.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum LatticeError {
    /// The quantity is zero or negative.
    NonPositive(Quantity),
    /// The derived area or thickness cannot be represented as a finite positive number.
    Unrepresentable(Quantity),
    /// The cell count along the quantity (`sqrt(A)/a0` or `t_ox/a0`) is
    /// below one cell.
    BelowOneCell {
        /// `Area` (lateral count) or `Thickness` (layer count).
        quantity: Quantity,
        /// The ratio that was below one.
        ratio: f64,
    },
    /// The cell count along the quantity is not an integer to within
    /// [`INTEGER_TOLERANCE`].
    NotInteger {
        /// `Area` (lateral count) or `Thickness` (layer count).
        quantity: Quantity,
        /// The non-integer ratio.
        ratio: f64,
    },
    /// The lattice would have more than `u32::MAX - 1` cells (or the ratio
    /// is not finite).
    TooManyCells,
}

impl fmt::Display for LatticeError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NonPositive(q) => write!(f, "{q} must be positive"),
            Self::Unrepresentable(q) => write!(f, "{q} is outside the finite positive range"),
            Self::BelowOneCell { quantity, ratio } => {
                write!(f, "{quantity} spans {ratio} cells, fewer than one")
            }
            Self::NotInteger { quantity, ratio } => write!(
                f,
                "{quantity} spans {ratio} cells, not an integer to within a relative {INTEGER_TOLERANCE}"
            ),
            Self::TooManyCells => write!(f, "lattice has more than {} cells", MAX_CELLS),
        }
    }
}

impl std::error::Error for LatticeError {}

/// A box of cubic cells between two electrodes. See the module documentation.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Lattice {
    nx: u32,
    ny: u32,
    nz: u32,
    a0: Parameter,
    area: Parameter,
    thickness: Parameter,
}

/// Largest admitted cell count, `u32::MAX - 1`. Detector node ids are
/// `defects + 2` (two electrode nodes), so this keeps every id within `u32`.
const MAX_CELLS: u32 = u32::MAX - 1;

fn check_cell_total(nx: u32, ny: u32, nz: u32) -> Result<(), LatticeError> {
    match nx.checked_mul(ny).and_then(|xy| xy.checked_mul(nz)) {
        Some(total) if total <= MAX_CELLS => Ok(()),
        _ => Err(LatticeError::TooManyCells),
    }
}

/// Cell count `ratio`, checked to be a positive integer within tolerance and
/// at most `u32::MAX`.
pub(crate) fn cell_count(quantity: Quantity, ratio: f64) -> Result<u32, LatticeError> {
    if !ratio.is_finite() || ratio > f64::from(u32::MAX) {
        return Err(LatticeError::TooManyCells);
    }
    let rounded = ratio.round();
    if rounded < 1.0 {
        return Err(LatticeError::BelowOneCell { quantity, ratio });
    }
    if (ratio - rounded).abs() > INTEGER_TOLERANCE * rounded {
        return Err(LatticeError::NotInteger { quantity, ratio });
    }
    // In range and integral by the checks above.
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    Ok(rounded as u32)
}

impl Lattice {
    /// Builds the lattice for cell edge `a0` (m), area `area` (m^2) and oxide
    /// thickness `thickness` (m). The parameters are kept for provenance.
    ///
    /// ```
    /// use frenkel::lattice::Lattice;
    /// use frenkel::parameter::Parameter;
    ///
    /// let a0 = Parameter::assumed(1.0e-9, "m");
    /// let area = Parameter::assumed(1.0e-16, "m^2");
    /// let t_ox = Parameter::assumed(4.0e-9, "m");
    /// let lattice = Lattice::from_parameters(a0, area, t_ox).unwrap();
    /// assert_eq!(lattice.dims(), (10, 10, 4));
    /// assert_eq!(lattice.cell_count(), 400);
    /// ```
    ///
    /// # Errors
    ///
    /// Returns a [`LatticeError`] if a quantity is not positive, a cell
    /// count is below one or not an integer to within
    /// [`INTEGER_TOLERANCE`], or the lattice exceeds `u32::MAX - 1` cells.
    pub fn from_parameters(
        a0: Parameter,
        area: Parameter,
        thickness: Parameter,
    ) -> Result<Self, LatticeError> {
        for (p, q) in [
            (a0, Quantity::CellSize),
            (area, Quantity::Area),
            (thickness, Quantity::Thickness),
        ] {
            if p.value() <= 0.0 {
                return Err(LatticeError::NonPositive(q));
            }
        }
        let a = a0.value();
        let lateral = cell_count(Quantity::Area, area.value().sqrt() / a)?;
        let layers = cell_count(Quantity::Thickness, thickness.value() / a)?;
        check_cell_total(lateral, lateral, layers)?;
        Ok(Self {
            nx: lateral,
            ny: lateral,
            nz: layers,
            a0,
            area,
            thickness,
        })
    }

    /// Builds a lattice of `nx x ny x nz` cells of edge `a0` (m), not
    /// necessarily square laterally. The area and thickness parameters are
    /// `nx ny a0^2` and `nz a0`, assumed (derived from the counts).
    ///
    /// ```
    /// use frenkel::lattice::Lattice;
    /// use frenkel::parameter::Parameter;
    ///
    /// let a0 = Parameter::assumed(1.0e-9, "m");
    /// let lattice = Lattice::from_cells(61, 9, 1, a0).unwrap();
    /// assert_eq!(lattice.dims(), (61, 9, 1));
    /// ```
    ///
    /// # Errors
    ///
    /// [`LatticeError::NonPositive`] for `a0 <= 0`,
    /// [`LatticeError::BelowOneCell`] for a zero count,
    /// [`LatticeError::Unrepresentable`] for a derived area or thickness
    /// outside the finite positive range, and
    /// [`LatticeError::TooManyCells`] above `u32::MAX - 1` cells.
    pub fn from_cells(nx: u32, ny: u32, nz: u32, a0: Parameter) -> Result<Self, LatticeError> {
        if a0.value() <= 0.0 {
            return Err(LatticeError::NonPositive(Quantity::CellSize));
        }
        for (n, q) in [
            (nx, Quantity::Area),
            (ny, Quantity::Area),
            (nz, Quantity::Thickness),
        ] {
            if n == 0 {
                return Err(LatticeError::BelowOneCell {
                    quantity: q,
                    ratio: 0.0,
                });
            }
        }
        check_cell_total(nx, ny, nz)?;
        let a = a0.value();
        let area = f64::from(nx) * f64::from(ny) * a * a;
        let thickness = f64::from(nz) * a;
        for (value, quantity) in [(area, Quantity::Area), (thickness, Quantity::Thickness)] {
            if !value.is_finite() || value <= 0.0 {
                return Err(LatticeError::Unrepresentable(quantity));
            }
        }
        Ok(Self {
            nx,
            ny,
            nz,
            a0,
            area: Parameter::assumed(area, "m^2"),
            thickness: Parameter::assumed(thickness, "m"),
        })
    }

    /// `(nx, ny, nz)`: cells along x, along y, and layers.
    #[must_use]
    pub const fn dims(&self) -> (u32, u32, u32) {
        (self.nx, self.ny, self.nz)
    }

    /// Number of layers, `nz = t_ox / a0`.
    #[must_use]
    pub const fn layers(&self) -> u32 {
        self.nz
    }

    /// Total number of cells, `nx * ny * nz` (at most `u32::MAX - 1`).
    #[must_use]
    pub const fn cell_count(&self) -> u32 {
        // Checked against MAX_CELLS at construction.
        self.nx * self.ny * self.nz
    }

    /// The cell edge, as given.
    #[must_use]
    pub const fn a0(&self) -> Parameter {
        self.a0
    }

    /// The area, as given.
    #[must_use]
    pub const fn area(&self) -> Parameter {
        self.area
    }

    /// The oxide thickness, as given.
    #[must_use]
    pub const fn thickness(&self) -> Parameter {
        self.thickness
    }

    /// Volume of the lattice, `nx * ny * nz * a0^3`, in m^3. Equal to
    /// `A * t_ox` up to the integer tolerance.
    #[must_use]
    pub fn volume(&self) -> f64 {
        f64::from(self.cell_count()) * self.a0.value().powi(3)
    }

    /// Cell index of `(x, y, z)`, or `None` outside the lattice.
    #[must_use]
    pub const fn index(&self, x: u32, y: u32, z: u32) -> Option<u32> {
        if x < self.nx && y < self.ny && z < self.nz {
            Some(x + self.nx * (y + self.ny * z))
        } else {
            None
        }
    }

    /// Coordinates `(x, y, z)` of cell `index`.
    ///
    /// # Panics
    ///
    /// Panics if `index` is not a cell of this lattice.
    #[must_use]
    pub fn coords(&self, index: u32) -> (u32, u32, u32) {
        assert!(index < self.cell_count(), "cell {index} outside lattice");
        let x = index % self.nx;
        let rest = index / self.nx;
        (x, rest % self.ny, rest / self.ny)
    }

    /// True if `index` lies in layer 0, next to the top electrode.
    #[must_use]
    pub fn touches_top(&self, index: u32) -> bool {
        self.coords(index).2 == 0
    }

    /// True if `index` lies in layer `nz - 1`, next to the bottom electrode.
    #[must_use]
    pub fn touches_bottom(&self, index: u32) -> bool {
        self.coords(index).2 == self.nz - 1
    }

    /// The neighbours of `index` under `rule`, in a fixed order (offsets
    /// ordered by `dz`, `dy`, `dx`). Cells outside the lattice are skipped:
    /// the lateral boundaries are open.
    ///
    /// # Panics
    ///
    /// Panics if `index` is not a cell of this lattice.
    pub fn neighbours(&self, index: u32, rule: NeighbourRule) -> impl Iterator<Item = u32> + '_ {
        let (x, y, z) = self.coords(index);
        let max = rule.max_nonzero();
        OFFSETS.iter().filter_map(move |&(dx, dy, dz)| {
            let nonzero = u8::from(dx != 0) + u8::from(dy != 0) + u8::from(dz != 0);
            if nonzero > max {
                return None;
            }
            let nx = x.checked_add_signed(i32::from(dx))?;
            let ny = y.checked_add_signed(i32::from(dy))?;
            let nz = z.checked_add_signed(i32::from(dz))?;
            self.index(nx, ny, nz)
        })
    }
}

#[cfg(test)]
mod tests {
    use super::{Lattice, LatticeError, NeighbourRule, Quantity};
    use crate::parameter::Parameter;

    fn m(v: f64) -> Parameter {
        Parameter::assumed(v, "m")
    }

    fn m2(v: f64) -> Parameter {
        Parameter::assumed(v, "m^2")
    }

    const A0: f64 = 1.0e-9;

    fn lattice(lateral: u32, layers: u32) -> Lattice {
        let side = f64::from(lateral) * A0;
        Lattice::from_parameters(m(A0), m2(side * side), m(f64::from(layers) * A0)).unwrap()
    }

    #[test]
    fn dims_and_volume() {
        let l = lattice(3, 5);
        assert_eq!(l.dims(), (3, 3, 5));
        assert_eq!(l.cell_count(), 45);
        assert!((l.volume() - 45.0 * A0.powi(3)).abs() < 1e-12 * l.volume());
    }

    #[test]
    fn index_and_coords_round_trip() {
        let l = lattice(4, 3);
        for i in 0..l.cell_count() {
            let (x, y, z) = l.coords(i);
            assert_eq!(l.index(x, y, z), Some(i));
        }
        assert_eq!(l.index(4, 0, 0), None);
        assert_eq!(l.index(0, 0, 3), None);
    }

    #[test]
    fn electrode_layers() {
        let l = lattice(2, 3);
        assert!(l.touches_top(l.index(1, 1, 0).unwrap()));
        assert!(!l.touches_bottom(l.index(1, 1, 0).unwrap()));
        assert!(l.touches_bottom(l.index(0, 1, 2).unwrap()));
        let single = lattice(2, 1);
        assert!(single.touches_top(0) && single.touches_bottom(0));
    }

    #[test]
    fn interior_neighbour_counts() {
        let l = lattice(3, 3);
        let centre = l.index(1, 1, 1).unwrap();
        for rule in NeighbourRule::ALL {
            let n: Vec<u32> = l.neighbours(centre, rule).collect();
            assert_eq!(n.len(), rule.interior_count(), "{rule:?}");
            assert!(!n.contains(&centre));
        }
    }

    #[test]
    fn corner_neighbours_are_clipped_by_open_boundaries() {
        let l = lattice(3, 3);
        let corner = l.index(0, 0, 0).unwrap();
        let counts: Vec<usize> = NeighbourRule::ALL
            .iter()
            .map(|&r| l.neighbours(corner, r).count())
            .collect();
        assert_eq!(counts, vec![3, 6, 7]);
    }

    #[test]
    fn neighbour_relation_is_symmetric() {
        let l = lattice(3, 4);
        for rule in NeighbourRule::ALL {
            for i in 0..l.cell_count() {
                for j in l.neighbours(i, rule) {
                    assert!(l.neighbours(j, rule).any(|k| k == i));
                }
            }
        }
    }

    #[test]
    fn default_rule_is_face_sharing() {
        assert_eq!(NeighbourRule::default(), NeighbourRule::Face);
    }

    #[test]
    fn non_integer_geometry_is_refused() {
        let err = Lattice::from_parameters(m(A0), m2(1.0e-18), m(2.5e-9)).unwrap_err();
        assert!(matches!(
            err,
            LatticeError::NotInteger {
                quantity: Quantity::Thickness,
                ..
            }
        ));
        let err = Lattice::from_parameters(m(A0), m2(2.0e-18), m(2.0e-9)).unwrap_err();
        assert!(matches!(
            err,
            LatticeError::NotInteger {
                quantity: Quantity::Area,
                ..
            }
        ));
        // Within the tolerance is accepted.
        let l = Lattice::from_parameters(m(A0), m2(1.0e-18), m(3.000_000_1e-9)).unwrap();
        assert_eq!(l.layers(), 3);
    }

    #[test]
    fn below_one_cell_and_non_positive_are_refused() {
        assert!(matches!(
            Lattice::from_parameters(m(A0), m2(1.0e-18), m(0.4e-9)),
            Err(LatticeError::BelowOneCell {
                quantity: Quantity::Thickness,
                ..
            })
        ));
        assert_eq!(
            Lattice::from_parameters(m(0.0), m2(1.0e-18), m(1.0e-9)),
            Err(LatticeError::NonPositive(Quantity::CellSize))
        );
        assert_eq!(
            Lattice::from_parameters(m(A0), m2(-1.0), m(1.0e-9)),
            Err(LatticeError::NonPositive(Quantity::Area))
        );
    }

    #[test]
    fn cell_cap_is_u32_max_minus_one() {
        // u32::MAX - 1 = 2 * 2147483647 is squarefree, so the only
        // nx == ny factorisation is 1 x 1 x N.
        let cells = |n: f64| Lattice::from_parameters(m(A0), m2(A0 * A0), m(n * A0));
        let l = cells(f64::from(u32::MAX - 1)).unwrap();
        assert_eq!(l.cell_count(), u32::MAX - 1);
        assert_eq!(cells(f64::from(u32::MAX)), Err(LatticeError::TooManyCells));
        assert!(LatticeError::TooManyCells
            .to_string()
            .contains(&(u32::MAX - 1).to_string()));
    }

    #[test]
    fn both_constructors_refuse_a_product_that_would_wrap_to_zero_in_u64() {
        // 2^24 * 2^24 * 2^16 = 2^64. Each dimension fits in u32.
        let side = 1 << 24;
        let depth = 1 << 16;
        assert_eq!(
            Lattice::from_cells(side, side, depth, m(1.0)),
            Err(LatticeError::TooManyCells)
        );
        assert_eq!(
            Lattice::from_parameters(m(1.0), m2(f64::from(side).powi(2)), m(f64::from(depth))),
            Err(LatticeError::TooManyCells)
        );
    }

    #[test]
    fn more_than_u32_max_cells_is_refused() {
        // 2^11 x 2^11 x 2^11 = 2^33 cells.
        let side = 2048.0 * A0;
        assert_eq!(
            Lattice::from_parameters(m(A0), m2(side * side), m(side)),
            Err(LatticeError::TooManyCells)
        );
        // A ratio beyond u32 on one axis alone.
        assert_eq!(
            Lattice::from_parameters(m(1.0e-30), m2(1.0e-18), m(1.0)),
            Err(LatticeError::TooManyCells)
        );
        // 65535 x 65535 x 1 fits.
        let side = 65_535.0 * A0;
        let l = Lattice::from_parameters(m(A0), m2(side * side), m(A0)).unwrap();
        assert_eq!(l.cell_count(), 65_535 * 65_535);
    }
}
