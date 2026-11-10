//! Two crossed strip conductors separated by a thin film: the 3-D field map
//! with edge and corner enhancement (milestone M3, issue #347).
//!
//! # Geometry
//!
//! Everything is a whole number of cells of edge `a0` on the lattice-aligned
//! mesh of [`super`]. Layer 0 is the top. From the top down the layers are
//!
//! 1. strip A, `thickness_a` layers: a strip of `width_a` cells running along
//!    x, centred in y, across the whole lattice;
//! 2. the film, `film` layers, relative permittivity `eps_film`, filling the
//!    whole lattice;
//! 3. strip B, `thickness_b` layers: a strip of `width_b` cells running along
//!    y, centred in x;
//! 4. `below` layers of the surrounding dielectric, then a grounded plane
//!    under the lattice (only when `below > 0`).
//!
//! The strips cross in the **overlap**, `width_b` cells in x by `width_a`
//! cells in y. The cells of strip layers that are not strip are the
//! surrounding dielectric, relative permittivity `eps_surround`. The side
//! walls are natural boundaries ([`super::multi_electrode`]), so the strips
//! run into them; a strip narrower than the lattice is centred with
//! `(side - width) / 2` cells (rounded down) on its low side.
//!
//! Strip A is driven at `voltage`. Strip B is driven at its own potential
//! ([`SecondStrip::Driven`]; `0` is the fully stressed crossing, a fraction
//! of `voltage` a partly stressed one) or floats uncharged
//! ([`SecondStrip::Floating`]), which needs the grounded plane to fix its
//! potential: with `below == 0` it would simply follow strip A.
//!
//! # Method
//!
//! No solver is written here: the spec becomes two [`Conductor`]s and goes to
//! [`multi_electrode_map`], which uses `geode-fem` by the pinned reference of
//! `CONTRIBUTING.md`. Only the geometry, the region classification and the
//! weights are new.
//!
//! # Edge radius: an inscribed staircase
//!
//! The mesh is lattice-aligned, so a rounded edge can only be a staircase
//! (`docs/design/m3-fields.md`; body-fitted meshing is out of scope). For a
//! radius of `r` cells, on each of the two long edges of a strip's film-facing
//! face, the cell at offset `j` from the side face and `k` from the film face
//! (both counted from 0) is removed from the strip, leaving dielectric, when
//! its outer corner lies outside the circle of radius `r` cells centred
//! `(r, r)` cells in from that edge:
//! `(j - r)^2 + (k - r)^2 > r^2` with `j, k < r`. The kept cells are inside
//! the circle, so the staircase is inscribed. Radius 0 is the sharp edge, and
//! radius 1 already removes the corner cell. The radius is a multiple of the
//! cell edge, so it can only be compared with a physical radius at the cell
//! size stated with the result.
//!
//! # Regions and the peak field
//!
//! Cells of the film layers are classified by where they sit under
//! the overlap ([`Region`]), the overlap being where both strips reach the
//! film face: the rectangle of the two widths, inset by the edge radius on
//! every side. A cell within one cell of a side of the overlap
//! is **edge**, within one of two sides is **corner**, other cells of the
//! overlap are **interior**, and the rest of the film is **outside**. This
//! depends only on the geometry. The cells of the surrounding dielectric are
//! given no region and no weight: breakdown is taken across the film.
//!
//! The field at a convex conductor corner is singular, so the "peak field" is
//! the **maximum cell-averaged `|E|`** over the cells of a region at the
//! stated cell size, divided by the parallel-plate value
//! `|V_A - V_B| / (film a0)`. How it behaves under refinement is a result
//! ([`CrossedStripsMap::peak_ratio`]), not an assumption.
//!
//! # Units
//!
//! SI: lengths in m, potentials in V, fields in V/m.
//!
//! # Example
//!
//! ```
//! use frenkel::fieldmap::crossed_strips::{
//!     crossed_strips_map, CrossedStripsSpec, Region, SecondStrip,
//! };
//!
//! // Strips as wide as the lattice: the overlap is the whole film.
//! let spec = CrossedStripsSpec::new(1.0e-9, 4, 4, 4, 1, 1, 1, 0, 3.9, 3.9, 1.0,
//!     SecondStrip::Driven { potential: 0.0 });
//! let map = crossed_strips_map(&spec).unwrap();
//! // The parallel-plate field V / t_film = 1 V / 1 nm.
//! let r = map.peak_ratio(Region::Interior).unwrap();
//! assert!((r - 1.0).abs() < 1e-9);
//! ```

use std::fmt;

use super::conductors::Conductor;
use super::conductors::Plane;
use super::multi_electrode::{
    multi_electrode_map, MultiElectrodeError, MultiElectrodeMap, MultiElectrodeSpec,
};
use crate::lattice::Lattice;
use crate::testing::lattice_with;

/// Where a film cell sits relative to the overlap of the two strips.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Region {
    /// Within one cell of two sides of the overlap.
    Corner,
    /// Within one cell of one side of the overlap.
    Edge,
    /// In the overlap, farther than one cell from every side.
    Interior,
    /// In the film, outside the overlap.
    Outside,
}

impl Region {
    /// The four regions, in the order of [`CrossedStripsMap::fractions`].
    pub const ALL: [Self; 4] = [Self::Corner, Self::Edge, Self::Interior, Self::Outside];

    /// Position in [`Self::ALL`].
    #[must_use]
    pub const fn index(self) -> usize {
        match self {
            Self::Corner => 0,
            Self::Edge => 1,
            Self::Interior => 2,
            Self::Outside => 3,
        }
    }
}

/// What the second (lower) strip is held at.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum SecondStrip {
    /// Driven at this potential, V.
    Driven {
        /// Potential, V.
        potential: f64,
    },
    /// Floating with zero net charge; needs `below > 0`.
    Floating,
}

/// The crossed-strip case. See the module documentation for the layout.
#[derive(Debug, Clone, PartialEq)]
pub struct CrossedStripsSpec {
    /// Cell edge, m.
    pub a0: f64,
    /// Lattice side, cells (square footprint).
    pub side: u32,
    /// Width of strip A (along y), cells.
    pub width_a: u32,
    /// Width of strip B (along x), cells.
    pub width_b: u32,
    /// Thickness of strip A, layers.
    pub thickness_a: u32,
    /// Thickness of strip B, layers.
    pub thickness_b: u32,
    /// Film thickness, layers.
    pub film: u32,
    /// Layers of surrounding dielectric under strip B before the grounded
    /// plane; `0` for no plane.
    pub below: u32,
    /// Relative permittivity of the film.
    pub eps_film: f64,
    /// Relative permittivity of the surrounding dielectric.
    pub eps_surround: f64,
    /// Potential of strip A, V.
    pub voltage: f64,
    /// What strip B is held at.
    pub second: SecondStrip,
    /// Edge radius, cells (inscribed staircase; 0 is sharp).
    pub radius: u32,
    /// Mesh refinement of [`super::field_map`]'s mesh.
    pub refine: u32,
}

impl CrossedStripsSpec {
    /// A sharp-edged spec at `refine = 1`. The radius and refinement are set
    /// with [`Self::with_radius`] and [`Self::with_refine`]; the argument
    /// `radius` here is the initial value.
    #[must_use]
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        a0: f64,
        side: u32,
        width_a: u32,
        width_b: u32,
        thickness_a: u32,
        thickness_b: u32,
        film: u32,
        below: u32,
        eps_film: f64,
        eps_surround: f64,
        voltage: f64,
        second: SecondStrip,
    ) -> Self {
        Self {
            a0,
            side,
            width_a,
            width_b,
            thickness_a,
            thickness_b,
            film,
            below,
            eps_film,
            eps_surround,
            voltage,
            second,
            radius: 0,
            refine: 1,
        }
    }

    /// Sets the edge radius, cells.
    #[must_use]
    pub const fn with_radius(mut self, radius: u32) -> Self {
        self.radius = radius;
        self
    }

    /// Sets the mesh refinement.
    #[must_use]
    pub const fn with_refine(mut self, refine: u32) -> Self {
        self.refine = refine;
        self
    }

    const fn layers(&self) -> u32 {
        self.thickness_a + self.film + self.thickness_b + self.below
    }
}

/// Why a crossed-strip map could not be built.
#[derive(Debug, Clone, PartialEq)]
pub enum CrossedStripsError {
    /// A size (side, width, thickness, film) is zero, or the cell edge is not
    /// positive.
    ZeroSize,
    /// A strip is wider than the lattice.
    StripWiderThanLattice,
    /// The radius needs a strip at least `radius` thick and wider than
    /// `2 radius`.
    RadiusTooLarge,
    /// A floating second strip with no grounded plane (`below == 0`).
    FloatingNeedsGround,
    /// The lattice or the map was refused.
    Map(MultiElectrodeError),
}

impl fmt::Display for CrossedStripsError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::ZeroSize => write!(f, "a size or the cell edge is zero"),
            Self::StripWiderThanLattice => write!(f, "a strip is wider than the lattice"),
            Self::RadiusTooLarge => {
                write!(
                    f,
                    "the radius needs thickness >= radius and width > 2 radius"
                )
            }
            Self::FloatingNeedsGround => {
                write!(
                    f,
                    "a floating second strip needs a grounded plane (below > 0)"
                )
            }
            Self::Map(e) => e.fmt(f),
        }
    }
}

impl std::error::Error for CrossedStripsError {}

impl From<MultiElectrodeError> for CrossedStripsError {
    fn from(e: MultiElectrodeError) -> Self {
        Self::Map(e)
    }
}

/// The solved crossed-strip map with its region classification.
///
/// Region queries index the **film lattice**: the `side x side x film` cells
/// of the film layers alone, in lattice order, which is also the lattice of
/// the breakdown run ([`Self::film_lattice`]). Breakdown is taken across the
/// film, between the two strips, so a run on the full lattice (which would
/// need a defect path through the strips) is not what is wanted.
#[derive(Debug, Clone)]
pub struct CrossedStripsMap {
    map: MultiElectrodeMap,
    film_lattice: Lattice,
    film_fields: Vec<f64>,
    regions: Vec<Region>,
    reference: f64,
}

impl CrossedStripsMap {
    /// The underlying N-conductor map (potentials, charges, all cell fields)
    /// on the full lattice.
    #[must_use]
    pub const fn map(&self) -> &MultiElectrodeMap {
        &self.map
    }

    /// The `side x side x film` lattice of the film cells.
    #[must_use]
    pub const fn film_lattice(&self) -> &Lattice {
        &self.film_lattice
    }

    /// The region of film cell `index` (film-lattice index).
    ///
    /// # Panics
    ///
    /// If `index` is not a cell of the film lattice.
    #[must_use]
    pub fn region(&self, index: u32) -> Region {
        self.regions[index as usize]
    }

    /// The parallel-plate field `|V_A - V_B| / t_film`, V/m.
    #[must_use]
    pub const fn reference_field(&self) -> f64 {
        self.reference
    }

    /// The cell-averaged `|E|` of each film cell, V/m, in film-lattice order
    /// (every film cell is dielectric, so every entry is `Some`): the map the
    /// integrator reads on [`Self::film_lattice`].
    #[must_use]
    pub fn film_fields(&self) -> Vec<Option<f64>> {
        self.film_fields.iter().copied().map(Some).collect()
    }

    /// The largest cell-averaged `|E|` in `region`, divided by the
    /// parallel-plate field. `None` if the region has no cell or the
    /// reference field is zero. Only meaningful at the cell size stated with
    /// it (module documentation).
    #[must_use]
    pub fn peak_ratio(&self, region: Region) -> Option<f64> {
        self.ratios(region)
            .fold(None, |m: Option<f64>, v| Some(m.map_or(v, |m| m.max(v))))
    }

    /// The smallest cell-averaged `|E|` in `region` over the reference.
    #[must_use]
    pub fn min_ratio(&self, region: Region) -> Option<f64> {
        self.ratios(region)
            .fold(None, |m: Option<f64>, v| Some(m.map_or(v, |m| m.min(v))))
    }

    fn ratios(&self, region: Region) -> impl Iterator<Item = f64> + '_ {
        let ok = self.reference > 0.0;
        self.regions
            .iter()
            .zip(&self.film_fields)
            .filter(move |(r, _)| ok && **r == region)
            .map(|(_, e)| e / self.reference)
    }

    /// The number of film cells in `region`.
    #[must_use]
    pub fn count(&self, region: Region) -> usize {
        self.regions.iter().filter(|r| **r == region).count()
    }

    /// `sum_{i in R} w_i / sum_i w_i` for each region in [`Region::ALL`]
    /// order, with `w_i = (E_i / e_ref)^exponent` over the film cells: the
    /// probability that the first of independent exponential clocks of rates
    /// proportional to `w_i` rings in `R` (a textbook minimum-of-exponentials
    /// result, as in `edge_validation`). Uses the map's own fields, never
    /// simulator output.
    #[must_use]
    pub fn fractions(&self, exponent: f64, e_ref: f64) -> [f64; 4] {
        let mut sums = [0.0_f64; 4];
        for (r, e) in self.regions.iter().zip(&self.film_fields) {
            sums[r.index()] += (e / e_ref).powf(exponent);
        }
        let all: f64 = sums.iter().sum();
        sums.map(|s| s / all)
    }
}

/// Whether the strip cell at offset `j` from the side face and `k` from the
/// film face is removed by the staircase of radius `r` (module documentation).
fn removed(j: u32, k: u32, r: u32) -> bool {
    if j >= r || k >= r {
        return false;
    }
    let (dj, dk) = (i64::from(r) - i64::from(j), i64::from(r) - i64::from(k));
    dj * dj + dk * dk > i64::from(r) * i64::from(r)
}

/// Offset of a strip of `width` cells centred on a lattice of `side` cells.
const fn start(side: u32, width: u32) -> u32 {
    (side - width) / 2
}

fn validate(s: &CrossedStripsSpec) -> Result<(), CrossedStripsError> {
    if !(s.a0.is_finite() && s.a0 > 0.0)
        || [
            s.side,
            s.width_a,
            s.width_b,
            s.thickness_a,
            s.thickness_b,
            s.film,
        ]
        .contains(&0)
    {
        return Err(CrossedStripsError::ZeroSize);
    }
    if s.width_a > s.side || s.width_b > s.side {
        return Err(CrossedStripsError::StripWiderThanLattice);
    }
    if s.radius > 0
        && (s.radius > s.thickness_a.min(s.thickness_b) || 2 * s.radius >= s.width_a.min(s.width_b))
    {
        return Err(CrossedStripsError::RadiusTooLarge);
    }
    if matches!(s.second, SecondStrip::Floating) && s.below == 0 {
        return Err(CrossedStripsError::FloatingNeedsGround);
    }
    Ok(())
}

/// Solves the crossed-strip case.
///
/// # Errors
///
/// [`CrossedStripsError`] for an invalid geometry or a refused map.
pub fn crossed_strips_map(
    spec: &CrossedStripsSpec,
) -> Result<CrossedStripsMap, CrossedStripsError> {
    validate(spec)?;
    let lattice = lattice_with(spec.a0, spec.side, spec.layers())
        .map_err(|_| CrossedStripsError::ZeroSize)?;
    let (ya, xb) = (
        start(spec.side, spec.width_a),
        start(spec.side, spec.width_b),
    );
    let (za, zf, zb) = (0, spec.thickness_a, spec.thickness_a + spec.film);
    let idx = |x, y, z| lattice.index(x, y, z).expect("inside the lattice");
    let (mut cells_a, mut cells_b) = (Vec::new(), Vec::new());
    let r = spec.radius;
    for y in 0..spec.side {
        for x in 0..spec.side {
            for z in 0..spec.thickness_a {
                if (ya..ya + spec.width_a).contains(&y) {
                    // Offsets from the side face and from the film face (the
                    // lowest layer of strip A).
                    let j = (y - ya).min(ya + spec.width_a - 1 - y);
                    let k = spec.thickness_a - 1 - z;
                    if !removed(j, k, r) {
                        cells_a.push(idx(x, y, za + z));
                    }
                }
            }
            for z in 0..spec.thickness_b {
                if (xb..xb + spec.width_b).contains(&x) {
                    let j = (x - xb).min(xb + spec.width_b - 1 - x);
                    if !removed(j, z, r) {
                        cells_b.push(idx(x, y, zb + z));
                    }
                }
            }
        }
    }
    let mut eps = vec![spec.eps_surround; spec.layers() as usize];
    for e in &mut eps[zf as usize..(zf + spec.film) as usize] {
        *e = spec.eps_film;
    }
    let a = Conductor::driven("strip A", spec.voltage).with_cells(cells_a);
    let b = match spec.second {
        SecondStrip::Driven { potential } => Conductor::driven("strip B", potential),
        SecondStrip::Floating => Conductor::floating("strip B", 0.0),
    }
    .with_cells(cells_b);
    let mut conductors = vec![a, b];
    if spec.below > 0 {
        conductors.push(Conductor::driven("ground", 0.0).with_plane(Plane::Bottom));
    }
    let map = multi_electrode_map(
        &MultiElectrodeSpec::new(lattice, eps, conductors).with_refine(spec.refine),
    )?;

    let film_lattice =
        lattice_with(spec.a0, spec.side, spec.film).map_err(|_| CrossedStripsError::ZeroSize)?;
    // The overlap is where both strips reach the film face. The staircase
    // removes `radius` cells of the face row at each side, so the footprint is
    // inset by `radius` (module documentation).
    let (xb, ya) = (xb + r, ya + r);
    let (wb, wa) = (spec.width_b - 2 * r, spec.width_a - 2 * r);
    let near = |v: u32, lo: u32, w: u32| v == lo || v == lo + w - 1;
    let (mut regions, mut film_fields) = (Vec::new(), Vec::new());
    for z in 0..spec.film {
        for y in 0..spec.side {
            for x in 0..spec.side {
                let inside = (xb..xb + wb).contains(&x) && (ya..ya + wa).contains(&y);
                regions.push(if !inside {
                    Region::Outside
                } else {
                    match (near(x, xb, wb), near(y, ya, wa)) {
                        (true, true) => Region::Corner,
                        (false, false) => Region::Interior,
                        _ => Region::Edge,
                    }
                });
                film_fields.push(
                    map.get(idx(x, y, zf + z))
                        .expect("a film cell is dielectric"),
                );
            }
        }
    }
    let potentials = map.potentials();
    let reference = (potentials[0] - potentials[1]).abs() / (f64::from(spec.film) * spec.a0);
    Ok(CrossedStripsMap {
        map,
        film_lattice,
        film_fields,
        regions,
        reference,
    })
}
