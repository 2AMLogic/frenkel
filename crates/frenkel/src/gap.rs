//! Breakdown across a gap between conductors (M8, gap geometries).
//!
//! Design and derivation: `docs/design/m8-gaps.md`. Two geometries share one
//! model:
//!
//! - a **lateral gap** between neighbouring lines: spacing `s`, length `L`
//!   along the lines and line thickness `h`. The field is taken uniform,
//!   `E = V / s`, between the parallel edges (the first model; the 3-D map
//!   is separate work);
//! - a **vertical gap** between levels: spacing `s` (the dielectric between
//!   them), overlap area `A` and relative permittivity. The field is the 1-D
//!   solution of [`crate::fields::solve_stack_uncharged`].
//!
//! The facing area (`L h` or `A`) is divided into `n` identical square
//! **tiles**, each a [`Lattice`] of `tile x tile` columns whose thickness is
//! the local spacing. The gap breaks down when its first tile does:
//!
//! ```text
//! t_BD = min_k t_BD,k        S_gap(t) = prod_k S_k(t)
//! ```
//!
//! (independent tiles, the weakest-link argument of
//! `docs/weibull-statistics.md` section 5 and `docs/design/m8-stacks.md`
//! section 3, **\[textbook\]**). Area scaling therefore becomes length
//! scaling: at fixed spacing and thickness `n` is proportional to `L`.
//!
//! # Spacing variation
//!
//! Line-edge roughness enters as a distribution of the spacing of each tile.
//! Sample `j` draws, for tile `k`, the spacing from a Gaussian of mean `s` and
//! standard deviation `sigma` (the roughness amplitude), rounded to a whole
//! number of cells and clamped to at least one cell (and at most six
//! deviations above the mean). The form is `assumed`: no read paper fixes it
//! (`docs/data-provenance.md`). Tiles draw independently, so the correlation
//! length of the roughness is one tile; a longer correlation is not
//! modelled. A spread above the mean spacing is refused.
//!
//! # Streams
//!
//! Tile `k` runs the integrator under [`crate::stack::layer_seed`]`(seed, k)`
//! and draws its spacing from `rng::stream(seed ^ mix64(u64::MAX), sample,
//! k)`. The two cannot coincide: `mix64` is a bijection and `k < 2^32`, so
//! `mix64(k) != mix64(u64::MAX)`.

use std::fmt;

use crate::fields::{self, FieldError, Layer};
use crate::integrator::{
    self, ConstantStress, ConstantUntil, IntegratorError, Problem, SampleResult,
};
use crate::kinetics::{Drive, GenerationRate};
use crate::lattice::{Lattice, LatticeError, NeighbourRule, INTEGER_TOLERANCE};
use crate::parameter::{Parameter, Source};
use crate::rng::{mix64, run_samples, stream, uniform, TooManySamples};
use crate::stack::layer_seed;

/// Spacings above the mean are drawn up to this many standard deviations.
pub const MAX_SIGMAS: f64 = 6.0;

/// Which geometry a [`Gap`] is.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum GapKind {
    /// Between neighbouring lines, uniform lateral field `V / s`.
    Lateral,
    /// Between levels, 1-D field of the dielectric.
    Vertical,
}

/// Why a gap could not be set up.
#[derive(Debug, Clone, PartialEq)]
pub enum GapError {
    /// A length, area, spread or permittivity is not finite and positive
    /// (the spread may be zero).
    Invalid(&'static str),
    /// The mean spacing or the tile is not a whole number of cells.
    Lattice(LatticeError),
    /// The facing area is less than one tile.
    BelowOneTile(f64),
    /// The facing area is not a whole number of tiles.
    NotWholeTiles(f64),
    /// The spread is larger than the mean spacing.
    SpreadAboveMean {
        /// Mean spacing, m.
        spacing: f64,
        /// Standard deviation, m.
        spread: f64,
    },
    /// The field solve refused a spacing.
    Field(FieldError),
    /// A tile's problem could not be set up (spacing class in cells).
    Integrator {
        /// Spacing class, cells.
        cells: u32,
        /// The integrator's reason.
        error: IntegratorError,
    },
    /// The sample indices go past `u32::MAX`.
    TooManySamples(TooManySamples),
}

impl fmt::Display for GapError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Invalid(what) => write!(f, "{what}"),
            Self::Lattice(e) => write!(f, "{e}"),
            Self::BelowOneTile(r) => write!(f, "facing area is {r} tiles, fewer than one"),
            Self::NotWholeTiles(r) => write!(f, "facing area is {r} tiles, not a whole number"),
            Self::SpreadAboveMean { spacing, spread } => {
                write!(f, "spacing spread {spread} m exceeds the mean {spacing} m")
            }
            Self::Field(e) => write!(f, "field solve refused the gap: {e:?}"),
            Self::Integrator { cells, error } => {
                write!(f, "spacing of {cells} cells: {error:?}")
            }
            Self::TooManySamples(e) => write!(f, "{e}"),
        }
    }
}

impl std::error::Error for GapError {}

fn positive(v: f64, what: &'static str) -> Result<f64, GapError> {
    if v.is_finite() && v > 0.0 {
        Ok(v)
    } else {
        Err(GapError::Invalid(what))
    }
}

/// The geometry of a gap, all lengths in m.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct GapGeometry {
    kind: GapKind,
    a0: f64,
    spacing: f64,
    spread: f64,
    tile_cells: u32,
    tiles: u32,
    eps_r: f64,
}

impl GapGeometry {
    /// A lateral gap: cell edge `a0`, mean `spacing`, `length` along the
    /// lines, line `thickness`, a tile of `tile_cells x tile_cells` columns
    /// and Gaussian spacing `spread` (standard deviation, 0 for uniform).
    ///
    /// # Errors
    ///
    /// [`GapError`] for non-positive inputs, a spacing or tile that is not a
    /// whole number of cells, a facing area `length * thickness` that is not
    /// a whole number of tiles, or a spread above the spacing.
    pub fn lateral(
        a0: f64,
        spacing: f64,
        length: f64,
        thickness: f64,
        tile_cells: u32,
        spread: f64,
    ) -> Result<Self, GapError> {
        let area = positive(length, "length")? * positive(thickness, "thickness")?;
        Self::build(GapKind::Lateral, a0, spacing, area, 1.0, tile_cells, spread)
    }

    /// A vertical gap: cell edge `a0`, mean `spacing` of a dielectric of
    /// relative permittivity `eps_r`, overlap `area`, a tile of `tile_cells x
    /// tile_cells` columns and Gaussian spacing `spread`.
    ///
    /// # Errors
    ///
    /// As [`GapGeometry::lateral`].
    pub fn vertical(
        a0: f64,
        spacing: f64,
        area: f64,
        eps_r: f64,
        tile_cells: u32,
        spread: f64,
    ) -> Result<Self, GapError> {
        Self::build(
            GapKind::Vertical,
            a0,
            spacing,
            positive(area, "overlap area")?,
            positive(eps_r, "relative permittivity")?,
            tile_cells,
            spread,
        )
    }

    fn build(
        kind: GapKind,
        a0: f64,
        spacing: f64,
        area: f64,
        eps_r: f64,
        tile_cells: u32,
        spread: f64,
    ) -> Result<Self, GapError> {
        positive(a0, "cell size")?;
        positive(spacing, "spacing")?;
        if !(spread.is_finite() && spread >= 0.0) {
            return Err(GapError::Invalid("spread must be finite and not negative"));
        }
        if spread > spacing {
            return Err(GapError::SpreadAboveMean { spacing, spread });
        }
        let side = f64::from(tile_cells) * a0;
        // Validates the mean spacing and the tile (whole cells, at least one).
        mean_lattice(a0, side, spacing).map_err(GapError::Lattice)?;
        let ratio = area / (side * side);
        let rounded = ratio.round();
        if !ratio.is_finite() || ratio < 1.0 - INTEGER_TOLERANCE {
            return Err(GapError::BelowOneTile(ratio));
        }
        if (ratio - rounded).abs() > INTEGER_TOLERANCE * rounded || rounded > f64::from(u32::MAX) {
            return Err(GapError::NotWholeTiles(ratio));
        }
        // In range and integral by the checks above.
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        let tiles = rounded as u32;
        Ok(Self {
            kind,
            a0,
            spacing,
            spread,
            tile_cells,
            tiles,
            eps_r,
        })
    }

    /// The geometry kind.
    #[must_use]
    pub const fn kind(&self) -> GapKind {
        self.kind
    }

    /// Number of tiles `n` (proportional to the length of a lateral gap).
    #[must_use]
    pub const fn tiles(&self) -> u32 {
        self.tiles
    }

    /// Mean spacing in cells.
    #[must_use]
    pub fn mean_cells(&self) -> u32 {
        cells_of(self.spacing / self.a0)
    }

    /// Largest spacing class drawn, in cells.
    #[must_use]
    pub fn max_cells(&self) -> u32 {
        if self.spread == 0.0 {
            self.mean_cells()
        } else {
            cells_of(((self.spacing + MAX_SIGMAS * self.spread) / self.a0).ceil())
        }
    }

    /// The spacing in cells drawn from the standard normal `z`: Gaussian of
    /// the stated mean and spread, rounded to whole cells and clamped to
    /// `1 ..= max_cells`.
    #[must_use]
    pub fn cells_for(&self, z: f64) -> u32 {
        let x = (self.spread.mul_add(z, self.spacing) / self.a0).round();
        cells_of(x.clamp(1.0, f64::from(self.max_cells())))
    }
}

/// `x` (a non-negative whole number below 2^32) as `u32`.
fn cells_of(x: f64) -> u32 {
    // Callers pass a clamped whole number.
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    {
        x.clamp(0.0, f64::from(u32::MAX)) as u32
    }
}

fn assumed(v: f64, unit: &'static str) -> Parameter {
    Parameter::new(v, unit, Source::Assumed, None)
}

/// The tile lattice for `thickness` (m) of spacing.
fn mean_lattice(a0: f64, side: f64, thickness: f64) -> Result<Lattice, LatticeError> {
    Lattice::from_parameters(
        assumed(a0, "m"),
        assumed(side * side, "m^2"),
        assumed(thickness, "m"),
    )
}

/// A gap at a constant voltage and temperature.
pub struct Gap<'a> {
    geometry: GapGeometry,
    rule: NeighbourRule,
    law: &'a dyn GenerationRate,
    /// Per spacing class `1 ..= max_cells` (index `cells - 1`): lattice,
    /// field and stress.
    classes: Vec<(Lattice, f64, ConstantUntil)>,
}

impl<'a> Gap<'a> {
    /// Fixes the field of every spacing class: `V / s` for a lateral gap, the
    /// 1-D solution for a vertical one; temperature `temperature`, ending at
    /// `end_time` (`f64::INFINITY` for no end).
    ///
    /// # Errors
    ///
    /// [`GapError::Lattice`] or [`GapError::Field`].
    pub fn new(
        geometry: GapGeometry,
        rule: NeighbourRule,
        law: &'a dyn GenerationRate,
        voltage: f64,
        temperature: f64,
        end_time: f64,
    ) -> Result<Self, GapError> {
        let side = f64::from(geometry.tile_cells) * geometry.a0;
        let mut classes = Vec::new();
        for cells in 1..=geometry.max_cells() {
            let s = f64::from(cells) * geometry.a0;
            let lattice = mean_lattice(geometry.a0, side, s).map_err(GapError::Lattice)?;
            let field = match geometry.kind {
                GapKind::Lateral => voltage / s,
                GapKind::Vertical => {
                    fields::solve_stack_uncharged(&[Layer::new(s, geometry.eps_r)], voltage)
                        .map_err(GapError::Field)?
                        .field[0]
                }
            };
            let stress = ConstantStress(
                Drive::new(temperature)
                    .with_field(field)
                    .with_voltage(field * s),
            )
            .until(end_time);
            classes.push((lattice, field, stress));
        }
        Ok(Self {
            geometry,
            rule,
            law,
            classes,
        })
    }

    /// The geometry.
    #[must_use]
    pub const fn geometry(&self) -> &GapGeometry {
        &self.geometry
    }

    /// The uniform field (V/m) of a tile of `cells` cells of spacing, or
    /// `None` outside `1 ..= max_cells`.
    #[must_use]
    pub fn field_of(&self, cells: u32) -> Option<f64> {
        let i = usize::try_from(cells.checked_sub(1)?).ok()?;
        self.classes.get(i).map(|c| c.1)
    }

    /// One integrator [`Problem`] per spacing class, borrowing the gap.
    ///
    /// # Errors
    ///
    /// [`GapError::Integrator`] naming the spacing.
    pub fn problems(&self) -> Result<Vec<Problem<'_>>, GapError> {
        self.classes
            .iter()
            .zip(1u32..)
            .map(|((lattice, _, stress), cells)| {
                Problem::new(*lattice, self.rule, self.law, stress)
                    .map_err(|error| GapError::Integrator { cells, error })
            })
            .collect()
    }
}

/// The outcome of one gap sample.
#[derive(Debug, Clone, PartialEq)]
pub struct GapSample {
    /// The sample index.
    pub sample: u32,
    /// `min_k t_BD,k` (s), or `None` if no tile broke down before the end of
    /// the stress.
    pub t_bd: Option<f64>,
    /// The tile that broke down first (the lowest index on a tie).
    pub tile: Option<usize>,
    /// Each tile's spacing in cells.
    pub spacing_cells: Vec<u32>,
    /// Each tile's `t_BD`.
    pub tile_t_bd: Vec<Option<f64>>,
}

/// Seed of the spacing draws of the run `seed`.
const fn spacing_seed(seed: u64) -> u64 {
    seed ^ mix64(u64::MAX)
}

/// A standard normal draw for tile `tile` of sample `sample`: Box-Muller from
/// two uniforms of its own stream \[textbook\].
fn normal(seed: u64, sample: u32, tile: u32) -> f64 {
    let mut rng = stream(spacing_seed(seed), sample, tile);
    let u1 = 1.0 - uniform(&mut rng); // in (0, 1]
    let u2 = uniform(&mut rng);
    (-2.0 * u1.ln()).sqrt() * (std::f64::consts::TAU * u2).cos()
}

/// Runs sample `sample` of the run `seed` on prepared `problems`
/// ([`Gap::problems`]).
#[must_use]
pub fn run_sample(
    geometry: &GapGeometry,
    problems: &[Problem<'_>],
    seed: u64,
    sample: u32,
) -> GapSample {
    let n = geometry.tiles;
    let mut spacing_cells = Vec::with_capacity(n as usize);
    let mut results: Vec<SampleResult> = Vec::with_capacity(n as usize);
    for k in 0..n {
        let cells = if geometry.spread == 0.0 {
            geometry.mean_cells()
        } else {
            geometry.cells_for(normal(seed, sample, k))
        };
        spacing_cells.push(cells);
        let p = &problems[(cells - 1) as usize];
        results.push(integrator::run_sample(
            p,
            layer_seed(seed, k as usize),
            sample,
        ));
    }
    let mut best: Option<(usize, f64)> = None;
    for (i, r) in results.iter().enumerate() {
        if let Some(t) = r.t_bd {
            if best.is_none_or(|(_, b)| t < b) {
                best = Some((i, t));
            }
        }
    }
    GapSample {
        sample,
        t_bd: best.map(|(_, t)| t),
        tile: best.map(|(i, _)| i),
        spacing_cells,
        tile_t_bd: results.iter().map(|r| r.t_bd).collect(),
    }
}

/// Runs samples `first .. first + count` in parallel; results are in sample
/// order and bit-identical on any thread count (each sample is processed in
/// one thread).
///
/// # Errors
///
/// [`GapError::Integrator`] or [`GapError::TooManySamples`].
pub fn run(gap: &Gap<'_>, seed: u64, first: u32, count: u64) -> Result<Vec<GapSample>, GapError> {
    let problems = gap.problems()?;
    run_samples(first, count, |s| {
        run_sample(&gap.geometry, &problems, seed, s)
    })
    .map_err(GapError::TooManySamples)
}

#[cfg(test)]
mod tests {
    use super::*;

    const A0: f64 = 1.0e-9;

    #[test]
    fn tiles_scale_with_length() {
        let g = |len| GapGeometry::lateral(A0, 3e-9, len, 4e-9, 4, 0.0).unwrap();
        assert_eq!(g(4e-9).tiles(), 1);
        assert_eq!(g(8e-9).tiles(), 2);
        assert_eq!(g(40e-9).tiles(), 10);
    }

    #[test]
    fn invalid_geometry_is_refused() {
        let lat = |s, l, h, tile, sd| GapGeometry::lateral(A0, s, l, h, tile, sd);
        assert!(matches!(
            lat(0.0, 4e-9, 4e-9, 4, 0.0),
            Err(GapError::Invalid(_))
        ));
        assert!(matches!(
            lat(3e-9, -4e-9, 4e-9, 4, 0.0),
            Err(GapError::Invalid(_))
        ));
        // Spacing below one cell.
        assert!(matches!(
            lat(0.4e-9, 4e-9, 4e-9, 4, 0.0),
            Err(GapError::Lattice(LatticeError::BelowOneCell { .. }))
        ));
        // Spacing not a whole number of cells.
        assert!(matches!(
            lat(2.5e-9, 4e-9, 4e-9, 4, 0.0),
            Err(GapError::Lattice(LatticeError::NotInteger { .. }))
        ));
        // Less than one tile, and a fraction of a tile.
        assert!(matches!(
            lat(3e-9, 2e-9, 4e-9, 4, 0.0),
            Err(GapError::BelowOneTile(_))
        ));
        assert!(matches!(
            lat(3e-9, 6e-9, 4e-9, 4, 0.0),
            Err(GapError::NotWholeTiles(_))
        ));
        // Spread larger than the mean.
        assert!(matches!(
            lat(3e-9, 4e-9, 4e-9, 4, 4e-9),
            Err(GapError::SpreadAboveMean { .. })
        ));
        assert!(matches!(
            lat(3e-9, 4e-9, 4e-9, 4, -1.0),
            Err(GapError::Invalid(_))
        ));
        assert!(matches!(
            GapGeometry::vertical(A0, 3e-9, 16e-18, 0.0, 4, 0.0),
            Err(GapError::Invalid(_))
        ));
    }

    #[test]
    fn spacing_class_follows_the_normal_and_is_clamped() {
        let g = GapGeometry::lateral(A0, 4e-9, 4e-9, 4e-9, 4, 1e-9).unwrap();
        assert_eq!(g.cells_for(0.0), 4);
        assert_eq!(g.cells_for(1.0), 5);
        assert_eq!(g.cells_for(-1.0), 3);
        assert_eq!(g.cells_for(-50.0), 1);
        assert_eq!(g.cells_for(50.0), g.max_cells());
        assert_eq!(g.max_cells(), 10);
    }

    #[test]
    fn zero_spread_has_one_class() {
        let g = GapGeometry::lateral(A0, 3e-9, 4e-9, 4e-9, 4, 0.0).unwrap();
        assert_eq!(g.max_cells(), 3);
        assert_eq!(g.cells_for(7.0), 3);
    }

    #[test]
    fn box_muller_has_unit_moments() {
        let n = 20000u32;
        let z: Vec<f64> = (0..n).map(|s| normal(1, s, 0)).collect();
        let mean = z.iter().sum::<f64>() / f64::from(n);
        let var = z.iter().map(|x| (x - mean).powi(2)).sum::<f64>() / f64::from(n);
        assert!(mean.abs() < 0.03, "mean {mean}");
        assert!((var - 1.0).abs() < 0.05, "var {var}");
    }
}
