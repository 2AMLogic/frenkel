//! Image-force lowering of the tunnelling barrier, and the effective barrier
//! height against bias (design note `docs/design/m4-conduction.md`
//! section 2.2; issue #442).
//!
//! An electron in an insulator of thickness `s` between two electrodes is
//! attracted to the induced charges on both. Simmons' approximate form for
//! the image energy at distance `x` from one electrode is
//!
//! ```text
//! V_i(x) = −1.15 λ s² / (x (s − x)),      λ = e² ln 2 / (16 π ε s)
//! ```
//!
//! with `ε = ε_0 ε_opt`, the **optical** permittivity (the electron is fast
//! against the lattice).
//!
//! # Sources, and a discrepancy to read before using the prefactor
//!
//! - J. G. Simmons, J. Appl. Phys. 34, 1793 (1963), Eqs. 31-34, **\[read\]**:
//!   the form with the constant 1.15. The paper prints
//!   `λ = e² ln 2 / (8 π ε s)`, and so do Brewer et al., Appl. Phys. Lett. 85,
//!   4133 (2004), Eq. 3 (**\[read\]**).
//! - **This engine carries `16π`.** Simmons' Eq. 31 has the single-plane limit
//!   `−e²/(8π ε x)`, twice the classical image energy. The exact image
//!   energy of a charge between two grounded planes (the textbook method of
//!   images, \[re-derived\]) is
//!
//!   ```text
//!   V_exact(x) = −(e² / 16π ε) [ 1/x + 2 Σ_{n≥1} x² / (n s (n² s² − x²)) ]
//!   ```
//!
//!   It tends to `−e²/(16π ε x)` at the electrode and equals
//!   `−e² ln 2 / (4π ε s)` at `x = s/2`. With the `16π` form the 1.15 form is
//!   within 15 % of it for `0.1 s ≤ x ≤ 0.9 s` (tested in
//!   `tests/conduction_barrier.rs`). Against Brewer's Fig. 3 the printed `8π`
//!   form fits the fall of the barrier with bias better; `ε_opt` halved
//!   gives it (`docs/literature/image-force-barrier.md`).
//! - The constant `1.15` is Simmons' fit constant, as read (Eq. 33).
//!
//! # What is built
//!
//! - [`ImageForce`]: the model, off by default (a profile without it is
//!   unchanged).
//! - [`PotentialProfile::with_image_force`]: a copy of a profile with the
//!   image term added, as a piecewise-linear refinement, so that
//!   [`DirectTunnelling`](super::DirectTunnelling), trap-assisted tunnelling
//!   and any caller of the shared WKB integral use it unchanged. Piece nodes
//!   cluster towards both electrodes (Chebyshev spacing) and sit at every
//!   layer boundary.
//! - [`ImageForce::barrier_heights`]: the barrier maximum seen from each
//!   electrode, found on the exact lowered profile (stationary point of each
//!   layer by the crate's bisection, [`crate::numerics::roots`]).
//!
//! **Truncation at the electrodes.** `V_i` diverges at `x → 0` and `x → s`.
//! The lowered potential is not allowed below the Fermi level of the nearer
//! electrode (the electron is in the metal there), unless the unlowered
//! profile already is. In a refined profile the end nodes take the lowering
//! at the first interior node, so only a lowering that really exceeds the
//! barrier truncates it. This is a modelling choice of this crate, not taken
//! from the paper. It is what bounds a very thin layer whose lowering exceeds
//! the barrier: the barrier then collapses to the Fermi level, never below.
//!
//! The geometry is one insulator of the whole stack thickness `s = L` between
//! the two electrodes; a stack of several layers is given one optical
//! permittivity. Per-layer optical permittivity is not modelled.

use crate::conduction::{ConductionError, PotentialProfile, Segment};
use crate::constants;
use crate::numerics::roots::bisect_rel;

/// Simmons' constant in `V_i = −1.15 λ s² / (x (s − x))` (Eq. 33, `[read]`).
pub const SIMMONS_COEFFICIENT: f64 = 1.15;

/// The image-force model: the optical relative permittivity of the insulator.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ImageForce {
    optical_permittivity: f64,
}

/// The barrier maximum seen from each electrode, in J above that electrode's
/// Fermi level.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct BarrierHeights {
    /// From the electrode at `z = 0` (Fermi level `−qV` on the `U` scale).
    pub from_z0: f64,
    /// From the electrode at `z = L` (Fermi level `0`).
    pub from_zl: f64,
}

impl ImageForce {
    /// The model with the optical relative permittivity `ε_opt` (about 2 to 3
    /// for SiO2; not defaulted here).
    ///
    /// # Errors
    ///
    /// [`ConductionError::InvalidParameter`] unless `ε_opt` is finite and
    /// strictly positive.
    pub fn new(optical_permittivity: f64) -> Result<Self, ConductionError> {
        if !(optical_permittivity.is_finite() && optical_permittivity > 0.0) {
            return Err(ConductionError::InvalidParameter {
                name: "optical_permittivity",
                value: optical_permittivity,
            });
        }
        Ok(Self {
            optical_permittivity,
        })
    }

    /// The optical relative permittivity.
    #[must_use]
    pub const fn optical_permittivity(&self) -> f64 {
        self.optical_permittivity
    }

    /// `λ = e² ln 2 / (16 π ε_0 ε_opt s)` in J, for thickness `s` in m.
    #[must_use]
    pub fn lambda(&self, s: f64) -> f64 {
        let q = constants::ELEMENTARY_CHARGE.value();
        let eps = self.optical_permittivity * constants::VACUUM_PERMITTIVITY.value();
        q * q * std::f64::consts::LN_2 / (16.0 * std::f64::consts::PI * eps * s)
    }

    /// `V_i(x)` in J (non-positive) at distance `x` from one electrode, for
    /// thickness `s`. `−∞` at `x ≤ 0` or `x ≥ s`.
    #[must_use]
    pub fn lowering(&self, x: f64, s: f64) -> f64 {
        if !(x > 0.0 && x < s) {
            return f64::NEG_INFINITY;
        }
        -SIMMONS_COEFFICIENT * self.lambda(s) * s * s / (x * (s - x))
    }

    /// `U` on `seg` at `x` with the lowering added and truncated at the
    /// nearer electrode's Fermi level (module docs).
    ///
    /// `x_min` bounds how close to an electrode the lowering is evaluated
    /// (`0` for the exact, divergent form): a piece node at the electrode
    /// itself uses the lowering at `x_min`, so that truncation acts only
    /// where the lowering really exceeds the barrier, not on every end node.
    fn lowered(&self, seg: &Segment, x: f64, s: f64, ef0: f64, x_min: f64) -> f64 {
        let u = if x == seg.z_start {
            seg.u_start
        } else if x == seg.z_end {
            seg.u_end
        } else {
            seg.value(x)
        };
        let floor = if x <= 0.5 * s { ef0 } else { 0.0 };
        let xe = x.clamp(x_min, s - x_min);
        (u + self.lowering(xe, s)).max(u.min(floor))
    }

    /// The barrier maximum seen from each electrode of the **unlowered**
    /// `profile`, with this lowering applied.
    ///
    /// The maximum of `U + V_i` on a layer is at a layer end or at the zero of
    /// `dU/dz + dV_i/dz`, which is strictly decreasing in `x`, so a sign
    /// change brackets it and [`bisect_rel`] finds it. Without lowering the
    /// maximum is the largest layer-end value.
    ///
    /// # Panics
    ///
    /// Panics for a coaxial profile. Use [`Self::try_barrier_heights`] when
    /// the profile geometry is chosen at runtime.
    #[must_use]
    pub fn barrier_heights(&self, profile: &PotentialProfile) -> BarrierHeights {
        self.try_barrier_heights(profile)
            .expect("image-force barrier heights require a planar profile")
    }

    /// Computes the image-lowered barrier heights for a planar profile.
    ///
    /// # Errors
    ///
    /// [`ConductionError::PlanarOnlyOption`] for a coaxial profile.
    pub fn try_barrier_heights(
        &self,
        profile: &PotentialProfile,
    ) -> Result<BarrierHeights, ConductionError> {
        if profile.is_coaxial() {
            return Err(ConductionError::PlanarOnlyOption {
                option: "image-force barrier heights (ImageForce::barrier_heights)",
            });
        }
        let s = profile.thickness();
        let ef0 = -profile.bias_energy();
        let c = SIMMONS_COEFFICIENT * self.lambda(s) * s * s;
        let mut max_u = f64::NEG_INFINITY;
        for seg in profile.segments() {
            let mut best = self
                .lowered(seg, seg.z_start, s, ef0, 0.0)
                .max(self.lowered(seg, seg.z_end, s, ef0, 0.0));
            let (a, b) = (seg.z_start.max(s * 1e-12), seg.z_end.min(s * (1.0 - 1e-12)));
            let m = seg.slope();
            let d = |x: f64| m + c * (s - 2.0 * x) / (x * (s - x)).powi(2);
            if a < b && d(a) > 0.0 && d(b) < 0.0 {
                if let Ok(x) = bisect_rel(d, a, b, s * 1e-15, 1e-14, 300) {
                    best = best.max(self.lowered(seg, x, s, ef0, 0.0));
                }
            }
            max_u = max_u.max(best);
        }
        Ok(BarrierHeights {
            from_z0: max_u - ef0,
            from_zl: max_u,
        })
    }
}

impl PotentialProfile {
    /// The barrier maximum seen from each electrode with no image-force
    /// lowering: the largest layer-end `U` above each Fermi level.
    #[must_use]
    pub fn barrier_heights(&self) -> BarrierHeights {
        let max_u = self
            .segments
            .iter()
            .flat_map(|s| [s.u_start, s.u_end])
            .fold(f64::NEG_INFINITY, f64::max);
        BarrierHeights {
            from_z0: max_u + self.bias_energy,
            from_zl: max_u,
        }
    }

    /// A copy of the profile with the image-force lowering added, as
    /// `pieces` piecewise-linear intervals over the whole stack (plus a node
    /// at every layer boundary). Each piece keeps the `layer` and the mass
    /// of the layer it lies in, and [`Self::applied_voltage`] is unchanged.
    /// See the module docs for the form, its source and the truncation.
    ///
    /// Piece nodes are at `s (1 − cos(π k / pieces)) / 2`, dense near both
    /// electrodes where `V_i` varies fastest; the interpolation error falls
    /// as `pieces` grows (tested). Each piece adds a panel edge to the
    /// direct-tunnelling energy integral, so cost grows with `pieces`.
    ///
    /// # Errors
    ///
    /// [`ConductionError::InvalidParameter`] for `pieces < 2`,
    /// [`ConductionError::PlanarOnlyOption`] for a coaxial profile (the
    /// image potential is the planar two-electrode form; issue #753), and
    /// [`ConductionError::NonFiniteProfile`] if a value is not finite.
    pub fn with_image_force(
        &self,
        model: &ImageForce,
        pieces: usize,
    ) -> Result<Self, ConductionError> {
        if pieces < 2 {
            return Err(ConductionError::InvalidParameter {
                name: "pieces",
                value: pieces as f64,
            });
        }
        if self.is_coaxial() {
            return Err(ConductionError::PlanarOnlyOption {
                option: "image-force lowering (PotentialProfile::with_image_force)",
            });
        }
        let s = self.thickness();
        let ef0 = -self.bias_energy;
        let x_min = 0.5 * s * (1.0 - (std::f64::consts::PI / pieces as f64).cos());
        let mut boundaries = vec![0.0];
        let mut segments = Vec::new();
        for seg in &self.segments {
            let mut cuts = vec![seg.z_start];
            for k in 1..pieces {
                let x = 0.5 * s * (1.0 - (std::f64::consts::PI * k as f64 / pieces as f64).cos());
                let last = *cuts.last().unwrap_or(&seg.z_start);
                // Drop nodes within 1e-9 s of a layer end or of each other.
                if x > last + 1e-9 * s && x < seg.z_end - 1e-9 * s {
                    cuts.push(x);
                }
            }
            cuts.push(seg.z_end);
            for w in cuts.windows(2) {
                segments.push(Segment {
                    layer: seg.layer,
                    z_start: w[0],
                    z_end: w[1],
                    u_start: model.lowered(seg, w[0], s, ef0, x_min),
                    u_end: model.lowered(seg, w[1], s, ef0, x_min),
                    effective_mass: seg.effective_mass,
                });
                boundaries.push(w[1]);
            }
        }
        if !segments
            .iter()
            .all(|g| g.u_start.is_finite() && g.u_end.is_finite())
        {
            return Err(ConductionError::NonFiniteProfile);
        }
        Ok(Self {
            boundaries,
            segments,
            bias_energy: self.bias_energy,
            built_in_rise: self.built_in_rise,
            radial: None,
        })
    }
}
