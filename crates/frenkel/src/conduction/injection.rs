//! Which electrode injects: the cathode seen from a [`PotentialProfile`].
//!
//! Crate-private. The mechanism formulas of `docs/design/m4-conduction.md`
//! section 2 are written from the injecting electrode (the cathode), with the
//! cathode at the origin. The [`PotentialProfile`] coordinate is the
//! [`crate::fields`] one: `z = 0` is the electrode at the applied potential
//! `V` and `z = L` is grounded, and `U = 0` is the Fermi level of the
//! electrode at `z = L`. So the cathode is:
//!
//! - `V > 0`: the electrode at `z = L`, Fermi level `U = 0`; the anode is at
//!   `z = 0` with Fermi level `U = -qV`. Electrons move towards decreasing
//!   `z`, and the cathode-origin distance is `s = L - z`.
//! - `V < 0`: the electrode at `z = 0`, Fermi level `U = -qV = q|V|`; the
//!   anode is at `z = L` with Fermi level `U = 0`. Electrons move towards
//!   increasing `z`, and `s = z`.
//! - `V = 0`: no cathode. Every mechanism returns exactly `0.0` before
//!   asking for one.
//!
//! In a coaxial cylindrical stack (issue #753) `z = 0` is the inner electrode
//! at `V` and `z = L` the grounded outer one, and the rule reads the same:
//! for `V > 0` the outer electrode injects and electrons travel inwards,
//! for `V < 0` the inner one injects. The two electrodes are at different
//! radii, so a symmetric stack is no longer its own mirror image.
//!
//! This is the map stated in the `conduction` module docs ("Coordinate and
//! sign convention") and in the design note `docs/design/m4-conduction.md`
//! section 1 ("Two coordinates"). The helper is shared by the M4
//! mechanisms.

use crate::conduction::PotentialProfile;

/// The injecting electrode of a biased profile, on the profile's `U` scale.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Cathode {
    /// True when the cathode is the electrode at `z = L` (`V > 0`), false when
    /// it is the electrode at `z = 0` (`V < 0`).
    pub at_far_end: bool,
    /// The cathode Fermi level on the profile's `U` scale, in J: `0` for
    /// `V > 0`, `q|V|` for `V < 0`.
    pub fermi_level: f64,
    /// `q|V|`, the drop of the anode Fermi level below the cathode's, in J.
    pub bias_energy: f64,
    /// The barrier height at the injecting interface, `φ_B = U(cathode
    /// interface) - E_F,cathode`, in J, with `U` taken on the barrier side.
    pub barrier: f64,
    /// `U - E_F,cathode` at the anode interface (barrier side), in J.
    pub anode_side_barrier: f64,
}

impl Cathode {
    /// The cathode of `profile`, or `None` when the applied voltage is zero.
    ///
    /// The sign of `V` is that of the potential-energy rise from `z = 0` to
    /// `z = L` caused by the applied voltage, which is `qV`
    /// ([`PotentialProfile::bias_energy`]). The built-in field of unequal
    /// electrodes is not part of it, so `V = 0` has no cathode.
    pub(crate) fn of(profile: &PotentialProfile) -> Option<Self> {
        let voltage = profile.applied_voltage();
        if voltage == 0.0 {
            return None;
        }
        // V > 0: cathode at z = L, Fermi level 0. V < 0: cathode at z = 0,
        // Fermi level -qV = q|V| = -rise.
        Some(Self::at_side(profile, voltage > 0.0))
    }

    /// The electrode at `z = L` (`at_far_end`) or `z = 0` taken as the source
    /// of the carriers, whatever the sign of the profile's applied voltage.
    ///
    /// For the side [`Self::of`] picks this is that value exactly. For the
    /// other side `bias_energy` is the Fermi level of the source minus that of
    /// the destination on the profile's `U` scale, which is not positive: it
    /// is for a caller that fixes the source from the contacts' chemical
    /// potentials and corrects the separation by shifts (issue #520).
    pub(crate) fn at_side(profile: &PotentialProfile, at_far_end: bool) -> Self {
        let segs = profile.segments();
        let rise = profile.bias_energy();
        let first = segs[0];
        let last = segs[segs.len() - 1];
        if at_far_end {
            Self {
                at_far_end: true,
                fermi_level: 0.0,
                bias_energy: rise,
                barrier: last.u_end,
                anode_side_barrier: first.u_start,
            }
        } else {
            let ef = -rise;
            Self {
                at_far_end: false,
                fermi_level: ef,
                bias_energy: ef,
                barrier: first.u_start - ef,
                anode_side_barrier: last.u_end - ef,
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::conduction::ConductionLayer;
    use crate::constants::ELEMENTARY_CHARGE;
    use crate::fields::{solve_stack_uncharged, Layer};
    use crate::parameter::Source;
    use crate::testing::rel_err;

    const Q: f64 = ELEMENTARY_CHARGE.value();

    // Illustrative (assumed) values, not material data.
    fn profile(offsets: &[(f64, f64)], v: f64) -> PotentialProfile {
        let layers: Vec<ConductionLayer> = offsets
            .iter()
            .map(|&(t, phi)| {
                ConductionLayer::from_ev(
                    Layer::new(t, 4.0),
                    phi,
                    Source::Assumed,
                    0.5,
                    Source::Assumed,
                )
                .unwrap()
            })
            .collect();
        let geo: Vec<Layer> = layers.iter().map(ConductionLayer::layer).collect();
        let sol = solve_stack_uncharged(&geo, v).unwrap();
        PotentialProfile::new(&layers, &sol).unwrap()
    }

    #[test]
    fn zero_bias_has_no_cathode() {
        assert_eq!(Cathode::of(&profile(&[(3e-9, 3.0)], 0.0)), None);
    }

    #[test]
    fn positive_bias_injects_from_z_equal_l() {
        // Layer 0 (z = 0 side) has 1 eV, layer 1 (z = L side) 2 eV.
        let c = Cathode::of(&profile(&[(2e-9, 1.0), (2e-9, 2.0)], 1.5)).unwrap();
        assert!(c.at_far_end);
        assert_eq!(c.fermi_level, 0.0);
        assert!(rel_err(c.bias_energy, 1.5 * Q) <= 1e-12);
        assert!(rel_err(c.barrier, 2.0 * Q) <= 1e-12);
    }

    #[test]
    fn negative_bias_injects_from_z_equal_zero() {
        let c = Cathode::of(&profile(&[(2e-9, 1.0), (2e-9, 2.0)], -1.5)).unwrap();
        assert!(!c.at_far_end);
        assert!(rel_err(c.fermi_level, 1.5 * Q) <= 1e-12);
        assert!(rel_err(c.bias_energy, 1.5 * Q) <= 1e-12);
        assert!(rel_err(c.barrier, 1.0 * Q) <= 1e-12);
    }

    #[test]
    fn single_layer_anode_side_drops_by_the_bias() {
        for v in [2.0, -2.0] {
            let c = Cathode::of(&profile(&[(4e-9, 3.0)], v)).unwrap();
            assert!(rel_err(c.barrier, 3.0 * Q) <= 1e-12);
            assert!(rel_err(c.anode_side_barrier, 1.0 * Q) <= 1e-12);
        }
    }
}
