//! Carrier injection, energy-loss relaxation, the hole tunnelling channel
//! and the mechanism-window report of [`StackIv`]: what the conduction solve
//! delivers to a generation law besides the operating point of
//! [`super::IvPoint`].
//!
//! - [`Injection`] and [`GroupInjection`] are the per-layer and per-user-layer
//!   reports of [`StackIv::injection`] and [`StackIv::injection_by_group`]:
//!   the carrier flux at the cathode, the energy delivered at each layer's
//!   anode-side interface and the layer fields, with the holes' flux and
//!   energies. [`EnergyLoss`] is the optional model that relaxes the
//!   ballistic energy ([`StackIv::with_energy_loss`]).
//! - [`StackIv::hole_current_density`] is the hole channel
//!   ([`StackIv::with_holes`]); `hole_problem` and `hole_solution` build and
//!   solve it once per voltage for both of its readers.
//! - [`StackIv::mechanism_windows`] reports the energy window of each
//!   mechanism for the defect-free column. It shares its profile and contacts
//!   with the solve, and the mirror-symmetry and group-partition helpers
//!   with [`StackIv::injection_by_group`].
//!
//! The models, their sources and their conventions are documented on the
//! items and in the parent module; this module adds no equation of its own.
//!
//! This is a slice of the module-directory split of `stack.rs` (issue #636).
//! The items moved here verbatim, [`Injection`], [`GroupInjection`] and
//! [`EnergyLoss`], are re-exported from [`super`], so every public path is
//! unchanged, and the methods are inherent methods of [`StackIv`] as before.
//! As a child of [`super`], the module reads the private fields and helpers
//! of [`StackIv`] directly; no visibility is widened.

use crate::conduction::injection::Cathode;
use crate::conduction::{
    ConductionError, DirectTunnelling, DtWindow, ElectrodeOffsets, PotentialProfile,
};
use crate::constants::ELEMENTARY_CHARGE;
use crate::fields::{solve_coaxial_stack_uncharged, CoaxialStackSolution};
use crate::parameter::{unit, Parameter};

use super::{Geometry, SemiconductorSide, StackError, StackIv, StackState};

/// What a polarity-dependent generation law reads from the conduction solve,
/// at one stack voltage (issue #444; design note `docs/design/m2-kinetics.md`,
/// section 6).
///
/// Ballistic transport is assumed, as in the source of the law (Suñé and Wu
/// 2004, p. 087601-2): a carrier injected at the cathode Fermi level `E_F,c`
/// keeps its total energy, so its kinetic energy above the conduction-band
/// edge `U(z)` is `E_F,c − U(z)`.
///
/// - `flux` is the injected carrier flux at the cathode, `|I_columns| / (q A)`
///   in 1/(m² s), with `A` the lateral area of the lattice and `I_columns`
///   the current of the intact columns ([`super::IvPoint::i_columns`]); the cathode
///   is the electrode at lower potential ([`crate::conduction`], "Coordinate
///   and sign convention"). The spot and `G_P` are not injected flux.
/// - `layer_energy[k]` is the energy, in J, delivered at the anode-side
///   interface of layer `k` (layer 0 is at the `z = 0` electrode, as for
///   [`super::cell_column_defect`]): `q|V_c|` for the layer that touches the anode
///   (the `E_max` of the source), and for an internal interface the energy
///   above the band edge of the layer the carriers enter, `E_F,c − U`,
///   floored at 0 (a carrier below that band edge delivers nothing). The use
///   of an internal interface for the layer behind it is an extension of the
///   source's single-oxide picture and is `unverified`.
///
///   With an [`EnergyLoss`] set on the stack ([`StackIv::with_energy_loss`])
///   `layer_energy` is the loss-corrected energy; without one it equals
///   `ballistic_energy` bit for bit.
/// - `ballistic_energy[k]` is the same quantity under the ballistic
///   assumption alone, for comparison with `layer_energy`.
#[derive(Debug, Clone, PartialEq)]
pub struct Injection {
    /// The stack voltage, V.
    pub v_c: f64,
    /// Carrier flux injected at the cathode, 1/(m² s).
    pub flux: f64,
    /// Delivered energy per layer, J, in layer order (loss-corrected when the
    /// stack has an [`EnergyLoss`]).
    pub layer_energy: Vec<f64>,
    /// The signed field of each layer, V/m, in layer order: the slope of the
    /// potential-energy profile divided by `q`. It is the field of the same
    /// profile the current is computed on, so it includes the built-in field
    /// of unequal electrodes ([`ElectrodeOffsets`]). Image-force lowering is
    /// not part of it (it is a correction to the barrier seen by a carrier,
    /// not a field of the dielectric). In a coaxial stack
    /// ([`StackIv::with_geometry`]) the field of a shell is not uniform: the
    /// entry is its mean over the radial path, the potential drop over the
    /// thickness (the local field is [`PotentialProfile::local_slope`]).
    pub layer_field: Vec<f64>,
    /// The current density of the intact columns, A/m^2, non-negative
    /// (`|i_columns| / A`, `A` the lateral area of the lattice, taken on
    /// the cathode surface of a coaxial stack).
    pub current_density: f64,
    /// True when the cathode is the electrode at `z = L`.
    pub cathode_at_far_end: bool,
    /// Hole flux injected at the hole source (the anode), `J_h / q` in
    /// 1/(m² s), of the defect-free background over the whole lateral area
    /// (the spot is not removed). `0.0` when the stack has no hole channel
    /// ([`StackIv::with_holes`]) and at `V = 0`.
    pub hole_flux: f64,
    /// The energy the holes deliver per layer, J, in layer order: the
    /// convention of `layer_energy` applied to the hole problem, which is the
    /// electron problem of the hole view under `-V` (a hole's energy is minus
    /// an electron's). So the entry of layer `k` is the kinetic energy above
    /// the valence-band edge of the layer the holes enter (floored at 0), and
    /// `q|V_c|` for the layer that touches the hole sink. As for electrons,
    /// ballistic transport and the use of an internal interface for the layer
    /// behind it are `unverified` extensions of the single-oxide picture of
    /// Suñé and Wu (2004). All zero without a hole channel.
    pub hole_layer_energy: Vec<f64>,
    /// Ballistic delivered energy per layer, J, in layer order.
    pub ballistic_energy: Vec<f64>,
}

/// [`Injection`] aggregated over user layers: a graded layer expanded into
/// sub-layers is one entry. See [`StackIv::injection_by_group`].
#[derive(Debug, Clone, PartialEq)]
pub struct GroupInjection {
    /// The stack voltage, V.
    pub v_c: f64,
    /// Carrier flux injected at the cathode, 1/(m² s).
    pub flux: f64,
    /// Current density of the intact columns, A/m^2, non-negative.
    pub current_density: f64,
    /// Mean signed field of each group, V/m: the potential-energy drop across
    /// the group over `q` and its thickness (the field itself for a uniform
    /// layer).
    pub field: Vec<f64>,
    /// Energy delivered at the anode-side interface of each group, J: the
    /// entry of the group's sub-layer that touches the anode side.
    pub energy: Vec<f64>,
    /// The radial solution of a coaxial solve ([`StackIv::with_geometry`]):
    /// the conduction stack's shells at the solve's effective bias, the
    /// applied voltage plus the built-in rise of unequal electrodes and
    /// interface steps, so its local fields include the built-in field as the
    /// `field` entries do. `Stack::with_conduction` reads the
    /// depth-dependent drives of its cells from it (issue #754). `None` for
    /// a planar stack.
    pub radial: Option<Box<CoaxialStackSolution>>,
    /// Indices into the radial solution's depth boundaries of the outer
    /// face of each group. Empty for a planar stack.
    pub radial_group_ends: Vec<usize>,
}

/// Energy loss of the injected carriers in the conduction band, an optional
/// correction to the ballistic delivered energy of [`Injection`].
///
/// Model (`assumed`; no source gives a form for it): a carrier that has
/// crossed a path of layers `j` of thickness `d_j` and energy-loss length
/// `ℓ_j` has relaxed a fraction `1 − exp(−τ)` of the way from its ballistic
/// energy `E_b` toward the relaxed energy `E_∞`, with the optical depth
/// `τ = Σ_j d_j/ℓ_j`. That is the solution of `dE/ds = −(E − E_∞)/ℓ` for
/// a constant `ℓ` per layer, integrated along the path from the cathode to
/// the anode-side interface of the layer in question, all of that layer
/// included:
///
/// `E = E_∞' + (E_b − E_∞') exp(−τ)`, with `E_∞' = min(E_∞, E_b)`
///
/// so loss never raises the energy. For `τ → 0` the result is `E_b`
/// (ballistic); for `τ → ∞` it is `E_∞'`, which does not depend on the bias
/// whenever `E_b ≥ E_∞`. The motivation is the statement of Suñé and Wu 2004
/// (p. 087601-2) that `E_max = qV_G` holds only for `T_ox` below about 3 nm.
/// The ballistic energy `E_b` of an internal interface is the one of
/// [`Injection`], not `q|V|`, and is relaxed from its own value.
#[derive(Debug, Clone, PartialEq)]
pub struct EnergyLoss {
    loss_lengths: Vec<Parameter>,
    relaxed_energy: Parameter,
}

impl EnergyLoss {
    /// Builds the loss model: one loss length `ℓ` per layer (unit `"m"`,
    /// strictly positive, `assumed` until calibrated) and the relaxed energy
    /// `E_∞` (unit `"J"`, not negative). A very long `ℓ` is the ballistic
    /// limit; the ballistic default is to set no [`EnergyLoss`] at all.
    ///
    /// # Errors
    ///
    /// [`StackError::WrongUnit`] for a wrong unit label,
    /// [`StackError::InvalidEnergyLoss`] for a non-positive loss length or a
    /// negative relaxed energy.
    pub fn new(
        loss_lengths: Vec<Parameter>,
        relaxed_energy: Parameter,
    ) -> Result<Self, StackError> {
        for l in &loss_lengths {
            l.expect_unit("loss_length", unit::LENGTH)?;
            if l.value() <= 0.0 {
                return Err(StackError::InvalidEnergyLoss(l.value()));
            }
        }
        relaxed_energy.expect_unit("relaxed_energy", unit::ENERGY)?;
        if relaxed_energy.value() < 0.0 {
            return Err(StackError::InvalidEnergyLoss(relaxed_energy.value()));
        }
        Ok(Self {
            loss_lengths,
            relaxed_energy,
        })
    }

    /// The loss length of each layer, in layer order.
    #[must_use]
    pub fn loss_lengths(&self) -> &[Parameter] {
        &self.loss_lengths
    }

    /// The relaxed energy `E_∞`, in J.
    #[must_use]
    pub const fn relaxed_energy(&self) -> Parameter {
        self.relaxed_energy
    }

    /// The energy after an optical depth `tau` from the ballistic `e_b`.
    fn relax(&self, e_b: f64, tau: f64) -> f64 {
        let floor = self.relaxed_energy.value().min(e_b);
        floor + (e_b - floor) * (-tau).exp()
    }
}

/// The energy the carriers of `cathode` deliver at the far-side interface of
/// each layer of `profile`, written into `out` (one entry per layer); see
/// [`Injection`].
fn delivered_energies(
    profile: &PotentialProfile,
    cathode: &Cathode,
    anode_edge: f64,
    out: &mut [f64],
) {
    let segs = profile.segments();
    for (k, e) in out.iter_mut().enumerate() {
        // The layer behind the anode-side interface of layer `k`, or the
        // anode electrode itself, where the carriers have `q|V|` above its
        // Fermi level (Suñé and Wu 2004, `E_max`).
        let downstream = if cathode.at_far_end {
            k.checked_sub(1).map(|j| segs[j].u_end)
        } else {
            segs.get(k + 1).map(|s| s.u_start)
        };
        *e = match downstream {
            None => (cathode.bias_energy - anode_edge).max(0.0),
            Some(u) => (cathode.fermi_level - u).max(0.0),
        };
    }
}

/// The hole problem at one stack voltage, solved once for both of its
/// readers ([`StackIv::hole_current_density`] and [`StackIv::injection`]).
struct HoleSolution {
    /// The valence-band profile of the hole view.
    profile: PotentialProfile,
    /// True when the source of the holes is the electrode at `z = L`.
    source_at_far_end: bool,
    /// The tunnelling current density in A/m², unsigned.
    current_density: f64,
}

impl StackIv {
    /// True when the layers read from `z = L` are the layers read from
    /// `z = 0`, the two electrodes are equal, and there is neither a
    /// semiconductor electrode (its surface potential differs between
    /// accumulation and depletion), nor an interface step (signed and
    /// directional), nor a hole channel (the shortcut reverses only the
    /// electron-side quantities). A coaxial stack is never mirror symmetric:
    /// its inner and outer electrodes lie at different radii, so the field
    /// at one is not the field at the other (issue #753).
    fn is_mirror_symmetric(&self) -> bool {
        if self.semiconductor.is_some()
            || self.interface_steps.is_some()
            || self.holes.is_some()
            || self.symmetry != Geometry::Planar
        {
            return false;
        }
        let equal_electrodes = self
            .electrodes
            .is_none_or(|e| e.at_origin().value() == e.at_far_end().value());
        equal_electrodes && self.layers.iter().eq(self.layers.iter().rev())
    }

    /// The stack-side half of the mirror shortcut that
    /// [`Self::injection_by_group`] and [`Self::mechanism_windows`] apply: a
    /// negative drive on a stack that is its own mirror image under the same
    /// `groups` partition is evaluated at `-v_c` and read from the other
    /// electrode, which makes the two signs bit-identical instead of equal
    /// to the rounding of the profile arithmetic. Callers add the state-side
    /// conditions they can see: `injection_by_group` also requires a
    /// defect-free, spot-free state (defects break the symmetry), while the
    /// defect-free report of `mechanism_windows` has no state to check.
    fn mirror_shortcut(&self, v_c: f64, groups: &[usize]) -> bool {
        v_c < 0.0 && self.is_mirror_symmetric() && groups.iter().eq(groups.iter().rev())
    }

    /// The `groups` partition check of [`Self::injection_by_group`] and
    /// [`Self::mechanism_windows`]: no zero counts, and the counts add up
    /// to the number of conduction layers.
    fn check_groups(&self, groups: &[usize]) -> Result<(), StackError> {
        if groups.contains(&0) || groups.iter().sum::<usize>() != self.layers.len() {
            return Err(StackError::GroupMismatch {
                groups: groups.iter().sum(),
                layers: self.layers.len(),
            });
        }
        Ok(())
    }

    /// [`Self::injection`] aggregated over user layers. `groups[g]` is the
    /// number of consecutive conduction layers (sub-layers of a
    /// [`crate::conduction::GradedLayer`]) that make up user layer `g`, in
    /// order from the `z = 0` electrode; the counts must add up to the number
    /// of conduction layers.
    ///
    /// One solve gives the current, the flux, the fields and the energies, so
    /// a law fed from them sees the built-in field of unequal electrodes.
    ///
    /// # Errors
    ///
    /// [`StackError::GroupMismatch`] for counts that do not add up, and as
    /// [`Self::injection`].
    pub fn injection_by_group(
        &self,
        state: &StackState<'_>,
        v_c: f64,
        groups: &[usize],
    ) -> Result<GroupInjection, StackError> {
        self.check_groups(groups)?;
        // A stack that is its own mirror image, with no defects, gives at
        // `-V` the result at `+V` read from the other electrode. Evaluating
        // it so makes the two signs bit-identical instead of equal to the
        // rounding of the profile arithmetic.
        if self.mirror_shortcut(v_c, groups) && state.defects.is_empty() && state.spot.is_none() {
            let mut g = self.injection_by_group(state, -v_c, groups)?;
            g.v_c = v_c;
            g.field.reverse();
            g.field.iter_mut().for_each(|f| *f = -*f);
            g.energy.reverse();
            return Ok(g);
        }
        let inj = self.injection(state, v_c)?;
        // A coaxial solve carries its radial solution at the effective bias
        // of its profile: both solves are linear in the voltage, so one
        // solve at that bias holds the applied and the built-in field.
        let radial = match self.symmetry {
            Geometry::Planar => None,
            Geometry::CoaxialCylindrical { r_inner } => {
                Some(Box::new(solve_coaxial_stack_uncharged(
                    &self.geometry,
                    r_inner,
                    self.profile(v_c)?.effective_bias(),
                )?))
            }
        };
        let mut field = Vec::with_capacity(groups.len());
        let mut energy = Vec::with_capacity(groups.len());
        let mut radial_group_ends = Vec::new();
        let mut first = 0;
        for &n in groups {
            let range = first..first + n;
            // The mean field is the potential drop over the thickness: for
            // one layer it is that layer's field exactly.
            let (mut drop, mut thickness) = (0.0, 0.0);
            for k in range.clone() {
                let t = self.geometry[k].thickness;
                drop += inj.layer_field[k] * t;
                thickness += t;
            }
            field.push(if n == 1 {
                inj.layer_field[first]
            } else {
                drop / thickness
            });
            // The anode-side interface of the group is its lower face when
            // the cathode is at the far end, its upper face otherwise.
            let k = if inj.cathode_at_far_end {
                first
            } else {
                first + n - 1
            };
            energy.push(inj.layer_energy[k]);
            first += n;
            if radial.is_some() {
                radial_group_ends.push(first);
            }
        }
        Ok(GroupInjection {
            v_c,
            flux: inj.flux,
            current_density: inj.current_density,
            field,
            energy,
            radial,
            radial_group_ends,
        })
    }

    /// The energy-window report of each pre-breakdown mechanism for the
    /// defect-free column at the stack voltage `v_c`, in mechanism order
    /// (`None` for a mechanism without an energy window; issue #521). The
    /// same profile, contacts and mirror-symmetry rule as
    /// [`Self::injection_by_group`] run, so these are the windows behind the
    /// current density that solve reports. The I–V sweep itself does not
    /// call this: the operating-point search has no reader for the report,
    /// and each call would cost one extra evaluation per mechanism per
    /// point.
    ///
    /// The report is always the defect-free column: it takes no
    /// [`StackState`], and its mirror rule has no defects/spot condition. A
    /// [`Self::injection_by_group`] solve that ran with defects (or a spot)
    /// at a negative voltage on a mirror-symmetric stack skips the shortcut
    /// and evaluates at `-|V|`, while this report still mirrors to `+|V|`:
    /// pair the two only on a fresh state, as the CLI does.
    ///
    /// # Errors
    ///
    /// [`StackError::GroupMismatch`] for counts that do not add up, and as
    /// [`crate::conduction::Conduction::current_density_contacts_with_window`].
    pub fn mechanism_windows(
        &self,
        v_c: f64,
        groups: &[usize],
    ) -> Result<Vec<Option<DtWindow>>, StackError> {
        self.check_groups(groups)?;
        // The mirror rule of `injection_by_group`, so a symmetric stack at
        // `-V` reports the windows of the `+V` evaluation it actually runs.
        let v = if self.mirror_shortcut(v_c, groups) {
            -v_c
        } else {
            v_c
        };
        let (profile, contacts) = self.current_profile_and_contacts(v)?;
        self.mechanisms
            .iter()
            .map(|m| {
                Ok(m.current_density_contacts_with_window(
                    &profile,
                    &[],
                    self.temperature,
                    &contacts,
                )?
                .1)
            })
            .collect()
    }

    /// The hole problem's profile at stack voltage `v_c`, and its tunnelling
    /// mechanism; `None` without [`Self::with_holes`].
    ///
    /// A hole's potential energy is minus an electron's, so the hole problem
    /// under `V` is the electron problem of the layers' hole view
    /// ([`crate::conduction::ConductionLayer::hole_view`]) under `-V`: the source of holes is the
    /// anode, and the existing profile, supply function and WKB code are
    /// reused unchanged (no second quadrature).
    fn hole_problem(
        &self,
        v_c: f64,
    ) -> Result<Option<(&DirectTunnelling, PotentialProfile)>, StackError> {
        let Some(dt) = &self.holes else {
            return Ok(None);
        };
        // Electrode offsets shift conduction-band barriers only; the
        // semiconductor case below supplies the matching valence-side shift.
        if self.electrodes.is_some() && self.semiconductor.is_none() {
            return Err(ConductionError::HolesWithElectrodeOffsets.into());
        }
        if self.interface_steps.is_some() {
            return Err(ConductionError::HolesWithInterfaceSteps.into());
        }
        let mut views = Vec::with_capacity(self.layers.len());
        for (i, l) in self.layers.iter().enumerate() {
            views.push(
                l.hole_view()
                    .ok_or(ConductionError::MissingValenceBand { layer: i })?,
            );
        }
        if let (Some(_), Some(e)) = (&self.semiconductor, &self.electrodes) {
            // A barrier measured from an electrode's Fermi level to a band
            // edge: raising the electrode work function by `s` raises the
            // electron barrier by `s` and lowers the hole barrier (to the
            // valence edge) by `s`. The hole view therefore takes the offsets
            // with the sign reversed, under the reversed dielectric voltage.
            // [textbook]: S. M. Sze and K. K. Ng, *Physics of Semiconductor
            // Devices*, 3rd ed. (Wiley, 2007), chapter 4.
            let flip = |p: Parameter| {
                Parameter::try_new(-p.value(), unit::ENERGY, p.source(), None)
                    .map_err(|_| ConductionError::InvalidAffinityOffset(-p.value()))
            };
            let hole_offsets = ElectrodeOffsets::new(flip(e.at_origin())?, flip(e.at_far_end())?)?;
            let sol = self.solve_fields(-self.profile_voltage(v_c)?)?;
            return Ok(Some((
                dt,
                Self::profile_over(&views, &sol, Some(&hole_offsets), None)?,
            )));
        }
        let sol = self.solve_fields(-v_c)?;
        Ok(Some((dt, Self::profile_over(&views, &sol, None, None)?)))
    }

    /// The hole problem at stack voltage `v_c` solved once for both of its
    /// readers: the profile, the side of its source and the unsigned
    /// tunnelling current density in A/m²; `None` without [`Self::with_holes`].
    ///
    /// The hole source is the contact of lower electron chemical potential,
    /// `z = L` for `v_c < 0`: fixed by the terminal voltage, not by the sign
    /// of the profile's drive parameter (issue #520). One definition of the
    /// source and its supply contacts, so the injected hole flux is always
    /// the flux behind the reported current.
    ///
    /// # Errors
    ///
    /// As [`Self::hole_problem`] and [`Self::supply_contacts`], and any
    /// tunnelling model error, unchanged.
    fn hole_solution(&self, v_c: f64) -> Result<Option<HoleSolution>, StackError> {
        let Some((dt, profile)) = self.hole_problem(v_c)? else {
            return Ok(None);
        };
        let source_at_far_end = v_c < 0.0;
        let contacts = self
            .supply_contacts(source_at_far_end, v_c, true)?
            .unwrap_or_default();
        let current_density =
            dt.current_density_from_side(&profile, self.temperature, source_at_far_end, &contacts)?;
        Ok(Some(HoleSolution {
            profile,
            source_at_far_end,
            current_density,
        }))
    }

    /// The hole tunnelling current density at stack voltage `v_c`, in A/m²,
    /// of the defect-free background: positive for `v_c > 0` and negative for
    /// `v_c < 0` (the direction of the hole current, as for the electron
    /// current), exactly `0.0` at `v_c = 0` and without [`Self::with_holes`].
    ///
    /// # Errors
    ///
    /// [`StackError::InvalidVoltage`] for a non-finite `v_c`,
    /// a geometry error for an incompatible option,
    /// [`ConductionError::MissingValenceBand`] for a layer without hole
    /// inputs, [`ConductionError::HolesWithSemiconductor`],
    /// [`ConductionError::HolesWithElectrodeOffsets`],
    /// [`ConductionError::HolesWithInterfaceSteps`], and any model
    /// error, unchanged.
    pub fn hole_current_density(&self, v_c: f64) -> Result<f64, StackError> {
        if !v_c.is_finite() {
            return Err(StackError::InvalidVoltage(v_c));
        }
        self.check_symmetry_options()?;
        if v_c == 0.0 {
            return Ok(0.0);
        }
        let Some(holes) = self.hole_solution(v_c)? else {
            return Ok(0.0);
        };
        Ok(v_c.signum() * holes.current_density)
    }

    /// What the conduction solve delivers to a generation law at stack
    /// voltage `v_c` for `state`: the carrier flux injected at the cathode and
    /// the energy the carriers deliver at the anode-side interface of each
    /// layer (see [`Injection`]). At `v_c = 0`, flux, current density and
    /// delivered energies are zero. Coaxial reports still include the built-in
    /// shell fields, and planar reports give zero fields at equilibrium.
    ///
    /// # Errors
    ///
    /// [`StackError::InvalidVoltage`] for a non-finite `v_c`, an invalid
    /// state, and any model error, unchanged (see [`Self::at_stack_voltage`]).
    pub fn injection(&self, state: &StackState<'_>, v_c: f64) -> Result<Injection, StackError> {
        let point = self.at_stack_voltage(state, v_c)?;
        let n = self.layers.len();
        let mut inj = Injection {
            v_c,
            flux: 0.0,
            layer_energy: vec![0.0; n],
            layer_field: vec![0.0; n],
            current_density: 0.0,
            cathode_at_far_end: false,
            hole_flux: 0.0,
            hole_layer_energy: vec![0.0; n],
            ballistic_energy: vec![0.0; n],
        };
        let at_equilibrium = v_c == 0.0;
        if at_equilibrium && self.symmetry == Geometry::Planar {
            return Ok(inj);
        }
        let profile = self.profile(v_c)?;
        for (piece, field) in inj.layer_field.iter_mut().enumerate() {
            *field = profile.mean_field(piece);
        }
        if at_equilibrium {
            return Ok(inj);
        }
        let q = ELEMENTARY_CHARGE.value();
        // No electron cathode (zero profile drive) leaves the electron
        // quantities at zero but not the holes, whose source is fixed by the
        // terminal voltage (issue #520).
        if let Some(cathode) = Cathode::of(&profile) {
            inj.cathode_at_far_end = cathode.at_far_end;
            let (nx, ny, _) = self.lattice.dims();
            let a0 = self.lattice.a0().value();
            let area = a0 * a0 * f64::from(nx) * f64::from(ny);
            inj.current_density = point.i_columns.abs() / area;
            inj.flux = point.i_columns.abs() / (q * area);
            // Referred to the band edge when the anode is the semiconductor:
            // `E_F,c - E_c` at its surface.
            let anode_edge = self.semiconductor.map_or(0.0, |g| {
                let anode_is_semiconductor = matches!(
                    (g.side, cathode.at_far_end),
                    (SemiconductorSide::AtOrigin, true) | (SemiconductorSide::AtFarEnd, false)
                );
                if anode_is_semiconductor {
                    g.electrode.conduction_band_above_fermi(self.temperature)
                } else {
                    0.0
                }
            });
            delivered_energies(&profile, &cathode, anode_edge, &mut inj.ballistic_energy);
            inj.layer_energy.clone_from(&inj.ballistic_energy);
            if let Some(loss) = &self.energy_loss {
                // Optical depth from the cathode to the anode-side interface of
                // layer `k`, the layer itself included.
                let depth = |j: usize| self.geometry[j].thickness / loss.loss_lengths[j].value();
                for (k, e) in inj.layer_energy.iter_mut().enumerate() {
                    let tau: f64 = if cathode.at_far_end {
                        (k..n).map(depth).sum()
                    } else {
                        (0..=k).map(depth).sum()
                    };
                    *e = loss.relax(inj.ballistic_energy[k], tau);
                }
            }
        }
        if let Some(holes) = self.hole_solution(v_c)? {
            inj.hole_flux = holes.current_density / ELEMENTARY_CHARGE.value();
            // One reference on both sides of the zero-profile-drive point:
            // the energy carried is measured on the profile's own scale, as
            // the signed separation of the electrodes' Fermi levels, clipped
            // at zero (`max(q(psi_s - V), 0)` for a metal receiver at the
            // origin with the semiconductor at the far end), as at the side
            // the profile's drive picks. A source that is the profile's anode
            // has a non-positive separation there, so the energies tend to
            // zero as the drive parameter does, from both sides. The previous
            // head applied the contact shifts on one side of `V*` only, which
            // jumped the reference by `q psi_s`. This is a profile-reference
            // separation, not the separation of the true contact chemical
            // potentials.
            let hole_source = Cathode::at_side(&holes.profile, holes.source_at_far_end);
            // Referred to the valence edge when the destination of the
            // holes is the semiconductor: `E_F - E_v` at its surface.
            let hole_anode_edge = self.semiconductor.map_or(0.0, |g| {
                let destination_is_semiconductor = matches!(
                    (g.side, hole_source.at_far_end),
                    (SemiconductorSide::AtOrigin, true) | (SemiconductorSide::AtFarEnd, false)
                );
                if destination_is_semiconductor {
                    g.electrode.fermi_above_valence_band(self.temperature)
                } else {
                    0.0
                }
            });
            delivered_energies(
                &holes.profile,
                &hole_source,
                hole_anode_edge,
                &mut inj.hole_layer_energy,
            );
        }
        Ok(inj)
    }
}
