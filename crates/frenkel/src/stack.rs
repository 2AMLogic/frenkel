//! Weakest-link Monte Carlo of a layered stack (M8, first slice).
//!
//! Design and derivation: `docs/design/m8-stacks.md`. Each layer is its own
//! [`Lattice`] (its own cell size, thickness and lateral size) under the
//! uniform field of that layer from [`crate::fields::solve_stack_uncharged`],
//! and is integrated by [`crate::integrator`] unchanged. A stack sample is
//!
//! ```text
//! t_BD = min_i t_BD,i
//! ```
//!
//! over the layers, each layer's sample drawing from its own random streams
//! ([`layer_seed`]). With independent layers `S_stack(t) = prod_i S_i(t)`
//! (design note, section 3). The assumptions are: no defect cluster crosses
//! an interface, cells are independent, and defects do not feed back on the
//! field. This module composes existing blocks and adds no physics.
//!
//! [`OneLattice`] is the alternative in which the layers share one lattice, so
//! that a defect cluster must cross the whole stack (design note section 11).
//!
//! # Streams
//!
//! [`crate::rng::stream`] keys on `(seed, sample, cell)` and has no layer
//! argument. Layer `i` therefore runs the integrator under the derived seed
//! [`layer_seed`]`(seed, i) = seed ^ mix64(i)`. `mix64` is a bijection of
//! `u64` with `mix64(0) = 0`, so for a fixed `seed` distinct layers get
//! distinct seeds (xor with distinct values), layer 0 keeps `seed` itself (a
//! one-layer stack is bit-identical to the plain integrator run), and no
//! change to `rng.rs` is needed. Two different run seeds can still alias a
//! layer of one with a layer of the other; the layers of one run cannot.
//!
//! # Coaxial cylindrical shells (issue #754)
//!
//! [`Stack::with_geometry`] puts the layers on the shared radial solve of
//! [`crate::fields`] ([`Geometry::CoaxialCylindrical`], issue #752) instead of
//! the planar one. The field of a shell is not uniform: it falls as `1 / r`.
//! Each cell layer of a layer's lattice is then a **sub-slab** of its shell,
//! from radial depth `k a0` to `(k + 1) a0`, and [`Stack::problems`] gives
//! every cell its own drive through [`Problem::with_cell_drives`]: the local
//! field at the sub-slab's mid-depth
//! ([`CoaxialStackSolution::field_at_depth`]) and the potential drop across
//! the sub-slab ([`CoaxialStackSolution::voltage_drop_between`]), both as
//! magnitudes as after [`Stack::with_conduction`]. The other entries of a
//! cell's drive are its layer's. A non-uniform map runs on
//! [`integrator::Path::PerCellHazards`].
//!
//! **The cylindrical volume measure.** A column of the lattice keeps its
//! lateral cell count at every radius, so the farther a cell lies from the
//! axis the more dielectric it stands for. The reference is a face area
//! `A_ref` on the inner electrode, the area the layer's lattice covers
//! (`Lattice::area`): the lattice's `nx × ny` columns are the columns of a
//! patch of that area, and the sub-slab of cell layer `k` of shell `j`, from
//! radius `r_lo` to `r_hi`, is a sector with angle `A_ref / (r_inner L)`
//! for axial length `L`. Its volume is
//!
//! ```text
//! V = A_ref (r_hi - r_lo) (r_hi + r_lo) / (2 r_inner)
//! ```
//!
//! against `A_ref (r_hi - r_lo)` for a planar slab, a ratio
//! `(r_hi + r_lo) / (2 r_inner)`
//! ([`CoaxialStackSolution::volume_ratio_between`]). That ratio is the
//! hazard weight of the sub-slab's cells ([`Problem::with_cell_weights`]):
//! the cell's rate at its local drive is scaled by its volume relative to
//! a planar cell of equal thickness. As `r_inner -> ∞` the weights tend to 1.
//! The convergence test compares a single uniform layer at positive bias
//! without conduction, matching thickness, material, stress and reference
//! area across geometries. For the test's smooth field-only law with
//! positive rates, the median breakdown time approaches the planar result
//! with relative error `O(total thickness / r_inner)`.
//!
//! Field-driven convergence requires matching limiting fields at each cell
//! in the law's sign convention. At negative bias without conduction, the
//! planar drive uses signed fields and the coaxial drive uses magnitudes.
//! With conduction, both drives use magnitudes. In a graded group, coaxial
//! cells read their local fields and planar cells all read the group mean.
//! At zero applied bias, the coaxial drive retains any built-in field and
//! planar conduction reports zero field.
//!
//! In a uniform layer, the local voltage tends to the limiting cell field
//! magnitude times the sub-slab thickness. The planar stack uses the full
//! layer drop, so voltage-dependent rates generally have a different limit
//! for layers with multiple cells through their thickness
//! (`docs/design/m8-stacks.md`, section 14).
//!
//! The nominal drive of a coaxial layer ([`Stack::drives`]) is its shell's:
//! the mean field, the drop across the shell, as magnitudes; the cell drives
//! replace them for the Monte Carlo. [`Stack::layer_fields`] stays signed.
//! With a conduction solve ([`Stack::with_conduction`]) the radial solution
//! is the solve's: the conduction stack's shells at its effective bias, so
//! the built-in field of unequal electrodes is in the local fields as it is
//! in the layer fields. [`OneLattice`] reads the nominal drives, the shell
//! means, and is not depth-resolved.

use crate::fields::{self, CoaxialStackSolution, FieldError, Geometry, Layer};
use crate::integrator::{
    self, ConstantStress, ConstantUntil, IntegratorError, Problem, SampleResult,
};
use crate::kinetics::{Drive, GenerationRate};
use crate::lattice::{Lattice, NeighbourRule};
use crate::population::{
    self, domain_seed, sample_lattice, FailureFractions, PopulationError, PopulationSpec,
    SampleDraw, DOMAIN_ROUGHNESS,
};
use crate::rng::{run_samples, TooManySamples};

/// One layer of a stack: its lattice and its relative permittivity. The
/// physical thickness is the lattice's.
#[derive(Debug, Clone, Copy)]
pub struct StackLayer {
    /// The layer's own cell lattice.
    pub lattice: Lattice,
    /// Relative permittivity (dimensionless, finite, positive).
    pub eps_r: f64,
}

/// Why a stack could not be set up.
#[derive(Debug, Clone, PartialEq)]
pub enum StackError {
    /// The field solve refused the stack.
    Field(FieldError),
    /// A layer's [`Problem`] could not be set up.
    Integrator {
        /// Layer index, from the electrode at the applied voltage.
        layer: usize,
        /// The integrator's reason.
        error: IntegratorError,
    },
    /// The sample indices go past `u32::MAX`.
    TooManySamples(TooManySamples),
    /// The number of per-layer carrier energies is not the number of layers.
    InjectionCount {
        /// Energies given.
        energies: usize,
        /// Layers in the stack.
        layers: usize,
    },
    /// The number of rate laws is not the number of layers.
    LawCount {
        /// Laws given.
        laws: usize,
        /// Layers in the stack.
        layers: usize,
    },
    /// The number of per-depth drives is not the number of cell layers of
    /// the shared lattice ([`OneLattice::new`]).
    DepthCount {
        /// Drives given.
        drives: usize,
        /// Cell layers of the lattice.
        depths: u32,
    },
    /// A layer cannot share one lattice with layer 0: its cell size or
    /// lateral cell counts differ ([`Stack::one_lattice`]).
    LayersDiffer {
        /// The layer that differs.
        layer: usize,
    },
    /// [`Stack::with_conduction`] was given the solve of a stack in another
    /// geometry than this one's: a coaxial stack needs the solve of a coaxial
    /// stack, which carries its radial solution ([`Stack::with_geometry`]),
    /// and a planar one the solve of a planar stack. `coaxial` says whether
    /// the stack is coaxial.
    ConductionGeometry { coaxial: bool },
    /// The coaxial conduction solve used a different inner radius.
    ConductionRadius {
        /// Inner radius of the breakdown stack (m).
        expected: f64,
        /// Inner radius of the conduction solve (m).
        found: f64,
    },
    /// The outer depth of a coaxial conduction group disagrees with its
    /// breakdown layer.
    ConductionDepth {
        /// Index of the breakdown layer.
        layer: usize,
        /// Outer depth of the layer (m).
        expected: f64,
        /// Outer depth of the conduction group (m), if available.
        found: Option<f64>,
    },
}

/// A layered stack at a constant voltage and temperature.
pub struct Stack<'a> {
    layers: Vec<StackLayer>,
    rule: NeighbourRule,
    /// One rate law per layer, in layer order.
    laws: Vec<&'a dyn GenerationRate>,
    fields: Vec<f64>,
    stresses: Vec<ConstantUntil>,
    /// The nominal drive of each layer, kept so a sample can rescale its field.
    drives: Vec<Drive>,
    end_time: f64,
    /// The applied voltage, kept for [`Stack::with_geometry`].
    voltage: f64,
    /// The radial solution a coaxial stack reads its sub-slab drives from
    /// ([`Stack::with_geometry`]); `None` for a planar stack.
    radial: Option<Box<CoaxialStackSolution>>,
    /// Per layer, one drive per lattice cell in lattice order
    /// ([`Stack::cell_drives`]); empty for a planar stack.
    cell_drives: Vec<Vec<Drive>>,
    /// Per layer, one hazard weight per lattice cell
    /// ([`Stack::cell_weights`]); empty for a planar stack.
    cell_weights: Vec<Vec<f64>>,
}

impl<'a> Stack<'a> {
    /// Solves the field of the (uncharged) stack and fixes each layer's
    /// stress: field `E_i`, voltage `E_i t_i` across the layer, temperature
    /// `temperature`, ending at `end_time` (`f64::INFINITY` for no end).
    /// `layers` runs from the electrode at `voltage` to the one at 0.
    ///
    /// # Errors
    ///
    /// [`StackError::Field`] for a stack the field solver refuses;
    /// [`StackError::LawCount`] if `laws` (one rate law per layer, in layer
    /// order) is not as long as `layers`.
    pub fn new(
        layers: &[StackLayer],
        rule: NeighbourRule,
        laws: &[&'a dyn GenerationRate],
        voltage: f64,
        temperature: f64,
        end_time: f64,
    ) -> Result<Self, StackError> {
        if laws.len() != layers.len() {
            return Err(StackError::LawCount {
                laws: laws.len(),
                layers: layers.len(),
            });
        }
        let fl: Vec<Layer> = layers
            .iter()
            .map(|l| Layer::new(l.lattice.thickness().value(), l.eps_r))
            .collect();
        let sol = fields::solve_stack_uncharged(&fl, voltage).map_err(StackError::Field)?;
        let drives: Vec<Drive> = layers
            .iter()
            .zip(&sol.field)
            .map(|(l, &e)| {
                Drive::new(temperature)
                    .with_field(e)
                    .with_voltage(e * l.lattice.thickness().value())
            })
            .collect();
        let stresses = drives
            .iter()
            .map(|&d| ConstantStress(d).until(end_time))
            .collect();
        Ok(Self {
            layers: layers.to_vec(),
            rule,
            laws: laws.to_vec(),
            fields: sol.field,
            stresses,
            drives,
            end_time,
            voltage,
            radial: None,
            cell_drives: Vec::new(),
            cell_weights: Vec::new(),
        })
    }

    /// The same stack in the coordinate geometry `geometry`
    /// ([`Geometry::Planar`], the default, or [`Geometry::CoaxialCylindrical`]
    /// with its inner radius): the fields are solved there, on the same
    /// layers at the same voltage, and every layer's field and voltage
    /// entries follow. The other entries of the drives (flux, energy, current
    /// density) are kept, so this may be called before or after
    /// [`Stack::with_injection`]. Call it before [`Stack::with_conduction`],
    /// which brings the radial solution of its own solve.
    ///
    /// Planar, the drive entries are signed as in [`Stack::new`] and a fresh
    /// stack is the one [`Stack::new`] gives, bit for bit. Coaxial, the laws
    /// read magnitudes as after [`Stack::with_conduction`]: the nominal drive
    /// of a layer is its shell's, the mean field and the drop across the
    /// shell, and the cells of each cell layer get the drive of their
    /// sub-slab (the module documentation, "Coaxial cylindrical shells").
    /// [`Stack::layer_fields`] stays signed, the shell means.
    ///
    /// # Errors
    ///
    /// [`StackError::Field`] for a stack the solver refuses: in particular
    /// an inner radius with a unit other than `"m"` or a value that is not
    /// finite and strictly positive ([`FieldError::WrongUnit"],
    /// [`FieldError::InvalidInnerRadius`]).
    pub fn with_geometry(mut self, geometry: Geometry) -> Result<Self, StackError> {
        let fl: Vec<Layer> = self
            .layers
            .iter()
            .map(|l| Layer::new(l.lattice.thickness().value(), l.eps_r))
            .collect();
        // (field reported per layer, (field, voltage) of each layer's drive)
        let (fields, drives): (Vec<f64>, Vec<(f64, f64)>) = match geometry {
            Geometry::Planar => {
                let sol =
                    fields::solve_stack_uncharged(&fl, self.voltage).map_err(StackError::Field)?;
                let drives = sol
                    .field
                    .iter()
                    .zip(&self.layers)
                    .map(|(&e, l)| (e, e * l.lattice.thickness().value()))
                    .collect();
                self.radial = None;
                (sol.field, drives)
            }
            Geometry::CoaxialCylindrical { r_inner } => {
                let sol = fields::solve_coaxial_stack_uncharged(&fl, r_inner, self.voltage)
                    .map_err(StackError::Field)?;
                let means: Vec<f64> = sol
                    .voltage_drop
                    .iter()
                    .zip(&self.layers)
                    .map(|(&v, l)| v / l.lattice.thickness().value())
                    .collect();
                let drives = means
                    .iter()
                    .zip(&sol.voltage_drop)
                    .map(|(&e, &v)| (e.abs(), v.abs()))
                    .collect();
                self.radial = Some(Box::new(sol));
                (means, drives)
            }
        };
        for (d, &(e, v)) in self.drives.iter_mut().zip(&drives) {
            d.field = Some(e);
            d.voltage = Some(v);
        }
        self.fields = fields;
        self.restress();
        self.build_sub_slabs();
        Ok(self)
    }

    /// The coordinate geometry of the stack ([`Stack::with_geometry`]):
    /// [`Geometry::Planar`] unless it was made coaxial, else
    /// [`Geometry::CoaxialCylindrical`] with its inner radius.
    #[must_use]
    pub fn geometry(&self) -> Geometry {
        match &self.radial {
            None => Geometry::Planar,
            Some(sol) => sol.geometry(),
        }
    }

    /// The inner electrode radius of a coaxial stack, in m; `None` for a
    /// planar one.
    #[must_use]
    pub fn r_inner(&self) -> Option<f64> {
        self.radial.as_ref().map(|s| s.r_inner)
    }

    /// The radial solution a coaxial stack reads its sub-slab drives from;
    /// `None` for a planar one.
    #[must_use]
    pub fn radial_solution(&self) -> Option<&CoaxialStackSolution> {
        self.radial.as_deref()
    }

    /// Per layer, the drive of every lattice cell in lattice order, where a
    /// coaxial stack's cells differ by cell layer (the module documentation,
    /// "Coaxial cylindrical shells"); empty for a planar stack, whose layers
    /// are uniform.
    #[must_use]
    pub fn cell_drives(&self) -> &[Vec<Drive>] {
        &self.cell_drives
    }

    /// Per layer, the hazard weight of every lattice cell in lattice order:
    /// the cylindrical volume ratio of its sub-slab to a planar slab of the
    /// same reference face area at the inner electrode. Empty for a planar
    /// stack.
    #[must_use]
    pub fn cell_weights(&self) -> &[Vec<f64>] {
        &self.cell_weights
    }

    /// Fixes each layer's stress from its drive.
    fn restress(&mut self) {
        self.stresses = self
            .drives
            .iter()
            .map(|&d| ConstantStress(d).until(self.end_time))
            .collect();
    }

    /// The sub-slab drives and hazard weights of a coaxial stack from its
    /// radial solution and the layers' nominal drives; clears them for a
    /// planar one. Run by every builder that changes either.
    fn build_sub_slabs(&mut self) {
        let Some(sol) = &self.radial else {
            self.cell_drives.clear();
            self.cell_weights.clear();
            return;
        };
        let total = sol.total_thickness();
        self.cell_drives.clear();
        self.cell_weights.clear();
        let mut start = 0.0_f64;
        for (l, nominal) in self.layers.iter().zip(&self.drives) {
            let lattice = &l.lattice;
            let (nx, ny, nz) = lattice.dims();
            let a0 = lattice.a0().value();
            let outer = (start + lattice.thickness().value()).min(total);
            let mut drives = Vec::with_capacity(lattice.cell_count() as usize);
            let mut weights = Vec::with_capacity(lattice.cell_count() as usize);
            for k in 0..nz {
                let lo = (start + f64::from(k) * a0).min(total);
                let hi = if k + 1 == nz {
                    outer
                } else {
                    start + f64::from(k + 1) * a0
                };
                // Within the solution's stack: a user layer's running depth
                // and a graded conduction stack's boundaries may differ by
                // rounding.
                let hi = hi.clamp(lo, total);
                let field = sol
                    .field_at_depth(0.5 * (lo + hi))
                    .expect("a sub-slab of the stack");
                let voltage = sol
                    .voltage_drop_between(lo, hi)
                    .expect("a sub-slab of the stack");
                let weight = sol
                    .volume_ratio_between(lo, hi)
                    .expect("a sub-slab of the stack");
                let drive = Drive {
                    field: Some(field.abs()),
                    voltage: Some(voltage.abs()),
                    ..*nominal
                };
                drives.extend(std::iter::repeat_n(drive, (nx * ny) as usize));
                weights.extend(std::iter::repeat_n(weight, (nx * ny) as usize));
            }
            self.cell_drives.push(drives);
            self.cell_weights.push(weights);
            start += lattice.thickness().value();
        }
    }

    /// The same stack with the drives a polarity-dependent law reads: the
    /// carrier flux `flux` (1/(m² s)) injected at the cathode, and for each
    /// layer the energy `energies[i]` (J) the carriers deliver at its
    /// anode-side interface. Both come from the conduction solve at the same
    /// voltage ([`crate::conduction::stack::Injection`]). Laws that read
    /// `|V|` and `|E|` are unaffected: the entries are added to each layer's
    /// [`Drive`] and nothing else changes.
    ///
    /// # Errors
    ///
    /// [`StackError::InjectionCount`] if `energies` is not as long as the
    /// stack has layers.
    pub fn with_injection(mut self, flux: f64, energies: &[f64]) -> Result<Self, StackError> {
        if energies.len() != self.layers.len() {
            return Err(StackError::InjectionCount {
                energies: energies.len(),
                layers: self.layers.len(),
            });
        }
        for (d, &e) in self.drives.iter_mut().zip(energies) {
            *d = d.with_injected_flux(flux).with_carrier_energy(e);
        }
        self.restress();
        self.build_sub_slabs();
        Ok(self)
    }

    /// The same stack with its drives from one conduction solve
    /// ([`crate::conduction::stack::GroupInjection`], from
    /// [`crate::conduction::StackIv::injection_by_group`]): each layer's
    /// field is the solve's, so it includes the built-in field of unequal
    /// electrodes, and each drive carries the flux, the delivered energy and
    /// the current density of the same solve.
    ///
    /// The laws read magnitudes (note, section 4): the field and the voltage
    /// across a layer, `|E_i|` and `|E_i| t_i`, go into the drives as
    /// magnitudes, so a law that reads only them cannot tell the sign of the
    /// terminal voltage. The sign enters through the flux and the energies.
    /// [`Self::layer_fields`] stays signed.
    ///
    /// In a coaxial stack ([`Self::with_geometry`]) the sub-slab drives of
    /// the cells come from the solve's own radial solution
    /// ([`crate::conduction::stack::GroupInjection::radial`]): the conduction
    /// stack's shells at the solve's effective bias, so the built-in field of
    /// unequal electrodes is in the local fields as it is in the layer
    /// fields. The solve must match this stack's geometry. For coaxial
    /// stacks its inner radius and group boundaries must also match the
    /// breakdown layers. A conduction group can contain several shells.
    ///
    /// # Errors
    ///
    /// [`StackError::InjectionCount`] if the solve is not for this many
    /// layers; [`StackError::ConductionGeometry`] if the solve was made in
    /// the other geometry; [`StackError::ConductionRadius`] or
    /// [`StackError::ConductionDepth`] for mismatched coaxial dimensions.
    pub fn with_conduction(
        mut self,
        solve: &crate::conduction::stack::GroupInjection,
    ) -> Result<Self, StackError> {
        let n = self.layers.len();
        if solve.field.len() != n || solve.energy.len() != n {
            return Err(StackError::InjectionCount {
                energies: solve.energy.len(),
                layers: n,
            });
        }
        let coaxial = self.radial.is_some();
        if coaxial != solve.radial.is_some() {
            return Err(StackError::ConductionGeometry { coaxial });
        }
        if let (Some(stack), Some(radial)) = (&self.radial, &solve.radial) {
            let expected = stack.r_inner;
            let found = radial.r_inner;
            if expected != found {
                return Err(StackError::ConductionRadius { expected, found });
            }
            let depths = radial.depth_boundaries();
            // A graded layer is summed as several shells in the conduction
            // solve and as one layer here. Allow roundoff from both sums.
            #[allow(clippy::cast_precision_loss)] // No stack has 2^53 shells.
            let tolerance = 4.0 * f64::EPSILON * depths.len() as f64;
            let mut expected = 0.0;
            for (layer, stack_layer) in self.layers.iter().enumerate() {
                expected += stack_layer.lattice.thickness().value();
                let found = solve
                    .radial_group_ends
                    .get(layer)
                    .filter(|&&end| layer + 1 < n || end == depths.len() - 1)
                    .and_then(|&end| depths.get(end))
                    .copied();
                if !found.is_some_and(|depth| (depth - expected).abs() <= tolerance * expected) {
                    return Err(StackError::ConductionDepth {
                        layer,
                        expected,
                        found,
                    });
                }
            }
        }
        for (i, d) in self.drives.iter_mut().enumerate() {
            let e = solve.field[i].abs();
            let t = self.layers[i].lattice.thickness().value();
            *d = Drive::new(d.temperature)
                .with_field(e)
                .with_voltage(e * t)
                .with_current_density(solve.current_density)
                .with_injected_flux(solve.flux)
                .with_carrier_energy(solve.energy[i]);
        }
        self.fields.clone_from(&solve.field);
        if let Some(sol) = &solve.radial {
            self.radial = Some(sol.clone());
        }
        self.restress();
        self.build_sub_slabs();
        Ok(self)
    }

    /// The nominal drive of each layer, in layer order.
    #[must_use]
    pub fn drives(&self) -> &[Drive] {
        &self.drives
    }

    /// The field of each layer (V/m): uniform in a planar stack, the signed
    /// mean over the radial path of a shell in a coaxial one
    /// ([`Self::with_geometry`]), where the local field is the cells'
    /// ([`Self::cell_drives`]).
    #[must_use]
    pub fn layer_fields(&self) -> &[f64] {
        &self.fields
    }

    /// The rate law of each layer, in layer order.
    #[must_use]
    pub fn laws(&self) -> &[&'a dyn GenerationRate] {
        &self.laws
    }

    /// The layers.
    #[must_use]
    pub fn layers(&self) -> &[StackLayer] {
        &self.layers
    }

    /// One integrator [`Problem`] per layer, borrowing the stack.
    ///
    /// Planar, each is the layer's lattice under its nominal stress. In a
    /// coaxial stack ([`Self::with_geometry`]) every cell additionally reads
    /// the drive of its sub-slab ([`Self::cell_drives`]) with its hazard
    /// weight ([`Self::cell_weights`]), so the path is
    /// [`integrator::Path::PerCellHazards`] (the module documentation, "Coaxial
    /// cylindrical shells").
    ///
    /// # Errors
    ///
    /// [`StackError::Integrator`] naming the layer.
    pub fn problems(&self) -> Result<Vec<Problem<'_>>, StackError> {
        self.layers
            .iter()
            .zip(&self.stresses)
            .zip(&self.laws)
            .enumerate()
            .map(|(layer, ((l, s), &law))| {
                let problem = Problem::new(l.lattice, self.rule, law, s);
                if self.radial.is_none() {
                    return problem.map_err(|error| StackError::Integrator { layer, error });
                }
                problem
                    .and_then(|p| p.with_cell_drives(&self.cell_drives[layer]))
                    .and_then(|p| p.with_cell_weights(&self.cell_weights[layer]))
                    .map_err(|error| StackError::Integrator { layer, error })
            })
            .collect()
    }

    /// The same layers on **one** lattice: the layers are stacked into a
    /// single lattice of the common cell size, cell layer `k` taking the
    /// drive of the layer that contains it (its field and, after
    /// [`Stack::with_injection`], its flux and energy). A defect cluster
    /// must then cross the whole stack, where [`run`] gives each layer its
    /// own lattice and takes the minimum. One rate law `law` serves every
    /// layer: the layers differ by their drives (design note
    /// `docs/design/m8-stacks.md`, section 11). The drives are the layers'
    /// nominal ones ([`Stack::drives`]): in a coaxial stack the shell means,
    /// not the sub-slab drives of [`Stack::problems`].
    ///
    /// # Errors
    ///
    /// [`StackError::LayersDiffer`] if a layer's cell size or lateral cell
    /// counts differ from layer 0's.
    pub fn one_lattice<'b>(
        &self,
        law: &'b dyn GenerationRate,
    ) -> Result<OneLattice<'b>, StackError> {
        let first = self.layers[0].lattice;
        let (nx, ny, _) = first.dims();
        let mut depth_drives = Vec::new();
        for (i, (l, d)) in self.layers.iter().zip(&self.drives).enumerate() {
            let (lx, ly, lz) = l.lattice.dims();
            if (lx, ly) != (nx, ny) || l.lattice.a0().value() != first.a0().value() {
                return Err(StackError::LayersDiffer { layer: i });
            }
            depth_drives.extend(std::iter::repeat_n(*d, lz as usize));
        }
        let depths = u32::try_from(depth_drives.len()).expect("depth cells fit u32");
        let lattice =
            Lattice::from_cells(nx, ny, depths, first.a0()).expect("a sum of valid layers");
        OneLattice::new(lattice, self.rule, law, &depth_drives, self.end_time)
    }
}

/// A film or stack on **one** lattice, the cells of cell layer `k` driven by
/// `depth_drives[k]` (layer 0 next to the electrode at the applied voltage).
///
/// Where [`Stack`] gives every layer its own lattice and takes the minimum
/// over layers, one lattice makes the breakdown path cross the whole film:
/// every cell generates at the rate its depth sets, through the per-cell
/// drive map of [`Problem::with_cell_drives`], and breakdown is the first
/// connected cluster of defects from one electrode to the other. A film cut
/// into more depth steps changes only the sampling of a smooth drive, not the
/// topology. Design: `docs/design/m8-stacks.md`, section 11.
pub struct OneLattice<'a> {
    lattice: Lattice,
    rule: NeighbourRule,
    law: &'a dyn GenerationRate,
    depth_drives: Vec<Drive>,
    cell_drives: Vec<Drive>,
    stress: ConstantUntil,
}

impl<'a> OneLattice<'a> {
    /// Sets up the one-lattice run. `depth_drives` has one drive per cell
    /// layer of `lattice`, in order from the electrode at the applied
    /// voltage; the first also fixes the stress (its temperature, and the
    /// entries the law reads). The stress ends at `end_time`
    /// (`f64::INFINITY` for no end).
    ///
    /// # Errors
    ///
    /// [`StackError::DepthCount`] if `depth_drives` is not as long as the
    /// lattice has cell layers.
    pub fn new(
        lattice: Lattice,
        rule: NeighbourRule,
        law: &'a dyn GenerationRate,
        depth_drives: &[Drive],
        end_time: f64,
    ) -> Result<Self, StackError> {
        let (nx, ny, nz) = lattice.dims();
        if depth_drives.len() != nz as usize {
            return Err(StackError::DepthCount {
                drives: depth_drives.len(),
                depths: nz,
            });
        }
        let plane = (nx * ny) as usize;
        let cell_drives = depth_drives
            .iter()
            .flat_map(|d| std::iter::repeat_n(*d, plane))
            .collect();
        Ok(Self {
            lattice,
            rule,
            law,
            depth_drives: depth_drives.to_vec(),
            cell_drives,
            stress: ConstantStress(depth_drives[0]).until(end_time),
        })
    }

    /// The lattice.
    #[must_use]
    pub const fn lattice(&self) -> &Lattice {
        &self.lattice
    }

    /// The drive of each cell layer.
    #[must_use]
    pub fn depth_drives(&self) -> &[Drive] {
        &self.depth_drives
    }

    /// The integrator [`Problem`], borrowing this setup.
    ///
    /// # Errors
    ///
    /// [`StackError::Integrator`] (layer 0) if the problem is refused.
    pub fn problem(&self) -> Result<Problem<'_>, StackError> {
        Problem::new(self.lattice, self.rule, self.law, &self.stress)
            .and_then(|p| p.with_cell_drives(&self.cell_drives))
            .map_err(|error| StackError::Integrator { layer: 0, error })
    }
}

/// The outcome of one one-lattice sample.
#[derive(Debug, Clone, PartialEq)]
pub struct OneLatticeSample {
    /// The integrator's result.
    pub result: SampleResult,
    /// Defect cells of the spanning cluster per cell layer (index 0 next to
    /// the electrode at the applied voltage), or `None` without breakdown.
    /// The spanning cluster is the connected set of defects that touches
    /// both electrodes at `t_BD`; it contains the completed path and any
    /// dead-end branches attached to it.
    pub path_depths: Option<Vec<u32>>,
}

/// The defect cells of the spanning cluster of `events` on `lattice`, counted
/// per cell layer. `None` if no defect cluster touches both electrodes.
#[must_use]
pub fn spanning_depths(
    lattice: &Lattice,
    rule: NeighbourRule,
    events: &[integrator::Event],
) -> Option<Vec<u32>> {
    let (_, _, nz) = lattice.dims();
    let mut defect = vec![false; lattice.cell_count() as usize];
    for e in events {
        defect[e.cell as usize] = true;
    }
    let mut seen = vec![false; defect.len()];
    let mut best: Option<Vec<u32>> = None;
    for e in events {
        let start = e.cell as usize;
        if seen[start] {
            continue;
        }
        let mut depths = vec![0_u32; nz as usize];
        let (mut top, mut bottom) = (false, false);
        let mut stack = vec![e.cell];
        seen[start] = true;
        while let Some(c) = stack.pop() {
            depths[lattice.coords(c).2 as usize] += 1;
            top |= lattice.touches_top(c);
            bottom |= lattice.touches_bottom(c);
            for n in lattice.neighbours(c, rule) {
                if defect[n as usize] && !seen[n as usize] {
                    seen[n as usize] = true;
                    stack.push(n);
                }
            }
        }
        if top && bottom {
            best = Some(depths);
        }
    }
    best
}

/// Runs sample `sample` of the run `seed` on a prepared one-lattice
/// `problem` ([`OneLattice::problem`]).
#[must_use]
pub fn run_one_lattice_sample(
    one: &OneLattice<'_>,
    problem: &Problem<'_>,
    seed: u64,
    sample: u32,
) -> OneLatticeSample {
    let (result, events) = integrator::run_sample_with_events(problem, seed, sample);
    let path_depths = result
        .t_bd
        .and_then(|_| spanning_depths(&one.lattice, one.rule, &events));
    OneLatticeSample {
        result,
        path_depths,
    }
}

/// Runs samples `first .. first + count` of the one-lattice model in
/// parallel; results are in sample order and bit-identical on any thread
/// count (each sample runs in one thread).
///
/// # Errors
///
/// [`StackError::Integrator`] from setting up, or
/// [`StackError::TooManySamples`].
pub fn run_one_lattice(
    one: &OneLattice<'_>,
    seed: u64,
    first: u32,
    count: u64,
) -> Result<Vec<OneLatticeSample>, StackError> {
    let problem = one.problem()?;
    run_samples(first, count, |s| {
        run_one_lattice_sample(one, &problem, seed, s)
    })
    .map_err(StackError::TooManySamples)
}

/// The outcome of one stack sample.
#[derive(Debug, Clone, PartialEq)]
pub struct StackSample {
    /// The sample index.
    pub sample: u32,
    /// `min_i t_BD,i` (s), or `None` if no layer broke down before the end
    /// of the stress (right-censored).
    pub t_bd: Option<f64>,
    /// The layer that broke down first (the lowest index on a tie).
    pub layer: Option<usize>,
    /// Each layer's own sample.
    pub layer_results: Vec<SampleResult>,
}

/// The seed layer `layer` runs the integrator under: `seed ^ mix64(layer)`.
/// Injective in `layer` for a fixed `seed`; `layer_seed(seed, 0) == seed`.
#[must_use]
pub const fn layer_seed(seed: u64, layer: usize) -> u64 {
    seed ^ crate::rng::mix64(layer as u64)
}

/// Combines per-layer results into the stack sample.
fn combine(sample: u32, layer_results: Vec<SampleResult>) -> StackSample {
    let mut best: Option<(usize, f64)> = None;
    for (i, r) in layer_results.iter().enumerate() {
        if let Some(t) = r.t_bd {
            if best.is_none_or(|(_, b)| t < b) {
                best = Some((i, t));
            }
        }
    }
    StackSample {
        sample,
        t_bd: best.map(|(_, t)| t),
        layer: best.map(|(i, _)| i),
        layer_results,
    }
}

/// Runs sample `sample` of the run `seed` on prepared `problems`
/// ([`Stack::problems`]).
#[must_use]
pub fn run_sample(problems: &[Problem<'_>], seed: u64, sample: u32) -> StackSample {
    combine(
        sample,
        problems
            .iter()
            .enumerate()
            .map(|(i, p)| integrator::run_sample(p, layer_seed(seed, i), sample))
            .collect(),
    )
}

/// Runs samples `first .. first + count` in parallel on prepared `problems`
/// ([`Stack::problems`]); results are in sample order and bit-identical on
/// any thread count (each sample is processed in one thread, as in
/// [`crate::integrator::run`]).
///
/// # Errors
///
/// [`StackError::TooManySamples`].
pub fn run_problems(
    problems: &[Problem<'_>],
    seed: u64,
    first: u32,
    count: u64,
) -> Result<Vec<StackSample>, StackError> {
    run_samples(first, count, |s| run_sample(problems, seed, s)).map_err(StackError::TooManySamples)
}

/// Runs samples `first .. first + count` in parallel; results are in sample
/// order and bit-identical on any thread count (each sample is processed in
/// one thread, as in [`crate::integrator::run`]). Prepares [`Stack::problems`]
/// and delegates to [`run_problems`].
///
/// # Errors
///
/// [`StackError::Integrator`] from setting up a layer, or
/// [`StackError::TooManySamples`].
pub fn run(
    stack: &Stack<'_>,
    seed: u64,
    first: u32,
    count: u64,
) -> Result<Vec<StackSample>, StackError> {
    let problems = stack.problems()?;
    run_problems(&problems, seed, first, count)
}

/// A population of stacks: every sample draws its thickness, area, edge
/// enhancement and extrinsic flag from [`PopulationSpec::draw`] (the same
/// draw [`crate::population::Population`] uses) and runs through the layered
/// weakest-link of [`run_sample`]. Composition only: design in
/// `docs/design/m8-stacks.md` (section 9).
///
/// # What a draw does to a layer
///
/// - **Thickness.** Every layer is scaled by `s = r (1 - tau [extrinsic])`.
///   The stack is at constant voltage, so each layer sees `E_i / s` at its
///   nominal voltage drop, exactly as the one-layer population does. For a
///   common scaling this is the solution of
///   [`fields::solve_stack_uncharged`] on the scaled thicknesses (the divider
///   `t_i / eps_i : t_j / eps_j` is unchanged by a common factor). It is
///   computed as `E_i / s` and not by a second solve so that a one-layer
///   population is bit-identical to `Population`, which a solve's different
///   rounding would break. A test checks the two agree to rounding.
/// - **Area, edge, roughness.** As in `Population::run_sample` (the same
///   `sample_lattice` and `cell_fields` code), the one drawn area ratio
///   applied to each layer's own lateral size. Each layer rounds to its own
///   whole number of cells, so the realised areas differ slightly between
///   layers: they are reported per layer in
///   [`StackPopulationSample::realised`].
/// - **Roughness stream.** Layer `i` draws its column thinning from the
///   roughness domain of [`layer_seed`]`(seed, i)`, so layer 0 keeps the
///   one-layer stream.
pub struct StackPopulation<'a> {
    spec: PopulationSpec,
    stack: Stack<'a>,
}

/// The lateral size one layer of a sample realised, after rounding the
/// drawn area to whole cells.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct LayerRealisation {
    /// Lateral cells per side.
    pub lateral_cells: u32,
    /// The realised area ratio `(n / n_0)^2` of the layer.
    pub area_ratio: f64,
}

/// One sample of a stack population.
#[derive(Debug, Clone, PartialEq)]
pub struct StackPopulationSample {
    /// The draws. `lateral_cells` and `area_ratio` are layer 0's realisation
    /// (those of the one layer, for a one-layer stack); every layer's is in
    /// [`StackPopulationSample::realised`].
    pub draw: SampleDraw,
    /// The realised lateral size of each layer.
    pub realised: Vec<LayerRealisation>,
    /// The layered result.
    pub stack: StackSample,
}

/// Why a stack population could not be set up or run.
#[derive(Debug, Clone, PartialEq)]
pub enum StackPopulationError {
    /// The spec, or a sample's area or lattice.
    Population(PopulationError),
    /// The stack or a layer's problem.
    Stack(StackError),
}

impl std::fmt::Display for StackPopulationError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Population(e) => write!(f, "{e}"),
            Self::Stack(e) => write!(f, "stack refused: {e:?}"),
        }
    }
}

impl std::error::Error for StackPopulationError {}

impl<'a> StackPopulation<'a> {
    /// Sets up a stack population: validates `spec` and solves the nominal
    /// stack as [`Stack::new`] does.
    ///
    /// # Errors
    ///
    /// [`StackPopulationError::Population`] from [`PopulationSpec::validate`];
    /// [`StackPopulationError::Stack`] from [`Stack::new`].
    pub fn new(
        spec: PopulationSpec,
        layers: &[StackLayer],
        rule: NeighbourRule,
        laws: &[&'a dyn GenerationRate],
        voltage: f64,
        temperature: f64,
        end_time: f64,
    ) -> Result<Self, StackPopulationError> {
        spec.validate().map_err(StackPopulationError::Population)?;
        let stack = Stack::new(layers, rule, laws, voltage, temperature, end_time)
            .map_err(StackPopulationError::Stack)?;
        Ok(Self { spec, stack })
    }

    /// The spec.
    #[must_use]
    pub const fn spec(&self) -> &PopulationSpec {
        &self.spec
    }

    /// The nominal stack.
    #[must_use]
    pub const fn stack(&self) -> &Stack<'a> {
        &self.stack
    }

    /// Runs sample `sample` of the run `seed`.
    ///
    /// # Errors
    ///
    /// [`StackPopulationError`]: a layer whose drawn area is below one cell
    /// ([`PopulationError::BelowOneCell`]), or a refused lattice or problem.
    pub fn run_sample(
        &self,
        seed: u64,
        sample: u32,
    ) -> Result<StackPopulationSample, StackPopulationError> {
        use StackPopulationError::{Population, Stack as StackErr};
        let mut draw = self.spec.draw(seed, sample);
        let thin = if draw.extrinsic {
            1.0 - self.spec.extrinsic_thinning
        } else {
            1.0
        };
        let scale = draw.thickness_ratio * thin;
        let local = self.spec.roughness > 0.0 || draw.edge_enhancement != 1.0;

        let n = self.stack.layers.len();
        let mut lattices = Vec::with_capacity(n);
        let mut stresses = Vec::with_capacity(n);
        let mut cell_fields = Vec::with_capacity(n);
        let mut realised = Vec::with_capacity(n);
        for (i, (layer, nominal)) in self.stack.layers.iter().zip(&self.stack.drives).enumerate() {
            let (lattice, cells, ratio) = sample_lattice(
                &layer.lattice,
                self.spec.area_spread,
                sample,
                draw.area_target,
            )
            .map_err(Population)?;
            let mut drive = *nominal;
            if scale != 1.0 {
                // scale > 0: validated spreads and tau < 1.
                drive.field = drive.field.map(|e| e / scale);
            }
            let stress = ConstantStress(drive).until(self.stack.end_time);
            cell_fields.push(local.then(|| {
                population::cell_fields(
                    &lattice,
                    drive.field.expect("a stack layer has a field"),
                    draw.edge_enhancement,
                    self.spec.roughness,
                    domain_seed(layer_seed(seed, i), DOMAIN_ROUGHNESS),
                    sample,
                )
            }));
            lattices.push(lattice);
            stresses.push(stress);
            realised.push(LayerRealisation {
                lateral_cells: cells,
                area_ratio: ratio,
            });
        }
        draw.lateral_cells = Some(realised[0].lateral_cells);
        draw.area_ratio = realised[0].area_ratio;

        let mut results = Vec::with_capacity(n);
        for (layer, (((lattice, stress), fields), &law)) in lattices
            .iter()
            .zip(&stresses)
            .zip(&cell_fields)
            .zip(&self.stack.laws)
            .enumerate()
        {
            let integrator = |error| StackErr(StackError::Integrator { layer, error });
            let mut problem =
                Problem::new(*lattice, self.stack.rule, law, stress).map_err(integrator)?;
            if let Some(f) = fields.as_deref() {
                problem = problem.with_fields(f).map_err(integrator)?;
            }
            results.push(integrator::run_sample(
                &problem,
                layer_seed(seed, layer),
                sample,
            ));
        }
        Ok(StackPopulationSample {
            draw,
            realised,
            stack: combine(sample, results),
        })
    }

    /// Runs samples `first .. first + count` in parallel; results are in
    /// sample order and bit-identical on any thread count (a sample, with
    /// all its layers, runs in one thread).
    ///
    /// # Errors
    ///
    /// The first error in sample order, or [`StackError::TooManySamples`].
    pub fn run(
        &self,
        seed: u64,
        first: u32,
        count: u64,
    ) -> Result<Vec<StackPopulationSample>, StackPopulationError> {
        run_samples(first, count, |s| self.run_sample(seed, s))
            .map_err(|e| StackPopulationError::Stack(StackError::TooManySamples(e)))?
            .into_iter()
            .collect()
    }
}

/// How often each layer broke down first, over a set of stack samples.
#[derive(Debug, Clone, PartialEq)]
pub struct LayerFractions {
    /// Samples in which layer `i` broke down first (lowest index on a tie).
    pub counts: Vec<u64>,
    /// `counts[i] / samples`: censored samples are in the denominator.
    pub of_samples: Vec<f64>,
    /// `counts[i] / broken_down`, or `None` for every layer when no sample
    /// broke down (the fraction is undefined, not zero).
    pub of_broken_down: Vec<Option<f64>>,
}

/// The fraction of samples in which each of `layers` layers broke down first.
/// `first` yields [`StackSample::layer`] of every sample (`None`: censored).
/// Works on [`run`] and [`StackPopulation::run`] results alike.
///
/// # Panics
///
/// If a yielded layer index is not below `layers`.
#[must_use]
pub fn layer_fractions(
    layers: usize,
    first: impl IntoIterator<Item = Option<usize>>,
) -> LayerFractions {
    let mut counts = vec![0_u64; layers];
    let mut samples = 0_u64;
    for f in first {
        samples += 1;
        if let Some(l) = f {
            counts[l] += 1;
        }
    }
    let broken: u64 = counts.iter().sum();
    LayerFractions {
        of_samples: counts
            .iter()
            .map(|&c| {
                if samples == 0 {
                    0.0
                } else {
                    c as f64 / samples as f64
                }
            })
            .collect(),
        of_broken_down: counts
            .iter()
            .map(|&c| (broken > 0).then(|| c as f64 / broken as f64))
            .collect(),
        counts,
    }
}

/// Failure fraction against time by mode for stack samples: the statistics
/// of [`population::failure_fractions`] over the stack's `t_BD`.
#[must_use]
pub fn failure_fractions(samples: &[StackPopulationSample], times: &[f64]) -> FailureFractions {
    population::failure_fractions_by(samples, times, |s| s.draw.extrinsic, |s| s.stack.t_bd)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::population::{Population, PopulationSpec};
    use crate::stack_validation::{lattice, power_law};
    use crate::testing::assert_identical_across_threads;

    fn full_spec() -> PopulationSpec {
        PopulationSpec {
            thickness_spread: 0.03,
            area_spread: 0.1,
            edge_spread: 0.1,
            roughness: 0.02,
            extrinsic_fraction: 0.3,
            extrinsic_thinning: 0.1,
        }
    }

    fn layer(lateral: u32, cells: u32, eps_r: f64) -> StackLayer {
        StackLayer {
            lattice: lattice(lateral, cells),
            eps_r,
        }
    }

    fn two_layers() -> [StackLayer; 2] {
        [layer(8, 1, 8.0), layer(8, 4, 4.0)]
    }

    #[test]
    fn one_layer_population_is_the_population_bit_for_bit() {
        let law = power_law();
        let layers = [layer(6, 4, 1.0)];
        let sp = StackPopulation::new(
            full_spec(),
            &layers,
            NeighbourRule::default(),
            &[&law],
            4.0,
            300.0,
            f64::INFINITY,
        )
        .unwrap();
        let e0 = sp.stack().layer_fields()[0];
        let drive = Drive::new(300.0)
            .with_field(e0)
            .with_voltage(e0 * layers[0].lattice.thickness().value());
        let pop = Population::new(
            full_spec(),
            layers[0].lattice,
            NeighbourRule::default(),
            &law,
            drive,
            f64::INFINITY,
        )
        .unwrap();
        let a = sp.run(5, 0, 64).unwrap();
        let b = pop.run(5, 0, 64).unwrap();
        assert!(a.iter().any(|s| s.draw.extrinsic));
        for (x, y) in a.iter().zip(&b) {
            assert_eq!(x.draw, y.draw);
            assert_eq!(x.stack.layer_results.len(), 1);
            assert_eq!(x.stack.layer_results[0], y.result);
            assert_eq!(
                x.stack.t_bd.map(f64::to_bits),
                y.result.t_bd.map(f64::to_bits)
            );
        }
    }

    #[test]
    fn zero_variation_is_the_stack_run_bit_for_bit() {
        let law = power_law();
        let layers = two_layers();
        let rule = NeighbourRule::default();
        let sp = StackPopulation::new(
            PopulationSpec::none(),
            &layers,
            rule,
            &[&law, &law],
            5.0,
            300.0,
            f64::INFINITY,
        )
        .unwrap();
        let plain = Stack::new(&layers, rule, &[&law, &law], 5.0, 300.0, f64::INFINITY).unwrap();
        let want = run(&plain, 3, 0, 48).unwrap();
        let got = sp.run(3, 0, 48).unwrap();
        for (g, w) in got.iter().zip(&want) {
            assert_eq!(&g.stack, w);
            assert_eq!(g.stack.t_bd.map(f64::to_bits), w.t_bd.map(f64::to_bits));
        }
    }

    #[test]
    fn thickness_scaling_is_the_solution_on_the_scaled_layers() {
        // Divide-by-scale (used by the runner) against a fresh solve on the
        // sample's scaled thicknesses: the divider does not move.
        let layers = two_layers();
        let spec = PopulationSpec {
            thickness_spread: 0.05,
            extrinsic_fraction: 0.5,
            extrinsic_thinning: 0.2,
            ..PopulationSpec::none()
        };
        let law = power_law();
        let sp = StackPopulation::new(
            spec,
            &layers,
            NeighbourRule::default(),
            &[&law, &law],
            5.0,
            300.0,
            f64::INFINITY,
        )
        .unwrap();
        let nominal = sp.stack().layer_fields().to_vec();
        let mut shifted = 0;
        for sample in 0..40 {
            let d = spec.draw(9, sample);
            let scale = d.thickness_ratio * if d.extrinsic { 0.8 } else { 1.0 };
            let fl: Vec<Layer> = layers
                .iter()
                .map(|l| Layer::new(l.lattice.thickness().value() * scale, l.eps_r))
                .collect();
            let solved = fields::solve_stack_uncharged(&fl, 5.0).unwrap();
            for (s, n) in solved.field.iter().zip(&nominal) {
                let want = n / scale;
                assert!((s - want).abs() <= 1e-12 * want, "{s} vs {want}");
            }
            // The divider between the layers is the nominal one.
            let ratio = solved.field[0] / solved.field[1];
            assert!((ratio - nominal[0] / nominal[1]).abs() <= 1e-12 * ratio);
            shifted += usize::from(scale != 1.0);
        }
        assert!(shifted > 30);
    }

    #[test]
    fn bit_identical_on_1_2_and_8_threads() {
        let law = power_law();
        let layers = two_layers();
        let sp = StackPopulation::new(
            full_spec(),
            &layers,
            NeighbourRule::default(),
            &[&law, &law],
            5.0,
            300.0,
            f64::INFINITY,
        )
        .unwrap();
        let bits = assert_identical_across_threads(&[1, 2, 8], || {
            sp.run(9, 0, 48)
                .unwrap()
                .iter()
                .map(|s| {
                    (
                        s.stack.t_bd.map(f64::to_bits),
                        s.stack.layer,
                        s.draw.extrinsic,
                        s.realised
                            .iter()
                            .map(|r| r.lateral_cells)
                            .collect::<Vec<_>>(),
                    )
                })
                .collect::<Vec<_>>()
        });
        assert_eq!(bits.len(), 48);
    }

    #[test]
    fn layers_round_their_own_area_and_a_one_cell_layer_stays_one_cell() {
        let law = power_law();
        let layers = [layer(1, 2, 8.0), layer(20, 3, 4.0)];
        let spec = PopulationSpec {
            area_spread: 0.1,
            extrinsic_fraction: 0.5,
            extrinsic_thinning: 0.1,
            ..PopulationSpec::none()
        };
        let sp = StackPopulation::new(
            spec,
            &layers,
            NeighbourRule::default(),
            &[&law, &law],
            5.0,
            300.0,
            f64::INFINITY,
        )
        .unwrap();
        let s = sp.run(4, 0, 40).unwrap();
        let mut wide = std::collections::HashSet::new();
        for x in &s {
            assert_eq!(x.realised[0].lateral_cells, 1);
            assert_eq!(x.realised[0].area_ratio, 1.0);
            wide.insert(x.realised[1].lateral_cells);
            let n = f64::from(x.realised[1].lateral_cells);
            assert_eq!(x.realised[1].area_ratio, (n / 20.0).powi(2));
        }
        assert!(wide.len() > 2);
        assert!(s.iter().any(|x| x.draw.extrinsic) && s.iter().any(|x| !x.draw.extrinsic));
        // A drawn area under half a cell is refused, not clamped.
        let one = lattice(1, 2);
        assert_eq!(
            population::sample_lattice(&one, 0.1, 7, 0.1).map(|r| r.1),
            Err(PopulationError::BelowOneCell { sample: 7 })
        );
    }

    #[test]
    fn failure_fractions_by_mode_over_the_stack() {
        let law = power_law();
        let layers = two_layers();
        let spec = PopulationSpec {
            extrinsic_fraction: 0.5,
            extrinsic_thinning: 0.3,
            ..PopulationSpec::none()
        };
        let sp = StackPopulation::new(
            spec,
            &layers,
            NeighbourRule::default(),
            &[&law, &law],
            5.0,
            300.0,
            f64::INFINITY,
        )
        .unwrap();
        let s = sp.run(6, 0, 200).unwrap();
        let tmax = s.iter().map(|x| x.stack.t_bd.unwrap()).fold(0.0, f64::max);
        let ff = failure_fractions(&s, &[0.0, tmax * 1.01]);
        assert_eq!(ff.combined, vec![Some(0.0), Some(1.0)]);
        assert_eq!(ff.intrinsic, vec![Some(0.0), Some(1.0)]);
        assert_eq!(ff.extrinsic, vec![Some(0.0), Some(1.0)]);
        assert_eq!(ff.intrinsic_count + ff.extrinsic_count, s.len());
        assert!(ff.extrinsic_count > 0 && ff.intrinsic_count > 0);
    }

    #[test]
    fn layer_fractions_count_censored_samples_in_the_denominator_only() {
        let f = layer_fractions(3, [Some(0), Some(2), None, Some(2)]);
        assert_eq!(f.counts, vec![1, 0, 2]);
        assert_eq!(f.of_samples, vec![0.25, 0.0, 0.5]);
        assert_eq!(
            f.of_broken_down,
            vec![Some(1.0 / 3.0), Some(0.0), Some(2.0 / 3.0)]
        );
        let none = layer_fractions(2, [None, None]);
        assert_eq!(none.of_samples, vec![0.0, 0.0]);
        assert_eq!(none.of_broken_down, vec![None, None]);
    }

    #[test]
    fn layer_zero_keeps_the_seed() {
        for seed in [0, 1, 0xdead_beef, u64::MAX] {
            assert_eq!(layer_seed(seed, 0), seed);
        }
    }

    #[test]
    fn distinct_layers_get_distinct_seeds() {
        for seed in [0, 1, u64::MAX, 0x1234_5678_9abc_def0] {
            let mut seen = std::collections::HashSet::new();
            for layer in 0..4096 {
                assert!(
                    seen.insert(layer_seed(seed, layer)),
                    "seed {seed} layer {layer}"
                );
            }
        }
    }

    // --- one lattice (#468) ---

    fn depth_drive(field: f64) -> Drive {
        Drive::new(300.0).with_field(field).with_voltage(1.0)
    }

    #[test]
    fn one_layer_on_one_lattice_is_the_plain_run_bit_for_bit() {
        let law = power_law();
        let layers = [layer(6, 4, 1.0)];
        let st = Stack::new(
            &layers,
            NeighbourRule::default(),
            &[&law],
            4.0,
            300.0,
            f64::INFINITY,
        )
        .unwrap();
        let one = st.one_lattice(&law).unwrap();
        let got = run_one_lattice(&one, 7, 0, 32).unwrap();
        let want = run(&st, 7, 0, 32).unwrap();
        assert!(want.iter().any(|w| w.t_bd.is_some()));
        for (g, w) in got.iter().zip(&want) {
            assert_eq!(g.result, w.layer_results[0]);
        }
    }

    #[test]
    fn equal_layers_on_one_lattice_are_one_film_of_the_total_thickness() {
        // Same permittivity: one field everywhere, a uniform drive map. The
        // two-layer and one-layer field solves differ by rounding (~1e-13),
        // so the times agree to that and every defect count and path is the
        // same; bit identity of equal drives is the next test.
        let law = power_law();
        let rule = NeighbourRule::default();
        let two = [layer(6, 2, 4.0), layer(6, 3, 4.0)];
        let st2 = Stack::new(&two, rule, &[&law, &law], 5.0, 300.0, f64::INFINITY).unwrap();
        let one = [layer(6, 5, 4.0)];
        let st1 = Stack::new(&one, rule, &[&law], 5.0, 300.0, f64::INFINITY).unwrap();
        let a = run_one_lattice(&st2.one_lattice(&law).unwrap(), 11, 0, 32).unwrap();
        let b = run_one_lattice(&st1.one_lattice(&law).unwrap(), 11, 0, 32).unwrap();
        for (x, y) in a.iter().zip(&b) {
            let (tx, ty) = (x.result.t_bd.unwrap(), y.result.t_bd.unwrap());
            assert!((tx - ty).abs() <= 1e-9 * ty, "{tx} vs {ty}");
            assert_eq!(x.result.defects, y.result.defects);
            assert_eq!(x.result.last_defect, y.result.last_defect);
            assert_eq!(x.path_depths, y.path_depths);
        }
    }

    #[test]
    fn graded_start_equal_to_end_is_the_uniform_film() {
        // A film cut into depth steps whose drives are all the same.
        let law = power_law();
        let rule = NeighbourRule::default();
        let d = depth_drive(1.0e9);
        let steps = OneLattice::new(lattice(6, 6), rule, &law, &[d; 6], f64::INFINITY).unwrap();
        let whole = OneLattice::new(lattice(6, 6), rule, &law, &[d; 6], f64::INFINITY).unwrap();
        let stress = ConstantStress(d).until(f64::INFINITY);
        let plain = Problem::new(lattice(6, 6), rule, &law, &stress).unwrap();
        let a = run_one_lattice(&steps, 3, 0, 24).unwrap();
        let b = run_one_lattice(&whole, 3, 0, 24).unwrap();
        for (x, y) in a.iter().zip(&b) {
            assert_eq!(x, y);
            assert_eq!(x.result, integrator::run_sample(&plain, 3, x.result.sample));
        }
    }

    #[test]
    fn unequal_depths_take_the_per_cell_path_and_cross_the_whole_film() {
        let law = power_law();
        let rule = NeighbourRule::default();
        let one = OneLattice::new(
            lattice(6, 4),
            rule,
            &law,
            &[
                depth_drive(2.0e9),
                depth_drive(1.0e9),
                depth_drive(1.0e9),
                depth_drive(2.0e9),
            ],
            f64::INFINITY,
        )
        .unwrap();
        let problem = one.problem().unwrap();
        assert!(format!("{problem:?}").contains("PerCellHazards"));
        let runs = run_one_lattice(&one, 5, 0, 16).unwrap();
        for r in &runs {
            let depths = r
                .path_depths
                .as_ref()
                .expect("an infinite stress breaks down");
            // The cluster touches both electrodes, so it has a cell in every
            // cell layer.
            assert_eq!(depths.len(), 4);
            assert!(depths.iter().all(|&n| n >= 1), "{depths:?}");
        }
    }

    #[test]
    fn a_layer_with_zero_rate_blocks_the_one_lattice() {
        // Rate zero in all but one layer: no path can cross the film, so the
        // one-lattice run never breaks down, while the layer on its own does.
        let law = power_law();
        let rule = NeighbourRule::default();
        let one = OneLattice::new(
            lattice(6, 4),
            rule,
            &law,
            &[
                depth_drive(1.0e9),
                depth_drive(0.0),
                depth_drive(0.0),
                depth_drive(0.0),
            ],
            f64::INFINITY,
        )
        .unwrap();
        let runs = run_one_lattice(&one, 5, 0, 8).unwrap();
        assert!(runs.iter().all(|r| r.result.t_bd.is_none()));
        let stress = ConstantStress(depth_drive(1.0e9)).until(f64::INFINITY);
        let alone = Problem::new(lattice(6, 1), rule, &law, &stress).unwrap();
        assert!(integrator::run_sample(&alone, 5, 0).t_bd.is_some());
    }

    #[test]
    fn one_lattice_is_identical_across_thread_counts() {
        let law = power_law();
        let st = Stack::new(
            &two_layers(),
            NeighbourRule::default(),
            &[&law, &law],
            5.0,
            300.0,
            f64::INFINITY,
        )
        .unwrap();
        let one = st.one_lattice(&law).unwrap();
        crate::testing::assert_identical_across_threads(&[1, 2], || {
            run_one_lattice(&one, 9, 0, 24)
                .unwrap()
                .iter()
                .map(|s| (s.result.t_bd.map(f64::to_bits), s.path_depths.clone()))
                .collect::<Vec<_>>()
        });
    }

    #[test]
    fn one_lattice_refuses_layers_of_another_size() {
        let law = power_law();
        let layers = [layer(6, 2, 4.0), layer(8, 2, 4.0)];
        let st = Stack::new(
            &layers,
            NeighbourRule::default(),
            &[&law, &law],
            5.0,
            300.0,
            f64::INFINITY,
        )
        .unwrap();
        assert!(matches!(
            st.one_lattice(&law),
            Err(StackError::LayersDiffer { layer: 1 })
        ));
        assert!(matches!(
            OneLattice::new(
                lattice(6, 3),
                NeighbourRule::default(),
                &law,
                &[depth_drive(1.0e9)],
                f64::INFINITY
            ),
            Err(StackError::DepthCount {
                drives: 1,
                depths: 3
            })
        ));
    }

    #[test]
    fn spanning_cluster_is_counted_per_depth() {
        use crate::integrator::Event;
        let lat = lattice(2, 3);
        let rule = NeighbourRule::default();
        let at = |x, y, z| Event {
            time: 0.0,
            cell: lat.index(x, y, z).unwrap(),
        };
        // A column through (0,0) and a stray defect at (1,1,1) not attached
        // to it under face adjacency.
        let ev = [at(0, 0, 0), at(0, 0, 1), at(1, 1, 1), at(0, 0, 2)];
        assert_eq!(spanning_depths(&lat, rule, &ev), Some(vec![1, 1, 1]));
        // Without the bottom cell nothing spans.
        assert_eq!(spanning_depths(&lat, rule, &ev[..2]), None);
    }

    #[test]
    fn one_lattice_time_follows_the_slower_layer_independent_layers_the_faster() {
        // Rate ratio 100 between two 4-cell layers (rate ~ E^4, so a field
        // ratio of 100^(1/4)). The one-lattice path must cross both layers, so
        // its median is the slow layer's alone; the weakest-link minimum is the
        // fast layer's. Measured against single-layer runs of each.
        let law = power_law();
        let rule = NeighbourRule::default();
        let (e_fast, e_slow) = (1.0e9 * 100_f64.powf(0.25), 1.0e9);
        let median = |t: Vec<Option<f64>>| {
            let mut v: Vec<f64> = t.into_iter().map(|x| x.expect("breaks down")).collect();
            v.sort_by(f64::total_cmp);
            v[v.len() / 2]
        };
        let single = |e: f64| {
            let stress = ConstantStress(depth_drive(e)).until(f64::INFINITY);
            let p = Problem::new(lattice(6, 4), rule, &law, &stress).unwrap();
            median(
                (0..64)
                    .map(|s| integrator::run_sample(&p, 1, s).t_bd)
                    .collect(),
            )
        };
        let (t_fast, t_slow) = (single(e_fast), single(e_slow));
        assert!((t_slow / t_fast - 100.0).abs() < 25.0, "{t_slow} {t_fast}");
        let drives: Vec<Drive> = (0..8)
            .map(|k| depth_drive(if k < 4 { e_fast } else { e_slow }))
            .collect();
        let one = OneLattice::new(lattice(6, 8), rule, &law, &drives, f64::INFINITY).unwrap();
        let t_one = median(
            run_one_lattice(&one, 1, 0, 64)
                .unwrap()
                .iter()
                .map(|r| r.result.t_bd)
                .collect(),
        );
        // At least the slow layer's time, and within a quarter above it.
        assert!(
            t_one >= 0.9 * t_slow && t_one <= 1.25 * t_slow,
            "{t_one} {t_slow}"
        );
        assert!(t_one > 10.0 * t_fast);
    }

    #[test]
    fn cell_drive_maps_are_checked() {
        use crate::kinetics::injection_energy::InjectionEnergy;
        let law = power_law();
        let rule = NeighbourRule::default();
        let lat = lattice(2, 2);
        let d = depth_drive(1.0e9);
        let stress = ConstantStress(d).until(f64::INFINITY);
        let base = || Problem::new(lat, rule, &law, &stress).unwrap();
        let eight = [d; 8];
        assert_eq!(
            base().with_cell_drives(&eight[..3]).unwrap_err(),
            IntegratorError::CellDriveCount {
                expected: 8,
                found: 3
            }
        );
        let mut bad = eight;
        bad[5].field = Some(f64::NAN);
        assert_eq!(
            base().with_cell_drives(&bad).unwrap_err(),
            IntegratorError::BadCellDrive { cell: 5 }
        );
        let mut mixed = eight;
        mixed[2].injected_flux = Some(1.0);
        assert_eq!(
            base().with_cell_drives(&mixed).unwrap_err(),
            IntegratorError::CellDriveEntries { cell: 2 }
        );
        let fields = [Some(1.0e9); 8];
        assert_eq!(
            base()
                .with_fields(&fields)
                .unwrap()
                .with_cell_drives(&eight)
                .unwrap_err(),
            IntegratorError::CellDrivesWithFields
        );
        assert_eq!(
            base()
                .with_cell_drives(&eight)
                .unwrap()
                .with_fields(&fields)
                .unwrap_err(),
            IntegratorError::CellDrivesWithFields
        );
        // A law that reads a flux and an energy takes a map that carries them.
        let inj = InjectionEnergy::new();
        let with_flux = Drive::new(300.0)
            .with_injected_flux(1.0e19)
            .with_carrier_energy(2.0 * 1.602_176_634e-19);
        let st = ConstantStress(with_flux).until(f64::INFINITY);
        let p = Problem::new(lat, rule, &inj, &st).unwrap();
        assert!(p.with_cell_drives(&[with_flux; 8]).is_ok());
    }

    #[test]
    fn run_problems_matches_run_bit_for_bit_and_checks_sample_range() {
        let law = power_law();
        let layers = two_layers();
        let rule = NeighbourRule::default();
        for end in [f64::INFINITY, 0.25] {
            let stack = Stack::new(&layers, rule, &[&law, &law], 5.0, 300.0, end).unwrap();
            let problems = stack.problems().unwrap();
            for first in [0, u32::MAX - 15] {
                let got = run_problems(&problems, 7, first, 16).unwrap();
                let want = run(&stack, 7, first, 16).unwrap();
                assert_eq!(got.len(), want.len());
                for (g, w) in got.iter().zip(&want) {
                    assert_eq!(g, w);
                    assert_eq!(g.t_bd.map(f64::to_bits), w.t_bd.map(f64::to_bits));
                    for (gl, wl) in g.layer_results.iter().zip(&w.layer_results) {
                        assert_eq!(gl.t_bd.map(f64::to_bits), wl.t_bd.map(f64::to_bits));
                    }
                }
            }
            assert_eq!(
                run_problems(&problems, 7, u32::MAX, 2),
                Err(StackError::TooManySamples(TooManySamples {
                    first: u32::MAX,
                    count: 2,
                }))
            );
        }
    }
}
