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
//! in the layer fields. [`OneLattice`] ([`Stack::one_lattice`]) reads the
//! sub-slab drives and the hazard weights too, one per cell layer of the
//! shared lattice in layer order, so the percolation path crosses the
//! shells at their local drives.
//!
//! **The per-cell maps are built on first use.** [`Stack::cell_drives`] and
//! [`Stack::cell_weights`] are one cache, filled by the first reader from the
//! radial solution and the nominal drives of the moment and dropped by every
//! builder that changes either ([`Stack::with_geometry`],
//! [`Stack::with_injection`], [`Stack::with_conduction`]), so a stack whose
//! maps were read gets fresh ones after a builder runs. A conduction run
//! never builds the maps of the geometry solve it replaces unread;
//! [`Stack::one_lattice`] reads the sub-slabs themselves and builds nothing.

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
use std::sync::OnceLock;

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
    /// The number of per-depth drives ([`OneLattice::new`]) or of per-depth
    /// hazard weights ([`OneLattice::with_depth_weights`]) is not the number
    /// of cell layers of the shared lattice.
    DepthCount {
        /// Drives or weights given.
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

/// The per-cell maps of a coaxial stack ([`Stack::cell_drives`],
/// [`Stack::cell_weights`]): per layer, one entry per lattice cell in lattice
/// order.
#[derive(Default)]
struct CellMaps {
    drives: Vec<Vec<Drive>>,
    weights: Vec<Vec<f64>>,
}

/// One cell layer of a shell of a coaxial stack, between two radial depths:
/// the drive of its cells and their hazard weight (the module documentation,
/// "Coaxial cylindrical shells").
#[derive(Debug, Clone, Copy)]
struct SubSlab {
    /// The drive of every cell of the sub-slab: the local field at its
    /// mid-depth and the drop across it, as magnitudes, and the layer's
    /// other entries.
    drive: Drive,
    /// The cylindrical volume ratio of the sub-slab to a planar slab of the
    /// same reference face area.
    weight: f64,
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
    /// The per-cell maps of a coaxial stack ([`Stack::cell_drives`],
    /// [`Stack::cell_weights`]), built on first read from the radial
    /// solution and the nominal drives and dropped by every builder that
    /// changes either; empty for a planar stack.
    cell_maps: OnceLock<CellMaps>,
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
            cell_maps: OnceLock::new(),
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
    /// [`Stack::layer_fields`] stays signed, the shell means. The per-cell
    /// maps are built when they are first read, not here.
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
        self.drop_cell_maps();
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
    ///
    /// The maps are built on the first read, from the radial solution and
    /// the nominal drives of the moment, and kept until a builder changes
    /// either; a later read builds them again.
    #[must_use]
    pub fn cell_drives(&self) -> &[Vec<Drive>] {
        &self.cell_maps().drives
    }

    /// Per layer, the hazard weight of every lattice cell in lattice order:
    /// the cylindrical volume ratio of its sub-slab to a planar slab of the
    /// same reference face area at the inner electrode. Empty for a planar
    /// stack. Built and kept with [`Self::cell_drives`].
    #[must_use]
    pub fn cell_weights(&self) -> &[Vec<f64>] {
        &self.cell_maps().weights
    }

    /// Fixes each layer's stress from its drive.
    fn restress(&mut self) {
        self.stresses = self
            .drives
            .iter()
            .map(|&d| ConstantStress(d).until(self.end_time))
            .collect();
    }

    /// The per-cell maps, built on first use ([`Self::expand_sub_slabs`]).
    fn cell_maps(&self) -> &CellMaps {
        self.cell_maps.get_or_init(|| self.expand_sub_slabs())
    }

    /// Drops the per-cell maps, so that the next read builds them from the
    /// radial solution and the nominal drives of the moment. Run by every
    /// builder that changes either.
    fn drop_cell_maps(&mut self) {
        self.cell_maps.take();
    }

    /// The sub-slabs of a coaxial stack in depth order, one per cell layer of
    /// each layer: the drive of the sub-slab's cells and their hazard weight.
    /// Nothing for a planar stack.
    fn sub_slabs(&self) -> impl Iterator<Item = SubSlab> + '_ {
        self.radial.iter().flat_map(|sol| {
            let total = sol.total_thickness();
            self.layers
                .iter()
                .zip(&self.drives)
                .scan(0.0_f64, |start, (l, nominal)| {
                    let from = *start;
                    *start += l.lattice.thickness().value();
                    Some((from, l, nominal))
                })
                .flat_map(move |(start, l, nominal)| {
                    let (_, _, nz) = l.lattice.dims();
                    let a0 = l.lattice.a0().value();
                    let outer = (start + l.lattice.thickness().value()).min(total);
                    (0..nz).map(move |k| {
                        let lo = (start + f64::from(k) * a0).min(total);
                        let hi = if k + 1 == nz {
                            outer
                        } else {
                            start + f64::from(k + 1) * a0
                        };
                        // Within the solution's stack: a user layer's running
                        // depth and a graded conduction stack's boundaries may
                        // differ by rounding.
                        let hi = hi.clamp(lo, total);
                        SubSlab {
                            drive: Drive {
                                field: Some(
                                    sol.field_at_depth(0.5 * (lo + hi))
                                        .expect("a sub-slab of the stack")
                                        .abs(),
                                ),
                                voltage: Some(
                                    sol.voltage_drop_between(lo, hi)
                                        .expect("a sub-slab of the stack")
                                        .abs(),
                                ),
                                ..*nominal
                            },
                            weight: sol
                                .volume_ratio_between(lo, hi)
                                .expect("a sub-slab of the stack"),
                        }
                    })
                })
        })
    }

    /// The per-cell maps of a coaxial stack: each sub-slab's drive and weight
    /// ([`Self::sub_slabs`]) on every cell of its cell layer, per layer in
    /// lattice order; empty for a planar stack.
    fn expand_sub_slabs(&self) -> CellMaps {
        if self.radial.is_none() {
            return CellMaps::default();
        }
        let mut maps = CellMaps {
            drives: Vec::with_capacity(self.layers.len()),
            weights: Vec::with_capacity(self.layers.len()),
        };
        let mut slabs = self.sub_slabs();
        for l in &self.layers {
            let (nx, ny, nz) = l.lattice.dims();
            let plane = (nx * ny) as usize;
            let mut drives = Vec::with_capacity(plane * nz as usize);
            let mut weights = Vec::with_capacity(plane * nz as usize);
            for _ in 0..nz {
                // One sub-slab per cell layer of the stack.
                let SubSlab { drive, weight } = slabs.next().expect("a sub-slab per cell layer");
                drives.extend(std::iter::repeat_n(drive, plane));
                weights.extend(std::iter::repeat_n(weight, plane));
            }
            maps.drives.push(drives);
            maps.weights.push(weights);
        }
        maps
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
        self.drop_cell_maps();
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
        self.drop_cell_maps();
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
                    .and_then(|p| p.with_cell_drives(&self.cell_drives()[layer]))
                    .and_then(|p| p.with_cell_weights(&self.cell_weights()[layer]))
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
    /// `docs/design/m8-stacks.md`, section 11).
    ///
    /// Planar, the drives are the layers' nominal ones ([`Stack::drives`]),
    /// uniform across each layer. In a coaxial stack ([`Self::with_geometry`])
    /// cell layer `k` of a layer takes the drive of its sub-slab instead
    /// (the module documentation, "Coaxial cylindrical shells"): the local
    /// field, the drop across the sub-slab and the layer's other entries,
    /// with the sub-slab's hazard weight ([`Self::cell_weights`]) on every
    /// cell of the shared cell layer. The sub-slabs are read directly, one
    /// per cell layer; the per-cell maps of [`Self::cell_drives`] are not
    /// built for it. They are forwarded in layer order, which is the shared
    /// lattice's cell order, and the run is on
    /// [`integrator::Path::PerCellHazards`].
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
        for (i, l) in self.layers.iter().enumerate() {
            let (lx, ly, _) = l.lattice.dims();
            if (lx, ly) != (nx, ny) || l.lattice.a0().value() != first.a0().value() {
                return Err(StackError::LayersDiffer { layer: i });
            }
        }
        let (depth_drives, depth_weights): (Vec<Drive>, Vec<f64>) = if self.radial.is_none() {
            // The layers' nominal drives, one per cell layer; no map.
            let drives = self
                .layers
                .iter()
                .zip(&self.drives)
                .flat_map(|(l, &d)| std::iter::repeat_n(d, l.lattice.dims().2 as usize))
                .collect();
            (drives, Vec::new())
        } else {
            // One sub-slab per cell layer: the layers' cell layers in layer
            // order are those of the shared lattice.
            self.sub_slabs().map(|s| (s.drive, s.weight)).unzip()
        };
        let depths = u32::try_from(depth_drives.len()).expect("depth cells fit u32");
        let lattice =
            Lattice::from_cells(nx, ny, depths, first.a0()).expect("a sum of valid layers");
        let one = OneLattice::new(lattice, self.rule, law, &depth_drives, self.end_time)?;
        if depth_weights.is_empty() {
            return Ok(one);
        }
        one.with_depth_weights(&depth_weights)
    }
}

/// A film or stack on **one** lattice, the cells of cell layer `k` driven by
/// `depth_drives[k]` (layer 0 next to the electrode at the applied voltage)
/// and, after [`OneLattice::with_depth_weights`], generating at a rate
/// `depth_weights[k]` times the rate at that drive.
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
    /// One weight per cell layer ([`OneLattice::with_depth_weights`]);
    /// `None` without a map.
    depth_weights: Option<Vec<f64>>,
    /// The same over every cell in lattice order
    /// ([`Problem::with_cell_weights`]); `None` without a map.
    cell_weights: Option<Vec<f64>>,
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
            depth_weights: None,
            cell_weights: None,
            stress: ConstantStress(depth_drives[0]).until(end_time),
        })
    }

    /// The same setup with a hazard weight per cell layer
    /// ([`Problem::with_cell_weights`]): a cell of cell layer `k` generates
    /// at `depth_weights[k]` times the rate at its drive, the cell's own or
    /// the stress's. `depth_weights` has one weight per cell layer, in the
    /// order of `depth_drives`, and is expanded over the lateral plane once,
    /// here: the integrator reads one weight per lattice cell. A map that is
    /// all `1` is no map. [`Stack::one_lattice`] sets the shell-volume
    /// weights of a coaxial stack.
    ///
    /// # Errors
    ///
    /// [`StackError::DepthCount`] if `depth_weights` is not as long as the
    /// lattice has cell layers. A weight that is not finite and positive is
    /// refused by [`Self::problem`], as [`Problem::with_cell_weights`] refuses it.
    pub fn with_depth_weights(mut self, depth_weights: &[f64]) -> Result<Self, StackError> {
        let (nx, ny, nz) = self.lattice.dims();
        if depth_weights.len() != nz as usize {
            return Err(StackError::DepthCount {
                drives: depth_weights.len(),
                depths: nz,
            });
        }
        let plane = (nx * ny) as usize;
        self.cell_weights = Some(
            depth_weights
                .iter()
                .flat_map(|&w| std::iter::repeat_n(w, plane))
                .collect(),
        );
        self.depth_weights = Some(depth_weights.to_vec());
        Ok(self)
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

    /// The hazard weight of each cell layer ([`Self::with_depth_weights`]);
    /// `None` without a map.
    #[must_use]
    pub fn depth_weights(&self) -> Option<&[f64]> {
        self.depth_weights.as_deref()
    }

    /// The hazard weight of every lattice cell in lattice order, each cell
    /// layer's over its whole plane; `None` without a map.
    #[must_use]
    pub fn cell_weights(&self) -> Option<&[f64]> {
        self.cell_weights.as_deref()
    }

    /// The integrator [`Problem`], borrowing this setup: the cells read
    /// their drives ([`Problem::with_cell_drives`]) and, with a map, their
    /// weights ([`Problem::with_cell_weights`]).
    ///
    /// # Errors
    ///
    /// [`StackError::Integrator`] (layer 0) if the problem is refused.
    pub fn problem(&self) -> Result<Problem<'_>, StackError> {
        let problem = Problem::new(self.lattice, self.rule, self.law, &self.stress)
            .and_then(|p| p.with_cell_drives(&self.cell_drives));
        let Some(weights) = &self.cell_weights else {
            return problem.map_err(|error| StackError::Integrator { layer: 0, error });
        };
        problem
            .and_then(|p| p.with_cell_weights(weights))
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
    use crate::parameter::Parameter;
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
        let runs = |one: &OneLattice<'_>| {
            run_one_lattice(one, 9, 0, 24)
                .unwrap()
                .iter()
                .map(|s| (s.result.t_bd.map(f64::to_bits), s.path_depths.clone()))
                .collect::<Vec<_>>()
        };
        // The planar stack, bit for bit on 1, 2 and 8 threads.
        let planar = crate::testing::assert_identical_across_threads(&[1, 2, 8], || runs(&one));
        assert!(planar.iter().all(|s| s.0.is_some()));
        // The same stack on a curved shell, with its weight map.
        let curved = st
            .with_geometry(coaxial(6.0e-9))
            .unwrap()
            .one_lattice(&law)
            .unwrap();
        assert!(curved.depth_weights().is_some());
        let bent = crate::testing::assert_identical_across_threads(&[1, 2, 8], || runs(&curved));
        assert!(bent.iter().all(|s| s.0.is_some()));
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
        // Coaxial too, before any sub-slab is read.
        assert!(matches!(
            st.with_geometry(coaxial(6.0e-9)).unwrap().one_lattice(&law),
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

    // --- coaxial stacks on one lattice (#775) ---

    fn coaxial(r_inner: f64) -> Geometry {
        Geometry::coaxial_cylindrical(Parameter::assumed(r_inner, "m"))
    }

    /// From the closed forms of the radial solve (design note section 14):
    /// per layer, per cell layer, the field at the mid-radius, the drop
    /// across the sub-slab and its volume ratio to a planar slab.
    fn sub_slabs(layers: &[StackLayer], r_inner: f64, v: f64) -> Vec<Vec<(f64, f64, f64)>> {
        let mut r = r_inner;
        let mut s = 0.0;
        for l in layers {
            let t = l.lattice.thickness().value();
            s += (t / r).ln_1p() / l.eps_r;
            r += t;
        }
        let a0 = layers[0].lattice.a0().value();
        let mut depth = 0.0;
        layers
            .iter()
            .map(|l| {
                let (_, _, nz) = l.lattice.dims();
                let out = (0..nz)
                    .map(|k| {
                        let lo = depth + f64::from(k) * a0;
                        let hi = if k + 1 == nz {
                            depth + l.lattice.thickness().value()
                        } else {
                            lo + a0
                        };
                        let (r_lo, r_hi) = (r_inner + lo, r_inner + hi);
                        (
                            v / (l.eps_r * 0.5 * (r_lo + r_hi) * s),
                            v * ((r_hi - r_lo) / r_lo).ln_1p() / l.eps_r / s,
                            (r_lo + r_hi) / (2.0 * r_inner),
                        )
                    })
                    .collect();
                depth += l.lattice.thickness().value();
                out
            })
            .collect()
    }

    fn median(times: &[Option<f64>]) -> f64 {
        let mut t: Vec<f64> = times.iter().map(|x| x.expect("breaks down")).collect();
        t.sort_by(f64::total_cmp);
        t[t.len() / 2]
    }

    fn mean(times: &[Option<f64>]) -> f64 {
        times.iter().map(|x| x.expect("breaks down")).sum::<f64>() / times.len() as f64
    }

    /// One 4 nm shell of four 1 nm cell layers on a `6 x 6` plane at 5 V,
    /// permittivity 4: the field-sensitive fixture of the one-lattice runs
    /// on a curved shell.
    fn film<'a>(law: &'a dyn GenerationRate, end_time: f64) -> Stack<'a> {
        Stack::new(
            &[layer(6, 4, 4.0)],
            NeighbourRule::default(),
            &[law],
            5.0,
            300.0,
            end_time,
        )
        .unwrap()
    }

    /// The `t_BD` of samples `0 .. count` of a one-lattice run.
    fn times(one: &OneLattice<'_>, seed: u64, count: u64) -> Vec<Option<f64>> {
        run_one_lattice(one, seed, 0, count)
            .unwrap()
            .iter()
            .map(|s| s.result.t_bd)
            .collect()
    }

    #[test]
    fn one_lattice_of_a_coaxial_stack_takes_the_sub_slab_drives_and_weights_in_layer_order() {
        // Two shells of 3 and 2 cells around 10 nm on a 3 x 3 plane, with
        // injection entries: the shared lattice has five cell layers in
        // layer order, every cell of a cell layer with its sub-slab's
        // complete drive and hazard weight.
        let law = power_law();
        let (v, r_inner) = (5.0, 10.0e-9);
        let energies = [3.0e-19, 4.0e-19];
        let layers = [layer(3, 3, 4.0), layer(3, 2, 8.0)];
        let laws: [&dyn GenerationRate; 2] = [&law, &law];
        let st = Stack::new(
            &layers,
            NeighbourRule::default(),
            &laws,
            v,
            300.0,
            f64::INFINITY,
        )
        .unwrap()
        .with_geometry(coaxial(r_inner))
        .unwrap()
        .with_injection(1.0e18, &energies)
        .unwrap();
        let one = st.one_lattice(&law).unwrap();
        let (nx, ny, nz) = one.lattice().dims();
        assert_eq!((nx, ny, nz), (3, 3, 5));
        assert_eq!(one.lattice().a0(), layers[0].lattice.a0());
        assert_eq!(one.depth_drives().len(), nz as usize);
        let weights = one.depth_weights().expect("a coaxial stack has weights");
        let cells = one.cell_weights().expect("a coaxial stack has weights");
        assert_eq!(weights.len(), nz as usize);
        assert_eq!(cells.len(), (nx * ny * nz) as usize);
        let want = sub_slabs(&layers, r_inner, v);
        let mut first = 0;
        let mut representative = 0.0;
        let mut want_representative = 0.0;
        for (i, (l, slabs)) in layers.iter().zip(&want).enumerate() {
            for (k, &(field, drop, weight)) in slabs.iter().enumerate() {
                let z = first + k;
                let d = one.depth_drives()[z];
                assert!(
                    (d.field.unwrap() - field).abs() <= 1e-12 * field,
                    "layer {i}, cell layer {k}: {d:?} vs {field:e}"
                );
                assert!(
                    (d.voltage.unwrap() - drop).abs() <= 1e-12 * drop,
                    "layer {i}, cell layer {k}: {d:?} vs {drop:e}"
                );
                assert!(
                    (weights[z] - weight).abs() <= 1e-14 * weight,
                    "layer {i}, cell layer {k}: {} vs {weight:e}",
                    weights[z]
                );
                // The layer's other entries come along.
                assert_eq!(d.temperature, 300.0);
                assert_eq!(d.injected_flux, Some(1.0e18));
                assert_eq!(d.carrier_energy, Some(energies[i]));
                // Forwarded from the stack's own maps, the first cell of the
                // cell layer in lattice order.
                let c = l.lattice.index(0, 0, k as u32).unwrap() as usize;
                assert_eq!(d, st.cell_drives()[i][c]);
                assert_eq!(weights[z], st.cell_weights()[i][c]);
                // Expanded over the whole plane of the shared cell layer.
                for y in 0..ny {
                    for x in 0..nx {
                        let c = one.lattice().index(x, y, z as u32).unwrap() as usize;
                        assert_eq!(cells[c], weights[z]);
                    }
                }
                let c = one.lattice().index(0, 0, z as u32).unwrap() as usize;
                representative += cells[c];
                want_representative += weight;
            }
            // Within a shell at fixed permittivity the field falls as 1 / r
            // and the weight grows with the depth.
            for p in slabs.windows(2) {
                assert!(p[0].0 > p[1].0 && p[0].2 < p[1].2, "{p:?}");
            }
            first += slabs.len();
        }
        // Across the permittivity interface each shell reads its own
        // permittivity: the field ratio is the inverse ratio of eps_r times
        // the mid-radius ratio, and the drops sum to the voltage.
        let (e_last, _, w_last) = want[0][2];
        let (e_next, _, w_next) = want[1][0];
        let (depth_last, depth_next) = (2.5e-9, 3.5e-9);
        let ratio = e_last / e_next;
        assert!(
            (ratio
                - (layers[1].eps_r / layers[0].eps_r)
                    * ((r_inner + depth_next) / (r_inner + depth_last)))
                .abs()
                <= 1e-12 * ratio
        );
        assert!(w_last < w_next);
        let drops: Vec<f64> = want
            .iter()
            .map(|slabs| slabs.iter().map(|s| s.1).sum())
            .collect();
        assert!((drops[0] + drops[1] - v).abs() <= 1e-9);
        // The sum across one representative cell per depth plane is the sum
        // of the sub-slab weights, and the whole map is that times the plane.
        assert!(
            (representative - want_representative).abs() <= 1e-14 * want_representative,
            "{representative:e} vs {want_representative:e}"
        );
        let total: f64 = cells.iter().sum();
        assert!(
            (total - f64::from(nx * ny) * want_representative).abs() <= 1e-12 * total,
            "{total:e}"
        );
        // The integrator reads the weights: the per-cell hazards path.
        let problem = one.problem().unwrap();
        assert_eq!(problem.path(), integrator::Path::PerCellHazards);
        assert!(format!("{problem:?}").contains("CellWeights"));
    }

    #[test]
    fn a_curved_film_on_one_lattice_is_the_independent_layer_bit_for_bit() {
        // The shell around 2 nm, the same law, stress duration, seed and
        // sample indices: a single layer runs under the run seed itself
        // ([`layer_seed`]) and reads the same sub-slab drives and weights,
        // so the shared lattice and the independent layer are the same
        // problem. The end time censors part of the samples, identically.
        let law = power_law();
        let st = film(&law, 0.1).with_geometry(coaxial(2.0e-9)).unwrap();
        let one = st.one_lattice(&law).unwrap();
        assert_eq!(
            one.problem().unwrap().path(),
            integrator::Path::PerCellHazards
        );
        let got = run_one_lattice(&one, 11, 0, 256).unwrap();
        let want = run(&st, 11, 0, 256).unwrap();
        assert!(got.iter().any(|g| g.result.t_bd.is_some()));
        assert!(got.iter().any(|g| g.result.t_bd.is_none()));
        for (g, w) in got.iter().zip(&want) {
            assert_eq!(g.result, w.layer_results[0]);
            assert_eq!(g.result.t_bd.map(f64::to_bits), w.t_bd.map(f64::to_bits));
            // A spanning cluster touches every cell layer.
            assert_eq!(
                g.path_depths.as_ref().map(Vec::len),
                g.result.t_bd.map(|_| 4)
            );
        }
    }

    #[test]
    fn close_curvature_lowers_the_shared_lattice_median_below_the_planar_film() {
        // The same fixture without an end time, against the planar film of
        // equal thickness: the inner cell layers generate faster than under
        // the planar field and stand for more volume, and that outweighs
        // the slower outer cell layers, so the failure times come down.
        let law = power_law();
        let planar = film(&law, f64::INFINITY);
        let curved = film(&law, f64::INFINITY)
            .with_geometry(coaxial(2.0e-9))
            .unwrap();
        let flat = times(&planar.one_lattice(&law).unwrap(), 11, 512);
        let bent = times(&curved.one_lattice(&law).unwrap(), 11, 512);
        assert!(flat.iter().all(Option::is_some) && bent.iter().all(Option::is_some));
        let (t_flat, t_bent) = (median(&flat), median(&bent));
        assert!(
            t_bent < 0.95 * t_flat,
            "curved {t_bent:e} vs planar {t_flat:e}"
        );
        assert!(mean(&bent) < 0.95 * mean(&flat));
    }

    #[test]
    fn at_a_metre_radius_the_curved_film_on_one_lattice_is_the_planar_film() {
        // r_inner = 1 m around 4 nm of layers, d / r_inner = 4e-9: the
        // weights are 1 to that order, the drives the planar ones, and the
        // failure statistics of the two shared-lattice runs agree to an
        // explicit 1e-7. The samples are not bit-identical: the runs are on
        // two paths, with drives that differ in the last digits.
        let law = power_law();
        let planar = film(&law, f64::INFINITY);
        let curved = film(&law, f64::INFINITY)
            .with_geometry(coaxial(1.0))
            .unwrap();
        let (d, a0) = (
            planar.layers()[0].lattice.thickness().value(),
            planar.layers()[0].lattice.a0().value(),
        );
        let x = d / 1.0;
        let e = planar.drives()[0].field.unwrap();
        let one = curved.one_lattice(&law).unwrap();
        for (w, drive) in one.depth_weights().unwrap().iter().zip(one.depth_drives()) {
            assert!(*w >= 1.0 && *w - 1.0 <= x, "{w}");
            assert!((drive.field.unwrap() / e - 1.0).abs() <= x);
            // The sub-slab drop, the local field over one cell: the planar
            // drive carries the whole layer drop (section 14).
            assert!((drive.voltage.unwrap() / (e * a0) - 1.0).abs() <= x);
        }
        assert_eq!(
            one.problem().unwrap().path(),
            integrator::Path::PerCellHazards
        );
        let flat_one = planar.one_lattice(&law).unwrap();
        assert_eq!(
            flat_one.problem().unwrap().path(),
            integrator::Path::TimeChange
        );
        assert_eq!(flat_one.depth_drives()[0].voltage, Some(e * d));
        let flat = times(&flat_one, 11, 512);
        let bent = times(&one, 11, 512);
        assert!(flat.iter().all(Option::is_some) && bent.iter().all(Option::is_some));
        for (what, a, b) in [
            ("median", median(&bent), median(&flat)),
            ("mean", mean(&bent), mean(&flat)),
        ] {
            assert!(
                (a / b - 1.0).abs() <= 1.0e-7,
                "{what}: curved {a:e} vs planar {b:e}"
            );
        }
    }

    // --- the cell maps are built on first use (#779) ---

    /// Whether the cell maps of `st` have been built.
    fn maps_built(st: &Stack<'_>) -> bool {
        st.cell_maps.get().is_some()
    }

    /// What a conduction solve hands [`Stack::with_conduction`] for `layers`
    /// around `r_inner`: one shell per layer, the radial solution at the
    /// effective bias `v_eff` (the applied voltage plus the built-in rise of
    /// unequal electrodes), the shells' mean fields and a delivered energy.
    fn conduction(
        layers: &[StackLayer],
        r_inner: f64,
        v_eff: f64,
    ) -> crate::conduction::stack::GroupInjection {
        let fl: Vec<Layer> = layers
            .iter()
            .map(|l| Layer::new(l.lattice.thickness().value(), l.eps_r))
            .collect();
        let radial =
            fields::solve_coaxial_stack_uncharged(&fl, Parameter::assumed(r_inner, "m"), v_eff)
                .unwrap();
        let field = radial
            .voltage_drop
            .iter()
            .zip(layers)
            .map(|(&drop, l)| drop / l.lattice.thickness().value())
            .collect();
        crate::conduction::stack::GroupInjection {
            v_c: v_eff,
            flux: 1.0e18,
            current_density: 0.0,
            field,
            energy: vec![3.0e-19; layers.len()],
            radial: Some(Box::new(radial)),
            radial_group_ends: (1..=layers.len()).collect(),
        }
    }

    /// Every cell of `st` reads its sub-slab of the radial solve at `v`:
    /// the closed-form field and drop, to `1e-12`, and weight, to `1e-14`.
    fn check_cells(st: &Stack<'_>, layers: &[StackLayer], r_inner: f64, v: f64) {
        let want = sub_slabs(layers, r_inner, v);
        assert_eq!(st.cell_drives().len(), layers.len());
        assert_eq!(st.cell_weights().len(), layers.len());
        for (i, (l, slabs)) in layers.iter().zip(&want).enumerate() {
            assert_eq!(st.cell_drives()[i].len(), l.lattice.cell_count() as usize);
            assert_eq!(st.cell_weights()[i].len(), l.lattice.cell_count() as usize);
            for c in 0..l.lattice.cell_count() {
                let (field, drop, weight) = slabs[l.lattice.coords(c).2 as usize];
                let d = st.cell_drives()[i][c as usize];
                assert!((d.field.unwrap() - field).abs() <= 1e-12 * field, "{d:?}");
                assert!((d.voltage.unwrap() - drop).abs() <= 1e-12 * drop, "{d:?}");
                assert!(
                    (st.cell_weights()[i][c as usize] - weight).abs() <= 1e-14 * weight,
                    "layer {i}, cell {c}"
                );
            }
        }
    }

    /// The two shells of the one-lattice fixture, coaxial, at `v`.
    fn coaxial_stack<'a>(law: &'a dyn GenerationRate, r_inner: f64, v: f64) -> Stack<'a> {
        let laws: [&dyn GenerationRate; 2] = [law, law];
        Stack::new(
            &[layer(3, 3, 4.0), layer(3, 2, 8.0)],
            NeighbourRule::default(),
            &laws,
            v,
            300.0,
            f64::INFINITY,
        )
        .unwrap()
        .with_geometry(coaxial(r_inner))
        .unwrap()
    }

    #[test]
    fn the_cell_maps_are_built_once_on_first_use() {
        // The geometry-to-conduction chain builds nothing until a reader
        // asks: the maps of the geometry solve are superseded unread by the
        // conduction solve's. The first read builds them once, from the
        // conduction solve's radial solution, and every later read is that
        // build.
        let law = power_law();
        let layers = [layer(3, 3, 4.0), layer(3, 2, 8.0)];
        let (v, v_eff, r_inner) = (5.0, 4.5, 10.0e-9);
        let geometry = coaxial_stack(&law, r_inner, v);
        assert!(!maps_built(&geometry));
        let st = geometry
            .with_conduction(&conduction(&layers, r_inner, v_eff))
            .unwrap();
        assert!(!maps_built(&st));
        let (drives, weights) = (st.cell_drives().as_ptr(), st.cell_weights().as_ptr());
        assert!(maps_built(&st));
        check_cells(&st, &layers, r_inner, v_eff);
        assert!(std::ptr::eq(drives, st.cell_drives().as_ptr()));
        assert!(std::ptr::eq(weights, st.cell_weights().as_ptr()));
        // The problems read the same maps, on the per-cell path.
        for p in st.problems().unwrap() {
            assert_eq!(p.path(), integrator::Path::PerCellHazards);
        }
        assert!(std::ptr::eq(drives, st.cell_drives().as_ptr()));
        assert!(std::ptr::eq(weights, st.cell_weights().as_ptr()));
        // The geometry alone, read: its maps are the uncharged solve's, at
        // the applied voltage.
        let geometry = coaxial_stack(&law, r_inner, v);
        check_cells(&geometry, &layers, r_inner, v);
        assert!(maps_built(&geometry));
    }

    #[test]
    fn a_builder_refreshes_an_already_read_map() {
        // Once read, the maps do not outlive the inputs they were built
        // from: a builder that changes the geometry or the nominal drives
        // drops them, and the next read builds them anew.
        let law = power_law();
        let layers = [layer(3, 3, 4.0), layer(3, 2, 8.0)];
        let (v, v_eff, r_inner) = (5.0, 4.5, 10.0e-9);
        let st = coaxial_stack(&law, r_inner, v);
        let before = st.cell_drives();
        check_cells(&st, &layers, r_inner, v);
        assert!(before.iter().all(|d| d[0].injected_flux.is_none()));
        let before = before[0][0].field;

        // Injection: the flux and the energy join every cell's drive, the
        // sub-slab entries stay.
        let (flux, energies) = (1.0e18, [3.0e-19, 4.0e-19]);
        let injected = st.with_injection(flux, &energies).unwrap();
        assert!(!maps_built(&injected));
        check_cells(&injected, &layers, r_inner, v);
        for (d, &e) in injected.cell_drives().iter().zip(&energies) {
            assert!(d
                .iter()
                .all(|c| c.injected_flux == Some(flux) && c.carrier_energy == Some(e)));
        }

        // Conduction: the cells read the solve's radial solution instead,
        // at its effective bias.
        let solve = conduction(&layers, r_inner, v_eff);
        let conducted = injected.with_conduction(&solve).unwrap();
        assert!(!maps_built(&conducted));
        check_cells(&conducted, &layers, r_inner, v_eff);
        assert!(conducted.cell_drives().iter().enumerate().all(|(i, d)| {
            d.iter().all(|c| {
                c.injected_flux == Some(solve.flux)
                    && c.carrier_energy == Some(solve.energy[i])
                    && c.current_density == Some(solve.current_density)
            })
        }));
        assert_ne!(conducted.cell_drives()[0][0].field, before);

        // Back to planar: no sub-slabs, so no maps.
        let planar = conducted.with_geometry(Geometry::Planar).unwrap();
        assert!(!maps_built(&planar));
        assert!(planar.cell_drives().is_empty() && planar.cell_weights().is_empty());

        // Coaxial again: the uncharged solve at the applied voltage, the
        // conduction entries kept.
        let again = planar.with_geometry(coaxial(r_inner)).unwrap();
        assert!(!maps_built(&again));
        check_cells(&again, &layers, r_inner, v);
        assert!(again.cell_drives().iter().enumerate().all(|(i, d)| {
            d.iter().all(|c| {
                c.injected_flux == Some(solve.flux) && c.carrier_energy == Some(solve.energy[i])
            })
        }));
    }

    #[test]
    fn a_shared_lattice_run_leaves_the_cell_maps_unbuilt() {
        // `one_lattice` reads the sub-slabs themselves, one per cell layer
        // of the shared lattice, and a shared-lattice run never the
        // per-cell maps.
        let law = power_law();
        let layers = [layer(3, 3, 4.0), layer(3, 2, 8.0)];
        let (v, r_inner) = (5.0, 10.0e-9);
        let st = coaxial_stack(&law, r_inner, v)
            .with_injection(1.0e18, &[3.0e-19, 4.0e-19])
            .unwrap();
        let one = st.one_lattice(&law).unwrap();
        assert_eq!(one.depth_drives().len(), 5);
        assert!(!maps_built(&st));
        assert!(times(&one, 11, 16).iter().all(Option::is_some));
        assert!(!maps_built(&st));
        // The sub-slabs it read are those of the per-cell maps, built later.
        let want = sub_slabs(&layers, r_inner, v);
        let mut z = 0;
        for (i, slabs) in want.iter().enumerate() {
            for &(field, drop, weight) in slabs {
                let d = one.depth_drives()[z];
                assert!((d.field.unwrap() - field).abs() <= 1e-12 * field);
                assert!((d.voltage.unwrap() - drop).abs() <= 1e-12 * drop);
                assert!((one.depth_weights().unwrap()[z] - weight).abs() <= 1e-14 * weight);
                assert_eq!(d.injected_flux, Some(1.0e18));
                assert_eq!(
                    d.carrier_energy,
                    Some(st.drives()[i].carrier_energy.unwrap())
                );
                z += 1;
            }
        }
        let first: Vec<Drive> = st.cell_drives()[0]
            .chunks(9)
            .map(|plane| plane[0])
            .collect();
        assert_eq!(&first[..], &one.depth_drives()[..3]);
    }

    #[test]
    fn depth_weights_are_checked_and_ones_are_no_map() {
        let law = power_law();
        let rule = NeighbourRule::default();
        let d = depth_drive(1.0e9);
        let plain = || OneLattice::new(lattice(2, 3), rule, &law, &[d; 3], f64::INFINITY).unwrap();
        assert!(plain().depth_weights().is_none() && plain().cell_weights().is_none());
        assert_eq!(
            plain().with_depth_weights(&[1.0, 2.0]).err(),
            Some(StackError::DepthCount {
                drives: 2,
                depths: 3
            })
        );
        // A map of ones is no map: the same path and the same run.
        let ones = plain().with_depth_weights(&[1.0; 3]).unwrap();
        assert_eq!(ones.cell_weights(), Some(&[1.0; 12][..]));
        assert_eq!(
            run_one_lattice(&plain(), 3, 0, 16).unwrap(),
            run_one_lattice(&ones, 3, 0, 16).unwrap()
        );
        // A weight that is not finite and positive is refused by the
        // problem, as the integrator refuses it.
        let bad = plain().with_depth_weights(&[1.0, 0.0, 1.0]).unwrap();
        assert_eq!(bad.depth_weights(), Some(&[1.0, 0.0, 1.0][..]));
        assert!(matches!(
            bad.problem(),
            Err(StackError::Integrator {
                layer: 0,
                error: IntegratorError::BadCellWeight {
                    cell: 4,
                    value: 0.0
                }
            })
        ));
        // A uniform weight w runs the clock faster by w alone.
        let w = 2.5;
        let fast = plain().with_depth_weights(&[w; 3]).unwrap();
        assert_eq!(
            fast.problem().unwrap().path(),
            integrator::Path::PerCellHazards
        );
        let a = run_one_lattice(&plain(), 3, 0, 16).unwrap();
        let b = run_one_lattice(&fast, 3, 0, 16).unwrap();
        for (x, y) in a.iter().zip(&b) {
            assert_eq!(x.result.defects, y.result.defects);
            assert!(
                (y.result.t_bd.unwrap() * w - x.result.t_bd.unwrap()).abs()
                    <= 1e-12 * x.result.t_bd.unwrap()
            );
        }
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
