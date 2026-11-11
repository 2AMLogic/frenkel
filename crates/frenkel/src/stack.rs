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

use crate::fields::{self, FieldError, Layer};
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
        })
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
        self.stresses = self
            .drives
            .iter()
            .map(|&d| ConstantStress(d).until(self.end_time))
            .collect();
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
    /// # Errors
    ///
    /// [`StackError::InjectionCount`] if the solve is not for this many
    /// layers.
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
        self.stresses = self
            .drives
            .iter()
            .map(|&d| ConstantStress(d).until(self.end_time))
            .collect();
        Ok(self)
    }

    /// The nominal drive of each layer, in layer order.
    #[must_use]
    pub fn drives(&self) -> &[Drive] {
        &self.drives
    }

    /// The uniform field (V/m) of each layer.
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
                Problem::new(l.lattice, self.rule, law, s)
                    .map_err(|error| StackError::Integrator { layer, error })
            })
            .collect()
    }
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

/// Runs samples `first .. first + count` in parallel; results are in sample
/// order and bit-identical on any thread count (each sample is processed in
/// one thread, as in [`crate::integrator::run`]).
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
    run_samples(first, count, |s| run_sample(&problems, seed, s))
        .map_err(StackError::TooManySamples)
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
}
