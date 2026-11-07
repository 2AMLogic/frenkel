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
use crate::integrator::{self, IntegratorError, Problem, SampleResult, Stress};
use crate::kinetics::{Drive, GenerationRate};
use crate::lattice::{Lattice, NeighbourRule};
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
}

/// Constant drive for one layer, optionally ending at `end`.
#[derive(Debug, Clone, Copy)]
struct LayerStress {
    drive: Drive,
    end: f64,
}

impl Stress for LayerStress {
    fn drive(&self, _t: f64, _defects: u32) -> Drive {
        self.drive
    }
    fn is_piecewise_constant(&self) -> bool {
        true
    }
    fn end_time(&self) -> f64 {
        self.end
    }
}

/// A layered stack at a constant voltage and temperature.
pub struct Stack<'a> {
    layers: Vec<StackLayer>,
    rule: NeighbourRule,
    law: &'a dyn GenerationRate,
    fields: Vec<f64>,
    stresses: Vec<LayerStress>,
}

impl<'a> Stack<'a> {
    /// Solves the field of the (uncharged) stack and fixes each layer's
    /// stress: field `E_i`, voltage `E_i t_i` across the layer, temperature
    /// `temperature`, ending at `end_time` (`f64::INFINITY` for no end).
    /// `layers` runs from the electrode at `voltage` to the one at 0.
    ///
    /// # Errors
    ///
    /// [`StackError::Field`] for a stack the field solver refuses.
    pub fn new(
        layers: &[StackLayer],
        rule: NeighbourRule,
        law: &'a dyn GenerationRate,
        voltage: f64,
        temperature: f64,
        end_time: f64,
    ) -> Result<Self, StackError> {
        let fl: Vec<Layer> = layers
            .iter()
            .map(|l| Layer::new(l.lattice.thickness().value(), l.eps_r))
            .collect();
        let sol = fields::solve_stack_uncharged(&fl, voltage).map_err(StackError::Field)?;
        let stresses = layers
            .iter()
            .zip(&sol.field)
            .map(|(l, &e)| LayerStress {
                drive: Drive::new(temperature)
                    .with_field(e)
                    .with_voltage(e * l.lattice.thickness().value()),
                end: end_time,
            })
            .collect();
        Ok(Self {
            layers: layers.to_vec(),
            rule,
            law,
            fields: sol.field,
            stresses,
        })
    }

    /// The uniform field (V/m) of each layer.
    #[must_use]
    pub fn layer_fields(&self) -> &[f64] {
        &self.fields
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
            .enumerate()
            .map(|(layer, (l, s))| {
                Problem::new(l.lattice, self.rule, self.law, s)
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

/// A bijection of `u64` with `mix64(0) = 0` (the finalizer of SplitMix64,
/// Steele, Lea and Flood 2014, **\[unchecked\]**; only its bijectivity and
/// the fixed point 0 are used, and both follow from each step being
/// invertible: xor-shift by 30/27/31 and multiplication by an odd constant).
const fn mix64(mut z: u64) -> u64 {
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    z ^ (z >> 31)
}

/// The seed layer `layer` runs the integrator under: `seed ^ mix64(layer)`.
/// Injective in `layer` for a fixed `seed`; `layer_seed(seed, 0) == seed`.
#[must_use]
pub const fn layer_seed(seed: u64, layer: usize) -> u64 {
    seed ^ mix64(layer as u64)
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

#[cfg(test)]
mod tests {
    use super::*;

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

    #[test]
    fn mix_is_not_the_identity() {
        assert_ne!(mix64(1), 1);
        assert_eq!(mix64(0), 0);
    }
}
