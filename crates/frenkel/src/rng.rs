//! Reproducible random streams keyed on `(seed, sample, cell)`.
//!
//! frenkel does not implement a generator. It takes the counter-based stream
//! of the sibling engine `lindhard` (`lindhard::rng`, ChaCha8 with the run seed
//! as the key and a 64-bit stream identifier; Salmon, Moraes, Dror and Shaw,
//! "Parallel random numbers: as easy as 1, 2, 3", SC'11) by a pinned commit.
//! The decision is recorded in `docs/architecture.md`. This module is the only
//! place frenkel names `lindhard::rng`, so a later switch to a factored-out
//! crate touches this file only.
//!
//! # Keying
//!
//! lindhard keys a stream on `(seed, index)` with a 64-bit `index`. frenkel
//! needs one stream per Monte Carlo sample and per cell or event inside that
//! sample, so [`stream_index`] packs the pair into the index:
//!
//! ```text
//! index = (sample << 32) | cell        (sample, cell: u32)
//! ```
//!
//! The packing is injective: the high 32 bits recover `sample` and the low 32
//! bits recover `cell`, so two distinct `(sample, cell)` pairs never share an
//! index. For a fixed `seed`, lindhard's stream for distinct indices are
//! distinct ChaCha keystreams (the stream identifier is part of the cipher
//! state), so distinct triples never share a stream. Streams under different
//! seeds use different cipher keys. Draws depend on the triple alone, never on
//! thread count or scheduling.
//!
//! The key carries no purpose or domain field. Two samplers that key on the
//! same `(seed, sample, cell)` receive byte-identical streams, so their draws
//! are identical, not merely correlated. At most one consumer may therefore
//! use a given `(seed, sample)`; a second consumer must derive a distinct seed.
//! For example, [`crate::percolation::DefectOrder`] draws from
//! `(seed, sample, i)` for `i < N`, and the integrator's variate draw takes the
//! same first uniform of the same triple, so the two must not share a
//! `(seed, sample)`.
//!
//! The price is a limit of 2^32 samples and 2^32 cells or events per sample,
//! far above any planned run. Callers with larger index spaces must split the
//! seed instead of widening the packing.

pub use lindhard::rng::ParticleRng;

/// Packs `(sample, cell)` into lindhard's 64-bit stream index.
///
/// Injective: see the module documentation.
///
/// ```
/// assert_eq!(frenkel::rng::stream_index(1, 2), (1u64 << 32) | 2);
/// ```
#[must_use]
pub const fn stream_index(sample: u32, cell: u32) -> u64 {
    ((sample as u64) << 32) | cell as u64
}

/// A bijection of `u64` with `mix64(0) = 0` (the finalizer of SplitMix64,
/// Steele, Lea and Flood 2014, **\[unchecked\]**; only its bijectivity and
/// the fixed point 0 are used, and both follow from each step being
/// invertible: xor-shift by 30/27/31 and multiplication by an odd constant).
///
/// The one seed-mixing primitive: `stack::layer_seed` and
/// `recovery::derived_seed` both build on it.
#[must_use]
pub const fn mix64(mut z: u64) -> u64 {
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    z ^ (z >> 31)
}

/// The random stream for `cell` of Monte Carlo `sample` in the run `seed`.
///
/// The result depends only on `(seed, sample, cell)`.
#[must_use]
pub fn stream(seed: u64, sample: u32, cell: u32) -> ParticleRng {
    lindhard::rng::stream(seed, stream_index(sample, cell))
}

/// Uniform draw on `[0, 1)` with 53 random bits (the top 53 bits of one 64-bit
/// word, scaled by `2^-53`). Every sampler in frenkel maps raw words to
/// uniform variates through this function.
pub fn uniform(rng: &mut ParticleRng) -> f64 {
    lindhard::rng::uniform(rng)
}

/// Uniform draw on the open interval `(0, 1)`: [`uniform`] shifted to the
/// midpoint of its `2^-53` grid cell (`+ ε/4`, with `ε = 2^-52`) and capped at
/// `1 − ε/2`, the largest `f64` below one. The cap binds for the largest word
/// only: `1 − 2^-53 + 2^-54` lies halfway between `1 − 2^-53` and `1` and
/// rounds to `1`, so the shift alone would return one there. The result is
/// never 0 or 1 and is safe for an inverse transform. Consumes one word.
pub fn open_unit_uniform(rng: &mut ParticleRng) -> f64 {
    open_unit(uniform(rng))
}

/// [`open_unit_uniform`] of the [`uniform`] value `u`.
fn open_unit(u: f64) -> f64 {
    (u + f64::EPSILON / 4.0).min(1.0 - f64::EPSILON / 2.0)
}

/// Largest `|z|` a [`standard_normal`] draw from two 53-bit uniforms can
/// take: `√(−2 ln 2⁻⁵³) = 8.58…`, rounded up. A spread `σ` with `σ · Z_MAX ≥ 1`
/// could make `1 − σ|z|` non-positive.
pub const Z_MAX: f64 = 8.6;

/// Standard normal `z = √(−2 ln u₁) cos(2π u₂)` from two uniforms of `rng`
/// (Box and Muller 1958, **\[textbook\]**), with `u₁ = 1 − uniform` in
/// `(0, 1]` so the logarithm is finite. `|z| ≤` [`Z_MAX`].
///
/// Consumes `u₁` then `u₂`, in that order; every seeded result that uses a
/// normal draw depends on this order.
pub fn standard_normal(rng: &mut ParticleRng) -> f64 {
    let u1 = 1.0 - uniform(rng);
    let u2 = uniform(rng);
    (-2.0 * u1.ln()).sqrt() * (std::f64::consts::TAU * u2).cos()
}

/// The sample indices `first .. first + count` go past `u32::MAX`, the last
/// sample index [`stream_index`] can key (2^32 samples per seed).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct TooManySamples {
    /// First sample index.
    pub first: u32,
    /// Number of samples asked for.
    pub count: u64,
}

impl std::fmt::Display for TooManySamples {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(
            f,
            "{} samples from index {} go past the last sample index {}",
            self.count,
            self.first,
            u32::MAX
        )
    }
}

impl std::error::Error for TooManySamples {}

/// Returns the inclusive last sample index, or `None` for an empty range.
pub(crate) fn last_sample_index(first: u32, count: u64) -> Result<Option<u32>, TooManySamples> {
    if count == 0 {
        return Ok(None);
    }
    let last = u64::from(first)
        .checked_add(count - 1)
        .and_then(|last| u32::try_from(last).ok())
        .ok_or(TooManySamples { first, count })?;
    Ok(Some(last))
}

/// Runs `f` on samples `first .. first + count` in parallel on the current
/// rayon pool and returns the results in sample order. Because each sample
/// draws only from its own [`stream`]s, the result is bit-identical on any
/// thread count.
///
/// # Errors
///
/// [`TooManySamples`] if a sample index would exceed `u32::MAX`.
pub fn run_samples<T, F>(first: u32, count: u64, f: F) -> Result<Vec<T>, TooManySamples>
where
    T: Send,
    F: Fn(u32) -> T + Sync + Send,
{
    let Some(last) = last_sample_index(first, count)? else {
        return Ok(Vec::new());
    };
    #[cfg(feature = "parallel")]
    {
        use rayon::prelude::*;
        Ok((first..=last).into_par_iter().map(f).collect())
    }
    #[cfg(not(feature = "parallel"))]
    {
        Ok((first..=last).map(f).collect())
    }
}

#[cfg(test)]
mod tests {
    use super::{
        mix64, open_unit, open_unit_uniform, run_samples, standard_normal, stream, stream_index,
        uniform, TooManySamples, Z_MAX,
    };

    #[test]
    fn mix_is_not_the_identity() {
        assert_ne!(mix64(1), 1);
        assert_eq!(mix64(0), 0);
    }

    #[test]
    fn sample_count_limit() {
        assert_eq!(
            run_samples(u32::MAX, 2, |s| s),
            Err(TooManySamples {
                first: u32::MAX,
                count: 2
            })
        );
        assert_eq!(
            run_samples(0, (1 << 32) + 1, |s| s).unwrap_err(),
            TooManySamples {
                first: 0,
                count: (1 << 32) + 1
            }
        );
        assert_eq!(
            run_samples(2, u64::MAX, |s| s),
            Err(TooManySamples {
                first: 2,
                count: u64::MAX,
            })
        );
        assert_eq!(run_samples(u32::MAX, 1, |s| s).unwrap(), [u32::MAX]);
        assert!(run_samples(5, 0, |s| s).unwrap().is_empty());
        assert_eq!(run_samples(3, 3, |s| s).unwrap(), [3, 4, 5]);
    }

    fn draws(seed: u64, sample: u32, cell: u32) -> Vec<u64> {
        let mut rng = stream(seed, sample, cell);
        (0..16).map(|_| uniform(&mut rng).to_bits()).collect()
    }

    #[test]
    fn same_triple_gives_same_draws() {
        assert_eq!(draws(7, 3, 5), draws(7, 3, 5));
    }

    #[test]
    fn different_triples_give_different_streams() {
        let base = draws(7, 3, 5);
        assert_ne!(base, draws(8, 3, 5), "seed");
        assert_ne!(base, draws(7, 4, 5), "sample");
        assert_ne!(base, draws(7, 3, 6), "cell");
        // The pair is ordered: swapping sample and cell is another stream.
        assert_ne!(draws(7, 1, 2), draws(7, 2, 1));
    }

    #[test]
    fn packing_is_injective_at_the_edges() {
        let edges = [0, 1, u32::MAX - 1, u32::MAX];
        let mut seen = std::collections::HashSet::new();
        for &s in &edges {
            for &c in &edges {
                assert!(seen.insert(stream_index(s, c)), "collision at ({s}, {c})");
            }
        }
        assert_eq!(stream_index(0, 0), 0);
        assert_eq!(stream_index(u32::MAX, u32::MAX), u64::MAX);
    }

    #[test]
    fn extreme_seeds_and_indices_are_valid_and_distinct() {
        let a = draws(0, 0, 0);
        let b = draws(u64::MAX, 0, 0);
        let c = draws(u64::MAX, u32::MAX, u32::MAX);
        assert_ne!(a, b);
        assert_ne!(b, c);
        assert!(a
            .iter()
            .all(|&bits| (0.0..1.0).contains(&f64::from_bits(bits))));
    }

    #[test]
    fn uniform_stays_in_unit_interval() {
        let mut rng = stream(42, 0, 0);
        for _ in 0..10_000 {
            let u = uniform(&mut rng);
            assert!((0.0..1.0).contains(&u));
        }
    }

    /// The value [`uniform`] returns for one raw word: its top 53 bits, scaled
    /// by `2^-53` (`lindhard::rng::uniform`).
    fn uniform_of_word(word: u64) -> f64 {
        (word >> 11) as f64 * (1.0 / (1u64 << 53) as f64)
    }

    #[test]
    fn open_unit_is_open_at_the_extreme_words() {
        for word in [0, u64::MAX] {
            let p = open_unit(uniform_of_word(word));
            assert!(0.0 < p && p < 1.0, "word {word}: p = {p}");
        }
    }

    #[test]
    fn open_unit_changes_only_the_largest_word() {
        let cells = 1u64 << 53;
        let other = (0..64)
            .chain(cells - 64..cells - 1)
            .chain((0..cells - 1).step_by(1 << 40));
        for m in other {
            let u = uniform_of_word(m << 11);
            assert_eq!(open_unit(u), u + f64::EPSILON / 4.0, "cell {m}");
        }
        let largest = uniform_of_word(u64::MAX);
        assert_eq!(largest + f64::EPSILON / 4.0, 1.0);
        assert_eq!(open_unit(largest), 1.0 - f64::EPSILON / 2.0);
    }

    #[test]
    fn open_unit_uniform_consumes_one_word() {
        let (mut a, mut b) = (stream(7, 3, 5), stream(7, 3, 5));
        for _ in 0..10_000 {
            let p = open_unit_uniform(&mut a);
            assert_eq!(p, open_unit(uniform(&mut b)));
            assert!(0.0 < p && p < 1.0, "p = {p}");
        }
    }

    #[test]
    fn standard_normal_is_finite_and_bounded_by_z_max() {
        // The extreme u1 is 1 - uniform = 2^-53 (uniform = 1 - 2^-53), where
        // the modulus is largest and cos = 1.
        let extreme = (-2.0 * (-53.0 * std::f64::consts::LN_2)).sqrt();
        assert!(extreme < Z_MAX);
        let mut rng = stream(7, 0, 0);
        for _ in 0..10_000 {
            let z = standard_normal(&mut rng);
            assert!(z.is_finite() && z.abs() <= Z_MAX);
        }
    }
}
