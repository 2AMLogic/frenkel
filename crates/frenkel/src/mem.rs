//! Memory hints. The only module that touches the `branches` crate.
//!
//! `branches` 0.5.1 (MIT, no dependencies, one maintainer) wraps the CPU
//! prefetch instruction in a safe function, so the library keeps
//! `#![forbid(unsafe_code)]`. Reviewed against the crates.io source: on stable
//! it uses `core::arch::asm!` with `options(nostack, readonly,
//! preserves_flags)` for `prefetcht0` (x86_64) and `prfm pldl1keep`
//! (aarch64); other targets get a no-op. A prefetch never faults, so the safe
//! signature is sound for any address. See `CONTRIBUTING.md`, "Everything
//! else". `clippy.toml` bans every other item of the crate.

/// Hints that the cache line holding `r` will be read soon.
///
/// A hint only: it reads nothing the program can observe, cannot fault and
/// cannot change any result, so determinism is unaffected on every target. It
/// takes a reference, not a raw pointer, so a call site can only prefetch
/// live data. Locality 0 is `prefetcht0` / `prfm pldl1keep` (all cache
/// levels).
#[inline(always)]
#[allow(clippy::disallowed_methods)] // the one sanctioned call site
pub(crate) fn prefetch_read<T>(r: &T) {
    branches::prefetch_read_data::<T, 0>(r);
}
