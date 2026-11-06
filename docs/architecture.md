# Architecture

Decisions that shape the code, one section each. Design notes for individual
milestones are in `docs/design/`; the plan is `docs/roadmap.md`.

## Random streams: taken from lindhard by a pinned commit

**Decision.** frenkel depends on the sibling engine
[`lindhard`](https://github.com/2AMLogic/lindhard) (MIT) as a git dependency
pinned by full commit `rev` in the workspace `Cargo.toml`, and uses only
`lindhard::rng`. The pin is the one recorded in the lindhard row of the Tier A
table in `CONTRIBUTING.md`; the two change together.

**Why.** CLAUDE.md: a block is designed once. lindhard already builds the
counter-based stream (ChaCha8, run seed as key, 64-bit stream identifier) and
tests thread-count determinism (`lindhard/tests/determinism.rs`). A second
generator here would be a second design of the same block.

**Wrapper.** `frenkel::rng` is the only module that names `lindhard::rng`.
It keys a stream on `(seed, sample, cell)` by packing `(sample, cell)` into
lindhard's 64-bit index as `(sample << 32) | cell`. The packing is injective
and distinct indices are distinct keystreams, so distinct triples never share a
stream (details in the module docs). The limit is 2^32 samples and 2^32 cells
or events per sample.

**Alternatives rejected.**

- Asking lindhard to split `rng` into its own crate. `lindhard::rng` imports
  only `rand_chacha`, `rand_core` and `rayon`, so it is separable in code, but
  the split is lindhard's call and the extra weight (below) is small. Revisit if
  the weight or MSRV becomes a problem; only `frenkel::rng` would change.
- Copying `rng.rs`. It duplicates a designed block and would need a written
  reason and a `THIRD_PARTY_LICENSES.md` row.

**Costs.**

- *Dependency weight.* Depending on `lindhard` also builds `serde`, `sha2`,
  `toml` and `thiserror` (and their dependencies), which frenkel does not use.
- *MSRV.* lindhard at the pin declares Rust 1.89, so the workspace
  `rust-version` is 1.89 (it was 1.85).
- *Supply chain.* `deny.toml` allows exactly one git source, the lindhard URL.
  Every crates.io crate in the resolved tree is under MIT and/or Apache-2.0 (or
  has one of those as an option), plus `unicode-ident` (adds Unicode-3.0) and
  `zerocopy` (BSD-2-Clause option), all on the `[licenses]` allow list.
- *Availability.* The source must be fetchable by CI and, once frenkel is
  public, by outside users. lindhard is public and the pinned commit resolves.

**Determinism test helper.** `frenkel::testing` runs a seeded workload on 1, 2
and 8 rayon threads and asserts the results are bit-identical (`f64::to_bits`).
Later milestones wrap their parallel workloads in it; the toy workload in
`crates/frenkel/tests/determinism.rs` shows the pattern: fixed,
thread-independent chunk size and a sequential merge in chunk order.
