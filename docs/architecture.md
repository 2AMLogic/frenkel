# Architecture

Decisions that shape the code, one section each. Design notes for individual
milestones are in `docs/design/`; the plan is `docs/roadmap.md`.

## Random streams: taken from lindhard by a pinned commit

**Decision.** frenkel depends on the sibling engine
[`lindhard`](https://github.com/2AMLogic/lindhard) (MIT) as a git dependency
pinned by full commit `rev` in the workspace `Cargo.toml`, and uses
`lindhard::rng` (and `lindhard::constants`, see "Physical constants" below,
and `lindhard::tally::VoxelReport::read_export_csv` through
`frenkel::radiation`, the reader of the damage export v2 file).
The pin is the one recorded in the lindhard row of the Tier A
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
- *MSRV.* lindhard at the pin declares Rust 1.89. geode-fem's `geode-core` at
  its pin declares 1.96.0 (edition 2024), so the workspace `rust-version` is
  1.96 (it was 1.89, and 1.85 before that). The pinned toolchain is newer.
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

## Crate layout

A Cargo workspace (root `Cargo.toml`) with two members:

- `crates/frenkel`: the library, `#![forbid(unsafe_code)]`. All physics,
  numerics and data types live here.
- `crates/frenkel-cli`: the binary. It parses input and calls the library;
  it holds no physics. Its TOML/JSON/CSV interface is M6.

Inside the library, the modules that every milestone shares exist from M0
or from a design note's "designed once" decision:

| Module | Owns | Decided in |
|---|---|---|
| `parameter` | `Parameter` and `Source`: a value with unit, source and uncertainty | this file, "Parameters" |
| `constants` | `k_B`, `q`, `ħ`, `m0`, `ε0` as `Parameter`s | `docs/design/m0-constants.md` |
| `rng` | Streams keyed on `(seed, sample, cell)` | this file, "Random streams" |
| `testing` | The 1/2/8-thread bit-identity helper | this file, "Random streams" |
| `numerics` | Gauss-Legendre quadrature, the bracketed root finder and the fixed-step ODE stepper (`numerics::ode`); the cell-lattice stencil solver of `m u - div(c grad u) = s` (`numerics::stencil`) | `docs/design/m4-conduction.md` section 8; `docs/design/m7-growth.md` section 2 and `docs/design/m5-thermal.md` section 3 for the stencil solver |
| `fields` | `Layer` and the 1-D stack solve | `docs/design/m3-fields.md`, `docs/design/m4-conduction.md` section 11 |
| `lattice` | M1 cell geometry, indexing and `NeighbourRule` | issue #5, module docs |
| `percolation` | M1 defect order, union-find breakdown detection, per-sample `N_BD` and path | issue #5, module docs |
| `validation` | M1 column-spanning reference model, the seeded validation sweep, measured-β comparison | issue #7, `docs/validation/percolation.md` |
| `dbm` | M7 dielectric-breakdown-model growth run: an ideal-conductor path grown cell by cell, `P ∝ E^eta`, optional threshold, contact/step/no-candidate stops, `DbmRecord`. Builds no solver and no RNG: each step is a warm-started `numerics::stencil::solve` and one draw of `rng::stream(seed, sample, step)` | `docs/design/m7-growth.md` sections 2 to 4, issue #63 |

## Module plan, M1 to M5

One top-level module per milestone, following `docs/roadmap.md`. Names
other than `fields` are the plan, not yet code; the implementing issue may
rename one and updates this table when it does.

| Milestone | Module(s) | Reads | Produces |
|---|---|---|---|
| M1 percolation | `lattice` (cells of size `a0` over `A` x `t_ox`, neighbours), `percolation` (union-find, first spanning cluster), Weibull statistics | `rng`, `parameter` | `N_BD` per sample, its distribution, Weibull fits |
| M2 kinetics | `kinetics` (one rate-law interface; E, 1/E, power law; time integration) | M1 lattice, `constants` (`k_B`), M3 local field | `t_BD`, `Q_BD` distributions (`docs/design/m2-kinetics.md`) |
| M3 fields | `fields` (1-D stack); `fieldmap` (two-electrode 2-D/3-D map on the lattice, through the pinned `geode-fem` `geode-core`, cell-averaged, feeds `GenerationRate`; `fieldmap::conducting`, the same solve with a per-cell conductivity for a finite-conductivity path, `docs/design/m3-conducting-path.md`; `fieldmap::multi_electrode`: N driven or floating conductors, floating potentials from the Maxwell capacitance matrix) | `parameter`, `constants` (`ε0`), `lattice`, `kinetics` | Per-cell field for M2, per-layer field for M4 (`docs/design/m3-fields.md`) |
| M4 conduction | `conduction` (FN, direct, Poole-Frenkel, TAT; QPC after breakdown) | `fields`, `numerics`, `constants` (`q`, `ħ`, `m0`) | I-V before, during and after breakdown (`docs/design/m4-conduction.md`) |
| M5 thermal | `thermal` (Joule heating of the spot), `growth` (progressive growth law, regime rule), `compliance` (stop criterion and final spot resistance on M4's `StackIv`, decision #41); `stress::capacitive` (energy-limited source: charged `C` with series `R`, `L` and optional recharge, discharged into a fixed load on `numerics::ode`, issue #369) | M4 current and `conduction::stack` circuit, `numerics`, `constants` (`k_B`, `q`) | Spot growth and final resistance (`docs/design/m5-thermal.md`); the opt-in coupling of the spot's contact to the grown conductance (`SpotModel::coupled`, `docs/design/m5-coupled-spot.md`) |

Dependencies point one way: a later milestone reads an earlier one's types,
never the reverse, and every physical number reaches a module as a
`Parameter` or from `constants`.

## Parameters: SI `f64` with provenance

**Decision.** `frenkel::parameter::Parameter` holds `value: f64` in SI,
`unit: &'static str`, `source: Source` and `uncertainty: Option<f64>`.
`Source` is `Citation(key)`, `Formula(reference)` or `Assumed`. The fields
are private and the constructors validate them, so no parameter can lack a
source except by saying `Assumed`. The uncertainty is the absolute standard
uncertainty in the value's unit; `Some(0.0)` is exact and `None` is not
stated. A citation key appears verbatim in the parameter's row in
`docs/data-provenance.md`, and a test checks this for the constants.

**Units: SI `f64`, the unit as a label.** The unit string is for display,
provenance checks and documentation. It is not enforced dimensional
analysis.

- *Why.* The parameter set is small and every model is written in SI already
  (as `lindhard` is). Plain `f64` keeps signatures simple and compiles with
  no new dependency, which matters under the `cargo deny` allow list and the
  dependency weight already taken for `lindhard`.
- *Rejected: a typed-units crate (`uom`).* It would catch unit mistakes at
  compile time, but it is generic-heavy, slows compilation, and every model
  signature and every `geode-fem`/`lindhard` boundary would need converting
  to and from it. Revisit if a unit bug ever ships; the change would be
  local to `Parameter`'s value type.
- *Validation.* The value and the uncertainty must be finite, and the
  uncertainty non-negative. Negative values are allowed (charges, offsets).
  The unit must not be empty (`"1"` for dimensionless), and a citation or
  formula reference must not be blank. `Parameter::new` is a `const fn` that
  panics on bad input, so a bad `const` parameter fails to compile;
  `Parameter::try_new` returns a `ParameterError`.

**Block designed once: the sibling search.** Neither sibling engine at its
pin exports a parameter-with-provenance type. `lindhard` carries the source
and uncertainty of its constants as doc-comment prose only, and records data
provenance as strings in its CLI's TOML files. `geode-fem`'s `Provenance`
struct (`geode-util/src/fixture.rs`) describes where a test fixture's golden
values came from. It is serde-based fixture metadata with no value, unit or
uncertainty, and `geode-fem` is not a dependency of frenkel. So this type is
frenkel's own, built once here. A cross-engine survey later proposed moving it
to a shared repository; `docs/design/shared-blocks.md` section 1 is the written
answer (keep it here; the shared record is a serialization shape reached by a
conversion), and that note holds frenkel's answer on every other shared block
the survey named, including `numerics::stencil` and the `geode-fem` field-solve
consumption.

**Not yet.** Parameters read at run time (from TOML, M6) will need owned
strings for the unit and the source; that is an M6 change to this type, not
a second parameter type inside frenkel. The shared serialization record the
survey proposed is not that second type either: it lives in another
repository, and `docs/design/shared-blocks.md` section 1 declines the pinned
reference and converts at the boundary instead.

## Physical constants

`frenkel::constants` wraps `lindhard::constants` as `Parameter`s with the
CODATA 2022 source and standard uncertainty, one provenance row each. M2 to
M5 import from it and define no constants of their own; `fields::EPS0` is an
`f64` alias of `constants::VACUUM_PERMITTIVITY`. The decision and the
reasons not to keep a second table are in `docs/design/m0-constants.md`.

## Prefetch hints: `branches`, confined to `frenkel::mem`

The library is `#![forbid(unsafe_code)]`, and stable Rust has no safe
prefetch. `frenkel::mem::prefetch_read(&T)` wraps the safe
`branches::prefetch_read_data` (pinned `=0.5.1`, reviewed in
`CONTRIBUTING.md`, "Everything else") and is its only caller, enforced by
`clippy.toml`. A prefetch is a hint that cannot fault or change a value, so
it does not touch determinism. Its one user is the large-lattice percolation
detector (`frenkel::percolation`, "Detector paths"). Rejected: lifting
`forbid(unsafe_code)` for one module; a demand load as a stand-in (measured
slower than nothing, `docs/reports/m10-baseline.md`).

## Parallelism model

- **Unit of parallel work: the Monte Carlo sample.** Samples are independent.
  Sample `i` draws only from the streams keyed on `(seed, i, cell)` (see
  "Random streams"), so its result depends on `(seed, i)` and the inputs,
  never on which thread ran it or when.
- **Results are stored by sample index and reduced in index order.** A
  parallel map writes sample `i`'s result to slot `i`; sums, histograms and
  fits run over the slots sequentially in index order. Floating-point
  addition is not associative, so a reduction in completion order would make
  the bits depend on the thread count.
- **Within a sample the work is sequential** unless a later design note
  shows a need. If one does, it uses the same rule: a fixed,
  thread-independent chunk size and a merge in chunk order, as in
  `crates/frenkel/tests/determinism.rs`.
- **The thread pool is `rayon`**, the pool `lindhard::rng` already uses. No
  global mutable state and no interior mutability shared across samples.
- **The invariant is tested.** Each milestone wraps its parallel workload in
  `frenkel::testing`, which asserts bit-identical output on 1, 2 and 8
  threads.
