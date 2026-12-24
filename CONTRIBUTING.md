# Contributing

## The one hard rule: clean room

frenkel is licensed under MIT. So the code, comments, data tables and test
fixtures in this tree must be either our own work from published methods, or
ported from a permissively licensed source with its notice kept. We learn from
other codes, but **how** we may learn depends on each code's license.

**Check a code's license at its source before relying on the tier below.**
This table is a starting list, not a ruling. A code not listed here is Tier C
until someone has read its license and recorded it here.

### Tier A: permissive. Read, learn, and port with attribution

Codes under MIT, BSD, Apache-2.0 or a similar permissive license, once the
license has been confirmed at the source and recorded in this table.

| Code | License | Pinned commit | Exports relevant to frenkel | Useful for |
|---|---|---|---|---|
| geode-fem (sibling engine) | MIT (`LICENSE`, "Copyright (c) 2026 Robb Walters", read at the pinned commit) | `edfc87d958af32b45b18a0fc44a6b95d35496f43` (upstream `main` after tag `v0.9.0`, unreleased; taken with `default-features = false`, #816) | Compiled here, its default `tensor` feature being off: `assembly::{electrostatic, electrostatic_dual, thermal, conduction, eqs_transient, thermoelastic}`, `mesh` (`TetMesh`, the MSH reader), `elements`, `eigen`, `derham`, `constants`. Public: `assembly::electrostatic` (P1 assembly, sparse solve, the reusable `ElectrostaticFactor`, Maxwell capacitance, field recovery, `tet_p1_local`), `assembly::thermal::solve_thermal` (steady `div(k grad T) = -q` on tets with fixed-temperature node sets; no transient heat) and `assembly::conduction` (steady `div(sigma grad phi) = 0`). In the source but behind `tensor` (the Burn and Bunsen stack): 2-D electrostatics (`assembly::electrostatic_2d`), the tet-field samplers (`postproc::sample`), `driven`, `solver`, `analytic`. No public Gauss-Legendre rule or scalar root finder: `fn bisect` (`crates/geode-core/src/analytic/loaded_guide.rs:362`) and `fn gauss_legendre01` (`crates/geode-core/src/assembly/electrostatic_dual.rs:1679`) are private. Its time steppers, `driven/transient.rs` (second-order generalized-alpha) and `assembly::eqs_transient` (θ-method), step linear constant-coefficient finite-element systems, not a nonlinear ODE. Its SemVer intent is stated in its README ("Using `geode-core` as a library"): pre-1.0, a minor bump may break any public item. | 2-D/3-D field solves, taken by a pinned reference rather than re-implemented |
| lindhard (sibling engine) | MIT (`LICENSE`, "Copyright (c) 2026 Two AM Logic, Inc", read at the pinned commit) | `994844384407682029bfd53b3a5139a807a53775` | Public: `lindhard::rng` (`stream`, `run_particles`, `uniform`), `tally` (including the damage-export v2 reader `VoxelReport::read_export_csv`, whose `VoxelRecord::mass_kg` is an `Option<f64>` that keeps an empty field apart from `0`), `constants`, `units`, `contour`, `exposure`, and `ion::scattering::theta_quadrature`. Crate-private only: Gauss-Legendre (`electron/elastic.rs:530` `fn gauss_legendre`, `electron/inelastic/quadrature.rs:35` `GaussLegendre`), `bisect_switch` (`electron/inelastic/full_penn.rs:224`, a predicate switch point, not a function root), the dense solver `linalg` (`linalg.rs`, `pub(crate)`) and the safeguarded Newton of `electron/elastic/table.rs:722` (`fn solve`). No ODE stepper, scalar root finder, or heat/radial solver: `pub fn solve` in `electron/elastic.rs` and `electron/elastic/table.rs` is the partial-wave elastic solver, and `tally::dose` is the electron tally's dose per layer and per fluence, neither a dose from the damage export. | Counter-based random streams, determinism tests, Monte Carlo tally layout, reading damage export v2 (`frenkel::radiation`) |

These are the **only** pins. Design notes cite this table and do not record
their own commit for either engine. The "Exports" column is a claim about the
pinned commit, from reading its source (names and module contents, not a
proof of absence in every file). Changing a pin means re-reading each engine
at the new commit, updating this row, and re-checking every note that relies
on an "exports" claim.

Porting from a Tier A source is allowed. Keep the upstream copyright notice,
add the source to `THIRD_PARTY_LICENSES.md`, and put a comment at the port
site naming the upstream file and commit.

### Tier B: copyleft (GPL, LGPL, AGPL). Papers, manuals and outputs only

Code derived from a copyleft program could never ship under MIT. You may use:

- **The papers and manuals.** Implement from the paper.
- **Their input/output formats**, as a convenience. A file format is not code.
- **The programs themselves as oracles.** Run them unmodified on your own
  machine and compare our results against theirs (see "Oracles" below).

You may not have their source open while writing code here, transcribe it from
memory, or copy their tables, constants files or test fixtures.

### Tier C: closed or commercial. Published literature only

This tier covers commercial TCAD and reliability simulators (for example
Synopsys Sentaurus, Silvaco, Applied Materials Ginestra and COMSOL), and any
code whose license has not been read.

Use only their published papers and manuals. Their output must not be
committed as reference data, and nothing interpolated or fitted from it may
enter this tree.

### Oracles

Comparing against third-party programs is encouraged. Regenerate their raw
outputs locally into `validation/oracle-runs/`, which is gitignored. Commit
only our own **summary metrics** of a comparison (for example "Weibull slope
within 5% of oracle X at version Y"), never their tables or curves.

### Data

Every number that enters the tree as data needs a provenance entry in
`docs/data-provenance.md`. It must be either computed from a published
formula, or an experimental measurement cited to its paper, with its
uncertainty. A parameter that cannot be sourced is labelled `assumed`, never
"literature". "It came from a well-known table" is not provenance.

### Citation marks

Design notes mark every source with one of these, and no other, so that a
mark means the same thing in every note. A mark says how far the citation has
been checked against the paper (see the reading list in `docs/roadmap.md`).

- **[read]**: the full text was read and the claim attributed to it checked.
- **[secondhand]**: taken as reported in a **[read]** paper, attributed as "as
  reported by". No equation is taken from it.
- **[abstract]**: only the bibliographic record and abstract were seen. The
  paper is a pointer for the implementer, and no equation or number is taken
  from it.
- **[textbook]**: a standard result, derived in the note.
- **[re-derived]**: the equation was derived again from its stated assumptions
  and checked, but the paper was not read. The **equation** is sound as
  physics; the **citation** is still unchecked.
- **[unchecked]**: named as a source, nothing read or derived. This is the
  default for a new citation.

An implementation issue upgrades any mark other than **[read]** before it uses
a number from that source. No mark becomes **[read]** except by reading the
paper.

## Disclosure

This repository is **public under MIT** — every commit, issue and pull request
is published immediately. This project implements *published* physics. If you
think you have devised a method that is genuinely new (one not found in the
literature), stop and raise it with the operator **before** committing it,
filing an issue about it, or describing it in a PR. Do not describe the
operator's downstream applications in this repo either.

## Everything else

These take effect as the code arrives (milestone M0 in `docs/roadmap.md`):

- Rust stable, `cargo fmt`, `cargo test` green, `cargo clippy -- -D warnings`
  clean, and `RUSTDOCFLAGS="-D warnings" cargo doc --workspace --no-deps`
  clean.
- `#![forbid(unsafe_code)]` in the library. One exception: the Python binding
  crate `crates/frenkel-py` uses `#![deny(unsafe_code)]`, because the pyo3
  macros expand to `unsafe` FFI glue. It has no hand-written `unsafe`.
- No C/Fortran dependencies in the default build. Every dependency must be
  permissively licensed and come from crates.io or be a pinned sibling
  engine. `cargo deny` enforces this. No copyleft crate is in the graph:
  `geode-core` is taken without its default `tensor` feature, so the Burn
  stack and the one MPL-2.0 crate it carried (`colored`) are not resolved
  (#816; the decision is in `docs/design/m3-fields.md`, "Pin moved"). From
  2026-11-06 to that change they were resolved, behind a scoped `deny.toml`
  exception for `colored`.
- **`branches` 0.5.1 (MIT, no dependencies, one maintainer), pinned `=0.5.1`,
  for the CPU prefetch instruction only.** It keeps the library
  `#![forbid(unsafe_code)]`. Reviewed against the crates.io source: its
  `prefetch_read_data::<T, LOCALITY>(addr)` is a safe, `#[inline(always)]`
  function; on stable it uses `core::arch::asm!` with `options(nostack,
  readonly, preserves_flags)` for `prefetcht0` (x86_64) and `prfm pldl1keep`
  (aarch64), which never fault, so the safe signature is sound for any
  address; other targets compile to a no-op, which never changes a result.
  Its `build.rs` only runs `rustc -vV` to set version cfgs. The nightly
  `core::intrinsics` path is not reached (stable toolchain pin). Only
  `frenkel::mem::prefetch_read` calls it, on a reference; `clippy.toml` bans
  its branch hints, `assume` and `prefetch_write_data`. Any version bump means
  re-reading the assembly. Decision: operator ruling of 2026-11-08 on #334.
- **Reproducibility is a feature.** Every random draw comes from a
  counter-based stream keyed on (seed, index), so a run gives the same bits on
  1 thread or 64.
- Physics constants and model choices cite their source in a doc comment.
- User-visible changes add a line under `## [Unreleased]` in `CHANGELOG.md`
  ([Keep a Changelog](https://keepachangelog.com/) style).
- Releases are cut by the operator from a `v*` tag; the procedure is in
  `docs/release.md`.
- One PR per issue. PRs are reviewed by Loom's Judge and merged by Champion,
  using merge commits.
