# M3 design note: field maps — fitness of geode-fem, and the 1-D stack solver

Status: written for issue #10. Roadmap: `docs/roadmap.md`, milestone M3.

This note answers one question from the roadmap: can frenkel take its
2-D/3-D electrostatics from the sibling engine `geode-fem` by a pinned
reference, or does it need a written decision to build a second field solver?
It also specifies the 1-D multilayer stack solver, which needs no FEM.

## Summary

- **Recommendation: take geode-fem by a pinned reference.** The solver
  already does what M3 needs in 3-D. Five gaps are filed upstream (below).
  None of them needs a second solver in frenkel. None of them blocks M1 or M2,
  and the dependency is not taken until the M3 coupling issue.
- **Pin:** the geode-fem pin in the Tier A table of `CONTRIBUTING.md` (tag
  `v0.9.0` when this was written; issue #816 moved it past that tag, see
  "Pin moved"). The electrostatic API used below is present at both. The
  trials were run on `main` at `9f90ff696ae634f7894f5f430d0917eb4a4d6a7c`, a
  trial commit and not a pin.
- Two gaps are conditions on taking the dependency, not on the physics: the
  build cost, and one MPL-2.0 crate in the default dependency tree
  ([#1365](https://github.com/rjwalters/geode-fem/issues/1365)). Both are
  resolved at the new pin.
- The 1-D stack solver is specified below. Its implementation is
  [#34](https://github.com/2AMLogic/frenkel/issues/34).

## What was checked, and how

Source reading is at the commit above. Trials ran in a scratch crate outside
this tree with a path dependency on `crates/geode-core` (default features,
rustc 1.99.0). The scratch code is not committed; the construction is given
under "Reproducing the trials".

| Question | Answer | Evidence |
|---|---|---|
| Electrostatic Poisson problem? | **Yes, 3-D tetrahedra, P1 (P2 opt-in).** Solves `-div(eps0 eps_r grad phi) = rho`. | `crates/geode-core/src/assembly/electrostatic.rs`, module docs (lines 1–70); trials 1–3 |
| Piecewise permittivity? | **Yes.** One scalar `eps_r` per tet (a 3x3 tensor per tet is also supported: `assemble_electrostatic_tensor`). | `assemble_electrostatic(mesh, eps_r, rho, electrodes, ground)`; trial 1: two layers, `eps_r` 1 and 4 |
| Dirichlet electrode boundaries? | **Yes.** An `Electrode` is a named node set held at a voltage; `ground` is a node set at 0 V. Faces with no Dirichlet node are natural (zero normal field) boundaries. | same file, `Electrode`; trials 1–3 |
| Space-charge source term? | **Yes, piecewise constant per tet**, with a consistent-mass load. Charge is fixed at assembly time (see gap 3). | `assemble_electrostatic`, doc on `rho`; trial 3 |
| Sampling onto percolation cells? | **Partly.** `recover_e_field` gives the constant `E` per tet. There is no point location or cell averaging (gap 2). | `recover_e_field`; `crates/geode-core/src/postproc/` has no sampler |
| 2-D? | **No public 2-D electrostatic path** (gap 1). A 3-D slab with zero-normal-field side walls works. | `analytic/microstrip.rs` `electrostatic_2d` is microstrip-specific |
| License? | **MIT** (repository `LICENSE`, "Copyright (c) 2026 Robb Walters"; GitHub reports MIT). Tier A of `CONTRIBUTING.md`. | `LICENSE` at the pinned commit |
| Build cost as a dependency? | **3 min 08 s cold** at `-j2`, 242 crates in `cargo tree -e normal`, because `geode-core` depends on Burn and Bunsen unconditionally (gap 4). No `*-sys` crate, so no C/Fortran build step. | `cargo build --release -j2` from an empty target dir; `cargo tree`; `crates/geode-core/Cargo.toml` |
| Dependency licenses? | All permissive except `colored` 3.1.1 (MPL-2.0), pulled in by `burn-tensor`. `r-efi` offers `MIT OR Apache-2.0 OR LGPL-2.1-or-later`, so a permissive option exists. | `cargo metadata` on the scratch crate, normal and build edges |
| Published crate? | **No.** A git dependency pinned by commit or tag (gap 5). | `cargo search geode-core` returned nothing |
| Bit-identical results across thread counts? | **Not checked.** The solve is a sparse LU in faer, with parallel assembly behind a default feature. This must be checked before M3 coupling, since determinism across thread counts is a tested invariant here. | — |
| P2 accuracy at the corner, AMG-PCG speed, Gmsh workflow | **Not checked.** | — |

## Toy trials

All lengths are in arbitrary consistent units (the solver bakes in SI
`eps0`; capacitances below are therefore per unit length squared in those
units). Meshes are structured: each hexahedron is split into six tetrahedra
along the main diagonal (Kuhn split), which is conforming.

### 1. Two-layer planar capacitor (permittivity jump)

Layers `d1 = d2 = 1`, `eps_r = 1` and `4`, area 1, top electrode at 1 V,
bottom at 0. Analytic (continuity of normal `D`, see the stack section):
`E1 = V eps2 / (eps2 d1 + eps1 d2) = 0.8`, `E2 = 0.2`,
`C = eps0 / (d1/eps1 + d2/eps2)`.

Metrics: the maximum over tets of the relative error in `|E_z|` per layer, and
the relative error of the extracted `C` (energy method, `extract_capacitance`).

| cells per unit length `n` | nodes | tets | max rel. error `E1` | max rel. error `E2` | rel. error `C` |
|---|---|---|---|---|---|
| 4 | 225 | 768 | 1.1e-14 | 5.9e-14 | 4.9e-14 |
| 8 | 1377 | 6144 | 4.7e-14 | 3.1e-13 | 2.9e-13 |
| 16 | 9537 | 49152 | 2.2e-13 | 1.4e-12 | 1.3e-12 |

The match is at round-off. That is expected, not a strong test: the exact
potential is piecewise linear and a P1 space contains it, as long as the layer
interface lies on mesh nodes. It confirms the permittivity weighting and the
Dirichlet handling; it says nothing about accuracy for curved or cornered
geometry (trial 2 addresses that).

### 2. Space charge between grounded plates

Plates at `z = 0` and `z = 1` at 0 V, uniform `rho = 1e-9 C/m^3`. Analytic:
`phi(z) = rho z (1 - z) / (2 eps0)`. Metric: the maximum nodal error divided by
the exact maximum.

| `n` | nodes | max nodal error / exact max |
|---|---|---|
| 4 | 125 | 1.9e-15 |
| 8 | 729 | 9.1e-15 |
| 16 | 4913 | 3.6e-14 |

Again round-off (the 1-D P1 solution with a consistent load is nodally exact).
It confirms the sign, units and factor of the `rho` term.

### 3. Stepped electrode edge

Geometry (2-D problem run as a slab, two cells thick in `y`, side walls
natural): bottom electrode at 0 V on `z = 0`; top electrode at 1 V that is at
`z = 1` for `x < 0` (gap 1) and steps down to `z = 0.5` for `x > 0` (gap 0.5).
The domain is `|x| <= 4`. The top conductor for `x > 0` is a block of pinned
nodes (`z >= 0.5`), so the corner at `(x, z) = (0, 0.5)` is a convex conductor
corner.

*Expectation, stated before the run.* Far from the step the field is
`V/gap`: 1.0 for `x < 0` and 2.0 for `x > 0`. Near a convex conductor corner
the exterior wedge of dielectric has opening angle `3*pi/2`, and the potential
behaves as `r^(pi/beta)` with `beta = 3*pi/2`, so `|E| ~ r^(-1/3)`:
singular, and unbounded under refinement (Jackson, *Classical Electrodynamics*,
3rd ed., section 2.11). The enhancement is therefore **not** read off as a
single maximum. It is read off two ways: (a) the far-field values against
`V/gap`, and (b) the log-log slope of `|E|` against distance `r` from the
corner (maximum per tet in logarithmically spaced bins), expected near -1/3.

Meshes are graded geometrically toward the corner (ratio 1.25 for `n` up to
32, 1.2 for `n = 48`), `n` cells on each side of the corner in `x` and in `z`.

| `n` | `h_min` | nodes | tets | `E` at `x<0` far (exp. 1) | `E` at `x>0` far (exp. 2) | `max|E| / 2` | slope, `r` in [0.005, 0.05] |
|---|---|---|---|---|---|---|---|
| 12 | 7.4e-2 | 1875 | 6912 | 1.00004 | 2.00000 | 1.98 | -0.02 (not resolved) |
| 16 | 2.9e-2 | 3267 | 12288 | 1.00004 | 2.00000 | 2.71 | -0.34 |
| 24 | 4.7e-3 | 7203 | 27648 | 1.00003 | 2.00000 | 4.99 | -0.34 |
| 32 | 7.9e-4 | 12675 | 49152 | 1.00003 | 2.00000 | 9.17 | -0.29 |
| 48 | 1.3e-4 | 28227 | 110592 | 1.00003 | 2.00000 | 16.94 | -0.29 |

Reading:

- Far-field values agree with `V/gap` to 4e-5. The field ratio across the
  step, which is what the roadmap's "done when" for M3 uses, is reproduced.
- `max|E|` grows without bound under refinement, as the singularity requires.
  From `n = 32` to `n = 48` `h_min` falls by 6.3 and `max|E|` rises by 1.85;
  `6.3^(1/3) = 1.85`.
- The fitted slope is -0.29 to -0.34 against the expected -0.333, and depends
  on the fitting window (over `r` in [0.02, 0.2] it is -0.22 to -0.27, because
  the window leaves the asymptotic region). Taken as a consistency check, not
  a measurement of the exponent.

Consequence for the coupling (M3): the generation rate must read a **cell
average** of the field over each percolation cell, never a point value at the
corner, or the answer depends on the mesh. This is why the sampling gap (2)
matters.

## Decision, 2026-11-06 (issue #65)

The M3 coupling issue takes `geode-fem` by the pinned reference
(`geode-core`, rev `48fc4fea06ea057a86a3ed1601b0e5bca4f1fa14`, tag `v0.9.0`)
and settles the three conditions of the Recommendation. The map is
`frenkel::fieldmap`.

**(a) `colored` (MPL-2.0).** A scoped exception in `deny.toml` for that one
crate, with the removal condition
[geode-fem#1365](https://github.com/rjwalters/geode-fem/issues/1365) (open on
this date). MPL-2.0 is file-level copyleft; `colored` is an unmodified
transitive dependency (through `burn-tensor`) and none of its files enter this
tree, so the MIT licence of frenkel's own code is unaffected. It still departs
from the `CONTRIBUTING.md` line that every dependency be permissively licensed,
so that line now names the exception and its expiry. Waiting for #1365 was
rejected: it has no date and would block the M3 done-when. A reviewer who
declines the exception parks #65 on #1365. Reading the resolved tree on this
date also found two permissive licences that were not on the allow list and are
reached only through `geode-core` (`foldhash`, Zlib; `tiny-keccak`, CC0-1.0),
which get the same kind of one-crate exception. `cargo deny` was not run in the
authoring session (it is not installed there); CI is the check, and a crate it
flags beyond these is added the same way or reported. (The `colored`
exception expired with the pin move: "Pin moved".)

**(b) Thread-count determinism.** `assemble_electrostatic`, the sparse solve,
field recovery and the cell averaging were first run under
`testing::assert_f64_bits_identical_across_threads` (1, 2 and 8 threads) on a
stepped geometry (12 x 12 x 2 cells, `refine = 2`), where the result is
bit-identical with `geode-core`'s default `faer-parallel` feature. That
evidence was too narrow: on 12 x 12 x 4 cells at `refine = 2` (5625 nodes,
same stepped recess) the cell fields differ in the last bits between 1 and 2
threads (#167). The 12 x 12 x 4 case at `refine = 1` and the 24 x 24 x 4 case
at `refine = 1` pass, so the divergence appears only once the matrix is large
enough for faer's parallel sparse LU to split the factorisation; the cause is
that solver reducing in a thread-count-dependent order (not traced further
here). The knob is the rayon pool the helper installs (`on_threads`), which
`geode-core` and faer use as the current pool.

**Decision:** `field_map` runs assembly, solve and recovery through
`fieldmap::deterministic`, the one place that pins a solve to a rayon pool of
one thread, so its result no longer depends on the caller's pool. The
cost is a serial solve; performance tuning is out of scope. The
`geode-core` `default-features = false` fallback (serial assembly and solve)
was not taken: it changes the pinned dependency's features for every consumer
to the same effect. `tests/fieldmap_determinism.rs` covers both the 12 x 12 x 2
case and the failing 12 x 12 x 4 case (confirmed to fail before the wrapper and
pass after). This is still evidence for these geometries on one machine, not a
proof. Re-enabling a parallel solve needs a deterministic reduction and is a
separate piece of work. (`default-features = false` has since been taken, for
the Burn removal and not as a determinism fix: "Pin moved".)

**(c) Cell averages (geode-fem#1363, open and not in the pin).** No general
sampler is written. The mesh is built here, aligned with the lattice: each cell
is `refine^3` hexahedra of six tetrahedra each, so a cell holds whole
tetrahedra of equal volume and its value is the plain mean of the per-tetrahedron
fields. The averaged quantity is the mean of the field **magnitude** `|E|`, the
scalar the rate laws read. This is a modelling choice: the mean of `|E|` and the
magnitude of the mean vector differ near a corner. If #1363 later lands,
replacing the aligned mesh by it is a separate issue.

**(d) MSRV.** `geode-core` at the pin declares `rust-version = "1.96.0"` and
edition 2024, so the workspace `rust-version` is 1.96 (it was 1.89). The pinned
toolchain is 1.99.0, so development is unaffected; the CI `msrv` job reads the
value from `cargo metadata`.

**Cost measured here.** From an empty target directory at `-j2`: `cargo check`
of the library took 1 min 14 s and the test build 1 min 23 s (debug); the
normal-edge tree has 262 distinct crates by `cargo tree -e normal`. The cost is
build time, not correctness.

**Evidence the map is right** (`crates/frenkel/tests/fieldmap.rs`): a parallel
plate gives `V/gap` per cell to 1e-9; two layers agree with `fields::solve_stack`
to 1e-9; the stepped electrode gives far-field cell values of `V/gap` within 1e-3
(ratio 2); under `refine` 1, 2, 4 the corner-cell average stays finite and its
successive differences shrink while the tetrahedron maximum keeps growing.

## N conductors, driven and floating (issue #57)

`frenkel::fieldmap::multi_electrode` extends the map to any number of
conductors, each a set of lattice cells and/or the top and bottom planes.
A conductor is driven (given potential) or floating (given net charge,
default zero). No upstream change was needed. Checked by reading
`geode-core/src/assembly/electrostatic.rs` at the pin:

- `Electrode { name, nodes, voltage }` holds one potential per conductor,
  and `assemble_electrostatic` takes any number of them. The `ground` set may
  be empty when the electrodes pin nodes, so every conductor, the 0 V one
  included, is passed as an electrode and there is no separate ground.
- There is no floating-conductor input to the potential solve. Instead,
  `extract_capacitance` returns the `N x N` Maxwell matrix by the energy
  method, and the floating potentials follow from
  `V_F = C_FF^-1 (Q_F - C_FD V_D)` (coefficients of capacitance:
  Jackson, *Classical Electrodynamics*, 3rd ed., section 1.11, and Landau
  and Lifshitz, *Electrodynamics of Continuous Media*, section 2, both
  **[textbook]**, derived in the module documentation of
  `fieldmap::conductors`). The `electrostatic_dual.rs` module documentation
  describes the same elimination as a Schur complement.
- `ElectrostaticSystem::solve_with_pinned` is private, so the floating
  potentials are applied in one more forward solve with every conductor
  pinned: `N + 1` solves in all. (At the pin of #816, `extract_capacitance`
  factorizes once and reuses that `ElectrostaticFactor` for its `N` solves;
  the final forward solve assembles and factorizes again, so the path has two
  sparse LU factorizations.)
- `k_full` (the unconstrained stiffness) is public, so each conductor's net
  charge is read back from the final solve as `sum over its nodes of
  (K phi)`. A floating conductor's read-back charge must equal its requested
  charge to `1e-8` of the cancelling terms. This guards the sign and index
  convention of the elimination.

The mesh is the lattice-aligned mesh of decision (c), built by the one
crate-private builder `fieldmap::lattice_mesh` / `LatticeMesh` that
`field_map` and `conducting_map` use. The only addition is
`LatticeMesh::cell_nodes`, the nodes of a cell, so that a conductor can be
built from a set of cells.

`geode-fem` uses its own `EPS_0 = 8.8541878128e-12` F/m (CODATA 2018), not
frenkel's CODATA 2022 value, a relative offset of `6.8e-10`. It shows only in
charges and capacitances, and so in a charged floating conductor's
potential. It is below every tolerance used, and is recorded in the module
documentation.

Thread-count determinism (decision (b)) was found to fail for `field_map`
itself on a 12 x 12 x 4 lattice at `refine = 2` (5625 nodes): faer's
parallel sparse LU gives results that differ in the last bits between 1 and
2 threads. The 12 x 12 x 2 case of decision (b) still passes.
`multi_electrode_map` runs its solves on a one-thread rayon pool, which
gives the serial solve without the manifest change that decision (b) names.
The pool is the crate-private helper `fieldmap::deterministic`, the single
place that pins a solve to one thread; `field_map` calls it too (#167).

A voltage-driven law (the power law of #26) is refused by
`MultiElectrodeMap::rates`. With more than two terminals there is no single
stack voltage, and choosing a per-cell voltage is the caller's modelling
decision. The tests apply it to each layer's own voltage `E d`.

**Evidence** (`crates/frenkel/tests/multi_electrode_stack.rs`): a floating
plate between two driven plates gives the series-capacitor potential and
layer fields to `1e-9`, and agrees with `fields::solve_stack`. A charged
plate shifts by `Q_F / (C_top + C_bot)`. Two floating plates agree with the
stack solver with two sheet charges. A driven third plate gives
`(V - V_3)/d_top` and `V_3/d_bot`. Cell rates change with the third
conductor's bias by the field ratio raised to the law's exponent. The map is
bit-identical on 1, 2 and 8 threads.

### Floating-conductor report, closed forms and a resistive tie (issue #354)

The field-map half of the floating-conductor request was already covered by
#57 above; no upstream `geode-fem` gap exists, so none is recorded. #354 adds
three things on top of it, with no second solver:

- `MultiElectrodeMap::floating_reports` returns, per floating conductor, its
  potential, its row of `C` to each driven conductor and the peak
  cell-averaged `|E|` in each surrounding gap. A gap is the set of dielectric
  cells that share a lattice face with the conductor on one side (cells are
  grouped by the face they touch; `GapField` documents the adjacency).
- `ResistiveTie` with `MultiElectrodeMap::tie_response`: a floating conductor
  tied to `V_t` through `R`, with `C_g` to ground. From charge conservation,
  `C_tot dV/dt = (V_t - V)/R - sum_j C_Fj dV_j/dt` with
  `C_tot = C_FF + C_g` (Maxwell `C_Fj <= 0`, so the drive couples in as
  `+|C_Fj| dV_j/dt`; the issue's sign is for the positive coupling
  capacitance). A piecewise-linear drive integrates exactly, and a step
  gives `V(t) = V_t + k dV e^(-t/tau)`, `tau = R C_tot`,
  `k = -C_Fj / C_tot`. No field is re-solved in time: the geometry is fixed
  and the dielectrics are linear. The RC network is **[textbook]**
  (derived in the `ResistiveTie` documentation; section number
  **[unchecked]**). Limit: exactly one floating conductor (several would need
  the Schur complement of the others), and one time-dependent drive.
- Closed-form checks of `C` (`tests/floating_capacitance.rs`).

**Measured limit of the staircase cylinder.** Parallel-plate entries match
`eps0 eps_r A / d` to `1e-8` and `C` is symmetric to `1e-9` (exactly 1-D, so
only rounding and the `6.8e-10` `eps0` offset remain). A coaxial pair on the
square lattice (axis along `z`, one layer, natural ends, radii `3k` and `6k`
cells of size `a0 / k`, relative permittivity 3.9) is compared to
`2 pi eps0 eps_r L / ln(b / a)` with the area-equivalent radii of the
staircase (`pi r^2 = N cells x a0^2`). The error at `k = 1, 2, 4` is
`0.229, 0.106, 0.0505`: first order, each doubling of the resolution halves
it. A staircase cylinder therefore reaches about 5% at `k = 4`
(`b / a = 2`, 12 cells across the gap) and no better at this size; the test
asserts the measured values (with a small margin) and the halving. The
choice of effective radius is itself an order-one-cell ambiguity, which is
why a tighter tolerance is not claimed.

## Pin moved, 2026-12-24 (issue #816)

The pin of the Tier A table moves from tag `v0.9.0` to a commit of upstream
`main` that contains the fixes for gaps 3 and 4 (geode-fem#1364 and #1365,
both closed upstream), and `geode-core` is taken with
`default-features = false`. Upstream's default features are now `tensor`
(the Burn and Bunsen stack, optional since #1365) and `faer-parallel`; the
electrostatic module needs neither. The commit is unreleased: the latest
upstream tag is still `v0.9.0`, and upstream's README asks for a commit pin
only to pick up unreleased work, which is this case. Its CHANGELOG records
no breaking change to `assembly::electrostatic` or `mesh::TetMesh` since
v0.9.0.

**The graph.** `Cargo.lock` goes from 823 to 204 packages.
`cargo tree --workspace --all-features --target all --locked` goes from 312
to 189 distinct packages (name and version pairs), with no `burn*`, `bunsen*`,
`colored` or `bincode`; the normal-edge tree of `crates/frenkel` on the host
target (`cargo tree -p frenkel -e normal`) from 219 to 101.
Every retained package keeps its version and checksum. No build time was
measured, on a shared host.

**Policy.** Decision (a) has expired: the `colored` exception is gone from
`deny.toml`, with the `foldhash` (Zlib) and `tiny-keccak` (CC0-1.0) ones,
whose crates also left the graph, and with the two advisory ignores. One
such advisory stays in the graph, RUSTSEC-2024-0436: `paste` is unmaintained,
a compile-time macro helper reached as `geode-core -> faier -> gemm`. It
needs no ignore, because under `unmaintained = "workspace"` cargo-deny 0.22
fails such an advisory only for a direct dependency of a workspace member, and
`paste` is only reached transitively. `deny.toml` now states that setting.
`cargo deny check licenses sources advisories` passes with cargo-deny 0.22.3.
Run on the old manifest and lockfile with the new `deny.toml`, it fails on
the `colored` licence (MPL-2.0, "rejected: license is not explicitly
allowed"), and then on `foldhash` and `tiny-keccak`.

**The results are unchanged.** With the old pin the solve ran on a
one-thread pool with `faer-parallel` on; with the new one it runs on the
same pool with `geode-core`'s default features off. That leaves faer's
`rayon` feature on, because `geode-core`'s manifest enables it outside its
own features, so the parallel factorisation and the pool that contains it
are both as before. Decision (b) above therefore reads as history:
`default-features = false` is now the manifest, for the Burn removal, and it
is not what makes the solve serial. The nine field-map and electrode test
suites pass with their tolerances intact, and every output they read is
bit-identical to the old pin's: 100,043 dumped entries, compared exactly
(cell fields, potentials, charges, capacitance matrices, rates and drives,
floating-conductor reports, tie responses, conducting potentials, fields and
currents, crossed-strip film fields and ratios, the first-defect cells of the
edge and crossed-strip runs). No committed reference number changes, the
staircase-cylinder errors above and the edge localisation of #210 included.

**What the new pin offers for factorization reuse.** `ElectrostaticSystem::factor`
returns a public `ElectrostaticFactor`, whose `solve_voltages` and
`solve_charge_voltages` reuse one LU across changed pinned values and a
changed `rho`. That closes gap 3 for the trapped-charge loop of
`docs/design/m9-trapped-charge.md`. In `multi_electrode_map`, the
floating-conductor path already reuses one factor for the `N` solves inside
upstream's `extract_capacitance`; the final forward solve factorizes again
(`N + 1` solves, two LU factorizations). Sharing the factor with that final
solve is a possible separate change.

## Gap list

Each gap is an issue on `geode-fem`, filed under `rjwalters/geode-fem`, which
redirects to `2AMLogic/geode-fem`. No workaround code for any of them is
added to frenkel. The gaps are stated as they were filed; the state column
is at the new pin ("Pin moved"), where all five are closed upstream and two
sit behind upstream's `tensor` feature, which frenkel does not compile.

| # | Gap | Upstream issue | State at the new pin | Needed for |
|---|---|---|---|---|
| 1 | No public 2-D (`TriMesh`) Poisson solve with `rho` and field recovery | [#1362](https://github.com/rjwalters/geode-fem/issues/1362) | Closed (#1370: `assembly::electrostatic_2d`), behind `tensor`. The slab workaround stands. | Cheap cross-section field maps. Workaround without new solver code: a thin 3-D slab, at about 6x the elements |
| 2 | No sampling of the per-tet field onto cells or points | [#1363](https://github.com/rjwalters/geode-fem/issues/1363) | Closed (#1368: `postproc::sample`, `sample_cell_average` and `sample_points`), behind `tensor`. Decision (c) stands. | Per-cell field for the rate law (cell averages) |
| 3 | The LU factorization is not reusable across solves with changed `rho` or voltages | [#1364](https://github.com/rjwalters/geode-fem/issues/1364) | **Resolved** (#1374: `ElectrostaticSystem::factor` returns a public `ElectrostaticFactor`). Used only inside upstream's `extract_capacitance` ("Pin moved"); frenkel does not call it directly. | The optional trapped-charge self-consistent loop |
| 4 | Electrostatics requires the Burn/Bunsen stack: 3 min cold build, 242 crates, one MPL-2.0 crate | [#1365](https://github.com/rjwalters/geode-fem/issues/1365) | **Resolved** (#1376: `burn` and `bunsen` optional behind `tensor`). With `default-features = false` none of them is in the graph. | The license and build-cost policy in `CONTRIBUTING.md` |
| 5 | Not published; no stated stability of the electrostatic API | [#1366](https://github.com/rjwalters/geode-fem/issues/1366) | Closed (#1367): its README states the SemVer intent and the tag-pin rule. Still not on crates.io. | A stable pin |

At the first pin, gap 4 was the only one that could stop the dependency:
`CONTRIBUTING.md` requires every dependency to be permissively licensed and
enforces that with `cargo deny`. The M3 coupling issue answered it with a
written, scoped exception for `colored` in `deny.toml` (decision (a)), which
expired when the pin moved.

Not a gap, but a consequence: building the input mesh for a device geometry is
frenkel's side of the interface. `TetMesh` has public fields and the
trials above built theirs in a few dozen lines. Arbitrary geometry through
Gmsh was not checked.

## Recommendation

Take geode-fem by a pinned reference, tag `v0.9.0`
(`48fc4fea06ea057a86a3ed1601b0e5bca4f1fa14`), at the M3 coupling issue, not
earlier. Do not write a second field solver. Conditions, in order:

1. Gap 4 resolved upstream, or a scoped `cargo deny` exception written down.
2. Thread-count determinism of `assemble_electrostatic` and `solve` checked
   (not checked here).
3. Gap 2 (cell averages) available upstream, since the coupling depends on it.

Gaps 1, 3 and 5 are conveniences for 2-D and the self-consistent loop. If
gap 2 does not land, the decision to write a sampler in frenkel is a written
decision of its own.

(Conditions 1 and 2 were settled by the Decision of 2026-11-06 and condition
3 by its decision (c). The pin has since moved past the tag named above:
"Pin moved".)

Housekeeping for the same milestone: `CONTRIBUTING.md` lists geode-fem's
license as "see its repository". The license is MIT as of the pinned commit,
and that table row should record it.

## 1-D multilayer stack solver (specification)

Implementation: [#34](https://github.com/2AMLogic/frenkel/issues/34).

This solver is the single owner of the layer geometry and dielectric data
(`t_i`, `eps_i`) and of the per-layer field. The M4 conduction code reuses its
layer type and its fields and adds only the affinity offset and effective mass
(`docs/design/m4-conduction.md`, section 11).

A stack of `N` layers between two planar electrodes. Layer `i` has thickness
`t_i` and relative permittivity `eps_i`. Take `x` normal to the layers, the
electrode at `x = 0` at potential `V` and the electrode at `x = L = sum t_i`
at 0. Define `E_i = -d(phi)/dx` in layer `i` (positive when pointing from the
high-potential electrode toward the low one) and `D_i = eps0 eps_i E_i`.

Laws used (Landau and Lifshitz, *Electrodynamics of Continuous Media*,
section 3, boundary conditions; Jackson section 4.4):

- Gauss's law across the interface between layers `j` and `j+1`, which carries
  a free sheet charge density `sigma_j` (zero if none): `D_{j+1} - D_j = sigma_j`.
- Potential: `sum_i E_i t_i = V`.

**No interface charge.** `D_i = D` is the same in every layer
(continuity of the normal displacement field, `eps_i E_i = const`). Then

```
E_i = V / ( eps_i * S ),      S = sum_j t_j / eps_j
```

the voltage across layer `i` is `V_i = E_i t_i = V (t_i / eps_i) / S`, and
the capacitance per unit area is `C/A = eps0 / S`.

**With interface charge.** Let `Q_i = sum_{j<i} sigma_j` (`Q_1 = 0`). Then
`D_i = D_1 + Q_i` and, from the potential law,

```
D_1 = ( eps0 V - sum_i (t_i / eps_i) Q_i ) / S ,   E_i = ( D_1 + Q_i ) / ( eps0 eps_i )
```

This is the hook for trapped charge at an interface; it reduces to the
previous case when all `sigma_j = 0`.

Checks the implementation must pass (also listed in the issue):

- `sum_i E_i t_i = V` to round-off.
- Two layers with `t = (1, 1)` and `eps = (1, 4)`: `E = (0.8, 0.2) V`
  (this equals trial 1).
- Scaling every `t_i` by `k` scales every `E_i` by `1/k`; reversing the layer
  order reverses the field list and leaves each layer's field unchanged.

Scope limits: a classical continuum model with a uniform field in each layer.
It does not include quantum corrections near the electrodes, field penetration
into the electrodes, or lateral variation; those belong to the 2-D/3-D path.

## Reproducing the trials

1. Clone `rjwalters/geode-fem` at the tag above (or the commit used) and create
   a crate with `geode-core = { path = ".../crates/geode-core" }`.
2. Build a `geode_core::mesh::TetMesh { nodes, tets, physical_groups }` from
   three coordinate lists; split each hexahedron into six tets by the six
   axis permutations of a path from corner `000` to `111`.
3. Per-tet `eps_r` from the tet centroid; `Electrode { name, nodes, voltage }`
   from nodes on the electrode surfaces; the ground set from the other
   surface.
4. `assemble_electrostatic(&mesh, &eps_r, &rho, &electrodes, &ground)`, then
   `sys.solve()`, `recover_e_field(&mesh, &phi)`, and
   `extract_capacitance(&sys, &mesh, &eps_r, &electrodes, &ground, &[])`
   from `geode_core::assembly::electrostatic`.
5. For the stepped electrode, `x` and `z` coordinates are graded geometrically
   toward the corner at `(0, 0.5)` with the grading ratios in the table.

`cargo build --release -j2` on the first build took 3 min 08 s; the trials
themselves run in about one second.

## Sources

- J. D. Jackson, *Classical Electrodynamics*, 3rd ed. (Wiley, 1999): section
  2.11 (fields near a conducting corner or wedge), section 4.4 (boundary
  conditions on `D` and `E` at a dielectric interface).
- L. D. Landau and E. M. Lifshitz, *Electrodynamics of Continuous Media*, 2nd
  ed. (Pergamon, 1984), section 3 (boundary conditions).
- Both sources are [unchecked] (shared citation marks, `CONTRIBUTING.md`,
  "Citation marks"). Verify each section number against the book before
  citing it in code, as the roadmap asks of its reading list.

No data tables or code from any closed or copyleft simulator were used.
