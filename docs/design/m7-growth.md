# M7 design note: field-driven growth of the breakdown path

Status: written for issue #62 (parent: #59). Roadmap: `docs/roadmap.md`,
milestone M7.

M1–M5 say when breakdown happens and what the broken spot does electrically
and thermally. M7 adds where the damage goes after the first connection: the
broken region grows cell by cell on the percolation lattice, each step driven
by the local field, in the published dielectric-breakdown-model (DBM) form.
This note fixes the design decisions before any growth code. Each decision has
one recommendation and one `Rejected:` line.

Source marks follow `CONTRIBUTING.md`, "Citation marks". The pins for
`lindhard` and `geode-fem` are the Tier A rows of `CONTRIBUTING.md`; this note
cites them and records no commit of its own.

## Summary

| # | Decision | Recommendation |
|---|---|---|
| 1 | Tag and order | `M7`, after M6 in numbering; M6's release does **not** wait on it |
| 2 | Per-step field solve | A lattice stencil solver in frenkel, **written decision** (second solver), scoped to the growth loop only |
| 3 | Randomness | the #3 keying wrapper over `lindhard::rng`, addressed by `(seed, sample, step)`; no new RNG and no key scheme here |
| 4 | Model forms | P ∝ E^η at boundary cells; optional threshold field and finite channel conductivity |
| 5 | Sub-issues | Depends on #5, #57, #61; #58 is not a dependency (§2); none blocks this note |

## 1. Tag, and order relative to M6

**Recommendation: tag `M7`, listed after M6 in `docs/roadmap.md`, and M6's
release does not wait on M7.** M7 needs M0 (random streams, parameter type),
M1 (the cell lattice, #5) and M3 (fields). It does not need the
conducting-path solve (#58); see §2, "One owner". It
reads M5's progressive-breakdown picture but does not need M5's thermal model
to be finished: growth here is field-driven only.

M6 is the interface-and-release milestone and its scope is fixed (the issue
rules out changes to M1–M6). M7 is a model family on top of the M1 core. It
can proceed in parallel with M6. The M6 CLI runs the ensemble through the
optional [`[growth]` input section](m6-cli.md) (#828). A validation report
row remains separate from the input schema.

Rejected: renumbering so growth sits before the release milestone. It renames
M6 in every existing issue title and design note, for no technical gain.

## 2. Field solve on the lattice

### What the growth loop needs

DBM re-solves the field after every growth step. In the lattice form, the
potential `φ` satisfies the discrete Laplace equation on the free cells, with
`φ` held at each electrode's bias and at the grown path. The path is itself a
conductor: it is equipotential in the ideal-conductor limit, and in the
finite-conductivity case it carries `∇·σ∇φ = 0` inside the grown region
with a conductivity `σ_ch`, solved by this same stencil solver (see "One
owner" below). The per-step solve therefore changes its
**operator** (which cells are pinned, or which cells carry `σ_ch`), not just
its right-hand side. A step adds one cell to the set.

### What was read at the pins

- `geode-fem`: `assembly/electrostatic.rs`, `ElectrostaticSystem::solve`
  factorizes the reduced stiffness with faer's sparse LU on every call
  (`self.k.as_ref().sp_lu()`). The refold variant reuses the assembled `K`
  and re-applies only changed *pinned values* (as the capacitance extraction
  drives it). This is not the reuse that `m3-fields.md` gap 3 asks for, which
  is a factorization reusable across changed `rho` or voltages; the refold
  variant cannot absorb a changed operator. The mesh is tetrahedral (gap
  1: no public 2-D path). `assemble_electrostatic` takes a scalar `eps_r` per
  tet; `∇·σ∇φ = 0` has the same form with `σ` in place of `eps0·eps_r`, so
  an assembly call could in principle serve the conducting path. This was read,
  not run. Re-read at `edfc87d9`, when the pin moved (#816): `solve` still
  factorizes on every call, and the public `ElectrostaticFactor` now reuses
  one LU across changed pinned *values* and a changed `rho` (gap 3 closed);
  it still cannot absorb a changed pinned *set*. Gap 1 is closed upstream for
  2-D, behind the Burn feature frenkel does not compile, so the mesh is still
  tetrahedral here. `assembly::conduction` now solves the steady conduction
  problem on its own.
- `geode-fem` `solver/ksp.rs`: Krylov solvers exist for the complex-symmetric
  driven system (COCG). `solver/iterate.rs` holds generic convergence-loop
  combinators. Neither is a real-SPD Laplace solve on a regular lattice that
  accepts a changing pinned set. This is a claim about names and module docs at
  the pin, not a proof of absence in every file.
- `lindhard`: no Laplace, lattice-field or DBM code (searched for `laplace`,
  `poisson`, `lattice`, `stencil`, `dbm`; the only hits are an atomic-physics
  Poisson density in `lindhard-cli` and crystal-lattice fields in a BCA tally,
  neither a field solver). Re-run at `99484438`, when the pin moved (#794):
  no `laplace`, `stencil` or `dbm` hit; the `poisson` hits are Poisson
  statistics (the Poisson-distributed flight lengths of the BCA and the
  compound-Poisson exposure summaries of `tally/exposure.rs` and
  `lindhard-cli`), the analytic Poisson density of an atomic screening
  function (`electron/elastic/corrections.rs`), and the `lattice` hits are
  the crystal lattice of the BCA and the `lattice_ev` energy channel. None is
  a field solver; the claim stands.

### Decision

**Recommendation: a lattice stencil solver in frenkel, as a written second
field solver, narrowly scoped.** It solves the 5-point (2-D) or 7-point (3-D)
discrete Laplace (or `∇·σ∇φ = 0`, with harmonic-mean face coefficients) on the
cell lattice from #5, with a pinned-set that grows. Scope:

- It is used for the **growth loop only**. Device-geometry fields stay with
  `geode-fem` per `m3-fields.md`; M7 takes those as inputs (boundary values
  and the layer permittivities as a background) and does not re-solve them
  per step.
- It owns no mesh generation and no general geometry: the lattice is the
  percolation lattice.
- Each step warm-starts from the previous potential. The change per step is
  local to the new cell, which is the property that makes a stencil iteration
  cheap and a fresh sparse factorization not.
- A fixed summation and sweep order (a deterministic iteration, for example a
  red-black ordering with fixed-order residual reductions, chosen in the
  implementation issue) so the result does not depend on thread count.

Reasons, each of which stands without the others:

1. The operator changes every step (pinned set grows), so even a reusable
   factorization (gap 3) does not give reuse: the refold path only handles
   changed pinned *values*. This is why the decision does **not** depend on
   gap 3.
2. The geometry is a regular lattice that already exists (#5); tetrahedral
   meshing it adds the meshing step and about 6× the elements for a 2-D case
   (gap 1 workaround) for no accuracy benefit at lattice resolution.
3. The dependency cost of `geode-fem` (gap 4: 242 crates, 3 min cold build, one
   MPL-2.0 crate) is a condition on taking it for M3. M7 should not make it
   a condition on the growth loop too. (Measured at the first pin. Gap 4 is
   closed at the pin of #816: 101 crates on the normal edges and no MPL-2.0
   crate, so the cost is smaller and no longer a licence condition.)

Rejected: reusing `geode-fem` for the per-step solve. It would work on a
Kuhn-split slab with the grown cells pinned, but it re-factorizes every step,
adds a 3-D mesh for a 2-D problem, and ties the growth core to the M3
dependency conditions.

### One owner for `∇·(c∇u) = s` (reconciling #58 and #60)

Three places specify a solve of the same operator: the stencil solver above
(`c = σ`, pinned set growing), #58 (`∇·σ∇φ = 0` in a partly broken region)
and #60 (steady `−∇·(κ∇T) = q`, on the field-map mesh). They differ in
coefficient, mesh and consumer, not in the operator. The decision, by
consumer:

1. **Growth loop, finite channel conductivity: the stencil solver, with a
   per-cell coefficient.** The solver already takes harmonic-mean face
   coefficients, so `σ_ch` in the grown cells is a coefficient field on the
   same solver, not a second solver. #58's solve is **not** a dependency of the
   growth loop. (This is option (a) of #69: one lattice solver, finite `σ`
   handled in it.)
2. **#58 as filed (a broken region in the device-geometry field map):** stays
   on `geode-fem`, where the device field map lives. It is not built for the
   growth loop, and it must not grow a lattice mode. If the lattice and the
   field-map mesh later turn out to be the same grid, #58 for the lattice case
   is the stencil solver and nothing new is written. Whether
   `assemble_electrostatic` serves the conducting path stays **[unchecked]**
   (not run); #58's own design step settles it.
3. **#60 steady heat:** the stencil solver is the *same operator* with `κ` for
   `c`, so it must not be re-implemented. It can serve #60 only if the heat
   problem is on the lattice grid; #60 wants the field-map mesh. That is the
   open point and it is **not settled here**: M7's reasons against `geode-fem`
   (re-factorizing per step, a 3-D mesh for a 2-D problem) are about a solve
   repeated every growth step and need not apply to one heat solve. #60's
   design step decides between "stencil solver with `κ`" and "`geode-fem` on
   the field-map mesh", and records the reason; it must not add a third solver.
   The transient part (mass matrix, time stepper) is outside this note.
   **Settled by #60** (`m5-thermal.md` section 3, "Option C revisited"): the
   heat solve is on the cell lattice, and #60 built the stencil solver itself as
   `frenkel::numerics::stencil` (coefficient per cell, source, pinned set, a
   non-negative diagonal for implicit time steps). The growth loop takes that
   solver; it does not write another.

The interface requirement that follows: the stencil solver takes a
coefficient per cell (or face) and a source, not `σ` by name, so the same
code can carry `κ`. The implementation issue for the solver names it
accordingly.

### If geode-fem gap 3 does not land

Nothing in this note changes. The decision above does not use gap 3 (reason
1). Gap 3 affects only the optional trapped-charge loop in M3 (`m3-fields.md`
gap list), which is unrelated to growth. If gap 3 lands *and* upstream also
offers a cheap update for a changed pinned set (not just changed values),
revisit this decision in a new written note; do not drift into using both.
(Gap 3 landed and is in the pin of #816, as `ElectrostaticFactor`: changed
values and `rho`, not a changed pinned set, `eps_r` or mesh. So the condition
of the last sentence is not met, and nothing changes here.)

### Compatibility with multi-conductor bias (#57)

Bias at several electrodes is a Dirichlet value per electrode, which the
stencil solver supports directly. A **floating** conductor has an unknown
potential fixed by zero net charge; in the stencil form that is a constraint
across the cells of that conductor (a rank-one coupling, handled with the
conductor's potential as one extra unknown). #57 owns that constraint. This
note only requires the solver interface to expose per-conductor pinned values
and per-conductor charge, so #57's floating case can be added without changing
the growth loop. Whether the grown path joins a floating conductor's
equipotential when it touches it is part of the model-form decision in §4.

## 3. Randomness

**Recommendation: draw from the single stream-keying wrapper that #3 (M0)
builds over `lindhard::rng` (ChaCha8, pinned in `CONTRIBUTING.md`). This note
defines no key scheme of its own and calls `lindhard::rng::stream` directly
nowhere.**

How (sample, sub-index) addresses become a stream, the limits on each
address, and the proof that distinct addresses cannot collide are owned by
#3, which also serves M1 (#5) and M2 (`m2-kinetics.md`, section 1). M7 adds
only these facts:

- The address of a growth draw is `(seed, sample, step)`: `sample` is the
  Monte Carlo sample (one run of the growth model) and `step` is the growth
  step `k`. The result depends on those three values and on nothing else.
- A step takes **one** uniform draw (`lindhard::rng::uniform`, reached through
  the wrapper) and picks the new cell by inverting the cumulative growth
  probability over the boundary cells, taken in a fixed (lexicographic
  lattice index) order.
- No generator state is carried from step to step. The draw does not depend
  on how steps are scheduled, and a run can be resumed from any step. This is
  a property of the address, so it holds under whichever mapping #3 chooses
  (packing into the stream index, or seeking within a stream), provided the
  wrapper can return the draw for `(sample, step)` without drawing the
  earlier steps.
- Samples are spread over threads with the per-sample driver pattern of
  `lindhard::rng::run_particles` (fixed chunk size, chunk tallies merged in
  chunk order). The per-step stencil solve uses a fixed sweep and reduction
  order (section 2), so floating-point results are bit-identical across thread
  counts, which is the tested invariant in `CLAUDE.md`.
- Other draws in a sample (for example defect generation) use the same
  wrapper with their own sub-index role. Keeping them from overlapping the
  step draws is #3's collision-freedom criterion, not a check here.

Rejected: one stream per sample with state carried across steps. It is
simpler, but it makes the draw at step `k` depend on every earlier draw, so
a resumed or replayed run must replay from step 0, and it breaks the
"keyed on (seed, index)" rule of `CONTRIBUTING.md`.

## 4. Model forms

**Recommendation: implement growth probability `P ∝ E^η` at boundary cells
as the base model, with an optional threshold field and finite channel
conductivity as the extension. Each is a named parameter with its own
provenance row when it first gets a value.**

- **Base model.** The probability of adding boundary cell `i` is
  `p_i = E_i^η / Σ_j E_j^η`, where `E_i` is the field magnitude at that cell
  (the potential difference to the grown path divided by the cell size `a0`
  in the lattice form) and `η ≥ 0`. `η = 1` is the standard case; `η = 0` is
  Eden-like growth and large `η` is more path-like. Niemeyer, Pietronero and
  Wiesmann, *Phys. Rev. Lett.* 52, 1033 (1984). **[read]** (#702, text in
  full). Their Eq. (3), p. 1034, is this rule written on bonds:
  `p(i,k → i′,k′) = (Φ_i,k − Φ_i′,k′)^η / Σ (Φ − φ)^η` over the bonds from
  the discharge pattern to its empty neighbours, one bond added per step,
  with the potential from the discrete Laplace equation of Eqs. (4)–(5) on a
  square lattice between a central electrode and an outer circle. The
  cell-centred form used here is the same rule with one weight per boundary
  cell (`docs/reports/m7-dbm-statistics.md`, section 3.1); the paper does not
  discuss that choice.
- **Optional threshold and internal channel drop.** Wiesmann and Zeller,
  *J. Appl. Phys.* 60, 1770–1773 (1986), doi:10.1063/1.337219. **[read]**
  (all 4 article pages, Figs. 1 to 5). Section II (p. 1771) generalizes the
  NPW square-lattice bond model (`η = 1`, with diagonal bonds allowed to reduce
  the 45° Manhattan-metric artifact) in two ways: (1) a critical field `F_c`
  such that growth probability is proportional to local field `F_loc` if
  `F_loc ≥ F_c` and zero if `F_loc < F_c`; and (2) a constant internal "hold
  field" `F_s` along the grown tree so a node at path length `s` from the
  electrode is held at Dirichlet potential `V_0 + F_s s` (section III, p. 1773,
  interprets `F_c` and `F_s` via an S-shaped negative differential resistance
  characteristic above critical current density `j_c`). The paper does **not**
  use an ohmic finite channel conductivity `σ_ch`, gives no SI material
  numbers (`F_c` and `F_s` are dimensionless ratios to the initial tip field:
  `F_s = (5/6) F_c` in Fig. 3, `F_s = F_c` in Fig. 4, `F_c = 0.5, F_s = 0` in
  Fig. 5 on `30a`/`40a` 2-D and `20a`/`50a` 3-D needle-plate grids), and works
  on lattice points and bonds rather than cell-centred volumes.
- **Bond-counting weight (one weight per grown-free face).** Screened in
  #192 (`crates/frenkel/examples/m7_dbm_screen.rs`, report section 3.2) and
  not adopted. No read source states this form for DBM: **[unchecked]**. A
  search on 2026-11-07 found no open source that could upgrade it.
- A cell is a candidate only if its field is `≥ E_c` when a threshold is
  set; with finite `σ_ch`, the grown path is a conductor in the solve (the
  stencil solver, §2), so the field at the tip is reduced along the path.
- **Field cutoff (numerical, not physics; added with #63).** The field is
  computed from the solver's potential, so a cell at the origin's potential
  in exact arithmetic (a screened pocket inside a compact cluster) can carry
  a rounding-level field and, at `η = 0`, weigh like any other candidate.
  Each step therefore treats `E_i ≤ E_cut` as zero, with
  `E_cut = c (tol β + (k + 1) ε V_max) / h`: `tol` the solver tolerance,
  `β = h² |b|` the scale of the solve's right-hand side, `k` the
  iterations, `ε` the double-precision machine epsilon, `V_max` the largest
  conductor voltage magnitude and `c = 16`. For a single-cell pocket
  `|u_i − v_origin| ≤ tol β` follows from the residual test, and the second
  term bounds rounding (Higham 2002, §2.2, **[textbook]**). `c` is a safety
  factor about one decade above the bound. The derivation, and what the
  cutoff costs, are in the `dbm` module documentation.
- **Finite channel, budgets and the finite-mode cutoff (added with #178).**
  - *Channel.* In finite mode grown cells are free stencil cells with
    coefficient `ratio = σ_ch / σ_d`; dielectric cells keep 1 and every
    conductor stays pinned (§2, "One owner", item 1; `numerics::stencil`
    unchanged). A candidate's field is the stencil's face flux over the
    candidate's own coefficient, `w |u_i − u_j| / h` with
    `w = 2 ratio / (1 + ratio)` to a grown cell and 1 to a pinned one, so it
    is slice 1's field wherever the neighbour is pinned.
  - *Large-ratio limit.* The finite fields converge as `ratio` grows (about
    as `1 / ratio`) but not to the ideal mode's: the ideal path holds its
    potential at the cell centres, the finite limit fills the grown cells to
    their faces, half a cell closer to every candidate. On a 15 × 15 test
    with a 3-cell path the largest relative difference is 0.28 and does not
    shrink with `ratio`.
  - *Conventions: what to compare with what.*
    - `Channel::Ideal` is the **reference convention**: slice 1, kept bit
      for bit, and the mode the fractal-dimension validation (#64) runs on.
    - `Channel::Finite` at large ratio is **not** a refinement of ideal
      mode and must not be compared with it. Compare finite runs only with
      other finite runs, and expect the half-cell offset: about 28% at the
      tip on the 15 × 15 test, smaller as `h / gap` shrinks.
    - Finite mode itself **mixes the conventions**: conductors, the origin
      included, stay pinned at their cell centres, while high-ratio grown
      cells fill to their faces. The path resistance's `n_path + 1` count
      below has the same root.
    - **No paper read so far settles which convention is right.** Wiesmann
      and Zeller (1986) is **[read]** (in full for #683, 2026-12-03) and
      leaves the choice open: the paper works on lattice points and bonds
      rather than cell-centred volumes, and prescribes the potential
      `V_0 + F_s s` at every point of the grown structure (section II,
      pp. 1770–1771) instead of solving a finite-conductivity channel, so
      it does not say where a channel's equipotential sits relative to a
      lattice cell. Niemeyer, Pietronero and Wiesmann (1984) is now
      **[read]** (#702) and, working on lattice sites and bonds (Eqs. (3)–(5)),
      does not settle the choice either; Pietronero and Wiesmann (1984) and
      the Kupershtokh streamer models stay **[unchecked]**.
    - **Decision (2026-11-07, #187): keep the conventions as they are
      (option 1), no code change.** Ideal mode stays the reference; finite
      mode is compared only with finite mode; the mixed centre/face
      convention inside finite mode and the `n_path + 1` resistance count
      stay as documented, and move together if they ever move. Reason, on
      the evidence available on 2026-11-07: the decision needs a primary
      source, and none could be read. A search on 2026-11-07 reached
      bibliographic records, abstracts and citing papers for Wiesmann and
      Zeller (1986) and Niemeyer, Pietronero and Wiesmann (1984), but no
      full text of either, and nothing on the Kupershtokh streamer models.
      That decision changed no mark and took no equation or number from any
      of them. Options 2 and 3 are not chosen on physics grounds alone:
      option 2 breaks slice 1's bit identity, and option 3 needs a stencil
      change or a half-cell geometry shift that would also move the
      `n_path + 1` count. **Revisit** when a full text is read: the
      question is whether a source fixes where the channel's equipotential
      sits relative to the lattice cell. A reconciliation test (finite
      large-ratio limit against ideal, at `ratio <= 1e6`, with a tolerance
      that is a stated function of `ratio`) belongs to that change, not to
      this one. No data enters the tree, so `docs/data-provenance.md`
      gets no row.
    - **Revisited 2026-12-03 (#683): the decision stands.** Wiesmann and
      Zeller (1986), the first candidate source read in full, does not fix
      where the equipotential sits relative to a lattice cell, so the
      conventions stay as they are and no reconciliation test is added.
      The other candidate sources are still unread; the **Revisit** clause
      holds for each of them.
  - *Cutoff.* Re-derived (the issue's option (a)), not restricted: the
    same form, with `β` weighted by each free cell's coefficient (a grown
    cell next to a conductor carries `ratio` in `b`) and divided by the
    diagonal floor `f = min(1, 2 ratio / (1 + ratio))`. A single-cell
    pocket's offset from the face-weighted mean of its neighbours is at most
    `tol β / f`; the bound is tested at `ratio` 1, 10, 1e3 and 1e6. Cost:
    the cutoff grows up to about `ratio` times the ideal one, because the
    solver's relative stop is against that larger `|b|`. Ideal mode keeps
    slice 1's cutoff bit for bit.
  - *Ratio ceiling.* Because the cutoff grows with `ratio`, at the default
    `tol = 1e-12` it starts to drop real candidates from about `1e8` (1.4%
    of the `η = 1` weight lost on a 61 × 61 plate origin), loses 83% at
    `1e9`, and from `1e10` to `1e12` runs end as `NoCandidate` after one
    cell (Judge measurements on PR #186). Physical ratios are `1e15` or
    more, so finite mode refuses any ratio above `MAX_CONDUCTIVITY_RATIO =
    1e6` with `DbmError::ConductivityRatioAboveCeiling`: two decades below
    the first loss, one below the last clean measurement (`1e7`). Nothing is
    lost by it: the fields differ by `1.18e-3` between `1e4` and `1e6` on
    the convergence test, about `1 / ratio`. **Use the ceiling for any larger
    physical ratio**, and scale the recorded path resistance by
    `σ_ch,passed / σ_ch,physical`. The onset is set by `ratio · tol`, not
    `ratio` alone (at `ratio = 1e6`: `tol = 1e-9` keeps 7 of 79
    candidates, `1e-8` silently changes the growth, `1e-6` stops as
    `NoCandidate` after one cell; Judge measurements on PR #186), and the
    solver tolerance is a user input. Finite mode therefore also refuses
    `ratio · tol > MAX_RATIO_TOLERANCE_PRODUCT = 1e-6` with
    `DbmError::RatioToleranceProductAboveCeiling { ratio, tolerance }`:
    the `1e6` ceiling at the default `tol = 1e-12`, and two decades below
    the measured onset (`ratio · tol ≈ 1e-4`) at any tolerance. Ideal mode
    needs no such check.
  - *Path resistance* (finite mode, the issue curator's definition, with
    the count changed): `(n_path + 1) h / (σ_ch h²)` along the parent chain
    of the contacting cell, cross-section `h²` also in 2-D. The `n_path + 1`
    faces are origin → first cell, the `n_path − 1` internal faces, and last
    cell → counter-electrode: the stencil gives a free–pinned face the free
    cell's coefficient over the full `h`, because conductors are pinned at
    cell centres. On a line this is exactly the engine's network resistance
    (tested against a stencil solve). This **overrides the issue's literal
    `n_path h/(σ h²)`**, which omits the two conductor faces, falls below
    the network's own series value (by half at `n_path = 1`), and so
    contradicts the issue's upper-bound requirement. Series resistors
    **[textbook]**; by Rayleigh monotonicity (Doyle and Snell 1984,
    **[textbook]**, not re-read) `(n_path + 1)` units are an upper bound on
    the resistance of the stencil network, with conductor surfaces at cell
    centres. A step-0 contact keeps `R = 0`: a pinned–pinned face carries
    no stencil resistance.
  - *Charge and energy* (ideal mode with a permittivity, the curator's
    definitions): `Q_k = ε Σ (u_i − u_j) h` over the faces of conductor `k`
    to free cells, the grown set counted with the origin, and
    `W = ½ Σ V_k Q_k` (Gauss's law, Jackson §1.11, **[textbook]**, not
    re-read). A budget stops the run at the start of a step, after its
    solve, when `|Q_origin|` or `W` reaches it; the state after the last
    permitted cell is not solved. Budgets and charges are refused in finite
    mode, where the terminal flux is a current. Wiesmann and Zeller (1986) is
    now **[read]** (#683) and defines neither terminal charge/energy budgets
    nor an ohmic `σ_ch` stencil (it prescribes a Dirichlet path-length drop
    `V_0 + F_s s` on a bond lattice, so it also leaves #187's cell-centre vs
    cell-face stencil convention open); Pietronero and Wiesmann (1984) and the
    Kupershtokh streamer models stay **[unchecked]**.

Rejected: building an anisotropic or time-dependent growth law (a rate per
cell) now. The roadmap needs the published model first, and a rate law is
a second model family that M2's kinetics interface may already cover.

### Citation verification

Checked on 2026-11-05 (bibliographic records and abstracts) and updated in
#683 when the full text of Wiesmann and Zeller (1986) was read from the fleet
paper library.

| Citation | Mark | What was checked |
|---|---|---|
| L. Niemeyer, L. Pietronero, H. J. Wiesmann, "Fractal dimension of dielectric breakdown," *Phys. Rev. Lett.* 52, 1033 (1984) | **[read]** | Full text (#702, 2026-12-06, fleet paper library), doi:10.1103/physrevlett.52.1033, pp. 1033–1034 and Table I. Eq. (3) is the growth probability over the bonds from the pattern to its empty neighbours; Eqs. (4)–(5) the discrete Laplace equation on a square lattice. The simulation gives `D = 1.75 ± 0.02` at `η = 1` (five samples of about 5000 points); `D ≈ 1.7` is the Lichtenberg-figure experiment of p. 1033. No number enters the code. |
| J. L. Vicente, A. C. Razzitte, M. C. Cordero and E. E. Mola, "Statistical mechanics of dielectric breakdown," *Physica A* 261, 309 (1998), doi:10.1016/S0378-4371(98)00316-1 | **[read]** | Full text (#702, fleet paper library). The same `η` model between a pin tip and a planar counterelectrode (Eqs. (1)–(2)), and a Boltzmann-weight description of discharge-pattern ensembles of fixed mass (Eq. (3), Figs. 3–7). It prints no fractal dimension and no branching ratio, so nothing is taken from it. |
| H. J. Wiesmann, H. R. Zeller, "A fractal model of dielectric breakdown and prebreakdown in solid dielectrics," *J. Appl. Phys.* 60, 1770–1773 (1986) | **[read]** | Full text, DOI 10.1063/1.337219, sections I–III (pp. 1770–1773) and Figs. 1–5. Confirms the threshold rule (`P ∝ F_loc` for `F_loc ≥ F_c`, `0` for `F_loc < F_c`, at `η = 1`). Shows the internal drop is a constant hold field `F_s` (`V = V_0 + F_s s` along path length `s`), **not** an ohmic finite channel conductivity `σ_ch`; dimensionless inputs only. |

Niemeyer, Pietronero and Wiesmann (1984) is **[read]** here (table above), and
Pietronero and Wiesmann (1984) (`doi:10.1007/BF01012949`)
and the Kupershtokh streamer models stay **[unchecked]**. Per `CONTRIBUTING.md`, an implementation issue upgrades a mark
before it uses a number from either paper, and takes no equation from an
**[unchecked]** source. They are **not** added to the roadmap's reading list
(which is for verified citations). The "about 1.7" target in M7's done-when
was re-checked against the primary source in #702: the paper simulates
`1.75 ± 0.02` at `η = 1` for about 5000 points and measures `D ≈ 1.7` on a
Lichtenberg figure.

## 5. Sub-issues and dependencies

The tracker lists the issues and their state. The dependency facts this note
adds:

- #5 (M1 lattice, defect generation, percolation): the lattice the growth runs
  on and the first-connection state it starts from. Needed by the stencil
  solver and the growth loop.
- #57 (multi-electrode bias, floating conductors): per-conductor bias and the
  floating constraint (§2). Needed by the three-conductor done-when.
- #61 (per-conductor bias schedules): bias that changes during a run. Needed by
  the bias-schedule statistics.
- #58 is not a dependency (§2, "One owner").

The follow-up implementation issues (growth loop, stencil solver, records and
statistics) are filed after this note merges; this note does not file them.

Records per run, as in #59: which conductors the path connects, its
resistance, and the step at which each contact formed. Stopping: contact with
any conductor, or a step, charge or energy limit.

## 6. Landing on a third conductor: the estimate (issue #355)

The question: a path grows from the origin conductor `O` (potential `V_O`)
between a counter electrode `C` (`V_C`) and a third conductor `T` (`V_3`).
Which one does it touch first? The outcome of a run is its **first contact**:
`T` alone, `C` alone, or both in the same step. Runs stop on the first
contact (`StopSet::AllButOrigin`), so the touched set of the record is the
first-contact set. DBM carries no time axis, so no time to contact is
defined; the cost reported is the step count and the terminal charge
(section 4, "Terminal charge and energy").

**Estimate (derived here, before the check that uses it is coded).** Take
the base model of section 4, `p_i = E_i^eta / sum_j E_j^eta`. Idealise the
first stage of growth as a competition between two channels leaving `O`,
one towards `T`, one towards `C`. Let `d_k` be the distance from `O` to
conductor `k` (the nearest pair of cells, in cells) and `Delta V_k =
|V_O - V_k|`. For a uniform gap the field is exactly `Delta V_k / d_k`, and a
tip that has not yet grown sees, to leading order, that value in the
direction of `k`. With the field ratio

`r = (Delta V_3 / d_3) / (Delta V_C / d_C)`

a step goes towards `T` with probability `r^eta / (1 + r^eta)`. Taking that
as the probability that the path ends on `T`:

`P_3 ~ r^eta / (1 + r^eta)`.

What follows from the formula, without data:

- `r = 1` gives 1/2. In a mirrored geometry with `V_3 = V_C` this is exact
  by symmetry (`P_3 = P_C`), and it is tested as such.
- `r > 1` (the third conductor nearer than the counter electrode along the
  field lines, or at a higher bias) gives `P_3 > 1/2`; `r -> 0` gives
  `P_3 -> 0`, so a distant third conductor leaves the two-electrode
  outcome.
- A larger `eta` sharpens the dependence: `eta -> infinity` is a step at
  `r = 1`.
- `eta = 0` (Eden-like, field independent) is **outside** the formula: the
  weights no longer depend on the field, so the estimate does not apply and
  is reported as not applicable.

What it neglects, so it is an estimate and **not** a prediction whose
agreement is claimed: the finite extent and orientation of the conductors,
the bending of a path that must go sideways to reach `T`, and the feedback
of growth (a channel that advances raises its own tip field and suppresses
the other, which moves the observed probability away from 1/2). No closed
form for the contact probability of the non-linear stochastic process was
obtained, and no source read for this project gives one. The report
therefore prints the estimate beside the observed probability and its
Wilson interval, and says whether the estimate lies inside the interval; a
disagreement is a result, not a defect to tune away. The estimate cites no source, so it carries no citation mark; the base-model form it starts from stays **[unchecked]** (section 4).

**Permittivity.** `DbmSpec` carries no permittivity per region: the lattice
stencil is uniform (coefficient 1 for every dielectric cell) and the single
`DbmOptions::permittivity` only scales the terminal charges, not the growth.
A sweep over film and surrounding permittivities is therefore not
expressible on `main`; the report shows that the outcomes do not depend on
the one permittivity and that the charges scale with it, and says that a
contrast between film and surroundings needs a per-region coefficient in the
stencil (not designed here).

## 7. Landing statistics for the percolation model, and a second path (issue #368)

Two questions that section 6 (first contact of DBM growth) does not answer.
Each element below is marked **standard** (a textbook construction),
**modelling choice** (made here, no source read for this project gives it)
or **[unchecked]** (named after a paper whose full text was not read; nothing
is taken from it). No rate law from a paper is used.

### 7.1 Percolation with several conductors and a per-cell field

`percolation.rs` draws defects in a uniformly random order and detects a
cluster joining a top and a bottom layer. The three-conductor geometry of
section 6 has an origin `O`, a counter electrode `C` and a third conductor
`T`, none of them a layer. The definition:

- **Conductors are metal (modelling choice).** Their cells are never
  defective: defects are generated in the oxide cells only. A cell of the
  oxide lattice is every grid cell outside the three conductors.
- **Touching (modelling choice).** A defective cell touches conductor `k`
  when a face neighbour of it is a cell of `k` (the `Face` neighbour rule;
  the same rule that joins defective cells to each other). A defective
  cluster touches `k` when any of its cells does.
- **Outcome (modelling choice).** Defects are added one at a time. The run
  ends at the first defect after which a defective cluster touches `O` and
  `T`, `O` and `C`, or `O`, `T` and `C`. The outcome is `T` alone, `C` alone,
  or both (the same defect closes both chains: the tie of section 6). A
  cluster that joins `T` to `C` without touching `O` is not an outcome: the
  stressed origin is the end of the chain, as in the DBM growth. If every
  oxide cell with a positive weight is defective and no chain exists, the
  outcome is "neither".
- **Connectivity (standard).** Incremental union-find (Tarjan 1975,
  `percolation.rs`) with one node per conductor instead of the two electrode
  nodes: `Detector::with_conductors`. There is no second detector.
- **Per-cell field (modelling choice).** The field enters the order of
  generation, not the geometry. Defect `i` is drawn with probability
  proportional to the weight `w_i = (E_i / E_max)^eta` among the cells not yet
  defective, `E_i` the field magnitude at oxide cell `i`. `eta = 0` or a
  constant field gives `w_i = 1`: the uniform order, so with a uniform field
  the outcome follows the geometry alone, which is the limit check. The
  power-law form is the form of the DBM growth weight (section 4), so one
  exponent serves both models; it is not a rate law of a paper. The E-model
  (rate exponential in `E`) and the power-law model of the time to
  breakdown in the literature are **[unchecked]** and are not used; a run with
  either form is a different weight function, not a different method.
- **The field `E_i` (standard discretisation).** The Laplace solution of the
  lattice stencil of section 2 (`numerics::stencil`, coefficient 1, the three
  conductors pinned at their potentials, no flux through the outer faces,
  no grown path), differentiated by the central difference over face
  neighbours, `E = |grad u|`. The field of the *grown* path is not part of
  it: the percolation model has no growth, so the defects do not feed back
  on the field. That omission is the main difference from the DBM model.
- **Draw (standard, modelling choice for the use).** Sequential sampling
  without replacement with probability proportional to weight, by one
  uniform variate of `(seed, sample, draw)` descending a binary sum tree
  (`percolation::WeightedOrder`); no new random-number stream
  (`docs/architecture.md`). A cell with weight 0 is never drawn.

### 7.2 A second path after a first one

A first DBM path grows from `O` until it touches `T` or `C`. The question is
whether a later growth from the same grown set reaches the other one.

- **No new growth routine.** The second run is `dbm::run_with` on a spec whose
  origin conductor is the original origin cells plus the first path's cells
  (`DbmRecord::grown`), stopping on contact with the other conductor only
  (`StopSet::Only`). Confirmed by a small run
  (`tests/landing_percolation_second_path.rs`): the landed conductor is
  touched at step 0 and does not stop the run, and no second-path cell is a
  first-path cell.
- **The rule for the first path's conductivity (modelling choice).** The
  first path is an *ideal* conductor at `V_O` (the origin's potential). Its
  contact with the conductor it landed on is **not** a short: that conductor
  keeps its own potential. A short would put the origin net and the landed
  conductor at one potential, and with `V_O != V_C` no bias would be left to
  grow in. The result is therefore the limit of a first path far more
  conductive than the dielectric.
- **Finite first path: not expressible.** `Channel::Finite` applies to cells
  grown by the run; `dbm::run_with` takes no pre-grown set, so a resistive
  first path would need a new input to the growth loop. It is not added here
  (the loop is designed once). The report states the result for the ideal
  rule only; no claim is made for a resistive first path.
- **Second seed.** The second run uses `derived_seed(seed)` (`mix64` of
  `seed` xor a constant), because streams carry no purpose field
  (`crate::rng`, "Keying").
- **Same event or a pulse.** The model has no time axis, so "a later growth
  from the same event" and "a growth in a later pulse" are the same
  construction: a fresh growth with independent draws from the grown set. No
  difference between the two is modelled.

### 7.3 What the results mean

Observed probabilities are outputs of the lattice models on assumed
geometries (`docs/data-provenance.md`). No published value is compared with
them; nothing here is a prediction for a device.

## Open questions

- Whether the lattice solve needs a multigrid or a Krylov method at the lattice
  sizes the validation uses. The decision in §2 fixes the discretization and
  the determinism rule, not the iteration; the implementation issue picks it
  and measures.
- Whether a contact with a floating conductor merges equipotentials (§2, §4).
  #57 owns the answer; this note requires only that the solver interface can
  express it.

## Data provenance

No constant or dataset enters the tree with this note, so there is no row for
`docs/data-provenance.md` (the file does not exist yet; M0 creates it). The
first parameter values (`η`, `E_c`, `σ_ch`) get rows in the issues that
introduce them.

No data tables or code from any closed or copyleft simulator were used.
