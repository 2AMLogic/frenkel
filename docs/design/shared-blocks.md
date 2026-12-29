# Shared blocks, material schema, structure file and two interchange formats

Status: decision note, issue #532. No code. It records frenkel's answer to each
of the ten proposals a cross-engine survey made about frenkel, so that the
survey's rows can be settled and so that `CLAUDE.md`'s rule — "a block is
designed once; designing the same thing a second time takes a written
decision" — has the written decision it asks for on each one. Section 11 is a
follow-up (issue #781): the answer to three revised proposals, on model and
pair records, on the effective mass and on signed band offsets. Section 12 is
a second follow-up (issue #787): the disposition of an SI value with a string
quotation of the printed form, which replaces section 7's answer on units,
and of `lindhard`'s damage export v2. Section 12.3 records the follow-up
that took its reader (#794). Section 13 is a third follow-up (issue #817):
the answer to four questions on the proposed structure file, which completes
section 8 — one lattice constant and one lateral extent, a square
cross-section, an open bottom layer and the permittivity pick rule.

Source marks follow `CONTRIBUTING.md`, "Citation marks". Sections 1 to 10 take
no number from any paper: every claim in them rests either on a file in this
tree, cited `file:line`, or on a decision already written in another note.
Section 11 re-reads the two sources of the material entries and quotes what it
read, naming the copy it read. Section 12 takes no number from a paper either:
it rests on files in this tree, on arithmetic repeated in binary64, and on one
public format document read at a named commit. Section 13 is the same
without the document: files in this tree and arithmetic repeated in binary64,
and no library record read.

Line numbers are as of this note's commit, and section 11's are as of
`origin/main` at `108346c`. Section 7's count of eV values is of `88ad4e9`,
where sections 1 to 10 were written; section 12.1 re-counts it. Section 12's
line numbers are as of `869bd68`, and section 13's as of `origin/main` at
`b597c76`. The survey read frenkel at
`621968223ae64e6fb0a262ab9316aae3204020db`.

## Naming

The survey covers five engines. Only two of them are named here, because they
are the two in the Tier A table of `CONTRIBUTING.md` and therefore the two
frenkel may depend on: `geode-fem` and `lindhard`. The others are "a sibling
engine". The repository that holds the survey, the material library and the
interchange formats is "the shared repository"; it is not a dependency of
frenkel and is not named.

## Summary

| Item | Answer | In one line |
|---|---|---|
| 1. Value-with-provenance type | agreed with condition | Keep `frenkel::parameter`; the shared type is a serialization shape reached by a conversion. Both sub-proposals agreed **for the shared record**. |
| 2. Citation marks | agreed with condition | The vocabulary may move; `CONTRIBUTING.md` keeps the definitions a frenkel contributor reads, and a mark is not renamed or redefined without a frenkel issue. |
| 3. Gauss-Legendre quadrature | agreed with condition | Record the owner so a fifth copy is not written by accident. frenkel offers no stability guarantee and asks no engine to migrate while it is private and at version `0.0.0`. |
| 4. Regular-grid elliptic solve | agreed with correction | The operator, the discretisation and the ownership are right. The caller count is wrong and the floating-conductor mode is missing. |
| 5. geode-fem field-solve consumption | agreed | Correct as written, for the whole of `fieldmap`, not only its top module. One nuance in section 5. |
| 6. Heat conduction | agreed | Nothing moves, and the condition is the right one. Of the three reasons frenkel recorded against `geode-fem` for this solve, one had expired and another was rewritten at the pin bump (#816). |
| 7. Material library | agreed with condition; **no** to joules-with-an-eV-comment | Store the source's own number in the source's own unit, with the unit a normative per-value field and `eV` a permitted unit. Four of frenkel's own 25 distinct eV values do not survive the round trip through joules. |
| 8. Per-layer cell size | **no** | One cell size per layer is the wrong level: frenkel's one-lattice path refuses a stack whose layers disagree. The stack wants one `a0` and one lateral extent, and the per-layer thickness must be a whole number of cells. |
| 9. Field map (format 1) | agreed, not needed yet | `cell_average` is the more useful form **only if** the format names the weighting and says the magnitude is averaged, not the vector. A per-element file is acceptable when element volumes are derivable. |
| 10. Dose and defect map (format 2) | agreed with condition | `density`, not `dose_gy`. Per-voxel rows; a producer aggregate is welcome as an addition, never instead of the rows. |

## The two corrections

### A. The README status line

Correct and fixed in this change. The line said "pre-alpha, no code yet"; the
tree holds 201 Rust files (`git ls-files '*.rs' | wc -l`) across the milestones
of `docs/roadmap.md`, two of which (M0, M8) are marked **done** and the rest
**partly** in that file's "Status at a glance". The new line says what the tree
holds and still links `docs/roadmap.md`.

### B. The geode-fem pin drift, and the check this note owes

Confirmed, in the half that can be confirmed from here.
`crates/geode-core/src/assembly/conduction.rs` and
`.../assembly/thermoelastic.rs` are **absent** at the pin
`48fc4fea06ea057a86a3ed1601b0e5bca4f1fa14` of the Tier A table
(`git cat-file -e` against the pinned tree: `fatal: path ... does not exist`).
That they are **present at `geode-fem` head**, and what they contain, is
reported in issue #532 and was not verified here: no tree at head was
available, and no file of either commit was read.

**No action now.** `CONTRIBUTING.md` already carries the rule this triggers:
"Changing a pin means re-reading each engine at the new commit, updating this
row, and re-checking every note that relies on an 'exports' claim."

**The check owed at the next `geode-fem` pin bump.** Re-read
`docs/design/m5-thermal.md` section 3, "Option C revisited" (line 237). That
section chose `frenkel::numerics::stencil` for the heat solve over `geode-fem`
and gives three reasons (`m5-thermal.md:261-275`). The pin's "No heat equation"
claim is load bearing for the **second** of them, which ends "A search of the
pinned tree for a heat equation or thermal conductivity found nothing"
(`m5-thermal.md:271-272`). If the new pin exports a conduction assembly, that
sentence is false at the new pin and must be rewritten, and the choice
re-argued on what survives. Section 6 below says what survives — and records
that the **first** of the three reasons has **already** expired for an
unrelated reason, and should be struck in the same edit.

**The check, made at the pin bump (issue #816, 2026-12-24).** The pin moved,
and `geode-core` is now taken without its default features, so the Burn
stack is not compiled. At the new revision the heat-conduction API is
exported and compiled: `geode_core::assembly::thermal::solve_thermal`, a
steady solve of `div(k grad T) = -q` on a tetrahedral mesh, with a
conductivity and a heat source per tetrahedron and fixed-temperature node
sets, returning the nodal temperature, the per-tetrahedron flux and an
energy balance (`crates/geode-core/src/assembly/thermal.rs`, `solve_thermal`
at line 123; `assembly/mod.rs`, lines 134–135, lists `thermal` and
`thermoelastic` outside the `tensor` gate). The adjacent
`assembly::conduction` is the steady DC conduction solve
`div(sigma grad phi) = 0`. There is no transient heat solve and no thermal
capacity matrix. The sentence reason 2 ends with is therefore false at the
new pin, and the three reasons were rewritten on what survives in
`docs/design/m5-thermal.md` section 3: the lattice solve stays. The first
fact of this correction was re-read at the same time: `conduction.rs` and
`thermoelastic.rs` are present at the new pin, both exported.

## 1. The value-with-provenance type: `agreed with condition`

**Answer: keep `frenkel::parameter`.** The shared record is a *serialization
shape*, reached by a conversion written when frenkel first reads parameters
from a file — the M6 change `docs/architecture.md:144-146` already names. frenkel
does not delete `parameter` and does not take the shared type by a pinned
reference.

**Why not the pinned reference.** Two reasons, in order of weight.

1. *The dependency could not exist in a public frenkel.* `CLAUDE.md` plans this
   repository public under MIT. `CONTRIBUTING.md` ("Everything else") allows a
   dependency only from crates.io or as a pinned sibling engine, and
   `deny.toml:41-50` encodes that as exactly two allowed git sources, both
   public. A pin to a private repository would fail `cargo deny check sources`
   in CI today and would not resolve for an outside user after the repository
   goes public.
2. *`Parameter` is a compile-time type, not only a record.* `Parameter::new`
   (`crates/frenkel/src/parameter.rs:256`) is a `const fn` that panics on
   invalid input, so an invalid `const` parameter is a compile error — that is
   how `constants` and `materials` are validated with no test. `Parameter` is
   also `Copy` (`parameter.rs:186`), and callers throughout the tree copy it
   freely. A record whose shape is fixed by what deserializes from a file has
   neither property to offer: it is built at run time, so its validation is a
   run-time check, and it owns its strings, so it is not `Copy`. Taking it by
   a pinned reference spends both today, on every `const` parameter in
   `constants` and `materials`, to buy a file format frenkel does not read
   until M6; converting at the boundary spends neither. That is not an
   argument against owned strings in the shared record. It is the reason the
   shared record and `frenkel::Parameter` stay *distinct types* with a
   conversion between them — which is not a second parameter type inside
   frenkel, the thing `docs/architecture.md:144-146` rules out.

**The two changes proposed on top, answered separately.**

- **Owned strings: agreed, for the shared record.** A library read at run time
  needs them, and `docs/architecture.md:144-146` already names the same change
  for frenkel at M6. One concrete cost to record now, because it is the thing
  that will make the M6 change bigger than it looks: `Parameter` derives `Copy`
  (`parameter.rs:186`), and every caller in the tree copies it freely. The
  natural minimal form, `Cow<'static, str>` for the unit and the source key,
  keeps the `const fn` constructor working for the literal case but is not
  `Copy`. Whether M6 pays that, splits the type, or boxes the owned case is an
  M6 decision; this note only records that it is the decision M6 faces and that
  it is frenkel's to make, not the shared repository's.
- **Folding in `Reported`'s `kind` and `location`, plus `conditions`: agreed,
  and frenkel's own data argues for the `conditions` split specifically.**
  `materials.rs:90-100` already pairs a `Parameter` with `kind` and `location`,
  and the doc comment of `location` reads "Table, equation, figure or page in
  the source, **and the stated conditions** (phase, film, method)". So frenkel
  today packs two different things into one free-text string, and its entries
  show the seam: `"RW15 Table 1 (p. 5); candidate gate dielectric, phase not
  stated"` is a location (`Table 1, p. 5`) and a condition (`phase not stated`)
  joined by a semicolon. Splitting them is a correction of frenkel's shape, not
  an addition to it.
- **The optional named-published-form temperature dependence: `not yet`, and
  harmless.** No frenkel consumer reads a temperature-dependent material
  parameter from data today; `kappa` reaches the heat solve as a constant
  `Parameter`. frenkel will ignore the field if it is absent and ignore it if
  it is present, so it costs nothing to define now. The condition for frenkel
  caring is a temperature-dependent `kappa`, which `docs/design/m5-thermal.md`
  lists as out of scope for the field solve.

**One addition frenkel asks for, which falls out of the note's own hard
cases.** See section 7, "What the two hard cases require": the uncertainty
needs a provenance of its own. frenkel cannot express that today
(`Parameter::uncertainty` is one `Option<f64>` with no source), and the shared
record is the right place to fix it rather than inherit the gap.

**The two shapes of uncertainty must survive the conversion.** `Some(0.0)` means
exact, `None` means not stated (`parameter.rs` module docs, "Uncertainty").
A format that writes a missing uncertainty as `0.0` would silently promote every
unstated uncertainty to "exact". The shared record must keep the three states:
stated, exact, absent.

## 2. Citation marks: `agreed with condition`

**Answer: no objection to the vocabulary moving. Two conditions.**

1. **`CONTRIBUTING.md` keeps the definitions.** The six marks are defined at
   `CONTRIBUTING.md:78-89` and are operative in frenkel's own process one line
   later: "An implementation issue upgrades any mark other than **[read]**
   before it uses a number from that source" (`CONTRIBUTING.md:91-93`). They
   are used 663 times across `docs/` and `crates/`, including in the Notes
   column of `docs/data-provenance.md`. frenkel will be public while the shared
   repository is private, so a reader of a public frenkel must be able to look
   up what `[re-derived]` means without access to a repository they cannot
   reach. The shared repository adopting the same six marks is good; frenkel
   pointing at it for their meaning is not.
2. **A mark is not renamed or redefined without a frenkel issue.** Because the
   marks are load bearing in 663 places and because `[read]` gates whether a
   number may be used at all, a change of meaning in the shared vocabulary is a
   change to frenkel's data rules. Adding a seventh mark is cheap; changing one
   of the six is not.

Moving the vocabulary causes frenkel no problem beyond those two. frenkel keeps
using the marks unchanged.

## 3. Gauss-Legendre quadrature: `agreed with condition`

**Answer: frenkel accepts being recorded as the reference implementation, and
declines the expectations that normally come with being an owner.**

What is true: `frenkel::numerics::quadrature` is public
(`crates/frenkel/src/lib.rs`, `pub mod numerics`), computes rather than
tabulates ("Nodes and weights are computed, not tabulated",
`numerics/quadrature.rs:1-7`), takes nothing from a licensed table ("Nothing is
copied from any source", same header), and has the typed `QuadratureError`.

What frenkel will not undertake:

- **No stability guarantee.** The workspace is at version `0.0.0`
  (`Cargo.toml:16`). Nothing here is released, and `numerics` changes when a
  milestone needs it to.
- **No migration ask.** frenkel will not ask any engine to drop its own copy.
  The survey's counter-argument is the right one: forty lines of textbook
  arithmetic cost less than a pin between two engines that otherwise do not
  depend on each other.
- **No dependency in the other direction is possible today.** frenkel is
  private. An engine that is public cannot pin it.

frenkel agrees with the survey's own conclusion: the useful form of this record
is a rule in the shared repository, applied if and when that repository ships
code. Until then the value of naming an owner is exactly the value the survey
claims for it — a fifth copy is not written by accident — and frenkel is happy
to be the name. No expectation is created that frenkel does not want, because
no expectation is accepted.

## 4. Regular-grid elliptic solve: `agreed with correction`

The description is right in its substance and wrong in one count.

**Right, and confirmed by reading `crates/frenkel/src/numerics/stencil.rs`:**

- The declaration. Line 1-2: "The cell-lattice stencil solver: the single owner
  of `m u - div(c grad u) = s` on a regular grid of cubic cells."
- Cell-centred finite volumes on cubic cells of edge `h` (line 14).
- Harmonic-mean face coefficients, `c_ij = 2 c_i c_j / (c_i + c_j)`, with the
  series-resistance derivation (lines 26-30).
- Pinned cells holding a Dirichlet value at the cell centre, and the face to a
  pinned neighbour using the free cell's coefficient over the whole centre
  distance (lines 31-34).
- Homogeneous Neumann outer faces, with a fixed outside expressed by pinning
  the outermost cells (lines 35-36).
- That it is the shared block by a **written** decision, not by accident:
  `docs/design/m7-growth.md` section 2 ("One owner") assigns the operator, and
  `docs/design/m5-thermal.md` section 3 records that issue #60 built it to that
  interface because M7 was blocked.

**Correction 1: the caller count.** "Three callers and three meanings of `c`"
understates both. The call sites in the library are:

| Call site | `c` means | Mode |
|---|---|---|
| `dbm.rs:1160` | `sigma` or `eps` (growth loop) | `solve`, warm-started |
| `dbm.rs:1163` | same | `solve_floating` |
| `thermal/field.rs:392` | `kappa` (steady heat) | `solve` |
| `thermal/field.rs:443` | `kappa` (transient heat) | `solve` with the diagonal `m = rho c / dt` |
| `percolation_landing.rs:190` (in `lattice_field`) | **1**, a dimensionless weight | `solve` |

So there is a **fourth** meaning of `c`: the Laplace case where `c` is a bare
weight and the solve is of `div(grad u) = 0` with conductors pinned
(`percolation_landing.rs:165-177`). `dbm_landing`, `dbm_stats` and
`dbm_validation` reach the solver through `dbm`, and the integration tests
call it directly. The correct statement is that the solver names no physical
quantity and each caller supplies its own `c` — which is what `stencil.rs:10`
already says, and is a stronger claim than an enumeration that can go stale.

**Correction 2: the floating-conductor mode is missing from the description.**
`solve_floating` (`stencil.rs:55-71`) holds one set of pinned cells at a common
*unknown* potential fixed by its net charge, solving it by superposition
`u = u0 + V_F w` with `V_F = (Q_F - Q(u0)) / Q(w)`. It is the lattice analogue
of the Maxwell-capacitance elimination of the unstructured field map
(`fieldmap::conductors`), it is two sequential solves so it keeps the same
determinism, and it is part of this block. A survey row that omits it would let
somebody write a second floating-conductor elimination on a regular grid, which
is precisely the accident the row exists to prevent.

**Why the block is easy to miss is also worth recording.** The survey is right
that the name says neither "sparse" nor "solve". It is reachable from
`docs/architecture.md`'s module table, under `numerics`.

## 5. The geode-fem field-solve consumption: `agreed`

Confirmed against `crates/frenkel/src/fieldmap.rs`, clause by clause:

- `-div(eps0 eps_r grad phi) = 0`, solved by `geode_core::assembly::electrostatic`'s
  P1 assembly and sparse solve, "taken by the pinned reference in the Tier A
  table of `CONTRIBUTING.md`" (lines 15-18). The pin is `Cargo.toml:42`.
- "No solver is written here" (line 18).
- frenkel builds the mesh: `refine^3` equal hexahedra per lattice cell, each
  split into six tetrahedra along the main diagonal, the conforming Kuhn split,
  so a cell holds whole tetrahedra of equal volume (lines 19-22).
- The cell value is the **plain mean of the magnitude** `|E|` over the
  tetrahedra of the cell, stated as a modelling choice, and never a point value
  because the field at a convex conductor corner is singular (lines 26-34).

Two additions, neither a correction:

1. **The record holds for the whole of `fieldmap`, not only its top module.**
   `fieldmap::multi_electrode` and `fieldmap::conducting` both import
   `geode_core::assembly::electrostatic` directly; `fieldmap::crossed_strips`
   is a geometry on the same mesh. No second field solver exists anywhere under
   `fieldmap`.
2. **One nuance, so the claim is not overread.** `fieldmap::conductors` does
   contain a solve frenkel wrote: a small dense elimination for the potentials
   of floating conductors from the Maxwell capacitance matrix (its module
   header says so). It is an `N x N` dense solve over the conductors, not a
   field solve, and `N` is the number of conductors. "No field solver is written
   here" is exact; "no solver" is a shade too strong.

Also confirmed, and worth keeping in the survey because it explains an absence:
the pinned assembly carries the vacuum permittivity itself (`fieldmap.rs:38-39`),
which is why `constants::VACUUM_PERMITTIVITY` does not appear in the field map
even though every other milestone takes its constants from `constants`.

## 6. Heat conduction: `agreed` — undecided, and the condition is right

frenkel agrees to be recorded as `undecided`, agrees with the condition
("whichever engine first needs heat conduction on an unstructured mesh should
own it"), and agrees that nothing moves until a consumer asks. frenkel keeps
`thermal` (lumped) and `thermal::field` (the regular-grid solve on
`numerics::stencil`, `thermal/field.rs:31-36`).

**One correction to frenkel's own note, which this item makes visible.**
`docs/design/m5-thermal.md:261-275` gives three reasons against `geode-fem` for
the heat solve. Their state today:

| Reason | State |
|---|---|
| 1. "It is not a dependency of frenkel. Taking it is the M3 coupling issue (#65), which carries the conditions of `docs/design/m3-fields.md` (gap 4: the build stack and one MPL-2.0 crate). A heat solve should not take those on first." | **Expired.** |
| 2. `assemble_electrostatic` bakes `eps0` into the element stiffness, so steady heat would have to pass `kappa / eps0` as `eps_r`; the transient needs a mass matrix and a first-order stepper the pin does not have; and "a search of the pinned tree for a heat equation or thermal conductivity found nothing". | Stands at the pin. Its **last sentence** is what correction B's pin bump must re-check. |
| 3. The consumer is per lattice cell, so a cell-lattice solve gives the rate laws a temperature per cell with no sampling step. | Stands, and is not about `geode-fem` at all. |

Reason 1 has expired because #65 landed: `Cargo.toml:42` pins `geode-core`,
`crates/frenkel/Cargo.toml` depends on it, `fieldmap.rs` uses it, and the
MPL-2.0 exception it was protecting against is now recorded in
`CONTRIBUTING.md:119` ("Everything else"). The cost that reason was avoiding
has already been paid for another purpose.

This is **not** a reason to move the heat solve: reasons 2 and 3 are the
substantive ones and both stand. It is a reason to rewrite that paragraph, and
the right moment is the pin bump of correction B, when reason 2's last sentence
has to be re-checked anyway. Both edits are to `docs/design/m5-thermal.md`
section 3 and should be one change.

**Done, at the pin bump (issue #816, 2026-12-24).** Correction B's check was
made, and `docs/design/m5-thermal.md` section 3 now carries the three reasons
as they stand at the new pin, in one change. Reason 1 is struck as expired.
Reason 2 is rewritten: the pin exports a steady heat-conduction solve, so the
`kappa / eps0` disguise and "found nothing" are gone, and what survives is
that the solve is steady only and gives a nodal temperature on a tetrahedral
mesh, where the rate laws read a temperature per lattice cell. Reason 3
stands unchanged. The lattice solve stays.

## 7. Material library: `agreed with condition`, and **no** on joules

### The schema

The three rules kept verbatim are the right three, and frenkel confirms each
against its own code:

- **Every value every read source reports, not one pick.** `materials.rs:3-7`
  and `MaterialSet::spread` (`materials.rs:170`), which returns the smallest
  and largest reported value "across sources, phases and kinds".
- **A quantity a source does not give is absent, never filled in.**
  `materials.rs:25-27`: no source read gives an electron effective mass for
  HfO2 or Al2O3, and `values()` returns an empty list rather than a default.
- **The phase is part of the identity.** frenkel agrees — and records that this
  is a **change** for frenkel, not a confirmation. Today the phase is prose
  inside `location` (`materials.rs:33-36`: "noted in each entry's `location`
  where the source states it"), so two entries that differ only by phase are
  distinguishable by a reader and not by a program. Making phase a field is an
  improvement frenkel would adopt at the conversion of item 1.

The provenance column set (**Name | Value | Unit | Where used | Source |
Uncertainty | Notes**, `docs/data-provenance.md:25-35`) being adopted wholesale
is fine, and the **Notes** column matters more than it looks — see below.

### What the two hard cases require

Both hard cases are correctly chosen. Reading frenkel's own rows for them gives
three requirements the survey should state explicitly.

The `KAPPA_SIO2` row (`docs/data-provenance.md:58`) records, besides the value
and the citation, three different kinds of thing:

1. **A condition the source does not state** — "the table ... does not say
   whether the value is a thin-film one; not known to be thin-film". A
   `conditions` field that can only hold stated conditions cannot say this. The
   schema needs the *absence* of a stated condition to be expressible, and
   distinguishable from "the condition was not transcribed".
2. **A caveat about the source's own consistency** — "The paper's samples with
   this row are SiOxNy; the table labels the row SiO2". This is neither a
   location nor a condition: it is a statement about the source. The adopted
   column set already has the right home for it, **Notes**, provided Notes is a
   normative field of the record and not dropped as commentary.
3. **A usage restriction** — "Test and doc-example input only, not a library
   default". This one should **not** go in the shared library, and the survey's
   own rule explains why: "the library stores all and picks none", so there are
   no defaults for an entry to be excluded from. The restriction is a statement
   about frenkel's tree, and it stays in frenkel's provenance row. A schema
   that carried it would be carrying a consumer's policy as shared data.

The `ReadOff` entries give the third requirement, and it is the one frenkel most
wants. The 0.1 eV on every `Kind::ReadOff` entry is "an estimate of the reader,
not a number a source states" (`materials.rs:102-104`, and again at
`materials.rs:37-40`). frenkel cannot express that: `Parameter` carries one
`Option<f64>` uncertainty with no provenance of its own, so an uncertainty
quoted by a paper and an uncertainty estimated by whoever read the figure are
the same field. **The shared record should give the uncertainty its own source
or kind.** It is cheap now and it is exactly the distinction a second reader of
the library will need and cannot reconstruct.

### The joules-or-eV question: **no** to the proposed form

The proposal is joules in the file with the eV value in a non-normative comment
field. frenkel's answer is **no**, and the counter-proposal is: **the unit is a
required, normative, per-value field, and `eV` is a permitted unit for an
energy.** Store the number the source printed, in the unit the source printed
it in.

frenkel's present convention, for the record: the unit travels with the value
and is checked, not assumed. `Parameter` holds a `unit` field
(`parameter.rs:187-193`); `parameter::unit` is "the unit labels a `Parameter`
is checked against, defined once" (`parameter.rs:113-120`); and
`Parameter::expect_unit` (`parameter.rs:299`) turns a mismatch into a typed
`UnitMismatch` error. Energies are stored in whichever unit is right for the
quantity: `unit::ENERGY` is `"J"` and is documented "(not eV)", while every
entry in `materials.rs` is built with the literal `"eV"` (`materials.rs:106-127`),
and `materials.rs:28` states "Energies are in eV and positive". So frenkel has
already met this question and answered it this way.

Three reasons, in order of weight.

1. **A non-normative comment cannot be checked, and the number that can be
   checked is the one the source printed.** The whole point of
   `CONTRIBUTING.md`'s data rule is that a number can be checked back against
   its paper. A reader checking `BandGap = 5.8` against RW15 Table 1 is doing a
   one-step comparison; a reader checking `9.2926244772e-19` is doing
   arithmetic first, and the digits past the source's two are not the source's.
   Putting the checkable form in a field the format declares non-normative
   inverts which of the two numbers is the data.
2. **The round trip loses the source's number, and frenkel has examples.** The
   eV-to-joule factor is exact (`q` is exact under the 2019 SI;
   `crates/frenkel/src/constants.rs:20-21` records that `lindhard::units::J_PER_EV`
   *is* the elementary charge's value), but the `f64` product is rounded.
   Of the 25 distinct eV values in `materials.rs`, **four do not survive**
   `v -> v * q -> / q`: `1.7`, `3.4`, `3.5` and `6.2` come back as
   `1.6999999999999997`, `3.3999999999999995`, `3.5000000000000004` and
   `6.199999999999999`. `3.4` is a real entry (RW15 Fig. 28, the staggered
   HfO2 bar read off as 1.5 / 3.4). A library whose stated rule is that it
   never fills in a number the source did not give should not manufacture
   sixteen digits where the source printed two.
3. **It is the same judgement the library already makes elsewhere.** "The note
   defines no default pick, deliberately: that would bury a judgement inside
   shared data." Choosing a canonical unit for a quantity, and demoting the
   source's unit to a comment, is the same kind of buried judgement in a
   smaller place.

**Conditions on the counter-proposal**, so that "any unit" does not become no
rule at all:

- **The permitted unit set is closed and declared in the format document**, with
  the exact spelling of each label. frenkel does this for most units
  (`parameter::unit`) and has a gap worth naming as the warning: `"eV"` and
  `"m_e"` are used as bare string literals in `materials.rs` and are **not** in
  `parameter::unit`, so frenkel has two label vocabularies and only one of them
  is defined once. The shared format should not inherit that.
- **The conversion factor for each permitted non-SI unit is named normatively**
  — for `eV`, the CODATA elementary charge — so that two consumers converting
  the same file get the same joules.
- **A consumer may refuse a unit it does not know**, rather than guessing. That
  is what `expect_unit` does.

frenkel is one of the three engines asked. It answers for itself only, and
notes that the cost of the counter-proposal falls on whichever consumer wants
joules: one multiplication by `q` at the boundary. That is routine here —
`conduction` multiplies by `constants::ELEMENTARY_CHARGE.value()` wherever an
eV figure meets a model written in joules. `materials` itself has no in-tree
consumer yet, so the eV-to-joule boundary for the material sets is not written
and the conversion of item 1 is where it will land.

## 8. Structure file: the per-layer cell size is the wrong shape: **no**

**Answer: a per-layer cell size is not the right extension.** The quantity is
real and the structure file does need it, but it belongs at the **stack** level,
and it is not the only thing the lattice needs.

The reasons are all in frenkel's own types.

1. **A lattice is four numbers, not one.** `Lattice` holds `nx, ny, nz, a0`,
   with `area` and `thickness` derived (`crates/frenkel/src/lattice.rs:186-193`;
   `Lattice::from_cells(nx, ny, nz, a0)` at `lattice.rs:287`). A per-layer `a0`
   on its own does not determine a layer's lattice: the lateral extent is still
   missing.
2. **frenkel's one-lattice path refuses layers that disagree.**
   `Stack::one_lattice` returns `StackError::LayersDiffer` when a layer's
   lateral cell counts or its `a0` differ from layer 0's
   (`crates/frenkel/src/stack.rs:306-307`). This is the path where a breakdown
   path must cross the whole film, which is the configuration a multi-layer
   structure file is most likely to be describing. So a format that makes the
   cell size per-layer makes it easy to write a file frenkel must reject. The
   independent-layer path (`Stack::run`, each layer its own `Lattice`) does
   tolerate differing layers, so "per-layer" is *expressible* in frenkel — but
   the shape the format advertises should be the one that works everywhere.
3. **The thickness must be a whole number of cells.** A layer thickness in
   metres is only usable if `thickness / a0` is an integer within
   `lattice::INTEGER_TOLERANCE`; otherwise `LatticeError::NotInteger` or
   `BelowOneCell`. The format cannot fix this, but it should say that a
   consumer may refuse a file whose layer thicknesses are not a whole number of
   its cells, so that the failure is a documented one rather than a surprise.
4. **Refinement is not a structure-file quantity at all.** `FieldMapSpec::refine`
   (`crates/frenkel/src/fieldmap.rs:86`) is a *field-solve* setting: it splits
   each lattice cell into `refine^3` hexahedra for the mesh handed to
   `geode-fem`, and it does not change the lattice. It belongs to the solve
   request, not to the structure. The survey is right that `mesh_size` is a
   different quantity from `a0`; `refine` is a third, and none of the three
   substitutes for another.

**The shape frenkel asks for:** one stack-level `cell_size` (`a0`, metres) and
one stack-level lateral extent (either a cell count pair or an area; frenkel
accepts both and derives the other, `Lattice::from_parameters` /
`from_cells`). If the format wants per-layer flexibility for consumers that do
per-layer independent solves, make it an **optional per-layer override of the
stack-level value**, so that the common file is the one every consumer can
read and the unusual file is visibly unusual.

Everything else frenkel needs from the structure file is already there or
already proposed: thickness, `eps_r`, and the thermal properties via a material
key. `StackLayer { lattice, eps_r }` and `fields::Layer` do read as a
projection of the layout schema, as the survey says.

## 9. Field map (format 1): `agreed`, and frenkel is not blocked

Confirmed: frenkel gets this field in process through the pinned crate
(`Cargo.toml:42`, `fieldmap.rs:15-18`) and is not waiting on the format.
Ordering it last of the four is right.

**The question asked — `cell_average` or per-element `cell_centre`?**

**`cell_average` is the more useful form for frenkel, but only if the format
states two things the proposed shape does not.**

1. **What is averaged.** frenkel averages the **magnitude** `|E|`, not the
   vector (`fieldmap.rs:26-29`), and its own header records that the two differ
   near a corner. `quantity = e_field` plus `sample_location = cell_average`
   does not distinguish `mean(|E|)` from `|mean(E)|`. These are different
   numbers wherever the field turns, which is exactly where anyone asks for a
   field map. The format must say which, per quantity.
2. **The weight.** frenkel's plain unweighted mean is correct *only because* the
   Kuhn split gives each cell whole tetrahedra of **equal volume**
   (`fieldmap.rs:19-22`). On any mesh that does not have that property the
   correct cell average is volume weighted, and a producer writing
   `cell_average` from a general unstructured mesh would be writing a different
   quantity under the same name. The format should require volume weighting and
   say so.

**A per-element file is acceptable as the general form**, on one condition:
each sample must carry its element volume, or the file must reference the mesh
so volumes are derivable. The proposed `grid = mesh` variant (a reference to a
Gmsh MSH 4.1 file plus its SHA-256) already satisfies that, so the general form
costs the format nothing extra — a consumer that wants a different average can
compute it, and a consumer that wants the producer's can read `cell_average`.

**One practical note on the structured variant.** A structured `cell_average`
file is only directly useful to frenkel when the file's grid *is* frenkel's
lattice: `origin`/`spacing`/`dims` with `spacing = a0` and `dims = (nx, ny, nz)`.
Anything else needs a resampling rule, which frenkel does not have and which
would be a new block under `CLAUDE.md`'s rule. Not a request — just the
condition under which the format is zero-work for this consumer.

**The optional `eps_r` column: useful, and for a second reason.** Besides
telling a consumer which side of an interface a sample is on, it lets a reader
check that the file's dielectric boundaries line up with the stack it means to
apply them to: frenkel's permittivity is one value per *layer*
(`FieldMapSpec::eps_r`, `fieldmap.rs:79-81`), so an `eps_r` column is a direct
cross-check against the structure file of item 8.

The rest of the proposed shape (`format_version`, `quantity`, `kind` with
`frequency_hz`, fixed units per quantity, `length_unit_m`, producer provenance
reusing `spec_sha256` / `mesh_sha256`) frenkel has no objection to.

## 10. Dose and defect map (format 2): `agreed with condition`

The gap is real and correctly described. frenkel's radiation model takes one
absorbed dose per layer in Gy (`LayerDose { dose_gy, field, yield_ }`,
`crates/frenkel/src/radiation.rs:264-272`; `density(dose_gy, field, y, anneal)`,
`radiation.rs:343`), `lindhard` writes energy deposited per voxel in eV, and
frenkel holds **no mass density anywhere**: `git grep -n "kg/m\^3\|kg m\^-3\|mass
density\|mass_density" -- crates docs` returns nothing. So the conversion
cannot be done today by either side, and this is the one concrete
engine-to-engine gap. Ordering it first is right.

### Question 1: `dose_gy` or `density`? **`density`.**

frenkel asks for a **mass-density column** (kg/m^3), and does the division
itself. `dose_gy` is welcome as an *additional* optional column but should
never be the only one.

1. **Provenance.** Every number that enters frenkel as data needs a row in
   `docs/data-provenance.md` with a source (`CONTRIBUTING.md`, "Data"), and in
   code a `Parameter` whose `Source` is a citation, a formula, or `Assumed`. A
   `dose_gy` column is a number the producer computed from a density frenkel
   never sees: frenkel could write neither the citation nor the formula, and
   would have to record it as `Assumed` — which `CONTRIBUTING.md` reserves for
   numbers nobody can source, not for numbers somebody else sourced and did not
   tell us. A `density` column is a **material** datum: it has a paper, it
   belongs in the material library of item 7, and frenkel's own division is then
   a `Source::Formula`.
2. **It is checkable.** With a density per voxel, frenkel can compare the file's
   density against the material library for the same material and refuse a
   mismatch. With a dose, there is nothing to compare.
3. **Reproducibility.** `CONTRIBUTING.md`: "Reproducibility is a feature."
   `D = E_dep / (rho V)` performed by the consumer is one visible, auditable
   line; performed by the producer it is invisible in the output and changes
   silently when the producer's material table changes.

**The honest counter-argument, and why it does not change the answer.** A voxel
that straddles a material boundary has no single density, and the producer
knows the geometry and frenkel does not. That is a real argument — but it is an
argument for the producer writing its own volume-weighted **density** for that
voxel, which keeps the geometry knowledge where it belongs *and* keeps the
conversion where it can be checked. It is not an argument for writing dose.

### Question 2: per-voxel or per-layer? **Per-voxel rows.**

1. **A per-layer summary buries a judgement in shared data.** "Per layer" needs
   an aggregation rule — the mean over the layer, the mass-weighted mean, the
   worst voxel — and each gives a different lifetime. Choosing one in the
   producer is the same mistake as a default pick in the material library, which
   item 7 rules out on purpose.
2. **The format has no notion of a layer.** Layers belong to the structure file
   of item 8. A per-layer section would couple format 2 to that file and to a
   layer indexing both sides must agree on. Voxel rows plus
   `origin_m`/`spacing_m`/`dims` need no such agreement.
3. **frenkel can consume voxels, at a cost it is willing to pay — stated
   plainly.** `initial_defects` already accepts a per-cell input, but as an
   explicit list of defective cells (`InitialDefects::cells`,
   `initial_defects.rs:13-14`), not a per-cell *density*: the internal
   `Population` is `Uniform(f64)`, `ByLayer(Vec<f64>)` or `Cells(Vec<u32>)`
   (`initial_defects.rs:96-99`). A per-voxel dose map would therefore need a
   per-cell density variant and a `radiation` entry point beside the per-layer
   one. That is frenkel's work, inside frenkel, with no change to the
   percolation core — not a cost the format should be shaped around.

**The condition.** The grid must be stated precisely enough to resample without
guessing, and frenkel asks that the **structured** form stay mandatory for this
format: `origin_m`, `spacing_m`, `dims`, as v1 already has. frenkel's cells are
cubes of edge `a0` on a lattice; resampling an unstructured dose map would be a
new block under `CLAUDE.md`'s designed-once rule, and frenkel would rather not
open it for this.

**And the free "both".** If a producer wants to publish an aggregate as well,
make it an **optional additive section whose aggregation rule is named in the
header**, never a replacement for the rows. A consumer that wants the
producer's rule reads the section; a consumer that wants its own reads the
rows; nothing is lost either way.

### The other three v2 changes

- **Neutral banner plus a `producer` key: agreed.** No cost to frenkel, and it
  is the right shape for a format more than one engine writes.
- **An optional `concentration_<n>_<sym>` column in m^-3: no objection, with one
  condition** — the format document must state that a reader **ignores unknown
  columns**. Without that rule every added column is a breaking change and the
  `format_version` has to move for each one. frenkel will ignore it.
- **Dropping `units` as a fixed string in favour of per-column units in the
  format document: agreed**, and frenkel would go further in the same direction
  for the *values* the file carries, per item 7: a unit that can only take one
  value is not a unit, it is a version field, exactly as the survey says.

### The v1 decisions proposed kept

frenkel agrees with all of them, and notes that two match rules it already
enforces on itself: `seed` and `input_sha256` in the header are the same
reproducibility contract as the CLI sweep manifest (engine version and commit,
resolved inputs, seeds, output hashes); and excluding the NRT model damage
estimate "because it is a model value, not a tally" is the same line
`docs/data-provenance.md` draws when it refuses simulator output as a source.

## 11. Follow-up (issue #781): records, masses, signed offsets

Three revised proposals arrived after section 7. Each gets a disposition and
its reason here: a record shape for material, model and pair values (11.1),
the effective mass split into a density-of-states and a conductivity quantity
(11.2), and the band offsets as signed differences over an ordered pair
(11.3). Reader implementation, schema changes and catalog migrations are out
of scope, and no Rust changes.

**What was read, and from which copy.** RW15 and G12 carry **[read]** for the
tree since #283 (`docs/roadmap.md`, "Starting reading list"). For this
section each was re-read in the parts named, from the copy named.

- RW15: sections 2.3, 4.1, 4.4, 5.1 and 6.6, Tables 1 and 3, Figs. 28 and
  33, and references [9], [103], [105], [108] and [160]–[186] in the author's
  manuscript. Its table and figure numbers match `materials.rs`. Publisher
  pagination remains unchecked. [Cambridge manuscript](https://www.repository.cam.ac.uk/bitstreams/1108cccd-120f-49db-9629-a42a11aa25ec/download)
- G12: sections 3 and 4 (pp. 533–535), the mass table (p. 534), the conclusion
  and the references in the Russian original (Usp. Fiz. Nauk 182, 531
  (2012)). The publisher's English translation (Phys.-Usp. 55, 498 (2012))
  confirms the catalog's citations on pp. 500–501. [Russian original](https://ufn.ru/ufn12/ufn12_5/Russian/r125d.pdf#page=3) · [English translation](https://ufn.ru/ufn12/ufn12_5/ufn125d.pdf#page=3)
- The primary sources behind G12's masses were not read. Only their titles
  were checked, in Crossref records, so they stay **[unchecked]**.

### 11.1 Model and pair records

| Proposal | Disposition | In one line |
|---|---|---|
| A reported value or a model, per material or pair | agreed | Both, side by side. A model is a record of its own and never replaces the reported values it was fitted to. |
| Versioned equation and its publication | agreed with condition | The identity is the publication and the equation's place in it. A version is welcome only if it resolves to that. |
| Fitted set: publication and location | agreed | frenkel's fitted sets are already keyed that way; the location becomes a field instead of a doc comment. |
| Convention on each independent variable | agreed | A bare number loses three conventions frenkel's own data carries: a field defined as `V / d`, a thickness that is an EOT, a stress polarity. |
| Own unit per coefficient | agreed | Every coefficient already carries its own unit label. |
| Own provenance row per coefficient, keyed by subject, form, fitted set and slot | agreed with correction | Each row carries the coefficient's publication and location. The subject must also admit a test structure. |
| Several sets and no default | agreed | This is frenkel's first rule for material data. |
| Ordered pair for an interface | agreed with condition | The signs are settled in 11.3. The phase of each member is part of the pair's identity. |
| Host material plus dopant species | deferred | frenkel holds no dopant value and plans no dopant block, so there is nothing to test the shape against. |
| Three condition states | agreed | It is the distinction section 7 asked for, and frenkel's entries show all three today, in prose. |
| Source number in its normative unit | carried forward | Section 7's answer stands, and `kinetics` shows why. |

**The versioned equation.** frenkel names an equation by its publication and
its place in it, and prints it as the paper prints it beside the crate's own
notation. `crates/frenkel/src/kinetics/sqrt_e.rs:23-68` reproduces Chen et
al. (2006), p. 51, Eqs. (2) and (6c), and Suzumura et al. (2006), p. 487,
Eqs. (3) and (6), then maps both onto `Ea(E)` and `TF(E, T)`. That is the
identity a shared record should carry. The condition: a version number is a
label on it, and it has to resolve to a page and an equation number, so that a
re-reading of the paper moves the version and not the other way round.

**Independent variables.** Three conventions from frenkel's own rows. The
field axis of Chen et al. is the stress voltage over their 0.1 µm line
spacing (`chen_2006::SPACING`, `sqrt_e.rs:151-156`), and `g_fit` carries the
printed √V slope to √E at that spacing (`sqrt_e.rs:202-213`). The Nicollian
thicknesses are EOTs (`docs/data-provenance.md`, the rows marked "thickness is
EOT"). A stress has a polarity (`docs/validation/polarity-stack-data.md`). The
convention on each variable belongs beside its unit in the record.

**Coefficient provenance and identity.** Each coefficient has its own
provenance row keyed by subject, form, fitted set and slot. The row carries
the publication and exact location of the coefficient alongside its unit.
For Chen et al., `EA_SLOPE` comes from Fig. 3 on p. 47, while the theoretical
`BETA_S` comes from p. 48 (`sqrt_e.rs:171-191`). The fitted-set citation
identifies the fit and the coefficient rows preserve where each value came
from.

frenkel's fitted sets are `chen_2006` and `suzumura_2006` (`sqrt_e.rs:146-252`).
`IonFlux` chooses the Schottky or Poole–Frenkel prefactor
(`sqrt_e.rs:254-263`). Slots such as `EA0`, `EA_SLOPE`, `BETA_S`,
`K_PF_STRUCTURE_A` and `K_PF_STRUCTURE_B` each have their own unit. Suzumura
et al. fit each structure as a whole. A is FSG with a SiN cap and B is SiOC
with a SiC(N,O) cap (`sqrt_e.rs:216-220`). They interpret the 4.9 they fit
for Structure A as the permittivity of the interface between the two films,
which is where frenkel files it (`materials.rs:84-88`, `339-341`). The
subject key must therefore admit a test structure alongside materials and
pairs.

**Conditions.** The `location` strings show the three states. RW15 Table 1
supplies a stated phase, sapphire (`materials.rs:278`), and a stated
processing condition, atomic layer deposition (`materials.rs:286`). Table 3
also supplies ALD for its 2.2 eV entry, which the catalog transcribes
(`materials.rs:289`). The HfO2 permittivity entry explicitly marks the phase
unstated because RW15 Table 1 gives no phase (`materials.rs:259`). For the
2.8 eV Table 3 entry, the catalog gives the Ludeke citation and leaves its
processing condition untranscribed (`materials.rs:288`). RW15 §4.4 cites
Ludeke [167] for alumina made by oxidation. Fig. 28 labels the 4.9 eV
barrier Al2O3 and leaves phase unstated. The catalog infers corundum from
the 8.8 eV gap (`materials.rs:290`). Record that inference in **Notes**, the
normative field agreed in section 7. A usage restriction such as “test
input only” stays in frenkel.

**Units, carried forward.** `chen_2006::EA0` is printed as "about 2.38 eV" and
stored as `2.38 * ELEMENTARY_CHARGE.value()` in `"J"` (`sqrt_e.rs:161-169`).
`BETA_S` is printed in `eV(cm/V)^(1/2)` and stored in `"J (m/V)^(1/2)"`
(`sqrt_e.rs:181-191`). The printed number survives only in the doc comment.
The shared record keeps the printed number in its printed unit as the
normative value and the SI value as a derived one. That is section 7's answer,
and nothing in the revision withdraws it.

### 11.2 Effective mass: neither quantity, for all three entries

**Answer: the sources of the three SiN entries support neither a
density-of-states mass nor a conductivity mass. Both interchange quantities
stay unassigned for each entry.** G12 names its definitions, and they are two
others.

| Entry | Value (free-electron mass units) | G12 pages | Definition the source uses | Density-of-states mass | Conductivity mass |
|---|---|---|---|---|---|
| `materials.rs:306` | 0.4 | Russian p. 533, English p. 500, §4 | experimental **tunnelling** mass (Russian original), amorphous nitride, lower end of 0.4 to 0.5 | unassigned | unassigned |
| `materials.rs:307` | 0.5 | the same sentence | the same, upper end | unassigned | unassigned |
| `materials.rs:308` | 0.5 | Russian pp. 534–535, English p. 501, §4 | calculated **band-curvature tensor component** for the lighter of two conduction bands degenerate at Γ, basal-plane directions, alpha-Si3N4 | unassigned | unassigned |

**Finding 1, the 0.4 entry.** Russian p. 533 calls the experimental range
for amorphous nitride a tunnelling effective mass for electrons and holes
and gives `m_e* ≈ m_h* ≈ (0.4–0.5) m_e` [15–19]. The starred symbols denote
the effective masses. The unstarred `m_e` is the free-electron mass. English
p. 500 gives the same range and omits the qualifier “tunnelling”. The value
0.4 is the lower endpoint of this reviewed range. References [15–19] are
tunnelling-current studies by their titles and remain unchecked. The Russian
description supports a tunnelling mass, so both interchange quantities stay
unassigned. [Russian p. 533](https://ufn.ru/ufn12/ufn12_5/Russian/r125d.pdf#page=3) · [English p. 500](https://ufn.ru/ufn12/ufn12_5/ufn125d.pdf#page=3)

**Finding 2, the 0.5 entry.** This is the upper endpoint of the experimental
range for amorphous nitride in the same sentence (Russian p. 533, English
p. 500). The Russian text's tunnelling classification applies to both
endpoints. Both interchange quantities stay unassigned.

**Finding 3, the calculated 0.5 entry.** The table on Russian p. 534 and
English p. 501 lists components of the effective-mass **tensors** of
electrons and holes in units of the free-electron mass, for the directions
perpendicular and parallel to the axis of the hexagonal prism. For
alpha-Si3N4 it gives the electron mass as 0.79 parallel to the axis (Γ–A) and
as **0.5** and 1 perpendicular to it (Γ–K; Γ–M), and the hole mass as 0.5
parallel (M–L) and 6 perpendicular (M–Γ; M–K). Its note says the two
perpendicular electron values are for two bands degenerate at the bottom of
the conduction band at Γ. The light-electron sentence (Russian p. 535,
English p. 501) gives `m_e* ≈ 0.5 m_0` with degeneracy accounted for and
compares it with the experimental range. The value is one component of the
curvature mass of the calculated dispersion E(k) (Fig. 3), for one
band and in one plane of directions. A density-of-states mass would need
the full constant-energy surface and band degeneracy. A conductivity mass
would need a carrier transport average. G12 supplies a directional curvature
component, so both interchange quantities stay unassigned. The Russian
table note and the text in both editions agree that the degeneracy lifts
perpendicular to the prism axis. The English table note says “along the
hexagonal axis”. The documented directions for this component follow the
table entries (Γ–K and Γ–M) and the discussion in §4. [Russian pp. 534–535](https://ufn.ru/ufn12/ufn12_5/Russian/r125d.pdf#page=4) · [English p. 501](https://ufn.ru/ufn12/ufn12_5/ufn125d.pdf#page=4)

**What frenkel's own consumer takes.** A tunnelling layer holds one mass per
carrier, and both are tunnelling masses (`conduction/profile.rs:49-50`,
`:77`). Findings 1 and 2 are of the definition frenkel's code reads. Finding 3
is not: it is a curvature component of a crystal.

**Unresolved, with the reason.** The table names no calculation. G12 cites
[10]–[13] for the band structures of the two phases in general, and [10] and
[11] (Ren and Ching 1981, Xu and Ching 1995) for the electron masses those
papers overestimated. Which calculation the table's components come from is
not stated, and neither paper was read.

**Catalog wording and citation.**

- The location strings of the first two entries say "experimental
  m_e = m_h = 0.4 to 0.5 m_0" and drop the word "tunnelling"
  (`materials.rs:306-307`), which is the one word that says what the quantity
  is.
- frenkel's unit label `"m_e"` means the free-electron mass
  (`materials.rs:126-128`, `210-217`). This is the interchange unit for all
  three entries and corresponds to G12's unstarred `m_e` or `m_0`.
- The source states the range for electrons and for holes. frenkel stores the
  electron only.
- The table also lists 0.5 for the parallel hole component (M–L) of
  alpha-Si3N4. The catalog entry is the lighter perpendicular electron
  component. English p. 501 contains both the table and the light-electron
  sentence and is the correct citation for `materials.rs:308`.

### 11.3 Signed band offsets: the mapping is confirmed

**The convention.** For an ordered pair (A, B), ΔEc = Ec(A) − Ec(B) and
ΔEv = Ev(A) − Ev(B). Reversing the pair reverses both signs. frenkel stores
neither difference. It stores two positive barrier heights to Si: "Energies
are in eV and positive. A band offset is the offset to Si"
(`materials.rs:58`), `ConductionOffset` being the "Conduction-band offset to
Si" and `ValenceOffset` the "Valence-band offset to Si"
(`materials.rs:122-125`). The conversion is one rule:

```text
ΔEc(dielectric, Si) = +ConductionOffset
ΔEv(dielectric, Si) = −ValenceOffset
```

**Sapphire.** The +4.9 eV is what Fig. 28 prints beside the Al2O3 bar. The
bar runs downward from the Si valence band, which is the figure's energy
zero, and is labelled 4.9. The signed offset is frenkel's derivation from
that: ΔEv(sapphire, Si) = −4.9 eV and ΔEv(Si, sapphire) = +4.9 eV. The
conduction side keeps its sign: ΔEc(sapphire, Si) = +2.8 eV, the Table 1 row
"Al2O3 sapphire", and ΔEc(Si, sapphire) = −2.8 eV. The identity
Eg(A) − Eg(B) = ΔEc − ΔEv holds on both orders:

| Pair (A, B) | ΔEc | ΔEv | ΔEc − ΔEv | Eg(A) − Eg(B) |
|---|---|---|---|---|
| (sapphire, Si) | +2.8 | −4.9 | +7.7 | 8.8 − 1.1 = +7.7 |
| (Si, sapphire) | −2.8 | +4.9 | −7.7 | 1.1 − 8.8 = −7.7 |

**The provenance of the 4.9.** RW15 §4.4 discusses Fig. 28 with the
MIGS/CNL model of eq. (16), and the figure caption credits the predicted
barriers to Robertson [9]. The 4.9 eV barrier is a model prediction reproduced
in RW15. In frenkel, `kind` is `ReadOff` because the figure is how the value
was obtained, with an estimated 0.1 eV reading error. The `location` records
that the source value was predicted. [RW15 Fig. 28 caption](https://www.repository.cam.ac.uk/bitstreams/1108cccd-120f-49db-9629-a42a11aa25ec/download#page=46)

**Source conventions.** RW15 Table 1 gives the conduction offset on Si
with the sign used for ΔEc(dielectric, Si). Fig. 28 draws each listed
dielectric valence edge below the Si valence edge and labels the positive
barrier magnitude (lines 267, 290 and 305). Fig. 33 plots energy levels with
the HfO2 valence edge at zero. The 3.2 eV catalog barrier (line 268) is read
as the Si valence level at about 3.18 eV minus the HfO2 valence level at 0 eV.
The signed offset takes those levels in the reverse order for (HfO2, Si).
The conversion negates all four stored `ValenceOffset` values and keeps the
sign of all thirteen stored `ConductionOffset` values. Frenkel's hole-offset
input likewise expects a positive energy when the layer's valence edge lies
below the electrode Fermi level (`conduction/profile.rs:112-114`).

**The check of all seventeen offset entries.** Each was read against its
cited table or figure in the manuscript copy. A bar is the drawn length of a
Fig. 28 bar, taken from the figure's own vector data against its axis ticks.

| `materials.rs` | Quantity | eV | Cited place | Check | Phase evidence | Processing condition | ΔEc, ΔEv for (dielectric, Si) |
|---|---|---|---|---|---|---|---|
| 261 | HfO2 CB | 1.4 | Table 1 | printed | unstated | unstated | +1.4, — |
| 262 | HfO2 CB | 1.3 | Table 3, calculated | printed | unstated | unstated | +1.3, — |
| 263 | HfO2 CB | 1.3 | Table 3, Sayan (2002) | printed | unstated | unstated | +1.3, — |
| 264 | HfO2 CB | 2.0 | Table 3, Afansev (2002) | printed | unstated | unstated | +2.0, — |
| 265 | HfO2 CB | 1.5 | Fig. 28 | label 1.5, bar 1.48 | unstated | unstated | +1.5, — |
| 266 | HfO2 CB | 1.4 | Fig. 33 | Si edge 4.36, HfO2 edge 5.80 eV above the HfO2 VB, difference 1.44 | c-HfO2 in the text of §5.1 | unstated | +1.4, — |
| 267 | HfO2 VB | 3.4 | Fig. 28 | label 3.4, bar 3.39 | unstated | unstated | —, −3.4 |
| 268 | HfO2 VB | 3.2 | Fig. 33 | Si edge 3.18 eV minus the HfO2 VB at 0 eV | c-HfO2 in the text of §5.1 | unstated | —, −3.2 |
| 285 | Al2O3 CB | 2.8 | Table 1, "Al2O3 sapphire" | printed | sapphire | unstated | +2.8, — |
| 286 | Al2O3 CB | 1.6 | Table 1, "Al2O3 ALD" | printed | unstated in Table 1 | ALD, stated in the row | +1.6, — |
| 287 | Al2O3 CB | 2.4 | Table 3, calculated | printed | unstated | unstated | +2.4, — |
| 288 | Al2O3 CB | 2.8 | Table 3, Ludeke (2000) | printed | unstated | oxidation, RW15 §4.4 citing [167] | +2.8, — |
| 289 | Al2O3 CB | 2.2 | Table 3, Afansev (2007) | printed | unstated in Table 3 | ALD, stated by the `*` footnote | +2.2, — |
| 290 | Al2O3 VB | 4.9 | Fig. 28 | label 4.9, bar 4.87 | unstated in the figure, inferred sapphire from the 8.8 eV gap | unstated | —, −4.9 |
| 304 | SiN CB | 2.4 | Table 1 and Fig. 28 | printed, label 2.4, bar 2.40 | unstated | unstated | +2.4, — |
| 305 | SiN VB | 1.8 | Fig. 28 | label 1.8, bar 1.84, implied gap 5.3 as in Table 1 | unstated | unstated | —, −1.8 |
| 319 | SiO2 CB | 3.2 | Table 1 | printed | unstated | unstated | +3.2, — |

Every printed value matches its row. Every stored Fig. 28 label agrees with
its drawn bar to within 0.05 eV. The Al2O3 label is the rightmost of three
staggered labels over three neighbouring bars. Its conduction bar is 2.79 eV
tall. The combined gap of 2.8 + 1.1 + 4.9 = 8.8 eV matches the sapphire
row of Table 1. The ALD row gives a gap of 6.4 eV. RW15 §4.4 discusses the
importance of phase for ALD alumina without assigning a phase to either ALD
offset row.

**Unresolved, with the reason.**

- *The HfO2 label of Fig. 28 (lines 265, 267).* The same three staggered
  labels read ZrO2, HfO2, Al2O3 from left to right, as the bars are ordered,
  and that is the assignment the entries use. The manuscript offers no second
  check on it: the two left bars are 1.44 and 1.48 eV tall, Table 1 gives both
  oxides a 5.8 eV gap, and under the entries' reading the HfO2 pair sums to
  6.0 eV and under the swapped one the ZrO2 pair does. The manuscript also
  places the La2O3 and Y2O3 labels over the same bar. The entries keep the
  reading made in #283. The published Fig. 28 and the plot credited in the
  caption, Robertson [9], are sources for a further check.
  [Robertson 2006, Rep. Prog. Phys. 69, 327](https://doi.org/10.1088/0034-4885/69/2/R02)
- *The four Table 3 "Experiment" entries (lines 263, 264, 288, 289).* RW15
  §4.4 describes normalising photoemission valence offsets using the band
  gaps and converting internal photoemission thresholds between opposite
  band edges. frenkel takes the normalised conduction offsets, which give
  the dielectric conduction edge above Si's. The primary papers were
  not read, and Table 3 names each by author and year only. The per-row
  methods in the location strings, "photoemission" and "internal
  photoemission", are not in the table; the text lists the three methods for
  the whole set [166–186]. In the interchange these methods are "unstated"
  until a primary paper is read.
- *The two Table 3 "Calculated" entries (lines 262, 287).* The caption says
  "by LDA method", the column cites nothing per row, and no phase is stated.
  The location string "LDA / MIGS calculation" names two methods for a column
  whose caption names one. The MIGS predictions are Fig. 28's and are stored
  separately (lines 265, 267, 290).
- *The phase of the Fig. 28 entries (lines 265, 267, 290, 304, 305).* None is
  stated. For line 290 it is inferred (11.1).

**What frenkel asks of this item.**

1. One ordered pair carries both offsets with the signs above, and each of
   the several reported values keeps its own provenance, the table row or
   figure and the primary author and year as the review prints them, with no
   default.
2. The pair's identity includes the phase of each member where stated. Record
   sapphire in the phase field for the 2.8 eV Table 1 row. Record ALD as the
   processing condition on the 1.6 and 2.2 eV rows, with the alumina phase
   explicitly unstated because neither table specifies it. For the 4.9 eV
   row, Fig. 28 leaves phase unstated and the sapphire inference belongs in
   the notes.
3. The two provenance axes stay apart: how the transcriber obtained the
   number, and what the source's number is.
4. Keep the source location and value alongside the derived signed offset.
   For Fig. 33, also retain the level difference used to obtain the catalog
   barrier so the signed value can be checked against both plotted levels.
5. Member B of every pair is Si, and frenkel holds no Si record. Table 1
   gives the Si gap, 1.1 eV, in its first row. That record is for the
   conversion of item 1 (M6) to create, not for the interchange to invent.

## 12. Follow-up (issue #787): printed form, SI value and damage export v2

Two questions followed section 11, and each gets a disposition and its
reason here: whether a shared record may hold its value in SI and keep what
the source printed as a string quotation (12.1), and whether `lindhard`'s
shipped `# damage export v2` meets section 10 (12.2). Dispositions of
2026-12-19. No Rust change and no schema change.

**What was read.** frenkel at `869bd68`, and one public document:
`docs/damage-export-format.md` of `2AMLogic/lindhard` at
`994844384407682029bfd53b3a5139a807a53775`, the merge commit of its pull
request 909, read from the public repository. The commit names the version
of a document, as a CODATA release is named. It was not a pin when this was
read: the Tier A pin `c0eb1da7d6a1f3dfb376c8f761cddd2c91b5ae05` is an
ancestor of it and does not contain the document. (The pin has since moved to
that commit: section 12.3.) No paper was read, no file in either interchange
format was read, and no `lindhard` source was ported. One `lindhard` source
file was read, `lindhard/src/tally/voxel.rs` at the same commit, to answer
the two questions its document leaves to its reader. The binary64 results
quoted below were computed again for this section.

### 12.1 An SI value with a string quotation: `agreed with condition`

The proposal keeps one number per record, `value: f64` with `unit`, both in
SI. An optional `reported_as` quotes what the source printed, as a literal
string such as `"3.4 eV"` and never as a second number. A validator checks
`reported_as` against `value` through the normative conversion factors
whenever the quotation parses as a number. Section 7's three conditions on
"any unit" stay, and now govern the unit the source printed.

| Part of the proposal | Disposition | In one line |
|---|---|---|
| `value` and `unit` in SI | agreed | One number, in one declared unit system. It replaces section 7's counter-proposal and keeps its goal. |
| `reported_as`, optional | agreed with condition | Required when the source prints the value. A reading from an unlabelled plot keeps its figure provenance. |
| The validator's check, when the quotation parses as a number | agreed with correction | For every quotation the grammar admits, as an equality test on binary64. |
| No second converted number | agreed | One number, so no two numbers can disagree. |

**Why section 7's answer is replaced.** Section 7 refused joules with the eV
value in a non-normative comment, and answered: store the printed number in
the printed unit. It gave three reasons. Each is tried again here.

1. *Checkability.* The objection was to a comment nobody checks. A quotation
   that the format makes normative and the validator recomputes is not that.
   A reader still checks `5.8` against RW15 Table 1 in one step, now against
   `reported_as`. The machine makes the arithmetic check between the
   quotation and `value` that section 7 did not want a human to make first.
2. *The round trip.* Section 7 is right that the digits of a conversion are
   not the source's. Re-counted at `869bd68`, five of the 31 distinct eV
   values in `materials.rs` do not survive `v * q / q`: `1.7`, `1.84`, `3.4`,
   `3.5` and `6.2`. But section 7's own shape kept the source's value and
   not its form. An `f64` in the printed unit cannot hold a trailing zero,
   an "about" or a range: `8.90` and `1.0080` parse to the doubles `8.9` and
   `1.008`. frenkel's catalog holds all three and keeps each only in its
   `location` prose (the table below). So the printed form needs a string in
   either shape. Once it has one, the source's digits live there exactly,
   and the `f64` can take the unit that is most useful.
3. *A buried judgement.* SI is a convention the format declares and every
   record shows in `unit`. The source's unit is kept, normatively, in the
   quotation. Nothing is chosen for the reader.

| Printed form | What the catalog holds today |
|---|---|
| A trailing zero: the `0.40` label of Chen et al. | `0.4`, with the label repeated in `location` (`materials.rs:331`) |
| An approximate value: G12's "W about 1.5 eV" | `1.5` with no marker, the word only in `location` (`materials.rs:309`) |
| A range: thirteen entries are one endpoint of one | One record per endpoint, the range only in `location` (`materials.rs:273-274`, `282-283`, `291-295`, `306-307`, `335-336`) |

**The size of the round-trip error decides nothing.** Every position
converts through binary64 somewhere. `kinetics` stores joules from printed
eV (`sqrt_e.rs:164-169`). `conduction` multiplies an eV offset by `q` and a
mass ratio by the electron mass when it builds a profile
(`conduction/profile.rs:162-163`, `219-220`). The change is relative
`1.3e-16` at 3.4 eV. The reading error frenkel assigns to every figure
read-off is 0.1 eV (`materials.rs:67-69`, `176`), which is 3e-2 of that
value: fourteen orders of magnitude larger. A ULP is far below that reading
error and any uncertainty a source states for a material value. It matters
only where two doubles are compared bit for bit.

**frenkel uses both shapes today.** `Parameter` is documented "Values are
SI `f64`" (`parameter.rs:13-15`), and `materials.rs` says "Energies are in
eV" (`materials.rs:58`). Section 11.1 recorded that `EA0` is printed "about
2.38 eV" and stored in joules, the printed number living in a doc comment.
For `BETA_S` the printed digits do not appear in the code: the paper prints
`1.85×10-4 eV(cm/V)^(1/2)` and the code holds `1.85e-5 * q`
(`sqrt_e.rs:181-191`). The new shape gives both one kind of record, with the
quotation normative and the SI value derived from it.

**Condition 1. Quote the value wherever the source prints it.** A table
entry, a value in prose and a numeric figure label each require a literal
`reported_as`. Unit conversion preserves the citation, so `EA0` keeps
`Source::Citation` and the quotation "about 2.38 eV". A citation can also
identify a figure with no number printed for the quantity. Such a record
omits `reported_as` and documents the reading as described in condition 3.
Derived and assumed records identify their origin separately
(`parameter.rs:70-78`).

**Condition 2. Specify the arithmetic for the equality test.** The decimal
and its unit determine the SI value only once the format specifies how to
evaluate the conversion. Four binary64 conversions of `BETA_S` from its
printed `1.85×10-4`, with `q` for `ELEMENTARY_CHARGE.value()`, give two
answers:

| Route | Result, `J (m/V)^(1/2)` |
|---|---|
| Shift the decimal exponent, then `1.85e-5 * q`. This is `sqrt_e.rs:187`. | `2.9640267728999998e-24` |
| `1.85e-4 * q`, then `* 0.1` | `2.9640267728999998e-24` |
| `1.85e-4 * (q * 0.1)` | `2.9640267729e-24` |
| `1.85e-4 * 0.1`, then `* q` | `2.9640267729e-24` |

The format names one decimal factor for each whole unit, including compound
units. Parse the source decimal and the factor **separately** to IEEE 754
binary64, multiply the two binary64 operands, and round the product to
binary64. Use round-to-nearest, ties-to-even for both parses and the
multiplication. Require finite operands and a finite result equal to the
stored SI `value`. A mismatch, an unknown unit or an unparseable quotation
is an error.

For `EA0`, the validator takes `2.38` from the quotation and
`1.602176634e-19` J/eV from the unit table. It must accept
`3.8131803889199994e-19` J. Rounding the exact decimal product to binary64
would give the adjacent value `3.81318038892e-19` J, which fails
the check. For `BETA_S`, parse the factor `1.602176634e-20` directly for
`eV(cm/V)^(1/2)`. A measured factor names its release. The factor for
`"m_e"` (`materials.rs:210-213`) is the CODATA 2022 electron mass,
`9.109 383 7139e-31` kg (`docs/data-provenance.md:44`).

**Condition 3. Check every quotation and identify figure readings.** The
grammar admits numeric labels, approximate values and ranges. Preserve an
approximation marker such as "about" in the quotation, mark the record as
approximate and check its numeric part by condition 2. A range gets one
record per endpoint. Each quotes the whole range, names its endpoint and
checks that endpoint against `value` (`materials.rs:282-283`). Reject a
quotation outside the grammar.

For an unlabelled intercept, preserve the transcriber's reading and unit in
the provenance and check its conversion to SI by condition 2. For example,
the catalog records 1.59 eV at the zero-field intercept of the theoretical
line for Structure B, Suzumura et al. Fig. 12, p. 488. Keep that location,
the `ReadOff` method and the catalog's estimated 0.1 eV reading uncertainty.
Leave `reported_as` absent because the paper gives no numeric intercept
(`materials.rs:67-69`, `330`, and `docs/data-provenance.md:301`, `366`). The
figure lets a reader check the transcription. The validator checks the
arithmetic. A printed figure label such as Chen's `0.40` retains its digits
under condition 1 (`materials.rs:331`).

**Condition 4. A derived record carries no quotation of its own.** Section
11.3 ask 4 wants the source's value kept alongside a derived signed offset.
Where the source prints a positive barrier, the reported record keeps its
quotation and magnitude. The signed offset cites that record and the sign
rule of 11.3. It has no `reported_as`. The validator applies the rule to the
referenced SI value. Negation is exact in binary64.

For RW15 Fig. 33, keep both plotted levels and their figure locations.
Quote a numeric label only where one is printed. For an unlabelled level
record the transcribed coordinate, unit and any estimated reading uncertainty
as in condition 3. For example, section 11.3 records the HfO2 and Si
conduction edges at 5.80 and 4.36 eV above the HfO2 valence edge. Their
difference is 1.44 eV, rounded to the catalog barrier of 1.4 eV before the
sign rule gives +1.4 eV. Retain the inputs, difference and rounding for both
Fig. 33 barriers (`materials.rs:266`, `268`). The calculated barriers and
signed offsets each omit `reported_as`.

**What follows for frenkel at the M6 conversion.** Recorded here, decided
there.

- If the conversion derives the eV entries of `materials.rs` from `value` in
  joules, the five values above enter one ULP from today's literals. If it
  takes the original eV decimal from the quotation or the documented
  transcription, those literals stay bit-identical.
- Under the arithmetic of condition 2, `BETA_S` becomes `2.9640267729e-24`,
  one ULP from the `2.9640267728999998e-24` of `sqrt_e.rs:187`. The same
  rule reproduces today's `EA0` (`3.8131803889199994e-19` J) and
  `EA_SLOPE` (`4.1656592484e-20` J/V^(1/2)) at `sqrt_e.rs:165`, `175`.

### 12.2 Damage export v2: `agreed with condition`

Section 10 asked for a mass-density column and not `dose_gy`, for per-voxel
rows on a mandatory structured grid, and for a rule that a reader ignores
unknown columns. `lindhard` shipped `# damage export v2` with a per-voxel
`mass_kg` column and no unknown-columns clause. Read against section 10:

| Section 10 asked for | Damage export v2 | Disposition |
|---|---|---|
| `density` in kg/m^3, not `dose_gy` | `mass_kg` per occupied voxel, in kg. No dose column. | agreed, in the form of mass |
| Per-voxel rows | One row per occupied voxel | met |
| `origin_m`, `spacing_m`, `dims`, structured and mandatory | Three header keys, and no other grid in the format | met |
| A reader ignores unknown columns | No clause. A change to the columns is a version change. | open as worded |
| Neutral banner and a `producer` key | `# damage export v2`, `producer = lindhard` | met |
| `seed` and `input_sha256` kept, no NRT model estimate | Both keys in the header. The estimate is named as excluded. | met |
| Units per column in the format document | The column table gives m, eV, kg and counts | met |

The condition is the open row. Everything the dose conversion needs is met.

**Mass satisfies section 10, and beats density at a boundary.** Section 10
gave three reasons for density over dose.

1. *Provenance.* `dose_gy` is a number computed from a density frenkel never
   sees. `mass_kg` is the volume of each material inside the voxel times its
   mass density, summed, and the producer does not divide. The division is
   frenkel's line, `D = deposited_ev * J_PER_EV / mass_kg`, and both of its
   inputs are in the file. `J_PER_EV` is `ELEMENTARY_CHARGE` and exact
   (`constants.rs:20-21`). The dose is a `Source::Formula` value, computed by
   a stated line from a tally, and its row cites the file, which carries
   `seed` and `input_sha256`.
2. *Checkable.* With `V` the product of the three `spacing_m` values,
   `rho_eff = mass_kg / V` can be checked directly against the bulk density
   when independent geometry identifies a voxel fully occupied by one known
   material. A voxel half filled with that material and half vacuum has
   `rho_eff = rho_bulk / 2`. At a boundary an independent check needs each
   material's identity, bulk density and volume inside the voxel. The
   expected mass is the sum of those densities times their respective
   volumes, with vacuum contributing zero. The v2 row supplies aggregate
   mass and omits those volume fractions. Its mass still suffices for the
   per-voxel dose.
3. *Reproducible.* One visible line, in place of a division hidden in the
   producer.

**Validate each listed row before producing a dose.** At `99484438` the
reference reader parses a present `mass_kg` as an `f64` and retains the
three deposited-energy channels (`lindhard/src/tally/voxel.rs:691-695`,
`1184-1197`). At the dose boundary require each channel and their sum
`deposited_ev` (`voxel.rs:340-342`) to be finite and non-negative, including
on zero-mass rows. Reject a present mass that is negative or non-finite.
For a positive mass, multiply `deposited_ev` by `J_PER_EV`, then divide by
the mass. Require a finite, non-negative result before emitting a dose.
For example, `1e8` eV and `1e-323` kg are both finite and positive, but the
quotient overflows binary64. Return a conversion error. The downstream
`LayerDose::dose_gy` field is public (`radiation.rs:264-266`). The checks
at `radiation.rs:344` and `radiation.rs:380` run when the dose is consumed.

**Empty, zero and unlisted masses.** `VoxelRecord::mass_kg` is
`Option<f64>` (`lindhard/src/tally/voxel.rs:615`).

- *Empty.* The dose conversion refuses with a typed error and fills in
  nothing. The mass is the producer's to give, being the geometry knowledge
  section 10 said frenkel lacks. Both reasons the document gives for an
  empty field are properties of a whole file, so frenkel treats a file with
  some masses and not others as malformed, and refuses it the same way.
- *`0`.* A listed voxel with computed zero target mass lies inside the grid
  and wholly outside the target. Skip the division and emit no dose. Count
  its energy once among the in-grid rows. The header's `outside` tally covers
  events beyond the grid, which can still be inside the target. The energy
  total adds the in-grid rows and the three out-of-grid energy channels.
- *Unlisted.* An unoccupied voxel has no tally and no mass in the file.
  frenkel computes dose for listed voxels with positive mass before any
  resampling, so it never needs the mass of an unoccupied voxel. A
  reader that averaged a density over a region would.

**Unknown columns: open as worded, met in purpose.** Section 10's condition
was that the document tell a reader to ignore unknown columns, so that an
added column is not a breaking change. v2 has no such clause and takes the
opposite rule: a change to the header keys, the columns or their meaning
bumps `format_version`, and a reader refuses a version it does not know. Its
reader is as strict as its text. `VoxelReport::read_export_csv` at
`99484438` refuses an unknown header key, a column row other than its
expected list, and a row with another number of columns
(`lindhard/src/tally/voxel.rs:1140`, `1158`, `1178`). So the condition is
not met, and under v2 it does not need to be: an added column is a version
change, so no compliant v2 file carries one. frenkel accepts that rule and
withdraws the "frenkel will ignore it" of section 10. frenkel's boundary
refuses what it does not expect, as the reference reader does. What frenkel
still asks is one sentence in the document saying what a reader does with an
unexpected column or header key. Today the rule can be learned only from one
implementation.

**The reader is not written again.** The document names a Rust reader,
`VoxelReport::read_export_csv`, and `tally` is public in the Tier A row of
`CONTRIBUTING.md`. Under `CLAUDE.md`'s designed-once rule, frenkel's boundary
is a dose conversion over the report that reader returns, not a second
parser. The pin predates v2, so taking the reader is a pin bump, with the
re-read `CONTRIBUTING.md` requires. At the new pin, check that
`read_export_csv` and `VoxelRecord` are public and still keep `None` apart
from `Some(0.0)`. Both hold; section 12.3 records the bump and the check.

**Three notes for the reader issue, none an objection.** The dose is
evaluated as written, multiply then divide. The other order differs in the
last bit: `1.0 * J_PER_EV / 1e-21` is `160.2176634` Gy and
`1.0 / 1e-21 * J_PER_EV` is `160.21766340000002` Gy. `deposited_ev` sums
three channels, `electronic_ev`, `lattice_ev` and `rest_ev`, so which sum
frenkel's model takes is a modelling choice the columns leave open. And
`spacing_m` is three numbers, so a voxel need not be a cube, and the
format's depth axis is `x` where frenkel's is `z` (`lattice.rs:27-34`). The
flat-index formula is the same. The file is zero work only when its grid is
frenkel's lattice, the condition section 9 stated for the field map. Anything
else needs a resampling rule frenkel does not have.

### 12.3 The reader taken: the pin bump (#794)

Disposition of 2026-12-20, which records what was done and what was read. No
new question was asked. The Tier A pin of `lindhard` moved from
`c0eb1da7d6a1f3dfb376c8f761cddd2c91b5ae05` to
`994844384407682029bfd53b3a5139a807a53775`, the commit section 12 read. The
re-read `CONTRIBUTING.md` requires was done at that commit: `LICENSE` is MIT
with the same copyright line; the crate's dependencies did not change between
the two commits, so `Cargo.lock` moves one line; `rng`, `constants` and
`units` did not change; and the crate-private and "no solver" claims of the
Tier A row hold, with `bisect_switch` moved to `full_penn.rs:224` and the new
`pub(crate)` dense solver `linalg` recorded in the row.

**The two checks 12.2 asked for, made at the new pin.**
`VoxelReport::read_export_csv` is public (`tally/voxel.rs:1031`), and
`lindhard/src/tally/mod.rs:86-89` re-exports `VoxelReport`, `VoxelRecord`
and `ExportProvenance`. `None` is kept apart from
`Some(0.0)`: the row parser reads an empty `mass_kg` field as `None` and any
other text as `Some` of the parsed `f64` (`voxel.rs:1186-1190`). That parser
accepts `NaN`, `inf` and a negative number, so the dose boundary refuses
them itself.

At this pin, `tally::dose` computes a layer's dose per unit incident fluence,
and `exposure` computes deposited energy per unit area from a list of shots.
The per-voxel conversion uses the target mass in each export row.

**The boundary, as built.** It is `frenkel::radiation`, and no parser is
written: `damage_export_dose` converts a `VoxelReport`, and
`read_damage_export` calls the reference reader and returns its provenance
with the doses. The rules are those of 12.2, and each refusal is a typed
`DoseConversionError`: a channel or their sum negative or not finite, on
zero-mass rows and in the `outside` channels too; a mass absent, negative or
not finite; and a quotient that overflows, `1e8` eV over `1e-323` kg. The
dose is `(deposited_ev * J_PER_EV) / m`, multiply then divide, and a test
pins the two values of the note above. A zero-mass row gets no dose and no
division, and the energy total counts every listed row once with the three
`outside` channels. The result stays on the export's grid, with each dose
carrying its voxel's `[i, j, k]`: layer assignment, the depth-axis mapping
and resampling are separate work, as 12.2 says. So the gap section 10 named,
a conversion neither engine could do, is closed at this boundary, by the line
section 10 asked to keep in frenkel.

## 13. Follow-up (issue #817): the structure file's lattice, extent, open layer and pick rule

Four questions were put to frenkel on a proposed structure file, a JSON
layer stack that more than one engine reads and none owns, and each gets an
answer and its reason here: one lattice constant and one lateral extent
(13.1), a square cross-section (13.2), an open bottom layer (13.3) and the
permittivity pick rule (13.4). They complete section 8, which asked for one
stack-level cell size and one lateral extent and left their shape to the
format. Dispositions of 2026-12-24. No Rust change, and the schema, the
validator and any reader are not part of this section.

**What was read.** frenkel at `b597c76`, and the proposal as issue #817
states it. No paper was read, no file in the proposed format was read and no
library record was read: the record values the proposal quotes are the
shared repository's and were not checked against it (13.4). The binary64
results quoted below were computed again for this section, in Rust.

| Question | Answer | In one line |
|---|---|---|
| 1. One `lattice_constant` and one `lateral_extent` | agreed | Section 8's shape without the override frenkel did not ask for. The file's rule yields the cell counts, and frenkel's reader builds from the counts. |
| 2. A square cross-section | agreed | One number is enough: every input frenkel has is square. A rectangle, which `Lattice` admits, is not asked for. |
| 3. An open bottom layer | agreed | The file stays as proposed and chooses no depth. frenkel does not truncate: every layer it reads as a dielectric carries a finite thickness. |
| 4. The permittivity pick rule | agreed | The file carries neither a rule nor a number. frenkel takes the record's one value, refuses none and refuses several; its stack layer takes the real part with zero loss. |

### 13.1 One lattice constant and one lateral extent: `agreed`

**Answer: yes, to the shape and to the arithmetic.** One stack-level
`lattice_constant` and one stack-level `lateral_extent`, every finite
thickness and the extent a whole number of cells under the proposed check,
and no per-layer override, is what frenkel's reader needs.

**The shape is section 8's.** Section 8 asked for one cell size and one
lateral extent at the stack level, and offered a per-layer override only "if
the format wants per-layer flexibility". The format does not want one, and
frenkel loses nothing. Its one-lattice path refuses a layer whose lateral
cell counts or cell size differ from layer 0's (`stack.rs:726-733`,
`StackError::LayersDiffer`) and builds the shared lattice from them: layer
0's `nx` and `ny`, a depth that is the sum of the layers' cell layers, and
layer 0's `a0` (`stack.rs:736-750`). A file with no override is a file that
path always reads. Layers that disagree stay expressible in frenkel's own
input, where each layer carries its own `a0` and `area`
(`crates/frenkel-cli/src/input.rs:854-863`), and need not be in the shared
file.

**The proposed check is frenkel's own, in the same form.** Round each JSON
number to binary64, divide in coordinate units, reject a nonfinite ratio,
take the nearest integer `n`, and accept when `n ≥ 1` and
`abs(r - n) ≤ 1e-6 * n`: that is `lattice::cell_count`
(`lattice.rs:205-219`). A nonfinite ratio is `TooManyCells` (`:206-208`),
`n < 1` is `BelowOneCell` (`:209-212`), and
`(ratio - rounded).abs() > INTEGER_TOLERANCE * rounded` is `NotInteger`
(`:213-215`), with `INTEGER_TOLERANCE = 1e-6` (`:56`). frenkel's check is
one rule longer: it refuses a ratio above `u32::MAX` (`:206`), which the
file leaves to the reader, and the proposal lets a reader apply its own
size limit. frenkel applies that one and the total
`MAX_CELLS = u32::MAX - 1` (`lattice.rs:201`, `:259-262`, `:307-309`). The
rule is unchanged since `50a49585`, the commit the proposal cites:
`lattice.rs` differs only in its module doc comment.

**Coordinate units against SI: acceptable, because frenkel's reader takes
the counts and never the ratio.** The two arithmetics are not identical.
`Lattice::from_parameters` divides values already in metres,
`sqrt(area) / a0` and `thickness / a0` (`lattice.rs:257-258`); the file
divides first.
Converting first rounds twice: at `length_unit_m = 1e-9` the cell 0.1 is
`1.0000000000000002e-10` m, and the side 20 is an area of
`4.0000000000000004e-16` m^2 before its square root. For the example the two
agree on every count, 3, 4, 16 and 80 cells, and 0.3 over 0.1 is
`2.9999999999999996` either way. Over 97 951 pairs, each thickness `k × 0.1`
units for `k` from 1 to 1999 against each cell `j × 0.1` units for `j` from
1 to 49, the two rules agreed on every pair, count or refusal, and over
3 998 thicknesses in steps of 0.05 units against the cell 0.1, half of them
whole cells, they gave the same verdict.
They can differ only where a ratio lies within a few ULPs of a half-integer
or of the tolerance's edge, which a whole-cell length never does. So the
file's rule runs once, in coordinate units, and frenkel's reader uses its
result: `Lattice::from_cells(nx, ny, nz, a0)` takes integer counts
(`lattice.rs:291`) and divides nothing. The reader does not derive the
counts again in SI, and the two arithmetics never meet.

**What a count costs a thickness.** frenkel's lattice is its counts. Built
by `from_cells`, its thickness is `nz * a0` and its area `nx * ny * a0^2`
(`lattice.rs:310-312`), and `Stack::new` hands that thickness to the field
solve (`stack.rs:268-271`), so the stack sees `n * a0` and not the file's
`thickness * length_unit_m`. The two differ by at most the tolerance, one
part in a million, and frenkel already holds a difference of that size:
`Lattice::volume` is "Equal to `A * t_ox` up to the integer tolerance"
(`lattice.rs:360-362`). The count, not the ratio, is what the reader
records.

**Both fields are optional in the format; frenkel's reader needs both.** A
`Lattice` is three counts and a cell size, with the area and the thickness
kept for provenance (`lattice.rs:190-197`, `:222-223`), so a file without
`lattice_constant` or without `lateral_extent` gives the reader no lattice
to build from the file alone. That the format makes them optional costs
frenkel nothing, since a reader with no lattice ignores them. What frenkel's
reader does with such a file is for the reader's issue: refuse it, or take a
cell size from the run as the CLI's `[lattice]` takes a default `a0`
(`input.rs:113-115`), in which case the whole-cell rule is frenkel's own and
runs against that cell size.

### 13.2 A square cross-section: `agreed`

**Answer: a square is enough, and `lateral_extent` stays one number.**

Every input frenkel has is square. `Lattice::from_parameters` takes an area
and sets `nx = ny` (`lattice.rs:257`, `:264-265`); the module's model is "a
square area `A`" (`lattice.rs:26-27`); the CLI's `[lattice]` and each
`[stack_mc]` layer take one `area` in m^2 (`input.rs:117`, `:859`); and
`[stack_mc.conduction]` needs "one `a0` and `area` for the whole stack"
(`input.rs:957-958`). The one-lattice path requires equal lateral cell
counts on every layer (`stack.rs:727-730`), and the area spread of a
population rescales a square by its side (`population.rs:448-466`). A second
lateral number would be one that none of these reads.

**A rectangle is not a limit of the type.**
`Lattice::from_cells(nx, ny, nz, a0)` admits `nx != ny`
(`lattice.rs:291-295`), and one in-tree caller uses it that way: the
percolation landing builds its lattice from the dims of the landing
geometry's own grid (`percolation_landing.rs:109-118`), a grid of that
geometry's `nx × ny` (`dbm_landing.rs:178`), which comes from no structure
file. So a later version that adds a second lateral number costs frenkel no
new block. frenkel does not ask for it: one number is the shape its inputs
already have.

### 13.3 An open bottom layer: `agreed`

**Answer: every layer frenkel reads as a dielectric carries a finite
thickness. frenkel does not truncate an open layer at a depth of its own.**
The file stays as proposed and chooses no depth; frenkel asks for no change
to it. The consequence is frenkel's reader's: it refuses a stack whose
bottom layer is open, with a typed error naming the layer, and a user who
needs frenkel to read such a stack gives that layer a finite thickness in
the file, where every reader sees it.

**Why frenkel cannot hold an open layer.** Three types each need the
thickness.

1. *The field solve.* `fields::Layer` is a thickness in metres and an
   `eps_r` (`fields.rs:112-117`), and `validate_layers_and_voltage` refuses
   a thickness that is not finite and strictly positive with
   `FieldError::InvalidThickness` (`fields.rs:727-732`). The field of each
   layer is `V / (eps_i S)` with `S = sum_j t_j / eps_j`
   (`fields.rs:804-808`, `:826-832`), which an open layer makes infinite.
2. *The stack layer.* `StackLayer` is a `Lattice` and an `eps_r`, and "The
   physical thickness is the lattice's" (`stack.rs:119-127`). A `Lattice`
   has at least one cell layer: `from_cells` refuses a zero depth
   (`lattice.rs:295-306`) and `from_parameters` a ratio below one cell
   (`lattice.rs:209-212`).
3. *The one lattice.* `Stack::one_lattice` counts each layer's cell layers
   into the shared depth (`stack.rs:736-750`), and `OneLattice::new`
   requires one drive per cell layer (`stack.rs:804-810`). An open layer has
   no count to add.

**Why frenkel does not choose a depth.** It holds no number for one. No read
source gives the depth of a substrate in the percolation picture, so a depth
would be `Assumed`, and a reader that fixed it would bury an assumed number
in code. The proposal asks a reader that truncates to state its depth;
frenkel's way of stating it is to leave it to the file. A user who gives the
bottom layer a thickness has written the depth where every engine reads it,
as a whole number of cells by the file's own check.

**What an open substrate is in frenkel's picture, recorded and not
decided.** frenkel models a semiconductor substrate as the electrode behind
the dielectric stack, not as a dielectric layer: `conduction::semiconductor`
is "the electrostatics of a doped electrode behind the dielectric stack"
(`conduction/semiconductor.rs:1-8`), and the electrode carries its own
relative permittivity, a `Parameter` in unit `"1"` (`:222-229`, `:247`,
`:267-272`). On that reading the example's open `si-substrate` is the
electrode behind the stack and not a layer of it. Whether frenkel's reader
takes an open layer's `material` as that electrode's, instead of refusing
the stack, is for the reader's issue: the mapping has a home in frenkel's
types, and it is not decided here.

### 13.4 The permittivity pick rule: `agreed`

**Answer: the file carries neither a rule nor a picked number, and the rule
is frenkel's to state. For a layer with `material` and no inline `eps_r`,
frenkel's reader acts on the values of `relative_permittivity_static` in the
record `(key, phase)` as follows.**

| The record holds | frenkel's reader |
|---|---|
| one value | takes it, as a real number |
| no value | refuses the layer: it needs an inline `eps_r` |
| several values | refuses the layer: the file says which, with an inline `eps_r` |

And the stack layer takes the real value with zero loss.

**The stack layer is one real number.** `StackLayer::eps_r` is an `f64`,
"Relative permittivity (dimensionless, finite, positive)"
(`stack.rs:125-126`), and `fields::Layer::eps_r` is an `f64`
(`fields.rs:116`) that the solve checks to be finite and strictly positive
(`fields.rs:733`). Nothing in `fields`, `stack` or the conduction stack
takes an imaginary part. So the library's real number is the layer's `eps_r`
as it stands. For an inline `[re, im]` the reader takes `re` and refuses
`im != 0`: the file admits a lossy dielectric, `im ≤ 0`, and frenkel's solve
has no loss, so the reader refuses what it cannot use rather than drop the
loss in silence. It refuses `re ≤ 0` as the field solve does
(`fields.rs:733`).

**None and several: frenkel's first rule for material data.** "Each set
lists every value the read sources report for a quantity, not one pick"
(`materials.rs:5-7`), and "A quantity a source does not give is absent from
the set ..., never filled in" (`materials.rs:55-57`). A reader that picked
one of several would bury in code the judgement section 7 refused to bury
in shared data, and one that filled in a missing value would invent a
number. frenkel's own catalog shows both cases among its permittivity
entries, `Quantity::Permittivity`, "Static relative permittivity (unit
`"1"`)" (`materials.rs:118-119`): HfO2 holds one value, 25.0 (`:259`);
Al2O3 two (`:278-279`); SiN four (`:299-300`, `:311-312`); SiO2 two
(`:316-317`); SiCOH three (`:325-327`). `MaterialSet::values` returns every
one and `spread` the least and the greatest (`:234-249`). Outside its tests,
nothing in the tree picks a permittivity for a stack layer: the CLI takes
`eps_r` from the user on each layer (`input.rs:786-788`, `:861-863`). The
one in-tree pick is a test's, `tests/stack_layer_laws.rs:236-239`, which
takes the upper end of the SiCOH spread, whose three values are all 3.0.

**The conditions are the record's and travel with the value.** frenkel takes
the one value whatever conditions it states. Its stack has one constant
permittivity per layer and nothing to match a condition against; the reader
carries the conditions into the run record beside the value, so that a value
stated at one temperature is read as what it is.

**What was not checked.** The three record values the proposal quotes, 11.7
at 77 K for `Si`/`crystalline`, 3.9 for `SiO2`/`amorphous` and 25.0 for
`HfO2`/`unspecified`, and the absence of one for `HfO2`/`cubic`, are the
shared repository's and were not read for this section. frenkel's own tree
holds 25.0 for HfO2 and 3.9 for SiO2 as reviewed values (`materials.rs:259`,
`:316`), holds no Si record (11.3, ask 5), and uses 11.7 for silicon only as
an assumed test input (`docs/data-provenance.md:330`). On the proposal's
statement the example's three `material` records each hold one value and
resolve under the rule above, and `HfO2`/`cubic` is refused.

### 13.5 The reader (issue #878)

The reader is `frenkel::structure`. It follows 13.1 to 13.4, and decides what
they left to it: a file without a lattice serves the `[stack]` field solve and
is refused by `[stack_mc]`; an open bottom layer is refused; the file's top
layer is at the electrode at the applied voltage; only the phase
`unspecified` maps to a `materials` set; and run settings are given by layer
name in the input. The rules and the input keys are in
[`m6-cli.md`](m6-cli.md), "Structure files".

## What this note does not decide

- It does not move the `geode-fem` pin, and it does not re-decide "Option C
  revisited". Correction B records the check owed; section 6 records what to
  rewrite when it is done. Both are work for the pin-bump issue, since done
  (#816). It moves
  neither pin: section 12 names a public commit of `lindhard` as the version
  of a document it read, and the pin bump that would reach it is its own
  issue, since done and recorded in section 12.3 (#794).
- It changes no Rust. Owned strings, the conversion to the shared record, a
  per-cell density population and any mass density in the material data are
  each their own issue, named above where they arise. The follow-up is the
  same: the row corrections it names in section 11 (`materials.rs` lines 262,
  287, 306 and 307) are recorded there and left for the issue that writes
  the conversion. Section 12 is the same again: what it leaves to that
  conversion, eV or joules for the material sets, is recorded there. Section
  13 changes no Rust either.
- It does not read or write either interchange format, or the structure file.
  Section 12 reads the v2 format document, and no file in that format.
  Section 13 reads the structure file's proposal, and no file in that
  format, and writes no schema for it.
- It writes no reader of the structure file. Section 13 answers four
  questions on the proposal; the reader its answers describe was its own
  issue, since done (#878, section 13.5). Reading an open layer's `material`
  as the semiconductor electrode behind the stack is not decided here or
  there.
- It does not change the citation-mark definitions in `CONTRIBUTING.md`.
