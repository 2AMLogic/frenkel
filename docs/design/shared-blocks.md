# Shared blocks, material schema, structure file and two interchange formats

Status: decision note, issue #532. No code. It records frenkel's answer to each
of the ten proposals a cross-engine survey made about frenkel, so that the
survey's rows can be settled and so that `CLAUDE.md`'s rule — "a block is
designed once; designing the same thing a second time takes a written
decision" — has the written decision it asks for on each one. Section 11 is a
follow-up (issue #781): the answer to three revised proposals, on model and
pair records, on the effective mass and on signed band offsets.

Source marks follow `CONTRIBUTING.md`, "Citation marks". Sections 1 to 10 take
no number from any paper: every claim in them rests either on a file in this
tree, cited `file:line`, or on a decision already written in another note.
Section 11 re-reads the two sources of the material entries and quotes what it
read, naming the copy it read.

Line numbers are as of this note's commit, and section 11's are as of
`origin/main` at `108346c`. The survey read frenkel at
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
| 6. Heat conduction | agreed | Nothing moves, and the condition is the right one. One of the three reasons frenkel recorded against `geode-fem` for this solve has expired. |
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

- RW15: the author's manuscript held by the Cambridge repository (Apollo,
  handle `1810/246441`; 77 pages, figures and tables at the end). Read:
  sections 2.3, 4.1, 4.4, 5.1 and 6.6, Table 1, Table 3, Fig. 28, Fig. 33 and
  references [103], [105], [108] and [160]–[186]. It is not the publisher's
  PDF. Its table and figure numbers are those frenkel cites. Its pages are
  not the publisher's, so the publisher pages in `materials.rs` were not
  re-checked.
- G12: the Russian original (Usp. Fiz. Nauk 182, 531 (2012), open access at
  `ufn.ru`). Read: sections 3 and 4 (pp. 533–535), the mass table (p. 534),
  the conclusion and the reference list. The English translation the entries
  cite is closed. The passages below are quoted in the original and
  translated here; the English page numbers in `materials.rs` were not
  re-checked.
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
| Coefficient identity: material or pair, form, fitted set, slot | agreed with correction | The first key must also admit a test structure: two of frenkel's fitted sets belong to a stack of two films. |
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

**Coefficient identity, and the correction.** frenkel's fitted sets are
`chen_2006` and `suzumura_2006` (`sqrt_e.rs:146-252`). The form is chosen by
`IonFlux` (`sqrt_e.rs:254-263`: a Schottky or a Poole–Frenkel prefactor), the
slots are named (`EA0`, `EA_SLOPE`, `BETA_S`, `K_PF_STRUCTURE_A`,
`K_PF_STRUCTURE_B`) and each has its own unit (`"J"`, `"J/V^(1/2)"`,
`"J (m/V)^(1/2)"`, `"1"`). That is the proposal's key. The correction is to
its first member. Suzumura et al. fit each structure as a whole: A is FSG with
a SiN cap and B is SiOC with a SiC(N,O) cap (`sqrt_e.rs:216-220`). The 4.9 they
fit for Structure A they read as the permittivity of the interface between the
two films, and that is where frenkel files it (`materials.rs:84-88`,
`339-341`). The subject of a fitted set is sometimes a structure, and
"material or pair" has to admit that, or a fit is forced onto a material it
was never fitted to.

**Conditions.** The `location` strings already show all three states. Stated:
`"RW15 Table 1 (p. 5): sapphire"` (`materials.rs:278`) and `"RW15 Table 1:
ALD"` (`materials.rs:286`). Unstated, with the reason: `"... candidate gate
dielectric, phase not stated"` (`materials.rs:259`). Not transcribed: every
Table 3 entry (`materials.rs:262-264`, `287-289`). A fourth case has to stay
apart from these three: a condition the reader inferred. The 4.9 eV entry ends
"based on the 8.8 eV corundum gap (2.8 + 1.1 + 4.9)" (`materials.rs:290`), and
Fig. 28 prints only "Al2O3". That is "unstated in the source" plus a note
carrying the inference. It must not become "stated". Section 7's two other
asks on this subject stand: **Notes** is a normative field, and a usage
restriction such as "test input only" stays in frenkel.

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

| Entry | Value | Where, in the original | Definition the source uses | Density-of-states mass | Conductivity mass |
|---|---|---|---|---|---|
| `materials.rs:306` | 0.4 | p. 533, section 4 (p. 500 in the entry) | experimental **tunnelling** mass, amorphous nitride, lower end of 0.4 to 0.5 | unassigned | unassigned |
| `materials.rs:307` | 0.5 | the same sentence | the same, upper end | unassigned | unassigned |
| `materials.rs:308` | 0.5 | p. 534, the table (p. 501 in the entry) | calculated **band-curvature tensor component**: the lighter of two degenerate conduction bands at Γ, basal-plane directions, alpha-Si3N4 | unassigned | unassigned |

**Finding 1, the 0.4 entry.** Section 4, the sentence after the anomalously
large hole mass it reports for [10]:

> Экспериментальные значения туннельных эффективных масс как электронов, так
> и дырок в аморфном нитриде лежат в диапазоне m_e ≈ m_h ≈ 0,4–0,5 m_e [15–19].

In translation: "The experimental values of the **tunnelling** effective
masses of both electrons and holes in amorphous nitride lie in the range
m_e ≈ m_h ≈ 0.4–0.5 m_e [15–19]." The definition is in the sentence, the
phase is in the sentence (amorphous), and the value is the lower end of a
reviewed range, not a measurement of its own. The five references are
tunnelling-current studies by their titles: [15] Gritsenko, Meerson and
Morokov, Phys. Rev. B 57, R2081 (1998), on thermally assisted hole tunneling
at the Au–Si3N4 interface; [16] Guo and Ma on tunnelling leakage current in
oxynitride; [17] Yeo, King and Hu on direct tunnelling leakage current; [18]
and [19] Yu et al. on hole tunnelling current through oxynitride/oxide
stacks. That agrees with the sentence and adds nothing to it, because none of
the five was read. G12 speaks of a density of states only for band spectra
and interface states, and it never defines a density-of-states mass or a
conductivity mass. So no reading of G12 puts this value under either proposed
quantity, and both stay unassigned.

**Finding 2, the 0.5 entry.** The upper end of the range, in the same sentence
of section 4 (p. 533): an experimental tunnelling mass, amorphous nitride,
reviewed from [15–19]. Same definition, same phase, same reason. Both
quantities stay unassigned.

**Finding 3, the calculated 0.5 entry.** Two passages. The table on p. 534 is
titled "Компоненты тензоров эффективных масс электронов и дырок (в единицах
m0) в a-Si3N4 и b-Si3N4", components of the effective-mass **tensors** of
electrons and holes in units of the free-electron mass, for the directions
perpendicular and parallel to the axis of the hexagonal prism. For
alpha-Si3N4 it gives the electron mass as 0.79 parallel to the axis (Γ–A) and
as **0.5** and 1 perpendicular to it (Γ–K; Γ–M), and the hole mass as 0.5
parallel (M–L) and 6 perpendicular (M–Γ; M–K). Its note says the two
perpendicular electron values are for two bands degenerate at the bottom of
the conduction band at Γ. Then p. 535:

> С учётом вырождения эффективная масса "лёгких" электронов составляет
> m_e ≈ 0,5 m0, что близко к экспериментальным данным, 0,4–0,5 m0.

In translation: "With the degeneracy taken into account, the effective mass of
the 'light' electrons is m_e ≈ 0.5 m0, which is close to the experimental
data, 0.4–0.5 m0." The value is one component of the curvature mass of the
calculated dispersion E(k) (Figs. 3 and 4), for one band and in one plane of
directions. A density-of-states mass would need the whole constant-energy
surface with the degeneracy folded in. A conductivity mass would need a
transport average over scattering. G12 reports neither, and it calls its
component and the experimental tunnelling mass "close", not the same
quantity. Both stay unassigned. If the interchange has a place for a
definition the source states, this one is "band curvature, tensor component",
with the direction (perpendicular to the prism axis, Γ–K and Γ–M), the band
(the light one of the two degenerate at Γ) and the phase (alpha-Si3N4,
crystalline) as its independent-variable conventions.

**What frenkel's own consumer takes.** A tunnelling layer holds one mass per
carrier, and both are tunnelling masses (`conduction/profile.rs:49-50`,
`:77`). Findings 1 and 2 are of the definition frenkel's code reads. Finding 3
is not: it is a curvature component of a crystal.

**Unresolved, with the reason.** The table names no calculation. G12 cites
[10]–[13] for the band structures of the two phases in general, and [10] and
[11] (Ren and Ching 1981, Xu and Ching 1995) for the electron masses those
papers overestimated. Which calculation the table's components come from is
not stated, and neither paper was read.

**Corrections this makes visible in frenkel's rows.** None is made here.

- The location strings of the first two entries say "experimental
  m_e = m_h = 0.4 to 0.5 m_0" and drop the word "tunnelling"
  (`materials.rs:306-307`), which is the one word that says what the quantity
  is.
- frenkel's unit label `"m_e"` means the free-electron mass
  (`materials.rs:126-128`, `210-217`), while `m_e` in the source is the
  electron mass. The interchange unit for all three entries is the free-electron
  mass.
- The source states the range for electrons and for holes. frenkel stores the
  electron only.
- Page 534 holds a second 0.5 value for alpha-Si3N4: the hole mass
  perpendicular to the GKM plane, which the table gives as the parallel hole
  component (M–L). The entry is the electron one, the table's lighter
  perpendicular electron component. The "light electrons" sentence is on
  p. 535, one page after the table.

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

**The provenance of the 4.9.** It is a prediction. Fig. 28 is introduced as
"The predicted CB offsets in this model [20,103,165]", the model being the
MIGS/CNL one of eq. (16), and its valence-band bars belong to the same
prediction. frenkel's record says this in two fields that the interchange
should keep apart. `kind` is `ReadOff`, which says how frenkel got the number
(a figure, with a 0.1 eV reading error). The `location` says what the
source's number is ("predicted"). `Kind` also has a `Dft` variant, "calculated
in the cited paper", and a Fig. 28 value is that as well. How the transcriber
obtained a number and what kind of number the source reports are two fields.
frenkel's `Kind` carries the first and its `location` string the second.

**Entries whose source uses another convention: the four `ValenceOffset`
entries, and no others.** RW15's two offsets are both positive barriers for
injection from Si: "The band offset between the oxide and Si defines the
barrier for injection of electrons or holes into the oxide bands" (sec. 4.4)
and "the potential barrier at each band must be over 1 eV" (sec. 2.3). Its CB
offset has the proposal's sign for (oxide, Si): the φn of eq. (16) "is
measured from the conduction band edge" of the semiconductor, and the Table 1
column is "CB offset on Si". Its VB offset has the opposite sign: "The VBO is
written as positive if the HfO2 VB edge is deeper than SiO2 below the vacuum"
(sec. 6.6), and in Fig. 28 each oxide's valence band is drawn below Si's by
the printed number. So the four `ValenceOffset` entries (lines 267, 268, 290
and 305) change sign at the conversion, the thirteen `ConductionOffset`
entries do not, and no entry comes from a source that prints a signed ΔEv.
The stored sign is the one frenkel's consumer expects: a layer's hole offset
is "the energy by which the layer's valence-band edge lies **below** the
electrode Fermi level" (`conduction/profile.rs:112-114`).

**The check of all seventeen offset entries.** Each was read against its
cited table or figure in the manuscript copy. A bar is the drawn length of a
Fig. 28 bar, taken from the figure's own vector data against its axis ticks.

| `materials.rs` | Quantity | eV | Cited place | Check | Phase the source states | ΔEc, ΔEv for (dielectric, Si) |
|---|---|---|---|---|---|---|
| 261 | HfO2 CB | 1.4 | Table 1 | printed | none | +1.4, — |
| 262 | HfO2 CB | 1.3 | Table 3, calculated | printed | none | +1.3, — |
| 263 | HfO2 CB | 1.3 | Table 3, Sayan (2002) | printed | none | +1.3, — |
| 264 | HfO2 CB | 2.0 | Table 3, Afansev (2002) | printed | none | +2.0, — |
| 265 | HfO2 CB | 1.5 | Fig. 28 | label 1.5; bar 1.48 | none | +1.5, — |
| 266 | HfO2 CB | 1.4 | Fig. 33 | Si edge 4.36, HfO2 edge 5.80 eV above the HfO2 VB; difference 1.44 | c-HfO2, in the text of sec. 5.1; the figure prints "HfO2" | +1.4, — |
| 267 | HfO2 VB | 3.4 | Fig. 28 | label 3.4; bar 3.39 | none | —, −3.4 |
| 268 | HfO2 VB | 3.2 | Fig. 33 | Si edge 3.18 eV above the HfO2 VB | as line 266 | —, −3.2 |
| 285 | Al2O3 CB | 2.8 | Table 1, "Al2O3 sapphire" | printed | sapphire | +2.8, — |
| 286 | Al2O3 CB | 1.6 | Table 1, "Al2O3 ALD" | printed | ALD | +1.6, — |
| 287 | Al2O3 CB | 2.4 | Table 3, calculated | printed | none | +2.4, — |
| 288 | Al2O3 CB | 2.8 | Table 3, Ludeke (2000) | printed | none in the table; the text cites its reference for "Al2O3 made by oxidation" | +2.8, — |
| 289 | Al2O3 CB | 2.2 | Table 3, Afansev (2007) | printed, with `*` = ALD | ALD | +2.2, — |
| 290 | Al2O3 VB | 4.9 | Fig. 28 | label 4.9; bar 4.87 | none in the figure; 2.8 + 1.1 + 4.9 = 8.8 is the sapphire gap | —, −4.9 |
| 304 | SiN CB | 2.4 | Table 1 and Fig. 28 | printed; label 2.4, bar 2.40 | none | +2.4, — |
| 305 | SiN VB | 1.8 | Fig. 28 | label 1.8; bar 1.84; 2.4 + 1.1 + 1.8 = 5.3 is the Table 1 gap | none | —, −1.8 |
| 319 | SiO2 CB | 3.2 | Table 1 | printed | none | +3.2, — |

Every printed value matches its row. Every stored Fig. 28 label agrees with
its drawn bar to within 0.05 eV. In Fig. 33 the energy zero is the HfO2
valence band and the Si edges are drawn inside the HfO2 gap, so both entries
are differences of drawn edges, with the sign added by the rule above. The
assignment of the sapphire entries is fixed by the figure itself: Al2O3 is
the rightmost of three staggered labels over the rightmost of three
neighbouring bars, its bar is 2.79 eV tall, and 2.8 + 1.1 + 4.9 = 8.8 is the
sapphire gap of Table 1, not the 6.4 of the ALD row.

**Unresolved, with the reason.**

- *The HfO2 label of Fig. 28 (lines 265, 267).* The same three staggered
  labels read ZrO2, HfO2, Al2O3 from left to right, as the bars are ordered,
  and that is the assignment the entries use. The manuscript offers no second
  check on it: the two left bars are 1.44 and 1.48 eV tall, Table 1 gives both
  oxides a 5.8 eV gap, and under the entries' reading the HfO2 pair sums to
  6.0 eV and under the swapped one the ZrO2 pair does. The publisher's figure
  was not available to this read, and the manuscript's figure is not a
  substitute for it (it prints a La2O3 label over a bar that already carries
  Y2O3). The entries keep the reading made in #283; settling it needs the
  publisher's figure.
- *The four Table 3 "Experiment" entries (lines 263, 264, 288, 289).* They are
  resolved for RW15's convention only. RW15 normalised its sources:
  "Photoemission measures the VB offset, and this is converted into the CB
  offset by subtracting the oxide and Si band gaps", and "Internal
  photoemission measures the energy from the Si valence band to the oxide's
  conduction band, or the Si conduction band to the oxide's valence band"
  (sec. 4.4). Either way the table's number is the oxide's conduction band
  above Si's. frenkel takes the normalised numbers. The primary papers were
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
2. The pair's identity includes the phase of each member. (Al2O3 sapphire, Si)
   and (Al2O3 ALD, Si) are two pairs, and the 4.9 eV value belongs to a pair
   whose phase the figure does not state.
3. The two provenance axes stay apart: how the transcriber obtained the
   number, and what the source's number is.
4. The link between a printed value and its signed form is the one rule of
   this section, so a record that keeps only the signed number can still be
   checked against the printed one.
5. Member B of every pair is Si, and frenkel holds no Si record. Table 1
   gives the Si gap, 1.1 eV, in its first row. That record is for the
   conversion of item 1 (M6) to create, not for the interchange to invent.

## What this note does not decide

- It does not move the `geode-fem` pin, and it does not re-decide "Option C
  revisited". Correction B records the check owed; section 6 records what to
  rewrite when it is done. Both are work for the pin-bump issue.
- It changes no Rust. Owned strings, the conversion to the shared record, a
  per-cell density population and any mass density in the material data are
  each their own issue, named above where they arise. The follow-up is the
  same: the row corrections it names in section 11 (`materials.rs` lines 262,
  287 and 306 to 308) are recorded there and left for the issue that writes
  the conversion.
- It does not read or write either interchange format, or the structure file.
- It does not change the citation-mark definitions in `CONTRIBUTING.md`.
