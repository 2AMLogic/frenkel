# M3 design note: a conducting path of finite conductivity

Status: written for issue #58. Roadmap: `docs/roadmap.md`, milestones M3
(field maps) and M7, which builds on "the conducting-path solve". Code:
`frenkel::fieldmap::conducting` (`crates/frenkel/src/fieldmap/conducting.rs`),
tests in `crates/frenkel/tests/fieldmap_conducting.rs`.

Before this issue, a broken region could only be held at an electrode's
potential. That is the recess of `frenkel::fieldmap`, an equipotential
extension of the electrode. This note adds a broken region of finite
conductivity. It first settles when that changes the answer at all.

## Summary

- **One steady solve of `div(sigma grad phi) = 0` over every cell**, with
  `sigma` given per cell by the caller. Broken cells take the channel value
  and intact cells a small leak value `sigma_d > 0`. It goes through the same
  `geode-fem` assembly and solve as the field map, on the same lattice-aligned
  mesh. It needs no second solver and no second mesh.
- **Premise question.** With a perfectly insulating dielectric, a channel
  attached to one electrode is an equipotential whatever its conductivity. A
  finite channel conductivity changes the steady answer only for a channel
  that bridges two conductors, or for a dielectric that leaks. This note
  treats both cases with the one solve. The time-dependent case is out of
  scope.
- **The `sigma -> infinity` limit** reproduces the recess map with a relative
  field error of about `12 / (sigma_c / sigma_d)` in the test geometry. The
  field stays correct up to the largest ratio tried, `1e18`.
  **Terminal currents** at an electrode that the channel touches lose digits
  as about `1e-16 * ratio`, so they are good to `1e-6` up to a ratio of
  `1e10`.

## Formulation

The model is steady conduction in a linear ohmic medium. The derivation
below is the standard one and is marked **[textbook]**: it is derived here,
not taken from a paper.

Charge conservation is `div J + d(rho)/dt = 0`. Ohm's law is `J = sigma E`
and the field is quasi-static, `E = -grad phi`. In steady state
`d(rho)/dt = 0`, so

```text
div(sigma grad phi) = 0.
```

At a jump in `sigma` the potential is continuous (there is no dipole layer)
and so is the normal current, `sigma_1 dphi/dn|_1 = sigma_2 dphi/dn|_2` (from
the divergence theorem applied to `div J = 0` on a thin pillbox). The
electrodes are Dirichlet surfaces: the top plane is at `V` and the bottom
plane at 0. The side walls carry no normal current, the same natural boundary
as the field map. The weak form is the one the field map solves, with
`sigma` in place of `eps0 eps_r`.

**Interface charge.** The permittivity does not enter the steady problem.
Gauss's law then fixes the free charge that builds up wherever `eps / sigma`
changes. On an interface with normal `n` from region 1 into region 2 it is
`q_s = n . (eps_2 E_2 - eps_1 E_1)`. The charge relaxes in on the time scale
`eps / sigma`. This is the mechanism by which a steady current sets the field
instead of the permittivity. The solve here returns `phi` and `E`; it does
not compute `q_s`. A consumer that needs `q_s` can form it from the cell
fields and its own `eps_r`. Nothing in #58 needs it.

**Linearity and scale.** `phi` and `E` depend only on the ratios of the
conductivities, so the solver is handed `sigma / max(sigma)`. Currents scale
with the absolute values.

## Premise question: when does a finite channel conductivity matter?

The curator's question (issue #58, comment of 2026-11-05) was whether the
finite conductivity can matter at all for a channel that touches one
conductor. The answer, derived here:

1. **Perfect insulator, `sigma_d = 0`.** The channel is a region `Omega_c`
   joined to one electrode, with no current through the rest of its
   boundary. The solution of `div(sigma grad phi) = 0` there, with `phi = V`
   on the contact and zero normal flux elsewhere, is `phi = V` throughout
   (multiply by `phi - V` and integrate: `integral sigma |grad phi|^2 = 0`).
   Whatever `sigma_c` is, the channel is an equipotential extension. The
   field outside it is then the electrostatic one, which the recess map
   already gives.
2. **Bridging channel.** A channel that joins two conductors at different
   potentials carries a current. Along a uniform channel the drop is linear,
   and the current is `V / R` with `R = L / (sigma_c A)` (in parallel with
   the leak through the dielectric).
3. **Leaky dielectric, `sigma_d > 0`.** Current leaves a non-bridging channel
   through its walls and tip, so the channel carries a drop and its tip sits
   below the electrode potential. As an order-of-magnitude estimate (derived
   here, not from a paper), a channel of length `L` and radius `r` leaks a
   current of order `sigma_d V L` and has resistance of order
   `L / (sigma_c r^2)`. The relative drop is therefore of order
   `(sigma_d / sigma_c) (L / r)^2`. In the test geometry (`L = 2 a0`, a
   one-cell column) the measured tip-field error is `12 / ratio`
   (table below).
4. **Time-dependent charging** of the channel through its own resistance is
   a third case. It is a charge-relaxation problem with displacement current
   and belongs with growth (#59). It is out of scope here.

**Choice.** Cases 1 to 3 are covered by the one steady solve with a leak
conductivity `sigma_d > 0` in every intact cell. A zero `sigma_d` is rejected
as input (`ConductingError::BadConductivity`), because it leaves a floating
channel undetermined; the `sigma_d -> 0` limit is reached by taking the ratio
large. The consequence of case 3 is worth stating plainly. For a non-bridging
channel, finite conductivity matters only when `sigma_c / sigma_d` is not
much larger than `(L / r)^2`, that is for a weakly conducting channel or a
strongly leaking dielectric. Otherwise the recess map gives the field, and
this solve agrees with it to `~ (L / r)^2 / ratio`. The bridging case (the
state after contact) and the electrode currents are what this solve adds.

Rejected, as in the issue: (a) a two-step solve (conduction in the channel,
then Laplace in the dielectric with the channel potential as Dirichlet data),
which gives the equipotential answer for any non-bridging channel; (b) a
time-dependent relaxation solve, which is case 4.

### Source of `sigma_d`

`sigma_d` is a **named input**, per cell, like the channel value. frenkel
supplies no default for either. Every cell's conductivity is a field of
`ConductingSpec::sigma`, and nothing in this issue puts a value in the tree.
Where a caller needs a physical value, the place to take it from is the
pre-breakdown conduction of M4 (`frenkel::conduction`), as the chord
conductivity `J(E) / E` at the operating field. That law is nonlinear, so it
would need an outer iteration (a `sigma(E)` dependence), which this issue
leaves out. The channel value is the M4 post-breakdown conductivity, and
#16 wires it. The tests use `sigma_d = 1 S/m`, which is `assumed`. Only
ratios enter the fields, and no number enters `docs/data-provenance.md`.

### Literature

- H. J. Wiesmann, H. R. Zeller, "A fractal model of dielectric breakdown and
  prebreakdown in solid dielectrics," *J. Appl. Phys.* 60, 1770–1773 (1986),
  doi:10.1063/1.337219. **[read]** (#683): section II (p. 1771) models the
  voltage drop along the breakdown tree by prescribing a Dirichlet potential
  `V_0 + F_s s` proportional to path length `s` at constant internal hold field
  `F_s` (interpreted via an S-shaped NDR characteristic on p. 1773), **not**
  by solving `−div(σ grad φ) = 0` with a finite channel conductivity `σ_c`.
  No equation or number is taken from the paper; the ohmic conduction
  formulation above is the textbook one and does not depend on it.
- Steady conduction and its interface conditions: **[textbook]**, derived
  above. For a standard treatment of conduction and charge relaxation, see
  H. A. Haus and J. R. Melcher, *Electromagnetic Fields and Energy*
  (Prentice Hall, 1989), chapter 7. **[unchecked]**: named as a pointer
  only; the derivation here does not rely on it.

## Method

- **Mesh.** The lattice-aligned Kuhn mesh of `frenkel::fieldmap`, with every
  cell kept, built by the shared `fieldmap::lattice_mesh` helper. Each cell
  holds `6 refine^3` tetrahedra of equal volume.
- **Assembly and solve.** `geode_core::assembly::electrostatic::
  assemble_electrostatic` with `sigma / max(sigma)` per tetrahedron in the
  `eps_r` slot and zero charge, then `ElectrostaticSystem::solve` and
  `recover_e_field`. The common factor `eps0` that `geode-core` applies does
  not change `phi`. `geode-fem` uses the same route for its own conduction
  solve (`crates/geode-core/src/assembly/current_path.rs` at the pinned
  commit in the Tier A table of `CONTRIBUTING.md`). This is the reuse the
  "a block is designed once" rule asks for.
- **Terminal current.** The Galerkin current into a terminal is minus the
  sum, over its nodes, of the residual
  `r_i = sum_t sigma_t integral_t grad(lambda_i) . grad(phi)`. The free-node
  residuals are zero, so the terminal currents sum to zero. The element
  integral is `geode_core`'s public `tet_p1_local`, the same element routine
  the assembly uses. The assembled full matrix
  (`ElectrostaticSystem::k_full`) carries the same operator up to the
  constant `eps0` that `geode-core` applies — it accumulates
  `eps0 * (sigma_t / max(sigma)) * tet_p1_local`, the same element routine —
  and reading it needs no `faer` type and no new dependency: the sibling
  module does exactly that, in `multi_electrode::reaction_charges`, through
  `as_ref()`, `col_ptr()`, `row_idx()` and `val()`. The element-order sum is
  kept here for accuracy, not for reach. At an electrode the channel touches
  the terminal current is a cancellation of a quantity of order `1 / ratio`,
  and accumulating element by element keeps digits that reading the
  `eps0`-scaled matrix and dividing the scale back out loses; measured, the
  two formulations stop agreeing well inside the ratios this model is sold on
  ("Usable ratio range" below). The second design is deliberate and priced,
  not an oversight. The sum runs serially in a fixed order.
- **Outputs.** Cell-mean potential (the exact volume mean of the P1 field),
  potential at fine-mesh nodes, cell-mean `|E|` (the same average as
  `CellFields`), and the current into each electrode. A path is a list of
  cells, and `path_potentials` returns the potential along it; its last cell
  is the tip. `dielectric_fields(channel_sigma)` returns a `CellFields` with
  the channel cells as conductor, so `CellFields::rates` feeds
  `GenerationRate` exactly as for the field map.

## Analytic checks

All are in `crates/frenkel/tests/fieldmap_conducting.rs`.

| Case | Reference | Tolerance | Why exact for P1 |
|---|---|---|---|
| Bridging one-cell channel, `sigma_c / sigma_d = 1e3`, 5 x 5 x 4 cells, refine 2 | `phi = V (1 - z/d)` along the axis; `I = V (sigma_c + 24 sigma_d) a0^2 / d` into the bottom, minus that into the top; `E = V/d` everywhere | `1e-12 V` (nodes), `1e-9` relative (current, field) | `sigma` varies only laterally, so the uniform field solves the problem exactly, and P1 holds linear fields exactly |
| Full-width channel over layers 0..2 of 4 (a planar tip), ratios `1, 10, 1e3, 1e6` | `E_d = V / (d_c sigma_d / sigma_c + d_d)`, `E_c = E_d sigma_d / sigma_c`, tip potential `V - E_c d_c`, `I = sigma_d E_d A` | `1e-9 E_d`; tip and current `1e-9` relative; current balance `1e-12 + 1e-14 ratio` | The 1-D series stack. The potential is piecewise linear in `z`, with a kink on a mesh plane |
| Uniform conductivity | `E = V/d` | `1e-9` | Parallel plate |
| Floating conducting cell at the centre of 5 layers, ratio `1e6` | cell potential `V/2` | `1e-9` (round-off `~1e-16 ratio`) | Point inversion `(x, y, z) -> (n - x, n - y, d - z)`, `phi -> V - phi` (the Kuhn mesh has it; a plain `z -> d - z` mirror it lacks) |

The planar tip is the case with a closed-form tip field. The tip of a thin
channel has none, because the field at a convex conductor corner is singular.
For a thin channel the checks are the `sigma -> infinity` limit and
refinement.

## Measurements

Run on 2026-11-06 (debug build). The geometry is a one-cell channel down the
centre column, over layers 0..2, of a 9 x 9 x 4 lattice at refine 2 and
`V = 1 V`. Its reference is `field_map` with the same column recessed by two
layers (`eps_r` uniform). "Field error" is the largest relative difference
of the cell-mean `|E|` over the dielectric cells. "Balance" is
`|I_top + I_bottom| / I_bottom`.

| `sigma_c / sigma_d` | Field error | Tip-cell potential (V) | Balance |
|---|---|---|---|
| 1 | 9.5e-1 | 0.6250 | 5.6e-15 |
| 1e1 | 5.8e-1 | 0.7496 | 4.4e-15 |
| 1e2 | 9.6e-2 | 0.9414 | 1.4e-14 |
| 1e4 | 1.2e-3 | 0.9993 | 2.2e-12 |
| 1e6 | 1.2e-5 | 0.99999 | 3.6e-11 |
| 1e8 | 1.2e-7 | 1.0000 | 2.4e-9 |
| 1e10 | 1.2e-9 | 1.0000 | 2.2e-7 |
| 1e12 | 1.2e-11 | 1.0000 | 3.3e-4 |
| 1e14 | 1.5e-13 | 1.0000 | 5.1e-2 |
| 1e16 | 1.9e-14 | 1.0000 | 6.9e-1 |
| 1e18 | 3.2e-14 | 1.0000 | 5.4e1 |

At ratio 1 there is no channel, and the tip-cell potential is the
parallel-plate value at the cell centre, `1 - 1.5/4`. The field error falls
as `12 / ratio`, the first-order approach to the equipotential limit, until
it reaches round-off.

### Usable ratio range

- **Fields and potentials:** every ratio tried, to `1e18`. The sparse LU in
  `geode-core` showed no breakdown in the field.
- **Terminal current at an electrode the channel touches:** the residual
  there is `sigma_c` times a potential difference of order `1 / ratio`, a
  cancellation. Its error grows as about `1e-16 * ratio`, as the balance
  column shows. Use ratios up to `1e10` when that current matters to `1e-6`.
  The current into an electrode the channel does not touch keeps full
  precision at every ratio (`2.240e-8 A` throughout the sweep), and in a
  two-terminal problem it is the same current. A bridging channel carries a
  current of order `sigma_c` itself, so there the cancellation is harmless.

The same cancellation is why this current is summed element by element rather
than read off `ElectrostaticSystem::k_full` (the "Terminal current" bullet
above). Instrumenting `conducting_map` to compute it both ways on every case
in `crates/frenkel/tests/fieldmap_conducting.rs` — summing `k_full phi` over
a terminal's nodes and dividing the `eps0` scale back out — gives, at the
electrode the channel touches, over the `10^e` sweep of
`large_ratio_recovers_the_equipotential_extension`:

| `sigma_c / sigma_d` | relative difference, element-order sum vs `k_full` read |
|---|---|
| `1e2` | `3.8e-13` |
| `1e4` | `4.1e-11` |
| `1e6` | `2.6e-10` |
| `1e8` | `4.0e-7` |
| `1e10` | `2.5e-5` |
| `1e12` | `3.7e-3` |
| `1e16` | `7.8e-1` |

At an electrode the channel does not touch, the two agree to round-off in
every case measured (relative difference at most `2.5e-15`), which is the
full precision the bullet above reports. At ratio `1e16` they share no
significant digits at the touching electrode: `-7.00e-9 A` from the
element-order sum against `-3.16e-8 A` from the matrix read.

**Read the trend, not the digits.** The mid-range entries depend on how the
matrix read is arranged, because both sides are already cancelling and the
`eps0` round trip (`eps0` is not a power of two) spends further digits on a
sum that has none to spare. An independently written probe (issue #577)
measured the same two endpoints — round-off at the non-touching electrode,
`7.7e-1` and the same `-7.00e-9 A` at ratio `1e16` — but values up to three
decades smaller through the middle of the range. So the result here is the
growth with ratio and the breakdown at the top of it; the individual
mid-range figures are not a tolerance and should not be used as one.

The loss is not merely cosmetic. With the read arranged as measured above,
the current balance would miss the `1e-6` assertion that
`large_ratio_recovers_the_equipotential_extension` makes at ratio `1e10`
(`2.5e-5` against `1e-6`); with the `#577` probe's smaller mid-range
difference it would pass. That assertion stops at `1e10` by design, and the
sweep continues to `1e16` without it
(`crates/frenkel/tests/fieldmap_conducting.rs:104-134`), so depending on the
arrangement the reuse either fails that test or silently degrades the
terminal current in the `sigma -> infinity` limit this model exists to
recover. Keeping the element-order sum avoids both.

### Refinement of the tip field

The cell directly under the channel tip, on a 7 x 7 x 4 lattice with a
two-layer channel, at ratio `1e2`. The value is the cell-mean `|E|` in V/m.

| refine | 1 | 2 | 3 | 4 |
|---|---|---|---|---|
| `|E|` under the tip | 5.206e8 | 5.559e8 | 5.685e8 | 5.749e8 |

The successive differences shrink (3.5e7, 1.3e7, 6.4e6), and the
test asserts that. The largest single-tetrahedron field grows without bound
over the same runs (5.9e8 to 1.15e9), as at any conductor corner.
Determinism: the whole solution (fields, potentials, both currents) is
bit-identical at 1, 2 and 8 threads (test
`conducting_map_is_bit_identical_across_thread_counts`).

## Change to `frenkel::fieldmap`

The mesh construction, the mesh-size check and the cell averaging moved
from the body of `field_map` into crate-private helpers (`lattice_mesh`,
`LatticeMesh`, `check_mesh_size`, `magnitude`) that both solves use. The
public API of `fieldmap` and its results are unchanged, and the existing
field-map tests pass untouched.

## Out of scope

- Wiring the conductivity to the M4 post-breakdown models (#16).
- Growth (#59), Joule heating and temperature (#60), more than two electrodes
  and floating conductors at a set bias (#57). The floating conducting cell
  above is a passive region of high `sigma`, not a #57 conductor.
- Time-dependent charging, displacement current, and `sigma(E)` or
  `sigma(T)`.
- The interface charge `q_s` as an output (see "Formulation").
- The M7 growth loop keeps its own lattice stencil solver
  (`docs/design/m7-growth.md`, §2); this solve is the device-geometry case.
