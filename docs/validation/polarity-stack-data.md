# Validation: polarity dependence against published stack data

Status: written for issue #443 (parent #439). Tests:
`crates/frenkel/tests/polarity_validation.rs`. Code under test: per-electrode
offsets (`ElectrodeOffsets`, #441) and the polarity-dependent generation law
(`InjectionEnergy`, `StackIv::injection`, #444). Citation marks follow
`CONTRIBUTING.md`.

## Result in one line

**Both sources were read. The model does not reproduce the published
polarity dependence of the Fowler-Nordheim slope: it has the wrong direction
for both of Casperson's three-layer stacks, with the parameters fixed below
and nothing tuned.** The Verma observation is of a mechanism (hole injection
at one Si/SiO2 interface) the model does not contain, so it is not compared.

## Sources read

| Source | Mark | What was read |
|---|---|---|
| J. D. Casperson, PhD thesis, Caltech 2004 (`thesis.caltech.edu/2079`, 172-page PDF) | [read] | Printed pp. 85-92 (PDF pp. 115-122): Sec. 4.3.2, Figs. 4.6, 4.7, 4.9 and 4.10, rendered and read as images. Table 2.1 (p. 24), Table 3.2 (p. 42) and the Fig. 4.8 and 4.9 captions for the stack inputs. The earlier note that the host could not fetch the PDF was wrong: `thesis.library.caltech.edu/2079` times out, `thesis.caltech.edu/2079/02/Julie_Casperson_Thesis.pdf` does not. |
| S. Verma, PhD dissertation, "Tunnel barrier engineering for flash memory technology", Stanford 2010 (`purl.stanford.edu/ds551wt1033`, file `SVerma_Thesis-augmented.pdf`) | [read] | Printed pp. 75-79 (PDF pp. 95-99): the text and Figs. 4.4, 4.7 and 4.8. The record's access is `view: world, download: world`, licence CC BY-NC 3.0. The earlier "abstract only" mark was wrong; the full text is public. |

The PDFs were fetched into scratch directories outside the repository and
are not stored in it. Only the numbers below and short paraphrases are used.

## Casperson, the numbers

The slope `E_o` is that of `log(J / E^2)` against `1 / E` (Sec. 4.3.2; the
axis of Fig. 4.6 is `1 / E` in m/V, so `E_o` is in V/m; the logarithm base is
not stated, which a ratio does not need). Fig. 4.6 shows the Si3N4 stack's
plot between -5.5 V and -8.8 V and gives `E_o = 8.90e9`. `E_o` is "directly
proportional to the barrier height" and comparable only within one sample
(p. 85). The slopes, as printed (Figs. 4.7 and 4.10), for electrons injected
from the Al gate and from the n+-Si substrate:

| Structure (Agere) | Al injects | Si injects | Al / Si |
|---|---|---|---|
| Al2O3 single layer | 1.5e10 | 4.4e9 | 3.4 |
| Si3N4 single layer | 7.0e9 | 6.0e9 | 1.2 |
| HfO2 single layer | 4.8e9 | 8.4e9 | 0.57 |
| **Si3N4 / Al2O3 / Si3N4** | **8.9e9** | **1.7e9** | **5.2** |
| **HfO2 / Al2O3 / HfO2** | **8.1e9** | **1.5e9** | **5.4** |

Two points the issue did not state, and which the source corrects:

- **The stack is Si3N4 / Al2O3 / Si3N4**, not "HfO2-based", for the figure
  with `8.9e9`. Both Si3N4- and HfO2-based three-layer stacks are in the
  thesis (Figs. 4.7 and 4.10).
- **The "flip" between the two stacks is a labelling effect.** The columns
  are labelled "-bias" and "+bias", but the Je arrows of the schematics show
  the Al gate injecting under "-bias" in Fig. 4.7 and under "+bias" in
  Fig. 4.10 (the stacks are drawn mirror-wise: Al on the left in 4.7, Si on
  the left in 4.10). Read per injecting electrode, the two stacks agree: Al
  injection has the larger slope by a factor 5 in both. This is a reading of
  the schematics, not a statement in the text. The text says only that for
  HfO2 electrons from Si meet a taller barrier than from Al (p. 91), which
  agrees with the table.

## Casperson, the model

Stacks (the layers listed from the Al gate, `z = 0`; positive `V` makes the
Si end the cathode, `conduction/injection.rs`):

| Input | Si3N4 stack | HfO2 stack | Source |
|---|---|---|---|
| Layers | Si3N4 / Al2O3 / Si3N4 | HfO2 / Al2O3 / HfO2 | Figs. 4.7, 4.10 |
| Barriers (conduction-band offsets from Si) | 2.4 / 2.8 / 2.4 eV | 1.5 / 2.8 / 1.5 eV | Table 2.1 |
| Relative permittivity | 7.6 / 9 / 7.6 | 40 / 9 / 40 | Table 2.1 |
| Thickness per layer | 4 nm | 6 nm | Fig. 4.8 caption (4 / 4 / 4 nm); Table 3.2, sample 6 (6 / 6 / 6 nm; the figure does not give it, so linking it to Fig. 4.10 is an assumption) |
| Effective mass | 0.3 m0 | 0.3 m0 | assumed |
| Bias range of the slope | 5.5 to 8.8 V | 5.5 to 8.8 V | Fig. 4.6 for the first; assumed for the second |
| Al-side electrode offset (`ElectrodeOffsets`) | 0.4, 0.8, 1.6 eV | 0.4, 0.8, 1.6 eV | assumed; the thesis puts the asymmetry at the Al interface (p. 86) |

All were fixed before the run. The fitted barriers of Fig. 4.9 (4.2 eV for
Si3N4; 6.8 eV or 5.2 eV for Al2O3 by polarity) were *not* used, since the
polarity difference in them is the quantity to be explained. Pass rule (the
issue's): same direction, same order of magnitude, no tuning.

The numbers below are taken at a direct-tunnelling energy window of **120 kT**
(`CASPERSON_WINDOW_KT`). They were first measured at the default window
(`DtQuadrature::default()`, 40 kT); #544 then measured that the default is not
converged for the HfO2 stack on exactly this quantity — the applied-bias slope
ratio — where it read `0.93 / 0.88 / 0.77`. See finding 4 of the #460 section
below. #546 re-recorded this table at the converged window, so it now agrees
cell for cell with the `(a) offsets, applied bias` column of the #460 table.
The conclusion does not change either way, since 0.88 is as much the wrong
direction as 0.77.

| Stack | Al-side offset | Model Al / Si | Published |
|---|---|---|---|
| Si3N4 | 0.4 / 0.8 / 1.6 eV | 0.97 / 0.89 / 0.78 | 5.2 |
| HfO2 | 0.4 / 0.8 / 1.6 eV | 0.94 / 0.90 / 0.88 | 5.4 |

**The model fails the pass rule**: the direction is reversed in every case
(the Al-injection slope comes out below the Si-injection slope) and the
magnitude is near 1 where the thesis has about 5. No parameter was changed
afterwards. `casperson_polarity_ratios_are_not_reproduced` pins this.

What was checked about the cause, and what was not (the two untested
explanations below are repeated in the section "Repeat under the two open
explanations", #460):

- The sign convention is right: a single 4 nm layer with a taller barrier at
  the `z = 0` electrode carries *less* current when that electrode injects
  (`I(+6 V)` 3.2e-10 A against `I(-6 V)` 6.1e-11 A), as it should.
- The fitted slope against the applied `|V|` goes the other way, because the
  offsets also set a flat-band voltage `(at_origin - at_far_end) / q` that
  shifts the effective bias by the same amount in the opposite sense for the
  two signs. The size of that shift (about 2 `V_fb / V`, 25 % at 0.8 V and
  6 V) matches the observed reversal in the one case looked at, but the
  separation of the two effects was **not** carried out for the stacks above.
- Whether the thesis's `E` includes a flat-band correction is not stated, so
  the comparison depends on a convention the source does not fix. This
  needs a decision; it is not settled here and is not a reason to tune.
- Not tried: a model with the barrier asymmetry inside the Al2O3 layer (the
  thesis's own reading), mass per layer, the substrate band bending and the
  semiconductor (the model has none).

## Verma, what was found

Printed p. 78-79, Fig. 4.7 (charge-pumping `D_it` on a **single-SiO2** TANOS
flash cell, not a bilayer): under program (positive gate field, 10.5 to
13.5 MV/cm, electrons from the substrate) no interface-defect increase is
seen; under erase (negative gate, -10.5 to -13.2 MV/cm, holes from the
substrate) `D_it` grows. The author ascribes it to hole injection (anode hole
injection model). p. 75 (Fig. 4.4) compares `D_it` with and without
fluorine for an oxide / high-k / oxide stack, not by polarity.

So the sign is: **interface-state growth under one polarity only, the one
that injects holes.** The model cannot reproduce or contradict it: its
conduction is electrons only (`DirectTunnelling`), and its growth law
(`bilayer_defect_growth_...`) gives positive growth under *both* signs on an
assumed bilayer, which is not what Verma saw. That difference is not a model
failure on a like-for-like case, since the stack, the carrier and the
interface differ. The issue's "bilayer" premise does not match the
dissertation: its bilayer-like stack (OA) appears only in the endurance plot
(Fig. 4.8b); no polarity-resolved `D_it` result for it was found in
pp. 75-79 (the rest of the dissertation was not searched for one). The comparison is therefore recorded as **not applicable** (hole
injection not modelled), with the reading above. (Superseded by #470: see "Repeat with hole conduction" below.)

## Acceptance criteria

| Criterion | Status |
|---|---|
| Three-layer stack: slope ratio between polarities against Casperson (same direction, same order of magnitude; parameters listed) | **Performed; not met.** Wrong direction for both stacks (table above). Parameters listed; nothing tuned. |
| Interface-state growth under one polarity in a bilayer, in sign (Verma) | **Read; repeated with hole conduction in #470; not met.** Source shows one-polarity (hole-injection) growth on a single SiO2 layer; the model's hole-fed growth is equal under both polarities (section "Repeat with hole conduction"). |
| One provenance row per dataset | Done: rows for each source and for the test inputs. |
| Units and stack details from the source, not guessed | Done for Casperson (above). Where the figure leaves a value open (HfO2 stack thickness, bias range, mass, offsets) it is marked assumed. |

## What the structural tests assert (model only)

Slope is `-d ln(I/V^2) / d(1/V)` between 6 V and 9 V for each sign, from
`StackIv::solve` with direct tunnelling, so that the ratio of the two slopes
is unit-free. All stack numbers are `Source::Assumed`.

| Test | Asserts |
|---|---|
| `a_symmetric_stack_has_no_polarity_dependence` | a single layer between equal electrodes: slope ratio 1 to 1e-9 |
| `an_asymmetric_stack_has_a_polarity_dependent_slope` | an assumed three-layer stack: ratio differs from 1 by more than 1 %. No magnitude is asserted |
| `reversing_the_layer_order_inverts_the_slope_ratio` | mirror symmetry: the reversed stack has the reciprocal ratio, on the other side of 1 |
| `unequal_electrodes_break_the_symmetry_of_one_layer` | a single layer with unequal electrode offsets has a polarity-dependent slope, and swapping the offsets inverts the ratio |
| `bilayer_defect_growth_under_one_polarity_is_positive_and_polarity_dependent` | with the #444 law: growth rates are finite and non-negative, positive somewhere for either polarity, different between polarities, and rise with `\|V\|` |
| `casperson_polarity_ratios_are_not_reproduced` | the negative result above, pinned |

The use of an interface energy for the layer behind it remains `unverified`
(`docs/design/m2-kinetics.md`, section 6).

## Repeat under the two open explanations (#460)

Status: written for issue #460; the (a) column re-run 2026-11-13 under a
corrected flat-band sign (#539, see finding 1), and every column re-run
2026-11-14 at a converged quadrature energy window (#544, see finding 4).
Test: `casperson_ratios_under_convention_and_asymmetry_placement`. Same
stacks, bias window (5.5 to 8.8 V), mass, permittivities and pass rule as
above; the variants and their sizes were fixed before the run and nothing was
tuned.

**Every number in this section is taken at a direct-tunnelling energy window
of 120 kT** (`CASPERSON_WINDOW_KT` in the test, set through
`DirectTunnelling::with_quadrature`), not at the `DtQuadrature::default()`
value of 40 kT. Finding 4 says why and gives the convergence evidence. This
section and `## Casperson, the model` above are the only two taken at 120 kT;
every other modelled section of this note still takes its numbers at the 40 kT
default, through `stack()` in `polarity_validation.rs` or
`DirectTunnelling::new` in `semiconductor_electrode.rs`, neither of which
replaces `DtQuadrature::default()`. The two windows differ only for the HfO2 stack's
applied-bias column; since #546 re-recorded "Casperson, the model" above at
this same 120 kT window, the applied-bias numbers here are now identical to
the ones there, cell for cell. A disagreement between the two would mean one
of the two tests is no longer running at `CASPERSON_WINDOW_KT`.

- **(a) Convention.** The bias that acts on the stack is `V_eff = V - V_fb`,
  `V_fb = (at_origin - at_far_end) / q`. `PotentialProfile` adds the built-in
  contribution as an uncharged solve at `-V_fb` and the applied bias as a
  second uncharged solve at `V`; both are linear in the voltage and add, so
  the single bias acting on the stack is `V - V_fb`. The corrected slope is
  fitted against `V_eff` over 5.5 to 8.8 V, each point solved at
  `V = V_eff + V_fb`. The applied slope is the #443 one, re-measured here at
  the 120 kT window (#544; at the default window the two differ for the HfO2
  stack). With `V_fb = +x` the
  corrected points are solved over `5.5 + x` to `8.8 + x` V on the positive
  branch and `-5.5 + x` to `-8.8 + x` V on the negative one, so the two
  branches no longer span the same *applied* window: at x = 1.6 the negative
  branch reaches only -3.9 to -7.2 V, where the model current falls to about
  1e-36 A (Si3N4) and 1e-47 A (HfO2). That is far below anything measurable,
  but it is still finite and non-zero in double precision — re-checked at both
  windows for #544 — so the fit is well defined and all six ratios came out
  finite and positive; whether the corrected negative branch is still inside
  the Fowler-Nordheim regime the fit assumes was not checked. The asymmetry of
  the applied window is a property of this convention and not of the stack,
  and it is why the corrected ratio grows with x; #544 measured that this
  growth is not a quadrature artifact (finding 4).

  Note the converse, which finding 4 turns on: it is the *applied*-bias fit
  whose two branches sit at unequal **acting** bias. With `V_fb = +x` the
  applied fit solves `V = 5.5` to `8.8` V at `V_eff = 5.5 - x` to `8.8 - x`
  and `V = -5.5` to `-8.8` V at `V_eff = -5.5 - x` to `-8.8 - x`, so its
  positive branch reaches an acting bias of only 3.9 V at x = 1.6. The
  corrected fit drives both branches at `|V_eff|` of 5.5 to 8.8 V by
  construction. Both conventions are asymmetric, but in different variables,
  and the quadrature truncation tracks the acting bias.
- **(b) Placement.** Electrode offsets zero; the Al2O3 layer split into two
  halves of equal thickness with barriers `2.8 + d/2` (Al side) and
  `2.8 - d/2` eV, d = 0.4, 0.8, 1.6 eV, so the mean is the Table 2.1 value.
  The fitted 6.8 / 5.2 eV of Fig. 4.9 stay out. With no electrode offset
  `V_fb = 0`, so the two conventions coincide for (b).

Model Al / Si slope ratio (published: 5.2 Si3N4 stack, 5.4 HfO2 stack), all
at a 120 kT energy window:

| Stack | Offset / d (eV) | (a) offsets, applied bias | (a) offsets, corrected bias | (b) in-layer |
|---|---|---|---|---|
| Si3N4 | 0.4 | 0.97 | 1.26 | 1.16 |
| Si3N4 | 0.8 | 0.89 | 1.45 | 1.25 |
| Si3N4 | 1.6 | 0.78 | 1.66 | 1.13 |
| HfO2 | 0.4 | 0.94 | 1.09 | 1.08 |
| HfO2 | 0.8 | 0.90 | 1.23 | 1.12 |
| HfO2 | 1.6 | 0.88 | 1.57 | 1.08 |

To six figures, as printed by the test (`--nocapture`):

| Stack | d (eV) | applied | corrected | in-layer |
|---|---:|---:|---:|---:|
| Si3N4 | 0.4 | 0.971680 | 1.257366 | 1.160641 |
| Si3N4 | 0.8 | 0.894231 | 1.445966 | 1.251652 |
| Si3N4 | 1.6 | 0.782789 | 1.657580 | 1.128890 |
| HfO2 | 0.4 | 0.937023 | 1.086575 | 1.080114 |
| HfO2 | 0.8 | 0.902495 | 1.225387 | 1.121548 |
| HfO2 | 1.6 | 0.883926 | 1.565138 | 1.082365 |

The applied-bias and in-layer columns have `V_fb = 0` in the *fit* (the
in-layer variant has no electrode offsets, and the applied slope is fitted
against `V` directly), so they were unchanged by the 2026-11-13 re-run; only
the corrected-bias column moved then. The 2026-11-14 window re-run (finding 4)
moved the opposite set: the HfO2 applied column, by up to 15 %, because
`V_fb = 0` in the fit does not mean `V_fb = 0` on the stack — the (a) stacks
carry the offset either way.

Findings:

1. **The convention accounts for the direction, not the magnitude.**
   Correcting for the flat-band shift moves the ratio *above* 1 (1.09 to
   1.66), which is the published direction, and it grows with the offset in
   both stacks. It does not reach the published size: 1.09 to 1.66 is a factor
   3 to 5 below 5.2 and 5.4, the same shortfall as (b) below. So the slope
   convention explains the sign of the discrepancy and not its size, and the
   two variants no longer separate on direction.

   **Checked 2026-11-14 (#544).** This finding is *not* a quadrature artifact.
   The range read 1.08 to 1.66 at the default 40 kT window and reads 1.09 to
   1.66 at the converged one — a shift of at most 0.32 % on any of the six
   values, which changes nothing about the finding. The growth with the offset
   survives unchanged. See finding 4.

   **Corrected 2026-11-13 (#539).** This finding previously read "the
   convention is not the explanation: correcting for the flat-band shift moves
   the ratio *further* below 1 (0.36 to 0.79), not toward 5", and the
   corrected-bias column above read 0.36 to 0.79. Both came from the flat-band
   correction applied with the wrong sign: this note and `fn_slope_eff` took
   the acting bias to be `V + V_fb`, where `PotentialProfile` makes it
   `V - V_fb`, so every corrected point was solved at a bias shifted the wrong
   way. The engine was right and is unchanged; the test's convention was
   reversed. The 0.36 to 0.79 range is withdrawn, and the refutation is
   recorded here rather than silently overwritten.
2. **Placing the asymmetry inside the Al2O3 layer restores the direction**
   (ratio 1.08 to 1.25, above 1 in all six cases). It does not restore the
   magnitude: the excess over 1 is 0.08 to 0.25 where the thesis has 4.2 to
   4.4. Read literally the pass rule (same direction, same order of
   magnitude) is met, since 1.25 is within a factor 10 of 5.2; read as
   "reproduces the size of the effect" it is not, and it is recorded here as
   direction restored, magnitude not. The ratio does not grow with d
   (it peaks at 0.8 eV), so a larger asymmetry in this model would not close
   the gap either.
3. **What is not settled.** Neither variant tests whether the thesis's `E_o`
   reflects the barrier alone, as it states ("directly proportional to the
   barrier height", p. 85), where the model's slope also depends on the
   thickness and mass of every layer. Whether another input (mass per layer,
   the Al-side interface) would close the magnitude was not tried, since that
   is fitting.

4. **The 40 kT energy window is not converged for the HfO2 stack, and the
   exposed column is the applied-bias one, not the corrected one** (#544).
   Issue #544 suspected the corrected column of carrying a truncation artifact
   from the default `DtQuadrature` window, on the ground that this convention
   solves its two branches at applied biases differing by `2 V_fb`, with the
   negative branch reaching only -3.9 V at x = 1.6 — and that #521 reports the
   40 kT truncation error growing as `|V|` falls. **Measured, the hypothesis is
   refuted, and its converse holds.**

   The window was swept over 40, 80, 120, 240 and 480 kT. All 18 values are
   identical to six significant figures at 80 kT and above, so the grid is
   converged there; 120 kT is what the test commits
   (`CASPERSON_WINDOW_KT`), and it is also the value #521 reports as
   converged. Moving up from the 40 kT default to that converged window —
   every percentage in this finding is referred to its 40 kT value, so it can
   be re-derived from the six-figure 40 kT column below against the 120 kT
   table above:

   | Column | Si3N4 stack | HfO2 at 40 kT (d = 0.4, 0.8, 1.6) | HfO2 change |
   |---|---|---|---|
   | applied | unchanged to 6 figures | 0.928180, 0.877617, 0.768995 | **+0.95 %, +2.83 %, +14.9 %** |
   | corrected | unchanged to 6 figures | 1.083305, 1.221457, 1.560114 | +0.30 %, +0.32 %, +0.32 % |
   | in-layer | unchanged to 6 figures | 1.081419, 1.122460, 1.080942 | -0.12 %, -0.08 %, +0.13 % |

   So the corrected column is insensitive to the window (under 0.35 %
   everywhere, against the 1 % criterion #544 set), and the note's causal
   sentence about the growth with x stands on its own. What separates the two
   conventions is the range of **acting** bias `V_eff` each drives its
   branches at, not the applied `V` that #544 reasoned from. The corrected
   convention holds both branches at `|V_eff|` of 5.5 to 8.8 V by
   construction, and over that range the measured window sensitivity of the
   *ratio* is at most 0.32 %; the applied-bias fit takes its positive branch
   down to 3.9 V, where the slope moves 13.0 %.

   That bound on the ratio is a measurement, not a cancellation, and the one
   per-branch pair measured here shows why the distinction matters. For HfO2
   at d = 1.6 eV the two corrected branches sit in the *same* 5.5 to 8.8 V
   window, yet they do not move together between 40 kT and the converged
   window: the positive branch, which is the ratio's denominator, falls
   0.321 % (from `2.061552e2` to `2.054935e2`), while the negative branch is
   unmoved at `3.216257e2` to seven figures. The whole of the ratio's
   +0.322 % is that single branch's move (`3.216257e2 / 2.061552e2 =
   1.560114` against `3.216257e2 / 2.054935e2 = 1.565138`, and
   `1 / (1 - 0.003210) - 1 = +0.322 %`), where an error common to both
   branches would have left the ratio fixed. So the truncation error is not a
   function of `|V_eff|` alone: it differs between injection directions at
   equal acting bias. For the other five cases only the ratio change was
   recorded, which bounds that ratio's window sensitivity and not either
   branch's separately.

   The applied-bias fit is the asymmetric one in `V_eff`, and there the error
   does not cancel in the ratio at all: for HfO2 at d = 1.6 eV the whole of
   that move sits in the positive branch, whose acting bias runs 3.9 to 7.2 V
   and whose slope falls by 13.0 % (from `2.870023e2` at 40 kT to
   `2.496854e2` at the converged window), while the negative branch
   (7.1 to 10.4 V) is unmoved at `2.207034e2` to seven figures. That single
   branch is the ratio's denominator, so a 13.0 % fall in it is exactly the
   14.9 % rise in the ratio tabulated above (`1 / (1 - 0.1300) - 1`); the two
   percentages are one measurement stated twice, not two.

   Only the HfO2 stack is affected. Read against the barriers, the 40 kT
   cut-off is 1.03 eV at 300 K, below the 1.5 eV HfO2 face barrier and well
   below the 2.4 eV Si3N4 one; the Si3N4 stack does not move at any window
   tried. That the HfO2 faces (relative permittivity 40 against the Al2O3
   layer's 9) also take little of the applied voltage is consistent with its
   current coming from higher in the window, but that reading was not measured
   separately and is not relied on here.

   Consequences recorded rather than deferred: the HfO2 applied values
   `0.93 / 0.88 / 0.77` of the earlier run are **withdrawn** in favour of
   `0.94 / 0.90 / 0.88`, the test now pins the window explicitly instead of
   inheriting `DirectTunnelling::new`'s default (so #522's adaptive window
   cannot move these numbers silently), and
   `casperson_polarity_ratios_are_not_reproduced` — which fits the same
   applied-bias quantity — was pinned at the same window under #546, so the
   "Casperson, the model" table above now reads `0.88` and matches this
   column. The negative result is unaffected: 0.88 is still the wrong
   direction against a published 5.4, and nothing was tuned.

   The current at the lowest-`|V|` point of the corrected negative branch was
   re-checked for underflow at both windows, since a zero there would make the
   slope meaningless rather than merely truncated. It does not underflow:
   -1.297089e-36 A (Si3N4) and -2.125723e-47 A (HfO2) at d = 1.6 eV, both far
   above the double-precision floor.

`casperson_polarity_ratios_are_not_reproduced` is kept: it still pins the
electrode-offset result. Under #546 it was re-measured at
`CASPERSON_WINDOW_KT`, the same window as this section, so for the HfO2 stack
its recorded ratios are no longer the pre-#544 ones and now equal the
applied-bias column above exactly rather than differing by up to 15 %. Which
window each recorded number was taken at is stated in both sections.

## Repeat with hole conduction (#470)

The model now has hole tunnelling (`docs/design/m4-conduction.md` section 16),
and the Verma comparison is repeated by
`verma_one_polarity_growth_is_not_reproduced_by_hole_injection_alone` in
`polarity_validation.rs`: one SiO2 layer (6 nm, 3.9; electron barrier 3.15 eV
and mass 0.5 m0, hole barrier 4.5 eV and mass 0.4 m0, all assumed), the
`InjectionEnergy` law fed with the hole flux and hole energy of `Injection`.

**Result: negative, as recorded.** The hole flux is positive under both
polarities and equal for the two to rounding (6 V: 8.0e12 /(m^2 s) at both
signs; 7.5 V: 4.4e16), because the two electrodes are the same metal and so
inject holes alike. The hole-fed generation rate is therefore equal under
program and erase polarity, where Verma sees growth under one only. Holes are
also far below the electron flux at the same bias (6 V: 8.0e12 against
1.3e19 /(m^2 s)). Hole conduction alone does not give one-polarity growth;
that needs the electrodes to differ for holes (a gate work function against a
semiconductor substrate), which the model does not have (electrode offsets
shift conduction-band barriers only; semiconductor electrodes are #472 and
#474). Nothing was tuned. The earlier entry "not applicable (hole injection
not modelled)" is superseded: the comparison is performed and not met.

## Repeat with an interface step (#471)

`InterfaceSteps` (design note section 14) now takes a signed step at each
internal interface, with its own source. The repeat needs a step taken from a
read measurement of barrier asymmetry by direction of injection in a layered
dielectric, not from the slopes being explained. **No such source was found**
(`docs/literature/interface-step-sourcing.md`): Brewer et al. 2004, the source
cited for "about 1 eV", measures single films. So the comparison was **not run**
and no step was chosen or tuned to reach 5.2 and 5.4. Parameters used: none.
The #460 result above stands as the last comparison made. The model is ready
for the step once a read source exists.

## Follow-up

The magnitude gap of finding 2 is open. For Verma's observation, the open step
is a hole supply that differs between the two electrodes; #474 provides it
(section "Repeat with a silicon electrode and holes (#474)" below). The
per-layer interface step of #471 is available and awaits a read source.


## Silicon electrode in place of a metal (#472)

Test: `polarity_comparison_with_a_silicon_electrode_is_recorded` in
`crates/frenkel/tests/semiconductor_electrode.rs`. One 4 nm film (`eps_r`
3.9, barrier 3.0 eV, mass 0.5 m0), a 4.1 eV gate at `z = 0`, doped silicon at
`z = L` (`N = 1e23 /m^3`, `n_i = 1e16 /m^3`, `E_g = 1.12 eV`, `chi = 4.05 eV`,
`eps_s = 11.7`; all `Source::Assumed`), electrons only, the Fowler-Nordheim
slope ratio over 6 to 9 V as above (silicon injecting over gate injecting).

| electrode | slope ratio, recomputed at #516 | slope ratio as first recorded (#472) |
|---|---|---|
| two metals (symmetric film) | 1.000 | 1.000 |
| p-type silicon | 0.6257 | 1.082 |
| n-type silicon | 0.6256 | 0.755 |

**Recomputed for #516.** The first values were computed with the contact
chemical potentials split by the dielectric voltage `q (V - psi_s)` instead of
the applied `q V`, and with a surface carrier population that did not respond
to the band bending. The 6 to 9 V slopes are far from flat band, so they were
affected. The table is recomputed at the fixing commit of #516, by the same
test. **Still unvalidated**: only the two flat-band hole fixtures of #510 and
#513 and the hole, electron and destination cases of #516 have an independent
integral behind them (`conduction_holes.rs`, `semiconductor_electrode.rs`); the
Poisson solve, quantum confinement and every other geometry are not checked,
and nothing here is compared with measured current.

Result: the silicon electrode still makes the polarity dependence differ from
1, but the two doping types no longer give opposite directions: at these
fields the band bending brings the surface edge to the Fermi level for both,
and they agree to 4 digits. It remains **negative with respect to the
published direction and size**: the published ratios of finding above are 5.2
and 5.4 (stacks with Al and Si electrodes), and a ratio of 0.63 is nowhere
near them. The hole-inclusive repeat is #474. Nothing was calibrated; the
inputs are illustrative, not read from a source, so this records the model's
behaviour, not a comparison with data.

## Hole source for 0 < |V| < |V_fb| (#520)

For a gate whose work function is 0.1 eV above the silicon's (`V_fb = +0.1 V`,
silicon at `z = L`), the hole current at `V = -0.01 V` was a silent `0.0`
because the profile drive parameter `V - psi_s` is positive there while the
contacts are ordered by `V < 0`. The source of holes is now taken from the
sign of `V`. References: 1.8106052523176476e-12 A/m^2 at `V = -0.01 V`, and
1.1519864750984463e-11 A/m^2 at the voltage where the drive parameter is
exactly zero (`V = -0.06463430140846008 V`), from the library's own
common-reference ideal-reservoir construction (Gehring 2003, sections 3.3.1
and 3.4.1), as tabulated in the issue; all inputs `assumed`. Tests:
`conduction_holes.rs`.

## Repeat with a silicon electrode and holes (#474)

Test: `the_hole_supply_differs_between_the_two_electrodes_and_leaves_electrons_alone`
in `crates/frenkel/tests/semiconductor_electrode.rs`. The 4 nm film of the
#472 section with valence-band inputs added (hole barrier 4.5 eV, mass 0.4 m0,
assumed), the 4.1 eV gate at `z = 0` and doped silicon at `z = L` as above,
the hole supply taken from the valence band of the silicon and the energy
referred to its valence edge (design note section 17). Hole flux of the
`Injection` at +6 V and -6 V, as printed by
`the_hole_supply_differs_between_the_two_electrodes_and_leaves_electrons_alone`
after the correction of #516, at commit `47ca8a8` (the head before the merge with
main), and re-run at `c4f7894` (the merge with main), where it prints the same
values at displayed precision (p-type 6.2e18 / 1.7e21, n-type 6.2e18 / 1.7e21), on a tree that also carries the receiving
valence edge of issue #513 (the +6 V values are unchanged from the values
before that edge at displayed precision: the receiving floor relative to the
source Fermi level is -4.757287898228399 eV p-type and -4.757241978474709 eV
n-type, inside the window whose bottom is -5 eV), the source limit of #510
(carried by the -6 V value). The electron source limit of #512 does not change
these hole fluxes: `Injection::hole_flux` is built from the hole profile with
the hole-channel contacts (`supply_contacts(..., true)` in `stack.rs`), while the
electron limit (`supply_contacts(..., false)`) enters only the electron column
current, and the same test asserts that `i_total` with the hole channel on is
bit-identical to the electron-only stack at both polarities:

| electrode | +6 V, /(m^2 s) | -6 V, /(m^2 s) | ratio (+6 / -6) |
|---|---|---|---|
| p-type silicon | 6.2e18 | 1.7e21 | 0.0037 |
| n-type silicon | 6.2e18 | 1.7e21 | 0.0037 |

Values as first recorded (#474), before the correction of #516: p-type
6.2e18 / 3.2e20 (ratio 0.019), n-type 6.2e18 / 3.5e16 (ratio 177). **They were
affected** by the contact chemical potentials being split by the dielectric
voltage and by the surface hole population not responding to the band
bending; the table above is recomputed at the fixing commit of #516 by the
same test. It is **still unvalidated** away from flat band (see the #472
section), and nothing is compared with measured current.

Result: **the Casperson slope comparison stays negative** (electron results
are bit-identical with the hole channel on; the slope ratios are 0.63 and
remain far from 5.2 and 5.4). For the **Verma** comparison the first result,
that the hole flux is polarity dependent by a factor of 50 to 180 in a
direction depending on the doping type, **does not survive the correction in
its doping dependence**: the hole flux is still strongly polarity dependent
(a factor of about 270 between +6 V and -6 V), but p-type and n-type silicon
now agree to better than 1 % and the direction is the same. The film,
barriers and masses are assumed, and no parameter was tuned to any quoted
number. The statement that a polarity-selective hole supply exists once the
electrodes differ for holes stands; the statement that its direction follows
the doping type does not.
