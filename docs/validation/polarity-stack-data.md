# Validation: polarity dependence against published stack data

Status: written for issue #443 (parent #439). Tests:
`crates/frenkel/tests/polarity_validation.rs`. Code under test: per-electrode
offsets (`ElectrodeOffsets`, #441) and the polarity-dependent generation law
(`InjectionEnergy`, `StackIv::injection`, #444). Citation marks follow
`CONTRIBUTING.md`.

## Result in one line

**No published comparison was performed.** Neither source text could be read,
so no quoted number was compared with and nothing was calibrated to one. What
the tests do assert is the direction and unit-free structure of the model's
polarity dependence, which needs no source.

## Source status

| Source | Mark | What was possible |
|---|---|---|
| J. D. Casperson, PhD thesis, Caltech 2004 (thesis.library.caltech.edu/2079), pp. 87, 92 as given in the issue | [unchecked] for these figures | The PDF could not be fetched from the build host, and no notes have been supplied on #289. Chapter 2 and pages 56-58 were read in an earlier pass (`docs/literature/m4-graded-barriers.md`), which also found that other quoted page numbers did not match the text. Treat pp. 87 and 92 as unverified. |
| S. Verma, PhD dissertation, Stanford 2010 (purl.stanford.edu/ds551wt1033), pp. 75, 78 as given in the issue | [abstract] | No full text available. |

The unit of the quoted Fowler-Nordheim slopes and the stack details (layer
materials, thicknesses, electrodes, bias range) are not in the issue and were
not guessed. The provenance rows in `docs/data-provenance.md` record the
figures as quoted by the issue, `unchecked`, and not used as data.

## Acceptance criteria

| Criterion | Status |
|---|---|
| Three-layer stack: ratio of FN slopes between polarities against Casperson (same direction, same order of magnitude; parameters listed) | **Not performed.** The stacks and units are unknown, so neither direction nor magnitude can be mapped to a model stack. The quoted values are not reproduced here beyond the issue's text and are not used. Re-open when the text is read. |
| Interface-state growth under one stress polarity in a bilayer, in sign (Verma) | **Not performed.** Only the model's own sign was checked (below); the measured sign is unread. |
| One provenance row per dataset | Done: rows for each source and for the test inputs. |
| Source unreadable: say so, do not calibrate | Done: this note. No parameter was tuned. |

## What the tests assert (model only)

Slope is `-d ln(I/V^2) / d(1/V)` between 6 V and 9 V for each sign, from
`StackIv::solve` with direct tunnelling, so that the ratio of the two slopes
is unit-free. All stack numbers are `Source::Assumed`.

| Test | Asserts |
|---|---|
| `a_symmetric_stack_has_no_polarity_dependence` | a single layer between equal electrodes: slope ratio 1 to 1e-9 |
| `an_asymmetric_stack_has_a_polarity_dependent_slope` | an assumed three-layer stack: ratio differs from 1 by more than 1 %. No magnitude is asserted |
| `reversing_the_layer_order_inverts_the_slope_ratio` | mirror symmetry: the reversed stack has the reciprocal ratio, on the other side of 1. This is the structural part of the published flip between the Si3N4-based and HfO2-based stacks, not a reproduction of it |
| `unequal_electrodes_break_the_symmetry_of_one_layer` | a single layer with unequal electrode offsets has a polarity-dependent slope, and swapping the offsets inverts the ratio |
| `bilayer_defect_growth_under_one_polarity_is_positive_and_polarity_dependent` | with the #444 law: growth rates are finite and non-negative, positive somewhere for either polarity, different between polarities, and rise with `\|V\|` |

The last row checks that the model's growth has a sign (positive) and depends
on polarity. It does not show agreement with Verma. The use of an interface
energy for the layer behind it remains `unverified`
(`docs/design/m2-kinetics.md`, section 6).

## To close this issue's comparison

Read Casperson pp. 87 and 92 and Verma pp. 75 and 78 (or find the true pages),
record the units, stacks, electrodes and bias range, replace the two
provenance rows with the pages actually read, build the named stacks with
sourced barriers and masses (`Source::Assumed` otherwise, listed), and apply
the pass rule: same direction, same order of magnitude, without tuning.
