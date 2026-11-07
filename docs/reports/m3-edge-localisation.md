# M3 report: breakdown localises at the enhanced-field edge

Milestone M3 in [`roadmap.md`](../roadmap.md), issue #210. Test:
`crates/frenkel/tests/fieldmap_breakdown_location.rs`. Inputs are `assumed`
(`data-provenance.md`, "M3 edge localisation inputs").

## 1. Claim checked

The second done-when clause of M3: a geometry with an edge shows breakdown
statistics shifted toward the enhanced-field region by the amount the field
ratio and the rate law predict.

## 2. Setup

- **Geometry.** 12 x 12 x 3 lattice, 1 nm cells, permittivity 3.9, 1 V. The
  top electrode is recessed by one cell for columns `x >= 6`, so the gap is
  3 nm for `x < 6` and 2 nm for `x >= 6`. The field map is the one from
  `fieldmap::field_map` (`refine` 1), so it includes the non-uniformity at the
  step. The enhanced-field region R is the dielectric cells with `x >= 6`.
- **Law.** `rate = (E / E_ref)^n`, `n` = 6, `E_ref` = 5e8 V/m, declared as a
  power law. A test stub, not a physics model.
- **Runs.** 4000 samples through `integrator::run_sample_with_events` with the
  map passed to `Problem::with_fields`, seed 210001, constant stress.

## 3. Observable and prediction

**Observable: the first defect of each sample, not `last_defect`.** With a
static map the cells are independent exponential clocks of rates
`lambda w_i`, `w_i = (E_i / E_ref)^n`. The first to ring is cell `i` with
probability `w_i / sum_j w_j`, exactly, for any percolation criterion. The
last defect is biased toward the cell that completes the path, so no such
closed form applies to it.

**Prediction:** `P(R) = sum_{i in R} w_i / sum_i w_i`, with the weights from
the map's own cell fields and the law's exponent, never from simulator output.
On a flat region this reduces to `(E_a / E_b)^n` times the cell-count ratio.

## 4. Result

| Case | Predicted | Observed (95 % Wilson) |
|---|---|---|
| Stepped map, `n` = 6 | 0.8190 | 0.8093 [0.7968, 0.8211] |
| Same map, wrong `n` = 3 | 0.6620 | rejected (outside the interval) |
| Same map, wrong `n` = 9 | 0.8935 | rejected (outside the interval) |
| Flat map (no recess), `n` = 6 | 0.5000 | inside the interval |

The prediction lies inside the interval, and both wrong exponents lie
outside it. Without the enhanced region the fraction is the cell-count
fraction, one half. The records (first-defect cells of the 4000 samples) are
bit-identical on 1, 2 and 8 threads.

## 5. Conclusion

The done-when clause holds for this geometry and law. It is shown for a power
law in the field and a static map; trapped-charge feedback is out of scope
(it waits on geode-fem).
