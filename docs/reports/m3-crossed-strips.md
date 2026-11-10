# M3 report: crossed strips over a thin film, edge and corner enhancement

Milestone M3 in [`roadmap.md`](../roadmap.md), issue #347. Code:
`crates/frenkel/src/fieldmap/crossed_strips.rs`. Test (prints every number
below with `--nocapture`): `crates/frenkel/tests/fieldmap_crossed_strips.rs`.
Inputs are `assumed` (`data-provenance.md`, "M3 crossed strips inputs").

## 1. Claim checked

Two rectangular strip conductors cross with a thin film between them. The
map gives the peak field against the parallel-plate value at the edges and
corners of the overlap, the per-cell field weights for the integrator, and,
with a rate law, the share of first defects landing at corners, edges and the
interior. It is done for a fully stressed crossing and for a partly stressed
one (the second strip at an intermediate potential, and floating).

## 2. Setup

- **Solver.** None new. The geometry becomes two `Conductor`s (plus a
  grounded plane under the lower strip) and goes to
  `fieldmap::multi_electrode::multi_electrode_map`, which uses `geode-fem` by
  the pinned reference. Mesh: lattice-aligned, `refine`^3 hexahedra per cell,
  Kuhn-split.
- **Study case.** 1 nm cells, 16 x 16 columns. Strip A (top) and strip B
  (bottom) are 10 cells wide and 2 cells thick; the film is 2 cells (2 nm,
  permittivity 3.9); the surrounding dielectric is 3.9; 2 cells of it lie
  under strip B before a grounded plane. Strip A is at 1 V. `refine` 2.
  The parallel-plate value is `|V_A - V_B| / t_film` = 5e8 V/m for B at 0.
- **Regions.** Film cells within one cell of two sides of the overlap are
  *corner* (4 per layer), within one of one side *edge*, the rest of the
  overlap *interior*, and the film beyond the overlap *outside*.
- **Peak field.** The field at a convex corner is singular, so the "peak" is
  the maximum **cell-averaged** `|E|` at the stated cell size, over the
  parallel-plate value. It is not a point value.
- **Edge radius.** The mesh is lattice-aligned, so a rounded edge is an
  *inscribed staircase* in whole cells (module documentation). A radius of
  `r` cells removes `r` cells of the strip's film-facing row at each side, so
  the overlap is inset by `r`. With 1 nm cells, a radius of 1 cell is 1 nm;
  radius 6 is three film thicknesses.
- **Law and runs.** `rate = (E / E_ref)^n`, `n` = 6, `E_ref` = 5e8 V/m, a
  test stub. 4000 samples through `integrator::run_sample_with_events` on the
  film lattice (the film cells alone, since breakdown is across the film),
  seed 347001. The observable is the first defect, as in
  [`m3-edge-localisation.md`](m3-edge-localisation.md); the prediction is
  `sum_{i in R} w_i / sum_i w_i`, `w_i = (E_i / E_ref)^n` from the map's own
  cell fields.

## 3. Limits

- **Wide strips.** With both strips as wide as the lattice the problem is
  exactly 1-D. Every film cell equals `V / t_film` to 1e-9 (relative) at
  `refine` 1 and 2, with a surrounding permittivity (1.5) different from the
  film's (3.9), so the surrounding dielectric does not enter.
- **Potential across the film.** In the same limit, with B at `f V` the film
  field is `(1 - f) V / t_film` to 1e-9 for `f` = 0.25 and 0.5.
- **No potential difference.** With both strips at V the reference field is
  zero and no ratio is defined; the code returns none.

## 4. Convergence under refinement

12 x 12 columns, 6-cell strips, otherwise as above, peak cell-averaged
field over the parallel-plate value:

| `refine` | corner | edge | interior |
|---|---|---|---|
| 1 | 1.0069 | 1.0460 | 1.0095 |
| 2 | 1.0112 | 1.0628 | 1.0112 |
| 4 | 1.0149 | 1.0728 | 1.0122 |
| change 2 to 4 | 0.0037 | 0.0100 | 0.0009 |

The tolerance is 0.02 on the change between `refine` 2 and 4, and every
change is below it and smaller than the change before. **It does not
converge tightly:** the edge value is still rising by 0.010 at the last step
(the earlier step was 0.017), as expected when the cell average is taken of a
singular field. The sharp-edge peaks below are therefore lower bounds at the
stated cell size, not limits.

## 5. Results at the study case (`refine` 2)

| Second strip | `V_B` | corner | edge | interior |
|---|---|---|---|---|
| at 0 | 0 V | 1.0113 | 1.0680 | 1.0149 |
| at V/2 | 0.5000 V | 1.0301 | 1.0684 | 1.0150 |
| floating, uncharged | 0.4622 V | 1.0274 | 1.0683 | 1.0150 |

Peaks are over `|V_A - V_B| / t_film`. Floating needs the grounded plane; its potential comes out at 0.4622 V and
the charge on it is zero to 1e-6 of strip A's. In every case the interior
follows the potential across the film, and the edge is the most enhanced
region (about 7 % over the parallel plate here). **The corner cells are not
more enhanced than the edge cells in this map**, contrary to the usual
expectation: their cell average is lower (about 1.03). With the corner
singularity only the cell average is reported, and the corner cell is
averaged over the least favourable neighbourhood at this size; whether a
finer map reverses the order is not shown.

## 6. Where breakdown lands

Predicted and observed share of first defects, study case. All inside the
95 % Wilson interval of the observation:

| Case | Corner | Edge | Interior | Outside |
|---|---|---|---|---|
| B at 0, predicted | 0.0331 | 0.2737 | 0.5144 | 0.1788 |
| B at 0, observed | 0.0307 | 0.2737 | 0.5120 | 0.1835 |
| B at V/2, predicted | 0.0317 | 0.2584 | 0.4914 | 0.2185 |
| B at V/2, observed | 0.0295 | 0.2560 | 0.4940 | 0.2205 |
| B floating, predicted | 0.0320 | 0.2613 | 0.4962 | 0.2106 |
| B floating, observed | 0.0302 | 0.2582 | 0.4995 | 0.2120 |

Wrong exponents are rejected: for `n` = 3 and 9 at least one region's
predicted share falls outside its interval in every case (for B at 0, edge
0.2209 and 0.3099 against [0.2602, 0.2878]). The records are bit-identical on
1, 2 and 8 threads, and so is the map.

## 7. Edge radius

24 x 24 columns, 16-cell strips 6 cells thick, film 2 cells, `refine` 2,
B at 0. "Enhancement" is the largest cell-averaged field in the film over the
parallel-plate value; it sits at the edge. Cell size 1 nm.

| Radius (cells) | Enhancement | Edge peak | Corner peak | Corner / edge / interior / outside, predicted | observed |
|---|---|---|---|---|---|
| 0 (sharp) | 1.0676 | 1.0676 | 1.0055 | 0.0140 / 0.2040 / 0.6657 / 0.1162 | 0.0120 / 0.2097 / 0.6623 / 0.1160 |
| 1 | 1.0582 | 1.0582 | 1.0041 | 0.0175 / 0.2169 / 0.6173 / 0.1483 | 0.0143 / 0.2190 / 0.6212 / 0.1455 |
| 2 | 1.0568 | 1.0568 | 1.0039 | 0.0231 / 0.2375 / 0.5652 / 0.1742 | 0.0245 / 0.2422 / 0.5637 / 0.1695 |
| 3 | 1.0505 | 1.0505 | 1.0032 | 0.0310 / 0.2538 / 0.4883 / 0.2268 | 0.0333 / 0.2645 / 0.4798 / 0.2225 |
| 4 | 1.0491 | 1.0491 | 1.0031 | 0.0452 / 0.2766 / 0.4001 / 0.2780 | 0.0525 / 0.2712 / 0.3902 / 0.2860 |
| 6 | 1.0336 | 1.0336 | 1.0027 | 0.1228 / 0.2475 / 0.1209 / 0.5088 | 0.1235 / 0.2520 / 0.1290 / 0.4955 |

The excess over the parallel plate falls from 0.068 (sharp) to 0.058, 0.057,
0.051, 0.049 and 0.034 at radius 1, 2, 3, 4 and 6 cells: about half of it
remains at three film thicknesses. The fall is slow and not strictly steady, and it is the staircase's: the steps are 1 nm wide, as thick as half
the film, and the sharp-edge reference is itself not converged (section 4),
so the ratios of excess are only indicative. The sweep makes 24 comparisons,
so its intervals use a Bonferroni `z` = 3.1 (family-wise 5 %); at the plain
95 % level the radius 4 corner share (observed 0.0525 against predicted
0.0452) falls outside, as one miss in 24 would by chance.

At radius 6 the inset overlap is only 4 cells wide, so most of the film is
"outside" it, which is why the shares change character in that row.

## 8. Conclusion

The map exists on the existing multi-conductor solve with no second solver.
The interior equals the parallel-plate field exactly in the wide limit, the
breakdown shares agree with the field ratio and rate-law exponent, and the
records are bit-identical on 1, 2 and 8 threads. Open and stated:

- the sharp-edge peak is a cell average that still grows by 0.010 per
  refinement doubling, so the 7 % figure is a lower bound at 1 nm cells;
- the corner cell averages below the edge cells here;
- a radius is a staircase in whole cells, not a rounded boundary
  (body-fitted meshing is out of scope);
- the fields are for a static map, the rate law is a power-law stub, and
  trapped-charge feedback is not modelled.
