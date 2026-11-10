# M1/M8 design note: sample populations

Status: written for issue #363. Roadmap: `docs/roadmap.md`, milestones M1 and M8.

`integrator::run` simulates identical samples that differ only in their
defect variates. This slice adds a population: samples that differ in
thickness, area and edge field, with a small extrinsic sub-population, and
reports the failure fraction against time by mode. The integrator, lattice and
rate laws are used unchanged ("a block is designed once"). Fitting an
intrinsic/extrinsic mixture and per-mode area scaling are #367.

Source marks follow `CONTRIBUTING.md`, "Citation marks".

## 1. Mapping onto the integrator

| Quantity | Realisation |
|---|---|
| Thickness `t = t0 r` | Field `E0 / r` at the same voltage. The lattice keeps its integer layer count. `Lattice::from_parameters` rounds `t/a0` to a whole number, so a new lattice per sample would quantise the thickness; the field does not. |
| Area `A = A0 a` | A lattice with `n = round(n0 sqrt(a))` columns per side. Cell counts are integers, so the realised ratio `(n/n0)^2` is reported. A draw that rounds below one column is refused. |
| Edge enhancement `beta` | Per-cell field map (`Problem::with_fields`): cells of the lateral-boundary columns get `beta` times the field. |
| Roughness | Same map: column `c` is thinned by `rho_c`, field `E/(1 - rho_c)`. |
| Extrinsic | Effective thinning `tau`: field `E/(1 - tau)` on a fraction `f_ext` of samples. |

With every spread 0 and `f_ext = 0` no map is set and the field is not
divided: the run is `integrator::run`, bit for bit (tested). A field map is
built only when roughness or edge enhancement is on.

Rejected (from the issue): a lattice per sample for thickness (quantised);
a pre-existing defect cluster as the extrinsic mechanism (needs initial state
in the detector; out of scope).

## 2. Distributions (all assumed)

No source read for this slice fixes a form, so every parameter is
`Source::Assumed` (`docs/data-provenance.md`):

- `r = 1 + sigma_t z`, `a = 1 + sigma_A z`, `z` standard normal.
- `beta = 1 + sigma_beta |z|` (half-normal, `beta >= 1`: an enhancement).
- `rho_c = sigma_r |z_c|`, independent per column (no spatial correlation, out
  of scope), a local thinning.
- Extrinsic flag: `u < f_ext` for one uniform `u`.

`z` is Box and Muller's `sqrt(-2 ln u1) cos(2 pi u2)` with `u1 = 1 - u` in
`(0, 1]` [textbook], so `|z| <= sqrt(2 * 53 ln 2) = 8.58`, and the code uses
`Z_MAX = 8.6`. A spread with `sigma * Z_MAX >= 1` could give a non-positive
thickness, area or local thickness and is **refused**, never clamped.
Thickness stays positive for `sigma_t < 0.116`.

## 3. Streams

Draws use `rng::stream(domain_seed, sample, k)` with
`domain_seed = seed ^ mix64(0x504f5055 + domain)`; the defect variates use
`seed` itself. A sample's draws depend on `(seed, sample)` only, and adding
variation does not move the defect sequence (tested: with thickness varied
only, `t_BD` is the plain run's times the rate ratio, per sample). Roughness
columns use `(roughness_seed, sample, column)`.

## 4. Predicted thickness broadening

For a separable law under a constant field every vacant cell has the rate
`lambda(E)`, so cell `c` fires at `e_c / lambda(E)` and
`t_BD(E) = t_BD(E0) lambda(E0) / lambda(E)` sample by sample (same variates).
With `E = E0 / r`:

```text
ln t_BD,i = ln t_BD,0,i + ln[lambda(E0) / lambda(E0 / r_i)]
```

For `lambda ∝ E^n` this is `+ n ln r_i`, and `Var(ln r) = sigma_t^2 (1 + O(sigma_t^2))`
[textbook, delta method]. The extra variance of `ln t_BD` over the plain
population is therefore `n^2 sigma_t^2`. The test (`n = 3`, `sigma_t = 0.02`,
`N = 4000`) compares the sample variance of the paired difference with that,
within four standard errors of a sample variance, `4 sqrt(2/(N-1))`, plus the
`3 sigma_t^2` neglected relative term. The per-sample identity above is tested
to `1e-9` relative.

## 5. Limits

- One layer here. A stack takes the same draws
  (`PopulationSpec::draw` is a pure function of `(seed, sample)`) in
  `stack::StackPopulation` (#390; `docs/design/m8-stacks.md` section 9), which
  shares this module's lattice-rounding and per-cell field code.
- Roughness, edge enhancement and extrinsic thinning only raise fields, so a
  sample never fails later than its smooth, intrinsic twin (tested).
- A law that is not a separable power law in field runs the per-cell-hazards
  path under a map, which is exact and slower.
- Not calibrated to measured data; no live data is used.
