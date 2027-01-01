# Validation: restricted calibration of `λ_ref` on the 2.67 nm SiO2 `T_63` of Wu et al. 2002

Status: written for issue #343 (M11 clause (c); `docs/roadmap.md`), the first
slice on **measured** times. Test: `crates/frenkel/tests/sio2_calibration.rs`.
Extraction: `scripts/sio2-wu2002-fig4-extract.py`. Method:
`docs/design/m11-calibration.md` section 2. Citation marks follow
`CONTRIBUTING.md`. Nothing here changes a production constant: `LAMBDA_REF`
stays `assumed`, `SampleResult::time_calibrated` stays `false`, no preset is
added and the law's `VALIDITY` is unchanged.

## Result

**The restricted fit passes its same-series check.** Fitting only the time
scale at two voltages on the 10⁻⁸ cm² capacitor reproduces the other three
times within 0.14 decades (factor 1.4), inside the predeclared 0.30-decade
tolerance. At the three larger areas the model overpredicts time by 0.17 to
0.65 decades. Its two-layer lattice gives a weaker area dependence
(`β_sim ≈ 2.0`) than the paper infers from area scaling (β = 1.64).

[Independent validation](#9-independent-validation-review) remains open.
The pulse studies reach sub-millisecond times but cannot establish the
accuracy of this fit for another dataset or for hard breakdown.

## 1. Source and conditions

E. Y. Wu, A. Vayshenker, E. Nowak, J. Suñé, R.-P. Vollertsen, W. Lai and
D. Harmon, *IEEE Trans. Electron Devices* 49(12), 2244–2253 (2002),
doi:10.1109/TED.2002.805606, **[read]**: section II (p. 2245), section III-B
and the Fig. 4 caption (p. 2246), the Fig. 5 caption (p. 2247), and the bitmap
of Fig. 4 itself (p. 2246, right column). Conditions as the paper states them:

| Item | Value | Where |
|---|---|---|
| Structure | `p+`-poly / SiO2 / `n`-Si capacitors, four areas: `10⁻²`, `10⁻⁴`, `2.5 × 10⁻⁷`, `10⁻⁸ cm²` | Fig. 4 caption; legend of Fig. 4(b); Fig. 5 caption |
| Oxide thickness | `2.67 nm` (TEM and quantum-mechanical C–V) | Fig. 4 caption; section II |
| Stress | constant voltage, `140 °C` | section II |
| Endpoint | "the initial breakdown event ... regardless of it being a soft or hard breakdown" | section II |
| Statistic | `T_BD` at 63 %, "obtained from a distribution with at least 40 samples, and some with as many as hundreds"; the error bar is "comparable to the size of symbols plotted" | section II |
| Censoring | none stated; raw times are not available | — |
| Time window | "`∼10` to `10^5 s`" at wafer level, "`∼10^5` to `10^7 s`" on bonded modules | section II |
| Thickness-variation correction | applied "whenever necessary" [26] | section II |

Reuse terms: closed journal; only numbers read off the figure are recorded
here (CONTRIBUTING, "Data"), no figure or table is reproduced.

## 2. Digitized observations

**Method.** The figure is a 1-bit bitmap of 1720 × 1112 px embedded in page 3,
taken at its native resolution (no resampling). Panel (a) is `T_BD` against
`V_G` (semi-log), panel (b) log–log; the same 17 symbols appear in both.

1. *Axes* from the tick marks drawn inward from each frame: eleven decade
   ticks, 91.4 px per decade (residuals ≤ 1.5 px), labelled at every second
   tick `10⁸`, `10⁶`, `10⁴`, `10²` (glyphs read at 1 px), so `10^10 s` at the
   top frame line and `10^0 s` at the bottom; five inner voltage ticks at
   `3.0` to `5.0 V` every `0.5 V` (linear in (a), 230.2 px/V, residuals
   ≤ 1.6 px; logarithmic in (b), 895.4 px per ln unit, residuals ≤ 0.8 px),
   frame edges at `2.5` and `5.5 V`.
2. *Second reading of the axes.* The two vertical lines of panel (a) that the
   caption places at `3.0 V` and `3.5 V` fall on ticks 2 and 3 (`x` = 322.5
   and 439.5 against 324.0 and 440.5). Every symbol lands within 0.009 V of a
   round voltage, and the voltages named in the Fig. 5 caption (`3.45, 3.6,
   3.8, 4.0, 4.2, 4.4, 4.6, 4.8, 5.0 V`) all occur. Panel (b) is an
   independent reading: the two panels agree in `log10 T_63` to 0.035 decades
   at worst, 0.009 on average.
3. *Symbols*: seeds from the cores left by an erosion that removes the 5 px
   connecting lines (filled symbols) and from enclosed white holes (open
   symbols); centres by overlap with the legend glyphs; circle or square by the
   ink in the two bounding-box corners no line touches; area from the legend
   (filled circle `10⁻²`, open circle `10⁻⁴`, filled square `2.5 × 10⁻⁷`, open
   square `10⁻⁸ cm²`), which also matches the Poisson ordering at fixed
   voltage. Legend blocks and panel labels are excluded. At 4.4007 V in panel
   (b) the filled symbol has an ambiguous corner score. Its unique filled
   counterpart within 0.02 V and 0.04 decades in panel (a) is a square.
   Each time reading uses its own symbol centre.
   Each panel contributes 4, 4, 4 and 5 observations in legend order.

**Uncertainty.** One pixel is 0.011 decades and 0.0043 V; through the `n = 44`
slope the latter is 0.02 decades. The digitization uncertainty is therefore
about 0.02 decades, below the paper's symbol-sized error bar (±0.13 decades).
The voltages below are the paper's nominal values.

| Area (cm²) | `V_G` (V) | `log10 T_63` panel (a) | panel (b) | mean | `T_63` (s) | Fit / held out / not fitted |
|---|---|---|---|---|---|---|
| `10⁻⁸` | 4.20 | 4.071 | 4.066 | 4.068 | 1.17e4 | fit |
| `10⁻⁸` | 4.40 | 3.124 | 3.116 | 3.120 | 1.32e3 | fit |
| `10⁻⁸` | 4.60 | 2.254 | 2.253 | 2.253 | 179 | held out |
| `10⁻⁸` | 4.80 | 1.521 | 1.532 | 1.526 | 33.6 | held out |
| `10⁻⁸` | 5.00 | 0.843 | 0.844 | 0.843 | 6.97 | held out |
| `2.5 × 10⁻⁷` | 4.00 | 4.076 | 4.066 | 4.071 | 1.18e4 | not fitted |
| `2.5 × 10⁻⁷` | 4.20 | 3.119 | 3.110 | 3.114 | 1.30e3 | not fitted |
| `2.5 × 10⁻⁷` | 4.40 | 2.276 | 2.258 | 2.267 | 185 | not fitted |
| `2.5 × 10⁻⁷` | 4.60 | 1.428 | 1.433 | 1.431 | 27.0 | not fitted |
| `10⁻⁴` | 3.60 | 4.661 | 4.650 | 4.656 | 4.53e4 | not fitted |
| `10⁻⁴` | 3.80 | 3.545 | 3.553 | 3.549 | 3.54e3 | not fitted |
| `10⁻⁴` | 4.00 | 2.462 | 2.428 | 2.445 | 278 | not fitted |
| `10⁻⁴` | 4.20 | 1.609 | 1.608 | 1.609 | 40.6 | not fitted |
| `10⁻²` | 3.45 | 4.278 | 4.295 | 4.287 | 1.94e4 | not fitted |
| `10⁻²` | 3.60 | 3.310 | 3.312 | 3.311 | 2.05e3 | not fitted |
| `10⁻²` | 3.80 | 2.418 | 2.411 | 2.415 | 260 | not fitted |
| `10⁻²` | 4.00 | 1.488 | 1.483 | 1.485 | 30.6 | not fitted |

Observed range: `3.45` to `5.0 V`, `7` to `4.5 × 10⁴ s` (3.8 decades), one
thickness, one temperature, one injection condition (substrate injection,
`p+` gate), first breakdown soft or hard. These are *digitized values*, not
numbers printed by the paper.

## 3. Baseline simulation

- Law: `PowerLaw::new(2.67 nm)` with its production constants (`n = 44`,
  `V_ref = 4 V`, `T_ref = 413.15 K`, `LAMBDA_REF = 1`, the assumed `E_a`
  is inactive at `T = T_ref`). Stress: `ConstantVoltage`, `T = 413.15 K`.
- Geometry, **assumed**: `a0 = 1.335 nm` so that two layers are the 2.67 nm
  oxide (M1 adopts no cell size, `docs/validation/percolation.md`, Summary);
  `749 × 749` columns, so the lattice is `1.0 µm × 1.0 µm`, the `10⁻⁸ cm²`
  capacitor to rounding, with `NeighbourRule::Face`. For both fitting and
  prediction we scale the reference `η` by `(A_patch/A_target)^(1/β_sim)`.
  The factor is nearly one for this lattice and the fitted capacitor.
- One run at `V_ref`, `λ_ref = 1`: 2000 samples, seed `20261203`, bit-identical
  across thread counts by construction of the stream. Output:
  `β_sim = 1.985 [1.917, 2.053]`, `η_sim = 1.333e-3 s [1.302e-3, 1.364e-3]`
  (95 % profile-likelihood bounds). This is the law of `S`, the time at unit
  rate.
- Time-change check: for this law and stress, `AF(V) · t_BD(V) = t_BD(V_ref)`
  per sample to 1e-9 at 4.2 and 5.0 V. At each target area,
  `S_63(V) = η_target / AF(V)`. One reference run supplies all voltages.

The measured slope for this dataset is β = 1.64, **inferred by the paper from
area scaling** ("the error bars in the Weibull slopes remain very large",
p. 2247), not fitted to a per-device distribution. `β_sim` is fitted to
simulated times. The comparison is therefore labelled *area-scaling slope
against simulated slope*: 1.985 against 1.64, 21 % apart, with the
two-layer geometry, not the physics, as the likely cause (section 6).

## 4. Fit: the time scale only

`λ̂` is the geometric mean of `S_63(V) / T_63,meas(V)` over the calibration
subset `{4.2, 4.4 V}` of the `10⁻⁸ cm²` series (the two longest-time points;
the direction a use-oriented preset extrapolates is toward higher voltage).
`n`, `V_ref` and the law are not fitted.

| Quantity | Value |
|---|---|
| `λ̂` (per vacant cell, `V_ref = 4 V`, `413.15 K`, 2.67 nm) | `1.42e-8 1/s` (`ln λ̂ = −18.067`) |
| from `η_sim` bounds | ±2.4 % |
| from the spread of the two calibration points (`T_63 · AF` differs by a factor 1.15) | ±7 % |
| Monte Carlo scale and two-point spread combined in quadrature | about ±8 % |
| patch consistency | the same fit on `32`, `128` and `256`-column patches with the Poisson step `η(A₂) = η(A₁)(A₁/A₂)^(1/β_sim)` gives `1.47e-8`, `1.47e-8`, `1.37e-8`: within 4 % of the full-area run |

The ±8 % describes only the two contributions above. The paper gives
symbol-sized error bars on the measured times. A common shift of +0.13 decades
in both calibration times would divide `λ̂` by `10^0.13 ≈ 1.35` while
preserving their spread. The dependence between those errors is unknown, so
the total measurement uncertainty on the fitted rate remains unquantified.

## 5. Held-out check

The predeclared acceptance limit for this feasibility study is **0.30 decades**
in `log10 T_63` (about a factor of two in time). It allows more than the
estimated 0.13-decade symbol error and 0.02-decade digitization error because
one fixed exponent represents all three held-out voltages.

For scale, changing the exponent by 6 shifts the prediction from 4.4 to
5.0 V by `6 × log10(5.0/4.4) = 0.333` decades. Combining 0.333, 0.13 and
0.02 in quadrature gives 0.358 decades. The original error calculation
underestimated the exponent contribution. We retain the predeclared
0.30-decade criterion so that correcting the calculation cannot relax the
held-out check.

| `V_G` (V) | `log10 T_63` measured | predicted | residual (decades) | factor |
|---|---|---|---|---|
| 4.60 | 2.253 | 2.300 | −0.047 | 0.90 |
| 4.80 | 1.526 | 1.487 | +0.039 | 1.10 |
| 5.00 | 0.843 | 0.707 | +0.136 | 1.37 |

**Within tolerance: maximum |residual| 0.136 decades.** The sign pattern
(model longer at 4.6 V, shorter at 5.0 V) follows the data's local slope, 45
across 4.4 to 4.6 V and then 39 and 38 across the last two intervals, around
the fixed `n = 44`; it is reported, not tuned away.

## 6. The other areas with the same `λ̂` (not fitted)

Predicted with `λ̂` from section 4 and the model's weakest-link area law
(`η ∝ A^(−1/β_sim)`, `β_sim = 1.985`). All twelve points are over-predicted:

| Series | Residual range (decades) |
|---|---|
| `2.5 × 10⁻⁷ cm²` (×25 in area) | −0.17 to −0.22 |
| `10⁻⁴ cm²` (×10⁴) | −0.31 to −0.51 |
| `10⁻² cm²` (×10⁶) | −0.46 to −0.65 |

The deficit grows with the area ratio, as `β_sim ≠ 1.64` predicts: at
`10⁶` in area the two slopes differ by 0.64 decades in `η`. So `λ̂` from one
area does **not** transfer to another area through this lattice. Within the
data, the four series are consistent with each other under the paper's own
slope: at the voltages they share their spacings are 0.96 to 1.35 decades for
`10⁻²` against `10⁻⁴` (1.22 predicted for β = 1.64) and 0.82 to 0.95 for
`2.5 × 10⁻⁷` against `10⁻⁸` (0.85 predicted).

## 7. What this establishes, and what it does not

- **Established.** The published `T_63(V_G)` of one 2.67 nm capacitor area
  over 3.2 decades is reproduced by frenkel's `PowerLaw` with one fitted time
  scale, to 0.14 decades on held-out points; the time scale is
  `1.42e-8 1/s` per vacant cell on the stated lattice. The ±8 % estimate
  covers Monte Carlo scale uncertainty and the two-point spread only (§4).
- **Not established.** Independent replication (Wu and Suñé 2005 re-plot the
  same database; `docs/literature/sio2-breakdown-time.md`); any other
  thickness, temperature, injection condition or area (section 6); Weibull
  slope against a per-device fit (only the area-scaling slope exists);
  sub-millisecond times or hard breakdown. The highest measured gate voltage
  in Fig. 4 is 5.0 V. Wu and Suñé (2005, Fig. 25) place saturation of
  *defect-generation efficiency* at a maximum electron energy of about
  5–6 eV. Above that energy the tunnelling current can still accelerate
  breakdown. Converting that energy to a gate voltage requires the
  injection conditions (literature note, criteria 5 and 7).
- **For a calibrated preset** the following would be needed: a second,
  independent dataset with per-device times (then the likelihood of
  `docs/design/m11-calibration.md` section 1 applies), a cell size or layer
  count whose `β_sim` matches a measured slope, and a stated validity range in
  thickness and temperature. Until then `LAMBDA_REF` stays `assumed`.
- **Area and polarity** limits are those already recorded in the literature
  note (criterion 7): `T_63 ∝ A^(−1/β)` only without series-resistance drop,
  and `λ_ref` in a `|V_G|`-only law is not transferable between `n`-type and
  `p`-type anodes without the `~1 eV` band offset.

## 8. Reproducing

```sh
python3 scripts/sio2-wu2002-fig4-extract.py <fig4_native.png> fig4.csv   # section 2
python3 -m unittest discover -s scripts/tests                            # extractor output files, no PDF needed
cargo test -p frenkel --test sio2_calibration -- --nocapture             # sections 3 to 6
```

The test pins the outcome (`HELD_OUT_VERDICT`, `BETA_SIM`,
`LAMBDA_DEVICE_LN`, `CROSS_WORST`), so a change of table, geometry or seed is
seen. The PDF is not in the tree; its sha256 is in the operator's library
index (`~/share/papers/INDEX.tsv`, `98d1fa3c…`).

The extractor writes the axis calibration of both panels to `fig4.calib.json`
beside the CSV (`scripts/sio2_wu2002_fig4_outputs.py`: a `.csv` suffix of the
file name, in any letter case, is replaced by `.calib.json`, any other name
keeps it whole, as `fig4` → `fig4.calib.json`). The regression
`scripts/tests/test_sio2_wu2002_fig4_outputs.py`, also run by the
`python-scripts` CI job, writes a synthetic row and calibration under each of
these names and reads both files back (#807).

## 9. Independent validation review

**No qualifying comparison series yet (2027-01-01, #343).** Sections 3–6
still use only E. Y. Wu et al. (2002). The calibration set remains 4.2 and
4.4 V at 1 µm². The 0.30-decade test at 4.6, 4.8 and 5.0 V checks that same
series. The following measurements establish how far the experiments reach
in time. The [literature note](../literature/sio2-breakdown-time.md#short-pulse-evidence)
details their materials, endpoints and sample provenance.

### Ille et al. 2007, Fig. 2

[Ille et al.](https://doi.org/10.1109/EOSESD.2007.4401771) **[read]**, p. 341.
Only the light grey squares represent 2.65 nm. These are digitized centres
at 25 °C in nFET inversion, normalized by the authors to 1.2 µm². The nine
symbols span **8.92 decades**. The four highest voltages have plotted
`T_63` below 1 ms. The figure gives time percentiles without specifying
each pulse width.

| Voltage (V) | log₁₀(T₆₃ / s) | T₆₃ (s) |
|---|---|---|
| 4.30 | 1.97 | 93.2 |
| 4.59 | 0.66 | 4.60 |
| 4.99 | −0.85 | 0.140 |
| 5.23 | −1.74 | 0.0183 |
| 5.64 | −2.88 | 0.00131 |
| 6.15 | −4.27 | 5.31e−5 |
| 6.53 | −5.00 | 1.01e−5 |
| 7.10 | −6.27 | 5.34e−7 |
| 7.49 | −6.95 | 1.11e−7 |

Both axes are logarithmic. In PDF points from the top left, the 2 and
20 V ticks are at x = 347.674 and 481.936. The frame extends past 20 V.
The top and bottom ticks at y = 94.969 and 210.099 give +10 and −10
decades. Intermediate voltage ticks agree within 0.06 pt and decade ticks
within 0.08 pt. Allow 0.2 pt for a centre relative to the ticks (twice
the larger residual rounded up to 0.1 pt per coordinate). That corresponds
to about ±0.35% in voltage and ±0.035 decades in time. This estimates
digitization error only. The paper gives no bounds on experimental or area
normalization error. The last symbol also agrees with the ≈7.5 V nFET point
at 100 ns in Fig. 4, a cross-check within the paper.

To reproduce with Python and `pypdfium2` 5.16.1, supply the paper locally
(PDF SHA-256 prefix `a8f56e04c1e941cf`). The selection excludes the legend
on the right and uses the square fill color, so the overlaid fit lines
and hatched band contribute no points. Reading the rectangle centres with
MuPDF separately gave the same rounded results.

```sh
python3 - ~/share/papers/10.1109_EOSESD.2007.4401771.pdf <<'PY'
import ctypes
import sys
import pypdfium2 as pdf
import pypdfium2.raw as raw

doc = pdf.PdfDocument(sys.argv[1])
page = doc[1]
points = []
for obj in page.get_objects(filter=[raw.FPDF_PAGEOBJ_PATH]):
    left, bottom, right, top = obj.get_bounds()
    x = (left + right) / 2
    y = page.get_height() - (bottom + top) / 2
    if not (348 < x < 480 and 95 < y < 210):
        continue
    rgba = [ctypes.c_uint() for _ in range(4)]
    if not raw.FPDFPageObj_GetFillColor(obj, *rgba):
        continue
    if [c.value for c in rgba] == [192, 192, 192, 255]:
        v = 2 * 10**((x - 347.674) / (481.936 - 347.674))
        log_s = 10 - 20 * (y - 94.969) / (210.099 - 94.969)
        points.append((v, log_s))
assert len(points) == 9
for v, log_s in sorted(points):
    print(f"{v:.2f} {log_s:.2f} {10**log_s:.3g}")
PY
```

### J. Wu and Rosenbaum 2004, Fig. 1(a)

[Corrected reprint](https://doi.org/10.1109/TED.2004.834683) **[read]**,
p. 1529. Three identifiable 2.2 nm squares illustrate the observed span
on the `10⁻⁴ cm²` accumulation devices. Overlapping symbols preclude a full
count. The axis reports inverse oxide field, with an unquantified series
resistance error. The ordinate is nominal time to hard breakdown.

| Square | Centre (px) | `1/E_ox` (10⁻⁸ cm/V) | `t_BD` (s) |
|---|---|---|---|
| Filled, Fowler–Nordheim | 575, 930 | 2.68 | 6.5e−8 |
| Filled, Fowler–Nordheim | 1060, 460 | 5.68 | 0.052 |
| Open, direct tunnelling | 1414, 66 | 7.86 | 4.6e3 |

Use the native 1898 × 2974 px bitmap on PDF page 2 (SHA-256 prefix
`19bc4b843e5461d3` for the PDF), origin at top left. The linear abscissa
runs from 2 to 10 in the table units between x ≈ 464 and 1761. The
log-time axis runs from +4 to −10 between y ≈ 39 and 1154. Half a square
(13 px) allows ±0.08 in the table's field units and ±0.17 decades in time
for reading the plot. The fit line and other marker shapes are excluded.

### Why the comparison stops here

- Ille's series has no confirmed SiO2 composition or independent sample
  provenance. The original areas and normalization slope are missing.
  Treating 1.2 µm² as the original area would hide any dependence of
  these times on the authors’ scaling assumptions. The two-layer lattice
  already misses the Wu area trend (§6), with β = 1.985 against 1.64
  from area scaling.
- Even with known areas, 25 °C falls below the 30 °C lower limit of
  [`PowerLaw`](../../crates/frenkel/src/kinetics/power_law.rs), and the four
  sub-ms points exceed its 6 V upper limit.
  Transferring the 140 °C fit would activate the assumed `E_A_REF` and
  change from a `p+`-gate capacitor to an nFET in inversion. The pulse
  detector can miss the first event.
- J. Wu and Rosenbaum give neither a gate-voltage series with a known
  stress temperature nor a `T_63` statistic. The direct β fit in Lee et al.
  belongs to a different dielectric. No candidate supplies individual
  failure and censoring records for the M11 likelihood.

The independent comparison set is empty. There are no new simulated times,
β residuals or pass/fail verdicts. Resume with independently sourced SiO2
measurements at matched stress, injection and endpoint, with original area
and a measured distribution to test the geometry. Declare the area mapping
and tolerance before scoring. Hard-breakdown validation requires its own
matched endpoint. The production calibration and validity range stay unchanged.
