# M8 report: the dielectric between conductors, its cap interface and the measured comparison

Milestone M8 in [`roadmap.md`](../roadmap.md), issue #374, part of #359. Code:
`crates/frenkel/src/materials.rs` (the sets). Tests:
`crates/frenkel/tests/stack_layer_laws.rs` (the cap interface) and
`crates/frenkel/tests/m8_interconductor.rs` (the numbers of sections 4 and 5).
Inputs and figure readings have rows in [`data-provenance.md`](../data-provenance.md).

| Acceptance criterion | Status |
|---|---|
| Presets for a dense SiO2-like dielectric, a carbon-doped low-permittivity dielectric and a cap, each value from a read source, spreads recorded | Met (section 1) |
| The cap interface is a layer with its own rate parameters, and weakening it moves the breakdown into it | Met, a direction check (section 2) |
| One read dataset reproduced in `t_63` and Weibull slope within a stated factor | **Not met.** No read source gives both for one distribution. The sources tried are recorded here and on #289, and three partial comparisons are reported apart (sections 3 and 4) |
| Low-field divergence of the candidate laws for this preset, with an interval | Reported (section 5) |
| Provenance rows for every value and dataset | Added (four new sets, three figure readings, the test inputs) |

Citation marks follow `CONTRIBUTING.md`. The three inter-conductor papers were
read in full for #372 and again for this issue, from the fleet paper library.

## 1. The presets

Four `MaterialSet`s in `materials.rs`, as the sources label the films. Every
entry keeps its own source and location; nothing is averaged.

| Set | Quantity | Values | Kind and where |
|---|---|---|---|
| `SiO2` (dense SiO2-like: SiO2, and FSG as fluorinated SiO2) | permittivity | 3.9; 3.7 | reviewed, RW15 Table 1 (p. 5); stated, Suzumura et al. p. 484 and Fig. 1 (Structure A) |
| | band gap; CB offset to Si | 9 eV; 3.2 eV | reviewed, RW15 Table 1 |
| | lifetime activation energy at zero field | 1.60 eV | read off Suzumura et al. Fig. 10 (Structure A) |
| | Cu diffusion activation energy | 1.84 eV | secondhand, Chen et al. p. 51 quoting their ref. 19 for SiO2 |
| `SiCOH` (carbon-doped: SiCOH, SiOC) | permittivity | 3.0; 3.0; 3.0 | stated, Chen et al. p. 46 ("dense SiCOH", 0.1 µm lines); stated, Suzumura et al. p. 484 (SiOC, Structure B); fitted, Suzumura et al. Fig. 11 |
| | lifetime activation energy at zero field | 2.38 eV and 1.59 eV | fitted intercept, Chen et al. Fig. 3 (SiCOH), and read off Suzumura et al. Fig. 12 (SiOC, Structure B) |
| | Cu diffusion activation energy | 1.58 eV | stated, Chen et al. p. 51 for dense SiCOH |
| | Schottky barrier | 0.40 eV | stated, Chen et al. Fig. 7 label and p. 51 |
| `SiN` (the nitride cap; the set of #283 gains two entries) | permittivity | 7, 7 (existing); 7.0; 7.1 | stated, Suzumura et al. p. 484 (SiN Cu barrier dielectric); fitted, Suzumura et al. Fig. 4 |
| `SiC(N,O)` (the cap of Structure B) | permittivity | 4.4 to 4.8 | stated, Suzumura et al. p. 484 and Fig. 1 |
| `CapInterface` | permittivity | 4.9 | fitted, Suzumura et al. p. 487 and Fig. 7(b) |

- **Spreads recorded.** Permittivity 3.7 to 3.9 for the dense dielectric, 7.0
  to 7.1 for the nitride cap, 4.4 to 4.8 for SiC(N,O). The zero-field lifetime activation energy
  of the carbon-doped dielectric differs between the two papers: 2.38 eV (Chen
  et al.) against 1.59 eV (Suzumura et al., a line intercept their text does
  not state).
- `MaterialSet::spread` accepts `LifetimeActivationEnergy` or
  `CuDiffusionActivationEnergy`. Chen et al. relate the fitted lifetime energy
  to the diffusion energy and Schottky barrier by `1.58 + 2 × 0.40 = 2.38 eV`.
- **Absent quantities.** No read source gives a band gap or a trap depth for
  SiCOH, SiOC, FSG or SiC(N,O), so none is stored; the nitride cap keeps the
  trap depths of #283. Lloyd et al. (2006) state no permittivity for their
  dense SiCOH, so they are not an entry.
- **Not duplicated.** The constants of the √E law itself stay in
  `kinetics::sqrt_e` (`chen_2006`, `suzumura_2006`); the sets hold material
  properties.

## 2. The cap interface

**Why it is its own layer.** Chen et al. find Cu accumulated only at the
SiCOH/cap interface after stress (Figs. 8 and 9, pp. 49 to 50), derive the
breakdown time from Cu diffusion along that interface (Eqs. (4) to (6c),
p. 51), and report the same field acceleration for SiCOH, FSG and USG, which
they take to mean the dielectric/cap interface is common to all three
(Fig. 15, p. 52). Suzumura et al. find the failure at the interface between
the inter-level dielectric and the Cu barrier dielectric (Fig. 8, p. 487) and
read their fitted `kPF = 4.9`, between 3.7 and 7.0, as that of the interface.

**Representation.** The lateral gap is cut into the bulk of the dielectric
(6 x 3 columns) and the one row along the cap (6 x 1 columns), both four cells
across. They are parallel slabs of one gap, so both see the gap field, set
through `Stack::with_conduction`; the interface carries its own law. The
weakest link `min_i t_BD,i` is then the race between the two paths. Both laws
are the √E law on Chen's constants at 5.0 MV/cm and 150 °C. Test geometry
and `lambda_ref` are `assumed` (1 nm cells; no read source gives a cell size).

**Weakening it moves the breakdown into it.** The interface's own parameter
is its rate at the reference condition, as a multiple `r` of the bulk's. Same
seed at every `r`, 4000 samples:

| `r` | 0.25 | 1 | 2 | 4 | 16 |
|---|---|---|---|---|---|
| breakdowns in the cap interface | 0.0008 | 0.183 | 0.634 | 0.940 | 1.000 |

- Exact per sample: a sample that breaks down in the interface at one `r` does
  so at every larger `r` (0 violations over all pairs). `r` is a power of two,
  so each interface cell's time scales by exactly `1 / r`.
- Equal laws (`r` = 1): the share is at most the column share, 1/4. Joining
  columns into the larger lattice can only shorten the bulk's time. Measured
  0.183, 11 standard errors below it.
- Both directions are beyond noise: 0.0008 to 0.183 and 0.183 to 0.940, each a
  rise of more than 4 standard errors; the four-times weaker interface takes
  more than half of the breakdowns.

**One-cell gap, exact.** With both layers one cell across every cell spans
the gap, so the share is `6 r / (6 r + 18)`: 0.0769, 0.250, 0.400, 0.571 and
0.842 for the five `r`, against 0.0712, 0.2440, 0.3937, 0.5643 and 0.8423
measured (largest `|z|` 1.35).

**With the interface's own fitted permittivity.** Suzumura et al.'s Structure
A (FSG, k about 3.7, with a SiN cap): the interface law takes `g` at the
fitted `kPF = 4.9`, the bulk law `g` at 3.7, both in the Poole–Frenkel form
with the structure's 1.60 eV and equal rates at 3.13 MV/cm and 250 °C. A
smaller `g` flattens the lifetime, so the interface is the weaker path below
the reference field. Its share rises as the field falls through the five
fields of their Fig. 7: 0.183, 0.304, 0.461, 0.670 and 0.863 at 3.13, 2.5,
1.88, 1.25 and 0.63 MV/cm. This uses only the preset values and the law.

## 3. What the sources give for a measured comparison

The criterion needs one distribution with both its absolute 63.2 % time and
its slope, at one stress, temperature and geometry.

| Source | Time to breakdown | Weibull slope | Verdict |
|---|---|---|---|
| Chen et al. Fig. 1 (comb-comb, 150 °C, 4.0 to 5.5 MV/cm, 19 to 86 points per field) | arbitrary units; the axis has no tick labels | 1.08 to 1.74, read from the vector data | slope only |
| Chen et al. Fig. 2 (comb-serpentine, 150 °C), axis "TDDB @ 63.2% (sec)" | labelled in seconds, but the axis has no tick labels, so no value can be read | none | not usable |
| Chen et al. Table 2 (5.0 MV/cm, 125 to 175 °C) | 6.08e5, 2.49e5 and 1.25e5 s, **average** failure times; the test structure is not named | none | absolute mean only |
| Suzumura et al. Figs. 7(a), 7(b), 11 (Structures A and B) | arbitrary units | 1.16 to 1.91, and `m = 1.51` printed | slope only |
| Lloyd et al. 2006 (dense SiCOH, 150 °C) | medians 47 min and 299 h with Cu, 1.8 h without, each at one stress | none: "a lognormal distribution better than either Weibull or Exponential" | not a Weibull dataset |

A full-text search of the fleet paper library for low-k and interconnect
terms finds no other primary source; the papers that could close the gap, as
named in the reference lists of the three read papers, are listed on #289.
The criterion is therefore **reported as not met**. What can be compared is
reported apart below, each with its own stated factor, and none of it is
calibration data.

## 4. The partial comparisons

All three comparisons use 4000 samples, a uniform gap with a `12 x 12`
cross-section, and the √E law on Chen's constants. Sections 4.2 and 4.3 use
four cells across the gap.

**4.1 Weibull slope against the cells across.** At constant stress the
separable law sets the time scale. At the reference condition every candidate
law of section 5 gives the same sample bit for bit. Varying only the number of
cells across the gap at that condition (seed 374001) gives these fits.

| cells across | 1 | 2 | 3 | 4 | 100 |
|---|---|---|---|---|---|
| fitted slope (95 % bounds) | 1.004 (0.980, 1.028) | 1.949 (1.903, 1.996) | 2.930 (2.860, 3.001) | 3.848 (3.757, 3.939) | 17.413 (17.044, 17.784) |

The measured slopes (1.08 to 1.74 for SiCOH, 1.16 to 1.91 for FSG with a SiN
cap) fall between the one- and two-cell fits in this uniform geometry. For
Chen's 0.1 µm spacing, those two geometries would correspond to cell sizes of
100 and 50 nm, respectively. The two-cell fit agrees with the measured SiCOH
slopes to within a factor of about 1.8.

Spacing variation can produce slopes in the same range at a larger cell count.
In the separate four-tile gap calculation, a nominal four-cell gap with a
spacing standard deviation of half a cell gives a slope of 1.670. The measured
slope alone therefore cannot determine a physical cell size.
See [the spacing-spread calculation](../design/m8-gaps.md#3-spacing-distribution).

**4.2 Absolute life: Table 2.** `lambda_ref` is normalised so that the
simulated mean at 150 °C is Table 2's average failure time there
(`lambda_ref` = 9.16e-7 per second); the other two temperatures follow.

| Law: where `g` comes from | 125 °C | 175 °C | stated factor 1.25 |
|---|---|---|---|
| Fig. 3 fit (the preset) | 6.33e5 s against 6.08e5 s, ratio 1.04 | 1.09e5 s against 1.25e5 s, ratio 0.87 | within |
| Fig. 4 voltage acceleration | ratio 2.65 | ratio 0.38 | outside, largest factor 2.7 |
| model coefficient, `2 beta_S` at k = 3.0 | ratio 4.57 | ratio 0.23 | outside, largest factor 4.6 |

The paper gives three routes to `g` and reconciles none; its only absolute
lifetimes select the Fig. 3 fit.

**4.3 Field dependence at 150 °C: Fig. 1.** The measured 63.2 % time moves
3.64 decades from 4.0 to 5.5 MV/cm (the paper's own inset gives 3.69).

| Law | decades | measured over law |
|---|---|---|
| Fig. 3 fit | 3.38 | 1.82 |
| Poole–Frenkel form, same `g` | 3.52 | 1.32 |
| Fig. 4 voltage acceleration | 2.38 | 18 |
| model coefficient | 1.80 | 69 |

Within a stated factor of 2 for the Fig. 3 fit and its Poole–Frenkel form;
an order of magnitude or more outside it for the other two.

## 5. Low-field divergence of the candidate laws

Stress is 5.0 MV/cm at 150 °C. The use field of 0.5 MV/cm is approximately
the lowest Impact Model marker in Lloyd et al. (Fig. 3) and falls outside
the source ranges of the laws compared. Every candidate is anchored at the
stress condition with the same `lambda_ref`, so they agree there by
construction and differ only in how they leave it. The comparison uses the
preset's constants to illustrate the behavior of the candidate laws. The
generic projection of #362 (`stats::projection`)
iterates over the four gate-oxide laws of `comparison::Law`; the two laws of
#372 are not in that enum, so the spread here is computed from the laws'
acceleration factors directly, and the issue supplies the preset inputs only.

| Candidate law | `g` or constants | Acceleration factor, 5.0 to 0.5 MV/cm | decades | `t_63` at 0.5 MV/cm, s (95 % bounds) |
|---|---|---|---|---|
| √E, model coefficient `2 beta_S` at k = 3.0 | Eq. (6c) | 9.5e7 | 7.98 | 2.4e7 (2.4e7, 2.4e7) |
| √E, Fig. 4 voltage acceleration | 5.021 per `V^0.5` at 150 °C | 3.5e10 | 10.54 | 8.8e9 (8.7e9, 8.9e9) |
| √E, Fig. 3 fit (the preset) | 0.26 eV per `V^0.5` | 9.4e14 | 14.97 | 2.4e14 (2.3e14, 2.4e14) |
| √E, Poole–Frenkel form, same `g` | Suzumura et al. Eq. (6) | 9.4e15 | 15.97 | 2.4e15 (2.3e15, 2.4e15) |
| Impact damage, Fig. 3 constants of Lloyd et al. | `gamma = 1.386e-3`, `a = 2.947e9` | 1.8e33 | 33.24 | 4.4e32 (4.4e32, 4.5e32) |

Each time is the `t_63` of the four-cell test gap at the reference
condition (0.2519 s for `lambda_ref` = 1 per second, 95 % bounds 0.2498 and
0.2540; slope 3.848) multiplied by the law's acceleration factor, and the
bounds are those of that fit carried along.

- **The interval.** Over the √E candidates with constants drawn from the
  material: `t_63` at 0.5 MV/cm lies between 9.5e7 and 9.4e15 times its value
  at 5.0 MV/cm, a factor of 9.8e7 (8.0 decades). With the impact-damage form
  on the constants of Lloyd et al.'s illustration, which are not material
  data, the upper end is 1.8e33: a factor of 1.8e25 (25.3 decades).
- **What the interval is.** It is the spread between laws under one anchor,
  as in [`m2-model-comparison.md`](m2-model-comparison.md). The statistical
  interval of the fit is 0.8 % on `t_63` and does not show at this scale. The
  Poole–Frenkel row differs from the fit by exactly `E_ref / E_use = 10`.
- **Run at the use field.** A Monte Carlo run at 0.5 MV/cm is the reference
  sample scaled by the acceleration factor (`t_63` ratio 9.3809e14 against
  9.3809e14, slope 3.848 unchanged) and is flagged outside Chen's Table 1
  range: the extrapolation is reported, not clamped.
- **In seconds.** With `lambda_ref` normalised to Table 2 as in section 4.2,
  `t_63` at 5.0 MV/cm and 150 °C is 2.75e5 s, and at 0.5 MV/cm it runs from
  2.6e13 s to 2.6e21 s over the √E candidates.

## 6. Limits

- **Not met:** a measured comparison of `t_63` and slope from one
  distribution (section 3). Sections 4.2 and 4.3 digitise figures and a
  table of averages; they are comparisons of direction and magnitude within
  a stated factor, not a calibration.
- **The cell size of the low-k dielectric is not sourced.** Section 4.1
  reports the slope against the cells across and does not choose one.
- **The interface layer is a test geometry.** One row of 1 nm cells standing
  for the interface; its rate relative to the bulk is assumed except in the
  fitted-permittivity check, which rests on one paper's reading of one fit.
- **Two parallel slabs, no cross-interface path.** As everywhere in `stack`,
  a path stays inside its layer.
- **In the comparison report since #769, not in `comparison::Law`.** The
  point of section 5 is the inter-conductor table of
  [`m2-model-comparison.md`](m2-model-comparison.md) (section 4), on these
  constants. The two laws of #372 remain outside `comparison::Law` and
  `stats::projection`, which iterate the four gate-oxide laws.
- **Lloyd et al.'s Cu-diffusion extension** (their Eqs. (3) to (8b)), which
  removes the long low-field lifetimes, is not modelled (#372) and is not in
  the interval.
