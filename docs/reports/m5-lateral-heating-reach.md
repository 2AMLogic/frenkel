# M5 report: lateral reach of the heating of one conducting spot

Milestone M5 in [`roadmap.md`](../roadmap.md), issue #349. Test:
`crates/frenkel/tests/m5_lateral_heating_reach.rs` (run with `--nocapture`
to print the numbers below). Inputs are in
[`data-provenance.md`](../data-provenance.md), "M5 lateral-reach inputs".

## 1. Question

How far from a conducting spot does its Joule heating still speed up defect
generation in the surrounding film? This is the lateral-reach clause of the
heating-and-growth study of M5; the growth of the spot itself and the series
element are out of scope.

## 2. Setup

- **Stack.** A film of 8 cells (4 nm) of conductivity 1.1 W/(m K) between
  two electrodes of 4 cells (2 nm) with `kappa_el` = 100 W/(m K). The outer
  face of each electrode is a `Cell::Sink` layer at 300 K. Cells are 0.5 nm.
  The lateral faces are adiabatic.
- **Film conductivity.** HfO2, 1.1 W/(m K), Palumbo, Lombardo and Eizenberg,
  J. Appl. Phys. 115, 224101 (2014), Table I. The table does not say whether
  this is a thin-film value, so the result carries that caveat. The
  electrode conductivity, geometry, spot power and activation energy are
  `assumed`.
- **Source.** `HeatField::point_source` puts the power in one film cell in
  the mid-plane. `HeatField::steady` solves with the default stencil
  settings (tolerance 1e-12). It converged on every grid used, up to
  121 x 121 x 18 cells.
- **Rate enhancement.** `LatticeOnGrid::weights` with a `PowerLaw` of
  activation energy 1.0 eV (assumed), reference 300 K:
  `h = exp[(E_a/k_B)(1/300 K - 1/T)]`.
- **Reach.** The lateral distance along an axis of the mid-plane at which
  `h` falls below 1.1, by linear interpolation of `ln h` between cell
  centres. For 1.0 eV at 300 K that is a rise of about 0.74 K.

## 3. Result: reach as a function of spot power

| Spot power | Reach |
|---|---|
| 0.1 uW | 2.73 nm |
| 1 uW | 5.29 nm |
| 10 uW | 8.06 nm |
| 100 uW | 10.96 nm |

The reach grows by 2.7 to 3 nm per decade of power, not as the unscreened
`P / (4 pi kappa r)` law (which would give a factor 1000 over three decades;
here 4). The two electrodes 2 nm away take the heat, so the far field is
screened. The result is a function of the assumed power. The linear model
has no melting, no temperature-dependent conductivity and no feedback, so
the 100 uW row is a number of the model and not a claim about a device.

## 4. Checks

**Domain size.** Doubling the lateral side from 61 to 121 cells (30 nm to
60 nm) changes the reach by under 0.02 % at every power (for example 8.063
and 8.062 nm at 10 uW). A side of 31 cells already agrees to 0.4 % at 1 uW
but does not contain the reach at 10 uW, which is why 61 is the base size.

**Closed form.** In a uniform medium (65^3 cells, sink shell on all faces)
the difference of the rise at two radii on an axis follows
`P/(4 pi kappa) (1/r1 - 1/r2)` (`field::point_source_rise`). The sink-shell
offset cancels in the difference. The source is spread over one cell, so the
error falls with radius:

| Radii (cells) | Error |
|---|---|
| 3, 6 | 6.9 % |
| 4, 8 | 3.6 % |
| 5, 10 | 2.1 % |
| 6, 12 | 1.4 % |
| 8, 16 | 1.1 % |

The test requires the error to shrink and to be under 3 % from 5 cells on.
The reach values above lie beyond 5 cells for 1 uW and more, but for
0.1 uW the reach (5.5 cells) is close to the near-source region, where the
cell-averaged source overstates the rise by a few per cent.

**Sinks.** At 10 uW the reach is 8.06 nm. With a film half as thick (sinks
twice as close) it is 4.81 nm. With the electrode conductivity ten times
larger it is 7.94 nm, and ten times smaller 9.19 nm. The reach is mostly
set by the distance to the fixed-temperature layer and only weakly by the
electrode conductivity.

## 5. Caveats

- Film conductivity is a bulk-table value, not known to be a thin-film one.
  A lower thin-film value would lengthen the reach at fixed power.
- Spot power, electrode stack, activation energy and the 1.1 threshold are
  assumed. The threshold and activation energy together fix the rise
  (about 0.74 K) at which the reach is read.
- Steady state only. The transient approach (and the damage radius against
  energy) is a separate question.
