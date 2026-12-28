# Validation: the compliance model against the measured post-breakdown leakage of Linder et al. 2001

Status: written for issue #851 (M5 done-when, `docs/roadmap.md`: "final
resistance against compliance current follow the published trends"); the
opt-in coupled spot law of #857 was compared in section 6b. Study:
`frenkel::compliance_validation` (`crates/frenkel/src/compliance_validation.rs`).
Test: `crates/frenkel/tests/m5_linder2001.rs`. Source: the Linder2001 section
of `docs/literature/m5-compliance-trend.md`. Citation marks follow
`CONTRIBUTING.md`. Nothing here changes the growth law, the stop criterion or
the circuit: they are those of every M5 test (`examples/circuit.toml`), run
on the note's device. Sections 2 to 7 use the ohmic spot; section 6b reruns
the case with the one thing #857 adds, a spot whose zero-bias conductance is
its grown conductance. Both comparisons are unfitted, and no fitted case is
given (section 7 says why). Lifetime calibration is out of scope.

## Result in one line

**At the four limits with measured ranges, the simulated median leakage at
`1.2 V` exceeds P90 by `26x`, `81x`, `320x` and `408x`. At `30 mA` the
median of `45.00 A` satisfies the strict lower bound of `1 mA`.** The fifth
entry gives no upper endpoint for assessing overprediction. For the four
two-sided limits, an ohmic spot initialized at the assumed clamp current
and engagement voltage already leaks `0.48 I_lim`, or `2.0x` to `7.8x` P90.
The ensemble has no spread
(`P10 = P90`), whereas the measured ranges span `0.4` to `1.8` decades.
The simulated slope of `1.81` decades per decade compares with `1.52` for
the measured midpoints. The median exceeds those midpoints by `2.3` to
`3.0` decades. **With the opt-in coupled contact of #857 at every limit the
median is `1.4x` to `3.5x` higher again, `36x` to `1423x` P90** (section
6b): the discrepancy does not shrink, and the section says why.

## 1. Source and conditions

B. P. Linder, D. J. Frank, J. H. Stathis and S. A. Cohen, "Transistor-limited
constant voltage stress of gate dielectrics", Symp. VLSI Technology, Dig.
Tech. Papers 2001, 93–94, doi:10.1109/VLSIT.2001.934965, **[read]** in #683
(pp. 93–94, Figs. 1–6 and the Fig. 6 table). Conditions as the note records
them:

| Item | Value | Where |
|---|---|---|
| Device | `17 Å` (`1.7 nm`) NFET, `W = 1.25 µm`, `L` unstated, source and drain grounded | note, Linder2001 |
| Stress | half-inverter: the NFET gate driven through a thicker-oxide PFET whose source is at `3.4 V`; PFET gate `0` or `2.4 V` | note |
| Effective limit | the PFET drive current at `V_D = 2.5 V`: `10 µA`, `65 µA`, `130 µA`, `0.95 mA`, `30 mA` (small, small, medium, medium, large PFET) | Fig. 6 table, p. 94 |
| Gate after breakdown | drops by `0.8` to `1 V` (average `0.9 V`) to near `2.5 V` | Fig. 5 |
| Read | NFET gate leakage `I_BD` at `1.2 V`, `10 %–90 %` of the devices | Fig. 6 table, p. 94 |
| Measured `I_BD` | `16–940 nA`, `450 nA–9 µA`, `950 nA–8 µA`, `84–230 µA`, `> 1 mA` | Fig. 6 table, p. 94 |
| Remark on the last row | the plotted large-PFET curve is near `3–5 mA` at `2.5 V` against the tabulated `30 mA` | Fig. 6 |
| Unstated | channel length, temperature, stress duration, node capacitance, PFET widths, sample counts | — |

Every number used from the note has a row in `docs/data-provenance.md`
("Linder et al. 2001" rows). The `30 mA` limit is used as tabulated;
the remark is flagged where it matters (section 4). The last entry is a
strict lower bound and is compared one-sided.

## 2. How the model represents the limiter and the read-out

- **Limiter.** The Fig. 6 effective limit is the PFET drive current at a
  drain potential of `2.5 V`. With the source at `3.4 V`, the source-to-drain
  drop at that point is `0.9 V`. This single operating point does not
  establish saturation over the trajectory for either gate bias. The model
  assumes an ideal clamp at the tabulated current as the spot grows.
  `Drive::Current` in `compliance::StackCircuit` solves for the voltage that
  carries `I_lim`, up to `3.4 V`. For an ohmic spot that voltage is
  `I_lim / G_BD`. A linear series resistor sized to pass `I_lim` at the
  same operating point would pass about `3.8 I_lim` into a short circuit.
- **Ohmic engagement.** The run starts at `G_BD0 = I_lim / V_engage`,
  which gives `2.5 V` on the baseline ohmic branch. The earlier transient
  and the PFET operating region during it are outside the simulation.
  In the cut-off sweep the initial conductance stays fixed.
  On the QPC branch the contact determines the voltage needed to carry
  `I_lim`. Section 6 gives the first simulated voltage at each limit and
  identifies the unreachable target.
- **Growth and stop** as in every M5 test: `d ln G_BD / dt = alpha(T_spot,
  V_spot)` with `alpha = (q V_spot / k_B T_spot) f1 D(T_spot) / t_ox^2` and
  `D = D0 exp(-E_a / k_B T)` (Palumbo, Lombardo and Eizenberg 2014,
  doi:10.1063/1.4882116, Eq. (3), [read]); `T_spot = T0 + f2 V_spot I_BD R_th`
  with `R_th = 1 / (2 pi kappa t_ox)`, the paper's Eq. (6) spherical film
  path, at `kappa` of its Table I for SiO2 (`1.4 W/(m K)`), which gives
  `R_th = 6.69e7 K/W` at `1.7 nm`; and the stop at the first sample with
  `alpha t_obs < eps` (`compliance::final_spot`).
- **Read-out at the bias of the table.** Each final spot is re-solved by M4's
  circuit at a terminal `1.2 V` with no series element
  (`compliance::read_out`), and the leakage is the spot current of that
  point on whichever branch M4 selects for the final conductance. With the
  baseline cut-off (`1e-4 G0`) every spot is ohmic, so the leakage equals
  `1.2 V / R_spot,final`; with the cut-off at `1 G0` the lowest limit is
  read on the QPC branch, where it does not (section 6). The read current is
  the spot's alone: the intact film carries no current in this model, so the
  simulated leakage excludes the tunnelling background that the measured
  gate current includes. That makes the comparison conservative: a background
  subtracted from the measurement would lower the measured spot current
  further.
- **Ohmic read-current floor.** With an ohmic read, the initial conductance
  gives `I_floor = 1.2 V x I_lim / V_engage`, or `0.48 I_lim` at baseline.
  The floor applies to this initialization of the ohmic model. A stop at
  sample zero reaches it within rounding, and growth raises the ohmic read
  current. On the QPC branch the contact sets the read current.

## 3. Inputs absent from the note

All `assumed` unless marked; row "M5 Linder 2001 comparison inputs (#851)"
of `docs/data-provenance.md`.

| Input | Baseline | Rationale | Varied to (section 6) |
|---|---|---|---|
| Ambient `T0` | `300 K` | unstated; room-temperature CVS as Palumbo's Table I; the stop temperature is set by the heating, not the ambient | `413 K` (`140 °C`) |
| Film `kappa` (sets `R_th`) | `1.4 W/(m K)`, `R_th = 6.69e7 K/W` | Palumbo Table I, SiO2 row (cited; a bulk value, not known to be thin-film) | `x10`, `/10` |
| `f2` | `0.5` | Palumbo's fit value (`0.5` or `0.25`) for its stacks | `0.25`, `1` |
| `E_a` | `0.5 eV` | the middle of Palumbo's `0.3` to `0.7 eV` | `0.3`, `0.7 eV` |
| `D(1000 K)` | `1e-17 m^2/s` | Palumbo's order of magnitude (`1e-13 cm^2/s`) | `x10`, `/10` |
| `f1` | `1` | Palumbo's value | `0.5`, `2` |
| `V_engage` | `2.5 V` | the note's drain voltage after breakdown | `2.4`, `2.6 V` |
| `t_obs`, `eps` | `1 s`, `5e-2` | the `[circuit]` example's; the stop reads `eps / t_obs` only | `t_obs` `0.1`, `10 s`; `eps` `0.5`, `0.005` independently |
| Branch cut-off `g_c` | `1e-4 G0` | the example's; keeps every spot ohmic | `1 G0` |
| Step `dt` | `5e-4 s` | the example's; the run is stepped in five stages from `dt / 25` to `50 dt` so that the hot engagement transient is resolved | `1e-3 s` |
| Contact (`N`, `phi_rel`, `alpha`) | `1`, `0.1 eV`, `20` per eV | the example's; enters only on the QPC branch | fixed in the cut-off sweep; changing any one contact parameter gives zero change at all five ohmic baseline limits |
| Film (`eps_r`, barrier, mass) | `3.9`, `3 eV`, `0.5 m0` | the example's; no conduction mechanism, so no current and no effect | — |
| Regime and validity limits | `I_fail` `1 mA` (the table's own hard boundary), `hard_fraction` `0.1`, `T_warn` `1500 K`, `I_runaway` `1 mA` | labels and flags only; no effect on the leakage | — |
| Lattice | `16 x 16` columns of `2` cells of `0.85 nm`, Face rule | two cells are the oxide; the patch supplies percolation paths and nothing else | — |
| Run | `100 s`, seed `851`, `8` members per limit | outlasts every stop (the longest baseline stop is at `6.3 s`); the ensemble size is the CLI example's | exposure shortened to `4 s` |

How the setup handles the four unstated conditions:

- **Channel length.** Not needed by this model: the spot's current does not
  scale with area and the intact film carries no current, so neither the
  `1.25 µm` width nor the length enters. A model that adds the intact oxide's
  tunnelling current would need the length and a sourced SiO2 direct-
  tunnelling law (M4 #360).
- **Temperature.** Ambient `300 K`; varied to `413 K`. The temperature that
  matters is the spot's, `300 K` plus the Joule heating of the limiter's
  current through `R_th`.
- **Stress duration.** The baseline exposure is `100 s`. The duration
  variant ends the same stress trajectory at `4 s`, with `t_obs = 1 s`
  and `eps = 0.05` in both runs. A member that has yet to satisfy the
  stop criterion at the exposure endpoint is unfinished and contributes
  no final leakage. If exposure ends before `t_obs`, the regime is
  unclassified. Any stop already observed still contributes its leakage
  and final resistance. Section 6 gives the result at each limit.
- **Node capacitance.** Not represented. The compliance model is
  quasi-static: the limiter's current drives the growth and there is no
  discharge transient. The stored-energy path (`compliance::discharge`,
  #371; direction only in Tomita 1999 and Satake 2000) is not exercised.

## 4. Results

Each block between marker comments is generated by
`cargo run --release --example m5_linder2001`, and
`crates/frenkel/tests/m5_linder2001.rs` fails if a block differs from the
library's output by one byte. The seed is fixed and the blocks are the same
on any thread count.

<!-- m5-linder-limits:begin generated by `cargo run --release --example m5_linder2001`; do not edit by hand -->
| Limit | PFET | Measured `I_BD` at 1.2 V, P10 to P90 | stopped / unfinished / failed | P10 | median | P90 | Verdict on the median | `t_stop` | `T_spot` at the stop | flagged at the stop / anywhere |
|---|---|---|---|---|---|---|---|---|---|---|
| 10.00 µA | small, 2.4 V | 16.00 nA to 940.00 nA | 8 (0) / 0 / 0 of 8 | 24.67 µA | 24.67 µA | 24.67 µA | above, 26.2x P90 | 3.85 s | 463 K | 0 / 0 of 8 |
| 65.00 µA | small, 0 V | 450.00 nA to 9.00 µA | 8 (0) / 0 / 0 of 8 | 727.71 µA | 727.71 µA | 727.71 µA | above, 80.9x P90 | 3.78 s | 533 K | 0 / 8 of 8 |
| 130.00 µA | medium, 2.4 V | 950.00 nA to 8.00 µA | 8 (0) / 0 / 0 of 8 | 2.56 mA | 2.56 mA | 2.56 mA | above, 320x P90 | 3.80 s | 565 K | 0 / 8 of 8 |
| 950.00 µA | medium, 0 V | 84.00 µA to 230.00 µA | 8 (0) / 0 / 0 of 8 | 93.80 mA | 93.80 mA | 93.80 mA | above, 408x P90 | 4.08 s | 686 K | 0 / 8 of 8 |
| 30.00 mA | large, 0 V | > 1.00 mA | 8 (0) / 0 / 0 of 8 | 45.00 A | 45.00 A | 45.00 A | exceeds the bound, 45002x | 6.32 s | 1102 K | 8 / 8 of 8 |

Spread at every limit (P90 / P10): 10.00 µA: no spread (1.00), 65.00 µA: no spread (1.00), 130.00 µA: no spread (1.00), 950.00 µA: no spread (1.00), 30.00 mA: no spread (1.00).
<!-- m5-linder-limits:end -->

- **Which runs contribute.** The quantiles are over the stopped members
  only. At every limit all `8` runs stop inside the run, none stops at the
  first sample (the spot grows past the engagement by a factor `5` to
  `3e3`), none is unfinished and none fails, so each statistic is over `8`
  runs.
- **Spread: unavailable as a distribution.** `P10 = P90` at every limit.
  The members differ only in the breakdown path of their percolation sample,
  the spot's current does not depend on the path and the intact film carries
  no current, so all `8` trajectories of a limit are identical
  (`a_single_member_is_the_ensemble_median`). The measured `P90 / P10` is
  `59`, `20`, `8.4`, `2.7`. The measured spread is not reproduced, and the
  percentile endpoints are the median: spread and location cannot be
  assessed separately here.
- **Flags.** At the four larger limits every run passes the `1500 K` warning
  during the first instants after engagement, when the lumped heating puts
  the spot at `5.7e3`, `1.1e4`, `7.9e4` and `2.5e6 K` (`T0 + f2 R_th x 2.5 V
  x I_lim`): the law is used outside its range there, and the engagement
  voltage sweep in section 6 quantifies the effect on the final state. The stop
  itself is below the flag at the first four limits (`463` to `686 K`); at
  `30 mA` it is flagged by the current (`30 mA` against the `1 mA` runaway
  level) and sits at `1102 K`.
- **The `30 mA` remark.** The table's `30 mA` is used. If the limit were the
  plotted `3–5 mA`, the slope of section 6 would put the median `26x` to
  `63x` lower, at `0.7` to `1.8 A`: still far above the bound. The verdict
  does not depend on the choice.

## 5. Comparison with the measured entries

For the four ranges the factor is the simulated median divided by P90.
At `30 mA` the ratio is the median divided by `1 mA`. Equality would fail
the strict inequality. The observed ratio of `45002` establishes that the
median satisfies the bound.

| Limit | Measured P10 to P90 | Simulated median | Verdict | Engagement floor `0.48 I_lim` | Floor divided by P90 or lower bound |
|---|---|---|---|---|---|
| `10 µA` | `16–940 nA` | `24.67 µA` | above, `26.2x` P90 | `4.80 µA` | `5.1x` |
| `65 µA` | `450 nA–9 µA` | `727.71 µA` | above, `80.9x` P90 | `31.2 µA` | `3.5x` |
| `130 µA` | `950 nA–8 µA` | `2.56 mA` | above, `320x` P90 | `62.4 µA` | `7.8x` |
| `0.95 mA` | `84–230 µA` | `93.80 mA` | above, `408x` P90 | `456 µA` | `2.0x` |
| `30 mA` | `> 1 mA` | `45.00 A` | exceeds the bound, `4.5e4x` | `14.4 mA` | `14x` above the bound |

The last two columns use the model’s assumed ohmic engagement conductance.
At the four two-sided limits the measured P10 to P90 ranges, as fractions
of the limit, are `0.0016` to `0.094`, `0.007` to `0.14`, `0.007` to
`0.06` and `0.09` to `0.24`. At `30 mA` the only constraint is a fraction
greater than `1/30`. Even if the ohmic spot carried the limit at the full
`3.4 V` stress voltage, its read current would be at least `1.2 / 3.4`
of the limit, above all four P90 values.

## 6. Slope against the limit, and sensitivity

**Slope.** Axes: `log10` of the limit in A against `log10` of the median
leakage at `1.2 V` in A. Method: unweighted least squares
(`frenkel::numerics::linear::line_fit`). Included points: every limit with a
stopped run, which is all five; the four two-sided limits alone, to match the
measured series; and the measured stand-in, the geometric midpoint of each
two-sided range (the note gives no median), over the same four limits. The
`30 mA` entry has a bound, not a range, so it is not in the measured series.

<!-- m5-linder-slope:begin generated by `cargo run --release --example m5_linder2001`; do not edit by hand -->
| Series | Points | Slope, decades of `I_BD` per decade of limit | Line at a 100 µA limit |
|---|---|---|---|
| simulated medians, five limits | 5 | 1.80 | 1.58 mA |
| simulated medians, the four two-sided limits | 4 | 1.81 | 1.59 mA |
| measured midpoints, the four two-sided limits | 4 | 1.52 | 3.39 µA |

Offset, simulated median minus measured midpoint, at the four two-sided limits: 10.00 µA: +2.30, 65.00 µA: +2.56, 130.00 µA: +2.97, 950.00 µA: +2.83.
<!-- m5-linder-slope:end -->

The simulated and midpoint slopes agree within `0.3` decades per decade;
the offset is `2.3` to `3.0` decades at every two-sided limit. A steeper-
than-unity slope is the heating feedback: a larger limit heats the spot more,
so it grows further before the rate falls below the criterion.

**Sensitivity.** Each of the 20 variants changes one input with the others at
the baseline, and the five limits are run again (one member each, which the
degenerate ensemble makes exact). Each cell is the median leakage, its ratio
to the baseline median, and the verdict.

<!-- m5-linder-sensitivity:begin generated by `cargo run --release --example m5_linder2001`; do not edit by hand -->
| Variant | 10 µA | 65 µA | 130 µA | 0.95 mA | 30 mA |
|---|---|---|---|---|---|
| T0 = 413 K | 50.19 µA; 2.03x of baseline; above 53.4x | 1.16 mA; 1.59x of baseline; above 129x | 3.82 mA; 1.49x of baseline; above 477x | 121.63 mA; 1.30x of baseline; above 529x | 50.24 A; 1.12x of baseline; exceeds the bound 50238x |
| kappa x10 | 4.80 µA; 0.19x of baseline; above 5.11x | 113.59 µA; 0.16x of baseline; above 12.6x | 395.93 µA; 0.15x of baseline; above 49.5x | 14.48 mA; 0.15x of baseline; above 63.0x | 7.46 A; 0.17x of baseline; exceeds the bound 7462x |
| kappa /10 | 158.89 µA; 6.44x of baseline; above 169x | 4.72 mA; 6.49x of baseline; above 525x | 16.53 mA; 6.47x of baseline; above 2066x | 587.78 mA; 6.27x of baseline; above 2556x | 230.03 A; 5.11x of baseline; exceeds the bound 230028x |
| f2 = 0.25 | 14.18 µA; 0.57x of baseline; above 15.1x | 414.80 µA; 0.57x of baseline; above 46.1x | 1.46 mA; 0.57x of baseline; above 182x | 53.53 mA; 0.57x of baseline; above 233x | 26.48 A; 0.59x of baseline; exceeds the bound 26479x |
| f2 = 1 | 43.10 µA; 1.75x of baseline; above 45.8x | 1.28 mA; 1.76x of baseline; above 142x | 4.49 mA; 1.76x of baseline; above 561x | 163.92 mA; 1.75x of baseline; above 713x | 75.45 A; 1.68x of baseline; exceeds the bound 75446x |
| E_a = 0.3 eV | 61.79 µA; 2.50x of baseline; above 65.7x | 1.35 mA; 1.85x of baseline; above 150x | 4.34 mA; 1.70x of baseline; above 542x | 128.63 mA; 1.37x of baseline; above 559x | 41.29 A; 0.92x of baseline; exceeds the bound 41295x |
| E_a = 0.7 eV | 16.84 µA; 0.68x of baseline; above 17.9x | 550.00 µA; 0.76x of baseline; above 61.1x | 2.00 mA; 0.78x of baseline; above 250x | 80.61 mA; 0.86x of baseline; above 350x | 46.74 A; 1.04x of baseline; exceeds the bound 46737x |
| D(1000 K) x10 | 40.10 µA; 1.63x of baseline; above 42.7x | 1.14 mA; 1.56x of baseline; above 126x | 3.96 mA; 1.55x of baseline; above 495x | 144.79 mA; 1.54x of baseline; above 630x | 74.61 A; 1.66x of baseline; exceeds the bound 74607x |
| D(1000 K) /10 | 15.89 µA; 0.64x of baseline; above 16.9x | 472.23 µA; 0.65x of baseline; above 52.5x | 1.65 mA; 0.65x of baseline; above 207x | 58.77 mA; 0.63x of baseline; above 256x | 23.00 A; 0.51x of baseline; exceeds the bound 23002x |
| f1 = 0.5 | 21.55 µA; 0.87x of baseline; above 22.9x | 639.20 µA; 0.88x of baseline; above 71.0x | 2.25 mA; 0.88x of baseline; above 281x | 81.95 mA; 0.87x of baseline; above 356x | 37.72 A; 0.84x of baseline; exceeds the bound 37723x |
| f1 = 2 | 28.35 µA; 1.15x of baseline; above 30.2x | 829.59 µA; 1.14x of baseline; above 92.2x | 2.91 mA; 1.14x of baseline; above 364x | 107.05 mA; 1.14x of baseline; above 465x | 52.96 A; 1.18x of baseline; exceeds the bound 52955x |
| V_engage = 2.4 V | 24.67 µA; 1.00x of baseline; above 26.2x | 727.71 µA; 1.00x of baseline; above 80.9x | 2.56 mA; 1.00x of baseline; above 320x | 93.80 mA; 1.00x of baseline; above 408x | 45.00 A; 1.00x of baseline; exceeds the bound 44998x |
| V_engage = 2.6 V | 24.67 µA; 1.00x of baseline; above 26.2x | 727.71 µA; 1.00x of baseline; above 80.9x | 2.56 mA; 1.00x of baseline; above 320x | 93.82 mA; 1.00x of baseline; above 408x | 45.00 A; 1.00x of baseline; exceeds the bound 44996x |
| t_obs = 0.1 s | 15.89 µA; 0.64x of baseline; above 16.9x | 472.23 µA; 0.65x of baseline; above 52.5x | 1.65 mA; 0.65x of baseline; above 207x | 58.77 mA; 0.63x of baseline; above 256x | 23.00 A; 0.51x of baseline; exceeds the bound 23002x |
| t_obs = 10 s | 40.10 µA; 1.63x of baseline; above 42.7x | 1.14 mA; 1.56x of baseline; above 126x | 3.96 mA; 1.55x of baseline; above 495x | 144.77 mA; 1.54x of baseline; above 629x | 74.61 A; 1.66x of baseline; exceeds the bound 74607x |
| eps = 0.5 | 15.89 µA; 0.64x of baseline; above 16.9x | 472.23 µA; 0.65x of baseline; above 52.5x | 1.65 mA; 0.65x of baseline; above 207x | 58.77 mA; 0.63x of baseline; above 256x | 23.00 A; 0.51x of baseline; exceeds the bound 23002x |
| eps = 0.005 | 40.10 µA; 1.63x of baseline; above 42.7x | 1.14 mA; 1.56x of baseline; above 126x | 3.96 mA; 1.55x of baseline; above 495x | 144.77 mA; 1.54x of baseline; above 629x | 74.61 A; 1.66x of baseline; exceeds the bound 74607x |
| stress duration = 4 s | 24.67 µA; 1.00x of baseline; above 26.2x | 727.71 µA; 1.00x of baseline; above 80.9x | 2.56 mA; 1.00x of baseline; above 320x | unavailable; 1 unfinished of 1 | unavailable; 1 unfinished of 1 |
| g_c = 1 G0 | 38.74 µA; 1.57x of baseline; above 41.2x | 727.73 µA; 1.00x of baseline; above 80.9x | failed: target current not reached | 93.80 mA; 1.00x of baseline; above 408x | 45.00 A; 1.00x of baseline; exceeds the bound 45002x |
| dt = 1e-3 s | 24.68 µA; 1.00x of baseline; above 26.3x | 727.89 µA; 1.00x of baseline; above 80.9x | 2.56 mA; 1.00x of baseline; above 320x | 93.80 mA; 1.00x of baseline; above 408x | 45.00 A; 1.00x of baseline; exceeds the bound 45002x |

Initial spot voltages for `g_c = 1 G0` at fixed `G_BD0 = I_lim / V_engage` (first sample): 10.00 µA: 0.45042 V, 65.00 µA: 1.87783 V, 130.00 µA: unavailable, 950.00 µA: 2.50000 V, 30.00 mA: 2.50000 V.
<!-- m5-linder-sensitivity:end -->

- **Four measured ranges.** Every available median exceeds P90, by at least
  `5.1x` (`kappa x10`, `10 µA`, a stop at sample zero). At `30 mA`
  every available median satisfies the lower bound. The cut-off sweep has
  one failed run at `130 µA`.
- **Stress duration.** At `4 s` the `10`, `65` and `130 µA` runs have
  reached the same stops as at `100 s`. The `0.95` and `30 mA` runs are
  unfinished, so their stopped-spot leakage is unavailable.
- **What moves the leakage most:** the film conductivity (`x10` lowers it
  `5x` to `7x`, `/10` raises it `5x` to `6x`), then the ambient temperature
  and the heat fraction; `E_a`, the rate scale and `f1` move it by up to
  `2.5x`. All of them act through the heating and the rate, that is on how
  far the spot grows before it stops; none moves the floor.
- **Stop criterion.** At fixed `t_obs = 1 s`, `eps = 0.5` gives the same
  five medians as `t_obs = 0.1 s` at baseline `eps`. Likewise `eps = 0.005`
  matches `t_obs = 10 s`. Each pair has the same `eps / t_obs` and crosses
  at the same sample. Changing the rate scale changes the trajectory.
  The two diffusivity variants agree with their corresponding window
  variants within the tested relative tolerance of `2e-4` at all five
  limits. At `0.95 mA`, `D(1000 K) x10` gives `0.14479121 A` and
  `t_obs = 10 s` gives `0.14477312 A`, a relative difference of `1.25e-4`.
- **Small changes.** Both engagement voltage variants round to `1.00x`
  baseline at all five limits. At `0.95 mA` the `2.6 V` run gives
  `93.82 mA` against `93.80 mA` at baseline. Doubling the step changes
  the median by about `0.03 %` at `10 µA`.
- **The branch.** At `1 G0` the `10 µA` spot starts and ends on the QPC
  branch and leaks the contact's current (`38.74 µA`) at the read.
  At `65 µA` the spot starts on the QPC branch and crosses to ohmic.
  The contact cannot carry `130 µA` within `3.4 V` (`TargetUnreachable`),
  so that run has no starting voltage or leakage statistic. The two largest
  limits remain ohmic throughout and reproduce the baseline.

### 6b. The coupled spot law (#857)

The one item of section 7 that is a model choice is the spot law. #857 adds
an opt-in one, derived and discussed in
[`design/m5-coupled-spot.md`](../design/m5-coupled-spot.md): below the branch
cut-off the spot keeps the contact's barrier (`phi_rel`, `alpha`) and takes
the mode count that makes its zero-bias conductance the grown conductance,
`N = G_BD / (G0 sigma(x))`, so that `I = G_BD V F` with a shape factor `F`
of the barrier and the bias alone. Everything else is the baseline: the
`[circuit]` example's contact (`0.1 eV`, `20` per eV), the engagement
conductance `I_lim / V_engage`, the growth law, the stop, the device, the
limits, the `1.2 V` read, seed `851` and `8` members. Nothing is fitted to
the measured leakage.

Two branch-selection settings are run, because the baseline cut-off
(`1e-4 G0`) keeps every spot of this case ohmic from its first sample:

- **Every limit on the coupled branch.** The cut-off is raised to `1e10 G0`,
  above every conductance the case reaches (the ohmic baseline stops at
  `4.8e5 G0` at `30 mA`), so that the coupled contact carries every limit
  from the first sample to the read.
- **The sweep's cut-off, `1 G0`**, where the fixed contact was exercised in
  section 6. The three lowest limits start below it (the `10 µA` engagement
  conductance is `0.05 G0`); the two largest start ohmic.

The block is generated with the others and checked byte for byte. Each
cell is the median over `8` stopped runs, the coupled median's ratio to the
ohmic median of section 4, and its verdict against the measured entry. The
branch cell is the median member's spot at the first stress sample, at the
stop and at the read.

<!-- m5-linder-coupled:begin generated by `cargo run --release --example m5_linder2001`; do not edit by hand -->
**every limit on the coupled branch** (coupled contact, `g_c` = 1e10 G0).

| Limit | Measured `I_BD` at 1.2 V, P10 to P90 | Ohmic median | Coupled median | Coupled / ohmic | Verdict on the coupled median | Spot branch: first sample, stop, read | `t_stop` | `T_spot` at the stop | stopped / unfinished / failed |
|---|---|---|---|---|---|---|---|---|---|
| 10.00 µA | 16.00 nA to 940.00 nA | 24.67 µA | 34.26 µA | 1.39x | above, 36.4x P90 | QPC / QPC / QPC | 5.35 s | 463 K | 8 / 0 / 0 |
| 65.00 µA | 450.00 nA to 9.00 µA | 727.71 µA | 2.26 mA | 3.10x | above, 251x P90 | QPC / QPC / QPC | 4.93 s | 533 K | 8 / 0 / 0 |
| 130.00 µA | 950.00 nA to 8.00 µA | 2.56 mA | 8.58 mA | 3.36x | above, 1073x P90 | QPC / QPC / QPC | 4.27 s | 565 K | 8 / 0 / 0 |
| 950.00 µA | 84.00 µA to 230.00 µA | 93.80 mA | 327.37 mA | 3.49x | above, 1423x P90 | QPC / QPC / QPC | 4.11 s | 686 K | 8 / 0 / 0 |
| 30.00 mA | > 1.00 mA | 45.00 A | 157.28 A | 3.49x | exceeds the bound, 157282x | QPC / QPC / QPC | 6.32 s | 1103 K | 8 / 0 / 0 |

Initial spot voltages at fixed `G_BD0 = I_lim / V_engage` (first sample) in this run: 10.00 µA: 0.79576 V, 65.00 µA: 0.79576 V, 130.00 µA: 0.79576 V, 950.00 µA: 0.79576 V, 30.00 mA: 0.79576 V.

**the sweep's cut-off, with crossings** (coupled contact, `g_c` = 1 G0).

| Limit | Measured `I_BD` at 1.2 V, P10 to P90 | Ohmic median | Coupled median | Coupled / ohmic | Verdict on the coupled median | Spot branch: first sample, stop, read | `t_stop` | `T_spot` at the stop | stopped / unfinished / failed |
|---|---|---|---|---|---|---|---|---|---|
| 10.00 µA | 16.00 nA to 940.00 nA | 24.67 µA | 34.26 µA | 1.39x | above, 36.4x P90 | QPC / QPC / QPC | 5.35 s | 463 K | 8 / 0 / 0 |
| 65.00 µA | 450.00 nA to 9.00 µA | 727.71 µA | 727.77 µA | 1.00x | above, 80.9x P90 | QPC / ohmic / ohmic (crossed) | 3.79 s | 533 K | 8 / 0 / 0 |
| 130.00 µA | 950.00 nA to 8.00 µA | 2.56 mA | 2.56 mA | 1.00x | above, 320x P90 | QPC / ohmic / ohmic (crossed) | 3.80 s | 565 K | 8 / 0 / 0 |
| 950.00 µA | 84.00 µA to 230.00 µA | 93.80 mA | 93.80 mA | 1.00x | above, 408x P90 | ohmic / ohmic / ohmic | 4.08 s | 686 K | 8 / 0 / 0 |
| 30.00 mA | > 1.00 mA | 45.00 A | 45.00 A | 1.00x | exceeds the bound, 45002x | ohmic / ohmic / ohmic | 6.32 s | 1102 K | 8 / 0 / 0 |

Initial spot voltages at fixed `G_BD0 = I_lim / V_engage` (first sample) in this run: 10.00 µA: 0.79576 V, 65.00 µA: 0.79576 V, 130.00 µA: 0.79576 V, 950.00 µA: 2.50000 V, 30.00 mA: 2.50000 V.
<!-- m5-linder-coupled:end -->

- **Configuration.** `Inputs::COUPLED` and `Inputs::COUPLED_1_G0` of
  `frenkel::compliance_validation` differ from `Inputs::BASELINE` in `law`
  and `g_c` only (checked). The contact's own mode count is not read. The
  cut-offs are `assumed`, as every cut-off is.
- **Which limits exercise the coupled branch.** At `1e10 G0`: all five, at
  the first sample, at the stop and at the read, with no crossing. At
  `1 G0`: the `10 µA` spot stays on the coupled branch (`0.11 G0` at the
  stop, under one mode); the `65 µA` and `130 µA` spots start on it, cross
  the cut-off as they grow and stop on the ohmic branch at `7.8 G0` and
  `27 G0`, where they are read; the `0.95 mA` and `30 mA` spots are ohmic
  throughout and reproduce the baseline bit for bit.
- **The crossings.** After a crossing the run is the ohmic run: the growth
  rate depends on the state (`V_spot = I_lim / G_BD`, `T_spot`), not on the
  path to it, so the crossed spots stop where the ohmic spots stop, `727.77
  µA` against `727.71 µA` at `65 µA` and the same `2.56 mA` at `130 µA`
  (within `2e-4`; the sampled crossing of the stop threshold falls
  differently). No run fails: the coupled contact cannot run out of modes,
  so the fixed contact's `TargetUnreachable` at `130 µA` (section 6) has no
  counterpart here.
- **Engagement.** At the fixed `G_BD0 = I_lim / V_engage` the coupled spot
  sits at `0.796 V`, not `2.5 V`, at every limit: the example's contact
  carries `3.1x` the ohmic current at that conductance and bias. The
  engagement transient is therefore cooler than at baseline, and the spot
  stops `0.03 s` to `1.5 s` later at the four lower limits (the same
  `6.32 s` at `30 mA`).
- **Why the median rises.** The stop is where `alpha t_obs < eps`, a
  condition on `V_spot` and `T_spot` alone, and under the clamp `T_spot =
  T0 + f2 R_th V_spot I_lim`; so the coupled spots stop at the same
  `V_spot` and `T_spot` as the ohmic spots (`0.49 V`, `463 K` at `10 µA`;
  `0.8 mV`, `1103 K` at `30 mA`) and at a conductance lower by the shape
  factor at the stop, `F = 2.5`, `1.13`, `1.04`, `1.002`, `1.000`. At the
  read bias the shape factor is `F = 3.50`. The read current is
  `G_BD,stop x 1.2 V x F(1.2 V)`, and its ratio to the ohmic read is
  `F(1.2 V) / F(V_stop)`: `1.39x`, `3.10x`, `3.36x`, `3.49x`, `3.49x`. The
  spot is nearly ohmic where the clamp leaves it and supra-ohmic where it is
  read.
- **The coupled floor.** A coupled spot that did not grow at all would read
  `G_BD0 x 1.2 V x F(1.2 V) = 1.68 I_lim` at `1.2 V`, against the ohmic
  floor of `0.48 I_lim`: `3.5x` higher, and `7x` to `27x` above the four
  measured P90 values. With this contact the coupled law raises the floor
  the ohmic model already could not clear.
- **What the measured rows ask of a spot.** The `10 µA` devices read
  `16` to `940 nA` at `1.2 V` after carrying `10 µA` at a gate voltage that
  the note's Fig. 5 puts near `2.5 V`. Taking `2.5 V`, the conductance of
  the P90 device at the read is `5x` below its conductance in stress
  (`10 µA / 2.5 V` against `940 nA / 1.2 V`) and the P10 device's `300x`
  below. A higher stress voltage at the same current means a lower
  conductance in stress and would ask for less: at `3.4 V` the P90 ratio
  falls from `5.1x` to `3.75x`.
- **A deeper barrier cannot supply it under this initialization.** Growth
  leaves the zero-bias conductance at `G_stop >= I_lim / 2.5 V`. For any
  barrier top at or above the Fermi level (`x <= 0`), `F >= 1` on the
  coupled branch, and the ohmic branch has `F = 1`, so `I_read >= 1.2 V x
  G_stop >= 0.48 I_lim`. At the four two-sided limits that is `4.8`,
  `31.2`, `62.4` and `456 µA`, above the measured P90 values of `0.94`,
  `9`, `8` and `230 µA`. No such barrier reproduces any of the four ranges.
  The example's, `x = −2`, is mildly nonlinear: its current at `2.5 V` is
  `2.3x` that at `1.2 V` (`2.08` for an ohmic spot), a conductance ratio of
  about `1.10`.

## 7. What this establishes, and what it does not

- **Established, for one device and one stress condition.** The M5 model, as
  configured in every M5 test, predicts a `1.2 V` leakage `26x` to `408x`
  above the measured range at the four two-sided limits of the Linder 2001
  table. At the fifth the median satisfies the lower bound. The model has
  the right direction (a lower limit leaves a higher resistance) and a slope
  within `0.3` decades per decade of the midpoint fit. The direction check
  in `crates/frenkel/tests/m5_published_trends.rs` holds for this case.
- **What sets the simulated floor.** Initializing an ohmic spot to carry
  `I_lim` at `2.5 V` fixes its initial read current at `0.48 I_lim`.
  Even choosing the full `3.4 V` as the engagement voltage would give
  `0.35 I_lim`, still above all four measured P90 values. Tuning the growth
  parameters cannot lower that initial current. The discrepancy alone
  cannot distinguish the ideal-clamp and engagement assumptions from the
  spot’s ohmic read law. A PFET load line would allow its current to vary
  as the spot voltage changes. A bias-dependent spot conductance would
  also change the relation between stress and read current; the one such
  law in the tree, the coupled contact of #857 with the example's barrier,
  raises the median (section 6b), because an ideal clamp leaves every spot
  at a small `V_spot` where it is nearly ohmic.
- **Fit.** The comparison is unfitted. The assumed ohmic engagement already
  puts the leakage above all four intervals, and fitting a separate contact
  to each limit would introduce five parameters for five points.
- **Not established.** Any other thickness, polarity, limiter type or pulse
  width (the note covers one); the measured spread (the model has none here);
  the dependence on temperature and duration (unstated in the note; the
  sensitivity rows are the model's, not a comparison); the engagement
  transient (the law is far outside its range there); and the intact oxide's
  tunnelling background, which the measured gate current includes and the
  model does not.

## 8. Reproducing

```sh
cargo run --release --example m5_linder2001                 # the four blocks, about 15 s
cargo run --release --example m5_linder2001 -- limits       # one block
cargo run --release --example m5_linder2001 -- coupled      # the two-law block
cargo test -p frenkel --test m5_linder2001                  # the blocks and the reduced checks
```

The tests cover the four P90 comparisons, equality at the strict lower
bound, the ohmic floor at sample zero, and the QPC starting voltages.
They check the stop criterion at a fractional final step, the independent
exposure sweep and current units beyond the prefix table. They also check
the staged run against a uniform one, the ensemble on 1, 2 and 8 threads,
the original median index after a failure, and the provenance rows. For the
coupled law they check that it leaves the baseline bit-identical below the
cut-off, the branch of every limit at both cut-offs, the bit identity of the
crossed limits with the ohmic stops, the clamp at the stop and the coupled
current at the read, and 1, 2 and 8 threads.
