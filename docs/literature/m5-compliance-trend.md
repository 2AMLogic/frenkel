# Literature note: final breakdown-spot resistance against compliance current

Status: written for issue #33. Roadmap: `docs/roadmap.md`, milestone M5 (its
done-when asks that "final resistance against compliance current follow the
published trends, with every parameter's source stated"). Design:
`docs/design/m5-thermal.md`, section 2.2 and section 10, open question 1.
Consumer: the compliance test in `crates/frenkel/tests/m5_published_trends.rs`,
`frenkel::compliance` (#24) and the magnitude comparison against the
Linder2001 table, `frenkel::compliance_validation` and
`docs/validation/m5-linder2001.md` (#851).

Citation marks follow `CONTRIBUTING.md`. No value here comes from simulator
output, and no curve is digitized: the comparison below is in words. The
reference trend has a row in `docs/data-provenance.md`
("M5 trend: final spot resistance against compliance current").

## Summary

- **Direction: found, qualitative, for gate oxides, plus one 1.7 nm TLCV table.**
  A lower current limit during breakdown leaves a less conductive spot.
  Stathis2002 states that limiting the drive current to low values "will halt
  the breakdown event such that the transistors may still be operational after
  breakdown", and that in such current-limited cases "the time to breakdown is
  not affected, only the post-breakdown conduction" (p. 279). Linder2001
  (**[read]** in #683; Linder2000 is **[read]** in #702 and gives the leakage
  against the current limit for one `17 Å` oxide, not a resistance) confirms this on `1.7 nm`
  NFETs stressed at `3.4 V` through series PFET limiters (`I_BD` read at
  `1.2 V`, Fig. 6 table on p. 94: `10%–90%` `I_BD` rises from `16–940 nA` at an
  effective `10 µA` PFET limit to `84–230 µA` at `0.95 mA` and `> 1 mA` at
  `30 mA`), at one thickness and one stress voltage only (temperature and
  duration unstated, no closed-form `R(I_C)` law).
- **A numeric form: found, but for a different device.** In metal-oxide and
  conductive-bridge resistive-switching cells, whose forming step is a
  controlled dielectric breakdown, the low-resistance state set under a
  compliance current `I_C` follows `R = V_C / I_C`, with a characteristic
  voltage `V_C` of about 0.5 V that depends little on the material
  (Ielmini2016, section 3, Figs. 8 and 9). Aguirre2019 links that set event to
  the progressive breakdown of gate oxides and models it with the
  Palumbo et al. 2014 growth law that M5 uses.
- **No general gate-oxide law.** Linder2001 gives four `10%–90%` post-breakdown
  current ranges and one lower bound at `1.2 V` for a single `1.7 nm` NFET
  at `3.4 V` stress, with
  no thickness, voltage, temperature or pulse-width series and no resistance
  formula. Open question 1 of the design note therefore remains **resolved for
  the direction and open for a general gate-oxide magnitude law**.
- **Stored energy (#366): direction and `L = 105 µH` test read, no closed
  magnitude.** Tomita1999 ([read], open full text) attributes the three
  gate-oxide breakdown modes to the Joule heating of the transient current that
  discharges the capacitance after the conductance jump, and its conclusion
  names "the capacitance charging energy" as the trigger (pp. 163–164).
  Satake2000 (**[read]** in #683, `4.2` to `10.0 nm` SiO2 pMOSFETs, `R_bd =
  0.5 V / I_bd` at `0.5 V`, Eq. (1) p. 472, and `ε_disc = S_ch C_ox (V_gi² −
  V_gf²) / 2` in `eV`, Eq. (2) p. 473) writes `R_bd ∝ ε_disc^(−m)` (Eq. (3)
  p. 473) for hard breakdown at fixed area, finds soft-breakdown `R_bd`
  (`~10⁶–10⁸ Ω` on `4.2 nm`, Figs. 9, 11) independent of `ε_disc`, and shows
  that adding a series inductor `L = 105 µH` (`260 Ω` DC resistance, Fig. 12
  p. 476) shifts `4.2 nm` dry oxide from hard BD (`10³–10⁵ Ω`) to soft BD
  (`10⁷–10⁸ Ω`); however, `m`, the prefactor, `τ_disc`, `τ_rup` and `ε_crit`
  are never given numerical values, and changing `S_ch` from `10⁴` to
  `10² µm²` shifts `ε_disc` by `> 10×` at comparable hard-BD `R_bd` (Figs.
  10–11). A code slice that uses stored energy therefore keeps the label
  "model prediction".
- **The M5 model agrees in direction.** With the stop criterion of
  `frenkel::compliance`, lower compliance gives a higher final resistance under
  both a clamp and a series resistor (tested). It does not follow `R ∝ 1/I_C`
  at a fixed voltage, and nothing says it should for a gate oxide (see
  "Comparison with the model").

## Sources

| Key | Source | Mark | Access |
|---|---|---|---|
| Stathis2002 | J. H. Stathis, "Reliability limits for the gate insulator in CMOS technology," *IBM J. Res. Dev.* 46(2/3), 265–286 (2002), doi:10.1147/rd.462.0265 | [read] for the full text in `docs/literature/weibull-thickness.md`; for this note the section "Device and circuit reliability" (pp. 278–279) was re-read and every claim below checked against it | `web.archive.org/web/20041001014903/http://www.research.ibm.com:80/journal/rd/462/stathis.pdf` (22 pages) |
| Ielmini2016 | D. Ielmini, "Resistive switching memories based on metal oxides: mechanisms, reliability and scaling," *Semicond. Sci. Technol.* 31, 063002 (2016), doi:10.1088/0268-1242/31/6/063002 | [read], full text (sections 1 to 6; reference list not checked entry by entry) | Open access (CC BY 3.0); author copy at `re.public.polimi.it/bitstream/11311/1150175/1/2016_sst.pdf` |
| Aguirre2019 | F. L. Aguirre, A. Rodriguez-Fernandez, S. M. Pazos, J. Suñé, E. Miranda and F. Palumbo, "Study on the connection between the set transient in RRAMs and the progressive breakdown of thin oxides," *IEEE Trans. Electron Devices* 66(8), 3349–3355 (2019), doi:10.1109/TED.2019.2922555 | [read], full text (accepted version) | `ddd.uab.cat/record/215344` |
| Palumbo2014 | F. Palumbo, S. Lombardo and M. Eizenberg, *J. Appl. Phys.* 115, 224101 (2014), doi:10.1063/1.4882116 | [read] in `docs/design/m5-thermal.md` section 0; not re-read here | as in the design note |
| Miranda2011 | E. Miranda, D. Jiménez and J. Suñé, *Appl. Phys. Lett.* 98, 253504 (2011) | [read] in `docs/design/m5-thermal.md` section 0; not re-read here | as in the design note |
| Tomita1999 | T. Tomita, H. Utsunomiya, T. Sakura, Y. Kamakura and K. Taniguchi, "A new soft breakdown model for thin thermal SiO2 films under constant current stress," *IEEE Trans. Electron Devices* 46(1), 159–164 (1999) | [read], full text (6 pages; figures not inspected beyond captions; reference list not checked entry by entry) | Open author copy, Osaka University repository, `ir.library.osaka-u.ac.jp/repo/ouka/all/3066/00737455.pdf` |
| Satake2000 | H. Satake and A. Toriumi, "SiO2 dielectric breakdown mechanism studied by the post-breakdown resistance statistics," *Semicond. Sci. Technol.* 15(5), 471–477 (2000), doi:10.1088/0268-1242/15/5/306 | [read] (#683): full text (pp. 471–477, Eqs. (1)–(3), Figs. 1–13) | Fleet paper library (`10.1088_0268-1242_15_5_306.pdf`) |
| Linder2000 | B. P. Linder, J. H. Stathis, R. A. Wachnik, E. Wu, S. A. Cohen, A. Ray and A. Vayshenker, "Gate oxide breakdown under current limited constant voltage stress," *Symp. VLSI Technology, Dig. Tech. Papers* 2000, 214–215, doi:10.1109/VLSIT.2000.852830 | [read] (#702): full text (pp. 214–215, Figs. 2–6 checked by axes and captions only) | Fleet paper library (`10.1109_VLSIT.2000.852830.pdf`); [secondhand] via Stathis2002 (its ref. 180) before that |
| Linder2001 | B. P. Linder, D. J. Frank, J. H. Stathis and S. A. Cohen, "Transistor-limited constant voltage stress of gate dielectrics," *Symp. VLSI Technology, Dig. Tech. Papers* 2001, 93–94, doi:10.1109/VLSIT.2001.934965 | [read] (#683): full text (pp. 93–94, Figs. 1–6 and Fig. 6 table) | Fleet paper library (`10.1109_VLSIT.2001.934965.pdf`) |
| Palumbo2012 | F. Palumbo, E. Miranda, G. Ghibaudo and V. Jousseaume, "Formation and characterization of filamentary current paths in HfO2-based resistive switching structures," *IEEE Electron Device Lett.* 33(7), 1057–1059 (2012), doi:10.1109/LED.2012.2194689 | [secondhand] via Aguirre2019 (its ref. 7, cited for the compliance dependence of the filament in gate-oxide breakdown) | not read (closed; no repository copy found) |
| Ielmini2011 | D. Ielmini, "Modeling the universal set/reset characteristics of bipolar RRAM by field- and temperature-driven filament growth," *IEEE Trans. Electron Devices* 58(12), 4309–4317 (2011), doi:10.1109/TED.2011.2167513 | [secondhand] via Ielmini2016 (its ref. 56, the source of `R = V_C / I_C`) | not read (the repository copy needs an institutional login) |
| Lombardo2005 | S. Lombardo, J. H. Stathis, B. P. Linder, K. L. Pey, F. Palumbo and G. Tung, "Dielectric breakdown mechanisms in gate oxides," *J. Appl. Phys.* 98, 121301 (2005), doi:10.1063/1.2147714 | [read] (#702): text in full (37 pages); its figure values are the first reader's notes on #289, not re-read | Fleet paper library (`10.1063_1.2147714.pdf`). Before that OpenAlex listed no open copy and the Wayback Machine had no snapshot of the publisher PDF |
| Alam2000 | M. A. Alam, B. E. Weir, P. J. Silverman, Y. Ma and D. Hwang, "The statistical distribution of percolation resistance as a probe into the mechanics of ultra-thin oxide breakdown," *IEDM Tech. Dig.* 2000, 529–532 | [secondhand] via Stathis2002 | not read; about the spread of post-breakdown resistance, not its dependence on the current limit |

## What each source states

### Stathis2002 (gate oxides; qualitative)

Section "Device and circuit reliability", pp. 278–279:

- Breakdown is called soft or hard "depending on the magnitude of the
  post-breakdown conduction". Hard breakdown shows a roughly ohmic I–V of
  about 10 kΩ when the damage stays local.
- "HBD is probably a result of thermal damage when sufficient energy is
  deposited during the breakdown transient. This is influenced by the
  impedance of the circuitry driving the gate."
- In a circuit, the gate sees "a current-limited stress in which the current
  through a breakdown spot is limited by the saturation on-current ... of a
  complementary transistor in series". "Limiting the drive current to low
  values ... will halt the breakdown event such that the transistors may
  still be operational after breakdown" (citing Linder2000 and Linder2001). A
  series inductive impedance likewise "will reduce the severity of the
  breakdown".
- "In all of these examples, the time to breakdown is not affected, only the
  post-breakdown conduction."

This is the published **direction** for a gate oxide: a lower current limit
gives lower post-breakdown conduction, that is a higher final resistance. It
is stated without numbers, and the cited measurements were not read.

### Ielmini2016 (resistive-switching cells; numeric)

- Forming is "dielectric breakdown"; "the current is limited by a compliance
  system or a series resistor/transistor during forming, which allows the size
  of the CF [conductive filament] to be controlled and avoids the destructive
  (hard) breakdown" (section 2).
- For a conductive-bridge cell at variable `I_C`, the low-resistance state
  "decreases linearly according to `R = V_C / I_C`", because the voltage
  across the device "settles to a fixed value `V_C`, which is the
  characteristic voltage to activate ion migration in the timescale of the
  switching experiment" (section 3, Fig. 8, citing Ielmini2011).
- Fig. 9 collects HfOx, TiOx, HfOx/ZrOx and NiO cells: the measured `R`
  against `I_C` follows the same relation "with `V_C ≈ 0.5 V`", with "a
  negligible dependence on the switching mode ... and stack composition".
- A kinetic Monte Carlo study it reviews (section 3, Fig. 10) finds that a
  larger `I_C` generates more defects and more parallel filaments; the
  multilevel-cell results of section 5 (Fig. 29) use seven `I_C` levels from
  30 to 300 µA to obtain seven decreasing resistances.

The relation is for the **set** of a resistive-switching cell (and its first
forming), in metal–insulator–metal stacks with an oxygen-getter or
ion-supplying cap, not for a gate oxide on silicon. It is cited here as a
published form in a related device, not as a gate-oxide reference.

### Aguirre2019 (the link between the two)

- The forming of a resistive-switching cell is "a controlled dielectric
  breakdown (BD) of the insulating layer using an appropriate current
  compliance level" (section I).
- "Previously reported current compliance studies have shown a clear
  dependence of the CF characteristics on the maximal current flowing through
  the device, both for the BD of gate oxides [Palumbo2012] and the SET event
  in RRAM devices [Ielmini2016]" (section IV).
- It fits the set transition rate with Palumbo2014's Eqs. (3), (4) and (6)
  (the growth law, the spot I–V interpolation and the spherical temperature),
  with a larger diffusivity and a thinner effective oxide, and states that this
  picture "accounts for the dependence of the CF features on the current
  compliance".
- Its own data are at one compliance level (about 100 µA through a series
  transistor); it reports no resistance against compliance.

### Palumbo2014 and Miranda2011 (as recorded in the design note)

Palumbo2014 did not study compliance (all stresses were without it) and
reports a runaway above 1 to 10 µA. Miranda2011 sets the saturation current by
the series element, `I_inf = G_S V`. Neither gives the final resistance
against the limit (design note, section 2.2).

### Tomita1999 (gate oxides; qualitative, on the stored energy)

Constant-current stress of n-poly/p-Si capacitors with 4.8 to 5.8 nm thermal
oxides. Section III-D and the conclusion (pp. 163–164):

- "Under constant current stress, voltage dropping and partial discharging of
  the capacitor occurs after a discrete conductance change in the oxide.
  Consequently, transient excess current flows within the time constant
  through the highly conductive leakage spot." The breakdown mode "is
  determined by the transient current density".
- Low stress current gives digital-mode soft breakdown ("if the energy
  dissipation in the oxide layer is relatively small"), moderate current gives
  analog mode, and "hard breakdown dominates ... in the high current stress
  limit". When the transient current is large enough to damage the lattice,
  conduction "significantly changes after the breakdown event".
- The model assumes threshold temperatures (melting, then boiling) at the
  spot, "triggered by a dissipation of the capacitance charging energy after
  dielectric breakdown". It gives no energy, capacitance or resistance
  number for any threshold.

This is the published **direction** for stored energy: more energy dissipated
in the spot after the jump, a harder breakdown. No capacitance value was
found in the text, and the stress current density, not the stored energy, is
the variable the paper controls. The paper attributes the harder modes to heating, it
does not measure a final resistance against energy.

### Satake2000 (gate oxides; `R_bd` vs `ε_disc` and `L = 105 µH`, #683)

Constant-current FN stress (`|J_g| = 0.001` to `0.5 A/cm²`, substrate `Gate(+)`
and gate `Gate(−)` electron injection, temperature unstated) on `4.2`, `8.6`
and `10.0 nm` dry and wet (`850 °C`) SiO2 `n+`-poly p-MOSFETs (`W/L =
100/100`, `50/50`, `10/10 µm`, §2 p. 472):

- Defines post-breakdown chord resistance `R_bd [Ω] = 0.5 [V] / I_bd [A]` at
  `V_g = 0.5 V` (Eq. (1), p. 472) and discharging energy
  `ε_disc = S_ch C_ox (V_gi² − V_gf²) / 2` plotted in `eV` (Eq. (2), p. 473;
  `V_gi` and `V_gf` just before and after breakdown).
- In the **hard-breakdown** regime at fixed area (`S_ch = 10⁴ µm²`), writes
  `R_bd ∝ ε_disc^(−m)` (Eq. (3), p. 473) across `J_g`, stress polarity (`8.6 nm`
  dry oxide: `R_bd` falls from `~10¹¹ Ω` for `Gate(−)` to `~10³ Ω` for `Gate(+)`
  as `ε_disc` increases from `~1.5 × 10¹⁰` to `9 × 10¹⁰ eV`, Fig. 6 p. 474) and
  wet vs dry oxidation (`10.0 nm`, `1` to `4 × 10¹⁰ eV`, Fig. 7 p. 474).
  **Neither the exponent `m` nor any prefactor is printed.**
- **Not universal across capacitor area:** between `S_ch = 10⁴` and `10² µm²`
  (`8.6 nm` in Fig. 10, `4.2 nm` in Fig. 11, p. 475), `ε_disc` drops by more
  than an order of magnitude while hard-BD `R_bd` stays in `~10³–10⁷ Ω`,
  which the authors attribute qualitatively to a balance between unmeasured
  discharging and thermal-rupture times `τ_disc` and `τ_rup` and an unmeasured
  `ε_crit` (Fig. 13, p. 476).
- In **soft breakdown** (`4.2 nm`, Figs. 9 and 11, p. 475), `R_bd` sits in
  `~10⁶–10⁸ Ω` across `ε_disc ~ 10³–10⁹ eV` with no dependence on `ε_disc` or
  area.
- **Series inductance (Fig. 12, p. 476):** inserting an external inductor
  `L = 105 µH` (series DC resistance `260 Ω`, area and `J_g` unstated) on
  `4.2 nm` dry oxide shifts the `R_bd` Weibull distribution from mostly hard
  breakdown (`10³–10⁵ Ω`) to predominantly soft breakdown (`~85 %` at
  `10⁷–10⁸ Ω`).

### Linder2001 (gate oxides; transistor-limited stress at 1.7 nm, #683)

Half-inverter Transistor-Limited Constant Voltage (TLCV) stress (pp. 93–94):
`17 Å` (`1.7 nm`) NFET (`W = 1.25 µm`, `L` unstated, S/D grounded) driven in
series by a thicker-oxide PFET limiter (`V_stress = 3.4 V` on PFET source,
`V_pfet = 0` or `2.4 V`, PFET widths small `< 1 µm`, medium `1–10 µm`, large
`> 10 µm`; exact widths, `T`, stress duration and node capacitance unstated).
Post-breakdown NFET gate leakage `I_BD` is measured at `1.2 V`:

- After breakdown the NFET gate voltage drops by `~0.8 V` (`24 %`) for medium
  PFETs and `nearly 1 V` (`29 %`) for small PFETs (average `~0.9 V`, leaving
  PFET drain near `2.5 V`, Fig. 5, pp. 93–94).
- Taking the PFET drive current at `V_D = 2.5 V` as the effective current limit
  and comparing with CLCV source-compliance data on `17 Å` NFETs (`10⁻⁶` to
  `10⁻³ A`, Fig. 2), the Fig. 6 table (p. 94) reports `10 %–90 %` `I_BD` at
  `1.2 V`: `16–940 nA` at `10 µA` limit (small, `V_g = 2.4 V`; chord resistance
  `1.2 V / I_BD ≈ 1.3–75 MΩ`), `450 nA–9 µA` at `65 µA` (small, `V_g = 0 V`;
  `0.13–2.7 MΩ`), `950 nA–8 µA` at `130 µA` (medium, `V_g = 2.4 V`; `0.15–1.3
  MΩ`), `84–230 µA` at `0.95 mA` (medium, `V_g = 0 V`; `5.2–14 kΩ`), and
  `> 1 mA` at `30 mA` (large, `V_g = 0 V`; `< 1.2 kΩ`; note Fig. 6's plotted
  large-PFET curve is near `3–5 mA` at `2.5 V`). Limiting drive `< 200 µA` at
  `3.4 V` keeps `I_BD < 10 µA` at `1.2 V` (`> 120 kΩ`, p. 94). No stored-energy
  or capacitance quantity is reported.

### Linder2000 (gate oxides; current-limited constant voltage stress, #702)

Current-Limited Constant Voltage Stress (CLCV) limits the current with the
voltage source's own compliance or with a transistor in series (p. 214).
Oxides of `20–30 Å` were stressed with current limits "from below 1 µA to
above 1 mA"; breakdown is "the first significant sudden increase in measured
stress current". Read in full (pp. 214–215); the figures were checked by
their axes and captions, and no data point was re-read:

- Fig. 2 (p. 214): "Every transistor stressed with a current limit less
  than 6–10 µA has a small `I_off`, while higher current limits resulted in
  a wide range of `I_off` values"; limits below `6 µA` "do not result in
  failure (defined as an `I_off` greater than 10 µA)". "A critical current
  conduction during the breakdown event is necessary, but not sufficient,
  for creating a failure."
- Fig. 3 (p. 215): for a `17 Å` oxide the post-breakdown gate leakage at
  `1.5 V` "is nearly linearly related to the current limit", with "a
  discernible increase in slope at the 30 µA current limit" (axes `1` down
  to `1e-7 A` against `1e-7` to `1e-3 A`).
- Fig. 4: `I_off` statistics at `1 µA`, `100 µA` and `50 mA` limits: "less
  than 10%", "1% to 10000%", "uniformly large".
- Fig. 5: a nominal `10 µA` limit let a `70 µA` spike through before
  breakdown and was reached half a second later, so the limits are relative
  rather than absolute.
- Fig. 6 (p. 215): NFETs stressed through PFETs, gate leakage at `1.2 V`
  after `160,000 s`; the smallest PFET gave less than `10 µA` for all
  devices.
- **Not stated:** stress voltages, device area, temperature, polarity and
  sample counts. There is no resistance in ohms and no equation, so there is
  no `R(I_C)` here either: the paper gives a leakage-against-limit trend
  for one oxide thickness at one read bias.

### Lombardo2005 (gate oxides; review, #702)

A review of 37 pages. Its text was read in full; its figure values are the
first reader's notes on #289 and were not re-read.

- Degradation rate `D_R` "drops exponentially with stress voltage at about 5
  decades/V" (3 to 5 reported) for `1.7` to `4 V` on `1.0`, `1.5` and
  `2.2 nm` oxides, and rises one decade per `0.3 nm` of thinning
  (p. 121301-20).
- Series resistance (p. 121301-21): "a 200 mV voltage drop will slow the
  observed degradation rate by ten times. A 400 mV drop would slow the rate
  by 100 times, causing a complete saturation of the BD current growth."
- Temperature (p. 121301-21): the progressive time follows `exp(−θT)` with
  `θ` about `0.01 °C⁻¹`, one order of magnitude in `D_R` per `100 °C`.
- Hard against soft (p. 121301-24): "it is the exponential voltage and
  thickness dependences of the progressive BD growth time … which cause a BD
  to appear as HBD for thick oxides and/or higher voltages and as SBD for
  thin oxides and/or lower voltages"; the growth rate jumps near `4 V`
  (p. 121301-18).
- Compliance (p. 121301-25): "The current-limited or compliance-limited
  stress method … can be used to halt progressive BD growth at any
  intermediate level. Under most conditions CCS will result in apparent SBD
  simply because of this current-limiting effect." Its damage ladder
  (Fig. 40) runs from burn-out at hundreds of mA through gate melting at a
  few mA and metal migration at a few hundred µA to epitaxial damage at a
  very low compliance.
- Post-breakdown spot models (p. 121301-30): a thinned oxide, hopping, "a
  quantum point contact whose size is smaller than the Fermi wavelength of
  the cathode electrons", and a multitunnel junction under cotunneling. It
  gives no criterion for switching between them and no resistance against
  the current limit.

## Comparison with the model

`frenkel::compliance` stops growth at the first sample with
`alpha t_obs < eps` and reports `R_spot,final = V_spot / I_BD`.

- **Direction: agrees.** The tests
  `lower_compliance_gives_higher_final_resistance_as_published`
  (`tests/m5_published_trends.rs`) and the two #24 tests in
  `tests/compliance.rs` show a higher final resistance for a lower clamp
  current (8, 6, 4 µA) and for a lower series ceiling `V / R_s` (40, 20,
  10 µA). That is the Stathis2002 direction, and the Ielmini2016 direction.
- **Form: not compared, on purpose.** Under a clamp the model's final
  resistance is `V_spot,stop / I_c`, formally the same as `V_C / I_C`. But the
  model's stop voltage is not constant: it is wherever the growth rate falls
  below `eps / t_obs`, and with the test inputs it rises as `I_c` falls (the
  fitted log-log slope of `R` against `I_c` is about −1.8 under the clamp and
  about −1.9 under the series resistor, against −1 for a constant `V_C`).
  These are outputs of the model with assumed inputs, recorded here only to
  say that the forms differ; they are not reference data and no test asserts
  them. A constant `V_C` comes from a voltage-controlled ion-migration
  kinetics with a set time fixed by the experiment (Ielmini2016); the M5 stop
  is a rate threshold, so the two need not agree, and there is no gate-oxide
  measurement to say which applies.
- What would settle the magnitude beyond Linder2001's one device and stress
  condition: a gate-oxide measurement of the post-breakdown resistance at
  several compliance currents across thicknesses, polarities and pulse
  widths. Linder2000, the measurement behind Stathis2002's statement, and
  the Lombardo2005 review were both read in #702: the first gives gate
  leakage at `1.5 V` against the current limit for one `17 Å` oxide, with no
  resistance, stress voltage, area or temperature, and the second gives no
  `R(I_C)` and no criterion for choosing between its post-breakdown spot
  models. Neither settles it.

## What was searched

- OpenAlex full-text search (2026-11-06) for "compliance current breakdown
  resistance gate oxide", "post-breakdown resistance compliance current",
  "breakdown hardness compliance current oxide", "progressive breakdown
  current compliance final resistance", and "compliance current low resistance
  state filament resistive switching universal". The open-access hits were
  checked for relevance by title and abstract; those read are in the table.
- Stathis2002 (already in the tree), its reference list for current-limited
  stress (refs. 155, 171–183), and the open copies of each: none found for
  Linder2000, Linder2001 or Lombardo2005.
- Aguirre2019's references 7 and 22, which led to Palumbo2012 (closed) and
  Ielmini2016 (open).
- Not usable here: "Influence of oxide breakdown percolation resistance on
  MOSFETs" (*ECS Trans.*, 2007, doi:10.1149/1.2728812) and a 2008 NTU thesis
  on breakdown in ultrathin gate dielectrics (doi:10.32657/10356/41807): both
  listed as open access, but the hosts returned a bot-check page instead of the
  PDF, so neither was read and nothing is taken from them ([unchecked]). Two
  resistive-switching papers found by the search, J. Kim et al., *Sci. Rep.*
  6, 23930 (2016), and M. Lanza et al., *Adv. Electron. Mater.* 5, 1800143
  (2019), were seen only at the passages the search matched; they agree with
  Ielmini2016 in direction but were not read in full and are not used
  ([unchecked]).

### Search for the stored-energy dependence (#366, 2026-11-10)

Web searches for gate-oxide hardness or post-breakdown resistance against
stored energy, capacitance, discharged charge or series inductance. Result:

- Read: Tomita1999 (above). Re-read: Stathis2002 pp. 278–279 (already above).
- Abstract only: Satake2000 (above); Toriumi and Satake's related conference
  paper on the soft/hard boundary was not located in a form with text.
  IBM records of "Dependence of post breakdown conduction on gate oxide
  thickness" (abstract fragment: about 0.7 nm thinner oxide, an order of
  magnitude more post-breakdown conduction at equal injected charge) are
  [abstract]; no number is used.
- Linder2000, Linder2001 and Lombardo2005: searched again, only bibliographic
  records and abstracts; they stayed [secondhand] and [abstract] and were
  requested on #289 (below). All three have since been read from the fleet
  paper library (Linder2001 in #683, the other two in #702).
- Not usable: a North Carolina State University repository item whose search
  snippet says the time to hard breakdown scaled with the square root of
  oxide thickness and not with the energy stored on the gate capacitance. The
  host returned a bot-check page, so the document was not seen
  ([unchecked]); nothing is taken from it. Two further IBM and NIST records
  on soft-to-hard evolution were seen as abstracts only.
- Series inductance: no source beyond Stathis2002's one sentence was found.

## Search for magnitude and spread (issue #348, 2026-11-10)

Wanted: for a gate oxide of stated thickness, the final post-breakdown
resistance against limiting current or series resistance; its spread; its
dependence on pulse width and thickness; and where soft turns to hard.

**Result: none obtainable with the access available.** Every candidate named
in the issue is closed or was not reachable, so none is `[read]` (as of
2026-11-10; Linder2001, Linder2000 and Lombardo2005 were read afterwards, in
#683 and #702, and give no resistance against the limit):

| Key | What was reached | Mark |
|---|---|---|
| Linder2000 | IBM publication-list abstract only | [secondhand] (via Stathis2002); abstract seen, nothing taken |
| Linder2001 | IBM publication-list abstract only | [secondhand] (via Stathis2002); abstract seen, nothing taken |
| Alam2000 | Publisher listing and index entries; no full text found | [secondhand] (via Stathis2002); [abstract] only |
| Lombardo2005 | no open copy found (as above) | [abstract] |
| Palumbo2012 | no open copy found (as above) | [secondhand] (via Aguirre2019) |
| Stathis IBM research reports rc23569 and rc23844 | the host refused the connection | [unchecked] |
| A PhD thesis on percolation Monte Carlo of breakdown (core.ac.uk/download/144143146.pdf) | HTTP 403 | [unchecked] |
| Stathis, J. Appl. Phys. 86, 5757 (1999), percolation on a finite lattice | search snippet only | [read] (#702): the critical defect density "shows a strong decrease with thickness below about 5 nm, then becomes constant below 3 nm" (p. 5763); no resistance value |

Qualitative statements that appeared in search snippets and abstracts only
(none is used as a number, and each stays `[abstract]`/`[unchecked]` until a
full text is read): the weaker the drive of a limiting transistor, the softer
the breakdown (Linder2001 abstract); the soft/hard distinction is said to come
from the statistical spread of percolation conductance rather than from
different traps (Alam2000, index entry); the critical defect density in a
percolation lattice falls sharply below about 5 nm oxide (Stathis, 1999,
snippet). No resistance value against a limit, no spread width and no
pulse-width dependence was seen in any text that was read.

Requests for #289 (full texts that would settle the magnitude), in order of
value. Status on 2026-12-06: items 1, 2 and 4 are read (#683, #702) and give
no resistance against the limit, in ohms; items 3 and 5 are still requested.

1. Linder2000 (VLSI Symp. 2000, 214–215): the measurement behind the
   current-limit statement; the only direct candidate for resistance against
   limit.
2. Linder2001 (VLSI Symp. 2001, 93–94): transistor-limited stress, i.e. a
   series element.
3. Alam2000 (IEDM 2000, 529–532): the spread of percolation resistance.
4. Lombardo2005 (J. Appl. Phys. 98, 121301): review, with the soft/hard
   boundary and references to the above.
5. Palumbo2012 (IEEE EDL 33, 1057): filament against compliance in
   HfO2.

## Model inputs: what the sources fix and what stays assumed

- **Fixed (direction only):** the sign of the dependence of final resistance
  on the limit (lower limit, higher resistance) for gate oxides
  (Stathis2002), and for resistive-switching cells the form `R = V_C / I_C`
  with `V_C` about 0.5 V (Ielmini2016, another device).
- **Measured for one device and stress condition (Linder2001):** the
  `10 %–90 %` post-breakdown `I_BD` ranges at `1.2 V` on `1.7 nm` NFETs
  under transistor-limited stress at `3.4 V`, e.g. `16–940 nA` at the `10 µA`
  limit (Fig. 6, p. 94). Reported as a spread of currents, not a fitted
  distribution.
- **Assumed, no source read:** the gate-oxide magnitude of `R_spot,final`
  beyond that device and stress condition (other thicknesses, polarities,
  pulse widths and limiter types); the distribution shape; any thickness or
  pulse-width dependence; the soft-to-hard boundary (Stathis2002 gives only "about 10 kΩ"
  for a local hard spot, not a threshold); the stop-criterion inputs `eps` and
  `t_obs`.
- **Sizing for the follow-on code issue (#351):** it can add a comparison of
  direction and of the clamp-versus-`V_C / I_C` form, plus a comparison to
  Linder2001 Fig. 6 for that one device and stress condition. A magnitude or
  spread check for other thicknesses or pulse widths cannot be written until
  one of the requests above is filled;
  until then those inputs carry `assumed` and the test must not assert a
  value.

## Gaps

- **Gate-oxide magnitude for one device only, and the model misses it.**
  Stathis2002 is qualitative. Linder2001 Fig. 6 (p. 94) gives measured
  `10 %–90 %` `I_BD` ranges at `1.2 V` for `1.7 nm` NFETs at `3.4 V` stress
  at four limits (`10 µA` to `0.95 mA`) and a strict lower bound at
  `30 mA`. The M5 ohmic median exceeds all four P90 values and satisfies
  the bound (#851, `docs/validation/m5-linder2001.md`). The opt-in coupled spot
  law of #857 (`docs/design/m5-coupled-spot.md`: below the cut-off the contact's
  mode count follows the grown conductance) raises those medians by `1.4x` to
  `3.5x` with the example's barrier (section 6b of the same report). A deeper
  barrier does not supply what the rows ask: under this initialization every
  barrier top at or above the Fermi level reads at least `0.48 I_lim`, above
  all four measured P90 values. Linder2000 is [read]
  (#702) and gives gate leakage at `1.5 V` against the limit for one `17 Å` oxide, in
  current and without its stress conditions, not a resistance. Design note
  open question 1 stays open for other thicknesses and pulse widths.
  Issue #348 repeated the search and could not reach a text; what is needed
  is the requests listed above, filed on #289.
- **A fuse-blowing study-group report does not close it.**
  `docs/literature/m5-esgi62-polysilicon-fuse.md` (#612) records a Joule
  runaway and oxide pinch-off analogue for a polysilicon fuse. It is the wrong
  structure and gives no gate-oxide magnitude.
- **Spread across devices, thickness and pulse width.** Linder2001 Fig. 6
  gives the `10 %–90 %` spread for one device and stress condition. Nothing
  read gives the shape of the final-resistance distribution (Alam2000 is the
  candidate), or how it moves with thickness or pulse width.
- **Device mismatch.** The only numeric form, `R = V_C / I_C`, is for
  resistive-switching cells with an ion reservoir, at currents of tens to
  hundreds of µA. Its use for a gate oxide rests on Aguirre2019's argument of
  a common mechanism, which is an interpretation, not a measurement of a gate
  oxide.
- **Clamp against series resistor.** Linder2001 compares a transistor
  limiter (PFET) with parametric-analyser compliance on the same `1.7 nm`
  NFETs, but no source read separates an ideal current clamp from a series
  resistor, or tests other transistor limiters or thicknesses. Stathis2002 adds that the time constant of the drive matters
  (a series inductance softens breakdown), which a quasi-static stop criterion
  does not describe.
- **Transient against final state.** Stathis2002 attributes hardness to the
  energy deposited during the breakdown transient. M5's stop is a growth-rate
  threshold on a quasi-static circuit, so the final resistance depends on the
  caller's `eps` and `t_obs` (note section 7), which no source constrains.
- **No magnitude for stored energy.** Tomita1999 and Satake2000 ([read] in
  #683) give the direction, that more energy dissipated at hard breakdown gives
  a harder, lower-resistance spot (and that soft-breakdown `R_bd` does not
  follow `ε_disc`), while Satake2000 neither prints the exponent `m` of its
  `R_bd ∝ ε_disc^(−m)` nor collapses `10²` and `10⁴ µm²` devices onto one
  energy curve (Figs. 10–11). No source read fixes the number, so a model
  result of final resistance against stored energy or capacitance is a
  "model prediction", not a reproduction of data (#357, #371).
- **Series inductance and drive time constant.** Stathis2002 states
  qualitatively that a series inductance softens breakdown; Satake2000 Fig. 12
  (p. 476, [read]) demonstrates this at one point (`L = 105 µH`, `260 Ω` series
  resistance on `4.2 nm` dry SiO2, area and `J_g` unstated) without measuring
  parasitic `C` or `τ_disc`; Tomita1999 mentions "the time constant" without a
  value.
- **Requests on #289.** Satake2000 and Linder2001 are [read] (#683);
  Linder2000 and Lombardo2005 are [read] (#702). None of the four gives a
  resistance against the current limit.

## Model inputs: fixed by sources and assumed (#366)

| Input | Fixed by a read source? | Status |
|---|---|---|
| Capacitance `C` on the electrode | No. Satake2000 uses `S_ch C_ox` for `4.2–10 nm` MOSFETs (`10²–10⁴ µm²`), but `R_bd(ε_disc)` shifts with `S_ch` and `m` is unprinted; Tomita1999 reports no value | `assumed` |
| Series resistance `R_s` | Linder2001 ([read]) characterizes PFET limiters by `I_D(V_D = 2.5 V)` (`10 µA` to `30 mA` on `1.7 nm` NFET at `3.4 V`), not a linear `R_s` | `assumed` |
| Series inductance `L` | Satake2000 Fig. 12 tests one external `L = 105 µH` (`260 Ω`) on `4.2 nm` SiO2 without `C` or `J_g`; no general value | `assumed` |
| Supply resistance / drive time constant | No (Tomita1999: "the time constant", no value; Satake2000: `τ_disc`, `τ_rup` schematic only) | `assumed` |
| Compliance current `I_C` | Form `R = V_C / I_C`, `V_C` about 0.5 V, for resistive-switching cells only (Ielmini2016); Linder2001 gives four `10%–90%` `I_BD(1.2 V)` ranges and one lower bound on `1.7 nm` NFET at `3.4 V` only (#348); Linder2000 ([read], #702) gives leakage at `1.5 V` against the limit for one `17 Å` oxide, in current, not resistance | `assumed` for gate oxides |
| Final resistance against stored energy | Direction only (Tomita1999 [read]; Satake2000 [read], `m` unprinted and area-dependent) | "model prediction" |

Outcome: no read source fixes any of the four circuit inputs, and none gives a
magnitude for the energy dependence. The code slices state their results as
model predictions with the directions above.

## Ensemble statistics and the done-when check (issue #351)

`frenkel::compliance::summarise` reduces seeded runs to quantiles of
`R_spot,final` (5/50/95 %, linear interpolation, Hyndman and Fan 1996 type 7)
and the fractions stable soft / progressive / hard; `read_out` gives M4's
operating point of the final spot at a low and a high bias from the existing
`SpotModel` (QPC and ohmic branches; no new conduction model). `[circuit]`
exposes them as `ensemble_samples`, `ensemble_seed`, `read_voltage_low` and
`read_voltage_high` (`examples/circuit.toml`).

- **Source of the spread: one device, one stress condition.** Linder2001 Fig. 6
  gives the `10 %–90 %` range of `I_BD` at a `1.2 V` readout (for example
  `16–940 nA` at the `10 µA` limit, chord resistance `1.3–75 MΩ`) for a `1.7 nm`
  NFET stressed at `3.4 V` through a PFET limiter. No source gives a width or
  shape for other devices, thicknesses, polarities or pulse widths, and the
  ranges are not a distribution shape. The ensemble varies only what the
  model itself varies between seeded runs: the M1 breakdown path of
  percolation sample `i`, on which member `i` grows its spot. In the example
  the film has no pre-breakdown defects and the spot replaces whatever
  columns the path crosses, so the quantiles are equal (spread zero), both
  for a compliance drive and for a series resistor. The statistics and the
  seeding are tested; a non-zero spread needs an input that makes members
  differ (defects, a varying parameter), which no source here constrains.
- **Done-when of #344 against this note.**
  - *Direction of the final resistance against compliance:* holds (lower limit,
    higher resistance), tested in `crates/frenkel/tests/compliance.rs`,
    `m5_published_trends.rs` and `crates/frenkel-cli/tests/circuit.rs`.
  - *Magnitude for a stated-thickness gate oxide:* **compared for one case,
    and the model misses** (#851, `docs/validation/m5-linder2001.md`). With
    the model unchanged (ohmic spot, an ideal clamp at the PFET's effective
    limit), the median `1.2 V` leakage of a `1.7 nm` NFET spot exceeds
    P90 by `26x` to `408x` at the four limits with ranges in Linder2001
    Fig. 6. At `30 mA` the median of `45.00 A` satisfies the sole measured
    constraint, `> 1 mA`. Across the four ranges, the simulated slope is
    `1.81` decades per decade against `1.52` for the measured midpoints.
    The offset is `2.3` to `3.0` decades and the ensemble has no spread.
    At the model’s assumed ohmic engagement conductance the read current
    is already `0.48` of the limit, above all four P90 values. The comparison
    covers one thickness, polarity and stress condition.
  - *Location of the soft/hard transition:* **not checkable.** Stathis2002
    gives only "about 10 kΩ" for a local hard spot. The model's boundary is the
    caller's `i_fail`, `hard_fraction` and `t_obs`.
  - *Remaining `assumed` inputs:* every `[circuit]` number (film, growth law,
    `R_th`, `f2`, contact, cut-off, `g_initial`, `dt`, `t_obs`, `stop_eps`,
    `i_fail`, `hard_fraction`, validity limits, read biases) and the spread.

## Capacitive discharge through the spot: result and `assumed` inputs (#371)

`frenkel::compliance::discharge` steps the capacitive source of #369 and the
growth law together (`docs/design/m5-thermal.md`, section 4, "Capacitive
discharge through a growing spot"). Its result for the final resistance against
the stored energy is a **model prediction**, not a reproduction of data: the
sources above give the direction only (Tomita1999 [read]; Satake2000 [read],
`m` unprinted and area-dependent). In the model, with the series limit fixed, the final conductance
rises with `C` from "no growth, resistance near the start" (a small `C` is
drained first) to the ideal-source result (a large `C` holds its charge), the
direction of the sources; no magnitude is compared.

The inputs of the model and of its tests, all `assumed` (none is fixed by a
read source; see "Model inputs: fixed by sources and assumed (#366)"):

- capacitance `C`, series resistance `R`, series inductance `L` and charge
  voltage `V0`;
- the growth-law, heating and stop inputs of the compliance tests;
- the spot is ohmic and the growth law uses `|V_spot|` (modelling choices);
- the threshold 1 of the `R C alpha` comparison that names the governing
  limit (an order-of-magnitude argument of the model).
