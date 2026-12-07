# Literature note: measured Weibull slope against oxide thickness, and the cell size `a0`

Status: written for issue #8. Roadmap: `docs/roadmap.md`, milestone M1 (its
done-when compares simulated β against `t_ox/a0` with "the measured trend
cited in `docs/data-provenance.md`"). Consumer: the M1 validation issue #7,
which sets or bounds `a0`.

Every number below has a row in `docs/data-provenance.md` (rows prefixed
`β(t_ox)` and `a0`). Citation marks follow `CONTRIBUTING.md`. No value here
comes from simulator output. The two values derived in this note (the fitted
slopes in "Consensus and spread") are labelled as derived here. They are our
own arithmetic on digitized points, not literature values.

## Summary

- **The trend is not in doubt.** All four measured series below show β rising
  with thickness. All three primary sources that were read state it in their
  text too (Wu 2002, Stathis 2002, Nicollian 2007).
- **Magnitudes, SiO2:** β ≈ 0.9–1.4 at 1.2–2.2 nm, ≈ 2.0 at 3.5 nm,
  ≈ 2.7 at 5 nm (Wu et al., 140 °C, area-scaling method). Degraeve et al.'s
  series (as replotted by O'Connor) runs from β ≈ 1.1 at 2.2 nm to β ≈ 10 at
  10.8 nm; the paper itself (read in #702) has no oxide thinner than 3.4 nm,
  so its two thinnest points are not its data.
- **Spread:** at the same thickness the sources differ by up to about 0.5 in
  β around 2–3 nm (Degraeve's replotted points sit below Wu's). The fitted
  slope dβ/dt_ox also differs between series: about 0.47 /nm (Wu, 1.2–5 nm)
  against about 1.05 /nm (Degraeve, 2–11 nm). The slope of a straight-line fit
  depends on the thickness window (see "Consensus and spread").
- **Oxynitride (SiON):** β ≈ 1.1–1.3 at EOT 1.0–2.0 nm, and 1.4–2.0 at EOT
  2.2–3.2 nm (Nicollian). O'Connor reports 1.5–2.4 at EOT ≈ 1.1–1.45 nm. The
  thickness here is EOT, not physical thickness.
- **`a0` has no single literature value.** The reported values run from about
  0.4 nm to about 3.5 nm, depending on the model it was fitted with: the
  statistic it was fitted to (N_BD, t_BD distribution, β, post-breakdown
  resistance), the neighbour rule, and the trap-generation exponent `m`. The
  range and how each value was obtained are in the `a0` table below.
- **Main systematic:** the breakdown-detection criterion. O'Connor measured β
  falling from about 2 to about 0.8 on one SiON sample as the current-jump
  trigger was lowered. A β quoted without its trigger and statistic (t_BD,
  Q_BD, N_BD) is not comparable across sources.

## Sources

| Key | Source | Mark | Access |
|---|---|---|---|
| Wu2000 | E. Y. Wu, J. H. Stathis, L.-K. Han, "Ultra-thin oxide reliability for ULSI applications," *Semicond. Sci. Technol.* 15(5), 425–435 (2000), doi:10.1088/0268-1242/15/5/301 | [read] | Fleet paper library (`10.1088_0268-1242_15_5_301.pdf`, read in #683): primary source of the 1.65 to 4.96 nm points reprinted in Wu2002 Fig. 2 |
| Wu2002 | E. Y. Wu, E. J. Nowak, A. Vayshenker, W. L. Lai, D. L. Harmon, "CMOS scaling beyond the 100-nm node with silicon-dioxide-based gate dielectrics," *IBM J. Res. Dev.* 46(2/3), 287–298 (2002), doi:10.1147/rd.462.0287 | [read] | Publisher copy as hosted by IBM, archived at `web.archive.org/web/20040930214235/http://www.research.ibm.com:80/journal/rd/462/wu.pdf` |
| Stathis2002 | J. H. Stathis, "Reliability limits for the gate insulator in CMOS technology," *IBM J. Res. Dev.* 46(2/3), 265–286 (2002), doi:10.1147/rd.462.0265 | [read] | `web.archive.org/web/20041001014903/http://www.research.ibm.com:80/journal/rd/462/stathis.pdf` (the 2008 snapshot is truncated) |
| Nicollian2007 | P. E. Nicollian, *Physics of Trap Generation and Electrical Breakdown in Ultra-thin SiO2 and SiON Gate Dielectric Materials*, PhD thesis, University of Twente (2007), doi:10.3990/1.9789036525633 | [read] | `ris.utwente.nl/ws/files/6040695/thesis_P_Nicollian.pdf` |
| OConnor2005 | R. O'Connor, *Electrical and Chemical Characterisation of Ultrathin Transistor Gate Dielectric Layers*, PhD thesis, Dublin City University (2005). Samples mostly supplied by IMEC (thesis acknowledgements). | [read] | `doras.dcu.ie/18132/` (scanned thesis; the text layer is OCR) |
| Stathis1999 | J. H. Stathis, "Percolation models for gate oxide breakdown," *J. Appl. Phys.* 86, 5757–5766 (1999), doi:10.1063/1.371590 | [read] (#702) | Fleet paper library (`10.1063_1.371590.pdf`): text in full; its `a0` fits, not a β series |
| Suñé2001 | J. Suñé, "New physics-based analytic approach to the thin-oxide breakdown statistics," *IEEE Electron Device Lett.* 22(6), 296–298 (2001), doi:10.1109/55.924847 | [read] (#702) | Fleet paper library (`10.1109_55.924847.pdf`): text in full, math read from page images; its `a0` fit, not a β series |
| Degraeve1995 | R. Degraeve, G. Groeseneken, R. Bellens, M. Depas, H. E. Maes, "A consistent model for the thickness dependence of intrinsic breakdown in ultra-thin oxides," *IEDM Tech. Dig.* 1995, pp. 863–866, doi:10.1109/IEDM.1995.499353 | [read] (#702); the series below stays [secondhand] via OConnor2005 (Fig. 3.8) | Fleet paper library (`10.1109_IEDM.1995.499353.pdf`). Its Fig. 6 has no oxide thinner than 3.4 nm, so the 2.18 and 2.79 nm points of the replot are not its data; the page range 863–866 is the paper's own |
| Alam2000 | M. A. Alam, B. E. Weir, P. J. Silverman, Y. Ma, D. Hwang, "The statistical distribution of percolation resistance as a probe into the mechanics of ultra-thin oxide breakdown," *IEDM Tech. Dig.* 2000, 529–532 | [secondhand] via Stathis2002 | not read |
| Degraeve1999 | R. Degraeve, B. Kaczer, G. Groeseneken, "Degradation and breakdown in thin oxide layers: mechanisms, models and reliability prediction," *Microelectron. Reliab.* 39, 1445–1460 (1999) | [secondhand] via OConnor2005 (§4.4) | not read |
| Nicollian2006 | P. E. Nicollian, A. T. Krishnan, C. A. Chancellor, R. B. Khamankar, "The traps that cause breakdown in deeply scaled SiON dielectrics," *IEDM Tech. Dig.* 2006, 743 | [secondhand] via Nicollian2007, which reprints its figures | not read |
| Cheung2022 | K. P. Cheung, "On the 'intrinsic' breakdown of thick gate oxide," *J. Appl. Phys.* 132(14) (2022), doi:10.1063/5.0118081 | [read] | PMC9805315 (author manuscript). A simulation paper; only its literature statement is used, see "Gaps" |

Reading-list papers from `docs/roadmap.md` that this note does **not** use as
a β series: Degraeve 1998 (*IEEE TED* 45, 904) and Lombardo 2005 (*J. Appl.
Phys.* 98, 121301) stay **[unchecked]** here (Lombardo 2005 is [read] in
`docs/literature/m5-compliance-trend.md`). Stathis 1999 (*J. Appl. Phys.* 86,
5757) and Suñé 2001 (*IEEE EDL* 22, 296) were read in #702 (2026-12-06) and
are used for their `a0` fits in the table below. The
bibliographic records (title, authors, volume, first page) of all five agree
with the roadmap entries in OpenAlex. Note that Wu2002's reference 13 gives
Stathis's percolation paper as "*J. Appl. Phys.* 86, 904–911 (1998)". That is
a mis-citation in Wu2002. The paper itself is 86, 5757–5766 (1999), as the
roadmap and Stathis2002 give. The roadmap is not changed.

## β against thickness: the measured series

### Wu2002, Fig. 2 (SiO2, IBM)

- **What:** Weibull slope of t_BD from the **area-scaling method** (β from
  the shift of the characteristic life between areas, `η1/η2 = (A2/A1)^(1/β)`),
  not from the spread of a single distribution. Wu2002 states an "achievable
  accuracy of 5% provided that a sufficiently large area ratio is used".
- **Conditions:** constant-voltage stress at 140 °C. Filled symbols are
  n-FETs in inversion; open symbols are p+/n capacitors with substrate
  injection (labelled `PFET (Accumulation)` under `Substrate Injection` in
  Wu2000 Fig. 9). First breakdown event (soft or hard). 40 to several hundred
  samples per distribution in Wu2002 (`>= 30–40` and up to `4000` in Wu2000 §2,
  p. 425). T_OX from 1.25 to 4.96 nm per Wu2002's text; Wu2000 (**[read]** in
  #683) states in §2 (p. 425) that `T_OX` is determined from a **quantum
  mechanical (QM) analysis of the C–V curves** (citing Lo et al., VLSI Symp.
  1997, p. 149) and in §3.3 (p. 429, Fig. 9) that `β` is extracted from the
  power-law area dependence of `Q_63` across three to five areas (`< 10⁻⁵ cm²`
  for thinner oxides to avoid series resistance, ~5 % error in `β`, p. 427) for
  `T_OX` from `1.65` to `4.96 nm` (the 14 points `1.63` to `4.95 nm` below; the
  leftmost `1.18 nm` marker was added in Wu2002).
- **Digitization:** the axes and the first marker are vector. The other
  markers are a 1-bit raster at about 315 dpi laid over the axes. Marker
  centres were found by image analysis on a 1200 dpi render and mapped through
  the vector tick positions. The first marker's raster position agrees with
  its vector position. Digitization uncertainty is ±0.02 nm and ±0.02 in β
  (±0.05 for the open circle in the crowded cluster at 2.6 nm). Error bars are
  read from the plot to about ±0.03. The leftmost marker plots at 1.18 nm,
  while the text gives 1.25 nm as the thinnest oxide. The plotted value is
  recorded and the difference is flagged in its row.

| T_OX (nm) | β | plotted error bar (β range) | device |
|---|---|---|---|
| 1.18 | 0.91 | 0.57–1.31 | n-FET |
| 1.63 | 1.20 | 1.09–1.31 | capacitor |
| 1.83 | 1.29 | 1.16–1.42 | n-FET |
| 1.90 | 1.17 | 1.04–1.29 | capacitor |
| 2.13 | 1.33 | 1.25–1.41 | capacitor |
| 2.18 | 1.39 | 1.28–1.49 | n-FET |
| 2.39 | 1.46 | 1.35–1.57 | capacitor |
| 2.49 | 1.62 | 1.53–1.71 | n-FET |
| 2.59 | 1.70 | 1.59–1.81 | n-FET |
| 2.63 | 1.72 | about 1.57–1.85 (overlapping bars) | capacitor |
| 2.84 | 1.81 | 1.64–2.00 | n-FET |
| 3.49 | 2.01 | 1.88–2.14 | n-FET |
| 3.99 | 2.22 | 2.10–2.32 | capacitor |
| 4.21 | 2.36 | 2.16–2.54 | n-FET |
| 4.95 | 2.71 | 2.50–2.92 | n-FET |

All values are **digitized**.

### Nicollian2007, Fig. 4.53 (SiON, TI)

- **What:** "TDDB Weibull slope vs. SiON thickness", reprinted from
  Nicollian2006. The thickness axis is **EOT** in Å. The thesis notes that the
  t_ox dependence "is not unique because both the physical thickness and
  nitrogen profiles are modified to scale EOT".
- **Conditions:** the figure's stress conditions are not stated beside it.
  The surrounding §4.8 experiments are NMOS SiON at 10⁻⁷ cm² gate area under
  positive gate (inversion) stress (Figs. 4.50–4.51: +2.2 V, 75–150 °C). The
  thesis's standard design is 4–5 stress voltages with about 50 devices each.
  The thesis states that this gives a 90% probability that β is within ±10%
  (§1.5.3). We use ±10% as the measurement uncertainty, and it is an upper-end
  reading of that statement.
- **Digitization:** the markers are vector diamonds. Centres were read from
  the PDF path coordinates and mapped through the gridlines. Digitization
  uncertainty is ±0.05 Å and ±0.005 in β. Panel (b) gives the same values for
  the points it shares with panel (a). As a cross-check, the thesis's
  Fig. 4.56 point at 9.9 Å (a0 = 2.31 Å) equals 0.26 × 9.9 / 1.113, using
  the β digitized here.

| EOT (Å) | β | EOT (Å) | β |
|---|---|---|---|
| 9.9 | 1.11 | 22.4 | 1.44 |
| 12.6 | 1.18 | 22.6 | 1.47 |
| 13.9 | 1.22 | 22.7 | 1.62 |
| 13.9 | 1.20 | 23.6 | 1.55 |
| 15.0 | 1.24 | 24.4 | 1.79 |
| 16.7 | 1.25 | 25.8 | 1.60 |
| 17.3 | 1.30 | 25.8 | 1.66 |
| 19.0 | 1.33 | 29.8 | 1.68 |
| 20.3 | 1.33 | 31.9 | 1.98 |
| | | 31.9 | 1.54 |

All values are **digitized**. Above 22 Å the scatter at one EOT (for example
1.54 and 1.98 at 31.9 Å) is larger than ±10%. The thesis does not explain
it. Different recipes at one EOT are a plausible cause, but the thesis does
not say so.

### OConnor2005 (IMEC-supplied samples, DCU)

Values stated in the text, not digitized:

- **1.11 nm EOT, β = 1.93 ± 0.13** (§3.2.2, Fig. 3.8b). Capacitors with
  active area, p+ gate, n-type substrate, area 1×10⁻⁸ cm², V_G > 0,
  constant-voltage stress at 2.5–3.0 V, about 200 samples, breakdown
  criterion "large current jump". The text gives `1/√n` = 0.07 and then
  ±0.13. How ±0.13 follows from 0.07 is not stated. The temperature is printed
  as "T=300C" in the figure legend, which could mean 30.0 °C or 300 K. It is
  recorded as printed and flagged. The dielectric is not named in the caption.
  Chapter 4 says the thesis's EOT ≈ 1.1 nm layers are SiON.
- **1.5 nm, β = 2.2** (§3.2.1, Fig. 3.7). Area 1×10⁻⁸ cm², maximum-likelihood
  fit. No uncertainty is stated. The text calls this β unexpectedly high and
  traces it, in chapter 4, to SiON and to the breakdown trigger.
- **SiON, EOT ≈ 1.1–1.45 nm: β in 1.5–2.4** across recipes (§4.3,
  Figs. 4.6–4.7). The thesis compares this with "1 to 1.5" expected for SiO2
  in that range.
- **Trigger dependence** (§4.4, Fig. 4.8): on one recipe with t_BD β = 2.2,
  β drops "in 1 single step from 2 to about 0.8" as the current step used to
  detect breakdown is lowered below about 6 µA.

Fig. 3.8 ("Our Data" squares; plot only, a scanned page): **digitized** by eye
from a 216 dpi render of the scanned page, axes calibrated on the printed
ticks. Uncertainty is ±0.1 nm and ±0.15 in β. Conditions per point are not
stated beyond the thesis's general methods.

| t_ox (nm) | β |
|---|---|
| 1.49 | 2.19 (the 1.5 nm point of Fig. 3.7) |
| 2.79 | 2.39 |
| 3.99 | 3.10 |
| 7.98 | 7.49 |

### Degraeve1995, as replotted in OConnor2005 Fig. 3.8 (SiO2, IMEC)

OConnor2005 replots "Data of Degraeve et al" (its ref. 8, Degraeve1995) with
its own data. These points are **[secondhand]** and **digitized** from the
same scanned page with the same uncertainty (±0.1 nm, ±0.15 in β). The stress
conditions are not given in OConnor2005. Degraeve1995 itself was read in #702
(2026-12-06): its slopes are of the charge to breakdown under constant-current
stress at 0.1 A/cm², for oxides of 3.4 nm (β about 2.2) and thicker, and its
Fig. 6 prints no slope-against-thickness formula. Its thinnest oxide is
3.4 nm, so the two points of the replot below that (2.18 and 2.79 nm) are not
this paper's data, and where the replot took them from is unknown; its six
thicker points agree with a by-eye reading of Fig. 6 within ±0.3. The series
therefore stays **[secondhand]**, and its conditions are known only for the
six thicker points.

| t_ox (nm) | β |
|---|---|
| 2.18 | 1.11 |
| 2.79 | 1.19 |
| 3.38 | 2.11 |
| 4.59 | 2.61 |
| 7.46 | 6.70 |
| 8.98 | 7.19 |
| 9.79 | 8.99 |
| 10.80 | 10.00 |

### Statements without a series

- Stathis2002: β "is a function of t_ox, becoming smaller as t_ox decreases
  and approaching β = 1 for t_ox ≲ 2 nm" (p. 276, citing DiMaria and Stathis
  1997, Stathis 1999, Degraeve1995). Stathis2002 also notes that an accurate β
  from a single distribution is hard to get "because of thickness variations
  and statistical uncertainty", which is why Wu used area scaling.
- Wu2002 (p. 289) and Stathis2002 both state that β is independent of stress
  voltage, temperature and polarity over a wide range. The β-vs-t_ox points
  above may therefore be compared across those conditions to first order.
  OConnor2005 Fig. 3.8b shows this at 1.11 nm over 2.5–3.0 V.

## Cell size `a0`

`a0` is a model parameter. It is not measured directly. Each value below is
tied to the model and statistic it was fitted to. A value from one model
cannot be used in another without refitting.

| Value | How it was obtained | Source | Mark |
|---|---|---|---|
| ≈ 3 nm | Percolation-model fit to the measured critical defect density N_BD against t_ox (SILC, CV stretch-out, normalised; 5×10⁻⁴ cm², room temperature). It is fitted together with a probability f ≈ 10⁻³ that a percolation path triggers destructive breakdown. The plateau below 3 nm is read as t_ox < a0 (one defect bridges the oxide). Uncertainty: not stated ("a0 ≈ 3 nm"). | Stathis2002, p. 272 and Fig. 9 | [read] |
| 1.6–1.8 nm | Fits "to the distribution of breakdown times" (Degraeve1995) "or resistances" (Alam2000). Which value comes from which fit is not separated in Stathis2002. | as reported by Stathis2002, p. 272 | Stathis2002 [read]; Degraeve1995 [read] (#702: its simulation has one sphere radius, `r = 0.45 nm`, the row below, and its text gives no size of 1.6 to 1.8 nm); Alam2000 [secondhand] |
| 0.9 nm | "percolation distance … as predicted by the percolation model", used in a trap-counting argument for 1.5 nm SiON. OConnor2005 argues that three-trap paths would need about 0.6 nm instead. | as reported by OConnor2005 §4.4, citing Degraeve1999 | [secondhand] |
| ≈ 0.4 nm (4 Å) | Cell-based relation `β = m·t_ox/a0` inverted point by point as `a0 = m·t_ox/β`, with the trap-generation power-law exponent m = 0.26 measured by the same author, applied to SiON β against EOT. a0 rises with thickness (2.3 Å at 9.9 Å EOT) and levels at about 4 Å above about 20 Å. Above 20 Å the plotted points (Nicollian and Wu series) lie between 3.5 and 4.6 Å (digitized). The thesis also explains the rise at thin EOT: breakdown there needs a mix of interface and bulk traps, so no single size can be extracted from the slope. | Nicollian2007 §4.8.4, Fig. 4.56 and text p. 158–159 | [read] |
| `2.34 nm` at `α = 1` (`1.17 nm` at `α = 0.5`), with an interfacial thickness `t_int = 1.23 nm` | Column model (cubic cells in vertical columns; breakdown when one column is fully defective). `β = α t_ox/a0` (Eq. (9)) fitted as a straight line to the measured Weibull slopes of Wu, Stathis and Han 2000. Uncertainty: not stated. A breakdown path efficiency of `1/200` is used for the critical defect density of Fig. 3. The paper calls oxides about one defect thick "an open problem" (p. 298). | Suñé2001, Eq. (9), p. 297 and Fig. 2 caption | [read] (#702) |
| `2.7 ± 0.3 nm`; `3.5 nm` | Percolation simulation: random occupation of a cubic lattice, breakdown by a cluster joining both faces. `2.7 ± 0.3 nm` is fitted to measured Weibull slopes (p. 5762). `3.5 nm` is fitted to the critical defect density over the whole thickness range once a percolation path is given a `1/2000` chance of causing breakdown (p. 5763); the plateau below 3 nm corresponds to 2000 defects in `5×10⁻⁴ cm²`. | Stathis1999, Sec. IV, pp. 5759–5763 | [read] (#702) |
| `r = 0.45 nm` (sphere radius, so `2r = 0.9 nm`) | Spheres of one radius placed at random in a `30 nm × 30 nm × t_ox` box; breakdown when overlapping spheres connect the interfaces. One radius reproduces the measured slopes of the **charge** to breakdown under constant-current stress at 0.1 A/cm² (Fig. 6), for oxides of 3.4 nm and thicker. | Degraeve1995, p. 863 and Figs. 2, 6 | [read] (#702) |

The spread is mostly in `m`. In the cell-based form, β/t_ox fixes only the
ratio a0/m. Nicollian's m ≈ 0.26–0.3 is lower than the "0.5 to 1.0 values
often reported in the literature" (Nicollian2007, p. 157). With m twice as
large, the same β data give a0 twice as large. OConnor2005 (§4.4) quotes
m = 0.5–0.7 for 1.5–2.5 nm SiO2. The ≈ 3 nm value is the outlier. It is fitted
to N_BD, not to β, and comes with an efficiency factor f ≈ 10⁻³.

**Sourced range for #7:** `a0` from about 0.4 nm to about 3.5 nm, with the model
of each value as in the table. For a cell-based percolation core that is
compared with β(t_ox), the relevant values are the β-fitted ones, now 0.4 to
3.0 nm (0.4 nm comes with `m` = 0.26; 2.34 nm and 2.7 ± 0.3 nm come from the
column model and from a percolation simulation, Suñé2001 and Stathis1999,
without a trap-generation exponent in the fit). There a0 must be set together with the defect-generation
exponent, or the comparison must be made at fixed `t_ox/a0` as the roadmap's
done-when states.

## Consensus and spread

1. **Trend:** β rises with t_ox in every series, SiO2 and SiON, from β ≈ 1 at
   1–2 nm to β ≈ 10 at about 11 nm (Degraeve, replotted).
2. **Straight-line slopes (derived here, unweighted least squares on the
   digitized points above, not literature values):**
   - Wu2002, all 15 points, 1.2–5.0 nm: dβ/dt_ox ≈ 0.47 /nm, intercept
     ≈ 0.39. The line reaches β = 0 near t_ox ≈ −0.8 nm. This offset is
     consistent with the "interfacial layer" offset T_int that Wu2002
     (p. 289) introduces for Fig. 3, for which it gives no value.
   - Degraeve1995 as replotted, 2.2–10.8 nm: ≈ 1.05 /nm, intercept ≈ −1.6.
   - Nicollian2007 SiON, EOT < 21 Å: ≈ 0.22 /nm, intercept ≈ 0.9.
   The slopes differ by about a factor of two between SiO2 series. The
   Degraeve series covers thicker oxides, where the relation is not linear in
   the Wu window. SiON is flatter still.
3. **Spread at fixed thickness:** around 2.2–2.8 nm, Wu's SiO2 points
   (β ≈ 1.4–1.8) lie above Degraeve's replotted points (β ≈ 1.1–1.2). The
   systematic differences between them (statistic, breakdown trigger,
   temperature, how t_ox is defined) are larger than the quoted statistical
   errors.
4. **Near the thin limit** the sources disagree on how fast β approaches 1:
   Stathis2002 says β → 1 for t_ox ≲ 2 nm. Wu's 1.8–1.9 nm points are at
   1.2–1.3, and its 1.18 nm point is 0.9 ± 0.4. SiON stays above 1 down to
   1.0 nm EOT (Nicollian).

## Regimes that bend the low-tail extrapolation

Consumer: `frenkel::stats::low_tail::regime_warnings` (#352, clause 3 of
#342). Each row is a regime in which this note's series bend away from a
single smooth `β(t_ox)` trend, so extrapolating one fitted Weibull to a low
percentile is least reliable. The thresholds are the code's constants and are
read off the rows above. Wu, Stathis and Han 2000 and Wu and Suñé 2005 were
read in #683 and supplied no threshold: none of these constants is taken from
them.

| Code | Condition | Why it bends | Source in this note |
|---|---|---|---|
| `thin-oxide` | `t_ox < 2 nm` | β approaches 1 and the sources disagree on how fast: Wu's 1.18 nm point is 0.9 ± 0.4, SiON stays above 1 | Wu2002 Fig. 2; Stathis2002 p. 276; "Consensus and spread" item 4 |
| `thick-oxide` | `t_ox > 10.8 nm` | beyond every measured series (largest point 10.80 nm, Degraeve1995 replotted); thick-oxide β reported from below 2 to above 10 | Degraeve1995 [secondhand]; Cheung2022; "Gaps" |
| `multilayer-stack` | 2 or more layers | thickness is an equivalent thickness; the dependence "is not unique because both the physical thickness and nitrogen profiles are modified" | Nicollian2007 Fig. 4.53 text |
| `beta-below-measured` | `β̂ < 1` | below every series; breakdown trigger and mixed populations move β by a factor of about 2.5 | Wu2002 Fig. 2; OConnor2005 §4.4 |
| `beta-above-measured` | `β̂ > 10` | above every series (largest digitized 10.00 at 10.80 nm) | Degraeve1995 [secondhand] |

## Gaps

- **Primary SiO2 tables.** No source read here tabulates β against t_ox.
  Every series is digitized. Degraeve1995, Stathis 1999 and Suñé 2001 were
  read in #702: the first plots its series (Fig. 6) for oxides of 3.4 nm and
  thicker only, under constant-current stress, and the other two give `a0`
  fits, not a series. Degraeve 1998 is paywalled and stays [unchecked], so
  the part of the replotted Degraeve series below 3.4 nm has no read source.
  Wu, Stathis and Han 2000 was read in #683 and is cited here for sample
  sizes and the `T_OX` method; no β-against-`t_ox` table is taken from it.
- **Thickness definition.** Wu2002 does not state how T_OX was measured.
  Nicollian uses EOT for SiON. OConnor2005 mixes nm (SiO2) and EOT (SiON).
  Physical against electrical thickness can differ by several Å at 1–2 nm.
- **Thick oxides (> 11 nm).** No measured series was read. Cheung2022 states
  that "literature reported β values for thick oxides range from less than 2
  to more than 10", which is below what a percolation model gives, and
  attributes this to pre-existing defects. Its own β values are from
  simulation and are not recorded as data.
- **High-k.** Not covered; out of scope per the issue. OConnor2005 ch. 5
  discusses Weibull slopes of high-k stacks and is a pointer.
- **`a0` uncertainty.** None of the sources gives a confidence interval on
  `a0`. The range above is a spread across models, not a statistical error.
- **Breakdown trigger.** Few sources record the detection criterion next to
  β. OConnor2005 shows that it can change β by a factor of about 2.5.
