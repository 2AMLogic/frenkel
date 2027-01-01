# Literature note: measured time to breakdown of ultra-thin SiO2

Status: written for issue #343 (M2 and M11 clause (c), `docs/roadmap.md`).
Citation marks follow `CONTRIBUTING.md`. Searched 2026-11-10; the search was
bounded (web search plus fetching the candidates), not exhaustive.

**The independent validation is still open (2027-01-01).** The restricted
[Wu 2002 calibration](../validation/sio2-calibration.md) reproduces times at three
held-out voltages within 0.14 decades. All 17 Wu points and the 2005
replot come from one IBM database. Two pulse studies reach sub-millisecond
times on thin gate dielectrics, but neither supplies a comparable second
SiO2 series. `LAMBDA_REF` stays `assumed` and
`SampleResult::time_calibrated` stays false.

## Sources checked

| Source | Mark | What it offers | Reuse terms | Verdict |
|---|---|---|---|---|
| Gasparri, Bernardoni, Del Croce and Baschirotto, "Ultra-thin oxide breakdown for OTP development in power technologies", *Elektrotechnik und Informationstechnik* 138(1), 44–47 (2021), doi:10.1007/s00502-020-00838-1 | [read] (#683) | Despite the title, studies **only `t_ox = 7.7 nm`** (`A = 9.2 µm²`, 350 nm CMOS OTP, S/D shorted, gate pulses `V_G = 13` to `16 V`, `E_ox ≈ 16.9` to `20.8 MV/cm`; §1 p. 44, §4 p. 46). Single 13 V trace: `I ≈ 50 µA`, `T_BD = 30 ms` (Fig. 3, pp. 45–46). FN fit Eq. (7): `A = 3.5 × 10⁻³ A/V²`, `B = 3.8 × 10¹⁰ V/m` (Fig. 4 left). `T_BD` fits Eq. (8) over `13` to `16 V` (`~10⁻⁴` to `10⁰ s`, Fig. 4 right): E model `1.2e11 s`, `G / t_ox = 2.22 V⁻¹`; 1/E model `2.4e-17 s`, `F · t_ox = 460 V`; power law `K = 2.3e34`, voltage exponent `β = 32` | CC BY 4.0 (stated on p. 46) | Not usable for #343: `t_ox = 7.7 nm` is outside 1.5–3 nm, and no Weibull slope, sample size, percentile definition, temperature or polarity is stated |
| Wu and Suñé, "Power-law voltage acceleration: a key element for ultra-thin gate oxide reliability", *Microelectron. Reliab.* 45(12), 1809–1834 (2005), doi:10.1016/j.microrel.2005.04.004 | [read] (#683) | Full 26-page review of CVS `T_63` and `Q_63` on 1.0–7.0 nm CMOS SiO2 (`10⁻⁸` to `10⁻² cm²`, `30` to `200 °C`, ~40 to hundreds of samples per `T_63`). Plots `2.67 nm` `p+`-poly/`n`-Si `T_63(V_G)` across four areas at `140 °C` (`3.2–5.4 V`, `10¹–10⁷ s`, Fig. 10 p. 1817) and `30–200 °C` (`3.4–5.8 V`, down to `~0.1–1 s`, Figs. 15–16 p. 1820); `β = (T_INT + T_OX) / a_0` with `a_0 = 1.83 nm, T_INT = 0.37 nm` (Eq. (4), Fig. 3 p. 1813); `n ≈ 44` across 1.2–5.0 nm (Figs. 11–13); polarity unified via anode `E_MAX` (`N_Poly = 10²⁰ cm⁻³`, `λ = 1.5 nm`, Eqs. (8)–(13), Fig. 22); `f(E_MAX) ∝ E_MAX^38` saturating above an `E_MAX ≈ 5–6 eV` direct-excitation threshold (Fig. 25 p. 1827) | All rights reserved (Elsevier) | Plots only (no numerical tables of `T_63` or raw per-device times), and shortest times are `~0.1–1 s` (no sub-ms regime). Answers the high-voltage power-law limit and area/polarity questions below |
| E. Y. Wu, A. Vayshenker, E. Nowak, J. Suñé, R.-P. Vollertsen, W. Lai and D. Harmon, "Experimental evidence of `T_BD` power-law for voltage dependence of oxide breakdown in ultrathin gate oxides", *IEEE Trans. Electron Devices* 49(12), 2244–2253 (2002), doi:10.1109/TED.2002.805606 (was ResearchGate record 3065006) | [read] (#702: second reader against the first reader's notes on #289) | Constant-voltage stress at `140 °C` on capacitors, nFETs and pFETs of `t_ox` 1.2 to 5.0 nm; breakdown is the first event, soft or hard (§II, p. 2245). Stress windows "`∼10` to `10^5 s`" at wafer level and "`∼10^5` to `10^7 s`" on bonded modules. Every `T_63` is plotted and none is tabulated. Figs. 1–2: the thickness series on nFETs in inversion at `6.2 × 10⁻⁴ cm²` (Fig. 2: `2.3` to `5.0 nm`, from about `3.0–3.8 V` to `5.3–6.5 V`; its axes run `1` to `7 V` against `10^0` to `10^12 s`). Figs. 4–5: the `2.67 nm` four-area set (`10⁻²` to `10⁻⁸ cm²`, `3.45–5.0 V`), shifted with `β = 1.64` (p. 2246). Fig. 8: long-term stress of more than half a year at `2.45 nm` and `1.7 nm`, with local `γ` of 11.2 and 14.0 `V⁻¹` and of 15.2 and 18.6 `V⁻¹` (±0.6) and a mean exponent `44 ± 3` (p. 2248). Eq. (1): `T_BD ∝ A^(−1/β)` | Closed journal | Not an independent dataset: the 2005 review re-plots the same database (its Figs. 8–13 are this paper's Figs. 1, 10, 4, 3, 8 and 9), so counting both would double-count one set. No sub-millisecond and no hard-breakdown-only data: the lowest plotted `T_63` are a few seconds (`2.3 nm` at `3.8 V`, `2.5 nm` at about `4.0 V`). |
| A. Ille et al., "Reliability Aspects of Gate Oxide under ESD Pulse Stress", EOS/ESD Symposium, 340–349 (2007), [doi:10.1109/EOSESD.2007.4401771](https://doi.org/10.1109/EOSESD.2007.4401771) | [read] | Fig. 2 plots area-normalized `T_63` for nFETs in inversion | IEEE, numbers only | Composition, sample origin and area correction unresolved |
| J. Wu and E. Rosenbaum, "Gate Oxide Reliability Under ESD-Like Pulse Stress", *IEEE Trans. Electron Devices* 51(8), 1528–1532 (2004), [doi:10.1109/TED.2004.834683](https://doi.org/10.1109/TED.2004.834683) | [read] | Corrected reprint, Fig. 1 plots nominal hard-breakdown times against inverse oxide field | IEEE, numbers only | Uncertain field for the thin devices and no identified `T_63` |
| Y.-M. Lee, Y. Wu and G. Lucovsky, "Breakdown and reliability of p-MOS devices with stacked RPECVD oxide/nitride gate dielectric under constant voltage stress", *Microelectron. Reliab.* 44, 207–212 (2004), [doi:10.1016/j.microrel.2003.07.002](https://doi.org/10.1016/j.microrel.2003.07.002) | [read] | Figs. 2 and 4 give time distributions for hard breakdown | Elsevier, numbers only | Different dielectric stack |
| E. Y. Wu et al., "Interplay of voltage and temperature acceleration of oxide breakdown for ultra-thin oxides", *Solid-State Electron.* 46(11), 1787–1798 (2002), doi:10.1016/S0038-1101(02)00151-X (was ResearchGate record 222403210) | [unchecked] | Bibliographic details identified from Wu and Suñé 2005 ref. [67] | Closed journal | Not in `~/share/papers/`; listed on #289 |
| "Time dependent breakdown of ultrathin gate oxide" (ResearchGate record 3064069) | [unchecked] | Title only | Not fetched | Listed for #289 |
| Patents US 7982285, US 7323761 (antifuse with heating element) | [abstract] | Search snippet says time to breakdown and breakdown voltage are plotted for 7.3, 4.1 and 2.8 nm oxides, with a 4.7 V programming voltage | Patent text; figure data not extracted | Not taken: a patent figure is not a citable dataset, and nothing was read |
| Sources already rejected in `tddb-time-datasets.md` (Nicollian2007, Qian2024, Costa2006, O Driscoll 2004, Pompl and Röhner 2005, Nelson) | as there | No usable times | as there | Not repeated here |

Two further searches (antifuse programming time against voltage; open
thesis or arXiv with `t63` against gate voltage at about 2 nm) found no open
source with a table of times at millisecond or shorter pulse widths.

## Short-pulse evidence

### Ille et al. 2007, Fig. 2 (p. 341) [read]

The [nine grey squares](../validation/sio2-calibration.md#9-independent-validation-review)
span about 93 s to 110 ns for **2.65 nm physical thickness**, nFET inversion
at 25 °C. Section II reports constant-voltage stress and at least 35 samples
per voltage. The paper gives no per-device times, censoring information,
pointwise counts or uncertainty intervals for this series.

- **Material and independence.** Sections II and VI discuss SiO2 and
  oxynitrides collectively (pp. 342, 348). Neither specifies the composition
  or nitrogen content of the 2.65 nm film. The authors cite earlier work
  for the setup (ref. 1). The small transistors and temperature differ from
  the Wu capacitor experiment. The IBM co-authorship and CMOS
  Bulk Alliance acknowledgement (pp. 340, 349) establish neither sample reuse
  nor independent fabrication. No wafer or lot origin is given for this series.
- **Area.** The graph specifies a **normalized 1.2 µm²** (`1.2 × 10⁻⁸ cm²`).
  It omits the original areas and the scaling exponent. The 80 µm² in Fig. 11
  belongs to the leakage experiment. Fig. 19 illustrates Weibull slopes on
  an arbitrary time axis for other thicknesses. Neither supplies the missing
  normalization or a fitted 2.65 nm slope.
- **Endpoint.** Section III (pp. 342–343) says the 100 ns measurement can miss
  the first soft event and detect a later, harder state. The authors resolve
  no significant soft-to-hard delay in their nFET tests and report hard
  failure for small nFETs under ESD (§VI). Fig. 2 gives no pointwise mode
  or trigger. The long and short measurements cannot certify a uniform
  first-event or hard-only endpoint. Fig. 6 demonstrates the sensitivity to
  this choice on pFETs.

### J. Wu and Rosenbaum 2004, Fig. 1 (p. 1529) [read]

The corrected reprint describes thermally grown oxide annealed in `NO₂`
(as printed), `p+` poly on n-well, positive gate bias in accumulation.
Sections II–III define failure by a 10% current increase between successive
samples, with a coincident voltage drop and hard breakdown observed. The
authors report nominal times without a percentile, device counts, censoring,
Weibull slope or numerical ambient test temperature.

- **Panel (a)** reuses J. Wu, Juliano and Rosenbaum's 2000 experiment
  ([secondhand] via ref. 6), distinct from E. Y. Wu et al. 2002 (ref. 15).
  The caption gives `10⁻⁴ cm²` for the 2.2, 3.7 and 4.7 nm devices. The authors
  flag large series resistance and uncertain field. Equation (1) accounts
  for flat-band, silicon and series drops. Multiplying the plotted field by
  thickness gives oxide voltage alone and cannot recover the gate stresses.
- **Panel (b)** uses the new low-resistance layout, `5 × 10⁻⁵ cm²` and
  **3.5 nm** (§II and caption), outside the 1.5–3 nm target. The caption
  attributes a change in time prefactor to process damage. The two panels
  cannot be pooled to repair the missing thin-device inputs.

### Material check on Lee et al. 2004 [read]

Figures 2 and 4 (pp. 209–210) show resolvable hard-breakdown distributions
for substrate injection into `p+`-poly/n-Si capacitors of `10⁻⁴ cm²`. Fig. 2
covers 3.5–3.8 V at 25 °C and Fig. 4 covers 25, 75 and 125 °C at 3.5 V.
The authors report 15 samples per `T_63` (§2), give no censoring information
and report a direct Weibull fit of β ≈ 1.9 (Fig. 2, §3). Their 2.07 nm
is **equivalent oxide thickness** for a deposited oxide/nitride bilayer.
This slope cannot stand in for a physical SiO2 layer or a uniform SiON film.

## Answers to the acceptance criteria

- **Time at sub-millisecond pulse widths** (criterion 2). The Ille 2.65 nm
  series reaches this regime, as do the 2.2 nm hard-breakdown measurements
  of J. Wu and Rosenbaum. The [validation review](../validation/sio2-calibration.md#9-independent-validation-review)
  records their different observables and uncertainties. The 7.7 nm Gasparri
  oxide remains outside scope, and E. Y. Wu's Fig. 4 stops near 7 s.
- **Does the power law hold at sub-millisecond voltages** (criterion 5)?
  Ille et al. (§II, Fig. 2, [read]) fit the inversion data with voltage
  exponents near 48 below about 5 V and 30 above. J. Wu and Rosenbaum
  (§III, [read]) favor `exp(C₂/E_ox)` in high-field accumulation. Different
  stress variables, injection conditions and endpoints preclude choosing
  a universal law from those fits. Neither supports extending a fixed
  `n = 44` through the pulse regime.

  Wu and Suñé 2005 (§7.2, Fig. 25, p. 1827, [read]) discuss electron energy.
  In their model `T_BD = q T_OX N_BD / (J(V_G, T_OX) f(E_MAX))` (Eq. (15), p.
  1828), `f(E_MAX) ∝ E_MAX^38` holds only in the sub-threshold regime below an
  **`E_MAX ≈ 5–6 eV` threshold** (direct electronic excitation of Si–H bonds),
  above which `f(E_MAX)` saturates to an energy-independent plateau (Fig. 25
  inset); above `5–6 eV` only the tunnelling-current factor `J(V_G, T_OX)`
  continues to accelerate `T_BD`, so the `n ≈ 44` `T_BD` power law cannot be
  extrapolated unchanged above `E_MAX ≈ 5–6 eV`. Below `5.8 V` on `2.67 nm`
  (down to `~0.1–1 s`, Fig. 16 p. 1820), the transition from direct tunnelling
  (`V_G < 4.6 V`) to FN (`V_G > 4.6 V`) stays smooth. The existing `VALIDITY`
  (`1.9` to `6.0 V`, Wu 2002) is unchanged.
- **Area and polarity transferability** (criterion 7): **answered by Wu and
  Suñé 2005 (§3, §6, [read]).**
  - *Area:* `T_63` scales across six decades (`10⁻⁸` to `10⁻² cm²`) by
    Poisson weakest-link scaling `T_BD(A_1) = T_BD(A_2) (A_2 / A_1)^(1 / β)`
    (Eq. (3), p. 1810; Fig. 10(b), p. 1817), with `β = (T_INT + T_OX) / a_0`
    (`a_0 = 1.83 nm, T_INT = 0.37 nm`, Eq. (4), Fig. 3) independent of voltage
    and temperature up to `200 °C` (Fig. 4, p. 1813), provided test areas stay
    small enough to avoid series-resistance voltage drop (§2, p. 1812).
  - *Polarity and gate doping:* at equal `|V_G|`, `Q_BD` in `n+`-poly NFET
    inversion exceeds NFET accumulation and `p+`-poly PFET accumulation by
    about `20×`, while `T_BD` crosses over with thickness because DT and FN
    currents differ differently between inversion and accumulation (§6, Figs.
    18–20, pp. 1822–1823). Replacing `|V_G|` by the maximum electron energy at
    the anode relative to the lowest empty anode band (`E_MAX = V_G` in
    accumulation into a `p`-type anode where valence-band states are empty;
    `E_MAX = V_G − V_Poly` in NFET inversion into an `n+`-poly anode, Eqs.
    (8)–(13), `N_Poly = 10²⁰ cm⁻³`, dispersive `λ = 1.5 nm`) collapses NFET
    inversion, NFET accumulation and PFET accumulation from `1.9` to `7.0 nm`
    onto one `Q_BD(E_MAX)` curve at `140 °C` (Fig. 22, p. 1824). Thus `λ_ref`
    in a `|V_G|`-only power law is **not** transferable between `n`-type and
    `p`-type anodes without the `~1 eV` anode-band offset and poly-depletion
    shift.

## Digitized `T_63` of Wu et al. 2002, Fig. 4 (2026-12-21)

Wu et al. 2002 (*IEEE TED* 49, 2244, **[read]**), Fig. 4, p. 2246: `T_BD` at
63 % against `V_G` for `p+`-poly / SiO2 / `n`-Si capacitors of `2.67 nm` at
`140 °C`, four areas, constant-voltage stress, first breakdown soft or hard
(section II). Every `T_63` comes from "at least 40 samples, and some with as
many as hundreds"; its error bar is "comparable to the size of symbols
plotted"; no raw times or censoring are available. The values below are
**digitized** from the embedded 1-bit figure by
`scripts/sio2-wu2002-fig4-extract.py` (native 1720 × 1112 px; axes from the
frame ticks, labels read at 1 px: `10^0` to `10^10 s`, `2.5` to `5.5 V`;
symbols classified by their corners and the legend, with the ambiguous filled
symbol at 4.4 V in panel (b) matched to its square counterpart in panel (a)).
The two coordinate readings, panel (a) semi-log and panel (b) log–log, agree to
0.035 decades at worst and 0.009 on average; one pixel is 0.011 decades.
The caption's vertical lines at `3.0` and `3.5 V` fall on the second and
third voltage ticks, and every symbol lies within 0.009 V of a round voltage,
which checks the axis reading a second way.

| Area (cm²) | Symbol | `V_G` (V) | `log10 T_63` (s), mean of both panels | `T_63` (s) |
|---|---|---|---|---|
| `10⁻²` | filled circle | 3.45, 3.60, 3.80, 4.00 | 4.287, 3.311, 2.415, 1.485 | 1.94e4, 2.05e3, 260, 30.6 |
| `10⁻⁴` | open circle | 3.60, 3.80, 4.00, 4.20 | 4.656, 3.549, 2.445, 1.609 | 4.53e4, 3.54e3, 278, 40.6 |
| `2.5 × 10⁻⁷` | filled square | 4.00, 4.20, 4.40, 4.60 | 4.071, 3.114, 2.267, 1.431 | 1.18e4, 1.30e3, 185, 27.0 |
| `10⁻⁸` | open square | 4.20, 4.40, 4.60, 4.80, 5.00 | 4.068, 3.120, 2.253, 1.526, 0.843 | 1.17e4, 1.32e3, 179, 33.6, 6.97 |

Directly reported by the paper: the conditions, `β = 1.64` (from area scaling,
"error bars ... very large"), `n = 44`. Digitized: the 17 times above.
Derived: the local slopes between neighbours, 38 to 53 (mean about 44), and
the spacings between series at a shared voltage (0.96 to 1.35 decades for
`10⁻²` against `10⁻⁴`; 0.82 to 0.95 for `2.5 × 10⁻⁷` against `10⁻⁸`), which
bracket the 1.22 and 0.85 that `β = 1.64` predicts. Reuse terms: closed
journal; only the numbers read off the figure are recorded.

The shortest digitized time is `7 s`; nothing here reaches the sub-millisecond
regime, and the lines drawn beyond the symbols are the paper's
extrapolations, not measurements, and were not read.

## Next steps

1. Collect the remaining missing sources on #289: O. Gasparri, PhD thesis,
   Univ. Milano-Bicocca (2022), `hdl:10281/349760` (`2.2 nm` µs–ms section
   3.3.2); R.-P. Vollertsen and E. Y. Wu, *Microelectron. Reliab.* 44, 909
   (2004), `doi:10.1016/j.microrel.2004.02.005` (`t_63` of `1.6–10 nm` gate
   oxides); E. Y. Wu et al., *Solid-State Electron.* 46, 1787 (2002),
   `doi:10.1016/S0038-1101(02)00151-X`; and S. Lombardo, J. H. Stathis and
   B. P. Linder, *Phys. Rev. Lett.* 90, 167601 (2003),
   `doi:10.1103/PhysRevLett.90.167601` (fast breakdown transients).
   Wu et al. 2002, *IEEE Trans. Electron Devices* 49, 2244
   (`10.1109/TED.2002.805606`), was checked in #702 and is the same dataset
   as the 2005 review.
2. Done for Fig. 4 on 2026-12-21 (#343): provenance rows for the 17 digitized
   times, a fit of the time scale on two points of the `10⁻⁸ cm²` series and a
   held-out check of the other three, within 0.14 decades
   (`docs/validation/sio2-calibration.md`). Still to do when a source with
   per-device times, β, area, polarity and sample size is read: the
   censored-Weibull likelihood of `docs/design/m11-calibration.md` section 1,
   a slope fitted to a distribution rather than to area scaling, and an
   out-of-sample check on data not from this database. The fitted time scale
   of the Fig. 4 study does not transfer to the other three areas through the
   two-layer lattice (0.17 to 0.65 decades over-predicted), so a cell size or
   layer count whose simulated slope meets a measured slope is needed first.
3. Two independent datasets over at least three decades of time are still
   needed before any preset can claim `time_calibrated`.
