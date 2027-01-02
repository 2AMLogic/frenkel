# Validation: pre-breakdown leakage magnitude and read-bias resistance (M4)

Status: issue #360, **partly met**. Code under test: the direct-tunnelling
channel and `StackIv` (`crates/frenkel/src/conduction/`). Test:
`crates/frenkel/tests/conduction_leakage_magnitude.rs`; every number in the
tables below is printed or bounded by that file.

| Acceptance line of #360 | Result |
|---|---|
| Intact SiO2 `J(V)` at two thicknesses against a read measured curve | **Partly met.** Only the 2.91 nm fit curve spans four decades (4.24). At 0.55 V the model predicts 8.95 times the measured current. The other 146 points, including all three held-out thicknesses, are within a factor of four (section 3) |
| One deposited high-k film | **Compared with a large error.** With read HfO2 parameters the channel is about 2.4 to 5.4 decades above the measurement. One fitted mass brings gate injection within a factor of four and leaves substrate injection 2.11 to 4.13 decades high (section 4) |
| SILC magnitude at a stated stress | **Not compared.** The read source plots measured curves at stated fluences (1.15, 2 and 2.2 C/cm²), not digitized here; it gives no independent defect density, so the absolute magnitude cannot be calibrated (section 5) |
| Area and perimeter terms | No read source reports a perimeter term; none is in the code (section 6) |
| `R_read` for intact, stressed and broken-down films | Built in #378 (section 7) |
| Design note §9, questions 2, 3 and 5 | Section 8 |

## 1. Sources

These three were read in full for this issue; none is simulator output.
Only measured points are taken from them. (The two papers read for the
stress-induced current are in section 5.)

- **Lo et al. 1997.** S.-H. Lo, D. A. Buchanan, Y. Taur and W. Wang,
  "Quantum-mechanical modeling of electron tunneling current from the
  inversion layer of ultra-thin-oxide nMOSFET's," *IEEE Electron Device
  Lett.* 18(5), 209–211 (1997), doi:10.1109/55.568766. Fig. 2 (p. 210):
  measured (solid dots) and simulated (lines) gate current density against
  gate voltage of four n+-gate nMOSFETs in inversion, oxide thicknesses 29.1
  to 36.1 angstrom extracted from capacitance with a quantum-mechanical
  correction; axes 0 to 3 V and 10⁻⁸ to 10⁴ A/cm². The curves are labelled
  29, 32, 35 and 36. The paper takes the Si/SiO2 barrier as 3.15 eV, a
  Franz-type dispersion with a band-edge mass of 0.55 m0, and neglects the
  image force. **Not stated:** device area, measurement temperature,
  channel and gate doping.
- **Xu et al. 2002.** Z. Xu, M. Houssa, S. De Gendt and M. Heyns, "Polarity
  effect on the temperature dependence of leakage current through HfO2/SiO2
  gate dielectric stacks," *Appl. Phys. Lett.* 80(11), 1975–1977 (2002),
  doi:10.1063/1.1435411. TiN gate on 4 nm HfO2 (atomic-layer deposited) on
  1 nm thermal SiO2 on (100) silicon, n- and p-type, 1 to 5 Ω·cm; capacitors
  of 200 × 100 µm²; equivalent oxide thickness "around 1.61 nm"; 25 to
  150 °C in nitrogen; both polarities measured in accumulation. Fig. 1
  (p. 1976): gate leakage at 25 °C (solid squares) and 125 °C (open
  triangles), (a) n-type substrate at positive gate voltage (electrons
  injected from the substrate) and (b) p-type substrate at negative gate
  voltage (electrons injected from the gate). The paper reports a weak
  temperature dependence below about +1 V and a strong one above, which it
  reads as tunnelling giving way to Frenkel–Poole hopping through traps 0.5
  to 0.8 eV below the HfO2 conduction band; under gate injection the current
  goes as `exp(−0.0606 eV / kT)` between −1 and −3 V. It prints no fitted
  barrier, mass or trap density.
- **Zhu et al. 2002.** W. J. Zhu, T.-P. Ma, T. Tamagawa, J. Kim and Y. Di,
  "Current transport in metal/hafnium oxide/silicon structure," *IEEE
  Electron Device Lett.* 23(2), 97–99 (2002), doi:10.1109/55.981318.
  Jet-vapor-deposited HfO2 with Pt or Al gates: HfO2/Si conduction-band
  offset 1.13 ± 0.13 eV, Pt/HfO2 barrier 2.48 eV, Al/HfO2 1.28 eV, electron
  tunnelling mass 0.1 m0, permittivity about 25, trap level 1.5 ± 0.1 eV
  for Frenkel–Poole conduction under gate injection. Its curves are given
  for an equivalent oxide thickness (1.63 nm in Figs. 1 and 2) and **no
  physical film thickness is printed**, so the field in the film is not
  known and no curve of it is compared. It supplies the HfO2 parameters of
  section 4.

Still **not compared**, for the reasons already recorded: Lenzlinger and
Snow 1969 (doi:10.1063/1.1657043, [read] in #683) has 64 to 500 nm oxides
in pure Fowler–Nordheim conduction, and Schuegraf and Hu 1994
(doi:10.1109/16.285029, [read] in #702) prints no barrier, temperature or
area for its Fig. 11. Fig. 11 of the latter covers 2.5 to 7.6 nm and is the
candidate for a second SiO2 thickness spanning four decades. It is a
full-page scan and was not digitized here.

## 2. Digitization

Both figures are 1-bit bitmaps embedded in the publisher's PDF; the points
are read from the native pixels by `scripts/conduction-lo1997-fig2-extract.py`
and `scripts/conduction-xu2002-fig1-extract.py` (axes by least squares on
the tick marks, filled symbols by erosion, open symbols by their enclosed
white area; details in each script). The results are
`conduction-leakage-lo1997.csv` (167 rows) and `conduction-leakage-xu2002.csv`
(315 rows) in this directory, with the pixel position and a flag for every
point. The PDFs and bitmaps are not in the repository.

| Figure | Scale | Largest tick residual | Estimated error of a point |
|---|---|---|---|
| Lo Fig. 2 | 61.81 px/decade, 252.3 px/V | 0.71 px, 1.05 px | ±0.03 decade; the points sit within 0.01 V of a 0.05 V grid |
| Xu Fig. 1(a) | 34.64 px/decade, 106.3 px/V | 0.40 px | ±0.05 decade, ±0.02 V |
| Xu Fig. 1(b) | 42.00 px/decade, 105.7 px/V | 0.40 px | ±0.04 decade, ±0.02 V |

The error of a point is an estimate from the symbol size (about 10 px) and
the calibration residual, not a measured quantity. Only rows flagged `ok`
are compared. The extractor flags tracked points as `floor` below
3 × 10⁻⁸ A/cm² in Lo's figure, where the curves flatten onto a common
level, and below 10⁻⁸ A/cm² (2 pA on the capacitor) in Xu's.

Lo's 29 angstrom curve has extra dots at low bias. Tracking selects the
nearest dot within 8 px of the extrapolated position. A separate check
looks for a second series within 45 px below the tracked dot at the same
voltage. If an unassigned dot also clears the **same current floor**, the
figure does not identify which series to use, so both are excluded
(`double` and `double-second`). This happens at 0.60 and 0.65 V.
At **0.55 V** the tracked dot (7.074 × 10⁻⁸ A/cm²) is 5.1 px from the
prediction. The unassigned dot (1.686 × 10⁻⁸ A/cm²) is 43.6 px away and
below the floor. Only the tracked dot enters the CSV and the fit.

One check of the Xu digitization against the paper's text: at −1.5 V the
digitized current rises by a factor 1.6 from 25 to 125 °C, and the paper's
`exp(−0.0606 eV / kT)` gives 1.8.

## 3. SiO2, 2.9 to 3.6 nm (Lo et al. 1997)

**Model.** One SiO2 layer, permittivity 3.9, barrier 3.15 eV (the paper's
value), direct tunnelling only (Tsu–Esaki supply, parabolic one-band WKB,
`docs/design/m4-conduction.md` §2.2), 300 K (**assumed**: the paper does
not state the temperature). The oxide voltage is taken equal to the gate
voltage: for an n+ gate over p-type silicon in inversion the flat-band
voltage and the surface potential are each about 1 V and cancel to within
0.1 V. Polysilicon depletion is not modelled. The electrode is the
reference metal of the other M4 tests (Fermi energy 5 eV, transverse mass
m0, both **assumed**), not a quantized inversion layer.

**Fit.** Minimizing the rms of `log10(J_model / J_measured)` over all 47
points retained on the 29.1 angstrom curve gives **0.460 m0** on a grid of
0.005 m0, with an rms residual of 0.256 decade. This mass depends on the
reduced model and its assumed electrode. The paper uses 0.55 m0 with a
Franz-type dispersion. With a Fermi energy of 0.2 eV the best value here
is 0.430 m0, and with 0.1 eV and a transverse mass of 0.19 m0 it is
0.365 m0.

**Residuals**, `log10(J_model / J_measured)`, in decades:

| Curve | Thickness | Role | Points | `V_G` (V) | Decades measured | Mean | Lowest | Highest |
|---|---|---|---|---|---|---|---|---|
| 29 | 2.91 nm (printed) | **fit** | 47 | 0.55 to 2.95 | 4.24 | −0.02 | −0.26 (1.60 V) | +0.95 (0.55 V) |
| 32 | 3.2 nm (label) | held out | 43 | 0.85 to 2.95 | 3.25 | +0.02 | −0.18 (1.55 V) | +0.48 (2.95 V) |
| 35 | 3.5 nm (label) | held out | 31 | 1.45 to 2.95 | 2.33 | −0.21 | −0.46 (1.60 V) | +0.25 (2.95 V) |
| 36 | 3.61 nm (printed) | **held out** | 26 | 1.70 to 2.95 | 1.98 | −0.21 | −0.49 (1.75 V) | +0.22 (2.95 V) |

**The fit misses at 0.55 V.** The model predicts 8.95 times the measured
current there. The other 46 fit points are within 0.51 decade and all 100
held-out points are within 0.49 decade, so only those 146 comparisons
meet the factor-of-four bound. The two middle devices have only two-digit
thickness labels. Half a unit of the last digit (0.5 angstrom) moves the
model by 0.23 decade, so their residuals test the model no more closely
than that.

**Limits of this result.**

- *Span.* Only the fit curve spans four decades. Its 4.24 decades include
  the 0.55 V point across the gap at 0.60 and 0.65 V. The contiguous
  points from 0.70 V span 3.59 decades. The three held-out curves span
  1.98 to 3.25 decades each, so #360 still needs a second thickness with
  four decades of data. All four curves together span 4.6 decades
  (3.0 × 10⁻⁸ to 1.2 × 10⁻³ A/cm²).
- *Regime.* All points are at `V_G` below the 3.15 eV barrier, so this is
  direct tunnelling throughout; the crossover to Fowler–Nordheim is not
  reached by these data.
- *Shape.* On every curve the residual is lowest between 1.55 and 1.75 V
  and highest at an end of the range. A one-band parabolic barrier with
  a fixed mass bends differently from the measurement.
- *Temperature and area.* One assumed temperature and no stated area: this
  is `J(V)`, not `J(V, T)`.
- *Silicon electrode.* The same film with the semiconductor electrode of
  `StackIv::with_semiconductor` (p-type, 5 × 10²³ m⁻³, gate work function
  equal to the silicon electron affinity; all **assumed**) gives **exactly
  zero** electron current below about 1.1 V, where the measurement reads
  3 × 10⁻⁷ A/cm² at 0.7 V: the profile is driven by `V − ψ_s`, which is
  negative there (the stated limit of #520). From 1.2 V that path is 0.03
  to 1.20 decades below the measurement (36 points, mean −0.79). The
  comparison above therefore uses the metal electrode.

## 4. HfO2 on SiO2 (Xu et al. 2002)

**Model.** Gate at `z = 0`; 4 nm HfO2 (permittivity 25, which with 1 nm of
SiO2 gives an equivalent oxide thickness of 1.62 nm against the paper's
1.61 nm) on 1 nm SiO2 (3.15 eV, 0.460 m0 from section 3); direct tunnelling
only, at 298.15 and 398.15 K. Barriers are referred to the silicon
conduction band. The TiN Fermi level is placed 0.65 eV below it (work
function 4.70 eV, **assumed**). The silicon Fermi level is at the
conduction-band edge for the n-type substrate and 1.12 eV below it for the
p-type substrate, both in accumulation (**assumed**: no band bending in the
silicon). These are `ElectrodeOffsets`, so the flat-band voltage is +0.65 V
in (a) and −0.47 V in (b) and the stack carries the field of `V_G − V_fb`.
The comparison stops at |`V_G`| = 2.0 V, half the breakdown voltage the
paper reports at 125 °C (about 4.1 V).

**No fit to Xu et al.** The HfO2 offset of 1.13 eV and mass of 0.1 m0
come from Zhu et al. 2002, who used a different deposition (jet vapor) and
a different gate metal.

| Series | Points | `V_G` (V) | Decades measured | Mean | Lowest | Highest |
|---|---|---|---|---|---|---|
| (a) substrate injection, 25 °C | 23 | 0.75 to 1.95 | 4.60 | +4.91 | +4.52 (1.70 V) | +5.36 (0.90 V) |
| (a) substrate injection, 125 °C | 27 | 0.65 to 2.00 | 5.85 | +4.21 | +3.46 (1.70 V) | +5.21 (0.70 V) |
| (b) gate injection, 25 °C | 24 | −0.85 to −2.00 | 2.17 | +2.92 | +2.50 (−2.00 V) | +3.54 (−0.85 V) |
| (b) gate injection, 125 °C | 26 | −0.75 to −2.00 | 2.29 | +2.77 | +2.36 (−2.00 V) | +3.44 (−0.75 V) |

The channel is **2.36 to 5.36 decades above the measurement**.

**One fit to Xu et al.** Least squares on series (b) at 25 °C gives an
HfO2 tunnelling mass of **0.190 m0** and an rms residual of 0.257 decade.

| Series | Role | Mean | Lowest | Highest |
|---|---|---|---|---|
| (b) gate injection, 25 °C | **fit** | +0.03 | −0.30 (−2.00 V) | +0.55 (−0.85 V) |
| (b) gate injection, 125 °C | held out | −0.12 | −0.42 (−2.00 V) | +0.45 (−0.75 V) |
| (a) substrate injection, 25 °C | held out | +3.25 | +2.94 (0.75 V) | +4.13 (1.95 V) |
| (a) substrate injection, 125 °C | held out | +2.59 | +2.11 (1.45 V) | +3.44 (2.00 V) |

Gate injection is then within a factor 4 at both temperatures.
**Substrate injection stays 2.11 to 4.13 decades too high.** One mass does
not carry from one polarity to the other, so the model does not reproduce
the polarity asymmetry of this stack. The fitted mass is used only for
this comparison.

**Temperature.** Current at 125 °C over current at 25 °C:

| `V_G` | Measured | Model |
|---|---|---|
| +1.5 V | 14.0 | 1.13 |
| −1.5 V | 1.6 | 1.04 |

Direct tunnelling carries almost no temperature dependence, and the
measurement under substrate injection has a strong one. The paper assigns
it to Frenkel–Poole hopping in the HfO2. The Poole–Frenkel channel of this
crate cannot represent that, for two separate reasons:

- **It is single-layer only.** `PooleFrenkel` returns `OutsideRegime` for a
  profile of more than one layer (`crates/frenkel/src/conduction/poole_frenkel.rs`),
  and `StackIv` passes the error on
  (`crates/frenkel/tests/conduction_stack.rs`), so it gives no current on
  this HfO2/SiO2 stack whatever its parameters. Bulk emission in one layer
  in series with tunnelling through the other is not modelled.
- **Its prefactor has no source.** The channel has one prefactor, `μ N_c`
  (mobility times effective density of states), and takes no trap density:
  it ignores the defects of the column. No read source gives `μ N_c` for
  this film, so even a single-layer estimate would be a second fit.

No channel is added.

**What the miss does not show.** It does not separate the causes. The HfO2
barrier and mass come from a different film; the silicon is treated as a
metal with no band bending, so the whole gate voltage falls across the
stack; the electrode supply is that of a 5 eV Fermi sea; and WKB without
reflection is a prefactor-level model (§9 question 5). Which of these
accounts for the miss was not measured. A polarity dependence the model
does not reproduce is also recorded, for other stacks, in
[`polarity-stack-data.md`](polarity-stack-data.md).

## 5. SILC: not compared

The acceptance line asks for the stress-induced leakage of one read
measurement at a stated stress, with the defect density taken from the M1
integrator. **No comparison was run.** What was read, and what limits it:

- **Sources.** S. Takagi, N. Yasuda and A. Toriumi, "Experimental evidence
  of inelastic tunneling in stress-induced leakage current," *IEEE Trans.
  Electron Devices* 46(2), 335–341 (1999), doi:10.1109/16.740899, and, by
  the same authors, "A new I–V model for stress-induced leakage current
  including inelastic tunneling," *ibid.* 348–354, doi:10.1109/16.740901.
  Both were read in text for this issue; their figures were looked at and
  **not digitized**. Devices: MOSFETs with an n+ polysilicon gate and a
  5.8 nm dry oxide (ellipsometry); Fowler–Nordheim stress at constant
  current, both polarities.
- **The stress of the plotted curves is stated**, in the figure legends
  (not in the captions or the text):

  | Paper | Figure | Measured curve after stress | Fluence |
  |---|---|---|---|
  | first | Fig. 4, p. 337 | gate and source current, p-channel, 5.8 nm | 2 C/cm² |
  | first | Fig. 11, p. 340 | gate and substrate current, n-channel, 5.8 nm | 2.2 C/cm² |
  | second | Fig. 4, p. 351 | leakage current density against gate voltage, 5.8 nm | 1.15 C/cm² |
  | second | Fig. 8, p. 353 | I–V of capacitors, 5.8 nm (also 5.8 and 3.4 nm before stress) | 1.15 C/cm² |

  So a measured curve at a stated stress is available; Fig. 4 of the second
  paper is the direct one. Its Fig. 5, a Fowler–Nordheim plot of current
  before and after stress, carries no fluence in its legend. No measurement
  temperature is stated.
- **No read source ties the leakage to a defect density.** The second paper
  sets the magnitude with a dimensionless product of an effective
  thickness, a capture cross-section and a trap concentration, about 10⁻³
  for its inelastic model (its Fig. 4), chosen to match the same I–V; it
  then reads the trap distribution back out of the curve. That is a fit,
  not an independent density. The M1 integrator cannot supply one either:
  its generation rate is not calibrated in time or in injected charge
  (`time_calibrated` is false throughout), so a density "at 1.15 C/cm²"
  from it would be `assumed`, as the issue's fallback foresees.
- **The magnitude would be a product of two assumed numbers.** The
  trap-assisted channel scales with the defect count and with its attempt
  frequency `ν0`, which is `assumed` (design note §2.4). A comparison at the
  stated fluence could therefore test the voltage dependence, not the
  absolute magnitude.
- **What the papers say about that voltage dependence.** The electrons of
  the stress-induced current arrive about 1.5 eV below the energy of
  elastic tunnelling (first paper, Figs. 6 and 7). An elastic two-step
  model with uniform traps gives an apparent Fowler–Nordheim barrier near
  2.2 eV against a measured one near 1 eV, and matches the measured I–V
  only with a trap concentration that falls by two orders of magnitude
  over 1 nm (second paper, pp. 351 and 353, Fig. 10). The trap-assisted
  channel of this crate is elastic (design note §2.4 and §9 question 1). A
  slope too steep is therefore what those papers lead one to expect of it;
  **that was not measured here.**

## 6. Area and perimeter

No perimeter term is in the code. Of the read sources, only Lenzlinger and
Snow 1969 measures the dependence on geometry, and it finds the current
proportional to area over a 10:1 range of area to perimeter (Fig. 3,
p. 280; 64 to 500 nm oxides). Lo et al. print no area, and Xu et al. use
one capacitor size. A perimeter term would have no read source, so none is
added.

## 7. `R_read` for intact, stressed and broken-down films

`R_read = V_read / |I_tot(V_read)|` from `StackIv`, with no series resistance.
Setup (all `Source::Assumed`, illustrative, **not material data**): one 3 nm
layer of 3 eV barrier and 0.5 m0, direct tunnelling + Poole–Frenkel + TAT
(2.5 eV traps), 4 x 4 x 3 lattice of 1 nm cells, 300 K, `V_read` = 0.5 V.
Stressed: half the defects of the draw that first percolates, no spot. Broken:
all defects plus the spot on the first spanning path (QPC branch). 32 samples,
face neighbours, seed 360.

| State | 10 % | median | 90 % |
|---|---|---|---|
| intact (`N_t = 0`) | 3.434e19 ohm | | |
| stressed | 7.758e16 ohm | 1.538e17 ohm | 3.062e17 ohm |
| broken-down | 4.235e4 ohm | 4.235e4 ohm | 4.235e4 ohm |

Reading: the ordering and the span (about 2 decades from stress, about 13 more
from the spot) are model behaviour under assumed parameters. The broken-down
quantiles coincide because the spot's QPC conductance is fixed by the model
and dominates the sum; its spread against compliance is #344. Neither the
span nor the absolute values may be quoted as a prediction.

## 8. Design note §9

- **Q5 (WKB accuracy): closed for the measured geometry.** The existing test
  `dt_wkb_against_exact_airy_in_deep_tunnelling` compares WKB with the exact
  Airy transmission: WKB is within a factor 3.94 (ceiling `ln 4`), a prefactor
  error that does not grow with the exponent. Thinner and multilayer stacks
  were measured later (#442, #553; design note §9).
- **Q2 (PF/TAT double counting): restated; blocked.** It needs one film in
  which the two channels are separated and the trap density is known. Xu et
  al. 2002 is the closest read source: its band diagrams put direct and
  trap-assisted tunnelling below about +1 V and tunnelling with
  Frenkel–Poole hopping above, but from the temperature dependence alone,
  with no trap density and no prefactor. The question also cannot be put to
  this code on that film: the Poole–Frenkel channel is single-layer only and
  returns `OutsideRegime` for the HfO2/SiO2 stack, and it ignores defects,
  so its current does not follow a trap density (section 4). The film
  needed is therefore a **single layer** with a known trap density and a
  sourced `μ N_c`. The tunnelling channel by itself is moreover already 2 to
  5 decades above the measurement on the Xu stack.
- **Q3 (QPC/ohmic cut-off): restated; blocked.** None of the papers read for
  this issue concerns conduction after breakdown. Lombardo et al. 2005, read
  in #702, lists its post-breakdown spot models without a criterion for
  choosing between them. What would close it is a read measurement of
  post-breakdown `I–V` across the range of spot conductance.

## 9. What remains open on #360

1. The SILC comparison (section 5). Takagi et al. 1999 has the measured
   curves at stated fluences; the next step is to digitize Fig. 4 of the
   second paper (5.8 nm, 1.15 C/cm²) and compare the voltage dependence. The
   absolute magnitude also needs a defect density measured independently of
   the leakage, which no read source gives.
2. A second SiO2 thickness spanning four decades (section 3). Schuegraf
   and Hu 1994, Fig. 11, is a candidate.
3. The high-k miss (section 4). It is recorded, not explained. The
   parameters a closer comparison needs are a barrier and a mass measured
   on the same film, and a treatment of the silicon electrode that carries
   current below the surface potential (#520).
