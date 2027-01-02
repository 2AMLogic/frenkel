# Validation: pre-breakdown leakage magnitude and read-bias resistance (M4)

Issue #360 is **partly met**. The tests cover the direct and trap-assisted
tunnelling channels and `StackIv` in `crates/frenkel/src/conduction/`.
`crates/frenkel/tests/conduction_leakage_magnitude.rs` prints or bounds
every number in the tables below.

| Acceptance line of #360 | Result |
|---|---|
| Intact SiO2 `J(V)` at two thicknesses against a read measured curve | **Two spans, poor transfer.** Lo's 2.91 nm fit spans 4.24 decades with a worst error of 8.95×. On Schuegraf and Hu's 2.5 nm film the same fit misses by up to 309× over 4.83 decades at 0.1 to 2 V (section 3) |
| One deposited high-k film | **Compared with a large error.** With read HfO2 parameters the channel is about 2.4 to 5.4 decades above the measurement. One fitted mass brings gate injection within a factor of four and leaves substrate injection 2.11 to 4.13 decades high (section 4) |
| SILC at a stated stress | **Compared at 1.15 C/cm².** The 5.8 nm curve spans 1.66 decades. The elastic model rises too steeply at four of five assumed depths with uniform positions. Its magnitude depends on an uncalibrated defect density and attempt frequency (section 5) |
| Area and perimeter terms | No read source reports a perimeter term; none is in the code (section 6) |
| `R_read` for intact, stressed and broken-down films | Built in #378 (section 7) |
| Design note §9, questions 2, 3 and 5 | Section 8 |

## 1. Sources

The intact-film sources below were read in full. We extract measured
symbols only. The two Takagi papers are in section 5.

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

- **Schuegraf and Hu 1994.** K. F. Schuegraf and C. Hu, "Hole injection
  SiO2 breakdown model for very low voltage lifetime extrapolation,"
  *IEEE Trans. Electron Devices* 41(5), 761–767, doi:10.1109/16.285029
  ([read] in #702). Fig. 11 (p. 764) shows gate current density against
  gate voltage for five oxide thicknesses. Section II describes dry
  oxidation and in-situ phosphorus-doped polysilicon gates. The study uses
  transistors and capacitors, the latter on n-type (100) Si. Fig. 11 does
  not specify which structure, area, measurement temperature, barrier or
  stress history applies to each trace.

Lenzlinger and Snow 1969 (doi:10.1063/1.1657043, [read] in #683) covers
64 to 500 nm oxides in pure Fowler–Nordheim conduction.

## 2. Digitization

The Lo and Xu figures are 1-bit bitmaps embedded in the PDFs. The points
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

For Lo and Xu the estimated error of a point comes from the symbol size
(about 10 px) and the calibration residual. Only rows flagged `ok`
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

**Additional SiO2 figures.** Run the following with numpy and Pillow.
Both input images are native one-bit images from PDF page 4. Use the
812 × 784 image above Takagi's Fig. 4 caption and the full 2904 × 3746
page of Schuegraf and Hu. The script checks dimensions and ink counts.
Pixel coordinates start at the top left. The CSVs store A/cm².

```sh
python3 scripts/conduction-sio2-extract.py fig4.png page764.png docs/validation
cargo test -j 2 -p frenkel --test conduction_leakage_magnitude -- schuegraf takagi --nocapture --test-threads=1
```

The tests print every compared voltage, measured and simulated density,
and `r = log10(J_model / J_measured)`, plus the normalized residual for
Takagi. Neither test fits a parameter. The factor throughout is
`10^max(abs(r))`, computed before rounding. Spans use the largest and
smallest retained **measurements** on the same device.

- **Schuegraf and Hu Fig. 11**, `conduction-leakage-schuegraf1994.csv`.
  The legend marks data with open squares. Ignore both the solid model
  and thin Fowler–Nordheim extrapolation. The axes run from 0 to +12 V
  and 10⁻⁷ to 10³ A/cm². Linear fits to integer volts and decades give
  50.28 px/V and 43.31 px/decade (maximum residuals 0.65 and 0.45 px).
  The squares fall on a 0.1 V grid. Track the five labelled sequences
  separately, searching ±2 px horizontally and ±8 px vertically around
  hand-guided tracks. A 13 px square template rewards ink on the 2 px
  rim and penalizes it inside. Require at least 75% of the rim and a
  distinct row from the next square. Two matches overlap the last symbol
  (2.5 nm at 4.4 V, 7.6 nm at 10.3 V). Exclude these and eight readings
  below 2.5 × 10⁻⁶ A/cm² where several devices share the same two levels.
  This conservative floor is our choice. **202 of 212** positions remain.
  Allow ±0.05 V and ±0.07 decade for locating an overlapping square to
  about two pixels plus calibration error.
- **Takagi et al. Fig. 4**, `conduction-leakage-takagi1999.csv`. Gate
  voltage runs from −3 to −7 V, leakage density from 10⁻⁷ to 10⁻¹
  **A/m²** (multiply by 10⁻⁴). Fits to integer volts and decades give
  164.68 px/V and 109.15 px/decade (maximum residuals 0.62 and 1.13 px).
  The filled after-stress circles merge into a band. Sample its centre
  every 0.1 V where a 5 px radius disc fits entirely inside the ink.
  This rejects the solid inelastic and dashed elastic calculations.
  Omit the scattered start near −3.5 to −3.7 V where multiple rows of
  dots compete. The 23 samples from −3.8 to −6.0 V are readings along
  the band, with **15 retained** for the comparison (section 5). Allow
  ±0.03 V and ±0.07 decade for the roughly 12 px symbols and tick error.

These are estimates of reading error only. Neither paper supplies
pointwise uncertainties. Extra digits in the files allow reproduction.

## 3. SiO2

### Lo et al. 1997, fit and transfer within the study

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
  1.98 to 3.25 decades each, so none supplies a second four-decade
  comparison within this study. All four curves together span 4.6 decades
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

### Schuegraf and Hu 1994, held out across studies

**The 2.5 nm device alone spans 4.83 decades at 0.1 to 2.0 V.** Across
these 20 successive squares the measurements rise from 2.508 × 10⁻⁵ to
1.679 A/cm². The model is low throughout. At +1.9 V it gives 0.004161
against 1.287 A/cm², **309 times too small**. The low-bias interval
uses the same 2 V ceiling as section 4 and stays below the 3.15 eV
barrier. It shows a large transfer error even without the high-field
part of Fig. 11.

Use the labelled thickness, **hold the Lo fit fixed** (0.460 m0,
3.15 eV barrier, same metal supply, 300 K assumed) and treat the dry
SiO2 as intact. Assume positive gate bias means substrate injection
and take `V_ox = V_G` as for Lo. Table I on p. 764 would subtract
polysilicon depletion at positive bias. The active gate doping for
each curve is unknown. Ignoring that drop gives the model the full
gate voltage, so subtracting it would further lower the current on
the low-bias segment. The comparison cannot separate the electrode,
voltage conversion and barrier errors. The paper's 0.5 m0 in Eq. (6)
does not enter the calculation.

| Film (nm) | Points | Full usable `V_G` (V) | Decades measured | Mean `r` | Lowest `r` | Highest `r` | Factor | Decades through +2 V | Factor through +2 V |
|---|---|---|---|---|---|---|---|---|---|
| 2.5 | 44 | 0.1 to 4.5 | 6.90 | −1.67 | −2.49 | −0.02 | 309 | **4.83** | 309 |
| 3.0 | 43 | 0.6 to 4.8 | 6.63 | −1.01 | −1.90 | +0.28 | 79.8 | 2.59 | 79.8 |
| 3.5 | 37 | 1.4 to 5.0 | 6.21 | −1.17 | −2.61 | +0.10 | 407 | 0.81 | 407 |
| 5.1 | 34 | 4.0 to 7.3 | 6.23 | −0.83 | −1.28 | −0.61 | 19.0 | — | — |
| 7.6 | 44 | 6.0 to 10.4 | 5.98 | −0.75 | −0.85 | −0.36 | 7.08 | — | — |

All five full traces span four decades. They include Fowler–Nordheim
fields under the assumed conversion. The two thickest have no points
in the low-bias interval. The same WKB channel covers the crossover,
and its supply integration reports no truncation at the compared points.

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

**Temperature.** Current at 125 °C over current at 25 °C, the model with the
read HfO2 mass of 0.100 m0 (not the fitted 0.190 m0):

| `V_G` | Measured | Model, 0.100 m0 |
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

## 5. Stress-induced leakage in 5.8 nm SiO2

**At 1.15 C/cm² the measured current rises by a factor of 46 over
−3.8 to −5.2 V.** With uniform trap positions the elastic model rises
too steeply for assumed depths of 1 to 2.5 eV and too slowly at 3 eV.
The magnitude errors below are conditional on the assumed populations.

- **Sources.** S. Takagi, N. Yasuda and A. Toriumi, "Experimental evidence
  of inelastic tunneling in stress-induced leakage current," *IEEE Trans.
  Electron Devices* 46(2), 335–341 (1999), doi:10.1109/16.740899, and, by
  the same authors, "A new I–V model for stress-induced leakage current
  including inelastic tunneling," *ibid.* 348–354, doi:10.1109/16.740901.
  Both [read]. The first (p. 337) describes n+ polysilicon gates,
  5.8 nm SiO2 (ellipsometry) grown in dry oxygen at 800 °C, and
  constant-current Fowler–Nordheim stress of both polarities. The
  second (p. 350) identifies the first as the source of the measurements.
- **The figure legends give the following fluences.**

  | Paper | Figure | Measured curve after stress | Fluence |
  |---|---|---|---|
  | first | Fig. 4, p. 337 | gate and source current, p-channel, 5.8 nm | 2 C/cm² |
  | first | Fig. 11, p. 340 | gate and substrate current, n-channel, 5.8 nm | 2.2 C/cm² |
  | second | Fig. 4, p. 351 | leakage current density against gate voltage, 5.8 nm | 1.15 C/cm² |
  | second | Fig. 8, p. 353 | I–V of capacitors, 5.8 nm (also 5.8 and 3.4 nm before stress) | 1.15 C/cm² |

  Use only Fig. 4 of the second paper. The negative **read** bias
  injects electrons from the gate. Fig. 4 does not separately specify
  stress polarity or measurement temperature.
- **No read source ties the leakage to a defect density.** The second paper
  sets the magnitude with a dimensionless product of an effective
  thickness, a capture cross-section and a trap concentration, about 10⁻³
  for its inelastic model (Fig. 4), chosen to match the same I–V. It
  then infers the trap distribution from the curve. M1 also lacks a
  generation rate calibrated in time or injected charge. The densities
  below follow solely from the chosen pre-breakdown states.
- **What the papers say about that voltage dependence.** The electrons of
  the stress-induced current arrive about 1.5 eV below the energy of
  elastic tunnelling (first paper, Figs. 6 and 7). On p. 351 of the second
  paper, Takagi et al. cite Yasuda, Patel and Toriumi (their ref. 3) for
  an apparent Fowler–Nordheim barrier of about 2.2 eV for two-step elastic
  tunnelling with uniform traps. They cite refs. 2 and 18 for the measured
  value near 1 eV. Both values are [secondhand]. In their own elastic
  calculation, matching the measured I–V requires a trap concentration that
  falls by two orders of magnitude over 1 nm (p. 353, Fig. 10).

### Model checks before comparison

We compare M1 defect populations with a control that resolves trap position
across the oxide.
Both calculations use one trap depth at a time. Takagi et al. take the
trap density as constant in both position and energy level (second paper,
p. 350). The single-depth scan below therefore cannot rule out their
finding that the elastic slope is too steep.

- *Film.* 5.8 nm SiO2, the thickness of the stressed devices, with the
  3.15 eV barrier and 0.460 m0 of section 3, at 300 K (**assumed**).
- *Current.* We compute the stress-induced excess using only the
  trap-assisted channel (design note §2.4). The assumed attempt frequency
  of 10¹³ s⁻¹ scales the current and leaves the shape unchanged.
- *Shape measure.* For the illustrative windows below we use positive
  bias and sample `F` from 4 to 8 MV/cm in steps of 0.03125 MV/cm.
  In each window we check that `ln(J/F²)` falls
  with `1/F` on **every adjacent pair**. Only then do we convert the
  endpoint slope to an apparent Fowler–Nordheim barrier using 0.460 m0.
  The test requires every other point (0.0625 MV/cm) to accept the same
  windows, in the control and on the M1 lattices.
  This measures the average slope over the window. It cancels any overall
  current scale and does not establish that the plot is linear.

**Control with uniform trap positions.** We average the current of
`TrapAssistedTunnelling` over 400 equally weighted `ColumnDefect` positions
at the midpoints of equal intervals across the film. All 15 windows pass
the sign check. Doubling the position count from 200 to 400 changes each
barrier by less than 0.00001 eV. Across the assumed depths and windows,
the apparent barriers span **0.34 to 2.59 eV**.

| Trap depth (eV) | Barrier, 4 to 6 MV/cm (eV) | 5 to 7 MV/cm | 6 to 8 MV/cm |
|---|---|---|---|
| 1.0 | 2.59 | 2.59 | 2.59 |
| 1.5 | 2.23 | 2.24 | 2.23 |
| 2.0 | 1.66 | 1.77 | 1.83 |
| 2.5 | 0.64 | 1.47 | 2.17 |
| 3.0 | 0.34 | 0.79 | 1.72 |

**Coarse M1 lattices (assumed scenario).** The film has 20 × 20 columns
of 6 or 12 cells (0.97 or 0.48 nm). For each of 32 samples (seed 360, face
neighbours), we keep the first half of the defects of the draw that first
percolates. We read them from `Detector::defects`, place them in columns
with `cell_column_defect` and average the current over samples. No sample
is broken down. That is 264.4 defects on average (136 to 380) or
1.22 × 10²⁰ cm⁻³ with 6 cells, and 710.8 (618 to 792) or 1.31 × 10²¹ cm⁻³
with 12. The density follows the assumed cell size. **Neither value
represents 1.15 C/cm²** because M1 has no fluence calibration.

A dash marks a slope reversal in the sampled Fowler–Nordheim plot.

| Cells | Trap depth (eV) | `J` at 6 MV/cm (A/cm²) | Barrier, 4 to 6 MV/cm (eV) | 5 to 7 MV/cm | 6 to 8 MV/cm |
|---|---|---|---|---|---|
| 6 | 1.0 | 7.9e-10 | — | — | — |
| 6 | 1.5 | 1.2e-7 | — | — | — |
| 6 | 2.0 | 1.8e-5 | — | — | — |
| 6 | 2.5 | 2.5e-6 | 0.45 | 1.24 | 2.18 |
| 6 | 3.0 | 6.7e-8 | 0.57 | 0.56 | 1.44 |
| 12 | 1.0 | 1.8e-8 | 2.66 | — | — |
| 12 | 1.5 | 8.7e-6 | 2.23 | — | — |
| 12 | 2.0 | 2.3e-3 | — | — | — |
| 12 | 2.5 | 3.4e-5 | — | 1.54 | 2.12 |
| 12 | 3.0 | 1.6e-7 | — | — | 1.87 |

**Effect of discretization.** Traps in a cell layer reach the cathode
Fermi level together as the field rises. The Fowler–Nordheim plot is
non-monotone in 8 of the 10 rows (19 of 30 windows). Some dips are
narrow: steps of 0.25 MV/cm miss the reversal in three of these windows
(12 cells; 1.0 eV at 5 to 7 MV/cm, 1.5 eV at 5 to 7 and 6 to 8 MV/cm).
One-off runs with steps down to 0.0078125 MV/cm reject the same 19.
For 12 cells and 3.0 eV traps, `ln(J/F²)` falls and then rises from 4 to
6 MV/cm. The nearly equal endpoints give a spurious 0.04 eV, so no barrier
can be assigned. The resolved control gives 0.34 eV. For 6 cells and 2.0 eV
traps, using only the endpoints gives 0.99 and 2.92 eV in the last two
windows, against 1.77 and 1.83 eV in the control. Even the coarse windows
that pass the sign check differ from the control by up to about 0.28 eV.

### Comparison at the measured voltages

**Field and baseline.** Apply Eq. (1) of the first paper in magnitudes,
assuming strong inversion and the 1.12 eV silicon gap used on p. 352 of
the second. With the gate at `z = 0`, drive the film at
`V_ox = −(|V_G| − 1.12 V)`. The field magnitude `F = |V_ox| / 5.8 nm`
runs from 4.62 to 7.03 MV/cm. No further voltage shift is fitted.

Fig. 4 calls the symbols “After Stress” and discusses them as SILC.
Strictly, the excess is `ΔJ = J_after − J_initial`. There is no paired
initial series in Fig. 4. On p. 351 the authors say the excess dominates
for `1/F > 1.4` on the 10⁻⁹ m/V scale of Fig. 5. We therefore use the
plotted density as a proxy for ΔJ with zero initial current assumed
**only** in that interval. The eight samples at −5.3 to −6.0 V are
flagged `baseline`. Fig. 5 gives no fluence and Fig. 8 plots capacitor
current in amperes, so neither is subtracted. As a sensitivity check,
the intact Lo model rises from 1.00 × 10⁻¹⁵ to 7.59 × 10⁻⁹ A/cm² here.
At −5.2 V that is 15.1% of the symbol. Subtracting that estimate would
raise the residual there by 0.071 decade. The actual baseline is unknown.

**Magnitude.** Compare the trap-assisted excess alone. Reuse the draws
above without tuning to the curve. Across the 32 samples there are
8,462 and 22,744 defects for 6 and 12 layers respectively. Each cell
`(ix, iy, k)` gives one trap in column `(ix, iy)` at `(k + ½) a0` from
the injecting gate. This reverses the injection side relative to the
illustrative windows above, so the same field magnitude can give a
different current on a finite draw. Average the absolute stack current
over samples and divide by `(20 a0)²`. For the uniform control multiply the mean
single-trap current by the six-layer mean count per area. The 400
positions are quadrature points. All three scenarios use ν₀ = 10¹³ s⁻¹.
The comparison current at −4.6 V (6 MV/cm) is **1.067 × 10⁻⁸ A/cm²**.

**Shape.** Normalize each curve to its own value at −3.8 V. The
normalized log residual is `s(V) = r(V) − r(−3.8 V)`. A positive end
value means a steeper rise overall. The largest absolute `s` also
detects deviations inside the interval. Both cancel the overall
density and frequency scale. The symbols rise from 1.093 × 10⁻⁹ to
5.029 × 10⁻⁸ A/cm² (**1.66 decades in every row**). Their apparent
barrier is **0.910 eV** with the section 3 mass. The measured slope
passes the sign check at the 15 readings. For the simulated barriers
check every 0.0125 V in the same interval. Doubling the step gives
the same decisions. A dash means a reversal in the FN plot.

| Positions | Depth (eV) | Model at −4.6 V (A/cm²) | Range of `r` | Factor | End `s` | Max abs `s` | Barrier (eV) |
|---|---|---|---|---|---|---|---|
| Uniform | 1.0 | 1.06e-9 | −4.42 to +0.52 | 2.64e4 | +4.94 | 4.94 | 2.594 |
| Uniform | 1.5 | 6.80e-7 | −0.78 to +2.92 | 825 | +3.69 | 3.69 | 2.234 |
| Uniform | 2.0 | 5.55e-4 | +3.33 to +5.41 | 2.56e5 | +2.07 | 2.07 | 1.721 |
| Uniform | 2.5 | 2.70e-6 | +2.27 to +3.35 | 2.23e3 | +0.92 | 0.92 | 1.301 |
| Uniform | 3.0 | 2.40e-8 | +0.30 to +0.82 | 6.63 | −0.40 | 0.52 | 0.713 |
| M1, 6 | 1.0 | 8.19e-10 | −4.49 to +0.22 | 3.07e4 | +4.14 | 4.71 | — |
| M1, 6 | 1.5 | 1.17e-7 | −0.59 to +3.37 | 2.36e3 | +3.96 | 3.96 | — |
| M1, 6 | 2.0 | 1.78e-5 | +2.98 to +4.27 | 1.86e4 | +0.46 | 0.83 | — |
| M1, 6 | 2.5 | 2.39e-6 | +2.35 to +3.27 | 1.85e3 | +0.43 | 0.49 | 1.102 |
| M1, 6 | 3.0 | 6.44e-8 | +0.42 to +1.07 | 11.7 | −0.64 | 0.64 | 0.576 |
| M1, 12 | 1.0 | 1.85e-8 | −3.25 to +1.67 | 1.80e3 | +4.92 | 4.92 | — |
| M1, 12 | 1.5 | 8.58e-6 | +0.29 to +3.55 | 3.54e3 | +3.25 | 3.25 | — |
| M1, 12 | 2.0 | 2.23e-3 | +4.03 to +6.77 | 5.92e6 | +2.74 | 2.74 | — |
| M1, 12 | 2.5 | 3.29e-5 | +3.19 to +4.35 | 2.22e4 | +1.11 | 1.11 | 1.373 |
| M1, 12 | 3.0 | 1.57e-7 | +1.17 to +1.76 | 57.6 | −0.28 | 0.59 | — |

The uniform model's rise exceeds the measured rise by 0.92 to 4.94
decades at the first four depths. At 3 eV it falls short by 0.40
decade. Seven of ten M1 plots reverse. For example, at 2 eV the
six-layer current falls from 2.72 × 10⁻⁵ at −4.1 V to 1.66 × 10⁻⁵
A/cm² at −4.7 V while the symbols rise. Endpoints alone miss that
failure. This scan tests single trap energies. It cannot establish
an energy distribution or identify the microscopic mechanism.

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

**Each comparison against the target** (a stated factor, over at least four
decades of measured current). The factor is the largest ratio of model to
measurement, either way up, over the compared points.

| Low-bias comparison | HfO2 mass | Role | Range of `r` | Factor | Decades measured | Four decades? |
|---|---|---|---|---|---|---|
| Lo SiO2 2.91 nm | | fit | −0.26 to +0.95 | 8.95 | 4.24 | yes |
| Lo SiO2 3.2 nm | | held out | −0.18 to +0.48 | 3.02 | 3.25 | **no** |
| Lo SiO2 3.5 nm | | held out | −0.46 to +0.25 | 2.86 | 2.33 | **no** |
| Lo SiO2 3.61 nm | | held out | −0.49 to +0.22 | 3.06 | 1.98 | **no** |
| Schuegraf–Hu 2.5 nm, ≤2 V | | held out | −2.49 to −0.24 | 309 | 4.83 | yes, **missed** |
| Schuegraf–Hu 3.0 nm, ≤2 V | | held out | −1.90 to −1.23 | 79.8 | 2.59 | **no** |
| Schuegraf–Hu 3.5 nm, ≤2 V | | held out | −2.61 to −2.35 | 407 | 0.81 | **no** |
| HfO2 (a) substrate, 25 °C | 0.100 m0, read | no fit | +4.52 to +5.36 | 2.3 × 10⁵ | 4.60 | yes, **missed** |
| HfO2 (a) substrate, 125 °C | 0.100 m0, read | no fit | +3.46 to +5.21 | 1.6 × 10⁵ | 5.85 | yes, **missed** |
| HfO2 (b) gate, 25 °C | 0.100 m0, read | no fit | +2.50 to +3.54 | 3.5 × 10³ | 2.17 | **no** |
| HfO2 (b) gate, 125 °C | 0.100 m0, read | no fit | +2.36 to +3.44 | 2.7 × 10³ | 2.29 | **no** |
| HfO2 (b) gate, 25 °C | 0.190 m0 | fit | −0.30 to +0.55 | 3.59 | 2.17 | **no** |
| HfO2 (b) gate, 125 °C | 0.190 m0 | held out | −0.42 to +0.45 | 2.80 | 2.29 | **no** |
| HfO2 (a) substrate, 25 °C | 0.190 m0 | held out | +2.94 to +4.13 | 1.35 × 10⁴ | 4.60 | yes, **missed** |
| HfO2 (a) substrate, 125 °C | 0.190 m0 | held out | +2.11 to +3.44 | 2.7 × 10³ | 5.85 | yes, **missed** |

Only substrate injection spans four decades in the Xu stack. The
model misses that polarity by three orders of magnitude or more.
For the complete Schuegraf and Hu sweeps see section 3. Section 5
reports the separate factors for the stressed film.

1. **Absolute SILC calibration.** Section 5 compares all 15 scenarios
   over 1.66 decades, short of four. We still need matched before/after
   readings, an independent density and depth distribution at known
   injected charge, a calibrated fluence-to-defect mapping and a sourced
   capture rate or attempt frequency. A fitted density times frequency
   would merely set the scale.
2. **Transfer to a second SiO2 thickness.** Section 3 gives all five
   Schuegraf and Hu spans and factors. The 2.5 nm device clears four
   decades at low bias but misses by 309×. The other four do not cover
   four decades through +2 V. Agreement within a factor of four across
   two thicknesses remains open. A measured oxide drop, electrode supply
   and physical thickness uncertainty on the same devices would help
   separate the causes.
3. **The high-k miss** (section 4). It is recorded, not explained. Missing
   for the film of Xu et al. 2002: its HfO2/Si barrier and tunnelling mass
   (those used are from the jet-vapor-deposited film of Zhu et al. 2002),
   the work function of its TiN gate (4.70 eV is assumed), and for the
   hopping the paper infers, a trap density and the prefactor `μ N_c`. The
   electrodes also limit it: both are a 5 eV Fermi sea, the accumulated
   silicon has no band bending, and the semiconductor electrode gives no
   current below the surface potential (#520).

Outstanding measurements are tracked on #289.
