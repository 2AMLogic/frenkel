# M9 design note: trapped-charge feedback on the local field

Status: design note, issue #285. Documentation only: no code, no change to the
default integrator, no new dependency. Milestones touched: M9 (stress
realism), M3 (field maps), M10 (cost). Layout follows
[`m9-recovery.md`](m9-recovery.md). That note covers recovery of *generated
defects* and excludes trapped-charge relaxation; this one covers the field of
charge trapped *at* generated defects, and has nothing to say about its
relaxation.

## 0. Question, sources, and what is and is not used

Question: can frenkel represent charge trapped at generated defects as a
source term in the M3 field solve, so that the local field of each cell
includes the space charge of the defects already formed? If so, does that
change the apparent field-acceleration exponent between high and low bias,
and in which direction for each M2 law? What does it cost, and should M9
take it on?

Marks are the citation marks of `CONTRIBUTING.md`. Two further labels are used
in this note: **[derived]** (derived here from stated assumptions, checked as
stated in section 2.4) and **[assumed]** (a modelling choice with no source).

| Source | Mark | Used for |
|---|---|---|
| S. Vecchi, A. Padovani, P. Pavan and F. M. Puglisi, "From accelerated to operating conditions: how trapped charge impacts on TDDB in SiO2 and HfO2 stacks," IEEE Trans. Device Mater. Reliab. 24(2), 194–202 (2024), doi:10.1109/TDMR.2024.3384056 | **[unchecked]** by this note: its author did not open the paper. The mechanism below is relayed in issue #285 from a reading of pp. 195–199 by someone else, so it is a pointer, not a checked citation | The *mechanism* only: a charge trapped near a precursor changes the local potential there, the relative effect is larger at low applied bias, and so the field acceleration at use conditions can differ from that at accelerated conditions. **No number from this paper is used**: every simulated curve and Table I/II value in it comes from a commercial device simulator and, under `CONTRIBUTING.md` Tier C and `docs/data-provenance.md`, none can be reference data. The values its tables cite from earlier papers would be **[secondhand]** at best, and none is copied |
| J. D. Jackson, *Classical Electrodynamics*, 3rd ed. (Wiley, 1999), chapter 1 (Poisson equation, Dirichlet problem and its uniqueness) | **[textbook]** | Every electrostatic statement in sections 1 and 2; derived here |
| `docs/design/m3-fields.md` (this repo) | in-tree | The solve `−div(ε0 ε_r grad φ) = ρ`, its per-tet `ρ`, upstream gap 3, and the 1-D stack with interface sheet charge |
| `docs/design/m10-events.md` (this repo), #238 / #243 | in-tree | The binned selection and the conditions it needs |
| `docs/design/m2-kinetics.md` (this repo) | in-tree | The four rate laws and `n = 44` (Wu et al. 2002, [read] there) and `ε_r = 3.9` as used in section 2.1 there |
| E. Y. Wu and J. Suñé, "Power-law voltage acceleration: a key element for ultra-thin gate oxide reliability," *Microelectron. Reliab.* 45, 1809–1834 (2005), doi:10.1016/j.microrel.2005.04.004 (= ref. [39] of Vecchi et al. 2024) | **[read]** (#683) | Full text read to inspect the candidate 2.67 nm SiO2 dataset: Fig. 10 (p. 1817) plots `T_BD` at 63 % (`T_63`, ~40 to hundreds of samples per point) against `V_G` (`3.2` to `5.4 V`, `T_63 ≈ 10¹` to `10⁷ s`) for `p+`-poly/SiO2/`n`-Si capacitors (`T_OX = 2.67 nm`, `140 °C`, substrate accumulation `+V_G`) across four areas (`1.0 × 10⁻⁸`, `2.5 × 10⁻⁷`, `1.0 × 10⁻⁴`, `1.0 × 10⁻² cm²`; Fig. 15 on p. 1820 spans `30` to `200 °C` and `3.4` to `5.8 V`). Over the entire measured range down to `3.2 V`, `T_63` follows a single power law `V_G^(−n)` (`n ≈ 44`) with parallel area-scaling lines and **no** bend toward `1/E`; the `3 V` line in Fig. 10 is an extrapolation marker, and no numerical table is printed |

Candidate dataset (read in #683, **graphical only**): the 2.67 nm SiO2 TDDB
measurements of Wu and Suñé (2005), Fig. 10 (p. 1817; Vecchi et al.'s ref.
[39]). Because the paper prints plots only (no tabulated `T_63` or raw times)
and shows pure `V_G^(−n)` scaling with no bend across the measured `3.2` to
`5.4 V` window, it does not test a low-voltage bend below `3 V` without an
extrapolation assumption. Nothing here adopts or digitises the dataset, so
`docs/data-provenance.md` gets no dataset row; if a later issue digitises Fig.
10 from Wu and Suñé (2005) directly (never from Vecchi's secondary figure), it
adds its own row then.

## 1. Representation: trapped charge as a source term

### 1.1 The equation

Electrostatics of the oxide between two electrodes held at fixed potentials is
the Dirichlet problem for Poisson's equation ([textbook], Jackson ch. 1),
which is the form already in `m3-fields.md`:

```text
−div( ε0 ε_r grad φ ) = ρ,    φ = V on the high electrode, 0 on the other
```

Because the problem is linear and has a unique solution, the potential splits
in two parts ([derived]):

```text
φ = V φ_1 + φ_ρ
```

where `φ_1` solves the Laplace problem with unit voltage and `φ_ρ` solves the
Poisson problem with the charge `ρ` and both electrodes grounded. The field is
`F = V F_1 + F_ρ`: the applied part `V F_1` is what frenkel computes today;
the trapped-charge part `F_ρ` does not depend on `V` **while the charge
configuration is held fixed**. Section 2 rests on this one fact.

### 1.2 What enters `ρ`

Each generated defect `k` at cell `c_k` would carry a trapped charge `q_k`
(in units of `e`; Vecchi et al. use a pair, 2e⁻, **[unchecked]**). It enters
`ρ` as

```text
ρ(x) = Σ_k q_k / V_cell    for x in cell c_k        (cell charge)
ρ(x) = Σ_k q_k δ(x − x_k)                           (point charge)
```

In the geode-fem path `ρ` is piecewise constant per tetrahedron, which is the
cell form: the charge of a defect is spread over the tet or tets that cover the
cell. The stiffness matrix depends on `ε_r` only, so a new defect changes the
right-hand side and not the matrix. That is why the loop needs the
factorization to be reusable across solves with a changed `ρ` (upstream gap 3,
geode-fem#1364); it needs nothing else from the solver. Gap 3 is closed and
in the pin since #816: `ElectrostaticFactor::solve_charge_voltages` is that
reuse.

In the 1-D stack, which M8 uses, no solver is needed: `m3-fields.md` already
gives the layer fields for free sheet charge `σ_j` at layer interfaces. A
trapped sheet in a *single* layer is covered by the single-layer case of
section 2.1 below.

### 1.3 What is assumed

- **The charge magnitude `q_k`** (0, 1 or 2 elementary charges), **its sign**
  and **the fraction of defects that hold charge: [assumed].**
- **When the charge is trapped** (the capture time, and whether it depends on
  the bias): **[assumed].** The mechanism of Vecchi et al. puts the bias
  dependence of the capture time at the centre of the effect (**[unchecked]**).
  Sections 2.1 to 2.4 hold the charge configuration fixed and so isolate the
  purely electrostatic part. Section 2.6 says what a bias-dependent occupancy
  adds.
- **Continuum electrostatics at the scale of a cell.** The permittivity used
  is `ε_r = 3.9` as in `m2-kinetics.md`; at sub-nanometre distances a
  continuum, and a single `ε_r`, are an approximation. **[assumed].**
- **Where a charge sits relative to the cell.** A cell-averaged field resolves
  a point charge only down to the cell size. Whether a defect's own charge
  acts on its own rate (the Vecchi et al. case: a charge 0.8 nm from the
  precursor) or only on others is a choice. **[assumed].**

## 2. Scaling: how the local field changes with applied field

### 2.1 Planar capacitor with a trapped sheet [derived]

Plates at `z = 0` (low potential, the electron-injecting electrode) and
`z = d` (potential `V`), a uniform dielectric `ε = ε0 ε_r` between them,
`E0 = V/d`. Define the *field magnitude* `F(z)`, positive when the field points
from the high plate toward the low one (as `E_i` in `m3-fields.md`). A sheet of
charge `Q` per area at depth `z_s` gives, by Gauss's law plus the voltage
constraint `∫ F dz = V`:

```text
F(z) = E0 + Q (1 − z_s/d) / ε      for z < z_s     (cathode side)
F(z) = E0 − Q z_s / (d ε)           for z > z_s     (anode side)
```

(the jump across the sheet is `Q/ε`, as Gauss requires). A uniform volume
charge `ρ` is the sum of such sheets, and gives

```text
F(z) = E0 + ρ (d − 2z) / (2 ε),    mean over z: exactly E0
```

Three consequences:

1. **The shift is independent of the applied field.** `δF(z) = F − E0` has
   no `E0` in it. The relative shift is `η = δF / E0 ∝ 1/E0`. It is larger at
   low applied field. This is the same direction as the mechanism of Vecchi et
   al. (the relative effect shrinks as the bias grows) but here it is a
   consequence of linearity, not of any parameter.
2. **A uniform slab shifts no cell on average.** The mean field is `E0`
   exactly; the field is tilted by `±δ_m`, where
   `δ_m = ρ d / (2ε) = q σ_t / (2ε)` and `σ_t = N_t d` is the trapped sheet
   density per area. The end value depends on `σ_t` only, not on `d`. Charge
   that is negative (electrons) *lowers* the field at the cathode and *raises*
   it at the anode; positive charge does the opposite. So a slab alone cannot
   be the whole answer (the issue's point): the sign of `δF` at the cells that
   matter is decided by *where* the charge sits relative to the failing path.
3. **The tilt localises breakdown.** Because the first percolating path forms
   where the rate is highest, a tilt moves failures toward the enhanced end,
   the same mechanism as the edge clause of M3 (`reports/m3-edge-localisation.md`).

### 2.2 A point charge near a precursor [derived]

In a uniform dielectric, far from the plates, a point charge `q e` gives at
distance `r` the Coulomb field `F_c = q e / (4π ε r²)` and potential
`φ_c = q e / (4π ε r)`. The plate images are negligible for `r ≪ d` and add
corrections of order `(r/d)` to `F_c`; a single point charge also obeys the
`V`-independence of section 1.1 exactly. The field is a vector: its component
along the applied direction depends on the geometry (up or down field of the
precursor), so it has either sign.

Order of magnitude ([derived], `ε_r = 3.9`):

| charge | `r` (nm) | `F_c` (MV/cm) | `φ_c` (V) |
|---|---|---|---|
| 1e | 0.8 | 5.8 | 0.46 |
| 1e | 1.5 | 1.6 | 0.25 |
| 1e | 3.0 | 0.41 | 0.12 |
| 2e | 0.8 | 11.5 | 0.92 |
| 2e | 3.0 | 0.82 | 0.25 |

At 0.8 nm the continuum field is of the order of, or above, the applied field
at accelerated conditions (3 to 10 MV/cm), so a linear perturbation is not
valid there: that is outside what the continuum model can claim (section 1.3).
At 3 nm and beyond the shift is below 1 MV/cm and the first-order treatment
below holds at accelerated fields. This is why the point-charge result is
reported as a range of `δ`, with no claim about the value at 0.8 nm.

### 2.3 What it does to each M2 law [derived]

Let `r(F)` be the local rate, and let the precursors that matter sit where the
shift is `δ`, independent of `E0` (sections 1.1 and 2.1) and of time (the
charge per defect is fixed; section 2.6 relaxes this). Write `η = δ/E0` and
the apparent log-slope `S = −d ln t_BD / d ln E0`. At first order in `η`:

| M2 law | rate | `S` with the shift | Direction of change of the apparent exponent |
|---|---|---|---|
| Thermochemical E (2.1 of `m2-kinetics.md`) | `exp(γ F)` | `γ E0`, unchanged | **None.** `exp(γ(E0 + δ)) = exp(γ E0) · exp(γ δ)`: only the prefactor moves, by `exp(γ δ)`. The feedback only changes the time scale. The same holds exactly for the time integral, see below |
| 1/E (2.2) | `exp(−G/F)` | `(G/E0) (1 + η)⁻²` ≈ `(G/E0)(1 − 2η)` | Field-raising shift (`δ > 0`): the slope falls at low field. Field-lowering (`δ < 0`): it rises. Largest correction at low field |
| Power law (2.3) | `F^n` | `n / (1 + η)` ≈ `n (1 − η)` | `δ > 0`: `n_app < n` at low field. `δ < 0`: `n_app > n` |
| Hydrogen release (2.4) | `J · V^38`, reads `V` and `J`, no `F` | `V` unchanged at fixed voltage; the effect enters through `J` | The law has no direct field term. A charge in a 1-D oxide at fixed voltage leaves `V` unchanged (the field integrates to `V` for any `ρ`); the effect is through the current `J(F_cathode)` of M4, which has the form of the 1/E row with `δ` the shift at the *cathode* (`δ_c = Q/ε` at most, for a sheet at the cathode). Under *constant-current* stress `J` is held and this effect is absent |

For the thermochemical law the cancellation is exact for the whole time
integral and not only to first order. If `δ` depends only on the number of
defects `N` formed (the charge per defect fixed), the evolution is
`dN/dt = λ0(E0) · g(N)` with `g` independent of `E0`, so
`t_BD = (1/λ0(E0)) ∫ dN / g(N)` and the integral is the same at every field:
the acceleration is exactly that of the bare law. The power-law and 1/E
integrals do not separate, so those two have a field-dependent correction.

**Sign of `δ` at the failing cells.** For a uniform slab the end values are
`±δ_m`; for negative trapped charge `δ > 0` at the anode side and `δ < 0` at
the cathode side. Which side limits breakdown is geometry and stack
dependent, and not decided here. The mean over a *uniform* occupation is
second order. For the power law averaged over the slab, with
`u` uniform on `[−1, 1]`,

```text
⟨(E0 + δ_m u)^n⟩ = E0^n [ (1+η)^(n+1) − (1−η)^(n+1) ] / [ 2 η (n+1) ],   η = δ_m/E0
```

is above `E0^n` by convexity whatever the sign, so a symmetric tilt lowers
`n_app` at low field (the last two rows of the first table in 2.4 for the power law). For the thermochemical
law the slab mean is `sinh(γ δ_m)/(γ δ_m)`, again constant in `E0`.

### 2.4 Order of magnitude [derived, numbers hand-checked or run as stated]

Inputs: `ε_r = 3.9` (`m2-kinetics.md`), `ε0 = 8.8541878128e-12 F/m`,
`e = 1.602176634e-19 C`, `n = 44` (Wu et al. 2002, as in `m2-kinetics.md`
section 2.3), `a = 7.2 e·Å` (McPherson and Mogul 1998, section 2.1 there) for the
thermochemical law. Trapped sheet density `σ_t` (cm⁻²) is **[assumed]** over
three values; for reference, `σ_t = N_t d` is `5 × 10¹¹ cm⁻²` for
`10¹⁸ cm⁻³` over 5 nm.

End-of-slab shift `δ_m = q σ_t / (2ε)`:

| `σ_t` (cm⁻²) | `δ_m` (MV/cm) | `η` at 1 | 3 | 6 | 10 MV/cm |
|---|---|---|---|---|---|
| 1e11 | 0.023 | 0.023 | 0.0077 | 0.0039 | 0.0023 |
| 1e12 | 0.232 | 0.232 | 0.077 | 0.039 | 0.023 |
| 5e12 | 1.160 | 1.16 | 0.39 | 0.19 | 0.12 |

At `σ_t = 5e12 cm⁻²` the shift at 1 MV/cm is larger than the applied field, so
the first-order table of section 2.3 does not apply there (a field-lowering
shift would reverse the field); that row only marks where the perturbation
stops being small.

Power law, `n = 44`, apparent exponent `n/(1 + η)` at the failing cell, then
the slab mean from the formula in 2.3. Columns are `E0` = 1, 3, 6, 10 MV/cm:

| case | 1 | 3 | 6 | 10 |
|---|---|---|---|---|
| `σ_t = 1e11`, `δ > 0` at the cell | 43.00 | 43.66 | 43.83 | 43.90 |
| `σ_t = 1e11`, `δ < 0` | 45.04 | 44.34 | 44.17 | 44.10 |
| `σ_t = 1e12`, `δ > 0` | 35.71 | 40.84 | 42.36 | 43.00 |
| `σ_t = 1e12`, `δ < 0` | 57.29 | 47.69 | 45.77 | 45.04 |
| `σ_t = 1e11`, slab mean | 43.68 | 43.96 | 43.99 | 44.00 |
| `σ_t = 1e12`, slab mean | 36.53 | 41.76 | 43.21 | 43.68 |

1/E law, ratio `S_app / S` of the slope to the bare `G/E0`, from
`(1 + η)⁻²` (the exact form `E0²/(E0 + δ)²`): `σ_t = 1e12` gives 0.659, 0.862,
0.927, 0.955 for `δ > 0` and 1.695, 1.175, 1.082, 1.048 for `δ < 0`; `1e11`
gives 0.955 to 0.995 and 1.048 to 1.005. (`G` cancels in the ratio.)

Thermochemical law, prefactor `exp(γ δ_m)` with `γ = a/(k_B T)`: at 298 K
1.07 (`1e11`) and 1.92 (`1e12`); at 398 K 1.05 and 1.63. This moves `t_BD` by a
constant factor at every field and changes no acceleration.

How the numbers were produced: from the closed forms above by a throwaway
script (not committed), with the sheet formula of 2.1 also checked against a
finite-difference solve of the 1-D Poisson problem (5 nm, 3 V, a sheet at
`0.3 d`, 2001 nodes), which agrees to 1e-10 relative at both plates. The
point-charge table is the Coulomb formula, hand-checkable: for 1e at 1.5 nm,
`1.602e-19 / (4π · 3.453e-11 · (1.5e-9)²) = 1.64e8 V/m`.

Summary: at `σ_t ≈ 1e11 cm⁻²` the effect on the exponents is below 5 % at
1 MV/cm and negligible above 3 MV/cm. At `1e12 cm⁻²` it is 20 to 30 % at
1 MV/cm for the power law and the 1/E law, and shrinks as `1/E0`.

### 2.5 What the limit does not say

- **It is a fixed-configuration result.** `δ` is independent of `E0` only
  while the charge map is. In the mechanism of Vecchi et al. the occupancy
  of the trap depends on the bias through the capture time constant
  (**[unchecked]**), and that is a second, separate way for the exponent to
  bend. See 2.6.
- **It is first order.** Higher terms are in the exact forms (`E0²/(E0+δ)²`).
- **It is a scaling, not a prediction of magnitude.** `σ_t` is assumed. No
  value of `λ_ref` is calibrated (that is M11).
- **No comparison with the paper's results is made or claimed.** Section 4
  explains why none can be.

### 2.6 Bias-dependent occupancy [assumed]

Let the occupied fraction be `f(E0)`, so that `δ = f(E0) δ_max` and
`δ′ = dδ/dE0 = f′(E0) δ_max`. For the power law, `ln r = n ln(E0 + δ)` gives
`S = n (1 + δ′) E0 / (E0 + δ)`, to first order `S ≈ n (1 − η + δ′)`. For the
thermochemical law `S = γ E0 (1 + δ′)`, so a bias-dependent occupancy bends
even the law that section 2.3 found neutral. The sign follows `f′ · δ_max`:
if more charge is trapped at higher bias (`f′ > 0`) and the charge raises the
field, the high-field slope is raised and the low-field deficit of 2.3 is
exaggerated; if occupancy falls with bias the bend can cancel. The sign is
set by the capture physics, for which this note has no [read] source, so no
direction is claimed beyond "that of `f′ · δ_max`".

## 3. Cost: does the binned selection of #243 apply?

**No, not as built, and not by a one-line extension.** The reasoning:

The binned path (`m10-events.md`, section 5) is exact because, *between two
events*, every vacant cell is a Poisson clock with a constant rate `r_i = r(E, T_i)`,
and because `r_i` has a bound `r̄_b` valid for every member of a static
bin. It needs (a) the rate to depend on the cell only through its static
temperature (`T_i` never changes; membership only shrinks), and (b) the law to
declare `monotone_in_temperature` so a bin bound holds at the drive it is used
at. With trapped charge:

1. **Rates change at every event.** A new defect with charge changes `F_i` of
   every vacant cell, so `r_i` is a function of the defects formed so far.
   This is exactly the "state-dependent per-cell hazards, O(K) per event"
   case that the M10 baseline has today. The per-event update is `O(K)` for a
   global kernel, or `O(neighbours)` with a cutoff kernel.
2. **There is no declared monotonicity in the right variable.** `monotone_in_temperature`
   is a statement about `T`. Whether the local field at a cell is monotone in
   the number of defects is false in general (negative charge lowers it in
   one place and raises it in another), and the declaration is about `T`
   in any case.
3. **A bound does exist, but only with a new declaration and it is loose.**
   Each of the four M2 rates is non-decreasing in `|F|`, and with a bounded
   charge per defect and a bounded number of defects the shift is bounded:
   `|δ_i| ≤ δ_max`. Then `r_i ≤ r(E_i + δ_max)` is a valid bin bound. This
   needs a *new* law-level declaration (non-decreasing in field magnitude) and
   a proof that `δ_max` bounds every cell, and it is loose: the acceptance
   probability is at least `r(E_i − δ_max) / r(E_i + δ_max)`, which for the
   thermochemical law is `exp(−2 γ δ_max)`, i.e. 0.54 at 298 K for
   `σ_t = 1e12 cm⁻²` and falling quickly as `σ_t` grows. At low field with
   `δ_max ≳ E0` the lower end of the bound is not even a positive field.
4. **Even with the bound, the accepted event needs its exact `F_i`.** That
   requires the field at cell `i` given all charges: a sum over defects (kernel
   evaluation, `O(N_formed)` or `O(neighbours)` with a cutoff) or a solve with
   the M3 solver. With the geode-fem of the first pin, a changed `ρ` needed a
   new factorization (gap 3, closed and in the pin since #816); even with a
   reusable one, a back-substitution per event on a 3-D mesh is far above
   the per-event cost of the binned path.

Conclusion: the binned path of #243 does not carry over unchanged; the cost of
the self-consistent loop is the M10 case (b)/(c) cost, `O(K)` to `O(solve)` per
event, and it is not made cheap by #243. Two ways to reduce it exist but each is a
separate design and **needs a written decision** (CLAUDE.md, "a block is
designed once"): (i) a *lagged* field, updated every `m` events or when the
accumulated charge changes by a threshold, which is an approximation (not exact
in distribution); (ii) a short-range analytic kernel (Coulomb plus
images) with a cutoff, which keeps the per-event cost to a neighbourhood but is
a second place that computes a field, so it would need to be justified against
the M3 solver. Neither is proposed here.

## 4. Recommendation

**Out of scope for M9 now; recorded, with a drafted clause that is not
adopted.**

Reasons:

1. **The read candidate dataset shows no bend inside its measured window, and
   prints no table.** Wu and Suñé 2005 (Vecchi et al.'s ref. [39], **[read]**
   in #683, Fig. 10, p. 1817) measures `2.67 nm` `p+`-poly/SiO2/`n`-Si
   capacitors at `140 °C` over `V_G ≈ 3.2` to `5.4 V` (`10⁻⁸` to `10⁻² cm²`),
   where `T_63` follows a single `V_G^(−n)` power law (`n ≈ 44`) with no
   low-voltage bend toward `1/E` (its `3 V` line is an extrapolation, and no
   numbers are tabulated). Every other quantitative statement in Vecchi et al.
   is the output of a commercial device simulator and cannot be reference data.
2. **The result is a null for one law and rests on an assumed sheet density
   for the others.** For the thermochemical E law the feedback leaves the
   acceleration unchanged (section 2.3, with the caveat of 2.6). For the
   power-law and 1/E laws the size scales with the assumed `σ_t` (below 5 %
   at 1 MV/cm for `1e11 cm⁻²`, 20 to 30 % at `1e12`), and no value of `σ_t`
   has a source.
3. **The loop it needs stays out of reach.** The reusable factorization it
   waited on is in the pin since #816 (geode-fem gap 3 closed); what keeps
   the loop out is the cost (section 3), the M10 case (b)/(c) cost with no
   cheap path.
4. **Charge state and capture are assumed.** Section 1.3 and 2.6.

**Drafted clause, not adopted** (so the follow-up is ready when the gates
below are met):

> **M9 (d), trapped-charge feedback (proposed).** With trapped charge on,
> in a planar stack with a uniform trapped sheet density `σ_t` (assumed,
> stated), the apparent log-slope of mean `t_BD` against `E0` from 1 to
> 10 MV/cm follows section 2.3 of `design/m9-trapped-charge.md` within
> statistical error for the power-law and 1/E laws, and is unchanged to within
> the same error for the thermochemical E law (an analytic check, no data).
> **Done when** that holds, bit-identical on 1, 2 and 8 threads, **and**
> the low-voltage `t_BD` of a read measured dataset extending into the bending
> regime (Wu and Suñé 2005 Fig. 10, [read] in #683, covers `3.2` to `5.4 V` as
> plots only with no bend; any dataset adopted gets a `docs/data-provenance.md`
> row in its own PR) is reproduced by
> the model with `σ_t` as the only free parameter, reported as a fit, not a
> prediction.

Gates before any of it is built: (1) a read measured dataset that covers the
low-voltage regime being tested;
(2) a reusable factorization upstream (M3 gap 3) or a written decision on
a lagged or analytic-kernel field (section 3); (3) a written decision on the
charge state and capture assumptions (section 1.3), since they are
`assumed`. None of these is a person's question that blocks other work; the
note is the answer the research question needed.
