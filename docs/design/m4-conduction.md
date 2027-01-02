# M4 design note: pre- and post-breakdown conduction

Status: design note for milestone M4 (`docs/roadmap.md`). No code accompanies
it. It fixes the model set, the regimes, the interfaces to M1 and M3, and the
implementation issues, so that no model is chosen by accident while coding.

## Verification status of the citations

`docs/roadmap.md` requires each citation to be checked against the paper
before it is relied on. **That check has not been done for this note.** The
equations below are the standard textbook forms, written out here so a
reviewer can follow them, and the derivations are short enough to redo. Each
source is marked with the shared citation marks defined in `CONTRIBUTING.md`
("Citation marks"). In this note, **[unchecked]** sources are either named in
the roadmap reading list or added here because the standard form is usually
attributed to them (stated at the source line), and **[re-derived]** marks
were added by #37.

The citation check of #37 found none of the six papers obtainable from its
environment (only bibliographic records and abstracts, which are not the
papers). No mark has therefore become "read". What #37
did settle is stated at each source line and in section 9. The first
implementation issue to use a model reads its paper if it can be had and
upgrades the mark; until then a parameter is not "literature".

Read for #360 (2027-01-02), each **[read]**: Lo, Buchanan, Taur and Wang,
IEEE Electron Device Lett. 18, 209 (1997), doi:10.1109/55.568766; Zhu, Ma,
Tamagawa, Kim and Di, IEEE Electron Device Lett. 23, 97 (2002),
doi:10.1109/55.981318; Xu, Houssa, De Gendt and Heyns, Appl. Phys. Lett. 80,
1975 (2002), doi:10.1063/1.1435411. What each gives is in
`docs/validation/conduction-leakage.md`, section 1.

## 1. Scope and conventions

- SI units internally. Fields `F` in V/m, energies in J (eV at the interface
  of the parameter type), currents in A, current density `J` in A/m².
- `F > 0` means electrons are injected from the cathode (the electrode at lower
  potential) and flow towards the anode. Current is reported positive for
  electron flow in that direction; the sign of the terminal current is fixed
  at the stack-I–V level (section 9, open question 6; issue #18).
- **Two coordinates.** The code (`PotentialProfile`, `ColumnDefect::z`) uses
  the `fields` coordinate `z`: `z = 0` is the electrode at the applied
  potential `V`, `z = L` (`L = thickness()`) is the grounded electrode. The
  section 2 formulas are written in a **local cathode-origin coordinate** `s`,
  with `s = 0` at the injecting electrode and `s` increasing towards the
  anode. The map is `s = L − z` for `V > 0` (the cathode is at `z = L`) and
  `s = z` for `V < 0` (the cathode is at `z = 0`). For `V = 0` no electrode
  injects and no cathode is defined; the mechanisms are not evaluated (their
  current is zero). Mechanism code converts before evaluating any integral
  written from the cathode; copying a section 2 integral onto profile `z`
  unchanged swaps the cathode and anode for `V > 0`. This is the convention of
  the `conduction.rs` module doc, "Coordinate and sign convention"; there is
  no third one.
- **Unequal electrodes (#441).** By default both electrodes are the same metal
  and the layer barrier offsets `ΔE_i` are quoted for it. `ElectrodeOffsets`
  gives each electrode a barrier shift `w_0` (at `z = 0`) and `w_L` (at
  `z = L`), the metal work function measured from that reference, so the
  barrier at the `z = 0` interface is `ΔE_0 + w_0` and at `z = L` it is
  `ΔE_{n-1} + w_L`, each from the Fermi level of its own electrode. The Fermi
  levels stay at `0` and `−qV`. The built-in contribution is the same
  uncharged stack solve as the applied voltage (linear in the voltage), shared
  out over the layers for the rise `w_L − w_0` — that is, a solve at `−V_fb`
  for the flat-band voltage `V_fb = (w_0 − w_L)/q` — and added to the
  profile. The two solves add, so an uncharged stack carries the field of a
  single solve at `V − V_fb`: the potential energy rises by `qV + (w_L − w_0)`
  from `z = 0` to `z = L`, and the applied and built-in fields cancel at
  `V = V_fb`, which is what makes it the flat-band voltage. That is zero
  field, not a flat band edge — the built-in solve leaves the layer offsets
  `ΔE_i` alone (each layer is raised by the same `w_L`), so steps of
  `ΔE_i − ΔE_{i-1}` remain at the internal interfaces at `V = V_fb`.
  The cathode is still chosen by the sign of the applied `V` alone, so
  `V = 0` still has no cathode and every current is exactly `0.0`, built-in
  field or not. This is the textbook MIS band
  diagram (Sze and Ng, *Physics of Semiconductor Devices*, 3rd ed., chapter
  4) **[textbook]**. With no `ElectrodeOffsets` the code path is the one
  without them and results are unchanged; the shift values themselves are
  `assumed` until a sourced work function is added (`docs/data-provenance.md`).
  Image-force lowering and graded layers are #440, not this.
- One **column** is the stack along `z` over one lateral cell of area `a0²`
  (cell size `a0` from M1). Conduction is computed per column and columns are
  independent in parallel (no lateral current in M4). This is the same grid as
  M1's lattice, so a defective cell belongs to exactly one column.
- `φ_B` is the barrier height at the injecting interface, `m_ox` the oxide
  effective mass, `ε` the permittivity, `t_ox` the thickness, `T` the
  temperature.

## 2. Pre-breakdown mechanisms

Each model gives the current density of a defect-free column unless noted.

### 2.1 Fowler–Nordheim tunnelling

Equation (triangular barrier, WKB, zero temperature):

```
J_FN = A · F² · exp(−B / F)
A = q³ · m0 / (16 π² ħ · m_ox · φ_B)      (φ_B in J)
B = 4 · sqrt(2 · m_ox) · φ_B^(3/2) / (3 · ħ · q)
```

Regime: the barrier is triangular only when `q·V_ox > φ_B`, i.e. the average
field `F > φ_B / (q · t_ox)`. Below that the electron exits through the far
interface and the barrier is trapezoidal (section 2.2). Thin films
(`t_ox` of a few nm) are in the direct regime over most of their working range.

| Parameter | Role | Source |
|---|---|---|
| `φ_B` | injecting barrier | `assumed` until a sourced value is chosen per material system |
| `m_ox` | tunnelling effective mass | `assumed` (also fit-dependent; do not treat as a constant) |
| `ħ`, `q`, `m0` | constants | CODATA 2022, from `lindhard::constants` through the M0 constants module (`m0-constants.md`) |

Source: Fowler and Nordheim, Proc. R. Soc. A 119, 173 (1928); [unchecked]
(added here). The solid-state form is checked against M. Lenzlinger and E. H.
Snow, *J. Appl. Phys.* 40(1), 278–283 (1969), doi:10.1063/1.1657043; **[read]**
(#683). On pp. 279–280 (Theory section, unnumbered equations), Lenzlinger and
Snow write `J = (q³ E² m / (8 π h Φ m*)) [1 / t²(y)] [π c k T / sin(π c k T)]
exp{−[4 (2 m*)^(1/2) Φ^(3/2) / (3 ħ q E)] v(y)}` with
`c = 2 (2 m* Φ)^(1/2) t(y) / (ħ q E)` and image-force variable
`y = (1 / Φ) (q³ E / (4 π ε_r ε0))^(1/2)` (using low-frequency `ε_r = 3.9`).
Setting `t(y) = v(y) = 1`, `T → 0` and `h = 2 π ħ` gives `A` (including the
`m0 / m_ox` factor) and `B` above term for term. On dry-O2 thermal SiO2 (`64`
to `500 nm`, nominal `100 nm`, `E ≈ 4.5` to `10 MV/cm`, `J = 10⁻¹⁰` to
`10⁻⁵ A/cm²` at room temperature after a `2 h` pre-conditioning drift of
about one decade, pp. 280–281, Figs. 3–6), `I` scales strictly with electrode
area over a `10:1` `A/P` variation at `7.4 MV/cm` (no perimeter component,
Fig. 3), FN slopes yield `m*/m = 0.42` (Si, `Φ = 3.25 eV`), `0.39` (Al,
`3.2 eV`) and `0.48` (Mg, `2.4 eV`), absolute currents sit `5` to `10×` below
the theoretical curve, and `80` to `420 K` temperature data (Figs. 7–8 at
`6.9` and `6.1 MV/cm`) require `m*/m = 0.96` (Si) and `0.94` (Al).

Checked in #37, [re-derived]: `B` follows from the WKB
exponent `2 ∫ κ ds` over the triangular barrier `U = φ_B − qFs`, with `s` the
cathode-origin coordinate of section 1. `A` follows
from the zero-temperature limit of the Tsu–Esaki integral (2.2) with the
linearised exponent and an electrode transverse mass `m_t = m0`, which is
where the `m0 / m_ox` placement comes from: `m_ox` enters the exponent, `m0`
the supply. A numerical integral of that limit is within 3% of the closed form
at `B/F ≈ 29` (the residual is the linearisation, which vanishes as `B/F`
grows). The form omits image-force lowering and the temperature correction,
and the papers' own treatment of them was not read. (Image-force lowering
of the tunnelling barrier is now an option, section 2.2a.) A fit of measured
slopes therefore gives an `m_ox` that depends on whether those corrections
are applied; the implementing issue must say which it uses.

### 2.2 Direct tunnelling

Equation (Tsu–Esaki, WKB transmission, finite temperature), for a barrier
profile `U(z)` that may be trapezoidal or multilayer:

```
J_DT = (q · m_t · k_B · T) / (2 π² ħ³) · ∫ T(E_z) · ln[ (1 + e^{(E_F − E_z)/k_B T})
                                                  / (1 + e^{(E_F − E_z − qV)/k_B T}) ] dE_z
T(E_z) = exp( −2 ∫_{z1}^{z2} κ(z, E_z) dz ),   κ = sqrt(2 m_ox(z) (U(z) − E_z)) / ħ
```

`m_t` is the electrode's transverse effective mass; `z1, z2` are the
classical turning points, or the interfaces where the electron is above the
barrier. Regime: any `F`, but it is the controlling mechanism where
`q·V_ox < φ_B`. At high field the integral tends to the FN result, and that
crossover is a verification target (section 6).

WKB ignores reflection at interfaces and above-barrier oscillations, so it is a
reduced-order model. Its error against the exact Airy-function solution of a
trapezoidal barrier is part of the verification plan, not assumed small.

| Parameter | Role | Source |
|---|---|---|
| `φ_B(z)`, `m_ox(z)` per layer | profile | `assumed` per layer until sourced |
| `E_F`, `m_t` | electrode | `assumed` |
| `U(z)` | potential profile | from M3 (section 5) |

**Measured in #360** (`docs/validation/conduction-leakage.md`). With the
3.15 eV barrier of Lo et al. 1997 ([read]), the 29.1 angstrom device gives
a fitted mass of 0.460 m0 over 4.24 decades. The model predicts 8.95 times
the measured gate current at 0.55 V. The other 146 points across the four
devices (2.9 to 3.6 nm) are within a factor of four. The fitted mass
depends on the one-band parabolic form and the assumed metal electrode.
The paper uses 0.55 m0 with a Franz-type dispersion. Holding the fit fixed
on Schuegraf and Hu 1994 (doi:10.1109/16.285029, Fig. 11, [read]) gives
a 309-fold underestimate at 1.9 V on 2.5 nm dry SiO2. That held-out curve
spans 4.83 decades through 2 V with the full gate voltage assigned to the
oxide (polysilicon depletion neglected). On a 4 nm HfO2 / 1 nm SiO2
stack (Xu et al. 2002, [read]) with the HfO2 offset and mass of Zhu et al.
2002 ([read]) the channel is 2.36 to 5.36 decades above the measurement, and
one fitted mass does not carry from one polarity to the other. `φ_B` and
`m_ox` therefore stay `assumed` per layer.

Source: Tsu and Esaki, Appl. Phys. Lett. 22, 562 (1973); [unchecked] (added here).
Simmons, J. Appl. Phys. 34, 1793 (1963), is the analytic alternative;
[unchecked] (added here), and not planned unless WKB proves too slow.

Checked in #37, [re-derived]: the supply function follows
from integrating the occupancy difference over the transverse wavevector
(spin factor 2 included). Its zero-temperature limit uses
`k_B T ln(1 + e^{x/k_B T}) → x`, and the resulting prefactor
`q m_t / (2π² ħ³)` reproduces the FN `A` of 2.1, which cross-checks the
prefactor independently of the paper. The claim about Simmons was not checked.

### 2.3 Poole–Frenkel emission

Equation (field-lowered emission from a Coulombic trap, the form that gives
this project its name):

```
J_PF = q · μ · N_c · F · exp[ −(φ_T − β_PF · sqrt(F)) / (k_B T) ]
```

`φ_T` is the trap depth below the conduction band (in J, as in section 1), `ε_PF` the permittivity
seen by the emitted electron (the high-frequency, optical value), `μ` the
mobility and `N_c` the effective density of states. The barrier lowering is
`β_PF · sqrt(F)` with `β_PF = sqrt(q³ / (π ε_PF))`. Regime: bulk-limited, thermally activated, so it matters at
elevated temperature and moderate field, where tunnelling is small. The note
leaves the lowering factor as an explicit named switch, not a hidden constant;
see the condition below.

Checked in #37, [re-derived]: for an electron escaping a
fixed point charge of opposite sign (a trap that is charged when empty and
neutral when filled) the barrier is `U(x) = −q²/(4π ε_PF x) − qFx`. Its maximum
lies at `x_m = sqrt(q / (4π ε_PF F))` and is lowered by exactly
`sqrt(q³F / (π ε_PF)) = β_PF sqrt(F)` (a numerical maximum agrees to 1e-9). That
is the full value, so `β_PF` above is right **for an isolated Coulomb centre**.
The **halved** lowering, `β_PF / 2 = sqrt(q³ / (4π ε))`, is the Schottky value
for an image-charge barrier at an electrode. The earlier wording, which tied
the halving to traps that are "neutral when filled", is withdrawn: those are
the traps the full value applies to. The switch is therefore
`lowering = s · β_PF · sqrt(F)` with `s = 1` for an isolated centre and
`s = 1/2` only when the image-charge (Schottky) form is the intended barrier.
Whether Frenkel 1938, or a later treatment of closely spaced centres, is the
right source for any other `s` was not checked.

| Parameter | Role | Source |
|---|---|---|
| `φ_T` | trap depth | `assumed` |
| `ε_PF` | optical permittivity | `assumed` |
| `μ N_c` | prefactor (one fit parameter, not two) | `assumed` |
| native trap density | sets whether PF is present with zero generated defects | `assumed` |

Source: Frenkel, Phys. Rev. 54, 647 (1938); [unchecked] (paper not read, not
obtainable in #37).

### 2.4 Trap-assisted tunnelling (stress-induced leakage current)

Defects generated by stress (M1's defective cells) add a two-step path:
an electron tunnels from the cathode to a trap and then from the trap to the
anode. For one trap at cathode-origin position `s_t` (section 1) and energy
`E_t`:

```
ν_in  = ν0 · exp( −2 ∫_0^{s_t} κ(s, E_t) ds )          (cathode → trap)
ν_out = ν0 · exp( −2 ∫_{s_t}^{t_ox} κ(s, E_t) ds )     (trap → anode)
i_trap = q · ν_in · ν_out / (ν_in + ν_out)             (supply-limited form, see "Net current" below)
```

The current of a column is the sum over its defective cells, with the trap
placed at the cell centre for layer `k`, and one trap per defective cell. The
profile position of that centre is `z = (k + 1/2) · a0` (section 5, M1
bridge); the integrals above need `s_t`, which is `s_t = L − z` for `V > 0`
and `s_t = z` for `V < 0`. A defect exactly on an interface is assigned to
the cell whose centre it is given by (the bridge supplies the cell, not a bare
interface position), so `s_t` never lies on a layer boundary. Regime: low field, where it sets the leakage rising
with stress; it saturates when the series of two tunnel steps is limited by
the slower step. With `N_t` generated defects in the column the leakage is
linear in `N_t` to first order, because the traps are independent channels.
That is the model-level meaning of "leakage rising with defect density" (see
section 4).

**Net current: the electrode occupation factor ([re-derived], #131).** The
form above assumes the cathode always supplies an electron at the trap energy
`E_abs` and the anode always has an empty state there. It is therefore nonzero
at `V = 0`, where no net current can flow. Treat the trap as one level at
`E_abs` seen by both electrodes, with Fermi functions
`f_c = f(E_abs − E_F,c)` and `f_a = f(E_abs − E_F,a)`,
`f(x) = 1/(1 + exp(x/kT))`. The trap occupation `f_t` obeys

```
df_t/dt = ν_in [f_c (1 − f_t) − (1 − f_c) f_t] − ν_out [f_t (1 − f_a) − f_a (1 − f_t)]
        = ν_in (f_c − f_t) − ν_out (f_t − f_a)
steady:  f_t   = (ν_in f_c + ν_out f_a) / (ν_in + ν_out)
i_trap = q ν_out (f_t − f_a) = q ν_in ν_out (f_c − f_a) / (ν_in + ν_out)
```

so the net current is the supply-limited form multiplied by `f_c − f_a`. This
is the steady state of a single spinless level that holds zero or one
electron (no Coulomb blockade). A spin-degenerate level is not the same form
with a rescaled `ν0`: see "Source" below. Consequences:

- `i_trap = 0` at `V = 0` (`f_c = f_a`) and is continuous through it.
- `E_F,a = E_F,c − q|V|` (the anode level sits `q|V|` lower in electron
  energy). At `kT → 0` the factor is 1 for `E_F,c − q|V| < E_abs < E_F,c` and 0
  outside, so only traps inside the bias window conduct. The old form is the
  inside-the-window limit (full cathode, empty anode).
- `E_abs` far above `E_F,c` gives `f_c − f_a → 0`, so the current vanishes.
- `V < 0` is handled by the same mirroring as `s_t` (above): swap the roles of
  the two electrodes and use `|V|`.

**Inputs (built in #131).** No new parameter. The profile's `U` scale is
referenced to the electrode Fermi levels (section 1 and the `conduction`
module docs): `U = 0` is the Fermi level of the electrode at `z = L`, and
the electrode at `z = 0` sits at `−qV`. So `E_F,c` and `E_F,a = E_F,c − q|V|`
follow from the profile, through the same cathode helper as the
direct-tunnelling supply function. An earlier draft of this section planned
`E_F,c` as a caller-supplied parameter; that is not needed. The temperature
is the one the `Conduction` trait already passes.

**Source (#131).** A. Campera, G. Iannaccone and F. Crupi, arXiv:cond-mat/0609403
(2006), doi:10.1109/TED.2006.887202, [read] (the arXiv preprint, TAT model,
Eqs. 6–8). Per electrode `i` they write a generation rate
`g_i = 2 ∫ ν ρ f dβ`, a recombination rate `r_i = ∫ ν ρ (1 − f) dβ` and the
current `J = q (g_1 r_2 − g_2 r_1) / (g_1 + g_2 + r_1 + r_2)`, attributed to
Iannaccone, Crupi, Neri and Lombardo, IEEE Trans. Electron Devices 50, 1363
(2003) [unchecked]. For one elastic energy (a simplification: their model is
inelastic, a Lorentzian of width Γ integrated over electrode states, and the
single-energy form is its Γ → 0 specialisation of Eqs. 6–8) with
`g_i = ν_i f_i` (no spin factor) this is exactly the `i_trap` above, so the form derived here agrees
with theirs for a spinless level. With their factor 2 it is
`2 q ν_in ν_out (f_c − f_a) / (ν_in (1 + f_c) + ν_out (1 + f_a))`: the same zero
at `V = 0`, continuity and bias window, but a magnitude between 1 and 2 times
larger. M4 keeps the spinless form; `ν0` is `assumed`, so the difference lies
inside its uncertainty. The Larcher paper remains [unchecked].

**Voltage dependence (#360).** Takagi, Yasuda and Toriumi, IEEE Trans.
Electron Devices 46, 335 and 348 (1999), doi:10.1109/16.740899 and
doi:10.1109/16.740901, **[read]**, measure an energy loss of about 1.5 eV
for the electrons of the stress-induced current in 5.8 nm SiO2. On p. 351
of the second paper they cite Yasuda, Patel and Toriumi (ref. 3) for an
apparent Fowler–Nordheim barrier near 2.2 eV for two-step elastic tunnelling
with uniform traps and refs. 2 and 18 for measurements near 1 eV
(both [secondhand]).

The elastic channel here gives apparent barriers of **0.34 to 2.59 eV**
in a 5.8 nm film with uniformly spaced traps, scanning one depth `φ_t`
at a time from 1 to 3 eV over three field windows. Coarse M1 layers can
make the Fowler–Nordheim plot non-monotone. In Fig. 4 of the second
paper, after 1.15 C/cm², the symbols give **0.910 eV** from −3.8 to
−5.2 V, taking the voltage magnitude less 1.12 V across the film and
using 0.460 m0. Over this interval the uniform model rises 0.92 to 4.94
decades more than measured for depths 1 to 2.5 eV, and 0.40 decade less
at 3 eV. Seven of ten coarse M1 plots reverse slope. The comparison
assumes the excess dominates the initial current and leaves the defect
density and ν₀ uncalibrated (`docs/validation/conduction-leakage.md` §5).

**The low-bias dip: measured in #131.** On the example of the issue (a 3 nm,
3 eV, 0.5 m0 layer, 1 eV traps, a 4 x 4 x 3 lattice, seed 9, before breakdown,
300 K):

- The net current is zero at `V = 0` and linear through it (about 1.3e-51 A at
  `1e-9 V` against 1.38e-10 A for the #15 form), so the jump is gone, and it
  rises with `|V|` where the #15 form fell (0 to 1.1 V).
- The channel alone is still **not monotone**. When a trap's level falls below
  `E_F,c` its factor saturates at 1 and the #15 fall with `|V|` returns for
  that trap (the trap riding the band). On the example the summed TAT current
  peaks at 2.5 V, falls to 3.2 V and rises again.
- In the stack I–V the 1 eV traps sit about 2 eV above `E_F,c` and carry at
  least three orders of magnitude less than direct tunnelling and
  Poole–Frenkel up to 4 V, so `I_tot` is monotone there. With 2.5 eV traps,
  which conduct, TAT dominates and `I_tot` falls with `|V|` over about 1.3 to
  2.3 V.

So the factor removes the discontinuity, not the non-monotonicity. The dip is
a property of the elastic model with band-riding traps; it is documented in
the `silc` and `stack` module docs and pinned by tests, not removed, and the
`StackError::NoRoot` residual guard of #18 stays. A visible SILC now needs
traps within reach of the electrode Fermi levels (`φ_t` close to the barrier
height); traps far above `E_F,c` contribute almost nothing in an elastic
model.

The form is the usual elastic two-step picture. Inelastic (phonon-assisted)
steps add an energy-loss term and are **out of scope** here; they are listed
as an open question (section 9).

| Parameter | Role | Source |
|---|---|---|
| `E_t` | trap energy | `assumed` |
| `ν0` | attempt frequency | `assumed` |
| `κ` profile | as in 2.2 | as in 2.2 |
| defect positions | cells | M1 (section 5) |

No source was readable for the two-rate form in #15. The net-current form
was checked in #131 against Campera, Iannaccone and Crupi (above, [read]),
whose Eq. 8 it matches for a spinless level.

### 2.2a Image-force lowering of the tunnelling barrier (#442)

An option on the profile handed to the WKB integrand, off by default (a
profile without it is bit-identical to before). `PotentialProfile::with_image_force`
adds Simmons' insulator-between-two-electrodes form [read: J. Appl. Phys. 34, 1793, Eqs. 31-34]

```text
V_i(x) = −1.15 λ s² / (x (s − x)),    λ = e² ln 2 / (16 π ε_0 ε_opt s)
```

as a piecewise-linear refinement (Chebyshev-spaced nodes, so the WKB integral
and trap-assisted tunnelling share it unchanged), and
`ImageForce::barrier_heights` returns the barrier maximum seen from each
electrode, `max U − E_F`, from the stationary point of each layer.

**The `λ` prefactor.** Simmons' paper prints `8π` (Eq. 34), as the issue
does; it follows from his Eq. 31, whose single-plane limit is `−e²/(8πεx)`,
twice the classical image energy `−e²/(16πεx)` that the exact image series
[re-derived] gives (equal to `−e² ln 2/(4π ε s)` at `x = s/2`). `16π` puts the
1.15 form within 15 % of that series for `0.1 s ≤ x ≤ 0.9 s` (tested) and is
used. Against Brewer's Fig. 3 the `8π` form fits better (below), but that
figure is read by eye and includes an unstated field solution, so it is not
independent evidence. **Decided in #458: `16π` stays the default**, because it
is the image energy of the stated problem (the exact series) and picking `8π`
to fit a figure would be tuning. `ε_opt` halved reproduces the printed form;
see `docs/literature/image-force-barrier.md`, "Decision (#458)".

Modelling choices not from the paper: one optical permittivity for the whole
stack and `s = L`; the lowered `U` is not allowed below the Fermi level of the
nearer electrode (the divergence at the electrodes is cut there), so a layer
thinner than the lowering collapses its barrier to the Fermi level and no
further. At a **fixed** `x` the form does not vanish as `s → ∞` (it tends to
the single-plane value); the midpoint lowering `−4.6 λ` does, as `1/s`.

Brewer et al., Appl. Phys. Lett. 85, 4133 (2004), Fig. 3 [read]: 15 nm SiO2,
`ε_opt` 2.5, flat band 0.7 V. The simulated silicon-side barrier falls by
0.22 eV (0.8 to 2 V) and 0.31 eV (0.8 to 3 V), read off the plot (about
±0.02 eV). The engine with the offset fixed at 3.0 eV (illustrative) falls by
0.142 and 0.208 eV with `16π`, and by 0.197 and 0.290 eV with the `8π` form.
Only the fall is compared, not the absolute value. See
`docs/literature/image-force-barrier.md`.

## 3. Post-breakdown conduction

### 3.1 Quantum point contact model

After breakdown, the conductive path is a narrow constriction. Model it with
the Landauer formula with `N` conducting modes and a logistic transmission
for a smooth barrier of effective height `Φ` and curvature `α`:

```
T(E) = 1 / (1 + exp(−α (E − Φ)))
I_QPC(V) = (2 q N / (h α)) · ln[ (1 + e^{α (E_F − Φ + qV/2)}) / (1 + e^{α (E_F − Φ − qV/2)}) ]
```

(Zero temperature, symmetric bias split; the integral of a logistic
transmission is closed form.) The spot is in series with a resistance `R_s`
(electrodes and the access region), so the voltage across the contact is
`V_c = V − I · R_s`, solved for `I` by bracketed root finding. This series
element and its solve are M4's, built once (section 4, "Series element and
drive modes"); the QPC supplies only `I_QPC(V_c)`. The
widely used simplified form in this family is
`I = I0 · sinh(α_V (V − I R_s))`.

**Relation to the `sinh` form (settled in #37 by derivation; open question 3).**
The two are **not** the same function. Put `x = α (E_F − Φ)` and `u = α q V / 2`;
the closed form is `(2qN/(hα)) · [ln(1+e^{x+u}) − ln(1+e^{x−u})]`. When the
whole bias window lies below the barrier, `e^{x+u} ≪ 1`, then `ln(1+y) ≈ y` and

```
I_QPC ≈ (4 q N / (h α)) · e^{α (E_F − Φ)} · sinh(α q V / 2)
```

which is the `sinh` form with `I0 = (4qN/(hα)) e^{α(E_F−Φ)}` and `α_V = α q / 2`.
The relative error is first order in `e^{x+u}`: 0.1% at `x = −8, u = 2`, 2.5%
at `x = −8, u = 5`. The forms diverge once the window reaches the barrier: at
`x = 0, u = 3` the `sinh` form is 6.7 times the Landauer value, which is
linear in `V` there, while `sinh` grows without bound. The closed form equals
a direct numerical Landauer integral to rounding. So the `sinh` form is the
deep-tunnelling limit of the logistic form, with the stated mapping of
constants. Whether the Miranda–Suñé paper writes its `sinh` with this mapping,
or fits `α_V` and `I0` freely, was not read.

Regime: low conductance (`G` of order the conductance quantum
`G0 = 2q²/h` times a few) with a nonlinear I–V.

| Parameter | Role | Source |
|---|---|---|
| `N` | number of modes | `assumed` |
| `Φ`, `α` | barrier height and curvature | `assumed` |
| `R_s` | series resistance | `assumed` |

Source: Miranda and Suñé, Microelectron. Reliab. 44, 1 (2004); [unchecked]
(not obtainable in #37). A repository record found in #37 lists the same
group's earlier Appl. Phys. Lett. 78, 225 (2001) as a QPC soft-breakdown model;
its abstract-level description (a constriction whose transverse subbands act
as longitudinal barriers) is consistent with this section. The paper was not
read, so it is a candidate source only.

Checked in #37, [re-derived]: the Landauer integral of the
logistic `T(E)` over the window `E_F ± qV/2` at `T = 0` is the closed form
above, including the spin factor 2 (so `α → ∞` gives `G0 = 2q²/h` per mode).

### 3.2 Conduction branch of the spot (not the breakdown regime)

**Decision (#41): M5 owns the words soft, progressive and hard.** The
soft, progressive or hard *outcome* of a breakdown is a property of the
spot's growth over time, classified by M5 from the integrated growth against a
failure current and an observation window (`docs/design/m5-thermal.md`,
section 4). M4 does not define, compute or return it. Reasons: the outcome
needs a trajectory, and M4 evaluates `I(V)` for one instantaneous state with
no history; and one definition removes the case where a spot is "soft" to M4
and "progressive" or "hard" to M5.

What M4 does need is a choice of **conduction law** for the spot at the
conductance it is handed: the QPC of 3.1, or an ohmic spot. That is a
**branch** of the model, selected by the spot's small-signal conductance
relative to `G0`:

```
branch = Qpc    if  G_spot < g_c · G0     (3.1 applies)
         Ohmic  otherwise                 (I = V_c / R_spot)
```

`g_c` is a threshold with no sourced value: it is `assumed` and exposed as an
M4 parameter. It is a modelling cut-off between two formulas. It is not a
claim about which breakdown mode occurred, and nothing in M5 reads it. The
ohmic branch has one parameter, `R_spot`, which M5 produces from its growth
state; M4 treats it (or the spot conductance) as an input. The qualitative
description of the two modes (low-conductance, nonlinear and noisy against
high-conductance and nearly ohmic; Lombardo et al., J. Appl. Phys. 98, 121301
(2005); [read] in #702) motivates having two branches, and no more. Whether
that review gives a better criterion for the cut-off than a conductance
threshold was **not settled in #37** and is settled in the negative by the
reading: p. 121301-30 lists the candidate post-breakdown spot models (a
thinned oxide, hopping, "a quantum point contact whose size is smaller than
the Fermi wavelength of the cathode electrons", a multitunnel junction under
cotunneling) without a criterion for switching between them, so `g_c` stays
`assumed`. The QPC issue (#16) repeats the
attempt when it needs the criterion.

## 4. Combined I–V

**Before breakdown.** For each column `c`:

```
J_c(V) = J_FN/DT(V) + J_PF(V) + J_TAT(V; defects of c)
I(V)   = Σ_c a0² · J_c(V)
```

The channels are **added** (parallel mechanisms through the same area), which
is a deliberate approximation. FN/DT are one mechanism (the direct integral of
2.2 contains FN, so the closed form 2.1 is used only as a check, never added to
2.2). PF and TAT are separate defect-mediated channels. Double counting
between them (a trap may be both a PF centre and a TAT centre) is an
accepted error, recorded in section 9. The alternative, a regime switch by
field, would put a discontinuity in `I(V)`, which a root-finder dislikes, so it
is rejected.

**What "leakage rising with defect density" means.** The input is the list of
defective cells per column (M1). Zero generated defects gives `J_TAT = 0` and
the stack reduces to the background `J_FN/DT + J_PF` (with native traps). Each
added defect adds an independent TAT channel, so `I` rises with defect count
`k` and, at low density, linearly in it. That is the testable statement for the
M4 done-when ("a stressed sample shows leakage rising with defect density").

**At breakdown.** The event is supplied by M1 (the breakdown path exists once
a cluster connects the electrodes). The spot is a new channel *in parallel with
the intact columns*:

```
I(V) = Σ_{c not in spot} a0² · J_c(V) + I_spot(V)
```

where `I_spot` is `I_QPC` or the ohmic form (the conduction branch of 3.2), with `R_s`. That
makes the step at breakdown: the columns the breakdown path crosses are
replaced by the spot, so the current changes by `I_spot(V)` **minus the
current those columns carried** (their background and their TAT current),
with no change in the other columns. The removed columns are small against a
conducting spot, but the step is not exactly `I_spot` (#18 tests the exact
difference). How long the step takes, and how the spot then grows, is M5.
The time axis comes from M2.

**Built in #18** as `conduction::stack` (`StackIv`): the column sum, the spot,
`G_P`, `R_s` and both drive modes, with the terminal-current sign of section
9, item 6. It measured one property of the channels that this section had
assumed: the TAT channel of 2.4 as built in #15 had no supply factor, so its
current tended to `q ν / 2` per trap as `V → 0` and fell with `|V|` at low
bias, and the stack I–V jumped at `V = 0`. **#131** added the occupation
factor of 2.4: the TAT channel is now zero at `V = 0` and continuous, so
`I_tot` has no jump. It is still not monotone in every stack: where traps
that conduct dominate, `I_tot` can fall with `|V|` over a bias range (2.4,
"The low-bias dip"). There a current-driven target has several roots and
the bisection returns one of them; the residual check
(`StackError::NoRoot`) stays as a guard. See the `conduction::stack`
module docs, "Continuity and monotonicity of the channels".

**Series element and drive modes (owner: M4, decision #41).** The circuit
around the spot is built once, here, in the stack-I–V issue (#18): the
terminal voltage is `V = V_c + I · R_s`, with the other columns (and any
parallel leakage `G_P`) in parallel with the spot branch, and `R_s = 1 / G_S`.
M5 does not build a second divider or clamp solve
(`docs/design/m5-thermal.md`, section 4). It takes `I_BD` and `V_spot = V_c`
from this circuit.

- Voltage-driven: `I(V)` is evaluated directly, with the spot current found by
  the bracketed root finder of the shared numerics (#49).
- Current-driven or compliance-limited (a clamp `I_c`): find `V` with
  `I(V) = I_target` by bracketed root finding on a monotone `I(V)`. Where the
  spot conductance changes with time (growth, M5), each call is one instant: M4
  is given `G_spot` or `R_spot` and returns `I` and `V_c`.

Both modes are used by the stack-I–V issue (#18). The current-driven solve is
also the voltage unknown of M2's constant-current stress mode, which is built on
this solve and on the FN form of section 2.1 rather than on a separate inversion
in M2 (decision in the M2 note, section 6, #39). The closed-form divider that
M5 derives for an ohmic spot (M5 section 2.1, Eq. M) is an independent check on
this solve, not a second implementation of it.

## 5. Inputs from M1 and M3

M4 states what it needs. Where an upstream issue has not fixed a type, this
section says so and does not invent that side.

**From M1 (#5), required:**

1. The cell size `a0`, the layer count `n`, and the lateral cell grid, so
   each defective cell has a column and a layer index `(ix, iy, k)`.
   **Layer-index convention for the bridge (provisional):** `k = 0` is the
   cell at the profile's `z = 0` electrode, so the trap of cell `k` sits at
   profile `z = (k + 1/2) · a0`, which is what `ColumnDefect::z` carries. The
   cathode-origin position `s` of section 1 is then derived from that `z` and
   the sign of `V`. #5 has not fixed which physical electrode `k = 0` is; the
   M1 bridge issue confirms or overrides this, and only this item changes.
   #88 kept this convention (PR #93), and #18 builds the bridge as
   `conduction::stack::cell_column_defect`: cell `(ix, iy, k)` is the defect
   `ColumnDefect { z: (k + 1/2) a0 }` in column `(ix, iy)`; layer `k = 0` is
   the one `Lattice` calls "top".
2. The set of defective cells at the time of evaluation (not only at
   breakdown), so leakage can be evaluated along a stress history.
3. The breakdown path as an ordered list of cells, and whether breakdown has
   occurred. #5 specifies the path (a shortest path with a fixed neighbour
   order) and the defect count at breakdown; it does **not** yet fix a Rust
   type, nor a way to read the defect set at an arbitrary time. M4 requires
   both; whichever #5 chooses, M4 adapts to it. It does not define them.

**From M3 (#10), required:**

1. The potential energy profile `U(z)` along each column, in J, including the
   applied voltage. For a 1-D stack the per-layer fields come from the M3
   stack solver (#34), which owns the continuity-of-`D` relation; M4 does not
   re-derive or re-implement it (section 11). M4 adds the band offset at each
   interface. The offsets are M4 parameters (`assumed`), not M3 outputs.
2. For a non-uniform geometry, the field per cell (so each column sees its own
   `U(z)`). #10 is a fitness check of geode-fem and has not fixed this
   interface; M4 needs "the field at the centre of each cell" and says so
   without choosing the sampling method.
3. Space charge from trapped electrons (optional self-consistency) is **not**
   needed by M4 and is out of scope.

## 6. Verification plan, per mechanism

Every reference characteristic is computed from the published formula in the
test, never read from a simulator's output (`CONTRIBUTING.md`, Tier B/C).

| Mechanism | Must reproduce | Reference computed from |
|---|---|---|
| FN | `ln(J / F²)` against `1/F` is a straight line with slope `−B` | the closed form (2.1) |
| Direct tunnelling | agrees with the exact transfer of a trapezoidal barrier within a stated tolerance; tends to FN as `qV_ox` rises past `φ_B` | Airy-function transmission for a linear potential (analytic) and 2.1 |
| Poole–Frenkel | `ln(J / F)` against `sqrt(F)` is a straight line with slope `s · β_PF / (k_B T)` (`s` is the lowering switch of 2.3) | the closed form (2.3) |
| TAT / SILC | linear in `N_t` at low density; zero at `N_t = 0`; saturation at the slower step; zero and continuous at `V = 0`; the supply-limited form in the full-cathode / empty-anode limit (#131) | the closed form (2.4) |
| QPC | for `α → ∞`, conductance steps by `G0` per mode; I–V odd in `V` | the closed form (3.1) |
| Conduction-branch selector | switches exactly at `g_c · G0` | the rule (3.2) |
| Stack I–V | zero-defect stack equals background; current step at breakdown equals `I_spot` minus the current of the columns the spot replaces; series circuit equals the ohmic divider (M5 note, Eq. M) | section 4 |

Edge cases to cover: the direct to FN crossover, a multilayer stack with
different barriers and masses per layer, `V = 0`, and negative `V`.

## 7. Data and provenance

Every constant or parameter needs a row in `docs/data-provenance.md`
(created by #4). From this note:

- Physical constants (`q`, `ħ`, `m0`, `k_B`): one CODATA 2022 row each, written once by #4 (see `m0-constants.md`). M4 adds none.
- All parameters in sections 2 and 3 are `assumed` at this stage. The
  implementation issues add rows when they choose values, each cited to a
  paper or left `assumed`.
- No measured I–V curve is needed by M4's verification plan. If one is added
  for validation (M6), it gets a provenance row with its uncertainty.

## 8. Decision: no sibling-engine block is reused; one shared numerics module ("a block is designed once")

Pins, licenses and what each sibling exports are in the Tier A table of
`CONTRIBUTING.md`; this note does not record its own. At those pins neither
sibling exports a Gauss-Legendre rule or a scalar root finder (lindhard has
both a rule and a bisection helper, geode-fem a bisection and a rule, all
crate-private; `lindhard`'s public `theta_quadrature` is specialised to the
scattering-angle integral and `geode-optimize`'s line search is not a root
finder). Lindhard's counter-based random stream is what M0 (#3) takes, and M4
needs no random numbers. M3 (#10) evaluates geode-fem for field solves only.

Decision: M4 does **not** take a numerical block by reference. A Gauss–Legendre
rule and a bracketed root finder exist in the siblings, but as crate-private
code, so reuse would need either an upstream change that publishes them (not
requested; it would couple an engine's public API to a few dozen lines) or a
local copy (a second design of the same block). M4 needs a Gauss–Legendre
rule for the WKB integrals and a bracketed root finder for the
series-resistance and compliance solves. Each is a few dozen lines with
analytic tests, so building them locally is the smaller departure. If a
sibling later publishes a general routine, the shared module switches to it by
pinned reference. This is a written decision as `CLAUDE.md` requires; it is not
an accident.

The two helpers are built **once, in frenkel**, in the shared numerics issue
#49, not in #13 and not per milestone. They serve three consumers: M2 (#30, the
fixed-order `Γ(t)` of the 1/E ramp), M4 (#14 and #16, WKB integrals; the
series-resistance and compliance solves) and M5 (#32, the implicit step). #49
depends only on the workspace (#2), so M2 does not wait for the conduction
trait and its parameter dependencies. #13 keeps the stack, profile and trait
types and takes the helpers from #49. No other issue may add a second
quadrature rule or root finder; a need that #49 does not cover is added to #49.

Constants (`q`, `ħ`, ...) come from the M0 constants module (#4), whose values
are taken from `lindhard::constants` (`m0-constants.md`), and are not re-listed
here.

## 9. Open questions

1. TAT: the exact form (elastic only, as here, versus phonon-assisted steps)
   and the choice of source. Decided in #15. The net-current form with the
   electrode occupation factor `f_c − f_a` is derived in section 2.4 and
   **built in #131**. It agrees with Eq. 8 of Campera, Iannaccone and Crupi
   (arXiv:cond-mat/0609403, [read]) for a spinless level; their spin factor 2
   would change the magnitude by at most a factor 2 and is not adopted. The
   low-bias dip was measured: the jump at `V = 0` is gone, a dip at higher
   bias survives and is documented (section 2.4).
2. Double counting between PF and TAT in a defect-containing column (section 4).
   **Restated in #360:** not measured; needs a read source that separates the
   two channels in one film (`docs/validation/conduction-leakage.md`).
   **Restated again in #360 (2027-01-02), with what blocks it:** it needs one
   film with the two channels separated and a known trap density. Xu et al.
   2002 ([read]) is the closest: tunnelling below about +1 V and
   Frenkel–Poole hopping above, told apart by temperature dependence only,
   with no trap density and no prefactor. Nor can this code pose the question
   on that film: the PF channel (section 2.3) is single-layer only, returns
   `OutsideRegime` for the HfO2/SiO2 stack, and ignores defects. The film
   needed is a single layer with a known trap density and a sourced `μ N_c`.
3. The QPC logistic-transmission form and the `sinh` form: **settled in
   #37**. They do not coincide; `sinh` is the deep-tunnelling limit of the
   logistic form (section 3.1), so #16 implements the logistic form and tests
   the `sinh` limit. Still open: whether the paper gives a better criterion for
   the QPC/ohmic cut-off than a conductance threshold (section 3.2). Decided in
   #16. **Restated in #360:** no such paper has been read. The three papers
   read for #360 on 2027-01-02 (Lo 1997, Zhu 2002, Xu 2002) are all
   pre-breakdown; what would close this is a read measurement of
   post-breakdown `I–V` across the range of spot conductance.
4. Interface from M1: how to read the defect set at an arbitrary time
   (section 5). Needs agreement when #5 lands.
   **Resolved in #18:** the defect set at a time is a prefix of the insertion
   order (`Detector::defects()` or the `DefectOrder` draw), and the cell to
   column bridge is `conduction::stack::cell_column_defect` (section 5,
   item 1).
5. Whether WKB is accurate enough for the thinnest stacks of interest, or the
   exact transfer-matrix result is needed for the DT channel (section 2.2).
   The verification plan measures it. **Closed in #360 for a 3 nm one-mass
   barrier:** WKB is within a factor 3.94 of the exact Airy transmission
   (prefactor only). **Multilayer, measured in #442** (`tests/conduction_barrier.rs`,
   transfer matrix with BenDaniel–Duke matching, energies where the WKB
   exponent is 4 to 14, 1 V): a monotone three-layer stack (barriers 3.0,
   2.0, 1.0 eV, 1 nm each, masses 0.5, 0.4, 0.3) is within a factor 5.2
   (`max |ln(T_wkb/T_exact)|` = 1.64, 174 energies). A **double barrier**
   (3.0, 1.5, 3.0 eV) has a resonance in its well that WKB without
   reflection cannot see: the error reaches a factor 3.4e3 (8.1 in `ln`).
   The monotone control shows a prefactor-level error. At a resonance
   the DT channel would need the transfer matrix to resolve the peak.
   **Stacks under 3 nm, measured in #553** (2026-11-14, same file, method,
   bias and `[4, 14]` exponent window): a **single 1.5 nm layer** (3.0 eV,
   0.5 m0) is within a factor 3.5 (`max |ln(T_wkb/T_exact)|` = 1.249, 263
   energies), and a **monotone 0.8 / 0.7 / 0.5 nm stack** (3.0, 2.0, 1.0 eV,
   masses 0.5, 0.4, 0.3; 2.0 nm total) within a factor 2.9 (1.066, 215
   energies). Both are monotone on purpose, so neither re-measures the
   resonance above. Thinness alone does not degrade the channel past what the
   3 nm cases already show: it stays **prefactor-level** below 3 nm.
   **Above-barrier energies, measured in #553** (2026-11-14, the single
   1.5 nm layer at 1 V, whose maximum of `U` is 3.0 eV, scanned 3.05 to
   5 eV): WKB gives `T = 1` exactly above the maximum, so the error is
   `|ln T_exact|`, and the exact transmission there is dominated by
   reflection at the lead/stack interface — a potential step *and* a
   BenDaniel-Duke mass step — which WKB omits entirely. The bound therefore
   depends on the assumed lead. With this file's convention (free-electron
   leads of mass m0 whose band bottoms lie **5 eV** below the Fermi levels)
   it is a factor 2.5 (0.911, 701 energies); at a **10 eV** depth, a factor
   3.6 (1.268). The range is **prefactor-level** at either depth, not a
   decades-scale failure — but any single number for it is partly a property
   of the assumed lead rather than of the stack, so the convention has to be
   quoted with it.
   Both #553 bounds measure transmission. The initial DT window ends at
   40 kT above the cathode Fermi level (1.034 eV at 300 K), below those
   maxima of 3.0 and 2.4 eV. Since #521 the default is adaptive and can
   extend this window. An explicit quadrature keeps its specified cut-off.
   **The image-force-lowered profile, measured in #565** (2026-11-14, same
   file and method, `PotentialProfile::with_image_force` at 100 pieces): a
   **0.8 nm layer** (1.5 eV, 0.5 m0, `ε_opt` 2.5) at 0.5 V is lowered from a
   maximum of `U` of 1.500 eV to **0.702 eV**, which — unlike either #553
   stack — is *inside* the 1.034 eV integrated window, so this bound is one
   that does reach the integrand. It stays **prefactor-level**: a factor 3.3
   (`max |ln(T_wkb/T_exact)|` = 1.197, 319 energies) in the `[4, 14]`
   exponent window, and above the lowered maximum a factor 3.4 (1.231, 701
   energies) at the 5 eV lead depth and 5.7 (1.746) at 10 eV — the same
   lead-depth dependence, and the same order, as the unlowered above-barrier
   case. Lowering does not degrade the channel: the *same* stack unlowered is
   slightly worse in the deep window (a factor 4.0, 1.380, 494 energies),
   because lowering thins the barrier the exponent integrates over. The
   figures are unchanged at 200 pieces and from `n_per` 4 to 32, so they are
   WKB-vs-exact statements rather than discretisation artefacts.

   **Which shipped stacks have a well? (#936)** The 1/2/1 nm mirror test at
   ±2 V warrants a DT warning. Inside the integration window, WKB and
   transfer-matrix transmissions differ by orders of magnitude at both
   signs, even with image-force lowering. Reproduce the survey with
   `cargo test -p frenkel --test conduction_barrier wells -- --nocapture --test-threads=1`.
   [Section 19](#19-well-intervals-and-transmission) gives the test, energy
   ranges, sampling and limits. The columns give the well layer counted
   from zero at the voltage electrode, with lowering off and on. Thicknesses
   are in nm. The survey is in `crates/frenkel/tests/conduction_barrier/wells.rs`.
   Library paths start at `crates/frenkel`. Test filenames refer to
   `crates/frenkel/tests` or, for the CLI, `crates/frenkel-cli/tests`.

   | Stack and input source | Applied V | Off | On |
   |---|---|---|---|
   | #442 and #553 monotone / #442 double barrier in `conduction_barrier.rs` | +1 | none / L1 | none / L1 |
   | 2/2 gate in `examples/stack_mc_polarity.toml`, `docs/usage.md`, `crates/frenkel/examples/m8_polarity.rs`, `stack_conduction.rs`, `polarity_validation.rs`, CLI `stack_polarity.rs` | ±2, also ±1.5, ±3, ±4, ±5 | none | none |
   | 1/2/1 mirror in `stack_conduction.rs` and 2/2/2 mirror in CLI `stack_polarity.rs` | ±2 | L1 | L1 |
   | 6 nm linear film in `crates/frenkel/examples/m8_graded_film.rs` | +2 at 2, 3, 4, 6, 8, 12, 24 steps. Also +3, +4, +5, +6, +6.5 at 6 steps | none | none |
   | HfO2/interlayer 2/1, CLI `structure_file.rs` conduction run | +2 | none | none |
   | Asymmetric 3/2/1 and reverse in `polarity_validation.rs` | ±6, ±9 | none | none |
   | Same with interface steps in `conduction_interface_steps.rs` | 0, ±0.5, ±1.5, +2, ±3, ±4, ±5 by case | none | none |
   | Casperson Si3N4 or HfO2 around Al2O3, Al electrode shift d in `polarity_validation.rs`, `docs/validation/polarity-stack-data.md` | ±5.5, ±8.8 and each plus d | none | none |
   | Same sources, split Al2O3 instead of electrode shifts | ±5.5, ±8.8 | L2 only for Si3N4, d = 1.6 eV | same |
   | 8 nm steps and crest, then Fig. 2.4 steps and triangle in `conduction_graded.rs`, `docs/reports/m4-graded-barriers.md` | +2, +3, +4 then +0.5 to +5 by 0.5, +6, +8 | none | none |
   | Grading checks in `conduction_graded.rs`, `conduction_dt_window.rs`, CLI `conduction_window.rs` | −1, 0, +0.5, +1, +1.5, +2.5, +3, +4 by case | none | none |
   | Radial 2/2 and graded 4/2, CLI `examples.rs` and library `stack_radial.rs` | ±2, −1.5, 0 for 2/2 and +2 for 4/2 | none | unsupported |
   | **Additional assumptions** for the following profiles | | | |
   | 1/4 and 1/1 bilayers and interlayer sweeps in `src/stack_validation.rs`, `stack_interlayer.rs`, `stack_layer_laws.rs`, including SiO2/high-k (1–4)/1 | +5 | none | none |
   | `examples/stack.toml`, `examples/stack_coaxial.toml` (1/2), `examples/stack_mc.toml` (2/3) and CLI `examples.rs` | +1.5 (also −1.5, 0 radial), +2 | none | none planar, unsupported radial |
   | Five layers in `src/fields.rs` and `src/stack_validation.rs` | +2.3 | none | none planar, unsupported radial |
   | HfO2/interlayer in `docs/usage.md` and CLI `structure_file.rs` (2/1), `structure.rs` (3/1) | +1 | none | none |
   | 1.5/2/1.5 in `conduction_silc.rs`, intact profile with assumed DT supply | ±1 | L1 | L1 |
   | Floating plate in `src/stack_validation.rs` | +1.2 | no series path | n/a |
   | Parallel gap paths in `m8_interconductor.rs` and `stack_layer_laws.rs` | fields and gaps in §19 | n/a | n/a |

6. Sign and direction conventions for negative bias (section 1): fixed at the
   stack-I–V level (#18).
   **Resolved in #18:** the terminal current is positive for `V > 0` and
   negative for `V < 0`. Mechanisms return a non-negative magnitude and the
   stack multiplies the column sum by `sign(V_c)`; `I_QPC` and `G_P V_c` are
   odd. The profile is built for the signed voltage, so an asymmetric stack
   gets a different `|I|` at `−V`.
7. `docs/architecture.md` does not exist yet (#4); link this note from it later.

## 10. Implementation issues

Implementation work is filed on the issue tracker with titles beginning
`M4: ` (see `docs/roadmap.md`). The tracker lists them and their dependencies.
The small mechanisms (FN, DT, PF) are batched into one issue; TAT and QPC each
get their own because each has an open question that needs a source check.

## 11. Decision: one layer type and one per-layer field solve ("a block is designed once")

Decided in #40. Two implementation issues described a layered stack: the M3
1-D stack solver (#34, `docs/design/m3-fields.md`, "1-D multilayer stack
solver") and the M4 interface issue (#13). Both need a layer's thickness and
relative permittivity, and both need the per-layer field from the
normal-`D` interface condition (`eps_i E_i = const`, with the interface-charge
form for trapped charge). That relation has one owner.

- **M3 (#34) owns** the layer geometry and dielectric data (`t_i`, `eps_i`),
  their validation (positive, finite, non-empty stack), and the field solve
  (`E_i`, `V_i`, interface fields). It is the only place in the tree that
  applies `eps_i E_i = const`.
- **M4 (#13) owns only** the conduction-specific data of a layer: the
  electron-affinity (barrier) offset and the effective mass. A conduction
  layer is #34's layer plus those two fields, by composition or by a type that
  holds #34's layer; it does not define a second `t`/`eps_r` pair or repeat
  the validation. The potential-energy profile `U(z)` is built from #34's
  per-layer fields plus the interface band offsets. #13 does not compute
  fields.
- **Ordering:** #13 depends on #34 (and so, transitively, on #2). #15, which
  already waits on the M3 solver issue, is unchanged.
- **Not taken:** letting M4 proceed with a local `eps_i F_i = const` and
  deleting it when #34 lands. M4 has no need to run before M3's analytic
  solver, which is a short closed form, so the temporary copy would buy
  nothing. If a schedule reason ever requires it, that is a new written
  decision here, naming the copy to delete.
- **Layer-type location:** the concrete type's module follows #34 and the
  layout from #2; #13 imports it. If #34 stays on plain SI `f64` because the
  M0 parameter type (#4) has not landed, #13 inherits that and migrates with
  it.

Check: the field relation is derived only in the M3 note (the owner); this
note refers to it and does not restate the derivation.

## 12. External network of the stress (#346)

A stressed film often shares its supply node with other conducting elements.
`frenkel::network` adds the smallest model of that: a ladder of nodes fed
through the source resistance of `SeriesCircuit` (reused, not redefined),
joined by line segments of resistance `r_seg`, each node carrying one shunt
(a linear conductance, an ohmic or QPC broken spot from §3, or any intact-film
leakage law). The delivered voltage at the sample node is the constant drive
of the integrator.

- **Solve.** Linear lumped (`r_seg = 0`): the closed-form divider. Nonlinear
  lumped: one scalar `bisect_rel` on `[0, V_src]`. With line resistance: Newton
  on the node-voltage vector, one tridiagonal solve per step. The Thomas solve
  lives in `numerics::linear` (the only linear algebra added). Non-convergence
  is an error.
- **Largest N.** The segment resistance is fixed, so adding a spot extends the
  line and the delivered fraction falls monotonically (Rayleigh monotonicity,
  [textbook]). Doubling then integer bisection finds the largest `N`; a target
  still met at the caller's bound is refused, not capped.
- **Checks.** The lumped divider; the discrete ladder's cosh recurrence
  (≤ 1e-10); the continuous cable solution, approached at second order
  (observed order in (1.8, 2.2), cell-centred nodes with a half-cell source
  resistance); `N_max = floor((1/f - 1)/(R_s g))` in the lumped case.
  Citation mark: the cable equation is [textbook]; no paper was read.
- **Not included.** The `[circuit]` CLI section and summary fields (shared
  with the series-element request, M6); the spot-resistance distribution as a
  function of compliance; transient or capacitive line behaviour; feedback of
  the sample's own leakage growth during stress. The sample is evaluated at its
  pre-breakdown state.
- **Spot resistances** come from a caller list, drawn with the crate's seeded
  streams; no new random stream is introduced.

## 13. Graded layers (#445)

A graded layer (affinity offset, mass and permittivity varying with position)
is expanded by `conduction::graded::GradedLayer::expand` into `n` thin uniform
`ConductionLayer`s sampled at their midpoints. The stack solve of section 11
then enforces `D = eps0 eps_r(z) E` across them, so `fields.rs` is unchanged,
and WKB, the Tsu-Esaki supply and the quadrature are reused (no second
solver; Airy-type closed forms for parabolic grading were rejected). The
quantity profile is `start + (end - start) s + 4 bow s (1 - s)`; the choice of
grading is the caller's and is not a published law. The discretisation is a
staircase, first-order convergent near turning points. Results and the
trap-assisted comparison: `docs/reports/m4-graded-barriers.md`.

## 14. Interface steps (#471)

`InterfaceSteps` gives each internal interface a signed potential step `s_j`
(eV in the constructor, J inside), `j = 0 .. n-2` between layer `j` and
`j + 1`, each a `Parameter` with its own source, no default and no fit. It
describes a band-lineup deviation at the interface (an interface dipole) that
the bulk `ΔE_i` do not. A step at an electrode interface is the
`ElectrodeOffsets` of section 1 and is not a second type. **[textbook]**: the
dipole at a heterointerface as a jump in the vacuum level, e.g. Sze and Ng,
*Physics of Semiconductor Devices*, 3rd ed., chapter 4.

**Convention.** `U` just on the far-end side of interface `j` exceeds `U` just
on the near side by `ΔE_{j+1} − ΔE_j + s_j` (plus the field terms, which are
continuous in `φ`). A positive step raises the barrier an electron meets
going towards increasing `z`.

**Derivation of where the steps go.** Requirements: the electrode barriers
stay `ΔE_0 + w_0` and `ΔE_{n-1} + w_L` (each is a measured input of its own),
and the Fermi levels stay at `0` and `−qV`. Let `c_i = s_0 + … + s_{i-1}`
(`c_0 = 0`) and `S` the sum of all steps. Raise layer `i` by `c_i + (w_L − S)`
and add the built-in potential for the rise `w_L − w_0 − S` (the same
uncharged solve as for `ElectrodeOffsets`, whose `U_bi(L) = 0`). Then
`U(L) = ΔE_{n-1} + S + w_L − S = ΔE_{n-1} + w_L` and
`U(0) + qV = ΔE_0 + w_L − S + (w_0 − w_L + S) = ΔE_0 + w_0`. So the sum of
the steps cannot be absorbed in the layer edges; it enters the built-in
potential, and a step shifts the built-in field in every layer.

**Equivalence.** Steps `[s]` with shifts `(w_0, w_L)` are the same stack as
no steps, layer 1 raised by `s` and the far shift lowered to `w_L − s`
(tested). The type exists for the provenance of the number, not for new
physics. **Mirror:** reversing the layers, the order of the steps, their signs,
the electrode shifts and `V` reproduces the run (tested). All-zero or absent
steps take the path of section 1 bit for bit. `injection.rs` reads the same
segment edges as the conduction integral, so the cathode barrier and the
delivered energy see the step (tested).

## 15. Semiconductor electrode (#472)

`conduction::semiconductor` holds the electrostatics of a doped electrode:
the charge-sheet (Brews) surface field, with Boltzmann statistics and complete
ionisation, in a 1-D Poisson solution (Sze and Ng, *Physics of Semiconductor
Devices*, 3rd ed., ch. 4 [textbook]). The gate equation
`V - V_fb = psi_s + eps_s E_s / C_ox` is solved for `psi_s` with
`numerics::bisect_rel` (bracketed by `[0, V - V_fb]`); `V_fb = (Phi_M -
Phi_S) / q` with a mid-gap intrinsic level. `StackIv::with_semiconductor`
builds the profile at the voltage that leaves `V_ox = V - V_fb - psi_s` across
the dielectric and sets the electrode offsets from the two work functions, so
the stack solve itself is unchanged and a stack without the call is
bit-identical. The profile's Fermi level at the semiconductor is the one that
keeps the surface conduction-band edge at its flat-band distance from it, which
is the electron supply from the conduction band; the energy delivered when the
semiconductor is the anode is referred to that band edge (`q|V_ox|` less
`E_c - E_F`, floored at 0). Not modelled: carrier transport in the semiconductor, poly-gate depletion, quantum
confinement, interface charge. For `0 < |V| < |V_fb|` the sign of the profile drive parameter `V - psi_s`
can differ from the sign of `V`. The profile's own cathode then is not the
electron source of the contacts; the hole source is fixed by the sign of `V`
(#520), with the supply separation taken from the contacts. The drive
parameter is not the dielectric drop `V - V_fb - psi_s`.

## 16. Hole conduction (#470)

**What it adds.** An optional valence-band profile per layer and the hole
tunnelling current through it, reported beside the electron one by
`StackIv::hole_current_density` and by `Injection::hole_flux` and
`Injection::hole_layer_energy`. Direct tunnelling only: Fowler–Nordheim and
Poole–Frenkel for holes are not built.

**Formulation (own derivation, no paper read for it).** A hole's potential
energy is minus an electron's. A layer whose valence-band edge lies `φ_h`
below the electrode Fermi level at zero field presents a hole barrier `φ_h`
exactly as a conduction-band offset `ΔE` presents an electron barrier, and the
potential `-qφ(z)` of the applied bias enters with the opposite sign. So the
hole problem under bias `V` is the electron problem of the layers' *hole view*
(`φ_h` as the offset, the hole mass as the mass) under bias `-V`: the source of
holes is the anode, and the profile, the Tsu–Esaki supply function and the
WKB quadrature of section 2.2 are used unchanged. This is the one
implementation of the integral (section 8), not a second one. The barrier
relation `φ_h = E_g - ΔE` for electrodes of one metal and the WKB exponent are
**\[textbook\]**: S. M. Sze and K. K. Ng, *Physics of Semiconductor Devices*,
3rd ed. (Wiley, 2007), chapter 4 (not re-read for this section).

**Consequences, tested** (`tests/conduction_holes.rs`): with valence inputs
equal to the conduction ones the hole current at `-V` equals the electron
current at `+V` to rounding; the hole current of a stack at `+V` equals that
of the reversed stack at `-V`; for one SiO2 film in the triangular regime
`ln(J_h / J_e) = -(S_h - S_e)` to within 0.3, with `S = 4 sqrt(2 m) /
(3 q ħ F) [φ^{3/2} - max(φ - qFt, 0)^{3/2}]` the WKB exponent at the Fermi
level; electron results are bit-identical with or without valence inputs.

**Energy delivered.** `Injection::hole_layer_energy` applies the convention of
`layer_energy` (ballistic carriers; `q|V|` at the layer touching the sink, the
kinetic energy above the band edge behind an internal interface) to the hole
problem. As for electrons, the use of an internal interface is `unverified`.
The hole energy is measured on the profile's own scale, as the signed
separation of the electrodes' Fermi levels, clipped at zero
(`max(q(ψ_s − V), 0)` for a metal receiver at the origin with the semiconductor
at the far end), on both sides of the zero-profile-drive point `V*`, so it is
continuous there. The previous head applied the contact shifts on one side of
`V*` only, which jumped the reference by `qψ_s`. The quantity is a
profile-reference separation, not the separation of the true contact chemical
potentials.
`injection` reports the hole flux at `V*` too: the electron profile has no
cathode there, but the hole source is still fixed by the sign of `V`. This is
the existing Fermi-referenced proxy made consistent, not a validated mean
arrival energy (#520).

**Not covered.** The hole channel is not added to the terminal current
`IvPoint::i_total` (so no electron result changes). Electrode offsets shift
conduction-band barriers only; a hole solve on a stack with them is refused,
because how a work function enters the hole barrier is not modelled (a
semiconductor electrode is the exception, section 17); the
interface steps of section 14 shift conduction-band edges only and are refused
for the same reason. A semiconductor electrode (section 15), whose carrier supply differs
per sign, takes the valence-band supply of section 17 (#474); the former
refusal, `HolesWithSemiconductor`, is no longer returned. The 1/E law
stays field-only (`docs/design/m2-kinetics.md` section 2.2).

## 17. Valence-band supply at a semiconductor electrode (#474)

`with_holes` and `with_semiconductor` compose. The hole problem is built as in
section 16 (the layers' hole view under the reversed voltage, no second
quadrature or supply function), at the dielectric voltage `-V_ox` of section
15. A barrier is measured from an electrode Fermi level to a band edge, so an
electrode work-function shift `s` raises the electron barrier by `s` and
lowers the hole barrier by `s` (Sze and Ng, *Physics of Semiconductor
Devices*, 3rd ed., ch. 4 [textbook]); the hole view therefore takes the
`ElectrodeOffsets` of the semiconductor stack with the sign reversed. The hole
supply at the semiconductor is the one at its Fermi level, whose distance to
the valence edge `E_F - E_v = E_g - (E_c - E_F)` is the band-edge reference of
the hole energy delivered when the semiconductor is the destination of the
holes (floored at 0), as `E_c - E_F` is for electrons. Electron results are
unchanged bit for bit by the hole channel. `HolesWithSemiconductor` is no
longer returned; electrode offsets without a semiconductor, and interface
steps, are still refused for holes. Not modelled: hole transport in the
semiconductor, minority-carrier supply limits in inversion (the supply is the
Fermi-level supply, as for electrons), poly-gate depletion. The sign
convention of the hole-side shift is derived here from the band picture and is
`unverified` against a published hole-barrier table for a metal-oxide-silicon
stack.

## 18. Coaxial cylindrical shells: the radial tunnelling path (#753)

**What it adds.** A `PotentialProfile` can be built from the shared
charge-free radial solve of M3 (#752, `fields::CoaxialStackSolution`):
`PotentialProfile::coaxial`, or `PotentialProfile::with_geometry` with the
electrode offsets and interface steps of sections 1 and 14, whose built-in
field is then the same radial solve at `-V_fb`. `StackIv::with_geometry` puts
the stack I–V of section 4 in that geometry. Planar profiles, inputs and
results are unchanged bit for bit.

**Profile.** `z` is the radial depth from the inner electrode (at `V`) to the
grounded outer one, the coordinate of the M3 solve. In shell `j` the
electrostatic potential is the logarithmic one of #752, so with
`r_j = r_inner + z_start` and `k_j = ln_1p(d_j / r_j)`

```text
U(z) = u_start - (u_start - u_end) ln_1p((z - z_start) / r_j) / k_j
```

and `dU/dz = q E_r(r)` falls as `1/r` in the shell (`local_slope`); the slope
of a segment is its mean over the radial path. The cathode rule of section 1
is unchanged: `V > 0` injects from the outer electrode inwards, `V < 0` from
the inner one. The electrodes are not each other's mirror image, so a
symmetric layer stack carries different currents at `V` and `-V`, by
`O(L / r_inner)`, and the mirror shortcut of the stack is not taken.

**Action.** The WKB exponent of section 2.2 is `2 ∫ κ dr` along the physical
radial distance. With `t = ln(r / r_j)`, `dr = r dt` and `U` affine in `t`,
so `g = U - E` is linear in `t` as it is linear in `z` for a planar layer:

```text
∫ sqrt(g) dr = ∫ sqrt(g) r_j e^t dt
```

which is the planar integral with the smooth weight `r_j e^t`. The
substitution `σ = sqrt(g)` is made in `t`; on the forbidden stretch of a piece

```text
∫ sqrt(g) dr = (r_hi k_j / |dU|) ∫ 2 σ² e^{t(σ) − t_hi} dσ,   t(σ) = t_hi + (hi - σ²) k_j / dU
```

with `dU = u_start - u_end` and `hi`, `t_hi`, `r_hi` the larger end value of
`g` with its coordinate and radius. The turning point is exact (a zero of the
linear `g(t)`), a material interface is a piece boundary with its own mass and
its own `k_j`, and the integrand is `σ²` times an exponential that varies by
at most `e^{len_t}` over the stretch. The one Gauss–Legendre rule (section 8)
is used at the order the channel already has; order 16 agrees with a direct
integration of the logarithmic barrier to `1e-12` on shells with
`r_outer / r_inner` from 1.05 to 10, and with order 64 to `1e-13`. The
trap-assisted channel (section 2.4) takes the same integral from an electrode
to a trap.

**Reference surface.** A mechanism's current density is referred to the
injecting shell boundary, the cathode (`PotentialProfile::cathode_radius`). In
a steady state the current per unit axial length is the same at every radius,
`I/L = 2 π r J(r)`, so `J(r) = (r_cathode / r) J`. \[textbook\]: charge
conservation, `div J = 0`, in cylindrical symmetry. The stack multiplies the
column densities by the lateral area `a0²` of the lattice as in a planar
stack, so its currents are those through a patch of the cathode surface of
that area; the current per unit axial length of the whole circumference is
`2 π r_cathode J`.

**Fowler–Nordheim.** The closed form of section 2.1 takes a uniform field and
is refused for a coaxial profile. The radial path keeps the WKB picture:

```text
J = A F_inj² exp(-S),   S = 2 ∫ κ dr at the cathode Fermi level
```

with `F_inj = |dU/dz| / q` the local field at the injecting shell boundary and
`A` the prefactor of section 2.1, using the mass and barrier of the injecting
shell. The action sums the forbidden parts of every shell with its own mass.
This form is \[re-derived\] from section 2.1 using the radial action for the
exponent. No paper on emission from a cylindrical surface was read. For a
single shell as `r_inner -> ∞`, `F_inj -> F` and `S -> B / F`, so the path
tends to the closed form. The injecting barrier
must be positive and the anode barrier must lie below the cathode Fermi level.

**Planar limit, measured** (`crates/frenkel/tests/conduction_stack.rs`): each
radial current density tends to the planar one with a first-order difference
of either sign, and the geometric mean of the two polarities has no
first-order term. On one 4 nm shell (3 eV, 0.5 m0, at 1 V) the
direct-tunnelling density differs by `+3.66e-2` with the inner electrode
injecting and `-3.53e-2` with the outer one, at `L / r_inner = 0.05`, and the
difference halves at every doubling of the radius. For Fowler–Nordheim (5 nm,
3 eV, 6 V) the same points are `+0.43` and `-0.30`: the same order, with the
exponential sensitivity of section 2.1 to the local field.

**Planar-only options.** Image-force lowering (section 2.2a, the two-plane
image potential), a semiconductor electrode (section 15, planar MIS
electrostatics), Poole–Frenkel (section 2.3, one uniform field) and the
closed-form Fowler–Nordheim coefficients are refused with an explicit error
(`ConductionError::PlanarOnlyOption`, `StackError::PlanarOnlyOption`) instead
of being evaluated at a mean field. A local-field Poole–Frenkel form
integrated over a shell is not decided here.

## 19. Well intervals and transmission

### What counts as a well

For the survey in §9 question 5, build the uncharged profile at the **signed**
bias. At each face of an interior layer require a drop in electron potential
energy `U` from its neighbour into the layer (more than 1e-12 eV to exclude
roundoff). Use the preceding layer's `u_end` and following layer's `u_start`
as the two outside values, each compared with the inside value at that same
interface. A single lookup at the boundary loses one side
(`src/conduction/profile.rs`). Let `R` be the lower outside value and `F`,
`C` the minimum and maximum inside. For **F < E < R**, carriers can propagate
in part of the layer while both neighbours are forbidden at the interfaces.
For **C < E < R** the whole layer is allowed. A tilted layer can have the first
interval alone. This test excludes single-interface turning regions, including
sawteeth from discretising a monotone grade. A bilayer has no interior layer.

Each expanded grading step is a layer. Group image-force segments by
`Segment::layer` and take extrema over all their endpoints. Lowering uses
one assumed optical relative permittivity **2.5** across the stack and 200
cosine-spaced intervals plus interface nodes (`src/conduction/image_force.rs`).
The original runs use bare profiles. The lowered runs test sensitivity.
Coaxial shells support only the bare check, with extrema at the shell faces.

### Transmission results

The table uses eV relative to the cathode. Subtract `max(0, −V)` eV from
energies on the profile scale. The free-electron leads have mass m0 and band
bottoms 5 eV below their respective Fermi levels (−V and 0 eV before shifting).
The DT window starts at −5 eV. Its top comes from
`DirectTunnelling::current_density_with_window`. The adaptive runs used 40 kT
(1.0341 eV at 300 K, 1.4241 eV at 413.15 K for the two ±2 V mirrors).
Casperson's polarity comparison fixes 120 kT (3.1022 eV at 300 K).
Every well interval overlaps its DT window. The split cases lie wholly
inside it. In the other cases the DT cut-off falls within the well interval.

Scan the open well interval and the entire DT window **independently**, each
at 4096 uniformly spaced bin midpoints. Each result gives the eligible count
and sampled maximum of `|ln(T_wkb/T_exact)|`. Require propagation in both leads
and WKB exponent in **[4, 14]** (`DEEP`, #442). For the same profile use
BenDaniel–Duke transfer matrices with 400 constant midpoint slices per bare
segment or 8 per lowered segment. Doubling those counts changes every sampled
maximum by less than 0.001. Narrow resonances can fall between samples.
“Empty” means zero eligible energies. In each such interval even the exponent
at its upper edge is above 14, and the exponent only increases towards lower E.

| Stack, bias | Lowering | Well (F, R) | C | Well scan | DT scan |
|---|---|---|---:|---:|---:|
| #442 double, +1 V | off | (0.786, 2.286) | 1.214 | 2063, 8.238 | empty |
| | on | (0.625, 2.125) | 1.054 | 3003, 11.583 | 13, 1.719 |
| 1/2/1, ±2 V | off | (0.337, 1.837) | 0.663 | 2426, 9.243 | 303, 9.192 |
| | on | (0.184, 1.684) | 0.510 | 3274, 10.273 | 599, 9.917 |
| 2/2/2, ±2 V | off | (0.411, 1.911) | 0.589 | 546, 2.800 | empty |
| | on | (0.325, 1.825) | 0.503 | 844, 2.020 | empty |
| SILC geometry, ±1 V | off | (0.942, 2.442) | 1.058 | 1162, 2.463 | empty |
| | on | (0.833, 2.333) | 0.948 | 1671, 12.090 | empty |
| Si3N4, split, −8.8 V | off | (−3.706, −3.306) | −2.400 | empty | 571, 1.697 |
| | on | (−3.749, −3.349) | −2.400 | empty | 500, 1.246 |
| Si3N4, split, −5.5 V | off | (−1.566, −1.166) | −0.750 | empty | 301, 2.276 |
| | on | (−1.609, −1.209) | −0.750 | empty | 249, 2.087 |
| Si3N4, split, +5.5 V | off | (−0.750, 0.466) | 0.066 | empty | 425, 1.809 |
| | on | (−0.788, 0.423) | 0.023 | empty | 379, 1.588 |
| Si3N4, split, +8.8 V | off | (−2.400, −0.800) | −1.094 | empty | 582, 1.300 |
| | on | (−2.438, −0.838) | −1.094 | empty | 527, 1.288 |

Each ± row gives the result **per sign**. The 1/2/1 maxima on the well grid
occur at 1.160 and 0.527 eV, both inside the DT window with the whole
middle layer allowed. This is the case to prioritise for a transfer-matrix
channel. Both peaks are high above the cathode Fermi level, where the supply
is small. The #442 maxima on the well grid and the large
lowered SILC discrepancy lie above their DT cut-offs. The different grids
also explain why the bare #442 maximum differs slightly from §9's original
701-point scan. For split Al2O3 all eligible DT samples lie outside the well.
The empty intersections leave transmission at larger exponents untested.
These comparisons say nothing quantitative about integrated current.

### Inputs and limits

- The 2/2 gate layers have (relative permittivity, offset in eV, mass in m0)
  (3.9, 3, 0.5) and (20, 1.5, 0.3). The CLI also reverses them at ±2 V,
  splits the first into four identical steps or shifts the far electrode
  by +0.5 eV at +2 V. The radial gate tests use a 20 nm inner radius.
  `stack_radial.rs` adds electrode shifts (+0.3, −0.2) eV at −1.5 V
  (also planar) and 0 V. The mirror tests flank the second layer with the
  first material. The SILC check uses 0.2 m0 in the middle and adds the
  assumed DT leads to the trap test's profile. The M8 film grades all
  three parameters linearly between the gate values. Its prescribed
  energy and rate studies supply no band diagram.
- For Casperson use Table 2.1 as recorded in
  [the polarity validation](../validation/polarity-stack-data.md).
  From Al to Si the barriers are 2.4/2.8/2.4 eV (4 nm each, permittivities
  7.6/9/7.6) or 1.5/2.8/1.5 eV (6 nm each, 40/9/40), mass 0.3 m0.
  For d = 0.4, 0.8, 1.6 eV apply electrode shifts (d, 0) and solve both
  at the quoted voltages and at those voltages plus d in volts, so the
  latter have the quoted **acting** biases. Alternatively set both shifts
  to zero and split the alumina equally at 2.8 + d/2 then 2.8 − d/2 eV.
  Only d = 1.6 puts the second half below both neighbours in the nitride
  stack. At d = 0.8 it ties the final nitride. The remaining asymmetric
  and graded fixtures follow the tests in §9, including both face offsets
  and all five masses of the Fig. 2.4 sweep. Varying lead depth there
  leaves U unchanged.
- **Field-only profiles with added assumptions.** For unnamed materials
  use 3 eV and 0.5 m0 throughout. The 5 V tests use permittivities 8/4,
  8/8 or (32, 24, 16, 12, 9)/8, the CLI field examples 3.9/22 (inner
  radius 10 nm for shells), and the CLI Monte Carlo 5/3.9. For SiO2/high-k
  (3.9/21) assume HfO2 for high-k. The JSON files list bottom first,
  so solve HfO2/interlayer (25/3.9) from the top. For both use SiO2 and
  HfO2 offsets to Si of 3.2 and 1.4 eV (RW15 Table 1 in `src/materials.rs`)
  as illustrative barriers with masses 0.5 and 0.3 m0. The explicit 2 V
  structure run instead supplies 1.5/3 eV and 0.3/0.5 m0. These are
  individual choices within distinct fixtures. The catalog spans 1.3–2.0
  eV for HfO2 and 1.6–2.8 eV for Al2O3. No unique lineup follows from
  permittivity. In particular, the five-layer field check at +2.3 V
  (also run as shells around a 10 nm electrode) lacks material assignments.
  Its result only covers the assumed uniform barrier. The +1.2 V divider
  has an intervening floating conductor, so there is no continuous
  dielectric DT profile.
- **Lateral gaps (#374).** In `tests/common/interconductor.rs` the bulk
  and cap-interface rows each span the same gap in parallel. The
  `stack_layer_laws.rs` SiCOH weakening sweep puts **each** path at
  5 MV/cm across 1 or 4 nm (0.5 or 2 V) at 150 °C. The FSG/SiN case
  puts both paths at 3.13, 2.5, 1.88, 1.25, 0.63 MV/cm across 4 nm at
  250 °C. The FSG bulk uses 3.7 and the interface law uses a fitted 4.9.
  `m8_interconductor.rs` has a uniform SiCOH gap at 5 MV/cm across
  1, 2, 3, 4 or 100 nm at 150 °C, the 4 nm temperature comparison
  at 125, 150 and 175 °C, and projection to 0.5 MV/cm across 4 nm.
  The Chen comparison uses 4, 4.5, 5, 5.25, 5.5 MV/cm across 100 nm
  (40–55 V) at 150 °C, comparing the endpoints. Suzumura uses a
  200 nm FSG/SiN gap for the 0.63–3.13 MV/cm sweep at 250 °C and a
  140 nm SiOC/SiC(N,O) gap at about 2.9, 3.6, 4.3, 5 MV/cm and 125 °C
  (`src/kinetics/sqrt_e.rs`, `docs/reports/m8-interconductor.md`).
  None puts bulk, interface and cap in series. The catalog gives no
  conduction offset for SiCOH, SiC(N,O) or the interface. A Schottky
  or activation energy cannot supply that missing input.
