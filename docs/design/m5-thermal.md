# M5 design note: electro-thermal damage and progressive breakdown

Status: design note (issue #12). No code. Written against the scope of the M4
conduction note (#11), whose types are not yet fixed. M4 owns the conduction
models; this note only states what M5 needs from them.

## 0. Verification status of citations

`docs/roadmap.md` requires every citation to be checked against the paper
before it is relied on. This note marks each source:

- **[read]**: the full text was read while writing this note, and the claim
  attributed to it was checked.
- **[abstract]**: only the bibliographic record and abstract were seen. The
  paper is named as a pointer for the implementer, and no equation or number is
  taken from it.
- **[textbook]**: a standard heat-conduction result, derived in section 3.

An implementation issue must upgrade any **[abstract]** source to **[read]**
before using a number from it.

| Source | Status |
|---|---|
| J. Suñé and E. Y. Wu, "Temperature-dependent transition to progressive breakdown in thin silicon dioxide based gate dielectrics," *Appl. Phys. Lett.* 86, 193502 (2005) | [read] |
| E. Miranda, D. Jiménez and J. Suñé, "Progressive breakdown dynamics and entropy production in ultrathin SiO2 gate oxides," *Appl. Phys. Lett.* 98, 253504 (2011) | [read] |
| S. Lombardo et al., "Dielectric breakdown mechanisms in gate oxides," *J. Appl. Phys.* 98, 121301 (2005) | [abstract]. It describes progressive breakdown as gradual growth of the spot and of the gate leakage below a threshold stress voltage. The full text was not available. |
| F. Palumbo, S. Lombardo and M. Eizenberg, *J. Appl. Phys.* 115, 224101 (2014) | [abstract]. A search summary says the progressive growth rate depends on voltage, thickness and the thermal conductivity of the dielectric. This is unconfirmed and drives no decision here. |
| H. S. Carslaw and J. C. Jaeger, *Conduction of Heat in Solids*, 2nd ed. (Oxford, 1959) | [textbook] |

## 1. Scope and conventions

- SI units internally. Lengths in m, power in W, temperature in K.
- The spot is a conducting filament of radius `a(t)` through a film of
  thickness `t_ox`, between two electrodes held at the ambient temperature `T0`.
- M5 starts when M1 reports a percolation path and M4's regime selector (#16)
  hands over a spot. Before that M5 does nothing.
- Out of scope: generation kinetics (M2), field solving (M3), the conduction
  models themselves (M4).

## 2. Survey of published behaviour

What was read:

1. **Regime depends on stress voltage and temperature** (Suñé and Wu 2005
   [read], 2.2 nm SiO2). Low voltage and low temperature favour stable soft and
   hard modes. Higher temperature and voltage lead to a progressive-breakdown
   regime. The authors argue the physics does not change across the transition.
   Hard breakdown is also progressive, in the sense that a nonzero residual time
   (first breakdown to failure) is always needed, and that time grows as the
   stress voltage falls. They define device failure as the gate leakage
   reaching a threshold, so the failure time depends on a criterion that the
   application sets.
2. **Current growth saturates at a value set by the circuit** (Miranda et al.
   2011 [read]). After breakdown onset the current rises and saturates at a
   level set by the final resistance of the breakdown-path circuit. The rise is
   attributed to growth of the spot and hence of its conductance. The functional
   form of the growth is called controversial in that paper, with a power law
   and an exponential law the most supported. Their model takes the spot
   conductance as `G_BD(t) = G_BD0 exp(alpha t)` (their Eq. 1) in a circuit with
   a series conductance `G_S` and a parallel tunnelling conductance `G_P`
   (their Fig. 1), giving

   `I(t) = I_inf / (1 + G_S / (G_BD(t) + G_P))`, with `I_inf = G_S V`,

   which is a logistic (sigmoidal) current against time. The power dissipated in
   the spot is `P_BD = (V - I / G_S) I_BD`. It passes through a maximum and then
   falls to zero as the series element takes the whole drop, at which point
   growth stops.

What is not established by anything read for this note: how `alpha` depends on
voltage, current and temperature, and the quantitative role of heating in the
growth. Section 4 therefore treats the growth law's temperature and voltage
dependence as `assumed` until implementation issue #27 reads and pins a source.
Candidate leads to read (all **[abstract]** at most): the Lombardo review's
sections on progressive breakdown and its reference list, and the Palumbo,
Lombardo and Eizenberg paper above.

## 3. Thermal model decision

Heat is produced in the spot (power `P`) and conducted into the surrounding
dielectric and the two electrodes.

### Options

| Option | Cost | What it can resolve | Verdict |
|---|---|---|---|
| A. Lumped thermal resistance, `dT = P R_th` | One multiply per step | Mean spot temperature and a first-order time constant | **Chosen** |
| B. 1-D cylindrical heat equation around the spot | A radial grid and an implicit solve per step | Radial profile and transients faster than the lump | Rejected for the first version. Kept as a validity check for A. |
| C. Field solve shared with M3 (`geode-fem`) | A mesh and a solve per step | Real geometry and electrode spreading | Rejected. It needs a coupled electro-thermal solver on a changing geometry, and no cited data constrain a 2-D result better than A. Revisit with a written decision if A fails its checks. |

The "block designed once" rule applies to C: M3 takes `geode-fem` by pinned
reference (#10). M5 does not build a second field solver, and does not use
`geode-fem` for heat in this version.

### Closed form for the lumped resistance

For steady radial conduction in a film of conductivity `kappa` and thickness
`t_ox`, from the filament surface `a` to an outer radius `b` held at `T0`
(**[textbook]**, Carslaw and Jaeger):

`R_th = ln(b / a) / (2 pi kappa t_ox)`

so `T_spot = T0 + P R_th`. The outer radius `b` stands for where the electrodes
and the lateral extent make the temperature `T0`. It is not measured. It is
`assumed`, with `b` of the order of `t_ox` as the first choice, and the
implementation reports sensitivity to it. A second limit, for a small contact
spreading into a thick electrode, is `R_th = 1 / (4 kappa_el a)` for an
isothermal disc on a half-space (**[textbook]**). The implementation takes the
larger of the two resistances in series if both paths are in play, and says so.

First-order transient: `C_th dT/dt = P - (T - T0) / R_th`. `C_th` is the heat
capacity of the heated volume, `assumed` from bulk volumetric heat capacity.

### Validity limits (checked in the verification plan)

- Option A is valid when `a << t_ox` and the transient is slow against the
  radial diffusion time `t_ox^2 / D`. Once `a` approaches `t_ox` the geometry is
  no longer a thin filament, and the model must refuse or flag the state.
- Thin-film `kappa` is lower than bulk. It is a parameter, `assumed` until
  sourced, never a default silently taken from a bulk table.
- Electron transport in a few-nm spot is not diffusive heating. Option A treats
  the dissipated power as heat in the film, as Miranda et al. 2011 do not.
  They note, citing a mesoscopic view, that for a ballistic conductor the
  dissipation happens at the electron reservoirs. The model should therefore
  allow the heat source to sit at the spot ends, which changes only where `P`
  enters, not the form of A.

## 4. Growth law, regime and compliance

### State

State variables: spot radius `a` (or conductance `G_BD`) and temperature
`T_spot`. Inputs per step: the applied voltage and the circuit's series
conductance `G_S` (access or compliance resistance), and `G_P` for the leakage
in parallel.

### Growth law (functional form assumed, to be sourced)

`d ln G_BD / dt = alpha(T_spot, V_spot)`, with the Miranda et al. 2011
exponential form as the reference special case for constant `alpha`.

The temperature and voltage dependence of `alpha` is **`assumed`**: an
Arrhenius form `alpha = alpha0 exp(-E_a / (k_B T_spot))` is the starting
candidate because the heating feedback is the mechanism of interest. It is not
sourced, and must be replaced by, or confirmed against, a paper read in #27.
A power-law growth alternative (also named in Miranda et al. 2011) is kept as a
comparison, not a default.

### Heating feedback and self-limiting growth

`P = (V - I / G_S) I_BD` (Miranda et al. 2011 [read]) feeds `T_spot`, which
feeds `alpha`. Growth is self-limiting, because as `G_BD` rises the series
element takes more of the drop and `P` falls to zero. This is the published
mechanism, and the implementation reproduces it by construction.

### Soft, hard and progressive regimes

Selection is not a separate switch in the published picture (Suñé and Wu 2005
[read] argue the same physics covers all of them). The model therefore uses
one rule with outcomes:

- **Stable soft**: growth stalls at a low `G_BD`, because the series limit is
  reached or `alpha` is negligible at that `T_spot` (the low-power limit: no
  growth).
- **Progressive**: `alpha` stays appreciable and the current climbs over time
  towards `I_inf`.
- **Hard**: the climb is fast against the observation window.

The criterion is computed from the integrated growth, not set by a threshold
voltage. Failure is defined by a configurable current threshold, as in Suñé and
Wu 2005 [read], since failure is application dependent.

### Compliance

The limiting (compliance) current enters as `G_S` (or a current clamp in the
driver). The published statement is that the saturation current is set by the
final resistance of the path circuit (Miranda et al. 2011 [read]). So:

`R_final = V / I_inf - R_S_eff`, with `I_inf = G_S V`,

and for a clamp at `I_c`, the final spot conductance is the value at which
`I = I_c`. The trend to reproduce is that a lower compliance current leaves a
higher final resistance and a slower, smaller growth.

## 5. Coupling to M4 and M3

Written as required inputs and outputs. M4's types (#11, #13) are not fixed, so
no type is invented here.

| Direction | Quantity | Note |
|---|---|---|
| M4 to M5 | Spot current `I_BD` and the voltage across the spot | Gives `P`. How M4 separates spot from series drop is M4's decision. |
| M4 to M5 | Applied voltage, series and parallel conductance | For the circuit in section 4. |
| M5 to M4 | Spot conductance or effective radius | Changes M4's spot conduction. M4's quantum-point-contact model (#16) decides which parameter it takes. |
| M3 to M5 | Nothing in this version | Option C was rejected. Field enhancement is seen only through the voltage M4 reports. |

Time stepping is a deterministic ODE in `(a, T_spot)`, stepped by the driver
that also steps M4's conduction. Where the M4 current depends on `a` and `a`
on the current, the driver iterates each step to a fixed point or uses an
implicit step. That choice is made in #32.

## 6. Reuse decision for sub-blocks

- **Time stepping / ODE**: M2 builds a stochastic next-reaction Monte Carlo
  integrator (#29). That is a different problem from a smooth two-variable
  ODE, so M5 does not reuse it. The ODE stepper is small (a bounded implicit or
  adaptive explicit step) and is written once in M5, in the shared numerics if
  M4's numerical helpers (#13) already provide one. Check #13 first.
- **Root finding**: needed for the fixed point. Take the one in M4's numerical
  helpers (#13) if present, otherwise a bisection in M5, to be moved later.
- **1-D radial solver**: not needed in this version (option B rejected). If B is
  built later, check `geode-fem` first by pinned reference.
- **Random streams**: none needed. M5 is deterministic once the spot is formed.
- `lindhard` and `geode-fem` were not inspected for this note. Their license and
  content must be confirmed at the source before any claim that they contain
  or lack these blocks.

## 7. Parameters

| Parameter | Symbol | Source | Provenance row needed |
|---|---|---|---|
| Film thermal conductivity | `kappa` | `assumed` (thin-film value to be sourced) | yes |
| Electrode thermal conductivity | `kappa_el` | `assumed` | yes |
| Outer radius of the thermal lump | `b` | `assumed` | yes |
| Heat capacity of heated volume | `C_th` | `assumed` | yes |
| Growth rate prefactor | `alpha0` | `assumed` | yes |
| Growth activation energy | `E_a` | `assumed` | yes |
| Series conductance | `G_S` | input (compliance or access resistance) | no |
| Parallel tunnelling conductance | `G_P` | from M4 | no |
| Failure current threshold | `I_fail` | input, application dependent | no |

No parameter is sourced to a closed or copyleft simulator. Every `assumed`
entry is labelled `assumed` in the data file, never "literature".

## 8. Verification plan

Reference curves are computed from the published formulas or cited
measurements, never from simulator output.

| Mechanism | Published trend or exact result to reproduce |
|---|---|
| Lumped thermal resistance | `R_th = ln(b/a)/(2 pi kappa t_ox)` and the disc-on-half-space `1/(4 kappa a)`, exact textbook values |
| Transient | Exponential approach to `T0 + P R_th` with time constant `R_th C_th` |
| Circuit and logistic current | With constant `alpha`, `I(t)` equals Miranda et al. 2011 Eq. 2 (as transcribed in section 2) to tolerance, and `P_BD` rises to a maximum and falls to zero |
| Compliance | Saturation current equals `G_S V` and falls with lower compliance current |
| Regime | Residual time grows as stress voltage falls, and a single rule covers all regimes (Suñé and Wu 2005) |
| Low-power limit | No growth when `P` is zero |
| Validity | The model flags `a` approaching `t_ox` |

## 9. Implementation issues

| Issue | Title | Depends on |
|---|---|---|
| #21 | M5: Spot thermal model: lumped thermal resistance with radial steady-state closed form | #2, #4 |
| #27 | M5: Progressive growth law and regime criterion | #21 |
| #24 | M5: Compliance circuit and final spot resistance | #27 |
| #32 | M5: Coupling to M4 conduction: spot power in, spot size out | #13, #27 |
| #33 | M5: Verification against published trends and provenance rows | #21, #24, #27, #32 |

## 10. Open questions

1. Sourced temperature and voltage dependence of the growth rate (needs the
   Lombardo review's full text and its references read).
2. Thin-film thermal conductivity and the effective outer radius `b`.
3. Whether the heat source sits in the film or at the spot ends (section 3).
4. Whether option A is accurate enough once `a` approaches `t_ox`.
