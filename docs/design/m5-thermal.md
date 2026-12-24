# M5 design note: electro-thermal damage and progressive breakdown

Status: design note (issue #12). No code. Written against the scope of the M4
conduction note (#11), whose types are not yet fixed. M4 owns the conduction
models; this note only states what M5 needs from them.

## 0. Verification status of citations

`docs/roadmap.md` requires every citation to be checked against the paper
before it is relied on. This note marks each source with the shared citation
marks defined in `CONTRIBUTING.md` ("Citation marks"). An implementation issue
must upgrade any **[abstract]** or **[secondhand]** source to **[read]** before
using a number from it. **[textbook]** results are derived in section 3.

| Source | Status |
|---|---|
| J. Suñé and E. Y. Wu, "Temperature-dependent transition to progressive breakdown in thin silicon dioxide based gate dielectrics," *Appl. Phys. Lett.* 86, 193502 (2005) | [read] |
| E. Miranda, D. Jiménez and J. Suñé, "Progressive breakdown dynamics and entropy production in ultrathin SiO2 gate oxides," *Appl. Phys. Lett.* 98, 253504 (2011) | [read] |
| F. Palumbo, S. Lombardo and M. Eizenberg, "Physical mechanism of progressive breakdown in gate oxides," *J. Appl. Phys.* 115, 224101 (2014), doi 10.1063/1.4882116 | [read]. All 8 pages checked both against the open repository copy (CONICET Digital, hdl:11336/35508, #119) and against the publisher PDF (`10.1063_1.4882116.pdf`, #683): Eq. (3) (p. 224101-5, `dI_BD/dt = (q V / (k_B T)) (f1 / t_ox²) D I_BD`), Eq. (5) and Eq. (6) (p. 224101-6, `T = f2 V I_BD / (2 π t_ox κ) + T_amb` for `r_1 = t_ox / 2 ≪ r_2`), Table I (p. 224101-6: `κ` = `30, ~30, 1.1, 1.4 W/(m K)` and `T_melt` = `2300, 2100, 3000, 1900 K` for `Al2O3 (9 nm, +5..+6 V)`, `Si3N4 (9 nm, +4.2..+4.7 V)`, `HfO2 (10 nm, +3..+4 V)` on `1.1 × 10⁻⁴ cm²` `n`-InGaAs at `300 K` CVS, `dI_BD/dt` over `1 nA..10 µA`, and `SiO2` / `2 nm` `SiOxNy` baseline `2..4.5 V`, Fig. 4), and text fit ranges on p. 224101-6 (`f1 = 1`, `f2 = 0.5` or `0.25`, `D(1000 K) ~ 10⁻¹³ cm²/s`, `E_act = 0.3..0.7 eV`, invalid above `1000–2000 K` local melting). |
| B. Linder, S. Lombardo, J. H. Stathis, A. Vayshenker and D. J. Frank, IRPS 2003 (growth and scaling of oxide conduction after breakdown) | [secondhand], as reported by Palumbo et al. 2014: `dI_BD/dt = I_BD / tau`, a strong voltage dependence at low voltage, and a thickness dependence of one decade per 0.3 nm. The title and venue were seen in a bibliographic record only. |
| S. Lombardo, J. H. Stathis, B. P. Linder, K. L. Pey, F. Palumbo and G. Tung, "Dielectric breakdown mechanisms in gate oxides," *J. Appl. Phys.* 98, 121301 (2005), doi 10.1063/1.2147714 | [read] (#702, 2026-12-06; text in full, 37 pages, from the fleet paper library; figure values not re-read). Degradation rate about 5 decades/V (3 to 5 reported) for 1.7 to 4 V on 1.0, 1.5 and 2.2 nm oxides, one decade per 0.3 nm of thinning (p. 121301-20); a 200 mV series drop slows the observed rate ten times (p. 121301-21); soft against hard is set by the exponential voltage and thickness dependences of the growth time (p. 121301-24); compliance-limited stress "can be used to halt progressive BD growth at any intermediate level" (p. 121301-25). It gives no quantitative law for the final resistance against compliance current. Before that its full text was not reachable (publisher page HTTP 403, ResearchGate 403, academia.edu 403, CNR-IMM record without a file). |
| H. S. Carslaw and J. C. Jaeger, *Conduction of Heat in Solids*, 2nd ed. (Oxford, 1959) | [textbook] |
| S. V. Patankar, *Numerical Heat Transfer and Fluid Flow* (Hemisphere, 1980): cell-centred finite volumes, harmonic-mean face conductivity, fully implicit time step (section 3, "Option C revisited") | [textbook] |

## 1. Scope and conventions

- SI units internally. Lengths in m, power in W, temperature in K.
- The spot is a conducting filament of radius `a(t)` through a film of
  thickness `t_ox`, between two electrodes held at the ambient temperature `T0`.
- M5 starts when M1 reports a percolation path and the spot is handed over
  (spot size and conductance; M4 labels no regime, see section 4). Before that M5 does nothing.
- Out of scope: generation kinetics (M2), field solving (M3), the conduction
  models themselves (M4).

## 2. Survey of published behaviour

What each readable source says. The "does not say" column is as important as
the first one, because it is what the model must still assume.

### 2.1 Findings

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
   (their Fig. 1). Derived here from that circuit, with the spot and parallel
   conductances in parallel and that pair in series with `G_S`:

   `I(t) = I_inf / (1 + G_S / (G_BD(t) + G_P))`, with `I_inf = G_S V`  (called
   Eq. M below)

   Eq. M is **this note's derivation** from their Eq. 1 and circuit, not a
   quotation of a numbered equation of the paper. It is a saturating,
   logistic-type rise in the spot conductance. The voltage across the spot is
   `V_spot = V - I / G_S`, so the power in the spot is
   `P_BD = V_spot I_BD`. It passes through a maximum and then falls to zero as
   the series element takes the whole drop (`G_BD -> infinity`, `I -> G_S V`,
   `V_spot -> 0`), at which point growth stops. The paper does not give `alpha`
   as a function of anything.
3. **The growth rate is a heating-driven, electro-migration rate** (Palumbo,
   Lombardo and Eizenberg 2014 [read]). This is the one source read here that
   gives a quantitative dependence on voltage, current, temperature and
   thickness.
   - *Observable.* The progressive growth is quantified by `dI_BD/dt`
     (Linder et al., as reported there [secondhand]: `dI_BD/dt = I_BD / tau`).
     The gate area does not matter because the effect is local to the spot.
   - *Model.* Spot growth is atomic transport by electro-migration of the
     fastest diffuser, driven by the electron flux. The paper's chain is its
     Eq. (1) (the electro-migration atomic flux), Eq. (2)
     (`dI_BD/dt = a I_BD (1/A) dA/dt`, with `a` taken as 1, since
     co-tunnelling gives `a = 4` and the Ohmic filament gives `a = 1`) and mass
     conservation, giving its Eq. (3), which in the typeset copy reads
     `dI_BD/dt = (q V / (k_B T)) (f1 / t_ox^2) D I_BD`, where `f1 = n_e lambda_e
     sigma_e` is of order 1 (fixed at 1 in the fits) and `D` is the diffusivity
     of the dominant diffuser.
   - *Temperature of the spot.* Its Eq. (5) is a steady spherical shell,
     `T(r) = (q1 r1^2 / kappa)(1/r - 1/r2) + T2`, with source power density
     `q1 = f2 V I_BD / (4 pi r1^2)`, and with `r1 = t_ox/2` and `r1 << r2` its
     Eq. (6) is `T = f2 V I_BD / (2 pi t_ox kappa) + T_amb`. `f2` is the fraction
     of the energy `q V` per electron that is lost as heat at the spot. Then
     `D = D0 exp(-E_act / (k_B T))`.
   - *Fits.* Free parameters `E_act`, `D0`, with `f1 = 1`; `f2 = 0.5` for
     Al2O3, Si3N4 and HfO2 and `0.25` for SiOxNy (chosen by the authors, not
     fitted); the spot I-V is the interpolation of their Eq. (4) with `a` about
     0.5. The authors report best-fit diffusivities of the order of
     `1e-13 cm^2/s` at 1000 K with `E_act` between 0.3 and 0.7 eV, and say the
     fit "cannot accurately establish the parameter values, but rather it
     allows to find the order of magnitude".
   - *Trends reported.* `dI_BD/dt` rises steeply with voltage in every system.
     Al2O3 and Si3N4 (9 nm, `kappa` about 30 W/m K) overlap, HfO2 (10 nm,
     `kappa` 1.1 W/m K) is 4 orders of magnitude faster, and SiOxNy (2 nm,
     `kappa` 1.4 W/m K) 12 orders faster. The authors attribute the HfO2 versus
     Al2O3 difference to `kappa` alone, since gate, substrate and thickness are
     essentially the same.
   - *Regime facts.* Poly-Si/SiOxNy: above about 4.5 V the growth jumps to rates
     above `1e6 A/s`; below it the dissipated power is about 1 mW or less and
     3-D heat-flow simulation (cited there) shows no complete melting in the
     spot. Metal-gate stacks: progressive growth is seen only while the spot
     current is below 1 to 10 uA, after which the current jumps to the mA level
     in microseconds (a fast runaway the model does not describe). The model's
     spot temperature exceeds 1000 to 2000 K at large voltage and current,
     which they call beyond its validity (melting).
   - *Polarity and area.* Neither changes the duration of the progressive phase.

### 2.2 What each source says about each dependence

| Dependence asked for | Suñé and Wu 2005 [read] | Miranda et al. 2011 [read] | Palumbo et al. 2014 [read] | Lombardo review 2005 [read] |
|---|---|---|---|---|
| Growth rate against voltage | Residual time grows as voltage falls (qualitative) | Not given. `alpha` is a free constant | Strong, super-linear; through `V` in the prefactor, through `T(V I_BD)` and through the spot I-V (Eqs. (3), (4), (6)) | `D_R` "drops exponentially with stress voltage at about 5 decades/V" (3 to 5 reported), for `1.7` to `4 V` on `1.0`, `1.5` and `2.2 nm` oxides (p. 121301-20) |
| Against current | Failure is defined at a current threshold | Current rises with `G_BD`; the series element limits it | `dI_BD/dt` is proportional to `I_BD` and `T` rises with `I_BD` (positive feedback) | No law stated: progressive growth of the spot and of the gate leakage below a threshold voltage (pp. 121301-18, 121301-24) |
| Against temperature | Higher temperature favours the progressive regime (qualitative) | Not given | Arrhenius through `D = D0 exp(-E_act / k_B T)`, `E_act` about 0.3 to 0.7 eV, order of magnitude only | Progressive time `∝ exp(−θT)` with `θ` about `0.01 °C⁻¹`: one order of magnitude in `D_R` per `100 °C` (p. 121301-21) |
| Against thickness and conductivity | Not given | Not given | `1/t_ox^2` in Eq. (3), `1/(t_ox kappa)` in Eq. (6) | One decade in `D_R` per `0.3 nm` of thinning (p. 121301-20); a `200 mV` series drop slows the observed rate ten times and `400 mV` one hundred times (p. 121301-21); nothing on film conductivity |
| Role of the compliance current in the final spot resistance | Not given | Saturation current set by the circuit's final resistance (`I_inf = G_S V`) | Not studied. All stresses were without compliance. Reports a runaway above 1 to 10 uA | Compliance-limited stress "can be used to halt progressive BD growth at any intermediate level" (p. 121301-25); no resistance against the limit |
| Heating role | Not quantified | `P_BD` is computed; its effect on growth is not modelled | Central. Lumped spherical conduction to a fixed-temperature far field | A damage ladder from epitaxial damage to gate melting and burn-out, set by the current during breakdown (Fig. 40, p. 121301-25); growth against temperature not quantified |

Honest summary of what is established and what is not:

- **Established by a read source:** the form of the growth law and its
  dependence on voltage, spot current, temperature, thickness and film
  conductivity (Palumbo et al. 2014), the circuit in which growth saturates
  (Miranda et al. 2011), and a single rule across soft, progressive and hard
  regimes (Suñé and Wu 2005).
- **Not established by any source read:** a quantitative law for the final
  spot resistance against compliance current. The mechanism in sections 3 and 4
  predicts the trend (lower compliance gives a higher final resistance), and
  that prediction is a model output, to be checked against a published trend
  in #33. No source read here states the trend with numbers. #33 must find and
  read one, or record that none exists.
- **Not established:** the reliability of the fitted `E_act`, `D0` and `f2`
  (the authors say they are order of magnitude), and the `a` exponent that
  links `dI/dt` to `dA/dt`.
- The Lombardo 2005 review is [read] (#702) and states its trends in words
  only, so nothing in sections 3 and 4 rests on it. Where it is the only
  candidate source for an item, the item is listed as
  open in section 10.

## 3. Thermal model decision

Heat is produced in the spot, with power `P = f2 V_spot I_BD` (`f2` is the heat
fraction, see the validity limits) and conducted into the surrounding dielectric
and the two electrodes.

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

`R_film = ln(b / a) / (2 pi kappa t_ox)`

so a film-only spot has `T_spot = T0 + P R_film`. The outer radius `b` stands
for where the electrodes and the lateral extent make the temperature `T0`. It
is not measured. It is `assumed`, with `b` of the order of `t_ox` as the first
choice. The implementation adds no sensitivity report: `film_resistance` takes
`b` as an argument, so a caller bounds its effect by evaluating it at `b`
scaled by factors of their choice.

A second path takes heat from the ends of the filament into each electrode. For
a small isothermal contact disc of radius `a` on a half-space of conductivity
`kappa_el` (**[textbook]**) the resistance of one electrode path is
`R_disc = 1 / (4 kappa_el a)`.

**How the paths combine.** All of these paths carry heat from the same source
(the spot) to the same sink temperature `T0`, so they are in *parallel* and
their thermal conductances add. Resistances add only for elements the same heat
flow passes through one after another, and nothing here is in that situation.
With one film path and two electrodes (one contact disc at each end of the
filament):

`1 / R_th = 1 / R_film + 2 / R_disc`,  `T_spot = T0 + P R_th`

The smaller resistance therefore dominates, which is the physically expected
result (the easier escape route sets the temperature). If a deployment has a
single electrode contact, the factor 2 becomes 1. Use of the parallel
combination, and the equal temperature of the two contact discs, are design
choices of this note, not statements of a paper, and are tested in #21 against
the two limits (each path alone).

**Cross-check against the published form.** The one thermal model used in a
published fit that was read (Palumbo et al. 2014 [read], Eq. (6)) is a steady
spherical shell with `r1 = t_ox/2` and `r2 >> r1`, which is a lumped resistance
`R_sph = 1 / (2 pi kappa t_ox)` with a heat fraction `f2`. It is independent of
the spot size, and equals `R_film` when `ln(b/a) = 1`. So the chosen form
contains the published one as a special case, and the implementation must be
able to select it for comparison with that paper's trends.

The lump has no transient: the time-dependent heat problem is the grid field
of `thermal/field.rs`, and the growth temperature stays quasi-steady.

### Validity limits (checked in the verification plan)

- Option A is valid when `a << t_ox`. Once `a` approaches `t_ox` the
  geometry is no longer a thin filament, and the model must flag the state.
  The growth path flags it (`growth::Flags::radius_near_t_ox`, at the caller's
  threshold). The lump's own transient, which would also need to be slow
  against the radial diffusion time `t_ox^2 / alpha_th`, is not implemented:
  the grid field covers the time-dependent problem. The limit is a design
  choice of this note, not a paper claim.
- Thin-film `kappa` is lower than bulk. It is a parameter, `assumed` until
  sourced, never a default silently taken from a bulk table.
- Electron transport in a few-nm spot is not diffusive heating, and where the
  energy is deposited is uncertain. Option A treats a fraction `f2` of the
  power `V I_BD` as heat in the film. Palumbo et al. 2014 [read] do the same,
  take `f2` as 0.5 or 0.25 by assumption, and argue from inelastic-tunnelling
  loss that a large fraction is lost in the oxide. Miranda et al. 2011 [read]
  do not model where the heat goes. They note, citing a mesoscopic view, that
  for a ballistic conductor the dissipation happens at the electron reservoirs.
  The model therefore carries `f2` as a parameter and allows the heat source to
  sit at the spot ends, which changes only where `P` enters, not the form of A.

### Option C revisited: the spatial heat field (#60)

Option A gives one spot temperature and no reach. Whether neighbouring
dielectric is weakened depends on how far the heating extends, so #60 builds a
temperature field. This is the written decision the table above asks for. A
stays the spot model of the growth law; C is added beside it, not in its place.

**Equation** (Carslaw and Jaeger 1959 **[textbook]**):
`rho c dT/dt = div(kappa grad T) + q`, with `q` the Joule power density (W/m^3)
given per cell, electrodes as cells held at a fixed temperature, and adiabatic
outer faces. Steady state drops the time derivative. The transient is one fully
implicit (backward Euler) step per call (Patankar 1980, chapter 4
**[textbook]**), which is unconditionally stable from nanosecond pulses to the
steady limit.

**1. Where the solve lives: the cell-lattice stencil solver, in
`frenkel::numerics::stencil`.** Steady `-div(kappa grad T) = q` is the operator
that `docs/design/m7-growth.md` §2 ("One owner") assigns to a single lattice
stencil solver with a per-cell coefficient. That solver did not exist on main
when #60 started (the M7 growth issue is blocked), so #60 writes it once, under
the name and interface the M7 note requires (a coefficient per cell, a source, a
pinned set, no physical quantity by name), and M7 takes it from there. The
transient adds only a non-negative diagonal `rho c / dt` and a source term
`(rho c / dt) T_old` to that same solve, so there is no separate time stepper
and no mass matrix to assemble. Reasons against `geode-fem` for this solve,
re-argued at the pin bump of #816 (2026-12-24), as `docs/design/shared-blocks.md`
(correction B and section 6) asked:

- A first reason, that `geode-fem` was not yet a dependency and a heat solve
  should not be the first to take it on (the build stack and one MPL-2.0
  crate of geode-fem gap 4), expired when #65 took the dependency for the
  field map. It is struck.
- **What the pin exports for heat.** `geode_core::assembly::thermal::solve_thermal`
  solves the steady problem `div(k grad T) = -q` on a tetrahedral mesh, with
  `k` and `q` per tetrahedron and fixed-temperature node sets, and returns the
  nodal temperature, the per-tetrahedron flux and an energy balance
  (`crates/geode-core/src/assembly/thermal.rs`, `solve_thermal`, at the pin of
  the Tier A table; read, not run). It is compiled in frenkel's build. So the
  earlier form of this reason is gone: there is a heat equation, and `kappa`
  no longer has to pass as `eps_r`. What stands is that it is **steady only**
  (no thermal capacity, so the transient above has no stepper there: the
  θ-method stepper of `assembly::eqs_transient` steps the linear
  `C dphi/dt + K phi = 0` of a potential, with no source term), and that it
  answers on a **tetrahedral mesh**, nodally, where the rate laws read a
  temperature per lattice cell.
- The consumer is per cell: the generation-rate laws read a temperature per
  lattice cell (#66). A solve on the cell lattice gives that directly, with no
  sampling step (geode-fem gap 2; its sampler has landed upstream, behind the
  Burn feature that frenkel does not compile).

So the lattice solve stays: it is the one owner of the per-cell operator,
it covers the transient, and its output is already a temperature per cell.
The tetrahedral steady solve is available upstream if a later design wants
temperature on real geometry; taking it is a new written decision.

**2. Mesh: the M1 cell lattice.** The grid is a regular grid of cubic cells
numbered `x + nx (y + ny z)`, the M1 lattice's numbering, so a temperature is a
per-cell array the rate laws can index. "The same mesh as the field map" holds
in the sense the M3 note gives the field map: a per-cell field for the rate
laws (`m3-fields.md`, gap 2, "cell averages"). When the device-geometry field
comes from `geode-fem` (#65), it reaches the cells through that per-cell
sampling, and the temperature is already on the cells. If a later design needs
temperature on the tetrahedral mesh itself, that is a new written decision.

**3. What it is checked against.**

| Check | Reference |
|---|---|
| Steady point source | `T - T0 = P / (4 pi kappa r)` (**[textbook]**; from `P = -4 pi r^2 kappa dT/dr`), outer layer held at that value. Relative error 1.9e-2 at `r = 4h`, 4.0e-3 at `r = 8h` on the doubled grid (second order) |
| Steady line source | Option A's film path: `T - T0 = P R_film(kappa, t_ox, r, b)` with `t_ox` the line length, so the field solve and option A share the closed form. Error 2.9e-3, then 6.3e-4 on the doubled grid |
| Electrodes as sinks | Uniform source between two sinks: `T = T0 + q z (L - z) / (2 kappa)`, exact on the three-point stencil (to round-off) |
| Interface | A 27:1 `kappa` ratio (Palumbo et al. 2014 Table I, HfO2 and Al2O3) between two sinks: the exact series profile and equal flux through every face |
| Energy balance | Heat into the sinks equals the source power, including a source next to a sink |
| Transient | The slab mode `sin(pi z / L)` decays as `exp(-pi^2 D t / L^2)` (**[textbook]**; separation of variables in `dT/dt = D d^2T/dz^2`), so the measured time constant gives `L^2 / D` within 4.5e-4; a pulse switched on approaches the steady field and equals it after many `L^2 / D` |
| Thread count | Bit-identical on 1, 2 and 8 threads (the solve is sequential, fixed-order) |

The 1-D radial option B is not built: the line-source check is the radial
profile it would have given. Parameters are section 7's `kappa` and a new
volumetric heat capacity `rho c` (J/(m^3 K)), `assumed` until sourced, one
provenance row each. Coupling the field into the rate laws is #66;
temperature-dependent `kappa`, melting and feedback into conduction are out of
scope.

**Coupling to the rate laws (#66).** `thermal::coupling::LatticeOnGrid`
places the dielectric lattice on the heat grid: equal cell edge (relative
tolerance `SPACING_REL_TOL`, four machine epsilons), equal lateral size,
layer 0 at grid plane `z_offset` (the electrode layers above the film), a
typed error otherwise. From a `HeatField::steady` result it gives the
temperature of each lattice cell (`None` on a `Cell::Sink`), each cell's rate
with its own temperature in its `Drive`, and, for a law that declares
`TemperatureScaling::Arrhenius`, the static weight `h_i` the integrator
applies to its shared clock (`docs/design/m2-kinetics.md`, sections 4 and
5.4). Tests: a hot cell next to a cooler one on a real steady field has the
rate ratio of the Arrhenius formula to 1e-12, and the rate falls
monotonically with distance from a point source (the reach of the heating).

**Joule-power feedback (#172).** The loop `defects -> conduction (M4) -> Joule
power q -> HeatField::steady -> T_i -> rates` makes `T_i` depend on the defect
set, so every event can change every cell's rate and the shared clock no
longer applies, even for an `Arrhenius` law. Solving the heat field at every
event is the fully coupled reference and is kept only as the test oracle.

*Rule (operator splitting).* `Problem::with_joule_feedback(model, epsilon_P)`
takes a `JouleFeedback` model (the caller's M4 operating point and heat solve;
the power is M4's `v_c * i_total`, not a second divider, decision #41). The
rates are frozen between refreshes. After each event the integrator asks the
model for `P`; if `|P - P_last| > epsilon_P |P_last|` it asks for the field of
the defect set so far (one heat solve), advances every vacant cell's
unconsumed hazard to the event at its old rate and continues at the new
rates (Gibson and Bruck's rescaling, the loop of #180, `per_cell_hazards`:
no second refresh loop). `P_last` starts as `P` at zero defects, where the
caller's field applies. `P = 0` never refreshes (no division). The path is
`PerCellHazards` for any law; the shared clock is used only between refreshes
in the sense that rates are frozen.

*Default.* There is none: `epsilon_P` is chosen by the caller. `epsilon_P = 0`
is exact (a refresh at every event that changes `P`). From the tests below
the `t_BD` error is first order in it, about 1.0 to 1.4 `epsilon_P` for the
stronger coupling of the tests, so `epsilon_P = 0.05` is a
sensible starting value for a few-percent `t_BD`. This is `Assumed`, a
measurement on one illustrative case, not a bound.

*Measured* (`integrator_thermal_feedback.rs`: 4 x 4 x 4 film between 400 K
planes, power in the central cell rising 2% per defect, thermochemical law,
8 samples, seed 7; reference = `epsilon_P = 0`):

| `epsilon_P` | worst `t_BD` error | heat solves (reference 132) |
|---|---|---|
| 0.2 | 28% | 8 |
| 0.1 | 12% | 19 |
| 0.05 | 5.0% | 38 |
| 0.02 | 2.4% | 69 |
| 0.01 | 0 (identical) | 132 |

A weaker coupling (a tenth of the power) gives 2.3%, 1.2%, 0.4%, 0.2% and 0
at the same thresholds with 9 to 158 solves.

*Limit.* The trigger sees only the total power. When the power also moves in
space (shared over the defect cells instead of staying in one cell), a
trial run of this case gave 28% at `epsilon_P = 0.02`, so a total-power
threshold is not enough there; a per-region trigger is the follow-up
(not built).

Out of scope: temperature-dependent `kappa`, melting, feedback into the
conduction models, `General`-law feedback beyond what `PerCellHazards`
already does, and the post-breakdown spot heating (section 4).

## 4. Growth law, regime and compliance

### State

State variables: spot conductance `G_BD` (or radius `a`) and temperature
`T_spot`. Inputs per step: the applied voltage, the circuit's series
conductance `G_S` (access or compliance resistance, `R_S = 1 / G_S`), and `G_P`
for the leakage in parallel. The voltage in the growth law is the voltage
across the spot, `V_spot = V - I / G_S`.

**Ownership (decision #41).** The circuit that yields `I_BD` and `V_spot`
from the applied voltage, `G_S`, `G_P` and the spot conductance is **M4's**
(`docs/design/m4-conduction.md`, section 4, "Series element and drive modes";
issue #18). M5 does not build a second divider or clamp solve. It calls that
circuit and adds only what is M5's: the growth state, the stop criterion, the
final spot resistance and the regime classification. Eq. M (section 2.1) and
the `R_spot,final` expressions below are this note's derivations for an ohmic
spot. They serve as independent checks on M4's solve, not as a parallel
implementation.

### Growth law (sourced form, adapted)

Write the growth as `d ln G_BD / dt = alpha`, the Miranda et al. 2011 [read]
exponential form. Palumbo et al. 2014 [read], Eq. (3), is the same statement
for the current: `d ln I_BD / dt = alpha`, and the two agree when the spot
conductance and current are proportional at fixed `V_spot`. From their Eqs.
(3) and (6), `alpha` is

`alpha(T, V_spot) = (q V_spot / (k_B T)) f1 D(T) / t_ox^2`,  `D(T) = D0 exp(-E_a / (k_B T))`

with `T = T_spot` from section 3. Their Eq. (6) uses the heat power
`f2 V I_BD`, which here is `P = f2 V_spot I_BD` (section 3). Two adaptations are this note's
and are not in the paper: the use of `V_spot` (their stresses had no explicit
series element), and the substitution of the section 3 `R_th` for their
spherical form (which is selectable). Their fitted ranges (`E_a` 0.3 to 0.7 eV,
`D0` giving about `1e-13 cm^2/s` at 1000 K, `f1 = 1`, `f2` 0.25 to 0.5) are
order-of-magnitude values, so these stay parameters marked as such in section
7, and are never defaults.

A power-law growth alternative (also named in Miranda et al. 2011) is kept as
a comparison, not a default.

The form is only valid while `T_spot` is below melting (the paper's own
limit, 1000 to 2000 K at the upper end of its fits), and for a spot whose
current is below the runaway level it observed (1 to 10 uA in metal-gate
stacks). The implementation flags the state when either is left.

### Heating feedback and self-limiting growth

`P = V_spot I_BD` (Miranda et al. 2011 [read]) feeds `T_spot`, which feeds
`alpha`. Two opposing effects follow from the sourced law.

- **Positive feedback in `T`.** At fixed `V_spot`, `alpha` rises with `I_BD`
  through `T = T0 + R_th f2 V_spot I_BD`. Derived here from the law above:
  `d ln alpha / d ln I_BD = (T - T0)(E_a / (k_B T^2) - 1 / T)`, which is
  positive whenever `E_a > k_B T` (true for 0.3 to 0.7 eV at any `T` below
  melting). Since `d ln I_BD / dt = alpha`, this gives `d alpha / dt = g alpha^2`, which
  blows up in finite time while `g` stays positive. That is the runaway the published data show in the absence of a
  limit (`g` is not constant, so this is a statement about the sign and the
  scale, not a closed-form time). Its time scale is about `1 / (g alpha)`, so a small `alpha` or
  `T - T0` gives a slow (progressive) rise.
- **Negative feedback through the circuit.** As `G_BD` rises, the series
  element takes more of the drop, `V_spot` falls, `P` falls to zero and growth
  stops (Miranda et al. 2011 [read]). That is the limit that turns the
  runaway into saturation.

The regime is decided by which wins inside the observation window. The
implementation reproduces both by construction, and the derivation of `g`
is checked in #27.

### Soft, hard and progressive regimes

Selection is not a separate switch in the published picture (Suñé and Wu 2005
[read] argue the same physics covers all of them). The model therefore uses
one rule with outcomes:

**Ownership (decision #41).** This rule is the **only** definition of soft,
progressive and hard in the project. M4 keeps a conduction-law *branch*
(QPC or ohmic, by spot conductance, `docs/design/m4-conduction.md`
section 3.2) that is not a regime label; nothing here reads it and it reads
nothing from here.

- **Stable soft**: growth stalls at a low `G_BD`, because the series limit is
  reached or `alpha` is negligible at that `T_spot` (the low-power limit: no
  growth).
- **Progressive**: `alpha` stays appreciable and the current climbs over time
  towards `I_inf`.
- **Hard**: the climb is fast against the observation window.

The criterion is computed from the integrated growth, not set by a threshold
voltage and not by a conductance threshold. Failure is defined by a configurable current threshold, as in Suñé and
Wu 2005 [read], since failure is application dependent.

### Compliance

What the sources give: the saturation current is set by the final resistance
of the path circuit (Miranda et al. 2011 [read]). Palumbo et al. 2014 [read]
used no compliance limit, and did not study it. Section 2.2 records that no
source read gives numbers for final resistance against compliance, so what
follows is the model's own consequence, to be checked in #33.

Two ways the limiting current enters, which must not be confused:

1. **Series resistance** `R_S = 1 / G_S` (an access or compliance resistor).
   The ceiling is `I_inf = G_S V`, reached only as `G_BD -> infinity`. Growth
   normally stops earlier, at a finite current `I_final < I_inf`, where
   `alpha(T, V_spot) t_obs` falls below a stated small number (the stop
   criterion, `t_obs` being the observation window). Then the final
   *spot* resistance is

   `R_spot,final = V / I_final - R_S`  (equivalently `V_spot / I_BD` at the stop).

   There is no separate `R_S_eff`: the series element is `R_S`, and
   `V / I_final` is the total circuit resistance. In the limit `I_final ->
   I_inf` this gives `R_spot,final -> 0`, which is the correct limit of a
   spot that took the whole drop.
2. **Current clamp** `I_c` in the driver (total current held at `I_c`). With
   `G_P` small, `V_spot = I_c / (G_BD + G_P)` falls as `G_BD` grows, so `P`,
   `T_spot` and `alpha` fall and the growth stops at a conductance set by the
   same stop criterion. The final spot resistance is `R_spot,final = V_spot /
   I_c` at the stop, in terms of the clamp current, as the roadmap's
   done-when asks. A lower `I_c` means a lower `V_spot` and `T_spot` at the same
   `G_BD`, so the stop is reached earlier, at a smaller `G_BD`: a higher final
   resistance and a slower, smaller growth. This is the trend the model
   predicts; verifying it against a published trend is #33.

### Capacitive discharge through a growing spot (#371)

With a capacitance `C` on the electrode (series `R`, `L`, charged to `V0`),
the spot is the loop's load, `R_spot = 1 / G_BD`, and the loop is the
textbook series RLC of `frenkel::stress::capacitive` with `R_t = R + 1 /
G_BD` [textbook]. `ln G_BD` and the capacitor state (`v`, `i`, and the
energy accumulators) are advanced together in one RK4 step, so `R_t` follows
`G_BD` inside every stage; the growth law is section 4's, with `V_spot = i /
G_BD` and `T_spot` from the lumped heating at `|V_spot|` and `|i|`. There is
no second growth law (`compliance::discharge`). Wrapping
`growth::simulate_with` was not used: its `circuit(G_BD)` closure is
stateless, so the capacitor state would sit outside the RK4 stages.

*Which limit governs.* Growth changes `G_BD` on `1 / alpha`. The current
limit is the series resistance `R` (ceiling `V0 / R`); it acts once the spot
resistance has fallen to about `R`, after which `C` discharges with `tau_C =
R C`. If `R C alpha < 1` the capacitor is drained first and the stored energy
sets where growth stops; if `R C alpha > 1` the capacitor is an ideal source
over the growth time and the series resistance governs
(`compliance::governing_limit`, with `alpha` at the start of the run). The
threshold 1 is an order-of-magnitude statement of this argument, not a fitted
value, and the argument is this model's own.

*Assumed, and what is not claimed.*

- The spot is ohmic for the whole run (M4's QPC branch is not consulted) and
  there is no parallel leakage; `R_spot,final = 1 / G_BD` at the stop of
  section 4.
- The growth law is evaluated at `|V_spot|`, so a ringing loop keeps growing
  the spot in both polarities.
- `C`, `R`, `L` and `V0` are `assumed` (`docs/literature/m5-compliance-trend.md`,
  "Model inputs: fixed by sources and assumed (#366)"). No source read gives a
  magnitude for the final resistance against the stored energy, so every
  result is labelled "model prediction" (`compliance::MODEL_PREDICTION`); only
  the direction (more stored energy, harder breakdown) is published (Tomita
  1999).
- RK4 is explicit: the step must resolve `L / R_t` at the start (high spot
  resistance) and `R_t C` at the end; a bad step shows in the energy residual.

## 5. Coupling to M4 and M3

Written as required inputs and outputs. M4's types (#11, #13) are not fixed, so
no type is invented here.

| Direction | Quantity | Note |
|---|---|---|
| M4 to M5 | Spot current `I_BD` and the voltage across the spot `V_spot` | Gives `P` and the `V_spot` in the growth law. How M4 separates spot from series drop is M4's decision. |
| M5 to M4 | Applied voltage, series and parallel conductance | Inputs to M4's circuit (section 4, ownership note). M5 holds `G_S` and `G_P` as inputs and passes them through. |
| M5 to M4 | Spot conductance or effective radius | Changes M4's spot conduction. M4's quantum-point-contact model (#16) decides which parameter it takes. |
| M3 to M5 | Nothing in this version | Option C was rejected. Field enhancement is seen only through the voltage M4 reports. |

Time stepping is a deterministic ODE in `(a, T_spot)`, stepped by the driver
that also steps M4's conduction. Where the M4 current depends on `a` and `a`
on the current, the driver iterates each step to a fixed point or uses an
implicit step. That choice is made in #32.

## 6. Reuse decision for sub-blocks

Pins, licenses and what each sibling exports are in the Tier A table of
`CONTRIBUTING.md`; this note does not record its own. The relevant findings at
those pins: neither engine has an ODE stepper that fits M5 (geode-fem's
`driven/transient.rs` is a linear second-order generalized-alpha stepper built
from finite-element matrices, and its `assembly::eqs_transient` a θ-method
stepper for the linear `C dphi/dt + K phi = 0`), a scalar root finder, a
transient heat equation or a 1-D radial solver. geode-fem has a **steady** heat
equation since the pin bump of #816 (`assembly::thermal::solve_thermal`;
section 3, "Option C revisited"). A Gauss-Legendre rule exists in lindhard
only as `pub(crate)`.

Decisions:

- **Physical constants (`k_B`, `q`)**: taken from `lindhard::constants`
  through the one M0 constants module, not defined here. The decision and
  its reasons are in `docs/design/m0-constants.md`.
- **Time stepping / ODE**: nothing to take. `lindhard` has none. The steppers in
  `geode-fem` (`driven/transient.rs`, and `assembly::eqs_transient` since the
  pin bump of #816) are built on linear, constant-coefficient systems from
  finite-element matrices and a factor-once back-solve,
  while M5's system is two nonlinear first-order variables (`G_BD`, `T_spot`)
  with state-dependent rates, so it does not fit and would drag in the mesh
  stack. M2's stochastic next-reaction integrator (#29) is a different problem
  again. The stepper (a bounded implicit or
  adaptive explicit step) is small and is written once, in the shared numerics
  (#49), which also serves M2 and M4. Check #49 first; if it does not cover a
  stepper, add it there, not privately in M5. This is not a second design of an
  existing block, because no sibling has this block.
- **Root finding**: nothing to take, for the same reason. Use the bracketed
  root finder of the shared numerics (#49), the one M2 and M4 also use. M5 does
  not write its own.
- **1-D radial solver**: not needed in this version (option B rejected). If B
  is built later, `geode-fem` is the place to look first and does not contain
  one at the pinned commit, so it would be a new block and would take a written
  decision then.
- **Field solve for heat (option C)**: `geode-fem` has electrostatic and
  electromagnetic assembly and a transient EM integrator. At the first pin it
  had no heat equation, so option C would have needed a new physics module
  there as well. Since the pin bump of #816 it has a steady one
  (`assembly::thermal::solve_thermal`), and the rejection rests on the other
  reasons of section 3: no transient, a nodal result on a tetrahedral mesh,
  and one owner for the per-cell operator.
- **Steady conduction operator**: `-div(kappa grad T) = q` is the operator
  `div(c grad u) = s` that `docs/design/m7-growth.md` §2 ("One owner")
  assigns to a single lattice stencil solver with a per-cell coefficient. Any
  heat solve (#60) either reuses that solver with `kappa` for `c` or runs on
  the field-map mesh with a stated reason; it does not add a third solver.
  Decided in section 3, "Option C revisited": #60 builds that solver once, as
  `frenkel::numerics::stencil`, and the heat field uses it with `kappa`.
- **Random streams**: none needed. M5 is deterministic once the spot is formed.
- **Tier A table** in `CONTRIBUTING.md`: the single home of both pins and
  license reads. This note adds none.

## 7. Parameters

| Parameter | Symbol | Source | Provenance row needed |
|---|---|---|---|
| Film thermal conductivity | `kappa` | Palumbo et al. 2014 Table I (cites its own references) gives values for Al2O3 (30), Si3N4 (about 30), HfO2 (1.1) and SiO2 (1.4) W/m K. The paper says only that they are taken from the literature, not whether they are thin-film values, so a thin-film value is `assumed` until sourced | yes |
| Electrode thermal conductivity | `kappa_el` | `assumed` | yes |
| Outer radius of the thermal lump | `b` | `assumed` | yes |
| Heat fraction at the spot | `f2` | Palumbo et al. 2014: 0.5 and 0.25, by the authors' assumption, not fitted | yes |
| Collision factor | `f1` | Palumbo et al. 2014: set to 1, argued to be of order 1 | yes |
| Diffusivity prefactor | `D0` | Palumbo et al. 2014: fitted, order of magnitude only (`D` about `1e-13 cm^2/s` at 1000 K) | yes |
| Diffusion activation energy | `E_a` | Palumbo et al. 2014: fitted, 0.3 to 0.7 eV, order of magnitude only | yes |
| Spot I-V interpolation parameters | `I1, V1, I2, V2, a` | Palumbo et al. 2014, Eq. (4); `a` about 0.5. Pairs read from measured curves, so these belong to M4's conduction model, not M5 | yes |
| Melting temperature, runaway current | `T_melt`, `I_run` | Palumbo et al. 2014 Table I (melting) and text (1 to 10 uA); validity flags only | yes |
| Series conductance | `G_S` | input (compliance or access resistance) | no |
| Parallel tunnelling conductance | `G_P` | from M4 | no |
| Failure current threshold | `I_fail` | input, application dependent | no |
| Stop criterion for growth | `eps`, `t_obs` | input | no |

Values in this table that come from Palumbo et al. 2014 were fitted by the
authors to their own data and are quoted as ranges. Each is a parameter an
implementation issue must read from the published table or figure, not a
default of this note. The rows marked `assumed` are labelled so in the data
file, never "literature".

No parameter is sourced to a closed or copyleft simulator.

## 8. Verification plan

Reference curves are computed from the published formulas or cited
measurements, never from simulator output.

| Mechanism | Published trend or exact result to reproduce | Covered by (test) |
|---|---|---|
| Lumped thermal resistance | Exact textbook values of `R_film = ln(b/a)/(2 pi kappa t_ox)` and `R_disc = 1/(4 kappa_el a)`, and of their parallel combination in section 3, including each limit (one path alone). The spherical form `1/(2 pi kappa t_ox)` equals `R_film` at `ln(b/a) = 1` | `thermal.rs`: `film_and_disc_match_closed_form`, `parallel_combination_and_limits`, `spherical_is_film_at_ln_ratio_one` |
| Circuit and current | With constant `alpha`, `I(t)` equals Eq. M of section 2 (this note's derivation from Miranda et al. 2011 Eq. 1 and its circuit) to tolerance, and `P_BD` rises to a maximum and falls to zero as `G_BD` grows | `growth.rs`: `constant_alpha_reproduces_eq_m`, `spot_power_rises_to_a_maximum_then_falls_to_zero`; through M4's circuit: `tests/compliance.rs` `adapter_matches_eq_m_with_leakage`, `tests/m5_published_trends.rs` `series_resistor_spot_power_peaks_at_the_matched_load` (peak at `V^2 / (4 R_s)`) |
| Growth law | `d ln I_BD / dt = alpha` with `alpha` as in section 4; the sign of `g` for `E_a > k_B T`; order of `dI_BD/dt` in the ranges Palumbo et al. 2014 report | `growth.rs`: `alpha_matches_the_formula`, `feedback_exponent_matches_a_finite_difference`; direction against `T_spot` and `V_spot`: `tests/m5_published_trends.rs` `growth_rate_rises_with_spot_temperature`, `growth_rate_rises_with_spot_voltage` |
| Thermal conductivity effect | At matched thickness and voltage, the film with `kappa` about 1 W/m K grows faster than the one with about 30 W/m K, and two films of similar `kappa` and thickness give nearly the same rate (Palumbo et al. 2014, Fig. 4 trend; no digitised numbers from the figure) | `thermal.rs`: `spherical_model_reproduces_palumbo_eq6`, `lower_kappa_runs_hotter`; through the chain to `alpha`: `tests/m5_published_trends.rs` `lower_film_conductivity_grows_faster_and_equal_conductivity_grows_equally` |
| Compliance | Saturation current equals `G_S V` as `G_BD` grows without limit; with the stop criterion, a lower compliance current gives a higher `R_spot,final`. This second trend is the model's own; #33 found a published direction, and the one gate-oxide magnitude found is Linder 2001 Fig. 6 (`10 %–90 %` `I_BD` at a `1.2 V` readout, e.g. `16–940 nA` at a `10 µA` limit, one `1.7 nm` NFET stressed at `3.4 V`), not yet compared with the model (`docs/literature/m5-compliance-trend.md`) | `tests/compliance.rs`: `series_resistor_final_resistance_matches_ohms_law`, `current_clamp_final_resistance_is_v_spot_over_i_c`, the two trend tests; `tests/m5_published_trends.rs`: `clamped_trajectory_carries_the_clamp_current_at_every_sample`, `lower_compliance_gives_higher_final_resistance_as_published` (direction found in `docs/literature/m5-compliance-trend.md`) |
| Regime | Residual time grows as stress voltage falls, and a single rule covers all regimes (Suñé and Wu 2005). Progressive growth only below the runaway current and melting temperature, flagged otherwise (Palumbo et al. 2014) | `growth.rs`: `residual_time_to_failure_grows_as_stress_voltage_falls`, `classifier_separates_the_three_regimes`, `low_voltage_stays_soft_with_the_same_rule`; through M4's circuit: `tests/m5_published_trends.rs` `residual_time_rises_as_voltage_falls_through_the_m4_circuit`, `sweep_is_bit_identical_on_1_2_and_8_threads` |
| Capacitive discharge through the spot | A spot at fixed resistance reproduces the series RC / RLC closed forms; delivered plus series energy equals the stored-energy change; a large `C` behind a tight series limit follows Eq. M's ideal source, a small `C` is drained before the spot grows (`R C alpha` against 1); `C -> 0` gives no growth, `C -> infinity` the ideal source. No published magnitude, so these are checks of the model, not of data | `tests/compliance_capacitive.rs`: `fixed_spot_reproduces_the_rc_closed_form`, `fixed_spot_reproduces_the_underdamped_rlc_closed_form`, `delivered_energy_equals_the_stored_energy_change`, `the_current_limit_governs_a_large_capacitance_behind_a_tight_limit`, `the_stored_energy_governs_a_small_capacitance_behind_a_loose_limit`, `each_limit_governs_in_its_own_regime_both_ways_round`, `vanishing_capacitance_recovers_no_growth`, `growing_capacitance_converges_to_the_ideal_source`, `a_capacitance_sweep_is_bit_identical_on_1_2_and_8_threads` |
| Low-power limit | No growth when `P` is zero | `growth.rs`: `no_power_no_growth`; `tests/compliance.rs`: `lower_clamp_current_gives_higher_final_resistance` (2 uA, stop at index 0) |
| Validity | The model flags `a` approaching `t_ox`, `T_spot` approaching melting, and `I_BD` above the runaway level | `growth.rs`: `flags_fire_at_the_caller_set_limits` |

## 9. Implementation issues

Implementation work is filed on the issue tracker with titles beginning
`M5: ` (see `docs/roadmap.md`). The tracker lists them and their dependencies.
The compliance-circuit issue is scoped as in section 4's ownership note: the
stop criterion and `R_spot,final` on top of M4's circuit, with no divider or
clamp solve of its own.

## 10. Open questions

1. A published, numeric trend for final spot resistance against compliance
   current. **Direction resolved; magnitude measured for one device, not yet
   compared** (#33, `docs/literature/m5-compliance-trend.md`): Stathis 2002
   states for gate oxides that a lower current limit leaves lower
   post-breakdown conduction, without numbers; Linder et al. 2001 Fig. 6 gives
   the `10 %–90 %` `I_BD` range at a `1.2 V` readout for several limits (for
   example `16–940 nA` at `10 µA`, chord resistance `1.3–75 MΩ`) on a `1.7 nm`
   NFET stressed at `3.4 V`. A comparison with the model's stopping-point
   resistance needs the same bias, device and limiter. Other thicknesses,
   polarities and pulse widths have no source; the form `R = V_C / I_C` with
   `V_C` about 0.5 V (Ielmini 2016) is for resistive-switching cells. The model
   agrees in direction.
2. ~~Typeset check of Palumbo et al. 2014, Eq. (3)~~ Closed in #119: the typeset
   Eq. (3) agrees with section 4. Narrowed remainder: the paper's Fig. 4 fit
   curves were not digitised, and its fit gives order of magnitude only.
3. Thin-film thermal conductivity and the effective outer radius `b`.
4. Whether the heat source sits in the film or at the spot ends, and the value
   of `f2` (section 3).
5. Whether option A is accurate enough once `a` approaches `t_ox`.

The lateral reach of the heating of one spot, computed with the field solver
of this note, is in
[`reports/m5-lateral-heating-reach.md`](../reports/m5-lateral-heating-reach.md).
