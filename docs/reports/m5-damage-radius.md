# M5 report: threshold radius of a heat pulse

Milestone M5 in [`roadmap.md`](../roadmap.md), issue #356. Code:
`crates/frenkel/src/thermal/damage.rs`. Test:
`crates/frenkel/tests/thermal_damage_radius.rs`. Inputs are `assumed`
(`data-provenance.md`, "Damage radius test inputs").

## 1. What was built

The region of a temperature field above a caller-stated threshold, around a
heat source, and its radius against the energy of a rectangular pulse. It
adds no solver: the field is `HeatField::steady` or repeated
`HeatField::step`; the module thresholds it (cells connected to the source
through medium cells, sinks excluded) and reports cell count, volume, reach
(largest distance from the source cell centre) and the equivalent-sphere
radius. `PulseProbe` gives the radius at the end of a pulse, a sweep over
widths (energy `P w`) and the largest energy within a radius limit by
bisection on the width. Thresholds are inputs; none is shipped.

## 2. Checks against closed forms (Carslaw and Jaeger 1959, textbook)

Measured in a debug-profile run of the test (cell edge 0.5 nm, SiO2
`kappa` = 1.4 W/(m K), 1 uW):

| Case | Closed form | Measured |
|---|---|---|
| Steady point source, infinite medium (outer layer pinned to the closed form), radius 8 cells | `P / (4 pi kappa r)` | equivalent radius 0.56 % off (1.4 % at radius 4 cells, so it falls under refinement); reach within one cell |
| Point source switched on, `t` = 3e-12 s, 12 K threshold | `P erfc(r / (2 sqrt(D t))) / (4 pi kappa r)` | 2.9 % off with 24 backward-Euler steps (4.3 % with 6) |
| Point source on a half-space surface, radius 8 cells | twice the full-space rise | equivalent radius 0.11 % off |
| Isothermal disc of 4 cells on a half-space | conductance `4 kappa a` (`disc_resistance`) | conductance 13.9 % off (a staircase disc); far-field radius of the measured power 5.8 % off |

The 14 % disc conductance is the discretisation of a disc of four cells, not
a model difference; it is reported, not tuned away.

**Not checked:** a closed form for two parallel conducting plates is not cited
from the book, so none is claimed. That geometry has tests of direction only.

## 3. Direction

On a film between two electrode layers and sinks (assumed conductivities):
the radius grows with power, with pulse width and with film thickness, and
shrinks with a better-conducting film and with stronger electrode conduction.
The end-of-pulse radius is non-decreasing in the width, so bisection on the
width finds the largest energy within a limit. Edge cases: a threshold above
the source cell's temperature gives zero radius; below ambient gives the
whole connected medium.

## 4. Limits

- The radius is resolved to about one cell edge and changes in steps.
- The region after the pulse (the heat keeps spreading) is not reported.
- Backward Euler is first order in the step; the closed-form error above
  includes it.
- Not done, by scope of the issue: energy delivered by a series element
  (#344, #357), the reach into a neighbouring film (#349, #345), growth or
  transport of the final conducting region (no read source; see #289), and
  radius quantiles over an ensemble (#351). No energy against spot-size
  comparison is claimed, because no read source for it is cited.
