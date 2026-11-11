# Literature note: image-force lowering of the tunnelling barrier

Status: written for issue #442 (M4 conduction); both sources read in the
second pass (2026-11-11). Citation marks follow `CONTRIBUTING.md`.

| Source | Mark | What it offers | Verdict |
|---|---|---|---|
| J. G. Simmons, J. Appl. Phys. 34, 1793 (1963), Eqs. 31-34 | [read] | Image energy between two electrodes: Eq. 31 `V_i = −(e²/4πε)[1/(2x) + Σ_{n≥1} (ns/((ns)²−x²) − 1/(ns))]`; Eq. 32 `V_i(s/2) = −(e²/2πεs) ln 2`; Eqs. 33-34 `V_i = −1.15 λ s²/(x(s−x))`, `λ = e² ln 2/(8πεs)` | Eqs. 32-34 are consistent with Eq. 31 (`1.15 · 4λ/s` is 1.15 times the Eq. 32 value). The prefactor is `8π` in the paper, so the issue quoted it correctly |
| J. C. Brewer et al., Appl. Phys. Lett. 85, 4133 (2004), doi:10.1063/1.1812831 | [read] | Full text (Caltech record 1680, `BREapl04.pdf`). Fig. 3: barrier height against voltage, 15 nm SiO2 on n-Si, simulation curve with image lowering; Eqs. 2-3 repeat Simmons with `λ = e² ln 2/8πεs`, `ε_opt` 2.5, Ref. 16 = Simmons | The issue's description matches the paper, except the value at 3 V (about 3.81 eV on the curve, not 3.7) |

## Resolving the `λ` prefactor

Simmons' Eq. 31 has the single-plane limit `−e²/(8πεx)` (the `n ≥ 1` terms
vanish as `s → ∞`). The classical image energy of a charge in a dielectric
against one grounded plane is `−e²/(16πεx)` (method of images, e.g. Jackson,
*Classical Electrodynamics*, [textbook]; the engine's test also re-derives it).
Simmons' energy is therefore twice the classical one, and his `8π` is a
printed convention of the paper, carried by Brewer et al. The engine uses
`16π` (`ImageForce`), the classical value, which agrees with the exact series
to 15 % under the 1.15 form. No source was found explaining the factor 2, and
this note does not claim to know whether it is an error, a different
definition of `ε`, or an energy-versus-potential convention.

## Comparison with Brewer Fig. 3 (read off the plot, about ±0.02 eV)

Silicon-side simulation curve: about 4.12 eV at 0.8 V, 3.90 eV at 2 V, 3.81 eV
at 3 V. Flat-band voltage 0.7 V (Brewer), so the oxide bias is `V − 0.7`. The
offset (3.0 eV) is illustrative; only the fall from 0.8 V is compared
(`tests/conduction_barrier.rs`, `brewer_fig3_fall_with_bias_is_read_and_compared`):

| V | paper fall (eV) | engine, `16π`, `ε_opt` 2.5 | engine, `8π` form (`ε_opt` 1.25) |
|---|---|---|---|
| 2 | 0.22 | 0.142 | 0.197 |
| 3 | 0.31 | 0.208 | 0.290 |

**Result: met, with a finding.** The printed `8π` form reproduces the figure
within the reading error (0.03 eV). The `16π` default falls short by about a
third. The figure's curve also includes the field solution of Brewer et al.
(their own dielectric constant, not stated), so agreement of the `8π` form
may in part be compensation. The default is **not changed** here: it is the
classical value, and the choice between the classical energy and the
published form is a modelling decision left to #440. The ε_opt halving
reproduces the `8π` form without code.
