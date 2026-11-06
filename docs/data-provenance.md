# Data provenance

Every dataset, constant and example parameter in the tree has a row here. See
`CONTRIBUTING.md` for what counts as a source. A parameter that cannot be
sourced is labelled `assumed`.

| Name | Value | Unit | Where used | Source | Uncertainty |
|---|---|---|---|---|---|
| `EPS0` (vacuum permittivity) | 8.854 187 8188e-12 | F/m | `crates/frenkel/src/fields.rs` | CODATA 2022, P. J. Mohr et al., Rev. Mod. Phys. 97, 025002 (2025), doi:10.1103/RevModPhys.97.025002 | 1.4e-21 F/m (standard) |
| Example layer thicknesses and relative permittivities (5 nm / 3.9, 3 nm / 20, and the five-layer test stack) | as in the tests | m, 1 | unit tests in `crates/frenkel/src/fields.rs` | assumed: illustrative numbers for checking the closed form, not material data | none; not used as reference data |
