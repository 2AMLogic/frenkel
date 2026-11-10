# SiO2 / high-k bilayer: which layer fails first

Status: written for issue #438 (acceptance criterion on the bilayer). The
search was bounded (two web searches, one full-text fetch), 2026-11-10, not
exhaustive. Same form as the #399 records in `radiation-sio2.md`.

## What was searched

- "SiO2 interfacial layer thickness HfO2 bilayer TDDB which layer breaks down
  first electric field division".
- "gate stack SiO2/high-k dielectric breakdown interlayer thickness
  dependence time-dependent dielectric breakdown".

Hits named: Padovani and La Torraca 2023 (open access, CC BY), Padovani's
SISPAD 2023 paper, Bersuker et al. (already [abstract], `m8-stacks.md`),
Krause et al. (SiO2/high-k on 4H-SiC, Mater. Sci. Forum 1158), and
Suñé, Wu and Tous (already [abstract]). Only the first was opened; the
others were seen as search snippets only and nothing is taken from them.

## What was read

**Padovani and La Torraca**, "A simple figure of merit to identify the first
layer to degrade and fail in dual layer SiOx/HfO2 gate dielectric stacks",
*Microelectronic Engineering* 281, 112080 (2023),
doi:10.1016/j.mee.2023.112080: **[read]** (full text, 8 pages).

- Field division by Gauss's law, `F_HK kappa_HK = F_IL kappa_IL` (eq. 5), the
  relation the layer fields of `fields::solve_stack` obey.
- The IL/HK degradation index `DI = (F_BD,IL / F_BD,HK)(kappa_IL / kappa_HK)`
  (eq. 6): below 1 the IL breaks first, above 1 the high-k.
- Table 4: 12 A SiOx / 30 A HfO2, `kappa_IL` 3.9, `kappa_HK` 21, `F_BD,IL`
  15 MV/cm, `F_BD,HK` 4 MV/cm, `DI` 0.7 (IL first); 8 A / 20 A, `kappa_IL` 6,
  `DI` 1.07 (high-k first). The arithmetic is checked in the test
  `the_published_degradation_index_arithmetic_is_reproduced`.
- The paper says published studies are about evenly split on which layer
  fails first, and that a thin IL with a raised `kappa_IL` can hand the first
  failure to the high-k.

## Outcome

- The first-failing-layer statements of Figs. 4 and 5 come from the closed
  commercial simulator Ginestra. By `CLAUDE.md` they are **not reference
  data** here and nothing is taken from them.
- `DI` needs a breakdown field per layer, which frenkel's stub laws do not
  have, so frenkel's first-failing layer is **not compared with DI**. Only the
  published arithmetic and the Gauss-law field division are used.
- Thickness enters `DI` only through `kappa_IL`; the paper gives no curve of
  first-failing layer against interlayer thickness at fixed material
  constants. **No published thickness sweep was found**, and the Casperson
  thesis stays unread (#289).
- The sweep in `stack_layer_laws.rs`
  (`bilayer_interlayer_sweep_matches_the_analytic_field_division`) is a
  **consistency check**: the layer fields equal the analytic division, the
  one-cell case equals competing exponentials, and the first-failing layer
  changes along the sweep under stub laws whose high-k prefactor is `assumed`.
  It reproduces no published number.
