# Literature note: dose to trap density in SiO2

Status: written for issue #399 (M2 generation, M4 leakage, M8 materials,
`docs/roadmap.md`). Citation marks follow `CONTRIBUTING.md`. Searched
2026-11-10; the search was bounded (web search plus fetching the candidates),
not exhaustive.

**Result (second search, same day): partly met.** The NASA NTRS copy of
Oldham and McLean has a text layer (the first search had taken it for a scan),
so it was **read** (text extracted in a throwaway venv in the worktree, figures
not read). Zebrev et al. (arXiv:1704.07265) was read with its equations
checked on the rendered pages. From them `frenkel::radiation` now has a SiO2
preset for the pair generation density and the field dependence of the hole
survival (`Yield::sio2`). **Still not met:** a read, published data set of
leakage or breakdown against dose to reproduce (none is tabulated in either
source), the anneal fraction (none is given as one number), and the
hole-trapping efficiency (a per-device fit). The leakage output through
`conduction/silc.rs` is also not added (see "Not done").

## Sources checked

| Source | Mark | What it offers | Verdict |
|---|---|---|---|
| Oldham and McLean, "Total ionizing dose effects in MOS oxides and devices", *IEEE Trans. Nucl. Sci.* 50(3), 483 (2003) | [read] | Pair creation energy 17 +- 1 eV, giving 8.1e12 pairs cm^-3 rad(SiO2)^-1 (Sec. II.A). The fraction of holes escaping initial recombination rises with the field and falls with the pair line density, so it depends on the particle (Sec. II.B; shown in figures only, not tabulated). Deep hole trapping near the interface; annealing by tunnelling or thermal excitation, linear in log time, partly compensation rather than removal (Sec. II.D) | Source of the pair density. Gives no numeric yield against field, no single anneal fraction and no thickness law for the trapped amount (thickness only sets the hole transport time scale) |
| Radiation-induced leakage current in 4 and 6 nm oxides (Larcher et al., *IEEE Trans. Nucl. Sci.*, 1999; Paccagnella et al., late 1990s) | [abstract] | Search snippets say RILC grows with dose, is largest at zero field, and follows a different law from SILC | Abstract and repository records only. Not read |
| Scarpa et al., thin-SiO2 radiation-induced leakage, *IEEE Trans. Electron Devices* (1997) | [unchecked] | Named in the issue from memory | Not found or opened |
| Physics-based modelling of TID-induced leakage (arXiv:1704.07265) | [read] | Eq. 12: `N_ot = eta_eff F_ot K_g t_ox D (1 - (lambda/l) ln(D/(P t1)))`, with `K_g` about 8e12 cm^-3 rad(SiO2)^-1, a tunnel-anneal term that depends on dose rate `P`, and a trapped sheet density proportional to `t_ox`. Eq. 13: `eta_eff(E) = eta0 + (E/E0)/(1+E/E0)(1-eta0)`, `eta0` = 0.05, `E0` = 0.15 MV/cm, fit to 180 nm test structures with 400 nm isolation oxide. `F_ot` fitted per device, 0.02 to 0.09 | Source of the field dependence and the thickness statement. Its constants are fits to isolation-oxide leakage, not measured yields; the leakage it computes is a parasitic field-oxide transistor, not SILC or RILC through a thin dielectric |

## What the model takes from this

The sign conflict recorded by the first search is settled by the read text:
the **hole yield rises with the field** (less recombination; Oldham and McLean
Sec. II.B, Zebrev et al. Eq. 13). The RILC snippets that said the trap density
falls with field concern the leakage a given trap density produces in thin
oxides, which was never read, and are not used.

| Quantity the issue asks for | Source read | In the tree |
|---|---|---|
| Oxide-trap yield per gray | pair density 8.1e12 cm^-3 rad^-1 (Oldham and McLean); trapped fraction `F_ot` is a per-device fit (Zebrev et al.) | `SIO2_PAIRS_PER_GY` preset times the caller's `F_ot`, `assumed` unless the caller cites it |
| Interface-trap yield | none (Oldham and McLean give the qualitative picture only) | not modelled |
| Field dependence of the yield | Zebrev et al. Eq. 13, fit constants | `FieldYield::saturating`, `sio2_eta0`, `sio2_e0`; caveat above |
| Thickness dependence | Zebrev et al. Eq. 12: sheet density proportional to `t_ox` | volume density independent of thickness, so no factor |
| Anneal fraction | none as a single number; dose-rate tunnel anneal of Eq. 12 not built in | caller input in [0, 1]; no default |
| Dose data set of leakage or breakdown | none tabulated; Zebrev et al. compare with plotted data from other papers, not read | no validation against measurement |

## Not done

1. **Leakage against dose through `conduction/silc.rs`.** The existing
   trap-assisted channel takes a trap configuration at given fields and
   energies; wiring a dose-seeded population through it needs a stack and a
   bias, and was left for a follow-up rather than guessed.
2. **A measured data set.** Candidates still unread: the thin-oxide RILC
   papers (Larcher et al. 1999; Paccagnella et al.) and the plotted data cited
   by Zebrev et al. (their refs. [18], [21], [23]). Digitizing a plot needs the
   figure itself, and the sources must be opened first.
3. **Interface-trap yield and the anneal fraction**, for lack of a read number.

Outputs against dose that *are* in the tree, on the model's own runs and not as
a comparison with measurement: the mean time to breakdown, the Weibull slope
and the 1 % time to breakdown (`crates/frenkel/tests/radiation.rs`).

## Search for a data set, 2026-11-10 (issue #399, remaining items)

Bounded: arXiv API queries on radiation-induced leakage, total ionizing dose
with oxide breakdown, and X-ray gate-oxide leakage against dose, plus one NASA
NTRS query on thin-oxide radiation-induced leakage. Result: the only relevant
hit was Zebrev et al. (arXiv:1704.07265), already read; the others were
particle-sensor, SiC and silicon-on-insulator papers, or conference
abstracts with no downloadable full text. No source was found whose leakage or
breakdown against dose could be read as numbers, so **no data set was taken**.

Consequences, stated rather than worked around:

- The validation case against a published SiO2 data set is **not met**.
  Larcher et al. 1999, Paccagnella et al. and the plotted data behind refs.
  [18], [21] and [23] of Zebrev et al. stay unopened; nothing is cited or
  digitized from them.
- Leakage against dose through `conduction/silc.rs` is **not added**. The
  issue asks for the stack and bias to come from the sourced data set, so
  without one they would be guessed.
- The anneal fraction and the interface-trap yield have no read number and
  stay caller inputs, as before.


## Third search for a data set, 2026-11-10 (issue #399)

Sources the first two passes did not try: university repository records
(Modena IRIS, Padova), OSTI, CERN-related open theses and the CORE mirror.
Queries: RILC in thin gate oxides with Larcher, Paccagnella; OSTI records on
radiation-induced leakage in ultra-thin SiO2; CERN CDS records on RILC in thin
oxide MOS capacitors. OSTI, CORE, HAL, Semantic Scholar and Unpaywall were each
tried only through these queries or one fetch; Zebrev et al. refs. [18], [21],
[23] were not located as open full texts.

Result, by what was actually opened:

- OSTI 644176 (Scarpa et al., IEEE Trans. Nucl. Sci. 44(6), 1997; 4.4 nm oxide,
  Co-60): [abstract] record opened. No full text, no numbers on leakage against
  dose.
- Larcher et al., IEEE Trans. Nucl. Sci. 46(6), 1999; Ceschia et al. 1998;
  Scarpa et al. 1999: [abstract] only, through repository records. They say RILC
  grows about linearly with dose and is largest at zero field; no values.
- CORE download 44175158: HTTP 403, not read.
- Borghello PhD thesis (Univ. of Udine): exceeds the fetch size limit, not
  read; its subject is 130 nm CMOS, where field-oxide leakage dominates.

No source with leakage or breakdown against dose as readable numbers was
found, so **no data set was taken** and nothing was digitized. The leakage
against dose item and the data-set validation case stay **not met**; the stack
and bias that item needs would otherwise be guessed. A further search of this
kind would not change the answer.
