# Literature note: dose to trap density in SiO2

Status: written for issue #399 (M2 generation, M4 leakage, M8 materials,
`docs/roadmap.md`). Citation marks follow `CONTRIBUTING.md`. Searched
2026-11-10; the search was bounded (web search plus fetching the candidates),
not exhaustive.

**Result: stop rule reached. No source for the SiO2 yield, its field or
thickness dependence, the anneal fraction, or a dose data set could be read,
so `frenkel::radiation` carries no SiO2 preset and no validation against
measurement.** Every yield in the tree is a caller input, `assumed` unless the
caller cites it. Of the "Done when" of #399, the structural parts are met
(zero dose bit-identical, anneal in [0, 1], typed refusal of a dose with no
yield, provenance rows) and the data-set comparison is **not** met.

## Sources checked

| Source | Mark | What it offers | Verdict |
|---|---|---|---|
| Oldham and McLean, "Total ionizing dose effects in MOS oxides and devices", *IEEE Trans. Nucl. Sci.* 50(3), 483 (2003) | [abstract] | Review of generation, transport, trapping and interface-trap formation. Search snippets say hole yield rises with oxide field (less recombination) | A scanned copy exists on NASA NTRS (document 20030032300, PDF of page images with no text layer). No OCR tool is available on this host and host-wide installs are not allowed, so it was not read. **Next step: OCR it in a throwaway environment and extract the yield against field and the anneal behaviour** |
| Radiation-induced leakage current in 4 and 6 nm oxides (Larcher et al., *IEEE Trans. Nucl. Sci.*, 1999; Paccagnella et al., late 1990s) | [abstract] | Search snippets say RILC grows with dose, is largest at zero field, and follows a different law from SILC | Abstract and repository records only. Not read |
| Scarpa et al., thin-SiO2 radiation-induced leakage, *IEEE Trans. Electron Devices* (1997) | [unchecked] | Named in the issue from memory | Not found or opened |
| Physics-based modelling of TID-induced leakage (arXiv:1704.07265) | [abstract] | Snippet says leakage is sensitive to hole-trapping efficiency and field-dependent charge yield, with an effective charge yield in the trap-density equation | Open access, but not read in full; no equation taken |

## What the model takes from this

Only the **form**, as reported secondhand in the snippets above and so not a
cited result: trap density linear in dose, falling with the oxide field during
irradiation in the snippets' reading of RILC but with hole yield rising with
field in the snippets' reading of Oldham and McLean. These two statements do
not agree on the sign of the field dependence of the *final* trap density, so
no field dependence is built in. `FieldYield` is a caller-supplied table, and a
field outside it is refused.

| Quantity the issue asks for | Source read | In the tree |
|---|---|---|
| Oxide-trap and interface-trap yield per gray | none | caller input, `assumed` |
| Field dependence of the yield | none | caller-supplied `FieldYield` table; no default |
| Thickness dependence | none | not modelled; density is per volume (`assumed`: none) |
| Anneal fraction | none | caller input in [0, 1]; no default |
| Dose data set of leakage or breakdown | none | no validation against measurement |

## Next steps

1. OCR Oldham and McLean 2003 in a throwaway venv (not on the host) and read
   the hole-yield and anneal sections; upgrade its mark to [read] only then.
2. Find one open data set of RILC or time to breakdown against dose for SiO2
   and add it as a validation case with a stated tolerance.
3. With a read yield, add a SiO2 preset as `Parameter`s with a `Citation`
   source, and rows for each in `docs/data-provenance.md`.
