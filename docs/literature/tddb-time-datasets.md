# Literature note: is there an open thin-film TDDB dataset with failure times?

Status: written for issue #264 (M11 clause (c), `docs/roadmap.md`). Consumer:
issue #265, which fits `λ_ref` to a provenance-listed dataset.

**Result: path B. No open source with failure times, or with digitizable
`t63` and β plus sample size and censoring, was found.** No row is added to
`docs/data-provenance.md`, and no time is reconstructed from a β row. The
search was bounded (web search plus reading the candidates below, 2026-11-08),
not exhaustive. Citation marks follow `CONTRIBUTING.md`.

## Sources checked

| Source | Mark | What it offers | Reuse terms | Verdict |
|---|---|---|---|---|
| Wu2002, Stathis2002, Nicollian2007 (see `weibull-thickness.md`) | [read] | β against thickness, not times. Nicollian2007 states 4–5 voltages × about 50 devices (§1.5.3), but the t_BD-against-voltage figures behind Fig. 4.53 were not located or read for this note | Wu2002 and Stathis2002 are archived publisher copies; Nicollian2007 is an open thesis; licence not stated on the copies read | Not taken: no times. #265 checked the t_BD figures (2026-11-08, full text from `ris.utwente.nl`): the thesis has no tables, and its t_BD figures (e.g. Figs. 3.11, 3.12) plot t50% per stress leg, not per-device times. Copyright © 2007 the author, no reuse licence stated. Rejected |
| Qian et al., *Materials* 17(7), 1455 (2024), doi:10.3390/ma17071455 (SiC power MOSFET gate oxide, about 44 nm estimated) | [read] (via the PMC full text, PMC11012970) | Own measurements. Only Table 1 (device data). Average t_BD against stress current is plotted (Fig. 8) with a fitted 1/I line, tBD = 0.071·I^−1.017 s (Eq. 15). No β, no t63, no per-point sample size, no censoring | CC BY 4.0 per the PMC page | Rejected: no per-device times, no β or `n` per point, and a thick (about 44 nm) SiC-MOS oxide, not the thin-oxide regime of the Weibull rows |
| Costa et al., arXiv cond-mat/0602515 (2006) | [read] (text extracted from the arXiv PDF; figures not inspected) | Reanalysis of t_BD from Teramoto et al., *Microelectron. Reliab.* 41, 47 (2001) (6.9 nm SiO2, 12.7 MV/cm, areas 1e-4 and 1e-5 mm²). The data "were obtained through direct scanning of the figures" of that paper; no table | Teramoto2001 is a closed-journal figure | Rejected: closed-journal figure, reuse terms unclear (`CONTRIBUTING.md`) |
| O Driscoll, MEng thesis, Inst. of Technology Tralee (2004), `sword.mtu.ie/allthe/803` | [abstract] | Abstract says TDDB on 7, 15 and 20 nm oxides; open access per the repository record | Not stated | Unresolved: the PDF returned HTTP 403 / a bot challenge from this host, so its tables are unseen. #265 tried again on 2026-11-08 (browser user agent: still 403; the CORE aggregator also serves a bot challenge; OpenAlex has no record). A person could read it; if it tabulates times with `n` it would qualify. Listed on #289 |
| Pompl and Röhner, *Microelectron. Reliab.* (2005), "Voltage acceleration and t63.2 of 1.6–10 nm gate oxides" | [abstract] (search record only) | Title promises t63.2 against voltage across thicknesses | Paywalled | Not taken: not open |
| OSU group SiC MOSFET TDDB papers (commercial 1.2 kV devices) | [unchecked] | Weibull t63 against gate bias in plots, 10 and 80 devices as reported in a search snippet | Not checked | Not taken: not read, and SiC power devices rather than thin-film dielectrics |

A search for a Zenodo, Figshare or "source data" release of raw TDDB times
found none.

## Fallback for #265: statistics-only check (Nelson)

W. Nelson, *IEEE Trans. Reliab.* R-21(2), 1972 (the roadmap reference), is
the named fallback. A 15-point time-to-breakdown set for an insulating fluid
at a constant 36 kV appears in a secondary source (an arXiv note on the
inverse Weibull distribution, arXiv:1305.6909, seen only as a search snippet)
and is attributed there to Nelson (1982, p. 105), a book, not the 1972 paper.
**Mark: [unchecked].** Neither the 1972 paper nor the book was read, so the
values are not copied here. #265 must read the table at its source, confirm
which of the two holds it, and check its terms before using it. It exercises
the Weibull fit and the credible-interval machinery only. It is not a
thin-film `λ_ref` calibration, so #265's `λ_ref` for that set would be
labelled statistics-only, not "calibrated" in the clause (c) sense.

### Outcome of #265 (2026-11-08): stopped, nothing fitted

#265 was to run the statistics-only check on this table. It stopped on its
own stop rule, because no source could be read:

- **Nelson 1972** (doi:10.1109/TR.1972.5216164, *IEEE Trans. Reliab.*
  R-21(1), 2–11, "Graphical Analysis of Accelerated Life Test Data with the
  Inverse Power Law Model"; the issue number is 1 per Crossref, not 2 as
  above). Crossref lists only the IEEE licence. The full-text link returns
  a login page. No open copy was found.
- **Nelson 1982**, *Applied Life Data Analysis* (Wiley). The only open copy
  found is the Internet Archive record `appliedlifedataa0000nels`, which is
  print-disabled lending only and cannot be read by an agent.

Mark stays **[unchecked]**. Neither source says which one holds the table,
and the reuse terms are unknown. No value was taken from the arXiv snippet,
and no time was reconstructed from a Weibull slope. Both Nelson sources and
the O Driscoll thesis are listed on #289 ("Papers to collect").

A follow-up that gets the table must also settle one point about the method
before fitting. #261's `λ_ref` is the pure time scale of a *simulated*
oxide rate law: `t_BD = S / λ_ref`, with the law of `S` fitted to one
reference run at `λ_ref = 1` (`docs/design/m11-calibration.md` §1–2). A
fluid has no such run. So the fit needs a stated stand-in law for `S`, for
example a Weibull with `η_S = 1`, which makes `λ_ref` the reciprocal
Weibull scale. Its `β_S` then needs a source of its own, or a joint fit,
which #261's one-parameter grid in `ln λ_ref` does not do. The result
would be labelled a statistics demonstration. If no stand-in is defensible
without inventing a fluid model, close rather than fit.

## Next steps

1. When the operator supplies the O Driscoll thesis or a Nelson source
   (#289), read it. If it tabulates times with `n` and censoring and its
   terms allow reuse, add a `docs/data-provenance.md` row and reopen the
   fit (see the caveat above).
2. Clause (c)'s "calibrated, sourced value for that dataset" stays open for
   a thin-film set either way. A Nelson fit would be statistics-only.
