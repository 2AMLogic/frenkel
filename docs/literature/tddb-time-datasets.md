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
| Wu2002, Stathis2002, Nicollian2007 (see `weibull-thickness.md`) | [read] | β against thickness, not times. Nicollian2007 states 4–5 voltages × about 50 devices (§1.5.3), but the t_BD-against-voltage figures behind Fig. 4.53 were not located or read for this note | Wu2002 and Stathis2002 are archived publisher copies; Nicollian2007 is an open thesis; licence not stated on the copies read | Not taken: no times. The Nicollian2007 t_BD figures remain the cheapest lead, left for #265 |
| Qian et al., *Materials* 17(7), 1455 (2024), doi:10.3390/ma17071455 (SiC power MOSFET gate oxide, about 44 nm estimated) | [read] (via the PMC full text, PMC11012970) | Own measurements. Only Table 1 (device data). Average t_BD against stress current is plotted (Fig. 8) with a fitted 1/I line, tBD = 0.071·I^−1.017 s (Eq. 15). No β, no t63, no per-point sample size, no censoring | CC BY 4.0 per the PMC page | Rejected: no per-device times, no β or `n` per point, and a thick (about 44 nm) SiC-MOS oxide, not the thin-oxide regime of the Weibull rows |
| Costa et al., arXiv cond-mat/0602515 (2006) | [read] (text extracted from the arXiv PDF; figures not inspected) | Reanalysis of t_BD from Teramoto et al., *Microelectron. Reliab.* 41, 47 (2001) (6.9 nm SiO2, 12.7 MV/cm, areas 1e-4 and 1e-5 mm²). The data "were obtained through direct scanning of the figures" of that paper; no table | Teramoto2001 is a closed-journal figure | Rejected: closed-journal figure, reuse terms unclear (`CONTRIBUTING.md`) |
| O Driscoll, MEng thesis, Inst. of Technology Tralee (2004), `sword.mtu.ie/allthe/803` | [abstract] | Abstract says TDDB on 7, 15 and 20 nm oxides; open access per the repository record | Not stated | Unresolved: the PDF returned HTTP 403 / a bot challenge from this host, so its tables are unseen. A person or another host could read it; if it tabulates times with `n` it would qualify |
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

## Next steps

1. Read the O Driscoll thesis (or Nicollian2007's t_BD figures) from a host that can fetch it; add rows if it tabulates times with `n` and censoring.
2. If neither does, #265 proceeds on the Nelson set with the label above, and clause (c)'s "calibrated, sourced value for that dataset" stays open for a thin-film set.
