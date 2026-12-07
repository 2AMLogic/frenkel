# Literature note: is there an open thin-film TDDB dataset with failure times?

Status: written for issue #264 (M11 clause (c), `docs/roadmap.md`). Consumer:
issue #265, which fits `λ_ref` to a provenance-listed dataset.

**Result: path B. No open source with failure times, or with digitizable
`t63` and β plus sample size and censoring, was found.** No row is added to
`docs/data-provenance.md`, and no time is reconstructed from a β row. The
search was bounded (web search plus reading the candidates below, 2026-11-08),
not exhaustive. Citation marks follow `CONTRIBUTING.md`. Updated 2026-12-06
(#702): the Nelson 1972 paper is read; see "Reading of 2026-12-06" below.

## Sources checked

| Source | Mark | What it offers | Reuse terms | Verdict |
|---|---|---|---|---|
| Wu2002, Stathis2002, Nicollian2007 (see `weibull-thickness.md`) | [read] | β against thickness, not times. Nicollian2007 states 4–5 voltages × about 50 devices (§1.5.3), but the t_BD-against-voltage figures behind Fig. 4.53 were not located or read for this note | Wu2002 and Stathis2002 are archived publisher copies; Nicollian2007 is an open thesis; licence not stated on the copies read | Not taken: no times. #265 checked the t_BD figures (2026-11-08, full text from `ris.utwente.nl`): the thesis has no tables, and its t_BD figures (e.g. Figs. 3.11, 3.12) plot t50% per stress leg, not per-device times. Copyright © 2007 the author, no reuse licence stated. Rejected |
| Qian et al., *Materials* 17(7), 1455 (2024), doi:10.3390/ma17071455 (SiC power MOSFET gate oxide, about 44 nm estimated) | [read] (via the PMC full text, PMC11012970) | Own measurements. Only Table 1 (device data). Average t_BD against stress current is plotted (Fig. 8) with a fitted 1/I line, tBD = 0.071·I^−1.017 s (Eq. 15). No β, no t63, no per-point sample size, no censoring | CC BY 4.0 per the PMC page | Rejected: no per-device times, no β or `n` per point, and a thick (about 44 nm) SiC-MOS oxide, not the thin-oxide regime of the Weibull rows |
| Costa et al., arXiv cond-mat/0602515 (2006) | [read] (text extracted from the arXiv PDF; figures not inspected) | Reanalysis of t_BD from Teramoto et al., *Microelectron. Reliab.* 41, 47 (2001) (6.9 nm SiO2, 12.7 MV/cm, areas 1e-4 and 1e-5 mm²). The data "were obtained through direct scanning of the figures" of that paper; no table | Teramoto2001 is a closed-journal figure | Rejected: closed-journal figure, reuse terms unclear (`CONTRIBUTING.md`) |
| O Driscoll, MEng thesis, Inst. of Technology Tralee (2004), `sword.mtu.ie/allthe/803` | [abstract] | Abstract says TDDB on 7, 15 and 20 nm oxides; open access per the repository record | Not stated | Unresolved: the PDF returned HTTP 403 / a bot challenge from this host, so its tables are unseen. #265 tried again on 2026-11-08 (browser user agent: still 403; the CORE aggregator also serves a bot challenge; OpenAlex has no record). A person could read it; if it tabulates times with `n` it would qualify. Listed on #289 |
| Pompl and Röhner, *Microelectron. Reliab.* (2005), "Voltage acceleration and t63.2 of 1.6–10 nm gate oxides" | [abstract] (search record only) | Title promises t63.2 against voltage across thicknesses | Paywalled | Not taken: not open |
| W. Nelson, "Graphical analysis of accelerated life test data with the inverse power law model," *IEEE Trans. Reliab.* R-21(1), 2–11 (1972), doi:10.1109/TR.1972.5216164 | [read] (#702) | Table I, p. 3: times to breakdown of an insulating fluid at 26 to 38 kV, 76 complete times in minutes (3, 5, 11, 15, 19, 15 and 8 samples), in increasing order at each voltage; the fluid, electrode area, gap and temperature are not stated. Inverse power law model (Eq. 1, Eqs. 7–10); its graphical fit of the table has Weibull shape `0.81` (p. 6) and exponent `n* = 17.4` (p. 8) | General Electric data, which the paper says are "used here only for the purpose of illustrating the inverse power law model" (p. 3); no licence is stated; the copy read carries the IEEE Xplore licensed-use footer | A statistics-only set: a fluid has no rate law to calibrate. The 76 values are not transcribed until the reuse terms are settled |
| OSU group SiC MOSFET TDDB papers (commercial 1.2 kV devices) | [unchecked] | Weibull t63 against gate bias in plots, 10 and 80 devices as reported in a search snippet | Not checked | Not taken: not read, and SiC power devices rather than thin-film dielectrics |

A search for a Zenodo, Figshare or "source data" release of raw TDDB times
found none.

## Fallback for #265: statistics-only check (Nelson)

W. Nelson, *IEEE Trans. Reliab.* R-21(2), 1972 (the roadmap reference), is
the named fallback. A 15-point time-to-breakdown set for an insulating fluid
at a constant 36 kV appears in a secondary source (an arXiv note on the
inverse Weibull distribution, arXiv:1305.6909, seen only as a search snippet)
and is attributed there to Nelson (1982, p. 105), a book. **Mark: [read]**
since 2026-12-06 (#702; see "Reading of 2026-12-06" below). The 1972 paper
holds the table itself: its Table I, p. 3, has 76 times in minutes at 26 to
38 kV, including the 15 points of the 36 kV column, so the 1982 book is not
needed. The values are still not copied here, because the reuse terms are
not settled. It exercises the Weibull fit and
the credible-interval machinery only. It is not a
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

Mark stays **[unchecked]** at that date. Neither source says which one holds
the table, and
the reuse terms are unknown. No value was taken from the arXiv snippet,
and no time was reconstructed from a Weibull slope. Both Nelson sources and
the O Driscoll thesis are listed on #289 ("Papers to collect").

### Reading of 2026-12-06 (#702): source settled, nothing fitted

The 1972 paper was read from the fleet paper library
(`10.1109_TR.1972.5216164.pdf`) through the OCR text layer of a 600 dpi scan,
with the quoted lines checked against the page.

- **The table.** Table I, p. 3 ("Illustrative Data and Plotting Positions"):
  times to breakdown of "an insulating fluid subjected to various constant
  elevated test voltages" (p. 2) at 26, 28, 30, 32, 34, 36 and 38 kV, in
  increasing order at each voltage: 3, 5, 11, 15, 19, 15 and 8 samples, 76 in
  all, none censored. The table prints no unit; the figures that plot the
  same data are labelled "MINUTES TO BREAKDOWN". First entries: 5.79,
  1579.52 and 2323.70 min at 26 kV. The full transcription from the page
  image is the first reader's notes on #289; the text layer agrees with it on
  every clear entry.
- **Conditions not given:** the fluid, the electrode area and gap ("a pair of
  parallel plate electrodes of a certain area and separation"), the
  temperature and the waveform. The stress is reported as voltage because the
  geometry was fixed (p. 2).
- **Model.** Inverse power law `θ(V) = 1/(K V^n)` (Eq. 1), a Weibull life at
  each stress with a shape independent of stress, the plotting position
  `100(i − 0.5)/n` (Eq. 7), and `n* = log(θ1*/θ2*)/log(V2/V1)` with
  `K* = 1/(θ2* V2^n*)`. The graphical estimates for this table are shape
  `m = 0.81` (p. 6) and 63.2 % percentiles at 20 and 40 kV of `105 000` and
  `0.60 min`, hence `n* = 17.4` and `K* = 8.00 × 10⁻²⁸` as printed (p. 8).
- **Reuse terms.** The data are General Electric's; the acknowledgment (p. 10)
  thanks R. Kaufman and G. Kaufmann, who "generously permitted the use of
  their data in the example", and p. 3 says the data are "used here only for
  the purpose of illustrating the inverse power law model". The article
  prints no copyright line and states no licence for the data; the copy read
  carries the IEEE Xplore licensed-use footer. Citing the numbers with the
  DOI is the intended use; reproducing the table wholesale in this
  repository would need the publisher's terms, which is an operator decision.

So the source question of #265 is settled. The fit itself is still unbuilt,
and it would be statistics-only: a fluid has no rate law to calibrate. The
caveat above about a stand-in law for `S` still applies.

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

1. The Nelson source is read (#702). It remains to settle whether its terms
   allow the 76 times to be transcribed; if they do, add a
   `docs/data-provenance.md` row per dataset and reopen the statistics-only
   fit (see the caveat above). The O Driscoll thesis is still requested on
   #289; if it tabulates times with `n` and censoring and its terms allow
   reuse, it gets a row in the same way.
2. Clause (c)'s "calibrated, sourced value for that dataset" stays open for
   a thin-film set either way. A Nelson fit would be statistics-only.
