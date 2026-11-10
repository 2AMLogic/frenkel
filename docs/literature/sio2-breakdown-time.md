# Literature note: measured time to breakdown of ultra-thin SiO2

Status: written for issue #343 (M2 and M11 clause (c), `docs/roadmap.md`).
Citation marks follow `CONTRIBUTING.md`. Searched 2026-11-10; the search was
bounded (web search plus fetching the candidates), not exhaustive.

**Result: stop rule reached. No source with measured breakdown times could be
read, so no preset, validation table or provenance row is added.** `LAMBDA_REF`
stays `assumed` and `SampleResult::time_calibrated` stays false. Of the issue's
"Done when" (two independent read datasets spanning three decades of time), 0
of 2 datasets are met. No time is reconstructed from a β row and none is
invented.

## Sources checked

| Source | Mark | What it offers | Reuse terms | Verdict |
|---|---|---|---|---|
| Gasparri, Bernardoni, Del Croce and Baschirotto, "Ultra-thin oxide breakdown for OTP development in power technologies", *Elektrotechnik und Informationstechnik* 138(1), 44 (2021), doi:10.1007/s00502-020-00838-1 | [abstract] | Antifuse cell in a 350 nm CMOS power technology; models time to breakdown against voltage and oxide thickness. Closest match to the sub-millisecond intended-breakdown regime | Copyright reserved; the repository PDF is restricted, "request a copy" only (`boa.unimib.it/handle/10281/292316`) | Not read. Listed for #289 |
| Wu and Suñé, "Power-law voltage acceleration: a key element for ultra-thin gate oxide reliability", *Microelectron. Reliab.* 45, 1809 (2005) | [abstract] | Search snippet: `T_BD` follows a power law in voltage, with a thickness-independent exponent for `T63`; the exponential model overestimates lifetime for thin oxides | Paywalled (ScienceDirect) | Not read. Already on #289 |
| "Experimental evidence of T_BD power-law for voltage dependence of oxide breakdown" (ResearchGate record 3065006) | [abstract] | Title only | Full text returned HTTP 403 | Not read. Listed for #289 |
| "Interplay of voltage and temperature acceleration of oxide breakdown for ultra-thin gate oxides" (ResearchGate record 222403210) | [unchecked] | Title only, from a search record | Not fetched | Listed for #289 |
| "Time dependent breakdown of ultrathin gate oxide" (ResearchGate record 3064069) | [unchecked] | Title only | Not fetched | Listed for #289 |
| Patents US 7982285, US 7323761 (antifuse with heating element) | [abstract] | Search snippet says time to breakdown and breakdown voltage are plotted for 7.3, 4.1 and 2.8 nm oxides, with a 4.7 V programming voltage | Patent text; figure data not extracted | Not taken: a patent figure is not a citable dataset, and nothing was read |
| Sources already rejected in `tddb-time-datasets.md` (Nicollian2007, Qian2024, Costa2006, O Driscoll 2004, Pompl and Röhner 2005, Nelson) | as there | No usable times | as there | Not repeated here |

Two further searches (antifuse programming time against voltage; open
thesis or arXiv with `t63` against gate voltage at about 2 nm) found no open
source with a table or digitizable figure of times at millisecond or shorter
pulse widths.

## Answers to the acceptance criteria

- **Time at sub-millisecond pulse widths** (criterion 2): searched, none
  found that could be read. Sources tried are the rows above.
- **Does the power law hold at sub-millisecond voltages** (criterion 5):
  unanswered. Only the abstract-level claim of Wu and Suñé 2005 (power law
  preferred for thin oxides) was seen, and no failure at high voltage was
  seen in any source. The existing `VALIDITY` (1.9 V to 6.0 V, Wu 2002) is
  unchanged.
- **Area and polarity transferability** (criterion 7): nothing to report from
  the sources. Wu 2002 Fig. 6 puts both polarities on one line (see
  `crates/frenkel/src/kinetics/power_law.rs`), which says nothing about area.

## Next steps

1. A person with access requests Gasparri 2021 (link above), and collects the
   Wu and Suñé 2005 paper and the two ResearchGate-listed papers. Add them to
   #289.
2. If any tabulates `t63`, β, area, polarity and sample size, add a
   `docs/data-provenance.md` row per dataset, fit `λ_ref` to one by the method
   in `docs/design/m11-calibration.md`, and check the second out of sample.
3. Two independent datasets over at least three decades of time are still
   needed before any preset can claim `time_calibrated`.
