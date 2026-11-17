# Graded barriers: bounded search for Casperson Fig. 2.4 and the trap-path claims

Searched 2026-11-11 (issue #445, PR review of the Fig. 2.4 criterion). Only
bibliographic records and abstracts were reached; no figure, table or page
of either thesis was read, and no value entered the tree.

## Sources identified

| Key | Reference | Status |
|---|---|---|
| Casperson2004 | J. D. Casperson, "Design and Characterization of Layered Tunnel Barriers for Nonvolatile Memory Applications," PhD thesis, Caltech, 2004 (thesis.library.caltech.edu/2079) | Ch. 2 (Fig. 2.4 and text, pp. 31-32) and Ch. 3 pp. 56-58 read for #450 [read]; rest of thesis not read |
| Verma2010 | S. Verma, "Tunnel barrier engineering for flash memory technology," PhD thesis, Stanford, 2010 (purl.stanford.edu/ds551wt1033) | [abstract] only; full text not read |

## Queries and attempts

1. Web search: Casperson thesis 2004, layered/crested tunnel barrier. Found the
   Caltech record and a PDF link (`.../2079/2/Julie_Casperson_Thesis.pdf`). The
   abstract describes effective-mass tunnelling-probability simulation of
   layered HfO2/Al2O3 barriers and barrier lowering with bias.
2. Fetch of that Caltech PDF and of the Caltech record page: connection
   refused (twice).
3. Fetch of the CORE mirror (core.ac.uk/download/144147014): HTTP 403.
4. Web search: Verma 2010 thesis, graded barrier and trap-assisted tunnelling.
   Found the Stanford record.
5. Fetch of the Stanford record: abstract only, no PDF link. It mentions traps
   in high-k tunnel stacks degrading retention and endurance, and fluorine
   passivation; it does not mention graded barriers or trap-assisted
   tunnelling by name.

## Outcome

Fig. 2.4 (Casperson, p. 89: stack parameters and the ratios of about 1e12,
1e15, 1e16, 1e17) and the trap-path pages (Casperson p. 89, Verma pp. 56-57)
could not be read. The comparison in `docs/reports/m4-graded-barriers.md`
therefore stays limited to ordering and to direction of effect. The abstracts
are consistent with that scope (layered barriers, barrier lowering with bias,
traps degrading retention) but do not confirm any figure value.

To close this properly, read Casperson Fig. 2.4 and its stack parameters from
a copy obtained through the Caltech repository when it is reachable, or by
interlibrary loan. Nothing further from web search is expected to change the
answer.

## Follow-up for #450 (2026-11-11)

Sources tried, one line each:

6. `thesis.library.caltech.edu/2079/` page: connection refused again.
7. `thesis.caltech.edu/2079/2/Julie_Casperson_Thesis.pdf` (alternate host name
   of the same repository, public worldwide access per the record): fetched,
   172 pages, text extractable. This is the source that worked.
8. `core.ac.uk/download/52927356.pdf`: HTTP 403.
9. Stanford record `purl.stanford.edu/ds551wt1033` (Verma 2010, CC BY-NC 3.0):
   no PDF link on the record page; Verma stays [abstract]. Not unblocked.

Read: Casperson Fig. 2.4 and its caption (stack offsets and thicknesses, p. 32)
and the sentence "approximately 10^11 times lower" for the square barrier at
4 V (p. 32). The ratios of about 1e12, 1e15, 1e16, 1e17 and the "p. 89" trap
pages recorded above are not in this thesis (its text is 172 PDF pages; the
trap-related discussion is Ch. 3, pp. 56-58, on HfO2 and Si3N4 transport, with
no graded-stack result). Those earlier figures came with the issue text and
could not be traced to a page here; treat them as unsourced.

Verma 2010 pp. 56-57 still needs the thesis text. It is added to the Wanted
list of #289 (unblocks the trap-path direction check of
`docs/reports/m4-graded-barriers.md`).
