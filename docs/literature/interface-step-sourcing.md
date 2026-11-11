# Literature note: a measured barrier asymmetry by direction of injection (#471)

Status: search for issue #471, 2026-11-11. Citation marks follow
`CONTRIBUTING.md`. The aim was a **read** measurement of an internal-interface
step, or of a barrier that depends on the direction of injection, in a
**layered** dielectric, usable without reading it off the slopes being
explained.

| Source | Mark | What it offers | Verdict |
|---|---|---|---|
| J. C. Brewer et al., Appl. Phys. Lett. 85, 4133 (2004) | [read] (full text, `docs/literature/image-force-barrier.md`) | Bias-dependent internal photoemission; Fig. 3 is one 15 nm SiO2 film on n-Si. The Caltech record title and abstract (seen again in this search) name single-layer Au/HfO2/Si and Au/Al2O3/Si structures | **Does not match the claim in #439.** Single films, no two-layer film and no direction-of-injection pair in the text read. The "about 1 eV with direction of injection in two-layer films" line has no support in this paper |
| Search hits on internal photoemission of Al2O3 and HfO2 on Si and on III-V substrates (single layers; interlayer on GaAs lowers the electron barrier by about 1 eV as reported in the abstract) | [abstract] | A barrier shift from an interfacial layer, as a single-film result | Not a layered-stack, direction-of-injection measurement; no equation or number taken |

**Verdict: no usable read source found.** Nothing found is a layered
dielectric with the barrier measured from both electrodes. The
interface-layer shifts seen are single-film abstracts, which cannot be used
under `CONTRIBUTING.md` until read. Brewer 2004 was checked first and holds
what the repo note says: a single SiO2 film. The search was one pass over
public search results, not exhaustive; a stack measured by internal
photoemission from both electrodes would be the right kind of source, and
Casperson's own text on the interfacial oxide under HfO2 (thesis p. 91, already
read) gives a qualitative reason but no energy.
