# frenkel

A clean-room, MIT-licensed Rust engine for simulating dielectric breakdown.
Before writing code, read `CONTRIBUTING.md`, in particular the **clean-room
license tiers** (what may be ported, what may only be read about in papers,
and what may never enter the tree) and the **disclosure** section. Then read
`docs/roadmap.md`, and `docs/architecture.md` once it exists.

- Physics comes from published papers. Every model and constant cites its
  source in a doc comment.
- Every dataset gets a row in `docs/data-provenance.md`. Output computed by a
  closed or copyleft simulator is never reference data here.
- Determinism across thread counts is a tested invariant once the Monte Carlo
  core lands. Do not break it.
- **Write as if the repository were public.** It is private today and is
  planned to go public under MIT. Keep it free of anything that is not
  already published physics, and of any description of downstream
  applications, chips or products. Consumers link to frenkel from their own
  repositories; frenkel does not name them.
- **A block is designed once.** Before building a sub-block (a random-number
  stream, a field solver, a mesh), look for a sibling engine that already
  builds it and take it by a pinned reference. Designing the same thing a
  second time takes a written decision. It must not happen by accident.
- Roadmap work is filed as issues against `docs/roadmap.md` milestones. A
  research or modelling question with an unknown answer is ordinary work:
  research it and write it up. It is not a reason to wait for a person.
