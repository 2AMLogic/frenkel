# frenkel

A clean-room Rust engine for simulating dielectric breakdown.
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
- **Write as if the repository were public.** It is proprietary today and
  is intended to be relicensed under MIT at public release. Keep it free of
  anything that is not already published physics, and of any description of
  downstream applications, chips or products. Consumers link to frenkel from
  their own repositories; frenkel does not name them.
- **A block is designed once.** Before building a sub-block (a random-number
  stream, a field solver, a mesh), look for a sibling engine that already
  builds it and take it by a pinned reference. Designing the same thing a
  second time takes a written decision. It must not happen by accident.
- Roadmap work is filed as issues against `docs/roadmap.md` milestones. A
  research or modelling question with an unknown answer is ordinary work:
  research it and write it up. It is not a reason to wait for a person.

<!-- BEGIN LOOM ORCHESTRATION -->
This repository uses [Loom](https://github.com/rjwalters/loom) for AI-powered development orchestration — see the Loom repository for the full guide (roles, labels, worktrees, configuration). When installed, Loom also writes a locally-substituted copy of that guide to `.loom/CLAUDE.md`.

Work is coordinated through `loom:` labels on issues and pull requests, and the same roles run either under `loom-daemon` or by hand in an attended session — daemon mode is optional. Create the labels once with `.loom/scripts/sync-labels.sh` (an install ships `.github/labels.yml` but does not create the labels on the forge). A pull request ready for review carries `loom:review-requested`; Judge reviews it and applies `loom:pr` (approved) or `loom:changes-requested`; Doctor fixes a `loom:changes-requested` pull request and returns it to `loom:review-requested`. Only a `loom:pr` pull request gets merged, and always via this repo's merge script (`.loom/scripts/merge-pr.sh`) — never a raw forge merge command such as `gh pr merge`. Full state machine: `.loom/docs/label-state-machine.md`.
<!-- END LOOM ORCHESTRATION -->

<!-- BEGIN REPO-SKILLS -->
This repository has [Repo Skills](https://github.com/rjwalters/repo) v0.26.1 installed —
general repository hygiene and environment commands invoked as `/repo:<command>`. Run
`/repo:help` for the command list, or see `.claude/skills/repo/SKILL.md` for the full
guide. Hygiene commands apply safe, reversible fixes by default and report each
change; run with `--ask` to review first, and `--prune` to allow irreversible
removals. Managed by `install.sh` — edit outside the markers only.
<!-- END REPO-SKILLS -->
