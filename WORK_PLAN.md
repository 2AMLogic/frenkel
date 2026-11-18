# Work Plan

Backlog snapshot from current GitHub label state, maintained by the Guide role.
Direction lives in the hand-written roadmap: [`docs/roadmap.md`](docs/roadmap.md).

The body below is a snapshot of GitHub label state as of the last merged docs-maintenance PR — it may lag live labels until the next one merges. Date the snapshot with `git log -1 -- WORK_PLAN.md`.

<!-- Maintained automatically by the Guide triage agent. Manual edits are fine but may be overwritten. -->

<!-- guide:plan-body:start -->
## Operator Attention: Merge-Risk-Hold Pileup

Judge-approved PRs under a hold (`loom:blocked` or `loom:operator`) — only a human merge decision is missing.

- **#326**: ci: tag-driven release workflow with draft GitHub Release

## Very Important

`loom:very-important` (one counts per workspace); every stage takes these first.

_None._

## Important

`loom:important`; taken before unlabelled work.

- **#64**: M7: Monte Carlo statistics, determinism and validation of DBM growth *(held)*
- **#196**: M7: 1000-cell DBM run to discriminate D_inf 1.712 from 1.752 (follow-on from PR #195) *(held)*
- **#317**: M10 clause (a): cache-aware cell ordering to reach slope 1.00 ± 0.05, bit-identically *(held)*

## Ready

Human-approved issues (`loom:issue`) ready for implementation — excluding held (`loom:blocked`/`loom:operator`/`loom:frozen`), `loom:building`, and issues closed by an open `loom:pr` PR (listed under Approved).

_None._

## In Progress

Issues currently being built (`loom:building`).

_None._

## PRs Awaiting Review

PRs waiting on Judge (`loom:review-requested`).

_None._

## Approved (Awaiting Merge)

PRs that passed review and are queued for Champion auto-merge (`loom:pr`).

- **#326**: ci: tag-driven release workflow with draft GitHub Release — closes #318

## Proposed

Issues carrying `loom:curated`.

- **#64**: M7: Monte Carlo statistics, determinism and validation of DBM growth *(curated)* *(held)*
- **#190**: M7 statistics: CI runtime of dbm_stats tests, tighter vacuity guard, RunTooShort field *(curated)* *(held)*
- **#196**: M7: 1000-cell DBM run to discriminate D_inf 1.712 from 1.752 (follow-on from PR #195) *(curated)* *(held)*
- **#317**: M10 clause (a): cache-aware cell ordering to reach slope 1.00 ± 0.05, bit-identically *(curated)* *(held)*
- **#318**: M6: release workflow — tagged GitHub release with CLI binaries and Python wheels (no registry publishing) *(curated)*
- **#342**: M1/M10: low-percentile failure probabilities (to 1e-9) with a rare-event estimator and stated uncertainty *(curated)* *(held)*
- **#343**: M2/M11: calibrated time to breakdown for ultra-thin SiO2, from low-voltage wear-out to sub-millisecond intended breakdown *(curated)* *(held)*
- **#344**: M5: stress through a series resistance or current limit, and the post-breakdown resistance distribution in magnitude *(curated)* *(held)*
- **#360**: M4: pre-breakdown leakage in absolute magnitude at low bias, and resistance at a read bias for intact, stressed and broken films *(curated)* *(held)*
- **#372**: M2: square-root-of-E and impact-damage rate laws for inter-conductor dielectric breakdown *(curated)* *(held)*

## Proposed (Architect / Hermit)

- **#534**: Lumped spot transient in thermal.rs has no caller: wire it into the growth path or remove it *(hermit)* *(held)*
- **#555**: Remove stress::MCPHERSON2023: a dead duplicate of the live citation key recovery::MCPHERSON_2023 *(hermit)* *(held)*
- **#566**: Remove six uncalled, untested pub accessors from the frenkel library API *(hermit)* *(held)*

## Epics

_None._

## Backlog Balance

| Bucket | Count |
|------|-------|
| Operator merge-risk holds | 1 |
| Very important | 0 |
| Important | 3 |
| Ready (`loom:issue`, net of holds/building/merge-pending) | 0 |
| In Progress (`loom:building`) | 0 |
| PRs awaiting review | 0 |
| Approved PRs awaiting merge | 1 |
| Curated | 10 |
| Architect / Hermit proposals | 3 |
| Active epics | 0 |
<!-- guide:plan-body:end -->
