# Work Plan

Backlog snapshot from current GitHub label state, maintained by the Guide role.
Direction lives in the hand-written roadmap: [`docs/roadmap.md`](docs/roadmap.md).

The body below is a snapshot of GitHub label state as of the last merged docs-maintenance PR — it may lag live labels until the next one merges. Date the snapshot with `git log -1 -- WORK_PLAN.md`.

<!-- Maintained automatically by the Guide triage agent. Manual edits are fine but may be overwritten. -->

<!-- guide:plan-body:start -->
_Generated: 2026-12-24T12:00:39Z (snapshot; compare against live labels)_
## Operator Attention: Merge-Risk-Hold Pileup

Judge-approved PRs under a hold (`loom:blocked` or `loom:operator`) — a human merge decision, or the prerequisite shown, is missing.

- **#821**: build: move the geode-core pin past v0.9.0 and drop the Burn dependency stack *(held: champion critical-file hold)*

## Very Important

`loom:very-important` (one counts per workspace); every stage takes these first.

_None._

## Important

`loom:important`; taken before unlabelled work.

- **#343**: M2/M11: calibrated time to breakdown for ultra-thin SiO2, from low-voltage wear-out to sub-millisecond intended breakdown *(held)*
- **#360**: M4: pre-breakdown leakage in absolute magnitude at low bias, and resistance at a read bias for intact, stressed and broken films *(held)*

## Ready

Human-approved issues (`loom:issue`) ready for implementation — excluding held (`loom:blocked`/`loom:operator`/`loom:frozen`), `loom:building`, and issues with an open linked PR (native admission `OPEN_PR`; listed under Issues with Open PRs).

_None._

## Issues with Open PRs (Not Dispatchable)

`loom:issue` issues an open linked PR already holds — native admission would refuse them (`OPEN_PR`); listed with the PR and its stage, not counted above.

_None._

## In Progress

Issues currently being built (`loom:building`).

- **#816**: Move the geode-core pin past v0.9.0 and drop the Burn dependency stack

## PRs Awaiting Review

PRs waiting on Judge (`loom:review-requested`).

_None._

## Approved (Awaiting Merge)

PRs that passed review (`loom:pr`); unmarked PRs are queued for Champion auto-merge, PRs marked `*(held …)*` are not (the hold decides).

- **#821**: build: move the geode-core pin past v0.9.0 and drop the Burn dependency stack — closes #816 *(held: champion critical-file hold)*

## Proposed

Issues carrying `loom:curated`.

- **#343**: M2/M11: calibrated time to breakdown for ultra-thin SiO2, from low-voltage wear-out to sub-millisecond intended breakdown *(curated)* *(held)*
- **#360**: M4: pre-breakdown leakage in absolute magnitude at low bias, and resistance at a read bias for intact, stressed and broken films *(curated)* *(held)*
- **#816**: Move the geode-core pin past v0.9.0 and drop the Burn dependency stack *(curated)*

## Proposed (Architect / Hermit)

- **#818**: Share the duplicated circuit and growth fixtures of the compliance tests *(hermit)*
- **#820**: Remove the uncalled preview_waveform export from frenkel-wasm *(hermit)*

## Epics

_None._

## Backlog Balance

| Bucket | Count |
|------|-------|
| Operator merge-risk holds | 1 |
| Very important | 0 |
| Important | 2 |
| Ready (`loom:issue`, net of holds/building/open-linked-PRs) | 0 |
| In Progress (`loom:building`) | 1 |
| Held, no other bucket | 2 |
| PRs awaiting review | 0 |
| Approved PRs awaiting merge | 1 |
| Curated | 3 |
| Architect / Hermit proposals | 2 |
| Active epics | 0 |
<!-- guide:plan-body:end -->
