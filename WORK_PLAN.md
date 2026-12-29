# Work Plan

Backlog snapshot from current GitHub label state, maintained by the Guide role.
Direction lives in the hand-written roadmap: [`docs/roadmap.md`](docs/roadmap.md).

The body below is a snapshot of GitHub label state as of the last merged docs-maintenance PR — it may lag live labels until the next one merges. Date the snapshot with `git log -1 -- WORK_PLAN.md`.

<!-- Maintained automatically by the Guide triage agent. Manual edits are fine but may be overwritten. -->

<!-- guide:plan-body:start -->
_Generated: 2026-12-29T13:51:47Z (snapshot; compare against live labels)_
## Operator Attention: Merge-Risk-Hold Pileup

Judge-approved PRs under a hold (`loom:blocked` or `loom:operator`) — a human merge decision, or the prerequisite shown, is missing.

_None._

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

- **#887**: M9: expose the two-state recovery model in the command-line input
- **#889**: M5: let the [circuit] section select the coupled spot law
- **#890**: M11: expose the maximum voltage scale of a use profile in [projection]

## PRs Awaiting Review

PRs waiting on Judge (`loom:review-requested`).

- **#892**: M11: expose the maximum voltage scale of a use profile in [projection]
- **#893**: M9: expose the two-state recovery model in the command-line input
- **#895**: Expose the coupled spot law in circuit inputs

## Approved (Awaiting Merge)

PRs that passed review (`loom:pr`); unmarked PRs are queued for Champion auto-merge, PRs marked `*(held …)*` are not (the hold decides), and PRs marked `*(draft: not queued)*` are drafts the Champion queue skips.

_None._

## Proposed

Issues carrying `loom:curated`.

- **#343**: M2/M11: calibrated time to breakdown for ultra-thin SiO2, from low-voltage wear-out to sub-millisecond intended breakdown *(curated)* *(held)*
- **#360**: M4: pre-breakdown leakage in absolute magnitude at low bias, and resistance at a read bias for intact, stressed and broken films *(curated)* *(held)*
- **#887**: M9: expose the two-state recovery model in the command-line input *(curated)*
- **#889**: M5: let the [circuit] section select the coupled spot law *(curated)*
- **#890**: M11: expose the maximum voltage scale of a use profile in [projection] *(curated)*

## Proposed (Architect / Hermit)

- **#853**: Remove the concluded M4 direct-tunnelling window-cost example (#524) *(hermit)* *(held)*
- **#855**: Simplify WASM dielectric helper return values *(hermit)* *(held)*
- **#866**: Remove the redundant seed_hex input from the WASM Weibull lab request *(hermit)*
- **#876**: Remove the uncalled GapGeometryKind::area_keys method from the CLI input *(hermit)*
- **#881**: Reuse the library's time_calibrated rule in the CLI gap runner instead of a hand copy *(hermit)*
- **#885**: Share one Law-to-name helper between the CLI rating and projection runners *(hermit)*
- **#894**: Share the duplicated frenkel-cli integration test helpers through tests/common *(hermit)*

## Epics

_None._

## Backlog Balance

| Bucket | Count |
|------|-------|
| Operator merge-risk holds | 0 |
| Very important | 0 |
| Important | 2 |
| Ready (`loom:issue`, net of holds/building/open-linked-PRs) | 0 |
| In Progress (`loom:building`) | 3 |
| Held, no other bucket | 2 |
| PRs awaiting review | 3 |
| Approved PRs awaiting merge | 0 |
| Curated | 5 |
| Architect / Hermit proposals | 7 |
| Active epics | 0 |
<!-- guide:plan-body:end -->
