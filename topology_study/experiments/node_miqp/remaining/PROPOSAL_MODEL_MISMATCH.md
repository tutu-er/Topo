# P3.2: does the paper need a test of phase imbalance or other model error?

**DECLINED by the user on 2026-12-24: "our method is designed for typical (LIN)DISTFLOW, rather than phase flow". Not run and not to be proposed again; kept as a record only.** The paper names the balanced
DistFlow model as its scope.

Written 2026-12-23 (UTC) as a proposal. Nothing here was scheduled or run.

## Answer

Yes, one: **homes on single phases**. It is the one mismatch already known to break the result, and the paper only names it as an
exclusion. A referee who knows low-voltage networks will ask about it first. No other mismatch needs its own experiment.

## What is known

The records of 2026-12-06 (EXPERIMENTS.md, E15) hold both cases, with the earlier version X240 at 8 + 0, seed 81, two load draws:

| Feeder | every load on three phases | each home on its own phase |
|---|---|---|
| F397 (68 meters): meters placed right, X240 | 59 and 49 | 17 and 19 |
| F397: SB | 38 and 38 | 12 and 11 |
| IEEE European feeder (55 meters): X240 | 27 and 18 | 15 and 16 |

- **The cause is physical, not the search.** A home's voltage sees another home's current in full only on the same phase; on another phase
  it sees about minus half of the neutral's part. The method then finds a tree for each phase and not the common lines.
- Scored against the trees of each phase, X240 kept 44 and 51 of 68 meters on F397, ahead of SB and the builders.
- All results in the paper use loads spread equally over the three phases. The paper says so ("balanced operation").

## Other mismatches

| Mismatch | Known size | Own experiment? |
|---|---|---|
| Linear instead of AC power flow | at most 3e-5 pu between meters, meter noise 5e-4 | no: the main cases' data come from an AC flow; the real feeders' come from a linear one, with this difference |
| Cable impedances of the cabinets | tested, x 0.5 and x 2 (robustness) | done |
| Voltage noise | tested, x 1.5 and x 2; more days in the queue | done / running |
| Unmetered load | in the queue (P4.2) | running |
| Topology change during the record | excluded by definition | no: a limitation, one sentence |
| Clock errors between meters, missing readings | not tested | no: a limitation, one sentence |

## Proposed experiment

- **Question**: how much phase imbalance can PROP stand before it loses its lead or its accuracy?
- **Part A, no new model.** PROP and SB at 8 + 0 on the seven real feeders with each home on the phase the data set gives it
  (`FeederCase.three_phase = False`, code of 2026-12-06). 14 cases, 28 runs. Truth: the network's lines, and beside it the trees of
  each phase. The balanced twin of each case is in the running test. About 20 to 40 job-h, 2 to 3 USD.
- **Part B, a small new model (needs review).** The same feeders with a share s of each home's load on its own phase and the rest
  spread equally, s = 10%, 25%, 50%. It shows where the accuracy starts to fall. Only the split of the load changes; the
  four-wire flow is the same. About 60 to 120 job-h, 4 to 8 USD. It needs a check of the new split against the two ends s = 0 and
  s = 100%.
- **Prediction**: Part A: PROP falls below 40% against the network's lines, stays ahead of SB, and keeps most of its accuracy against
  the trees of each phase. Part B: little loss at 10%, a clear loss at 25% or more.
- **What the paper would say**: the method needs the phase of each meter first (known methods exist), then it works phase by phase.
  Giving PROP the phases would be a change of the method and is not proposed.

## Decision needed

1. Part A alone (recommended first; it settles the claim), A and B, or only a sentence in the limitations.
2. Which truth is the main score: the network's lines (recommended) or the trees of each phase.
