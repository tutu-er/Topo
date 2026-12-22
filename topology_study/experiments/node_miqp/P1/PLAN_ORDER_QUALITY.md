# Order quality check: plan for review (2026-12-22)

How far are PROP's hourly orders from the best orders they could have been? The user, 2026-12-22: "Order quality check"
(first on the ranked list of `paper/MISSING_EXPERIMENTS.md`). **Plan only: no code written, nothing run.** It re-solves
stored order problems. It changes no rule of PROP, makes no new probing day, uses no truth, and leaves seeds 93-94 alone.

## 1. What we know from the stored rows (PROP's 96 days)

| | A: homes | M: microgrids |
|---|---|---|
| order MIQPs | 1138 | 1126 |
| stopped at 20 s | 479, on 40 of 48 days | 824, on 47 of 48 days |
| gap of the stopped ones, (bound - value) / bound: quartiles | 7%, 27%, 65% | 32%, 72%, 89% |
| committed spend placed in stopped hours | 59% | 82% |
| stopped hours where the MIQP beat its starting order | 426 of 479 | 281 of 824 |
| value of a stopped hour's order, median | 243 CNY = 0.06 score units | 753 CNY = 0.17 score units |

- The gap mixes two things: a poor order, or a loose upper bound. Only the first one matters for PROP.
- The starting order is exact over the six most promising customers. In M it is rarely improved, and orders there have
  3 customers in the median. In A the 20 s add about 10% to it, so more time may add more. **A is the open risk.**
- An older check (`diagnostics/order_k_check_s81.jsonl`, 15 hours, X240-era settings, true tree as leader) gained at most
  0.6% from 120 s. Its hours were worth 18,000 to 215,000 CNY, against hundreds here, so it does not settle the question.

## 2. What is measured

For a sampled hour: V = value of PROP's logged order; B = the best value any solve finds; U = the smallest valid bound.

- **Found loss** 1 - V/B: what a better search would have gained. This is the main measure.
- **Proved loss** 1 - V/U: what PROP can have lost at most.
- Beside them: the loss in score units (against m = 4.6); how the better order differs in customers, direction, kWh and
  CNY; solver status.

The value is the model's own objective (paper eq. 17), so this tests the solver, not whether the objective is right.

## 3. Rebuilding an hour

The rows hold each hour's order, gaps, weights, feedback, value and bound, but not the competing trees. So each day is
replayed with the **logged orders imposed** (no order solve, no day end), and the problem of each sampled hour is saved.
Code: `fbe496d`, the version of the reference method.

An hour is used only if all of this holds, otherwise it is reported and left out, never repaired:

1. the same leader and open questions, by name, and the same gaps, feedback and weights to the logged digits;
2. the logged order is on the rebuilt menu and within every limit;
3. its recomputed value equals the logged J within 0.01 CNY.

Two known risks: the questions come from node MIQPs with a 60 s limit, and the A days were made at `a6f837c` and 8 M days
at `90e65e0`. The gate decides whether they matter.

## 4. Sample

Drawn at random with a fixed seed (20261222) before anything is solved:

| | A stopped | M stopped | proved (control) | hours |
|---|---|---|---|---|
| seed 81 | 24 of 82 | 32 of 140 | 8 | 64 |
| seeds 82-86 | 72 of 397 | 96 of 684 | 16 | 184 |
| total | 96 | 128 | 24 | **248** |

Estimates are weighted back to all 1303 stopped hours. With 96 hours, a share near 10% is known to about 6 points, a
little less well because hours of one day are related. Intervals are bootstrapped over the 24 (seed, n) groups, as in the
paper.

## 5. Solves per hour

1. **Long run:** PROP's own order MIQP, started from the logged order, 600 s instead of 20 s, 1% gap.
2. **Second formulation, for the bound:** each separation q_R is a sum of squares of a few linear functions of the
   order. Each square is bounded from above by chords on small intervals, chosen by binaries, which gives a linear MIP
   with a bound that tightens with the intervals. For delta_R < 1/2, where the value can fall with q, the
   nondecreasing envelope is used, so the bound stays valid. 300 s, started from the better order so far. Its orders
   are scored with the true objective and count for B.

The second formulation is a measuring tool only. Before use it must agree with full enumeration on small menus (bound
never below the true optimum, same best order).

## 6. Rules fixed before any row

Per set, A and M apart; never pooled into one verdict.

| Reading | Condition | What the paper may say |
|---|---|---|
| **near-best** | pooled found loss <= 2%, its upper limit <= 5%, and at most 10% of hours lose more than 5% | 45 times the solver time rarely finds a better order |
| **material** | pooled found loss > 5%, or more than 25% of hours lose more than 5% | the 20 s limit costs value; its effect on the trees is open |
| in between | otherwise | the numbers as they are |

- If the median proved loss is at most 10%, the paper may also say that at least half of the sampled orders are proved within
  10%. Otherwise it says that no order better than B is known, not that none exists.
- Controls: a proved hour must not improve by more than its 1% gap. One that does stops the analysis.
- More than 10% of the hours failing the rebuild gate on seed 81: stop and report, no further hours.

## 7. Run and cost

| Step | Where | Job-hours, at most |
|---|---|---|
| 0. Script, tests, one A and one M day rebuilt to their first hours | PC, one process | small |
| 1. Seed 81: 16 days rebuilt, 64 hours solved | server | 9 + 16 |
| 2. Seeds 82-86: 80 days rebuilt, 184 hours solved | server | 47 + 46 |
| Total | | **about 118; 2 to 3 server hours at 56 jobs** |

The first estimate (35 job-hours) left out the rebuild. The rebuild figures are upper limits: they are PROP's day times
without the order solves but still with the day's end, which the replay skips. Solves that prove 1% early save more.
Step 2 follows step 1 without a pause if the gate and the controls pass, so the server stays busy; it stops itself when
the queue is empty.

## 8. Only if a set reads "material" (separate approval)

Then the question is whether better orders give better trees: PROP's days of that set with a 120 s limit, **and** a repeat
at 20 s, because repeated days already differ by solver timing (phase S8: identical on 26 of 52 days). About 140
job-hours for M or 120 for A, both arms with day ends. A longer limit in PROP itself would be a change of method and is the
user's decision.
