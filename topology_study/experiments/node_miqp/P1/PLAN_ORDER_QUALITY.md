# Order quality check: plan (2026-12-22)

**Done on 2026-12-22: the result is in `READ_ORDER_QUALITY.md` ("in between" for A and M).**

**Approved by the user on 2026-12-22 ("Start it").** Section 9 lists what the code fixed or changed before any hour was
solved.

How far are PROP's hourly orders from the best orders they could have been? The user, 2026-12-22: "Order quality check"
(first on the ranked list of `paper/MISSING_EXPERIMENTS.md`). It re-solves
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

## 9. Fixed before the run

Written on 2026-12-22 after the tests on the PC and before the server run. The tests had solved 16 hours of two seed-81
days (M1_1 and A1_1); these hours are solved again in the run.

Code: `diagnostics/order_quality.py` (sample, rebuild, solves, run, readout), `P1/order_quality.sh` (server preflight);
the drawn hours: `P1/order_quality_sample.json`.

**What the tests showed**
- Rebuild: A1_1 passes in all 24 hours. M1_1 passes in 20 of 24 on the PC. In its first hours some line parameters are not
  fixed by the data, and the PC's libraries pick another of the equally good fits than the server's did. The gate is
  therefore judged on the server, with the libraries of the original runs.
- Both solvers agree with full enumeration on 276 reduced menus, 211 of them with a delta_R below 1/2.
- The second formulation proves most full hours within seconds, among them hours that PROP's MIQP left at gaps of 50-90%.

**Changes to sections 4, 5 and 7**
1. **The second formulation goes first**, up to 300 s. PROP's own MIQP runs for 600 s only where that leaves a gap above 1%.
2. **All 2264 order problems of the 96 days are solved, not only the 248 drawn ones.** With change 1 this costs less than
   the approved 118 job-hours. The rules of section 6 are applied to the drawn hours, as approved; the same measures on
   all hours are reported beside them.
3. **The second formulation branches on the squares themselves.** Section 5 planned chords on fixed intervals. The code
   gives each square its own variable and lets the solver split its interval where needed: the same chord bound, refined
   without a fixed grid.
4. **No nondecreasing envelope for delta_R < 1/2.** It can lie far above the evidence where that dips. The code holds q at
   its value from both sides and uses PROP's piecewise-linear bound there: tighter and still valid.
5. **Every order the solvers pass through is scored** with the true objective, so B is the best order seen.
6. **Controls:** in no hour that PROP proved may the best order exceed the logged bound by more than 0.5%.
7. **Order of the work.** The days of seeds 82-86 are rebuilt beside seed 81's so that the server is not idle, but none of
   their order problems is solved before seed 81's gate (at most 10% of its 64 drawn hours fail) and controls pass.
8. A logged order may pass a limit by the solver's own tolerance (2e-6 pu); it then still counts as within the limits.
9. An hour that fails the gate is dropped; its stratum's weight is spread over the hours that are left.
10. **Rivals that a time limit changed.** In 29 of the 96 days a node MIQP that builds a question ("new at ...", or a cabinet
    line's "other") stopped at its 60 s limit, so a replay can get another rival under the same name (N0_1 of seed 81 did
    on the PC, and failed the gate). The logs hold every question's gap in every hour. The rival is then put back: among
    the trees that the same MIQP passes through in twice its time, the only one with exactly the logged gap. All gates of
    section 3 still apply afterwards, in this and every later hour, and each such case is logged. This corrects the
    replayed question before the gate; no hour that fails the gate is used.
11. **Reported beside the pooled loss: the mean loss with every hour equal.** The pooled loss weighs hours by their value,
   and 5% of the stopped hours hold 42% (A) and 62% (M) of it.
