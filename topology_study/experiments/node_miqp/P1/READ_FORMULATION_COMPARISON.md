# Two formulations of the order problem at 20 s: result (2026-12-22)

PROP's product form against the square form of the order quality check, on the same 2259 stored order problems (96 days,
seeds 81-86), with the same start, 20 s, 1% gap, one thread, on the same server. Every order is scored with the original
objective. Registration and all changes: `PLAN_FORMULATION_COMPARISON.md`. Offline development evidence; PROP is unchanged.

**Result**

| Run | A: homes (1133) | M: microgrids (1126) |
|---|---|---|
| as registered | **mixed** | **square better** |
| corrected square form (section 9 of the plan) | **mixed** | **square better** |

**Recommendation by the registered rule: keep PROP's formulation.** It asks for "square better" in both sets. In A the
corrected square form meets every condition but one: the interval of the total gain contains 0.

## Why there are two runs

The square form's code did not hand the order of one round to the next, as PROP's does, and could return a worse order
than it had already found. This was seen in seed 81's rows and recorded before seeds 82-86 were read. The registered run
was finished unchanged; then the square form was solved again with the fault corrected. "First" and "final" below.

## Results over all problems

| | A: product | A: square, first | A: square, final | M: product | M: square, first | M: square, final |
|---|---|---|---|---|---|---|
| pooled loss against the best known | 0.92% | 1.49% | 0.76% | 0.53% | 0.46% | 0.40% |
| 95% interval | 0.52 to 1.48 | 0.71 to 2.39 | 0.28 to 1.32 | 0.28 to 0.89 | 0.22 to 0.79 | 0.18 to 0.71 |
| pooled loss against the least upper bound | 1.12% | 1.68% | 0.96% | 1.69% | 1.62% | 1.56% |
| mean loss, every problem equal | 1.17% | 1.42% | 0.70% | 2.19% | 1.49% | 1.05% |
| problems losing more than 5% | 5.5% | 7.1% | 3.4% | 12.0% | 8.0% | 6.7% |
| best known order returned | 65% | 64% | 70% | 49% | 58% | 63% |
| own gap: median | 0.9% | 0.9% | 0.9% | 36% | 1.0% | 0.9% |
| own gap: 90th percentile | 41% | 11% | 6.7% | 94% | 26% | 25% |
| upper bounds, sum over the best known's sum | 1.34 | 1.03 | 1.03 | 2.83 | 1.10 | 1.10 |
| proved within 1% | 66% | 68% | 73% | 30% | 64% | 69% |
| stopped by the time limit | 45% | 32% | 30% | 75% | 43% | 41% |
| time: median; mean | 15.9; 12.4 s | 7.2; 9.6 s | 6.6; 9.3 s | 20.1; 17.0 s | 13.6; 11.9 s | 12.4; 11.6 s |
| wrong upper bounds | 0 | 0 | 0 | 0 | 0 | 0 |
| better / worse order than the product form | | 250 / 259 | 293 / 177 | | 304 / 114 | 365 / 85 |
| by more than 1% | | 88 / 125 | 109 / 53 | | 161 / 41 | 197 / 23 |
| by more than 5% | | 38 / 59 | 47 / 23 | | 58 / 16 | 69 / 11 |

## The registered conditions for "square better"

| | A, first | A, final | M, first | M, final |
|---|---|---|---|---|
| total gain in value, interval above 0 | no: -0.56% (-1.32 to -0.04) | **no: 0.17% (-0.16 to 0.45)** | yes: 0.07% (0.01 to 0.15) | yes: 0.13% (0.08 to 0.22) |
| not more problems losing over 5% | no | yes | yes | yes |
| better by 1% more often than worse | no | yes | yes | yes |
| groups better / worse, sign test | no: 5 / 12, p = 0.14 | yes: 12 / 1, p = 0.003 | yes: 19 / 2, p < 0.001 | yes: 22 / 0, p < 0.001 |
| fewer time limits, interval above 0 | yes: 13 points | yes: 15 points | yes: 32 points | yes: 35 points |

## Parts

- **Seeds 82-86 alone** (the fault was found on seed 81): the final square form reads as over all problems. A mixed, gain
  0.24% (-0.04 to 0.47), 97 better and 43 worse by 1%; M square better, 0.15% (0.08 to 0.25), 170 and 18. Seed 81 alone:
  mixed in both sets, with too few groups for the sign test.
- **Repeats of the 248 drawn hours with other solver seeds:** the final form is mixed in A and better in M with all three.
- **Hours PROP's MIQP had stopped:** the final form still stops in 60% (A) and 55% (M) of them.
- **Hours it had proved:** both lose almost nothing (at most 0.13% in total). In A the final square form proves fewer of them
  within 1% (89% against 97%). PROP's own form is good at these problems.
- **Time course:** after 1 s the total loss is 7.9% (product) and 4.0% (square) in A. In M PROP's form gains little on its
  start in 20 s: 0.71% after 1 s, 0.53% at the end.

## Reliability of the square form

Gurobi can call a wrong order optimal, or give a bound that is too low, with the square form. The formulation is valid
(proof in the paper's appendix); the solver's branching on the squares is at fault.

| | product form | square form, rescaled |
|---|---|---|
| preflight, 2560 small menus of real size, optimum known | 0 failures | 3 |
| preflight, 1280 menus with responses scaled up | 0 | 3 |
| comparison, 2751 solves each run | 0 wrong bounds | 0 in either run |
| recheck of the order quality check's bounds, 2259 solves | | 1 |

In one further test (1780 menus scaled up) the product form had one wrong bound as well. On the large problems a wrong
bound is seen only when a better order is known, so these counts are lower limits.

## Checks

| Check | Result |
|---|---|
| Limits: random orders on 16 days, both models against the original limits | no disagreement |
| Seed 81's gate, both runs | passed: no error, no wrong bound |
| Longest solve (registered limit 40 s) | **failed once:** the product form took 81 s in M1_0 of seed 84, hour 0. PROP's own day shows 89 s for it. Gurobi reads its limit late. Over 25 s: 9 problems with the product form, none with the square form |
| Product form against PROP's log | the same order value in 2110 of 2259 problems; over the stopped hours 1.0002 of the logged value. It timed out in 68 problems that PROP's day had proved, so the busy server was somewhat slower |
| Two starts stopped by their own preflight | before any problem of the comparison was solved; plan, sections 7 and 8 |
| Second run | the square form alone, so the two forms did not alternate there |

## What it does not say

Whether better orders give better trees. The gain is in PROP's own objective and small in total: 0.13% of the value in M.
PROP's trees on microgrid days already reach 99.6% MAST accuracy, so a closed-loop test could show little.

Server: preflights and tests about half an hour, runs 09:24 to 10:32 UTC. Rows are local (md5: comparison `a61f9fd4`, recheck
`31d9f94a`, corrected run `4a1270db`). Readout: `paper/scripts/order_solver.py`, which calls `order_formulations.py read`.
