# X3M: active probing on three real feeders at load x 3

**An exploratory study on selected development feeders** (`PLAN_X3M.md`), written by `x3m_read.py`. 12 of 12 pairs are finished. MAST accuracy, %; the days' results are the DUAL trees.

## What it says (written by hand after the last pair, 2026-12-27)

- **By the rule fixed before the runs the result is "promising"**: PROP less NOORD +5.4 points on average, above 0 on all three feeders, 6 cases better, 1 worse, 5 equal.
- **One case carries much of it.** F101_0 gives +38.5: PROP finds the line of 38 customers that the day without orders misses. Without this case the average is +2.2, which the same rule calls unclear. The median case is +1.3.
- **The orders add no right line in total.** NOORD and PROP have the same number of right lines on every feeder (13 of 20, 18 of 28, 12 of 24). The gain comes from which line is found (F101_0) and from fuller groups behind a cabinet (F34).
- **The three priority cases**, chosen because the orders helped them at the recorded load, gain only +1.9 on average. Which scenario gains most is not stable: scenario 2 at the recorded load, scenario 0 here, with the same microgrids and noise.
- **The sixth day itself gives more than its orders**: NOORD less PROP 5 + 0 is +7.1 points, almost all on F101.
- **F95 says little.** All its starts end at the same tree with 3 of 6 lines, and many of its tree searches stop at a limit with large gaps: 10 to 19% at 5 + 0, 14 to 30% in the day ends, with and without orders.
- **Solver.** On F101 and F34 every node problem of PROP's ends was proved; NOORD had 2 of 47 stopped in F101_0 and 3 of 46 in F101_2, so part of those two differences may come from the search. For F101_0 the stored runs show (`case_study/README.md`): the reported tree does not rest on the two stopped problems, which are in the second search; the first search, with every problem proved, ended at the same tree. That a longer second search would have found a better-scoring tree is not excluded. The difference rests on a small lead in score: in the last searches the line of 38 customers was worth less than its price without orders, and more with orders. After each of the 24 hourly updates of both days the Leader was still the 5 + 0 tree, which lacks this line.
- **Cost of a probing day**, settled: 539 / 1060 / 709 CNY on F101 / F34 / F95.
- **Certificates**: 36 junction lines certified in the 36 trees, all correct. No tree has a false junction line (a false line that holds two or more lines of its tree), so none could be certified wrongly.
- *Corrected 2026-12-28 after a code review:* the tables count correct and wrong certificates apart and give the full check for 5 + 0 too; problems that prepare the day's questions are no longer counted among the tree searches of 5 + 0. No accuracy changed.
- *Corrected again 2026-12-28:* certificates are now counted for junction lines of the *found* tree only (`../certificates/certificates.py`). Before, ten true junction lines of the true tree were counted that pass the test but hold fewer than two lines of the found tree: 46 -> 36, all ten on F34.
- Not studied here, as asked: why the orders helped or not.

## The three priority cases

Chosen because the orders helped them at the recorded load: a favourable selection.

| case | PROP 5+0 | NOORD 5+1 | PROP 5+1 | PROP less NOORD, points | right lines (of all) / false lines: 5+0; NOORD; PROP | missing after 5+0: recovered by NOORD / PROP | of the lines right after 5+0, lost by NOORD / PROP | CNY committed / settled | kWh delivered | certified junction lines, correct / wrong (full check): 5+0; NOORD; PROP |
|---|---:|---:|---:|---:|---|---|---|---|---:|---|
| F101_2 | 89.7 | 87.2 | 89.7 | +2.6 | 2 (5) / 3; 2 (5) / 3; 2 (5) / 3 | 0 / 0 of 3 | 0 / 0 | 608 / 588 | 250.6 | 1 / 0; 1 / 0; 1 / 0 |
| F34_2 | 77.0 | 73.8 | 77.0 | +3.3 | 4 (7) / 2; 4 (7) / 2; 4 (7) / 2 | 0 / 0 of 3 | 0 / 0 | 1044 / 1019 | 505.8 | 2 / 0; 2 / 0; 2 / 0 |
| F95_1 | 32.8 | 32.8 | 32.8 | +0.0 | 3 (6) / 0; 3 (6) / 0; 3 (6) / 0 | 0 / 0 of 3 | 0 / 0 | 659 / 629 | 322.2 | 0 / 0; 0 / 0; 0 / 0 |

## All 12 cases

| case | PROP 5+0 | NOORD 5+1 | PROP 5+1 | PROP less NOORD, points | right lines (of all) / false lines: 5+0; NOORD; PROP | missing after 5+0: recovered by NOORD / PROP | of the lines right after 5+0, lost by NOORD / PROP | CNY committed / settled | kWh delivered | certified junction lines, correct / wrong (full check): 5+0; NOORD; PROP |
|---|---:|---:|---:|---:|---|---|---|---|---:|---|
| F101_0 | 51.3 | 51.3 | 89.7 | +38.5 | 2 (5) / 2; 3 (5) / 1; 3 (5) / 2 | 1 / 1 of 3 | 0 / 0 | 486 / 450 | 248.1 | 1 / 0; 1 / 0; 1 / 0 |
| F101_1 | 48.7 | 92.3 | 92.3 | +0.0 | 1 (5) / 3; 4 (5) / 1; 4 (5) / 1 | 3 / 3 of 4 | 0 / 0 | 577 / 555 | 252.5 | 1 / 0; 1 / 0; 1 / 0 |
| F101_2 | 89.7 | 87.2 | 89.7 | +2.6 | 2 (5) / 3; 2 (5) / 3; 2 (5) / 3 | 0 / 0 of 3 | 0 / 0 | 608 / 588 | 250.6 | 1 / 0; 1 / 0; 1 / 0 |
| F101_3 | 51.3 | 97.4 | 94.9 | -2.6 | 3 (5) / 1; 4 (5) / 1; 4 (5) / 1 | 1 / 1 of 2 | 0 / 0 | 585 / 564 | 254.5 | 1 / 0; 1 / 0; 1 / 0 |
| F34_0 | 59.0 | 59.0 | 73.8 | +14.8 | 4 (7) / 1; 4 (7) / 1; 4 (7) / 2 | 0 / 0 of 3 | 0 / 0 | 1207 / 1180 | 513.4 | 2 / 0; 2 / 0; 2 / 0 |
| F34_1 | 68.9 | 68.9 | 68.9 | +0.0 | 5 (7) / 0; 5 (7) / 0; 5 (7) / 0 | 0 / 0 of 2 | 0 / 0 | 1068 / 1004 | 498.9 | 2 / 0; 2 / 0; 2 / 0 |
| F34_2 | 77.0 | 73.8 | 77.0 | +3.3 | 4 (7) / 2; 4 (7) / 2; 4 (7) / 2 | 0 / 0 of 3 | 0 / 0 | 1044 / 1019 | 505.8 | 2 / 0; 2 / 0; 2 / 0 |
| F34_3 | 67.2 | 73.8 | 77.0 | +3.3 | 4 (7) / 1; 5 (7) / 1; 5 (7) / 1 | 1 / 1 of 3 | 0 / 0 | 1083 / 1038 | 447.4 | 2 / 0; 2 / 0; 2 / 0 |
| F95_0 | 32.8 | 32.8 | 32.8 | +0.0 | 3 (6) / 0; 3 (6) / 0; 3 (6) / 0 | 0 / 0 of 3 | 0 / 0 | 695 / 684 | 330.0 | 0 / 0; 0 / 0; 0 / 0 |
| F95_1 | 32.8 | 32.8 | 32.8 | +0.0 | 3 (6) / 0; 3 (6) / 0; 3 (6) / 0 | 0 / 0 of 3 | 0 / 0 | 659 / 629 | 322.2 | 0 / 0; 0 / 0; 0 / 0 |
| F95_2 | 32.8 | 32.8 | 32.8 | +0.0 | 3 (6) / 0; 3 (6) / 0; 3 (6) / 0 | 0 / 0 of 3 | 0 / 0 | 902 / 879 | 325.3 | 0 / 0; 0 / 0; 0 / 0 |
| F95_3 | 32.8 | 27.9 | 32.8 | +4.9 | 3 (6) / 0; 3 (6) / 1; 3 (6) / 0 | 0 / 0 of 3 | 0 / 0 | 672 / 644 | 326.6 | 0 / 0; 0 / 0; 0 / 0 |

## Averages by feeder

| | F101 (4 cases) | F34 (4 cases) | F95 (4 cases) | mean of the feeders |
|---|---:|---:|---:|---:|
| PROP 5+0 | 60.3 | 68.0 | 32.8 | 53.7 |
| NOORD 5+1 | 82.1 | 68.9 | 31.6 | 60.8 |
| PROP 5+1 | 91.7 | 74.2 | 32.8 | 66.2 |
| **PROP less NOORD, points** | +9.6 | +5.3 | +1.2 | **+5.4** |

Cases better / worse / equal with orders: 6 / 1 / 5.

**By the reading fixed before the runs: promising.**

## Solver and checks

| case | tree searches stopped at a limit / all, largest gap: 5+0; NOORD end; PROP end | questions stopped / all (5+0) | certificates stopped / all: 5+0; NOORD; PROP | hours: 5+0; NOORD; PROP | last search kept: N from new trees, L from the day's final Leader (customers kept by the two searches' results): NOORD; PROP | same start, world |
|---|---|---|---|---|---|---|
| F101_0 | 0 / 24, 0.0; 2 / 47, 35.7; 0 / 38, 0.0 | 1 / 5 | 0 / 1; 0 / 1; 0 / 0 | 1.3; 3.1; 2.4 | N (20, 20); N (35, 35) | yes |
| F101_1 | 0 / 20, 0.0; 0 / 38, 0.0; 0 / 39, 0.0 | 1 / 4 | 0 / 1; 0 / 0; 0 / 0 | 2.0; 1.9; 2.5 | N (36, 36); N (36, 36) | yes |
| F101_2 | 0 / 20, 0.0; 3 / 46, 29.0; 0 / 43, 0.0 | 1 / 6 | 0 / 2; 0 / 0; 0 / 0 | 1.2; 3.1; 3.9 | N (34, 34); N (35, 35) | yes |
| F101_3 | 0 / 23, 0.0; 0 / 35, 0.0; 0 / 41, 0.0 | 1 / 4 | 0 / 1; 0 / 0; 0 / 0 | 2.1; 2.2; 2.9 | N (38, 38); N (37, 37) | yes |
| F34_0 | 0 / 47, 0.0; 0 / 66, 0.0; 0 / 96, 0.0 | 1 / 8 | 1 / 3; 0 / 0; 0 / 3 | 1.0; 2.6; 3.0 | N (36, 36); N (45, 45) | yes |
| F34_1 | 0 / 69, 0.0; 0 / 61, 0.0; 0 / 51, 0.0 | 1 / 7 | 0 / 3; 0 / 0; 0 / 0 | 0.9; 1.7; 1.8 | N (42, 42); N (42, 42) | yes |
| F34_2 | 0 / 45, 0.0; 0 / 74, 0.0; 0 / 79, 0.0 | 1 / 8 | 0 / 3; 0 / 3; 0 / 0 | 1.0; 2.5; 3.0 | L (39, 45); L (41, 47) | yes |
| F34_3 | 0 / 42, 0.0; 0 / 87, 0.0; 0 / 71, 0.0 | 1 / 7 | 0 / 3; 0 / 0; 0 / 3 | 0.9; 2.0; 2.0 | N (45, 42); N (47, 47) | yes |
| F95_0 | 5 / 26, 2116.1; 11 / 44, 2234.0; 12 / 60, 1993.4 | 4 / 5 | 2 / 2; 0 / 0; 0 / 0 | 2.8; 4.8; 4.8 | N (20, 20); N (20, 20) | yes |
| F95_1 | 4 / 41, 342.9; 12 / 58, 535.8; 16 / 58, 510.6 | 4 / 5 | 2 / 2; 0 / 0; 0 / 0 | 2.7; 4.5; 4.6 | N (20, 20); N (20, 20) | yes |
| F95_2 | 6 / 34, 1594.4; 13 / 43, 1592.4; 7 / 37, 2328.1 | 3 / 5 | 2 / 2; 0 / 0; 0 / 0 | 3.2; 4.8; 4.6 | N (20, 20); N (20, 20) | yes |
| F95_3 | 6 / 39, 361.3; 10 / 69, 586.3; 11 / 72, 573.3 | 3 / 5 | 2 / 2; 0 / 0; 0 / 0 | 3.0; 4.5; 4.5 | L (20, 17); N (20, 20) | yes |
