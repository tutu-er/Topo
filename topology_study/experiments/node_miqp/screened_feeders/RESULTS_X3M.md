# X3M: active probing on three real feeders at load x 3

**An exploratory study on selected development feeders** (`PLAN_X3M.md`), written by `x3m_read.py`. 12 of 12 pairs are finished. MAST accuracy, %; the days' results are the DUAL trees.

## What it says (written by hand after the last pair, 2026-12-27)

- **By the rule fixed before the runs the result is "promising"**: PROP less NOORD +5.4 points on average, above 0 on all three feeders, 6 cases better, 1 worse, 5 equal.
- **One case carries much of it.** F101_0 gives +38.5: PROP finds the line of 38 customers that the day without orders misses. Without this case the average is +2.2, which the same rule calls unclear. The median case is +1.3.
- **The orders add no right line in total.** NOORD and PROP have the same number of right lines on every feeder (13 of 20, 18 of 28, 12 of 24). The gain comes from which line is found (F101_0) and from fuller groups behind a cabinet (F34).
- **The three priority cases**, chosen because the orders helped them at the recorded load, gain only +1.9 on average. Which scenario gains most is not stable: scenario 2 at the recorded load, scenario 0 here, with the same microgrids and noise.
- **The sixth day itself gives more than its orders**: NOORD less PROP 5 + 0 is +7.1 points, almost all on F101.
- **F95 says little.** All its starts end at the same tree with 3 of 6 lines, and 14 to 30% of its node problems stop at a limit with large gaps, with and without orders.
- **Solver.** On F101 and F34 every node problem of PROP's ends was proved; NOORD had 2 of 47 stopped in F101_0 and 3 of 46 in F101_2, so part of those two differences may come from the search. Checked on 2026-12-28 for F101_0 (`case_study/README.md`): both stopped problems are in the second search, and the first, with every problem proved, ended at the same tree; the difference rests on a small lead in score instead.
- **Cost of a probing day**, settled: 539 / 1060 / 709 CNY on F101 / F34 / F95.
- Not studied here, as asked: why the orders helped or not.

## The three priority cases

Chosen because the orders helped them at the recorded load: a favourable selection.

| case | PROP 5+0 | NOORD 5+1 | PROP 5+1 | PROP less NOORD, points | right lines (of all) / false lines: 5+0; NOORD; PROP | missing after 5+0: recovered by NOORD / PROP | of the lines right after 5+0, lost by NOORD / PROP | CNY committed / settled | kWh delivered | certified right / wrong: NOORD; PROP |
|---|---:|---:|---:|---:|---|---|---|---|---:|---|
| F101_2 | 89.7 | 87.2 | 89.7 | +2.6 | 2 (5) / 3; 2 (5) / 3; 2 (5) / 3 | 0 / 0 of 3 | 0 / 0 | 608 / 588 | 250.6 | 1 / 0; 1 / 0 |
| F34_2 | 77.0 | 73.8 | 77.0 | +3.3 | 4 (7) / 2; 4 (7) / 2; 4 (7) / 2 | 0 / 0 of 3 | 0 / 0 | 1044 / 1019 | 505.8 | 3 / 0; 3 / 0 |
| F95_1 | 32.8 | 32.8 | 32.8 | +0.0 | 3 (6) / 0; 3 (6) / 0; 3 (6) / 0 | 0 / 0 of 3 | 0 / 0 | 659 / 629 | 322.2 | 0 / 0; 0 / 0 |

## All 12 cases

| case | PROP 5+0 | NOORD 5+1 | PROP 5+1 | PROP less NOORD, points | right lines (of all) / false lines: 5+0; NOORD; PROP | missing after 5+0: recovered by NOORD / PROP | of the lines right after 5+0, lost by NOORD / PROP | CNY committed / settled | kWh delivered | certified right / wrong: NOORD; PROP |
|---|---:|---:|---:|---:|---|---|---|---|---:|---|
| F101_0 | 51.3 | 51.3 | 89.7 | +38.5 | 2 (5) / 2; 3 (5) / 1; 3 (5) / 2 | 1 / 1 of 3 | 0 / 0 | 486 / 450 | 248.1 | 1 / 0; 1 / 0 |
| F101_1 | 48.7 | 92.3 | 92.3 | +0.0 | 1 (5) / 3; 4 (5) / 1; 4 (5) / 1 | 3 / 3 of 4 | 0 / 0 | 577 / 555 | 252.5 | 1 / 0; 1 / 0 |
| F101_2 | 89.7 | 87.2 | 89.7 | +2.6 | 2 (5) / 3; 2 (5) / 3; 2 (5) / 3 | 0 / 0 of 3 | 0 / 0 | 608 / 588 | 250.6 | 1 / 0; 1 / 0 |
| F101_3 | 51.3 | 97.4 | 94.9 | -2.6 | 3 (5) / 1; 4 (5) / 1; 4 (5) / 1 | 1 / 1 of 2 | 0 / 0 | 585 / 564 | 254.5 | 1 / 0; 1 / 0 |
| F34_0 | 59.0 | 59.0 | 73.8 | +14.8 | 4 (7) / 1; 4 (7) / 1; 4 (7) / 2 | 0 / 0 of 3 | 0 / 0 | 1207 / 1180 | 513.4 | 2 / 0; 3 / 0 |
| F34_1 | 68.9 | 68.9 | 68.9 | +0.0 | 5 (7) / 0; 5 (7) / 0; 5 (7) / 0 | 0 / 0 of 2 | 0 / 0 | 1068 / 1004 | 498.9 | 3 / 0; 3 / 0 |
| F34_2 | 77.0 | 73.8 | 77.0 | +3.3 | 4 (7) / 2; 4 (7) / 2; 4 (7) / 2 | 0 / 0 of 3 | 0 / 0 | 1044 / 1019 | 505.8 | 3 / 0; 3 / 0 |
| F34_3 | 67.2 | 73.8 | 77.0 | +3.3 | 4 (7) / 1; 5 (7) / 1; 5 (7) / 1 | 1 / 1 of 3 | 0 / 0 | 1083 / 1038 | 447.4 | 3 / 0; 3 / 0 |
| F95_0 | 32.8 | 32.8 | 32.8 | +0.0 | 3 (6) / 0; 3 (6) / 0; 3 (6) / 0 | 0 / 0 of 3 | 0 / 0 | 695 / 684 | 330.0 | 0 / 0; 0 / 0 |
| F95_1 | 32.8 | 32.8 | 32.8 | +0.0 | 3 (6) / 0; 3 (6) / 0; 3 (6) / 0 | 0 / 0 of 3 | 0 / 0 | 659 / 629 | 322.2 | 0 / 0; 0 / 0 |
| F95_2 | 32.8 | 32.8 | 32.8 | +0.0 | 3 (6) / 0; 3 (6) / 0; 3 (6) / 0 | 0 / 0 of 3 | 0 / 0 | 902 / 879 | 325.3 | 0 / 0; 0 / 0 |
| F95_3 | 32.8 | 27.9 | 32.8 | +4.9 | 3 (6) / 0; 3 (6) / 1; 3 (6) / 0 | 0 / 0 of 3 | 0 / 0 | 672 / 644 | 326.6 | 0 / 0; 0 / 0 |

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

| case | node problems stopped at a limit / all, largest gap: 5+0; NOORD end; PROP end | hours: 5+0; NOORD; PROP | tree kept by the DUAL end (customers kept: new trees, day's leader): NOORD; PROP | same start, world |
|---|---|---|---|---|
| F101_0 | 1 / 29, 33.2; 2 / 47, 35.7; 0 / 38, 0.0 | 1.3; 3.1; 2.4 | N (20, 20); N (35, 35) | yes |
| F101_1 | 1 / 24, 27.0; 0 / 38, 0.0; 0 / 39, 0.0 | 2.0; 1.9; 2.5 | N (36, 36); N (36, 36) | yes |
| F101_2 | 1 / 26, 29.6; 3 / 46, 29.0; 0 / 43, 0.0 | 1.2; 3.1; 3.9 | N (34, 34); N (35, 35) | yes |
| F101_3 | 1 / 27, 25.3; 0 / 35, 0.0; 0 / 41, 0.0 | 2.1; 2.2; 2.9 | N (38, 38); N (37, 37) | yes |
| F34_0 | 1 / 55, 7.6; 0 / 66, 0.0; 0 / 96, 0.0 | 1.0; 2.6; 3.0 | N (36, 36); N (45, 45) | yes |
| F34_1 | 1 / 76, 6.5; 0 / 61, 0.0; 0 / 51, 0.0 | 0.9; 1.7; 1.8 | N (42, 42); N (42, 42) | yes |
| F34_2 | 1 / 53, 11.5; 0 / 74, 0.0; 0 / 79, 0.0 | 1.0; 2.5; 3.0 | L (39, 45); L (41, 47) | yes |
| F34_3 | 1 / 49, 6.9; 0 / 87, 0.0; 0 / 71, 0.0 | 0.9; 2.0; 2.0 | N (45, 42); N (47, 47) | yes |
| F95_0 | 9 / 31, 2116.1; 11 / 44, 2234.0; 12 / 60, 1993.4 | 2.8; 4.8; 4.8 | N (20, 20); N (20, 20) | yes |
| F95_1 | 8 / 46, 580.9; 12 / 58, 535.8; 16 / 58, 510.6 | 2.7; 4.5; 4.6 | N (20, 20); N (20, 20) | yes |
| F95_2 | 9 / 39, 1594.4; 13 / 43, 1592.4; 7 / 37, 2328.1 | 3.2; 4.8; 4.6 | N (20, 20); N (20, 20) | yes |
| F95_3 | 9 / 44, 596.7; 10 / 69, 586.3; 11 / 72, 573.3 | 3.0; 4.5; 4.5 | L (20, 17); N (20, 20) | yes |
