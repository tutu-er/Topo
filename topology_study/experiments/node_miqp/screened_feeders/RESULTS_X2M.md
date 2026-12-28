# X2M: active probing on two real feeders at load x 2

**An exploratory study on selected development feeders** (`PLAN_X2M.md`), written by `x3m_read.py`. 8 of 8 pairs are finished. MAST accuracy, %; the days' results are the DUAL trees.

## What it says (written by hand after the last pair, 2026-12-27)

- **By the rule fixed before the runs, the gain also shows at load x 2**: PROP less NOORD +5.5 points on average, above 0 on both feeders (F101 +7.7, F34 +3.3), 5 cases better, 2 worse, 1 equal, and +3.8 without the best case (F101_2, +17.9).
- **Three of the eight cases carry it**: F101_2 +17.9, F34_0 +13.1, F101_0 +12.8. The other five lie between -2.6 and +2.6; the median is +2.1. F34's whole gain is F34_0: its other three average 0.0. Without the best case of each feeder the average is +2.1.
- **Right lines.** On F101 the orders double them (10 of 20 against 5 of 20) and there are fewer false ones (7 against 10). On F34 they hardly change (17 against 16 of 28; 4 false lines each).
- **The accuracy itself is much lower than at load x 3**: 58.5% against 82.9% with orders on the same two feeders, and 45.8% against 64.1% already after 5 + 0.
- **The sixth day itself gives more than its orders** here too: NOORD less PROP 5 + 0 is +7.2 points, most of it on F34 (+11.9; F101 +2.6).
- **Solver.** Five of the eight differences are marked, because an end has node problems stopped at a limit: F101_0 (PROP 1 of 41), F101_1 (1 of 44; 1 of 56), F101_3 (3 of 48; 1 of 39), F34_0 (2 of 63; 4 of 85), F34_2 (1 of 61; 4 of 72). Part of these may come from the search. F101_2 (+17.9), F34_1 (+1.6) and F34_3 (0.0) have every end problem proved.
- **Certificates**: 31 junction lines certified in the 24 trees, all correct; no tree has a false junction line. **Cost of a probing day**, settled: 364 / 731 CNY on F101 / F34.
- *Corrected 2026-12-28 after a code review:* as in `RESULTS_X3M.md`: certificates correct and wrong apart, 5 + 0 with the full check, question problems out of the tree searches of 5 + 0. No accuracy changed.
- *Corrected again 2026-12-28:* certificates are now counted for junction lines of the *found* tree only (`../certificates/certificates.py`): 42 -> 31 (seven on F34, four on F101).
- **What it does not show.** F101 and F34 were chosen after the load x 3 results, and the cases share customers, noise and microgrids with those at load x 3, so the two loads are not two independent tests.

## Beside load x 3, the same two feeders and scenarios

| | load x 2: F101 | F34 | mean | load x 3: F101 | F34 | mean |
|---|---:|---:|---:|---:|---:|---:|
| PROP 5+0 | 37.8 | 53.7 | 45.8 | 60.3 | 68.0 | 64.1 |
| NOORD 5+1 | 40.4 | 65.6 | 53.0 | 82.1 | 68.9 | 75.5 |
| PROP 5+1 | 48.1 | 68.9 | 58.5 | 91.7 | 74.2 | 82.9 |
| **PROP less NOORD, points** | +7.7 | +3.3 | **+5.5** | +9.6 | +5.3 | **+7.5** |
| without the best case of the eight | | | +3.8 | | | +2.7 |
| without the best case of each feeder | +4.3 | 0.0 | +2.1 | 0.0 | +2.2 | +1.1 |

PROP less NOORD by scenario, mean of the two feeders: load x 2 +13.0, -0.5, +8.2, +1.3 (scenarios 0 to 3); load x 3 +26.6, 0.0, +2.9, +0.4. Scenario 0 gains most at both loads; at the recorded load it was scenario 2.

## All 8 cases

| case | PROP 5+0 | NOORD 5+1 | PROP 5+1 | PROP less NOORD, points | right lines (of all) / false lines: 5+0; NOORD; PROP | missing after 5+0: recovered by NOORD / PROP | of the lines right after 5+0, lost by NOORD / PROP | CNY committed / settled | kWh delivered | certified junction lines, correct / wrong (full check): 5+0; NOORD; PROP |
|---|---:|---:|---:|---:|---|---|---|---|---:|---|
| F101_0 | 35.9 | 38.5 | 51.3 | +12.8 | 1 (5) / 2; 1 (5) / 2; 3 (5) / 1 | 0 / 2 of 4 | 0 / 0 | 347 / 308 | 159.2 | 0 / 0; 0 / 0; 1 / 0 |
| F101_1 | 43.6 | 46.2 | 43.6 | -2.6 | 1 (5) / 3; 1 (5) / 3; 2 (5) / 2 | 0 / 1 of 4 | 0 / 0 | 394 / 379 | 166.6 | 1 / 0; 1 / 0; 1 / 0 |
| F101_2 | 28.2 | 28.2 | 46.2 | +17.9 | 1 (5) / 3; 1 (5) / 3; 2 (5) / 3 | 0 / 1 of 4 | 0 / 0 | 393 / 383 | 166.8 | 0 / 0; 0 / 0; 1 / 0 |
| F101_3 | 43.6 | 48.7 | 51.3 | +2.6 | 1 (5) / 3; 2 (5) / 2; 3 (5) / 1 | 1 / 2 of 4 | 0 / 0 | 405 / 388 | 168.8 | 1 / 0; 1 / 0; 1 / 0 |
| F34_0 | 62.3 | 62.3 | 75.4 | +13.1 | 4 (7) / 1; 4 (7) / 1; 4 (7) / 2 | 0 / 0 of 3 | 0 / 0 | 716 / 700 | 344.9 | 2 / 0; 2 / 0; 2 / 0 |
| F34_1 | 50.8 | 67.2 | 68.9 | +1.6 | 4 (7) / 0; 4 (7) / 1; 5 (7) / 0 | 0 / 1 of 3 | 0 / 0 | 735 / 706 | 340.5 | 2 / 0; 2 / 0; 2 / 0 |
| F34_2 | 50.8 | 65.6 | 63.9 | -1.6 | 4 (7) / 0; 4 (7) / 1; 4 (7) / 1 | 0 / 0 of 3 | 0 / 0 | 755 / 744 | 343.4 | 1 / 0; 2 / 0; 2 / 0 |
| F34_3 | 50.8 | 67.2 | 67.2 | +0.0 | 4 (7) / 0; 4 (7) / 1; 4 (7) / 1 | 0 / 0 of 3 | 0 / 0 | 800 / 775 | 339.7 | 2 / 0; 2 / 0; 2 / 0 |

## Averages by feeder

| | F101 (4 cases) | F34 (4 cases) | mean of the feeders |
|---|---:|---:|---:|
| PROP 5+0 | 37.8 | 53.7 | 45.8 |
| NOORD 5+1 | 40.4 | 65.6 | 53.0 |
| PROP 5+1 | 48.1 | 68.9 | 58.5 |
| **PROP less NOORD, points** | +7.7 | +3.3 | **+5.5** |

Cases better / worse / equal with orders: 5 / 2 / 1.

**By the reading fixed before the runs: the gain also shows at load x 2 (without the best case, F101_2, the average is +3.8).**

## Solver and checks

| case | tree searches stopped at a limit / all, largest gap: 5+0; NOORD end; PROP end | questions stopped / all (5+0) | certificates stopped / all: 5+0; NOORD; PROP | hours: 5+0; NOORD; PROP | last search kept: N from new trees, L from the day's final Leader (customers kept by the two searches' results): NOORD; PROP | same start, world |
|---|---|---|---|---|---|---|
| F101_0 | 0 / 17, 0.0; 0 / 40, 0.0; 1 / 41, 40.9 | 0 / 4 | 0 / 1; 0 / 0; 0 / 0 | 0.9; 2.5; 3.2 | N (15, 15); N (20, 20) | yes |
| F101_1 | 0 / 24, 0.0; 1 / 44, 27.7; 1 / 56, 30.2 | 0 / 5 | 0 / 1; 0 / 1; 0 / 0 | 1.6; 2.6; 2.9 | L (11, 18); N (17, 17) | yes |
| F101_2 | 0 / 26, 0.0; 0 / 42, 0.0; 0 / 51, 0.0 | 0 / 5 | 0 / 1; 0 / 1; 0 / 1 | 0.1; 2.5; 2.2 | L (18, 11); L (18, 18) | yes |
| F101_3 | 0 / 22, 0.0; 3 / 48, 31.3; 1 / 39, 34.8 | 0 / 5 | 0 / 1; 0 / 1; 0 / 0 | 1.5; 3.1; 3.0 | L (13, 19); N (20, 20) | yes |
| F34_0 | 2 / 45, 75.9; 2 / 63, 80.2; 4 / 85, 79.6 | 1 / 8 | 1 / 3; 0 / 0; 0 / 3 | 2.3; 3.7; 3.9 | L (31, 38); L (37, 46) | yes |
| F34_1 | 1 / 63, 89.9; 0 / 79, 0.0; 0 / 64, 0.0 | 1 / 7 | 1 / 3; 0 / 0; 0 / 0 | 2.3; 2.5; 3.2 | N (41, 41); N (42, 42) | yes |
| F34_2 | 0 / 47, 0.0; 1 / 61, 78.9; 4 / 72, 77.4 | 2 / 7 | 2 / 3; 0 / 0; 0 / 0 | 2.3; 3.4; 4.0 | N (40, 31); N (39, 39) | yes |
| F34_3 | 1 / 63, 79.9; 0 / 90, 0.0; 0 / 84, 0.0 | 2 / 7 | 2 / 3; 0 / 0; 0 / 0 | 2.4; 2.9; 2.6 | N (41, 41); N (41, 41) | yes |
