# LONGS: F34, load x 3, scenarios 1 to 3: two more probing days

One selected illustrative feeder with a real network and scaled recorded load profiles (`PLAN_LONGS.md`; rules fixed before the runs). Written by `longs_read.py`. Every run is finished.

X+k: X ordinary days, then k probing days, without orders (NOORD) or with them (PROP). Every day ends with the DUAL search. Scenario 0 (study LONG) stands beside the three and is not part of the main answer.

## What it says (written by hand after the last run, 2026-12-31)

**By the rule fixed before the runs, the gain persists: after three days with orders PROP keeps 14.8, 9.8 and 4.9 points more customers than after the same days without (scenarios 1, 2, 3; mean +9.8).** All three are ahead, none is behind.

**What this gain is, and what it is not:**

- **It is a more complete line F, not one more exact line.** In all 28 trees every false line is a true line with some customers left out; none holds a wrong customer (column "which"). At 5+3 the trees with orders hold 10, 10 and 9 of F's 11 customers, those without 0, 7 and 5. MAST counts the customers that are placed right; the strict measures call such a line false.
- **The strict measures show no gain.** At 5+3 PROP finds 5, 4 and 4 true lines, NOORD 5, 4 and 5. Complete paths: 66, 46 and 46% against 66, 46 and 66%. F1: 0.77, 0.62 and 0.62 against 0.83, 0.62 and 0.77. In scenario 3 PROP had line D after two days and loses one of its 12 customers on the third. **F and G are found exactly in no run of these three scenarios.** Scenario 0, where D and F were both found, is not repeated.
- **It comes late.** After two days with orders the differences are 0.0, +4.9 and 0.0 (mean +1.6); by the same rule 5+2 alone would be mixed.
- **In scenario 1 part of it can be the search.** On NOORD's own readings PROP's tree scores 1.37 better than the tree that NOORD's search ended at, although all its searches were proved. With that tree both arms would be equal there. The mean is then +4.9 and the rule still says "persists" (calculated after the results). The orders do make that tree clearer: on PROP's readings it leads by 9.49 instead of 1.37.

**Support.** With orders the readings speak for F in every scenario (+7.6, +17.4 and +19.2 at 5+3; without orders -0.4, +1.8 and -3.5) and more strongly for D (+22 to +31 against -1 to +15). G stays without support in all runs (-7.3 to -3.2). So the orders work on the same two lines as in scenario 0, but less strongly.
In every run the found tree scores better than the true one (by 4.7 to 14.9), so where customers are missing, the readings themselves prefer a tree without them.

**Certificates.** The 12 new trees have 23 correct certified junction lines and no wrong one. None of them has a false junction line, so "0 wrong" is no error rate.
**Solver.** 10 of 898 tree searches of the 12 new days stopped at a time limit, all of them swap steps at about 240 s, with large gaps (156 to 299); at 5+3 one of 433 (scenario 2, NOORD), and there PROP's tree does not score better. All hourly order problems stopped at 20 s, as in every study.
**Cost, settled.** Three days: 3170, 3228 and 3304 CNY for 1449, 1486 and 1402 kWh.

**Limits.** One feeder with a real network and recorded load profiles scaled by 3; four scenarios that share the network, the load record, and in pairs cables and noise or microgrids; one run for each arm. No interval and no test. Not a field test. Nothing of the method, the settings or the rules was changed.

## Accuracy

MAST accuracy, % (customers misplaced of 61); PROP less NOORD in points.

| scenario | 5+0 | NOORD 5+1 | PROP 5+1 | difference | NOORD 5+2 | PROP 5+2 | difference | NOORD 5+3 | PROP 5+3 | difference |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 68.9 (19) | 68.9 (19) | 68.9 (19) | +0.0 | 68.9 (19) | 68.9 (19) | +0.0 | 68.9 (19) | 83.6 (10) | +14.8 |
| 2 | 77.0 (14) | 73.8 (16) | 77.0 (14) | +3.3 | 75.4 (15) | 80.3 (12) | +4.9 | 72.1 (17) | 82.0 (11) | +9.8 |
| 3 | 67.2 (20) | 73.8 (16) | 77.0 (14) | +3.3 | 78.7 (13) | 78.7 (13) | +0.0 | 75.4 (15) | 80.3 (12) | +4.9 |
| 0 (LONG) | 59.0 (25) | 59.0 (25) | 73.8 (16) | +14.8 | 63.9 (22) | 78.7 (13) | +14.8 | 63.9 (22) | 85.2 (9) | +21.3 |
| **mean of 1 to 3** | 71.0 | 72.1 | 74.3 | +2.2 | 74.3 | 76.0 | +1.6 | 72.1 | 82.0 | +9.8 |
| mean of 0 to 3 | 68.0 | 68.9 | 74.2 | +5.3 | 71.7 | 76.6 | +4.9 | 70.1 | 82.8 | +12.7 |

## The answers by the rules fixed before the runs

1. **Each scenario at 5+3:** 1: +14.8 points, ahead; 2: +9.8 points, ahead; 3: +4.9 points, ahead.
2. **Main answer, scenarios 1 to 3: the gain persists** (mean +9.8 points at 5+3).
3. With scenario 0, which was chosen because the orders helped there: mean of four +12.7 points; scenario 0 alone adds +5.3.
4. The same rule on the mean of 5+2 and 5+3: the gain persists (+5.7 points), the same answer.
5. Could the search explain it? **Marked:** scenario 1, NOORD 5+3 (PROP's tree scores 1.37 better). There the arm did not find its best known tree.

No interval and no test: four related scenarios of one feeder.

**Added after the results, no rule:** with the better scoring tree in the marked arm too, that scenario's difference is 0. The three differences are then +0.0, +9.8, +4.9, mean +4.9: the gain persists.

## Lines, support and certificates

Support: what the score of the true tree gets worse by without the line; it needs the truth and is no certificate. Certificates: junction lines of the found tree, with the full check of every false one. D, F and G hold no other line, so PROP never certifies them. The column "which" was added after the results: the true line that a false line comes from, with how many of its customers (and how many others) it holds.

| run | true lines found | false lines | which | complete paths, % | behind junctions, % | F1 | A (51) | B (40) | C (28) | D (12) | E (12) | F (11) | G (10) | certified: correct / wrong | score of the true tree less that of the found one | the other arm's tree on these readings | searches stopped / all, largest gap | other problems stopped / all | hours |
|---|---|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|---:|---|---:|
| 1: PROP 5+0 | ABCDE | 0 | - | 66 | 78 | 0.83 | +403.8 | +336.5 | +6958.4 | +11.3 | +208.4 | -3.6 | -7.0 | 2 / 0 | +10.59 | - | 0 / 69, 0.0 | questions 1 / 7, certificates 0 / 3, fits 0 / 8 | 0.9 |
| 1: NOORD 5+1 | ABCDE | 0 | - | 66 | 78 | 0.83 | +553.7 | +443.5 | +8863.2 | +15.6 | +248.9 | -0.3 | -7.1 | 2 / 0 | +7.41 | the same tree | 0 / 61, 0.0 | fits 0 / 8 | 1.7 |
| 1: PROP 5+1 | ABCDE | 0 | - | 66 | 78 | 0.83 | +650.3 | +512.1 | +9062.8 | +28.2 | +248.1 | -3.9 | -3.8 | 2 / 0 | +7.91 | the same tree | 0 / 51, 0.0 | fits 0 / 8 | 1.8 |
| 1: NOORD 5+2 | ABCDE | 0 | - | 66 | 78 | 0.83 | +603.1 | +500.1 | +9533.9 | +13.9 | +257.7 | +1.4 | -6.5 | 1 / 0 | +5.38 | the same tree | 0 / 60, 0.0 | fits 0 / 8 | 2.6 |
| 1: PROP 5+2 | ABCDE | 0 | - | 66 | 78 | 0.83 | +755.7 | +588.2 | +9783.4 | +30.8 | +256.9 | -1.3 | -3.2 | 2 / 0 | +4.65 | the same tree | 1 / 79, 299.2 | fits 0 / 10 | 2.8 |
| 1: NOORD 5+3 | ABCDE | 0 | - | 66 | 78 | 0.83 | +668.1 | +541.3 | +10276.9 | +14.6 | +269.5 | -0.4 | -6.7 | 2 / 0 | +7.28 | 1.37 better | 0 / 63, 0.0 | fits 0 / 8 | 2.1 |
| 1: PROP 5+3 | ABCDE | 1 | F 10 of 11 | 66 | 78 | 0.77 | +891.7 | +644.7 | +10615.8 | +30.8 | +269.2 | +7.6 | -3.5 | 2 / 0 | +5.54 | 9.49 worse | 0 / 81, 0.0 | fits 0 / 10 | 2.1 |
| 2: PROP 5+0 | ABCE | 2 | D 10 of 12, F 8 of 11 | 46 | 55 | 0.62 | +363.3 | +354.0 | +6725.3 | +2.9 | +209.2 | +1.9 | -6.7 | 2 / 0 | +13.00 | - | 0 / 45, 0.0 | questions 1 / 8, certificates 0 / 3, fits 0 / 6 | 1.0 |
| 2: NOORD 5+1 | ABCE | 2 | D 10 of 12, F 6 of 11 | 46 | 55 | 0.62 | +516.2 | +450.2 | +8612.0 | +2.2 | +228.6 | -0.4 | -6.9 | 2 / 0 | +14.00 | 1.64 worse | 0 / 74, 0.0 | certificates 0 / 3, fits 0 / 10 | 2.5 |
| 2: PROP 5+1 | ABCE | 2 | D 11 of 12, F 7 of 11 | 46 | 55 | 0.62 | +592.4 | +516.1 | +8667.5 | +17.3 | +232.0 | +2.0 | -7.1 | 2 / 0 | +12.94 | 4.46 worse | 0 / 79, 0.0 | fits 0 / 10 | 3.0 |
| 2: NOORD 5+2 | ABCE | 2 | F 9 of 11, D 8 of 12 | 46 | 55 | 0.62 | +556.1 | +507.5 | +9465.1 | +1.1 | +235.9 | +1.8 | -6.6 | 2 / 0 | +13.62 | 4.26 worse | 3 / 80, 284.4 | fits 0 / 10 | 2.7 |
| 2: PROP 5+2 | ABCE | 2 | F 10 of 11, D 10 of 12 | 46 | 55 | 0.62 | +697.6 | +597.2 | +9636.1 | +16.9 | +244.2 | +14.7 | -6.8 | 2 / 0 | +12.56 | 8.03 worse | 4 / 92, 204.4 | fits 0 / 12 | 3.1 |
| 2: NOORD 5+3 | ABCE | 2 | D 8 of 12, F 7 of 11 | 46 | 55 | 0.62 | +592.3 | +580.1 | +10132.5 | -1.0 | +246.0 | +1.8 | -6.9 | 2 / 0 | +11.73 | 3.95 worse | 1 / 69, 292.4 | certificates 1 / 3, fits 0 / 10 | 2.5 |
| 2: PROP 5+3 | ABCE | 2 | D 11 of 12, F 10 of 11 | 46 | 55 | 0.62 | +816.0 | +750.0 | +10649.6 | +22.0 | +262.4 | +17.4 | -6.9 | 2 / 0 | +11.36 | 21.11 worse | 0 / 66, 0.0 | fits 0 / 10 | 2.6 |
| 3: PROP 5+0 | ABCE | 1 | D 11 of 12 | 46 | 55 | 0.67 | +419.3 | +339.6 | +6849.0 | +12.1 | +210.6 | -4.7 | -6.9 | 2 / 0 | +12.42 | - | 0 / 42, 0.0 | questions 1 / 7, certificates 0 / 3, fits 0 / 6 | 0.9 |
| 3: NOORD 5+1 | ABCDE | 1 | F 4 of 11 | 66 | 78 | 0.77 | +577.2 | +442.4 | +8682.4 | +15.3 | +248.6 | -2.5 | -7.1 | 2 / 0 | +9.86 | 1.56 worse | 0 / 87, 0.0 | fits 0 / 10 | 2.0 |
| 3: PROP 5+1 | ABCDE | 1 | F 6 of 11 | 66 | 78 | 0.77 | +627.2 | +516.6 | +8780.0 | +19.6 | +245.8 | +1.8 | -7.1 | 2 / 0 | +11.93 | 7.20 worse | 0 / 71, 0.0 | certificates 0 / 3, fits 0 / 10 | 2.0 |
| 3: NOORD 5+2 | ABCDE | 1 | F 7 of 11 | 66 | 78 | 0.77 | +623.9 | +505.7 | +9582.6 | +13.5 | +259.0 | -1.3 | -7.1 | 2 / 0 | +8.55 | 3.20 worse | 0 / 68, 0.0 | certificates 0 / 3, fits 0 / 10 | 2.0 |
| 3: PROP 5+2 | ABCDE | 1 | F 7 of 11 | 66 | 78 | 0.77 | +760.7 | +609.1 | +9828.7 | +23.7 | +260.8 | +9.7 | -7.2 | 2 / 0 | +10.05 | 10.57 worse | 1 / 86, 295.5 | fits 0 / 10 | 2.7 |
| 3: NOORD 5+3 | ABCDE | 1 | F 5 of 11 | 66 | 78 | 0.77 | +672.3 | +552.1 | +10280.8 | +14.3 | +268.1 | -3.5 | -7.3 | 2 / 0 | +10.96 | 4.75 worse | 0 / 71, 0.0 | fits 1 / 10 | 1.9 |
| 3: PROP 5+3 | ABCE | 2 | D 11 of 12, F 9 of 11 | 46 | 55 | 0.62 | +863.9 | +675.1 | +10630.0 | +31.1 | +271.2 | +19.2 | -7.3 | 2 / 0 | +14.87 | 9.94 worse | 0 / 83, 0.0 | fits 0 / 10 | 2.1 |
| 0: PROP 5+0 | ABCE | 1 | F 6 of 11 | 46 | 55 | 0.67 | +363.0 | +363.6 | +7011.5 | +1.5 | +211.9 | +3.0 | -7.0 | 2 / 0 | +9.37 | - | 0 / 47, 0.0 | questions 1 / 8, certificates 1 / 3, fits 0 / 6 | 1.0 |
| 0: NOORD 5+1 | ABCE | 1 | F 6 of 11 | 46 | 55 | 0.67 | +488.1 | +435.5 | +8452.9 | +0.7 | +230.6 | +0.6 | -7.2 | 2 / 0 | +10.37 | 4.30 worse | 0 / 66, 0.0 | fits 0 / 8 | 2.6 |
| 0: PROP 5+1 | ABCE | 2 | F 9 of 11, D 7 of 12 | 46 | 55 | 0.62 | +567.8 | +499.8 | +8768.3 | +16.6 | +237.1 | +16.6 | -7.2 | 2 / 0 | +9.44 | 21.28 worse | 0 / 96, 0.0 | certificates 0 / 3, fits 0 / 12 | 3.0 |
| 0: NOORD 5+2 | ABCE | 1 | F 9 of 11 | 46 | 55 | 0.67 | +525.9 | +492.1 | +9282.5 | -0.2 | +238.0 | +2.5 | -7.3 | 2 / 0 | +9.89 | 1.93 worse | 0 / 78, 0.0 | fits 0 / 10 | 1.9 |
| 0: PROP 5+2 | ABCEF | 1 | D 8 of 12 | 64 | 76 | 0.77 | +661.3 | +568.4 | +9656.4 | +15.9 | +244.0 | +31.8 | -7.3 | 2 / 0 | +8.25 | 20.80 worse | 0 / 97, 0.0 | fits 0 / 12 | 2.0 |
| 0: NOORD 5+3 | ABCE | 1 | F 9 of 11 | 46 | 55 | 0.67 | +568.5 | +567.9 | +9998.8 | -2.1 | +253.0 | +4.4 | -7.4 | 2 / 0 | +10.57 | 3.17 worse | 0 / 59, 0.0 | fits 0 / 8 | 2.2 |
| 0: PROP 5+3 | ABCDEF | 0 | - | 84 | 100 | 0.92 | +772.4 | +720.7 | +10710.4 | +24.3 | +260.0 | +33.7 | -7.4 | 2 / 0 | +7.44 | 30.24 worse | 0 / 70, 0.0 | fits 0 / 10 | 2.5 |

## Money and energy

| probing day | orders | customers | CNY committed / settled | CNY settled, summed | kWh delivered | kWh, summed | hours at the cap (kW) | order problems by solver state |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| 1: 5+1 | 132 | 23 | 1068 / 1004 | 1004 | 498.9 | 498.9 | 0 (22.2) | time limit: 24 |
| 1: 5+2 | 137 | 20 | 1044 / 1015 | 2019 | 479.0 | 977.9 | 2 (21.3) | time limit: 24 |
| 1: 5+3 | 139 | 11 | 1195 / 1151 | 3170 | 471.5 | 1449.3 | 3 (21.0) | time limit: 24 |
| 2: 5+1 | 121 | 21 | 1044 / 1019 | 1019 | 505.8 | 505.8 | 0 (22.2) | time limit: 24 |
| 2: 5+2 | 124 | 22 | 1157 / 1099 | 2118 | 485.1 | 990.9 | 3 (21.3) | time limit: 24 |
| 2: 5+3 | 114 | 15 | 1120 / 1110 | 3228 | 495.0 | 1485.9 | 2 (21.0) | time limit: 24 |
| 3: 5+1 | 138 | 17 | 1083 / 1038 | 1038 | 447.4 | 447.4 | 0 (22.2) | time limit: 24 |
| 3: 5+2 | 144 | 11 | 1173 / 1145 | 2184 | 484.4 | 931.9 | 0 (21.3) | time limit: 24 |
| 3: 5+3 | 149 | 14 | 1156 / 1121 | 3304 | 470.0 | 1401.9 | 1 (21.0) | time limit: 24 |
| 0: 5+1 | 121 | 16 | 1207 / 1180 | 1180 | 513.4 | 513.4 | 0 (22.2) | time limit: 24 |
| 0: 5+2 | 120 | 13 | 1102 / 1066 | 2246 | 487.9 | 1001.3 | 1 (21.3) | time limit: 24 |
| 0: 5+3 | 106 | 14 | 1031 / 993 | 3239 | 478.2 | 1479.6 | 1 (21.0) | time limit: 24 |
