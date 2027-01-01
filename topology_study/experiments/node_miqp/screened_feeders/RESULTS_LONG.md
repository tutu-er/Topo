# LONG: more days of readings and more probing days on F101 and F34, scenario 0, load x 3

**Two selected illustrative cases** (`PLAN_LONG.md`): nothing here holds for feeders in general. Written by `long_read.py`. All 70 runs are finished (2026-12-28 11:50 UTC), none failed.

MAST accuracy, % (customers kept). X+0: X ordinary days. X+k: then k probing days, without orders (NOORD) or with them (PROP).

## What it says (written by hand after the last run, 2026-12-28)

![Accuracy against days](figures/long_days.png)

**The four rules fixed before the runs** (3 points or more is "ahead"):

| question | F101 | F34 |
|---|---|---|
| 1. ordinary days that do as well as five days and one with orders, at every longer length too | 7 (89.7% to reach) | 20 (73.8% to reach) |
| 2. four and five days with orders against one | +7.7 points, ahead | +17.2 points, ahead |
| 3. orders against the same days without orders: 5+2 to 5+5; 10+1 to 10+3 | +1.9; +1.7, no clear difference | +21.7; +7.7, ahead |
| 4. orders against PROP on as many ordinary days, the same lengths | +1.9; +1.7, no clear difference | +24.6; +11.5, ahead |

- **F101: more days do it, with or without orders.** The orders gave their large gain on the first probing day only (89.7 against 51.3%). One more ordinary day closes it (92.3% at 7 days). From 13 ordinary days the tree is exact; with orders after 10 ordinary days it is exact from the first probing day (11 days in all).
- **F34: the orders do what more days do not.** With orders PROP is ahead on 7 of the 8 probing days (+8 to +28 points) and equal on one (10+2). Five days with orders after five ordinary ones keep 59 of 61 customers (96.7%); 20 ordinary days keep 46 (75.4%).
- **On F34 the days with orders count more than the days in all.** 10 days of which 5 with orders: 96.7%; 13 days of which 3 with orders: 82.0%. One draw of noise and microgrids; not a rule.
- **What the orders change on F34:** the support of the lines of 12 and 11 customers (D and F). Without orders F stays below +5 at every length and is never found; D reaches +7.7 at 13 days and is found only at 20 (+23.7). With orders after five ordinary days they reach +40 and +48 at 5+5, and both are found from 5+3 on. After ten ordinary days the orders raise them too (+23 and +15 at 10+3), but neither is found. The line of 10 customers (G) stays unsupported in every run but 5+5 (+1.9) and is never found.
- **Data or search?** In none of the 54 trees does the true tree score better than the found one. So where lines are missing, the readings themselves prefer another tree, and a complete search for the best score would not end at the true tree. That does not mean every search was complete, as the next point shows.
- **The same readings twice.** NOORD X+k has the readings of X+k ordinary days. Both runs give the same tree in 14 of 16 pairs. In the other two, both on F34, the run on ordinary days ended at a tree that scores 3.1 and 2.5 worse and keeps 7 customers fewer (57.4 against 68.9%, 62.3 against 73.8%), although every one of its node problems was proved. So on F34
  a difference of about 11 points on a single day can come from the search. The gain after five ordinary days is about twice that and holds on every day; the gain after ten (+7.7) is smaller than that and is weak evidence. Rule 4 leans on these two runs, rule 3 does not.
- **Certificates.** The 48 new trees (without 5+0 and 5+1) have 88 correct certified junction lines. None has a false junction line, so none could be certified wrongly. "0 wrong" is therefore no error rate.
- **Solver.** 13 of 2550 tree searches stopped at a limit, all on F101: 12 without orders, 1 with (10+1). The five trees without orders are the same as those of the runs on ordinary days, where every search was proved; the tree of 10+1 with orders is the true one. So no line of the table of rules rests on a stopped search. The hourly order problems all stopped at 20 s, as in every study.
- **Cost, settled:** about 520 CNY a day on F101 and 1070 on F34. Five days: 2556 and 5372 CNY.
- **Baselines.** SB keeps at most 51.3% (F101) and 57.4% (F34) at any length; RNJ, RG and the other builders at most 51.3% and 41.0%.
- **The plan's expectations:** F101's line of 38 customers was found earlier than expected (from 7 days, not 16 to 20). F34's line D was found at 20 days but not at 16. F34's line F stayed out of reach without orders, as expected.

**Limits.** Two cases, chosen because the orders helped there on the first day; one draw of noise and one of microgrids each; the consumption is scaled by 3; no interval and no test. Seen before the last runs: every earlier day, as each finished. The rules, the runs and the settings were not changed.
Added after the last run, no rule: the column with the true tree's score, the comparison of the same readings and the figure.

## F101, 39 customers

| days in all | PROP, ordinary days only | NOORD 5+k | PROP 5+k | NOORD 10+k | PROP 10+k | SB | RNJ | RG | best builder (chosen with the truth) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 5 | 51.3 (20) | - | - | - | - | 28.2 (11) | 28.2 (11) | 12.8 (5) | 17.9 (7) |
| 6 | 51.3 (20) | 51.3 (20) | 89.7 (35) | - | - | 28.2 (11) | 33.3 (13) | 25.6 (10) | 17.9 (7) |
| 7 | 92.3 (36) | 92.3 (36) | 92.3 (36) | - | - | 28.2 (11) | 28.2 (11) | 23.1 (9) | 23.1 (9) |
| 8 | 97.4 (38) | 97.4 (38) | 97.4 (38) | - | - | 28.2 (11) | 28.2 (11) | 25.6 (10) | 23.1 (9) |
| 9 | 92.3 (36) | 92.3 (36) | 97.4 (38) | - | - | 30.8 (12) | 33.3 (13) | 17.9 (7) | 17.9 (7) |
| 10 | 94.9 (37) | 94.9 (37) | 97.4 (38) | - | - | 28.2 (11) | 51.3 (20) | 7.7 (3) | 20.5 (8) |
| 11 | 97.4 (38) | - | - | 97.4 (38) | 100.0 (39) | 51.3 (20) | 43.6 (17) | 7.7 (3) | 25.6 (10) |
| 12 | 97.4 (38) | - | - | 97.4 (38) | 100.0 (39) | 51.3 (20) | 38.5 (15) | 10.3 (4) | 28.2 (11) |
| 13 | 100.0 (39) | - | - | 100.0 (39) | 100.0 (39) | 51.3 (20) | 43.6 (17) | 7.7 (3) | 20.5 (8) |
| 16 | 100.0 (39) | - | - | - | - | 51.3 (20) | 33.3 (13) | 23.1 (9) | 17.9 (7) |
| 20 | 100.0 (39) | - | - | - | - | 51.3 (20) | 46.2 (18) | 25.6 (10) | 28.2 (11) |

True lines found exactly and false lines; how well the readings support each true line (what the score of the true tree gets worse by without it; needs the truth, and is no certificate). Lines: A (38), B (19), C (19), D (10), E (9) customers.

| run | found | false lines | certified junction lines: correct / wrong (full check) | A (38) | B (19) | C (19) | D (10) | E (9) | score of the true tree less that of the found one | tree searches stopped / all, largest gap | other problems stopped / all | hours |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|---:|
| PROP 5+0 | BC | 2 | 1 / 0 | +0.3 | +21.2 | +828.4 | +10.2 | +16.9 | +4.24 | 0 / 24, 0.0 | questions 1 / 5, certificates 0 / 1, fits 0 / 6 | 1.3 |
| PROP 6+0 | BCD | 1 | 1 / 0 | +0.2 | +24.9 | +901.8 | +13.1 | +18.1 | +3.05 | 0 / 27, 0.0 | certificates 0 / 1, fits 0 / 6 | 1.6 |
| PROP 7+0 | ABC | 2 | 1 / 0 | +1.0 | +27.9 | +937.2 | +16.3 | +18.3 | +1.50 | 0 / 20, 0.0 | certificates 0 / 2, fits 0 / 6 | 1.6 |
| PROP 8+0 | ACDE | 1 | 1 / 0 | +3.7 | +30.0 | +972.2 | +19.0 | +20.3 | +0.30 | 0 / 25, 0.0 | certificates 0 / 2, fits 0 / 6 | 1.0 |
| PROP 9+0 | ACE | 2 | 2 / 0 | +5.4 | +32.4 | +1029.8 | +23.2 | +20.5 | +2.81 | 0 / 14, 0.0 | certificates 0 / 2, fits 0 / 6 | 0.4 |
| PROP 10+0 | ABCE | 1 | 2 / 0 | +5.0 | +41.6 | +1064.6 | +23.6 | +21.2 | +2.52 | 0 / 19, 0.0 | questions 1 / 5, certificates 0 / 2, fits 0 / 6 | 1.0 |
| PROP 11+0 | ABCE | 1 | 2 / 0 | +5.9 | +48.5 | +1088.6 | +29.4 | +21.6 | +1.54 | 0 / 23, 0.0 | certificates 0 / 2, fits 0 / 8 | 1.5 |
| PROP 12+0 | ABCE | 1 | 2 / 0 | +4.7 | +50.6 | +1110.8 | +32.8 | +21.3 | +0.81 | 0 / 24, 0.0 | certificates 0 / 2, fits 0 / 8 | 2.0 |
| PROP 13+0 | ABCDE | 0 | 1 / 0 | +4.3 | +53.4 | +1116.3 | +36.3 | +22.3 | +0.00 | 0 / 27, 0.0 | certificates 0 / 2, fits 0 / 8 | 1.2 |
| PROP 16+0 | ABCDE | 0 | 2 / 0 | +11.5 | +62.1 | +1190.0 | +46.4 | +23.0 | +0.00 | 0 / 25, 0.0 | certificates 0 / 2, fits 0 / 8 | 1.9 |
| PROP 20+0 | ABCDE | 0 | 2 / 0 | +17.8 | +73.2 | +1287.4 | +69.6 | +24.9 | +0.00 | 0 / 25, 0.0 | certificates 0 / 2, fits 0 / 8 | 1.7 |
| NOORD 5+1 | BCD | 1 | 1 / 0 | +0.2 | +24.9 | +901.8 | +13.1 | +18.1 | +3.06 | 2 / 47, 35.7 | certificates 0 / 1, fits 0 / 10 | 3.1 |
| NOORD 5+2 | ABC | 2 | 1 / 0 | +1.1 | +27.9 | +937.2 | +16.3 | +18.3 | +1.50 | 4 / 39, 45.3 | certificates 0 / 2, fits 0 / 10 | 2.4 |
| NOORD 5+3 | ACDE | 1 | 1 / 0 | +3.8 | +30.1 | +972.3 | +19.0 | +20.4 | +0.30 | 2 / 43, 38.6 | fits 0 / 10 | 2.3 |
| NOORD 5+4 | ACE | 2 | 2 / 0 | +5.4 | +32.4 | +1029.9 | +23.3 | +20.6 | +2.81 | 0 / 31, 0.0 | fits 0 / 10 | 1.2 |
| NOORD 5+5 | ABCE | 1 | 2 / 0 | +5.0 | +41.7 | +1064.7 | +23.7 | +21.3 | +2.52 | 0 / 32, 0.0 | fits 0 / 10 | 1.5 |
| PROP 5+1 | ABC | 2 | 1 / 0 | +1.1 | +31.5 | +905.6 | +11.8 | +18.3 | +3.38 | 0 / 38, 0.0 | fits 0 / 10 | 2.4 |
| PROP 5+2 | ACD | 2 | 1 / 0 | +2.2 | +44.2 | +938.9 | +16.5 | +18.9 | +1.22 | 0 / 35, 0.0 | fits 0 / 10 | 1.6 |
| PROP 5+3 | ACDE | 1 | 2 / 0 | +7.5 | +48.3 | +1033.7 | +32.1 | +19.6 | +0.77 | 0 / 49, 0.0 | fits 0 / 12 | 1.9 |
| PROP 5+4 | ACDE | 1 | 2 / 0 | +10.6 | +56.4 | +1114.8 | +61.1 | +21.3 | +1.49 | 0 / 27, 0.0 | fits 0 / 8 | 1.0 |
| PROP 5+5 | ACDE | 1 | 2 / 0 | +11.4 | +62.7 | +1230.7 | +78.2 | +22.4 | +0.05 | 0 / 34, 0.0 | fits 0 / 10 | 1.8 |
| NOORD 10+1 | ABCE | 1 | 2 / 0 | +5.9 | +48.5 | +1088.6 | +29.4 | +21.6 | +1.54 | 1 / 36, 22.1 | fits 0 / 12 | 2.6 |
| NOORD 10+2 | ABCE | 1 | 2 / 0 | +4.7 | +50.6 | +1110.8 | +32.8 | +21.3 | +0.81 | 3 / 29, 25.3 | fits 0 / 10 | 2.4 |
| NOORD 10+3 | ABCDE | 0 | 1 / 0 | +4.3 | +53.4 | +1116.3 | +36.4 | +22.3 | +0.00 | 0 / 41, 0.0 | fits 0 / 12 | 1.8 |
| PROP 10+1 | ABCDE | 0 | 2 / 0 | +6.4 | +53.5 | +1162.5 | +49.7 | +19.9 | +0.00 | 1 / 39, 29.1 | fits 0 / 12 | 2.9 |
| PROP 10+2 | ABCDE | 0 | 2 / 0 | +6.2 | +54.9 | +1215.3 | +65.4 | +20.3 | +0.00 | 0 / 24, 0.0 | fits 0 / 8 | 2.3 |
| PROP 10+3 | ABCDE | 0 | 2 / 0 | +5.7 | +64.1 | +1260.2 | +72.5 | +22.3 | +0.00 | 0 / 38, 0.0 | fits 0 / 10 | 1.8 |

| probing day | orders | customers | CNY committed / settled | kWh delivered | hours at the cap (kW) | order problems by solver state |
|---|---:|---:|---:|---:|---:|---|
| 5+1 | 69 | 16 | 486 / 450 | 248.1 | 0 (11.0) | time limit: 24 |
| 5+2 | 81 | 10 | 525 / 503 | 231.4 | 1 (10.4) | time limit: 24 |
| 5+3 | 80 | 18 | 571 / 563 | 234.0 | 0 (10.2) | time limit: 24 |
| 5+4 | 83 | 19 | 546 / 511 | 225.0 | 0 (10.1) | time limit: 24 |
| 5+5 | 93 | 15 | 547 / 529 | 227.3 | 0 (10.0) | time limit: 24 |
| 10+1 | 99 | 17 | 522 / 508 | 231.8 | 0 (10.0) | time limit: 24 |
| 10+2 | 81 | 20 | 534 / 521 | 229.5 | 0 (9.9) | time limit: 24 |
| 10+3 | 90 | 21 | 590 / 564 | 227.8 | 1 (9.9) | time limit: 24 |

**The same readings twice.** A chain of probing days without orders has the readings of as many ordinary days, so NOORD X+k and PROP on X+k ordinary days answer the same question from another start. The same tree: 8 of 8.

**The reading fixed before the runs, F101:**

1. Ordinary days that do as well as five days and one with orders (89.7%), at every longer length too: **7**.
2. Four and five days with orders against one: +7.7 points, **ahead**.
3. Orders against the same days without orders: +1.9 points after 5 ordinary days (5+2 to 5+5), **no clear difference**; +1.7 after 10 (10+1 to 10+3), **no clear difference**.
4. Orders against PROP on as many ordinary days: +1.9 points after 5, **no clear difference**; +1.7 after 10, **no clear difference**.

## F34, 61 customers

| days in all | PROP, ordinary days only | NOORD 5+k | PROP 5+k | NOORD 10+k | PROP 10+k | SB | RNJ | RG | best builder (chosen with the truth) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 5 | 59.0 (36) | - | - | - | - | 47.5 (29) | 31.1 (19) | 9.8 (6) | 16.4 (10) |
| 6 | 59.0 (36) | 59.0 (36) | 73.8 (45) | - | - | 29.5 (18) | 26.2 (16) | 6.6 (4) | 14.8 (9) |
| 7 | 63.9 (39) | 63.9 (39) | 78.7 (48) | - | - | 47.5 (29) | 31.1 (19) | 9.8 (6) | 18.0 (11) |
| 8 | 63.9 (39) | 63.9 (39) | 85.2 (52) | - | - | 57.4 (35) | 41.0 (25) | 9.8 (6) | 18.0 (11) |
| 9 | 62.3 (38) | 62.3 (38) | 85.2 (52) | - | - | 57.4 (35) | 36.1 (22) | 4.9 (3) | 16.4 (10) |
| 10 | 57.4 (35) | 68.9 (42) | 96.7 (59) | - | - | 47.5 (29) | 41.0 (25) | 26.2 (16) | 18.0 (11) |
| 11 | 62.3 (38) | - | - | 62.3 (38) | 77.0 (47) | 47.5 (29) | 41.0 (25) | 29.5 (18) | 19.7 (12) |
| 12 | 77.0 (47) | - | - | 77.0 (47) | 77.0 (47) | 55.7 (34) | 41.0 (25) | 27.9 (17) | 19.7 (12) |
| 13 | 62.3 (38) | - | - | 73.8 (45) | 82.0 (50) | 47.5 (29) | 34.4 (21) | 27.9 (17) | 16.4 (10) |
| 16 | 65.6 (40) | - | - | - | - | 47.5 (29) | 36.1 (22) | 27.9 (17) | 18.0 (11) |
| 20 | 75.4 (46) | - | - | - | - | 54.1 (33) | 29.5 (18) | 31.1 (19) | 18.0 (11) |

True lines found exactly and false lines; how well the readings support each true line (what the score of the true tree gets worse by without it; needs the truth, and is no certificate). Lines: A (51), B (40), C (28), D (12), E (12), F (11), G (10) customers.

| run | found | false lines | certified junction lines: correct / wrong (full check) | A (51) | B (40) | C (28) | D (12) | E (12) | F (11) | G (10) | score of the true tree less that of the found one | tree searches stopped / all, largest gap | other problems stopped / all | hours |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|---:|
| PROP 5+0 | ABCE | 1 | 2 / 0 | +363.0 | +363.6 | +7011.5 | +1.5 | +211.9 | +3.0 | -7.0 | +9.37 | 0 / 47, 0.0 | questions 1 / 8, certificates 1 / 3, fits 0 / 6 | 1.0 |
| PROP 6+0 | ABCE | 1 | 2 / 0 | +488.1 | +435.5 | +8453.0 | +0.7 | +230.6 | +0.6 | -7.2 | +10.34 | 0 / 49, 0.0 | certificates 1 / 3, fits 0 / 6 | 1.5 |
| PROP 7+0 | ABCE | 1 | 2 / 0 | +525.9 | +492.1 | +9282.6 | -0.2 | +238.0 | +2.5 | -7.3 | +9.85 | 0 / 42, 0.0 | certificates 1 / 3, fits 0 / 6 | 1.2 |
| PROP 8+0 | ABCE | 1 | 2 / 0 | +568.5 | +567.9 | +9998.8 | -2.1 | +253.0 | +4.4 | -7.4 | +10.57 | 0 / 46, 0.0 | certificates 1 / 3, fits 0 / 6 | 1.0 |
| PROP 9+0 | ABCE | 1 | 2 / 0 | +610.0 | +611.9 | +10915.4 | +0.3 | +270.5 | +2.0 | -7.2 | +8.38 | 0 / 56, 0.0 | certificates 1 / 3, fits 0 / 6 | 1.0 |
| PROP 10+0 | ABCE | 1 | 2 / 0 | +672.0 | +671.8 | +12036.0 | +0.9 | +317.8 | +2.3 | -6.8 | +9.27 | 0 / 44, 0.0 | questions 1 / 8, certificates 1 / 3, fits 1 / 6 | 1.0 |
| PROP 11+0 | ABCE | 1 | 2 / 0 | +735.1 | +750.1 | +13314.5 | +2.3 | +350.3 | +2.0 | -7.0 | +8.21 | 0 / 44, 0.0 | certificates 0 / 3, fits 0 / 6 | 0.9 |
| PROP 12+0 | ABCE | 2 | 2 / 0 | +877.4 | +845.8 | +15110.1 | +4.5 | +417.1 | +1.3 | -7.3 | +13.07 | 0 / 50, 0.0 | certificates 0 / 3, fits 0 / 6 | 0.7 |
| PROP 13+0 | ABCE | 1 | 2 / 0 | +972.7 | +922.3 | +16144.1 | +7.7 | +425.9 | +0.2 | -7.5 | +8.62 | 0 / 75, 0.0 | certificates 0 / 3, fits 0 / 8 | 0.9 |
| PROP 16+0 | ABCE | 1 | 2 / 0 | +1132.7 | +1157.5 | +19706.7 | +13.7 | +529.5 | -0.7 | -7.6 | +9.97 | 0 / 40, 0.0 | certificates 0 / 3, fits 1 / 6 | 0.8 |
| PROP 20+0 | ABCDE | 1 | 2 / 0 | +1431.4 | +1466.3 | +24593.1 | +23.7 | +609.8 | +0.8 | -7.0 | +11.13 | 0 / 55, 0.0 | certificates 0 / 3, fits 1 / 8 | 0.7 |
| NOORD 5+1 | ABCE | 1 | 2 / 0 | +488.1 | +435.5 | +8452.9 | +0.7 | +230.6 | +0.6 | -7.2 | +10.37 | 0 / 66, 0.0 | fits 0 / 8 | 2.6 |
| NOORD 5+2 | ABCE | 1 | 2 / 0 | +525.9 | +492.1 | +9282.5 | -0.2 | +238.0 | +2.5 | -7.3 | +9.89 | 0 / 78, 0.0 | fits 0 / 10 | 1.9 |
| NOORD 5+3 | ABCE | 1 | 2 / 0 | +568.5 | +567.9 | +9998.8 | -2.1 | +253.0 | +4.4 | -7.4 | +10.57 | 0 / 59, 0.0 | fits 0 / 8 | 2.2 |
| NOORD 5+4 | ABCE | 1 | 2 / 0 | +610.0 | +611.8 | +10915.4 | +0.2 | +270.5 | +2.0 | -7.2 | +8.41 | 0 / 91, 0.0 | fits 0 / 10 | 2.0 |
| NOORD 5+5 | ABCE | 2 | 2 / 0 | +672.0 | +671.8 | +12036.0 | +0.9 | +317.7 | +2.3 | -6.9 | +12.39 | 0 / 54, 0.0 | fits 0 / 8 | 1.1 |
| PROP 5+1 | ABCE | 2 | 2 / 0 | +567.8 | +499.8 | +8768.3 | +16.6 | +237.1 | +16.6 | -7.2 | +9.44 | 0 / 96, 0.0 | certificates 0 / 3, fits 0 / 12 | 3.0 |
| PROP 5+2 | ABCEF | 1 | 2 / 0 | +661.3 | +568.4 | +9656.4 | +15.9 | +244.0 | +31.8 | -7.3 | +8.25 | 0 / 97, 0.0 | fits 0 / 12 | 2.0 |
| PROP 5+3 | ABCDEF | 0 | 2 / 0 | +772.4 | +720.7 | +10710.4 | +24.3 | +260.0 | +33.7 | -7.4 | +7.44 | 0 / 70, 0.0 | fits 0 / 10 | 2.5 |
| PROP 5+4 | ABCDEF | 0 | 2 / 0 | +857.5 | +832.2 | +11860.2 | +38.8 | +278.0 | +45.8 | -7.1 | +7.06 | 0 / 49, 0.0 | fits 0 / 8 | 1.3 |
| PROP 5+5 | ABCDEF | 1 | 2 / 0 | +937.1 | +896.6 | +12970.0 | +39.6 | +325.0 | +47.9 | +1.9 | +3.89 | 0 / 64, 0.0 | fits 0 / 10 | 1.4 |
| NOORD 10+1 | ABCE | 1 | 2 / 0 | +735.1 | +750.0 | +13314.5 | +2.3 | +350.3 | +2.0 | -7.0 | +8.23 | 0 / 75, 0.0 | fits 0 / 10 | 1.7 |
| NOORD 10+2 | ABCE | 2 | 2 / 0 | +877.4 | +845.8 | +15110.1 | +4.4 | +417.1 | +1.2 | -7.4 | +13.10 | 0 / 63, 0.0 | certificates 0 / 3, fits 0 / 8 | 1.7 |
| NOORD 10+3 | ABCE | 2 | 2 / 0 | +972.7 | +922.3 | +16144.1 | +7.7 | +425.9 | +0.1 | -7.6 | +11.18 | 0 / 100, 0.0 | certificates 0 / 3, fits 0 / 12 | 1.5 |
| PROP 10+1 | ABCE | 2 | 2 / 0 | +806.8 | +781.7 | +13348.3 | +2.9 | +348.3 | +12.8 | -7.0 | +8.76 | 0 / 63, 0.0 | fits 0 / 10 | 1.8 |
| PROP 10+2 | ABCE | 2 | 2 / 0 | +1022.1 | +923.9 | +15350.6 | +6.4 | +416.7 | +12.6 | -7.4 | +12.02 | 0 / 53, 0.0 | fits 0 / 8 | 1.7 |
| PROP 10+3 | ABCE | 2 | 2 / 0 | +1163.3 | +1066.1 | +16788.8 | +22.7 | +429.8 | +14.5 | -7.6 | +9.16 | 0 / 89, 0.0 | fits 0 / 12 | 1.4 |

| probing day | orders | customers | CNY committed / settled | kWh delivered | hours at the cap (kW) | order problems by solver state |
|---|---:|---:|---:|---:|---:|---|
| 5+1 | 121 | 16 | 1207 / 1180 | 513.4 | 0 (22.2) | time limit: 24 |
| 5+2 | 120 | 13 | 1102 / 1066 | 487.9 | 0 (21.3) | time limit: 24 |
| 5+3 | 106 | 14 | 1031 / 993 | 478.2 | 0 (21.0) | time limit: 24 |
| 5+4 | 114 | 15 | 1095 / 1067 | 483.3 | 0 (20.9) | time limit: 24 |
| 5+5 | 140 | 18 | 1082 / 1066 | 482.3 | 0 (20.9) | time limit: 24 |
| 10+1 | 118 | 17 | 1127 / 1103 | 482.6 | 0 (20.9) | time limit: 24 |
| 10+2 | 108 | 13 | 1045 / 1028 | 486.3 | 0 (20.9) | time limit: 24 |
| 10+3 | 110 | 14 | 1069 / 1048 | 482.3 | 0 (20.9) | time limit: 24 |

**The same readings twice.** A chain of probing days without orders has the readings of as many ordinary days, so NOORD X+k and PROP on X+k ordinary days answer the same question from another start. The same tree: 6 of 8. NOORD 5+5 ends at 68.9%, PROP 10+0 at 57.4%; NOORD's tree scores +3.06 better (with the penalty of the ordinary run +3.09). NOORD 10+3 ends at 73.8%, PROP 13+0 at 62.3%; NOORD's tree scores +2.51 better (with the penalty of the ordinary run +2.53).

**The reading fixed before the runs, F34:**

1. Ordinary days that do as well as five days and one with orders (73.8%), at every longer length too: **20**.
2. Four and five days with orders against one: +17.2 points, **ahead**.
3. Orders against the same days without orders: +21.7 points after 5 ordinary days (5+2 to 5+5), **ahead**; +7.7 after 10 (10+1 to 10+3), **ahead**.
4. Orders against PROP on as many ordinary days: +24.6 points after 5, **ahead**; +11.5 after 10, **ahead**.

