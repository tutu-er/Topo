# The evidence for PROP, by research question

Written by `evidence.py` from the stored runs; plan: `PLAN_P0.md`. **Development evidence**: seeds 81-86 and seven real feeders, no freeze, no independent confirmation. Where every number comes from: `INVENTORY.csv`. The tables as data: `tables/`. The figures: `FIGURES.md`.

**Four different statements, in this order in every table:** *accuracy* (MAST: the share of customers in the largest common tree); *structure* (complete paths, lines found, false lines); *support* (what the readings say for a true line; needs the truth, real feeders only); *certificates* (what the method claims without the truth). Certificates have one definition (`../certificates/certificates.py`): junction lines of the found tree only; "wrong" needs the full check of every false one, else it says "not verified".

**X+0**: X ordinary days. **X+k**: then k probing days. **NOORD**: the same days without orders, the control. Intervals: 95%, over groups of cases that share their draws.

**Two versions of the probing settings.** *Adopted* (2026-12-28): the hour's cap is 0.2 kW a customer, rounded to whole kW (10 to 15 kW here), no limit on customers or money. *Earlier*: 25% of the mean demand, 12 customers, 2,000 CNY an hour, 30,000 CNY a day. All real-feeder runs have the earlier ones. No comparison mixes the two.

**Day ends** (`check_ends.py`): 2,468 probing days were read again, 16 of them not reported here (CLO). Every recorded setting is exactly the one of its study (`../validation/settings.py`). Each day's result is the DUAL tree: the better of two last searches with PROP's limits, one from new trees and one from the day's Leader, by the full-precision scores and the method's own rule (`../validation/dual.py`). The accuracy of all 2,468 records is that tree's, measured again. In 870 days it is another tree than the final hourly Leader, in 189 days another than the day's own end, so taking a wrong tree would have shown.

**State of the 94 sources**: 79 verified, 2 with an incomplete check, 13 superseded, 0 running.

## Q1. Does PROP find the tree from ordinary days?

**MAST accuracy on the synthetic cases: PROP 95.7, 98.0 and 99.1% after 5, 6 and 8 days**; the best other method that needs no truth, SB, 51.9, 54.1 and 57.0%. PROP is ahead of every other method at every length (every interval above 0). The most junction lines that another method finds: 2 of 120; PROP finds 75, 89 and 109. On real feeders the answer depends on the size of the load: Q6.

| data and method | trees | MAST accuracy, % | customers misplaced | complete paths, % | behind junctions, % | F1 | junction lines found | false lines | certified: correct / wrong | PROP less this row, points [95%] | better / worse / equal |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 5 days: PROP | 96 | 95.67 | 259 of 5976 | 73.9 | 57.2 | 0.949 | 75 of 120 | 70 | 19 / 0 | - | - |
| 5 days: SB | 96 | 51.94 | 2872 of 5976 | 39.0 | 0.0 | 0.913 | 0 of 120 | 42 | none made | +43.72 [+34.24, +51.82] | 86 / 0 / 10 |
| 5 days: RNJ (tuned) | 96 | 43.64 | 3368 of 5976 | 13.7 | 0.0 | 0.562 | 0 of 120 | 1173 | none made | +52.02 [+48.84, +54.94] | 96 / 0 / 0 |
| 5 days: RG (tuned) | 96 | 33.80 | 3956 of 5976 | 7.2 | 0.0 | 0.239 | 0 of 120 | 1278 | none made | +61.86 [+55.89, +66.99] | 96 / 0 / 0 |
| 5 days: Flynn | 96 | 19.13 | 4833 of 5976 | 1.1 | 0.0 | 0.002 | 0 of 120 | 296 | none made | +76.54 [+74.08, +78.81] | 96 / 0 / 0 |
| 5 days: best of nine builders (chosen with the truth) | 96 | 15.36 | 5058 of 5976 | 0.6 | 0.0 | 0.350 | 1 of 120 | 3761 | none made | +80.30 [+78.49, +82.11] | 96 / 0 / 0 |
| 5 days: Park et al., seeds 84-86 | 48 | 9.54 | 2703 of 2988 | 0.1 | 0.0 | 0.026 | 0 of 60 | 593 | none made | +85.14 [+81.91, +88.47] | 48 / 0 / 0 |
| 6 days: PROP | 96 | 98.01 | 119 of 5976 | 82.2 | 69.7 | 0.973 | 89 of 120 | 39 | 35 / 0 | - | - |
| 6 days: SB | 96 | 54.12 | 2742 of 5976 | 40.9 | 0.0 | 0.941 | 0 of 120 | 28 | none made | +43.89 [+33.98, +52.14] | 81 / 0 / 15 |
| 6 days: RNJ (tuned) | 96 | 45.15 | 3278 of 5976 | 15.8 | 0.0 | 0.646 | 0 of 120 | 937 | none made | +52.86 [+49.65, +55.66] | 95 / 0 / 1 |
| 6 days: RG (tuned) | 96 | 36.68 | 3784 of 5976 | 10.2 | 0.0 | 0.320 | 0 of 120 | 1191 | none made | +61.33 [+54.84, +66.72] | 96 / 0 / 0 |
| 6 days: Flynn | 96 | 19.39 | 4817 of 5976 | 1.3 | 0.0 | 0.001 | 0 of 120 | 286 | none made | +78.61 [+75.91, +80.92] | 96 / 0 / 0 |
| 6 days: best of nine builders (chosen with the truth) | 96 | 16.06 | 5016 of 5976 | 0.6 | 0.1 | 0.367 | 2 of 120 | 3536 | none made | +81.94 [+80.62, +83.35] | 96 / 0 / 0 |
| 6 days: Park et al., seeds 84-86 | 48 | 11.88 | 2633 of 2988 | 0.1 | 0.0 | 0.025 | 0 of 60 | 767 | none made | +85.81 [+83.60, +88.08] | 48 / 0 / 0 |
| 8 days: PROP | 96 | 99.08 | 55 of 5976 | 93.4 | 88.6 | 0.990 | 109 of 120 | 15 | 60 / 1 | - | - |
| 8 days: SB | 96 | 56.96 | 2572 of 5976 | 42.2 | 0.0 | 0.954 | 0 of 120 | 32 | none made | +42.12 [+32.02, +50.62] | 76 / 0 / 20 |
| 8 days: RNJ (tuned) | 96 | 48.21 | 3095 of 5976 | 18.3 | 0.0 | 0.695 | 0 of 120 | 607 | none made | +50.87 [+46.04, +54.98] | 96 / 0 / 0 |
| 8 days: RG (tuned) | 96 | 40.46 | 3558 of 5976 | 16.5 | 0.0 | 0.453 | 0 of 120 | 926 | none made | +58.62 [+50.44, +65.57] | 96 / 0 / 0 |
| 8 days: Flynn | 96 | 19.66 | 4801 of 5976 | 0.7 | 0.0 | 0.008 | 0 of 120 | 270 | none made | +79.42 [+77.19, +81.35] | 96 / 0 / 0 |
| 8 days: best of nine builders (chosen with the truth) | 96 | 17.52 | 4929 of 5976 | 1.0 | 0.0 | 0.391 | 0 of 120 | 3169 | none made | +81.56 [+80.09, +83.03] | 96 / 0 / 0 |
| 8 days: Park et al., seeds 84-86 | 48 | 13.76 | 2577 of 2988 | 0.0 | 0.0 | 0.041 | 0 of 60 | 921 | none made | +84.91 [+82.32, +87.43] | 48 / 0 / 0 |

Park et al. was run on 48 cases. SB is a local search without the node MIQP. State: verified.

## Q2. Which parts of PROP are needed?

**A gain is shown at both lengths for the search of wide nodes (+41.0 points at 8 days, +42.6 at 6) and the width price together with re-selection (+8.6 points at 8 days, +6.7 at 6).** At one length only: the width price alone (+2.2 points at 8 days, +0.9 at 6). At neither: votes (+0.3 points at 8 days, +0.1 at 6), swaps (+0.2 points at 8 days, +0.1 at 6) and the exact node search against a greedy one (+0.5 points at 8 days, +1.5 at 6). Over all 288 runs of 8, 6 and 5 days the exact node search less the greedy one is +1.09 points [+0.16, +2.52]: shown, 19 better and 11 worse.

| data and method | trees | MAST accuracy, % | customers misplaced | complete paths, % | behind junctions, % | F1 | junction lines found | false lines | certified: correct / wrong | PROP less this row, points [95%] | better / worse / equal |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 8 days: PROP | 96 | 99.08 | 55 of 5976 | 93.4 | 88.6 | 0.990 | 109 of 120 | 15 | 60 / 1 | - | - |
| 8 days: PROP without votes | 96 | 98.78 | 73 of 5976 | 92.3 | 86.5 | 0.989 | 107 of 120 | 18 | 61 / 1 | +0.30 [+0.00, +0.68] | 4 / 1 / 91 |
| 8 days: PROP without swaps | 96 | 98.88 | 67 of 5976 | 91.0 | 84.3 | 0.988 | 104 of 120 | 21 | 60 / 1 | +0.20 [+0.00, +0.52] | 4 / 0 / 92 |
| 8 days: PROP without the width price | 96 | 96.89 | 186 of 5976 | 89.7 | 85.0 | 0.987 | 107 of 120 | 28 | 62 / 0 (20 of 96 not verified) | +2.19 [+0.54, +4.49] | 10 / 5 / 81 |
| 8 days: PROP without the width price and re-selection | 96 | 90.51 | 567 of 5976 | 71.3 | 55.5 | 0.975 | 106 of 120 | 83 | 57 / 0 (53 of 96 not verified) | +8.57 [+6.03, +11.49] | 47 / 3 / 46 |
| 8 days: PROP without the search of wide nodes | 96 | 58.03 | 2508 of 5976 | 42.5 | 0.0 | 0.956 | 0 of 120 | 54 | 0 / 0 (33 of 96 not verified) (1 true lines not tested) | +41.05 [+30.91, +49.62] | 72 / 0 / 24 |
| 8 days: greedy union search in place of the node MIQP | 96 | 98.56 | 86 of 5976 | 90.0 | 82.4 | 0.987 | 101 of 120 | 22 | 60 / 1 | +0.52 [+0.00, +1.25] | 4 / 0 / 92 |
| 6 days: PROP | 96 | 98.01 | 119 of 5976 | 82.2 | 69.7 | 0.973 | 89 of 120 | 39 | 35 / 0 | - | - |
| 6 days: PROP without votes | 96 | 97.94 | 123 of 5976 | 84.0 | 72.5 | 0.976 | 92 of 120 | 36 | 35 / 0 | +0.07 [-0.34, +0.52] | 6 / 8 / 82 |
| 6 days: PROP without swaps | 96 | 97.93 | 124 of 5976 | 82.5 | 70.3 | 0.973 | 89 of 120 | 40 | 35 / 0 | +0.08 [-0.10, +0.35] | 1 / 1 / 94 |
| 6 days: PROP without the width price | 96 | 97.12 | 172 of 5976 | 81.9 | 71.1 | 0.974 | 91 of 120 | 46 | 37 / 0 (32 of 96 not verified) | +0.89 [+0.00, +1.99] | 8 / 7 / 81 |
| 6 days: PROP without the width price and re-selection | 96 | 91.33 | 518 of 5976 | 70.9 | 56.1 | 0.965 | 90 of 120 | 88 | 38 / 0 (55 of 96 not verified) | +6.68 [+4.35, +9.39] | 40 / 8 / 48 |
| 6 days: PROP without the search of wide nodes | 96 | 55.46 | 2662 of 5976 | 41.9 | 0.0 | 0.949 | 0 of 120 | 37 | 0 / 0 (22 of 96 not verified) (1 true lines not tested) | +42.55 [+32.72, +50.79] | 74 / 0 / 22 |
| 6 days: greedy union search in place of the node MIQP | 96 | 96.54 | 207 of 5976 | 82.9 | 71.4 | 0.975 | 91 of 120 | 34 | 36 / 0 | +1.47 [-0.10, +4.12] | 6 / 3 / 87 |
| 5 days: PROP | 96 | 95.67 | 259 of 5976 | 73.9 | 57.2 | 0.949 | 75 of 120 | 70 | 19 / 0 | - | - |
| 5 days: greedy union search in place of the node MIQP | 96 | 94.39 | 335 of 5976 | 75.9 | 60.5 | 0.954 | 79 of 120 | 59 | 20 / 0 | +1.27 [-0.08, +3.15] | 9 / 8 / 79 |

State: accuracy and lines verified. **Check incomplete** for the certificates of three variants (no width price; no width price and re-selection; no wide-node search): 215 trees hold false junction lines that were never tested. "Not verified" is not zero. Votes and swaps (ABL) ran with the registered run budget, which shortened problems in 4 of 384 runs; PROP's own rows did not.

## Q3. What do the orders of one probing day add?

**With microgrids a gain is shown; with homes only none is shown.** PROP 5+1 less the same day without orders (NOORD): microgrids +2.84 points [+1.76, +4.08], homes +0.23 points [-0.09, +0.70], all 96 cases +1.54 points [+0.92, +2.24]. Against eight ordinary days, all cases: +0.38 points [-0.02, +0.85] (no difference shown).

| data and method | trees | MAST accuracy, % | customers misplaced | complete paths, % | behind junctions, % | F1 | junction lines found | false lines | certified: correct / wrong | PROP less this row, points [95%] | better / worse / equal |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| homes: 5 ordinary days | 48 | 97.56 | 73 of 2988 | 83.4 | 71.6 | 0.973 | 44 of 60 | 22 | 16 / 0 | +1.87 [+0.78, +3.46] | 17 / 1 / 30 |
| homes: 6 ordinary days | 48 | 99.13 | 26 of 2988 | 91.6 | 85.6 | 0.988 | 52 of 60 | 9 | 25 / 0 | +0.30 [-0.03, +0.78] | 5 / 2 / 41 |
| homes: NOORD 5+1 | 48 | 99.20 | 24 of 2988 | 91.7 | 85.6 | 0.989 | 52 of 60 | 9 | 27 / 0 | +0.23 [-0.09, +0.70] | 4 / 2 / 42 |
| homes: **PROP 5+1, adopted settings** | 48 | 99.43 | 17 of 2988 | 94.4 | 89.9 | 0.993 | 54 of 60 | 6 | 33 / 0 | - | - |
| homes: PROP 5+1, earlier settings | 48 | 99.43 | 17 of 2988 | 94.1 | 89.5 | 0.993 | 54 of 60 | 6 | 28 / 1 | +0.00 [-0.26, +0.24] | 2 / 2 / 44 |
| homes: 8 ordinary days | 48 | 99.53 | 14 of 2988 | 96.6 | 93.8 | 0.996 | 57 of 60 | 4 | 39 / 0 | -0.10 [-0.78, +0.70] | 2 / 5 / 41 |
| microgrids: 5 ordinary days | 48 | 93.78 | 186 of 2988 | 64.4 | 42.8 | 0.925 | 31 of 60 | 48 | 3 / 0 | +5.72 [+4.17, +7.41] | 40 / 1 / 7 |
| microgrids: 6 ordinary days | 48 | 96.89 | 93 of 2988 | 72.8 | 53.7 | 0.958 | 37 of 60 | 30 | 10 / 0 | +2.61 [+1.78, +3.46] | 28 / 0 / 20 |
| microgrids: NOORD 5+1 | 48 | 96.65 | 100 of 2988 | 76.2 | 59.7 | 0.960 | 40 of 60 | 27 | 11 / 0 | +2.84 [+1.76, +4.08] | 27 / 0 / 21 |
| microgrids: **PROP 5+1, adopted settings** | 48 | 99.50 | 15 of 2988 | 93.7 | 89.2 | 0.993 | 54 of 60 | 7 | 30 / 0 (1 true lines not tested) | - | - |
| microgrids: PROP 5+1, earlier settings | 48 | 99.60 | 12 of 2988 | 91.6 | 85.2 | 0.992 | 52 of 60 | 8 | 28 / 0 | -0.10 [-0.34, +0.10] | 2 / 3 / 43 |
| microgrids: 8 ordinary days | 48 | 98.63 | 41 of 2988 | 90.3 | 83.3 | 0.984 | 52 of 60 | 11 | 21 / 1 | +0.87 [+0.44, +1.30] | 15 / 3 / 30 |
| all: 5 ordinary days | 96 | 95.67 | 259 of 5976 | 73.9 | 57.2 | 0.949 | 75 of 120 | 70 | 19 / 0 | +3.80 [+2.60, +5.31] | 57 / 2 / 37 |
| all: 6 ordinary days | 96 | 98.01 | 119 of 5976 | 82.2 | 69.7 | 0.973 | 89 of 120 | 39 | 35 / 0 | +1.46 [+0.97, +1.99] | 33 / 2 / 61 |
| all: NOORD 5+1 | 96 | 97.93 | 124 of 5976 | 84.0 | 72.6 | 0.975 | 92 of 120 | 36 | 38 / 0 | +1.54 [+0.92, +2.24] | 31 / 2 / 63 |
| all: **PROP 5+1, adopted settings** | 96 | 99.46 | 32 of 5976 | 94.0 | 89.5 | 0.993 | 108 of 120 | 13 | 63 / 0 (1 true lines not tested) | - | - |
| all: PROP 5+1, earlier settings | 96 | 99.51 | 29 of 5976 | 92.8 | 87.3 | 0.992 | 106 of 120 | 14 | 56 / 1 | -0.05 [-0.20, +0.07] | 4 / 5 / 87 |
| all: 8 ordinary days | 96 | 99.08 | 55 of 5976 | 93.4 | 88.6 | 0.990 | 109 of 120 | 15 | 60 / 1 | +0.38 [-0.02, +0.85] | 17 / 8 / 71 |

In the last two columns PROP is the row with the adopted settings. NOORD, 5+0, 6+0 and 8+0 have no orders, so they do not depend on the settings. The two rows of PROP 5+1 are shown beside each other and never pooled. State: verified; every day is a DUAL end.

## Q4. Would the same money spent by another rule do as well?

**With the adopted settings, no: PROP is ahead of every rule** (the comparison of record, all 96 cases): PROP less the rule +0.45 [+0.21, +0.72] over RAND-H, +0.42 [+0.06, +0.91] over RAND-F, +0.82 [+0.30, +1.39] over EXC. Every interval lies above 0. Microgrids: a gain is shown over every rule (+0.79 [+0.45, +1.14] over RAND-H, +0.67 [+0.17, +1.34] over RAND-F, +1.31 [+0.56, +2.19] over EXC). Homes only: no gain is shown (+0.10 [-0.20, +0.45] over RAND-H, +0.17 [-0.29, +0.66] over RAND-F, +0.33 [-0.10, +0.84] over EXC).

With the earlier settings PROP less the rule is +0.59 [+0.29, +0.93] over RAND-H, +0.47 [+0.21, +0.75] over RAND-F, +0.57 [+0.22, +0.93] over EXC on all 96 cases (every interval above 0); 86% of the customers gained are in cases with microgrids (microgrids: a gain is shown over every rule; homes: no gain is shown).

RAND-H: random customers, PROP's hours and spending in every hour (5 repetitions). RAND-F: random hours too, PROP's spending of the day (2). EXC: the most power for PROP's money in every hour (1). Repetitions are averaged within a case; certificates count every tree.

**Was the money matched?** The rule fixed before the runs: yes, if the median over cases of the spend ratio is at least 0.95 for RAND-H and RAND-F. adopted settings RAND-H 0.998, RAND-F 0.995, EXC 1.000: matched; earlier settings RAND-H 0.997, RAND-F 0.992, EXC 1.000: matched. The median is the standard one (until 2026-12-31 the upper of the two middle cases).

**Adopted settings, all 96 cases**

| data and method | trees | MAST accuracy, % | customers misplaced | complete paths, % | behind junctions, % | F1 | junction lines found | false lines | certified: correct / wrong | PROP less this row, points [95%] | better / worse / equal | CNY settled a day | median spend, ratio to PROP |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| homes: PROP | 48 | 99.43 | 17 of 2988 | 94.4 | 89.9 | 0.993 | 54 of 60 | 6 | 33 / 0 | - | - | 589 | 1 |
| homes: RAND-H | 240 | 99.33 | 20 of 2988 | 92.4 | 86.5 | 0.989 | 52.4 of 60 | 9.2 | 130 / 1 | +0.10 [-0.20, +0.45] | 5 / 2 / 41 | 585 | 0.996 |
| homes: RAND-F | 96 | 99.26 | 22 of 2988 | 92.1 | 86.0 | 0.989 | 53 of 60 | 9 | 52 / 2 | +0.17 [-0.29, +0.66] | 6 / 3 / 39 | 584 | 0.994 |
| homes: EXC | 48 | 99.10 | 27 of 2988 | 89.3 | 81.0 | 0.986 | 49 of 60 | 13 | 24 / 0 | +0.33 [-0.10, +0.84] | 6 / 1 / 41 | 588 | 1.000 |
| homes: NOORD | 48 | 99.20 | 24 of 2988 | 91.7 | 85.6 | 0.989 | 52 of 60 | 9 | 27 / 0 | +0.23 [-0.09, +0.70] | 4 / 2 / 42 | 0 | - |
| microgrids: PROP | 48 | 99.50 | 15 of 2988 | 93.7 | 89.2 | 0.993 | 54 of 60 | 7 | 30 / 0 (1 true lines not tested) | - | - | 560 | 1 |
| microgrids: RAND-H | 240 | 98.71 | 38.6 of 2988 | 87.8 | 79.2 | 0.983 | 49 of 60 | 14 | 82 / 2 | +0.79 [+0.45, +1.14] | 23 / 6 / 19 | 555 | 0.999 |
| microgrids: RAND-F | 96 | 98.83 | 35 of 2988 | 88.8 | 80.8 | 0.986 | 50 of 60 | 13 | 32 / 0 | +0.67 [+0.17, +1.34] | 15 / 4 / 29 | 551 | 0.995 |
| microgrids: EXC | 48 | 98.19 | 54 of 2988 | 82.5 | 71.2 | 0.975 | 45 of 60 | 22 | 13 / 0 | +1.31 [+0.56, +2.19] | 18 / 2 / 28 | 559 | 1.000 |
| microgrids: NOORD | 48 | 96.65 | 100 of 2988 | 76.2 | 59.7 | 0.960 | 40 of 60 | 27 | 11 / 0 | +2.84 [+1.76, +4.08] | 27 / 0 / 21 | 0 | - |
| all: PROP | 96 | 99.46 | 32 of 5976 | 94.0 | 89.5 | 0.993 | 108 of 120 | 13 | 63 / 0 (1 true lines not tested) | - | - | 575 | 1 |
| all: RAND-H | 480 | 99.02 | 58.6 of 5976 | 90.1 | 82.9 | 0.986 | 101.4 of 120 | 23.2 | 212 / 3 | +0.45 [+0.21, +0.72] | 28 / 8 / 60 | 570 | 0.998 |
| all: RAND-F | 192 | 99.05 | 57 of 5976 | 90.5 | 83.4 | 0.987 | 103 of 120 | 22 | 84 / 2 | +0.42 [+0.06, +0.91] | 21 / 7 / 68 | 568 | 0.995 |
| all: EXC | 96 | 98.64 | 81 of 5976 | 85.9 | 76.1 | 0.981 | 94 of 120 | 35 | 37 / 0 | +0.82 [+0.30, +1.39] | 24 / 3 / 69 | 574 | 1.000 |
| all: NOORD | 96 | 97.93 | 124 of 5976 | 84.0 | 72.6 | 0.975 | 92 of 120 | 36 | 38 / 0 | +1.54 [+0.92, +2.24] | 31 / 2 / 63 | 0 | - |

**Earlier settings, all 96 cases**

| data and method | trees | MAST accuracy, % | customers misplaced | complete paths, % | behind junctions, % | F1 | junction lines found | false lines | certified: correct / wrong | PROP less this row, points [95%] | better / worse / equal | CNY settled a day | median spend, ratio to PROP |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| homes: PROP | 48 | 99.43 | 17 of 2988 | 94.1 | 89.5 | 0.993 | 54 of 60 | 6 | 28 / 1 | - | - | 552 | 1 |
| homes: RAND-H | 240 | 99.31 | 20.6 of 2988 | 92.1 | 86.0 | 0.989 | 52.2 of 60 | 9.6 | 130 / 0 | +0.12 [-0.20, +0.46] | 6 / 3 / 39 | 545 | 0.996 |
| homes: RAND-F | 96 | 99.31 | 20.5 of 2988 | 92.9 | 87.6 | 0.990 | 53 of 60 | 8.5 | 56 / 0 | +0.12 [-0.09, +0.39] | 4 / 2 / 42 | 542 | 0.992 |
| homes: EXC | 48 | 99.20 | 24 of 2988 | 92.4 | 86.7 | 0.989 | 53 of 60 | 9 | 23 / 1 | +0.23 [+0.00, +0.54] | 5 / 2 / 41 | 551 | 1.000 |
| homes: NOORD | 48 | 99.20 | 24 of 2988 | 91.7 | 85.6 | 0.989 | 52 of 60 | 9 | 27 / 0 | +0.23 [-0.03, +0.60] | 5 / 2 / 41 | 0 | - |
| microgrids: PROP | 48 | 99.60 | 12 of 2988 | 91.6 | 85.2 | 0.992 | 52 of 60 | 8 | 28 / 0 | - | - | 540 | 1 |
| microgrids: RAND-H | 240 | 98.53 | 43.8 of 2988 | 85.7 | 75.7 | 0.981 | 47 of 60 | 16 | 76 / 1 | +1.06 [+0.65, +1.52] | 28 / 4 / 16 | 532 | 0.999 |
| microgrids: RAND-F | 96 | 98.78 | 36.5 of 2988 | 88.7 | 80.3 | 0.983 | 50 of 60 | 13 | 30 / 1 | +0.82 [+0.41, +1.26] | 20 / 3 / 25 | 530 | 0.992 |
| microgrids: EXC | 48 | 98.69 | 39 of 2988 | 86.7 | 77.6 | 0.980 | 49 of 60 | 15 | 16 / 0 | +0.90 [+0.35, +1.49] | 16 / 1 / 31 | 540 | 1.000 |
| microgrids: NOORD | 48 | 96.65 | 100 of 2988 | 76.2 | 59.7 | 0.960 | 40 of 60 | 27 | 11 / 0 | +2.95 [+1.83, +4.20] | 29 / 2 / 17 | 0 | - |
| all: PROP | 96 | 99.51 | 29 of 5976 | 92.8 | 87.3 | 0.992 | 106 of 120 | 14 | 56 / 1 | - | - | 546 | 1 |
| all: RAND-H | 480 | 98.92 | 64.4 of 5976 | 88.9 | 80.8 | 0.985 | 99.2 of 120 | 25.6 | 206 / 1 | +0.59 [+0.29, +0.93] | 34 / 7 / 55 | 538 | 0.997 |
| all: RAND-F | 192 | 99.05 | 57 of 5976 | 90.8 | 84.0 | 0.986 | 103 of 120 | 21.5 | 86 / 1 | +0.47 [+0.21, +0.75] | 24 / 5 / 67 | 536 | 0.992 |
| all: EXC | 96 | 98.95 | 63 of 5976 | 89.6 | 82.2 | 0.984 | 102 of 120 | 24 | 39 / 1 | +0.57 [+0.22, +0.93] | 21 / 3 / 72 | 545 | 1.000 |
| all: NOORD | 96 | 97.93 | 124 of 5976 | 84.0 | 72.6 | 0.975 | 92 of 120 | 36 | 38 / 0 | +1.59 [+0.94, +2.33] | 34 / 4 / 58 | 0 | - |

State: earlier settings verified; adopted settings verified.

## Q5. How far does this hold?

**After 8 days PROP has 99.1% in the normal setting. A loss is shown with voltage noise x1.5 (91.7%, -7.36 points [-10.10, -4.84]), voltage noise x2 (76.4%, -22.72 points [-28.53, -17.66]) and cabinet cables half as long (80.4%, -18.51 points [-24.79, -13.01]);** none is shown with cabinet cables twice as long (99.1%, +0.21 points [+0.04, +0.44]). More days under noise x1.5, the same 32 cases, against 8 days at normal noise: 8 days -6.12 points [-9.12, -3.82], 12 days -0.95 points [-1.76, -0.37], 18 days -0.15 points [-0.82, +0.42]. On four other layouts PROP has 99.4% after 8 days. There, all homes, the orders add +0.70 points [-0.94, +2.35] over the same day without orders with the adopted settings (no gain is shown; 10 cases better, 1 worse) and +1.08 points [+0.24, +2.54] with the earlier ones (a gain is shown). The largest loss with the adopted settings is one case, A1b 1 of seed 82: 16 of 52 customers misplaced, against 0 without orders.

| condition | trees | MAST accuracy, % | customers misplaced | complete paths, % | behind junctions, % | F1 | junction lines found | false lines | certified: correct / wrong | this less normal, points [95%] | better / worse / equal |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 8 days, normal | 96 | 99.08 | 55 of 5976 | 93.4 | 88.6 | 0.990 | 109 of 120 | 15 | 60 / 1 | - | - |
| 8 days, voltage noise x1.5 | 96 | 91.72 | 495 of 5976 | 64.5 | 42.0 | 0.934 | 61 of 120 | 78 | 8 / 0 | -7.36 [-10.10, -4.84] | 1 / 75 / 20 |
| 8 days, voltage noise x2 | 96 | 76.36 | 1413 of 5976 | 39.1 | 7.6 | 0.827 | 17 of 120 | 164 | 1 / 0 | -22.72 [-28.53, -17.66] | 0 / 95 / 1 |
| 8 days, normal, the 72 cases with junctions | 72 | 98.88 | 52 of 4656 | 91.7 | 88.6 | 0.988 | 109 of 120 | 14 | 60 / 1 | - | - |
| 8 days, cabinet cables x0.5 | 72 | 80.37 | 914 of 4656 | 43.0 | 21.2 | 0.951 | 31 of 120 | 56 | 2 / 0 | -18.51 [-24.79, -13.01] | 0 / 58 / 14 |
| 8 days, cabinet cables x2 | 72 | 99.10 | 42 of 4656 | 97.4 | 96.5 | 0.993 | 118 of 120 | 5 | 115 / 0 | +0.21 [+0.04, +0.44] | 6 / 0 / 66 |
| 8 days, normal, the 32 cases with long records | 32 | 99.25 | 15 of 1992 | 89.1 | 80.3 | 0.986 | 33 of 40 | 9 | 19 / 0 | - | - |
| 8 days, voltage noise x1.5, the same 32 | 32 | 93.12 | 137 of 1992 | 63.0 | 38.4 | 0.932 | 19 of 40 | 26 | 4 / 0 | -6.12 [-9.12, -3.82] | 0 / 26 / 6 |
| 12 days, voltage noise x1.5, the same 32 | 32 | 98.29 | 34 of 1992 | 85.0 | 74.1 | 0.978 | 32 of 40 | 11 | 8 / 0 | -0.95 [-1.76, -0.37] | 2 / 11 / 19 |
| 18 days, voltage noise x1.5, the same 32 | 32 | 99.10 | 18 of 1992 | 86.3 | 75.6 | 0.987 | 31 of 40 | 9 | 17 / 0 | -0.15 [-0.82, +0.42] | 3 / 5 / 24 |
| other layouts, 5 ordinary days | 48 | 97.55 | 77 of 3144 | 82.0 | 77.4 | 0.972 | 68 of 84 | 23 | 36 / 2 | - | - |
| other layouts, 6 ordinary days | 48 | 98.95 | 33 of 3144 | 87.9 | 84.8 | 0.984 | 73 of 84 | 15 | 43 / 2 | - | - |
| other layouts, 8 ordinary days | 48 | 99.43 | 18 of 3144 | 95.4 | 94.3 | 0.994 | 80 of 84 | 6 | 60 / 1 | - | - |
| other layouts, NOORD 5+1 | 48 | 98.54 | 46 of 3144 | 89.3 | 86.5 | 0.984 | 75 of 84 | 14 | 44 / 1 | - | - |
| other layouts, **PROP 5+1, adopted settings** | 48 | 99.24 | 24 of 3144 | 96.9 | 96.0 | 0.996 | 82 of 84 | 4 | 54 / 0 | - | - |
| other layouts, PROP 5+1, earlier settings | 48 | 99.62 | 12 of 3144 | 97.3 | 96.6 | 0.995 | 82 of 84 | 3 | 54 / 0 | - | - |
| 8 days, one unmetered load, board 5% of the load | 4 | 99.60 | 1 of 252 | 98.8 | 98.3 | 0.993 | 6 of 6 | 0 | 1 / 0 | - | - |
| 8 days, one unmetered load, board 10% of the load | 4 | 99.60 | 1 of 252 | 98.8 | 98.3 | 0.993 | 6 of 6 | 0 | 1 / 0 | - | - |
| 8 days, one unmetered load, junction 5% of the load | 4 | 99.60 | 1 of 252 | 98.8 | 98.3 | 0.993 | 6 of 6 | 0 | 2 / 0 | - | - |
| 8 days, one unmetered load, junction 10% of the load | 4 | 99.60 | 1 of 252 | 98.8 | 98.3 | 0.993 | 6 of 6 | 0 | 3 / 0 | - | - |
| 8 days, one unmetered load, line end 5% of the load | 4 | 100.00 | 0 of 252 | 100.0 | 100.0 | 1.000 | 6 of 6 | 0 | 2 / 0 | - | - |
| 8 days, one unmetered load, line end 10% of the load | 4 | 100.00 | 0 of 252 | 100.0 | 100.0 | 1.000 | 6 of 6 | 0 | 3 / 0 | - | - |

**Other methods on the readings of one probing day** (MAST accuracy, %; the day's orders chosen by the rule in the column; the reported DUAL tree is "both starts")

| identification | NOORD | RAND-H | RAND-F | EXC | PROP |
|---|---:|---:|---:|---:|---:|
| best of nine builders (chosen with the truth) | 16.1 | 16.8 | 16.8 | 16.7 | 16.6 |
| RG (tuned) | 36.7 | 39.3 | 39.7 | 39.2 | 39.6 |
| RNJ (tuned) | 45.2 | 47.8 | 46.5 | 46.1 | 49.0 |
| SB | 54.1 | 56.6 | 56.7 | 57.2 | 55.5 |
| PROP, one start | 97.9 | 98.9 | 98.8 | 98.9 | 99.4 |
| PROP, both starts | 97.9 | 98.9 | 99.0 | 98.9 | 99.5 |

**Another money value of the evidence**, PROP 5+1, adopted settings, all 96 cases. Less PROP's value: a quarter of PROP's value +0.20 points [+0.03, +0.46], -26% money (a gain shown); four times PROP's value +0.05 points [+0.00, +0.15], +16% money (no difference shown). PROP's value was fixed before these runs and is not tuned with them.

| data and method | trees | MAST accuracy, % | customers misplaced | complete paths, % | behind junctions, % | F1 | junction lines found | false lines | certified: correct / wrong | this less PROP's value, points [95%] | better / worse / equal | CNY settled a day |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| no orders | 96 | 97.93 | 124 of 5976 | 84.0 | 72.6 | 0.975 | 92 of 120 | 36 | 38 / 0 | -1.54 [-2.24, -0.92] | 2 / 31 / 63 | 0 |
| a quarter of PROP's value | 96 | 99.67 | 20 of 5976 | 96.0 | 93.0 | 0.995 | 112 of 120 | 8 | 64 / 0 | +0.20 [+0.03, +0.46] | 6 / 0 / 90 | 426 |
| PROP's value | 96 | 99.46 | 32 of 5976 | 94.0 | 89.5 | 0.993 | 108 of 120 | 13 | 63 / 0 (1 true lines not tested) | - | - | 575 |
| four times PROP's value | 96 | 99.51 | 29 of 5976 | 94.9 | 91.1 | 0.994 | 110 of 120 | 11 | 61 / 1 (1 true lines not tested) | +0.05 [+0.00, +0.15] | 3 / 1 / 92 | 667 |

The same with the earlier settings, microgrid cases

| data and method | trees | MAST accuracy, % | customers misplaced | complete paths, % | behind junctions, % | F1 | junction lines found | false lines | certified: correct / wrong |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| no orders | 48 | 96.65 | 100 of 2988 | 76.2 | 59.7 | 0.960 | 40 of 60 | 27 | 11 / 0 |
| a quarter of PROP's value | 48 | 99.56 | 13 of 2988 | 92.7 | 87.4 | 0.992 | 53 of 60 | 7 | 25 / 1 |
| PROP's value | 48 | 99.60 | 12 of 2988 | 91.6 | 85.2 | 0.992 | 52 of 60 | 8 | 28 / 0 |
| four times PROP's value | 48 | 99.56 | 13 of 2988 | 92.7 | 87.4 | 0.992 | 53 of 60 | 7 | 32 / 1 |

The unmetered loads were tested on 4 cases of seed 81 for each place and share: a small test. The table of other methods has the days of the earlier settings; the same reading on the days of the adopted settings is in `../cleanup/PLAN_AB.md` (part C). State: verified.

## Q6. What happens on real feeders?

Illustrative simulations on real feeder topologies and historical load profiles, not field tests. Three studies. RF1 has no microgrids, RF2 and RF3 have them, so their numbers are not put side by side.

### RF1. Seven screened feeders, ordinary days, no microgrids

**After 20 days PROP has 48.9% at the recorded load and 77.2% at three times the load** (the difference: +28.3 [+16.8, +39.7] points). PROP's mean is above SB's in 4 of 4 settings (x 1, 8 days: +11.8 [+3.8, +20.4]; x 1, 20 days: +17.7 [+5.7, +31.4]; x 3, 8 days: +25.3 [+14.6, +36.4]; x 3, 20 days: +22.6 [+13.6, +30.0]). The readings explain most of it: at x 1 they support only 52% of the true lines even after 20 days, at x 3 86%.

| load, days, method | MAST accuracy, % | complete paths, % | behind junctions, % | true lines found | false lines | support: true lines that the readings favour (needs the truth) | certified: correct / wrong |
|---|---:|---:|---:|---:|---:|---:|---:|
| x 1, 8 days: PROP | 40.5 | 10.5 | 3.9 | 15 of 66 | 13 | 44% | 0 / 0 |
| x 1, 8 days: SB | 28.7 | 7.3 | 0.0 | 9 of 66 | 3 |  | none made |
| x 1, 8 days: RNJ | 21.8 | 0.2 | 0.0 | 2 of 66 | 222 |  | none made |
| x 1, 8 days: RG | 19.5 | 4.4 | 0.0 | 0 of 66 | 82 |  | none made |
| x 1, 8 days: best of nine builders (chosen with the truth) | 15.6 | 0.2 | 0.0 | 5 of 66 | 518 |  | none made |
| x 1, 20 days: PROP | 48.9 | 22.5 | 20.0 | 22 of 66 | 11 | 52% | 2 / 0 |
| x 1, 20 days: SB | 31.2 | 7.3 | 0.0 | 9 of 66 | 8 |  | none made |
| x 1, 20 days: RNJ | 26.0 | 1.1 | 0.0 | 2 of 66 | 194 |  | none made |
| x 1, 20 days: RG | 18.1 | 3.5 | 0.0 | 0 of 66 | 81 |  | none made |
| x 1, 20 days: best of nine builders (chosen with the truth) | 16.4 | 0.2 | 0.0 | 8 of 66 | 461 |  | none made |
| x 3, 8 days: PROP | 71.2 | 49.0 | 52.4 | 38 of 66 | 15 | 77% | 11 / 0 |
| x 3, 8 days: SB | 45.9 | 13.7 | 8.8 | 21 of 66 | 14 |  | none made |
| x 3, 8 days: RNJ | 29.7 | 0.8 | 0.0 | 2 of 66 | 150 |  | none made |
| x 3, 8 days: RG | 19.9 | 5.8 | 0.0 | 2 of 66 | 55 |  | none made |
| x 3, 8 days: best of nine builders (chosen with the truth) | 18.2 | 0.4 | 0.0 | 9 of 66 | 391 |  | none made |
| x 3, 20 days: PROP | 77.2 | 48.5 | 49.6 | 41 of 66 | 14 | 86% | 12 / 0 |
| x 3, 20 days: SB | 54.6 | 19.7 | 14.0 | 29 of 66 | 13 |  | none made |
| x 3, 20 days: RNJ | 34.1 | 1.1 | 0.0 | 6 of 66 | 97 |  | none made |
| x 3, 20 days: RG | 21.7 | 4.7 | 0.0 | 2 of 66 | 47 |  | none made |
| x 3, 20 days: best of nine builders (chosen with the truth) | 18.9 | 0.6 | 0.0 | 2 of 66 | 324 |  | none made |

Means over a feeder's two draws first, then over the seven feeders; lines and certificates are sums over 14 trees.

| MAST accuracy | points [95%] | better / worse / equal |
|---|---:|---:|
| PROP less SB, x 1, 8 days | +11.8 [+3.8, +20.4] | 7 / 2 / 5 |
| PROP less SB, x 1, 20 days | +17.7 [+5.7, +31.4] | 11 / 1 / 2 |
| PROP less SB, x 3, 8 days | +25.3 [+14.6, +36.4] | 14 / 0 / 0 |
| PROP less SB, x 3, 20 days | +22.6 [+13.6, +30.0] | 12 / 1 / 1 |
| PROP, x 3 less x 1, 8 days | +30.7 [+15.4, +47.6] | 14 / 0 / 0 |
| PROP, x 3 less x 1, 20 days | +28.3 [+16.8, +39.7] | 13 / 0 / 1 |
| PROP, 20 less 8 days, x 1 | +8.4 [+2.5, +17.2] | 9 / 0 / 5 |
| PROP, 20 less 8 days, x 3 | +6.0 [-5.2, +14.8] | 9 / 2 / 3 |

### RF2. F101 and F34, four scenarios, one probing day at three loads

**PROP less the same day without orders: +3.4, +5.5 and +7.5 points at x 1, x 2 and x 3, larger at every step of the load.** It rests partly on single cases: without the best case of each load it is +1.9, +3.8 and +2.7. Two feeders, selected because the orders helped them; no interval is given.

| load | PROP 5+0, % | NOORD 5+1, % | PROP 5+1, % | **PROP less NOORD, points** | F101 | F34 | without the best case | better / worse / equal | certified, 5+0: correct / wrong | NOORD 5+1 | PROP 5+1 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| x 1 | 37.5 | 36.5 | 39.9 | +3.4 | +3.8 | +2.9 | +1.9 (without F101, scenario 2) | 4 / 0 / 4 | 0 / 0 | 0 / 0 | 0 / 0 |
| x 2 | 45.8 | 53.0 | 58.5 | +5.5 | +7.7 | +3.3 | +3.8 (without F101, scenario 2) | 5 / 2 / 1 | 9 / 0 | 10 / 0 | 12 / 0 |
| x 3 | 64.1 | 75.5 | 82.9 | +7.5 | +9.6 | +5.3 | +2.7 (without F101, scenario 0) | 5 / 1 / 2 | 12 / 0 | 12 / 0 | 12 / 0 |

Eight matched cases a load: the same network, customers, record, draws, starting tree, demand and noise in NOORD and PROP. The load scale also changes the size of the microgrids and the hour's cap: it is demand and flexibility together.

| case | 5+0, % | NOORD, % | PROP, % | PROP less NOORD | complete paths 5+0, % | NOORD | PROP | lines found / false, 5+0 | NOORD | PROP | certified 5+0 | NOORD | PROP | CNY settled | kWh delivered | searches stopped / all, 5+0 | NOORD | PROP |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| x 1 F101 scenario 0 | 28.2 | 23.1 | 25.6 | +2.6 | 3 | 3 | 3 | C / 0 | C / 1 | C / 2 | 0 / 0 | 0 / 0 | 0 / 0 | 159 | 82 | 4 / 18 | 9 / 32 | 8 / 37 |
| x 1 F101 scenario 1 | 28.2 | 28.2 | 28.2 | +0.0 | 3 | 3 | 3 | C / 0 | C / 0 | C / 0 | 0 / 0 | 0 / 0 | 0 / 0 | 191 | 81 | 4 / 22 | 6 / 32 | 6 / 32 |
| x 1 F101 scenario 2 | 28.2 | 30.8 | 43.6 | +12.8 | 3 | 3 | 3 | C / 0 | C / 1 | C / 1 | 0 / 0 | 0 / 0 | 0 / 0 | 206 | 84 | 1 / 10 | 6 / 27 | 5 / 32 |
| x 1 F101 scenario 3 | 28.2 | 28.2 | 28.2 | +0.0 | 3 | 3 | 3 | C / 0 | C / 0 | C / 0 | 0 / 0 | 0 / 0 | 0 / 0 | 204 | 83 | 6 / 20 | 8 / 29 | 6 / 26 |
| x 1 F34 scenario 0 | 47.5 | 42.6 | 47.5 | +4.9 | 0 | 0 | 0 | C / 3 | C / 3 | BC / 2 | 0 / 0 | 0 / 0 | 0 / 0 | 422 | 175 | 7 / 42 | 20 / 61 | 14 / 66 |
| x 1 F34 scenario 1 | 45.9 | 47.5 | 47.5 | +0.0 | 23 | 0 | 0 | ABC / 1 | BC / 2 | BC / 2 | 0 / 0 | 0 / 0 | 0 / 0 | 395 | 168 | 7 / 34 | 16 / 76 | 24 / 74 |
| x 1 F34 scenario 2 | 47.5 | 44.3 | 50.8 | +6.6 | 0 | 0 | 0 | C / 3 | C / 3 | BCE / 1 | 0 / 0 | 0 / 0 | 0 / 0 | 338 | 169 | 7 / 46 | 26 / 68 | 18 / 60 |
| x 1 F34 scenario 3 | 45.9 | 47.5 | 47.5 | +0.0 | 0 | 0 | 0 | C / 3 | BC / 2 | BC / 2 | 0 / 0 | 0 / 0 | 0 / 0 | 409 | 168 | 12 / 35 | 10 / 56 | 12 / 61 |
| x 2 F101 scenario 0 | 35.9 | 38.5 | 51.3 | +12.8 | 3 | 3 | 3 | C / 2 | C / 2 | BCD / 1 | 0 / 0 | 0 / 0 | 1 / 0 | 308 | 159 | 0 / 17 | 0 / 40 | 1 / 41 |
| x 2 F101 scenario 1 | 43.6 | 46.2 | 43.6 | -2.6 | 0 | 3 | 3 | C / 3 | C / 3 | CD / 2 | 1 / 0 | 1 / 0 | 1 / 0 | 379 | 167 | 0 / 24 | 1 / 44 | 1 / 56 |
| x 2 F101 scenario 2 | 28.2 | 28.2 | 46.2 | +17.9 | 3 | 3 | 3 | C / 3 | C / 3 | CD / 3 | 0 / 0 | 0 / 0 | 1 / 0 | 383 | 167 | 0 / 26 | 0 / 42 | 0 / 51 |
| x 2 F101 scenario 3 | 43.6 | 48.7 | 51.3 | +2.6 | 3 | 3 | 3 | C / 3 | CE / 2 | CDE / 1 | 1 / 0 | 1 / 0 | 1 / 0 | 388 | 169 | 0 / 22 | 3 / 48 | 1 / 39 |
| x 2 F34 scenario 0 | 62.3 | 62.3 | 75.4 | +13.1 | 46 | 46 | 46 | ABCE / 1 | ABCE / 1 | ABCE / 2 | 2 / 0 | 2 / 0 | 2 / 0 | 700 | 345 | 2 / 45 | 2 / 63 | 4 / 85 |
| x 2 F34 scenario 1 | 50.8 | 67.2 | 68.9 | +1.6 | 46 | 46 | 66 | ABCE / 0 | ABCE / 1 | ABCDE / 0 | 2 / 0 | 2 / 0 | 2 / 0 | 706 | 341 | 1 / 63 | 0 / 79 | 0 / 64 |
| x 2 F34 scenario 2 | 50.8 | 65.6 | 63.9 | -1.6 | 46 | 46 | 46 | ABCE / 0 | ABCE / 1 | ABCE / 1 | 1 / 0 | 2 / 0 | 2 / 0 | 744 | 343 | 0 / 47 | 1 / 61 | 4 / 72 |
| x 2 F34 scenario 3 | 50.8 | 67.2 | 67.2 | +0.0 | 46 | 46 | 46 | ABCE / 0 | ABCE / 1 | ABCE / 1 | 2 / 0 | 2 / 0 | 2 / 0 | 775 | 340 | 1 / 63 | 0 / 90 | 0 / 84 |
| x 3 F101 scenario 0 | 51.3 | 51.3 | 89.7 | +38.5 | 3 | 3 | 51 | BC / 2 | BCD / 1 | ABC / 2 | 1 / 0 | 1 / 0 | 1 / 0 | 450 | 248 | 0 / 24 | 2 / 47 | 0 / 38 |
| x 3 F101 scenario 1 | 48.7 | 92.3 | 92.3 | +0.0 | 3 | 51 | 51 | C / 3 | ACDE / 1 | ACDE / 1 | 1 / 0 | 1 / 0 | 1 / 0 | 555 | 252 | 0 / 20 | 0 / 38 | 0 / 39 |
| x 3 F101 scenario 2 | 89.7 | 87.2 | 89.7 | +2.6 | 3 | 3 | 3 | AC / 3 | AC / 3 | AC / 3 | 1 / 0 | 1 / 0 | 1 / 0 | 588 | 251 | 0 / 20 | 3 / 46 | 0 / 43 |
| x 3 F101 scenario 3 | 51.3 | 97.4 | 94.9 | -2.6 | 3 | 51 | 51 | CDE / 1 | ACDE / 1 | ACDE / 1 | 1 / 0 | 1 / 0 | 1 / 0 | 564 | 255 | 0 / 23 | 0 / 35 | 0 / 41 |
| x 3 F34 scenario 0 | 59.0 | 59.0 | 73.8 | +14.8 | 46 | 46 | 46 | ABCE / 1 | ABCE / 1 | ABCE / 2 | 2 / 0 | 2 / 0 | 2 / 0 | 1180 | 513 | 0 / 47 | 0 / 66 | 0 / 96 |
| x 3 F34 scenario 1 | 68.9 | 68.9 | 68.9 | +0.0 | 66 | 66 | 66 | ABCDE / 0 | ABCDE / 0 | ABCDE / 0 | 2 / 0 | 2 / 0 | 2 / 0 | 1004 | 499 | 0 / 69 | 0 / 61 | 0 / 51 |
| x 3 F34 scenario 2 | 77.0 | 73.8 | 77.0 | +3.3 | 46 | 46 | 46 | ABCE / 2 | ABCE / 2 | ABCE / 2 | 2 / 0 | 2 / 0 | 2 / 0 | 1019 | 506 | 0 / 45 | 0 / 74 | 0 / 79 |
| x 3 F34 scenario 3 | 67.2 | 73.8 | 77.0 | +3.3 | 46 | 66 | 66 | ABCE / 1 | ABCDE / 1 | ABCDE / 1 | 2 / 0 | 2 / 0 | 2 / 0 | 1038 | 447 | 0 / 42 | 0 / 87 | 0 / 71 |

**F101's long line A (38 customers) is found with orders and not without in 1 of 12 cases** (x 3 scenario 0). The day without orders finds it too, anew, in x 3 scenario 1 and x 3 scenario 3; the start after 5+0 has it in x 3 scenario 2; no run finds it at x 1 and x 2.

Support of every true line (H of the true tree without the line, less with it; needs the truth, is no certificate; below 0 the readings prefer the tree without it):

| case | PROP 5+0 | NOORD 5+1 | PROP 5+1 |
|---|---:|---:|---:|
| x 1 F101 scenario 0 | A -5.8 B -4.5 C +80.9 D -6.6 E -4.7 | A -5.6 B -2.6 C +90.6 D -6.6 E -4.9 | A -5.4 B -1.3 C +91.2 D -6.6 E -4.7 |
| x 1 F101 scenario 1 | A -6.3 B -4.2 C +71.8 D -3.6 E -2.0 | A -6.1 B -3.8 C +70.8 D -5.0 E -1.1 | A -6.0 B -3.4 C +71.5 D -4.1 E -0.9 |
| x 1 F101 scenario 2 | A -5.3 B -1.6 C +93.4 D -6.4 E -4.1 | A -5.2 B +0.4 C +102.5 D -6.4 E -4.2 | A -4.8 B +2.9 C +101.7 D -6.5 E -4.2 |
| x 1 F101 scenario 3 | A -5.2 B -5.0 C +71.3 D -3.3 E -1.9 | A -4.8 B -4.7 C +71.1 D -4.7 E -1.0 | A -4.5 B -4.2 C +73.1 D -5.4 E -0.8 |
| x 1 F34 scenario 0 | A +18.1 B +25.9 C +734.0 D -4.7 E +18.3 F -0.3 G -7.3 | A +31.6 B +27.6 C +882.2 D -5.3 E +19.2 F -3.1 G -7.5 | A +44.1 B +44.3 C +1046.5 D -6.2 E +28.3 F -3.7 G -7.5 |
| x 1 F34 scenario 1 | A +38.9 B +25.5 C +800.7 D -3.8 E +15.1 F -7.0 G -7.3 | A +55.4 B +34.9 C +992.9 D -2.1 E +20.1 F -6.9 G -7.4 | A +80.6 B +47.3 C +1175.2 D +0.1 E +30.3 F -6.8 G -7.4 |
| x 1 F34 scenario 2 | A +29.9 B +18.7 C +685.1 D -4.0 E +15.4 F -4.0 G -7.3 | A +40.3 B +25.3 C +849.0 D -4.9 E +16.1 F -5.4 G -7.5 | A +49.6 B +44.0 C +963.9 D -6.0 E +28.0 F -5.6 G -7.5 |
| x 1 F34 scenario 3 | A +30.4 B +29.9 C +774.4 D -3.6 E +16.0 F -6.8 G -7.1 | A +50.4 B +39.6 C +958.2 D -2.2 E +23.9 F -6.5 G -7.2 | A +68.0 B +48.4 C +1128.3 D -1.1 E +26.3 F -6.5 G -7.2 |
| x 2 F101 scenario 0 | A -2.8 B +10.9 C +370.1 D -1.4 E +3.4 | A -2.6 B +13.2 C +403.0 D -0.8 E +3.7 | A -2.7 B +18.4 C +424.1 D +11.6 E +3.5 |
| x 2 F101 scenario 1 | A -3.9 B +4.7 C +348.7 D +6.8 E +8.7 | A -3.1 B +8.2 C +365.3 D +4.8 E +10.5 | A -3.0 B +9.2 C +389.8 D +28.4 E +10.5 |
| x 2 F101 scenario 2 | A -2.6 B +7.2 C +396.4 D -3.2 E +4.6 | A -2.1 B +10.2 C +434.7 D -2.4 E +5.3 | A -1.8 B +10.2 C +456.0 D +16.6 E +6.1 |
| x 2 F101 scenario 3 | A -2.9 B +5.9 C +356.0 D +8.1 E +9.0 | A -2.3 B +9.1 C +365.9 D +6.2 E +10.8 | A -2.8 B +13.9 C +392.2 D +47.5 E +11.4 |
| x 2 F34 scenario 0 | A +139.6 B +153.7 C +3209.7 D -1.8 E +90.6 F +2.6 G -7.1 | A +195.4 B +183.4 C +3898.6 D -2.3 E +99.2 F -0.4 G -7.3 | A +221.7 B +231.4 C +3968.0 D +8.8 E +98.3 F +0.2 G -7.3 |
| x 2 F34 scenario 1 | A +177.7 B +155.9 C +3384.5 D +2.8 E +86.7 F -6.0 G -7.0 | A +246.6 B +204.9 C +4261.0 D +5.1 E +106.0 F -5.8 G -7.2 | A +295.6 B +247.9 C +4532.4 D +13.3 E +106.0 F -5.8 G -7.2 |
| x 2 F34 scenario 2 | A +148.1 B +144.5 C +3012.5 D -0.8 E +86.9 F -2.2 G -7.0 | A +211.3 B +186.6 C +3895.8 D -0.8 E +95.3 F -4.0 G -7.2 | A +248.1 B +219.0 C +3934.2 D +3.5 E +95.1 F -3.8 G -7.3 |
| x 2 F34 scenario 3 | A +171.6 B +149.1 C +3181.0 D +2.7 E +90.2 F -6.1 G -7.0 | A +247.5 B +196.9 C +4023.4 D +6.0 E +111.0 F -5.2 G -7.1 | A +284.2 B +234.5 C +4339.0 D +8.4 E +113.0 F -4.2 G -7.1 |
| x 3 F101 scenario 0 | A +0.3 B +21.2 C +828.4 D +10.2 E +16.9 | A +0.2 B +24.9 C +901.8 D +13.1 E +18.1 | A +1.1 B +31.5 C +905.5 D +11.8 E +18.3 |
| x 3 F101 scenario 1 | A -0.7 B +16.2 C +819.1 D +23.9 E +25.5 | A +0.9 B +22.1 C +866.5 D +22.1 E +29.0 | A +1.1 B +31.6 C +876.2 D +35.4 E +30.1 |
| x 3 F101 scenario 2 | A +1.3 B +18.2 C +897.8 D +5.3 E +19.3 | A +2.4 B +23.3 C +982.1 D +7.7 E +21.2 | A +2.3 B +36.7 C +990.0 D +12.0 E +21.2 |
| x 3 F101 scenario 3 | A +0.2 B +18.4 C +831.2 D +23.8 E +25.6 | A +1.6 B +24.5 C +860.6 D +22.6 E +28.8 | A +1.9 B +32.5 C +879.6 D +27.5 E +29.1 |
| x 3 F34 scenario 0 | A +362.9 B +363.6 C +7011.5 D +1.5 E +211.9 F +3.0 G -7.0 | A +488.1 B +435.5 C +8452.9 D +0.7 E +230.6 F +0.6 G -7.2 | A +567.8 B +499.8 C +8768.3 D +16.6 E +237.1 F +16.6 G -7.2 |
| x 3 F34 scenario 1 | A +403.8 B +336.5 C +6958.4 D +11.3 E +208.4 F -3.6 G -7.0 | A +553.7 B +443.5 C +8863.2 D +15.6 E +248.9 F -0.3 G -7.1 | A +650.3 B +512.1 C +9062.8 D +28.2 E +248.1 F -4.0 G -3.8 |
| x 3 F34 scenario 2 | A +363.3 B +354.0 C +6725.3 D +2.9 E +209.2 F +1.9 G -6.7 | A +516.2 B +450.2 C +8612.0 D +2.2 E +228.6 F -0.4 G -6.9 | A +592.4 B +516.1 C +8667.5 D +17.3 E +232.1 F +2.0 G -7.1 |
| x 3 F34 scenario 3 | A +419.3 B +339.6 C +6849.0 D +12.1 E +210.6 F -4.7 G -6.9 | A +577.2 B +442.4 C +8682.4 D +15.3 E +248.6 F -2.5 G -7.1 | A +627.2 B +516.6 C +8780.0 D +19.6 E +245.8 F +1.8 G -7.1 |

**Supporting evidence, kept in full:** F397 at x 1 and F95 at x 1 and x 3 (`../screened_feeders/RESULTS_RUNS.md`, `RESULTS_X3M.md`). With them the mean over the feeders is +1.2 points at x 1 (4 feeders) and +5.4 points at x 3 (3 feeders).

### RF3. F101 and F34, scenario 0, load x 3: several probing days

**F34 (the main probing case): 96.7% after five days with orders, 68.9% after the same days without** (without orders between 59 and 69% on all five days). With orders it finds line D from day 3 on (never without orders) and line F from day 2 on (never without orders). **F101 (complementary): 89.7% after one day with orders against 51.3%; the two stay apart.** With orders it finds line A from day 1 on (without orders from day 2), line D from day 2 on (never without orders) and line E from day 3 on (without orders from day 3). Two cases chosen because the orders helped there; one scenario.

**Cost and result, day by day** (summed over the probing days; NOORD costs nothing)

| feeder | days | CNY settled, summed | kWh delivered, summed | PROP: accuracy, % | true lines found | false lines | NOORD: accuracy, % | true lines found | false lines | PROP certified: correct / wrong | NOORD certified: correct / wrong |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| F101 | 5+0 | 0 | 0 | 51.3 | 2 (BC) | 2 | 51.3 | 2 (BC) | 2 | 1 / 0 | 1 / 0 |
| F101 | 5+1 | 450 | 248 | 89.7 | 3 (ABC) | 2 | 51.3 | 3 (BCD) | 1 | 1 / 0 | 1 / 0 |
| F101 | 5+2 | 953 | 479 | 92.3 | 3 (ACD) | 2 | 92.3 | 3 (ABC) | 2 | 1 / 0 | 1 / 0 |
| F101 | 5+3 | 1516 | 713 | 97.4 | 4 (ACDE) | 1 | 97.4 | 4 (ACDE) | 1 | 2 / 0 | 1 / 0 |
| F101 | 5+4 | 2027 | 939 | 97.4 | 4 (ACDE) | 1 | 92.3 | 3 (ACE) | 2 | 2 / 0 | 2 / 0 |
| F101 | 5+5 | 2556 | 1166 | 97.4 | 4 (ACDE) | 1 | 94.9 | 4 (ABCE) | 1 | 2 / 0 | 2 / 0 |
| F34 | 5+0 | 0 | 0 | 59.0 | 4 (ABCE) | 1 | 59.0 | 4 (ABCE) | 1 | 2 / 0 | 2 / 0 |
| F34 | 5+1 | 1180 | 513 | 73.8 | 4 (ABCE) | 2 | 59.0 | 4 (ABCE) | 1 | 2 / 0 | 2 / 0 |
| F34 | 5+2 | 2246 | 1001 | 78.7 | 5 (ABCEF) | 1 | 63.9 | 4 (ABCE) | 1 | 2 / 0 | 2 / 0 |
| F34 | 5+3 | 3239 | 1480 | 85.2 | 6 (ABCDEF) | 0 | 63.9 | 4 (ABCE) | 1 | 2 / 0 | 2 / 0 |
| F34 | 5+4 | 4307 | 1963 | 85.2 | 6 (ABCDEF) | 0 | 62.3 | 4 (ABCE) | 1 | 2 / 0 | 2 / 0 |
| F34 | 5+5 | 5372 | 2445 | 96.7 | 6 (ABCDEF) | 1 | 68.9 | 4 (ABCE) | 2 | 2 / 0 | 2 / 0 |

**The search by itself.** PROP on ordinary days has the readings of NOORD and another way of searching. Where their trees differ, the search made the difference, not the readings.

| feeder | days in all | PROP, ordinary days, % | NOORD, % | PROP with orders, % | ordinary against NOORD (score of the tree) | searches stopped / all, largest gap: ordinary | NOORD | PROP | H of the true tree less the found one (PROP) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| F101 | 5 | 51.3 | 51.3 | 51.3 | same | 0 / 24, 0.0 | 0 / 24, 0.0 | 0 / 24, 0.0 | +4.2 |
| F101 | 6 | 51.3 | 51.3 | 89.7 | same | 0 / 27, 0.0 | 2 / 47, 35.7 | 0 / 38, 0.0 | +3.4 |
| F101 | 7 | 92.3 | 92.3 | 92.3 | same | 0 / 20, 0.0 | 4 / 39, 45.3 | 0 / 35, 0.0 | +1.2 |
| F101 | 8 | 97.4 | 97.4 | 97.4 | same | 0 / 25, 0.0 | 2 / 43, 38.6 | 0 / 49, 0.0 | +0.8 |
| F101 | 9 | 92.3 | 92.3 | 97.4 | same | 0 / 14, 0.0 | 0 / 31, 0.0 | 0 / 27, 0.0 | +1.5 |
| F101 | 10 | 94.9 | 94.9 | 97.4 | same | 0 / 19, 0.0 | 0 / 32, 0.0 | 0 / 34, 0.0 | +0.1 |
| F34 | 5 | 59.0 | 59.0 | 59.0 | same | 0 / 47, 0.0 | 0 / 47, 0.0 | 0 / 47, 0.0 | +9.4 |
| F34 | 6 | 59.0 | 59.0 | 73.8 | same | 0 / 49, 0.0 | 0 / 66, 0.0 | 0 / 96, 0.0 | +9.4 |
| F34 | 7 | 63.9 | 63.9 | 78.7 | same | 0 / 42, 0.0 | 0 / 78, 0.0 | 0 / 97, 0.0 | +8.2 |
| F34 | 8 | 63.9 | 63.9 | 85.2 | same | 0 / 46, 0.0 | 0 / 59, 0.0 | 0 / 70, 0.0 | +7.4 |
| F34 | 9 | 62.3 | 62.3 | 85.2 | same | 0 / 56, 0.0 | 0 / 91, 0.0 | 0 / 49, 0.0 | +7.1 |
| F34 | 10 | 57.4 | 68.9 | 96.7 | 3.1 better by NOORD's | 0 / 44, 0.0 | 0 / 54, 0.0 | 0 / 64, 0.0 | +3.9 |

In every row the true tree does not score better than the found one, so a missing line is missing because the readings prefer another tree. Chains after ten ordinary days and all lengths to 20 days: `../screened_feeders/RESULTS_LONG.md`. State: verified.

**F34's other three scenarios** (study LONGS, load x 3; rules fixed before the runs: `../screened_feeders/PLAN_LONGS.md`)

**Scenarios 1 to 3 after three days with orders: +14.8, +9.8, +4.9 points against the same days without; mean +9.8. By the rule: the gain persists.** With scenario 0 (+21.3), which was chosen because the orders helped there, the mean of four is +12.7. Four related scenarios of one feeder: no interval and no test.

**The gain is a more complete line F, not one more exact line.** Every false line in these runs is a true line with some customers left out; none holds a wrong customer. At 5+3 the trees with orders hold 10, 10, 9 of F's 11 customers, those without 0, 7, 5. MAST counts them; the strict measures do not: PROP finds 5, 4, 4 true lines, NOORD 5, 4, 5; the means of complete paths and F1 change by -6.6 points and -0.073. In scenario 1 part of the difference can be the search: PROP's tree scores 1.37 better on NOORD's own readings than NOORD's tree. With the better tree in both arms the mean is +4.9 (calculated after the results).

| scenario | days | NOORD: accuracy, % | NOORD: true paths, % | NOORD: true lines found | NOORD: false lines | NOORD: certified: correct / wrong | NOORD: searches stopped / all, largest gap | PROP: accuracy, % | PROP: true paths, % | PROP: true lines found | PROP: false lines | PROP: certified: correct / wrong | PROP: searches stopped / all, largest gap | **PROP less NOORD, points** | CNY settled, summed | kWh delivered, summed |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 5+0 | 68.9 | 66 | 5 (ABCDE) | 0 | 2 / 0 | 0 / 69, 0.0 | 68.9 | 66 | 5 (ABCDE) | 0 | 2 / 0 | 0 / 69, 0.0 | +0.0 | 0 | 0 |
| 1 | 5+1 | 68.9 | 66 | 5 (ABCDE) | 0 | 2 / 0 | 0 / 61, 0.0 | 68.9 | 66 | 5 (ABCDE) | 0 | 2 / 0 | 0 / 51, 0.0 | +0.0 | 1004 | 499 |
| 1 | 5+2 | 68.9 | 66 | 5 (ABCDE) | 0 | 1 / 0 | 0 / 60, 0.0 | 68.9 | 66 | 5 (ABCDE) | 0 | 2 / 0 | 1 / 79, 299.2 | +0.0 | 2019 | 978 |
| 1 | 5+3 | 68.9 | 66 | 5 (ABCDE) | 0 | 2 / 0 | 0 / 63, 0.0 | 83.6 | 66 | 5 (ABCDE) | 1 | 2 / 0 | 0 / 81, 0.0 | +14.8 | 3170 | 1449 |
| 2 | 5+0 | 77.0 | 46 | 4 (ABCE) | 2 | 2 / 0 | 0 / 45, 0.0 | 77.0 | 46 | 4 (ABCE) | 2 | 2 / 0 | 0 / 45, 0.0 | +0.0 | 0 | 0 |
| 2 | 5+1 | 73.8 | 46 | 4 (ABCE) | 2 | 2 / 0 | 0 / 74, 0.0 | 77.0 | 46 | 4 (ABCE) | 2 | 2 / 0 | 0 / 79, 0.0 | +3.3 | 1019 | 506 |
| 2 | 5+2 | 75.4 | 46 | 4 (ABCE) | 2 | 2 / 0 | 3 / 80, 284.4 | 80.3 | 46 | 4 (ABCE) | 2 | 2 / 0 | 4 / 92, 204.4 | +4.9 | 2118 | 991 |
| 2 | 5+3 | 72.1 | 46 | 4 (ABCE) | 2 | 2 / 0 | 1 / 69, 292.4 | 82.0 | 46 | 4 (ABCE) | 2 | 2 / 0 | 0 / 66, 0.0 | +9.8 | 3228 | 1486 |
| 3 | 5+0 | 67.2 | 46 | 4 (ABCE) | 1 | 2 / 0 | 0 / 42, 0.0 | 67.2 | 46 | 4 (ABCE) | 1 | 2 / 0 | 0 / 42, 0.0 | +0.0 | 0 | 0 |
| 3 | 5+1 | 73.8 | 66 | 5 (ABCDE) | 1 | 2 / 0 | 0 / 87, 0.0 | 77.0 | 66 | 5 (ABCDE) | 1 | 2 / 0 | 0 / 71, 0.0 | +3.3 | 1038 | 447 |
| 3 | 5+2 | 78.7 | 66 | 5 (ABCDE) | 1 | 2 / 0 | 0 / 68, 0.0 | 78.7 | 66 | 5 (ABCDE) | 1 | 2 / 0 | 1 / 86, 295.5 | +0.0 | 2184 | 932 |
| 3 | 5+3 | 75.4 | 66 | 5 (ABCDE) | 1 | 2 / 0 | 0 / 71, 0.0 | 80.3 | 46 | 4 (ABCE) | 2 | 2 / 0 | 0 / 83, 0.0 | +4.9 | 3304 | 1402 |
| 0 | 5+0 | 59.0 | 46 | 4 (ABCE) | 1 | 2 / 0 | 0 / 47, 0.0 | 59.0 | 46 | 4 (ABCE) | 1 | 2 / 0 | 0 / 47, 0.0 | +0.0 | 0 | 0 |
| 0 | 5+1 | 59.0 | 46 | 4 (ABCE) | 1 | 2 / 0 | 0 / 66, 0.0 | 73.8 | 46 | 4 (ABCE) | 2 | 2 / 0 | 0 / 96, 0.0 | +14.8 | 1180 | 513 |
| 0 | 5+2 | 63.9 | 46 | 4 (ABCE) | 1 | 2 / 0 | 0 / 78, 0.0 | 78.7 | 64 | 5 (ABCEF) | 1 | 2 / 0 | 0 / 97, 0.0 | +14.8 | 2246 | 1001 |
| 0 | 5+3 | 63.9 | 46 | 4 (ABCE) | 1 | 2 / 0 | 0 / 59, 0.0 | 85.2 | 84 | 6 (ABCDEF) | 0 | 2 / 0 | 0 / 70, 0.0 | +21.3 | 3239 | 1480 |

Support of each line, the check of the search and the cost by day: `../screened_feeders/RESULTS_LONGS.md`; figures 6 and 7. State: verified.
