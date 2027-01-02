# P0 completed: tables over seven values of the evidence (M cases)

Made by p0_more.py from stored days. The text is in P0_REPORT.md, section 5.

## 1. Money after the day's last new leader (48 M cases)

| V, CNY | settled, CNY a day | days without a new leader | hour of the last new leader, mean | money after it, % [95%] | before it, CNY a day | after it, CNY a day | open questions when it came | at the end of the day | days whose reported tree is not the last leader | customers placed right by that change, net | misplaced: last leader | misplaced: reported tree |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 312.5 | 181 | 10 | 4.9 | 36 [28, 45] | 115 | 65 | 5.6 | 2.6 | 11 of 48 | +27 | 42 | 15 |
| 625 | 228 | 9 | 5.7 | 35 [26, 46] | 149 | 79 | 5.1 | 2.5 | 8 of 48 | +18 | 38 | 20 |
| 1250 | 322 | 10 | 5.1 | 57 [45, 68] | 139 | 183 | 5.5 | 2.2 | 9 of 48 | +26 | 45 | 19 |
| 2500 | 408 | 9 | 5.7 | 59 [50, 69] | 167 | 240 | 4.9 | 2.2 | 11 of 48 | +31 | 42 | 11 |
| 5000 | 467 | 9 | 5.8 | 62 [54, 73] | 175 | 292 | 4.8 | 2.0 | 9 of 48 | +18 | 29 | 11 |
| 20000 | 560 | 9 | 5.8 | 67 [59, 76] | 185 | 375 | 4.9 | 2.1 | 12 of 48 | +24 | 39 | 15 |
| 80000 | 609 | 9 | 6.6 | 67 [57, 76] | 203 | 406 | 4.6 | 2.2 | 10 of 48 | +18 | 31 | 13 |

A day without a new leader counts as 'after' from its first hour. The leader is the tree that the questions are about; the reported tree is DUAL's, from all readings of the day, so what is bought after the last new leader can still change it.

## 2. Evidence expected and seen (H a day; counted up to what each question needs, with kappa)

| V, CNY | before the last new leader: expected | seen | seen / expected, % [95%] | after it, days whose reported tree is exact: expected | seen | seen / expected, % [95%] | after it, days whose reported tree has an error: expected | seen | seen / expected, % [95%] | whole day: seen / expected, % [95%] |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 312.5 | 19.9 | -2.7 | -13 [-27, -4] | 4.0 | 2.6 | 65 [42, 91] | 2.5 | 0.6 | 24 [9, 52] | 2 [-7, 11] |
| 625 | 21.2 | -2.6 | -12 [-25, -1] | 3.7 | 2.4 | 64 [40, 90] | 2.1 | 0.7 | 34 [8, 69] | 2 [-8, 12] |
| 1250 | 20.0 | -2.5 | -12 [-26, -2] | 5.3 | 2.9 | 56 [41, 72] | 2.1 | 1.2 | 57 [27, 106] | 6 [-4, 15] |
| 2500 | 20.8 | -2.3 | -11 [-25, 1] | 4.9 | 3.1 | 63 [44, 84] | 2.2 | 0.6 | 28 [-4, 78] | 5 [-3, 15] |
| 5000 | 20.9 | -2.5 | -12 [-25, -0] | 4.7 | 3.8 | 81 [61, 102] | 2.3 | 0.7 | 31 [2, 88] | 7 [-2, 17] |
| 20000 | 20.5 | -2.0 | -10 [-23, 2] | 4.4 | 3.5 | 79 [58, 101] | 2.6 | 0.7 | 27 [-4, 65] | 8 [-1, 19] |
| 80000 | 21.6 | -1.6 | -8 [-20, 4] | 4.5 | 3.3 | 74 [52, 95] | 1.8 | 0.5 | 28 [-18, 62] | 8 [-1, 18] |

Hour by hour, after the last new leader on days with an exact tree: seen / expected (hours), by the size of what was expected.

| V, CNY | hours | up to 0.5 H | 0.5 to 2 | 2 to 5 | above 5 | correlation over the hours |
|---|---:|---:|---:|---:|---:|---:|
| 312.5 | 193 | 0.59 (89) | 0.74 (87) | 0.87 (12) | 0.37 (4) | 0.47 |
| 625 | 209 | 0.71 (129) | 0.77 (62) | 0.86 (10) | 0.36 (7) | 0.35 |
| 1250 | 400 | 0.53 (292) | 0.66 (85) | 0.88 (13) | 0.29 (6) | 0.37 |
| 2500 | 445 | 0.82 (334) | 0.68 (89) | 0.73 (15) | 0.21 (5) | 0.28 |
| 5000 | 499 | 1.00 (391) | 0.86 (86) | 0.67 (10) | 0.46 (5) | 0.37 |
| 20000 | 562 | 0.97 (447) | 0.90 (79) | 0.75 (9) | 0.41 (6) | 0.39 |
| 80000 | 581 | 0.99 (459) | 0.79 (83) | 0.61 (10) | 0.40 (6) | 0.39 |

## 3. The six cases, at the values that now exist

Misplaced customers (CNY settled; H of the reported tree less the true tree's on the day's own readings: below 0, the readings prefer the wrong tree; 0: the tree is exact).

| case | NOORD | V = 312.5 | V = 625 | V = 1250 | V = 2500 | V = 5000 | V = 20000 | V = 80000 | RAND-H 1 to 5 at V = 20000's money |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| M0_0_s83 | 2 | 2 (25; -2.7) | 2 (59; -0.4) | 2 (111; +0.2) | 0 (315; 0) | 0 (601; 0) | 2 (159; -3.3) | 2 (410; -0.9) | 2 0 2 2 0 |
| M1_1_s83 | 1 | 1 (90; -1.0) | 1 (173; -1.6) | 0 (309; 0) | 0 (570; 0) | 0 (518; 0) | 1 (606; -0.8) | 1 (617; -0.5) | 1 1 0 0 1 |
| M2s_1_s81 | 1 | 0 (164; 0) | 0 (141; 0) | 0 (373; 0) | 0 (235; 0) | 0 (613; 0) | 1 (724; -1.5) | 1 (746; -1.5) | 0 0 0 0 1 |

In these three cases the four new values leave 5 of 12 days with an error (3, 3, 2, 0 misplaced at V = 312.5, 625, 1250, 2500); V = 5000 left 0 and V = 20000 4.

Every M case in which a value does better or worse than V = 20000:

| V, CNY | better | worse | the better cases | the worse cases | customers, net | net without the three cases |
|---|---:|---:|---:|---:|---:|---:|
| 312.5 | 2 | 2 | M2p_0_s86 M2s_1_s81 | M1_1_s85 M2p_0_s81 | +0 | -1 |
| 625 | 1 | 3 | M2s_1_s81 | M1_1_s85 M2p_1_s81 M2p_1_s85 | -5 | -6 |
| 1250 | 2 | 3 | M1_1_s83 M2s_1_s81 | M1_1_s85 M2p_0_s86 M2p_1_s85 | -4 | -6 |
| 2500 | 3 | 0 | M0_0_s83 M1_1_s83 M2s_1_s81 | - | +4 | +0 |
| 5000 | 3 | 0 | M0_0_s83 M1_1_s83 M2s_1_s81 | - | +4 | +0 |
| 80000 | 1 | 0 | M1_0_s85 | - | +2 | +2 |

Misplaced customers in the 9 of 48 cases in which the seven settings do not all agree; the last column counts the steps from one value to the next that change the result:

| case | 312.5 | 625 | 1250 | 2500 | 5000 | 20000 | 80000 | changes in 6 steps |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| M0_0_s83 | 2 | 2 | 2 | 0 | 0 | 2 | 2 | 2 |
| M1_0_s85 | 2 | 2 | 2 | 2 | 2 | 2 | 0 | 1 |
| M1_1_s83 | 1 | 1 | 0 | 0 | 0 | 1 | 1 | 2 |
| M1_1_s85 | 4 | 4 | 4 | 1 | 1 | 1 | 1 | 1 |
| M2p_0_s81 | 1 | 0 | 0 | 0 | 0 | 0 | 0 | 1 |
| M2p_0_s86 | 0 | 3 | 4 | 3 | 3 | 3 | 3 | 3 |
| M2p_1_s81 | 0 | 1 | 0 | 0 | 0 | 0 | 0 | 2 |
| M2p_1_s85 | 0 | 2 | 2 | 0 | 0 | 0 | 0 | 2 |
| M2s_1_s81 | 0 | 0 | 0 | 0 | 0 | 1 | 1 | 1 |
