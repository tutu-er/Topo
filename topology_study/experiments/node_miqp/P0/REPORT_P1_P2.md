# P0 corrections: P1 and P2 report (2026-12-17)

Code d4dcee6 (VAL0 with the two P0 fixes); seeds 81-86; development cases only, seeds 93-94 untouched; nothing adopted.

## Summary

- **Participants check passed on all 48 corrected M days** (P1 gate, then each P2 group): 3,008 orders, all at microgrids
  within their batteries' power, none at a plain home (before the fix 4,249 orders, 1,646 at homes without a battery).
- **MAST 99.4% (2970 / 2988)** on the 48 corrected M days at 5 + 1 (before the fix 98.6%; 6 + 0 96.6%; 5 + 0 92.3%;
  best builder at 6 + 0, chosen with the truth, 15.4%; SB at 6 + 0, seeds 84-86, 52.1%).
  Against 6 + 0: +83 meters, 28 better / 0 worse / 20 equal. Against the days before the fix: +24, 10 better / 4 worse.
- Exact trees 39 / 48 (before 35; 6 + 0 18); cabinet lines 54 / 60 (52; 43); false lines 9 (9; 24); right paths 93.8%,
  behind cabinets 90.0%; certified cabinet lines 35, wrong 0 (rows' check).
- Procurement: 26,616 CNY in all, 554 a day (before the fix 28,243, 588 a day); 869 microgrid uses (750); 11,117 kWh
  (11,557); 45.0 minutes a day mean (52.0).
- **Day ends re-evaluated on the corrected M days** (B = VAL0, B3, R4-C, R4-W; all 48 reproduced, checks (a)-(d)):
  B 99.4%, B3 99.4% (+1), R4-C 98.5% (-27; 3 worse), **R4-W 99.6% (+7; 2 better, 0 worse)**. Pooled with the 48 valid A
  days (96): B 99.0%, B3 99.1% (+1), R4-C 98.6% (-28), R4-W 99.2% (+9; 3 better, 0 worse); wrong certificates 0 in
  every arm (full check). The recorded rules give the same answers as before the fix: B3 better than B; R4-W
  comparable to B3 with net >= 0 (+8), so **R4-W recommended** by the recorded rule; R4-C not comparable.
- **M0_0 s84** (the one case where the corrected day lost meters, 55 -> 49): the end climb added a false root line to the
  leader and rule B kept T_L (H 4020.197) over the exact T_N (4024.359; 4.16 < m). No solve was stopped. R4-W ends with
  55 (its priced climb removes the line); B3 and R4-C keep 49.
- Solver: day ends' node MIQPs in R4-W's climbs 362 proved / 23 stopped (pooled), no MAST difference from B rests on a
  stopped climb solve; 6 of R4-C's 9 differences from B rest on stopped climb solves. The days' own solves: see below.

## The 48 corrected M days

MAST accuracy = meters kept in the root-preserving MAST with the truth / meters (M = microgrid PCCs; pooled). 'better / worse / equal' against the reference named in each table, case by case; p (worse) is the one-sided sign test that the row is worse. The A days are not rerun (unchanged by the fix).


### Against VAL0 5 + 0 (start)

| arm | cases | MAST acc. A / M / all % | net kept meters | better / worse / equal | p (worse) | exact trees | right paths % | behind cabinets % | cabinet lines found / all | false lines | certified | wrong cert. (rows) | wrong cert. (full) | minutes mean / max | search-stopped trees |
| --- | ---: | --- | ---: | --- | ---: | ---: | ---: | ---: | --- | ---: | ---: | ---: | --- | --- | ---: |
| VAL0 5 + 0 (start) | 48 | - / 92.3 / 92.3 | - | - | - | 7 | 67.2 | 47.6 | 34 / 60 | 48 | 4 | 0 | - | 39.5 / 173.2 | 28 |
| VAL0 6 + 0 | 48 | - / 96.6 / 96.6 | +130 | 28 / 5 / 15 | 1 | 18 | 78.0 | 64.3 | 43 / 60 | 24 | 9 | 0 | - | 21.0 / 50.8 | 23 |
| best builder 6 + 0 (chosen with the truth) | 48 | - / 15.4 / 15.4 | -2297 | 0 / 48 / 0 | 3.55e-15 | 0 | 0.3 | 0.0 | 0 / 60 | 1998 | N/A | 0 | - | 0.0 / 0.0 | 0 |
| SB 6 + 0 (84-86) | 24 | - / 52.1 / 52.1 | -576 | 2 / 19 / 3 | 0.000111 | 3 | 39.6 | 0.0 | 0 / 30 | 10 | N/A | 0 | - | 5.4 / 10.6 | 0 |
| VAL0 5 + 1, before the fix | 48 | - / 98.6 / 98.6 | +189 | 37 / 2 / 9 | 1 | 35 | 90.6 | 83.7 | 52 / 60 | 9 | 20 | 0 | - | 52.0 / 126.1 | 10 |
| **VAL0 5 + 1, corrected** | 48 | - / 99.4 / 99.4 | +213 | 39 / 1 / 8 | 1 | 39 | 93.8 | 90.0 | 54 / 60 | 9 | 35 | 0 | - | 45.0 / 120.9 | 9 |

### Against VAL0 6 + 0

| arm | cases | MAST acc. A / M / all % | net kept meters | better / worse / equal | p (worse) | exact trees | right paths % | behind cabinets % | cabinet lines found / all | false lines | certified | wrong cert. (rows) | wrong cert. (full) | minutes mean / max | search-stopped trees |
| --- | ---: | --- | ---: | --- | ---: | ---: | ---: | ---: | --- | ---: | ---: | ---: | --- | --- | ---: |
| VAL0 5 + 0 (start) | 48 | - / 92.3 / 92.3 | -130 | 5 / 28 / 15 | 3.31e-05 | 7 | 67.2 | 47.6 | 34 / 60 | 48 | 4 | 0 | - | 39.5 / 173.2 | 28 |
| VAL0 6 + 0 | 48 | - / 96.6 / 96.6 | - | - | - | 18 | 78.0 | 64.3 | 43 / 60 | 24 | 9 | 0 | - | 21.0 / 50.8 | 23 |
| best builder 6 + 0 (chosen with the truth) | 48 | - / 15.4 / 15.4 | -2427 | 0 / 48 / 0 | 3.55e-15 | 0 | 0.3 | 0.0 | 0 / 60 | 1998 | N/A | 0 | - | 0.0 / 0.0 | 0 |
| SB 6 + 0 (84-86) | 24 | - / 52.1 / 52.1 | -650 | 1 / 21 / 2 | 5.48e-06 | 3 | 39.6 | 0.0 | 0 / 30 | 10 | N/A | 0 | - | 5.4 / 10.6 | 0 |
| VAL0 5 + 1, before the fix | 48 | - / 98.6 / 98.6 | +59 | 23 / 1 / 24 | 1 | 35 | 90.6 | 83.7 | 52 / 60 | 9 | 20 | 0 | - | 52.0 / 126.1 | 10 |
| **VAL0 5 + 1, corrected** | 48 | - / 99.4 / 99.4 | +83 | 28 / 0 / 20 | 1 | 39 | 93.8 | 90.0 | 54 / 60 | 9 | 35 | 0 | - | 45.0 / 120.9 | 9 |

### Against VAL0 5 + 1, before the fix

| arm | cases | MAST acc. A / M / all % | net kept meters | better / worse / equal | p (worse) | exact trees | right paths % | behind cabinets % | cabinet lines found / all | false lines | certified | wrong cert. (rows) | wrong cert. (full) | minutes mean / max | search-stopped trees |
| --- | ---: | --- | ---: | --- | ---: | ---: | ---: | ---: | --- | ---: | ---: | ---: | --- | --- | ---: |
| VAL0 5 + 0 (start) | 48 | - / 92.3 / 92.3 | -189 | 2 / 37 / 9 | 1.42e-09 | 7 | 67.2 | 47.6 | 34 / 60 | 48 | 4 | 0 | - | 39.5 / 173.2 | 28 |
| VAL0 6 + 0 | 48 | - / 96.6 / 96.6 | -59 | 1 / 23 / 24 | 1.49e-06 | 18 | 78.0 | 64.3 | 43 / 60 | 24 | 9 | 0 | - | 21.0 / 50.8 | 23 |
| best builder 6 + 0 (chosen with the truth) | 48 | - / 15.4 / 15.4 | -2486 | 0 / 48 / 0 | 3.55e-15 | 0 | 0.3 | 0.0 | 0 / 60 | 1998 | N/A | 0 | - | 0.0 / 0.0 | 0 |
| SB 6 + 0 (84-86) | 24 | - / 52.1 / 52.1 | -689 | 0 / 21 / 3 | 4.77e-07 | 3 | 39.6 | 0.0 | 0 / 30 | 10 | N/A | 0 | - | 5.4 / 10.6 | 0 |
| VAL0 5 + 1, before the fix | 48 | - / 98.6 / 98.6 | - | - | - | 35 | 90.6 | 83.7 | 52 / 60 | 9 | 20 | 0 | - | 52.0 / 126.1 | 10 |
| **VAL0 5 + 1, corrected** | 48 | - / 99.4 / 99.4 | +24 | 10 / 4 / 34 | 0.971 | 39 | 93.8 | 90.0 | 54 / 60 | 9 | 35 | 0 | - | 45.0 / 120.9 | 9 |

### Case by case (kept meters / meters; orders: all / at plain homes; microgrids used / all; CNY a day)

| case | meters | 5 + 0 | 6 + 0 | 5 + 1 before | 5 + 1 corrected | before: orders / plain / used | corrected: orders / plain / used | CNY before / corrected |
| --- | ---: | ---: | ---: | ---: | ---: | --- | --- | --- |
| M0_0 s81 | 55 | 53 | 55 | 55 | **55** | 81 / 7 / 10 of 35 | 66 / 0 / 15 of 35 | 535 / 451 |
| M0_1 s81 | 55 | 55 | 55 | 55 | **55** | 67 / 23 / 18 of 34 | 70 / 0 / 17 of 34 | 392 / 401 |
| M1_0 s81 | 52 | 43 | 48 | 49 | **52** | 74 / 47 / 15 of 29 | 53 / 0 / 13 of 29 | 528 / 496 |
| M1_1 s81 | 52 | 52 | 52 | 52 | **52** | 97 / 48 / 17 of 30 | 55 / 0 / 15 of 30 | 361 / 405 |
| M2p_0 s81 | 74 | 73 | 73 | 74 | **74** | 125 / 69 / 20 of 38 | 78 / 0 / 24 of 38 | 821 / 733 |
| M2p_1 s81 | 74 | 48 | 67 | 74 | **74** | 120 / 43 / 16 of 46 | 74 / 0 / 20 of 46 | 817 / 784 |
| M2s_0 s81 | 68 | 64 | 66 | 68 | **68** | 102 / 69 / 20 of 33 | 77 / 0 / 19 of 33 | 752 / 735 |
| M2s_1 s81 | 68 | 67 | 67 | 68 | **68** | 62 / 27 / 18 of 44 | 82 / 0 / 13 of 44 | 384 / 642 |
| M0_0 s82 | 55 | 45 | 55 | 55 | **55** | 73 / 19 / 14 of 33 | 55 / 0 / 15 of 33 | 458 / 555 |
| M0_1 s82 | 55 | 54 | 55 | 55 | **55** | 64 / 14 / 19 of 33 | 55 / 0 / 24 of 33 | 274 / 300 |
| M1_0 s82 | 52 | 45 | 49 | 52 | **52** | 96 / 39 / 15 of 27 | 66 / 0 / 16 of 27 | 594 / 608 |
| M1_1 s82 | 52 | 50 | 50 | 52 | **52** | 91 / 34 / 15 of 35 | 59 / 0 / 20 of 35 | 593 / 403 |
| M2p_0 s82 | 74 | 72 | 74 | 74 | **74** | 105 / 34 / 13 of 37 | 43 / 0 / 11 of 37 | 574 / 487 |
| M2p_1 s82 | 74 | 70 | 74 | 74 | **74** | 111 / 71 / 18 of 42 | 75 / 0 / 21 of 42 | 722 / 606 |
| M2s_0 s82 | 68 | 66 | 68 | 68 | **68** | 111 / 52 / 15 of 44 | 55 / 0 / 22 of 44 | 745 / 501 |
| M2s_1 s82 | 68 | 67 | 67 | 68 | **68** | 115 / 47 / 18 of 40 | 43 / 0 / 16 of 40 | 738 / 402 |
| M0_0 s83 | 55 | 51 | 53 | 55 | **55** | 72 / 25 / 22 of 31 | 49 / 0 / 16 of 31 | 521 / 499 |
| M0_1 s83 | 55 | 53 | 54 | 55 | **54** | 54 / 26 / 14 of 33 | 40 / 0 / 12 of 33 | 365 / 360 |
| M1_0 s83 | 52 | 52 | 52 | 52 | **52** | 97 / 67 / 8 of 34 | 74 / 0 / 16 of 34 | 662 / 711 |
| M1_1 s83 | 52 | 52 | 51 | 51 | **52** | 72 / 29 / 6 of 28 | 60 / 0 / 10 of 28 | 536 / 530 |
| M2p_0 s83 | 74 | 68 | 67 | 74 | **73** | 121 / 59 / 21 of 47 | 89 / 0 / 17 of 47 | 813 / 753 |
| M2p_1 s83 | 74 | 66 | 70 | 62 | **74** | 98 / 5 / 21 of 49 | 73 / 0 / 26 of 49 | 738 / 815 |
| M2s_0 s83 | 68 | 68 | 68 | 68 | **68** | 91 / 38 / 26 of 45 | 46 / 0 / 23 of 45 | 682 / 521 |
| M2s_1 s83 | 68 | 68 | 68 | 68 | **68** | 96 / 41 / 25 of 38 | 73 / 0 / 20 of 38 | 711 / 771 |
| M0_0 s84 | 55 | 55 | 46 | 55 | **49** | 96 / 51 / 12 of 33 | 74 / 0 / 20 of 33 | 641 / 650 |
| M0_1 s84 | 55 | 53 | 55 | 55 | **55** | 83 / 16 / 16 of 36 | 70 / 0 / 30 of 36 | 399 / 501 |
| M1_0 s84 | 52 | 48 | 48 | 52 | **51** | 72 / 21 / 9 of 34 | 70 / 0 / 13 of 34 | 570 / 562 |
| M1_1 s84 | 52 | 50 | 52 | 52 | **52** | 56 / 29 / 13 of 30 | 34 / 0 / 17 of 30 | 318 / 256 |
| M2p_0 s84 | 74 | 66 | 67 | 71 | **74** | 98 / 40 / 14 of 41 | 75 / 0 / 30 of 41 | 816 / 632 |
| M2p_1 s84 | 74 | 29 | 66 | 68 | **72** | 96 / 35 / 18 of 45 | 73 / 0 / 19 of 45 | 740 / 741 |
| M2s_0 s84 | 68 | 66 | 68 | 68 | **68** | 109 / 39 / 14 of 44 | 27 / 0 / 18 of 44 | 590 / 262 |
| M2s_1 s84 | 68 | 64 | 66 | 66 | **68** | 120 / 66 / 15 of 33 | 105 / 0 / 20 of 33 | 699 / 679 |
| M0_0 s85 | 55 | 54 | 55 | 55 | **55** | 60 / 2 / 7 of 30 | 55 / 0 / 8 of 30 | 440 / 378 |
| M0_1 s85 | 55 | 52 | 52 | 55 | **55** | 95 / 13 / 9 of 35 | 71 / 0 / 18 of 35 | 595 / 632 |
| M1_0 s85 | 52 | 35 | 48 | 52 | **52** | 73 / 32 / 11 of 35 | 50 / 0 / 20 of 35 | 474 / 489 |
| M1_1 s85 | 52 | 48 | 48 | 48 | **51** | 72 / 16 / 11 of 29 | 58 / 0 / 19 of 29 | 511 / 516 |
| M2p_0 s85 | 74 | 73 | 73 | 73 | **73** | 102 / 25 / 23 of 47 | 91 / 0 / 26 of 47 | 833 / 945 |
| M2p_1 s85 | 74 | 70 | 67 | 72 | **74** | 116 / 52 / 20 of 49 | 73 / 0 / 20 of 49 | 625 / 612 |
| M2s_0 s85 | 68 | 64 | 66 | 66 | **68** | 97 / 18 / 20 of 41 | 76 / 0 / 25 of 41 | 824 / 819 |
| M2s_1 s85 | 68 | 66 | 66 | 68 | **68** | 71 / 44 / 17 of 36 | 43 / 0 / 17 of 36 | 387 / 266 |
| M0_0 s86 | 55 | 53 | 55 | 55 | **55** | 61 / 12 / 19 of 34 | 47 / 0 / 14 of 34 | 248 / 462 |
| M0_1 s86 | 55 | 54 | 54 | 55 | **55** | 18 / 12 / 11 of 33 | 40 / 0 / 12 of 33 | 99 / 251 |
| M1_0 s86 | 52 | 47 | 52 | 52 | **52** | 72 / 32 / 11 of 27 | 62 / 0 / 14 of 27 | 528 / 513 |
| M1_1 s86 | 52 | 49 | 52 | 52 | **52** | 75 / 41 / 12 of 30 | 50 / 0 / 15 of 30 | 529 / 529 |
| M2p_0 s86 | 74 | 71 | 69 | 71 | **71** | 96 / 23 / 5 of 48 | 23 / 0 / 11 of 48 | 749 / 197 |
| M2p_1 s86 | 74 | 64 | 73 | 73 | **74** | 97 / 36 / 17 of 49 | 78 / 0 / 21 of 49 | 732 / 724 |
| M2s_0 s86 | 68 | 60 | 64 | 66 | **66** | 99 / 35 / 21 of 43 | 76 / 0 / 19 of 43 | 776 / 795 |
| M2s_1 s86 | 68 | 64 | 67 | 68 | **68** | 120 / 23 / 21 of 44 | 77 / 0 / 22 of 44 | 804 / 736 |

Totals: new kwh 11117, new mgs 1791, new orders 3008, new plain 0, new used 869, old kwh 11557, old mgs 1791, old orders 4249, old plain 1646, old used 750

### Solver check (corrected days and the days before the fix)

| arm | step | kind | solves | proved (2) | stopped (9) | other | stopped gap in H: median / max | stopped with gap >= m | seconds |
| --- | --- | --- | ---: | ---: | ---: | ---: | --- | ---: | ---: |
| corrected | first_tree | bounds | 48 | 48 | 0 | 0 | - | 0 | 257 |
| corrected | first_tree | local | 48 | 0 | 48 | 0 | - | 0 | 4758 |
| corrected | first_tree | tree | 48 | 48 | 0 | 0 | - | 0 | 553 |
| corrected | generation | node | 142 | 132 | 10 | 0 | 56.36 / 169.26 | 10 | 6354 |
| corrected | reselect | bounds | 36 | 36 | 0 | 0 | - | 0 | 100 |
| corrected | reselect | local | 36 | 22 | 14 | 0 | - | 0 | 295 |
| corrected | reselect | tree | 36 | 36 | 0 | 0 | - | 0 | 35 |
| corrected | swap | node | 1051 | 1048 | 3 | 0 | 13.87 / 14.43 | 3 | 7094 |
| corrected | other | node | 185 | 174 | 11 | 0 | 14.89 / 21.52 | 10 | 1764 |
| before | first_tree | bounds | 48 | 48 | 0 | 0 | - | 0 | 312 |
| before | first_tree | local | 48 | 0 | 48 | 0 | - | 0 | 4717 |
| before | first_tree | tree | 48 | 48 | 0 | 0 | - | 0 | 789 |
| before | generation | node | 174 | 160 | 14 | 0 | 57.83 / 113.62 | 14 | 9127 |
| before | reselect | bounds | 46 | 46 | 0 | 0 | - | 0 | 162 |
| before | reselect | local | 46 | 17 | 29 | 0 | - | 0 | 425 |
| before | reselect | tree | 46 | 46 | 0 | 0 | - | 0 | 63 |
| before | swap | node | 1335 | 1332 | 3 | 0 | 38.26 / 49.78 | 3 | 10101 |
| before | other | node | 197 | 185 | 12 | 0 | 14.90 / 22.09 | 11 | 2087 |

## The day ends on the 48 corrected M days (leader_fixed.py --r4)

### Reproduction

- (a) refit and own end: 48 of 48; (b) rivals below the leader rebuilt: 48; (c) end climb: 48; (d) the check at m redone: 48
- cases with a logged rival below the leader: 11
- compared: 48 cases

### The arms (MAST first)

| arm | MAST | net vs B | better / worse / equal | right paths | behind cabinets | cabinet lines | false lines | exact | certified | wrong (rows') | wrong (full check) |
| --- | ---: | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| B | 99.4% (2970/2988) | +0 | 0 / 0 / 48 | 93.8% | 90.0% | 54/60 | 9 | 39 | 35 | 0 | 0 (+48 logged trees: the rows' check) |
| B3 | 99.4% (2971/2988) | +1 | 1 / 0 / 47 | 94.6% | 91.4% | 55/60 | 8 | 39 | 35 | 0 | 0 (+47 logged trees: the rows' check) |
| R4C | 98.5% (2943/2988) | -27 | 1 / 3 / 44 | 93.1% | 91.4% | 55/60 | 11 | 36 | 35 | 0 | 0 (+44 logged trees: the rows' check) |
| R4W | 99.6% (2977/2988) | +7 | 2 / 0 / 46 | 94.9% | 91.4% | 55/60 | 7 | 40 | 35 | 0 | 0 (+46 logged trees: the rows' check) |

### Against B (R1's rule)

- B3: comparable; BETTER (net +1, 1 better, 0 worse)
- R4C: NOT comparable (MAST net >= -0.5%; exact >= -2); not better (net -27, 1 better, 3 worse)
- R4W: comparable; BETTER (net +7, 2 better, 0 worse)

### R4-W against B, B3 and R4-C (R1's criteria, each as the reference)

- R4-W vs B: comparable; BETTER (net +7, 2 better, 0 worse)
- R4-W vs B3: comparable; BETTER (net +6, 1 better, 0 worse)
- R4-W vs R4C: comparable; BETTER (net +34, 4 better, 0 worse)

Recorded rule: R4-W in place of B3 when comparable to B3 with net MAST >= 0 against it: **R4-W recommended** (comparable True, net +6).

The price in R4-W's climbs: 54 passes; a plain-H move the price kept out: 5; moves taken that removed priced lines (credited): 2.

### R4-C against each other arm (MAST)

- R4-C vs B: net -27, better 1, worse 3
- R4-C vs B3: net -28, better 0, worse 3
- R4-C vs R4W: net -34, better 0, worse 4

### Cases where the arms differ (MAST kept; the step; false lines added against the reference)

- M0_0_n55_s83 (n 55): B 55 (L; check T; climb -; polish -); B3 55 (L; check T; climb -; polish -); R4C 46 (L; check T; climb moved, stopped 2; polish -; false+ 14m/13k); R4W 55 (L; check T; climb -, stopped 1; polish -)
- M0_0_n55_s84 (n 55): B 49 (L; check T; climb -; polish -); B3 49 (L; check T; climb -; polish -); R4C 49 (L; check T; climb -; polish -); R4W 55 (L; check T; climb moved; polish -)
- M0_0_n55_s85 (n 55): B 55 (L; check T; climb -; polish -); B3 55 (L; check T; climb -; polish -); R4C 50 (L; check T; climb moved, stopped 2; polish -; false+ 10m/14k); R4W 55 (L; check T; climb -, stopped 1; polish -)
- M0_1_n55_s81 (n 55): B 55 (L; check T; climb -; polish -); B3 55 (L; check T; climb -; polish -); R4C 41 (L; check new at root; climb -, stopped 1; polish -; false+ 19m/11k); R4W 55 (L; check new at root; climb moved, stopped 2; polish -)
- M2p_1_n74_s84 (n 74): B 72 (L; check T; climb -; polish -); B3 73 (L; check T; climb -; polish moved; false+ 30m/8k); R4C 73 (L; check L26 meter 28; climb -; polish -; false+ 30m/8k); R4W 73 (L; check L26 meter 28; climb -; polish -; false+ 30m/8k)

### Day-end time and the solver check

- the logged end climb redone (check c): mean 185 s over 48 cases
- B: own climbs 0, 0 s mean; node MIQPs 0 proved, 0 stopped; MAST differences from B with a stopped climb solve: 0
- B3: own climbs 0, 0 s mean; node MIQPs 0 proved, 0 stopped; MAST differences from B with a stopped climb solve: 0
- R4C: own climbs 48, 197 s mean; node MIQPs 186 proved, 11 stopped; MAST differences from B with a stopped climb solve: 3
- R4W: own climbs 48, 193 s mean; node MIQPs 182 proved, 10 stopped; MAST differences from B with a stopped climb solve: 0
- record seconds: mean 850 s per day end

## The day ends pooled with the 48 A days (96)

### Reproduction

- (a) refit and own end: 96 of 96; (b) rivals below the leader rebuilt: 96; (c) end climb: 96; (d) the check at m redone: 96
- cases with a logged rival below the leader: 22
- compared: 96 cases

### The arms (MAST first)

| arm | MAST | net vs B | better / worse / equal | right paths | behind cabinets | cabinet lines | false lines | exact | certified | wrong (rows') | wrong (full check) |
| --- | ---: | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| B | 99.0% (5919/5976) | +0 | 0 / 0 / 96 | 94.5% | 90.7% | 109/120 | 13 | 79 | 67 | 0 | 0 (+91 logged trees: the rows' check) |
| B3 | 99.1% (5920/5976) | +1 | 1 / 0 / 95 | 94.8% | 91.4% | 110/120 | 12 | 79 | 67 | 0 | 0 (+90 logged trees: the rows' check) |
| R4C | 98.6% (5891/5976) | -28 | 3 / 6 / 87 | 93.5% | 91.4% | 110/120 | 19 | 73 | 67 | 0 | 0 (+82 logged trees: the rows' check) |
| R4W | 99.2% (5928/5976) | +9 | 3 / 0 / 93 | 95.0% | 91.4% | 110/120 | 11 | 80 | 67 | 0 | 0 (+88 logged trees: the rows' check) |

### Against B (R1's rule)

- B3: comparable; BETTER (net +1, 1 better, 0 worse)
- R4C: NOT comparable (worse <= better + 2; right paths >= -1 pt; exact >= -2; false lines <= +3); not better (net -28, 3 better, 6 worse)
- R4W: comparable; BETTER (net +9, 3 better, 0 worse)

### R4-W against B, B3 and R4-C (R1's criteria, each as the reference)

- R4-W vs B: comparable; BETTER (net +9, 3 better, 0 worse)
- R4-W vs B3: comparable; BETTER (net +8, 2 better, 0 worse)
- R4-W vs R4C: comparable; BETTER (net +37, 7 better, 1 worse)

Recorded rule: R4-W in place of B3 when comparable to B3 with net MAST >= 0 against it: **R4-W recommended** (comparable True, net +8).

The price in R4-W's climbs: 108 passes; a plain-H move the price kept out: 9; moves taken that removed priced lines (credited): 4.

### R4-C against each other arm (MAST)

- R4-C vs B: net -28, better 3, worse 6
- R4-C vs B3: net -29, better 2, worse 6
- R4-C vs R4W: net -37, better 1, worse 7

### Cases where the arms differ (MAST kept; the step; false lines added against the reference)

- A2p_1_n74_s83 (n 74): B 68 (L; check T; climb -; polish -); B3 68 (L; check T; climb -; polish -); R4C 70 (L; check add 71 72 73; climb -; polish -); R4W 70 (L; check add 71 72 73; climb -; polish -)
- A2p_1_n74_s84 (n 74): B 52 (L; check T; climb -; polish -); B3 52 (L; check T; climb -; polish -); R4C 73 (L; check T; climb moved, stopped 2; polish -; false+ 30m/7k,23m/7k); R4W 52 (L; check T; climb -, stopped 1; polish -)
- M0_0_n55_s83 (n 55): B 55 (L; check T; climb -; polish -); B3 55 (L; check T; climb -; polish -); R4C 46 (L; check T; climb moved, stopped 2; polish -; false+ 14m/13k); R4W 55 (L; check T; climb -, stopped 1; polish -)
- M0_0_n55_s84 (n 55): B 49 (L; check T; climb -; polish -); B3 49 (L; check T; climb -; polish -); R4C 49 (L; check T; climb -; polish -); R4W 55 (L; check T; climb moved; polish -)
- M0_0_n55_s85 (n 55): B 55 (L; check T; climb -; polish -); B3 55 (L; check T; climb -; polish -); R4C 50 (L; check T; climb moved, stopped 2; polish -; false+ 10m/14k); R4W 55 (L; check T; climb -, stopped 1; polish -)
- M0_1_n55_s81 (n 55): B 55 (L; check T; climb -; polish -); B3 55 (L; check T; climb -; polish -); R4C 41 (L; check new at root; climb -, stopped 1; polish -; false+ 19m/11k); R4W 55 (L; check new at root; climb moved, stopped 2; polish -)
- M2p_1_n74_s84 (n 74): B 72 (L; check T; climb -; polish -); B3 73 (L; check T; climb -; polish moved; false+ 30m/8k); R4C 73 (L; check L26 meter 28; climb -; polish -; false+ 30m/8k); R4W 73 (L; check L26 meter 28; climb -; polish -; false+ 30m/8k)
- N0_0_n55_s83 (n 55): B 55 (L; check T; climb -; polish -); B3 55 (L; check T; climb -; polish -); R4C 46 (L; check T; climb moved, stopped 2; polish -; false+ 14m/13k); R4W 55 (L; check T; climb -, stopped 1; polish -)
- N0_0_n55_s84 (n 55): B 55 (L; check T; climb -; polish -); B3 55 (L; check T; climb -; polish -); R4C 49 (L; check new at root; climb -; polish -; false+ 11m/13k); R4W 55 (L; check new at root; climb moved; polish -)
- N0_1_n55_s81 (n 55): B 55 (L; check T; climb -; polish -); B3 55 (L; check T; climb -; polish -); R4C 46 (L; check new at root; climb moved, stopped 1; polish -; false+ 14m/12k); R4W 55 (L; check new at root; climb moved, stopped 2; polish -)

### Day-end time and the solver check

- the logged end climb redone (check c): mean 203 s over 96 cases
- B: own climbs 0, 0 s mean; node MIQPs 0 proved, 0 stopped; MAST differences from B with a stopped climb solve: 0
- B3: own climbs 0, 0 s mean; node MIQPs 0 proved, 0 stopped; MAST differences from B with a stopped climb solve: 0
- R4C: own climbs 96, 235 s mean; node MIQPs 375 proved, 25 stopped; MAST differences from B with a stopped climb solve: 6
- R4W: own climbs 96, 224 s mean; node MIQPs 362 proved, 23 stopped; MAST differences from B with a stopped climb solve: 0
- record seconds: mean 1032 s per day end
