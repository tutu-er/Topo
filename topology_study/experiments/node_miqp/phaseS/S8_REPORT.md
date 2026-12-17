# S8, the intraday Climb ablation: seeds 81, 82, 83, 84, 85, 86 (96 cases)

- Rows: D0 96 (A from K100, M from P0), D1 96, D3 96; the same 5 + 0 start as D0's: D1 96, D3 96; overrides checked (D1: SWITCH_CLIMB=0; D3: both 0).

## The arms (MAST first)

| arm | cases | MAST A / M / all % | net kept meters vs D0 | better / worse / equal | p (worse) | exact trees | right paths % | behind cabinets % | cabinet lines found / all | false lines | certified | wrong cert. (rows) | search-stopped days |
| --- | ---: | --- | ---: | --- | ---: | ---: | ---: | ---: | --- | ---: | ---: | ---: | ---: |
| D0 | 96 | 98.6 / 99.4 / 99.0 (5917/5976) | - | - | - | 80 | 95.2 | 92.1 | 111 / 120 | 12 | 69 | 0 | 14 |
| D1 | 96 | 98.7 / 99.3 / 99.0 (5916/5976) | -1 | 4 / 3 / 89 | 0.773 | 79 | 93.2 | 88.4 | 106 / 120 | 16 | 61 | 0 | 23 |
| D3 | 96 | 98.5 / 99.3 / 98.9 (5909/5976) | -8 | 2 / 2 / 92 | 0.688 | 80 | 94.3 | 90.5 | 109 / 120 | 14 | 60 | 0 | 15 |

## R1's criteria against D0 (pooled; the rows' wrong certificates: the full check runs after seeds 82-86)

| criterion | D1 | D3 | D3 vs D1 |
| --- | --- | --- | --- |
| MAST | pass (-1 of 5976, better 4 / worse 3) | pass (-8 of 5976, better 2 / worse 2) | pass (-7 of 5976, better 2 / worse 2) |
| right paths | **FAIL** (-2.0 pt) | pass (-0.9 pt) | pass (+1.1 pt) |
| behind cabinets | **FAIL** (-3.6 pt) | **FAIL** (-1.6 pt) | pass (+2.0 pt) |
| exact trees | pass (-1) | pass (+0) | pass (+1) |
| false lines | **FAIL** (+4) | pass (+2) | pass (-2) |
| cabinet lines | **FAIL** (-5) | **FAIL** (-2) | pass (+3) |
| certified | **FAIL** (-8) | **FAIL** (-9) | pass (-1) |
| wrong cert. (rows) | pass (0 against 0) | pass (0 against 0) | pass (0 against 0) |
| search-stopped | **FAIL** (23 against 14) | pass (15 against 14) | pass (15 against 23) |
| complete | pass (96 and 96 of 96) | pass (96 and 96 of 96) | pass (96 and 96 of 96) |
| comparable | **no** | **no** | yes |
| better | no | no | no |

## Probing cost and runtime

| arm | CNY a day: mean / total | order hours | kWh delivered | homes | minutes a day: mean / max |
| --- | --- | ---: | ---: | ---: | --- |
| D0 | 573 / 54961 | 2175 | 18310 | 12045 | 43.8 / 120.9 |
| D1 | 567 / 54405 | 2175 | 18307 | 11874 | 51.1 / 152.6 |
| D3 | 575 / 55152 | 2181 | 18438 | 12005 | 49.3 / 117.8 |

## What the Climb does in the hourly logs

(Leader switches = hours whose questions were rebuilt for a new leader, `hourly.asked`; `targets.asks` and `targets.questions` as logged. Climbs: `targets.climbs` counts every call of `climb` in the day, the day end's End Climb included (the last one); D0's rows come from code before the counter, so its climbs are 1 + its rebuilds by construction. End Climb moved: the day end's climbed leader differs from the hour-24 leader.)

| arm | leader switches: total / days with any | asks | questions | questions per ask | intraday climbs (passes: distribution) | climbs at the 10-pass limit | End Climb moved (days) |
| --- | --- | ---: | ---: | ---: | --- | ---: | ---: |
| D0 | 76 / 44 | 76 | 1000 | 13.2 | 96 + rebuilds (not logged) | not logged | 2 of 96 |
| D1 | 104 / 44 | 104 | 1000 | 9.6 | 96 (1: 95, 4: 1) | 0 | 3 of 96 |
| D3 | 107 / 44 | 107 | 1130 | 10.6 | 0 (-) | 0 | 2 of 96 |

## Reproduction: days where the arm cannot differ from D0

- D1 on the days without a leader switch in either arm (D1 = D0 by construction): 52 days, identical tree, orders and cost in 26; NOT identical: M1_1 s81, M0_1 s81, A2s2_1 s81, M2p_0 s81, N0_0 s83, A1_0 s82, A2s2_1 s82, A2s2_1 s83, M2s_0 s83, M1_1 s83, A2p_0 s82, A2p_1 s82, A2p_1 s83, A2s2_1 s85, A2s2_0 s85, A2s2_1 s86, A2s2_1 s84, A2p_0 s86, N0_0 s85, A2p_0 s84, A2p_1 s85, A2p_0 s85, A2p_1 s86, A2p_1 s84, N0_1 s84, M1_1 s85
- D3 can differ from the first hour on (its first questions are the start tree's), so it has no such check.

## Case by case (MAST kept meters; cost CNY; minutes; switches)

| case | n | D0 | D1 | D3 | D0 CNY / min / sw | D1 CNY / min / sw | D3 CNY / min / sw |
| --- | ---: | ---: | ---: | ---: | --- | --- | --- |
| A1_0 s81 | 52 | 51 | 51 | 51 | 137 / 21 / 0 | 137 / 21 / 0 | 137 / 23 / 0 |
| A1_0 s82 | 52 | 52 | 52 | 52 | 722 / 19 / 0 | 730 / 23 / 0 | 710 / 20 / 0 |
| A1_0 s83 | 52 | 52 | 52 | 52 | 236 / 17 / 1 | 236 / 18 / 1 | 236 / 18 / 1 |
| A1_0 s84 | 52 | 50 | 50 | 50 | 214 / 19 / 0 | 214 / 25 / 0 | 214 / 19 / 0 |
| A1_0 s85 | 52 | 50 | 50 | 50 | 765 / 14 / 0 | 765 / 18 / 0 | 765 / 14 / 0 |
| A1_0 s86 | 52 | 52 | 52 | 52 | 491 / 18 / 0 | 491 / 24 / 0 | 491 / 18 / 0 |
| A1_1 s81 | 52 | 52 | 52 | 52 | 89 / 21 / 0 | 89 / 23 / 0 | 89 / 22 / 0 |
| A1_1 s82 | 52 | 52 | 52 | 52 | 245 / 16 / 0 | 245 / 19 / 0 | 245 / 16 / 0 |
| A1_1 s83 | 52 | 52 | 52 | 52 | 158 / 15 / 0 | 158 / 18 / 0 | 158 / 16 / 0 |
| A1_1 s84 | 52 | 52 | 52 | 52 | 414 / 11 / 0 | 414 / 14 / 0 | 414 / 12 / 0 |
| A1_1 s85 | 52 | 51 | 51 | 51 | 772 / 22 / 1 | 772 / 28 / 2 | 771 / 21 / 2 |
| A1_1 s86 | 52 | 52 | 52 | 52 | 443 / 13 / 0 | 443 / 19 / 0 | 443 / 14 / 0 |
| A2p_0 s81 | 74 | 74 | 74 | 74 | 1209 / 68 / 0 | 1209 / 69 / 0 | 1217 / 78 / 0 |
| A2p_0 s82 | 74 | 74 | 74 | 74 | 401 / 77 / 0 | 417 / 69 / 0 | 411 / 81 / 0 |
| A2p_0 s83 | 74 | 74 | 74 | 74 | 696 / 84 / 1 | 712 / 90 / 1 | 707 / 104 / 1 |
| A2p_0 s84 | 74 | 74 | 74 | 74 | 772 / 78 / 0 | 822 / 80 / 0 | 794 / 78 / 0 |
| A2p_0 s85 * | 74 | 74 | 73 | 74 | 1275 / 78 / 0 | 1251 / 83 / 0 | 1274 / 78 / 0 |
| A2p_0 s86 | 74 | 70 | 70 | 70 | 729 / 71 / 0 | 725 / 65 / 0 | 725 / 71 / 0 |
| A2p_1 s81 | 74 | 74 | 74 | 74 | 1321 / 79 / 1 | 1305 / 90 / 1 | 1301 / 88 / 1 |
| A2p_1 s82 | 74 | 74 | 74 | 74 | 1183 / 86 / 0 | 1150 / 75 / 0 | 1148 / 92 / 0 |
| A2p_1 s83 * | 74 | 65 | 70 | 61 | 886 / 94 / 0 | 916 / 90 / 0 | 995 / 95 / 0 |
| A2p_1 s84 | 74 | 52 | 52 | 52 | 880 / 87 / 0 | 855 / 92 / 0 | 853 / 83 / 0 |
| A2p_1 s85 * | 74 | 74 | 72 | 74 | 700 / 76 / 0 | 702 / 82 / 0 | 833 / 72 / 0 |
| A2p_1 s86 | 74 | 74 | 74 | 74 | 1022 / 77 / 0 | 1025 / 84 / 0 | 974 / 81 / 0 |
| A2s2_0 s81 | 68 | 68 | 68 | 68 | 859 / 55 / 1 | 862 / 62 / 2 | 862 / 67 / 2 |
| A2s2_0 s82 | 68 | 68 | 68 | 68 | 582 / 54 / 0 | 582 / 53 / 0 | 621 / 60 / 0 |
| A2s2_0 s83 | 68 | 68 | 68 | 68 | 106 / 52 / 0 | 106 / 49 / 0 | 106 / 57 / 0 |
| A2s2_0 s84 | 68 | 68 | 68 | 68 | 555 / 54 / 0 | 555 / 58 / 0 | 555 / 58 / 0 |
| A2s2_0 s85 | 68 | 68 | 68 | 68 | 916 / 41 / 0 | 1027 / 54 / 0 | 1001 / 52 / 0 |
| A2s2_0 s86 | 68 | 68 | 68 | 68 | 1161 / 51 / 1 | 1128 / 65 / 1 | 993 / 62 / 3 |
| A2s2_1 s81 | 68 | 68 | 68 | 68 | 368 / 49 / 0 | 368 / 53 / 0 | 369 / 49 / 0 |
| A2s2_1 s82 | 68 | 68 | 68 | 68 | 643 / 53 / 0 | 323 / 52 / 0 | 643 / 59 / 0 |
| A2s2_1 s83 | 68 | 68 | 68 | 68 | 706 / 62 / 0 | 686 / 54 / 0 | 684 / 50 / 0 |
| A2s2_1 s84 | 68 | 68 | 68 | 68 | 688 / 51 / 0 | 636 / 57 / 0 | 702 / 57 / 0 |
| A2s2_1 s85 | 68 | 68 | 68 | 68 | 612 / 38 / 0 | 585 / 51 / 0 | 564 / 50 / 0 |
| A2s2_1 s86 | 68 | 68 | 68 | 68 | 730 / 39 / 0 | 732 / 55 / 0 | 1081 / 52 / 0 |
| N0_0 s81 | 55 | 55 | 55 | 55 | 202 / 25 / 0 | 202 / 23 / 0 | 202 / 25 / 0 |
| N0_0 s82 | 55 | 55 | 55 | 55 | 209 / 20 / 0 | 209 / 22 / 0 | 209 / 24 / 0 |
| N0_0 s83 | 55 | 55 | 55 | 55 | 626 / 33 / 0 | 567 / 32 / 0 | 555 / 37 / 0 |
| N0_0 s84 | 55 | 55 | 55 | 55 | 93 / 17 / 0 | 93 / 16 / 0 | 93 / 15 / 0 |
| N0_0 s85 | 55 | 55 | 55 | 55 | 591 / 20 / 0 | 117 / 24 / 0 | 117 / 22 / 0 |
| N0_0 s86 | 55 | 55 | 55 | 55 | 589 / 21 / 0 | 589 / 23 / 0 | 589 / 20 / 0 |
| N0_1 s81 | 55 | 55 | 55 | 55 | 197 / 29 / 0 | 197 / 30 / 0 | 197 / 33 / 0 |
| N0_1 s82 | 55 | 55 | 55 | 55 | 343 / 22 / 0 | 343 / 28 / 0 | 343 / 28 / 0 |
| N0_1 s83 | 55 | 55 | 55 | 55 | 120 / 23 / 0 | 120 / 27 / 0 | 120 / 28 / 0 |
| N0_1 s84 | 55 | 55 | 55 | 55 | 692 / 33 / 0 | 690 / 39 / 0 | 691 / 31 / 0 |
| N0_1 s85 | 55 | 55 | 55 | 55 | 494 / 26 / 1 | 486 / 30 / 2 | 486 / 27 / 2 |
| N0_1 s86 | 55 | 55 | 55 | 55 | 502 / 18 / 0 | 502 / 21 / 0 | 502 / 18 / 0 |
| M0_0 s81 | 55 | 55 | 55 | 55 | 451 / 30 / 1 | 451 / 33 / 1 | 451 / 35 / 1 |
| M0_0 s82 | 55 | 55 | 55 | 55 | 555 / 43 / 3 | 515 / 55 / 4 | 515 / 51 / 4 |
| M0_0 s83 | 55 | 55 | 55 | 55 | 499 / 33 / 3 | 540 / 56 / 4 | 540 / 58 / 4 |
| M0_0 s84 | 55 | 49 | 49 | 49 | 650 / 27 / 1 | 659 / 28 / 1 | 659 / 24 / 1 |
| M0_0 s85 | 55 | 55 | 55 | 55 | 378 / 30 / 1 | 361 / 33 / 1 | 388 / 27 / 1 |
| M0_0 s86 | 55 | 55 | 55 | 55 | 462 / 28 / 1 | 462 / 30 / 1 | 467 / 24 / 1 |
| M0_1 s81 | 55 | 55 | 55 | 55 | 401 / 25 / 0 | 401 / 27 / 0 | 345 / 27 / 0 |
| M0_1 s82 | 55 | 55 | 55 | 55 | 300 / 28 / 1 | 276 / 32 / 1 | 276 / 32 / 1 |
| M0_1 s83 | 55 | 54 | 54 | 54 | 360 / 24 / 1 | 360 / 29 / 1 | 360 / 32 / 1 |
| M0_1 s84 | 55 | 55 | 55 | 55 | 501 / 38 / 1 | 501 / 45 / 1 | 508 / 41 / 1 |
| M0_1 s85 | 55 | 55 | 55 | 55 | 632 / 31 / 2 | 553 / 35 / 3 | 419 / 28 / 3 |
| M0_1 s86 | 55 | 55 | 55 | 55 | 251 / 25 / 1 | 251 / 27 / 1 | 251 / 22 / 1 |
| M1_0 s81 | 52 | 52 | 52 | 52 | 496 / 31 / 4 | 494 / 36 / 4 | 494 / 33 / 4 |
| M1_0 s82 | 52 | 52 | 52 | 52 | 608 / 27 / 2 | 600 / 27 / 3 | 600 / 26 / 3 |
| M1_0 s83 | 52 | 52 | 52 | 52 | 711 / 21 / 0 | 711 / 23 / 0 | 711 / 22 / 0 |
| M1_0 s84 * | 52 | 51 | 52 | 51 | 562 / 25 / 1 | 549 / 29 / 1 | 578 / 22 / 1 |
| M1_0 s85 | 52 | 52 | 52 | 52 | 489 / 29 / 3 | 467 / 31 / 4 | 467 / 27 / 4 |
| M1_0 s86 | 52 | 52 | 52 | 52 | 513 / 27 / 1 | 504 / 29 / 2 | 515 / 24 / 2 |
| M1_1 s81 | 52 | 52 | 52 | 52 | 405 / 23 / 0 | 409 / 25 / 0 | 405 / 27 / 0 |
| M1_1 s82 | 52 | 52 | 52 | 52 | 403 / 26 / 1 | 395 / 27 / 2 | 395 / 28 / 2 |
| M1_1 s83 | 52 | 52 | 52 | 52 | 530 / 23 / 0 | 579 / 24 / 0 | 579 / 24 / 0 |
| M1_1 s84 | 52 | 52 | 52 | 52 | 256 / 21 / 1 | 256 / 22 / 1 | 256 / 17 / 1 |
| M1_1 s85 | 52 | 51 | 51 | 51 | 516 / 22 / 0 | 502 / 23 / 0 | 539 / 20 / 0 |
| M1_1 s86 | 52 | 52 | 52 | 52 | 529 / 26 / 3 | 529 / 28 / 3 | 540 / 23 / 3 |
| M2p_0 s81 | 74 | 74 | 74 | 74 | 733 / 63 / 0 | 733 / 92 / 0 | 733 / 86 / 0 |
| M2p_0 s82 | 74 | 74 | 74 | 74 | 487 / 61 / 1 | 487 / 81 / 1 | 487 / 77 / 1 |
| M2p_0 s83 | 74 | 73 | 73 | 73 | 753 / 68 / 2 | 753 / 86 / 2 | 753 / 80 / 2 |
| M2p_0 s84 | 74 | 74 | 74 | 74 | 632 / 73 / 4 | 689 / 111 / 5 | 689 / 99 / 5 |
| M2p_0 s85 | 74 | 73 | 73 | 73 | 945 / 65 / 0 | 945 / 90 / 0 | 945 / 86 / 0 |
| M2p_0 s86 | 74 | 71 | 71 | 71 | 197 / 60 / 0 | 197 / 79 / 0 | 197 / 73 / 0 |
| M2p_1 s81 | 74 | 74 | 74 | 74 | 784 / 83 / 2 | 766 / 93 / 3 | 766 / 95 / 3 |
| M2p_1 s82 | 74 | 74 | 74 | 74 | 606 / 77 / 2 | 910 / 98 / 4 | 910 / 109 / 4 |
| M2p_1 s83 | 74 | 74 | 74 | 74 | 815 / 80 / 2 | 741 / 102 / 3 | 741 / 107 / 3 |
| M2p_1 s84 * | 74 | 72 | 73 | 73 | 741 / 121 / 4 | 740 / 153 / 8 | 855 / 118 / 9 |
| M2p_1 s85 | 74 | 74 | 74 | 74 | 612 / 68 / 0 | 612 / 92 / 0 | 612 / 78 / 0 |
| M2p_1 s86 * | 74 | 74 | 67 | 67 | 724 / 89 / 4 | 704 / 114 / 5 | 704 / 96 / 5 |
| M2s_0 s81 | 68 | 68 | 68 | 68 | 735 / 49 / 2 | 729 / 59 / 2 | 727 / 67 / 2 |
| M2s_0 s82 | 68 | 68 | 68 | 68 | 501 / 46 / 1 | 501 / 56 / 1 | 501 / 61 / 1 |
| M2s_0 s83 | 68 | 68 | 68 | 68 | 521 / 45 / 0 | 478 / 60 / 0 | 478 / 58 / 0 |
| M2s_0 s84 | 68 | 68 | 68 | 68 | 262 / 48 / 1 | 472 / 72 / 3 | 472 / 60 / 3 |
| M2s_0 s85 | 68 | 68 | 68 | 68 | 819 / 57 / 3 | 809 / 72 / 4 | 809 / 67 / 4 |
| M2s_0 s86 * | 68 | 66 | 68 | 68 | 795 / 61 / 3 | 783 / 84 / 7 | 783 / 79 / 7 |
| M2s_1 s81 | 68 | 68 | 68 | 68 | 642 / 50 / 1 | 692 / 59 / 2 | 692 / 55 / 2 |
| M2s_1 s82 | 68 | 68 | 68 | 68 | 402 / 49 / 1 | 402 / 59 / 1 | 402 / 60 / 1 |
| M2s_1 s83 | 68 | 68 | 68 | 68 | 771 / 44 / 0 | 771 / 55 / 0 | 771 / 61 / 0 |
| M2s_1 s84 | 68 | 68 | 68 | 68 | 679 / 51 / 2 | 679 / 68 / 2 | 678 / 62 / 2 |
| M2s_1 s85 | 68 | 68 | 68 | 68 | 266 / 44 / 1 | 266 / 56 / 1 | 266 / 49 / 1 |
| M2s_1 s86 | 68 | 68 | 68 | 68 | 736 / 46 / 1 | 736 / 63 / 1 | 736 / 58 / 1 |

(* = the arms' trees keep different numbers of meters.)

## Solver check (the day end's and the probing day's logged solves)

| arm | step | kind | solves | proved | stopped | stopped gap in H: max | stopped with gap >= m |
| --- | --- | --- | ---: | ---: | ---: | --- | ---: |
| D0 | first_tree | bounds | 96 | 96 | 0 | - | 0 |
| D0 | first_tree | local | 96 | 0 | 96 | - | 0 |
| D0 | first_tree | tree | 96 | 96 | 0 | - | 0 |
| D0 | generation | node | 296 | 281 | 15 | 169.26 | 14 |
| D0 | reselect | bounds | 77 | 77 | 0 | - | 0 |
| D0 | reselect | local | 77 | 40 | 37 | - | 0 |
| D0 | reselect | tree | 77 | 77 | 0 | - | 0 |
| D0 | swap | node | 2261 | 2258 | 3 | 14.43 | 3 |
| D0 | other | node | 355 | 332 | 23 | 71.01 | 22 |
| D1 | first_tree | bounds | 96 | 96 | 0 | - | 0 |
| D1 | first_tree | local | 96 | 0 | 96 | - | 0 |
| D1 | first_tree | tree | 96 | 96 | 0 | - | 0 |
| D1 | generation | node | 298 | 271 | 27 | 106.13 | 26 |
| D1 | reselect | bounds | 76 | 76 | 0 | - | 0 |
| D1 | reselect | local | 76 | 27 | 49 | - | 0 |
| D1 | reselect | tree | 76 | 76 | 0 | - | 0 |
| D1 | swap | node | 2316 | 2315 | 1 | 17.55 | 1 |
| D1 | other | node | 356 | 331 | 25 | 93.80 | 24 |
| D3 | first_tree | bounds | 96 | 96 | 0 | - | 0 |
| D3 | first_tree | local | 96 | 0 | 96 | - | 0 |
| D3 | first_tree | tree | 96 | 96 | 0 | - | 0 |
| D3 | generation | node | 308 | 287 | 21 | 115.12 | 21 |
| D3 | reselect | bounds | 77 | 77 | 0 | - | 0 |
| D3 | reselect | local | 77 | 28 | 49 | - | 0 |
| D3 | reselect | tree | 77 | 77 | 0 | - | 0 |
| D3 | swap | node | 2323 | 2323 | 0 | - | 0 |
| D3 | other | node | 352 | 328 | 24 | 73.75 | 24 |

Days whose MAST differs from D0 and have a stopped search solve (D0 / D1 / D3): A2p_1 s83 (1 / 1 / 1), A2p_1 s85 (1 / 1 / 0), M2p_1 s86 (1 / 1 / 1), M2p_1 s84 (1 / 1 / 1)

## Noise on the same rows (s8_noise.py, the report's code and arguments)

| comparison | days | trees differ | kept meters (better / worse) | certified lines | cabinet lines found | behind-cabinet right paths |
| --- | ---: | ---: | --- | ---: | ---: | ---: |
| D1 vs D0, no leader switch in D0 or D1 (D1 = D0 by construction) | 52 | 3 | +2 (1 / 2) | -4 | -4 | -92 |
| D1 vs D0, the other days | 44 | 4 | -3 (3 / 1) | -4 | -1 | -28 |
| D3 vs D0, the same 52 days | 52 | 1 | -4 (0 / 1) | -4 | -1 | -22 |
| D3 vs D0, the other days | 44 | 3 | -4 (2 / 1) | -5 | -1 | -31 |
| D3 vs D0, all | 96 | 4 | -8 (2 / 2) | -9 | -2 | -53 |

On the 52 days where D1 cannot differ from D0 by construction, the rows still differ by about as much as D3 differs
from D0 on all 96: the 20-second order MIQP stops in most hours, and D0's rows are older runs (K100, P0).
