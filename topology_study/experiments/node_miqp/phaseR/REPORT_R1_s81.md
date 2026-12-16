# Phase R report (seeds 81; 16 cases a point)

MAST accuracy = meters kept in the root-preserving MAST with the truth / meters (pooled; A = homes, M = microgrid PCCs). 'better / worse / equal' counts cases where the arm keeps more / fewer / the same meters than the reference; p (worse) is the one-sided sign test that the arm is worse. Exact tree = the whole tree equals the truth. False lines = lines not in the truth. A search-stopped tree had a tree or node MIQP of the topology search stopped at its limit. Wrong cert. (full) = certified false cabinet lines among every false cabinet line (wrong_cert_check.py). The criteria are phase R's, recorded before any row (EXPERIMENTS.md, fe34566).

# R1: the polish in Algorithm 1's loop (VLP) against VAL0

VAL0's rows: VA (phase O, seeds 81-83) and VAS (phase P, 84-86) at 8 + 0, 6 + 0 and 5 + 0 (the same search and end steps as VAL0 there); at 5 + 1, K100 (VAL0's own day from those starts, this run). VLP = VAL0 with the one-meter polish (10^-3) in each pass, after the swaps and before the stability check, and none after the loop. VLP's 5 + 1 day starts from VLP's own 5 + 0 start.

## R1.1 The four points


### 8 + 0

| arm | cases | MAST acc. A / M / all % | net kept meters | better / worse / equal | p (worse) | exact trees | right paths % | behind cabinets % | cabinet lines found / all | false lines | certified | wrong cert. (rows) | wrong cert. (full) | minutes mean / max | search-stopped trees |
| --- | ---: | --- | ---: | --- | ---: | ---: | ---: | ---: | --- | ---: | ---: | ---: | --- | --- | ---: |
| VAL0 | 16 | 99.8 / 94.0 / 96.9 | - | - | - | 11 | 93.5 | 88.2 | 18 / 20 | 2 | 8 | 0 | 0 of 1 false | 14.1 / 50.8 | 2 |
| VLP | 16 | 99.8 / 94.0 / 96.9 | +0 | 0 / 0 / 16 | 1 | 11 | 93.5 | 88.2 | 18 / 20 | 2 | 8 | 0 | - | 15.5 / 52.5 | 2 |

### 6 + 0

| arm | cases | MAST acc. A / M / all % | net kept meters | better / worse / equal | p (worse) | exact trees | right paths % | behind cabinets % | cabinet lines found / all | false lines | certified | wrong cert. (rows) | wrong cert. (full) | minutes mean / max | search-stopped trees |
| --- | ---: | --- | ---: | --- | ---: | ---: | ---: | ---: | --- | ---: | ---: | ---: | --- | --- | ---: |
| VAL0 | 16 | 99.8 / 97.0 / 98.4 | - | - | - | 10 | 87.0 | 77.9 | 16 / 20 | 4 | 3 | 0 | 0 of 4 false | 17.2 / 33.7 | 6 |
| VLP | 16 | 99.8 / 97.0 / 98.4 | +0 | 0 / 0 / 16 | 1 | 10 | 87.0 | 77.9 | 16 / 20 | 4 | 3 | 0 | - | 18.4 / 35.1 | 4 |

### 5 + 0

| arm | cases | MAST acc. A / M / all % | net kept meters | better / worse / equal | p (worse) | exact trees | right paths % | behind cabinets % | cabinet lines found / all | false lines | certified | wrong cert. (rows) | wrong cert. (full) | minutes mean / max | search-stopped trees |
| --- | ---: | --- | ---: | --- | ---: | ---: | ---: | ---: | --- | ---: | ---: | ---: | --- | --- | ---: |
| VAL0 | 16 | 98.0 / 91.4 / 94.7 | - | - | - | 6 | 74.8 | 57.1 | 12 / 20 | 8 | 3 | 0 | 0 of 7 false | 33.2 / 96.0 | 8 |
| VLP | 16 | 98.0 / 91.4 / 94.7 | +0 | 0 / 0 / 16 | 1 | 6 | 74.8 | 57.1 | 12 / 20 | 8 | 3 | 0 | - | 41.3 / 215.9 | 8 |

### 5 + 1

| arm | cases | MAST acc. A / M / all % | net kept meters | better / worse / equal | p (worse) | exact trees | right paths % | behind cabinets % | cabinet lines found / all | false lines | certified | wrong cert. (rows) | wrong cert. (full) | minutes mean / max | search-stopped trees |
| --- | ---: | --- | ---: | --- | ---: | ---: | ---: | ---: | --- | ---: | ---: | ---: | --- | --- | ---: |
| VAL0 | 16 | 99.8 / 99.4 / 99.6 | - | - | - | 14 | 95.7 | 92.8 | 19 / 20 | 1 | 7 | 0 | - | 47.2 / 106.9 | 3 |
| VLP | 16 | 99.8 / 99.4 / 99.6 | +0 | 0 / 0 / 16 | 1 | 14 | 95.7 | 92.8 | 19 / 20 | 1 | 7 | 0 | - | 61.0 / 130.1 | 4 |

## R1.2 The recorded reading (VLP against VAL0)

| criterion | 8 + 0 | 6 + 0 | 5 + 0 | 5 + 1 |
| --- | --- | --- | --- | --- |
| MAST | pass (+0 of 996, better 0 / worse 0) | pass (+0 of 996, better 0 / worse 0) | pass (+0 of 996, better 0 / worse 0) | pass (+0 of 996, better 0 / worse 0) |
| right paths | pass (+0.0 pt) | pass (+0.0 pt) | pass (+0.0 pt) | pass (+0.0 pt) |
| behind cabinets | pass (+0.0 pt) | pass (+0.0 pt) | pass (+0.0 pt) | pass (+0.0 pt) |
| exact trees | pass (+0) | pass (+0) | pass (+0) | pass (+0) |
| false lines | pass (+0) | pass (+0) | pass (+0) | pass (+0) |
| cabinet lines | pass (+0) | pass (+0) | pass (+0) | pass (+0) |
| certified | pass (+0) | pass (+0) | pass (+0) | pass (+0) |
| wrong cert. | pass (rows: 0 against 0 (the full check not found)) | pass (rows: 0 against 0 (the full check not found)) | pass (rows: 0 against 0 (the full check not found)) | pass (rows: 0 against 0 (the full check not found)) |
| search-stopped | pass (2 against 2) | pass (4 against 6) | pass (8 against 8) | pass (4 against 3) |
| complete | pass (16 and 16 of 16) | pass (16 and 16 of 16) | pass (16 and 16 of 16) | pass (16 and 16 of 16) |
| comparable | yes | yes | yes | yes |
| better (comparable, net MAST > 0, more better than worse) | no | no | no | no |

8 + 0 search time, all cases: VLP 248 min against VAL0's 226 min = 1.10 x (limit 1.5 x).

Verdict (R1, the recorded rule): VLP is comparable at all four points, better at no point, time within the limit: **not recommended; VAL0 stays** (a recommendation only: the user decides).

## R1.3 Convergence and the loop polish's effect

Passes and stop reasons of Algorithm 1's search (8 + 0, 6 + 0: the rows' passes; 5 + 0: the start's search; 5 + 1: the day's new tree). A 'polish-enabled' pass is one that follows a pass whose polish moved a meter and itself adds a line or makes a swap.

| point | arm | cases | passes mean / max | stable stops | other stops | polish moves (sum) | H gain of the polish (sum) | passes after a moving polish | of them adding or swapping (polish-enabled) | cases with one |
| --- | --- | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 8 + 0 | VAL0 | 16 | 1.88 / 3 | 16 | 0 | - | - | - | - | - |
| 8 + 0 | VLP | 16 | 1.88 / 3 | 16 | 0 | 1 | 6.48 | 1 | 1 | 1 |
| 6 + 0 | VAL0 | 16 | 2.06 / 3 | 16 | 0 | - | - | - | - | - |
| 6 + 0 | VLP | 16 | 2.06 / 3 | 16 | 0 | 7 | 88.26 | 6 | 1 | 1 |
| 5 + 0 | VAL0 | 16 | not logged | - | - | - | - | - | - | - |
| 5 + 0 | VLP | 16 | 2.25 / 3 | 16 | 0 | 17 | 158.70 | 9 | 3 | 3 |
| 5 + 1 | VAL0 | 16 | not logged | - | - | - | - | - | - | - |
| 5 + 1 | VLP | 16 | 2.06 / 3 | 16 | 0 | 3 | 19.51 | 3 | 1 | 1 |

Cases with a polish-enabled pass, and the final tree against VAL0's (meters kept):
- 8 + 0: A2p_1 s81 (same tree)
- 6 + 0: A1_0 s81 (same tree)
- 5 + 0: A1_1 s81 (same tree), M2s_0 s81 (same tree), M2p_1 s81 (same tree)
- 5 + 1: A1_0 s81 (same tree)

## R1.4 Runtime

| point | arm | cases | minutes mean | median | max | sum |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| 8 + 0 | VAL0 | 16 | 14.1 | 9.7 | 50.8 | 226 |
| 8 + 0 | VLP | 16 | 15.5 | 11.7 | 52.5 | 248 |
| 6 + 0 | VAL0 | 16 | 17.2 | 16.0 | 33.7 | 276 |
| 6 + 0 | VLP | 16 | 18.4 | 16.9 | 35.1 | 294 |
| 5 + 0 | VAL0 | 16 | 33.2 | 24.9 | 96.0 | 530 |
| 5 + 0 | VLP | 16 | 41.3 | 27.4 | 215.9 | 661 |
| 5 + 1 | VAL0 | 16 | 47.2 | 48.6 | 106.9 | 755 |
| 5 + 1 | VLP | 16 | 61.0 | 54.8 | 130.1 | 976 |

(VAL0's minutes come from phase O and P runs on the same server type; at 5 + 1 both arms ran in this run.)

## R1.5 The solver check per step and kind (solve_log)


### 8 + 0

| arm | step | kind | solves | proved (2) | stopped (9) | other | stopped gap in H: median / max | stopped with gap >= m | seconds |
| --- | --- | --- | ---: | ---: | ---: | ---: | --- | ---: | ---: |
| VAL0 | first_tree | bounds | 16 | 16 | 0 | 0 | - | 0 | 95 |
| VAL0 | first_tree | local | 16 | 0 | 16 | 0 | - | 0 | 1579 |
| VAL0 | first_tree | tree | 16 | 16 | 0 | 0 | - | 0 | 184 |
| VAL0 | generation | node | 53 | 50 | 3 | 0 | 27.81 / 156.35 | 3 | 2416 |
| VAL0 | reselect | bounds | 14 | 14 | 0 | 0 | - | 0 | 50 |
| VAL0 | reselect | local | 14 | 7 | 7 | 0 | - | 0 | 126 |
| VAL0 | reselect | tree | 14 | 14 | 0 | 0 | - | 0 | 11 |
| VAL0 | swap | node | 427 | 423 | 4 | 0 | 69.80 / 116.69 | 4 | 4551 |
| VAL0 | certificate | node | 19 | 18 | 1 | 0 | 263.95 / 263.95 | 1 | 295 |
| VLP | first_tree | bounds | 16 | 16 | 0 | 0 | - | 0 | 98 |
| VLP | first_tree | local | 16 | 0 | 16 | 0 | - | 0 | 1586 |
| VLP | first_tree | tree | 16 | 16 | 0 | 0 | - | 0 | 183 |
| VLP | generation | node | 53 | 50 | 3 | 0 | 45.01 / 158.61 | 3 | 2501 |
| VLP | reselect | bounds | 14 | 14 | 0 | 0 | - | 0 | 52 |
| VLP | reselect | local | 14 | 6 | 8 | 0 | - | 0 | 127 |
| VLP | reselect | tree | 14 | 14 | 0 | 0 | - | 0 | 12 |
| VLP | swap | node | 427 | 423 | 4 | 0 | 72.94 / 122.47 | 4 | 4681 |
| VLP | certificate | node | 19 | 18 | 1 | 0 | 270.52 / 270.52 | 1 | 304 |

### 6 + 0

| arm | step | kind | solves | proved (2) | stopped (9) | other | stopped gap in H: median / max | stopped with gap >= m | seconds |
| --- | --- | --- | ---: | ---: | ---: | ---: | --- | ---: | ---: |
| VAL0 | first_tree | bounds | 16 | 16 | 0 | 0 | - | 0 | 103 |
| VAL0 | first_tree | local | 16 | 0 | 16 | 0 | - | 0 | 1588 |
| VAL0 | first_tree | tree | 16 | 16 | 0 | 0 | - | 0 | 169 |
| VAL0 | generation | node | 75 | 65 | 10 | 0 | 56.95 / 233.25 | 10 | 4595 |
| VAL0 | reselect | bounds | 17 | 17 | 0 | 0 | - | 0 | 57 |
| VAL0 | reselect | local | 17 | 8 | 9 | 0 | - | 0 | 140 |
| VAL0 | reselect | tree | 17 | 17 | 0 | 0 | - | 0 | 14 |
| VAL0 | swap | node | 494 | 492 | 2 | 0 | 14.70 / 14.70 | 2 | 4856 |
| VAL0 | certificate | node | 17 | 17 | 0 | 0 | - | 0 | 258 |
| VLP | first_tree | bounds | 16 | 16 | 0 | 0 | - | 0 | 96 |
| VLP | first_tree | local | 16 | 0 | 16 | 0 | - | 0 | 1586 |
| VLP | first_tree | tree | 16 | 16 | 0 | 0 | - | 0 | 150 |
| VLP | generation | node | 74 | 67 | 7 | 0 | 92.85 / 399.00 | 7 | 4500 |
| VLP | reselect | bounds | 17 | 17 | 0 | 0 | - | 0 | 57 |
| VLP | reselect | local | 17 | 9 | 8 | 0 | - | 0 | 138 |
| VLP | reselect | tree | 17 | 17 | 0 | 0 | - | 0 | 14 |
| VLP | swap | node | 500 | 499 | 1 | 0 | 16.36 / 16.36 | 1 | 4916 |
| VLP | certificate | node | 17 | 17 | 0 | 0 | - | 0 | 272 |

### 5 + 0

| arm | step | kind | solves | proved (2) | stopped (9) | other | stopped gap in H: median / max | stopped with gap >= m | seconds |
| --- | --- | --- | ---: | ---: | ---: | ---: | --- | ---: | ---: |
| VAL0 | first_tree | bounds | 16 | 16 | 0 | 0 | - | 0 | 105 |
| VAL0 | first_tree | local | 16 | 0 | 16 | 0 | - | 0 | 1582 |
| VAL0 | first_tree | tree | 16 | 16 | 0 | 0 | - | 0 | 242 |
| VAL0 | generation | node | 98 | 89 | 9 | 0 | 74.11 / 481.18 | 9 | 6598 |
| VAL0 | reselect | bounds | 20 | 20 | 0 | 0 | - | 0 | 73 |
| VAL0 | reselect | local | 20 | 11 | 9 | 0 | - | 0 | 162 |
| VAL0 | reselect | tree | 20 | 20 | 0 | 0 | - | 0 | 17 |
| VAL0 | swap | node | 616 | 604 | 12 | 0 | 68.24 / 161.53 | 12 | 13185 |
| VAL0 | certificate | node | 15 | 12 | 3 | 0 | 27.22 / 246.47 | 3 | 358 |
| VAL0 | questions | node | 54 | 46 | 8 | 0 | 20.74 / 300.16 | 8 | 845 |
| VLP | first_tree | bounds | 16 | 16 | 0 | 0 | - | 0 | 102 |
| VLP | first_tree | local | 16 | 0 | 16 | 0 | - | 0 | 1571 |
| VLP | first_tree | tree | 16 | 16 | 0 | 0 | - | 0 | 234 |
| VLP | generation | node | 92 | 78 | 14 | 0 | 77.07 / 480.68 | 14 | 7022 |
| VLP | reselect | bounds | 19 | 19 | 0 | 0 | - | 0 | 72 |
| VLP | reselect | local | 19 | 9 | 10 | 0 | - | 0 | 156 |
| VLP | reselect | tree | 19 | 19 | 0 | 0 | - | 0 | 18 |
| VLP | swap | node | 605 | 565 | 40 | 0 | 375.01 / 568.74 | 40 | 18732 |
| VLP | certificate | node | 15 | 12 | 3 | 0 | 27.45 / 247.31 | 3 | 346 |
| VLP | questions | node | 54 | 46 | 8 | 0 | 20.97 / 300.16 | 8 | 866 |

### 5 + 1

| arm | step | kind | solves | proved (2) | stopped (9) | other | stopped gap in H: median / max | stopped with gap >= m | seconds |
| --- | --- | --- | ---: | ---: | ---: | ---: | --- | ---: | ---: |
| VAL0 | first_tree | bounds | 16 | 16 | 0 | 0 | - | 0 | 108 |
| VAL0 | first_tree | local | 16 | 0 | 16 | 0 | - | 0 | 1580 |
| VAL0 | first_tree | tree | 16 | 16 | 0 | 0 | - | 0 | 170 |
| VAL0 | generation | node | 58 | 54 | 4 | 0 | 71.38 / 96.57 | 3 | 2874 |
| VAL0 | reselect | bounds | 16 | 16 | 0 | 0 | - | 0 | 55 |
| VAL0 | reselect | local | 16 | 8 | 8 | 0 | - | 0 | 136 |
| VAL0 | reselect | tree | 16 | 16 | 0 | 0 | - | 0 | 14 |
| VAL0 | swap | node | 496 | 496 | 0 | 0 | - | 0 | 3791 |
| VAL0 | other | node | 68 | 64 | 4 | 0 | 14.48 / 14.90 | 4 | 673 |
| VLP | first_tree | bounds | 16 | 16 | 0 | 0 | - | 0 | 115 |
| VLP | first_tree | local | 16 | 0 | 16 | 0 | - | 0 | 1583 |
| VLP | first_tree | tree | 16 | 16 | 0 | 0 | - | 0 | 276 |
| VLP | generation | node | 65 | 58 | 7 | 0 | 64.31 / 305.94 | 4 | 3762 |
| VLP | reselect | bounds | 17 | 17 | 0 | 0 | - | 0 | 61 |
| VLP | reselect | local | 17 | 8 | 9 | 0 | - | 0 | 146 |
| VLP | reselect | tree | 17 | 17 | 0 | 0 | - | 0 | 16 |
| VLP | swap | node | 499 | 499 | 0 | 0 | - | 0 | 4461 |
| VLP | other | node | 68 | 64 | 4 | 0 | 14.50 / 17.73 | 4 | 757 |

## R1.6 Every case where VLP and VAL0 keep a different number of meters

| point | case | VAL0 kept / n | VLP kept / n | VAL0 cabinet lines | VLP cabinet lines | VLP stopped? | VAL0 stopped? |
| --- | --- | --- | --- | --- | --- | --- | --- |
