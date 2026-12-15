# Phase P: the day-end decision rule on fixed day data, seeds 81-83 (2026-12-15)

The plan, the decision criteria and the predictions were recorded before any of these results (notes 2e52b99,
EXPERIMENTS.md, "The day-end decision rule").

## How it was made

- Rows: O4's 48 VAS day ends at 5 + 1 (`phaseO/o_x5_VAS_s81.jsonl`, `phaseO/o_x5_VAS_s8283.jsonl`).
- `experiments/node_miqp/diagnostics/leader_fixed.py` (code 5c98c38) on this PC, `--certs`, 2 workers, 60 min:
  `rules_s8183.json` here.
  - Each case's full-day data is rebuilt from VAS's logged hourly orders.
  - T_L is the entering leader with the polish at m. T_N is Algorithm 1's new tree. T_R is VAS's logged root-swapped
    leader.
  - Every candidate a rule or a margin can pick is certified as the rows certify (node_probe2.outcome), plus the full
    check (every false cabinet line).
- `leader_report.py` (code 5adcc02) wrote everything from "# Seeds 81-83" down, and the plot
  `day_end_rules_s8183.png`.
  - Code 5adcc02 also changes which candidates leader_fixed.py certifies: only those a rule or a margin picks. This
    run also certified 2 more cases, where every rule switches. No number changes.
- XD's 5 + 1 rows (phase O), VA2's (O4, the same-load reference for search-stopped trees), the 6 + 0 rows (phase O,
  arm VA = VAS's 6 + 0), and the full checks of XD's and VAS's days (phase O, O4) are as filed.
- XD's day trees equal VAS's in 48 of 48 here, so against XD reads the same as against VAS.

## Reading (by the recorded criteria; seeds 81-83 only, the criteria are judged on seeds 81-86 together)

- **The day-end margin (criterion 1): margin 0 (B) passes on seeds 81-83.** Against A (VAL):
  - MAST: +2 meters, 6 better / 3 worse;
  - cabinet lines: +6;
  - wrong certificates: 0 against 0 (also +4 exact trees, -5 false lines, right paths +5.4 pt, behind cabinets
    +9.5 pt).
- **The leader's root swap (criterion 2): dropped.** C = A and D = B in 48 of 48: under one decision rule the root swap
  changes no final tree. Its node MIQP took 12 minutes over the 48 day ends, all proved.
- **Against XD (criterion 3): B is comparable on seeds 81-83.**
  - MAST -4 meters (3 better / 2 worse); right paths +3.2 pt; behind cabinets +5.7 pt; cabinet lines +4; false lines
    -3; exact trees +2; wrong certificates 0 against 0.
  - Its 5 + 1 is worse than its own 6 + 0 in 3 cases, against XD's 1.
  - A (VAL) and C fail as before (-6 meters, -2 cabinet lines, right paths -2.2 pt, behind cabinets -3.7 pt).
- **The predictions all held.**
  1. A = VAL = VAS-M = C.
  2. B = D.
  3. B differs from A in exactly the 9 cases.
  4. B equals VAS in A2p_1 s81, M2p_1 s81, M1_1 s83 and M1_0 s82, and differs in the other 5.
- **The 9 cases where the margin decides:** 6 switches right, 2 wrong (the two smallest falls), 1 mixed.
  - **Right, 6.**
    - In 4 of them the leader's cabinet line misses one meter of the true one: A2p_1 s81 and M2p_1 s81 (30 of 31
      meters), M1_0 s82 (36 of 37), M2s_0 s81 (35 of 36). The polish moves a meter only for a gain above m, so it
      cannot add it. The new tree's search lands on the true line.
    - In M2p_0 s83 both of the leader's cabinet lines are wrong (36 meters for the true 31; 21 for the true 22): +5
      meters, +2 cabinet lines.
    - In A1_0 s82 a false 6-meter line merges two true 3-meter laterals: +3 meters.
  - **Wrong, 2.**
    - M1_1 s83 (fall 0.323): the same one-meter question the other way round. The leader holds the true 37-meter
      cabinet line, and the new tree a 36-meter one.
    - M2s_0 s82 (fall 0.884): the new tree adds a false 3-meter lateral to an exact tree.
  - **Mixed, 1.** M2p_1 s83 (fall 3.357): the new tree finds the true 22-meter cabinet line that the leader's false
    18-meter line missed. But it adds a false 19-meter line in the other cabinet: MAST -8 meters, right paths +3,
    cabinet lines +1.
- **Certificates do not move.** Every rule has 25 certified true cabinet lines and 0 wrong certificates in both tests.
  The cabinet lines the switches correct stay uncertified: the best estimate and the certified lines are kept apart,
  as the user proposed.
- **The sweep is read, not tuned.** It is not monotone. MAST is highest in [3.356, 4.022) (99.30%), because that
  interval keeps M2p_1 s83's leader (the -8 case). Right paths, cabinet lines and false lines are best at small
  margins and worst at m. The two candidate sets give the same curve on these seeds.

# Seeds 81-83: the day-end rule on fixed day data (48 VAS day ends, seeds 81-83, 5 + 1)

- Rebuild: the logged H of the new tree and of VAS's refined leader reproduced within 0.01 and VAS's tree the logged one in 48 of 48. m = 4.6.
- T_L differs from the entering leader (the polish at m moved a meter) in 0 of 48.
- The leader's root swap changed it in 5 of 48; its node MIQP ended proved (status 2) in 48 of 48, 12 minutes in all (A and B do not run it).
- Affected cases (the rules, or a margin in [0, m], pick different trees): 9: A1_0 s82, A2p_1 s81, M1_0 s82, M1_1 s83, M2p_0 s83, M2p_1 s81, M2p_1 s83, M2s_0 s81, M2s_0 s82. Every rule switches to the lower tree (a fall above m) in 2: A2p_0 s81, A2p_1 s82.
- Wrong certificates (full check) of VAS's logged day trees: 0; the rules' counts below differ only by the affected cases' candidates, each certified here.

## The predictions (recorded before any result)

1. A = VAL = VAS-M = C: A = VAL in 48, A = VAS-M in 48, A = C in 48 of 48 (the same tree).
2. B = D: 48 of 48.
3. B differs from A in: A1_0 s82, A2p_1 s81, M1_0 s82, M1_1 s83, M2p_0 s83, M2p_1 s81, M2p_1 s83, M2s_0 s81, M2s_0 s82.
4. B against VAS, the same tree in: A2p_1 s81, M1_0 s82, M1_1 s83, M2p_1 s81; a different tree in: A1_0 s82, M2p_0 s83, M2p_1 s83, M2s_0 s81, M2s_0 s82.

## 1. The rules on all 48 cases

| rule | MAST % (kept / meters) | exact trees | right paths % | behind cabinets % | cabinet lines exact | false lines | certified cabinet lines | wrong cert. (rows) | wrong cert. (full) |
| --- | --- | ---: | ---: | ---: | --- | ---: | ---: | ---: | ---: |
| A (VAL) | 99.13 (2962 / 2988) | 38 | 90.5 | 83.2 | 51 of 60 | 10 | 25 | 0 | 0 |
| B (VAL-0) | 99.20 (2964 / 2988) | 42 | 95.9 | 92.7 | 57 of 60 | 5 | 25 | 0 | 0 |
| C | 99.13 (2962 / 2988) | 38 | 90.5 | 83.2 | 51 of 60 | 10 | 25 | 0 | 0 |
| D | 99.20 (2964 / 2988) | 42 | 95.9 | 92.7 | 57 of 60 | 5 | 25 | 0 | 0 |
| VAS | 99.33 (2968 / 2988) | 40 | 92.7 | 87.0 | 53 of 60 | 8 | 25 | 0 | 0 |
| VAS-M | 99.13 (2962 / 2988) | 38 | 90.5 | 83.2 | 51 of 60 | 10 | 25 | 0 | 0 |

## 2. Paired comparisons (case by case; MAST: meters kept)

| comparison | better / worse / equal | p (sign test) | net meters | cabinet lines | false lines | exact trees | certified | wrong (full) |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| B (VAL-0) against A (VAL) (the day-end margin) | 6 / 3 / 39 | 0.25 | +2 | +6 | -5 | +4 | +0 | +0 |
| C against A (VAL) (the root swap at m) | 0 / 0 / 48 | 1.00 | +0 | +0 | +0 | +0 | +0 | +0 |
| D against B (VAL-0) (the root swap at 0) | 0 / 0 / 48 | 1.00 | +0 | +0 | +0 | +0 | +0 | +0 |
| B (VAL-0) against VAS (the consistent rule against VAS) | 3 / 2 / 43 | 0.50 | -4 | +4 | -3 | +2 | +0 | +0 |
| A (VAL) against VAS (VAL against VAS) | 1 / 4 / 43 | 0.19 | -6 | -2 | +2 | -2 | +0 | +0 |

## 3. Every affected case

| case | H T_L | T_L - T_N | T_L - T_R | L0 - T_R | picks A / B / C / D / VAS / VAS-M |
| --- | ---: | ---: | ---: | ---: | --- |
| A1_0 s82 | 3682.509 | 1.322 | 0.000 | 0.000 | T_L / T_N / T_L / T_N / T_R / T_L |
| A2p_1 s81 | 5434.520 | 3.081 | 3.081 | 3.081 | T_L / T_N / T_L / T_N / T_R / T_L |
| M1_0 s82 | 3720.168 | 3.093 | 3.093 | 3.093 | T_L / T_N / T_L / T_N / T_R / T_L |
| M1_1 s83 | 3826.572 | 0.323 | 0.323 | 0.323 | T_L / T_N / T_L / T_N / T_R / T_L |
| M2p_0 s83 | 5365.614 | 4.022 | 3.521 | 3.521 | T_L / T_N / T_L / T_N / T_R / T_L |
| M2p_1 s81 | 5436.176 | 0.495 | 0.495 | 0.495 | T_L / T_N / T_L / T_N / T_R / T_L |
| M2p_1 s83 | 5379.613 | 3.357 | 0.000 | 0.000 | T_L / T_N / T_L / T_N / T_R / T_L |
| M2s_0 s81 | 4958.685 | 3.318 | 0.000 | 0.000 | T_L / T_N / T_L / T_N / T_R / T_L |
| M2s_0 s82 | 5075.049 | 0.884 | 0.000 | 0.000 | T_L / T_N / T_L / T_N / T_R / T_L |

Each candidate (T_R = T_N or T_R = T_L marked; MAST: meters kept / all; certificates: certified true cabinet lines, wrong in the rows' test, wrong in the full check):

| case | candidate | H | MAST | right paths | cabinet lines exact | true / false lines | certified | wrong (rows) | wrong (full) |
| --- | --- | ---: | --- | --- | --- | --- | ---: | ---: | ---: |
| A1_0 s82 | T_L = T_R | 3682.509 | 49 / 52 | 46 / 52 | 1 of 1 | 16 / 1 | 1 | 0 | 0 |
| A1_0 s82 | T_N | 3681.187 | 52 / 52 | 52 / 52 | 1 of 1 | 18 / 0 | 1 | 0 | 0 |
| A2p_1 s81 | T_L | 5434.520 | 73 / 74 | 43 / 74 | 1 of 2 | 27 / 1 | 0 | 0 | 0 |
| A2p_1 s81 | T_N = T_R | 5431.439 | 74 / 74 | 74 / 74 | 2 of 2 | 28 / 0 | 0 | 0 | 0 |
| M1_0 s82 | T_L | 3720.168 | 51 / 52 | 15 / 52 | 0 of 1 | 17 / 1 | 0 | 0 | 0 |
| M1_0 s82 | T_N = T_R | 3717.075 | 52 / 52 | 52 / 52 | 1 of 1 | 18 / 0 | 0 | 0 | 0 |
| M1_1 s83 | T_L | 3826.572 | 52 / 52 | 52 / 52 | 1 of 1 | 18 / 0 | 0 | 0 | 0 |
| M1_1 s83 | T_N = T_R | 3826.249 | 51 / 52 | 15 / 52 | 0 of 1 | 17 / 1 | 0 | 0 | 0 |
| M2p_0 s83 | T_L | 5365.614 | 69 / 74 | 17 / 74 | 0 of 2 | 26 / 2 | 0 | 0 | 0 |
| M2p_0 s83 | T_N | 5361.592 | 74 / 74 | 74 / 74 | 2 of 2 | 28 / 0 | 0 | 0 | 0 |
| M2p_0 s83 | T_R | 5362.093 | 73 / 74 | 21 / 74 | 0 of 2 | 26 / 2 | 0 | 0 | 0 |
| M2p_1 s81 | T_L | 5436.176 | 73 / 74 | 43 / 74 | 1 of 2 | 27 / 1 | 0 | 0 | 0 |
| M2p_1 s81 | T_N = T_R | 5435.681 | 74 / 74 | 74 / 74 | 2 of 2 | 28 / 0 | 0 | 0 | 0 |
| M2p_1 s83 | T_L = T_R | 5379.613 | 70 / 74 | 52 / 74 | 1 of 2 | 27 / 1 | 0 | 0 | 0 |
| M2p_1 s83 | T_N | 5376.256 | 62 / 74 | 55 / 74 | 2 of 2 | 28 / 1 | 0 | 0 | 0 |
| M2s_0 s81 | T_L = T_R | 4958.685 | 67 / 68 | 32 / 68 | 1 of 2 | 24 / 1 | 1 | 0 | 0 |
| M2s_0 s81 | T_N | 4955.367 | 68 / 68 | 68 / 68 | 2 of 2 | 25 / 0 | 1 | 0 | 0 |
| M2s_0 s82 | T_L = T_R | 5075.049 | 68 / 68 | 68 / 68 | 2 of 2 | 25 / 0 | 0 | 0 | 0 |
| M2s_0 s82 | T_N | 5074.165 | 67 / 68 | 65 / 68 | 2 of 2 | 25 / 1 | 0 | 0 | 0 |

## 4. What differs between the leader and the lower tree (the tree B or D picks)

- **A1_0 s82** (T_L to T_N, H 1.322 lower; MAST 49 to 52 of 52; cabinet lines 1 to 1; false lines 1 to 0):
  - only in T_L: 6 meters (3-33), false
  - only in T_N: 3 meters (3-5), true; 3 meters (31-33), true
  - meters whose path becomes right: [3, 4, 5, 31, 32, 33]; becomes wrong: none
- **A2p_1 s81** (T_L to T_N, H 3.081 lower; MAST 73 to 74 of 74; cabinet lines 1 to 2; false lines 1 to 0):
  - only in T_L: 30 meters (0-66), false
  - only in T_N: 31 meters (0-66), true, a true cabinet line
  - meters whose path becomes right: [0, 1, 2, 3, 4, 5, 6, 12, 13, 14, 15, 36, 37, 38, 39, 40, 49, 50, 51, 52, 53, 54, 55, 56, 57, 61, 62, 63, 64, 65, 66]; becomes wrong: none
- **M1_0 s82** (T_L to T_N, H 3.093 lower; MAST 51 to 52 of 52; cabinet lines 0 to 1; false lines 1 to 0):
  - only in T_L: 36 meters (3-51), false
  - only in T_N: 37 meters (3-51), true, a true cabinet line
  - meters whose path becomes right: [3, 4, 5, 6, 7, 8, 9, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26, 27, 28, 29, 30, 31, 32, 33, 34, 35, 36, 37, 38, 39, 40, 46, 47, 48, 49, 50, 51]; becomes wrong: none
- **M1_1 s83** (T_L to T_N, H 0.323 lower; MAST 52 to 51 of 52; cabinet lines 1 to 0; false lines 0 to 1):
  - only in T_L: 37 meters (3-51), true, a true cabinet line
  - only in T_N: 36 meters (3-51), false
  - meters whose path becomes right: none; becomes wrong: [3, 4, 5, 6, 7, 8, 9, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26, 27, 28, 29, 30, 31, 32, 33, 34, 35, 36, 37, 38, 39, 40, 46, 47, 48, 49, 50, 51]
- **M2p_0 s83** (T_L to T_N, H 4.022 lower; MAST 69 to 74 of 74; cabinet lines 0 to 2; false lines 2 to 0):
  - only in T_L: 36 meters (0-70), false; 21 meters (16-73), false
  - only in T_N: 31 meters (0-66), true, a true cabinet line; 22 meters (16-73), true, a true cabinet line
  - meters whose path becomes right: [0, 1, 2, 3, 4, 5, 6, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 28, 29, 30, 31, 36, 37, 38, 39, 40, 45, 46, 47, 48, 49, 50, 51, 52, 53, 54, 55, 56, 57, 58, 59, 60, 61, 62, 63, 64, 65, 66, 67, 68, 69, 70, 71, 72, 73]; becomes wrong: none
- **M2p_1 s81** (T_L to T_N, H 0.495 lower; MAST 73 to 74 of 74; cabinet lines 1 to 2; false lines 1 to 0):
  - only in T_L: 30 meters (0-66), false
  - only in T_N: 31 meters (0-66), true, a true cabinet line
  - meters whose path becomes right: [0, 1, 2, 3, 4, 5, 6, 12, 13, 14, 15, 36, 37, 38, 39, 40, 49, 50, 51, 52, 53, 54, 55, 56, 57, 61, 62, 63, 64, 65, 66]; becomes wrong: none
- **M2p_1 s83** (T_L to T_N, H 3.357 lower; MAST 70 to 62 of 74; cabinet lines 1 to 2; false lines 1 to 1):
  - only in T_L: 18 meters (16-73), false
  - only in T_N: 22 meters (16-73), true, a true cabinet line; 19 meters (12-61), false
  - meters whose path becomes right: [16, 17, 18, 19, 20, 21, 22, 23, 28, 29, 30, 31, 45, 46, 47, 48, 58, 59, 60, 71, 72, 73]; becomes wrong: [12, 13, 14, 15, 36, 37, 38, 39, 40, 49, 50, 51, 52, 53, 54, 55, 56, 57, 61]
- **M2s_0 s81** (T_L to T_N, H 3.318 lower; MAST 67 to 68 of 68; cabinet lines 1 to 2; false lines 1 to 0):
  - only in T_L: 35 meters (0-67), false
  - only in T_N: 36 meters (0-67), true, a true cabinet line
  - meters whose path becomes right: [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 24, 25, 26, 27, 30, 31, 32, 33, 43, 44, 45, 46, 48, 49, 50, 51, 52, 53, 54, 55, 56, 63, 64, 65, 66, 67]; becomes wrong: none
- **M2s_0 s82** (T_L to T_N, H 0.884 lower; MAST 68 to 67 of 68; cabinet lines 2 to 2; false lines 0 to 1):
  - only in T_L: none
  - only in T_N: 3 meters (1-3), false
  - meters whose path becomes right: none; becomes wrong: [1, 2, 3]

## 5. The margin sweep (a case switches when its fall exceeds the margin)

| candidates | margin | MAST % | right paths % | cabinet lines | false lines | wrong cert. (full) |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| {T_L, T_N} | [0.000, 0.323) | 99.20 | 95.9 | 57 | 5 | 0 |
| {T_L, T_N} | [0.323, 0.495) | 99.23 | 97.1 | 58 | 4 | 0 |
| {T_L, T_N} | [0.495, 0.884) | 99.20 | 96.1 | 57 | 5 | 0 |
| {T_L, T_N} | [0.884, 1.322) | 99.23 | 96.2 | 57 | 4 | 0 |
| {T_L, T_N} | [1.322, 3.081) | 99.13 | 96.0 | 57 | 5 | 0 |
| {T_L, T_N} | [3.081, 3.093) | 99.10 | 94.9 | 56 | 6 | 0 |
| {T_L, T_N} | [3.093, 3.318) | 99.06 | 93.7 | 55 | 7 | 0 |
| {T_L, T_N} | [3.318, 3.356) | 99.03 | 92.5 | 54 | 8 | 0 |
| {T_L, T_N} | [3.356, 4.022) | 99.30 | 92.4 | 53 | 8 | 0 |
| {T_L, T_N} | [4.022, 4.600] | 99.13 | 90.5 | 51 | 10 | 0 |
| {T_L, T_N, T_R} | [0.000, 0.323) | 99.20 | 95.9 | 57 | 5 | 0 |
| {T_L, T_N, T_R} | [0.323, 0.495) | 99.23 | 97.1 | 58 | 4 | 0 |
| {T_L, T_N, T_R} | [0.495, 0.884) | 99.20 | 96.1 | 57 | 5 | 0 |
| {T_L, T_N, T_R} | [0.884, 1.322) | 99.23 | 96.2 | 57 | 4 | 0 |
| {T_L, T_N, T_R} | [1.322, 3.081) | 99.13 | 96.0 | 57 | 5 | 0 |
| {T_L, T_N, T_R} | [3.081, 3.093) | 99.10 | 94.9 | 56 | 6 | 0 |
| {T_L, T_N, T_R} | [3.093, 3.318) | 99.06 | 93.7 | 55 | 7 | 0 |
| {T_L, T_N, T_R} | [3.318, 3.356) | 99.03 | 92.5 | 54 | 8 | 0 |
| {T_L, T_N, T_R} | [3.356, 4.022) | 99.30 | 92.4 | 53 | 8 | 0 |
| {T_L, T_N, T_R} | [4.022, 4.600] | 99.13 | 90.5 | 51 | 10 | 0 |

Plot: rules_s8183.png

## Against XD at 5 + 1 (phase O's reading; XD's own day from its own start)

XD: 48 cases; its 5 + 1 worse than its own 6 + 0 in 1. Wrong certificates (full check) of XD's day trees: 0.

**A (VAL) against XD:** not comparable

| criterion | result |
| --- | --- |
| MAST | **FAIL** (-6 of 2988, better 1 / worse 4) |
| right paths | **FAIL** (-2.2 pt) |
| behind cabinets | **FAIL** (-3.7 pt) |
| exact trees | pass (-2) |
| false lines | pass (+2) |
| cabinet lines | **FAIL** (-2) |
| certified | pass (+0) |
| wrong cert. (full) | pass (0 against 0) |
| search-stopped (vs the same-load reference) | pass (9 against 10; XD 8) |
| complete | pass (48 of 48) |
| 5 + 1 vs own 6 + 0 | pass (worse 2 (better 14) against XD's 1) |

**B (VAL-0) against XD:** COMPARABLE

| criterion | result |
| --- | --- |
| MAST | pass (-4 of 2988, better 3 / worse 2) |
| right paths | pass (+3.2 pt) |
| behind cabinets | pass (+5.7 pt) |
| exact trees | pass (+2) |
| false lines | pass (-3) |
| cabinet lines | pass (+4) |
| certified | pass (+0) |
| wrong cert. (full) | pass (0 against 0) |
| search-stopped (vs the same-load reference) | pass (9 against 10; XD 8) |
| complete | pass (48 of 48) |
| 5 + 1 vs own 6 + 0 | pass (worse 3 (better 14) against XD's 1) |

**C against XD:** not comparable

| criterion | result |
| --- | --- |
| MAST | **FAIL** (-6 of 2988, better 1 / worse 4) |
| right paths | **FAIL** (-2.2 pt) |
| behind cabinets | **FAIL** (-3.7 pt) |
| exact trees | pass (-2) |
| false lines | pass (+2) |
| cabinet lines | **FAIL** (-2) |
| certified | pass (+0) |
| wrong cert. (full) | pass (0 against 0) |
| search-stopped (vs the same-load reference) | pass (9 against 10; XD 8) |
| complete | pass (48 of 48) |
| 5 + 1 vs own 6 + 0 | pass (worse 2 (better 14) against XD's 1) |

**D against XD:** COMPARABLE

| criterion | result |
| --- | --- |
| MAST | pass (-4 of 2988, better 3 / worse 2) |
| right paths | pass (+3.2 pt) |
| behind cabinets | pass (+5.7 pt) |
| exact trees | pass (+2) |
| false lines | pass (-3) |
| cabinet lines | pass (+4) |
| certified | pass (+0) |
| wrong cert. (full) | pass (0 against 0) |
| search-stopped (vs the same-load reference) | pass (9 against 10; XD 8) |
| complete | pass (48 of 48) |
| 5 + 1 vs own 6 + 0 | pass (worse 3 (better 14) against XD's 1) |

**VAS against XD:** COMPARABLE

| criterion | result |
| --- | --- |
| MAST | pass (+0 of 2988, better 0 / worse 0) |
| right paths | pass (+0.0 pt) |
| behind cabinets | pass (+0.0 pt) |
| exact trees | pass (+0) |
| false lines | pass (+0) |
| cabinet lines | pass (+0) |
| certified | pass (+0) |
| wrong cert. (full) | pass (0 against 0) |
| search-stopped (vs the same-load reference) | pass (9 against 10; XD 8) |
| complete | pass (48 of 48) |
| 5 + 1 vs own 6 + 0 | pass (worse 1 (better 13) against XD's 1) |

**VAS-M against XD:** not comparable

| criterion | result |
| --- | --- |
| MAST | **FAIL** (-6 of 2988, better 1 / worse 4) |
| right paths | **FAIL** (-2.2 pt) |
| behind cabinets | **FAIL** (-3.7 pt) |
| exact trees | pass (-2) |
| false lines | pass (+2) |
| cabinet lines | **FAIL** (-2) |
| certified | pass (+0) |
| wrong cert. (full) | pass (0 against 0) |
| search-stopped (vs the same-load reference) | pass (9 against 10; XD 8) |
| complete | pass (48 of 48) |
| 5 + 1 vs own 6 + 0 | pass (worse 2 (better 14) against XD's 1) |

