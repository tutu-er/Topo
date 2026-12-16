# Phase P: the day-end decision rule on fixed day data, seeds 84-86 (2026-12-16)

The plan, the decision criteria and the predictions were recorded before any of these results (notes 2e52b99,
EXPERIMENTS.md, "The day-end decision rule"). The criteria are judged on seeds 81-86 together:
`DAY_END_RULES_s8186.md`. Seeds 81-83 alone: `DAY_END_RULES_s8183.md`.

## How it was made

- Rows: run 1's 48 VAS day ends at 5 + 1 (`p_x5_VAS_s8486.jsonl`), each from VAS's own 5 + 0 start.
- `experiments/node_miqp/diagnostics/leader_fixed.py` (code 5adcc02), group `p_rules_s8486` of run 1 on the server,
  `--certs`, 16 workers, 7 minutes: `rules_s8486.json` here, and the rows of each rule (`A_s8486.jsonl`,
  `B_s8486.jsonl`, `C_s8486.jsonl`, `D_s8486.jsonl`, `VASM_s8486.jsonl`).
  - Each case's full-day data is rebuilt from VAS's logged hourly orders.
  - T_L is the entering leader with the polish at m. T_N is Algorithm 1's new tree. T_R is VAS's logged root-swapped
    leader.
  - Every candidate a rule or a margin can pick is certified as the rows certify, plus the full check (every false
    cabinet line).
- `leader_report.py` wrote everything from "# Seeds 84-86" down, and the plot `day_end_rules_s8486.png`.
  - XD's own 5 + 1 (`p_x5_XD_s8486.jsonl`, the same run and load), VAS's 6 + 0 (`p_6d_dev_s8486.jsonl`), and the full
    checks of both days (`wrong_p_x5_VAS_s8486.log`, `wrong_p_x5_XD_s8486.log`).

## Reading (seeds 84-86 only)

- **The day-end margin: margin 0 (B) beats A (VAL).** +12 meters (6 better / 2 worse), +5 cabinet lines (50 against
  45 of 60), -7 false lines, +4 exact trees, wrong certificates 0 against 0.
- **The leader's root swap changes nothing that counts.** C = A in 48 of 48. D differs from B in one tree (M2p_1 s84:
  D takes T_R, 0.668 below T_L, a different false line of the same accuracy: 68 meters, no cabinet line, 2 false
  lines each); D against B is 0 better / 0 worse. Its node MIQP: 13 minutes, all proved.
- **Against XD:** B and D are comparable (+1 meter, 2 better / 2 worse; right paths +2.5 pt; behind cabinets +4.5 pt;
  cabinet lines +3; false lines -4; exact trees +1; 5 + 1 worse than its own 6 + 0 in 2 cases against XD's 1). A, C
  and VAS-M are not (-11 meters, 1 better / 5 worse; cabinet lines -2; own 6 + 0 worse in 4). VAS is comparable.
- **The 10 affected cases:**
  - 6 switches right in MAST: M1_1 s86 and A1_1 s85 (the leader's cabinet line misses 1 and 3 meters; the new tree
    has the true line), A2p_0 s85 and A2p_1 s86 (one or both cabinet lines wrong by a meter), A2s2_0 s86 and
    M2s_1 s86 (a false 10- or 6-meter line dropped). A seventh, M2s_0 s85, corrects a cabinet line with one meter too
    many, with no MAST change.
  - 2 wrong: A2s2_1 s84 (0.268: loses a true cabinet line, -1 meter) and A2p_0 s86 (0.215: one false 19-meter line
    for another, -1 meter).
  - M2p_1 s84: only D switches (to T_R), no change in any measure.
  - In 4 more cases every rule switches (the new tree is more than m below the leader).
- **Predictions:** 1 held (A = VAL = VAS-M = C in 48 of 48). 2 held in accuracy but not in trees: B = D in 47 of 48
  (M2p_1 s84 above). 3 and 4 were stated for seeds 81-83 only.
- **The sweep** is close to monotone here: MAST 98.06-98.09% from 0 to 3.155, then down to 97.66% at m; right paths,
  cabinet lines and false lines are best at small margins and worst at m. Read, not tuned.

# Seeds 84-86: the day-end rule on fixed day data (48 VAS day ends, seeds 84-86, 5 + 1)

- Rebuild: the logged H of the new tree and of VAS's refined leader reproduced within 0.01 and VAS's tree the logged one in 48 of 48. m = 4.6.
- T_L differs from the entering leader (the polish at m moved a meter) in 0 of 48.
- The leader's root swap changed it in 5 of 48; its node MIQP ended proved (status 2) in 48 of 48, 13 minutes in all (A and B do not run it).
- Affected cases (the rules, or a margin in [0, m], pick different trees): 10: A1_1 s85, A2p_0 s85, A2p_0 s86, A2p_1 s86, A2s2_0 s86, A2s2_1 s84, M1_1 s86, M2p_1 s84, M2s_0 s85, M2s_1 s86. Every rule switches to the lower tree (a fall above m) in 4: A2p_1 s85, A2s2_0 s84, M2p_1 s86, M2s_0 s84.
- Wrong certificates (full check) of VAS's logged day trees: 0; the rules' counts below differ only by the affected cases' candidates, each certified here.

## The predictions (recorded before any result)

1. A = VAL = VAS-M = C: A = VAL in 48, A = VAS-M in 48, A = C in 48 of 48 (the same tree).
2. B = D: 47 of 48.
3. B differs from A in: A1_1 s85, A2p_0 s85, A2p_0 s86, A2p_1 s86, A2s2_0 s86, A2s2_1 s84, M1_1 s86, M2s_0 s85, M2s_1 s86.
4. B against VAS, the same tree in: A1_1 s85, A2p_0 s85, M1_1 s86; a different tree in: A2p_0 s86, A2p_1 s86, A2s2_0 s86, A2s2_1 s84, M2p_1 s84, M2s_0 s85, M2s_1 s86.

## 1. The rules on all 48 cases

| rule | MAST % (kept / meters) | exact trees | right paths % | behind cabinets % | cabinet lines exact | false lines | certified cabinet lines | wrong cert. (rows) | wrong cert. (full) |
| --- | --- | ---: | ---: | ---: | --- | ---: | ---: | ---: | ---: |
| A (VAL) | 97.66 (2918 / 2988) | 28 | 84.1 | 72.5 | 45 of 60 | 16 | 27 | 0 | 0 |
| B (VAL-0) | 98.06 (2930 / 2988) | 32 | 89.8 | 82.2 | 50 of 60 | 9 | 27 | 0 | 0 |
| C | 97.66 (2918 / 2988) | 28 | 84.1 | 72.5 | 45 of 60 | 16 | 27 | 0 | 0 |
| D | 98.06 (2930 / 2988) | 32 | 89.8 | 82.2 | 50 of 60 | 9 | 27 | 0 | 0 |
| VAS | 97.82 (2923 / 2988) | 30 | 87.5 | 78.7 | 48 of 60 | 13 | 27 | 0 | 0 |
| VAS-M | 97.66 (2918 / 2988) | 28 | 84.1 | 72.5 | 45 of 60 | 16 | 27 | 0 | 0 |

## 2. Paired comparisons (case by case; MAST: meters kept)

| comparison | better / worse / equal | p (sign test) | net meters | cabinet lines | false lines | exact trees | certified | wrong (full) |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| B (VAL-0) against A (VAL) (the day-end margin) | 6 / 2 / 40 | 0.14 | +12 | +5 | -7 | +4 | +0 | +0 |
| C against A (VAL) (the root swap at m) | 0 / 0 / 48 | 1.00 | +0 | +0 | +0 | +0 | +0 | +0 |
| D against B (VAL-0) (the root swap at 0) | 0 / 0 / 48 | 1.00 | +0 | +0 | +0 | +0 | +0 | +0 |
| B (VAL-0) against VAS (the consistent rule against VAS) | 3 / 2 / 43 | 0.50 | +7 | +2 | -4 | +2 | +0 | +0 |
| A (VAL) against VAS (VAL against VAS) | 0 / 3 / 45 | 0.12 | -5 | -3 | +3 | -2 | +0 | +0 |

## 3. Every affected case

| case | H T_L | T_L - T_N | T_L - T_R | L0 - T_R | picks A / B / C / D / VAS / VAS-M |
| --- | ---: | ---: | ---: | ---: | --- |
| A1_1 s85 | 3781.736 | 3.155 | 3.155 | 3.155 | T_L / T_N / T_L / T_N / T_R / T_L |
| A2p_0 s85 | 5338.275 | 0.265 | 0.265 | 0.265 | T_L / T_N / T_L / T_N / T_R / T_L |
| A2p_0 s86 | 5315.139 | 0.215 | 0.000 | 0.000 | T_L / T_N / T_L / T_N / T_R / T_L |
| A2p_1 s86 | 5374.862 | 0.305 | 0.000 | 0.000 | T_L / T_N / T_L / T_N / T_R / T_L |
| A2s2_0 s86 | 4857.021 | 4.527 | 0.000 | 0.000 | T_L / T_N / T_L / T_N / T_R / T_L |
| A2s2_1 s84 | 4968.352 | 0.268 | 0.000 | 0.000 | T_L / T_N / T_L / T_N / T_R / T_L |
| M1_1 s86 | 3843.550 | 4.541 | 4.541 | 4.541 | T_L / T_N / T_L / T_N / T_R / T_L |
| M2p_1 s84 | 5317.803 | -11.802 | 0.668 | 0.668 | T_L / T_L / T_L / T_R / T_R / T_L |
| M2s_0 s85 | 4978.262 | 1.843 | 0.000 | 0.000 | T_L / T_N / T_L / T_N / T_R / T_L |
| M2s_1 s86 | 4904.596 | 4.520 | 0.000 | 0.000 | T_L / T_N / T_L / T_N / T_R / T_L |

Each candidate (T_R = T_N or T_R = T_L marked; MAST: meters kept / all; certificates: certified true cabinet lines, wrong in the rows' test, wrong in the full check):

| case | candidate | H | MAST | right paths | cabinet lines exact | true / false lines | certified | wrong (rows) | wrong (full) |
| --- | --- | ---: | --- | --- | --- | --- | ---: | ---: | ---: |
| A1_1 s85 | T_L | 3781.736 | 48 / 52 | 15 / 52 | 0 of 1 | 16 / 1 | 0 | 0 | 0 |
| A1_1 s85 | T_N = T_R | 3778.581 | 51 / 52 | 49 / 52 | 1 of 1 | 17 / 0 | 0 | 0 | 0 |
| A2p_0 s85 | T_L | 5338.275 | 73 / 74 | 43 / 74 | 1 of 2 | 27 / 1 | 1 | 0 | 0 |
| A2p_0 s85 | T_N = T_R | 5338.010 | 74 / 74 | 74 / 74 | 2 of 2 | 28 / 0 | 1 | 0 | 0 |
| A2p_0 s86 | T_L = T_R | 5315.139 | 71 / 74 | 52 / 74 | 1 of 2 | 27 / 1 | 1 | 0 | 0 |
| A2p_0 s86 | T_N | 5314.924 | 70 / 74 | 52 / 74 | 1 of 2 | 27 / 1 | 1 | 0 | 0 |
| A2p_1 s86 | T_L = T_R | 5374.862 | 73 / 74 | 21 / 74 | 0 of 2 | 26 / 2 | 0 | 0 | 0 |
| A2p_1 s86 | T_N | 5374.557 | 74 / 74 | 74 / 74 | 2 of 2 | 28 / 0 | 0 | 0 | 0 |
| A2s2_0 s86 | T_L = T_R | 4857.021 | 63 / 68 | 58 / 68 | 2 of 2 | 25 / 1 | 2 | 0 | 0 |
| A2s2_0 s86 | T_N | 4852.494 | 68 / 68 | 68 / 68 | 2 of 2 | 25 / 0 | 2 | 0 | 0 |
| A2s2_1 s84 | T_L = T_R | 4968.352 | 68 / 68 | 68 / 68 | 2 of 2 | 25 / 0 | 1 | 0 | 0 |
| A2s2_1 s84 | T_N | 4968.084 | 67 / 68 | 31 / 68 | 1 of 2 | 24 / 1 | 1 | 0 | 0 |
| M1_1 s86 | T_L | 3843.550 | 51 / 52 | 15 / 52 | 0 of 1 | 17 / 1 | 0 | 0 | 0 |
| M1_1 s86 | T_N = T_R | 3839.009 | 52 / 52 | 52 / 52 | 1 of 1 | 18 / 0 | 0 | 0 | 0 |
| M2p_1 s84 | T_L | 5317.803 | 68 / 74 | 21 / 74 | 0 of 2 | 26 / 2 | 0 | 0 | 0 |
| M2p_1 s84 | T_N | 5329.605 | 51 / 74 | 21 / 74 | 0 of 2 | 26 / 1 | None | None | - |
| M2p_1 s84 | T_R | 5317.135 | 68 / 74 | 21 / 74 | 0 of 2 | 26 / 2 | 0 | 0 | 0 |
| M2s_0 s85 | T_L = T_R | 4978.262 | 66 / 68 | 29 / 68 | 1 of 2 | 23 / 1 | 1 | 0 | 0 |
| M2s_0 s85 | T_N | 4976.419 | 66 / 68 | 65 / 68 | 2 of 2 | 24 / 0 | 1 | 0 | 0 |
| M2s_1 s86 | T_L = T_R | 4904.596 | 65 / 68 | 62 / 68 | 2 of 2 | 25 / 1 | 0 | 0 | 0 |
| M2s_1 s86 | T_N | 4900.076 | 68 / 68 | 68 / 68 | 2 of 2 | 25 / 0 | 0 | 0 | 0 |

## 4. What differs between the leader and the lower tree (the tree B or D picks)

- **A1_1 s85** (T_L to T_N, H 3.155 lower; MAST 48 to 51 of 52; cabinet lines 0 to 1; false lines 1 to 0):
  - only in T_L: 34 meters (3-51), false
  - only in T_N: 37 meters (3-51), true, a true cabinet line
  - meters whose path becomes right: [3, 4, 5, 6, 7, 8, 9, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26, 27, 28, 29, 30, 31, 32, 33, 34, 35, 36, 40, 46, 47, 48, 49, 50, 51]; becomes wrong: none
- **A2p_0 s85** (T_L to T_N, H 0.265 lower; MAST 73 to 74 of 74; cabinet lines 1 to 2; false lines 1 to 0):
  - only in T_L: 30 meters (0-66), false
  - only in T_N: 31 meters (0-66), true, a true cabinet line
  - meters whose path becomes right: [0, 1, 2, 3, 4, 5, 6, 12, 13, 14, 15, 36, 37, 38, 39, 40, 49, 50, 51, 52, 53, 54, 55, 56, 57, 61, 62, 63, 64, 65, 66]; becomes wrong: none
- **A2p_0 s86** (T_L to T_N, H 0.215 lower; MAST 71 to 70 of 74; cabinet lines 1 to 1; false lines 1 to 1):
  - only in T_L: 19 meters (16-73), false
  - only in T_N: 18 meters (16-73), false
  - meters whose path becomes right: none; becomes wrong: none
- **A2p_1 s86** (T_L to T_N, H 0.305 lower; MAST 73 to 74 of 74; cabinet lines 0 to 2; false lines 2 to 0):
  - only in T_L: 32 meters (0-66), false; 21 meters (16-73), false
  - only in T_N: 31 meters (0-66), true, a true cabinet line; 22 meters (16-73), true, a true cabinet line
  - meters whose path becomes right: [0, 1, 2, 3, 4, 5, 6, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 28, 29, 30, 31, 36, 37, 38, 39, 40, 45, 46, 47, 48, 49, 50, 51, 52, 53, 54, 55, 56, 57, 58, 59, 60, 61, 62, 63, 64, 65, 66, 71, 72, 73]; becomes wrong: none
- **A2s2_0 s86** (T_L to T_N, H 4.527 lower; MAST 63 to 68 of 68; cabinet lines 2 to 2; false lines 1 to 0):
  - only in T_L: 10 meters (14-23), false
  - only in T_N: none
  - meters whose path becomes right: [14, 15, 16, 17, 18, 19, 20, 21, 22, 23]; becomes wrong: none
- **A2s2_1 s84** (T_L to T_N, H 0.268 lower; MAST 68 to 67 of 68; cabinet lines 2 to 1; false lines 0 to 1):
  - only in T_L: 36 meters (0-67), true, a true cabinet line
  - only in T_N: 37 meters (0-67), false
  - meters whose path becomes right: none; becomes wrong: [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 24, 25, 26, 27, 29, 30, 31, 32, 33, 43, 44, 45, 46, 48, 49, 50, 51, 52, 53, 54, 55, 56, 63, 64, 65, 66, 67]
- **M1_1 s86** (T_L to T_N, H 4.541 lower; MAST 51 to 52 of 52; cabinet lines 0 to 1; false lines 1 to 0):
  - only in T_L: 36 meters (3-51), false
  - only in T_N: 37 meters (3-51), true, a true cabinet line
  - meters whose path becomes right: [3, 4, 5, 6, 7, 8, 9, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26, 27, 28, 29, 30, 31, 32, 33, 34, 35, 36, 37, 38, 39, 40, 46, 47, 48, 49, 50, 51]; becomes wrong: none
- **M2p_1 s84** (T_L to T_R, H 0.668 lower; MAST 68 to 68 of 74; cabinet lines 0 to 0; false lines 2 to 2):
  - only in T_L: 35 meters (0-66), false
  - only in T_R: 31 meters (0-66), false
  - meters whose path becomes right: none; becomes wrong: none
- **M2s_0 s85** (T_L to T_N, H 1.843 lower; MAST 66 to 66 of 68; cabinet lines 1 to 2; false lines 1 to 0):
  - only in T_L: 37 meters (0-67), false
  - only in T_N: 36 meters (0-67), true, a true cabinet line
  - meters whose path becomes right: [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 24, 25, 26, 27, 30, 31, 32, 33, 43, 44, 45, 46, 48, 49, 50, 51, 52, 53, 54, 55, 56, 63, 64, 65, 66, 67]; becomes wrong: none
- **M2s_1 s86** (T_L to T_N, H 4.520 lower; MAST 65 to 68 of 68; cabinet lines 2 to 2; false lines 1 to 0):
  - only in T_L: 6 meters (57-62), false
  - only in T_N: none
  - meters whose path becomes right: [57, 58, 59, 60, 61, 62]; becomes wrong: none

## 5. The margin sweep (a case switches when its fall exceeds the margin)

| candidates | margin | MAST % | right paths % | cabinet lines | false lines | wrong cert. (full) |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| {T_L, T_N} | [0.000, 0.214) | 98.06 | 89.8 | 50 | 9 | 0 |
| {T_L, T_N} | [0.214, 0.265) | 98.09 | 89.8 | 50 | 9 | 0 |
| {T_L, T_N} | [0.265, 0.268) | 98.06 | 88.8 | 49 | 10 | 0 |
| {T_L, T_N} | [0.268, 0.306) | 98.09 | 90.0 | 50 | 9 | 0 |
| {T_L, T_N} | [0.306, 0.668) | 98.06 | 88.2 | 48 | 11 | 0 |
| {T_L, T_N} | [0.668, 1.842) | 98.06 | 88.2 | 48 | 11 | 0 |
| {T_L, T_N} | [1.842, 3.155) | 98.06 | 87.0 | 47 | 12 | 0 |
| {T_L, T_N} | [3.155, 4.520) | 97.96 | 85.9 | 46 | 13 | 0 |
| {T_L, T_N} | [4.520, 4.527) | 97.86 | 85.7 | 46 | 14 | 0 |
| {T_L, T_N} | [4.527, 4.541) | 97.69 | 85.3 | 46 | 15 | 0 |
| {T_L, T_N} | [4.541, 4.600] | 97.66 | 84.1 | 45 | 16 | 0 |
| {T_L, T_N, T_R} | [0.000, 0.214) | 98.06 | 89.8 | 50 | 9 | 0 |
| {T_L, T_N, T_R} | [0.214, 0.265) | 98.09 | 89.8 | 50 | 9 | 0 |
| {T_L, T_N, T_R} | [0.265, 0.268) | 98.06 | 88.8 | 49 | 10 | 0 |
| {T_L, T_N, T_R} | [0.268, 0.306) | 98.09 | 90.0 | 50 | 9 | 0 |
| {T_L, T_N, T_R} | [0.306, 0.668) | 98.06 | 88.2 | 48 | 11 | 0 |
| {T_L, T_N, T_R} | [0.668, 1.842) | 98.06 | 88.2 | 48 | 11 | 0 |
| {T_L, T_N, T_R} | [1.842, 3.155) | 98.06 | 87.0 | 47 | 12 | 0 |
| {T_L, T_N, T_R} | [3.155, 4.520) | 97.96 | 85.9 | 46 | 13 | 0 |
| {T_L, T_N, T_R} | [4.520, 4.527) | 97.86 | 85.7 | 46 | 14 | 0 |
| {T_L, T_N, T_R} | [4.527, 4.541) | 97.69 | 85.3 | 46 | 15 | 0 |
| {T_L, T_N, T_R} | [4.541, 4.600] | 97.66 | 84.1 | 45 | 16 | 0 |

Plot: day_end_rules_s8486.png

## Against XD at 5 + 1 (phase O's reading; XD's own day from its own start)

XD: 48 cases; its 5 + 1 worse than its own 6 + 0 in 1. Wrong certificates (full check) of XD's day trees: 0.

**A (VAL) against XD:** not comparable

| criterion | result |
| --- | --- |
| MAST | **FAIL** (-11 of 2988, better 1 / worse 5) |
| right paths | **FAIL** (-3.2 pt) |
| behind cabinets | **FAIL** (-5.2 pt) |
| exact trees | **FAIL** (-3) |
| false lines | pass (+3) |
| cabinet lines | **FAIL** (-2) |
| certified | pass (-1) |
| wrong cert. (full) | pass (0 against 0) |
| search-stopped (vs XD) | pass (8 against 7; XD 7) |
| complete | pass (48 of 48) |
| 5 + 1 vs own 6 + 0 | **FAIL** (worse 4 (better 13) against XD's 1) |

**B (VAL-0) against XD:** COMPARABLE

| criterion | result |
| --- | --- |
| MAST | pass (+1 of 2988, better 2 / worse 2) |
| right paths | pass (+2.5 pt) |
| behind cabinets | pass (+4.5 pt) |
| exact trees | pass (+1) |
| false lines | pass (-4) |
| cabinet lines | pass (+3) |
| certified | pass (-1) |
| wrong cert. (full) | pass (0 against 0) |
| search-stopped (vs XD) | pass (8 against 7; XD 7) |
| complete | pass (48 of 48) |
| 5 + 1 vs own 6 + 0 | pass (worse 2 (better 16) against XD's 1) |

**C against XD:** not comparable

| criterion | result |
| --- | --- |
| MAST | **FAIL** (-11 of 2988, better 1 / worse 5) |
| right paths | **FAIL** (-3.2 pt) |
| behind cabinets | **FAIL** (-5.2 pt) |
| exact trees | **FAIL** (-3) |
| false lines | pass (+3) |
| cabinet lines | **FAIL** (-2) |
| certified | pass (-1) |
| wrong cert. (full) | pass (0 against 0) |
| search-stopped (vs XD) | pass (8 against 7; XD 7) |
| complete | pass (48 of 48) |
| 5 + 1 vs own 6 + 0 | **FAIL** (worse 4 (better 13) against XD's 1) |

**D against XD:** COMPARABLE

| criterion | result |
| --- | --- |
| MAST | pass (+1 of 2988, better 2 / worse 2) |
| right paths | pass (+2.5 pt) |
| behind cabinets | pass (+4.5 pt) |
| exact trees | pass (+1) |
| false lines | pass (-4) |
| cabinet lines | pass (+3) |
| certified | pass (-1) |
| wrong cert. (full) | pass (0 against 0) |
| search-stopped (vs XD) | pass (8 against 7; XD 7) |
| complete | pass (48 of 48) |
| 5 + 1 vs own 6 + 0 | pass (worse 2 (better 16) against XD's 1) |

**VAS against XD:** COMPARABLE

| criterion | result |
| --- | --- |
| MAST | pass (-6 of 2988, better 1 / worse 2) |
| right paths | pass (+0.2 pt) |
| behind cabinets | pass (+1.0 pt) |
| exact trees | pass (-1) |
| false lines | pass (+0) |
| cabinet lines | pass (+1) |
| certified | pass (-1) |
| wrong cert. (full) | pass (0 against 0) |
| search-stopped (vs XD) | pass (8 against 7; XD 7) |
| complete | pass (48 of 48) |
| 5 + 1 vs own 6 + 0 | pass (worse 3 (better 15) against XD's 1) |

**VAS-M against XD:** not comparable

| criterion | result |
| --- | --- |
| MAST | **FAIL** (-11 of 2988, better 1 / worse 5) |
| right paths | **FAIL** (-3.2 pt) |
| behind cabinets | **FAIL** (-5.2 pt) |
| exact trees | **FAIL** (-3) |
| false lines | pass (+3) |
| cabinet lines | **FAIL** (-2) |
| certified | pass (-1) |
| wrong cert. (full) | pass (0 against 0) |
| search-stopped (vs XD) | pass (8 against 7; XD 7) |
| complete | pass (48 of 48) |
| 5 + 1 vs own 6 + 0 | **FAIL** (worse 4 (better 13) against XD's 1) |

