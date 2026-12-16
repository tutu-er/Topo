# Phase P: the day-end decision rule, seeds 81-86 together: the recorded criteria (2026-12-16)

The plan, the decision criteria and the predictions were recorded before any result (notes 2e52b99, EXPERIMENTS.md,
"The day-end decision rule"). The criteria are judged on seeds 81-86 together (96 day ends at 5 + 1). Each seed
group alone: `DAY_END_RULES_s8183.md` and `DAY_END_RULES_s8486.md`. Nothing is adopted here: the choice is the
user's.

## How it was made

- `leader_report.py` (code bfc7fa6: several JSON files pooled, `--six-arm VA,VAS` for VAS's
  6 + 0 arm per seed group, `--stop-ref` where given and XD's own day elsewhere) on `rules_s8183.json` and
  `rules_s8486.json`, with each group's rows, XD's days, 6 + 0 rows and full checks as in its own report. Run on each
  group alone, it reproduces both groups' reports line for line.
- Search-stopped trees: against VA2 (O4, the same-load reference) on seeds 81-83 and XD's own day (the same run) on
  84-86.
- The cases where a rule's 5 + 1 is worse than its own 6 + 0: scratchpad `own6_trace.py` (read only).

## Reading by the recorded criteria

1. **The day-end margin (B against A): margin 0 passes.**
   - MAST +14 meters, 12 better / 5 worse (81-83: +2, 6 / 3; 84-86: +12, 6 / 2).
   - Cabinet lines +11 (107 against 96 of 120); wrong certificates (full check) 0 against 0.
   - Also: false lines -12, exact trees +8, right paths +5.5 pt, behind cabinets +9.5 pt.
2. **The leader's root swap: dropped.**
   - C = A in 96 of 96 trees.
   - D = B in 95 of 96. In M2p_1 s84, D takes T_R (0.668 below T_L): a different false line, equal in MAST, cabinet
     lines and false lines. D against B: 0 better / 0 worse.
   - Its node MIQP ran 25 minutes over the 96 day ends, all proved.
3. **Against XD (phase O's reading at 5 + 1): B passes every criterion but one, which it fails by one case.**
   - Passed: MAST -3 of 5976 meters (5 better / 4 worse); right paths +2.8 pt; behind cabinets +5.1 pt; exact trees +3;
     false lines -7; cabinet lines +7; certified -1; wrong certificates 0 against 0; search-stopped 17 against 17;
     complete (96 of 96).
   - **Failed: 5 + 1 against its own 6 + 0.** B is worse than VAS's 6 + 0 in 5 cases against XD's 2; the limit is
     XD's + 2 = 4. Each seed group alone passes (81-83: 3 against 1; 84-86: 2 against 1). The limit was recorded as
     "at most 2 cases worse than XD's", unchanged for 96 cases.
   - The 5 cases, traced (kept meters, 5 + 1 against VAS's 6 + 0):
     - A2p_1 s83 (68 against 69): the day itself. T_L, every rule, VAS and XD all end at 68.
     - M2p_1 s83 (62 against 70): B's switch at 3.357 adds a false 19-meter line (and gains a cabinet line).
     - M2s_0 s82 (67 against 68): B's switch at 0.884 adds a false 3-meter lateral to an exact tree.
     - A2s2_1 s84 (67 against 68): B's switch at 0.268 loses a true cabinet line.
     - A2p_0 s86 (70 against 71): B's switch at 0.215 trades one false 19-meter line for another.
   - So 4 of the 5 are B's own switches, 3 of them at falls in H below 1.
   - Against this, B is not worse than its 6 + 0 in 5 of A's 6 such cases: A2p_1 s81, A2p_1 s86, A2s2_0 s86, M1_1 s86
     and M2s_1 s86. B's 5 + 1 is better than its 6 + 0 in 30 cases, A's in 27.
   - A (VAL), C and VAS-M fail 7 criteria: MAST -17 (2 / 9), cabinet lines -4, right paths -2.7 pt, behind cabinets
     -4.5 pt, exact trees -5, false lines +5, own 6 + 0 worse in 6. VAS (a reference) is comparable.
   - The noise floor at 5 + 1: XD's day here against phase M's XD on seeds 84-86 differs in 4 of 48 trees, -26 meters
     (0 better / 3 worse); B against XD is -3 over 96.
4. VAS and VAS-M are references only.
5. **Nothing is adopted.** By the recorded rule, a failure of criterion 3 is traced case by case and the choice is the
   user's. XD stays frozen; no tag; no seed-93/94 row.

**The predictions:**
- 1 held on both groups: A = VAL = VAS-M = C in 96 of 96.
- 2 held on seeds 81-83 (48 of 48). On 84-86, B = D in 47 of 48 trees but in 48 of 48 in accuracy.
- 3 and 4 held on 81-83, where they were stated.

**The sweep (both groups; read, not tuned):**
- Cabinet lines fall almost steadily from 107 at margin 0 to 96 at m; false lines rise from 14 to 26; right paths
  fall from 92.8% to 87.3%.
- MAST stays at 98.63-98.64% up to 1.322. It dips to 98.49% near 3.3, returns to 98.63% in [3.356, 4.022) (seeds
  81-83's M2p_1 s83), and falls to 98.39% at m.
- Wrong certificates stay 0 at every margin.

# Seeds 81-86: the day-end rule on fixed day data (96 VAS day ends, seeds 81-86, 5 + 1)

- Rebuild: the logged H of the new tree and of VAS's refined leader reproduced within 0.01 and VAS's tree the logged one in 96 of 96. m = 4.6.
- T_L differs from the entering leader (the polish at m moved a meter) in 0 of 96.
- The leader's root swap changed it in 10 of 96; its node MIQP ended proved (status 2) in 96 of 96, 25 minutes in all (A and B do not run it).
- Affected cases (the rules, or a margin in [0, m], pick different trees): 19: A1_0 s82, A2p_1 s81, M1_0 s82, M1_1 s83, M2p_0 s83, M2p_1 s81, M2p_1 s83, M2s_0 s81, M2s_0 s82, A1_1 s85, A2p_0 s85, A2p_0 s86, A2p_1 s86, A2s2_0 s86, A2s2_1 s84, M1_1 s86, M2p_1 s84, M2s_0 s85, M2s_1 s86. Every rule switches to the lower tree (a fall above m) in 6: A2p_0 s81, A2p_1 s82, A2p_1 s85, A2s2_0 s84, M2p_1 s86, M2s_0 s84.
- Wrong certificates (full check) of VAS's logged day trees: 0; the rules' counts below differ only by the affected cases' candidates, each certified here.

## The predictions (recorded before any result)

1. A = VAL = VAS-M = C: A = VAL in 96, A = VAS-M in 96, A = C in 96 of 96 (the same tree).
2. B = D: 95 of 96.
3. B differs from A in: A1_0 s82, A2p_1 s81, M1_0 s82, M1_1 s83, M2p_0 s83, M2p_1 s81, M2p_1 s83, M2s_0 s81, M2s_0 s82, A1_1 s85, A2p_0 s85, A2p_0 s86, A2p_1 s86, A2s2_0 s86, A2s2_1 s84, M1_1 s86, M2s_0 s85, M2s_1 s86.
4. B against VAS, the same tree in: A2p_1 s81, M1_0 s82, M1_1 s83, M2p_1 s81, A1_1 s85, A2p_0 s85, M1_1 s86; a different tree in: A1_0 s82, M2p_0 s83, M2p_1 s83, M2s_0 s81, M2s_0 s82, A2p_0 s86, A2p_1 s86, A2s2_0 s86, A2s2_1 s84, M2p_1 s84, M2s_0 s85, M2s_1 s86.

## 1. The rules on all 96 cases

| rule | MAST % (kept / meters) | exact trees | right paths % | behind cabinets % | cabinet lines exact | false lines | certified cabinet lines | wrong cert. (rows) | wrong cert. (full) |
| --- | --- | ---: | ---: | ---: | --- | ---: | ---: | ---: | ---: |
| A (VAL) | 98.39 (5880 / 5976) | 66 | 87.3 | 77.9 | 96 of 120 | 26 | 52 | 0 | 0 |
| B (VAL-0) | 98.63 (5894 / 5976) | 74 | 92.8 | 87.4 | 107 of 120 | 14 | 52 | 0 | 0 |
| C | 98.39 (5880 / 5976) | 66 | 87.3 | 77.9 | 96 of 120 | 26 | 52 | 0 | 0 |
| D | 98.63 (5894 / 5976) | 74 | 92.8 | 87.4 | 107 of 120 | 14 | 52 | 0 | 0 |
| VAS | 98.58 (5891 / 5976) | 70 | 90.1 | 82.8 | 101 of 120 | 21 | 52 | 0 | 0 |
| VAS-M | 98.39 (5880 / 5976) | 66 | 87.3 | 77.9 | 96 of 120 | 26 | 52 | 0 | 0 |

## 2. Paired comparisons (case by case; MAST: meters kept)

| comparison | better / worse / equal | p (sign test) | net meters | cabinet lines | false lines | exact trees | certified | wrong (full) |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| B (VAL-0) against A (VAL) (the day-end margin) | 12 / 5 / 79 | 0.07 | +14 | +11 | -12 | +8 | +0 | +0 |
| C against A (VAL) (the root swap at m) | 0 / 0 / 96 | 1.00 | +0 | +0 | +0 | +0 | +0 | +0 |
| D against B (VAL-0) (the root swap at 0) | 0 / 0 / 96 | 1.00 | +0 | +0 | +0 | +0 | +0 | +0 |
| B (VAL-0) against VAS (the consistent rule against VAS) | 6 / 4 / 86 | 0.38 | +3 | +6 | -7 | +4 | +0 | +0 |
| A (VAL) against VAS (VAL against VAS) | 1 / 7 / 88 | 0.04 | -11 | -5 | +5 | -4 | +0 | +0 |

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
| {T_L, T_N} | [0.000, 0.214) | 98.63 | 92.8 | 107 | 14 | 0 |
| {T_L, T_N} | [0.214, 0.265) | 98.64 | 92.8 | 107 | 14 | 0 |
| {T_L, T_N} | [0.265, 0.268) | 98.63 | 92.3 | 106 | 15 | 0 |
| {T_L, T_N} | [0.268, 0.306) | 98.64 | 92.9 | 107 | 14 | 0 |
| {T_L, T_N} | [0.306, 0.323) | 98.63 | 92.0 | 105 | 16 | 0 |
| {T_L, T_N} | [0.323, 0.495) | 98.64 | 92.7 | 106 | 15 | 0 |
| {T_L, T_N} | [0.495, 0.668) | 98.63 | 92.1 | 105 | 16 | 0 |
| {T_L, T_N} | [0.668, 0.884) | 98.63 | 92.1 | 105 | 16 | 0 |
| {T_L, T_N} | [0.884, 1.322) | 98.64 | 92.2 | 105 | 15 | 0 |
| {T_L, T_N} | [1.322, 1.842) | 98.59 | 92.1 | 105 | 16 | 0 |
| {T_L, T_N} | [1.842, 3.081) | 98.59 | 91.5 | 104 | 17 | 0 |
| {T_L, T_N} | [3.081, 3.093) | 98.58 | 91.0 | 103 | 18 | 0 |
| {T_L, T_N} | [3.093, 3.155) | 98.56 | 90.3 | 102 | 19 | 0 |
| {T_L, T_N} | [3.155, 3.318) | 98.51 | 89.8 | 101 | 20 | 0 |
| {T_L, T_N} | [3.318, 3.356) | 98.49 | 89.2 | 100 | 21 | 0 |
| {T_L, T_N} | [3.356, 4.022) | 98.63 | 89.1 | 99 | 21 | 0 |
| {T_L, T_N} | [4.022, 4.520) | 98.54 | 88.2 | 97 | 23 | 0 |
| {T_L, T_N} | [4.520, 4.527) | 98.49 | 88.1 | 97 | 24 | 0 |
| {T_L, T_N} | [4.527, 4.541) | 98.41 | 87.9 | 97 | 25 | 0 |
| {T_L, T_N} | [4.541, 4.600] | 98.39 | 87.3 | 96 | 26 | 0 |
| {T_L, T_N, T_R} | [0.000, 0.214) | 98.63 | 92.8 | 107 | 14 | 0 |
| {T_L, T_N, T_R} | [0.214, 0.265) | 98.64 | 92.8 | 107 | 14 | 0 |
| {T_L, T_N, T_R} | [0.265, 0.268) | 98.63 | 92.3 | 106 | 15 | 0 |
| {T_L, T_N, T_R} | [0.268, 0.306) | 98.64 | 92.9 | 107 | 14 | 0 |
| {T_L, T_N, T_R} | [0.306, 0.323) | 98.63 | 92.0 | 105 | 16 | 0 |
| {T_L, T_N, T_R} | [0.323, 0.495) | 98.64 | 92.7 | 106 | 15 | 0 |
| {T_L, T_N, T_R} | [0.495, 0.668) | 98.63 | 92.1 | 105 | 16 | 0 |
| {T_L, T_N, T_R} | [0.668, 0.884) | 98.63 | 92.1 | 105 | 16 | 0 |
| {T_L, T_N, T_R} | [0.884, 1.322) | 98.64 | 92.2 | 105 | 15 | 0 |
| {T_L, T_N, T_R} | [1.322, 1.842) | 98.59 | 92.1 | 105 | 16 | 0 |
| {T_L, T_N, T_R} | [1.842, 3.081) | 98.59 | 91.5 | 104 | 17 | 0 |
| {T_L, T_N, T_R} | [3.081, 3.093) | 98.58 | 91.0 | 103 | 18 | 0 |
| {T_L, T_N, T_R} | [3.093, 3.155) | 98.56 | 90.3 | 102 | 19 | 0 |
| {T_L, T_N, T_R} | [3.155, 3.318) | 98.51 | 89.8 | 101 | 20 | 0 |
| {T_L, T_N, T_R} | [3.318, 3.356) | 98.49 | 89.2 | 100 | 21 | 0 |
| {T_L, T_N, T_R} | [3.356, 4.022) | 98.63 | 89.1 | 99 | 21 | 0 |
| {T_L, T_N, T_R} | [4.022, 4.520) | 98.54 | 88.2 | 97 | 23 | 0 |
| {T_L, T_N, T_R} | [4.520, 4.527) | 98.49 | 88.1 | 97 | 24 | 0 |
| {T_L, T_N, T_R} | [4.527, 4.541) | 98.41 | 87.9 | 97 | 25 | 0 |
| {T_L, T_N, T_R} | [4.541, 4.600] | 98.39 | 87.3 | 96 | 26 | 0 |

Plot: day_end_rules_s8186.png

## Against XD at 5 + 1 (phase O's reading; XD's own day from its own start)

XD: 96 cases; its 5 + 1 worse than its own 6 + 0 in 2. Wrong certificates (full check) of XD's day trees: 0.

**A (VAL) against XD:** not comparable

| criterion | result |
| --- | --- |
| MAST | **FAIL** (-17 of 5976, better 2 / worse 9) |
| right paths | **FAIL** (-2.7 pt) |
| behind cabinets | **FAIL** (-4.5 pt) |
| exact trees | **FAIL** (-5) |
| false lines | **FAIL** (+5) |
| cabinet lines | **FAIL** (-4) |
| certified | pass (-1) |
| wrong cert. (full) | pass (0 against 0) |
| search-stopped (vs the same-load reference, else XD) | pass (17 against 17; XD 15) |
| complete | pass (96 of 96) |
| 5 + 1 vs own 6 + 0 | **FAIL** (worse 6 (better 27) against XD's 2) |

**B (VAL-0) against XD:** not comparable

| criterion | result |
| --- | --- |
| MAST | pass (-3 of 5976, better 5 / worse 4) |
| right paths | pass (+2.8 pt) |
| behind cabinets | pass (+5.1 pt) |
| exact trees | pass (+3) |
| false lines | pass (-7) |
| cabinet lines | pass (+7) |
| certified | pass (-1) |
| wrong cert. (full) | pass (0 against 0) |
| search-stopped (vs the same-load reference, else XD) | pass (17 against 17; XD 15) |
| complete | pass (96 of 96) |
| 5 + 1 vs own 6 + 0 | **FAIL** (worse 5 (better 30) against XD's 2) |

**C against XD:** not comparable

| criterion | result |
| --- | --- |
| MAST | **FAIL** (-17 of 5976, better 2 / worse 9) |
| right paths | **FAIL** (-2.7 pt) |
| behind cabinets | **FAIL** (-4.5 pt) |
| exact trees | **FAIL** (-5) |
| false lines | **FAIL** (+5) |
| cabinet lines | **FAIL** (-4) |
| certified | pass (-1) |
| wrong cert. (full) | pass (0 against 0) |
| search-stopped (vs the same-load reference, else XD) | pass (17 against 17; XD 15) |
| complete | pass (96 of 96) |
| 5 + 1 vs own 6 + 0 | **FAIL** (worse 6 (better 27) against XD's 2) |

**D against XD:** not comparable

| criterion | result |
| --- | --- |
| MAST | pass (-3 of 5976, better 5 / worse 4) |
| right paths | pass (+2.8 pt) |
| behind cabinets | pass (+5.1 pt) |
| exact trees | pass (+3) |
| false lines | pass (-7) |
| cabinet lines | pass (+7) |
| certified | pass (-1) |
| wrong cert. (full) | pass (0 against 0) |
| search-stopped (vs the same-load reference, else XD) | pass (17 against 17; XD 15) |
| complete | pass (96 of 96) |
| 5 + 1 vs own 6 + 0 | **FAIL** (worse 5 (better 30) against XD's 2) |

**VAS against XD:** COMPARABLE

| criterion | result |
| --- | --- |
| MAST | pass (-6 of 5976, better 1 / worse 2) |
| right paths | pass (+0.1 pt) |
| behind cabinets | pass (+0.5 pt) |
| exact trees | pass (-1) |
| false lines | pass (+0) |
| cabinet lines | pass (+1) |
| certified | pass (-1) |
| wrong cert. (full) | pass (0 against 0) |
| search-stopped (vs the same-load reference, else XD) | pass (17 against 17; XD 15) |
| complete | pass (96 of 96) |
| 5 + 1 vs own 6 + 0 | pass (worse 4 (better 28) against XD's 2) |

**VAS-M against XD:** not comparable

| criterion | result |
| --- | --- |
| MAST | **FAIL** (-17 of 5976, better 2 / worse 9) |
| right paths | **FAIL** (-2.7 pt) |
| behind cabinets | **FAIL** (-4.5 pt) |
| exact trees | **FAIL** (-5) |
| false lines | **FAIL** (+5) |
| cabinet lines | **FAIL** (-4) |
| certified | pass (-1) |
| wrong cert. (full) | pass (0 against 0) |
| search-stopped (vs the same-load reference, else XD) | pass (17 against 17; XD 15) |
| complete | pass (96 of 96) |
| 5 + 1 vs own 6 + 0 | **FAIL** (worse 6 (better 27) against XD's 2) |

