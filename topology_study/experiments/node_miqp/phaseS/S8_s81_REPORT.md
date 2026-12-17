# S8, the intraday Climb ablation: seeds 81 (16 cases)

- Rows: D0 16 (A from K100, M from P0), D1 16, D3 16; the same 5 + 0 start as D0's: D1 16, D3 16; overrides checked (D1: SWITCH_CLIMB=0; D3: both 0).

## The arms (MAST first)

| arm | cases | MAST A / M / all % | net kept meters vs D0 | better / worse / equal | p (worse) | exact trees | right paths % | behind cabinets % | cabinet lines found / all | false lines | certified | wrong cert. (rows) | search-stopped days |
| --- | ---: | --- | ---: | --- | ---: | ---: | ---: | ---: | --- | ---: | ---: | ---: | ---: |
| D0 | 16 | 99.8 / 100.0 / 99.9 (995/996) | - | - | - | 15 | 99.7 | 99.5 | 20 / 20 | 0 | 11 | 0 | 3 |
| D1 | 16 | 99.8 / 100.0 / 99.9 (995/996) | +0 | 0 / 0 / 16 | 1 | 15 | 99.7 | 99.5 | 20 / 20 | 0 | 8 | 0 | 3 |
| D3 | 16 | 99.8 / 100.0 / 99.9 (995/996) | +0 | 0 / 0 / 16 | 1 | 15 | 99.7 | 99.5 | 20 / 20 | 0 | 7 | 0 | 3 |

## R1's criteria against D0 (pooled; the rows' wrong certificates: the full check runs after seeds 82-86)

| criterion | D1 | D3 | D3 vs D1 |
| --- | --- | --- | --- |
| MAST | pass (+0 of 996, better 0 / worse 0) | pass (+0 of 996, better 0 / worse 0) | pass (+0 of 996, better 0 / worse 0) |
| right paths | pass (+0.0 pt) | pass (+0.0 pt) | pass (+0.0 pt) |
| behind cabinets | pass (+0.0 pt) | pass (+0.0 pt) | pass (+0.0 pt) |
| exact trees | pass (+0) | pass (+0) | pass (+0) |
| false lines | pass (+0) | pass (+0) | pass (+0) |
| cabinet lines | pass (+0) | pass (+0) | pass (+0) |
| certified | **FAIL** (-3) | **FAIL** (-4) | pass (-1) |
| wrong cert. (rows) | pass (0 against 0) | pass (0 against 0) | pass (0 against 0) |
| search-stopped | pass (3 against 3) | pass (3 against 3) | pass (3 against 3) |
| complete | pass (16 and 16 of 16) | pass (16 and 16 of 16) | pass (16 and 16 of 16) |
| comparable | **no** | **no** | yes |
| better | no | no | no |

## Probing cost and runtime

| arm | CNY a day: mean / total | order hours | kWh delivered | homes | minutes a day: mean / max |
| --- | --- | ---: | ---: | ---: | --- |
| D0 | 564 / 9028 | 369 | 3077 | 1894 | 43.7 / 82.9 |
| D1 | 565 / 9043 | 370 | 3083 | 1886 | 49.6 / 92.6 |
| D3 | 562 / 8986 | 370 | 3075 | 1862 | 50.6 / 94.9 |

## What the Climb does in the hourly logs

(Leader switches = hours whose questions were rebuilt for a new leader, `hourly.asked`; `targets.asks` and `targets.questions` as logged. Climbs: `targets.climbs` counts every call of `climb` in the day, the day end's End Climb included (the last one); D0's rows come from code before the counter, so its climbs are 1 + its rebuilds by construction. End Climb moved: the day end's climbed leader differs from the hour-24 leader.)

| arm | leader switches: total / days with any | asks | questions | questions per ask | intraday climbs (passes: distribution) | climbs at the 10-pass limit | End Climb moved (days) |
| --- | --- | ---: | ---: | ---: | --- | ---: | ---: |
| D0 | 12 / 7 | 12 | 173 | 14.4 | 16 + rebuilds (not logged) | not logged | 1 of 16 |
| D1 | 15 / 7 | 15 | 173 | 11.5 | 16 (1: 16) | 0 | 1 of 16 |
| D3 | 15 / 7 | 15 | 173 | 11.5 | 0 (-) | 0 | 1 of 16 |

## Reproduction: days where the arm cannot differ from D0

- D1 on the days without a leader switch in either arm (D1 = D0 by construction): 9 days, identical tree, orders and cost in 5; NOT identical: M1_1 s81, M0_1 s81, A2s2_1 s81, M2p_0 s81
- D3 can differ from the first hour on (its first questions are the start tree's), so it has no such check.

## Case by case (MAST kept meters; cost CNY; minutes; switches)

| case | n | D0 | D1 | D3 | D0 CNY / min / sw | D1 CNY / min / sw | D3 CNY / min / sw |
| --- | ---: | ---: | ---: | ---: | --- | --- | --- |
| A1_0 s81 | 52 | 51 | 51 | 51 | 137 / 21 / 0 | 137 / 21 / 0 | 137 / 23 / 0 |
| A1_1 s81 | 52 | 52 | 52 | 52 | 89 / 21 / 0 | 89 / 23 / 0 | 89 / 22 / 0 |
| A2p_0 s81 | 74 | 74 | 74 | 74 | 1209 / 68 / 0 | 1209 / 69 / 0 | 1217 / 78 / 0 |
| A2p_1 s81 | 74 | 74 | 74 | 74 | 1321 / 79 / 1 | 1305 / 90 / 1 | 1301 / 88 / 1 |
| A2s2_0 s81 | 68 | 68 | 68 | 68 | 859 / 55 / 1 | 862 / 62 / 2 | 862 / 67 / 2 |
| A2s2_1 s81 | 68 | 68 | 68 | 68 | 368 / 49 / 0 | 368 / 53 / 0 | 369 / 49 / 0 |
| N0_0 s81 | 55 | 55 | 55 | 55 | 202 / 25 / 0 | 202 / 23 / 0 | 202 / 25 / 0 |
| N0_1 s81 | 55 | 55 | 55 | 55 | 197 / 29 / 0 | 197 / 30 / 0 | 197 / 33 / 0 |
| M0_0 s81 | 55 | 55 | 55 | 55 | 451 / 30 / 1 | 451 / 33 / 1 | 451 / 35 / 1 |
| M0_1 s81 | 55 | 55 | 55 | 55 | 401 / 25 / 0 | 401 / 27 / 0 | 345 / 27 / 0 |
| M1_0 s81 | 52 | 52 | 52 | 52 | 496 / 31 / 4 | 494 / 36 / 4 | 494 / 33 / 4 |
| M1_1 s81 | 52 | 52 | 52 | 52 | 405 / 23 / 0 | 409 / 25 / 0 | 405 / 27 / 0 |
| M2p_0 s81 | 74 | 74 | 74 | 74 | 733 / 63 / 0 | 733 / 92 / 0 | 733 / 86 / 0 |
| M2p_1 s81 | 74 | 74 | 74 | 74 | 784 / 83 / 2 | 766 / 93 / 3 | 766 / 95 / 3 |
| M2s_0 s81 | 68 | 68 | 68 | 68 | 735 / 49 / 2 | 729 / 59 / 2 | 727 / 67 / 2 |
| M2s_1 s81 | 68 | 68 | 68 | 68 | 642 / 50 / 1 | 692 / 59 / 2 | 692 / 55 / 2 |

(* = the arms' trees keep different numbers of meters.)

## Solver check (the day end's and the probing day's logged solves)

| arm | step | kind | solves | proved | stopped | stopped gap in H: max | stopped with gap >= m |
| --- | --- | --- | ---: | ---: | ---: | --- | ---: |
| D0 | first_tree | bounds | 16 | 16 | 0 | - | 0 |
| D0 | first_tree | local | 16 | 0 | 16 | - | 0 |
| D0 | first_tree | tree | 16 | 16 | 0 | - | 0 |
| D0 | generation | node | 50 | 46 | 4 | 96.46 | 3 |
| D0 | reselect | bounds | 14 | 14 | 0 | - | 0 |
| D0 | reselect | local | 14 | 8 | 6 | - | 0 |
| D0 | reselect | tree | 14 | 14 | 0 | - | 0 |
| D0 | swap | node | 425 | 425 | 0 | - | 0 |
| D0 | other | node | 62 | 58 | 4 | 17.56 | 4 |
| D1 | first_tree | bounds | 16 | 16 | 0 | - | 0 |
| D1 | first_tree | local | 16 | 0 | 16 | - | 0 |
| D1 | first_tree | tree | 16 | 16 | 0 | - | 0 |
| D1 | generation | node | 53 | 49 | 4 | 85.65 | 4 |
| D1 | reselect | bounds | 14 | 14 | 0 | - | 0 |
| D1 | reselect | local | 14 | 6 | 8 | - | 0 |
| D1 | reselect | tree | 14 | 14 | 0 | - | 0 |
| D1 | swap | node | 447 | 447 | 0 | - | 0 |
| D1 | other | node | 61 | 57 | 4 | 17.98 | 4 |
| D3 | first_tree | bounds | 16 | 16 | 0 | - | 0 |
| D3 | first_tree | local | 16 | 0 | 16 | - | 0 |
| D3 | first_tree | tree | 16 | 16 | 0 | - | 0 |
| D3 | generation | node | 55 | 51 | 4 | 92.98 | 4 |
| D3 | reselect | bounds | 14 | 14 | 0 | - | 0 |
| D3 | reselect | local | 14 | 6 | 8 | - | 0 |
| D3 | reselect | tree | 14 | 14 | 0 | - | 0 |
| D3 | swap | node | 455 | 455 | 0 | - | 0 |
| D3 | other | node | 61 | 57 | 4 | 18.83 | 4 |

Days whose MAST differs from D0 and have a stopped search solve (D0 / D1 / D3): none

## Run-to-run noise (added after reading the rows)

- **The start Climb changed nothing on seed 81.** D1 (start Climb) and D3 (none) have the same hour-0 questions on all
  16 days; every D1 start climb ended after 1 pass (no move to a question; its Polish changed no question either).
  Where D1 and D3 part, it is later, at an hour where both order MIQPs stopped at the 20-second limit.
- **The order MIQP is the noise.** It stops at its time limit in most hours (D0's M days 182 of 192, its A days 75 of
  184; D1 266 of 376; D3 261 of 376), so the order it returns depends on when it stops. D1 should repeat D0 on a day
  without a leader switch in either arm; it does on 5 of 9 such days, and on the other 4 the orders first differ at a
  time-limited hour. Example, M2p_0 s81, hour 6: D0's solve ends at J 171.6, D1's at 169.7, and they order different
  homes; from there the days differ.
- **The certificate gap is within that noise.** On M2p_0 (no switch in any arm; D1 = D0 by construction) D1 and D3
  certify 0 of 2 cabinet lines against D0's 2 of 2, with the same tree: 2 of D1's 3 fewer certificates and 2 of D3's
  4. The rest: M2p_1 (-1, D1 and D3) and A2p_0 (-1, D3 only, diverging at hour 18, a time-limited hour).
- D0's minutes come from other runs under other load (phase R, P0); D1 and D3 ran side by side: 49.6 and 50.6 a day.
