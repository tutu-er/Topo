# OPT, OPT-W0 and D, seed 81 (16 cases): 5 + 0 and 5 + 1

Arms: OPT-W0: 16 day rows, day end yes; OPT: 16 day rows, day end yes; D: 16 day rows, day end yes

## 5 + 0 start

| arm | cases | MAST A / M / all % | net kept meters vs D | better / worse / equal | p (worse) | exact trees | right paths % | behind cabinets % | cabinet lines found / all | false lines | certified | wrong cert. | search-stopped |
| --- | ---: | --- | ---: | --- | ---: | ---: | ---: | ---: | --- | ---: | ---: | ---: | ---: |
| OPT-W0 | 16 | 98.0 / 93.6 / 95.8 (954/996) | +11 | 3 / 4 / 9 | 0.5 | 5 | 74.2 | 56.5 | 12 / 20 | 11 | 3 | 0 | 7 |
| OPT | 16 | 97.0 / 90.4 / 93.7 (933/996) | -10 | 0 / 4 / 12 | 0.0625 | 3 | 73.0 | 55.4 | 12 / 20 | 9 | 2 | 0 | 8 |
| D | 16 | 98.0 / 91.4 / 94.7 (943/996) | - | - | - | 6 | 74.8 | 57.1 | 12 / 20 | 8 | 3 | 0 | 6 |

R1's criteria against D:

- OPT-W0: comparable **yes**, better no; MAST pass (+11 of 996, better 3 / worse 4); right paths pass (-0.6 pt); behind cabinets pass (-0.5 pt); exact trees pass (-1); false lines pass (+3); cabinet lines pass (+0); certified pass (+0); wrong cert. (rows) pass (0 against 0); search-stopped pass (7 against 6); complete pass (16 and 16 of 16)
- OPT: comparable **no**, better no; MAST **FAIL** (-10 of 996, better 0 / worse 4); right paths **FAIL** (-1.8 pt); behind cabinets **FAIL** (-1.6 pt); exact trees **FAIL** (-3); false lines pass (+1); cabinet lines pass (+0); certified pass (-1); wrong cert. (rows) pass (0 against 0); search-stopped pass (8 against 6); complete pass (16 and 16 of 16)

Identical trees in every arm: 8 of 16. Cases whose MAST differs: A1_1 (52 / 47 / 52 of 52), M1_1 (50 / 50 / 52 of 52), M0_1 (54 / 54 / 55 of 55), M1_0 (35 / 43 / 43 of 52), M0_0 (55 / 53 / 53 of 55), M2s_1 (65 / 65 / 67 of 68), M2s_0 (65 / 64 / 64 of 68), M2p_1 (69 / 48 / 48 of 74)

## 5 + 1, the day's own end (VAL0's; diagnostic)

| arm | cases | MAST A / M / all % | net kept meters vs D | better / worse / equal | p (worse) | exact trees | right paths % | behind cabinets % | cabinet lines found / all | false lines | certified | wrong cert. | search-stopped |
| --- | ---: | --- | ---: | --- | ---: | ---: | ---: | ---: | --- | ---: | ---: | ---: | ---: |
| OPT-W0 | 16 | 99.8 / 100.0 / 99.9 (995/996) | +0 | 0 / 0 / 16 | 1 | 15 | 99.7 | 99.5 | 20 / 20 | 0 | 11 | 0 | 4 |
| OPT | 16 | 99.4 / 100.0 / 99.7 (993/996) | -2 | 0 / 1 / 15 | 0.5 | 14 | 95.7 | 92.8 | 19 / 20 | 1 | 9 | 0 | 2 |
| D | 16 | 99.8 / 100.0 / 99.9 (995/996) | - | - | - | 15 | 99.7 | 99.5 | 20 / 20 | 0 | 8 | 0 | 4 |

R1's criteria against D:

- OPT-W0: comparable **yes**, better no; MAST pass (+0 of 996, better 0 / worse 0); right paths pass (+0.0 pt); behind cabinets pass (+0.0 pt); exact trees pass (+0); false lines pass (+0); cabinet lines pass (+0); certified pass (+3); wrong cert. (rows) pass (0 against 0); search-stopped pass (4 against 4); complete pass (16 and 16 of 16)
- OPT: comparable **no**, better no; MAST pass (-2 of 996, better 0 / worse 1); right paths **FAIL** (-4.0 pt); behind cabinets **FAIL** (-6.7 pt); exact trees pass (-1); false lines pass (+1); cabinet lines pass (-1); certified pass (+1); wrong cert. (rows) pass (0 against 0); search-stopped pass (2 against 4); complete pass (16 and 16 of 16)

Identical trees in every arm: 15 of 16. Cases whose MAST differs: A1_1 (52 / 50 / 52 of 52)

## 5 + 1, D's day end (registered)

| arm | cases | MAST A / M / all % | net kept meters vs D | better / worse / equal | p (worse) | exact trees | right paths % | behind cabinets % | cabinet lines found / all | false lines | certified | wrong cert. | search-stopped |
| --- | ---: | --- | ---: | --- | ---: | ---: | ---: | ---: | --- | ---: | ---: | ---: | ---: |
| OPT-W0 | 16 | 98.0 / 98.2 / 98.1 (977/996) | -18 | 0 / 2 / 14 | 0.25 | 13 | 96.9 | 99.5 | 20 / 20 | 2 | 11 | 0 | 0 |
| OPT | 16 | 99.8 / 100.0 / 99.9 (995/996) | +0 | 0 / 0 / 16 | 1 | 15 | 99.7 | 99.5 | 20 / 20 | 0 | 10 | 0 | 0 |
| D | 16 | 99.8 / 100.0 / 99.9 (995/996) | - | - | - | 15 | 99.7 | 99.5 | 20 / 20 | 0 | 8 | 0 | 0 |

R1's criteria against D:

- OPT-W0: comparable **no**, better no; MAST **FAIL** (-18 of 996, better 0 / worse 2); right paths **FAIL** (-2.8 pt); behind cabinets pass (+0.0 pt); exact trees pass (-2); false lines pass (+2); cabinet lines pass (+0); certified pass (+3); wrong cert. (rows) pass (0 against 0); search-stopped pass (0 against 0); complete pass (16 and 16 of 16)
- OPT: comparable **yes**, better no; MAST pass (+0 of 996, better 0 / worse 0); right paths pass (+0.0 pt); behind cabinets pass (+0.0 pt); exact trees pass (+0); false lines pass (+0); cabinet lines pass (+0); certified pass (+2); wrong cert. (rows) pass (0 against 0); search-stopped pass (0 against 0); complete pass (16 and 16 of 16)

Identical trees in every arm: 14 of 16. Cases whose MAST differs: M0_1 (46 / 55 / 55 of 55), N0_1 (46 / 55 / 55 of 55)

## Probing cost and runtime (the 5 + 1 day)

| arm | CNY a day: mean / total | order hours | kWh delivered | homes | leader switches | minutes a day: mean / max |
| --- | --- | ---: | ---: | ---: | ---: | --- |
| OPT-W0 | 561 / 8973 | 359 | 2989 | 1884 | 17 | 42.5 / 87.8 |
| OPT | 579 / 9263 | 369 | 3098 | 2091 | 20 | 33.9 / 63.1 |
| D | 561 / 8983 | 370 | 3097 | 1905 | 12 | 47.6 / 103.1 |

## D's day end: path, runtime, agreement with the logged measures

| arm | kept path N / L | same tree as the day's own end | first tree proved | minutes: mean / max | full check: certified wrong (trees other than the day's) | my MAST = the end file's |
| --- | --- | ---: | ---: | --- | --- | ---: |
| OPT-W0 | 15 / 1 | 14 | 16 of 16 | 19.5 / 35.5 | 0 on 2 trees | 16 of 16 |
| OPT | 15 / 1 | 15 | 16 of 16 | 18.7 / 33.4 | 0 on 1 trees | 16 of 16 |
| D | 16 / 0 | 16 | 16 of 16 | 18.2 / 31.7 | 0 on 0 trees | 16 of 16 |

## Case by case (MAST kept meters: start / day's own end / D's day end)

| case | n | OPT-W0 | OPT | D |
| --- | ---: | --- | --- | --- |
| A1_0 | 52 | 51 / 51 / 51 | 51 / 51 / 51 | 51 / 51 / 51 |
| A1_1 | 52 | 52 / 52 / 52 | 47 / 50 / 52 | 52 / 52 / 52 |
| A2p_0 | 74 | 73 / 74 / 74 | 73 / 74 / 74 | 73 / 74 / 74 |
| A2p_1 | 74 | 68 / 74 / 74 | 68 / 74 / 74 | 68 / 74 / 74 |
| A2s2_0 | 68 | 66 / 68 / 68 | 66 / 68 / 68 | 66 / 68 / 68 |
| A2s2_1 | 68 | 68 / 68 / 68 | 68 / 68 / 68 | 68 / 68 / 68 |
| N0_0 | 55 | 55 / 55 / 55 | 55 / 55 / 55 | 55 / 55 / 55 |
| N0_1 | 55 | 55 / 55 / 46 | 55 / 55 / 55 | 55 / 55 / 55 |
| M0_0 | 55 | 55 / 55 / 55 | 53 / 55 / 55 | 53 / 55 / 55 |
| M0_1 | 55 | 54 / 55 / 46 | 54 / 55 / 55 | 55 / 55 / 55 |
| M1_0 | 52 | 35 / 52 / 52 | 43 / 52 / 52 | 43 / 52 / 52 |
| M1_1 | 52 | 50 / 52 / 52 | 50 / 52 / 52 | 52 / 52 / 52 |
| M2p_0 | 74 | 73 / 74 / 74 | 73 / 74 / 74 | 73 / 74 / 74 |
| M2p_1 | 74 | 69 / 74 / 74 | 48 / 74 / 74 | 48 / 74 / 74 |
| M2s_0 | 68 | 65 / 68 / 68 | 64 / 68 / 68 | 64 / 68 / 68 |
| M2s_1 | 68 | 65 / 68 / 68 | 65 / 68 / 68 | 67 / 68 / 68 |

## Solver check (the probing day's logged solves: start and day end traces)

| arm | where | step | kind | solves | proved | stopped | stopped gap in H: max | stopped with gap >= m |
| --- | --- | --- | --- | ---: | ---: | ---: | --- | ---: |
| OPT-W0 | start | first_tree | bounds | 16 | 16 | 0 | - | 0 |
| OPT-W0 | start | first_tree | local | 16 | 0 | 16 | - | 0 |
| OPT-W0 | start | first_tree | tree | 16 | 16 | 0 | - | 0 |
| OPT-W0 | start | generation | node | 90 | 81 | 9 | 323.21 | 9 |
| OPT-W0 | start | reselect | bounds | 36 | 36 | 0 | - | 0 |
| OPT-W0 | start | reselect | local | 36 | 22 | 14 | - | 0 |
| OPT-W0 | start | reselect | tree | 36 | 36 | 0 | - | 0 |
| OPT-W0 | start | swap | node | 626 | 622 | 4 | 10.16 | 4 |
| OPT-W0 | start | certificate | node | 14 | 12 | 2 | 19.94 | 2 |
| OPT-W0 | start | questions | node | 57 | 50 | 7 | 19.21 | 7 |
| OPT-W0 | day | first_tree | bounds | 16 | 16 | 0 | - | 0 |
| OPT-W0 | day | first_tree | local | 16 | 0 | 16 | - | 0 |
| OPT-W0 | day | first_tree | tree | 16 | 16 | 0 | - | 0 |
| OPT-W0 | day | generation | node | 56 | 52 | 4 | 125.05 | 3 |
| OPT-W0 | day | reselect | bounds | 16 | 16 | 0 | - | 0 |
| OPT-W0 | day | reselect | local | 16 | 8 | 8 | - | 0 |
| OPT-W0 | day | reselect | tree | 16 | 16 | 0 | - | 0 |
| OPT-W0 | day | swap | node | 440 | 440 | 0 | - | 0 |
| OPT-W0 | day | other | node | 61 | 58 | 3 | 16.59 | 3 |
| OPT | start | first_tree | bounds | 16 | 16 | 0 | - | 0 |
| OPT | start | first_tree | local | 16 | 0 | 16 | - | 0 |
| OPT | start | first_tree | tree | 16 | 16 | 0 | - | 0 |
| OPT | start | generation | node | 89 | 80 | 9 | 481.18 | 9 |
| OPT | start | reselect | bounds | 34 | 34 | 0 | - | 0 |
| OPT | start | reselect | local | 34 | 21 | 13 | - | 0 |
| OPT | start | reselect | tree | 34 | 34 | 0 | - | 0 |
| OPT | start | swap | node | 590 | 581 | 9 | 124.19 | 9 |
| OPT | start | certificate | node | 15 | 11 | 4 | 109.66 | 4 |
| OPT | start | questions | node | 55 | 46 | 9 | 109.66 | 9 |
| OPT | day | first_tree | bounds | 16 | 16 | 0 | - | 0 |
| OPT | day | first_tree | local | 16 | 0 | 16 | - | 0 |
| OPT | day | first_tree | tree | 16 | 16 | 0 | - | 0 |
| OPT | day | generation | node | 50 | 48 | 2 | 85.61 | 2 |
| OPT | day | reselect | bounds | 15 | 15 | 0 | - | 0 |
| OPT | day | reselect | local | 15 | 11 | 4 | - | 0 |
| OPT | day | reselect | tree | 15 | 15 | 0 | - | 0 |
| OPT | day | swap | node | 464 | 464 | 0 | - | 0 |
| OPT | day | other | node | 62 | 59 | 3 | 13.57 | 3 |
| D | start | first_tree | bounds | 16 | 16 | 0 | - | 0 |
| D | start | first_tree | local | 16 | 0 | 16 | - | 0 |
| D | start | first_tree | tree | 16 | 16 | 0 | - | 0 |
| D | start | generation | node | 89 | 81 | 8 | 323.21 | 8 |
| D | start | reselect | bounds | 35 | 35 | 0 | - | 0 |
| D | start | reselect | local | 35 | 28 | 7 | - | 0 |
| D | start | reselect | tree | 35 | 35 | 0 | - | 0 |
| D | start | swap | node | 593 | 587 | 6 | 117.52 | 6 |
| D | start | certificate | node | 15 | 12 | 3 | 110.05 | 3 |
| D | start | questions | node | 54 | 46 | 8 | 243.49 | 8 |
| D | day | first_tree | bounds | 16 | 16 | 0 | - | 0 |
| D | day | first_tree | local | 16 | 0 | 16 | - | 0 |
| D | day | first_tree | tree | 16 | 16 | 0 | - | 0 |
| D | day | generation | node | 52 | 46 | 6 | 96.46 | 5 |
| D | day | reselect | bounds | 16 | 16 | 0 | - | 0 |
| D | day | reselect | local | 16 | 7 | 9 | - | 0 |
| D | day | reselect | tree | 16 | 16 | 0 | - | 0 |
| D | day | swap | node | 434 | 434 | 0 | - | 0 |
| D | day | other | node | 62 | 58 | 4 | 16.68 | 4 |

## 5 + 0 mechanism (gain log of a PC re-run of OPT's 5-day search, d5_OPT_mech_s81.jsonl; opt_missing.py)

    A1_1: kept OPT 47 / D 52 of 52
       true line D has, OPT lacks: 3 meters  [46, 47, 48]; parent in OPT's tree: 6 meters, 6 children -> W2 price 2.01 H (D: none)
       true line D has, OPT lacks: 3 meters  [49, 50, 51]; parent in OPT's tree: 6 meters, 6 children -> W2 price 2.01 H (D: none)
       true line D has, OPT lacks: 3 meters  [10, 11, 12]; parent in OPT's tree: 52 meters, 7 children -> W2 price 2.39 H (D: none)
       false line OPT has: 6 meters [46, 47, 48, 49, 50, 51]
    M0_1: kept OPT 54 / D 55 of 55
       true line D has, OPT lacks: 3 meters  [5, 6, 7]; parent in OPT's tree: 4 meters, 4 children -> W2 price 1.15 H (D: none)
    M1_1: kept OPT 50 / D 52 of 52
       true line D has, OPT lacks: 3 meters  [10, 11, 12]; parent in OPT's tree: 52 meters, 7 children -> W2 price 2.39 H (D: none)
    M2s_1: kept OPT 65 / D 67 of 68
       true line D has, OPT lacks: 3 meters  [60, 61, 62]; parent in OPT's tree: 48 meters, 8 children -> W2 price 2.75 H (D: none)

The listing above gives where each missing line sits and what W2 would charge there; it does not say what turned the
line away. The gain log does (every scan lists each node whose best union lowers the criterion, line price included,
with its raw gain and the node price; a node absent from every scan had no positive gain after the line price). All
four re-run trees equal the server's starts.

| case | OPT / OPT-W0 / D at 5 + 0 | the missing true line | gain log under OPT (W2, P2) | cause |
| --- | --- | --- | --- | --- |
| A1_1 | 47 / 52 / 52 | (46, 47, 48), (49, 50, 51) at a 6-child node; (10, 11, 12) at a 7-child node | 6-child node: raw gain 0.46, 0.51, 0.41, then 1.59 H against w = 2.01 H, priced out; 7-child node: 1.02 H against 2.39 H, priced out | W2's node price |
| M0_1 | 54 / 54 / 55 | (5, 6, 7) at a 4-child node | no 4-child node with a positive gain in any scan; P2's beta 7.47 H vs ORIG 6.84 (+0.63) | P2's line price |
| M1_1 | 50 / 50 / 52 | (10, 11, 12) at a 7-child node | no 7-child node with a positive gain; beta 7.25 vs 6.78 (+0.47) | P2's line price |
| M2s_1 | 65 / 65 / 67 | (60, 61, 62) at an 8-child node | no 8-child node with a positive gain; beta 7.24 vs 7.05 (+0.19); one line-generation solve stopped | most likely P2's line price (small margin, one stopped solve) |

OPT-W0 (no node price, P2) loses the same three line-price cases and keeps A1_1, which agrees. At 6 + 0 (more data) the
M1_1 line beat P2's line price (raw gain 1.67, then 2.42 H) but not W2's node price (2.39, then 2.75 H).


## D's day end under W0: the two lost cases (end_OPTW0_s81.json)

OPT-W0's registered end is D's day end with its own loop arm W0 (no node price anywhere). On M0_1 and N0_1 the loop's
first pass adds the same false 14-meter line (5-8, 13-17, 25, 26, 52-54) under the root (16 children, a wide node):
raw gain 0.98 H on M0_1 and 1.91 H on N0_1 after P2's line price, against a wide-node price of 4.56 and 3.63 H that D's
loop (W1) and OPT's (W2, the general price) both charge there. Both cases keep path N (H_L = H_N), so the loop, not the
dual choice, made the tree. Each loses 9 meters (46 of 55). The day's own end (VAL0's Settings, which price wide nodes)
kept both right, as did OPT's and D's D-day ends. No solve on these two cases stopped; full wrong-certificate check: 0
certified wrong.

## 8 + 0 and 6 + 0 (passive; `arm_compare.py`, full tables `OPT3_d8_s81.md`, `OPT3_d6_s81.md`)

D = the W pilot's W1 rows (ORIG); OPT = W2 and OPT-W0 = W0, both under P2 (all hours). MAST kept meters of 996.

| point | OPT-W0 | OPT | D | cases that differ (OPT-W0 / OPT / D) | cabinet lines found | right paths % |
| --- | --- | --- | --- | --- | --- | --- |
| 8 + 0 | 97.8% | 96.9% | 96.9% | M2p_1 71 / 48 / 48; N0_1 41 / 55 / 55 | 20 / 18 / 18 of 20 | 96.5 / 93.5 / 93.5 |
| 6 + 0 | 96.7% | 98.1% | 98.4% | M0_1 46 / 55 / 55; N0_1 46 / 55 / 55; M1_1 52 / 49 / 52; M2s_1 68 / 67 / 67 | 16 / 15 / 16 of 20 | 84.6 / 83.0 / 87.0 |

- OPT = D on 16 of 16 trees at 8 + 0; at 6 + 0 only M1_1 (-3, W2's node price; see above).
- OPT-W0's losses are one false line under the root in every case: (5-8, 13-17, 25, 26, 52-54), 14 meters, on M0_1
  and N0_1 at 6 + 0 (as at D's day end), and with 35-39 added (19 meters) on N0_1 at 8 + 0. D and OPT never add it
  (the wide-node price). Its gain at 8 + 0 is M2p_1: the two true cabinet lines (22 and 31 meters) where D and OPT keep
  one false 51-meter line; at 6 + 0 M2s_1 gains one meter (line 30-33).
- Solver: stopped node MIQPs 3 / 7 / 8 of about 500 at 8 + 0 and 8 / 8 / 8 of about 600 at 6 + 0 (OPT-W0 / OPT / D);
  on the all-proved cases D and OPT beat OPT-W0 2 / 1 at 6 + 0 and 1 / 0 at 8 + 0.
- Wrong-certificate full check (chain logs): OPT-W0 8 + 0 1 false cabinet line, 6 + 0 6, 0 certified wrong.
