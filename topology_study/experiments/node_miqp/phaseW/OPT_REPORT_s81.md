# OPT vs D, seed 81 (16 cases): 5 + 0 and 5 + 1

Arms: OPT: 16 day rows, day end yes; D: 16 day rows, day end yes

## 5 + 0 start

| arm | cases | MAST A / M / all % | net kept meters vs D | better / worse / equal | p (worse) | exact trees | right paths % | behind cabinets % | cabinet lines found / all | false lines | certified | wrong cert. | search-stopped |
| --- | ---: | --- | ---: | --- | ---: | ---: | ---: | ---: | --- | ---: | ---: | ---: | ---: |
| OPT | 16 | 97.0 / 90.4 / 93.7 (933/996) | -10 | 0 / 4 / 12 | 0.0625 | 3 | 73.0 | 55.4 | 12 / 20 | 9 | 2 | 0 | 8 |
| D | 16 | 98.0 / 91.4 / 94.7 (943/996) | - | - | - | 6 | 74.8 | 57.1 | 12 / 20 | 8 | 3 | 0 | 6 |

R1's criteria against D:

- OPT: comparable **no**, better no; MAST **FAIL** (-10 of 996, better 0 / worse 4); right paths **FAIL** (-1.8 pt); behind cabinets **FAIL** (-1.6 pt); exact trees **FAIL** (-3); false lines pass (+1); cabinet lines pass (+0); certified pass (-1); wrong cert. (rows) pass (0 against 0); search-stopped pass (8 against 6); complete pass (16 and 16 of 16)

Identical trees in every arm: 12 of 16. Cases whose MAST differs: A1_1 (47 / 52 of 52), M1_1 (50 / 52 of 52), M0_1 (54 / 55 of 55), M2s_1 (65 / 67 of 68)

## 5 + 1, the day's own end (VAL0's; diagnostic)

| arm | cases | MAST A / M / all % | net kept meters vs D | better / worse / equal | p (worse) | exact trees | right paths % | behind cabinets % | cabinet lines found / all | false lines | certified | wrong cert. | search-stopped |
| --- | ---: | --- | ---: | --- | ---: | ---: | ---: | ---: | --- | ---: | ---: | ---: | ---: |
| OPT | 16 | 99.4 / 100.0 / 99.7 (993/996) | -2 | 0 / 1 / 15 | 0.5 | 14 | 95.7 | 92.8 | 19 / 20 | 1 | 9 | 0 | 2 |
| D | 16 | 99.8 / 100.0 / 99.9 (995/996) | - | - | - | 15 | 99.7 | 99.5 | 20 / 20 | 0 | 8 | 0 | 4 |

R1's criteria against D:

- OPT: comparable **no**, better no; MAST pass (-2 of 996, better 0 / worse 1); right paths **FAIL** (-4.0 pt); behind cabinets **FAIL** (-6.7 pt); exact trees pass (-1); false lines pass (+1); cabinet lines pass (-1); certified pass (+1); wrong cert. (rows) pass (0 against 0); search-stopped pass (2 against 4); complete pass (16 and 16 of 16)

Identical trees in every arm: 15 of 16. Cases whose MAST differs: A1_1 (50 / 52 of 52)

## 5 + 1, D's day end (registered)

| arm | cases | MAST A / M / all % | net kept meters vs D | better / worse / equal | p (worse) | exact trees | right paths % | behind cabinets % | cabinet lines found / all | false lines | certified | wrong cert. | search-stopped |
| --- | ---: | --- | ---: | --- | ---: | ---: | ---: | ---: | --- | ---: | ---: | ---: | ---: |
| OPT | 16 | 99.8 / 100.0 / 99.9 (995/996) | +0 | 0 / 0 / 16 | 1 | 15 | 99.7 | 99.5 | 20 / 20 | 0 | 10 | 0 | 0 |
| D | 16 | 99.8 / 100.0 / 99.9 (995/996) | - | - | - | 15 | 99.7 | 99.5 | 20 / 20 | 0 | 8 | 0 | 0 |

R1's criteria against D:

- OPT: comparable **yes**, better no; MAST pass (+0 of 996, better 0 / worse 0); right paths pass (+0.0 pt); behind cabinets pass (+0.0 pt); exact trees pass (+0); false lines pass (+0); cabinet lines pass (+0); certified pass (+2); wrong cert. (rows) pass (0 against 0); search-stopped pass (0 against 0); complete pass (16 and 16 of 16)

Identical trees in every arm: 16 of 16. Cases whose MAST differs: none

## Probing cost and runtime (the 5 + 1 day)

| arm | CNY a day: mean / total | order hours | kWh delivered | homes | leader switches | minutes a day: mean / max |
| --- | --- | ---: | ---: | ---: | ---: | --- |
| OPT | 579 / 9263 | 369 | 3098 | 2091 | 20 | 33.9 / 63.1 |
| D | 561 / 8983 | 370 | 3097 | 1905 | 12 | 47.6 / 103.1 |

## D's day end: path, runtime, agreement with the logged measures

| arm | kept path N / L | same tree as the day's own end | first tree proved | minutes: mean / max | full check: certified wrong (trees other than the day's) | my MAST = the end file's |
| --- | --- | ---: | ---: | --- | --- | ---: |
| OPT | 15 / 1 | 15 | 16 of 16 | 18.7 / 33.4 | 0 on 1 trees | 16 of 16 |
| D | 16 / 0 | 16 | 16 of 16 | 18.2 / 31.7 | 0 on 0 trees | 16 of 16 |

## Case by case (MAST kept meters: start / day's own end / D's day end)

| case | n | OPT | D |
| --- | ---: | --- | --- |
| A1_0 | 52 | 51 / 51 / 51 | 51 / 51 / 51 |
| A1_1 | 52 | 47 / 50 / 52 | 52 / 52 / 52 |
| A2p_0 | 74 | 73 / 74 / 74 | 73 / 74 / 74 |
| A2p_1 | 74 | 68 / 74 / 74 | 68 / 74 / 74 |
| A2s2_0 | 68 | 66 / 68 / 68 | 66 / 68 / 68 |
| A2s2_1 | 68 | 68 / 68 / 68 | 68 / 68 / 68 |
| N0_0 | 55 | 55 / 55 / 55 | 55 / 55 / 55 |
| N0_1 | 55 | 55 / 55 / 55 | 55 / 55 / 55 |
| M0_0 | 55 | 53 / 55 / 55 | 53 / 55 / 55 |
| M0_1 | 55 | 54 / 55 / 55 | 55 / 55 / 55 |
| M1_0 | 52 | 43 / 52 / 52 | 43 / 52 / 52 |
| M1_1 | 52 | 50 / 52 / 52 | 52 / 52 / 52 |
| M2p_0 | 74 | 73 / 74 / 74 | 73 / 74 / 74 |
| M2p_1 | 74 | 48 / 74 / 74 | 48 / 74 / 74 |
| M2s_0 | 68 | 64 / 68 / 68 | 64 / 68 / 68 |
| M2s_1 | 68 | 65 / 68 / 68 | 67 / 68 / 68 |

## Solver check (the probing day's logged solves: start and day end traces)

| arm | where | step | kind | solves | proved | stopped | stopped gap in H: max | stopped with gap >= m |
| --- | --- | --- | --- | ---: | ---: | ---: | --- | ---: |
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
