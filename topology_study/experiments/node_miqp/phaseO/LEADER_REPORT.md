# Phase O follow-up (O4): the leader's prune, VAS (seeds 81-83, 5 + 1, 48 cases)

VAS = VA with the previous leader's prune off (the leader refined by the root swap and the polish at m). VA2 = VA's 5 + 1 run again from the same starts at the same time as VAS. XD, VA and VAL are phase O's rows. MAST accuracy = meters kept in the root-preserving MAST with the truth / meters (pooled; A = homes, M = microgrid PCCs). Minutes are the probing day's. A search-stopped tree had a tree or node MIQP of the day end's search or root swap stopped at its limit.

## 1. 5 + 1

| arm | cases | MAST acc. A / M / all % | vs XD: net | better / worse / equal | p (worse) | exact trees | right paths % | behind cabinets % | cabinet lines found / all | false lines | certified | wrong cert. (rows) | minutes mean / max | search-stopped trees | node MIQPs |
| --- | ---: | --- | ---: | --- | ---: | ---: | ---: | ---: | --- | ---: | ---: | ---: | --- | ---: | ---: |
| XD | 48 | 99.3 / 99.3 / 99.3 | - | - | - | 40 | 92.7 | 87.0 | 53 / 60 | 8 | 25 | 0 | 43.8 / 109.3 | 8 | 1380 |
| VA | 48 | 99.3 / 99.3 / 99.3 | +0 | 0 / 0 / 48 | 1 | 40 | 93.7 | 88.8 | 54 / 60 | 7 | 24 | 0 | 53.7 / 131.4 | 10 | 1421 |
| VA2 | 48 | 99.3 / 99.3 / 99.3 | +0 | 0 / 0 / 48 | 1 | 40 | 92.7 | 87.0 | 53 / 60 | 8 | 26 | 0 | 60.0 / 128.5 | 10 | 1393 |
| VAS | 48 | 99.3 / 99.3 / 99.3 | +0 | 0 / 0 / 48 | 1 | 40 | 92.7 | 87.0 | 53 / 60 | 8 | 26 | 0 | 60.7 / 128.7 | 9 | 1389 |
| VAL | 48 | 99.3 / 99.0 / 99.1 | -6 | 1 / 4 / 43 | 0.188 | 38 | 90.5 | 83.2 | 51 / 60 | 10 | 25 | 0 | 52.5 / 127.6 | 9 | 1428 |

## 2. The recorded reading

Reading 1: VAS against XD by phase O's reading at 5 + 1, search-stopped trees judged against VA2 (the same load). Reading 2: VAS against VA2, the leader's prune alone. VA2 against XD is shown as phase O showed VA.

**VAS against XD**

| criterion | result |
| --- | --- |
| MAST | pass (+0 of 2988, 0/0) |
| right paths | pass (+0.0 pt) |
| behind cabinets | pass (+0.0 pt) |
| exact trees | pass (+0) |
| false lines | pass (+0) |
| cabinet lines | pass (+0) |
| certified | pass (+1) |
| wrong cert. (full) | pass (+0) |
| search-stopped (vs VA2) | pass (-1; vs XD +1, reported) |
| complete | pass (48 of 48) |
| 5 + 1 vs own 6 + 0 | pass (worse 1 vs XD's 1) |

Verdict: COMPARABLE

**VAS against VA2**

| criterion | result |
| --- | --- |
| MAST | pass (+0 of 2988, 0/0) |
| right paths | pass (+0.0 pt) |
| behind cabinets | pass (+0.0 pt) |
| exact trees | pass (+0) |
| false lines | pass (+0) |
| cabinet lines | pass (+0) |
| certified | pass (+0) |
| wrong cert. (full) | pass (+0) |
| search-stopped | pass (-1) |
| complete | pass (48 of 48) |

Verdict: COMPARABLE

**VA2 against XD**

| criterion | result |
| --- | --- |
| MAST | pass (+0 of 2988, 0/0) |
| right paths | pass (+0.0 pt) |
| behind cabinets | pass (+0.0 pt) |
| exact trees | pass (+0) |
| false lines | pass (+0) |
| cabinet lines | pass (+0) |
| certified | pass (+1) |
| wrong cert. (full) | pass (+0) |
| search-stopped | pass (+2) |
| complete | pass (48 of 48) |
| 5 + 1 vs own 6 + 0 | pass (worse 1 vs XD's 1) |

Verdict: COMPARABLE

**Reading:** reading 1 passes, reading 2 passes: VAS is the simplest comparable variant (3 steps removed).

## 3. 5 + 1 against its own 6 + 0 (VA's 6 + 0 for VA, VA2, VAS, VAL)

| arm | own 6 + 0 | cases | better / worse / equal | leader kept (days) | questions asked | CNY a day (mean) |
| --- | --- | ---: | --- | ---: | ---: | ---: |
| XD | XD | 48 | 14 / 1 / 33 | 46 | 479 | 571.5 |
| VA | VA | 48 | 13 / 1 / 34 | 45 | 480 | 557.1 |
| VA2 | VA | 48 | 13 / 1 / 34 | 45 | 480 | 550.3 |
| VAS | VA | 48 | 13 / 1 / 34 | 46 | 480 | 541.1 |
| VAL | VA | 48 | 14 / 2 / 32 | 46 | 480 | 558.5 |

## 4. Pairs from the same starts: the leader into the day end, the leader after its root swap and polish, the final tree

| pair | cases | same leader into the day end | same leader after finish | same final tree | kept: first better / worse | net kept | cabinet lines net |
| --- | ---: | ---: | ---: | ---: | --- | ---: | ---: |
| VAS vs VA2 | 48 | 48 | 48 | 48 | 0 / 0 | +0 | +0 |
| VA2 vs VA | 48 | 48 | 47 | 47 | 0 / 0 | +0 | -1 |
| VAS vs VA | 48 | 48 | 47 | 47 | 0 / 0 | +0 | -1 |
| VA2 vs VAL | 48 | 48 | 43 | 43 | 4 / 1 | +6 | +2 |
| VAS vs VAL | 48 | 48 | 43 | 43 | 4 / 1 | +6 | +2 |

Every case whose final tree differs, VAS against VA2 and VA2 against VA:
- VA2 vs VA, M2p_0_s83: kept 73 vs 73 of 74, cabinets 0 vs 1; same orders and fits each hour: False; same leader in: True; same leader after finish: False; leader prune cuts 0 vs 0; leader kept True vs True; stopped day-end searches True vs True

## 5. The leader's refinement, each step inside each run

| arm | days | root swap changed (proved / stopped) | polish moves | prune cuts (true / false) | leader kept | leader refinement seconds: mean / max | day minutes: mean / max |
| --- | ---: | --- | ---: | --- | ---: | --- | --- |
| XD | 48 | 5 (48 / 0) | 0 | 0 / 0 (sizes [] / []) | 46 | 41.3 / 74.0 | 43.8 / 109.3 |
| VA | 48 | 5 (48 / 0) | 0 | 1 / 0 (sizes [3] / []) | 45 | 54.0 / 95.6 | 53.7 / 131.4 |
| VA2 | 48 | 5 (48 / 0) | 0 | 1 / 0 (sizes [3] / []) | 45 | 46.8 / 71.8 | 60.0 / 128.5 |
| VAS | 48 | 5 (48 / 0) | 0 | 0 / 0 (sizes [] / []) | 46 | 45.4 / 69.8 | 60.7 / 128.7 |
| VAL | 48 | 0 (0 / 0) | 0 | 0 / 0 (sizes [] / []) | 46 | 32.8 / 64.3 | 52.5 / 127.6 |

## 6. The solver check: the day end's solves per step and kind

| arm | step | kind | solves | proved (2) | stopped (9) | other | stopped gap in H: median / max | stopped with gap >= m | seconds |
| --- | --- | --- | ---: | ---: | ---: | ---: | --- | ---: | ---: |
| XD | first_tree | bounds | 48 | 48 | 0 | 0 | - | 0 | 285 |
| XD | first_tree | local | 48 | 0 | 48 | 0 | - | 0 | 4633 |
| XD | first_tree | tree | 48 | 48 | 0 | 0 | - | 0 | 657 |
| XD | generation | node | 171 | 161 | 10 | 0 | 79.33 / 211.21 | 9 | 6894 |
| XD | reselect | bounds | 42 | 42 | 0 | 0 | - | 0 | 142 |
| XD | reselect | local | 42 | 16 | 26 | 0 | - | 0 | 372 |
| XD | reselect | tree | 42 | 42 | 0 | 0 | - | 0 | 41 |
| XD | root_swap | node | 48 | 48 | 0 | 0 | - | 0 | 591 |
| XD | swap | node | 1161 | 1161 | 0 | 0 | - | 0 | 7249 |
| XD | other | node | 181 | 169 | 12 | 0 | 10.91 / 15.91 | 11 | 1784 |
| XD | prev_root_swap | node | 48 | 48 | 0 | 0 | - | 0 | 612 |
| VA | first_tree | bounds | 48 | 48 | 0 | 0 | - | 0 | 385 |
| VA | first_tree | local | 48 | 0 | 48 | 0 | - | 0 | 4771 |
| VA | first_tree | tree | 48 | 48 | 0 | 0 | - | 0 | 900 |
| VA | generation | node | 169 | 152 | 17 | 0 | 80.69 / 282.77 | 15 | 9395 |
| VA | reselect | bounds | 44 | 44 | 0 | 0 | - | 0 | 180 |
| VA | reselect | local | 44 | 17 | 27 | 0 | - | 0 | 421 |
| VA | reselect | tree | 44 | 44 | 0 | 0 | - | 0 | 59 |
| VA | swap | node | 1252 | 1252 | 0 | 0 | - | 0 | 10375 |
| VA | other | node | 181 | 169 | 12 | 0 | 15.19 / 18.30 | 12 | 2044 |
| VA | prev_root_swap | node | 48 | 48 | 0 | 0 | - | 0 | 852 |
| VA2 | first_tree | bounds | 48 | 48 | 0 | 0 | - | 0 | 332 |
| VA2 | first_tree | local | 48 | 0 | 48 | 0 | - | 0 | 4723 |
| VA2 | first_tree | tree | 48 | 48 | 0 | 0 | - | 0 | 704 |
| VA2 | generation | node | 180 | 164 | 16 | 0 | 60.19 / 126.74 | 15 | 9319 |
| VA2 | reselect | bounds | 45 | 45 | 0 | 0 | - | 0 | 171 |
| VA2 | reselect | local | 45 | 18 | 27 | 0 | - | 0 | 406 |
| VA2 | reselect | tree | 45 | 45 | 0 | 0 | - | 0 | 49 |
| VA2 | swap | node | 1213 | 1213 | 0 | 0 | - | 0 | 9550 |
| VA2 | other | node | 181 | 169 | 12 | 0 | 12.30 / 20.88 | 12 | 1929 |
| VA2 | prev_root_swap | node | 48 | 48 | 0 | 0 | - | 0 | 762 |
| VAS | first_tree | bounds | 48 | 48 | 0 | 0 | - | 0 | 361 |
| VAS | first_tree | local | 48 | 0 | 48 | 0 | - | 0 | 4723 |
| VAS | first_tree | tree | 48 | 48 | 0 | 0 | - | 0 | 773 |
| VAS | generation | node | 170 | 157 | 13 | 0 | 56.53 / 124.29 | 12 | 8954 |
| VAS | reselect | bounds | 46 | 46 | 0 | 0 | - | 0 | 165 |
| VAS | reselect | local | 46 | 18 | 28 | 0 | - | 0 | 414 |
| VAS | reselect | tree | 46 | 46 | 0 | 0 | - | 0 | 48 |
| VAS | swap | node | 1219 | 1218 | 1 | 0 | 10.55 / 10.55 | 1 | 9599 |
| VAS | other | node | 181 | 169 | 12 | 0 | 12.84 / 20.88 | 12 | 1945 |
| VAS | prev_root_swap | node | 48 | 48 | 0 | 0 | - | 0 | 725 |

## 7. Wrong certificates: the full check (every false cabinet line)

| arm | start (5 + 0): wrong of false | day 1 (5 + 1): wrong of false |
| --- | --- | --- |
| XD | 0 of 19 | 0 of 7 |
| VA | 0 of 20 | 0 of 6 |
| VA2 | 0 of 20 | 0 of 7 |
| VAS | 0 of 20 | 0 of 7 |
| VAL | 0 of 20 | 0 of 9 |

## 8. The predictions (recorded before any row)

1. VAS = VA2 in the final tree where VA2's leader prune cut nothing: 47 of 47.
2. N0_0 s83: VAS kept 55 of 55 (predicted 55), leader kept True; VA2 kept 55. VAS's kept meters = VA's in 48 of 48 (predicted 48).
3. The leader's refinement: VAS 2179 s, VA2 2248 s over the days (predicted saving under 1% of a day).
4. VA2 = VA in the final tree: 47 of 48 (predicted at least 46 of 48).
