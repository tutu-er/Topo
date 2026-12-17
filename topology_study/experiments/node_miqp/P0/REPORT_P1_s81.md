# P0 corrections: VAL0's M days (seeds 81; 8 corrected M days)

MAST accuracy = meters kept in the root-preserving MAST with the truth / meters (M = microgrid PCCs; pooled). 'better / worse / equal' against the reference named in each table, case by case; p (worse) is the one-sided sign test that the row is worse. The A days are not rerun (unchanged by the fix).


## Against VAL0 5 + 0 (start)

| arm | cases | MAST acc. A / M / all % | net kept meters | better / worse / equal | p (worse) | exact trees | right paths % | behind cabinets % | cabinet lines found / all | false lines | certified | wrong cert. (rows) | wrong cert. (full) | minutes mean / max | search-stopped trees |
| --- | ---: | --- | ---: | --- | ---: | ---: | ---: | ---: | --- | ---: | ---: | ---: | --- | --- | ---: |
| VAL0 5 + 0 (start) | 8 | - / 91.4 / 91.4 | - | - | - | 2 | 67.5 | 44.9 | 5 / 10 | 4 | 0 | 0 | - | 45.6 / 96.0 | 6 |
| VAL0 6 + 0 | 8 | - / 97.0 / 97.0 | +28 | 4 / 0 / 4 | 1 | 3 | 74.7 | 56.9 | 6 / 10 | 4 | 0 | 0 | - | 20.7 / 33.7 | 5 |
| VAL0 5 + 1, before the fix | 8 | - / 99.4 / 99.4 | +40 | 6 / 0 / 2 | 1 | 7 | 92.0 | 86.6 | 9 / 10 | 1 | 3 | 0 | - | 51.2 / 106.9 | 1 |
| **VAL0 5 + 1, corrected** | 8 | - / 100.0 / 100.0 | +43 | 6 / 0 / 2 | 1 | 8 | 100.0 | 100.0 | 10 / 10 | 0 | 7 | 0 | - | 44.2 / 82.9 | 1 |

## Against VAL0 6 + 0

| arm | cases | MAST acc. A / M / all % | net kept meters | better / worse / equal | p (worse) | exact trees | right paths % | behind cabinets % | cabinet lines found / all | false lines | certified | wrong cert. (rows) | wrong cert. (full) | minutes mean / max | search-stopped trees |
| --- | ---: | --- | ---: | --- | ---: | ---: | ---: | ---: | --- | ---: | ---: | ---: | --- | --- | ---: |
| VAL0 5 + 0 (start) | 8 | - / 91.4 / 91.4 | -28 | 0 / 4 / 4 | 0.0625 | 2 | 67.5 | 44.9 | 5 / 10 | 4 | 0 | 0 | - | 45.6 / 96.0 | 6 |
| VAL0 6 + 0 | 8 | - / 97.0 / 97.0 | - | - | - | 3 | 74.7 | 56.9 | 6 / 10 | 4 | 0 | 0 | - | 20.7 / 33.7 | 5 |
| VAL0 5 + 1, before the fix | 8 | - / 99.4 / 99.4 | +12 | 5 / 0 / 3 | 1 | 7 | 92.0 | 86.6 | 9 / 10 | 1 | 3 | 0 | - | 51.2 / 106.9 | 1 |
| **VAL0 5 + 1, corrected** | 8 | - / 100.0 / 100.0 | +15 | 5 / 0 / 3 | 1 | 8 | 100.0 | 100.0 | 10 / 10 | 0 | 7 | 0 | - | 44.2 / 82.9 | 1 |

## Against VAL0 5 + 1, before the fix

| arm | cases | MAST acc. A / M / all % | net kept meters | better / worse / equal | p (worse) | exact trees | right paths % | behind cabinets % | cabinet lines found / all | false lines | certified | wrong cert. (rows) | wrong cert. (full) | minutes mean / max | search-stopped trees |
| --- | ---: | --- | ---: | --- | ---: | ---: | ---: | ---: | --- | ---: | ---: | ---: | --- | --- | ---: |
| VAL0 5 + 0 (start) | 8 | - / 91.4 / 91.4 | -40 | 0 / 6 / 2 | 0.0156 | 2 | 67.5 | 44.9 | 5 / 10 | 4 | 0 | 0 | - | 45.6 / 96.0 | 6 |
| VAL0 6 + 0 | 8 | - / 97.0 / 97.0 | -12 | 0 / 5 / 3 | 0.0312 | 3 | 74.7 | 56.9 | 6 / 10 | 4 | 0 | 0 | - | 20.7 / 33.7 | 5 |
| VAL0 5 + 1, before the fix | 8 | - / 99.4 / 99.4 | - | - | - | 7 | 92.0 | 86.6 | 9 / 10 | 1 | 3 | 0 | - | 51.2 / 106.9 | 1 |
| **VAL0 5 + 1, corrected** | 8 | - / 100.0 / 100.0 | +3 | 1 / 0 / 7 | 1 | 8 | 100.0 | 100.0 | 10 / 10 | 0 | 7 | 0 | - | 44.2 / 82.9 | 1 |

## Case by case (kept meters / meters; orders: all / at plain homes; microgrids used / all; CNY a day)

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

Totals: new kwh 2007, new mgs 289, new orders 555, new plain 0, new used 136, old kwh 1862, old mgs 289, old orders 728, old plain 333, old used 134

## Solver check (corrected days and the days before the fix)

| arm | step | kind | solves | proved (2) | stopped (9) | other | stopped gap in H: median / max | stopped with gap >= m | seconds |
| --- | --- | --- | ---: | ---: | ---: | ---: | --- | ---: | ---: |
| corrected | first_tree | bounds | 8 | 8 | 0 | 0 | - | 0 | 38 |
| corrected | first_tree | local | 8 | 0 | 8 | 0 | - | 0 | 791 |
| corrected | first_tree | tree | 8 | 8 | 0 | 0 | - | 0 | 105 |
| corrected | generation | node | 22 | 20 | 2 | 0 | 96.46 / 96.46 | 2 | 1163 |
| corrected | reselect | bounds | 6 | 6 | 0 | 0 | - | 0 | 16 |
| corrected | reselect | local | 6 | 4 | 2 | 0 | - | 0 | 47 |
| corrected | reselect | tree | 6 | 6 | 0 | 0 | - | 0 | 4 |
| corrected | swap | node | 172 | 172 | 0 | 0 | - | 0 | 938 |
| corrected | other | node | 34 | 32 | 2 | 0 | 17.56 / 17.56 | 2 | 287 |
| before | first_tree | bounds | 8 | 8 | 0 | 0 | - | 0 | 41 |
| before | first_tree | local | 8 | 0 | 8 | 0 | - | 0 | 790 |
| before | first_tree | tree | 8 | 8 | 0 | 0 | - | 0 | 83 |
| before | generation | node | 30 | 28 | 2 | 0 | 96.57 / 96.57 | 2 | 1735 |
| before | reselect | bounds | 8 | 8 | 0 | 0 | - | 0 | 26 |
| before | reselect | local | 8 | 4 | 4 | 0 | - | 0 | 71 |
| before | reselect | tree | 8 | 8 | 0 | 0 | - | 0 | 8 |
| before | swap | node | 243 | 243 | 0 | 0 | - | 0 | 1928 |
| before | other | node | 40 | 38 | 2 | 0 | 14.90 / 14.90 | 2 | 392 |
