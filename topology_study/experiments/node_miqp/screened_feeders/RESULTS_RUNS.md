# SF: accuracy

Written by `sf_read.py show`. Means over a feeder's draws or scenarios first, then over the feeders. MAST accuracy comes first.

## Passive days without resources: MAST accuracy, %

| | F83 | F101 | F100 | F397 | F34 | F95 | F36 | mean |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| PROP, x 1, 8 days | 61.6 | 28.2 | 40.2 | 50.0 | 49.2 | 27.0 | 27.3 | 40.5 |
| SB, x 1, 8 days | 30.2 | 28.2 | 23.2 | 35.6 | 29.5 | 29.5 | 25.0 | 28.7 |
| RNJ, x 1, 8 days | 19.8 | 21.8 | 23.2 | 15.3 | 27.0 | 25.4 | 20.5 | 21.8 |
| RG, x 1, 8 days | 32.6 | 15.4 | 9.8 | 25.4 | 17.2 | 13.1 | 22.7 | 19.5 |
| best builder, x 1, 8 days | 15.1 | 17.9 | 15.9 | 14.4 | 14.8 | 13.1 | 18.2 | 15.6 |
| PROP, x 1, 20 days | 94.2 | 35.9 | 41.5 | 61.0 | 50.8 | 29.5 | 29.5 | 48.9 |
| SB, x 1, 20 days | 46.5 | 28.2 | 37.8 | 22.0 | 29.5 | 29.5 | 25.0 | 31.2 |
| RNJ, x 1, 20 days | 25.6 | 30.8 | 30.5 | 28.8 | 22.1 | 24.6 | 19.3 | 26.0 |
| RG, x 1, 20 days | 26.7 | 15.4 | 14.6 | 24.6 | 9.0 | 13.9 | 22.7 | 18.1 |
| best builder, x 1, 20 days | 15.1 | 19.2 | 15.9 | 17.8 | 15.6 | 13.1 | 18.2 | 16.4 |

| | MAST % | complete paths % | behind junctions % | F1 % | precision % | recall % | missing lines | false lines | exact trees | certified lines right / wrong | hours a run | node problems stopped, largest gap |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|---|---:|---|
| PROP, x 1, 8 days | 40.5 | 10.5 | 3.9 | 25.7 | 49.4 | 18.5 | 3.6 | 0.9 | 0 of 14 | 0 / 0 | 2.79 | 130 of 332, 1805.0 |
| SB, x 1, 8 days | 28.7 | 7.3 | 0.0 | 18.9 | 57.1 | 11.4 | 4.1 | 0.2 | 0 of 14 | 0 / 0 | 0.04 | 0 of 14, 0.0 |
| RNJ, x 1, 8 days | 21.8 | 0.2 | 0.0 | 1.3 | 0.9 | 2.4 | 4.6 | 15.9 | 0 of 14 | - | - | - |
| RG, x 1, 8 days | 19.5 | 4.4 | 0.0 | 0.0 | 0.0 | 0.0 | 4.7 | 5.9 | 0 of 14 | - | - | - |
| best builder, x 1, 8 days | 15.6 | 0.2 | 0.0 | 1.3 | 0.7 | 6.2 | 4.4 | 37.0 | 0 of 14 | - | - | - |
| PROP, x 1, 20 days | 48.9 | 22.5 | 20.0 | 41.9 | 63.1 | 33.0 | 3.1 | 0.8 | 1 of 14 | 2 / 0 | 2.81 | 90 of 375, 1796.7 |
| SB, x 1, 20 days | 31.2 | 7.3 | 0.0 | 17.9 | 46.4 | 11.4 | 4.1 | 0.6 | 0 of 14 | 0 / 0 | 0.04 | 0 of 14, 0.0 |
| RNJ, x 1, 20 days | 26.0 | 1.1 | 0.0 | 1.2 | 0.8 | 2.4 | 4.6 | 13.9 | 0 of 14 | - | - | - |
| RG, x 1, 20 days | 18.1 | 3.5 | 0.0 | 0.0 | 0.0 | 0.0 | 4.7 | 5.8 | 0 of 14 | - | - | - |
| best builder, x 1, 20 days | 16.4 | 0.2 | 0.0 | 2.1 | 1.1 | 10.5 | 4.1 | 32.9 | 0 of 14 | - | - | - |

| MAST accuracy, points | mean [95% interval] | cases better / worse / equal | feeders | shown |
|---|---|---|---|---|
| PROP x 1, 20 less 8 days | +8.4 [+2.5, +17.2] | 9 / 0 / 5 | F83 +32.6, F101 +7.7, F100 +1.2, F397 +11.0, F34 +1.6, F95 +2.5, F36 +2.3 | yes |
| PROP less SB, x 1, 20 days | +17.7 [+5.7, +31.4] | 11 / 1 / 2 | F83 +47.7, F101 +7.7, F100 +3.7, F397 +39.0, F34 +21.3, F95 +0.0, F36 +4.5 | yes |
| PROP less SB, x 1, 8 days | +11.8 [+3.8, +20.4] | 7 / 2 / 5 | F83 +31.4, F101 +0.0, F100 +17.1, F397 +14.4, F34 +19.7, F95 -2.5, F36 +2.3 | yes |
| PROP, x 3 less x 1, 20 days | not run | | | |
| PROP, x 3 less x 1, 8 days | not run | | | |
| PROP less SB, x 3, 20 days | not run | | | |

## With M-Adaptive resources, load x 1: MAST accuracy, %

| | F101 | F34 | F397 | F95 | mean |
|---|---:|---:|---:|---:|---:|
| PROP 5 + 0 | 28.2 | 46.7 | - | - | 37.5 (part) |
| PROP 6 + 0 | 26.9 | 43.9 | - | - | 35.4 (part) |
| NOORD 5 + 1 | 27.6 | 45.5 | - | - | 36.5 (part) |
| **PROP 5 + 1** | 31.4 | 48.4 | - | - | 39.9 (part) |
| PROP 8 + 0 | 28.2 | 45.9 | 40.3 | 29.9 | 36.1 |
| PROP 20 + 0 | 33.3 | 52.9 | 56.8 | 31.6 | 43.6 |
| SB 6 + 0 | 16.7 | 36.9 | - | - | 26.8 (part) |
| household, PROP 6 + 0 | 28.2 | 48.4 | 49.2 | 29.5 | 38.8 |
| household, SB 6 + 0 | 28.2 | 29.5 | 22.0 | 27.9 | 26.9 |

| | MAST % | complete paths % | behind junctions % | F1 % | precision % | recall % | missing lines | false lines | exact trees | certified lines right / wrong | hours a run | node problems stopped, largest gap |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|---|---:|---|
| PROP 5 + 0 | 37.5 | 4.2 | 3.4 | 30.3 | 68.8 | 20.7 | 4.8 | 1.2 | 0 of 8 | 0 / 0 | 2.81 | 64 of 263, 762.1 |
| PROP 6 + 0 | 35.4 | 1.3 | 0.0 | 29.0 | 60.0 | 20.7 | 4.8 | 1.6 | 0 of 8 | 0 / 0 | 2.86 | 54 of 228, 803.2 |
| NOORD 5 + 1 | 36.5 | 1.3 | 0.0 | 29.1 | 56.2 | 20.7 | 4.8 | 1.5 | 0 of 8 | 0 / 0 | 3.10 | 101 of 381, 4174.4 |
| **PROP 5 + 1** | 39.9 | 1.3 | 0.0 | 35.5 | 63.5 | 26.1 | 4.4 | 1.2 | 0 of 8 | 0 / 0 | 3.10 | 93 of 388, 763.2 |
| PROP 8 + 0 | 36.1 | 5.4 | 0.0 | 27.2 | 53.5 | 19.4 | 4.1 | 1.2 | 0 of 16 | 0 / 0 | 2.96 | 178 of 437, 1927.0 |
| PROP 20 + 0 | 43.6 | 14.6 | 11.1 | 35.9 | 58.4 | 26.9 | 3.6 | 0.9 | 0 of 16 | 4 / 0 | 2.94 | 147 of 451, 1798.0 |
| SB 6 + 0 | 26.8 | 1.3 | 0.0 | 22.4 | 64.6 | 13.9 | 5.1 | 0.2 | 0 of 8 | 0 / 0 | 0.03 | 0 of 8, 0.0 |
| household, PROP 6 + 0 | 38.8 | 8.6 | 3.4 | 25.3 | 49.0 | 18.1 | 4.1 | 1.1 | 0 of 8 | 0 / 0 | 2.99 | 81 of 243, 1777.3 |
| household, SB 6 + 0 | 26.9 | 5.7 | 0.0 | 14.2 | 43.8 | 8.6 | 4.8 | 0.5 | 0 of 8 | 0 / 0 | 0.06 | 0 of 8, 0.0 |

| MAST accuracy, points | mean [95% interval] | cases better / worse / equal | feeders | shown |
|---|---|---|---|---|
| framework: PROP 5 + 1 less PROP 6 + 0 | +4.5 [+1.6, +8.2] | 6 / 0 / 2 | F101 +4.5, F34 +4.5 | part |
| procurement: PROP 5 + 1 less NOORD 5 + 1 | +3.4 [+0.6, +6.8] | 4 / 0 / 4 | F101 +3.8, F34 +2.9 | part |
| microgrids: M less household, PROP 6 + 0 | -2.9 [-5.3, -0.6] | 0 / 5 / 3 | F101 -1.3, F34 -4.5 | part |
| one probing day: PROP 5 + 1 less PROP 5 + 0 | +2.4 [-0.6, +7.1] | 4 / 1 / 3 | F101 +3.2, F34 +1.6 | part |
| time saved: PROP 5 + 1 less PROP 8 + 0 | +2.8 [-0.3, +7.4] | 4 / 1 / 3 | F101 +3.2, F34 +2.5 | part |
| time saved: PROP 5 + 1 less PROP 20 + 0 | -3.2 [-9.0, +3.8] | 1 / 5 / 2 | F101 -1.9, F34 -4.5 | part |
| PROP 6 + 0 less SB 6 + 0 | +8.6 [+1.2, +16.7] | 4 / 2 / 2 | F101 +10.3, F34 +7.0 | part |

Customers kept by scenario (0, 1: resource configuration 0 with physical draws 0, 1; 2, 3: configuration 1):

| feeder | scenario | customers | PROP 5 + 0 | 6 + 0 | NOORD | PROP 5 + 1 | 8 + 0 | 20 + 0 | day end kept |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| F101 | 0 | 39 | 11 | 9 | 9 | 10 | 11 | 11 | N |
| F101 | 1 | 39 | 11 | 11 | 11 | 11 | 11 | 16 | N |
| F101 | 2 | 39 | 11 | 11 | 12 | 17 | 11 | 11 | N |
| F101 | 3 | 39 | 11 | 11 | 11 | 11 | 11 | 14 | N |
| F34 | 0 | 61 | 29 | 26 | 26 | 29 | 28 | 38 | N |
| F34 | 1 | 61 | 28 | 27 | 29 | 29 | 29 | 29 | N |
| F34 | 2 | 61 | 29 | 28 | 27 | 31 | 28 | 31 | N |
| F34 | 3 | 61 | 28 | 26 | 29 | 29 | 27 | 31 | N |

## The probing day (PROP 5 + 1)

| feeder | scenario | cap kW | hours with orders | orders | participants | kWh accepted / delivered / short | CNY committed / settled | share of the cap, mean | hours at the cap | battery limits bind | questions opened / closed / left | leaders |
|---|---:|---:|---:|---:|---:|---|---|---:|---:|---:|---|---:|
| F101 | 0 | 3.7 | 24 | 37 | 9 | 86 / 82 / 3.5 | 173 / 159 | 98% | 1 | 23 | 203 / 104 / 119 | 0 |
| F101 | 1 | 3.7 | 24 | 56 | 9 | 85 / 81 / 3.6 | 205 / 191 | 97% | 0 | 49 | 154 / 60 / 122 | 0 |
| F101 | 2 | 3.7 | 24 | 58 | 9 | 86 / 84 / 1.5 | 212 / 206 | 97% | 1 | 40 | 439 / 251 / 255 | 0 |
| F101 | 3 | 3.7 | 24 | 42 | 11 | 84 / 83 / 1.1 | 206 / 204 | 96% | 0 | 28 | 161 / 100 / 94 | 0 |
| F34 | 0 | 7.5 | 24 | 64 | 22 | 176 / 175 / 1.1 | 426 / 422 | 98% | 1 | 34 | 112 / 94 / 20 | 0 |
| F34 | 1 | 7.5 | 24 | 55 | 17 | 173 / 168 / 4.4 | 406 / 395 | 96% | 1 | 48 | 97 / 64 / 40 | 0 |
| F34 | 2 | 7.5 | 24 | 62 | 18 | 177 / 169 / 8.4 | 350 / 338 | 98% | 1 | 51 | 132 / 102 / 32 | 1 |
| F34 | 3 | 7.5 | 24 | 65 | 14 | 175 / 168 / 7.5 | 425 / 409 | 97% | 2 | 60 | 84 / 47 / 49 | 0 |
