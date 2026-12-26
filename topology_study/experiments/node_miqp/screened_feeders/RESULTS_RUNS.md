# SF: accuracy

Written by `sf_read.py show`. Means over a feeder's draws or scenarios first, then over the feeders. MAST accuracy comes first.

## Passive days without resources: MAST accuracy, %

| | F83 | F101 | F100 | F397 | F34 | F95 | F36 | mean |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| PROP, x 1, 20 days | 94.2 | 35.9 | 41.5 | 61.0 | 50.8 | 29.5 | 29.5 | 48.9 |
| SB, x 1, 20 days | 46.5 | 28.2 | 37.8 | 22.0 | 29.5 | 29.5 | 25.0 | 31.2 |
| RNJ, x 1, 20 days | 25.6 | 30.8 | 30.5 | 28.8 | 22.1 | 24.6 | 19.3 | 26.0 |
| RG, x 1, 20 days | 26.7 | 15.4 | 14.6 | 24.6 | 9.0 | 13.9 | 22.7 | 18.1 |
| best builder, x 1, 20 days | 15.1 | 19.2 | 15.9 | 17.8 | 15.6 | 13.1 | 18.2 | 16.4 |

| | MAST % | complete paths % | behind junctions % | F1 % | precision % | recall % | missing lines | false lines | exact trees | certified lines right / wrong | hours a run | node problems stopped, largest gap |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|---|---:|---|
| PROP, x 1, 20 days | 48.9 | 22.5 | 20.0 | 41.9 | 63.1 | 33.0 | 3.1 | 0.8 | 1 of 14 | 2 / 0 | 2.81 | 90 of 375, 1796.7 |
| SB, x 1, 20 days | 31.2 | 7.3 | 0.0 | 17.9 | 46.4 | 11.4 | 4.1 | 0.6 | 0 of 14 | 0 / 0 | 0.04 | 0 of 14, 0.0 |
| RNJ, x 1, 20 days | 26.0 | 1.1 | 0.0 | 1.2 | 0.8 | 2.4 | 4.6 | 13.9 | 0 of 14 | - | - | - |
| RG, x 1, 20 days | 18.1 | 3.5 | 0.0 | 0.0 | 0.0 | 0.0 | 4.7 | 5.8 | 0 of 14 | - | - | - |
| best builder, x 1, 20 days | 16.4 | 0.2 | 0.0 | 2.1 | 1.1 | 10.5 | 4.1 | 32.9 | 0 of 14 | - | - | - |

| MAST accuracy, points | mean [95% interval] | cases better / worse / equal | feeders | shown |
|---|---|---|---|---|
| PROP x 1, 20 less 8 days | not run | | | |
| PROP less SB, x 1, 20 days | +17.7 [+5.7, +31.4] | 11 / 1 / 2 | F83 +47.7, F101 +7.7, F100 +3.7, F397 +39.0, F34 +21.3, F95 +0.0, F36 +4.5 | yes |
| PROP less SB, x 1, 8 days | not run | | | |
| PROP, x 3 less x 1, 20 days | not run | | | |
| PROP, x 3 less x 1, 8 days | not run | | | |
| PROP less SB, x 3, 20 days | not run | | | |

## With M-Adaptive resources, load x 1: MAST accuracy, %

| | F101 | F34 | F397 | F95 | mean |
|---|---:|---:|---:|---:|---:|
| PROP 8 + 0 | 28.2 | 45.9 | 40.3 | 29.9 | 36.1 |
| PROP 20 + 0 | 33.3 | 52.9 | 56.8 | 31.6 | 43.6 |
| household, PROP 6 + 0 | 28.2 | 48.4 | 49.2 | 29.5 | 38.8 |
| household, SB 6 + 0 | 28.2 | 29.5 | 22.0 | 27.9 | 26.9 |

| | MAST % | complete paths % | behind junctions % | F1 % | precision % | recall % | missing lines | false lines | exact trees | certified lines right / wrong | hours a run | node problems stopped, largest gap |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|---|---:|---|
| PROP 8 + 0 | 36.1 | 5.4 | 0.0 | 27.2 | 53.5 | 19.4 | 4.1 | 1.2 | 0 of 16 | 0 / 0 | 2.96 | 178 of 437, 1927.0 |
| PROP 20 + 0 | 43.6 | 14.6 | 11.1 | 35.9 | 58.4 | 26.9 | 3.6 | 0.9 | 0 of 16 | 4 / 0 | 2.94 | 147 of 451, 1798.0 |
| household, PROP 6 + 0 | 38.8 | 8.6 | 3.4 | 25.3 | 49.0 | 18.1 | 4.1 | 1.1 | 0 of 8 | 0 / 0 | 2.99 | 81 of 243, 1777.3 |
| household, SB 6 + 0 | 26.9 | 5.7 | 0.0 | 14.2 | 43.8 | 8.6 | 4.8 | 0.5 | 0 of 8 | 0 / 0 | 0.06 | 0 of 8, 0.0 |

| MAST accuracy, points | mean [95% interval] | cases better / worse / equal | feeders | shown |
|---|---|---|---|---|
| framework: PROP 5 + 1 less PROP 6 + 0 | not run | | | |
| procurement: PROP 5 + 1 less NOORD 5 + 1 | not run | | | |
| microgrids: M less household, PROP 6 + 0 | not run | | | |
| one probing day: PROP 5 + 1 less PROP 5 + 0 | not run | | | |
| time saved: PROP 5 + 1 less PROP 8 + 0 | not run | | | |
| time saved: PROP 5 + 1 less PROP 20 + 0 | not run | | | |
| PROP 6 + 0 less SB 6 + 0 | not run | | | |
