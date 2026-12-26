# P0: customers and networks of the seven feeders

Written by `sf_audit.py` from the dataset's tables and profiles. Recorded load (x 1), before any scale, noise, PV or battery.

## Customers

| feeder | customers | single / three-phase | zero in all 20 days | zero in the first 5 days | mean below 0.05 kW in the first 5 days | the same over 20 days | constant | equal profiles | **kept** | kept single / three-phase |
|---|---:|---|---:|---:|---:|---:|---:|---:|---:|---|
| F83 | 51 | 46 / 5 | 1 | 2 | 8 | 8 | 0 | 0 | **43** | 38 / 5 |
| F101 | 50 | 45 / 5 | 2 | 2 | 11 | 10 | 0 | 0 | **39** | 34 / 5 |
| F100 | 49 | 44 / 5 | 1 | 2 | 8 | 7 | 0 | 0 | **41** | 37 / 4 |
| F397 | 68 | 62 / 6 | 1 | 2 | 9 | 11 | 1 | 0 | **59** | 54 / 5 |
| F34 | 78 | 69 / 9 | 4 | 4 | 17 | 13 | 0 | 0 | **61** | 52 / 9 |
| F95 | 74 | 65 / 9 | 8 | 8 | 13 | 13 | 7 | 0 | **61** | 53 / 8 |
| F36 | 52 | 45 / 7 | 0 | 1 | 8 | 7 | 0 | 0 | **44** | 37 / 7 |
| all | 422 | 376 / 46 | 17 | 21 | 74 | 69 | 8 | 0 | **348** | 305 / 43 |

Constant: no change over the whole record (all of them are zero throughout). Equal profiles: customers with a non-constant profile that another customer has too.

## Energy and the kept customers

Quantiles: smallest, 25%, median, 75%, largest of the kept customers.

| feeder | kWh in 20 days, all | kept | excluded, share of days 1-5 | of days 6-20 | kWh a day | peak hour, kW | standard deviation / mean | excluded, but at 0.05 kW or more later |
|---|---:|---:|---:|---:|---|---|---|---|
| F83 | 5070 | 5016 (98.9%) | 1.02% | 1.08% | 2.27 / 3.43 / 4.85 / 6.42 / 41.87 | 0.4 / 1.1 / 1.64 / 2.03 / 7.16 | 0.15 / 0.85 / 0.96 / 1.16 / 1.4 | none |
| F101 | 6262 | 6119 (97.7%) | 1.76% | 2.50% | 1.26 / 3.36 / 5.37 / 10.9 / 26.97 | 0.22 / 1.34 / 1.86 / 2.53 / 11.05 | 0.31 / 0.94 / 1.1 / 1.31 / 1.85 | 0.048 then 0.050 kW; 0.021 then 0.068 kW |
| F100 | 5673 | 5569 (98.2%) | 1.39% | 1.98% | 1.23 / 3.03 / 4.5 / 6.42 / 45.1 | 0.12 / 1.02 / 1.56 / 1.91 / 8.2 | 0.31 / 0.89 / 1.04 / 1.22 / 1.51 | 0.041 then 0.101 kW |
| F397 | 6866 | 6778 (98.7%) | 1.30% | 1.27% | 0.88 / 3.2 / 5.32 / 6.47 / 24.21 | 0.13 / 1.08 / 1.56 / 2 / 6.17 | 0.24 / 0.83 / 1 / 1.24 / 2.68 | none |
| F34 | 13294 | 13038 (98.1%) | 1.05% | 2.26% | 1.88 / 3.44 / 6.53 / 12.84 / 70.24 | 0.39 / 1.2 / 1.91 / 2.87 / 12.41 | 0.2 / 0.91 / 1.13 / 1.36 / 2.19 | 0.023 then 0.207 kW; 0.008 then 0.080 kW; 0.046 then 0.057 kW; 0.049 then 0.061 kW |
| F95 | 8974 | 8900 (99.2%) | 0.72% | 0.86% | 1.29 / 3.48 / 4.93 / 7.51 / 48.54 | 0.32 / 1.21 / 1.58 / 1.98 / 8.17 | 0.09 / 0.93 / 1.07 / 1.23 / 1.7 | 0.046 then 0.051 kW |
| F36 | 6150 | 6045 (98.3%) | 1.37% | 1.82% | 1.2 / 3.28 / 4.63 / 6.88 / 59.51 | 0.68 / 0.9 / 1.25 / 1.93 / 15.08 | 0.3 / 0.79 / 0.95 / 1.18 / 1.8 | 0.042 then 0.060 kW; 0.040 then 0.075 kW |
| all | 52289 | 51465 (98.4%) | | | | | | |

Customers near the limit (0.045 to 0.055 kW in the first five days; kept from 0.05 on): F101 0.0483; F100 0.0507; F397 0.0473, 0.05; F34 0.0458, 0.0468, 0.0486; F95 0.0461, 0.0516.

## Networks

Lines of the reduced network from 0.5 milliohm a phase conductor on, with two or more customers behind them. Junction lines have another shared line below them. Depth: the most shared lines above one customer.

| feeder | network | customers | loaded buses | shared lines | junction lines | depth | cable to the first junction, mOhm | lines: customers @ mOhm |
|---|---|---:|---:|---:|---:|---:|---:|---|
| F83 | original | 51 | 3 | 2 | 1 | 2 | 4.17 | 35 @ 3.03, 18 @ 7.84 |
| F83 | **screened** | 43 | 3 | 2 | 1 | 2 | 4.17 | 31 @ 3.03, 15 @ 7.84 |
| F101 | original | 50 | 4 | 5 | 2 | 3 | 10.42 | 49 @ 1.69, 28 @ 10.31, 21 @ 2.44, 15 @ 2.24, 13 @ 9.25 |
| F101 | **screened** | 39 | 4 | 5 | 2 | 3 | 10.42 | 38 @ 1.69, 19 @ 10.31, 19 @ 2.44, 10 @ 9.25, 9 @ 2.24 |
| F100 | original | 49 | 4 | 5 | 2 | 3 | 18.14 | 34 @ 6.93, 33 @ 1.48, 17 @ 6.47, 16 @ 2.43, 15 @ 3.04 |
| F100 | **screened** | 41 | 3 | 4 | 1 | 2 | 18.14 | 29 @ 8.41, 16 @ 2.43, 13 @ 6.47, 12 @ 3.04 |
| F397 | original | 68 | 4 | 3 | 2 | 3 | 24.34 | 53 @ 3.83, 35 @ 1.88, 13 @ 6.78 |
| F397 | **screened** | 59 | 4 | 3 | 2 | 3 | 24.34 | 47 @ 3.83, 31 @ 1.88, 11 @ 6.78 |
| F34 | original | 78 | 5 | 7 | 3 | 4 | 10.6 | 61 @ 4.26, 44 @ 4.17, 31 @ 16.37, 17 @ 2.13, 17 @ 2.09, 13 @ 3.67, 13 @ 2.13 |
| F34 | **screened** | 61 | 5 | 7 | 3 | 4 | 10.6 | 51 @ 4.26, 40 @ 4.17, 28 @ 16.37, 12 @ 3.67, 12 @ 2.13, 11 @ 2.09, 10 @ 2.13 |
| F95 | original | 74 | 5 | 7 | 3 | 4 | 11.26 | 56 @ 7.56, 33 @ 8.01, 32 @ 3.26, 23 @ 1.04, 19 @ 5.89, 18 @ 1.04, 13 @ 1.13 |
| F95 | **screened** | 61 | 4 | 6 | 2 | 3 | 11.26 | 45 @ 7.56, 29 @ 11.26, 17 @ 5.89, 16 @ 1.04, 16 @ 1.04, 12 @ 1.13 |
| F36 | original | 52 | 4 | 6 | 2 | 3 | 2.45 | 39 @ 2.43, 27 @ 3.19, 16 @ 1.1, 13 @ 0.69, 12 @ 1.08, 11 @ 52.17 |
| F36 | **screened** | 44 | 4 | 6 | 2 | 3 | 2.45 | 34 @ 2.43, 24 @ 3.19, 14 @ 1.1, 10 @ 52.17, 10 @ 1.08, 10 @ 0.69 |
| all | original | 422 | 29 | 35 | 15 | | | mOhm, quantiles: 0.69 / 1.98 / 3.04 / 6.62 / 52.17 |
| all | screened | 348 | 27 | 33 | 13 | | | mOhm, quantiles: 0.69 / 2.09 / 3.04 / 6.78 / 52.17 |
