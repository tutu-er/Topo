# M2p on seed 81 (development seed): every method, rung and probing-day version

Made by `diagnostics/case_table.py M2p_0 M2p_1` on 2026-12-02. Seed 81 is the tuning seed. Basic (arm B) was not run on mg_balanced seed 81, because quick tests used --arms D. Right path = the meter's whole path to the transformer is right.

### main_edp_dev_M2p_0_n74_s81 (74 meters, cabinet lines of [31, 22] meters)

| rung / method | right path | behind cabinets | F1 | extra / missing lines | cabinet lines found / certified | day's cost (CNY) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| builder rnj, 8 days | 0/74 (0%) | 0/53 | 0.420 | 51 / 7 | 0 / — of 2 | — |
| builder nj, 8 days | 0/74 (0%) | 0/53 | 0.420 | 51 / 7 | 0 / — of 2 | — |
| builder rg, 8 days | 0/74 (0%) | 0/53 | 0.189 | 39 / 21 | 0 / — of 2 | — |
| builder volt, 8 days | 0/74 (0%) | 0/53 | 0.500 | 47 / 3 | 0 / — of 2 | — |
| builder volt_m, 8 days | 0/74 (0%) | 0/53 | 0.480 | 48 / 4 | 0 / — of 2 | — |
| builder resid, 8 days | 0/74 (0%) | 0/53 | 0.220 | 61 / 17 | 0 / — of 2 | — |
| builder rrows, 8 days | 0/74 (0%) | 0/53 | 0.400 | 52 / 8 | 0 / — of 2 | — |
| builder upgma, 8 days | 0/74 (0%) | 0/53 | 0.380 | 53 / 9 | 0 / — of 2 | — |
| builder ward, 8 days | 0/74 (0%) | 0/53 | 0.360 | 54 / 10 | 0 / — of 2 | — |
| proposed (Algorithm 1), 8 days | 74/74 (100%) | 53/53 | 1.000 | 0 / 0 | 2 / 0 of 2 | — |
| proposed + root swap and polish (8 + 0) | 74/74 (100%) | 53/53 | 1.000 | 0 / 0 | 2 / 0 of 2 | — |
| 7 passive days | 52/74 (70%) | 31/53 | 0.964 | 1 / 1 | 1 / 0 of 2 | — |
| 7 + 1, old day (as run) | 74/74 (100%) | 53/53 | 1.000 | 0 / 0 | 2 / 0 of 2 | 529 |
| 7 + 1, simplified | 74/74 (100%) | 53/53 | 1.000 | 0 / 0 | 2 / 2 of 2 | 580 |
| 7 + 1, combined | 74/74 (100%) | 53/53 | 1.000 | 0 / 0 | 2 / 2 of 2 | 688 |
| 7 + 1, combined + end climb | 74/74 (100%) | 53/53 | 1.000 | 0 / 0 | 2 / 2 of 2 | 688 |
| 7 + 1, combined + stakes | 52/74 (70%) | 31/53 | 0.964 | 1 / 1 | 1 / 1 of 2 | 820 |
| 7 + 1, combined + stakes + end climb | 52/74 (70%) | 31/53 | 0.964 | 1 / 1 | 1 / 1 of 2 | 820 |
| 6 passive days | 48/74 (65%) | 31/53 | 0.873 | 3 / 4 | 1 / 0 of 2 | — |
| 6 + 1, simplified | 48/74 (65%) | 31/53 | 0.945 | 1 / 2 | 1 / 1 of 2 | 726 |
| 6 + 1, combined | 74/74 (100%) | 53/53 | 1.000 | 0 / 0 | 2 / 2 of 2 | 765 |
| 6 + 1, combined + end climb | 74/74 (100%) | 53/53 | 1.000 | 0 / 0 | 2 / 2 of 2 | 765 |
| 6 + 1, combined + stakes | 48/74 (65%) | 31/53 | 0.945 | 1 / 2 | 1 / 1 of 2 | 664 |
| 6 + 1, combined + stakes + end climb | 48/74 (65%) | 31/53 | 0.945 | 1 / 2 | 1 / 1 of 2 | 664 |

### main_edp_dev_M2p_1_n74_s81 (74 meters, cabinet lines of [31, 22] meters)

| rung / method | right path | behind cabinets | F1 | extra / missing lines | cabinet lines found / certified | day's cost (CNY) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| builder rnj, 8 days | 0/74 (0%) | 0/53 | 0.380 | 53 / 9 | 0 / — of 2 | — |
| builder nj, 8 days | 0/74 (0%) | 0/53 | 0.380 | 53 / 9 | 0 / — of 2 | — |
| builder rg, 8 days | 0/74 (0%) | 0/53 | 0.162 | 40 / 22 | 0 / — of 2 | — |
| builder volt, 8 days | 2/74 (3%) | 0/53 | 0.460 | 49 / 5 | 0 / — of 2 | — |
| builder volt_m, 8 days | 0/74 (0%) | 0/53 | 0.440 | 50 / 6 | 0 / — of 2 | — |
| builder resid, 8 days | 0/74 (0%) | 0/53 | 0.200 | 62 / 18 | 0 / — of 2 | — |
| builder rrows, 8 days | 0/74 (0%) | 0/53 | 0.420 | 51 / 7 | 0 / — of 2 | — |
| builder upgma, 8 days | 0/74 (0%) | 0/53 | 0.280 | 58 / 14 | 0 / — of 2 | — |
| builder ward, 8 days | 0/74 (0%) | 0/53 | 0.260 | 59 / 15 | 0 / — of 2 | — |
| proposed (Algorithm 1), 8 days | 21/74 (28%) | 0/53 | 0.873 | 3 / 4 | 0 / 0 of 2 | — |
| proposed + root swap and polish (8 + 0) | 43/74 (58%) | 22/53 | 0.909 | 2 / 3 | 1 / 0 of 2 | — |
| 7 passive days | 70/74 (95%) | 49/53 | 0.982 | 0 / 1 | 2 / 0 of 2 | — |
| 7 + 1, old day (as run) | 74/74 (100%) | 53/53 | 1.000 | 0 / 0 | 2 / 1 of 2 | 665 |
| 7 + 1, simplified | 74/74 (100%) | 53/53 | 1.000 | 0 / 0 | 2 / 2 of 2 | 496 |
| 7 + 1, combined | 21/74 (28%) | 0/53 | 0.929 | 2 / 2 | 0 / 0 of 2 | 709 |
| 7 + 1, combined + end climb | 74/74 (100%) | 53/53 | 1.000 | 0 / 0 | 2 / 1 of 2 | 709 |
| 7 + 1, combined + stakes | 74/74 (100%) | 53/53 | 1.000 | 0 / 0 | 2 / 1 of 2 | 616 |
| 7 + 1, combined + stakes + end climb | 74/74 (100%) | 53/53 | 1.000 | 0 / 0 | 2 / 1 of 2 | 616 |
| 6 passive days | 21/74 (28%) | 0/53 | 0.943 | 0 / 3 | 0 / 0 of 2 | — |
| 6 + 1, simplified | 43/74 (58%) | 22/53 | 0.964 | 1 / 1 | 1 / 0 of 2 | 201 |
| 6 + 1, combined | 74/74 (100%) | 53/53 | 1.000 | 0 / 0 | 2 / 1 of 2 | 910 |
| 6 + 1, combined + end climb | 74/74 (100%) | 53/53 | 1.000 | 0 / 0 | 2 / 1 of 2 | 910 |
| 6 + 1, combined + stakes | 74/74 (100%) | 53/53 | 1.000 | 0 / 0 | 2 / 0 of 2 | 843 |
| 6 + 1, combined + stakes + end climb | 74/74 (100%) | 53/53 | 1.000 | 0 / 0 | 2 / 0 of 2 | 843 |
