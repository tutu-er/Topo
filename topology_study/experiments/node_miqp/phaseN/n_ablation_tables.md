# Phase N: the ablation of XD at 8 + 0 (seeds 81-83, 48 cases)

MAST accuracy = meters kept in the root-preserving MAST with the truth / meters (pooled). 'vs XDrep' counts cases where the arm keeps more / fewer / the same meters than XD's repeat in the same batch; p (worse) is the one-sided sign test that the arm is worse (the part helps), p (better) that it is better. Crossing trees are left out. A search-stopped tree had a tree or node MIQP of the topology search stopped at its time limit (rows without solve_log: any node MIQP, the certificate's included). SBD has no certificate: N/A. XDG keeps the node MIQP in the root swap and the certificate.

### 1. Full sample

| arm | part off | cases | MAST acc. A / M / all % | vs XDrep better / worse / equal | p (worse) | p (better) | right paths % | behind cabinets % | cabinet lines | F1 | false lines | certified | wrong cert. (rows) | minutes mean / max | search-stopped trees |
| --- | --- | ---: | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- | ---: | --- | ---: |
| XDrep |  | 48 | 99.8 / 97.4 / 98.6 | - | - | - | 95.4 | 92.5 | 56 / 60 | 0.991 | 6 | 27 of 56 | 0 | 13.5 / 56.3 | 5 |
| XDG | greedy at wide nodes (generation, swaps) | 48 | 99.8 / 97.4 / 98.6 | 1 / 1 / 46 | 0.75 | 0.75 | 93.8 | 89.4 | 54 / 60 | 0.989 | 8 | 27 of 54 | 0 | 7.4 / 17.4 | 1 |
| XD1 | vote pool off | 48 | 99.1 / 98.9 / 99.0 | 1 / 2 / 45 | 0.5 | 0.875 | 95.6 | 92.8 | 57 / 60 | 0.990 | 8 | 27 of 57 | 0 | 28.2 / 39.8 | 43 |
| XDN | no selection | 48 | 99.6 / 97.4 / 98.5 | 0 / 1 / 47 | 0.5 | 1 | 94.4 | 90.6 | 55 / 60 | 0.990 | 7 | 27 of 55 | 0 | 14.9 / 60.8 | 7 |
| XDW | no pass swaps | 48 | 99.8 / 97.2 / 98.5 | 0 / 1 / 47 | 0.5 | 1 | 94.7 | 91.1 | 55 / 60 | 0.990 | 7 | 27 of 55 | 0 | 8.3 / 28.0 | 5 |
| XDE | no end steps | 48 | 99.7 / 97.4 / 98.6 | 2 / 5 / 41 | 0.227 | 0.938 | 87.4 | 78.0 | 48 / 60 | 0.982 | 19 | 26 of 48 | 0 | 12.9 / 51.9 | 5 |
| XDP | no wide-node price | 48 | 97.3 / 93.5 / 95.4 | 1 / 8 / 39 | 0.0195 | 0.998 | 91.8 | 92.0 | 58 / 60 | 0.989 | 13 | 27 of 58 | 0 | 13.1 / 34.0 | 5 |
| SBD | no node MIQP at all | 48 | 59.8 / 55.1 / 57.4 | 0 / 36 / 12 | 1.46e-11 | 1 | 42.0 | 0.0 | 0 / 60 | 0.958 | 13 | N/A | N/A | 4.9 / 10.3 | 0 |
| XD (M) |  | 48 | 99.8 / 97.4 / 98.6 | 0 / 0 / 48 | 1 | 1 | 95.4 | 92.5 | 56 / 60 | 0.991 | 6 | 27 of 56 | 0 | 12.9 / 48.0 | 5 |
| X240 (H) |  | 48 | 99.8 / 97.2 / 98.5 | 0 / 2 / 46 | 0.25 | 1 | 95.3 | 92.3 | 56 / 60 | 0.991 | 5 | 27 of 56 | 0 | 12.2 / 51.5 | 4 |
| XSF (L) |  | 48 | 97.3 / 93.5 / 95.4 | 1 / 8 / 39 | 0.0195 | 0.998 | 91.8 | 92.0 | 58 / 60 | 0.989 | 13 | 27 of 58 | 0 | 12.2 / 27.2 | 7 |
| SB (H) |  | 48 | 59.8 / 55.1 / 57.4 | 0 / 36 / 12 | 1.46e-11 | 1 | 42.0 | 0.0 | 0 / 60 | 0.958 | 13 | N/A | N/A | 4.4 / 9.3 | 0 |

### 2. Solver-controlled: neither tree search-stopped

| arm | part off | cases | MAST acc. A / M / all % | vs XDrep better / worse / equal | p (worse) | p (better) | right paths % | behind cabinets % | cabinet lines | F1 | false lines | certified | wrong cert. (rows) | minutes mean / max | search-stopped trees |
| --- | --- | ---: | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- | ---: | --- | ---: |
| XDrep |  | 43 | 99.8 / 99.4 / 99.6 | - | - | - | 99.2 | 98.9 | 52 / 52 | 0.995 | 2 | 27 of 52 | 0 | 11.8 / 23.8 | 0 |
| XDG | greedy at wide nodes (generation, swaps) | 43 | 99.8 / 99.4 / 99.6 | 0 / 0 / 43 | 1 | 1 | 99.2 | 98.9 | 52 / 52 | 0.995 | 2 | 27 of 52 | 0 | 6.8 / 16.0 | 0 |
| XD1 | vote pool off | 5 | 100.0 / 100.0 / 100.0 | 0 / 0 / 5 | 1 | 1 | 100.0 | 100.0 | 4 / 4 | 1.000 | 0 | 2 of 4 | 0 | 20.1 / 29.4 | 0 |
| XDN | no selection | 41 | 99.8 / 99.4 / 99.6 | 0 / 0 / 41 | 1 | 1 | 99.1 | 98.9 | 52 / 52 | 0.995 | 2 | 27 of 52 | 0 | 12.2 / 24.7 | 0 |
| XDW | no pass swaps | 43 | 99.8 / 99.2 / 99.5 | 0 / 1 / 42 | 0.5 | 1 | 98.3 | 97.4 | 51 / 52 | 0.994 | 3 | 27 of 51 | 0 | 7.1 / 14.4 | 0 |
| XDE | no end steps | 43 | 99.7 / 99.3 / 99.5 | 1 / 4 / 38 | 0.188 | 0.969 | 91.9 | 85.8 | 46 / 52 | 0.987 | 12 | 26 of 46 | 0 | 11.3 / 23.7 | 0 |
| XDP | no wide-node price | 43 | 97.1 / 93.3 / 95.4 | 0 / 7 / 36 | 0.00781 | 1 | 93.7 | 96.0 | 52 / 52 | 0.991 | 9 | 27 of 52 | 0 | 11.8 / 22.4 | 0 |
| SBD | no node MIQP at all | 43 | 60.7 / 55.5 / 58.3 | 0 / 32 / 11 | 2.33e-10 | 1 | 42.5 | 0.0 | 0 / 52 | 0.960 | 12 | N/A | N/A | 4.5 / 9.4 | 0 |
| XD (M) |  | 43 | 99.8 / 99.4 / 99.6 | 0 / 0 / 43 | 1 | 1 | 99.2 | 98.9 | 52 / 52 | 0.995 | 2 | 27 of 52 | 0 | 11.2 / 22.9 | 0 |
| X240 (H) |  | 43 | 99.8 / 99.2 / 99.5 | 0 / 2 / 41 | 0.25 | 1 | 99.1 | 98.7 | 52 / 52 | 0.995 | 1 | 27 of 52 | 0 | 10.5 / 20.0 | 0 |
| XSF (L) |  | 41 | 99.0 / 95.5 / 97.4 | 0 / 5 / 36 | 0.0312 | 1 | 96.1 | 96.0 | 52 / 52 | 0.993 | 7 | 27 of 52 | 0 | 11.0 / 20.5 | 0 |
| SB (H) |  | 43 | 60.7 / 55.5 / 58.3 | 0 / 32 / 11 | 2.33e-10 | 1 | 42.5 | 0.0 | 0 / 52 | 0.960 | 12 | N/A | N/A | 4.0 / 9.3 | 0 |

### 3. The solver check per step and kind (solve_log)

| arm | step | kind | solves | proved (2) | stopped (9) | other | stopped gap in H: median / max | stopped with gap >= m | seconds |
| --- | --- | --- | ---: | ---: | ---: | ---: | --- | ---: | ---: |
| XDrep | first_tree | bounds | 48 | 48 | 0 | 0 | - | 0 | 341 |
| XDrep | first_tree | local | 48 | 0 | 48 | 0 | - | 0 | 4733 |
| XDrep | first_tree | tree | 48 | 48 | 0 | 0 | - | 0 | 623 |
| XDrep | generation | node | 163 | 156 | 7 | 0 | 95.33 / 158.61 | 7 | 7130 |
| XDrep | reselect | bounds | 41 | 41 | 0 | 0 | - | 0 | 144 |
| XDrep | reselect | local | 41 | 16 | 25 | 0 | - | 0 | 366 |
| XDrep | reselect | tree | 41 | 41 | 0 | 0 | - | 0 | 35 |
| XDrep | root_swap | node | 48 | 47 | 1 | 0 | 83.08 / 83.08 | 1 | 1045 |
| XDrep | swap | node | 1182 | 1178 | 4 | 0 | 83.13 / 119.31 | 4 | 10973 |
| XDrep | certificate | node | 57 | 56 | 1 | 0 | 396.16 / 396.16 | 1 | 778 |
| XDG | first_tree | bounds | 48 | 48 | 0 | 0 | - | 0 | 343 |
| XDG | first_tree | local | 48 | 0 | 48 | 0 | - | 0 | 4744 |
| XDG | first_tree | tree | 48 | 48 | 0 | 0 | - | 0 | 645 |
| XDG | reselect | bounds | 40 | 40 | 0 | 0 | - | 0 | 144 |
| XDG | reselect | local | 40 | 15 | 25 | 0 | - | 0 | 362 |
| XDG | reselect | tree | 40 | 40 | 0 | 0 | - | 0 | 36 |
| XDG | root_swap | node | 48 | 47 | 1 | 0 | 101.26 / 101.26 | 1 | 1014 |
| XDG | certificate | node | 54 | 54 | 0 | 0 | - | 0 | 680 |
| XD1 | first_tree | bounds | 48 | 48 | 0 | 0 | - | 0 | 2518 |
| XD1 | first_tree | local | 48 | 0 | 48 | 0 | - | 0 | 4790 |
| XD1 | first_tree | tree | 48 | 5 | 43 | 0 | 68.97 / 214.27 | 43 | 39225 |
| XD1 | generation | node | 86 | 86 | 0 | 0 | - | 0 | 2039 |
| XD1 | reselect | bounds | 36 | 36 | 0 | 0 | - | 0 | 143 |
| XD1 | reselect | local | 36 | 12 | 24 | 0 | - | 0 | 350 |
| XD1 | reselect | tree | 36 | 36 | 0 | 0 | - | 0 | 34 |
| XD1 | root_swap | node | 48 | 48 | 0 | 0 | - | 0 | 774 |
| XD1 | swap | node | 1263 | 1263 | 0 | 0 | - | 0 | 8090 |
| XD1 | certificate | node | 57 | 57 | 0 | 0 | - | 0 | 721 |
| XDN | first_tree | bounds | 48 | 48 | 0 | 0 | - | 0 | 347 |
| XDN | first_tree | local | 48 | 0 | 48 | 0 | - | 0 | 4740 |
| XDN | first_tree | tree | 48 | 48 | 0 | 0 | - | 0 | 642 |
| XDN | generation | node | 158 | 150 | 8 | 0 | 95.33 / 162.02 | 7 | 7028 |
| XDN | root_swap | node | 48 | 46 | 2 | 0 | 93.66 / 93.66 | 2 | 1090 |
| XDN | swap | node | 1228 | 1225 | 3 | 0 | 81.72 / 103.12 | 3 | 11827 |
| XDN | certificate | node | 56 | 55 | 1 | 0 | 396.16 / 396.16 | 1 | 798 |
| XDW | first_tree | bounds | 48 | 48 | 0 | 0 | - | 0 | 340 |
| XDW | first_tree | local | 48 | 0 | 48 | 0 | - | 0 | 4735 |
| XDW | first_tree | tree | 48 | 48 | 0 | 0 | - | 0 | 625 |
| XDW | generation | node | 166 | 158 | 8 | 0 | 99.20 / 173.81 | 8 | 7489 |
| XDW | reselect | bounds | 44 | 44 | 0 | 0 | - | 0 | 164 |
| XDW | reselect | local | 44 | 16 | 28 | 0 | - | 0 | 405 |
| XDW | reselect | tree | 44 | 44 | 0 | 0 | - | 0 | 40 |
| XDW | root_swap | node | 48 | 47 | 1 | 0 | 110.20 / 110.20 | 1 | 1135 |
| XDW | certificate | node | 56 | 55 | 1 | 0 | 396.16 / 396.16 | 1 | 800 |
| XDE | first_tree | bounds | 48 | 48 | 0 | 0 | - | 0 | 342 |
| XDE | first_tree | local | 48 | 0 | 48 | 0 | - | 0 | 4739 |
| XDE | first_tree | tree | 48 | 48 | 0 | 0 | - | 0 | 646 |
| XDE | generation | node | 163 | 156 | 7 | 0 | 95.33 / 180.25 | 7 | 7244 |
| XDE | reselect | bounds | 41 | 41 | 0 | 0 | - | 0 | 147 |
| XDE | reselect | local | 41 | 16 | 25 | 0 | - | 0 | 367 |
| XDE | reselect | tree | 41 | 41 | 0 | 0 | - | 0 | 37 |
| XDE | swap | node | 1182 | 1178 | 4 | 0 | 92.62 / 119.31 | 4 | 11287 |
| XDE | certificate | node | 51 | 50 | 1 | 0 | 270.50 / 270.50 | 1 | 727 |
| XDP | first_tree | bounds | 48 | 48 | 0 | 0 | - | 0 | 344 |
| XDP | first_tree | local | 48 | 0 | 48 | 0 | - | 0 | 4736 |
| XDP | first_tree | tree | 48 | 48 | 0 | 0 | - | 0 | 635 |
| XDP | generation | node | 165 | 158 | 7 | 0 | 95.33 / 162.02 | 7 | 6925 |
| XDP | reselect | bounds | 44 | 44 | 0 | 0 | - | 0 | 153 |
| XDP | reselect | local | 44 | 19 | 25 | 0 | - | 0 | 387 |
| XDP | reselect | tree | 44 | 44 | 0 | 0 | - | 0 | 40 |
| XDP | root_swap | node | 48 | 48 | 0 | 0 | - | 0 | 1078 |
| XDP | swap | node | 1119 | 1119 | 0 | 0 | - | 0 | 8057 |
| XDP | certificate | node | 60 | 58 | 2 | 0 | 19.12 / 19.12 | 2 | 834 |
| SBD | first_tree | bounds | 48 | 48 | 0 | 0 | - | 0 | 345 |
| SBD | first_tree | local | 48 | 0 | 48 | 0 | - | 0 | 4746 |
| SBD | first_tree | tree | 48 | 48 | 0 | 0 | - | 0 | 634 |
| SBD | reselect | bounds | 14 | 14 | 0 | 0 | - | 0 | 47 |
| SBD | reselect | local | 14 | 7 | 7 | 0 | - | 0 | 131 |
| SBD | reselect | tree | 14 | 14 | 0 | 0 | - | 0 | 11 |

### 4. The noise floor: XD's repeat against phase M's XD (same code, same cases)

Cases with different trees: 0 of 48.

The repeats (rep_plan.txt's picks; kept meters per run):

| case | arm | arm: ablation run, repeats | XD: XDrep, phase M, repeats |
| --- | --- | --- | --- |
| main_edp_dev_A2p_0_n74_s81 | SBD | 31; 31, 31, 31 | 74, 74; 74, 74, 74 |
| main_edp_dev_A2p_1_n74_s81 | SBD | 31; 31, 31, 31 | 74, 74; 74, 74, 74 |
| main_edp_dev_M2p_0_n74_s81 | SBD | 30; 30, 30, 30 | 74, 74; 74, 74, 74 |
| main_edp_dev_M2p_0_n74_s83 | SBD | 31; 31, 31, 31 | 73, 73; 73, 73, 73 |
| main_edp_dev_M2p_1_n74_s81 | SBD | 31; 31, 31, 31 | 46, 46; 46, 46, 46 |
| main_edp_dev_M2p_1_n74_s83 | SBD | 31; 31, 31, 31 | 72, 72; 72, 72, 72 |
| main_edp_dev_A2p_1_n74_s83 | XD1 | 65; 65, 65, 65 | 74, 74; 74, 74, 74 |
| main_edp_dev_M2p_1_n74_s81 | XD1 | 69; 69, 69, 69 | 46, 46; 46, 46, 46 |
| main_edp_dev_M2p_1_n74_s83 | XDE | 71; 71, 71, 71 | 72, 72; 72, 72, 72 |
| main_edp_dev_M2p_1_n74_s81 | XDG | 65; 65, 65, 65 | 46, 46; 46, 46, 46 |
| main_edp_dev_M2p_1_n74_s83 | XDG | 53; 53, 53, 53 | 72, 72; 72, 72, 72 |
| main_edp_dev_A2p_1_n74_s81 | XDN | 71; 71, 71, 71 | 74, 74; 74, 74, 74 |
| main_edp_dev_M2p_1_n74_s81 | XDP | 71; 71, 71, 71 | 46, 46; 46, 46, 46 |
| main_edp_dev_M2p_1_n74_s83 | XDP | 63; 63, 63, 63 | 72, 72; 72, 72, 72 |

### 5. What each part does (traces; true / false lines)

| arm | pool size (mean) | true lines in pool | cabinet lines in pool | first tree MIQP proved | first-tree step minutes mean / max | first tree MAST acc. % | lines added in generation true / false | cabinet lines added | selection removed true / false | swaps: true in / false out / other | end steps changed (true / false removed, added) | polish moves | prune removed true / false |
| --- | ---: | --- | --- | --- | --- | ---: | --- | ---: | --- | --- | --- | ---: | --- |
| XDrep | 57 | 975 / 1080 | 0 / 60 | 48 / 48 | 2.0 / 2.8 | 57.9 | 72 / 27 | 40 | 1 / 56 | 15 / 16 / 0 | 0 / 15 removed, 12 / 2 added | 9 | 2 / 0 |
| XDG | 57 | 975 / 1080 | 0 / 60 | 48 / 48 | 2.0 / 3.0 | 57.9 | 70 / 25 | 37 | 1 / 52 | 18 / 21 / 0 | 0 / 12 removed, 9 / 2 added | 6 | 2 / 0 |
| XD1 | 240 | 1016 / 1080 | 3 / 60 | 5 / 48 | 16.2 / 16.7 | 81.4 | 25 / 30 | 22 | 0 / 65 | 26 / 37 / 0 | 0 / 18 removed, 17 / 1 added | 13 | 1 / 2 |
| XDN | 57 | 975 / 1080 | 0 / 60 | 48 / 48 | 2.0 / 3.0 | 57.9 | 71 / 27 | 40 | 0 / 0 | 17 / 58 / 1 | 1 / 51 removed, 12 / 3 added | 39 | 3 / 19 |
| XDW | 57 | 975 / 1080 | 0 / 60 | 48 / 48 | 2.0 / 2.9 | 57.9 | 76 / 27 | 42 | 1 / 60 | 0 / 0 / 0 | 0 / 25 removed, 22 / 2 added | 15 | 2 / 0 |
| XDE | 57 | 975 / 1080 | 0 / 60 | 48 / 48 | 2.0 / 2.9 | 57.9 | 72 / 27 | 40 | 1 / 56 | 15 / 16 / 0 | 0 / 0 removed, 0 / 0 added | 0 | 0 / 0 |
| XDP | 57 | 975 / 1080 | 0 / 60 | 48 / 48 | 2.0 / 3.0 | 57.9 | 73 / 37 | 40 | 1 / 58 | 13 / 15 / 0 | 0 / 18 removed, 15 / 2 added | 10 | 0 / 0 |
| SBD | 57 | 975 / 1080 | 0 / 60 | 48 / 48 | 2.0 / 2.9 | 57.9 | 15 / 1 | 0 | 0 / 18 | 1 / 1 / 0 | 1 / 29 removed, 24 / 5 added | 32 | 5 / 8 |

*The wide-node price in XD's runs (XDrep; H units):* generation's wide nodes whose best union gained more than 0 but not more than the price (kept out by the price), and prune's removals that only the price caused (the removal raised H, by less than the price).

- wide-node unions kept out by the price: 17 (by the node's children: {10: 2, 11: 2, 12: 5, 16: 6, 17: 2})
- prune's price-only removals: 2 true lines, 0 false lines
- root swaps the price refused: 0

### 6. The wide-node price at fewer days: XDP against phase M's XD

| point | cases | MAST acc. XD / XDP % | XDP better / worse / equal | p (worse) | cabinet lines XD / XDP | false lines XD / XDP | certified XD / XDP |
| --- | ---: | --- | --- | ---: | --- | --- | --- |
| 6 + 0 | 48 | 98.3 / 96.4 | 3 / 6 / 39 | 0.254 | 49 / 48 | 15 / 21 | 14 / 14 |
| 5 + 0 | 48 | 95.7 / 93.7 | 9 / 8 / 31 | 0.685 | 39 / 39 | 32 / 40 | 11 / 12 |

### 7. Every case where an arm differs from XDrep by 3+ meters or a cabinet line, or keeps more meters


*XDG (greedy at wide nodes (generation, swaps))* (lines as meters + T true / F false, * a cabinet line):
- main_edp_dev_M2p_1_n74_s81: kept 65 vs 46 (+19), cabinet lines +0; only in XDG: 35F, 18F; only in XDrep: 51F; search-stopped XDG False, XDrep True
- main_edp_dev_M2p_1_n74_s83: kept 53 vs 72 (-19), cabinet lines -2; only in XDG: 28F; only in XDrep: 31T*, 22T*; search-stopped XDG True, XDrep True

*XD1 (vote pool off)* (lines as meters + T true / F false, * a cabinet line):
- main_edp_dev_A2p_1_n74_s83: kept 65 vs 74 (-9), cabinet lines +0; only in XD1: 14F; only in XDrep: -; search-stopped XD1 True, XDrep False
- main_edp_dev_M2p_1_n74_s81: kept 69 vs 46 (+23), cabinet lines +1; only in XD1: 29F, 22T*, 2F; only in XDrep: 51F; search-stopped XD1 True, XDrep True

*XDN (no selection)* (lines as meters + T true / F false, * a cabinet line):
- main_edp_dev_A2p_1_n74_s81: kept 71 vs 74 (-3), cabinet lines -1; only in XDN: 28F; only in XDrep: 31T*; search-stopped XDN True, XDrep True

*XDW (no pass swaps)* (lines as meters + T true / F false, * a cabinet line):
- main_edp_dev_M2p_0_n74_s81: kept 71 vs 74 (-3), cabinet lines -1; only in XDW: 19F; only in XDrep: 22T*; search-stopped XDW False, XDrep False

*XDE (no end steps)* (lines as meters + T true / F false, * a cabinet line):
- main_edp_dev_A2p_0_n74_s83: kept 73 vs 74 (-1), cabinet lines -2; only in XDE: 32F, 21F; only in XDrep: 31T*, 22T*; search-stopped XDE False, XDrep False
- main_edp_dev_A2p_1_n74_s83: kept 73 vs 74 (-1), cabinet lines -2; only in XDE: 30F, 23F, 2F; only in XDrep: 31T*, 22T*; search-stopped XDE False, XDrep False
- main_edp_dev_A2s2_1_n68_s83: kept 67 vs 68 (-1), cabinet lines -1; only in XDE: 49F, 4F; only in XDrep: 48T*, 5T; search-stopped XDE False, XDrep False
- main_edp_dev_M2p_1_n74_s81: kept 48 vs 46 (+2), cabinet lines +0; only in XDE: 3T; only in XDrep: -; search-stopped XDE True, XDrep True
- main_edp_dev_M2p_1_n74_s83: kept 71 vs 72 (-1), cabinet lines -2; only in XDE: 34F, 19F, 4F; only in XDrep: 31T*, 22T*, 5T; search-stopped XDE True, XDrep True
- main_edp_dev_M2s_1_n68_s82: kept 66 vs 67 (-1), cabinet lines -1; only in XDE: 35F, 4F, 2F; only in XDrep: 36T*, 3T, 3T; search-stopped XDE False, XDrep False
- main_edp_dev_N0_0_n55_s83: kept 55 vs 53 (+2), cabinet lines +0; only in XDE: 3T; only in XDrep: -; search-stopped XDE False, XDrep False

*XDP (no wide-node price)* (lines as meters + T true / F false, * a cabinet line):
- main_edp_dev_A1_0_n52_s82: kept 39 vs 52 (-13), cabinet lines +0; only in XDP: 17F; only in XDrep: -; search-stopped XDP False, XDrep False
- main_edp_dev_M0_0_n55_s82: kept 39 vs 55 (-16), cabinet lines +0; only in XDP: 21F; only in XDrep: -; search-stopped XDP False, XDrep False
- main_edp_dev_M0_0_n55_s83: kept 26 vs 53 (-27), cabinet lines +0; only in XDP: 32F; only in XDrep: -; search-stopped XDP False, XDrep False
- main_edp_dev_M0_1_n55_s81: kept 41 vs 55 (-14), cabinet lines +0; only in XDP: 19F; only in XDrep: -; search-stopped XDP False, XDrep False
- main_edp_dev_M1_0_n52_s82: kept 42 vs 52 (-10), cabinet lines +0; only in XDP: 14F; only in XDrep: -; search-stopped XDP False, XDrep False
- main_edp_dev_M1_1_n52_s82: kept 45 vs 52 (-7), cabinet lines +0; only in XDP: 11F; only in XDrep: -; search-stopped XDP False, XDrep False
- main_edp_dev_M2p_1_n74_s81: kept 71 vs 46 (+25), cabinet lines +2; only in XDP: 31T*, 22T*, 3T; only in XDrep: 51F; search-stopped XDP True, XDrep True
- main_edp_dev_M2p_1_n74_s83: kept 63 vs 72 (-9), cabinet lines +0; only in XDP: 14F; only in XDrep: -; search-stopped XDP True, XDrep True
- main_edp_dev_N0_0_n55_s83: kept 28 vs 53 (-25), cabinet lines +0; only in XDP: 32F, 3T; only in XDrep: -; search-stopped XDP False, XDrep False

*SBD (no node MIQP at all)* (lines as meters + T true / F false, * a cabinet line):
- main_edp_dev_A1_0_n52_s81: kept 40 vs 51 (-11), cabinet lines -1; only in SBD: 48F; only in XDrep: 37T*; search-stopped SBD False, XDrep False
- main_edp_dev_A1_0_n52_s82: kept 42 vs 52 (-10), cabinet lines -1; only in SBD: 47F; only in XDrep: 37T*; search-stopped SBD False, XDrep False
- main_edp_dev_A1_0_n52_s83: kept 19 vs 52 (-33), cabinet lines -1; only in SBD: -; only in XDrep: 37T*; search-stopped SBD False, XDrep False
- main_edp_dev_A1_1_n52_s81: kept 42 vs 52 (-10), cabinet lines -1; only in SBD: 47F; only in XDrep: 37T*; search-stopped SBD False, XDrep False
- main_edp_dev_A1_1_n52_s82: kept 42 vs 52 (-10), cabinet lines -1; only in SBD: 47F; only in XDrep: 37T*; search-stopped SBD False, XDrep False
- main_edp_dev_A1_1_n52_s83: kept 19 vs 52 (-33), cabinet lines -1; only in SBD: -; only in XDrep: 37T*; search-stopped SBD False, XDrep False
- main_edp_dev_A2p_0_n74_s81: kept 31 vs 74 (-43), cabinet lines -2; only in SBD: -; only in XDrep: 31T*, 22T*; search-stopped SBD False, XDrep False
- main_edp_dev_A2p_0_n74_s82: kept 31 vs 74 (-43), cabinet lines -2; only in SBD: -; only in XDrep: 31T*, 22T*; search-stopped SBD False, XDrep False
- main_edp_dev_A2p_0_n74_s83: kept 31 vs 74 (-43), cabinet lines -2; only in SBD: -; only in XDrep: 31T*, 22T*; search-stopped SBD False, XDrep False
- main_edp_dev_A2p_1_n74_s81: kept 31 vs 74 (-43), cabinet lines -2; only in SBD: -; only in XDrep: 31T*, 22T*; search-stopped SBD False, XDrep True
- main_edp_dev_A2p_1_n74_s82: kept 45 vs 74 (-29), cabinet lines -2; only in SBD: 19F; only in XDrep: 31T*, 22T*; search-stopped SBD False, XDrep False
- main_edp_dev_A2p_1_n74_s83: kept 31 vs 74 (-43), cabinet lines -2; only in SBD: -; only in XDrep: 31T*, 22T*; search-stopped SBD False, XDrep False
- main_edp_dev_A2s2_0_n68_s81: kept 25 vs 68 (-43), cabinet lines -2; only in SBD: 5F; only in XDrep: 48T*, 36T*, 4T; search-stopped SBD False, XDrep False
- main_edp_dev_A2s2_0_n68_s82: kept 25 vs 68 (-43), cabinet lines -2; only in SBD: -; only in XDrep: 48T*, 36T*; search-stopped SBD False, XDrep False
- main_edp_dev_A2s2_0_n68_s83: kept 33 vs 68 (-35), cabinet lines -2; only in SBD: 13F; only in XDrep: 48T*, 36T*; search-stopped SBD False, XDrep False
- main_edp_dev_A2s2_1_n68_s81: kept 25 vs 68 (-43), cabinet lines -2; only in SBD: -; only in XDrep: 48T*, 36T*; search-stopped SBD False, XDrep False
- main_edp_dev_A2s2_1_n68_s82: kept 28 vs 68 (-40), cabinet lines -2; only in SBD: 8F; only in XDrep: 48T*, 36T*; search-stopped SBD False, XDrep False
- main_edp_dev_A2s2_1_n68_s83: kept 25 vs 68 (-43), cabinet lines -2; only in SBD: -; only in XDrep: 48T*, 36T*; search-stopped SBD False, XDrep False
- main_edp_dev_M1_0_n52_s81: kept 19 vs 51 (-32), cabinet lines -1; only in SBD: -; only in XDrep: 37T*; search-stopped SBD False, XDrep False
- main_edp_dev_M1_0_n52_s82: kept 42 vs 52 (-10), cabinet lines -1; only in SBD: 47F; only in XDrep: 37T*; search-stopped SBD False, XDrep False
- main_edp_dev_M1_0_n52_s83: kept 19 vs 52 (-33), cabinet lines -1; only in SBD: -; only in XDrep: 37T*; search-stopped SBD False, XDrep False
- main_edp_dev_M1_1_n52_s81: kept 43 vs 52 (-9), cabinet lines -1; only in SBD: 44F; only in XDrep: 37T*, 3T; search-stopped SBD False, XDrep False
- main_edp_dev_M1_1_n52_s82: kept 19 vs 52 (-33), cabinet lines -1; only in SBD: -; only in XDrep: 37T*; search-stopped SBD False, XDrep False
- main_edp_dev_M1_1_n52_s83: kept 19 vs 52 (-33), cabinet lines -1; only in SBD: -; only in XDrep: 37T*; search-stopped SBD False, XDrep False
- main_edp_dev_M2p_0_n74_s81: kept 30 vs 74 (-44), cabinet lines -2; only in SBD: -; only in XDrep: 31T*, 22T*, 4T; search-stopped SBD False, XDrep False
- main_edp_dev_M2p_0_n74_s82: kept 31 vs 74 (-43), cabinet lines -2; only in SBD: -; only in XDrep: 31T*, 22T*; search-stopped SBD False, XDrep False
- main_edp_dev_M2p_0_n74_s83: kept 31 vs 73 (-42), cabinet lines +0; only in SBD: -; only in XDrep: 32F, 21F; search-stopped SBD False, XDrep True
- main_edp_dev_M2p_1_n74_s81: kept 31 vs 46 (-15), cabinet lines +0; only in SBD: -; only in XDrep: 51F; search-stopped SBD False, XDrep True
- main_edp_dev_M2p_1_n74_s82: kept 31 vs 74 (-43), cabinet lines -2; only in SBD: -; only in XDrep: 31T*, 22T*, 3T; search-stopped SBD False, XDrep False
- main_edp_dev_M2p_1_n74_s83: kept 31 vs 72 (-41), cabinet lines -2; only in SBD: -; only in XDrep: 31T*, 22T*; search-stopped SBD False, XDrep True
- main_edp_dev_M2s_0_n68_s81: kept 25 vs 66 (-41), cabinet lines -2; only in SBD: 5F; only in XDrep: 48T*, 36T*, 4T; search-stopped SBD False, XDrep False
- main_edp_dev_M2s_0_n68_s82: kept 25 vs 68 (-43), cabinet lines -2; only in SBD: -; only in XDrep: 48T*, 36T*, 3T; search-stopped SBD False, XDrep False
- main_edp_dev_M2s_0_n68_s83: kept 25 vs 68 (-43), cabinet lines -2; only in SBD: -; only in XDrep: 48T*, 36T*; search-stopped SBD False, XDrep False
- main_edp_dev_M2s_1_n68_s81: kept 25 vs 67 (-42), cabinet lines -2; only in SBD: -; only in XDrep: 48T*, 36T*, 2F; search-stopped SBD False, XDrep False
- main_edp_dev_M2s_1_n68_s82: kept 25 vs 67 (-42), cabinet lines -2; only in SBD: -; only in XDrep: 48T*, 36T*; search-stopped SBD False, XDrep False
- main_edp_dev_M2s_1_n68_s83: kept 25 vs 68 (-43), cabinet lines -2; only in SBD: -; only in XDrep: 48T*, 36T*; search-stopped SBD False, XDrep False
