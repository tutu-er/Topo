# Phase I, seed 81: X240S against X240, case by case

Made by `diagnostics/version_compare.py` (2026-12-09). Old (X240): 5+0 `phaseH` stage 3 `d_5d_s81`, 6+0 `g1_6d_s81`, 8+0 `d_8d_s81`, start and 5+1 `g1_x5_s81` (phase G2). New (X240S): this folder. MAST kept = meters in the agreement with the truth.

## 5+0: 16 cases in both

| case | MAST kept old -> new | right paths | behind cabinets | F1 | extra lines | certified | wrong | new version's split step |
|---|---|---|---|---|---|---|---|---|
| A1_0_n52_s81 | 49 -> 49 | 46 -> 46 | 31 -> 31 | 0.941 -> 0.941 | 0 -> 0 | 0 -> 0 | 0 -> 0 | 37 (18 kids, status 9, pair 37+7 dH +5.3) |
| A1_1_n52_s81 | 50 -> 50 | 49 -> 49 | 37 -> 37 | 0.971 -> 0.971 | 0 -> 0 | 0 -> 0 | 0 -> 0 | 37 (18 kids, status 2, pair 2+37 dH +3.2) |
| A2p_0_n74_s81 | 73 -> 74 (tree differs) | 48 -> 74 | 31 -> 53 | 0.945 -> 1.000 | 1 -> 0 | 0 -> 0 | 0 -> 0 | 31 (14 kids, status 2, pair 9+30 dH +3.6); 23 (14 kids, status 2, pair 22+4 dH -4.8) KEPT |
| A2p_1_n74_s81 | 66 -> 66 | 18 -> 18 | 0 -> 0 | 0.909 -> 0.909 | 2 -> 2 | 0 -> 0 | 0 -> 0 | 30 (16 kids, status 2, pair 2+30 dH +4.6); 17 (14 kids, status 2, pair 2+17 dH +4.6) |
| A2s2_0_n68_s81 | 66 -> 66 | 61 -> 61 | 41 -> 41 | 0.939 -> 0.939 | 1 -> 1 | 1 -> 1 | 0 -> 0 | 48 (11 kids, status 2, pair 48+10 dH +6.3) |
| A2s2_1_n68_s81 | 68 -> 68 | 68 -> 68 | 48 -> 48 | 1.000 -> 1.000 | 0 -> 0 | 1 -> 1 | 0 -> 0 | 48 (11 kids, status 2, pair 48+10 dH +6.9) |
| M1_0_n52_s81 | 43 -> 43 | 12 -> 12 | 0 -> 0 | 0.882 -> 0.882 | 1 -> 1 | 0 -> 0 | 0 -> 0 | 37 (18 kids, status 9, pair 37+9 dH +6.0) |
| M1_1_n52_s81 | 50 -> 50 | 49 -> 49 | 37 -> 37 | 0.971 -> 0.971 | 0 -> 0 | 0 -> 0 | 0 -> 0 | 37 (18 kids, status 2, pair 2+37 dH +2.5) |
| M2p_0_n74_s81 | 73 -> 73 | 48 -> 48 | 31 -> 31 | 0.945 -> 0.945 | 1 -> 1 | 0 -> 0 | 0 -> 0 | 31 (14 kids, status 2, pair 9+30 dH +2.6); 23 (14 kids, status 2, pair 22+4 dH +2.0) |
| M2p_1_n74_s81 | 48 -> 69 (tree differs) | 21 -> 21 | 0 -> 0 | 0.926 -> 0.873 | 1 -> 3 | 0 -> 0 | 0 -> 0 | 51 (23 kids, status 9, pair 24+27 dH -13.3) KEPT |
| M2s_0_n68_s81 | 64 -> 64 | 32 -> 32 | 12 -> 12 | 0.917 -> 0.917 | 1 -> 1 | 0 -> 0 | 0 -> 0 | 48 (12 kids, status 2, pair 48+10 dH +4.8) |
| M2s_1_n68_s81 | 65 -> 65 | 61 -> 61 | 41 -> 41 | 0.958 -> 0.958 | 0 -> 0 | 0 -> 0 | 0 -> 0 | 48 (13 kids, status 2, pair 48+10 dH +6.9) |

5+0 totals: MAST 931 -> 953 of 996 (93.5% -> 95.7%); right paths 724 -> 750; behind cabinets 309 -> 331 of 552; extra lines 8 -> 9; certified 2 -> 2 of 20; wrong 0 -> 0; cases better 2, equal 14, worse 0; split kept on 2

## 6+0: 16 cases in both

| case | MAST kept old -> new | right paths | behind cabinets | F1 | extra lines | certified | wrong | new version's split step |
|---|---|---|---|---|---|---|---|---|
| A1_0_n52_s81 | 51 -> 51 | 49 -> 49 | 34 -> 34 | 0.971 -> 0.971 | 0 -> 0 | 1 -> 1 | 0 -> 0 | 37 (16 kids, status 2, pair 37+7 dH +5.5) |
| A1_1_n52_s81 | 52 -> 52 | 52 -> 52 | 37 -> 37 | 1.000 -> 1.000 | 0 -> 0 | 0 -> 0 | 0 -> 0 | 37 (16 kids, status 2, pair 37+7 dH +5.5) |
| A2p_0_n74_s81 | 74 -> 74 | 74 -> 74 | 53 -> 53 | 1.000 -> 1.000 | 0 -> 0 | 0 -> 0 | 0 -> 0 | 31 (14 kids, status 2, pair 31+8 dH +5.6); 22 (13 kids, status 2, pair 22+8 dH +5.6) |
| A2p_1_n74_s81 | 74 -> 74 | 74 -> 74 | 53 -> 53 | 1.000 -> 1.000 | 0 -> 0 | 0 -> 0 | 0 -> 0 | 31 (14 kids, status 2, pair 31+8 dH +6.5); 22 (13 kids, status 2, pair 5+17 dH +5.6) |
| A2s2_0_n68_s81 | 68 -> 68 | 68 -> 68 | 48 -> 48 | 1.000 -> 1.000 | 0 -> 0 | 1 -> 1 | 0 -> 0 | 48 (11 kids, status 2, pair 48+9 dH +6.0) |
| A2s2_1_n68_s81 | 68 -> 68 | 68 -> 68 | 48 -> 48 | 1.000 -> 1.000 | 0 -> 0 | 1 -> 1 | 0 -> 0 | 48 (11 kids, status 2, pair 48+10 dH +7.0) |
| M1_0_n52_s81 | 48 -> 48 | 12 -> 12 | 0 -> 0 | 0.914 -> 0.914 | 1 -> 1 | 0 -> 0 | 0 -> 0 | 40 (16 kids, status 2, pair 40+9 dH +6.2) |
| M1_1_n52_s81 | 50 -> 50 | 49 -> 49 | 37 -> 37 | 0.971 -> 0.971 | 0 -> 0 | 0 -> 0 | 0 -> 0 | 37 (18 kids, status 2, pair 2+37 dH +2.5) |
| M2p_0_n74_s81 | 73 -> 74 (tree differs) | 48 -> 74 | 31 -> 53 | 0.945 -> 1.000 | 1 -> 0 | 0 -> 0 | 0 -> 0 | 31 (14 kids, status 2, pair 31+7 dH +4.8); 23 (14 kids, status 2, pair 22+4 dH -0.1) KEPT |
| M2p_1_n74_s81 | 67 -> 67 | 21 -> 21 | 0 -> 0 | 0.909 -> 0.909 | 2 -> 2 | 0 -> 0 | 0 -> 0 | 35 (18 kids, status 2, pair 30+22 dH +2.7); 18 (12 kids, status 2, pair 18+8 dH +5.8) |
| M2s_0_n68_s81 | 65 -> 65 | 61 -> 61 | 41 -> 41 | 0.958 -> 0.958 | 0 -> 0 | 0 -> 0 | 0 -> 0 | 48 (11 kids, status 2, pair 48+10 dH +4.5) |
| M2s_1_n68_s81 | 65 -> 65 | 61 -> 61 | 41 -> 41 | 0.958 -> 0.958 | 0 -> 0 | 0 -> 0 | 0 -> 0 | 48 (13 kids, status 2, pair 48+10 dH +7.0) |

6+0 totals: MAST 972 -> 973 of 996 (97.6% -> 97.7%); right paths 851 -> 877; behind cabinets 423 -> 445 of 552; extra lines 4 -> 3; certified 3 -> 3 of 20; wrong 0 -> 0; cases better 1, equal 15, worse 0; split kept on 1

## 8+0: 16 cases in both

| case | MAST kept old -> new | right paths | behind cabinets | F1 | extra lines | certified | wrong | new version's split step |
|---|---|---|---|---|---|---|---|---|
| A1_0_n52_s81 | 51 -> 51 | 49 -> 49 | 34 -> 34 | 0.971 -> 0.971 | 0 -> 0 | 1 -> 1 | 0 -> 0 | 37 (16 kids, status 2, pair 37+7 dH +5.8) |
| A1_1_n52_s81 | 52 -> 52 | 52 -> 52 | 37 -> 37 | 1.000 -> 1.000 | 0 -> 0 | 0 -> 0 | 0 -> 0 | 37 (16 kids, status 2, pair 37+7 dH +6.0) |
| A2p_0_n74_s81 | 74 -> 74 | 74 -> 74 | 53 -> 53 | 1.000 -> 1.000 | 0 -> 0 | 0 -> 0 | 0 -> 0 | 31 (14 kids, status 2, pair 31+9 dH +6.3); 22 (13 kids, status 2, pair 22+9 dH +6.3) |
| A2p_1_n74_s81 | 74 -> 74 | 74 -> 74 | 53 -> 53 | 1.000 -> 1.000 | 0 -> 0 | 0 -> 0 | 0 -> 0 | 31 (14 kids, status 2, pair 31+8 dH +6.9); 22 (13 kids, status 2, pair 22+8 dH +6.9) |
| A2s2_0_n68_s81 | 68 -> 68 | 68 -> 68 | 48 -> 48 | 1.000 -> 1.000 | 0 -> 0 | 2 -> 2 | 0 -> 0 | 48 (11 kids, status 2, pair 48+10 dH +6.7) |
| A2s2_1_n68_s81 | 68 -> 68 | 68 -> 68 | 48 -> 48 | 1.000 -> 1.000 | 0 -> 0 | 2 -> 2 | 0 -> 0 | 48 (11 kids, status 2, pair 48+9 dH +6.8) |
| M1_0_n52_s81 | 51 -> 51 | 49 -> 49 | 34 -> 34 | 0.971 -> 0.971 | 0 -> 0 | 0 -> 0 | 0 -> 0 | 37 (16 kids, status 2, pair 9+36 dH +4.5) |
| M1_1_n52_s81 | 52 -> 52 | 52 -> 52 | 37 -> 37 | 1.000 -> 1.000 | 0 -> 0 | 0 -> 0 | 0 -> 0 | 37 (16 kids, status 2, pair 37+7 dH +5.9) |
| M2p_0_n74_s81 | 74 -> 74 | 74 -> 74 | 53 -> 53 | 1.000 -> 1.000 | 0 -> 0 | 0 -> 0 | 0 -> 0 | 31 (14 kids, status 2, pair 31+9 dH +6.2); 22 (13 kids, status 2, pair 22+9 dH +6.2) |
| M2p_1_n74_s81 | 46 -> 69 (tree differs) | 21 -> 67 | 0 -> 46 | 0.906 -> 0.963 | 1 -> 0 | 0 -> 0 | 0 -> 0 | 51 (25 kids, status 9, pair 31+22 dH -28.9) KEPT |
| M2s_0_n68_s81 | 66 -> 66 | 65 -> 65 | 45 -> 45 | 0.980 -> 0.980 | 0 -> 0 | 1 -> 1 | 0 -> 0 | 48 (11 kids, status 2, pair 48+10 dH +5.0) |
| M2s_1_n68_s81 | 66 -> 66 | 65 -> 65 | 45 -> 45 | 0.980 -> 0.980 | 0 -> 0 | 2 -> 2 | 0 -> 0 | 48 (13 kids, status 2, pair 48+9 dH +6.7) |

8+0 totals: MAST 962 -> 985 of 996 (96.6% -> 98.9%); right paths 931 -> 977; behind cabinets 487 -> 533 of 552; extra lines 1 -> 0; certified 8 -> 8 of 20; wrong 0 -> 0; cases better 1, equal 15, worse 0; split kept on 1

## start: 16 cases in both

| case | MAST kept old -> new | right paths | behind cabinets | F1 | extra lines | certified | wrong | new version's split step |
|---|---|---|---|---|---|---|---|---|
| A1_0_n52_s81 | 49 -> 49 | 46 -> 46 | 31 -> 31 | 0.941 -> 0.941 | 0 -> 0 | 0 -> 0 | 0 -> 0 | 37 (18 kids, status 9, pair 37+7 dH +5.3) |
| A1_1_n52_s81 | 50 -> 50 | 49 -> 49 | 37 -> 37 | 0.971 -> 0.971 | 0 -> 0 | 0 -> 0 | 0 -> 0 | 37 (18 kids, status 2, pair 2+37 dH +3.2) |
| A2p_0_n74_s81 | 73 -> 74 (tree differs) | 48 -> 74 | 31 -> 53 | 0.945 -> 1.000 | 1 -> 0 | 0 -> 0 | 0 -> 0 | 31 (14 kids, status 2, pair 9+30 dH +3.6); 23 (14 kids, status 2, pair 22+4 dH -4.8) KEPT |
| A2p_1_n74_s81 | 66 -> 66 | 18 -> 18 | 0 -> 0 | 0.909 -> 0.909 | 2 -> 2 | 0 -> 0 | 0 -> 0 | 30 (16 kids, status 2, pair 2+30 dH +4.6); 17 (14 kids, status 2, pair 2+17 dH +4.6) |
| A2s2_0_n68_s81 | 66 -> 66 | 61 -> 61 | 41 -> 41 | 0.939 -> 0.939 | 1 -> 1 | 1 -> 1 | 0 -> 0 | 48 (11 kids, status 2, pair 48+10 dH +6.3) |
| A2s2_1_n68_s81 | 68 -> 68 | 68 -> 68 | 48 -> 48 | 1.000 -> 1.000 | 0 -> 0 | 1 -> 1 | 0 -> 0 | 48 (11 kids, status 2, pair 48+10 dH +6.9) |
| M1_0_n52_s81 | 43 -> 43 | 12 -> 12 | 0 -> 0 | 0.882 -> 0.882 | 1 -> 1 | 0 -> 0 | 0 -> 0 | 37 (18 kids, status 9, pair 37+9 dH +6.0) |
| M1_1_n52_s81 | 50 -> 50 | 49 -> 49 | 37 -> 37 | 0.971 -> 0.971 | 0 -> 0 | 0 -> 0 | 0 -> 0 | 37 (18 kids, status 2, pair 2+37 dH +2.5) |
| M2p_0_n74_s81 | 73 -> 73 | 48 -> 48 | 31 -> 31 | 0.945 -> 0.945 | 1 -> 1 | 0 -> 0 | 0 -> 0 | 31 (14 kids, status 2, pair 9+30 dH +2.6); 23 (14 kids, status 2, pair 22+4 dH +2.0) |
| M2p_1_n74_s81 | 48 -> 69 (tree differs) | 21 -> 21 | 0 -> 0 | 0.926 -> 0.873 | 1 -> 3 | 0 -> 0 | 0 -> 0 | 51 (23 kids, status 9, pair 24+27 dH -13.3) KEPT |
| M2s_0_n68_s81 | 64 -> 64 | 32 -> 32 | 12 -> 12 | 0.917 -> 0.917 | 1 -> 1 | 0 -> 0 | 0 -> 0 | 48 (12 kids, status 2, pair 48+10 dH +4.8) |
| M2s_1_n68_s81 | 65 -> 65 | 61 -> 61 | 41 -> 41 | 0.958 -> 0.958 | 0 -> 0 | 0 -> 0 | 0 -> 0 | 48 (13 kids, status 2, pair 48+10 dH +6.9) |

start totals: MAST 931 -> 953 of 996 (93.5% -> 95.7%); right paths 724 -> 750; behind cabinets 309 -> 331 of 552; extra lines 8 -> 9; certified 2 -> 2 of 20; wrong 0 -> 0; cases better 2, equal 14, worse 0; split kept on 2

## 5+1: 16 cases in both

| case | MAST kept old -> new | right paths | behind cabinets | F1 | extra lines | certified | wrong | new version's split step |
|---|---|---|---|---|---|---|---|---|
| A1_0_n52_s81 | 51 -> 51 | 49 -> 49 | 34 -> 34 | 0.971 -> 0.971 | 0 -> 0 | 1 -> 1 | 0 -> 0 | 37 (16 kids, status 2, pair 37+7 dH +5.5) |
| A1_1_n52_s81 | 52 -> 52 | 52 -> 52 | 37 -> 37 | 1.000 -> 1.000 | 0 -> 0 | 1 -> 1 | 0 -> 0 | 38 (18 kids, status 2, pair 3+37 dH -5.5) KEPT |
| A2p_0_n74_s81 | 74 -> 74 | 74 -> 74 | 53 -> 53 | 1.000 -> 1.000 | 0 -> 0 | 1 -> 1 | 0 -> 0 | 31 (14 kids, status 2, pair 31+8 dH +5.6); 22 (13 kids, status 2, pair 22+8 dH +5.6) |
| A2p_1_n74_s81 | 74 -> 74 | 74 -> 74 | 53 -> 53 | 1.000 -> 1.000 | 0 -> 0 | 0 -> 0 | 0 -> 0 | 31 (14 kids, status 2, pair 31+8 dH +6.5); 22 (13 kids, status 2, pair 22+35 dH +6.5) |
| A2s2_0_n68_s81 | 68 -> 68 | 68 -> 68 | 48 -> 48 | 1.000 -> 1.000 | 0 -> 0 | 1 -> 1 | 0 -> 0 | 48 (11 kids, status 2, pair 48+9 dH +5.2) |
| A2s2_1_n68_s81 | 68 -> 68 | 68 -> 68 | 48 -> 48 | 1.000 -> 1.000 | 0 -> 0 | 1 -> 1 | 0 -> 0 | 48 (11 kids, status 2, pair 48+10 dH +6.9) |
| M1_0_n52_s81 | 49 -> 49 | 12 -> 12 | 0 -> 0 | 0.944 -> 0.944 | 1 -> 1 | 0 -> 0 | 0 -> 0 | 40 (16 kids, status 2, pair 40+9 dH +6.1) |
| M1_1_n52_s81 | 51 -> 51 | 15 -> 15 | 0 -> 0 | 0.944 -> 0.944 | 1 -> 1 | 0 -> 0 | 0 -> 0 | 36 (16 kids, status 2, pair 7+36 dH +5.5) |
| M2p_0_n74_s81 | 74 -> 74 | 74 -> 74 | 53 -> 53 | 1.000 -> 1.000 | 0 -> 0 | 1 -> 1 | 0 -> 0 | 31 (14 kids, status 2, pair 31+8 dH +5.6); 22 (13 kids, status 2, pair 22+8 dH +5.6) |
| M2p_1_n74_s81 | 74 -> 73 (tree differs) | 74 -> 43 | 53 -> 22 | 1.000 -> 0.964 | 0 -> 1 | 0 -> 0 | 0 -> 0 | 30 (14 kids, status 2, pair 5+30 dH +6.0); 22 (14 kids, status 2, pair 22+5 dH +6.0) |
| M2s_0_n68_s81 | 67 -> 67 | 32 -> 32 | 12 -> 12 | 0.960 -> 0.960 | 1 -> 1 | 1 -> 1 | 0 -> 0 | 48 (11 kids, status 2, pair 48+10 dH +4.4) |
| M2s_1_n68_s81 | 68 -> 68 | 68 -> 68 | 48 -> 48 | 1.000 -> 1.000 | 0 -> 0 | 2 -> 2 | 0 -> 0 | 48 (11 kids, status 2, pair 48+10 dH +6.9) |

5+1 totals: MAST 990 -> 989 of 996 (99.4% -> 99.3%); right paths 880 -> 849; behind cabinets 439 -> 408 of 552; extra lines 3 -> 4; certified 9 -> 9 of 20; wrong 0 -> 0; cases better 0, equal 15, worse 1; split kept on 1

## Per layout: MAST kept, old -> new

| layout | 5+0 | 6+0 | 8+0 | start | 5+1 |
|---|---|---|---|---|---|
| A1 | 99 -> 99 of 104 | 103 -> 103 of 104 | 103 -> 103 of 104 | 99 -> 99 of 104 | 103 -> 103 of 104 |
| A2p | 139 -> 140 of 148 | 148 -> 148 of 148 | 148 -> 148 of 148 | 139 -> 140 of 148 | 148 -> 148 of 148 |
| A2s2 | 134 -> 134 of 136 | 136 -> 136 of 136 | 136 -> 136 of 136 | 134 -> 134 of 136 | 136 -> 136 of 136 |
| M0 | 106 -> 106 of 110 | 107 -> 107 of 110 | 110 -> 110 of 110 | 106 -> 106 of 110 | 110 -> 110 of 110 |
| M1 | 93 -> 93 of 104 | 98 -> 98 of 104 | 103 -> 103 of 104 | 93 -> 93 of 104 | 100 -> 100 of 104 |
| M2p | 121 -> 142 of 148 | 140 -> 141 of 148 | 120 -> 143 of 148 | 121 -> 142 of 148 | 148 -> 147 of 148 |
| M2s | 129 -> 129 of 136 | 130 -> 130 of 136 | 132 -> 132 of 136 | 129 -> 129 of 136 | 135 -> 135 of 136 |
| N0 | 110 -> 110 of 110 | 110 -> 110 of 110 | 110 -> 110 of 110 | 110 -> 110 of 110 | 110 -> 110 of 110 |

## The gate: trees where a split was kept and MAST fell: none

## x + 1 against (x + 1) + 0: 5+1 against 6+0, case by case on MAST

- old version, 16 cases: 5+1 better on 7, equal on 9, worse on 0; worse: none
- new version, 16 cases: 5+1 better on 6, equal on 10, worse on 0; worse: none
