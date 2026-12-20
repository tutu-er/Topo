# P1M readout: P1.2M, the M probing rows at the corrected resource model (battery 2, cap 2)

MAST accuracy first (meters the root-preserving MAST keeps / meters); right path (meters whose lines to the transformer are the true ones), behind cabinets (the same over the meters behind a cabinet line), F1 (the grouping F1 of the tree's lines on the meters, mean per case), extra lines (lines not in the truth), cabinet lines the tree has; then the certificates (cabinet lines certified and found, wrong: the row's restricted count; the full false-certificate check of DUAL's tree, D4) and the stopped topology solves (DUAL: node_h; the start: its solve log; gaps in H, m = 4.6). Trees: the 5 + 0 start (PROP's starts) and DUAL's 5 + 1 tree (leader_fixed --dual --arms D) of each day. NOORD: v1, equivalence verified at v2.

## 1. P1.2's M table (48 M cases, seeds 81-86)

| method | cases | MAST | right path | behind cabinets | F1 (mean) | extra lines | cabinet lines | certified cabinet lines (found) | wrong certificates (rows; full check) | topology solves stopped (largest gap, H) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | --- | --- | --- | --- |
| 5 + 0 start (PROP's) | 48 | 93.8% (2802/2988) | 64.4% | 42.8% | 0.925 | 48 | 31 of 60 | 3 (31) | 0; 0 | 24 (max 473.38) |
| NOORD 5 + 1 (v1, equivalence verified at v2) | 48 | 96.7% (2888/2988) | 76.2% | 59.7% | 0.960 | 27 | 40 of 60 | 11 (40) | 0; 0 | 11 (max 90.17) |
| PROP 5 + 1 (v2) | 48 | 99.6% (2976/2988) | 91.6% | 85.2% | 0.992 | 8 | 52 of 60 | 28 (52) | 0; 0 | 0 |
| OPT 5 + 1 (v2; W2 starts, loop W2) | 48 | 99.4% (2970/2988) | 91.7% | 85.6% | 0.991 | 8 | 52 of 60 | 26 (52) | 0; 0 | 11 (max 108.86) |

- PROP against the start: MAST better on 41, worse on 1 (the same meter groupings on 6); differences resting on a stopped topology solve: M2p_1 s81, M2p_1 s82, M2p_0 s83, M2p_1 s83, M2p_0 s84, M2p_1 s84, M2p_1 s85, M2p_1 s86, M2s_0 s81, M2s_0 s86
- PROP against NOORD: MAST better on 29, worse on 2 (the same meter groupings on 17); differences resting on a stopped topology solve: M2p_1 s81, M2p_0 s83, M2p_1 s83, M2p_0 s84, M2p_1 s84, M2p_1 s85, M2s_1 s86
- OPT against PROP: MAST better on 1, worse on 4 (the same meter groupings on 43); differences resting on a stopped topology solve: M2p_1 s85, M2p_1 s86
- NOORD against the start: MAST better on 29, worse on 2 (the same meter groupings on 12); differences resting on a stopped topology solve: M2p_1 s81, M2p_1 s82, M2p_0 s83, M2p_1 s83, M2p_0 s84, M2p_1 s84, M2p_1 s85, M2p_1 s86, M2s_0 s81, M2s_0 s86, M2s_1 s86
- wrong certificates: none
- wrong_cert_check on the new days' own trees (the items' *_wrong.log): none

## 2. Pooled A + M (A: P1.2R's rows, valid under battery 2, cap 2; M: section 1)

| set | method | cases | MAST | right path | behind cabinets | F1 (mean) | extra lines | cabinet lines | certified cabinet lines (found) | wrong certificates (rows; full check) | topology solves stopped (largest gap, H) |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | --- | --- | --- | --- |
| A | 5 + 0 start | 48 | 97.6% (2915/2988) | 83.4% | 71.6% | 0.973 | 22 | 44 of 60 | 16 (44) | 0; 0 | 2 (max 74.87) |
| M | 5 + 0 start | 48 | 93.8% (2802/2988) | 64.4% | 42.8% | 0.925 | 48 | 31 of 60 | 3 (31) | 0; 0 | 24 (max 473.38) |
| A + M | 5 + 0 start | 96 | 95.7% (5717/5976) | 73.9% | 57.2% | 0.949 | 70 | 75 of 120 | 19 (75) | 0; 0 | 26 (max 473.38) |
| A | NOORD 5 + 1 | 48 | 99.2% (2964/2988) | 91.7% | 85.6% | 0.989 | 9 | 52 of 60 | 27 (52) | 0; 0 | 1 (max 32.36) |
| M | NOORD 5 + 1 | 48 | 96.7% (2888/2988) | 76.2% | 59.7% | 0.960 | 27 | 40 of 60 | 11 (40) | 0; 0 | 11 (max 90.17) |
| A + M | NOORD 5 + 1 | 96 | 97.9% (5852/5976) | 84.0% | 72.6% | 0.975 | 36 | 92 of 120 | 38 (92) | 0; 0 | 12 (max 90.17) |
| A | PROP 5 + 1 | 48 | 99.4% (2971/2988) | 94.1% | 89.5% | 0.993 | 6 | 54 of 60 | 28 (54) | 0; 1 | 0 |
| M | PROP 5 + 1 | 48 | 99.6% (2976/2988) | 91.6% | 85.2% | 0.992 | 8 | 52 of 60 | 28 (52) | 0; 0 | 0 |
| A + M | PROP 5 + 1 | 96 | 99.5% (5947/5976) | 92.8% | 87.3% | 0.992 | 14 | 106 of 120 | 56 (106) | 0; 1 | 0 |
| M | OPT 5 + 1 (M only) | 48 | 99.4% (2970/2988) | 91.7% | 85.6% | 0.991 | 8 | 52 of 60 | 26 (52) | 0; 0 | 11 (max 108.86) |
- A: PROP against NOORD: MAST better on 5, worse on 2; on a stopped topology solve: A2p_1 s84
- A + M: PROP against NOORD: MAST better on 34, worse on 4; on a stopped topology solve: A2p_1 s84, M2p_1 s81, M2p_0 s83, M2p_1 s83, M2p_0 s84, M2p_1 s84, M2p_1 s85, M2s_1 s86

## 3. Spend (the days' own logs; of_check recomputes them in section 6)

| method | days | committed CNY | settled CNY | delivered kWh | orders (order hours) |
| --- | ---: | ---: | ---: | ---: | --- |
| PROP M (v2) | 48 | 26478.9 | 25943.2 | 11169.55 | 3683 (1069) |
| OPT M (v2) | 48 | 25900.9 | 25377.4 | 10963.84 | 3578 (1047) |
| NOORD M (v1, equivalence verified at v2) | 48 | 0.0 | 0.0 | 0.00 | 0 (0) |
| PROP A (P1.2R) | 48 | 28746.2 | 26476.1 | 7332.44 | 9545 (1123) |
| PROP M v1 (P1.2R, historical) | 48 | 26065.9 | 25543.7 | 11022.08 | 4119 (1055) |
| OPT M v1 (P1.2R, historical) | 48 | 26026.3 | 25462.1 | 10949.43 | 4120 (1051) |

## 4. The new M rows case by case against P1.2R's v1 rows (historical: battery 1, the leaked cap)

| case | PROP v1 MAST | PROP v2 MAST | same meters | cabinet lines v1 / v2 (of) | extra lines v1 / v2 | OPT v1 | OPT v2 | NOORD v1 | NOORD (as used) | stopped topology solves PROP v1 / v2, OPT v1 / v2 |
| --- | ---: | ---: | --- | --- | --- | ---: | ---: | ---: | ---: | --- |
| M2p_0 s81 | 74/74 | 74/74 | yes | 2 / 2 (2) | 0 / 0 | 74/74 | 74/74 | 73/74 | 73/74 | 0 / 0, 0 / 0 |
| M2p_1 s81 | 74/74 | 74/74 | yes | 2 / 2 (2) | 0 / 0 | 74/74 | 74/74 | 67/74 | 67/74 | 0 / 0, 1 / 1 |
| M2p_0 s82 | 74/74 | 74/74 | yes | 2 / 2 (2) | 0 / 0 | 74/74 | 74/74 | 72/74 | 72/74 | 0 / 0, 0 / 0 |
| M2p_1 s82 | 74/74 | 74/74 | yes | 2 / 2 (2) | 0 / 0 | 74/74 | 74/74 | 72/74 | 72/74 | 0 / 0, 1 / 0 |
| M2p_0 s83 | 73/74 | 73/74 | yes | 0 / 0 (2) | 2 / 2 | 73/74 | 73/74 | 72/74 | 72/74 | 0 / 0, 0 / 1 |
| M2p_1 s83 | 74/74 | 74/74 | yes | 2 / 2 (2) | 0 / 0 | 74/74 | 74/74 | 63/74 | 63/74 | 0 / 0, 2 / 1 |
| M2p_0 s84 | 74/74 | 74/74 | yes | 2 / 2 (2) | 0 / 0 | 74/74 | 74/74 | 65/74 | 65/74 | 0 / 0, 0 / 1 |
| M2p_1 s84 | 73/74 | 73/74 | yes | 1 / 1 (2) | 1 / 1 | 51/74 | 73/74 | 66/74 | 66/74 | 0 / 0, 7 / 1 |
| M2p_0 s85 | 73/74 | 73/74 | yes | 1 / 1 (2) | 1 / 1 | 73/74 | 73/74 | 73/74 | 73/74 | 0 / 0, 1 / 1 |
| M2p_1 s85 | 74/74 | 74/74 | yes | 2 / 2 (2) | 0 / 0 | 72/74 | 72/74 | 70/74 | 70/74 | 0 / 0, 1 / 1 |
| M2p_0 s86 | 70/74 | 70/74 | yes | 0 / 0 (2) | 2 / 2 | 71/74 | 71/74 | 71/74 | 71/74 | 0 / 0, 1 / 0 |
| M2p_1 s86 | 74/74 | 74/74 | yes | 2 / 2 (2) | 0 / 0 | 74/74 | 73/74 | 73/74 | 73/74 | 0 / 0, 0 / 1 |
| M2s_0 s81 | 68/68 | 68/68 | yes | 2 / 2 (2) | 0 / 0 | 68/68 | 68/68 | 66/68 | 66/68 | 0 / 0, 0 / 0 |
| M2s_1 s81 | 68/68 | 68/68 | yes | 2 / 2 (2) | 0 / 0 | 68/68 | 68/68 | 67/68 | 67/68 | 0 / 0, 0 / 0 |
| M2s_0 s82 | 68/68 | 68/68 | yes | 2 / 2 (2) | 0 / 0 | 68/68 | 68/68 | 68/68 | 68/68 | 0 / 0, 0 / 0 |
| M2s_1 s82 | 68/68 | 68/68 | yes | 2 / 2 (2) | 0 / 0 | 68/68 | 68/68 | 67/68 | 67/68 | 0 / 0, 0 / 0 |
| M2s_0 s83 | 68/68 | 68/68 | yes | 2 / 2 (2) | 0 / 0 | 68/68 | 68/68 | 68/68 | 68/68 | 0 / 0, 0 / 0 |
| M2s_1 s83 | 68/68 | 68/68 | yes | 2 / 2 (2) | 0 / 0 | 68/68 | 68/68 | 68/68 | 68/68 | 0 / 0, 0 / 0 |
| M2s_0 s84 | 68/68 | 68/68 | yes | 2 / 2 (2) | 0 / 0 | 68/68 | 68/68 | 66/68 | 66/68 | 0 / 0, 0 / 0 |
| M2s_1 s84 | 68/68 | 68/68 | yes | 2 / 2 (2) | 0 / 0 | 68/68 | 68/68 | 64/68 | 64/68 | 0 / 0, 0 / 0 |
| M2s_0 s85 | 68/68 | 68/68 | yes | 2 / 2 (2) | 0 / 0 | 68/68 | 68/68 | 66/68 | 66/68 | 0 / 0, 0 / 0 |
| M2s_1 s85 | 68/68 | 68/68 | yes | 2 / 2 (2) | 0 / 0 | 68/68 | 68/68 | 66/68 | 66/68 | 0 / 0, 0 / 0 |
| M2s_0 s86 | 66/68 | 66/68 | yes | 2 / 2 (2) | 0 / 0 | 66/68 | 66/68 | 64/68 | 64/68 | 0 / 0, 1 / 0 |
| M2s_1 s86 | 68/68 | 68/68 | yes | 2 / 2 (2) | 0 / 0 | 68/68 | 68/68 | 66/68 | 66/68 | 0 / 0, 0 / 0 |
| M0_0 s81 | 55/55 | 55/55 | yes | 0 / 0 (0) | 0 / 0 | 55/55 | 55/55 | 55/55 | 55/55 | 0 / 0, 0 / 0 |
| M0_1 s81 | 55/55 | 55/55 | yes | 0 / 0 (0) | 0 / 0 | 55/55 | 55/55 | 55/55 | 55/55 | 0 / 0, 0 / 0 |
| M0_0 s82 | 55/55 | 55/55 | yes | 0 / 0 (0) | 0 / 0 | 55/55 | 55/55 | 55/55 | 55/55 | 0 / 0, 0 / 0 |
| M0_1 s82 | 55/55 | 55/55 | yes | 0 / 0 (0) | 0 / 0 | 55/55 | 55/55 | 55/55 | 55/55 | 0 / 0, 0 / 0 |
| M0_0 s83 | 55/55 | 55/55 | yes | 0 / 0 (0) | 0 / 0 | 55/55 | 53/55 | 53/55 | 53/55 | 0 / 0, 0 / 0 |
| M0_1 s83 | 55/55 | 55/55 | yes | 0 / 0 (0) | 0 / 0 | 55/55 | 55/55 | 54/55 | 54/55 | 0 / 0, 0 / 0 |
| M0_0 s84 | 55/55 | 55/55 | yes | 0 / 0 (0) | 0 / 0 | 55/55 | 55/55 | 55/55 | 55/55 | 0 / 0, 0 / 0 |
| M0_1 s84 | 55/55 | 55/55 | yes | 0 / 0 (0) | 0 / 0 | 55/55 | 55/55 | 55/55 | 55/55 | 0 / 0, 0 / 1 |
| M0_0 s85 | 55/55 | 55/55 | yes | 0 / 0 (0) | 0 / 0 | 55/55 | 55/55 | 55/55 | 55/55 | 0 / 0, 1 / 1 |
| M0_1 s85 | 55/55 | 55/55 | yes | 0 / 0 (0) | 0 / 0 | 55/55 | 55/55 | 52/55 | 52/55 | 0 / 0, 0 / 0 |
| M0_0 s86 | 55/55 | 55/55 | yes | 0 / 0 (0) | 0 / 0 | 55/55 | 55/55 | 55/55 | 55/55 | 0 / 0, 0 / 1 |
| M0_1 s86 | 55/55 | 55/55 | yes | 0 / 0 (0) | 0 / 0 | 55/55 | 55/55 | 54/55 | 54/55 | 0 / 0, 0 / 0 |
| M1_0 s81 | 52/52 | 52/52 | yes | 1 / 1 (1) | 0 / 0 | 52/52 | 52/52 | 48/52 | 48/52 | 0 / 0, 0 / 0 |
| M1_1 s81 | 51/52 | 51/52 | yes | 0 / 0 (1) | 1 / 1 | 51/52 | 51/52 | 52/52 | 52/52 | 0 / 0, 0 / 0 |
| M1_0 s82 | 52/52 | 52/52 | yes | 1 / 1 (1) | 0 / 0 | 52/52 | 52/52 | 49/52 | 49/52 | 0 / 0, 0 / 0 |
| M1_1 s82 | 52/52 | 52/52 | yes | 1 / 1 (1) | 0 / 0 | 52/52 | 52/52 | 50/52 | 50/52 | 0 / 0, 0 / 0 |
| M1_0 s83 | 52/52 | 52/52 | yes | 1 / 1 (1) | 0 / 0 | 52/52 | 52/52 | 52/52 | 52/52 | 0 / 0, 0 / 0 |
| M1_1 s83 | 51/52 | 51/52 | yes | 0 / 0 (1) | 1 / 1 | 51/52 | 51/52 | 51/52 | 51/52 | 0 / 0, 0 / 0 |
| M1_0 s84 | 52/52 | 52/52 | yes | 1 / 1 (1) | 0 / 0 | 52/52 | 52/52 | 48/52 | 48/52 | 0 / 0, 0 / 0 |
| M1_1 s84 | 52/52 | 52/52 | yes | 1 / 1 (1) | 0 / 0 | 52/52 | 52/52 | 52/52 | 52/52 | 0 / 0, 0 / 0 |
| M1_0 s85 | 50/52 | 52/52 | no | 1 / 1 (1) | 0 / 0 | 50/52 | 50/52 | 48/52 | 48/52 | 0 / 0, 0 / 0 |
| M1_1 s85 | 51/52 | 51/52 | yes | 1 / 1 (1) | 0 / 0 | 51/52 | 51/52 | 48/52 | 48/52 | 0 / 0, 0 / 0 |
| M1_0 s86 | 52/52 | 52/52 | yes | 1 / 1 (1) | 0 / 0 | 52/52 | 52/52 | 52/52 | 52/52 | 0 / 0, 0 / 0 |
| M1_1 s86 | 52/52 | 52/52 | yes | 1 / 1 (1) | 0 / 0 | 52/52 | 52/52 | 52/52 | 52/52 | 0 / 0, 0 / 0 |

- PROP v1 (historical): PROP v1; 48; 99.5% (2974/2988); 91.5%; 85.2%; 0.991; 8; 52 of 60; 25 (52); 0; 0; 0
- OPT v1 (historical): OPT v1; 48; 98.8% (2951/2988); 91.8%; 85.6%; 0.992; 7; 52 of 60; 24 (52); 0; 0; 16 (max 114.28)
- NOORD v1 (historical): NOORD v1; 48; 96.7% (2888/2988); 76.2%; 59.7%; 0.960; 27; 40 of 60; 11 (40); 0; 0; 11 (max 90.17)
- PROP v2 against PROP v1: MAST better on 1, worse on 0 (the same meter groupings on 47); differences on a stopped topology solve: none
- OPT v2 against OPT v1: MAST better on 1, worse on 2 (the same meter groupings on 45); differences on a stopped topology solve: M2p_1 s84, M2p_1 s86
- NOORD as used against NOORD v1: MAST better on 0, worse on 0 (the same meter groupings on 48); differences on a stopped topology solve: none

## 5. Solver check (DUAL's node MIQPs; m = 4.6)

- NOORD M (v1, equivalence verified at v2): topology steps 3179 proved, 11 stopped (largest gap 90.17 H, above m; cases: M2p_1 s81, M2p_0 s83, M2p_1 s83, M2p_0 s84, M2p_1 s84, M2p_1 s85, M2s_1 s86); certificates 32 proved, 0 stopped (largest gap 0.00 H)
- PROP M (v2): topology steps 2018 proved, 0 stopped (largest gap 0.00 H; cases: none); certificates 12 proved, 0 stopped (largest gap 0.00 H)
- OPT M (v2): topology steps 1991 proved, 11 stopped (largest gap 108.86 H, above m; cases: M2p_1 s81, M2p_0 s83, M2p_1 s83, M2p_0 s84, M2p_1 s84, M2p_0 s85, M2p_1 s85, M2p_1 s86, M0_1 s84, M0_0 s85, M0_0 s86); certificates 8 proved, 0 stopped (largest gap 0.00 H)
- PROP A (P1.2R): topology steps 1960 proved, 0 stopped (largest gap 0.00 H; cases: none); certificates 9 proved, 0 stopped (largest gap 0.00 H)
- NOORD A (P1.2R): topology steps 2067 proved, 1 stopped (largest gap 32.36 H, above m; cases: A2p_1 s84); certificates 11 proved, 0 stopped (largest gap 0.00 H)
- 5 + 0 starts: 26 topology solves stopped (largest gap 473.38 H)
- differences resting on a stopped topology solve (sections 1, 2, 4): A2p_1 s84, M2p_0 s83, M2p_0 s84, M2p_1 s81, M2p_1 s82, M2p_1 s83, M2p_1 s84, M2p_1 s85, M2p_1 s86, M2s_0 s81, M2s_0 s86, M2s_1 s86

## 6. of_check (every new PROP, OPT and baseline day; NOORD's in a rerun)

- PROP (new): OF CHECK PASSED
- OPT: OF CHECK PASSED
- baselines: OF CHECK PASSED

## 7. The D6 spend gate again at v2 (reported, not gated: input to the RAND revision; no P1.3 row)

```
case                               rule             rep  r_S    r_C    settled  plan_set committed unspent kWh_del homes hours/plan
dev_A2p_0_n74_s81                  EXC                1 0.998  0.949    1132.9   1134.9    1165.9     2.1   296.8   277 24/24
dev_M2p_0_n74_s81                  EXC                1 1.000  1.024     777.3    777.4     814.6     0.1   315.7   241 24/24
dev_M2p_1_n74_s81                  EXC                1 0.999  0.993     761.9    762.7     776.4     0.8   305.0   229 24/24
dev_M2s_0_n68_s81                  EXC                1 0.999  1.000     656.8    657.2     666.3     0.4   272.4   219 24/24
dev_A2p_0_n74_s81                  RAND-F             1 0.935  0.972    1060.9   1134.9    1195.1    74.1   256.7   284 24/24
dev_M2p_0_n74_s81                  RAND-F             1 0.937  0.964     728.7    777.4     766.9    48.7   301.8   150 24/24
dev_M2p_1_n74_s81                  RAND-F             1 1.000  1.002     762.6    762.7     783.9     0.1   279.1   141 24/24
dev_M2s_0_n68_s81                  RAND-F             1 0.972  1.024     638.7    657.2     682.2    18.5   244.3   130 24/24
dev_A2p_0_n74_s81                  RAND-H             1 0.897  0.929    1018.4   1134.9    1142.3   116.5   247.8   278 24/24
dev_M2p_0_n74_s81                  RAND-H             1 0.924  0.977     718.3    777.4     777.6    59.1   304.3   161 24/24
dev_M2p_1_n74_s81                  RAND-H             1 0.994  0.992     757.8    762.7     775.5     4.9   280.0   145 24/24
dev_M2s_0_n68_s81                  RAND-H             1 1.000  1.003     657.2    657.2     668.3     0.0   237.3   116 24/24

EXC: 4 days (reps [1]); r_S median 0.999, quartiles 0.999-1.000, min 0.998, below 0.95: 0.0% of 4; r_C median 0.997, min 0.949
  per-case means of r_S (over reps): median 0.999; dev_A2p_0_n74_s81 0.998, dev_M2p_0_n74_s81 1.000, dev_M2p_1_n74_s81 0.999, dev_M2s_0_n68_s81 0.999
  settled 3328.9 of the plan's 3332.2 CNY, committed 3423.3, unspent 3.3; kWh 1211.5 ordered, 1189.9 delivered; homes 966, order hours 96 of 96 plan hours; largest hour over its target -4.72e-05 CNY; EXC MILPs {'proved': 192, 'cuts': 0}
  plan hours by stop (what kept the order from one more participant): {'target': 54, 'cap': 11, 'homes': 31}; cap-bound ("cap": offers within the CNY left, none within the power cap left) 11 of 96, 13.2 CNY left in them; order hours within 1 W of the cap 56 of 96
  gate: median r_S 0.999 >= 0.95 (reported, not gated: EXC buys the most power first, D22)

RAND-F: 4 days (reps [1]); r_S median 0.955, quartiles 0.937-0.979, min 0.935, below 0.95: 50.0% of 4; r_C median 0.987, min 0.964
  per-case means of r_S (over reps): median 0.955; dev_A2p_0_n74_s81 0.935, dev_M2p_0_n74_s81 0.937, dev_M2p_1_n74_s81 1.000, dev_M2s_0_n68_s81 0.972
  settled 3190.8 of the plan's 3332.2 CNY, committed 3428.1, unspent 141.4; kWh 1128.4 ordered, 1081.9 delivered; homes 705, order hours 96 of 96 plan hours; largest hour over its target -0.00277 CNY
  plan hours by stop (what kept the order from one more participant): {'target': 20, 'cap': 54, 'homes': 22}; cap-bound ("cap": offers within the CNY left, none within the power cap left) 54 of 96, 1296.2 CNY left in them; order hours within 1 W of the cap 2 of 96; repairs 218
  gate: median r_S 0.955 >= 0.95

RAND-H: 4 days (reps [1]); r_S median 0.959, quartiles 0.917-0.995, min 0.897, below 0.95: 50.0% of 4; r_C median 0.984, min 0.929
  per-case means of r_S (over reps): median 0.959; dev_A2p_0_n74_s81 0.897, dev_M2p_0_n74_s81 0.924, dev_M2p_1_n74_s81 0.994, dev_M2s_0_n68_s81 1.000
  settled 3151.7 of the plan's 3332.2 CNY, committed 3363.7, unspent 180.5; kWh 1108.6 ordered, 1069.3 delivered; homes 700, order hours 96 of 96 plan hours; largest hour over its target -0.00191 CNY
  plan hours by stop (what kept the order from one more participant): {'target': 29, 'cap': 47, 'homes': 20}; cap-bound ("cap": offers within the CNY left, none within the power cap left) 47 of 96, 1261.2 CNY left in them; order hours within 1 W of the cap 3 of 96; repairs 206
  gate: median r_S 0.959 >= 0.95
BASELINE CHECK PASSED
```
