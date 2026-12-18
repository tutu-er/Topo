# WG and WS against OPT at 6+0, seed 81 (16 cases; reference OPT)

Per case: MAST kept / meters, cabinet lines found / all, false lines, exact tree (E), certified lines (c); ** marks a difference from the reference in MAST, cabinet lines or false lines.

| case | OPT | OPTW0 | WG | WS |
| --- | --- | --- | --- | --- |
| A1_0_n52_s81 | 51/52, cab 1/1, x0 c1, 13m, s0 | 51/52, cab 1/1, x0 c1, 12m, s0 | 51/52, cab 1/1, x0 c1, 14m, s0 | 51/52, cab 1/1, x0 c1, 14m, s0 |
| A1_1_n52_s81 | 52/52, cab 1/1, x0 E c0, 8m, s0 | 52/52, cab 1/1, x0 E c0, 8m, s0 | 52/52, cab 1/1, x0 E c0, 10m, s0 | **50/52, cab 0/1, x1 c0, 12m, s0** |
| A2p_0_n74_s81 | 74/74, cab 2/2, x0 E c0, 15m, s0 | 74/74, cab 2/2, x0 E c0, 14m, s0 | 74/74, cab 2/2, x0 E c0, 19m, s0 | 74/74, cab 2/2, x0 E c0, 19m, s0 |
| A2p_1_n74_s81 | 74/74, cab 2/2, x0 E c0, 22m, s1 | 74/74, cab 2/2, x0 E c0, 21m, s1 | 74/74, cab 2/2, x0 E c0, 26m, s1 | 74/74, cab 2/2, x0 E c0, 25m, s1 |
| A2s2_0_n68_s81 | 68/68, cab 2/2, x0 E c1, 14m, s0 | 68/68, cab 2/2, x0 E c1, 13m, s0 | 68/68, cab 2/2, x0 E c1, 18m, s0 | 68/68, cab 2/2, x0 E c1, 16m, s0 |
| A2s2_1_n68_s81 | 68/68, cab 2/2, x0 E c1, 14m, s0 | 68/68, cab 2/2, x0 E c1, 13m, s0 | 68/68, cab 2/2, x0 E c1, 18m, s0 | 68/68, cab 2/2, x0 E c1, 18m, s0 |
| M0_0_n55_s81 | 55/55, cab 0/0, x0 E c0, 32m, s2 | 55/55, cab 0/0, x0 E c0, 33m, s2 | 55/55, cab 0/0, x0 E c0, 41m, s3 | 55/55, cab 0/0, x0 E c0, 34m, s2 |
| M0_1_n55_s81 | 55/55, cab 0/0, x0 E c0, 21m, s0 | **46/55, cab 0/0, x1 c0, 16m, s0** | 55/55, cab 0/0, x0 E c0, 24m, s1 | 55/55, cab 0/0, x0 E c0, 22m, s1 |
| M1_0_n52_s81 | 48/52, cab 0/1, x1 c0, 11m, s0 | 48/52, cab 0/1, x1 c0, 11m, s0 | 48/52, cab 0/1, x1 c0, 13m, s1 | 48/52, cab 0/1, x1 c0, 12m, s1 |
| M1_1_n52_s81 | 49/52, cab 0/1, x1 c0, 9m, s1 | **52/52, cab 1/1, x0 E c0, 8m, s0** | 49/52, cab 0/1, x1 c0, 11m, s1 | 49/52, cab 0/1, x1 c0, 11m, s1 |
| M2p_0_n74_s81 | 73/74, cab 1/2, x1 c0, 25m, s1 | 73/74, cab 1/2, x1 c0, 25m, s1 | 73/74, cab 1/2, x1 c0, 29m, s1 | 73/74, cab 1/2, x1 c0, 28m, s1 |
| M2p_1_n74_s81 | 67/74, cab 0/2, x2 c0, 32m, s3 | 67/74, cab 0/2, x2 c0, 33m, s3 | 67/74, cab 0/2, x2 c0, 37m, s3 | 67/74, cab 0/2, x2 c0, 35m, s3 |
| M2s_0_n68_s81 | 66/68, cab 2/2, x0 c0, 17m, s0 | 66/68, cab 2/2, x0 c0, 17m, s1 | 66/68, cab 2/2, x0 c0, 22m, s1 | 66/68, cab 2/2, x0 c0, 21m, s1 |
| M2s_1_n68_s81 | 67/68, cab 2/2, x0 c0, 19m, s0 | **68/68, cab 2/2, x0 E c1, 18m, s0** | 67/68, cab 2/2, x0 c0, 24m, s1 | 67/68, cab 2/2, x0 c0, 22m, s1 |
| N0_0_n55_s81 | 55/55, cab 0/0, x0 E c0, 10m, s0 | 55/55, cab 0/0, x0 E c0, 10m, s0 | 55/55, cab 0/0, x0 E c0, 12m, s1 | 55/55, cab 0/0, x0 E c0, 12m, s1 |
| N0_1_n55_s81 | 55/55, cab 0/0, x0 E c0, 16m, s0 | **46/55, cab 0/0, x1 c0, 11m, s0** | 55/55, cab 0/0, x0 E c0, 19m, s0 | 55/55, cab 0/0, x0 E c0, 19m, s0 |

| arm | MAST accuracy | cabinet lines | right path | behind cabinets | false lines | exact trees | certified | mean minutes | node MIQPs proved / all | Re-selections stopped | passes |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| OPT | 98.1% (977) | 15/20 | 83.0% | 71.2% | 5 | 9 | 3 | 17 | 603/611 | 0 | 33 |
| OPTW0 | 96.7% (963) | 16/20 | 84.6% | 78.6% | 6 | 9 | 4 | 17 | 582/590 | 0 | 32 |
| WG | 98.1% (977) | 15/20 | 83.0% | 71.2% | 5 | 9 | 3 | 21 | 608/622 | 0 | 33 |
| WS | 97.9% (975) | 14/20 | 79.0% | 64.5% | 6 | 8 | 3 | 20 | 609/622 | 0 | 33 |

R1 against OPT (MAST net >= -0.5% with worse <= better + 2; right paths and behind cabinets >= -1 pt; exact trees >= -2; false lines <= +3; cabinet lines >= -1; certified >= -1; node MIQPs stopped <= +2):

| arm | better / worse / equal (MAST) | net meters | p (one-sided, worse) | MAST | right | behind | exact | false | cabinet | certified | stopped | R1 |
| --- | --- | ---: | ---: | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| OPTW0 | 2 / 2 / 12 | -14 | 0.688 | FAIL | pass | pass | pass | pass | pass | pass | pass | fail |
| WG | 0 / 0 / 16 | +0 | 1.000 | pass | pass | pass | pass | pass | pass | pass | FAIL | fail |
| WS | 0 / 1 / 15 | -2 | 0.500 | pass | FAIL | FAIL | pass | pass | pass | pass | FAIL | fail |

Discovery: true lines OPTW0 holds and OPT lacks (cabinet lines in brackets), and how many each arm holds; suppression: false lines OPTW0 holds and OPT avoids, and how many each arm avoids.

| case | discovery lines (cabinet) | WG holds | WS holds | suppression lines | WG avoids | WS avoids |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| M0_1_n55_s81 | 0 (0) | 0 | 0 | 1 | 1 | 1 |
| M1_1_n52_s81 | 2 (1) | 0 | 0 | 0 | 0 | 0 |
| M2s_1_n68_s81 | 1 (0) | 0 | 0 | 0 | 0 | 0 |
| N0_1_n55_s81 | 0 (0) | 0 | 0 | 1 | 1 | 1 |
| all | 3 (1) | 0 | 0 | 2 | 2 | 2 |

Order and convergence (per arm, over its passes): passes with lines priced; passes whose new lines' widths differ between the rules; passes where the other rule's prices would not accept the selected tree that this rule accepted, or would accept the selected tree this rule rejected (a sufficient sign only); passes that kept T_k; the cap reached; mean passes per run; stops other than stable.

| arm | passes priced | widths differ | other rule differs | kept T_k | cap reached | mean passes | not stable |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| WG | 21 | 15 | 0 | 4 | 0 | 2.06 | 0 |
| WS | 21 | 15 | 0 | 4 | 0 | 2.06 | 0 |

Cases where WG's and WS's trees differ: 1 ['A1_1_n52_s81']
