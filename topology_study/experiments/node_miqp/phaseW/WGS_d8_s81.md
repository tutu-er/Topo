# WG and WS against OPT at 8+0, seed 81 (16 cases; reference OPT)

Per case: MAST kept / meters, cabinet lines found / all, false lines, exact tree (E), certified lines (c); ** marks a difference from the reference in MAST, cabinet lines or false lines.

| case | OPT | OPTW0 | WG | WS |
| --- | --- | --- | --- | --- |
| A1_0_n52_s81 | 51/52, cab 1/1, x0 c1, 5m, s0 | 51/52, cab 1/1, x0 c1, 6m, s0 | 51/52, cab 1/1, x0 c1, 6m, s0 | 51/52, cab 1/1, x0 c1, 6m, s0 |
| A1_1_n52_s81 | 52/52, cab 1/1, x0 E c0, 6m, s0 | 52/52, cab 1/1, x0 E c0, 6m, s0 | 52/52, cab 1/1, x0 E c0, 6m, s0 | 52/52, cab 1/1, x0 E c0, 6m, s0 |
| A2p_0_n74_s81 | 74/74, cab 2/2, x0 E c0, 16m, s0 | 74/74, cab 2/2, x0 E c0, 18m, s0 | 74/74, cab 2/2, x0 E c0, 18m, s0 | 74/74, cab 2/2, x0 E c0, 20m, s0 |
| A2p_1_n74_s81 | 74/74, cab 2/2, x0 E c0, 28m, s1 | 74/74, cab 2/2, x0 E c0, 30m, s2 | 74/74, cab 2/2, x0 E c0, 33m, s2 | 74/74, cab 2/2, x0 E c0, 31m, s2 |
| A2s2_0_n68_s81 | 68/68, cab 2/2, x0 E c2, 10m, s0 | 68/68, cab 2/2, x0 E c2, 12m, s0 | 68/68, cab 2/2, x0 E c2, 13m, s0 | 68/68, cab 2/2, x0 E c2, 14m, s0 |
| A2s2_1_n68_s81 | 68/68, cab 2/2, x0 E c2, 12m, s0 | 68/68, cab 2/2, x0 E c2, 15m, s0 | 68/68, cab 2/2, x0 E c2, 14m, s0 | 68/68, cab 2/2, x0 E c2, 16m, s0 |
| M0_0_n55_s81 | 55/55, cab 0/0, x0 E c0, 20m, s0 | 55/55, cab 0/0, x0 E c0, 23m, s0 | 55/55, cab 0/0, x0 E c0, 24m, s0 | 55/55, cab 0/0, x0 E c0, 24m, s0 |
| M0_1_n55_s81 | 55/55, cab 0/0, x0 E c0, 9m, s0 | 55/55, cab 0/0, x0 E c0, 10m, s0 | 55/55, cab 0/0, x0 E c0, 9m, s0 | 55/55, cab 0/0, x0 E c0, 11m, s0 |
| M1_0_n52_s81 | 51/52, cab 1/1, x0 c0, 6m, s0 | 51/52, cab 1/1, x0 c0, 7m, s0 | 51/52, cab 1/1, x0 c0, 7m, s0 | 51/52, cab 1/1, x0 c0, 7m, s0 |
| M1_1_n52_s81 | 52/52, cab 1/1, x0 E c0, 10m, s0 | 52/52, cab 1/1, x0 E c0, 11m, s0 | 52/52, cab 1/1, x0 E c0, 11m, s0 | 52/52, cab 1/1, x0 E c0, 11m, s0 |
| M2p_0_n74_s81 | 74/74, cab 2/2, x0 E c0, 19m, s0 | 74/74, cab 2/2, x0 E c0, 21m, s0 | 74/74, cab 2/2, x0 E c0, 22m, s0 | 74/74, cab 2/2, x0 E c0, 22m, s0 |
| M2p_1_n74_s81 | 48/74, cab 0/2, x1 c0, 50m, s6 | **71/74, cab 2/2, x0 c0, 33m, s1** | **71/74, cab 2/2, x0 c0, 37m, s2** | **71/74, cab 2/2, x0 c0, 36m, s1** |
| M2s_0_n68_s81 | 66/68, cab 2/2, x0 c1, 15m, s0 | 66/68, cab 2/2, x0 c1, 16m, s0 | 66/68, cab 2/2, x0 c1, 19m, s0 | 66/68, cab 2/2, x0 c1, 18m, s0 |
| M2s_1_n68_s81 | 67/68, cab 2/2, x1 c2, 11m, s0 | 67/68, cab 2/2, x1 c2, 13m, s0 | 67/68, cab 2/2, x1 c2, 12m, s0 | 67/68, cab 2/2, x1 c2, 14m, s0 |
| N0_0_n55_s81 | 55/55, cab 0/0, x0 E c0, 8m, s0 | 55/55, cab 0/0, x0 E c0, 10m, s0 | 55/55, cab 0/0, x0 E c0, 9m, s0 | 55/55, cab 0/0, x0 E c0, 10m, s0 |
| N0_1_n55_s81 | 55/55, cab 0/0, x0 E c0, 8m, s0 | **41/55, cab 0/0, x1 c0, 10m, s0** | 55/55, cab 0/0, x0 E c0, 10m, s0 | 55/55, cab 0/0, x0 E c0, 9m, s0 |

| arm | MAST accuracy | cabinet lines | right path | behind cabinets | false lines | exact trees | certified | mean minutes | node MIQPs proved / all | Re-selections stopped | passes |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| OPT | 96.9% (965) | 18/20 | 93.5% | 88.2% | 2 | 11 | 8 | 15 | 493/500 | 0 | 30 |
| OPTW0 | 97.8% (974) | 20/20 | 96.5% | 97.1% | 2 | 10 | 8 | 15 | 488/491 | 0 | 31 |
| WG | 99.2% (988) | 20/20 | 98.4% | 97.1% | 1 | 11 | 8 | 16 | 480/484 | 0 | 30 |
| WS | 99.2% (988) | 20/20 | 98.4% | 97.1% | 1 | 11 | 8 | 16 | 481/484 | 0 | 30 |

R1 against OPT (MAST net >= -0.5% with worse <= better + 2; right paths and behind cabinets >= -1 pt; exact trees >= -2; false lines <= +3; cabinet lines >= -1; certified >= -1; node MIQPs stopped <= +2):

| arm | better / worse / equal (MAST) | net meters | p (one-sided, worse) | MAST | right | behind | exact | false | cabinet | certified | stopped | R1 |
| --- | --- | ---: | ---: | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| OPTW0 | 1 / 1 / 14 | +9 | 0.750 | pass | pass | pass | pass | pass | pass | pass | pass | pass |
| WG | 1 / 0 / 15 | +23 | 1.000 | pass | pass | pass | pass | pass | pass | pass | pass | pass |
| WS | 1 / 0 / 15 | +23 | 1.000 | pass | pass | pass | pass | pass | pass | pass | pass | pass |

Discovery: true lines OPTW0 holds and OPT lacks (cabinet lines in brackets), and how many each arm holds; suppression: false lines OPTW0 holds and OPT avoids, and how many each arm avoids.

| case | discovery lines (cabinet) | WG holds | WS holds | suppression lines | WG avoids | WS avoids |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| M2p_1_n74_s81 | 2 (2) | 2 | 2 | 0 | 0 | 0 |
| N0_1_n55_s81 | 0 (0) | 0 | 0 | 1 | 1 | 1 |
| all | 2 (2) | 2 | 2 | 1 | 1 | 1 |

Order and convergence (per arm, over its passes): passes with lines priced; passes whose new lines' widths differ between the rules; passes where the other rule's prices would not accept the selected tree that this rule accepted, or would accept the selected tree this rule rejected (a sufficient sign only); passes that kept T_k; the cap reached; mean passes per run; stops other than stable.

| arm | passes priced | widths differ | other rule differs | kept T_k | cap reached | mean passes | not stable |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| WG | 15 | 10 | 0 | 1 | 0 | 1.88 | 0 |
| WS | 15 | 10 | 0 | 1 | 0 | 1.88 | 0 |

Cases where WG's and WS's trees differ: 0 []
