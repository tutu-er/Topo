question value (psi x m) in the replay rows: [20000.0]

## Complete 24-hour traces
  complete in both arms (one machine, logged day complete): 24 of 24 feeder-days

## Fixed-offer control against the logged day (classify: first differing hour and its explanation)
| case | machine | first differing hour | parts | explained by | end tree same | MAST logged / fixed |
| --- | --- | ---: | --- | --- | --- | --- |
| M2p_0_n74_s81 | server | - | - | same | True | 73 / 73 |
| M2s_1_n68_s81 | server | - | - | same | True | 68 / 68 |
| M2s_0_n68_s81 | server | - | - | same | True | 67 / 67 |
| M1_1_n52_s81 | server | - | - | same | True | 52 / 52 |
| M2p_1_n74_s81 | server | - | - | same | True | 74 / 74 |
| M0_1_n55_s81 | server | - | - | same | True | 55 / 55 |
| M0_0_n55_s81 | server | - | - | same | True | 55 / 55 |
| M1_0_n52_s81 | server | - | - | same | True | 52 / 52 |
| M2p_0_n74_s82 | server | - | - | same | True | 74 / 74 |
| M2s_1_n68_s82 | server | - | - | same | True | 68 / 68 |
| M2s_0_n68_s82 | server | - | - | same | True | 68 / 68 |
| M2p_1_n74_s82 | server | - | - | same | True | 74 / 74 |
| M0_0_n55_s82 | server | 10 | order | order MIQP at its time limit | True | 55 / 55 |
| M1_0_n52_s82 | server | 3 | order | order MIQP at its time limit | True | 52 / 52 |
| M1_1_n52_s82 | server | - | - | same | True | 52 / 52 |
| M0_1_n55_s82 | server | - | - | same | True | 55 / 55 |
| M2s_0_n68_s83 | server | - | - | same | True | 68 / 68 |
| M2s_1_n68_s83 | server | - | - | same | True | 68 / 68 |
| M2p_0_n74_s83 | server | - | - | same | True | 73 / 73 |
| M1_0_n52_s83 | server | - | - | same | True | 52 / 52 |
| M0_1_n55_s83 | server | - | - | same | True | 54 / 54 |
| M1_1_n52_s83 | server | - | - | same | True | 52 / 52 |
| M2p_1_n74_s83 | server | - | - | same | True | 70 / 70 |
| M0_0_n55_s83 | server | - | - | same | True | 53 / 53 |
  same 22, explained 2, UNEXPLAINED 0

## Accuracy on the 24 complete feeder-days (MAST accuracy first)
| case | n | MAST 6+0 | logged 5+1 | fixed | SoC | right paths 6+0 / logged / fixed / SoC | certified (of cabinet lines) logged / fixed / SoC | wrong certificates 6+0 / logged / fixed / SoC |
| --- | ---: | ---: | ---: | ---: | ---: | --- | --- | --- |
| M2p_0_n74_s81 (server) | 74 | 73 | 73 | 73 | 73 | 48 / 48 / 48 / 48 | 0 / 0 / 0 of 2 | 0 of 1 / 1 of 1 / 1 of 1 / 0 of 1 |
| M2s_1_n68_s81 (server) | 68 | 65 | 68 | 68 | 68 | 61 / 68 / 68 / 68 | 1 / 1 / 1 of 2 | 0 of 0 / 0 of 0 / 0 of 0 / 0 of 0 |
| M2s_0_n68_s81 (flagged) (server) | 68 | 66 | 67 | 67 | 68 | 65 / 64 / 64 / 68 | 0 / 0 / 0 of 2 | 0 of 0 / 0 of 0 / 0 of 0 / 0 of 0 |
| M1_1_n52_s81 (server) | 52 | 50 | 52 | 52 | 52 | 49 / 52 / 52 / 52 | 0 / 0 / 0 of 1 | 0 of 0 / 0 of 0 / 0 of 0 / 0 of 0 |
| M2p_1_n74_s81 (flagged) (server) | 74 | 70 | 74 | 74 | 74 | 43 / 74 / 74 / 74 | 0 / 0 / 0 of 2 | 0 of 1 / 0 of 0 / 0 of 0 / 0 of 0 |
| M0_1_n55_s81 (server) | 55 | 55 | 55 | 55 | 55 | 55 / 55 / 55 / 55 | 0 / 0 / 0 of 0 | 0 of 0 / 0 of 0 / 0 of 0 / 0 of 0 |
| M0_0_n55_s81 (server) | 55 | 52 | 55 | 55 | 55 | 49 / 55 / 55 / 55 | 0 / 0 / 0 of 0 | 0 of 0 / 0 of 0 / 0 of 0 / 0 of 0 |
| M1_0_n52_s81 (flagged) (server) | 52 | 48 | 52 | 52 | 52 | 12 / 52 / 52 / 52 | 0 / 0 / 0 of 1 | 0 of 1 / 0 of 0 / 0 of 0 / 0 of 0 |
| M2p_0_n74_s82 (server) | 74 | 72 | 74 | 74 | 74 | 71 / 74 / 74 / 74 | 0 / 0 / 0 of 2 | 0 of 0 / 0 of 0 / 0 of 0 / 0 of 0 |
| M2s_1_n68_s82 (server) | 68 | 64 | 68 | 68 | 68 | 62 / 68 / 68 / 68 | 1 / 1 / 1 of 2 | 0 of 0 / 0 of 0 / 0 of 0 / 0 of 0 |
| M2s_0_n68_s82 (server) | 68 | 68 | 68 | 68 | 68 | 68 / 68 / 68 / 68 | 1 / 1 / 1 of 2 | 0 of 0 / 0 of 0 / 0 of 0 / 0 of 0 |
| M2p_1_n74_s82 (server) | 74 | 72 | 74 | 74 | 74 | 71 / 74 / 74 / 74 | 1 / 1 / 1 of 2 | 0 of 0 / 0 of 0 / 0 of 0 / 0 of 0 |
| M0_0_n55_s82 (flagged) (server) | 55 | 53 | 55 | 55 | 55 | 52 / 55 / 55 / 55 | 0 / 0 / 0 of 0 | 0 of 0 / 0 of 0 / 0 of 0 / 0 of 0 |
| M1_0_n52_s82 (server) | 52 | 52 | 52 | 52 | 52 | 52 / 52 / 52 / 52 | 0 / 0 / 0 of 1 | 0 of 0 / 0 of 0 / 0 of 0 / 0 of 0 |
| M1_1_n52_s82 (server) | 52 | 50 | 52 | 52 | 52 | 49 / 52 / 52 / 52 | 1 / 1 / 0 of 1 | 0 of 0 / 0 of 0 / 0 of 0 / 0 of 0 |
| M0_1_n55_s82 (server) | 55 | 51 | 55 | 55 | 55 | 49 / 55 / 55 / 55 | 0 / 0 / 0 of 0 | 0 of 0 / 0 of 0 / 0 of 0 / 0 of 0 |
| M2s_0_n68_s83 (server) | 68 | 68 | 68 | 68 | 68 | 68 / 68 / 68 / 68 | 1 / 1 / 1 of 2 | 0 of 0 / 0 of 0 / 0 of 0 / 0 of 0 |
| M2s_1_n68_s83 (server) | 68 | 68 | 68 | 68 | 68 | 68 / 68 / 68 / 68 | 0 / 0 / 0 of 2 | 0 of 0 / 0 of 0 / 0 of 0 / 0 of 0 |
| M2p_0_n74_s83 (server) | 74 | 72 | 73 | 73 | 73 | 21 / 21 / 21 / 21 | 0 / 0 / 0 of 2 | 0 of 2 / 0 of 2 / 0 of 2 / 0 of 2 |
| M1_0_n52_s83 (server) | 52 | 52 | 52 | 52 | 52 | 52 / 52 / 52 / 52 | 0 / 0 / 0 of 1 | 0 of 0 / 0 of 0 / 0 of 0 / 0 of 0 |
| M0_1_n55_s83 (server) | 55 | 53 | 54 | 54 | 55 | 50 / 50 / 50 / 55 | 0 / 0 / 0 of 0 | 0 of 0 / 0 of 0 / 0 of 0 / 0 of 0 |
| M1_1_n52_s83 (server) | 52 | 51 | 52 | 52 | 52 | 15 / 52 / 52 / 52 | 0 / 0 / 0 of 1 | 0 of 1 / 0 of 0 / 0 of 0 / 0 of 0 |
| M2p_1_n74_s83 (flagged) (server) | 74 | 68 | 70 | 70 | 70 | 65 / 52 / 52 / 52 | 0 / 0 / 0 of 2 | 0 of 0 / 0 of 1 / 0 of 1 / 0 of 1 |
| M0_0_n55_s83 (server) | 55 | 53 | 53 | 53 | 55 | 52 / 52 / 52 / 55 | 0 / 0 / 0 of 0 | 0 of 0 / 0 of 0 / 0 of 0 / 0 of 0 |

Pooled:
  6+0     MAST accuracy 1446/1494 (96.8%); right paths 1247/1494 (83.5%); certified 2 of 30 cabinet lines
  logged  MAST accuracy 1484/1494 (99.3%); right paths 1381/1494 (92.4%); certified 6 of 30 cabinet lines; against 6 + 0 better / worse / equal 16 / 0 / 8 (p = 1.5e-05)
  fixed   MAST accuracy 1484/1494 (99.3%); right paths 1381/1494 (92.4%); certified 6 of 30 cabinet lines; against 6 + 0 better / worse / equal 16 / 0 / 8 (p = 1.5e-05)
  soc     MAST accuracy 1488/1494 (99.6%); right paths 1393/1494 (93.2%); certified 5 of 30 cabinet lines; against 6 + 0 better / worse / equal 17 / 0 / 7 (p = 7.6e-06)
  SoC against fixed (MAST): better / worse / equal 3 / 0 / 21 (p = 0.12)
  flagged improvements (end-tree MAST above 6 + 0's): M2s_0_n68_s81 logged kept, fixed kept, soc kept; M2p_1_n74_s81 logged kept, fixed kept, soc kept; M1_0_n52_s81 logged kept, fixed kept, soc kept; M0_0_n55_s82 logged kept, fixed kept, soc kept; M2p_1_n74_s83 logged kept, fixed kept, soc kept

## Wrong certificates and audit coverage (of the 24 complete feeder-days)
  6+0     audited 24 of 24: false cabinet lines 6, certified (wrong) 0
  logged  audited 24 of 24: false cabinet lines 4, certified (wrong) 1
  fixed   audited 24 of 24: false cabinet lines 4, certified (wrong) 1
  soc     audited 24 of 24: false cabinet lines 4, certified (wrong) 0

## Money and energy (CNY committed (settled); kWh accepted (delivered, short); order hours fixed / SoC)
| case | CNY fixed | CNY SoC | kWh fixed | kWh SoC | order hours |
| --- | --- | --- | --- | --- | --- |
| M2p_0_n74_s81 | 54 (54) | 76 (76) | 45.2 (45.2, 0.0) | 53.5 (53.5, 0.0) | 5 / 8 |
| M2s_1_n68_s81 | 61 (61) | 91 (91) | 41.3 (41.3, 0.0) | 45.9 (45.9, 0.0) | 6 / 5 |
| M2s_0_n68_s81 | 170 (170) | 112 (111) | 107.8 (107.8, 0.0) | 59.7 (59.5, 0.3) | 10 / 7 |
| M1_1_n52_s81 | 42 (42) | 36 (35) | 29.8 (29.8, 0.0) | 19.9 (19.6, 0.3) | 5 / 3 |
| M2p_1_n74_s81 | 162 (162) | 96 (95) | 135.1 (135.1, 0.0) | 80.2 (78.9, 1.4) | 14 / 11 |
| M0_1_n55_s81 | 44 (44) | 77 (76) | 26.0 (26.0, 0.0) | 35.3 (35.0, 0.2) | 3 / 4 |
| M0_0_n55_s81 | 108 (108) | 97 (97) | 56.2 (56.2, 0.0) | 66.8 (66.8, 0.1) | 6 / 9 |
| M1_0_n52_s81 | 256 (256) | 232 (232) | 129.4 (129.4, 0.0) | 101.0 (100.9, 0.1) | 16 / 12 |
| M2p_0_n74_s82 | 34 (34) | 126 (124) | 28.6 (28.6, 0.0) | 74.4 (73.6, 0.8) | 2 / 6 |
| M2s_1_n68_s82 | 127 (127) | 133 (132) | 79.1 (79.1, 0.0) | 74.8 (74.4, 0.4) | 8 / 11 |
| M2s_0_n68_s82 | 63 (63) | 63 (63) | 52.2 (52.2, 0.0) | 52.2 (52.2, 0.0) | 6 / 6 |
| M2p_1_n74_s82 | 284 (284) | 265 (262) | 146.9 (146.9, 0.0) | 159.1 (158.3, 0.9) | 13 / 12 |
| M0_0_n55_s82 | 102 (102) | 43 (43) | 85.1 (85.1, 0.0) | 35.6 (35.5, 0.1) | 11 / 5 |
| M1_0_n52_s82 | 172 (172) | 167 (165) | 110.0 (110.0, 0.0) | 100.4 (99.3, 1.0) | 13 / 12 |
| M1_1_n52_s82 | 166 (166) | 167 (163) | 80.6 (80.6, 0.0) | 104.6 (102.0, 2.7) | 9 / 11 |
| M0_1_n55_s82 | 76 (76) | 102 (102) | 41.0 (41.0, 0.0) | 31.6 (31.4, 0.1) | 6 / 5 |
| M2s_0_n68_s83 | 18 (18) | 18 (18) | 15.3 (15.3, 0.0) | 15.3 (15.3, 0.0) | 2 / 2 |
| M2s_1_n68_s83 | 37 (37) | 35 (35) | 30.8 (30.8, 0.0) | 29.3 (29.2, 0.1) | 6 / 6 |
| M2p_0_n74_s83 | 131 (131) | 137 (137) | 78.6 (78.6, 0.0) | 79.8 (79.4, 0.4) | 9 / 8 |
| M1_0_n52_s83 | 18 (18) | 18 (18) | 15.3 (15.3, 0.0) | 15.2 (15.2, 0.0) | 2 / 2 |
| M0_1_n55_s83 | 44 (44) | 91 (91) | 36.3 (36.3, 0.0) | 30.7 (30.7, 0.0) | 4 / 4 |
| M1_1_n52_s83 | 21 (21) | 33 (33) | 17.9 (17.9, 0.0) | 27.2 (27.2, 0.0) | 3 / 4 |
| M2p_1_n74_s83 | 292 (292) | 430 (421) | 189.8 (189.8, 0.0) | 200.0 (195.2, 4.8) | 17 / 19 |
| M0_0_n55_s83 | 145 (145) | 98 (97) | 71.8 (71.8, 0.0) | 58.6 (58.1, 0.5) | 9 / 8 |
  fixed: CNY committed 2629, settled 2629; offered 95890 kW up, 95890 down (summed over hours); accepted 1650.2 kWh, delivered 1650.2, short 0.0, opposite 0.0; order hours 185; shadow charge outside [0, E] in 1333 meter-hours
  soc: CNY committed 2744, settled 2718; offered 75482 kW up, 51788 down (summed over hours); accepted 1551.3 kWh, delivered 1537.1, short 14.2, opposite 0.0; order hours 180; shadow charge outside [0, E] in 0 meter-hours

## Import limit (14.5 kW at the PCC; meter-quarters, kWh above, largest kW above)
  logged  24 of 24 days: pre-existing (no-probing world) 34 meter-quarters, 2.98 kWh; caused by an order 0 at meters ordered that hour + 0 at others (earlier orders' state), 0.00 kWh, largest 0.00 kW; worsened 0 meter-quarters, +0.00 kWh, largest +0.00 kW; largest import 15.63 kW (no-probing world 15.63 kW)
  fixed   24 of 24 days: pre-existing (no-probing world) 34 meter-quarters, 2.98 kWh; caused by an order 0 at meters ordered that hour + 0 at others (earlier orders' state), 0.00 kWh, largest 0.00 kW; worsened 0 meter-quarters, +0.00 kWh, largest +0.00 kW; largest import 15.63 kW (no-probing world 15.63 kW)
  soc     24 of 24 days: pre-existing (no-probing world) 34 meter-quarters, 2.98 kWh; caused by an order 0 at meters ordered that hour + 0 at others (earlier orders' state), 0.00 kWh, largest 0.00 kW; worsened 0 meter-quarters, +0.00 kWh, largest +0.00 kW; largest import 15.63 kW (no-probing world 15.63 kW)
