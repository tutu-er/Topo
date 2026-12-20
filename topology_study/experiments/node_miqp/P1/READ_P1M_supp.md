# P1.2M supplement (2026-12-20): solver-controlled PROP vs NOORD, and by layout

From the copied end files (PROP: P1.2M's M ends and P1.2R's A ends; NOORD: P1.2R's ends, M reused after the deterministic check; OPT: P1.2M's M ends; the start: PROP's 5 + 0 rows). MAST from each end's measures (meters the root-preserving MAST keeps / meters). Stopped: the DUAL day end's topology node MIQPs (node_h, the certificates apart); the start's topology solves. The sign test is the exact two-sided binomial on the better and worse cases.

## Solver-controlled PROP vs NOORD (5 + 1, DUAL day end)

Level 1: both days' DUAL topology node MIQPs all proved. Level 2: level 1 and the common 5 + 0 start's topology solves all proved too.

| set | level | cases | PROP MAST | NOORD MAST | PROP better / worse / same MAST | sign test p (two-sided) | PROP cabinet lines | NOORD cabinet lines | PROP / NOORD extra lines |
| --- | --- | ---: | ---: | ---: | --- | ---: | --- | --- | --- |
| A | all cases | 48 | 99.4% (2971/2988) | 99.2% (2964/2988) | 5 / 2 / 41 | 0.45 | 54 of 60 | 52 of 60 | 6 / 9 |
| A | level 1 | 47 | 99.5% (2898/2914) | 99.2% (2891/2914) | 5 / 2 / 40 | 0.45 | 54 of 58 | 51 of 58 | 4 / 8 |
| A | level 2 | 46 | 99.4% (2824/2840) | 99.2% (2817/2840) | 5 / 2 / 39 | 0.45 | 52 of 56 | 49 of 56 | 4 / 8 |
| M | all cases | 48 | 99.6% (2976/2988) | 96.7% (2888/2988) | 29 / 2 / 17 | 4.6e-07 | 52 of 60 | 40 of 60 | 8 / 27 |
| M | level 1 | 41 | 99.6% (2466/2476) | 97.7% (2419/2476) | 22 / 2 / 17 | 3.6e-05 | 41 of 46 | 35 of 46 | 5 / 16 |
| M | level 2 | 37 | 99.6% (2184/2192) | 97.8% (2144/2192) | 18 / 2 / 17 | 0.0004 | 33 of 38 | 28 of 38 | 5 / 15 |
| A + M | all cases | 96 | 99.5% (5947/5976) | 97.9% (5852/5976) | 34 / 4 / 58 | 6e-07 | 106 of 120 | 92 of 120 | 14 / 36 |
| A + M | level 1 | 88 | 99.5% (5364/5390) | 98.5% (5310/5390) | 27 / 4 / 57 | 3.4e-05 | 95 of 104 | 86 of 104 | 9 / 24 |
| A + M | level 2 | 83 | 99.5% (5008/5032) | 98.6% (4961/5032) | 23 / 4 / 56 | 0.00031 | 85 of 94 | 77 of 94 | 9 / 23 |

Left out at level 1 (a DUAL topology solve stopped): M2p_0 s83 (PROP 0, NOORD 1; MAST PROP 73, NOORD 72 of 74), M2p_0 s84 (PROP 0, NOORD 2; MAST PROP 74, NOORD 65 of 74), M2p_1 s81 (PROP 0, NOORD 2; MAST PROP 74, NOORD 67 of 74), M2p_1 s83 (PROP 0, NOORD 2; MAST PROP 74, NOORD 63 of 74), M2p_1 s84 (PROP 0, NOORD 1; MAST PROP 73, NOORD 66 of 74), M2p_1 s85 (PROP 0, NOORD 2; MAST PROP 74, NOORD 70 of 74), M2s_1 s86 (PROP 0, NOORD 1; MAST PROP 68, NOORD 66 of 68), A2p_1 s84 (PROP 0, NOORD 1; MAST PROP 73, NOORD 73 of 74)
Also left out at level 2 (the start stopped a topology solve): M2p_1 s82 (start 1; MAST PROP 74, NOORD 72 of 74), M2p_1 s86 (start 2; MAST PROP 74, NOORD 73 of 74), M2s_0 s81 (start 1; MAST PROP 68, NOORD 66 of 68), M2s_0 s86 (start 1; MAST PROP 66, NOORD 64 of 68), A2p_1 s85 (start 2; MAST PROP 74, NOORD 74 of 74)
PROP worse than NOORD (all cases): M2p_0 s86 (70 vs 71 of 74; stopped PROP 0, NOORD 0, start 0), M1_1 s81 (51 vs 52 of 52; stopped PROP 0, NOORD 0, start 0), A2p_0 s86 (70 vs 71 of 74; stopped PROP 0, NOORD 0, start 0), A2s2_1 s84 (67 vs 68 of 68; stopped PROP 0, NOORD 0, start 0)

## By layout (12 cases each: seeds 81-86 x draws 0, 1)

| layout | start MAST | NOORD MAST | PROP MAST | OPT MAST | PROP vs NOORD better / worse | cabinet lines start / NOORD / PROP / OPT (of) | extra lines NOORD / PROP / OPT | DUAL stopped solves NOORD / PROP / OPT (cases) |
| --- | ---: | ---: | ---: | ---: | --- | --- | --- | --- |
| M2p | 91.0% | 94.3% | 99.2% | 99.0% | 10 / 1 | 6 / 12 / 18 / 18 (24) | 14 / 6 / 6 | 10 (6) / 0 (0) / 8 (8) |
| M2s | 95.1% | 97.5% | 99.8% | 99.8% | 9 / 0 | 20 / 21 / 24 / 24 (24) | 5 / 0 / 0 | 1 (1) / 0 (0) / 0 (0) |
| M0 | 97.1% | 98.9% | 100.0% | 99.7% | 4 / 0 | 0 / 0 / 0 / 0 (0) | 3 / 0 / 0 | 0 (0) / 0 (0) / 3 (3) |
| M1 | 92.5% | 96.5% | 99.5% | 99.2% | 6 / 1 | 5 / 7 / 10 / 10 (12) | 5 / 2 / 2 | 0 (0) / 0 (0) / 0 (0) |
| A2p | 94.4% | 98.6% | 98.9% | - | 3 / 1 | 10 / 17 / 19 / - (24) | 7 / 5 / - | 1 (1) / 0 (0) / - |
| A2s2 | 99.4% | 100.0% | 99.9% | - | 0 / 1 | 23 / 24 / 23 / - (24) | 0 / 1 / - | 0 (0) / 0 (0) / - |
| N0 | 99.5% | 100.0% | 100.0% | - | 0 / 0 | 0 / 0 / 0 / - (0) | 0 / 0 / - | 0 (0) / 0 (0) / - |
| A1 | 97.6% | 98.1% | 99.0% | - | 2 / 0 | 11 / 11 / 12 / - (12) | 2 / 0 / - | 0 (0) / 0 (0) / - |

## Correction: OPT v2 against OPT v1

OPT changed on 3 of 48 M cases, not all on stopped solves (the earlier note said both): better on M2p_1 s84 (51 -> 73 of 74; OPT's DUAL stopped 7 solves at v1, 1 at v2), worse on M2p_1 s86 (74 -> 73; 1 stopped solve at v2) and on M0_0 s83 (55 -> 53 of 55; every solve proved on both sides, so this change follows from the corrected resource model's different orders and data, not from the solver).
