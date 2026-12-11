| case | SB | X240 | XS |
| --- | --- | --- | --- |
| A1_0_n52_s81 | MAST 40/52, path 4, cab 0/1, x1, 2m stable | MAST 51/52, path 49, cab 1/1 c1, x0, 5m stable | MAST 51/52, path 49, cab 1/1 c1, x0, 6m stable |
| A1_1_n52_s81 | MAST 42/52, path 5, cab 0/1, x1, 2m stable | MAST 52/52, path 52, cab 1/1 c0, x0, 5m stable | MAST 52/52, path 52, cab 1/1 c0, x0, 6m stable |
| A2p_0_n74_s81 | MAST 31/74, path 21, cab 0/2, x0, 6m stable | MAST 74/74, path 74, cab 2/2 c0, x0, 14m stable | MAST 74/74, path 74, cab 2/2 c0, x0, 14m stable |
| A2p_1_n74_s81 | MAST 31/74, path 21, cab 0/2, x0, 8m stable | MAST 74/74, path 74, cab 2/2 c0, x0, 25m stable | MAST 74/74, path 74, cab 2/2 c0, x0, 23m stable |
| A2s2_0_n68_s81 | MAST 25/68, path 20, cab 0/2, x1, 5m stable | MAST 68/68, path 68, cab 2/2 c2, x0, 9m stable | MAST 68/68, path 68, cab 2/2 c2, x0, 10m stable |
| A2s2_1_n68_s81 | MAST 25/68, path 20, cab 0/2, x0, 6m stable | MAST 68/68, path 68, cab 2/2 c2, x0, 12m stable | MAST 68/68, path 68, cab 2/2 c2, x0, 12m stable |
| M0_0_n55_s81 | MAST 55/55, path 55, cab 0/0, x0, 4m stable | MAST 55/55, path 55, cab 0/0 c0, x0, 19m stable | MAST 55/55, path 55, cab 0/0 c0, x0, 19m stable |
| M0_1_n55_s81 | MAST 55/55, path 55, cab 0/0, x0, 2m stable | MAST 55/55, path 55, cab 0/0 c0, x0, 8m stable | MAST 55/55, path 55, cab 0/0 c0, x0, 10m stable |
| M1_0_n52_s81 | MAST 19/52, path 15, cab 0/1, x0, 2m stable | MAST 51/52, path 49, cab 1/1 c0, x0, 6m stable | MAST 51/52, path 49, cab 1/1 c0, x0, 6m stable |
| M1_1_n52_s81 | MAST 43/52, path 5, cab 0/1, x1, 3m stable | MAST 52/52, path 52, cab 1/1 c0, x0, 9m stable | MAST 52/52, path 52, cab 1/1 c0, x0, 10m stable |
| M2p_0_n74_s81 | MAST 30/74, path 17, cab 0/2, x0, 9m stable | MAST 74/74, path 74, cab 2/2 c0, x0, 17m stable | MAST 74/74, path 74, cab 2/2 c0, x0, 16m stable |
| M2p_1_n74_s81 | MAST 31/74, path 21, cab 0/2, x0, 9m stable | MAST 46/74, path 21, cab 0/2 c0, x1, 51m stable | MAST 71/74, path 70, cab 2/2 c0, x0, 27m stable |
| M2s_0_n68_s81 | MAST 25/68, path 20, cab 0/2, x1, 6m stable | MAST 66/68, path 65, cab 2/2 c1, x0, 14m stable | MAST 66/68, path 65, cab 2/2 c1, x0, 13m stable |
| M2s_1_n68_s81 | MAST 25/68, path 20, cab 0/2, x0, 5m stable | MAST 66/68, path 65, cab 2/2 c2, x0, 10m stable | MAST 67/68, path 65, cab 2/2 c2, x1, 10m stable |
| N0_0_n55_s81 | MAST 55/55, path 55, cab 0/0, x0, 3m stable | MAST 55/55, path 55, cab 0/0 c0, x0, 9m stable | MAST 55/55, path 55, cab 0/0 c0, x0, 9m stable |
| N0_1_n55_s81 | MAST 55/55, path 55, cab 0/0, x0, 2m stable | MAST 55/55, path 55, cab 0/0 c0, x0, 8m stable | MAST 55/55, path 55, cab 0/0 c0, x0, 9m stable |

A: | arm | MAST accuracy | right path | behind cabinets | cabinet lines found / certified | mean F1 | extra lines | mean minutes |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| SB | 61.0% | 40.4% | 0.0% | 0 / - of 10 | 0.957 | 3 | 4 |
| X240 | 99.8% | 99.4% | 98.9% | 10 / 5 of 10 | 0.996 | 0 | 11 |
| XS | 99.8% | 99.4% | 98.9% | 10 / 5 of 10 | 0.996 | 0 | 11 |

M: | arm | MAST accuracy | right path | behind cabinets | cabinet lines found / certified | mean F1 | extra lines | mean minutes |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| SB | 56.8% | 41.8% | 0.0% | 0 / - of 10 | 0.944 | 2 | 5 |
| X240 | 93.4% | 87.6% | 77.5% | 8 / 3 of 10 | 0.980 | 1 | 17 |
| XS | 98.6% | 97.4% | 95.3% | 10 / 3 of 10 | 0.987 | 1 | 14 |

all: | arm | MAST accuracy | right path | behind cabinets | cabinet lines found / certified | mean F1 | extra lines | mean minutes |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| SB | 58.9% | 41.1% | 0.0% | 0 / - of 20 | 0.951 | 5 | 5 |
| X240 | 96.6% | 93.5% | 88.2% | 18 / 8 of 20 | 0.988 | 1 | 14 |
| XS | 99.2% | 98.4% | 97.1% | 20 / 8 of 20 | 0.992 | 1 | 12 |

Steps: | arm | lines added by the passes (true / false) | dropped by the decided step (true / false) | extra lines | mean minutes of the first tree |
| --- | ---: | ---: | ---: | ---: |
| SB | 8 / 0 | 0 / 0 | 5 | 2.1 |
| X240 | 28 / 9 | 0 / 1 | 1 | 2.1 |
| XS | 28 / 12 | 0 / 0 | 1 | 2.1 |

Paired sign tests (wins / losses / ties over the evaluations both arms ran; one-sided p for the first arm):
| first arm | second arm | MAST accuracy | p | cabinet lines found | p | right paths | p |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| X240 | SB | 12/0/4 | 0.000244 | 11/0/5 | 0.000488 | 11/0/5 | 0.000488 |
| XS | SB | 12/0/4 | 0.000244 | 12/0/4 | 0.000244 | 12/0/4 | 0.000244 |
| XS | X240 | 2/0/14 | 0.25 | 1/0/15 | 0.5 | 1/0/15 | 0.5 |

Abandoned (a crossing tree; not a network): none
