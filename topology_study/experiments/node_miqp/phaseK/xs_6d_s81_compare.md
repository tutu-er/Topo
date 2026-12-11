| case | SB | X240 | XS |
| --- | --- | --- | --- |
| A1_0_n52_s81 | MAST 19/52, path 15, cab 0/1, x0, 2m stable | MAST 51/52, path 49, cab 1/1 c1, x0, 11m stable | MAST 51/52, path 49, cab 1/1 c1, x0, 12m stable |
| A1_1_n52_s81 | MAST 43/52, path 5, cab 0/1, x1, 2m stable | MAST 52/52, path 52, cab 1/1 c0, x0, 7m stable | MAST 52/52, path 52, cab 1/1 c0, x0, 8m stable |
| A2p_0_n74_s81 | MAST 30/74, path 17, cab 0/2, x0, 5m stable | MAST 74/74, path 74, cab 2/2 c0, x0, 11m stable | MAST 74/74, path 74, cab 2/2 c0, x0, 13m stable |
| A2p_1_n74_s81 | MAST 31/74, path 21, cab 0/2, x0, 7m stable | MAST 74/74, path 74, cab 2/2 c0, x0, 19m stable | MAST 74/74, path 74, cab 2/2 c0, x0, 20m stable |
| A2s2_0_n68_s81 | MAST 25/68, path 20, cab 0/2, x2, 6m stable | MAST 68/68, path 68, cab 2/2 c1, x0, 11m stable | MAST 68/68, path 68, cab 2/2 c1, x0, 12m stable |
| A2s2_1_n68_s81 | MAST 25/68, path 20, cab 0/2, x0, 5m stable | MAST 68/68, path 68, cab 2/2 c1, x0, 11m stable | MAST 68/68, path 68, cab 2/2 c1, x0, 13m stable |
| M0_0_n55_s81 | MAST 52/55, path 49, cab 0/0, x0, 3m stable | MAST 52/55, path 49, cab 0/0 c0, x0, 30m stable | MAST 53/55, path 52, cab 0/0 c0, x0, 31m stable |
| M0_1_n55_s81 | MAST 53/55, path 52, cab 0/0, x0, 2m stable | MAST 55/55, path 55, cab 0/0 c0, x0, 17m stable | MAST 55/55, path 55, cab 0/0 c0, x0, 17m stable |
| M1_0_n52_s81 | MAST 19/52, path 15, cab 0/1, x0, 2m stable | MAST 48/52, path 12, cab 0/1 c0, x1, 8m stable | MAST 48/52, path 12, cab 0/1 c0, x1, 10m stable |
| M1_1_n52_s81 | MAST 42/52, path 5, cab 0/1, x1, 3m stable | MAST 50/52, path 49, cab 1/1 c0, x0, 7m stable | MAST 52/52, path 52, cab 1/1 c0, x0, 8m stable |
| M2p_0_n74_s81 | MAST 30/74, path 17, cab 0/2, x0, 7m stable | MAST 73/74, path 48, cab 1/2 c0, x1, 22m stable | MAST 73/74, path 48, cab 1/2 c0, x1, 23m stable |
| M2p_1_n74_s81 | MAST 31/74, path 21, cab 0/2, x0, 6m stable | MAST 67/74, path 21, cab 0/2 c0, x2, 29m stable | MAST 67/74, path 21, cab 0/2 c0, x2, 30m stable |
| M2s_0_n68_s81 | MAST 29/68, path 20, cab 0/2, x1, 6m stable | MAST 65/68, path 61, cab 2/2 c0, x0, 13m stable | MAST 66/68, path 65, cab 2/2 c0, x0, 15m stable |
| M2s_1_n68_s81 | MAST 25/68, path 20, cab 0/2, x0, 5m stable | MAST 65/68, path 61, cab 2/2 c0, x0, 15m stable | MAST 67/68, path 64, cab 2/2 c0, x0, 17m stable |
| N0_0_n55_s81 | MAST 55/55, path 55, cab 0/0, x0, 2m stable | MAST 55/55, path 55, cab 0/0 c0, x0, 9m stable | MAST 55/55, path 55, cab 0/0 c0, x0, 10m stable |
| N0_1_n55_s81 | MAST 53/55, path 52, cab 0/0, x0, 2m stable | MAST 55/55, path 55, cab 0/0 c0, x0, 13m stable | MAST 55/55, path 55, cab 0/0 c0, x0, 12m stable |

A: | arm | MAST accuracy | right path | behind cabinets | cabinet lines found / certified | mean F1 | extra lines | mean minutes |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| SB | 56.4% | 41.2% | 0.0% | 0 / - of 10 | 0.946 | 3 | 4 |
| X240 | 99.8% | 99.4% | 98.9% | 10 / 3 of 10 | 0.996 | 0 | 11 |
| XS | 99.8% | 99.4% | 98.9% | 10 / 3 of 10 | 0.996 | 0 | 12 |

M: | arm | MAST accuracy | right path | behind cabinets | cabinet lines found / certified | mean F1 | extra lines | mean minutes |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| SB | 56.4% | 40.0% | 0.0% | 0 / - of 10 | 0.928 | 2 | 4 |
| X240 | 95.4% | 71.5% | 54.3% | 6 / 0 of 10 | 0.950 | 4 | 18 |
| XS | 96.6% | 74.1% | 56.9% | 6 / 0 of 10 | 0.963 | 4 | 19 |

all: | arm | MAST accuracy | right path | behind cabinets | cabinet lines found / certified | mean F1 | extra lines | mean minutes |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| SB | 56.4% | 40.6% | 0.0% | 0 / - of 20 | 0.937 | 5 | 4 |
| X240 | 97.6% | 85.4% | 76.6% | 16 / 3 of 20 | 0.973 | 4 | 15 |
| XS | 98.2% | 86.7% | 77.9% | 16 / 3 of 20 | 0.980 | 4 | 16 |

Steps: | arm | lines added by the passes (true / false) | dropped by the decided step (true / false) | extra lines | mean minutes of the first tree |
| --- | ---: | ---: | ---: | ---: |
| SB | 8 / 0 | 2 / 0 | 5 | 1.9 |
| X240 | 35 / 11 | 4 / 0 | 4 | 1.9 |
| XS | 37 / 14 | 0 / 0 | 4 | 2.1 |

Paired sign tests (wins / losses / ties over the evaluations both arms ran; one-sided p for the first arm):
| first arm | second arm | MAST accuracy | p | cabinet lines found | p | right paths | p |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| X240 | SB | 14/0/2 | 6.1e-05 | 10/0/6 | 0.000977 | 12/1/3 | 0.00171 |
| XS | SB | 15/0/1 | 3.05e-05 | 10/0/6 | 0.000977 | 13/1/2 | 0.000916 |
| XS | X240 | 4/0/12 | 0.0625 | 0/0/16 | 1 | 4/0/12 | 0.0625 |

Abandoned (a crossing tree; not a network): none
