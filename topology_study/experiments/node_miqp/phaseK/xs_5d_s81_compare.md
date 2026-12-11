| case | SB | X240 | XS |
| --- | --- | --- | --- |
| A1_0_n52_s81 | MAST 19/52, path 15, cab 0/1, x0, 2m stable | MAST 49/52, path 46, cab 1/1 c0, x0, 6m stable | MAST 49/52, path 46, cab 1/1 c0, x0, 6m stable |
| A1_1_n52_s81 | MAST 43/52, path 5, cab 0/1, x1, 3m stable | MAST 50/52, path 49, cab 1/1 c0, x0, 8m stable | MAST 52/52, path 52, cab 1/1 c1, x0, 9m stable |
| A2p_0_n74_s81 | MAST 30/74, path 17, cab 0/2, x0, 7m stable | MAST 73/74, path 48, cab 1/2 c0, x1, 21m stable | MAST 73/74, path 48, cab 1/2 c0, x1, 21m stable |
| A2p_1_n74_s81 | MAST 29/74, path 18, cab 0/2, x0, 7m stable | MAST 66/74, path 18, cab 0/2 c0, x2, 18m stable | MAST 68/74, path 21, cab 0/2 c0, x2, 18m stable |
| A2s2_0_n68_s81 | MAST 25/68, path 20, cab 0/2, x0, 6m stable | MAST 66/68, path 61, cab 2/2 c1, x1, 12m stable | MAST 66/68, path 61, cab 2/2 c1, x1, 13m stable |
| A2s2_1_n68_s81 | MAST 25/68, path 20, cab 0/2, x0, 5m stable | MAST 68/68, path 68, cab 2/2 c1, x0, 11m stable | MAST 68/68, path 68, cab 2/2 c1, x0, 13m stable |
| M0_0_n55_s81 | MAST 52/55, path 49, cab 0/0, x0, 3m stable | MAST 52/55, path 49, cab 0/0 c0, x0, 44m stable | MAST 53/55, path 52, cab 0/0 c0, x0, 47m stable |
| M0_1_n55_s81 | MAST 49/55, path 36, cab 0/0, x2, 4m stable | MAST 54/55, path 52, cab 0/0 c0, x0, 40m stable | MAST 55/55, path 55, cab 0/0 c0, x0, 33m stable |
| M1_0_n52_s81 | MAST 17/52, path 12, cab 0/1, x0, 2m stable | MAST 43/52, path 12, cab 0/1 c0, x1, 19m stable | MAST 46/52, path 12, cab 0/1 c0, x1, 12m stable |
| M1_1_n52_s81 | MAST 17/52, path 12, cab 0/1, x0, 2m stable | MAST 50/52, path 49, cab 1/1 c0, x0, 11m stable | MAST 52/52, path 52, cab 1/1 c0, x0, 12m stable |
| M2p_0_n74_s81 | MAST 29/74, path 14, cab 0/2, x0, 8m stable | MAST 73/74, path 48, cab 1/2 c0, x1, 19m stable | MAST 73/74, path 48, cab 1/2 c0, x1, 19m stable |
| M2p_1_n74_s81 | MAST 31/74, path 21, cab 0/2, x0, 9m stable | MAST 48/74, path 21, cab 0/2 c0, x1, 82m stable | MAST 68/74, path 21, cab 0/2 c0, x3, 33m stable |
| M2s_0_n68_s81 | MAST 25/68, path 16, cab 0/2, x1, 7m stable | MAST 64/68, path 32, cab 1/2 c0, x1, 62m stable | MAST 64/68, path 32, cab 1/2 c0, x1, 33m stable |
| M2s_1_n68_s81 | MAST 25/68, path 20, cab 0/2, x0, 5m stable | MAST 65/68, path 61, cab 2/2 c0, x0, 16m stable | MAST 67/68, path 64, cab 2/2 c0, x0, 17m stable |
| N0_0_n55_s81 | MAST 55/55, path 55, cab 0/0, x0, 3m stable | MAST 55/55, path 55, cab 0/0 c0, x0, 19m stable | MAST 55/55, path 55, cab 0/0 c0, x0, 20m stable |
| N0_1_n55_s81 | MAST 53/55, path 52, cab 0/0, x0, 3m stable | MAST 55/55, path 55, cab 0/0 c0, x0, 17m stable | MAST 55/55, path 55, cab 0/0 c0, x0, 18m stable |

A: | arm | MAST accuracy | right path | behind cabinets | cabinet lines found / certified | mean F1 | extra lines | mean minutes |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| SB | 56.0% | 40.6% | 0.0% | 0 / - of 10 | 0.947 | 1 | 5 |
| X240 | 96.8% | 80.3% | 68.1% | 7 / 2 of 10 | 0.963 | 4 | 14 |
| XS | 97.6% | 81.5% | 68.1% | 7 / 3 of 10 | 0.969 | 4 | 15 |

M: | arm | MAST accuracy | right path | behind cabinets | cabinet lines found / certified | mean F1 | extra lines | mean minutes |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| SB | 49.2% | 36.1% | 0.0% | 0 / - of 10 | 0.893 | 3 | 5 |
| X240 | 90.2% | 65.1% | 43.8% | 5 / 0 of 10 | 0.940 | 4 | 37 |
| XS | 96.0% | 67.5% | 44.9% | 5 / 0 of 10 | 0.946 | 6 | 26 |

all: | arm | MAST accuracy | right path | behind cabinets | cabinet lines found / certified | mean F1 | extra lines | mean minutes |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| SB | 52.6% | 38.4% | 0.0% | 0 / - of 20 | 0.920 | 4 | 5 |
| X240 | 93.5% | 72.7% | 56.0% | 12 / 2 of 20 | 0.951 | 8 | 25 |
| XS | 96.8% | 74.5% | 56.5% | 12 / 3 of 20 | 0.958 | 10 | 20 |

Steps: | arm | lines added by the passes (true / false) | dropped by the decided step (true / false) | extra lines | mean minutes of the first tree |
| --- | ---: | ---: | ---: | ---: |
| SB | 11 / 1 | 3 / 0 | 4 | 2.0 |
| X240 | 40 / 20 | 6 / 0 | 8 | 2.0 |
| XS | 41 / 28 | 0 / 0 | 10 | 2.1 |

Paired sign tests (wins / losses / ties over the evaluations both arms ran; one-sided p for the first arm):
| first arm | second arm | MAST accuracy | p | cabinet lines found | p | right paths | p |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| X240 | SB | 14/0/2 | 6.1e-05 | 9/0/7 | 0.00195 | 11/0/5 | 0.000488 |
| XS | SB | 15/0/1 | 3.05e-05 | 9/0/7 | 0.00195 | 13/0/3 | 0.000122 |
| XS | X240 | 8/0/8 | 0.00391 | 0/0/16 | 1 | 6/0/10 | 0.0156 |

Abandoned (a crossing tree; not a network): none
