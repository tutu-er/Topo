| case | SB | X240 | XC |
| --- | --- | --- | --- |
| A2p_0_n74_s81 | MAST 31/74, path 21, cab 0/2, x0, 8m stable | MAST 74/74, path 74, cab 2/2 c0, x0, 14m stable | MAST 74/74, path 74, cab 2/2 c0, x0, 15m stable |
| A2p_0_n74_s82 | MAST 31/74, path 21, cab 0/2, x0, 6m stable | MAST 74/74, path 74, cab 2/2 c2, x0, 12m stable | MAST 74/74, path 74, cab 2/2 c2, x0, 13m stable |
| A2p_0_n74_s83 | MAST 31/74, path 21, cab 0/2, x0, 8m stable | MAST 74/74, path 74, cab 2/2 c0, x0, 13m stable | MAST 74/74, path 74, cab 2/2 c0, x0, 14m stable |
| A2p_1_n74_s81 | MAST 31/74, path 21, cab 0/2, x0, 8m stable | MAST 74/74, path 74, cab 2/2 c0, x0, 19m stable | MAST 74/74, path 74, cab 2/2 c0, x0, 30m stable |
| A2p_1_n74_s82 | MAST 31/74, path 21, cab 0/2, x0, 8m stable | MAST 74/74, path 74, cab 2/2 c1, x0, 13m stable | MAST 74/74, path 74, cab 2/2 c1, x0, 13m stable |
| A2p_1_n74_s83 | MAST 31/74, path 21, cab 0/2, x0, 8m stable | MAST 71/74, path 21, cab 0/2 c0, x2, 16m stable | MAST 71/74, path 21, cab 0/2 c0, x2, 16m stable |
| M2p_0_n74_s81 | MAST 30/74, path 17, cab 0/2, x0, 9m stable | MAST 74/74, path 74, cab 2/2 c0, x0, 16m stable | MAST 74/74, path 74, cab 2/2 c0, x0, 17m stable |
| M2p_0_n74_s82 | MAST 31/74, path 21, cab 0/2, x0, 7m stable | MAST 74/74, path 74, cab 2/2 c1, x0, 15m stable | MAST 74/74, path 74, cab 2/2 c1, x0, 16m stable |
| M2p_0_n74_s83 | MAST 31/74, path 21, cab 0/2, x0, 10m stable | MAST 72/74, path 21, cab 0/2 c0, x3, 17m stable | MAST 72/74, path 21, cab 0/2 c0, x3, 18m stable |
| M2p_1_n74_s81 | MAST 31/74, path 21, cab 0/2, x0, 9m stable | MAST 68/74, path 43, cab 1/2 c0, x2, 24m stable | MAST 68/74, path 43, cab 1/2 c0, x2, 80m stable |
| M2p_1_n74_s82 | MAST 31/74, path 21, cab 0/2, x0, 6m stable | MAST 72/74, path 71, cab 2/2 c0, x0, 14m stable | MAST 72/74, path 71, cab 2/2 c0, x0, 17m stable |
| M2p_1_n74_s83 | MAST 31/74, path 17, cab 0/2, x1, 9m stable | MAST 72/74, path 71, cab 2/2 c0, x0, 29m stable | MAST 72/74, path 71, cab 2/2 c0, x0, 77m stable |

A: | arm | MAST accuracy | right path | behind cabinets | cabinet lines found / certified | mean F1 | extra lines | mean minutes |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| SB | 41.9% | 28.4% | 0.0% | 0 / - of 12 | 0.960 | 0 | 8 |
| X240 | 99.3% | 88.1% | 83.3% | 10 / 3 of 12 | 0.985 | 2 | 15 |
| XC | 99.3% | 88.1% | 83.3% | 10 / 3 of 12 | 0.985 | 2 | 17 |

M: | arm | MAST accuracy | right path | behind cabinets | cabinet lines found / certified | mean F1 | extra lines | mean minutes |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| SB | 41.7% | 26.6% | 0.0% | 0 / - of 12 | 0.940 | 1 | 8 |
| X240 | 97.3% | 79.7% | 71.7% | 9 / 1 of 12 | 0.961 | 5 | 19 |
| XC | 97.3% | 79.7% | 71.7% | 9 / 1 of 12 | 0.961 | 5 | 37 |

all: | arm | MAST accuracy | right path | behind cabinets | cabinet lines found / certified | mean F1 | extra lines | mean minutes |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| SB | 41.8% | 27.5% | 0.0% | 0 / - of 24 | 0.950 | 1 | 8 |
| X240 | 98.3% | 83.9% | 77.5% | 19 / 4 of 24 | 0.973 | 7 | 17 |
| XC | 98.3% | 83.9% | 77.5% | 19 / 4 of 24 | 0.973 | 7 | 27 |

Steps: | arm | lines added by the passes (true / false) | dropped by the decided step (true / false) | extra lines | mean minutes of the first tree |
| --- | ---: | ---: | ---: | ---: |
| SB | 4 / 0 | 0 / 0 | 1 | 2.7 |
| X240 | 21 / 17 | 2 / 1 | 7 | 2.7 |
| XC | 22 / 15 | 2 / 1 | 7 | 2.7 |

Paired sign tests (wins / losses / ties over the evaluations both arms ran; one-sided p for the first arm):
| first arm | second arm | MAST accuracy | p | cabinet lines found | p | right paths | p |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| X240 | SB | 12/0/0 | 0.000244 | 10/0/2 | 0.000977 | 10/0/2 | 0.000977 |
| XC | SB | 12/0/0 | 0.000244 | 10/0/2 | 0.000977 | 10/0/2 | 0.000977 |

Abandoned (a crossing tree; not a network): none
