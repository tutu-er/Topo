| case | SB | X240 | XC |
| --- | --- | --- | --- |
| A2p_0_n74_s81 | MAST 31/74, path 21, cab 0/2, x0, 6m stable | MAST 74/74, path 74, cab 2/2 c0, x0, 14m stable | MAST 74/74, path 74, cab 2/2 c0, x0, 18m stable |
| A2p_0_n74_s82 | MAST 31/74, path 21, cab 0/2, x0, 6m stable | MAST 74/74, path 74, cab 2/2 c2, x0, 15m stable | MAST 74/74, path 74, cab 2/2 c2, x0, 18m stable |
| A2p_0_n74_s83 | MAST 31/74, path 21, cab 0/2, x0, 6m stable | MAST 74/74, path 74, cab 2/2 c0, x0, 13m stable | MAST 74/74, path 74, cab 2/2 c0, x0, 17m stable |
| A2p_1_n74_s81 | MAST 31/74, path 21, cab 0/2, x0, 8m stable | MAST 74/74, path 74, cab 2/2 c0, x0, 25m stable | MAST 74/74, path 74, cab 2/2 c0, x0, 33m stable |
| A2p_1_n74_s82 | MAST 45/74, path 21, cab 0/2, x1, 7m stable | MAST 74/74, path 74, cab 2/2 c1, x0, 13m stable | MAST 74/74, path 74, cab 2/2 c1, x0, 15m stable |
| A2p_1_n74_s83 | MAST 31/74, path 21, cab 0/2, x0, 6m stable | MAST 74/74, path 74, cab 2/2 c0, x0, 18m stable | MAST 74/74, path 74, cab 2/2 c0, x0, 22m stable |
| M2p_0_n74_s81 | MAST 30/74, path 17, cab 0/2, x0, 9m stable | MAST 74/74, path 74, cab 2/2 c0, x0, 17m stable | MAST 74/74, path 74, cab 2/2 c0, x0, 21m stable |
| M2p_0_n74_s82 | MAST 31/74, path 21, cab 0/2, x0, 7m stable | MAST 74/74, path 74, cab 2/2 c1, x0, 15m stable | MAST 74/74, path 74, cab 2/2 c1, x0, 20m stable |
| M2p_0_n74_s83 | MAST 31/74, path 21, cab 0/2, x0, 8m stable | MAST 73/74, path 21, cab 0/2 c0, x2, 21m stable | MAST 73/74, path 21, cab 0/2 c0, x2, 34m stable |
| M2p_1_n74_s81 | MAST 31/74, path 21, cab 0/2, x0, 9m stable | MAST 46/74, path 21, cab 0/2 c0, x1, 51m stable | MAST 46/74, path 21, cab 0/2 c0, x1, 283m stable |
| M2p_1_n74_s82 | MAST 31/74, path 21, cab 0/2, x0, 7m stable | MAST 72/74, path 71, cab 2/2 c0, x0, 15m stable | MAST 72/74, path 71, cab 2/2 c0, x0, 18m stable |
| M2p_1_n74_s83 | MAST 31/74, path 21, cab 0/2, x0, 8m stable | MAST 72/74, path 71, cab 2/2 c0, x0, 26m stable | MAST 72/74, path 71, cab 2/2 c0, x0, 75m stable |

A: | arm | MAST accuracy | right path | behind cabinets | cabinet lines found / certified | mean F1 | extra lines | mean minutes |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| SB | 45.0% | 28.4% | 0.0% | 0 / - of 12 | 0.960 | 1 | 6 |
| X240 | 100.0% | 100.0% | 100.0% | 12 / 3 of 12 | 1.000 | 0 | 17 |
| XC | 100.0% | 100.0% | 100.0% | 12 / 3 of 12 | 1.000 | 0 | 20 |

M: | arm | MAST accuracy | right path | behind cabinets | cabinet lines found / certified | mean F1 | extra lines | mean minutes |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| SB | 41.7% | 27.5% | 0.0% | 0 / - of 12 | 0.947 | 0 | 8 |
| X240 | 92.6% | 74.8% | 64.8% | 8 / 1 of 12 | 0.966 | 3 | 24 |
| XC | 92.6% | 74.8% | 64.8% | 8 / 1 of 12 | 0.966 | 3 | 75 |

all: | arm | MAST accuracy | right path | behind cabinets | cabinet lines found / certified | mean F1 | extra lines | mean minutes |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| SB | 43.4% | 27.9% | 0.0% | 0 / - of 24 | 0.953 | 1 | 7 |
| X240 | 96.3% | 87.4% | 82.4% | 20 / 4 of 24 | 0.983 | 3 | 21 |
| XC | 96.3% | 87.4% | 82.4% | 20 / 4 of 24 | 0.983 | 3 | 48 |

Steps: | arm | lines added by the passes (true / false) | dropped by the decided step (true / false) | extra lines | mean minutes of the first tree |
| --- | ---: | ---: | ---: | ---: |
| SB | 5 / 0 | 0 / 0 | 1 | 2.7 |
| X240 | 21 / 13 | 1 / 0 | 3 | 2.7 |
| XC | 21 / 13 | 1 / 0 | 3 | 3.0 |

Paired sign tests (wins / losses / ties over the evaluations both arms ran; one-sided p for the first arm):
| first arm | second arm | MAST accuracy | p | cabinet lines found | p | right paths | p |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| X240 | SB | 12/0/0 | 0.000244 | 10/0/2 | 0.000977 | 10/0/2 | 0.000977 |
| XC | SB | 12/0/0 | 0.000244 | 10/0/2 | 0.000977 | 10/0/2 | 0.000977 |

Abandoned (a crossing tree; not a network): none
