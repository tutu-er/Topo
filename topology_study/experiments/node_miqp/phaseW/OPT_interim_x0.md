# OPT vs D at 8 + 0 (arm_compare.py; D = the W pilot's W1 chain)

| case | W1 | W2_OPT |
| --- | --- | --- |
| A1_0_n52_s81 | MAST 51/52, path 49, cab 1/1 c1, x0, 6m stable | MAST 51/52, path 49, cab 1/1 c1, x0, 5m stable |
| A1_1_n52_s81 | MAST 52/52, path 52, cab 1/1 c0, x0, 6m stable | MAST 52/52, path 52, cab 1/1 c0, x0, 6m stable |
| A2p_0_n74_s81 | MAST 74/74, path 74, cab 2/2 c0, x0, 17m stable | MAST 74/74, path 74, cab 2/2 c0, x0, 16m stable |
| A2p_1_n74_s81 | MAST 74/74, path 74, cab 2/2 c0, x0, 31m stable | MAST 74/74, path 74, cab 2/2 c0, x0, 28m stable |
| A2s2_0_n68_s81 | MAST 68/68, path 68, cab 2/2 c2, x0, 11m stable | MAST 68/68, path 68, cab 2/2 c2, x0, 10m stable |
| A2s2_1_n68_s81 | MAST 68/68, path 68, cab 2/2 c2, x0, 14m stable | MAST 68/68, path 68, cab 2/2 c2, x0, 12m stable |
| M0_0_n55_s81 | MAST 55/55, path 55, cab 0/0 c0, x0, 22m stable | MAST 55/55, path 55, cab 0/0 c0, x0, 20m stable |
| M0_1_n55_s81 | MAST 55/55, path 55, cab 0/0 c0, x0, 9m stable | MAST 55/55, path 55, cab 0/0 c0, x0, 9m stable |
| M1_0_n52_s81 | MAST 51/52, path 49, cab 1/1 c0, x0, 7m stable | MAST 51/52, path 49, cab 1/1 c0, x0, 6m stable |
| M1_1_n52_s81 | MAST 52/52, path 52, cab 1/1 c0, x0, 11m stable | MAST 52/52, path 52, cab 1/1 c0, x0, 10m stable |
| M2p_0_n74_s81 | MAST 74/74, path 74, cab 2/2 c0, x0, 19m stable | MAST 74/74, path 74, cab 2/2 c0, x0, 19m stable |
| M2p_1_n74_s81 | MAST 48/74, path 21, cab 0/2 c0, x1, 52m stable | MAST 48/74, path 21, cab 0/2 c0, x1, 50m stable |
| M2s_0_n68_s81 | MAST 66/68, path 65, cab 2/2 c1, x0, 16m stable | MAST 66/68, path 65, cab 2/2 c1, x0, 15m stable |
| M2s_1_n68_s81 | MAST 67/68, path 65, cab 2/2 c2, x1, 12m stable | MAST 67/68, path 65, cab 2/2 c2, x1, 11m stable |
| N0_0_n55_s81 | MAST 55/55, path 55, cab 0/0 c0, x0, 9m stable | MAST 55/55, path 55, cab 0/0 c0, x0, 8m stable |
| N0_1_n55_s81 | MAST 55/55, path 55, cab 0/0 c0, x0, 9m stable | MAST 55/55, path 55, cab 0/0 c0, x0, 8m stable |

A: | arm | MAST accuracy | right path | behind cabinets | cabinet lines found / certified | mean F1 | extra lines | mean minutes |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| W1 | 99.8% | 99.4% | 98.9% | 10 / 5 of 10 | 0.996 | 0 | 13 |
| W2_OPT | 99.8% | 99.4% | 98.9% | 10 / 5 of 10 | 0.996 | 0 | 12 |

M: | arm | MAST accuracy | right path | behind cabinets | cabinet lines found / certified | mean F1 | extra lines | mean minutes |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| W1 | 94.0% | 87.6% | 77.5% | 8 / 3 of 10 | 0.980 | 2 | 19 |
| W2_OPT | 94.0% | 87.6% | 77.5% | 8 / 3 of 10 | 0.980 | 2 | 17 |

all: | arm | MAST accuracy | right path | behind cabinets | cabinet lines found / certified | mean F1 | extra lines | mean minutes |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| W1 | 96.9% | 93.5% | 88.2% | 18 / 8 of 20 | 0.988 | 2 | 16 |
| W2_OPT | 96.9% | 93.5% | 88.2% | 18 / 8 of 20 | 0.988 | 2 | 15 |

Steps: | arm | lines added by the passes (true / false) | dropped by the decided step (true / false) | extra lines | mean minutes of the first tree |
| --- | ---: | ---: | ---: | ---: |
| W1 | 28 / 9 | 0 / 0 | 2 | 2.2 |
| W2_OPT | 28 / 8 | 0 / 0 | 2 | 2.1 |

Paired sign tests (wins / losses / ties over the evaluations both arms ran; one-sided p for the first arm):
| first arm | second arm | MAST accuracy | p | cabinet lines found | p | right paths | p |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |

Abandoned (a crossing tree; not a network): none

# OPT vs D at 6 + 0

| case | W1 | W2_OPT |
| --- | --- | --- |
| A1_0_n52_s81 | MAST 51/52, path 49, cab 1/1 c1, x0, 12m stable | MAST 51/52, path 49, cab 1/1 c1, x0, 13m stable |
| A1_1_n52_s81 | MAST 52/52, path 52, cab 1/1 c0, x0, 8m stable | MAST 52/52, path 52, cab 1/1 c0, x0, 8m stable |
| A2p_0_n74_s81 | MAST 74/74, path 74, cab 2/2 c0, x0, 13m stable | MAST 74/74, path 74, cab 2/2 c0, x0, 15m stable |
| A2p_1_n74_s81 | MAST 74/74, path 74, cab 2/2 c0, x0, 19m stable | MAST 74/74, path 74, cab 2/2 c0, x0, 22m stable |
| A2s2_0_n68_s81 | MAST 68/68, path 68, cab 2/2 c1, x0, 13m stable | MAST 68/68, path 68, cab 2/2 c1, x0, 14m stable |
| A2s2_1_n68_s81 | MAST 68/68, path 68, cab 2/2 c1, x0, 12m stable | MAST 68/68, path 68, cab 2/2 c1, x0, 14m stable |
| M0_0_n55_s81 | MAST 55/55, path 55, cab 0/0 c0, x0, 30m stable | MAST 55/55, path 55, cab 0/0 c0, x0, 32m stable |
| M0_1_n55_s81 | MAST 55/55, path 55, cab 0/0 c0, x0, 18m stable | MAST 55/55, path 55, cab 0/0 c0, x0, 21m stable |
| M1_0_n52_s81 | MAST 48/52, path 12, cab 0/1 c0, x1, 10m stable | MAST 48/52, path 12, cab 0/1 c0, x1, 11m stable |
| M1_1_n52_s81 | MAST 52/52, path 52, cab 1/1 c0, x0, 8m stable | MAST 49/52, path 12, cab 0/1 c0, x1, 9m stable |
| M2p_0_n74_s81 | MAST 73/74, path 48, cab 1/2 c0, x1, 23m stable | MAST 73/74, path 48, cab 1/2 c0, x1, 25m stable |
| M2p_1_n74_s81 | MAST 67/74, path 21, cab 0/2 c0, x2, 30m stable | MAST 67/74, path 21, cab 0/2 c0, x2, 32m stable |
| M2s_0_n68_s81 | MAST 66/68, path 65, cab 2/2 c0, x0, 15m stable | MAST 66/68, path 65, cab 2/2 c0, x0, 17m stable |
| M2s_1_n68_s81 | MAST 67/68, path 64, cab 2/2 c0, x0, 17m stable | MAST 67/68, path 64, cab 2/2 c0, x0, 19m stable |
| N0_0_n55_s81 | MAST 55/55, path 55, cab 0/0 c0, x0, 10m stable | MAST 55/55, path 55, cab 0/0 c0, x0, 10m stable |
| N0_1_n55_s81 | MAST 55/55, path 55, cab 0/0 c0, x0, 15m stable | MAST 55/55, path 55, cab 0/0 c0, x0, 16m stable |

A: | arm | MAST accuracy | right path | behind cabinets | cabinet lines found / certified | mean F1 | extra lines | mean minutes |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| W1 | 99.8% | 99.4% | 98.9% | 10 / 3 of 10 | 0.996 | 0 | 13 |
| W2_OPT | 99.8% | 99.4% | 98.9% | 10 / 3 of 10 | 0.996 | 0 | 14 |

M: | arm | MAST accuracy | right path | behind cabinets | cabinet lines found / certified | mean F1 | extra lines | mean minutes |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| W1 | 97.0% | 74.7% | 56.9% | 6 / 0 of 10 | 0.966 | 4 | 19 |
| W2_OPT | 96.4% | 66.7% | 43.5% | 5 / 0 of 10 | 0.955 | 5 | 21 |

all: | arm | MAST accuracy | right path | behind cabinets | cabinet lines found / certified | mean F1 | extra lines | mean minutes |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| W1 | 98.4% | 87.0% | 77.9% | 16 / 3 of 20 | 0.981 | 4 | 16 |
| W2_OPT | 98.1% | 83.0% | 71.2% | 15 / 3 of 20 | 0.976 | 5 | 17 |

Steps: | arm | lines added by the passes (true / false) | dropped by the decided step (true / false) | extra lines | mean minutes of the first tree |
| --- | ---: | ---: | ---: | ---: |
| W1 | 35 / 11 | 0 / 0 | 4 | 2.0 |
| W2_OPT | 32 / 11 | 0 / 0 | 5 | 2.1 |

Paired sign tests (wins / losses / ties over the evaluations both arms ran; one-sided p for the first arm):
| first arm | second arm | MAST accuracy | p | cabinet lines found | p | right paths | p |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| W1 | W2_OPT | 1/0/15 | 0.5 | 1/0/15 | 0.5 | 1/0/15 | 0.5 |

Abandoned (a crossing tree; not a network): none

# The W pilot's stopped arms at 8 + 0 (exploratory: W0 16 rows, W2 14 rows; ORIG, D's loop)

| case | W0 | W1 | W2 |
| --- | --- | --- | --- |
| A1_0_n52_s81 | MAST 51/52, path 49, cab 1/1 c1, x0, 6m stable | MAST 51/52, path 49, cab 1/1 c1, x0, 6m stable | MAST 51/52, path 49, cab 1/1 c1, x0, 6m stable |
| A1_1_n52_s81 | MAST 52/52, path 52, cab 1/1 c0, x0, 7m stable | MAST 52/52, path 52, cab 1/1 c0, x0, 6m stable | MAST 52/52, path 52, cab 1/1 c0, x0, 7m stable |
| A2p_0_n74_s81 | MAST 74/74, path 74, cab 2/2 c0, x0, 19m stable | MAST 74/74, path 74, cab 2/2 c0, x0, 17m stable | MAST 74/74, path 74, cab 2/2 c0, x0, 20m stable |
| A2p_1_n74_s81 | MAST 74/74, path 74, cab 2/2 c0, x0, 33m stable | MAST 74/74, path 74, cab 2/2 c0, x0, 31m stable | - |
| A2s2_0_n68_s81 | MAST 68/68, path 68, cab 2/2 c2, x0, 14m stable | MAST 68/68, path 68, cab 2/2 c2, x0, 11m stable | MAST 68/68, path 68, cab 2/2 c2, x0, 12m stable |
| A2s2_1_n68_s81 | MAST 68/68, path 68, cab 2/2 c2, x0, 16m stable | MAST 68/68, path 68, cab 2/2 c2, x0, 14m stable | MAST 68/68, path 68, cab 2/2 c2, x0, 15m stable |
| M0_0_n55_s81 | MAST 55/55, path 55, cab 0/0 c0, x0, 23m stable | MAST 55/55, path 55, cab 0/0 c0, x0, 22m stable | MAST 55/55, path 55, cab 0/0 c0, x0, 23m stable |
| M0_1_n55_s81 | MAST 41/55, path 36, cab 0/0 c0, x1, 11m stable | MAST 55/55, path 55, cab 0/0 c0, x0, 9m stable | MAST 55/55, path 55, cab 0/0 c0, x0, 9m stable |
| M1_0_n52_s81 | MAST 51/52, path 49, cab 1/1 c0, x0, 8m stable | MAST 51/52, path 49, cab 1/1 c0, x0, 7m stable | MAST 51/52, path 49, cab 1/1 c0, x0, 7m stable |
| M1_1_n52_s81 | MAST 52/52, path 52, cab 1/1 c0, x0, 12m stable | MAST 52/52, path 52, cab 1/1 c0, x0, 11m stable | MAST 52/52, path 52, cab 1/1 c0, x0, 11m stable |
| M2p_0_n74_s81 | MAST 74/74, path 74, cab 2/2 c0, x0, 23m stable | MAST 74/74, path 74, cab 2/2 c0, x0, 19m stable | MAST 74/74, path 74, cab 2/2 c0, x0, 22m stable |
| M2p_1_n74_s81 | MAST 71/74, path 70, cab 2/2 c0, x0, 35m stable | MAST 48/74, path 21, cab 0/2 c0, x1, 52m stable | - |
| M2s_0_n68_s81 | MAST 66/68, path 65, cab 2/2 c1, x0, 18m stable | MAST 66/68, path 65, cab 2/2 c1, x0, 16m stable | MAST 66/68, path 65, cab 2/2 c1, x0, 18m stable |
| M2s_1_n68_s81 | MAST 67/68, path 65, cab 2/2 c2, x1, 15m stable | MAST 67/68, path 65, cab 2/2 c2, x1, 12m stable | MAST 67/68, path 65, cab 2/2 c2, x1, 14m stable |
| N0_0_n55_s81 | MAST 55/55, path 55, cab 0/0 c0, x0, 11m stable | MAST 55/55, path 55, cab 0/0 c0, x0, 9m stable | MAST 55/55, path 55, cab 0/0 c0, x0, 9m stable |
| N0_1_n55_s81 | MAST 55/55, path 55, cab 0/0 c0, x0, 9m stable | MAST 55/55, path 55, cab 0/0 c0, x0, 9m stable | MAST 55/55, path 55, cab 0/0 c0, x0, 9m stable |

A: | arm | MAST accuracy | right path | behind cabinets | cabinet lines found / certified | mean F1 | extra lines | mean minutes |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| W0 | 99.8% | 99.4% | 98.9% | 10 / 5 of 10 | 0.996 | 0 | 14 |
| W1 | 99.8% | 99.4% | 98.9% | 10 / 5 of 10 | 0.996 | 0 | 13 |
| W2 | 99.8% | 99.3% | 98.7% | 8 / 5 of 8 | 0.996 | 0 | 11 |

M: | arm | MAST accuracy | right path | behind cabinets | cabinet lines found / certified | mean F1 | extra lines | mean minutes |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| W0 | 95.8% | 93.6% | 95.3% | 10 / 3 of 10 | 0.983 | 2 | 18 |
| W1 | 94.0% | 87.6% | 77.5% | 8 / 3 of 10 | 0.980 | 2 | 19 |
| W2 | 99.1% | 97.9% | 96.0% | 8 / 3 of 8 | 0.987 | 1 | 15 |

all: | arm | MAST accuracy | right path | behind cabinets | cabinet lines found / certified | mean F1 | extra lines | mean minutes |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| W0 | 97.8% | 96.5% | 97.1% | 20 / 8 of 20 | 0.990 | 2 | 16 |
| W1 | 96.9% | 93.5% | 88.2% | 18 / 8 of 20 | 0.988 | 2 | 16 |
| W2 | 99.4% | 98.6% | 97.3% | 16 / 8 of 16 | 0.992 | 1 | 13 |

Steps: | arm | lines added by the passes (true / false) | dropped by the decided step (true / false) | extra lines | mean minutes of the first tree |
| --- | ---: | ---: | ---: | ---: |
| W0 | 28 / 12 | 0 / 0 | 2 | 2.3 |
| W1 | 28 / 9 | 0 / 0 | 2 | 2.2 |
| W2 | 24 / 6 | 0 / 0 | 1 | 2.2 |

Paired sign tests (wins / losses / ties over the evaluations both arms ran; one-sided p for the first arm):
| first arm | second arm | MAST accuracy | p | cabinet lines found | p | right paths | p |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| W0 | W1 | 1/1/14 | 0.75 | 1/0/15 | 0.5 | 1/1/14 | 0.75 |
| W2 | W0 | 1/0/13 | 0.5 | 0/0/14 | 1 | 1/0/13 | 0.5 |

Abandoned (a crossing tree; not a network): none
