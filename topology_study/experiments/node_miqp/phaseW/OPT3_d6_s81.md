| case | OPT-W0 (W0) | D (W1) | OPT (W2) |
| --- | --- | --- | --- |
| A1_0_n52_s81 | MAST 51/52, path 49, cab 1/1 c1, x0, 12m stable | MAST 51/52, path 49, cab 1/1 c1, x0, 12m stable | MAST 51/52, path 49, cab 1/1 c1, x0, 13m stable |
| A1_1_n52_s81 | MAST 52/52, path 52, cab 1/1 c0, x0, 8m stable | MAST 52/52, path 52, cab 1/1 c0, x0, 8m stable | MAST 52/52, path 52, cab 1/1 c0, x0, 8m stable |
| A2p_0_n74_s81 | MAST 74/74, path 74, cab 2/2 c0, x0, 14m stable | MAST 74/74, path 74, cab 2/2 c0, x0, 13m stable | MAST 74/74, path 74, cab 2/2 c0, x0, 15m stable |
| A2p_1_n74_s81 | MAST 74/74, path 74, cab 2/2 c0, x0, 21m stable | MAST 74/74, path 74, cab 2/2 c0, x0, 19m stable | MAST 74/74, path 74, cab 2/2 c0, x0, 22m stable |
| A2s2_0_n68_s81 | MAST 68/68, path 68, cab 2/2 c1, x0, 13m stable | MAST 68/68, path 68, cab 2/2 c1, x0, 13m stable | MAST 68/68, path 68, cab 2/2 c1, x0, 14m stable |
| A2s2_1_n68_s81 | MAST 68/68, path 68, cab 2/2 c1, x0, 13m stable | MAST 68/68, path 68, cab 2/2 c1, x0, 12m stable | MAST 68/68, path 68, cab 2/2 c1, x0, 14m stable |
| M0_0_n55_s81 | MAST 55/55, path 55, cab 0/0 c0, x0, 33m stable | MAST 55/55, path 55, cab 0/0 c0, x0, 30m stable | MAST 55/55, path 55, cab 0/0 c0, x0, 32m stable |
| M0_1_n55_s81 | MAST 46/55, path 41, cab 0/0 c0, x1, 16m stable | MAST 55/55, path 55, cab 0/0 c0, x0, 18m stable | MAST 55/55, path 55, cab 0/0 c0, x0, 21m stable |
| M1_0_n52_s81 | MAST 48/52, path 12, cab 0/1 c0, x1, 11m stable | MAST 48/52, path 12, cab 0/1 c0, x1, 10m stable | MAST 48/52, path 12, cab 0/1 c0, x1, 11m stable |
| M1_1_n52_s81 | MAST 52/52, path 52, cab 1/1 c0, x0, 8m stable | MAST 52/52, path 52, cab 1/1 c0, x0, 8m stable | MAST 49/52, path 12, cab 0/1 c0, x1, 9m stable |
| M2p_0_n74_s81 | MAST 73/74, path 48, cab 1/2 c0, x1, 25m stable | MAST 73/74, path 48, cab 1/2 c0, x1, 23m stable | MAST 73/74, path 48, cab 1/2 c0, x1, 25m stable |
| M2p_1_n74_s81 | MAST 67/74, path 21, cab 0/2 c0, x2, 33m stable | MAST 67/74, path 21, cab 0/2 c0, x2, 30m stable | MAST 67/74, path 21, cab 0/2 c0, x2, 32m stable |
| M2s_0_n68_s81 | MAST 66/68, path 65, cab 2/2 c0, x0, 17m stable | MAST 66/68, path 65, cab 2/2 c0, x0, 15m stable | MAST 66/68, path 65, cab 2/2 c0, x0, 17m stable |
| M2s_1_n68_s81 | MAST 68/68, path 68, cab 2/2 c1, x0, 18m stable | MAST 67/68, path 64, cab 2/2 c0, x0, 17m stable | MAST 67/68, path 64, cab 2/2 c0, x0, 19m stable |
| N0_0_n55_s81 | MAST 55/55, path 55, cab 0/0 c0, x0, 10m stable | MAST 55/55, path 55, cab 0/0 c0, x0, 10m stable | MAST 55/55, path 55, cab 0/0 c0, x0, 10m stable |
| N0_1_n55_s81 | MAST 46/55, path 41, cab 0/0 c0, x1, 11m stable | MAST 55/55, path 55, cab 0/0 c0, x0, 15m stable | MAST 55/55, path 55, cab 0/0 c0, x0, 16m stable |

A: | arm | MAST accuracy | right path | behind cabinets | cabinet lines found / certified | mean F1 | extra lines | mean minutes |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| OPT-W0 (W0) | 98.0% | 96.6% | 98.9% | 10 / 3 of 10 | 0.993 | 1 | 13 |
| D (W1) | 99.8% | 99.4% | 98.9% | 10 / 3 of 10 | 0.996 | 0 | 13 |
| OPT (W2) | 99.8% | 99.4% | 98.9% | 10 / 3 of 10 | 0.996 | 0 | 14 |

M: | arm | MAST accuracy | right path | behind cabinets | cabinet lines found / certified | mean F1 | extra lines | mean minutes |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| OPT-W0 (W0) | 95.4% | 72.7% | 58.3% | 6 / 1 of 10 | 0.965 | 5 | 20 |
| D (W1) | 97.0% | 74.7% | 56.9% | 6 / 0 of 10 | 0.966 | 4 | 19 |
| OPT (W2) | 96.4% | 66.7% | 43.5% | 5 / 0 of 10 | 0.955 | 5 | 21 |

all: | arm | MAST accuracy | right path | behind cabinets | cabinet lines found / certified | mean F1 | extra lines | mean minutes |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| OPT-W0 (W0) | 96.7% | 84.6% | 78.6% | 16 / 4 of 20 | 0.979 | 6 | 17 |
| D (W1) | 98.4% | 87.0% | 77.9% | 16 / 3 of 20 | 0.981 | 4 | 16 |
| OPT (W2) | 98.1% | 83.0% | 71.2% | 15 / 3 of 20 | 0.976 | 5 | 17 |

Steps: | arm | lines added by the passes (true / false) | dropped by the decided step (true / false) | extra lines | mean minutes of the first tree |
| --- | ---: | ---: | ---: | ---: |
| OPT-W0 (W0) | 37 / 14 | 0 / 0 | 6 | 2.1 |
| D (W1) | 35 / 11 | 0 / 0 | 4 | 2.0 |
| OPT (W2) | 32 / 11 | 0 / 0 | 5 | 2.1 |

Paired sign tests (wins / losses / ties over the evaluations both arms ran; one-sided p for the first arm):
| first arm | second arm | MAST accuracy | p | cabinet lines found | p | right paths | p |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| OPT-W0 (W0) | OPT (W2) | 2/2/12 | 0.688 | 1/0/15 | 0.5 | 2/2/12 | 0.688 |
| D (W1) | OPT-W0 (W0) | 2/1/13 | 0.5 | 0/0/16 | 1 | 2/1/13 | 0.5 |
| D (W1) | OPT (W2) | 1/0/15 | 0.5 | 1/0/15 | 0.5 | 1/0/15 | 0.5 |

Solver: | arm | trees | node MIQPs | proved (status 2) | stopped by the limit (9) | stopped with gap >= m in H units | gap of the stopped in H: median / max | trees with a stopped node MIQP | first tree minutes: mean / max | wide searches miqp / greedy / skipped |
| --- | ---: | ---: | ---: | ---: | ---: | --- | ---: | --- | --- |
| OPT-W0 (W0) | 16 | 590 | 582 (98.6%) | 8 | 8 | 68 / 226 | 5 | 2.1 / 2.7 | 78 / 0 / 0 |
| D (W1) | 16 | 604 | 596 (98.7%) | 8 | 7 | 68 / 184 | 4 | 2.0 / 2.7 | 74 / 0 / 0 |
| OPT (W2) | 16 | 611 | 603 (98.7%) | 8 | 8 | 68 / 226 | 5 | 2.1 / 2.7 | 72 / 0 / 0 |

MAST accuracy by whether every node MIQP proved (wins / losses / ties of the first arm; 'proved' = no node MIQP stopped by its limit in either arm on that case):
| first arm | second arm | all proved | a stopped node MIQP in either arm |
| --- | --- | ---: | ---: |
| D (W1) | OPT-W0 (W0) | 2/1/8 | 0/0/5 |
| OPT (W2) | OPT-W0 (W0) | 2/1/7 | 0/1/5 |
| OPT (W2) | D (W1) | 0/0/11 | 0/1/4 |

Abandoned (a crossing tree; not a network): none
