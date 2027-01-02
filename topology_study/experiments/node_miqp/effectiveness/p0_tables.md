# P0: tables

Made by p0.py from the stored days; 96 development cases, seeds 81 to 86, adopted settings. The text is in P0_REPORT.md.

## 1. Accuracy at four values of the evidence

| cases: setting | days | MAST, % [95%] | misplaced | complete paths, % | behind cabinets, % | F1 | cabinet lines | false lines | exact trees | certified: correct / wrong | less psi, points [95%] | better / worse / equal |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| microgrids: NOORD | 48 | 96.65 [95.37, 97.80] | 100 | 76.2 | 59.7 | 0.960 | 40/60 | 27 | 16 | 11 / 0 | -2.84 [-4.08, -1.76] | 0/27/21 |
| microgrids: psi/4 | 48 | 99.63 [99.32, 99.90] | 11 | 95.1 | 91.5 | 0.995 | 55/60 | 5 | 41 | 29 / 0 | +0.13 [+0.00, +0.31] | 3/0/45 |
| microgrids: psi | 48 | 99.50 [99.18, 99.77] | 15 | 93.7 | 89.2 | 0.993 | 54/60 | 7 | 38 | 30 / 0 | - | - |
| microgrids: 4 psi | 48 | 99.56 [99.30, 99.80] | 13 | 93.8 | 89.2 | 0.993 | 54/60 | 7 | 39 | 32 / 1 | +0.07 [+0.00, +0.21] | 1/0/47 |
| homes: NOORD | 48 | 99.20 [98.56, 99.71] | 24 | 91.7 | 85.6 | 0.989 | 52/60 | 9 | 37 | 27 / 0 | -0.23 [-0.70, +0.09] | 2/4/42 |
| homes: psi/4 | 48 | 99.70 [99.44, 99.90] | 9 | 96.9 | 94.4 | 0.996 | 57/60 | 3 | 42 | 35 / 0 | +0.27 [+0.00, +0.76] | 3/0/45 |
| homes: psi | 48 | 99.43 [98.87, 99.86] | 17 | 94.4 | 89.9 | 0.993 | 54/60 | 6 | 40 | 33 / 0 | - | - |
| homes: 4 psi | 48 | 99.46 [99.04, 99.83] | 16 | 96.1 | 93.1 | 0.995 | 56/60 | 4 | 40 | 29 / 0 | +0.03 [-0.20, +0.29] | 2/1/45 |
| all: NOORD | 96 | 97.93 [97.06, 98.69] | 124 | 84.0 | 72.6 | 0.975 | 92/120 | 36 | 53 | 38 / 0 | -1.54 [-2.24, -0.92] | 2/31/63 |
| all: psi/4 | 96 | 99.67 [99.41, 99.88] | 20 | 96.0 | 93.0 | 0.995 | 112/120 | 8 | 83 | 64 / 0 | +0.20 [+0.03, +0.46] | 6/0/90 |
| all: psi | 96 | 99.46 [99.11, 99.77] | 32 | 94.0 | 89.5 | 0.993 | 108/120 | 13 | 78 | 63 / 0 | - | - |
| all: 4 psi | 96 | 99.51 [99.21, 99.78] | 29 | 94.9 | 91.1 | 0.994 | 110/120 | 11 | 79 | 61 / 1 | +0.05 [+0.00, +0.15] | 3/1/92 |

## 2. What was bought

| cases: setting | settled, CNY a day | median | delivered, kWh | orders | customers | hours | hours at ≥ 99% of the cap, % | ≥ 95% | mean share of the cap, % | CNY a kWh | CNY for one more customer placed right than NOORD [95%] |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| microgrids: psi/4 | 467 | 483 | 213 | 66 | 19.0 | 19.0 | 53 | 80 | 91 | 2.20 | 252 [178, 389] |
| microgrids: psi | 560 | 571 | 247 | 78 | 20.6 | 21.5 | 57 | 84 | 94 | 2.27 | 316 [224, 502] |
| microgrids: 4 psi | 609 | 608 | 258 | 84 | 22.0 | 22.5 | 59 | 85 | 94 | 2.36 | 336 [234, 544] |
| homes: psi/4 | 385 | 274 | 114 | 156 | 17.3 | 20.8 | 15 | 21 | 43 | 3.39 | 1234 [633, 6293] |
| homes: psi | 589 | 591 | 163 | 217 | 20.5 | 23.5 | 24 | 32 | 56 | 3.62 | gain not shown |
| homes: 4 psi | 724 | 743 | 193 | 261 | 22.3 | 23.7 | 31 | 41 | 67 | 3.75 | gain not shown |
| all: psi/4 | 426 | 386 | 163 | 111 | 18.1 | 19.9 | 33 | 49 | 66 | 2.61 | 394 [291, 596] |
| all: psi | 575 | 582 | 205 | 148 | 20.5 | 22.5 | 40 | 57 | 74 | 2.81 | 600 [432, 942] |
| all: 4 psi | 667 | 628 | 225 | 172 | 22.2 | 23.1 | 44 | 62 | 80 | 2.96 | 674 [474, 1100] |

From one setting to the next (all cases of the set together):

| step | settled, CNY a day | customers placed right | CNY for each |
|---|---:|---:|---:|
| microgrids: NOORD to psi/4 | +467 | +89 | 252 |
| microgrids: psi/4 to psi | +93 | -4 | - |
| microgrids: psi to 4 psi | +50 | +2 | 1,191 |
| homes: NOORD to psi/4 | +385 | +15 | 1,234 |
| homes: psi/4 to psi | +204 | -8 | - |
| homes: psi to 4 psi | +134 | +1 | 6,443 |
| all: NOORD to psi/4 | +426 | +104 | 394 |
| all: psi/4 to psi | +148 | -12 | - |
| all: psi to 4 psi | +92 | +3 | 2,941 |

Was any of it too much? The first columns are known only afterwards, those on the start's errors only with the truth; the last is known in the hour itself.

| cases: setting | money after the day's last new leader, % | days without a new leader | their CNY a day | cases whose start is exact | their CNY a day | CNY a day, other cases | money in hours whose weights sum to less than 1, % |
|---|---:|---:|---:|---:|---:|---:|---:|
| microgrids: psi/4 | 63 | 9 | 386 | 6 | 380 | 480 | 21 |
| microgrids: psi | 67 | 9 | 536 | 6 | 556 | 560 | 26 |
| microgrids: 4 psi | 67 | 9 | 618 | 6 | 641 | 605 | 31 |
| homes: psi/4 | 80 | 38 | 334 | 26 | 237 | 561 | 8 |
| homes: psi | 86 | 39 | 550 | 26 | 426 | 783 | 16 |
| homes: 4 psi | 89 | 39 | 706 | 26 | 608 | 860 | 18 |
| all: psi/4 | 71 | 47 | 344 | 32 | 264 | 508 | 15 |
| all: psi | 77 | 48 | 547 | 32 | 450 | 637 | 21 |
| all: 4 psi | 79 | 48 | 690 | 32 | 614 | 693 | 24 |

## 3. Questions and evidence over the day

| cases: setting | open questions, hour 0 | 6 | 12 | 18 | 23 | sum of weights, hour 0 | 12 | 23 | new leaders a day | planned gain, H a day | gap change expected | seen | seen / expected | counted up to the need and with kappa: expected | seen | seen / expected | money spent before noon, % |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| microgrids: NOORD | 12.7 | 11.4 | 10.1 | 9.0 | 8.0 | 5.87 | 5.42 | 4.58 | 0.38 | - | - | - | - | - | - | - | - |
| microgrids: psi/4 | 12.7 | 6.3 | 3.4 | 2.2 | 2.0 | 5.85 | 1.93 | 0.87 | 2.29 | 52.2 | 163.0 | 11.3 | 0.07 | 27.9 | 2.0 | 0.07 | 69 |
| microgrids: psi | 12.7 | 6.2 | 3.4 | 2.5 | 2.1 | 5.87 | 1.68 | 1.13 | 2.23 | 51.2 | 162.1 | 11.1 | 0.07 | 27.6 | 2.2 | 0.08 | 62 |
| microgrids: 4 psi | 12.7 | 6.3 | 3.2 | 2.4 | 2.2 | 5.85 | 1.62 | 1.12 | 2.31 | 52.1 | 161.0 | 11.0 | 0.07 | 27.8 | 2.1 | 0.08 | 57 |
| microgrids: RAND-H | 12.7 | 9.6 | 8.2 | 6.8 | 5.5 | 5.86 | 4.90 | 3.35 | 1.14 | - | 70.9 | 5.9 | 0.08 | 21.8 | 0.4 | 0.02 | 61 |
| microgrids: EXC | 12.7 | 10.1 | 8.6 | 6.9 | 5.8 | 5.87 | 5.28 | 3.61 | 1.15 | - | 55.7 | 4.2 | 0.08 | 22.1 | -0.5 | -0.02 | 62 |
| homes: NOORD | 6.4 | 5.5 | 5.0 | 4.2 | 3.9 | 2.68 | 2.35 | 1.83 | 0.08 | - | - | - | - | - | - | - | - |
| homes: psi/4 | 6.4 | 4.6 | 4.2 | 3.5 | 3.0 | 2.67 | 2.02 | 1.39 | 0.27 | 4.7 | 8.9 | 4.9 | 0.55 | 5.9 | 2.8 | 0.48 | 70 |
| homes: psi | 6.4 | 4.6 | 4.2 | 3.5 | 3.0 | 2.67 | 2.06 | 1.41 | 0.25 | 5.0 | 9.3 | 5.8 | 0.62 | 6.2 | 3.4 | 0.55 | 64 |
| homes: 4 psi | 6.4 | 4.6 | 4.2 | 3.5 | 3.1 | 2.67 | 2.02 | 1.49 | 0.25 | 5.0 | 9.5 | 5.2 | 0.55 | 6.3 | 3.0 | 0.47 | 60 |
| homes: RAND-H | 6.4 | 5.0 | 4.6 | 3.9 | 3.5 | 2.67 | 2.21 | 1.73 | 0.13 | - | 5.1 | 4.4 | 0.87 | 3.6 | 2.5 | 0.71 | 63 |
| homes: EXC | 6.4 | 5.1 | 4.7 | 4.0 | 3.7 | 2.67 | 2.22 | 1.80 | 0.06 | - | 4.9 | 4.6 | 0.94 | 3.6 | 2.8 | 0.78 | 64 |
| all: NOORD | 9.5 | 8.4 | 7.6 | 6.6 | 5.9 | 4.28 | 3.88 | 3.20 | 0.23 | - | - | - | - | - | - | - | - |
| all: psi/4 | 9.5 | 5.4 | 3.8 | 2.9 | 2.5 | 4.26 | 1.97 | 1.13 | 1.28 | 28.5 | 86.0 | 8.1 | 0.09 | 16.9 | 2.4 | 0.14 | 70 |
| all: psi | 9.5 | 5.4 | 3.8 | 3.0 | 2.6 | 4.27 | 1.87 | 1.27 | 1.24 | 28.1 | 85.7 | 8.4 | 0.10 | 16.9 | 2.8 | 0.17 | 63 |
| all: 4 psi | 9.5 | 5.4 | 3.7 | 2.9 | 2.6 | 4.26 | 1.82 | 1.31 | 1.28 | 28.6 | 85.2 | 8.1 | 0.10 | 17.1 | 2.6 | 0.15 | 58 |
| all: RAND-H | 9.5 | 7.3 | 6.4 | 5.4 | 4.5 | 4.26 | 3.56 | 2.54 | 0.64 | - | 38.0 | 5.2 | 0.14 | 12.7 | 1.5 | 0.12 | 62 |
| all: EXC | 9.5 | 7.6 | 6.6 | 5.4 | 4.7 | 4.27 | 3.75 | 2.70 | 0.60 | - | 30.3 | 4.4 | 0.15 | 12.8 | 1.2 | 0.09 | 63 |

The same (counted up to the need and with kappa; H, all days together) by the part of the day. Every prediction takes the leader for the true tree; the split needs the end of the day and the truth:

| cases: setting | before the last new leader: hours | expected | seen | seen / expected | after it, the day's tree exact: hours | expected | seen | seen / expected | after it, the day's tree with an error: hours | expected | seen | seen / expected |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| microgrids: psi/4 | 168 | 1006 | -120 | -0.12 | 499 | 226 | 182 | 0.81 | 106 | 108 | 34 | 0.31 |
| microgrids: psi | 174 | 985 | -94 | -0.10 | 562 | 212 | 168 | 0.79 | 156 | 126 | 34 | 0.27 |
| microgrids: 4 psi | 208 | 1036 | -79 | -0.08 | 581 | 215 | 159 | 0.74 | 144 | 85 | 24 | 0.28 |
| homes: psi/4 | 113 | 102 | -21 | -0.21 | 730 | 162 | 146 | 0.90 | 103 | 20 | 12 | 0.60 |
| homes: psi | 102 | 91 | -12 | -0.13 | 807 | 151 | 162 | 1.08 | 162 | 56 | 14 | 0.25 |
| homes: 4 psi | 99 | 91 | -19 | -0.21 | 816 | 165 | 141 | 0.86 | 165 | 47 | 20 | 0.43 |

## 4. At what value would each order just have paid for itself?

V = m psi, CNY. An order with a break-even value above V is not worth its price at V. The right columns give the share of the money that went to such orders.

| cases: setting | orders | orders with no planned gain | 10% of orders below | 25% | 50% | 75% | 90% | money above 312.5, % | 625 | 1,250 | 2,500 | 5,000 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| microgrids: psi/4 | 913 | 0 | 18 | 134 | 486 | 1,374 | 2,827 | 60 | 42 | 22 | 7 | 0 |
| microgrids: psi | 1030 | 2 | 25 | 170 | 725 | 3,247 | 8,960 | 68 | 50 | 33 | 23 | 14 |
| microgrids: 4 psi | 1082 | 0 | 27 | 181 | 774 | 4,619 | 16,823 | 69 | 53 | 37 | 28 | 22 |
| homes: psi/4 | 988 | 11 | 355 | 830 | 1,771 | 2,911 | 3,950 | 87 | 74 | 51 | 23 | 0 |
| homes: psi | 1116 | 12 | 452 | 1,285 | 2,945 | 6,238 | 10,370 | 91 | 81 | 69 | 50 | 27 |
| homes: 4 psi | 1135 | 3 | 496 | 1,519 | 4,111 | 9,559 | 17,277 | 93 | 86 | 74 | 58 | 39 |
| all: psi/4 | 1901 | 11 | 75 | 350 | 1,117 | 2,309 | 3,618 | 72 | 56 | 35 | 14 | 0 |
| all: psi | 2146 | 14 | 98 | 469 | 1,762 | 5,072 | 9,682 | 79 | 66 | 52 | 37 | 20 |
| all: 4 psi | 2217 | 3 | 108 | 491 | 2,247 | 8,000 | 17,117 | 82 | 71 | 57 | 45 | 31 |

## 5. How the solves ended

Gap: (bound - value) / bound of an order problem stopped at 20 s. The bound is weak, so a large gap does not show a poor order; it shows that the order is not proved. A problem stopped without a finite bound has no known gap: it is counted by itself and is in none of the gap columns.

| cases: setting | order problems | proved within 1%, % | stopped at 20 s | of them without a finite bound: gap unknown | the known gaps, median | 90% | known gaps ≤ 0.1, % | known gaps of 1: no order better than none was found | tree problems of the day ends | stopped |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| microgrids: psi/4 | 1119 | 26 | 829 | 8 | 0.78 | 0.98 | 10 | 42 | 2080 | 0 |
| microgrids: psi | 1098 | 23 | 845 | 0 | 0.78 | 0.97 | 9 | 15 | 2182 | 0 |
| microgrids: 4 psi | 1113 | 21 | 880 | 2 | 0.67 | 0.96 | 11 | 2 | 2192 | 0 |
| homes: psi/4 | 1140 | 56 | 498 | 1 | 0.60 | 0.99 | 15 | 27 | 2156 | 1 |
| homes: psi | 1140 | 51 | 554 | 1 | 0.39 | 0.93 | 23 | 0 | 2164 | 0 |
| homes: 4 psi | 1138 | 49 | 579 | 0 | 0.29 | 0.90 | 30 | 0 | 2210 | 0 |
| all: psi/4 | 2259 | 41 | 1327 | 9 | 0.72 | 0.98 | 12 | 69 | 4236 | 1 |
| all: psi | 2238 | 37 | 1399 | 1 | 0.66 | 0.96 | 15 | 15 | 4346 | 0 |
| all: 4 psi | 2251 | 35 | 1459 | 2 | 0.51 | 0.93 | 19 | 2 | 4402 | 0 |

The same setting run twice (seed 81, the earlier limits; only solves that stop on clock time, 20 s for an order and 60 s for a question's tree, can make a difference):

| case | first hour with another order | CNY, first run | second | misplaced, first run | second | cabinet lines, first run | second |
|---|---:|---:|---:|---:|---:|---:|---:|
| A1_0_n52_s81 | none | 124 | 124 | 1 | 1 | 1 | 1 |
| A1_1_n52_s81 | none | 325 | 325 | 0 | 0 | 1 | 1 |
| A2p_0_n74_s81 | 3 | 1135 | 1145 | 0 | 0 | 2 | 2 |
| A2p_1_n74_s81 | 1 | 1179 | 1251 | 0 | 3 | 2 | 1 |
| A2s2_0_n68_s81 | none | 820 | 820 | 0 | 0 | 2 | 2 |
| A2s2_1_n68_s81 | none | 326 | 326 | 0 | 0 | 2 | 2 |
| M0_0_n55_s81 | 15 | 484 | 481 | 0 | 0 | 0 | 0 |
| M0_1_n55_s81 | none | 374 | 374 | 0 | 0 | 0 | 0 |
| M1_0_n52_s81 | 5 | 559 | 558 | 0 | 0 | 1 | 1 |
| M1_1_n52_s81 | 5 | 473 | 477 | 1 | 1 | 0 | 0 |
| M2p_0_n74_s81 | 4 | 777 | 515 | 0 | 0 | 2 | 2 |
| M2p_1_n74_s81 | 13 | 763 | 729 | 0 | 0 | 2 | 2 |
| M2s_0_n68_s81 | 1 | 657 | 710 | 0 | 0 | 2 | 2 |
| M2s_1_n68_s81 | 9 | 709 | 713 | 0 | 0 | 2 | 2 |
| N0_0_n55_s81 | none | 172 | 172 | 0 | 0 | 0 | 0 |
| N0_1_n55_s81 | 0 | 243 | 186 | 0 | 0 | 0 | 0 |

## 6. Errors of the readings or of the search?

H (fit and the price of lines together) of the reported tree less H of the true tree, on the readings of its own day, for every reported tree that is not exact (the truth is needed, so this is a diagnosis only). Below 0: the readings prefer the wrong tree, and no better search by H could have found the right one. Above 0: the search missed the better true tree.

| cases: setting | trees with an error | readings prefer the wrong tree | search missed the true tree | median | lowest | highest | closer than 1 |
|---|---:|---:|---:|---:|---:|---:|---:|
| microgrids: NOORD | 32 | 24 | 8 | -2.19 | -11.90 | 14.82 | 8 |
| microgrids: psi/4 | 7 | 7 | 0 | -3.86 | -4.55 | -1.01 | 0 |
| microgrids: psi | 10 | 10 | 0 | -2.59 | -4.55 | -0.77 | 1 |
| microgrids: 4 psi | 9 | 9 | 0 | -1.82 | -4.63 | -0.51 | 2 |
| homes: NOORD | 11 | 11 | 0 | -1.30 | -4.15 | -0.11 | 2 |
| homes: psi/4 | 6 | 6 | 0 | -1.09 | -4.26 | -0.11 | 3 |
| homes: psi | 8 | 7 | 1 | -1.30 | -3.50 | 2.04 | 3 |
| homes: 4 psi | 8 | 8 | 0 | -0.67 | -2.91 | -0.05 | 5 |
| all: NOORD | 43 | 35 | 8 | -1.50 | -11.90 | 14.82 | 10 |
| all: psi/4 | 13 | 13 | 0 | -1.86 | -4.55 | -0.11 | 3 |
| all: psi | 18 | 17 | 1 | -1.81 | -4.55 | 2.04 | 4 |
| all: 4 psi | 17 | 17 | 0 | -1.67 | -4.63 | -0.05 | 7 |

NOORD in M: the search missed the better true tree in 8 cases, with 26.0 of its 100.0 misplaced customers (PROP has 4.0 in them). Had NOORD found the true tree in all of them, PROP's gain over it would be +1.97 points [+1.07, +2.98] and not +2.84: at most 31% of the gain can come from the search, the rest from what the orders add to the readings.

The cases in which the three settings differ. Misplaced customers, RAND-H's five repetitions (the same money, other offers), and the two trees less the true one on the readings of every day of the case:

| case | misplaced: NOORD | psi/4 | psi | 4 psi | RAND-H 1 to 5 | psi's tree on the day of NOORD | psi/4 | psi | 4 psi | psi/4's tree on the day of NOORD | psi/4 | psi | 4 psi |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| A1_0_n52_s85 | 2 | 0 | 0 | 2 | 2 2 0 0 2 | +0.00 | +0.00 | +0.00 | +0.00 | +0.00 | +0.00 | +0.00 | +0.00 |
| A2p_0_n74_s83 | 1 | 0 | 1 | 0 | 1 1 1 1 1 | -1.86 | +0.14 | -0.51 | +1.72 | +0.00 | +0.00 | +0.00 | +0.00 |
| A2p_0_n74_s86 | 3 | 3 | 4 | 4 | 3 3 3 0 3 | -0.69 | +0.29 | -3.05 | -0.41 | -1.04 | -0.11 | -2.76 | +0.23 |
| A2p_1_n74_s83 | 5 | 0 | 6 | 4 | 1 0 4 7 5 | +1.81 | +3.17 | +2.04 | +2.08 | +0.00 | +0.00 | +0.00 | +0.00 |
| M0_0_n55_s83 | 2 | 0 | 2 | 2 | 2 0 2 2 0 | -3.58 | +1.36 | -3.34 | -0.87 | +0.00 | +0.00 | +0.00 | +0.00 |
| M1_0_n52_s85 | 4 | 2 | 2 | 0 | 2 0 2 2 0 | -5.65 | -1.10 | -1.25 | +18.86 | -5.65 | -1.10 | -1.25 | +18.86 |
| M1_1_n52_s83 | 1 | 0 | 1 | 1 | 1 1 0 0 1 | -0.42 | +2.73 | -0.77 | -0.51 | +0.00 | +0.00 | +0.00 | +0.00 |
| M2s_1_n68_s81 | 1 | 0 | 1 | 1 | 0 0 0 0 1 | +2.27 | +0.25 | -1.47 | -1.48 | +0.00 | +0.00 | +0.00 | +0.00 |

## 7. The room that is left, and how much of it PROP closes

Fewer errors: 100 (1 - PROP's misplaced customers / the row's). Negative: PROP has more.

| cases: compared with | its MAST, % | misplaced | cases without an error | PROP less it, points [95%] | fewer misplaced with PROP, % [95%] | its complete paths, % | fewer wrong paths with PROP, % [95%] | better / worse / equal |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| microgrids: 5 ordinary days | 93.78 | 186.0 | 6 of 48 | +5.72 [+4.17, +7.41] | 92 [87, 96] | 64.4 | 82 [69, 93] | 40/1/7 |
| microgrids: 6 ordinary days | 96.89 | 93.0 | 15 of 48 | +2.61 [+1.78, +3.46] | 84 [75, 92] | 72.8 | 77 [60, 91] | 28/0/20 |
| microgrids: NOORD | 96.65 | 100.0 | 16 of 48 | +2.84 [+1.76, +4.08] | 85 [74, 93] | 76.2 | 74 [56, 90] | 27/0/21 |
| microgrids: RAND-H | 98.71 | 38.6 | 19 of 48 | +0.79 [+0.45, +1.14] | 61 [43, 79] | 87.8 | 48 [25, 75] | 23/6/19 |
| microgrids: EXC | 98.19 | 54.0 | 26 of 48 | +1.31 [+0.56, +2.19] | 72 [50, 85] | 82.5 | 64 [41, 85] | 18/2/28 |
| microgrids: RAND-F | 98.83 | 35.0 | 28 of 48 | +0.67 [+0.17, +1.34] | 57 [24, 80] | 88.8 | 44 [10, 73] | 15/4/29 |
| microgrids: 8 ordinary days | 98.63 | 41.0 | 27 of 48 | +0.87 [+0.44, +1.30] | 63 [43, 81] | 90.3 | 35 [-41, 72] | 15/3/30 |
| homes: 5 ordinary days | 97.56 | 73.0 | 26 of 48 | +1.87 [+0.78, +3.46] | 77 [52, 93] | 83.4 | 66 [42, 89] | 17/1/30 |
| homes: 6 ordinary days | 99.13 | 26.0 | 36 of 48 | +0.30 [-0.03, +0.78] | 35 [-6, 75] | 91.6 | 33 [5, 69] | 5/2/41 |
| homes: NOORD | 99.20 | 24.0 | 37 of 48 | +0.23 [-0.09, +0.70] | 29 [-14, 71] | 91.7 | 33 [3, 68] | 4/2/42 |
| homes: RAND-H | 99.33 | 20.0 | 36 of 48 | +0.10 [-0.20, +0.45] | 15 [-32, 64] | 92.4 | 26 [1, 59] | 5/2/41 |
| homes: EXC | 99.10 | 27.0 | 37 of 48 | +0.33 [-0.10, +0.84] | 37 [-25, 70] | 89.3 | 48 [19, 74] | 6/1/41 |
| homes: RAND-F | 99.26 | 22.0 | 35 of 48 | +0.17 [-0.29, +0.66] | 23 [-50, 74] | 92.1 | 29 [-29, 77] | 6/3/39 |
| homes: 8 ordinary days | 99.53 | 14.0 | 43 of 48 | -0.10 [-0.78, +0.70] | -21 [-750, 70] | 96.6 | -63 [-1295, 55] | 2/5/41 |
| all: 5 ordinary days | 95.67 | 259.0 | 32 of 96 | +3.80 [+2.60, +5.31] | 88 [81, 94] | 73.9 | 77 [62, 92] | 57/2/37 |
| all: 6 ordinary days | 98.01 | 119.0 | 51 of 96 | +1.46 [+0.97, +1.99] | 73 [60, 86] | 82.2 | 67 [47, 87] | 33/2/61 |
| all: NOORD | 97.93 | 124.0 | 53 of 96 | +1.54 [+0.92, +2.24] | 74 [61, 86] | 84.0 | 63 [42, 85] | 31/2/63 |
| all: RAND-H | 99.02 | 58.6 | 55 of 96 | +0.45 [+0.21, +0.72] | 45 [25, 67] | 90.1 | 40 [20, 68] | 28/8/60 |
| all: EXC | 98.64 | 81.0 | 63 of 96 | +0.82 [+0.30, +1.39] | 60 [34, 78] | 85.9 | 58 [37, 80] | 24/3/69 |
| all: RAND-F | 99.05 | 57.0 | 63 of 96 | +0.42 [+0.06, +0.91] | 44 [8, 72] | 90.5 | 37 [4, 72] | 21/7/68 |
| all: 8 ordinary days | 99.08 | 55.0 | 70 of 96 | +0.38 [-0.02, +0.85] | 42 [-2, 69] | 93.4 | 9 [-100, 64] | 17/8/71 |

## 8. What goes with a gain

Rank correlation over the cases, with its 95% interval over the groups.

| cases: indicator | known | with the start's errors | with the gain over NOORD | over RAND-H | over EXC |
|---|---:|---:|---:|---:|---:|
| microgrids: open questions | before the day | +0.75 [+0.57, +0.88] | +0.55 [+0.30, +0.75] | +0.34 [+0.02, +0.63] | +0.16 [-0.17, +0.45] |
| microgrids: sum of weights | before the day | +0.76 [+0.57, +0.89] | +0.55 [+0.30, +0.74] | +0.32 [+0.01, +0.61] | +0.19 [-0.14, +0.47] |
| microgrids: closest gap | before the day | -0.50 [-0.69, -0.25] | -0.27 [-0.56, +0.05] | -0.16 [-0.41, +0.12] | -0.01 [-0.27, +0.25] |
| microgrids: evidence still needed | before the day | +0.75 [+0.56, +0.89] | +0.54 [+0.28, +0.74] | +0.33 [+0.02, +0.61] | +0.23 [-0.09, +0.50] |
| microgrids: passive evidence an hour | before the day | -0.18 [-0.48, +0.16] | -0.13 [-0.46, +0.20] | -0.19 [-0.47, +0.13] | +0.03 [-0.34, +0.35] |
| microgrids: planned gain of the first order | before the day | +0.58 [+0.31, +0.79] | +0.44 [+0.13, +0.68] | +0.24 [-0.14, +0.56] | +0.23 [-0.10, +0.50] |
| microgrids: customers | before the day | +0.23 [-0.14, +0.55] | +0.29 [-0.06, +0.60] | +0.19 [-0.09, +0.47] | +0.13 [-0.19, +0.43] |
| microgrids: kW offered at hour 0 | before the day | +0.24 [-0.14, +0.54] | +0.22 [-0.09, +0.50] | +0.06 [-0.27, +0.42] | -0.01 [-0.33, +0.31] |
| microgrids: kW offered, mean of the day | before the day | +0.26 [-0.12, +0.55] | +0.24 [-0.08, +0.51] | +0.08 [-0.26, +0.43] | +0.00 [-0.31, +0.32] |
| microgrids: misplaced at the start | with the truth | +1.00 [+1.00, +1.00] | +0.68 [+0.43, +0.85] | +0.33 [+0.05, +0.60] | +0.24 [-0.02, +0.50] |
| microgrids: misplaced with NOORD | with the truth | +0.73 [+0.52, +0.87] | +0.90 [+0.77, +0.97] | +0.39 [+0.11, +0.62] | +0.32 [+0.07, +0.55] |
| homes: open questions | before the day | +0.61 [+0.41, +0.75] | +0.10 [-0.25, +0.39] | +0.18 [-0.18, +0.44] | +0.39 [+0.18, +0.55] |
| homes: sum of weights | before the day | +0.69 [+0.51, +0.81] | +0.15 [-0.26, +0.46] | +0.18 [-0.19, +0.44] | +0.38 [+0.18, +0.56] |
| homes: closest gap | before the day | -0.33 [-0.58, -0.03] | -0.19 [-0.43, +0.17] | -0.10 [-0.37, +0.25] | -0.24 [-0.47, +0.05] |
| homes: evidence still needed | before the day | +0.69 [+0.53, +0.81] | +0.14 [-0.25, +0.45] | +0.16 [-0.19, +0.41] | +0.35 [+0.16, +0.52] |
| homes: passive evidence an hour | before the day | -0.24 [-0.49, +0.02] | -0.01 [-0.29, +0.30] | -0.10 [-0.44, +0.28] | -0.30 [-0.55, +0.04] |
| homes: planned gain of the first order | before the day | +0.47 [+0.27, +0.65] | +0.03 [-0.29, +0.34] | -0.00 [-0.30, +0.30] | +0.18 [-0.11, +0.42] |
| homes: customers | before the day | +0.22 [-0.18, +0.55] | -0.33 [-0.58, +0.11] | -0.23 [-0.53, +0.14] | -0.07 [-0.42, +0.31] |
| homes: misplaced at the start | with the truth | +1.00 [+1.00, +1.00] | +0.08 [-0.41, +0.53] | +0.14 [-0.27, +0.55] | +0.35 [-0.01, +0.66] |
| homes: misplaced with NOORD | with the truth | +0.61 [+0.37, +0.78] | +0.21 [-0.59, +0.82] | +0.07 [-0.56, +0.72] | +0.34 [-0.32, +0.83] |
| all: open questions | before the day | +0.76 [+0.65, +0.83] | +0.51 [+0.36, +0.64] | +0.32 [+0.11, +0.52] | +0.29 [+0.08, +0.48] |
| all: sum of weights | before the day | +0.79 [+0.70, +0.85] | +0.52 [+0.38, +0.65] | +0.33 [+0.15, +0.50] | +0.32 [+0.14, +0.48] |
| all: closest gap | before the day | -0.50 [-0.64, -0.32] | -0.36 [-0.52, -0.19] | -0.22 [-0.37, -0.08] | -0.19 [-0.34, -0.03] |
| all: evidence still needed | before the day | +0.79 [+0.70, +0.85] | +0.52 [+0.37, +0.65] | +0.33 [+0.15, +0.50] | +0.33 [+0.15, +0.49] |
| all: passive evidence an hour | before the day | -0.24 [-0.46, +0.02] | -0.11 [-0.29, +0.07] | -0.16 [-0.37, +0.05] | -0.13 [-0.38, +0.11] |
| all: planned gain of the first order | before the day | +0.68 [+0.61, +0.75] | +0.55 [+0.41, +0.67] | +0.31 [+0.11, +0.50] | +0.31 [+0.13, +0.49] |
| all: customers | before the day | +0.19 [-0.10, +0.42] | +0.05 [-0.22, +0.33] | +0.05 [-0.16, +0.29] | +0.04 [-0.23, +0.30] |
| all: misplaced at the start | with the truth | +1.00 [+1.00, +1.00] | +0.57 [+0.42, +0.72] | +0.31 [+0.14, +0.48] | +0.36 [+0.17, +0.53] |
| all: misplaced with NOORD | with the truth | +0.72 [+0.60, +0.81] | +0.75 [+0.55, +0.92] | +0.35 [+0.12, +0.55] | +0.41 [+0.15, +0.62] |

The same in classes (customers misplaced in all the cases of the class; for the indicators known before the day, quarters of the cases):

| cases: indicator | known | class | cases | MAST of the start, % | misplaced: start | NOORD | RAND-H | EXC | PROP | PROP less NOORD, points [95%] | less RAND-H | less EXC | settled, CNY a day |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| microgrids: misplaced at the start | with the truth | 0 | 6 | 100.00 | 0.0 | 1.0 | 3.0 | 1.0 | 1.0 | +0.00 [+0.00, +0.00] | +0.57 [-0.27, +2.53] | +0.00 [+0.00, +0.00] | 556 |
| microgrids: misplaced at the start | with the truth | 1 to 2 | 18 | 97.17 | 31.0 | 15.0 | 6.0 | 19.0 | 3.0 | +1.09 [+0.47, +1.76] | +0.27 [+0.06, +0.48] | +1.46 [+0.32, +3.25] | 391 |
| microgrids: misplaced at the start | with the truth | 3 to 5 | 11 | 94.12 | 40.0 | 22.0 | 9.6 | 12.0 | 3.0 | +2.79 [+1.66, +4.27] | +0.97 [+0.25, +2.04] | +1.32 [+0.00, +3.15] | 656 |
| microgrids: misplaced at the start | with the truth | 6 or more | 13 | 86.66 | 115.0 | 62.0 | 20.0 | 22.0 | 8.0 | +6.26 [+3.34, +9.19] | +1.39 [+0.43, +2.47] | +1.62 [+0.12, +3.17] | 713 |
| microgrids: sum of weights | before the day | 1.1 to 3.3 | 12 | 97.99 | 14.0 | 13.0 | 9.6 | 18.0 | 4.0 | +1.29 [+0.43, +2.41] | +0.80 [-0.07, +2.13] | +2.01 [+0.00, +4.57] | 452 |
| microgrids: sum of weights | before the day | 3.3 to 4.9 | 12 | 96.90 | 23.0 | 6.0 | 2.4 | 5.0 | 2.0 | +0.54 [+0.00, +1.14] | +0.05 [-0.24, +0.29] | +0.40 [-0.14, +0.96] | 483 |
| microgrids: sum of weights | before the day | 4.9 to 7.9 | 12 | 91.69 | 60.0 | 27.0 | 9.8 | 8.0 | 5.0 | +3.05 [+1.52, +4.48] | +0.66 [-0.08, +1.43] | +0.42 [-0.89, +1.53] | 581 |
| microgrids: sum of weights | before the day | 7.9 to 20.6 | 12 | 89.26 | 89.0 | 54.0 | 16.8 | 23.0 | 4.0 | +6.03 [+3.35, +8.31] | +1.54 [+0.70, +2.46] | +2.29 [+1.05, +3.37] | 723 |
| microgrids: open questions | before the day | 2 to 8 | 12 | 98.08 | 13.0 | 11.0 | 9.6 | 18.0 | 4.0 | +1.03 [+0.25, +2.16] | +0.83 [-0.08, +2.18] | +2.07 [+0.00, +4.65] | 452 |
| microgrids: open questions | before the day | 8 to 11 | 14 | 95.65 | 37.0 | 17.0 | 5.2 | 10.0 | 3.0 | +1.65 [+0.72, +2.70] | +0.26 [-0.14, +0.78] | +0.82 [+0.23, +1.66] | 478 |
| microgrids: open questions | before the day | 11 to 16 | 10 | 92.00 | 50.0 | 18.0 | 6.0 | 2.0 | 4.0 | +2.24 [+0.68, +3.92] | +0.32 [-0.33, +1.15] | -0.32 [-1.45, +0.65] | 624 |
| microgrids: open questions | before the day | 16 to 41 | 12 | 89.70 | 86.0 | 54.0 | 17.8 | 24.0 | 4.0 | +5.99 [+3.35, +8.09] | +1.65 [+0.89, +2.40] | +2.40 [+1.20, +3.35] | 710 |
| microgrids: misplaced with NOORD | with the truth | 0 | 16 | 96.90 | 28.0 | 0.0 | 2.8 | 2.0 | 0.0 | +0.00 [+0.00, +0.00] | +0.31 [+0.00, +0.86] | +0.22 [+0.00, +0.56] | 438 |
| microgrids: misplaced with NOORD | with the truth | 1 to 2 | 18 | 95.96 | 48.0 | 28.0 | 11.4 | 27.0 | 6.0 | +1.85 [+1.29, +2.37] | +0.45 [+0.18, +0.71] | +1.77 [+0.39, +3.59] | 576 |
| microgrids: misplaced with NOORD | with the truth | 3 or more | 14 | 87.71 | 110.0 | 72.0 | 24.4 | 25.0 | 9.0 | +7.04 [+4.73, +9.28] | +1.72 [+0.79, +2.69] | +1.79 [+0.13, +3.15] | 678 |
| homes: misplaced at the start | with the truth | 0 | 26 | 100.00 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | +0.00 [+0.00, +0.00] | +0.00 [+0.00, +0.00] | +0.00 [+0.00, +0.00] | 426 |
| homes: misplaced at the start | with the truth | 1 to 2 | 15 | 97.66 | 23.0 | 8.0 | 8.0 | 10.0 | 5.0 | +0.31 [+0.00, +0.83] | +0.31 [+0.00, +0.62] | +0.51 [+0.00, +1.04] | 753 |
| homes: misplaced at the start | with the truth | 3 to 5 | 4 | 94.85 | 12.0 | 10.0 | 7.6 | 6.0 | 5.0 | +2.15 [-0.78, +5.77] | +1.12 [-1.31, +4.27] | +0.43 [-3.65, +4.81] | 635 |
| homes: misplaced at the start | with the truth | 6 or more | 3 | 82.88 | 38.0 | 6.0 | 4.4 | 11.0 | 7.0 | -0.45 [-1.35, +0.00] | -1.17 [-3.51, +0.00] | +1.80 [+0.00, +5.41] | 1128 |
| homes: sum of weights | before the day | 0.8 to 1.4 | 12 | 100.00 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | +0.00 [+0.00, +0.00] | +0.00 [+0.00, +0.00] | +0.00 [+0.00, +0.00] | 286 |
| homes: sum of weights | before the day | 1.4 to 2.3 | 12 | 99.47 | 4.0 | 3.0 | 3.0 | 3.0 | 3.0 | +0.00 [+0.00, +0.00] | +0.00 [+0.00, +0.00] | +0.00 [+0.00, +0.00] | 573 |
| homes: sum of weights | before the day | 2.3 to 3.6 | 12 | 95.51 | 35.0 | 8.0 | 7.8 | 7.0 | 7.0 | +0.13 [-0.35, +0.83] | +0.10 [-0.49, +0.70] | +0.00 [-1.35, +1.16] | 642 |
| homes: sum of weights | before the day | 3.6 to 6.8 | 12 | 95.63 | 34.0 | 13.0 | 9.2 | 17.0 | 7.0 | +0.77 [-0.13, +2.10] | +0.28 [-0.73, +1.46] | +1.29 [+0.24, +2.71] | 857 |
| homes: open questions | before the day | 1 to 4 | 18 | 99.80 | 2.0 | 0.0 | 0.0 | 0.0 | 0.0 | +0.00 [+0.00, +0.00] | +0.00 [+0.00, +0.00] | +0.00 [+0.00, +0.00] | 368 |
| homes: open questions | before the day | 4 to 6 | 6 | 92.78 | 28.0 | 7.0 | 6.4 | 4.0 | 8.0 | -0.26 [-0.75, +0.00] | -0.41 [-1.20, +0.00] | -1.03 [-3.00, +0.00] | 433 |
| homes: open questions | before the day | 7 to 8 | 12 | 98.48 | 12.0 | 7.0 | 6.2 | 7.0 | 2.0 | +0.63 [+0.00, +1.76] | +0.53 [+0.00, +1.55] | +0.63 [+0.00, +1.76] | 767 |
| homes: open questions | before the day | 8 to 17 | 12 | 96.12 | 31.0 | 10.0 | 7.4 | 16.0 | 7.0 | +0.38 [-0.27, +1.36] | +0.05 [-0.81, +0.75] | +1.12 [+0.23, +2.36] | 823 |
| homes: misplaced with NOORD | with the truth | 0 | 37 | 98.95 | 24.0 | 0.0 | 1.8 | 3.0 | 0.0 | +0.00 [+0.00, +0.00] | +0.08 [+0.00, +0.22] | +0.13 [+0.00, +0.36] | 534 |
| homes: misplaced with NOORD | with the truth | 1 to 2 | 7 | 93.36 | 30.0 | 9.0 | 7.2 | 8.0 | 6.0 | +0.66 [+0.00, +1.72] | +0.27 [+0.00, +1.01] | +0.44 [+0.00, +1.69] | 762 |
| homes: misplaced with NOORD | with the truth | 3 or more | 4 | 92.46 | 19.0 | 15.0 | 11.0 | 16.0 | 11.0 | +1.59 [-1.35, +5.77] | +0.00 [-2.84, +4.04] | +1.98 [-3.28, +5.56] | 796 |
| all: misplaced at the start | with the truth | 0 | 32 | 100.00 | 0.0 | 1.0 | 3.0 | 1.0 | 1.0 | +0.00 [+0.00, +0.00] | +0.11 [-0.06, +0.39] | +0.00 [+0.00, +0.00] | 450 |
| all: misplaced at the start | with the truth | 1 to 2 | 33 | 97.40 | 54.0 | 23.0 | 14.0 | 29.0 | 8.0 | +0.72 [+0.33, +1.17] | +0.29 [+0.12, +0.46] | +1.01 [+0.36, +2.09] | 555 |
| all: misplaced at the start | with the truth | 3 to 5 | 15 | 94.30 | 52.0 | 32.0 | 17.2 | 18.0 | 8.0 | +2.63 [+1.35, +3.98] | +1.01 [-0.02, +2.18] | +1.10 [-0.68, +2.93] | 651 |
| all: misplaced at the start | with the truth | 6 or more | 16 | 85.89 | 153.0 | 68.0 | 24.4 | 33.0 | 15.0 | +4.89 [+3.06, +6.28] | +0.87 [+0.18, +1.78] | +1.66 [+0.43, +2.67] | 791 |
| all: sum of weights | before the day | 0.8 to 2.0 | 24 | 99.64 | 5.0 | 6.0 | 7.8 | 6.0 | 2.0 | +0.29 [+0.00, +0.85] | +0.42 [-0.03, +1.06] | +0.29 [+0.00, +0.85] | 421 |
| all: sum of weights | before the day | 2.0 to 3.5 | 24 | 96.76 | 49.0 | 18.0 | 12.6 | 22.0 | 12.0 | +0.40 [+0.00, +0.93] | +0.04 [-0.27, +0.34] | +0.66 [-0.53, +2.20] | 564 |
| all: sum of weights | before the day | 3.5 to 5.2 | 24 | 95.94 | 59.0 | 21.0 | 11.2 | 17.0 | 5.0 | +1.10 [+0.26, +2.19] | +0.43 [-0.02, +1.19] | +0.83 [+0.15, +1.76] | 586 |
| all: sum of weights | before the day | 5.2 to 20.6 | 24 | 90.97 | 146.0 | 79.0 | 27.0 | 36.0 | 13.0 | +4.08 [+2.58, +5.75] | +0.87 [+0.40, +1.50] | +1.42 [+0.34, +2.37] | 728 |
| all: open questions | before the day | 1 to 5 | 28 | 99.37 | 10.0 | 7.0 | 8.2 | 16.0 | 4.0 | +0.19 [+0.00, +0.69] | +0.26 [-0.12, +0.87] | +0.75 [+0.00, +2.17] | 398 |
| all: open questions | before the day | 5 to 8 | 20 | 96.47 | 45.0 | 18.0 | 14.0 | 13.0 | 10.0 | +0.63 [+0.07, +1.38] | +0.31 [-0.19, +0.97] | +0.24 [-0.66, +1.10] | 635 |
| all: open questions | before the day | 9 to 12 | 29 | 95.75 | 78.0 | 30.0 | 12.2 | 16.0 | 8.0 | +1.20 [+0.46, +2.10] | +0.23 [+0.00, +0.52] | +0.44 [-0.06, +1.00] | 601 |
| all: open questions | before the day | 12 to 41 | 19 | 90.12 | 126.0 | 69.0 | 24.2 | 36.0 | 10.0 | +4.63 [+2.82, +6.59] | +1.11 [+0.53, +1.92] | +2.04 [+0.92, +2.99] | 732 |
| all: misplaced with NOORD | with the truth | 0 | 53 | 98.37 | 52.0 | 0.0 | 4.6 | 5.0 | 0.0 | +0.00 [+0.00, +0.00] | +0.14 [+0.01, +0.33] | +0.16 [+0.03, +0.35] | 505 |
| all: misplaced with NOORD | with the truth | 1 to 2 | 25 | 95.25 | 78.0 | 37.0 | 18.6 | 35.0 | 12.0 | +1.52 [+0.98, +2.11] | +0.40 [+0.17, +0.67] | +1.40 [+0.38, +2.79] | 628 |
| all: misplaced with NOORD | with the truth | 3 or more | 18 | 88.75 | 129.0 | 87.0 | 35.4 | 41.0 | 20.0 | +5.84 [+3.63, +7.92] | +1.34 [+0.24, +2.53] | +1.83 [-0.41, +3.52] | 704 |

By layout (12 cases each):

| layout | cases | customers | open questions at hour 0 | sum of weights | kW offered, mean | cap, kW | misplaced: start | NOORD | RAND-H | EXC | PROP | settled, CNY a day |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| M0 | 12 | 55.0 | 8.3 | 4.0 | 146 | 11 | 19.0 | 7.0 | 5.0 | 13.0 | 2.0 | 343 |
| M1 | 12 | 52.0 | 10.0 | 4.4 | 134 | 10 | 47.0 | 22.0 | 11.6 | 13.0 | 4.0 | 521 |
| M2s | 12 | 68.0 | 12.0 | 5.5 | 180 | 14 | 40.0 | 20.0 | 5.0 | 4.0 | 3.0 | 680 |
| M2p | 12 | 74.0 | 20.5 | 9.5 | 197 | 15 | 80.0 | 51.0 | 17.0 | 24.0 | 6.0 | 694 |
| N0 | 12 | 55.0 | 4.5 | 2.0 | - | 11 | 3.0 | 0.0 | 0.0 | 0.0 | 0.0 | 360 |
| A1 | 12 | 52.0 | 5.4 | 2.4 | - | 10 | 15.0 | 12.0 | 9.4 | 11.0 | 4.0 | 372 |
| A2s2 | 12 | 68.0 | 6.0 | 2.3 | - | 14 | 5.0 | 0.0 | 0.0 | 0.0 | 0.0 | 649 |
| A2p | 12 | 74.0 | 9.5 | 3.9 | - | 15 | 50.0 | 12.0 | 10.6 | 16.0 | 13.0 | 977 |
