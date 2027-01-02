# P2, M cases, seeds 81 to 81: tables

Made by eff_read.py. Development cases; the text is in the report.

**How the money is matched.** The target of an hour is PROP's settled money of that hour plus what the rule's earlier hours left of their targets (the carry). One hour of a rule can therefore settle more than PROP did in that hour, but the rule's money from the start of the day to any hour is never above PROP's. Orders are placed only in hours in which PROP placed orders; what is left after the last of them is not spent. *Ratio of a day:* one rule day's settled money over that of the PROP day it was planned from (RAND-H: five days in a case). *Ratio of a case:* the mean settled money of its repetitions over PROP's. The registered limit is on the days, the second reading on the cases.

### 5 + 1, V = 20000: PROP and the two rules at its spending (reference: PROP)

|  | MAST, % [95%] | misplaced | complete paths, % | behind cabinets, % | cabinet lines | F1 | true lines missed | false lines | exact trees | certified: correct / wrong | less the reference, points, better/worse/equal | tree problems stopped |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| NOORD | 96.99 [95.24, 99.08] | 15.0 | 74.7 | 56.9 | 6.0/10 | 0.966 | 9.0 | 4.0 | 3.0 | 1.0 / 0.0 | -2.81 [-4.76, -0.81] 0/4/4 | 2/503 |
| PROP | 99.80 [99.42, 100.00] | 1.0 | 99.6 | 99.3 | 10.0/10 | 0.998 | 0.0 | 1.0 | 7.0 | 5.0 / 0.0 | - | 0/349 |
| RAND-H | 99.04 [98.25, 99.77] | 4.8 | 89.4 | 81.6 | 8.6/10 | 0.986 | 3.4 | 1.4 | 5.2 | 2.0 / 0.2 | -0.76 [-1.71, -0.17] 1/5/2 | 0/2108 |
| EXC | 98.59 [97.22, 100.00] | 7.0 | 80.5 | 66.3 | 7.0/10 | 0.976 | 6.0 | 3.0 | 4.0 | 2.0 / 0.0 | -1.20 [-2.78, +0.41] 1/4/3 | 1/457 |

Of the 3 stopped tree problems, 3 have a known gap and 0 an unknown one. Largest known gap: 46.80 H.

### 5 + 1, V = 20000: what was bought

|  | settled, CNY a day | median | delivered, kWh | orders | customers | hours | days without an order | mean share of the cap, % | hours at 95% of the cap or more, % | open questions, hour 0 | 12 | 23 | new leaders a day |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| PROP | 608 | 595 | 268 | 89 | 21.6 | 23.2 | 0 | 95 | 90 | 13.9 | 2.8 | 2.0 | 2.25 |
| RAND-H | 604 | 585 | 236 | 121 | 34.6 | 23.2 | 0 | 84 | 61 | 13.9 | 8.1 | 5.9 | 0.90 |
| EXC | 608 | 594 | 269 | 229 | 35.8 | 23.2 | 0 | 95 | 90 | 13.9 | 6.5 | 4.9 | 1.12 |

### 5 + 1, V = 20000: how PROP's order problems ended

|  | order problems | proved within 1%, % | stopped, gap known | median of the known gaps, % | 90% of them below, % | known gaps of 100%: no order better than none was found | stopped without a finite bound: gap unknown | of the stopped, ended by the solver's own failure and not by time |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| PROP | 192 | 23 | 148 | 69 | 95 | 4 | 0 (0%) | 0 |

RAND-H draws its offers and solves nothing; the two problems that EXC solves in an hour are counted by matched.py.

### 5 + 1, V = 20000: PROP less each rule, and how well the spending matches

| rule | MAST, points | complete paths, points | fewer misplaced with PROP, % [95%] | ratio of a day: median | registered limit 0.95, on the days | lowest day | days below 0.95 | ratio of a case: median | lowest case | cases below 0.95 | cases where PROP bought nothing (no ratio) | cases with a ratio of 0.95 to 1.05 | MAST in these cases, points |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| RAND-H | +0.76 [+0.17, +1.71] 5/1/2 | +10.20 [+0.49, +22.75] 5/1/2 | 79 [44, 100] | 1.000 | met | 0.929 | 2 of 40 | 0.999 | 0.970 | 0 of 8 | 0 | 8 | +0.76 [+0.17, +1.71] 5/1/2 |
| EXC | +1.20 [-0.41, +2.78] 4/1/3 | +19.08 [-0.81, +38.49] 4/1/3 | 86 [0, 100] | 1.000 | met | 0.997 | 0 of 8 | 1.000 | 0.997 | 0 of 8 | 0 | 8 | +1.20 [-0.41, +2.78] 4/1/3 |

### 5 + 1, V = 20000: counts of PROP less those of each rule, over all cases [95%] (added 2027-01-02, after two values had been read)

| rule | cabinet lines found | found and certified | certified wrongly | trees without error |
|---|---:|---:|---:|---:|
| RAND-H | +1.4 [+0.0, +2.8] | +3.0 [+0.0, +6.0] | -0.2 [-0.6, +0.0] | +1.8 [+0.0, +3.6] |
| EXC | +3.0 [+0.0, +6.0] | +3.0 [+0.0, +6.0] | +0.0 [+0.0, +0.0] | +3.0 [-2.0, +8.0] |

### 5 + 1, V = 5000: PROP and the two rules at its spending (reference: PROP)

|  | MAST, % [95%] | misplaced | complete paths, % | behind cabinets, % | cabinet lines | F1 | true lines missed | false lines | exact trees | certified: correct / wrong | less the reference, points, better/worse/equal | tree problems stopped |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| NOORD | 96.99 [95.24, 99.08] | 15.0 | 74.7 | 56.9 | 6.0/10 | 0.966 | 9.0 | 4.0 | 3.0 | 1.0 / 0.0 | -3.01 [-4.76, -0.92] 0/5/3 | 2/503 |
| PROP | 100.00 [100.00, 100.00] | 0.0 | 100.0 | 100.0 | 10.0/10 | 1.000 | 0.0 | 0.0 | 8.0 | 4.0 / 0.0 | - | 0/378 |
| RAND-H | 99.04 [98.42, 99.61] | 4.8 | 91.0 | 84.4 | 8.8/10 | 0.987 | 3.4 | 1.4 | 5.2 | 2.0 / 0.2 | -0.96 [-1.58, -0.39] 0/5/3 | 0/2167 |
| EXC | 99.60 [99.17, 100.00] | 2.0 | 98.6 | 97.5 | 10.0/10 | 0.994 | 2.0 | 0.0 | 6.0 | 2.0 / 0.0 | -0.40 [-0.83, +0.00] 0/2/6 | 0/462 |

Of the 2 stopped tree problems, 2 have a known gap and 0 an unknown one. Largest known gap: 42.02 H.

### 5 + 1, V = 5000: what was bought

|  | settled, CNY a day | median | delivered, kWh | orders | customers | hours | days without an order | mean share of the cap, % | hours at 95% of the cap or more, % | open questions, hour 0 | 12 | 23 | new leaders a day |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| PROP | 528 | 553 | 243 | 76 | 20.2 | 21.5 | 0 | 93 | 85 | 13.9 | 3.0 | 2.1 | 2.25 |
| RAND-H | 527 | 550 | 211 | 108 | 33.6 | 21.5 | 0 | 81 | 54 | 13.9 | 8.2 | 6.3 | 0.93 |
| EXC | 527 | 553 | 249 | 196 | 34.5 | 21.5 | 0 | 95 | 87 | 13.9 | 7.0 | 4.8 | 0.88 |

### 5 + 1, V = 5000: how PROP's order problems ended

|  | order problems | proved within 1%, % | stopped, gap known | median of the known gaps, % | 90% of them below, % | known gaps of 100%: no order better than none was found | stopped without a finite bound: gap unknown | of the stopped, ended by the solver's own failure and not by time |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| PROP | 192 | 14 | 164 | 77 | 97 | 5 | 1 (1%) | 0 |

RAND-H draws its offers and solves nothing; the two problems that EXC solves in an hour are counted by matched.py.

### 5 + 1, V = 5000: PROP less each rule, and how well the spending matches

| rule | MAST, points | complete paths, points | fewer misplaced with PROP, % [95%] | ratio of a day: median | registered limit 0.95, on the days | lowest day | days below 0.95 | ratio of a case: median | lowest case | cases below 0.95 | cases where PROP bought nothing (no ratio) | cases with a ratio of 0.95 to 1.05 | MAST in these cases, points |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| RAND-H | +0.96 [+0.39, +1.58] 5/0/3 | +9.04 [+1.30, +16.59] 5/0/3 | 100 [100, 100] | 1.000 | met | 0.971 | 0 of 40 | 1.000 | 0.991 | 0 of 8 | 0 | 8 | +0.96 [+0.39, +1.58] 5/0/3 |
| EXC | +0.40 [+0.00, +0.83] 2/0/6 | +1.41 [+0.00, +2.92] 2/0/6 | 100 [100, 100] | 1.000 | met | 0.998 | 0 of 8 | 1.000 | 0.998 | 0 of 8 | 0 | 8 | +0.40 [+0.00, +0.83] 2/0/6 |

### 5 + 1, V = 5000: counts of PROP less those of each rule, over all cases [95%] (added 2027-01-02, after two values had been read)

| rule | cabinet lines found | found and certified | certified wrongly | trees without error |
|---|---:|---:|---:|---:|
| RAND-H | +1.2 [+0.0, +2.4] | +2.0 [+0.0, +6.0] | -0.2 [-0.6, +0.0] | +2.8 [+1.0, +4.0] |
| EXC | +0.0 [+0.0, +0.0] | +2.0 [+0.0, +6.0] | +0.0 [+0.0, +0.0] | +2.0 [+0.0, +4.0] |

### 5 + 1, V = 1250: PROP and the two rules at its spending (reference: PROP)

|  | MAST, % [95%] | misplaced | complete paths, % | behind cabinets, % | cabinet lines | F1 | true lines missed | false lines | exact trees | certified: correct / wrong | less the reference, points, better/worse/equal | tree problems stopped |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| NOORD | 96.99 [95.24, 99.08] | 15.0 | 74.7 | 56.9 | 6.0/10 | 0.966 | 9.0 | 4.0 | 3.0 | 1.0 / 0.0 | -3.01 [-4.76, -0.92] 0/5/3 | 2/503 |
| PROP | 100.00 [100.00, 100.00] | 0.0 | 100.0 | 100.0 | 10.0/10 | 1.000 | 0.0 | 0.0 | 8.0 | 3.0 / 0.0 | - | 0/390 |
| RAND-H | 98.71 [97.78, 99.67] | 6.4 | 84.9 | 74.0 | 7.8/10 | 0.981 | 4.6 | 2.4 | 5.0 | 1.6 / 0.2 | -1.29 [-2.22, -0.33] 0/5/3 | 2/2294 |
| EXC | 98.80 [98.18, 99.57] | 6.0 | 97.2 | 94.9 | 10.0/10 | 0.987 | 4.0 | 1.0 | 5.0 | 1.0 / 0.0 | -1.20 [-1.82, -0.43] 0/3/5 | 0/464 |

Of the 4 stopped tree problems, 4 have a known gap and 0 an unknown one. Largest known gap: 42.02 H.

### 5 + 1, V = 1250: what was bought

|  | settled, CNY a day | median | delivered, kWh | orders | customers | hours | days without an order | mean share of the cap, % | hours at 95% of the cap or more, % | open questions, hour 0 | 12 | 23 | new leaders a day |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| PROP | 376 | 331 | 190 | 60 | 16.1 | 18.2 | 0 | 85 | 70 | 13.9 | 3.0 | 2.2 | 2.25 |
| RAND-H | 375 | 331 | 163 | 86 | 30.6 | 18.2 | 0 | 72 | 38 | 13.9 | 8.8 | 6.0 | 0.75 |
| EXC | 375 | 330 | 205 | 170 | 34.0 | 18.2 | 0 | 90 | 76 | 13.9 | 8.1 | 6.0 | 0.88 |

### 5 + 1, V = 1250: how PROP's order problems ended

|  | order problems | proved within 1%, % | stopped, gap known | median of the known gaps, % | 90% of them below, % | known gaps of 100%: no order better than none was found | stopped without a finite bound: gap unknown | of the stopped, ended by the solver's own failure and not by time |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| PROP | 192 | 28 | 137 | 84 | 100 | 15 | 1 (1%) | 0 |

RAND-H draws its offers and solves nothing; the two problems that EXC solves in an hour are counted by matched.py.

### 5 + 1, V = 1250: PROP less each rule, and how well the spending matches

| rule | MAST, points | complete paths, points | fewer misplaced with PROP, % [95%] | ratio of a day: median | registered limit 0.95, on the days | lowest day | days below 0.95 | ratio of a case: median | lowest case | cases below 0.95 | cases where PROP bought nothing (no ratio) | cases with a ratio of 0.95 to 1.05 | MAST in these cases, points |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| RAND-H | +1.29 [+0.33, +2.22] 5/0/3 | +15.10 [+0.49, +29.37] 5/0/3 | 100 [100, 100] | 1.000 | met | 0.985 | 0 of 40 | 1.000 | 0.993 | 0 of 8 | 0 | 8 | +1.29 [+0.33, +2.22] 5/0/3 |
| EXC | +1.20 [+0.43, +1.82] 3/0/5 | +2.81 [+0.84, +4.50] 3/0/5 | 100 [100, 100] | 1.000 | met | 0.997 | 0 of 8 | 1.000 | 0.997 | 0 of 8 | 0 | 8 | +1.20 [+0.43, +1.82] 3/0/5 |

### 5 + 1, V = 1250: counts of PROP less those of each rule, over all cases [95%] (added 2027-01-02, after two values had been read)

| rule | cabinet lines found | found and certified | certified wrongly | trees without error |
|---|---:|---:|---:|---:|
| RAND-H | +2.2 [+0.0, +4.4] | +1.4 [+0.0, +3.0] | -0.2 [-0.6, +0.0] | +3.0 [+0.8, +5.2] |
| EXC | +0.0 [+0.0, +0.0] | +2.0 [+0.0, +4.0] | +0.0 [+0.0, +0.0] | +3.0 [+1.0, +4.0] |

### 5 + 1, V = 312.5: PROP and the two rules at its spending (reference: PROP)

|  | MAST, % [95%] | misplaced | complete paths, % | behind cabinets, % | cabinet lines | F1 | true lines missed | false lines | exact trees | certified: correct / wrong | less the reference, points, better/worse/equal | tree problems stopped |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| NOORD | 96.99 [95.24, 99.08] | 15.0 | 74.7 | 56.9 | 6.0/10 | 0.966 | 9.0 | 4.0 | 3.0 | 1.0 / 0.0 | -2.81 [-4.37, -0.92] 0/4/4 | 2/503 |
| PROP | 99.80 [99.46, 100.00] | 1.0 | 94.8 | 92.0 | 9.0/10 | 0.993 | 2.0 | 1.0 | 7.0 | 2.0 / 0.0 | - | 0/403 |
| RAND-H | 98.27 [97.69, 99.31] | 8.6 | 87.7 | 78.8 | 8.4/10 | 0.977 | 6.0 | 2.6 | 4.0 | 1.8 / 0.0 | -1.53 [-2.00, -0.67] 1/5/2 | 2/2501 |
| EXC | 97.39 [96.65, 97.97] | 13.0 | 83.7 | 72.8 | 8.0/10 | 0.974 | 7.0 | 2.0 | 3.0 | 1.0 / 0.0 | -2.41 [-3.32, -1.93] 1/5/2 | 1/464 |

Of the 5 stopped tree problems, 5 have a known gap and 0 an unknown one. Largest known gap: 42.02 H.

### 5 + 1, V = 312.5: what was bought

|  | settled, CNY a day | median | delivered, kWh | orders | customers | hours | days without an order | mean share of the cap, % | hours at 95% of the cap or more, % | open questions, hour 0 | 12 | 23 | new leaders a day |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| PROP | 176 | 144 | 98 | 29 | 11.0 | 10.9 | 0 | 75 | 49 | 13.9 | 3.6 | 2.4 | 2.12 |
| RAND-H | 176 | 144 | 83 | 45 | 21.9 | 10.9 | 0 | 62 | 29 | 13.9 | 8.8 | 6.2 | 0.68 |
| EXC | 176 | 144 | 104 | 91 | 28.8 | 10.9 | 0 | 78 | 66 | 13.9 | 10.6 | 7.8 | 0.75 |

### 5 + 1, V = 312.5: how PROP's order problems ended

|  | order problems | proved within 1%, % | stopped, gap known | median of the known gaps, % | 90% of them below, % | known gaps of 100%: no order better than none was found | stopped without a finite bound: gap unknown | of the stopped, ended by the solver's own failure and not by time |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| PROP | 192 | 27 | 126 | 99 | 100 | 51 | 15 (8%) | 0 |

RAND-H draws its offers and solves nothing; the two problems that EXC solves in an hour are counted by matched.py.

### 5 + 1, V = 312.5: PROP less each rule, and how well the spending matches

| rule | MAST, points | complete paths, points | fewer misplaced with PROP, % [95%] | ratio of a day: median | registered limit 0.95, on the days | lowest day | days below 0.95 | ratio of a case: median | lowest case | cases below 0.95 | cases where PROP bought nothing (no ratio) | cases with a ratio of 0.95 to 1.05 | MAST in these cases, points |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| RAND-H | +1.53 [+0.67, +2.00] 5/1/2 | +7.07 [+2.51, +13.39] 5/1/2 | 88 [74, 100] | 0.999 | met | 0.994 | 0 of 40 | 0.999 | 0.997 | 0 of 8 | 0 | 8 | +1.53 [+0.67, +2.00] 5/1/2 |
| EXC | +2.41 [+1.93, +3.32] 5/1/2 | +11.04 [+3.10, +28.35] 5/1/2 | 92 [80, 100] | 1.000 | met | 0.996 | 0 of 8 | 1.000 | 0.996 | 0 of 8 | 0 | 8 | +2.41 [+1.93, +3.32] 5/1/2 |

### 5 + 1, V = 312.5: counts of PROP less those of each rule, over all cases [95%] (added 2027-01-02, after two values had been read)

| rule | cabinet lines found | found and certified | certified wrongly | trees without error |
|---|---:|---:|---:|---:|
| RAND-H | +0.6 [+0.0, +1.2] | +0.2 [+0.0, +0.6] | +0.0 [+0.0, +0.0] | +3.0 [+0.8, +5.2] |
| EXC | +1.0 [+0.0, +3.0] | +1.0 [+0.0, +3.0] | +0.0 [+0.0, +0.0] | +4.0 [+1.0, +7.0] |

### 5 + 1: missing evidence or a missed tree? The rules' trees with an error, scored against the true tree on their own readings

| rule and setting | days | with an error | the readings prefer the wrong tree | the search missed the true tree | misplaced in the days with a missed tree (mean of the repetitions) | PROP less the rule, all days: MAST, points | without the days with a missed tree: MAST, points | complete paths, points | cases left |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| RAND-H, V = 20000 | 40 | 14 | 8 | 6 | 2.0 of 4.8 | +0.76 [+0.17, +1.71] 5/1/2 | +0.36 [-0.47, +1.65] 3/1/4 | +8.51 [-0.81, +22.75] 3/1/4 | 8 |
| EXC, V = 20000 | 8 | 4 | 4 | 0 | 0.0 of 7.0 | +1.20 [-0.41, +2.78] 4/1/3 | +1.20 [-0.41, +2.78] 4/1/3 | +19.08 [-0.81, +38.49] 4/1/3 | 8 |
| RAND-H, V = 5000 | 40 | 14 | 11 | 3 | 0.8 of 4.8 | +0.96 [+0.39, +1.58] 5/0/3 | +0.86 [+0.31, +1.48] 3/0/5 | +7.80 [+0.91, +14.52] 3/0/5 | 8 |
| EXC, V = 5000 | 8 | 2 | 1 | 1 | 1.0 of 2.0 | +0.40 [+0.00, +0.83] 2/0/6 | +0.23 [+0.00, +0.71] 1/0/6 | +0.70 [+0.00, +2.13] 1/0/6 | 7 |
| RAND-H, V = 1250 | 40 | 15 | 11 | 4 | 2.4 of 6.4 | +1.29 [+0.33, +2.22] 5/0/3 | +0.93 [+0.33, +1.69] 5/0/3 | +13.08 [+0.49, +25.38] 5/0/3 | 8 |
| EXC, V = 1250 | 8 | 3 | 2 | 1 | 2.0 of 6.0 | +1.20 [+0.43, +1.82] 3/0/5 | +0.93 [+0.00, +1.76] 2/0/5 | +1.63 [+0.00, +2.78] 2/0/5 | 7 |
| RAND-H, V = 312.5 | 40 | 20 | 16 | 4 | 0.8 of 8.6 | +1.53 [+0.67, +2.00] 5/1/2 | +1.37 [+0.65, +1.90] 4/1/3 | +6.43 [+1.63, +12.80] 4/1/3 | 8 |
| EXC, V = 312.5 | 8 | 5 | 3 | 2 | 3.0 of 13.0 | +2.41 [+1.93, +3.32] 5/1/2 | +2.40 [+0.96, +3.49] 3/1/2 | +12.80 [+1.60, +32.37] 3/1/2 | 6 |

### 5 + 1: is PROP's lead over a rule larger when less is spent?

| rule and setting | change of the lead, points | the same without the days with a missed tree |
|---|---:|---:|
| RAND-H: V = 5000 against V = 20000 | +0.20 [-0.19, +0.58] 2/1/5 | +0.50 [-0.19, +1.42] 3/1/4 |
| EXC: V = 5000 against V = 20000 | -0.80 [-2.71, +0.98] 1/3/4 | -1.40 [-2.92, +0.00] 0/3/4 |
| RAND-H: V = 1250 against V = 20000 | +0.52 [+0.00, +1.19] 4/1/3 | +0.57 [-0.07, +1.05] 4/1/3 |
| EXC: V = 1250 against V = 20000 | +0.00 [-1.19, +1.56] 1/3/4 | -0.70 [-1.19, +0.00] 0/3/4 |
| RAND-H: V = 312.5 against V = 20000 | +0.76 [+0.00, +1.34] 5/2/1 | +1.00 [+0.00, +1.76] 5/2/1 |
| EXC: V = 312.5 against V = 20000 | +1.20 [-0.72, +2.70] 4/2/2 | +0.53 [-0.99, +2.33] 2/2/2 |
