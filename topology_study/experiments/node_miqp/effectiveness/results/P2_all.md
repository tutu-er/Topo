# P2, M cases, seeds 81 to 86: tables

Made by eff_read.py. Development cases; the text is in the report.

Without the days of the rules after 5 ordinary days at V = 312.5 (not given).

**How the money is matched.** The target of an hour is PROP's settled money of that hour plus what the rule's earlier hours left of their targets (the carry). One hour of a rule can therefore settle more than PROP did in that hour, but the rule's money from the start of the day to any hour is never above PROP's. Orders are placed only in hours in which PROP placed orders; what is left after the last of them is not spent. *Ratio of a day:* one rule day's settled money over that of the PROP day it was planned from (RAND-H: five days in a case). *Ratio of a case:* the mean settled money of its repetitions over PROP's. The registered limit is on the days, the second reading on the cases.

### 5 + 1, V = 20000: PROP and the two rules at its spending (reference: PROP)

|  | MAST, % [95%] | misplaced | complete paths, % | behind cabinets, % | cabinet lines | F1 | true lines missed | false lines | exact trees | certified: correct / wrong | less the reference, points, better/worse/equal | tree problems stopped |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| NOORD | 96.65 [95.37, 97.80] | 100.0 | 76.2 | 59.7 | 40.0/60 | 0.960 | 61.0 | 27.0 | 16.0 | 11.0 / 0.0 | -2.84 [-4.08, -1.76] 0/27/21 | 11/3417 |
| PROP | 99.50 [99.18, 99.77] | 15.0 | 93.7 | 89.2 | 54.0/60 | 0.993 | 10.0 | 7.0 | 38.0 | 30.0 / 0.0 | - | 0/2182 |
| RAND-H | 98.71 [98.23, 99.16] | 38.6 | 87.8 | 79.2 | 49.0/60 | 0.983 | 23.8 | 14.0 | 30.4 | 16.4 / 0.4 | -0.79 [-1.14, -0.45] 6/23/19 | 4/13629 |
| EXC | 98.19 [97.18, 99.03] | 54.0 | 82.5 | 71.2 | 45.0/60 | 0.975 | 32.0 | 22.0 | 26.0 | 13.0 / 0.0 | -1.31 [-2.19, -0.56] 2/18/28 | 4/2837 |

Of the 19 stopped tree problems, 19 have a known gap and 0 an unknown one. Largest known gap: 90.17 H.

### 5 + 1, V = 20000: what was bought

|  | settled, CNY a day | median | delivered, kWh | orders | customers | hours | days without an order | mean share of the cap, % | hours at 95% of the cap or more, % | open questions, hour 0 | 12 | 23 | new leaders a day |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| PROP | 560 | 571 | 247 | 78 | 20.6 | 21.5 | 0 | 94 | 84 | 12.7 | 3.4 | 2.1 | 2.23 |
| RAND-H | 555 | 569 | 220 | 112 | 34.6 | 21.5 | 0 | 84 | 59 | 12.7 | 8.2 | 5.5 | 1.14 |
| EXC | 559 | 569 | 251 | 210 | 36.5 | 21.5 | 0 | 95 | 87 | 12.7 | 8.6 | 5.8 | 1.15 |

### 5 + 1, V = 20000: how PROP's order problems ended

|  | order problems | proved within 1%, % | stopped, gap known | median of the known gaps, % | 90% of them below, % | known gaps of 100%: no order better than none was found | stopped without a finite bound: gap unknown | of the stopped, ended by the solver's own failure and not by time |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| PROP | 1098 | 23 | 845 | 78 | 97 | 15 | 0 (0%) | 0 |

RAND-H draws its offers and solves nothing; the two problems that EXC solves in an hour are counted by matched.py.

### 5 + 1, V = 20000: PROP less each rule, and how well the spending matches

| rule | MAST, points | complete paths, points | fewer misplaced with PROP, % [95%] | ratio of a day: median | registered limit 0.95, on the days | lowest day | days below 0.95 | ratio of a case: median | lowest case | cases below 0.95 | cases where PROP bought nothing (no ratio) | cases with a ratio of 0.95 to 1.05 | MAST in these cases, points |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| RAND-H | +0.79 [+0.45, +1.14] 23/6/19 | +5.90 [+2.34, +9.98] 23/5/20 | 61 [43, 79] | 1.000 | met | 0.789 | 11 of 240 | 0.999 | 0.846 | 2 of 48 | 0 | 46 | +0.85 [+0.51, +1.21] 23/5/18 |
| EXC | +1.31 [+0.56, +2.19] 18/2/28 | +11.18 [+5.28, +17.70] 18/2/28 | 72 [50, 85] | 1.000 | met | 0.980 | 0 of 48 | 1.000 | 0.980 | 0 of 48 | 0 | 48 | +1.31 [+0.56, +2.19] 18/2/28 |

### 5 + 1, V = 20000: counts of PROP less those of each rule, over all cases [95%] (added 2027-01-02, after two values had been read)

| rule | cabinet lines found | found and certified | certified wrongly | trees without error |
|---|---:|---:|---:|---:|
| RAND-H | +5.0 [+1.6, +8.8] | +13.6 [+7.4, +20.0] | -0.4 [-1.0, +0.0] | +7.6 [+3.6, +11.6] |
| EXC | +9.0 [+3.0, +15.0] | +17.0 [+9.0, +25.0] | +0.0 [+0.0, +0.0] | +12.0 [+5.0, +19.0] |

### 5 + 1, V = 5000: PROP and the two rules at its spending (reference: PROP)

|  | MAST, % [95%] | misplaced | complete paths, % | behind cabinets, % | cabinet lines | F1 | true lines missed | false lines | exact trees | certified: correct / wrong | less the reference, points, better/worse/equal | tree problems stopped |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| NOORD | 96.65 [95.37, 97.80] | 100.0 | 76.2 | 59.7 | 40.0/60 | 0.960 | 61.0 | 27.0 | 16.0 | 11.0 / 0.0 | -2.98 [-4.19, -1.91] 0/30/18 | 11/3417 |
| PROP | 99.63 [99.32, 99.90] | 11.0 | 95.1 | 91.5 | 55.0/60 | 0.995 | 8.0 | 5.0 | 41.0 | 29.0 / 0.0 | - | 0/2080 |
| RAND-H | 98.69 [98.12, 99.21] | 39.2 | 87.5 | 78.5 | 48.6/60 | 0.982 | 26.0 | 14.4 | 30.8 | 15.6 / 0.4 | -0.94 [-1.35, -0.57] 3/24/21 | 4/14387 |
| EXC | 98.93 [98.36, 99.45] | 32.0 | 85.0 | 73.6 | 46.0/60 | 0.983 | 24.0 | 15.0 | 31.0 | 13.0 / 0.0 | -0.70 [-1.15, -0.28] 1/13/34 | 2/2856 |

Of the 17 stopped tree problems, 17 have a known gap and 0 an unknown one. Largest known gap: 90.17 H.

### 5 + 1, V = 5000: what was bought

|  | settled, CNY a day | median | delivered, kWh | orders | customers | hours | days without an order | mean share of the cap, % | hours at 95% of the cap or more, % | open questions, hour 0 | 12 | 23 | new leaders a day |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| PROP | 467 | 483 | 213 | 66 | 19.0 | 19.0 | 0 | 91 | 80 | 12.7 | 3.4 | 2.0 | 2.29 |
| RAND-H | 466 | 482 | 189 | 95 | 32.3 | 19.0 | 0 | 81 | 55 | 12.7 | 8.4 | 6.1 | 1.00 |
| EXC | 467 | 483 | 217 | 177 | 35.1 | 19.0 | 0 | 93 | 84 | 12.7 | 8.9 | 6.3 | 1.02 |

### 5 + 1, V = 5000: how PROP's order problems ended

|  | order problems | proved within 1%, % | stopped, gap known | median of the known gaps, % | 90% of them below, % | known gaps of 100%: no order better than none was found | stopped without a finite bound: gap unknown | of the stopped, ended by the solver's own failure and not by time |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| PROP | 1119 | 26 | 821 | 78 | 98 | 42 | 8 (1%) | 0 |

RAND-H draws its offers and solves nothing; the two problems that EXC solves in an hour are counted by matched.py.

### 5 + 1, V = 5000: PROP less each rule, and how well the spending matches

| rule | MAST, points | complete paths, points | fewer misplaced with PROP, % [95%] | ratio of a day: median | registered limit 0.95, on the days | lowest day | days below 0.95 | ratio of a case: median | lowest case | cases below 0.95 | cases where PROP bought nothing (no ratio) | cases with a ratio of 0.95 to 1.05 | MAST in these cases, points |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| RAND-H | +0.94 [+0.57, +1.35] 24/3/21 | +7.58 [+4.03, +11.87] 24/2/22 | 72 [56, 89] | 1.000 | met | 0.932 | 1 of 240 | 0.999 | 0.968 | 0 of 48 | 0 | 48 | +0.94 [+0.57, +1.35] 24/3/21 |
| EXC | +0.70 [+0.28, +1.15] 13/1/34 | +10.11 [+4.34, +16.57] 13/1/34 | 66 [39, 86] | 1.000 | met | 0.985 | 0 of 48 | 1.000 | 0.985 | 0 of 48 | 0 | 48 | +0.70 [+0.28, +1.15] 13/1/34 |

### 5 + 1, V = 5000: counts of PROP less those of each rule, over all cases [95%] (added 2027-01-02, after two values had been read)

| rule | cabinet lines found | found and certified | certified wrongly | trees without error |
|---|---:|---:|---:|---:|
| RAND-H | +6.4 [+2.8, +10.8] | +13.4 [+6.6, +20.6] | -0.4 [-1.0, +0.0] | +10.2 [+6.2, +14.2] |
| EXC | +9.0 [+3.0, +15.0] | +16.0 [+8.0, +25.0] | +0.0 [+0.0, +0.0] | +10.0 [+5.0, +15.0] |

### 5 + 1, V = 1250: PROP and the two rules at its spending (reference: PROP)

|  | MAST, % [95%] | misplaced | complete paths, % | behind cabinets, % | cabinet lines | F1 | true lines missed | false lines | exact trees | certified: correct / wrong | less the reference, points, better/worse/equal | tree problems stopped |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| NOORD | 96.65 [95.37, 97.80] | 100.0 | 76.2 | 59.7 | 40.0/60 | 0.960 | 61.0 | 27.0 | 16.0 | 11.0 / 0.0 | -2.71 [-3.95, -1.63] 1/28/19 | 11/3417 |
| PROP | 99.36 [98.82, 99.80] | 19.0 | 92.6 | 87.4 | 53.0/60 | 0.991 | 13.0 | 7.0 | 39.0 | 22.0 / 0.0 | - | 0/2167 |
| RAND-H | 98.20 [97.58, 98.76] | 53.8 | 84.8 | 74.8 | 47.2/60 | 0.977 | 33.2 | 18.8 | 26.0 | 12.8 / 0.4 | -1.16 [-1.55, -0.80] 2/30/16 | 5/14759 |
| EXC | 98.19 [97.35, 98.94] | 54.0 | 83.7 | 71.8 | 45.0/60 | 0.974 | 37.0 | 22.0 | 25.0 | 12.0 / 0.0 | -1.17 [-1.94, -0.51] 3/19/26 | 3/3139 |

Of the 19 stopped tree problems, 19 have a known gap and 0 an unknown one. Largest known gap: 90.17 H.

### 5 + 1, V = 1250: what was bought

|  | settled, CNY a day | median | delivered, kWh | orders | customers | hours | days without an order | mean share of the cap, % | hours at 95% of the cap or more, % | open questions, hour 0 | 12 | 23 | new leaders a day |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| PROP | 322 | 252 | 166 | 51 | 16.3 | 15.7 | 0 | 85 | 70 | 12.7 | 3.7 | 2.2 | 2.15 |
| RAND-H | 321 | 251 | 141 | 74 | 28.6 | 15.7 | 0 | 72 | 39 | 12.7 | 8.6 | 6.2 | 0.97 |
| EXC | 322 | 252 | 172 | 147 | 32.7 | 15.7 | 0 | 87 | 74 | 12.7 | 8.9 | 6.2 | 0.98 |

### 5 + 1, V = 1250: how PROP's order problems ended

|  | order problems | proved within 1%, % | stopped, gap known | median of the known gaps, % | 90% of them below, % | known gaps of 100%: no order better than none was found | stopped without a finite bound: gap unknown | of the stopped, ended by the solver's own failure and not by time |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| PROP | 1142 | 32 | 746 | 88 | 100 | 94 | 30 (3%) | 0 |

RAND-H draws its offers and solves nothing; the two problems that EXC solves in an hour are counted by matched.py.

### 5 + 1, V = 1250: PROP less each rule, and how well the spending matches

| rule | MAST, points | complete paths, points | fewer misplaced with PROP, % [95%] | ratio of a day: median | registered limit 0.95, on the days | lowest day | days below 0.95 | ratio of a case: median | lowest case | cases below 0.95 | cases where PROP bought nothing (no ratio) | cases with a ratio of 0.95 to 1.05 | MAST in these cases, points |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| RAND-H | +1.16 [+0.80, +1.55] 30/2/16 | +7.80 [+4.14, +11.81] 30/2/16 | 65 [46, 86] | 0.999 | met | 0.796 | 3 of 240 | 0.999 | 0.936 | 1 of 48 | 0 | 47 | +1.16 [+0.78, +1.55] 29/2/16 |
| EXC | +1.17 [+0.51, +1.94] 19/3/26 | +8.90 [+2.80, +16.36] 19/3/26 | 65 [37, 87] | 1.000 | met | 0.988 | 0 of 48 | 1.000 | 0.988 | 0 of 48 | 0 | 48 | +1.17 [+0.51, +1.94] 19/3/26 |

### 5 + 1, V = 1250: counts of PROP less those of each rule, over all cases [95%] (added 2027-01-02, after two values had been read)

| rule | cabinet lines found | found and certified | certified wrongly | trees without error |
|---|---:|---:|---:|---:|
| RAND-H | +5.8 [+2.6, +9.6] | +9.2 [+3.0, +16.2] | -0.4 [-1.0, +0.0] | +13.0 [+9.2, +17.0] |
| EXC | +8.0 [+2.0, +15.0] | +10.0 [+5.0, +16.0] | +0.0 [+0.0, +0.0] | +14.0 [+9.0, +19.0] |

### 5 + 1: missing evidence or a missed tree? The rules' trees with an error, scored against the true tree on their own readings

| rule and setting | days | with an error | the readings prefer the wrong tree | the search missed the true tree | misplaced in the days with a missed tree (mean of the repetitions) | PROP less the rule, all days: MAST, points | without the days with a missed tree: MAST, points | complete paths, points | cases left |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| RAND-H, V = 20000 | 240 | 88 | 65 | 23 | 9.6 of 38.6 | +0.79 [+0.45, +1.14] 23/6/19 | +0.54 [+0.17, +0.93] 18/6/24 | +4.42 [+1.24, +8.06] 17/6/25 | 48 |
| EXC, V = 20000 | 48 | 22 | 19 | 3 | 8.0 of 54.0 | +1.31 [+0.56, +2.19] 18/2/28 | +1.16 [+0.39, +2.10] 15/2/28 | +11.03 [+4.71, +17.94] 15/2/28 | 45 |
| RAND-H, V = 5000 | 240 | 86 | 70 | 16 | 6.6 of 39.2 | +0.94 [+0.57, +1.35] 24/3/21 | +0.77 [+0.38, +1.21] 20/3/25 | +6.21 [+2.95, +10.30] 19/3/26 | 48 |
| EXC, V = 5000 | 48 | 17 | 14 | 3 | 4.0 of 32.0 | +0.70 [+0.28, +1.15] 13/1/34 | +0.61 [+0.17, +1.09] 10/1/34 | +9.38 [+3.76, +15.65] 10/1/34 | 45 |
| RAND-H, V = 1250 | 240 | 110 | 83 | 27 | 16.0 of 53.8 | +1.16 [+0.80, +1.55] 30/2/16 | +0.81 [+0.48, +1.17] 23/2/23 | +5.20 [+1.24, +9.22] 24/2/22 | 48 |
| EXC, V = 1250 | 48 | 23 | 18 | 5 | 12.0 of 54.0 | +1.17 [+0.51, +1.94] 19/3/26 | +0.91 [+0.27, +1.65] 14/3/26 | +8.65 [+2.25, +16.62] 14/3/26 | 43 |

### 5 + 1: is PROP's lead over a rule larger when less is spent?

| rule and setting | change of the lead, points | the same without the days with a missed tree |
|---|---:|---:|
| RAND-H: V = 5000 against V = 20000 | +0.15 [-0.12, +0.41] 15/7/26 | +0.23 [-0.08, +0.53] 17/6/25 |
| EXC: V = 5000 against V = 20000 | -0.60 [-1.48, +0.10] 5/11/32 | -0.63 [-1.58, +0.11] 4/10/30 |
| RAND-H: V = 1250 against V = 20000 | +0.37 [+0.03, +0.71] 24/6/18 | +0.26 [-0.04, +0.55] 19/6/23 |
| EXC: V = 1250 against V = 20000 | -0.13 [-1.18, +0.70] 9/10/29 | -0.51 [-1.65, +0.36] 6/10/26 |
