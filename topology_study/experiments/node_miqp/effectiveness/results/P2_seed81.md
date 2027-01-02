# P2 at V = 5,000 and V = 1,250, M cases, seed 81: tables (V = 20,000: stored days)

Made by eff_read.py. Development cases; the text is in the report.

### 5 + 1, V = 20000: PROP and the two rules at its spending (reference: PROP)

|  | MAST, % [95%] | misplaced | complete paths, % | behind cabinets, % | cabinet lines | F1 | true lines missed | false lines | exact trees | certified: correct / wrong | less the reference, points, better/worse/equal | tree problems stopped |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| NOORD | 96.99 [95.24, 99.08] | 15.0 | 74.7 | 56.9 | 6.0/10 | 0.966 | 9.0 | 4.0 | 3.0 | 1.0 / 0.0 | -2.81 [-4.76, -0.81] 0/4/4 | 2/503 |
| PROP | 99.80 [99.42, 100.00] | 1.0 | 99.6 | 99.3 | 10.0/10 | 0.998 | 0.0 | 1.0 | 7.0 | 5.0 / 0.0 | - | 0/349 |
| RAND-H | 99.04 [98.25, 99.77] | 4.8 | 89.4 | 81.6 | 8.6/10 | 0.986 | 3.4 | 1.4 | 5.2 | 2.0 / 0.2 | -0.76 [-1.71, -0.17] 1/5/2 | 0/2108 |
| EXC | 98.59 [97.22, 100.00] | 7.0 | 80.5 | 66.3 | 7.0/10 | 0.976 | 6.0 | 3.0 | 4.0 | 2.0 / 0.0 | -1.20 [-2.78, +0.41] 1/4/3 | 1/457 |

Of the 3 stopped tree problems, 0 ended without a known gap. Largest known gap: 46.80 H.

### 5 + 1, V = 20000: what was bought

|  | settled, CNY a day | median | delivered, kWh | orders | customers | hours | days without an order | mean share of the cap, % | hours at 95% of the cap or more, % | open questions, hour 0 | 12 | 23 | new leaders a day | order problems proved, % | gap of the stopped, median |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| PROP | 608 | 595 | 268 | 89 | 21.6 | 23.2 | 0 | 95 | 90 | 13.9 | 2.8 | 2.0 | 2.25 | 23 | 0.69 |
| RAND-H | 604 | 585 | 236 | 121 | 34.6 | 23.2 | 0 | 84 | 61 | 13.9 | 8.1 | 5.9 | 0.90 | - | - |
| EXC | 608 | 594 | 269 | 229 | 35.8 | 23.2 | 0 | 95 | 90 | 13.9 | 6.5 | 4.9 | 1.12 | - | - |

### 5 + 1, V = 20000: PROP less each rule, and how well the spending matches

| rule | MAST, points | complete paths, points | fewer misplaced with PROP, % [95%] | settled / PROP's settled, median over the days | registered limit 0.95 | days below 0.95, % | lowest | cases where PROP bought nothing | cases whose mean ratio lies in 0.95 to 1.05 | MAST in these cases, points |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| RAND-H | +0.76 [+0.17, +1.71] 5/1/2 | +10.20 [+0.49, +22.75] 5/1/2 | 79 [44, 100] | 1.000 | met | 5 | 0.93 | 0 | 8 | +0.76 [+0.17, +1.71] 5/1/2 |
| EXC | +1.20 [-0.41, +2.78] 4/1/3 | +19.08 [-0.81, +38.49] 4/1/3 | 86 [0, 100] | 1.000 | met | 0 | 1.00 | 0 | 8 | +1.20 [-0.41, +2.78] 4/1/3 |

### 5 + 1, V = 5000: PROP and the two rules at its spending (reference: PROP)

|  | MAST, % [95%] | misplaced | complete paths, % | behind cabinets, % | cabinet lines | F1 | true lines missed | false lines | exact trees | certified: correct / wrong | less the reference, points, better/worse/equal | tree problems stopped |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| NOORD | 96.99 [95.24, 99.08] | 15.0 | 74.7 | 56.9 | 6.0/10 | 0.966 | 9.0 | 4.0 | 3.0 | 1.0 / 0.0 | -3.01 [-4.76, -0.92] 0/5/3 | 2/503 |
| PROP | 100.00 [100.00, 100.00] | 0.0 | 100.0 | 100.0 | 10.0/10 | 1.000 | 0.0 | 0.0 | 8.0 | 4.0 / 0.0 | - | 0/378 |
| RAND-H | 99.04 [98.42, 99.61] | 4.8 | 91.0 | 84.4 | 8.8/10 | 0.987 | 3.4 | 1.4 | 5.2 | 2.0 / 0.2 | -0.96 [-1.58, -0.39] 0/5/3 | 0/2167 |
| EXC | 99.60 [99.17, 100.00] | 2.0 | 98.6 | 97.5 | 10.0/10 | 0.994 | 2.0 | 0.0 | 6.0 | 2.0 / 0.0 | -0.40 [-0.83, +0.00] 0/2/6 | 0/462 |

Of the 2 stopped tree problems, 0 ended without a known gap. Largest known gap: 42.02 H.

### 5 + 1, V = 5000: what was bought

|  | settled, CNY a day | median | delivered, kWh | orders | customers | hours | days without an order | mean share of the cap, % | hours at 95% of the cap or more, % | open questions, hour 0 | 12 | 23 | new leaders a day | order problems proved, % | gap of the stopped, median |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| PROP | 528 | 553 | 243 | 76 | 20.2 | 21.5 | 0 | 93 | 85 | 13.9 | 3.0 | 2.1 | 2.25 | 14 | 0.77 |
| RAND-H | 527 | 550 | 211 | 108 | 33.6 | 21.5 | 0 | 81 | 54 | 13.9 | 8.2 | 6.3 | 0.93 | - | - |
| EXC | 527 | 553 | 249 | 196 | 34.5 | 21.5 | 0 | 95 | 87 | 13.9 | 7.0 | 4.8 | 0.88 | - | - |

### 5 + 1, V = 5000: PROP less each rule, and how well the spending matches

| rule | MAST, points | complete paths, points | fewer misplaced with PROP, % [95%] | settled / PROP's settled, median over the days | registered limit 0.95 | days below 0.95, % | lowest | cases where PROP bought nothing | cases whose mean ratio lies in 0.95 to 1.05 | MAST in these cases, points |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| RAND-H | +0.96 [+0.39, +1.58] 5/0/3 | +9.04 [+1.30, +16.59] 5/0/3 | 100 [100, 100] | 1.000 | met | 0 | 0.97 | 0 | 8 | +0.96 [+0.39, +1.58] 5/0/3 |
| EXC | +0.40 [+0.00, +0.83] 2/0/6 | +1.41 [+0.00, +2.92] 2/0/6 | 100 [100, 100] | 1.000 | met | 0 | 1.00 | 0 | 8 | +0.40 [+0.00, +0.83] 2/0/6 |

### 5 + 1, V = 1250: PROP and the two rules at its spending (reference: PROP)

|  | MAST, % [95%] | misplaced | complete paths, % | behind cabinets, % | cabinet lines | F1 | true lines missed | false lines | exact trees | certified: correct / wrong | less the reference, points, better/worse/equal | tree problems stopped |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| NOORD | 96.99 [95.24, 99.08] | 15.0 | 74.7 | 56.9 | 6.0/10 | 0.966 | 9.0 | 4.0 | 3.0 | 1.0 / 0.0 | -3.01 [-4.76, -0.92] 0/5/3 | 2/503 |
| PROP | 100.00 [100.00, 100.00] | 0.0 | 100.0 | 100.0 | 10.0/10 | 1.000 | 0.0 | 0.0 | 8.0 | 3.0 / 0.0 | - | 0/390 |
| RAND-H | 98.71 [97.78, 99.67] | 6.4 | 84.9 | 74.0 | 7.8/10 | 0.981 | 4.6 | 2.4 | 5.0 | 1.6 / 0.2 | -1.29 [-2.22, -0.33] 0/5/3 | 2/2294 |
| EXC | 98.80 [98.18, 99.57] | 6.0 | 97.2 | 94.9 | 10.0/10 | 0.987 | 4.0 | 1.0 | 5.0 | 1.0 / 0.0 | -1.20 [-1.82, -0.43] 0/3/5 | 0/464 |

Of the 4 stopped tree problems, 0 ended without a known gap. Largest known gap: 42.02 H.

### 5 + 1, V = 1250: what was bought

|  | settled, CNY a day | median | delivered, kWh | orders | customers | hours | days without an order | mean share of the cap, % | hours at 95% of the cap or more, % | open questions, hour 0 | 12 | 23 | new leaders a day | order problems proved, % | gap of the stopped, median |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| PROP | 376 | 331 | 190 | 60 | 16.1 | 18.2 | 0 | 85 | 70 | 13.9 | 3.0 | 2.2 | 2.25 | 28 | 0.84 |
| RAND-H | 375 | 331 | 163 | 86 | 30.6 | 18.2 | 0 | 72 | 38 | 13.9 | 8.8 | 6.0 | 0.75 | - | - |
| EXC | 375 | 330 | 205 | 170 | 34.0 | 18.2 | 0 | 90 | 76 | 13.9 | 8.1 | 6.0 | 0.88 | - | - |

### 5 + 1, V = 1250: PROP less each rule, and how well the spending matches

| rule | MAST, points | complete paths, points | fewer misplaced with PROP, % [95%] | settled / PROP's settled, median over the days | registered limit 0.95 | days below 0.95, % | lowest | cases where PROP bought nothing | cases whose mean ratio lies in 0.95 to 1.05 | MAST in these cases, points |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| RAND-H | +1.29 [+0.33, +2.22] 5/0/3 | +15.10 [+0.49, +29.37] 5/0/3 | 100 [100, 100] | 1.000 | met | 0 | 0.99 | 0 | 8 | +1.29 [+0.33, +2.22] 5/0/3 |
| EXC | +1.20 [+0.43, +1.82] 3/0/5 | +2.81 [+0.84, +4.50] 3/0/5 | 100 [100, 100] | 1.000 | met | 0 | 1.00 | 0 | 8 | +1.20 [+0.43, +1.82] 3/0/5 |

### 5 + 1: missing evidence or a missed tree? The rules' trees with an error, scored against the true tree on their own readings

| rule and setting | days | with an error | the readings prefer the wrong tree | the search missed the true tree | misplaced in the days with a missed tree (mean of the repetitions) | PROP less the rule, all days: MAST, points | without the days with a missed tree: MAST, points | complete paths, points | cases left |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| RAND-H, V = 20000 | 40 | 14 | 8 | 6 | 2.0 of 4.8 | +0.76 [+0.17, +1.71] 5/1/2 | +0.36 [-0.47, +1.65] 3/1/4 | +8.51 [-0.81, +22.75] 3/1/4 | 8 |
| EXC, V = 20000 | 8 | 4 | 4 | 0 | 0.0 of 7.0 | +1.20 [-0.41, +2.78] 4/1/3 | +1.20 [-0.41, +2.78] 4/1/3 | +19.08 [-0.81, +38.49] 4/1/3 | 8 |
| RAND-H, V = 5000 | 40 | 14 | 11 | 3 | 0.8 of 4.8 | +0.96 [+0.39, +1.58] 5/0/3 | +0.86 [+0.31, +1.48] 3/0/5 | +7.80 [+0.91, +14.52] 3/0/5 | 8 |
| EXC, V = 5000 | 8 | 2 | 1 | 1 | 1.0 of 2.0 | +0.40 [+0.00, +0.83] 2/0/6 | +0.23 [+0.00, +0.71] 1/0/6 | +0.70 [+0.00, +2.13] 1/0/6 | 7 |
| RAND-H, V = 1250 | 40 | 15 | 11 | 4 | 2.4 of 6.4 | +1.29 [+0.33, +2.22] 5/0/3 | +0.93 [+0.33, +1.69] 5/0/3 | +13.08 [+0.49, +25.38] 5/0/3 | 8 |
| EXC, V = 1250 | 8 | 3 | 2 | 1 | 2.0 of 6.0 | +1.20 [+0.43, +1.82] 3/0/5 | +0.93 [+0.00, +1.76] 2/0/5 | +1.63 [+0.00, +2.78] 2/0/5 | 7 |

### 5 + 1: is PROP's lead over a rule larger when less is spent?

| rule and setting | change of the lead, points | the same without the days with a missed tree |
|---|---:|---:|
| RAND-H: V = 5000 against V = 20000 | +0.20 [-0.19, +0.58] 2/1/5 | +0.50 [-0.19, +1.42] 3/1/4 |
| EXC: V = 5000 against V = 20000 | -0.80 [-2.71, +0.98] 1/3/4 | -1.40 [-2.92, +0.00] 0/3/4 |
| RAND-H: V = 1250 against V = 20000 | +0.52 [+0.00, +1.19] 4/1/3 | +0.57 [-0.07, +1.05] 4/1/3 |
| EXC: V = 1250 against V = 20000 | +0.00 [-1.19, +1.56] 1/3/4 | -0.70 [-1.19, +0.00] 0/3/4 |
