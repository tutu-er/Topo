# P1, M cases, seeds 81 to 86: tables

Made by eff_read.py. Development cases; the text is in the report.

Without the records of V = 19.53125 and 78.125 (not given).

### P1: accuracy at every value of the evidence (reference: V = 20,000)

|  | MAST, % [95%] | misplaced | complete paths, % | behind cabinets, % | cabinet lines | F1 | true lines missed | false lines | exact trees | certified: correct / wrong | less the reference, points, better/worse/equal | tree problems stopped |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| NOORD | 96.65 [95.37, 97.80] | 100.0 | 76.2 | 59.7 | 40.0/60 | 0.960 | 61.0 | 27.0 | 16.0 | 11.0 / 0.0 | -2.84 [-4.08, -1.76] 0/27/21 | 11/3417 |
| V = 312.5 | 99.50 [99.01, 99.83] | 15.0 | 92.5 | 87.3 | 53.0/60 | 0.991 | 12.0 | 7.0 | 39.0 | 22.0 / 1.0 | +0.00 [-0.30, +0.29] 2/2/44 | 0/2387 |
| V = 625 | 99.33 [98.82, 99.73] | 20.0 | 91.5 | 85.2 | 52.0/60 | 0.991 | 13.0 | 8.0 | 37.0 | 20.0 / 1.0 | -0.17 [-0.44, +0.03] 1/3/44 | 0/2308 |
| V = 1250 | 99.36 [98.82, 99.80] | 19.0 | 92.6 | 87.4 | 53.0/60 | 0.991 | 13.0 | 7.0 | 39.0 | 22.0 / 0.0 | -0.13 [-0.41, +0.10] 2/3/43 | 0/2167 |
| V = 2500 | 99.63 [99.32, 99.90] | 11.0 | 95.1 | 91.5 | 55.0/60 | 0.995 | 8.0 | 5.0 | 41.0 | 26.0 / 0.0 | +0.13 [+0.00, +0.31] 3/0/45 | 0/2161 |
| V = 5000 | 99.63 [99.32, 99.90] | 11.0 | 95.1 | 91.5 | 55.0/60 | 0.995 | 8.0 | 5.0 | 41.0 | 29.0 / 0.0 | +0.13 [+0.00, +0.31] 3/0/45 | 0/2080 |
| V = 20000 | 99.50 [99.18, 99.77] | 15.0 | 93.7 | 89.2 | 54.0/60 | 0.993 | 10.0 | 7.0 | 38.0 | 30.0 / 0.0 | +0.00 [+0.00, +0.00] 0/0/48 | 0/2182 |
| V = 80000 | 99.56 [99.30, 99.80] | 13.0 | 93.8 | 89.2 | 54.0/60 | 0.993 | 9.0 | 7.0 | 39.0 | 32.0 / 1.0 | +0.07 [+0.00, +0.21] 1/0/47 | 0/2192 |

Of the 11 stopped tree problems, 0 ended without a known gap. Largest known gap: 90.17 H.

### P1: what was bought

|  | settled, CNY a day | median | delivered, kWh | orders | customers | hours | days without an order | mean share of the cap, % | hours at 95% of the cap or more, % | open questions, hour 0 | 12 | 23 | new leaders a day | order problems proved, % | gap of the stopped, median |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| V = 312.5 | 181 | 131 | 103 | 29 | 11.8 | 10.2 | 0 | 80 | 56 | 12.7 | 3.8 | 2.6 | 2.19 | 39 | 0.99 |
| V = 625 | 228 | 164 | 123 | 36 | 14.0 | 11.8 | 0 | 84 | 63 | 12.7 | 3.9 | 2.5 | 2.25 | 38 | 0.94 |
| V = 1250 | 322 | 252 | 166 | 51 | 16.3 | 15.7 | 0 | 85 | 70 | 12.7 | 3.7 | 2.2 | 2.15 | 32 | 0.89 |
| V = 2500 | 408 | 346 | 197 | 60 | 18.3 | 17.4 | 0 | 92 | 78 | 12.7 | 3.5 | 2.2 | 2.23 | 29 | 0.85 |
| V = 5000 | 467 | 483 | 213 | 66 | 19.0 | 19.0 | 0 | 91 | 80 | 12.7 | 3.4 | 2.0 | 2.29 | 26 | 0.78 |
| V = 20000 | 560 | 571 | 247 | 78 | 20.6 | 21.5 | 0 | 94 | 84 | 12.7 | 3.4 | 2.1 | 2.23 | 23 | 0.78 |
| V = 80000 | 609 | 608 | 258 | 84 | 22.0 | 22.5 | 0 | 94 | 85 | 12.7 | 3.2 | 2.2 | 2.31 | 21 | 0.68 |

### P1: the trees with an error, scored against the true tree on their own readings (H less the truth's)

|  | trees with an error | the readings prefer the wrong tree | the search missed the true tree | median | lowest | highest |
|---|---:|---:|---:|---:|---:|---:|
| NOORD | 32 | 24 | 8 | -2.2 | -11.9 | +14.8 |
| V = 312.5 | 9 | 9 | 0 | -2.7 | -4.7 | -0.1 |
| V = 625 | 11 | 11 | 0 | -2.0 | -5.0 | -0.4 |
| V = 1250 | 9 | 7 | 2 | -2.4 | -4.6 | +24.9 |
| V = 2500 | 7 | 7 | 0 | -3.8 | -4.6 | -1.2 |
| V = 5000 | 7 | 7 | 0 | -3.9 | -4.5 | -1.0 |
| V = 20000 | 10 | 10 | 0 | -2.6 | -4.6 | -0.8 |
| V = 80000 | 9 | 9 | 0 | -1.8 | -4.6 | -0.5 |

### P1: from one setting to the next

| step | settled, CNY a day | customers placed right | MAST, points | complete paths, points | CNY for each more customer placed right | the step |
|---|---:|---:|---:|---:|---:|---:|
| NOORD to V = 312.5 | +181 | +85 | +2.84 [+1.80, +4.05] 27/0/21 | +16.27 [+9.77, +22.91] 26/0/22 | 102 | improves |
| V = 312.5 to V = 625 | +48 | -5 | -0.17 [-0.42, +0.00] 1/3/44 | -1.00 [-2.57, +0.00] 1/3/44 | - | no change shown |
| V = 625 to V = 1250 | +94 | +1 | +0.03 [-0.07, +0.14] 2/1/45 | +1.10 [-2.44, +5.07] 2/1/45 | 4,505 | no change shown |
| V = 1250 to V = 2500 | +86 | +8 | +0.27 [+0.03, +0.56] 4/0/44 | +2.51 [+0.10, +5.97] 4/0/44 | 513 | improves |
| V = 2500 to V = 5000 | +60 | +0 | +0.00 [+0.00, +0.00] 0/0/48 | +0.00 [+0.00, +0.00] 0/0/48 | - | no change shown |
| V = 5000 to V = 20000 | +93 | -4 | -0.13 [-0.31, +0.00] 0/3/45 | -1.41 [-4.11, +0.00] 0/3/45 | - | no change shown |
| V = 20000 to V = 80000 | +50 | +2 | +0.07 [+0.00, +0.21] 1/0/47 | +0.10 [+0.00, +0.31] 1/0/47 | 1,191 | no change shown |

### P1: counts less those of V = 20,000 [95%] (added after the results were seen)

|  | cabinet lines found and certified | cabinet lines found | trees without error |
|---|---:|---:|---:|
| NOORD | -19 [-27, -11] | -14 [-22, -7] | -22 [-29, -15] |
| V = 312.5 | -8 [-15, -2] | -1 [-4, +2] | +1 [-2, +4] |
| V = 625 | -10 [-18, -2] | -2 [-5, +0] | -1 [-4, +2] |
| V = 1250 | -8 [-16, +1] | -1 [-4, +2] | +1 [-2, +4] |
| V = 2500 | -4 [-9, +0] | +1 [+0, +3] | +3 [+0, +6] |
| V = 5000 | -1 [-5, +3] | +1 [+0, +3] | +3 [+0, +6] |
| V = 80000 | +2 [+0, +5] | +0 [+0, +0] | +1 [+0, +3] |

### P1: gain over NOORD and its price

|  | MAST, points | the same without the 8 cases in which NOORD's search missed the true tree | fewer misplaced, % [95%] | CNY for each more customer placed right [95%] | settled, all cases | cases whose start has no error (the truth is needed to know) | the others |
|---|---:|---:|---:|---:|---:|---:|---:|
| V = 312.5 | +2.84 [+1.80, +4.05] 27/0/21 | +2.53 [+1.44, +3.73] 19/0/21 | 85 [71, 94] | 102 [80, 141] | 181 (48) | 50 (6) | 199 (42) |
| V = 625 | +2.68 [+1.62, +3.91] 27/0/21 | +2.32 [+1.24, +3.55] 19/0/21 | 80 [64, 91] | 137 [100, 212] | 228 (48) | 78 (6) | 250 (42) |
| V = 1250 | +2.71 [+1.63, +3.95] 28/1/19 | +2.36 [+1.25, +3.62] 20/1/19 | 81 [64, 93] | 191 [137, 303] | 322 (48) | 138 (6) | 348 (42) |
| V = 2500 | +2.98 [+1.91, +4.19] 30/0/18 | +2.69 [+1.60, +3.92] 22/0/18 | 89 [80, 96] | 220 [159, 334] | 408 (48) | 279 (6) | 426 (42) |
| V = 5000 | +2.98 [+1.91, +4.19] 30/0/18 | +2.69 [+1.60, +3.92] 22/0/18 | 89 [80, 96] | 252 [178, 389] | 467 (48) | 380 (6) | 480 (42) |
| V = 20000 | +2.84 [+1.76, +4.08] 27/0/21 | +2.57 [+1.46, +3.81] 20/0/20 | 85 [74, 93] | 316 [224, 502] | 560 (48) | 556 (6) | 560 (42) |
| V = 80000 | +2.91 [+1.79, +4.17] 27/0/21 | +2.57 [+1.46, +3.81] 20/0/20 | 87 [77, 94] | 336 [234, 544] | 609 (48) | 641 (6) | 605 (42) |

### P1: five ordinary days and one day at each setting, less ordinary days only

|  | less 6 ordinary days (93 misplaced), MAST, points | less 8 ordinary days (41 misplaced), MAST, points |
|---|---:|---:|
| NOORD | -0.23 [-0.95, +0.38] 2/4/42 | -1.97 [-3.05, -1.02] 0/21/27 |
| V = 312.5 | +2.61 [+1.79, +3.47] 28/0/20 | +0.87 [+0.39, +1.34] 16/5/27 |
| V = 625 | +2.44 [+1.64, +3.29] 28/0/20 | +0.70 [+0.30, +1.11] 15/4/29 |
| V = 1250 | +2.48 [+1.67, +3.33] 29/1/18 | +0.74 [+0.33, +1.15] 15/4/29 |
| V = 2500 | +2.74 [+1.94, +3.56] 31/0/17 | +1.00 [+0.56, +1.44] 17/2/29 |
| V = 5000 | +2.74 [+1.94, +3.56] 31/0/17 | +1.00 [+0.56, +1.44] 17/2/29 |
| V = 20000 | +2.61 [+1.78, +3.46] 28/0/20 | +0.87 [+0.44, +1.30] 15/3/30 |
| V = 80000 | +2.68 [+1.82, +3.56] 28/0/20 | +0.94 [+0.47, +1.41] 16/3/29 |

Of the money at V = 312.5, the share in hours whose orders pay on average at a lower V: V = 156.25: 70%, V = 78.125: 55%, V = 39.0625: 41%, V = 19.53125: 26% (added after the results were seen).

**Lowest setting practically comparable with V = 20,000** (it and every setting up to 20,000: the MAST interval above -0.5 points, complete paths not shown worse): V = 312.5, 181 CNY a day, 15 misplaced.

With half that limit (it and every setting up to 20,000: the MAST interval above -0.25 points, complete paths not shown worse): V = 2500, 408 CNY a day, 11 misplaced.
