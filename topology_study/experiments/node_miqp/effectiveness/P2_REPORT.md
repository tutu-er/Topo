# P2: targeted orders against the same money spent otherwise. Seed 81, V = 5,000, first results

Written 2027-01-01. Eight M cases of development seed 81, one day with orders after five ordinary days. New: RAND-H (five repetitions) and EXC, each hour settling at most what PROP settled in that hour at V = 5,000. Reused: PROP at V = 5,000, NOORD, and all three at V = 20,000.
Rules: `EXPERIMENTS.md`, "Probing effectiveness and spending". Tables: `results/P2_seed81_V5000.md`. The part at V = 1,250, where the question about low spending is decided, waits in the queue behind P1.

**Checks.** All 48 new days passed (settings, same world and start, offers and delivery, spending, day end, certificates, digests). Spending matches: the median of settled money over PROP's is 1.000 for both rules, the lowest single day is 0.97, and no day lies below the registered 0.95. So the reading on "well matched cases" is the same as on all cases. No tree problem of the new days was stopped by time.

| | settled, CNY a day | delivered, kWh | share of the cap, % | MAST, % | misplaced (of 498) | complete paths, % | cabinet lines | exact trees | certified: correct / wrong |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| NOORD | 0 | 0 | - | 96.99 | 15 | 74.7 | 6 / 10 | 3 / 8 | 1 / 0 |
| **V = 5,000:** PROP | 528 | 243 | 93 | 100 | 0 | 100 | 10 / 10 | 8 / 8 | 4 / 0 |
| RAND-H | 527 | 211 | 81 | 99.04 | 4.8 | 91.0 | 8.8 / 10 | 5.2 / 8 | 2 / 0.2 |
| EXC | 527 | 249 | 95 | 99.60 | 2 | 98.6 | 10 / 10 | 6 / 8 | 2 / 0 |
| **V = 20,000:** PROP | 608 | 268 | 95 | 99.80 | 1 | 99.6 | 10 / 10 | 7 / 8 | 5 / 0 |
| RAND-H | 604 | 236 | 84 | 99.04 | 4.8 | 89.4 | 8.6 / 10 | 5.2 / 8 | 2 / 0.2 |
| EXC | 608 | 269 | 95 | 98.59 | 7 | 80.5 | 7 / 10 | 4 / 8 | 2 / 0 |

Repetitions of RAND-H are averaged within a case, so its counts need not be whole numbers.

**What seed 81 shows**
- *Against random orders PROP gets more from the same money*: +0.96 points [+0.39, +1.58], better in 5 cases, worse in none, equal in 3. At V = 20,000 it was +0.76 [+0.17, +1.71].
- *Against EXC it is not shown*: +0.40 points [0.00, +0.83], better in 2 cases, equal in 6. Two customers decide this.
- *The lead is not shown to be larger at 528 than at 608 CNY*: +0.20 [-0.19, +0.58] against RAND-H, -0.80 [-2.71, +0.98] against EXC. The two levels lie close together; V = 1,250 (376 CNY on this seed) is the real test.
- *Most of the rules' errors are missing evidence, not a failed search.* Of the 16 wrong trees of the two rules, 12 are preferred by their own readings; in 4 the search missed the true tree (4 customers in the 40 days of RAND-H, 1 of the 2 of EXC). If those four trees had been found, PROP's lead would be 4.0 customers over RAND-H and 1 over EXC.
- *RAND-H uses less of the cap* (81% against 93%) and delivers 13% less energy for the same money. This is the registered rule and part of the comparison.

**How far this carries.** Eight cases, one day for EXC, and no result of low spending yet. PROP has no error at all on this seed at V = 5,000, so its lead cannot be larger than the rules' own errors. The reading on all 48 cases counts.
