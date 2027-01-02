# P2: targeted orders against the same money spent otherwise. Seed 81, V = 5,000 and V = 1,250

Written 2027-01-02. Eight M cases of development seed 81, one day with orders after five ordinary days. New: RAND-H (five repetitions) and EXC, each hour settling at most what PROP settled in that hour, at V = 5,000 and at V = 1,250. Reused: PROP at both values, NOORD, and all three at V = 20,000.
Rules: `EXPERIMENTS.md`, "Probing effectiveness and spending", fixed before the runs. Tables: `results/P2_seed81.md`. Figure: `figures/p2_fig1_same_money_seed81`. The 48 cases follow; the conclusion is drawn there, not here.

**Checks.** All 96 new days passed (settings, same world and start, offers and delivery, spending, day end, certificates, digests). Spending matches: the median of settled money over PROP's is 1.000 for both rules at both values, the lowest single day is 0.97, and no new day lies below the registered 0.95. So the second reading, on well matched cases only, is the same as the first.
**The matching was computed again from the logs alone** (2027-01-02, `matched.py`; the tools that checked the days on the server are not used): 144 days of the two rules on seed 81 at the three values. In each of the 8 cases all 200 days read here have one world (data, noise, start tree, eta). The target of every hour is PROP's settled money
of that hour plus what was left over, nothing was bought in an hour in which PROP bought nothing, the settled money follows from the delivered energy, and every case has repetitions 1 to 5 of RAND-H and one EXC. The table holds the same sums. The money of a case over PROP's (median, lowest): 1.000 and at least 0.991 at V = 1,250 and 5,000;
at V = 20,000 0.999 and 0.970 for RAND-H (two single days below 0.95, the lowest 0.929), 1.000 and 0.997 for EXC. The 240 stored days of seeds 82 to 86 at V = 20,000 pass too; there two cases of RAND-H stay below 0.95 (M2s_1_s83 at 0.846 and M0_0_s83 at 0.909, nine single days), because the cap bound in most of their hours before the money was spent: the second reading leaves such cases out.
Solver: 2 of the 2,294 tree problems of RAND-H at V = 1,250 stopped at their time limit, none of the other new days.

| | settled, CNY a day | delivered, kWh | share of the cap, % | MAST, % | misplaced (of 498) | complete paths, % | cabinet lines | trees without error | certified: correct / wrong |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| NOORD | 0 | 0 | - | 96.99 | 15 | 74.7 | 6 / 10 | 3 / 8 | 1 / 0 |
| **V = 1,250:** PROP | 376 | 190 | 85 | 100 | 0 | 100 | 10 / 10 | 8 / 8 | 3 / 0 |
| RAND-H | 375 | 163 | 72 | 98.71 | 6.4 | 84.9 | 7.8 / 10 | 5 / 8 | 1.6 / 0.2 |
| EXC | 375 | 205 | 90 | 98.80 | 6 | 97.2 | 10 / 10 | 5 / 8 | 1 / 0 |
| **V = 5,000:** PROP | 528 | 243 | 93 | 100 | 0 | 100 | 10 / 10 | 8 / 8 | 4 / 0 |
| RAND-H | 527 | 211 | 81 | 99.04 | 4.8 | 91.0 | 8.8 / 10 | 5.2 / 8 | 2 / 0.2 |
| EXC | 527 | 249 | 95 | 99.60 | 2 | 98.6 | 10 / 10 | 6 / 8 | 2 / 0 |
| **V = 20,000:** PROP | 608 | 268 | 95 | 99.80 | 1 | 99.6 | 10 / 10 | 7 / 8 | 5 / 0 |
| RAND-H | 604 | 236 | 84 | 99.04 | 4.8 | 89.4 | 8.6 / 10 | 5.2 / 8 | 2 / 0.2 |
| EXC | 608 | 269 | 95 | 98.59 | 7 | 80.5 | 7 / 10 | 4 / 8 | 2 / 0 |

Repetitions of RAND-H are averaged within a case, so its counts need not be whole numbers.

**PROP's lead, points of MAST [95% interval]**

| | all days | without the days whose search missed the true tree |
|---|---:|---:|
| over RAND-H, V = 1,250 | +1.29 [+0.33, +2.22], 5 better, 0 worse, 3 equal | +0.93 [+0.33, +1.69] |
| over RAND-H, V = 5,000 | +0.96 [+0.39, +1.58], 5 / 0 / 3 | +0.86 [+0.31, +1.48] |
| over RAND-H, V = 20,000 | +0.76 [+0.17, +1.71], 5 / 1 / 2 | +0.36 [-0.47, +1.65] |
| over EXC, V = 1,250 | +1.20 [+0.43, +1.82], 3 / 0 / 5 | +0.93 [0.00, +1.76] |
| over EXC, V = 5,000 | +0.40 [0.00, +0.83], 2 / 0 / 6 | +0.23 [0.00, +0.71] |
| over EXC, V = 20,000 | +1.20 [-0.41, +2.78], 4 / 1 / 3 | +1.20 [-0.41, +2.78] |

**What seed 81 shows**
- *PROP gets more from the same money than random orders* at all three levels, and never places fewer customers right at the two lower ones.
- *Against EXC this is shown at V = 1,250 only*, and there by three cases and 6 customers. Without the one EXC day whose search missed the true tree, the interval touches 0.
- *The lead is not shown to grow when less is spent.* V = 1,250 against V = 20,000: +0.52 points [0.00, +1.19] over RAND-H, 0.00 [-1.19, +1.56] over EXC. The first points the expected way and its interval touches 0.
- *The rules fail mostly for lack of evidence.* At the two new levels 34 days of the rules end with a wrong tree; in 25 their own readings prefer that tree, in 9 the search missed the true tree. Those 9 days hold 3.2 of RAND-H's 11.2 misplaced customers (means of the repetitions) and 3 of EXC's 8.
- *What the same money buys differs.* At V = 1,250 RAND-H delivers 14% less energy than PROP and EXC 8% more. EXC asks 34 customers a day, PROP 16. At hour 12 PROP has 3.0 questions open, RAND-H 8.8 and EXC 8.1.

**How far this carries.** Eight cases, and EXC has one day in each. PROP has no error at all on this seed at the two lower levels, which flatters it: over all 48 cases it misplaces 19 of 2,988 customers at V = 1,250 (`P1_REPORT.md`). The reading on all 48 cases counts.
