# P2: targeted orders against the same money spent otherwise. 48 cases, V = 20,000, 5,000 and 1,250

Written 2027-01-02, after all 48 M cases at the three values. One day with orders after five ordinary days, development seeds 81 to 86. New: RAND-H (five repetitions) and EXC at PROP's spending for V = 5,000 and V = 1,250, 576 days. Reused: PROP at every value, NOORD, and the two rules at V = 20,000 (the default).
Rules: `EXPERIMENTS.md`, "Probing effectiveness and spending", fixed before the runs. Tables: `results/P2_all.md`, seed 81 alone in `results/P2_seed81.md`. Figure: `figures/p2_fig1_same_money_all`. V = 312.5 (group EFMc) was registered on 2027-01-02. Its seed 81 is read in the section "V = 312.5" below; the other 40 cases are running and are added here when they have passed.

**Conclusion.** For the same money PROP's orders identify the network better than random orders (RAND-H) and than orders that only fill the cap (EXC), at all three levels of spending and against both rules: 0.70 to 1.31 points of MAST, every interval above 0, 61 to 72% fewer misplaced customers.
That the lead grows when less is spent is not established: it is a little larger against RAND-H at V = 1,250 and not against EXC.

| | settled, CNY a day | MAST, % | misplaced (of 2,988) | complete paths, % | cabinet lines (of 60) | trees without error (of 48) | certified: correct / wrong | tree problems stopped |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| NOORD | 0 | 96.65 | 100 | 76.2 | 40 | 16 | 11 / 0 | 11 of 3,417 |
| **V = 1,250:** PROP | 322 | 99.36 | 19 | 92.6 | 53 | 39 | 22 / 0 | 0 of 2,167 |
| RAND-H | 321 | 98.20 | 53.8 | 84.8 | 47.2 | 26.0 | 12.8 / 0.4 | 5 of 14,759 |
| EXC | 322 | 98.19 | 54 | 83.7 | 45 | 25 | 12 / 0 | 3 of 3,139 |
| **V = 5,000:** PROP | 467 | 99.63 | 11 | 95.1 | 55 | 41 | 29 / 0 | 0 of 2,080 |
| RAND-H | 466 | 98.69 | 39.2 | 87.5 | 48.6 | 30.8 | 15.6 / 0.4 | 4 of 14,387 |
| EXC | 467 | 98.93 | 32 | 85.0 | 46 | 31 | 13 / 0 | 2 of 2,856 |
| **V = 20,000:** PROP | 560 | 99.50 | 15 | 93.7 | 54 | 38 | 30 / 0 | 0 of 2,182 |
| RAND-H | 555 | 98.71 | 38.6 | 87.8 | 49.0 | 30.4 | 16.4 / 0.4 | 4 of 13,629 |
| EXC | 559 | 98.19 | 54 | 82.5 | 45 | 26 | 13 / 0 | 4 of 2,837 |

RAND-H's repetitions are averaged within a case first, so its counts need not be whole numbers. NOORD is the same day at every value.

## PROP's lead, case by case

| PROP less | MAST, points [95%] | better / worse / equal | without the days whose search missed the true tree | complete paths, points | fewer misplaced, % | found and certified lines | trees without error |
|---|---:|---:|---:|---:|---:|---:|---:|
| RAND-H, V = 1,250 | **+1.16 [+0.80, +1.55]** | 30 / 2 / 16 | +0.81 [+0.48, +1.17] | +7.80 [+4.14, +11.81] | 65 [46, 86] | +9.2 [+3.0, +16.2] | +13.0 [+9.2, +17.0] |
| RAND-H, V = 5,000 | **+0.94 [+0.57, +1.35]** | 24 / 3 / 21 | +0.77 [+0.38, +1.21] | +7.58 [+4.03, +11.87] | 72 [56, 89] | +13.4 [+6.6, +20.6] | +10.2 [+6.2, +14.2] |
| RAND-H, V = 20,000 | **+0.79 [+0.45, +1.14]** | 23 / 6 / 19 | +0.54 [+0.17, +0.93] | +5.90 [+2.34, +9.98] | 61 [43, 79] | +13.6 [+7.4, +20.0] | +7.6 [+3.6, +11.6] |
| EXC, V = 1,250 | **+1.17 [+0.51, +1.94]** | 19 / 3 / 26 | +0.91 [+0.27, +1.65] | +8.90 [+2.80, +16.36] | 65 [37, 87] | +10.0 [+5.0, +16.0] | +14.0 [+9.0, +19.0] |
| EXC, V = 5,000 | **+0.70 [+0.28, +1.15]** | 13 / 1 / 34 | +0.61 [+0.17, +1.09] | +10.11 [+4.34, +16.57] | 66 [39, 86] | +16.0 [+8.0, +25.0] | +10.0 [+5.0, +15.0] |
| EXC, V = 20,000 | **+1.31 [+0.56, +2.19]** | 18 / 2 / 28 | +1.16 [+0.39, +2.10] | +11.18 [+5.28, +17.70] | 72 [50, 85] | +17.0 [+9.0, +25.0] | +12.0 [+5.0, +19.0] |

- **Where the lead comes from.** In no layout and at no value does PROP misplace more customers than a rule. The side-by-side cabinets (M2p) hold the largest part of the lead: at V = 1,250 9 misplaced customers with PROP against 24 with RAND-H and 31 with EXC.
- **Where PROP is worse.** One to six of the 48 cases at each value and rule, never by more than 3 customers. M2p_0 s86 and M2s_0 s86 are among them at all three values.
- **Wrong certificates.** PROP has none at these three values. RAND-H has 2 in its 240 days at each value (0.4 in a mean repetition). Too few to compare.
- **More money does not help the rules steadily.** EXC misplaces 54, 32 and 54 customers at 322, 467 and 559 CNY a day. It has one day in each case, so a part of this is chance. RAND-H gains from 1,250 to 5,000 and nothing after that.

## V = 312.5: a first reading on seed 81 (8 of the 48 cases)

Added 2027-01-02, after EFMc81 (48 days) had passed every check. **Eight cases in four groups are too few for a conclusion**; the intervals are given because the tables have them. The result on all 48 cases will replace this section. PROP's side was known when V = 312.5 was chosen (P1: the lowest value comparable with the default), so it may look a little better than it is.

| seed 81, V = 312.5 | settled, CNY a day | MAST, % | misplaced (of 498) | complete paths, % | cabinet lines (of 10) | trees without error (of 8) | certified: correct / wrong | tree problems stopped |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| NOORD | 0 | 96.99 | 15 | 74.7 | 6 | 3 | 1 / 0 | 2 of 503 |
| PROP | 176 | 99.80 | 1 | 94.8 | 9 | 7 | 2 / 0 | 0 of 403 |
| RAND-H | 176 | 98.27 | 8.6 | 87.7 | 8.4 | 4.0 | 1.8 / 0 | 2 of 2,501 |
| EXC | 176 | 97.39 | 13 | 83.7 | 8 | 3 | 1 / 0 | 1 of 464 |

| PROP less, seed 81 | MAST, points [95%] | better / worse / equal | without the days whose search missed the true tree |
|---|---:|---:|---:|
| RAND-H | +1.53 [+0.67, +2.00] | 5 / 1 / 2 | +1.37 [+0.65, +1.90] |
| EXC | +2.41 [+1.93, +3.32] | 5 / 1 / 2 | +2.40 [+0.96, +3.49], 6 cases |

- **Same direction as at the three larger values.** PROP is worse in one case, M2p_0: it misplaces 1 customer there, EXC none and RAND-H one in five repetitions.
- **The lead over the lead at V = 20,000:** +0.76 [0.00, +1.34] points over RAND-H and +1.20 [-0.72, +2.70] over EXC. Not shown to be larger.
- **Certificates do not separate the methods here:** 2, 1.8 and 1 correct, none wrong.
- **The money matches closely:** the lowest ratio of a day is 0.994 over 48 days; none is below 0.95. RAND-H delivers 83 kWh a day, PROP 98, EXC 104.
- **PROP's order problems** (192): 27% proved within 1%; 126 stopped with a known gap (99% in the median; in 51 of them no order better than none was found); 15 (8%) stopped with an unknown gap. All five stopped tree problems have a known gap.
- **Wrong trees of the rules:** 25 in 48 days; in 19 the readings themselves prefer the wrong tree, in 6 the search missed the true one.

## Is the lead larger when less is spent?

| change of PROP's lead against V = 20,000 | all days | without the days with a missed tree |
|---|---:|---:|
| over RAND-H, V = 5,000 | +0.15 [-0.12, +0.41] | +0.23 [-0.08, +0.53] |
| over RAND-H, V = 1,250 | +0.37 [+0.03, +0.71] | +0.26 [-0.04, +0.55] |
| over EXC, V = 5,000 | -0.60 [-1.48, +0.10] | -0.63 [-1.58, +0.11] |
| over EXC, V = 1,250 | -0.13 [-1.18, +0.70] | -0.51 [-1.65, +0.36] |

One of four changes is above 0, and only just; it is not when the days with a missed tree are left out. So a larger lead at lower spending is not shown.

## Missing evidence or a missed tree?

Every tree of the rules with an error was scored against the true tree on its own readings. If the true tree scores better, the evidence was there and the search missed it; otherwise the readings themselves prefer the wrong tree.

| rule and value | days | trees with an error | the readings prefer the wrong tree | the search missed the true tree | misplaced in the latter |
|---|---:|---:|---:|---:|---:|
| RAND-H, V = 1,250 | 240 | 110 | 83 | 27 | 16.0 of 53.8 |
| RAND-H, V = 5,000 | 240 | 86 | 70 | 16 | 6.6 of 39.2 |
| RAND-H, V = 20,000 | 240 | 88 | 65 | 23 | 9.6 of 38.6 |
| EXC, V = 1,250 | 48 | 23 | 18 | 5 | 12 of 54 |
| EXC, V = 5,000 | 48 | 17 | 14 | 3 | 4 of 32 |
| EXC, V = 20,000 | 48 | 22 | 19 | 3 | 8 of 54 |

Between 74 and 86% of the wrong trees are missing evidence. Without the other days, and with all of PROP's own days kept, PROP's lead stays above 0 in all six comparisons (table above). It is smaller, so a part of the lead is the search at the day's end and not what the orders revealed.

## How well the money matches

An hour's target is PROP's settled money of that hour plus what the rule's earlier hours left of their targets (the carry). One hour of a rule can therefore settle more than PROP did in it, and does so in 6 to 10 hours a day; the rule's money from the start of the day to any hour is never above PROP's. Orders are placed only in hours
in which PROP placed orders. What is left after the last of them is not spent: 0.3 to 4.4 CNY a day in the mean. All of this was computed again from the logs alone for the 864 days of the two rules (`matched.py`), with the same start tree, eta, data and noise for every day of a case, and repetitions 1 to 5 of RAND-H and one EXC in every case.

| rule and value | ratio of a day: median | lowest day | days below 0.95 | ratio of a case: median | lowest case | cases below 0.95 | MAST on the cases with a ratio of 0.95 to 1.05, points |
|---|---:|---:|---:|---:|---:|---:|---:|
| RAND-H, V = 1,250 | 0.999 | 0.796 | 3 of 240 | 0.999 | 0.936 | 1 of 48 | +1.16 [+0.78, +1.55], 47 cases |
| RAND-H, V = 5,000 | 1.000 | 0.932 | 1 of 240 | 0.999 | 0.968 | 0 of 48 | the same as above |
| RAND-H, V = 20,000 | 1.000 | 0.789 | 11 of 240 | 0.999 | 0.846 | 2 of 48 | +0.85 [+0.51, +1.21], 46 cases |
| EXC, V = 1,250 | 1.000 | 0.988 | 0 of 48 | 1.000 | 0.988 | 0 of 48 | the same as above |
| EXC, V = 5,000 | 1.000 | 0.985 | 0 of 48 | 1.000 | 0.985 | 0 of 48 | the same as above |
| EXC, V = 20,000 | 1.000 | 0.980 | 0 of 48 | 1.000 | 0.980 | 0 of 48 | the same as above |

*Ratio of a day:* one rule day's settled money over that of its PROP day; RAND-H has five in a case. *Ratio of a case:* the mean of its repetitions over PROP's. The registered limit, a median of at least 0.95 over the days, is met everywhere, and the cases below 0.95 do not carry the result.
**The same money does not buy the same energy.** RAND-H delivers 11 to 15% less than PROP and EXC 2 to 4% more: reductions cost 4.0 CNY a kWh and increases 1.2, and the rules mix them in other shares. RAND-H uses 72 to 84% of the cap, PROP 85 to 94%.

## Solver

- *Tree problems of the day ends.* None of PROP's stopped. 22 of the rules' did, all with a known gap; no gap is unknown.
- *PROP's order problems* (20 s each). Proved within 1%: 32% at V = 1,250, 26% at 5,000, 23% at 20,000. Stopped with a known gap: 746, 821 and 845 problems, 88%, 78% and 78% in the median. Stopped without a finite bound, so with an unknown gap: 30 (3%), 8 (1%) and 0. PROP's lead is that of these orders, not of proved best ones.
- *The rules.* RAND-H draws its offers and solves nothing. EXC solves two problems in each order hour, 5,398 in all; one, at V = 20,000, stopped at its time limit, with a known gap of 0.01 CNY.

## How far this carries

- Development cases, one network size class (52 to 74 customers) and the flat prices of the M cases. No confirmation.
- EXC has one day in each case, RAND-H five.
- P2 compares rules that see the same hours: the rules buy only when PROP buys, so PROP's choice of the hour is given to them too. Their own choice of hours could be worse or better.
