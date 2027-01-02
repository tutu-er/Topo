# P1: how much does the value of evidence have to be?

Written 2027-01-01 and completed 2027-01-02 with the two lowest values, all 48 M cases (development seeds 81 to 86). One day with orders after five ordinary days. New: 288 days at V = psi m = 19.53, 78.1, 312.5, 625, 1,250 and 2,500 CNY. Reused: NOORD (V = 0), 5,000, 20,000 (the default) and 80,000. Only V differs.
V = 19.53 and 78.1 were added after the other values had been read, because the steep part of the curve lay below them; they were registered before their runs as the last two.
Rules: `EXPERIMENTS.md`, "Probing effectiveness and spending", fixed before the runs. Tables: `results/P1_all.md`. Figure: `figures/p1_fig1_money`. Seed 81 alone, reported first: the last section and `results/P1_seed81.md` (now with the two lower values).

## The answer in short

1. **About 181 CNY a day is enough for the tree, and clearly less is not.** At V = 312.5 PROP misplaces 15 of 2,988 customers, as many as at the default, with 32% of its money. By the fixed rule this is the lowest tested value that is practically comparable with the default. At 87 CNY a day 37 are misplaced and at 38 CNY 55; both are shown to be worse than the default.
2. **The first money is worth the most.** 38 CNY a day already correct 45 of NOORD's 100 misplaced customers, at 40 CNY for each. From there to 181 CNY a day each further one costs 132 and then 204 CNY.
3. **More money buys certificates, not accuracy.** From 181 to 560 CNY a day the accuracy is not shown to grow, but the cabinet lines found and certified go from 22 to 30 of 60.
4. **The default psi is not changed.** This is a calibration on development cases.

## Accuracy against money

| V, CNY | settled, CNY a day | MAST, % [95%] | customers misplaced (of 2,988) | complete paths, % | cabinet lines | trees without error | certified: correct / wrong |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 (NOORD) | 0 | 96.65 [95.37, 97.80] | 100 | 76.2 | 40 / 60 | 16 / 48 | 11 / 0 |
| 19.53 | 38 | 98.16 [97.43, 98.84] | 55 | 82.0 | 44 / 60 | 25 / 48 | 13 / 0 |
| 78.1 | 87 | 98.76 [97.99, 99.40] | 37 | 85.4 | 46 / 60 | 31 / 48 | 15 / 1 |
| 312.5 | 181 | 99.50 [99.01, 99.83] | 15 | 92.5 | 53 / 60 | 39 / 48 | 22 / 1 |
| 625 | 228 | 99.33 [98.82, 99.73] | 20 | 91.5 | 52 / 60 | 37 / 48 | 20 / 1 |
| 1,250 | 322 | 99.36 [98.82, 99.80] | 19 | 92.6 | 53 / 60 | 39 / 48 | 22 / 0 |
| 2,500 | 408 | 99.63 [99.32, 99.90] | 11 | 95.1 | 55 / 60 | 41 / 48 | 26 / 0 |
| 5,000 | 467 | 99.63 [99.32, 99.90] | 11 | 95.1 | 55 / 60 | 41 / 48 | 29 / 0 |
| 20,000 (default) | 560 | 99.50 [99.18, 99.77] | 15 | 93.7 | 54 / 60 | 38 / 48 | 30 / 0 |
| 80,000 | 609 | 99.56 [99.30, 99.80] | 13 | 93.8 | 54 / 60 | 39 / 48 | 32 / 1 |

| step | settled, CNY a day | customers placed right | MAST, points [95%] | the step |
|---|---:|---:|---:|---|
| NOORD to 19.53 | +38 | +45 | +1.51 [+0.79, +2.41] | improves |
| 19.53 to 78.1 | +49 | +18 | +0.60 [-0.10, +1.30] | no change shown |
| 78.1 to 312.5 | +93 | +22 | +0.74 [+0.22, +1.40] | improves |
| 312.5 to 625 | +48 | -5 | -0.17 [-0.42, 0.00] | no change shown |
| 625 to 1,250 | +94 | +1 | +0.03 [-0.07, +0.14] | no change shown |
| 1,250 to 2,500 | +86 | +8 | +0.27 [+0.03, +0.56] | improves, weak evidence |
| 2,500 to 5,000 | +60 | 0 | 0.00 | no change shown |
| 5,000 to 20,000 | +93 | -4 | -0.13 [-0.31, 0.00] | no change shown |
| 20,000 to 80,000 | +50 | +2 | +0.07 [0.00, +0.21] | no change shown |

**The regions.** *Rapid improvement:* from 0 to 181 CNY a day, at 102 CNY for each more customer placed right [80, 141]; the first 38 CNY at 40 [29, 67]. *Saturation:* from V = 312.5 on, by the fixed rule (interval of the difference from the default above -0.5 points, complete paths not shown worse).
A *low-investment region*, in which little is bought and little gained, was not seen down to 38 CNY a day: even there the gain is about half of the full one.

**How firm is the lower end?** V = 78.1 less the default is -0.74 points [-1.47, -0.19], and V = 19.53 less the default -1.34 [-1.95, -0.77]; complete paths are lower by 8.3 [2.4, 15.5] and 11.7 points [6.0, 17.8]. At 78.1, 8 of the 37 misplaced customers are in one case whose search missed a better true tree (M2p_1 s81).
Without it the difference is -0.48 [-0.88, -0.13] and the step from 78.1 to 312.5 still improves, +0.48 [+0.13, +0.90]. In 37 of the 40 wrong trees at the two values the readings themselves prefer the wrong tree, so what is missing there is evidence and not search. Where exactly between 87 and 181 CNY the limit lies is not resolved.

**How firm is V = 312.5?** It and the default differ in 4 of 48 cases, two each way: 0.00 points [-0.30, +0.29]. With half the limit, -0.25 points, the lowest setting would be V = 2,500 (408 CNY, 27% less than the default), since the intervals of V = 312.5, 625 and 1,250 reach below it (-0.30, -0.44 and -0.41).
The step from 1,250 to 2,500 rests on 4 cases and 8 customers; 3 of the 8 are in two cases in which the search at 1,250 had missed a better true tree. Nine steps were looked at and no interval is corrected for that, and a repeat of one setting can change a case by 3 customers. So it does not show that 2,500 is better than 312.5.

## What the money buys

- **The tree needs the first hours.** At V = 312.5 there is no order in 663 of 1,152 hours, and 65% of the money is spent before 8:00 (42% at the default). The questions still open at the end of the day are 2.6 on average, against 2.1 at the default.
- **A low V spends where it is needed, without knowing the truth.** In the 6 cases whose start tree has no error, V = 312.5 spends 50 CNY a day and the default 556. In the other 42 cases it is 199 and 560. The default is held back by the power cap in 84% of its hours, so it spends about the same everywhere.
- **At the two lowest values almost all of the money goes into the first hours**, about 80% before 8:00, and 2 days of 48 have no order at all. In 972 of 1,152 hours at V = 19.53 nothing is worth its price. 5.0 questions are still open at the end of the day at V = 19.53 and 3.7 at 78.1, against 2.6 at 312.5.
- **Certificates follow the money.** Against the default, 17 cabinet lines fewer are found and certified at V = 19.53 [-25, -10], 15 fewer at 78.1 [-23, -7], 8 fewer at 312.5 [-15, -2], 10 fewer at 625 [-18, -2], 4 fewer at 2,500 [-9, 0] and 1 fewer at 5,000 [-5, +3]. This comparison was added after the results were seen.
- **Wrong certificates.** One at 78.1 (M2p_0 s81, gap 4.63), one at 312.5, one at 625, one at 80,000. The last three are the same false cabinet line of the same case (M2p_0 s85), with gaps of 4.6 to 5.0 just above m = 4.6. The seven settings from 312.5 on end with the same wrong tree in this case, and at the other four it gets no certificate. It is one weak spot, not an effect of low V.

## The errors that stay

| | trees with an error | the readings prefer the wrong tree | the search missed the true tree |
|---|---:|---:|---:|
| NOORD | 32 | 24 | 8 |
| 19.53 | 23 | 21 | 2 |
| 78.1 | 17 | 16 | 1 |
| 312.5 | 9 | 9 | 0 |
| 625 | 11 | 11 | 0 |
| 1,250 | 9 | 7 | 2 |
| 2,500 | 7 | 7 | 0 |
| 5,000 | 7 | 7 | 0 |
| 20,000 | 10 | 10 | 0 |
| 80,000 | 9 | 9 | 0 |

- Five cases end with an error at all nine settings, with 6 to 11 of the misplaced customers. More money does not remove them, and the readings prefer the wrong tree in every one of them.
- NOORD's search missed a better true tree in 8 cases. Without these cases the gain of V = 312.5 over NOORD is +2.53 points [+1.44, +3.73] and not +2.84, and that of the default +2.57 [+1.46, +3.81]. So the gain does not rest on the search alone.
- Of the tree problems of the day ends 3 of 2,921 at V = 19.53 and 4 of 2,591 at 78.1 were stopped by time, all with a known gap, and none at the four values from 312.5 to 2,500 (11 of 3,417 for NOORD). Of the order problems 39% were proved within 1% at V = 312.5 and 23% at the default.
- *Order problems that stopped (corrected 2027-01-02).* A problem without a finite bound has an unknown gap. They are 14% of the order problems at V = 19.53, 13% at 78.1, 8% at 312.5, 5% at 625 and 0 to 3% above; until now they were counted as gaps of 100%. The known gaps are large too: 100% in the median at the two lowest values,
  96% at 312.5, 78% at the default. A known gap of 100% means that no order better than none was found while the bound still allows one. So at low V the 20 s are least able to say whether a better order existed. One problem (M1_1 s84, V = 78.1, one open question) was ended by the solver after 2 s as unbounded, with no order.

## Against ordinary days

One day at 181 CNY after five ordinary days is better than six ordinary days by +2.61 points [+1.79, +3.47] and than eight by +0.87 [+0.39, +1.34]. The default gives the same two numbers, [+1.78, +3.46] and [+0.44, +1.30].
One day at 38 CNY is still better than six ordinary days, +1.27 [+0.69, +1.88]. Against eight it is not shown to differ, -0.47 [-1.10, +0.10], and neither is the day at 87 CNY, +0.13 [-0.57, +0.78].

## Limits

- Development cases, microgrids only. In sets without microgrids orders brought little at any value (P0).
- 0.5 points are 15 customers, as many as the default misplaces in all. The limit was fixed before the runs, and the half limit is given beside it for that reason.
- The two lowest values were chosen after the others had been read. Their rules were fixed before their runs, and they are the last ones.

## The two lower values on seed 81 alone, as first reported (2027-01-02, 8 cases)

P1 found the same accuracy at its lowest value as at the default, so the least money that is enough stayed open. The user agreed to two more values, V = 19.53 and 78.1 CNY (registered before their runs, the last ones whatever they show). Seed 81 first; the 40 cases of seeds 82 to 86 were not finished then. On all 48 cases the gain over NOORD is shown at both values (above).

| V, CNY | settled, CNY a day | hours with orders | MAST, % [95%] | misplaced (of 498) | complete paths, % | cabinet lines | trees without error | certified: correct / wrong |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 (NOORD) | 0 | 0 | 96.99 [95.24, 99.08] | 15 | 74.7 | 6 / 10 | 3 / 8 | 1 / 0 |
| **19.53** | 38 | 4.4 | 97.99 [96.83, 99.19] | 10 | 85.1 | 8 / 10 | 5 / 8 | 1 / 0 |
| **78.1** | 69 | 5.9 | 97.99 [95.13, 100] | 10 | 83.5 | 7 / 10 | 5 / 8 | 1 / 1 |
| 312.5 | 176 | 10.9 | 99.80 [99.46, 100] | 1 | 94.8 | 9 / 10 | 7 / 8 | 2 / 0 |
| 1,250 | 376 | 18.2 | 100 | 0 | 100 | 10 / 10 | 8 / 8 | 3 / 0 |
| 20,000 (default) | 608 | 23.2 | 99.80 [99.42, 100] | 1 | 99.6 | 10 / 10 | 7 / 8 | 5 / 0 |

- *On this seed the low-investment region begins to show.* At 38 and 69 CNY a day 10 customers stay misplaced, against 15 without orders and 1 at 176 CNY. The gain over NOORD is +1.00 points at both values and is not shown ([0.00, +2.19] and [-0.39, +2.50]).
- *Neither value is comparable with the default* by the fixed rule: -1.81 points [-3.17, -0.41] and -1.81 [-4.87, +0.41].
- *The step from 78.1 to 312.5 is the largest* (+9 customers for 107 CNY a day) but rests on two cases, [0.00, +4.33].
- *One of the three wrong trees at each value is a missed tree, not missing evidence:* M2p_1, where the search at V = 78.1 missed a true tree that scores 6.8 better. It holds 8 of the 10 misplaced customers there, and 4 of the 10 at V = 19.53. Without it the counts are 2 and 6.
- *The wrong certificate at V = 78.1* is PROP's first on seed 81 in this study: a false cabinet line of M2p_0 with a gap of 4.63, just above m = 4.6. The same weak spot as on all 48 cases above, in another case.
- Every case bought something; no day was without orders.

All 16 days passed the same checks as P1. Eight cases decide nothing here: the reading on all 48 cases counts.

## Seed 81 alone, as first reported (2027-01-01, 8 cases)

V = 312.5 and 625 misplaced 1 of 498 customers, 1,250 to 5,000 none, 20,000 and 80,000 one, NOORD 15. The lowest comparable setting on these eight cases was V = 1,250 (376 CNY a day), because the interval of V = 312.5 reached -0.54 points. On all 48 cases it is V = 312.5.

**Checks.** All 288 new days passed: settings and value of each row, same world and same start tree as the stored day, offers and delivery, the day end's rules, the full check of certificates, digests after the copy. The reading script gives P0's numbers on the stored days.
