# P0: what the stored days say about probing and its cost

Written 2027-01-01. 96 development cases (seeds 81 to 86), adopted settings, PROP unchanged. No new experiment: every number is calculated from stored days. All tables: `p0_tables.md`; plotted numbers: `figdata/`.
M = homes with microgrids (48 cases), A = homes only (48 cases). V = m psi is the value of one m of evidence in CNY; the default is V = 20,000. "psi/4" is V = 5,000 and "4 psi" is V = 80,000. NOORD is V = 0: the same day without orders.
Money is the settled amount of one day. Intervals are 95%, drawn over the 24 groups of cases that share noise draws.

## The answer in short

1. **In M the money is well spent up to about 470 CNY a day, and nothing is gained after that.** NOORD misplaces 100 customers, psi/4 11, psi 15, 4 psi 13. The step from psi/4 to psi costs 93 CNY a day more and brings no accuracy (difference +0.13 points
   in favour of psi/4, [0.00, 0.31]).
2. **So the returns diminish, and the default psi buys more than it uses.** At psi, 67% of the money in M is spent after the day's last new leading tree, 26% in hours in which little is open, and the six cases that already start with the right tree still
   get 556 CNY a day. But the excess is small in M (17%), because the power cap limits the spending and not psi. In A it is large (35%). (Completed in section 5: the money after the last new leader is not simply lost. At every value the day end still corrects 18 to 31
   customers from the readings that came with it. What is excess is its growth, from 65 to 406 CNY a day, which brings no more of them.)
3. **The lower end is not known.** Between 0 and 467 CNY a day there is no stored point, and nearly the whole gain lies there. This is what P1 must fill.
4. **Targeting matters in M, not in A.** In M PROP leaves 61% fewer misplaced customers than RAND-H and 72% fewer than EXC at the same money. In A the differences are not shown: NOORD is right in 37 of 48 cases, so there is almost nothing to gain.
5. **psi/4 is not shown to be better than psi.** It is better in six cases and worse in none. In five of them the readings of psi's day prefer a wrong tree by less than m, and other orders turn the result; in one the search missed the true tree. Running one setting twice changes the result about as often.
6. **Orders help in two ways.** They add evidence, and they make the search end better: up to 31% of the gain over NOORD in M can come from the second.

## 1. The four values of evidence (P0.1)

| | MAST % [95%] | misplaced customers | complete paths % | behind cabinets % | cabinet lines | false lines | exact trees | certificates right / wrong | CNY a day | kWh | orders | customers | hours |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| M, NOORD | 96.65 [95.37, 97.80] | 100 | 76.2 | 59.7 | 40/60 | 27 | 16 | 11 / 0 | 0 | 0 | 0 | 0 | 0 |
| M, psi/4 | 99.63 [99.32, 99.90] | 11 | 95.1 | 91.5 | 55/60 | 5 | 41 | 29 / 0 | 467 | 213 | 66 | 19.0 | 19.0 |
| M, psi | 99.50 [99.18, 99.77] | 15 | 93.7 | 89.2 | 54/60 | 7 | 38 | 30 / 0 | 560 | 247 | 78 | 20.6 | 21.5 |
| M, 4 psi | 99.56 [99.30, 99.80] | 13 | 93.8 | 89.2 | 54/60 | 7 | 39 | 32 / 1 | 609 | 258 | 84 | 22.0 | 22.5 |
| A, NOORD | 99.20 [98.56, 99.71] | 24 | 91.7 | 85.6 | 52/60 | 9 | 37 | 27 / 0 | 0 | 0 | 0 | 0 | 0 |
| A, psi/4 | 99.70 [99.44, 99.90] | 9 | 96.9 | 94.4 | 57/60 | 3 | 42 | 35 / 0 | 385 | 114 | 156 | 17.3 | 20.8 |
| A, psi | 99.43 [98.87, 99.86] | 17 | 94.4 | 89.9 | 54/60 | 6 | 40 | 33 / 0 | 589 | 163 | 217 | 20.5 | 23.5 |
| A, 4 psi | 99.46 [99.04, 99.83] | 16 | 96.1 | 93.1 | 56/60 | 4 | 40 | 29 / 0 | 724 | 193 | 261 | 22.3 | 23.7 |

- **What one more customer placed right costs in M:** 252 CNY at psi/4 [178, 389], 316 at psi [224, 502], 336 at 4 psi [234, 544], counted from NOORD.
- **The power cap.** In M 84% of the hours at psi use at least 95% of the cap (12.5 kW on average), while the microgrids offer about 160 kW. Four times more value raises the money by only 9%. In A 32% of the hours reach the cap.
- **When.** At psi 62% of the money in M is spent before noon; the open questions fall from 12.7 at midnight to 3.4 at noon and 2.1 at the end of the day. Under NOORD 8.0 stay open.
- **Predicted and seen evidence.** Over the whole day only 8% of the predicted evidence arrives in M. The reason is the leader: each prediction takes the leading tree for the true one. Before the day's last new leader the gaps do not grow at all, which is how a wrong
  leader is found out. After it, on days that end with the right tree, 79% of the prediction arrives in M and 108% in A. So the predictions are fair once the leader is right.
- **The break-even value of each order.** At psi 68% of the money in M goes to orders that are worth their price only at V above 312.5, 50% above 625, 33% above 1,250, 23% above 2,500 and 14% above 5,000. Lower values should therefore cut the spending step by step;
  what that does to the accuracy cannot be read from stored days, since the later hours would go another way.
- **Order problems and the solver.** At psi 23% of the order problems in M are proved within 1%; the others stopped at 20 s, all with a known gap, 78% in the median. The bounds are weak, so how far the orders are from the best ones is not known. The tree problems of the day ends are
  solved: 1 of 4,236 stopped at psi/4, none at the other settings. (Corrected 2027-01-02: an order problem that stopped without any finite bound has an unknown gap. 12 of the 6,748 order problems of this part are of this kind, none of them in M at psi.
  They were counted as gaps of 100% in the medians of `p0_tables.md`, section 5; now they have a column of their own. Two medians changed by 0.01.)

### Is the current setting excessive?

| psi, M | |
|---|---:|
| money after the day's last new leader | 67% |
| days without any new leader, and their money | 9 of 48, 536 CNY a day |
| cases that start with the right tree, and their money | 6 of 48, 556 CNY a day |
| money in hours in which the weights of the open questions sum to less than 1 | 26% |

The first three lines are known only afterwards, so they are not savings that the method could simply take: evidence for a right leader is what earns the certificates. They do show where a lower value could save.

## 2. The six cases in which psi/4 did better

Each reported tree was scored again on the readings of every day of its case, together with the true tree (`cross.py`). H is the method's own score, the fit to the readings and the price of lines together; lower is better. "psi's tree less the truth" below 0 means that the readings of that day prefer the wrong tree, so no better search could
have found the right one. This needs the truth and is a diagnosis only.

| case | misplaced: NOORD / psi/4 / psi / 4 psi | RAND-H, 5 repetitions | CNY: psi/4, psi | first hour with another order | psi's tree less the truth, on psi's day | on psi/4's day | what happened |
|---|---|---|---|---:|---:|---:|---|
| M0_0_s83 | 2 / 0 / 2 / 2 | 2 0 2 2 0 | 601, 159 | 0 | -3.3 | +1.4 | other readings; psi had closed its last question at hour 6 and stopped |
| M1_1_s83 | 1 / 0 / 1 / 1 | 1 1 0 0 1 | 518, 606 | 0 | -0.8 | +2.7 | other readings |
| M2s_1_s81 | 1 / 0 / 1 / 1 | 0 0 0 0 1 | 613, 724 | 2 | -1.5 | +0.3 | other readings |
| A2p_0_s83 | 1 / 0 / 1 / 0 | 1 1 1 1 1 | 1133, 1346 | 2 | -0.5 | +0.1 | other readings, close to a tie on both days |
| A2p_0_s86 | 3 / 3 / 4 / 4 | 3 3 3 0 3 | 399, 660 | 0 | -3.1 | +0.3 | both trees are wrong; one customer differs |
| A2p_1_s83 | 5 / 0 / 6 / 4 | 1 0 4 7 5 | 835, 1097 | 1 | +2.0 | +3.2 | the search at the end of psi's day missed the true tree |

**Answers to the four possible causes.**

- *Other orders: yes, in all six.* The orders part in hour 0, 1 or 2, and from then on the two days have different readings. But this is not special to these cases: the orders of psi/4 and psi differ in 95 of 96 cases.
- *Model error and noise: yes, in five of six.* On psi's day the readings prefer the wrong tree by 0.5 to 3.3 H. In each of these cases the readings of another day prefer the truth. All these distances are below m = 4.6, so the method itself would call none of them decided. Stored days cannot
  say how much of it is meter noise and how much is the simplified flow model.
- *Other candidate trees: in one of six.* In A2p_1_s83 the true tree is better by 2.0 H on psi's own readings and was not found; no tree problem had stopped on its time limit, so the path of the search is the cause. The leading tree changed differently during the day in this case only.
- *Solver variability: possible in all six, and about as strong as the effect itself.* More than half of the order problems stop after 20 s before they are proved within 1%. The same setting run twice on seed 81 (earlier limits) gave other orders in 10 of 16 cases and another result in 1 of 16, by 3 customers. psi/4 and psi differ in 6 of 96.

In five of the six cases RAND-H, at psi's money, finds the right tree in some repetitions and not in others. And psi/4 did not always win by spending less: in M0_0_s83 it spent almost four times as much, because one question stayed open and kept the orders going.

(Section 5 follows the three microgrid cases among them through P1's four lower values.)

**So these six cases are no evidence that a smaller psi is better.** They are close calls that other orders turn one way or the other. All six went the same way; by chance alone that happens in 3% of such sets of six, or 6% when the two cases that share their noise are counted as one (both directions counted). P1 runs four more settings and will show whether it holds.

### Errors that no setting removes

The same scoring for every reported tree with an error, on the readings of its own day:

| | trees with an error | the readings prefer the wrong tree | the search missed the better true tree | median distance, H |
|---|---:|---:|---:|---:|
| M, NOORD | 32 | 24 | 8 | -2.2 |
| M, psi/4 | 7 | 7 | 0 | -3.9 |
| M, psi | 10 | 10 | 0 | -2.6 |
| M, 4 psi | 9 | 9 | 0 | -1.8 |
| A, NOORD | 11 | 11 | 0 | -1.3 |
| A, psi | 8 | 7 | 1 | -1.3 |

- **What is left in M is not a search problem and not a money problem.** In six M cases all three settings end with the same errors, 9 customers in all. The readings prefer those wrong trees at every setting.
- **Part of the gain over NOORD belongs to the search.** In 8 M cases NOORD missed a true tree that its own readings preferred, by up to 14.8 H. These cases hold 26 of NOORD's 100 misplaced customers. Had NOORD found the truth there, PROP's gain would be +1.97 points [1.07, 2.98] and not +2.84. So by this
  count up to 31% of the gain can come from the search going better, and the rest comes from what the orders add to the readings.

## 3. The room that is left (P0.2)

| compared with | its MAST %, M | misplaced | PROP less it, points | misplaced customers fewer with PROP | better / worse / equal |
|---|---:|---:|---:|---:|---:|
| 5 ordinary days (the start) | 93.78 | 186 | +5.72 [4.17, 7.41] | 92% [87, 96] | 40/1/7 |
| 6 ordinary days | 96.89 | 93 | +2.61 [1.78, 3.46] | 84% [75, 92] | 28/0/20 |
| NOORD | 96.65 | 100 | +2.84 [1.76, 4.08] | 85% [74, 93] | 27/0/21 |
| RAND-H | 98.71 | 38.6 | +0.79 [0.45, 1.14] | 61% [43, 79] | 23/6/19 |
| EXC | 98.19 | 54 | +1.31 [0.56, 2.19] | 72% [50, 85] | 18/2/28 |
| 8 ordinary days | 98.63 | 41 | +0.87 [0.44, 1.30] | 63% [43, 81] | 15/3/30 |

PROP leaves 15 misplaced customers of 2,988 in M. In A (17 against NOORD's 24) neither the gain over NOORD, +0.23 points [-0.09, 0.70], nor the gains over RAND-H and EXC are shown. Over all 96 cases PROP has 74% [61, 86] fewer than NOORD, 45% [25, 67] fewer than RAND-H
and 60% [34, 78] fewer than EXC.

**When is probing worth most in M?**

| known before the day | its rank correlation with the gain over NOORD | over RAND-H |
|---|---:|---:|
| open questions at midnight | +0.55 [0.30, 0.75] | +0.34 [0.02, 0.63] |
| sum of their weights | +0.55 [0.30, 0.74] | +0.32 [0.01, 0.61] |
| planned gain of the first order | +0.44 [0.13, 0.68] | +0.24 [-0.14, 0.56] |
| customers on the feeder | +0.29 [-0.06, 0.60] | +0.19 [-0.09, 0.47] |
| kW offered, mean of the day | +0.24 [-0.08, 0.51] | +0.08 [-0.26, 0.43] |

| known only with the truth | | |
|---|---:|---:|
| customers misplaced at the start | +0.68 [0.43, 0.85] | +0.33 [0.05, 0.60] |

- The quarter of M cases with the largest sum of weights gains 6.03 points over NOORD [3.35, 8.31], 1.54 over RAND-H and 2.29 over EXC. The two lower quarters gain 1.29 [0.43, 2.41] and 0.54 [0.00, 1.14] over NOORD, and nothing shown over RAND-H.
- The gain over EXC follows none of the indicators clearly.
- By layout PROP leaves 2 (M0), 4 (M1), 3 (M2s) and 6 (M2p) misplaced customers, against 7, 22, 20 and 51 under NOORD. M2p, the largest feeder with two cabinets, gains most. In A2p PROP (13) is no better than NOORD (12).
- The resource offered is no limit here: about 13 times the cap in every hour.

So the algorithm has an indicator before the day, the sum of weights, which says where orders help. The number of errors at the start says it slightly better, but is not available to it.

## 4. What P0 can and cannot say

| question | P0's answer | what is open |
|---|---|---|
| orders against none | shown in M (+2.84 points; at least about +2.0 without the cases in which NOORD's search failed), not in A | |
| targeted against the same money spent otherwise | shown in M at psi | at lower spending (P2) |
| the effect of psi | no gain above 467 CNY a day in M; accuracy is flat from psi/4 to 4 psi | everything below 467 CNY a day (P1) |
| a shorter history | nothing | P3 |

**For the protocol.** P0 gives no reason to change the plan. (1) The grid of P1, V = 312.5 to 2,500, lies where stored points are missing. (2) The limit of 0.5 points for "practically comparable" is as large as all of PROP's errors in M, so half that limit is printed beside it,
and complete paths must not be shown worse. (3) Differences of a few customers between settings must not be read as effects, since a repeat alone can cause them. (4) M first is right: in A most cases have nothing left to gain. (5) One thing is added to the readings of P1 to P3, before any run: every reported tree with an error is scored against the true one on its own readings, so that missing
evidence and a missed tree are told apart.
Protocol, criteria and hours: `EXPERIMENTS.md`, "Probing effectiveness and spending".

**Limits.** Development cases only; several comparisons, and no interval is corrected for that. In 7 of the 96 cases the settings already differ in the questions at midnight, because the tree problems that make the questions stop at 60 s. P0 chooses nothing: psi, m and the algorithm stay as they are.

## 5. Completed on 2027-01-02: the same three questions over seven values

P1's days at V = 312.5, 625, 1,250 and 2,500 are stored now, so three analyses that had only three values can use seven (48 M cases, 336 days of PROP; no new run). Script: `p0_more.py`; all tables: `p0_more.md`. These readings were chosen after P0 and P1 had been seen.

**Money after the day's last new leader.**

| V, CNY | settled, CNY a day | before the last new leader | after it | share after it, % [95%] | misplaced, last leader | misplaced, reported tree | days in which the day end changed the tree |
|---|---:|---:|---:|---:|---:|---:|---:|
| 312.5 | 181 | 115 | 65 | 36 [28, 45] | 42 | 15 | 11 of 48 |
| 625 | 228 | 149 | 79 | 35 [26, 46] | 38 | 20 | 8 |
| 1,250 | 322 | 139 | 183 | 57 [45, 68] | 45 | 19 | 9 |
| 2,500 | 408 | 167 | 240 | 59 [50, 69] | 42 | 11 | 11 |
| 5,000 | 467 | 175 | 292 | 62 [54, 73] | 29 | 11 | 9 |
| 20,000 | 560 | 185 | 375 | 67 [59, 76] | 39 | 15 | 12 |
| 80,000 | 609 | 203 | 406 | 67 [57, 76] | 31 | 13 | 10 |

- **A higher value mostly buys more after the leader has settled.** From V = 312.5 to 80,000 the money before the last new leader grows by 88 CNY a day, the money after it by 341.
- **That money is not simply lost.** The reported tree is not the last leader but the result of DUAL on all readings of the day. In 8 to 12 of 48 days it is another tree, and it places 18 to 31 more customers right (net) than the last leader did. How much of this comes from the late readings and how much
  from DUAL's wider search, stored days cannot tell: with 65 CNY a day after the last leader DUAL gains 27 customers, with 375 it gains 24.
- So "after the last new leader" is an upper bound of the excess, and it is known only afterwards. A rule that stops when the leader has settled would need the future.

**Predicted and realised evidence.**

| V, CNY | before the last new leader: expected, seen (H a day) | seen / expected, % | after it, exact trees: expected, seen | seen / expected, % [95%] | whole day, % [95%] |
|---|---:|---:|---:|---:|---:|
| 312.5 | 19.9, -2.7 | -13 | 4.0, 2.6 | 65 [42, 91] | 2 [-7, 11] |
| 625 | 21.2, -2.6 | -12 | 3.7, 2.4 | 64 [40, 90] | 2 [-8, 12] |
| 1,250 | 20.0, -2.5 | -12 | 5.3, 2.9 | 56 [41, 72] | 6 [-4, 15] |
| 2,500 | 20.8, -2.3 | -11 | 4.9, 3.1 | 63 [44, 84] | 5 [-3, 15] |
| 5,000 | 20.9, -2.5 | -12 | 4.7, 3.8 | 81 [61, 102] | 7 [-2, 17] |
| 20,000 | 20.5, -2.0 | -10 | 4.4, 3.5 | 79 [58, 101] | 8 [-1, 19] |
| 80,000 | 21.6, -1.6 | -8 | 4.5, 3.3 | 74 [52, 95] | 8 [-1, 18] |

- **The pattern does not depend on psi.** At every value about 20 H a day are expected before the last new leader and none arrive: the questions take a wrong tree for the true one, so its rivals gain instead of losing. This is how the wrong leader is found, and it is also where three quarters of the predicted evidence of a day goes.
- **After it, on days that end with the right tree, 56 to 81% arrives.** So predictions are too high even then: the interval lies below 100% at every value but 5,000 and 20,000, where it just reaches it. Differences between the values are not shown. On days that end with a wrong tree 24 to 57% arrives.
- **Large predictions are the worst.** In single hours with more than 5 H expected, 21 to 46% arrives (4 to 7 hours at each value, so this is only an indication); hours with up to 0.5 H expected are right on average at V of 5,000 and more. Hour by hour the correlation of expected and seen is 0.3 to 0.5: one hour's outcome is mostly noise.
- This split uses the end of the day and the truth. It is a diagnosis and changes nothing in the method.

**The six cases.** Three are microgrid cases and have the new values; the three homes cases (A2p_0_s83, A2p_0_s86, A2p_1_s83) have none, since P1 ran M only. Misplaced customers, and in brackets the CNY settled:

| case | 312.5 | 625 | 1,250 | 2,500 | 5,000 | 20,000 | 80,000 | RAND-H at 20,000's money |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| M0_0_s83 | 2 (25) | 2 (59) | 2 (111) | 0 (315) | 0 (601) | 2 (159) | 2 (410) | 2 0 2 2 0 |
| M1_1_s83 | 1 (90) | 1 (173) | 0 (309) | 0 (570) | 0 (518) | 1 (606) | 1 (617) | 1 1 0 0 1 |
| M2s_1_s81 | 0 (164) | 0 (141) | 0 (373) | 0 (235) | 0 (613) | 1 (724) | 1 (746) | 0 0 0 0 1 |

- **They do not say "smaller is better".** Two of the three are wrong again at 312.5 and 625, as at 20,000; all three are right only at 2,500 and 5,000.
- **Outside these three cases V = 2,500, 5,000 and 20,000 place every customer alike** (net 0), and 312.5, 625 and 1,250 lose 1, 6 and 6 customers. Since the three cases were picked because psi/4 did better in them, its lead of 4 customers must not be read as an effect.
- **V = 2,500 is the one new fact in its favour:** it was run later and is right in all three. But with the same money spent at random each of these trees comes out right in 2, 2 and 4 of 5 repetitions, so three hits happen by chance in about 13% of such tries. Not shown.
- In four of the five wrong days at the new values the readings prefer the wrong tree, by 0.4 to 2.7 H; in one (M0_0_s83 at 1,250) the search missed the true tree by 0.2 H. That is P0's picture again: close calls, no common cause.
- In 9 of the 48 M cases the seven values do not all end with the same number of misplaced customers, and in 5 of these 9 the result goes up and down along the scale. **So accuracy between 181 and 609 CNY a day moves by single cases that turn on close calls, and not by the value.**

**What P0 answers in the end.** Procurement is efficient where it finds a wrong leader out, and that costs 115 to 203 CNY a day. What a higher psi adds comes later, when the leader has mostly settled: it confirms (certificates, see P1) and no longer corrects more. The evidence the method expects is not what it gets: about 2 to 8% over the whole day.

## Figures

1. `figures/p0_fig1_accuracy`: accuracy against the money spent.
2. `figures/p0_fig2_structure`: paths, cabinets and lines against the money spent.
3. `figures/p0_fig3_hours`: orders, offers and open questions by the hour.
4. `figures/p0_fig4_difficulty`: gain of probing against the difficulty of the start (M).
5. `figures/p0_fig5_leader_evidence`: money before and after the last new leader, and predicted against realised evidence, at seven values (M).
