# A width price from what noise can gain (WP): result

2026-12-26, development evidence. Plan and rule of reading: `PLAN_WP.md`, registered before any accuracy was computed. All on the PC, on stored readings and stored runs of PROP (fbe496d). PROP is unchanged. Seeds 93-94 and the reserved feeders were not touched.

## Answer

**Not worth complete runs, by the rule fixed before the test. PROP keeps its width price.**

| condition for NOISE less PROP | needed | result | |
|---|---|---:|---|
| 1. real feeders, mean of 56 runs | +2.0 points or more | +1.5 [-1.0, +4.0] | fails |
| 2. largest loss among F83, F101, F100, F397 | 2.0 points or less | 3.5 (F397) | fails |
| 3. synthetic cases, 8 days / 6 days | not below -0.2 | -0.76 / -0.16 | fails at 8 days |

- PROP's price is indeed higher than what noise alone can gain, by about 3 at nodes of 11 to 22 branches. So the suspicion that started this test is right.
- But this surplus protects. The new price lets in a false line at about 5% of the wide nodes, exactly as it was built to do. One false line on a tree that was right costs up to half of the customers.
- The gain on F34, F95 and F36 comes from lines that are nearly right, not exactly right: over their 24 runs 1 more true line and 8 more false ones. MAST accuracy rises there; the right path stays equal and F1 does not rise.

![Prices and accuracy](figures/wp_prices.png)

## 1. The price at the nodes of the stored runs

G is the largest drop of RSS/2 that any union of the node's branches makes on readings of the fitted tree with fresh noise. NOISE charges max(0, 95% of G - line price), NOISE99 the same with 99%. All nodes at which the stored runs generated a line; means.

| branches | nodes | G: mean / 95% / 99% | line price | width price PROP | NOISE | NOISE99 |
|---|---:|---|---:|---:|---:|---:|
| 3-5 | 89 | 1.7 / 3.8 / 5.4 | 7.5 | 1.2 | 0.0 | 0.0 |
| 6-10 | 84 | 3.7 / 6.3 / 8.0 | 7.4 | 2.9 | 0.0 | 0.7 |
| 11-14 | 184 | 5.5 / 8.5 / 10.3 | 7.5 | 4.4 | 1.0 | 2.8 |
| 15-18 | 203 | 6.9 / 10.2 / 12.1 | 7.5 | 5.7 | 2.7 | 4.6 |
| 19-22 | 127 | 8.3 / 12.0 / 14.0 | 7.6 | 7.0 | 4.4 | 6.3 |
| 23-26 | 50 | 9.9 / 13.7 / 15.7 | 7.6 | 8.4 | 6.1 | 8.0 |
| 27-32 | 41 | 11.7 / 15.9 / 17.4 | 7.8 | 10.1 | 8.1 | 9.6 |
| 33-45 | 41 | 15.1 / 19.7 / 21.8 | 7.7 | 13.6 | 12.0 | 14.1 |
| 46 and more | 19 | 22.1 / 27.7 / 29.5 | 7.8 | 19.6 | 19.9 | 21.6 |

PROP's price is close to the 99% level: a little above it up to 26 branches, about equal from 27 on, below it at 46 or more. At very wide nodes even the 95% level is above PROP's price in half of the cases.

## 2. Real feeders

MAST accuracy, %, mean of eight runs a feeder (two draws, 8 / 12 / 16 / 20 days). Intervals over the seven feeders.

| feeder | PROP | NOISE | NOISE99 | NONE | NOISE less PROP | NOISE99 less PROP | NONE less PROP |
|---|---:|---:|---:|---:|---:|---:|---:|
| F83 | 100.0 | 98.5 | 100.0 | 89.5 | -1.5 | +0.0 | -10.5 |
| F101 | 99.8 | 99.8 | 99.8 | 96.0 | +0.0 | +0.0 | -3.8 |
| F100 | 92.1 | 92.3 | 92.3 | 89.0 | +0.3 | +0.3 | -3.1 |
| F397 | 85.5 | 82.0 | 85.5 | 73.9 | -3.5 | +0.0 | -11.6 |
| F34 | 68.9 | 71.6 | 71.6 | 78.8 | +2.7 | +2.7 | +9.9 |
| F95 | 50.7 | 56.6 | 52.5 | 63.9 | +5.9 | +1.9 | +13.2 |
| F36 | 42.1 | 48.3 | 42.1 | 50.2 | +6.2 | +0.0 | +8.2 |
| **mean** | **77.0** | **78.5** | **77.7** | **77.3** | +1.5 [-1.0, +4.0] | +0.7 [+0.0, +1.5] | +0.3 [-6.4, +7.3] |

| days | PROP | NOISE | NOISE99 | NONE | NOISE less PROP | NOISE99 less PROP | NONE less PROP |
|---|---:|---:|---:|---:|---:|---:|---:|
| 8 | 70.3 | 72.8 | 70.8 | 73.1 | +2.4 [+0.5, +4.9] | +0.5 [+0.0, +1.4] | +2.8 [-3.5, +9.2] |
| 12 | 73.6 | 79.0 | 75.8 | 77.4 | +5.4 [+1.1, +10.6] | +2.2 [+0.0, +4.4] | +3.8 [-6.0, +13.7] |
| 16 | 80.9 | 79.6 | 80.9 | 75.8 | -1.3 [-3.8, +0.0] | +0.0 | -5.1 [-12.0, +2.4] |
| 20 | 83.2 | 82.5 | 83.3 | 83.1 | -0.7 [-3.2, +1.7] | +0.1 [+0.0, +0.4] | -0.1 [-5.7, +4.9] |

The new price helps while the records are short and hurts when they are long. With more days the true lines pay PROP's price by themselves, and what is left to gain is mostly noise.

| mean of the 56 runs | PROP | NOISE | NOISE99 | NONE |
|---|---:|---:|---:|---:|
| customers with the right path, % | 48.8 | 47.8 | 49.4 | 41.7 |
| line F1, % | 70.4 | 69.3 | 70.4 | 64.2 |
| true lines found, of 280 | 177 | 179 | 178 | 179 |
| false lines a tree | 1.04 | 1.29 | 1.09 | 2.02 |

**NONE, no width price at all, shows the trade-off in full.** F34, F95 and F36 gain 8 to 13 points, the other four lose 3 to 12, and the mean stays the same. It finds 2 more true lines than PROP (on F100 and F397) and adds 55 false ones. On F34, F95 and F36 it finds no additional true line and adds 32 false ones, which group the customers nearly right: MAST accuracy rises, F1 falls by 3 to 9 points.

NOISE changes the selection in 15 of the 56 runs: 10 become better, 3 worse, 2 stay equal in accuracy. NOISE99 changes 6: 4 better, none worse. NONE changes 38: 21 better, 16 worse.

| run | selection changes in pass | customers right: PROP, NOISE | lines (false): PROP, NOISE | H of the NOISE tree less PROP's |
|---|---:|---|---|---:|
| F83, draw 1, 20 days | 1 | 51, 45 of 51 | 2 (0), 3 (1) | -2.2 |
| F100, draw 1, 20 days | 1 | 47, 48 of 49 | 4 (1), 5 (1) | -0.0 |
| F397, draw 0, 8 days | 1 | 45, 45 of 68 | 2 (1), 4 (3) | -16.9 |
| F397, draw 1, 16 days | 2 | 53, 41 of 68 | 4 (2), 6 (4) | -3.9 |
| F397, draw 1, 20 days | 1 | 62, 55 of 68 | 4 (3), 5 (4) | -1.9 |
| F34, draw 0, 8 days | 1 | 44, 49 of 78 | 5 (1), 6 (2) | -3.5 |
| F34, draw 1, 12 days | 1 | 46, 58 of 78 | 5 (0), 6 (1) | -5.8 |
| F95, draw 0, 8 days | 2 | 34, 46 of 74 | 5 (1), 6 (2) | -4.3 |
| F95, draw 0, 12 days | 1 | 28, 40 of 74 | 5 (1), 6 (2) | -3.4 |
| F95, draw 1, 12 days | 1 | 31, 42 of 74 | 5 (1), 6 (2) | -7.0 |
| F95, draw 1, 16 days | 1 | 48, 48 of 74 | 6 (2), 6 (2) | 0.0 |
| F36, draw 0, 8 days | 2 | 17, 23 of 52 | 3 (2), 4 (2) | -3.1 |
| F36, draw 0, 12 days | 2 | 18, 28 of 52 | 3 (0), 4 (1) | -2.3 |
| F36, draw 0, 20 days | 2 | 26, 31 of 52 | 4 (1), 5 (2) | -2.6 |
| F36, draw 1, 12 days | 2 | 17, 22 of 52 | 3 (1), 4 (2) | -2.9 |

## 3. Synthetic cases

96 cases a length, seeds 81-86. Every changed selection met a stored complete run, so no new search was needed here.

| | PROP | NOISE | NOISE99 | NONE |
|---|---:|---:|---:|---:|
| 8 days: MAST accuracy, % | 99.08 | 98.32 | 98.90 | 96.66 |
| better / worse than PROP | | 5 / 4 | 3 / 2 | 5 / 10 |
| false lines a tree | 0.16 | 0.23 | 0.18 | 0.29 |
| 6 days: MAST accuracy, % | 98.04 | 97.88 | 98.23 | 97.01 |
| better / worse than PROP | | 6 / 3 | 6 / 0 | 7 / 8 |
| false lines a tree | 0.41 | 0.41 | 0.38 | 0.48 |

The gains are small (1 to 3 customers, all at nodes of 4 to 14 branches). The losses are large: one case falls from 55 to 28 of 55 customers, the others by 6 to 9 customers.

## 4. Why a correct 95% price is not enough

Runs whose PROP tree is exactly the true tree have no line left to find. Every line that a lower price adds there is a false alarm.

| runs with the exact tree under PROP | runs | nodes of 10 branches or more | expected false alarms at 5% / 1% of them | runs with a new false line: NOISE | NOISE99 | NONE |
|---|---:|---:|---|---:|---:|---:|
| real feeders | 15 of 56 | 45 | 2.2 / 0.5 | 1 | 0 | 8 |
| synthetic, 8 days | 70 of 96 | 56 | 2.8 / 0.6 | 3 | 1 | 7 |
| synthetic, 6 days | 51 of 96 | 45 | 2.2 / 0.5 | 3 | 0 | 5 |

Observed and expected numbers agree. So the calculation of G is right, and the rule does what it promises. The promise is the problem: 5% at every wide node adds up over the tree and over the passes, while a false line at a wide node moves many customers at once. PROP's price stands near the 99% level, and this
test gives no reason to lower it.

NOISE99 loses nothing on the real feeders and stays within 0.2 points on the synthetic cases, but it gains only 0.7 points, below the 1.0 that the plan asks for. It was a sensitivity, not the candidate, and it is not proposed.

## 5. Checks and solver

- With PROP's prices the replay gives PROP's stored tree in all 56 + 192 runs.
- G by ascents equals the enumeration of all unions in 93 to 100% of the noise records, with the same 95% level at every node tried. Compared with the method's own bounded fit it is 0 to 1.7 too high at eight nodes, so NOISE is on the careful side.
- **Time limit.** The continued runs had 20 seconds a node problem (PROP: up to an hour). The same runs continued with PROP's prices under this limit end at PROP's stored tree in 15 of 15, so the limit does not explain the differences to PROP.
- **Node problems stopped at the limit**: NOISE 183 of 247, NOISE99 104 of 128, PROP's prices 187 of 229, NONE 461 of 699. These trees come from searches that are mostly without proof; a longer limit could still improve them a little.

## 6. Predictions against results

| prediction | result |
|---|---|
| 95% of G less line price below PROP's price at every node of 10 branches or more | right up to 45 branches (98 to 100% of the nodes), wrong at 46 or more (half of the nodes) |
| about 0 to 1 at 12 branches, 2 to 4 at 17 to 25 | about right: 1.0 at 11-14, 2.7 at 15-18, 4.4 at 19-22, 6.1 at 23-26 |
| NOISE changes 15 to 25 of 56 real runs, fewer than 15 of 192 synthetic | 15; 18 (more than predicted) |
| real feeders +2 to +4 points, mostly F34 and F95 | +1.5, mostly F95 and F36 |
| F397 loses 1 to 3 points | loses 3.5 |
| synthetic within 0.3 points | -0.76 at 8 days (wrong), -0.16 at 6 days |

## 7. What this means for the main question

REPORT_RF.md put about 3 of the 17 missing points at 20 days on the algorithm, all of it from the width price, if the better price could be chosen with the truth. This test tried the most natural way to choose it from the readings, and at 20 days it gains nothing (-0.7 points). So this part of the loss is a
trade-off between missed and false lines, not a mistake in the price. What is left points at the observations: more evidence for the weak end lines, by better placed orders (REPORT_RF6.md) or longer records.

Limits: runs that have been looked at many times; seven feeders; two noise draws on the same loads; 20 seconds a node problem in the continued runs; one new rule at two levels. A price of another kind is not ruled out.

## Files

`PLAN_WP.md` (plan, rule), `wp_noise.py` (G), `wp_test.py` (replay and continued runs), `wp_table.py` (tables), `wp_alarms.py` (section 4), `wp_figure.py` (figure). The case-by-case outputs stay off this public branch.
