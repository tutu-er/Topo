# RF6, step 1: can targeted orders make the weak lines visible? (a calculation, 2026-12-25, corrected 2026-12-26)

Development evidence. Plan, rule and predictions: `PLAN_RF6.md`, written before the numbers. No server, no change of PROP. The orders are placed with the true network, so this shows what the best placed orders could do, not what a method would reach.

## The answer

**It works on F34, for one line of F95, and not on F36 and F100.** After 8 passive days, three days of targeted orders make both weak lines of F34 clearly visible in both draws, the weakest one better than 20 passive days do. On F95 the line of 23 customers becomes clear;
its two weakest lines stay below or at their price, and so do two of F36's three, even when all orders of the three days go to one of them.

![](figures/rf6_lines.png)

| customers right after PROP's own selection step, %, mean of 5 other noise records | 8 + 3 days without orders | 8 + 3 days with targeted orders | 20 passive days |
|---|---:|---:|---:|
| F34 | 54.5 | **74.6** | 62.2 |
| F95 | 42.6 | 48.6 | 58.4 |
| F34 and F95 | 48.5 | 61.6 | 60.3 |
| F36 | 34.6 | 37.7 | 47.3 |
| F100 | 90.6 | 93.3 | 95.7 |

- **By the fixed rule a closed-loop test is worth it**: 8 of the 12 weak lines of F34 and F95 are clear (without orders 2; half were asked), and the registered accuracy measure, from the true tree, rises from 74.6 to 82.4%, by 7.8 points (5 were asked). It rises in three of the
  four cases, most in F34's second draw (+22), not in its first.
- *Correction 2026-12-26.* The first version said "unclear" (+2.6 points). My script had given draw 1 the random noise of draw 0; RF2's runs have their own noise for draw 1. The accuracies of draw 1 in sections 2 and 3 are now calculated with it (`redo`, `pick`). D, the costs and the 20
  noise records are not affected.
- The table above is a measure added later. It is optimistic, because the true lines are among the candidates; the candidates are the same in all three columns.
- **The width price takes much of the gain.** On F95 the line of 23 customers pays its price in 95 to 100% of 20 noise records with targeted orders, but in only 30 to 35% when the width price is added. For F34's second line it is 75 to 100% and 25 to 65%.
- **PROP's own orders were not badly aimed.** On the same days (P1.1b) they gave half of the extra evidence of the targeted ones (sum over the weak lines 36 of 72), for 77% of the money. The largest single
  difference is one line of F34 in one draw (6.0 against 17.4).

## Setting

F34, F95 (main), F36, F100; two draws; lines from 0.5 mOhm on; 8 passive days from the first hour of the record, then days 9, 10 and 11 with orders. Participants, offers, delivery, rebound and limits are PROP's. Every hour's order is the exact best one for the open questions
(true lines, and every customer against its closest wrong place). D is the rise of RSS/2 on error-free readings when a true line is left out; a line pays when D is above its price (about 7.8) and is called clear from the price + 4.6 on.

## 1. The weak lines

| case | line, customers | price | 8 days | 8 + 3 none | 20 days | all: 1 / 2 / 3 days | one line only, 3 days | every customer takes part | twice the cap |
|---|---:|---:|---:|---:|---:|---|---:|---:|---:|
| F34, 0 | 17 | 7.8 | 3.6 | 5.2 | 10.8 | 10.1 / 15.2 / 18.7 | 20.1 | 25.3 | 19.6 |
| F34, 0 | 17 | 7.8 | 7.2 | 9.0 | 15.9 | 9.1 / 11.2 / 13.6 | 14.5 | 41.2 | 13.3 |
| F34, 1 | 17 | 7.8 | 3.7 | 5.3 | 10.9 | 9.5 / 14.6 / 19.2 | 19.8 | 52.5 | 19.0 |
| F34, 1 | 17 | 7.8 | 7.2 | 9.1 | 16.0 | 11.9 / 15.7 / 19.4 | 22.2 | 29.8 | 22.2 |
| F95, 0 | 32 | 7.8 | 10.4 | 14.7 | 24.9 | 12.8 / 14.6 / 15.8 | 17.9 | 18.4 | 17.0 |
| F95, 0 | 23 | 7.8 | 6.1 | 8.3 | 15.6 | 9.4 / 12.7 / 14.0 | 15.3 | 13.8 | 15.0 |
| F95, 0 | 18 | 7.8 | 2.3 | 3.2 | 4.9 | 2.9 / 3.3 / 3.7 | 3.8 | 6.8 | 3.8 |
| F95, 0 | 13 | 7.8 | 4.5 | 6.6 | 12.8 | 5.3 / 6.2 / 7.0 | 7.2 | 9.2 | 7.0 |
| F95, 1 | 32 | 7.8 | 10.6 | 14.9 | 25.0 | 12.8 / 14.9 / 16.7 | 20.1 | 19.6 | 16.4 |
| F95, 1 | 23 | 7.8 | 6.2 | 8.5 | 15.8 | 9.9 / 13.3 / 15.1 | 21.1 | 13.4 | 25.7 |
| F95, 1 | 18 | 7.8 | 2.3 | 3.2 | 5.0 | 3.1 / 3.8 / 4.6 | 5.3 | 8.8 | 5.2 |
| F95, 1 | 13 | 7.8 | 4.4 | 6.6 | 12.8 | 5.4 / 6.5 / 7.8 | 7.9 | 9.8 | 7.6 |
| F36, 0 | 16 | 7.4 | 0.7 | 1.1 | 2.2 | 1.5 / 2.1 / 2.7 | 3.0 | - | - |
| F36, 0 | 13 | 7.4 | 5.2 | 7.0 | 16.4 | 6.4 / 7.5 / 8.0 | 8.7 | - | - |
| F36, 0 | 12 | 7.4 | 1.5 | 2.2 | 3.8 | 1.7 / 2.0 / 2.4 | 2.5 | - | - |
| F36, 1 | 16 | 7.5 | 0.7 | 1.1 | 2.2 | 1.1 / 1.4 / 1.6 | 1.7 | - | - |
| F36, 1 | 13 | 7.5 | 5.1 | 6.9 | 16.5 | 6.2 / 7.3 / 7.7 | 8.2 | - | - |
| F36, 1 | 12 | 7.5 | 1.5 | 2.2 | 3.8 | 2.2 / 3.0 / 3.7 | 4.4 | - | - |
| F100, 0 | 33 | 7.4 | 3.7 | 5.0 | 8.6 | 4.5 / 5.2 / 5.9 | 6.0 | - | - |
| F100, 1 | 33 | 7.4 | 3.7 | 5.0 | 8.5 | 4.6 / 5.5 / 6.3 | 6.2 | - | - |

"all": orders for all open questions together. "One line only": all orders of the three days for this line. The last two columns are sensitivities: every customer takes part (not realistic), and twice the hourly power limit.

| | weak lines | 8 days | none | 20 days | all | one | every | cap |
|---|---:|---|---|---|---|---|---|---|
| F34 and F95 | 12 | 2 / 0 | 6 / 2 | 10 / 8 | 9 / 8 | 9 / 8 | 11 / 8 | 8 / 8 |
| F34 | 4 | 0 / 0 | 2 / 0 | 4 / 2 | 4 / 4 | 4 / 4 | 4 / 4 | 4 / 4 |
| F95 | 8 | 2 / 0 | 4 / 2 | 6 / 6 | 5 / 4 | 5 / 4 | 7 / 4 | 4 / 4 |
| F36 | 6 | 0 / 0 | 0 / 0 | 2 / 2 | 2 / 0 | 2 / 0 | - | - |
| F100 | 2 | 0 / 0 | 0 / 0 | 2 / 0 | 0 / 0 | 0 / 0 | - | - |

- **What decides is the resistance, then who sits behind the line.** The evidence grows with the square of the resistance. F34's weak lines have 2.1 mOhm, and two batteries and five shiftable loads behind each: about 7 kW of orders inside. F95's two weakest have
  1.0 and 1.1 mOhm: a quarter of the evidence for the same power. In draw 0 no battery and four small loads sit behind them (about 1 kW inside), in draw 1 one battery and five loads (3 to 4 kW).
- **With every customer taking part** F34's lines get more evidence still, but F95's two weakest reach only 7 to 10: near their price, not clear. Half of these order problems stopped at 20 seconds, so a little more may be possible. Twice the power limit changes little.
- **Could a cleverer plan do more?** The plan is made hour by hour, without looking ahead. As a generous estimate I gave every hour the best order for the line with all participants fresh, their full range and the real loads known (`bound`; not a strict limit, because the
  later rebound of the loads is left out):

| case | line, customers | best plan found | generous estimate | price / clear |
|---|---:|---:|---:|---:|
| F95, 0 | 18 | 3.8 | 9.5 | 7.8 / 12.4 |
| F95, 0 | 13 | 7.2 | 11.3 | 7.8 / 12.4 |
| F95, 1 | 18 | 5.3 | 12.5 | 7.8 / 12.4 |
| F95, 1 | 13 | 7.9 | 15.4 | 7.8 / 12.4 |
| F36, 0 | 16 | 3.0 | 5.8 | 7.5 / 12.1 |
| F36, 0 | 12 | 2.5 | 5.2 | 7.5 / 12.1 |
| F36, 1 | 16 | 1.7 | 5.0 | 7.5 / 12.1 |
| F36, 1 | 12 | 4.4 | 7.6 | 7.5 / 12.1 |
| F100, 0 | 33 | 6.0 | 7.8 | 7.4 / 12.0 |
| F100, 1 | 33 | 6.2 | 9.7 | 7.4 / 12.0 |

  For F36 and F100 even this stays below "clear". F95's line of 13 customers might be brought above its price by a plan that looks ahead, the line of 18 with luck; neither would then be safe against the width price of 5 to 7.

- F34 uses 16 of the 21 kW it may move an hour: there the participants are the limit. F95, F36 and F100 use nearly all of theirs.
- F100's line of 33 customers sits behind one of 34. One customer separates them, so orders inside it hardly help (5.0 to about 6).

## 2. The customers

| case | customers | close: 8 days / none / all / 20 days | from the truth: 8 / 12 / 16 / 20 days | 8 + 3 none | all | every | cap |
|---|---:|---|---|---:|---:|---:|---:|
| F34, 0 | 78 | 42 / 41 / 38 / 32 | 84.6 / 84.6 / 74.4 / 89.7 | 79.5 | 79.5 | 87.2 | 82.1 |
| F34, 1 | 78 | 42 / 41 / 40 / 32 | 82.1 / 83.3 / 87.2 / 91.0 | 73.1 | 94.9 | 98.7 | 93.6 |
| F95, 0 | 74 | 52 / 52 / 52 / 52 | 73.0 / 77.0 / 70.3 / 67.6 | 75.7 | 78.4 | 79.7 | 81.1 |
| F95, 1 | 74 | 52 / 52 / 52 / 52 | 64.9 / 70.3 / 77.0 / 78.4 | 70.3 | 77.0 | 77.0 | 78.4 |
| F36, 0 | 52 | 40 / 40 / 40 / 40 | 44.2 / 53.8 / 48.1 / 59.6 | 63.5 | 61.5 | - | - |
| F36, 1 | 52 | 40 / 40 / 40 / 40 | 46.2 / 48.1 / 50.0 / 55.8 | 48.1 | 48.1 | - | - |
| F100, 0 | 49 | 29 / 16 / 1 / 0 | 91.8 / 95.9 / 95.9 / 95.9 | 85.7 | 93.9 | - | - |
| F100, 1 | 49 | 29 / 16 / 1 / 0 | 83.7 / 98.0 / 98.0 / 98.0 | 85.7 | 89.8 | - | - |
| **F34 and F95** | | | 76.1 / 78.8 / 77.2 / 81.7 | 74.6 | 82.4 | 85.7 | 83.8 |

- Orders help little with placing single customers on F34, F95 and F36: as many as before have a wrong place that error-free readings cannot tell from the true one (difference below 3). On F100 they do it in three days (16 to 1).
- The registered measure from the truth depends much on the noise record: on F95 it falls with more passive days in draw 0 and rises in draw 1. With two records a feeder it is a coarse yardstick.

## 3. What PROP's selection would take (added after the registered measures)

From PROP's own tree of the 8 passive days, its selection step with its prices runs on the new readings, with the true lines among the candidates; then single customers are moved.

| case | PROP at 8 days | 8 + 3 none | 8 + 3 targeted | 12 / 16 / 20 days | PROP really at 12 / 16 / 20 days |
|---|---:|---:|---:|---|---|
| F34, 0 | 56.4 | 59.0 | 69.2 | 67.9 / 74.4 / 73.1 | 67.9 / 74.4 / 73.1 |
| F34, 1 | 57.7 | 59.0 | 94.9 | 59.0 / 71.8 / 91.0 | 59.0 / 71.8 / 91.0 |
| F95, 0 | 45.9 | 59.5 | 58.1 | 55.4 / 54.1 / 56.8 | 37.8 / 54.1 / 56.8 |
| F95, 1 | 37.8 | 41.9 | 60.8 | 41.9 / 64.9 / 66.2 | 41.9 / 64.9 / 66.2 |
| F36, 0 | 32.7 | 34.6 | 34.6 | 34.6 / 48.1 / 50.0 | 34.6 / 48.1 / 50.0 |
| F36, 1 | 42.3 | 42.3 | 42.3 | 42.3 / 50.0 / 46.2 | 32.7 / 50.0 / 46.2 |
| F100, 0 | 91.8 | 85.7 | 93.9 | 89.8 / 93.9 / 93.9 | 89.8 / 95.9 / 95.9 |
| F100, 1 | 83.7 | 79.6 | 85.7 | 81.6 / 91.8 / 95.9 | 85.7 / 98.0 / 95.9 |
| **F34 and F95** | 49.5 | 54.8 | 70.8 | 56.1 / 66.3 / 71.8 | 51.7 / 66.3 / 71.8 |
| **F36 and F100** | 62.6 | 60.6 | 64.1 | 62.1 / 70.9 / 71.5 | 60.7 / 73.0 / 72.0 |

"PROP really" are RF2's runs. The candidates hold PROP's trees of all lengths, so the agreement with them is partly built in.

**One noise record says little.** With the runs' own noise F34's weakest line shows 10.6 and 15.7 in place of 18.7 and 19.2 (targeted orders), F95's line of 23 customers 6.4 and 17.2 in place of 14.0 and 15.1. I therefore repeated the test with 20 other noise records, the
same ones for both draws (accuracy: 5):

| case | line, customers | pays its price: 8 + 3 none / targeted / 20 days | pays price and width price | customers right, %: none / targeted / 20 days |
|---|---:|---|---|---|
| F34, 0 | 17 | 15 / 100 / 75% | 0 / 90 / 20% | 52.3 / 75.9 / 66.4 |
| F34, 0 | 17 | 40 / 75 / 90% | 10 / 25 / 60% |  |
| F34, 1 | 17 | 20 / 100 / 75% | 0 / 80 / 20% | 56.7 / 73.3 / 57.9 |
| F34, 1 | 17 | 40 / 100 / 90% | 10 / 65 / 60% |  |
| F95, 0 | 32 | 100 / 100 / 100% | 100 / 100 / 100% | 41.6 / 52.2 / 62.7 |
| F95, 0 | 23 | 55 / 95 / 100% | 0 / 30 / 45% |  |
| F95, 0 | 18 | 10 / 15 / 20% | 0 / 0 / 0% |  |
| F95, 0 | 13 | 55 / 55 / 90% | 10 / 15 / 65% |  |
| F95, 1 | 32 | 100 / 100 / 100% | 95 / 100 / 100% | 43.5 / 45.1 / 54.1 |
| F95, 1 | 23 | 55 / 100 / 100% | 0 / 35 / 45% |  |
| F95, 1 | 18 | 15 / 25 / 25% | 0 / 0 / 0% |  |
| F95, 1 | 13 | 50 / 70 / 90% | 10 / 15 / 75% |  |
| F36, 0 | 16 | 0 / 10 / 10% | 0 / 0 / 0% | 32.7 / 37.3 / 45.4 |
| F36, 0 | 13 | 65 / 65 / 90% | 5 / 10 / 85% |  |
| F36, 0 | 12 | 5 / 0 / 10% | 0 / 0 / 0% |  |
| F36, 1 | 16 | 0 / 0 / 10% | 0 / 0 / 0% | 36.5 / 38.1 / 49.2 |
| F36, 1 | 13 | 65 / 65 / 90% | 10 / 25 / 85% |  |
| F36, 1 | 12 | 5 / 20 / 5% | 0 / 0 / 0% |  |
| F100, 0 | 33 | 10 / 25 / 55% | 10 / 25 / 50% | 91.0 / 93.9 / 96.3 |
| F100, 1 | 33 | 15 / 30 / 50% | 10 / 30 / 45% | 90.2 / 92.7 / 95.1 |
| **F34** | | | | 54.5 / 74.6 / 62.2 |
| **F95** | | | | 42.6 / 48.6 / 58.4 |
| **F36** | | | | 34.6 / 37.7 / 47.3 |
| **F100** | | | | 90.6 / 93.3 / 95.7 |
| **F34 and F95** | | | | 48.5 / 61.6 / 60.3 |

Targeted less no orders, in customers, record by record: F34 +21, +11, +12, +23, +25 and +11, 0, +13, +13, +28; F95 +3, +17, -3, +18, +4 and +3, 0, +1, 0, +2. The starting tree is always that of the run's own noise.

## 4. PROP's own orders beside the targeted ones

P1.1b's days: 5 passive days from E15's start day, then three days.

| case | line, customers | 5 days | none | PROP's orders | targeted | CNY PROP / targeted |
|---|---:|---:|---:|---:|---:|---|
| F34, 0 | 17 | 2.4 | 4.1 | 6.0 | 17.4 | 2468 / 4991 |
| F34, 0 | 17 | 4.8 | 6.8 | 8.5 | 11.1 | 2468 / 4991 |
| F34, 0 | 13 | 8.4 | 12.6 | 15.1 | 17.1 | 2468 / 4991 |
| F34, 1 | 17 | 1.8 | 3.8 | 15.3 | 18.9 | 4168 / 4964 |
| F34, 1 | 17 | 4.0 | 7.5 | 13.5 | 19.4 | 4168 / 4964 |
| F34, 1 | 13 | 10.7 | 16.8 | 17.6 | 17.1 | 4168 / 4964 |
| F95, 0 | 32 | 6.2 | 10.3 | 12.2 | 13.1 | 3370 / 4010 |
| F95, 0 | 23 | 4.7 | 6.0 | 8.6 | 11.1 | 3370 / 4010 |
| F95, 0 | 18 | 1.4 | 2.3 | 2.3 | 2.7 | 3370 / 4010 |
| F95, 0 | 13 | 2.5 | 4.4 | 4.7 | 4.8 | 3370 / 4010 |
| F95, 1 | 32 | 6.4 | 10.8 | 12.0 | 13.5 | 3926 / 4212 |
| F95, 1 | 23 | 2.4 | 4.7 | 9.7 | 13.7 | 3926 / 4212 |
| F95, 1 | 18 | 1.2 | 2.0 | 2.4 | 3.2 | 3926 / 4212 |
| F95, 1 | 13 | 2.7 | 4.9 | 5.4 | 6.0 | 3926 / 4212 |

Added to these lines in three days, sum: none 37.4, PROP 73.9, targeted 109.8

## 5. Cost

| case | plan | CNY | kWh | kW an hour (cap) | customers used | hours | order problems solved / stopped |
|---|---|---:|---:|---|---:|---:|---|
| F34, 0 | all | 4875 | 1139 | 16.3 (21.2) | 30 of 78 | 72 | 72 / 0 |
| F34, 1 | all | 4985 | 1152 | 16.4 (21.2) | 29 of 78 | 72 | 72 / 0 |
| F95, 0 | all | 3892 | 878 | 13.0 (14.3) | 23 of 74 | 72 | 71 / 1 |
| F95, 1 | all | 4252 | 992 | 14.4 (14.3) | 33 of 74 | 72 | 65 / 7 |
| F36, 0 | all | 2923 | 676 | 9.7 (9.5) | 17 of 52 | 72 | 72 / 0 |
| F36, 1 | all | 2854 | 666 | 9.6 (9.5) | 28 of 52 | 72 | 68 / 4 |
| F100, 0 | all | 2581 | 637 | 8.9 (9.0) | 20 of 49 | 72 | 72 / 0 |
| F100, 1 | all | 2672 | 642 | 9.0 (9.0) | 25 of 49 | 72 | 67 / 5 |
| F34, 0 | every | 6223 | 1522 | 21.4 (21.2) | 50 of 78 | 72 | 62 / 10 |
| F34, 0 | cap | 4980 | 1170 | 16.7 (42.3) | 30 of 78 | 72 | 72 / 0 |
| F34, 1 | every | 6131 | 1526 | 21.4 (21.2) | 50 of 78 | 72 | 63 / 9 |
| F34, 1 | cap | 4993 | 1161 | 16.5 (42.3) | 29 of 78 | 72 | 72 / 0 |
| F95, 0 | every | 3628 | 989 | 14.1 (14.3) | 74 of 74 | 72 | 12 / 60 |
| F95, 0 | cap | 4684 | 1042 | 15.3 (28.6) | 23 of 74 | 72 | 72 / 0 |
| F95, 1 | every | 3654 | 1028 | 14.4 (14.3) | 74 of 74 | 72 | 7 / 65 |
| F95, 1 | cap | 7201 | 1687 | 24.0 (28.6) | 33 of 74 | 72 | 72 / 0 |

The targeted plan spends whatever the limits allow; it does not weigh money against evidence, as PROP does. The printed limit is that of the first day; as in PROP it is
recalculated for every day from the days before, and rises by up to 5%.

## 6. Predictions

- Right: none of F36's lines of 12 and 16 customers becomes clear; about half of the weak lines of F34 and F95 do (8 of 12, but 2 of them without orders too); who takes part matters more than the power limit on F34.
- Too low: the registered accuracy measure (+4 predicted, +7.8 found).
- Right only in part: orders for one line alone add 5 to 15 (F34 +5 to +15, F95's line of 23 +7 and +13, but F95's two weakest +0.6 to +2.1).
- Wrong: with every customer taking part the evidence at least doubles (true for 2 of 12 lines); PROP's own orders give less than a third (they give about half).

## 7. Checks

All logged orders of the 28 realistic plans went through the study's own replay: D within 2% (the tables use the noise scale of the longer record, the replay that of the 8 days). A plain bounded least-squares fit without the method's code
gives the replay's D to two decimals. No order went to a customer who takes no part; every limit is kept (one hour passes the
power limit by 0.000002 kW, solver rounding); voltages stay within 0.003 pu of the range of the days before. Of the 2016 order problems of these plans 1932 are solved to 1%, 84 stopped at 20 seconds. The fixed fit behind the generous estimate gives exactly
D on the plan's own readings.

## 8. What I would do next

1. **The width price first**, on this PC and on stored readings (*done 2026-12-26, `REPORT_WP.md`: the new price is not worth it by its fixed rule, so PROP's price stays and item 2 is next*). It blocks lines that are visible, with orders and without. As long as it stands, better orders are partly wasted. Any new rule must keep F83, F101, F100 and F397.
2. **Then a closed-loop test of targeted probing**, with questions taken from PROP's tree and not from the truth. The fixed rule asks for it. What it can gain is on lines like F34's. It needs the server and your word.
3. **F95 and F36 need more days, not more orders**: 20 ordinary days show their lines at least as well as 8 + 3 days with orders. F95's line of 18 and F36's lines of 12 and 16 customers stay hidden even then.

Limits: four feeders, of which two decide; one 20-day record of loads; the orders know the truth and are planned hour by hour; the selection step does not search for new wrong lines, so all its accuracies are optimistic; the noise records change the random noise, not the fixed gain errors.

Files: `rf6_probe.py` (calculation and checks), `rf6_table.py` (tables), `rf6_figure.py`.
