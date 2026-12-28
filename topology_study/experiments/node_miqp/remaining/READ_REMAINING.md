# Results of the remaining development experiments

Written group by group as the queue finishes them (`readout.py`, readings registered in PLAN_REMAINING.md). Development seeds 81-86 only.
Seed 81 is the small test of each experiment. The readings that count are those over all its cases.

## P2.1 Transfer: every method on every rule's data

**All 96 cases (2026-12-23 19:39 UTC).** 960 jobs in two groups, no failure, digests equal, both group checks passed. MAST (%), by method and data:

| Method | no orders | RAND-H (5) | RAND-F (2) | EXC | PROP | PROP's data less no orders |
|---|---|---|---|---|---|---|
| Best of nine builders (chosen with the truth) | 16.1 | 16.8 | 16.8 | 16.7 | 16.6 | +0.6 [-0.2, 1.3] |
| RG, tuned | 36.7 | 39.3 | 39.7 | 39.2 | 39.6 | +2.9 [1.4, 4.5] |
| RNJ, tuned | 45.2 | 47.8 | 46.5 | 46.1 | 49.0 | +3.8 [0.9, 7.0] |
| SB (first repetition) | 54.1 | 56.6 | 56.7 | 57.2 | 55.5 | +1.4 [0.5, 2.4] |
| Algorithm 1, one start | 97.9 | 98.9 | 98.8 | 98.9 | 99.4 | +1.5 [1.0, 2.2] |
| Day end with both starts | 97.9 | 98.9 | 99.0 | 98.9 | 99.5 | +1.6 [0.9, 2.3] |
| Both starts less SB | +43.8 | +42.3 | +42.3 | +41.8 | +44.0 | |

- **Reading: both effects are present.** Method effect: every interval lies above +31. Data effect: present for RNJ, RG, SB and both forms of Algorithm 1, not
  shown for the best builder.
- The method effect is about 25 times the data effect. Both starts and one start differ by 0.0 to 0.2 points (2 to 6 cases of 96).
- RNJ's gain rests on few cases (47 better, 41 worse). On seeds 84-86, which did not tune the tolerances, RNJ gains 5.2 points [1.6, 8.8] and RG 3.5 [1.4, 5.6].
- PROP's data against RAND-H's: +0.6 [0.3, 0.9] for both starts and +0.5 [0.2, 0.9] for one start. Not shown for any other method; SB -1.2 [-2.9, 0.5]. So the orders help
  the method whose questions they answer.
- Prediction: right (both present; the builders gain little).
- Seed 81 alone, read first, had shown the same: method effect 42-45, data effect +1.4 for both starts.

## P1.1 Real feeders, one probing day

**All 14 cases (seven feeders, two draws; 2026-12-24 15:11 UTC).** Groups EDP1, EDP2 and EDP3 (F34 and F95 with the repaired solver), 70 jobs, no failure, digests equal, every check passed.

| Method and days | MAST % [95%] | Right path % | Behind cabinets % | Cabinet lines | False lines | Exact | Certified: true / false | MIQPs stopped |
|---|---|---|---|---|---|---|---|---|
| PROP 5 + 0 (the start) | 66.9 [50.2, 85.2] | 31.0 | 27.5 | 20/30 | 19 | 2 of 14 | 6 / 0 | 226 of 615 |
| PROP 6 + 0 | 67.8 [51.9, 86.3] | 37.7 | 33.5 | 22/30 | 16 | 2 of 14 | 6 / 0 | 182 of 574 |
| No orders 5 + 1 | 71.0 [55.0, 88.1] | 36.8 | 33.0 | 21/30 | 20 | 2 of 14 | 7 / 0 | 307 of 901 |
| PROP 5 + 1 | 70.6 [54.3, 88.3] | 34.6 | 32.7 | 21/30 | 23 | 2 of 14 | 8 / 0 | 323 of 942 |
| SB 6 + 0 | 40.8 [31.7, 51.2] | 10.9 | 0.3 | 10/30 | 13 | 0 of 14 | - | 0 of 16 |

- **Registered reading: a gain from the orders is not shown on the real feeders.** PROP 5 + 1 less the day without orders -0.4 points [-1.6, +1.1]; 2 cases better, 6 worse, 6 equal; feeders 1 better, 4 worse, 2 equal.
  The prediction (a gain where a missing line has more than about 2 milliohm) was wrong; the part on F95 and F36 (little gain) was right.
- **The day itself helps, not the orders.** The day without orders is 4.0 points [1.4, 6.4] above the start, PROP's day 3.7 [0.3, 6.6]. The day end, which searches from two starts, is 3.2 points [-0.3, 6.9] above
  PROP 6 + 0 on the same amount of passive data; all of it comes from two cases (F34, draw 1: 51 meters against 34; F397, draw 0: 56 against 45).
- PROP on the probed data is far above SB after six passive days: +29.9 [14.9, 45.3], 12 cases better, 2 worse (F36).
- **The readings prefer a wrong tree.** In all 24 day ends with a wrong tree (12 with orders, 12 without) that tree scores better than the true one, by 2.4 to 18.4 H units. So even a complete search would not end at the true tree; whether it would end at a more accurate one is not known.
- **The orders reach the errors but add little evidence.** 35 true lines were missing at the start. For 30 of them the day asked about meters in which the closest line differs, for 24 such a meter had an order. The orders added 0.5 H units in
  the median (0.1 on F34 and F95, 1.1 on the others), beside 0.8 from the passive day. 17 lines had no positive evidence before the day, 16 after it, with or without orders. The day without orders found 5 of the 35 lines, PROP 3.
- **Cost of a day**: 902 CNY for 230 kWh, 136 orders to 22 homes; on F34 the orders used half of the hourly power cap (46 and 62%), elsewhere 80 to 98%.
- **Solver.** All 336 hourly order problems stopped at their time limit, so these are good, not proved, orders (a wider question: `../P1/READ_FORMULATION_COMPARISON.md`). About a third of the node MIQPs stopped at a limit, with and without orders.
- What two and three days with orders do: P1.1b, below.

**Small test: F100, draw 0 (49 meters; interim, 2026-12-23 22:40 UTC).** Group EDP1: 5 jobs, 9.0 job-h, digests equal; every check of the day, the day end, the participants and the certificates passed.

| | Meters kept, of 49 | MAST % | False lines | Certified: true / false |
|---|---|---|---|---|
| PROP, 5 + 0 | 43 | 87.8 | 2 | 1 / 0 |
| PROP, 6 + 0 | 45 | 91.8 | 1 | 1 / 0 |
| 5 + 1 without orders | 45 | 91.8 | 1 | 1 / 0 |
| 5 + 1 with PROP's orders | 43 | 87.8 | 2 | 1 / 0 |
| SB, 6 + 0 | 18 | 36.7 | 0 | - |

- **No gain on this case: two meters fewer than without orders.** One case decides nothing; the registered reading needs all feeders.
- The missing 15-meter line was there at the start without two of its meters (3 and 7). Both were asked about from the first hour. The orders settled meter 3, which moved into the line at hour 19.
  Meter 7 stayed near zero (between -1.4 and 0.2 H units) and had no order. Meter 2 left the line at the day end, on evidence of less than 1 unit. The day without orders got the whole line right.
- PROP's tree fits the day's data better than the true tree by 4.9 H units (without orders 4.1). So the data prefer a wrong tree. The other missing line (33 meters, one fewer than
  the line around it) has negative evidence before and after the day and was not asked about.
- Cost of the day: 746 CNY for 198 kWh, 135 orders to 19 homes; the orders used 95% of the hourly power cap on average (52 to 100%).
- The reader now also says, for a missing line, how far the start's closest line was from it and whether those meters were asked about. This was added after this case; it describes and changes no reading.
- F34 and F95 are held (`../P3/NOTE_RHAT.md`); the nine other cases (EDP2) began their days then.

**Ten of the 14 cases (F36, F83, F100, F101, F397; interim, 2026-12-24 05:21 UTC; replaced by the reading above).** Groups EDP1 and EDP2, no failure, digests equal, every check passed. The registered reading needs all seven feeders;
F34 and F95 run now with the repaired solver (EDP3). The R-hat step was tested on all 20 logged probing days of these ten cases (with and without orders): sound in every one, so none needs a repeat.

| Method and days | MAST % [95%] | Right path % | Behind cabinets % | Cabinet lines | False lines | Exact | Certified: true / false | MIQPs stopped |
|---|---|---|---|---|---|---|---|---|
| PROP 5 + 0 (the start) | 79.6 [63.7, 94.0] | 36.7 | 27.6 | 10/18 | 15 | 2 of 10 | 5 / 0 | 109 of 357 |
| PROP 6 + 0 | 81.3 [65.9, 95.2] | 47.0 | 36.9 | 12/18 | 13 | 2 of 10 | 5 / 0 | 77 of 329 |
| No orders 5 + 1 | 83.1 [66.1, 95.2] | 45.7 | 36.2 | 11/18 | 15 | 2 of 10 | 5 / 0 | 148 of 521 |
| PROP 5 + 1 | 82.8 [65.1, 96.2] | 42.2 | 35.7 | 11/18 | 17 | 2 of 10 | 6 / 0 | 170 of 562 |
| SB 6 + 0 | 48.3 [39.0, 56.9] | 17.0 | 0.5 | 6/18 | 8 | 0 of 10 | - | 0 of 11 |

- **So far no gain from the orders**: PROP 5 + 1 less the day without orders -0.4 points [-2.1, +1.8] (2 cases better, 5 worse, 3 equal; feeders 1 / 3 / 1). Less PROP 6 + 0: +1.5 [-2.4, +5.1].
  PROP itself is far above SB on the same days: +33.0 [+12.8, +52.4], 8 cases better, 2 worse (F36).
- **The readings prefer a wrong tree.** In all 16 day ends with a wrong tree (8 with orders, 8 without) that tree scores better on the data than the true one, by 2.4 to 18.4 H units. So even a complete search would
  not end at the true tree.
- **The questions reached the errors, the orders did not settle them.** 21 true lines were missing at the start. None was a question of its own; for 19 of them, meters in which the closest line of the start
  differs were asked about, and for 15 such a meter had an order. The orders added evidence for 18 of the 21 lines, but little: 1.1 H units in the median, beside 2.3 from the passive day itself. At the day end PROP
  holds 3 of the 21 lines, the day without orders 5.
- Six of the 21 lines have no positive evidence before the day, and none of them turned positive with the orders (F36: 12 and 16 meters, F100: 33 meters, two draws each). The other 15 already had some (13 of them more than m), yet a
  wrong tree without them fits the noisy data better still.
- **Cost of a day**: 807 CNY for 208 kWh, 134 orders to 21 homes. F83 was exact from the start in both draws and still cost 564 and 686 CNY, because its lines were not certified.
- **What it means for applicability (no change of the design).** On these feeders the errors are whole wrong branches with an advantage of several H units, while one day of orders moves the evidence of a line by about one unit.
  One probing day is too little for that; more passive days do more (77.8% at 12 days, 82.5% at 16 over all 14 cases, before the repeated runs).

## P1.1b Real feeders, two and three probing days

**All 14 cases (seven feeders, two draws, seed 81; read 2026-12-25 01:04 UTC).** Groups EDM1 and EDM2, 84 jobs, 242 job-h, no failure, digests equal, every check passed.

| Method and days | MAST % [95%] | Right path % | Behind cabinets % | F1 | Cabinet lines | False lines | Exact | Certified: true / false | MIQPs stopped |
|---|---|---|---|---|---|---|---|---|---|
| PROP 5 + 0 (the start) | 66.9 [50.2, 85.2] | 31.0 | 27.5 | 0.566 | 20/30 | 19 | 2 of 14 | 6 / 0 | 226 of 615 |
| PROP 6 + 0 | 67.8 [51.9, 86.3] | 37.7 | 33.5 | 0.636 | 22/30 | 16 | 2 of 14 | 6 / 0 | 182 of 574 |
| PROP 7 + 0 | 69.5 [53.7, 87.8] | 40.9 | 37.6 | 0.661 | 23/30 | 13 | 2 of 14 | 8 / 0 | 177 of 578 |
| PROP 8 + 0 | 70.9 [55.0, 88.3] | 39.1 | 37.6 | 0.645 | 23/30 | 16 | 3 of 14 | 9 / 0 | 169 of 557 |
| No orders 5 + 1 | 71.0 [55.0, 88.1] | 36.8 | 33.0 | 0.605 | 21/30 | 20 | 2 of 14 | 7 / 0 | 307 of 901 |
| No orders 5 + 2 | 71.1 [55.3, 88.2] | 41.0 | 35.5 | 0.650 | 23/30 | 17 | 2 of 14 | 8 / 0 | 296 of 949 |
| No orders 5 + 3 | 72.3 [58.7, 87.7] | 38.4 | 36.7 | 0.635 | 23/30 | 18 | 2 of 14 | 9 / 0 | 247 of 892 |
| PROP 5 + 1 | 70.6 [54.3, 88.2] | 34.6 | 32.7 | 0.574 | 21/30 | 23 | 2 of 14 | 8 / 0 | 323 of 942 |
| PROP 5 + 2 | 73.9 [57.7, 90.2] | 38.0 | 32.4 | 0.612 | 23/30 | 22 | 2 of 14 | 10 / 0 | 283 of 945 |
| **PROP 5 + 3** | **76.2 [64.9, 89.0]** | 39.3 | 37.9 | 0.625 | 24/30 | 24 | 3 of 14 | 14 / 0 | 249 of 944 |
| SB 6 + 0 / 7 + 0 / 8 + 0 | 40.8 / 40.5 / 44.5 | 10.9 / 13.0 / 13.0 | 0.3 / 3.1 / 3.1 | 0.236 / 0.293 / 0.385 | 10 / 11 / 11 | 13 / 10 / 12 | 0 | - | 0 |

| Pair | Points [95%] | Cases better / worse / equal | Feeders |
|---|---|---|---|
| **PROP 5 + 3 less PROP 8 + 0 (main)** | +5.3 [-0.7, 11.1] | 6 / 3 / 5 | 4 / 1 / 2 |
| **PROP 5 + 3 less no orders 5 + 3 (second)** | +3.9 [-0.5, 7.9] | 7 / 3 / 4 | 3 / 2 / 2 |
| PROP 5 + 2 less PROP 7 + 0 | +4.4 [-2.2, 10.5] | 4 / 4 / 6 | 3 / 3 / 1 |
| PROP 5 + 2 less no orders 5 + 2 | +2.8 [-0.8, 5.9] | 5 / 3 / 6 | 4 / 2 / 1 |
| PROP 5 + 1 less no orders 5 + 1 | -0.4 [-1.6, 1.1] | 2 / 6 / 6 | 1 / 4 / 2 |
| No orders 5 + 3 less PROP 8 + 0 | +1.4 [-1.6, 3.9] | 5 / 1 / 8 | 3 / 1 / 3 |
| PROP 5 + 3 less PROP 5 + 1 | +5.6 [0.3, 11.4] | 9 / 2 / 3 | 4 / 2 / 1 |
| PROP 5 + 3 less SB 8 + 0 | +31.6 [17.6, 43.1] | 12 / 2 / 0 | 6 / 1 / 0 |

- **Registered reading: a gain from more probing days is not shown on the real feeders, and better than without orders is not shown.** Both intervals include zero, by little.
- **The direction is the one of the earlier ladder** (X240: 65.3% at 8 + 0, 73.9 at 5 + 3): with PROP 70.9 at 8 + 0 and 76.2 at 5 + 3. PROP is better than X240 at both ends; the step is smaller (5.3 points against 8.6).
- **The whole gain lies on two feeders.** Of the 45 meters over PROP 8 + 0, F95 gives 26 and F34 20; the five others together -1 (F397 +2, F101 +1, F83 and F36 0, F100 -4). Without F34 and F95 (a check added after the result): -0.2
  [-2.2, 1.1] against 8 + 0 and +0.4 [-2.4, 3.7] against no orders.
- **MAST gains, the other measures hardly move**: right paths 39.3 against 39.1%, F1 0.625 against 0.645, one more true cabinet line, 24 false lines against 16. The trees come nearer to the truth; they do not become right. Certificates: 14
  true ones against 9 (no orders: 9), none false. (*Corrected 2026-12-28:* counted for junction lines of the found tree only, `../certificates/certificates.py`; before 15 and 10, and in the table one more at 7 + 0, 5 + 2 and 5 + 3.)
- **The readings prefer a wrong tree.** All 11 wrong trees of PROP 5 + 3 fit the data better than the truth, by 1.7 to 17.7 H units (no orders: all 12, by 0.9 to 13.8).
- **Evidence.** Three days of orders add 2.1 H units to a missing line in the median (one day 0.5, two days 0.9), three days without orders 3.7. 24 of the 35 lines missing at 5 + 0 have positive evidence after three days (22 without orders),
  but PROP finds 7 of them, the days without orders 6. F36's lines of 12 and 16 meters stay negative throughout.
- **Money or patience (a comparison added after the result).** Three days cost 2684 CNY a case (1539 to 4121) for 685 kWh. PROP 5 + 3 is 1.7 points [-8.2, 6.2] below twelve passive days (77.8%) and 6.3 [2.1, 10.5] below sixteen (82.5%; 0
  feeders better, 6 worse). So the three paid days do about what four ordinary days more do.
- **Solver.** 249 of 944 node MIQPs of PROP's third day stopped at a limit; as on the first day the orders are good, not proved. One chain is one sample of PROP's orders.
- **Prediction**: right in all parts: +3 (-2 to +8) and +2 (-2 to +6), neither clearly above 0; the gain mostly on F34 and F95, none on F36 and F83; at most one wrong certificate (none).
- More draws on the same seven feeders would help little: the interval is over feeders, and the gain differs between them. If the paper wants the claim, it belongs in a confirmation on other feeders, with the same two comparisons.

**Group EDM1 (interim, 2026-12-24 16:27 UTC; replaced by the reading above).** 32 jobs, no failure, digests equal, group check passed. It holds PROP and SB at 7 + 0 on the 14 cases, and the first full chain (F100, draw 0). The registered reading needs EDM2.
- 7 + 0, 14 cases: PROP 69.5% (path 40.9%, 2 exact, 13 false lines, 8 lines certified, none wrong); SB 40.5%. PROP at 5, 6 and 8 days: 66.9, 67.8 and 70.9%. 177 of PROP's 578 node MIQPs stopped at a limit.
- F100, draw 0, meters kept of 49 after 1, 2 and 3 days: PROP 43, 45, 40; without orders 45, 45, 42; passive at 6, 7, 8 days 45, 48, 42. One case, no conclusion. Every wrong tree of a day fits the data better than the truth.

## P1.2 Four other layouts, one probing day

**All 48 cases (layouts A2s, A1b, A2s3, A2p2; seeds 81-86; 2026-12-24 05:55 UTC).** Groups LAY81 and LAY8286b, 288 jobs, digests equal, group checks passed, 204 job-h.

**Reading by the rule: the framework generalises.** PROP's day beats the day without orders with the interval above 0, and no layout is worse on average.

| Method and days | MAST % [95%] | Right path % | Behind cabinets % | F1 | Cabinet lines | False lines | Exact | Certified: true / false | MIQPs stopped |
|---|---|---|---|---|---|---|---|---|---|
| PROP 5 + 0 (the start) | 97.6 [96.0, 98.6] | 82.0 | 77.4 | 0.972 | 68/84 | 23 | 26 of 48 | 36 / 2 (corrected) | 4 of 2292 |
| PROP 6 + 0 | 99.0 [98.5, 99.4] | 87.9 | 84.8 | 0.984 | 73/84 | 15 | 33 of 48 | 43 / 2 | 1 of 1678 |
| No orders 5 + 1 | 98.5 [97.1, 99.4] | 89.3 | 86.5 | 0.984 | 75/84 | 14 | 34 of 48 | 44 / 1 | 1 of 2624 |
| **PROP 5 + 1** | **99.6 [99.4, 99.8]** | 97.3 | 96.6 | 0.995 | 82/84 | 3 | 41 of 48 | 54 / 0 | 0 of 2570 |
| PROP 8 + 0 (stored) | 99.4 [98.9, 99.8] | 95.4 | 94.3 | 0.994 | 80/84 | 6 | 41 of 48 | 60 / 1 | 0 of 1640 |
| SB 6 + 0 | 32.5 [30.5, 35.3] | 19.8 | 0.0 | 0.941 | 0/84 | 7 | 0 of 48 | - | 0 of 59 |
| SB 8 + 0 | 40.2 [35.3, 47.2] | 20.2 | 1.6 | 0.948 | 2/84 | 21 | 0 of 48 | - | 0 of 57 |

| Pair | Points [95%] | Cases better / worse / equal |
|---|---|---|
| PROP 5 + 1 less no orders 5 + 1 | +1.08 [0.24, 2.54] | 9 / 0 / 39 |
| PROP 5 + 1 less PROP 6 + 0 | +0.67 [0.29, 1.08] | 10 / 0 / 38 |
| PROP 5 + 1 less PROP 8 + 0 | +0.19 [-0.19, 0.65] | 4 / 4 / 40 |
| PROP 6 + 0 less SB 6 + 0 | +66.5 [63.6, 68.6] | 48 / 0 / 0 |

- By layout (PROP 6 + 0, no orders, PROP 5 + 1): A2s 98.5, 98.8, 99.3; A1b 99.7, 96.8, 99.7; A2s3 99.7, 99.7, 100.0; A2p2 98.1, 98.4, 99.5.
- **One case carries more than half of the gain**: A1b, draw 0, seed 86 gives 18 of the 32 meters. Without it the gain is +0.52 [0.15, 0.95], still above 0 (a check added after the result). Seeds 82-86 alone: +1.11 [0.14, 2.89].
- That case shows what the orders do. On the day without orders a wrong tree (34 of 52 meters) scores 2.1 H units better than the true one; the search had the true tree in hand and rightly gave the other. On PROP's day the
  true tree scores 1.8 units better than the tree from the other start (49 of 52) and is returned.
- 42 true lines were missing at the start: 13 were a question of their own, all 13 had an order while open, 10 of them were found. Of the other 29, 24 were found.
- Three wrong certificates, none on PROP's day: the same 30-meter line of A2p2, draw 0, seed 85 at 6 + 0 and on the day without orders (both 8.15 H units, m is 4.6), and a 23-meter line of A2p2, draw 1, seed 86 at 6 + 0 (6.68).
  PROP's orders corrected the first; in the second case the start at 5 + 0 was already exact.
  *Corrected 2026-12-28*: five, not three. The 5 + 0 start of A2p2, draw 1, seed 85 has two more, lines of 26 and 33 meters (margins 7.50 and 5.14). The start rows test only false lines of more than half the meters (37 here), so they said none. The full check is in the logs of the two probing days
  that begin from this start. The 48 starts have 36 correct and 2 wrong certificates; still none on PROP's day. The paper's table of the other layouts is corrected from 36/0 to 36/2 (v35).
- Cost of a day: 480 CNY for 136 kWh, 182 orders to 19 homes. The 26 cases that were exact from the start still cost 365 CNY on average. One of them had no open question and cost nothing (A2p2, draw 1, seed 86).
- Prediction: 99% or more is right (99.6). The gain was predicted below 0.5 points and perhaps not shown; it is larger and shown, because the day without orders was worse than predicted (98.5, not above 99).

**Seed 81 (8 cases, interim, 2026-12-24 00:25 UTC).** 48 jobs, no failure, digests equal, group check passed.

| Method and days | MAST % [95%] | Exact trees | Cabinet lines | False lines | Certified: true / false |
|---|---|---|---|---|---|
| PROP 5 + 0 (the start) | 97.5 [93.9, 100] | 3 of 8 | 10/14 | 4 | 5 / 0 |
| PROP 6 + 0 | 98.5 [96.6, 100] | 4 of 8 | 12/14 | 4 | 6 / 0 |
| No orders 5 + 1 | 98.5 [96.6, 100] | 4 of 8 | 12/14 | 4 | 6 / 0 |
| PROP 5 + 1 | 99.4 [98.6, 100] | 6 of 8 | 14/14 | 0 | 7 / 0 |
| PROP 8 + 0 (stored) | 99.0 [96.6, 100] | 7 of 8 | 12/14 | 2 | 9 / 1 |
| SB 6 + 0 | 33.6 [31.8, 34.9] | 0 of 8 | 0/14 | 1 | 0 / 0 |

- **Reading so far: a gain from the orders is not shown** (+0.95 points [0.00, 2.03]; 4 cases better, none worse, 4 equal). The interval touches 0 and the eight cases are only a small test.
- The four gains are the four cases in which the day without orders left an error. In the other four that day was already exact.
- The day without orders gave the same scores as six passive days in all eight cases.
- Against PROP at 8 + 0: +0.4 points [-0.4, 2.0], 1 better, 2 worse, 5 equal.
- Topology MIQPs of PROP's days: 454 of 454 proved. At 5 + 0 two of 467 and at 6 + 0 one of 294 stopped at the limit, all on one case (A2p2, draw 0).
- Cost of PROP's day: 642 CNY for 176 kWh, 23 hours with orders, 21 homes.
- Prediction so far: PROP at 99% or more, right; a gain below 0.5 points, wrong on these eight cases.
- Computing: 39.5 job-h against 25.5 planned. The seeds 82-86 may therefore take about 200 job-h instead of 128 (about 4 USD more).

## P2.2 Value of evidence x 1/4 and x 4

**All 48 M cases (2026-12-23 23:10 UTC).** Two groups, 96 days, no failure, digests equal, both group checks passed.

| Value of evidence | MAST % [95%] | Exact trees | Cabinet lines | False lines | Certified: true / false | Settled, CNY a day | kWh | Order hours | Homes and batteries used | Cap used | Meters gained over no orders per 1000 CNY |
|---|---|---|---|---|---|---|---|---|---|---|---|
| no orders (stored) | 96.7 [95.4, 97.8] | 16 | 40/60 | 27 | 11 / 0 | 0 | 0 | 0 | 0 | - | - |
| x 1/4 | 99.6 [99.2, 99.9] | 40 | 53/60 | 7 | 25 / 1 | 442 | 205 | 20.1 | 18.8 | 92% | 4.1 |
| x 1 (stored) | 99.6 [99.3, 99.9] | 40 | 52/60 | 8 | 28 / 0 | 540 | 233 | 22.3 | 20.5 | 94% | 3.4 |
| x 4 | 99.6 [99.2, 99.8] | 40 | 53/60 | 7 | 32 / 1 | 565 | 237 | 22.6 | 20.7 | 95% | 3.2 |

- **Reading: accuracy is insensitive.** Against the reference -0.03 points [-0.20, 0.10] at both values; 1 case better, 1 worse, 46 equal each time.
- Spending rises with the value, but little: x 1/4 costs 18% less, x 4 costs 5% more, because the power cap is almost used up already. A quarter of the value buys the same trees for less money.
- More money may buy certificates (25, 28, 32 true lines), not better trees.
- **Two false certificates, both the same line of the same feeder** (M2p, draw 0, seed 85: 30 of the 31 meters of a cabinet; meter 61 left out). The margins are 4.63 and 5.39 against m = 4.61. The stored runs
  had falsely certified this very line three times: PROP with homes (4.93), RAND-H (4.71), RAND-F (4.77). So it is one error of the data that repeats, 1 of 26 and 1 of 33 certificates here.
- Every topology MIQP was proved (4402 of 4402).
- Predictions: spending rises (right), accuracy at x 4 within 0.3 points (right), a visible loss at x 1/4 (**wrong**, there is none).
- In the paper: Table X and Fig. 9 (`fig11_value.pdf`: accuracy against spending, hours with orders), section E5.

**Seed 81 (8 M cases, interim, 2026-12-23 19:10 UTC).** 16 days, 22 job-h, no failure, digests equal, group check passed.

| Value of evidence | MAST % | Exact trees | Cabinet lines | False lines | Certified: true / false | Settled, CNY a day | kWh | Meters gained over no orders per 1000 CNY |
|---|---|---|---|---|---|---|---|---|
| no orders (stored) | 97.0 | 3 of 8 | 6/10 | 4 | 1 / 0 | 0 | 0 | |
| x 1/4 | 100.0 | 8 of 8 | 10/10 | 0 | 5 / 0 | 502 | 232 | 3.7 |
| x 1 (stored) | 99.8 | 7 of 8 | 9/10 | 1 | 4 / 0 | 600 | 250 | 2.9 |
| x 4 | 100.0 | 8 of 8 | 10/10 | 0 | 4 / 0 | 584 | 236 | 3.2 |

- By the rule, accuracy is insensitive: both means are within 0.5 points of the reference. The whole difference is one meter in one case.
- Against the predictions so far: accuracy at x 4 as predicted; no visible loss at x 1/4; spending falls by 16% at x 1/4 but does not rise at x 4, because the hourly
  power cap is used to 94-99% at every value. With eight cases none of this is settled; seeds 82-86 follow.

## P3.1 More days under more noise

**All 32 cases (four of each layout, seeds 81-86; 2026-12-24 06:55 UTC).** Groups NOI81b and NOI8286, 216 runs, no failure, digests equal, group checks passed.

**Reading by the rule: 18 days repair the loss, and the T / sigma^2 scaling is supported.**

| Voltage noise, days | PROP: MAST % [95%] | Right path % | Behind cabinets % | F1 | Exact | Cabinet lines | False lines | Certified: true / false | MIQPs stopped | Minutes | SB: MAST % |
|---|---|---|---|---|---|---|---|---|---|---|---|
| normal, 8 | 99.2 [98.7, 99.7] | 89.1 | 80.3 | 0.986 | 23 of 32 | 33/40 | 9 | 19 / 0 | 0 of 937 | 14 | 57.6 |
| x 1.5, 8 | 93.1 [89.6, 95.7] | 62.9 | 38.4 | 0.932 | 3 of 32 | 19/40 | 26 | 4 / 0 | 8 of 1422 | 42 | 49.6 |
| x 1.5, 12 | 98.3 [97.3, 99.1] | 85.0 | 74.1 | 0.978 | 17 of 32 | 32/40 | 11 | 8 / 0 | 4 of 1052 | 21 | 55.4 |
| x 1.5, 18 | 99.1 [98.3, 99.8] | 86.3 | 75.6 | 0.987 | 24 of 32 | 31/40 | 9 | 17 / 0 | 0 of 889 | 13 | 60.3 |

| Pair (PROP) | Points [95%] | Cases better / worse / equal |
|---|---|---|
| x 1.5 less normal, 8 days | -6.1 [-9.1, -3.8] | 0 / 26 / 6 |
| 12 less 8 days at x 1.5 | +5.2 [2.8, 8.3] | 23 / 0 / 9 |
| 18 less 12 days at x 1.5 | +0.8 [-0.3, 2.0] | 12 / 3 / 17 |
| **18 days at x 1.5 less 8 days normal** | **-0.2 [-0.8, 0.4]** | 3 / 5 / 24 |

- **The scaling.** The true lines' evidence after 18 days at x 1.5 is 0.99 times that after 8 days at normal noise (median over 471 lines of the 22 cases run here; registered range 0.8 to 1.25). The rule assumes noise that
  is independent between readings and dominates the error; the simulation is built that way. A real meter with a drift or a daily pattern in its error would gain less from more days.
- Most of the loss is back after 12 days. SB gains from more days too, but stays near 60%.
- **The search.** Of the runs made here, the true tree scores better than PROP's in one of 8 wrong trees after 18 days (M2p, draw 1, seed 81: 18.8 units, both cabinet lines lost), in five of 15 after 12 days (by up to 44) and in six of 19
  after 8 days in 22 of the cases. With less noise per line the search also has less to do.
- Only x 1.5 was tested. That x 2 needs 32 days is an extrapolation.
- Prediction: right (repaired; the ratio a little below 1).

**Seed 81 (16 cases, interim, 2026-12-24 02:30 UTC).** 120 runs (group NOI81b), no failure, digests equal, group check passed.

| Voltage noise, days | PROP: MAST % [95%] | Exact trees | Cabinet lines | False lines | Certified: true / false | Minutes a run | SB: MAST % |
|---|---|---|---|---|---|---|---|
| normal, 8 | 99.0 [98.1, 99.8] | 10 of 16 | 16/20 | 6 | 9 / 0 | 16 | 58.1 |
| x 1.5, 8 | 91.3 [85.1, 95.9] | 1 of 16 | 12/20 | 10 | 1 / 0 | 56 | 49.0 |
| x 1.5, 12 | 98.4 [97.6, 99.5] | 8 of 16 | 18/20 | 3 | 3 / 0 | 28 | 51.4 |
| x 1.5, 18 | 98.8 [97.9, 99.7] | 10 of 16 | 15/20 | 5 | 7 / 0 | 13 | 59.2 |

- **Reading so far: 18 days repair the loss, and the T / sigma^2 rule is supported.** 18 days at x 1.5 against 8 days at normal noise: -0.2 points [-0.6, 0.0], 1 better, 3 worse, 12 equal. The median ratio of
  the true lines' evidence between the two is 0.965 over 305 lines (registered range: 0.8 to 1.25). Sixteen cases are only the small test.
- The noise costs 7.7 points at 8 days [3.9, 13.0] (13 cases worse, none better). Four more days already bring back 7.1 of them [3.1, 12.7]; the last six days add 0.4 [0.1, 0.8].
- More days also make the search easier: 7 of 856 topology MIQPs stopped at the limit with 8 noisy days, 4 of 574 with 12 and 0 of 468 with 18.
- PROP is 40 to 47 points above SB in all four conditions. SB gains little from the longer record.
- **One search miss.** On M2p, draw 1, 18 days at x 1.5, the true tree scores better than PROP's by 18.8 H units, and PROP loses both cabinet lines there (68 of 74 meters). With 12 days it had both. So the cabinet
  lines do not grow steadily with the days (12, 18, 15 of 20), although the accuracy does. At 8 noisy days the truth also scores better in four cases (by 1.1 to 16.0).
- Prediction: right (repaired; the ratio a little below 1).

## P4.2 One unmetered load

**Complete (24 cases, 2026-12-24 11:34 UTC).** 48 runs, no failure, digests equal, group check passed. Layouts A1 and A2p, seed 81, two draws, 8 + 0. The load is homes, street lights or a charger.

| Place, share of the metered energy | PROP: MAST % | Exact trees | Cabinet lines | Certified: true / false | Load found | At the true place | SB: MAST % |
|---|---|---|---|---|---|---|---|
| Cabinet, 5% | 99.6 | 3 of 4 | 6/6 | 2 / 0 | 4 of 4 | 4 of 4 | 51.6 |
| Cabinet, 10% | 99.6 | 3 of 4 | 6/6 | 3 / 0 | 4 of 4 | 3 of 4 | 52.0 |
| Line end, 5% | 100.0 | 4 of 4 | 6/6 | 2 / 0 | 4 of 4 | 4 of 4 | 60.7 |
| Line end, 10% | 100.0 | 4 of 4 | 6/6 | 3 / 0 | 4 of 4 | 4 of 4 | 52.0 |
| Board, 5% | 99.6 | 3 of 4 | 6/6 | 1 / 0 | 4 of 4 | 4 of 4 | 48.8 |
| Board, 10% | 99.6 | 3 of 4 | 6/6 | 1 / 0 | 4 of 4 | 4 of 4 | 48.8 |
| No unmetered load (stored) | 99.6 | 3 of 4 | 6/6 | 1 / 0 | - | - | 57.1 |

- **PROP loses nothing.** Against the same case without the load: +0.13 points [0.00, 0.32], 2 better, 0 worse, 22 equal. In 22 runs the tree is the same as without the load; in the other two (A1, draw 0, line end) it is the true tree.
- *Detection.* The PCC balance finds the load in all 24 runs: measured share 4.7 to 5.0% and 9.1 to 10.2% (threshold 1%). In the 96 main cases without a load it finds none.
- *Place.* Right in 23 of 24. The other one (A2p, draw 1, 10% at a cabinet) lies one line too deep; its gap is 1.8, below the m + ln 50 = 8.5 a decided place needs. The place is decided in 14 runs, all right.
- *SB* finds no cabinet line with or without the load; the change of its accuracy, -4.8 points [-15.4, 2.6], is not established.
- **The prediction (found in all 24, at most 2 points lost) was right.** All 877 MIQPs of PROP are proved. No wrong certificate.
- *Limits.* Four base cases, two layouts, one seed, homes only, one load per feeder, no probing day. How PROP does if the load is ignored was not run.
- Computing: 13.9 job-h (15 planned).

## P4.1 Vote pool and swaps removed

**All 96 cases, final (2026-12-24 11:20 UTC).** 384 runs, no failure, digests equal, both group checks passed. PROP is the stored run.

| | Days | MAST % [95%] | Right path % | Exact trees | Cabinet lines | False lines | Certified: true / false | Minutes a run | First tree problem: lines, seconds, stopped |
|---|---|---|---|---|---|---|---|---|---|
| PROP (stored) | 8 + 0 | 99.1 [98.5, 99.5] | 93.4 | 70 of 96 | 109/120 | 15 | 60 / 1 | 14.4 | 56, 7 s, 0 of 96 |
| without the vote pool | 8 + 0 | 98.8 [98.1, 99.4] | 92.3 | 69 of 96 | 107/120 | 18 | 61 / 1 | 65.5 | 239, 3519 s, 65 of 96 |
| without swaps | 8 + 0 | 98.9 [98.3, 99.4] | 91.0 | 68 of 96 | 104/120 | 21 | 60 / 1 | 11.8 | 56, 7 s, 0 of 96 |
| PROP (stored) | 6 + 0 | 98.0 [97.3, 98.7] | 82.2 | 51 of 96 | 89/120 | 39 | 35 / 0 | 23.5 | 55, 7 s, 0 of 96 |
| without the vote pool | 6 + 0 | 97.9 [97.1, 98.7] | 84.0 | 53 of 96 | 92/120 | 36 | 35 / 0 | 74.5 | 255, 3525 s, 83 of 96 |
| without swaps | 6 + 0 | 97.9 [97.2, 98.6] | 82.5 | 51 of 96 | 89/120 | 40 | 35 / 0 | 19.7 | 55, 7 s, 0 of 96 |

| Less PROP | 8 + 0: points [95%], better / worse / equal | 6 + 0 |
|---|---|---|
| without the vote pool | -0.30 [-0.68, 0.00], 1 / 4 / 91 | -0.07 [-0.52, 0.34], 8 / 6 / 82 |
| without swaps | -0.20 [-0.52, 0.00], 0 / 4 / 92, p = 0.12 | -0.08 [-0.35, 0.10], 1 / 1 / 94 |

- **Reading by the registered rule: no loss of accuracy is shown without either part, at either length.** (A part is needed if the interval lies below 0; both intervals at 8 + 0 end at 0.)
- *Vote pool: for speed and proof, as predicted.* It makes the first problem four times smaller. With it all 192 first problems are proved; without it 148 of 192 stop at the hour (median gap 62 to 64).
- *Swaps: not shown to be needed; the prediction (a small loss at 6 + 0) was wrong.* There is no loss at 6 + 0. At 8 + 0 four cases are worse and none is better, all on the largest layouts (A2p, M2p; three of them seed 81), and
  five cabinet lines are lost. In all four the tree without swaps also scores worse (H higher by 1.4 to 12.9), so the search ends in a poorer tree. One of the four has a stopped node MIQP, in both runs.
- *What the runs without the pool say about the search.* At 6 + 0 they end at a lower H than PROP in 11 cases and at a higher one in 3 (8 + 0: 2 and 3). So PROP does not always reach the best-scoring tree with six days. The better
  score does not mean a better tree on average (8 cases better, 6 worse).
- The one wrong certificate at 8 + 0 is the known one (M2p, draw 1, seed 86); it appears in all three.
- PROP is not changed. Computing: 301 job-h (183 planned; the increase was flagged on 2026-12-23).

**Seed 81 (16 cases, interim, 2026-12-24 01:11 UTC).** 64 runs, no failure, digests equal, group check passed.

| | Days | MAST % [95%] | Exact trees | Cabinet lines | False lines | Certified: true / false | Minutes a run | First tree problem: lines, seconds, stopped |
|---|---|---|---|---|---|---|---|---|
| PROP (stored) | 8 + 0 | 99.2 [98.9, 99.7] | 11 of 16 | 20/20 | 1 | 8 / 0 | 18 | 57, 8 s, 0 of 16 |
| without the vote pool | 8 + 0 | 99.2 [98.9, 99.7] | 11 of 16 | 20/20 | 1 | 8 / 0 | 69 | 239, 3524 s, 12 of 16 |
| without swaps | 8 + 0 | 98.4 [96.9, 99.7] | 9 of 16 | 16/20 | 6 | 8 / 0 | 13 | 57, 8 s, 0 of 16 |
| PROP (stored) | 6 + 0 | 98.1 [96.8, 99.4] | 9 of 16 | 15/20 | 5 | 3 / 0 | 31 | 53, 5 s, 0 of 16 |
| without the vote pool | 6 + 0 | 98.5 [97.8, 99.5] | 10 of 16 | 17/20 | 3 | 3 / 0 | 78 | 249, 3537 s, 15 of 16 |
| without swaps | 6 + 0 | 98.1 [96.8, 99.4] | 9 of 16 | 15/20 | 5 | 3 / 0 | 23 | 53, 5 s, 0 of 16 |

(Lines and seconds are medians. The first problem has one hour; stopped = not proved in that hour.)

- **Reading so far, both parts: no loss of accuracy shown without it.** Sixteen cases are only the small test.
- *Vote pool.* With 8 days nothing changes in any case. With 6 days two cases are better and one is worse without it (+0.4 points [-0.4, 1.2]). The pool makes the first problem about four times smaller,
  and that problem is then proved in seconds instead of not at all. So far it is there for speed and proof, as predicted.
- *Swaps.* With 8 days three cases are worse and none is better (-0.8 points [-2.2, 0.0]); all three are the largest layouts (A2p, M2p), and four cabinet lines are lost. With 6 days nothing changes in any case.
  The prediction was a small loss at 6 + 0; so far the loss is at 8 + 0 instead.
- *Search.* In two of the three swap cases PROP's tree is the true tree, and the tree without swaps scores worse (H higher by 3.4 and 13.0): without swaps the search ends in a poorer tree. In the third
  (M2p, draw 1) the tree without swaps scores better than the true tree (by 4.0), so there the data do not favour the truth; PROP is not exact on it either.
- Of PROP's cases at 6 + 0, the run without the pool found the exact tree of M1, draw 1, which PROP misses.
- Computing: 52.8 job-h against 31 planned, within the increase flagged before the launch. All 96 cases come to about 317 job-h (183 planned, 90 to 140 more flagged on 2026-12-23), so seeds 82-86 go on.

## P4.3 A greedy union search in place of the node MIQP

**All 96 cases, final (2026-12-25 04:36 UTC).** 288 runs, no failure, digests equal, both group checks passed. PROP is the stored run. In all 192 pairs at 8 and 6 days the builders' trees, the penalty and the first tree are equal; at 5 days the
penalty is (the rest is not stored there). Reader: `greedy_read.py`; the main numbers were computed a second time by a separate script and agree.

| | Days | MAST % [95%] | Right path % | Behind cabinets % | F1 | Exact trees | Cabinet lines | False lines | Certified: true / false | Minutes a run | MIQPs stopped |
|---|---|---|---|---|---|---|---|---|---|---|---|
| PROP (stored) | 8 + 0 | 99.1 [98.5, 99.5] | 93.4 | 88.6 | 0.990 | 70 of 96 | 109/120 | 15 | 60 / 1 | 14.4 | 2 of 2874 |
| PROP-greedy | 8 + 0 | 98.6 [97.7, 99.3] | 90.0 | 82.4 | 0.987 | 68 of 96 | 101/120 | 22 | 60 / 1 | 8.3 | 0 of 271 |
| PROP (stored) | 6 + 0 | 98.0 [97.3, 98.7] | 82.2 | 69.7 | 0.973 | 51 of 96 | 89/120 | 39 | 35 / 0 | 23.5 | 8 of 3663 |
| PROP-greedy | 6 + 0 | 96.5 [94.0, 98.3] | 82.9 | 71.4 | 0.975 | 50 of 96 | 91/120 | 34 | 36 / 0 | 9.2 | 0 of 291 |
| PROP (stored) | 5 + 0 | 95.7 [94.1, 97.0] | 73.9 | 57.2 | 0.949 | 32 of 96 | 75/120 | 70 | 19 / 0 | 46.1 | 56 of 4524 |
| PROP-greedy | 5 + 0 | 94.4 [92.0, 96.5] | 75.9 | 60.5 | 0.954 | 32 of 96 | 79/120 | 59 | 20 / 0 | 10.0 | 0 of 297 |

| PROP less PROP-greedy | Points [95%] | Better / worse / equal | Sign test | Same tree |
|---|---|---|---|---|
| **8, 6 and 5 days together (the main comparison)** | **+1.09 [0.16, 2.52]** | 19 / 11 / 258; groups 9 / 6 / 9 | p = 0.20 | 257 of 288 |
| 8 + 0 | +0.52 [0.00, 1.25] | 4 / 0 / 92 | 0.12 | 92 of 96 |
| 6 + 0 | +1.47 [-0.10, 4.12] | 6 / 3 / 87 | 0.51 | 87 of 96 |
| 5 + 0 | +1.27 [-0.08, 3.15] | 9 / 8 / 79 | 1.00 | 78 of 96 |
| A (homes), all lengths | +1.07 [0.00, 2.87] | 7 / 2 / 135 | 0.18 | |
| M (microgrids), all lengths | +1.10 [0.10, 2.40] | 12 / 9 / 123 | 0.66 | |

- **Reading by the registered rule: the exact search improves the accuracy** (the interval is above 0 and more cases are better than worse). *The prediction, "no difference shown", was wrong;* the numbers of equal trees were predicted well (90, 82, 75).
- *How strong this is.* Weak. The sign tests do not tell it from chance, no single length excludes 0, and eight runs in which the greedy search loses 9 to 33 meters make 187 of the 220 meters gained (25 are lost). Three of the eight share one set of
  customers (seed 86, 52 meters). Without the three largest it is +0.54 [0.11, 1.04]. Cabinet lines are equal in number over all lengths (273 and 271), false lines slightly fewer with the greedy search (124 and 115).
- *Against what a search at wide nodes gives at all* (41 and 43 points, P0's ablation) it is small: the greedy search brings almost all of it, in 58, 39 and 22% of PROP's time at 8, 6 and 5 days (44 job-hours against 134).
- *Why the greedy search fails when it does.* A1, draw 0, seed 86, 6 days: only the cabinet line of 37 of the 52 meters is missing, worth 27.8 in H. No pair of branches lowers H, so the greedy search finds nothing; the MIQP finds the line in its first
  solve and the tree is exact. (Description, not registered:) from the same first tree, the first greedy search misses the best line at a wide node in 25 of 76 cases at 8 days and 43 of 77 at 6. The later additions, the Re-selection,
  the swaps and the polish repair most of these misses.
- *Neither search always reaches the better score.* Of the 31 pairs of trees that differ, PROP's has the lower H in 18 and the greedy one in 13 (9 of these at 5 days): the best line of each step does not always lead to the best tree. Where the two keep different numbers of
  meters, the tree with the lower H keeps more in 29 of 30. Taking the better-scoring of both trees would add only 24 meters to PROP's 17495 (+0.13 points), so nothing suggests changing PROP.
- *Certificates*: the same in number; the one wrong certificate at 8 + 0 is the known one (M2p, draw 1, seed 86) in both. The certificate uses the node MIQP in both, as registered.
- *Solver*: PROP has stopped MIQPs in 12 of the 31 differing cases (1 to 9 each), so a part of the difference depends on the machine.
- *Limits*: recorded data only (the questions of a probing day also use the node MIQP; no greedy version was tested there), synthetic feeders of 52 to 74 customers, development seeds.
- PROP is not changed. What follows for the paper is the wording fixed before the runs: contribution 1 names the gain. Computing: 65 job-h (82 expected, 135 at most), 1.4 h of the queue.
