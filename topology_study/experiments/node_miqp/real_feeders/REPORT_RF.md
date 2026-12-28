# Where do the errors on the real feeders come from? (RF0 to RF5, 2026-12-25)

Development evidence on seven real feeders. This report replaces the first one of the same day, which had only the 42 stored runs. Rules and predictions: `PLAN_RF.md`, written before the numbers. PROP was not changed. Every measure for every feeder and length: `RESULTS_RF2.md`.

## The answer

![Accuracy and causes](figures/rf_summary.png)

PROP puts 70 / 74 / 81 / **83%** of the customers in the right place with 8 / 12 / 16 / 20 passive days (MAST accuracy, mean over seven feeders). What is missing, in points of accuracy:

| part | all lengths (77.0%) | 20 days (83.2%) | how it was measured |
|---|---:|---:|---|
| a better algorithm might find it | about **5** | about **3** | the better of two trees, with and without the width price, chosen *with the truth* (81.8 and 86.2%) |
| only the true structure would give it | **5** | **3** | true lines given, customers placed as well as the readings allow (86.6 and 89.2%) |
| even the true structure does not help | **13** | **11** | what is left to 100% |

- So at 20 days about 3 of the 17 missing points could come from the algorithm, and about 14 need better observations. The oracles use the truth: they are no method and no proven bound.
- **A better search would bring little, as far as it was tested.** In all 41 wrong runs PROP's tree has a lower H than the true tree, so even a complete search would not end at the true tree. Among the corrections tested in section 5, a more correct tree with a lower H exists in 4 of 56 runs; it is worth 0.7 points, and 0.1 at 20 days. In all four it is the
  width price that refuses it, not a missing candidate (section 5).
- **The errors sit at the short lines.** Of the true lines with at least 2.5 mOhm, 91% are found exactly and 99% are there. Below 2.5 mOhm it is 30% and 60%. Most of these are short end lines from the main cable to one bus with customers.
- **More days help**: 20 less 8 days gives +12.9 points [5.6, 20.1], six feeders up, none down.

## 1. The feeders (RF0)

A second derivation from the raw tables gives the same shared lines and impedances as the case code, at both thresholds.

| feeder | customers | buses with customers | shared lines, all / >= 1.0 / >= 0.5 mOhm | r of the kept lines, mOhm | customers without load for 20 days |
|---|---:|---:|---|---|---:|
| F83 | 51 | 3 | 2 / 2 / 2 | 3.0-7.8 | 1 |
| F101 | 50 | 4 | 5 / 5 / 5 | 1.7-10.3 | 2 |
| F100 | 49 | 4 | 5 / 5 / 5 | 1.5-6.9 | 1 |
| F397 | 68 | 4 | 6 / 3 / 3 | 1.9-6.8 | 1 |
| F34 | 78 | 5 | 7 / 7 / 7 | 2.1-16.4 | 4 |
| F95 | 74 | 5 | 7 / 7 / 7 | 1.0-8.0 | 8 |
| F36 | 52 | 4 | 6 / 5 / **6** | 0.7-52.2 | 0 |

**Original data**: network, cable types and lengths, which customer is at which bus, hourly active power for 20 days. **Assumed**: loads times 3 with a cap at the fuse; reactive power (power factor drawn per customer and hour,
0.90-0.99); service cables (15-25 mOhm loop); 4% variation inside the hour; PCC voltage; balanced three-phase loads. **Simulated errors**: voltage 0.05% fixed gain and 0.05% noise; power 0.3% and 0.5%.
The voltages come from the same linear model that the method fits. So error-free readings fit the truth exactly, and model mismatch cannot appear in these tests.

**Record**: 481 hourly values are 20 days and one hour. There is **one** 20-day window, and the shorter windows are its first days. No day is repeated. The public dataset has no more days. The same group published a second dataset with other
networks (DOI 10.17632/gspyzvvrhm.2, CC BY 4.0). Its page does not state the length of the load record.

**What a line shows.** D is how much RSS/2 rises on error-free readings when the line is left out. The line pays when D is above its price beta (6.9 to 7.5 at 8 days, 7.9 to 8.4 at 20). Lines that are hard to see, from the first hour of the record:

| feeder | customers | r, mOhm | D at 8 / 12 / 16 / 20 days | first length at which it pays | found in the 8 runs: exactly / there |
|---|---:|---:|---|---|---|
| F36 | 16 | 1.10 | 0.7 / 1.2 / 1.7 / 2.2 | none (about 90 days*) | 0 / 0 |
| F36 | 12 | 1.08 | 1.5 / 2.6 / 3.1 / 3.8 | none (about 50 days*) | 0 / 0 |
| F95 | 18 | 1.04 | 2.3 / 3.3 / 4.0 / 4.9 | none (about 40 days*) | 0 / 0 |
| F100 | 33 | 1.48 | 3.7 / 5.3 / 7.0 / 8.5 | 20 | 2 / 2 |
| F34 | 17 | 2.13 | 3.7 / 5.6 / 7.1 / 10.8 | 20 | 0 / 1 |
| F95 | 13 | 1.13 | 4.5 / 7.4 / 9.9 / 12.8 | 16 | 0 / 5 |
| F36 | 13 | 0.69 | 5.2 / 7.4 / 14.8 / 16.5 | 16 | 0 / 5 |
| F95 | 23 | 1.04 | 6.1 / 8.8 / 13.7 / 15.6 | 12 | 0 / 4 |
| F34 | 17 | 2.09 | 7.2 / 10.0 / 13.0 / 15.9 | 12 | 0 / 6 |
| F101 | 49 | 1.69 | 8.2 / 10.3 / 11.9 / 14.6 | 8 | 8 / 8 |

\* straight-line extrapolation beyond the record, a guide only. The values are means of two draws.

Resistance alone does not decide. F36's 0.69 mOhm line (13 customers, one with 95% of the group's variance) shows more than its 1.10 mOhm line (16 customers with small loads). F100's line of 33 customers sits behind a line of 34: one customer
separates them, and the two lines share 92% of their effect.

## 2. The 0.5 mOhm rule (RF1)

- Only **F36** changes among the seven: one new true line, 0.689 mOhm, 13 customers. FIEEE (apart) gains two lines. F397's three lines of 0.21-0.23 mOhm stay out under both rules.
- The rule acts on the simulated network and the truth together. All 48 old cases are rebuilt with their stored data. The 36 of the other feeders have equal readings under both rules.
- At 20 days, the first 8, 12 and 16 days are bit for bit the shorter cases. The 481st value is not used.

| F36, MAST % at 8 / 12 / 16 / 20 days | PROP | SB |
|---|---|---|
| 1.0 mOhm (5 true lines) | 54.8 / 56.7 / 57.7 / 56.7 | 53.8 / 54.8 / **71.2** / 57.7 |
| 0.5 mOhm (6 true lines) | 37.5 / 33.7 / 49.0 / 48.1 | 27.9 / 36.5 / 32.7 / 42.3 |

The new rule makes the task on F36 harder, by 9 to 23 points for PROP. That is 1.2 to 3.3 points of the seven-feeder mean. With the old rule PROP is not better than SB on F36.

## 3. Accuracy at 8, 12, 16 and 20 days (RF2)

126 new runs and 18 stored ones with equal data. None failed. Mean of two draws, all from the first hour of the record.

| MAST accuracy, % | 8 days | 12 days | 16 days | 20 days |
|---|---:|---:|---:|---:|
| F83 | 100.0 | 100.0 | 100.0 | 100.0 |
| F101 | 99.0 | 100.0 | 100.0 | 100.0 |
| F100 | 87.8 | 87.8 | 96.9 | 95.9 |
| F397 | 69.1 | 90.4 | 87.5 | 94.9 |
| F34 | 57.1 | 63.5 | 73.1 | 82.1 |
| F95 | 41.9 | 39.9 | 59.5 | 61.5 |
| F36 | 37.5 | 33.7 | 49.0 | 48.1 |
| **PROP, mean** | **70.3** | **73.6** | **80.9** | **83.2** |
| SB, mean | 41.6 | 43.8 | 42.2 | 57.0 |
| RNJ, mean | 27.2 | 26.6 | 29.0 | 31.8 |
| RG, mean | 18.3 | 18.6 | 18.4 | 17.5 |
| best of nine builders, chosen with the truth | 15.3 | 15.0 | 16.3 | 16.5 |
| PROP less SB [95% interval over feeders] | +28.8 [16.9, 41.6] | +29.7 [14.6, 45.1] | +38.7 [28.4, 49.0] | +26.2 [17.9, 33.0] |

| PROP, mean over feeders | 8 days | 12 days | 16 days | 20 days |
|---|---:|---:|---:|---:|
| right path, % | 41.5 | 47.8 | 53.4 | 52.6 |
| customers behind junction lines, right path, % | 42.1 | 49.5 | 54.3 | 53.2 |
| line precision / recall / F1, % | 70 / 59 / 64 | 82 / 68 / 73 | 79 / 73 / 75 | 73 / 68 / 70 |
| junction lines: exact / there, % | 75 / 89 | 82 / 93 | 89 / 96 | 86 / 96 |
| end lines: exact / there, % | 44 / 68 | 58 / 75 | 65 / 84 | 55 / 88 |
| false lines a tree | 1.1 | 0.7 | 1.0 | 1.3 |
| exact trees (of 14) | 3 | 4 | 4 | 4 |
| error of r, exact lines, median: >= 2.5 / < 2.5 mOhm | 7 / 27% | 6 / 26% | 4 / 13% | 4 / 18% |
| certified junction lines of the found tree / wrong certificates | 9 / 0 | 8 / 0 | 14 / 0 | 16 / 0 |
| hours a run | 2.7 | 2.7 | 2.6 | 2.5 |
| node problems stopped by the time limit | 164 of 533 | 145 of 508 | 127 of 524 | 103 of 511 |

- *Corrected 2026-12-28:* medians of an even number of values are now the mean of the two in the middle, here 19 -> 18% for short lines at 20 days (`RESULTS_RF2.md`: 18 values of the same column).
- *Corrected 2026-12-28:* certificates are counted for junction lines of the found tree only (`../certificates/certificates.py`): 10, 9, 16, 18 -> 9, 8, 14, 16.
- **The main structure is found early.** At 20 days 96% of the junction lines are there. What improves with days are the short end lines (68 to 88% there). They are there before they are exact: a line with one or two wrong customers counts as a false and a
  missing line. So F1 and right path do not rise from 16 to 20 days while MAST does.
- By the plan's rule (at least 80%) PROP works from 16 days on in the mean. At 20 days five feeders are above 80%; F95 and F36 are not.
- 12 less 8 days (+3.3 [-1.4, 9.8]) and 20 less 16 days (+2.3 [-0.3, 5.2]) are not clear steps; 16 less 12 days is (+7.3 [1.5, 13.2]).
- **Solver**: in 39 of 56 runs some node problems of the last scan stopped at the time limit (115 of 416, largest gap left 291 H at 8 days and 45 at 20). So these trees are not proved to be local optima. Runs on F34, F95 and F397 reach the 3-hour point of the run
  budget, after which a node problem gets 60 seconds. Sections 4 and 5 say what this costs.
- One window of loads: the interval covers the choice of feeders, not other seasons or other customers. The two draws are repeated simulations on the same loads, with the same fixed meter errors and with their own random noise (draw 1: stream 9101).
  *Correction 2026-12-26*: for a day this report said that the draws also share the random noise. That was wrong; it was true only for the RF6 calculation (`REPORT_RF6.md`), where it is repaired.
- FIEEE (apart, 52 shared lines for 55 customers): PROP 40 / 44 / 49 / 53%. The best builder, chosen with the truth, is better there: 63 / 68 / 74 / 75%. At 20 days PROP finds 26 of the 52 lines, with at most one false line; the score prefers its smaller
  tree to the true one by 110 to 153 H.

## 4. The errors (RF3)

56 runs, 280 true lines: 177 exact, 51 there with some wrong customers (median 4), 52 not there. 15 trees are exact.

| cause (one per error) | errors | feeders | points, all lengths | at 8 / 12 / 16 / 20 days |
|---|---:|---|---:|---|
| search: a more correct tree scores better | 4 | F34, F397, F100 | 0.7 | 1.1 / 1.7 / 0.0 / 0.1 |
| limited excitation: error-free readings separate the trees by less than 3 | 12 | F34, F36, F95 | 3.9 | 6.1 / 4.8 / 3.0 / 1.5 |
| price: error-free readings show the line, but by less than its price | 29 | F100, F34, F36, F95 | 8.9 | 10.2 / 10.5 / 8.8 / 6.3 |
| random noise: error-free readings prefer the truth, price included | 58 | all but F83 | 9.5 | 12.3 / 9.5 / 7.3 / 8.8 |
| fixed meter errors, model mismatch | 0 | | 0 | 0 |

- **Kind of error at 20 days**: whole lines missing 9.4 points, wrong customers in a line that is there 5.4, several lines mixed 1.6, a line added 0.3.
- The border between "excitation" and "price" depends on the limit (3.0). With 1.0 they are 0.0 and 12.7 points, with 4.6 they are 9.2 and 4.7. Their sum with noise is 22.3 points in every case.
- "Price" errors are not cured by a lower price: see O2 below. With other noise the truth would beat the same error in only 4.8 of 20 draws.
- "Noise" errors: in 20 other noise draws the truth beats the *same* wrong tree in 18.8 on average. Another draw then gives another wrong tree, so this does not mean that the truth would be found. Because the windows are nested, a noise error of the first 8 days can
  stay in the longer windows.
- **Way through the search**: of the 103 true lines missed, 64 were never a candidate, 34 were only in a builder's tree, 4 were removed later, 1 was rejected. The oracles below say that the missing candidates would not have been chosen.

*Correction of the first report*: it let one found line stand for two true lines. Counted once, its 42 stored runs have 42 lines there with wrong customers and 34 not there (it said 51 and 25).
It also said that the width price starts above 9 branches; it starts at 3.

## 5. The oracles (RF4)

MAST accuracy in %, on the 56 runs' own readings, mean of the four lengths:

| feeder | PROP | O1: true lines put into the pool | the same without the width price | O3: true structure given | true lines that pay their price, error-free readings |
|---|---:|---:|---:|---:|---:|
| F83 | 100.0 | 100.0 | 89.5 | 100.0 | 100.0 |
| F101 | 99.8 | 99.8 | 96.0 | 99.8 | 100.0 |
| F100 | 92.1 | 92.1 | 89.0 | 94.4 | 98.5 |
| F397 | 85.5 | 85.5 | 72.1 | 92.8 | 100.0 |
| F34 | 68.9 | 68.9 | **78.7** | 84.5 | 79.5 |
| F95 | 50.7 | 50.7 | **67.1** | 71.5 | 61.8 |
| F36 | 42.1 | 42.1 | **48.8** | 63.2 | 46.2 |
| mean | 77.0 | 77.0 | 77.3 | 86.6 | 83.7 |

| by length | 8 days | 12 days | 16 days | 20 days |
|---|---:|---:|---:|---:|
| PROP | 70.3 | 73.6 | 80.9 | 83.2 |
| without the width price | 74.4 | 77.9 | 73.8 | 83.2 |
| better of the two, chosen with the truth | 76.1 | 81.7 | 83.0 | 86.2 |
| O3: true structure given | 83.8 | 86.3 | 87.1 | 89.2 |

- **O1**: with PROP's own prices, no tree of 56 changes when every true line is a candidate. Without the width price 36 trees change; one gains a true line. A larger pool does not help. The four "search" errors are of this kind: the better
  tree is among O1's candidates and its H is lower by 0.05, 0.2, 0.6 and 2.6, but its new line would have to pay a width price of 1.2, 5.2, 4.9 and 6.2.
- **The width price** is an extra price for every new line that the Re-selection takes: 0.5 ln(2^c - c - 2) at a node with c branches, from three branches on (1.2 at 4 branches, 4.9 at 14, 6.2 at 18).
  It is a trade-off, not a mistake. Without it accuracy rises in 20 runs and falls in 16; the mean moves by +0.3 [-7.0, 7.9]. It costs F95, F34 and F36, and it protects F83, F101, F100 and F397 from lines that only fit the noise. Choosing the right setting with the truth is worth +5.7 / +8.1 / +2.2 / +3.0 points at 8 / 12 / 16 / 20 days.
- **O2**, one line at a time with the others true: at 20 days, on F34, F95 and F36 each of the eight weak lines has a wrong version at its node that scores better, by 2 to 12 H, mostly with 3 to 11 customers left out. A lower price alone would let in these wrong versions.
- **O3**: with the true structure F95 still has only 73.0 and F36 65.4% at 20 days. The wrong customers sit at the short lines: for 52 of F95's customers and 40 of F36's, a wrong place changes RSS/2 by less than 3 on error-free readings.
- **O4**, error-free readings: the true tree then fits exactly. Lines still fail their price: at 20 days two in F36 and one in F95.

**Predictions of `PLAN_RF.md`.** Right: only F36 changes; 82 to 88% at 20 days (83.2); F36 below 65%; search at most 10% of the errors and under 3 points; O1 adds under 3 points. Wrong: the price is the second cause, before limited excitation; and O3 gives 84% at 8
days, not over 90%.

## 6. Case studies (RF5)

The proposed selection holds with the 20-day results: **F83** (solved from 8 days on), **F397** (a chain; the border between two groups becomes sharp), **F34** (three short end lines appear one after the other). Short notes on **F95** and **F36** follow.
Letters name the lines from the head of the feeder on.

### F83: solved

![](figures/rf5_F83_networks.png)
![](figures/rf5_F83_trees.png)
![](figures/rf5_F83_scores.png)

- Three groups of customers on one cable, two lines (3.03 and 7.84 mOhm). All eight runs give the exact tree, already with 8 days.
- Why it works: leaving out a line costs 149 to 165 in RSS/2 net of its price at 8 days. The nearest single wrong customer costs 11 on error-free readings at 8 days and 27 at 20.
- The first scans find both lines; in the two 8-day runs the exchanges or the polish correct the last customers.
- The tree is exact, the resistances are less so: line A is fitted as 2.5-3.3 for 3.03, line B as 7.9-9.8 for 7.84 mOhm.

### F397: the border inside a chain

![](figures/rf5_F397_networks.png)
![](figures/rf5_F397_trees.png)
![](figures/rf5_F397_scores.png)

- Four groups in a row (15, 18, 22 and 13 customers), lines A, B, C. A is exact in all runs. C is exact in four of eight. **B is never exact**: its 1.88 mOhm separate 18 customers from 22, and some of them change sides.
- At 8 days one run has no B and one has no C. From 12 days on every line is there. At 20 days one customer is wrong in draw 1; in draw 2 line C takes two extra customers and one false line of 10 customers appears inside it.

| H above the true tree (draw 1, draw 2, error-free) | 8 days | 12 days | 16 days | 20 days |
|---|---|---|---|---|
| without B | 15.7, 17.1, 22.1 | 30.3, 22.4, 37.1 | 48.2, 42.8, 52.6 | 63.8, 63.2, 66.4 |
| without C | 23.1, 23.5, 23.7 | 46.3, 43.2, 37.6 | 54.6, 53.4, 50.7 | 72.1, 66.1, 66.7 |
| B with 5 customers wrong | **-7.5**, 13.4, 11.9 | **-7.7**, 14.0, 17.9 | 4.4, 22.4, 24.7 | 8.5, 25.5, 30.4 |
| B with 1 customer wrong | **-1.9**, 1.0, 2.5 | **-3.1**, 1.8, 3.8 | **-2.0**, 6.2, 5.2 | **-2.5**, 8.4, 6.5 |

Negative values mean that the wrong tree scores better. With more days the larger mistakes lose; one customer that the readings hardly place stays on the wrong side in draw 1.

### F34: short end lines appear with time

![](figures/rf5_F34_networks.png)
![](figures/rf5_F34_trees.png)
![](figures/rf5_F34_scores.png)

- The main structure (A, B, C and G, 3.7 to 16.4 mOhm) is exact in **all eight runs**, from 8 days on. In seven runs the first scans find it, in one the exchanges complete it.
- The three end lines of 2.1 mOhm decide the accuracy. F and E appear between 8 and 16 days, D only in one 20-day run. In the other 20-day run D misses its price by 0.2.
- 57% at 8 days and 82% at 20 days are the same main structure with more of these end lines.

| H above the true tree (draw 1, draw 2, error-free) | 8 days | 12 days | 16 days | 20 days |
|---|---|---|---|---|
| without F (13 customers) | 1.0, 13.6, 8.7 | 6.3, 25.7, 14.7 | 16.4, 38.1, 21.4 | 26.9, 43.1, 28.3 |
| without E (17) | 10.1, 0.6, **-0.3** | 8.5, 3.2, 2.1 | 11.3, 6.4, 4.8 | 20.0, 10.9, 7.6 |
| without D (17) | **-4.1, -6.1, -3.9** | **-3.9, -7.2, -2.3** | **-5.2, -5.5, -1.1** | **-0.2**, 0.5, 2.5 |
| D with 4 customers wrong | 1.0, **-3.4**, 1.3 | 1.8, **-3.5**, 1.9 | 2.2, **-7.6**, 2.4 | 5.5, **-10.0**, 3.6 |

- The two real search misses are here: 8 days, draw 1 (line F, 0.6 H, 12 customers) and 12 days, draw 2 (line E, 2.6 H, 16 customers). Both lines lower H by themselves, and the width price refuses them. Without it, these
  two runs keep 56 and 63 customers instead of 44 and 46.

### F95 and F36: why they stay low

![](figures/rf5_F95_trees.png)
![](figures/rf5_F36_trees.png)

- **F95** (61.5% at 20 days): the main structure (A, B, C, E) is exact in all eight runs. The other three lines are end lines of 1.04 to 1.13 mOhm with 54 of the 74 customers. F (18 customers) explains 4.9 at 20 days and costs 8.4, so it is never there. D and G are there at 20
  days with 4 to 11 wrong customers. The true structure would give 73%.
- **F36** (48.1%): C (16 customers) and E (12) explain 2.2 and 3.8 at 20 days and cost 8.0. They are never found, at any length. This alone costs 22 of the 52 customers. The true structure would give 65%.
- Score curves: `figures/rf5_F95_scores.png`, `figures/rf5_F36_scores.png`.

## 7. What may be worth doing (nothing changed yet; for the user's review)

**In the algorithm, about 3 points at 20 days and 6 to 8 at 8 to 12 days, if it always chose right:**

1. **The width price** (*tested 2026-12-26, `REPORT_WP.md`: a price from what noise can gain gives +1.5 points on these runs, -0.7 at 20 days, and loses on F397 and on the synthetic cases; not worth it by the fixed rule*) is the only place where the method's design costs much; the search errors come from it too. A rule that uses only the readings, for example a price from the number of clearly different unions instead of all 2^c, needs its own registered test. It can be tested first without new searches, on the stored
   pools, and it must not lose F83, F101, F100 and F397.
2. **Not worth it**: a larger pool, more builder trees, a lower line price, and a last search with several corrections at once (proposed in the first report; the four search errors do not need it).

**In the observations, about 14 points at 20 days:**

3. **Targeted probing (RF6)** aims at exactly the weak end lines of F34 and F95. Earlier tests with PROP's own orders gave no gain from one day and an unclear +5.3 points from three days, all of it on these two feeders. **Calculated on 2026-12-25 (`REPORT_RF6.md`)**: the
   best placed orders of three days make F34's weak lines clearly visible, but not the weakest lines of F95 and F36. By the fixed rule a closed-loop test is worth it (corrected 2026-12-26). The width price then blocks part of the gain.
4. **Load scale (RF7)**: the loads are already times 3. D grows with the square of the load, so with the original loads about a ninth of D is left (a rough rule), and most weak lines of section 1 cannot be seen. The oracles can show this without new searches.
5. **Longer records (RF9)**: about 40 to 90 days would be needed for the three weakest lines, if they behave as in these 20 days. This dataset has no such record.
6. **AC mismatch (RF8)** has not been tested: here the simulator and the method use the same linear model.

Limits: seven feeders; one 20-day window; two draws on the same loads and fixed meter errors; 39 of 56 runs without a complete proof of the last scan; the oracles use the truth; O3's search is by single moves and exchanges, from up to six starts that do not always agree.

## Files

`RESULTS_RF2.md` (all feeders, lengths and methods), `figures/`, `rf2_read.py` (reading), `rf3_events.py`, `rf3_table.py` (causes), `rf4_oracle.py`, `rf4_table.py` (oracles), `rf5_case.py` (case studies), `rf_figure.py` (first figure). Settings and rules: `PLAN_RF.md`.
