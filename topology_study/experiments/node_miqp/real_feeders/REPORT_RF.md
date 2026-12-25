# Where do the errors on the real feeders come from? First report (2026-12-25)

RF0, RF1, and RF3 and RF4 on the 42 stored PROP runs (8, 12, 16 passive days, seven feeders, two draws). The runs at 8 / 12 / 16 / 20 days from a common start (RF2) are prepared and **not
run**. Development evidence on seven feeders. Rules: `PLAN_RF.md`, written before the numbers. PROP was not changed.

## The answer so far

PROP keeps 79.1% of the customers in the right place (MAST accuracy, mean over seven feeders). The missing 20.9 points:

| part | points | how it was measured |
|---|---:|---|
| the algorithm might find it | at most about **5** | the better of two trees, with and without the width price, chosen *with the truth*: 83.9% |
| only the true structure would give it | **5** | true lines given, customers assigned as well as the readings allow: 89.3% |
| even the true structure does not help | **11** | what is left to 100% |

Failures of the search alone are 1.4 points (3 of 42 runs, F34 and F95 at 8 days); some of them are inside the first row. So about 5 of the 21 points could come from the algorithm, and about 16 need better observations: more days,
less noise, or more load variation behind the short lines. The oracles use the truth. They are no method and no proven bound.

In all 31 wrong runs PROP's tree has a *lower* H than the true tree (median 9 lower). The score itself prefers the wrong tree on these readings.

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

**Record**: 481 hourly values are 20 days and one hour. There is one 20-day window. No day is repeated. The public dataset has no more days. The same group published a second dataset with other networks (DOI 10.17632/gspyzvvrhm.2,
CC BY 4.0). Its page does not state the length of the load record.

**What a line shows.** D is how much RSS/2 rises on error-free readings when the line is left out. The line pays when D is above its price beta (6.9 to 7.5 at 8 days, 7.9 to 8.4 at 20). Lines that are hard to see, from the first hour of the record:

| feeder | customers | r, mOhm | D at 8 / 12 / 16 / 20 days | first length at which it pays |
|---|---:|---:|---|---|
| F36 | 16 | 1.10 | 0.7 / 1.2 / 1.7 / 2.2 | none (about 90 days*) |
| F36 | 12 | 1.08 | 1.5 / 2.6 / 3.1 / 3.8 | none (about 50 days*) |
| F95 | 18 | 1.04 | 2.3 / 3.3 / 4.0 / 4.9 | none (about 40 days*) |
| F100 | 33 | 1.48 | 3.7 / 5.3 / 7.0 / 8.5 | 20 |
| F34 | 17 | 2.13 | 3.7 / 5.6 / 7.1 / 10.8 | 20 |
| F95 | 13 | 1.13 | 4.5 / 7.4 / 9.9 / 12.8 | 16 |
| F36 | 13 | 0.69 | 5.2 / 7.4 / 14.8 / 16.5 | 16 |
| F95 | 23 | 1.04 | 6.1 / 8.8 / 13.7 / 15.6 | 12 |
| F34 | 17 | 2.09 | 7.2 / 10.0 / 13.0 / 15.9 | 12 |
| F101 | 49 | 1.69 | 8.2 / 10.3 / 11.9 / 14.6 | 8 |

\* straight-line extrapolation beyond the record, a guide only. The values are means of two draws.

Resistance alone does not decide. F36's 0.69 mOhm line (13 customers, one with 95% of the group's variance) shows more than its 1.10 mOhm line (16 customers with small loads). F100's line of 33 customers sits behind a line of 34: one customer
separates them, and the two lines share 92% of their effect.

## 2. The 0.5 mOhm rule (RF1)

- Only **F36** changes among the seven: one new true line, 0.689 mOhm, 13 customers. FIEEE (apart) gains two lines.
- The rule acts on the simulated network and the truth together. All 48 old cases are rebuilt with their stored data. The 36 of the other feeders have equal readings under both rules.
- At 20 days, the first 8, 12 and 16 days are bit for bit the shorter cases. The 481st value is not used.
- F397's three lines of 0.21-0.23 mOhm stay out under both rules.

## 3. Accuracy at 8, 12, 16 and 20 days (RF2)

Not run yet. Stored runs, each with its own start day: 73.8 / 79.9 / 83.8% at 8 / 12 / 16 days.

## 4. The errors (RF3)

204 true lines: 128 exact, 51 there with some wrong customers (median 3), 25 not there. All 25 are among six lines of F34, F95 and F36.

| cause (one per error) | errors | feeders | points of accuracy | with the limit at 1.0 / 4.6 |
|---|---:|---|---:|---|
| search: a more correct tree scores better | 4 | F34, F95 | 1.4 | 1.4 / 1.4 |
| limited excitation: error-free readings separate the trees by less than 3 | 12 | F34, F36, F95 | 4.3 | 0.0 / 8.9 |
| price: error-free readings show the line, but by less than its price | 16 | F100, F34, F36, F95 | 6.7 | 10.7 / 3.3 |
| random noise: error-free readings prefer the truth, price included | 45 | all but F83 | 8.5 | 8.7 / 7.3 |
| fixed meter errors, model mismatch | 0 | | 0 | 0 / 0 |

- The border between "excitation" and "price" depends on the limit. Their sum with noise does not: 19.5 points.
- The noise errors are mostly wrong customers. In 20 other noise draws the truth beats the *same* wrong tree in 18.5 on average. Another draw then gives another wrong tree, so this does not mean that the truth would be found.
- **Search**: of the 76 lines missed, 55 were never a candidate, 18 were only in a builder's tree, 3 were generated and rejected. In 29 of 42 runs the last scan has node problems stopped by the time limit (89 of 325, median gaps 6 to 42 H by feeder). So local
  optimality is not proved there. The oracles below say that the missing candidates would not have been chosen.

## 5. The oracles (RF4)

MAST accuracy in %, on the stored runs' own readings:

| feeder | PROP | O1: true lines put into the pool | the same without the width price | O3: true structure given | true lines that pay their price, error-free readings |
|---|---:|---:|---:|---:|---:|
| F83 | 100.0 | 100.0 | 93.1 | 100.0 | 100.0 |
| F101 | 99.0 | 99.0 | 89.7 | 99.0 | 93.0 |
| F100 | 94.2 | 94.2 | 92.9 | 96.3 | 98.0 |
| F397 | 89.2 | 89.2 | 71.1 | 91.4 | 100.0 |
| F34 | 70.7 | 70.7 | **78.6** | 83.1 | 76.1 |
| F95 | 46.4 | 46.4 | **67.3** | 75.9 | 56.8 |
| F36 | 54.5 | 54.5 | 57.4 | 79.5 | 57.7 |
| mean | 79.1 | 79.1 | 78.6 | 89.3 | 83.1 |

- **O1**: with PROP's own prices, no tree of 42 changes when every true line is a candidate. A larger pool does not help. "True lines that pay" is a tree of true lines only, so it can be below PROP: a line with some wrong customers can
  keep more than no line.
- **The width price** (the extra price for a new line at a node with more than 9 branches) is a real trade-off. Without it F95 gains 21 points and F34 8, but F397 loses 18, F101 9 and F83 7. Chosen per case with the truth: 83.9%.
- **O2**, one line at a time with the others true (0.5 mOhm, 20 days): for the weak lines the best line at the same node is a wrong one. F36's 12-customer line scores 7 H better without 6 of its customers; F95's 23-customer line 12 H better without 11.
  A lower price alone would therefore let in wrong lines.
- **O3**, true structure given (0.5 mOhm, from the first hour): 84.9 / 88.3 / 87.1 / 87.6% at 8 / 12 / 16 / 20 days. At 20 days F95 has 67.6 and F36 65.4%; the other five have 86 to 100%. The wrong customers sit at the short lines, where moving one customer changes
  RSS/2 by only 1 to 3.
- **O4**, error-free readings: the true tree then fits exactly, so no customer has a better place. Lines still fail their price: at 8 days two in F34, three in F95, two in F36, one in F100, and one in one draw of F101.

Predictions of `PLAN_RF.md`: right on the threshold (only F36), on search (4 of 77 errors, under 3 points) and on O1. Wrong on O3: more than 90% was expected at 8 days, 85% was found.

## 6. Case studies (RF5)

After RF2. Proposed: F83 (solved), F397 (structure found, a few customers wrong), F34 (short lines and search), with a short note on F95 and F36.

## 7. What may be worth changing (nothing changed yet)

1. **The width price** is the one place where the method's design costs much (F95, F34). A rule that uses only the readings, for example a price from the number of clearly different unions instead of all 2^c, would need its own test. The most it could bring here is about 5 points.
2. **A final search from the finished tree with several corrections at once** would address the 1.4 points of search failures.
3. **Not worth it now**: a larger pool, more builder trees.
4. For F36 and F95, more days or more load variation behind the short lines. Twenty days will not show F36's two weak lines or F95's 18-customer line.

Limits: seven feeders; both draws of a feeder share the load record; one 20-day window; the oracles use the truth; O3's search is by single moves and exchanges, from up to six starts that do not always agree.
