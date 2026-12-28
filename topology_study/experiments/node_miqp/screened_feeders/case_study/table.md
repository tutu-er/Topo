# Two selected real-feeder cases: MAST accuracy with and without probing

Written by `case_study.py table`. F101 and F34, scenario 0, load x 3. **Selected illustrative cases** (`README.md`): not an average and not a proof. MAST accuracy, % (customers kept / all).

| feeder | customers | PROP 5+0 | NOORD 5+1 | PROP 5+1 | gain of the orders (PROP - NOORD), points | gain of the probing day (PROP 5+1 - 5+0), points |
|---|---:|---:|---:|---:|---:|---:|
| F101 | 39 | 51.3 (20) | 51.3 (20) | 89.7 (35) | **+38.5** | +38.5 |
| F34 | 61 | 59.0 (36) | 59.0 (36) | 73.8 (45) | **+14.8** | +14.8 |

PROP 5+0: five days of readings. NOORD 5+1: a sixth day without orders. PROP 5+1: the same sixth day with orders. Same demand, noise and start tree in both days.

## Lines: identified, supported, certified

Three different statements. **Identified**: the found tree has the true line with exactly its customers. **Supported**: what the score H of the *true* tree gets worse by without the line. Both need the truth. **Certified**: the method's own claim, made without the truth, for the junction lines of its *found* tree (lines that hold two or more lines of that tree); each must beat every tested alternative by m = 4.6. Support of 4.6 or more is not a certificate. The runs also test true lines that are junction lines only in the true tree; PROP does not certify these, so they are named apart in the last column and never counted.

| feeder | method | identified (true lines found exactly) | false lines | junction lines of the found tree: true / false | certified: correct / wrong (full check) | passed the test, but no junction line of the found tree |
|---|---|---:|---:|---:|---:|---|
| F101 | PROP 5+0 | 2 of 5 | 2 | 1 / 0 | 1 / 0: C | none |
| F101 | NOORD 5+1 | 3 of 5 | 1 | 1 / 0 | 1 / 0: C | none |
| F101 | PROP 5+1 | 3 of 5 | 2 | 2 / 0 | 1 / 0: C | none |
| F34 | PROP 5+0 | 4 of 7 | 1 | 2 / 0 | 2 / 0: B, A | none |
| F34 | NOORD 5+1 | 4 of 7 | 1 | 2 / 0 | 2 / 0: B, A | none |
| F34 | PROP 5+1 | 4 of 7 | 2 | 2 / 0 | 2 / 0: B, A | C |

Support of each true line, in H (below 0 the readings speak against the line):

| feeder | line | customers | PROP 5+0 | NOORD 5+1 | PROP 5+1 | identified by | certified by |
|---|---|---:|---:|---:|---:|---|---|
| F101 | A | 38 | +0.3 | +0.2 | +1.1 | PROP 5+1 | none |
| F101 | B | 19 | +21.2 | +24.9 | +31.5 | all three | none |
| F101 | C | 19 | +828.4 | +901.8 | +905.5 | all three | all three |
| F101 | D | 10 | +10.2 | +13.1 | +11.8 | NOORD 5+1 | none |
| F101 | E | 9 | +16.9 | +18.1 | +18.3 | none | none |
| F34 | A | 51 | +362.9 | +488.1 | +567.8 | all three | all three |
| F34 | B | 40 | +363.6 | +435.5 | +499.8 | all three | all three |
| F34 | C | 28 | +7011.5 | +8452.9 | +8768.3 | all three | none |
| F34 | D | 12 | +1.5 | +0.7 | +16.6 | none | none |
| F34 | E | 12 | +211.9 | +230.6 | +237.1 | all three | none |
| F34 | F | 11 | +3.0 | +0.6 | +16.6 | none | none |
| F34 | G | 10 | -7.0 | -7.2 | -7.2 | none | none |

## The trees of the sixth day

Three different trees. **Final hourly Leader** (`L0`): the tree that led after hour 24, before any search at the end. **Day's own end** (`logged`): the better of that Leader and a new tree built with the day's settings. **Reported result** (`D`): the better of the two last searches with PROP's settings. H less result: above 0 the readings fit it worse than the result.

| feeder | day | tree | customers kept | true lines | false lines | H | H less result |
|---|---|---|---:|---|---:|---:|---:|
| F101 | NOORD 5+1 | final hourly Leader | 20 of 39 (51.3%) | B, C | 2 | 2831.298 | +0.236 |
| F101 | NOORD 5+1 | day's own end | 37 of 39 (94.9%) | A, B, C, D | 1 | 2830.918 | -0.144 |
| F101 | NOORD 5+1 | reported result | 20 of 39 (51.3%) | B, C, D | 1 | 2831.062 | +0.000 |
| F101 | PROP 5+1 | final hourly Leader | 20 of 39 (51.3%) | B, C | 2 | 2818.194 | +2.002 |
| F101 | PROP 5+1 | day's own end | 35 of 39 (89.7%) | A, B, C | 2 | 2816.192 | +0.000 |
| F101 | PROP 5+1 | reported result | 35 of 39 (89.7%) | A, B, C | 2 | 2816.192 | +0.000 |
| F34 | NOORD 5+1 | final hourly Leader | 36 of 61 (59.0%) | A, B, C, E | 1 | 4306.464 | +0.000 |
| F34 | NOORD 5+1 | day's own end | 36 of 61 (59.0%) | A, B, C, E | 1 | 4306.464 | +0.000 |
| F34 | NOORD 5+1 | reported result | 36 of 61 (59.0%) | A, B, C, E | 1 | 4306.464 | +0.000 |
| F34 | PROP 5+1 | final hourly Leader | 45 of 61 (73.8%) | A, B, C, E | 2 | 4366.304 | +7.178 |
| F34 | PROP 5+1 | day's own end | 45 of 61 (73.8%) | A, B, C, D, E | 2 | 4360.053 | +0.927 |
| F34 | PROP 5+1 | reported result | 45 of 61 (73.8%) | A, B, C, E | 2 | 4359.126 | +0.000 |

What the day's log holds about the Leader. It names the Leader after each hourly update, but stores no trees. While no questions were built again, that name stands for the start tree; after that, only the final Leader's tree is stored.

| feeder | day | hourly updates | questions built again at hour | Leader after each update | final Leader is the 5+0 tree | true lines that were a question of their own |
|---|---|---:|---|---|---|---|
| F101 | NOORD 5+1 | 24 | none | the 5+0 tree each time | yes | none of 175 questions |
| F101 | PROP 5+1 | 24 | none | the 5+0 tree each time | yes | none of 175 questions |
| F34 | NOORD 5+1 | 24 | none | the 5+0 tree each time | yes | none of 169 questions |
| F34 | PROP 5+1 | 24 | 2, 15 | trees not stored | no | none of 213 questions |

Line A in the last searches (N from new trees, L from the Leader): each time it was the best new line of a scan.

| feeder | day | search | pass | worth in H | price of choosing it (branches at its node) | kept |
|---|---|---|---:|---:|---:|---|
| F101 | NOORD 5+1 | N | 1 | 0.63 | 1.15 (4) | no |
| F101 | NOORD 5+1 | N | 2 | 0.32 | 0.55 (3) | no |
| F101 | NOORD 5+1 | L | 1 | 0.40 | 0.55 (3) | no |
| F101 | NOORD 5+1 | L | 2 | 0.32 | 0.55 (3) | no |
| F101 | PROP 5+1 | N | 1 | 1.18 | 0.55 (3) | yes |
| F101 | PROP 5+1 | L | 1 | 1.08 | 0.55 (3) | yes |

## Solver

Problems stopped at their time limit / all, by purpose; gap: the largest of the stopped tree searches, in H.

| feeder | method | tree searches | largest gap | questions | certificates | local fits of the first trees |
|---|---|---:|---:|---:|---:|---:|
| F101 | PROP 5+0 | 0 / 24 | 0.0 | 1 / 5 | 0 / 1 | 0 / 6 |
| F101 | NOORD 5+1 | 2 / 47 | 35.7 | 0 / 0 | 0 / 1 | 0 / 10 |
| F101 | PROP 5+1 | 0 / 38 | 0.0 | 0 / 0 | 0 / 0 | 0 / 10 |
| F34 | PROP 5+0 | 0 / 47 | 0.0 | 1 / 8 | 1 / 3 | 0 / 6 |
| F34 | NOORD 5+1 | 0 / 66 | 0.0 | 0 / 0 | 0 / 0 | 0 / 8 |
| F34 | PROP 5+1 | 0 / 96 | 0.0 | 0 / 0 | 0 / 3 | 0 / 12 |

| feeder | hourly order problems stopped / all | gap to the bound: median | largest |
|---|---:|---:|---:|
| F101 | 24 / 24 | 271% | 5622% |
| F34 | 24 / 24 | 2662% | 4946% |

## Orders

| feeder | orders | customers with orders | CNY committed / settled | kWh delivered |
|---|---:|---:|---:|---:|
| F101 | 69 | 16 of 25 microgrids | 486 / 450 | 248.1 |
| F34 | 121 | 16 of 44 microgrids | 1207 / 1180 | 513.4 |
