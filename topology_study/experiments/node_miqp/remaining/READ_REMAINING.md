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

## P2.2 Value of evidence x 1/4 and x 4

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
