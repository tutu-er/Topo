# The screened real feeders: report (SF)

Plan and rules: `PLAN_SF.md` (registered 2026-12-26, 09:52 UTC). Development evidence. Runs started 2026-12-26 11:33 UTC (240 jobs, code 725ba0a0). This file grew stage by stage; numbers come from the files named in each part. All 240 runs are finished (2026-12-26 23:47 UTC).

## Summary (2026-12-27)

| MAST accuracy, % | 8 days | 20 days |
|---|---:|---:|
| seven feeders, recorded load (x 1): PROP / SB | 40.5 / 28.7 | 48.9 / 31.2 |
| the same, load x 3 (reference): PROP / SB | 71.2 / 45.9 | 77.2 / 54.6 |

| four feeders with assumed microgrids, x 1 | PROP 5 + 0 | PROP 6 + 0 | 5 + 1 without orders | **PROP 5 + 1** | PROP 8 + 0 | PROP 20 + 0 | SB 6 + 0 |
|---|---:|---:|---:|---:|---:|---:|---:|
| MAST accuracy, % | 35.0 | 32.5 | 36.0 | **37.3** | 36.1 | 43.6 | 26.3 |

1. **At the recorded load PROP does not find these networks from 20 days** (48.9%; the rule asked 80%). At three times the load it reaches 77.2% on the same networks. The limit is mostly the signal: the voltage changes are too small against the meter error.
2. **PROP is better than SB** on average in every passive setting (+6 to +25 points; all four intervals computed are above 0).
3. **The orders of one day do not raise accuracy by an amount that is shown**: +1.2 points [-2.2, +4.3] against the same day without orders. F101, F34 and F95 gain 3.8, 2.9 and 1.2; F397 loses 3.0, from one of its four scenarios.
4. **The framework is better than six passive days** (+4.8 [+0.3, +11.2], shown), but most of that is the second search of the day end (+3.6 on the same readings), not the orders.
5. **One probing day does not replace 20 passive days** (-6.4 [-14.4, -0.2]).
6. **Microgrids without orders make identification harder at 6 days** (-6.3 [-15.2, -0.4], shown), not at 20 days (-0.7).
7. No wrong certificate in any run: 28 junction lines certified, all correct, none of them at 5 or 6 days. The full check tested all 41 false junction lines of the trees (since 2026-12-28 also those of the 5 + 0 trees, for which only the longer false lines had been tested).

## P0. Customers and networks (`RESULTS_P0.md`)

- 348 of 422 customers stay (17 have no consumption in 20 days, 57 use less than 0.05 kW on average in the first five days). Every feeder has the user's reference number.
- They use 98.4% of the energy. Shared lines 35 -> 33: F95 and F100 lose one line each, whose customers now equal another line's.
- The kept customers' P, Q and head voltage are RF2's to the last bit; only the voltage drops caused by the removed customers are gone.

**P0.4 (`RESULTS_P04.md`).** The old RF2 trees (load x 3), measured on the kept customers only: PROP 70.3 -> 71.8, 73.6 -> 75.7, 80.9 -> 82.4 and 83.2 -> 83.8% at 8, 12, 16 and 20 days; complete paths +4 to +11 points.
Reading: inactive customers cost paths, but they were not the main cause of wrong lines. (Predicted: -1 to +3 points.)

## P1.3. The assumed resources (`RESULTS_P13.md`)

Against demand the equipment behaves like the main M sets' (last row of the second table there): PV gives 37 to 47% of a feeder's demand (main 36%), a battery holds 1.2 to 1.3 days (1.3), 72 to 77% of a participant's
quarter-hours are below 0.05 kW at the meter (68%). In kW everything is about a third, as the load is. To report, nothing changed:

- the hour's cap is 3.7 to 7.5 kW on the four probing feeders (main M cases 8.3 to 13.7);
- F397, scenario 0: almost no room to lower consumption (20 of 24 hours below the cap);
- a few PV systems are below one panel (smallest 0.24 kWp), the smallest batteries hold 1.4 kWh;
- F36 has customers whose own demand passes the contracted 14.5 kW; it is not a probing feeder.

## The evidence for every true line, before any run (`RESULTS_EVIDENCE.md`)

An offline calculation made after the plan was registered; it changes nothing in it. For each of the 112 passive cases: dH = H(true tree without the line) - H(true tree) on the case's own readings, no search. dH <= 0 means that
PROP's own score prefers the tree without the line.

| | true lines with dH > 0 |
|---|---:|
| load x 1, 8 days | 44% |
| load x 1, 20 days | 52% |
| load x 3, 8 days | 77% |
| load x 3, 20 days | 86% |
| load x 1 with M-Adaptive (four feeders), 8 / 20 days | 43 / 51% |

Reading: at the recorded load even 20 passive days support only about half of the true lines, and twelve more days add little. The limit there is the signal (voltage changes three times smaller against the same meter error), not the
search. Low passive accuracy at x 1 is therefore to be expected. This does not say what a probing day adds.

## P1.4. The gates (all passed, 2026-12-26 11:30 UTC, before any main run)

End to end on scenario 0 of F101 and F34: the 5 + 0 start, the day without orders and the day with orders, both with the DUAL end and every check of the main experiments' jobs. Node problems had a limit of 10 s there, so the trees are
not results; every other step ran as in the main runs.

| # | Gate | Result |
|---|---|---|
| 1, 2 | household and M case share customers, network and demand; resources off = household | equal to the last bit (`ptid/tests/test_screened_case.py`, 52 tests) |
| 3 | battery replayed step by step | within 1e-12 pu (same tests) |
| 4 | day without orders | equal to the passive observations (difference 0) on both feeders |
| 5 | orders | 41 on F101 and 69 on F34, each an offer of its hour from a participant |
| 6 | battery | power and charge within limits in all 96 quarter-hours; no import above the contract |
| 7 | hour's cap and voltages | at most 99.9% of the cap (3.66 and 7.49 kW); true voltages 1.014 to 1.024 pu |
| 8 | day rebuilt from its log | all 4,464 readings of each F34 day equal to the last bit |
| 9 | preflight of the 24-hour day, DUAL end | passed on all four days |
| 10 | certificates | full check, no line skipped; none certified, none wrong |
| 11 | earlier tests | 1,153 of 1,153 passed, on the PC and on the server; the standalone copy agrees |

On the server all 112 prepared cases were built again and equal the PC's.

## P2, first part: passive days at the recorded load, 20 days (read 2026-12-26 14:45 UTC)

Group SFP20, 28 runs, all finished, copied with equal checksums. Tables: RESULTS_RUNS.md. The 8 days and the x 3 reference still run.

- PROP 48.9% MAST accuracy (mean of the seven feeders), SB 31.2%: **+17.7 points [+5.7, +31.4]**, 11 cases better, 1 worse, 2 equal. F83 (+47.7) and F397 (+39.0) give most of it; F95 gains nothing.
- One exact tree in 14 (F83, draw 1). 3.1 true lines missing and 0.8 false a run; 2 lines certified, both right.
- Against the predictions: PROP was expected at 55 to 68%, so it is lower; "PROP less SB within 5 points of 0" is **wrong**; "PROP does not reach 80%" holds.
- Solver check: 90 of PROP's 375 node problems stopped at their limit, with large open gaps (up to 1,797 in H), so nothing here proves an optimum. PROP's tree still scores better than the true one in 13 of 14 runs and equals it in the
  other: in no run did PROP end with a worse score than the truth.
- Causes of the 34 errors (RF3's rules): 12 limited excitation, 10 line penalty (the error-free evidence of the line is below it), 10 random noise, 2 search. Correcting the two search errors alone would lower H, in one F101 and one F34 run.

## P2, second part: passive days at the recorded load, 8 days (read 2026-12-26 20:32 UTC)

Group SFP8, 28 runs, all finished, copied with equal checksums.

- PROP 40.5% (F83 61.6, F101 28.2, F100 40.2, F397 50.0, F34 49.2, F95 27.0, F36 27.3), SB 28.7%. No exact tree, no certified line. Predicted 40 to 52%: holds, at the low end.
- **More days help (shown):** 20 less 8 days +8.4 points [+2.5, +17.2], 9 cases better, 0 worse, 5 equal. F83 alone gives +32.6; the other six feeders gain 4.4 on average, and F100, F34, F95 and F36 2.5 or less.
- **PROP beats SB at 8 days (shown):** +11.8 points [+3.8, +20.4], 7 / 2 / 5; F101 equal, F95 -2.5. The prediction (within 5 points of 0) is wrong here too.
- Causes of the 39 errors: 23 limited excitation, 9 random noise, 6 line penalty, 1 search. The search error is F83, draw 0: the true tree scores 3.5 better than PROP's; in the other 13 runs PROP's tree scores better than the true one, by at least 3.2 in H.
- Solver check: 130 of 332 node problems stopped, largest open gap 1,805 in H.

## P2, third part: the load x 3 reference, 20 days (read 2026-12-26 20:44 UTC)

Group SFX20, 28 runs, all finished, copied with equal checksums. Same seven feeders and customers, every load three times the recorded one (as in RF2).

- PROP 77.2% (F83 100, F101 75.6, F100 95.1, F397 97.5, F34 79.5, F95 50.8, F36 42.0), SB 54.6%. PROP less SB +22.6 points [+13.6, +30.0], 12 / 1 / 1: shown.
- **Load size matters (shown):** x 3 less x 1 at 20 days +28.3 points [+16.8, +39.7], 13 cases better, 0 worse, 1 equal, every feeder gains. The recorded loads of these feeders are small; with loads three times as large the same method on the same
  networks finds 65% of the true lines instead of 33%, 3 trees of 14 exactly instead of 1, and certifies 12 lines instead of 2, all right.
- Against the prediction (82 to 88%): **lower**. RF2's trees, measured on the same customers, gave 83.8%. The difference is F101 (-24.4 points, one run), F95 (-9.9), F34 (-7.4), F36 (-5.7), F100 (-1.2), F397 (+2.6). The two worlds differ: in RF2 the removed
  customers still have meters and stand in the network. A customer without load still reads the voltage at its place, so taking it out can take evidence away; this is a possible reason, not a tested one.
- F101, draw 1: one junction line is missing (20 of 39 customers kept) although the true tree scores 0.44 better in H. The Re-selection met this line and refused it: the gain is 0.44 and its width price 0.55.
- Causes of the 25 errors: 15 random noise, 6 line penalty, 3 search, 1 limited excitation. At x 1 it was 12 limited excitation, 10 line penalty, 10 noise, 2 search of 34: larger loads remove almost all errors that come from too little load variation.
- Solver check: only 24 of 411 node problems stopped, all on F397 (largest open gap 687); at x 1 90 of 375.

## P2, fourth part: the load x 3 reference, 8 days, and P2 as a whole (read 2026-12-26 21:01 UTC)

Group SFX8, 28 runs, all finished, copied with equal checksums. With it P2 is complete: 112 runs, none failed.

| MAST accuracy, % | F83 | F101 | F100 | F397 | F34 | F95 | F36 | mean |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| PROP, x 1, 8 days | 61.6 | 28.2 | 40.2 | 50.0 | 49.2 | 27.0 | 27.3 | 40.5 |
| PROP, x 1, 20 days | 94.2 | 35.9 | 41.5 | 61.0 | 50.8 | 29.5 | 29.5 | 48.9 |
| PROP, x 3, 8 days | 100.0 | 98.7 | 89.0 | 74.6 | 67.2 | 36.1 | 33.0 | 71.2 |
| PROP, x 3, 20 days | 100.0 | 75.6 | 95.1 | 97.5 | 79.5 | 50.8 | 42.0 | 77.2 |

- x 3 less x 1 at 8 days: +30.7 points [+15.4, +47.6], 14 of 14 cases better: shown. Eight days at x 3 are better than twenty at x 1 on every feeder (F83 to F36 by 4 to 63 points), so the size of the recorded loads limits these feeders more than the length of the record.
- At 8 days PROP equals RF2's value on the same customers (71.2 against 71.8%). So leaving the inactive customers out costs nothing there on average; the lower value at 20 days (77.2 against 83.8%) is more than half the one F101 run above.
- F101 falls from 98.7% at 8 days to 75.6% at 20 days: in draw 1 its line of 38 customers is found exactly from 8 days and refused from 20 (gain 0.44, width price 0.55).
- SB 45.9%; PROP leads by 25.3 points. 3 of 14 trees exact; 11 lines certified, all right.
- Causes of the 28 errors: 14 random noise, 7 line penalty, 6 limited excitation, 1 search. Solver check: 31 of 451 node problems stopped, largest open gap 1,800 in H.

**P2 by the rules fixed before the runs (section 7 of the plan).** PROP does **not** "work at recorded load": 48.9% at 20 days, the rule asked 80%. More days help, PROP beats SB at 8 and at 20 days, and load size matters: all three shown. F95 and F36 stay below 51% in
every world.

## P3, reference: the same four feeders without resources, 6 days (read 2026-12-26 15:05 UTC)

Group SFH6, 16 runs, all finished, copied with equal checksums. PROP 38.8% (F101 28.2, F34 48.4, F397 49.2, F95 29.5), SB 26.9%. No exact tree. 81 of PROP's 243 node problems stopped at their limit. This is the reference for the
microgrids' own effect; the M cases at 6 days (groups SFM1, SFM2) still run.

## P3, first part: passive days with microgrids, 8 and 20 days (read 2026-12-26 17:47 UTC)

Group SFML, 32 runs (four feeders, four scenarios), all finished, copied with equal checksums.

- PROP 36.1% at 8 days (F101 28.2, F34 45.9, F397 40.3, F95 29.9) and 43.6% at 20 days (33.3, 52.9, 56.8, 31.6). No exact tree. 3 lines certified at 20 days, all right; none at 8 days.
- Twelve more passive days add 7.5 points, most on F397 (+16.5). F95 stays near 30% at any length: 22 of its 28 errors have almost no evidence even without meter errors.
- Causes of the 100 errors (50 at each length): 48 limited excitation, 30 random noise, 16 line penalty, 6 search.
- Solver check: 178 of 437 node problems stopped at 8 days and 147 of 451 at 20 days, largest open gap 1,927 in H. PROP's tree scores better than the true tree in all 32 runs, by at least 9 in H.
- The paired comparisons with the closed-loop days wait for the groups SFM1, SFM2 and SFM2b.

## P3, second part: the closed-loop day on F101 and F34, before the other two feeders (read 2026-12-26 20:15 UTC)

Group SFM1, 40 jobs (two feeders, four scenarios each), all finished, copied with equal checksums. **Two of the four feeders: nothing below is "shown" under section 7 of the plan before F397 and F95 are in.**

| MAST accuracy, % | F101 | F34 | mean |
|---|---:|---:|---:|
| PROP 5 + 0 | 28.2 | 46.7 | 37.5 |
| PROP 6 + 0 | 26.9 | 43.9 | 35.4 |
| NOORD 5 + 1 | 27.6 | 45.5 | 36.5 |
| **PROP 5 + 1** | 31.4 | 48.4 | 39.9 |
| PROP 8 + 0 | 28.2 | 45.9 | 37.1 |
| PROP 20 + 0 | 33.3 | 52.9 | 43.1 |
| SB 6 + 0 | 16.7 | 36.9 | 26.8 |
| household, PROP 6 + 0 | 28.2 | 48.4 | 38.3 |

- **Orders:** PROP 5 + 1 less NOORD +3.4 points [+0.6, +6.8] (F101 +3.8, F34 +2.9; 4 scenarios better, 0 worse, 4 equal). F101 gains 6 customers in all, 5 of them in scenario 2 (12 -> 17 kept). There one line comes nearer to the
  true line of 19 customers: it holds 16 of them instead of 11. The number of right lines stays 1 of 5. On F34 the orders bring 1, 0, 2 and 0 more right lines.
- **Day with orders against a passive day:** +4.5 points [+1.6, +8.2] over PROP 6 + 0 (6 / 0 / 2). Against 8 + 0 +2.8 [-0.3, +7.4]; against 20 + 0 -3.2 [-9.0, +3.8].
- **Microgrids without orders:** -2.9 points [-5.3, -0.6] against the household feeders at 6 + 0. They do not help here, as the passive runs above also say.
- **No exact tree and no certified line** in any of the 8 x 5 runs at 5 or 6 days; also no wrong certificate.
- **The day itself:** orders in all 24 hours, 97% of the cap used on average, no hour within 1 W of the cap (corrected 2027-01-01: the count of 1 to 2 hours a day took 99.9% of the cap as the cap). 9 to 11 participants of F101 and 14 to 22 of F34 were used; 95 to 99% of the accepted energy was delivered. Committed cost 173 to 212 CNY (F101) and 350 to 426 CNY (F34).
- **What the orders add to the data** (38 true lines that PROP misses at 5 + 0, `lines_part1.json`, true-tree and error-free readings are offline references): against the same day without orders dH rises by 0.4 on F101 and by 2.1 on F34. That lifts
  dH above 0 for 6 of F34's 22 lines instead of 1, and for 1 of F101's 16 as before. Twenty passive days lift it for 17 and 3. On F101 even error-free readings hold almost no evidence for these lines: 2.1 at 6 days and 2.5 with the orders, below the line penalty.
- **Questions:** a question adds a line of 2 to 4 customers or asks for the best new line at a node. The missed lines have 9 to 51 customers, so the first kind only ever tests a part of one. The log does not name the lines of the second kind; whether a missed
  line was asked as a whole cannot be read from it. (`sf_lines.py` counted only questions equal to the line, always 0; corrected 20:20 UTC, all other numbers unchanged.)
- **Causes at PROP 6 + 0:** 31 errors: 16 limited excitation, 10 random noise (all F34), 4 line penalty (all F101), 1 search.
- **Solver check:** node problems stopped: 93 of 388 with orders, 101 of 381 without, 54 of 228 at 6 + 0; largest open gaps 763, 4,174 and 803 in H. The trees are not proven best for their data.
- NOORD and PROP 6 + 0 read the same data (dH equal for every line); their difference (+1.1 points) is the search path, a measure of how much the search alone can move the result.

## A failed run and its repair (2026-12-26 16:24 to 16:36 UTC)

The day without orders of F397, scenario 1, stopped in its DUAL end: `max() arg is an empty sequence`. Its new tree after the day has **no line at all**, and a check that every meter number of that tree fits the model took the maximum of an
empty list. The method, the scores and the choice of the tree are not involved.

- **Impact:** only days whose new tree has no line. Of the 21 days whose 24 hours were done by then (their DUAL ends still ran), this is the only one; scenario 3 of F397 will meet the same case (its 6 passive days also give no line; it did, 20:06 UTC). Runs without a day never use this check. No
  finished result changes.
- **Repair:** one line in `leader_fixed.py` (code b679d1ca) and a test that fails without it and passes with it. The failed day, repeated on the PC with 10 s node limits, then passed every check and gate. On the server 1,206 of 1,206 tests and
  112 of 112 cases passed.
- **Runs:** five F397 days go to a new group SFM2b with the repaired code: days without orders of scenarios 1 and 3, days with orders of scenarios 0, 1 and 3 (not begun before). Their starts stay from SFM2. The registered settings are the same.
- **End:** all five finished by 23:47 UTC and passed every check; the simulated world of every scenario is the same in both groups. The two failed attempts stay in the logs of SFM2; their results are the repeated runs.

## P3 as a whole: four feeders, 16 scenarios (read 2026-12-27 00:00 UTC; `RESULTS_RUNS.md`)

| MAST accuracy, % | F101 | F34 | F397 | F95 | mean |
|---|---:|---:|---:|---:|---:|
| PROP 5 + 0 | 28.2 | 46.7 | 36.9 | 28.3 | 35.0 |
| PROP 6 + 0 | 26.9 | 43.9 | 29.7 | 29.5 | 32.5 |
| NOORD 5 + 1 | 27.6 | 45.5 | 43.2 | 27.9 | 36.0 |
| **PROP 5 + 1** | 31.4 | 48.4 | 40.3 | 29.1 | 37.3 |
| PROP 8 + 0 | 28.2 | 45.9 | 40.3 | 29.9 | 36.1 |
| PROP 20 + 0 | 33.3 | 52.9 | 56.8 | 31.6 | 43.6 |
| SB 6 + 0 | 16.7 | 36.9 | 22.0 | 29.5 | 26.3 |
| household, PROP 6 + 0 | 28.2 | 48.4 | 49.2 | 29.5 | 38.8 |

| Registered comparison, points | mean [95% interval] | scenarios better / worse / equal | shown |
|---|---|---|---|
| framework: PROP 5 + 1 less PROP 6 + 0 | +4.8 [+0.3, +11.2] | 9 / 2 / 5 | yes |
| **procurement: PROP 5 + 1 less NOORD** | **+1.2 [-2.2, +4.3]** | 5 / 1 / 10 | **no** |
| microgrids: M less household, 6 + 0 | -6.3 [-15.2, -0.4] | 2 / 11 / 3 | yes |
| PROP 5 + 1 less PROP 8 + 0 | +1.2 [-1.6, +4.4] | 7 / 5 / 4 | no |
| PROP 5 + 1 less PROP 20 + 0 | -6.4 [-14.4, -0.2] | 2 / 12 / 2 | yes |
| PROP less SB, 6 + 0 | +6.2 [+1.0, +12.2] | 8 / 4 / 4 | yes |

- **Orders.** Ten of 16 scenarios end with the same number of customers. F397 decides the mean: in its scenario 0 the day with orders keeps 16 customers and the day without 23, in the other three both keep 27, 23 and 29. P1.3 had flagged this scenario: its
  resources can hardly lower consumption. Whether that is the reason is not known. Without F397 the mean would be +2.6; that is a look after the results, not a finding.
- **Where the framework's gain comes from.** NOORD and PROP 6 + 0 read the same data. PROP 6 + 0 searches once, from new builder trees; a day end searches twice, also from the tree that led during the day, and keeps the lower H. The second search alone gives +3.6 points
  [-1.0, +11.0]; the orders give the other 1.2. In F397, scenarios 1 and 3, the single search ended with no line at all (13 of 59 customers), 26 and 32 in H above the tree that the second search found (27 and 29 customers). **So PROP's single search can fail badly on this feeder.**
- **An observation, not a registered comparison:** with orders the two searches of a day end reach the same H in 11 of 16 scenarios, without orders in 3. With the single new search on both sides, orders give +5.1 points [+0.5, +11.6]. Orders seem to make the search
  steadier, but the second search already brings most of that without them.
- **Microgrids.** The loss of 6.3 points is mostly F397 (-19.5), where the two failed searches count. With the day end's two searches the loss is 2.8 (the household runs search once). At 8 days it is -2.5 [-7.5, +1.7] and at 20 days -0.7 [-4.4, +2.8]: not shown.
- **The day itself** (16 days): orders in all 384 hours, 97% of the hour's cap used on average, never within 1 W of it (corrected 2027-01-01: the 11 hours counted before had 99.9% or more of it), 9 to 22 participants. 1,838 kWh accepted, 97.5% delivered. Committed cost a day: F101 199, F34 402, F397 191, F95 256 CNY; settled 3% less. No limit
  of power, charge, import, cap or voltage was broken.
- **No exact tree** in any of the 96 PROP and NOORD trees and in SB's 16. Certified lines: 3 at 20 days, all right; none at 5, 6 or 8 days. No wrong certificate.
- **Solver check:** node problems stopped: 284 of 737 with orders, 255 of 668 without, 125 of 371 at 6 + 0, 147 of 451 at 20 + 0; largest open gap 4,174 in H. The trees are not proven best for their data. Yet every day-end tree scores better than the true tree, by 15 to 40 in H: even a
  complete search on the same readings would not end at the truth.

**P3 by the rules fixed before the runs.** Framework: shown. Procurement: not shown. One probing day is not as good as 20 passive days. Microgrids: a loss, shown at 6 days.

**P5.** The plan's advice rule asks for PROP less NOORD of at least 1 point on F34 and F397 together. It is -0.1 (+2.9 and -3.0). **My advice is therefore not to run P5.** The user decides. *(2026-12-28: the user closed the real-feeder experiments; P5 is not run.)*

## P4: why lines are missed (`RESULTS_LINES.md`)

**Causes of all 280 errors in PROP's 104 passive runs** (one error = missing and false lines that belong together):

| cases | errors | too little excitation | random noise | line penalty | search |
|---|---:|---:|---:|---:|---:|
| x 1, 8 days | 39 | 23 | 9 | 6 | 1 |
| x 1, 20 days | 34 | 12 | 10 | 10 | 2 |
| x 3, 8 days | 28 | 6 | 14 | 7 | 1 |
| x 3, 20 days | 25 | 1 | 15 | 6 | 3 |
| microgrids, 6 days | 54 | 27 | 17 | 7 | 3 |
| microgrids, 8 days | 50 | 25 | 14 | 8 | 3 |
| microgrids, 20 days | 50 | 23 | 16 | 8 | 3 |

- At the recorded load the most frequent cause is that even error-free readings hold almost nothing about the line. At x 3 it nearly disappears and random meter noise remains. Search causes 16 of the 280, but the two empty trees of F397 are among them.
- **What a day of orders adds.** The 73 true lines missed at 5 + 0 belong to 46 errors. The readings prefer the truth (dH > 0) in 3 of them after a sixth passive day, in **11 with the orders** and in 25 after 20 passive days. The orders add 3.4 to dH on average
  (F101 0.4, F34 2.0, F95 8.2, F397 9.0); 14 more passive days add 19.9. So the orders do what they are for, but one day at these caps adds about a sixth of what 14 passive days add. Of the 73 lines, 7 are then found, against 3 without orders and 16 at 20 days.
- **dH > 0 is needed, not sufficient.** F397 has dH of +21 to +93 for all its missed lines at 20 days and still finds none of the 12 exactly: other wrong trees, a few customers away from the truth, fit the readings better.
- **The six questions** on eight representative lines (scenario 0; the missed line with most and with fewest customers of each feeder):
  1. *Candidate pool:* only two of the eight (F34's line of 51 and F95's of 45) were ever generated in a passive run. No builder proposed any of them at 6 days.
  2. *Question:* never as a whole. A question adds 2 to 4 customers; the missed lines have 9 to 51. For five of the eight at least 20 questions on a part of the line were asked; for the shorter lines of F34 (10) and F397 (11) none, for F95's (12) one.
  3. *Resources:* 62 to 78% of a line's customers have a microgrid; that was not the limit.
  4. *Separation:* the orders add 0.0 to 0.2 on F101 and on F34's line of 10, and 2.6 to 13.7 on the others.
  5. *Score or price:* F101's two lines and F34's line of 10 fail on the line penalty (6.8 to 7.3), which exceeds what even error-free readings of 20 days give (0.2 to 3.8). On F397 the width price of a new line at the root is 20.4, because 59 branches meet there.
  6. *Solver:* 6 to 26 stopped tree searches a run (certificates not counted), so it cannot be excluded; but the trees found already score better than the truth.
- dH uses the true tree and is an offline reference only. Lines of one error share one dH.

## The predictions, checked

| Predicted before the runs | Found | |
|---|---|---|
| x 1, 20 days 55 to 68%; 8 days 40 to 52%; not 80% | 48.9; 40.5 | 20 days lower than predicted |
| x 3, 20 days 82 to 88% | 77.2 | lower |
| PROP less SB at x 1 within 5 points | +17.7 and +11.8 | wrong; PROP is much better |
| microgrids at 6 days -5 to +8 | -6.3 | lower |
| orders +1 to +5; F34 most, F95 least | +1.2; F101 most, F397 least | size right, order wrong |
| one probing day does not replace 20 days on F34 and F95 | -4.5 and -2.5 | right |

## What these results do and do not say

- **Original data:** EDP's cables and the consumption of its customers. **Screened network:** customers below 0.05 kW left out, lines under 0.5 milliohm merged. **Simulated:** all voltages and meter errors. **Assumed:** every microgrid, its PV, battery, control, prices and offers (M-Adaptive).
  EDP has no such microgrids in these data.
- Seven development feeders for the passive results, four for the probing day. Scenarios of a feeder are repetitions, not new networks. An interval from four feeders is a rough guide.
- Load x 3 is a reference, not recorded data.
- F101, F397 and F34 are shown as illustrations because the plan named them, always with draw or scenario 0. On F101 at x 3 the other draw is much worse at 20 days (51 against 100%), so its picture is favourable.
- One setting only: M-Adaptive with one day of orders. The results say nothing about larger resources, other tariffs or more probing days.

## Figures (`figures/`, drawn by `sf_figures.py`)

| Figure | Shows |
|---|---|
| `sf1_screening` | customers kept and left out, lines before and after |
| `sf2_passive` | PROP and SB on all seven feeders, 8 and 20 days, x 1 |
| `sf3_load` | PROP at x 1 and x 3 |
| `sf4_F101`, `sf4_F397`, `sf4_F34` | cables, the network to be found, the trees found |
| `sf5_probing` | the four feeders: passive days, the day without orders, the probing day |
| `sf6_hours` | resources available, orders and battery charge, hour by hour |
| `sf7_evidence` | dH of the representative lines |
| `sf8_causes` | lost points by cause |
