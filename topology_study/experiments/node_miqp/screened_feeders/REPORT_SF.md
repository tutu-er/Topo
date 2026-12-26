# The screened real feeders: report (SF)

Plan and rules: `PLAN_SF.md` (registered 2026-12-26, 09:52 UTC). Development evidence. Runs started 2026-12-26 11:33 UTC (240 jobs, code 725ba0a0). This file grows stage by stage; numbers come from the files named in each part.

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

## P3, reference: the same four feeders without resources, 6 days (read 2026-12-26 15:05 UTC)

Group SFH6, 16 runs, all finished, copied with equal checksums. PROP 38.8% (F101 28.2, F34 48.4, F397 49.2, F95 29.5), SB 26.9%. No exact tree. 81 of PROP's 243 node problems stopped at their limit. This is the reference for the
microgrids' own effect; the M cases at 6 days (groups SFM1, SFM2) still run.

## P3, first part: passive days with microgrids, 8 and 20 days (read 2026-12-26 17:47 UTC)

Group SFML, 32 runs (four feeders, four scenarios), all finished, copied with equal checksums.

- PROP 36.1% at 8 days (F101 28.2, F34 45.9, F397 40.3, F95 29.9) and 43.6% at 20 days (33.3, 52.9, 56.8, 31.6). No exact tree. 4 lines certified at 20 days, all right; none at 8 days.
- Twelve more passive days add 7.5 points, most on F397 (+16.5). F95 stays near 30% at any length: 22 of its 28 errors have almost no evidence even without meter errors.
- Causes of the 100 errors (50 at each length): 48 limited excitation, 30 random noise, 16 line penalty, 6 search.
- Solver check: 178 of 437 node problems stopped at 8 days and 147 of 451 at 20 days, largest open gap 1,927 in H. PROP's tree scores better than the true tree in all 32 runs, by at least 9 in H.
- The paired comparisons with the closed-loop days wait for the groups SFM1, SFM2 and SFM2b.

## A failed run and its repair (2026-12-26 16:24 to 16:36 UTC)

The day without orders of F397, scenario 1, stopped in its DUAL end: `max() arg is an empty sequence`. Its new tree after the day has **no line at all**, and a check that every meter number of that tree fits the model took the maximum of an
empty list. The method, the scores and the choice of the tree are not involved.

- **Impact:** only days whose new tree has no line. Of the 21 days whose 24 hours were done by then (their DUAL ends still ran), this is the only one; scenario 3 of F397 will meet the same case (its 6 passive days also give no line). Runs without a day never use this check. No
  finished result changes.
- **Repair:** one line in `leader_fixed.py` (code b679d1ca) and a test that fails without it and passes with it. The failed day, repeated on the PC with 10 s node limits, then passed every check and gate. On the server 1,206 of 1,206 tests and
  112 of 112 cases passed.
- **Runs:** five F397 days go to a new group SFM2b with the repaired code: days without orders of scenarios 1 and 3, days with orders of scenarios 0, 1 and 3 (not begun before). Their starts stay from SFM2. The registered settings are the same.

