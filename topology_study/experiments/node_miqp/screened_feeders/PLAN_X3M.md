# Plan: does active probing help on real feeders at load x 3? (X3M, exploratory)

Registered 2026-12-27 (UTC), before any run of these cases. Asked for by the user on 2026-12-27. **An exploratory study on selected development feeders**: no confirmation, no freeze, no reserved feeder, no seeds 93-94,
no change of the paper or of the method. Failure analysis, theory and further variants wait.

## Cases

F101, F34, F95, seed 81, the four existing scenarios (0-3: physical draws 0, 1 x resource configurations 0, 1): 12 pairs. F397 is left out of this batch; its results at the recorded load stay in `REPORT_SF.md`.

- First: **F101_2, F34_2, F95_1** (group X3MA). They were chosen because the orders helped them at the recorded load. That makes them a favourable selection: they say how large a gain can be, not how large it is on average. The answer comes from all 12.
- Then the other nine (group X3MB), at the same time while cores are free.

## Model: what changes from the SF runs with microgrids (F101SM, ...)

| | recorded load (SM) | here (S3M) |
|---|---|---|
| demand | recorded x 1 | recorded x 3; a quarter-hour is cut at the customer's main fuse, as in every earlier x 3 run (F34 only: 2 to 3 customers, 1.2% of its energy) |
| size of a microgrid | s = min(1, E / 13.7655) | s = min(1, 3 E / 13.7655) |
| hour's cap on orders | 25% of the mean gross demand of the five days (cap version 2) | the same rule on the scaled demand: 11.0 / 22.2 / 14.4 kW on F101 / F34 / F95 |

E is the recorded mean daily consumption (kWh) over the first five days. Unchanged: the kept customers (0.05 kW on the unscaled record), the 0.5 milliohm limit, cables, power factors, quarter-hour variation, meter gains and noise, which customers are
microgrids, their unscaled PV and battery draws, roofs, PV days and PV noise, 4-hour batteries, charge model, delivery limits and offers. Code: `ptid/runs/screened_case.py`, kind S3M, commit eb22a6ac (b679d1ca plus this kind and its tests). PROP and its settings are not touched.

## Runs

| | days | runs |
|---|---|---:|
| PROP start | 5 + 0 | 12 |
| NOORD (a full sixth day without orders), DUAL end | 5 + 1 | 12 |
| PROP (a full sixth day with orders), DUAL end | 5 + 1 | 12 |

NOORD and PROP take the same start tree, demand, noise and end (`--dual --arms D --loop-arm WG --dual-limits WGT`); they run at the same time once the start is ready. Results are the DUAL trees. About 144 job-hours; the longest chain is 8 to 9 hours.

## Checks

- Before the launch: every test of the code; the 12 cases built on both machines and compared (data, truth, microgrids, sizes, cap); the audit of the resources (`RESULTS_X3M_AUDIT.md`: 16 to 50 participants a case, each with an offer in nearly every hour of day 6,
  no battery below 1 kWh, no true line without a participant); one case end to end with short limits.
- After every day: its settings, 24 hours, orders only to participants, battery limits, the world replayed. After a pair: one start tree, one world, two complete DUAL ends.

## Reading, fixed now

MAST accuracy first. The feeder is the unit: scenarios are averaged within a feeder, then the three feeders.

- **Promising**: PROP less NOORD at least +3 points on average, above 0 on at least two of the three feeders, and more scenarios better than worse.
- **No sign of a gain**: the average below +1 point. Anything else: **unclear**.
- Three feeders cannot show more than that; no interval of three feeders is given as proof. All 12 pairs are reported, whatever they say.

Also reported for every case: right and false lines, lines missing after 5 + 0 that each day recovers, money committed and settled, energy delivered, certificates, and node problems proved or stopped.
