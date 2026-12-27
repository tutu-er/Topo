# Plan: does the gain of active probing also show at load x 2? (X2M, exploratory)

Registered 2026-12-27 (UTC), before any run at load x 2. Asked for by the user on 2026-12-27 ("Use 3x or 2x load, rather than original"; "Yes, run 2x"), after the 12 pairs at load x 3 had been read (`RESULTS_X3M.md`).
**An exploratory study on selected development feeders**: no confirmation, no freeze, no reserved feeder, no seeds 93-94, no change of the paper or of the method.

## What is known before these runs, and what that means for the reading

- At load x 3 PROP less NOORD was +9.6 points on F101 and +5.3 on F34, but one case (F101_0, +38.5) carries F101: its other three average 0.0.
- **F101 and F34 were chosen after those results.** They are the two feeders with the larger gain; F95 (+1.2, many searches stopped at their limits) and F397 (-3.0 at the recorded load) are left out. A gain here says nothing about feeders in general.
- The cases share their customers, load shapes, noise, microgrids and roofs with the load x 3 cases. This is a test of the load level, not of new feeders or new draws.
- No scenario is singled out. All eight are run and reported.

## Cases and model

F101 and F34, seed 81, the four existing scenarios (0-3): eight pairs. The same as in `PLAN_X3M.md` with 2 in place of 3:

| | load x 3 (S3M) | here (S2M) |
|---|---|---|
| demand | recorded x 3, a quarter-hour cut at the customer's main fuse | recorded x 2, cut in the same way (F34 only: 2 customers, 0.06% of its energy) |
| size of a microgrid | s = min(1, 3 E / 13.7655) | s = min(1, 2 E / 13.7655) |
| hour's cap on orders (25% of the mean gross demand of the five days) | 11.0 / 22.2 kW on F101 / F34 | 7.3 / 15.0 kW |

Everything else is unchanged: the kept customers, cables, power factors, quarter-hour variation, meter gains and noise, who is a microgrid, the unscaled sizes, roofs, PV days and PV noise, 4-hour batteries, charge model, delivery limits and offers.
Code: `ptid/runs/screened_case.py`, kinds S2 and S2M, commit 8bdf20d6 (eb22a6ac plus these kinds and their tests). PROP and its settings are not touched.

## Runs

A start (PROP 5 + 0), a full sixth day without orders (NOORD 5 + 1) and one with orders (PROP 5 + 1) for every case, both with the DUAL end (`--dual --arms D --loop-arm WG --dual-limits WGT`), from one start tree, one world and one noise: 24 runs, group X2M.

## Checks

As in `PLAN_X3M.md`: every test of the code; the eight cases built on both machines and compared; the audit of the resources (`RESULTS_X2M_AUDIT.md`: 16 to 50 participants a case, no battery below 1 kWh, no true line without a participant); one case end to end with short limits;
after every day its settings, 24 hours, participants, battery limits and the world replayed; after a pair one start tree, one world, two complete DUAL ends.

## Reading, fixed now

MAST accuracy first. Scenarios are averaged within a feeder, then the two feeders.

- **The gain also shows at load x 2**: PROP less NOORD at least +3 points on average, above 0 on both feeders, more scenarios better than worse, **and at least +1 point on average when the single best case of the eight is left out** (one case carried F101 at load x 3).
- **No gain at load x 2**: the average below +1 point. Anything else: **unclear**.
- Two chosen feeders prove nothing in general; no interval is given. All eight pairs are reported, whatever they say, beside the load x 3 results of the same feeders.

Also reported for every case: right and false lines, lines missing after 5 + 0 that each day recovers, money, energy, certificates, and node problems proved or stopped. A difference in a case where one of the two ends has stopped searches is marked.
