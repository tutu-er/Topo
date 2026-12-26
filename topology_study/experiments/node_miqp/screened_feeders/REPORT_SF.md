# The screened real feeders: report (SF)

Plan and rules: `PLAN_SF.md` (registered 2026-12-26, 09:52 UTC). Development evidence. This file grows stage by stage; numbers come from the files named in each part.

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

