# LONG: checks before any run

**On the server** (03:43 to 03:45 UTC): Gurobi 13.0.0, checkout at eb22a6ac, 1225 tests of the code in 53 files, the 22 cases equal to the PC's, `long_test.py` on both feeders: all pass. The runs began at 03:46 UTC.

**On the PC**, 2026-12-28 (UTC), code eb22a6ac (that of the stored first days). `PLAN_LONG.md` is the plan. No number here is a result: the trees of these tests had 2 seconds a search problem.

| check | result |
|---|---|
| 22 cases (F101 and F34 at 11 lengths) built again and compared with `long_base.jsonl`; microgrids, sizes and the hour's caps | equal |
| `long_test.py` on both feeders: three chained days without orders | the ordinary days, bit for bit |
| the same with drawn orders | one world through the 72 hours, bit for bit; the battery rules written out by hand agree to 2e-15 kW |
| without the carried charge | a reading of the second day would be wrong by up to 5.1 kW (F101) and 4.6 kW (F34) |
| the stored first day's orders (PROP 5+1) | 8 of 25 batteries on F101 and 13 of 44 on F34 begin the next day with another charge (up to 19.0 and 15.4 kWh); its readings differ by up to 4.1 and 4.7 kW |
| ordinary days: PROP and SB, 6 days, F101 | pass |
| start after 10 ordinary days, F101 | pass |
| NOORD 5+2, 5+3, 10+1, 10+2, F101, each with every check of the plan | pass |
| PROP 5+2, 5+3 and 10+1, F101, the same; each day's demand, sun, noise and voltages equal NOORD's | pass |
| PROP 10+2 on F101 (its world equals NOORD's) and 5+2 on F34 | pass (03:37 and 03:42 UTC) |
| the reader: each finished run's score comes out again from the rebuilt readings (2e-3); 5+0, NOORD 5+1 and PROP 5+1 as in `case_study/table.md` | pass |
| the group's final check on the pair 5+2 | refuses the short limits, as it must; passes when their mark is taken out |

One fault was found and repaired: the check of a day without orders asks for the ordinary hours after the chain, which `long_tool.py` first refused. They are now given, only where the chain has no order.

The queue plan: LONG5 16 jobs, LONG10 14, LONGP 40; 142 job-hours; 12.0 hours when every job takes its estimate, because the days of a chain follow each other. At most 3.4 GB a job.
