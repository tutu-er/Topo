# Plan: do F34's gains over several probing days also show in its other scenarios? (LONGS)

Written 2026-12-29 (UTC), before any of these runs. Asked for by the user on 2026-12-29 (part P1 of the request; part P0 is `../evidence/PLAN_P0.md` and comes first). **Finished 2026-12-29 19:01 UTC, all 12 days, every check passed: `RESULTS_LONGS.md`.** The rules below were fixed before the runs and are unchanged.
An illustrative simulation on one selected feeder with a real network and recorded load profiles scaled by 3. No change of PROP, of its two algorithms or of any setting; no reserved feeder, no seeds 93-94, no freeze.

## Runs: 12 probing days

| Item | Setting |
|---|---|
| Feeder, load | F34 (61 customers), load x 3 |
| Scenarios | 1, 2, 3 |
| Resources | M-Adaptive, as stored |
| Start | PROP after five ordinary days, and each arm's stored first probing day (groups X3MA, X3MB) |
| Arms | NOORD (no orders) and PROP (orders) |
| New days | 5+2 and 5+3 for each arm |

Each arm goes on from its own tree, readings, delivered orders and battery charge. NOORD never sees PROP's trees.

Two groups in the queue: **LONGS2** (the six 5+2 days), then **LONGS3** (the six 5+3 days). LONGS3 starts only after LONGS2 has passed its group check, so a failed check stops the study before the third day.

Code eb22a6ac, `long_job.py` and `long_tool.py` as in the study LONG. The only new code names the three scenarios: a job file, the same tests and the reader. Nothing of the method, the day or its checks changes. The settings are those of LONG and of the stored first days: hour's cap 25% of the mean gross demand, at most 12 customers, 2,000 CNY an hour, 30,000 CNY a day.
They are **not** the settings adopted for the synthetic cases on 2026-12-28; a change in the middle of a chain would mix two methods.

## Known before these runs

MAST accuracy (%), customers misplaced of 61, and the three weak lines D (12 customers), F (11) and G (10):

| scenario | 5+0 | NOORD 5+1 | PROP 5+1 | D found | F, G found |
|---|---:|---:|---:|---|---|
| 0 | 59.0 (25) | 59.0 (25) | 73.8 (16) | in neither arm | no |
| 1 | 68.9 (19) | 68.9 (19) | 68.9 (19) | already after 5+0 | no |
| 2 | 77.0 (14) | 73.8 (16) | 77.0 (14) | in neither arm | no |
| 3 | 67.2 (20) | 73.8 (16) | 77.0 (14) | after 5+1, in both arms | no |

- Scenario 0 later: NOORD 63.9, PROP 85.2 at 5+3 (+21.3 points). **It was chosen because the orders helped there.** Scenarios 1 to 3 were not chosen by their results, but their first day is known: 0.0, +3.3 and +3.3 points.
- There is less to gain than in scenario 0: D is found without orders in scenarios 1 and 3. A gain there can only come from F and G. G was never found in any run of scenario 0.
- The four scenarios are not independent. All have the same network and load record. 0 and 2 share cables and meter noise, 1 and 3 too; 0 and 1 share the microgrids, 2 and 3 too.
- Expected: a gain smaller than in scenario 0, mostly from F. This is an expectation, not a rule.
- Before the launch the support of D, F and G by 5 to 8 ordinary days will be calculated for the three scenarios (no search) and added here.

**Added before the launch** (`../evidence/support.py`, 2026-12-29): support of a line = what the score of the true tree gets worse by without it; it needs the truth and is no certificate; below 0 the score is better without the line.

| scenario | D: 5 / 6 / 7 / 8 ordinary days | D: PROP 5+1 | F: 5 / 6 / 7 / 8 | F: PROP 5+1 | G: 5 / 6 / 7 / 8 | G: PROP 5+1 |
|---|---|---:|---|---:|---|---:|
| 1 | +11.3 / +15.6 / +13.9 / +14.6 | +28.2 | -3.6 / -0.3 / +1.4 / -0.3 | -4.0 | -7.0 / -7.0 / -6.5 / -6.7 | -3.8 |
| 2 | +2.9 / +2.3 / +1.1 / -1.0 | +17.3 | +1.9 / -0.4 / +1.9 / +1.8 | +2.0 | -6.7 / -6.9 / -6.5 / -6.9 | -7.1 |
| 3 | +12.1 / +15.3 / +13.5 / +14.3 | +19.6 | -4.7 / -2.5 / -1.3 / -3.5 | +1.8 | -6.9 / -7.1 / -7.1 / -7.3 | -7.1 |
| 0 | +1.5 / +0.7 / -0.2 / -2.1 | +16.6 | +3.0 / +0.6 / +2.5 / +4.4 | +16.6 | -7.0 / -7.2 / -7.3 / -7.4 | -7.2 |

- Ordinary days do not help F or G in any scenario, and D only in 1 and 3.
- The first day with orders raised F in scenario 0 only (to +16.6). In scenarios 1 to 3 it raised D and left F between -4.0 and +2.0. **So the gain of scenario 0, which came from D and F, is less likely here than the table above suggests.** The rules stay as they are.

## Reading, fixed now

MAST accuracy first. d = PROP less NOORD at 5+3, in points. One customer is 1.6 points; 3 points or more is "ahead" or "behind", as in LONG.

1. **Each scenario by itself.**
2. **Main answer, scenarios 1 to 3 only:**
   - **The gain persists**: the mean of d is at least +3, at least two scenarios are ahead and none is behind.
   - **It does not persist**: the mean is below +1.
   - Anything else: **mixed**.
3. **With scenario 0**: the mean of all four is given beside it, and never replaces 2. Scenario 0 alone adds +5.3 points to it.
4. **Is the answer stable?** The same rule on the mean of 5+2 and 5+3. If it gives another answer, the result is called fragile.
5. **Could the search explain it?** In LONG two of eight pairs of F34 runs on the same readings ended 11.5 points apart, because one search stopped at a worse tree. So for every pair each arm's tree is also scored on the other arm's readings (no search). If the other arm's tree scores better, the arm did not find its best known tree and the scenario is marked.

No interval and no test: four related scenarios of one feeder. Every run is reported, whatever it says.

**Also reported for each scenario and day:** true lines found, false lines, complete paths, customers behind junctions, F1; when D, F and G are found; the support of each true line (needs the truth; no certificate); certificates correct / wrong with the full check of every false junction line; CNY committed and settled and kWh delivered, by day and summed;
searches, certificates, fits and order problems stopped at a limit, with the largest gap; the score of the true tree less that of the found one.

**Not available:** PROP on 7 and 8 ordinary days for scenarios 1 to 3. The request names 12 days only, so none is added. NOORD is the control. In LONG NOORD and PROP on the same readings gave the same tree in 14 of 16 pairs.

## Checks

Before the launch:

- the stored inputs: 9 folders (3 starts, 6 first days). Their files equal their checksums on the PC (checked 2026-12-29); all come from eb22a6ac, end with the DUAL tree under PROP's limits and have a finished certificate check. On the server the six first days are present and `~/Topo_SF5` is at eb22a6ac without changes;
- the three cases built on both machines and compared (data, truth, microgrids, sizes, caps); `long_test.py` for each: three chained days without orders are the ordinary days bit for bit, and with orders one world through all the days;
- the whole path once on the PC with short limits.

After every day, inside its job (exit 3 stops the group):

| Requirement | Check |
|---|---|
| one history | the day's data equal one world that runs through all the days |
| battery charge | the day starts with the charge the day before left |
| NOORD's readings | equal the ordinary days, all fields |
| orders | only from participants, offers of that hour, below cap and budgets, battery limits kept |
| data | the log replayed: readings, noise, deliveries, payments |
| day end | DUAL: the trees from both starts present, PROP's limits, no shortened run |
| certificates | every false junction line tested |

After each group: files and commit; demand, PV, equipment, noise and voltages equal between the two arms of a pair; 24 hours each. **A failed check stops the study and is looked into before anything else runs.**

## Time and cost

The stored days of F34 took 1.7 to 3.0 h (5+1) and 1.9 to 2.5 h (5+2, 5+3): about 26 job-hours, at most 1.7 GB a job, 4.5 to 6 hours in all because the days follow each other.

- **On the running server** (BMK8286 of the probing cleanup session, expected until 00:30-02:00 UTC on 2026-12-30): six of its 58 cores, about half an hour of server time, about 2 USD. For this the launch should come before about 18:00 UTC on 2026-12-29.
- **Later, alone**: 4.5 to 6 hours, 16 to 21 USD, and a new start needs the user's yes.

Files: new folder `~/SFin6` and the existing checkout `~/Topo_SF5`; priority before BMK8286, whose jobs go on. The launch needs the user's own yes and P0 finished.
