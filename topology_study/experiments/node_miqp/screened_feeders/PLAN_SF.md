# Plan: the seven real feeders without inactive customers, and with adaptive microgrids (SF)

Registered 2026-12-26 (UTC), before any new accuracy was computed. Asked for by the user on 2026-12-26 ("reorganise the real-feeder experimental programme"). Development evidence only. PROP, its settings and the
probing algorithm do not change; no feeder gets settings of its own; no further algorithm variants; no freeze, tag or confirmation; seeds 93-94 and the seven reserved feeders are not touched. RF0 to RF6
(`real_feeders/`) stay as they are, as historical references.

**Questions.** (1) How well does PROP find the network of a real feeder at its recorded load, when customers without consumption are left out? (2) What do microgrids sized to their customers change, and what does one
day of procured orders add to five passive days?

## 1. Four layers, kept apart in every report

| Layer | What it is |
|---|---|
| original data | EDP's network tables and 481 hourly values per customer |
| screened network | the same network and profiles without the customers of section 2 |
| simulated measurements | balanced linear power flow, meter errors (0.05% voltage, 0.5% power, fixed gains), service cables, power factor 0.90 to 0.99 per customer and hour, 4% quarter-hour variation: as in every main experiment |
| assumed resources | M-Adaptive (section 4): a scenario, not a measured distribution of installed equipment |

## 2. P0: customers and networks

- **Rule.** A customer stays if its recorded mean demand over the record's first five days (hours 0 to 119) is at least 0.05 kW (1.2 kWh a day), the limit of the development load pool. Applied to the record itself, before load
  scale, errors, PV, batteries or orders. The same customers at every length, for every method, with and without microgrids. Nobody is replaced, given invented demand, or removed for any other reason.
- **Excluded customers' power is taken out of the simulation**, so there is no unmetered load. Their energy is reported, also what they use after day 5.
- **Network.** Derived again from the customers left, with the old rules: unloaded spurs go, unloaded series paths become one line with the summed impedance, lines with equal customers become one, lines below 0.5 milliohm go from the
  physical network and the truth alike.
- **What a kept customer keeps:** service cable, power factors, quarter-hour variation, gain errors and random meter errors of the unscreened case; also the voltage at the feeder's head. So the screened x 3 case differs from RF2 in the
  removed customers alone, x 1 from x 3 in the load alone (and where the fuse limit cut a x 3 load), and M from household in the resources alone.
- **Draws.** Physical draws 0 and 1 as in RF2 (draw 1 with random meter errors of its own, stream 9101); both on the same load record. All cases start at the record's first hour.

**Audit, done before this plan** (`sf_audit.py`, `RESULTS_P0.md`; no accuracy in it): customers 422, zero over 20 days 17, kept 348, on every feeder the user's reference numbers. Shared lines 35 -> 33: F95 loses the line of 33 / 32
customers, F100 the line of 34 / 33. Kept energy 98.4%.

**P0.4, offline evaluation sensitivity.** Every stored RF2 tree and its truth are restricted to the kept customers (lines reduced to them, equal lines joined, lines with fewer than two or all customers dropped) and measured again. No
new run; the measurements behind those trees still held all customers.

## 3. P2: passive runs without resources

| | |
|---|---|
| cases | 7 feeders x 2 draws, load x 1 |
| lengths | 20 days first, then 8 |
| methods | PROP and SB; with SB's runs also nine tree builders, RNJ and RG |
| runs | 56 |
| matched x 3 reference | the same cases at x 3: 20 days (28 runs), then 8 days (28 runs, last in the queue) |

Settings as in RF2: arm WGT, penalty P2, the run budget (3600 s for a node problem until the run is 2 h old, 240 s until 3 h, then 60 s), the repaired R-hat. 12 and 16 days are added only if 8 and 20 leave the effect of time unclear.

## 4. P1: M-Adaptive, the only resource model

Each kept customer is a microgrid with probability 0.6. s = min(1, E / E_ref), E its recorded mean demand per day over the first five days, **E_ref = 13.7655 kWh a day**: the median of the same number over the 996 customers of the
development pool at the main cases' x 3 (computed from the registered pool). PV s U(2, 4) kWp, battery s U(3, 6) kW, energy 4 h. **Reason:** the main M sets give this equipment to customers of that median size. Without the scaling a home of
4.5 kWh a day would get the same battery (12 to 24 kWh) and would hardly be seen at its meter. The scaling keeps the size of the equipment relative to demand at or below the main sets'. It is an assumption.

Everything else is the corrected M model, unchanged: self-consumption, half charge at the start of the history, 15-minute charge, unity power factor of PV and battery, reactive demand of the gross load, discrete offers from the user's
own forecast, the main prices, orders of an hour at most 25% of the feeder's mean gross demand in the history, settlement of delivered energy, contracted import 14.5 kW. The draws (who, sizes, roofs, PV days) have streams
of their own. **Four scenarios a feeder, fixed now:** physical draws 0, 1 x resource configurations 0, 1. They stay as drawn, whatever the audit of coverage or the results say.

**Resource audit (P1.3), before any run:** participants and places, sizes, PV and battery against demand, near-zero and reverse power, charge, hourly ranges and offers against the cap, coverage of the true branches (offline only). A
material problem is reported to the user before anything is changed. Sizes are never tuned on accuracy.

**Gates (P1.4); F101 and F34 end to end.** No main batch before all pass.

| # | Gate | Passes if |
|---|---|---|
| 1 | household and M case share customers, network, gross demand | equal to the last bit |
| 2 | resources off | the household simulation, to the last bit |
| 3 | battery replayed step by step | passive history within 1e-12 pu (the existing limit) |
| 4 | a day without orders | the passive observations, V within 1e-11 pu |
| 5 | orders | every one an offer of that hour from a participant |
| 6 | battery | power, charge and import limits kept (import counted apart where the battery's own limits bind, as in the main cases) |
| 7 | hour's cap and voltage limits | kept in every hour |
| 8 | the day rebuilt from its log | equals the live day |
| 9 | settings | preflight of a full 24-hour day and the DUAL end pass at the pinned settings |
| 10 | certificates | full check, no line skipped |
| 11 | synthetic A and M tests | all pass as before |

Case type is read from one function (`main_cases.is_microgrid`), not from a name that begins with M; the screened cases have a constructor of their own (`ptid/runs/screened_case.py`). The files of the method (`ptid/method`,
`probe_cert.py`, `node_probe2.py`, `households.py`) are not edited.

## 5. P3: one probing day

Feeders F101 and F34 first, then F397 and F95. Four scenarios each: 16 cases. Load x 1, M-Adaptive.

| Method | Days | Runs |
|---|---|---:|
| PROP | 5 + 0 (the common start) | 16 |
| PROP | 6 + 0 | 16 |
| NOORD (the same day without orders), DUAL end | 5 + 1 | 16 |
| **PROP, DUAL end** | **5 + 1** | 16 |
| PROP | 20 + 0 | 16 |
| SB at 6 + 0; PROP at 8 + 0 | | 32 |
| household, the same draws: PROP and SB at 6 + 0 | | 16 |

SB at 6 + 0 and PROP at 8 + 0 run on every case, not only where they look useful. Failed, stopped and empty days stay in the tables.

## 6. Measures

MAST accuracy (share of customers in the largest common tree) comes first; then complete paths, line precision, recall and F1, exact trees, missing and false lines, certified lines right and wrong, time, solver status. Junction and
end lines apart. P3 also: offered, accepted, delivered kW and kWh, CNY committed and settled, shortfalls, participants, hourly procurement, charge, binding limits, questions opened and closed, leader changes, DUAL's chosen path.

**The feeder is the unit.** Draws and scenarios of one feeder are averaged first; they are repeated scenarios, not new networks. Intervals: P2, 20,000 draws of the seven feeders; P3, 20,000 draws of the four feeders and, within each, of its scenarios.
Four feeders carry little weight, so every table also gives each feeder, and wins, losses and ties by case.

## 7. Reading rules, fixed now

- **PROP works at recorded load** if its mean MAST at 20 days is at least 80%.
- **More days help** if the interval of 20 less 8 days is above 0. **PROP beats SB** at a length if the interval of the difference is above 0. **Load size matters** if the interval of x 3 less x 1 at 20 days is above 0.
- **Effect of microgrids:** M 6 + 0 less household 6 + 0. **Framework:** PROP 5 + 1 less PROP 6 + 0. **Procurement:** PROP 5 + 1 less NOORD 5 + 1. Each is "shown" if its interval excludes 0 and at least three of the four feeders have that sign or 0.
- **Time saved:** PROP 5 + 1 against 8 + 0 and 20 + 0; "as good as 20 days" only if the mean difference is above -2 points.
- **P5** (matched spending) is not started. After P3 the user decides. My advice will be yes only if PROP less NOORD is at least 1 point on F34 and F397 together.

## 8. P4: why lines are missed

For every wrong line of the 20-day runs the causes of RF3 (search, limited excitation, structural price, random noise, fixed errors), same rules. For representative lines of P3 the six questions of the request (pool, question, resources in place, separation added
by the orders, score or price, solver), and for fixed pairs of trees dH = H(wrong) - H(true) after 5 days, 6 days, 5 + 1 and 20 days, each refitted, split into residual, line price and, apart, the width price of the search. Representative = the missing true
line with most customers and the one with fewest on each P3 feeder, taken from PROP's 5 + 0 tree of scenario 0. True trees and error-free readings are offline references only.

## 9. Predictions (the author's, before any number)

- P0.4: MAST of the RF2 trees changes by -1 to +3 points; most errors are not the inactive customers'.
- Load x 1 makes every voltage difference three times smaller against the same voltage error, as noise x 3 would. PROP at 20 days: 55 to 68% at x 1, 82 to 88% at x 3. At 8 days and x 1: 40 to 52%. PROP does **not** reach 80% at x 1.
- PROP less SB at x 1: within 5 points of 0, interval includes 0.
- M 6 + 0 less household 6 + 0: between -5 and +8 points; surplus PV adds changes at noon, batteries hide the evening.
- The hour's cap is only 3.7 to 7.5 kW on the four feeders, against 8 to 14 kW in the main M cases. PROP 5 + 1 less NOORD: +1 to +5 points, less than in the main M cases; F34 gains most, F95 least.
- One probing day does not replace 20 passive days on F34 and F95.

## 10. Cost

| Part | Runs | Job-hours (from RF2 and E15 times) |
|---|---:|---:|
| P2, x 1, 20 and 8 days | 56 | 76 |
| x 3, 20 days | 28 | 37 |
| x 3, 8 days | 28 | 40 |
| P3, starts | 16 | 46 |
| P3, passive 6, 8, 20 days, and SB | 64 | 145 |
| P3, NOORD and PROP days with DUAL end | 32 | 113 |
| household 6 days | 16 | 25 |
| all | 240 | about 480 |

58 cores: about 9 to 11 hours of the server, $31 to $38; the longest chain is 8 h (a start, then a day). Largest job about 4 GB. Order: F101 and F34 starts and days, x 1 at 20 days, the rest of P3, x 1 at 8 days, x 3 at 20, x 3 at 8 days. P0, P1, the audit and
all readings run on the PC. **The server starts only with a new yes of the user.** Queue, failure rules, checksums and the automatic stop as before (`remaining/jobqueue.py`).
