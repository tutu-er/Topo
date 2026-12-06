# The probing day's world before the second freeze: participants, offers, reactive power, the fuse

Written before the code (2026-12-06; the user: "Please address all six findings before the second freeze"). It
fixes the assumptions of `ptid/runs/households.py` and the changes in `main_cases.py`, `node_probe.py`,
`probe_cert.py`, `probe.py`, `node_study.py` and `diagnostics/battery_replay.py`. The method (Algorithms 1 and 2,
HG-W, ATTACH) is not changed: only what the participants offer, what they deliver, the reactive power of an
order, the fuse and the participation draws. Values marked (assumed) are not calibrated by the cases' data; they
are recorded here so that every run uses the same ones.

## 1. Who takes part (finding 5)

- **A set (homes):** 40% of the homes (as before, `node_probe.SHARE`), drawn per case from the stream of the case's
  own label (layout and draw) and seed (`households.draw`). Until now the stream was (n, seed), so draws 0 and 1 of
  a layout had the participants at the same meters.
- **M set:** the microgrids (60% of the nodes, drawn per case as before); the plain homes take no part.
- **Pairing:** the participants depend on the case alone, so every method and arm run on a case (the proposed
  x + 1, its replays, E13's baselines on the probed data, E14's budgets) sees the same participating homes.
- **Simulated feeders** (`node_study.Feeder`: the method checks and the standalone's smoke day) have no homes' data,
  fuse or label: they keep the first freeze's world (`households.flat_only`).

## 2. What an A participant has (finding 4)

Each participant has one of two kinds of equipment, drawn from the same stream:

| kind | share of participants | power | energy room | export |
| --- | --- | --- | --- | --- |
| home battery | 25% (assumed) | 3 kW (the earlier flat room) | 6 kWh, starts half full; idle without orders (the A homes have no PV) | allowed: every participating battery is authorised (as the M set's `no_surplus = 0`) |
| thermal or deferrable load (a water heater, heating or cooling, appliances) | 75% | 2 kW (assumed; a water heater's element) | 2 kWh either way (assumed; about a 50 l tank at 40 K) | never: the net power stays at least 0 |

The deferrable load's state is e, the energy consumed beyond the baseline so far (kWh; e < 0: energy deferred,
owed). Without orders it returns to the baseline: half of e each hour (assumed), as a change in the home's
consumption that the meter measures (the rebound). The battery's state is its charge S.

## 3. The hourly menu (finding 4)

At each probing hour each participant offers a discrete menu {(dP_k, C_k)}: the zero offer and four sizes per
direction, k/4 of its largest offer (k = 1..4), dP held over the hour. It uses what the home knows when it bids:
its state (exactly) and its own forecast of the hour, the same-hour mean over the past days of its consumption,
D, and of its peak quarter-hour, D_pk (the convention of F1).

Largest offers:
- deferrable load, down: min(0.25 D, 2 kW, (e + 2 kWh) / 1 h): at most the share of the current demand that can
  be deferred (0.25, assumed; the same share as the feeder's order cap, `probe_cert.AGG_SHARE`); never below the
  load that is there;
- deferrable load, up: min(2 kW, 14.5 kW - D_pk, (2 kWh - e) / 1 h);
- battery, down: min(3 kW, S / 1 h), and for a home without export authorisation also at most D;
- battery, up: min(3 kW, (6 kWh - S) / 1 h, 14.5 kW - D_pk).

Compensation requested, C_k = |dP_k| x 1 h x unit price, the earlier flat prices (1.2 CNY/kWh up, 4 CNY/kWh
down) times terms for the current demand and the state:
- deferrable load, down: 4 x (1 + |dP| / D) x (1 + |e_after| / 2 kWh): deferring a larger share of the demand,
  and deferring more when energy is owed already, costs more;
- deferrable load, up: 1.2 x (1 + |e_after| / 2 kWh);
- battery, down: 4 x (1 + (6 kWh - S_after) / 6 kWh): dearer as the battery empties;
- battery, up: 1.2 x (1 + S_after / 6 kWh): dearer as it fills.

e_after and S_after are the states after the offer is delivered in full. The order step (the order MIQP, at most
one offer per home, 12 homes, the 25% cap, the voltage band of the leader and every rival, the transformer, the
CNY caps) chooses among these offers as it chose among the four flat-price sizes; an offer outside the voltage
band is dropped, not resized.

## 4. Delivery and settlement (finding 4)

Each quarter-hour of the hour, with the actual baseline load b (not the forecast):
- deferrable load, down: at most 0.25 b; up: at most 14.5 kW - b - rebound;
- the rebound: -k e (kW), k so that e halves in an hour, at most 0.25 b downward and within the fuse upward;
- battery: within its power, its charge and the fuse; without export authorisation, at most b downward.
The meter sees b + delivered + rebound. The states carry the delivered energy into the later hours, so an
accepted order changes the later menus. The day budgets with the committed cost (the accepted offers' C_k);
it pays as delivered: the unit price times min(delivered kWh in the accepted direction, accepted kWh). The
shortfall and the energy cut at the fuse are logged per hour.

## 5. Reactive power of an order (finding 3)

- Batteries (the M set's microgrids and the A homes' batteries) run at unity power factor, as `Case.mg_net` runs
  the M set's batteries: an order changes P alone.
- A deferrable load and its rebound change P and Q at the device's own power factor, 0.95 (assumed: the middle of
  the homes' 0.90-0.99, section 9; a water heater would be nearer 1, a heat pump's compressor nearer 0.9).
- One factor per meter, `households.order_tan(f)`: the prediction (`probe.prediction`, r + x tan(phi) per meter),
  the simulation (`Simulator.hours`) and F1's delivery replay (`battery_replay.py`) use the same vector. Until now
  every order drew Q at 0.95, batteries included.
- The M set keeps its quantities (each microgrid's battery power, flat prices): F1's replay remains the check of
  their charge.

## 6. The fuse (finding 6)

- The 14.5 kW main fuse caps each home's consumption per quarter-hour, after the 4% quarter-hour noise
  (`Case.demand`). Until now it capped the hourly value before the noise, so a quarter-hour could exceed it. The E8
  source is unchanged: it is the sum of unmetered homes scaled to its share, so no single home's fuse applies to it.
- Probing never takes a home above it: offers use the forecast headroom, delivery the actual one (section 4). The
  M set's microgrids keep their import limit per quarter-hour when an order is delivered.
- Reported apart (`diagnostics/data_check.py fuse`): the quarter-hours above 14.5 kW in the earlier data, per case
  (pre-existing); those that the earlier days' logged orders caused (the load at most 14.5 kW, with the order
  above) or worsened (above already, an upward order); and in the new days, the energy cut at the fuse.

## 7. ATTACH and the 5 + 1 starts (finding 1)

- Each 5 + 1 start is rebuilt from exactly the first 120 passive hours of the 6-day case (Algorithm 1, as the rung
  runs it: `node_probe2.refit`), and saved with its tree and its `undecided` lines (the lines the decided step
  dropped, each with its rise), an empty list when there are none (`diagnostics/day_replay.py starts`).
- Which undecided lines become questions: the day's first question set from the start (`probe_cert.ask` with the
  lines attached), each line logged as asked, held (the tree has it), crossing, the same tree as another question,
  or out of reach (its gap at least the margin).
- A start without the `undecided` field is missing data: `day_replay.py` does not replay it with ATTACH on (until
  now it replayed it with no attached line). The 16 seed-81 HG-W replays of 2026-12-06 had starts without the
  field, so ATTACH is missing data there, not shown inactive.

## 8. What changes for earlier results

- Section 6 changes the passive data of the cases whose drawn homes reach the fuse; `data_check.py fuse` lists them.
  Algorithm 1's results on the other cases stand.
- Sections 1-5 change every probing day; every probing result so far used the earlier world.
- Section 9 changes every case's passive data (Q, and so the voltages): every result so far, passive or probing,
  used every load at 0.95. Those rows are the labelled 0.95 sensitivity (EXPERIMENTS.md, phase G).

## 9. The loads' power factors (2026-12-06, after the plan was approved)

The user: "Wait, check the problem, if the reactive power is generated by 0.90-0.99 power factors, instead of 0.95?
Or keep the 0.95 for the main test? Consider it, both choices are ok."

- The problem: with one factor for every load, each home's Q was its P times one number (tan(phi) = 0.33). The
  method fits r and x for every line from the meters' P and Q (`Model.gram`: 2 P r + 2 Q x), but on such data the
  two columns are proportional, so the passive data fix each line's r + x tan(phi) and not r and x apart; the
  bounded fit split them arbitrarily (r = 0 on 11-12 of 26-28 lines of 2+ meters, A2s2_0 and A2p_0 s81). An order
  at the loads' factor is predicted from r + x tan(phi) alone (97-103% of its true voltage response), but an order
  that changes P alone, an A home's battery at unity power factor (section 5), from r alone: 0-17% of its
  response, so the order step saw the batteries as nearly useless and the voltage band check underrated them
  about tenfold (`diagnostics/pf_split_check.py`). The M set was not affected: its PV and batteries change P without
  Q, which breaks the tie (94-107%). Real homes do not share one exact power factor.
- The choice (mine, as the user left it open), in two steps the same afternoon:
  1. 72ee8bf: one factor per home, uniform on 0.90-0.99, fixed over time. It separated r and x on the lines of 2+
     meters (unity-PF orders predicted at 94-115% in all), but a meter's own service cable still saw only
     r + x tan(phi) of its home, and at the ordering meter itself a unity-PF order was predicted at 50-103%.
  2. (the user, after step 1: "Check if there are any problems like this now, repair them") the factor is drawn
     per meter and hour, uniform on 0.90-0.99 (`main_cases.PF_RANGE`, `Case.tan`), held over the hour's
     quarter-hours, exactly as E15's real feeders already drew theirs (`feeder_case.PF`), so the main cases and
     E15 share one model; from the homes' own random stream (twin-aware: an M case keeps its A twin's factors; P
     is the same as before). Unity-PF orders: 86-96% in all (89-92% on A2p_0), orders at 0.95: 97-102%.
  At the ordering meter itself the prediction stays 44-109% for unity-PF orders and 78-117% for orders at 0.95,
  in the M set too (and at 0.95 for every load): the service cable's drop (about 2.5e-4 pu^2 per kW) is small
  against the meter's voltage noise, so its r and x are estimated loosely from 120 hours. That is the
  measurement's limit, as a real operator's, not a split hidden by the data: the separation carries the fitted
  parameters' covariance (eq. 13), and the voltage band check sees the same error (small next to the band at
  3 kW). Every load at 0.95 stays as the labelled sensitivity (`Case.pf = ()`); the earlier rows are exactly that.
- Not modelled: persistence of a home's factor from hour to hour, or its link to the load (low at night, high at
  resistive peaks); reactive power from inverters (every battery and PV at unity, section 5).
- The E8 source (unmetered homes, street lights, chargers) keeps 0.95: an aggregate of loads, at their mean factor.
- Each probing rung records its data's factors (`pf`); a replay rebuilds the start's data with them
  (`main_cases.pf_of`: a rung without the field ran at 0.95), and a new start uses `PF_RANGE`.
