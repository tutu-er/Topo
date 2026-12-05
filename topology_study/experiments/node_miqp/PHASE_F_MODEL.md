# Phase F: the model

Written 2026-12-05, before any phase F code was written or any result was seen. This covers F1 in full and F2 and F3
as planned. EXPERIMENTS.md section 6, "Phase F", holds the plan and will hold the results. Phase F never changes the
frozen method (tag `freeze-20261204`; the branch's `ptid` is byte for byte the tag's) or E7.

## 0. The question

The frozen M experiment tests topology identification under **fixed hourly flexibility offers**. Every microgrid
offers its battery's full power, both ways, in every probing hour, at flat prices. The simulator adds each accepted
order to the meter's net power without touching the battery. On the development rows, 10 ordered microgrid
meter-days (6 feeder-days) swung by more than the whole battery, and 5 of those 6 feeder-days are among the 16 M
cases where 5 + 1 beat 6 + 0 (EXPERIMENTS.md, note (e)).

- **F1:** does the frozen hourly policy keep its M gains when every order must be delivered by the meter's battery?
- **F2:** does planning battery use across the day's hours help, under the same offers?
- **F3:** what changes when prices and resources vary with the hour and the user's state (PV at noon, EVs at night)?

## 1. The world that stays fixed

- **Cases:** the development M set (`main_cases`, layouts M1, M2s, M2p, M0, draws 0 and 1) on seeds 81-83, so 24
  feeder-days. Each 5 + 1 case has 6 days of data: 5 passive days (hours 0-119), then the probing day (hours
  120-143, clock hours 00-23).
- **Loads:** the EDP homes' hourly profiles times 3, held over the quarter-hours with 4% noise. **PV:** PVGIS
  Oviedo 2019 per roof orientation, 2-4 kWp, with 5% noise. **PCC voltage** and **meter noise** are drawn per hour.
  All of these are indexed by the hour, so any two arms or policies see the same external conditions.
- **Microgrids** (`DERS["mg_balanced"]`): 60% of the meters. Each has a battery with power P_j of 3-6 kW and
  energy E_j = 4 h x P_j (12-24 kWh). It runs a self-consumption controller under a contracted import limit of
  I = 14.5 kW, with no anti-export device. The battery is ideal (no losses) and starts half full at the first
  quarter-hour of the data. The other meters are plain homes with no device and make no offers.
- **What the DSO sees:** the meters' hourly P, Q and V at each meter and at the PCC. It sees nothing inside a
  microgrid.

## 2. The battery and its controller (passive history and probing day alike)

Quarter-hours tau, with dt = 0.25 h. For microgrid j:

- **Net power before the battery:** n_j(tau) = load_j(tau) - PV_j(tau), in kW, positive when importing.
- **The controller's wish:** b^_j(tau) = min(-n_j, P_j) when n_j < 0 (charge from the surplus), else
  -min(n_j, P_j) (discharge to cover the import).
- **Energy limit:** b0_j(tau) = clip(b^_j, -S_j/dt, (E_j - S_j)/dt).
- **Import limit:** b0_j(tau) <= max(I - n_j(tau), 0).
- **State and meter:** S_j(tau+1) = S_j(tau) + dt b0_j(tau). The metered net power is p_j(tau) = n_j(tau) + b0_j(tau).

This is exactly `main_cases.Case.mg_net`. F1's simulator re-implements it quarter by quarter and must reproduce
mg_net's net power over the whole series when no order is placed (check V1). The battery's charge at the start of
the probing day is therefore the charge the 5 passive days left, not half full.

## 3. One probing hour in F1

Hour h covers the quarters tau = 4h, ..., 4h+3.

1. **State.** Each S_j at the start of the hour, carried from the history and from the day's earlier hours,
   including what earlier orders did to it.

2. **Offers (each user to the DSO).** Each microgrid reports how far it can move its net power for the whole hour,
   up (more consumption: charge more or discharge less) and down. It works this out from its own state and its own
   forecast:
   - **Forecast:** n^_j(tau) is the mean of n_j at the same quarter-hour over the previous days in the data (5 at the
     probing day).
   - **R_j^up(h):** the largest Delta in [0, P_j] such that, simulating the hour's four quarters from S_j with n^_j
     and the delivery rule of item 4 (baseline dispatch plus Delta), no limit binds. That is, the change it
     delivers equals Delta in every quarter. **R_j^down(h)** is the same for -Delta. (The deliverable changes form
     an interval from 0, since every limit is linear in Delta along the hour, so the largest is found by bisection.)
   - **Cap at P_j:** the fixed arm offers P_j both ways, and F1 keeps that as the upper bound. So a state-dependent
     offer is never larger than a fixed one, and the two arms differ only in what the battery could not have
     delivered. A battery discharging at full power could physically raise its consumption by up to 2 P_j; F1 does
     not use that.
   - **Prices:** flat, as frozen: 1.2 CNY/kWh up, 4.0 CNY/kWh down. F1 isolates the effect of state-dependent
     quantities.
   - **The menu:** in F1, as in the frozen code, the DSO turns each feasible range into four sizes, k/4 of the range
     inside the voltage band, the hour's budget and the transformer limit (`probe.feasible_blocks`). That is the
     discrete menu the policy chooses from. F3 replaces this with discrete offers the users make, each with its own
     price.

3. **Acceptance (the DSO).** The frozen hourly policy (probe_cert at the tag) picks at most one size per meter: at
   most 12 homes, the cap on total |u|, and the hour's and day's budgets, maximising eq. 15 with this hour's ranges.
   The result is the accepted change dP_j^acc, in kW, held over the hour.
   - **Unchanged:** the questions (built from device presence, as now), the weights, kappa, psi, the budgets,
     Algorithm 1 and the day's end. phi_R's order rate uses the ranges of the hour it is first computed, as the
     frozen code caches it.
   - **How F1 gives the policy the ranges:** a wrapper around probe_cert's `order` and `order_rate` swaps in the
     hour's ranges. The method's files are not edited.

4. **Delivery (the user's devices).** Two tracks are simulated through each quarter of the hour from the same
   starting state, with the actual n_j (not the forecast):
   - **Counterfactual (no order):** b0 as in section 2 from the counterfactual state S_j^base, giving
     p_j^base(tau).
   - **Executed:** the user holds its counterfactual dispatch and adds the order: b_j(tau) = b0_j(tau) + dP_j^acc,
     limited to [-P_j, P_j], to [-S_j^exec/dt, (E_j - S_j^exec)/dt] (the energy left in the executed battery) and to
     the import limit on the actual net power: p_j(tau) <= max(I, p_j^base(tau)), so an order never puts the PCC
     import above I, or further above it than the counterfactual already is. The battery's power and energy limits
     come first: where they force the import over I (a down order earlier in the hour emptied the battery), it goes
     over and the report counts it as caused by the order. This gives p_j(tau) = n_j(tau) + b_j(tau).
   - **Correction 1 (the user, 2026-12-05, before scaling: "Enforce the 14.5 kW import limit on actual net power
     after each order"):** the first code limited b_j to the power and the energy only. b0 meets mg_net's own clause
     (b <= max(I - n, 0): no charging past I), but b0 + dP^acc need not: an up order at a battery that discharges to
     cover a load above I would discharge less and push the import over I. The SoC runs started before this
     correction were stopped and restarted (M2p_1 s81, PC and server, 19:24 UTC); replay rows carry `f1_version` 2
     from then on and the report refuses SoC rows without it. The fixed arm is the frozen world and has no cap: its
     violations are reported, not prevented. Tests: with no order the executed track equals the controller to the
     bit; over every quarter-hour of 3 feeder-days' probing days (17,376 meter-quarters, random orders and perturbed
     charges) the executed import never exceeds max(I, counterfactual) except where the battery's limits bind (0
     cases); with an artificial I = 4 kW (a logic test only) the fixed arm shows 32 order-caused meter-quarters on
     5 evening hours and the SoC arm none (the orders fall short instead), with equal pre-existing counts. On the
     real cases the imports stay far below I (the largest on M2p_1 s81's probing day: 9.6 kW), so the limit is
     expected to bind rarely.
   - **Correction made before any F1 run (2026-12-05, found by the code's smoke test, which placed the logged frozen
     orders):** the first version of this item re-ran the controller from the executed state and added the order to
     that dispatch. Wherever the baseline battery would run empty (or full) within the hour, the executed controller
     then spends the order's own energy: an up order's extra charge goes to covering the home's load, so the
     delivered change falls short of any Delta > 0 even though the battery can hold it. Under that rule no Delta > 0
     was ever "delivered" at such a battery, and offers at midnight fell from 31 to 16 full ranges on M2p_1 s81 for
     reasons that are not physical limits. A flexibility contract is measured against the baseline, and a user who
     accepts "+Delta for the hour" holds its baseline dispatch plus Delta, so only the power, energy and import
     limits can cut delivery. After the hour the controller runs from the executed state again, so the rebound still
     appears in later hours (item 7).
   - **Delivered:** d_j(tau) = p_j(tau) - p_j^base(tau). After the hour the state is the executed track's.
   - **Shortfall:** when the user's forecast missed, a limit can bind and d_j(tau) falls short of dP_j^acc. It can
     also differ in sign or exceed the accepted amount; all three are logged.

5. **Metering.** The AC power flow uses the actual p_j(tau). Q is the loads' Q plus tan(phi) d_j(tau), the frozen
   convention (orders draw Q at the loads' power factor of 0.95); F3 moves battery and PV orders to unity power
   factor. The meters report the hour's averages with that hour's noise. **The data contain what was delivered,
   not what was accepted.**

6. **Settlement.** (Assumed: the baseline is the user's true counterfactual, computed by its own controller on the
   actual net power; no baseline gaming.) For each accepted order:
   - E^acc = |dP^acc| x 1 h.
   - E^del = sum over tau of dt max(0, sign(dP^acc) d_j(tau)), the energy delivered in the accepted direction.
   - **Payment = unit price x min(E^del, E^acc).** This is pay-as-delivered, capped at the accepted amount. There is
     no payment for over-delivery or for delivery in the opposite direction, and no penalty beyond non-payment.
   - The policy keeps budgeting with the committed (accepted) cost, as frozen. The report gives committed and
     settled CNY.
   - The method is not told about shortfalls. It sees only the meters, and its kappa feedback registers evidence
     that did not arrive.

7. **After the hour.** The next hour starts from the executed state. The controller acts on that state, so an
   order's rebound (for example, a battery charged by an up order covering more of a later import) appears in
   later net power. That rebound is data the meters see; it is neither ordered nor paid.

## 4. F1's arms

- **fixed:** the frozen world, run through the tag's Simulator. Offers are P_j both ways every hour, the order is
  added to the precomputed net power, and the battery is untouched. Offered = P_j and delivered = accepted. A
  shadow charge (the baseline trajectory plus the accepted energy) is logged to show where the fixed orders would
  push a battery outside [0, E_j].
- **SoC:** sections 2-3.

Both arms run from the same logged start tree of each 5 + 1 row, on the same passive data and external conditions,
and a feeder-day's two arms always on one machine: all 24 feeder-days and the E14 psi sweep on the server, where
the logs were made (a replay worker holds about 1.3 GB, so this PC, with 11 GB, runs only about five at once); M2p_1
s81 also on this PC, as the machine control. The SoC arm's later offers diverge from the fixed arm's as its orders
change the batteries.

## 5. What is logged per hour

- **offered:** R^up and R^down per microgrid (kW).
- **accepted:** dP^acc (kW).
- **delivered:** d per quarter (kW), and its energy.
- **money:** committed CNY and settled CNY.
- **delivery gaps:** shortfall kWh, opposite-direction kWh, over-delivered kWh.
- **state:** S at the start of the hour (the shadow S in the fixed arm).
- **import limit** (correction 1), per meter and quarter of the hour against the no-probing world (mg_net's passive
  series, the same for every arm): pre-existing (the no-probing import already above I: meter-quarters, kWh above);
  caused (the no-probing import within I, the metered above: at meters ordered that hour, at other meters through
  the state earlier orders left; kWh above, largest kW above); worsened (both above, the metered higher: kWh added,
  largest kW added); the peak no-probing and metered import (the headroom).

The policy's own hourly log (questions, gaps, kappa, terms, solver) stays as the frozen code writes it.

## 6. Checks before scaling to all 24 feeder-days

- **V1, passive trajectory** (all 24 feeder-days): with no orders, the re-implementation reproduces mg_net's net
  power at every quarter-hour of the data (within 1e-9 kW), S stays within [0, E_j], and the report gives S at the
  start of the probing day.
- **V1b, equivalence:** in an "ideal" mode of the SoC code path (each order added to the counterfactual net power,
  the battery untouched), the readings equal the frozen Simulator's exactly for random orders in every hour of the
  probing day. (The first wording, "limits removed", was wrong: infinite P_j, E_j and I would change the
  controller's own baseline, not only the orders.) This checks the SoC path's power flow and metering against the
  tag's.
- **V2, the fixed-offer control** on M2p_1 s81:
  - **(a) Data level:** the logged orders, sent through the fixed simulator, give the frozen Simulator's data
    exactly, and on those data the day's end gaps of the logged questions are rebuilt to 0.01 (the node MIQP's
    unions left out, as in check (b)).
  - **(b) Policy level:** the fixed arm, rerun on this PC, is compared with the logged day hour by hour (leader,
    questions, gaps, orders) and at the end (tree, MAST accuracy, certificates). Divergence is expected only where a
    time-limited solve (20 s per order, 60 s per node MIQP) ends differently on this machine than on the server; the
    first such hour is reported. Because both arms run on this PC, the fixed-PC versus logged difference is the
    noise floor for the SoC-versus-fixed comparison.
- **Scaling** to the other 23 feeder-days (both arms) starts only after V1, V1b and V2 pass.

**Checks run (2026-12-05, `diagnostics/battery_replay.py`):**
- **V1 passed** on all 24 feeder-days: the re-implementation's net power equals mg_net's to the bit (largest
  difference 0.0) over all 672 quarter-hours, and the charge never leaves [0, E_j]. The probing day starts at
  midnight, after the evening's discharge: the microgrids' charge then runs from empty to 0.87-0.99 of E_j, and
  the median microgrid is near empty on 11 of the 24 feeder-days (median at most 0.11 of E_j; empty on 6). So at
  night most down offers (discharge more) are small, while up offers (charge from the grid) are mostly full.
- **V1b passed** on all 24: largest reading difference 0.0.
- **V2a passed** on M2p_1 s81: the fixed simulator's data equal the frozen Simulator's (largest difference 0.0),
  and the end gaps of the 4 non-union questions are rebuilt exactly (largest difference 0.00).
- **Property checks** (the review, 2026-12-05; 4 feeder-days, every hour, random charges, 22,032 meter cases):
  with a perfect forecast every offer, and half and a quarter of it, is delivered to 1e-7 kW in every quarter; a
  change 0.001 kW above a range below the room is never delivered in full; the extra stored energy equals the
  delivered energy (to 1e-14 kWh); the charge and the battery power never leave their limits; the deliverable sizes
  form an interval from 0 on a 21-point grid. So in the runs a shortfall comes only from the users' forecasts.
- **V2b** (the fixed arm rerun against the log) runs beside the SoC arm on M2p_1 s81, on this PC and on the server
  where the log was made (restarted after the review with one BLAS thread per worker, as the server's runs).

**Correction 3 (the user, 2026-12-05: "Require complete 24-hour traces and flag unexplained control mismatches").**
- **Complete trace:** the hourly log and the delivery log at hours 0..23, an end tree and its certificates, and no
  control mismatch inside the replay (every hour's accepted order equals the policy's logged order to 0.01 kW and
  lies within the hour's offers to 0.001 kW). A feeder-day enters the comparisons only when its logged day and both
  arms, from one machine, are complete; the report gives that count of 24 and lists the rest with the reason.
- **Control classification** (a fixed row against its logged day; also the same arm on the two machines): the first
  hour where the leader, the open questions, their gaps (0.01) or the order (0.01 kW) differ. Explained: a build hour
  (hour 0 or a rebuild: time-limited question and leader MIQPs); the order alone, when either order MIQP stopped at
  its 20 s limit or the two objectives lie within the 1% order gap of each other; gaps or a question closing at a
  later hour under the same leader, when an earlier order MIQP of either trace was time-limited or ended at another
  objective (orders are logged to 0.01 kW); the same 24 hours with another end tree (the day-end Algorithm 1 is
  time-limited). Anything else is UNEXPLAINED (a leader change without a rebuild; a difference after every earlier
  order was proved to the same objective). Unit tests of each path passed (2026-12-05). On the logged M2p_1 s81 day
  the order MIQP stops at its 20 s limit in hours 0-16 and proves optimality in hours 17-23 (no orders then), so
  most divergences will be explained; the check's value is catching a leader change without a rebuild, or any
  difference while the orders were proved.
- **V2b passes** when both control rows (PC and server) are complete and show no UNEXPLAINED mismatch. The server's
  rerun is the closer control (the same machine as the log); the PC's adds the machine's effect.

## 7. F1's outputs

First the completeness count (of 24) and the control classification (section 6). Then, on the complete
feeder-days only, per case and pooled:
- end-tree MAST accuracy (first);
- correct cabinet certificates and uncertified cabinet lines;
- wrong certificates with each arm's audit coverage (correction 2, the user, 2026-12-05: "Report wrong certificates
  together with audit coverage for each arm. Mark missing audits as 'not checked'"): for 6 + 0, the logged 5 + 1,
  the fixed arm and the SoC arm, every false cabinet line of the end tree certified as the method certifies
  (`wrong_cert_check.py`'s measure, 60 s), on the data the tree was made from (6 + 0: the passive days; logged: the
  probing day rebuilt from the logged orders; fixed and SoC: rebuilt in the arm's own world from the accepted orders,
  checked against the logged delivered energy). Each arm's line reads "audited k of N"; a day without an audit row
  shows "not checked", never 0;
- committed and settled CNY;
- offered, accepted and delivered kWh, and the shortfall;
- the import limit per arm (logged and fixed: the frozen world with their orders, from the audit's rebuild; SoC: its
  own log): pre-existing, caused (ordered meters, other meters), worsened, peak;
- against 6 + 0 (the same passive rows), which of the five flagged improvements (M2s_0 s81, M2p_1 s81, M1_0 s81,
  M0_0 s82, M2p_1 s83) survive, meaning the SoC arm's end-tree MAST accuracy stays above 6 + 0's;
- the 16 better / 0 worse / 8 equal count redone with the SoC arm and with the fixed rerun.

**Then the E14 psi sweep in this world (the user, 2026-12-05: "use the planned E14 \psi sweep to compare spending,
purchase timing and end-tree accuracy").** The question's value 2000, 5000 and 80000 CNY (psi = value / m; frozen
20000, whose rows are F1's own) on seed 81's 8 M feeder-days, both arms, from the logged start trees (48 days, on this
PC). Compared per value and arm: spending (committed and settled CNY), purchase timing (order hours, accepted and
delivered kWh by hour of the day, the first and last order hours), and end-tree MAST accuracy with
certificates. This is a sensitivity of the frozen method in the F1 world, read beside phase E's E14 (which stays as
registered); it changes nothing in the method. Future-price forecasting stays on hold (the user, 2026-12-05).

## 8. F2: the rolling-horizon policy (planned)

- **Same world and offer rules as F1's SoC arm, flat prices.** Each policy runs its own simulation from the same
  start, so its later menus follow its own earlier orders. External conditions are matched.
- **What the planner knows at hour h** (only what the users report and the meters show; the DSO sees nothing inside
  a microgrid, so it never uses a user's own net-power forecast; corrected in the review of 2026-12-05):
  - the real menus of hour h;
  - each microgrid's report with its menu: its charge S_j, E_j and P_j, and its baseline battery schedule
    b^_j(t) for hours h..23 from its own forecast (a baseline submission, as flexibility programmes ask of their
    participants);
  - the frozen forecasts of the feeder (`probe.forecast` per hour).

  The planner forecasts later hours' feasible changes from the reports, with a linear hourly charge model:
  S_j(t) = S^base_j(t) + sum over tau < t of dP_j(tau) x 1 h, kept in [0, E_j], with -P_j <= b^_j(t) + dP_j(t) <= P_j
  and |dP_j(t)| <= P_j (the frozen room). It never buys from a forecast menu: only hour h's real menu is accepted,
  and every hour the real menus correct what the hourly model misses within the hour.
- **Decision:** hour h: the four sizes of the real menu per meter (binary), as the hourly policy. Hours h+1..23:
  continuous dP_j(t) within the linear limits (the four sizes of a forecast range would make the range depend on
  the plan, which is not linear), with a binary per meter and hour for the homes limit.
- **Objective:** psi sum_R w_R [kappa(delta_R, Q_R) - kappa(delta_R, Q_R^0)] - sum_t C_t, with
  Q_R = sum_t (d_R,t + G_R,t u_t)' W (d_R,t + G_R,t u_t), the separation summed over the hours (Q_R^0 without
  orders).
  - w_R, delta_R and the kappa-shrunk rival predictions are the hour-h values of the hourly policy.
  - The budgets are the day's and each hour's; the homes, the |u| cap, the voltage band and the transformer apply
    per hour.
  - With one hour, the objective is the hourly policy's.
- **Solver:** exact MIQP over the stacked hours (order_oa's outer approximation carries over, since
  kappa(delta, |z|^2) - |z|^2/2 is concave in the stacked z). Each policy gets the same solver time per hour, and
  the best feasible value and the bound are logged. The stacked problem is much larger than one hour's (about 23 x 46
  continuous changes and as many binaries), so equal time may leave the rolling policy far from its bound; the gap is
  reported, and a longer limit for the rolling policy is a labelled sensitivity, not the comparison.
- **Execution:** only hour h's accepted orders are placed. Delivery, metering and settlement are as in F1. The plan
  is redone every hour with the new data and the real menus.
- **Outputs:** as F1's, plus the hours at which orders land and each battery's energy use.

## 9. F3: offers that depend on the hour and the user's state (PENDING)

**Pending (2026-12-05, after the review; the user: "The predict for F3 maybe too difficult to model, if you think it
is unreasonable, you can pending it").** F3 as sketched below cannot be modelled credibly now:
- **The users' prices rest on private values the cases do not contain.** Each battery's price needs its owner's
  value of stored energy, lambda_j(S, t): a day-ahead optimisation per user over its own load, PV, tariff, export
  price, degradation and margin. An EV's price needs its owner's inconvenience cost. No data in the EDP/PVGIS cases
  calibrate any of these, so the results would follow invented values.
- **The rolling planner would have to forecast other users' future prices.** Those depend on each user's private
  lambda and future state; a DSO has no model of them, and whatever model F3 assumed would decide the hourly
  against rolling comparison.
- **EVs** need arrival, departure, energy and charger distributions that the cases do not have.

F1 and F2 (state-dependent quantities, flat prices) stand without F3. If F3 resumes, the reduced form is: the
hourly policy only (no price forecasting), prices from one published rule recorded before any run (the hour's 2.0TD
tariff price plus a flexibility fee, and a state term for the battery's remaining energy room), batteries only, and
EVs later as a separate element. The sketch below is kept as the design for that case.

Each user makes its own discrete menu {(dP_k, C_k)}, the zero offer included. dP_k is a change of net power held
over the hour, relative to the user's baseline. C_k is the total compensation requested for delivering it during
the hour. **C_k depends on the hour and on the user's own state, so two users can quote different prices for the
same adjustment in the same hour.**

- **Battery.** It has a marginal value of stored energy, lambda_j(S_j, t): what a kWh in the battery is expected to
  save it later that day. This is high before the evening peak with a low charge, and near the export price at noon
  with a full battery and PV surplus.
  - Up, charging dE more: C = (price of that energy in hour t: the tariff, or the export price forgone when the
    energy is surplus PV) - lambda_j dE + degradation + margin.
  - Down, discharging dE more: C = lambda_j dE - (the import avoided or export earned in hour t) + degradation +
    margin.
- **PV curtailment** (up, only with surplus being exported): C = the export revenue lost + margin.
- **EV** (only inside its plug-in window, with the energy needed by departure):
  - Down (delay charging): limited to the current charging power, and only while the remaining hours can still
    deliver the energy; C = inconvenience + the price difference between now and when the energy will be charged.
  - Up (charge earlier or more, while not full): C = the price difference.
  - A delay now moves the energy later. The EV's later baseline and menus carry it, and the meters see the rebound.
- **Values to be chosen and recorded before F3 runs:** the tariff (the cases' Spanish 2.0TD: valley, flat, peak),
  the export price, the margins, degradation, the EV share, arrival and departure, energy needed and charger power,
  and the currency conversion.
- **Comparison:** both policies under the same offer-generation rules, settlement as F1, matched external
  conditions, and diverging menus.

## 10. What stays fixed, and registration

- The frozen method and E7 as registered. F1 changes the world the method meets; F2's rolling policy changes the
  method (a second freeze if adopted).
- If a revised resource model is adopted for the paper's physical-delivery claim, it is registered separately (the
  model, the arms, the predictions) before its confirmation, and confirmed on fresh seeds never used (81-86 are
  development, 91-94 are E7's and its extension).
- F1's three defaults (the user, 2026-12-05):
  - each user builds its offers from its own forecast (same-hour means), with shortfalls logged;
  - no reserve beyond the physical limits;
  - the probing day starts from the charge the history left.
