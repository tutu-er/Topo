# RAND spend gate (D6) failure in P0S-2: diagnosis and revision candidates (task "rand", 2026-12-18)

> **Correction (2026-12-19, after an independent check of the raw pre-test rows; the text below is otherwise as written).**
> Section 4's N20 fallback counts were a counting error (the fallback was logged with the index of the best draw, not 20):
> no draw of 20 spent the hour's target in **82 of 288 RAND-H hours and 54 of 192 RAND-F hours** (A2p_0 13-15 of 24 per
> day, M2s_0 and M2p_0 4-8, M2p_1 0-2), not "0 of 288 and 2 of 192"; draw 1 was accepted with stop "target" in 116 and 85
> hours; the true mean draws used are 7.8 and 7.85, not 4.9 and 5.3. In those hours N20 buys the draw with the most CNY:
> a best-of-20 selection, not conditioning. The r_S values are unaffected. A in section 0: 484.3 (RAND-H) and 672.4
> (RAND-F), so that L = A + B - R closes. A registered N20 must log the draws used (20 in a fallback hour).


Scratch report: nothing here is registered or adopted. The notes repo, both code worktrees and the server were not
touched. Every number below comes from a file named next to it. No tree accuracy was measured: the pre-test stubs the
questions, so this report contains spend tables only and no MAST table.

## 0. Summary

* P0S-2's registered fill "repair" settled 3142.0 of the plans' 3295.1 CNY for RAND-H (153.1 unspent) and 3099.2 for
  RAND-F (196.0 unspent). EXC settled 3292.7 (2.4 unspent) in the same hours, under the same cap and homes limit
  (`runs_mirror/P0S_smoke2/logs/ratio_gate.log`).
* Every CNY lost is the carry left after the last plan hour. Over the day the loss obeys an exact identity,
  L = A + B - R (section 2.1).
  * RAND-H: A, the plan money not committed in its own hour, 484.3 CNY (cap-bound hours 254.7, homes-bound 229.3);
    B, money committed but not settled (delivery shortfall), 243.1; R, carry re-spent later, 574.3.
  * RAND-F: A 672.4 (cap-bound 404.2, homes-bound 267.9), B 239.2, R 715.6.
* Root cause: the composition of the random order.
  * M cases, cap-bound hours: 34% (RAND-H) and 39% (RAND-F) of the ordered kW were cheap up offers from microgrids
    with an empty battery. Those microgrids have no down offer, so the registered repair, which only moves a
    participant to one of its own offers, cannot change them.
  * A case: 12 random homes, mostly up offers and small deferrable-load downs, reach the 12-homes limit with money
    left.
  * EXC fills the same cap with down offers (88% of its kW in its 9 cap-bound hours).
* Why RAND-F loses more (+42.9 CNY; +51.7 of it in M2s_0). All four plans have K = 24, so RAND-F is a permutation of
  the same 24 amounts.
  * (a) The menus depend on the hour. The proposed day put its large amounts where few batteries are empty; RAND-F
    puts them anywhere. A in the large-amount M hours: 324.3 CNY against 208.2.
  * (b) The end of the day. In M2s_0, RAND-F's last two amounts (45.24 and 45.82) are at the cap's maximum
    (4.0 x 11.46 = 45.84 CNY), so the carry had no hour left to go to.
* The stub reproduces P0S-2's rows hour by hour, exactly: for all 8 "repair" days and all 8 "largest" days, committed
  and settled CNY differ by 0 in every hour and the stops agree in 24 of 24 hours. The medians come out at exactly
  0.927 (RAND-F) and 0.960 (RAND-H).
* Pre-test, stubbed questions, 4 cases. RAND-H has reps 1-3 (12 days), RAND-F reps 1-2 (8 days).
  * Swap repair (S): median r_S 1.000 / 1.000 (RAND-H / RAND-F). Days below 0.95: 0/12 and 1/8.
  * Best of 20 fills (N20): 1.000 / 0.999. Below 0.95: 2/12 and 1/8.
  * Paced fill + swap (PS): 1.000 / 0.998. Below 0.95: 0/12 and 1/8.
  * Registered "repair" over the same reps: 0.967 / 0.927. Below 0.95: 5/12 and 5/8.
  * Paced fill alone (P) failed: RAND-F rep-1 median 0.935.
* RAND-F's one low day (A2p_0 rep 2: S 0.878, N20 0.901) comes from its plan, not its fill. EXC on that plan reaches
  only 0.944, and the dearest order each hour 0.913. RAND-F put the plan's five largest amounts in hours 18-22.
* Recommendation (section 5): register N20 (best of K = 20 registered fills, the first that spends the target). It
  keeps every bought order a complete draw of the registered random fill. S is the alternative if the A tail must be
  tighter. Keep RAND-F's timing as registered and report its tail as measured.

## 1. Inputs and the stub's fidelity

* Rows: `the PC copy of ~/runs/P0S/smoke2 (runs_mirror/P0S_smoke2)/x5_RAND-H1_s81.jsonl`, `x5_RAND-F1_s81.jsonl`,
  `x5_EXC1_s81.jsonl`, `x5_RAND-H1L_s81.jsonl`, `x5_RAND-F1L_s81.jsonl`, plus the logs `ratio_gate.log` and
  `ratio_largest.log`.
* Plans: WG's P0S-1 days, `.../node_miqp/P0/x5_WG_bat_s81.jsonl` (settled basis). Starts:
  `.../node_miqp/P0/starts_WG_s81sub.jsonl`.
* Per-hour tables: `rows_hourly.txt`, from `diag_rows.py`, one line per plan hour. Columns: target, committed,
  settled, stop, cap kW and cap left, CNY left, ordered up and down (count and kW), CNY per kW, repairs, carry, and
  in M the most CNY at the cap.
* Loss identity: `rows_losses.txt`, from `diag_sum.py`.
* Pre-test script: `pretest.py`.
  * Questions stubbed as in `p0a_check/gate_fill.py`: `P.ask` returns T and a copy of it, and `saturated_sigma2` is
    computed once per case.
  * It follows day_replay's job: `settings_of` with D3 and arm VAL0, `dr.case` with the start's power factors,
    PTID_PENALTY=p2, PTID_ETA_HOURS=120, the battery world (households.WORLD "battery"), and `P.probe_day` from the
    start's tree at hour 120 of 144.
  * Plans come from `dr.plan_of(..., "settled")`. RAND-F uses `dr.plan_f`, and its plans equal the P0S-2 rows'
    `baseline.plan`.
  * Candidates live only in `rand_cand.py` and are installed by monkeypatching `probe_cert.fill_order`.
  * Check: `R0` (a line-by-line copy of fill_order) gives the same day as the registered code.
* Stub against the real rows, `stub_vs_real.txt`:
  * RAND-H and RAND-F, "repair" and "largest", 16 days: max |dC| = max |dS| = 0.00 and stops equal 24/24 in every
    day.
  * EXC: day r_S within 0.001 (stub 0.999/1.000/1.000/1.000 against real 0.998/1.000/1.000/0.999), but single
    hours differ by up to 24.3 CNY. Its MILP sees the stub's band rows only, so it can settle on another of several
    equally good orders.
  * So the stub reproduces P0S-2's RAND failure exactly: RAND-H 0.917 / 0.926 / 0.994 / 0.999 (median 0.960) and
    RAND-F 0.931 / 0.913 / 0.998 / 0.924 (median 0.927), in the order A2p_0 / M2p_0 / M2p_1 / M2s_0. The real
    questions' band never refused a RAND offer on these days.

## 2. Diagnosis (P0S-2's real rows)

### 2.1 The loss identity

With C_h committed, S_h settled and plan_h the hour's amount:

    L = plan - settled = A + B - R

* A = sum_h max(0, plan_h - C_h), split by the hour's stop (the plan money the hour did not commit).
* B = sum_h (C_h - S_h), the delivery shortfall.
* R = sum_h max(0, C_h - plan_h), the carry re-spent.

The identity checks to 0.00 on every day (`rows_losses.txt`, column chk). L also equals the last plan hour's
carry_out.

| rule (fill) | case | L | A cap | A homes | A target | B delivery | R re-spent | last hour: commit gap + delivery gap |
|---|---|---|---|---|---|---|---|---|
| RAND-H (repair) | A2p_0 | 94.4 | 0.0 | 229.3 | 0.0 | 129.9 | 264.7 | 92.3 + 2.1 |
| RAND-H (repair) | M2p_0 | 53.5 | 94.7 | 0.0 | 0.2 | 64.8 | 106.1 | 53.5 + 0.0 |
| RAND-H (repair) | M2p_1 | 4.6 | 77.4 | 0.0 | 0.1 | 22.5 | 95.3 | 4.6 + 0.0 |
| RAND-H (repair) | M2s_0 | 0.7 | 82.6 | 0.0 | 0.1 | 26.0 | 108.1 | 0.7 + 0.0 |
| **RAND-H total** | | **153.1** | 254.7 | 229.3 | 0.4 | 243.1 | 574.3 | |
| RAND-F (repair) | A2p_0 | 79.0 | 2.6 | 267.9 | 0.0 | 139.2 | 330.7 | 73.6 + 5.4 |
| RAND-F (repair) | M2p_0 | 62.8 | 146.3 | 0.0 | 0.2 | 42.7 | 126.3 | 62.8 + 0.0 |
| RAND-F (repair) | M2p_1 | 1.7 | 109.1 | 0.0 | 0.0 | 16.0 | 123.4 | 1.5 + 0.2 |
| RAND-F (repair) | M2s_0 | 52.4 | 146.2 | 0.0 | 0.0 | 41.3 | 135.2 | 51.6 + 0.8 |
| **RAND-F total** | | **196.0** | 404.2 | 267.9 | 0.2 | 239.2 | 715.6 | |
| **EXC total** | 4 cases | **2.4** | 0.9 | 20.7 | 0.1 | 94.1 | 113.3 | |
| RAND-H (largest) total | | 492.4 | 535.6 | 283.5 | 0.1 | 168.8 | 495.6 | |
| RAND-F (largest) total | | 477.8 | 568.4 | 315.0 | 0.3 | 166.8 | 572.7 | |

Reading the table:

* **Cap-bound hours (M), plan money not committed.** 254.7 CNY (RAND-H) and 404.2 (RAND-F), against EXC's 0.9.
  ratio_gate's "1038.1 / 1144.0 CNY left in cap-bound hours" sums T - C over cap-bound hours. That counts carried
  money again in every hour it passes through, so it is not a loss.
* **Homes-bound hours (A2p_0), plan money not committed.** 229.3 / 267.9, against EXC's 20.7.
* **Delivery shortfall, settled < committed.** 243.1 / 239.2 CNY, against EXC's 94.1.
  * In M, most of it is down orders on batteries that empty within the hour. Example: M2p_0 RAND-H hour 14 committed
    41.85 and settled 23.22. The forecast-held range was too large: meters 31, 68 and 11 reversed in the last
    quarter-hours.
  * In A, it is deferrable loads whose deferral is capped by the actual load.
  * RAND has 2.6x EXC's shortfall, probably because its uniform draw orders many deferrable loads and low-charge
    batteries (not separated per participant type here).
* **The carry.** It moves A and B forward, and later hours re-spend R = 574.3 / 715.6. What stays unspent is
  determined by the last plan hour: L is that hour's commit gap with the carried money (cap or homes bound) plus its
  own delivery gap. The delivery part of the last hour is only 2.1 CNY (RAND-H) and 6.4 (RAND-F) over the 4 days.

### 2.2 Mechanism in M: empty batteries' up offers take the cap

Prices are flat: 1.2 CNY per kWh up, 4.0 down (`switches.world.prices`). So an hour at cap c kW can commit at most
4.0 c CNY, with every kW down.

* **The proposed day's orders.** WG's day fills the cap in every hour; its amounts lie between 1.2 c and 4.0 c. In
  M2s_0, hours 11-18 are each 45.8 CNY = 4.0 x 11.456 kW, all down (`x5_WG_bat_s81.jsonl`, hourly `order` and
  `delivery.settled`).
* **Down range is always available.** The 12 largest down ranges summed at least 33.5 kW in every M hour of the RAND
  and EXC rows, against caps of 11.46 to 13.77 kW. So all-down at the cap was available every hour, before the band
  and block sizes.
* **RAND's fill.** It draws participants uniformly. A third to a half of the microgrids have an empty battery at
  night and in the morning: the per-hour empty share in RAND-H M2p_0 runs from 0.45 to 0.63 in hours 0-10 and
  20-23, and from 0.11 to 0.29 in hours 11-18. Those microgrids offer up only: 3-5 kW at 1.2 CNY per kWh.
  * In RAND-H's 44 cap-bound M hours, the ordered kW split as follows: 34% up from empty batteries, 10% other up, 56%
    down. In RAND-F's 49 cap-bound M hours: 39% / 12% / 49%. In EXC's 9 cap-bound hours: 3% / 8% / 88%.
* **Example, M2p_0 RAND-H hour 9.**
  * Target 63.74. Meters 29, 31 and 42 (empty, down range 0) were ordered up for 13.25 kW, plus 0.49 kW down.
  * Committed 17.9 CNY. Stop "cap", 45.87 CNY left, 0.03 kW of cap left, repairs 0.
  * EXC in the same hour committed 54.5 = 13.55 kW down plus 0.22 kW up. WG committed 54.5 = 13.62 kW down.
* **Why the registered repair cannot fix it.** It moves a participant only to its own dearer offer, and these
  participants have none. Plan hours stopping at the cap (all 4 cases, 96 hours): 64 (RAND-H) and 66 (RAND-F) under
  "largest" (no repair); 44 and 51 with the repair (`ratio_gate.log`, `ratio_largest.log`).

### 2.3 Mechanism in A: 12 random homes

A2p_0 is homes-bound in 22 of 24 hours.

* **Example, RAND-H hour 19.** Target 148.0. Ordered: 8 up for 10.54 kW and 4 down for 0.77 kW. Committed 28.0,
  settled 21.7.
* **EXC in the same hour.** Target 81.1. Ordered: 5 up for 2.78 kW and 7 down for 10.78 kW. Committed 81.1.
* **Why.** Deferrable loads can defer at most a quarter of the forecast demand, so their down offers are small.
  Battery homes' down offers depend on their charge. A uniform draw of 12 homes, each taking its largest offer in a
  random direction, rarely reaches the money. Again the registered repair cannot replace a participant.

### 2.4 RAND-F against RAND-H

All four plans have 24 order hours (`baseline.plan_hours` 24), so RAND-F draws all 24 hours. It is a random
permutation of the same amounts, and there is no hour after the last drawn hour.

* **Extra loss by case.** +42.9 CNY in total: M2s_0 +51.7, M2p_0 +9.3, A2p_0 -15.4, M2p_1 -2.9.
* **(a) Menus depend on the hour; prices do not (flat in M).** The proposed day places its large amounts (at least
  0.75 x 4.0 cap) in hours with few empty batteries. RAND-F places them at random.

  | case | empty share in large-amount hours / other hours | A (plan - C)+ in those hours |
  |---|---|---|
  | M2s_0 | RAND-H 0.145 / 0.303; RAND-F 0.212 / 0.223 | 76.2 against 143.9 |
  | M2p_0 | RAND-H 0.355; RAND-F 0.454 | 60.0 against 84.1 |
  | M2p_1 | RAND-H 0.163; RAND-F 0.217 | 72.0 against 96.3 |

  Over the M cases that is 208.2 against 324.3 CNY of commit shortfall in the large-amount hours (computed from the
  delivery logs' `offered_down`; script output in this session).
* **(b) The carry after the last drawn hour.**
  * In M2s_0, RAND-F's last two amounts are 45.24 and 45.82. The most any order can commit at the cap is
    4.0 x 11.46 = 45.84, so there is no headroom left after hour 21 (0.6 CNY). The 15.1 CNY carried into hour 22,
    plus those hours' own shortfalls, could not be spent: L = 52.4.
  * RAND-H's last five hours carry the proposed day's 13.7 CNY amounts (1.2 x cap, all up), with 32.1 CNY of
    headroom each. They re-spent 70.6 CNY of carry in hours 19-22: carry_in 71.55 at hour 19, 0.91 at hour 23
    (`rows_hourly.txt`).
* **(c) The A case.** Prices depend on state, and the homes' batteries deplete. RAND-F's rep-1 plan happened to cost
  less than RAND-H's there (-15.4).

### 2.5 How EXC spends the same targets

EXC's first MILP fills the cap to within 1 W of the largest sum |u|; the second takes the most CNY within T_h. In a
cap-bound hour that is the dearest fill of the cap: down offers from charged batteries in M, and the 12 homes with the
largest offers in A.

* Its order stops at the target in 62 of 96 plan hours, is cap-bound in 9 with 6.0 CNY left in them, and is
  homes-bound in 25 (`ratio_gate.log`).
* Its delivery shortfall, 94.1 CNY, is re-spent in later hours (R 113.3), because it can spend more than plan_h in
  almost every hour.
* So the targets are feasible in the same hours under the same limits. The gap is RAND's composition, not the plans.

## 3. Revision candidates (registrable texts)

None of these changes the plan, the carry rule, the limits, RAND-F's hour draw or the streams' seeds; each only
changes how the hour's order is filled. All three stay question-agnostic and keep topology out of the objective: the
band is the shared safety limit. None is an optimiser in EXC's sense, because none maximises sum |u| or CNY globally.
No exact step is replaced, since RAND is a labelled baseline.

**C1. Swap repair (S).**
* Rule: "RAND-H and RAND-F: the fill and the spend repair as registered. When neither changes the order, the swap
  repair runs.
  * One participant is drawn uniformly from the ordered participants that have an improving swap.
  * Then a participant not ordered is drawn uniformly from those with an offer that, in place of the drawn
    participant's offer, keeps the order within T_h, the power cap, 12 homes, the transformer and every tree's band,
    and raises the committed CNY.
  * The newcomer takes its dearest such offer (then the largest |u|), and the drawn participant leaves the order.
  * The fill and the spend repair then run again, and so on until no fill, repair or swap changes the order. Each
    step adds a participant or raises the committed CNY, so it ends.
  * The draws continue the hour's registered stream. Logged per hour: swaps, and the number of first-draw
    participants still ordered."
* What it changes:
  * Who is ordered is the random draw, then moved by random improving swaps. In the pre-test, swaps ran in 264 of
    288 (RAND-H) and 178 of 192 (RAND-F) hours; 0.66 and 0.65 of the first draw's participants stayed
    (`pt_more.txt`).
  * The set leans to participants with dear offers: charged batteries' down offers in M, battery homes in A.
  * The direction mix leans down: per day 73 up / 115 down orders, against 77 / 97 for "repair".
  * The same money buys fewer kWh: 264 ordered kWh per day, against 274 ("repair"), 299 (the proposed day) and 303
    (EXC). RAND reaches T_h with dear offers.
  * It is a local spend search, like the registered repair, which it extends from one's own offers to swaps between
    participants.

**C2. Best of K registered fills (N20).**
* Rule: "RAND-H and RAND-F: in each plan hour the registered fill (the draws and the spend repair) runs up to K = 20
  times on the hour's stream; draw k continues the stream after draw k - 1.
  * The first order whose stop is 'target' is bought. That is, it spent T_h to the menu's grain: no offer of a
    participant not ordered fits the CNY left.
  * If none of the 20 does, the order with the most committed CNY is bought (the first such).
  * Logged: the draws used."
* What it changes:
  * Every bought order is one complete draw of the registered fill: uniform participants, uniform first direction,
    largest offer, own-offer repair. Nothing moves away from a drawn order.
  * RAND becomes "the registered random fill conditioned on spending the hour's target". This is exact rejection
    sampling whenever one of the 20 draws succeeds, and the best of 20 by CNY otherwise: 0 of 288 RAND-H hours and 2
    of 192 RAND-F hours.
  * Draw 1 was accepted in 119 of 288 and 86 of 192 hours. Mean draws used: 4.9 and 5.3.
  * The conditioning selects spend-capable compositions, so it shifts the composition the same way as S, but by
    selection: per day 70 up / 97 down orders, 260 ordered kWh.
  * Cost: up to 20 fill evaluations per hour, about 5-7 s per stubbed day and negligible beside the day's
    question builds.

**C3. Paced fill + swap repair (PS).**
* Rule: C1, plus in the fill an offer is eligible only if, after it, the CNY still to spend is within an upper bound
  on what the participants not yet ordered could add. The bound is the smaller of:
  * the most CNY per kW among their offers times the power cap left;
  * the sum of the (homes left) largest single-offer CNY among them.
  When no offer passes, the fill draws among all eligible offers as registered.
* What it changes: C1's changes, plus the first direction is no longer uniform when the target is tight: cheap up
  offers become ineligible while they would make T_h unreachable. First draw kept: 0.71 / 0.70. Orders per day:
  71 up / 111 down.

**Tested and rejected: P (the paced fill alone, with the registered repair).** It does not reach the gate:
RAND-F rep-1 median 0.935; A2p_0 0.848 (RAND-H) and 0.787 (RAND-F rep 2). A probable reason, not checked: its bound
ignores the band, delivery and the cap's grain, and in A it steers the fill into large offers that use up the cap
early.

**Considered and not proposed:**
* *A carry rule for the unspent after the last drawn hour.* K = 24 in all four plans, so there is no later hour, and
  the rule would change nothing here. It would also make RAND buy outside the plan hours.
* *A RAND-F hour draw that cannot put an amount where the dearest feasible order cannot spend it.*
  * In M the dearest order at the cap can commit 4.0 x cap in every hour (the down ranges exceed the cap every hour,
    section 2.2), so the rule would not bind.
  * In A, single amounts are spendable: EXC on RAND-F rep 2's plan commits 103.4 of 105.6 at hour 19. The tail comes
    from a run of large amounts depleting the homes (section 4.3), not from one misplaced amount.

## 4. Pre-test results (questions stubbed)

Files: `pt_rep1.jsonl` / `pt_rep1.log` (rep 1), `pt_rep23.jsonl` / `pt_rep23.log` (N20 rep 1, RAND-H reps 2-3, RAND-F
rep 2), `pt_excf.jsonl` and `pt_maxc.jsonl` (diagnostics). Tables are in `pt_all_table.md` and `pt_compact.md`, with
per day r_S, r_C, unspent, plan hours by stop and up/down orders. Totals are in `pt_more.txt`. r_S is settled over the
proposed day's settled CNY; r_C uses committed CNY in the same way.

### 4.1 r_S per case (rep 1, then reps 2-3)

| rule | fill | rep | A2p_0 | M2p_0 | M2p_1 | M2s_0 | median |
|---|---|---|---|---|---|---|---|
| RAND-H | repair (registered) | 1 | 0.917 | 0.926 | 0.994 | 0.999 | 0.960 |
| RAND-H | repair | 2 / 3 | 0.883 / 0.851 | 0.962 / 0.911 | 1.000 / 0.973 | 0.999 / 1.000 | |
| RAND-H | S | 1 | 0.975 | 1.000 | 0.998 | 1.000 | 0.999 |
| RAND-H | S | 2 / 3 | 0.952 / 0.951 | 0.999 / 1.000 | 1.000 / 1.000 | 1.000 / 1.000 | |
| RAND-H | N20 | 1 | 0.962 | 1.000 | 1.000 | 1.000 | 1.000 |
| RAND-H | N20 | 2 / 3 | 0.947 / 0.946 | 0.999 / 0.998 | 1.000 / 1.000 | 0.999 / 1.000 | |
| RAND-H | PS | 1 | 0.958 | 1.000 | 0.999 | 1.000 | 1.000 |
| RAND-H | PS | 2 / 3 | 0.962 / 0.967 | 1.000 / 0.998 | 1.000 / 0.999 | 1.000 / 1.000 | |
| RAND-H | P | 1 / 2 / 3 | 0.848 / 0.890 / 0.900 | 0.998 / 0.999 / 0.902 | 0.999 / 1.000 / 1.000 | 1.000 / 0.999 / 1.000 | 0.999 (rep 1) |
| RAND-F | repair (registered) | 1 | 0.931 | 0.913 | 0.998 | 0.924 | 0.927 |
| RAND-F | repair | 2 | 0.821 | 0.920 | 1.000 | 0.999 | |
| RAND-F | S | 1 | 1.000 | 1.000 | 1.000 | 0.989 | 1.000 |
| RAND-F | S | 2 | 0.878 | 1.000 | 1.000 | 1.000 | |
| RAND-F | N20 | 1 | 0.999 | 0.987 | 1.000 | 0.991 | 0.995 |
| RAND-F | N20 | 2 | 0.901 | 1.000 | 1.000 | 1.000 | |
| RAND-F | PS | 1 | 0.998 | 0.996 | 0.998 | 0.991 | 0.997 |
| RAND-F | PS | 2 | 0.877 | 1.000 | 1.000 | 1.000 | |
| RAND-F | P | 1 / 2 | 0.917 / 0.787 | 0.904 / 1.000 | 1.000 / 1.000 | 0.953 / 1.000 | 0.935 (rep 1) |
| EXC | - | 1 | 0.999 | 1.000 | 1.000 | 1.000 | 1.000 |

### 4.2 Over all case-repetition days

| rule | fill | days | median r_S | quartiles | min | below 0.95 | r_C median (min-max) | unspent per day | orders up/down | plan hours by stop |
|---|---|---|---|---|---|---|---|---|---|---|
| RAND-H | repair | 12 | 0.967 | 0.915-0.999 | 0.851 | 5/12 | 0.974 (0.908-1.033) | 47.5 | 925/1164 | cap 136, homes 67, target 85 |
| RAND-H | S | 12 | 1.000 | 0.992-1.000 | 0.951 | 0/12 | 1.007 (0.983-1.049) | 11.8 | 878/1384 | cap 28, homes 78, target 182 |
| RAND-H | N20 | 12 | 1.000 | 0.989-1.000 | 0.946 | 2/12 | 1.005 (0.975-1.057) | 14.1 | 837/1169 | cap 39, homes 43, target 206 |
| RAND-H | PS | 12 | 1.000 | 0.990-1.000 | 0.958 | 0/12 | 1.017 (0.984-1.060) | 11.0 | 851/1333 | cap 21, homes 75, target 192 |
| RAND-H | P | 12 | 0.999 | 0.901-1.000 | 0.848 | 4/12 | 1.002 (0.887-1.052) | 40.5 | 928/1163 | cap 69, homes 64, target 155 |
| RAND-F | repair | 8 | 0.927 | 0.918-0.998 | 0.821 | 5/8 | 0.980 (0.855-1.025) | 57.4 | 634/761 | cap 92, homes 39, target 61 |
| RAND-F | S | 8 | 1.000 | 0.997-1.000 | 0.878 | 1/8 | 1.014 (0.925-1.082) | 18.4 | 590/951 | cap 18, homes 60, target 114 |
| RAND-F | N20 | 8 | 0.999 | 0.990-1.000 | 0.901 | 1/8 | 1.011 (0.928-1.037) | 16.4 | 558/792 | cap 24, homes 30, target 138 |
| RAND-F | PS | 8 | 0.998 | 0.995-1.000 | 0.877 | 1/8 | 1.023 (0.928-1.063) | 19.0 | 541/884 | cap 16, homes 42, target 134 |
| RAND-F | P | 8 | 0.976 | 0.914-1.000 | 0.787 | 3/8 | 0.991 (0.819-1.033) | 54.9 | 615/795 | cap 42, homes 39, target 111 |

The loss identity over the candidates' days (`pt_more.txt`, CNY):

| rule (fill), days | L | A (cap + homes + target) | B | R |
|---|---|---|---|---|
| RAND-H (repair), 12 | 569.7 | 1351.2 (cap 767.3, homes 583.2) | 686.9 | 1468.4 |
| RAND-H (S), 12 | 141.1 | 324.6 (cap 16.9, homes 305.5) | 638.0 | 821.5 |
| RAND-H (N20), 12 | 169.1 | 430.0 (cap 49.4, homes 376.4) | 614.0 | 874.9 |
| RAND-F (repair), 8 | 458.9 | 1192.4 | 454.5 | 1187.9 |
| RAND-F (S), 8 | 147.3 | 174.1 | 520.6 | 547.4 |
| RAND-F (N20), 8 | 130.9 | 312.2 | 424.4 | 605.7 |

S and N20 remove nearly all of the cap-bound shortfall in M. What remains is almost entirely A2p_0: homes-bound
hours plus the delivery shortfall.

### 4.3 RAND-F's tail comes from its plan (diagnostics, never rules)

* **EXC-F** is EXC's order on RAND-F's plan. Rep 1: 1.000 / 1.000 / 1.000 / 0.999. Rep 2: 0.944 / 1.000 / 1.000 /
  1.000 (case order A2p_0 / M2p_0 / M2p_1 / M2s_0, `pt_excf.log`).
* **MAXC-F** is the most CNY each hour within the target and every limit, built in memory from exc_order's source with
  the first objective replaced (`rand_cand.maxc_install`). Rep 2, A2p_0: 0.913 (`pt_maxc.log`).
* **MAXC on RAND-H's plan.** It spends less than EXC in A (A2p_0 0.965 against 0.999). The dearest A offers are large
  deferrable-load downs that deliver short (MAXC's B 237.0 against EXC's 97.3 over 4 days), so "spend the most"
  is not "settle the most" in A.
* **What happens in RAND-F rep 2 of A2p_0.** It puts 78.2, 104.0, 81.7, 69.6 and 71.9 CNY in hours 18-22: the
  plan's five largest amounts, back to back.
  * EXC-F commits 78.3 and 103.4 in hours 18-19, with 12 homes and 13.56 kW down at hour 19.
  * From hour 20 the homes' batteries are drained. EXC-F commits only 55.4, 75.3, 67.8 and 52.7 at the cap, and the
    carry has no later hour: L = 64.0.
  * No fill can close this. It is part of what random timing does in a stateful world.

## 5. Recommendation

* **Register C2 (N20) as RAND's fill for RAND-H and RAND-F, with S (C1) as the stated alternative.**
  * Both pass the D6 gate on the stub with a wide margin: medians 1.000 / 0.999 (N20) and 1.000 / 1.000 (S),
    against the registered 0.967 / 0.927 over the same reps.
  * N20 changes RAND's meaning least, since every bought order is an unmodified draw of the registered random fill.
    The rule only conditions on spending the hour's target, which is exactly what D6 asks of a spend-filling
    procedure.
  * S is a local search that replaces a third of the drawn participants. It is slightly tighter on the A tail
    (RAND-H A2p_0 0.951-0.975 against 0.946-0.962), but it moves RAND further from "random".
  * PS adds a second change for no gain, and P fails.
* **Keep RAND-F's timing as registered.** Report its full distribution and the share below 0.95. If a reference for
  the tail is wanted, EXC on RAND-F's plan shows what is spendable. That would be an extra labelled diagnostic, not
  a new arm, and should only be added if the user wants it.
* **For the registration text:**
  * K = 20.
  * The acceptance test is order_limit's stop "target".
  * The fallback is the most committed CNY among the K draws.
  * The draws continue the hour's stream.
  * Log the draws used per hour.
  * Report up/down per rule. Under N20 the directions lean down as with the repair (per day 70 up / 97 down orders).
  * State that equal money buys about 13% fewer ordered kWh than the proposed day (260 against 299 per day), because
    RAND reaches the target with dearer offers.
* **Before any P1 row:** re-run the smoke gate on the server with the revised fill. The stub predicts rep-1 medians of
  1.000 (RAND-H) and 0.995 (RAND-F) for N20, and 0.999 / 1.000 for S.

## 6. Caveats

* Only seed 81's 4 cases with 1 A case. The A tail rests on A2p_0 alone. More A cases on seeds 82-86 would show
  whether N20's 0.946-0.947 days, or S's 0.951, are typical.
* The questions are stubbed. The registered fills reproduced the real rows exactly, but candidate orders (more large
  down offers) could meet the real questions' band where the stub's band does not; this is unchecked. EXC's hours
  differ under the stub.
* RAND-F was run on 2 reps (registered: 2) and RAND-H on 3 of 5.
* Timings in the logs include each case's one-off sigma^2 estimate.

## 7. Files (the pre-test's working folder on the PC, not in the repository)

diag_rows.py, rows_hourly.txt, rows_summary.json, diag_sum.py, rows_losses.txt, rand_cand.py, pretest.py,
pt_rep1.jsonl, pt_rep1.log, pt_rep23.jsonl, pt_rep23.log, pt_excf.jsonl, pt_excf.log, pt_maxc.jsonl, pt_maxc.log
(the empty first attempt of MAXC was deleted and rerun), pt_table.py, pt_all_table.md, pt_rep1_table.md,
pt_compact.md, pt_more.py, pt_more.txt, stub_vs_real.py, stub_vs_real.txt, pt_test.jsonl (first timing check).
