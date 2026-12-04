# Probing's coefficients: the full view (2026-12-04)

The user asked for the full view of the coefficients in probing. Below is every number that the default probing day uses
(`ptid/runs/probe_cert.py` with `ptid/method/probe.py`, `probe_order_exact.py` and the score; 7 + 1, PHI + KAPPA_HALF,
`--budget 12,2000,30000,20000`), listed by the part of the day that uses it.

Kinds:
- **score**: Algorithm 1's registered score; probing uses the same one.
- **Alg 1**: Algorithm 1's settings (X240) for the runs inside probing.
- **case**: the world being probed (the market, the grid and the customers).
- **derived**: follows from the model, with no choice.
- **chosen**: set by hand in probing.
- **solver**: limits on run time.

"Binds" counts are from the 16 logged default days (`e4_x7P.jsonl`).

## 0. The score (the same as Algorithm 1's)

| coefficient | value | what it does | kind | needed? |
| --- | --- | --- | --- | --- |
| p_s | 1 or 2 per feeder | parameters per line in the price | measured: 2 when more than half the meters' Q moves apart from P by more than 2 sqrt(2) x the meter class 0.005 | yes (section 8 of false_leader_check.md) |
| N | hours x meters | BIC's sample size | data | yes |
| lambda | 1.96 | structural prior, lowers each line's price | score: ln(1/rho), rho = 0.141 on 84 real feeders | registered |
| line price | (1/2) p_s ln N - lambda: 2.64-2.82 (p_s = 1), 7.25-7.60 (p_s = 2) | H = RSS/2 + price x lines | derived | - |
| BOUND | 1 pu (0.8 ohm) | upper bound of every r and x in the fit (r, x the lines' impedances; the drop is 2 P r + 2 Q x) | score | registered (written 2 in the code's doubled units until 2026-12-04) |
| GATE | 1% | the unmetered load is modelled when its mean is at least 1% of the metered | score | registered |
| sigma^2 | per day | noise variance (saturated model) | derived | - |
| m | 4.6 = ln 100 | every decision: one tree is preferred when it scores better by m (odds 100 : 1) | score (Algorithm 1's margin) | yes: the one decision level |

## 1. Algorithm 1 inside probing (start of the ladder, polish, end of each day)

| coefficient | value | what it does | kind | needed? |
| --- | --- | --- | --- | --- |
| K | 9 | nodes with more children are searched by the node MIQP | Alg 1 | Algorithm 1's |
| gamma | 0.5 | wide-node price gamma ln(2^c - c - 2) at nodes of c > K children, during the search | Alg 1 (X240) | Algorithm 1 needs it; probing's questions do not use it |
| decided step | m | a line is kept only if removing it costs m | Alg 1 | yes |
| time limits | X240's (node MIQP 240 s) | | solver | |
| end of the day | m | Algorithm 1's tree replaces the leader only when it is better by m (KEEP_MARGIN) | m | |

## 2. Questions (step 1)

| coefficient | value | what it does | kind | needed? |
| --- | --- | --- | --- | --- |
| Z_DAY | 1.64 (95%) | sets the two rows below | chosen | **no**: "answered" = gap >= m and pi_R >= 95%; it holds 0.9% (p_s = 1) and 0.1% (p_s = 2) of the orders' value (section 9) |
| admission | m + Z_DAY^2 / 2 = 5.94 | a one-edit rival within this of T becomes a question | m and Z_DAY | m alone without Z_DAY |
| need | m + max(0, 1.64 sqrt(2E) - E), at most 5.94 | a question is answered when its gap reaches it | m and Z_DAY | m alone without Z_DAY |
| one-edit rivals | a meter moved across a line, a line removed, a child in or out, the node MIQP's other union at a cabinet line, the load's place | the question set | structure (no number) | |
| additions | unions of 2-4 single-meter children with a flexible meter among them | "add" questions | chosen | yes on p_s = 2 (M1_0's 37-39); weight 0 on p_s = 1 under section 9's rule 3 |
| NEW_LINE_KIDS | 5 | "new" questions (the node MIQP's best new line) at nodes of 5 or more children | chosen | could be every node where a new line fits (3 or more children); to test |
| CLIMB | 10 | step 1 moves to a better rival at most this many times | solver cap | |
| STEADY | m | questions are rebuilt only when the leader beats T by m | m | |

## 3. The evidence model (eq. 13)

| coefficient | value | what it does | kind | needed? |
| --- | --- | --- | --- | --- |
| e, its noise | e = q/2, sd sqrt(2e) | an hour's expected gap change and its spread | derived | |
| Sigma | sigma^2 I + (1/2) cov_lead + (1/2) cov_rival | adds the fitted parameters' uncertainty to q | eq. 13's form | |
| forecast | the mean of the same hour over all data so far | the hour's flows for the prediction | chosen (no number) | |
| ORDER_TAN | tan(acos 0.95) | orders draw Q at the loads' power factor | case | |
| RB_MAX | 0.025 pu (0.02 ohm) | a line's r + x tan(phi) in predictions, at most | chosen guard: a line the data cannot fix sits at the bound 1 pu | yes, while such lines exist; **but it also cuts the real laterals (0.03-0.05 ohm), about 2.3 times: proposed 0.1 pu (section 11 of false_leader_check.md)** |
| SAMPLE_HOURS | 3, 9, 13, 19, 21 | the hours that estimate each question's passive rate and order rate | chosen (to save time) | all 24 hours would remove it, at about 5 times the order-rate solves |
| day | 24 hours | | case | |

## 4. Calibration (step 3b, kappa)

| coefficient | value | what it does | kind | needed? |
| --- | --- | --- | --- | --- |
| prior | N(1, 1) on [0, 2] | kappa = 1 with no data | chosen | to test for removal, with kappa itself (section 9) |
| KAPPA_MIN | 0.25 | floor | chosen | same |
| p0 | 1/2 (KAPPA_HALF) | the rival's chance when the sums start | chosen (the user's default) | same |
| restart | at every leader change | | rule | |
| sqrt(kappa) | the rival's prediction moved toward the leader's | so that q scales by kappa | derived | |

## 5. Weights (eq. 15)

w_R = a_R 2 p_R max(0, phi_R - pi_R) / n x m / max(delta_R, 0.1)

| coefficient | value | what it does | kind | needed? |
| --- | --- | --- | --- | --- |
| a_R | 1 | meters a question would correct | the user's choice (A_R = "one") | |
| 2 p_R | p_R = 1/(1 + e^gap) | twice the chance the leader is wrong (a tie counts 1) | derived | |
| pi_R, phi_R | P(gap + N(E, 2E) >= m), E passive or with R's best order | the chance R is decided for the leader by the day's end | derived (m) | |
| m / delta_R | | a settled question is worth m V_R / n whatever its delta_R | chosen form | |
| 0.1 | floor on delta_R | guard against delta_R -> 0 | chosen guard | binds in 217 of 13,774 weighed question-hours (1.6%) |
| 1/n | | per meter | scaling | |

## 6. The order (eq. 15)

| coefficient | value | what it does | kind | needed? |
| --- | --- | --- | --- | --- |
| value | 20,000 CNY per resolved question | psi = value / m = 4,348 CNY per unit of H: how much evidence is worth | chosen economic setting (the earlier study used 2,000) | sets how much the day spends |
| price_up, price_down | 1.2 and 4.0 CNY per kWh | an order's cost | case | |
| homes | 12 per order | | case (budget) | |
| CNY caps | 2,000 per hour, 30,000 per day | | case (budget) | do not bind (about 15 CNY an hour is spent) |
| AGG_SHARE | 0.25 of the customers' mean demand | the hour's power cap | chosen: orders of 40-200% made the linear model misfit | yes: the model's range |
| participants | A, N: 40% of homes, 3 kW up and down; M: each microgrid's battery power (3-6 kW) | the room each meter offers | case | |
| band | 0.96-1.035 pu, with z = 2.33 sigma_V of margin | every tree's predicted voltages stay inside | case, and z chosen (99%) | yes: safety |
| transformer | 1 base power (200 kVA) | | case | |
| offer sizes | 4 (1/4 ... 4/4 of each meter's feasible range), up or down, one per meter | the order menu | chosen | |
| ORDER_GAP, ORDER_SECONDS | 1%, 20 s | the order MIQP's stop | solver | |
| shortlist | 6 customers | the MIQP's start | solver | |

## 7. Off in the default day

Kept for E4b's arms and replays; they can be removed once E4b ends:
- **Devices:** DEVICES = 0, with DEVICE_UP_KW 2.3, DEVICE_DOWN_KW 0.8, DEVICE_CNY 500, and day_enough's 1.64.
- **Weight options not in use:**
  - ROOT 2 and CABINET_SCALE 10 (used only when A_R is not "one");
  - PASSIVE_HOURS 168 (PI = "week");
  - KAPPA = "leader";
  - WEIGHTS "stakes" and "context".
- **Benchmark only:** OA_GAP, OA_ROUNDS, OA_SECONDS.
- **ProbeSettings fields not used here:**
  - variant;
  - cap_hour 20 and cap_day 100 (the budget replaces them);
  - kappa_A 1.2 and sigma_v (the earlier day's trust gate).
- **Log only:** AIM_LOG.

## Summary

- **Probing's own chosen numbers in the default day (14):**
  - Z_DAY 1.64;
  - the additions' 2-4 homes with a flexible meter;
  - NEW_LINE_KIDS 5;
  - SAMPLE_HOURS;
  - RB_MAX 0.025 (to raise to 0.1, section 11);
  - kappa's prior N(1, 1), KAPPA_MIN 0.25 and p0 1/2;
  - the m / delta form and its 0.1 floor;
  - AGG_SHARE 0.25;
  - the band's z 2.33;
  - the 4 offer sizes;
  - the value of 20,000 CNY.

  CLIMB 10 is a cap. Everything else is the score, Algorithm 1, the case, derived, or a solver limit.
- **Three confidence levels:** m = ln 100 (odds 100 : 1, about 1%), z = 2.33 (1%) and Z_DAY = 1.64 (5%). The first two
  agree. Z_DAY is the odd one, and section 9 removes it.
- **Update (section 10 of `false_leader_check.md`):**
  - E4b's A2-K: without kappa, the same 16 end trees for 12% more spend.
  - The user's r_min idea replaces the cap rule: one physical number instead of a special rule.
- **Reductions to test, one at a time** (proposals, not adopted):
  1. Z_DAY out (section 9, with P1 and the cap rule).
  2. kappa out, which removes its prior, its floor and p0, once the cap rule takes the capped questions away.
  3. "new" questions at every node where a line fits, instead of NEW_LINE_KIDS 5.
  4. All 24 hours instead of SAMPLE_HOURS (a cost in time only).
- **Kept as they are:**
  - the score;
  - m;
  - Algorithm 1's settings;
  - the case's settings;
  - AGG_SHARE and the band's z (the model's range and safety); RB_MAX too, at a value above every real cable.
  - the offer sizes;
  - the solver limits.
