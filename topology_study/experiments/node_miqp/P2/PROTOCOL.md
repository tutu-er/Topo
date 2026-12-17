# P2 study: registered protocol (written before any identification row)

The user (2026-12-17, via the "Server status and coordination" session): develop and test the information-based line
penalty P2 with arm D as the common framework; register protocol, predictions and acceptance criteria before
generating results; prefer the simplest theoretically defensible penalty that preserves identification accuracy and
reliability (pure BIC if comparable); adopt P2 only if theory and measured benefit justify it; keep the current method
unchanged outside the experimental arms; no freeze, no seeds 93-94 before review.

Theory: `DERIVATION.md`. Code: branch `exp/p2_penalty_20261217` (from dc8faa7 = phase S's code: VAL0 with the P0
fixes, `Settings.reselect_every`, `leader_fixed.py --dual`); every new setting is off by default, so with no
environment variable the code is dc8faa7's, bit for bit (`PTID_PENALTY` unset = "orig", whose α keeps the old
expression).

## 1. Arms (only the base line price β changes)

| Arm | β per line (H units) | environment |
|---|---|---|
| ORIG | ln N − 1.96 (p_s = 2, λ = 1.96: the method) | `PTID_PENALTY=orig` (default) |
| BIC | ln N (p_s = 2, λ = 0) | `PTID_PENALTY=bic` |
| P2 | ½ ln[N (1 + (N − 1) η_s)] | `PTID_PENALTY=p2` (+ `PTID_ETA_HOURS=120` on 5 + 1) |

- One price per feeder case, in every Model (`ptid.method.model.Model`), so it reaches every step that scores a tree:
  the first tree MIQP, line generation, re-selection, swaps, Polish, the questions and their windows, the hourly leader
  checks, the day end's selection and the certificates (all read `model.alpha`). A search of the code for hard-coded
  legacy prices found only `Model(..., 1.96)` calls (whose λ the BIC and P2 arms ignore) and no other `ln N`; the wide
  node price γ ln(2^c − c − 2), the margins m = ln 100 (questions, closure, leader switching, certification),
  m + ln 50 (the load's place), ψ and every limit are unchanged.
- P2's η_s: G_s = Σ_i X_i'X_i, X_i = meter i's time-centred (P_i, Q_i) in pu, η_s = μ₂/μ₁. x + 0: from the run's own
  passive hours. 5 + 1: from the 120 passive hours, held fixed through the start, the probing day and the day end
  (`PTID_ETA_HOURS=120`; a Model of fewer hours raises an error); only N grows hour by hour. No structural prior, no
  fitted coefficient.
- Rows record the price: `penalty` = {kind, eta, beta, N} in main_cases rows and `leader_fixed` records, {kind,
  eta_hours, eta} in day_replay starts and days.

## 2. The common framework (arm D, identical settings in all three arms)

- **x + 0 (8 + 0, 6 + 0, and 5 + 0 = the closed loop's start):** Algorithm 1 = VAL0's search with the Polish in the
  loop and the re-selection in every pass, no out-of-loop Polish, End Climb, root swap, prune or decided step: arm
  `VLPE` = VLP + `reselect_every` (= S0's C; at x + 0 there is no probing leader, so D's second start does not exist).
- **5 + 1, closed loop:** each arm's own 5 + 0 start (`day_replay.py starts cases:dev:L8:SEEDS:2:VLPE ... --days 6`,
  120 passive hours), then its own probing day (`day_replay.py <starts> <out> W 1 all --arm VAL0`): VAL0's daytime
  policy for all three arms (the intraday Climb as in VAL0, i.e. S8's D0; the Climb ablation stays separate),
  the same budget, participants (corrected households world), ψ, margins and order MIQP. Each arm's questions and
  orders are its own; the exogenous data (loads, PV, meter noise, participants' devices) are the same draws.
- **5 + 1, day end:** D's day end, run after the day on the arm's own day row:
  `leader_fixed.py <out>.json <days> --dual --arms D --certs` — T_N^0 (builders, vote pool, first tree MIQP on all
  144 hours) and T_L^0 (the leader after hour 24's ordinary update), each through VLPE's loop, the lower H kept (a tie
  keeps T_N), then the full certificate check of the kept tree. The day end follows hour 24, so no daytime decision
  depends on it: running it after the day is the same as running it inside `probe_cert`. The row's own logged
  (VAL0 rule-B) end is kept only as a reference.
- Settings left as they are: the wide-node surcharge (γ = 0.5, K = 9), the evidence margin m = ln 100, the dual
  initialisation, the unconditional re-selection in every pass, the in-loop Polish, the 8-pass limit, all time limits.

## 3. Preliminary verification (before any identification row)

On the 96 development cases (seeds 81-86 × layouts A1, A2s2, A2p, N0, M1, M2s, M2p, M0 × 2 draws), passive 5 days
(T = 120): η_s per case; β of the three arms at the 5 + 1 day end (N = 144 n, η_s from the 120 passive hours); p_eff;
the full distributions; whether any β falls below m = 4.6. Targets given with the task (reproduce, do not calibrate):
mean η_s A 0.0139 / M 0.0428; mean p_eff A 1.530 / M 1.649; ORIG 7.130 / 7.130; P2 6.953 / 7.497. Result in
`PRELIMINARY.md`, committed before any identification row.

## 4. Runs

Order: seed 81's 16 cases on this PC first (all three arms, all four points), then seeds 82-86 (80 cases) on the server
only through the coordinator session and only on the user's own yes there (phase S must not be disturbed).

| point | command (per arm, from topology_study) |
|---|---|
| 8 + 0 | `main_cases.py run --loads edp --layouts L8 --per-seed 2 --days 8 --seeds S --arms VLPE --out p2_<arm>_8d_<g>.jsonl` |
| 6 + 0 | the same with `--days 6` |
| 5 + 0 | `day_replay.py starts cases:dev:L8:S:2:VLPE starts_<arm>_<g>.jsonl W 1 all --days 6` (the start's `outcome`) |
| 5 + 1 day | `day_replay.py starts_<arm>_<g>.jsonl x5_<arm>_<g>.jsonl W 1 all --arm VAL0` + `participants_check.py` |
| 5 + 1 end | `leader_fixed.py end_<arm>_<g>.json x5_<arm>_<g>.jsonl --dual --arms D --certs` |
| wrong certs | `wrong_cert_check.py` on the day rows (the daytime certificates); the day end's certificates come from `--certs` |

ORIG's rows are produced here as well (D's loop at x + 0 and D's day end have no earlier rows).

## 5. Measures (MAST first in every table; per set A / M and pooled)

MAST accuracy (meters on the right path; net, better / worse / equal, paired by case against ORIG and BIC against
P2); exact trees; right paths (all, behind cabinets); cabinet lines exact; missed true lines and false additions, the
missed ones split into weak terminal lines (lines whose own evidence ΔH = H(T* without the line) − H(T*) is below
2β) and others, the false ones split into wide-node additions (at nodes of more than K = 9 children) and others;
certified cabinet lines and wrong certificates (full check); probing: questions, orders, CNY spent, kWh purchased;
runtime (Algorithm 1's seconds, day minutes, day-end seconds); solver status (first tree MIQP, re-selection MIQPs,
node MIQPs proved / stopped with gaps); Algorithm 1's passes and stop reasons; and a case-by-case explanation of every
MAST difference (lines added or lost, H of each arm's tree under each arm's price, and whether the difference rests
on a stopped solve).

## 6. Predictions (recorded before any row)

1. Prices (exact, from section 3): BIC = ORIG + 1.96 per line in every case; P2 − ORIG about −0.18 on the A set and
   +0.37 on the M set (mean), with P2 below ORIG on almost every A case and above on almost every M case.
2. BIC: fewer lines; false lines down; more missed weak lines, mostly at 5 + 0 and 6 + 0; certified cabinet lines
   down (every true line's gap shrinks by 1.96); at 8 + 0 MAST within ±0.5% of ORIG.
3. P2: on the A set close to ORIG (a 0.18 smaller price: at most a few extra lines); on the M set between ORIG and BIC
   (fewer false lines, a small risk of a missed weak line).
4. Wrong certificates stay 0 in all arms.

## 7. Acceptance criteria (recorded before any row)

R1's criteria (EXPERIMENTS.md, phase R, R1), at each of the four points, on the 96 cases pooled:
- *Comparable* to a reference at a point when: MAST net ≥ −0.5% of meters and worse ≤ better + 2; right paths and
  behind cabinets each ≥ −1 pt; exact trees ≥ −2; false lines ≤ +3; cabinet lines exact ≥ −1; certified ≥ −1;
  wrong certificates (full check) ≤ the reference's; search-stopped trees ≤ the reference's + 2; all cases complete.
- *Better* at a point: comparable, a net MAST gain, and more better cases than worse.

Decision (in this order; the user decides):
1. **BIC in place of ORIG** when BIC is comparable to ORIG at all four points (it removes λ = 1.96, the one fitted
   constant) and the 8 + 0 search time is at most 1.5 × ORIG's.
2. **P2** is recommended only when it is comparable to ORIG at all four points, better than ORIG at one or more, and
   its 8 + 0 time is at most 1.5 × ORIG's; and, when BIC passes rule 1, P2 must also be comparable to BIC at all four
   points and better than BIC at one or more. Otherwise the simpler of the passing penalties is recommended.
3. If neither passes, ORIG stays.
Seed 81 alone gives an interim report (no verdict). A difference that rests on a stopped solve is named and not
counted for or against an arm.
