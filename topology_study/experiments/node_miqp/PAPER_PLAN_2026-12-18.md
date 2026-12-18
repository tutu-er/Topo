# Consolidated experimental plan for the paper, with WG as the provisional reference (final, for your review)

> **Decisions of 2026-12-18 (the user; they supersede this plan where they differ; full text in EXPERIMENTS.md, "Decisions on the consolidated plan and phase P0").** The M-set battery model is corrected now, without waiting for the audit (D20); EXC is approved and moves into P1 (D22); 4 + 1 vs 5 + 0 is the short-data comparison and 3 + 1 vs 4 + 0 is supplementary (D7); the transfer matrix (P1.5) gains an EXC column and the dual-path ending as a row; RAND-H x 5 and RAND-F x 2 match settled expenditure (median day ratio >= 95%; D6); the 5 + 1 point keeps its weight in WG's evaluation (D1); unchecked certificates are never counted as correct (D4); the confirmation, the new layouts and the standalone are prepared on paper only (D12, D13, D15); HG-W weights can exceed 1 (D9). After P0 passes, P1 starts without a further approval.

- Written 2026-12-18; clock read at 07:54 UTC. This was a read-only pass: no run, no server access, no file changed in any repository. Seeds 93-94 were not touched.
- Built from the draft (not kept), a fact check of 36 of its claims (25 confirmed, 1 refuted, 10 uncertain) and a referee review (verdict: major revision). Appendix A lists every correction and which referee points were adopted.
- State of the box, from the server board SERVER_STATUS.md, kept outside the repo (not checked on the server):
  - WGS PART=full was launched at 06:20 UTC (PID 362238, `~/Topo_WGS` at ea6c5b7a, `phaseWGS.sh` md5 29ae7e2e, preflight 63 tests passed; SERVER_STATUS.md:155). It needs about 8-9 h, so it should end around 14:30-15:30 UTC.
  - The board's last explicit entry for OPT86 (the 5 + 1 days of OPT and OPT-W0 on 82-86) and the P2 study says "Running" at 2026-12-17 22:55 UTC (SERVER_STATUS.md:159). Their present state was not checked.
- This file: `topology_study/experiments/node_miqp/PAPER_PLAN_2026-12-18.md` (notes branch). **Status: a proposal under the user's review.** Nothing in it is registered, adopted or launched; the single experiment list in EXPERIMENTS.md changes only after the review.
- Numbering: E1-E7 below follow your request, not EXPERIMENTS.md sec 4. Mapping:
  - E1 = repo E1 + E10 (days) + E11
  - E2 = repo E2
  - E3 = repo E4 + E12
  - E4 = repo E4b + E14 + the phase Q random baseline
  - E5 = repo E13
  - E6 = repo E5, E6, E10 (noise), E14 (participation), F1, N1 and the solver checks
  - E7 = repo E7 + E11 (93-94) + E15

**What changed most from the draft:**
1. A new P0 check of the M-set resource model runs before any closed-loop batch. An M order can use a battery's full rating on top of its own dispatch, and the state of charge is not tracked.
2. Stronger baselines:
   - random probing with spend filling and 5 repetitions;
   - a free-timing random arm;
   - two proposals for your approval: fair-tolerance builders and a question-agnostic excitation baseline.
3. Real-layout probing (EDP 5 + 1 and the no-order control) moves to P1.
4. E2 is rerun in one batch (a WG repeat, W0, W0N, WGB, SB-P2). It is framed as a trade-off between discovery and suppression, not as "each part is necessary".
5. The confirmation adds:
   - the E2 arms;
   - 5 random repetitions;
   - a repeat day;
   - a power analysis;
   - a proposal for new synthetic layouts (the only controlled test of unseen structures).
6. All development p-values become descriptive. Holm's correction applies to the confirmation only.

The minimum programme grows from about 1,630 to about 3,150 job-h: about 63 box-hours and $220, or about $260 with gaps between batches.

## Arm and term glossary (used throughout)

| Name | Meaning |
|---|---|
| WG | The provisional reference Algorithm 1. It is main_cases arm `WG` = W2 + `select_price="gen"` (main_cases.py:1080 at ea6c5b7), run under `PTID_PENALTY=p2`. Line generation adds lines with no node price. A node price w = 0.5 ln(2^c - c - 2), with c = the width of the parent node at generation, is charged in the Re-selection, only on newly selected lines. |
| WG-r2 | A second run of WG in the same batch as the E2 arms (proposed control for in-batch pairing and the Algorithm 1 noise band). Same code and settings. |
| W0 | WG's loop with no node price anywhere (`W0` = VLPE + node_gamma 0, main_cases.py:1078). Under P2 its existing rows are named OPT-W0. |
| W0N (ablation arm) | W0 with `select=False`, so no Re-selection runs (identify.py:265). |
| WGB (ablation arm) | WG with `wide_node_miqp=False`: no node MIQP at nodes with more than K = 9 children; enumeration up to 9 children stays. main_cases.py:1175 then adds one end polish (margin 1e-3) that WG never runs. That polish can only help WGB, so it is conservative for the node-search claim. |
| OPT | W2 (node price charged at generation) under P2. It was the reference before WG and is now a development arm. |
| D, W1 | The notes' "D" = VLPE (node price only above K = 9 children), with rows under ORIG. Development arm. It is not main_cases arm `D` (the 2026-11 anchored method), and not leader_fixed's `--arms D` (the dual day-end form). Below, the dual-start day end is called **DUAL**. |
| WS | WG with c = the width in the pass-start tree. Development arm. |
| SB, SB-P2 | Basic: arm S with `wide_node_miqp=False` (main_cases.py:966-971). It runs the builders' pool and the tree MIQP, then line generation by enumeration at nodes of up to 9 children, then swaps, then S's end steps (polish, prune, decided step). It has no node MIQP at wide nodes and no certificate. SB-P2 runs it under P2. It is the paper's own basic MIQP baseline, close to an ablation of Algorithm 1, not a published method. |
| Builders | The nine price-free conventional builders in every row: rnj, nj, rg, volt, volt_m, resid, rrows, upgma, ward (builders.py:28). RNJ and NJ contract edges shorter than 1e-10 (builders.py:169, 195). RG tests equalities to eps = 1e-9 × the median depth (builders.py:205). On noisy data they therefore give near-binary trees. "Oracle builder" = the best of the nine per case, chosen with the truth. |
| RG-t, RNJ-t (proposal) | RG and RNJ with a tolerance set once on development seeds by a registered rule, then fixed. A baseline setting, not a method variant. Needs your approval (Decision 21). |
| First tree | The builders' vote pool (3 or more of 9 votes) + the tree MIQP (900 s): Algorithm 1 before any pass. |
| x + 0, x + 1 | x passive days only; x passive days then one probing day. |
| NOORD (control) | The 5 + 1 probing day with the daily budget set to 0. Hourly scoring, leader switching, question rebuilds and DUAL all run, but no order is placed. |
| RAND-H-r | Random probing, repetition r, in the proposed day's order hours. Within each hour, random eligible offers under the same participants, caps and voltage band, then DUAL. With the spend-filling rule (Decision 6) it spends the proposed hour's CNY. |
| RAND-F-r | Random probing with free timing: the same daily CNY as the proposed day, spread over randomly drawn hours. A baseline code switch, registered before any row (Decision 6). |
| EXC (proposal) | A question-agnostic excitation baseline. In the proposed day's hours and at its hourly CNY, it buys the order that maximises delivered absolute power change under the same caps, ignoring the questions. A labelled baseline; needs your approval and code (Decision 22). |
| UW, FQ | Algorithm 2 ablations. UW: uniform question weights (`STAKES=0`). FQ: fixed initial questions, no rebuild (`SWITCH_MARGIN=1e9`). |
| SS-N, SS-L | Single-start day ends. SS-N uses only T_N^0 (WG's first tree on all data); SS-L uses only T_L^0 (the hour-24 leader). Each is refined by the WG loop. |
| Regime panel | The four layouts dropped on seed 81 (A2s, A1b, A2s3, A2p2). They reuse the A1/A2s/A2p topologies (main_cases.py:585-600), so they add identifiability regimes, not new structures. |
| New layouts (proposal) | New synthetic layouts drawn by the same generator under new names and a registered rule. They run only in the confirmation (Decision 15). |
| m | Decision margin ln 100 = 4.6 (leader switching, closure, certificates). |
| MAST accuracy | 1 - D/n meters. The first column of every table. |
| Block | (network, seed, draw): an A/M twin pair. Twins share customers, start day and meter noise. |

## 0. Executive summary

**What the paper should claim.** The contribution is the framework, not a node-price variant. Each claim below is worded to what the planned evidence can support.

- **C1. Passive identification.** Under identical observations, Algorithm 1 recovers LV feeder topology far better than conventional latent-tree builders and a basic MIQP selection. This includes multi-meter cabinet lines. It also needs fewer days.
  - Fairness caveat: as implemented, the builders hold a true cabinet line in only 7 of 120 cases at 8 + 0.
  - A fair-tolerance builder row is proposed (Decision 21).
- **C2. Why it works.** Node-MIQP candidate generation is needed to discover cabinet lines. Joint Re-selection is the only step that deletes lines. Structural regularisation trades a little discovery for fewer false lines, and the trade depends on the case type.
- **C3. Active probing.**
  - C3a: one probing day of flexibility orders gives more topology information than one more passive day.
  - C3b: the gain comes from the excitation, not from the extra search. This is tested against the no-order control.
- **C4. Targeting and economics.** Question-driven, cost-optimised procurement beats random procurement at matched realised spend, with a measured cost-accuracy curve. The claim covers within-hour allocation (RAND-H) and timing (RAND-F). "Question targeting" itself is isolated only with EXC (proposal) and UW.
- **C5. Transferable data.** The probing day's measurements also help other identification methods. The paper separates data value, algorithm quality and closed-loop integration. How a null result will be read is fixed in advance (section 3, E5).
- **C6. Reliability and practice.**
  - Certificates: precision is reported with exact confidence intervals, coverage and stated local scope.
  - Robustness to noise, cable impedance, unmetered loads and participation.
  - Physical feasibility of orders (M set after the P0 check).
  - Confirmation on new realisations (93-94) and on unseen structures (EDP hold-out; new synthetic layouts if approved).

**What exists.**
- At the reference: WG on seed 81 at 8 + 0 and 6 + 0 (16 + 16 rows).
- Reusable under P2 on all 96 development cases: SB-P2 and the builders, and OPT-W0 (= W0) at 8 + 0 and 6 + 0.
- When PART=full ends it will add, on all 96 cases:
  - WG at 8 + 0 and 6 + 0 on 82-86;
  - the 5 + 0 starts;
  - the closed-loop 5 + 1 with DUAL.
- That covers E1 at 8, 6 and 5 + 0, the 5 + 1 vs 6 + 0 comparison, the single-start ablation, the Algorithm 1 and Algorithm 2 cells of E5, and the certification table.
- Everything older is development history: X240, XD, VAS, VAL0, phases B-S, the E13-E15 rows, F1 and the 480 random days. The reasons are an old method, the ORIG price, or M-set participants that were invalid before the P0 corrections. The tools are reusable.

**Minimum sufficient programme** (new compute, after PART=full and your review). Full list in section 5.

| Priority | Content | Job-h | Box-h | USD |
|---|---|---|---|---|
| P0 | Readouts, M-set feasibility replay, NOORD equivalence smoke, baseline and EDP smokes | ~22 | ~0.4 | ~2 |
| P1 | SB-P2 5 + 0; regime panel; NOORD; RAND-H × 5; E5 cells; EDP own-load rung with probing and NOORD | ~826 | ~16.5 | ~57 |
| P2 | E2 in-batch chain; 4 + 0 and 3 + 1; UW, FQ and two psi points on 96; RAND-F × 2; closed-loop noise band; EXC (proposal) | ~1,330 | ~26.6 | ~92 |
| P3 | Noise, cables, unmetered, participation, delivery, EDP M twins, N1 recheck | ~185 | ~3.7 | ~13 |
| P4 (after a freeze) | Standalone equivalence; 93-94; EDP hold-out; new layouts (proposal) | ~790 | ~15.8 | ~54 |
| **Total** | | **~3,150** | **~63 (~76 with gaps)** | **~$217 (~$260 with gaps)** |

- Without the three proposals (fair-tolerance builders, EXC, new layouts): about 2,780 job-h, about $190 (about $230 with gaps).
- The extended programme adds about 1,800 job-h (section 7): about 4,950 job-h in all, about 100 box-hours, about $340 (about $410 with gaps).

**The threats a reviewer will raise first** (section 8):
1. **Structure.** The 96 development cases and seeds 93-94 contain 3 cabinet structures with 5 cabinet lines, plus one no-cabinet control. Topology is keyed by layout name (main_cases.py:618). The A/M twins share customers, start day and noise (main_cases.py:632).
2. **Selection on development data.** The layouts, the cabinet r, the load scale, the solver limits and Algorithm 2's settings were chosen on seed 81 "run again and again until its results are ideal" (CASE_STUDIES.md:61-67). Four layouts were dropped because they "do not show the node MIQP's advantage" (CASE_STUDIES.md:109-113). Seeds 82-86 helped choose WG.
3. **M-set resources.** An M order may use a battery's full rating whatever the battery is already doing (households.py:186, 198). The state of charge is not tracked. The probing gain is expected to sit mostly in the M set (A is near the ceiling).
4. **Weak baselines.**
   - Builders are near-binary: 7 of 120 true cabinet lines appear in any builder tree at 8 + 0.
   - SB is an internal ablation.
   - The old random baseline copies the proposed hours and under-spends: pooled 67.9% (A) and 79.3% (M) of plan.
5. **Confounding in 5 + 1 vs 6 + 0.** The eta horizon (120 vs 144 h), the dual start and leader tracking all differ. NOORD separates them only if its rebuilt day equals the passive day under the P0 world; that is not yet shown.
6. **Real layouts.**
   - X240 reached 66.8% on 14 EDP cases (EXPERIMENTS.md:376).
   - With the feeders' own loads, 5 + 1 was about level with 6 + 0: 63.3% vs 62.3%, with 4 better, 2 equal and 8 worse.
   - With development loads on the same layouts, 5 + 1 was clearly better (EXPERIMENTS.md:777-783).
   - FIEEE was dropped after a loss (EXPERIMENTS.md:348-350).
7. **WG was chosen on a few deciding cases.** WG-vs-OPT differences are a few cases, so the paper must not hinge on them.

## 1. The reference method and verified discrepancies

### 1.1 Algorithm 1 (as the running code executes it: checkout ea6c5b7, arm WG, `PTID_PENALTY=p2`)

1. **Line price.** P2 information-based price: beta_s = 0.5 ln[N(1 + (N-1) eta_s)] (model.py:35-44, 58-64).
   - eta comes from all hours at x + 0, and from the passive hours only at x + 1 (`PTID_ETA_HOURS`; model.py:41, :171-172 raises when T < ETA_HOURS).
   - P2 defines every H in the pipeline: Algorithm 1, Algorithm 2's hourly scores, leader switching, closure and certificates.
2. **Initial pool and first tree.** The nine builders; a vote pool of lines with 3 or more votes; local search from each builder tree (5 s); the tree MIQP at 900 s (identify.first_tree, identify.py:453-491).
3. **Line generation without node price.** Per pass, best_addition with node_gamma = 0 (identify.py:312). Enumeration up to K = 9 children; above that, a node MIQP (240 s, greedy-union warm start only). At most 10 lines per pass.
4. **WG-priced joint Re-selection in every pass.**
   - In a pass that added lines, the tree MIQP (60 s) runs over T_k plus the added lines A_k. Fixed node prices apply to lines in A_k that are not in T_k (identify.price_select, identify.py:289-379).
   - It is accepted only if the penalised value is below H(T_k); otherwise T_k is kept.
   - In a pass with no additions, an unpriced Re-selection runs over T_k (`reselect_every`).
5. **Line swaps** (3 passes) and **in-loop Polish** (moves gaining more than 1e-3). There is no end polish, root swap, prune or decided step.
6. **Stop.** The loop stops when a pass leaves the canonical tree unchanged, with at most 8 passes (the safeguard). Every accepted change lowers H or the penalised value strictly.
7. **Certificate.** For each found cabinet line: a node flip test (node MIQP 60 s) plus a one-meter check. The line is certified when both gaps are at least m under plain H. The full false-line check is `wrong_cert_check.py`.

Seed-81 row evidence (phaseW/d8_WG_s81.jsonl, d6_WG_s81.jsonl, 16 + 16 rows; verified):
- 98 accepting generation scans (40 at 8 + 0, 58 at 6 + 0), none priced.
- A Re-selection and a loop polish ran in all 63 passes (30 + 33). **A price was charged in 36 of them** (15 at 8 + 0, 21 at 6 + 0): the passes that added lines. The other 27 added nothing and re-selected unpriced.
- No root swap (skipped in 32/32 rows), end polish with 0 moves, no prune, no decided step, no pair swap; no undecided lines.
- Every run was stable within 1-3 passes (16/16 at each period). The 10-line cap was never reached (at most 5 and 7 lines).
- 18 of 1,106 node MIQPs stopped: 4 of 484 at 8 + 0 and 14 of 622 at 6 + 0.

### 1.2 Algorithm 2 (OPT's day, unchanged for WG)

1. **Start.** The WG 5 + 0 tree on the passive hours (day_replay starts; `PTID_ETA_HOURS` = passive hours).
2. **Hourly loop, 24 h** (probe_cert.probe_day:891-1045). It runs no Algorithm 1.
   - Each hour, the fixed question set is scored on all data (P2, plain H).
   - The leader changes only on a gain of m.
   - Rivals are rebuilt from the leader once it beats the questions' tree by m.
   - This is **D3**: `START_CLIMB=0, SWITCH_CLIMB=0`, so there is no intraday Climb. These are day_replay switches; the module default is D0 (probe_cert.py:822-823).
3. **Adaptive rivals** (probe_cert.questions:341-382):
   - one-edit alternatives: a meter moved across L, L removed, ±1 child at L's node, and the node MIQP's best other union at cabinet lines;
   - added laterals;
   - new lines from a 60 s node MIQP at nodes with 5 or more children;
   - load places.
   Rivals are kept within m. Earlier leaders stay as rivals.
4. **Question valuation.** HG-W weights w_R = 2/(1 + e^{g_R/2}) (probe_cert.py:592): below 1 when g_R > 0, between 1 and 2 when a rival scores below the leader (g_R < 0; corrected 2026-12-18, the user). They are recomputed hourly, with kappa feedback bounded to [0.25, 1]. Closure is at m, and at m + ln 50 for a load's place.
5. **Procurement.**
   - The order maximises J = psi Σ_R w_R [kappa(δ_R, q_R(u)) - kappa(δ_R, q_R(0))] - cost(u).
   - It is solved by the per-rival MIQP (20 s or 1% gap), warm-started from the exact 6-customer shortlist. No order is placed unless J > 0.
   - psi = 20000/4.6 CNY per H unit.
   - Caps: 2000 CNY/h, 30000 CNY/day, 12 homes; a power cap of 25% of mean demand; the voltage band of every tree.
6. **Participants** (P0-corrected, d4dcee6, an ancestor of ea6c5b7).
   - A set: household menus, share 0.4; batteries 3 kW / 6 kWh starting half full, with the state of charge tracked; deferrable loads with rebound; per-quarter-hour fuse.
   - M set (`Rooms`, households.py:175-218): microgrid rooms, flat prices 1.2/4.0 CNY/kWh.
     - Each microgrid's room is its battery's **full power rating** (households.py:186 via mg_rating:72-78; DERS mg_balanced room = 1.0, main_cases.py:118).
     - Orders are clipped to ±room (households.py:198).
     - The per-quarter-hour import cap uses the PCC's actual net power, which includes the battery's own dispatch (households.py:204).
     - The battery's own self-consumption dispatch (main_cases.py:237-248) is **not** subtracted from the room, and the **state of charge is not tracked**.
7. **Day end, DUAL.**
   - T_N^0 is the WG first tree on all 144 h; T_L^0 is the hour-24 leader.
   - Both go through the same WG loop. The lower plain H wins, and a tie keeps T_N (leader_fixed.py --dual --arms D --loop-arm WG --certs; job_dual:639-738; the choice at :697, DUAL_TIE = 1e-9).
   - It runs offline on day data rebuilt from the logged orders. For one probing day this equals the closed loop, because the day end follows hour 24.
8. **Certification.** As in Algorithm 1, on the final tree.

### 1.3 Verified discrepancies, consequences and resolutions

| ID | Discrepancy (verified) | Consequence | Resolution (no new method variant) |
|---|---|---|---|
| R1 | The reference is not the code default. P2 = `PTID_PENALTY=p2` (default `orig`, model.py:35). eta = `PTID_ETA_HOURS` (fixed to 120 in phaseWGS.sh). D3 = day_replay switches (module default D0, probe_cert.py:822-823). | A script without them silently runs ORIG and D0, including the certificates. 3 + 1 with 120 fails loudly (T < ETA_HOURS); 7 + 1 with 120 runs silently with the wrong eta. | One preflight template for every new script. It asserts penalty p2, ETA_HOURS = 24 × passive days, the WG settings relation, the D3 overrides and participants_check, as phaseWGS.sh:55-98 does. |
| R2 | Each x5 row's own day end (`--arm VAL0`) is VAL0's Algorithm 1: price at c > 9, conditional Re-selection, end polish, END_CLIMB (phaseWGS.sh:119; probe_cert.day_end:1147-1160). The x5 fields tree, found, certified, wrong, kept and undecided describe that end. | A script that reads `x5[...]["tree"]` reports a hybrid. It costs 2.67 of 9.05 job-h on OPT s81. | All analysis reads DUAL from `end_WG_s8186.json` (trees.D, meas.D). **Decision 3**: keep the superseded end for now (no code change; about 200 job-h, about $15, over the programme's ~1,300 closed-loop days), or drop it in a registered pipeline change. |
| R3 | DUAL reuses the x5 certificates when the dual tree equals VAL0's end tree on meters (leader_fixed.py:731-736; OPT s81: 15/16). opt_report.py:92-93 then counts wrong = None as 0. The comparison ignores the unmetered-load leaf. | Wrong certificates at 5 + 1 can be under-counted. | Merge the x5 `wrong_cert_check` output into the 5 + 1 column. Recompute certificates for reused trees that hold the load leaf (under 1 job-h). |
| R4 | WG's node price is charged only on lines that enter through generation and are newly selected. First-tree lines and T_L^0's lines never pay it. DUAL's final choice, Algorithm 2's rival tests, leader switching and certificates all use plain H (EXPERIMENTS.md:4704-4706; leader_fixed.py:697). | A false wide line that WG's Re-selection rejects on the T_N path can return through the hour-24 leader and win on plain H. Regularisation can then be undone at 5 + 1. | Describe the price as an admission rule for new lines in the Re-selection, not part of H. **P0 DUAL path audit** (A0) counts how often it happens. **Decision 2.** |
| R5 | ATTACH is on but inert: WG has no decided step, so there are no undecided lines (OPT x5: 0 attached). END_CLIMB acts only in the superseded VAL0 end. | Text that describes them would describe dead code. | Leave both out of the paper's Algorithm 2; list them as inert in the settings table. |
| R6 | M-set batteries: the room is the full rating regardless of the battery's own dispatch, and the state of charge is not tracked (section 1.2, item 6). | M-set orders may be physically infeasible exactly where the probing gain is expected. The size is UNVERIFIED. | **A1 in P0**: an offline replay of WG's 48 M days against battery headroom (rating minus own dispatch) and the state of charge, before any P1 closed-loop batch. **Decision 20** if the infeasible share is material. |
| R7 | No standalone implements WG. The notes-branch standalone is X240. The WG-branch standalone is VAL0 with select_price folded off (FOLDS.md:16; make_topo.py:91). standalone_opt (272bf45) is OPT and has no select_price. algorithms.tex and tables_frozen.tex describe X240/VAL0. | Confirmation and a code release cannot use any of them as they stand. | Before P4, port `select_price="gen"` to standalone_opt and check equivalence against WG rows (x + 0, 5 + 0, DUAL). **Decision 13.** |
| R8 | Three meanings of "D" (main_cases arm D; the notes' D = VLPE; leader_fixed `--arms D`). | A script that runs `main_cases --arms D` gets the oldest method. | Use the names above (W1, DUAL) in plans and the paper. Scripts must name arms explicitly. |
| R9 | The generation cap of 10 lines per pass ranks by raw gain. A pass can stop "stable" with a paying line never generated (EXPERIMENTS.md:5089-5092). | A possible early stop. It was not seen on seed 81 (cap never reached). | Count `priced.cap_reached` on the 96 rows (A0). |
| R10 | Paper text: Prop. 1 (lambda = 1.96), Lemma Passes and Corollary 1 rely on ORIG and on end steps WG does not have (procedure.tex:266-273, 407, 769; settings table :908). | The theory is obsolete as stated. | Rewrite after the method decision: the P2 derivation (P2/DERIVATION.md on exp/p2_penalty_20261217), loop monotonicity and termination, and the price as a search rule. |
| R11 | Solver budgets are wall-clock: TimeLimit with Threads=1 (miqp.py:51-64, 161; search.py:42; probe_order_exact.py:330), with no WorkLimit. | Paired differences can depend on how many slots are busy. WG had 14 stopped node MIQPs against OPT's 8 at 6 + 0 with 62 against 52 slots busy; the notes call load "a reading, not a fact in the rows" (EXPERIMENTS.md:5209). | New arms and their controls run in one batch with pinned worker counts. Add a "proved solves only" sensitivity to every contrast. **Decision 23.** |

Checked again (where audits disagreed or the referee raised a point):
- **Uniform weights exist without code.**
  - `STAKES=0` sets `weight=None` (probe_cert.py:1005). order() passes `weight or {}` (about :633-636), and probe_order_exact.weight() returns 1 for every rival (probe_order_exact.py:83-85).
  - Caveat (corrected 2026-12-18, the user): HG-W weights are not bounded by 1 (between 1 and 2 when g_R < 0), so UW's change in question value and spend can go either way. Measure its spend and accuracy and read them against the psi curve; assume no direction.
- **The no-order control exists without code.**
  - The hourly budget is min(cap_hour, cap_day - spent) (probe_cert.py:971). With cap_day = 0, the order branch (:990) is skipped, while scoring, leader switches and rebuilds still run (:936-951).
  - day_replay reads the budget only from the start rows (day_replay.py:55-59), so NOORD is set on copies of `starts_WG`.
  - UNVERIFIED until a smoke: that the rebuilt day equals the passive day 6 under the households world and P0, and that participants_check and switch_check accept days with no orders. The 1e-12 check in EXPERIMENTS.md:105-110 and 1877 predates both.
- **"W0 without Re-selection" must be `select=False`** (identify.py:265). WG itself cannot drop selection: price_select raises without `select` (identify.py:301-303). So W0N → W0 → WG is a nested chain, not a 2 × 2.
- **The probing day does not read the arm's Algorithm 1 settings.** `node_probe2.ST` is read only in the start and end paths (probe_cert.py:1076-1081, 1159; :1103 only logs). probe_cert, households, probe_order_exact, node_probe2, node_probe, day_replay, search and model are identical between 8190842 and ea6c5b7. leader_fixed.py differs by 2 logging lines. WG's day is therefore OPT's policy; only the start tree differs.
- **Random baseline timing.** RANDOM buys only in the proposed day's order hours, within the CNY the proposed day committed there; "nothing is bought in other hours" (probe_cert.py:239-245, 973-974). It measures within-hour allocation only.
- **Topology is fixed per layout across all seeds and pools** (main_cases.py:618). M1, M2s, M2p and M0 reuse the A1, A2s, A2p and N0 topologies (main_cases.py:603-611). Profiles are keyed by the twin's label and the seed (main_cases.py:632).
- **Builder and pool coverage** (recounted in this pass with the referee's `bylayout.py` on the 96 OPT/OPT-W0/SB-P2 rows at 8 + 0):
  - 7 of 120 true cabinet lines appear in any builder tree, and the same 7 in the vote pool.
  - SB-P2 finds 0 of 120 and has 32 false lines.
  - OPT (W2) finds 103 of 120 with 19 false lines (60 certified).
  - OPT-W0 (W0) finds 105 of 120 with 30 false lines (62 certified): 5 against 1 in N0/M0, and 12 against 9 in M2p.

## 2. Contributions and the evidence each needs

| Claim | Experiment | Controls | Primary metric (then secondary) | Status now |
|---|---|---|---|---|
| C1 Passive accuracy beats conventional builders and basic MIQP selection, with fewer days | E1 at 8 + 0 (primary); 6, 5, 4 and 3 + 0; regime panel at 8 + 0 | RNJ and RG (named a priori); RG-t and RNJ-t (proposal); the oracle builder (labelled); SB-P2; the other builders in the supplement | MAST; then right paths, behind cabinets, exact cabinet lines, exact trees, F1, false lines, true cabinet lines present in any builder tree, certificates | 8 + 0 and 6 + 0: reusable once PART=full lands. 5 + 0: WG running, SB-P2 new. 4 and 3 + 0, regime panel: new |
| C2 Node search discovers cabinet lines; Re-selection deletes; regularisation trades discovery for suppression | E2 at 8 + 0 and 6 + 0, one batch | Nested chain W0N → W0 → WG; WGB; first tree; SB-P2 (labelled confounded) | MAST; true cabinet lines lost (discovery) and false lines avoided (suppression), split by cabinet vs no-cabinet cases; mechanism counts from priced logs | All arms rerun in one batch (N1); old W0 rows are secondary |
| C3a A probing day beats a passive day | E3: 5 + 1 vs 6 + 0; 3 + 1 vs 4 + 0 | 5 + 0 start; SB-P2 and builders at each x + 0 | Case-by-case MAST; spend | 5 + 1: running. 3 + 1 / 4 + 0: new |
| C3b The gain is the excitation | E3: 5 + 1 vs NOORD (DUAL) | NOORD has the same intraday machinery and DUAL, but no orders; NOORD equivalence smoke | MAST; the decomposition (dual start, excitation, integration); headroom-conditioned fixes | NOORD: new |
| C4 Targeted procurement beats random at matched realised spend; cost-accuracy | E4: proposed vs RAND-H (×5) and RAND-F (×2); EXC (proposal); UW, FQ, SS-N/SS-L; psi curve | Identical starts, exogenous data, participants, caps and DUAL; spend matched and reported per case | Paired MAST; certificates; CNY, kWh, homes, order hours, Σ absolute power change | Random code reusable, rows not. SS: re-analysis. UW, FQ, psi, RAND-F: new. EXC: new code (proposal) |
| C5 Probed data transfer to other methods | E5 matrix at 5 + 1 | The same datasets in each column; one eta convention | MAST and right paths per cell; row effect (algorithm), column effect (data), DUAL vs SS-N (integration) | Algorithm 1 and 2 cells: re-analysis. SB-P2 and builders on probed data: partial rerun |
| C6a Certificates are reliable within a stated scope | All main experiments | Full false-line check | Precision with exact binomial CI; coverage (certified/found, certified/true); coverage by evidence band; m-sensitivity from stored cert_gaps; wrong certificates as distinct (case, line) | Re-analysis |
| C6b Robust and practical | E6 representative points; A1 feasibility | SB-P2 and builders beside every x + 0 | MAST and false lines; infeasible kWh share; delivered vs committed kWh; solver stops | Mostly partial reruns (old rows are X240) |
| C6c Generalises | E7: 93-94 (new realisations); EDP retained and hold-out, new layouts (unseen structures); FIEEE (difficult case) | Registered predictions; baselines beside; power analysis | As E1 and E3 | 93-94: new, after the freeze. EDP: full rerun (X240 only). New layouts: proposal |

## 3. Experiment matrix

Common design for every cell:
- **Data.** 16 cases per seed: A1, A2s2, A2p and N0 (A set, homes), and their twins M1, M2s, M2p and M0 (M set, microgrid PCCs). There are 2 load draws each and 20 cabinet lines per seed. N0 and M0 are no-cabinet controls. The meter counts are fixed per layout: A1/M1 52, A2s2/M2s 68, A2p/M2p 74, N0/M0 55.
- **Seeds.** Development 81-86 (96 cases). 93-94 are confirmation only (P4).
- **Exogenous data.** Measured customer profiles; balanced single-phase AC power flow per quarter-hour; per-meter-hour PF 0.90-0.99; meter noise drawn per hour from the hour's own stream. The same seed gives the same data at any length (EXPERIMENTS.md:105-110), so every pair compares identical days.
- **Pairing.** New arms and their in-batch controls run in one batch, interleaved by case, with pinned worker counts (R11). Reused controls from other batches are labelled.
- **Registration.** Every new arm or baseline rule is written into EXPERIMENTS.md's single experiment list, with its purpose and criteria, before any row. Each gets a seed-81 smoke first.

### E1 Passive identification against existing methods (repo E1, E10, E11)

| Item | Specification |
|---|---|
| Question | Under identical observations, does Algorithm 1 (WG) beat conventional builders and basic MIQP selection? How does it scale with the number of days? |
| Methods | rnj and rg (named a priori); rg-t and rnj-t (proposal, Decision 21); oracle builder (labelled "uses the truth"); SB-P2; WG. The other 7 builders, their median and the lowest-P2-H builder (no truth, about 3 job-h of re-analysis) go to the supplement |
| Sets | A, M and pooled, always reported separately |
| Seeds and periods | 81-86. 8 + 0 is primary, then 6, 5 and 4 + 0. 3 + 0 runs on the 72 cases with at most 68 meters. On A2p/M2p (74 meters) the saturated noise estimate needs T - k > n + 1 hourly readings, so 77 h (EXPERIMENTS.md:1917). At 72 h it is undefined or unreliable; report "noise estimate undefined at 3 days", not "not identifiable". 7 + 0 only if E3's 7 + 1 runs |
| Regime panel | A2s, A1b, A2s3, A2p2 at 8 + 0 (48 A cases, seeds 81-86): WG, SB-P2 and builders. It answers "layouts dropped for not showing the advantage". It shares topologies with the main layouts, so it adds no structural diversity. Many WG = SB ties are expected; report them as such |
| Metrics | MAST first; right paths; behind-cabinet accuracy; exact cabinet lines (found/true); exact trees; line F1, recall and false lines; true cabinet lines present in any builder tree and in the pool; certificates; runtime; solver |
| Statistics | Section 3.8; per-network description; data-efficiency curve on common cases |
| Status | 8 + 0 and 6 + 0 reusable (WG after PART=full; SB-P2 96 + 96 in mirrorW). WG 5 + 0 running; SB-P2 5 + 0 new (N3). 4 + 0 new (N8). 3 + 0 new (inside N9). Regime panel new (N19) |

### E2 Core ablations of Algorithm 1 (repo E2)

All rows come from **one batch** (N1): WG-r2, W0, W0N, WGB and SB-P2 at 8 + 0 and 6 + 0 on 96 cases, interleaved by case, with pinned workers. The existing OPT-W0 rows (8190842, another batch; REPRO checked only A1_0 and A1_1 at 8 + 0) become a secondary check.

| Row | Arm | Removes | Evidence |
|---|---|---|---|
| Full | WG-r2 (and the PART=full WG rows) | – | N1; PART=full |
| Regularisation | W0 | The node price (and the T_k fallback, which binds only when prices bind) | N1; secondary: OPT-W0 rows, 96 at 8 + 0 and 96 at 6 + 0 |
| Joint selection | W0N | Re-selection, the only deletion step in W0/WG | N1 |
| Node search | WGB | The node MIQP at wide nodes (where cabinet lines sit). Note the end polish of main_cases.py:1175 | N1 |
| Search at all | First tree | Every pass | Re-analysis (`passes[0].log.trees.start`) |
| Basic | SB-P2 | The wide-node MIQP plus WG's loop; it differs in 6 or more settings | N1; labelled confounded |
| Local refinement | WG pass logs | Swaps and loop polish | Re-analysis first: how often swaps or polish change the final tree, and by how much H. Arms only in the extended programme |

- Read as a chain:
  - W0N → W0 isolates joint selection (with deletion);
  - W0 → WG isolates regularisation;
  - WGB → WG isolates wide-node search.
- A 2 × 2 is impossible because WG's price lives in the selection.
- **Frame the regularisation row as a trade-off.** Report true cabinet lines lost (discovery) and false lines avoided (suppression) separately for cabinet and no-cabinet (N0/M0) cases.
  - On the existing 96-case 8 + 0 rows, W0 finds 105 of 120 cabinet lines with 30 false lines; the price-at-generation arm (OPT/W2) finds 103 with 19.
  - On seed 81 at 6 + 0, WG gave up W0's discovery on M1_1 and M2s_1 (EXPERIMENTS.md:5114-5160).
  - The honest claim is a trade-off that depends on the case type, not "necessity".
- Points: 8 + 0 (main) and 6 + 0 (secondary; in earlier phases regularisation and selection mattered more with fewer days).
- Kept out of the main table (appendix or development only):
  - W2/OPT ("price at generation"), WS and W1/D;
  - the X240/XD/VA lineage ablations;
  - greedy node steps (labelled baselines only);
  - vote-pool size;
  - P2 vs ORIG/BIC (supplement, only if the theory section needs an empirical check).

### E3 Active probing vs additional passive observation (repo E4, E12)

| Item | Specification |
|---|---|
| Arms at 5 + 1 | 5 + 0 start (WG); 6 + 0 (WG); NOORD 5 + 1 (DUAL); proposed 5 + 1 (DUAL); SS-N on both days. NOORD SS-N = WG on the 6 + 0 data with eta from 120 h |
| Pre-registered comparisons | C3a: proposed 5 + 1 vs 6 + 0 (your framing: a probing day against a passive day). C3b: proposed 5 + 1 vs NOORD DUAL (the strongest passive comparator: the same machinery, no orders) |
| Decomposition | Main text: (b) NOORD SS-N → NOORD DUAL: dual start and leader tracking. (c) NOORD DUAL → proposed DUAL: **excitation**, the claim. (d) proposed SS-N vs proposed DUAL: closed-loop integration (also E5). Supplement: (a) 6 + 0 → NOORD SS-N: eta horizon only (same data) |
| Validity gate | A2 smoke before N4: on A1_0 and M1_0 (seed 81, P0 world), the NOORD rebuilt day 6 equals the 6 + 0 data to 1e-12, and the checks accept zero-order days |
| Headroom-conditioned analysis | Among cases whose 5 + 0 start is wrong: the share fixed by 5 + 1, by NOORD and by 6 + 0. Per the truth-as-candidate rule: whether the true lines were ever a search candidate or an hourly question (AIM_LOG "toward"); leader changes counted with targets asked and asked hours |
| Other rungs | 3 + 1 vs 4 + 0 on the 72 feasible cases, with WG 3 + 0 starts (eta 72), the days and DUAL (Decision 7). Disclose that on 2026-12-06 you replaced 3 + 1 with 4 + 1 vs 5 + 0 and 6 + 1 vs 7 + 0 for the 74-meter limit (EXPERIMENTS.md:1919). 7 + 1 vs 8 + 0 is extended (8 + 0 is near the ceiling) |
| Controls beside every x + 0 | SB-P2 and builders (baselines rule) |
| Metrics | MAST first; the E1 list; certificates (correct, wrong); CNY committed and settled; kWh ordered and delivered; homes; order hours; leader changes; questions closed; solver (node and order MIQPs stopped) |
| Statistics | Section 3.8. A and M are reported separately (A is near the ceiling, so the power sits in M). Every closed-loop difference is read against the noise band (N13) |
| Status | 5 + 1 and the start: running (PART=full). NOORD: new (N4). 3 + 1 / 4 + 0: new (N8, N9). 7 + 1: extended (X1) |

### E4 Effectiveness and economic value of the probing strategy (repo E4b, E14, phase Q)

| Item | Specification |
|---|---|
| Main comparison | Proposed 5 + 1 vs RAND-H-1..5, all from the same `starts_WG_s8186`. Identical exogenous data, participants, world, caps, eligible offers (menu), 12-home limit, power cap, voltage band and DUAL |
| Spend matching | The current code caps each hour at the proposed hour's committed CNY and under-spends. On the 480 old days (8859faa), the mean per-day spend ratio was 0.737 (A) and 0.803 (M); median 0.710 and 0.790; pooled CNY 95,490 / 140,615 = 67.9% (A) and 110,962 / 139,875 = 79.3% (M). 207 of 240 A days and 214 of 240 M days spent below 90% of plan. None spent above plan. **Decision 6**: a registered baseline-only filling rule (keep adding random eligible offers until the hour's plan is spent; carry unspent CNY to the next planned hour), target median day ratio ≥ 0.95. Also a spend-adjusted reading against the psi curve. Report per-case spend ratio, kWh, homes and Σ absolute power change |
| Timing | RAND-H keeps the proposed hours (conservative: it gives random the proposed timing). RAND-F (2 repetitions, P2) draws its hours at random at the same daily CNY. Proposed vs RAND-F gives the whole policy's value; RAND-H vs RAND-F gives the value of timing |
| Question-agnostic baseline (proposal) | EXC: the proposed hours and hourly CNY, but the order maximises delivered absolute power change, ignoring the questions. It separates "spending on excitation" from "targeting questions" (UW still targets questions). Labelled baseline; new code; **Decision 22** |
| Repetitions | RAND-H 5 (minimum), RAND-F 2. Average each random arm per case before pairing, and report the spread across repetitions. The old 480 days (5 repetitions, development only) give a zero-compute first estimate of the spread |
| Ablations | SS-N and SS-L: re-analysis of `end_WG_s8186.json` (certificates only for trees that differ from DUAL). SS-L is an appendix line. UW (`STAKES=0`) and FQ (`SWITCH_MARGIN=1e9`; the leader may still switch within the fixed set; **Decision 8**): all 96 cases. For UW, report its higher spend and read it against the psi curve. Not included: NEW_LINES off, ATTACH, D0 vs D3 (cite phase S8/DD3 in the appendix), price05/price2 (equal to psi scaling except where caps bind) |
| Cost-accuracy | psi ∈ {0 (= NOORD), 5000, 20000 (reference), 80000}/4.6 CNY per H unit, on all 96 cases. Set through the start rows' budget value on copies (main_cases.py:1749; day_replay has no psi flag). Plot MAST and certified lines against realised CNY, with 6 + 0 at 0 CNY and the RAND and EXC points at their realised CNY |
| Mechanism | Per your probing-aims rule: judge each ablation by whether its aim shows in the hourly logs (questions closed, leader changes, purchases toward the truth), not only by tree accuracy |
| Status | Random: full rerun (N5, N24). UW, FQ, psi: new (N10-N12). SS: re-analysis. EXC: proposal (N25) |

### E5 Transferability of actively acquired measurements (repo E13)

| Identification method ↓ / data → | Passive (NOORD data = 6 + 0 data, eta 120) | Random probing (RAND-H-1..5; RAND-F in P2) | Proposed probing (5 + 1) |
|---|---|---|---|
| RNJ and RG (and RG-t, RNJ-t if approved); other builders in the supplement | probed_baselines.py (N6) | N6 | N6 |
| SB-P2 | SB-P2 at **eta 120** (N6; the d6 rows use eta 144) | N6 | N6 |
| Algorithm 1 alone (WG, single start on all data) | NOORD's SS-N path | The SS-N path of each RAND DUAL end (free with N5) | The SS-N path of end_WG (free) |
| Algorithm 2, closed loop (DUAL) | NOORD DUAL | RAND DUAL | Proposed DUAL |

- Reading:
  - The column effect at a fixed row is the information value of the data.
  - The row effect at a fixed column is the quality of the algorithm.
  - DUAL − SS-N in the proposed column is the benefit of closed-loop integration.
- Every cell uses the same eta convention (eta from the 120 passive hours). **Decision 10.**
- Before tabling, check that the rebuilt day equals the logged one: DUAL's `ok_a` requires the logged T_N's H within 0.01 H; check 96/96.
- **Pre-specified reading of a null.** The builders and SB-P2 find almost no cabinet lines on any data (0-7 of 120 at 8 + 0). Transfer is therefore measured by MAST and right paths, where SB-P2 at about 57% has room to move.
  - If cabinet-line discovery stays at the floor for methods without wide-node search, report it as a finding: data alone does not replace the search.
  - WGB and W0N on probed data (labelled, extended X12) are the data-sensitive intermediate rows if needed.
- 7 + 1 only in the extended programme.

### E6 Robustness and practical feasibility (repo E5, E6, E10, E14, F1, N1)

Minimum representative points; no factorial. Observation length is covered by E1's day curve and is not repeated here.

| Factor | Minimum condition | Arms | Cases | Evidence status |
|---|---|---|---|---|
| M-set resource feasibility | **P0 (A1)**: replay every M order of WG's 48 M days against battery headroom (rating minus the battery's own dispatch) and the state of charge. Report the infeasible share of ordered kWh | Proposed | 48 M days | New, offline, before P1. Tool: battery_replay.py (F1); its fit to D3 and P0 is UNVERIFIED. Older evidence (X240-era, pre-P0): the SoC arm reached 99.6% vs 99.3% for the fixed arm on 24 M days, but the fixed arm's batteries left [0, E] in 1333 meter-hours (EXPERIMENTS.md:1915) |
| Meter noise | 2× and 4× at 8 + 0. State what 1× corresponds to as a meter accuracy class and voltage resolution (mapping UNVERIFIED) | WG, SB-P2, builders | 48 each (81-83) | Partial rerun (N14). The old X240 rows runs/H/e10_noise* are history |
| Cable impedance, weak lines | 0.5× (48 cases) and 2× (16) at 8 + 0; plus a census of missed cabinet lines by resistance and evidence margin on WG rows | WG, SB-P2, builders | 64 | Partial rerun (N15). phaseJ e6_cable* (X240) is history |
| Unmetered load | The E8 twins of seed 81 at 8 + 0 (cabinet/end/board, 5% and 10%) | WG, SB-P2 | 36 | Partial rerun (N16). First check that `main_cases run --hidden` accepts WG. The probing day with a load is extended |
| Model mismatch | Main cases: balanced single-phase AC. EDP: three-phase four-wire LinDistFlow, whose error against the exact sweep can exceed meter noise (3.4e-3 pu on F34, EXPERIMENTS.md:221). Proposal: generate the EDP hold-out with the exact sweep, or add one sensitivity with it (Decision 14; code support UNVERIFIED). PF is not a mismatch (Q is measured) | – | – | Via E7 EDP and the row above. The PF 0.95 rows stay as history |
| Participation and capacity | A-set share 0.2 at 5 + 1 (closed loop) | Proposed DUAL | 48 A | Full rerun (N17). Price points equal psi (E4) |
| Battery state of charge and delivery | A set: delivered vs committed kWh, fuse cuts and the state of charge from the day logs (tracked in the loop). M set: A1, then the full table | Proposed | 96 days | Re-analysis (N18) after A1 |
| Scalability and solver | Node MIQPs proved/stopped; stopped gaps in H vs m; time vs children; first tree vs 900 s; order MIQP stops; "proved only" sensitivity | – | All rows | Re-analysis. N1 exactness (72 rows, TABLES.md:8-21) dates from bfdb23f, before the r, x fix 7c989bf and P2: cheap recheck (N26). A feeder above 100 customers only if the paper claims it (extended) |

### E7 Independent confirmation and external validation (repo E7, E11, E15)

| Part | Generalises to | Real | Simulated | Assumed | Plan |
|---|---|---|---|---|---|
| Seeds 93-94 (test pool) | New load, noise and customer realisations on the **same 4 networks** | Customer profiles (test pool, disjoint from dev) | AC power flow, PF, noise | Network layouts (synthetic), cabinet r = 2.5 mΩ, participants and prices | P4 only. Freeze + tag + server preflight (pytest + standalone equivalence + no 93-94 rows) + a WG amendment with predictions and a power analysis before any row. 32 cases (Decision 12). Arms: WG at 8 + 0, 6 + 0 and 5 + 0, and 5 + 1 with DUAL; SB-P2 and builders at each x + 0; the E2 arms (W0, W0N, WGB) at 8 + 0 and 6 + 0; NOORD; RAND-H × 5 and RAND-F × 2; transfer cells; a repeat of the proposed day on 16 cases (noise band); EXC if approved |
| Seeds 91-92 | – | – | – | – | Seen and analysed after X240 (EXPERIMENTS.md:1724-1799). X240's confirmation only; never a WG confirmation |
| New synthetic layouts (proposal, N27) | **Unseen synthetic structures**, the controlled test | Customer profiles (test pool) | As 93-94 | As 93-94 | Register a generation rule before the freeze, for example: 8 layouts, 16-24 children, 1-2 cabinets in series or side by side, cabinet share 40-75%, new names so new `draw_kids` keys. Screen them structurally only (no method run on them before the freeze). Then run A and M twins on seeds 93 and 94, one draw each (32 cases), with WG, SB-P2, builders, the E2 arms at 8 + 0, 5 + 1, NOORD and RAND-H × 3. This is a data-generation addition, not a method change. **Decision 15** |
| EDP retained (E15: F397, F34, F95, F83, F36, F100, F101; 2 draws; seed 81 = 14 cases) | Real layouts, but seen in development | EDP topology, line codes, customer profiles | Three-phase four-wire LinDistFlow, noise | Service cables, PF, participants | WG rerun in **P1** with the feeders' own loads (N7): 8 + 0, 6 + 0, 5 + 0 starts, 5 + 1 with DUAL and NOORD. The M twins (development loads) follow in P3 (N20). Gate: the E15 scripts accept WG, P2, eta, D3 and DUAL (A3). Coordinate with the E15 owner session; touch none of its files |
| FIEEE (IEEE European LV test feeder, 55 homes, 50 group lines) | Benchmark layout; X240 lost (rnj 68.2% vs X240 40.9%; dropped 2026-12-06, EXPERIMENTS.md:309, 348-350) | Layout (benchmark) | As EDP, with EDP pool loads | As EDP | Rerun with WG at 8 + 0 (2 cases, inside N7) and **report it as a difficult case** (many 1-3 m group lines below the margin) |
| EDP hold-out (unseen layouts, N23) | **Unseen real structures** | As EDP | As EDP (exact sweep if approved) | As EDP | e15_feeder_screen.csv has 33 feeders with 40-80 customers and at least one cabinet line (EXPERIMENTS.md:186-188). 14 of them are not reserved for Stage M. 7 of those 14 were used in E15, and 7 were never used: feeder35, 48, 88, 108, 120, 126 and 130. Register these 7 before the freeze; run after the freeze with 93-94. Caveat: all 7 have a single cabinet line (easier than the retained layouts), and 4 (feeder48, 120, 126, 130) carry ill lines in the screen. **Decision 14** |

- Keep all difficult cases and explain each:
  - F36 (X240 below SB);
  - FIEEE;
  - A2p/M2p at 3 days;
  - the recurring wrong certificate on M2p_1 s86 (meter 28 moved by noise, gap 4.88 > m; 58388b2).
- Disclose the selection history:
  - seed-81 iteration of the layouts, cabinet r, load scale, solver limits and Algorithm 2's settings (CASE_STUDIES.md:61-67);
  - the dropped layouts (CASE_STUDIES.md:109-113);
  - FIEEE dropped after a loss;
  - m and psi tuned on development seeds;
  - 91-92 seen;
  - 82-86 used across phases I-W, including the choice of WG.

### 3.8 Statistics (all experiments)

- **Units.**
  - The case is the pairing unit.
  - The **block** = (network, seed, draw) holds an A/M twin pair, because twins share customers, start day and noise: 48 blocks on 81-86.
  - The 4 networks (3 cabinet structures + 1 control) are **strata**, not independence units.
- **Primary statistic, fixed per hypothesis before rows.** Pooled MAST is driven by a few catastrophic cases (a 19-27-meter false line, M2p tails), so:
  - Test: a stratified sign-flip permutation test on **block means of the per-case MAST difference** (each case weighted equally), one-sided where pre-specified.
  - Effect: pooled meter MAST difference with a block bootstrap 95% CI (blocks resampled within network).
  - Sensitivities: a rank-based version, and the case-level better/worse/equal counts with the classic sign test (labelled "assumes independent cases").
- **Development vs confirmation.**
  - All p-values on seeds 81-86 are **descriptive**. These cases were used to choose among many versions (X240, XD, VA, VAS, VAL0, VLP, VLPE, OPT, OPT-W0, W1, WG, WS, ...) and to set m, psi and the layouts.
  - Inference comes from the confirmation. Holm's correction applies across the confirmation hypotheses only:
    - H1: WG vs SB-P2 at 8 + 0.
    - H2: WG vs RNJ and RG (or RG-t/RNJ-t) at 8 + 0.
    - H3: 5 + 1 vs 6 + 0.
    - H4: 5 + 1 vs NOORD.
    - H5: proposed vs RAND-H.
    - H6: SB-P2 on proposed vs on RAND-H data.
    - H7: E2's removals (WGB → WG, W0N → W0, W0 → WG).
- **Power analysis** (A0, zero compute). From development effect sizes per block, estimate the confirmation blocks each of H1-H7 needs for 80% power. Hypotheses that 32 cases cannot power are stated as descriptive in the amendment, or the confirmation grows (Decision 12).
  - Likely powered: H1, and the M-set H3. Evidence: X240 on 91-92, M 10 better / 0 worse (EXPERIMENTS.md:1714).
  - Unlikely: WG vs W0. Its seed-81 differences come from a handful of cases.
- **Per network and per set (A, M)** breakdowns are descriptive.
- **Run-to-run noise.**
  - Algorithm 1: PART=full WG vs WG-r2 (N1).
  - Closed loop: N13, plus the repeat day on the confirmation. The order MIQP stops at 20 s in most M hours, and S8 saw 3 tree changes on 52 days that were identical by construction (phaseS/S8_REPORT.md:194).
- **Solver.** Flag every difference that rests on a stopped node MIQP (gap in H vs m), and report a sensitivity on cases with all node MIQPs proved in both arms.
- **Seed 81 and the WG choice.** Every WG-vs-development-arm comparison reports 82-86 (80 cases) separately. This reduces the bias but does not remove it, because 82-86 also informed the choice.

## 4. Reuse audit

Classes: Reusable / Reusable after re-analysis / Partial rerun / Full rerun / New / Unnecessary. Compatibility was checked on:
- algorithm and configuration;
- P2 and WG settings;
- P0 participants;
- probing policy and margins;
- starts and candidates;
- data and noise;
- day-end search;
- certificates;
- solver limits.

| Cell | Existing evidence (files, commits, counts) | Class | Compatibility notes |
|---|---|---|---|
| Data generator for all x + 0 rows from 92f038f on | Builder trees and profiles identical on 16/16 seed-81 cases at 8 + 0 across 92f038f (phaseH), 606b9bc (phaseI), 8190842 (OPT, SB-P2) and ea6c5b7 (WG); PF [0.9, 0.99] in all. Other seeds and 120 h not re-checked | Reusable | Includes the r, x units fix, the households world and fuse, and the same data at any length. P0 changed no x + 0 data. phaseB (d4131a4) is old data. The RG builder differs between PC and server on one case (d5_OPT_mech_s81 M1_1), so take baselines from the server |
| E1/E3 WG 8 + 0, 6 + 0, s81 | phaseW/d8_WG_s81.jsonl, d6_WG_s81.jsonl (16 + 16; ea6c5b7a; p2; 4.84 and 6.35 job-h) | Reusable | Reference |
| E1/E3 WG 8 + 0, 6 + 0, s82-86 | ~/runs/WGS/d{8,6}_WG_s8286.jsonl (80 + 80; running) | Reusable (UNVERIFIED until copied) | Same commit, script and gate |
| E1/E3 WG 5 + 0 starts | ~/runs/WGS/starts_WG_s8186.jsonl (96; running) | Reusable after re-analysis | Rows lack builder trees (SB-P2 5 + 0 adds them). Start question counts come from a D0 build (log only) |
| E1 SB-P2 + builders 8 + 0, 6 + 0 | mirrorW/d8_SBP2_s8186.jsonl, d6_SBP2_s8186.jsonl (96 + 96; 8190842; p2; 10.72 and 10.57 job-h) | Reusable | **Only in the session scratchpad and on the server; not committed** (Decision 18). SB settings identical at ea6c5b7 |
| E1 builders, first tree, builder presence | builder_trees, `roots[].builders/in_pool`, `passes[0].log.trees.start` in every WG row | Reusable after re-analysis | Price-free builders; the P2 first tree is the same in WG, OPT and OPT-W0 |
| E1 SB-P2 5 + 0, 4 + 0, 3 + 0; WG 4 + 0, 3 + 0; regime panel | phaseH/d_5d_s81-83 (ORIG, X240/SB); e6_days3/4 (pre-freeze); the dropped layouts' seed-81 rows (pre-freeze) | New | Old method, price and data; timing ratios only |
| E1 history (Table I, phaseB e1, phaseH d_8d/e11) | paper/tables_frozen.tex; phaseH (92f038f) | Unnecessary | X240, ORIG; development appendix |
| E2 W0 | phaseW/d8_OPTW0_s81 + mirrorW/d8_OPTW0_s8286 (96); d6 (96); 8190842, p2. d8_W0repro_s81 (2 rows: A1_0, A1_1) identical at ea6c5b7; no 6 + 0 repro | Reusable as a secondary check; primary rows rerun in one batch (N1) | Same lineage, data and P2, but another batch and load period. The regularisation contrast rests on a few cases, where stopped solves can decide |
| E2 W0N, WGB | None under P2 or the current loop; phaseP p_8d_N_s8183 (VASN), p_8d_B_s8183 (VASB), both ORIG | New | Old rows only predict effect sizes |
| E2 W2/OPT, W1/D, WS | mirrorW d8/d6_OPT_s8286 and d8/d6_W1_s8286 (+ s81; 96 each; W1 under ORIG); phaseW d8/d6_WS_s81 | Unnecessary (main); appendix "where the price is charged" | Development arms |
| E2 lineage ablations | phaseJ e2_*, phaseN abl_*, phaseO, phaseP, phases I-M | Unnecessary | ORIG, older loops |
| E2 P2 vs ORIG/BIC | exp/p2_penalty_20261217 (805c6c3), ~/runs/P2 (state UNVERIFIED); phaseW d8_W0_s81 (ORIG) vs d8_OPTW0_s81 (P2) | Reusable after re-analysis (supplement, D level) | Not WG; labelled |
| E3 WG 5 + 1 + DUAL | ~/runs/WGS/x5_WG_s8186.jsonl, end_WG_s8186.json (96; running) | Reusable after re-analysis | Closed loop at the reference. Read DUAL from the end JSON. Merge the wrong-cert output (R2, R3). Check `loop_rule.select_price=="gen"`, `ok_a` 96/96, stability and the cap |
| E3 NOORD | None (grep of notes and code) | New | Needs `starts_WG` and the A2 smoke |
| E3 3 + 1, 4 + 1, 7 + 1 | phaseB e4_x*, phaseH x4-x7 (X240, flat-M bug) | New | Old Algorithm 1 and invalid M halves |
| E3 OPT/OPT-W0/W1 5 + 1 | phaseW starts/x5/end_{OPT,OPTW0,W1}_s81 (16 each); 82-86 per the board | Unnecessary as results; partial rerun (re-end) as noise replicates | Same day code. Where the start equals WG's, the day is a genuine repeat (s81: OPT vs OPT-W0 starts equal on 11/16). Re-end with `--loop-arm WG` |
| E3 VAL0-era corrected days | P0/m_VAL0_*, ends_M_*; phaseR r3_K100 (A); phaseS s0/d1/d3 | Unnecessary (appendix) | VAL0 starts, Climb, ORIG |
| E3 history incl. Table II, E7 x5, E11 x5 | phases G-R x5 files (P0_REVIEW lists 61) | Unnecessary | M halves invalid after P0 |
| E4 random | runs_mirror/runs_R_R2_20261217a.tgz, R/q_rand_s{81,8283,8486}_r{1-5} (480 days, 8859faa, 380.2 job-h) | Unnecessary as results (incompatible); code reusable; re-analysis for spread (development only) | Starts VA (81-83) and VAS (84-86) with VAL0 refit; spend plans from VAS's x5 days (o_x5_VAS_s81, o_x5_VAS_s8283, p_x5_VAS_s8486); D0; ORIG; pre-P0 M world. Never reported |
| E4 SS-N/SS-L | end_WG_s8186.json trees/meas "N:every", "L:every" | Reusable after re-analysis | Certificates only for DUAL; compute them for differing trees (under 5 job-h) |
| E4 UW, FQ | E4b e4b_*.jsonl (first freeze), phaseH e4b_w (X240, flat-M) | New | They change intraday decisions, so a closed loop is needed |
| E4 psi | phaseF f1_e14_*, e14_sweep.md (X240, 8 M days); phaseH e14_v* | New | Closed loop |
| E4 D3 justification | phaseS d1/d3_* (96 each), S8_REPORT.md; DD3 pilot (exp/dd3_pilot_20261217) | Reusable as is (appendix) | VAL0/W1 loops; development evidence for removing Climb |
| E4/E3 mechanism | x5_WG rows (AIM_LOG, hourly cost, kWh, homes) | Reusable after re-analysis | probing_purchase.py / attention_check.py compatibility UNVERIFIED |
| E5 Algorithm 1/2 cells on proposed data | end_WG_s8186.json (SS-N, DUAL) | Reusable after re-analysis | Offline replay on fixed data is valid |
| E5 SB/builders on probed data | diagnostics/probed_baselines.py (on the WG checkout) | Partial rerun | Set eta = 120 explicitly |
| E5 history | runs_final.tgz runs/H/e13_x4..x7 (48 each, 92f038f) | Unnecessary | X240 days, pre-P0 world |
| E6 noise, cables | runs/H/e10_noise*, phaseJ e6_cable05/2 | Partial rerun | X240 |
| E6 unmetered | hidden_S81 (36, S), hidden_dev (12); runs/H/e5_day (12) | Partial rerun | No WG row; `--hidden` with WG UNVERIFIED |
| E6 participation, price, budget | runs/H/e14_share20/60, price05/2, v2000/5000/80000, k23 | Full rerun | X240, pre-P0 |
| E6 state of charge and delivery | phaseF F1, runs/H/f1_* (incl. f1_e7 on 91-92); EXPERIMENTS.md:1915 | Partial rerun (tool reuse) | battery_replay wrapper vs D3/P0 UNVERIFIED |
| E6 solver, N1 | WG solve logs; TABLES.md N1 (72 rows, exact.jsonl at bfdb23f) | Solver: re-analysis. N1: cheap recheck | N1 predates the r, x units fix and P2 |
| E6 PF 0.95 | phases B/J *_095 | Unnecessary | Q is measured; cite as an X240 sensitivity |
| E7 91-92 | ~/runs/C e7_*, phaseH e7_*, e7r_* | Unnecessary for WG | Seen; X240 confirmation only |
| E7 93-94 | None (no s93/s94 rows in the repo; tags only freeze-20261204/06/13; the server not checked) | New (P4) | CONFIRM still names 91-92 (main_cases.py:1304); a new amendment is needed |
| E7 EDP | e15_3ph_81 (10), e15_more_81 (6), e15_d6_81b (12), e15_x5_81b (12), e15_lad_d8_81 (14), e15_pd_d8_8283 (28), e15_span16 (14), e15_d6_A (14), e15_x5_M (14); X240 | Full rerun (subset) | Layouts and generators reusable; the owner session's files |
| Certificates | wrong_cert_check outputs in every chain; cert_gaps stored in every row | Reusable after re-analysis | Plain H, m = 4.6, local; count distinct (case, line); the m-sensitivity needs no rerun |
| Paper text | procedure.tex v20 (X240), algorithms.tex, tables_frozen.tex | Unnecessary as results; rewrite | See R10 |

## 5. Required reruns and new experiments

**Unit costs** (job-h per case), from the rows:

| Step | Cost per case | Basis |
|---|---|---|
| WG 8 + 0 | 0.30 | d8_WG_s81: 4.84 / 16 |
| WG 6 + 0 | 0.40 | d6_WG_s81: 6.35 / 16 |
| WG 5 + 0 start | ~0.6 | starts_OPT_s81 7.92 / 16 = 0.50, × ~1.2 (estimate) |
| D3 day including the superseded VAL0 end | 0.57-0.71 | x5_OPT_s81 9.05 / 16; x5_OPTW0_s81 11.34 / 16 |
| DUAL with WG loop + certificates | ~0.4 | OPT 4.98 / 16 = 0.31 with certificates on 1/16 only, × 1.2, plus certificates |
| Closed-loop day + DUAL from stored starts | **~1.05** | Sum of the two above |
| No-order day + DUAL | ~0.8 | No order MIQPs; UNVERIFIED |
| Random day + DUAL | ~1.2 | 380.2 job-h / 480 days at 8859faa = 0.79, + 0.4 |
| SB-P2 x + 0 with builders | ~0.11 | 10.72 / 96 |
| W0 | 0.25 (8 d), 0.32 (6 d) | OPT-W0 rows |
| W0N / WGB | ~0.31 / ~0.13 | Estimates (no Re-selection / no wide-node MIQP); UNVERIFIED |
| WG 4 + 0 / 3 + 0 | ~0.9 / ~1.1 | Old X240 ratios; UNVERIFIED |
| EDP cases | As main cases | UNVERIFIED (three-phase data, 51-78 customers) |

- **Box model.** About 50 effective job-h per box-hour (56-62 workers, less M2p tails and the slot gate) at $3.44 per box-hour, so about $0.069 per job-h.
- Every new arm gets a seed-81 smoke first (included in A3 or the line).
- Every launch goes through the server coordinator and its board, after your review.

| ID | Exp | Work | Cases | Pri | Depends on | Job-h | Box-h | USD |
|---|---|---|---|---|---|---|---|---|
| R0 | all | WGS PART=full (running; WG + WS chains) | 96 × 2 | P0 | – | ~330 (sunk) | – | – |
| A0 | all | Readouts on PART=full (WG decision table by the R1 rule of c857b2e; DUAL checks; cap_reached; certificate merge; SS certificates; DUAL path audit; certificate calibration with exact CIs and m-sensitivity; headroom-conditioned analysis; solver tables; builder presence; old-random spread; power analysis) | – | P0 | R0 copied | ~8 | ~0.2 | ~1 |
| A1 | E6/E3/E4 | M-set feasibility replay (headroom and state of charge) on WG's 48 M days; CPU only; needs the case data on the server | 48 days | P0 | R0; battery_replay check | ~2 | <0.1 | <1 |
| A2 | E3 | NOORD equivalence smoke (A1_0, M1_0, seed 81) | 2 | P0 | Your review | ~2 | <0.1 | <1 |
| A3 | E4/E7 | Smokes: RAND-H filling rule, RAND-F, EXC (if approved), E15 pipeline under WG/P2/D3/DUAL (2 EDP cases) | ~20 | P0 | Decisions 6, 22; E15 owner | ~10 | 0.2 | ~1 |
| | | **P0 subtotal** | | | | **~22** | **~0.4** | **~2** |
| N3 | E1 | SB-P2 + builders at 5 + 0 | 96 | P1 | – | ~11 | 0.2 | 1 |
| N3b | E1 | RG-t, RNJ-t (proposal): tolerance rule on 81-83, then fixed; on the 8, 6 and 5 + 0 data | 96 × 3 | P1 | Decision 21 | ~5 | 0.1 | <1 |
| N19 | E1 | Regime panel A2s, A1b, A2s3, A2p2 at 8 + 0: WG, SB-P2, builders | 48 | P1 | – | ~20 | 0.4 | 1 |
| N4 | E3/E5 | NOORD 5 + 1 + DUAL (cap_day 0 on copies of starts_WG) | 96 | P1 | A2; A1 outcome | ~80 | 1.6 | 6 |
| N5 | E4/E5 | RAND-H 1-5 + DUAL (filling rule registered first) | 480 days | P1 | x5_WG; Decision 6; A3; A1 outcome | ~575 | 11.5 | 40 |
| N6 | E5 | SB-P2 + builders on NOORD (eta 120), proposed and RAND-H 1-5 data | 96 × 7 | P1 | N4, N5 | ~75 | 1.5 | 5 |
| N7 | E7 | EDP own loads (14) + FIEEE (2): WG + SB-P2 + builders at 8 + 0; 6 + 0, 5 + 0 starts, 5 + 1 + DUAL and NOORD on the 14 | 16 | P1 | A3; E15 owner agreement | ~60 | 1.2 | 4 |
| | | **P1 subtotal** | | | | **~826** | **~16.5** | **~57** |
| N1 | E2 | One batch: WG-r2, W0, W0N, WGB, SB-P2 at 8 + 0 and 6 + 0, interleaved, pinned workers | 96 × 5 × 2 | P2 | Decision 5 | ~230 | 4.6 | 16 |
| N8 | E1/E3 | WG + SB-P2 at 4 + 0 | 96 | P2 | – | ~97 | 1.9 | 7 |
| N9 | E3/E1 | WG 3 + 0 starts (eta 72) + 3 + 1 days + DUAL; SB-P2 3 + 0 | 72 | P2 | Decision 7 | ~163 | 3.3 | 11 |
| N10 | E4 | UW (STAKES=0) | 96 | P2 | starts_WG | ~100 | 2.0 | 7 |
| N11 | E4 | FQ (SWITCH_MARGIN=1e9) | 96 | P2 | Decision 8 | ~100 | 2.0 | 7 |
| N12 | E4 | psi 5000 and 80000 | 2 × 96 | P2 | Decision 9 | ~200 | 4.0 | 14 |
| N24 | E4/E5 | RAND-F 1-2 + DUAL | 192 days | P2 | Decision 6; A3 | ~230 | 4.6 | 16 |
| N25 | E4/E5 | EXC + DUAL (proposal) | 96 | P2 | Decision 22; code; A3 | ~105 | 2.1 | 7 |
| N6b | E5 | SB-P2 + builders on RAND-F and EXC data | 96 × 3 | P2 | N24, N25 | ~30 | 0.6 | 2 |
| N13 | E3/E4 | Closed-loop noise band: re-end the equal-start OPT/OPT-W0 days with the WG loop; if fewer than 48 such cases, repeat the WG day on 48 | ≤ 96 | P2 | R0; OPT86 copied | ~75 | 1.5 | 5 |
| | | **P2 subtotal** | | | | **~1,330** | **~26.6** | **~92** |
| N14 | E6 | Noise 2× and 4×, 8 + 0, WG + SB-P2 | 2 × 48 | P3 | – | ~40 | 0.8 | 3 |
| N15 | E6 | Cables 0.5× (48), 2× (16), 8 + 0 | 64 | P3 | – | ~25 | 0.5 | 2 |
| N16 | E6 | Unmetered-load twins, 8 + 0 | 36 | P3 | `--hidden` check | ~15 | 0.3 | 1 |
| N17 | E6 | Participation share 0.2, 5 + 1 | 48 A | P3 | starts_WG | ~50 | 1.0 | 3 |
| N18 | E6 | Delivery and state-of-charge table (A from logs; M after A1) | 96 days | P3 | A1 | ~5 | 0.1 | <1 |
| N20 | E7 | EDP M twins (development loads): 6 + 0, 5 + 0, 5 + 1 + DUAL, NOORD | 14 | P3 | N7 | ~45 | 0.9 | 3 |
| N26 | E6 | N1 exactness recheck at the current code | 72 rows | P3 | – | ~5 | 0.1 | <1 |
| | | **P3 subtotal** | | | | **~185** | **~3.7** | **~13** |
| N21 | E7 | WG standalone (standalone_opt + select_price) equivalence | – | P4 | Freeze decision | ~10 | 0.2 | 1 |
| N22 | E7 | 93-94: WG 8/6/5 + 0; 5 + 1 + DUAL; SB-P2 + builders; W0, W0N, WGB at 8 + 0 and 6 + 0; NOORD; RAND-H × 5; RAND-F × 2; transfer cells; repeat day on 16 | 32 | P4 | Freeze, tag, amendment with power analysis, your approval | ~480 | 9.6 | 33 |
| N23 | E7 | EDP hold-out (7 unseen feeders × 2 draws): 8/6/5 + 0, 5 + 1, NOORD, SB-P2 | 14 | P4 | Registered with the amendment | ~50 | 1.0 | 3 |
| N27 | E7 | New synthetic layouts (proposal): 8 layouts × A/M × seeds 93, 94 | 32 | P4 | Decision 15; rule registered before the freeze | ~250 | 5.0 | 17 |
| | | **P4 subtotal** | | | | **~790** | **~15.8** | **~54** |
| | | **Minimum total (new)** | | | | **~3,150** | **~63 (≈ 76 with gaps)** | **~$217 (≈ $260)** |

**Contingency.** If A1 shows a material share of infeasible M orders and you approve a resource-model correction (Decision 20), every M closed-loop day becomes a full rerun. That includes PART=full's 48 M days and the M halves of N4, N5, N10-N13, N24 and N25. It would add about 650 job-h (about $45). This is why A1 runs before P1.

**Launch order after your review.**
1. P0: readouts (A0) once PART=full lands; then A1, A2, A3.
2. P1, one batch, about 17 box-hours:
   - the passive jobs N3, N3b and N19, and the closed-loop jobs N4 and N7, in parallel;
   - then N5;
   - then N6.
3. P2, about 27 box-hours:
   - N1 (passive) alongside the closed-loop N10-N12, N24 and N25;
   - then N8, N9, N13 and N6b.
4. P3, about 4 box-hours.
5. P4 only after the freeze, about 16 box-hours.

Nothing touches seeds 93-94 before step 5. The box also carries OPT86 and the P2 study until they end.

**Extended additions** (if resources permit):

| ID | Work | Job-h |
|---|---|---|
| X1 | 7 + 1 vs 8 + 0 (7 + 0 starts at eta 168, days, DUAL, SB-P2 at 7 + 0) + E5 cells at 7 + 1 | ~170 |
| X2 | The other low-data rung: 4 + 1 vs 5 + 0 on all 96 cases (the 4 + 0 starts also serve E1's 4 + 0; equivalence with main_cases 4 + 0 UNVERIFIED) | ~190 |
| X3 | psi 10000 and 40000 on 96 | ~200 |
| X4 | Regime panel at 6 + 0, 5 + 0 starts and 5 + 1 (48 A cases) | ~100 |
| X5 | WG without swaps / without loop polish, 8 + 0 and 6 + 0 | ~80 |
| X6 | WG under BIC at 8 + 0 and 6 + 0 (only if the theory needs it) | ~70 |
| X7 | Noise 0.5× and 8×, share 0.6, a probing day with an unmetered load (12) | ~90 |
| X8 | EDP A twins and seeds 82-83 (passive + 5 + 1) | ~70 |
| X9 | A feeder above 100 customers (scalability; runtime UNVERIFIED) | ~20 |
| X10 | UW and FQ on 93-94 | ~70 |
| X11 | Seeds 95-96 confirmation, only if the power analysis asks for it (proposal; test-pool size UNVERIFIED) | ~480 |
| X12 | WGB and W0N on probed data (E5 labelled rows) | ~45 |
| X13 | RAND-F repetitions 3-4 | ~230 |
| | **Extended additions** | **~1,815** |
| | **Extended total** | **~4,970 job-h, ~100 box-h (≈ 120 with gaps), ~$340 (≈ $410)** |

The draft's X6 (a full repeat of the proposed day) is dropped. N13 and the repeat day in N22 cover the closed-loop noise band.

## 6. Proposed paper tables and figures

**Main text.** Each table shows the development (81-86, descriptive) and confirmation columns side by side once P4 exists; the inferential statements come from the confirmation.

| ID | Content | Question it answers |
|---|---|---|
| T1 | Cases and provenance: networks (meters, cabinet lines, widths), A/M roles, participants and resource model, seeds and roles (development, seen, confirmation), real vs simulated vs assumed, dependence units, selection history | What was evaluated, and how independent and how selected are the cases? |
| T2 | E1 at 8 + 0 (and 6 + 0): rnj, rg (and rg-t, rnj-t if approved), oracle (labelled), SB-P2, WG; A / M / pooled; true cabinet lines present in any builder tree | Does Algorithm 1 beat existing methods under identical observations? |
| F1 | MAST vs days (3-8 + 0) for WG, SB-P2 and the builders, with the x + 1 points (3 + 1, 5 + 1, NOORD 5 + 1; 7 + 1 if run) | How data-efficient is it, and where does a probing day sit on that curve? |
| T3 | E2 chain from one batch: WG, W0, W0N, WGB, first tree, SB-P2 at 8 + 0 and 6 + 0, with discovery (true cabinet lines lost) and suppression (false lines avoided) split by cabinet and no-cabinet cases | What does each component contribute, and what does it trade? |
| T4 | E3: 5 + 0, 6 + 0, NOORD, 5 + 1 with the decomposition (dual start, excitation, integration); 3 + 1 vs 4 + 0; headroom-conditioned fixes | Is a probing day worth more than a passive day, and is the gain due to the orders? |
| T5 | E4: proposed vs RAND-H and RAND-F (matched realised spend), EXC if approved, SS-N, UW, FQ; spend, kWh, homes and Σ absolute power change columns | Does targeting matter, and which parts of Algorithm 2 carry it? |
| F2 | Cost-accuracy: MAST and certified lines vs realised CNY (psi 0 / 5000 / 20000 / 80000), the RAND, EXC and UW points at their realised CNY, 6 + 0 at 0 CNY | What does each CNY buy, and do the baselines reach the curve? |
| T6 | E5 transfer matrix | Is the value in the data, in the algorithm, or in the closed loop? |
| T7 | Certification across E1, E3, E4, E7: precision with exact 95% CIs, coverage (certified/found, certified/true), coverage by evidence band, m-sensitivity; wrong certificates as distinct cases with their cause | How reliable is the local certificate, and where is it silent? |
| T8 | E7, split into new realisations (93-94) and unseen structures (EDP hold-out, new layouts); EDP retained; FIEEE | Does it hold on new realisations and on unseen layouts, and where does it fail? |

**Supplement.**
- Settings and time limits, including R1, R5 and R11.
- N1 exactness and scaling.
- Solver reliability (node and order MIQPs; "proved only" sensitivities).
- Error census on WG trees (data / search / selection).
- The other 7 builders, their median and the lowest-H builder.
- Regime panel details.
- Robustness table (E6).
- Unmetered load.
- Participation, M-set feasibility, state of charge and delivery.
- Local-refinement attribution.
- Hourly mechanism figure: questions toward the truth, leader changes, purchases.
- Noise bands (Algorithm 1 and closed loop).
- Decomposition step (a), the eta horizon.
- SS-L.
- P2 vs ORIG/BIC (D level, labelled).
- "Where the node price is charged" (W2/OPT, WS vs WG).
- D3 vs Climb (phase S8, DD3).
- DUAL path audit.

**Development only** (a short appendix paragraph at most):
- The X240 → XD → VAS → VAL0 → VLP → VLPE → W history (phases B-S).
- tables_frozen.tex.
- The 480 VAL0-world random days.
- E4b with old weights; the E13/E14/F1 X240 rows.
- Crossing-tree trees.
- The theory-branch diagnostics.

## 7. Minimum sufficient programme and extended programme

**Minimum** (supports every claim C1-C6 at least once; about 3,150 job-h, about $260 with gaps; about $230 without the three proposals):
- P0: PART=full + readouts (A0); M-set feasibility (A1); NOORD smoke (A2); baseline and EDP smokes (A3).
- E1: 8, 6, 5, 4 and 3 + 0 (N3, N8, N9); regime panel (N19); fair-tolerance builders if approved (N3b).
- E2: one-batch chain WG-r2, W0, W0N, WGB, SB-P2 + first tree (N1).
- E3: 5 + 1 decomposition with NOORD (N4); 3 + 1 vs 4 + 0 (N9); noise band (N13).
- E4: RAND-H × 5 with matched spend (N5); RAND-F × 2 (N24); EXC if approved (N25); SS re-analysis; UW, FQ and psi × 2 on 96 cases (N10-N12).
- E5: the matrix at 5 + 1 (N6, N6b).
- E6: A1, N14-N18, N26.
- E7: EDP retained with probing (N7 in P1, N20); P4: standalone check, 93-94, EDP hold-out, new layouts if approved (N21-N23, N27).

**Extended** (X1-X13; about +1,815 job-h, about +$150 with gaps):
- The 7 + 1 rung and the other low-data rung.
- More psi values.
- The regime panel under probing.
- Local-refinement and BIC arms.
- More robustness points, EDP A twins and seeds 82-83, a larger feeder.
- UW and FQ on 93-94; seeds 95-96 if the power analysis needs them.
- Labelled intermediate rows in E5.
- More RAND-F repetitions.

**If you must cut further** (in this order):
1. Drop EXC (N25) and keep the claim as "targeted vs random".
2. RAND-F to 1 repetition.
3. psi at one value (80000).
4. Move N9 (3 + 1) to the extended programme and keep 4 + 0 in E1 only.
5. New layouts (N27). Then the structural claim rests on the 7 EDP hold-out feeders alone.

Never cut A1, NOORD, RAND-H, the EDP probing rung (N7) or the 93-94 confirmation.

## 8. Critical review

**What the 96-case WG run can and cannot decide.**
- It can decide:
  - WG vs OPT, OPT-W0 and W1 at 8 + 0 and 6 + 0 on 96 cases (the registered R1 rule against OPT). Report 82-86 separately, because seed 81 chose WG on 3 deciding cases (EXPERIMENTS.md:5212-5218).
  - WG's 5 + 1 vs 6 + 0.
  - WG's 5 + 1 vs OPT's and OPT-W0's (once OPT86's days are copied).
  - WS vs WG.
  - The single-start ablation and the DUAL path audit.
- It cannot decide:
  - whether the 5 + 1 gain is excitation (no NOORD);
  - targeting vs random;
  - transfer;
  - closed-loop noise (one run);
  - M-set feasibility;
  - generalisation beyond the 4 networks.
- WG vs D compares P2 with ORIG, so the penalty is confounded with price placement.
- Earlier differences between node-price placements were small. OPT vs OPT-W0 at 8 + 0 was 10 better / 7 worse, p = 0.32 (EXPERIMENTS.md:4957), and at 6 + 0 D led OPT (:4967). **The paper's claims must not depend on the WG/OPT/W1 choice.**
- The programme's structure is the same for any of the three, but two things change with the arm:
  - the meaning of E2's regularisation row (price at generation for OPT/W2, price at Re-selection for WG);
  - the DUAL interaction (R4), which is specific to WG.

**Missing controls (now in the plan):**
- NOORD, with an equivalence smoke under P0, as C3b's comparator.
- Matched-spend random with 5 repetitions and a free-timing random arm.
- A question-agnostic excitation baseline (proposal).
- Fair-tolerance latent-tree builders (proposal) and builder line-presence metrics.
- An in-batch E2 chain with a WG repeat; WGB (a clean node-search ablation; SB differs in 6 or more settings); W0N.
- A closed-loop noise band and a repeat day in the confirmation.
- One eta convention across transfer cells.
- An M-set feasibility replay.
- The regime panel.
- A DUAL path audit.
- Headroom-conditioned and truth-as-candidate analyses.
- A power analysis.
- Unseen-structure tests: the EDP hold-out, and new layouts (proposal).

**Weak claims and how the plan words them:**
1. **Generalisation.** All main cases and 93-94 use the same 3 cabinet structures plus a control. 93-94 therefore test new realisations only. Unseen structures come from the EDP hold-out (7 single-cabinet feeders) and, if approved, the new synthetic layouts. The regime panel and the dropped layouts add no structures.
2. **Real feeders.** X240 reached 66.8% on 14 EDP cases vs about 98% on the main cases. With the feeders' own loads, 5 + 1 was about level with 6 + 0 (63.3% vs 62.3%; 4 better, 2 equal, 8 worse). With development loads on the same layouts it was clearly better (A 68.8% vs 58.9%, 7/5/2; M 65.0% vs 56.5%, 11/2/1; EXPERIMENTS.md:777-783). WG may not close the passive gap, and real loads may weaken the probing gain. That is why N7 (including 5 + 1 and NOORD) sits in P1: it could change the paper's framing before any freeze.
3. **Baselines.**
   - The builders are near-binary on noisy data (RNJ contracts edges below 1e-10; RG uses eps 1e-9 × median depth). The truth-chosen best builder scores 17.5% MAST at 8 + 0 (EXPERIMENTS.md:4936). Only 7 of 120 true cabinet lines appear in any builder tree.
   - SB-P2 finds 0 of 120 and is an internal ablation.
   - Without fair-tolerance rows, C1 shows mainly that a vote pool lacks cabinet lines. The paper must say so.
4. **C2.** "Each component is necessary" is too strong for regularisation: W0 finds more cabinet lines (105 vs 103) but has more false lines (30 vs 19), mostly in M2p and the no-cabinet controls. The claim is a trade-off.
5. **C3 and C4 depend on the M set.** A is near the ceiling (OPT A 98.8% at 8 + 0, EXPERIMENTS.md:4934). The M-set resource model is the least enforced (R6). A1 is the gate.
6. **C4's meaning.** Against RAND-H alone, a win shows within-hour allocation. RAND-F adds timing. Only EXC (or UW, with its spend caveat) addresses "question targeting".
7. **C5 floor effect.** See the pre-specified null reading in E5.
8. **Objective vs accuracy.** WG's price is outside H, while DUAL and the certificates use plain H (R4). The theory branch reportedly finds that a global H minimiser recovers at most 60 of 96 references against 66 for XD (origin/codex/topo-theory-20261215, 89d3073). The fact check did not find that figure: UNVERIFIED. The paper must not claim that the method succeeds because it minimises H.
9. **Certificates.** Coverage is modest: OPT certified 60 of 103 found cabinet lines at 8 + 0 and 34 of 88 at 6 + 0 (EXPERIMENTS.md:4946, 4962-4963). With about 60 certified lines, 0 or 1 wrong gives an exact 95% upper bound of roughly 5-9%. The certificate is local (one-edit alternatives), model-conditional, and m was set on development seeds. One noise-induced wrong certificate (M2p_1 s86) recurs in every arm, so certificates are not independent across arms.

**Confounders and threats to validity:**
- **5 + 1 vs 6 + 0.** Eta horizon (120 vs 144 h; per-line price differences of -0.017 to +0.043 H on s81), dual start (S0: +27 meters on VAL0 days, phaseS/S0_REPORT.md:15-17, 48) and leader tracking. NOORD separates them once A2 passes.
- **Random baseline.** Under-spending (pooled 67.9% A, 79.3% M), the copied proposed hours, the menu filtered by the proposed trees' voltage bands, and variance across repetitions. Matched CNY is not matched excitation, so report kWh, homes and Σ absolute power change.
- **Shared structure.** Twins share customers, start day and noise. 96 cases are not 96 independent networks.
- **Development reuse.** Seed 81 set the layouts, cabinet r, load scale, solver limits and Algorithm 2's settings. m (ln K by role, phase R) and psi were tuned on development seeds. 82-86 informed WG.
- **Solver.** Wall-clock time limits with Threads=1 (R11). The order MIQP hits 20 s in most M hours. Reused controls come from other periods, so E2 is rerun in one batch.
- **Resource model.** M rooms ignore the battery's own dispatch; the state of charge is untracked (R6, A1).
- **Physics.** Main cases use balanced single-phase AC. EDP uses three-phase LinDistFlow. Neither has both nonlinearity and unbalance, so model mismatch is understated. The exact sweep for the hold-out is a proposal.
- **Statistic choice.** Meter-sum tests are driven by catastrophic cases, and sign tests by ties. The primary statistic is fixed per hypothesis (section 3.8).
- **Misconfiguration.** P2, eta and D3 are environment variables or switches (R1). Reading x5 instead of DUAL gives a hybrid (R2).
- **The 3 + 1 rung** covers 72 of 96 cases; the hardest side-by-side layouts are missing.
- **Durability.** The 82-86 control rows exist only in the scratchpad mirror and on the server. the PC has no runs folder, and the random rows exist only in runs_mirror tgz files.

**Redundant experiments dropped from the main programme:**
- WS, W2/OPT and W1 as main arms.
- All X/XD/V lineage ablations.
- E4b's old-weight arms.
- price05/price2 (equal to psi).
- PF 0.95 reruns.
- The E13/E14/F1 X240 rows as evidence.
- The phase Q random rows (kept only for a development spread estimate).
- 91-92 reruns.
- E6's separate observation-length row.
- The first tree as an E1 row (it moves to E2).
- The draft's X6 full repeat day.
- Multi-day probing (it needs DUAL inside probe_cert first).

## 9. Decisions needed from you (each with a recommendation)

1. **WG adoption rule after PART=full.** Recommend: apply the registered R1 rule (c857b2e) against OPT at 8 + 0 and 6 + 0 on 96 cases, with 82-86 reported separately, and read 5 + 1 as secondary. If WG fails, choose OPT or W1 (P2). The programme's structure does not change; E2's regularisation row and R4 do.
2. **WG's price definition.** Recommend: accept it as implemented, as an admission rule for newly selected generated lines in the Re-selection. First-tree and T_L^0 lines are unpriced; DUAL, rival tests and certificates use plain H. Read the DUAL path audit (A0). Decide only at the freeze whether DUAL should compare penalised values (that would be a method change).
3. **The superseded VAL0 day end in day_replay.** Recommend: keep it for now (no code change; about $15 over the programme). Decide at the freeze whether to move DUAL into probe_cert and the standalone.
4. **Certificate reporting.** Recommend:
   - truth-indexed per cabinet line, plus the full false-line check;
   - precision with exact 95% CIs, coverage (certified/found, certified/true) and coverage by evidence band;
   - an m-sensitivity from the stored cert_gaps;
   - wrong certificates counted as distinct (case, line);
   - merge the x5 wrong-cert output at 5 + 1; recompute certificates for reused trees with a load leaf.
5. **Ablation arms and the E2 batch.** Recommend: approve W0N (`select=False`) and WGB (`wide_node_miqp=False`) as ablation arms, not method variants. Run them with WG-r2, W0 and SB-P2 in one batch with pinned workers, registered before any row.
6. **Random baselines.** Recommend:
   - RAND-H with a registered baseline-only filling rule (target median day spend ratio ≥ 0.95; seed-81 smoke first) and 5 repetitions;
   - RAND-F (free timing, same daily CNY) with 2 repetitions;
   - a spend-adjusted reading on the psi curve;
   - per-case spend ratio, kWh, homes and Σ absolute power change reported.
7. **Low-data rung.** Recommend: 3 + 1 vs 4 + 0 on the 72 feasible cases, as you asked, with A2p/M2p reported as "noise estimate undefined at 72 h", and your 2026-12-06 switch to 4 + 1 vs 5 + 0 disclosed. Alternative: 4 + 1 vs 5 + 0 on all 96 cases (about 190 job-h; the 5 + 0 comparator exists). Choose one for the minimum; the other goes to the extended programme.
8. **FQ semantics.** Recommend: `SWITCH_MARGIN=1e9` only (questions fixed at hour 0; the leader may switch within the set).
9. **psi grid.** Recommend: 5000 and 80000 (with 20000, and 0 = NOORD) on all 96 cases; 10000 and 40000 extended.
10. **eta convention.** Recommend: ETA_HOURS = 24 × passive days at every x + 1 (72, 96, 120, 168), asserted in every preflight. All E5 cells use eta from the 120 passive hours, including SB-P2 on the 6 + 0 data.
11. **Statistics.** Recommend:
    - blocks of (network, seed, draw) with A/M twins paired;
    - a primary statistic fixed per hypothesis (a stratified permutation test on block means of per-case MAST differences, with a block bootstrap CI on pooled MAST);
    - development p-values descriptive;
    - Holm across H1-H7 on the confirmation only;
    - a power analysis before the amendment.
12. **Confirmation design (P4).** Recommend: 32 cases on 93-94 with WG, SB-P2 and builders at 8/6/5 + 0; 5 + 1 with DUAL; the E2 arms at 8 + 0 and 6 + 0; NOORD; RAND-H × 5; RAND-F × 2; transfer cells; and a repeat day on 16 cases. Predictions and the power analysis go in a WG amendment before any row. Update CONFIRM (main_cases.py:1304) in the tagged code. Add seeds 95-96 only if the power analysis shows that a primary hypothesis is under-powered (proposal). No access before your approval.
13. **Standalone.** Recommend: extend standalone_opt (272bf45) with a `select_price="gen"` node-price option and check equivalence against the WG rows before P4.
14. **External validation.** Recommend:
    - rerun the 14 retained EDP cases + FIEEE with WG in P1 (N7, including 5 + 1 and NOORD with the feeders' own loads), coordinated with the E15 owner; the M twins in P3;
    - report FIEEE and F36 as difficult cases;
    - register the 7 never-used non-Stage-M feeders as an unseen-layout hold-out, stating that all are single-cabinet and 4 carry ill lines;
    - proposal: generate the hold-out data with the exact four-wire sweep if the E15 code supports it (UNVERIFIED), or add one sensitivity with it.
15. **Unseen synthetic structures (proposal, N27).** Recommend: approve 8 new layouts drawn by a registered rule under new names, run only in the confirmation (about 250 job-h). This reverses the draft's recommendation: without them, structural generalisation rests on 7 single-cabinet EDP feeders. It is a data-generation addition in the tagged code, not a method change.
16. **P2 vs ORIG/BIC.** Recommend: supplement only, from the P2 study's D-level rows once they are complete. A WG BIC run only if the theory section needs an empirical check.
17. **Local refinement.** Recommend: pass-log attribution first; swap and polish arms only if they change final trees materially.
18. **Durability.** Recommend: commit the mirrorW 82-86 control rows (OPT, OPT-W0, W1, SB-P2) and the WGS rows into phaseW before the P1 launch. The scratchpad can be cleared.
19. **Paper framing.** Recommend: organise by C1-C6. Node-price placement (OPT/W2, WS, WG) appears once, as E2's regularisation row plus one supplement table.
20. **M-set resource model (new).** Recommend: run A1 before any P1 closed-loop batch. If the infeasible share of ordered M kWh is material (threshold to set with you, for example above 5%), correct the room to the battery's headroom and track the state of charge (a resource-model fix under your realism rule, not a method variant). Then rerun the M closed-loop days (contingency about 650 job-h). If it is small, report it as a limitation with the number.
21. **Fair-tolerance builders (proposal).** Recommend: approve RG-t and RNJ-t. The tolerance is chosen on seeds 81-83 by a registered rule (for example, the value maximising line F1 there), then fixed, and reported beside the as-implemented rows. Cost is negligible.
22. **Question-agnostic excitation baseline EXC (proposal).** Recommend: approve it as a labelled baseline in P2 if you want C4 to claim "question targeting" rather than "targeted vs random". It needs new baseline code and a smoke (about 105 job-h + 30 for E5). If not approved, word C4 as "targeted vs random at matched spend".
23. **Solver reproducibility.** Recommend: keep wall-clock limits (changing to Gurobi WorkLimit would change the reference rows). Pin worker counts for every paired batch and the confirmation, and add "proved only" sensitivities. Reconsider WorkLimit at the freeze only if the WG-vs-WG-r2 band shows material solver-load sensitivity.

## Appendix A. Review changes

### A.1 Fact-check corrections applied (verifier)

| Item | Draft | Final |
|---|---|---|
| Priced Re-selection (REFUTED) | "A priced Re-selection and a loop polish in all 63 passes" | Re-selection and loop polish in all 63 passes; a price was charged in 36 (15 + 21), the passes that added lines; the other 27 re-selected unpriced (section 1.1) |
| Random spend | 73.7% / 80.3% of plan; "585 of 1,474 plan hours below 90%"; "VAL0 starts" | Mean day ratios 0.737 / 0.803; pooled 67.9% / 79.3%; 207/240 A and 214/240 M days below 90% (recomputed in this pass with spend_ref.py); the hour count removed; starts VA (81-83) and VAS (84-86) with VAL0 refit, plans from VAS's x5 days |
| EDP hold-out rule | "14 screened feeders with 40-80 customers and a cabinet line" | 33 such feeders; 14 not reserved for Stage M; 7 of those never used; all single-cabinet, 4 with ill lines |
| EDP 5 + 1 framing | "below 6 + 0 on 8 of 14" | Own loads 63.3% vs 62.3% (4/2/8); development loads clearly better (EXPERIMENTS.md:777-783) |
| UW | No caveat | Spend caveat, read on the psi curve (the bound "weights ≤ 1" stated here was wrong: weights reach up to 2 when g_R < 0; corrected 2026-12-18) |
| N1 exactness | Reusable | Rows at bfdb23f predate 7c989bf and P2; cheap recheck (N26) |
| Stress layouts | "Answers layouts dropped" | They share topologies; expect ties; no structural diversity (regime panel) |
| 3 + 1 history | Not mentioned | Your 2026-12-06 switch to 4 + 1 / 6 + 1 disclosed (EXPERIMENTS.md:1919) |
| SB glossary | "no node MIQP" only | S with wide_node_miqp=False: enumeration up to 9 children, swaps, S's end steps, no certificate |
| Costs | N6 ~85; DUAL 0.37 | N6 at 0.11 per run; DUAL ~0.4 (certificates on 1/16 in the OPT basis) |
| Solver load | "under heavier load" | "with 62 vs 52 slots busy; the notes call load a reading, not a fact in the rows" |
| Citations | probe_cert :991, main_cases :631, opt_report :91 | :990, :632, :92-93 |
| Board state | OPT86 and P2 "running" | "Running" as of the board's 2026-12-17 22:55 UTC entry; not checked since |
| Theory figure | Cited | Marked UNVERIFIED (not found by the fact check) |

### A.2 Referee points adopted

1. **Structural generalisation:** new synthetic layouts for the confirmation, as a proposal (Decision 15, N27). The regime panel is not counted as structure.
2. **EDP probing in P1:** the own-load rung (5 + 1, NOORD) moves to P1 (N7), gated by the pipeline check A3. The M twins stay in P3.
3. **M-set feasibility before P1:** A1, with Decision 20 and a costed contingency. The code was checked (households.py:186, 198, 204).
4. **Development p-values descriptive;** Holm on the confirmation only; the 82-86 caveat stated.
5. **Power analysis** in A0, which sets the confirmation size (Decision 12). E2 arms added to the confirmation.
6. **Random:** spend filling, 5 repetitions in the minimum, free-timing RAND-F, and EXC as a proposal. Excitation metrics added. Old 480 days used for a spread estimate (development only).
7. **Fair baselines:** RG-t/RNJ-t as a proposal, and builder line-presence metrics. The 7/120 figure was recomputed in this pass.
8. **DUAL path audit** in A0.
9. **In-batch E2 rerun** with WG-r2 and pinned workers; "proved only" sensitivities.
10. **NOORD equivalence smoke** (A2), and NOORD DUAL as C3b's comparator.
11. **Certification calibration:** exact CIs, coverage bands, m-sensitivity.
12. **Primary statistic fixed per hypothesis,** robust to catastrophic cases; headroom-conditioned analyses.
13. **Model mismatch:** an exact sweep for the hold-out (proposal); noise points anchored to meter classes.
14. **E5:** a pre-specified null reading; the labelled WGB/W0N rows offered (extended).
15. **Durability** before P1.
16. **Redundancy:**
    - E2 framed as a trade-off;
    - UW, FQ and psi on 96 cases;
    - draft X6 dropped (N13 + a confirmation repeat);
    - decomposition (a) and SS-L to the supplement;
    - the first tree moved to E2;
    - E6's observation-length row removed;
    - builder rows condensed (other 7 to the supplement);
    - "not identifiable" reworded.

### A.3 Referee points not adopted, or adopted in part, and why

- **4 + 1 vs 5 + 0 as the main low-data rung:** not adopted as the default, because your request explicitly prioritises 3 + 1 vs 4 + 0. It is offered as the alternative in Decision 7, with the history disclosed.
- **"Primary passive comparator for C3 should be NOORD, not 6 + 0":** in part. NOORD DUAL is C3b's comparator. 6 + 0 stays C3a's comparator, because "a probing day vs a passive day" is the question you posed.
- **"Put confirmation results first in each table":** in part. Development and confirmation columns sit side by side; inference is from the confirmation.
- **Condense builders to one fair row plus the oracle:** in part. RNJ and RG stay named because you asked for them; fair-tolerance versions are added if approved; the other builders go to the supplement.
- **Drop builders on probed data in E5:** not adopted. They cost almost nothing and you listed them; they are reported with the null-reading rule.
- **Gurobi WorkLimit:** not adopted now (it would change the reference rows). Left to you at the freeze (Decision 23).
- **Seeds 95-96:** not added to the minimum. They are conditional on the power analysis (X11), because 93-94 were the confirmation you named and the test-pool size is UNVERIFIED.
- **EXC in the minimum without approval:** not done. It needs new baseline code, so it is a proposal (Decision 22), costed inside the minimum but removable.
- **Referee figure "5 + 1 worse than 6 + 0 on 7 of 14 EDP cases":** the notes give 8 below, 2 equal and 4 above with own loads (EXPERIMENTS.md:443, 783). The final plan uses the notes' figures, with the development-load rows.

### A.4 Rechecked in this pass (read-only)

- `bylayout.py` (referee script) on the 96 OPT, OPT-W0 and SB-P2 rows at 8 + 0:
  - 7/120 cabinet lines in builder trees and in the pool;
  - OPT 103 found, 19 false, 60 certified;
  - OPT-W0 105 found, 30 false, 62 certified;
  - SB-P2 0 found, 32 false.
- `spend_ref.py` on the 480 extracted random rows: the figures in A.1.
- Code:
  - households.py:175-206 (Rooms);
  - main_cases.py:118, 585-611, 618, 632, 1080;
  - builders.py:169, 195, 205;
  - wall-clock limits (miqp.py:51-64, 161; search.py:42; probe_order_exact.py:330);
  - probe_cert.py:239-245, 971-990 (random and no-order branches).
- Notes:
  - CASE_STUDIES.md:61-67, 105-113;
  - EXPERIMENTS.md:777-783, 1915-1919, 4930-4940;
  - SERVER_STATUS.md:155, 159.
