# P0S-2 readout: the P0 server smoke of the merged P0 code (seed 81)

Source: `the PC copy of ~/runs/P0S/smoke2 (runs_mirror/P0S_smoke2)` (193 files). Script `phaseP0smoke.sh` (md5 4f772733, 551 lines;
the copy in the run dir is byte-identical to `node_miqp/P0/phaseP0smoke.sh`). Commit a8d61a54 (exp/p0m_20261218),
clean checkout ~/Topo_P0S2. Run dir on the server ~/runs/P0S/smoke2. Started 2026-12-18T18:54:54Z, ended
2026-12-19T00:06:01Z (`phaseP0smoke.log` lines 1 and 140): about 5 h 11 min of wall time (the script estimated 6-7 h).

Everything in this run is a pipeline check, not a result. The one exception the registration names is D6's spend
gate. All tree numbers below cover 4 cases (or 1 or 2), seed 81, repetition 1.

Integrity: `md5_P0S2.txt` lists 190 files. 187 of them match the mirror. The other 3 (`chain_final.log`,
`logs/md5_all.log`, `phaseP0smoke.log`) were still being written when the hashes were taken. That is expected, and
SERVER_STATUS.md (00:37 UTC entry) records their server md5s. The mirror also holds `md5_P0S2.txt`, `.used` and
`.edpp_starts_ok`, which the md5 step leaves out (190 + 3 = 193).

How the numbers were made: tree measures (MAST meters kept first, then right paths, behind-cabinet paths, cabinet
lines, false lines, exact trees) come from the DUAL records' own `meas` fields, or from `leader_fixed.meas` applied
to the rows' trees (PC, Topo310, under the lock; the scripts and outputs are in `p0report/tools/`). The E2 table also
comes from `arm_compare.py` (`tools/arm_compare_e2.out`).

## Bottom line

- **Every chain exited 0.** All 16 chains and the final chain ended "exit 0" (`phaseP0smoke.log` lines 139-140).
  Every "must" step passed.
- **D6's spend gate FAILED.** The script ran it as an info step, `ratio_gate`, exit 1. On the registered fill
  "repair", RAND-F's median r_S was 0.927, below 0.95 (`logs/ratio_gate.log` lines 21 and 25). RAND-H's median was
  0.960, which passed (lines 27 and 31). EXC's median of 1.000 is reported only, not gated. So the headline "every
  chain exit 0" does not mean the gate passed. EXPERIMENTS.md has already recorded the "D6 amendment (2026-12-19
  ~00:35 UTC)": RAND's procedure must be revised and re-registered before any RAND or EXC row (P1.3). The numbers
  there match this readout.
- **V2 passed on the server.** NOORD equals the passive day, both rebuilt and live, on 4 of 4 dev cases plus the EDP
  F83_0 case.
- **V6 passed.** The RAND-H, RAND-F, EXC and NOORD days, and every other day kind, ran in the battery world class.
- **dualp: 4 of 4 D trees equal P0S-1's**, with the same path and the same H to 3 decimals.
- **EXC: 192 of 192 MILPs proved, 0 stopped**, 1 no-good cut.
- No real Traceback appears anywhere. The 18 "(a Traceback in ...)" notices in the chain logs are all false alarms
  (see "Looks wrong or surprising", item 3).

## V checks: which run covers which

The V1-V7 list is in EXPERIMENTS.md line 5339. The P0S-1 entry (line 5462 ff.) says P0S-1 checked V1, V3 and V7 on
real days, that V2 and V4-V5 hold in unit tests, and that "V2 on the server (NOORD) and V6 ... are in the P0 smokes".

| V | what | P0S-1 | P0S-2 (this run) |
| --- | --- | --- | --- |
| V1 | M orders within the hour's offered range (meter 50 included) | checked (9 of 9 hours within) | checked again in passing: participants_check "M over range" 0 on every ordering day file (RAND-H 435 M orders, RAND-F 422, EXC 646, cmp 409 / 410 / 659, FQ+UW 226, d4 74) |
| V2 | a day without orders = the passive day | unit test only | **checked**: noord_check rebuilt and --live, 4 dev cases plus EDP F83_0 (below) |
| V3 | no battery outside [-P, P] or [0, E] | checked (0, 0, 0) | checked again in passing: "M violations" 0 in every participants check |
| V4 | a meter without a battery offers and delivers nothing | unit test | in passing: "M no room" 0 (no order at a meter without room); the "offers nothing" half only in unit tests |
| V5 | offers use no future information | unit test | unit test only (`test_battery_world::test_v5_*` in the strict list, 619 passed, nothing skipped) |
| V6 | random, EXC and NOORD days go through the same world class | not run | **checked**: every day file's participants check and rows preflight report the world "battery" (RAND-H1, RAND-F1, EXC1, NOORD, the cmp days, FQ, UW: `worlds=battery:4` or `:2`; d4 `battery:2`; EDP `battery:1`) |
| V7 | pytest, rebuild_day = live day, participants and switch checks | checked | checked again: strict P0 pytest list 619 passed, whole suite 1063 passed with 3 deselected; participants checks; the rows preflight on every step; DUAL check (a) on every DUAL'd day (err_new at most 0.0005 H, ok_a True); noord_check's rebuilt = live |

V2 in detail (`logs/noord_check.log` lines 1-5, `logs/noord_live.log` lines 1-8, `logs/edpn_check.log`,
`logs/edpn_live.log`):

- Rebuilt against hour-by-hour simulation: exactly 0.0 in all 4 dev cases and in F83_0.
- Rebuilt against one batch: 5.99e-13 (M2s_0), 1.97e-12 (A2p_0), 2.05e-12 (M2p_0), 5.23e-13 (M2p_1), and 0.0 for
  F83_0. All are below the gate's BATCH_TOL of 1e-11.
- --live: live_orders 0, live_hourly 0.0, live_rebuilt 0.0, and leaders_as_logged 24/24 in all 5 cases.
- Note: V2's own wording in line 5341 says "to 1e-12". Two cases exceed that in the batch comparison (2.05e-12 and
  1.97e-12). The registered NOORD gate and noord_check use 1e-11, and the hour-by-hour comparison, which is how
  probing days are simulated, is exact.

## Chain by chain

Each line shows: what the chain checks, then each step's exit, the key numbers it printed, and whether its check
passed. Every step's check line is appended to its log. The checks were all "check exit 0" unless stated otherwise.

### preflight (`chain_preflight.log` = lines 1-136 of `phaseP0smoke.log`)

**What it checks:** the checkout, environment, inputs, both pytest gates and every step's settings and input rows,
before any chain starts.

All 20 "must" steps exited 0, plus 1 info step that also exited 0:

- **g_env:** Topo311, gurobipy (13, 0, 0), all 5 data paths present.
- **g_inputs:** md5 of P0S-1's 4 files and the 96 starts as registered (ef7130dd, e13fed86, 15b842b9, 8e11d9d4,
  56dc5a42; 4, 4 and 96 rows). The PC copies in `P0/` have the same md5s.
- **g_tests:** "619 passed in 409.61s", strict mode, nothing skipped.
- **g_suite:** "1063 passed, 3 deselected, 21 subtests passed in 514.93s", no skips.
- **g_set_x0:** step x0, passive_days 8, eta None, world battery v1, arms WG,WGB,W0,W0N,SB.
- **g_set_proposed, noord, rand-h, rand-f, exc, fq, uw:** each "step=day passive_days=5 eta_hours=120 world=battery
  v1 kind=...".
- **g_set_end, g_set_start:** passed.
- **g_set_d4start, g_set_d4day:** passive_days 4, eta_hours 96.
- **g_rows_starts:** n=4, `worlds=menus:4`. These are the reused passive starts, which the registration allows.
- **g_rows_days:** n=4, kind=proposed, worlds=battery:4.
- **g_rows_oldend** (info): passed with --allow-meter-reuse.

Result: **PASSED** (line 136). FQ/UW cases chosen as the most question rebuilds: M2p_1 and M2s_0 (line 137).

Cosmetic: the PASSED line (136) was meant to show the two pytest tails. It shows "== check exit 0" instead, because
the check lines were appended to those logs first.

### edpp (`chain_edpp.log`)

**What it checks:** one real EDP probing chain (P1.4's chain through `edp_wg.py`) on F83_0 s81 (n 51).

9 must steps, all exit 0:

- **edpp_starts:** 46 min; start found [True], MAST 51/51 (exact).
- **edpp_srows:** start rows preflight passed.
- **edpp_day:** 66 min; found [True], certified [False], wrong 0; 576 CNY committed (564.4 settled); asks 0.
- **edpp_rows:** passed.
- **edpp_part:** 168 A orders, 0 no room, 0 over room.
- **edpp_dual:** 3876.7 s; path N, H 3637.205, identical T_N / T_L ends; err_new 0.0002.
- **edpp_dcheck:** 1 record, 0 failing check (a).
- **edpp_end:** passed, loop=WG.
- **edpp_wrong:** start 1 tree, day 1 tree; 0 false cabinet lines, 0 wrong.

Result: passed. Trees: start, day end and DUAL end all exact, 51/51.

Solver: the DUAL's node MIQPs on F83 stopped often. On the N path 10 were proved and 6 stopped (gaps in H 1181.5,
265.2, 264.7, 267.8, 264.7, 266.0). On the L path 6 were proved and 2 stopped (264.7, 266.3). All these gaps are far
above m = 4.6. The tree is still exact.

### edpn (`chain_edpn.log`)

**What it checks:** the NOORD half of P1.4's chain, run on edpp's start (D2: rebuilt and live).

It waited for edpp's marker; then 11 must steps, all exit 0:

- **edpn_copy:** 1 NOORD start (cap_day 0).
- **edpn_srows:** kind noord, battery:1.
- **edpn_day:** 92 min; found [True], certified [False], wrong 0; 0 CNY; asks 0.
- **edpn_rows:** passed.
- **edpn_part:** "(NOORD: no order expected)", no orders.
- **edpn_check:** rebuilt 0.0 / 0.0.
- **edpn_live:** live_orders 0, leaders 24/24.
- **edpn_dual:** 4097.4 s; path N, H 3631.307.
- **edpn_dcheck:** 0 failing.
- **edpn_end:** passed.
- **edpn_wrong:** 0 false, 0 wrong.

Result: passed.

WG against noord on F83_0, MAST first:

| | start | day end | DUAL end | settled CNY | cabinet lines found / certified |
| --- | --- | --- | --- | --- | --- |
| proposed | 51/51 | 51/51 | 51/51 | 564.4 | 1 / 0 of 1 |
| noord | 51/51 | 51/51 | 51/51 | 0 | 1 / 0 of 1 |

The start is already exact, so this case cannot separate the two. Solver: N path 16 proved and 7 stopped (gaps
1100.5, 61.2, 276.6, 283.7, 5.3, 235.8, 186.0); L path 7 proved and 3 stopped (3.7, 254.3, 214.5).

### d4 (`chain_d4.log`)

**What it checks:** the 4 + 1 path (D7: eta 96, 4-day starts built from cases), on A1_0 and M1_0 s81.

11 must steps, all exit 0:

- **d4_noise:** 0 of 2 undefined at 96 h.
- **d4_spre:** passed.
- **d4_starts:** A1_0 found [True] in 19 min; M1_0 found [False] in 47 min.
- **d4_srows:** battery:2.
- **d4_pre:** passed.
- **d4_day:** A1_0 494 CNY, asks 0, 20 min; M1_0 520 CNY, asks 3, 32 min.
- **d4_part:** 258 orders (A 184, M 74); 0 violations, 0 over range.
- **d4_rows:** passed.
- **d4_dpre:** passed.
- **d4_dual:** both path N; M1_0 828.9 s.
- **d4_end:** passed.

Result: passed.

| case | start MAST | day end | DUAL end | DUAL cabinet lines | false lines |
| --- | --- | --- | --- | --- | --- |
| A1_0 | 49/52 | 49/52 | 49/52 | 1/1 | 0 |
| M1_0 | 43/52 | 48/52 | 48/52 | 0/1 | 1 |
| total | 92/104 (88.5%) | 97/104 (93.3%) | 97/104 (93.3%) | 1/2 | 1 |

Both DUAL ends reused the day's certificates ("whole tree"): full_wrong 0, and M1_0 has 1 false cabinet line, not
certified. No node MIQP stopped.

### edp (`chain_edp.log`)

**What it checks:** the EDP wrapper: the 16 cases against E15's records, its refusals, an 8 + 0 run, the rows
preflight and the wrong-certificate check.

5 must steps, all exit 0:

- **edp_cases:** "EDP CASES OK: 16 built, 16 checked against E15's records"; every record "equal".
- **edp_refusals:** 4 refusals, as registered: F35 is a reserved hold-out (D14); the wrong commit `--commit 0000000`;
  `mc full`; `--arm=WG` given as one token. No file was written.
- **edp_d8:** F100_0 (n 49) at 8 + 0, 34 min. WG found [True, False], certified [True, False], F1 0.444, extra 2;
  SB found none, F1 0.000, extra 2.
- **edp_d8_rows:** passed.
- **edp_wrong:** 1 WG tree, 0 false cabinet lines, 0 wrong.

Result: passed.

MAST on F100_0: WG 44/49 (path 1/49, cabinet lines 1/2, 2 false); SB 18/49 (cabinet lines 0/2, 2 false). WG's search
took 1960 s, with 2 of 28 node MIQPs stopped (gaps 1161.2 and 66.5 H).

### bt (`chain_bt.log`): the builder_tol smoke

**What it checks:** RG-t / RNJ-t (D21): the grid at 8 days on seed 81, with tol 0 reproducing the stored trees;
choose (refused, then --partial); the table; the refusals; tol 0 on probed data.

8 must steps, all exit 0:

- **bt_refs:** 3 reference md5s as registered.
- **bt_grid:** 16 case-points, 16 reproduced, each "reproduced: 9 of 9" builders.
- **bt_choose_refused:** "not a registration: lengths [8], not [8, 6, 5]; 32 of the 48 tuning case-points missing".
- **bt_choose --partial:** chose rnj 0.32 and rg 0.32, marked PARTIAL.
- **bt_table:** written.
- **bt_refusals:** 4 refusals: a seed outside the tuning set without a committed tolerance file; --probed with
  --grid; an env tolerance on probed data; choose refusing to overwrite.
- **bt_probed_opt:** 2 case-points: A1_0 rnj 0 kept 8/52 and rg 0 kept 11/52; A2p_0 rnj 11/74 and rg 9/74.
- **bt_probed_p0s1:** 4 case-points.

Result: passed.

Pooled MAST over the 16 grid case-points (`bt_smoke_table_d8.md`):

- rnj: 13.7% at tol 0, rising to 45.1% at 0.32.
- rg: 17.6% at tol 0, rising to 39.4% at 0.24 and 0.32. Those two tie at 392 of 996; F1 breaks the tie for 0.32.
- Best of the nine builders per case at tol 0 (truth-selected): 18.1%.

### e2_WG, e2_WGB, e2_W0, e2_W0N (`chain_e2_*.log`)

**What they check:** E2's arms (D5) at 8 + 0 on A1_0 s81, one process per arm, with the x0 rows preflight after each.

2 must steps per chain, all exit 0. Result: passed.

MAST first (`tools/mast_rows.out`, `tools/arm_compare_e2.out`, `logs/e2_readout.log`):

| arm | MAST | right path | behind cabinets | cabinet line found / certified | F1 | extra lines | search s | wide MIQPs (miqp / skipped) | first tree status |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| WG | 51/52 (98.1%) | 49/52 | 34/37 | 1 / 1 | 0.971 | 0 | 320 | 4 / 0 | 2 |
| W0 | 51/52 (98.1%) | 49/52 | 34/37 | 1 / 1 | 0.971 | 0 | 317 | 4 / 0 | 2 |
| WGB | 40/52 (76.9%) | 4/52 | 0/37 | 0 / 0 | 0.914 | 1 | 163 | 0 / 3 | 2 |
| W0N | 35/52 (67.3%) | 24/52 | 24/37 | 1 / 1 | 0.919 | 2 | 325 | 4 / 0 | 2 |

- WG's tree equals W0's tree. On A1_0 the price of the Re-selection changed nothing.
- WGB's wide nodes were skipped, as registered ("skipped" 3), and it missed the cabinet line.
- W0N, which has no Re-selection, found and certified the cabinet line but has 2 false lines.
- All four first trees closed (status 2, criterion 5095.8224). In each arm one "local" first-tree sub-solve stopped
  at about 90 s (status 9).
- All node solves were proved (WG 29, W0 29, W0N 35, WGB 1).
- The nine builders on A1_0 keep 5-8 of 52 MAST meters. rnj 8 and rg 7 match bt_grid's tol-0 row.

### rand (`chain_rand.log`)

**What it checks:** RAND-H repetition 1 on the registered fill "repair", from P0S-1's 4 starts on the plan of P0S-1's
days, then DUAL.

6 must steps, all exit 0:

- **rand-h1:** "fill repair" logged.
- **rand-h1_part:** 715 orders (M 435, A 280); 0 no room, over room, over range or violations.
- **rand-h1_rows:** kind=rand-h, battery:4, fill=repair.
- **rand-h1_dpre:** passed.
- **rand-h1_dual:** written, 4 records.
- **rand-h1_end:** passed.

Result: passed as a pipeline. The spend gate is under final, below.

### randf (`chain_randf.log`)

**What it checks:** the same chain for RAND-F repetition 1 (repair).

6 must steps, all exit 0 (participants: 707 orders, M 422, A 285, all 0). Result: passed as a pipeline.

### exc (`chain_exc.log`)

**What it checks:** EXC repetition 1 at 1 W, then DUAL.

6 must steps, all exit 0 (participants: 921 orders, M 646, A 275, all 0). Result: passed.

EXC's MILPs, read from the rows' hourly "baseline" logs:

- 96 plan hours, 2 MILPs each: **192 of 192 "optimal" (proved), 0 stopped**.
- 1 no-good cut, at M2s_0 hour 5.
- Longest hour 3.97 s; 43.4 s in total.
- The largest bound-minus-objective is 0.00997, within the 0.01 CNY tolerance.
- `ratio_gate.log` line 17 agrees: "EXC MILPs {'proved': 192, 'cuts': 1}".
- At 10 W (cmp): 192 of 192 proved, 0 cuts (`ratio_exc10.log` line 9).

### noord (`chain_noord.log`)

**What it checks:** NOORD copies of the 4 starts, the NOORD day, and the V2 gate (rebuilt and live), then DUAL.

11 must steps, all exit 0:

- **noord_starts:** 4 NOORD starts (cap_day 0); their rows are menus:4, which the registration allows for NOORD's
  copies.
- **noord_srows** and **noord_pre:** passed.
- **noord:** 0 CNY in all 4 cases; asks 0; 35-66 min.
- **noord_rows:** battery:4.
- **noord_part:** no orders.
- **noord_check:** passed (numbers under V2 above).
- **noord_live:** 4 processes, all passed.
- **noord_dpre:** passed.
- **noord_dual:** written, 4 records.
- **noord_end:** passed.

Result: **V2 passed**.

### dualp (`chain_dualp.log`)

**What it checks:** DUAL with the P1 switches (--whole-tree --audit) on P0S-1's 4 proposed days, compared with
P0S-1's end, which was made without the switches. The switches only add logging and the certificate source, so the
trees must not change.

2 must steps plus 1 info step, all exit 0. `dualp_vs_p0s1.log` line 5: "D trees equal to P0S-1 in 4 of 4". Paths
were identical (N, N, L, N), and H was identical in every case: 5478.785, 5434.666, 5425.636, 4921.363.

Result: passed, 4 of 4. Solver: one stopped node MIQP, on M2p_1's N path (generation, pass 0, a node of 20 children,
240 s, gap 26.54 H, above m). The L path was chosen and no tree differs, so nothing rests on that unproved solve.

### fquw (`chain_fquw.log`)

**What it checks:** FQ (FREEZE_QUESTIONS=1) and UW (STAKES=0) days on M2p_1 and M2s_0.

6 must steps, all exit 0:

- **fq_pre, uw_pre:** passed.
- **fquw:** two processes. FQ "asks 0" in both cases, as the check requires.
- **fq_rows** (kind fq) and **uw_rows** (kind uw): passed.
- **fquw_part:** FQ 23 orders, UW 203 orders, all 0.

Result: passed. Day ends (no DUAL in the smoke), MAST first:

| case | start | proposed (P0S-1) | FQ | UW |
| --- | --- | --- | --- | --- |
| M2p_1 | 69/74 | 73/74 | 70/74 (cabinet 1/2, 1 false) | 74/74 exact |
| M2s_0 | 64/68 | 68/68 | 66/68 | 68/68 exact |
| settled CNY (M2p_1 / M2s_0) | - | 747.8 / 687.3 | 72.1 / 84.7 | 730.7 / 707.1 |

FQ spends about 10% of the proposed day's CNY. A day whose questions are never rebuilt has few hours with an open
question, and the proposed order buys only when a question is open. This is a measured outcome, not a failure.

### cmp (`chain_cmp.log`)

**What it checks:** the labelled spend comparisons. These are info steps with no DUAL: RAND-H and RAND-F on the fill
"largest", and EXC at 10 W. (cmp is not arm_compare. The arm_compare table for E2 is under e2 above.)

8 info steps, all exit 0:

- **rand-h1l:** passed; participants 681 orders; rows "fill=largest (the labelled spend comparison)".
- **rand-f1l:** passed; participants 692 orders.
- **exc1w10:** passed; participants 939 orders.

Result: passed. Ratios are under final.

### final (`chain_final.log`)

**What it checks:** the spend readouts, E2's search seconds, the noise screens and the 96 reused starts; then md5.

- **ratio_prov** (must): exit 0, "BASELINE CHECK PASSED" (provenance: plans, plan hours, targets, fills, repetitions).
- **ratio_gate** (info): **exit 1, "BASELINE CHECK FAILED"**.
- **ratio_largest** and **ratio_exc10** (info): both exit 0.
- **e2_readout** (info): exit 0.
- **noise72** (info): exit 0; 24 of 96 undefined without the load (A2p, M2p).
- **noise96** (info): exit 0; 0 of 96.
- **reuse_starts** (must): exit 0; n=96, menus:96.
- **md5_all** (must): exit 0; 190 lines.

The chain ended exit 0.

## D6 spend readout (seed 81, repetition 1)

r_S is the baseline day's settled CNY over the proposed day's; r_C is the same for committed CNY.

Proposed days, the plan source (P0S-1 `x5_WG_bat_s81.jsonl`):

| case | settled CNY | committed CNY | up / down meter-orders |
| --- | --- | --- | --- |
| M2p_1 | 747.8 | 769.3 | 45 / 43 |
| M2p_0 | 722.0 | 752.6 | 51 / 39 |
| M2s_0 | 687.3 | 694.5 | 50 / 52 |
| A2p_0 | 1138.0 | 1215.9 | 147 / 123 |

Every case had 24 plan hours.

Per rule and case. r_S and r_C are from `logs/ratio_prov.log` / `ratio_gate.log` (lines 1-13). Stops, cap-bound
hours, CNY left and up/down counts are recomputed from the rows' hourly "baseline" entries and agree with the pooled
counts in the logs.

| rule (fill) | case | r_S | r_C | stops (target / cap / homes) | cap-bound hours (CNY left in them) | up / down |
| --- | --- | --- | --- | --- | --- | --- |
| RAND-H (repair) | M2s_0 | 0.999 | 1.026 | 8 / 16 / 0 | 16 (388.6) | 55 / 73 |
| | A2p_0 | 0.917 | 0.965 | 2 / 0 / 22 | 0 | 118 / 162 |
| | M2p_0 | 0.926 | 0.974 | 8 / 15 / 1 | 15 (503.2) | 55 / 98 |
| | M2p_1 | 0.994 | 0.995 | 11 / 13 / 0 | 13 (146.3) | 85 / 69 |
| RAND-F (repair) | M2s_0 | 0.924 | 0.974 | 6 / 18 / 0 | 18 (372.1) | 57 / 76 |
| | A2p_0 | 0.931 | 0.985 | 0 / 2 / 22 | 2 (77.3) | 127 / 158 |
| | M2p_0 | 0.913 | 0.933 | 8 / 16 / 0 | 16 (405.6) | 60 / 88 |
| | M2p_1 | 0.998 | 0.991 | 9 / 15 / 0 | 15 (289.0) | 79 / 62 |
| EXC (1 W) | M2s_0 | 0.999 | 0.999 | 15 / 7 / 2 | 7 (5.5) | 107 / 102 |
| | A2p_0 | 0.998 | 0.966 | 9 / 0 / 15 | 0 | 175 / 100 |
| | M2p_0 | 1.000 | 1.001 | 21 / 0 / 3 | 0 | 106 / 104 |
| | M2p_1 | 1.000 | 0.994 | 17 / 2 / 5 | 2 (0.5) | 129 / 98 |
| RAND-H (largest) | M2s_0 | 0.903 | 0.919 | 3 / 21 / 0 | 21 (1068.6) | 60 / 54 |
| | A2p_0 | 0.835 | 0.856 | 3 / 1 / 20 | 1 (133.6) | 133 / 139 |
| | M2p_0 | 0.817 | 0.839 | 0 / 24 / 0 | 24 (1140.1) | 74 / 76 |
| | M2p_1 | 0.859 | 0.860 | 6 / 18 / 0 | 18 (1011.5) | 95 / 50 |
| RAND-F (largest) | M2s_0 | 0.777 | 0.816 | 2 / 22 / 0 | 22 (1291.7) | 76 / 49 |
| | A2p_0 | 0.845 | 0.861 | 0 / 4 / 20 | 4 (462.9) | 143 / 139 |
| | M2p_0 | 0.846 | 0.856 | 4 / 20 / 0 | 20 (669.7) | 67 / 76 |
| | M2p_1 | 0.950 | 0.943 | 4 / 20 / 0 | 20 (861.3) | 84 / 58 |
| EXC (10 W) | M2s_0 | 0.999 | 0.996 | 15 / 7 / 2 | 7 (4.2) | 95 / 96 |
| | A2p_0 | 0.995 | 0.974 | 5 / 0 / 19 | 0 | 170 / 110 |
| | M2p_0 | 1.000 | 0.990 | 17 / 1 / 6 | 1 (2.8) | 121 / 117 |
| | M2p_1 | 1.000 | 0.984 | 18 / 0 / 6 | 0 | 124 / 106 |

Pooled per rule:

| rule | median r_S | quartiles | min | below 0.95 | median r_C | cap-bound plan hours (CNY left) | within 1 W of the cap | repairs | source |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| RAND-H repair | **0.960** (gate passes) | 0.924-0.995 | 0.917 | 2 of 4 | 0.985 | 44 of 96 (1038.1) | 2 of 96 | 217 | ratio_gate.log lines 27-31 |
| RAND-F repair | **0.927 (gate FAILS)** | 0.921-0.947 | 0.913 | 3 of 4 | 0.980 | 51 of 96 (1144.0) | 2 of 96 | 194 | lines 21-25 |
| EXC 1 W | 1.000 (not gated) | 0.999-1.000 | 0.998 | 0 | 0.997 | 9 of 96 (6.0) | 55 of 96 | - | lines 15-19 |
| RAND-H largest | 0.847 | 0.830-0.870 | 0.817 | 4 of 4 | 0.858 | 64 of 96 (3353.8) | 2 of 96 | 0 | ratio_largest.log line 16 |
| RAND-F largest | 0.845 | 0.828-0.872 | 0.777 | 3 of 4 | 0.859 | 66 of 96 (3285.5) | 0 of 96 | 0 | line 11 |
| EXC 10 W | 1.000 | 0.998-1.000 | 0.995 | 0 | 0.987 | 8 of 96 (6.9) | 17 of 96 | - | ratio_exc10.log line 7 |

How to read these:

- **The repair works but not well enough for RAND-F.** It lifts RAND's median r_S from 0.85 ("largest") to 0.93-0.96.
- **Why RAND under-spends in the M cases:** the power cap binds with CNY still unspent. A cap-bound hour is one where
  the CNY left would buy an offer but the cap leaves less room than the smallest offer. Few RAND order hours are
  within 1 W of the cap (2 of 96), against 55 of 96 for EXC.
- **Why RAND under-spends in A2p_0:** the 12-participant limit ("homes" in 22 of 24 hours).
- **Directions:** the repair leans RAND's directions toward "down": RAND-H 313 up / 402 down, RAND-F 323 / 384. The
  fill "largest" gives 362 / 319 and 370 / 322, EXC 517 / 404, and the proposed days 293 / 257. These up/down counts
  are registered to be reported per rule, but `baseline_ratio.py` does not print them; they were recomputed here.
- **No order went over its target:** the largest hour over target is negative for every rule.
- **What the gate means:** RAND's procedure must be revised and registered again before any RAND or EXC row. The D6
  amendment narrowed this to P1.3; the gate's words were "before any P1 row".

## DUAL ends (D2, D4): trees, certificate sources, solver

All DUAL ends ran --whole-tree --audit (`p0` field) with loop WG. ok_a was True everywhere. The first tree status
was 2 everywhere.

MAST meters kept, D at the day end (x5 row) and after DUAL:

| case | proposed, P0S-1 day (DUAL = dualp) | RAND-H | RAND-F | EXC | NOORD |
| --- | --- | --- | --- | --- | --- |
| M2p_1 | 73 -> 74 | 69 -> 73 | 70 -> 74 | 74 -> 74 | 69 -> 70 |
| M2p_0 | 74 -> 74 | 74 -> 74 | 74 -> 74 | 74 -> 74 | 73 -> 73 |
| M2s_0 | 68 -> 68 | 65 -> 66 | 68 -> 68 | 66 -> 66 | 66 -> 66 |
| A2p_0 | 74 -> 74 | 74 -> 74 | 74 -> 74 | 74 -> 74 | 74 -> 74 |
| total (of 290) | 289 -> 290 | 282 -> 287 | 286 -> 290 | 288 -> 288 | 282 -> 283 |
| DUAL: right path / behind cabinets / cabinet lines / false / exact | 290 / 207 of 207 / 8 of 8 / 0 / 4 | 256 / 173 / 7 / 1 / 2 | 290 / 207 / 8 / 0 / 4 | 287 / 204 / 8 / 0 / 3 | 230 / 151 / 6 / 2 / 1 |

The start trees, shared by all kinds, total 279/290. The comparisons cmp ran without DUAL. Their day ends total:
RAND-H largest 285, RAND-F largest 285, EXC 10 W 283.

Certificates. Every DUAL end has wrong 0 and full_wrong 0. Certified true cabinet lines: dualp 3, RAND-H 1, RAND-F 2,
EXC 1, NOORD 0, d4 0, EDP 0 and 0.

The cert_source reason is "whole tree" (the day's certificates reused, plus the full check done in the job) except
where noted below. In those cases DUAL certified D's own tree, in `outcomes`:

- **dualp:** M2p_1 "meter groupings differ".
- **RAND-H:** M2p_1 and M2s_0.
- **RAND-F:** M2p_1.
- **NOORD:** M2p_1.

Solver (node_h: node MIQPs stopped, and their gaps in H; m = 4.6):

| end | N path | L path | certificate | where it matters |
| --- | --- | --- | --- | --- |
| dualp | M2p_1: 1 stopped (26.5) | 0 | 0 | not the chosen path (L); trees equal P0S-1's |
| RAND-H | A2p_0 (17.6), M2p_0 (39.9), M2p_1 (75.5): 1 each | 0 | M2s_0: 1 stopped (16.7) | A2p_0 and M2p_0 chose N, whose trees are exact |
| RAND-F | M2p_1: 2 (68.7, 42.6) | 0 | 0 | M2p_1 chose N, exact tree |
| EXC | A2p_0 (20.5), M2p_0 (62.6), M2p_1 (73.9) | 0 | 0 | N chosen in all three, trees exact |
| NOORD | M2p_0 (74.1), M2p_1: 3 (128.5, 89.2, 62.5) | 0 | 0 | M2p_0 chose N (73/74) |
| d4 | 0 | 0 | 0 | - |
| EDP WG | 6 of 16 (up to 1181.5) | 2 of 8 | 0 | path N, exact |
| EDP noord | 7 of 23 (up to 1100.5) | 3 of 10 | 0 | path N, exact |

### end_WG_P0S1days_s81.json, certificate source records

| case | cert_source.D | false cabinet lines / full_wrong | certified / found / wrong | D tree MAST |
| --- | --- | --- | --- | --- |
| A2p_0 | logged true, "whole tree" | 0 / 0 (cert_source.D.full) | 1 / 2 / 0 (logged_certs) | 74/74 exact |
| M2p_0 | logged true, "whole tree" | 0 / 0 | 0 / 2 / 0 | 74/74 exact |
| **M2p_1** | **logged false, "meter groupings differ"** (no "full" key) | **0 / 0 in outcomes.D[1]** | **1 / 2 / 0 in outcomes.D[1]** | 74/74 exact, path L |
| M2s_0 | logged true, "whole tree" | 0 / 0 | 1 / 2 / 0 | 68/68 exact |

What "meter groupings differ" means, in `p0m/topology_study/experiments/node_miqp/diagnostics/leader_fixed.py`:

- `cert_reuse()` (lines 652-669) compares DUAL's arm tree with the x5 day's logged tree, using
  `meters(tree, n) == meters(T(day["tree"]), n)`: the trees' lines restricted to the metered leaves.
- With `--whole-tree`, a difference returns `(False, "meter groupings differ")` before the load and unmetered-leaf
  checks. So the day's certificates are not reused.
- `job_dual()` (lines 920-936) then runs `certs(model, tree, f)` (lines 128-132). That is node_probe2.outcome on DUAL's
  own tree plus `full_check()` (the full false-certificate check, D4). Its result goes to
  `rec["outcomes"]["D"] = (outcome, {certified, found, wrong, false_cabinets, full_wrong, full})`.
- `rec["cert_source"]["D"]["full"]` is filled only for a reused tree (line 930). For a recomputed tree,
  cert_source.D holds only `logged` and `reason`.
- `full_wrong None` in `dualp_vs_p0s1.log` line 3 comes from the inline info script. It reads
  `cert_source[D].full.full_wrong` only, so it shows None for this case. That does not mean the certificate was left
  unchecked.

Here, D's M2p_1 tree (path L) is exact: 74/74, both cabinet lines, no false line. The day's own VAL0 end (the
"logged" tree) has 73/74, 1 false line and 1 of 2 cabinet lines. Their groupings differ, so DUAL certified the exact
tree itself: certified 1, found 2, wrong 0, false_cabinets 0, full_wrong 0. Both certificate MIQPs were proved
(node_h.certificate 2 / 0).

**How a readout should count it:** as a checked certificate with 0 wrong. Take it from `outcomes.D[1]`, as
`leader_report.certs_of` (line 99) does, and never treat it as an unchecked certificate under D4. The preflight `--end` rule
(`preflight.py` lines 769-786) requires exactly this. Any arm whose cert_source is not reused must have its own
`outcomes` entry. The check passed (dualp_end), so the record is complete.

## Looks wrong or surprising

1. **D6 gate failed under a clean headline.** "every chain exit 0" hides it; it shows only in the final line's info
   list and D6 field (`phaseP0smoke.log` line 140). RAND-F's median r_S is 0.927. Already recorded as the D6
   amendment (EXPERIMENTS.md line 5826).
2. **Up/down counts are missing from the readout.** The registration says up and down counts are reported per rule,
   but `baseline_ratio.py` prints none. Recomputed here (the D6 section above).
3. **Eighteen false "(a Traceback in ...)" notices** appear in 10 chain logs (one per step log: 18 step logs). In `step()`, the check line (whose text
   contains "Traceback" in its `hasnt ... Traceback` clause) is appended to the step log before `grep -h "Traceback"`
   runs on it. No log has a Traceback outside its "== check:" line. The checks themselves are valid: they run before
   their line is appended. But a real Traceback would be indistinguishable in the chain summaries.
4. **Preflight summary line is cosmetic only.** It prints "== check exit 0" instead of the two pytest tails (line 136).
5. **V2's wording is stricter than the gate.** The batch comparison reaches 2.05e-12 and 1.97e-12, above V2's
   "1e-12" wording but within the registered gate of 1e-11. The hourly comparison is exactly 0.
6. **noise72 names only the no-load set.** Its summary and PASSED line count only the 24 undefined without the load
   (A2p, M2p). The 24 A2s2 / M2s cases with 0 dof when the gate models the load appear only in the table. A 3 + 1
   readout must name them too (D7).
7. **builder_tol picked the top of the grid.** It chose tol 0.32 for both builders, the largest registered value; rg
   tied 0.24 and 0.32 at 392 kept. The tolerance curves are not monotone: rnj's pooled MAST at 0.24 (37.7%) is below
   0.16 (42.5%), and N0_0 rnj goes 29 / 6 / 51 of 55 at 0.16 / 0.24 / 0.32. Only 16 of 48 case-points, but worth a
   look before P1.1's registered choice.
8. **The probed tol-0 steps check nothing against stored rows.** bt_probed_opt and bt_probed_p0s1 print "0 reproduced"
   because no stored probed rows were given (`--check` absent). They show that the probed path runs, not that tol 0
   reproduces a stored probed tree.
9. **EDP F83_0 cannot discriminate, and its solver load is heavy.** The start is already exact, so WG against noord
   cannot differ there. Its DUAL stopped 8 of 24 node MIQPs (WG) and 10 of 33 (noord), with gaps up to 1181 H.
10. **The EDP start preflight counts 2 cases for 1 start.** edpp_starts prints "edp_cases=2" while building 1 start.
    The guard asserts both F83 draws, as `edp_asserts` counts the layout's per-seed draws. This looks benign.
11. **Each E2 arm logs one stopped first-tree sub-solve** ("local", status 9, about 90 s), yet every first tree
    closed (status 2). Report it in E2's solver table.
12. **FQ's spend is low:** 72-85 CNY against about 690-750 for the proposed day, as expected from frozen questions.
    Read it as what FQ buys, not as a failure.
13. **Starts and days run in different worlds, as allowed.** P0S-1's starts and the 96 reused starts are "menus"
    rows; every day replays in "battery" ("world: 3 M rows ran in 'menus' and replay in 'battery'").
