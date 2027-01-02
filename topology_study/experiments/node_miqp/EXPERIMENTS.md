# Experiments for the paper (fixed list, 2026-12-03; re-planned 2026-12-04)

This is the one list of experiments. Every run belongs to one of them. A new method variant or diagnostic is added only
to answer an open question in section 5, and it is recorded there. The standalone code (`standalone/`) holds only the
method as written. It is regenerated once, when the method is frozen (last changed 2026-12-02). This file replaces
PAPER_PLAN.md. Section 6 is the plan to the paper (re-planned 2026-12-04, while E9 runs): the freeze and the
decisions it needs, one final run of every table from the frozen commit, the confirmation, and the paper's tables.

## 1. Terms

- **Line.** A group of meters fed by one cable. The tree is the set of lines. A **cabinet line** is the line behind a
  street cabinet's cable; the builders' trees almost never hold one.
- **Node MIQP.** At one node of the tree, one exact solve over every union of the node's children: the best new line
  there, with every coefficient of the tree refitted. Nodes of at most 9 children are enumerated instead.
- **Margin m = 4.6** score units: a Bayes factor of about 100. A line or a place is decided when every alternative is
  worse by at least m.
- **Certificate ("cert", "certified").** Two checks on each cabinet line L that the method found. L is certified when
  both hold:
  1. *node flip test*: take L out; one node MIQP at L's node searches every other union of the node's children (L's own
     union excluded). Its proved lower bound must show that every other union, and the node with no line, is worse than
     the tree by at least m;
  2. *one-meter check*: move each meter across L's boundary, one at a time, and refit; every move must be worse by m.

  The certificate labels lines. It never changes the tree. A solve stopped by its time limit only gives a weaker bound,
  so a time limit can cost certificates but cannot certify a wrong line. Wrong certificates so far: 0. (The whole-tree
  flip test with labels and anchors was dropped on 2026-12-02 and is not in any experiment.)
- **Probing day's question weight** (`probe_cert.question_weights`, the user's choice of 2026-12-03). Each hour the
  day's order serves the open questions R (one-edit rivals of the leader not yet answered), each weighted by
  w_R = 2 p_R (phi_R - pi_R) / n * m / delta_R: p_R = 1/(1 + e^(H_R - H_lead)) the chance the leader is wrong on R, pi_R
  the chance that R is decided for the leader (gap at least m) at the end of the probing day with no more orders (from
  today's gap and the passive evidence of the hours left), phi_R the same chance if the best order for R alone is
  placed every hour left (`probe_cert.PHI`, R's order rate from `order_rate`), n the number of meters, delta_R the
  evidence R still needs. phi_R - pi_R is the chance that probing decides R when passive data would not. All terms are
  recomputed every hour from the data so far, and both rates are times kappa_R. pi_R is the day's feedback (the user,
  2026-12-03): orders that work raise the gap, so pi_R rises and the weight moves to other questions; orders that go
  the rival's way lower it until the leader changes. kappa_R, the share of the predicted evidence that arrives (either
  way), only corrects questions on which probing is useless: their phi_R falls to pi_R, so their weight falls to 0 (the
  user, 2026-12-03: a useless question should not get a large w; until then the weight was 2 p_R (1 - pi_R) / n * m /
  delta_R, phi_R = 1, and a question whose gap did not move kept two thirds of its pull all day). Before: times a_R, the meters R would correct (dropped,
  the user: "a_R is not that important under these cases"). Seen at hour 0 (`diagnostics/question_census.txt`): the
  same order on M2p_0 s83 (homes 12, 14, 15), one home changed on M2p_1 s81 (42 to 2); on A2p_1 s83 the 45 invisible
  laterals ("add" questions) then carry most of the weight, and the hourly refresh must move the day on from them once
  they are answered.

## 2. The method versions in the tables (names as in the rows)

| name | what it is | role |
| --- | --- | --- |
| builders | the nine tree builders (NJ, RNJ, RG, volt, volt_m, resid, rrows, UPGMA, Ward), as they are | baselines |
| SB | S without the node MIQP: nodes of more than 9 children skipped, no root swap, no certificate | the basic method |
| S | the revised Algorithm 1 (`ALGORITHM1_REVISED.md`): first tree from lines with 3 or more builder votes; passes of line generation, selection and swaps until a pass changes nothing; end steps; the decided step; the certificate. 60 s per node MIQP | the proposed version until 2026-12-03 (X240 replaced it) |
| XC | S with up to 3600 s per node MIQP: line generation, swaps, the root swap and the certificate's flip test. Gurobi stops as soon as it proves the optimum, so the hour binds only on hard nodes | a point of E3 (the reference: every root solve proved) |
| XCP | XC with the pair swap: when a pass changes nothing, each line of 4 or more meters (largest first) is taken out and one two-line node MIQP at its parent chooses one or two separate lines in its place, each at its price; the first change that lowers H is kept and the passes go on | the candidate fix for open question 1 (E3) |
| X240 | S with 240 s per node MIQP | the proposed version (2026-12-03, the user: "if S or X240 is ideal, use it instead of the full XC"). On the 6 side-by-side cases where both ran, X240's tree equals XC's on every measure (right paths, MAST, cabinet lines, extra lines) in 15-24 min against XC's 15-80; both fix two of S's four failures (M2p_1 s81: 21 -> 43 of 74 right paths; M2p_1 s83: 17 -> 71). Confirmed on all 16 seed-81 cases (`x240_81.jsonl`, this PC, 2026-12-03): the same tree as S on 15; on M2p_1 better (67 against 21 of 74 right paths, both cabinet lines), but the earlier X240 run on the same data gave 43, so that case varies between runs (time-limited solves); 15 min per case against S's 11 |
| X240S | X240 with the root split step after the end steps (`node_probe2.split_step`, `Settings.root_split`): every root line of 10 or more meters, largest first, is taken out and one two-line node MIQP (`search.split_miqp`: both lines used, their union within 2 root children of the line, 960 s on 4 threads) chooses two lines in its place; when the pair lowers H, the passes and the end steps follow, and the result is kept when its H is lower than before. Inside probing the start's and each day end's Algorithm 1 run it too | a candidate third version (2026-12-08, phase I), development seeds only; failed the phase I gate, not adopted; phase I closed 2026-12-09 (the user: keep X240) |
| XG, X1, XN, XW, XE, XD, X0 | the proposed version with one part off (E2) | ablations of Algorithm 1 |
| XS | the simpler version: X240 with neither the wide-node price (`node_gamma = 0`, as X0) nor the decided step (`decided_step = False`, as XD); the vote pool, the passes, the end steps and the certificate are X240's. As run (found 2026-12-11, phase L): prune kept the wide-node price (`main_cases.prune`'s fixed gamma 0.5), as X0 did in E2; a probing day would have kept the decided step and the attached questions | a candidate third version (2026-12-11, phase K), development seeds only; failed phase K's rule (part 2 at 6 days) |
| XSF | X240 with neither part anywhere: no wide-node price in line generation, the pair swap or prune (`node_gamma = 0`, `prune_gamma = 0`), no decided step in Algorithm 1 or at a probing day's end (`decided_step = False`, which the probing day now follows), so no attached questions; the vote pool, the passes, the other end steps, the probing day and the certificate are X240's. Code: branch `exp/xs_20261211` (b8da5b8), with `Settings.prune_gamma` (default 0.5: X240 unchanged) | the simpler candidate of phase L (2026-12-11), development seeds only; adopted only by phase L's rule, then the user's decision on a third freeze. Failed phase L's rule (part 1 at 5 + 1): X240 stays |
| X0F | X240 without the wide-node price anywhere (`node_gamma = 0`, `prune_gamma = 0`); the decided step and the attached questions kept. With XD (the decided step off, the price kept; on branch `exp/xs_20261211` its probing day follows `decided_step`, so no attached questions), X240 (both parts) and XSF (neither) it makes the 2 x 2 ablation of phase M | an ablation (2026-12-11, phase M), development seeds only. Phase M (2026-12-12): failed phase L's rule at 5 + 1 (better 2, worse 3; cabinet lines 99 against 100); XD failed part 2 at 6 + 0 and 5 + 0 by one cabinet line each: X240 stays. Follow-up (2026-12-13): both lines are solver noise (stopped root-level node MIQPs), not the decided step |
| A2-W, A2-K, A2-PHI, A2-N, A2-A, A2-S, A2-E | the proposed probing day with one part off (E4b): equal question weights (`STAKES=0`), no feedback, kappa_R = 1 (`KAPPA_MIN=1`), no phi_R (`PHI=0`), no new-line questions (`NEW_LINES=0`), no "add a lateral" questions (`ADDITIONS=0`), not steady (`STEADY=0`), no end climb (`END_CLIMB=0`) | ablations of Algorithm 2 |
| HG-W | the proposed probing day since the second freeze (2026-12-06; the user: "Fix the g/2 + A2-W as main probing way, give it a new name"): the half-gap weights, every open question weighs w_R = 2 / (1 + e^(g_R / 2)), g_R = H_R - H_lead, recomputed every hour, and nothing else (`probe_cert.HALF_GAP`; in the replays "g/2 + A2-W", `weight_parts.py` KEEP=phalf). 1 / (1 + e^(g_R / 2)) is the chance the leader is wrong on R as calibrated against the truth (`diagnostics/p_r_calibration.py`). Until then the day weighed w_R = 2 p_R max(0, phi_R - pi_R) / n * m / delta_R, p_R = 1 / (1 + e^g_R) | the proposed probing day |
| A2-RB | the proposed probing day with RB_MAX = 0.1 pu (0.08 ohm) in place of 0.025 pu (`probe.RB_MAX=0.1`): the cap on an order's predicted effect through one line, raised above every cable of the cases (the 0.025 pu cap also cut the real laterals, about 2.3 times; `diagnostics/false_leader_check.md` section 11) (E9) | a fix under test |
| PS2 | the proposed version (X240 and the proposed day) with p_s = 2 on every feeder (`--p-s 2`; the measured rule gives 1 on 9 of the 16 seed-81 feeders): every line priced as two parameters, (1/2) 2 ln N - lambda = 7.3 instead of 2.7, so an added line can be answered "no" at m on every feeder (E9; the user, 2026-12-04, in place of r_min, which is not applied) | a setting under test |
| PS2-RB | PS2 with RB_MAX = 0.1 pu in the day, replayed from PS2's own 7-day start trees (`PTID_P_S=2`, `probe.RB_MAX=0.1`) (E9, second round) | the user's D1 and D2 together (2026-12-04) |
| PS2-RB-Z | PS2-RB with Z_DAY = 0 (`Z_DAY=0`): a question is answered when its gap is at least m now, and the questions are the rivals within m of the tree (not m + Z_DAY^2 / 2) | D3 under test |
| PS2-RB-K | PS2-RB with kappa_R = 1 (`KAPPA_MIN=1`): no feedback, every prediction taken as it is | D3 under test |

Other arms in `main_cases.arm_settings` (B, L, D, N, P, SL, S2, SP, X4, XF, X15, X2, XP, XC4) are earlier versions or
finished one-off tests. They are not in the paper's tables.

## 3. Fixed for every experiment

- **Cases.** 16 evaluations per seed: homes A1, A2s2, A2p, N0 and microgrid PCCs M1, M2s, M2p, M0, two load draws each;
  20 cabinet lines per seed. N0 and M0 have no cabinet: they are the controls for false cabinet lines. A2p and M2p have
  two cabinets side by side, A2s2 and M2s two in series.
- **Seeds.** Development 81, 82, 83. Confirmation 91, 92 (M set) and 91 (A set), registered before they run. Every
  experiment runs on seed 81 first (the user, 2026-12-03: "reduce the scale, test less seeds first"); seeds 82-83 are
  added only for the main tables (E1, E4 at 7 + 1) and for an ablation arm whose seed-81 result is unclear. The final
  run (section 6, phase B) runs the paper's tables on 81-83: E1, E2, E3 and E4 at all three rungs; E4b, E5 and E6
  stay on seed 81 (E5 on 81-82).
- **Data.** 8 days of hourly P, Q, V at every meter, V0 and the PCC power (the load profiles allow at most 8).
- **Measures, in this order.** MAST accuracy, which is the accuracy (the user, 2026-12-04: "use MAST accuracy to
  represent the accuracy"); meters with the right path; the same for the meters behind cabinets; cabinet lines found;
  F1; extra lines; then certified, wrong certificates and minutes. Paired one-sided sign tests on MAST accuracy and on
  cabinet lines found. Every row is reported.
- **Only trees** (the user, 2026-12-04). A found tree must be laminar (any two lines nested or apart): a crossing
  family is no network. It is never a start, a question, a leader or a kept tree, and a row that holds one (made before
  79ba0b8) is abandoned with its questions, not scored (stage 0's M2p_0, section 5).
- **A probing day against the passive day it replaces** (the user, 2026-12-04). x + 1 is always compared with
  (x + 1) + 0 on the same days and with the same Algorithm 1 (7 + 1 with 8 + 0), case by case (better / worse /
  equal, sign test), not only with the x-day start: the day is worth running only where it beats one more passive
  day. `ladder_accuracy.py` prints both.
- **MAST accuracy** (added 2026-12-03, `ptid/method/mast.py`). 1 - D/n, with D the fewest meters to delete so that the
  found tree and the truth agree on the meters left: the maximum agreement subtree distance (Steel and Warnow, IPL 1993,
  doi:10.1016/0020-0190(93)90181-8; Farach and Thorup, SIAM J. Comput. 1997, doi:10.1137/S0097539794262422), with one
  extra leaf at the transformer so that a line is never mistaken for the root (a missing line of k meters costs k - 1).
  Computed exactly by their dynamic programme; checked against enumeration (`ptid/tests/test_mast.py`). It answers
  "how many meters are misplaced"; right paths answers "how many meters have a path that is exactly right", and one
  wrong meter in a cabinet line makes every meter behind it wrong there. Example: M2p_0 s83's trap has 21/74 right
  paths but D = 2 (meters 12 and 28, the only optimal set). Not used by the probing weights (`probe_cert.moved`).
- **Settings.** `--limits mid --budget 12,2000,30000,20000`, m = 4.6.
- **Data and pairing** (checked 2026-12-03, `diagnostics/data_check.py`). Loads: real EDP customers' hourly kW times 3,
  capped at the 14.5 kW fuse, held over the quarter-hours with 4% noise; Q at power factor 0.95. PCC voltage: 1.02, a
  daily sine of 0.002, hourly noise of 0.001. M cases: each microgrid's PCC power is its load minus PVGIS Oviedo 2019 PV
  (a window drawn per case, 5% noise) plus its battery's control. Then an AC power flow per quarter-hour, hourly means,
  and meter gains and noise drawn per hour from the hour's own stream. **The same seed gives the same data at any
  length** (fixed 2026-12-03, `main_cases.DATA_HOURS`, `later_days`; the user: "whenever we need a specific length of
  data, on the same seed, we should have the same data"): hour h of a 4-day case is hour h of the 8-day and the 9-day
  case, so x + 1 and (x + 1) + 0 read the same days for every x (the last day read hour by hour equals the history to
  1e-12; the orders aside). The 8-day data did not change (bit for bit: all layouts, seeds 81-83 and 91-92, every
  hidden source), so no 8-day result changes. Before the fix, another length redrew the PCC voltage's noise (A cases: Y
  up to 5e-5, meter noise about 1e-3) and in 11 of 24 M cases started the PV window a day earlier, so
  `trap_ladder9.jsonl` (9 days) and any `--days` run before 2026-12-03 used other data: rerun before quoting them. A case
  fits a length when its start, its days and one spare day lie in the EDP profiles (481 hours): every case fits 8 days;
  some (A2p_0 and M2p_0 s81) fit 9 but not 10. Standalone: the same data files and the same generated data (the fix is
  in `standalone/topo/runs/main_cases.py` too). Checks: `diagnostics/data_check.py`, `ptid/tests/test_case_length.py`.

## 4. The experiments

| | question | compared | cases | status (2026-12-04, 15:30 UTC) |
| --- | --- | --- | --- | --- |
| E1 | Does the method find the cabinet lines that the builders and the basic method miss? | builders, SB, proposed (X240) | seed 81, then 82-83; then 24 confirmation | S done on 81-83: MAST accuracy 96.4% against SB's 57.6%; cabinet lines 52 against 0 of 60 (p = 2e-10). X240 done on 81-83: seed 81 99.0% (right paths 98.1% against S's 93.5%; cabinet lines 20 of 20, 6 certified); seeds 82-83 97.4% against SB's 56.9% (A 96.1%, M 98.8%), 24 better, 1 worse, 7 equal (p = 8e-7), cabinet lines 36 against 0 of 40 (21 certified), 0 wrong certificates. Wrong there: N0_0 s83 (a false 32-meter line in a control, not certified; section 5, item 4) and A2p_1 s83 (62 of 74 meters kept). Development rows: the paper's table is run again from the frozen commit (section 6) |
| E2 | Is each part needed? | proposed against each one-part-off version: greedy union in place of the node MIQP (XG), vote pool of 1 (X1), no selection (XN), no swaps (XW), no end steps (XE), no decided step (XD), no wide-node price (X0); m at 2.3 and 6.9 offline | seed 81 (82-83 for an unclear arm) | seed 81 done ("E2 results" below): the decided step is needed (MAST accuracy 99.0% with it, 95.3% without); m = 4.6 kept. Seeds 82-83 done (this PC, 2026-12-04, `e2_8283_<arm>.jsonl` against `x240_82_83.jsonl`), MAST accuracy A \| M: X240 96.1% \| 98.8%; X1 99.9 \| 98.8; XG 98.8 \| 96.9; XE 96.0 \| 98.8; XN 96.1 \| 98.8; XW 95.7 \| 97.3; X0 96.1 \| 98.8. X1 and XG fix N0_0 s83's false line; XG loses M2p_1 s83 (53 of 74 kept). The six arms stay mixed on three seeds: no part beside the decided step is shown needed or harmful; the paper reports them as they are |
| E3 | Does the node MIQP converge, and does waiting for it matter? Can the method leave a compromise across two side-by-side cabinets? | S (60 s), X240, XC, XCP; every solve's children, time, proof and gap | the 12 side-by-side cases, then seed 81 | root solves of 20-24 children prove in 3.5-14 min; side-by-side cases wrong with S: 4 of 12, with XC 2 (A2p_1 and M2p_0 s83 stay wrong); X240 equals XC on all 6 cases both ran, so X240 is the proposed version (no XC run on all 48); XCP dropped. On all 16 seed-81 cases X240 equals S on 15 and does better on M2p_1, whose result varies between runs (43 and 67 of 74 in two X240 runs) |
| E4 | Does one probing day verify more than one passive day, with the same data? | x + 1 (x passive days, then one probing day) against (x + 1) + 0 (x + 1 passive days) on the same days, with the proposed version: 7 + 1 against 8 + 0 first; then fewer days (the user, 2026-12-03: fewer passive days leave the probing day room to do better), proposed 5 + 1 and 3 + 1 against 6 and 4 days (`--days 6` and `--days 4` with `--splits 1`; the passive rows are E6's) | seed 81 at x = 7, 5, 3; seeds 82-83 at 7 + 1 only | done on seed 81 with the default day (`e4_x7P`, `e4_x5P`, `e4_x3P`, replayed from each ladder's own start; table in section 6): the gain grows as the passive data shrink. M, x + 1 against (x + 1) + 0: 4 better / 0 worse / 4 equal at x = 7 (p = 0.0625), 6 / 0 / 2 at x = 5 (p = 0.0156), 8 / 0 / 0 at x = 3 (p = 0.0039); A: 0 / 0 / 8, 0 / 0 / 8, 3 / 0 / 3 (A is at 99.8% from 6 passive days on; the day adds certificates: 3 -> 5 of 10 at x = 7). 7 + 1 with p0 = p_R (`e4_x7`, the day before KAPPA_HALF): the same trees; section 5, item 3 and `diagnostics/kappa_half_comparison.md`. 3 + 1 fits 12 of 16 cases: A2p and M2p (74 meters) cannot be identified from 72 hours, because the noise estimate (`model.saturated_sigma2`) needs about n + 4 hours for n meters (their split fails at once, `e4_x3.jsonl.failed.jsonl`). Seeds 82-83 not run (stage 2's 7 + 1 there moved into section 6's final run, at all three rungs). 2026-12-06 (the user: "we may just test the 4+1 vs 5+0 and 6+1 vs 7+0"): the final run tests 4 + 1 against 5 + 0 and 6 + 1 against 7 + 0 on seeds 81-83 in place of 3 + 1 (section 6, phase E, scheduler v7); the 3 + 1 groups already running finish. **2026-12-06: `e4_x5P` and `e4_x3P` are invalid** (the replay made the 8-day case, so the probing day ran at hours 168-191 after 7 passive days; section 6, "Six findings", item 1): the seed-81 entries at x = 5 and x = 3 above wait for a valid replay |
| E4b | Does each part of the probing day do what it is meant to do, and is it needed? (added 2026-12-03, the user; the main point is each part's aim against what the day did, not only the accuracy at the end: see "E4b: each part's aim" below) | the proposed day against each one-part-off day (A2-W, A2-K, A2-PHI, A2-N, A2-A, A2-S, A2-E), each replayed from E4's own 7-day start trees on the same days (`diagnostics/day_replay.py`), so only the day differs; optional: orders from the shortlist alone (no MIQP; its switch to be checked) | seed 81 (82-83 for an unclear arm) | done on seed 81 (server, 2026-12-04, `e4b_<arm>.jsonl`; first reading in `diagnostics/false_leader_check.md` section 10): A2-K and A2-E change no end tree (without kappa_R the same 16 trees for 12% more CNY; the end climb never acted); A2-A and A2-N cut the cost; A2-W is worse on A (MAST accuracy 96.8%); A2-S is worse on M2s_0. The aim table (`attention_check.py`) is written from the final run (section 6) |
| E5 | Is an unmetered load handled? | the proposed version with the load as a leaf | E8 twins on seeds 81-82 (load at the cabinet bus, a lateral's end, the board; 5% and 10%); unmetered PV twins; noise redraws for the place margin; one probing day with a load | seed 81 done with arm S, before X240 was proposed (path right 35 of 36; `hidden_S81.jsonl`); calibration done (section 5). The probing day done (server, 12 cases at 10%, `e5_day/`, read 2026-12-04): MAST accuracy, 7 + 1 against 8 + 0: 1 better (A1_0 with the load at the cabinet, 51 -> 52 of 52), 11 equal; the load's path is right in 11 of 12 at 8 + 0, at the 7-day start and after the day. Wrong in A2p_1 with the load at the cabinet: placed one level deeper (in the lateral of meters 3-6) and decided there at m (gap 7.1 at 8 + 0, 4.9 at the start, 6.8 after the day), below the proposed place margin m + ln(places) = 8.5, which would leave it open (D5). 137-332 CNY a day |
| E6 | Do the results hold with less data, more noise, weaker cables? | proposed and SB | seed 81; 3, 4, 6, 8 days; noise 0.5, 1, 2, 4 times; cable resistance 0.5 and 2 times | days 3, 4, 6, noise 0.5 and 4 times, cables 0.5 and 2 times done on the server; noise 2 times done (20:54 UTC on 2026-12-04; `e6_noise2.jsonl`): MAST accuracy X240 74.7% (A 84.3%, M 65.1%) against SB 46.4%, cabinet lines found 5 against 0 of 20, none certified; the two M2p cases took 404 and 478 min. Every E6 row ran the measured p_s rule, before D1: phase B runs E6 again. 3 days instead of 2: with 48 hours no case can be identified (the noise estimate needs about n + 4 hours, n = 52-74), with 72 hours 12 of 16 cases can (not A2p and M2p). Read with E9's rows |
| E9 | Do two fixes help the probing day? A2-RB: does the day aim and size its orders better when RB_MAX lies above every cable? PS2: with p_s = 2 on every feeder, does probing answer false added lines "no" and does Algorithm 1 keep the true lines? (added 2026-12-04, the user: "do not apply r_min in probing, but apply the tests: set all p_s as 2") | A2-RB against the proposed day (`e4_x7P`), replayed from E4's own 7-day start trees (only the day differs). PS2: Algorithm 1 at 8 days, 8 + 0 and 7 + 1, all with p_s = 2, against the proposed version (`e1_x240_81`, `e4_x7P`). Case by case: MAST accuracy first; 7 + 1 against 8 + 0 within each arm; the aims: hours with a false leader, false added lines answered "no", true lines lost, CNY on questions that stay open | seed 81 | done (server, 15:37-17:50 UTC on 2026-12-04, `~/Topo2` at ac97bb7; "E9 results" below). PS2 keeps every tree (7 + 1 equal to the proposed day on all 16 cases; Algorithm 1 equal on 15, and M2p_1, whose p_s is 2 already, is run-to-run spread), cuts the hours with a false leader from 167 to 8 and the day's cost from 180 to 53 CNY. A2-RB aims better, but against the proposed day it is worse on 2 cases (M1_0; N0_1, a false line in a control, not certified) and better on 1. Second round (the user's D1-D3; `~/runs/stage1g.sh`, 18:14-20:03 UTC, the same commit; "E9 second round" below): PS2-RB, PS2-RB-Z and PS2-RB-K, replayed from PS2's 7-day starts. Against PS2 each is 1 better / 1 worse (the same true lateral, found on A1_0, missed on M1_0), PS2-RB-K one meter more worse (M2p_1); no wrong certificate. PS2-RB-Z, the default since 2026-12-04 for these cases, certifies 4 of M's 10 cabinet lines (2 in the others) at 44 CNY a day |
| E7 | Do they hold on new seeds? | proposed, SB, builders; 8 + 0, and x + 1 against (x + 1) + 0 at the registered rung (5 + 1, D6) | seeds 91-92, registered first | needs your go-ahead, after phase B; its predictions registered, prediction 2's rung at the freeze (D7; section 6, phase C) |
| E10 | How does the accuracy grow with the data and fall with the meters' noise? (added 2026-12-05, the user: a noise-accuracy or data-accuracy figure) | best builder, SB, proposed at x + 0, proposed at (x - 1) + 1 | seeds 81-83: 3 to 8 days; noise 0.5, 1, 2, 4 times (8 times on seed 81) | planned, after E7 (section 6, phase E) |
| E11 | Are there enough evaluations for every comparison? (added 2026-12-05, the user: "more and enough samples") | as E1, and E4 at the registered rung | development seeds 84-86 (48 more cases); the registered extension, test seeds 93-94, only after E7 is read and with your go-ahead | planned, after E7 |
| E12 | What does a probing day buy? (added 2026-12-05, the user: a figure of a typical probing purchase and its properties) | the proposed day | E4's probing days and E7's, from their hourly logs; no new run | planned (this PC) |
| E13 | Do the baselines gain from the probing day's data? (added 2026-12-05, the user: "baselines under the probed data") | the best builder and SB on the x + 1 days against the proposed x + 1 tree | E4's rungs: the same days, the probing day rebuilt from its logged orders | planned, needs one evaluation script |
| E14 | What does each CNY buy? The proposed method's cost-accuracy frontier (added 2026-12-05, the user: a Pareto frontier) | the proposed method at other probing budgets (a labelled sensitivity; the frozen budget is one point) | seed 81 first, then 82-83 | planned, after E7 |
| E15 | Does the method hold on a real feeder's topology and customers, with three-phase physics? (added 2026-12-06, the user: a case like Karunarathne et al. 2025's network No. 2, with the EDP feeder 39_7 case note) | best builder, SB, proposed (X240) at 8 + 0; then x + 1 against (x + 1) + 0 | layout F397 (feeder 39_7 of TD400895, 68 meters, two cabinet lines in series of 3.832 and 1.875 milliohm; its three 1 m bus cables dropped), seed 81 first (2 load draws), then 82-83; real feeders like A and M screened | seed 81 done, every load three-phase: X240 above SB on all 10 cases; below the retrospective builder on FIEEE (see "E15: a real feeder" below) |

The node MIQP's exactness against enumeration (N1: 54 junctions up to 16 children, the same best union and runner-up,
10 times faster at 16) is the reference result for the core claim and needs no new run.

### E15: a real feeder (2026-12-06)

Case (`ptid/cases/edp_feeder.py`, `ptid/runs/feeder_case.py`, layout `F397`; check `diagnostics/feeder_check.py`):
feeder 39_7 of transformer TD400895 in the EDP dataset (not one of the 33 real feeders, not a Stage M transformer). From
the dataset: the tree (26 buses, 25 elements), line codes and lengths, the 68 customers (23, 22 and 17 on phases 1-3,
six three-phase, LOAD8067 zero throughout), their own hourly profiles. Reduced (root, loaded buses, junctions with two
or more loaded branches): 1035 feeds bus 1036 (15 meters) and, over 18.248 m (3.832 milliohm a conductor), 1032, which
feeds 1034 (18) and, over 8.929 m (1.875 milliohm), 1031, which feeds 1033 (22) and, over 16.9 m (6.78 milliohm), 1030
(13). In the main cases' terms: two cabinets in series (like A2s), four children. Arranged as the main cases: per
(seed, index) a start day drawn from the 20 days, 8 days and a spare day, profiles times 3 capped at 14.5 kW, 4%
quarter-hour noise, the same PCC voltage and meter errors.

Added assumptions (the user, 2026-12-06), labelled:
- services: the dataset hangs every load on its bus; here each meter has its own service, loop 0.015-0.025 ohm drawn per
  meter (as the main cases), x = 0.4 r, half in the phase conductor and half in the neutral;
- power factor: drawn per meter and hour, uniform 0.90-0.99 (the dataset and the main cases fix 0.95, so Q = P tan phi
  and r, x of a line cannot be told apart; the paper's synthetic network draws it per step);
- physics: three-phase four-wire LinDistFlow (the user: "just use lin-dist-flow, modified for a three-phase system"):
  squared phase-to-neutral voltages, phases 120 degrees apart at 1 pu, the neutral carrying the return of the phase
  currents (grounded at the transformer only), the dataset's line codes (diagonal, so the phases couple through the
  neutral only); the PCC power adds the phase and neutral losses in the same linearization. A three-phase meter reads its
  total P, Q and the mean of its three voltages. The identifier keeps its balanced single-phase model (the method is
  frozen), so the data do not come from its own model: unbalance and the neutral are not in it.
- no 3 milliohm floor: the truth holds every line (the user: "remove in these cases"). The floor exists only in the
  scoring of the case library and the 33 real feeders (`library.truth`, `real.open_real`); the main cases' truth
  (`main_cases.Case.truth`) never had one, and the method itself has no lower bound on r or x.

Checks (seed 81, index 0): the reduced tree matches the dataset; LinDistFlow against an exact four-wire sweep on the same
loads: largest difference 5.1e-4 pu (1.7% of the largest drop, 3.06%; the meters' voltage noise is 5e-4); losses 1.07% of
the metered power, the gate's share -0.22% (no unmetered load modelled). The cabinet lines' mean drop at their meters
(balanced view) 0.171% and 0.051% (the meter noise 0.05%), so the 1.875 milliohm line is about one noise unit an hour.

Adjusted (the user, 2026-12-06: "drop the three lines"): three of the four bus lines are 1 m cables (1035 -> 1036,
1032 -> 1034, 1031 -> 1033: 0.21-0.23 milliohm a conductor, about a tenth of the 9 m target; figure
`figures/e15_f397_grid.png`, `diagnostics/feeder_check.py plot`, the feeder in its GIS coordinates with the three
zoomed). As true lines of 15, 18 and 22 meters, a tree right in every other line but without one of them would keep 54,
51 or 55 of 68 meters in MAST, and without all three 24 (35.3%). They are dropped (`FeederCase.drop`): those buses'
meters have their services straight from the junction, in the physics, the drawn network and the truth. The truth is
three lines, no floor: the cabinet lines (53 meters, 3.832 milliohm; 35 meters, 1.875 milliohm) and 1030's lateral (13
meters, 16.9 m, 6.78 milliohm). Checks after the change (seed 81, indices 0 and 1): LinDistFlow against the exact sweep
5.1e-4 pu at most, losses 1.05-1.06%, gate share -0.22%.

Real feeders like the A and M cases (`diagnostics/feeder_screen.py`, table `e15_feeder_screen.csv`; the user: "seek if
there are any real world cases like we constructed"). All 138 LV feeders of the EDP dataset reduced as 39_7; a cabinet
line is a group line of 1-5 milliohm holding at least 30% of the feeder's customers, an ill line a group line below 1
milliohm. The screen reproduces 39_7 (53 at 3.83, 35 at 1.88; ill 22, 18, 15 at 0.21-0.23). 33 feeders have 40-80
customers and a cabinet line, 16 of them no ill line. Of those 16, the ones neither Stage M (reserved) nor among the 33
real feeders already used:

| like | transformer, feeder | customers | cabinet lines (customers at milliohm) |
| --- | --- | ---: | --- |
| A2s (two in series, 75% and 50%) | TD006563 feeder34 | 78 | 61 at 4.26 (78%), 44 at 4.17 (56%) |
| A2s | TD402085 feeder101 | 50 | 49 at 1.69 (98%), 21 at 2.44, 15 at 2.24 |
| A2p (side by side, 40% and 35%) | TD009183 feeder95 | 74 | 32 at 3.26 (43%), 23 at 1.04 (31%) |
| A2p | TD402085 feeder100 | 49 | 33 at 1.48 (67%), 16 at 2.43, 15 at 3.04 |
| A1 (one, 75%) | TD008656 feeder83 | 51 | 35 at 3.03 (69%) |
| A1 | TD006563 feeder35 | 52 | 34 at 4.60 (65%) |
| A1 | TD008656 feeder88 | 73 | 31 at 2.77 (42%) |
| A1 | TD009116 feeder108 | 62 | 23 at 1.39 (37%) |

The M cases are the A layouts with microgrid PCC nodes (synthetic DERs on the same network), so any of these can carry
the M treatment the same way. The dataset has no PV or batteries of its own.

Added as layouts (the user, 2026-12-06: "Yes, add them"): `F34` (TD006563 feeder34, head 37_1), `F95` (TD009183
feeder95, head 47_1), `F83` (TD008656 feeder83, head 45_1), beside `F397`. The reduced tree is now derived from the
tables (`edp_feeder.spec`): kept buses are loaded buses and junctions with two or more loaded branches; the first kept
bus is the cabinet; every kept junction below it is a root line; lines below 1 milliohm are dropped (F397's three 1 m
cables; a loaded junction's own meters, which have no cable, count as dropped too). The derivation reproduces the case
note's 39_7 exactly (checked in `edp_feeder.check`). A three-phase customer's hourly kW is capped per phase (3 x 14.5
kW; `Case.fuse_kw`, 14.5 kW for every main case as before; F397 unaffected, its largest three-phase load peaks at 12.5
kW). Figure `figures/e15_real_feeders.png` (all four in GIS coordinates).

| layout | meters (three-phase) | true lines (meters at milliohm) | seed 81 index 0: largest drop; LinDistFlow - exact; line drop at its meters (balanced view) |
| --- | ---: | --- | --- |
| F397 | 68 (6) | 53 at 3.83, 35 at 1.88, 13 at 6.78 | 3.04%; 5.1e-4 pu; 0.171%, 0.051% |
| F34 | 78 (9) | 61 at 4.26, 44 at 4.17, 31 at 16.4; buses 17 at 2.13, 17 at 2.09, 13 at 3.67, 13 at 2.13 | 7.50%; 3.4e-3 pu; 0.418%, 0.372%, 0.991% |
| F95 | 74 (9) | 56 at 7.56, 33 at 8.01, 32 at 3.26; buses 23 at 1.04, 19 at 5.89, 18 at 1.04, 13 at 1.13 | 3.95%; 8.4e-4 pu; 0.438%, 0.315%, 0.128% |
| F83 | 51 (5) | 35 at 3.03; bus 18 at 7.84 | 1.25%; 6.2e-5 pu; 0.096% |

F34 carries shops (profile mean 0.36 kW against 0.21-0.25 on the others; times 3, a mean of 1.07 kW), so its drops are
large and LinDistFlow's error against the exact sweep (3.4e-3 pu) is several times the meters' voltage noise. Seed 81
runs: `e15_f397_81.jsonl` (F397) and `e15_real_81.jsonl` (F34, F95, F83), SB and X240, 2 load draws each.

Run: `python ptid/runs/main_cases.py run --layouts F397 --per-seed 2 --limits mid --budget 12,2000,30000,20000 --seeds 81
--arms SB,X240 --out experiments/node_miqp/e15_f397_81.jsonl` (this PC; the code after the freeze tag, the method
unchanged: only the case, the hook in `node_study.Simulator` that lets a case make its own voltages, and the row reader).

**The IEEE European LV Test Feeder as a layout, `FIEEE` (2026-12-06; the user: "Consider the IEEE European Low Voltage
Test Feeder", "Yes, download").** Tables (Lines, LineCodes, Loads, Buscoords) downloaded from the dss-extensions mirror
of the OpenDSS repository to `data/ieee_eu_lv_20261206/` (gitignored); read as data in `edp_feeder` (feeder `ieee`, PCC
bus 1, head bus 2). 906 buses, 905 three-phase lines (1432 m of cable), 55 single-phase homes (21 on A, 19 on B, 15 on
C). What differs from the EDP layouts, each labelled:
- line codes: sequence values (R1, X1, R0, X0); a transposed line with the neutral Kron-reduced is Zabc = z1 I + Zm 1 1^T,
  Zm = (z0 - z1)/3, the same form as the EDP four-wire codes with z_neutral := Zm, so the same three-phase LinDistFlow
  runs unchanged;
- services: none added; each home's service cable is a line of the tables (3.2-25.0 milliohm from its junction, the kid's
  cable in the model);
- loads: the feeder has no hourly profiles of its own here, so each evaluation draws 55 home profiles from the EDP dev
  pool and its start day, as `make_main` does (stream [SEED, 15, key]); power factor drawn per meter and hour as the
  other real feeders.

The derivation (same rule, nothing tuned): cabinet bus 25 (trunk 1 -> 25, 9.75 milliohm), 55 kids of one meter each,
**50 true group lines** (every kept junction line of 1 milliohm or more): 53 at 5.63, 51 at 9.44, 49 at 5.97, 43 at
3.92, 38 at 7.72, 37 at 1.12, 36 at 1.37, **23 at 2.001 (280 -> 373)**, **22 at 2.020 (373 -> 391)**, 20 at 7.21, 18 at
1.31, 17 at 2.49, 13 at 3.86 and 2.64, and 36 more of 2-11 meters. The two consecutive 2.0 milliohm lines are found
as true lines, differing by one home (LOAD24, phase C, bus 458). Three junction lines are under 1 milliohm and merged
into their parent (not in the truth): 615 -> 666 (16 meters, 0.74), 505 -> 578 (19, 0.80), 114 -> 127 (5, 0.37). No kid
cable is dropped. Seed 81 index 0 checks (`feeder_check.py FIEEE`): largest drop 6.97% (min 0.947 pu); LinDistFlow -
exact 2.5e-3 pu (3.6% of the largest drop); losses 1.94%; the gate's share -0.06% (off). Figure
`figures/e15_ieee_grid.png` (the feeder in its coordinates, true lines blue, the two 2.0 milliohm lines orange, the
three merged lines red). This is a much deeper tree than any main case (50 lines over 55 meters, 30 of them with 2-3
meters behind 6-20 milliohm of service-and-street cable).

**FIEEE seed 81 (2026-12-06; rows `e15_ieee_81.jsonl`, 2 load draws, SB and X240 at 8 + 0; scored with
`feeder_score.py` and `feeder_phase_score.py`).**

| method | MAST accuracy | right path | junction lines found | mean F1 | extra lines | lines certified |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| best builder (rnj, retrospective) | 37.3% (21, 20 of 55) | 0% | 37 of 100 | 0.359 | 69 | - |
| SB | 28.2% (15, 16) | 0% | 22 of 100 | 0.254 | 51 | - |
| proposed (X240) | 28.2% (15, 16) | 0% | 22 of 100 | 0.254 | 51 | 19 (all true lines) |

X240's tree is SB's on both draws. Of the 50 true lines, none with 4 or more meters is found (not the 53-meter line at
5.63 milliohm, not 280 -> 373 or 373 -> 391); the lines found are 2-3 meter lines. **The reason is the phases:** all 22
true lines X240 finds and all its 50 extra lines but one hold meters of one phase only, while 30 of the 50 true lines
(every large one) hold meters of two or three phases. A home's voltage sees another home's load through a shared line in
full only on the same phase; on another phase only through the mutual (neutral) term, Re(Zm e^{j(theta_psi -
theta_phi)}), about -Zm/2, so a single-phase-equivalent model finds each phase's tree, not the three-phase lines. Against
the per-phase truth (each true line cut to one phase's meters, 2 or more kept, plus each phase as a group; 51 lines):
SB and X240 MAST 28 and 39 of 55, lines 32 and 35 of 51 true, 5 and 1 extra; the best builder (rnj) MAST 35 and 34, lines
47 and 49 of 51 true, 6 and 4 extra. The same holds for the EDP layouts in principle (their customers sit on three
phases too; their rows are not in yet). Open for the user: what truth E15 scores against (the three-phase lines, or the
per-phase trees, as phase identification first and then a tree per phase), and whether the method is given the phases.

**F397 seed 81 (2026-12-06; rows `e15_f397_81.jsonl`, 2 load draws).** The same picture. Against the case's truth (3
lines, all mixed-phase): MAST best builder (rg, retrospective) 10.3% (7, 7 of 68), SB 16.9% (12, 11), X240 26.5% (17,
19); neither cabinet line found by any method on either draw; extra lines 60, 27, 42; X240 certified nothing. X240's
lines: 38 of one phase, 4 mixed, none true. Against the per-phase truth (15 lines): SB MAST 35 and 33 of 68, lines 5
and 5 of 15 true; X240 MAST 44 and 51, lines 7 and 9 true (15 and 11 extra); rnj MAST 10 and 10. Here X240 is well
ahead of SB and the builders on either truth.

**Every load three-phase (2026-12-06, the user: "I told that treat all the system as a three phases system, load at
three phase, line at three phases").** The FIEEE and F397 rows above hung each customer on its dataset phase, which was
not the design. Now `FeederCase.three_phase` (True for every evaluation `make_feeder` builds; False for the rows above,
so they are still read as they ran): each meter's P and Q split equally over the three phases, its voltage the mean of
its three phase-to-neutral voltages; the lines stay three-phase with their neutral (mutual) term, which a balanced load
no longer drives. The fuse cap keeps the dataset's phases (a home 14.5 kW, a three-phase customer 43.5 kW). The truth is
the three-phase lines, as before. The per-phase truth above (each true line cut to one phase's meters, 2 or more kept,
plus each phase's meters as one group) was only a diagnostic of the single-phase rows: its phase groups are not lines of
the network, so it is not used for three-phase loads. Seed 81 index 0 checks: largest drop F397 1.56%, F34 3.68%, F95
1.78%, F83 0.49%, FIEEE 2.99%; LinDistFlow - exact at most 0.16-1.48% of the largest drop; losses 0.2-1.5%; the gate off
everywhere. Rows `e15_3ph_81.jsonl` (all five layouts, 2 load draws, SB and X240; the load draws are the same as the
single-phase rows').

Seed 81 results, every load three-phase (10 cases; `feeder_score.py`). Six cases first failed at start with MemoryError
(5 workers beside the R-hat test on this PC; `e15_3ph_81.part1.*`) and were run again with 3 workers. Junction lines on
FIEEE are counted over all 50 true lines. The best builder is chosen per layout (the user, 2026-12-06: "We should
compare with the best builder, not only RNJ"; `feeder_score.py` until then chose one builder over all rows, rnj, which
FIEEE decided). Of the nine builders, rg is the best on every EDP layout (12.5-14.1%; the others 6.4-12.2%, 98-152
extra lines over two cases); rnj on FIEEE:

| layout | best builder (retrospective) MAST | SB MAST | proposed (X240) MAST | X240 right path | X240 junction lines found | X240 extra lines | X240 certified |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| F397 (68 meters, 2 cases) | rg 12.5% | 55.9% | **79.4%** | 47.1% | 2 of 4 | 3 | 0 |
| F34 (78, 2) | rg 14.1% | 45.5% | **62.2%** | 39.7% | 6 of 6 | 3 | 5 |
| F95 (74, 2) | rg 12.8% | 27.7% | **41.2%** | 14.2% | 5 of 6 | 2 | 1 |
| F83 (51, 2) | rg 12.7% | 66.7% | **100.0%** | 100.0% | 2 of 2 | 0 | 0 |
| pooled, the 4 EDP layouts (8 cases) | 13.1% (259 extra lines) | 47.2% (4) | **67.9%** (8) | 45.9% | 15 of 18 | 8 | 6 |
| FIEEE (55, 2; dropped) | rnj **68.2%** | 28.2% | 40.9% | 3.6% | 34 of 100 | 3 | 25 |

Case by case against the single-phase rows (same load draws; MAST meters kept, SB / X240): F397_0 12 / 17 -> 38 / 59,
F397_1 11 / 19 -> 38 / 49; FIEEE_0 15 / 15 -> 17 / 27, FIEEE_1 16 / 16 -> 14 / 18 (F34, F95, F83 have no single-phase
rows: that run was stopped). So with three-phase loads X240 beats SB on all 10 cases and finds the junction lines on the
EDP feeders (15 of 18; with single-phase loads none on F397), but F397's 35-meter line (the second junction line) is
missed in both cases. On FIEEE (50 nested lines, many of 1-3 m of cable) the retrospective rnj builder keeps more meters
(37-38 of 55) than X240 (18-27), with 24 extra lines a case against X240's 0-3; X240 certifies 25 of its 34 junction
lines found there.

FIEEE diagnosis (the user: "Yes, diagnose them"). By each true line's evidence (H without the line minus H of the
truth): FIEEE_0 has 18 lines above 0 and X240 finds all 18; FIEEE_1 has 12 and X240 finds 8. The other 32 and 38 lines
are at or below 0 (most near -7, a line the data do not see; 17 of them are 2-meter pairs a few metres of cable apart);
X240 finds 5 and 3 of them, rnj 20 and 21 (from its construction, not from the data). X240's tree scores 163.7 better
than the truth on FIEEE_1, so the search is not what falls short. FIEEE_1's four misses with evidence above 0:
- [13, 14] (evidence 1.1) and [37, 38, 39] (6.6): X240 found both; the decided step dropped them (rises 1.6 and 3.76,
  below m = 4.6) and lists them as undecided, the open questions probing's ATTACH asks the next day. Together they lower
  H by 5.35, but each alone is not decided at m.
- [11, 12] (4.8): X240 reports [10, 11, 12]; the data prefer it by 1.39 on the truth and by 1.49 on X240's tree, so
  meter 10's cable is not seen (in the builders' pool; not a search miss).
- [22..27] (3.1): X240 reports [22..28]; on X240's tree the data prefer it by 0.92, on the truth [22..27] by 2.05; both
  below m, and the true line was in no builder's tree.
So none of the four is a search failure: each is below the margin of decision. FIEEE's shortfall is what the passive
data can decide, and only data (more days, probing on the undecided lines) can move it.

A lower price per line (the user asked, for FIEEE's many 2-meter lines; not changed): the price is 7.3 (alpha N / 2),
and a line is kept when its fit gain beats the price by m. True lines kept on the truth at price 7.3 / 3 / 1 / 0:
FIEEE_0 15 / 17 / 21 / about 23 of 50, FIEEE_1 9 / 12 / 15 / about 16. Most 2-meter lines gain 0-1, the size of a
false nested line's chance gain (up to 2.2 among the 9 such lines FIEEE's nesting allows), so no price separates them.
A price change would be a method change for every layout (a registered deviation), so only a labelled seed-81
sensitivity could test it.

FIEEEM (the user: "test by change the load mode to which M cases using"): FIEEE with the M cases' homes (der
mg_balanced: 32 and 33 of the 55 homes microgrid PCC nodes with PV and a battery), the twin of FIEEE (the same
profiles, days, power factors, noise; `feeder_case.DER_OF`, `TWIN_OF`; `FeederCase.loads` now applies `mg_net` with
der). Rows `e15_ieeem_81.jsonl`. MAST accuracy: X240 38.2% (26 and 16 of 55; FIEEE 27 and 18), SB 16.4% (11 and 7;
FIEEE 17 and 14), rnj 60.0% (33 and 33; FIEEE 38 and 37); X240 extra lines 0 and 3, 20 lines certified. The batteries
flatten P (per-meter std 0.0038 against 0.0044 pu), so fewer lines have evidence above 0 (15 and 11; FIEEE 18 and 12);
X240 finds 15 of 15 and 8 of 11 of them. The M cases' homes do not help FIEEE: slightly less to see.

FIEEE and FIEEEM dropped from E15 (the user, 2026-12-06: "may drop the FIEEE case, may seek more cases in EDP that has
similar structure"); their rows and the layouts stay for the record. Karunarathne et al. test two Project EDGE networks
once each (No. 1: 14 customers, real data; No. 2: 46 customers, synthetic data), so E15 stays on real EDP feeders.

Three more EDP feeders like 39_7, from the screen's free feeders (not Stage M, not among the 33 used) with three
lines of 1 to 5 milliohm holding 30% or more of the customers (`F36`, `F100`, `F101`; seed 81 index 0 checks):

| layout | transformer, feeder | meters (three-phase) | true lines (meters at milliohm) | largest drop; LinDistFlow - exact (of the drop); losses |
| --- | --- | ---: | --- | --- |
| F36 | TD006563 feeder36 (37_4) | 52 (7) | 39 at 2.43, 27 at 3.19 in series; 16 at 1.10, 12 at 1.08, 11 at 52.2 (a 13-meter bus cable of 0.69 dropped) | 0.89%; 0.32%; 0.20% |
| F100 | TD402085 feeder100 (48_3) | 49 (5) | 34 at 6.93 holding 33 at 1.48; 17, 16, 15 at 2.4-6.5 | 1.54%; 0.62%; 0.72% |
| F101 | TD402085 feeder101 (48_4) | 50 (5) | 49 at 1.69 holding 28 at 10.31; 21, 15, 13 at 2.2-9.3 | 1.39%; 0.53%; 0.50% |

The gate is off on all three. Rows `e15_more_81.jsonl` (2 load draws, SB and X240, every load three-phase).

Seed 81 results on the seven EDP layouts (14 cases, 8 + 0; `feeder_score.py e15_3ph_81.jsonl e15_more_81.jsonl
--layouts=F397,F34,F95,F83,F36,F100,F101`; best builder per layout, retrospective; MAST accuracy, extra lines):

| layout | best builder | SB | proposed (X240) | X240 junction lines found | X240 certified |
| --- | ---: | ---: | ---: | ---: | ---: |
| F397 | rg 12.5% | 55.9% | **79.4%** | 2 of 4 | 0 |
| F34 | rg 14.1% | 45.5% | **62.2%** | 6 of 6 | 5 |
| F95 | rg 12.8% | 27.7% | **41.2%** | 5 of 6 | 1 |
| F83 | rg 12.7% | 66.7% | **100.0%** | 2 of 2 | 0 |
| F36 | rg 19.2% | **65.4%** | 55.8% | 1 of 4 | 0 |
| F100 | rnj 15.3% | 36.7% | **92.9%** | 2 of 4 | 2 |
| F101 | rg 16.0% | 38.0% | **47.0%** | 2 of 4 | 2 |
| pooled (14 cases) | 14.5% (449 extra lines) | 47.2% (10) | **66.8%** (17) | 20 of 30 | 10 |

Case by case (MAST meters, SB / X240): X240 above SB on 12 cases, equal on F36_1 (29 / 29), below on F36_0 (39 / 29;
X240 finds neither junction line there, with 3 extra lines). F100: 44 and 47 of 49 (SB 18 and 18). F101: 28 and 19 of
50 (SB 22 and 16).

F36_0 traced (the user: "Yes, trace it"): the data, not the search. H, lower better: X240's tree beats SB's by 3.66
and the truth by 10.61, so X240 found the better-scoring tree and SB keeps more meters with a tree the data score
worse. F36's two bus groups (12 meters at 1.08 milliohm, 16 at 1.10) have true evidence -7.00 and -4.16: neither
method can see them, and each missed group costs MAST all but one of its meters. X240's other errors are single
meters across lines: meter 0 (bus 1 of kid 0, at the root junction) inside its 40 (the true 39), meters 15 and 22 of
the 12-meter bus inside its 28 (the true 27), and a 3-meter extra line {17, 24, 29} (two of that bus and one of the
16). Each fix alone raises H (+0.57, +0.58, +5.07 removing the 3-line, +2.65 moving meter 29 into the 28); all of them
together lower it by 0.56, a tie within m, and give only 30 of 52, because the two bus groups stay missing. SB's 39 of 52
comes from one line, 15 of the 16-meter bus, that the data do not support. Like F95, F36's losses are bus cables of
about 1 milliohm; certificates on X240's F36 lines: none.

Probing on the EDP layouts (the user, 2026-12-06: "And apply the probing", "And Add probing strategy"): the registered
rung, 5 + 1 against 6 + 0, with the frozen day (`main_cases.py full --days 6 --splits 1 --no-fair --arms SB,X240`, the
main runs' budget 12, 2000, 30000, 20000; SB and the builders on the 6 + 0 data). Probing reads go through each
feeder's three-phase LinDistFlow (`Simulator.hours` calls `FeederCase.flow`); the participants' world is the main
cases' (households, 40% taking part). Seed 81: F83_0 first as a check (`e15_d6_81.jsonl`, `e15_x5_81.jsonl`), then the
other 12 cases of F397, F34, F95, F36, F100, F101 (`e15_d6_81b.jsonl`, `e15_x5_81b.jsonl`), then F83_1.

F83 done (2026-12-07; logs `e15_x5_81_test.log`, `e15_x5_81_f83b.log`). MAST accuracy, 6 + 0 / 5 + 0 start / 5 + 1
(truth: the 35-meter line holding the 18-meter line):
- F83_0 (start day 0): X240 51/51 at 6 + 0; 5 + 1 51/51 from a 51/51 start, the meter gap to the nearest rival 3.93
  -> 6.13 (still below the certificate), 599 CNY. SB 34/51, the best builder (rg) 8/51.
- F83_1 (start day 2): X240 50/51 at 6 + 0 (meter 29 left off the 35-meter line); 5 + 0 started at 48/51 (19, 29, 30
  off) and 5 + 1 ended at 49/51 (19 moved in, 29 and 30 still off), 652 CNY. So 5 + 1 is one meter below 6 + 0 on this
  case. At the day's end the two missing moves are the lowest rivals ("L1 meter 30" -1.30, "L1 meter 29" -0.95, below
  0: the evidence now favours them) but the day-end tree has not taken them. SB 34/51, rg 6/51.

The other 12 (2026-12-07; log `e15_x5_81b.log`): 9 probing days ran; F95_0, F397_0 and F397_1 failed with MemoryError
(about 1 GB arrays, 7 workers on this PC at once) and rerun on 1 worker (`e15_x5_81b_rerun.log`; the 6 + 0 rows are
kept). F95_0 and F397_0 finished on the rerun; F397_1 failed again with MemoryError (a 2.3 GiB array in the
order's exact shortlist, probe_order_exact.exact, with the span-16 and A/M runs on the PC at the same time) and waits for
a quieter PC or the server. MAST accuracy (meters kept), 13 cases (the two rerun rows' 6 + 0 certificates not tabulated: –):

| case | start day | meters | best builder 6+0 | SB 6+0 | X240 6+0 | 5+0 start | 5+1 | 5+1 - 6+0 | extra lines 6+0/5+1 | certified 6+0/5+1 | CNY |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| F34_0 | 9 | 78 | rg 10 | 41 | 41 | 43 | 43 | +2 | 1/1 | 0/1 of 7 | 846 |
| F34_1 | 1 | 78 | rg 10 | 32 | 42 | 41 | 41 | -1 | 1/1 | 0/0 of 7 | 1152 |
| F95_1 | 9 | 74 | rg 10 | 21 | 37 | 24 | 35 | -2 | 2/1 | 1/0 of 7 | 1328 |
| F83_0 | 0 | 51 | rg 8 | 34 | 51 | 51 | 51 | 0 | 0/0 | 0/0 of 2 | 599 |
| F83_1 | 2 | 51 | rg 6 | 34 | 50 | 48 | 49 | -1 | 1/1 | 0/0 of 2 | 652 |
| F36_0 | 8 | 52 | rg 9 | 29 | 25 | 23 | 24 | -1 | 2/2 | 0/0 of 5 | 715 |
| F36_1 | 6 | 52 | rg 11 | 29 | 29 | 29 | 28 | -1 | 1/2 | 0/0 of 5 | 601 |
| F100_0 | 6 | 49 | rnj 7 | 18 | 44 | 39 | 42 | -2 | 2/2 | 1/1 of 5 | 922 |
| F100_1 | 8 | 49 | rnj 7 | 18 | 47 | 46 | 46 | -1 | 1/1 | 1/1 of 5 | 761 |
| F101_0 | 1 | 50 | rg 8 | 21 | 26 | 27 | 27 | +1 | 2/1 | 1/1 of 5 | 989 |
| F101_1 | 8 | 50 | rg 7 | 16 | 18 | 18 | 19 | +1 | 2/1 | 1/1 of 5 | 939 |
| F95_0 | 0 | 74 | rg 9 | 20 | 24 | 24 | 24 | 0 | 1/1 | –/0 | 1067 |
| F397_0 | 6 | 68 | rg 6 | 38 | 46 | 60 | 60 | +14 | 1/2 | –/0 | 645 |
| F397_1 | 5 | 68 | rg 8 | 38 | 46 | 45 | 45 | -1 | 1/1 | –/0 | 947 |

Pooled, 11 cases, 634 meters: best builder 14.7%, SB 46.2%, X240 6 + 0 64.7%, 5 + 0 start 61.4%, 5 + 1 63.9%. The
probing day adds 16 meters over its own start (F95_1 24 -> 35, F100_0 39 -> 42) but one more passive day adds 21: 5 + 1
is above 6 + 0 on 3 cases, equal on 1, below on 7 (by 1-2 meters each). Extra lines 15 -> 13, certificates 5 and 5,
9502 CNY.

With F95_0 and F397_0 (13 cases, 776 meters): best builder 13.9%, SB 45.2%, X240 6 + 0 61.9%, 5 + 0 start 61.0%,
5 + 1 63.0%; 5 + 1 above 6 + 0 on 4 cases, equal on 2, below on 7; 11214 CNY. The pooled gain is F397_0 alone, and
it is not probing's: its 5-day start already keeps 60 of 68 against 46 for the 6-day passive tree (one more passive day
made Algorithm 1's tree worse there), and the probing day keeps the start's 60. F95_0's day changes nothing (24 -> 24).
F397_1 (run on the server, 2026-12-08, from `~/Topo_e15` at 5502d10, Python 3.11 and Gurobi 13 as the PC; 225 min;
log `e15_x5_f397_1_server.log`): 6 + 0 46, start 45, 5 + 1 45. All 14 cases (844 meters): best builder 13.7%, SB 46.1%,
X240 6 + 0 62.3%, 5 + 0 start 61.4%, 5 + 1 63.3%; 5 + 1 above 6 + 0 on 4, equal on 2, below on 8; 12161 CNY. Without
F397_0 (where the start, not the day, gains) 5 + 1 is below 6 + 0 pooled.

Why 5 + 1 ends below 6 + 0 (the user, 2026-12-07: "Why the probing actioned worse? analyze it";
`diagnostics/e15_probe_scores.py`, scores in `e15_probe_scores.json`). Each 5 + 1 data set was rebuilt from its logged
orders (probe_cert.rebuild_day, the row's world). Five trees were scored by H (a cost: lower is better) on the 5 + 0,
6 + 0 and 5 + 1 data: the truth, X240's 6 + 0 tree, the 5 + 0 start, the day's leader after the end climb, and the
day's returned tree.
- The probing day's data are not less informative. The truth's deficit to the best of the five trees falls from 118.3
  (5 + 0) to 111.4 with a passive day and to 105.1 with the probing day (lower than 6 + 0 on 7 of 11 cases).
- The day's end returns worse trees than its data support. On the 5 + 1 data the 6 + 0 tree scores better than the
  day's returned tree on 8 of 11 cases (by 0.1-4.9; F95_1 4.9, F34_0 4.4). The returned tree is better only on F100_0
  (6.7) and F101_1 (4.6). Two rules cause it. (1) The day keeps its leader unless Algorithm 1's rerun beats it by
  m = 4.6 (KEEP_MARGIN = m), and most of these gaps are below m. (2) The leader is pruned with the wide-node price
  (main_cases.prune, gamma ln(2^c - c - 2) at nodes over K children), which H does not contain. The climbed leader
  scored 10.8 better than the returned tree on F34_0 (5.8 on F34_1, 4.2 on F95_1). The lines dropped there are all
  near-misses of true lines (F95_1: a 30-meter line, 2 meters short of the true 32; F36_1: 38 of 39), worth 8 meters
  of MAST on F34_0 and F34_1.
- The truth is still far behind on F34, F95 and F36 (12-23 on every data set), as in the 8 + 0 traces: the bus cables
  of about 1 milliohm. One more day of either kind does not change that.
- Near-empty meters (mean under 20 W, 9% of meters; none in the dev pool) are 9% of 5 + 1's wrong-path meters, so
  they are not the cause.
Any change to the day's end (a smaller keep margin, no prune on the climbed leader) changes the frozen method: only
as a labelled sensitivity, on the user's word.

Day-end sensitivity (the user, 2026-12-07: "Yes, run it"; `diagnostics/e15_day_end.py`, rows `e15_day_end_81.jsonl`,
log `e15_day_end_81.log`; 1 worker on this PC, 28-106 min a day). A labelled sensitivity, not the frozen method. Each
logged 5 + 1 day's data were rebuilt from its orders and the day's end redone from its logged climbed leader. Variants:
frozen (the registered end: pruned, decided leader kept unless Algorithm 1's rerun beats it by m); margin0 (the same,
margin 0); noprune (margin 0, the leader finished and decided but not pruned with the wide-node price); fresh (Algorithm
1's rerun alone). The check passed: frozen reproduces the logged day tree on 11 of 11. MAST accuracy (meters kept),
extra lines in brackets:

| case | meters | best builder 6+0 | SB 6+0 | X240 6+0 | frozen 5+1 | margin0 | noprune | fresh |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| F34_0 | 78 | rg 10 | 41 | 41 (1) | 43 (1) | 44 (1) | **51** (3) | 44 (1) |
| F34_1 | 78 | rg 10 | 32 | 42 (1) | 41 (1) | 42 (1) | **49** (2) | 42 (1) |
| F95_1 | 74 | rg 10 | 21 | 37 (2) | 35 (1) | 36 (1) | 36 (1) | 36 (1) |
| F83_0 | 51 | rg 8 | 34 | 51 (0) | 51 (0) | 51 (0) | 51 (0) | 51 (0) |
| F83_1 | 51 | rg 6 | 34 | 50 (1) | 49 (1) | 51 (0) | 51 (0) | 51 (0) |
| F36_0 | 52 | rg 9 | 29 | 25 (2) | 24 (2) | 24 (2) | 24 (2) | 24 (2) |
| F36_1 | 52 | rg 11 | 29 | 29 (1) | 28 (2) | 29 (1) | 29 (1) | 29 (1) |
| F100_0 | 49 | rnj 7 | 18 | 44 (2) | 42 (2) | 42 (2) | 42 (2) | 42 (2) |
| F100_1 | 49 | rnj 7 | 18 | 47 (1) | 46 (1) | 44 (2) | 44 (2) | 44 (2) |
| F101_0 | 50 | rg 8 | 21 | 26 (2) | 27 (1) | 25 (2) | 25 (2) | 25 (2) |
| F101_1 | 50 | rg 7 | 16 | 18 (2) | 19 (1) | 19 (1) | 19 (1) | 19 (1) |

Pooled (11 cases, 634 meters): best builder 14.7%, SB 46.2%, X240 6 + 0 64.7% (410), frozen 5 + 1 63.9% (405), margin0
64.2% (407), noprune 66.4% (421), fresh 64.2% (407). Against 6 + 0 case by case (better / equal / worse): frozen 3 / 1 /
7, margin0 3 / 3 / 5, noprune 4 / 2 / 5, fresh as margin0. Extra lines: 6 + 0 15, frozen 13, margin0 15, noprune 16.
Read:
- The keep margin is not the cause. With margin 0 the day picks the rerun on 5 cases; it gains on F34_0, F34_1, F95_1,
  F83_1, F36_1 (+1 to +2) and loses on F100_1 and F101_0 (-2 each), where the rerun wins by 0.2 and 1.6 in H. Gaps
  below m are noise for MAST, as m was set to make them; margin 0 trades +2 meters pooled for no case-level pattern.
- The prune is what costs F34: unpruned, the climbed leader keeps 51 and 49 of 78 (pruned 43 and 41; 6 + 0 41 and 42),
  with 3 and 2 extra lines; nowhere else does it matter: noprune adds 14 meters over margin0, all on F34.
- Even so, noprune is below 6 + 0 on 5 cases (F95_1 -1, F36_0 -1, F100_0 -2, F100_1 -3, F101_0 -1). Those come from
  the probing day's data and its leader, not the end rules: every variant is below 6 + 0 there.
- Not a fair test of the prune alone: 6 + 0's tree is pruned too (Algorithm 1's step), so noprune against 6 + 0 changes
  two things. An unpruned 6 + 0 (and 8 + 0) would be needed before any claim that the wide-node price hurts these
  feeders; with the prior analysis below (real nodes mostly wide), that is the one end-rule question left.

No-prune rung (the user, 2026-12-08: "Yes, run it"): `main_cases.py --no-prune` (PTID_PRUNE=0; default off, so the
frozen method is unchanged; a3d5c58), on the server from `~/Topo_e15`: `full --days 6 --splits 1 --no-fair` (6 + 0 and
5 + 1, both unpruned; rows `e15_np_d6_81.jsonl`, `e15_np_x5_81.jsonl`) and `run --days 8` (`e15_np_d8_81.jsonl`), the
14 cases, SB and X240 with the builders, 14 workers each. To be read case by case against the pruned rows.

No-prune results (2026-12-09; all 14 rows each; the pruned rows: 6 + 0 `e15_d6_81(b)`, 5 + 1 `e15_x5_81(b)`, 8 + 0
`e15_3ph_81` + `e15_more_81`, the same cases (feeder records equal)). MAST, meters kept, pruned / unpruned; extra lines
in brackets:

| case | n | best builder 6 | SB 6 | SB 8 | 6 + 0 | 5 + 1 | 8 + 0 |
|---|---:|---:|---:|---:|---|---|---|
| F397_0 | 68 | 6 | 38 | 38 | 46 / 46 (1/1) | 60 / 60 (2/2) | 59 / 46 (2/1) |
| F397_1 | 68 | 8 | 38 | 38 | 46 / 46 (1/1) | 45 / 45 (1/1) | 49 / 49 (1/1) |
| F34_0 | 78 | 10 | 41 | 39 | 41 / 49 (1/2) | 43 / 48 (1/3) | 54 / 54 (2/2) |
| F34_1 | 78 | 10 | 32 | 32 | 42 / 42 (1/1) | 41 / 41 (1/1) | 43 / 43 (1/1) |
| F95_0 | 74 | 9 | 20 | 21 | 24 / 24 (1/1) | 24 / 24 (1/1) | 24 / 24 (0/0) |
| F95_1 | 74 | 10 | 21 | 20 | 37 / 37 (2/2) | 35 / 36 (1/1) | 37 / 37 (2/2) |
| F83_0 | 51 | 8 | 34 | 34 | 51 / 51 (0/0) | 51 / 51 (0/0) | 51 / 51 (0/0) |
| F83_1 | 51 | 6 | 34 | 34 | 50 / 50 (1/1) | 49 / 49 (1/1) | 51 / 51 (0/0) |
| F36_0 | 52 | 9 | 29 | 39 | 25 / 25 (2/2) | 24 / 24 (2/2) | 29 / 29 (3/3) |
| F36_1 | 52 | 11 | 29 | 32 | 29 / 29 (1/1) | 28 / 29 (2/1) | 29 / 29 (1/1) |
| F100_0 | 49 | 7 | 18 | 18 | 44 / 44 (2/2) | 42 / 46 (2/1) | 44 / 44 (2/2) |
| F100_1 | 49 | 7 | 18 | 18 | 47 / 47 (1/1) | 46 / 46 (1/1) | 47 / 47 (1/1) |
| F101_0 | 50 | 8 | 21 | 22 | 26 / 26 (2/2) | 27 / 27 (1/1) | 28 / 28 (1/1) |
| F101_1 | 50 | 7 | 16 | 16 | 18 / 18 (2/2) | 19 / 18 (1/1) | 19 / 19 (1/1) |
| pooled (844) | | 13.7% | 46.1% | 47.5% | 62.3% / 63.3% | 63.3% / 64.5% | 66.8% / 65.3% |

- Unpruned against pruned: 6 + 0 1 better, 13 equal (F34_0 41 -> 49, one more extra line); 5 + 1 4 better, 9 equal,
  1 worse (F34_0 +5, F100_0 +4, F95_1 +1, F36_1 +1; F101_1 -1); 8 + 0 0 better, 13 equal, 1 worse (F397_0 59 -> 46).
  The prune changes the tree on 1-5 cases a rung, and its effect has no one sign: it costs F34_0 8 meters at 6 days
  and is worth 13 on F397_0 at 8.
- Unpruned 5 + 1 against unpruned 6 + 0: 3 better (F397_0 +14, F100_0 +2, F101_0 +1), 4 equal, 7 worse (each -1):
  the picture of the pruned rungs (4 / 2 / 8). The prune is not why the probing day does not help.
So the wide-node price stays (registered); no-prune is no candidate. What holds the day back is its questions
(below).

How to improve probing (2026-12-09; the user: "Can we improve the probing strategy?", "Yes, run them", "you can
conduct more experiments to achieve a better result", "we need to identify how to improve it, just give more
time?", "Yes, run it"). Seed 81, the 14 cases, all on the server; none changes the frozen method:
- Missing-lines check (`diagnostics/e15_missing_lines.py`, rows `e15_missing_lines_81.jsonl`): for each true line the
  5 + 0 start misses, its node in the start, its rank among the node MIQP's 25 best unions there (no-good cuts, each
  solve exact up to 60 s), and dH = H(start + line) - H(start) at the case's voltage noise (5e-4) and at 2e-4, 1e-4,
  1e-5, 1e-7. First cases: the missing lines are mostly rank 1 at their node (F100_1, F101_0, F101_1; F100_0 1, 3, 12),
  often at nodes of 3-4 children (the "new at" question needs 5), and at 5e-4 they score +2.0 to +5.5 (the data do
  not yet favour them), while at 2e-4 they are favoured by 8 to 29 (past m).
  All 14 (2026-12-09; F83_0 misses none): 38 missing true lines (12-49 meters).
  - 8 cross a line of the start (F36_0 3, F101_1, F397_0, F397_1, F36_1, F95_1 1 each): no one new line can be them;
    only a question that also moves the crossing line could.
  - The other 30 are unions at one node: 7 are the node's best union (rank 1), 5 rank 2-14, 18 are not among the 25
    best. The 18 sit at wide nodes (15-32 children), where the 60 s node MIQP proved optimality in 0-2 of 25 solves.
  - Search misses: at 3 of them the solve's best union scores worse than the true line, so it is time-limited, not
    H: F36_1 L1 (28 children) misses the 27-meter line at -5.19 (past m: Algorithm 1 would accept it if found) and
    the 16-meter at -3.65 (best found +2.88); F397_1 L1 (32 children) misses the 35-meter at -0.61 (best found +6.98).
  - Visibility. dH of the 30 at the cases' voltage noise 5e-4: 6 below 0, 1 below -m. At 2e-4: 27 below 0, 25 below
    -m. At 1e-4: all 30 below -m. So on the same 5 days, a voltage reading 2.5 times more accurate would make 25 of the
    30 true lines acceptable, and 5 times more accurate all of them. The lines are not misfit by H; they are below the
    noise. In H terms, 2e-4 is 6.25 times the evidence per hour of 5e-4 (H's fit term grows as 1/sigma^2): one probing
    day would have to give about what 25-30 passive days give to stand in for it.
  Reading: the strategy loses some lines (18 never asked at wide nodes, 3 search misses, 8 crossing), but even a
  perfect question set meets the noise wall: most true lines need several times the passive evidence. The ceiling test
  measures how much of that one day's orders can supply.
- `--new-line-kids 3` (labelled sensitivity, e7040fa's parent 51d8358; PTID_NEW_LINE_KIDS, default 5): the day's
  "new at" questions at every node of 3 or more children. 5 + 1 from the same 6 + 0 rows; rows `e15_nlk_x5_81.jsonl`.
- The ladder at 8 days, 7 + 1, 6 + 2, 5 + 3 (the frozen day; "more time"), against 8 + 0 case by case; rows
  `e15_lad_x_81.jsonl` (8 + 0 `e15_lad_d8_81.jsonl`).
- Ceiling test (`--oracle`, e7040fa; DIAGNOSTIC ONLY, never the method; PTID_ORACLE): the 5 + 1 day is told the true
  lines its start misses, each the question "oracle j" = T + L at every build, kept open while its gap is below
  ORACLE_AIM = 4m (so orders work on it even from beyond m). `only`: these questions alone, every order aimed at them
  (the most one day can show); `add`: beside the day's own questions (is a true line won once it is asked?). Reading:
  if `only` accepts the true lines, the question set and its weights are what the method loses (then find realistic
  ways to ask them); if even `only` moves them about 2 units, as the logged days did, one day's orders cannot see
  these splits (order cap 25% of demand, about 1 milliohm, 5e-4 voltage noise), and the levers are days, power and
  meters, each priced. Local check (F100_1's start): its two missing lines (15 and 33 meters) become "oracle 0/1" at
  +5.46 / +3.48, passive evidence 0.010 / 0.036 per hour (0.2-0.9 a day): what moves them must come from the orders.
  Rows `e15_orc_{only,add}_x5_81.jsonl`.

Results (2026-12-09; `only`, `add` and `--new-line-kids 3` done, the 8-day ladder still running). MAST kept
meters, seed 81; both runs' 5 + 0 starts equal the logged ones except F36_0's, which differ in both runs:

| case | n | best builder 6 | SB 6 | 5+0 start | 5+1 logged | 5+1 oracle only | 5+1 nlk 3 | 6+0 | oracle lines (meters) | in oracle tree |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|---:|
| F397_0 | 68 | 6 | 38 | 60 | 60 | 60 | 60 | 46 | 13, 35 | 0 |
| F397_1 | 68 | 8 | 38 | 45 | 45 | 45 | 45 | 46 | 13, 35 | 0 |
| F34_0 | 78 | 10 | 41 | 43 | 43 | 51 | 43 | 41 | 13, 17, 17 | 0 |
| F34_1 | 78 | 10 | 32 | 41 | 41 | 41 | 41 | 42 | 13, 17, 17 | 0 |
| F95_0 | 74 | 9 | 20 | 24 | 24 | 24 | 24 | 24 | 13, 18, 23, 32 | 0 |
| F95_1 | 74 | 10 | 21 | 24 | 35 | 38 | 36 | 37 | 13, 18, 23, 32 | 0 |
| F83_0 | 51 | 8 | 34 | 51 | 51 | 51 | 51 | 51 | - | - |
| F83_1 | 51 | 6 | 34 | 48 | 49 | 51 | 49 | 50 | 35 | 1 |
| F36_0 | 52 | 9 | 29 | 23 | 24 | 24 | 24 | 25 | 12, 16, 27, 39 | 0 |
| F36_1 | 52 | 11 | 29 | 29 | 28 | 30 | 29 | 29 | 12, 16, 27, 39 | 2 |
| F100_0 | 49 | 7 | 18 | 39 | 42 | 47 | 39 | 44 | 15, 16, 33 | 1 |
| F100_1 | 49 | 7 | 18 | 46 | 46 | 46 | 46 | 47 | 15, 33 | 0 |
| F101_0 | 50 | 8 | 21 | 27 | 27 | 27 | 27 | 26 | 15, 49 | 0 |
| F101_1 | 50 | 7 | 16 | 18 | 19 | 18 | 18 | 18 | 13, 15, 21, 49 | 0 |
| pooled (844) | | 13.7% | 46.1% | 61.4% | 63.3% | 65.5% | 63.0% | 62.3% | 38 lines | 4 |

- Oracle `only` against the logged 5 + 1: 5 better (F34_0 +8, F100_0 +5, F95_1 +3, F83_1 +2, F36_1 +2), 8 equal,
  1 worse (F101_1 -1); pooled +19 meters, still below 8 + 0 (66.8%). Of the 38 true lines, 4 end in the day's tree.
- The gaps hardly move. Each day asks at most 3 oracle questions (those that make laminar trees); over 24 hours of
  orders aimed only at them, the 28 open oracle gaps H(T + L) - H(T) go from a median of +5.0 to +4.4 (first hour ->
  last; median change -0.7, largest -6.3): F100_0 oracle 0 +4.84 -> -1.46, F101_1 oracle 0 +5.63 -> +2.46, F36_0 oracle 3 +2.95 -> +0.75, and the others
  within +-1.5 or upward. The ones already favoured at the start drift further (F397_1 -0.61 -> -4.48,
  F95_1 -2.10 -> -2.78, F101_0 -0.26 -> -2.18) but none past -m inside the day; F83_1's 35-meter line (+1.15 ->
  -3.79 at hour 13) is the only one accepted. Closing a +5 gap to -m needs about 10 units; at the median pace of
  0.7 a day that is over 10 days of aimed orders per line.
- `--new-line-kids 3` against the logged 5 + 1: 2 better (F95_1 +1, F36_1 +1), 2 worse (F100_0 -3, F101_1 -1),
  10 equal; pooled 63.0% against 63.3%: asking new lines at 3-4-child nodes does not help on one day. Keep 5.
- Oracle `add` (the told lines beside the day's own 58-637 questions; rows `e15_orc_add_x5_81.jsonl`, same starts):
  pooled 63.6% against 63.3% logged. 3 better (F397_1 +3, F36_1 +2, F95_1 +1), 2 worse (F100_0 -2, F101_1 -1),
  9 equal; 2 of the 38 true lines end in the tree (F36_1, F101_1). Shared with the day's own questions, the told lines'
  gaps move no more than under `only` (F100_0 oracle 0 +4.84 -> -1.86, F83_1 +1.15 -> -0.68, not accepted). So
  asking the true lines is not enough either: once asked, one day still cannot win them.
Reading: the strategy is not what limits one probing day here. Even told the exact missing lines and spending every
order on them, the day moves their gaps about 1 unit; the gain (+2.2 points pooled) comes mostly from the end-of-day
Algorithm 1 refit on the aimed data, not from accepted lines. The limit is evidence per day under 5e-4 voltage noise
with orders capped at 25% of demand: the levers are more probing days, more order power, or better voltage meters,
each priced. On the method side, only the wide-node search (3 time-limited misses, one past m) can be fixed without
new evidence.

The 8-day ladder (2026-12-10; the frozen day, a3d5c58; rows `e15_lad_d8_81.jsonl`, `e15_lad_x_81.jsonl`): MAST kept
meters, all 14 cases, the same 8 days split into passive + probing days.

| case | n | best builder 8 | SB 8 | 8+0 | 7+0 start | 7+1 | 6+0 start | 6+2 | 5+0 start | 5+3 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| F397_0 | 68 | 7 | 38 | 46 | 47 | 57 | 46 | 58 | 60 | 60 |
| F397_1 | 68 | 10 | 38 | 49 | 44 | 51 | 46 | 52 | 45 | 51 |
| F34_0 | 78 | 11 | 39 | 54 | 52 | 52 | 41 | 52 | 43 | 54 |
| F34_1 | 78 | 11 | 32 | 43 | 43 | 53 | 42 | 42 | 41 | 65 |
| F95_0 | 74 | 10 | 21 | 24 | 24 | 24 | 24 | 36 | 24 | 24 |
| F95_1 | 74 | 9 | 20 | 37 | 37 | 37 | 37 | 37 | 24 | 45 |
| F83_0 | 51 | 5 | 34 | 51 | 51 | 51 | 51 | 51 | 51 | 51 |
| F83_1 | 51 | 8 | 34 | 51 | 51 | 51 | 50 | 51 | 48 | 51 |
| F36_0 | 52 | 10 | 39 | 29 | 28 | 30 | 25 | 30 | 24 | 30 |
| F36_1 | 52 | 10 | 29 | 29 | 28 | 29 | 29 | 29 | 29 | 29 |
| F100_0 | 49 | 8 | 18 | 44 | 45 | 45 | 44 | 45 | 39 | 46 |
| F100_1 | 49 | 7 | 18 | 47 | 46 | 46 | 47 | 47 | 46 | 46 |
| F101_0 | 50 | 7 | 22 | 28 | 27 | 46 | 26 | 49 | 27 | 48 |
| F101_1 | 50 | 9 | 16 | 19 | 18 | 18 | 18 | 23 | 18 | 24 |
| pooled (844) | | 14.5% | 47.2% | 65.3% | 64.1% | **69.9%** | 62.3% | **71.3%** | 61.5% | **73.9%** |

Against 8 + 0, case by case: 7 + 1 6 better, 5 equal, 3 worse (F34_0 -2, F100_1 -1, F101_1 -1); 6 + 2 7 better, 5
equal, 2 worse (F34_0 -2, F34_1 -1); 5 + 3 8 better, 5 equal,
1 worse (F100_1 -1). Each probing day adds: 8 + 0 65.3% -> 7 + 1 69.9% -> 6 + 2 71.3% -> 5 + 3 73.9%, while the
passive starts fall (64.1, 62.3, 61.5%). So "more time" does work, as more probing days with the frozen day: three
probing days in place of three passive days gain 8.6 points (big gains: F34_1 +22, F101_0 +20, F397_0 +14, F95_1 +8,
F101_1 +5). It also shows 7 + 1 (+4.6 over 8 + 0) gaining more than 5 + 1 did (+1.0 over 6 + 0): the day helps more
from a 7-day start than a 5-day one.

`--short` (30dc7c6, the K-best short list; rows `e15_short_x5_81.jsonl`, stopped by hand after 5 of 14 cases):
F36_1 29, F100_0 39, F100_1 46, F101_0 27, F101_1 18: each equal to its 5 + 0 start; the logged 5 + 1 has 28, 42, 46,
27, 19 (pooled over these 5: start 63.6%, logged 5 + 1 64.8%, short 63.6%). No true line was accepted. Why:
- (A) the pool holds the true lines on 4 of 5 (2 each on F100_0, F100_1, F101_0, F101_1), but not on F36_1, even with
  (B) 300 s at its 28-child node (the 27-meter line at -5.19 is still not found).
- (D) the ranking puts the true lines 6th-24th, and the predicted hours (1-6 h for the top questions) are about 10
  times too optimistic: the top 3's gaps moved 0-3 units in 24 h. They never reach SHORT_AIM = 4m, so none closes and
  the list never moves on: the same 3 false lines took every order of the day (4 of 5 cases had no rebuild).
So the switch as built fails on its own design (an aim of 4m that the day cannot reach, and a ranking that favours
easy false rivals). Not run further; a fixed version would need a closing rule the day can reach, and would still face
the one-day evidence limit the ceiling test measured. The ladder shows the lever that works: more probing days.

More probing days (2026-12-11; the user: "More probing days"; the frozen day, a3d5c58 in `~/Topo_e15`; the server;
rows `e15_pd_x_81.jsonl.gz` (4 + 4, 3 + 5 on seed 81, 8 + 0 the ladder's `e15_lad_d8_81.jsonl`),
`e15_pd_d8_8283.jsonl` and `e15_pd_x_8283.jsonl.gz` (seeds 82-83: 8 + 0, 7 + 1, 6 + 2, 5 + 3); logs `e15_pd_81.log`,
`e15_pd_8283.log`; the probing rows gzipped, 72 and 89 MB as text). MAST kept meters, the end tree of the last day;
(+d) against 8 + 0 of the same case.

Seed 81, the full ladder:

| case | n | best builder 8 | SB 8 | 8+0 | 7+1 | 6+2 | 5+3 | 4+4 | 3+5 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| F397_0 | 68 | 7 | 38 | 46 | 57 (+11) | 58 (+12) | 60 (+14) | 61 (+15) | 62 (+16) |
| F397_1 | 68 | 10 | 38 | 49 | 51 (+2) | 52 (+3) | 51 (+2) | 67 (+18) | 62 (+13) |
| F34_0 | 78 | 11 | 39 | 54 | 52 (-2) | 52 (-2) | 54 (+0) | failed | failed |
| F34_1 | 78 | 11 | 32 | 43 | 53 (+10) | 42 (-1) | 65 (+22) | failed | failed |
| F95_0 | 74 | 10 | 21 | 24 | 24 (+0) | 36 (+12) | 24 (+0) | 24 (+0) | 24 (+0) |
| F95_1 | 74 | 9 | 20 | 37 | 37 (+0) | 37 (+0) | 45 (+8) | 38 (+1) | 44 (+7) |
| F83_0 | 51 | 5 | 34 | 51 | 51 (+0) | 51 (+0) | 51 (+0) | 51 (+0) | 51 (+0) |
| F83_1 | 51 | 8 | 34 | 51 | 51 (+0) | 51 (+0) | 51 (+0) | 51 (+0) | 51 (+0) |
| F36_0 | 52 | 10 | 39 | 29 | 30 (+1) | 30 (+1) | 30 (+1) | 29 (+0) | 29 (+0) |
| F36_1 | 52 | 10 | 29 | 29 | 29 (+0) | 29 (+0) | 29 (+0) | 29 (+0) | 29 (+0) |
| F100_0 | 49 | 8 | 18 | 44 | 45 (+1) | 45 (+1) | 46 (+2) | 45 (+1) | 46 (+2) |
| F100_1 | 49 | 7 | 18 | 47 | 46 (-1) | 47 (+0) | 46 (-1) | 45 (-2) | 46 (-1) |
| F101_0 | 50 | 7 | 22 | 28 | 46 (+18) | 49 (+21) | 48 (+20) | 47 (+19) | 48 (+20) |
| F101_1 | 50 | 9 | 16 | 19 | 18 (-1) | 23 (+4) | 24 (+5) | 21 (+2) | 22 (+3) |

Pooled: best builder 14.5%, SB 47.2%, 8 + 0 65.3%; 7 + 1 69.9%, 6 + 2 71.3%, 5 + 3 73.9% (14 cases); 4 + 4 73.8% and
3 + 5 74.7% on the 12 cases they ran (8 + 0 66.0% on those 12). Against 8 + 0: 4 + 4 and 3 + 5 each 6 better, 5
equal, 1 worse (F100_1). F34 cannot start from 3 passive days: with 78 meters the saturated noise fit
(`model.saturated_sigma2`) has no degrees of freedom left (dof = 0, ZeroDivisionError), so F34_0 and F34_1 have no 4 + 4
or 3 + 5 row (split 5 failed at the start; split 4 is in the same worker part and has no row either). A data limit,
not rerun.

Seeds 82-83 (28 cases; F34_1 s82 failed: its 5 + 3 start's R-hat QP ended with Gurobi status 4, the known F34_1
numeric case, and the row with all three splits was lost; the frozen code is not patched, not rerun):

| case | n | best builder 8 | SB 8 | 8+0 | 7+1 | 6+2 | 5+3 |
|---|---:|---:|---:|---:|---:|---:|---:|
| F397_0 s82 | 68 | 8 | 38 | 48 | 65 (+17) | 63 (+15) | 62 (+14) |
| F397_0 s83 | 68 | 10 | 38 | 47 | 57 (+10) | 56 (+9) | 60 (+13) |
| F397_1 s82 | 68 | 11 | 38 | 62 | 56 (-6) | 46 (-16) | 60 (-2) |
| F397_1 s83 | 68 | 9 | 38 | 44 | 60 (+16) | 63 (+19) | 64 (+20) |
| F34_0 s82 | 78 | 10 | 32 | 42 | 42 (+0) | 51 (+9) | 48 (+6) |
| F34_0 s83 | 78 | 10 | 31 | 46 | 44 (-2) | 60 (+14) | 58 (+12) |
| F34_1 s82 | 78 | 11 | 27 | 46 | failed | failed | failed |
| F34_1 s83 | 78 | 11 | 36 | 46 | 46 (+0) | 46 (+0) | 46 (+0) |
| F95_0 s82 | 74 | 9 | 19 | 42 | 43 (+1) | 41 (-1) | 43 (+1) |
| F95_0 s83 | 74 | 9 | 21 | 24 | 24 (+0) | 24 (+0) | 24 (+0) |
| F95_1 s82 | 74 | 9 | 19 | 31 | 43 (+12) | 45 (+14) | 45 (+14) |
| F95_1 s83 | 74 | 9 | 20 | 24 | 24 (+0) | 24 (+0) | 24 (+0) |
| F83_0 s82 | 51 | 8 | 51 | 51 | 51 (+0) | 51 (+0) | 51 (+0) |
| F83_0 s83 | 51 | 8 | 34 | 51 | 51 (+0) | 51 (+0) | 51 (+0) |
| F83_1 s82 | 51 | 7 | 34 | 51 | 51 (+0) | 51 (+0) | 51 (+0) |
| F83_1 s83 | 51 | 8 | 34 | 51 | 51 (+0) | 51 (+0) | 51 (+0) |
| F36_0 s82 | 52 | 10 | 24 | 26 | 26 (+0) | 26 (+0) | 28 (+2) |
| F36_0 s83 | 52 | 7 | 29 | 27 | 27 (+0) | 29 (+2) | 27 (+0) |
| F36_1 s82 | 52 | 10 | 29 | 29 | 30 (+1) | 31 (+2) | 28 (-1) |
| F36_1 s83 | 52 | 9 | 29 | 38 | 28 (-10) | 28 (-10) | 27 (-11) |
| F100_0 s82 | 49 | 7 | 18 | 27 | 29 (+2) | 46 (+19) | 28 (+1) |
| F100_0 s83 | 49 | 7 | 18 | 44 | 46 (+2) | 46 (+2) | 47 (+3) |
| F100_1 s82 | 49 | 10 | 19 | 29 | 29 (+0) | 30 (+1) | 30 (+1) |
| F100_1 s83 | 49 | 7 | 18 | 46 | 46 (+0) | 47 (+1) | 46 (+0) |
| F101_0 s82 | 50 | 7 | 21 | 29 | 29 (+0) | 29 (+0) | 29 (+0) |
| F101_0 s83 | 50 | 9 | 16 | 46 | 45 (-1) | 47 (+1) | 47 (+1) |
| F101_1 s82 | 50 | 9 | 24 | 49 | 49 (+0) | 49 (+0) | 49 (+0) |
| F101_1 s83 | 50 | 9 | 16 | 22 | 22 (+0) | 21 (-1) | 22 (+0) |

Pooled (all 28 for the 8-day arms): best builder 14.7%, SB 45.7%, 8 + 0 66.2%. On the 27 cases with probing rows:
8 + 0 66.6%, 7 + 1 69.2%, 6 + 2 71.6%, 5 + 3 71.2%. Against 8 + 0: 7 + 1 8 better, 15 equal, 4 worse; 6 + 2 13 / 10
/ 4; 5 + 3 12 / 12 / 3.

Reading. (1) The gain from probing days holds on new load draws: seeds 82-83 gain 2.6, 5.0 and 4.6 points with one,
two and three probing days (seed 81: 4.6, 6.0, 8.6), and probing beats 8 + 0 on 12-13 of 27 cases at two or three
days. (2) It levels off after two or three days: seed 81's 5 + 3, 4 + 4 and 3 + 5 are 73.9, 73.8 and 74.7%, and seeds
82-83's 6 + 2 and 5 + 3 are 71.6 and 71.2%. Fewer passive days give a weaker start, which more probing days only make
up. (3) The same cases stay where they are on every split: F83 (already 51 of 51), F36 (26-38 of 52), F95_0 s83 and
F95_1 s83 (24 of 74), F101_0 s82, F101_1 s82. On seed 81 such cases' missing lines were never asked (the paragraph
below), so more days of the same questions cannot find them; not yet checked on seeds 82-83. (4) Two cases lose with probing at every split: F397_1 s82 (62 -> 56, 46, 60) and F36_1 s83 (38
-> 27-28); their 8 + 0 trees are unusually good draws for that feeder, so the shorter passive start loses more than
the day wins back. Not yet looked at day by day.

What the probing day asks on these feeders (the user, 2026-12-08: "Keep investigating why the probing performance on
these cases"; the 14 logged days' hourly logs; `diagnostics/e15_new_lines.py`, `e15_new_lines_81.json` / `.log`):
- The missing true lines are never a question. The 5 + 0 starts miss 37 true lines of 13-39 meters, and 36 of them are
  still missing at the day's end (F101_1 finds one 13-meter line). The day's "add" questions (probe_cert.additions)
  are 2-4 meters only: the small laterals of the main cases, which these feeders do not have (every real line holds 10
  or more meters; the prior analysis below). They are 56-634 questions a day and carry 53-98% of the hour-0 question
  weight on 12 of 14 cases (24% on F100_0): almost all of the day's attention goes to rivals that cannot be true.
- The only large candidates are the "new at" questions (probe_cert.new_lines: the node MIQP's best new line at each
  node with 5 or more children), 2-6 a case. Rebuilt on each start's 5 passive days, 2 of 55 are true lines (F100_0's
  33-meter line, F101_1's 49-meter line); the rest are fragments of a true line (3-13 meters of a 13-35-meter line) or
  a true line with extra meters (F83_0 root: 47 meters holding the true 35; F397_0 root: 64 holding the true 53).
  Added to the start, 43 of the 53 false ones lower or keep its MAST. They are wrong in shape for the reason the
  passive trees are: the best union at a node by H is not the true line (bus groups at about 1 milliohm).
- The day's evidence is right about them. The false candidates' gaps grow (F83_1 new at L0, 6 of an 18-meter line:
  -4.52 -> +3.26; F101_0 new at L2, 6 of 21: -2.46 -> +2.95), and the two true ones move toward acceptance but not past
  m (F100_0 new at L3: 2.76 -> 1.29; F101_1 new at root: 2.03 -> 0.16; added, they would take the starts from 39 to 40
  and from 18 to 33 of 50).
- The hour's order is never solved: the order MIQP stops at its 122 s limit in 330 of 336 hours (bound not proven),
  with these question counts.
So on the real feeders one probing day cannot add what the start misses: its questions are the start's own small
edits and the node MIQP's best lines, and the evidence (correctly) rejects them; the true lines that are missing are
not among them. What probing would need is a true line among its rivals; the score H's misfit at the bus cables (the
truth 4-23 behind the found trees on 8 of 11 cases) keeps it out. The rebuilt "new at" names do not always match the
logged ones (F34_0 logs L1-L3 and root, the rebuild L0-L4 and root): the logged day starts from its first hour's
lead and node MIQPs are time-limited, so read the rebuild as the start's candidates, not the day's exact questions.

Load variants (the user: "Maybe use the load data in our main A/M cases"; commit 35a4691): `<layout>A`, the same
network, start day and three-phase physics with every meter's profile drawn from the dev pool as make_main draws an A
case's, and `<layout>M`, its twin with the microgrid PCC nodes (mg_balanced). The same rung, 5 + 1 against 6 + 0
with SB and the builders, seed 81, 2 per layout; rows `e15_d6_{A,M}.jsonl`, `e15_x5_{A,M}.jsonl`.
Results (2026-12-10, all 14 per set; MAST kept meters pooled over 844; "own" = the EDP feeders' own loads, the logged
rows):

| loads | best builder 6 | SB 6 | 5 + 0 start | 5 + 1 | 6 + 0 | 5 + 1 against 6 + 0, case by case |
|---|---:|---:|---:|---:|---:|---|
| own | 13.7% | 46.1% | 61.4% | 63.3% | 62.3% | 4 better, 2 equal, 8 worse |
| A | 14.6% | 41.9% | 59.4% | **68.8%** | 58.9% | 7 better, 5 equal, 2 worse |
| M | 15.4% | 43.6% | 57.0% | **65.0%** | 56.5% | 11 better, 2 equal, 1 worse |

Per case (best builder 6 / SB 6 / 5 + 0 / 5 + 1 / 6 + 0), A: F397_0 9/38/62/62/45, F397_1 7/38/62/62/46, F34_0
9/20/43/60/53, F34_1 11/20/29/43/43, F95_0 10/21/34/34/36, F95_1 11/21/24/24/24, F83_0 8/34/51/51/51, F83_1
8/34/49/49/50, F36_0 8/28/29/29/29, F36_1 7/29/28/29/28, F100_0 8/18/18/32/19, F100_1 8/9/30/41/30, F101_0
9/22/20/20/20, F101_1 10/22/22/45/23. M: F397_0 8/38/60/64/44, F397_1 8/38/63/55/40, F34_0 14/20/44/47/46, F34_1
12/20/32/42/32, F95_0 10/23/24/40/35, F95_1 11/24/24/24/24, F83_0 8/34/48/51/51, F83_1 9/34/47/44/49, F36_0
7/28/27/33/30, F36_1 8/29/25/28/26, F100_0 8/18/19/37/29, F100_1 9/30/30/40/31, F101_0 8/16/18/21/19, F101_1
10/16/20/23/21. On the same networks, with the main cases' loads the probing day gains 8.5-9.9 points over 6 + 0;
with the feeders' own loads 1.0. The days' orders are alike (median 218 / 221 / 243 kWh a day, peak hour 10.2 / 10.7
/ 10.1 kW, orders in all 24 hours), so the order power does not explain it: the own loads make the same orders less
informative. Not yet explained (open: the own profiles' hour-to-hour variation and the participants' offers).

Why the own loads' day gained so little (2026-12-11; the user: "Yes, look into why"; offline, on the rows above and
the 8-day ladders; `diagnostics/e15_day_gain.py`, the A/M candidate check `e15_new_lines_{A,M}.log`). Findings, in
the order they were tested:
- The loads are alike. Over each start's 5 passive days the meters' P profiles have median pairwise correlation 0.00-0.10
  (own), 0.05-0.10 (A), 0.03-0.11 (M); the first component holds 13-18% / 11-17% / 10-25% of the variance; 90% needs
  28-38 / 29-40 / 23-37 components; no pair above 0.99; the hour-to-hour change is 0.50-0.61 / 0.58-0.67 / 0.60-0.86 of
  the level. So "less varied own profiles" is ruled out.
- The days ask the same things. Hour-0 question weight: "add" 74 / 75 / 72%, "L c meter j" 21 / 19 / 24%, "new at" 5 /
  5 / 4%. The "new at" candidates rebuilt on the A and M starts are true lines 2 of 54 and 1 of 55, as own's 2 of 55.
  The predicted evidence with the order over the passive (median per open question-hour) is 1.48 / 1.25 / 2.10, so the
  own days' orders are not predicted weaker.
- Where the gain is made (start -> the day's T at hour 23 -> the end tree after the day-end Algorithm 1): own 61.4 ->
  62.4 -> 63.3%, A 59.4 -> 67.1 -> 68.8%, M 57.0 -> 60.7 -> 65.0%. Lines added by the day, true / false: own 1 / 10, A
  6 / 7, M 2 / 21 (M gains MAST mostly by fragments of true lines).
- The day's gain comes from a few rebuilds: own 3, A 9, M 9 in 14 days. A whole-line question ("new at") moves 0.02-0.04
  per hour (median), under 1 unit a day against m = 4.6, so it crosses only when the passive data already put it near
  -m (A F101_1 new at L2 -4.20 at hour 0: 22 -> 45 kept; A F95_0 -3.34 and -4.11). A single-meter question can move 4-5
  units in a day, because an order at that meter tests it directly (A F100_0 "L1 meter 15" +0.10 -> -4.37, A F101_0
  "L0 meter 29" +1.49 -> -4.53; M five such). The A gain of 9.4 points rests on about four cases.
- The "1 point" was a low draw, not a property of the own loads. The probing days of the 8-day ladders, by the days of
  data before them (MAST before -> after, pooled): seed 81 after 3 days +5.7, 4 days +4.5 / +5.7, 5 days +2.4 / +2.9 /
  +5.4, 6 days +3.6 / +5.5 / +1.5 / +2.8, 7 days +5.8 / +5.5 / +4.6 / +4.7 / +0.6; seeds 82-83 after 5 days +4.2, 6
  days +4.5 / +2.4, 7 days +3.6 / +2.5 / +2.6. The 5 + 1 run's +1.9 (and the ladder's same cell, +2.4) is the low end;
  seeds 82-83 give +4.2 in that cell. A (+9.5) and M (+8.1) are about twice a typical own day, on one draw of 14 cases,
  by a handful of rebuilds.
So the own loads do not make the orders less informative. Every variant meets the same limit: a day's orders move a
whole-line question well under m, so a day mostly tips over candidates the passive data already favour by nearly m,
plus single-meter moves. How many such candidates a start holds varies from draw to draw; A/M's lower starts (59.4,
57.0% against 61.4%) left more of them. The lever left is the whole-line evidence per day, which the oracle test (one
day told the true lines: +2.2 points) and the ladder's levelling off at 2-3 probing days both bound.

The structural prior on the EDP feeders (the user: "it is probably the line cost do not fit these real cases ... there
is a lambda with 1.96; We can add some similar prior knowledge here"; `diagnostics/feeder_prior.py`). lambda = ln(1/a),
a = nodes with 3 or more children over two-child nodes, from 84 reference feeders (a = 0.141). On the 43 EDP feeders
that are neither Stage M nor E15's (2126 meters, 135 lines at the 1 milliohm drop):
- buses as leaves (the reference's count of junctions): 91 two-child nodes, 9 with more, a = 0.10, lambda = 2.31. The
  prior fits these feeders (1.96 registered); fitted to them, a line would cost 0.35 less.
- meters as leaves (the trees Algorithm 1 searches): 56 two-child nodes, 122 with more, a = 2.18, lambda = -0.78: at
  meter level real trees are mostly wide nodes, and this prior would make each line cost 2.74 more, not less.
- line sizes: median 23 meters; 83% hold 10 or more meters, 5% 5-9, 12% 2-4. Children per node: median 13, 58% of the
  nodes wide (more than K = 9). E15's seven: 34 lines, every one of 10 or more meters, 63% of nodes wide.
So a prior fitted to these feeders does not lower the line cost: the missed lines of the traces have evidence at or
below 0 (bus groups at about 1 milliohm) or below m, not a price misfit. The one price these feeders speak against is
the wide-node price (node_gamma ln(2^c - c - 2), F397_1's 9.70), which counts every union of a node's children as
equally likely a priori, while real lines are few and large and real nodes mostly wide. A prior on unions by size,
fitted on these 43 feeders, would be the "similar prior knowledge" for it; it changes the frozen method, so only as
a labelled sensitivity (seed 81: E15's 14 cases and the 16 main development cases), on the user's word.

More passive data (the user: "So the main problem may be lack of data? Use more data to test, like 12 days or
longer"). The EDP profiles hold 20 days and each case keeps its start day, so 12 days fit 9 of the 14 seed-81 cases
(F397_0, F397_1, F34_1, F95_0, F83_0, F83_1, F36_1, F100_0, F101_0) and 16 days 5 (F34_1, F95_0, F83_0, F83_1,
F101_0); `main_cases.py run --days 12 (16) --skip-short` (new flag: skip the cases that do not fit instead of
stopping), SB and X240 with the builders, rows `e15_days12_81.jsonl`, `e15_days16_81.jsonl`, each read case by case
against the same case's 8 days (later days come from their own streams, so the first 8 days are the 8-day case's).
Replaced the same day, before any row (the user: "May use the similar way of data generation we used in main study";
commit 4a1038f): as in the main study, one start per case and the shorter lengths nested in the longer. Each start is
drawn so that 16 days and a spare day fit (`--span 16`, feeder_case.SPAN_DAYS; the default 8 keeps every earlier
row's start), which puts all 14 seed-81 cases at start day 0-3 (F397 2, 1; F34 3, 0; F95 0, 3; F83 0, 0; F36 2, 2;
F100 2, 2; F101 0, 2). These are new starts, so 8 days is run again from them: `main_cases.py run --span 16 --days 8
(12, 16)`, SB and X240 with the builders, 2 workers on this PC beside the probing runs; rows
`e15_span16_d{8,12,16}_81.jsonl`, read case by case 8 -> 12 -> 16 days (MAST accuracy first, with each layout's best
builder).

Result (2026-12-08, all 42 rows, no failures; logs `e15_span16_d{8,12,16}_81.log`). MAST accuracy (meters kept) at
8 / 12 / 16 days. The best builder here is the best of the nine on each case and length (more generous than one
builder per layout):

| case | start day | meters | best builder | SB | X240 | X240 extra lines |
| --- | ---: | ---: | --- | --- | --- | --- |
| F397_0 | 2 | 68 | rg 10 / rg 10 / rg 9 | 38 / 38 / 38 | 46 / 60 / 60 | 1 / 2 / 2 |
| F397_1 | 1 | 68 | rg 10 / rg 12 / rg 9 | 29 / 31 / 46 | 41 / 56 / 65 | 2 / 3 / 2 |
| F34_0 | 3 | 78 | rg 13 / rnj 9 / rg 10 | 32 / 32 / 32 | 42 / 65 / 69 | 1 / 3 / 3 |
| F34_1 | 0 | 78 | rg 12 / rg 12 / rnj 9 | 20 / 37 / 32 | 44 / 53 / 58 | 1 / 2 / 1 |
| F95_0 | 0 | 74 | rg 10 / rg 11 / rg 12 | 21 / 23 / 23 | 24 / 28 / 40 | 0 / 1 / 2 |
| F95_1 | 3 | 74 | rg 10 / rg 11 / rg 12 | 21 / 23 / 23 | 24 / 33 / 46 | 0 / 1 / 2 |
| F83_0 | 0 | 51 | rg 5 / rg 9 / rg 9 | 34 / 34 / 34 | 51 / 51 / 51 | 0 / 0 / 0 |
| F83_1 | 0 | 51 | rg 8 / rg 6 / rg 10 | 34 / 34 / 34 | 51 / 51 / 51 | 0 / 0 / 0 |
| F36_0 | 2 | 52 | rg 9 / rg 9 / rnj 7 | 35 / 37 / 40 | 29 / 29 / 30 | 1 / 1 / 0 |
| F36_1 | 2 | 52 | rg 9 / rg 8 / rg 8 | 34 / 25 / 29 | 28 / 29 / 29 | 2 / 1 / 1 |
| F100_0 | 2 | 49 | rg 9 / rg 7 / nj 7 | 18 / 19 / 19 | 46 / 47 / 46 | 1 / 1 / 2 |
| F100_1 | 2 | 49 | volt_m 7 / rg 9 / nj 7 | 18 / 18 / 19 | 45 / 47 / 46 | 1 / 1 / 2 |
| F101_0 | 0 | 50 | rg 10 / rg 9 / rnj 7 | 22 / 22 / 22 | 50 / 50 / 50 | 0 / 0 / 0 |
| F101_1 | 2 | 50 | rg 8 / rg 10 / rnj 7 | 20 / 16 / 21 | 47 / 50 / 50 | 2 / 0 / 0 |

Pooled (14 cases, 844 meters), 8 / 12 / 16 days: best builder 15.4 / 15.6 / 14.6%, SB 44.5 / 46.1 / 48.8%, X240
67.3 / 76.9 / 81.9%. Case by case, X240 from 8 to 16 days: better on 10, equal on 4 (F83_0, F83_1, F101_0 complete
from 8 days; F100_0 46), worse on none; from 12 to 16 days F100_0 and F100_1 lose one meter each. The long feeders
gain most (F34_0 42 -> 69, F397_1 41 -> 65, F95_1 24 -> 46): more days do resolve them, so the 8-day shortfall there is
data, not a limit of the method. F36 does not move (28-30 of 52, below SB's 29-40 at every length): the bus cables of
about 1 milliohm (above) stay unresolved at 16 days. The probing comparison above uses the old 8-day-span starts, so
its 6 + 0 rows are not these.

The real feeders' shapes (the user: "Check the structure of F95"; `feeder_check.py plot_structure LAYOUT`, figures
`e15_<layout>_tree.png`). Every one is a chain of junction lines in series; none is side by side. The screen's shape
column counts only lines of 1-5 milliohm, so it called F95 and F100 "side by side" (A2p): F95 is 56 at 7.56 -> 33 at
8.01 -> 32 at 3.26 milliohm, with bus cables 18 and 23 at 1.04, 13 at 1.13, 19 at 5.89 and one single meter (1.33)
at the 33-line's foot, so the 33- and 32-meter lines differ by that one meter; F100 is 34 at 6.93 holding 33 at 1.48.
F34 is a chain of three (61 at 4.26 -> 44 at 4.17 -> 31 at 16.37). F95's seed-81 losses are those bus cables: X240
finds all three junction lines on draw 0 but none of the 18, 23 and 13 groups (about 1 milliohm each, just above the
1 milliohm drop), and a missed group costs MAST all but one of its meters (24 of 74).

Missed lines against the score (the user: "Have we raised the line as a question?" and: first group {1-3}, {4-8},
{9, 10}, then add {1-10}, then drop the pieces; why can the method not do it?). On F95's and F397's seed-81 cases no
missed line was among X240's undecided lines (all four lists empty), so none was raised as a question at 8 + 0; a
probing day asks the leader's one-edit rivals (a line one child bigger, the node MIQP's best new line at a node of 5 or
more children, ...), not lines Algorithm 1 never had. H(X240's tree) - H(truth): F95_0 -8.73, F95_1 -19.40, F397_0
-10.00 (the data prefer X240's tree: no search can reach the truth there), but F397_1 +4.87: the truth scores better,
so that case is a search miss. Its path is the user's kind: X240 reports 28 meters (15 of bus 1033's 22 and bus
1030's 13); adding the true 13-meter line (bus 1030) inside it lowers H by 7.20, yet Algorithm 1 did not add it; on
that tree, the true 35 replacing the 28 completes the truth. Each move alone on X240's tree: the 35 added +1.86, the
28 replaced by the 35 +12.20 (worse), so a search that takes only improving one-line moves stops at the 28 unless
the 13-line comes first.

Traced (the user: "Yes, trace it"): the 13-line is blocked by the wide-node price, not by the search. X240's passes
added the 53- and a 29-meter line (16 of bus 1033 and the 13), then a pass left the tree unchanged; the end steps' polish
moved one meter (29 -> 28). The 13-line can only come from the node MIQP at the 28/29-line's node, which has 28-29
single-meter children, so it is a wide node (more than K = 9) and a line found there pays X240's extended-BIC price on
top of the line's own: node_gamma ln(2^c - c - 2) = 0.5 ln(2^28 - 30) = 9.70 (10.05 at 29 children; Settings.node_gamma
= 0.5, frozen). Its gain is 7.20, so it does not pay (search.best_addition: improves only when the gain exceeds that
price), while H, the score of the tables and of the decided step, has no such price. The price exists because the
node MIQP picks the best of 2^c - c - 2 unions, so the best union's chance gain grows like ln(2^c) (about 0.69 c); a
13-meter line of 6.78 milliohm with 15 other single meters beside it costs more than its own evidence there. A probing
day scores its rivals by H (`new_lines` at nodes of 5 or more children asks the node MIQP's best new line, kept when
within m), so the day can raise the 13-line as a question; F397 is in the probing run.

The builders' R-hat QP ended NUMERIC (Gurobi status 12) on F34_1 with single-phase loads (`e15_real_81.jsonl.failed.jsonl`;
the F34, F95, F83 single-phase run was stopped at the change). `builders.r_hat` now solves the same QP again with
NumericFocus 3 when the first solve ends NUMERIC; nowhere else does anything change. Tested on F34_1's single-phase
data: solved, 4836 s in all for the two solves (on a loaded PC), against 559 s for the failed first solve alone.

### E4b: each part's aim

The user (2026-12-03): with E4b we mainly check whether each part of probing does what it is meant to do, not only
the accuracy of the tree. For each part: what it is meant to do, the check in the replayed days' hourly logs
(`hourly`: gaps, needs, kappa_R, weights, p_R, pi_R, delta_R, phi_R, order rates, each order's expected evidence, cost;
`targets`: rebuilds, the leader and its tree, the climb), and what the proposed day must show against the arm with
that part off. Terms used: an order's added evidence on R is its expected evidence on R above the passive evidence,
each counted up to R's shortfall delta_R; R is decided when its gap reaches m (or the leader moves to R); R is toward
the truth when R's MAST distance to the truth is smaller than that of the tree its question was built from; R is useless when it
stays open to the end with phi_R - pi_R below 0.1 (orders cannot decide it in the day).

| arm | part off | what the part is meant to do | the check | the aim holds if (proposed against the arm) |
| --- | --- | --- | --- | --- |
| A2-W | question weights w_R (`STAKES=0`: all equal) | put the orders on questions where the leader may be wrong and probing can decide them, so the day corrects meters, not only gathers evidence | share of the orders' added evidence on questions toward the truth and on questions decided by the end; CNY per decided question | a higher share toward the truth; more of those decided (the leader moves to the truer tree) per CNY |
| A2-K | feedback kappa_R (`KAPPA_MIN=1`: kappa_R = 1) | when the predicted evidence for a question does not arrive, trust the prediction less: the stop rule waits and the orders move to other questions | per question and hour, the realised gap change against the predicted (kappa_R times e_h); Brier score of pi_R against "decided at the end" (phi_R assumes an order on R every hour, so it is no forecast of the day); CNY spent on a question after its realised share fell below half | realised against predicted closer to 1, a lower Brier score, less CNY on questions whose evidence does not arrive; no question called answered that ends below m |
| A2-PHI | phi_R (`PHI=0`: phi_R = 1) | take the weight off questions that probing cannot decide within the day and give it to those it can; a question where the leader is wrong keeps its weight until the leader changes | share of the weight and of the orders' added evidence on useless questions; the hour the leader moves on questions toward the truth; decided questions per CNY | less on useless questions; the leader moves no later; more decided per CNY |
| A2-N | new-line questions (`NEW_LINES=0`) | let the day find a cabinet line the start tree misses (a union of many children, which one-edit moves cannot reach) | on cases whose start tree misses a cabinet line: does a new-line question lead, and is its line true; elsewhere: the share of the orders on new-line questions | missed cabinet lines found (true) only with new lines; little attention where nothing is missing |
| A2-A | "add a lateral" questions (`ADDITIONS=0`) | find laterals of 2-4 homes that the start tree misses | true and false laterals added by the end; the share of open questions and of the orders on "add" questions (81-95% of the open questions on seed 81), and the cabinet questions' share beside them | true laterals added only with additions, no false ones; the cabinet questions not starved |
| A2-S | steady working tree (`STEADY=0`) | change the working tree only on decided evidence, so near-ties do not re-place meters hour after hour | rebuilds and leader changes per day; meters moved and moved back; end trees across a cabinet at a gap below m | fewer rebuilds and back-and-forth moves; no end tree across a cabinet on a near-tie |
| A2-E | end climb (`END_CLIMB=0`) | after the orders refute the leader but no question held the fix, reach the better tree at the end of the day | days where the climb changed the tree (`climbed`): right paths before and after; whether that tree survived Algorithm 1's rerun | when the climb acts, it moves toward the truth, never away |

Each part's verdict is one of four: the aim holds and the accuracy follows; the aim holds but the accuracy does not
change (the part works, these cases do not need it); the aim does not hold (the part does not do what it is meant to:
revisit it, whatever the accuracy); the part never acted (no hour differs: no evidence either way). The accuracy table
(`ladder_accuracy.py`) is reported too, but alone it is not the verdict: on 16 cases a part can raise the accuracy by
chance, or work as meant on cases that do not need it. It shows every arm's 7 + 1 beside 8 + 0 (E4's X240 tree on the
8 passive days, carried in the replayed rows) and the 7-day start, with the cases better / worse / equal against 8 + 0.

Logged for these checks since 2026-12-03 (log only; the day never reads them): each build's questions against the
truth (`toward`: MAST distance and right paths against the tree the build began from, `probe_cert.truth_direction`) and
every hour the answered questions' gaps (`closed`). The truth direction agrees with `diagnostics/question_census.py`
on every question of two cases (A2p_0 seed 83: 78 of 78; M2p_1 seed 81: 18 of 18). The stage-0 tests (PHI on/off, KAPPA_HALF) ran before, so they are
read with the checks that need neither (weights, gaps, kappa_R, pi_R, phi_R, costs, the end tree); the rest waits for
E4b. The table: `python -B experiments/node_miqp/diagnostics/attention_check.py proposed=ROWS A2-W=ROWS ...` (the
attention table per file, then one table of these checks with the files side by side).

### Procedure check (2026-12-04)

The user: "set 7 + 1, PHI on + KAPPA_HALF as default; check all the procedure". `diagnostics/procedure_check.py`
runs the study's 7 + 1 rung as main_cases runs it (Algorithm 1 X240 on the passive days, the default day, Algorithm 1
at its end), or reads logged rows, and checks every rule on the logs: the recorded switches; laminar start, leader,
climbed and end trees; each hour's order (at most 12 homes, the hour's and the day's CNY caps, each home's room, the
power cap, the cost at the offer prices); each open question (gap below its need, need at least m, kappa_R in
[0.25, 1]); the weights recomputed from their logged terms (2 p_R max(0, phi_R - pi_R) / n * m / delta_R); kappa_R
direction-free at p0 = 1/2. Every rule holds on the 12-meter check feeder (the default day: 23 order hours, 188 CNY)
and on 31 logged seed-81 days (E4's 7 + 1 and stage 0's KAPPA_HALF days; M2p_0 abandoned), except that E4's rows
record p0 = p_R, as they ran. The standalone gives the study's results (`check_equivalence.py`, all seven checks).
Found and fixed: `day_replay.py` rows kept the start's switches, not the replay's (now `switches` is the replay's and
`start_switches` the start's); `CORRESPONDENCE.md` was stale since the laminar guard (rebuilt; its line 8 now points at
p0 = 1/2); `algorithms.tex`, `alg2.py` and the standalone README state p0 = 1/2. Noted, no change in behaviour:
phi_R falls below pi_R on 312 question-hours (weight 0 by max(0, phi_R - pi_R)): on 308 the gap is m or more, where
more evidence also spreads the end gap; on 4 it is below m, as the order rate is found when a question first opens
under the leader and the passive rate when the leader starts (`probe_cert.PHI`).

### Standalone check (2026-12-04)

The user: "check the standalone code, is there any bug and is it aligned with the experiments?". Found and fixed:
- `alg1.py` gave the end's root swap (its node MIQP) the pass solve's 60 s; the study's Algorithm 1
  (`main_cases.one`, X240) gives it the node MIQP's 240 s. Check 6 missed it: it rebuilt the study's path with 60 s
  too, and on its small feeders every solve proves well within 60 s. Now both use `st.node_seconds`. Nothing the
  study reports came from `alg1.py` (the study's rows run `main_cases`; E5's probing day ran `--only-ladder`, which
  does not call it), so no result changes.
- The standalone's measures had no MAST accuracy. `cases.accuracy` now reports it first (`main_cases.mast_metrics`,
  as `arm_compare.py` counts it; `topo/` keeps `method/mast.py` for it). `run_case.py` and `run_all.py` lead with it
  and compare 7 + 1 with 8 + 0 case by case. On E4's rows they give the study's numbers (A 99.8% at 7 passive days and
  at 7 + 1; M 97.4% to 100%).
- `run_case.py --probe` dropped the start's certified lines, its wrong lines and the load's place at the start. E5's
  probing day needs that place: is the load's path right before the day, and after it?
- E5 was to run `--only-ladder`, so there was no 8 + 0 to compare with. It now runs without it (8 + 0 with X240,
  then 7 + 1). The seed-82 command named arm XC; it is X240, the proposed version.
- Docs: `algorithms.tex` said rho^o_R is at least rho_R, which is not so (phi_R < pi_R above); the README's weight
  formula now has max(0, .) and max(delta_R, 0.1); `results_check.log` and the module counts were stale.
In the study's E4 rows the 8 + 0 tree is `proposed_finished`: Algorithm 1's tree, given the root swap and polish once
more (`probe_cert.head`). In `e1_x240_81.jsonl` it is Algorithm 1's own tree. On M2p_1 s81 they keep 68 and 70 of 74
meters. `ladder_accuracy.py` uses the first and `run_case.py` the second, so their 8 + 0 numbers can differ by such a case
(M at 8 + 0: 97.8% against 98.2%). The comparison of 7 + 1 with 8 + 0 holds either way (M: 4 better, 0 worse).
Fixed 2026-12-04 (F2, section 6): every script now reads Algorithm 1's own tree (M at 8 + 0: 98.2%).

### E2 results, seed 81 (2026-12-03)

Rows `e2_81_<arm>.jsonl` (this PC, 6 workers, 08:52-15:44 PST) against `x240_81.jsonl`; tables in `e2_81_tables.txt`
(`diagnostics/arm_compare.py`). All 16 cases per arm (A and M sets pooled; per set in the file):

| arm | part off | MAST accuracy | right path | behind cabinets | cabinet lines found / certified (of 20) | mean F1 | extra lines | minutes a case |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| X240 | none (proposed) | 99.0% | 98.1% | 96.6% | 20 / 6 | 0.990 | 1 | 15 |
| XD | the decided step | 95.3% | 87.3% | 83.3% | 19 / 6 | 0.968 | 18 | 15 |
| XN | selection | 98.8% | 93.1% | 87.5% | 18 / 6 | 0.988 | 2 | 16 |
| XG | the node MIQP (a greedy union search at wide nodes) | 98.7% | 93.5% | 88.2% | 18 / 6 | 0.988 | 2 | 8 |
| X1 | the vote pool (1 vote instead of 3) | 98.8% | 95.7% | 92.2% | 19 / 6 | 0.988 | 2 | 30 |
| XE | the end steps (root swap, polish, prune) | 98.8% | 95.7% | 92.2% | 19 / 6 | 0.988 | 2 | 14 |
| XW | swaps | 98.8% | 96.2% | 93.1% | 19 / 6 | 0.991 | 1 | 9 |
| X0 | the wide-node price | 99.0% | 98.1% | 96.6% | 20 / 6 | 0.990 | 1 | 14 |

Where the trees differ from X240's (equal on every other case; meters kept in the MAST, then right paths): XD on 11 of
16 (every A, N0 and M2s case, M2p_1; lower MAST accuracy on 10: 10 wins for X240, 1 loss, 5 ties, p = 0.006); XG, X1
and XE on M2p_1 only (67, 68 and 68 of 74 kept against 70; 21, 43 and 43 right paths against 67); XN and XW on M2p_0
(71 of 74 kept against 74; 21 and 52 right paths) and M2p_1 (71 kept against 70; 70 right paths against 67); X0 on
none. Every tree is laminar (none abandoned). No wrong certificate in any arm.

Each part's aim, from the rows (the steps table of `arm_compare.py`: lines the passes added and lines the decided step
dropped, true or false against the truth):

| part | what it is meant to do | what the rows show | verdict |
| --- | --- | --- | --- |
| decided step | keep only lines every rival of which is worse by m | it drops 16 false lines and 1 true one; without it 18 extra lines stay (1 with it) | the aim holds and the accuracy follows: needed |
| wide-node price | make a line found among the 2^c unions at a wide node pay for the search, so the passes add fewer false lines | without it the passes add 25 false lines against 16 (28 true either way) and take other steps on 9 cases, but selection, the end steps and the decided step remove them: the same tree on all 16 | the aim holds; the accuracy does not change (the decided step covers it on seed 81) |
| vote pool of 3 | a small pool, so the first tree MIQP is quick | with 1 vote the first tree takes 20 min against 2.8, the case 30 against 15; the same tree on 15 cases | the aim holds; accuracy differs only on M2p_1 |
| node MIQP, selection, swaps, end steps | reach and keep the cabinet lines at wide nodes | differ only on the two M2p cases (two cabinets side by side). XG keeps S's compromise on M2p_1 (21 of 74, both cabinet lines missed); XN and XW lose M2p_0. XG and XW take about half the time (8.5 and 8.9 min against 14.6) | unclear: M2p_1 varies between runs of X240 itself (43 and 67 of 74), so one case decides nothing |

Seeds 82-83 (stage 2, section 6): XG, X1, XN, XW, XE and X0 (the six unclear arms; XD is clear).

The margin offline (`diagnostics/margin_check.py X240 6 x240_81.jsonl`: the decided step and the certificate redone at
each m on X240's rows, no new search):

| m | right paths | cabinet lines found | certified | extra lines |
| ---: | ---: | ---: | ---: | ---: |
| 2.3 | 98.1% | 20 of 20 | 13 | 1 |
| 4.6 | 98.1% | 20 of 20 | 6 | 1 |
| 6.9 | 97.7% | 20 of 20 | 3 | 0 |

A lower m certifies twice as many of the found cabinet lines with the same tree, but this check only measures the gaps
of cabinet lines that are true, so it cannot show wrong certificates at 2.3. A higher m drops the one extra line and
costs about 4 meters' paths and half the certificates. m stays 4.6, as registered.

### E9 results, seed 81 (2026-12-04)

Rows `e9_rb.jsonl`, `e9_ps2.jsonl` and `e9_ps2_base.jsonl` (server, `~/Topo2` at ac97bb7, 15:37-17:50 UTC; the root
swap inside probing at 60 s, as `e4_x7P`, so only the arm differs). Tables: `ladder_accuracy.py`, `arm_compare.py
e1_x240_81.jsonl e9_ps2_base.jsonl:_PS2` and `attention_check.py proposed=e4_x7P.jsonl A2-RB=e9_rb.jsonl
PS2=e9_ps2.jsonl` (its "leader" rows added for E9). Every tree is laminar (none abandoned); no wrong certificate in
any arm.

MAST accuracy, x + 1 against (x + 1) + 0 within each arm (meters kept in the MAST):

| arm | set | 8 + 0 | 7 days | 7 + 1 | better / worse / equal (p) | the cases that change |
| --- | --- | ---: | ---: | ---: | --- | --- |
| proposed (`e4_x7P`) | M | 98.2% | 97.4% | 100% | 4 / 0 / 4 (0.0625) | M1_0 51 -> 52, M2s_0 and M2s_1 66 -> 68, M2p_1 70 -> 74 |
| | A | 99.8% | 99.8% | 99.8% | 0 / 0 / 8 | |
| A2-RB | M | 98.2% | 97.4% | 99.8% | 3 / 0 / 5 (0.125) | as proposed, but M1_0 stays at 51 (the added lateral 37-39 is not found) |
| | A | 99.8% | 99.8% | 98.8% | 1 / 1 / 6 (0.75) | A1_0 51 -> 52; N0_1 55 -> 49 (a false 11-meter line in a control, not certified) |
| PS2 | M | 97.8% | 97.4% | 100% | 4 / 0 / 4 (0.0625) | M1_0 51 -> 52, M2s_0 and M2s_1 66 -> 68, M2p_1 68 -> 74 |
| | A | 99.8% | 99.8% | 99.8% | 0 / 0 / 8 | |

Against the proposed day at 7 + 1, case by case: A2-RB 1 better (A1_0), 2 worse (M1_0, N0_1), 13 equal; PS2 equal on
all 16.

Algorithm 1 at 8 days with p_s = 2 (`e9_ps2_base` against `e1_x240_81`): the same tree on 15 of 16 cases. On M2p_1,
68 of 74 meters kept against 70 (43 right paths against 67; 1 of 2 cabinet lines). M2p_1's measured p_s is already 2,
so PS2 does not change its score: this is the spread of its time-limited solves seen before (43 and 67 right paths in
two X240 runs). On the 9 feeders where p_s changes (the A set and M2s_0) every tree is the same. The passes add 13
false lines against 16 (26 and 28 true), and the decided step drops 1 false line and no true one, against 16 false
and 1 true: the price does the decided step's work. 11 min a case against 15.

The aims (16 days each; `attention_check.py`):

| measure | proposed | A2-RB | PS2 |
| --- | ---: | ---: | ---: |
| CNY a day; order hours a day | 180; 12.7 | 169; 10.3 | 53; 5.3 |
| hours with a false leader (a rival further from the truth leads); CNY spent under one | 167; 75% | 136; 75% | 8; 3% |
| false added lines (add / new questions): answered "no" / led / left open | 728: 71 / 23 / 634 | 730: 144 / 23 / 563 | 63: 32 / 1 / 30 |
| true lines lost by the day | 0 | 0 | 0 |
| CNY on questions left open | 79% | 79% | 64% |
| questions open at some hour; decided | 888; 18% | 842; 27% | 180; 52% |
| decided questions per 100 CNY | 5.4 | 8.4 | 11.1 |
| orders' expected evidence on cabinet lines; on lateral lines | 3%; 4% | 11%; 10% | 19%; 28% |
| realised / predicted gap change, as believed (kappa_R) | -0.07 | 0.10 | 0.61 |
| Brier score of pi_R | 0.045 | 0.033 | 0.200 |
| settled right; settled wrong | 113; 25 | 182; 28 | 71; 3 |

Reading:
- **PS2 does what it is meant to do.** False added lines no longer lead (8 hours against 167), so the questions are
  built and answered: half of the false added lines are answered "no", and only 63 are asked at all (728 with the
  measured rule). The day costs 70% less for the same end trees, and no true line is lost to the price: Algorithm
  1's decided step drops none, the day none. The one measure that gets worse: pi_R's Brier score (0.200 against 0.045, on far fewer
  questions). pi_R only shapes the weights; the trees do not move.
- **A2-RB aims better but keeps the cause.** Cabinet and lateral lines get 21% of the orders' expected evidence (7%
  with 0.025 pu), twice as many false additions are answered "no", and the predicted gap changes begin to arrive
  (0.10 against -0.07). But 136 hours still have a false leader, with 75% of the money spent under one, and against
  the proposed day it is worse on 2 cases and better on 1. N0_1 is a p_s = 1 feeder, where a line costs 2.7 < m: the
  day's orders left the false line 5.55 better than its removal, so the end's decided step kept it. With PS2's price
  (about 4.6 higher) the same evidence leaves about 1, below m, and the decided step drops it. RB_MAX = 0.1 with
  p_s = 2 is not tested.
- **D3's P1** answers the same cause as PS2 (section 6): with PS2 adopted, P1 is not needed.

### E9 second round, seed 81 (2026-12-04)

Rows `e9_ps2rb.jsonl`, `e9_ps2rb_z0.jsonl`, `e9_ps2rb_k1.jsonl` (server, `~/runs/stage1g.sh`, `~/Topo2` at ac97bb7,
18:14-20:03 UTC): PS2's 16 days replayed (`day_replay.py`) from the same 7-day start trees with p_s = 2 and RB_MAX =
0.1 pu (PS2-RB), with Z_DAY = 0 as well (PS2-RB-Z) and with kappa_R = 1 as well (PS2-RB-K). The main cases model no
unmetered load, so PS2-RB-Z is the day of the defaults applied on 2026-12-04 (the place margin does not act), at
7 + 1. Every tree is laminar (none abandoned); no wrong certificate in any arm. Tables: `ladder_accuracy.py` and
`attention_check.py proposed=e4_x7P.jsonl PS2=e9_ps2.jsonl PS2-RB=e9_ps2rb.jsonl PS2-RB-Z=e9_ps2rb_z0.jsonl
PS2-RB-K=e9_ps2rb_k1.jsonl`.

MAST accuracy, x + 1 against (x + 1) + 0 (PS2's Algorithm 1 at 8 days, the same in every arm):

| arm | set | 8 + 0 | 7 days | 7 + 1 | better / worse / equal (p) | the cases that change |
| --- | --- | ---: | ---: | ---: | --- | --- |
| PS2 (first round) | M | 97.8% | 97.4% | 100% | 4 / 0 / 4 (0.0625) | M1_0 51 -> 52, M2s_0 and M2s_1 66 -> 68, M2p_1 68 -> 74 |
| | A | 99.8% | 99.8% | 99.8% | 0 / 0 / 8 | |
| PS2-RB | M | 97.8% | 97.4% | 99.8% | 3 / 0 / 5 (0.125) | as PS2, but M1_0 stays at 51 |
| | A | 99.8% | 99.8% | 100% | 1 / 0 / 7 (0.5) | A1_0 51 -> 52 |
| PS2-RB-Z | M | 97.8% | 97.4% | 99.8% | 3 / 0 / 5 (0.125) | as PS2-RB; cabinet lines certified 4 of 10 (2 in PS2 and PS2-RB), meters behind cabinets verified 38.4% (17.4%) |
| | A | 99.8% | 99.8% | 100% | 1 / 0 / 7 (0.5) | A1_0 51 -> 52 |
| PS2-RB-K | M | 97.8% | 97.4% | 99.6% | 3 / 0 / 5 (0.125) | as PS2-RB, but M2p_1 68 -> 73 (right paths 93.2% against 99.4%, 9 of 10 cabinet lines found) |
| | A | 99.8% | 99.8% | 100% | 1 / 0 / 7 (0.5) | A1_0 51 -> 52 |

Against PS2 at 7 + 1, case by case: PS2-RB and PS2-RB-Z 1 better (A1_0), 1 worse (M1_0), 14 equal; PS2-RB-K also
M2p_1 worse (1 / 2 / 13). A1_0 and M1_0 are the same network and draw (A1 with homes, M1 with microgrids), and the
case is the same true lateral, 37-38-39: with RB_MAX = 0.1 the day ends with it on A1_0 and without it on M1_0, and
PS2 the other way round (on A1_0 PS2's day ended with the lateral leading by 3.73, below m, so the end's decided step
dropped it).

The aims (16 days each):

| measure | PS2 | PS2-RB | PS2-RB-Z | PS2-RB-K |
| --- | ---: | ---: | ---: | ---: |
| CNY a day; order hours a day | 53; 5.3 | 47; 4.4 | 44; 3.8 | 54; 5.3 |
| questions open at some hour; decided | 180; 52% | 140; 56% | 95; 49% | 140; 59% |
| settled right; settled wrong | 71; 3 | 64; 3 | 36; 2 | 65; 3 |
| decided questions per 100 CNY | 11.1 | 10.5 | 6.8 | 9.6 |
| hours with a false leader; CNY spent under one | 8; 3% | 9; 15% | 2; 7% | 13; 12% |
| false added lines: answered "no" / led / left open | 63: 32 / 1 / 30 | 58: 31 / 3 / 24 | 36: 16 / 2 / 18 | 58: 31 / 2 / 25 |
| orders' expected evidence on cabinet lines; on lateral lines | 19%; 28% | 35%; 25% | 42%; 26% | 36%; 25% |
| CNY on questions left open | 64% | 47% | 47% | 51% |
| added evidence on useless questions (phi_R - pi_R < 0.1, left open) | 5% | 4% | 1% | 6% |
| realised / predicted gap change: raw; as believed (kappa_R) | 0.55; 0.61 | 0.15; 0.19 | 0.16; 0.21 | 0.17; 0.17 |
| Brier score of pi_R | 0.200 | 0.178 | 0.156 | 0.169 |
| questions answered that end below m | 3 | 3 | 9 | 2 |
| missed cabinet lines found by the end; laterals added (true; false) | 2 of 2; 5; 0 | 2 of 2; 5; 0 | 2 of 2; 5; 0 | 2 of 2; 5; 0 |

Reading:
- **RB_MAX = 0.1 with PS2 (D2, adopted).** The orders aim at the cabinet lines (35% of their expected evidence,
  against 19%), the day costs a little less (47 against 53 CNY) and leaves less money on open questions (47% against
  64%). The predictions are larger, so less of each arrives (0.15 against 0.55), and kappa_R takes that up. The trees
  are PS2's on 14 of 16 cases; the other two are one lateral, gained on one network's homes and lost on its
  microgrids. Neither better nor worse in accuracy; better aimed.
- **Z_DAY = 0 (D3, adopted).** The same trees as PS2-RB, with fewer questions (95 against 140: the reach is m, not
  m + 1.34), less money (44 CNY) and more cabinet lines certified on M (4 against 2 of 10; why is not read here). Its
  cost is the one Z_DAY was there for: 9 questions answered during the day end it below m (3 with Z_DAY), and fewer
  questions are settled (36 against 64 settled right), so fewer are decided per CNY (6.8 against 10.5). No tree moves
  for it.
- **kappa_R off (PS2-RB-K; kappa_R kept, D3).** One meter worse (M2p_1 73 of 74; on M 31 more meters with a wrong
  path and one cabinet line not found), more on useless questions (6% against 4%), 54 CNY: kappa_R stays.

## 5. Open questions: the only reasons left to change the method before freezing

1. **Side-by-side cabinets** (E3). S is wrong on 4 of 12. When both cabinet lines are missing, the proved best single
   line at the root can be a compromise across both cabinets (M2p_1 s81, M2p_0 s83), so a one-line-at-a-time search
   adds it and is then blocked: line generation cannot add either cabinet line (both cross the compromise), and the
   one-line swap puts the compromise back. Under test (2026-12-03): XCP, whose pair swap takes the compromise out and
   puts up to two lines in with one node MIQP. Result on the 12 side-by-side cases: XCP equals XC on every case
   (745 of 888 right paths, 19 of 24 cabinet lines; S 669 and 16) and takes 18% longer, so the pair swap is dropped
   (the user, 2026-12-03: keep the original swap). The path out needs a step that raises H by 2.9 before it lowers it
   by 29 (`diagnostics/m2p1_escape_check.py`); one probing day is expected to give 16.9 against 2.1 from a passive
   day. Under test: the trap test, 8 + 1 against 9 + 0 on the 8 side-by-side cases of seeds 81 and 83, with S's
   single swap at 240 s per node MIQP inside the days (`trap_ladder9.jsonl`, server). Its rows used the data before
   the length fix (section 3), so they are not quoted; phase B's E4 (x + 1 against (x + 1) + 0 at three rungs, the
   side-by-side cases among them) answers the question.
2. **The load's place margin** (E5). With every place and every copy as a rival, a wrong path led the true place by m in
   1 of 144 noise draws, and by 8 in none. Proposal: m + ln(number of places) = 8.5, the same rule as for a line found
   among many. Adopted 2026-12-04 (D5, the user): `node_probe2.PLACE_MARGIN`.
3. **The probing day's passive terms** (E4; `diagnostics/passive_rate_check.py`, 2026-12-03). On the 8 side-by-side
   cases, 372 open questions at the start of a 9th day, then the 9th day with no order: (a) the predicted passive rate
   is low: the gaps grew 2.5 times the predicted evidence in all (median 4.2 times per question; 1.6-6.8 times on the
   M cases); per question, the last passive day's change does not predict the next (correlation -0.01); (b) a week is
   the wrong horizon for pi_R: one passive day decided 33 of the 62 open questions on the M cases (gap at least m), and
   the chance of being decided by the end of the probing time, P(g_R + N(E, 2E) >= m) with E the passive evidence of
   the hours left (the user's proposal), scores better than the week's pi_R (Brier 0.043 and 0.039 for the day, against
   0.058); (c) 133 open questions (all on the A cases, all "add a lateral" at a gap of exactly 2.82) can be answered
   neither by passive data (rate 0) nor by any one-home order (an added line fitted at r = 0): they stay open all day.
   Adopted (the user, 2026-12-03): pi_R over the probing time left with the bar m (`probe_cert.PI = "decided"`), and
   kappa_R measuring how much evidence arrives whichever way (`KAPPA = "usefulness"`; before, a gap moving the rival's
   way cut its predicted evidence to the floor), then phi_R in the weight (`PHI`, the user, 2026-12-03; see Terms): a
   question that orders cannot move beyond the passive evidence (as in (c)) gets weight 0, and one whose predicted
   evidence does not arrive loses its weight within the day. Adopted after stage 0 (the user, 2026-12-04: "set 7 + 1,
   PHI on + KAPPA_HALF as default"): kappa_R's starting rival chance p0 = 1/2 (`KAPPA_HALF`), so a gap moving the
   rival's way as predicted keeps kappa_R near 1 until the leader changes (gap 2 -> 0 at 0.4 an hour: 0.92 instead of
   0.73). Proposal, not adopted: the rate
   calibrated on the passive days, pooled over questions. Seed-81 7 + 1 paired replays (`diagnostics/day_replay.py`,
   from the 2026-12-01 start trees): PHI on and off, then KAPPA_HALF on with PHI.
   **Stage 0 results (2026-12-03, 16 days each; rows `phi_{a81,m81}_{on,off}.jsonl`, `p0half_{a81,m81}.jsonl`;
   `diagnostics/attention_check.py`, `ladder_accuracy.py`). M2p_0 is abandoned (below), so the M set has 7 days.**
   Aims first (A cases | M cases):

   | measure | PHI on (proposed) | PHI off | PHI on + KAPPA_HALF |
   | --- | --- | --- | --- |
   | CNY a day | 235 \| 109 | 351 \| 129 | 264 \| 110 |
   | questions decided (of those open at some hour) | 26% \| 23% | 22% \| 24% | 14% \| 25% |
   | decided questions per 100 CNY | 7.6 \| 7.6 | 4.3 \| 6.7 | 4.3 \| 8.1 |
   | Brier score of pi_R | 0.021 \| 0.184 | 0.068 \| 0.113 | 0.037 \| 0.112 |
   | questions answered that end below m | 0 \| 2 | 2 \| 2 | 2 \| 1 |
   | MAST accuracy at 7 + 1 (the same start in all three: 7 passive days 99.8% \| 96.9%; **8 + 0, one more passive day instead, 99.8% \| 97.4%**) | 99.8% \| 99.8% | 99.8% \| 99.8% | 99.8% \| 100% |
   | 7 + 1 against 8 + 0, cases better / worse / equal (MAST accuracy) | 0 / 0 / 8 \| 3 / 0 / 4 | 0 / 0 / 8 \| 4 / 0 / 3 | 0 / 0 / 8 \| 4 / 0 / 3 |
   | right path at 7 + 1 (7 passive days 99.4% \| 77.8%; 8 + 0 99.4% \| 90.6%) | 99.4% \| 99.3% | 99.4% \| 92.7% | 99.4% \| 100% |
   | behind cabinets at 7 + 1 (8 + 0: 98.9% \| 82.1%); cabinet lines found / certified (8 + 0: 10 / 3 of 10 \| 7 / 1 of 8) | 98.9%, 10 / 4 \| 98.7%, 8 / 3 | 98.9%, 10 / 5 \| 86.1%, 7 / 2 | 98.9%, 10 / 5 \| 100%, 8 / 2 |

   Against 8 + 0 (the user, 2026-12-04: a probing day is judged against the passive day it replaces, not only against
   the 7-day start; MAST accuracy is the accuracy). On M all three days end above 8 + 0 (99.8%, 99.8% and 100% against
   97.4%) and none is worse on any case: M2s_0 and M2s_1 66 -> 68 of 68 meters kept, M2p_1 68 -> 74 (73 with PHI off),
   and with PHI off and KAPPA_HALF also M1_0 51 -> 52 (sign test p = 0.125 for PHI on, 0.0625 for the others; 7 cases).
   By right paths PHI off ends lower (92.7% against 99.3%), with one cabinet line fewer found. On A, 7 + 1 equals 8 + 0
   (99.8%) and the day adds certificates (3 -> 4 with PHI on; 47% -> 61% of the meters behind cabinets verified by
   one).

   *M2p_0 s81 is abandoned* (the user, 2026-12-04: "abandon this wrong topo together with the questions and any
   proposal for the wrong topo"). Its 7-day start tree crossed: two lines shared meters without one holding the other,
   so it was no network. It came from the polish before 79ba0b8 (the old meter move), and the replays started from the
   start trees of 2026-12-01. Its day, its questions and everything read from them are left out of every table and
   verdict here. A crossing tree could be considered at all because no step checked that a tree is laminar: Algorithm
   1's MIQP cannot choose crossing lines, but the old move could make them, and the score H is defined on any set of
   lines, so the polish accepted the crossing tree when its H was lower and the day's end kept it. Since 2026-12-04 a
   crossing tree is never a start, a question, a leader or a kept tree (`ptid.method.sets.laminar`: `probe_day` and
   `finish` refuse one; `questions`, `ask` and `meter_options` drop one; `refit` never keeps one;
   `ptid/tests/test_no_crossing_trees.py`), and `day_replay.py`, `ladder_accuracy.py`, `attention_check.py` and
   `arm_compare.py` abandon any row that holds one. E4 builds its 7-day trees with today's code.

   Limits: these rows ran Algorithm 1 as arm D (the version of 2026-12-01) on both sides; with X240, 8 + 0 on M is
   98.2% by MAST accuracy (96.8% right paths; `x240_81.jsonl`, all 8 M cases), so E4 (X240 on both sides) is the real
   test.

   PHI: its aim holds; the accuracy is equal by MAST accuracy. With phi_R the day spends less (235 against 351 CNY on
   A, 109 against 129 on M) and decides more per CNY (7.6 against 4.3; 7.6 against 6.7); on M both end at 99.8% MAST
   accuracy, PHI on with more right paths (99.3% against 92.7%) and one cabinet line more found. pi_R forecasts better
   with it on A (Brier 0.021 against 0.068) and worse on M (0.184 against 0.113), where 23% of the questions are
   decided. PHI stays. KAPPA_HALF: adopted by the user (2026-12-04), PHI with it is the default day. On M it is a
   little better (8.1 against 7.6 decided per 100 CNY, Brier 0.112 against 0.184, one question fewer answered below m,
   100% against 99.8% MAST accuracy: one meter), with one cabinet line fewer certified; on A, with the same trees, it
   halves the decided share (26% to 14%) and the decided questions per CNY (7.6 to 4.3) and answers 2 questions that
   end below m (0 with p0 = p_R): E4b and E4 with the default day (`e4_x7P`) watch these two. Correction (2026-12-04): E4's 16 days (`e4_x7P` against `e4_x7`) are stage 0's days (the same start trees in 14 of 16 cases, identical logs in most), so they confirm nothing. Read per day (`diagnostics/kappa_half_comparison.md`), the A gap is not what it looks like. Decisions for a right end leader are equal (A 18 against 19, M 54 against 55). The rest are decisions for an end leader holding a false line, which the hourly leader is in 5 of 16 days under either p0 (Algorithm 1's decided step removes the line at the day's end). In A2s2_1, p0 = p_R decided 61 such questions, and p0 = 1/2 decided 4 while its orders moved the evidence against the false line and certified one cabinet line more. In N0_1, p0 = 1/2 took a second false line and spent 157 against 36 CNY. Trees equal in all 16 days, certified 7 against 7, 1/2 spends 5-12% more. The decision is open (the user, 2026-12-04). More paired days (seeds 82-83 replayed with both p0) and a settled-right/wrong measure would decide it. Not readable in these rows: the
   share on useless questions (phi_R - pi_R < 0.1) needs phi_R, which the PHI-off day does not compute (E4b's A2-PHI
   arm logs it), and the realised/predicted gap change, biased before the `closed` log (answered questions drop out).
   The end climb never acted in the 45 days (A2-E has nothing to show on seed 81).
   Checked (2026-12-04, `diagnostics/false_leader_check.md`): the false hourly leaders and the near-0 realised/predicted
   ratio have one cause, and probing cannot remove it. Every false leader is the truth plus one line ("new at",
   "add"), all on the nine p_s = 1 feeders, where a line costs 2.64-2.82 in H, below m. A tree with an extra line
   can copy the tree without it (r = x = 0), so the evidence against the line is capped at its price: no order can
   decide it at m (0 of 6,867 hours reached m). 80% of eq. 13's predicted evidence went to such pairs (realised
   -0.02), and so did 58% of the CNY. Eq. 13 is calibrated where evidence can exist (the truth against a real error:
   0.94-1.01). Below the cap the evidence against a false line also arrives at a small part of eq. 13's rate (-0.8
   against 35); the A2s2_1 replay puts the shortfall in the new hours, not the refit (likely a load-dependent misfit
   the line absorbs; not proven). Proposal (not adopted, to test on seed 81): the hourly leader by the decided step's rule, H + m per
   line.
4. **A false line in a control** (E1). N0_0 s83 keeps a 32-meter line that the linear model prefers to the truth by 7.1.
   It is not certified. It is the linear model's limit, and registered prediction 3 ("no false cabinet line in the
   controls") must be reworded before E7. Reworded 2026-12-04 (F4; section 6, phase C). With p_s = 2 (D1) each line
   costs about 4.6 more, so phase B shows whether this line stays.

## 6. Plan to the paper (re-planned 2026-12-04, while E9 runs)

The user (2026-12-04): "re-plan the experiments for the paper" while E9 runs, and "there may be some changes for the
methods, aligning them". Stages 0-2 (planned 2026-12-03: seed 81 first, then 82-83) were development, and the method
changed while they ran: S became X240, p0 = p_R became 1/2, the laminar guard came in (79ba0b8), the data-length fix,
r and x in true pu (7c989bf; the scores did not change). Stage 0 and 1 are done; of stage 2, E1 and E2 on seeds
82-83 are done and E4's 7 + 1 there was not run. Their rows are development rows. The paper's tables come from one
frozen commit, run once. Four phases follow.

### Phase A: the freeze (after E9; the user's decisions)

What can still change, and what each change makes run again (Algorithm 1 = everything up to the passive tree; the
day = Algorithm 2, the probing day):

| decision | options | evidence | if adopted, it changes |
| --- | --- | --- | --- |
| D1. p_s | the measured rule (1 on 9 of the 16 seed-81 feeders) or 2 on every feeder (PS2) | E9, PS2 (done, "E9 results"): the same trees; false-leader hours 167 -> 8; 53 CNY a day against 180; pi_R's Brier score 0.200 against 0.045 | the score H: Algorithm 1 and the day, so every experiment |
| D2. RB_MAX | 0.025 pu or 0.1 pu (A2-RB) | E9, A2-RB (done): better aims (more evidence on cabinet and lateral lines, twice the "no" answers), against the proposed day 1 better / 2 worse; not run with PS2 | the day's predicted effects: E4, E4b, E5's day, E7's x + 1 |
| D3. the reduced day | P1 (an extra line leads only if it gains m), Z_DAY out, kappa_R out (`false_leader_check.md` sections 9-10, `diagnostics/probing_coefficients.md`) | none run. P1 and PS2 answer the same cause (on p_s = 1 feeders a line costs less than m, so "no" cannot be decided): if PS2 is adopted, P1 is not needed. Z_DAY and kappa_R go only after a test like E9 | the day |
| D4. kappa_R's p0 | 1/2 (the default since 2026-12-04) or p_R | stage 0 and `diagnostics/kappa_half_comparison.md`: the same trees; left open by the user | the day |
| D5. the load's place margin | m, or m + ln(places) = 8.5 | E5's calibration (a wrong place led by m in 1 of 144 draws, by 8 in none) | E5 only |
| D6. the probing rung | 7 + 1 (the default until 2026-12-04), 5 + 1 (the default since, below), 3 + 1 | E4 on seed 81 (the table below) | which rung E7's prediction 2 names |
| D7. E7's predictions | registered again (phase C) | done 2026-12-04 (F4); prediction 2's rung registered at the freeze: 5 + 1 against 6 + 0 | E7 |
| D9. the leader's change | by m (the user, at the freeze) or the best-scored tree every hour (until then) | the seed-81 replay below | the day |
| D8. the alignment fixes F1-F3 | applied 2026-12-04 (the user: "fix F1 to F4") | the code check below | F1: the probing day's Algorithm 1 (E4, E4b, E5's day, E7); F2: E4's 8 + 0 column; F3: what the rows record |
| D10. the question weights | HG-W, w_R = 2 / (1 + e^(g_R / 2)) (the user, 2026-12-06: "Fix the g/2 + A2-W as main probing way"; the second freeze) or eq. 15's 2 p_R (phi_R - pi_R) / n * m / delta_R (the first freeze) | E4's 16 seed-81 cases at 7 + 1 replayed from the same starts at p_s = 2 (`e4b_parts_*.jsonl`; "g/2 + A2-W at p_s = 2" below): every meter kept on all 16, 11 of 20 certified as A2-W, 15% less spend | the day |

**The user's decisions after E9 (2026-12-04, 18:10 UTC):**
- D1: p_s = 2 on every feeder is the strategy to test further; PS2 is the base of E9's second round.
- D2: the right RB_MAX: 0.1 pu, above every cable of the cases (the largest r + x tan(phi), a 0.05-ohm lateral, is
  0.071 pu; `false_leader_check.md` section 11).
- D3: tested in the second round, Z_DAY out (PS2-RB-Z) and kappa_R out (PS2-RB-K), each on PS2-RB. Then decided (the
  user, later the same day): "just drop Z and keep kappa_R" (PS2-RB-K's rows stay as the record). P1 is not tested: it
  answers the false leaders, which PS2 removed (8 hours left of 167).
- D4: p0 = 1/2, as kappa_R stays.
- D5: 8.5 (the user: "use 8.5 in the source term, it should be similar to the node MIQP"): the unmetered load's place
  is decided at m + ln 50 (`node_probe2.PLACE_MARGIN`), in Algorithm 1's place label and in the probing day's load
  questions (`probe_cert.target`). The place is chosen among about 50 rivals (E5's calibration: the plain places and
  the copies of the lines). The node MIQP's price has the same form, gamma ln of the number of candidates
  (`search.node_price`), with gamma = 1/2; 8.5 is gamma = 1. With gamma = 1/2 the margin would be 6.6, which would
  still decide E5's wrong A2p_1 place (gap 7.1 at 8 + 0); 8.5 leaves it open, and in E5's calibration no wrong place
  led by 8 (0 of 144).
- D6: 5 + 1 is the default rung (the user: "use 5+1 as default, but leave space for change"): the standalone's
  `run_case.py` and `run_all.py --probe` run 5 + 1 against 6 + 0 (`--passive 7` gives 7 + 1); `main_cases.CONFIRM`
  has `days=6, splits=(1,)`; the study's `full` keeps `--days` and `--splits`, so phase B still runs all three rungs.
- D7: registered at the freeze (the user: "Yes, freeze"): prediction 2's rung is 5 + 1 against 6 + 0, and the
  method the predictions name is the frozen one. `main_cases.CONFIRM` has `days=8` for predictions 1, 3, 4 (its
  first part) and 5, and `rung=dict(days=6, splits=(1,))` for prediction 2 and 4's second part.
- D9 (the user, at the freeze, before the tag): "the change of leader should be judged by m, that H(new leader) <
  H(now) - m". The hourly leader, which plans the orders and from which every gap is measured, and the day's end
  leader change only to a tree better than them by m (`probe_cert.LEAD_MARGIN` = m; 0 gives the old rule, recorded
  as `lead_margin` in every rung's switches). Until then only the working tree waited for m (STEADY), and the hourly
  leader was the best-scored tree; now the leader is the working tree, and a question better than it by less than m
  stays open (its shortfall above m). Checked on seed 81 before the tag (below).

Applied as the code's defaults on 2026-12-04 (not yet the freeze): `model.P_S` = 2 (`--p-s 0` gives the measured
rule), `probe.RB_MAX` = 0.1 pu, `probe_cert.Z_DAY` = 0, `node_probe2.PLACE_MARGIN` = m + ln 50, and the 5 + 1 default
in the standalone's drivers; the standalone regenerated and checked, the tests and the walkthrough updated. The
standalone's texts (README, `algorithms.tex`, UNMETERED_LOAD.md, CORRESPONDENCE.md with a table of the constants)
were brought to these defaults the same day; PROPOSED_METHOD.md, ALGORITHM1_REVISED.md and `paper/procedure.tex`
followed at the freeze (below).

Rules:
- **One decision round, one freeze.** Anything to test goes into E9 or one more stage like it on seed 81 (about 4
  server hours) before the freeze; a change after the freeze means a second freeze and a second final run.
- A proposal not adopted at the freeze stays a labelled proposal; the paper names it in the discussion at most.
- With D1 unchanged and nothing from D3 adopted, Algorithm 1 is the same as today's X240, so E1, E2, E3 and E6's rows
  could stand. They are run again all the same: they span commits from before the laminar guard to now, and one commit
  behind every table costs about 6 server hours more (E2, E6, E3).

The alignment, in the freeze's one commit:
1. the code: the adopted switches as defaults (`model.P_S`, `probe.RB_MAX` and the rest) and the fixes F1-F3 below;
   the test arms keep their names (PS2, A2-RB) and are not run again;
2. the standalone regenerated (`standalone/make_topo.py`) and checked (`check_equivalence.py`, all seven checks;
   `CORRESPONDENCE.md`, `FOLDS.md`);
3. every text that states the method, read against the switches the rows record (`probe_cert.run_switches`):
   `PROPOSED_METHOD.md`, `ALGORITHM1_REVISED.md`, `standalone/algorithms.tex` and README, `paper/procedure.tex` (its
   method sections and settings table), `walkthrough/` rebuilt; `CASE_STUDIES.md`'s section E (the order of an older
   paper plan) and `TABLES.md` marked as replaced by this section;
4. the tests pass; `procedure_check.py` on the 12-meter check feeder;
5. the commit tagged `freeze-<date>` and written here; every final row records it (F3).

**The freeze (2026-12-04, the user: "Yes, freeze"), tag `freeze-20261204`.** The tag goes on the commit that
carries this paragraph, after D9's seed-81 check; every final row records its commit (F3). Frozen: Algorithm 1 = X240 with p_s = 2
(`model.P_S`); the default day (PHI, KAPPA_HALF) with `probe.RB_MAX` = 0.1 pu, `probe_cert.Z_DAY` = 0 and kappa_R
kept; the load's place at m + ln 50 (`node_probe2.PLACE_MARGIN`); the leader changes only by m (D9); the rung 5 + 1
against 6 + 0 (D1-D9 above).
The alignment:
1. the code: the defaults were set before (above); at the freeze `probe_cert.LEAD_MARGIN` (D9: the hourly and the
   end-of-day leader, recorded in `run_switches`), comments (`probe_cert`'s docstring: pi_R's target is m or the
   place margin; `node_report`'s header for TABLES.md), `main_cases.CONFIRM` (D7) and the weights rule of
   `diagnostics/procedure_check.py` (item 4);
2. the standalone regenerated (`make_topo.py`: the docstring only) and checked: all seven checks ok on 39f1dd0 (Algorithm 2 as tested: the same day without the load, 6 lines at its end,
   24 order hours, 220 CNY; with the load, 22 order hours, 186 CNY). Two runs before it failed only on the recorded code
   commit: a commit landed while they ran;
   `correspondence.py`: every statement found exactly once;
3. the texts: PROPOSED_METHOD.md rewritten as the frozen method (both algorithms, every setting, the code beside
   each step, what changed since 2026-11-30); ALGORITHM1_REVISED.md given the frozen status, settings and output;
   `standalone/algorithms.tex` (local search: 5 s per start); `paper/procedure.tex` v20: its method sections,
   Algorithms 1 and 2 and the settings table state the frozen method (the vote pool, the passes, the node price,
   the end steps and the certificate in; labels and anchors with their propositions out; Lemma 5, the shape of kappa,
   added), and its results section is marked as earlier development evidence that phases B and C replace;
   CASE_STUDIES.md's section E was marked before, TABLES.md now; `walkthrough/` rebuilt;
4. the tests: 435 passed; `procedure_check.py` on the 12-meter check feeder: all six rules ok with D9 (MAST accuracy 33.3% -> 91.7%,
   24 order hours, 220 CNY, 4058 question-hours; before D9 83.3%, 23 hours, 197 CNY, 664. Why, from the two days rerun: the leader stays the
   working tree all 24 hours and the questions are built within m of it, so at each build all are open; 3557 of
   the 4058 would close measured from the best-scored tree, as before D9, 3523 of them 'add a line' questions, whose
   gap to the tree they extend is at most one line's price, ln N - 1.96 = 4.40 to 4.60 < m until hour 11 on this
   12-meter, 2-day feeder; 434 are open either way, 67 score better than the leader). Its weights rule first failed on one question-hour (logged 0.0171, 0.0159
   from the logged terms): the row rounds p_R, pi_R, phi_R to 3 decimals and delta_R to 2, and with z dropped delta_R
   can sit just above its 0.1 floor, beyond the old 3% tolerance. The check now accepts the range the rounded terms
   allow and prints them; the same day, run again before D9, passed.

**D9's seed-81 check** (before the tag, on the server, from the frozen code): the 16 seed-81 days of E9's
PS2-RB-Z (`e9_ps2rb_z0.jsonl`: the frozen day before D9, at 7 + 1) replayed from their own start trees twice with
`day_replay.py`, `LEAD_MARGIN=0` (the old rule) and the default m, so only the leader rule differs (the replays
also carry F1's 240 s root swap, on both sides). Read case by case on MAST accuracy, then right paths, cabinet
lines and CNY. Done 2026-12-05 04:21 UTC (rows `d9_lead_m.jsonl`, `d9_lead_0.jsonl`, 16 each).

| | m (D9) | 0 (old rule) |
| --- | --- | --- |
| MAST accuracy of the end tree | 100.0% in all 16 | 100.0% in 15, 98.1% in M1_0 |
| against 0, case by case | better in 1 (M1_0), worse in none, same in 15 | |
| against 8 + 0 (Algorithm 1's own tree), case by case | better in 5 (A1_0, M1_0, M2p_1, M2s_0, M2s_1), worse in none | better in 4, worse in none |
| right paths | equal, except M1_0 52 against 49 | |
| cabinet lines certified | 7 | 7 |
| CNY (order hours) | 778 (63) | 696 (61) |
| rebuilds | 5 | 4 |
| the day's leader, before the day's end | 94.2% in M1_0, 98.1% in M1_1, 95.9% in M2p_1, 100% elsewhere | 95.9% in M2p_1, 100% elsewhere |

   The extra CNY is mostly M1_0 (221 against 147) and M2s_1 (51 against 17); M0_1 cost less (69 against 102). In
   M1_0 the old rule's leader was the true tree from hour 7, and the day's end Algorithm 1 dropped the small line
   (37, 38, 39); D9's leader kept the start's wrong flip all day (the true flip was 1.05 better at the end, below
   m), and the day's end found the whole true tree. On the 12-meter check feeder, each hour's leader recorded
   (scratchpad, a log only): the old rule's leader was closer to the truth in 16 of 24 hours and never further
   (mean MAST accuracy 62.5% against 53.8%), yet the end tree was 91.7% against 83.3%. So with D9 the hourly
   leader lags (it waits for m), while the day's end tree is as good or better in every case: D9 holds, at about
   12% more CNY.

From here a change to the method means a second freeze and a second final run. Phase B waits for the user's
go-ahead.

**The code check (2026-12-04, 16:00 UTC; the user: "check the code and give me plan and time").** What the final
run executes, read against E1's Algorithm 1 and the standalone. All four fixed the same day (the user: "fix F1 to
F4"; the standalone regenerated, its seven checks and the tests run again): F1 in `node_probe2.refit` and
`probe_cert.head`; F2 in `ladder_accuracy.py` (the table below is recomputed: only the 8 + 0 column moves, every
better / worse / equal count stays); F3 as `code` (commit, dirty) in every row of `main_cases.one`, the ladder rows
(`stamp`), every rung's `switches` (`run_switches`) and `run_case.py`'s rows, and `p_s` (setting, used) in Algorithm
1's rows (`node_study.code_version`); F4 in `main_cases.PREDICTIONS` (phase C). E9 runs from `~/Topo2` at ac97bb7,
without them.
- **F1. Probing's Algorithm 1 gives the root swap 60 s, not 240.** The ladder's start tree and each day's end run
  `node_probe2.refit`, whose end steps call `finish(model, tree, seconds)` with `probe_cert.SECONDS` = 60 s;
  `probe_cert.head` does the same. E1's X240 (`main_cases.one`) and the standalone's `alg1.py` give the root swap's
  node MIQP X240's 240 s (`st.node_seconds`; `alg1.py` was fixed to this in the standalone check above, but the
  day's refit was not). Everything else in refit is X240's (the passes' node MIQPs get 240 s through `ST`). The swap
  is kept only when it lowers H, so 60 s can miss a better root but never makes the tree worse; it matters at the
  20-24-child roots of A2p and M2p (proofs take 3.5-14 min). Fix: `finish(..., ST.node_seconds)` in refit and head
  (the standalone follows through `make_topo.py`). E9 runs with 60 s, as `e4_x7P` did, so E9's comparison is fair.
- **F2. Two 8 + 0 trees.** E4's comparison (`ladder_accuracy.py`) reads `proposed_finished`: Algorithm 1's tree
  given the root swap and polish once more (at 60 s). E1, `run_case.py` and `run_all.py` read Algorithm 1's own
  tree (M2p_1 s81: 68 against 70 of 74 meters kept). With F1 fixed, Algorithm 1's tree is made by the same steps as
  the ladder's start and day end (identify, finish, prune, the decided step), so (x + 1) + 0 is that tree
  (`proposed`) in every script, and E1 and E4 share one 8 + 0. `--no-fair` stays (the fair rung would run the same
  steps again).
- **F3. The rows do not record the code.** Algorithm 1's rows hold no commit and no p_s; the ladder rows hold p_s
  and RB_MAX (`run_switches`) but no commit. Fix: the commit and p_s in every row.
- **F4. The registration is stale**: `main_cases.CONFIRM` and `PREDICTIONS` (D7); registered again in phase C.
- Checked and as planned: every command of phase B exists and takes the options written (`full` with `--days`,
  `--no-fair` and `--p-s`; `day_replay.py` with `probe.` switches; E2's arms built on `ABLATION_BASE` = X240;
  `run --hidden --hidden-arms X240`); the certificate's flip test has 60 s in E1 and in probing alike (X240's
  `cert_seconds` 0, so `label_seconds`); X240's rows log every node MIQP (children, seconds, status, gap) for E3;
  3 + 1 and E6's 3 days fail at once on A2p and M2p (about n + 4 hours needed), as before; the tests pass (435).

### Phase B: the final development run (seeds 81-83, the frozen commit, on the server)

Every table of the paper comes from these rows only. MAST accuracy first; x + 1 against (x + 1) + 0 case by case.

| order | run | gives | jobs | job-hours |
| --- | --- | --- | ---: | ---: |
| 1 | `full --arms SB,X240 --splits 1 --no-fair` on seeds 81-83 (8 days) | E1 (builders, SB, proposed; the builders' trees are in every row), E3's solve logs, E4 at 7 + 1 against 8 + 0 | 96 (48 Algorithm 1 runs, 48 splits) | 71 |
| 2 | the same with `--days 6` and `--days 4` | E4 at 5 + 1 and 3 + 1 against 6 + 0 and 4 + 0; E6 at 6 and 4 days | 192 (3 + 1 fits 36 of 48) | 173 |
| 3 | E2: XD, XG, X1, XN, XW, XE, X0 on seeds 81-83 | E2 | 336 | 98 |
| 4 | E4b: the 7 arms replayed from step 1's seed-81 7-day trees | E4b | 112 days | 108 |
| 5 | E6: 3 days, noise 0.5, 2 and 4 times, cables 0.5 and 2 times (SB, X240, seed 81) | E6 | 96 | 65 |
| 6 | E5: the unmetered load's 72 twins (X240, seeds 81-82) and its 12 probing days | E5 | 84 | 44 |
| 7 | E3's reference: XC on the 12 side-by-side cases | E3 | 12 | 7 |
| | all | | 928 | 565 |

The times are measured per case in the rows (2026-12-04): on the server under full load for the splits, the
replayed days, E6, SB and E5's days; on this PC for X240 at 8 days and E2 (the server never ran X240 alone at 8
days). Means per job: Algorithm 1 with SB and X240 at 8 days 22 min, at 6 days 23, at 4 days 43; a split 66 min at
7 + 1, 72 at 5 + 1, 116 at 3 + 1; a replayed day 43-90 (A2-S the longest); E2's arms 11-34; E6's noisy settings
are the slow Algorithm 1 runs (X240 49 and 81 min a case at noise 2 and 4 times, against 15 at 8 days). F1's longer
root swap is added (4 min a split on 74 meters, 1 elsewhere). The longest jobs take about 3.3 h (a 3 + 1 split and
an A2-S day on 74 meters). List-scheduled on the server's 30 workers, the main tables first: E1 and E4 at all three
rungs are done after 12 h, E4b after 11 h, everything after 19 h (about 20 with the gaps between queue groups). On
a 64-vCPU instance (60 workers) about 10 h for the same cost, if the Gurobi licence moves with it (to check
first). N1 (the node MIQP's exactness against enumeration) needs no new run.

**Phase B as run** (the user, 2026-12-05: "Yes, tag and run"): started 05:19 UTC from `~/Topo` checked out at
the tag `freeze-20261204` (d4131a4, clean; the rows record it as `code`), by one queue (`~/runs/phaseB.sh`, log
`~/runs/B/phaseB.log`, 30 slots, the first ready group that fits starts first). 32 groups, rows in `~/runs/B/`:
`e1_s<seed>.jsonl` and `e4_x7_s<seed>.jsonl` (E1 and E4 at 7 + 1, 10 workers each), `e6_days6_s<seed>` with
`e4_x5_s<seed>` and `e6_days4_s<seed>` with `e4_x3_s<seed>` (5 + 1 and 3 + 1), `e4b_<arm>` (W, PHI, K, N, A, S, E,
replayed from `e4_x7_s81`), `e2_<arm>` (XD, XG, X1, XN, XW, XE, X0 on 81-83), `e6_<setting>`, `e5_hidden` and
`e5_day/`, `e3_xc`.
At 07:35 UTC the queue was replaced by v2 (`~/runs/phaseB.sh`; v1 kept as `phaseB_v1.sh`, `e7.sh` as `e7_v1.sh`),
the user having seen the CPU use fall to about 50%: v1 counted each running group's declared workers until the
whole group ended, so in the 7 + 1 groups' tails (3-4 slow ladders left each) 20 of 30 slots sat idle. v2 counts a
group's declared workers for its first 10 minutes, then only its processes using CPU (every group hands its whole
job list to its pool at start, so an idle worker never gets work again), still at most 30 busy, one per core (the
time limits are wall-clock). It also queues E7's four groups (after every phase B group has started, as `e7.sh`
did). The 36 commands are byte for byte those of v1 and `e7.sh` (compared by a dry run); the three running groups
were not touched. Scheduling only: no row changes.
At 08:37 UTC v3 added one group, the user having asked (2026-12-05): "We may do some more tests on 6+0, we will
conduct our proposed method, please test the baseline (best builder / basic (SB)) at the same time". Every 6 + 0
of the proposed method already had them (E4's `e6_days6_s<seed>`, E7's `e7_<set>_6d`: the nine builders, SB and
X240 on the same 6 days) except the E5 day (the standalone, the proposed method only). `e5_base6` (4 workers):
`main_cases run --hidden --hidden-arms SB --no-controls --seeds 81 --layouts A1,A2p --per-seed 2 --hidden-shares
0.1 --hidden-kind homes --days 6`, the same 12 cases (checked by name against the E5 day's rows), rows
`e5_base6.jsonl` with SB and the builders' trees. The rule from now on: wherever the proposed method runs at x + 0,
the best builder and SB run on the same cases and days.
At 08:41 UTC v4 added `e5_hidden_base` (6 workers; the user: "Yes, add them"): SB on E5's 72 twins at 8 + 0, the
command of `e5_hidden` with `--hidden-arms SB` (rows `e5_hidden_base.jsonl`). The builders need no group: every
row of `main_cases one` holds the nine builders' trees, so `e5_hidden`'s rows have them.
Predicted at 11:50 UTC (a list schedule of the queue, minute by minute as `phaseB.sh` v4 starts groups, with the measured times per case): E4 at 5 + 1 about 14:30 UTC, E4b 16:00, E2 19:40, E5's twins 23:00, E6 24:00, E3 01:20 and E4 at 3 + 1 02:30 on 2026-12-06, E7 04:50; give or take 2-3 hours (the 3 + 1 days and E6's noisy runs are the least known).

**Phase B results: E1 and E4 at 7 + 1** (the three groups ended 07:40-07:46 UTC, exit 0; rows copied to `phaseB/`:
`e1_s<seed>.jsonl`, `e4_x7_s<seed>.jsonl` and the logs). 48 evaluations on seeds 81-83, 24 per set (1494 meters each).
E1 (`arm_compare.py`; the builders' trees scored by MAST as `ladder_accuracy.py` scores a tree):

| set | method | MAST accuracy | right path | behind cabinets | cabinet lines found / certified | F1 | extra lines |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| A | builders: best per case / median | 18.4% / 13.3% | | | | | |
| A | basic (SB) | 58.8% | 41.6% | 0.0% | 0 of 30 | 0.962 | 7 |
| A | proposed (X240) | 99.6% | 96.1% | 93.2% | 28 / 18 of 30 | 0.994 | 2 |
| M | builders: best per case / median | 16.0% / 13.3% | | | | | |
| M | basic (SB) | 55.1% | 42.0% | 0.0% | 0 of 30 | 0.951 | 7 |
| M | proposed (X240) | 98.5% | 92.4% | 87.6% | 27 / 10 of 30 | 0.981 | 7 |

Proposed against basic, case by case: MAST accuracy 36 better / 0 worse / 12 equal (p = 1.5e-11), cabinet lines 34 /
0 / 14 (p = 5.8e-11). Cabinet lines by layout, proposed against basic: M1 6 of 6 against 0, M2s 12 of 12 against 0,
M2p 9 of 12 against 0. Proposed's misses are the side-by-side cases: A2p_1 s83 (0 of 2, 71 of 74 kept), M2p_0 s83
(0 of 2, 72 of 74), M2p_1 s81 (1 of 2, 68 of 74).

E4 at 7 + 1 against 8 + 0 (`ladder_accuracy.py`; the 8 + 0 tree is E1's):

| set | 8 + 0 | 7 days | 7 + 1 | 7 + 1 against 8 + 0: better / worse / equal (p) | right path, 8 + 0 -> 7 + 1 | certified, 8 + 0 -> 7 + 1 | CNY a day | order hours |
| --- | ---: | ---: | ---: | --- | --- | --- | ---: | ---: |
| A | 99.6% | 99.8% | 100.0% | 3 / 0 / 21 (0.125) | 96.1% -> 100.0% | 18 -> 17 of 30 | 25 | 70 |
| M | 98.5% | 98.3% | 99.8% | 10 / 0 / 14 (0.00098) | 92.4% -> 96.3% | 10 -> 13 of 30 | 66 | 121 |

Better at 7 + 1: M2s_0 s81, M2s_1 s81, M2p_1 s81 (68 -> 74), M1_0 s81, M2s_1 s82, M2p_1 s82, M2p_0 s83, M2p_1 s83,
M0_0 s83, M0_1 s83; A1_0 s81, N0_0 s83, A2p_1 s83 (71 -> 74). No crossing tree. `procedure_check.py --rows`: all
six rules hold on the 48 days (1 question-hour with phi_R < pi_R at a gap of at least m, 125 below m). Seed 81's
rungs reproduce D9's check rows (`d9_lead_m.jsonl`: the same one-meter gaps).
Wrong certificates (`wrong_cert_check.py --verify`, every false cabinet line): proposed's 48 trees hold 5 false
cabinet lines (1 on seed 81, 4 on seed 83; none over half the meters, so the rows tested none of them); the rungs' start
trees 6 (2 over half), their end trees 2; none is certified, none is in a control. The rebuilt probing days give the
rows' one-meter gaps to 0.01 in all 40 sides compared. Development rows (phase B), not the confirmation: E7 reads
PREDICTIONS 1-5 at the registered rung 5 + 1.

E4 runs at all three rungs on seeds 82-83 too (planned before: 7 + 1 only), because on seed 81 the probing day's gain
shows at the smaller x, and 8 evaluations per set per seed give at best p = 0.0039. Seed 81, default day, MAST accuracy:

| x | A: (x + 1) + 0 | A: x days | A: x + 1 | A: better / worse / equal | M: (x + 1) + 0 | M: x days | M: x + 1 | M: better / worse / equal (p) |
| ---: | ---: | ---: | ---: | --- | ---: | ---: | ---: | --- |
| 7 | 99.8% | 99.8% | 99.8% | 0 / 0 / 8 | 98.2% | 97.4% | 100% | 4 / 0 / 4 (0.0625) |
| 5 | 99.8% | 98.4% | 99.8% | 0 / 0 / 8 | 96.2% | 94.4% | 99.6% | 6 / 0 / 2 (0.0156) |
| 3 | 96.3% | 90.6% | 99.7% | 3 / 0 / 3 (0.125) | 89.0% | 78.7% | 99.8% | 8 / 0 / 0 (0.0039) |

(At x = 3 the A set has 6 evaluations: A2p cannot be identified from 72 hours. The (x + 1) + 0 rung is Algorithm 1's
own tree, E1's (F2); with the polished tree, `proposed_finished`, it was 97.8% for M at x = 7, 96.0% for M at x = 5
and 97.1% for A at x = 3, with the same counts.)

**Phase B results: 6 + 0 and E4 at 5 + 1, the registered rung** (the groups `e4_x5_s<seed>` ended 10:09, 10:40
and 14:23 UTC, exit 0; rows copied to `phaseB/`: `e6_days6_s<seed>.jsonl` (6 + 0: the builders, SB and X240),
`e4_x5_s<seed>.jsonl` (the 5 + 1 rungs) and the logs `e4_x5_s<seed>.log`). 48 evaluations on seeds 81-83, 24 per set
(1494 meters each). The logs and `ladder_accuracy.py` name the rungs "8+0", "7 passive days" and "7+1" whatever
`--days` is (`main_cases.py` prints `8+0` and `8-k`, lines 1616-1617): here they are 6 + 0, 5 days and 5 + 1; the
commands and the rows hold 6 days (`--days 6 --splits 1`; 24 hours in every probing day).
6 + 0 (`arm_compare.py`; the builders' trees scored by MAST as `ladder_accuracy.py` scores a tree):

| set | method | MAST accuracy | right path | behind cabinets | cabinet lines found / certified | F1 | extra lines |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| A | builders: best per case / median | 17.0% / 13.0% | | | | | |
| A | basic (SB) | 55.8% | 40.3% | 0.0% | 0 of 30 | 0.948 | 7 |
| A | proposed (X240) | 98.5% | 93.1% | 89.9% | 27 / 10 of 30 | 0.984 | 4 |
| M | builders: best per case / median | 15.7% / 13.4% | | | | | |
| M | basic (SB) | 53.8% | 40.5% | 0.0% | 0 of 30 | 0.938 | 4 |
| M | proposed (X240) | 96.8% | 83.5% | 74.5% | 24 / 2 of 30 | 0.964 | 8 |

Proposed against basic, case by case: MAST accuracy 38 better / 1 worse / 9 equal (p = 7.3e-11; the worse one is M0_1
s83, a control: 53 against 54 of 55 meters), cabinet lines 32 / 0 / 16 (p = 2.3e-10). Two days fewer than E1 (8 + 0)
cost proposed 1.1 points on A (99.6% -> 98.5%) and 1.7 on M (98.5% -> 96.8%), SB 3.0 and 1.3.

E4 at 5 + 1 against 6 + 0 (`ladder_accuracy.py`; the 6 + 0 tree is Algorithm 1's own, the head of the same rows, the
same trees as `e6_days6`'s X240):

| set | 6 + 0 | 5 days | 5 + 1 | 5 + 1 against 6 + 0: better / worse / equal (p) | right path, 6 + 0 -> 5 + 1 | certified, 6 + 0 -> 5 + 1 | CNY a day | order hours |
| --- | ---: | ---: | ---: | --- | --- | --- | ---: | ---: |
| A | 98.5% | 95.6% | 99.7% | 6 / 0 / 18 (0.016) | 93.1% -> 96.1% | 10 -> 13 of 30 | 54 | 98 |
| M | 96.8% | 94.6% | 99.3% | 16 / 0 / 8 (1.5e-5) | 83.5% -> 92.4% | 2 -> 6 of 30 | 111 | 187 |

Better at 5 + 1: N0_0 s81 (54 -> 55), A1_1 s81, A1_0 s81, A2p_0 s83, A2p_1 s83 (64 -> 74), N0_0 s83 (51 -> 55); M2s_1
s81, M2s_0 s81, M1_1 s81, M2p_1 s81 (70 -> 74), M0_0 s81, M1_0 s81, M2p_0 s82, M2s_1 s82, M2p_1 s82, M0_0 s82, M1_1
s82, M0_1 s82, M2p_0 s83, M0_1 s83, M1_1 s83, M2p_1 s83 (68 -> 70). No crossing tree. Registered prediction 2 at the
registered rung, on the development seeds: M better on 16, worse on none (p = 1.5e-5 < 0.05); A better on 6, worse on
none. Compared with 7 + 1 the day costs about twice as much (A 54 against 25 CNY, M 111 against 66) and gains more (M
16 / 0 / 8 against 10 / 0 / 14). `procedure_check.py --rows ... --days 6`: all six rules hold on the 48 days (2
question-hours with phi_R < pi_R at a gap of at least m, 209 below m). Without `--days` the check reported 9 "power
cap" hours (the first four on M1_0 s82): it built each case at 8 days, while the hour's cap is made from the case's
days (`probe_cert.order_cap`: A from the x passive days, M from the mean demand over the x + 1 days); the flag was
added to the check (2026-12-05; the rows and the method unchanged, the per-case lines identical). Wrong certificates (`wrong_cert_check.py --days 6 --verify`, every false cabinet line): the 6 + 0 trees hold 9 false cabinet lines (3, 0 and 6 on seeds 81-83), none certified; the rungs' start trees 19, none certified; their end trees 6 (1 on seed 81, 5 on seed 83), and **one is certified: M2p_0 s81, the first wrong certificate in the development rows** (E1, 7 + 1 and 6 + 0: none). The line holds 23 meters: the true 22-meter cabinet line with meter 70 inside, which hangs outside it; node test decided at 5.0, least one-meter gap 4.75 (m = 4.6). Below half the meters, so the rows' own `wrong` could not see it (the measure of 2026-12-05 above). The false line was already in the 6 + 0 tree and the rung's start tree, uncertified. The day placed no order that tested meter 70: it has no room of its own, but orders at other meters would have given 7.7-10.3 units of evidence an hour (phi_R = 1.00); its two questions (`L25 meter 70`, `L26 meter 70`) drifted on passive data between 2.7 and 5.6 all day and ended at 5.0 and 4.75. Their weight was small because p_R was 0.01-0.04 (worth 2-20 CNY under w_R), and kappa_R of `L25 meter 70` fell to 0.4 after the early orders (their predicted evidence did not arrive: the linear model may misfit meter 70). Against registered prediction 3 on the development seeds; E7 not yet run. The rebuilt probing days give the rows' one-meter gaps to 0.01 in all 27 sides compared.

E12 from these rows (`probing_purchase.py`; the figure `figures/e12_probing_day_x5.png`):

| set | rung | CNY a day: mean / median | order hours | homes | kWh | CNY per kWh | first question closed (hour, median) | questions closed at the end | closed per 100 CNY | cabinet lines certified: start -> end |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| A | 5 + 1 | 54 / 26 | 4.1 | 10.8 | 30.2 | 1.79 | 2 (23 of 24) | 2.6 | 4.9 | 7 -> 13 of 30 |
| A | 7 + 1 | 25 / 11 | 2.9 | 6.4 | 18.4 | 1.33 | 4 (20 of 24) | 1.2 | 5.1 | 13 -> 17 of 30 |
| M | 5 + 1 | 111 / 92 | 7.8 | 17.5 | 69.6 | 1.59 | 2 (23 of 24) | 3.2 | 2.9 | 2 -> 6 of 30 |
| M | 7 + 1 | 66 / 43 | 5.0 | 11.3 | 43.9 | 1.51 | 3 (22 of 24) | 2.2 | 3.3 | 6 -> 13 of 30 |

(Per day; "start" is the tree of the x passive days.) The figure's day: the M case of median cost at 5 + 1 among M1,
M2s and M2p, M2s_0 s82 (the median over every M case fell on M0_1 s82, a control with no cabinet line to certify, so the
rule leaves the controls out; `probing_purchase.py` says so): 63 CNY in 6 order hours (hours 0-5), 52 kWh from 11
homes; 4 of its 7 questions closed at the end, 1 of its 2 cabinet lines certified (none at the start); its tree was
already right (MAST accuracy 100% before and after), so this day buys a certificate, not accuracy.
**Checks of 2026-12-05 on the 5 + 1 days** (the user: "Do the w_R's components now make the questions undecided? Can our proposed method raise new questions during the probe day?", then "run checks asap"; offline, from the rows: the frozen method untouched).

(a) Cabinet lines just short of a certificate (`diagnostics/cabinet_reach.py`). A true cabinet line of the end tree is certified when every alternative of it scores at least m worse; the day asks these alternatives as the questions `L<c> ...` of its working tree T. For each true cabinet line in T left uncertified, its blockers are T's asked `L<c>` questions with an end gap below m; the worth is what closing them would still earn at hour 23 under w_R, and the order hours are at their logged order rates:

| set | certified | uncertified in T | largest shortfall <= 0.5 | 0.5-1 | 1-2 | > 2 | no asked blocker | worth of closing (CNY, median) | order hours (median) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| A | 13 | 12 | 0 | 2 | 4 | 2 | 4 | 0.9 | 3.3 |
| M | 6 | 18 | 3 | 4 | 8 | 3 | 0 | 4.0 | 2.7 |

(A: 3 more found but not in T, 2 not found; M: 2 and 4.) An order hour costs about 13-14 CNY, so closing a line within 1 of m costs about 40 CNY, which w_R values at a few CNY. The driver is p_R, the leader's odds against the question: 0.01-0.05 near m. The clamp at delta_R binds in only 4-10% of the hours, and delta cancels in the most a closed question can earn. At the end 64 (A) and 71 (M) questions are open, 29 and 32 of them within 1 of m; those still open after the day's last order are worth a median 18.5 (A) and 15.8 (M) CNY, with p_R at a median 0.04-0.05 and phi_R - pi_R at 0.61-0.74.

(b) Rivals that come within m after the build (`diagnostics/unasked_rivals.py`; rows `phaseB/checkb_unasked_x5.jsonl`). The day builds T's questions at hour 0 or at a rebuild (when a rival beats T by m: at 5 + 1, A 13 rebuilds with 50 new questions, M 39 with 224; none without one); under one T no rival joins later. For each of the 48 days (all end with the last build's T as leader) the day's data were rebuilt as the day had them, and T's one-edit rivals within m built again at the build hour and at hours 6, 12, 18, 23 and 24, without the node MIQP's unions (`other`, `new at`, which can change under one name: the fast pass). Control: at the build hour all 48 days give the asked names back. At hour 24 (all data) A has 14 unasked rivals within m on 12 of its 24 days (57 rivals within m in all), M 14 on 13 days (of 61); all but two have gaps between 1.7 and 4.6, most 3.5-4.6, and 16 of the 28 add a small line. 24 of the 28 are no closer to the truth than T (MAST distance, then meters with the right path). The 4 closer: A2p_0 s81 `L11 meter 70` (beats T by 2.55, but STEADY's climb moves only by m; also meter 70, here in a 3-meter line) and A2p_1 s82 `L25 meter 73` (beats T by 0.20) were both reached by the day's end refit (Algorithm 1 on all data, kept by m: +1 and +3 MAST against T); A2p_0 s83 `L27 flip 0` (1.67 behind T, +31 right paths) and M0_0 s83 `add 35 37` (2.59 behind, +1 MAST) stayed out of the end tree. 6 unasked rivals guard a true cabinet line of T that ends uncertified, all of them wrong rivals: in A they are the only blockers of 2 of the 4 lines with no asked blocker in (a) (A1_1 s83, gap 1.80; A2s2_0 s83, 4.09); in M they add a blocker to 4 lines that also have asked blockers (M1_0 s81, M1_1 s83, M2p_1 s81, M2s_1 s83; gaps 3.82-4.37). So a floor on p_R alone would not certify those lines: the unasked rivals would have to be asked too.

(c) The price of an added line (`diagnostics/add_price_check.py`; rows `phaseB/check_add_price.jsonl`; the user: at 3 + 1, does the price of adding a line exceed m, so that "add" questions are not costless?). One line costs alpha N / 2 = (p_s ln N - 2 lam) / 2 in H, N = T n, lam = 1.96: with p_s = 2 (frozen) 6.27-6.62 at 3 passive days, 6.78-7.13 at 5, 7.12-7.47 at 7, so an added line that buys no fit is never within m (4.6); before 2026-12-04 the measured p_s (parameters_per_line, seed 81 at 72 hours) was 1 on all 8 A cases and on M2s_0, 2 on the other M cases, and with p_s = 1 the price, 2.15-2.75, lies below m. With every true line present (T = the truth), every "add" candidate (probe_cert.additions, 45-86 per case) is spurious; within m at 3 days: p_s = 2, 9 of 328 in A (0-3 per case) and 29 of 535 in M (1-8 per case; M2p_0, 72 hours for 74 meters, has 8, the best scoring 2.58 better than the truth); 5 days 12 and 8, 7 days 7 and 5; p_s = 1, all of them at every x (the rows `e4_x3P.jsonl`, run before the p_s = 2 default, show it: N0_0 s81 opens more than 15 add questions at hour 0). So the price keeps costless adds out, with the least room at 3 + 1 (1.7-2.0 above m); the few that remain buy 1.7-2.0 of fit from noise or model misfit, the best of 45-86 candidates (no extended-BIC price on additions, unlike the node MIQP's node_gamma).

(d) The cap's asymmetry (from probe.kappa; `kappa(delta, q) = E min(delta, Z)`, Z ~ N(q/2, q)). delta_R cancels only in the worth of a question fully closed; for an order that may not close it, evidence toward the rival counts in full and toward the leader only up to delta_R, so near m an order is worth less than nothing: at gap 4.5 (delta 0.1, passive q 0.1) the order's term, in units of a_R 2 p_R (phi_R - pi_R) psi / n, is -3.1, -3.6, -3.2, -0.3 at q = 0.5, 1, 2, 5 and turns positive only beyond q of about 5 (3.3 at q = 10); at gap 4.1 (delta 0.5) it is already 0.4-4.2. The cap is applied to one hour's evidence, as if that hour ended the day.

(e) Orders against battery energy (`diagnostics/battery_energy_check.py`; the user: "consider the variance of prices and amount of sources in the whole day"). A microgrid offers its battery's power at every hour, both ways, whatever its state of charge (node_probe.participants), at flat prices (1.2 CNY/kWh up, 4.0 down) under an hourly cap that is the same all day (AGG_SHARE of the mean demand). At 5 + 1, 211 microgrid-days were ordered (median 1 order hour, at most 11); 48 swung their ordered energy by more than half the battery (the most from the half-full start the cases assume, before the battery's own schedule), and 10 meters on 6 days by more than the whole battery, which no start can deliver: M2s_0 s81, M2p_1 s81 (meter 50: 55.2 kWh against 23.9), M1_0 s81, M0_0 s82, M1_0 s82, M2p_1 s83. 5 of these days are among the 16 M cases that 5 + 1 improved (M2s_0 s81, M2p_1 s81, M1_0 s81, M0_0 s82, M2p_1 s83). 7 + 1: 123, 33 and 5 meters (3 days). Whether those improvements need the impossible energy is not known yet: a replay that tracks each battery's state of charge (its own schedule plus the orders) would tell. The voltage band shapes no hour in these cases: the meters' highest and lowest V, median over the days, stay within 1.000-1.021 at every hour (A2s2_0, M2s_0, M2p_0 of seed 81) against the band 0.96-1.035.

Options weighed for a polish (2026-12-05; none adopted; each is a method change that needs a second freeze, while E7 confirms the frozen method): a floor under 2 p_R (0.1 or 0.25, for the questions that guard the leader's cabinet lines, or for all), p_R dropped, and asking T's rivals again at set hours under one T.

**Added after the freeze: attached questions (2026-12-06; commits 89c3e63 and 0af4a5d; the user: "when the probing day receiving a topo, we can attach questions; and when use ALG1 to generate topo, we can pass the questions").** Algorithm 1's decided step drops from its tree each line whose removal costs less than m in H; these are the questions Algorithm 1 leaves open. node_probe2.refit now hands them on (`undecided`, each with its rise), and the probing day (probe_cert.ATTACH = True) asks T + L for each such line L, on the day's leaves, unless T holds L or T + L would cross: the question "undecided j", beside T's one-edit rivals, at hour 0 and at every rebuild. Algorithm 1 at the split's start passes its lines to day 1; each day's end (refit with the previous leader) passes its own to the next day. Rows record start.undecided, each day's undecided, targets.attached and switches.attach. Tests: ptid/tests/test_attached_questions.py (4) and test_probe_order.py pass; the procedure check on the check feeder passes every rule (Algorithm 1 left 3 lines undecided, all 3 attached, "undecided 0" asked; MAST 33.3% -> 91.7%; 24 order hours, 220 CNY). How often it acts: seed 81's 8 + 0 trees with p_s = 2 (`e9_ps2_base.jsonl`) dropped one line over the 16 feeders (M2s_1, a false 2-meter line, rise 0.72), so few days get an attached question. The standalone is synced (make_topo folds ATTACH; alg1 returns the undecided lines; alg2.day takes `attached`; algorithms.tex Alg. 1 lines 16 and 19, Alg. 2 inputs and lines 1, 5, 16, 17; README; CORRESPONDENCE.md; the smoke fingerprint holds the undecided and attached lines); quick equivalence checks pass (5 of 5), the full check runs after the A2-W replays (their solves have time limits, so they get the PC's cores alone). A method change after the freeze: the server's runs (phase B, the E7 queue, phases E and F) stay at tag freeze-20261204 without it, and whether it enters a second freeze is the user's decision. The user expects no change in results ("probably nothing will change"); not yet run beyond the check feeder.

**p_R against the truth (2026-12-06; `diagnostics/p_r_calibration.py` on phase B's E4 rows, 5 + 1 and 7 + 1, seeds 81-83, 96 days on 48 feeders; the user: "the strategy of p_R, which means laying emphasis on more probable situation, is right. But the former 1/(1+exp{g_R}) is too huge for questions nearly dropped; can we fix it?").** Each question once at its build (1089; the gap bins below are of g >= 0, the fit takes all, 87 below 0), with its gap g_R and whether R's tree is closer to the truth than the tree it was built from (`toward`, MAST; log only). Share of R closer among the decisive questions (no tie; ties are 13-33% per bin) against today's mean p_R, by gap 0-0.5 / 1-1.5 / 2-2.5 / 3-3.5 / 4.3-4.6: 38.9% / 29.2% / 21.4% / 12.8% / 8.7% against 43.1% / 22.7% / 9.4% / 3.7% / 1.2%. The logistic fit is P(R closer | g) = 1/(1 + e^(0.07 + 0.54 g)) (log-likelihood 59.3 better than today's 1/(1 + e^g) on 879 questions; with a = 0, slope 0.56); the bootstrap over the 48 feeders gives the slope 0.40-0.74 (95%); seed by seed 0.93, 0.45, 0.38. Read: the scores' gaps overstate the odds about twice, so p_R is right at g = 0 and too small near m (about 7 times at 4.3-4.6). Proposed fix: p_R = 1/(1 + e^(g_R / 2)) (the slope rounded to 1/2, inside the interval; a tempered posterior, the usual repair of an overconfident likelihood). With w_R = 2 p_R alone (A2-W with p_R) the weights run from 1 at g = 0 to 0.19 at g = 4.5, against 0.022 with today's p_R. Test (queued on the PC after the A2-W replays and the standalone's full check): `weight_parts.py` KEEP=phalf on the same 16 seed-81 cases at p_s = 2, rows `e4b_parts_phalf.jsonl`, against A2-W and the default case by case (MAST first, then certificates; the user: certification matters more than cost). Not about the certificate bound m: certificates are judged after probing, which E14's audit measures directly.

**Negative gaps (2026-12-06; the same rows and diagnostic; the user: "do we have negative g? because in fact we allow this to happen, but did it happen?").** Yes. Since D9 the leader changes only when a rival scores m below it, so a rival may score up to m better than the leader (g_R < 0) and stay a question. At their build 87 of the 1089 questions had g_R < 0 (lowest -4.52); hour by hour 574 of 7962 question-hours, on 52 of the 96 days. They are mostly the truer tree: R closer to the truth / tie / farther at g in [-4.6, -2) 26 / 0 / 2, [-2, -1) 17 / 5 / 3, [-1, 0) 10 / 7 / 17 (mean p_R today 0.96, 0.81, 0.63; with the half gap 0.83, 0.68, 0.57: below 0 the half gap is low at g < -2, on 28 questions). What became of the 145 such questions: 105 left at a rebuild (a rival beat the leader by m), 5 closed for the leader, 35 open at the day's end (14 still below 0). How the day treats them: delta_R = m - g_R = m + |g_R| (up to 9.2), the evidence the leader still needs to beat R by m, while R needs only m - |g_R| to replace the leader; so the default weight's m / delta_R halves them, the order's worth counts evidence as if the leader were right (kappa: Z ~ N(q/2, q)), and 2 p_R exceeds 1 (up to 2; with w_R = 2 p_R alone they get the largest weights). Recorded, not changed: the user, 2026-12-06: "No, just use g/2 for all" (the half-gap p_R on every question, negative gaps included, as the queued test does; no separate aim for negative gaps).

**A2-W at p_s = 2 (2026-12-06; `diagnostics/weight_parts.py`, rows `e4b_parts_none.jsonl`, log `e4b_parts.log`; the user: "set ps=2 for all cases, under this circumstance to test A2W").** Day 1 of E4's 7 + 1 rows (`e4_x7P.jsonl`, seed 81, 16 cases) replayed from each row's own start tree with every question weighing 1, the frozen code otherwise (p_s = 2, D9). MAST accuracy: every meter kept on all 16 cases; 8 + 0 kept fewer on 5 (M2s_0 66 of 68, M2p_1 70 of 74, M1_0 51 of 52, M2s_1 66 of 68, A1_0 51 of 52). No false line at the end on any case; one false line in the working tree at the end (M1_1, 36 meters). Certificates: 11 of the 20 questions found certified, no wrong one. Spend 104-796 CNY a day (7198 in all), orders in 8-24 hours. So E4b's two A2-W losses (A2s2_1 68 -> 60, N0_1 55 -> 47) do not recur at p_s = 2 with D9 (E4b ran before both, with p_s = 1 on the A cases). Equal weights 1/n (`e4b_parts_n.jsonl`, the user: "we may should use 1/n in A2-W"): on A2s2_1 and N0_1 every meter kept, certificates as the default (1 of 2, 0 of 0), 101 and 140 CNY. The default day (`e4b_parts_all.jsonl`) has 3 cases (N0_1, A2s2_1, M0_1: every meter kept; 1 of 2 certified on A2s2_1, 7 CNY); its other 13 were stopped at 10:45 UTC, so that w_R = 2 p_R with the half gap (A2-W with p_R; the user: "can we directly test the (g/2 + A2-W)") runs first on all 8 cores (`e4b_parts_phalf.jsonl`); the default's 13 run after it. Since A2-W keeps every meter everywhere, the default cannot beat an arm that does on MAST accuracy; it is kept for the certificates. The user, 2026-12-06: "If g/2 passes, prepare the second freeze" (MAST accuracy at least the default's and 8 + 0's case by case, no new false lines, certificates before cost: "Certification matters more than cost").
**g/2 + A2-W at p_s = 2 (2026-12-06; rows `e4b_parts_phalf.jsonl`, log `e4b_parts_phalf.log`; the user: "can we directly test the (g/2 + A2-W)").** The same 16 replays with w_R = 2 p_R, p_R = 1/(1 + e^(g_R/2)), and no other part. MAST accuracy: every meter kept on all 16 cases (8 + 0 kept fewer on the same 5 as for A2-W). No false line at the end on any case; in the working tree at the end the same one as A2-W (M1_1, 36 meters). Certificates: 11 of the 20 questions found certified, no wrong one, as A2-W; case by case the same except M2p_1 (2 of 2 against A2-W's 1 of 2) and M1_0 (0 of 1 against 1 of 1). Spend 6120 CNY against A2-W's 7198 (15% less; less on 12 of 16 cases), orders in 6-24 hours; a day took 25-168 min. Against the criteria: MAST accuracy at least 8 + 0's on every case (5 better, 11 equal) and at least any arm's (every meter); no new false line; certificates equal to A2-W's at less spend. The default's certificates come with its 13 remaining cases. A slip found after the g/2 rows: weight_parts.py's KEEP=all took every name in PARTS, and phalf joined PARTS at 89940ed, so the default's 13 days started after the g/2 days weighed 2 p_R times the half-gap 2 p_R. None had finished; they were stopped at 13:40 UTC and rerun with the frozen four parts on 6 cores (`e4b_parts_all.log`; KEEP=all fixed; E15's run of another session holds the other 2 cores). The default's 3 rows from `e4b_parts.log` ran before 89940ed and stand.
**The second freeze: HG-W (2026-12-06, the user: "Fix the g/2 + A2-W as main probing way, give it a new name").** The probing day's question weights are HG-W, the half-gap weights: w_R = 2 / (1 + e^(g_R / 2)), g_R = H_R - H_lead, recomputed every hour, and nothing else (D10; section 2). Everything else is the first freeze's (`freeze-20261204`) with the attached questions (ATTACH, above). The user decided before the default's 13 rerun cases landed; they are added here when they do, for the certificates. (That rerun, `e4b_parts_all.jsonl` on 6 PC workers from 13:39 UTC, died at 16:07 UTC with a Gurobi out-of-memory error, 12 solver processes sharing the PC's 16 GB with E15's run; it wrote no row. The file keeps its first 3 cases. It is the first freeze's world, stale after the six findings below, and is not rerun without the user's word.) The code: `probe_cert.HALF_GAP = True`; with it `question_weights` returns the half-gap weights and the day no longer finds the order rates, which only phi_R read (off: the first freeze's day); `run_switches` records it as `half_gap`; `weight_parts.py` turns it off for its part-by-part replays. Tests: `ptid/tests/test_half_gap_weights.py` (the formula, a negative gap, nothing else moves the weight, and the same weights as the replayed arm to the last bit), with `test_question_weights.py` pinned to the first freeze's weights (22 passed with the attached-question tests). The standalone: `make_topo.py` folds HALF_GAP = True (topo/'s `question_weights` is the one formula; the order-rate code is trimmed) and drops E15's real-feeder branch of `pool_profiles` (33dd485 imports `runs/feeder_case.py`, which the standalone does not copy; check 2 failed on it); README, alg2.py, algorithms.tex and CORRESPONDENCE.md give HG-W; quick check 5 of 5. Before the tag `freeze-20261206`: the full check (6 and 7) and the full test suite, once the PC's replays end. The server's runs stay on `freeze-20261204` (~/Topo is not moved while they run): phase B, E7 and phase E rows there are the first freeze's day. E12 on the 16 HG-W days (`probing_purchase.py`; figure `figures/e12_probing_day_hgw_x7.png`, the typical day M2p_1, 327 CNY): CNY a day mean / median A 417 / 377, M 348 / 326; order hours 18.6 and 14.1; kWh 178 and 138; the first question closed at hour 2.5 and 1.5 (median); questions closed at the end 2.2 and 4.8.

**Six findings fixed before the second freeze (2026-12-06; the user: "Please address all six findings before the second freeze. Keep the scheduler paused while making and checking these changes"; the design: `FLEX_MODEL.md`, written before the code).** The scheduler (v7, PID 158856) has been paused since 14:28:44 UTC, and nothing new runs in `~/Topo`. Commits 77ef66d, 2d01719, aa72ea3 and cadbe7d.
1. *ATTACH and E7.* `day_replay.py` made the 8-day case (192 h) for every row. So `e4_x5P` and `e4_x3P`, the seed-81 replays of the 5 + 1 and 3 + 1 rows, ran their probing day at hours 168-191, after 7 passive days, from a start built on 5 or 3 days. **They are invalid, and so are E4's seed-81 entries at x = 5 and x = 3 (table in section 4, E4's row).** Phase B's own rows (`e4_x5_s<seed>`) were made by main_cases with `--days 6` and are correct. The replay now takes the case's length from the rung's own `hours` (kept by split_rung since this change) or from `--days`, and refuses a row with neither. With ATTACH on, a start without its `undecided` field is missing data: it is not replayed (until now it ran with no attached line, which reads as "ATTACH inactive"). The 16 seed-81 HG-W replays (`e4b_parts_phalf.jsonl` and the other `weight_parts.py` arms) started from 7 + 1 starts made before ATTACH, so **ATTACH is missing data there, not shown inactive**. `day_replay.py starts` rebuilds each start from exactly the passive hours before its probing day (120 h for 5 + 1). It runs Algorithm 1 as the rung runs it (node_probe2.refit) and saves the tree with its `undecided` lines (an empty list when there are none) and the hours used. It also records each line's fate as a question at the day's start (`probe_cert.ask(status=...)`): asked, held (the climbed tree has it), crossing, duplicate (the same tree as another question) or out of reach (its gap is already at least the margin). Every probing day now logs the same fates in `targets.attached_status`. E7's 24 starts are built from the cases' registered spec (`cases:test:M1,M2s,M2p,M0:91,92:2` and `cases:test:A1,A2s2,A2p,N0:91:2`, the registered budget, arm X240), without reading any E7 row. Running on the server since 15:36 UTC from `~/Topo3` (aa72ea3; rows in `~/runs/G/`): seed 81's 16 starts (from `~/runs/B/e4_x5_s81.jsonl`) first, then E7's 24.
2. *Code consistency.* The R-hat QP's retry with NumericFocus 3 after a NUMERIC status (`builders.r_hat`) came in with E15 (a8664f0). Its tests are `ptid/tests/test_builder_numerics.py` (3): a NUMERIC first solve is solved again with NumericFocus 3, an optimal first solve is never solved again, and NUMERIC twice is still an error. So the builders' trees are unchanged wherever the earlier code did not stop. The standalone was regenerated from cadbe7d (make_topo.py copies `runs/households.py` and folds WORLD = "menus"). Quick checks: 5 of 5. On the server (`~/Topo4`, so that their time-limited solves are not starved on this PC): the full check passes 7 of 7 at cadbe7d (Algorithm 1 as written on the three small feeders; Algorithm 2's smoke day the study's own, 244 CNY without and 234 with the load), and the full test suite passes at 9e967e9 (464 passed, 21 subtests; `ptid/` and the standalone are unchanged between the two). A first suite run failed four M-case data tests because the new checkout lacked the PV series (git tracks only `data_external/pvgis_oviedo_2019/SOURCE.txt`; an M case stops with FileNotFoundError without them, so no row was made on other data); with the three series linked from `~/Topo` they pass.
3. *Reactive power of an order.* Batteries run at unity power factor (the A homes' and the M set's microgrids, as `Case.mg_net` runs them). A deferrable load and its rebound draw Q at the loads' 0.95. One factor per meter (`households.order_tan`) goes to the prediction (`probe.prediction`, min(r_j + x_j tan_i, RB_MAX) per line j and meter i), the simulation (`Simulator.hours`, which now takes quarter-hour changes) and F1's delivery replay (`battery_replay.py`, replay version 3; the report's import-limit gate stays at version 2). Until now every order drew Q at 0.95, batteries included.
4. *The A set's offers* (`ptid/runs/households.py`; FLEX_MODEL.md sections 2-4). Each participant has a home battery (a quarter of them: 3 kW, 6 kWh, half full, idle without orders, export authorised) or a deferrable load (2 kW, 2 kWh either way; at most a quarter of the current demand deferred; half of the deviation returns each hour, as consumption the meter sees). Each hour it bids a discrete menu (four sizes per direction) from its own forecast (the same hour's mean over its past days, and the peak quarter-hour's mean) and its exact state. The price is the flat price times terms for the share of demand deferred and for the state after delivery. A downward offer never exceeds the load there is to reduce; only authorised batteries export. Delivery runs quarter by quarter on the actual load (the deferral share, the fuse, export authorisation, battery power and energy, the load's energy room). The states carry into later hours, so an accepted order changes the later menus. The day budgets with the committed cost and pays as delivered. Hours log the accepted, delivered and short kWh, the rebound, the energy cut at the fuse and the settled CNY; rows log `settled`, `kwh_delivered` and `fuse_cut`. The order MIQP chooses among the offers; an offer outside the voltage band, the transformer or the budget is dropped, not resized. The day's evidence estimates read the offers too. Logged orders now keep 1e-6 kW (0.01 until now), and `probe_cert.rebuild_day` replays a logged day in the world the row ran in (used by `wrong_cert_check.py` and E13's `probed_baselines.py`). The M set keeps each microgrid's battery power at flat prices, with the contracted import per quarter-hour at delivery. `households.WORLD = "flat"` is the first freeze's world, kept for replays of earlier rows; the simulated feeders (`node_study.Feeder`) always run it. Tests: `ptid/tests/test_households.py` (14).
5. *Participation draws.* The A set's participants come from the stream of the case's label (layout and draw) and seed. Until now the stream was (n, seed), so draws 0 and 1 of a layout had their participants at the same meters. Every method and arm on a case (x + 1, its replays, E13's baselines, E14's budgets) sees the same homes, since they depend on the case alone.
6. *The fuse.* The 14.5 kW cap now holds per quarter-hour after the 4% noise (`Case.demand`); until now it capped the hourly value before the noise. Report: `diagnostics/fuse_check.txt` (`data_check.py fuse`), 160 cases. Pre-existing, with the earlier generator in the first 120 / 144 / 192 h: 614 / 752 / 924 quarter-hours above the fuse (68.7 / 81.5 / 99.8 kWh above), in 42 / 42 / 44 cases whose data change. Caused or worsened by probing, over every logged probing day checked (E4 at 7 + 1 and 5 + 1, seeds 81-83; the seed-81 replays; the HG-W replays): 0 quarter-hours. The highest load plus order was 13.6 kW. Cases whose passive data change: seed 81 A2s2_1 and M2s_1; seed 82: 9 cases; seed 83: 6 cases; E7's A2s2_1 and M2s_1 s91. E15's FeederCase inherits `Case.demand`, so its data change where its homes reach the fuse. Tests: `ptid/tests/test_fuse_quarter_hour.py` (3).

What becomes stale: every probing result so far ran in the earlier world (flat offers, 0.95 for every order, the shared participation stream). That covers E4's x + 1 days, E4b, E5's day, E7's 5 + 1, E12-E14 and F1-F4; the server's phase B, E7 and phase E rows are the first freeze's day by construction. Algorithm 1's results (x + 0, the baselines) stand except on the cases above whose passive data change. Before any new probing run: the seed-81 check of the new day (HG-W, ATTACH and the households) from the rebuilt starts, against 6 + 0, with 6 + 0 rerun where the passive data changed (seed 81: A2s2_1, M2s_1).

### Phase C: the confirmation (E7; needs your go-ahead)

Seeds 91-92 with the M set and seed 91 with the A set (24 evaluations, 30 cabinet lines; `main_cases.CONFIRM`):
builders, SB and proposed at 8 + 0; x + 1 at D6's rung(s) against (x + 1) + 0. About 3 server hours at 7 + 1 only (48 jobs,
37 job-hours; the longest split about 2 h), about 5 with all three rungs (about 130 job-hours). Real feeders (stage M) are not in this plan; they run only with your word.

The registration of 2026-11-30 (`main_cases.PREDICTIONS`) predates MAST accuracy and the comparison with (x + 1) + 0,
and its prediction 3 already fails on seed 83 (N0_0's false line). **Registered again 2026-12-04** (F4, before any
confirmation run; `main_cases.PREDICTIONS`, where the old five stay quoted), basic = SB and proposed = X240 with the
default day; prediction 2's rung is fixed at the freeze (D6). The development evidence in brackets:
1. Proposed has higher MAST accuracy than SB (paired one-sided sign test, p < 0.05), and finds more cabinet lines than
   SB (p < 0.05) and than every builder's tree. [seeds 82-83: 24 / 1 / 7, p = 8e-7; cabinet lines 22 / 0 / 10]
2. At the registered rung, x + 1 has higher MAST accuracy than (x + 1) + 0 on the M set (p < 0.05), and on the A set
   it is worse on no more cases than it is better. [seed 81, M: 4 / 0 / 4, 6 / 0 / 2, 8 / 0 / 0 at x = 7, 5, 3]
3. No wrong certificate in any arm, and in the controls (M0, N0) no certified false cabinet line; an uncertified false
   line is reported as the linear model's limit (section 5, item 4). [0 wrong certificates so far]
4. Proposed has the highest MAST accuracy and mean F1 of all methods, and pooled x + 1 is at least as accurate as
   (x + 1) + 0. [seeds 81-83]
5. Proposed finds at least as many cabinet lines as SB in each of M1, M2s and M2p.

**Wrong certificates: the measure, fixed before E7's rows are read** (2026-12-05; the user: "Yes, fix them", after
a code review of the standalone). The rows certify only the true cabinet lines and false lines over half the meters
(`main_cases.one`'s `extra_decided`, `node_probe2.outcome`'s `wrong`), so a wrong certificate on a smaller false
cabinet line could not be seen, while prediction 3 says "a certified line that is not true". So prediction 3 and
every wrong-certificate column are read with `diagnostics/wrong_cert_check.py`: every cabinet line of every
certified tree (a line that holds two or more lines of the tree, `probe_cert.cabinet_lines`, as Algorithm 1's line
17 certifies; Algorithm 1's arms with a certificate, and each rung's start and end trees) whose meters are not a
true line is certified as the method does, on the data the tree was made from (a rung's probing day rebuilt from
its logged orders, to 0.01 kW). Offline; the method, the runs and the rows are unchanged. On the development rows: X240's 48 eight-day trees (`x240_81.jsonl`, `x240_82_83.jsonl`) hold 6 false cabinet
lines (A2p_1 and M2p_0 of seed 83: 13, 20, 33, 21 and 32 of 74 meters; N0_0 of seed 83, a control: 32 of 55), the
5 below half the meters never tested by the rows; none is certified (the standalone's `run_case.false_certified`
gives the same on all 6). The 16 seed-81 7 + 1 rungs of D9's check (`d9_lead_m.jsonl`): 2 false cabinet lines in the start trees
(both over half the meters, so the rows tested them), none in the end trees, none certified. With `--verify` the
rebuilt probing days give the rows' one-meter gaps to 0.01 in all 10 sides compared. So the full count is 0 wrong
certificates on the development rows, as the rows' count; phase B's and E7's rows are counted the same way.

**E7 as queued** (the user, 2026-12-05: "Yes, queue E7", to start right after phase B): `~/runs/e7.sh` (log
`~/runs/C/e7.log`), from `~/Topo` at the tag, waits until phase B has started all 32 groups and then takes the slots
phase B leaves free (30 minus its running groups' workers, read from its log). Exactly the registered commands
(`main_cases.CONFIRM`): the test pool, `--arms SB,X240`, seeds 91-92 with M1, M2s, M2p, M0 and seed 91 with A1,
A2s2, A2p, N0; `run` on the 8 days (`e7_M.jsonl`, `e7_A.jsonl`) and `full --days 6 --splits 1 --no-fair` for the
registered rung, 5 + 1 against 6 + 0 (`e7_M_6d` with `e7_M_x5`, `e7_A_6d` with `e7_A_x5`); rows in `~/runs/C/`.
The test pool has 651 customers, never used in development.

**E7 ran on the first freeze; the user chose HG-W for it before its rows were read (2026-12-06).** All four groups ran from `~/Topo` at `freeze-20261204` (d4131a4, clean; every row records it): e7_A_rung 06:03-08:21, e7_A 06:28-07:06, e7_M 06:51-07:51, e7_M_rung 07:31-11:27 UTC (`~/runs/C/e7.log`). Rows: `e7_M.jsonl` and `e7_A.jsonl` (8 + 0, 16 and 8), `e7_M_6d` and `e7_A_6d` (6 + 0), `e7_M_x5` and `e7_A_x5` (5 + 1, the first freeze's day). The 24 cases (test pool, 2 draws per layout): M, seeds 91 and 92: M1_0, M1_1 (52 meters), M2s_0, M2s_1 (68), M2p_0, M2p_1 (74), M0_0, M0_1 (55, controls); A, seed 91: A1_0, A1_1 (52), A2s2_0, A2s2_1 (68), A2p_0, A2p_1 (74), N0_0, N0_1 (55, controls). No row has been read or copied from the server. The user (about 14:00 UTC): "Yes, E7 on HG-W", then "we need to clarify all the procedure first, including the cases". HG-W changes only the probing day, so only the 24 5 + 1 days are affected; 8 + 0 and 6 + 0 (Algorithm 1, and the baselines) are the second freeze's as they are. The procedure is fixed with the user before any E7 row is read.

**Registration amendment (2026-12-07 UTC, recorded after the tag and before any E7 row is read or copied; the user: "Yes, tag it").** E7 confirms the second freeze on the new data. Nothing below was chosen from an E7 result: no E7 row, old or new, has been read.
- *Method:* `freeze-20261206` (commit 92f038f; tag object 68d498f). Algorithm 1 is unchanged (X240, p_s = 2, the margin m). The probing day is HG-W with ATTACH, in the participants' world of `FLEX_MODEL.md`: household menus in the A set, the microgrids' batteries in the M set, batteries at unity power factor, a deferrable device's order at 0.95, participants drawn per case, so that every method on a case sees the same homes, and the 14.5 kW fuse per quarter-hour. The day-end root swap stays as it ran in stage 1 (accepted on any gain). The user saw the M1_1, A2p_1 and M2p_1 swaps before tagging and chose not to change it.
- *Data:* each meter's power factor is drawn per hour, uniform on 0.90-0.99 (`main_cases.PF_RANGE`, held over the hour's quarter-hours). The same 24 cases as registered (`main_cases.CONFIRM`): test pool (651 customers, never used in development); M1, M2s, M2p, M0 on seeds 91 and 92; A1, A2s2, A2p, N0 on seed 91; 2 draws each.
- *Runs,* all from a checkout at the tag:
  - 8 + 0: `main_cases.py run --loads edp --pool test ... --limits mid --budget 12,2000,30000,20000 --arms SB,X240 --days 8`, which also gives the builders' trees.
  - 6 + 0: the same with `--days 6`.
  - 5 + 1: the start rebuilt from exactly 120 passive hours, with its undecided lines and their fates (`day_replay.py starts cases:test:M1,M2s,M2p,M0:91,92:2 ... --days 6`, and `cases:test:A1,A2s2,A2p,N0:91:2`), then the probing day from that start (`day_replay.py`).
  - These are the stage-1 gate's tools. The pair gives the same day as `full --days 6 --splits 1`'s split (`probe_cert.split_rung`), and also records the start's fates.
  - A job that stops on an error is restarted once with the same command (rows resume by case). A case that fails twice is reported as missing, never replaced.
- *Predictions:* 1-5 unchanged (`main_cases.PREDICTIONS`, quoted above). Prediction 2's rung stays 5 + 1 against 6 + 0, both on the new data.
- *Reading:*
  - MAST accuracy first: `ladder_accuracy.py` on the 5 + 1 rows with `--passive` on the 6 + 0 rows, case by case, paired one-sided sign tests. Then right paths, F1, extra lines and certificates.
  - Prediction 3 uses `diagnostics/wrong_cert_check.py`, as fixed on 2026-12-05.
  - The fuse is reported apart: quarter-hours above 14.5 kW before probing, any caused or worsened by probing, and kWh cut (`data_check.py fuse`). It is a check, not a prediction.
  - Baselines (SB, the best builder) are reported beside every x + 0.
- *The first freeze's E7 rows* (`~/runs/C/e7_*.jsonl`: 0.95 data; their 5 + 1 days ran the first freeze's day) stay unread until the main E7 is read and reported. Then their 8 + 0 and 6 + 0 are read as the labelled 0.95 sensitivity, and their 5 + 1 as the first freeze's day on that data. They are never the confirmation.
- *Disclosed:* the second freeze was chosen on development seeds 81-83, and its gate (stage 1) was read on seed 81 before this amendment. E7's M set still tests identification under fixed hourly offers, as recorded below (each microgrid's battery power, flat prices; F1's replay checks the charge), now with the orders at unity power factor and the import limit per quarter-hour.

**What E7's M set tests (recorded 2026-12-05 18:05 UTC, before any E7 group has started or any E7 row exists; the user: "Before inspecting the confirmation outcomes, record that the frozen M experiment tests topology identification under fixed hourly flexibility offers").** The frozen M experiment tests topology identification under fixed hourly flexibility offers: every microgrid offers its battery's power, both ways, at every probing hour, at flat prices (`node_probe.participants`, `probe.ProbeSettings`), and the simulator adds each accepted order to the meter's net power with no battery state of charge. Physical delivery of those orders by the underlying batteries requires a separate state-of-charge replay (phase F, F1). The development audit (note (e) of the 5 + 1 checks, `diagnostics/battery_energy_check.py`, the 5 + 1 rows of seeds 81-83) found 10 ordered microgrid meter-days, across six feeder-days, whose cumulative order swing exceeded 101% of battery capacity. Five of those six feeder-days (M2s_0 s81, M2p_1 s81, M1_0 s81, M0_0 s82, M2p_1 s83) are among the 16 M cases where 5 + 1 improved on 6 + 0. That overlap warrants a replay; it does not establish that the accuracy gains depended on infeasible orders. The 48 meter-days (of 211) with a swing above half capacity are reported as high-swing cases. The strongest individual case, meter 50 of M2p_1 s81 (a 55.2 kWh swing against a 23.9 kWh battery, in 10 order hours), cannot be delivered by its battery alone under the present ideal-battery assumptions (no losses, full power both ways). E7 runs as preregistered, A and M, unchanged; its M results are read as identification under fixed hourly offers. (The A set's offers are fixed too: 3 kW both ways at a participating home in every hour, with no device model.)

**E7 result (2026-12-07 06:30 UTC; the second freeze, `freeze-20261206` at 92f038f, every x + 0 row records it clean; rows and tables in `phaseH/`).** Read as the registration amendment says, MAST accuracy first, on all 24 cases (no case missing, no crossing tree). **All five predictions hold.**
- *8 + 0* (`e7_8d_arms.txt`, `arm_compare.py --builders`): MAST accuracy X240 98.7% (A 99.0%, M 98.5%), SB 59.0% (57.4%, 59.8%), the best builder per case chosen with the truth 15.5%, each builder 10.3-14.7%. Right paths X240 91.0%, SB 39.8%. Cabinet lines found / certified X240 26 / 13 of 30, SB 0, no builder more than 2. Mean F1 X240 0.980, SB 0.948, the builders at most 0.475.
- *Prediction 1:* X240 against SB per case, MAST accuracy 18 better / 0 worse / 6 equal (p = 3.8e-6), cabinet lines 17 / 0 / 7 (p = 7.6e-6); X240's 26 cabinet lines against at most 2 for every builder.
- *Prediction 2* (`ladder_accuracy.py` on the 5 + 1 rows, `--passive` the 6 + 0 rows, `--days 6`; `e7_ladder.txt`): M 10 better / 0 worse / 6 equal (p = 0.00098); A 1 / 0 / 7. MAST accuracy 6 + 0 -> 5 + 1: M 90.3% -> 98.6%, A 98.8% -> 99.0%; right paths M 65.6% -> 90.7%, A 83.7% -> 90.0%; certified cabinet lines M 0 -> 5 of 20, A 5 -> 6 of 10.
- *Prediction 3* (`wrong_cert_check.py`, `e7_wrong.log`): every false cabinet line of every certified tree checked, 32 (5 + 1 starts 12, day ends 5, 6 + 0 11, 8 + 0 4), none certified; the controls hold no false cabinet line.
- *Prediction 4:* X240 has the highest MAST accuracy and mean F1 in both sets; pooled, 5 + 1 is above 6 + 0 (prediction 2's numbers).
- *Prediction 5:* cabinet lines found, X240 / SB: M1 4 / 0 (of 4), M2s 8 / 0 (of 8), M2p 6 / 0 (of 8).
- *Baselines beside 6 + 0* (`e7_6d_arms.txt`): SB 52.5%, the best builder by the truth 15.7%, X240 93.1%.
- *Fuse* (`e7_fuse.txt`, a check): on the data the runs use, no quarter-hour above 14.5 kW before probing (M's PCCs too), none caused or worsened by probing, 0 kWh cut; the highest load plus order 13.3 kW. (With the earlier generator, 2 quarter-hours were above in the first 120 hours, in A2s2_1 and M2s_1 s91; not the runs' data.)
- *Aims* (`attention_check.py`, `e7_aims.txt`): questions settled right / wrong M 77 / 2, A 26 / 0; no hour with a false leader; laterals added true / false M 24 / 0, A 1 / 0; realised / predicted evidence M 0.18, A 1.09; 594 and 718 CNY a day. The 16 M days delivered every kWh accepted (fixed offers); F1's replay of their batteries' charge runs in phase H.
- *For context, not registered:* M's 5 + 1 (98.6%) equals its 8 + 0 (98.5%).
- *Disclosed:* two reading tools changed after the tag: `arm_compare.py --builders` (written and checked on stage 1's rows before any E7 row was read; 25e659a) and `attention_check.py`'s "undecided" question kind (added after the 5 + 1 rows were read, when E7's M1_0 s92 first held one; stage 1's table unchanged; 26c88c8). The wrong-certificate check ran at 06:04-06:24 UTC, after phase H's queue restart. The first freeze's E7 rows (`~/runs/C`) are still unread; they are next, as the 0.95 sensitivity. Found after this report: E7's groups may have run while more workers were declared than slots, and their limits are wall-clock (phase H, *Exposure*); E7 is run once more within the slots as a reproducibility check (`e7r_*`, phase H, *E7 rerun*).

**E7 error census (2026-12-07 08:32 UTC; the user: "Investigate the current remain error in the proposed method, what makes our method not to achieve 100%?").** Offline and after E7's report: the method, its rows and E7's result are unchanged, and nothing here may tune the frozen method. `diagnostics/error_census.py` scores every E7 tree of X240 that is not exactly right (8 + 0, 6 + 0, the 5-day start and the 5 + 1 end; 96 trees) on the data it was made from, against the true tree. It gives dH = H(found) − H(truth), the same dH on readings without the meters' noise and on ideal meters, and for each missing true line its own evidence e(L) = H(truth − L) − H(truth). Rows `phaseH/e7_error_census.jsonl`, table `phaseH/e7_error_census.txt`. 56 trees have an error; 239 meters must be deleted (MAST) over all four depths.
- *Never the model, never the gains.* On readings without noise and on ideal readings, the truth wins in all 56 trees, and every missing line has positive evidence. The linearised hourly model and the meter gains cause no error. The noise (0.05 % V, 0.5 % P and Q) causes them, together with the decision margin and, with fewer days, the search.
- *The weak lines.* The 117 missing lines are 52 distinct lines. 27 of them have e(L) < m = 4.6 in some tree, and all 27 are laterals or sub-laterals of 3 homes (24) or 4 homes (3), cable r 0.031-0.05 Ω. The other 25 (15 cabinet lines, 10 laterals) have e(L) ≥ m wherever missing, but in 45 of their 49 missing instances adding the line alone to the found tree does not help (g(L) ≤ 0, or the line crosses the found tree). They go missing with a weak line or a misplaced home and come back with it. One more pattern: in A2p and M2p (s91), a single home (28; 61) sits on the wrong side of a 0.0025 Ω cabinet cable. In A2p the true placement loses on the data by 0.1-2.3 (6 + 0, 8 + 0, the start) and wins by only 0.6-1.8 after the probing day, below m.
- *By depth, meters to delete (trees): dH ≤ 0 (the data prefer the found tree: no search or margin recovers the truth) / 0 < dH < m (the truth wins by less than the margin) / dH ≥ m (search).* 8 + 0: 11 (6) / 7 (5) / 2 (1), 20 meters of 1 494. The one dH ≥ m tree is M0_1 s91 at +4.7, its line dropped by the decided step at the margin's edge. 5 + 1 end: 9 (4) / 10 (6) / 0, 19 meters. 6 + 0: 16 (6) / 34 (7) / 53 (4), 103 meters. 5-day start: 65 (11) / 12 (2) / 20 (4), 97 meters. So at the depths reported (8 + 0 and 5 + 1), every remaining error is noise or within the margin, about half each, and none is a search failure beyond the margin. Search failures beyond the margin appear only with less data (M 6 + 0 and M and A starts). They are the largest losses (M2p_1 s92 26 meters, M2p_0 s92 13, M0_1 s91 9 at 6 + 0), and the four M 6 + 0 ones all had node MIQPs stopped at their time limit (1, 2, 6 and 9). The E7 rerun within the slots (`e7r_*`) will show whether they were contention.
- *Twins.* Three of the four A cases with an error fail on the same line as their M twin (same network, customers and noise): A2p_0/1 and M2p_0/1 (cabinet line 22 with home 28), A2s2_1 and M2s_1 (the 3-home sub-lateral at meter 33), N0_1 and M0_1 (the 3-home lateral at meters 28-29). The weak lines belong to the network, its loads and the noise, not to the kind of meter.
- *Days and the probing day.* From 6 + 0 to 8 + 0 the weak lines' evidence mostly rises (N0_1 +0.6 → +4.5, M0_1 s91 +0.8 → +4.7, M2s_1 s92 +2.6 → +4.2, A2s2_1 −0.7 → +1.9). Four stay negative (M1_0 s92 −3.8, M2s_0 s92 −2.8, M2p_0 s92 −5.2, M2s_1 s91 −1.7). M loses 97 meters at 6 + 0 and 15 at 8 + 0, against 90 at the start and 14 after the probing day: in M one probing day does what two passive days do. Of the ten lines with negative evidence at the start, the day recovered four, lifted two above zero but not to m (M0_1 s92 +3.5, N0_1 +4.6), and left four negative though higher (M2s_1 s91 −5.2, M2s_0 s92 −3.3, M2p_1 s91 −1.7, A2s2_1 −0.8). In A the day changes little (start 7 meters, end 5; 6 + 0 6, 8 + 0 5): A's errors are the twins' lines above.

**E7 search check, the full record behind "Why the search stops short" above (2026-12-07 15:45 UTC; the user: "Why there is "Search failure", check if our proposed method lack the comprehensiveness of searching?").** Offline, on the 21 trees the census put in "search"; the method, its rows and E7's result are unchanged, and nothing here may tune the frozen method. `diagnostics/search_check.py` tests each delivered tree on the model it was made from (table `phaseH/e7_search_check.txt`, rows `phaseH/e7_search_check*.jsonl`). `diagnostics/end_steps_trace.py` replays the proposed arm on four 6 + 0 cases and records the tree after every pass and end step (`phaseH/e7_end_steps_trace.txt`).
- *The benchmark is a perfect search:* the truth after the decided step, which is what an exact search followed by the method's own decided step would deliver. 8 of the 21 trees are exactly that tree. The truth scores better there only through lines that are each below m (M0_1 s91 6 + 0: +9.8, from four 3-home lines). Against the benchmark the search loses 76 meters: 1 at 8 + 0, 2 at 5 + 1, 60 at 6 + 0 and 13 at the 5-day starts.
- *Not the time limit.* At 960 s per node MIQP (4 × X240's), line generation at the 21 delivered trees finds no line that gains m. The best gain is 4.5, from weak true 3-home lines that the decided step drops again, and 2 of the 21 scans had a solve at the limit.
- *What would recover the 76 meters.*
  - (a) The one-line swap, if it ran once more after the end steps: 7 meters (M2s_0 s91 6 + 0: 3; M2p_0 s92 6 + 0: 2; A2p_0 and A2p_1 5 + 1 end: 1 each). It pays both on the delivered tree and on the tree before prune and the decided step. The replay of M2p_0 s92 shows why it never runs: the passes stop with no swap paying; the root swap and polish then move two lines by one meter each, which opens the swaps; and no pass follows the end steps.
  - (b) The pair swap (dropped in E3): 2 meters. At M2s_0 s91's start it replaces the wrong 37-meter line with the true 36- and 3-meter lines, +10.1.
  - (c) The wide-node price: 5 meters (the N0_1 and M0_1 s91 starts). A true line that gains 5.4 on its own, at a node with many children, does not pay the extra 0.5 ln(2^c − c − 2).
  - (d) Traps, 56 meters: no one- or two-line move leaves the tree, but the tree MIQP over the delivered and the true lines finds the truth. M2p_1 s92 6 + 0: 26; M2p_1 s91 6 + 0: 19; M2p_0 s92 6 + 0: 7 more; M1_1 s92 6 + 0: 3; M2p_1 s92 8 + 0: 1.
    - In M2p the two side-by-side cabinet lines (cabinet cable 0.0025 Ω) are replaced by one compromise line across both, as in E3's open question 1. The replays show the first pass's line generation building it (M2p_1 s91: 49 meters; M2p_1 s92: 54, swapped down to 51) and every later step keeping it.
    - The truth scores 2.5 better at M2p_1 s91 and 11.8 better at M2p_1 s92. On 8 days M2p_1 s91 is exact and M2p_1 s92 loses 1 meter.
  - (e) Within the margin, 6 meters (the M1_1 s91 and s92 starts): the best tree over the delivered and true lines scores better than the truth too.
- *Run-dependence.* M2s_0 s91 6 + 0, replayed on this PC, ends its passes at the true tree: 0 meters, then 2 after the decided step, which is the benchmark. E7's row on the server ended with a wrong 33-meter line (5 meters) and one node MIQP at its 240 s limit. M2p_0 s92, M2p_1 s91 and M2p_1 s92 replay to the row's tree exactly. The E7 rerun within the slots (`e7r_*`) will show how much of E7's search loss depends on the run.
- *Answer.* The search changes one line at a time (add, remove, or swap at the line's own node), so it stops where the improvement needs several lines changed together. 56 of the 76 meters are such traps, almost all M2p (two cabinets side by side) at 6 days, as E3 found. They nearly vanish with 8 days or one probing day: 1 trap meter at 8 + 0 and none at 5 + 1. Two smaller gaps:
  - no swap after the end steps (7 meters, 2 of them at 5 + 1);
  - one case that depends on the run.
  Possible changes, not adopted, and to be tested only on the development seeds and never on E7's cases:
  - a swap pass, or a whole pass, after the end steps;
  - an exact selection (the tree MIQP) over a pool that also holds lines crossing the current tree, for example each wide node's best one or two lines with the line above them removed.

**Why the search stops short (2026-12-07; the user: "Why there is "Search failure", check if our proposed method lack the comprehensiveness of searching?").** Offline, on the census's 21 "search" trees. Nothing here may tune the frozen method. `diagnostics/search_check.py` (rows `phaseH/e7_search_check*.jsonl`) and `diagnostics/end_steps_trace.py` (step-by-step replays, `phaseH/e7_end_steps_trace.jsonl`).
- *Benchmark: the truth after the decided step*, which is what a perfect search would deliver. In 8 of the 21 the found tree equals it: those are margin, not search. The search loses 76 meters against this benchmark: 8 + 0 1, 5 + 1 2, 6 + 0 60, 5-day starts 13.
- *Not the time limit.* Line generation at the found trees with 960 s per node MIQP (4 × 240) finds no line gaining m or more (best +4.5, weak true 3-home lines that the decided step drops); 2 solves of the 21 scans stopped at 960 s.
- *The method's own one-line swap, never run after the end steps* (7 meters: M2s_0 s91 6 + 0 3, M2p_0 s92 6 + 0 2, A2p_0 and A2p_1 5 + 1 end 1 each, i.e. 2 of the 3 meters lost at 8 + 0 and 5 + 1). The same swaps pay on the tree before prune and the decided step. M2p_0 s92's replay (equal to the row): the passes stop with a 35-meter line across both side-by-side cabinets, and the end steps' polish then moves two meters, after which the swap to the true 31-meter cabinet line pays +5.5. No pass follows the end steps.
- *Side-by-side cabinet traps* (open question 1, E3): M2p_1 s92 (26 meters) and s91 (19) at 6 + 0, M2p_0 s92's rest (7), M1_1 s92 6 + 0 (3), M2p_1 s92 8 + 0 (1). Both cabinet lines are missing and a compromise line (49 or 51 meters) stands across them. No line addition, one-line swap or pair swap at 960 s improves it, but the tree MIQP over the found and the true lines returns the truth. The replays of both M2p_1 cases equal their rows: the trap is in the moves, not in the run.
- *Run-dependent:* M2s_0 s91 6 + 0, replayed on the PC, reaches the exact truth at the passes' end (2 meters after the decided step against E7's 5). E7's server run, with one node MIQP at its limit, did not. The E7 rerun (`e7r_*`) checks this kind.
- *Also:* the pair swap (dropped in E3) fixes M2s_0 s91's start (2 meters). The wide-node price keeps out a true line worth +5.4 at two starts (5 meters). At two M1_1 starts the best tree over the found and true lines beats the truth (6 meters, within noise).
- So the search is one line at a time and lacks a move that changes several lines at once. It costs meters only with fewer days (6 + 0, starts), mostly in M2p. Candidates for later, each a new proposal on seed 81 first and only with the user's word: a swap pass after the end steps; an exact re-selection over a pool holding lines that cross the current tree.

**End strategies, a development test (2026-12-07; the user: "check the two strategies respectively, and if plain swap pass has no effect, maybe we should drop it").** The two candidates above, each tested alone, on development seed 81 first (seeds 82-83 after), never on E7's cases. Neither is adopted; the method code and the frozen rows are unchanged. `diagnostics/end_strategies.py`; rows `phaseH/es_s81.jsonl` (server group `es_s81` of `phaseH5.sh`, run from `~/Topo5` at the branch head, whose method code equals the tag's).
- *SW, the plain swap pass after the end steps.* The passes' own swaps (`identify.swaps`: each line, largest first, swapped for the best union at its parent, pass after pass until none pays) on the delivered tree; when a swap is made, the end steps again (root swap and one-meter polish, prune, the decided step), then the swaps again, at most 3 rounds.
- *RS, an exact re-selection over a pool with crossing lines.* The candidates: the delivered tree; its pruned and undecided lines; the vote pool (the builders' lines with 3 or more votes, on the same data); the lines the passes added or swapped in (recorded in the x + 0 rows); and every line's drop-one lines: for each line L of 4 or more meters whose parent (L out) has 4 or more children, the best one or two sibling lines at that parent (`search.node_miqp_multi` started from L, as the pair swap does), which may cross L. The tree MIQP over all candidates, warm from the delivered tree (`identify.solve`, 900 s); when its tree differs, the passes from it until one changes nothing, then the end steps. The row records how many candidates cross the delivered tree and how many the selection kept.
- *Applied to the delivered trees.* Both start from the tree X240 delivered in the rows (8 + 0 `~/runs/H/d_8d_s81`, 6 + 0 `~/runs/G2/g1_6d_s81`, the 5 + 1 end trees of `~/runs/G2/g1_x5_s81`), on the same data and with X240's settings (240 s per node MIQP), so a change is the strategy's alone, not Algorithm 1's run-to-run spread. The probing day is not replayed: a 5 + 1 end tree is changed after its day, from the same start.
- *Decision rule, set before the run.* MAST accuracy first, case by case against the delivered tree; then the wrong and missing lines, and the meters lost against the truth after the decided step (the benchmark of the search check). A strategy that changes no tree's MAST on seed 81 is dropped (the user's rule for SW). One that gains meters and loses none goes on to seeds 82-83. One that loses meters on any case is reported and goes no further without the user's word.
- *EP, added after the branch audit below (before any EP row):* whole passes after the end steps (`identify.passes`: line generation and the selection, the swaps, until a pass changes nothing), then the end steps again, at most 3 rounds. SW is its swaps alone. Same decision rule. The test runs EP, SW and RS on seed 81's 13 imperfect x + 0 trees first (rows `phaseH/es_s81_imp.jsonl`; `ONLY` lists them), then the exact ones for losses.

**Branch audit: why some true branches are never found (2026-12-07; the user: "You should first investigate why some branches have not been searched, the cabinet lines, the terminal lines, consider it", then "Think twice, and give me a comprehensive report then test").** The full report is `phaseH/branch_audit.md`; tables `phaseH/branch_audit.txt`. Offline, on the proposed arm's delivered trees (E7 and seeds 81-83; 6 + 0, 8 + 0, 5-day start, 5 + 1 end); nothing here may tune the frozen method. Each missing true line is judged by the method's own end steps (prune with the wide-node price, the decided step with m): open lines by X + L, lines with a false line in the way by the joint move (those false lines out, the missing true lines that meet them in). `diagnostics/branch_audit.py`, `false_origin.py`, `near_copy_check.py`.
- *Meters lost, by the worst class of the tree's missing lines (search: a tree better by m or more under the method's own rules exists; margin: better by less than m; else data or price):* E7 5-day start 97 = search 6 + margin 31 + data 60; E7 5 + 1 end 19 = 0 + 0 + 19; E7 6 + 0 103 = 51 (4 trees) + 25 + 27; E7 8 + 0 20 = 0 + 1 + 19; seeds 81-83 5-day start 171 = 58 (7 trees) + 10 + 103; 5 + 1 end 18 = 0 + 3 + 15; 6 + 0 71 = 0 + 15 + 56; 8 + 0 45 = 28 (M2p_1 s81) + 0 + 17. **After one probing day no tree has a search failure**; they sit in the trees from passive data alone.
- *Cabinet lines (76 missing, all trees):* all have 0 builder votes; most are crossed or held by a false line. The side-by-side cabinet trap is 114 of the 143 search meters: the root's one-line generation builds a compromise across both cabinets, after which neither can be generated, and the two-line node MIQP at the root's 20-25 children does not converge. Then merges (a false line across two true siblings, 17 meters), a true line with one home of a sibling (7) and the end steps' openings (5).
- *Terminal lines (75 missing at x + 0):* 54 are open and rejected by the method's rules on the data (no gain 22, below m 21, the wide-node price 11); 34 were in the vote pool. The search failures among them are inside traps or merges. The probing day recovers most: E7 31 at the 5-day start and 8 after the day, seeds 81-83 57 and 5.
- *Ranked changes (a new version if adopted):* EP; SW (a subset of EP); RS (its two-line drop-one proposals split merges); a two-line proposal at the root that works (diverse exact single lines with Hamming balls around the compromise excluded, or a longer two-line solve with more threads). Not proposed: a lower price or m; greedy moves. Tests on seed 81: T1 (EP, SW, RS on the 13 imperfect x + 0 trees, PC, `phaseH/es_s81_imp.jsonl`), T1b (the same on the start and end trees, server `~/runs/H/es_s81_rung.jsonl`; `end_strategies.py` takes `start` trees since 2026-12-07), T2 (`diagnostics/root_pair_probe.py` on M2p_1 s81 at 8 + 0 and 6 + 0, server `~/runs/H/t2_root_pair.jsonl`).
- *T2 and T3 on M2p_1 s81 (2026-12-07, development only):* at 8 + 0 the 51-meter root line is a compromise across the 22- and 31-meter cabinet lines; with it out, both are unions of the root's 25 children and the pair lowers H by 28.9, while the 31 alone raises it by 5.9 and the 22 alone by 12.4, so only the pair pays: a **search failure**. At 6 + 0 the true pair raises H by 2.7: the data prefer the compromise (the 960 s pair solve proves it optimal), a data limit. T2 (`diagnostics/root_pair_probe.py`, rows `phaseH/t2_root_pair.jsonl`): the free two-line node MIQP (240 s and 960 s on 4 threads) returns the compromise; the diverse single lines (d = 2, 3) are all false; the exact selection over them and the vote pool changes nothing after the end steps. T3 (`diagnostics/root_split_probe.py`, the **split proposal**: the two-line node MIQP with both lines used and their union within d children of the compromise; d = 2, 3, 4 at 240 s, 1 thread; rows `phaseH/t3_split.jsonl`): no tree changed on the 13 imperfect seed-81 x + 0 trees, so no harm, but it missed the 8 + 0 pair, which lies at d = 2. A check: the split MIQP's objective agrees with H (the true pair fixed: optimal in 2 s; started from it: kept), so the miss is the solver's time; no builder tree holds a line within 6 meters of either cabinet line and voltage-correlation splits are 16-18 children off, so neither gives a warm start. **T3b** (d = 2, 960 s, 4 threads, no start; `phaseH/t3b_split.jsonl`): a pair lowering H by 28.3 (the true 22 and a false 30), applied, then the frozen passes (which made the 30 the true 31) and end steps: **MAST 46 -> 69 of 74**, wrong [51] -> none, missing [3, 4, 22, 31] -> [3, 4]. Next: SP (the split proposal in `end_strategies.py`, d = 2, 960 s, 4 threads) on the other 12 imperfect seed-81 x + 0 trees and the 3 seed-81 starts with search failures (server `~/runs/H/es_s81_sp.jsonl`), then the perfect trees for losses, then seeds 82-83. A new version if adopted.
- *Seed 81 results (2026-12-07; rows `phaseH/es_s81_imp.jsonl` for T1, `phaseH/es_s81_sp.jsonl` for SP, `phaseH/t2_root_pair.jsonl` for T2):* on the 13 imperfect x + 0 trees EP and RS change nothing and SW loses one meter (M1_1 6 + 0: the true 37 swapped for a false 36, a gain of 0.24 in H): **SW is dropped** (a loss, no gain; the user: drop it if the swap pass has no effect). **T2 is dropped** (no tree's MAST changed). SP (d = 2, 960 s, 4 threads) on the other 12 imperfect x + 0 trees and the 3 seed-81 starts with search failures: no tree worse; **M2p_1 start 48 -> 66** (benchmark 71; a pair of two false lines lowering H by 10.8, then the passes), with M2p_1 8 + 0 46 -> 69 (T3b). On the start trees (T1b, in progress) RS fixes A2s2_0 (66 -> 68, perfect) and EP fixes M2s_0's 5 + 1 end (67 -> 68); none worse so far. By the decision rule SP, RS and EP go on: seeds 82-83's 45 imperfect x + 0 and start trees (server `~/runs/H/es_8283.jsonl`), and the 19 perfect seed-81 x + 0 trees for losses (PC).
- *Seeds 82-83, the day-end trees and the split question (2026-12-08; rows `phaseH/es_8283.jsonl`, `es_8283_end.jsonl`, `es_81_end.jsonl`, `es_s81_rung.jsonl`, `es_s81_perfect.jsonl`, `split_question_s81*.jsonl`; development only, nothing adopted):*
  - **Seeds 82-83, the 45 imperfect x + 0 and start trees:** SP 1 gain (A2p_1 s82 start 57 -> 74, perfect), no loss. RS 4 gains (+22 meters), 2 losses (-6: A2p_1 s83 and M2p_1 s83 starts, which already score below the truth, H - H(truth after the decided step) -5.3 and -3.5: data limits). EP 3 gains (+19), 3 losses (-7: the same two starts, and M0_0 s82, a swap that leaves H at +11.2). No 6 + 0 or 8 + 0 tree changed under any strategy. The 19 perfect seed-81 x + 0 trees: none changed.
  - **The day-end trees** (5 + 1 end, what probing delivers; 48 on seeds 81-83, 8 imperfect): RS 4 gains (+9: M2s_0 s81 67 -> 68, A1_0 s82 49 -> 52, A2p_1 s83 67 -> 71, M2p_0 s83 73 -> 74), EP 3 (+6: the last two and M2s_0 s81), SW 1 (M2s_0 s81, seed 81 only), SP none; **no loss, and none of the 40 perfect day-end trees changed.** Every loss of this test sits on a 5-day passive start; after the probing day a lower H was a better tree every time.
  - **Why the day ends miss what the strategies find: the margin, not the search.** On M2s_0 s81 the question toward the truth ("L23 meter 53", +1 MAST) was open all 24 hours and its gap fell from +0.12 to -3.78 (the truth ahead), but the leader changes only by m = 4.6; the day ordered meter 53 in 15 hours, at 0.09-0.27 expected evidence per hour (a home between two similar parallel lines looks alike from both). EP and SW take any gain in H, so they take it; the same rule, on 5-day starts, made RS's and EP's losses.
  - **After a probing day the start gains are mostly redundant:** the frozen day reaches the truth by itself on A2p_1 s82, M2p_1 s82, M2p_1 s81, M2p_1 s83, M0_0 s83 and A2s2_0 s81; the one exception is A1_0 s82 (day end 49 of 52; RS on the day-end tree 52).
  - **The split pair as a probing question** (`diagnostics/split_question_replay.py`: every `ask` also gets the rival "split", the leader with its largest root line replaced by the split proposal's pair, d = 2, 960 s, 4 threads; kept and answered like any question; the frozen `probe_cert` unchanged, patched in the replay only): all 16 seed-81 rungs (server) end at the frozen day's MAST; a second run of M2p_1 (PC) ended at 73 (missing the 31): the time-limited split returned 25 + 26 (true 22 + 31) leading the start by 13.9, so it became the leader at hour 0 unasked, and one-edit questions do not leave a wrong pair; the server's run got 20 + 32 and recovered. Controls (split off; the 6 cabinet rungs) reproduce the frozen end trees, cost within about 60 CNY. Every split question the days kept pointed away from the truth (-4 or -5 MAST). **Not adopted, not run on seeds 82-83** (no gain on seed 81, one run-dependent loss).
  - **A reading trap, corrected:** a day row's hourly `lead` is "T" after every rebuild (the new leader is renamed); leader changes are `targets["asks"]`. On the 15 cabinet rungs of seeds 81-83 the leader changed 1-4 times on 11, and chains of one-edit questions reached every missing cabinet line during the hours on 4 (M2p_1 s82, M1_1 s82, A2p_0 s83, M2p_1 s83).
  - **For a new version (the user's decision):** SP for the cabinet trap on passive trees (M2p_1 s81 8 + 0 46 -> 69; no tree worse in 100+ trees), and EP and RS after the probing day's end steps (day ends: +9, no loss in 48). A new freeze and new test seeds (93-94).
- *An analytic review of the search (2026-12-08; the user: "I think it is too heuristic, you should give me an analytic report about the drawbacks of searching strategies, and any ideas"):* `phaseH/search_analysis.md`. The problem stated exactly (NP-hard tree-structured best-subset regression; every certificate relative to a pool or a neighbourhood), the steps as neighbourhoods (pricing reaches every compatible line and no crossing one), eight drawbacks with their mechanisms, and seven ideas (I1-I7) with tests. One measurement, `diagnostics/trap_check.py` on M2p_1 s81 (development only): with the cabinet flows correlated 0.60, the union of the 22 and 31 is the best single line at 8 days (24.4 vs 17.6, 17.3), the true pair beats it by 28.3 and pays 17.7 more than the two lines apart (the whitening makes them complementary); the nested way out pays at every step, so the delivered trap needs the compromise to cross a true line. Nothing adopted; the user decides.
- *Why the strategy falls short: the analysis experiments, and the cheap fixes first (2026-12-08; the user: "Cheap fixes first", "Keep doing experiments, and keep the idea of comprehensive analysis ... to have a clear grasp of the reason why our strategy not performance that ideally", and "polish the theory of Posterior over trees"; development seeds only, seed 81 first; nothing here changes the frozen method).* One list; each item names the cause it tests. Terms: *run A* = the frozen X240 rows already on disk; *census* = every Gurobi solve with binaries written out with its gap in H units (`diagnostics/solver_census.py`, patched at run time, the tag's code in `~/Topo4` untouched); *deterministic* = every time limit replaced by a Gurobi work limit (work units, which do not depend on timing or machine load), the tree MIQP's clock counting work, and each start's first local-search pass run to convergence.
  - **CF1, solver census and run-to-run spread (cause: time-limited solves; I4 a).** X240 on seed 81 at 6 + 0, rerun twice on the same machine (B1, B2; `~/runs/H/cf/`), the census on. Reads: the share of node and tree MIQPs stopped by their limit and their gaps in H units (above m: unproved); how many of the 16 trees differ between B1 and B2 and from run A, and by how much MAST. **Result (server, 2026-12-08):** 635 MIQPs per run, the objective 0.99-1.12 crit units (median 1.007), so a relative gap times N/2 is its size in H units. Proved solves end within 0.54 H of their bound. Node MIQPs with 10-14 children: 333, none stopped; 15-19 children: 254, 8-9 stopped (3-4%), 13 H from their bound (median; up to 23); 20 or more: 15, 7 stopped (47%), 76-78 H (median; up to 399 at M2p_1's 27-child root); every stopped solve but one (2.2 H) above m, so unproved. The tree MIQPs all prove. Stopped solves come from line generation (best_addition, 11-12 per run), the node labels (2) and the swaps (2). **Yet A, B1 and B2 deliver the same tree on all 16 cases** (24 meters lost each; `diagnostics/cf_compare.py`; the census read by `diagnostics/solver_census_summary.py`): on one machine the time-limited answers repeat, so they are not a source of spread here. The 25 + 26 against 20 + 32 split (two machines, 4 threads) stays the one case of spread seen. The stopped solves sit in 9 cases, 6 of them imperfect; M1_0 (4 meters lost) has none, and A2p_1, M0_1 and N0_0 are perfect with them. *Extended to seeds 82-83 (2026-12-08, cores free on the server):* one census rerun each (`cfB8283.sh`; B1 s82, B1 s83; 32 cases) against the frozen rows `~/runs/H/d_6d_s82.jsonl`, `d_6d_s83.jsonl` (run A). Reads as above. **Result:** seed 82, the same tree on 16 of 16 (18 meters lost each; 4 solves stopped, 25-54 H from their bound); seed 83, 15 of 16 (10 stopped, up to 237 H). **The one case that differs is M2p_0 s83: run A lost 7 meters, the rerun 2.** Its three root solves (24, 25, 26 children) stop at 240 s in both runs, 85-183 H from their bound, and return different incumbents: a 37-meter line in A, a 32-meter line in the rerun (true lines 31 and 22). So time-limited root solves do make a wide case run-dependent: 1 of the 48 cases, worth 5 meters. Over 96 case reruns (seed 81: B1, B2, D1, D2; seeds 82-83: one each), this is the only tree that differed.
  - **CF1b, do the stopped solves change the trees? (cause: the same; I4 a).** The existing arm XC (E3's reference: up to 3600 s per node MIQP and flip test; Gurobi stops when it proves, so the hour binds only at hard nodes), census on, seed 81 at 6 + 0, the six layouts whose X240 runs had a node MIQP stopped by its limit in CF1 (A2p, M0, M1, M2p, M2s, N0; 12 cases; `~/runs/H/cf/cfC.sh`, launched when B1 and B2 end). Reads: case by case, the XC tree against run A's (MAST first), and the XC census's gaps (which wide solves still do not prove in an hour). E3 already found X240 = XC on the 6 side-by-side cases at 8 + 0 where both ran. *Extended (2026-12-08):* XC on M2p s83 at 6 + 0 (`cfC83.sh`; M2p_0 and M2p_1 s83), the layout of the one case whose rerun differed from run A in CF1. Reads: whether proving its root solves gives A's tree, the rerun's, or another. **Result (2026-12-08):** seed 81: all 12 XC trees equal run A's (23 meters lost in both); 432 of 434 solves prove, and the 2 that stop at 3600 s are M2p_1 s81's 20+-child solves (26-37 H from their bound), whose tree still equals A's (7 lost). M2p_0 s83: XC delivers 2 meters lost, the CF1 rerun's tree, against run A's 7; one of its root solves still stops at 3600 s (50 H). So run A's 7 on M2p_0 s83 came from a time-limited root solve (HA1c: dP +6.0). But M2p_1 s83 with XC loses 8 meters against 4 in run A and in the CF1 rerun: 2 of its root solves stop at 3600 s (up to 53 H), and XC's tree holds an 18-meter line where the true cabinet has 22 (the line its 5 + 0 tree holds, which the data preferred there by 8.7 in P). **Reading:** while the widest solves do not prove even in an hour (5 of the 15 with 20+ children in XC's census, all on M2p), more time changes their incumbents both ways (M2p s83: 7 -> 2 and 4 -> 8); it is not a dependable accuracy fix. A work limit is still worth having for reproducibility.
  - **CF2, deterministic X240 (cause: the same; I4 b).** The same 16 cases twice with the work limits (D1, D2), the work units per second measured on CF1's time-limited solves. Reads: D1 = D2 tree for tree (else the patch missed a clock); MAST of D against A, B1, B2 case by case. **Result (server, 2026-12-08; 1.1 work units per second, the median of CF1's time-limited solves; `cfD.sh 1.1 8`):** **D1 = D2 solve for solve** (all 635 MIQPs: the same status, objective to 9 digits and gap), so the patch caught every clock and X240 made deterministic repeats exactly, on any load. 14 solves per run stop at their work limit (Gurobi status 16): 7 of the 254 with 15-19 children (13 H from their bound, median), 7 of the 15 with 20 or more (86 H, median; up to 400). **The D trees equal A's, B1's and B2's on all 16 cases** (24 meters lost each). So on seed 81 at 6 + 0 the time limits cost nothing in accuracy and caused no spread; determinism (I4 b) is a reproducibility property (other machines, other thread timing), not an accuracy fix.
  - **CF3, the fixed point (cause: the pipeline order; I1).** The passes and end steps cycled until neither changes the tree, from the CF2 trees and from the day-end trees. Reads: MAST changes case by case; on passive trees, whether each change was worth m or more. *Answered from the end-strategy runs already made* (`diagnostics/end_strategies.py`, part EP, 2026-12-07; the EP part is this fixed point: whole passes after the end steps, then the end steps again, until the end steps return the tree they started from): **on the x + 0 trees it changes nothing** (55 trees of seeds 81-83 at 6 + 0 and 8 + 0, 36 of them imperfect, including M2p_1 s81 8 + 0 at 46 of 69: 0 changed). The passive trees are already fixed points of every move the method has; what they miss needs a move it does not have (two or more lines at once, I2) or more evidence. On the 5-day starts 6 of 35 trees change, +19 / -7 meters (on 2 of the 3 trees that lose, H already scores the wrong tree below the truth and EP lowers H and MAST together: the score's error, section 3.6 of the analysis); on the 5 + 1 day ends 3 of 36, +6, no loss. So the fixed point is a day-end step, not a passive-search fix; on the CF2 trees only if they differ from run A.
  - **CF4, calibration of the flip tests (cause: the margin as a decision; I3's cheap form).** Every line of the delivered trees with its flip-test gap (the rows' certificates and undecided lines), against the truth: the share of right lines per gap bin (a reliability curve). Reads: whether a gap of m means about 99% right, and the temperature tau that makes it so. *Done first from the probing days* (`diagnostics/flip_calibration.py` on the 48 5 + 1 rungs of seeds 81-83: each question's gap H(rival) - H(questions' tree) against `toward`, its MAST change against the truth; 583 questions with a MAST change at the days' last hours, 6,589 over all hours). **The gap is a log-odds with tau about 1.5, not 1**, and at the day's end an offset of about 1.25 in favour of the questions' tree (it was chosen by the same score): m = 4.6 means about 90% at the day's end (96% over all hours), and 99% would need about 8. **Rivals that lead by less than m at the last hour are right 98% (lead 2 to 4.6, 54 questions) and 76% (lead 0 to 2, 38) of the time**, but the brake keeps them. **By kind:** meter moves and child flips are calibrated (m means 97-98%); *new lines* are over-favoured (ahead by 0 to 2: right 4 of 7; behind by 2 or more: right 0 of 70): they are the compromise lines, and the day scores them with plain H, without Algorithm 1's wide-node price; *added laterals* are under-favoured by about 3.75 (behind by 0 to 2: right 13 of 14; behind by 2 to 4.6: 46 of 78), the lateral's price being too high on these feeders (whether on real feeders too depends on how common laterals are there: the prior lambda). **I3's cheap form at the day's end** (take the best question ahead at the last hour, one edit): +9 / -47 meters with new lines (three "new at root" questions ahead by 0.2-1.7 cost 9-23 meters each), **+12 / -1 without them**, over the 48 rungs. *Replicated on the 144 days of the 4 + 1, 6 + 1 and 7 + 1 rungs:* tau 1.75 at the last hour (m about 93%), new lines over-favoured (offset -1.5), added laterals under-favoured (offset +3.5), child flips calibrated (m 99%), meter moves 98%; the cheap form +24 / -136 with new lines, **+27 / -16 without them** (less clean than on 5 + 1: one threshold for every kind is not enough; the calibration is per kind). Development evidence only: a rule chosen here is a new version, to be tested on new seeds.
  - **HA1, line census (cause: the data).** `diagnostics/line_census.py` on seeds 81-83: for every true line of every delivered tree (5 + 0, 6 + 0, 8 + 0, the 5-day start, the 5 + 1 end), in the true tree on the same data, what the line is worth to the score (dH, and dP with prune's wide-node price), its own signal energy, the part no other line can take over and the share the other lines can imitate (collinearity), its shape (size, kind, parent, whitening weight, flow share, correlation with the rest of its parent), and whether the delivered tree holds it. Reads: missing lines split into "the data do not want it" (dP <= 0), "weak" (0 to m) and "wanted by m or more" (a search or price failure), and which property explains the first two (too little signal, or a signal the other lines can imitate). **Result (PC, 2026-12-08; 48 trees per kind, 1,080 true lines each; `line_census.py --summary OUT ROWS...`, which also gives each missing line's nearest delivered line, the fewest meters to move):**

    | Trees | Missing lines | 1 meter from a delivered line | 2 | 3 or more | Not wanted: imitated / wide-node price / too little signal | Weak (0 < dP < m) | Wanted by m |
    |---|---|---|---|---|---|---|---|
    | 5 + 0 (= the 5-day starts) | 90 | 36 | 21 | 33 | 10 / 10 / 2 | 35 | 33 |
    | 6 + 0 | 42 | 15 | 9 | 18 | 8 / 5 / 2 | 13 | 14 |
    | 8 + 0 | 16 | 6 | 1 | 9 | 5 / 1 / 1 | 4 | 5 |
    | 5 + 1 end | 11 | 6 | 0 | 5 | 1 / 0 / 0 | 3 | 7 |

  By line kind at 6 + 0: terminal lines missing 25 of 744 (13 not wanted, 11 weak, 1 wanted by m; 50% of their signal imitable against 39% for the held ones); middle lines 6 of 276 (2 / 2 / 2; 73% imitable against 56%); cabinet lines 11 of 60, **all wanted by m** (23% imitable against 41%: not collinearity), 5 of them 1 meter from a delivered line (the line held with one meter misplaced) and 6 of them 3-6 meters away (the M2p_1 s81 compromise, M1_0's 37-meter line on s81 and s82, M2p_0 s83's 31, A2p_1 s83's 22). The 5-day start (= 5 + 0) also loses 10 true lines to the wide-node price alone (dH > 0, dP <= 0). **Reading:** the passive trees' missing terminal and middle lines are the data's (too little or imitable signal; no search recovers them), their missing cabinet lines are wanted, and are either near misses (one meter between two lines: section 3.7 of the analysis) or the trap (a few large errors). One probing day turns most not-wanted and weak lines into wanted ones (6 + 0: 28 not wanted or weak; 5 + 1 end: 4) and leaves mainly cabinet near misses.
  - **HA1b, the features of the missing lines, and what a search can see (2026-12-08; the user: "We may identify what features do the true but missing lines have, and adjust our search skills to lay emphasis on them").** An analysis of HA1's census, no new runs: `diagnostics/missing_features.py CENSUS ROWS...` gives the share of true lines missing per feature bin (all lines, and the lines the data want by m: the ones a search should find), and the other side, every delivered line true or false by what the search sees in its own tree (size, its parent's children there, its own children, its depth). **Result (passive trees 5 + 0, 6 + 0, 8 + 0 of seeds 81-83; 3,240 true lines, 148 missing; 52 of the missing wanted by m):** of the wanted lines, *cabinet lines* go missing 18.1% of the time (32 of 177) against 0.6% for terminal and 0.9% for middle lines; by size, 44% of the wanted 10-29-meter lines (15 of 34) and 12% of the 30+; lines hanging from the root (depth 0) 3.9% against 0.5-0.6% deeper; true parent with 10+ children 2.4-2.9% against 0.4-0.9%; flow correlation with the rest of the parent 0.6 or more 7.6%, 0.4-0.6 2.9%, below 0.4 0.6-0.9%; *low* imitable share (< 0.3) 5.2% (the missing cabinets are distinct lines, merged by a compromise, not collinear ones); 22 of the 52 are crossed by a delivered line. **The search's view:** of 3,140 delivered lines, 48 are false (22 compromises crossing a true line, 15 near misses, 11 other); none of the 1,604 lines of 2-3 meters is false; **a large line at the root (10+ meters, depth 0) is false 22% of the time (31 of 141, about one such line per tree) and these hold 31 of the 48 false lines, 16 of the 22 compromises**; lines with 10+ children of their own 16.7%. Day ends (5 + 1): 7 false of 1,076, no compromise left (4 near misses, 3 other); large root lines 10.4% false. **Reading:** a search can see where it goes wrong without the truth: the large lines at the root. That is where exact two-line moves (SP's split, I2) and solver time should go; small lines need none. **Near misses** (`diagnostics/near_miss_check.py OUT CENSUS ROWS...`, run on the server with 24 workers; `--summary OUT`; `--cables OUT` reads what separates the two places in the true network): each missing true line T that a delivered line L misses by one meter, with gap = H(the one step to the truth) - H(as delivered) on the tree's own data. Passive trees: 29 misplaced meters (15 at a cabinet, where the two homes differ only by the cabinet's own 0.0025-ohm cable, 3-7% of the meter's path: all 15 within 0 to m, median 1.8, the same few meters over trees and seeds; 14 at laterals, median 0.4, 2 below 0, 1 above m) and 31 missing nested laterals (27 testable: 16 lower H by 0.1-4.6, all below m, so the decided step keeps them out, as CF4's under-favoured laterals predict; 8 within 0 to m; 3 above m). Each costs at most one MAST meter. Day ends: 4 cabinet meters and 2 nested laterals, inside the brake.
  - **HA1c, how much a better search could win, and where (2026-12-08; the user: "Continuously think and reflect on the testing data"; development seeds only, no new method).** `diagnostics/loss_bounds.py CENSUS --es ES_ROWS... --rows ROWS...` reads HA1's census, the end-strategy rows (their "before" is the delivered tree) and the rows files. Terms: *floor* = meters the truth itself loses after the decided step (what a perfect search under the method's rules delivers); *P* = H plus the wide-node price (the node MIQP's and the prune's objective; the decided step scores H); a tree is a *search failure* if the decided truth scores better by m, a *tie* if within m, *the data's* if the delivered tree scores better by m; *big / small oracle* = every line of 10+ / 2-9 meters made true (bounds, not methods). **Result (48 trees and 2,988 meters per kind):** lost 171 / 71 / 45 / 18 (5 + 0, 6 + 0, 8 + 0, 5 + 1 end) against floors 89 / 41 / 17 / 4; search failures in H 65 meters on 8 trees / 3 on 1 / 30 on 2 / 0 (in P 66 / 22 / 30 / 3: on 6 trees the scores disagree, a tie in H and a loss of 6-18 in P), 71 of the 98 in H on two cases (M2p_1 s81, A2p_1 s82); ties 91 / 68 / 15 / 18. The big oracle wins 65 / 19 / 24 / 11 meters, 107 of the 108 passive ones on M2p, A2p and M1 (series cabinets M2s and A2s2: 1); adding the missing small lines the data want, where they fit, wins 2 meters in all. **Reading:** the search's room is at the large root lines of parallel-cabinet layouts and M1, at most 2.2 points of MAST at 5 + 0 and under 1 from 6 + 0 on; the laterals' losses are the data's and the margin's. SP on the seed-81 search-failure trees it had not been run on (end_strategies.py, T3b settings, `~/runs/H/cf/sp/sp_s81.jsonl`): M2p_1 s81 5 + 0 48 -> 69 meters (decided truth 71; split 24 + 27 at the time limit, dH -13.3), 8 + 0 46 -> 69 (= the decided truth, as T3b), 6 + 0 67 unchanged (the best split 30 + 22 raises H by 2.7), M1_0 s81 6 + 0 48 unchanged; with A2p_1 s82 5 + 0 (57 -> 74) SP wins 61 of the 71 large-line search-failure meters; with SP in the method 5 + 0 would lose 133 meters instead of 171 and 8 + 0 22 instead of 45. **SP on the 76 development trees no SP run had covered** (most of them perfect, so that its losses are known on all 192 trees; `~/runs/H/cf/sp/sp_rest.jsonl`, 10 workers x 4 threads): none changed. Over all 192 development trees SP changes 3, all better (+61 meters), none worse. An hour per solve (CF1b's XC) takes M2p_0 s83 6 + 0 from 7 to 2 meters lost but M2p_1 s83 from 4 to 8, so of the two cheap fixes only SP is a clean gain. Report: phaseH/search_analysis.md, section 8.7.

### Phase E: the added experiments (the user, 2026-12-05; after E7)

The user (2026-12-05): "I want to add some series of experiments, you can consider and maybe conduct this part later
after others: 1 (noise-accuracy) figure or (number of data points-accuracy) figure; 2 maybe more and enough samples; 3
a figure showing typical probing purchase or some properties of it; 4 baselines under the probed data; 5 some pareto
frontier of our proposed method". None changes the method: each run is a setting of an existing flag of
`main_cases.py` at the tag, and E12 and E13 read rows. They run after E7, from `~/Topo` at the tag (E13's script lives
outside `~/Topo` and imports it, so the checkout never moves). Job-hours from phase B's measured times: Algorithm 1
with SB and X240 19-22 min a case at 6 to 8 days and about 43 at 4 days or fewer, a probing day 61-70 min, SB with the
builders about 8 min.

**E10, the accuracy against the data and the noise** (a figure, two panels; MAST accuracy, the mean over the cases
with each case's spread):
- (a) Days of data, 3 to 8 (72 to 192 hourly points per meter): the best builder, SB and proposed at x + 0, and
  proposed at (x - 1) + 1 (the same days, the last one a probing day: E4's 3 + 1, 5 + 1 and 7 + 1). Phase B gives 4,
  6 and 8 days (`e6_days4_s<seed>`, `e6_days6_s<seed>`, `e1_s<seed>`) and 3 days on seed 81 (`e6_days3`). New:
  `e10_days5` and `e10_days7` (`run --arms SB,X240 --days 5` and `--days 7`, seeds 81-83, 48 cases each) and
  `e10_days3` (seeds 82-83, 32 cases): about 58 job-hours. At 3 days A2p and M2p cannot be identified (72 hours) and
  are reported as failed, as in `e6_days3`. More than 8 days fits only some cases (the EDP profiles end at hour 481:
  10 days fit 38 of the 48 cases, 12 days 32), so the axis stops at 8.
- (b) The meters' noise at 0.5, 1, 2 and 4 times the case's 5e-4 of a reading (0.115 V at 230 V): E6's seed-81 rows
  and E1's at 1 time. New: seeds 82-83 at 0.5, 2 and 4 times (`e10_noise05`, `e10_noise2`, `e10_noise4`, 32 cases
  each, about 88 job-hours: X240 takes 49 and 81 min a case at 2 and 4 times) and 8 times on seed 81 (`e10_noise8`,
  `--v-noise 0.004`, about 40 job-hours), to show where the method stops.
The figure takes the place of phase D's robustness figure; the cables at 0.5 and 2 times stay in a table.

**E11, more evaluations.** Development seeds 84-86 (the dev pool, the 8 layouts, 2 draws: 48 more cases, 96 in all):
`full --arms SB,X240 --days 6 --splits 1 --no-fair` (builders, SB and proposed at 6 + 0, and the registered rung 5 +
1) and `run --arms SB,X240` at 8 days (E1 at 8 + 0): about 85 job-hours. Why: on the A set the probing day changes
few cases (3 of 24 better at 7 + 1, none worse), and a one-sided sign test needs 5 better and none worse for p <
0.05; at 1 case in 8 that takes about 40 A evaluations, so 48 per set. The registered extension (`main_cases.CONFIRM`:
"seeds 93-94 later if it holds"), the same registered commands on test seeds 93-94, runs only after E7 is read and
with your go-ahead, with the registered predictions unchanged.

**E12, what a probing day buys** (a figure and a table; no new run). From the hourly logs of E4's probing days
(`splits/<k>/days/<d>/hourly`: each hour's orders in kW per home, its cost in CNY, each open question's gap and its
need m = 4.6, the questions closed): (a) one typical day, the M case of median cost at 5 + 1: per hour the kW bought
from each home (stacked bars), the CNY, and each question's gap climbing to m until it closes; (b) over every day,
per set and rung: CNY a day, order hours, homes, kWh, CNY per kWh, the hour the first question closes, the questions closed at the
end, questions closed per 100 CNY, and the cabinet lines certified at the rung's start and end. One reporting
script, `diagnostics/probing_purchase.py`, checked on the 7 + 1 rows: its CNY a day (A 25, M 66), order hours (70
and 121 in all) and certified lines at the end (17 and 13 of 30) are E4's. The figure is drawn from the 5 + 1 rows
once they are in.

**E13, the baselines on the probed data.** For each E4 rung, SB and the nine builders run on exactly the proposed
method's x + 1 days: the x passive days and the probing day rebuilt from its logged orders (as `wrong_cert_check.py`
rebuilds it, to 0.01 kW). Read case by case, MAST accuracy first: proposed x + 1 against SB x + 1 and the best
builder x + 1 (the same data), and SB x + 1 against SB (x + 1) + 0 (does the probing day's data alone help a
baseline?). It separates the method's gain from the gain of the extra excitation. One evaluation script,
`diagnostics/probed_baselines.py` (SB is `main_cases`' arm, the builders `builders.builder_trees`; the frozen method is
not touched). 144 rungs (48 at each of 7 + 1, 5 + 1 and 3 + 1), about 20 job-hours.

**E14, the cost-accuracy frontier** (a figure; a labelled sensitivity, the frozen day is one point). Each point is the
proposed method with one probing budget: CNY spent on the x-axis (order hours beside it), MAST accuracy on the y-axis
(certified cabinet lines in a second panel); seed 81 first.
- The value of a resolved question (`--budget`'s 4th entry, frozen at 20 000 CNY; the caps per hour and per day never
  bind, a day costs 25-66 CNY): 2 000, 5 000 and 80 000 at the registered rung 5 + 1 (`full --days 6 --splits 1`,
  with the 6 + 0 rows copied from `e6_days6_s81` so that only the probing days run): about 60 job-hours.
- More probing days in the same 8 days: 6 + 2 and 5 + 3 (`full --splits 2,3`, the 8 + 0 rows copied from `e1_s81`),
  beside 7 + 1 and 8 + 0 (0 CNY): about 90 job-hours.
- The passive points x + 0 (0 CNY, more days) from E10, so the waiting time is the third axis.
The frontier is the set of points that no other point beats on both CNY and MAST accuracy. Seeds 82-83 follow if
seed 81's frontier is not flat.

**Order and time.** After E7 (predicted to end about 04:50 UTC on 2026-12-06): E12's and E13's scripts are written on
this PC during phase B (E12 needs no server), then on the server E13 (about 20 job-hours), E10 (about 186), E14 on seed
81 (about 150) and E11's seeds 84-86 (about 85): about 440 job-hours, about 16 server hours.

**Phase E as queued** (the user, 2026-12-05: "Yes, queue them"). At 12:12 UTC `~/runs/phaseB.sh` v5 took over (v4
kept as `phaseB_v4.sh`; phase B's and E7's 38 commands are byte for byte v4's, by a dry run; the four running groups
were not touched) with 18 phase E groups, which start once every E7 group has started (lines in `~/runs/E/e.log`,
rows in `~/runs/E/`): `e13_x7`, `e13_x5` and `e13_x3` (each after its rung's three groups end;
`~/runs/E/probed_baselines.py` is 026ae86's script, md5 77c053811f73); `e10_days5`, `e10_days7`, `e10_days3`,
`e10_noise05`, `e10_noise2`, `e10_noise4`, `e10_noise8`; `e14_v2000`, `e14_v5000`, `e14_v80000` (rows
`e14_v<value>.jsonl`, with `e14_v<value>_6d.jsonl` copied from `e6_days6_s81`) and `e14_k23` (`e14_k23.jsonl`, with
`e14_k23_8d.jsonl` copied from `e1_s81`); `e11_x5_s84`, `e11_x5_s85`, `e11_x5_s86` and `e11_8d`. E13's script was
checked first: with no orders its rebuilt days equal the case's history to 1e-12, and on A1_0 s81 at 7 + 1 it gives
the same trees on this PC and on the server (a check of the script, one case: no result is read from it).

### Phase F: physical delivery and planning of probing orders (the user, 2026-12-05; F1 built and checked 2026-12-05)

The user (2026-12-05), after the battery audit: give a battery state-of-charge replay priority over the six-arm weight diagnostic; then compare the hourly policy with a rolling-horizon policy under identical feasible offers and forecasts, flat prices first, then time-dependent prices, PV curtailment and EV availability; keep A-D plus C'/D' for near-threshold valuation; a revised resource model adopted for the paper's physical-delivery claim is registered separately and confirmed on fresh seeds. Order: F1, then F2, then F3; F4 after F1; F5 only if a resource model is adopted. Nothing here changes the frozen method or E7.

**The offer interface (all of phase F).** At each probing hour h each participating user j submits a discrete menu of feasible flexibility offers {(dP_k, C_k)}, the zero offer included: dP_k a change in net power held over the hour, relative to the user's baseline (what its own controller would do in that hour from its current state), and C_k the total compensation requested for delivering it during the hour. Both quantity and price depend on the time of day and on the user's current state: battery charge, PV surplus, EV availability and departure requirement. An accepted offer is executed by the user's devices and updates their state, and so the offers of later hours. A planner may forecast future menus; it buys only from the real ones. Today's menus are the special case with no state: four sizes per meter and direction up to a fixed room (`probe.feasible_blocks`), at flat prices.

**F1. Battery state-of-charge replay of the frozen hourly policy** (M set, development seeds 81-83, 5 + 1).
- Question: do the 5 + 1 gains on M survive when each order must be delivered by the meter's battery?
- World: each microgrid's battery as `main_cases.Case.mg_net` runs it (self-consumption, or the 2.0TD time-of-use schedule; the contracted import; anti-export where set), ideal (no losses), with its charge carried forward from the passive history (mg_net over the x passive days, so the probing day starts from the charge the history left). In every quarter-hour of the probing day: the controller's dispatch from the current charge, plus the accepted order's adjustment, limited together to the battery's power, to a charge in [0, kWh] and to the contracted import; the meter's net power follows. Loads, PV, the PCC voltage and the meter noise are the case's own and are indexed by the hour, so every arm meets matched external conditions (checked on one case before the run).
- Offers: the hour's menu from the state. Per microgrid and direction, the largest dP its battery can hold over the four quarter-hours, given its charge and its controller's dispatch from the user's own forecast of its net load (the same-hour mean of the past days), cut into the frozen four sizes, at the frozen flat prices; plain homes offer nothing, as now. The delivered dP per quarter-hour is logged; a shortfall (the user's forecast missed) is recorded, and the method sees only the meters, as a DSO would.
- Policy: the frozen hourly policy (probe_cert at the tag) chooses a fresh order from each hour's menu; questions, weights, psi, budgets, Algorithm 1 and the day's end are unchanged.
- Arms, on the same days from the same logged start trees: "fixed" (today's offers, rerun with the replay code: the control, against the logged rows; the 20 s order solver stops on time, so agreement, not identity, is expected) and "SoC" (the state-dependent offers).
- Order: M2p_1 s81 first (meter 50), then all 24 development M feeder-days of seeds 81-83.
- Report, per case and pooled: end-tree MAST accuracy (first), correct and wrong cabinet certificates (`wrong_cert_check.py`), uncertified cabinet lines, CNY, ordered and delivered kWh, order hours; against 6 + 0 (the same passive rows, `e6_days6_s<seed>`): which of the five flagged improvements (M2s_0 s81, M2p_1 s81, M1_0 s81, M0_0 s82, M2p_1 s83) survive (the SoC arm's end-tree MAST above 6 + 0's), and the 16 / 0 / 8 count redone with the SoC arm.
- Cost: about 1 CPU-hour per day and arm, about 50 CPU-hours: 5-6 hours on this PC (10 workers), M2p_1 s81 within the first hour.
- Code: a stateful microgrid simulator around `node_study.Simulator`; a default-off menu switch in probe_cert (OFFERS = "fixed"; "soc" builds each hour's menu from the state); `--days` for `day_replay.py`. The tag and the server's runs are not touched.

**F2. The hourly against a rolling-horizon policy, under identical feasible offers and forecasts** (after F1).
- At hour h the rolling policy chooses the accepted offers of hours h..23 together, maximising psi sum_R w_R [kappa(delta_R, Q_R) - kappa(delta_R, Q_R^0)] - sum_t C_t, Q_R the separation summed over those hours (Q_R^0 without orders), from forecast menus whose quantities follow the planned acceptances through each battery's charge (linear in the planned dP); it places hour h's order only, then replans with the new data and the real menus. The hourly policy is its one-hour case; w_R and delta_R are the hour-h values. Solved exactly: the order MIQP over the stacked hours (order_oa's outer approximation carries over, kappa(delta, |z|^2) - |z|^2/2 being concave in the stacked z).
- First comparison: flat prices and F1's battery menus, identical forecasts and external conditions, equal solver time per hour for both policies, the best feasible value and the bound logged. It isolates the value of planning battery use across hours.
- Report as F1, plus the hours at which orders land and the energy each battery gives.
- Corrected in the review (2026-12-05): the planner uses only what users report and the meters show (each microgrid's charge, E and P, and its baseline battery schedule for the rest of the day), never a user's own net-power forecast; later hours are continuous changes within a linear hourly charge model (four sizes of a forecast range would make the range depend on the plan), hour h stays the real menu's four sizes; the gap to the bound is reported, a longer limit for the rolling policy only as a labelled sensitivity.

**F3. Time-dependent offers: PENDING** (2026-12-05, after the review of the model; the user: "The predict for F3 maybe too difficult to model, if you think it is unreasonable, you can pending it"). The users' prices would rest on private values the cases do not contain (each battery owner's value of stored energy through the day, an EV owner's inconvenience cost: no data calibrate them), and the rolling planner would have to forecast other users' future prices, which a DSO cannot model; the results would follow invented values. If F3 resumes: the hourly policy only, one published price rule recorded before any run, batteries first (`PHASE_F_MODEL.md` section 9). The sketch, kept: both policies under the same, richer offer-generation rules, added one at a time: (a) time-of-use prices (the cases' 2.0TD tariff), compensation = the energy's value in that hour plus a flexibility fee; (b) PV curtailment (an up offer from curtailing the user's own PV when it has surplus; compensation = the export value lost); (c) EVs (a share of homes with an EV: arrival, departure, the energy needed by departure, charger power), offering to delay or advance charging inside the window; a delay now implies the energy later, which the menus of later hours carry. Each is a new case element whose values (EV share and windows, prices, the currency) are recorded before its run. Orders from batteries and PV at unity power factor (today's orders draw Q at 0.95).

**F4. Near-threshold valuation** (the user's protocol of 2026-12-05, kept, after F1): archived 5 + 1 hours, arms A (frozen: 2 p_R, cap delta_R), B (multiplier 1), C (cap max(delta_R, m), weight m/max(delta_R, 0.1)), D (B and C), C' (cap max(delta_R, m), weight m/max(delta_R, m)), D' (C' with multiplier 1); seed 81 first, equal solver time, the feasible orders pooled and rescored under all six, the best value and the bound logged; then the decomposition B-A, C-A, D-B-C+A by six-hour block and distance to m; then paired closed-loop replays of the informative arms.

**F4 built (2026-12-05 20:00 UTC; the user: "Ok, maybe faster to conduct F4": F4 moved up, run beside F1 on the server's free cores).** Code: `diagnostics/near_threshold.py` (the method's files untouched; ptid identical to the tag). Each archived 5 + 1 day is replayed in the frozen world from its logged start tree (probe_cert.probe_day; the day-end Algorithm 1 is not needed and not run). Wrappers on probe_cert's `question_weights`, `shrink` and `order` capture each hour's exact inputs; arm A's order is the frozen policy's own solve and is placed, so every arm is judged at the same (frozen) state. Arms B, C, D, C', D' are solved there with the same solver and limits (shortlist start, order MIQP, 20 s, 1% gap); the weight w_R = mu_R (phi_R - pi_R) / n * nu_R with mu_R 2 p_R or 1, the cap c_R delta_R or max(delta_R, m) on the order and passive terms alike, nu_R m / max(delta_R, 0.1) or (C', D') m / max(delta_R, m); load-placement questions keep arm A's rule. The candidates (zero, the archive's order snapped to the hour's menu, each arm's order) are rescored under all six objectives with the production scorer after the menu's limits. Logged per hour: each arm's J, bound, status, order and CNY; the rescoring matrix; per open question g_R, delta_R, kappa_R, p_R, pi_R, phi_R and each candidate's predicted extra evidence over passive. Baseline check: at every hour whose state equals the archive's (leader, questions and gaps to 0.01, earlier orders to 0.01 kW), the logged order rescored under arm A must give the logged J. `summary` reports the check, each arm's orders (zero orders split into proved and time-limited), and by six-hour block and delta_R: bought hours, CNY and predicted extra evidence with B-A, C-A, D-B-C+A, C'-A, D'-A. Order: M2p_1 s81 smoke test, seed 81's 16 days, then seeds 82-83 once the baseline check passes.

**F1 control passed; F4 baseline passed (2026-12-05 20:50 UTC).** V2b (correction 3's rule: both machines' M2p_1 s81 control rows complete, no UNEXPLAINED): the server's fixed-offer replay equals the logged day at all 24 hours (leaders, questions, gaps, orders; end tree the same, MAST 74 of 74; 162.1 CNY as logged); the server's SoC row is complete with no control mismatch and leaves the fixed row at hour 1, where the SoC limit lowers meter 56's offer (96.3 CNY committed, 94.7 settled; 80.2 kWh accepted, 78.9 delivered, 1.35 short; import: no pre-existing, caused or worsened meter-quarter, peak 9.60 kW). The PC's rows are complete with no control mismatch but leave the logged day at hour 0: the PC computes other order rates (R's evidence per hour under its own best orders, PHI's reach) at hour 0 for all 18 questions ("L25 meter 61": 23.3 on the PC, 0.0251 on the server and in the archive, so phi_R 1.0 against 0.613), while the server's replay reproduces the archive's order rates to the logged digits. The prediction covariance (pinv of the fit's Gram matrix) and the passive evidence agree on both machines to 1e-12, so the difference lies in the orders the shortlist picks at SAMPLE_HOURS (for "L25 meter 61" the PC buys meters 42 and 58, J about 1220 each sample hour, which the server never finds, its best J 43; for "L0 meter 2" the server buys meter 2 alone, J 17705, the PC meters 0, 2 and 58, J 17694, so meter 2 alone fails the PC's voltage band). Cause (paired fit check, the leader and "L25 meter 61" at hour 0): the fits are the same (RSS / sigma2 8621.252622 on both; s and y to 1e-14), but 6 of the 204 line parameters lie in the Gram matrix's null space (6 eigenvalues below 1e-13 of the largest, dropped by model.factor), and the bounded fit (box_ls) leaves them where each machine's LAPACK and Gurobi path lands, anywhere in [0, 1]: they are the service-cable resistances r_j of meters 2, 42, 47, 50, 56 and 58, the participating homes the logged day orders from (r_50 1.0 on the PC, 0.0008 on the server; r_58 0 against 0.9997). The passive data do not identify them, yet the order response ds and the voltage response dy use them (largest differences 0.198 and 0.20, against largest values 0.43 and 0.49), so the predicted evidence of an order at these meters and its band check rest on an arbitrary value. A finding about the frozen method (an order's predicted effect at a participant depends on its unidentified own-cable resistance), not a replay fault; any change needs a second freeze. The PC (conda-forge netlib BLAS) and the server (scipy-openblas) run the same NumPy 2.2.6 and SciPy 1.15.2. So every F1, E14 and F4 comparison runs on the server only; the PC's rows are machine controls (their end trees drift: PC fixed MAST 73, right paths 43, against 74 and 74 logged). The server's fixed row predates correction 1 and carries no import log; the fixed arm's audit rebuilds it. `~/f1/GO` written 20:49:52 UTC: launcher v2's waves run (srv_fixed first). F4 (seed 81, server, 16 workers since 20:06): on the first 4 days (89 order hours) every hour is at the archive's state with the archive's terms (p, pi, delta, phi), and the logged order rescored under arm A gives the logged J to 5e-4 (the log's rounding); the PC smoke test's 10.8 was its hour-0 phi. `summary` now reads the baseline on hours whose terms match the archive's too.

**F4 seed 81 done (finished on the server 21:49 UTC 2026-12-05, read 00:10 UTC 2026-12-06; rows `phaseF/f4_s81.jsonl`, log `phaseF/f4_s81.log`).** 16 days, 377 order hours with all six arms, no errors; the recomputed arm A weight equals the frozen one to 3.5e-18. Baseline check passed: at all 361 hours at the archive's state the terms (p, pi, delta, phi) match the archive's as well, and the logged order rescored under arm A gives the logged J (largest |difference| 5.0e-4, median 0; the logged order is in the menu and feasible at every hour). The other 16 hours are M2s_0's: at hour 3 its questions or gaps differ slightly (the same order is placed), and at hour 8 the time-limited order solve finds a better order than the archive's (J 11.19 against 10.507), so the day follows its own path from hour 9; every arm still shares each hour's state, so these hours stay in the arm tables. Each arm's own orders over the 377 hours (hours bought / CNY / sum of its orders' J under arm A's objective): A 100 / 1348 / 17281; B 353 / 6602 / 11672; C 196 / 2370 / 16286; D 357 / 8787 / 7588; C' 82 / 1168 / 17217; D' 327 / 4945 / 12948. Arm A's own solve was beaten under its objective by another arm's candidate at 4 hours, C at 9, D at 8, B at 24 and D' at 22 (time-limited solves of a wider objective). Arm A buys in 64 of 96 hours at 00-05, 26 of 96 at 06-11, 10 of 96 at 12-17 and 0 of 89 at 18-23. Predicted extra evidence over passive for near-threshold questions (delta_R in (0, 0.5]), summed over question-hours, by block 00-05 / 06-11 / 12-17 / 18-23: A 197.8 / 1.9 / 0.2 / 0.0; B-A +72.2 / +21.3 / +8.5 / +7.2; C-A +69.8 / +27.1 / +12.1 / +5.9; D-B-C+A -18.0 / -3.2 / +12.7 / +5.0; C'-A -3.0 / +1.1 / -0.1 / 0.0; D'-A +95.7 / +28.7 / +20.5 / +11.5. Over the day C adds 114.9 near-threshold evidence for 1022 CNY more than A, B 109.2 for 5254 CNY more. Read: under the frozen weight, near-threshold questions get almost no predicted probing after 06:00; both the multiplier (B) and the cap (C) restore some, the cap at about a fifth of the multiplier's extra spending; the two interact sub-additively before noon and super-additively after. These are steps 1 and 2 only (one hour's order at a fixed state, predicted evidence); accuracy, certificates and CNY over whole days wait for step 3's paired full-day replays. Seeds 82-83 wait for the user's word. At the same read, F1's six waves (seeds 81-83, both arms, 8 days each) had all ended (exit 0, 8 rows each); the E14 waves were still running.

**F1 and E14 waves done; F4 seeds 82-83 queued first; F1's audit of the replay arms (2026-12-06 01:30 UTC; the user: "Run something, better to Keep the server busy").** Launcher v2 logged every wave ended at 00:45:42 UTC and resumed the scheduler, which started e4_x3_s81 (10 workers), e4_x3_s82 (10) and e5_hidden (8) beside e6_noise2's last day (M2p_0 s81), 30 of its 30 slots. The rows (8 per wave, every log ending exit 0) are copied to `phaseF/`: F1 `f1_srv_fixed`, `f1_srv_soc` (seed 81; their first row is the M2p_1 control row, unchanged), `f1_s82_*`, `f1_s83_*`; E14 `f1_e14_v{2000,5000,80000}_{fixed,soc}` (seed 81's 8 M days). Scheduler v6 (`~/runs/phaseB.sh`, a copy of v5 with one group added, kept as `~/runs/phaseB_v6.sh`; its dry run lists v5's 56 groups unchanged plus that one) took over at 01:25:06 UTC from ~/Topo at the tag (clean): the group f4_s82_83 (near_threshold.py on seeds 82-83's 32 archived 5 + 1 days, 8 workers, rows `~/f1/phaseF/f4_s82_83.jsonl`, log `~/runs/B/f4_s82_83.log`) heads the queue, and no other group starts while it is pending, so it starts as soon as 8 slots are free and smaller groups cannot starve it; the running groups were left running (41 processes before and after). The old scheduler (PID 73382) was stopped by its PID; the new one is PID 138825 (its groups' subshells carry the same command line, so never pkill phaseB.sh). F1's wrong-certificate audit of the fixed and SoC arms (48 end trees: 24 feeder-days, the server's rows) runs on the PC, 8 workers (8 cores), into `phaseF/f1_audit_replays.jsonl`: the same machine as the audit of 6 + 0 and the logged day (`phaseF/f1_audit_log.jsonl`, 48 rows), so all four arms' audits share one machine; the server's cores stay with phase B.

**F1 result and the E14 psi sweep (2026-12-06 01:45 UTC; outputs `phaseF/f1_report.md`, `phaseF/e14_sweep.md`; audit rows `phaseF/f1_audit_replays.jsonl`, 48 end trees, no failures, rebuilds within 1e-4 kWh of the rows' delivered energy).** F1 (the server's rows, seeds 81-83, 24 M feeder-days): correction 3: complete 24-hour traces in both arms on 24 of 24 days; the fixed-offer control equals the logged day on 22, differs on 2 explained by order MIQPs at their time limit (M0_0 s82 from hour 10, M1_0 s82 from hour 3; end trees the same), UNEXPLAINED 0. MAST accuracy (pooled, 1494 meters): 6 + 0 96.8%, logged 5 + 1 99.3%, fixed 99.3%, SoC 99.6% (against 6 + 0 better / worse / equal: logged and fixed 16 / 0 / 8, SoC 17 / 0 / 7; SoC against fixed 3 / 0 / 21, p = 0.12); right paths 83.5 / 92.4 / 92.4 / 93.2%; certified cabinet lines 2 / 6 / 6 / 5 of 30. Correction 2: audited 24 of 24 days in every arm; wrong certificates 6 + 0 0 (6 false cabinet lines), logged 1 (of 4), fixed 1 (of 4; M2p_0 s81, the known one), SoC 0 (of 4). Money and energy: fixed 2629 CNY, 1650.2 kWh accepted and delivered, 185 order hours, the shadow charge outside [0, E] in 1333 meter-hours (the frozen world's batteries go below empty or above full); SoC 2744 CNY committed, 2718 settled, 1551.3 kWh accepted, 1537.1 delivered, 14.2 short, 180 order hours, the charge always within [0, E]. Correction 1 (14.5 kW at the PCC): in every arm 34 pre-existing meter-quarters (2.98 kWh, largest import 15.63 kW, the no-probing world's), none caused or worsened by an order. E14 (seed 81's 8 M days, both arms complete at every value; question value 2000 / 5000 / 20000 (the rows') / 80000 CNY): MAST fixed 98.8 / 98.8 / 99.6 / 99.4%, SoC 97.8 / 98.2 / 99.8 / 100.0%; CNY committed fixed 290 / 427 / 898 / 1631, SoC 293 / 400 / 818 / 1510; order hours fixed 31 / 38 / 65 / 103, SoC 30 / 34 / 59 / 91, the mean last order hour fixed 4.1 / 4.4 / 8.2 / 13.8, SoC 4.4 / 8.2 / 9.5 / 11.6; at 2000 almost all accepted energy falls in 00-04 (fixed 195 of 232 kWh), at 80000 it spreads over the day (fixed 320 / 201 / 182 / 128 / 67 / 14 kWh by four-hour block); certified cabinet lines 1 of 10 at the three lower values, 2 (fixed) and 3 (SoC) at 80000; right paths at 80000 fixed 404 of 498 against 468 at the rows' value, SoC 498 of 498. E14's wrong certificates (audited 2026-12-06 03:57 UTC on the PC, the same machine as F1's audit; rows `phaseF/f1_e14_audit_v2000.jsonl`, `_v5000`, `_v80000`, 48 end trees, no failures, rebuilds within 2e-4 kWh of the rows' delivered energy; the rows' value from F1's audit): every value and arm audited on 8 of 8 days; certified of false cabinet lines at 2000 / 5000 / 20000 / 80000: fixed 1 of 3 / 0 of 3 / 1 of 1 / 0 of 3, SoC 0 of 4 / 0 of 4 / 0 of 1 / 0 of 0. The one wrong certificate is M2p_0 s81 in the fixed arm (the known one, at 2000 and at the rows' value); none in the SoC arm at any value.

**3 days of data on the 74-meter feeders (2026-12-06 03:30 UTC; `diagnostics/sigma2_dof.py`).** E6's 3-day run (seed 81) and E4 at 3 + 1 (seeds 81, 82) stop with ZeroDivisionError in the saturated noise estimate (ptid/method/model.py, saturated_sigma2) on 8 evaluations: A2p_0 and A2p_1 s81 (3 + 0 and 3 + 1), A2p_0, A2p_1, M2p_0 and M2p_1 s82 (3 + 1). Each stops within seconds and its whole row is lost (SB uses the same model, so its result is lost too). Cause: a counting limit, not a bug. The saturated model frees every R_ij, X_ij (n(n + 1) = 5550 columns at n = 74); 72 hourly readings less the constant give 71 x 74 = 5254 observations, the columns reach rank 5254, the fit is exact (residual about 1e-24) and dof = 0. M2p_0 and M2p_1 s81 run only because their columns happen to be rank-deficient (dof 21 and 36; sigma2 0.43 and 0.79 of the meter class's value, a rough estimate). The 68-meter feeders run at 3 days with dof 136-214 (sigma2 0.87-1.09 of the class); at 4 days every feeder checked has dof >= 1480 and sigma2 within 3% of the class (0.97-1.03; the simulator draws its noise at the class's value, so this agreement is by construction). The rule: the estimate needs T - k > n + 1 hourly readings (k = 1, or 3 with the load modelled), so 3 days carry at most 69 meters and a 74-meter feeder needs 77 hours. E4 at 3 + 1 s83 (phase B) and E10's 3-day group (seeds 82-83, phase E) will meet the same limit. How to handle it is the user's decision (the method is frozen; a change needs a second freeze).

**3 + 1 replaced by 4 + 1 and 6 + 1; scheduler v7 (2026-12-06 04:29 UTC).** The user: "we may just test the 4+1 vs 5+0 and 6+1 vs 7+0". So the 3-day limit is not worked around (no method change): E4's final run tests 4 + 1 against 5 + 0 and 6 + 1 against 7 + 0 on seeds 81-83 (every feeder fits: 96 hourly readings leave the 74-meter feeders 1480 degrees of freedom), beside 5 + 1 against 6 + 0 and 7 + 1 against 8 + 0 (done). `~/runs/phaseB.sh` v7 (PID 158856, made by `~/runs/mk_v7.py` from v6; v6, PID 138825, killed by its PID alone; ~/Topo still at freeze-20261204, clean) puts six groups of 10 workers at the head of phase E: `e4_x4_s<seed>` (`main_cases.py full --days 5 --splits 1 --no-fair`; rows `e6_days5_s<seed>.jsonl` (5 + 0) and `e4_x4_s<seed>.jsonl` (4 + 1)) and `e4_x6_s<seed>` (`--days 7`; `e6_days7_s<seed>.jsonl`, `e4_x6_s<seed>.jsonl`), all in `~/runs/B`. Their 5 + 0 and 7 + 0 rows are E10's 5 and 7 days (full's x + 0 part calls the same `one(f, limit, 60., arms)` as `run`), so `e10_days5` and `e10_days7` are dropped; E13 at 4 + 1 and 6 + 1 (`e13_x4`, `e13_x6`) replaces `e13_x3`. The 3 + 1 groups already running (`e4_x3_s81` to `s83`; s83 started 03:53 UTC) finish and are kept as a partial rung, their 74-meter feeders unable to run; `e10_days3` (E10's 3 days on seeds 82-83) stays, its 74-meter feeders likewise. Phase E (23 groups) still starts once every E7 group has started.

**F4 seeds 82-83 done (finished on the server 07:02 UTC 2026-12-06; rows `phaseF/f4_s82_83.jsonl`, log `phaseF/f4_s82_83.log`).** 32 days, 736 order hours with all six arms, no errors; the recomputed arm A weight equals the frozen one to 3.5e-18. Baseline check passed at all 680 hours at the archive's state (the terms match, and the logged order rescored under arm A gives the logged J: largest |difference| 5.0e-4, median 0; in the menu and feasible at every hour); the other 56 hours follow the day's own path after a time-limited solve departs from the archive, every arm still sharing each hour's state. Each arm's own orders (hours bought / CNY / sum of its orders' J under arm A's objective): A 188 / 2596 / 33002; B 627 / 11076 / 22783; C 306 / 3723 / 31710; D 658 / 15170 / 12969; C' 156 / 2184 / 32936; D' 470 / 7028 / 26769. Arm A buys in 110 of 191 hours at 00-05, 57 of 186 at 06-11, 19 of 180 at 12-17 and 2 of 179 at 18-23. Predicted extra evidence over passive for near-threshold questions (delta_R in (0, 0.5]) by block 00-05 / 06-11 / 12-17 / 18-23: A 379.1 / 15.6 / 1.2 / 0.0; B-A +97.3 / +43.9 / +11.6 / +8.0; C-A +87.9 / +57.1 / +21.4 / +17.0; D-B-C+A +9.1 / -9.3 / +9.2 / +8.6; C'-A +11.5 / -0.1 / -0.2 / 0.0; D'-A +121.1 / +62.0 / +20.8 / +19.1. Over the day C adds 183.4 near-threshold evidence for 1127 CNY more than A, B 160.7 for 8479 CNY more. All 48 days (seeds 81-83, 1113 order hours; `near_threshold.py summary phaseF/f4_s81.jsonl phaseF/f4_s82_83.jsonl`): A buys in 174 of 287 / 83 of 282 / 29 of 276 / 2 of 268 hours by block; C adds 298.2 near-threshold evidence for 2149 CNY more than A, B 270.0 for 13735 CNY more. Read: seeds 82-83 repeat seed 81. Under the frozen weight near-threshold questions get almost no predicted probing after 06:00; the cap (C) restores more of it than the multiplier (B) at 13% of B's extra spending (16% over the 48 days); the interaction D-B-C+A is small and changes sign by block. Steps 1 and 2 only (one hour's order at a fixed state, predicted evidence); step 3's paired full-day replays wait for the user's word.

**F5. Registration of a resource model.** If a revised resource model (F1-F3) is adopted for the paper's physical-delivery claim, it is registered separately (the model, the arms, the predictions) before its confirmation and confirmed on fresh seeds never used (81-86 are development, 91-94 are E7's and its extension).

Open choices, with the defaults F1 will use unless the user says otherwise: the menu's forecast is the user's own (same-hour mean; shortfalls logged) rather than exact knowledge of its next hour; no reserve beyond the physical limits; the charge at the probing day's start is the history's (not half full).

**F1 built and checked (2026-12-05; the user: "Proceed with F1 using the three proposed defaults. Start with M2p_1 seed 81. Before scaling to all 24 development M feeder-days, verify the passive trajectory and the fixed-offer control"; the model: `PHASE_F_MODEL.md`, written before the code).** The three defaults above are adopted. Code: `diagnostics/battery_replay.py`, not the probe_cert switch planned above: a wrapper hands each hour's ranges to probe_cert's `order` and `order_rate`, so the method's files stay the tag's. Logged per hour: offered (each microgrid's range up and down), accepted and delivered power (per quarter-hour) separately; the meters see the delivered power. Settlement: pay-as-delivered, the unit price times the energy delivered in the accepted direction, capped at the accepted energy; nothing for over-delivery or the opposite direction, no penalty; the policy budgets with the committed cost, as frozen. Correction before any run: the executed track holds the counterfactual dispatch plus the order (the first rule re-ran the controller from the executed charge, which spends the order's own energy within the hour wherever the baseline battery empties or fills; `PHASE_F_MODEL.md` section 3, item 4). Checks: V1 passed on all 24 feeder-days (net power equal to mg_net's to the bit, the charge within [0, kWh]; the day starts at midnight, with the median microgrid near empty on 11 of the 24); V1b passed on all 24 (the SoC path's power flow and meters equal the tag's exactly); V2a passed on M2p_1 s81 (data identical, end gaps exact). V2b (the fixed arm rerun against the log) and the SoC arm on M2p_1 s81 started at 18:39 UTC on this PC; scaling waits for V2b. For F2 and F3 (the user, same message): the hourly and rolling policies run under the same offer rules and external conditions, and their later menus may diverge as their earlier orders change the devices' states; in F3 compensation depends on both the hour and the user's device state, so two users can quote different prices for the same adjustment in the same hour.

**F1 on the server (2026-12-05 18:59 UTC; the user: "On server").** The phase B scheduler (`phaseB.sh`, PID 73382) is paused (SIGSTOP), so no new phase B, E7 or phase E group starts while F1 runs; the groups already running go on. F1 runs from ~/f1 on ~/Topo at the tag (not moved). A control on M2p_1 s81 (both arms) runs on the server beside the PC's, so each machine has its own noise floor. `phaseF/f1_server.sh` (the launcher) starts seeds 82 and 83 (both arms, 8 days a wave, 8 workers, each wave only when 8 of the 32 cores are free) once V2b has passed, and resumes the scheduler when every wave has ended. Seed 81's other 7 days run on this PC. Each day's two arms run on the same machine. E7's start slips by about F1's time (about 3 hours). The PC's two M2p_1 s81 runs were restarted at 18:53 UTC on adafd4e with one BLAS thread per worker.

**Three corrections before scaling F1 (2026-12-05 19:30 UTC; the user: "Before scaling F1, please make three corrections"; `PHASE_F_MODEL.md` sections 3, 5, 6 and 7).** (1) The import limit (14.5 kW) now holds on the actual net power after each order in the SoC arm: an order never puts a PCC import above it, or further above it than the counterfactual; the battery's limits come first. The first code limited the executed battery to its power and energy only, so the two SoC runs (PC, server) were stopped and restarted at 19:24 UTC; rows now carry `f1_version` 2 and the report refuses older SoC rows. Every hour logs the import against the no-probing world: pre-existing, caused by an order (at the meters ordered that hour, at others through the state earlier orders left), worsened, and the peak. The fixed arm is the frozen world and is reported, not capped. Tests: the cap never binds wrongly (0 of 17,376 meter-quarters), no order gives the controller's track to the bit, and with an artificial 4 kW limit the fixed arm shows order-caused violations and the SoC arm shortfalls instead. On M2p_1 s81 the imports peak at 9.6 kW, so the limit rarely binds. (2) Wrong certificates come with each arm's audit coverage: the audit (`battery_replay.py wrong`) covers 6 + 0, the logged 5 + 1, the fixed and the SoC arms (every false cabinet line, certified as the method certifies, on the data the tree was made from, rebuilt per arm) and also gives the logged and fixed worlds' import totals; the report prints "audited k of N" per arm and "not checked" per missing day. (3) A feeder-day enters the comparisons only with complete 24-hour traces in its logged day and both arms from one machine (hourly and delivery logs at hours 0-23, an end tree with certificates, every accepted order equal to the policy's and within the offers); the report gives the count of 24. Each fixed row is classified against its log at the first differing hour (explained: a build hour, a time-limited or within-gap order MIQP, drift after a time-limited order, or only the day-end tree; otherwise UNEXPLAINED); unit tests of each path passed. V2b passes when the PC's and the server's control rows are complete with no UNEXPLAINED mismatch. Then F1 scales, and the E14 psi sweep follows in the F1 world (question value 2000, 5000, 80000 CNY; seed 81's 8 M days, both arms; spending, purchase timing, end-tree accuracy). Future-price forecasting stays on hold. Where it runs (19:35 UTC): everything on the server, the machine of the logs (a replay worker holds about 1.3 GB, so this PC runs only about five at once; the logged days took 29-187 min each, M2p_1 s81 153 min): launcher v2 (`phaseF/f1_server.sh`, pid 119720, replacing v1 with the scheduler still paused) waits for ~/f1/GO, then starts F1's other 23 feeder-days (both arms; seed 81's 7 into the control rows' files) and the E14 sweep (seed 81's 8 M days, both arms, three values), each wave of 8 only with 8 cores and 14 GB free, and resumes the scheduler when all have ended. This PC runs the M2p_1 s81 control only. The 6 + 0 and logged-day audits run on the server meanwhile (offline, on existing rows).

### Phase G: the plan after the six findings (the user, 2026-12-06 16:3x UTC: "ok go ahead this plan, keep running")

The second freeze is HG-W, ATTACH and the participants' world of `FLEX_MODEL.md` (households, unity-PF batteries, distinct participation draws, the fuse per quarter-hour). Algorithm 1 is unchanged. So every probing result so far is stale (the earlier offers), and the passive results (x + 0) stand wherever the fuse left the data unchanged: they are redone only on the cases whose passive data changed (`diagnostics/fuse_check.txt`; seed 81: A2s2_1, M2s_1; seed 82: 9 cases; seed 83: 6; E7: A2s2_1, M2s_1 s91). Every run is on the server, from a checkout other than `~/Topo` (which is never moved), with the data, outputs and PV series linked from `~/Topo`; this PC writes the reports and figures (E15's run fills its memory). Scheduler v7 was retired at 16:37:59 UTC (SIGKILL while paused); its 13 queued probing groups ran the first freeze's day and are dropped; e14_v2000 had ended 16:13 UTC (stale); E10's days3, noise2 and noise4 run to their end (passive: valid except on the fuse cases).

| stage | what | runs (server) | when |
| --- | --- | --- | --- |
| 0 | the starts: every 5 + 1 start rebuilt from exactly 120 passive hours, with its undecided lines and their fates | `~/runs/G/starts.sh` from `~/Topo3`: seed 81's 16 (from `e4_x5_s81`), then E7's 24 (from the cases' spec, no E7 row read); rows `~/runs/G/starts_x5_s81.jsonl`, `e7_starts_M.jsonl`, `e7_starts_A.jsonl` | running since 15:53 UTC |
| 1 | the seed-81 check, the gate for the second freeze | `~/runs/G/stage1.sh` from `~/Topo3` (9e967e9): 6 + 0 again on A2s2 and M2s s81 with SB and the builders (`g1_6d_fuse_s81.jsonl`; draw 0's data did not change: a rerun check); the 16 new 5 + 1 days from the rebuilt starts (`g1_x5_s81.jsonl`, 10 workers once the load leaves room) | from 16:38 UTC |
| 2 | E7 on the second freeze | first, before any E7 row is read: the registration names the second freeze (prediction 2 stays 5 + 1 against 6 + 0); then the 24 new 5 + 1 days from the rebuilt starts, and 8 + 0 and 6 + 0 again only on A2s2_1 and M2s_1 s91 (the other 22 cases' x + 0 rows ran once, as registered, on the same data) | after the tag |
| 3 | the development final run, seeds 81-83 | E4: 7 + 1 and 5 + 1 as new days from rebuilt starts (`day_replay.py starts` on `e4_x7_s<seed>` with `--days 8`, on `e4_x5_s<seed>` with `--days 6`, then the replays) against the existing 8 + 0 and 6 + 0; 4 + 1 against 5 + 0 and 6 + 1 against 7 + 0 as `full --days 5` / `--days 7 --splits 1 --no-fair --arms SB,X240` (never run); 8 + 0 and 6 + 0 again on the 17 fuse cases. E5's day (12 cases). E13 on the new days (`probed_baselines.py`, the day rebuilt in its own world). F1 on the M set's new 5 + 1 days (`battery_replay.py`, version 3). E12 from the new hourly logs (this PC). E4b, reduced (seed 81, 5 + 1, from the same rebuilt starts): HG-W against equal weights (`weight_parts.py` KEEP=none), against ATTACH off (`day_replay.py ... ATTACH=0`) and against the first freeze's world (`... +flat_world`), so that the cost of realism shows | after the tag, about 15 server hours |
| 4 | phase E at the tag | E10: the passive rows kept, the fuse cases redone, the (x - 1) + 1 points from stage 3. E11: seeds 84-86 (`full --days 6 --splits 1 --no-fair`, and `run` at 8 days). E14: the question's value 2 000, 5 000 and 80 000 at 5 + 1, and 6 + 2 and 5 + 3; with the sensitivities the user asked about ("if the amount of flexible resources or the price vary?"): 20% and 60% of the homes taking part (`--probe-switches share20` / `share60`) and every price times 0.5 and 2 (`price05` / `price2`), at 5 + 1, seed 81 first | after stage 3, about 10 server hours |

**The gate (stage 1), case by case on the 16 seed-81 cases, MAST accuracy first:** the second freeze is tagged (`freeze-20261206`) only when no case's new 5 + 1 tree keeps fewer meters than its 6 + 0 tree, no certificate is wrong, and probing causes no quarter-hour above the fuse; then the user decides. Reported beside: right paths, the share behind cabinets, F1, extra lines; certificates; CNY committed and settled, kWh accepted, delivered and short, the energy cut at the fuse; each attached line's fate; each part's aim in the hourly logs. The stage-1 rows run the commit with per-home power factors (below); the tag goes on that commit, or on a later one whose day at the default switches is the same.

Dropped: F4 (the near-threshold valuation weighed phi_R and pi_R, which HG-W does not use); the rest of phase F (F2, F3) stays after F1 as planned. The first freeze's default-day replay (`e4b_parts_all`, 3 of 16 cases) is not rerun.

**Power factors (2026-12-06 ~17:00 UTC; the user: "if the reactive power is generated by 0.90-0.99 power factors, instead of 0.95? Or keep the 0.95 for the main test? Consider it, both choices are ok").** With every load at 0.95, Q was P times one number: the passive data fix each line's r + x tan(phi), not r and x apart, and in the A set an order that changes P alone (a battery at unity power factor, finding 3) was predicted at 0-17% of its voltage response (`diagnostics/pf_split_check.py`; FLEX_MODEL.md section 9). My choice: the main test draws each meter's power factor per hour, uniform on 0.90-0.99 (`main_cases.PF_RANGE`), as E15's feeders already did (`feeder_case.PF`); then the same orders are predicted at 86-96%. (A first step, 72ee8bf, drew one fixed factor per home; the user then asked: "Check if there are any problems like this now, repair them". A fixed factor still left each home's own service cable showing only r + x tan(phi); per meter and hour removes that and matches E15. At the ordering meter itself the prediction stays loose either way (44-117%), in the M set too: the service cable's drop is small against the meter's voltage noise, a measurement limit, not a hidden split; FLEX_MODEL.md section 9.) A deferrable device draws Q at 0.95, a battery none. Every load at 0.95 is the labelled sensitivity. The audit for problems like this also found `battery_replay.py` (F1) and `probed_baselines.py` (E13) rebuilding each case from its name at a fixed length and the current factors; they now take the row's rung hours and factors, and F1 reads any 5 + 1 rows (`--rows`). What it changes:
- Every case's passive data (Q and the voltages). Every row so far ran at 0.95 (E1, E2, E4's 8 + 0 and 6 + 0, E5, E7's x + 0, E10, E11, the 0.95 stage 1): they are the 0.95 sensitivity, kept as they are; the main x + 0 runs again on the new data beside each x + 1 (stages 1-4).
- Stage 1 again on the new data (first started 17:13 UTC on the one-factor-per-home data, 72ee8bf, and restarted on the per-hour factors): 6 + 0 on all 16 seed-81 cases (SB and X240 with the builders), the 16 starts rebuilt (120 h), the 16 new 5 + 1 days; the gate compares them case by case (`ladder_accuracy.py --passive`). The 0.95 stage 1 was stopped at 13 starts and 2 of the 4 fuse cases' 6 + 0 (its rows in `~/runs/G` stay, 0.95), and so were E7's 0.95 starts behind it (not begun).
- E7: the registration amendment, recorded before any E7 row is read, names the second freeze and the new data; E7's x + 0 runs again on all 24 cases (8 + 0 and 6 + 0, with SB and the builders). Its 0.95 rows stay unread until the main E7 is read; then they are its 0.95 sensitivity.
- Stage 3: 8 + 0 and 6 + 0 on all 48 development cases (these serve E1 and E2's passive tables too), not only the 17 fuse cases. Stage 4: E10's variants again on the new data. About 20 more server hours in all.
- `battery_replay.py` (F1) and `probed_baselines.py` (E13) now rebuild a row's case with its rung's `hours` and `pf`, as `day_replay.py` and `wrong_cert_check.py` do (rows before 2026-12-06: their old length and 0.95).
- E10's three passive groups at 0.95 (days3, noise2, noise4, seeds 82-83, 25-27 of 32 done at 17:00 UTC) run to their end: 0.95 rows. Ended by 20:34 UTC: noise2 and noise4 32 of 32; days3 26, with 6 failed (A2p and M2p of seed 82, A2p of seed 83: `saturated_sigma2` divides by zero degrees of freedom, since 72 hours of 74 meters leave the saturated model as many free terms as data). Stage 4's 3-day point meets the same limit on the 74-meter cases.

**Stage 1 result (2026-12-06 20:23 UTC, 92f038f; rows in `phaseG/`, tables `phaseG/g1_ladder.txt`, `g1_fuse.txt`, `g1_aims.txt`).** pytest 471 passed, equivalence 7 of 7. The gate passed: against the new 6 + 0, MAST accuracy per case A 8 equal, M 7 better and 1 equal (sign test p = 0.008); no wrong certificate (every false cabinet line checked: start 7, day 3, 6 + 0 4, none certified); no quarter-hour above the fuse before probing on the new data (0, M's PCCs too), none caused or worsened, 0 kWh cut (the highest load plus order 11.6 kW). MAST accuracy 6 + 0 -> 5 + 1: A 99.8% -> 99.8%, M 95.4% -> 99.0%; right paths A 99.4% -> 99.4%, M 71.5% -> 77.3%; certified cabinet lines 3 -> 5 of 10 (A), 0 -> 4 of 10 (M); SB at 6 + 0 56.4%, the best builder 12.4%. Hourly aims (`attention_check.py`): 67 questions settled right, 2 wrong; no hour with a false leader; 18 true laterals added, no false one; realised evidence 0.22 of predicted. Two cases lost right paths while gaining MAST: M2s_0 (61 -> 32: meter 53 outside its 36-meter cabinet line already in the start; the day fixed two laterals but not it) and M1_1 (49 -> 15). In M1_1 the day itself made the error: at the day's end, `node_probe2.finish`'s root swap on the kept leader replaced the right 37-meter cabinet line by the same line without meter 27 for a score gain of 0.004, while the polish and the keep rule at the day's end need m = 4.6 (`PREV_POLISH`, `KEEP_MARGIN`); the question "L17 meter 27" had stayed open all day (gap 1.74 -> 0.52, never led). The same margin-free swap acted at two more day ends, A2p_1 and M2p_1, each adding the one missing meter to a cabinet line (both trees then fully right), for gains of 1.73 and 1.25 (rebuilt days, the same trees as the rows). A margin of m on that swap would undo all three: M1_1 back to 52 of 52, but A2p_1 to 73 against its 6 + 0's 74 (a gate failure) and M2p_1 to 73; a margin between 0.004 and 1.25 would be tuned on these three days. The swap is Algorithm 1's own step (the 6 + 0 tree takes it at any gain too), so the stage-1 commit is left as it ran. **Tagged** `freeze-20261206` on 92f038f at 01:50 UTC on 2026-12-07 (the user, after the root swap was explained: "Yes, tag it"); E7's registration amendment is in phase C above.

**Phase H: stages 2-4 as queued (started 2026-12-07 02:01 UTC).** The queue is `~/runs/H/phaseH.sh` (copy: `phaseH/phaseH.sh`). It runs from `~/Topo4` at `freeze-20261206` (clean, with the three links) and writes its rows and logs to `~/runs/H/`. It has 62 groups, each one command of an existing tool, and keeps at most 30 workers busy (phaseB.sh v7's rule). The list order is the priority:
- *Stage 2, E7,* as the registration amendment says: 8 + 0, 6 + 0, and 5 + 1 from starts rebuilt from 120 hours. Then the wrong-certificate check.
- *Stage 3, seeds 81-83:*
  - x + 0: `run` at 8, 7, 6 (seeds 82-83) and 5 days. These rows also give SB and the builders, and serve E1, E2 and E10.
  - x + 1: 7 + 1, 6 + 1, 5 + 1 (seeds 82-83) and 4 + 1. Each is a start rebuilt from 24x passive hours, then the day (`day_replay.py starts cases:dev:...`, then `day_replay.py`), and each is read against its (x + 1) + 0.
  - Seed 81's 6 + 0 and 5 + 1 are stage 1's (`~/runs/G2`).
  - 4 + 1 and 6 + 1 use the same tools as the other rungs rather than the plan's `full`. The day is the same (`probe_cert.split_rung`), and the start's fates are recorded.
  - E5's day uses the standalone (`run_case.py --probe --hidden P,0.10,homes`, the same 12 cases). Its rung is now the registered 5 + 1 against 6 + 0, not phase B's 7 + 1.
  - E4b, reduced: equal weights (`weight_parts.py ... none`), ATTACH=0 and +flat_world, each replayed from stage 1's seed-81 starts, so only the day differs from `g1_x5_s81`.
  - E13 on every new x + 1 row.
  - F1 (arms soc and fixed) on the M set's 5 + 1 days of seeds 81-83, and on E7's.
  - The wrong-certificate check on every stage-3 row.
- *Stage 4:*
  - E10: 4 and 3 days (seeds 81-83; 5-8 days come from stage 3). Noise 0.5, 2 and 4 times on seeds 81-83, and 8 times on seed 81, all at 8 days.
  - E11: seeds 84-86, 8 + 0, 6 + 0 and 5 + 1.
  - E14 on seed 81, from stage 1's starts, so only the day differs from `g1_x5_s81`:
    - the question's value 2 000, 5 000 and 80 000 CNY: the starts with that value in their budget (`jq`). The plan's `full` would have rebuilt the starts.
    - `+share20`, `+share60`, `+price05` and `+price2`.
    - 6 + 2 and 5 + 3 (`full --splits 2,3`, its 8 + 0 rows copied from `d_8d_s81`).
- *Not run:* 3 + 1. It is not in the approved stage-3 list, and a 72-hour start cannot be identified on the 74-meter cases (E10 days3).
- *Restart rule:* a group that ends with an error is started once more with the same command (rows resume by case), then reported as failed.
- *Checks before the launch:* E13's tool ran on one stage-1 row (`~/runs/H/test/`, exit 0). F1's tool started on one stage-1 M day and was still running at the launch; it ended at 02:33 UTC with exit 0 (arm soc, M1_0 s81: complete trace, the control check ok, 1962 s; a tool check, not a result).
- *Timing:* E7 comes first, in about 3 hours. The whole queue is about 1 100 job-hours, roughly 40 server hours.
- *Restart, 2026-12-07 05:45 UTC (`phaseH2.sh`, copy `phaseH/phaseH2.sh`; the same 62 groups and commands).* Two faults of the queue, neither in a method or a row:
  - E5's day failed twice within a minute (exit 123): the standalone reads its own `standalone/data/edp_profiles.npz`, which a new checkout lacks (git-ignored; a fourth link besides data, outputs and the PV csvs). `setup_data.py` copied it into `~/Topo4` (md5 equal to the study's file; the PV csvs equal), and the group is pending again. No E5 case had started.
  - E7's 8 + 0, 6 + 0 and 5 + 1 ended at 04:53 UTC, but its wrong-certificate check (8 workers) did not start: whenever 6 workers came free, the next 6-worker group took them, so 8 never did. The same held the 8-worker rungs (7 + 1, 6 + 1, 5 + 1, 4 + 1 of seeds 81-83) behind later 6-worker x + 0 groups. phaseH.sh's process (only it, by PID) was stopped; its six running groups went on and were adopted by `phaseH2.sh`, which starts no later group while an earlier ready one does not fit (strict priority).
- *Second restart, 07:46 UTC (`phaseH3.sh`, copy `phaseH/phaseH3.sh`).* At 07:42 UTC 39 processes were busy on the 32 cores (load 38.9). The count of busy processes lets a group's tail free its slots, but a group that opens a second pool takes them back: a rung (its starts, then its day), a wrong-certificate check (one pool per file), e14_k23. Four 8-worker rungs and two 6-worker groups were running, 44 declared workers on 30 slots. `phaseH3.sh` counts such groups at their declared workers while they run (the other groups as before) and adopted the six running groups; nothing new starts until the count allows. One group added: `e7_wrong_recheck`, E7's wrong-certificate check once more within the slots.
  - *Exposure.* The time limits are wall-clock, and they bind: of E7's X240 node MIQPs, 48 of 1 816 stopped at their 240 s limit (M 8 + 0 14, M 6 + 0 31, A 6 + 0 3), and 361 of 555 probing hours' order solves stopped at theirs. More declared workers than slots ran in phase H from 03:08 UTC (d_8d_s81 started while E7's M 5 + 1 was in its starts' tail; its day pool began at 03:19), so E7's M and A x + 0 and 5 + 1 days may have run with fewer cycles than stage 1's; the load was not logged (24.6 at 04:32 UTC). e7_wrong (06:04-06:24) ran while more workers were declared than slots: a crowded certify can only certify less, which could hide a wrong certificate but not make one; hence the recheck. Stage 3's x7_s81-s83 and x5_s82 run partly above the cores until F1's E7 replay and d_5d_s83 end.
  - *E7 rerun, 08:12 UTC (`phaseH4.sh`, copy `phaseH/phaseH4.sh`; the user, 2026-12-07: "Yes, rerun E7").* phaseH3.sh restarted the same way (its scheduler process only, by PID; the five running groups adopted), scheduler and count unchanged, with seven groups added last in the queue: E7's six groups with the same commands, files `e7r_*` (5 + 1 with its starts rebuilt again, 8 + 0, 6 + 0, both pools), then the same wrong-certificate check on them (`e7r_wrong`). Same cases, days, noise and seeds, so a row that differs from E7's can differ only through a solve that stopped at its wall-clock limit. To be compared with E7 row by row (trees, MAST, F1, certificates, aims) when it ends. A reproducibility check only: E7's rows and result stand as recorded, and nothing in the rerun changes the frozen method.

### Phase I: a candidate third version, X240S (the root split step; the user, 2026-12-08: "Yes, build it")

Recorded before any X240S run. Development seeds 81-83 only; E7's seeds (91-92) are never used here. X240 stays the
frozen version (`freeze-20261206`) until the user decides otherwise.

- *Why.* HA1b and HA1c (phase H, above; `phaseH/search_analysis.md` 8.6-8.7): the search's own failures sit at the
  large root lines (10+ meters at depth 0: 22% of them false, holding 16 of the 22 compromise lines), mostly on the
  parallel-cabinet layouts (M2p, A2p) and M1. There a compromise line across two sibling cabinet lines blocks both,
  because the pair pays only together and no one-line step reaches it. SP (the split proposal, `end_strategies.py`,
  run on the delivered trees) changed 3 of the 192 development trees, all better (+61 meters), none worse, but it was
  tried only at the root's largest line and after the fact (the probing day planned from the unsplit start).
- *What X240S is.* X240, then after the end steps (root swap and polish, prune, the decided step) the **root split
  step** (`node_probe2.split_step`; settings `identify.Settings.root_split`, `split_min` = 10, `split_d` = 2,
  `split_seconds` = 960, `split_threads` = 4, SP's T3b settings): every root line of 10 or more meters in the tree,
  largest first, once each, is taken out, and one node MIQP (`search.split_miqp`, SP's solve moved into the method
  unchanged) chooses two lines in its place among the root's children, both used, their union within 2 children of
  the line taken out (each pays the wide-node price at a root of more than 9 children, as in the node MIQP). When the
  pair lowers H, the passes run from the tree with the pair (`identify.passes`), then the end steps again; the result
  is kept when its H is lower than the tree's before the step (the root swap's rule). Lines the step makes are not
  split again in the same call. Inside probing (`node_probe2.refit`), the rung's start and each day end's Algorithm 1
  run the same step on Algorithm 1's own tree; a day leader kept by the keep rule (beaten by less than m) is not split.
  The rows record each line tried (`root_split`: meters, root children, status, seconds, the pair, dH, kept).
- *Runs (server, a new checkout at the commit that holds this entry; the same commands as phase H's stage 3 with
  `--arms X240S` and the arm named in `day_replay.py`'s `cases:` spec):*
  - **I1, seed 81 first:** x + 0 at 5, 6 and 8 days (`main_cases.py run --loads edp --layouts A1,A2s2,A2p,N0,M1,M2s,M2p,M0
    --per-seed 2 --limits mid --budget 12,2000,30000,20000 --arms X240S --seeds 81 --days D`), and 5 + 1
    (`day_replay.py starts cases:dev:A1,A2s2,A2p,N0,M1,M2s,M2p,M0:81:2:X240S ... --days 6`, then the day from each
    start). SB and the builders are not rerun: the step changes neither.
  - **I2, seeds 82 and 83:** the same, after I1 is read. Then the wrong-certificate check on every X240S row.
- *How it is read.* Case by case against X240's rows of the same cases and days (`d_5d_s8x`, `g1_6d_s81` and
  `d_6d_s82-83`, `d_8d_s8x`, `g1_x5_s81` and `x5_s82-83`): MAST accuracy first, then right paths, the share behind
  cabinets, F1, extra lines; certificates; per layout as well as pooled. The split records tell the step's changes from
  run-to-run variation: a tree that differs where no split was kept is the time-limited solves' variation (CF1, CF2).
  Also the step's time per tree.
- *The gate for proposing a third freeze (the user decides):* over the 192 development trees (5 + 0, 6 + 0, 8 + 0,
  5 + 1), no tree where a split was kept loses MAST meters against X240's tree of the same case; no wrong certificate;
  and 5 + 1 against 6 + 0 case by case under X240S is no worse than under X240. If it passes and the user agrees: a
  third freeze (a tag), and a confirmation registered before it runs on new test seeds 93-94. E7's result on X240
  stays as reported.

#### I1 results, seed 81 (2026-12-09; rows in `phaseI/`, the case-by-case table `phaseI/compare_s81.md`)

Run 02:39-06:08 UTC on the server from a checkout at 606b9bc, 12 workers per group; every run ended with exit 0. Against
X240's rows of the same 16 cases and days (MAST kept = meters in the agreement with the truth, of 996):

| tree | MAST kept, X240 -> X240S | cases better / equal / worse | split kept on (MAST X240 -> X240S) | right paths | wrong certificates |
|---|---|---|---|---|---|
| 5 + 0 | 931 -> 953 (93.5% -> 95.7%) | 2 / 14 / 0 | A2p_0 (73 -> 74), M2p_1 (48 -> 69) | 724 -> 750 | 0 -> 0 |
| 6 + 0 | 972 -> 973 (97.6% -> 97.7%) | 1 / 15 / 0 | M2p_0 (73 -> 74) | 851 -> 877 | 0 -> 0 |
| 8 + 0 | 962 -> 985 (96.6% -> 98.9%) | 1 / 15 / 0 | M2p_1 (46 -> 69; right paths 21 -> 67) | 931 -> 977 | 0 -> 0 |
| 5 + 1 start | 931 -> 953 | 2 / 14 / 0 | the same two as 5 + 0 | 724 -> 750 | 0 -> 0 |
| 5 + 1 | 990 -> 989 (99.4% -> 99.3%) | 0 / 15 / 1 | A1_1 (52 -> 52) | 880 -> 849 | 0 -> 0 |

- *The gate on seed 81: passed.* The 6 trees where a split was kept: 5 better, 1 equal, none worse. No wrong
  certificate in any X240S row (`wrong_81.log`). 5 + 1 against 6 + 0: X240 better on 7, equal 9, worse 0; X240S better
  on 6, equal 10, worse 0.
- *The one loss, M2p_1 at 5 + 1 (74 -> 73), is not a kept split in that tree:* the day end's step tried both root
  lines and kept neither (each pair raised H by 6.0). The step acted on the start (48 -> 69, kept), and the day from
  that start ended with meter 61 at the root instead of in its true 31-meter cabinet line (so the 31 meters behind that
  line take a wrong path: right paths 74 -> 43). Truth as candidate: in both versions the true move was an open
  question for most of the day ("L25 / L26 / L27 meter 61", toward the truth by one meter), and in neither version did
  any hour's order drive meter 61. X240's day-end refit happened to place it right; X240S's did not. A near tie the
  probing day leaves unsettled in both versions, not an effect of the step.
- *Time.* The step's solves took 1.4 h (5 + 0), 0.6 h (6 + 0) and 0.6 h (8 + 0) over the 16 cases, and 1.3 h in the
  rung's starts plus 0.2 h in the day refits: about 2-5 minutes a case. 7 of the 77 solves ran to the 960 s limit, all
  at roots of 18 or more children (A1_0, M1_0 and M2p_1 at 5 days, M2p_1 at 8 days); the others took a median of 30 s,
  642 s at most. (A kept split's seconds include its passes and end steps: 1435-1592 s on M2p_1.)
- *Next:* I2 (seeds 82 and 83) started at 06:13 UTC, 8 workers per group.

#### I2 results and the gate over all 192 development trees (2026-12-09; `phaseI/compare_all.md`)

I2 ran 06:13-09:32 UTC from the same checkout (8 workers per group); every run ended with exit 0, and no X240S row
holds a wrong certificate (`wrong_82_83.log`). Seeds 82 and 83 alone: 5 + 0 1886 -> 1894, 6 + 0 1945 -> 1945, 8 + 0
1981 -> 1981, 5 + 1 1980 -> 1975 of 1992. All three seeds (48 cases per tree, MAST kept of 2988):

| tree | MAST kept, X240 -> X240S | cases better / equal / worse | trees where a split was kept |
|---|---|---|---|
| 5 + 0 | 2817 -> 2847 (94.3% -> 95.3%) | 3 / 44 / 1 | 2 (both seed 81) |
| 6 + 0 | 2917 -> 2918 (97.6% -> 97.7%) | 1 / 47 / 0 | 1 |
| 8 + 0 | 2943 -> 2966 (98.5% -> 99.3%) | 1 / 47 / 0 | 1 |
| 5 + 1 start | 2817 -> 2847 | 3 / 44 / 1 | 4 |
| 5 + 1 | 2970 -> 2964 (99.4% -> 99.2%) | 0 / 45 / 3 | 1 |

**The gate is not passed.** No wrong certificate (passed), but:

- *A kept split lost MAST meters:* the 5 + 1 rung's start on A2p_1 s83, 67 -> 64. The step took a 38-meter root line
  (22 root children; the solve ran to its limit) and kept the pair 15 + 31 (dH -21.7). The 31-meter line is the true
  one; the 15-meter line is the true 22-meter cabinet line less 7 meters (16-18, 45-48), where X240's tree holds an
  18-meter line (the true 22 less 45-48). The two final trees are a near tie in H: on the 5 days' data, H(X240S's
  tree) = 4464.98 against H(X240's) = 4466.18, so the method's own objective prefers the less accurate tree by 1.2
  (less than m = 4.6). X240S's own 5 + 0 run reached the same 64-meter tree with no split kept (the time-limited solves'
  run-to-run variation), so the step found the lower-H tree, not a wrong one. The data of 5 days cannot tell the two
  apart; at 6 and 8 days both versions hold 67 and 74.
- *5 + 1 against 6 + 0 is worse than under X240:* X240 is worse on 0 of 48 cases. X240S is worse on 2: A2p_1 s83
  (64 < 67, the start above carried through the day: the day asked in one hour and kept its leader) and N0_1 s83
  (53 < 55). N0 has no root line of 10 or more meters, so no split was tried anywhere in that case: the two versions'
  starts are the same tree, the day's hourly orders differ, and X240S's day-end refit misses the true 3-meter line
  40-42 (run-to-run variation, not the step).
- *The third 5 + 1 loss,* M2p_1 s81 (74 -> 73): meter 61 never driven in either version (I1 above).

What the step did, apart from the variation: it repaired the known search failure (M2p_1 s81: 5 + 0 48 -> 69, 8 + 0
46 -> 69) and two 1-meter cases (A2p_0 s81 5 + 0, M2p_0 s81 6 + 0): +46 meters. On seeds 82 and 83 it kept a split
only in two rung starts (A2p_1 s83 above; M2p_0 s83, 67 -> 67). The largest tree-level changes on seeds 82-83 are
run-to-run variation with no split kept (A2p_1 s82 5 + 0 57 -> 68; A2p_1 s83 5 + 0 67 -> 64; N0_1 s83 5 + 1 55 -> 53).
By the rule recorded above, no third freeze is proposed from phase I; X240 (`freeze-20261206`) stays the frozen
version, and the user decides what follows.

*Why the gate failed (`phaseI/failure_analysis.md`, the user's request of 2026-12-09):* each of the three losses is a
placement the data cannot settle, never a kept split with a higher H. On each tree's own data the delivered and the
more accurate tree differ by 0.02-1.25 in H (M2p_1 s81 meter 61; A2p_1 s83's 3-meter line 16-18, which the 5 days
prefer at the wrong place), or the true line is worth less than m (N0_1 s83's 3-meter line 40-42: 3.56 after
X240S's probing day, 8.13 after X240's). Run-to-run variation decides such ties. Probing does not aim at them: a
held line is never questioned, a one-meter placement loses each hour to larger questions, and a truth that needs
several lines at once is no question.

*Decision: phase I closed (the user, 2026-12-09 13:12 UTC: "Yes, keep X240").* X240 (`freeze-20261206`) stays the
frozen version. X240S is not adopted: it stays in the arm table as a development candidate, and its rows stay in
`phaseI/` as the record. No third freeze is made, and test seeds 93-94 stay unused. The probing gaps above are
findings only; nothing is adopted from them.

### Phase J: E2, E6's cables and E3's reference on the main data (the user, 2026-12-10: "Yes, rerun them")

Every paper table except three rests on rows of the second freeze on the main data (each meter's power factor drawn
per hour from 0.90-0.99). E2 (the ablations), E6's cables at 0.5 and 2 times and E3's reference XC ran only in phase
B, on the 0.95 data. Algorithm 1 did not change at the second freeze, so those rows are valid as a labelled 0.95
sensitivity, but E2's table would then be the paper's only main table on other data. Phase J runs the same three
studies again with phase B's commands, from `~/Topo4` at `freeze-20261206`, with `--days 8` as phase H's `d_8d` rows,
which are their baselines (the same cases, days, noise and seeds, so only the arm or the cables differ):
- *E2:* XD, XG, X1, XN, XW, XE, X0 on seeds 81-83 (48 cases each), case by case against `d_8d_s81-83`'s X240.
- *E6, cables:* SB and X240 with the cabinet cables' resistance at 0.5 and 2 times, seed 81, against `d_8d_s81`.
- *E3's reference:* XC (up to 3600 s per node MIQP and flip test) on the 12 side-by-side cases (A2p, M2p, seeds
  81-83), against `d_8d`'s X240.
- *Then* `wrong_cert_check.py` on every new row (every arm with a certificate).

About 380 jobs and 125 job-hours (phase B's times). The queue is `~/runs/J/phaseJ.sh` (copy `phaseJ/phaseJ.sh`):
phaseH5.sh's scheduler (strict priority, failed groups started once more), with one change: the server is shared
with E15's runs (`~/runs/E15`, not touched), so every other busy python process counts against the 62 slots, and the
busy processes stay within the 64 vCPUs (the time limits are wall-clock). Read as phase D's tables: MAST accuracy
first, then right paths, behind cabinets, cabinet lines found / certified, F1, extra lines, wrong certificates and
minutes, each arm case by case against X240 (better / worse / equal, sign test). The 0.95 rows (`~/runs/B/e2_*`,
`e6_cable*`, `e3_xc`) stay as they are, the 0.95 sensitivity. Nothing in the method changes.

#### Phase J results (2026-12-11; rows, logs and printed tables in `phaseJ/`)

The queue ran from 10:59 UTC on 2026-12-10 to 00:28 UTC on 2026-12-11 beside E15. Every group ended "exit 0"; none
failed or was restarted (380 trees). The tables are `diagnostics/arm_compare.py` against phase H's `d_8d` rows
(`phaseJ/e2_compare.md`, `e6_cables_compare.md`, `e3_xc_compare.md`), each beside the same comparison on phase B's
0.95 rows (`*_095.md`, from `runs_mirror/runs_final.tgz`). `wrong_cert_check.py` (`phaseJ/j_wrong.log`): no wrong
certificate in any of the 380 trees (false cabinet lines XD 3, XG 5, X1 3, XN 4, XW 4, XE 11, X0 2, cables 0.5 times
5, 2 times 0, XC 3; none certified).

*E2, seeds 81-83, 48 cases, 8 + 0* (X240 is Table I's development rows of seeds 81-83). Last two columns: X240
against the arm, case by case on MAST accuracy, and the one-sided sign test p that the part helps.

| arm | part off | MAST accuracy | right path | behind cabinets | cabinet lines found / certified (of 60) | mean F1 | extra lines | minutes | X240 better / worse / equal | p |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| X240 | none (proposed) | 98.5% | 95.3% | 92.3% | 56 / 27 | 0.991 | 5 | 12 | - | - |
| XD | the decided step | 98.6% | 95.4% | 92.5% | 56 / 27 | 0.991 | 6 | 15 | 0 / 2 / 46 | 1 |
| XG | the node MIQP (greedy union) | 98.5% | 93.7% | 89.3% | 54 / 27 | 0.989 | 7 | 8 | 1 / 1 / 46 | 0.75 |
| X1 | the vote pool (1 vote) | 99.2% | 96.0% | 93.4% | 57 / 26 | 0.990 | 6 | 30 | 1 / 1 / 46 | 0.75 |
| XN | selection | 98.4% | 94.3% | 90.4% | 55 / 27 | 0.990 | 6 | 16 | 1 / 0 / 47 | 0.5 |
| XW | swaps | 98.4% | 94.6% | 90.9% | 55 / 27 | 0.990 | 6 | 9 | 1 / 0 / 47 | 0.5 |
| XE | the end steps | 98.5% | 87.3% | 77.8% | 48 / 26 | 0.982 | 17 | 14 | 5 / 2 / 41 | 0.227 |
| X0 | the wide-node price | 99.3% | 96.9% | 95.0% | 58 / 27 | 0.992 | 4 | 14 | 0 / 1 / 47 | 1 |

Where the trees differ from X240's (meters kept in the MAST; equal on every other case):
- XE: X240 better on A2p_0 s83 (74 against 73), A2p_1 s83 (74 / 73), A2s2_1 s83 (68 / 67), M2p_1 s83 (72 / 71) and
  M2s_1 s82 (67 / 66), each with one or both cabinet lines lost (cabinet lines found 5 / 0 / 43, p = 0.031). XE is
  better on N0_0 s83 (55 / 53) and M2p_1 s81 (48 / 46). A lost cabinet line costs one meter of MAST but up to 53
  right paths, so XE's MAST accuracy equals X240's while its right paths are 8 points lower.
- XN: A2p_1 s81 (71 / 74, one cabinet line lost). XW: M2p_0 s81 (71 / 74, one cabinet line lost). XG: M2p_1 s83 (53 /
  72, both cabinet lines lost) and M2p_1 s81 (65 / 46). X1: A2p_1 s82 (72 / 74) and M2p_1 s81 (69 / 46). XD: M2p_1 s82
  (74 / 72; the decided step dropped a true line there) and M2s_1 s81 (67 / 66, with one more extra line). X0: M2p_1
  s81 only (69 / 46, both cabinet lines found).
- M2p_1 s81 is Table III's development search failure at 8 + 0 (X240 keeps 46 of 74, both cabinet lines missed).
- *Correction (2026-12-11, phase L).* X0 took the wide-node price out of line generation and the pair swap only:
  prune (an end step) kept it, since `main_cases.prune` charged a fixed gamma 0.5 whatever the arm's `node_gamma`.
  So X0 reads "no wide-node price in the search", not "no wide-node price". Phase L's XSF takes it out of prune too.
  Four arms leave it (X0 69, X1 69, XG 65, XE 48), while XC, with an hour per solve, keeps X240's tree (below). A
  different search path can leave the trap; more time on the same path does not. One fragile case decides nothing,
  as in seed 81's 0.95 E2 (M2p_1 varied between runs of X240 itself).

Each part, on the main data and on the 0.95 rows of the same 48 cases:
- *End steps:* needed for the cabinet lines. Without them 8 fewer cabinet lines are found, right paths are 8 points
  lower and extra lines 17 against 5. At 0.95: X240 better 4 / 1 / 43, cabinet lines found 55 against 49.
- *Node MIQP, selection, swaps:* each costs one or two cases a cabinet line, and XG wins only the fragile case; no
  part is significant alone (p 0.5-0.75; at 0.95 X240 better 2 / 0, 2 / 1, 2 / 0). XG and XW take 8 and 9 minutes a
  case against 12.
- *Vote pool of 3:* one vote is equal or better on MAST accuracy on both data (99.2% against 98.5%; at 0.95 99.1%
  against 99.0%, 1 / 0 / 47) but takes 30 minutes a case against 12 (26 against 11). The pool is there for time, as
  registered.
- *Decided step:* no gain in MAST accuracy on either data (XD better 2 / 0 / 46; at 0.95 3 / 1 / 44). Its aim holds:
  it drops lines that gain less than m (1 true and 1 false here), and leaves 5 extra lines against 6 (9 against 11 at
  0.95).
- *Wide-node price:* at 0.95 X0's tree equals X240's on all 48 cases. On the main data the only difference is the
  fragile M2p_1 s81. Without the price the passes add 38 false lines against 27 (73 true against 72), and the later
  steps remove them.

*E6, the cabinet cables, seed 81, 16 cases* (1 time is `d_8d_s81`):

| arm | cables | MAST accuracy | right path | behind cabinets | cabinet lines found / certified (of 20) | mean F1 | extra lines | minutes |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| X240 | 0.5 times | 77.2% | 56.6% | 23.0% | 5 / 0 | 0.961 | 5 | 33 |
| X240 | 1 time | 96.6% | 93.5% | 88.2% | 18 / 8 | 0.988 | 1 | 14 |
| X240 | 2 times | 99.1% | 98.4% | 97.1% | 20 / 20 | 0.993 | 0 | 13 |
| SB | 0.5 times | 51.9% | 43.9% | 0.0% | 0 / - | 0.958 | 1 | 5 |
| SB | 1 time | 58.9% | 41.1% | 0.0% | 0 / - | 0.951 | 5 | 5 |
| SB | 2 times | 68.1% | 54.1% | 20.3% | 4 / - | 0.956 | 7 | 6 |

X240 at 1 time is better than at 0.5 times on 9 cases, worse on none (7 equal, p = 0.002); 2 times is better than 1
time on 1 case (1 / 0 / 15). X240 is better than SB at each scale (12 / 0 / 4, 8 / 0 / 8, 10 / 0 / 6). The cabinet
lines are seen through their cable's resistance: at half of it 5 of 20 are found and none is certified, at twice it
all 20 are found and certified. The 0.95 rows give the same picture (X240 75.1%, 98.8%, 99.1%; cabinet lines 3 / 0,
19 / 6, 20 / 20).

*E3's reference XC, the 12 side-by-side cases:* XC's tree equals X240's on all 12 (MAST accuracy 96.3% for both,
cabinet lines 20 / 4 of 24, 3 extra lines), at 48 minutes a case against 21 (M2p_1 s81: 283 against 51). The 0.95
rows give the same (98.3% for both, all 12 equal, 27 against 17 minutes). The node MIQPs' time limits change no tree,
so none of these errors comes from a stopped solve.

Nothing here changes the method: X240 stays frozen (the user, 2026-12-09: "Yes, keep X240"). E2's main-data table is
paper Table IV (`paper/tables_frozen.tex`). The cables and XC are in `phaseH/PAPER_TABLES.md`.

### Phase K: the simpler version XS (the user, 2026-12-11: "Yes, set the rule")

*Why.* Table IV shows two parts of X240 that no longer change the accuracy at 8 days: the wide-node price (X0 better
0 / worse 1 / equal 47 against X240, MAST accuracy; the same tree on all 48 at 0.95) and the decided step (XD 0 / 2 /
46). The user: X240 has more heuristics and gains nothing from them; if a simpler version is as good, use it. Both
parts were added against false lines while one line cost about 2.7 in H:
- the wide-node price on 2026-11-28 (N2b, the extended BIC: on 240 test feeders wrong additions 66 -> 22, wrong
  additions in the controls 8 of 48 -> 0, right additions 81 -> 78);
- the decided step on 2026-12-02 (`ALGORITHM1_REVISED.md`), in place of the whole-tree flip test the user dropped that
  day; E2 on seed 81 (2026-12-03): without it MAST accuracy 95.3% against 99.0% (10 / 1 / 5, p = 0.006), 18 extra lines
  against 1.

Since p_s = 2 (frozen 2026-12-04) a line costs about 7.3. E9 saw the decided step drop 1 false line where it had
dropped 16, and in phase J it drops 1 true and 1 false line over all 48 trees; the false lines the passes add without
the price (38 against 27) are removed by the later steps. The vote pool stays out of this: it is there for time and
for the first tree's proof (X1: 30 minutes a case against 12; 46 of X1's 48 first-tree solves ran to the 900 s limit,
against 95-224 s with 3 votes). E2 took one part off at a time and only at 8 days, so whether both can go, and at
fewer days, is not measured. Phase K measures it.

*What runs.* Arm XS (section 2): X240 with `node_gamma = 0` and `decided_step = False`. Algorithm 1 only, on passive
days: seeds 81-83, the 16 cases each, at 8, 6 and 5 days (144 trees), with phase H's command (`main_cases.py run
--loads edp --layouts A1,A2s2,A2p,N0,M1,M2s,M2p,M0 --per-seed 2 --limits mid --budget 12,2000,30000,20000 --arms XS
--days 8|6|5`), from a checkout of `freeze-20261206` plus only the arm's line in `main_cases.py` (branch
`exp/xs_20261211`, one commit), so only the two parts differ from the frozen X240. Seed 81 first (48 trees); if it
shows a defect (a failed run, a wrong certificate) the run stops and is reported. Otherwise seeds 82-83 follow, then
`wrong_cert_check.py` on every XS row. The baselines are X240's rows of the same cases, days, noise and seeds at the
frozen commit: 8 + 0 `phaseH/d_8d_s81-83`, 6 + 0 `phaseG/g1_6d_s81` and `phaseH/d_6d_s82-83`, 5 + 0
`phaseH/d_5d_s81-83`. The 5-day point is 5 + 0 (Algorithm 1 on 5 passive days, phase H's command), not the 5 + 1
starts, so that all three points are the same command.

*The rule (recorded 2026-12-11, before any XS row exists).* Read at each day count (8 + 0, 6 + 0, 5 + 0) on its 48
cases, XS against X240 case by case (`arm_compare.py`), MAST accuracy first. XS passes when all four hold:
1. at every day count, XS is worse on MAST accuracy on no more cases than it is better (ties count for XS: the simpler
   version wins a tie);
2. at every day count, XS finds at least as many cabinet lines as X240;
3. no XS row holds a wrong certificate;
4. XS is not slower: its mean minutes a case at each day count at most 1.25 times X240's (wall-clock on the shared
   server varies with the load: in phase J X0 and XD took 14 and 15 minutes against X240's 12 with nearly the same
   trees).

X240 stays when any of them fails. Right paths, behind cabinets, F1, extra lines and the steps table are reported
beside the rule but do not decide it; if XS passes with clearly more extra lines, that is said with the result.

*What follows.* If XS passes, it is a candidate third version, and adopting it is the user's decision: a third
freeze; Algorithm 2 without the decided step at the day's end and without the attached questions (they are the lines
the decided step drops), defined and checked on seed 81 before the freeze; test seeds 93-94 (seeds 91-92 are seen);
and Tables I-IV, E7 and the probing runs again with XS. If XS fails, X240 stays and the 6 + 0 and 5 + 0 rows go beside
Table IV as the measured reason the two parts stay. Which of the two parts made it fail is not settled by this run
(X0 and XD alone at 6 and 5 days would settle it, only on the user's word).

#### Phase K, seed 81 (2026-12-11; rows, logs and `arm_compare.py` tables in `phaseK/`)

`phaseK.sh` from `~/Topo_K` (the coordinator's new worktree at `exp/xs_20261211`, 8abd4f5, clean; `~/Topo5` was
another session's clone) started 04:42 UTC; the three seed-81 groups ended 05:30 (exit 0, 16 rows each),
`wrong_cert_check.py` found 0 wrong certificates (05:35). Seeds 82-83 run next; the rule is read on all 144 trees.

| days | X240 MAST accuracy | XS MAST accuracy | XS better / worse / equal (p) | cabinet lines found X240 / XS (of 20) | extra lines X240 / XS | minutes X240 / XS | decided step drops in X240 (true / false) |
| ---: | ---: | ---: | --- | ---: | ---: | ---: | ---: |
| 8 | 96.6% | 99.2% | 2 / 0 / 14 (0.25) | 18 / 20 | 1 / 1 | 14 / 12 | 0 / 1 |
| 6 | 97.6% | 98.2% | 4 / 0 / 12 (0.0625) | 16 / 16 | 4 / 4 | 15 / 16 | 4 / 0 |
| 5 | 93.5% | 96.8% | 8 / 0 / 8 (0.0039) | 12 / 12 | 8 / 10 | 25 / 20 | 6 / 0 |

- On seed 81 all four parts of the rule hold at every day count: XS worse on no case, as many cabinet lines or more,
  no wrong certificate, at most 1.07 times X240's minutes.
- Where it differs: at 8 days M2p_1 (71 / 74 against 46, both cabinet lines; the fragile case) and M2s_1 (67 against
  66, one more extra line); at 6 days M0_0, M1_1, M2s_0, M2s_1 (one or two meters each); at 5 days A1_1, A2p_1, M0_0,
  M0_1, M1_0, M1_1, M2p_1 (68 against 48) and M2s_1.
- Why: at fewer days the decided step drops only true lines (4 at 6 days, 6 at 5, no false one), lines whose removal
  costs less than m. Without the wide-node price the passes add more false lines (12, 14, 28 against 9, 11, 20) and
  the later steps remove most of them; at 5 days XS keeps 2 more extra lines.

#### Phase K, all 144 trees: XS fails part 2 at 6 days, X240 stays (2026-12-11; `phaseK/xs_*d_all_compare.md`)

Seeds 82-83 ended 07:12 UTC (exit 0, 32 rows at each day count), `wrong_cert_check.py` found 0 wrong certificates
(07:18), `phaseK: all done` 07:18. XS against X240 on the same 48 cases at each day count (`arm_compare.py`; X240's
rows are the baselines named above):

| days | X240 MAST accuracy | XS MAST accuracy | XS better / worse / equal (p) | cabinet lines found X240 / XS (of 60) | extra lines X240 / XS | mean minutes X240 / XS (ratio) | decided step drops in X240 (true / false) | false lines the passes added X240 / XS |
| ---: | ---: | ---: | --- | ---: | ---: | ---: | ---: | ---: |
| 8 | 98.5% | 99.1% | 3 / 1 / 44 (0.31) | 56 / 58 | 5 / 6 | 12.1 / 11.9 (0.99) | 1 / 1 | 27 / 37 |
| 6 | 97.6% | 98.4% | 14 / 1 / 33 (0.0005) | **49 / 48** | 14 / 16 | 14.3 / 15.6 (1.09) | 12 / 1 | 38 / 47 |
| 5 | 94.3% | 96.7% | 22 / 1 / 25 (3e-6) | 40 / 40 | 29 / 31 | 21.9 / 18.9 (0.87) | 26 / 2 | 61 / 77 |

- **The rule.** Parts 1 (worse on no more cases than better), 3 (no wrong certificate) and 4 (minutes at most 1.25
  times) hold at all three day counts. Part 2 fails at 6 days: XS finds 48 cabinet lines against X240's 49. By the
  rule recorded before any XS row, X240 stays.
- **The one case.** M2p_1 s83 at 6 days: XS's tree holds the second cabinet line (22 meters) with 18 of its meters
  (45-48 left out), so the line counts as an extra line, not found; MAST 66 / 74 against 70. The same case is XS's
  only loss at 8 days (63 against 72; both cabinet lines found, one extra line). At 5 days XS's one loss is A2p_1 s83
  (65 against 67, the same cabinet line found by both).
- **Beside the rule (reported, not deciding).** MAST accuracy favours XS at every day count, most at fewer days (14 / 1
  at 6, 22 / 1 at 5). At 6 and 5 days the decided step in X240 drops 12 and 26 true lines against 1 and 2 false ones.
  Without the wide-node price the passes add 10-16 more false lines, and the later steps remove most of them: XS ends
  with 1-2 more extra lines (6 / 16 / 31 against 5 / 14 / 29). Minutes: about the same.
- **What follows (as written above).** X240 stays; the 6 + 0 and 5 + 0 rows go beside Table IV as the measured result:
  the two parts keep one cabinet line on one case at 6 days and cost MAST accuracy at 6 and 5 days. Which of the two
  parts keeps that line is not settled by this run (X0 and XD alone at 6 and 5 days would settle it, only on the user's
  word).

*The solver check (2026-12-11; the user: "remember to check how the solver working, whether they find the optimal or
satisfying results").* From the rows' `node_solves` (each node MIQP's Gurobi status: 2 proved within MIPGap 1e-4,
9 stopped by its 240 s limit; the gap in H units as CF1: relative gap x hours x meters / 2). `arm_compare.py` now prints
this in its "Solver:" table, so every comparison carries it.

| days | arm | node MIQPs | proved | stopped (of them gap >= m) | gap of the stopped in H, median / max | trees with a stopped solve | first tree, max minutes (limit 15) | wide searches greedy / skipped |
| ---: | --- | ---: | ---: | ---: | --- | ---: | ---: | --- |
| 8 | X240 | 1 450 | 99.2% | 11 (11) | 93 / 331 | 4 | 3.2 | 0 / 0 |
| 8 | XS | 1 390 | 99.6% | 6 (6) | 93 / 125 | 5 | 3.7 | 0 / 0 |
| 6 | X240 | 1 790 | 98.8% | 21 (20) | 68 / 230 | 12 | 3.6 | 0 / 0 |
| 6 | XS | 1 811 | 98.7% | 23 (22) | 72 / 201 | 13 | 3.7 | 0 / 0 |
| 5 | X240 | 2 094 | 96.8% | 66 (65) | 70 / 929 | 21 | 4.2 | 0 / 0 |
| 5 | XS | 2 084 | 98.0% | 41 (41) | 86 / 929 | 19 | 4.8 | 0 / 0 |

- **Most solves are proved.** 97-99.6% of node MIQPs prove optimality, which puts them within about 0.5 H of their
  bound, far inside m. No first-tree MIQP reached its 900 s limit, and no wide-node search fell back to greedy or was
  skipped. The first tree's status is not in the rows; CF1's census found all tree MIQPs proved.
- **The stopped ones are unproved.** 165 of the 168 stopped solves are m or more from their bound in H units, and
  all of them are on nodes with 15 or more children (142 with 20+). They sit on 4-21 of the 48 cases, mostly the
  side-by-side layouts (M2p, A2p) and M2s, and more at fewer days.
- **The deciding case rests on unproved solves.** On M2p_1 s83, both arms' root solves (24-26 children) stopped at
  240 s: at 6 days 157-230 H from their bound in X240 and 130-202 H in XS; at 8 days 131-137 and 90-101 H. CF1 found
  that such stops make a wide case run-dependent (M2p_0 s83: 7 against 2 meters lost on a rerun). So the one cabinet
  line that fails part 2 may come from where the time limit cut the search, not from the price or the decided step.
  This run cannot tell; a rerun of that case could.
- **MAST split by whether every node MIQP proved in both arms** (XS better / worse / equal): at 8 days 2 / 0 / 41
  where all proved and 1 / 1 / 3 with a stopped solve; at 6 days 7 / 0 / 28 and 7 / 1 / 5; at 5 days 9 / 0 / 17 and
  13 / 1 / 8. Every XS loss is on a case with a stopped solve. Many XS wins (18 of 39) are on cases where every node
  MIQP proved in both arms, so those come from the method change, not from the solver.
- A proved node MIQP proves one step, not the whole tree; Algorithm 1 is a search. Whether a better tree exists is
  `error_census.py`'s question (data / margin / search; HA1c did it for X240), and it needs the data, on the server.

### Phase L: the overall test, XSF against X240 (the user, 2026-12-11: "We should do overall test to decide which is the best, otherwise the ablation will be not solid; Test the XS, and check the Phase K's setting")

*Phase K's setting, checked (2026-12-11).*
- **The cases are the same.** On all 144 trees the XS rows and X240's baselines agree on every field except the
  commit: feeder, data, noise, start hour, power factors, budget, p_s, builders' trees and cabinet lines
  (`diagnostics/same_cases.py`, written for this check). The two commits differ only by the arm's two lines.
- **XS was not the simpler version everywhere.** Prune, an end step, kept the wide-node price: `main_cases.prune`
  charged a fixed gamma 0.5 whatever the arm's `node_gamma` (X0 in E2 likewise).
- **The probing day ignored the arm.** Its Algorithm 1 (`node_probe2.refit` at the start and the day's end, and
  `probe_cert.head`) applied the decided step whenever the module switch `DECIDED` was on, and pruned at 0.5. So XS
  in a probing day would have kept the decided step and the attached questions.
- **Phase K's result stands for XS as run** (the price kept in prune). It measured only Algorithm 1 on passive days,
  while the decided step also feeds the probing day (the attached questions are the lines it drops), and the
  paper's headline comes after a probing day.

*What runs.* Arm XSF (section 2), from branch `exp/xs_20261211` at b8da5b8. That commit is freeze-20261206 plus XS,
XSF, `Settings.prune_gamma`, the probing day following the arm's decided step, and `day_replay.py`'s arm field (as on
this branch since 2026-12-08). X240 is unchanged there: `test_xsf_arm.py`, and 48 existing tests pass. XSF runs on the
96 development cases (seeds 81-86, the 16 cases each) at the points of Tables I-II:
- 8 + 0 and 6 + 0: `main_cases.py run` with phase H's command and `--arms XSF`;
- the 5 + 1 rung: `day_replay.py starts cases:dev:L8:SEEDS:2:XSF ... --days 6` (Algorithm 1 on the 120 passive
  hours: the 5 + 0 point), then the probing day from each start.

The baselines are X240's rows of Tables I-III at freeze-20261206:
- 8 + 0: `d_8d_s81-83`, `e11_8d`;
- 6 + 0: `g1_6d_s81` (phase G), `d_6d_s82-83`, `e11_6d`;
- 5 + 0 and 5 + 1, the starts and the days: `starts_x5_s81` / `g1_x5_s81` (phase G), `starts_x5_s82-83` / `x5_s82-83`,
  `starts_e11_x5_s84-86` / `e11_x5_s84-86`.

The queue is `phaseL/phaseL.sh` (on the branch). Seed 81 runs first (64 trees). It stops on a defect: a failed run, a
missing row, a case that differs from its baseline (`same_cases.py`), an XSF start with an undecided line, or a wrong
certificate. Then seeds 82-86 run (320 trees), and `wrong_cert_check.py` checks every row. About 175 job-hours, 6-7
hours of the 64-vCPU server (~$23).

*The rule (recorded 2026-12-11, before any XSF row).* Read at each of the four points (8 + 0, 6 + 0, 5 + 0, 5 + 1)
on its 96 cases, XSF against X240 case by case, MAST accuracy first. XSF passes when all four hold:
1. at every point, XSF is worse on MAST accuracy on no more cases than it is better (ties count for XSF);
2. at every point, XSF finds at least as many cabinet lines as X240;
3. at every point, XSF holds no more wrong certificates than X240. X240 holds 1 on these 384 trees (M2p_1 s86 at
   8 + 0), so phase K's "none" would fail X240 itself here;
4. XSF is not slower: its mean minutes a case at each point are at most 1.25 times X240's (for the rung, the start
   and the day together).

X240 stays when any of them fails. Reported beside the rule but not deciding: right paths, behind cabinets, F1, extra
lines, the steps table, and the solver check (`arm_compare.py`'s Solver table, and which differences sit on node
MIQPs stopped by their limit). At 5 + 1 also: the cost a day, the hours ordered, the questions asked and the leader
changes (the probing aims), and each arm's 5 + 1 against its own 6 + 0.

*What follows.* If XSF passes, it is a candidate third version, and adopting it is the user's decision: a third freeze
(at b8da5b8 or its successor), test seeds 93-94, and Tables I-IV, E7 and the probing runs again with XSF (about 1,000
job-hours). If it fails, X240 stays, and phase L's rows go beside Table IV as the ablation of both parts at every point
of Tables I-II. Phase K's rows stay as XS's.

#### Phase L result: all 384 trees (2026-12-11; "phaseL: all done" 18:36 UTC)

The run: `~/Topo_L` at b8da5b8, dirty 0. Both stages exited 0 with 16 + 80 rows in each of the eight files
(`phaseL/xsf_8d_*`, `xsf_6d_*`, `starts_xsf_x5_*`, `xsf_x5_*`). `same_cases.py` found every case the same as its
baseline, and no XSF start held an undecided line. Comparisons: `phaseL/xsf_8d_all_compare.md`,
`xsf_6d_all_compare.md` (`arm_compare.py`) and `xsf_x5_all_compare.md` (`diagnostics/rung_compare.py`, new: the start
and the day of a rung, arm against arm, and each arm's x + 1 against its own (x + 1) + 0).

**XSF fails part 1 of the rule at 5 + 1, so X240 stays.** On the 96 cases of each point (X240 / XSF):

| point | MAST accuracy | XSF better / worse / equal (meters gained / lost) | 1 | cabinet lines found, of 120 | 2 | wrong certificates | 3 | mean minutes | 4 |
| --- | ---: | ---: | :---: | ---: | :---: | ---: | :---: | ---: | :---: |
| 8 + 0 | 98.0% / 96.9% | 16 / 10 / 70 (+75 / -139) | pass | 103 / 105 | pass | 1 / 1 | pass | 12 / 12 | pass |
| 6 + 0 | 96.9% / 96.5% | 24 / 10 / 62 (+68 / -91) | pass | 91 / 94 | pass | 0 / 0 | pass | 16 / 16 | pass |
| 5 + 0 | 93.7% / 92.6% | 34 / 18 / 44 (+110 / -180) | pass | 75 / 75 | pass | 0 / 0 | pass | 30.8 / 27.2 | pass |
| 5 + 1 | 98.7% / 98.1% | 6 / 8 / 82 (+26 / -67) | **fail** | 100 / 101 | pass | 0 / 0 | pass | 77.4 / 71.0 | pass |

XSF's one wrong certificate is X240's own case: M2p_1 s86 at 8 + 0, the same 21-meter line with the same gaps (9.05,
4.88).

Reported beside the rule, not deciding:
- **X240 leads on mean MAST accuracy at every point**, although XSF is better on more cases at the three passive
  points. XSF's wins are mostly 1-2 meters; its large wins are M2p_1 s81 at 8 + 0 and A2p_1 s84 at every point
  (cabinet lines that X240 missed). Its losses are large: at 8 + 0, every one of the 10 is a case where XSF holds one false line more than X240
  (9-27 meters each).
- **Without the price, the search keeps more false lines.** The passes added 70 false lines against 55 at 8 + 0, and
  106 against 81 at 6 + 0. Extra lines in the final trees: 29 against 17 (8 + 0), 44 against 35 (6 + 0), 88 against
  63 (5 + 0), 25 against 21 (5 + 1).
  - Many losses fall on the feeders with no cabinet (M0, N0): 4 of 10 at 8 + 0 (-82 meters), 6 of 10 at 6 + 0, 8 of
    18 at 5 + 0, and 4 of 8 at 5 + 1 (-55 of the -67 meters).
  - Seed 81 shows the mechanism on M0_1 and N0_1. Line generation without the price adds a false 14-19-meter line.
    Phase K's XS added the same line, and its prune, which kept the price, removed it (the rows' `pruned`). XSF's prune
    keeps it.
- **The probing day.** XSF asks 0.6 questions a case against X240's 1.1 (XSF has no attached questions). Each arm's
  5 + 1 against its own 6 + 0: X240 39 better / 1 worse, XSF 31 / 7. On M2p_1 s81, X240's day asked 3 times and found
  both cabinet lines; XSF's asked none and found neither, from a better start (68 against 48 meters). Cost a day 613
  against 603 CNY; hours ordered 23.2 in both. Leader changes were not counted.
- **The decided step in passive runs** set aside 13 true and 1 false line at 8 + 0, and 19 true and 1 false at 6 + 0
  (the steps table). On a probing day these lines become the attached questions.
- **The solver check.** Node MIQPs proved, X240 / XSF: 99.1% / 99.4% at 8 + 0, 98.3% / 98.6% at 6 + 0. Of the
  stopped, 23 of 25 / 16 of 16 and 57 of 59 / 45 of 49 stopped with a gap of at least m in H units. First trees:
  mean 2.1-2.3 minutes, max 14.7 / 15.8 at 8 + 0. No wide search was greedy or skipped. XSF against X240 on cases
  where every node MIQP proved: 11 / 7 / 62 at 8 + 0, 10 / 8 / 46 at 6 + 0; on cases with a stopped solve: 5 / 3 / 8
  and 14 / 2 / 16. The rung's rows store no node-MIQP status, so 5 + 0 and 5 + 1 have no solver check.

*What follows.* X240 stays, by the rule recorded before any row: no third freeze. Phase L's rows are the ablation of
both parts together at every point of Tables I-II. They do not separate the price from the decided step. The nearest
rows that remove one part are E2's X0 (the price off in the search, kept in prune) and phase K's XS (the price off in
the search and the decided step off in Algorithm 1, the price kept in prune).

### Phase M: one part at a time, the 2 x 2 ablation (planned 2026-12-11; the user, "Ok" to planning it; runs only on the user's yes; the user: "Yes, run it"; launched 2026-12-12 05:16 UTC)

*Why.* Phase L removed both parts together, so it cannot say what each part does. A reviewer may ask for each part
removed alone. The four arms make a 2 x 2:

| | decided step on | decided step off |
| --- | --- | --- |
| **price on** | X240 (rows of Tables I-III) | XD (new rows) |
| **price off** | X0F (new rows) | XSF (phase L) |

The price means the wide-node price everywhere: line generation, the pair swap and prune. The decided step means
the step in Algorithm 1 and at a probing day's end, with its attached questions. Phase J's XD (seeds 81-83, 8 + 0)
and X0 (the price kept in prune) stay in Table IV as run. XD is run again here at the same commit as the other new
rows, and its 8 + 0 rows on seeds 81-83 double as a repeat of phase J's.

*What runs.* XD and X0F from branch `exp/xs_20261211` at 7eed1a4 (phase L's commit plus arm X0F and
`ptid/tests/test_ablation_arms.py`: each one-part arm differs from X240 in its own part alone, and the probing day
follows the arm). The cases, points, commands and baselines are phase L's: the 96 development cases (seeds 81-86) at
8 + 0, 6 + 0, 5 + 0 (the rung's start) and 5 + 1, against X240's files with `same_cases.py`. The queue is
`phaseM/phaseM.sh`: seed 81 for XD, then X0F (128 trees), then seeds 82-86 for XD, then X0F (640 trees). It stops on
phase L's defects; an XD start with an undecided line is a defect, while X0F's starts may hold undecided lines (its
attached questions), which are counted. 768 trees, about twice phase L: about 12 hours of the 64-vCPU server, about
$40-45.

*What is read (recorded before any row).* At each of the four points, on its 96 cases:
- Each cell: MAST accuracy, cabinet lines found, wrong certificates, extra lines, the steps table (false lines the
  passes added), the solver check; at 5 + 1 also the questions asked, the cost a day, and each arm's 5 + 1 against
  its own 6 + 0.
- Each part through its two contrasts, case by case: the price, X240 against X0F (the decided step on) and XD against
  XSF (off); the decided step, X240 against XD (the price on) and X0F against XSF (off). Better / worse / equal on
  MAST accuracy with the sign test, and the meters gained and lost.
- A part is **shown needed at a point** when, in both of its contrasts, removing it is worse on more cases than it is
  better and loses more meters than it gains; **shown harmful** when both go the other way; otherwise **mixed**. When
  the two contrasts of a part disagree, the parts interact, and that is reported.

*Predictions from phases J-L (recorded before any row; reported whether they hold or not).*
1. The price: without it the search keeps more false lines. X0F holds more extra lines than X240 at every point,
   with losses concentrated on the feeders with no cabinet (M0, N0), as XSF against X240.
2. The decided step: without it the probing day asks fewer questions. XD asks fewer than X240, and XD's 5 + 1 gains
   less over its own 6 + 0 than X240's. At 8 + 0, XD and X240 differ on few cases (phase J: 0 / 2 / 46).

*What follows.* X240 stays. Phase M's table goes beside Table IV as the ablation of the two parts. Only if X0F or XD
passes phase L's four-part rule against X240 at all four points is it a candidate version. Adopting it would be the
user's decision (a third freeze, test seeds 93-94, the tables again).

#### Phase M, seed 81 (stage 1, 2026-12-12 05:16-10:27 UTC; rows, logs in `phaseM/`)

Seed 81 is 16 of the 96 cases. It is a check that the queue runs, not the verdict: the reading above is applied on
all 96 cases only. Every file: exit 0, 16 rows, `same_cases: SAME` against X240's. XD's starts hold no undecided line;
X0F's starts hold 9 (its attached questions). Wrong certificates: 0 for both arms at all four points.

| point | MAST X240 / XD / X0F / XSF | cabinet lines found | extra lines | minutes |
| --- | --- | --- | --- | --- |
| 8 + 0 | 96.6 / 96.7 / 98.9 / 97.8 | 18 / 18 / 20 / 20 | 1 / 2 / 0 / 2 | 14 / 14 / 12 / 12 |
| 6 + 0 | 97.6 / 98.2 / 97.8 / 96.7 | 16 / 16 / 16 / 16 | 4 / 4 / 4 / 6 | 15 / 17 / 15 / 15 |
| 5 + 0 | 93.5 / 94.5 / 95.9 / 94.8 | 12 / 12 / 12 / 12 | 8 / 8 / 10 / 12 | 26.3 / 28.0 / 26.8 / 26.1 |
| 5 + 1 | 99.4 / 99.5 / 99.3 / 98.2 | 17 / 18 / 16 / 16 | 3 / 2 / 4 / 5 | 62.9 / 61.8 / 62.1 / 60.5 |

The contrasts, removing the part (cases better / worse for the arm without it, meters gained / lost):

| point | price, decided on: X240 -> X0F | price, decided off: XD -> XSF | decided, price on: X240 -> XD | decided, price off: X0F -> XSF |
| --- | --- | --- | --- | --- |
| 8 + 0 | 1 / 0 (+23 / -0) | 1 / 1 (+25 / -14) | 1 / 0 (+1 / -0) | 2 / 1 (+3 / -14) |
| 6 + 0 | 1 / 0 (+2 / -0) | 2 / 2 (+3 / -18) | 4 / 0 (+6 / -0) | 4 / 2 (+7 / -18) |
| 5 + 0 | 2 / 0 (+24 / -0) | 4 / 2 (+25 / -22) | 6 / 0 (+10 / -0) | 7 / 3 (+14 / -25) |
| 5 + 1 | 0 / 1 (+0 / -1) | 0 / 2 (+0 / -13) | 1 / 0 (+1 / -0) | 1 / 2 (+1 / -12) |

- On seed 81 the two parts substitute for each other on one kind of error: the false 9-14-meter line on the feeders
  with no cabinet (M0_1, N0_1). Either part removes it: the price in generation and prune, or, without the price, the
  decided step (X0F's decided step dropped 2 false lines at 8 + 0 and at 6 + 0). Only the arm with neither, XSF,
  keeps it. So each part's contrast with the other part on shows no loss there, and its contrast with the other part
  off does.
- With the price on, the decided step cost meters at every point on seed 81 (X240 -> XD: 12 better, 0 worse). At
  6 + 0 X240's decided step dropped 4 true lines and no false one.
- X0F's large gain at 8 + 0 and 5 + 0 is one case, M2p_1 (+21 to +23 meters), where X240's and XD's node MIQPs stopped
  by their limit (51 and 48 minutes against 27).
- Predictions on seed 81: (1) fails at 8 + 0 (X0F 0 extra lines against X240's 1) and 6 + 0 (4 and 4), holds at
  5 + 0 (10 against 8) and 5 + 1 (4 against 3); X0F's one loss against X240 (5 + 1, M2p_1, -1) is not on M0 or N0.
  (2) holds: XD asks 0.8 questions against X240's 1.1, XD's 5 + 1 is better than its own 6 + 0 on 6 cases against
  X240's 7, and at 8 + 0 XD and X240 differ on 1 case of 16.
- Phase L's four-part rule on seed 81 alone: XD meets it at all four points (better / worse 1 / 0, 4 / 0, 6 / 0,
  1 / 0; cabinet lines 18 / 18, 16 / 16, 12 / 12, 18 / 17; wrong certificates 0; minutes at most 1.13 times). X0F does
  not at 5 + 1 (0 better, 1 worse; cabinet lines 16 against 17). Seeds 82-86 decide; seed 81 is not read as a result.
- Solver: node MIQPs proved at 8 + 0, X240 / XD / X0F / XSF 98.4 / 98.6 / 99.6 / 99.6%; at 6 + 0 98.7 / 98.6 / 98.7 /
  98.7%. XD's wins over X240: at 8 + 0 1 of 1 and at 6 + 0 3 of 4 on cases where every node MIQP proved. The rung rows
  store no solve status.

#### Phase M result: all 768 trees (2026-12-12; "phaseM: all done" 19:23 UTC; rows, logs in `phaseM/`)

Every file: exit 0, `same_cases: SAME` against X240's, the rows complete (16 and 80). XD's starts hold no undecided
line; X0F's hold 9 + 41 (its attached questions). Wrong certificates: 1 per arm at 8 + 0, on seeds 82-86, the same
case and line as X240's and XSF's (M2p_1 s86, a 21-meter line, gaps 9.05, 4.88); 0 at the other points.

*The four cells on the 96 cases* (X240 / XD / X0F / XSF; X240's rows are Tables I-III's, XSF's phase L's):

| point | MAST accuracy | cabinet lines found (of 120) | wrong certificates | extra lines | minutes |
| --- | --- | --- | --- | --- | --- |
| 8 + 0 | 98.0 / 98.4 / 98.8 / 96.9 | 103 / 103 / 105 / 105 | 1 / 1 / 1 / 1 | 17 / 18 / 17 / 29 | 12 / 12 / 11 / 12 |
| 6 + 0 | 96.9 / 97.4 / 97.3 / 96.5 | 91 / 90 / 94 / 94 | 0 / 0 / 0 / 0 | 35 / 37 / 32 / 44 | 16 / 15 / 16 / 16 |
| 5 + 0 | 93.7 / 94.7 / 94.4 / 92.6 | 75 / 74 / 75 / 75 | 0 / 0 / 0 / 0 | 63 / 69 / 64 / 88 | 30.8 / 30.3 / 27.0 / 27.2 |
| 5 + 1 | 98.7 / 99.1 / 99.0 / 98.1 | 100 / 101 / 99 / 101 | 0 / 0 / 0 / 0 | 21 / 21 / 23 / 25 | 77.4 / 71.9 / 70.6 / 71.0 |

At 5 + 1: questions asked 1.1 / 0.7 / 1.1 / 0.6, CNY a day 603 / 599 / 606 / 613; each arm's 5 + 1 against its own
6 + 0, better / worse 39 / 1, 33 / 1, 38 / 2, 31 / 7. The steps: the decided step dropped 13 true / 1 false lines in
X240 at 8 + 0 and 19 / 1 at 6 + 0; in X0F 17 / 12 and 25 / 12. The passes added 55 false lines with the price and 70
without at 8 + 0, 81-82 and 106-108 at 6 + 0.

*The contrasts* (removing the part: cases better / worse for the arm without it, meters gained / lost):

| point | price, decided on: X240 -> X0F | price, decided off: XD -> XSF | decided, price on: X240 -> XD | decided, price off: X0F -> XSF |
| --- | --- | --- | --- | --- |
| 8 + 0 | 3 / 0 (+47 / -0) | 6 / 10 (+54 / -139) | 12 / 0 (+21 / -0), p 0.0002 | 15 / 10 (+30 / -141) |
| 6 + 0 | 6 / 1 (+30 / -4) | 12 / 11 (+42 / -98) | 20 / 1 (+37 / -4), p 0.00001 | 20 / 9 (+38 / -87) |
| 5 + 0 | 6 / 3 (+66 / -26) | 15 / 15 (+54 / -181) | 31 / 5 (+91 / -34), p 0.000006 | 31 / 19 (+76 / -186) |
| 5 + 1 | 2 / 3 (+22 / -5) | 1 / 7 (+1 / -66) | 6 / 1 (+28 / -4), p 0.06 | 5 / 8 (+6 / -64) |

*Reading, by the rule recorded before any row.* Both parts are **mixed at every point**, and in every case because
their two contrasts disagree: the parts interact.
- Without the other part, each is needed by meters at every point (XD -> XSF loses 85, 56, 127, 65 meters net;
  X0F -> XSF 111, 49, 110, 58). The losses are the false lines of phase L: XSF keeps them, mostly on M0, N0, A1_0
  and M1.
- With the other part on, removing one costs little or gains. Removing the price with the decided step on gains at
  8 + 0, 6 + 0 and 5 + 0 (3 / 0, 6 / 1, 6 / 3) and is 2 / 3 at 5 + 1. The decided step drops the false lines the
  generation adds without the price (12 at 8 + 0 and 6 + 0).
- Removing the decided step with the price on gains at every point, on cases and on meters (12 / 0, 20 / 1, 31 / 5,
  6 / 1). On top of the price, the decided step drops mostly true lines (13 true / 1 false at 8 + 0).
- So the two parts substitute for each other against one error (false lines), and the decided step on top of the
  price costs MAST accuracy.

*Predictions.* (1) Fails: X0F holds 17 / 32 / 64 / 23 extra lines against X240's 17 / 35 / 63 / 21 (more only at
5 + 0 and 5 + 1), and 2 of its 7 losses against X240 are on M0 (M0_0 s83). Without the price the decided step
removes the false lines. (2) Holds in part: XD asks fewer questions (0.7 against 1.1) and gains on fewer cases over
its own 6 + 0 (33 against 39), but its 5 + 1 ends higher (99.1 against 98.7%, cabinet lines 101 against 100). At
8 + 0 XD and X240 differ on 12 of 96 cases, all in XD's favour: 2 of 48 on seeds 81-83 (as phase J), 10 of 48 on
seeds 84-86.

*Phase J repeat.* XD's 8 + 0 trees on seeds 81-83 equal phase J's on all 48 cases (the same 2 cases better than
X240: M2p_1 s82 +2, M2s_1 s81 +1).

*Phase L's four-part rule against X240, at all four points.*
- XD: part 1 holds (worse 0, 1, 5, 1 against better 12, 20, 31, 6); part 3 holds (1 / 1, 0, 0, 0); part 4 holds
  (12 / 12, 15 / 16, 30.3 / 30.8, 71.9 / 77.4 minutes). **Part 2 fails at 6 + 0 (90 against 91) and 5 + 0 (74
  against 75), one cabinet line each.**
  - At 6 + 0 it is M2p_1 s86 (-4 meters, XD's one worse case; a node MIQP stopped by its limit on that case).
  - At 5 + 0 it is A2p_1 s83 (-11 meters; the rung rows store no solve status).
- X0F: fails parts 1 and 2 at 5 + 1 (better 2, worse 3; cabinet lines 99 against 100). It holds at the other three
  points.

*Solver.* Node MIQPs proved at 8 + 0, X240 / XD / X0F / XSF 99.1 / 99.2 / 99.5 / 99.4%; at 6 + 0 98.3 / 98.5 / 98.6 /
98.6%. XD's wins over X240 on cases where every node MIQP proved: 10 of 12 at 8 + 0, 10 of 20 at 6 + 0.

*What follows (as recorded): X240 stays.* Neither one-part arm passes the rule, so neither is a candidate version.
Phase M's 2 x 2 goes beside Table IV as the ablation of the two parts. It reports, as measured, that the parts
substitute for each other against false lines, and that the decided step on top of the price costs MAST accuracy
while finding one more cabinet line at 6 + 0 and at 5 + 0 (the follow-up below: both are solver noise, not the
decided step). Choosing XD now would be a decision made after the rows, and the user's (a third freeze, test seeds
93-94, the tables again).

#### Phase M follow-up: XD's two lost cabinet lines (2026-12-13 07:00 UTC; the user: "Check XD's lost lines")

*Why XD and X240 should agree.* XD is X240 with `decided_step = False` and nothing else (`test_ablation_arms.py`).
The decided step runs after `identify()`, the end steps and prune: in `main_cases.one` (8 + 0, 6 + 0) and in
`node_probe2.refit` (the rung's start). It only removes lines. So with the same solves, XD's tree is X240's tree plus
the lines X240's decided step dropped, and XD finds every cabinet line X240 finds.

*Check on the rows* (scratchpad scripts, like the table generators):
- 8 + 0 and 6 + 0, 192 trees. The relation holds on all 146 cases where every node MIQP proved in both arms, and on
  43 of the 46 with a stopped node MIQP. The 3 breaks are at 6 + 0 on 74-meter layouts, with 2-5 stopped node MIQPs
  in each arm and nothing dropped by X240: M2p_0 s84 (XD +2 meters), M2p_1 s85 (+3), M2p_1 s86 (-4, the lost
  cabinet line).
- 5 + 0 starts, 96 trees (these rows hold no solve status). The relation holds on 92. The 4 breaks are all on
  A2p_1 and M2p_1: A2p_1 s82 (XD +11), A2p_1 s83 (-11, the lost cabinet line), M2p_1 s84 (+15), M2p_1 s86 (-14).
  X240's main runs of these four cases at 5 or 6 days each stopped 2-5 top-level node MIQPs (20-26 children, the
  240 s limit, gaps 17-115 in H against m = 4.6).
- X240 against itself: phase H's main runs at 5, 6 and 7 days against its starts on the same hours, 144 cases. The
  same tree on all 101 where every node MIQP proved, and on 42 of 43 with a stopped one (M2p_0 s83 at 6 days
  differs: 67 against 72 meters kept).

*The two lost lines.*
- 6 + 0 M2p_1 s86: X240, X0F and XSF build the same tree (cabinet line 0 exact; cabinet line 1 without meter 28).
  XD puts meters 53-57 under cabinet line 1 and places meter 28 right (69 against 73 kept). In both arms the root
  node (22 children) stopped twice at 240 s, with gaps 107-109 in H (X240) and 54-87 (XD). The first pass already
  added different root-level lines: X240's held meters 53-57 with cabinet line 0, XD's only meter 56.
- 5 + 0 A2p_1 s83: only X240 of the four arms finds cabinet line 0. XD merges both cabinet lines into one 38-meter
  line; X0F and XSF make two wrong ones. X240's main run at 5 days stopped 5 top-level node MIQPs (24-26 children,
  gaps 84-115 in H), and its cabinet line 0 came from swaps on them. X240's decided step dropped one line there,
  [24, 25, 26], which is not part of a cabinet line.
- X240 certified neither line (margins 1.27 and 2.58, below m).

*At 5 + 1* the decided step does act (the attached questions), and the cabinet lines go both ways. XD finds one more
on 4 cases (A2p_1 s84, M1_1 s81, M2p_1 s86, M2s_1 s86) and one fewer on 3 (A2p_1 s86, M2p_0 s83, M2p_1 s83).

*Reading.* The two cabinet lines by which XD fails part 2 are solver noise. They come from stopped top-level node
MIQPs on the 74-meter layout, where the incumbent at a 240 s limit depends on the server's load. They are not the
decided step's doing: without stopped solves, XD cannot find fewer cabinet lines than X240 at x + 0. Of the 7 trees
where the noise moved XD and X240 apart, XD is better on 4 and worse on 3. For this pair, part 2 at x + 0 tests only
the solver. The verdict stays as recorded (X240 stays). Whether to read part 2 as a tie and take XD as a candidate is
the user's decision, made after the rows (then a third freeze, test seeds 93-94).

#### Phase M check of XD on every development row (planned 2026-12-13 07:05 UTC, before any number below)

The user (2026-12-13): "I may prefer XD, but keep X240 for now. And do more comprehensive check". X240 stays the
frozen method; nothing is adopted here. This PC, existing rows only, no server.

*What is checked.*
1. Noise-free XD at x + 0. With the same solves, XD's tree is X240's tree plus the lines X240's decided step dropped
   (the follow-up above). So "derived XD" = X240's tree + its `undecided` lines. It is built on every development
   row set of X240 at the freeze (92f038f):
   - Algorithm 1 at 8 days (`d_8d_s81-83`, `e11_8d`), 7 days (`d_7d_s81-83`), 6 days (`g1_6d_s81`, `d_6d_s82-83`,
     `e11_6d`) and 5 days (`d_5d_s81-83`);
   - the cable sensitivities (phase J, 0.5 and 2 times);
   - the probing starts at 4, 5, 6 and 7 days (`starts_x4/x5/x6/x7`, `starts_e11_x5`).

   Measures, as in arm_compare: MAST accuracy first, then right paths, behind cabinets, cabinet lines found, F1 and
   extra lines. Reported case by case, by layout, with sign tests. Certificates and minutes cannot be derived without
   the data; phase M's XD runs give them at 8 + 0, 6 + 0, 5 + 0 and 5 + 1.
2. The dropped lines: how many are true and how many false, at each point and on each layout, and their rises
   against m.
3. The probing day, the decided step's other role (the attached questions). In X240's days at 4 + 1, 5 + 1, 6 + 1
   and 7 + 1 (seeds 81-83; 5 + 1 on 81-86):
   - what became of each attached question (asked, or a duplicate of a question the day asked anyway);
   - whether each dropped line, true or false, is in the day's end tree.

   At 5 + 1 this is set against XD's days (phase M), case by case.
4. Solver: every actual XD tree (phase J at 8 + 0, phase M) against derived XD; the breaks with their stopped node
   MIQPs.

Left out: E7's test rows (they never choose a method), E15's rows (another session's), and rows made before the
freeze.

*Reading (fixed now).*
- The decided step earns its place in Algorithm 1 only if, at some point or on some layout, derived XD is worse than
  X240 on MAST accuracy (more cases worse than better, or meters lost net), or the dropped lines there are mostly
  false.
- It earns its place on the probing day only if the hourly logs show attached questions that the day would not have
  asked anyway and that changed the end tree toward the truth, more often than the other way round.
- If neither holds anywhere, the check favours XD.
- The check alone decides nothing: a third freeze (XD as the method, test seeds 93-94, Tables I-III again) is the
  user's decision.

#### Phase M check of XD: result (2026-12-13 07:10 UTC; scratchpad derived_xd.py, attached_check.py)

*1. Noise-free XD at x + 0* (derived XD against X240; better / worse / equal on MAST accuracy, meters gained / lost):

| row set | cases | MAST accuracy X240 / XD | XD better / worse / equal | p | meters | cabinet lines | extra lines X240 / XD |
| --- | ---: | --- | --- | ---: | --- | --- | --- |
| 8 + 0 (Tables I-III) | 96 | 98.0 / 98.4% | 12 / 0 / 84 | 0.0002 | +21 / -0 | 103 / 103 | 17 / 18 |
| 7 + 0 | 48 | 98.7 / 98.7% | 6 / 1 / 41 | 0.06 | +11 / -12 | 51 / 51 | 11 / 13 |
| 6 + 0 (Tables I-III) | 96 | 96.9 / 97.4% | 18 / 0 / 78 | 4e-6 | +32 / -0 | 91 / 91 | 35 / 36 |
| 5 days, Algorithm 1 | 48 | 94.3 / 95.7% | 20 / 0 / 28 | 1e-6 | +44 / -0 | 40 / 40 | 29 / 31 |
| cables 0.5 and 2 times, 8 + 0 | 32 | 88.2 / 88.3% | 2 / 0 / 30 | 0.25 | +2 / -0 | 25 / 25 | 5 / 7 |
| start 7 + 0 | 48 | the same trees as 7 + 0 above | | | | | |
| start 6 + 0 | 48 | 97.8 / 98.5% | 13 / 0 / 35 | 0.0001 | +21 / -0 | 49 / 49 | 14 / 15 |
| start 5 + 0 | 96 | 93.7 / 94.7% | 31 / 3 / 62 | 4e-7 | +68 / -9 | 75 / 75 | 63 / 69 |
| start 4 + 0 | 48 | 90.2 / 91.7% | 23 / 2 / 23 | 1e-5 | +48 / -2 | 34 / 34 | 38 / 40 |

- Without solver noise, XD finds the same cabinet lines as X240 at every point, and keeps 1-6 more false lines.
- XD's 6 worse cases each lose a big false line that X240's decided step dropped: 20 meters at 7 + 0 (M2p_1 s83,
  -12 meters), and at the starts 40 (M1_0 s85, -3), 11 (A2s2_0 s86, -5), 8 (M2p_0 s84, -1), plus two 2-meter
  lines at 4 + 0 (-1 each).
- Its better cases each keep small true laterals the decided step dropped.
- Phase M's actual XD rows are these numbers plus the noise of the follow-up above: at 8 + 0 the same 12 / 0; at
  6 + 0 actual 20 / 1 against derived 18 / 0; at the 5 + 0 starts actual 31 / 5 against derived 31 / 3.

*2. The dropped lines.*
- True / false: 8 + 0 13 / 1; 7 + 0 6 / 2; 6 + 0 19 / 1; 5 days 26 / 2; cables 0 / 2; start 6 + 0 12 / 1;
  start 5 + 0 41 / 6; start 4 + 0 30 / 2. So 75-95% of dropped lines are true at every point but the cables.
- Every dropped true line is a 3- or 4-meter lateral. The dropped false lines are 2-40 meters.
- The rises do not separate them. True lines run from 0.00 to 4.59 (most of them 2.3-4.6); false lines from 0.42 to
  4.41. No smaller m keeps the true lines and drops the false ones. (An observation, not a proposal.)

*3. The probing day.* X240's days with attached questions: 5 + 1 36 of 96, 4 + 1 26 of 48, 6 + 1 13 of 48, 7 + 1
7 of 48. In all, 100 attached questions: 89 on true lines, 11 on false.
- 95 were duplicates of questions the day asked anyway.
- The 5 the attachment added:
  - true lines: back at the day's end on 2 (A2s2_1 s82 at 5 + 1, M2s_1 s82 at 4 + 1), not on 2 (M2p_0 s86 at
    5 + 1, A2s2_1 s82 at 4 + 1);
  - one false 20-meter line kept out (M2p_1 s83, 7 + 1).
- At the day's end X240's trees hold 81 of the 89 dropped true lines and none of the 11 false ones.
- At 5 + 1, against XD's days on the same cases:
  - XD's days end with all 41 true lines X240 dropped (X240's 39) and none of the 6 false ones (X240's none).
  - On the 36 days with attached questions, XD's end is better on 5 cases, worse on 1 (M2p_1 s83, -4, a cabinet
    line; both arms' end trees hold the dropped lines there), equal on 30.

*4. Solver.* As in the follow-up above: actual XD equals derived XD on every fully proved case, and phase J's XD
equals phase M's on its 48. Every break involves a stopped top-level node MIQP.

*Reading, by the rule fixed above.*
- In Algorithm 1 the rule's condition holds in two cells, one case each:
  - 7 + 0: meters net -1 (+11 / -12), from M2p_1 s83's false 20-meter line.
  - Cables: both dropped lines are false, though keeping them still gains XD 2 meters.

  Everywhere else derived XD is better or equal, case by case. So by the letter of the rule the decided step earns
  its place in Algorithm 1 on those two cases, and nowhere else.
- On the probing day the condition does not hold. Of the 100 attached questions only 5 were not asked anyway, and
  they moved the end tree toward the truth on 3 and not on 2. At 5 + 1 XD's day removes the same false lines without
  them and keeps 2 true lines more.
- So the check does not favour XD on every cell, but on all except these two single cases.
- X240 stays frozen (the user: "keep X240 for now"). A third freeze with XD is the user's decision.

### Phase N: the third freeze, XD (planned 2026-12-13 07:25 UTC; the user: "Plan XD freeze"; nothing tagged or run)

X240 stays the frozen method until the user says "Yes, tag it". This section is the plan; each gate below waits for
the user's word. **Gate 1 passed: the plan approved as written (the user, 2026-12-13 07:26 UTC: "Yes, approve
plan").**

*The method.* XD: X240 with the decided step off in Algorithm 1 and at the probing day's end, so the probing day has
no attached questions (`decided_step = False`; the probing day follows it since b8da5b8). Everything else is X240's:
- the vote pool, the passes, the wide-node price in generation, pair swap and prune, the end steps;
- the margin m = 4.6, which still sets the certificate and probing's answered questions;
- the HG-W probing day and the participants' world of the second freeze.

*The code.* Branch `exp/xs_20261211` at 7eed1a4: `freeze-20261206` plus three commits that add arms (XS, XSF, X0F)
and make the probing day follow `decided_step`. Arm XD itself dates from the first freeze (`replace(X,
decided_step=False)`). The tag `freeze-2026121x` goes on 7eed1a4 unchanged, so phase M's XD rows (seeds 81-86: 8 + 0,
6 + 0, the 5-day starts and 5 + 1, 384 trees; every row records 7eed1a4) are already rows of the frozen code. Before
the tag, pytest runs on a server checkout of 7eed1a4.

*Gates, in order.*
1. The user's yes to this plan.
2. The tag, on the user's "Yes, tag it".
3. A registration amendment for test seeds 93-94, recorded after the tag and before any 93-94 row exists (below).
4. The server queue `phaseN/phaseN.sh`, through the coordinator's board, started only on the user's yes in the
   coordinator's session. It stops itself when done.

*Stage 1, the confirmation on test seeds 93-94* (the registered extension of `main_cases.CONFIRM`, "seeds 93-94 later
if it holds"; never used).
- Cases: E7's 24, on the new seeds. The test pool; M1, M2s, M2p and M0 on seeds 93 and 94, A1, A2s2, A2p and N0 on
  seed 93; 2 draws each.
- Runs, E7's commands with `--arms SB,XD` (the builders come with them), `--limits mid --budget 12,2000,30000,20000`:
  8 + 0 and 6 + 0 (`main_cases.py run`), and 5 + 1 (`day_replay.py starts cases:test:...:XD --days 6`, then the
  day). 96 trees.
- X240 on the same cases and points (`--arms X240`, starts `:X240`): 96 trees. This is the decided step's check on
  data it never saw; it is reported, never used to choose.
- Before the first job: a case-building check that seeds 93 and 94 give 24 distinct test cases. Then
  `wrong_cert_check.py` on every row.
- About 4 h wall time (the M2p starts take up to 3 h), about $15.

*Stage 2, the development rows the paper's tables still lack for XD* (seeds 81-83, the same commands as phase H and
phase J):
- Table II and the probing figure: XD at 5 + 0 and 7 + 0 (Algorithm 1), and the rungs 4 + 1, 6 + 1 and 7 + 1
  (starts and days): 384 trees.
- Table IV: the five other parts off from XD at 8 + 0, 48 cases each: XG, X1, XN, XW and XE, each with
  `decided_step = False`, 240 trees. These arms run from a branch at the tag plus only their arm lines in
  `main_cases.py`, as phase J did. The price off from XD is XSF (phase L); the decided step added to XD is X240
  (Tables I-III's rows).
- The cables at 0.5 and 2 times: SB and XD, seed 81, 32 trees.
- About 8-9 h wall time, about $30. It can share the box with stage 1 to keep the CPU high.

*No new run:*
- Tables I-III: phase M's XD rows, beside phase H's SB and builder rows of the same cases.
- E3's solve times: identical in XD, since the decided step runs after the passes.
- XC's reference: XC's rows plus their dropped lines, labelled as derived.
- E12 and E13: XD's 5 + 1 days.
- E4b, E5 and E10 are decided when they are tabled.

*Reading, fixed now (the amendment repeats it).*
- Stage 1 reads predictions 1-5 (`main_cases.PREDICTIONS`) with XD as "proposed", exactly as E7's amendment reads
  them: MAST accuracy first; 5 + 1 against 6 + 0 with `ladder_accuracy.py --passive`; `wrong_cert_check.py`; the fuse
  apart; the baselines beside every x + 0.
- XD against X240 on the 24 test cases at each point, case by case, is reported as measured. It comes with the solver
  check and with the derived relation (XD = X240 + X240's dropped lines), which separates the decided step from
  solver noise.
- The freeze stands whatever stage 1 shows. Nothing is chosen from a 93-94 row; if XD does worse there, the paper says
  so.
- E7 (seeds 91-92) stays X240's confirmation, reported as the second freeze's. Its rows are never used for XD.

*Alignment (this PC, after the tag; no method change).*
- The paper: section IV's "End steps and the decided tree" and the algorithm listing lose the decided step. The
  probing day loses its attached questions. m keeps its two other roles.
- Table IV becomes the ablation of XD, with X240 as "the decided step added". The phase M check goes in as the reason.
- The standalone `alg1.py` gets the decided step off by default, with `check_equivalence.py` against phase M's XD rows.
- The arm table marks XD as the proposed version.
- E15 (another session's) is told of the change only on the user's word.

*Disclosed.* XD was chosen after the development rows. The order was phase M, the solver follow-up (913c436) and the
check on every development row (93ecaa1, 76b9798), all on seeds 81-86. E7's rows were left out of every step. By
the check's own rule, the decided step earned its place on two single cases (7 + 0 M2p_1 s83, and the cable rows).

*Preparation after gate 1 (2026-12-13 07:26-07:50 UTC; nothing tagged, nothing run on the server).*
- pytest at 7eed1a4 on this PC (a clean worktree at that commit, env Topo310, with `outputs/` linked and the ignored
  PV csvs copied, as on a server checkout): 475 passed, 0 failed. The plan asked for a server checkout before the
  tag, but the box is stopped. `phaseN.sh` runs the full suite in `~/Topo_M` (env Topo311) as its first check and
  stops before any row if it fails.
- Table IV's arms: branch `exp/xd_ablation_20261213` = f5e8379. It is 7eed1a4 plus only the arm lines XDG, XD1,
  XDN, XDW and XDE (E2's five other parts, each with `decided_step = False`) and their test
  (`ptid/tests/test_xd_ablation_arms.py`). Each arm differs from XD in its own part alone, and from E2's arm of the
  same part in the decided step alone. The branch is pushed, not tagged.
- The queue: `phaseN/phaseN.sh`, 36 groups (written as 37 here, on the board and to the coordinator by mistake; the
  dry run listed 36), not launched. Stage 1 has priority; stage 2 fills the slots. It runs
  from `~/Topo_M` (7eed1a4, read only) and from a new worktree `~/Topo_NA` at f5e8379. Before any group it checks
  both commits and that both checkouts are clean, runs pytest in both, checks that no row under `~/runs` holds a
  seed-93 or seed-94 test case, and checks the cases (next item).
- The case check, run on this PC before any row: seeds 93-94 give 24 case names and 16 distinct M cases, none equal
  to an E7 case. The 8 A cases are the seed-93 M cases' twins (`main_cases.CONFIRM`'s `twins`), with the same trees
  and profiles. So the plan's "24 distinct test cases" means 24 cases on four fixed topologies, as in E7 (the
  revision below).
- The registration amendment: drafted in `phaseN/amendment_draft.md`. It is recorded here only after the tag, with
  the tag object filled in.
- The board: a request marked NOT READY, waiting for the tag and the amendment. Then the coordinator needs the user's
  yes in its session.

*Revision after the user's review (2026-12-13 09:03 UTC; before any server step, any tag or any new row).* The
user: "Proceed with XD, but run the server-side pytest before tagging, as originally planned. Run preflight checks
only, without generating any seed-93/94 results", then "Please prioritise the ablation experiments in Phase N. I
would like to understand the contribution of each remaining component before spending resources on the full
experimental programme."

*The order now.*
1. The server preflight (`PART=abl`): pytest on both server checkouts and the other checks. No method runs and no
   seed-93/94 row is made.
2. On "PREFLIGHT PASSED": the tag `freeze-20261213` on 7eed1a4, then the registration amendment for 93-94, both
   pushed. The queue waits for both at origin.
3. The ablation of XD at 8 + 0, seed 81 first, then seeds 82-83 (below). Then the report.
4. The confirmation and the other development rows (`PART=rest`, 31 groups) wait for the user's word after the
   report. The 36-group queue (above) is these 31 plus E2's five arms, which moved to `PART=abl`.

*The code audit of each ablation* (Algorithm 1 at 8 + 0, `main_cases.one` and `identify`, on 7eed1a4):

| arm | the switch | what it turns off | still on |
| --- | --- | --- | --- |
| XDG | `wide_node_greedy` | the node MIQP at wide nodes in line generation and the swaps: a greedy union search in its place. `node_pairs=False` changes nothing, since it is already off in XD | the node MIQP in the end steps' root swap and in the certificate's flip test (the certificate decides no line) |
| XD1 | `first_votes` 3 to 1 | the vote pool's threshold: every builder's line enters | - |
| XDN | `select` | the selection in each pass (the tree MIQP over the pass's starting lines and the added ones; `identify.price`) | - |
| XDW | `node_swap` | the line swaps after each pass | the end steps' root swap (an end step) |
| XDE | `end_steps` | the root swap, the one-meter polish and prune | - |
| XSF (phase L) | `node_gamma`, `prune_gamma` | the wide-node price in line generation, the pair swap and prune | **the price of a line the root swap adds at a root wider than K**: `node_ladder.final_tree` used a fixed `GAMMA = 0.5` for every arm |
| XDP (new) | the above and `root_gamma` | the wide-node price everywhere | - |
| SBD (new) | `wide_node_miqp` (SB) | the node MIQP everywhere: wide nodes are skipped in line generation and the swaps; no root swap; no certificate | - |

- *The root price in XSF.* It reaches a tree only when the tree's largest line holds no other line (so the swap adds
  a root line) and that root has more than K = 9 children. A blocked swap leaves such a tree as it was.
  - On the final trees, this screen finds none of XSF's 96 trees at 8 + 0 and none of its 96 at 6 + 0, and 1 of its
    96 five-day starts (M0_0 s86: 16 children, price 5.55). Its day-end trees: none.
  - X0F: 1 of 96 at 6 + 0 (M0_1 s82) and 2 starts.
  - The screen reads final trees, after the polish and prune. It is a necessary condition, so phases L and M's
    readings at 8 + 0 stand. XDP, run beside XD, makes the price row of Table IV exact.
  - Branch `exp/xd_ablation_20261213` (4b2e0bb) now makes the root swap's price a setting (`Settings.root_gamma`, 0.5 in every
    arm but XDP, so every other arm is unchanged; tested in `ptid/tests/test_xd_ablation_arms.py`).
- *SBD.* The development-only control for the node MIQP; the registered SB comparison (predictions 1 and 5) is
  unchanged. SBD differs from SB in the decided step alone, and from XD in the node MIQP alone: `node_seconds` differs
  too (60 s in SB, 240 s in XD), but only node MIQPs read it.
- *The solver-noise control.* XD again, from the tag's checkout, on the same 48 cases in the same batch (`abl_XDrep`).
  Phase M's XD rows are a second run of the same code under a different load.

*The 24 confirmation cases* (checked on this PC; `phaseN.sh` checks it again on the box).
- They are four fixed network topologies: M1/A1 with 52 meters, M2s/A2s2 with 68, M2p/A2p with 74, and M0/N0 with
  55.
- Each topology has 4 M cases (seeds 93 and 94, 2 load draws each; 16 distinct customer-profile draws in all) and 2
  A cases on seed 93.
- An A case has the same tree and profiles as its M twin. Only the DERs differ: households in place of the
  microgrids. So the A/M pairs are paired scenarios, not new networks.
- E7 (seeds 91-92) is built the same way. The confirmation therefore speaks for new load realisations on these four
  networks, not for new topologies; the paper says so.

*The ablation runs* (`PART=abl`, 384 trees, all at 8 + 0 with the registered budget). XDG, XD1, XDN, XDW, XDE, XDP,
SBD and the XD repeat run on seed 81 (16 cases each) first, then on seeds 82-83 (32 cases each). The wrong-certificate
check follows. Beside them, no new run: XD (phase M), X240 (phase H's `d_8d`), XSF (phase L), SB (phase H).

*The ablation report, its reading fixed now (before any row).*
- Each arm against XD on the same 48 cases, case by case. The columns, in order: MAST accuracy (paired wins, losses
  and ties with the one-sided sign test), right paths %, behind the cabinets % and cabinet lines, F1, false lines,
  certificates and wrong certificates, minutes, and the solver check (node MIQPs proved or stopped, gaps in H and m).
- *The noise floor:* XD against its repeat, and against phase M's XD, on the same table. A difference between an arm
  and XD counts as the component's effect only on cases where every node MIQP of both trees was proved. Elsewhere it
  is listed as "may be solver noise", with the stopped solves named.
- *Necessary:* removing the component makes MAST worse (more losses than wins beyond the noise floor, sign test
  p < 0.05), or loses cabinet lines or certificates. *Redundant:* no difference beyond the noise floor on any column
  but minutes. Anything between is a trade-off, stated with its columns (for example fewer minutes and more false
  lines).
- Every case where removing a component improves the tree, above all a large gain, is traced line by line: which
  line, whether the truth was a candidate, and which solves stopped.
- Whether a component is then dropped is the user's call. Dropping one changes the method: `freeze-20261213` would
  then be superseded by a new freeze with its own amendment, and `PART=rest` would run on that code instead. No
  seed-93/94 row exists before the user's word, so the confirmation stays independent of every choice.

*Refinements (the user, 2026-12-13 ~11:15 UTC, "Please proceed with the ablation-first plan, with the following
refinements"; before any server step, any tag or any new row).* They replace the reading above where they differ.

1. *Solver variability, recorded per kind of solve.* The ablation branch now logs every solve of an arm with the step
   that asked for it (e61cc54, `ptid/method/solvelog.py`; logging only; tested in `ptid/tests/test_solve_log.py`;
   pytest on this PC 484 passed, 0 failed). No result changes: a seed-81 case run on this PC (A1_0, XD, 8 + 0) gave
   phase M's tree, certificate and sequence of 30 node MIQPs exactly. Each row's arm gets:
   - `solve_log`: one entry per solve with its step and pass, kind, size, seconds, status, and incumbent, bound and
     absolute gap in H units, plus the relative gap.
     - Steps: `first_tree` (the initial tree MIQP), `reselect` (the tree re-selection MIQP of each pass),
       `generation`, `swap`, `root_swap` and `certificate`.
     - Kinds: `tree` and `node` MIQPs; also `local` (the starts' local searches before a tree MIQP, which have their
       own time limit) and `bounds` (the per-meter QCQPs that tighten a tree MIQP within a quarter of its limit).
   - The topology-search steps are first_tree, generation, reselect, swap and root_swap. The certificate's solves read
     the tree and change nothing, so they are counted apart.
   - `trace`: the tree after each step as meter groupings.
     - The candidate pool's size, how many true lines and which cabinet lines are in it, and the first tree with its
       MIQP's status, score, bound and warm start.
     - Each pass's start tree, its tree after generation and selection, its tree after the swaps, and the
       re-selection's record.
     - The tree before the end steps; the root swap's terms (the line taken out, the union found, its gain, the price
       it had to beat, the root's children, the node MIQP's status and bound); the polish moves; prune's removals,
       each with its rise and price.
   - `wide_nodes`: each wide node scanned in generation, with its children, status, gain and price in H. A line with
     0 < gain <= price is one the wide-node price kept out.
2. *The noise control and the repeats.*
   - The XD repeat (XDrep) now runs from `~/Topo_NA`, so its rows log the same fields as the arms'. Its settings
     equal the tag's XD; the preflight compares them.
   - The comparisons are reported twice: on the full sample, and solver-controlled.
     - Solver-controlled means only the cases where no tree or node MIQP of a topology-search step stopped at its
       time limit, in either tree.
     - A start's local search or the bounds out of time do not count, since a proved tree MIQP after them settles
       the step. Certificate solves do not count either.
   - The repeats are picked by `experiments/node_miqp/phaseN/repeat_pick.py` on the ablation branch, by this rule,
     fixed now:
     - (a) An arm differs substantially from XDrep on a case (3 or more meters of MAST, or a cabinet line), and
       either tree is search-stopped: at most 14, cabinet differences first.
     - (b) XDrep's tree differs from phase M's XD tree on the same case: at most 4.
     - (c) A substantial difference with no search-stopped tree, as a check that fully proved runs reproduce: at
       most 2.
     - Each pick runs 3 more times: the arm and XD on the same worker, one after the other. At most 60 runs at once,
       at the end of `PART=abl`.
   - A difference that the repeats do not reproduce is read as solver noise, not as the component's effect.
3. *Each component is judged by its purpose.* Runtime and tractability can justify a component without an accuracy
   gain. No component is called necessary for one lost cabinet line alone, or redundant only because a sign test is
   not significant: each verdict rests on the mechanism seen in the trace, the paired outcome columns beyond the noise
   floor (full and solver-controlled), and minutes and solver status. "Not shown either way" is a valid verdict. The
   purposes and the evidence that shows each:

| arm (the part off) | the part's purpose | the evidence read first |
| --- | --- | --- |
| XDG (greedy at wide nodes) | the best union at a node too wide to enumerate, and the bound that proves no single line improves | lines generation added in XD that the greedy search misses, true or false; wide nodes proved; MAST, cabinet lines; minutes |
| XD1 (vote pool off) | a smaller, cleaner candidate pool: fewer false candidates and a smaller first tree MIQP | pool size and true lines in it; the first tree's MIQP status, gap and minutes; the first tree's accuracy |
| XDN (no selection) | after a pass adds lines, drop those that no longer pay | lines the re-selection removed in XD, true or false; false lines; re-selection MIQPs proved |
| XDW (no pass swaps) | replace a line at its own node by a better union: a way out of add-only local optima | swaps made in XD (a true line in, a false one out, or neither); MAST |
| XDE (no end steps) | the root swap corrects the largest line; the polish moves single meters; prune drops lines that no longer pay their price | the tree before and after each end step in XD: lines and meters changed, true or false |
| XDP (no wide-node price) | the extended-BIC price for the many unions at a wide node: fewer false lines from multiple testing, more so with fewer days | lines the price kept out in XD (0 < gain <= price) and prune's price-driven removals, true or false; false lines at 8 + 0, 6 + 0 and 5 + 0 |
| SBD (no node MIQP at all) | the node MIQP as a whole (SB's comparison isolated from the decided step) | the same columns as XDG; certificates N/A |

4. *SBD and XDG.*
   - SBD has no node MIQP, hence no root swap and no certificate. Its certificate columns read N/A (not 0).
   - XDG replaces the node MIQP only in line generation and the pass swaps. Its end steps' root swap still uses the
     node MIQP, and so does its certificate. The report says so beside its row.
5. *XDP at 6 + 0 and 5 + 0.*
   - The wide-node price is not removed on 8 + 0 alone. XDP also runs at 6 + 0 (`main_cases run --days 6`) and at
     5 + 0 (day_replay's starts from 120 passive hours, as phase M's XD) on seeds 81-83.
   - It runs in every case, since that is cheaper than a second start of the box. It is compared with phase M's XD at
     the same points.
   - A removal of the price needs all three points read.
6. *The confirmation.* Seeds 93-94 stay untouched until the ablation report has been reviewed and the final method
   is settled. `PART=rest` runs only on the user's word after that. If the final method is not XD as tagged, the
   tag's amendment is void, and a new freeze and amendment come first.

*The queue now* (`phaseN.sh PART=abl`, from `~/Topo_NA` but for the preflight's tag checks): 22 groups.
- The 16 groups at 8 + 0: seed 81 first, then seeds 82-83 (384 trees).
- XDP at 6 + 0 and 5 + 0 (96 trees).
- The wrong-certificate check on the 8 + 0 and 6 + 0 files. It runs from `~/Topo_NA`: the tag's checkout has no
  XDG..SBD, and the check takes an unknown arm's limit as 60 s.
- The repeats: at most 60 paired runs.
- From phase M's rows (seeds 81-83, about 10 job-hours per 48 trees at 8 + 0 and 13 at 6 + 0): about 4-5 h of box
  time after the gates, ~$15-18.

**Registration amendment for test seeds 93-94 (recorded 2026-12-13 12:02 UTC, after the tag and before any 93-94 row
exists).** Test seeds 93-94 confirm the
third freeze on data never used.

- *Method:* `freeze-20261213` (commit 7eed1a4; tag object 0fd9ba8). The server preflight passed first (on the box at 11:59:36 UTC: pytest in ~/Topo_M at this commit 475 passed, 0 failed; in ~/Topo_NA at e61cc54, the ablation branch, 484 passed, 0 failed; the 24 test cases build as stated below; no row under ~/runs holds a seed-93 or seed-94 case; logs ~/runs/N/pytest_tag.log, ~/runs/N/pytest_abl.log and phaseN.log).
  - Algorithm 1 is XD: X240 without the decided step, p_s = 2. The margin m = 4.6 still sets the certificate and
    probing's answered questions.
  - The probing day is HG-W without attached questions (the probing day follows `decided_step`), in the
    participants' world of `FLEX_MODEL.md`, as at the second freeze.
- *Data:*
  - Each meter's power factor is drawn per hour, uniform on 0.90-0.99.
  - The test pool (651 customers, never used in development): M1, M2s, M2p and M0 on seeds 93 and 94; A1, A2s2,
    A2p and N0 on seed 93, the twins of the seed-93 M cases (the same feeders, households in place of the
    microgrids), as in `main_cases.CONFIRM`; 2 draws each. 24 cases.
  - The 24 cases are four fixed network topologies (52, 68, 74 and 55 meters). Each has 4 M cases (seeds 93 and 94,
    2 load draws each; 16 distinct customer-profile draws) and 2 A cases (seed 93), whose trees and profiles are
    their M twins'; only the DERs differ. So the confirmation tests new load realisations on these four networks,
    not new topologies, as E7 did.
  - The case check (this PC, 2026-12-13, and the server preflight before the tag) found exactly this, with no M case
    equal to an E7 case, and no row under `~/runs` holding a seed-93 or seed-94 case.
- *Runs,* all from `~/Topo_M` at the tag (`phaseN/phaseN.sh`, `PART=rest`), only on the user's word after the
  ablation report has been reviewed and the final method is settled (the user, 2026-12-13: "Keep the confirmation
  seeds untouched until the ablation report has been reviewed and the final method is settled"). If the final method
  is not XD as tagged, this amendment is void: no 93-94 row is made under it, and a new freeze and its own amendment
  come first.
  - 8 + 0 and 6 + 0: `main_cases.py run --loads edp --pool test ... --limits mid --budget 12,2000,30000,20000
    --arms SB,XD --days 8` (and `--days 6`), which also give the builders' trees.
  - 5 + 1: the start rebuilt from exactly 120 passive hours (`day_replay.py starts cases:test:M1,M2s,M2p,M0:93,94:2:XD
    ... --days 6`, and `cases:test:A1,A2s2,A2p,N0:93:2:XD`), then the probing day from that start.
  - X240 on the same cases and points (`--arms X240`; starts `:X240`). It is the decided step's check on new data,
    reported and never used to choose.
  - A job that stops on an error is restarted once with the same command (rows resume by case). A case that fails
    twice is reported as missing, never replaced.
- *Predictions:* 1-5 unchanged (`main_cases.PREDICTIONS`), with XD as "proposed". Prediction 2's rung stays 5 + 1
  against 6 + 0.
- *Reading:*
  - As E7's amendment: MAST accuracy first (`ladder_accuracy.py` on the 5 + 1 rows with `--passive` on the 6 + 0
    rows, case by case, paired one-sided sign tests), then right paths, F1, extra lines and certificates;
    prediction 3 with `diagnostics/wrong_cert_check.py`; the fuse apart (`data_check.py fuse`); the baselines (SB,
    the best builder) beside every x + 0.
  - XD against X240 at 8 + 0, 6 + 0, 5 + 0 and 5 + 1, case by case, reported as measured. It comes with the solver
    check (node MIQPs proved or stopped) and the derived relation (XD = X240 + X240's dropped lines), which
    separates the decided step from solver noise.
  - The freeze stands whatever these rows show. If XD does worse than X240 there, the paper says so.
- *Not the confirmation:* the ablation (`PART=abl`: seeds 81-83 at 8 + 0, XDP also at 6 + 0 and 5 + 0, and the
  repeats; all run, reported and reviewed before any 93-94 row), the other development rows (seeds 81-83) and E7's
  rows, which stay X240's confirmation. No 93-94 outcome is used to choose a method or a component.
- *Disclosed:*
  - XD was chosen after the development rows: phase M, the solver follow-up (913c436) and the check on every
    development row (93ecaa1, 76b9798), all on seeds 81-86.
  - By that check's own rule the decided step earned its place on two single cases (7 + 0 M2p_1 s83; the cable
    rows).
  - E7's M set tested identification under fixed hourly offers. The same holds here.

#### Phase N, part 1 result: the ablation of XD (2026-12-13; "phaseN: all done" 16:17:39 UTC; rows in `phaseN/`)

Launched 11:54 UTC; preflight passed 11:59:36; tag and amendment above; gates passed 12:02:36; 22 groups, all exit
0; 85 files copied, md5 identical to the box. Full analysis: `phaseN/ABLATION_REPORT.md`; tables:
`phaseN/n_ablation_tables.md` (scratchpad generator, the reading fixed above) and `phaseN/n_8d_all_compare.md`
(arm_compare with the builders). No seed-93/94 row exists.

- *Noise floor:* none at 8 + 0. XD's repeat = phase M's XD in 48 of 48 trees. The 14 repeated case-arm pairs x 3
  runs (84 trees) all equal their first run. Stopped solves reach the same incumbent every run; only the bound moves.
  At 6 + 0 and 5 + 0, XDP = XSF (phase L) in 47 and 46 of 48; the differing cases are M2p cases with stopped
  generation MIQPs (as in 913c436).
- *Per part (8 + 0, against XD's repeat; MAST pooled):*
  - node search (SBD): necessary; 0 of 60 cabinet lines (the vote pool never holds one), 57.4% vs 98.6%, 0 / 36 / 12.
  - wide-node price (XDP): necessary; 8 false wide lines (11-32 meters, gains 0.07-4.24 H under the price), 95.4%,
    1 / 8 / 39, p 0.020 (proved 0 / 7 / 36). At 6 + 0 3 / 6 / 39 (98.3 vs 96.4%); at 5 + 0 9 / 8 / 31 (95.7 vs 93.7%),
    its 9 gains mostly small true lines (3-5 meters) the price removes in prune. The removal rule is not met: it
    stays.
  - polish (XDE): necessary for exact cabinet lines (48 vs 56 exact, right paths 87.4 vs 95.4%, MAST equal). The root
    swap changed no tree (48 of 48 at 8 + 0 and 6 + 0); prune removed only 2 small true lines.
  - vote pool (XD1): tractability; first tree MIQP proved 5 of 48 without it, run time x2.1, trees identical in 45.
  - pass swaps (XDW): trade-off; 1 cabinet line lost in a fully proved case, run time -39%.
  - exact search at wide nodes (XDG): identical in 46 of 48; the 2 others are M2p_1 on stopped solves (+19, -19
    meters); run time -45%. Greedy stays a labelled baseline (standing rule).
  - selection (XDN): redundant for accuracy at 8 + 0 (47 of 48 identical; swaps and end steps remove the same lines).
  - SBD = SB in all 48 trees (the decided step does nothing in SB); X240 differs from XD in 2.
  - Wrong certificates: 0 in every arm.
- *Status:* no method change. XD stays as tagged until the user has reviewed the report and settled the method; then
  `PART=rest`, or a new version with its own freeze and amendment.

### Phase O: can XD be simpler? (planned 2026-12-14 ~02:55 UTC, before any row; the user: "Please hold the confirmation experiments for now and investigate whether XD can be simplified further. Keep seeds 93-94 untouched.")

*Why.* Phase N found that at 8 + 0 the root swap never changed XD's tree, prune cut only two small true lines, and the
pass swaps took 39% of the run time for one proved cabinet line. The user asks for the simplest well-justified
algorithm that does not materially lose performance. XD stays frozen (freeze-20261213) as the reference. `PART=rest`
(the 93-94 confirmation) is on hold. No version is adopted and no confirmation starts until the user has reviewed the
results. Seeds 93-94 stay untouched.

*Terms.* The **final** (end) steps run on a **newly identified tree** after the search. That happens in Algorithm 1's
8 + 0 and 6 + 0 trees, in a rung's 5 + 0 start, and in the tree that a probing day's end identifies on all data. At a
probing day's end the **previous leader** (the day's leading tree) is also **refined** on the updated data: root swap,
polish with moves of at least m, prune. It is kept unless the new tree beats it by m. The user: "distinguish the final
processing of a newly identified tree from the refinement of the previous leader on updated data."
- **Root swap**: the largest line leaves, and the node MIQP's best union at the root takes its place when that pays.
- **Prune**: a line goes when its removal costs less than its node's wide-node price.
- **Pass swaps**: inside each pass, each line is swapped for the best union at its own node.
- **Re-selection**: the tree MIQP over the pass's lines and the added ones.

*The variants* (the user's letters, the arm names on branch `exp/xd_simplify_20261214` in brackets):

| variant (arm) | removed from XD | why it is in |
| --- | --- | --- |
| R (VR) | the final root swap | the user |
| P (VP) | the final prune | the user |
| A (VA) | root swap and prune | the user |
| B (VB) | pass swaps and prune; root swap kept | the user |
| C (VC) | pass swaps, root swap and prune | the user |
| WR (VWR) | pass swaps and root swap; prune kept | the last cell of the 2 x 2 x 2 below; an end-step branch, so almost free |
| NR (VNR) | re-selection and root swap | the joint ablation the user asked to keep |
| XDW, XDN | pass swaps; re-selection (phase N's arms, run again) | the searches B, C, WR and NR branch from |
| XDG | greedy unions in place of the node MIQP at wide nodes | the XDG comparisons the user asked to keep; a labelled baseline, never a candidate |

- *Unchanged in every variant:* node generation with the wide-node price, re-selection (except NR), the single-meter
  polish, the certificate. There is no decided step, as in XD.
- *Two forms.* Each V removes its steps where a new tree is finished; the previous leader is refined as in XD. The form
  VL also removes them from the previous leader's refinement. V and VL differ only at a probing day's end.
- *Factorial cells.* XD, VR, VP, VA, XDW, VWR, VB, VC are the 2 x 2 x 2 of pass swaps x root swap x prune. XD, VR, XDN,
  VNR are the 2 x 2 of re-selection x root swap.

*Shared search.* Arms that differ in end steps alone share one search per case (main_cases.one; day_replay's starts
with arms joined by "+"):
- XD's search serves XD, VR, VP, VA.
- XDW's serves XDW, VB, VC, VWR.
- XDN's serves XDN, VNR.

Within a group the trees differ by the end steps alone. That makes the comparison solver-controlled by construction:
only the root swap's node MIQP and the certificate solve apart. A variant's run time = the shared search + its own end
steps and certificate. B, C and WR also differ from XD in the search; XDW is their search-matched reference.

*Code.* Branch `exp/xd_simplify_20261214` at 49e9c13, from e61cc54 (phase N's).
- Settings `root_swap`, `end_prune` (new tree) and `prev_root_swap`, `prev_prune` (the previous leader) are True in XD
  and every older arm. XD's calls are the tag's: finish gets no new argument when the root swap is on.
- The arms above; the search sharing.
- Logging only: each start and each day end logs both places step by step (`end_trace`) and the day end's solves; each
  start logs its solves (`solve_log`, the certificate's apart).
- Tests `ptid/tests/test_xd_simplify_arms.py`; the full suite passes on this PC (490).

*Stages.* One queue, `phaseO/phaseO.sh`, on the server, seed 81 first. The picker `phaseO/phaseO_pick.py` applies the
screen below and reads nothing else.
- **O1, seed 81:** 8 + 0 (main_cases run) and 5 + 0 (day_replay's starts from 120 passive hours) for the four searches
  (XD's, XDW's, XDN's, XDG) and their branches: 128 searches, 224 trees.
- **O2, seeds 82-83:** 8 + 0 and 5 + 0 of XD's search (XD, VR, VP, VA) and XDG, in every case: XD is the reference and
  XDG the kept comparison. XDW's and XDN's searches run only when one of their variants is promising on seed 81
  (`pick1`).
- **O3, seeds 81-83:** 6 + 0 for XD's search and XDG, and for XDW's and XDN's when one of their variants is promising on
  seeds 81-83 (`pick2`). Then 5 + 1 (a probing day from each 5 + 0 start; x + 1 is read against (x + 1) + 0, its own
  6 + 0) for XD, XDG and the promising variants, simplest first, at most 5 as V. At most 2 maximal ones also run as VL
  (no other promising variant removes a superset of their steps), replayed from V's starts.
- Then the wrong-certificate check over every file (every false cabinet line).

*The screen (recorded before any row; the picker's rule).* At a point, on the cases both have, V against XD; kept =
meters in the root-preserving MAST with the truth. V passes when:
1. its net kept meters are at least -0.5% of all meters, and its worse cases are at most its better cases + 1 (seed 81)
   or + 2 (seeds 81-83);
2. it finds at most 1 cabinet line fewer;
3. it has no more wrong certificates (the rows' own fields);
4. it has no missing case.

V is **promising** when it passes at 8 + 0 and at 5 + 0.

*The reading after O3 (recorded before any row).* A variant is **comparable** to XD when, at each of 8 + 0, 6 + 0,
5 + 0 and 5 + 1 on seeds 81-83 (48 cases each), all of these hold:
- **Accuracy:**
  - MAST as in the screen, with + 2.
  - Right paths and the meters behind cabinets each at most 1.0 point below XD.
  - Exact trees (the whole tree equal to the truth) at most 2 fewer.
  - False lines at most 3 more.
- **Cabinets:** at most 1 cabinet line fewer at a point. One lost or gained line alone neither condemns nor clears a step.
  Each one is traced to the step that made the difference, and to proved or stopped solves.
- **Reliability:**
  - Wrong certificates (the full check) no more than XD's; certified cabinet lines at most 1 fewer.
  - Search-stopped trees at most 2 more; no failed run.
- **At 5 + 1, also:** its 5 + 1 against its own 6 + 0 (better / worse) at most 2 cases worse than XD's. Questions asked
  and CNY a day are reported.
- **Computation:** minutes per tree (mean, max) and node MIQPs, reported.

Among comparable variants the **simplest** is preferred: the most steps removed (C 3; A, B, WR, NR 2; R, P 1), then the
shorter run time. If none is comparable, XD stays. Either way the choice is the user's. A new version needs its own
freeze and amendment; until then XD stays frozen as the reference. MAST accuracy comes first in every table. Then:
exact trees, right paths, behind cabinets, cabinet lines, false lines, certificates, minutes, and the solver check (per
step and kind, the certificate apart).

*How "why" is read.* For each arm, each step's own record (`trace`; `end_trace` in the rungs):
- what the root swap took out and added (gain, price, proved or stopped);
- what prune cut (true or false, size, its node's children, rise against price);
- polish's moves.

Then the 2 x 2 x 2 and the 2 x 2 case by case. A step **compensates** for another when removing it alone changes
nothing but removing both loses (or the reverse). At 5 + 1, the new tree's end steps and the previous leader's
refinement are reported apart: what each changed, and which tree was kept.

*Predictions from phase N's traces* (recorded before any row; offline, scratchpad `phaseO_predict.py`,
`phaseO_root.py`; exact where the root swap changed nothing):
1. **8 + 0, seeds 81-83:**
   - VR = XD in 48 of 48 (XD's root swap changed no tree).
   - VP = VA = XD + 2 meters on M2p_1 s81 and N0_0 s83: MAST 2950 vs 2946 of 2988, cabinet lines 56 and 56. These are
     prune's only two cuts in XD, both true 3-meter lines at an 18-child node, removal rise 5.2-5.3 H under the price
     6.24 H.
2. **Without pass swaps, the root swap does work.** In XDW it added the cabinet line in 3 seed-81 cases (M1_1, M2s_0,
   M2p_0), each replacing a false 34-47-meter line, gains 46-55 H, proved.
   - So VC and VWR are predicted to lose up to 3 cabinet lines on seed 81 at 8 + 0 and to fail the screen there.
   - VB = XDW + prune's two lines: XDW's one loss (M2p_0 s81, -3, fully proved) stays.
3. **Without re-selection, the root swap and prune do work.** In XDN the root swap removed a false 31-44-meter line in
   6 cases (MAST +2 to +14 each), and prune cut 22 lines, 19 of them false. VNR is predicted to lose on those cases
   unless prune takes over.
4. **5 + 0:** prune also cuts small true lines there (phase N: XDP's 9 gains at 5 + 0 were mostly 3-5-meter true lines
   that the price removes in prune). So VP and VA are predicted better than XD at 5 + 0. The root swap's effect at
   5 + 0 was never logged.

*Cost.*
- O1: about 50 job-hours.
- O2: 70-140.
- O3: 6 + 0 30-60; 5 + 1 150-290 (a probing day is about 40 minutes a tree).
- In all about 300-550 job-hours: 8-11 h on the 64-vCPU server, about $30-40. The long M2p trees set the stage tails.

*Smoke test on this PC (2026-12-14 ~03:00 UTC, after the plan and predictions above; a code check, not phase O's rows).*
Seed 81, 8 + 0, uncommitted code equal to the branch's first commit:
- **A1_0, XD, VR, VP, VA:** XD searched and VR, VP, VA reused its search (10 min for the four). The root swap was
  skipped in VR and VA, prune in VP and VA. The four trees are identical (cabinet line found and certified).
- **M1_1, XDW, VB, VC, VWR:** the four trees are identical (cabinet line found). XDW's and VB's root swap added the
  cabinet line, as in phase N. In VC and VWR, which have no root swap, the polish moved one meter and reached the same
  tree.
- **5 + 0 starts, A1_0, XD+VR+VP+VA in one job:** one file per arm; VR, VP and VA reused XD's search; the trees are
  identical. Each start logs its end steps and its solves (search, root swap, certificate, questions). This check found
  one logging bug: the end steps' seconds were negative in shared starts. Fixed in 49e9c13 (logging only); full suite
  490 passed.

So prediction 2 already fails on M1_1: there the polish substitutes for the root swap. The predictions stand as
recorded.

*Result (2026-12-14, after the last row; report `phaseO/SIMPLIFY_REPORT.md`, rows and logs in `phaseO/`).* Launched
03:50 UTC on the server (the user: "Yes, start it"); all 58 run groups exit 0. The wrong-certificate check finished
16:37 UTC: o_wrong was split by file (`wrong_par.sh`, same code and command; the first 13 files in
`o_wrong_part1.log`). Rows copied, checksums equal; the box stopped.
- **Picker:** pick1 extended XDW's and XDN's searches to seeds 82-83. pick2: VR, VP, VA and VNR promising; VB, VC
  and VWR not (5 + 0: -21 to -32 meters, -2 to -4 cabinet lines). 5 + 1 ran for VR, VP, VA, VNR, VAL and VNRL.
- **The reading (48 cases a point; MAST first):**
  - **Comparable: VR and VA.** VR gives XD's trees at 8 + 0, 6 + 0 and 5 + 0, and -4 meters at 5 + 1 (one case,
    noise). VA: +4, +2, +0 and +0 meters at 8 + 0, 6 + 0, 5 + 0 and 5 + 1, cabinet lines equal (+1 at 5 + 1).
  - **VP** fails one criterion: 3 more search-stopped trees at 5 + 1, in the day-end search it does not change. The
    variants' days ran later, under heavier load.
  - **Not comparable:** VAL and VNRL (5 + 1: -6 meters, -2 cabinet lines). VNR (behind cabinets -2.2 pt at 6 + 0,
    -1.9 pt at 5 + 1). VB, VC and VWR (the screen).
  - 0 wrong certificates in the full check everywhere.
  - The simplest comparable variant is **VA**: no final root swap or prune on a new tree; the previous leader still
    refined as in XD.
- **Predictions:**
  1. Held: VR = XD 48 of 48 at 8 + 0; VP = VA = +4 at 8 + 0, as predicted.
  2. Partly held: VC and VWR lost 2 cabinet lines at 8 + 0, not 3 (the polish reached one).
  3. Held in mechanism (the root swap and prune removed the false lines), but VNR lost only 9 meters at 8 + 0:
     prune took over.
  4. Failed: VP and VA were not better at 5 + 0 (+0 net, 4 better / 1 worse).
- **Why the steps stay or go:**
  - Inside each run, the root swap changed none of XD's 144 new trees, and prune on them gave net -6 meters.
  - In the previous leader's refinement the root swap is needed. VA and VAL enter the day end with the same leader
    (48 of 48), and their trees differ in 5 cases: 4 cabinet lines found, 1 lost.
  - Pass swaps and re-selection are needed (B, C, WR and NR fail); the end steps only partly stand in for them.
- **Status:** nothing adopted. XD stays frozen. The choice, and whether to test "VA with the leader refined by the root
  swap alone" first, is the user's.

*Follow-up: the leader's prune, VAS (planned 2026-12-15, before any row; the user: "Test leader step first").*
- **Why.** In phase O's 5 + 1 days only the root swap did work in the previous leader's refinement. The leader's prune
  cut 1 line in VA's 48 days (N0_0 s83, where the leader was then not kept), and the leader's polish moved no meter.
  The polish stays (the user: polish unchanged). So the open step is the leader's prune.
- **The arm.** VAS = VA with the previous leader's prune off:
  - a new tree gets no root swap and no prune (as VA);
  - the previous leader gets the root swap and the polish at m (VAL turned the root swap off too);
  - 3 steps removed from XD.
  - VAS = VA at 8 + 0, 6 + 0 and 5 + 0 by construction (nothing there has a previous leader), so VA's rows stand for
    it there. Branch `exp/xd_simplify_20261214` at 857dd2f; tests in `test_xd_simplify_arms.py` (full suite 491
    passed on this PC).
- **Runs (O4, `phaseO.sh` with `PART=leader`):**
  - VAS at 5 + 1 on seeds 81-83 (48 cases), from VA's 5 + 0 starts (`starts_o_VA_*`, `day_replay --arm VAS`).
  - At the same time, VA's 5 + 1 again from the same starts (**VA2**, files `o_x5_VA2_*`). In phase O the variants'
    days ran later than XD's, under heavier load: generation MIQPs stopped 15-18 times against XD's 10, so stopped
    counts and minutes could not be compared. VA2 is the same-load reference for them, and VA2 against VA measures
    the run-to-run noise.
  - Then the wrong-certificate check on the 4 new files.
- **The reading (recorded before any row):**
  1. *VAS against XD at 5 + 1:* phase O's reading ("comparable"), with one change. Search-stopped trees and minutes
     are judged against VA2 (same load) and only reported against XD.
  2. *VAS against VA2, case by case (the step's own effect):*
     - MAST: net kept meters at least -0.5% of all meters, and worse cases at most better + 2.
     - Right paths and meters behind cabinets at most 1.0 point lower; exact trees at most 2 fewer; false lines at
       most 3 more; cabinet lines at most 1 fewer.
     - Wrong certificates (full check) no more; search-stopped trees at most 2 more; no missing case.
     - Each case whose final tree differs is traced: the same leader into the day end, the same leader after the root
       swap and polish, then either the leader's prune or noise (with its stopped solves).
  3. If VAS passes 1 and 2, it is the simplest comparable variant (3 steps removed), and the choice between VAS, VA
     and XD is the user's. Otherwise VA stays the simplest. Nothing is adopted here: a new version needs its own
     freeze and amendment. `PART=rest` stays on hold; seeds 93-94 stay untouched.
- **Predictions** (from VA's phase O rows, offline; scratchpad `o_leader_case.py`, `o_leader_time.py`):
  1. VAS = VA2 in the final tree in every case where VA2's leader prune cuts nothing (VA: 47 of 48).
  2. N0_0 s83: VA's leader prune cut a true 3-meter line, (18, 19, 20). The leader was then not kept (H 4070.4
     against the new tree's 4064.3). Without the prune the leader keeps 55 of 55 meters and may be kept. Either way
     the final tree has 55 of 55 (the new tree has too). So VAS's kept meters = VA's in 48 of 48, cabinet lines equal.
  3. Time: the leader's whole refinement took 54 s a day in VA (2594 s over 48 days), against 18-131 minutes a day.
     The saving is under 1% of a day.
  4. VA2 against VA: the same final tree in at least 46 of 48 (phase O: XD and VA 47 of 48, with the same leader
     into the day end in 48).
- **Cost:** 96 probing days, about 86 job-hours (VA's 48 days took 2577 job-minutes, the longest 131); with 62 slots
  about 2.5 h, plus the preflight and the wrong check: about 3 h on the 64-vCPU server, about $11.
- **Smoke test on this PC** (2026-12-15 09:05 UTC, after the plan above; a code check, not one of O4's rows).
  A1_1 s81's probing day under VAS from VA's start, at 857dd2f, took 20 min:
  - the row records refit_arm VAS and start_arm VA;
  - the new tree had no root swap and no prune;
  - the leader's root swap ran (proved), and its prune was skipped;
  - the leader into the day end, the leader after finish, and the final tree all equal VA's phase O row.

*Result of the follow-up (O4, 2026-12-15; report `phaseO/LEADER_REPORT.md`).*
- **Run:** `PART=leader`, launched 09:06 UTC from `~/Topo_O4` at 857dd2f. Preflight passed 09:09: pytest 491 passed
  there, and XD's settings equal the tag's. All 8 groups exited 0, and "phaseO: all done" was logged at 11:23:58 with no
  failed group.
  - The box's auto-stop powered it off after the last process, before the final copy. It was started again at
    13:22 UTC for the copy only (the user: "Yes, start it").
  - All 16 O4 files were copied with checksums equal: 96 rows, 4 day-group logs, 4 wrong-check logs, `pytest_O4.log`,
    the 2 settings files, `phaseO_leader.log`. The box was then stopped.
- **The reading (48 cases at 5 + 1; MAST first):**
  - **VAS against VA2 (the leader's prune alone): COMPARABLE.** The same final tree in 48 of 48 cases, so every
    measure is equal: MAST 99.3%, right paths 92.7%, behind cabinets 87.0%, 40 exact trees, 53 of 60 cabinet lines,
    8 false lines. Search-stopped trees: 9 against 10.
  - **VAS against XD (phase O's reading): COMPARABLE.**
    - MAST: +0 meters (0 better, 0 worse). Right paths, behind cabinets, exact trees, false lines and cabinet lines are
      all equal; certified +1.
    - Search-stopped trees: 9 against VA2's 10 (same load), against XD's 8 (reported).
    - 5 + 1 against its own 6 + 0: 1 case worse, as for XD.
  - **Wrong certificates, full check:** 0 for VAS and for VA2: 0 of 20 false cabinet lines at the 5 + 0 start, 0 of
    7 at 5 + 1.
  - **VA2 against VA (run-to-run noise):** the same final tree in 47 of 48 cases. In M2p_0 s83 the hourly orders and
    fits differed and both day-end searches had stopped solves; VA2 has 73 of 74 meters like VA, but 1 cabinet line
    fewer.
  - **So VAS is the simplest comparable variant:** 3 steps removed from XD (the root swap and prune on a new tree, and
    the previous leader's prune). The leader is refined by the root swap and the polish at m alone.
- **Solver check (same load, VAS against VA2):**
  - Generation node MIQPs stopped 13 against 16, other node MIQPs 12 and 12; root swaps all proved (48 each).
  - VAS had 1 pass-swap node MIQP stopped (gap 10.6 in H, at least m). No difference between VAS and VA2 rests on
    it, since the final trees are equal.
  - Day minutes: mean 60.7 against 60.0, max 128.7 against 128.5. XD's phase O days (43.8 mean) ran under lighter load.
- **Predictions (all held):**
  1. VAS = VA2 in the final tree in 47 of 47 cases where VA2's leader prune cut nothing (48 of 48 in all).
  2. N0_0 s83: VA2's leader prune again cut the true line (18, 19, 20), and its leader was not kept. VAS's unpruned
     leader was kept, so VAS keeps the leader in 46 days against 45. The final tree has 55 of 55 meters in both, and
     VAS's kept meters equal VA's in 48 of 48.
  3. Time: the leader's refinement took 2179 s over 48 days in VAS against 2248 s in VA2. That is about 1.4 s a day
     less, against about 60 minutes a day.
  4. VA2 = VA in 47 of 48 cases (at least 46 predicted).
- **Caveat:** the leader's prune acted once in 96 VA-type days (VA and VA2, the same case both times) and cut a true
  line both times. Its removal changed nothing here. The test covers one probing day (5 + 1) on seeds 81-83.
- **Status:** nothing adopted. XD stays frozen. The choice between VAS, VA and XD is the user's; a new version needs
  its own freeze and amendment. `PART=rest` stays on hold; seeds 93-94 stay untouched.

### Phase P: VAS, the fourth freeze's candidate (planned 2026-12-15, before any row; the user: "Yes, go with VAS")

*Why.* VAS is the simplest comparable variant (phase O and its follow-up). Before the freeze, two gaps are closed on
development seeds:
- VA and VAS ran only on seeds 81-83. XD also ran on 84-86 (phase M), where its one known wrong certificate is
  (M2p_1 s86 at 8 + 0, a 21-meter line, gaps 9.05 and 4.88).
- Phase N's ablation removed one part at a time from XD, not from VAS. The paper's ablation table should remove each
  part from the method it describes.

XD stays frozen (freeze-20261213) until a new tag. `PART=rest` of phase N stays on hold; seeds 93-94 stay untouched.

*VAS* (Algorithm 1 as proposed now): the vote pool and the first tree MIQP; passes of line generation (node MIQP,
240 s, wide-node price gamma 0.5 at nodes wider than K = 9), re-selection and pass swaps, until stable (at most 8). A
new tree then gets the polish alone (no root swap, no prune), then the certificate. At a probing day's end, the
previous leader is refined by the root swap and the polish at m (no prune) and kept unless the new tree beats it by m.
No decided step.

*The order.*
1. **Run 1 (`phaseP.sh`, `PART=dev`; development seeds only, no tag):** the preflight, then P1 and P2 below, then the
   wrong-certificate check of every new file. Then a report for the user's review.
2. **The freeze, on the user's word after that review:** the tag `freeze-2026121x` on the commit run 1 ran (below),
   the server preflight at the tag, then the registration amendment for 93-94 (drafted in
   `phaseP/amendment_draft.md`), recorded after the tag and before any 93-94 row.
3. **Run 2 (the confirmation on 93-94),** only on the user's word after the amendment. Like phase N's `PART=rest`, it
   also holds the development rows the paper's tables lack for VAS (seeds 81-83: 7 + 0, the rungs 4 + 1, 6 + 1,
   7 + 1, the cables). They are listed in run 2's own plan, recorded before it.

If run 1 shows that VAS is not comparable to XD on seeds 84-86, or the user drops a part after the ablation, there is
no tag on this commit: the result is reported and the user decides.

*Code.* Branch `exp/xd_simplify_20261214` at 02c7550 (from 857dd2f: arms only). The ablation arms are phase N's arms
with VAS's end steps, so each shares phase N's arm's search (`identify.END_ONLY`) and differs from VAS in one part
alone. Tests in `ptid/tests/test_xd_simplify_arms.py`; full suite 492 passed on this PC.

| arm (the part off) | the switch, from VAS | shares the search of | what it turns off |
| --- | --- | --- | --- |
| VASG (greedy at wide nodes; a labelled baseline) | `wide_node_greedy` | XDG | the node MIQP at wide nodes in line generation and the swaps; the leader's root swap and the certificate keep it |
| VAS1 (vote pool off) | `first_votes` 3 to 1 | XD1 | the vote pool's threshold: every builder's line enters |
| VASN (no re-selection) | `select` | XDN | the tree MIQP over each pass's lines and the added ones |
| VASP (no wide-node price) | `node_gamma`, `prune_gamma`, `root_gamma` 0 | XDP | the price everywhere: generation, swaps and the leader's root swap |
| VASB (no node MIQP at all) | SB's settings | SBD | the node MIQP: wide nodes skipped; no root swap, no certificate (N/A) |
| XDE (no polish; phase N's rows) | `end_steps` | VAS | the polish; at x + 0 XDE and VAS less the polish run the same steps |
| VC (no pass swaps; phase O's rows) | `node_swap` | XDW | the swaps after each pass; at x + 0 VC = VAS less them |

*Run 1, the groups* (`phaseP/phaseP.sh PART=dev`; the registered budget; 16 workers a group; phaseO.sh's scheduler):
- **P1, seeds 84-86 (48 cases a point):**
  - 8 + 0 and 6 + 0: `main_cases run --arms SB,XD,VAS`. XD and VAS share one search per case, so their trees
    differ by the end steps alone. SB and the builders come in the same rows.
  - 5 + 0: day_replay's starts from 120 passive hours, `XD+VAS` (one search).
  - 5 + 1: the probing day from each arm's own start, VAS and XD.
- **P2, seeds 81-83 at 8 + 0 (48 cases each):** `XD,VAS` (VAS again, the noise floor against VA's phase O rows),
  `XDG,VASG`, `XD1,VAS1`, `XDN,VASN`, `XDP,VASP`, `SBD,VASB`. Phase N's arm comes free with each search, as a check that
  it reproduces. VASP also at 6 + 0 (`XDP,VASP`) and at 5 + 0 (starts `XDP+VASP`), as XDP in phase N.
- **The wrong-certificate check** of each new file (every false cabinet line), after its group.
- No repeats: at 8 + 0 phase N's 84 repeated trees all equalled their first runs.

*The reading of P1 (recorded before any row).* VAS against XD from this run, case by case, by phase O's reading
("comparable") at each of 8 + 0, 6 + 0, 5 + 0 and 5 + 1:
- MAST net kept meters at least -0.5% of all meters, worse cases at most better + 2.
- Right paths and behind cabinets at most 1.0 point lower; exact trees at most 2 fewer; false lines at most 3 more;
  cabinet lines at most 1 fewer.
- Wrong certificates (full check) no more than XD's; certified cabinet lines at most 1 fewer; search-stopped trees at
  most 2 more; no failed run or missing case.
- At 5 + 1, also against its own 6 + 0: at most 2 cases worse than XD's.

XD here against phase M's XD on the same cases is the noise floor, reported. Each lost or gained cabinet line is
traced to the step and to proved or stopped solves. If VAS is comparable at all four points, the freeze goes ahead on
the user's word; if not, no tag.

*The reading of P2 (recorded before any row).* Phase N's reading with its refinements, with VAS (this run) in XD's
place:
- Each arm against VAS on the same 48 cases, case by case. The columns, in order: MAST accuracy (paired wins, losses
  and ties with the one-sided sign test), right paths, behind cabinets and cabinet lines, F1, false lines,
  certificates and wrong certificates, minutes, and the solver check. Reported on all cases and solver-controlled (no
  topology-search MIQP stopped in either tree).
- *Noise floor:* VAS here against VA's phase O rows (= VAS at x + 0), and each phase N arm here against its phase N
  rows.
- *Each part is judged by its purpose* (phase N's table): necessary, redundant, a trade-off, or not shown either way.
  The verdict rests on the mechanism in the trace and the paired columns, not on a sign test alone or a single
  cabinet line.
- Whether a part is dropped is the user's call. Dropping one changes the method: no tag on this commit, and a new
  candidate first.

*Predictions (offline from phase N's, phase O's and phase M's rows; scratchpad `p_predict.py`).*
1. The ablation at 8 + 0 (seeds 81-83). Each VAS arm's tree is its phase N arm's tree before prune, where the root swap
   changed nothing (every case but 6 of XDN's). Against VAS (VA's phase O rows, 98.7% MAST, 56 of 60 cabinet lines,
   6 false lines, 38 exact):

   | arm | net meters (better / worse) | cabinet lines | false lines | exact |
   | --- | --- | --- | --- | --- |
   | VASG | +0 (1 / 1) | 54 | 8 | 38 |
   | VAS1 | -2 (1 / 4) | 57 | 10 | 34 |
   | VASN (42 cases) | -120 (1 / 14) | 50 vs 50 of 54 | 24 vs 6 | 22 vs 32 |
   | VASP | -100 (1 / 8) | 58 | 13 | 32 |
   | VASB | -1196 (0 / 36) | 0 | 21 | 10 |
   | XDE (no polish) | -5 (0 / 5) | 48 | 19 | 35 |
   | VASP at 6 + 0 | -82 (2 / 7) | 48 vs 49 | 22 vs 15 | 28 vs 30 |

   So: the node MIQP, the price, the polish and re-selection are necessary. Without prune, re-selection matters far
   more than in XD (XDN: -7). The vote pool and the greedy search are trade-offs (minutes, as in phase N).
2. VAS here = VA's phase O trees at 8 + 0 in at least 47 of 48. Each phase N arm here = its phase N trees in at least
   46 of 48.
3. Seeds 84-86, 8 + 0 and 6 + 0: VAS = XD's tree plus the lines XD's prune cut. From phase M's XD that is -5 meters
   at 8 + 0 (2 better, 1 worse; prune cut in A1_0 s85, a 13-meter line, M2s_1 s84 and M2s_0 s86), and -1 at 6 + 0
   (3 / 1); cabinet lines equal. VAS is comparable at both points.
4. Seeds 84-86, 5 + 0 and 5 + 1: comparable, as on seeds 81-83 (phase O and its follow-up).
5. M2p_1 s86 at 8 + 0: XD and VAS both repeat the known wrong certificate (the same search and line; prune does not
   touch it). No other wrong certificate.

*Cost.* About 220 job-hours: P2 about 90 (phase N: 10 job-hours per 48 trees at 8 + 0, 13 at 6 + 0; VAS1 about twice
as long), P1 about 125 (5 + 1 days about 43 job-hours per 48), the checks about 5. With 62 slots and the long M2p
cases at the tail, about 6 h on the 64-vCPU server, about $21.

*Queue and smoke test (2026-12-15, after the plan above; a code check, not one of phase P's rows).*
- `phaseP/phaseP.sh` (`PART=dev`, from `~/Topo_P` at 02c7550): `DRYRUN=1` lists 28 groups. They are the two start
  groups first, then VAS1, P1's 8 + 0 and 6 + 0, the other ablation groups, the two 5 + 1 day groups, and 15
  wrong-certificate checks, one per file. The preflight checks: the commits and clean checkouts, the full pytest, XD's
  settings equal to the tag's, VAS and each ablation arm built as stated, and no seed-93/94 row.
- On this PC, A1_0 s81 at 8 + 0 with `XDN,VASN` (6 min):
  - XDN gave phase N's XDN tree.
  - VASN shared XDN's search: the same tree before the end steps and the same solves.
  - VASN's root swap was skipped and its prune did not run; the polish moved 1 meter, and the certificate ran.
  - VASN's tree = phase N's XDN tree before prune, as prediction 1 assumes. It holds the two lines XDN's prune cut
    (10 and 15 meters), both false, so it has 2 false lines against 0.

*Run 1 on hold: the previous leader's root swap (2026-12-15, before any phase P row; report
`phaseP/LEADER_SWAP_CHECK.md`).* The user asked, before the freeze, whether VAS's root swap on the previous leader gets
around the margin m: the keep rule needs the new tree to beat the leader by m, while the root swap keeps any fall in H.
Three day-end rules were applied to O4's 48 VAS day ends (5 + 1, seeds 81-83), with the day's data, the previous leader
and the new tree fixed (rebuilt from VAS's logged orders; logged H reproduced, no new solve):
- VAL: the leader's polish at m only.
- VAS: as logged.
- VAS-M: the swap kept only when H falls by at least m from the original leader.

Result:
- The swap changed the leader in 5 of 48, every time with a fall below m (0.32 to 3.52 against 4.6). So VAS-M = VAL in
  48 of 48.
- In 4 of the 5 the swapped leader is the new tree that the keep rule had refused.
- VAS's whole lead over VAL comes from these 5 changes, 4 right and 1 wrong (M1_1 s83): +6 meters (99.33 against
  99.13% MAST), +2 cabinet lines (53 against 51 of 60), -2 false lines.
- x + 0 is unchanged.

Phase P's run 1 is held until the user decides whether the method keeps the leader's root swap.

*The day-end decision rule (planned 2026-12-15, recorded before any of its results; the user: remove the leader's root
swap, "but before freezing VAL, I would like to investigate the day-end decision rule more systematically").*

*Why.* The leader's root swap only ever made changes below m, and 4 of its 5 changes gave the new tree. So does the
final topology at a day's end need m at all? The three uses of m are kept apart:
- the hourly leader switching of Algorithm 2: m stays;
- the final topology estimate at the day's end: under test, 0 or m;
- the certification of lines: m stays. A tree can be the best estimate while some of its lines stay uncertified.

*Candidates* (fixed per case, on VAS's own day data rebuilt from its logged orders):
- T_L: the previous leader with the existing polish (moves gaining more than m);
- T_N: the new tree of Algorithm 1;
- T_R: the previous leader after VAS's root swap and polish (VAS's logged tree; no new solve).

*Rules.* Each takes the lowest-H candidate of its set and switches to it only when it lies more than the margin below
T_L. A tie keeps T_L.

| rule | candidates | margin |
| --- | --- | ---: |
| A (VAL) | T_L, T_N | 4.6 |
| B (VAL-0) | T_L, T_N | 0 |
| C | T_L, T_N, T_R | 4.6 |
| D | T_L, T_N, T_R | 0 |
| VAS (reference) | as logged: T_R kept unless T_N beats it by m | |
| VAS-M (reference) | T_R only when at least m below the entering leader; then as VAS | |

T_L is the "same original leader" of the user's rule. A polish move gains more than m, so T_L passes either margin
against the entering leader, and A equals VAL's sequential rule by construction.

*Comparisons:* A against B (the day-end margin), A against C (the root swap at m), B against D (the root swap at 0), VAS
against B (can a simpler, consistent rule match VAS?).

*Runs.*
- Seeds 81-83: O4's 48 VAS day rows on this PC, `leader_fixed.py` with `--certs` (code 5c98c38); no new probing day.
- Seeds 84-86: run 1 gains one group, `p_rules_s8486`, the same script on VAS's 5 + 1 rows after their day group. The
  rules differ only at the day's end, and VAS's day holds T_R, so all six share one trajectory and one day's data. XD
  keeps its own end-to-end 5 + 1 as the reference. The rest of run 1 is unchanged: P1's points, P2's ablation and the
  wide-node price checks.

*Reported:*
- Per rule at 5 + 1, seeds 81-83 and 84-86 apart and together: MAST first, then exact trees, right paths, behind
  cabinets, cabinet lines, false lines, certificates (correct: certified true cabinet lines; wrong: the rows' field and
  the full check), the day end's minutes (the leader's root swap's node MIQP, which A and B do not run) and that
  MIQP's solver status. Paired wins, losses and ties for each comparison.
- Every affected case (where the rules, or a margin in [0, m], pick different trees). On seeds 81-83 these are at
  least the 9 cases the user listed: A2p_1 s81, M2p_1 s81, M1_1 s83, M1_0 s82, M2p_0 s83 (the swaps) and M2s_0 s81,
  A1_0 s82, M2s_0 s82, M2p_1 s83 (the new tree less than m below the leader). For each: every candidate's H, MAST and
  right paths, exact cabinet lines, true and false lines gained or lost by switching, correct and wrong certificates,
  and the structural reason (the lines that differ between T_L and the lower tree, their size and truth, and the
  meters whose path changes).
- The margin sweep from 0 to m, with the observed falls as breakpoints, for {T_L, T_N} and {T_L, T_N, T_R}: MAST,
  right paths, cabinet lines, false lines and wrong certificates, seeds 81-83 and 84-86 apart. It is read, not tuned:
  the candidates stay 0 and m.
- Each rule's 5 + 1 against its own 6 + 0 (VAS's 6 + 0: the day end does not act at x + 0), and against XD.

*Decision criteria* (recorded before any result; on seeds 81-86 together, 96 cases at 5 + 1, also reported per seed
group):
1. **The day-end margin (B against A):** margin 0 is chosen when B is at least as accurate as A:
   - MAST net kept meters at least 0, and paired worse cases at most the better ones;
   - no fewer cabinet lines;
   - no more wrong certificates (full check).

   Otherwise m stays at the day's end. A tie goes to B, the user's preferred design.
2. **The leader's root swap (C against A, D against B, at the margin chosen in 1):** it stays only when it changes a
   final tree and its rule is better (MAST net kept meters above 0, no more wrong certificates). Otherwise it is
   dropped; a tie drops it (one step fewer).
3. **Against XD:** the chosen rule is read by phase O's "comparable" reading, as P1. At 8 + 0, 6 + 0 and 5 + 0 its
   trees are VAS's; at 5 + 1 they are its own, including its 5 + 1 against its own 6 + 0 (at most 2 cases worse than
   XD's). VAL failed this at 5 + 1 on seeds 81-83 (-6 meters, -2 cabinet lines). A failure is traced case by case (the
   rule, or the noise of XD's separate day), and the choice is the user's.
4. VAS and VAS-M are references only.
5. Nothing is adopted here. The freeze, its amendment and seeds 93-94 wait for the user's review. XD stays frozen;
   VASG, HG-W, the hourly switching rule, the line prices and the resource model are unchanged.

*Predictions* (before any result; mechanical, from the first check's H values; the accuracy of the 4 new cases' new
trees and of M2p_0 s83's new tree has not been looked at):
1. A = VAL = VAS-M = C in 48 of 48 on seeds 81-83: no T_R lies m below T_L.
2. B = D in 48 of 48 (the user's expectation). T_R equals T_N in 4 of the 5 swaps, and in M2p_0 s83 T_N lies below T_R.
3. B differs from A in exactly the 9 cases above (falls 0.32 to 4.02, all below m).
4. B against VAS: the same tree in A2p_1 s81, M2p_1 s81, M1_1 s83 and M1_0 s82. A different tree in M2p_0 s83 (T_N
   against T_R) and in the 4 new cases (T_N against T_L). No prediction of the direction.

*Result on seeds 81-83 (2026-12-15; report `phaseP/DAY_END_RULES_s8183.md`, plot `phaseP/day_end_rules_s8183.png`,
data `phaseP/rules_s8183.json`; code 5c98c38 for the run, 5adcc02 for the report).*
- The rebuild reproduced the logged H and VAS's trees in 48 of 48. T_L equals the entering leader in 48 of 48 (the
  polish at m moved nothing).
- All 4 predictions held: A = VAL = VAS-M = C and B = D in 48 of 48, and B differs from A in exactly the 9 cases.
- Per rule (48 cases; MAST, exact trees, right paths, cabinet lines, false lines; wrong certificates 0 everywhere,
  25 certified cabinet lines everywhere):
  - A = C: 99.13%, 38, 90.5%, 51 of 60, 10.
  - B = D: 99.20%, 42, 95.9%, 57 of 60, 5.
  - VAS: 99.33%, 40, 92.7%, 53, 8.
- Criterion 1 (the day-end margin): B against A gains 2 meters (6 better / 3 worse) and 6 cabinet lines, with no more
  wrong certificates. Margin 0 passes on these seeds.
- Criterion 2 (the leader's root swap): it changes no final tree under either margin. Dropped.
- Criterion 3 (against XD): B is comparable (-4 meters, 3 better / 2 worse, cabinet lines +4, false lines -3; its
  5 + 1 worse than its own 6 + 0 in 3 cases against XD's 1). A and C are not (-6 meters, -2 cabinet lines). XD's day
  trees equal VAS's in 48 of 48 here.
- The 9 margin cases:
  - 6 switches right. In 4 the leader's cabinet line missed one meter: the polish needs a gain above m and could not
    add it.
  - 2 wrong, at the two smallest falls (0.323, 0.884).
  - 1 mixed: M2p_1 s83 gains a cabinet line but adds a false 19-meter line, -8 meters.
- The sweep is read, not tuned. It is not monotone; MAST alone peaks in [3.356, 4.022) because of M2p_1 s83.
- The criteria are judged on seeds 81-86 together. Seeds 84-86 come from run 1 (`p_rules_s8486`, code now 5adcc02,
  script md5 873889e9), still on hold until the user says go.

*Run 1 result (2026-12-16; reports `phaseP/RUN1_REPORT.md`, `phaseP/DAY_END_RULES_s8486.md`,
`phaseP/DAY_END_RULES_s8186.md`).* The coordinator launched run 1 on the user's "run" (2026-12-15 19:33 UTC). It ended
2026-12-16 01:43 UTC: 29 groups, all exit 0. All 55 files were copied here, md5 identical; the box was stopped.
- **P1 (seeds 84-86): VAS is comparable to XD at all four points.** Net meters against XD: 8 + 0 -5 (2 better / 1
  worse), 6 + 0 -1 (3 / 1), 5 + 0 +2 (3 / 1), 5 + 1 -6 (1 / 2). Cabinet lines are equal at x + 0 and +1 at 5 + 1.
  - At 8 + 0 and 6 + 0, VAS's tree is XD's tree plus the lines XD's prune cut, in 48 of 48.
  - The only wrong certificate is the known one (M2p_1 s86 at 8 + 0), in both.
  - SB keeps 56.5% of meters at 8 + 0; the best builder (chosen with the truth) keeps 16.9%.
  - Predictions 3-5 held.
- **P2 (seeds 81-83, 8 + 0), each part judged by its purpose:**
  - necessary: the node MIQP (-1196 meters), re-selection (-176; 31 false lines against 6), the wide-node price (-100,
    p 0.02; also at 6 + 0) and the polish (-8 cabinet lines);
  - tractability: the vote pool (-11, p 0.11; without it the first tree MIQP stops in 43 of 48, twice the minutes);
  - trade-offs: the pass swaps and the exact node MIQP at wide nodes (each 2 cabinet lines for more time).
  - No wrong certificate. Prediction 2 held (VAS = VA's phase O trees in 48 of 48); prediction 1 held except VAS1 (-11
    against -2: XD1's search changed in one case) and VASN (-176 on 48 cases against -120 on 42).
- **The day-end rule on seeds 81-86 (96 day ends), by the recorded criteria:**
  1. Margin 0 (B) passes against A (VAL): +14 meters (12 better / 5 worse), +11 cabinet lines (107 against 96 of 120),
     -12 false lines, wrong certificates 0 against 0.
  2. The leader's root swap is dropped. C = A in 96 of 96. D = B in 95 of 96 trees and 96 of 96 in accuracy (M2p_1 s84:
     an equally wrong line).
  3. Against XD, B passes every criterion but one:
     - MAST -3 of 5976 (5 / 4); cabinet lines +7; false lines -7; right paths +2.8 pt; wrong certificates 0 against 0.
     - It fails "5 + 1 against its own 6 + 0" by one case: worse in 5 against XD's 2 (limit 4). Each seed group alone
       passes (3 against 1, 2 against 1).
     - Traced: 1 of the 5 is the day itself (A2p_1 s83, every rule and XD alike). The other 4 are B's own switches
       (falls 0.215, 0.268, 0.884, 3.357).
     - A (VAL) fails 7 criteria (-17 meters, -4 cabinet lines).
  - By the recorded rule the choice is the user's. Nothing is adopted: XD stays frozen; no tag, no seed-93/94 row.
  - Prediction 2 (B = D) held on 81-83, and on 84-86 in accuracy but not in one tree.
  - The sweep is read, not tuned: cabinet lines fall from 107 to 96 and false lines rise from 14 to 26 as the margin
    goes from 0 to m; MAST is 98.63-98.64% up to 1.3 and 98.39% at m.

*The user's choice (2026-12-16, after the run 1 report): "Use B (margin 0)".* The candidate is now **VAL0** (code
f3c58cf on exp/xd_simplify_20261214).
- VAL0 is VAL with `Settings.prev_margin` False. A new tree gets the polish alone. At a probing day's end, the
  previous leader gets the polish at m (no root swap, no prune), and the new tree replaces it when its H is lower at
  all. A tie keeps the leader.
- The hourly leader switching and the certificates keep m. Every other arm keeps the day-end margin m.
- VAL0 differs from VAS only at a day's end, so it shares VAS's search and VA's starts. B in the rule study is VAL0's
  day end on the same fixed day data.
- Disclosed with the choice: B fails one criterion against XD (5 + 1 worse than its own 6 + 0 in 5 cases against XD's 2,
  limit 4). The 4 cases due to B's own switches are listed in `phaseP/DAY_END_RULES_s8186.md`.
- `phaseP/amendment_draft.md` is revised for VAL0. It stays a draft: it is recorded only after the user says to freeze,
  the tag is made and the server preflight at the tag passes. No seed-93/94 row exists.

### Phase Q: the fourth freeze (VAL0), its confirmation on seeds 93-94, and the random probing baseline

*Recorded 2026-12-16, before any phase Q row and before the tag.* The user: "Proceed with B (VAL-0) as the final
method. Remove the previous leader's root swap, select the lowest-H tree at the end of the probing day, and retain
m = 4.6 for hourly leader switching and certification. ... Freeze the verified version, register the amendment and
launch the formal confirmation experiments on seeds 93-94. ... Check whether we have previously conducted a
budget-matched random probing baseline ... Otherwise, add one on development seeds 81-86 at 5+1 ... The random probing
comparison can run alongside confirmation without changing the frozen method or delaying the registered experiments.
No further internal simplification or parameter tuning is needed at this stage."

*Why VAL0 (the adoption rationale).* Each step rests on development rows of seeds 81-86 only:
- A new tree's root swap changed no tree (phase O, 144 of 144), and prune on a new tree cut small true lines (net -6
  meters at 8 + 0). So Algorithm 1 ends with the polish alone (VA).
- The previous leader's prune acted once in 96 days and cut a true line (phase O4), so it is dropped (VAS).
- At the day's end, margin 0 (B) beat VAL's m on 96 day ends: +14 meters (12 better / 5 worse), +11 cabinet lines (107
  against 96 of 120), -12 false lines, wrong certificates 0 against 0.
- The leader's root swap changed no final tree under either margin (C = A in 96 of 96; D = B in accuracy in 96 of
  96), so it is dropped. VAL0 = VAL with `prev_margin` off.
- Phase P's ablation found every remaining part of Algorithm 1 necessary (node MIQP, re-selection, wide-node price,
  polish), the vote pool needed for tractability, and the pass swaps and exact wide nodes trade-offs.

*The one unmet development criterion (disclosed).*
- Against XD, B passed every registered comparability criterion but one, on the 96 pooled day ends:
  - its 5 + 1 was worse than its own 6 + 0 in 5 cases, against XD's 2 (limit: XD's + 2 = 4);
  - each seed group alone passed (3 against 1; 2 against 1);
  - the limit was set for 48 cases and was applied to 96 unchanged.
- Of the 5 cases, A2p_1 s83 is the probing day itself (every rule and XD alike). The other 4 are B's own switches,
  where the new tree's H was lower by 0.215, 0.268, 0.884 and 3.357 (M2p_1 s83, a false 19-meter line).
- The user adopted VAL0 after that report. The paper reports the criterion as failed.

*Implementation and verification (code branch exp/xd_simplify_20261214).*
- f3c58cf: the arm VAL0 (`Settings.prev_margin`, read only after the search; tests: VAL0 = VAL less the margin; the
  margin decides keep or switch). 452c6be: the standalone synced to VAL0 and `PROPOSED_METHOD.md` brought to the
  fourth freeze.
- Full suite on this PC: 498 passed.
- Standalone, quick checks 5 of 5. Full check: checks 1-6 ok. Check 7 differed only in the recorded code version
  (the commit was made while it ran: f3c58cf dirty against 452c6be clean). Rerun on the clean commit 452c6be: 7 of 7
  passed (Algorithm 2 as tested: the same day with and without the load).
- The seed-81 smoke replay of VAL0's day from VA's starts on this PC:
  - A1_0 s81 matches: the same hours and new tree as VAS's day, margin 0 logged, a tie (equal H) keeps the leader, and
    the final tree is rule B's.
  - M2s_0 s81, where B switches, is still running.
- The random day's smoke (A1_1 s81, repetition 1, branch 8859faa) ran as designed: 88.5 CNY committed against the
  plan's 88.9, no hour over its plan and no order outside it, at most 7 homes an hour, the same leader as VAS's day,
  margin 0 at the end.
- The server preflight runs the full suite and the full standalone check again at the commit to be tagged.

*The freeze.* The tag `freeze-20261216` goes on 452c6be after the server preflight passes. The 93-94 amendment
(`phaseQ/amendment_draft.md`; its mark "Registration amendment for test seeds 93-94, fourth freeze (recorded") is
recorded here after the tag and before any 93-94 row. XD stays as the third freeze, run beside VAL0 and never used to
choose.

*The runs (`phaseQ/phaseQ.sh`, one server run, strict priority, the confirmation first).*
- The confirmation, from `~/Topo_Q` at the tag: as the amendment.
- The random baseline, from `~/Topo_QR`, branch exp/val0_random_20261216 at 8859faa: the tag's commit plus
  `probe_cert.RANDOM`, off by default, `day_replay --random` and 6 tests. With RANDOM off, the standalone's quick check
  on that branch finds the frozen code statement for statement.

*The random probing baseline.*
- **Earlier work.** The only earlier random arm is N4's `random3` (`ptid/runs/node_probe.py`; README section N4, TABLES.md):
  - one node question on a tree known around the junction, on simulated feeders;
  - old caps (20 CNY an hour, 100 a day) and greedy eq. 15 against random offers in the greedy arm's hours;
  - it found greedy3 better than random3 (verdict 9 to 0, p = 0.004).
  - It does not test the frozen day: not the 5 + 1 rung, the EDP cases, the HG-W questions, the participants'
    world or Algorithm 1 at the day's end. So a new baseline is added.
- **The random day (`RANDOM`).** Everything is the proposed day's except the orders:
  - the same start tree (VA's 5 + 0 starts from 120 passive hours; VAS's own at 84-86, the same end steps);
  - the same exogenous data: loads, source voltage and meter noise are fixed per case and hour, whatever the orders;
  - the same participants and menus, delivered on the actual load;
  - the same hourly questions, leader, feedback, end climb and VAL0's day end.
- **The random orders.**
  - Random orders are placed only in the proposed day's order hours. Each hour's spend is capped at the CNY that hour's
    proposed order committed (VAS's day on the same start: VAL0's day, since the day before its end does not depend on
    the day-end rule), and at the hour's and day's caps.
  - Candidate offers: those the proposed order may choose from (`probe_order_exact.menu`: within the budget, the
    transformer and every tree's voltage band, for the leader and the open questions).
  - Participants come in a random order. Each takes one random offer that keeps the order within the CNY, the 25%
    power cap, 12 homes and every tree's voltage band.
  - 5 repetitions per case, each with its own stream per hour. 96 cases (seeds 81-86, 16 per seed), 480 days.
- **The comparison** (a report script written before the rows are read; table generators stay off the repo), case by case:
  - the random day (each repetition, and the mean of the 5) against the proposed 5 + 1 (rule B of
    `phaseP/DAY_END_RULES_s8186.md`, VAL0's day end on the same day data) and against 6 + 0 (VA's rows at 81-83,
    VAS's at 84-86: VAL0's own 6 + 0).
  - Measures, in order: MAST accuracy (meters kept; right paths, behind cabinets); cabinet lines found and certified;
    wrong certificates (the rows', then `wrong_cert_check.py` on every false cabinet line); false lines; exact
    trees; the actual cost (CNY committed and settled as delivered, kWh, homes, order hours); the leader changes.
  - Tests: paired one-sided sign tests over the 96 cases, proposed against the random mean, and the random mean against
    6 + 0, each repetition apart as a check; the share of (case, repetition) pairs where the random day beats the
    proposed one.
- **Expected (recorded before any row; not a confirmation criterion).** The proposed day keeps more meters and finds
  more cabinet lines than the random day at the same CNY. The random day is not worse than 6 + 0 on average: its orders
  still excite the network.
- **Not used to choose or tune anything.** The freeze stands whatever the random rows show; they go into the paper as
  the probing baseline.

*Phase Q held (2026-12-16 ~03:55 UTC, before any tag or 93-94 row).* The user asked for three more development
experiments (phase R) and "Keep confirmation seeds 93-94 untouched". Asked whether phase Q's confirmation of VAL0 on
seeds 93-94 still runs now, the user answered "Hold 93-94". So there is no tag `freeze-20261216`, no amendment and no
93-94 row yet. Seeds 93-94 later confirm whichever method is final. `phaseQ/phaseQ.sh` waits unused. The random
baseline runs unchanged (the same commit 8859faa, commands and reading) inside phase R's script.

### Phase R: three development experiments on VAL0, each apart (seeds 81-86; VAL0 unchanged)

*Recorded 2026-12-16, before any phase R row.* The user: "Please run the following three experiments independently,
with VAL0 as the unchanged reference.
1. Priority: move Polish into Algorithm 1's main loop. Execute it after line swaps and before the convergence check.
   Remove the final out-of-loop Polish. Keep all other settings unchanged, including the removal of Prune. Start with
   seed 81, then extend to seeds 81-86. Record whether Polish enables further profitable additions or swaps,
   alongside accuracy, convergence and runtime.
2. Unify the day-end Polish thresholds. Use the existing 96 development day-end datasets. Apply the same 10^-3 Polish
   tolerance to both the previous leader and the newly identified tree. Keep the daytime Climb threshold at m=4.6
   and the final comparison margin at zero.
3. Reconsider and calibrate m. Examine its theoretical justification and run a sensitivity analysis using evidence
   ratios of 10, 30, 100, 300 and 1,000 (m=ln K). Distinguish its roles in leader switching, question closure and
   certification. Assess accuracy, probing expenditure, certificate coverage and wrong certificates.
Pre-register the evaluation criteria before running. Test each change separately before considering combinations.
Keep confirmation seeds 93-94 untouched."

**Code.**
- Branch exp/val0_variants_20261216 at dd6d736, off 8859faa (the random switch) off 452c6be (VAL0). Every new
  setting is off by default, so VAL0 and every older arm are unchanged:
  - `Settings.loop_polish` and `Settings.end_polish`, with arm **VLP** = VAL0 + loop_polish − end_polish;
  - `probe_cert.SWITCH_MARGIN`, separating the switching role from probe_cert's `M` (the closure role);
  - `leader_fixed.py`'s T_L3 and rule B3; `diagnostics/cert_margin.py`;
  - `day_replay` records its overrides in the split; `phaseR/M_THEORY.md`.
- Tests: `test_phase_r.py` (6), plus the arm tests updated.
- No seed-93/94 case is built or run. The standalone stays the frozen method's (452c6be).

**R1, Polish in Algorithm 1's loop (arm VLP).**
- *The arm.* Each pass is: line generation and selection, the swaps, the one-meter polish (moves above 10⁻³), then
  the stability check. There is no polish after the loop. No prune and no root swap, as VAL0. The day's end is
  VAL0's: its new tree is VLP's Algorithm 1; the leader's polish stays at m with margin 0.
- *Runs.*
  - Seed 81 first: 8 + 0, 6 + 0, the 5 + 0 starts from 120 passive hours, and the probing day from each start (5 + 1).
  - Then seeds 82-86, after seed 81's groups end. 96 cases at each point.
- *Reference, VAL0.*
  - At 8 + 0, 6 + 0 and 5 + 0, VAL0 = VA's rows (phase O, 81-83) and VAS's rows (phase P, 84-86): the same search
    and end steps.
  - At 5 + 1, R3's arm K100 is VAL0's own day from those starts.
- *Measures,* at each point, case by case:
  - MAST accuracy first, then right paths, behind cabinets, exact trees, cabinet lines exact, false lines, certified
    cabinet lines, and wrong certificates (rows; full check);
  - convergence: passes; stop reason (stable or the pass limit); the share of stable stops;
  - runtime: Algorithm 1's seconds, median and total;
  - the solver check (search-stopped trees).
- *Whether the loop polish helps.* In VLP's passes, count each pass after one whose polish moved a meter in which line
  generation added a line or a swap was made. Report each such pass's H fall and how often it changed the final tree.
- *Criteria* (recorded now; the comparability criteria of phases O and P):
  - Comparable at a point when all of these hold:
    - MAST: net ≥ −0.5% of meters, and worse cases ≤ better cases + 2;
    - right paths and behind cabinets: each ≥ −1 pt;
    - exact trees ≥ −2; false lines ≤ +3; cabinet lines exact ≥ −1; certified ≥ −1;
    - wrong certificates (full check) ≤ VAL0's; search-stopped trees ≤ VAL0's + 2; all cases complete.
  - Better at a point: comparable, a net MAST gain, and more better cases than worse.
  - Recommended only when comparable at all four points, better at one or more, and with total 8 + 0 search time at
    most 1.5 × VAL0's. Otherwise VAL0 stays.

**R2, one Polish tolerance at the day's end (rule B3).**
- *Data:* the 96 fixed day ends of the day-end rule study: VAS's days at 81-86, rebuilt from their logged orders
  (`leader_fixed.py`, as phase P).
- *The candidates:* T_L3 = the previous leader polished at 10⁻³ (VAL0: at m), and T_N, Algorithm 1's new tree,
  already polished at 10⁻³.
- *Rule B3:* the lower H of {T_L3, T_N}, with a tie keeping T_L3. The daytime climb keeps m; the final margin stays 0.
- *Reference:* rule B (= VAL0's day end) on the same data, with the certificates of every candidate where the rules
  differ.
- *Measures:* as R1's, plus:
  - the cases where T_L3 ≠ T_L, with the meters moved and the gains;
  - the switches (B3 picks T_N where B picked T_L, and the reverse).
- *Criteria:* R1's comparability and "better" criteria, B3 against B, on the 96 day ends. Recommended only when better.

**R3, the margin m (`phaseR/M_THEORY.md`).**
- *Theory.* The gap H(R) − H(T) is Schwarz's log Bayes factor, so m = ln K with K the evidence ratio; m = 4.6 is
  K ≈ 100. The note sets out the bound on misleading evidence and its limits (fitted parameters, many comparisons,
  model error), and the three roles in code.
- *Grid:* K = 10, 30, 100, 300, 1000: m = 2.303, 3.401, 4.605, 5.704, 6.908. K = 100 is VAL0's 4.6.
- *Leader switching* (arms S10, S30, S300, S1000): `LEAD_MARGIN` and `SWITCH_MARGIN` = ln K: the hourly and the
  day's leader, climb's step and the questions' rebuild.
- *Question closure* (arms C10, C30, C300, C1000): probe_cert's `M` = ln K (the rivals' window, the targets, the
  stakes) and `PLACE_MARGIN` = ln K + ln 50.
- *The days:* every arm is VAL0's day (`day_replay --arm VAL0`), from VAL0's 5 + 0 starts (VA's at 81-83, VAS's at
  84-86: the random baseline's starts), with one role changed. **K100** = VAL0's day unchanged, the reference, run
  beside them. Seed 81 first, then 82-86. 9 arms x 96 days.
- *Certification* (offline, `cert_margin.py`):
  - one certify per line gives its node gap and meter gap; a line is certified at ln K iff both are ≥ ln K;
  - the trees: every true cabinet line found and every false cabinet line, in VAL0's trees at 8 + 0, 6 + 0, 5 + 0
    (rule B's start) and 5 + 1 (rule B's day tree, from R2's rule rows);
  - the rows' own `certified` at m checks the reading at K = 100.
- *Measures.*
  - Days: MAST accuracy first, then R1's accuracy measures; the probing spend (CNY committed and settled, kWh,
    homes, order hours); leader changes, rebuilds and questions asked; questions answered at their target;
    certified cabinet lines and wrong certificates (rows; full check).
  - Certification at each K: coverage (certified true cabinet lines / true cabinet lines) and wrong certificates
    (certified false cabinet lines), each point apart and pooled. Also the observed wrong rate against the bound
    (false lines tested / K).
- *Criteria* (recorded now). The role's K stays 100 unless another K is better by these rules:
  - Leader switching and closure, an arm against K100 on the 96 days: "better" when comparable by R1's criteria
    and either a net MAST gain with more better cases than worse, or at least 10% less CNY committed with no net
    MAST loss. Several better arms: the one with the larger net MAST, then the cheaper.
  - Certification: the smallest K whose wrong certificates (full check, all four points pooled) are no more than
    K = 100's and whose coverage is higher. With 0 wrong at K = 100, a smaller K qualifies only with 0 wrong too.
  - Each role is reported apart. Nothing is adopted without the user's word. A changed role would be a new version,
    combined with another change only after the user has seen each alone.

**The random baseline in this run.** Phase Q's design, commit, commands and reading, unchanged. Its proposed side is
rule B on VAS's days, as registered. R3's K100 days (VAL0's real days from the same starts) are reported beside it
as a check.

**Runs (`phaseR/phaseR.sh`, one server run, strict priority; nothing waits for a tag).** In order:
1. R1 seed 81; R2; R3 certification.
2. R3 days, seed 81.
3. R1 seeds 82-86.
4. The random baseline's 5 repetitions.
5. R3 days, seeds 82-86.
6. The wrong-cert checks.

Expected: about 1,450 job-hours, about 24 h on the server (~$80): R1 ~240, R3 days ~720 (864 days), random ~400,
R2, R3 certification and the checks ~90.

*PC checks before the launch (2026-12-16 04:30 UTC; tests of the code path only, not rows).* All on seed 81:
- the suite at dd6d736: 510 passed;
- VLP at 8 + 0 on A1_0: the same tree as VA's row; 2 passes, stable stop; the passes log the polish (0 moves here);
  8 min;
- the K = 10 closure day on A1_0, from VA's start: the overrides are recorded in the split. It asked 1 question
  against VAL0's 6, ordered in 1 hour against 17, and spent 7 CNY against 137, with the same final tree;
- R2's rule study on A1_0 and M2s_0. On M2s_0 the leader's 10⁻³ polish moved one meter (gain 3.32, below m) and
  reached T_N itself, so B3 and B keep the same tree there. The rule rows were written;
- cert_margin.py on 3 trees: the gaps agree with the rows' certificates at m.
VAL0's own smoke day on M2s_0 s81 picked rule B's tree. Its leader and questions matched VAS's row every hour; three
hours' orders differed after time-limited solves.

**Results so far (2026-12-16 06:35 UTC; the run's first finished groups, copied from `~/runs/R`; report
`phaseR/REPORT_R2_R3CERT.md`).** R2 and R3's certification are complete. R1 and R3's days are still running. Each
verdict follows the recorded rule and is a recommendation only. Nothing is adopted.

*R2, rule B3 against rule B (96 fixed day ends, seeds 81-86).*
- The rebuilt data match the logs in 96 of 96 day ends.
- The 10⁻³ polish moved the leader in 17 of 96 cases (gains 0.09 to 7.21). VAL0's polish at m moved none.
- The rules name different trees in 11 cases (B picks T_N, B3 picks T_L3). In 10 of them T_L3 is T_N itself (the
  same tree and H), so the tree is the same. The trees differ in 1 case, M2p_1 s84: B keeps T_L (H 5317.803; T_N
  5329.605), B3 keeps T_L3 (5316.658), whose polish moved meter 28 onto its true line (gain 1.15): 69 of 74 meters
  kept against 68.
- MAST 98.6% for both: B3 +1 meter of 5,976, better 1, worse 0, equal 95. Every other measure is equal: exact trees
  74, right paths 92.8%, behind cabinets 87.4%, cabinet lines 107 of 120, false lines 14, certified 53, wrong
  certificates 0 (rows). Full check: `phaseR.sh` left it out for R2, so it was run on the PC on the one case whose
  trees differ (`phaseR/wrong_r2_M2p_1_s84.log`). Each tree has 2 false cabinet lines and 0 wrong certificates. The
  other 95 trees are the same under both rules, so the wrong certificates (full) are equal.
- Solver check: the rules add no MIQP (the polish is a local move). M2p_1 s84's day search stopped node MIQPs (gaps
  38-42 in H), all on T_N's side, which neither rule keeps.
- Verdict (recorded rule): B3 is **better** (comparable, net +1, 1 better, 0 worse): recommended. The evidence is
  one meter in one case; otherwise B3 keeps B's trees and uses one polish tolerance instead of two.

*R3, certification at each K (offline gaps; 96 trees at each of 8 + 0, 6 + 0, 5 + 0 and 5 + 1; 480 true cabinet
lines, 104 false).*
- Pooled coverage / wrong certificates: K = 10: 294 (61.2%) / 16; K = 30: 242 (50.4%) / 9; K = 100: 169 (35.2%) / 1;
  K = 300: 129 (26.9%) / 0; K = 1000: 92 (19.2%) / 0.
- K = 100's one wrong certificate is the known one: M2p_1 s86 at 8 + 0, meter 28 (meter gap 4.88).
- The offline gaps reproduce the rows' certificates at 4.6 in 286 of 286 lines.
- Against the bound (false lines tested / K = 10.4, 3.47, 1.04, 0.35, 0.10), the observed wrong count is 16, 9, 1, 0,
  0. The bound fails at K = 10 and 30. The gaps are penalised gaps after a search, not likelihood ratios of fixed
  hypotheses (`M_THEORY.md`'s limits). At K ≥ 100 the observed count is within it.
- Verdict (recorded rule): no smaller K qualifies (9 and 16 wrong against 1), so **K = 100 stays** for certification.
  The rule does not consider a larger K. As a fact only: K = 300 would remove the one wrong certificate and lose 40
  true ones (35.2% → 26.9%).

*R1 seed 81, VLP against VAL0 (16 cases at each of 8 + 0, 6 + 0, 5 + 0, 5 + 1; rows copied 2026-12-16 10:25 UTC,
md5 equal; report `phaseR/REPORT_R1_s81.md`). Seeds 82-86 still run; the full wrong-cert check runs at the end of
phase R.*
- MAST: VAL0 and VLP identical at every point: 96.9% (8 + 0), 98.4% (6 + 0), 94.7% (5 + 0), 99.6% (5 + 1). Net 0,
  better 0, worse 0, equal 16 at each point. The trees themselves are identical in all 64 cases.
- Every other measure is equal too (exact trees 11 / 10 / 6 / 14, right paths, behind cabinets, cabinet lines,
  false lines, certified, wrong certificates in the rows 0).
- The loop polish moved meters (1 / 7 / 17 / 3 moves, H gains 6.5 / 88.3 / 158.7 / 19.5) and enabled a later line
  or swap in 6 cases (A2p_1; A1_0; A1_1, M2s_0, M2p_1; A1_0). Each ended with VAL0's tree.
- Time: 8 + 0 search 248 min against 226 (1.10 x, limit 1.5 x); 5 + 0 661 against 530 min (VAL0's from phase O's
  run), 5 + 1 976 against 755 (both this run).
- Solver: search-stopped trees 2/2, 4/6, 8/8, 4/3 (VLP/VAL0). At 5 + 0 VLP's swap step stopped 40 node MIQPs
  against VAL0's 12 (gaps up to 569 in H), with the same trees. No MAST difference rests on an unproved solve,
  since there is none.
- Verdict (recorded rule, seed 81 only): comparable at all four points, better at none, time within the limit:
  **not recommended; VAL0 stays** (a recommendation; seeds 82-86 complete the reading).

*Every m in VAL0 (2026-12-16, the user: "there are several different 'm's in the alg 1&2 now, identify and think
about if it is reasonable"; "what I am more concerning is the accuracy of output topo rather than certification").*
`phaseR/M_THEORY.md` section 5 lists 16 uses.
- m never touches Algorithm 1's passive trees.
- A probing day's output passes three m steps on the leader's side before the margin-0 choice: the hours' last
  leader check, the end climb, and the leader's polish (B3 fixes the polish).
- The day's controls (switching, closure) are control margins, not estimates. R3's day arms measure them.
- Proposal, untested, nothing adopted: the day's end at margin 0 throughout, testable offline on the 96 fixed day
  ends.

#### Phase R, second part: R4, R5, R6 (pre-registered 2026-12-16 08:10 UTC in notes 30323f5, before any of their rows; the time first written here, ~08:40, was wrong)

**The request.** The user's recommendations of 2026-12-16 (pasted): "We should establish a consistent principle for
when to use m = ln 100 and when to use a threshold close to zero ... Please pre-register the following experiments
separately, keeping VAL0 unchanged as the reference ... Continue R1 independently. Keep confirmation seeds untouched
during these development experiments. No method change should be adopted before reviewing the results." After my
review, the user: "Yes, pre-register all". The principle under test is in `phaseR/M_THEORY.md` section 6: zero
margin (tolerance 10⁻³) for estimating the tree; m = ln 100 for evidence decisions (closure, certification); m for
hourly switching, provisionally; the load's ln 50 reconsidered. Every experiment is on dev seeds 81-86 (R6: E5's
twins on 81-82). VAL0 is the unchanged reference. Each change is tested alone. Nothing is adopted without the user's
word. Seeds 93-94 stay held.

**Evaluation, for all three.**
- Final MAST accuracy first.
- Then exact trees, right paths, behind cabinets, cabinet lines found, false lines, runtime and probing spend.
- Certification is reported apart, as a reliability measure, and never decides a recommendation alone.
- When results are comparable, the simpler and more interpretable rule is preferred.
- No new tuned threshold is introduced without a measured benefit.

**R4: zero-margin estimation at the day's end (highest priority; offline).**
- *Data.* The 96 fixed day ends of R2: VAL0's days (VAS's rows; VA's starts at 81-83, VAS's at 84-86), rebuilt
  from their logged orders (`leader_fixed.py`). Every arm uses identical data and orders; no daytime decision
  changes.
- *VAL0's day end, step by step* (code at dd6d736):
  - ① the final leader check after hour 24 (`probe_cert`: the best tree among the day's trees replaces the leader
    only when better by `LEAD_MARGIN` = m);
  - ② the end climb on all data (`probe_cert.day_end`, `climb` with step `SWITCH_MARGIN` = m: polish moves and a
    move to a better one-edit rival only by m);
  - ③ the polish of the previous leader (`PREV_POLISH` = m) and of the new tree T_N (10⁻³);
  - ④ the final choice, the lower H of T_L and T_N (margin 0, a tie keeps T_L).

| arm | ① final leader check | ② end climb | ③ both trees' polish | ④ final choice |
| --- | ---: | ---: | --- | ---: |
| B (VAL0, the reference) | 4.6 | 4.6 | leader 4.6, new 10⁻³ | 0 |
| B3 (R2) | 4.6 | 4.6 | 10⁻³ | 0 |
| R4-A | 0 | 4.6 | 10⁻³ | 0 |
| R4-B | 4.6 | 10⁻³ | 10⁻³ | 0 |
| R4-C | 0 | 10⁻³ | 10⁻³ | 0 |

  "0" in ① means the lowest H among the day's end candidates, a tie keeping the leader. The climb's rival window
  (questions within m; the load's places within m + ln 50) is a closure setting and stays VAL0's in every arm.
- *The end candidates, rebuilt.* The rows log the day's leader before the end climb (`targets.lead_tree`), after it
  (`targets.climbed`), and every rival within 2m of the leader on all data, by name and gap (`targets.end`), but not
  the rivals' trees. Of the 96 day ends, 28 have a rival below the leader (14 meter moves, 14 new or added lines,
  flips, removals), and the end climb changed the leader in 6 (counted from the logs before this entry). The
  leader's one-edit rivals are regenerated on the day's data (`probe_cert.questions` from the leader). A logged
  rival counts as rebuilt when one regenerated tree has its name and its gap to within 0.01. ① then takes the
  lowest H among the leader and the logged rivals that beat it.
- *Reproduction, checked before any arm is compared:*
  - (a) R2's check: the rebuilt H of T_N and of the leader match the logs to 0.01, and the rows' own day end (VAS's,
    whose daytime and steps ① ② are VAL0's) gives the logged final. B is then VAL0's day end on the rebuilt data, as
    in R2;
  - (b) every logged rival with a gap below 0 is rebuilt;
  - (c) the end climb at m from `lead_tree` gives `targets.climbed`.
  A case that fails (a), (b) or (c) is reported and left out of every arm's comparison, so all arms are compared
  on the same cases. If more than 10 of the 96 fail, R4 stops there and is reported as not reproducible.
- *Measures.*
  - R2's measures for each arm, MAST first.
  - For each case: the step that changed the tree (① and the rival's kind; ② and its moves) and the switches
    between arms.
  - The false lines that ① or ② added, and whether each is at a node wider than K: the climb's new-line rivals do
    not pay Algorithm 1's wide-node price (M_THEORY.md 5.2 d).
  - The day end's seconds.
  - The full wrong-certificate check on every tree that differs from B's.
  - The solver check of the rebuilt questions' MIQPs.
- *Criteria.* R1's comparability and "better" criteria, each arm against B on the rebuilt cases.
  - **R4-C is recommended** when it is better than B and comparable to each of B3, R4-A and R4-B (R1's criteria,
    R4-C against each): one rule, with no exception at the day's end.
  - Otherwise, the arm better than B with the largest net MAST is recommended (then the fewer false lines).
  - If no arm is better than B, B stays, and R2's reading of B3 is reported beside it.

**R5: the daytime margins under one day end.**
- *Why.* In the code, R3's day arms also change the day's end. The S arms' `LEAD_MARGIN` and `SWITCH_MARGIN` set
  steps ① and ②. The C arms' M sets the end climb's rival window. So R3's day readings, as registered, mix daytime
  and day-end effects.
- *R5a, offline.* Every R3 day arm's 96 days (K100, S10, S30, S300, S1000, C10, C30, C300, C1000; and S0, below) are
  re-ended with R4-C's day end, with the end climb's window and the load's margin at VAL0's values (m, m + ln 50)
  in every arm. Only the daytime decisions then differ. This uses R4's tool and R4's reproduction checks (a)-(c)
  on each arm's rows, with the arm's own settings in (a) and (c). It runs whatever R4 recommends, so that the
  attribution is fixed in advance.
- *R5b, new days.* **S0**, the zero-switching control: `LEAD_MARGIN` = `SWITCH_MARGIN` = 10⁻³ (the numerical
  tolerance), everything else VAL0's day (closure at m). It runs on the same 5 + 0 starts (`day_replay --arm VAL0`,
  overrides `LEAD_MARGIN=0.001,SWITCH_MARGIN=0.001`), 96 days.
- *Factors.* Switching (S0, S10, S30, K100, S300, S1000) and closure (C10, C30, K100, C300, C1000) are read apart,
  each against K100.
- *Measures.*
  - MAST first and R1's accuracy measures, under R4-C's ending (the primary reading) and under the arm's own ending
    (R3's reading, beside it).
  - Leader changes, counted by asked hours, and rebuilds (asks).
  - Questions, and questions answered at their target.
  - Order expenditure: CNY committed and settled, kWh, homes, order hours.
  - Certificates apart.
- *Criteria.* R3's rule, under R4-C's ending: "better" means comparable by R1's criteria and either a net MAST gain
  with more better cases than worse, or at least 10% less CNY committed with no net MAST loss; among several better
  arms, the larger net MAST, then the cheaper. If no switching arm is better than K100, switching keeps m. Closure
  is read the same way, apart.

**R6: the unmetered load's place criterion (offline first).**
- *Cases.* E5's development twins: the 72 E8 twins of seeds 81-82 (A1 and M1 at 52 meters, A2p at 74; the load at
  the cabinet's bus, a lateral's end or the board; 5% and 10%).
  - *Part 1, the criterion alone:* on the TRUE tree with the load, the meters' noise drawn 4 times (draw 0 as
    simulated; `load_copy_calibration.py`'s draws), 288 evaluations.
  - *Part 2, the method's trees:* on VAL0's 8 + 0 trees of the same 72 twins (a server group: `main_cases run
    --hidden` with VAL0, about 18 job-hours).
- *Candidate sets, each read apart:*
  - (S1) Algorithm 1's single-leaf relocations: the load moved to the root or under any line (`node_probe2.load_place`);
  - (S2) the expanded set with the copy structures: the plain places and the copies of every line, the load between
    M + s and M (`probe_cert.load_places`, `load_copy_calibration.py`).
- *Equivalence.* Places with the same path (the same lines carry the load) are one place: for a copy of a line, the
  line's own place; at the board, the PCC. Places whose trees are equal after canonicalisation are one place. J is
  the count of distinct places other than the chosen one, before any score filter. g_j is the H gap of place j over
  the chosen place.
- *The four criteria:*
  - (i) g_min ≥ m;
  - (ii) g_min ≥ m + ln 50 (the method now);
  - (iii) g_min ≥ m + ln J;
  - (iv) −ln Σ_j exp(−g_j) ≥ m.
- *Measures,* for each criterion and candidate set:
  - decided right (the chosen place's path is the true path, and decided);
  - decided wrong (a wrong path decided);
  - undecided;
  - each by feeder (meters, J), by the load's place and share, and by noise draw (part 1).
  Part 1 also reports the wrong-decision rate across noise draws. The output tree's place is unaffected: Algorithm
  1 places the load at the lowest H. The criterion changes only the load question's closure and spend, and the
  reported "place decided".
- *Criteria.* Read on part 1; part 2 checks that the reading holds on the method's trees.
  - The recommended criterion, for each candidate set: the most right decisions among the criteria whose wrong
    decisions are no more than (ii)'s (0 if (ii) has 0).
  - Ties go to the simpler rule, in the order (i), (iii), (iv), (ii). The fixed count 50 comes last, as the one
    feeder-specific constant.
  - If the recommended criterion differs from (ii), the load questions that would open or close differently are
    counted on E5's 12 logged probing days, from their logged load gaps. If any differ, a closed-loop run (those 12
    days under the new criterion) is proposed separately. It is not part of this entry.
- *Limits, stated in advance.* Two feeder sizes only (52 and 74 meters), so "sensitivity to feeder size" is two
  points; few load cases.

**Runs and order.** The code comes first, on the code branch (exp/val0_variants_20261216): R4/R5a's day-end tool
(a `leader_fixed.py` extension), R6's place-criterion script, and their tests. Each is committed before its rows,
and its commit is recorded here.
1. R4: a seed-81 smoke on the PC, then the 96 day ends (server or PC).
2. R5a once R3's days have ended; R5b's 96 S0 days on the server.
3. R6 part 1 on the PC; part 2's 72 VAL0 trees on the server.
Expected: about 150-250 job-hours in all, most of it R5a (864 day ends), S0 and R6's trees. On the server this is
roughly $15-25 when queued right after phase R, through the coordinator's board as usual. R1 continues
independently. Nothing here touches seeds 93-94.

*Code, committed before any row (2026-12-16 09:10 UTC):* **d8cae77** on exp/val0_variants_20261216
(`leader_fixed.py --r4`, `--arms R4C` for R5a; `place_criteria.py` for R6; 11 new tests, 521 passed on the PC).
Two implementation points the entry left open:
- The day's last question set is rebuilt from the leader on the data of the last hour that logged `asked` (the
  hour's rebuild used the data before it; hour 0 when none), with `probe_cert.ask`'s attached rivals
  ("undecided j"). The trees that led earlier in the day ("led j") are not logged, so such a rival below the
  leader fails check (b).
- Certificates: an arm's tree other than the logged one gets `node_probe2.outcome` and the full wrong-cert check;
  the logged tree keeps the row's own outcome (its full check is the rows' wrong-cert log).
PC smokes on seed 81 (not rows of the experiment; the same cases run again on the server):
- R4 on M0_1, N0_1 and M2s_0 (about 12-34 min per day end). Checks (a)-(c) pass on M0_1 and M2s_0. On N0_1 the
  logged rival "new at root" (-0.55) comes back at -0.28, since a time-limited node MIQP found another new line,
  so (b) fails there, as designed.
- R6 part 1 on 2 twins x 2 draws.
Revised estimate from the smokes: R4 about 40 job-hours, R5a about 190 (each re-end redoes the logged end climb
for check (c) and R4-C's own climb), S0's days about 70, R6's trees about 18: about 320 job-hours in all, about
$19 of box time if the box ran them alone. Server script `phaseR/phaseR2.sh` (36 groups, first written here as 35, a miscount; R5a's groups wait for
phase R's own R3 groups).

*Launched* 2026-12-16 09:24:39 UTC by the coordinator (the user: "Yes, launch it", asked "Launch R4, R5 and R6 on the
server alongside phase R?"): `~/Topo_R2` at d8cae77, `~/runs/R2/phaseR2.sh` from 550e068 (md5 9e1afa3e), 36 groups.
PREFLIGHT PASSED 09:28:39 UTC (pytest 521 passed). Rows go to `~/runs/R2`; phase R runs on beside it, unchanged.
*Scheduling (2026-12-16 11:27 UTC; no change to any method or row):* the two schedulers raced for freed slots, so R2's four groups held phase R back from 09:44 (R1 seeds 82-86, 24 workers, ready since 10:25). phaseR2's scheduler was paused (`kill -STOP`; its running R4 and S0-day groups go on) and resumes by a watcher once phase R starts its last day group (`r3_C1000_s8486`) or ends, so phase R goes first as approved and R2's remaining groups (R6 part 2, R5a) fill phase R's tail.

**R6 part 1 result (2026-12-16, PC, 09:08-11:15 UTC; rows `phaseR/r6_part1.jsonl`, report `phaseR/REPORT_R6_part1.md`).**
288 evaluations (72 twins x 4 noise draws, true trees), 0 failed.
- Right / wrong / undecided:

| criterion | S1 (relocations) | S2 (plain places and copies) |
| --- | --- | --- |
| (i) g_min ≥ m | 181 / 0 / 107 | 175 / 0 / 113 |
| (ii) g_min ≥ m + ln 50 (now) | 153 / 0 / 135 | 96 / 0 / 192 |
| (iii) g_min ≥ m + ln J | 158 / 0 / 130 | 96 / 0 / 192 |
| (iv) −ln Σ exp(−g_j) ≥ m | 181 / 0 / 107 | 161 / 0 / 127 |

- No criterion decides a wrong place in either set, in any draw. The chosen place is wrong in 18 (S1) and 19 (S2)
  evaluations, each with the true place behind by at most 1.83, so undecided under every criterion.
- Where they differ: a load at a lateral's end is decided right by every criterion (96 of 96). At the cabinet's
  bus and the board, (i) decides 85 (S1) and 79 (S2) of 192, and (ii) 57 and 0. In S2 the copies of the true
  place's child lines sit close to the truth in H.
- The recorded rule (most right among criteria with wrong ≤ (ii)'s, which is 0; ties (i), (iii), (iv), (ii)):
  **(i) in both sets** (S1 ties (i) with (iv) at 181). A recommendation only; part 2 (VAL0's trees, server) checks it.
- E5 cross-check: E5's one wrong place by m (A2p_1, 10% at the cabinet's bus, draw 0, a copy ahead by 7.1) is ahead
  by 1.57 on today's code (E5's rows of 2026-12-02 predate the r, x fix and the second freeze's world).
- The recorded follow-up (the reading differs from (ii)): on E5's 12 logged probing days, 4 of 36 logged place gaps
  lie in [m, m + ln 50): 1 right (A2p_1 board, 5.07) and 3 wrong (A2p_1 cabinet, 4.85-7.11: E8's known wrong copy,
  the case that set m + ln 50). Those days predate the second freeze's world. As recorded, a closed-loop run of the
  12 days under (i) and (ii) on today's code is proposed separately, not part of this entry.

**R4 result (server 2026-12-16 09:30-12:02 UTC, code d8cae77; copied 12:52 UTC, md5 equal; `phaseR/R4/`: the
records `r4_s8186.json` with every arm's trees and measures, the log, R4-C's rows, `REPORT_R4.md`).**
- Reproduction: 96 of 96 pass (a)-(c); all 28 logged rivals below the leader rebuilt; none excluded.
- MAST, against B (VAL0) at 98.6% (5894/5976):

| arm | MAST net vs B | better / worse | exact | false lines | R1's rule |
| --- | ---: | --- | ---: | ---: | --- |
| B3 | +1 | 1 / 0 | 74 (=) | 14 (=) | comparable, better |
| R4-A | -4 | 4 / 3 | 73 | 16 | comparable, not better |
| R4-B | -25 | 5 / 6 | 70 | 19 | not comparable |
| R4-C | -25 | 5 / 6 | 70 | 19 | not comparable |

- The recorded rule: R4-C is not better than B, so **B3** (the arm better than B with the largest net MAST) is
  recommended, as in R2 (the same case, M2p_1 s84, +1 meter). A recommendation only.
- Reading: zero margin is fine for the polish (③). At ① alone it is neutral. At the end climb (②) it adds false
  lines at wide nodes (9-13 children) for H gains of 0.16-3.47 < m, because the climb's new-line rivals do not pay
  the wide-node price (M_THEORY.md 5.2 d). R4-B's trees equal R4-C's in all 96 cases.
- Post hoc, not pre-registered: R4-C's 2 trees that beat B's by m or more both gained (+26); its 9 below m lost 51
  net. "Climb at 10^-3, accept only by m" would need its own test on other day ends.
- Certificates 53 in every arm, 0 wrong (full check of every changed tree). Solver: R4-C 394 node MIQPs proved,
  30 stopped; 6 of its 11 changed trees have a stopped climb solve (MIP gaps 0.09-1.6%).
- R5a, as registered, re-ends R3's days with R4-C's ending, whatever R4 recommends. Changing it is the user's call.

#### Phase R, second part, amended: R4-W, and R5a's common endings (pre-registered 2026-12-16 13:28 UTC in notes 04af4c6, before any of their rows; first written here as 13:30)

**The request.** The user, 2026-12-16 after R4's report (pasted): "1. R5a: Retain the preregistered R4-C ending and
add B and B3 as common day-end controls across all R3 arms. 2. Additional experiment: Test a near-zero day-end Climb
threshold (ε=10^-3) with the same wide-node penalty as Algorithm 1. Use the existing 96 fixed day ends, keeping all
other settings unchanged. Compare against B, B3 and R4-C, with MAST accuracy as the primary metric. 3. Defer the
post-hoc +26 strategy. Do not implement or test it for now. Record the additional experiments before running them.
The objective is to establish a consistent, theoretically interpretable treatment of structural complexity and
evidence thresholds. Keep the frozen method unchanged pending review."

**R4-W: the end climb at ε with Algorithm 1's wide-node price.**
- *The arm.* R4-C with one change: in the end climb (②) every one-edit rival is compared at its H plus its
  structural price. "All other settings unchanged" is read as R4-C's, so that R4-W against R4-C is the price alone.

| arm | ① final leader check | ② end climb | ③ both trees' polish | ④ final choice |
| --- | ---: | --- | ---: | ---: |
| R4-W | 0 | 10⁻³, rivals priced | 10⁻³ | 0 |

- *The price, Algorithm 1's* (VAL0: γ = 0.5, K = 9). A line whose node has c > K children (c counted without the
  line, as prune counts it) costs γ ln(2^c − c − 2) in H.
  - A rival that adds a line pays its price, as in line generation and the pair swap.
  - A rival that removes a line is credited its price, as in prune.
  - A rival that only changes lines (a meter moved, a line one child bigger or smaller, a cabinet's other union, the
    load moved: as many lines after as before) is unpriced, as the polish and the node swap are in Algorithm 1.
  - The climb moves to the rival with the lowest priced H when it beats the working tree by ε. The climb's own polish
    (unpriced), its rival window (m; the load's places m + ln 50), ①, ③ and ④ stay R4-C's.
- *Why.* R4: ② at 10⁻³ added false lines at wide nodes for H gains below m, because the climb's rivals pay no price.
  R4-W tests one treatment: zero margin for estimation, Algorithm 1's price for structure, and m kept for evidence
  decisions (closure, certification). ① at 0 stays unpriced (R4-C's); a false line it adds can be removed by the
  priced climb, whose removal rival is credited the price. The post-hoc rule (accept by m) is not implemented or
  tested (deferred by the user).
- *Data.* The same 96 fixed day ends, rebuilt as in R4, with checks (a)-(c). One server run of B, B3, R4-C and
  R4-W together, so that all four share the same rebuilt rivals and solver run. R4-C's trees in this run against
  R4's records measure solver noise; differing cases are reported.
- *Measures.* R4's, MAST first. Also, for R4-W: the rivals the price kept out (better by ε in plain H, not after the
  price), the removals it made, and the false lines at wide nodes.
- *Criteria.* R1's comparability and "better" criteria, R4-W against B, B3 and R4-C each.
  - **R4-W is recommended in place of B3** (R4's recommendation) when it is comparable to B3 (R4-W against B3) with a
    net MAST against B3 of at least 0. It then reaches B3's accuracy with one principle in place of m at ① and ②.
  - Otherwise B3 stands, with R4-W's reading reported beside it.
- *Cost.* About 40 job-hours (R4's records: 0.35 h per day end; one more climb per case).

**R5a: R4-C's ending kept; B and B3 added as common day-end controls.**
- R5a runs `--arms B,B3,R4C` on every R3 arm's days (K100, S10, S30, S300, S1000, C10, C30, C300, C1000, and S0).
  R4-C's reading stays the primary one, as registered. B's and B3's readings are reported beside it, each a common
  ending: the same day-end steps on every arm's days, with VAL0's window (m; the load's places m + ln 50).
- ① at m on an arm whose own `LEAD_MARGIN` is not m (S0, S10, S30, S300, S1000):
  - when the arm's own final check kept the working tree, the check at m is redone from the rebuilt rivals below it,
    as ① at 0 is;
  - when it switched, the switch stands at m if its logged gap exceeds m (or is beyond the logged 2m);
  - when it switched by a gap of m or less, the working tree before the switch is not logged and the day cannot be
    re-ended at m. New check (d) fails; the day is reported and left out of that arm's comparisons under every ending,
    as (a)-(c) are. From the logs: 1 of S0's 16 days at seed 81, 2 of its 32 at 82-83, none of the S arms at 81.
- *Criteria.* R3's rule, as registered for R5a, under each common ending. The primary reading is R4-C's. Where B's or
  B3's reading differs from R4-C's, the attribution depends on the ending, and that is reported.
- *Cost.* B's and B3's climb at m is new on every arm but K100 (about 300 s per day end): R5a about 380 job-hours in
  place of about 300.

**Not changed.** VAL0 (452c6be, the frozen method) stays as it is. The code changes are on the development branch, in
the day-end tool (`leader_fixed.py`), with the earlier arms' results unchanged. Seeds 93-94 stay held. Nothing is
adopted before the user's review.

**Runs.** A seed-81 smoke on the PC first (M0_1 and N0_1, R4-C's two seed-81 losses; not rows of the experiment).
Then on the server: R4-W's run first (16 workers, as soon as slots allow), then R6 part 2 and R5a as before (after
phase R's last day group starts). The code's commit is recorded here before any row.

*Code, committed before any row (2026-12-16 13:35 UTC):* **576d7e3** on exp/val0_variants_20261216.
- `leader_fixed.py`: `--arms R4W`, with `climb_priced` (`probe_cert.climb`'s loop with the rivals priced) and
  `edit_price` / `line_price` (Algorithm 1's price, counted as prune counts it).
- R5a's `check_at` and check (d).
- 6 new tests; 527 passed on the PC. `probe_cert`, VAL0 and R4's arms are unchanged.

PC smoke on seed 81 (not rows of the experiment):
- M0_1 and N0_1: B, B3 and R4-C give R4's server trees exactly.
- R4-W keeps out the plain-H best rival "new at root" in both (H gain 1.96 and 1.78; its price 5.55 at a root
  of 16 children) and ends with B's tree, in one climb pass of about 2.3 min, against R4-C's 5.
- N0_1 fails check (b) on the PC, as in R4's smoke (a time-limited rebuild); on the server it passed.

The server's scheduler is `phaseR/phaseR2b.sh`. It replaces phaseR2.sh for the groups that had not started; phaseR2.sh's
paused scheduler and its resume watcher are stopped by PID first, and its running S0 groups go on. Its groups:
r4w_s8186 (B, B3, R4C, R4W on the 96 day ends; may start at once), then R6 part 2, R5a (`--arms B,B3,R4C`) and S0's
wrong-cert check, all gated on phase R starting its last day group, as before.
*Launch (coordinator, 2026-12-16):* phaseR2.sh's paused scheduler and its resume watcher stopped by PID 13:55 UTC; ~/Topo_R2b
at 576d7e3; `phaseR2b.sh` (md5 2164d577) launched 14:06:55 UTC, PREFLIGHT PASSED 14:11:24 (527 passed). S0's three
day groups ended with exit 0 (the last, seeds 84-86, at 14:06, 48 rows). The script's start check also matched the
old scheduler's forked group shell, so the launch waited for that group's end (the check was too broad; no edit).

**R4-W result (server 2026-12-16 15:08-17:37 UTC, code 576d7e3; copied 2026-12-17 02:05 UTC, md5 equal; `phaseR/R4W/`:
the records `r4w_s8186.json` with every arm's trees and measures, the log, R4-W's rows, `REPORT_R4W.md`).**
- Reproduction: 96 of 96 pass (a)-(d). R4-C's trees equal R4's records in all 96, so the solver noise between the two
  runs is zero.
- MAST, against B (VAL0) at 98.6% (5894/5976):

| arm | MAST net vs B | better / worse | exact | false lines | R1's rule |
| --- | ---: | --- | ---: | ---: | --- |
| B3 | +1 | 1 / 0 | 74 (=) | 14 (=) | comparable, better |
| R4-C | -25 | 5 / 6 | 70 | 19 | not comparable |
| **R4-W** | **+19** (98.9%, 5913/5976) | **3 / 0** | 75 | 12 | comparable, better |

- **R4-W against B3:** comparable, net +18 (3 better, 0 worse); against R4-C: net +44 (6 better, 2 worse).
- **The recorded rule:** **R4-W is recommended in place of B3.** This is a recommendation; VAL0 is unchanged.
- **Gains:** all 3 come from ① at margin 0 (M2p_1 s83 +12, M2p_1 s84 +5, A2p_1 s83 +2).
- **The price accounts for all 6 of R4-C's losses:**
  - 3 false lines at the root that R4-C's climb added. The price kept them out (plain H gains 0.16-1.96; price 5.5).
  - 3 new lines at the root that ① at 0 let in. R4-W's priced climb removed them (credit 5.5 against an H loss of
    1.8-3.5).
- **Costs:**
  - A 4th removal costs 2 meters (M2s_1 s84; the line had 0.24 of H behind it).
  - R4-W gives up R4-C's +21 on A2p_1 s84, the deferred post-hoc case.
- **Certificates and solver:** certificates 53 in every arm, 0 wrong. R4-W's climbs proved 387 node MIQPs and stopped 27.
  None of its MAST differences from B rests on a stopped solve.
- **Time:** 279 s per day end.
- **Limits:**
  - These are the day ends on which R4 found the losses that motivated R4-W, so this is not an out-of-sample test.
  - 12 of the +19 come from one case.
  - ① at 0 is still unpriced; each of the 4 wide-node lines it let in was removed by the priced climb.

#### R5a amended: R4-W added (pre-registered 2026-12-17 02:20 UTC, before any R5a row)

The user, 2026-12-17, after R4-W's result (14d5cac): "Yes, add R4-W" (asked: "Add R4-W to R5a before it starts?").

- **The change:** R5a's 30 groups (the 9 R3 arms' days and S0's, seeds 81-86) run `--arms B,B3,R4C,R4W` in place of
  `B,B3,R4C`. Nothing else changes:
  - R4-C stays R5a's primary reading, with B and B3 beside it, as registered;
  - check (d) and its exclusions are unchanged;
  - code 576d7e3 is unchanged.
- **Why:**
  - R4-W's result comes from the 96 day ends on which R4 found the losses that motivated it.
  - R5a's day ends (about 960) were not used to design R4-W. They come from the same feeders and seeds with other day
    settings, so this is a fairer test, but not an independent one. Seeds 93-94 stay held.
- **The criterion for R4-W, recorded now:**
  - On R5a's day ends pooled, R4-W against B3 by R1's criteria.
  - **R4-W's recommendation in place of B3 holds** if R4-W is comparable to B3 with net MAST of at least 0 against it.
    Otherwise B3 stands, and R4-W's recommendation is withdrawn.
- **Reported beside the criterion (not part of the rule):**
  - R4-W against B and R4-C;
  - each R3 arm and seed group apart, case by case;
  - the price log (moves kept out, removals);
  - the solver check and the certificates (apart);
  - the same comparison without the day ends whose B tree equals that case's B tree in R4-W's run (r4w_s8186), as a
    sensitivity.
- **Cost:** one more priced climb per day end (about 280 s), so about 75 job-hours more, or about 1-1.5 h more at the
  end.
- **Runs:**
  - `phaseR/phaseR2c.sh` replaces phaseR2b.sh. That scheduler waits at the gate; its only started group, r4w_s8186,
    is done.
  - It uses the same checkout (~/Topo_R2b at 576d7e3) and the same 32 later groups (r6_8d, r5a_*, r5b_wrong), with
    the same gate and dependencies.
  - phaseR2b.sh is stopped by PID first; no group of it runs.
- **Not changed:** VAL0; seeds 93-94 held; the post-hoc +26 rule deferred.

**HELD (2026-12-17 02:50 UTC): P0 review first.** The user: "Please prioritise verifying these two potential P0 issues
before proceeding with further experiments ... Please report the findings before modifying the frozen method or
launching reruns."
- phaseR2c.sh was never launched. phaseR2b.sh (waiting at the gate) was stopped by PID; no R2 group runs.
- Phase R still runs.
- Both issues are confirmed (`P0_REVIEW_2026-12-17.md`):
  1. Since 2d01719 (2026-12-06), the M set's probing days ordered from the flat participants (40% of meters, 3 kW)
     instead of the microgrids' batteries. This affects the M half of every x + 1 result since then, paper
     Table II's M block, and R4-W's recommendation (+17 of its +19 on M).
  2. R3's C arms changed probe_cert.M while the order solver kept 4.6.
- Nothing is fixed or rerun until the user decides.

### P0 corrections (2026-12-17; P1 and P2 pre-registered 03:14 UTC in notes 0a1ef9f, before any P0 row; first written here as ~04:10)

The user, 2026-12-17 (after the review, `P0_REVIEW_2026-12-17.md`): "Please proceed with both P0 fixes. Pause any jobs
that would continue producing invalid results, while preserving valid A-set and passive runs ... Run P1 first,
followed by P2. Re-evaluate B, B3, R4-C and R4-W on the corrected M days, retaining the valid A results ... Use VAL0
as the current reference. Do not rerun historical X240 variants solely for completeness ... Record all corrections
and affected results. Keep seeds 93-94 untouched until the revised method is finalised. Report the corrected P1 and P2
results before proceeding with the full rerun." And: "check the code carefully".

**Paused (03:00 UTC, the user: "Yes, stop them"; done by the coordinator, by PID):**
- phase R's scheduler (phaseR.sh, PID 2446): no new group starts.
- r3_C1000_s8283 (its subshell and 17 workers): 12 rows kept on disk, invalid by issue 2.
- Kept running: r3_K100_s8486 and r3_S10_s8486 (their A halves are valid; their M halves are rerun like every M day).
- Never started: r3_{S30,S300,S1000,C10,C30,C300,C1000}_s8486, r1_wrong, the 9 r3_wrong_* and the 5 q_wrong_*.
- R2 was already stopped (02:48 UTC; phaseR2c.sh never launched).
- ~/runs/R and ~/runs/R2 as of 03:01 UTC copied to the PC (runs_mirror/runs_R_R2_20261217a.tgz, 128 files, md5
  fff9aec8..., equal on both sides).

**The corrections (code d4dcee6 on exp/val0_variants_20261216; full pytest 544 passed):**
1. **The M set's participants** (issue 1). `households.mg_rating(f)` (the microgrids at their batteries' power, 3-6 kW
   each way, 0 at plain homes) is the M set's rating in every world:
   - `Rooms.rating()` (the probing day's questions and orders), the module `rating()` (the end climb's
     `node_probe.participants`), and `flat_rating()` (the first freeze's world used the microgrids then).
   - `Rooms.deliver` holds each order within the battery's power (nothing at a plain home) and logs `room_cut` (kWh)
     when that binds. It never binds for an order the day's menu offers.
   - `probe_cert.rebuild_day` replays a logged day as it ran (`hold_room` off).
   - Temporary devices (a first-freeze sensitivity, off) refuse the M world.
2. **The closure margin in the order** (issue 2). `exact()`, `order_miqp()`, `order_value()`, `checked_score()` and
   the bench greedy read the margin from the case (`probe_order_exact.margin_of`). `probe_cert.order` and
   `probe_cert.day_estimate` (PHI's `order_rate`) set it from `probe_cert.M` when they are called. So the solver's
   delta is the question's own shortfall at any m.
   - ψ stays 20,000 / 4.6 at every margin (the user: "Keep ψ fixed at 20,000/4.6 across the C arms"; it is set once
     from node_probe.M, which no arm changes).
   - At m = 4.6 the order is the same, bit for bit: VAL0's day, its A days and every arm at 4.6 are unchanged.
- **What changes, and what does not:**
  - Fix 1 changes the simulated M world (who can be asked and ordered, and how much), not Algorithm 1 or the probing
    method. VAL0 is not modified. Fix 2 changes only runs that set probe_cert.M (R3's C arms).
  - The A set and every passive run are untouched.
- **Tests** (11 of the 17 new cases fail on the old code; the A cases pass on both):
  - the day and its end climb share the participants (4 M and 3 A layouts, both worlds);
  - the M set delivers within each battery, and a logged day is replayed as it ran;
  - the same shortfalls give the same order in every path at m = 4.6 and at the C arms' four margins, with ψ fixed;
  - order_rate counts against the day's margin.
- **Standalone:** regenerated (make_topo.py). Phase R's development settings (loop_polish, end_polish) are folded to
  VAL0's values, so the standalone stays VAL0 with the two fixes. `check_equivalence --quick`: 5 passed (no data on
  this PC, so its runs were not part of the check).
- **New check:** `diagnostics/participants_check.py`. Every logged order must be on a participant, within its room,
  with no room cut. On the old rows it fails: r3_K100_s81 has 333 of its 728 M orders at homes without a battery,
  and 0 of 1,339 A orders flagged.
- **Replays of rows made before the fix:**
  - `rebuild_day` still reproduces their data.
  - `leader_fixed.py`'s check (b) no longer rebuilds an old M day's last questions: they were built from the flat
    share. This is expected; those days are rerun.
  - The stored 5 + 0 starts are reused. Their tree, undecided lines and certificate come from passive hours alone.
    Only their logged start questions (`attached_status`, `questions`: log fields) used the flat share for M.
- **Affected results:** as listed in `P0_REVIEW_2026-12-17.md`. The M half of every x + 1 result since 2d01719
  (61 committed row files in phases G-R, phase R and R2's server rows), paper Table II's M block and Table III's
  5 + 1 rows. R3's C arms are affected by both issues.

**P1 and P2 (`P0/phaseP0.sh`; checkout ~/Topo_P0 at d4dcee6; rows in ~/runs/P0):**
- **P1 (first):** VAL0's 8 M days on seed 81 with the corrected code, in phase R's K100 form (VAL0's day from VAL0's
  own 5 + 0 starts, phase R's STARTS; `day_replay.py ... M1,M2s,M2p,M0 --arm VAL0`). Its gate is
  `participants_check.py`: 8 rows, every order on a microgrid within its battery's power, no room cut.
- **P2 (after P1's gate):**
  - the 40 M days on seeds 82-86 the same way (16 on 82-83, 24 on 84-86), each file checked the same way;
  - then B, B3, R4-C and R4-W's endings (`leader_fixed.py --r4 --arms B,B3,R4C,R4W --certs`, R5a's form) on all 48
    corrected M day ends.
- **Measures (MAST first, as every table):**
  - case by case, VAL0's 5 + 1 tree against its 5 + 0 start and against VAL0's 6 + 0 tree (the passive rows phase R
    used: VA's / VAS's 6 + 0, the same end steps for a new tree): better / worse / equal and the sign test;
  - then right path %, behind cabinets %, F1, extra lines; the certificates second;
  - CNY a day, orders and the microgrids used;
  - the solver check;
  - beside them, the best builder and SB on the same cases and days (the passive rows, unchanged);
  - the old M days (K100's rows from before the fix: seed 81 and seeds 82-83 done; 84-86 as far as they ran), case by
    case: the size and direction of the fix's effect.
- **Day-end rules:**
  - B, B3, R4-C and R4-W case by case on the 48 corrected M day ends;
  - pooled with the 48 A day ends of R4-W's run (r4w_s8186, valid) to 96;
  - the recorded rules re-applied unchanged: B3's (R2: better than B by R1's criteria) and R4-W's (comparable to B3,
    net MAST against B3 of at least 0);
  - reported per set (A, M) and pooled.
- **Report P1 and P2 before any full rerun** (P3 onwards: Table II's M block, the random baseline and the open
  development questions), as the user asked. Nothing is adopted.
- **Cost (estimates):** P1 8-14 job-hours (about 1.5-2 h at 8 workers). P2's days 40-72 job-hours and its endings
  about 17. On the box's free slots, beside r3_K100_s8486 and r3_S10_s8486.
- **After the report, in the user's order:**
  - the remaining method-selection experiments and the budget-matched random baseline, with VAL0 as the reference;
  - no historical X240 variant rerun for completeness;
  - the paper tables regenerated with the final selected method (passive results and start trees kept);
  - the SoC-constrained replay kept as a separate physical-feasibility check.
- **Seeds 93-94:** untouched until the revised method is finalised.

**The user's plan (2026-12-17, ~03:25 UTC, after the record above):**
1. P1 at once, P2 once P1's participants check passes; passive results and 5 + 0 starts kept; the whole probing day
   rerun for all 48 M cases; B, B3, R4-C and R4-W re-evaluated on the corrected M days with the valid A results,
   the existing criteria unchanged; report accuracy, exact trees, cabinet lines, false lines, procurement cost and
   the ordering, against both the results before the fix and 6 + 0.
2. After that report: the remaining R1, R3 and R5a experiments, each affected run repeated with the corrected code;
   psi fixed at 20,000/4.6; no further heuristic parameters.
3. Final validation: the random-probing branch synchronised with both fixes and the budget-matched random baseline
   rerun with the corrected budgets; the standalone's numerical equivalence check on the server with representative
   A and M cases; the selected method finalised and frozen after reviewing these results.
4. The paper's tables with the final method: fundamental baselines, contribution ablations, probing effectiveness,
   cost sensitivity and E13's cross-algorithm transfer on the same probed data first; the SoC replay kept apart; no
   unneeded historical reruns; seeds 93-94 untouched until the method and the protocol are frozen.

Launch: P0 launched 03:28 UTC on the user's yes in the coordinator session ("Yes, launch P0"); PREFLIGHT PASSED 03:31
(pytest on the server 544 passed). Asked whether P1 could use 16 workers: no gain (8 days, one per worker); the user:
"Keep the gate" (P2 waits for P1's check).

**P1 RESULT (2026-12-17 04:56 UTC; rows `P0/m_VAL0_s81.jsonl`, report `P0/REPORT_P1_s81.md`; 8 M cases, 498 meters):**
- **Gate passed:** 555 orders, every one on a microgrid within its battery's power; 0 at homes without a battery, 0
  room cut. Before the fix, the same 8 days ordered 728 times, 333 of them at homes without a battery.
- **MAST: corrected 5 + 1 100.0%** (498 of 498 meters kept):
  - against VAL0 5 + 0 (91.4%): +43 meters, 6 better / 0 worse / 2 equal;
  - against VAL0 6 + 0 (97.0%): +15, 5 / 0 / 3;
  - against 5 + 1 before the fix (99.4%): +3, 1 / 0 / 7 (M1_0: 49 -> 52 of 52).
- **Trees:** exact 8 of 8 (5 + 0: 2; 6 + 0: 3; before the fix: 7); right paths 100%, behind cabinets 100%; cabinet lines
  10 of 10 (before 9); false lines 0 (before 1); certified 7 (before 3), 0 wrong.
- **Cost and orders:** 4,647 CNY over the 8 days (581 a day) against 4,590 before (574); 2,007 kWh against 1,862;
  555 orders against 728; microgrids used 136 of 289 against 134. Minutes a day 44 mean, 83 max (before 51, 107).
- **Solver:** swaps all proved (172). Stopped node solves, all with gaps above m: 2 in M2p_1's generation (52 and
  96 H; before the fix also 2, 71 and 97 H) and 1 in each M0 day's end steps (17 and 18 H). These cases end equal
  before and after the fix; M1_0, the one case that changed, has no stopped solve on either side.
- **Reading:** on seed 81 the fix does not cost accuracy: VAL0's day reaches every M tree exactly, slightly better
  than before. One seed and 8 cases; P2 (40 M days on 82-86 and the day-end rules) decides.
- r3_K100_s8486 and r3_S10_s8486 ended 04:30 and 04:51 UTC (48 rows each, exit 0; A halves valid, M halves from
  before the fix), copied to `phaseR/`. P2 started 04:56 UTC.

**P2 RESULT (2026-12-17 07:41 UTC, phaseP0 all done, no group failed; rows `P0/m_VAL0_s8*.jsonl`, day ends
`P0/ends_M_s*.json`, report `P0/REPORT_P1_P2.md`; 48 M cases, 2,988 meters):**
- **Gate passed in every group:** 3,008 orders, all on microgrids within their batteries' power, none at a plain home
  (before the fix 4,249, 1,646 at homes without a battery).
- **MAST: corrected 5 + 1 99.4%** (2970 of 2988): against 5 + 0 (92.3%) +213, 39 better / 1 worse / 8 equal; against
  6 + 0 (96.6%) +83, 28 / 0 / 20; against 5 + 1 before the fix (98.6%) +24, 10 / 4 / 34. Best builder at 6 + 0 (chosen
  with the truth) 15.4%; SB at 6 + 0 (84-86) 52.1%.
- **Trees:** exact 39 of 48 (before 35; 6 + 0 18); cabinet lines 54 of 60 (52; 43); false lines 9 (9; 24); right paths
  93.8%, behind cabinets 90.0%; certified 35 (before 20), 0 wrong.
- **Cost:** 26,616 CNY (554 a day) against 28,243 (588); 11,117 kWh against 11,557; microgrids used 869 against 750;
  minutes a day 45.0 mean against 52.0.
- **The worse cases against before the fix:** M0_0 s84 (55 -> 49: the end climb added a false root line to the leader;
  rule B kept T_L, H 4020.197, over the exact T_N, 4024.359; no stopped solve), M1_0 s84 and M2p_0 s83 (-1 each, no
  stopped solve), M0_1 s83 (-1, one node solve stopped at a 1.6 H gap).
- **Day ends on the fixed corrected M days** (`leader_fixed.py --r4`; checks (a)-(d) 48 of 48): B 99.4%, B3 99.4% (+1,
  1 better), R4-C 98.5% (-27, 1 better / 3 worse), R4-W 99.6% (+7, 2 better / 0 worse; M0_0 s84 back to 55). Pooled
  with the 48 A days (R4-W's run): B 99.0%, B3 99.1% (+1), R4-C 98.6% (-28, 3 / 6), R4-W 99.2% (+9, 3 / 0); wrong
  certificates 0 everywhere (full check). By the recorded rules, unchanged: B3 better than B; R4-W comparable to B3
  with net +8, so **R4-W recommended**; R4-C not comparable. Solver: no MAST difference of R4-W from B rests on a
  stopped climb solve; 6 of R4-C's 9 do.
- **Reading:** the corrected participants cost no accuracy and less money; the M set's results stand with the fix.
  The day-end ranking is unchanged (R4-W first). Phase S's S0 now tests whether one loop from two starts can replace
  these day-end steps.

### Phase S: simplification checks on the corrected development cases (registered 2026-12-17 07:44 UTC, before any phase S row)

The user (2026-12-17, during P2): "Please proceed with the following additional experiments using the corrected
development cases. The main objective is to simplify and unify the method while preserving topology identification
accuracy ... a clear mathematical interpretation, as few independent heuristic rules as possible, and a consistent
search procedure across Algorithms 1 and 2 ... Register the additional experimental comparisons before generating
their results ... Do not freeze a new version or launch the formal confirmation experiments yet."

- **Reference:** VAL0 (frozen 452c6be) with the P0 fixes (code d4dcee6). Nothing is adopted; seeds 93-94 untouched.
- **Order:** P2's report first; then S0 (the user's later priority, registered below), then S1 and S2
  (fixed data), then R1's completion (S3), then S4-S5, then R3, R5a and the random baseline with the corrected code
  (S6). Structural, tolerance and probing-policy changes stay in separate
  arms.
- **Criteria:** the existing experiments (R1, R3, R5a, B3's and R4-W's rules) keep their recorded criteria unchanged.
  The new comparisons are read by MAST first, then structure (exact trees, cabinet lines, right paths, false lines),
  reliability (wrong certificates, full check; stopped solves), cost, and simplicity. "Comparable" and "better" are
  R1's criteria (above), on the 96 cases pooled; where two rules are comparable, the simpler is preferred.

**The 96 fixed day ends (S1, S2).** 5 + 1 at seeds 81-86, VAL0's probing days held fixed and rebuilt from their
logged orders (`leader_fixed.py --r4`, as R4 and P2): the 48 A days of R4-W's run (VAS's day rows; the day's data are
VAL0's, the day ends differ only after the data), and the 48 corrected M days of P0 (`m_VAL0_*`). Two of the A days
differ from VAL0's own replays of the same days (K100: A2p_1 s83, A2s2_1 s84; time-limited solves); the fixed-data
comparisons hold one copy, R4-W's, as P2 does. No new probing order is made.

**S0, the dual initialisation with one refinement loop: a 2 x 2 (registered 2026-12-17 07:44 UTC, before any S0
row; it goes first, before S1-S6).** The user (2026-12-17, during P2's last group): "Please prioritise testing a dual-initialisation
approach with a shared Algorithm 1 refinement loop ... Run both initial topologies through exactly the same Algorithm 1
refinement procedure ... Polish must be inside the main loop. Remove the independent End Climb and all additional
out-of-loop day-end Polish operations ... Return the refined tree with the lowest H, followed by independent
certification. Keep the daytime probing policy unchanged." Clarification: "In arms C and D, execute the Tree MIQP
Re-selection exactly once in every refinement pass, immediately after Line Generation and before Line Swaps, regardless
of whether any new line has been generated ... including the final pass before declaring convergence."
- *The loop* (every arm, both starts): VAL0's search settings with the Polish inside the loop (VLP's loop: line
  generation with the wide-node price, re-selection, line swaps, the one-meter Polish at 10⁻³ H; repeat until a whole
  pass leaves the tree unchanged, at most 8 passes). No End Climb, no out-of-loop Polish, no root swap, prune or decided
  step. Tolerances as they are (S4's ε stays a separate test).
- *Starts.* T_N^0: the gate, the model, the builders, the vote pool and the first tree MIQP on all the data
  (`identify.first_tree`). T_L^0: the probing leader after hour 24's ordinary update (the logged `targets.lead_tree`:
  after the daytime leader check at m, before any day-end step), on the model's leaves; it enters the loop directly
  with all its lines, also lines outside the vote pool (the re-selection solves over the pass's own lines and the lines
  generation added, as in Algorithm 1); it is not a warm start of the first tree MIQP. Same data, score, prices,
  tolerances and stopping rule for both.
- *Arms.*

  | Arm | Initialisation | Re-selection |
  |---|---|---|
  | A | T_N^0 only | after generation added a line (as now) |
  | B | T_N^0 and T_L^0, the lower H of the two refined trees | as now |
  | C | T_N^0 only | in every pass (`Settings.reselect_every`) |
  | D | T_N^0 and T_L^0, the lower H | in every pass |

  Equal H (within 10⁻⁹) keeps T_N's path; different trees within 10⁻³ H are counted apart.
- *Data, first step (fixed):* the 96 fixed 5 + 1 day ends of S1-S2 (48 A, 48 corrected M), `leader_fixed.py --dual`
  (code on exp/val0_variants_20261216, recorded at launch). Shared work: T_N^0 once per case; each loop's T_N path once
  (A with B, C with D); a T_L^0 equal to T_N^0 is not refined twice. Check (a): the logged T_N's H on the rebuilt model.
  References on the same days: VAL0 (rule B), B3 and R4-W (R4-W's run `r4w_s8186` for A; P2's `ends_M_*` for M).
- *Measures:* MAST first (net, better / worse / equal, paired); exact trees, cabinet lines exact, right paths (all and
  behind cabinets), false lines; certified cabinet lines and wrong certificates (full check); seconds (T_N^0, each
  path) and solver status (first tree MIQP, each re-selection's status, node MIQPs proved / stopped with the stopped
  gaps); how often the two starts end in identical or different trees, and where they differ, each path's MAST, which
  one the arm keeps and whether it is the more accurate (each start's own contribution); the lines removed by the
  re-selection in passes that added no line (C, D); the single-line deletions left in every final tree (plain H and
  with the wide-node refund, above 10⁻³ H), VAL0's trees beside them. Added before any S0 row (the user, later the
  same day: "for Algorithm 1 with unconditional Re-selection in every pass, record the actual iteration counts and
  termination reasons for both initialization paths"): for each start and each re-selection form, the passes per loop
  (distribution, mean, maximum, how often the 8-pass limit ends it) and the stop reasons (`leader_fixed.py --dual`
  logs every pass; a T_L^0 equal to T_N^0 is one loop).
- *Comparisons and criteria* (R1's "comparable" and "better", pooled over the 96, each set shown):
  1. B against A (the second start): B is kept when it is better than A; when only comparable, A (one start, the
     simpler: Algorithm 2's day end is Algorithm 1 on all the data). The unique contributions are reported either way.
  2. C against A and D against B (every-pass re-selection, the simpler statement: no condition): kept when C is
     comparable to A and D to B, with time at most 1.5 x the conditional arm's; otherwise the conditional re-selection
     stays.
  3. The selected arm against VAL0, B3 and R4-W on the same days (R1's criteria; reported, the user decides).
- *Second step, the selected procedure* (after the fixed-data report, no new criteria): 8 + 0, 6 + 0 and 5 + 0 at
  seeds 81-86 with its loop (A's loop is VLP's: R1's rows are reused; every-pass re-selection needs new rows), and
  5 + 1 closed loop from its own 5 + 0 starts with its day end (A's or B's), against VAL0 at the four points by R1's
  criteria (VAL0's 5 + 1: K100's A days and P0's M days). The day end's code in `probe_cert` is written for this step.
- Seeds 93-94 untouched. Nothing is adopted or frozen before the user reads the report.

**S0 RESULT, first step (2026-12-17 10:20 UTC; all 96 fixed day ends; rows `phaseS/s0_*.json`, report
`phaseS/S0_REPORT.md`; server ~/runs/S2, code dc8faa7; the standalone's full equivalence check passed 7 of 7, `equiv.log`).**
- *Reproduction:* check (a) 96 of 96 (the logged T_N's H within 0.0005); VAL0's search settings in all 96; the first tree
  MIQP optimal in all 96.
- *MAST first* (pooled 96; A / M sets in the report):

  | Arm | MAST | vs A: net (better / worse / equal) | cabinet lines | false lines | exact | right paths (behind cabinets) | certified (wrong, full check) | s / day end |
  |---|---:|---|---:|---:|---:|---|---:|---:|
  | A | 98.6% (5895/5976) | - | 109/120 | 13 | 78 | 93.6% (88.9%) | 67 (0) | 768 |
  | B | 99.1% (5922) | +27 (3 / 1 / 92) | 110 | 12 | 79 | 94.8% (91.4%) | 67 (0) | 978 |
  | C | 98.8% (5906) | +11 (2 / 0 / 94) | 109 | 11 | 80 | 94.7% (90.7%) | 67 (0) | 792 |
  | D | 99.1% (5922) | +27 (3 / 1 / 92) | 110 | 12 | 79 | 94.8% (91.4%) | 67 (0) | 1027 |
  | VAL0 (rule B) | 99.0% (5919) | +24 (3 / 2 / 91) | 109 | 13 | 79 | 94.5% (90.7%) | 67 (0) | 673 (logged) |
  | B3 | 99.1% (5920) | +25 (3 / 2 / 91) | 110 | 12 | 79 | 94.8% (91.4%) | 67 (0) | - |
  | R4-W | 99.2% (5928) | +33 (3 / 0 / 93) | 110 | 11 | 80 | 95.0% (91.4%) | 67 (0) | - |

- *The registered comparisons:* 1. B against A: comparable and BETTER (net +27; 3 better / 1 worse), so the second start
  is kept. 2. C against A: comparable and better (+11; 2 / 0), time 1.03 x; D against B: comparable, the final trees
  identical in 96 of 96, time 1.05 x; so the every-pass re-selection is kept. **The selected arm by the registered
  rules is D** (two starts, re-selection in every pass; its trees equal B's on these 96). 3. D against the references:
  against VAL0 comparable and better (+3; 2 / 0 / 94); against B3 comparable and better (+2; 1 / 0 / 95); against R4-W
  comparable, not better (-6; 0 / 1 / 95). The one loss, M0_0_n55_s84: T_L's path has the lower H (4020.2 against
  4024.4) and the less accurate tree (49 against 55 of 55); VAL0 and B3 keep the same 49 meters, R4-W's wide-node price
  keeps 55. A alone is not comparable to VAL0 (behind cabinets -1.8 pt).
- *The two starts:* T_L^0 = T_N^0 at the start in 19 cases; T_L^0 had lines outside the vote pool in 77. The refined
  trees differ in 13 of 96 with the conditional re-selection and in 6 of 96 with it in every pass (none within
  10^-3 H). The lower-H path was the more accurate in 12 of 13 and in 5 of 6 (the exception: M0_0_n55_s84). Each start's
  own contribution: T_L's path alone gives M2p_1_n74_s84 (73 against 51 of 74, under both re-selection forms); with
  the conditional re-selection also A1_0_n52_s86 (52 against 45) and A2s2_0_n68_s81 (68 against 64), which the
  every-pass re-selection recovers from T_N^0 alone (C).
- *Re-selection in every pass:* removed 7 redundant lines, in 7 of 173 loops. Profitable single-line deletions left
  (plain H, above 10^-3): A 2 trees, B, C, D none, VAL0's logged trees 1; with the wide-node refund: A 4, B 3, C 2,
  D 3, VAL0's 4.
- *Passes and stop reasons* (limit 8; a stable pass is counted): every loop stopped on stability; none at the limit.
  Re-selection in every pass: T_N^0, 96 loops, passes 1: 20, 2: 72, 3: 4 (mean 1.83, max 3); T_L^0, 77 loops,
  1: 55, 2: 18, 3: 4 (mean 1.34, max 3). Conditional: T_N^0 mean 1.81, max 3; T_L^0 mean 1.31, max 3.
- *Time:* T_N^0 (builders, pool, first tree MIQP) 236 s mean; per day end A 768 s, B 978, C 792, D 1027 (1.53 x VAL0's
  logged 673 s, which includes no T_L loop).
- *Solver check:* 58 of 7,963 node MIQPs stopped (gaps at most 0.05 H, none near m); every re-selection MIQP optimal.
  The stopped solves sit in T_N's loop of A2p_1_n74_s83, M2p_1_n74_s84 and M2p_1_n74_s86 (3 each, gaps at most
  0.03 H); where the two paths differ there, their H differ by 15.8 H or more, so no difference rests on a stopped solve.
- *Not yet:* the second step (D's loop at 8 + 0, 6 + 0, 5 + 0 and D's day end in the closed loop 5 + 1) needs D's day
  end in `probe_cert`; it waits for the user's word (the user, 2026-12-17, before this result: "Wait for D3" on combining the day end with
  S8's D3). Nothing adopted; 93-94 untouched.

**S8, the intraday Climb ablation (registered 2026-12-17 07:57 UTC, before any S8 row).** The user: "Please add an
ablation of the intraday Climb, prioritizing D1 and D3 ... Keep all other settings identical, including the
Leader-switch margin, question generation, order optimization and day-end procedure. Run closed-loop probing on the
corrected 96 development cases, starting with seed 81 ... The objective is to determine whether we can eliminate the
intraday Climb and rely primarily on topology stability as Algorithm 1's stopping criterion."
- *What the Climb is* (`probe_cert.climb`, called by `ask`): Polish the tree (moves of m or more), build its one-edit
  questions within m, move to a question lower by m and repeat (at most 10 passes); the questions are the climbed
  tree's. `ask` runs it at the day's start (from the 5 + 0 start tree) and after every leader switch that rebuilds the
  questions (a leader lower by m than the questions' tree).
- *Arms* (code: `probe_cert.START_CLIMB`, `SWITCH_CLIMB`; off = `built`: the questions of the tree itself, no Polish,
  no climb):

  | Arm | At the start | After a leader switch |
  |---|---|---|
  | D0 (control, VAL0's day) | Climb | Climb |
  | D1 | Climb | the questions of the new leader directly |
  | D3 | the questions of the start tree directly | the questions of the new leader directly |

  Everything else is VAL0's: LEAD_MARGIN = SWITCH_MARGIN = m, the questions' window, the attached and earlier-leader
  rivals, the evidence and order optimisation, psi fixed, the corrected participants, and the day end (End Climb,
  the leader's Polish at m, rule B).
- *Runs:* closed loop, 5 + 1 from VAL0's 5 + 0 starts, `day_replay.py ... SWITCH_CLIMB=0` (D1) and
  `START_CLIMB=0,SWITCH_CLIMB=0` (D3), `--arm VAL0`, all 96 cases: seed 81 first (16 cases each), then 82-86 once
  seed 81's group ends with exit 0 and passes the participants check. D0's rows are VAL0's own days, reused: K100's A
  days (`~/runs/R/r3_K100_*`, the A set unchanged by P0) and P0's corrected M days. Wrong certificates by the full
  check (`wrong_cert_check.py`) on D1's and D3's days.
- *Measures* against D0, per set and pooled: MAST first (net, better / worse / equal), then cabinet lines exact,
  false lines, exact trees, right paths (all, behind cabinets), certified and wrong certificates (rows' and full),
  probing cost (CNY a day, orders, kWh), runtime (minutes a day); and what the Climb does in the hourly logs: leader
  switches (questions rebuilt), questions per build, the climbs' passes (`targets.climbs`), and the day end's own
  End Climb (whether it moves). Solver check as usual.
- *Criteria:* R1's "comparable" and "better" against D0 on the 96 pooled. D3 (no intraday Climb) is preferred when
  comparable to D0; otherwise D1 when comparable; otherwise the Climb stays. Cost and runtime are reported beside it
  (no threshold); a difference resting on stopped solves is named. With S0's pass counts this answers whether the
  intraday Climb can go and the loop's stability rule carry the stopping.

*S8, seed 81 only (interim, 2026-12-17 10:57 UTC; `phaseS/S8_s81_REPORT.md`, rows `phaseS/d{1,3}_s81.*`; both groups
exit 0, participants check passed; seeds 82-86 running, the verdict waits for all 96):* MAST identical in all three arms
(99.9%, 995 of 996; 16 equal days each); cabinet lines 20 / 20, false lines 0, exact 15 in all three; certified D0 11,
D1 8, D3 7 (R1's certified criterion fails at this stage: -3 and -4); cost 564 / 565 / 562 CNY a day; leader switches
12 / 15 / 15. The start Climb changed no question on any of the 16 days (D1 and D3 ask the same at hour 0; every D1
start climb ended after 1 pass). The differences come from the hourly order MIQP, which stops at its 20-second limit
in most hours (M days 182 of 192 in D0), so a repeated day orders other homes from the first time-limited hour: D1
repeats D0 on only 5 of the 9 days without a switch in either arm. 2 of D1's 3 lost certificates (and 2 of D3's 4)
are on such a day (M2p_0 s81, the same tree; D1 = D0 by construction there).
*S8 result, all 96 cases (2026-12-17 15:08 UTC; all six groups exit 0, participants check passed; report
`phaseS/S8_REPORT.md`; the wrong-certificate full checks d1_wrong / d3_wrong are held, the user: "Not now").*
MAST: D0 99.0% (5917 of 5976), D1 99.0% (-1 meter; better 4 / worse 3, p 0.77), D3 98.9% (-8; better 2 / worse 2,
p 0.69); exact trees 80 / 79 / 80; right paths 95.2 / 93.2 / 94.3%, behind cabinets 92.1 / 88.4 / 90.5%; cabinet lines
111 / 106 / 109 of 120; false lines 12 / 16 / 14; certified 69 / 61 / 60; wrong certificates (rows) 0 in all; cost 573 /
567 / 575 CNY a day; minutes a day 43.8 / 51.1 / 49.3. R1 against D0: D1 fails right paths, behind cabinets, false
lines, cabinet lines, certified and search-stopped; D3 fails behind cabinets (-1.6 pt), cabinet lines (-2) and
certified (-9); so by the registered rule neither is comparable (D3 vs D1: comparable). *Noise, measured on the same
rows:* on the 52 days with no leader switch in D0 or D1, where D1 = D0 by construction, D1 still differs from D0 in 3
trees, -4 certified lines, -4 cabinet lines, -92 behind-cabinet right paths (identical tree, orders and cost on only
26 of the 52 days). So repeat-run noise alone (the 20-second order MIQP stops in most hours; D0's rows are older runs,
K100 and P0) fails R1's secondary criteria at this size; D3's differences (-2 cabinet lines, -9 certified, -53 right
paths behind cabinets over 96 days) are within it. 3 of the 4 days where D3's MAST differs from D0 have a stopped
search solve in every arm (A2p_1 s83, M2p_1 s84, M2p_1 s86); the fourth is M2s_0 s86 (D3 +2 meters). The Climb's own
work: D1's 96 start climbs ended after 1 pass on 95 days; D3 rebuilt questions 107 times (D0 76, D1 104). Reading,
for the user: no MAST effect of removing the intraday Climb; the registered rule says "not comparable", on secondary
criteria that the same rows show to be noise of this size. OPT (D3 in its day) is unaffected as a test; whether D3 is
adopted stays the user's call.
*Phase S's queue paused after S8 (2026-12-17).* At 13:08 UTC the coordinator paused phase S's scheduler on the user's
words in the coordinator session ("We may stop the current task, and quickly check our W0-W2, P2, D3 and so on, which
is probably more basic"). The user then let the three running S8 groups finish ("Let them finish": d3_s8283,
d1_s8486, d3_s8486). In the D + D3 session, asked "Should the coordinator pause phase S's remaining queue once the S8
groups finish?", the user answered "Yes, pause it". So S8's groups and their wrong-certificate checks finish;
S1/S2, S3, the random baseline's M days, R3 and R5a are not started. Nothing is deleted, and any of them can run later
(the D + D3 plan below: their questions are asked under VAL0's day end, which the base D + D0 no longer uses).

**W0-W2, node-level complexity regularisation on top of D (registered 2026-12-17 12:52 UTC, before any W row).** The
user (2026-12-17): "Please prepare and conduct a controlled comparison of the node-level complexity penalty on top of
D, without interrupting the ongoing experiments. The objective is to determine whether additional regularisation is
necessary under the simplified search framework, particularly with re-selection in every pass, and whether its
application can be made more theoretically consistent." Development seeds 81-86 only; nothing adopted or frozen
before review; 93-94 untouched.
- *Arms* (c = the children of the node where line generation finds the line; w(c) = 0.5 ln(2^c - c - 2), in H):

  | Arm | Node price in line generation | Code (`main_cases` arm) | Purpose |
  |---|---|---|---|
  | W0 | none | `VLPE` with `node_gamma = 0` | whether the base line price and the every-pass re-selection suffice |
  | W1 | w(c) at nodes of more than 9 children | `VLPE` itself (D) | the D reference |
  | W2 | w(c) at every node of 3 or more children | `VLPE` with `node_price_from = 3` | one multiplicity correction whatever the search method |

  The enumeration / node-MIQP cutoff K = 9 in all three (`Settings.K`, apart from the price rule:
  `Settings.node_price_from`, 0 = more than K). gamma 0.5 is not tuned; no other threshold or variant.
- *Common settings:* D's loop (VAL0's search, the Polish in the loop, re-selection in every pass, at most 8 passes,
  stop on a stable pass); the base line price beta = ln N - 1.96 (p_s = 2, lambda = 1.96; `PTID_PENALTY=orig`, the
  P2 study's ORIG, so W stays apart from that study's price comparison); the daytime probing policy and margins of
  VAL0 (D0, with the Climb: S8 is not decided); solver settings, tolerances and budgets as they are.
- *Audit of the code (2026-12-17, before any row).* The node price enters at one place only: line generation
  (`search.best_addition`, from `identify.price`), as an admission rule: a line enters when its raw gain beats
  w(c) (and the base price), and the candidates are ranked by gain less w(c). Everything else uses the raw H: the
  re-selection's tree MIQP (no extra prices: `first_extra` 0, `vote_credit` 0), the swaps (same node, same count: the
  price cancels), the Polish, the day end's lowest H and the certificates. Hard-coded prices elsewhere are off in D:
  prune (`prune_gamma` 0.5, `end_prune` / `prev_prune` off), the root swap (`root_gamma` 0.5, off), the pair swap
  and node pairs (off), `main_cases.check_one` and `node_study` (tools, not D), `leader_fixed.deletions` (a report).
  So no W arm adds a global tree penalty, a deletion refund or a pruning step. Lines that enter by another path never
  pay a node price in any arm: the first tree MIQP over the vote pool, and the day end's T_L^0 (S0: 77 of 96 leaders
  held lines outside the pool).
- *Code* (branch `exp/w_node_price_20261217`, on the P2 study's branch, which has D's x + 0 arm `VLPE` and D's day end
  `leader_fixed.py --dual --arms D`; all new settings off by default): `Settings.node_price_from`;
  `best_addition(price_from=...)`; arms W0, W1 (= VLPE), W2; `leader_fixed.py --dual --arms D --loop-arm W<k>` (the
  day end's two loops with the arm's rule; `loop_same_as_D` in the record); logging only: every generation scan's
  node gains (each node's best union before the price: c, raw gain, the arm's price, w(c), whether the price kept it
  out, the union itself when its gain is at most w(c)), the accepted line's raw gain and price, the best union before
  any price; H at each stage of each pass (start, after generation and selection, after swaps, after the Polish) with
  the trees there (`identify.pass_log`, in the x + 0 rows, the 5 + 0 starts' `end_trace` and the day-end records);
  the single-line deletions left with W2's refund too (`priced3`). Tests `ptid/tests/test_w_node_price.py`.
- *Points, each arm from its own trees* (the P2 study's framework, so that study's ORIG rows are W1's configuration):
  8 + 0 and 6 + 0 (`main_cases.py run --days 8|6 --arms W<k>`); 5 + 0 (`day_replay.py starts cases:dev:...:W<k>
  ... --days 6`); 5 + 1 closed loop: the arm's own 5 + 0 start and its own day (`day_replay.py <starts> <days> ...
  --arm VAL0`: the daytime is VAL0's; it runs no line generation, so it is the same policy in all three arms), then
  D's day end on that day with the arm's loop (`leader_fixed.py <end>.json <days> --dual --arms D --loop-arm W<k>
  --certs`: T_N^0 and T_L^0 through the arm's loop, the lower H, the full certificate check). The day end follows
  hour 24, so it changes no daytime decision. Fixed-order replays (S0's day ends) only as supplementary diagnostics.
- *Sequence.* Stage 1, seed 81 (16 cases), in this order: 8 + 0, 6 + 0, 5 + 0, then 5 + 1. Before expanding: the
  same 16 cases in every arm; the price charged as registered (every logged node: price = w(c) where the rule says,
  0 elsewhere); every loop stopped on a stable pass or counted at the limit; solver status; the full wrong-certificate
  check; and W1 = D: W1's day-end loop equals D's (`loop_same_as_D`), and W1's trees match the P2 study's ORIG rows
  case by case where those exist (differences only where a solve stopped at its limit). Stage 2, seeds 82-86: the
  passive points first, then 5 + 1. W1 is run in W itself; the P2 study's ORIG rows of the same configuration serve
  as a repeat (the run-to-run noise: S8 found certificates differing by 2 on a day where two arms were the same by
  construction). On the server after phase S's groups have all started (its priority kept), unless the user says
  otherwise; the launch needs the user's own yes in the coordinator session.
  *Amendment (13:23 UTC, before any W row):* the user paused phase S's queue in the coordinator session at 13:08
  ("We may stop the current task, and quickly check our W0-W2, P2, D3 and so on, which is probably more basic";
  its three running S8 groups finish). So W does not wait for phase S (`WAIT_S=0`); every step still waits for
  free slots (at most 62 busy processes), so time-limited solves are not slowed by an oversubscribed box. Code
  8190842 (branch `exp/w_node_price_20261217`); queue `phaseW/phaseW.sh`. W1 reproduces D at code level: on
  four simulated feeders (a fifth still running) the W code's D loop (VLPE) and W1 give the P2 branch's (cf9eb02)
  H to 1e-6 with the same passes.
  *Amendment (13:26 UTC, before any W row; the user's "Reuse W1 results where the configuration and data are
  demonstrably identical"):* `phaseW.sh` takes `ARMS`. The seed-81 pilot runs W1 on the server beside W0 and W2:
  the P2 study's seed-81 ORIG rows are made on the PC, and the time-limited solves (the hourly order MIQP stops at
  its limit in most hours, S8) differ between machines, so those rows are not demonstrably identical at 5 + 1; they
  are read as a cross-machine repeat. On seeds 82-86, W1 = the P2 study's ORIG rows from the server where they exist
  (`ARMS="W0 W2"`), else W1 runs. (The D + D3 plan below lists "W0 = ORIG": by the user's W definitions the
  reusable arm is W1 = D = ORIG, and W0 and W2 are the new arms; corrected in the plan at 5c12942.)
  *Stopped (14:14 UTC):* the pilot launched 13:28 (coordinator, the user's "Yes, launch W"). The user then chose to test
  the optimal version directly (OPT, below) and said "Stop W0 and W2": their chains were stopped by PID at 14:13; W1's
  chain runs on as OPT's control D. Rows kept: W0 at 8 + 0 (16 of 16), W2 at 8 + 0 (14 of 16); no other W0/W2 point.
  They are read only as an exploratory note at 8 + 0 beside W1, not as W's registered comparison.
- *Measures* at each point, pooled over the 96 and per set A / M: MAST accuracy and net meters; paired better /
  worse / equal and the sign test; right paths, meters behind cabinets, exact trees; exact cabinet lines; false and
  missed lines by size (meters) and by node degree (c); certified lines and wrong certificates (full check);
  runtime, solver status and gaps; at 5 + 1 probing cost and order hours. Mechanism, for every changed case: the
  difference is (a) a spurious line from a large candidate space kept out, (b) a true weak or terminal line kept out,
  (c) another search trajectory, or (d) a time-limited solve; whether the every-pass re-selection removes the false
  lines the price kept out elsewhere. Per search path: passes and stop reason; repeated topologies and cycles; H
  before and after each accepted step; the raw gain before the price; whether the price changed the acceptance
  (a node priced out, or the accepted line not the raw best); whether a line priced out in one scan later enters
  by another path (the vote pool, T_L^0, a swap, the Polish) and stays.
- *Criteria* (R1's, against W1 at each point): MAST at least -0.5 points, worse at most better + 2; right paths and
  meters behind cabinets each at least -1 point; exact trees at least -2; exact cabinet lines at least -1; false
  lines at most +3; certified lines at least -1; wrong certificates (full check) no increase; search-stopped trees at
  most +2; all cases complete. Better: comparable, a net MAST gain, more cases better than worse.
- *Decision rule* (fixed before any result): prefer W0 if comparable at all four points with no material loss in
  reliability or computing time (removing an unneeded mechanism is worth it). Otherwise prefer W2 over W1 if W2 is
  comparable at all four points with no material loss of terminal lines (one statistical reading). Keep W1 if W2
  materially harms true-line recovery while W0 adds too many false lines. A material trade-off is reported and the
  decision left open. A replacement needs a total 8 + 0 search time at most 1.5 x W1's. No tuning of 0.5, no
  intermediate thresholds, no further variants.
- *Predictions* (recorded before any W row; from the code and from earlier rows, not from W):
  1. Descent: in every arm each accepted step lowers the raw H (the price only filters admissions; the selection,
     swaps and Polish use raw H), so no topology repeats within a loop and no cycle occurs.
  2. W0: the re-selection removes a line only when the line no longer lowers the raw H. A line the price kept out
     (0 < raw gain <= w(c)) lowers the raw H when admitted, so once in it stays unless later lines make it redundant
     (S0: the every-pass re-selection removed 7 lines in 173 loops). Expected: more false lines at wide nodes than W1,
     as phase N's XDP at 8 + 0 (XD less the price: 8 false wide lines, gains 0.07-4.24 H, 95.4% against 98.6%, 1 / 8 /
     39); so W0 is predicted not comparable at 8 + 0. At 5 + 0 the sign is open: XDP's gains there came from prune's
     price, which D does not have.
  3. W2: on S0's 96 fixed day ends (6 days of data), 9 of D's 12 false lines sit at nodes of 3-9 children, but they
     are large (18-53 meters, gains far above w(c) <= 3.1 H there); 1,154 true lines sit at such nodes, and HA1 found
     weak true terminal lines (0 < gain < m) among the missing. Expected: W2 keeps out few false lines and some weak
     true terminal lines, mostly at 5 + 0 and 6 + 0; predicted at best comparable to W1, not better.
  4. Noise: at 5 + 1 the hourly order MIQP stops at its limit in most hours, so repeated days differ; differences
     within the W1-ORIG repeat are named as such.
- *Theory to state in the report.* W1 and W2 are search-stage multiplicity corrections: a threshold on the best of
  the 2^c - c - 2 unions tried at a node (the extended BIC's gamma ln of the candidates counted), applied when a line
  is generated. H itself is unchanged, so every step is a descent in H and the day end and certificates compare raw
  H. A global topology regulariser would add sum w(c) over the tree's nodes to H: every step (selection, Polish, the
  day end, the certificates) would see it, c would change as lines come and go, and lines from the pool or the
  leader would pay it too. Not tested here (the user: no global tree penalty).

**OPT, the optimal version tested directly (registered 2026-12-17 14:11 UTC, before any OPT row).** The user
(2026-12-17): "I think there will be some connections between the testing methods; The optimal is: No climb(D3) + New
penalty(P2) + General/No wide nodes penalty(W)"; "Maybe we can just test the optimal version, rather than step by step
check, it is a waste; refine and check code"; on the default node price: "General price, but remember to leave a
switcher for No node price"; "We need to run more quickly for these experiments, you can use server".
- *OPT* = D's loop with the general node price (arm W2: 0.5 ln(2^c - c - 2) at every node of 3 or more children,
  K = 9), the P2 line price (eta_s from the passive history: `PTID_ETA_HOURS=120` at the 5 + 0 start, the day, its day
  end; all hours at 8 + 0 and 6 + 0), VAL0's day with the intraday Climb off (D3: `START_CLIMB=0,SWITCH_CLIMB=0`), and
  D's day end through the same loop (`leader_fixed.py --dual --arms D --loop-arm W2 --certs`). Study code 8190842 with
  switches (`phaseW/phaseOPT.sh`); the new refined standalone (branch `exp/opt_standalone_20261217`, in progress) has
  these as its defaults and must reproduce these rows where the solves are proved.
- *Control:* D = the W pilot's W1 chain on the same server (ORIG, W1, VAL0's day with the Climb, D's day end), same 16
  cases of seed 81, the four points 8 + 0, 6 + 0, 5 + 0, 5 + 1. Seed 81 first; 82-86 only on the user's word.
- *Measures and criteria* as W's (above): MAST first (pooled, A / M, net meters, better / worse / equal, sign test),
  right paths, behind cabinets, exact trees and cabinet lines, false and missed lines by size and node degree,
  certified lines and wrong certificates (full check), runtime and solver status, at 5 + 1 cost and order hours; R1's
  comparable / better against D at each point. Differences resting on stopped solves are named (the hourly order MIQP
  stops at its limit in most hours, so 5 + 1 differences within S8's D0-vs-D0 spread are not read as effects).
- *Predictions:* P2 moves the line price by -0.28 to +0.71 H (PRELIMINARY.md), small beside W2's narrow-node prices
  (0.55-3.11 H); S8's seed 81 found D3's MAST equal to D0's; so OPT is expected comparable to D at 8 + 0 and 6 + 0, with
  any difference from W2 at nodes of 3-9 children (weak true terminal lines at risk), and at 5 + 1 within the noise.
  Not adopted, frozen or run on 93-94 without the user's word.
  *Run (2026-12-17):* launched 14:13 UTC (coordinator, the user's "Yes, launch OPT"). At 14:27 the user said "put all
  the effort to run opt first", so its steps after 8 + 0 go to `phaseW/phaseOPT2.sh` (9ea84af). Same commands and rows,
  run side by side where they do not depend on each other. W0 and W2 of the W pilot were stopped at 14:13.
  *Interim, 8 + 0 and 6 + 0 (2026-12-17 15:27 UTC; rows `phaseW/d{8,6}_{OPT,W1}_s81.jsonl`, table
  `phaseW/OPT_interim_x0.md`; the 5 + 1 day and its end are still running):*
  8 + 0: OPT's 16 trees are identical to D's (MAST 96.9% both; cabinet lines 18 / 20, certified 8; extra lines 2;
  mean 15 vs 16 minutes); the only trace of the change is one false line fewer added and then dropped by the passes.
  The wrong-certificate full check: 1 false cabinet line, 0 certified wrong. 6 + 0: 15 of 16 trees identical; on
  M1_1 s81 OPT keeps 49 of 52 meters against D's 52 (exact): it misses the true cabinet line (10, 11, 12), so 40
  meters take a wrong path and one false line stays (pooled MAST 98.1% vs 98.4%; cabinet lines 15 vs 16; sign test
  0 / 1 / 15). Every search solve of that case is proved on both sides (only OPT's certificate scan stopped), so it is
  not solver noise. The true line was a candidate in both of OPT's passes, raw gain 1.67 then 2.42 H, and W2's node
  price at its node of 7 then 8 children (2.39 then 2.75 H) turned it away; D, with no price at nodes of 9 or fewer
  children, added it at 2.14 H. P2 lowers that gain by 0.47 H here (beta 7.43 vs ORIG 6.96), but W2 alone would have
  turned it away: the registered risk (a weak true line at a node of 3-9 children). The 6 + 0 wrong-certificate full
  check: 5 false cabinet lines, 0 certified wrong.
  The W pilot's stopped arms at 8 + 0 (exploratory, ORIG): W2 = W1 on its 14 cases (its 2 missing include M2p_1);
  W0 (no node price) differs from W1 on 2 cases, M0_1 (-14 meters, one false line) and M2p_1 (+23, both cabinet lines
  found where W1 finds none): 1 better / 1 worse.
  *Result, seed 81, all four points (2026-12-17 21:10 UTC; rows `phaseW/{starts,x5}_{OPT,W1}_s81.jsonl`,
  `end_{OPT,W1}_s81.json`; report `phaseW/OPT_REPORT_s81.md` by `opt_report.py`; MAST first):*
  - 8 + 0: OPT = D on 16 of 16 trees (96.9%). 6 + 0: 15 of 16; M1_1 -3 meters (W2's node price, the logged gains above).
  - 5 + 0 start: OPT 93.7% (933 / 996) against D 94.7% (943 / 996), better 0 / worse 4 (sign test p = 0.06); R1: not
    comparable (MAST, right paths -1.8 pt, behind cabinets -1.6 pt, exact trees -3). The four cases, by the gain log
    of a PC re-run of OPT's 5-day search (`d5_OPT_mech_s81.jsonl`; all four trees equal the server's starts):
    A1_1 (-5) W2's node price (terminal lines at a 6-child node, raw gain 0.4-1.6 H against w = 2.01 H, and at a
    7-child node, 1.0 H against 2.39 H); M0_1 (-1) and M1_1 (-2) P2's line price (no node of their size shows a
    positive gain under P2, whose line price is 0.63 and 0.47 H above ORIG's there; every search solve proved);
    M2s_1 (-2) most likely the line price too (P2 +0.19 H; one line-generation solve stopped on OPT's side).
    OPT-W0's start (no node price, P2) loses the same three line-price cases and keeps A1_1, which agrees. So at 5
    days of data P2's line price, not only W2, turns weak true 3-meter lines away; at 6 + 0 the M1_1 line beat the
    line price but not W2.
  - 5 + 1 (each arm's own D day end): OPT = D on 16 of 16 trees: 99.9% (995 / 996), 20 / 20 cabinet lines, 15 exact,
    0 false lines; certified 10 against 8 (A1_1 +1, M2p_0 +2, M2p_1 -1: different probing days; S8 saw differences
    of this size between repeats of one arm); R1: comparable, not better. The day's own end (VAL0's; diagnostic):
    OPT 993 against D 995 (A1_1: one cabinet line missed, a false 38-meter line kept), which D's end recovers. Full
    wrong-certificate check: 0 certified wrong at every point in both arms. Probing: 579 against 561 CNY a day, 369
    against 370 order hours; OPT's days 34 against 48 minutes on average (no intraday Climb). Solver: OPT's start
    stopped 9 line-generation and 9 swap node solves (D 8 and 6), none on A1_1, M0_1 or M1_1.
  - Reading: on seed 81 OPT ends the 5 + 1 rung exactly where D does; its passive starts are weaker, from W2's node
    price (A1_1; M1_1 at 6 + 0) and from P2's line price at 5 days (M0_1, M1_1, likely M2s_1). Seeds 82-86 (running)
    decide. Not adopted.

**OPT-W0, the optimal version without the node price (registered 2026-12-17 15:37 UTC, before any OPT-W0 row).** The
user (2026-12-17): "General price, but remember to leave a switcher for No node price"; after OPT's 6 + 0 loss on
M1_1 s81, where W2's node price turned away a true line: "ok, remember to test W0".
- *OPT-W0* = OPT with arm W0 in place of W2: D's loop with no node price anywhere (`node_gamma = 0`, K = 9), the P2
  line price (as OPT: eta from the passive history on the 5 + 1 rung, all hours at 8 + 0 and 6 + 0), VAL0's day with
  the intraday Climb off (D3), and D's day end through the W0 loop (`leader_fixed.py --dual --arms D --loop-arm W0
  --certs`). Study code 8190842 in `~/Topo_W` with switches (`phaseW/phaseOPTW0.sh`). Seed 81's 16 cases at 8 + 0,
  6 + 0, 5 + 0, 5 + 1. Seeds 82-86 only on the user's word.
- *Comparisons:* case by case against OPT (the node price alone: W0 vs W2 under P2 and D3) and against D (the W pilot's
  W1 chain), all on the same server. Measures and R1's criteria as OPT's, MAST first, with the solver check; a
  difference is traced to the node where it arises (W's per-node gain log: raw gain, price, priced out).
- *Run order:* the 5 + 1 path first (starts, day, checks, D's day end, the day's wrong-certificate check), then 8 + 0,
  6 + 0 and their check; 14 workers while OPT or the W pilot runs (their peak is 48 slots, so OPT never waits for
  this run, the user: "put all the effort to run opt first"), then 16.
- *Predictions:* at 6 + 0 W0 keeps M1_1's true line (10, 11, 12) as D does (raw gain above zero once no node price
  applies); at 8 + 0 the ORIG W0 rows of the W pilot differ from W1 on M0_1 (-14 meters, one false line) and M2p_1
  (+23, both cabinet lines), so under P2 the same two cases may move. Not adopted, frozen or run on 93-94 without the
  user's word.
  *Run:* launched 2026-12-17 17:04 UTC by the coordinator on the user's "test it" (coordinator session); preflight
  passed (14 tests); `~/runs/W/chain_OPTW0_s81.log`.
  *Result, seed 81, 5 + 0 and 5 + 1 (2026-12-17 22:33 UTC; rows `phaseW/{starts,x5}_OPTW0_s81.jsonl`,
  `end_OPTW0_s81.json`; three-arm report `phaseW/OPT_REPORT_s81.md`; MAST first):*
  - 5 + 0 start: OPT-W0 95.8% (954 / 996) against D 94.7% (943) and OPT 93.7% (933); against D better 3 / worse 4:
    M2p_1 +21 (both cabinet lines, as the W pilot's W0 at 8 + 0), M0_0 +2, M2s_0 +1; M1_0 -8, M2s_1 -2, M1_1 -2,
    M0_1 -1 (the last three are P2's line-price losses that OPT has too). R1 against D: comparable, not better.
  - 5 + 1, the day's own end (VAL0's, diagnostic): OPT-W0 = D on 16 of 16 trees (995 / 996); certified 11 against 8.
  - 5 + 1, D's day end (registered): OPT-W0 97.9% (977 / 996) against D and OPT 99.9% (995); better 0 / worse 2:
    M0_1 and N0_1 46 of 55 each. On both, the W0 loop's first pass adds the same false 14-meter line under the root
    (16 children): raw gain 0.98 and 1.91 H after P2's line price, against the wide-node price of 4.56 and 3.63 H that
    D's loop (W1) and OPT's (W2) charge there; both keep path N, so the loop made the tree. No solve stopped on these
    cases. R1 against D: not comparable (MAST -18, right paths -2.8 pt). Full wrong-certificate check: 0 certified
    wrong (day 0 / 0, start 0 of 9 false cabinet lines; D's end 0 on 2 trees).
  - Probing: 561 CNY a day (D 561, OPT 579); 359 order hours; 42.5 minutes a day.
  - Reading: removing the node price helps the 5-day start where a cabinet line hides behind a wide node (M2p_1) but
    takes away the guard against weak false merges at the root, which the day-end loop then adds (M0_1, N0_1; the W
    pilot's 8 + 0 W0 row also lost M0_1, to one false line, not yet traced). OPT's general price keeps the guard and loses true
    3-meter lines at 4-8-child nodes instead (A1_1; M1_1 at 6 + 0). Neither is better than D on seed 81. Not adopted.
  *8 + 0 and 6 + 0, seed 81 (2026-12-17 22:59 UTC; rows `phaseW/d{8,6}_OPTW0_s81.jsonl`, chain exit 0 22:55;
  tables `phaseW/OPT3_d{8,6}_s81.md`):* MAST OPT-W0 / OPT / D: 8 + 0 97.8 / 96.9 / 96.9% (OPT = D on 16 of 16 trees;
  OPT-W0 M2p_1 71 against 48, both cabinet lines of 22 and 31 meters where D keeps one false 51-meter line, and N0_1
  41 against 55); 6 + 0 96.7 / 98.1 / 98.4% (OPT-W0 M0_1 and N0_1 46 against 55, M2s_1 +1; OPT M1_1 -3). Every
  OPT-W0 loss on seed 81 (6 + 0, 8 + 0 and D's day end) is the same false line under the root, 5-8, 13-17, 25, 26,
  52-54 (14 meters; with 35-39 at 8 + 0), which the wide-node price of D and OPT keeps out. Wrong-certificate full
  check: 0 certified wrong (1 and 6 false cabinet lines at 8 + 0 and 6 + 0).

**OPT, OPT-W0 and D on seeds 82-86, and SB under P2 (registered 2026-12-17 17:38 UTC, before any row of these runs).**
The user (coordinator session, relayed 17:21): "keep testing and running, keep the server busy". OPT's and OPT-W0's
registrations run seeds 82-86 only on the user's word, so this launch needs the user's own yes to it in the coordinator
session.
- *Arms,* exactly as on seed 81 (the same commands; study code 8190842 in `~/Topo_W`): OPT, OPT-W0, and D = the W
  pilot's stage 2 W1 (VLPE, ORIG, VAL0's day with the Climb, D's day end through the W1 loop; no P2 study ORIG rows of
  these seeds exist on the server, so D runs here, as W's amendment of 13:26 says). The 80 cases of seeds 82-86 (8
  layouts x 2 per seed) at 8 + 0, 6 + 0, 5 + 0, 5 + 1; with seed 81's 16 rows, the 96 development cases.
- *SB under P2:* the rule "every x + 0 run of the proposed method gets the best builder and SB on the same cases and
  days". SB (`main_cases` arm SB: Algorithm 1 without the node MIQP) under `PTID_PENALTY=p2` at 8 + 0 and 6 + 0 on seeds
  81-86 (96 cases), beside OPT and OPT-W0. The best builder is price-free and is in every d8/d6 row.
- *Queue* `phaseW/phaseOPT86.sh`: one chain per arm (OPT, OPT-W0, D, SB-P2), steps one at a time, the passive points
  first (as W's stage 2), then the 5 + 0 starts, the 5 + 1 day, the participants and switch checks, D's day end, and
  the wrong-certificate full checks. Workers per step min(20, free slots), at least 8, within 62 busy processes and
  load 64, so no solve is slowed by an oversubscribed box (worker counts change no row). Seed 81's queues keep
  priority: a step here does not start while a seed-81 queue waits for slots. Pause: `~/runs/W/.stop_opt86`.
- *Readings,* as OPT's and OPT-W0's (MAST first, then right paths, behind cabinets, exact trees and cabinet lines,
  false and missed lines, certified lines and wrong certificates, runtime and the solver check; R1's criteria against
  D at each point), pooled over the 96 and per set A / M: OPT vs D, OPT-W0 vs D, OPT vs OPT-W0 (the node price alone
  under P2 and D3), SB-P2 and the best builder beside at 8 + 0 and 6 + 0. No new arm; not adopted, frozen or run on
  93-94 without the user's word.
  *Run:* launched 2026-12-17 19:26 UTC by the coordinator on the user's "Yes, launch the 82-86 runs" (coordinator
  session); preflight passed (14 tests). `CHAINS="OPT OPTW0 SBP2"`: the P2 study's ORIG chain runs seeds 82-86 on the
  same server (`~/Topo_P2` at 805c6c3, `phaseP2.sh`), and it is D here (W's amendment of 13:26), so no second D runs.
  Logs `~/runs/W/chain_{OPT,OPTW0}_s8286.log`, `chain_SBP2_s8186.log`.
  *Amendment (2026-12-17 22:40 UTC, before any row of D at 8 + 0 or 6 + 0 on seeds 82-86):* the P2 study's ORIG chain
  (`~/runs/P2/chain_orig.log`) runs only the 5 + 0 starts, the 5 + 1 day and D's day end, so it gives D no 8 + 0 or
  6 + 0 rows on seeds 82-86, and no such rows of arm W1 (VLPE under ORIG) exist from earlier phases. The readings above
  need D at every point, so the rest of the W1 chain runs as registered (arms line): arm W1 under `PTID_PENALTY=orig` at
  8 + 0 and 6 + 0 on the 80 cases and their wrong-certificate check, by `phaseW/phaseOPT86D.sh` (a copy of
  `phaseOPT86.sh` with that chain's other steps removed; same commands, slots, seed-81 priority, lock and pause file;
  rows `~/runs/W/d{8,6}_W1_s8286.jsonl`). Until they exist the 8 + 0 and 6 + 0 readings are OPT against SB-P2 and
  the builders only. Measured 22:36 UTC: OPT at 8 + 0 over the 96 cases 98.3% MAST (A 98.8%, M 97.7%), 103 of 120
  cabinet lines; SB-P2 57.0% (A 57.9%, M 56.0%), no cabinet line (its earlier ORIG rows: 56.5-59.0%); the best
  builder per case, chosen with the truth, 17.5%; OPT better than SB on 76 cases, worse on none (p = 1.3e-23);
  2676 of 2698 node MIQPs proved (22 stopped, on 15 trees). No new arm; nothing adopted.
  *8 + 0, every arm over the 96 cases (measured 2026-12-18 01:03 UTC; table `phaseW/W4_d8_s8186.md`; D's rows of
  seeds 82-86 from `phaseOPT86D.sh`):* MAST OPT 98.3% (5872 of 5976 meters), D 98.0% (5859), OPT-W0 96.8% (5786),
  SB-P2 57.0%, the best builder per case (chosen with the truth) 17.5%. Exact trees = every meter kept, every path
  right, no false line.
  - OPT vs D: better on 2 cases (A2p_1 s83 74 vs 65 and M2p_1 s83 72 vs 63 meters: both cabinet lines exact where D
    keeps one false line), worse on 3 (M2p_0 s84 70 vs 72, M2s_1 s84 66 vs 68, M2s_1 s86 67 vs 68), equal on 91; net
    +13 meters. On all five OPT-W0 equals D, and OPT-W0 differs from OPT only by the node price, so these differences
    come from OPT's node price, not from P2's line price. Right paths 90.8% vs 90.5%, behind cabinets 83.9% vs 83.2%,
    exact trees 68 vs 69, false lines 19 vs 21, cabinet lines 103 vs 103, certified 60 vs 62 (A2p_1 s83, M2p_0 s84),
    trees with a stopped node MIQP 15 vs 15. R1 against D: every criterion holds but certified (-2, limit -1). Solver:
    the M2p_1 s83 gain rests on stopped solves (2 in each arm, gaps 144-229 H); the other gain and the 3 losses are
    proved.
  - OPT-W0 vs D: better on 4 (A2p_1 s84 +22 and M2p_1 s81 +23, both cabinet lines found where D keeps a false line;
    A1_0 s84 +2; M2p_1 s85 +1 meter in MAST, but 0 of 2 cabinet lines and 3 false lines against D's 2 and 0), worse on
    8 (A1_0 s82 -13, A2s2_0 s85 -8, M0_0 s82 -16, M0_0 s83 -27, M1_0 s85 -9, M1_1 s82 -7, N0_0 s83 -27, N0_1 s81 -14),
    each with one false line where D has none (on seed 81 that line was a merge under the root that the wide-node
    price keeps out; not yet traced on 82-86); net -73 meters. Right paths 88.9%, exact trees 65, false lines 30,
    cabinet lines 105, certified 62. R1 against D fails on MAST, worse > better + 2, right paths, exact trees and false
    lines. Two losses (M0_0 s83, N0_0 s83) have a stopped solve in OPT-W0 (gaps 20 and 11 H, above m).
  - OPT vs OPT-W0: better on 10, worse on 7 (p = 0.32).
  - SB-P2: OPT and D better on 76 cases, worse on none; OPT-W0 better on 74, worse on 5.
  - Solver: node MIQPs proved OPT 2676 of 2698, D 2687 of 2710, OPT-W0 2657 of 2674; 15 trees with a stopped solve in
    each arm. Wrong certificates on 82-86: the full checks run at the chains' ends (seed 81: none).
  *6 + 0, OPT and SB-P2 over the 96 cases (measured 01:03 UTC; `phaseW/OPT_SB_d6_s8186.md`):* OPT 97.1% (A 98.4%, M
  95.9%), 88 of 120 cabinet lines, 34 certified, 38 false lines; SB-P2 54.1% (A 55.1%, M 53.1%), no cabinet line; the
  best builder 16.1%. OPT better than SB-P2 on 81 cases, worse on none (p = 4e-25). Solver: 3501 of 3567 node MIQPs
  proved (66 stopped, on 31 trees). D's and OPT-W0's 6 + 0 rows on 82-86 are still running. No new arm; nothing
  adopted.
  *6 + 0, every arm over the 96 cases (measured 2026-12-18 02:30 UTC; `phaseW/W4_d6_s8186.md`; phaseOPT86D ended
  02:09 UTC, exit 0):* MAST D 97.7% (5836 of 5976 meters), OPT 97.1% (5805), OPT-W0 96.9% (5793), SB-P2 54.1%, the
  best builder 16.1%. Here D leads.
  - OPT vs D: better on 2 (M0_0 s84 +6, every solve proved; M2p_0 s84 +2), worse on 8 (M2p_1 s84 -23, M2p_1 s86 -4,
    M1_1 s81 -3, M2p_0 s82 -2, M2p_1 s82 -2, M2s_0 s84 -2, M2s_1 s84 -2, M2s_1 s86 -1), equal on 86; net -31 meters
    (p = 0.055). Right paths 81.6% vs 83.4%, behind cabinets 68.8% vs 72.2%, exact trees 50 vs 53, false lines 38 vs
    36, cabinet lines 88 vs 91, certified 34 vs 35, trees with a stopped node MIQP 31 vs 30. R1 against D fails on MAST
    (-0.52%, limit -0.5%), worse > better + 2, right paths, behind cabinets, exact trees and cabinet lines.
  - Solver: 7 of the 8 losses have a node MIQP stopped by its limit in one arm or both; the largest, M2p_1 s84, has 12
    stopped in OPT against 4 in D (gaps 20-349 H). On the 63 cases where every node MIQP proved in both arms, OPT is
    better on 1 and worse on 1 (M2s_1 s84, -2).
  - The source, read through OPT-W0 (P2 without the node price): on 6 losses (M1_1 s81, M2p_0 s82, M2p_1 s82, M2p_1
    s86, M2s_0 s84, M2s_1 s84) OPT-W0 equals D, so they come from OPT's node price; on M2s_1 s86 OPT-W0 equals OPT
    (P2); M2p_1 s84 from both (D 70, OPT-W0 61, OPT 47). The gains: M0_0 s84 from the node price, M2p_0 s84 from P2.
    OPT's M2p_1 s86 tree is XD's 6 + 0 tree of phase M (meter 28 right, the lateral 53-57 on the wrong cabinet line).
  - OPT-W0 vs D: better on 5, worse on 9, net -43 meters; 7 of the 9 losses carry one false line more than D (A1_0
    s82, A2s2_0 s85, M0_0 s83, M0_1 s81, N0_0 s83, N0_0 s84, N0_1 s81). False lines 42 vs 36, cabinet lines 94 vs 91,
    certified 37 vs 35, exact trees 51 vs 53. R1 fails on MAST (-0.72%), worse > better + 2 and false lines.
  - SB-P2: D better on 81 cases, worse on 1; OPT 81 / 0; OPT-W0 77 / 7. Node MIQPs proved: D 3496 of 3553, OPT 3501 of
    3567, OPT-W0 3466 of 3515.
  *Wrong certificates, D on seeds 82-86 (full check, `chain_W1_s8286.log`):* 8 + 0: 17 false cabinet lines, 1
  certified; 6 + 0: 25 false, none certified; controls 0 / 0 and 1 / 0. The certified one is the known case, not a new
  one: M2p_1 s86 at 8 + 0, the 21-meter line without meter 28 (gaps 9.05, 4.88). D's tree there equals E11's X240 tree
  line for line (`phaseH/e11_8d.jsonl`), and the same line was certified for X240, XSF, XD, X0F, VAS and K = 100
  (investigated 58388b2, meter 28 moved by meter noise; reported as measured on the user's word, 2026-12-10). Checked
  by a workflow of two independent readers and an adversarial checker (2026-12-18 ~02:45 UTC, read-only):
  - OPT and OPT-W0 build the identical 8 + 0 tree on this case, so they hold the same false line; their own checks
    (under P2) run at their chains' ends. P2's line price is higher there (beta 8.016 vs 7.602), so P2 could only lose
    this certificate, apart from solver slack; the 4.88 move keeps the line count, so the price does not change it,
    and the 9.05 flip gap is far above m: the line is most likely certified again. At 6 + 0 D and OPT-W0 keep the same
    false line uncertified; OPT's 6 + 0 tree has no such line.
  - The same 21 / 32-meter pattern (meter 28 on the wrong line) is in M2p_0 s83 and A2p_1 s86 at 8 + 0, identical in
    the three arms; D's check certified neither.
  - The certificate's price comes from the checking process's environment (`PTID_PENALTY`, `PTID_ETA_HOURS`, read at
    import), not from the row's recorded `penalty`. The queues set it per arm (`phaseOPT86.sh` line 137,
    `phaseOPT86D.sh` line 108; the x + 0 checks without the 5-day horizon, the x5 check with it), so the rows' checks
    are right; a check run by hand from the main checkout would use ORIG's price without warning. The node price
    never enters the certificate; the line price enters the flip gap and any one-meter move that drops lines.
  No new arm; nothing adopted.


**WG and WS: OPT's node price moved from line generation to Re-selection (registered 2026-12-18 03:30 UTC, before
any code or row of these arms).** The user (2026-12-18): "Starting from OPT (P2 + W2), test whether moving the
node-price penalty from candidate generation to Re-selection improves the balance between structural discovery and
false-line suppression ... Do not change P2, introduce new tuning parameters, freeze a new method or use confirmation
seeds 93-94 yet."
- *Arms.* Everything is OPT's (P2, VLPE's loop, the swaps, the loop polish, VAL0's day with D3, D's day end with the
  arm's loop) except where the node price is charged. One new Settings field, `select_price`, whose default "" keeps
  today's code.
  - OPT-W0 = W0: no node price (existing rows).
  - OPT = W2: w_C = 0.5 ln(2^c - c - 2) at every node of c >= 3 children, charged in line generation (existing rows).
  - OPT-WG = W2 with `select_price` "gen": generation by W0's rule (any raw gain above PRICING_TOL; the scan's gamma 0);
    Re-selection charges each new line the price of its parent's width c at the scan that generated it.
  - OPT-WS = W2 with `select_price` "start": the same generation; c = the width of the line's parent node in the
    pass-start tree T_k.
- *Re-selection (both).* T_k = the pass-start tree, A_k = the lines generation added in the pass (at most 10, as now),
  P_k = T_k + A_k. Solve min over laminar T in P_k of H(T) + sum of w_C over C in T but not in T_k, with gamma 0.5 and
  the 3-children rule taken from W2 (no new value). The prices are fixed during the solve (the tree MIQP's and local
  search's existing per-line `extra`), and the starts are T_k and T_k + A_k. The result T' replaces T_k only if its
  penalised value is below H(T_k) by more than 1e-12 in crit units (the existing tolerance). Otherwise the pass keeps
  T_k, not T_k + A_k as W0-W2 do. With no addition (reselect_every), the solve is W2's unpriced one. The swaps and the
  loop polish follow unchanged and are price-free, as in OPT (a swap keeps the number of lines at its node).
- *Mathematical checks (recorded before any row; each becomes a test or a check on the logs):*
  1. Every charged line has c >= 3, because generation skips nodes of fewer than 3 children. So w_C >= 0.5 ln 3 =
     0.55 H > 0, and the prices are non-negative, as the tree MIQP requires.
  2. c_WS >= c_WG for every line. Lines added earlier in the pass only merge children of the parent, and a parent added
     in the pass lies strictly inside a T_k node with at least one more child. So WS never charges less than WG; the two
     are equal when no earlier line of the pass lies inside the line's T_k parent.
  3. An accepted change lowers H: pen(T') < H(T_k) and w >= 0 give H(T') < H(T_k), and the swaps and the polish only
     lower H. So H falls strictly whenever the tree changes, no tree repeats, and the passes end "stable" or at the
     8-pass limit, as now.
  4. At a proved Re-selection optimum, every new line pays its price given the rest of the selection:
     H(T' without C) - H(T') >= w_C, since removing C is feasible. W2 asks the same at generation, but given only the
     lines generated before C. The generation order enters W2's rule, WG's widths and the pool A_k of every arm; WS's
     prices depend only on T_k and C.
  5. Pass 0 of WG and WS generates W0's lines (the same first tree, gamma 0). With zero prices (a test-only gamma 0)
     the selection keeps what W0 keeps.
  6. Guard: `select_price` requires the revised Algorithm 1 with the selection on (select_loop, select,
     node_refinement). Otherwise the code raises an error, so WG and WS never run silently as W0.
- *Logging* (pass_log: the x + 0 rows, the starts and the day-end records):
  - per new line: c at generation, c at the pass start, the price charged and the other rule's price, the raw gain;
  - per pass: H(T_k), H(T_k + A_k), the selected tree's penalised value and H, the decision (selected or T_k kept),
    the new lines selected and rejected, the old lines dropped, and the selection's solver status;
  - the selection's crit and bound, which are penalised under WG and WS, are labelled as such.
- *Controls reused.* OPT's and OPT-W0's rows (8190842, ~/Topo_W, the same server), at all four points on seeds 81-86,
  are used only if W0 and W2 are unchanged at the new commit. That means: the new code runs only under `select_price`;
  the existing tests pass; and W2 and W0 reproduce their rows on two seed-81 cases at 8 + 0 where every solve proved
  (A1_0, A1_1), from the new commit on the same server.
- *Sequence.*
  1. This registration.
  2. The code on a new branch from 8190842, with tests and a review.
  3. Seed 81 on the server: WG and WS at 8 + 0 and 6 + 0 (16 cases each), with the W0/W2 reproduction. Then trace
     M2p_1, M2s_1, M1_1 and the false-line cases case by case. The false-line cases are those where OPT-W0 adds a false
     line OPT avoids, and those where OPT misses a line OPT-W0 finds.
  4. Once the implementation checks hold in every pass of seed 81's logs (checks 1-3 and the logged prices), the 96
     cases at 8 + 0, 6 + 0, 5 + 0 and 5 + 1 (D's day end with the arm's loop, as for OPT), from a new checkout into new
     output files.
- *Readings.* Paired case by case against OPT, with OPT-W0 beside, MAST first. Then exact cabinet lines, right paths,
  false lines, exact trees, certificates (wrong certificates by the full check), runtime, and solver status (the node
  MIQPs, and now whether the Re-selection MIQP proved or stopped). R1's criteria against OPT at each point decide
  "without sacrificing accuracy". Every material gain or loss is traced: 2 meters or more, or a cabinet line.
  Mechanism readouts:
  - discovery: of the cabinet lines OPT-W0 finds and OPT misses, how many WG and WS find;
  - suppression: of the false lines OPT-W0 holds and OPT avoids, how many WG and WS avoid;
  - order: per pass, the new lines with c_WG different from c_WS, the passes where the other rule's prices would
    change the decision, and the cases where WG's and WS's trees differ;
  - convergence: passes per run, stop reasons, passes that kept T_k, Re-selection MIQPs stopped, and the 10-line cap
    reached.
- *Judgement (the user's).* WG or WS is a more consistent and explainable formulation than OPT, without lost
  accuracy, if it meets R1 against OPT at every point over the 96 cases and its discovery and suppression readouts hold.
  Between the two, WS's prices do not depend on the generation order. No arm beyond WG and WS; nothing adopted, frozen
  or run on 93-94.
- *Code and checks before any row (2026-12-18 04:03 UTC).* Branch exp/wgs_select_price_20261218 from 8190842:
  9449f4b (Settings.select_price, identify.price_select, arms WG and WS, the priced record, tests) and ea6c5b7 (review
  follow-ups, logging and tests only). 75 tests pass on the PC (test_wgs_select_price 17, test_w_node_price,
  test_phase_r, test_xd_simplify_arms, test_leader_fixed, test_pool_pricing, test_solve_log); the standalone copy is
  regenerated with select_price folded off (its price() unchanged; check_equivalence --quick 5/5).
  - Review (3 reviewers, each with an adversarial verifier): no bug. W0, W1, W2 and every older arm are unchanged:
    asdict of all 64 arms equal at both commits apart from the new field; the default price() is byte-identical; the
    search-sharing groups are unchanged (WG, WS each run their own search). Checks 1-4 hold in the code (check 2 also
    by a stub check of 13,949 random lines: 0 violations, 6,878 strict). Every tree change lowers H strictly, so no
    tree repeats and the passes cannot oscillate; the fallback follows price()'s conventions; a stopped Re-selection
    is still sound (T_k is a start, the test is on the returned tree's penalised value).
  - Two risks, both readings, not code: (a) generation ranks by raw gain under the 10-line cap, so a pass whose 10
    lines all fail their prices keeps T_k and can stop "stable" while a paying line beyond the cap was never
    generated (W2 ranks by net gain). Measured in the controls: no W0 or OPT pass reached the cap at 8 + 0 or 6 + 0 on
    any of the 96 cases (at most 9 lines); the rows now flag it (priced.cap_reached). (b) The other rule's decision is
    not solved: the rows hold the other rule's penalised value of the generated and the selected tree
    (other_accepts_selected), a sufficient sign that a decision could change; its own optimum needs an offline
    re-solve, done only for traced cases.
  - Readings: check 5 is exact at proved Re-selections (WG and WS give the solve T_k as a second start); a difference
    from OPT on a case whose Re-selection MIQP stopped rests on an unproved solve. For WG and WS a pass's "added" are
    the lines generated without a price and "removed" includes the new lines the prices rejected; the readouts use
    priced.selected_new, rejected_new and dropped_old. The trace's reselect crit and bound are penalised (labelled).
- *Seed-81 queue:* phaseW/phaseWGS.sh (PART=s81: WG and WS at 8 + 0 and 6 + 0, 16 workers at most, their
  wrong-certificate check, and the W0/W2 reproduction on A1_0 and A1_1 at 8 + 0; PART=full: the 96-case extension,
  run only after the seed-81 checks are reported), from ~/Topo_WGS at ea6c5b7 into ~/runs/WGS.
- *Controls reproduce (2026-12-18 04:28 UTC).* phaseWGS.sh PART=s81 launched 04:06 UTC by the coordinator (preflight
  passed, 63 tests on the server). REPRO (W2 and W0 at 8 + 0 on A1_0 and A1_1 of seed 81, from ea6c5b7 on the same
  server; phaseW/d8_{W2,W0}repro_s81.jsonl, chain_REPRO_s81.log): against OPT's and OPT-W0's rows from 8190842
  (phaseW/d8_OPT_s81.jsonl, d8_OPTW0_s81.jsonl) every compared field is identical on all four runs: the tree, cabinet
  lines found and certified, the certificate gaps, F1, false lines, the stop, every pass's lines, trees and H at each
  stage, the Re-selection's status, the first tree and its score, and every node MIQP's status (28-29 solves, all
  proved); the W0/W2 rows hold no priced record and no penalised label. Only the minutes differ (5.8-6.3 against
  5.3-6.3). OPT's and OPT-W0's rows are therefore reused as the controls, as registered.
- *8 + 0, seed 81 (16 cases; 2026-12-18 05:35 UTC; phaseW/WGS_d8_s81.md by wgs_report.py; rows
  phaseW/d8_{WG,WS}_s81.jsonl).* MAST: WG 99.2% (988 of 996), WS 99.2% (988), OPT 96.9% (965), OPT-W0 97.8% (974).
  Cabinet lines 20/20, 20/20, 18/20, 20/20; right paths 98.4%, 98.4%, 93.5%, 96.5%; behind cabinets 97.1%, 97.1%,
  88.2%, 97.1%; false lines 1, 1, 2, 2; exact trees 11, 11, 11, 10; certified 8 in every arm, on the same cases. Against
  OPT, WG and WS are 1 better, 0 worse, 15 equal (+23 meters) and meet every R1 criterion. WG's and WS's final trees are
  identical on all 16 cases; they equal OPT-W0's on 15 (all but N0_1) and OPT's on 15 (all but M2p_1).
  - Check 5 on the rows: all four arms start from the same proved first tree, and WG's and WS's pass-0 generated lines
    equal OPT-W0's line for line on all 16 cases. Checks 1-3 hold in every logged pass (40 priced lines per arm,
    c_start >= c_gen >= 3, 18 with c_gen < c_start; charges as registered; H never rises; every change lowers H).
  - M2p_1 (discovery; OPT 48 of 74 meters, no cabinet line, the false F51 = both cabinet lines merged less meters 52 and
    61; WG, WS and OPT-W0 71 of 74, both cabinet lines, identical at every stage). All four arms run identically up to
    pass 0, scan 2 (F51 from the 25-child root MIQP, stopped in every arm; T3[58-60]). There OPT's generation price
    refuses F28 (raw 2.68 H, price 5.89 H at c = 17) on a proved solve (gap 0.56 H: no line at that node gains more than
    3.24 H) and generation stops; in pass 1 it refuses F24 (CAB22 + 2 meters, 2.86 against 5.55 H). Under W0's rule
    F28 is added, and F21 (CAB22 less meter 48) then gains 12.29 H at the narrowed 9-child node. The Re-selection drops
    F51, F2[58,59] and F6 and keeps T3, F28 and F21 (H 7192.61 against 7270.77 for T_k; penalised 7207.85 in WG,
    7218.60 in WS: the price never binds, and OPT-W0's unpriced selection picks the same tree); a swap (F28 to CAB31 +
    meter 48) and one polish move (meter 48 to [45,46,47]) then give both exact cabinet lines (H 7165.72). By MAST, 20
    of the 23 meters come from the selection, 2 from the swaps and 1 from the polish. So the split from OPT rests on
    OPT's generation price at a proved solve; WG and WS keep W0's discovery because their price moves to a step where
    the lines are judged together. Fitter check (no MIQP, OPT's final tree on the rebuilt model, H reproduced exactly):
    F51 replaced by CAB31 alone +7.21 H, by CAB22 alone +8.59 H, by both -27.88 H (= WG's tree). No one-line swap
    improves OPT's tree; the better tree is reached only by the two-line move that unpriced generation plus a joint
    Re-selection make, so OPT's stopped root swaps of F51 (gaps 62-96 H) could not have repaired it.
  - N0_1 (suppression; OPT-W0 41 of 55 with a false 19-meter line at the 16-child root, raw gain 0.08 H). WG and WS
    generate the same line and the Re-selection rejects it (5.55 H charged; penalised generated tree 5.46 H above T_k);
    the pass keeps T_k and the run stops after it: OPT's exact tree. The node MIQP's own gap there is 0.43 H, so any node
    price above 0.51 H rejects every union at that root: this case cannot separate WG, WS and OPT.
  - Shared by all four arms (8 meters each; data and P2 line-price effects, never a candidate any price reaches): A1_0
    and M1_0 T3[37-39] missing (first tree holds T4[37-40]); M2s_0 T3[54-56] dropped by the pass-0 Re-selection in every
    arm; M2s_1 F2[60,61] from the first tree in place of T3[60-62] (T_k lines are never charged); M2p_1 T4[49-52]
    missing (a proved MIQP: at least 5.05 H worse at 8 days).
  - Order: widths differ in 10 of 15 priced passes. In A2p_1 pass 0 the two rules selected different trees (WG kept
    F36 = CAB31 + 5 meters, charged 3.11 H at its narrowed generation node though its raw gain was 1.99 H; WS charged it 6.93 H
    and rejected it; WS kept F26 instead); the swaps brought both to the same exact tree. The logged other-rule flag
    (other_accepts_selected) did not show this pass: it only asks whether the other prices would also accept the
    chosen tree. Lines selected although their raw gain at generation was below their own charge: F28 in M2p_1 (both
    rules; the joint move above) and F36 in A2p_1 (WG only; a substitution for F26, same final tree).
  - Convergence and solver: every WG/WS run stopped "stable", 1.88 passes on average (OPT 1.88, OPT-W0 1.94); one pass
    per arm kept T_k (N0_1); the 10-line cap was never reached (at most 5 lines priced in a pass). Node MIQPs proved:
    WG 480/484, WS 481/484, OPT 493/500, OPT-W0 488/491; every Re-selection MIQP proved (their local-search starts hit
    their limit in 13-17 selections per arm). All stopped node MIQPs are in A2p_1 and M2p_1; M2p_1's F51 comes from a
    stopped root MIQP in every arm, so the discovery path itself rests on that unproved solve.
  - Runtime: mean minutes per case WG 15.6, WS 16.0, OPT 14.5, OPT-W0 15.2 (WG/WS slower than OPT on 15 of 16 cases,
    +2.0 / +2.4 min without M2p_1). OPT's rows come from another period: REPRO took 0.4-0.7 min more than OPT's rows
    with identical trees, so about a third of the gap may be load, not method.
  - Reading at 8 + 0: on seed 81 WG and WS keep OPT-W0's discovery (M2p_1) and OPT's suppression (N0_1); two cases,
    one seed. 6 + 0 is next (OPT's losses there: M1_1, M2s_1 and the M2p_1 cases on other seeds).
- *6 + 0, seed 81 (16 cases; 2026-12-18 06:47 UTC; phaseW/WGS_d6_s81.md by wgs_report.py; rows
  phaseW/d6_{WG,WS}_s81.jsonl; traced and audited by four independent agents, every number rechecked on the rows).*
  MAST: WG 98.1% (977 of 996), WS 97.9% (975), OPT 98.1% (977), OPT-W0 96.7% (963). Cabinet lines 15/20, 14/20,
  15/20, 16/20; right paths 83.0%, 79.0%, 83.0%, 84.6%; behind cabinets 71.2%, 64.5%, 71.2%, 78.6%; false lines 5, 6,
  5, 6; exact trees 9, 8, 9, 9; certified 3, 3, 3, 4; certified wrong 0 in WG and WS (chain logs). WG's final trees
  equal OPT's on all 16 cases, WS's on 15 (not A1_1). Against OPT: WG 0 better, 0 worse; WS 0 better, 1 worse (-2
  meters). R1: WG fails only "node MIQPs stopped" (14 against 8, +6 > +2); WS fails right paths (-4.0 points) and
  behind cabinets (-6.7 points), both from A1_1 alone, and stopped (13, +5).
  - Suppression kept (M0_1, N0_1; OPT-W0 46 of 55 each with the same false 14-meter line at a 16-child node, raw
    1.17 and 1.23 H on proved solves): WG and WS generate it in both passes and the Re-selection rejects it (5.55 H;
    WS 6.58 and 6.24 H in pass 0); pass 1 keeps T_k. Margins of at least 4.3 H: suppression separates no arm but OPT-W0.
  - Discovery not kept (M1_1, OPT-W0 52 of 52 with CAB37; M2s_1, 68 of 68). M2s_1: T4[30-33] gains 2.94 H in the
    selected tree against 3.81 H under both rules in both passes; a single line, nothing depends on it. M1_1:
    T3[10-12] gains 2.3828 H in WG's selected tree against 2.3896 H (short by 0.0068 H; exact for every tree that keeps
    F36, from OPT-W0's proved selection over the same pool; other trees rest on WG's 0.26 H gap), 3.51 H short in WS,
    0.33 H short in pass 1 under both. OPT-W0 reaches CAB37 only by a price-free swap F36 -> CAB37 (+0.057 H, proved)
    after T3 is in (without T3 the swap loses 0.45 H). T3 and CAB37 together are super-additive (+0.51 H), but CAB37
    is never in a Re-selection pool (the proved root MIQP returns F36), so no reachable move pays. The price level, not
    its timing, blocks these lines; at 8 days the same T3 gains 11.0 H and every arm keeps it (H grows with the days,
    w_C does not).
  - WS's loss (A1_1: 50 of 52, cabinet line lost, false F38 = CAB37 + meter 11). Pass 0 generates CAB37, F6 and
    T3[10-12], T3 last, inside the first tree's false F47 narrowed to 6 children. WG charges T3 2.01 H (c_gen 6) and
    keeps it; WS charges 5.89 H (c_start 17, the width of F47 in T_k, a node the same Re-selection drops) against its
    joint gain of 5.32 H and rejects it (margin 0.57 H). Meters 10-12 stay at the root, and WS's first swap (proved)
    makes F38 for 0.12 H; F38 crosses T3, so no later step restores it. Fitter (no MIQP; every logged H reproduced):
    WS's final tree with CAB37 and T3 restored is WG's final tree, the true tree, 5.07 H lower. All deciding solves
    proved. A price at the selected tree's own width (the root, c 7: 2.39 H) would keep T3, but neither registered
    rule prices that width (it depends on the selection; not tested, a new rule would need the user's word).
  - Order: the rules select differently in one pass at each point (6 + 0 A1_1 T3, 8 + 0 A2p_1 F36), both lines
    generated inside a narrowed false node that the selection drops (c_gen << c_start); WS never keeps a line WG
    rejects. other_accepts_selected missed both: it only re-prices the chosen tree.
  - Lines kept below their own charge at 6 + 0: 12 arm-instances, 7 lines, every one a replacement at the same node (of
    a pass-start line it contains or sits inside, or a rejected new line), worth 6.7-13.2 H. Except A2p_1's F32 (which
    the polish turns into CAB31 in every arm), OPT ends with the same line by a proved price-free swap or its own
    generation. So at 6 + 0 the priced Re-selection repeats OPT's swaps.
  - M2p_1 at 6 + 0: the four arms are identical at every stage (67 of 74, no cabinet line, false F18 and F35); the
    price never binds (penalised 5405.9 and 5412.9 H against 5493.2 H). The 8 + 0 discovery does not recur because
    unpriced generation (OPT-W0) does not reach the cabinet lines either; that rests on three stopped root MIQPs.
  - Truth as candidate: 15 of the 19 meters OPT and WG miss (A1_0, M1_0, M2p_0, M2p_1, M2s_0) come from lines never
    in any stage tree, scan, priced set or swap in any arm; the other 4 (M1_1, M2s_1) and WS's 2 (A1_1) were generated
    and priced out.
  - Checks 1-3 hold in every pass of both arms (58 priced lines each, 30 with c_gen < c_start; 17 changed passes, all
    lower in H and in the penalised value; T_k kept in 4 passes, pass 1 of M0_1, M1_1, M2s_1 and N0_1; cap never
    reached, at most 7 lines; every run stable, 2.06 passes, as OPT). Check 5 fails line for line in M2s_0 and A2p_1:
    there the root generation MIQP stopped in OPT-W0 and in WG/WS with different incumbents (the registered exception);
    final trees unchanged.
  - Solver and runtime: stopped node MIQPs OPT 8, OPT-W0 8, WG 14, WS 13. Every extra stop is a solve identical to one
    OPT proved in 199-237 s of the 240 s limit; 5 of WG's 6 and 4 of WS's 5 returned OPT's incumbent; no final tree
    changed. Identical first node MIQPs took 1.28x (WG) and 1.25x (WS) OPT's time; WG and WS ran with ~62 slots busy,
    OPT's 6 + 0 with 52 (phaseOPT2.log), OPT-W0's with 46; the REPRO rows are mixed (W2 1.13-1.16x, W0 0.98-0.99x). So
    "load" is a reading, not a fact in the rows. Every Re-selection proved (10 with nonzero gaps up to 0.47 H; only in
    M1_1 is the margin below the gap). Mean minutes WG 21.1, WS 20.0, OPT 17.3, OPT-W0 16.6.
- *Seed 81, both points (2026-12-18 06:47 UTC).* WG: +23 meters and every R1 criterion at 8 + 0; equal to OPT on every
  tree at 6 + 0, failing R1 only on stopped node MIQPs. WS: +23 at 8 + 0; one loss at 6 + 0 (A1_1). Delayed pricing
  helped only where a weak line and the line it enables are generated in the same pass and replace a false wide line
  no one-line swap fixes (8 + 0 M2p_1); it kept OPT's suppression everywhere; it cannot keep a single line whose own
  gain is below its price (6 + 0 M1_1, M2s_1). WS's start width charges lines generated inside nodes the same
  selection removes, and lost a case by it; WG's prices equalled OPT's on every line that decided an outcome here.
  Three cases decide seed 81, so adoption waits for the 96 cases. The implementation checks passed, and PART=full (96
  cases at 8 + 0, 6 + 0, 5 + 0, 5 + 1) was launched 06:20 UTC by the coordinator (preflight 63 passed; PID 362238).
- *Provisional adoption (2026-12-18 07:07 UTC).* The user: "Please provisionally adopt WG as the default method for
  development and paper planning, subject to the ongoing 96-case evaluation. Do not freeze the method yet." With it: a
  consolidated experimental plan for the paper (Algorithm 1 and Algorithm 2, organised by contribution, not by the
  history of heuristics or penalties), an audit of every existing result for reuse, and a verification of the reference
  configuration against the code. "For now, complete the audit and planning first. Allow the ongoing WG experiments to
  finish without interruption. Do not launch additional large-scale experiments, introduce new method variants or
  freeze the method until I review the consolidated plan." Seeds 93-94 stay untouched until the final method and the
  confirmation protocol are approved. VAL0 (452c6be) and the third freeze stay as recorded; nothing is retagged.
- *Consolidated plan (2026-12-18 08:13 UTC; for the user's review).* `PAPER_PLAN_2026-12-18.md`: the reference
  method checked against the code at ea6c5b7 (11 items; every step whose output counts runs the reference; the x5 rows'
  own day end is VAL0's, so every 5 + 1 reading takes DUAL from `end_WG_s8186.json`), claims C1-C6, experiments
  E1-E7, a reuse audit, costed reruns (minimum about 3,150 job-h, about $260 with gaps; extended about 4,970), paper
  tables and 23 decisions for the user. Main new finding: an M-set order may use a battery's full rating on top
  of its own dispatch, and the state of charge is not tracked (households.py:186, 198); an offline replay (A1)
  is proposed before any new closed-loop batch. Nothing registered, launched or adopted; seeds 93-94 untouched.

**Decisions on the consolidated plan and phase P0 (registered 2026-12-18 08:40 UTC, before any P0 row; the user's
instructions of 2026-12-18 on `PAPER_PLAN_2026-12-18.md`).** The user: "The immediate priority is to complete P0,
directly correct the M-set battery model, validate the experimental pipeline, and then proceed to P1." WG stays the
provisional reference; "Do not freeze the method, create a new freeze tag, launch independent confirmation experiments
or access confirmation seeds 93-94 yet." WGS PART=full finishes normally. "Once the P0 checks pass, proceed directly
to P1. A separate approval between P0 and P1 is unnecessary." A genuine implementation failure or a material
methodological problem is reported at once; independent work continues.
- *The 23 decisions (each as the user set it; where it differs from the plan, the plan is superseded).*
  - D1: WG judged by the registered R1 rule (c857b2e) at 8 + 0, 6 + 0, 5 + 0 and 5 + 1; seeds 82-86 reported apart
    from 81; accuracy differences told apart from solver variability; 5 + 1 is not downgraded; a material deficiency
    is reported before any change of reference; no new penalty variant.
  - D2: WG's price is a complexity correction for newly generated lines in the joint Re-selection, outside H; plain H
    for leader switching, rivals, the dual-path choice and certificates. DUAL path audit: how often a line WG's price
    rejects on the new-tree path returns through the leader path, how often that changes the final tree, and whether
    it helps or hurts accuracy. No other scoring rule unless the audit shows a material problem.
  - D3: the pipeline stays for now; every reported WG 5 + 1 result comes from the DUAL day end; the VAL0 day end in
    the probing-day (x5) rows is never a WG result; before the freeze the WG dual ending moves into the main code and
    the standalone and the obsolete end is no longer run.
  - D4: the full certification analysis (correct cabinet lines, correctly certified, wrong certificates, precision
    and coverage with intervals that acknowledge dependence, m-sensitivity); the full false-certificate check, lines
    once left out by restricted counting included; an UNCHECKED certificate is never counted as verified correct;
    certificates recomputed where the unmetered-load placement or other structure differs; local and
    model-conditional scope stated.
  - D5: E2 batch WG-r2, W0, W0N, WGB, SB-P2 on identical cases under controlled solver conditions; comparisons WGB vs
    WG (wide-node search), W0N vs W0 (joint Re-selection), W0 vs WG (regularisation), SB-P2 vs WG (basic framework);
    each ablation verified to change only its own components, dependent end steps included; W2, WS and historical
    versions stay out of the main table.
  - D6: RAND-H (the proposed hours, 5 repetitions) and RAND-F (random timing and allocation under the same daily
    expenditure target, 2 repetitions); a feasible spend-filling procedure registered before any row; settled
    expenditure is the primary economic measure (committed, delivered kWh, meters and hours also reported); target
    median daily expenditure ratio at least 95%, full distribution reported; identical exogenous conditions and
    resource constraints; each policy updates its own device states and builds its own feasible menus; repetitions
    averaged within a case before pairing.
  - D7: 4 + 1 against 5 + 0 is the short-data comparison (all 96 cases); 5 + 1 against 6 + 0 stays the principal
    one; 7 + 1 against 8 + 0 extended; 3 + 1 against 4 + 0 supplementary, with the cases where the noise estimate is
    undefined named.
  - D8: FQ keeps the hour-0 question set all day while the leader may change within it; the switch is checked to do
    exactly this and nothing else; read as the value of adaptive question rebuilding.
  - D9: psi in {0, 5000, 20000, 80000}/4.6 (reference 20000/4.6); settled CNY on the horizontal axis, accuracy on the
    vertical, with the passive, random and EXC points. Correction of the plan: HG-W weights are not bounded by 1;
    probe_cert.question_weights computes w_R = 2/(1 + e^(min(50, g_R/2))) with no clip, so a rival scoring below the
    leader (g_R < 0, allowed since D9 of 2026-12-06) has a weight between 1 and 2. UW's spend and accuracy are
    measured, their direction not assumed.
  - D10: ETA_HOURS = 24 x passive days, estimated from the passive history and held fixed through the probing day;
    the same convention in every transfer cell; an explicit preflight assertion in every script.
  - D11: the paired framework (the case the pairing unit, A/M twins in one block, shared layouts accounted for;
    pooled MAST, case effects, wins/losses/ties, intervals; catastrophic failures apart; development tests
    descriptive); fewer primary confirmatory hypotheses; the power analysis before the confirmation design; 96
    operating scenarios are not 96 networks.
  - D12: the confirmation design is prepared on paper only; no confirmation case is generated, inspected or run;
    seeds 93-94 and any other unused seed untouched.
  - D13: a standalone of the final method (P2, WG Re-selection, loop polish, D3, the dual day end, the corrected
    resources, certification) is required before confirmation; its plan and equivalence checks (simulated check
    feeders and representative A/M development cases) are prepared; it does not block P0 or P1.
  - D14: the retained EDP own-load and IEEE feeder runs move to P1 (8 + 0, 6 + 0, proposed 5 + 1, NOORD 5 + 1,
    conventional and basic baselines); FIEEE and F36 reported openly; nonlinear and unbalanced modelling evaluated
    where practical; the seven unused EDP feeders stay reserved, their outcomes not accessed.
  - D15: eight new synthetic layouts for the eventual confirmation: a generation protocol only (size, node width,
    depth, parallel and nested cabinets, uneven subtrees, weak shared lines), rules fixed independently of algorithm
    performance; nothing generated or evaluated yet.
  - D16: P2 against ORIG and BIC stays supplementary (the P2 study reused where valid); a WG BIC run only for a
    specific empirical claim; no penalty development.
  - D17: swaps and polish analysed from the pass logs first (tree changes, score reductions, cabinet lines, runtime,
    later search); a combined local-refinement ablation only if needed.
  - D18: before the P1 launch every completed WG, WS and control result is copied, verified (md5), committed and
    pushed with commit ids, settings and solver information; every table traceable to rows; historical, corrected
    and current-reference results kept apart; nothing overwritten.
  - D19: the paper by claims C1-C6 (passive identification by structural search and joint estimation; active
    acquisition by economically optimised procurement; their integration; reliability and practice); penalty
    placement secondary.
  - D20 (highest priority): correct the M-set battery model now (approved; no threshold waited for); the offline
    audit of the existing WG M probing days is kept to measure the original discrepancy.
  - D21: RG-t and RNJ-t tuned on seeds 81-83 by a documented protocol, then fixed before the other cases; original
    and calibrated rows both reported; truth-selected rows told apart from deployable ones; the baseline set
    reviewed for competitive methods with comparable data and targets.
  - D22: EXC approved and moved into P1: max sum_i |u_i,t| over the same feasible offers, expenditure targets and
    constraints, with no rival-specific topology information and only what is known at procurement time.
  - D23: wall-clock limits kept; paired runs pin workers and solver threads and interleave arms where practical;
    incumbents, bounds, gaps in H and stop reasons recorded; proved-only sensitivities; run-to-run variability from
    repeated controls; deterministic work limits only if solver load changes a conclusion.
- *The corrected M-set world (D20; to be implemented as specified here).* F1's state-of-charge world
  (PHASE_F_MODEL.md; `diagnostics/battery_replay.py`, arm "soc", built 2026-12-05 and run then only as a replay)
  becomes the M set's world in `households` (a new world kind recorded in every row; rows of the old kind rebuild
  as they ran):
  - Battery: `main_cases.Case.mg_net`'s self-consumption controller step by step, with the existing parameters
    (power and energy per microgrid, ideal: no conversion losses, as mg_net; the efficiencies of the user's equation
    are 1 here), the charge carried from the passive history at the day's first quarter-hour; the passive series
    must equal mg_net's to 1e-12 (asserted every day).
  - Each quarter-hour of the probing day: the counterfactual track (the controller's dispatch b0 from the hour's
    starting charge, no order) and the executed track b = b0 + u, limited to -P <= b <= P and a charge in [0, E],
    then the contracted import (never above max(limit, net + b0): F1's correction 1). The charge after the hour is
    the executed one; the controller acts on it in later hours, so the meters see its rebound (also at meters with
    no order that hour, also in hours with no order). Battery orders at unity power factor (Q unchanged).
  - Offers: each hour, per microgrid and direction, the largest change it can hold in all four quarter-hours under
    its own forecast of its net power before the battery (the same quarter-hour's mean over the earlier days) from
    its exact charge, at most its battery power; the order code cuts each range into the existing four sizes
    (probe.feasible_blocks) at the current flat prices; homes without a battery offer nothing. The procurement sees
    only these ranges, never the charge. No rolling horizon, price forecasts, time-of-use, reserves or new value
    parameters; Algorithm 2's decision logic unchanged (the order code receives the hour's ranges in place of the
    static room; the questions keep each meter's largest possible offer).
  - Delivered = executed minus counterfactual net power per quarter-hour; settled pay-as-delivered at the flat
    prices. Each hour logs the charge at its start, the offered ranges, accepted, delivered per quarter-hour,
    shortfall, over- and reverse delivery, committed and settled CNY and the import-limit report.
  - The A set (Households) is unchanged, so A probing days and every passive row keep their validity.
- *Validation before any large closed-loop run (the user's seven checks).* V1 M2p_1 s81, meter 50 (F1's first
  case) included: the corrected day runs and meter 50's orders stay within its hourly ranges and limits. V2 a day
  with no order in any hour reproduces the passive data (the 6 + 0 case's sixth day) to 1e-12 (also NOORD's
  equivalence). V3 no quarter-hour with a battery outside [-P, P] or a charge outside [0, E] (asserted and counted).
  V4 a meter without a battery offers and delivers nothing. V5 offers use no future information (a test that changes
  the later net power and finds the same ranges). V6 random, EXC and NOORD days go through the same world class.
  V7 pytest, rebuild_day of a corrected day equal to the live day's data, participants and switch checks.
- *Audit A1 (kept, not a gate).* The logged M orders of the old world replayed through the corrected physics: share
  of ordered kWh not deliverable, orders above the corrected hourly range, the old shadow charge outside [0, E],
  import over the limit; first on the OPT, OPT-W0 and W1 seed-81 M days already copied, then on WG's 48 M days.
- *Reuse after the correction.* Every passive row (x + 0, 5 + 0 starts) and the A-set probing days stay valid; every
  M-set probing day of the old world (x5 and DUAL ends of WG, OPT, OPT-W0, W1 and earlier) is superseded as a
  result and kept as history. WG's M days at 5 + 1 are rerun in the corrected world as P1.2's proposed arm; for D1's
  5 + 1 judgement OPT's 48 M days are rerun beside them in the same batch (about 50 job-h).
- *P0 list* (the user's): complete and preserve WG and WS; apply the original criteria; audit the 48 WG M days;
  implement and validate the corrected battery model; establish reusable results; correct and validate the DUAL
  extraction and certificate handling; a common preflight (P2, eta, WG, D3, the corrected world); NOORD equivalence;
  RAND-H, RAND-F and EXC built and smoke-tested; the EDP pipeline checked; regression tests and provenance; a short
  P0 report (the correction, its measured impact, limitations, reusable results, revised costs). Then P1 in the
  user's order: P1.1 passive (WG, SB-P2, builders, RG-t, RNJ-t at 8, 6 and 5 + 0); P1.2 the 96 cases at 5 + 0,
  6 + 0, NOORD 5 + 1 and proposed 5 + 1 with DUAL, corrected world; P1.3 RAND-H x 5, RAND-F x 2, EXC, proposed;
  P1.4 EDP own loads and FIEEE; P1.5 the transfer matrix (passive, random, EXC, proposed data x RNJ/RG, SB-P2,
  Algorithm 1, the dual-path ending).
- *WG at 8 + 0 on all 96 cases (P0-A0, first point; read 2026-12-18 08:44 UTC; table `phaseW/WGS_d8_s8186.md` by
  `phaseW/wgs_report.py`; rows `phaseW/d8_{WG,WS}_s8286.jsonl`, md5 6f8f6110 and ebd0ecf3, copied from ~/runs/WGS).*
  MAST WG 99.0% (5917 of 5976 meters), WS 99.0% (same trees as WG on all 96), OPT 98.3% (5872), OPT-W0 96.8% (5786);
  cabinet lines WG 107 of 120 (OPT 103), false lines 17 (OPT 19), exact trees 69 (68), certified 60 (60). WG against
  OPT: better on 2 cases (M2p_1 s81 +23 meters, A2p_1 s84 +22; one on seed 81, one on 82-86), worse on none, equal on
  94. R1 against OPT passes on every criterion; node MIQPs stopped WG 21 of 2683, OPT 22 of 2698; the 10-line cap never
  reached; every run stable. Discovery: WG keeps 4 of the 8 true lines OPT-W0 finds and OPT lacks (both cabinet-line
  pairs); suppression: WG avoids all 13 false lines OPT-W0 adds and OPT avoids. 6 + 0, 5 + 0 and 5 + 1 follow.
- *Correction of the 8 + 0 bullet above, and WG at 6 + 0 on all 96 cases (P0-A0; read 2026-12-18 10:57 UTC; tables
  `phaseW/WGS_full_d8d6_s8186.md` by `phaseW/wgs_full_report.py` (R1 as registered) and `phaseW/WGS_d6_s8186.md` by
  `phaseW/wgs_report.py`; rows `phaseW/d6_{WG,WS}_s8286.jsonl`, md5 858c3482 and 04809548, copied from ~/runs/WGS).*
  **Correction:** R1 as registered (phase W, applied by c857b2e: "search-stopped trees at most +2") is NOT met at
  8 + 0. WG has 18 search-stopped trees against OPT's 15 (+3; seed 81 2 against 2, seeds 82-86 16 against 13); every
  other criterion passes. The bullet above read "node MIQPs stopped" (21 against 22), which is not the registered
  criterion; the seed-81 notes of 06:47 UTC used the same reading. WS meets R1 at 8 + 0 (17 against 15) and is better.
  **6 + 0:** MAST WG 97.8% (5844 of 5976 meters), WS 97.8% (5845), OPT 97.1% (5805), OPT-W0 96.9% (5793); WG
  against OPT better on 4 cases, worse on 1 (M2p_0 s84, -2), +39 meters; right paths +1.8 pt, behind
  cabinets +3.2 pt; cabinet lines 92 against 88 of 120; false lines 35 against 38; exact trees 51 against 50; certified
  35 against 34. R1: every accuracy criterion passes; search-stopped trees 32 against 27 (+5: seed 81 9 against 4,
  seeds 82-86 23 against 23) fails; wrong certificates UNDECIDED until WG's 82-86 full check (the chain's last step)
  lands (unchecked false cabinet lines WG 5, OPT 6). WS fails search-stopped trees (35). So WG fails R1 at 8 + 0 and
  6 + 0 on the solver criterion alone. Solver: node MIQPs proved 3301 of 3363 (WG) against 3408 of 3467 (OPT); every
  MAST difference but one (A2p_1 s85 at 6 + 0, +2, all proved) rests on searches with stopped solves on both sides;
  proved-only pairs: 8 + 0 78 of 96, all equal; 6 + 0 63, net +2 (1 better). Seed 81's extra stops at 6 + 0 are solves
  identical to ones OPT proved in 199-237 s of the 240 s limit under a different server load (above). Reported to the
  user under D1 (a deficiency against the registered rule, before any change of reference); D23's repeated controls
  (WG-r2 in E2) and pinned, interleaved runs are the registered way to tell solver load from the method.
- *OPT-W0's 5 + 0 and 5 + 1 on seeds 82-86 (control; chain exit 0 2026-12-18 11:12:04 UTC, copied 11:23 UTC, md5
  starts db7a8652, x5 ddd5577a, end fbe59f5b, chain log 3e6eb69d; M halves of x5 and end are old-world, superseded by
  D20).* Full false-certificate check: 8 + 0 1 certified wrong (the known M2p_1 s86 line of 21 meters, gaps 9.05 and
  4.88 H); 6 + 0 0; 5 + 0 starts 0 (45 false cabinet lines); x5 day 1 **2 certified wrong**: M2p_0 s86 (a line of 19
  meters, meter 28 among them, node decided, gaps 4.78 and 7.22 H; old world) and A2p_0 s85 (a line of 30 meters, gaps
  4.93 and 4.93 H; A world, valid). In both cases DUAL's tree equals the x5 day's tree, so job_dual reused the day's
  certificates and its record says "wrong 0" from the restricted count: under D4 these count as certified wrong in
  OPT-W0's 5 + 1 (DUAL) result (wgs_full_report.py merges the x5 full check into reused certificates). All four
  certified-wrong lines seen so far on 82-86 have their smaller gap within 0.4 H of m = 4.6 (4.78, 4.88, 4.93), the
  margin region D4's m-sensitivity reads. DUAL: all 80 cases ok_a, same search.
- *D21's baseline set decided (the user, 2026-12-18 ~12:26 UTC, on the review `P0/BASELINE_REVIEW.md`, 1ff8635:
  "Park + Flynn").* Two passive baselines join RNJ and RG (and RG-t, RNJ-t) in P1.1 and the transfer matrix (P1.5):
  - Park, Deka and Chertkov 2018 (PSCC; TCNS 2020 extension): meter |V|, P, Q, a tree with latent nodes and line
    parameters; already coded (`ptid/runs/passive_baselines.py`, park_moments and park_grouping), to be wired into
    the P1 builder runner beside RNJ and RG.
  - Flynn, Pengwah, Razzaghi and Andrew 2023 (IEEE TSG 14(5):3850-3861; with Pengwah et al. 2022, IEEE Syst. J.): the
    closest published passive method (smart-meter voltage sensitivities and the transformer voltage estimated by a
    constrained quadratic program, then recursive grouping with backtracking into a tree with unmetered internal
    nodes); implemented from the publication in P0, its equations and default values recorded before any row.
  - Each is reported as published ("original": the publication's default parameters) and, where it has a tuning
    parameter, "calibrated" by D21's protocol (seeds 81-83 only, the value fixed and committed before any 84-86 row),
    as for RG-t and RNJ-t; truth-selected rows are never used as deployable ones. Quadratic programs go to Gurobi.
  - Not run, and the paper says why: Karunarathne et al. 2025 (not reproducible from the publication: closed access,
    data-tuned clustering thresholds, all customers metered); Deka et al. 2018, Bolognani et al. 2013 and Weng et
    al. 2017 (no latent nodes, or need line impedances and hidden-node covariances we do not have).
- *WG's 5 + 0 against OPT (R1, D1; 96 dev cases; starts copied 2026-12-18 ~13:30 UTC: `phaseW/starts_WG_s8186.jsonl`
  md5 56dc5a42, `starts_OPT_s8286.jsonl` 1e3c46cb; readout `phaseW/WGS_starts_s8186.md`, wgs_full_report.py).* MAST
  accuracy WG 95.1% (5682 of 5976) against OPT 95.0% (5679), OPT-W0 93.9% (5612); WG against OPT better 3, worse 5,
  net +3 meters (A -5, M +8). Right paths 74.5% against 75.3% (-0.8 pt), behind cabinets 57.9% against 59.4% (-1.5
  pt), exact cabinet lines 76 against 78 of 120 (-2), exact trees 32 and 32, false lines 62 and 62, certified 20 and
  20, search-stopped trees 42 against 43. R1 pooled: **FAIL** on behind cabinets (-1.5 pt, limit -1) and exact cabinet
  lines (-2, limit -1); wrong certificates UNDECIDED at the time, settled 0 against 0 in the next item (no full check
  of the start trees yet: the x5 checks at the chains' ends check each start tree, unchecked false cabinet lines WG
  40, OPT 39). Seed 81 alone: MAST +24 (better 2, worse 0), every criterion passes but the certificates; seeds 82-86
  alone (descriptive): MAST -21 (better 1, worse 5), right paths -1.1 pt, behind cabinets -2.0 pt, cabinet lines -2,
  four criteria under their limits (corrected 2026-12-18 ~20:45 UTC; it read "and the two failures"). Of the 8 cases
  where the trees differ, 7 rest on searches with stopped solves on both sides (gaps 60-1017 H, above m); the two lost
  cabinet lines (A2p_1 s83, M2p_1 s83) are among them; the one all-proved difference is A1_1 s81, +3 for WG.
  Proved-only pairs: 51 of 96, net +3 (1 better, 0 worse). So WG now fails R1 at 8 + 0 and 6 + 0 on the solver
  criterion and at 5 + 0 on two accuracy criteria whose differences rest on stopped solves; 5 + 1 (DUAL) follows when
  WG's day and day end are done. Reported to the user under D1 before any change of reference.
- *WG against OPT at all four points with every full check (R1, D1; 96 dev cases; 2026-12-18 ~20:30 UTC). WG's chain
  ended exit 0 at 20:01:00 UTC (copied 3407a6d: `phaseW/end_WG_s8186.json` md5 60532042, `chain_WG_full.log`
  d0be14dc); readout `phaseW/WGS_full_s8186.md` (wgs_full_report.py with all 11 full-check logs). Every number checked
  by two independent agents (workflow wf_de24c0ce-14f: certificates recomputed from the raw rows and logs without the
  report's matching; R1 inputs recomputed with the project's scoring helpers): all confirmed.* Certificates settled:
  wrong certificates (full check) WG against OPT 1 against 1 at 8 + 0 (M2p_1 s86, the same 21-meter line in identical
  trees), 0 against 0 at 6 + 0 and at 5 + 0 (start trees checked through the x5 rows' start side, byte-identical), 2
  against 2 at 5 + 1 (A2p_0 s85, M2p_0 s86, reused from the x5 day's checks; DUAL's own checks 0 wrong); no unchecked
  false cabinet line for WG or OPT at any point. R1 pooled, the registered verdicts: 8 + 0 **FAIL** only on
  search-stopped trees (18 against 15, limit 17; MAST +45, better 2 / worse 0); 6 + 0 **FAIL** only on search-stopped
  trees (32 against 27; MAST +39, 4 / 1); 5 + 0 **FAIL** on behind cabinets (-1.51 pt) and exact cabinet lines (76
  against 78), both entirely from A2p_1 s83 and M2p_1 s83, where both arms' searches stopped node MIQPs with gaps
  128-1017 H; MAST passes at its limit (worse 5 = better 3 + 2) and right paths at -0.84 pt (limit -1); 5 + 1 (DUAL)
  **comparable and better** (MAST +25, 3 / 0; search-stopped 16 against 18). Solver reading (D1, D23): the 3 trees
  only WG stops on at 8 + 0 and the 6 at 6 + 0 all end in OPT's whole tree; the 8 + 0 fail rests on one tree, M2p_0
  s84, whose only stopped solve is the first-tree MIQP (11.83 H): node MIQPs alone would give 17 against 15 (a pass),
  but the registered count includes the first-tree MIQP, so the fail stands. 5 + 1: D20's reuse paragraph (not D1,
  which says 5 + 1 is not downgraded) supersedes the 48 M days (old battery world) and reruns WG's and OPT's M days in
  P1.2 for D1's 5 + 1 judgement; the A half alone (48 cases, valid) is comparable and better (net +23, 2 / 0; cabinet
  lines +1; certified +2; wrong 1 against 1; search-stopped 3 against 5). WS (no DUAL yet): 6 + 0 certificates
  UNDECIDED (3 unchecked false cabinet lines, M2p_1 s84 and s86: WS's s82-86 rows were never fully checked at 8 + 0 or
  6 + 0; its other trees borrow identical trees' checks). Latent weaknesses of the readout, no effect on these
  numbers: log coverage matched by tally, not per case or md5; the identical-tree key leaves out the penalty model
  (W1's orig-penalty checks are in the registry; every WG and OPT start tree also has its own p2 check, all 0 wrong).
  Reported to the user under D1.
- *WS, the sister arm, complete (WGS PART=full: all chains exit 0 at 21:27:58 UTC 2026-12-18; copied 9b2c033; readout
  `phaseW/WGS_full_s8186.md` rerun with WS's DUAL end and full checks, every WG, OPT, OPT-W0 and W1 row unchanged).
  Kept as history (D5: WS stays out of the main table).* Wrong certificates WS against OPT, full check, nothing
  unchecked: 1 against 1 at 8 + 0, 0 against 0 at 6 + 0 and 5 + 0, 1 against 2 at 5 + 1. R1 pooled: 8 + 0 comparable
  and better (MAST +45, 2 / 0; search-stopped 17 against 15); 6 + 0 **FAIL** on search-stopped trees (35 against 27);
  5 + 0 **FAIL** on MAST (net -1, worse 8 > better 3 + 2); 5 + 1 **FAIL** on behind cabinets (-1.4 pt; M half
  old-world, superseded by D20).
- *P0S-1: D20's corrected battery world on real closed-loop days (V1, V3, V7; the review of 4538c48, F2).* Server
  request P0S-1 (checkout ~/Topo_P0S at 96071c4e = c37c1b0 + diagnostics/battery_day.py; script P0/phaseP0S1.sh,
  d3aabe7), launched 12:04 UTC, exit 0 at 14:17:45 UTC 2026-12-18; copied into `P0/` (md5 starts_WG_s81sub ef7130dd,
  x5_WG_bat_s81 e13fed86, end_WG_bat_s81 15b842b9, check_WG_bat_s81 8e11d9d4). WG's own 5 + 0 starts (from the running
  PART=full batch) of four seed-81 cases, each given its 5 + 1 day as the batch runs it (VAL0's day, D3, eta 120, p2),
  in the corrected world: M2p_1 (meter 50), M2p_0, M2s_0 (M, battery world) and A2p_0 (A, households). Preflight
  (settings, battery_world version 1, 102 tests) passed. Checks: switch check 4 of 4; participants 563 orders (M 293),
  0 room cut, 0 over range, 0 violations; the day data rebuilt by probed_data equal to the live day's (difference 0.0
  in P, Q, Y, V0sq, PCC; V7); every M order within its hour's offered range (V1: meter 50 ordered in 9 hours, all 9
  within; ranges up 2.64-5.97 kW, down 1.71-5.97 kW) and no battery outside its power or charge limits (V3: 0, 0, 0).
  Delivery: kWh short of accepted M2p_1 7.07 of 305 (2.3%), M2p_0 8.03 of 326 (2.5%), M2s_0 2.18 of 274 (0.8%), none
  over, reverse 0-0.24 kWh (the old world's audit A1 on seed 81: 24.7% not deliverable, 40.7% of meter-orders above the
  corrected range); settled against committed CNY 748/769, 722/753, 687/694 (A2p_0 1138/1216). MAST accuracy, start ->
  DUAL (leader_fixed --dual --arms D --loop-arm WG --certs): M2p_1 69 -> 74 of 74 (DUAL took the leader path L; VAL0's
  own end 73), M2p_0 73 -> 74, M2s_0 64 -> 68 of 68, A2p_0 73 -> 74; all four DUAL trees exact (both cabinet lines, no
  false line). Full false-certificate check: start 5 false cabinet lines, day 1 one (M2p_1's VAL0 end), none
  certified. Days took 55-91 min (M2p_1 the longest). V2 (no-order day = passive day) and V4-V5 hold in the unit
  tests (test_battery_world); V2 on the server (NOORD) and V6 (random, EXC, NOORD through the same world class) are
  in the P0 smokes after the code merge. A validation of the world, not a method comparison (4 cases, seed 81).
- *Audit A1 on WG's 48 M days (P0-3; kept, not a gate; read 2026-12-18 ~18:50 UTC; `phaseW/A1_WG_s8186.md`, days
  `phaseW/A1_WG_s8186_days.json`; rows `phaseW/x5_WG_s8186.jsonl`, md5 4ecd3163, WG's 5 + 1 days copied from
  ~/runs/WGS after its day step: participants passed, 12338 orders).* The old world's logged M orders replayed through
  F1's battery physics (`phaseW/m_audit.py`, from ea6c5b7): of 10982.5 ordered kWh, 2995.8 not deliverable (27.3%;
  days 14-45%), reverse delivery 41.6 kWh, no over-delivery; 1380 of 2964 meter-orders (46.6%) above the corrected
  hourly range (2975 kWh above it), 457 in a direction whose range was 0; no order at a meter without a battery; the
  old shadow charge outside [0, E] in 6066 meter-hours (510 meter-days, largest excursion 43.4 kWh); no import over
  the limit caused; CNY committed 25835 against 17563 settled as deliverable (68%). Seed 81's OPT, OPT-W0 and W1 M
  days gave 24.7% and 40.7%: WG's discrepancy is of the same size, so its old-world M results are superseded as
  registered (D20) and P1.2 reruns them. Two days fail only the audit's old-delivered check (M2p_1 s82, M2s_0 s82):
  the rows log kwh_delivered before the fuse cut and the cut apart (9.10, 2.72 kWh), which the audit subtracts;
  ordered kWh and CNY match.

**Registration of P0's tools and labelled baselines, before any row of them (2026-12-18, Repository overview session,
from the three P0 tracks' texts; code: branch `exp/p0m_20261218` at a8d61a5 (pushed) = tracks A 7e4be3e, B b00b9e7 and
C c186b22 merged in f8cad52, plus the smoke fixes e7a539c (the fill and the 1 W rule as registered here, no-overwrite
refusals) and a8d61a5 (review fixes: the D6 gate needs each RAND rule on the registered fill, empty files fail the
readout); smoke P0S-2: `P0/phaseP0smoke.sh`).** Nothing here is the method or adopted; no freeze; development seeds
81-86 only (seed 81 in the smoke); every tool refuses seeds above 92 and the seven EDP hold-out feeders. P0S-2's rows
are pipeline checks, not results, except the spend gate below. Two choices of this session within D6 and D22, made
before any row (2026-12-18 ~16:25 UTC; stated in the P0 report): RAND's fill is "repair", and EXC's lexicographic
tolerance is 1 W.
- *Common to RAND-H, RAND-F, EXC, NOORD, FQ and UW (D6, D8, D22, E3/C3b).* None is the method. Each replays a case's
  proposed 5 + 1 day from the same start row (P1: WG's `starts_WG_s8186.jsonl`) with the proposed day's settings:
  PTID_PENALTY=p2, PTID_ETA_HOURS=120, D3 (`START_CLIMB=0,SWITCH_CLIMB=0`), `--arm VAL0`, the corrected world (kind
  "battery", battery_world v1; the A set's households) and the budget (12, 2000, 30000, 20000), except NOORD's daily
  cap of 0. DUAL (`leader_fixed.py --dual --arms D --loop-arm WG --certs --whole-tree --audit`) is the day end of
  every reported result. The questions, leader switching, rebuilds and feedback run as in the proposed day, on the
  baseline's own data. Each day has its own participants (its own world: charges, deferrable-load states, hourly
  menus), so its offers come from the same world class. Every day passes the common preflight for its kind.
- *Plan and carry (D6; settled basis).* `day_replay.py --baseline RULE:PLAN:REP` reads the proposed days of the same
  cases in the same world (P1.2's proposed x5 rows). Plan hours: the hours with an order; plan_h: the CNY that hour
  settled. Refused plans: no or several proposed days of the case; a NOORD copy, a baseline or a random day; another
  start tree or budget; another world (an A plan of "menus" serves "battery": the same homes). A proposed day without
  orders gives an empty plan (named, left out of the ratios). In plan hour h the target is T_h = plan_h + c_h (c = 0
  at the day's start); the order is bought within min(T_h, the day's own hourly budget); after the hour's delivery
  c_next = max(0, T_h - the hour's settled CNY) goes to the next plan hour; what is left after the last plan hour is
  unspent and logged. Nothing is bought outside the plan hours. A baseline also buys in a plan hour with no open
  question (under the leader's band alone), where the proposed day buys only with open questions. `--basis committed`
  is a sensitivity option only.
- *Offers and limits (the proposed order's).* The menu the proposed order would see (probe_order_exact.menu at the
  day's own hourly budget: A, the households' offers; M, the four blocks of each hour's range), less the offers below
  0.01 kW (households.MIN_KW: in the battery world a bisected range can be a few nW, whose block would take a
  participant's place; the proposed order's menu keeps them). Feasible: committed CNY within the hour's target; sum
  |u| within the hour's power cap (order_cap; in the M set AGG_SHARE of the microgrids' mean demand over all the
  case's hours, the probing day's included, shared by every policy; a limit of D22's "only what is known at
  procurement time", reported, not changed); at most 12 participants, one offer each; the PCC within the transformer;
  every tree's predicted band with the z sigma_V margin (band_ok over the leader and the day's own open questions).
- *RAND-H.* In each plan hour, until 12 participants are ordered or none has an eligible offer: a participant drawn
  uniformly among those not yet ordered that have an eligible offer, a direction drawn uniformly among its directions
  with one, and its largest eligible offer there (largest |u|, then most CNY). Then the spend repair (together: the
  registered fill "repair"): while an ordered participant has an eligible dearer offer (the order with it in place of
  its own feasible within T_h), one such participant is drawn uniformly and moves to its dearest such offer (then the
  largest |u|), and the fill runs again, until neither changes the order (each step adds a participant or raises the
  CNY, so it ends). Who is ordered and the first direction are random; the repair spends the target where the power
  cap or the 12 homes bind, by moving a cheap up offer (1.2 CNY/kWh) to the same participant's dearer down offer, so
  in cap-bound M hours the directions lean to down (pre-test M1_0: 52 up / 46 down without the repair, 27 / 69 with
  it); up and down counts are reported per rule. Why: D6 asks for a feasible spend-filling procedure registered before
  any row and a median settled-spend ratio of at least 95%; in a pre-test (questions stubbed, real fills and worlds,
  targets = the settled plans of old-world OPT x5 days of seed 81, repetition 1) the fill without the repair
  ("largest") reached r_S 0.86-0.90 in the M cases (RAND-H 0.897 M1_0, 0.857 M2p_1; RAND-F 0.827, 0.920), its M plan
  hours stopping at the power cap in 21-24 of 24, and with the repair 0.975-1.000 (one 0.925, RAND-F A2p_1). "largest"
  runs only as a labelled spend comparison in the smoke, never as a reported baseline. 5 repetitions, numbered 1-5;
  streams numpy default_rng([20261218, 1, rep, crc32(name), h]).
- *RAND-F.* As RAND-H except the timing: with K the proposed day's number of plan hours, K distinct hours drawn
  uniformly from 0-23 and the K plan amounts assigned to them in a random order (default_rng([20261218, 3, rep,
  crc32(name), 24])); the fill draws from mode 2; the carry goes to the next drawn hour; the daily target and the
  multiset of hourly amounts are the proposed day's. 2 repetitions, numbered 1-2. Proposed against RAND-F compares the
  whole procurement policy; RAND-H against RAND-F the timing with the hourly amounts held equal.
- *EXC (D22).* In each plan hour, over the same offers and limits, two exact Gurobi MILPs (binary offers, Threads 1,
  20 s each, tolerances 1e-9, on the exact test's rows): (1) the largest sum |u|, proved to an absolute gap of 1 W
  (EXC_TOL_KW = 0.001 kW, the resolution of the logged ranges); (2) among the orders within 1 W of (1)'s sum |u|, the
  most committed CNY, to 0.01 CNY. So EXC is "the most CNY among the orders within 1 W of the largest sum |u|"; in a
  cap-bound hour, the dearest fill of the cap. The literal rule (MIPGap 0) is degenerate there: the largest sum |u| is
  one subset sum of block sizes at the cap; on 8 seed-81 hours it took 3-40 s, 6 of 16 MILPs stopped, and it bought
  less (19-41 against 26-68 CNY). The 1 W tolerance is this session's reading of D22; EXC at 10 W is a smoke
  sensitivity. A solution the exact test refuses is cut off by a no-good cut (at most 50, then the best exactly
  feasible solution, status "cut limit"); a stopped MILP keeps its best exactly feasible order and logs its bound;
  statuses, objectives and bounds are logged per hour and proved and stopped solves reported. One repetition (1).
  Topology enters only the feasible set: the band over the leader and EXC's own open questions is a shared safety
  constraint, as for RAND and the proposed order (this session's reading of D22's "no rival-specific topology
  information"). EXC's median r_S is reported against 95% but not gated.
- *Spend readout and gate (D6).* `baseline_ratio.py PLAN BASELINE... [--gate 0.95] [--reps registered]` gives per case
  and repetition r_S = settled(baseline day) / settled(proposed day) (primary), r_C (committed), ordered and delivered
  kWh, meters, order hours, unspent CNY and the plan hours by stop reason (cap-bound, with the CNY left); per rule and
  fill the median, quartiles, minimum and share below 0.95 over the case-repetition days, and the per-case means over
  repetitions (averaged within a case before pairing). Checks: PLAN holds proposed days only; each day's plan equals
  PLAN's (RAND-F's hours recomputed); no order outside the plan hours or above its target (1e-9 CNY); one row per
  case, rule, fill and repetition; every case has exactly the registered repetitions. Gate: if on the seed-81 smoke
  the registered fill's median r_S of RAND-H or of RAND-F is below 0.95, the procedure is revised and registered again
  before any P1 row; from P1 on the ratios are reported as measured, with the full distribution.
- *Logs.* Per plan hour, "baseline": rule, plan_h, carry in and out, target, committed, over, settled, kWh delivered,
  kW, meters, cap_kw, the stop (target, cap, transformer, band, homes, no offer; with the CNY and the cap left and the
  smallest offer within the CNY left); for RAND draws, menu size, refused offers and repairs; for EXC offers, status,
  objective, bound, cuts and seconds. The split's "baseline" holds rule, rep, basis, fill, the plan file, the plan,
  the proposed day's spend, seed and mode. day_replay resumes only into an OUT of the same run (rule, repetition,
  basis, fill, plan file, NAME=VALUE settings); each rule and repetition has its own file.
- *NOORD (E3/C3b; D20's V2).* `noord_starts.py STARTS OUT` copies each start row with budget.cap_day = 0 and noord =
  true and nothing else (asserted; it refuses an existing OUT and seeds above 92); day_replay replays the copies as
  the proposed day. With cap_day 0 the hourly budget is 0, so no order runs; scoring, the leader switch, the rebuilds,
  the world's hours and the day end run as in the proposed day (kappa stays 1; under Z_DAY = 0 nothing reads it). Gate
  before any NOORD result: `noord_check.py X5 [--live]` (no order, cost or settlement; the data rebuilt from the row
  equal the passive hours simulated hour by hour exactly, and the one-batch (x + 1) + 0 day within 1e-11 pu; `--live`
  reruns the hourly loop from the start row) and `participants_check.py --no-orders`. D9's psi = 0 point has J = -cost
  <= 0, so it places no order and gives NOORD's data (a code reading; checked on one day when the psi sweep runs).
- *FQ (D8).* probe_cert.FREEZE_QUESTIONS (default off; day_replay `FREEZE_QUESTIONS=1`, recorded in the overrides):
  the day never rebuilds its question set; the hour-0 trees stay all day; the leader still changes within the set by
  the margin m, and the evidence sums restart at a change; it gates nothing else (the End Climb included). Off is the
  code before P0 bit for bit (tested, also on a day with a rebuild).
- *UW.* STAKES=0: the order gets no weights, so every open question has weight 1 in eq. 15; nothing else changes (the
  hourly entries lose "weight" and "terms"). HG-W's weights lie in (0, 2) (D9); UW's spend and accuracy are measured,
  their direction not assumed.
- *E2 arms (D5).* WGB = WG with wide_node_miqp=False and end_steps=False: at nodes with more than K = 9 children line
  generation and the swaps solve no node MIQP (logged "skipped"); end_steps is off only so that main_cases.one does
  not run the basic arm's end polish (WG's own end steps change no tree); everything else is WG's (the priced
  Re-selection "gen", gamma 0.5 at parent widths c >= 3, the polish in the loop, the first tree, the certificate). W0N
  = W0 with select=False (no Re-selection in any pass). The certificate gate main_cases.certified_arm reads the
  settings (a D arm, or select_loop with the wide-node MIQP or a priced Re-selection): every earlier arm is certified
  as before (tested for limits short, mid and full); WGB and a renamed copy of it (a repeated control) are certified
  with WG's node flip test, whose node MIQP evaluates the found tree and is not part of WGB's search. Comparisons as
  D5: WGB against WG, W0N against W0, W0 against WG (they differ only in the Re-selection's price), SB-P2 against WG.
  Each arm solves its own first tree (3 votes, 900 s; status reported). Runtime compares search seconds (seconds -
  timing.end_steps - timing.prune_decided; the certificate is outside). Every earlier arm's settings, order and
  certificate are unchanged (tested against c37c1b0).
- *DUAL (D2, D4).* Every P1 DUAL runs `--loop-arm WG --certs --whole-tree --audit`; both switches off give c37c1b0's
  record. `--whole-tree`: an arm reuses the x5 day's certificates only when its whole tree equals the day's (the lines
  over the model's leaves, the unmetered-load leaf included, and the same load decision); otherwise DUAL certifies the
  tree itself. A reused tree also gets its full false-certificate check in the job (cert_source[arm].full: false
  cabinet lines, full_wrong, the certified false lines), so the record alone gives D4's wrong-certificate count;
  cert_source records why a certificate was or was not reused. `--audit` logs only: solve_log (every MIQP's step,
  status, incumbent, bound and gap in H, by stage), node_h (node MIQPs proved and stopped, the stopped gaps in H) and
  audit (under WG's Re-selection rule: the lines of T_L^0 not in T_N^0 with gain and price; each arm's lines not in
  its T_N path's final tree and how they entered; the rejected lines at the selected and at the final tree; whether a
  priced choice would differ from DUAL's plain-H choice, a reading only, since D2 keeps plain H). Under D4 an
  unchecked certificate is never counted as a correct one.
- *Preflight (D10).* `diagnostics/preflight.py` runs around every P0 and P1 step (settings before, rows after; a
  failure stops the script), after the EDP wrapper's install() where present. Settings: PTID_PENALTY p2 in the
  environment and the model; PTID_ETA_HOURS unset at x + 0 and exactly 24 x the passive days for every step on
  probing-day data (120, 96, 72); seeds <= 92 (--seeds for the steps that build cases, --input for a later step's
  rows); no EDP hold-out feeder after registration; the arm registry (W0-W2, WG, WS, WGB, W0N, VAL0) and
  certified_arm; the probing day's module defaults (m = 4.6 in each role; STAKES, HALF_GAP, ATTACH, END_CLIMB, STEADY,
  PHI, KAPPA_HALF and NEW_LINES on; Z_DAY 0; no random baseline; FREEZE_QUESTIONS off); a day's overrides exactly D3
  plus its kind's own; the world after probe_settings (battery v1, 12 homes, caps 2000 and 30000, NOORD 0, psi);
  Gurobi 13.0.0; with --commit a clean checkout at it. Rows: --expect N, each case once; x + 0 rows (each arm's
  certificate and first.status, its own search read from the pass logs, its end steps as main_cases.one runs them,
  laminar trees); start rows (24X hours, p2 with eta 24X, the start arm's refit; world battery v1, or the old "menus"
  for the reused passive starts and NOORD's copies); day rows (VAL0 from the start arm; eta equal to the start's to
  1e-12; overrides exactly D3 plus the kind's; M days battery v1 with the charge logged in every hour; A days
  Households in battery or menus; "flat" refused; per kind: proposed no baseline record, NOORD no order, RAND-H,
  RAND-F and EXC their rule within the plan hours and targets with the registered fill and repetitions, FQ no rebuild,
  UW no weights, psi in the registered list); --end (a record per row, eta equal to the day's, WG's loop, both
  switches, every certificate source and full check, check (a)); noise (D7's list of the cases with an undefined noise
  estimate). P1 scripts call preflight.py, not phaseWGS.sh's inline asserts (which refuse WGB's price).
- *Short data (D7).* The 4 + 1 (eta 96) and 3 + 1 (eta 72) paths of day_replay, leader_fixed, wrong_cert_check and
  probed_baselines take the start from the rung's own hours (tested; no length literal). The noise estimate is
  undefined when n(n + 1) >= (T - k)(n - g): at 72 h for A2p and M2p (n = 74) always and for A2s2 and M2s (n = 68)
  when the gate models the load; at 96 h every development case is defined. A 3 + 1 result names these cases
  (`preflight.py noise --hours 72`), never drops them silently.
- *EDP pipeline (D14).* `diagnostics/edp_wg.py` runs every EDP step in one process after install(), which registers
  the three E15 layouts the code branch lacks (F36 = 37_4, F100 = 48_3, F101 = 48_4, the notes branch's values; a
  conflicting key is refused), routes main_cases.make_main for "F" layouts to feeder_case.make_feeder (every other
  layout unchanged), and allows exactly F397, F34, F95, F83, F36, F100, F101 and FIEEE, refusing the seven reserved
  feeders by name and head before any case is built (feeder35 37_3, feeder48 39_1, feeder88 45_8, feeder108 49_8,
  feeder120 51_4, feeder126 52_6, feeder130 53_2) and any seed above 92; seed 81, two draws each. No E15 file is
  edited. Before every step the 16 cases must rebuild to E15's feeder records in its three-phase X240 rows (md5 per
  case). Per step: --commit checked by the wrapper and by the preflight; main_cases only as run or summary; x + 0 with
  --limits mid and no noise, cable, hidden or p_s option; the day with --days and --arm only (the baseline flags
  refused); WG starts, the D3 day with VAL0, DUAL with the P1 switches; the rows preflight after each step and
  `edp_wg.py dual-check` (check (a)) after each DUAL. Points: FIEEE and the seven own-load feeders at 8 + 0 and 6 + 0
  (WG, SB-P2), the 5 + 0 WG starts with the 5-day SB-P2 beside, the proposed 5 + 1 and NOORD 5 + 1, with SB-P2 and the
  builders beside. Output files edp_*.
- *RG-t and RNJ-t (D21).* builders.rnj and builders.rg take tol, with threshold = tol x max(median root depth, 1e-12):
  RNJ-t stops joining at the threshold and joins a third node to a pair within it; RG-t uses eps = max(threshold, 1e-9
  x median depth) and contracts edges into hidden nodes up to the threshold (as the registered predecessor
  rnj_wzzt_dr). tol 0 is the original code bit for bit; Algorithm 1's candidate lines and main_cases' nine builders
  never read a tolerance; PTID_BUILDER_TOL is read only by `diagnostics/builder_tol.py`. Tuning on seeds 81-83 only:
  the 48 case-points (L8 x 2 draws x 81-83) at 8, 6 and 5 passive days, passive data; the grid {0, 0.01, 0.02, 0.04,
  0.08, 0.16, 0.24, 0.32} x the median depth for both builders; one tolerance per builder and length by (1) the most
  MAST meters kept, pooled over the 48, then (2) the higher mean line F1, (3) fewer false lines, (4) the smaller
  tolerance (exact ties only); the per-set results beside. tol 0 must reproduce the stored builder trees of the same
  rows on the server (`--check --require-check`; 5 of 288 near-tie trees differ on the PC), else the run stops;
  `choose` registers only the complete protocol (or names an accepted difference); the chosen values are committed and
  copied here before any row with a tolerance above 0 outside the tuning cases. Probed data (the 5 + 1 points, P1.5)
  take the tolerance of the rung's days of data, X + K (the 6-day value for 5 + 1), so that 5 + 1 against 6 + 0
  differs in the data alone; probed rows never enter the tuning. Labels: original (tol 0), calibrated (in-sample on
  81-83, held out on 84-86 and EDP), truth-selected (never deployable). Park (passive_baselines.park) and Flynn 2023
  (reconstructed from the open sources, with its own registration before any row) join the P1.1 runner as decided
  (f020d0f).

**Registration of the Flynn et al. (2023) passive baseline (D21; the user: "Park + Flynn"), before any calibrated row
(2026-12-18, Repository overview session; code: branch `exp/p0d_20261218` at c652d86, pushed; built and reviewed by
workflow wf_94088783-079: spec, implementation, a fidelity review against the open sources and a code review, then
fixes).** Not yet joined to the P1.1 builder runner (`builder_tol.py`); the calibration runs on the server in P1.1.
The text as built:
Flynn et al. (2023) passive baseline (P0, D21), as built at commit c652d86 on exp/p0d_20261218. Code:
ptid/runs/flynn.py, last changed at bedc7ef. Spec: experiments/node_miqp/diagnostics/flynn_spec.md, written at 3dc0dc1
before any row; corrected in place, and every change after the first rows is listed with its date in its Section 13.
WHAT. Flynn, Pengwah, Razzaghi and Andrew, IEEE Trans. Smart Grid 14(5):3850-3861, 2023 (F23), which builds on
Pengwah, Fang, Razzaghi and Andrew, IEEE Syst. J. 16(4):5708-5719, 2022 (P22). Neither full text is legitimately open.
The method was rebuilt from two open texts by co-authors: Fang et al., IJEPES 158:109949, 2024 (FG24, CC BY) and
Fang's 2026 University of Melbourne PhD thesis (FT26). Fang's own improvements (three-phase model, angle estimation,
enhanced grouping, F_RI, F_XR) are not part of this baseline.
- Call: passive_baselines.run_baseline(method, P, Q, Y, V0sq, params=None) with method 'flynn' or 'flynn_v0'. Same
  return shape as the other baselines. params is refused for every other method.
- park, rg, nj, rnj and builder_trees are bit-identical to their outputs before the edit (golden test; exact on win32,
  where the golden file was written; floats within a relative 1e-12 elsewhere).
ARMS.
- flynn, the original row: the published algorithm with its own estimate of the transformer-voltage steps.
- flynn_v0, a labelled sensitivity and never the original row: the measured PCC voltage steps replace the estimate,
  the alpha term is dropped, and the measured V0 is used in the voltage feature. Caveat: fixing V0 also fixes the
  common offset of R, which moves decisions involving s. The difference between flynn and flynn_v0 is therefore not
  only the transformer-voltage information.
- Lambda reading of each arm, a labelled sensitivity and never an arm's row: the same fit regrouped with FT26 2.5.4's
  wording of the pair rule.
METHOD.
(1) Measurement model: theta_v = 0, in-phase part only, consecutive differences. U = sqrt(V0sq - Y), a = P/U, b = Q/U.
  Physical sign: U_s - U_i = R a + X b.
(2) Sensitivity program. The residual is e_ti = delta_t - dU_ti - sum_j (da_tj R_ji + db_tj X_ji).
  - flynn: second-order-cone program, min ||e||_F + alpha ||delta||_2 (FT26 eq. 2.41 as printed), delta free.
  - flynn_v0: QP, min ||e||_F^2 with delta = dV0.
  - Constraints: C1 R, X >= 0; C2 R_ii >= R_ij, X_ii >= X_ij. C3 is implied by C2 and not passed. Symmetry by
    parametrisation.
  - Gurobi barrier: Threads 1, Method 2, Crossover 0, BarConvTol 1e-10, BarQCPConvTol 1e-8. A NUMERIC status is
    retried once with NumericFocus 3. Any status other than OPTIMAL or SUBOPTIMAL gives status 'failed'.
  - The program is passed in a compact, equal form: the Hessian (QP) or a pivoted-Cholesky factor (SOCP); same
    minimiser.
  - Recorded per row: status, iterations, maximum violation, fit check, null dimension, min R / median depth.
(3) Distances: Dr_ij = R_ii + R_jj - 2 R_ij; D_si = R_ii.
(4) Grouping: P22's Algorithm 1 with F23's three restrictions (no meter as a parent; s never a child; a sibling branch
  no longer than eps_r becomes parent-child). New distances are clipped at 0.
  - Phi_ijk = Dr_ik - Dr_jk. Tsib = max - min of Phi over the witnesses. Tpar(i under j) = |Dr_ij - mean Phi|.
  - The arms' pair rule, GLOBAL (R): the smallest T over every valid decision of every pair. This is FT26 3.2.1's
    selection with FT26 2.5.4's formulas; s is never a sibling. Ties within a floor of 1e-9 x the median depth go by:
    not involving s first, parent before sibling, then index order.
  - Backtracking: the same pair's other relation is reserved when 1/kappa <= Tpar/Tsib <= kappa. Last in, first out,
    until 500 candidates or 600 s.
  - LAMBDA (the lambda reading): the pair with the smallest Lambda = Tsib over all pairs, s included; parent-child if
    Tpar <= Tsib, otherwise siblings. s may be a sibling (FT26 Fig. 3.1), and the candidate is re-rooted at s.
(5) Selection: features F_sen, F_mea, F_pro, F_cor, z-scored within the library. The original selects argmin F_sen
  (beta = (1, 0, 0, 0)).
(6) Identifiability guard (ours, not F23's). Meters with collinear or zero (dP/U, dQ/U) steps are listed with their
  kind, and so are the meter pairs whose R_ij the data cannot fix. A run fails only when no R_ij is fixed (one power
  factor at every meter, or constant data). Such rows are counted as 'failed (guard)', never as failures of F23.
ORIGINAL ROW DEFAULTS. Only kappa is F23's own published value.
- kappa 10: F23's published value.
- alpha 0.01: Fang's value when he ran F23.
- Candidate cap 500: Fang's cap for F23.
- eps_r 0 pu: labelled 'eps_r unpublished, set to 0 (R)', not a published default.
- Wall guard 600 s per case-point: ours.
- beta (1, 0, 0, 0): ours, because the published weights are fitted and not open.
- Pair rule GLOBAL: ours.
- Also: theta_v 0, in-phase part, consecutive differences, unsquared norms.
TUNING PARAMETERS (calibrated row). Fitted on seeds 81-83 only (L8 layouts, two cases per seed, pool dev), separately
for 8, 6 and 5 passive days. Fixed and committed before any seed 84-86 row. flynn_check refuses any other seed, layout
or pool until then; seeds above 92 never.
- eps_r: grid {0, .01, .02, .04, .08, .16} x the median fitted root depth.
- alpha (flynn only): grid {0.001, 0.01, 0.1}.
- beta: one per length, after eps_r and alpha are fixed. Logistic regression by Newton/IRLS in numpy (ridge 1e-6 only
  if it does not converge) on the z-scored features. Label 1 = a candidate with the library's maximum MAST meters
  kept. Select argmax beta.z.
- Choice of (eps_r, alpha), with the F_sen selection: most pooled MAST meters kept; ties by higher mean line F1, then
  fewer false lines, then the value nearest the original.
- kappa, the cap and the wall stay fixed.
- One fit per (case-point, arm, alpha) serves every eps_r, beta and pair rule (flynn.library(..., fitted=...)).
DEVIATIONS AND RECONSTRUCTIONS (spec Sections 12 and 13).
(a) Compact program form; C3 not passed (implied by C2).
(b) BarQCPConvTol 1e-8 instead of 1e-9. On N0_0, 1e-9 stalled (49 iterations, 314 s); 1e-8 gave the same library and
  tree in 17 iterations and 100 s.
(c) The identifiability guard (ours).
(d) The numerical floor of 1e-9 x the median depth.
(e) Hourly means of quarter-hour simulated readings, not F23's sampling.
(f) Lead/lag with the physical sign. FG24 calls F23's handling miscalculated without giving detail. FT26 eq. 2.33 read
  literally gives R a - X b (not run).
(g) The cap of 500 and the wall of 600 s are not F23's own (Algorithm 1 has no cap). Hits are shown per row and
  counted per method.
(h) The original selection is argmin F_sen.
(i) Pair rule: no single source passage describes GLOBAL. FT26 3.2.1's 'same as [27], [2]' cites Park et al. 2020 as
  [27] in the thesis list. FT26 2.5.4's dedicated wording is Lambda-first and is reported as the lambda reading. The
  rule changes the rows; which one is the published algorithm is the user's judgement.
(j) The common offset of R is unidentifiable (FT26 Theorem 5.1). Tpar(x under s) moves by 2c when every R entry moves
  by c, so flynn's trees depend on how alpha and C1 set the offset. On seed 81 it sits at the C1 bound (min R / median
  depth 0 to 4e-10).
(k) alpha with an L2 penalty, where FG24 and FT26 4.3.1 write L1. The same alpha differs in effective strength by up
  to sqrt(T - 1), about 11-14 here.
(l) Further reconstructions (R): s never a sibling under GLOBAL; the backtracking alternative is the same pair's other
  relation; parent-child on Tpar <= Tsib.
(m) Duplicate candidates are kept, as in Algorithm 1.
(n) Editing passive_baselines.py changes random_dev_compare's contract hash (provenance only).
SEED-81 CHECK. 8 passive days, instance _0 of each L8 layout. The Flynn arms and their lambda readings ran at 95cbcb5;
the park, rg and rnj rows come from 31d25ea, where their code is identical. Both arms' rows are bit-identical to
31d25ea's.
Pooled MAST meters kept (MAST accuracy):
- flynn: 93/498 (0.187)
- flynn_v0: 88/498 (0.177)
- park: 76/498 (0.153; 2 case-points failed, counted as nothing found; solved only 76/369 = 0.206)
- rg: 173/498 (0.347)
- rnj: 155/498 (0.311)
- flynn, lambda reading: 98/498 (0.197)
- flynn_v0, lambda reading: 146/498 (0.293)
No method found a cabinet line or an exact tree. All 16 Flynn programs ended OPTIMAL. No GLOBAL library hit the cap or
the wall; all 16 LAMBDA libraries hit the 500 cap.

**P1 first batch: what runs, recorded before any P1 row (2026-12-19 ~00:30 UTC, Repository overview session; the
user, 2026-12-18: "Once the P0 checks pass, proceed directly to P1").** Code: branch `exp/p1_20261218` at 9bdb0ab
(pushed) = exp/p0m_20261218 a8d61a5 + the Flynn merge (c652d86) + `diagnostics/passive_tol.py` (Park and Flynn joined
to the builder runner) + `arm_compare.py`'s Solver table; no closed-loop tool differs from a8d61a5. Server checkout
`~/Topo_P1` at 9bdb0ab (made 2026-12-19 ~00:10 UTC; Linux pytest of test_flynn, test_passive_tol and test_builder_tol:
238 passed, as on the PC). Scripts (notes repo, `P1/`): `phaseP1passive.sh` (md5 fa3ba5d6, 623 lines) and
`phaseP1closed.sh` (md5 4313430c, 890 lines), built, reviewed, critic-checked and fixed by workflows wf_18aa5415-c47
and wf_45ff8bb5-6ec. Nothing here is adopted, frozen or tagged; development seeds 81-86 only; no EDP hold-out feeder.
- *Gate (both scripts, one textually identical block):* P0S-2 (`~/runs/P0S/smoke2`) ended "every chain exit 0", AND
  its info list names neither `ratio_gate` (D6: a failed spend gate means "the procedure is revised and registered
  again before any P1 row", so it holds the passive part too) nor `dualp_vs_p0s1`, its D6 field reads "BASELINE CHECK
  PASSED", its 16 default chains and final chain each ended exit 0, and its commit differs from P1's only by the P1
  additions (passive apply: also exactly the two P1tune files). A held gate waits for a person.
- *Passive, PART=tune* (~82 job-h): N3 (SB-P2 and the nine builders at 5 + 0 on the 96, the data of WG's 5 + 0
  starts); N19's regime panel (WG, SB-P2, builders, WG's wrong certificates; skipped rows fail the step); RG-t / RNJ-t
  grid and registered choice on 81-83 at 8, 6, 5 days; Park on 81-86 at three lengths; Flynn original rows (eps_r 0,
  labelled R; flynn_v0 and the lambda reading labelled) and the registered calibration grid on 81-83 (pair rule GLOBAL
  as registered; the grid also stores the LAMBDA libraries, so a later decision on the pair rule needs no new fit);
  information steps `n3_sbrepro` and `n19_wgrepro` (SB and WG at 8 days on the 8 seed-81 draw-0 cases at 9bdb0ab,
  trees, data and settings against the stored rows). Data equivalence (every passive method at x + 0 reads the data
  WG and SB-P2 read) is a must step (eta, data md5, tol-0 builder trees).
- *Passive, PART=apply* (~20-35 job-h), a second launch after the tuning files are reviewed and committed alone
  (`P1tune/builder_tol_P1.json`, `P1tune/flynn_tune_P1.json`) on top of 9bdb0ab, in a new checkout `~/Topo_P1A`:
  RG-t / RNJ-t on the 96 and the regime panel; Flynn calibrated and original rows on 84-86 (held out); Flynn
  calibrated rows on 81-83 labelled in-sample. Park on 84-86 runs in tune because Park has no calibration.
- *Closed* (~405 job-h, 40 slots, ~11-13 h): P1.2 = WG's 48 M days again in the corrected battery world (D20) and
  OPT's 48 M days beside them (D1); every reported 5 + 1 is the DUAL end with `--whole-tree --audit` (D3, D4). OPT's
  ends use `--loop-arm W2`, its own loop as in its earlier ends (the P0 text says WG for every P1 DUAL: this is the
  one disclosed exception, so that OPT is judged on its own loop). Added beyond the plan's rows: the A halves' days
  stay valid (D20) and are not rerun, but their DUAL ends (made before P0, without the certificate source and the
  full check) are made again from the same day rows (8 chains, ~32 job-h), so that all 96 ends of each arm are P1
  DUAL ends. N4 = NOORD 5 + 1 on all 96, with the live check on every case (~70 job-h more than the rebuilt check
  alone; P1C_NOORD_LIVE=edp would limit it). N7 = the 14 EDP own-load and 2 FIEEE cases through edp_wg.py's P1.4
  chain, FIEEE at every point (D14 and the P0 registration, wider than the plan's N7 text). Final chain: the merged
  96-row day files `x5_WG_P1_s8186.jsonl` (P1.3's PLAN) and `x5_OPT_P1_s8186.jsonl`, the merged ends, md5s.
- *Commits of reused rows:* WG's 8 + 0, 6 + 0 rows and 5 + 0 starts ran at ea6c5b7; the regime panel's WG rows and
  NOORD's days run at 9bdb0ab (`n19_wgrepro` and the settings checks show whether that matters). Tables name both.
- *Not in this batch:* RAND and EXC (P1.3), the builders on probed data, P1.5, and RG-t / RNJ-t on the EDP x + 0
  rows (D21 names EDP as held out: a small follow-up after the tuning commit and the e_d* rows exist, with P1.4's
  readout or N6).
- *Cost:* about 505-520 job-h in all (the plan's figure for the same rows: ~276; the extra is Flynn ~65-80, the A
  re-ends 32, NOORD's live check ~70 and the whole-tree certificates); about 13 box-h. Launch order on the server:
  passive tune first, closed after tune's start line (the checkout already exists, so neither needs SETUP).
- *D6 amendment (2026-12-19 ~00:35 UTC, after P0S-2's end, before any P1 row).* P0S-2 ended 00:06:01 UTC with every
  chain exit 0, but with D6's spend gate failed on the registered fill "repair": RAND-F's median r_S 0.927 (cases
  0.913, 0.924, 0.931, 0.998; seed 81, repetition 1), RAND-H's 0.960 (0.917-0.999), EXC's 1.000 (reported, not
  gated); "largest" (comparison only) 0.845 and 0.847. The plan hours stopped at the power cap (order_cap: offers left
  within the CNY, none within the cap) in 51 of 96 (RAND-F) and 44 of 96 (RAND-H). Per D6 and the P0 registration,
  RAND's procedure is revised and registered again, with the user's approval, before any RAND or EXC row (P1.3). The
  registration's words "before any P1 row" are narrowed to P1.3's rows: P1.1, P1.2 and P1.4 never read a RAND row, a
  fill rule or a spend ratio, so nothing in them depends on the revision (the user, 2026-12-18: "If a genuine
  implementation failure or a material methodological problem is found, report it promptly and continue independent
  work where possible"). A disclosed deviation from the registration's text, decided after the gate's result and
  recorded before any P1 row. Both scripts read P1_D6_ACK=2026-12-19T00:06:01Z (the smoke's end time): with it the
  gate passes and logs the acknowledgement; another end time or a dualp failure still holds. Server DRYRUN of both
  scripts on the real P0S-2 log: gate passed with the acknowledgement, smoke check passed (a8d61a5 vs 9bdb0ab).

**The method is WG, with more solver time (2026-12-19 ~02:20 UTC; the user, after the P0 report: "Just use WG, but give
solver more time").** WG (W2 + select_price "gen", ea6c5b7) is the method; its R1 fails against OPT rest on stopped
solves (8 + 0, 6 + 0: the stopped-tree count alone; 5 + 0: two cases where both arms stopped). WG's limits so far: 240 s
per node MIQP, 900 s for the first-tree MIQP (Threads 1; Gurobi stops when it proves). On seed 81, WG stopped a
topology solve in 2 of 16 trees at 8 + 0, 9 at 6 + 0 and 8 at 5 + 0 (almost all line-generation node MIQPs; gaps up to
581 H). Proposed, not yet run (this session; to be confirmed by the user before a 96-case rerun): WGT = WG with up to
3600 s per node MIQP and 3600 s for the first-tree MIQP (as the existing reference XC), in the x + 0 searches (8 + 0,
6 + 0, the 5 + 0 starts) and the day-end DUAL; the hourly probing loop keeps 240 s, since each hour's computation must
fit in the hour on a real grid. First a seed-81 pilot on the 19 stopped tree-runs plus unstopped cases (does the longer
limit prove the stopped solves, change the trees, and at what time?). Not frozen, not tagged.
The P1 closed-loop batch (~/runs/P1/closed, launched 00:41 UTC) is STOPPED (requested 02:23 UTC; the user, asked
"Stop the P1 closed-loop part now and rerun it from WGT starts?": "Yes, stop it"): its days start from WG's 240 s starts,
half of which on seed 81 had a stopped solve. Its rows are a record only, never read as P1 results. P1.2, N4 and N7 run
again from WGT starts after the pilot. The passive tune (~/runs/P1/passive/tune) keeps running; its N19 WG rows are of
WG at 240 s and will be redone with WGT.
*WGT seed-81 pilot (recorded before any WGT row).* Code exp/wgt_20261219 a6f837c (pushed): arms["WGT"] =
replace(WG, node_seconds=3600, first_seconds=3600); `leader_fixed.py --dual-limits WGT` (only with --dual; sets just
those two limits for the DUAL's first tree and loops; recorded as dual_limits; default record unchanged, tested bit
for bit); preflight knows WGT; `diagnostics/wgt_readout.py`. Script `WGT/pilotWGT.sh` (md5 d32c4361). Cases, seed 81:
8 + 0 on A2p_1, M2p_1 (stopped under WG) and A1_0, M1_0 (controls, not stopped); 6 + 0 on the 9 stopped (N0_0, M1_0,
M2s_0, M2s_1, A2p_1, M0_1, M2p_0, M2p_1, M0_0) and A1_0, A2s2_0; the 5 + 0 starts (eta 120) on the 8 stopped (A2p_1,
A2p_0, M2p_0, M2p_1, M2s_1, M2s_0, M0_0, M1_0) and A1_0, N0_0; the DUAL with --dual-limits WGT on the 4 P0S-1 days.
Readout per case against WG's stored rows, MAST first (right paths, behind cabinets, cabinet lines, false lines), tree
identical or not, topology solves stopped before and after (count, largest gap in H), each formerly stopped solve's
time to prove, wall time. It answers: do the longer limits prove WG's stopped solves, do the trees change, at what
cost, and do the unstopped controls reproduce (WG's rows ran at ea6c5b7, WGT at a6f837c). Nothing is adopted from it:
the 96-case rerun and P1.2 from WGT starts are the user's call after the readout. PC check before the pilot: WGT 6 + 0
on N0_0_n55_s81 gave WG's tree (MAST 55/55), its one stopped node MIQP (gap 0.93 H at 240 s) proved in 137 s. Estimate
13-44 job-h, 1.2-5 h wall at 29 slots. Not covered: the EDP wrapper (edp_wg.py hard-codes WG) and the passive runner's
WG label.
*WGT is the base method (2026-12-19 ~05:05 UTC; the user, asked whether OPT should also get the longer limits so WG vs
OPT stays a fair comparison: "No, just WGT, the basic method is set to be WGT, we will design ablation for it; Maybe we
need a more clear name").* So OPT keeps its 240 s rows (no OPT run with the longer limits); WG vs OPT is history, and
the comparisons of record are WGT's ablations, to be designed. A clearer name than "WGT" is open (proposed to the user:
PROP or NMS; the code label WGT stays in the rows, with the name mapped in the notes). Pilot at that time (23 of 25
tree-runs, readout run on the server from the partial rows): every tree identical to WG's (8 + 0 4/4, 6 + 0 10/10,
5 + 0 9/9; MAST 98.0%, 98.6%, 95.3% both); topology solves stopped WG -> WGT: 4 -> 1, 10 -> 0, 11 -> 0 (the one left:
M2p_1 8 + 0, a size-25 generation node MIQP, 3600 s, gap 11.70 H, was 158.61 H at 240 s); formerly stopped solves
proved in 165-3419 s; job-h WG -> WGT 1.38 -> 2.14, 3.70 -> 3.98, 4.93 -> 6.49; DUAL on the 4 P0S-1 days: the same 4
trees, its one stopped node MIQP proved. WGT on all 96 at x + 0: script `WGT/phaseWGT96.sh` (the 96 starts at 5 + 0
first, for P1.2; then 8 + 0, 6 + 0; WG's commands with --arms WGT; readout against WG's stored rows). It covers the
5 + 0 cases WG lost to OPT (A2p_1 s83, M2p_1 s83, gaps 128-1017 H at 240 s). Estimate 112-308 job-h (about 210),
wall 4-15 h at 34 slots.
*The method's name is PROP (2026-12-19 05:14 UTC; the user, asked "Which name should the method have in the notes and
paper?" with PROP or NMS: "PROP (proposed)").* PROP = the code arm WGT (main_cases arms["WGT"] = WG with node_seconds
3600 and first_seconds 3600, exp/wgt_20261219 a6f837c; the day-end DUAL with `leader_fixed.py --dual-limits WGT`; the
hourly probing loop with WG's limits). Result files keep the label WGT (d8_WGT_*, d6_WGT_*, starts_WGT_*), so nothing is
rerun for the name. In the notes, tables and paper: PROP for the method, PROP − <component> for its ablations (to be
designed with the user); WG, W2 (OPT), WS and earlier arms are history.
*E2P: PROP's ablations (recorded 2026-12-19 05:25 UTC, before any row; the user: "We should do ablation as fast as
possible, to check the method").* E2's design (PAPER_PLAN_2026-12-18 E2: one batch, the nested chain and the wide-node
row) with PROP's limits in every arm, so each arm differs from PROP in its component alone. Arms, in one main_cases row
per case, run one after another in the same worker: PROP (code WGT); PROP - node price (W0T = W0 with WGT's limits);
PROP - node price - Re-selection (W0NT = W0N with them; the Re-selection is the only deletion step); PROP - wide-node
MIQP (WGBT = WGB with them: no node MIQP at nodes of more than K = 9 children, end steps as WGB). Code
exp/prop_abl_20261219 a1672e9 (pushed; test_wgt: each ablation = its E2 arm with WGT's two limits, and = PROP less
E2's removal). Cases: the 96 dev cases (seeds 81-86) at 8 + 0 (main) and 6 + 0, seed 81 first, then 82-86; WG's
commands with --arms WGT,W0T,W0NT,WGBT. Script `E2P/phaseE2P.sh`; run dir ~/runs/E2P/run; checkout ~/Topo_E2P.
PROP - longer limits = WG's stored 96-case rows (another batch: labelled so). Not in this batch: SB-P2 (labelled
confounded; the P1 passive rows), the first tree and the local refinement (re-analysis of PROP's pass logs).
Readout per point and per arm against PROP, case by case: MAST first (better / worse / net meters, paired sign test),
then right paths, behind cabinets, cabinet lines found, false lines, split by cabinet cases and no-cabinet cases (N0,
M0); the solver check (topology solves proved / stopped, gaps in H vs m). Reading (the plan's framing): a component is
supported at a point when its removal makes MAST worse on more cases than better; when its removal loses cabinet lines
but also false lines it is reported as a trade-off (discovery vs suppression), not as necessary; no effect is reported
as no effect. Seed 81's readout is read as soon as both its steps end (a first look; the verdict uses all 96).
Estimate 280-360 job-h, 8-11 h wall at 36 slots on a free box. Nothing is adopted or frozen from it.
*WGT (PROP) seed-81 pilot RESULT (ended 2026-12-19 06:32 UTC, every chain exit 0; readout WGT_pilot_s81.md, rows
copied to the PC with md5 checked).* Every tree identical to WG's: 8 + 0 4/4, 6 + 0 11/11, 5 + 0 starts 10/10, 5 + 1
DUAL 4/4 (29 of 29 tree-runs; MAST 98.0%, 97.7%, 95.0%, 100% both). Topology solves stopped WG -> PROP: 4 -> 1,
13 -> 2, 15 -> 2, 1 -> 0 (33 -> 5), the 5 left all in M2p_1 (generation node MIQPs of 24-29 lines at 3600 s, gaps
7.5-65.7 H, were 105-581 H at 240 s); the formerly stopped solves that proved took 165-3450 s. Job-h WG -> PROP 1.38
-> 2.14, 4.32 -> 7.34, 6.14 -> 9.04, 1.28 -> 1.59 (13.1 -> 20.1, x 1.5); M2p_1 6 + 0 alone 0.6 -> 3.4 h. Reading: on
seed 81 the longer limits prove almost every stopped solve and change no tree; the solves WG stopped had already found
the solution used. Seed 83's cases (A2p_1, M2p_1, WG's 5 + 0 losses to OPT) come with the 96 starts (~/runs/WGT/full).
*Builder tolerance grid extended (2026-12-19 07:09 UTC, recorded before any row; a disclosed deviation from the
registered grid).* The P1 tune (ended 06:37 UTC, clean) chose by the registered criterion rnj 0.24 / 0.32 / 0.32 and
rg 0.32 / 0.24 / 0.24 at 8 / 6 / 5 days; rnj at 6 and 5 days and rg at 8 days took the grid's top value 0.32, rnj
still rising there (5 days: 1200 -> 1284 MAST meters from 0.24 to 0.32; 6 days: 1300 -> 1334; rg 8 days flat, 1203 ->
1206), so the baseline may be under-tuned. Asked "Extend the rnj tolerance grid above 0.32 before the apply step?", the
user: "Yes, extend it". The grid (builder_tol.GRID, shared by both builders) becomes 0, .01, .02, .04, .08, .16, .24,
.32, .40, .48, .56, .64, .80, 1.00 (fractions of the median root depth); the whole grid is rerun on the same tuning
case-points (seeds 81-83, the eight layouts, 2 draws: 48 per length, 8, 6 and 5 days), every tol-0 tree reproduced, and
chosen by the same registered criterion (most MAST meters, then mean F1, fewer false lines, smaller tolerance). The
8-value choice is superseded; its rows stay as the record. Flynn's tuning and every other tune row are unchanged.
*Builder grid extension RESULT (btx, ended 2026-12-19 08:15 UTC, every chain exit 0; ~/runs/P1/passive/btx, copied
with md5 checked).* At X1 0b8b96b; every tol-0 tree reproduced (48 of 48 per length) and tune's eight values gave the
same rows (144 of 144 case-points). Chosen by the registered criterion (a registration, version 3): rnj 0.40 / 0.32 /
0.32, rg 0.32 / 0.24 / 0.24 at 8 / 6 / 5 days; every choice now inside the grid (accuracy falls above it). Only rnj at
8 days moved (0.24 -> 0.40: MAST 1380 -> 1479 of 2988 on the tuning cases; its curve is jagged: 0.32 gives 1350, 0.48
1142). rnj at 6 and 5 days: 0.32 = 1334 and 1284, 0.40 = 1309 and 1135. Committed with Flynn's tune values (unchanged,
pair rule the registered global one) as P1tune/builder_tol_P1.json and P1tune/flynn_tune_P1.json at 903f182
(exp/p1_20261218, pushed); PART=apply with P1P_BTX requested next. If Flynn's pair rule is later tuned too (the open
question), only Flynn's apply rows rerun.
*E2P PARTIAL readout (2026-12-19 10:33 UTC; 48 of 192 evaluations: seed 82 at 8 + 0 and 6 + 0, seed 81 at 8 + 0;
arm_compare at a1672e9 on the finished parts with WG's stored rows; not the final readout, which waits for all 12
steps).* MAST accuracy (16 cases each; s82 8 + 0 / s82 6 + 0 / s81 8 + 0): PROP (WGT) 99.9 / 98.7 / 99.2%, identical
to WG's on all 48; PROP - node price in the Re-selection (W0T) 96.3 / 97.8 / 97.8%; PROP - Re-selection (W0NT) 88.7 /
94.2 / 91.2%; PROP - wide node MIQP and end steps (WGBT) 60.8 / 59.7 / 61.5%, 0 of 60 cabinet lines found (PROP 59 of
60). Paired MAST (PROP wins / losses / ties, 48 evaluations): vs W0T 5 / 2 / 41 (both losses s82 6 + 0 M2p_0, M2p_1,
72 vs 74 of 74 meters, all node MIQPs proved in both arms: the price, not the solver); vs W0NT 25 / 4 / 19; vs WGBT
36 / 0 / 12. Solver: PROP 2 of 1447 topology node MIQPs stopped (gaps 18 and 29 H), WG 12 of 1459. Reading so far:
the wide node MIQP (with the end steps) carries the cabinet lines and most of the accuracy; the Re-selection adds
much; the node price adds a little with two losses on M2p at 6 + 0. Readouts in runs_mirror/E2P_partial (PC).
*P1.2R design (recorded 2026-12-19 11:31 UTC, before any row; the rerun of the stopped P1 closed-loop batch from
PROP's starts, the user: "Yes, stop it" to "Stop the P1 closed-loop part now and rerun it from WGT starts?").* Script
P1/phaseP1R.sh (66a7e3d, md5 07a88f12), code a6f837c (exp/wgt_20261219: the P1 tools of 9bdb0ab + WGT +
--dual-limits; no code change). Runs on the 96 development cases (81-86, L8, 2 draws): (1) PROP's 5 + 1 proposed day
from PROP's 5 + 0 starts (~/runs/WGT/full), the day as P1 closed ran WG's (corrected battery world on M, D3, P2, eta
from the passive hours, hourly loop WG at 240 s); the A halves rerun, not reused (D20's reuse was for WG's days);
(2) the DUAL day end on all 96: leader_fixed --dual --arms D --loop-arm WG --dual-limits WGT --certs --whole-tree
--audit; (3) NOORD 5 + 1 (cap_day 0) on copies of PROP's starts, its DUAL also with --dual-limits WGT, with the live
no-order checks; (4) OPT's 48 M days exactly as P1 closed (OPT's starts, loop W2, its own DUAL; disclosed: no
--dual-limits). Not here: P1.4 EDP (edp_wg.py hard-codes WG: a follow-up), RAND/EXC, seeds above 92. Each seed group
starts when its starts land (part file checked by preflight rows --expect 32); at the end every group copy is checked
line by line against the merged 96 starts. Readouts (wgt_readout tables, MAST first): PROP start -> DUAL end, NOORD
start -> end, NOORD vs PROP ends, OPT vs PROP ends on M. Estimate ~355-385 job-h, 13-18 h at 28 slots. The P0S-2 gate
as P1 closed's (D6 acknowledged), allowing exactly a6f837c's files over 9bdb0ab. Nothing adopted or frozen.
*Offer formation and cleanup (OF), recorded 2026-12-19 11:48 UTC before any row; the user's five findings of
2026-12-19 (unify A and M offer formation; clean up obsolete terms and log p_R as HG-W's; keep kappa_R with a clearer
meaning; research code first, then the standalone; regression tests and paired seed-81 checks before any rerun; kept
apart from the M-set aggregate-cap correction, branch exp/prop_standalone_audit_20261219, so each effect is measured
alone; core PROP unchanged; no freeze, no large rerun, no confirmation).* Found in the code (a1672e9): the A set
(households.Households) forms its own discrete menu (four sizes a direction from its state and own forecast, priced
as FLEX_MODEL.md), and the operator (probe_order_exact.menu) drops an offer outside the voltage band, the transformer
limit or the budget without resizing it. The M set (households.Microgrids, the battery world) returns no menu: its
holdable ranges go to probe.feasible_blocks, which clips each range to the voltage band, the budget and the
transformer and then cuts the clipped range into four sizes, so network limits and the budget resize M offers. Every
probing order (PROP's order_miqp, RAND-H and RAND-F's fill_order, EXC's exc_order, phase Q's random_order) reads the
same probe_order_exact.menu. Design: (1) Microgrids forms its own menu each hour, as Households: per direction k/4 of
its largest holdable change (k = 1..4, the same ranges from its exact charge and own forecast, at most its battery
power), each at the flat prices (the M set's pricing unchanged), sizes below households.MIN_KW not made; the operator
then filters as for A (band, transformer, budget; dropped, never resized); delivery, the controller, the charge and
pay-as-delivered settlement unchanged; the legacy "menus" (Rooms) and "flat" worlds unchanged for replays of their
rows. (2) Cleanup of the probing day where a term no longer decides anything under HG-W (HALF_GAP): pi_R, phi_R, the
order rate and day estimate behind phi_R, the passive-settle forms, the non-HG-W weight branches and their
switches, the first freeze's temporary devices; the passive rate stays (it sets each question's needed evidence
delta_R through kappa_R and the margin). The hourly log's p_R becomes HG-W's, p_R = 1/(1 + exp(g_R / 2)), with w_R
= 2 p_R. (3) kappa_R kept with its update rule; described as the realised effectiveness of the predicted probing
evidence (model approximation, parameter refitting, forecasting and physical delivery errors together). (4) Research
code first (branch exp/prop_offers_20261219 from 71769df, without the cap correction), cleanup and offers as two
separate commits, then the standalone regenerated and its documents synchronised. (5) Expected: x + 0 rows and every
A-set day unchanged in decisions (the cleanup is log-only; the A path is unchanged); M-set probing days change
(PROP and every probing baseline). Checked before any rerun: regression tests, paired seed-81 days against the same
code without the change (P1.2R's seed-81 rows, a6f837c, same starts), the standalone's equivalence on an A and an M
day.
P1.2R and OF (2026-12-19 11:50 UTC): P1.2R's M-set PROP days (48) and OPT's M days (48) will be superseded by
the cap correction and by OF; its A-set PROP days (48) and NOORD days (96) stay valid (the A path unchanged, the
cleanup log-only, no orders on a NOORD day). Asked "Keep the P1.2 rerun running as the pre-fix reference, or pause
it?", the user: "Keep it running". Its M days are the pre-fix reference for the paired checks (same starts).
*P1.1 passive APPLY RESULT (ended 2026-12-19 11:50 UTC, every chain exit 0; 438 outputs, copied to the PC with md5
checked; x + 0 only, so untouched by the cap correction and by OF).* Held-out seeds 84-86 (48 case-points per length;
MAST accuracy at 8 / 6 / 5 days): WG 98.5 / 97.4 / 94.5% (5 + 0: WG's start); SB-P2 56.6 / 53.3 / 49.8%; RNJ-t
(tol 0.40 / 0.32 / 0.32) 46.9 / 45.6 / 44.3%; RG-t (0.32 / 0.24 / 0.24) 40.6 / 36.8 / 34.1%; Flynn calibrated 19.7 /
19.3 / 19.0% (original 19.4 / 19.6 / 19.2% on all 48 of 84-86); Park 13.8 / 11.9 / 9.5% with 11 / 17 / 24 of 48 runs
failed (counted as nothing found). Cabinet lines found: WG 49 / 44 / 36 of 60, every baseline 0. All 96 (8 days): WG
99.0%, SB-P2 57.0%, RNJ-t 48.2%, RG-t 40.5%, the truth-selected best of the nine untuned builders 17.5%. Regime panel
N19 (8 + 0, 48 A cases): WG 99.3%, SB-P2 40.2%, RNJ-t 44.1%, RG-t 26.3% (tolerances not tuned on these layouts). The
WG rows are WG's (240 s); PROP's own 8 + 0 / 6 + 0 rows come from E2P. Tables P1A_table_*.md, N19_table_P1A.md
(runs_mirror/P1_apply).
*PROP's 96 starts (WGT full, 5 + 0, ended 2026-12-19 14:09 UTC; every lane exit 0; the final merge's known refusal
only, the merged starts preflighted: "PREFLIGHT PASSED ... n=96 kind=proposed worlds=battery:96"; copied to the PC,
md5 checked; starts_WGT_s8186.jsonl md5 2a711655).* Against WG's stored 5 + 0 rows, case by case: MAST WG 5682/5976
(95.1%), PROP 5717/5976 (95.7%), net +35 meters; trees identical on 88 of 96; PROP better on 5 (A2p_1 s83 56 -> 64,
M1_0 s85 45 -> 46, M2p_1 s82 57 -> 72, s83 52 -> 59, s84 47 -> 59), worse on 3 (M2p_0 s86 67 -> 66, M2p_1 s81 69 ->
68, s85 70 -> 64); all 8 differing cases had stopped node MIQPs under WG; right paths 4452 / 4416, behind cabinets
1917 / 1895 of 3312, cabinet lines 76 / 75 of 120, false lines 62 / 70. Solver: topology solves stopped 126 of 4299
in 42 cases (WG) vs 26 of 4160 in 11 cases (PROP; 8 of them in M2p_1 s83, gap up to 473 H). Wall 49.9 -> 73.8 job-h
(x 1.48). These are P1.2R's starts (already in use there). Readout runs_mirror/WGT_full/WGT_full_s8186.md.
*OF, code and correction (2026-12-19 14:37 UTC).* Branch exp/prop_offers_20261219 (from 71769df): C1 44688c6 (+
030956d) the cleanup, C2 2751916 (+ 852bcb5) the M menus, C3 5eb05f2 (+ ef077a9, cc032bd) the standalone; 690 tests
passed, none skipped; C1 decision-neutral against 71769df (weights bit-identical on 300 inputs, orders, a full smoke
day); A1_0 s81 5 + 1 first 3 hours identical at C1 + C2 (293 offers, 3 orders, 102.65 CNY); the standalone's check
8 (new): the study's and the standalone's first 3 hours identical on A1_0 and M2p_1 s81 (menus, kept offers,
orders, committed and settled CNY, delivered kWh, kappa_R, p_R, w_R; solves at fixed work limits). M2p_1 s81 hour
120: 307 own offers, all kept by the operator; before OF 368 blocks, 61 of them under 0.01 kW (empty or tiny ranges),
the others the same sizes and prices; resizing shows only in hours where the band, the transformer or the budget
binds. Correction of the design note above: with Z_DAY = 0 the margin is the target, so the passive rate decides
nothing (kappa_R acts only through `shrink`, the order's view of each rival's separation); it is an unused
passive-rate calculation of finding 2 and is removed in C1b (passive_rate, SAMPLE_HOURS, margin, Z_DAY, the KAPPA
switch's unused "leader" rule), decision-neutral, the hourly log's "passive" (this hour's passive evidence) kept.
BATTERY_VERSION 2: the preflight accepts v1 rows for starts and A days (A menus byte-identical) and refuses v1 on M
probing days.

*OF paired seed-81 check (recorded 2026-12-19 14:38 UTC, before any row; at OF's final head after C1b, against the
same code without OF, a6f837c = 71769df in the probing day; leaked cap in both, the cap correction measured apart).*
Starts: PROP's 96 starts (seed 81). (1) PROP 5 + 1 + DUAL on the 8 M cases (M2p, M2s, M0, M1, draws 0, 1) at OF and
at a6f837c side by side (the replica gives the noise floor; P1.2R's own seed-81 rows a second pre-OF run). (2) PROP
5 + 1 on 4 A cases (A2p_0, A2p_1, A1_0, N0_0) at both, day only: expected identical. (3) RAND-H rep 1, RAND-F rep 1
and EXC on M2p_1 and M1_0 at both, plan = the same version's PROP day, day only. (4) Check 8 extended to the full 24
hours (work limits, deterministic) on A1_0 and M2p_1. Read: on every day of OF, each order is one of its
participant's own offers (never resized), within the hour's and the day's budget, the power cap and HOMES; delivered
kWh and settled CNY as the world's rules give (M: flat prices on delivered energy; A: pay as delivered); on the
a6f837c days, how many ordered M blocks were resized; then MAST first, cabinet lines, false lines, committed and
settled CNY, delivered kWh, the solver check, case by case against the replica; for the baselines their spend
against the plan (D6's r_S). Estimate about 60 job-h. No freeze, no rerun beyond these.
*E2P PARTIAL 2 (2026-12-19 15:54 UTC; 96 of 192: 8 + 0 on seeds 81-84, 64 cases; 6 + 0 on 81-82, 32; readout
arm_compare on copies, ~/readouts/E2P_partial2, runs_mirror/E2P_partial2 cmp_d8.md md5 2833d7da, cmp_d6.md c5675c8e).*
MAST accuracy, 8 + 0 / 6 + 0: PROP 99.4 / 98.4%, W0T (PROP - node price in the Re-selection) 96.5 / 97.2%, W0NT (PROP
- Re-selection) 90.4 / 94.0%, WGBT (PROP - wide node MIQP and end steps) 58.1 / 58.8%; WG 99.3 / 98.4% (PROP's tree
equal to WG's on all 32 at 6 + 0, one better at 8 + 0). Cabinet lines of 80 / 40: PROP 78 / 34, W0T 78 / 35, W0NT 77 /
34, WGBT 0 / 0. Paired (wins / losses / ties of PROP): vs W0T 8/3/53 (p 0.11) / 3/4/25; vs W0NT 34/2/28 / 12/4/16; vs
WGBT 48/0/16 / 26/0/6. Node price: PROP's wins are large (8 + 0: +7 to +27 meters, +122 over its 8 wins, -6 over its 3 losses; 6 + 0: +9
to +13), W0T's small (+1 to +3) but one at 6 + 0 is a cabinet line (M1_1 s81: W0T 52/52, PROP 49/52 with 12 right
paths); at 6 + 0 on seeds 81-82 the node price is a wash (net +23 meters over 7 cases, 4 W0T wins). Solver (8 + 0 /
6 + 0): stopped node MIQPs PROP 1 of 1888 / 4 of 1116 (gaps up to 18 / 40 H), W0T 3 / 3, W0NT 2 / 2, WG 14 / 21.
*The user's decisions on OF's eight open points (2026-12-19 15:02 UTC; it reached the code agent mid-run, read from
its transcript at 16:00).* (1) Remove passive_rate, SAMPLE_HOURS, Z_DAY, margin and the rates; use target(k) for
question filtering and closure; keep PLACE_MARGIN, q_R(0) in the order objective and the hourly "passive" log. (2)
Remove the KAPPA switch and the "leader" branch; keep kappa_R's usefulness form, update, p0 = 0.5, bounds and its use
through shrink(); kappa_R = the realised effectiveness of predicted probing evidence (model approximation, parameter
refitting, forecasting and physical delivery errors); remove ask()'s unused return values. (3) Regenerate the
standalone and its documents; walkthrough.html if its generator exists, else mark it outdated. (4) BATTERY_VERSION 2
approved; v1 passive starts and A-set rows accepted where their equivalence is verified; v1 M-set probing rows are
historical references only; NOORD equivalence verified before its rows are reused; the aggregate-cap correction
versioned apart from OF, both versions recorded in every relevant result and preflight check. (5) The unified A/M
discrete offers, the common down-then-up order and MIN_KW = 0.01 kW approved; MIN_KW a market-resolution assumption,
separate from identification; participants' offers independent of network limits and budgets; the operator rejects,
never resizes; for PROP, RAND-H, RAND-F and EXC. (6) Keep "offered" and "kept" with explicit counting (no zero
options); keep accepted offers, ordered and delivered energy, committed and settled costs and physical-limit
diagnostics; no unnecessary diagnostic calculations in normal execution. (7) One full-precision committed cost
internally, rounded only for presentation; committed for budget enforcement, settled for reported expenditure and
matched-spend comparisons. (8) Keep the 3-hour A/M check as a fast regression; before any freeze, a full 5 + 1
end-to-end equivalence (s81 A1_0, M2p_1, from the actual 5-day trees, 24 hours and the final DUAL, deterministic
settings, apart from wall-clock performance). Also: C1b separate and decision-neutral against the reference (need,
kappa_R, questions, orders, observations, trees), closure-boundary tests, kappa symmetry and shrink tests kept, the
strict test set with no failure or skip; budget reset, ETA_HOURS, certificate consistency, data provenance and
batch-failure handling followed up separately. Experiments: OF and CAP stay separate changes, but "a mandatory
four-arm paired experiment is no longer necessary": a seed-81 comparison of the original and the final corrected
resource models first, OF's and CAP's single effects only if it shows material discrepancies; no paired-day
experiment, large rerun, freeze or confirmation until the review is complete; 93-94 untouched. So the paired seed-81
check above (5748d4f) is SUPERSEDED, not run. Done so far: C1b 1054fca (720 tests passed, none skipped; check 8
identical), of_check 09e741d (P0's stored v1 seed-81 rows: OF CHECK PASSED on 16 days, all 1796 M orders own-range
blocks, none resized at those days; r_S 0.913-1.0). In progress: CAP branch (exp/prop_cap_20261219, the hunk of the
audit's correction alone, CAP_VERSION), points 5-7, the combined head exp/prop_ofcap_20261219, the NOORD and A
equivalence checks (a6f837c vs the combined head, deterministic) and point 8's end-to-end check.

*Seed-81 comparison of the resource models, PLANNED 2026-12-19 16:03 UTC (for review; not run).* Original = battery
v1 with the leaked cap: P1.2R's own seed-81 PROP M rows (a6f837c, PROP's starts, DUAL ends; already run). Final =
battery 2, cap 2 at the combined head: PROP 5 + 1 + DUAL on the same 8 seed-81 M cases (M2p, M2s, M0, M1, draws 0,
1), the same starts and commands as P1.2R's prop items; then RAND-H 1, RAND-F 1 and EXC on M2p_1 and M1_0 (days
only, plan = the final PROP day) as a mechanism check. A days and NOORD days are not run: they are reused once their
equivalence checks pass. Read: of_check on both (feasibility; resized blocks and cap-binding hours in the original);
case by case MAST first, cabinet lines, false lines, committed and settled CNY, delivered kWh, orders, the solver
check. Material (then OF and CAP apart): any of_check violation; a MAST change of 1 point pooled or a cabinet line
found or lost on a case whose node MIQPs all proved in both; settled CNY or delivered kWh pooled changed by 10% or
more. About 25 job-h.
*E2P PARTIAL 3 (2026-12-19 17:53 UTC; 6 + 0 now on seeds 81-84, 64 cases; cmp_d6b.md md5 ea6c6a38, runs_mirror/
E2P_partial2).* MAST at 6 + 0: PROP 98.1%, W0T 97.0%, W0NT 91.6%, WGBT 56.7% (0 of 80 cabinet lines), WG 97.7%;
cabinet lines PROP 62, W0T 64, W0NT 63 of 80. PROP vs W0T 7/7/50 (all proved: 7/6/44): PROP's 7 wins +6 to +13
meters (+59), all on M0, N0 and A1_0 s82; W0T's 7 wins +1 to +3 (+14), all on M1, M2p and M2s, two of them a cabinet
line (M1_1 s81, M2s_0 s84). So at 6 + 0 the node price helps where there is no cabinet (M0, N0) and costs a little,
twice a cabinet line, on cabinet layouts. PROP vs W0NT 28/7/29; vs WGBT 50/0/14. Solver: stopped node MIQPs PROP 9 of
2433 (gaps up to 99 H), W0T 8, W0NT 7, WG 51.
*E2P 8 + 0 COMPLETE (96 cases, seeds 81-86; merged d8_E2P_s8186.jsonl 96 rows md5 3bd92a65, preflight passed;
readout 2026-12-19 19:23 UTC, cmp_d8f.md md5 ed6fe2c0, runs_mirror/E2P_partial2).* MAST: PROP 99.1% (A 99.5%, M
98.6%), W0T 96.9%, W0NT 90.5%, WGBT 58.0%, WG 99.0%. Cabinet lines of 120: PROP 109, W0T 107, W0NT 106, WG 107, WGBT
0. Paired, PROP vs: W0T 10/5/81 (p 0.15; all proved 8/4/79); W0NT 47/3/46 (p 2e-11); WGBT 72/0/24 (p 2e-22); WG
1/0/95. Node price at 8 + 0: PROP's 10 wins +7 to +27 meters (+139), on every layout family; W0T's 5 wins +1 or +2
(+8), on A1, M2p and M2s; in M2p_1 s85 PROP keeps both cabinet lines that W0T loses (W0T one meter more). Solver:
stopped node MIQPs PROP 2 of 2713 (gap 32 H), W0T 4, W0NT 3, WG 21, WGBT 0 of 11.
*E2P ENDED CLEAN (2026-12-19 21:17 UTC; every chain exit 0; 8 + 0 96/96, 6 + 0 96/96; d6_E2P_s8186.jsonl md5
253eccc8, d8 3bd92a65; all 58 outputs copied to the PC, md5 checked, runs_mirror/E2P; the script's readouts
E2P_d8.md, E2P_d6.md).* 6 + 0, 96 cases: MAST PROP 98.0% (A 99.1%, M 96.9%), W0T 97.1%, W0NT 91.3%, WGBT 55.5%, WG
97.8%; cabinet lines of 120 PROP 89, W0T 91, W0NT 90, WG 92, WGBT 0. Paired, PROP vs: W0T 8/7/81 (p 0.5; all proved
8/6/74); W0NT 40/8/48 (p 2e-6); WGBT 74/0/22 (p 5e-23); WG 4/1/91. Node price at 6 + 0: PROP's 8 wins +6 to +13
meters (+67), on M0, N0, A1_0 s82 and A2s2_0 s85; W0T's 7 wins +1 to +3 (+14), all on M1, M2p and M2s, two of them a
cabinet line (M1_1 s81, M2s_0 s84). Solver: stopped node MIQPs PROP 10 of 3469 (gaps up to 99 H), W0T 9, W0NT 8, WG
68, WGBT 1 of 7. Reading of E2P (PROP's ablation, x + 0): the wide node MIQP with the end steps is essential (58.0 /
55.5% without, no cabinet line found); the Re-selection is necessary (47/3 and 40/8 cases); the node price in the
Re-selection gains 2.2 / 0.9 MAST points pooled, with large wins on every family at 8 + 0 and on cabinet-free layouts
at 6 + 0, but at 6 + 0 it costs small amounts on cabinet layouts (two cabinet lines); not significant by the paired
sign test at either length (p 0.15, 0.5).
*OF and CAP, code DONE (2026-12-19 21:28 UTC; review pending).* CAP: exp/prop_cap_20261219 e9e5aec (on 71769df,
order_cap's hunk alone, CAP_VERSION 2 recorded in run_switches "cap" and the preflight; test_order_cap). OF: exp/
prop_offers_20261219 5e48e81 (after 1054fca, 09e741d: 6ff180a MIN_KW = the market's resolution, 0.01 kW; 39adcb1
the hour's menu built once, "kept" from the order's own menu, offered/kept conventions written, the hourly `fit`
removed, `at_limit` added; 5e48e81 one full-precision committed cost and full-precision settled). Combined head
exp/prop_ofcap_20261219 90e65e0 (b6288b8 merges CAP; the preflight takes M probing days only at battery 2, cap 2,
starts and A days at 1 or 2; of_check's cap by the row's version; check_equivalence --e2e). Tests at 90e65e0: 739
passed, 0 skipped, 0 failed (strict); check_equivalence 8 of 8. Point 7 on P0's stored seed-81 rows: settled day
totals move by at most 0.0024 CNY, r_S by less than 1e-5; the RAND plan and D6's r_S read settled. Equivalence,
deterministic (timed solves stopped at 10 work units, frozen clock): D1 NOORD 5 + 1 on M2p_1 and M1_0 s81, a6f837c vs
90e65e0: identical data, questions, leaders, hourly open/need/kappa, day row, DUAL record (log-format and switch
records apart); D2 A1_0 s81 5 + 1: identical data, 11 orders, committed CNY, questions, DUAL (settled 121.333 ->
121.332992 at full precision); D3 point 8, study vs standalone at 90e65e0 from PROP's 5-day trees (24 hours, DUAL,
certificates): A1_0 (2175 offers, 11 orders, 129.7 CNY committed, 121.3 settled, 36.44 kWh) and M2p_1 (7344 offers,
24 orders, 759.6 / 728.7 CNY, 292.32 kWh, 5 question rebuilds) identical in every compared field. Reruns under
(battery 2, cap 2): every x + 0 row stays (no orders); A-set probing rows stay (D2); NOORD M rows are equivalent (D1,
and with cap_day 0 no order is placed, so neither offers nor the cap enter the data) but the preflight refuses v1
NOORD M rows until the user rules on their reuse; every v1 M probing row with orders (PROP, OPT, baselines) is
historical and is redone at the combined head, first the planned seed-81 comparison.
*P1.2R ENDED CLEAN (2026-12-20 00:49 UTC; every chain exit 0; starts check: the 3 group copies equal the merged
96 line for line; rows PROP M 48, A 48, NOORD 96, OPT M 48, every one with its DUAL end; all 982 outputs copied to
the PC with md5 checked, runs_mirror/P1_closedR; code a6f837c = battery 1, cap 1).* Valid under (battery 2, cap 2):
the A set (48 cases; N0 in A). A, MAST: PROP's 5 + 0 start 97.6% -> NOORD 5 + 1 with DUAL 99.2% -> PROP 5 + 1 with
DUAL 99.4%; PROP vs NOORD on A 5 better, 2 worse; cabinet lines 54 vs 52 of 60. Historical only (battery 1, leaked
cap): the M set, start 93.8% -> NOORD 96.7% -> PROP 99.5% (29 better, 2 worse; cabinet lines 52 vs 40 of 60); OPT
98.8% vs PROP 99.5% on the 48 M (2 better, 1 worse). Pooled 96 (mixed versions, for the record): start 95.7%, NOORD
97.9%, PROP 99.5%; stopped topology solves NOORD 12, PROP 0. NOORD M rows: equivalent under OF and CAP (D1); their
reuse waits on the user's ruling. Wrong certificate: 1 of 60 checks, A2p_0 s85, PROP 5 + 1 (an A row, valid): a
false 30-meter cabinet line certified at day 1 with gaps 4.93 (node decided; m = 4.6); NOORD and OPT none.
*OFC (the seed-81 comparison of the resource models) LAUNCHED 2026-12-20 06:12 UTC (the user: "Yes, start it").*
Script OF/phaseOFC.sh (7042411, md5 c3709f3d) at the combined head 90e65e0 in ~/Topo_OFc, ~/runs/OFC; the box
restarted at 05:33 UTC (54.164.114.150). Before any row: of_check on the original seed-81 M days passed (8 days, 770
orders, all own-range blocks, none resized; 2 order hours at the power cap, both on M2s_1). Estimate about 14 job-h
(12-20), below the plan's 25.
*OFC RESULT 2026-12-20 (ended clean 08:32 UTC; readout OF/READ_OFC.md, copied, md5 123/123 OK).* Every chain exit 0;
of_check PASSED on the original 8 days, the final 8 PROP days and the 6 baseline days. MAST first: pooled 497/498
(99.8%) original and final, the same 8 trees (whole and on the meters), cabinet lines 9 / 9 of 10, false lines 1 / 1
(M1_1, both). Settled 4844.8 -> 4797.0 CNY (-1.0%; per case -8.6% on M0_1 to +8.2% on M2p_0), delivered 2038.5 ->
2003.4 kWh (-1.7%; M2s_1 -9.8%), orders 770 -> 684 in 192 -> 188 order hours; the original's 770 blocks were all its
own range, none resized; order hours at the power cap 2 -> 2 (M2s_1 2 -> 0; M2p_0, M2s_0 0 -> 1). Solver: DUAL's node
MIQPs 359 / 405 proved, 0 stopped on both sides; nothing rests on a stopped solve. Certificates (from the ends): M2p_0's 2
cabinet lines certified at final (0 of 2 found certified at original), elsewhere the same; 0 wrong on both sides.
Baselines (plan = the final PROP day): r_S 0.975-1.000, all feasible; day F1 on M2p_1 PROP 0.964, EXC 0.964, RAND-F
0.945; on M1_0 PROP 1.000, all three 0.914. The four material criteria: none met -> MATERIAL: no. By the plan, the
separate OF and CAP effects are not needed. Remaining by INVENTORY P4-OF: rerun the M probing rows with orders at
battery 2 / cap 2 (PROP, OPT, baselines) and the NOORD reuse ruling, after the user's review.
*P1.2M, the M-set probing rows at the corrected resource model: PLANNED 2026-12-20 (the user: "Yes, plan them" to "Plan
the M probing reruns at the corrected model next?"). Recorded before any row; nothing runs before the user's go.*
Why: v1 M probing rows (battery 1, cap 1) are historical only (decision 4 of 2026-12-19). OFC found no material
difference on seed 81, but the tables must rest on rows made by the code they describe. What stays: every x + 0 row
(PROP's 96 starts, OPT's starts, E2P, P1.1), every A-set probing row (P1.2R's A PROP and NOORD days and ends), and
OFC's 8 seed-81 M PROP rows (code 90e65e0, the same starts file, md5 2a711655, and the same commands: they are the
final rows for seed 81, merged in, not rerun).
Code: the combined head 90e65e0 (exp/prop_ofcap_20261219; battery 2, cap 2), pushed; a new sha only for the NOORD
exception below (preflight only, with tests), named before launch.
- M1. PROP 5 + 1 + DUAL on the 40 M cases of seeds 82-86 (M2p, M2s, M0, M1 x draws 0, 1), from PROP's starts, with
  P1.2R's prop steps exactly (day_replay ... START_CLIMB=0,SWITCH_CLIMB=0 --arm VAL0, PTID_ETA_HOURS=120; DUAL
  leader_fixed --dual --arms D --loop-arm WG --dual-limits WGT --certs --whole-tree --audit; rows --end; wrong).
  About 53 job-h (P1.2R's M PROP items: 63 job-h for 48).
- M2. OPT's 48 M days + DUAL as P1.2R ran them (OPT's own starts, md5 ad589aff concatenated; the day with --arm VAL0;
  its own loop W2, no --dual-limits), at 90e65e0. Gate first: the cleanup (C1, C1b) must not change OPT: OPT's day in
  the deterministic mode on A1_0 s81 at a6f837c and 90e65e0 is identical (A rows carry no battery or cap). If it is
  not, OPT is not run and the difference is reported. About 62 job-h.
- M3. NOORD's 48 M rows: no orders, so the OF and CAP changes cannot reach them; D1 found them identical on M2p_1 and
  M1_0 s81 (deterministic, a6f837c vs 90e65e0). The user's choice (decision 4: "verify NOORD equivalence before
  reusing"):
  (A, recommended) verify, then reuse: the same deterministic check on the other 6 seed-81 M cases (all 8 layouts and
  draws, about 2 job-h); if all identical, P1.2R's 48 NOORD M rows and ends are reused, labelled "v1, equivalence
  verified at v2", accepted by a named preflight exception (the 48 files' md5 and this note); any difference -> (B).
  (B) rerun NOORD's 48 M days + DUAL at 90e65e0, about 106 job-h (P1.2R's NOORD DUAL is its heaviest step).
- M4. D6 spend gate again at v2 (the P0S-2 smoke cases, seed 81, repetition 1, fill "repair"): RAND-H, RAND-F and EXC
  days on M2p_0 and M2s_0 (plan = OFC's final PROP day) and A2p_0 (plan = P1.2R's PROP A day), with OFC's M2p_1
  days; baseline_ratio.py --gate 0.95. Under v1 the gate failed (RAND-F median r_S 0.927, plan hours stopped at the
  power cap in 51 of 96); OFC's six baseline days at v2 gave r_S 0.975-1.000. Reported to the user as input to the
  open RAND revision; it starts no P1.3 row. About 6 job-h.
Checks: the strict pytest list and the preflights (battery 2, cap 2 on every new M day); of_check on every new PROP,
OPT and baseline day; the solver check. Readout: P1.2's M table (start / NOORD / PROP / OPT; MAST first, right path,
behind cabinets, F1, extra lines; certificates second, wrong ones named), the pooled A + M table with P1.2R's A rows,
spend (committed, settled, delivered), and the new M rows case by case against P1.2R's v1 rows (historical, beside).
Total: about 125 job-h with (A), about 230 with (B); a few hours wall at 48 slots. Not here: P1.3 (after the RAND
decision), seeds 93-94, the EDP hold-outs, any freeze, tag or confirmation.
P1.2M script P1/phaseP1M.sh (3aa3966, md5 c7b9ec43, 1033 lines, NOORD_MODE=reuse|rerun, no default), pinned at
fbe496d (exp/p1m_noord_reuse_20261220 = 90e65e0 + preflight rows --v1-noord-reuse, which accepts exactly P1.2R's 24
NOORD M files by md5, and its tests). PC DRYRUN passed in both modes (294 / 431 steps); SCHEDTEST passed only with a
stand-in lock (no flock under Git Bash), so it runs on the server before launch. The gate checks M2 (OPT, A1_0) and M3
(NOORD, 6 cases) are queued on the PC behind the shared lock, not run yet. Estimates at 48 slots: reuse about 100-122
job-h, 4-5 h wall; rerun about 205-228 job-h, 7-8 h wall.
P1.2M gate checks RUN ON THE SERVER 2026-12-20 (the user: "Yes, start it" to "Start the server to run the gate checks,
then P1.2M (NOORD reused if the checks pass)?"; the PC queue never ran, stopped behind the shared lock): deterministic
(work limit 10, frozen clock), a6f837c vs 90e65e0: OPT's day + DUAL (loop W2) on A1_0 s81 IDENTICAL; NOORD 5 + 1 on
M2p_0, M2s_0, M2s_1, M0_0, M0_1, M1_1 s81 IDENTICAL (with D1: all 8 seed-81 M cases). Compared: data, lead_end,
targets, hourly, day, end_trace, dual, penalty and the solve counts by kind; differences only in named log-format
fields (removed: fit, terms, committed 0, devices, estimate; new: at_limit, p_R, solver kept/offered; settled to 3
decimals; the switches record). Strict pytest at fbe496d 740 passed; the reuse exception on P1.2R's 12 NOORD M pairs
24/24 as expected; the readout ran on stand-in rows; SCHEDTEST passed on the server. So NOORD_MODE=reuse and OPT's
items run. P1.2M LAUNCHED 11:54 UTC (~/runs/P1M, ~/Topo_P1M at fbe496d, 48 slots).
*P1.2M RESULT 2026-12-20 (ended clean 15:42 UTC; readout P1/READ_P1M.md; copied, md5 415/415 OK).* Every chain exit
0; rows PROP M 48 (40 new + OFC's 8), OPT M 48, NOORD M 48 (v1 copies, equivalence verified at v2), 9 baseline days;
of_check PASSED on every new PROP, OPT and baseline day. M table (48 cases), MAST first: start 93.8%, NOORD 96.7%,
PROP 99.6% (2976/2988; cabinet lines 52 of 60, 28 certified; extra lines 8), OPT 99.4% (2970/2988; 52 of 60, 26
certified). PROP vs start better on 41, worse on 1; vs NOORD better on 29, worse on 2; OPT vs PROP better on 1, worse
on 4. Pooled A + M (A = P1.2R's rows): start 95.7%, NOORD 97.9%, PROP 99.5% (cabinet lines 106 of 120). Wrong
certificates: none in the rows; the full check finds only the known A2p_0 s85 (P1.2R). Solver: PROP's DUAL 2018 node
MIQPs proved, 0 stopped (A: 1960 / 0); OPT 11 stopped (max 108.86 H); NOORD 11 (max 90.17 H, v1 as used). Against the
v1 rows (historical): PROP v2 = v1 on 47 cases, better on 1 (M1_0 s85, 50 -> 52 of 52), worse on 0; OPT v2 98.8% ->
99.4% (better 1, worse 2; CORRECTED 2026-12-20: not all on stopped solves, see below). Spend, PROP M: settled 25543.7 -> 25943.2 CNY (+1.6%), delivered
11022 -> 11170 kWh (+1.3%), orders 4119 -> 3683. D6 spend gate again at v2 (the P0S-2 cases, seed 81, rep 1, plan =
PROP's day; reported, not gated): RAND-F median r_S 0.955 (v1 0.927; 0.935-1.000), RAND-H 0.959 (v1 0.960;
0.897-1.000), EXC 0.999; both RAND medians now >= 0.95, but 2 of 4 days below 0.95 for each, and the power cap still
stops RAND in 54 (RAND-F) and 47 (RAND-H) of 96 plan hours. The RAND revision before P1.3 is the user's decision.
*P1.2M supplement (2026-12-20, the user's item 6; P1/READ_P1M_supp.md).* Solver-controlled PROP vs NOORD (5 + 1, DUAL
end), MAST first. A + M: all 96 cases PROP 99.5% vs NOORD 97.9% (better 34, worse 4, sign test p 6e-07); both days'
DUAL topology solves all proved (88 cases) 99.5% vs 98.5% (27 / 4, p 3.4e-05); and the start's too (83) 99.5% vs
98.6% (23 / 4, p 0.0003). M: 41 cases proved on both, 99.6% vs 97.7% (22 / 2, p 3.6e-05), cabinet lines 41 vs 35 of
46. A: 99.4% vs 99.2% (5 / 2, p 0.45), the same on the proved subsets: on A the probing day's gain over NOORD is small
and not significant. The 8 cases left out are NOORD's stopped solves (7 M2p/M2s, A2p_1 s84; PROP stopped none); PROP
is worse than NOORD on 4 cases, all with every solve proved (M2p_0 s86, M1_1 s81, A2p_0 s86, A2s2_1 s84; 1 meter
each). By layout (PROP MAST; NOORD; start): M2p 99.2 (94.3; 91.0), M2s 99.8 (97.5; 95.1), M0 100.0 (98.9; 97.1), M1
99.5 (96.5; 92.5), A2p 98.9 (98.6; 94.4), A2s2 99.9 (100.0; 99.4), N0 100.0 (100.0; 99.5), A1 99.0 (98.1; 97.6); the
M gain is largest on M2p (cabinet lines 18 vs 12 of 24) and M1. CORRECTION: OPT v2 against v1 changed on 3 M cases,
not all on stopped solves: M2p_1 s84 better (51 -> 73; stopped solves 7 -> 1), M2p_1 s86 worse (74 -> 73; 1 stopped
at v2), M0_0 s83 worse (55 -> 53, every solve proved on both sides: a change from the corrected resource model's
orders, not the solver). The earlier "all rest on stopped solves" (and "both" above) was wrong.

*Decision on RAND before P1.3 (2026-12-20, the user): "Proceed with planning P1.3 using the existing registered RAND
fill (`repair`) unchanged. Both RAND variants now meet the original median spend-matching criterion. Record this
decision and the previous gate failure before launching."* Recorded before any P1.3 row. Gate history (D6: median
settled-spend ratio r_S of the registered fill at least 0.95 on the seed-81 smoke, RAND-H and RAND-F each):
(1) P0S-2, 2026-12-19 00:06 UTC, v1 resource model (battery 1, the leaked cap), WG's days as plans, M2p_1, M2p_0,
M2s_0, A2p_0 s81, rep 1: RAND-F 0.927 (0.913, 0.924, 0.931, 0.998) FAILED; RAND-H 0.960; EXC 1.000; plan hours at the
power cap 51 / 44 of 96; the D6 amendment narrowed "before any P1 row" to P1.3 and required a revision or the user's
decision. (2) P1.2M M4, 2026-12-20, v2 (battery 2, cap 2), PROP's days as plans, the same four cases, rep 1: RAND-F
0.955 (0.935, 0.937, 0.972, 1.000), RAND-H 0.959 (0.897, 0.924, 0.994, 1.000), EXC 0.999; both medians at least 0.95,
so the registered criterion is met; 2 of 4 days below 0.95 for each RAND rule; the power cap still stops RAND in 54
(RAND-F) and 47 (RAND-H) of 96 plan hours. No revision: fill "repair" as registered; from P1.3 on the ratios are
reported as measured, with their full distribution and the sensitivity below.

*P1.3 PLAN (2026-12-20, for the user's review; nothing runs before the user's go): targeting and economics, PROP
against RAND-H, RAND-F and EXC at matched settled spend.* The user's points 1-7 of 2026-12-20, made concrete.
- Arms (point 1, as registered 2026-12-18, D6/D22): RAND-H x 5 (reps 1-5), RAND-F x 2 (1-2), EXC x 1, fill "repair",
  EXC 1 W, the registered streams; seed 81 first (stage 1, 16 cases), then all 96 development cases (stage 2, seeds
  82-86, 80 cases): 768 baseline days, each with its DUAL end. The 15 v2 days already made (rep 1 of each rule on
  M2p_1, M1_0 s81 in OFC; on M2p_0, M2s_0, A2p_0 s81 in P1.2M M4; code 90e65e0 / fbe496d, which differ only in
  preflight.py) are P1.3's rows (same starts, plans and code behaviour), listed by md5; P1.3 adds their DUAL ends.
- Fairness (point 2). The comparator is PROP's 5 + 1 day of the same case: M = P1.2M's v2 rows, A = P1.2R's rows
  (valid under battery 2, cap 2). Every baseline day: the same start row (PROP's starts_WGT_s8186.jsonl, md5
  2a711655; the day log names it), the corrected resource model (battery 2, cap 2: M days' rows preflight
  versions=b2/c2), the same settings as PROP's day (P2, PTID_ETA_HOURS=120, D3, --arm VAL0, the hourly loop's 240 s
  solves), the same budget (12, 2000, 30000, 20000), power cap, transformer, band margin and 12-participant limit,
  and the same DUAL day end (leader_fixed --dual --arms D --loop-arm WG --dual-limits WGT --certs --whole-tree --audit;
  rows --end --dual-limits WGT). Changes from the 2026-12-18 text, none methodological: PROP replaces WG (its starts,
  days as plans, DUAL limits); the world is battery 2 (participants form their own menus, MIN_KW 0.01 kW for every
  policy, the operator filters and never resizes) and cap 2 (the cap from the passive days only).
- Validation gates. G0 (before stage 1, must): the pinned code (fbe496d unless the script needs a readout-only
  change, named before launch), strict pytest, preflight settings for every kind, inputs and the 15 reused days by
  md5, SCHEDTEST on the server. G2 (before stage 1, must): exogenous data and reading noise matched. By code: the
  case's loads, PV and PCC voltage come from streams keyed by the case and day (main_cases), and the meters' gain and
  reading errors from one stream per case (physics.Meters, SeedSequence [20261125, 14, key]) drawn in a fixed call
  sequence, so they match if every policy reads the same arrays in the same order. Test: on seed-81 days (PROP and a
  rep-1 RAND-H, RAND-F and EXC day of 2 cases, one A, one M), the exogenous series and the realised reading errors
  (measured against true, less the fixed gains) are equal hour by hour and meter by meter. Any difference stops P1.3
  and goes to the user. G1 (after stage 1, must): every chain exit 0; rows preflight on every day; baseline_ratio's
  checks (each day's plan equals PROP's day, no order outside the plan hours or above the target, one row per case,
  rule and rep, every rep present: "BASELINE CHECK PASSED"); of_check on every day; DUAL ends checked (--dual-limits
  WGT); per hour the power cap and budget equal PROP's day; the solver check. Then the stage-1 readout goes to the
  user; stage 2 starts on the user's word.
- Spend (point 3), per rule, A, M and A + M: r_S = settled(baseline day) / settled(PROP's day) per case and rep, its
  distribution (median, quartiles, min, share below 0.95), the per-case mean over reps, the aggregate ratio (sum of
  settled over the cases / PROP's sum), r_C (committed), delivered kWh and its ratio to PROP's, participants ordered
  (homes, and per order hour), procurement (order) hours, plan hours by stop reason (target, cap, homes, band,
  transformer, no offer), unspent CNY, up / down counts. Sensitivity: every accuracy comparison again on the cases
  whose per-case mean r_S is at least 0.95 (per rule; the number of cases kept stated), beside the full sample.
- Accuracy (point 4), MAST first, then right path, behind cabinets, cabinet lines found (of the truth's), extra (false)
  lines, certificates (certified, found; wrong: rows and the full check), solver status (DUAL topology node MIQPs
  proved and stopped, gaps in H against m = 4.6, differences resting on a stopped solve, and every paired comparison
  again on the cases where both days' DUAL solves all proved). A, M and A + M. Repetitions are averaged within each
  case before any paired comparison (per-case mean MAST over RAND-H's 5 and RAND-F's 2 reps). Paired: PROP against
  each rule, per case: better / worse / tie, the exact two-sided sign test, the mean difference in meters kept.
- Interpretation (point 5): the main tests of topology-targeted procurement are PROP vs RAND-H (the same hours and
  hourly amounts, random participants and directions) and PROP vs EXC (the same hours and amounts, the most power).
  PROP orders in 95.1% of all hours (2192 of 2304: A 1123, M 1069 of 1152), so RAND-F's random timing moves little;
  its timing effect is read with caution.
- Budget (from P1.2R / P1.2M timings: a 5 + 1 day plus DUAL plus wrong is about 1.6 job-h on an M case, 1.2 on A1,
  A2p, A2s2, 0.7 on N0; baseline days ran at or below PROP's day time): about 1.3 job-h per baseline day. Stage 1:
  128 days (113 new + 15 DUAL-only), about 155-170 job-h, 3.5-4.5 h wall at 56 slots. Stage 2: 640 days, about
  830-870 job-h, 16-18 h wall at 56 slots. Total about 1000 job-h (the registration's estimate was about 920).
  Plus the readout and checks, under 5 job-h; the code work (script, readout, the G2 test) on the PC.
- Not here (point 7): the psi sensitivity, the transfer experiments (P1.5) and the EDP evaluation (P1.4) stay in the
  next plan; no further methodological change; no freeze, no independent confirmation; seeds 93-94 untouched; the
  EDP hold-out feeders never accessed.
*P1.3 APPROVED 2026-12-20 for stage 1 only (the user: "I approve the P1.3 experimental plan. Proceed with implementation
and run Stage 1 (seed 81) first" ... "Do not start Stage 2 without my review. No freeze or independent confirmation.
Keep seeds 93-94 untouched."). The user's clarifications, recorded before any P1.3 row:
- G2, made precise: verify the noise mechanism actually used (node_study.Meters: fixed gains from physics.Meters,
  seeded by [SEED, seed, blocks, per]; the relative errors of hour h from their own stream [SEED, 4, seed, n, h]), and
  compare across policies the underlying random draws, the fixed meter gains, the relative measurement errors, the
  exogenous loads, PV and PCC voltage, and the initial device states. Absolute measurement errors may differ (probing
  moves the true operating point); for zero or near-zero measurements the draws are compared directly. A genuine
  mismatch stops P1.3 and goes to the user. (Noted from the code: the hour stream's key has the seed and n but not the
  layout or draw, so cases of one seed with the same n share their hourly draws, e.g. A2p and M2p (n74); see the
  dependence point below.)
- Fairness: the registered RAND "repair" unchanged; identical initial conditions, resource models, physical
  constraints and DUAL settings; state of charge, available offers and operating states then evolve with each
  policy's own orders (not held equal).
- Economics: the matched spending target (the plan) kept apart from the actual settled expenditure; the full r_S
  distribution, the aggregate ratios, delivered energy, and the r_S >= 0.95 sensitivity.
- Statistics: repetitions averaged within each case before paired comparisons; effect sizes (paired MAST difference
  in meters and points, with a confidence interval), repetition variability (per case, across reps), layout-level
  results, solver-controlled comparisons; the dependence between paired A and M cases accounted for (the A and M
  cases built on the same feeder and draws counted as one cluster: cluster-level sign test and cluster bootstrap for
  A + M).
- Interpretation: PROP vs RAND-H and vs EXC first; RAND-F secondary (PROP buys in 95.1% of hours).
- Scope: G0, G2, then the 128 seed-81 baseline days (the 15 existing v2 days reused after verification, with their
  DUAL ends), G1 and the full stage-1 report; stage 2 only after the user's review.

**P1.3 RESULT, stages 1 and 2 (read 2026-12-22): PROP beats RAND-H, EXC and RAND-F on the M set at matched spend; no
difference shown on the A set.** Run from the user's other computer (branch codex/p13-stage1-20261221, P1/stage1 and
P1/stage2; code fbe496d; `~/runs/P13S81` ended 08:18 UTC and `~/runs/P13S82to86` 02:12 UTC, 2026-12-21 and -22, both
exit 0; the stage-2 README says the user reviewed seed 81 and authorized it on 2026-12-21). 768 baseline days, G0 (740
strict tests), G2 (draws, gains, relative errors, exogenous series, initial states identical; every new day replayed) and
G1 (baseline_ratio, of_check, audit) passed. Copied to runs_mirror/P13; archives and 1178 + 5789 files match by SHA256.
Reports stay off the repo (REPORT.md, STAGE2.md in the run folders). Repetitions averaged per case; 96 dev cases:

| set | method | MAST | right path | behind cabinets | F1 | extra lines | cabinet lines |
|---|---|---|---|---|---|---|---|
| M (48) | PROP | 99.60% | 91.57% | 85.21% | 99.18% | 8 | 52/60 |
| | RAND-H | 98.53% | 85.75% | 75.69% | 98.05% | 16 | 47.0 |
| | EXC | 98.69% | 86.75% | 77.60% | 97.97% | 15 | 49 |
| | RAND-F | 98.78% | 88.65% | 80.31% | 98.32% | 13 | 50.0 |
| A (48) | PROP | 99.43% | 94.08% | 89.49% | 99.31% | 6 | 54/60 |
| | RAND-H | 99.31% | 92.07% | 85.99% | 98.88% | 9.6 | 52.2 |
| | EXC | 99.20% | 92.44% | 86.71% | 98.86% | 9 | 53 |
| | RAND-F | 99.31% | 92.92% | 87.62% | 98.97% | 8.5 | 53.0 |
| A + M (96) | PROP | 99.51% | 92.82% | 87.35% | 99.24% | 14 | 106/120 |
| | RAND-H | 98.92% | 88.91% | 80.84% | 98.46% | 25.6 | 99.2 |
| | EXC | 98.95% | 89.59% | 82.16% | 98.41% | 24 | 102 |
| | RAND-F | 99.05% | 90.79% | 83.97% | 98.64% | 21.5 | 103.0 |

- Paired MAST, PROP minus rule, better/worse/tied cases. M: RAND-H +1.06 pp [0.66, 1.52], 28/4/16; EXC +0.90 [0.33,
  1.49], 16/1/31; RAND-F +0.82 [0.44, 1.23], 20/3/25. A: +0.12 [-0.24, 0.48], 6/3/39; +0.23 [-0.03, 0.55], 5/2/41;
  +0.12 [-0.09, 0.39], 4/2/42. A + M: RAND-H +0.59 [0.28, 0.93]; EXC +0.57 [0.22, 0.93]; RAND-F +0.47 [0.22, 0.74].
- Dependence: the report's 48 clusters pair A and M twins by draw, but gains and hourly noise are keyed by (seed, n), so
  both draws share them. Recomputed here with 24 (seed, n) clusters: A + M RAND-H [0.28, 0.92], 18/3/3 (p 0.0015); EXC
  [0.22, 0.92], 13/1/10 (p 0.0018); M RAND-H 19/2/3 (p 0.0002), EXC 12/1/11 (p 0.003). Unchanged. Leaving out any one
  seed: A + M +0.50 to +0.73 (RAND-H), +0.46 to +0.70 (EXC). By seed PROP leads in 5 of 6; seed 86 is -1 meter.
- Spend (settled / PROP's, aggregate): RAND-H 0.986, EXC 0.999, RAND-F 0.982; days below 0.95: 5.4%, 0%, 8.3%.
  Delivered kWh: 0.917, 1.062, 0.913. Cases with mean r_S >= 0.95 give the same result (A + M +0.62, +0.57, +0.45).
- Repetitions differ in 36 of 96 cases (RAND-H) and 20 of 96 (RAND-F), mostly M.
- Solver: PROP and EXC topology node MIQPs all proved (3978, 4577); stopped RAND-H 5 of 22707, RAND-F 1 of 9062, all on
  M2p_1, gaps up to 63.9 H. Without those cases: +0.47, +0.57, +0.42.
- Certificates (full check; CORRECTED 2026-12-22, the user: "the false-certificate proportion is 1/57, rather than 1/56").
  `certified` counts certified TRUE cabinet lines only (node_probe2.outcome: a true line found in the tree and
  certified), `full_wrong` the certified FALSE ones, so all certified lines are their sum. False / all certified: PROP
  1/57 (56 true; the false one A2p_0 s85, gap 4.93, known); RAND-H 1/207 over five repetitions; EXC 1/40; RAND-F 1/87
  over two; NOORD 0/38. Identification recall and certification coverage are over the 120 true cabinet lines: PROP
  106/120 found, 56/120 certified. Recounted on every DUAL tree (864 of P1.3, 96 NOORD): the found true and the false
  cabinet lines are together exactly the tree's cabinet lines (one tree has two false lines for one missed), so the
  categories are exhaustive and exclusive. The earlier text gave 56, 206, 39 and 86 as if they were all certificates.
- Reading: RAND-F secondary (PROP buys in 95.1% of hours, so shuffling the hours changes little). Development seeds; not an
  independent confirmation. Seeds 93-94 untouched, no freeze.

**Code and theorem review of PROP (2026-12-22; the user: "Please review and revise the code ... generate an
instruction for understanding the code and its structure. Revise and possible math theorems in the work").** Code
fbe496d, two independent reads (Algorithm 1, DUAL and certificates; the probing day, the offers and the baselines), each
finding checked again on the code and the stored rows. **No bug that changes a tree, an order or a P1.3 number.**
- Counts redone on the 864 DUAL records (PROP and the 768 baseline days): topology node MIQPs 40318 proved, 6 stopped;
  proved solves carry a gap of up to 0.59 H (Gurobi's relative 1e-4), 90% below 0.24 H, against m = 4.6. DUAL kept T_N
  in 851 and T_L in 13. Certificates reused from the logged day end in 814 records, fresh in 50.
- Wrong certificates: the rows' `wrong` looks only at lines holding more than half the meters; the full check
  (`full_wrong`) is the one to report, as P1.3 RESULT does. The same false 30-of-74-meter line of A2p_0 s85 / M2p_0 s85
  is certified in 3 records (PROP 4.93; RAND-H4 4.71; RAND-F2 4.77).
- EXC and the power cap: the stop table names one limit per hour, in the order homes, no offer, target, cap. Counted
  apart, EXC's orders are at the cap in 582 of 1069 M hours and 336 of 1123 A hours (table: 127 and 1); all its 4350
  MILPs proved. RAND-H and RAND-F orders are at the cap in 1-2% of hours, but on M more than half their hours stop because
  no kept offer fits under the cap. Report binding limits, not the stop label.
- Repaired (branch exp/review_fixes_20261222, 47288963, off fbe496d; logging and refusals only, no solve or rule changed): the probing day logs
  its certificate solves and the hours' solve counts (DUAL reuses those certificates, whose solves were not logged);
  day_replay refuses an M plan of another battery or cap version (P1.3's own checks covered this); leader_fixed says when
  it drops repeated rows. Tests: the strict 740 and test_solve_log, 746 passed, none skipped; the 12-meter check day gives
  the same orders, trees and outcome as the reference; the standalone copy regenerates unchanged.
- Left as it is, on purpose: ties in DUAL keep T_N; the first local search stops by the clock (its tree MIQP is then
  proved); an EXC MILP could pass 20 s after no-good cuts (never happened).
- Theorems (paper/procedure.tex v21, paper/MATH_REVIEW_2026-12-22.md). **Lemma "Passes" was wrong for PROP**: since WG
  moved the node price from line generation to the Re-selection, a stable tree can leave out a line that would pay its own
  price (counterexample in the paper). The corrected lemma bounds every single addition by the first generated line's
  gain. It did not matter on the development cases: in the last pass of all 288 stored searches (96 starts, 192 day-end
  runs) no node's best union gained more than its own price. Corollary 1 (end steps) was obsolete and now concerns the
  passes; Theorem 1 is an exact identity; the certificate is stated as local (no joint change of lines); the line price
  in the paper is now P2.
- Code guide: `topology_study/CODE_GUIDE.md`.

**The paper rewritten around PROP: draft v22 (2026-12-22; the user: "I approve rewriting the paper using the latest PROP
development results, including P1.2M and P1.3").** Development evidence only: no freeze, no confirmation, no new server
run, no methodology change; seeds 93-94 untouched.
- *Where.* `paper/procedure.tex` (v22); numbers from `paper/scripts/` (collect, make_tables, make_figures) into
  `paper/tables/` and `paper/figures/`; `paper/PROVENANCE.md` maps each table and figure to its rows, code and resource
  versions; `paper/OUTLINE_AND_INVENTORY.md`; `paper/MISSING_EXPERIMENTS.md` (ranked, with costs; none started).
- *Order.* Model and scoring, Algorithm 1, Algorithm 2, then the experiments by question: E1 passive, E2 ablations,
  E3 value of probing, E4 targeting at equal spend, E5 cost and feasibility, E6 reach. X240-era and v16-v19 results are
  not used as evidence for PROP. The other layouts (WG, 240 s limits) are labelled as not PROP.
- *Passive certificates, full check, new here* (`paper/scripts/passive_full_check.py`; false / all certified): 5 + 0
  0/19; 6 + 0 0/35; 8 + 0 1/61 (M2p_1 s86, 21 meters, gaps 9.05 and 4.88). Found and certified true cabinet lines of 120:
  5 + 0 75 and 19; 6 + 0 89 and 35; 8 + 0 109 and 60.
- *Read again from the rows.* No cabinet line is in the voted pool at 8 or 6 days (0 of 120), 7 and 5 are in some
  builder's tree: all cabinet lines PROP finds come from its node searches. The width price is not shown to matter by the
  sign test (10 better, 5 worse at 8 days). The day end without orders changes nothing (NOORD - 6 + 0 -0.08 points);
  the orders give +1.59 points, almost all of it in set M. Order MIQPs: 1303 of 2264 stopped at 20 s, median bound gap
  27% (A) and 72% (M).
- *Mathematics.* See `paper/MATH_REVIEW_2026-12-22.md` section 16: Theorem 1's second proof used a wrong assumption (the
  unconstrained estimate inside the bounds; false in 736 of 1500 random problems with feasible truth) and is removed.

**Order quality check: "in between" for A and M (2026-12-22; the user: "Order quality check", then "Start it").** PROP's
2264 stored order problems solved again offline; no change of PROP, no new probing day. Plan and rules:
`P1/PLAN_ORDER_QUALITY.md`; result: `P1/READ_ORDER_QUALITY.md`; code `diagnostics/order_quality.py`, `P1/order_quality.sh`.
- *Registered reading, drawn hours stopped at 20 s* (A 94, M 128): pooled found loss 0.9% (0.3 to 2.2) and 0.5% (0.2 to
  0.9); hours losing more than 5%: 11.5% and 15.8%, above the 10% that "near-best" allows. Neither set is "material", so
  the closed-loop test of the plan's section 8 is not triggered.
- *All stopped hours* (476 and 824): 1.1% and 0.6%; 11.5% and 14.8% lose more than 5%. The gaps of 27% and 72% were
  mostly loose bounds: the best order is now proved within 1% in 99.6% and 94.8% of them.
- *Checks.* 2259 of 2264 problems rebuilt exactly; no control broken; seed 81's gate passed (2 of 64 failed).
- *Seen beside it.* A second formulation (branching on the squares) proves 72% (A) and 56% (M) of these hours within PROP's
  own 20 s, started from PROP's order. Using it in PROP would be a change of method: the user's decision.
- *Not tested.* Whether better orders give better trees.
- *Added later the same day (the text above is as first reported).* Gurobi can give a wrong bound for the second
  formulation, so all 2259 bounds were computed again: one old bound was wrong (M2s_1 seed 83, hour 13), one new one too
  (M2p_0 seed 86, hour 3). The verdicts stay. Found by longer solves / still open, all stopped hours: A 1.07% / 0.25%, M
  0.62% / 1.32%. Best order proved within 1%: 95.8% and 93.7% instead of 99.6% and 94.8%.

**Two formulations of the order problem at 20 s: A "mixed", M "square better"; PROP keeps its formulation (2026-12-22;
the user: "Add a direct comparison of the two mathematical formulations under the same 20-second solve limit ... Keep PROP
unchanged for now").** PROP's product form against the square form on the same 2259 stored order problems, offline. Plan
and its changes: `P1/PLAN_FORMULATION_COMPARISON.md`; result: `P1/READ_FORMULATION_COMPARISON.md`; code
`diagnostics/order_formulations.py`, `P1/order_formulations.sh`, `P1/order_handed.sh`.
- *Two runs.* Seed 81 showed a fault in the square form's code (a round could lose the order of the round before). The
  registered run was finished unchanged, then the square form was run again without the fault. Both give the same readings.
- *Corrected run, product against square.* Total loss A 0.92% / 0.76% (gain 0.17%, -0.16 to 0.45), M 0.53% / 0.40% (gain
  0.13%, 0.08 to 0.22). Problems losing more than 5%: A 5.5% / 3.4%, M 12.0% / 6.7%. Stopped by the time limit: A 45% /
  30%, M 75% / 41%. Proved within 1%: A 66% / 73%, M 30% / 69%.
- *Reliability.* Small problems of real size with known optimum: product form 0 wrong of 2560, square form 3.
- *Checks.* No error; no wrong bound in the comparison; one registered check failed: a product-form solve took 81 s.
- *Recommendation.* The registered rule asks for "square better" in both sets, so PROP's formulation stays.

**Robustness of PROP, and the other layouts: holds with cables x2 and on other layouts, not under more noise. Planned 2026-12-23 (the user: "Yes, prepare it"),
launched 03:30 UTC (the user: "Run all 96 cases").** Registration: `P3/PLAN_ROBUSTNESS.md`; result: `P3/READ_ROBUSTNESS.md`; code: `diagnostics/robustness.py`, `P3/robustness.sh`.
- *What.* PROP and SB at 8 + 0 with the voltage noise times 1.5 and 2, and with the cabinet cables' impedance times 0.5 and 2,
  on the 96 development cases; PROP itself (3600 s) on the four other layouts (48 cases). 724 runs, 409-539 job-h,
  7-10 server hours.
- *Found while preparing.* The earlier estimate (32 cases, about 60 job-h) was wrong: at twice the noise X240 already stopped 283 of
  1113 node MIQPs at 240 s on seed 81, and PROP allows 3600 s each. The plan has a run budget (3600 s until the run is 2 h old,
  then 240 s, after 3 h 60 s); no PROP run at the normal condition took more than 1.5 h. Noise times 4 is left out: X240 kept 35%
  of the meters there and SB 31%.
- *Noise of P and Q* moves a voltage drop by less than 1% of what the voltage noise does, so only the voltage noise is scaled.
- *Checks so far* (this PC, normal condition only, no new condition solved): the 724 runs with stored
  results in place of the solver (powers equal to the normal ones, noise = the normal draws scaled, gate, failures, restart, time
  limit); SB and PROP on A1_0 seed 84 return their stored trees through the runner. A first test of
  the run budget tested nothing (the test's limits never reached the runner; the registered limits did); repaired, it cuts real
  node MIQPs at the limit it sets.
- *Result* (ended 10:57 UTC, 724 of 724 runs, 0 failed, 432 job-h; runs_mirror/ROB). MAST of PROP / SB, eight days: normal 99.1 /
  57.0%, noise x1.5 91.7 / 50.9 ("degrades"), noise x2 76.4 / 45.2 ("fails"; 54 of 96 runs with shortened limits); on the 72 cases with
  cabinets: normal 98.9 / 45.0, cables x0.5 80.4 / 39.2 ("degrades"; M alone 74.4, "fails"), cables x2 99.1 / 60.2 ("holds"); other
  layouts 99.4 / 40.2 ("holds"). PROP is better than SB everywhere by the registered rule.
- *Why.* In most wrong trees the data prefer the wrong tree (63 of 82, 80 of 95, 40 of 63); in the rest the search missed a better one.
- *Certificates.* No false one under the four changed conditions, but only 11 true ones where accuracy was lost; other layouts 60 true,
  1 false.
- *Paper.* Section E6, Table X, abstract and limitations now carry this. Open: whether more days repair the loss under noise.

**PROP on the real feeders, passive part: prepared 2026-12-23 (the user: "Real feeders"), launched 13:37 UTC (the user: "Yes, run it").** Registration:
`P3/PLAN_REAL_FEEDERS.md`; code: `diagnostics/real_feeders.py`, `P3/real_feeders.sh`.
- *What.* PROP (run budget of the robustness test), SB, RG-t, RNJ-t and the nine builders on E15's seven EDP feeders with their own
  loads (seed 81, two draws, starts of `--span 16`) and, apart, FIEEE; 8, 12 and 16 passive days, nested; 96 runs. The probing
  part of P1.4 (6 + 0, 5 + 1, NOORD) is decided after it.
- *Checks on this PC.* The 42 cases of the seven feeders equal the stored E15 records; the reader returns X240's recorded 67.3, 76.9
  and 81.9%; the runner's gate, failure and restart paths work with a fake solver; the linear flow differs from the exact one by
  at most 3e-5 (rms, between meters) against a meter noise of 5e-4.
- *What the data show at 8 days* (true lines with positive evidence, no search): such a tree keeps 682 of 844 meters (80.8%); F95 (24
  of 74) and F36 (30 of 52) are the hard ones: their five lines without evidence are the five of 1.04 to 1.13 milliohm.
- *Result (2026-12-23, 98 of 98 runs, 121 job-h; `P3/READ_REAL_FEEDERS.md`).* PROP keeps 69.3 / 77.8 / 82.5% of the meters at 8 / 12 / 16 days (SB
  44.5 / 46.1 / 48.8%, X240 67.3 / 76.9 / 81.9%): by the rule it "works from 16 days". "Better than SB" is not shown by the rule (six feeders
  better, F36 worse, p = 0.12), though the intervals lie above 0. No false certificate. In none of the 31 wrong trees does the truth score better, so the search is
  not the cause; 15 have too little information, 16 fit this record's noise better (a check added after the results). FIEEE: 46.4 / 50.9 / 57.3%.
- *The probing part (P1.1)* passed its cost check (240 job-h, limit 250) and joined the queue at 17:35 UTC on 2026-12-23.
- *A solver fault (found 2026-12-23 19:15 UTC; `P3/NOTE_RHAT.md`).* On F34, F95 and once F83 the barrier returned wrong solutions of the builders' R-hat QP, mostly
  as "optimal"; no fault in the paper's cases so far. The probing jobs of F34 and F95 are held (EDP2 runs with five feeders; the pinned plan is `EDP2_five.json`); a
  repair is prepared and not in use (`remaining/rhat_repair.py`). The user decides.
- *Decided (the user, 2026-12-24: "Repair and repeat"), registered before any repeated run.* The 18 touched passive runs (group RFR, about 33 job-h) and the 20 held probing jobs (group EDP3,
  93 job-h, in the plan of 240) run with the repaired R-hat; PROP itself is unchanged, and a sound R-hat is returned bit for bit. The registered readings are then read with the repeated rows; the
  old numbers stay on record. Gate, prediction and limit: end of `remaining/PLAN_REMAINING.md`.
  *RFR done 2026-12-24 06:48 UTC:* PROP 70.9 / 77.8 / 82.5% (before 69.3 / 77.8 / 82.5), SB 44.5 / 45.5 / 47.5% (before 44.5 / 46.1 / 48.8); no registered word changes, prediction right.

**The remaining development experiments, one queue: registered 2026-12-23 before any run (the user, 2026-12-23: "Proceed with the
remaining development experiments for the paper ... You may proceed with the development experiments listed above without requesting
separate approval for every batch, within the existing authorised server configuration and budget").** Registration with cases, readings,
predictions and costs: `remaining/PLAN_REMAINING.md`; jobs: `remaining/plan.py`, `remaining/jobs.py`; queue: `remaining/jobqueue.py`.
- *What.* P1.1 one probing day on the seven real feeders (after the passive part); P1.2 one probing day on the four other layouts (48
  cases); P2.1 every method on every probing rule's data (96 cases, ten data sets); P2.2 the value of evidence x 1/4 and x 4 (48 M
  cases, closed loop); P3.1 noise x 1.5 with 8, 12, 18 days (32 cases); P4.1 PROP without the vote pool and without swaps (96 cases,
  8 + 0 and 6 + 0); P4.2 one unmetered load (24 cases). About 850 job-h, 15 to 18 server hours, 52 to 62 USD; the real feeders' part
  (100 to 250 job-h) is open until the passive part's times are known.
- *Fixed.* PROP at fbe496d unchanged; battery version 2, cap version 2; seeds 81-86; seed 81 of each experiment first, then 82-86 after its
  checks; no freeze, no tag, no 93-94, no reserved feeder; criteria not changed after results are seen.
- *Results as they arrive* are in `remaining/READ_REMAINING.md`: P2.1 done (960 jobs, both effects present: PROP's identification adds 42 to 44 points over SB on
  every data set, PROP's data add 1.6 points to PROP and 1.4 to 3.8 to SB, RG and RNJ); P2.2 done (48 M cases: a quarter and four times the value of evidence
  give the same accuracy, 99.6%, for 18% less and 5% more money; one false certificate at each, the same line);
  P1.1 done (14 cases, 2026-12-24 15:11 UTC): a gain from the orders is not shown, -0.4 points [-1.6, +1.1] against a day without them (PROP 70.6%, without orders 71.0%, start 66.9%, SB 40.8%); every wrong tree fits the
  data better than the true one, so the search is not the cause; the orders add 0.5 H units to a missing line's evidence in the median; P1.2 done (48 cases): "generalises", 99.6% against 98.5% without orders, +1.1 [0.2, 2.5]; P3.1 done (32 cases): 1.5 times the noise costs 6.1 points at 8 days, 18 days repair it (99.1 against 99.2%), T / sigma^2 supported (ratio 0.99);
  P4.1 done (96 cases, 2026-12-24): no loss of accuracy is shown without the vote pool (-0.3 [-0.7, 0.0] at 8 + 0, -0.1 at 6 + 0) but 148 of 192 first problems then stop at the hour, so it is there for speed;
  without swaps -0.2 [-0.5, 0.0] at 8 + 0 (0 better, 4 worse), nothing at 6 + 0: not shown to be needed, PROP keeps them;
  P1.1b registered 2026-12-24 (the user: "Yes, test it"): PROP with two and three probing days on the 14 real-feeder cases, with and without orders, and PROP and SB at 7 + 0 (`remaining/PLAN_REMAINING.md`, P1.1b);
  main comparison 5 + 3 less 8 + 0, second 5 + 3 less no orders; about 290 job-hours, 40 USD; prediction +3 (-2 to +8) and +2 (-2 to +6), neither clearly above 0.
  Runner tested against stored days and the method's own code (equal); launched 2026-12-24 12:45 and 13:02 UTC (groups EDM1, EDM2).
  P1.1b done (14 cases, 2026-12-25 01:04 UTC): by the rule a gain is not shown. PROP 76.2% after 5 + 3, 70.9% at 8 + 0 (+5.3 [-0.7, 11.1]), 72.3% on the same days without orders (+3.9 [-0.5, 7.9]); the gain lies on F34 and F95,
  the other five feeders give -1 of 45 meters; 15 true certificates and none false; three days cost 2684 CNY a case and do about what four more passive days do (77.8% at 12 days). With it all authorised development experiments are done.
  P4.3 registered 2026-12-25 before any run (the user: "Yes, run it"): PROP with a greedy union search in place of the node MIQP (arm PROP-greedy = WGT with `wide_node_greedy`; a labelled baseline, never a candidate),
  96 cases at 8, 6 and 5 + 0, 288 runs, groups GRD81 and GRD8286, about 82 job-hours, at most 135; main comparison MAST at the three lengths together; rule and wording that follows: `remaining/PLAN_REMAINING.md`, P4.3; reader `remaining/greedy_read.py`;
  prediction: no difference shown, +0.2 points (-0.2 to +0.8), the same tree in about 90, 82 and 75 of 96 cases, 55 to 65% of PROP's time.
  P4.3 done (288 runs, 2026-12-25 04:36 UTC): by the rule "the exact search improves the accuracy", +1.09 points [0.16, 2.52] over the three lengths (19 better, 11 worse, 258 equal; sign test p = 0.20); the prediction was wrong. The gain is small and uneven:
  eight runs in which the greedy search loses 9 to 33 meters make most of it; by length +0.5 [0.0, 1.3], +1.5 [-0.1, 4.1], +1.3 [-0.1, 3.2] at 8, 6 and 5 days; the same tree in 92, 87 and 78 of 96 cases; the greedy version needs a third of the time. PROP unchanged.
  P4.2 done (24 cases, 2026-12-24): one unmetered load of 5 or 10% is found in all 24 and placed right in 23, no accuracy lost (+0.1 [0.0, 0.3]), no wrong certificate.
- **RF0 to RF4: what limits PROP on the real feeders** (registered 2026-12-25 08:36 UTC, before any result; the user's instructions "Revised real-feeder experimental programme" of the same day). Protocol, settings, rules for the
  causes and predictions: `real_feeders/PLAN_RF.md`. Seven feeders, lines from 0.5 milliohm on, 8 to 20 passive days from the first hour, PROP unchanged (fbe496d). Paper, freeze and confirmation are set aside by the user; seeds 93-94 and the
  seven reserved feeders untouched. RF6 to RF9 wait for the user's review.
  **First results (2026-12-25, 42 stored runs, `real_feeders/REPORT_RF.md`)**: PROP 79.1%; with the true structure given 89.3%; the better of two prices chosen with the truth 83.9%; search failures 1.4 points; every true
  line in the pool changes no tree. At 0.5 milliohm only F36 changes (one line, 13 customers).
  **RF2 to RF5 done (2026-12-25 13:19 UTC, 126 new runs, none failed; report rewritten, all numbers in `real_feeders/RESULTS_RF2.md`)**: PROP 70.3 / 73.6 / 80.9 / 83.2% at 8 / 12 / 16 / 20 days from the first hour (20 less 8 days +12.9 [5.6, 20.1]);
  SB 41.6 / 43.8 / 42.2 / 57.0%. At 20 days the better of two width-price settings chosen with the truth 86.2%, the true structure given 89.2%: about 3 of the 17 missing points could come from the algorithm, about 14 need better observations. PROP's tree
  scores better than the truth in all 41 wrong runs; the four more correct trees that score better (0.7 points) are refused by the width price. Lines of 2.5 milliohm or more: 91% exact; below: 30%. Case studies F83, F397, F34. PROP unchanged.
  *Corrected 2026-12-26*: a note of 2026-12-25 said here that the two draws of a feeder share their random noise. Wrong: draw 1 has its own stream (9101). They share the loads and the fixed meter errors.
- **RF6, step 1: can targeted orders make the weak lines visible?** (the user, 2026-12-25: "Targeted probing"; plan and rule `real_feeders/PLAN_RF6.md`, before any number; a calculation with the true network, no server, PROP unchanged). F34, F95, F36, F100;
  8 passive days, then three days with the best orders of every hour. **Done 2026-12-25 (`real_feeders/REPORT_RF6.md`): by the rule a closed-loop test is worth it.** (Corrected 2026-12-26; the first version said "unclear", +2.6 points, because the script gave draw 1 the noise of draw 0.)
  8 of the 12 weak lines of F34 and F95 become clear (2 without orders), and the registered accuracy measure rises from 74.6 to 82.4%. F34's lines all become clear, one of F95's three hidden lines does, F36's and F100's do not. Over 5 other noise records PROP's selection step gives F34 54.5 -> 74.6% (20 passive days 62.2%), F95 42.6 -> 48.6% (58.4%); this measure was added after
  the registered ones and is optimistic. The width price blocks lines that the orders make visible. PROP's own orders of P1.1b gave half of the extra evidence for 77% of the money.
- **WP: a width price from what noise can gain** (the user, 2026-12-26: "Yes, width price"; plan and rule `real_feeders/PLAN_WP.md`, registered 02:20 UTC before any accuracy; this PC, stored runs, PROP unchanged). Candidate NOISE = max(0, 95% level of the largest gain of noise less the line price);
  replayed on the 56 real-feeder runs and the 192 synthetic cases, new selections continued with 20 s a node problem. **Done 2026-12-26 (`real_feeders/REPORT_WP.md`): by the rule not worth complete runs; PROP keeps its price.** Real feeders 77.0 -> 78.5% (+1.5 [-1.0, 4.0], needed +2.0),
  F397 -3.5 points (allowed 2.0), synthetic 99.08 -> 98.32% at 8 days and 98.04 -> 97.88% at 6 days (allowed 0.2). PROP's price is about 3 above the 95% level of noise at 11 to 22 branches and near the 99% level; the surplus keeps out false lines. The stricter level NOISE99: +0.7 points, synthetic -0.18 / +0.19. No width price at all: +0.3 points (F34, F95, F36 +8 to +13, the other four -3 to -12), 55 more false lines.
- **SF: the seven real feeders without inactive customers, at recorded load, and with adaptive microgrids** (registered 2026-12-26 09:52 UTC, before any new accuracy; the user's instructions "reorganise the real-feeder experimental programme" of the same day).
  Protocol, assumptions, gates, measures, reading rules, predictions and cost: `screened_feeders/PLAN_SF.md`. In short: customers with a recorded mean below 0.05 kW in the first five days leave the network, the simulation and the truth (422 -> 348 customers,
  35 -> 33 shared lines, `screened_feeders/RESULTS_P0.md`); load x 1; PROP and the probing algorithm unchanged. P0.4: the RF2 trees measured on the kept customers only (offline). P1: one resource model, M-Adaptive: 60% of the customers, PV s U(2, 4) kWp,
  battery s U(3, 6) kW and 4 h, s = min(1, E / 13.7655 kWh a day), the rest of the M model unchanged; resource audit and eleven gates before any main batch. P2: PROP and SB, 7 feeders x 2 draws, 20 then 8 days (56 runs), and the same at x 3 (56 runs). P3: F101,
  F34, then F397, F95, four fixed scenarios each: PROP at 5 + 0, 6 + 0, 8 + 0, 20 + 0, NOORD and PROP at 5 + 1 with the DUAL end, SB at 6 + 0, and the household twins at 6 + 0 (128 runs). About 480 job-hours, 9 to 11 h of the server, $31 to $38; the server starts
  only with the user's new yes. Main measure MAST; the feeder is the unit. Predictions: PROP at x 1 and 20 days 55 to 68% (not the 80% that counts as "works"), x 3 82 to 88%; PROP 5 + 1 less NOORD +1 to +5 points. P5 (matched spending) waits for the user's review of P3.
- **X3M, X2M and the case studies: one probing day at load x 3 and x 2** (exploratory, 2026-12-27; `screened_feeders/PLAN_X3M.md`, `RESULTS_X3M.md`, `PLAN_X2M.md`, `RESULTS_X2M.md`). NOORD: the probing day without orders. PROP less NOORD
  +5.4 points at x 3 (12 pairs) and +5.5 at x 2 (8 pairs), each carried by few cases. F101 and F34, scenario 0, x 3 are kept as selected illustrative cases (`screened_feeders/case_study/README.md`). **The user closed the real-feeder experiments
  on 2026-12-28: no further runs, settings or scenarios; P5 is not run.** Reopened the same day for these two cases only, by the next item.
- **LONG: more days of readings and more probing days on F101 and F34, scenario 0, load x 3** (the user, 2026-12-28: "prepare more test on these cases, consider longer time and longer probing"; plan and reading rules `screened_feeders/PLAN_LONG.md`, before any run).
  PROP, SB and the builders on 5 to 20 ordinary days; probing days 2 to 5 after the stored first one, and three probing days after 10 ordinary days, each with and without orders. New: the batteries keep their charge from one probing day to the next (`long_tool.py`). 70 runs, 142 job-hours, about 12 hours of
  the server. **DONE 2026-12-28, 03:46 to 11:50 UTC (the user: "Yes, start it"); `screened_feeders/RESULTS_LONG.md`.** F101: more days do it with or without orders (92.3% at 7 ordinary days, exact from 13); the orders gain only on the first day (+1.9 points over 5+2 to 5+5, no clear difference).
  F34: the orders do what more days do not (96.7% at 5+5 against 68.9% without orders and 75.4% on 20 ordinary days; +21.7 points over 5+2 to 5+5, +7.7 over 10+1 to 10+3). In none of the 54 trees does the true tree score better than the found one; two runs on the same readings of F34 ended 11.5 points apart, so single days there are uncertain. Two selected cases, no claim about feeders in general.
- **Review fixes: which tree, which certificates, which solver problems** (the user, 2026-12-28, after a code review; stored results only, no run, no change of PROP or of a setting). One module, `screened_feeders/stored.py`, now reads files, trees, certificates and solver counts for every table of the screened
  feeders; `rebuild.py` and `case_study/run.sh` make everything in a temporary folder, compare it with the references and replace nothing unless told to. Every reading, table and figure of SF, X3M, X2M and the case studies was made again. **No accuracy, line, figure or gain changed.** What did:
  - *F101 without orders, case study:* the tree with 37 of 39 customers and a score 0.14 better than the result is the one of the day's own end (`logged`), not the hourly Leader. The final Leader (`L0`) keeps 20 of 39, has no line A and scores 0.24 worse than the result. With orders too it is still the five-day tree.
  - *Wrong certificates of start trees (5 + 0):* the start rows test only false lines of more than half the customers. With the full check: 0 wrong on SF, X3M, X2M, the case studies and the 96 main cases, and **2 wrong instead of 0 on the other layouts** (A2p2, draw 1, seed 85; 36 correct). The paper's table
    of the other layouts is corrected (36/0 -> 36/2, paper v35, the user: "Correct it"); no other number of the paper changed.
- **Final audit: one definition of a certificate for every experiment** (the user, 2026-12-28; stored results only, no run, no change of PROP or of a setting). `certificates/AUDIT.md`: correct and wrong certificates are both counted for the junction lines of the *found* tree, by one
  module (`certificates/certificates.py`) in every reader; a tree with a false junction line and no archived full check is "not verified", not 0. 3917 stored trees read again. The main experiments keep their numbers; on real feeders 122 correct certificates less (lines that PROP would not certify),
  0 wrong as before; paper v36 corrects one table and one sentence. The gap of an order problem with value 0 or without a bound is defined (`certificates/order_gap.py`). Texts on F101's hourly Leader, on time limits and on "not the search" say only what the archive shows. **No accuracy changed.**
  - *Solver counts of start trees:* problems that prepare the day's questions are now counted apart: 191 of 483 -> 154 of 412 tree searches stopped on SF's 5 + 0, F101 and F34 at load x 3 from 1 stopped in each case to 0.
  - *Medians of an even number* took the upper middle value: hourly order gap 287 -> 271% (F101) and 2732 -> 2662% (F34); in `real_feeders/RESULTS_RF2.md` 18 medians of the impedance error, all by the same or a smaller value. Older tables of `diagnostics/arm_compare.py` keep the upper value; the script is corrected.
- *A check corrected (2026-12-23 22:18 UTC).* P3.1's seed-81 group stopped because a check wanted the first 8 days of a longer record equal to the last bit; in 2 of 32 cases
  the voltages differ by rounding (1.7e-13). The check now allows 1e-11; data, runs, settings and readings unchanged; group NOI81b (`remaining/PLAN_REMAINING.md`, end).
- *A limit found before the launch.* The customers' data are 20 days long: 10 of the 96 cases can be observed for 18 days from their own
  start. The other 22 of the 32 noise cases therefore begin on the data's second day, and their 8-day runs are new.

**D + D3 pilot and the remaining schedule (registered by the "D + D3 closed-loop test and experimental schedule"
session, 2026-12-17 ~13:10 UTC, before any D + D3 row; folded here on its request; full text `DD3/PLAN.md` on branch
`exp/dd3_pilot_20261217` at 5c12942).** The user (2026-12-17): "Please prioritise a quick D + D3 closed-loop test and
reorganise the remaining experimental schedule ... allow the ongoing S8 and P2 experiments to finish without
interruption ... Avoid redundant experiments and keep individual methodological changes independently interpretable.
Prioritize establishing the simplest reliable final framework before launching further extensive comparisons. Do not
freeze a new version or use confirmation seeds 93-94 yet ... We may use seed 81 to do all quick checks."
- *D + D3:* the P2 study's ORIG 5 + 0 starts (VLPE, cf9eb02 with `PTID_PENALTY=orig` = dc8faa7), VAL0's day with the
  intraday Climb off (S8's D3: `START_CLIMB=0,SWITCH_CLIMB=0`), D's day end (`leader_fixed.py --dual --arms D --certs`).
  No code change. Control D + D0 = the P2 study's ORIG chain on the same starts (differs only in the intraday Climb);
  VAL0's own 5 + 1 read beside. Seed 81 on the PC (4 workers), then 82-86 on the server on the user's word.
- *Pilot verdict (interim):* against D + D0, MAST net >= 0 with worse <= 1, and exact trees, cabinet lines, false lines
  each within 1; a difference in certification alone is checked for solver variability first (the same days rerun
  once under each arm; a difference inside the D0-vs-D0 spread is not counted). Then R1's criteria on the 96 pooled,
  D3 preferred when comparable.
- *Schedule by priority* (one change at a time against the base D + D0 under ORIG; the changes that pass are combined
  once at the end): 0 S8 (running); 1 the P2 study on seed 81 (running, PC); 2 D + D3 seed 81 (PC); 3 D + D3 82-86;
  4 the P2 study 82-86; 5 W0-W2 (the registration above); 6 the combination of the passing changes (4 points, 96 dev
  cases, SB and the best builder beside); 7 solver variability, only if a verdict rests on certificates; 8 the paper's
  tables on the final framework; 9 freeze, amendment and E7 on 93-94 (on the user's word). Rule added at 5c12942:
  paired arms reuse a control only from the same machine. Recommended there, awaiting
  the user's word: hold phase S's queue after S8 (S1/S2, S3, the random M days, R3, R5a under VAL0).

**S1, the day-end dual-path ablation.**
- *Paths.* T_N: Algorithm 1 on all the day's data (the logged new tree, rebuilt: reproduction check (a)). T_L: the
  previous leader after the rule's final leader check, End Climb and Polish. N-only returns T_N; L-only returns T_L;
  dual-path returns the lower H of the two (a tie keeps T_L, as VAL0). Under each S2 rule; B, B3 and R4-W in the main
  table.
- *Measures,* per path and rule: MAST (net, better / worse / equal against the dual-path and against each other path);
  exact trees, cabinet lines exact, right paths, false lines; certified cabinet lines and wrong certificates (full
  check, every path's tree); the time of each path: T_N = the logged seconds of Algorithm 1's rerun (search and end
  steps), T_L = End Climb and Polish here (the check reads the day's own question set).
- *Selection counts,* per rule: identical trees (T_L = T_N on meters); T_L strictly lower in H; T_N strictly lower;
  different trees with |H_L - H_N| <= 10⁻³ (a numerical tie, counted apart, not as a T_L choice). On the cases where
  the trees differ: each path's MAST and the dual-path's, i.e. what each path adds.
- *Reading.* Both paths are kept on evidence when the dual-path is better than N-only (R1's "better"); when it is only
  comparable, the probing-day search adds nothing an independent rerun of Algorithm 1 would lose, and N-only is the
  simpler candidate.

**S2, the End Climb ablation (ε = 10⁻³ H).**

| Rule | Final leader check | End Climb | Previous leader Polish | Final choice |
|---|---|---|---|---|
| B (VAL0) | m | m | m | lowest H |
| B3 | m | m | ε | lowest H |
| SIMPLE | m | off | ε | lowest H |
| R4-C | 0 | ε | ε | lowest H |
| R4-W | 0 | ε, wide-node price | ε | lowest H |
| R4WN (R4-W without Climb) | 0 | off | ε | lowest H |

- *Pairs:* B3 vs SIMPLE (End Climb under the original leader check); R4-W vs R4WN (End Climb after a zero-margin
  check); SIMPLE vs R4-W (whether the added search and price pay); B vs B3 (one Polish tolerance), each by R1's
  criteria.
- *Each case where End Climb changes the tree:* the lines added and removed and the meters moved; whether it reaches
  T_N; whether it changes the final tree (against its no-climb partner); the MAST change; whether it only undoes the
  final check's switch; its extra seconds and node MIQPs (proved / stopped). Polish moves after End Climb are counted.
- *Reading.* End Climb has an independent contribution when a rule with it is better than its no-climb partner (R1's
  "better"); comparable means it can go.

**Implementation checks before reading S2** (recorded separately; no result is changed by them unless measured):
- *(a) the window under R4-W's refund.* End Climb takes as rivals only trees within m of the working tree on plain H
  (`probe_cert.questions`, within = m). R4-W's removal of a line earns the wide-node refund, gamma ln(2^c - c - 2) at a
  parent with c > K = 9 children; it exceeds m = 4.6 when c >= 14, so a removal more than m worse on plain H but
  profitable after its refund is never a rival. The run logs, in every R4-W pass, the removals so left out and their
  priced gains (`excluded_removals`).
- *(b) the iteration limit.* `probe_cert.climb` (and R4-W's `climb_priced`) returns the rivals built before the last
  move, so a climb whose 10th pass (CLIMB) moves drops that move. Recorded day-end climbs: R4-W ran 1-3 passes in all
  120 recorded cases. The run logs every day-end climb's passes (`limit_hit`); new probing days log their daytime
  climbs (`targets.climbs`, log only).
- If (a) or (b) occurs, a corrected R4-W (removals priced past the window; a climb that keeps its last move) runs on
  the cases where it occurs and is reported apart, with the existing results it touches.

**S3, R1 completed (VLP against VAL0).**
- 8 + 0, 6 + 0 and the 5 + 0 starts at 81-86: VLP's rows are complete (`r1_*_VLP_s81`, `_s8286`, passive: no fix
  touches them); VAL0's as R1 registered.
- 5 + 1: VLP's 48 M days rerun with the corrected code from VLP's own 5 + 0 starts (closed loop); VLP's 48 A days are
  kept (`r1_x5_VLP`). VAL0's 5 + 1: K100's A days and P0's corrected M days.
- R1's registered verdict is reported first, unchanged. Then apart: whether VLP is the cleaner structure (one loop of
  generation, selection after generation, swaps and Polish; no Polish after it) at comparable accuracy and cost.

**S4, numerical tolerances.**
- *Audit* (code at d4dcee6), each improvement threshold and its unit:
  - local search: crit falls by more than 10⁻¹² (search.py); the selection's re-solve kept when crit falls by more than
    10⁻¹² (identify.price);
  - line generation, the swaps and the node search's bound: PRICING_TOL = 10⁻⁷ in crit (H = N crit / 2, so N·5·10⁻⁸
    in H: it depends on the data's length);
  - Polish: 10⁻³ in H; the previous leader's Polish in VAL0: m;
  - prune and root swap (not in VAL0): any fall in H;
  - End Climb: m (VAL0, B3) or 10⁻³ (R4); the final leader check: m (VAL0) or 0 (R4); T_L against T_N: lowest H, a tie
    keeps T_L;
  - evidence margins (unchanged by S4): the daytime leader (LEAD_MARGIN = SWITCH_MARGIN = m), the questions' window m,
    question closure m, the load's place m + ln 50, certification m;
  - computational settings (unchanged): MIQP gaps (tree 10⁻⁴ relative, 10⁻⁷ absolute; node 10⁻⁴), time limits, pass
    limits.
- *Where one ε changes a meaning:* PRICING_TOL also defines the node search's proof ("no single-line improvement above
  the tolerance"), which becomes "none above ε H"; the leader's Polish at m and End Climb at m are evidence margins
  used as optimisation steps (B against B3, and S2, test them); the rest are numerical.
- *Test:* arm VAL0E = VAL0 with ε = 10⁻³ H (converted to crit with N) in the local search, line generation, the
  selection's re-solve and the swaps; nothing else. Seed 81 at 8 + 0 first; then 82-86 at 8 + 0; at 6 + 0 and 5 + 0
  only if a final tree differs from VAL0's. Tolerance changes stay apart from VLP (structure) and S2 (day end).

**S5, the completeness of Algorithm 1's final local search.** On Algorithm 1's final trees with their data (VAL0's and
VLP's at 8 + 0 and 5 + 0, and the 96 T_N at 5 + 1), a read-only check of the improvements left: the best priced line
addition at every node (line generation's scan), every single-line deletion with its wide-node refund (unnecessary
lines, also after swaps or Polish), the best replacement of every line at its node (the swap's scan), and the best
single-meter move. Reported: the number and size (H) of improvements above ε and above m, proved and time-limited
apart, and the MAST of the tree after the best one. No new pruning stage unless this shows a meaningful deficiency.

**S6, R3, R5a and the random baseline with the corrected code.**
- R3: the M days of the S arms (S10, S30, S300, S1000) and every day of the C arms (C10-C1000, both issues), from
  VAL0's starts with psi fixed at 20,000/4.6; K100's M days are P0's. The A days of the S arms are kept.
- R5a: B, B3, R4-C and R4-W on every R3 arm's corrected days, as registered.
- The random baseline: the branch synchronised to the fixed code; its M days rerun at the corrected budgets (the
  hourly CNY of P0's corrected VAL0 days), 5 repetitions; its A days are kept.
- The standalone's numerical equivalence on the server, on representative A and M cases.

**S7, the recommendation.** After S1-S6: one consolidated recommendation on the final structure (Algorithm 1's loop;
the day end's candidates and their treatment) and the parameters by role (the structural prior p_s = 2, lambda = 1.96;
the base line price beta = ln N - lambda; the wide-node price; ε; the evidence margin m = ln 100; psi; the computational
limits). No freeze and no confirmation run until the user decides.

### Probing effectiveness and spending (registered 2027-01-01, before any of its runs; P0 is calculation on stored days)

The user (2027-01-01): "Please proceed with a systematic investigation of probing effectiveness and procurement efficiency, prioritising the M-set microgrid cases. ... Keep the current PROP algorithm unchanged throughout this
investigation." Order: P0, P1, P2, P3. Folder `effectiveness/`; findings of P0 in `effectiveness/P0_REPORT.md`, its tables in `effectiveness/p0_tables.md`.

**Fixed for all parts.** PROP as it stands (Algorithms 1 and 2, m, scoring, penalties, question weights, battery model 2, offers, cap 0.2 kW a customer, 20 s for an order, DUAL day end); code d10a7409, the code of the stored days
with the adopted settings. The default stays V = psi m = 20,000 CNY. M cases only: layouts M0, M1, M2s, M2p, two draws, seeds 81-86 (48 cases). Seeds 93-94, the reserved feeders, a freeze and the paper are not touched.

**Runs**

| Part | Groups | Days with orders | New runs | Job-hours |
|---|---|---|---|---:|
| P1 | EFV81, EFV8286 | 5 + 1 | PROP at V = 312.5, 625, 1,250, 2,500 | 192 days, 256 h |
| P2 | EFMa81, EFMa8286 | 5 + 1 | RAND-H (5 repetitions) and EXC at the spending of PROP at V = 5,000 | 288 days, 396 h |
| P2 | EFMb81, EFMb8286 | 5 + 1 | the same at the spending of P1's days at V = 1,250 | 288 days, 396 h |
| P2c | EFMc81, EFMc8286 | 5 + 1 | the same at the spending of P1's days at V = 312.5 (added 2027-01-02, below) | 288 days, 396 h |
| P3 | EFDa81, EFDa8286 | 4 + 1 | the 4 + 0 start, NOORD, PROP, RAND-H (5), EXC at V = 20,000 | 48 starts and 384 days, 561 h |
| P3 | EFDb81, EFDb8286 | 4 + 1 | PROP, RAND-H (5), EXC at V = 5,000 | 336 days, 460 h |

Together (without P2c) 2,068 job-hours: by the queue's own launch rule about 40 hours on 58 cores, about 140 USD at 3.44 USD an hour. P1 alone: 6 to 7 hours, about 22 USD. P1 and P2: 19 hours, about 65 USD. The hours are means of the stored days
of the same kind; P3's are upper guesses. At most 2.1 GB a job.

**Stored rows that are used again, and why they fit.** The same code d10a7409, settings, start trees and world digest: PROP at V = 20,000 (CLN), 5,000 and 80,000 (PSN), RAND-H and EXC at V = 20,000 (BMK). V = 0 is NOORD: with no value
no order is worth its price. Its days are of a6f837c; orders are the only thing that the adopted settings changed, and NOORD has none.
Checked on 2027-01-01: each case has one world digest over all its stored days with orders (1,056 days, 96 cases), and NOORD's days have the same world and start tree to the last bit in 48 of 48 M cases. The passive points 5 + 0, 6 + 0 and 8 + 0 are PROP's stored trees. Every new day is
compared with a stored day of its case (5 + 1) or with PROP's day of its case (4 + 1): demand, PV, source voltage, noise, gains, the batteries' charge at the start of the day and the start tree must be equal, every number of them.

**What differs between the arms of one part.** P1: V, nothing else; V is written into the budget of PROP's stored start, as for the stored days at a quarter and four times psi. P2: the rule that picks the offers; RAND-H with the registered
"repair" fill and EXC as they are, with PROP's settled money of each hour of its day at the same V as the target and what earlier hours left over carried into the next one ("The carry", below; until 2027-01-02 this line said
"each hour settling at most what PROP settled in that hour", which is wrong: an hour can settle more when earlier ones settled less). P3: the ordinary history is four days; the day with orders is the case's fifth day.

**No information from day 5 (P3).** The start, eta (a 96-hour window), the customers' forecasts, the batteries' charge and the first offers use the first 96 hours. Test `effectiveness/no_future.py`: the demand of day 5 is multiplied by random factors
of 0.3 to 3 and the source voltage of that day changed; all of these must stay exactly equal. All 48 M cases passed on 2027-01-01; each start job repeats the test on the server.

**Order of the runs.** Seed 81 first in every group. Seeds 82-86 of a group start when its seed-81 group has passed its checks, whatever the accuracy is. P1 has the highest priority; groups further down fill free cores only. Seed-81 tables are
reported as soon as a group has passed.

**Validity.** A group counts only if every check passes: settings and code of every row (preflight, with exactly the expected V), world and start equal, participants and offers (of_check), settled money of the rules against PROP's
(baseline_ratio), the day end's rules, the full check of wrong certificates, digests. A day without any order is allowed at a low V and is counted.

**Reading, fixed now** (`effectiveness/eff_read.py`; rehearsed on the stored days, where it gives P0's numbers). MAST accuracy first; then complete paths, paths behind cabinets, cabinet lines, F1, missed and false lines, exact trees, certificates
correct and wrong by the full check; settled money, energy, orders, customers, hours, use of the cap; how the solves ended. Repetitions are averaged within a case first. Differences are paired by case; 95% intervals are drawn over the 24 groups
of cases that share a seed and a number of customers, since such cases share noise draws. All settings are shown, also where nothing is gained.

1. **P1, the curve of accuracy against money.** For each step between neighbouring values: the change in MAST, its interval and the money for each more customer placed right. A step *improves* when its interval is above 0. The *rapid* region is
   the steps that improve, the *saturation* region begins at the lowest V that is practically comparable with V = 20,000, and so is every larger V up to it. *Practically comparable*: the whole interval of the paired MAST difference lies above -0.5 points
   (the limit registered for the first study of psi) and complete paths are not shown to be worse. Since 0.5 points are 15 customers, as many as PROP misplaces in all 48 cases, the result with half that limit is printed beside it.
   This calibrates on development cases. The default is not changed by it.
2. **P2, targeted orders against the same money spent otherwise.** PROP less RAND-H and PROP less EXC at V = 20,000 (stored), 5,000 and 1,250. PROP *gets more from the same money* at a V when the interval is above 0. Whether the lead is larger at low
   spending: the lead at 5,000 and at 1,250 less the lead at 20,000, with intervals. Spending match: the registered limit, median settled ratio at least 0.95 over all days of a rule; days below 0.95 are counted. Second reading on the cases whose
   mean ratio lies in 0.95 to 1.05.
3. **P3, four ordinary days.** PROP 4 + 1 less 4 + 0, NOORD 4 + 1, 5 + 0, 6 + 0, 8 + 0, and less RAND-H and EXC. One day with orders *is worth* x ordinary days when PROP 4 + 1 is practically no worse than x + 0 (interval above -0.5 points). Whether
   orders help more after a shorter history: the gain over NOORD after four days less the gain after five.
4. Missing evidence or a missed tree: each reported tree with an error is scored against the true tree on its own readings (`effectiveness/cross.py`; added after P0, in which NOORD's search missed a better true tree in 8 of 48 M cases). A gain is
   reported in full, and beside it with the cases left out in which the other arm's search failed. A diagnosis with the truth; no run depends on it.
5. Four separate conclusions: orders against none; targeted against matched spending; the effect of psi; the effect of the shorter history.

Seven settings and several pairs are compared and no interval is corrected for that, so a single interval that just excludes 0 is weak evidence. The same setting run twice gave another tree in 1 of 16 cases (3 customers; P0), so differences of a few
customers are within what the clock-limited solves alone can do. The A set at 4 + 1 waits until the M results have been looked at.

**P1b, two lower values (added 2027-01-02, before any of its runs).** P1 on all 48 cases found the same accuracy at 181 CNY a day (V = 312.5, the lowest value tested) as at the default's 560, so the least money that is enough stayed unknown. The user
(2027-01-02, asked "Also run P1 at V = 78 and V = 20 while the server is on?"): "Yes, run both". Groups EFVb81 and EFVb8286: PROP at V = 19.53125 and 78.125 CNY (a sixteenth and a quarter of 312.5), 5 + 1, the same 48 cases, code, settings, starts, world and
checks as P1: 96 days, 128 job-hours, about 2.2 hours of the full server, about 8 USD. They go before the waiting days of P2 and P3; seeds 82-86 wait for seed 81. The values were chosen after P1 had been read, because its steep part lies below its grid;
they are the last ones, whatever they show, and both are reported.
*Reading:* P1's rules without a change, on the ten values 0, 19.53, 78.1, 312.5, 625, 1,250, 2,500, 5,000, 20,000 and 80,000: which steps improve, the lowest V that is practically comparable with V = 20,000 (it and every V up to it), the same with half the
limit, the CNY for each more customer placed right, and wrong trees scored against the truth. Beside it, as in P1: certified lines less the default's. *Expected from P1's hours:* about a quarter of the money of V = 312.5 (50 CNY a day) pays at V = 19.53 and
about half (100 CNY) at 78.1, if the questions stayed the same; they will not, since fewer answers leave more questions open. Days without any order are likely in the cases whose start is right, and count.

**Checks added 2027-01-02, before the days of seeds 82-86 of P1b, P2 and P3 go on.** The user (2027-01-02): "Please address the remaining implementation and validation issues before proceeding with the planned experiments. 1. Support multiple psi values [...]
2. Strengthen matched-expenditure checks [...] 3. Verify the 4+1 configuration [...] 4. Resolve the remaining audit findings [...] 5. Complete P0 first [...] 6. Then proceed with the original experimental plan". Part of the plan was running already. From
2027-01-02 03:38 UTC no new day of EFVb8286, EFMa8286, EFMb8286, EFDa8286 or EFDb8286 was started (the queue's PAUSE file of each group); what was running went on, and so did the groups of seed 81 (EFVb81, EFDa81, EFDb81). Nothing was stopped. Algorithms,
default parameters, solver settings, groups, values, cases, rules and the readings above stay as registered; only the gates below are new. They read the logs and choose nothing.
*Before a group of seeds 82-86 goes on, and again before any table is made from it:*
(1) *Values.* `validation/values.py` is the one list of registered values; a tag in a job's name (`psi312`) stands for exactly one (312.5). V is part of an experiment's name: (ordinary days, method, repetition, V, case). `python -m validation RUNS GROUP...` checks every setting of each day of these groups
(`settings.EFFECT`, apart from the groups of the paper), DUAL's choice, money, limits and certificates; `eff_read.py collect` refuses a day that does not pass. The default's own check is unchanged and refuses V = 312.5.
(2) *Matched spending.* `effectiveness/matched.py` computes again from the logs, without any tool that checked the days on the server: the pair (same case, days and V), the same start tree and eta, one digest of the data and noise for all days of a case, PROP's settled money of each hour as the target, the carry, the settled money
from the delivered energy, the cap, and repetitions 1 to 5 of RAND-H and 1 of EXC. A difference stops the reading; how close the money came is reported.
(3) *4 + 1.* `effectiveness/window.py` on every 4 + 1 case of seed 81: start, eta and forecasts use the 96 hours and no others, the batteries' charge at hour 96 is the one of the longer cases, and a change of all later demand and voltage changes nothing that an hour's order knows. The logged part of it (hours, eta, charge and offers
at hour 96 the same for every method) is checked on seeds 82-86 too. EFDa8286 and EFDb8286 wait for EFDa81 and EFDb81 to pass (1) to (3).
(4) *Limits and solver ends.* No order may make a contracted import go over its limit (`validation/economics.py`, and the package's own check); a stopped problem without a known gap is counted apart and never as closed.
*Found so far:* all stored days of seed 81 and P1 pass (1), (2) and (4): 288 days of this study, 2,468 of the earlier ones. P0 is completed from stored days (P0_REPORT.md, section 5).
(2) holds for the 144 rule days of seed 81 at the three values and the 240 of seeds 82-86 at V = 20,000; EFMa8286 and EFMb8286 went on at 04:08 UTC. EFVb81 passed (1) and (4) and EFVb8286 went on at 07:07 UTC; it passed at 12:22 UTC, so P1 and P1b are complete (P1_REPORT.md); EFMa8286 (240 days) passed (1), (2) and (4). (3) holds for seven of the eight 4 + 1 cases of seed 81 with all their 56 days at V = 20,000 (the eighth, M2p_1, when its days have ended; from 14:56 UTC the gates below do this); M2p_1 is not finished, so EFDa8286 and
EFDb8286 wait. 25 and more faults made on purpose for (2) and 11 for (3) were all found (test_effectiveness.py, test_window.py). Code: `8cba147f` holds the checks; the runs keep d10a7409.

**P2c: matched spending at V = 312.5; and the gain of the orders after four against after five days (added 2027-01-02, 14:08 UTC, before any day of EFMc and before any day at V = 5,000 after four ordinary days).** The user (2027-01-02): "1. Complete P2
first. [...] 2. Complete P3 (4+1). Fix the shared-start validation issue, enforce the 96-hour history and no-future-information checks for both settings, and compare the incremental probing gains between 4+1 and 5+1 at the same V (20,000 and 5,000). 3. Add
matched-spending comparisons at V = 312.5. Run RAND-H (five repetitions) and EXC using PROP's existing days and the registered matching protocol. Start with seed 81, verify all checks, then extend to all 48 M cases. 4. Correct the remaining reporting issues.
[...] Register the additional comparisons before running them. Prioritize P2 and P3 while using available server capacity efficiently. Keep the algorithm and default psi unchanged."
*Runs.* EFMc81 (48 days) and EFMc8286 (240): RAND-H, repetitions 1 to 5, and EXC, 5 + 1, planned from P1's stored PROP days at V = 312.5 (EFV81, EFV8286). Code, settings, starts, world, rules, seeds of the draws and checks are those of EFMa and EFMb; only the PROP day that
gives the targets is another. About 396 job-hours, 7 to 8 hours of the full server, about 25 USD. In the queue they come after P3 and fill the cores that P3 leaves free. Seeds 82-86 wait until seed 81 has passed gates (1), (2) and (4).
*What was known when this was written.* P1 on all 48 cases: PROP at V = 312.5 settles 181 CNY a day and misplaces 15 of 2,988 customers (99.50%), and it is the lowest setting that is practically comparable with the default. That is why the user chose it. PROP's side is therefore
not blind: a value picked for its good result may look a little better than it is, and this is said beside the result. P2 had been read at V = 20,000 and 5,000 on 48 cases and at 1,250 on seed 81. No rule's day at 312.5 existed. Of 4 + 1, seven of the eight
cases of seed 81 at V = 20,000 had been looked at while the reader was rehearsed; nothing at 5,000 and nothing of seeds 82-86.
*Reading of P2c:* P2's rules without a change. PROP *gets more from the same money* at V = 312.5 when the interval of PROP less the rule is above 0, for RAND-H and for EXC apart. Beside it: the lead at 312.5 less the lead at 20,000, the lead without the days whose search missed
the true tree, and the second reading on the well matched cases. 312.5 is the last value of this comparison, whatever it shows.
*Reading of the gain, 4 + 1 against 5 + 1, at V = 20,000 and at V = 5,000.* For x = 4 and 5 and each V, paired by case: (a) the gain of the orders, PROP x + 1 less NOORD x + 1, the same day without any order; (b) PROP x + 1 less the start x + 0; (c) PROP's lead over RAND-H and over
EXC. For each, the gain after four days less the gain after five with its interval over the 24 groups. Orders *help more after the shorter history* at a V when the interval of (a) is above 0 there; (b) and (c) are printed beside it. Also printed: how many errors NOORD leaves (the room for a
gain), the share of them that the orders avoid, the settled money and the CNY for each more customer placed right, and (a) without the cases in which a search missed the true tree. One limit holds for all of it: the day with orders is the case's fifth day in 4 + 1 and its sixth in 5 + 1, so the
difference holds the other day as well as the shorter history.
*The shared start.* The days at V = 5,000 after four ordinary days (EFDb) have no start job: they use the 4 + 0 start that EFDa made for the same case. `window.py` looked for it in the group's own folder, so gate (3) could not be run on EFDb. It now takes the two groups of a part together:
every day at both values must hold exactly that start (tree, its search record, its certificates, eta, 96 hours), one digest of the data and noise, and the same charge and offers in hour 0; and the calculation with another future is made for a PROP day at each of the two values, since the orders
that it replays differ. `matched.py` compares the two groups of a part in the same way. On seeds 82-86 the logged part runs on both values.

**Words used for the spending and for the solver (2027-01-02; they replace looser words in the reports).**
- *The carry.* The target of an hour is PROP's settled money of that hour plus what the rule's own earlier hours left of their targets. So one hour of a rule can settle more than PROP did in that hour, but the rule's money from the start of the day to any hour is never above PROP's. Orders are
  placed only in hours in which PROP placed orders. What is left after the last of them is not spent and is reported.
- *Two ratios.* The ratio *of a day* is one rule day's settled money over that of the PROP day it was planned from; RAND-H has five of them in a case. The ratio *of a case* is the mean settled money of the repetitions over PROP's. The registered limit (median at least 0.95) is on the days; the
  second reading (0.95 to 1.05) is on the cases. Each number says which it is.
- *An unknown gap.* A problem that stopped without a finite bound (an order) or whose record holds no gap (a tree) has an unknown gap. It is counted by itself, and medians, quantiles and largest values are over the known gaps only. Until now the order problems' medians counted it as 100%.

**Gates in the queue (2027-01-02, 14:56 UTC, before any day of seeds 82-86 of P3 and P2c).** The user (2027-01-02): "Integrate the independent `matched.py` and `window.py` checks into the scheduler. Do not release seeds 82-86 until all required seed-81
cases, repetitions and enhanced checks have passed. Prevent incomplete groups from passing silently." Until now a person ran these checks on the PC and then took a PAUSE file away. Now each check is a group of the queue (`effectiveness/gate.py`, installed by `eff_gate.sh`):

| gate | checks | and lets start |
|---|---|---|
| EFGa81 | EFDa81 (4 + 1, V = 20,000): records, and the full window check of each of the 8 cases | EFDa8286 |
| EFGb81 | EFDb81 (4 + 1, V = 5,000) together with EFDa81: records, and the full window check of each case with a PROP day of both values replayed | EFDb8286 (with EFDa8286, whose starts it uses) |
| EFGc81 | EFMc81 (V = 312.5): records | EFMc8286 |
| EFGa8286, EFGb8286, EFGc8286 | the same for seeds 82-86; the full window check of all 40 cases at both values | nothing; they say that the group may be read |

*Records* are: the group complete against the register; the validation package (gates (1) and (4)); `matched.py` (2), for 4 + 1 over both values; the logged part of `window.py` (3). *The register* is `validation/settings.py`, `registered`: every job's name from the protocol, never from the plan file or from what is in the folder. It closes
three ways in which a group could have passed with days missing: the validation package left out a job without done.json and did not say so; `matched.py` took its cases from PROP's days that were there; `window.py all` from the starts that were there. All three now refuse. Each output must still have the digest that its job wrote, and the gate's last
step refuses days that changed after they were checked. A refused check holds its gate, and what is behind it never starts. Each comparison is released by its own seed 81, as registered. Tests: `test_gate.py` (17 faults in a gate, 4 in real records, and the queue's own launch rule on the real plan files).

**The order solver's "unbounded" hour (2027-01-02; `effectiveness/ORDER_SOLVER_NOTE.md`).** One of 27,178 stored order problems (EFVb8286, PROP at V = 78.125, M1_1, seed 84, hour 18) ended "unbounded". Rebuilt and repeated on both computers: a numerical fault of Gurobi's second solve in the same model, not of the formulation, which has a finite optimum by
construction; every order that could pay was valued without a solver and none does. No stored result is affected. The validation package now refuses a group in which an order problem ends in any other way than proved or at its time limit, until the hour has been examined. Found on the way and left to the user, with nothing changed: the prediction of an order takes the cable
of a customer without any power in the record as exactly known, so PROP credits such orders with gain that does not arrive. The user (2027-01-02): "Plan the test". The plan is `effectiveness/PLAN_CABLE_TEST.md` (one repaired version, PROP-C; seed 81 first); nothing of it is registered or run before the user's own yes.

**Scripts.** `eff_job.py` (groups, one job, a group's check), `gate.py` and `eff_gate.sh` (the gates), `expect.py` (tells two checking tools the value or the number of days to expect), `no_future.py`, `eff_server.sh`, `eff_read.py`; the steps of a day are those of `remaining/jobs.py` and
`cleanup/bm_job.py`, on `remaining/jobqueue.py`.

### Phase D: the paper (this PC, during B and C)

| in the paper | experiment | what it shows (MAST accuracy first) |
| --- | --- | --- |
| Table: identification | E1, 48 development and 24 confirmation evaluations | builders (the best and the median), SB, proposed; per set A and M: MAST accuracy, right paths, behind cabinets, cabinet lines found / certified, F1, extra lines, wrong certificates, minutes; sign tests |
| Table: ablations | E2 | proposed against each part off; each part's aim and verdict |
| Figure and table: the node MIQP | E3 and N1 | time to proof and gap against the node's children, every solve; exactness against enumeration |
| Figure and table: probing | E4 | MAST accuracy against the passive days (4, 6, 8) and x + 1 (x = 3, 5, 7) per set; better / worse / equal against (x + 1) + 0; certified lines; CNY a day |
| Table: what each part of the day does | E4b (seed 81) | each part's aim, its check in the hourly logs and its verdict (section 4), the accuracy beside it |
| Table: the unmetered load | E5 | the load's path and the tree: the 72 twins at 8 + 0 (with the best builder and SB: `e5_hidden_base`); the 12 probing days at the registered rung, 5 + 1 against 6 + 0 (`run_case.py`'s default since the freeze), with the best builder and SB at 6 + 0 (`e5_base6`) |
| Figure: accuracy against data and noise | E10 (with E6's rows) | MAST accuracy against 3-8 days (with (x - 1) + 1) and noise 0.5-8 times: the best builder, SB, proposed; cables 0.5 and 2 times in a table |
| Table: confirmation | E7 | each registered prediction, met or not |
| Figure and table: what a probing day buys | E12 | one typical day hour by hour; CNY, order hours, homes, kWh and the hour the first question closes, over every day |
| Table: the baselines on the probed data | E13 | proposed x + 1 against SB and the best builder on the same x + 1 days; SB x + 1 against SB (x + 1) + 0 |
| Figure: the cost-accuracy frontier | E14 | MAST accuracy and certified lines against CNY: the question's value, 6 + 2 and 5 + 3, the passive points |

`paper/procedure.tex` (draft v20, frozen 2026-12-04) states the frozen method: Algorithm 1 with X240's settings and
Algorithm 2 the frozen day. Its results section still holds the earlier development evidence; it is written from
these tables only. The tables are printed by the scripts in section 7 (`arm_compare.py`, `ladder_accuracy.py`,
`attention_check.py`, `hidden_compare.py`); no new script is added for them.

**Phase D started: Tables I and II (2026-12-09; the user: "Start the paper tables from X240's results").** Phase H's
development rows (stages 3 and 4, all groups ended with exit 0 by 2026-12-08 17:41 UTC) were read here for the first
time. They are copied into `phaseH/`, beside E7's. The printed tables, their commands and the reading notes are in
`phaseH/PAPER_TABLES.md`; the LaTeX is `paper/tables_frozen.tex`, which only formats the printed files (not yet
`\input` in `procedure.tex`). MAST accuracy first:
- *Table I, 8 + 0* (`arm_compare.py --builders`): X240 against SB, A / M: seeds 81-83 99.8% / 97.2% against 59.8% /
  55.1%; seeds 84-86 (E11) 98.2% / 96.9% against 56.0% / 56.9%; E7 99.0% / 98.5% against 57.4% / 59.8%. The best
  builder per case, chosen with the truth, 15.3-19.4%. Over the 96 development cases X240 is better than SB on 72,
  worse on 0 (p = 2.1e-22).
- *Table II, x + 1 against (x + 1) + 0* (`ladder_accuracy.py --passive --day`): on the M set better / worse 21 / 0,
  18 / 0, 13 / 0, 9 / 0 at x = 4-7 (seeds 81-83), 15 / 0 at E11's 5 + 1 and 10 / 0 at E7's. On the A set 5 / 1,
  2 / 0, 2 / 0, 1 / 0, E11 4 / 1, E7 1 / 0. The worse cases: A2p_1 s83 at 4 + 1 (67 -> 65) and A2p_1 s86 at 5 + 1
  (74 -> 73).
- *A wrong certificate (new):* E11's 8 + 0 tree of M2p_1 s86 certifies a false 21-meter cabinet line
  (`phaseH/s4_wrong.log`). It is the frozen method's first wrong certificate in any row: 0 in the 576 trees of seeds
  81-83 and 0 in E7's 96 (prediction 3 holds), 1 in E11's 192. **Investigated** (the user, 2026-12-09: "Yes,
  investigate it"; `phaseH/wrong_cert_s86.md`, offline, nothing changed): the tree is the truth except meter 28, a
  single home on the 22-meter cabinet line, hung in the side-by-side 31-meter line. The certificate behaved as
  defined: its one-meter check tried the true placement and found it 4.88 worse (> m). The cause is the meter noise
  (truth better by 353 020 without it, census "data: noise"); with the noise drawn again, the wrong placement never
  reached m (0 of 40; best wrong place 0 of 30, 7 of 30 above 0), and the run lies about 3 sd out. Rate: 1 of 332
  development certificates (331 true), 0 of 31 in E7; the same kind as the first freeze's M2p_0 s81 (meter 70, gap
  4.75). A one-meter margin of m + ln 50 would have stopped it but removes 218 of the 331 true certificates; nothing
  adopted, the user's decision. **Decision (the user, 2026-12-10 02:20 UTC: "Report as measured"):** the certificate
  stays as frozen, and the paper reports it as a margin rule with its measured rate: Table I's footnote b
  (`paper/tables_frozen.tex`) and one sentence in section IV's "Limits" (`paper/procedure.tex`): 1 of 332 certified
  cabinet lines false over the development trees, 0 of 31 in the confirmation. The paper gives the rate only and does
  not show the case (the user, 2026-12-10: "Do not need to express this detailly, just do not show the case").
- *Table III, where the remaining errors come from (2026-12-10; the user: "Yes, add it", after asking about the
  search).* `diagnostics/error_census.py` on the development rows of Tables I-II (seeds 81-86: 8 + 0, 6 + 0, the
  5-day starts and 5 + 1 ends, 384 trees; rows `phaseH/dev_error_census.jsonl`, table `dev_error_census.txt`), beside
  E7's census of 2026-12-07. Each tree's meters lost go to data (dH <= 0), margin (0 < dH < m, or every missing line
  that pays alone dropped by the decided step) or search (dH >= m otherwise, an upper bound). Development 8 + 0: 119
  meters lost, 30 / 39 / 50; 6 + 0: 187, 76 / 60 / 51; starts: 375, 123 / 86 / 166; 5 + 1 ends: 75, 32 / 8 / 35. E7:
  8 + 0 20, 11 / 9 / 0; 6 + 0 103, 16 / 34 / 53; starts 97, 65 / 12 / 20; ends 19, 9 / 10 / 0. In all 239 trees with
  an error the truth wins without the meters' noise (never the model or the gains). The search failures at 8 + 0 (2
  trees) and after the probing day (4 trees) are all in the side-by-side layouts A2p and M2p; A2p_1 s84 keeps the
  compromise line across both cabinets through its probing day. Notes and the table: `phaseH/PAPER_TABLES.md`;
  LaTeX Table III `tab:errors` in `paper/tables_frozen.tex`.
- *Table IV, the ablations (2026-12-11; phase J, after the user's "Yes, rerun them").* E2 on the main data, seeds
  81-83, each part off against X240 case by case (phase J results above; printed table `phaseJ/e2_compare.md`).
  LaTeX Table IV `tab:ablations` in `paper/tables_frozen.tex`. The cables (E6) and E3's XC are in
  `phaseH/PAPER_TABLES.md`. The cables go into the robustness table with E10.
- *Not yet tabled:* E3 and N1 (the solve times; XC's equal trees are in `PAPER_TABLES.md`), E4b, E5, E10 (with E6's
  cables), E12, E13, E14 and F1.

### Time line (from 2026-12-04, 16:00 UTC)

| when | server | this PC | you |
| --- | --- | --- | --- |
| now to about 19:30 UTC | E6's last two settings; E9 (PS2 since 15:37 UTC, A2-RB when E6 frees 8 workers) | F1-F3 prepared; the paper's skeleton (sections, tables, figures) | |
| about 19:30-20:30 UTC | stopped | E9, E5's day and E6 read and reported | D1-D8 |
| the freeze, about 3-4 h after your decisions | | the alignment (phase A): switches, F1-F3, standalone and its checks, tests, texts | |
| the next 20 h (10 on 60 workers) | phase B | the tables as the rows arrive (E1 and E4 after 12 h) | |
| then about 3-5 h | E7 | | the registration and E7's go-ahead |
| then about a day | stopped | the paper's results | |

From your decisions to the last development table: about a day; to the confirmation's result: about a day and a
half; the paper's results a day after that.

## 7. Where things are

| | rows | table script |
| --- | --- | --- |
| E1 | phase B: `phaseB/e1_s<seed>.jsonl`; before: `arm_S81_fix.jsonl`, `arm_SB81.jsonl`, `arm_S_SB_82_83.jsonl`, `x240_81.jsonl`, `x240_82_83.jsonl` (this PC) | `diagnostics/arm_compare.py`; wrong certificates: `diagnostics/wrong_cert_check.py` |
| E2 | `e2_81_<arm>.jsonl` (this PC, X240 base; against `x240_81.jsonl`), tables in `e2_81_tables.txt`; seeds 82-83: `e2_8283_<arm>.jsonl` against `x240_82_83.jsonl` (this PC, not in the repo); before: `abl_*.jsonl` on the server (stopped, 60 s base) | `arm_compare.py`, `diagnostics/margin_check.py` |
| E3 | `m2p_SP_X240_81.jsonl`, `x240_sidebyside_83.jsonl`, `xc_sidebyside_81_83.jsonl` (server), `x240_81.jsonl` (this PC); `diagnostics/node_converge_3600.txt` | `arm_compare.py`, `diagnostics/run_stats.py` |
| E4 | phase B: `phaseB/e4_x7_s<seed>.jsonl` (7 + 1), `phaseB/e4_x5_s<seed>.jsonl` (5 + 1, with the 6 + 0 rows `phaseB/e6_days6_s<seed>.jsonl`; 3 + 1 as it arrives; 4 + 1 and 6 + 1: `~/runs/B/e4_x4_s<seed>.jsonl`, `e4_x6_s<seed>.jsonl` with the 5 + 0 and 7 + 0 rows `e6_days5_s<seed>.jsonl`, `e6_days7_s<seed>.jsonl`); before: `e4_x7.jsonl` (7 + 1 with p0 = p_R, server), `e1_x240_81.jsonl` (its 8-day X240 rows); with the default day: `e4_x7P.jsonl` (done; its split switches set on read-back, `switches_note`), `e4_x5P.jsonl`, `e4_x3P.jsonl` | `diagnostics/attention_check.py`, then `diagnostics/ladder_accuracy.py`; `diagnostics/procedure_check.py --rows` (with `--days 6` or `--days 4` for 5 + 1 and 3 + 1); wrong certificates: `diagnostics/wrong_cert_check.py`; the 5 + 1 checks of 2026-12-05: `diagnostics/cabinet_reach.py`, `diagnostics/unasked_rivals.py` (`phaseB/checkb_unasked_x5.jsonl`) |
| E4b | `e4b_<arm>.jsonl` (base `e4_x7P.jsonl`) | the aim checks (`diagnostics/attention_check.py`, extended; section 4), then `diagnostics/ladder_accuracy.py` |
| E9 | A2-RB: `e9_rb.jsonl` (base `e4_x7P.jsonl`); PS2: `e9_ps2.jsonl` (ladders) and `e9_ps2_base.jsonl` (8-day X240 rows), this PC; second round: `e9_ps2rb.jsonl`, `e9_ps2rb_z0.jsonl`, `e9_ps2rb_k1.jsonl` (base `e9_ps2.jsonl`), server | `diagnostics/attention_check.py`, `diagnostics/ladder_accuracy.py`, `arm_compare.py` |
| E5 | `hidden_S81.jsonl`, `diagnostics/load_copy_calibration.jsonl`; the probing day: `e5_day/` (one json and one log per case) | `diagnostics/hidden_compare.py` |
| E6 | `e6_<setting>.jsonl` (days 6 and 4 are E4's 5 + 1 and 3 + 1 runs; `e6_days3.jsonl.failed.jsonl`: A2p and M2p at 72 hours) | `arm_compare.py` |
| E10 | `~/runs/E/e10_<setting>.jsonl` (days 3; noise 0.5, 2, 4 and 8 times; days 5 and 7: E4's 5 + 0 and 7 + 0 rows `~/runs/B/e6_days5_s<seed>.jsonl`, `e6_days7_s<seed>.jsonl`), with E6's and E1's rows | `arm_compare.py`; the builders' trees scored by MAST as `ladder_accuracy.py` scores a tree |
| E11 | `~/runs/E/e11_8d.jsonl`, `e11_days6_s<seed>.jsonl` and `e11_x5_s<seed>.jsonl` (seeds 84-86) | `arm_compare.py`, `ladder_accuracy.py`, `wrong_cert_check.py` |
| E12 | E4's probe rows (`phaseB/e4_x<x>_s<seed>.jsonl`) and E7's | `diagnostics/probing_purchase.py` |
| E13 | `~/runs/E/e13_x<x>.jsonl` against E4's probe rows and the (x + 1) + 0 rows | `diagnostics/probed_baselines.py read` |
| E14 | `~/runs/E/e14_v<value>.jsonl`, `e14_k23.jsonl` | `ladder_accuracy.py`, `probing_purchase.py` (the CNY) |

The findings, with the one-off diagnostics behind them, are in `REVIEW_2026-12-02.md` sections 8-13.

Commands, from `topology_study` on the server (each writes its own rows):

    common="--loads edp --layouts A1,A2s2,A2p,N0,M1,M2s,M2p,M0 --per-seed 2 --limits mid --budget 12,2000,30000,20000"
    python ptid/runs/main_cases.py run $common --seeds 81 --arms X240 --out ~/runs/e1.jsonl              # E1, E3 (then --seeds 82,83)
    python ptid/runs/main_cases.py run $common --seeds 81 --arms XG,X1,XN --out ~/runs/e2_a.jsonl           # E2
    python ptid/runs/main_cases.py full $common --seeds 81 --arms X240 --splits 1 --no-fair --out ~/runs/e1.jsonl --probe-out ~/runs/e4.jsonl   # E4 (--days 6, 4 likewise)
    python ptid/runs/main_cases.py run --hidden --hidden-arms X240 --no-controls --seeds 82 --layouts A1,M1,A2p --per-seed 2 --limits mid --budget 12,2000,30000,20000 --out ~/runs/e5_82.jsonl   # E5
    python ptid/runs/main_cases.py run $common --seeds 81 --arms SB,X240 --days 4 --out ~/runs/e6_days4.jsonl   # E6 (likewise --v-noise, --cable-scale)
    python -B experiments/node_miqp/diagnostics/day_replay.py ~/runs/e4.jsonl ~/runs/e4b_W.jsonl 14 1 all STAKES=0   # E4b, A2-W (likewise KAPPA_MIN=1, PHI=0, NEW_LINES=0, ADDITIONS=0, STEADY=0, END_CLIMB=0)
    python -B experiments/node_miqp/diagnostics/day_replay.py ~/runs/e4_x7.jsonl ~/runs/e9_rb.jsonl 8 1 all probe.RB_MAX=0.1   # E9, A2-RB
    PTID_P_S=2 python -B experiments/node_miqp/diagnostics/day_replay.py ~/runs/e9_ps2.jsonl ~/runs/e9_ps2rb.jsonl 10 1 all probe.RB_MAX=0.1   # E9 second round, PS2-RB (PS2-RB-Z: probe.RB_MAX=0.1,Z_DAY=0; PS2-RB-K: probe.RB_MAX=0.1,KAPPA_MIN=1)
    python ptid/runs/main_cases.py full $common --seeds 81 --arms X240 --splits 1 --p-s 2 --out ~/runs/e9_ps2_base.jsonl --probe-out ~/runs/e9_ps2.jsonl   # E9, PS2
    cd standalone && python run_case.py --layout A1 --draw 0 --seed 81 --hidden cabinet,0.10,homes --probe --out ~/runs/e5_day/A1_0_cabinet.json   # E5's probing day (and its 8 + 0)

Stage 1 as run (2026-12-04): one queue on the server (`~/runs/stage1b.sh`, log `~/runs/stage1.log`) with these
commands: E4 at 7 + 1 from `x240_81.jsonl`'s trees (`--out e1_x240_81.jsonl --probe-out e4_x7.jsonl`, 16 workers);
5 + 1 and 3 + 1 with `--arms SB,X240 --days 6` and `--days 4` (`--out e6_days6.jsonl`, `e6_days4.jsonl`;
`--probe-out e4_x5.jsonl`, `e4_x3.jsonl`; 7 workers each); then E4b's seven replays of `e4_x7.jsonl` (8 workers
each), E5's 12 days (6 at a time) and E6's other six settings (`e6_days3`, `e6_noise05` = `--v-noise 0.00025`,
`e6_noise2` = 0.001, `e6_noise4` = 0.002, `e6_cable05`, `e6_cable2`; 8 workers each). At 03:29 UTC the queue was
taken over by `~/runs/stage1d.sh` (the default day became PHI with KAPPA_HALF; E4's ladders, already running, kept
p0 = p_R in their days): the default day is replayed from each ladder's own start (`day_replay.py`, from `~/Topo2` at
a57ec46: `e4_x7P` on 16 workers from 03:36, then `e4_x5P`, `e4_x3P`), E4b's seven arms replay from `~/Topo2` too
(the default day with one part off), and E5's days run `~/Topo2`'s standalone with `~/Topo`'s data
(`STANDALONE_DATA`). These replays were started before day_replay recorded the replay's own switches (2026-12-04):
their rows hold E4's start switches (p0 = p_R), so the switches are set from the commit and the arm when the rows
are read back. At 04:55 UTC `~/Topo2` moved to f6887bb, which has the day_replay fix (the ptid code differs from
a57ec46 in comments only). E4b's arms start after that, so their rows hold their own switches; only `e4_x7P` needs the
fix when read back (done 2026-12-04: `start_switches` holds what the row had, `switches` a57ec46's day, `switches_note` says so). At 05:24 UTC, after the standalone check (its note above), `~/runs/stage1e.sh` took over the queue from stage1d.sh (its
controller stopped; the running groups kept), with `~/Topo2` at the standalone check's commit, 6b33948 (its ptid/ is f6887bb's: the running E4b replays are unchanged). E5's days run
`run_case.py --probe` without `--only-ladder`: 8 + 0 with X240 too, for the case-by-case comparison, and the load's
place recorded at the rung's start.

E2's arms take one part off `main_cases.ABLATION_BASE`: X240 since 2026-12-03, when seed 81 confirmed it ("S" before).
