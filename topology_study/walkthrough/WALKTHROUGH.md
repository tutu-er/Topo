# Code walkthrough

[简体中文](WALKTHROUGH.zh-CN.md) · [View source and notes side by side](walkthrough.html)

Edit the notes in [NOTES.md](NOTES.md).


The flows below follow the study and standalone entry points from inputs to outputs. In the HTML, a function link
opens its source and line notes. Study runs import `ptid/`; the standalone imports `standalone/topo/`, a trimmed
copy with the proposed options fixed by make_topo.py. Check 1 of check_equivalence.py compares its top-level
statements with the folded study modules. Shared method code is shown in its standalone form; study drivers and
diagnostics marked "(selected)" show only the functions used in these flows.

From `topology_study/`, run the study driver with `python -m ptid.runs.main_cases`. For the EDP study configuration,
append `--loads edp --limits mid --budget 12,2000,30000,20000` to the driver examples below. The CLI defaults to
synthetic loads, short limits and a different budget. The standalone sets the proposed defaults itself. The decision
margin is m = 4.6. Results report MAST accuracy, right paths, paths behind cabinets, cabinet lines found, F1, extra
lines, certificates, false certificates within the tested set, and elapsed time.

## Common 1: one case and its readings

1. [`make_main`](../standalone/topo/runs/main_cases.py#L482) (layout, seed, draw, pool) gives a `Case`: the layout's fixed
   cabinets, the EDP customers drawn for (seed, draw), the start day. With `--hidden`, `dataclasses.replace(f,
   hidden=(place, share, kind))` adds an unmetered load ([`hidden_instances`](../ptid/runs/main_cases.py#L621)). With E6's
   settings, [`with_settings`](../ptid/runs/main_cases.py#L1207) changes `hours`, `v_noise` or the cabinet cables' r.
2. [`Case.network`](../standalone/topo/runs/main_cases.py#L382) builds the feeder's buses and cables.
   [`Case.loads`](../standalone/topo/runs/main_cases.py#L231) gives each meter's quarter-hour P, Q (M cases:
   [`Case.mg_net`](../standalone/topo/runs/main_cases.py#L198), load minus PV plus battery).
   [`Case.hidden_load`](../standalone/topo/runs/main_cases.py#L274) gives the unmetered load's flow when there is one.
3. [`Simulator.hours`](../standalone/topo/runs/node_study.py#L210) runs the AC power flow
   ([`power_flow`](../standalone/topo/cases/physics.py#L39)) every quarter hour and averages to hours
   ([`hourly`](../standalone/topo/cases/physics.py#L90)). The meters' errors are added by
   [`Meters.read`](../standalone/topo/runs/node_study.py#L182). Out: `data` = dict(P, Q, Y = V0^2 - V^2 (hours x meters),
   V0sq, Ppcc, Qpcc). An order u (pu per meter) enters here as extra metered power.
   [`Simulator.history`](../standalone/topo/runs/node_study.py#L226) gives the 8 passive days.
4. The truth for scoring: [`Case.truth`](../standalone/topo/runs/main_cases.py#L358) (true lines) and
   [`Case.root_lines`](../standalone/topo/runs/main_cases.py#L354) (the true cabinet lines).

## Common 2: Algorithm 1 for one arm (the study's path)

[`one`](../ptid/runs/main_cases.py#L959) runs this for every arm the run names. `st` = [`arm_settings`](../ptid/runs/main_cases.py#L894)
(arm) on [`limits`](../ptid/runs/main_cases.py#L879)("mid"). The arm changes only fields of `st`; the lines that read each
field are named here.

1. [`model_of`](../standalone/topo/runs/node_study.py#L257)(data) gives the model, with the gate deciding the load.
2. [`identify`](../standalone/topo/method/identify.py#L250)(P, Q, Y, V0sq, Ppcc, Qpcc, st): Algorithm 1, lines 1-13.
   - Line 1, the gate: [`balance`](../standalone/topo/method/model.py#L43) and [`load_share`](../standalone/topo/method/model.py#L51).
     The load becomes leaf n when the absolute active-power share is at least 1%.
   - Line 2, the model: [`Model.__init__`](../standalone/topo/method/model.py#L114). Its score H(T) = RSS / (2 sigma^2) +
     beta k(T) comes from [`Fitter.crit`](../standalone/topo/method/model.py#L236); sigma^2 comes from
     [`saturated_sigma2`](../standalone/topo/method/model.py#L86).
   - Line 3: [`builder_trees`](../standalone/topo/method/builders.py#L31), the nine builders.
   - Line 4, the pool: lines with at least `st.first_votes` votes (X240: 3; **X1**: 1). With the load,
     [`with_load`](../standalone/topo/method/identify.py#L116) and [`place_load`](../standalone/topo/method/identify.py#L136).
   - Lines 5-6: [`solve`](../standalone/topo/method/identify.py#L144). Local search
     ([`local_search`](../standalone/topo/method/search.py#L48)), then the tree MIQP
     ([`tree_miqp`](../standalone/topo/method/miqp.py#L105), `st.first_seconds` = 900 s).
   - Lines 7-13: [`passes`](../standalone/topo/method/identify.py#L310), at most 8 passes until stable. Each pass runs:
     - [`price`](../standalone/topo/method/identify.py#L186) and [`best_addition`](../standalone/topo/method/search.py#L290) scan for
       candidate child unions. Nodes with at most K children are enumerated. Wider nodes use
       [`node_miqp`](../standalone/topo/method/search.py#L84) with `st.node_seconds` (X240: 240 s, **XC**: 3600 s),
       warm-started by [`greedy_union`](../standalone/topo/method/search.py#L262). **XG** uses greedy search at wide nodes.
       [`node_price`](../standalone/topo/method/search.py#L253) computes the extra union penalty using `st.node_gamma`
       (**X0**: 0). Selection then solves a tree MIQP over the pass's candidate lines (**XN** skips selection).
     - [`swaps`](../standalone/topo/method/identify.py#L215), with [`node_swap`](../standalone/topo/method/search.py#L381)
       (**XW**: `node_swap=False`, no swaps).
3. The end steps, back in [`one`](../ptid/runs/main_cases.py#L959) (**XE**: `end_steps=False` skips root swap, polish and
   prune):
   - Line 14: [`finish`](../standalone/topo/runs/node_probe2.py#L208)(m, lines, st.node_seconds). The root swap
     ([`question`](../standalone/topo/runs/node_ladder.py#L50), then [`node_scan`](../standalone/topo/runs/node_study.py#L304) at the
     root, then [`final_tree`](../standalone/topo/runs/node_ladder.py#L67)), then
     [`polish`](../standalone/topo/runs/node_probe2.py#L139) (single-leaf moves,
     [`meter_moves`](../standalone/topo/runs/node_probe2.py#L99)). **SB** runs the polish alone.
   - Line 15: [`prune`](../standalone/topo/runs/main_cases.py#L508).
   - Line 16: [`decided`](../standalone/topo/runs/node_probe2.py#L235) (**XD**: `decided_step=False`).
4. Line 17, the certificate of each found true cabinet line: [`certify`](../standalone/topo/runs/node_probe2.py#L152). It runs
   the node flip test ([`node_label`](../standalone/topo/runs/node_study.py#L353), `st.cert_seconds or 60` s; XC: 3600 s) and
   the one-meter check ([`meter_moves`](../standalone/topo/runs/node_probe2.py#L99) across the line). Large wrong lines are
   tested too (`extra_decided` counts which pass). These checks cover local alternatives to the fitted line.
5. The row, `row["arms"][arm]`: tree, found, certified, passes (lines added), undecided (lines the decided step
   dropped), node_solves (each node MIQP's children, seconds, status and gap), timing. With the load, also the source
   report and `path_right`.

The standalone's [`algorithm1`](../standalone/alg1.py#L41) is the same chain written out with X240's settings
([`settings`](../standalone/alg1.py#L36)). Check 6 compares its tree and pass trace with this path on three small feeders. A bound for one pool or node applies to that subproblem. The full procedure returns the tree found by its sequence of restricted searches.

## Common 3: one probing day (Algorithm 2)

[`probing_day`](../standalone/topo/runs/probe_cert.py#L587)(f, sim, data, tree, first_hour) runs these steps:

1. [`probe_day`](../standalone/topo/runs/probe_cert.py#L450) runs 24 closed-loop hours from the start tree:
   - Questions: [`ask`](../standalone/topo/runs/probe_cert.py#L434), which calls
     [`climb`](../standalone/topo/runs/probe_cert.py#L417) and [`questions`](../standalone/topo/runs/probe_cert.py#L202). The questions
     come from [`alternatives`](../standalone/topo/runs/probe_cert.py#L129) (local edits to each line, including a node-model alternative at cabinet lines),
     [`additions`](../standalone/topo/runs/probe_cert.py#L151) (missed laterals, **A2-A**),
     [`new_lines`](../standalone/topo/runs/probe_cert.py#L166) (missed cabinet lines, node MIQP, **A2-N**) and
     [`load_places`](../standalone/topo/runs/probe_cert.py#L181). A question is kept while it is not answered by the stop rule
     [`margin`](../standalone/topo/runs/probe_cert.py#L262), with the passive rate from
     [`passive_rate`](../standalone/topo/runs/probe_cert.py#L269).
   - Every hour: refit on all data ([`model_of`](../standalone/topo/runs/node_study.py#L257),
     [`score`](../standalone/topo/runs/node_study.py#L267)). A challenger replaces the leader when its score is lower by more
     than m. The new working tree becomes the basis for the next question set (**A2-S**, STEADY).
   - Calibration: [`kappa_of`](../standalone/topo/runs/probe_cert.py#L387) (p0 = 1/2, KAPPA_HALF; **A2-K**) and
     [`shrink`](../standalone/topo/runs/probe_cert.py#L410).
   - Weights: [`question_weights`](../standalone/topo/runs/probe_cert.py#L347), from
     [`odds`](../standalone/topo/runs/probe_cert.py#L322) (p_R, pi_R), [`probing_settles`](../standalone/topo/runs/probe_cert.py#L338)
     (phi_R, **A2-PHI**) and [`order_rate`](../standalone/topo/runs/probe_cert.py#L298). The formula is w_R = 2 p_R max(0,
     phi_R - pi_R) m / (n max(delta_R, 0.1)) (accuracy weights; **A2-W** turns them off).
   - The order: [`order`](../standalone/topo/runs/probe_cert.py#L362), over the offer menu
     ([`feasible_blocks`](../standalone/topo/method/probe.py#L153)). It runs
     [`shortlist_exact`](../standalone/topo/runs/probe_order_exact.py#L110) (6 customers, exact), then
     [`order_miqp`](../standalone/topo/runs/probe_order_exact.py#L179) (full finite menu, 20 s solver budget, 1% relative MIP-gap target). The order's
     value comes from eq. 13 ([`prediction`](../standalone/topo/method/probe.py#L84),
     [`separation`](../standalone/topo/method/probe.py#L110)) and kappa ([`kappa`](../standalone/topo/method/probe.py#L67)). The
     limits are the CNY caps, 12 homes, the power cap ([`order_cap`](../standalone/topo/runs/probe_cert.py#L245)), the
     transformer and the voltage band.
   - The hour is played: [`Simulator.hours`](../standalone/topo/runs/node_study.py#L210) with the order, then
     [`join`](../standalone/topo/runs/node_study.py#L230).
2. [`day_end`](../standalone/topo/runs/probe_cert.py#L573): the leader climbs (**A2-E**, END_CLIMB). Then
   [`refit`](../standalone/topo/runs/node_probe2.py#L260) runs Algorithm 1 on all data with X240's settings (`node_probe2.ST`,
   set by [`probe_settings`](../ptid/runs/main_cases.py#L1525) or [`configure`](../standalone/alg2.py#L38)). The leader is replaced
   only when the rerun beats the finished leader by more than m.
3. [`outcome`](../standalone/topo/runs/node_probe2.py#L175) compares the day's tree with the truth: found, certified
   (certify), wrong, F1, the load's path ([`load_place`](../standalone/topo/runs/node_probe2.py#L124)).

The day's switches are recorded in every rung ([`run_switches`](../standalone/topo/runs/probe_cert.py#L542)).
[`probe_settings`](../ptid/runs/main_cases.py#L1525) sets the day's inputs: 12 homes, 2000 CNY an hour, 30000 a day, psi =
20000 / m, KEEP_MARGIN = PREV_POLISH = m, and Algorithm 1 = X240 inside the day.

## E1: do the cabinet lines get found?

Command: `main_cases.py run --seeds 81 --arms SB,X240` (then seeds 82-83; builders come with every row).

1. [`run`](../ptid/runs/main_cases.py#L1226) builds the cases (Common 1, `instances` with `--layouts`) and runs one worker per
   evaluation: [`one`](../ptid/runs/main_cases.py#L959).
2. In `one`, the builders' trees are scored as they are (`builder_f1`, `builder_trees`). Each true cabinet line's
   evidence is recorded. Then Common 2 runs for SB (no node MIQP: wide nodes are skipped, polish only, no certificate)
   and for X240 (the proposed arm).
3. Read with `diagnostics/arm_compare.py`. Its [`measures`](../experiments/node_miqp/diagnostics/arm_compare.py#L35) uses
   [`mast_metrics`](../standalone/topo/runs/main_cases.py#L544) (MAST accuracy, through
   [`agreement`](../standalone/topo/method/mast.py#L68)) and [`right_paths`](../standalone/topo/runs/main_cases.py#L535). The script
   prints the pooled table and paired sign tests.

## E2: is each part needed?

Command: `main_cases.py run --seeds 81 --arms XG,X1,XN,XW,XE,XD,X0`, against X240's rows.

1. The same chain as E1. Each arm is X240 with one field changed ([`arm_settings`](../ptid/runs/main_cases.py#L894)). Where
   the field acts in Common 2:
   - XG: `wide_node_greedy` in price (greedy union instead of node MIQP);
   - X1: `first_votes` in the pool;
   - XN: `select` after line generation;
   - XW: `node_swap` in swaps;
   - XE: `end_steps` in one (finish, polish, prune);
   - XD: `decided_step` in one (decided);
   - X0: `node_gamma` in the wide-node price.
2. Read with `arm_compare.py`. Its steps table reads `passes[].added` (lines the passes added) and `undecided` (lines
   the decided step dropped), each true or false against [`Case.truth`](../standalone/topo/runs/main_cases.py#L358).

## E3: does the node MIQP converge?

Command: `main_cases.py run --arms XC` (and S, X240) on the side-by-side cases.

1. The same chain. XC sets `node_seconds = cert_seconds = 3600`: [`node_miqp`](../standalone/topo/method/search.py#L84) and
   the certificate's [`node_label`](../standalone/topo/runs/node_study.py#L353) get one hour each.
2. Every node MIQP is recorded in `search.SOLVES` (children, seconds, status, gap), which `one` copies to
   `node_solves`. `diagnostics/run_stats.py` and `arm_compare.py` read them.

## E4: one probing day against one more passive day

Command: `main_cases.py full --seeds 81 --arms X240 --splits 1 --no-fair` (and `--days 6`, `--days 4` for 5 + 1 and
3 + 1).

1. [`full`](../ptid/runs/main_cases.py#L1591) splits each evaluation into parts ([`part`](../ptid/runs/main_cases.py#L1572)).
   - "base" runs [`one`](../ptid/runs/main_cases.py#L959) (Common 2 with X240; or "head" when the X240 row is already in
     `--out`). Then [`head`](../ptid/runs/probe_cert.py#L895) scores the identification tree (`proposed`). It also logs a second
     [`finish`](../standalone/topo/runs/node_probe2.py#L208) (X240 root scan: 240 s) and decided step as `proposed_finished`.
   - "split 1" runs [`split_rung`](../standalone/topo/runs/probe_cert.py#L557)(f, 1). It runs
     [`refit`](../standalone/topo/runs/node_probe2.py#L260) (Algorithm 1 with X240) on the first 7 days, which gives the
     rung's start, scored by [`outcome`](../standalone/topo/runs/node_probe2.py#L175). Then one
     [`probing_day`](../standalone/topo/runs/probe_cert.py#L587) (Common 3).
   - [`probe_settings`](../ptid/runs/main_cases.py#L1525) runs first in each worker, so the day uses the budget and X240.
2. [`assemble`](../ptid/runs/probe_cert.py#L985) joins the parts into one ladder row, and
   [`stamp`](../ptid/runs/main_cases.py#L1507) records the budget and `refit_arm`.
3. Read with `diagnostics/attention_check.py` (aims first), then `diagnostics/ladder_accuracy.py`. In ladder_accuracy,
   [`main`](../experiments/node_miqp/diagnostics/ladder_accuracy.py#L53) takes 8 + 0 from `proposed` and 7 + 1 from the
   split's last day for an eight-day case. [`score`](../experiments/node_miqp/diagnostics/ladder_accuracy.py#L38) computes MAST accuracy, right
   paths and the rest. The case-by-case pairs and the sign test compare 7 + 1 with 8 + 0. Last,
   `diagnostics/procedure_check.py --rows` ([`check_rung`](../experiments/node_miqp/diagnostics/procedure_check.py#L45))
   checks every hour against the day's rules.
4. Since 2026-12-03 the same seed gives the same data at any length
   ([`later_days`](../standalone/topo/runs/main_cases.py#L109)). So x + 1 and (x + 1) + 0 read the same days.

## E4b: does each part of the day do its job?

Command: `day_replay.py e4_x7P.jsonl e4b_<arm>.jsonl 14 1 all NAME=VALUE`, one part off per arm. The arms are A2-W
STAKES=0, A2-K KAPPA_MIN=1, A2-PHI PHI=0, A2-N NEW_LINES=0, A2-A ADDITIONS=0, A2-S STEADY=0 and A2-E END_CLIMB=0.

1. [`job`](../experiments/node_miqp/diagnostics/day_replay.py#L21) sets the switch on the study's probe_cert, then
   [`probe_settings`](../ptid/runs/main_cases.py#L1525) with the row's own budget and `refit_arm` (X240). It rebuilds the case
   with [`make_main`](../standalone/topo/runs/main_cases.py#L482), replays [`probing_day`](../standalone/topo/runs/probe_cert.py#L587)
   from the row's logged 7-day start tree on the same days, and writes the row with the new day and its own switches.
2. Where each switch acts (Common 3):
   - STAKES: the weights in question_weights;
   - KAPPA_MIN = 1: kappa_of is pinned to 1, no calibration;
   - PHI: phi_R in probing_settles (1 when off);
   - NEW_LINES: new_lines;
   - ADDITIONS: additions;
   - STEADY: rebuilds and climbs by m;
   - END_CLIMB: day_end's climb.
3. Read with [`aims`](../experiments/node_miqp/diagnostics/attention_check.py#L317). Per day,
   [`day_aims`](../experiments/node_miqp/diagnostics/attention_check.py#L121) measures each part's aim from the hourly log
   (added evidence, decided, useless, toward the truth, calibration, missed cabinet lines found, laterals, climbs).
   Then ladder_accuracy.py.

## E5: an unmetered load

Identification command: `main_cases.py run --hidden --hidden-arms X240 --no-controls --seeds 82 --layouts A1,M1,A2p`.
The probing day runs in the standalone:
`python run_case.py --layout A1 --draw 0 --seed 81 --hidden cabinet,0.10,homes --probe` from `topology_study/standalone/`.

1. Identification: [`hidden_instances`](../ptid/runs/main_cases.py#L621) makes the twins (place x share).
   [`Case.hidden_load`](../standalone/topo/runs/main_cases.py#L274) adds the load's flow to the power flow (the PCC meter sees
   it). When the gate opens, the load is leaf n; with_load and place_load give the pool and the
   starts; finish's polish moves it. `one` records `source.path_right` against
   [`Case.source_lines`](../standalone/topo/runs/main_cases.py#L320).
2. The probing day (standalone): [`run`](../standalone/run_case.py#L22) does two things.
   - 6 + 0: [`algorithm1`](../standalone/alg1.py#L41), scored by [`accuracy`](../standalone/cases.py#L53) and
     [`load_accuracy`](../standalone/cases.py#L74).
   - 5 + 1: [`ladder`](../standalone/alg2.py#L63), which calls [`configure`](../standalone/alg2.py#L38) (as probe_settings), then
     [`split_rung`](../standalone/topo/runs/probe_cert.py#L557) (Common 3; [`load_places`](../standalone/topo/runs/probe_cert.py#L181)
     asks about the load's place).
   - Then [`ladder_record`](../standalone/run_case.py#L45) scores the start and the end, and
     [`show`](../standalone/run_case.py#L61) prints 5 + 1 against 6 + 0 and the load's path at the start and the end. Add `--passive 7` for 7 + 1 against 8 + 0.

## E6: less data, more noise, weaker cables

Command: `main_cases.py run --seeds 81 --arms SB,X240 --days 4` (and `--days 3, 6`, `--v-noise`, `--cable-scale`).

1. [`with_settings`](../ptid/runs/main_cases.py#L1207) changes the Case:
   - `hours` = 24 x days: [`Simulator.history`](../standalone/topo/runs/node_study.py#L226) reads that many hours, the same
     hours at any length;
   - `v_noise`: [`Meters.read`](../standalone/topo/runs/node_study.py#L182);
   - the cabinet cables' r: [`Case.network`](../standalone/topo/runs/main_cases.py#L382).
2. Then Common 2 runs for SB and X240, and arm_compare.py reads their results. For the 72-hour A2p and M2p
   cases (74 meters), inspect the residual degrees of freedom in [`saturated_sigma2`](../standalone/topo/method/model.py#L86).
   A nonpositive value prevents a usable variance estimate for this implementation.

## The standalone and its check

- [`main`](../standalone/run_all.py#L59) runs [`run`](../standalone/run_case.py#L22) per case:
  [`algorithm1`](../standalone/alg1.py#L41) uses 8 passive days by default. With --probe, it uses 6 passive days and
  [`ladder`](../standalone/alg2.py#L63) uses 5 passive days and one probing day. [`table`](../standalone/run_all.py#L34) prints the
  pooled MAST accuracy per family ([`pooled`](../standalone/cases.py#L85)) and compares paired cases with equal total days.
- check_equivalence.py defines seven checks. `--quick` selects 1–5; without the study source, 1, 3, 4 and 7 are skipped:
  1. topo/ is ptid/ folded (same code);
  2. names;
  3. alg1.PROPOSED = arm X240, field by field;
  4. alg2.configure = probe_settings;
  5. topo/ imports nothing outside;
  6. [`algorithm1`](../standalone/alg1.py#L41) against a rebuild of the study's path (Common 2) on three small feeders, comparing the tree and passes;
  7. [`fingerprint`](../standalone/alg2_smoke.py#L15) of the standalone and study days with and without an unmetered load, comparing the trees, orders and cost.

# The code, file by file

## standalone/topo/method/sets.py


Trees as sets of leaves. A **support** is a sorted tuple of leaf numbers: the meters are leaves 0 to n-1; when an
unmetered load is modelled it is leaf n. A **line** is a support with 2 to (leaves - 1) leaves: the set of leaves
downstream of one cable. A **tree** is a family of lines in which every two lines are nested or disjoint (laminar).
Every experiment passes trees around in this form.


### Module-level lines ([sets.py:1](../standalone/topo/method/sets.py#L1))


- [sets.py:9](../standalone/topo/method/sets.py#L9) `from itertools import combinations`: only `combinations` is needed (pairs of lines, unions of blocks).

### canonical ([sets.py:12](../standalone/topo/method/sets.py#L12))

The one normal form of a family: each support sorted, duplicates dropped, then ordered by size and content. Two
trees are equal exactly when their canonical forms are equal, so every comparison of trees in the code (did a pass
change the tree? is this rival new?) goes through this function.

- [sets.py:14](../standalone/topo/method/sets.py#L14) `return tuple(sorted({tuple(sorted(int(i) for i in C)) for C in family}, key=lambda C: (len(C), C)))`: the set removes duplicates; `int(i)` turns numpy integers into plain ints so the tuples hash alike.

### basis ([sets.py:17](../standalone/topo/method/sets.py#L17))

The supports every tree has implicitly: each leaf alone and the set of all leaves (the transformer's node). They are
added to every fit (each meter's own branch, and the trunk) but never counted as lines.

- [sets.py:18](../standalone/topo/method/sets.py#L18) `return canonical([*((i,) for i in range(leaves)), tuple(range(leaves))])`: n singletons plus the full set.

### compatible ([sets.py:21](../standalone/topo/method/sets.py#L21))

Two lines can be in one radial tree only if they are nested or disjoint.

- [sets.py:24](../standalone/topo/method/sets.py#L24) `return not a & b or a <= b or b <= a`: disjoint, or one inside the other.

### laminar ([sets.py:27](../standalone/topo/method/sets.py#L27))

The test that a family is a radial network. Since 2026-12-04 every candidate, leader, question and kept tree must
pass it (crossing trees are abandoned).

- [sets.py:34](../standalone/topo/method/sets.py#L34) `return all(compatible(a, b) for a, b in combinations(S, 2))`: every pair of lines compatible.

### is_line ([sets.py:37](../standalone/topo/method/sets.py#L37))


- [sets.py:38](../standalone/topo/method/sets.py#L38) `return 1 < len(C) < leaves`: a single leaf or the whole feeder is not a line (they are in the basis).

### lines_of ([sets.py:41](../standalone/topo/method/sets.py#L41))


- [sets.py:42](../standalone/topo/method/sets.py#L42) `return canonical(C for C in family if is_line(C, leaves))`: the lines of a family, basis removed.

### children ([sets.py:45](../standalone/topo/method/sets.py#L45))

For every node of a tree (each line and the basis), its children: the largest supports strictly inside it. The node
MIQP, line generation and swaps all work on one node and its children.

- [sets.py:47](../standalone/topo/method/sets.py#L47) `nodes = canonical([*family, *basis(leaves)])`: the tree's lines plus the singletons and the root.
- [sets.py:50](../standalone/topo/method/sets.py#L50) `inside = [C for C in nodes if set(C) < set(v)]`: every support strictly inside node v.
- [sets.py:51](../standalone/topo/method/sets.py#L51) `out[v] = canonical(C for C in inside if not any(set(C) < set(D) for D in inside))`: keep the maximal ones: those not inside another support that is inside v. These are v's children.

### unions ([sets.py:55](../standalone/topo/method/sets.py#L55))

The new lines a node can take: any union of 2 to k-1 of its k children (Lemma 2: a new line at a node must be such a
union, else it would cross a line already there).

- [sets.py:58](../standalone/topo/method/sets.py#L58) `return [tuple(sorted(i for b in c for i in b)) for size in range(2, k) for c in combinations(blocks, size)]`: all unions of size 2 to k-1; for k children there are 2^k - k - 2 of them, so wide nodes need the node MIQP instead.

### crossing_map ([sets.py:61](../standalone/topo/method/sets.py#L61))


- [sets.py:64](../standalone/topo/method/sets.py#L64) `return {C: frozenset(D for D in lines if not compatible(C, D)) for C in lines}`: for each line, the lines it crosses; local search uses it to drop the crossing lines when it adds one.

## standalone/topo/method/labels.py


Only one helper is left after the trim: the meter grouping of a line. With the unmetered load as leaf n, the line M
and the line M + {n} group the same meters.


### grouping ([labels.py:12](../standalone/topo/method/labels.py#L12))


- [labels.py:14](../standalone/topo/method/labels.py#L14) `M = tuple(i for i in C if i < n)`: drop the load leaf.
- [labels.py:15](../standalone/topo/method/labels.py#L15) `return M if 1 < len(M) < n else None`: a grouping needs 2 to n-1 meters.

## standalone/topo/method/model.py


The linear model relates active and reactive power at each meter to Y = V0² − V_i², the squared voltage drop
from the transformer to meter i. Each line C upstream of i contributes 2(r_C P_C + x_C Q_C), where P_C and Q_C
sum the downstream flows. Each fitted resistance r_C and reactance x_C lies in [0, 1] pu. The fit removes per-meter
time means and weights shared measurement error. With RSS the transformed residual sum of squares, the tree score is
H = RSS / (2σ²) + βk. Here k counts nontrivial lines and β = p_s ln(N)/2 − λ. The code minimizes crit = 2H / N
with N = hours × meters, so a decision margin of m in H corresponds to 2m/N in crit.


### Module-level lines ([model.py:1](../standalone/topo/method/model.py#L1))


- [model.py:26](../standalone/topo/method/model.py#L26) `BOUND = 1.                    # upper bound of every r_C and x_C (pu: 0.8 ohm at 0.4 kV, 200 kVA); the registered code's 2,`: the upper bound of every fitted r_C and x_C (pu, 0.8 ohm); the fit is a box-constrained least squares.
- [model.py:28](../standalone/topo/method/model.py#L28) `GATE = .01                    # the unmetered power is modelled when |its mean| >= 1% of the metered mean power`: the unmetered load is modelled when its mean is at least 1% of the metered mean power (in size).
- [model.py:29](../standalone/topo/method/model.py#L29) `_ENV = None`: one Gurobi environment per process, made on first use.

### env ([model.py:32](../standalone/topo/method/model.py#L32))


- [model.py:36](../standalone/topo/method/model.py#L36) `_ENV = gp.Env(empty=True)`: a quiet Gurobi environment (no log output), started once; every model in the process uses it.

### balance ([model.py:43](../standalone/topo/method/model.py#L43))

Eq. (2): the power that no meter sees. The PCC (transformer) meter measures the total; subtract each meter's power,
corrected for the losses on the way. What is left (u) is the unmetered load, or noise when there is none.

- [model.py:45](../standalone/topo/method/model.py#L45) `v0 = np.sqrt(V0sq)[:, None]`: the transformer's voltage magnitude per hour.
- [model.py:46](../standalone/topo/method/model.py#L46) `v = np.sqrt(V0sq[:, None]-Y)`: each meter's voltage, from Y = V0^2 - V^2.
- [model.py:47](../standalone/topo/method/model.py#L47) `rise = (v0-v)/v`: the relative drop, used as the loss factor: power drawn at a meter costs (1 + rise) at the transformer.
- [model.py:48](../standalone/topo/method/model.py#L48) `return Ppcc-(P*(1+rise)).sum(1), Qpcc-(Q*(1+rise)).sum(1)`: u = (uP, uQ), one value per hour each.

### load_share ([model.py:51](../standalone/topo/method/model.py#L51))

The gate's statistic: the unmetered mean power as a share of the metered mean power. alg1 models the load when its
size is at least GATE (1%). Negative values (unmetered generation, e.g. PV) are modelled the same way.

- [model.py:56](../standalone/topo/method/model.py#L56) `return float(np.mean(u[0])/np.mean(P.sum(1)))`: mean uP over mean total metered P.

### gls_gamma ([model.py:59](../standalone/topo/method/model.py#L59))

The PCC voltage is measured with an error shared by all meters (every Y_i uses the same V0). The weight gamma of the
whitening S = I - gamma 11'/n removes that shared part from the residuals.

- [model.py:62](../standalone/topo/method/model.py#L62) `rho = float(np.mean(V0sq**2)/np.mean((V0sq[:, None]-Y)**2))`: the ratio of the shared error's size to a meter's own, from V0^4 / V^4 on average.
- [model.py:63](../standalone/topo/method/model.py#L63) `return 1.-1./math.sqrt(1.+n*rho)`: the gamma that whitens the covariance I + rho 11'.

### parameters_per_line ([model.py:66](../standalone/topo/method/model.py#L66))

The measured rule assigns p_s = 2 when most meters show reactive-power variation independent of active power, and 1
otherwise. The standalone default fixes p_s = 2 and bypasses this helper; the study can select the measured rule with `--p-s 0`.

- [model.py:72](../standalone/topo/method/model.py#L72) `coef = float(pd[:, i]@qd[:, i])/max(float(pd[:, i]@pd[:, i]), 1e-300)`: regress meter i's Q on its P.
- [model.py:73](../standalone/topo/method/model.py#L73) `resid = float(np.linalg.norm(qd[:, i]-coef*pd[:, i]))`: what of Q is not a multiple of P.
- [model.py:74](../standalone/topo/method/model.py#L74) `votes += level > 0 and resid > k*math.sqrt(2)*pq_sigma*level`: a vote when that part is beyond twice the meter class error.
- [model.py:75](../standalone/topo/method/model.py#L75) `return 2 if votes > P.shape[1]/2 else 1`: majority vote.

### time_basis ([model.py:78](../standalone/topo/method/model.py#L78))


- [model.py:81](../standalone/topo/method/model.py#L81) `X = np.ones((T, 1)) if u is None else np.column_stack([np.ones(T), *u])`: the time directions to project out: the constant (meter offsets), and with the load also its P and Q profiles.
- [model.py:82](../standalone/topo/method/model.py#L82) `U, s, _ = np.linalg.svd(X/np.linalg.norm(X, axis=0), full_matrices=False)`: an orthonormal basis of them.

### saturated_sigma2 ([model.py:86](../standalone/topo/method/model.py#L86))

The noise variance sigma^2 that divides the RSS. It is estimated from the saturated model: every pair of meters gets
its own free r and x (no tree assumed), so the estimate does not depend on which tree is tried. With the load, its
terms are free as well. This is what makes H comparable across trees.

- [model.py:94](../standalone/topo/method/model.py#L94) `Pp, Qp, Yp = drop(P), drop(Q), drop(Y-gamma*Y.mean(1, keepdims=True))`: remove the time directions; whiten Y.
- [model.py:95](../standalone/topo/method/model.py#L95) `ii, jj = np.triu_indices(n)`: one free coefficient per unordered pair (i, j), i <= j (symmetric: meter i sees flow j through the shared path as meter j sees flow i).
- [model.py:104](../standalone/topo/method/model.py#L104) `theta, _, rank, _ = np.linalg.lstsq(F, Yp.ravel(), rcond=1e-10)`: the saturated least-squares fit.
- [model.py:106](../standalone/topo/method/model.py#L106) `dof = (T-E.shape[1])*(n-int(gamma == 1.))-int(rank)`: degrees of freedom: data points left after projections minus fitted parameters.
- [model.py:107](../standalone/topo/method/model.py#L107) `return sse/dof`: divide by the residual degrees of freedom. This requires dof > 0; the function has no explicit guard for zero. The exact condition depends on rank and the projected directions.

### Model ([model.py:111](../standalone/topo/method/model.py#L111))

The transformed data of one feeder, made once per data set and then shared by every fit.


### Model.__init__ ([model.py:114](../standalone/topo/method/model.py#L114))


- [model.py:122](../standalone/topo/method/model.py#L122) `self.leaves = n if u is None else n+1`: with the load, one more leaf (n), with flow u and no voltage row.
- [model.py:123](../standalone/topo/method/model.py#L123) `self.gamma = gls_gamma(V0sq, Y)`: the whitening weight.
- [model.py:124](../standalone/topo/method/model.py#L124) `self.sigma2 = saturated_sigma2(P, Q, Y, self.gamma, u)`: the noise variance.
- [model.py:125](../standalone/topo/method/model.py#L125) `flows_p = P if u is None else np.column_stack([P, u[0]])`: the load's flow joins the meters' flows as column n.
- [model.py:127](../standalone/topo/method/model.py#L127) `self.Pt, self.Qt = flows_p-flows_p.mean(0), flows_q-flows_q.mean(0)      # offsets removed from the flows`: offsets (time means) removed.
- [model.py:128](../standalone/topo/method/model.py#L128) `Yt = Y-self.gamma*Y.mean(1, keepdims=True)                              # S on the meters, then offsets`: whitening across meters (S).
- [model.py:129](../standalone/topo/method/model.py#L129) `self.Yt = Yt-Yt.mean(0)`: then each meter's offset removed.
- [model.py:130](../standalone/topo/method/model.py#L130) `self.yy = float(np.sum(self.Yt**2))/self.sigma2`: the RSS of the empty model, in sigma^2 units.
- [model.py:133](../standalone/topo/method/model.py#L133) `self.alpha = (self.p_s*math.log(self.N)-2*lam)/self.N`: the price of one line in crit units: BIC's p_s ln N less a structural prior 2 lambda (lambda = 1.96), over N.

### Model.without_load ([model.py:137](../standalone/topo/method/model.py#L137))


- [model.py:142](../standalone/topo/method/model.py#L142) `other.Pt[:, self.n] = 0.`: the same model with the load's flow set to zero: the score of a tree if the load were not there (used for the load's evidence).

### Model.flow ([model.py:146](../standalone/topo/method/model.py#L146))


- [model.py:149](../standalone/topo/method/model.py#L149) `return F[:, list(support)].sum(1)`: the summed (offset-free) flow through a line: the flows of its leaves.

### Model.gram ([model.py:151](../standalone/topo/method/model.py#L151))

The normal equations for a family of supports. Each support C contributes two columns, for r_C and x_C. At (t, i),
the r_C column equals twice C's centered active flow times its whitened membership weight W_Ci; the x_C column uses reactive flow.

- [model.py:160](../standalone/topo/method/model.py#L160) `Z[k, list(C)] = 1.`: the membership matrix: support k holds leaf i.
- [model.py:161](../standalone/topo/method/model.py#L161) `W = Z[:, :self.n]-self.gamma*Z[:, :self.n].mean(1, keepdims=True)`: membership over meters only (the load has no voltage row), whitened by S.
- [model.py:162](../standalone/topo/method/model.py#L162) `A, B = 2*(self.Pt@Z.T), 2*(self.Qt@Z.T)`: twice each support's summed P and Q flow per hour (2 P r + 2 Q x).
- [model.py:164](../standalone/topo/method/model.py#L164) `G = np.block([[(A.T@A)*Wg, (A.T@B)*Wg], [(B.T@A)*Wg, (B.T@B)*Wg]])/self.sigma2`: F'F factorises into a time part and a meter part, so the Gram matrix is cheap even for many supports.
- [model.py:166](../standalone/topo/method/model.py#L166) `b = np.r_[(A*V).sum(0), (B*V).sum(0)]/self.sigma2`: F'Y.

### factor ([model.py:170](../standalone/topo/method/model.py#L170))

Turns the least squares ||F theta - y||^2 into ||A theta - c||^2 + const with a small A (one row per parameter), via
the eigen-decomposition of G. Then the bounded fit works on A, not on the T x n data.

- [model.py:173](../standalone/topo/method/model.py#L173) `keep = w > max(float(w.max()), 0.)*1e-13`: drop numerically null directions.
- [model.py:176](../standalone/topo/method/model.py#L176) `return A, c, yy-float(c@c)`: the constant is the part of y no theta can explain.

### factor_scaled ([model.py:179](../standalone/topo/method/model.py#L179))

factor() after scaling every column to unit norm, so the tree MIQP's coefficients stay within a few orders of
magnitude (Gurobi misjudged feasibility on 47-60 meter feeders without it).

- [model.py:184](../standalone/topo/method/model.py#L184) `d = np.sqrt(np.maximum(np.diag(G), 0.))`: the column norms.
- [model.py:186](../standalone/topo/method/model.py#L186) `inv = np.where(live, 1./np.where(live, d, 1.), 0.)`: zero columns (the load's own branch) stay zero.

### box_ls ([model.py:191](../standalone/topo/method/model.py#L191))

The bounded fit: least squares with 0 <= theta <= BOUND. Most fits are inside the box, so plain least squares is
tried first; otherwise Gurobi solves the QP.

- [model.py:196](../standalone/topo/method/model.py#L196) `theta = np.linalg.lstsq(A, c, rcond=None)[0]`: the unconstrained solution.
- [model.py:199](../standalone/topo/method/model.py#L199) `if theta is not None and theta.min() >= 0. and theta.max() <= ub:`: inside the box: that is the answer.
- [model.py:204](../standalone/topo/method/model.py#L204) `x = m.addMVar(A.shape[1], lb=0., ub=ub)`: otherwise the QP: theta in the box,
- [model.py:207](../standalone/topo/method/model.py#L207) `m.setObjective(res@res)`: minimise the squared residual.

### Fitter ([model.py:212](../standalone/topo/method/model.py#L212))

Bounded fits of any sub-family of a fixed universe of supports, from one Gram matrix. Search code makes one Fitter
per universe and asks it for many trees; each tree's fit is cached.


### Fitter.__init__ ([model.py:215](../standalone/topo/method/model.py#L215))


- [model.py:217](../standalone/topo/method/model.py#L217) `self.extra = extra or {}          # line -> price on top of alpha (crit units), >= 0: the first solve's`: an extra price per line on top of alpha (used by the first solve; empty otherwise).
- [model.py:219](../standalone/topo/method/model.py#L219) `self.supports = canonical([*universe, *self.base])`: the universe plus the basis.
- [model.py:222](../standalone/topo/method/model.py#L222) `self.G, self.b = model.gram(self.supports)`: one Gram matrix for all of them.

### Fitter.rss ([model.py:225](../standalone/topo/method/model.py#L225))


- [model.py:227](../standalone/topo/method/model.py#L227) `family = canonical([*family, *self.base])`: every fit includes the basis (each meter's own branch, the trunk).
- [model.py:230](../standalone/topo/method/model.py#L230) `cols = idx+[k+self.K for k in idx]`: the family's r columns, then its x columns.
- [model.py:231](../standalone/topo/method/model.py#L231) `A, c, const = factor(self.G[np.ix_(cols, cols)], self.b[cols], self.model.yy)`: the sub-problem from the cached Gram matrix.
- [model.py:233](../standalone/topo/method/model.py#L233) `self.cache[family] = (const+float(np.sum((A@theta-c)**2)), theta)`: RSS / sigma^2 and the fitted parameters.

### Fitter.crit ([model.py:236](../standalone/topo/method/model.py#L236))

The score in crit units: RSS / (sigma^2 N) + alpha x (number of lines) + extra prices. H = crit N / 2.

- [model.py:238](../standalone/topo/method/model.py#L238) `lines = sum(1 for C in family if is_line(C, self.model.leaves))`: count only lines (not the basis).

## standalone/topo/method/builders.py


Algorithm 1, line 3: the nine builders. Each builds a hierarchy over the meters from the data by a classical method
(no tree score involved). Their lines are counted: a line that at least 3 of the nine trees hold enters the pool
(alg1.py, line 4). The builders only propose lines; the tree MIQP and the passes decide.


### Module-level lines ([builders.py:1](../standalone/topo/method/builders.py#L1))


- [builders.py:28](../standalone/topo/method/builders.py#L28) `NAMES = ("rnj", "nj", "rg", "volt", "volt_m", "resid", "rrows", "upgma", "ward")`: the nine builders, in the order of their trees.

### builder_trees ([builders.py:31](../standalone/topo/method/builders.py#L31))


- [builders.py:35](../standalone/topo/method/builders.py#L35) `gamma = gls_gamma(V0sq, Y)`: the same whitening weight as the model's.
- [builders.py:36](../standalone/topo/method/builders.py#L36) `drop = d1(u)`: removes the time mean (and with the load, its profiles) from any T x m array.
- [builders.py:38](../standalone/topo/method/builders.py#L38) `R = r_hat(Pm, Ym, gamma)`: R-hat: a symmetric matrix of shared resistances, fitted without tree structure.
- [builders.py:39](../standalone/topo/method/builders.py#L39) `shared, depth = geometry(R)`: shared path lengths between meters and each meter's depth from the root.
- [builders.py:40](../standalone/topo/method/builders.py#L40) `d = np.maximum(depth[:, None]+depth[None, :]-2*shared, 0.)[np.triu_indices(n, 1)]`: path distance between meters i and j: depth_i + depth_j - 2 shared_ij (condensed for SciPy).
- [builders.py:41](../standalone/topo/method/builders.py#L41) `families = dict(rnj=rnj(shared, depth), nj=nj(shared, depth), rg=rg(shared, depth),`: three tree-recovery methods on the path metric, and six hierarchical clusterings: voltage-drop correlation (raw and under M), the correlation of residuals of the star fit (each meter alone), R-hat's rows, average linkage and Ward linkage on the path distance.
- [builders.py:46](../standalone/topo/method/builders.py#L46) `return [lines_of(families[name], n) for name in NAMES]`: each tree's lines, basis removed.

### d1 ([builders.py:49](../standalone/topo/method/builders.py#L49))


- [builders.py:54](../standalone/topo/method/builders.py#L54) `return lambda A: A-A.mean(0)`: without a load: remove each column's time mean.
- [builders.py:59](../standalone/topo/method/builders.py#L59) `return lambda A: (A-A.mean(0))-U@(U.T@(A-A.mean(0)))`: with a load: also project out the load's P and Q profiles, so the meters' data no longer carry the load's pattern.

### r_hat ([builders.py:63](../standalone/topo/method/builders.py#L63))

Eq. (B1). Fit Ym = (Pm R) under S, with R symmetric, nonnegative and diagonally dominant (R_ii - R_ij >= margin): each
meter's own path is longer than any path it shares. A convex QP solved by Gurobi's barrier method.

- [builders.py:71](../standalone/topo/method/builders.py#L71) `F[:, jj, np.arange(k)] = Pm[:, ii]                              # entry (i, j): meter i sees p_j, meter j sees p_i`: the feature for the pair (i, j): meter j's drop sees meter i's flow ...
- [builders.py:72](../standalone/topo/method/builders.py#L72) `F[:, ii, np.arange(k)] = Pm[:, jj]`: ... and meter i's drop sees meter j's flow (symmetry).
- [builders.py:77](../standalone/topo/method/builders.py#L77) `R0[ii, jj] = R0[jj, ii] = np.linalg.lstsq(feature, target, rcond=None)[0]`: the unconstrained fit, used only to set the margin's scale.
- [builders.py:79](../standalone/topo/method/builders.py#L79) `margin = 1e-6*(float(np.median(diagonal[diagonal > 0])) if (diagonal > 0).any() else max(float(R0.max()), 1e-12))`: a tiny margin relative to a typical self-resistance.
- [builders.py:84](../standalone/topo/method/builders.py#L84) `pairs = [(i, j) for i in range(n) for j in range(n) if i != j]           # R_ii - R_ij >= margin`: one constraint R_ii - R_ij >= margin per ordered pair.
- [builders.py:93](../standalone/topo/method/builders.py#L93) `m.setMObjective(.25*(H+H.T), -A.T@b, .5*float(b@b), sense=gp.GRB.MINIMIZE)   # 0.5 ||A v - b||^2`: 0.5 ||A v - b||^2.
- [builders.py:96](../standalone/topo/method/builders.py#L96) `raise RuntimeError(f"R-hat QP ended with status {m.Status}")`: a failed QP stops the run (never silently continues).
- [builders.py:104](../standalone/topo/method/builders.py#L104) `np.fill_diagonal(R, np.maximum(np.diag(R), off.max(1)+margin))`: enforce the diagonal dominance exactly after rounding.

### geometry ([builders.py:108](../standalone/topo/method/builders.py#L108))


- [builders.py:111](../standalone/topo/method/builders.py#L111) `shared = R/max(float(d[d > 0].mean()) if (d > 0).any() else 1., 1e-12)`: normalise R by its mean path distance.
- [builders.py:113](../standalone/topo/method/builders.py#L113) `depth = np.maximum(0., np.diag(shared))`: a meter's depth is its shared path with itself.
- [builders.py:114](../standalone/topo/method/builders.py#L114) `return np.minimum(shared, np.minimum(depth[:, None], depth[None, :])), depth`: a shared path cannot be longer than either meter's depth.

### tree_family ([builders.py:118](../standalone/topo/method/builders.py#L118))

Turns a tree given by weighted edges (root -1, meters 0..n-1, hidden nodes below -1) into supports.

- [builders.py:128](../standalone/topo/method/builders.py#L128) `support = {node} if 0 <= node < n else set()`: the meters below each node, gathered bottom-up.
- [builders.py:132](../standalone/topo/method/builders.py#L132) `if node != -1 and support and (0 <= node < n or 0 <= parent < n or length > threshold):`: keep a subtree when its edge to the parent is longer than the threshold (a zero-length edge is no cable).
- [builders.py:136](../standalone/topo/method/builders.py#L136) `raise RuntimeError("the tree does not reach every meter")`: a broken builder tree stops the run.

### rnj ([builders.py:140](../standalone/topo/method/builders.py#L140))

Recursive neighbour joining: repeatedly join the pair of active nodes with the longest shared path; nodes whose shared
path with the pair is as long join the same group; the new hidden node's shared path to each other node is the median
over its members.

- [builders.py:150](../standalone/topo/method/builders.py#L150) `a, b = max(combinations(active, 2), key=lambda pair: (get(*pair), tuple(-v for v in sorted(pair))))`: the pair with the longest shared path (ties broken by index, deterministic).
- [builders.py:151](../standalone/topo/method/builders.py#L151) `if get(a, b) <= 0.:`: no shared path left: everything remaining hangs from the root.
- [builders.py:156](../standalone/topo/method/builders.py#L156) `group = [a, b]+[x for x in active if x not in (a, b) and top-min(get(a, x), get(b, x)) <= 0.]`: the others that share the whole path.
- [builders.py:161](../standalone/topo/method/builders.py#L161) `values[key(hidden, x)] = float(np.clip(np.median([get(g, x) for g in group]), 0., min(top, depths[x])))`: the new node's shared path to x.

### nj ([builders.py:168](../standalone/topo/method/builders.py#L168))

Classical neighbour joining (Saitou-Nei Q criterion) on the path distances, with the PCC as an observed leaf (-1),
so the tree is rooted at the transformer.

- [builders.py:175](../standalone/topo/method/builders.py#L175) `D[0, 1:] = D[1:, 0] = depth`: the PCC's distance to each meter is its depth.
- [builders.py:182](../standalone/topo/method/builders.py#L182) `a, b = min(combinations(active, 2), key=lambda p: ((count-2)*dist(*p)-total[p[0]]-total[p[1]], key(*p)))`: the Q criterion picks the pair to join.
- [builders.py:184](../standalone/topo/method/builders.py#L184) `limb = .5*gap+(total[a]-total[b])/(2*(count-2))`: the branch lengths from the new node to a and b.
- [builders.py:188](../standalone/topo/method/builders.py#L188) `values[key(hidden, x)] = .5*(dist(a, x)+dist(b, x)-gap)`: distance from the new node to the others.

### rg ([builders.py:194](../standalone/topo/method/builders.py#L194))

Recursive grouping (Choi et al., 2011) on the path metric with the PCC observed: finds parent and sibling relations
from distance differences, groups related nodes, adds hidden parents where no observed parent fits, and repeats.

- [builders.py:217](../standalone/topo/method/builders.py#L217) `phi = D[:, None, :]-D[None, :, :]                           # phi[a, b, k] = d(a, k) - d(b, k)`: phi[a, b, k] = d(a, k) - d(b, k).
- [builders.py:222](../standalone/topo/method/builders.py#L222) `spread = np.nanmax(phi, axis=2)-np.nanmin(phi, axis=2)`: a and b are siblings when phi is constant over k.
- [builders.py:223](../standalone/topo/method/builders.py#L223) `is_parent = np.nanmax(np.abs(phi-D[:, :, None]), axis=2) <= eps   # [a, b]: b is the parent of leaf a`: b is a's parent when phi_abk = d_ab for all k.
- [builders.py:226](../standalone/topo/method/builders.py#L226) `if not related.any():`: nothing related: group the most sibling-like pair so the loop always progresses.
- [builders.py:237](../standalone/topo/method/builders.py#L237) `root[find(a)] = find(b)`: union-find: related nodes form families.
- [builders.py:246](../standalone/topo/method/builders.py#L246) `parent = next((p for p in members if all(is_parent[i, p] for i in members if i != p)), None)`: an observed parent of the whole family, if any.
- [builders.py:258](../standalone/topo/method/builders.py#L258) `limbs.append(.5*(D[i, j]+(float(np.mean(D[i, ks]-D[j, ks])) if ks else 0.)))`: else a new hidden parent: each member's limb length estimated from the distances.
- [builders.py:272](../standalone/topo/method/builders.py#L272) `setd(h, x, max(0., float(value)))`: distances from the new hidden node to the other active nodes.

### corr_distance ([builders.py:280](../standalone/topo/method/builders.py#L280))


- [builders.py:286](../standalone/topo/method/builders.py#L286) `C[np.ix_(ok, ok)] = np.corrcoef(M[:, ok], rowvar=False)`: correlation between meters' columns (constant columns get 0).
- [builders.py:288](../standalone/topo/method/builders.py#L288) `return np.clip(1.-C, 0., 2.)[np.triu_indices(M.shape[1], 1)]`: distance 1 - correlation, condensed.

### hierarchy ([builders.py:291](../standalone/topo/method/builders.py#L291))


- [builders.py:293](../standalone/topo/method/builders.py#L293) `Z = linkage(np.clip(np.nan_to_num(dist, nan=1.), 0., None), method=method)`: SciPy's agglomerative clustering.
- [builders.py:298](../standalone/topo/method/builders.py#L298) `if 1 < len(merged) < n:`: every cluster formed along the way is a candidate line.

### star_residual ([builders.py:303](../standalone/topo/method/builders.py#L303))

The residual of the simplest model (each meter's own branch and the trunk), whose correlations hint at shared
cables: two meters behind one cable share the part the star model misses.

- [builders.py:313](../standalone/topo/method/builders.py#L313) `return (Ym.ravel()-F@box_ls(F, Ym.ravel())).reshape(T, n)`: the bounded fit and its residual per meter.

## standalone/topo/method/miqp.py


The tree MIQP (eq. 9): the best tree whose lines are taken from a given pool. One binary b_C per pool line; the
line's r and x are free only when b_C = 1; crossing lines exclude each other; the objective is crit. Algorithm 1
calls it for the first tree (900 s), in each pass's selection (60 s) and, with a cutoff, in certificates.


### scaled_factor ([miqp.py:26](../standalone/topo/method/miqp.py#L26))


- [miqp.py:28](../standalone/topo/method/miqp.py#L28) `return factor_scaled(*model.gram(supports), model.yy)`: the fit's normal equations in scaled coefficients.

### response_bounds ([miqp.py:31](../standalone/topo/method/miqp.py#L31))

Optional tightening: for a target score level, the largest possible path sum of r (and of x) at each meter among all
fits scoring under that level. Adding these as constraints shrinks the relaxation without cutting off any tree that
scores under the level.

- [miqp.py:40](../standalone/topo/method/miqp.py#L40) `rhs = model.N*level-const`: the residual budget a tree under the level can have.
- [miqp.py:42](../standalone/topo/method/miqp.py#L42) `if rhs < -roundoff:`: no fit can reach the level: return None (the level is infeasible).
- [miqp.py:55](../standalone/topo/method/miqp.py#L55) `m.addConstr(res@res <= rhs)`: the convex constraint: residual within budget (binaries dropped).
- [miqp.py:63](../standalone/topo/method/miqp.py#L63) `m.setObjective(gp.quicksum(inv[k]*phi[k] for k in ks), gp.GRB.MAXIMIZE)`: maximise meter i's path sum.
- [miqp.py:74](../standalone/topo/method/miqp.py#L74) `out[block, i] = min(out[block, i], 1.05*upper+1e-9)`: the dual bound with a 5% safety margin.

### _pool_claim ([miqp.py:78](../standalone/topo/method/miqp.py#L78))

Turns the solver's status and bound into a claim that is safe to use: a bound that contradicts a tree known to be
feasible marks the solve as numerically failed (its claims are dropped) instead of trusting a false optimum.

- [miqp.py:90](../standalone/topo/method/miqp.py#L90) `bound_conflict = raw_bound is not None and known_in_scope and raw_bound > known+1e-5*(1.+abs(known))`: a lower bound above a known feasible score is impossible.
- [miqp.py:92](../standalone/topo/method/miqp.py#L92) `return gp.GRB.NUMERIC, None, False`: so the result is reported as NUMERIC with no bound.
- [miqp.py:101](../standalone/topo/method/miqp.py#L101) `excluded = cutoff_limit is not None and bound is not None and bound >= cutoff_limit`: a proof that no tree in the pool scores below the cutoff (used by certificates).

### tree_miqp ([miqp.py:105](../standalone/topo/method/miqp.py#L105))


- [miqp.py:121](../standalone/topo/method/miqp.py#L121) `lines = list(lines_of(pool, leaves))`: the candidate lines (one binary each).
- [miqp.py:126](../standalone/topo/method/miqp.py#L126) `A, c, const, d = scaled_factor(model, supports)`: the RSS as ||A phi - c||^2 + const over all candidate columns.
- [miqp.py:133](../standalone/topo/method/miqp.py#L133) `chosen = set(lines_of(warm, leaves)) & set(lines)`: a warm start: the given tree's lines that are in the pool, with their fitted parameters; its score also becomes a known feasible value for _pool_claim.
- [miqp.py:143](../standalone/topo/method/miqp.py#L143) `sums = response_bounds(model, supports, A, c, const, d, level, .25*seconds)`: the optional per-meter bounds (at most a quarter of the time).
- [miqp.py:165](../standalone/topo/method/miqp.py#L165) `m.addConstr(phi[pos[C]] <= ub[pos[C]]*v)`: a line has a resistance only when chosen (big-M with the box bound).
- [miqp.py:169](../standalone/topo/method/miqp.py#L169) `m.addConstr(on[C]+on[D] <= 1)`: crossing lines exclude each other, so every solution is a laminar tree.
- [miqp.py:173](../standalone/topo/method/miqp.py#L173) `m.addConstr(gp.quicksum(inside) <= len(W)-2)`: the count cut: a node with |W| leaves holds at most |W| - 2 lines inside it (valid for trees; tightens the relaxation).
- [miqp.py:175](../standalone/topo/method/miqp.py#L175) `m.addConstr(gp.quicksum(on[C] for C in group if C in on) >= 1)`: required groups (anchors): at least one of the given lines must be chosen.
- [miqp.py:185](../standalone/topo/method/miqp.py#L185) `m.setObjective((res@res+const)/model.N+gp.quicksum((model.alpha+extra.get(C, 0.))*v for C, v in on.items()))`: crit: RSS / N plus the price of each chosen line.
- [miqp.py:194](../standalone/topo/method/miqp.py#L194) `found, status = m.SolCount > 0, int(m.Status)`: a time-limited solve may stop with a good tree and an open gap.
- [miqp.py:201](../standalone/topo/method/miqp.py#L201) `status, bound, excluded = _pool_claim(status, bound, known, protected, cutoff_limit)`: only safe claims leave.
- [miqp.py:204](../standalone/topo/method/miqp.py#L204) `family=canonical([*basis(leaves), *(C for C in lines if on[C].X > .5)]) if found else None,`: the chosen tree.

## standalone/topo/method/search.py


Local search and node pricing. Line generation (Algorithm 1, lines 9-10) asks at every node for the best new line, a
union of 2 to c-1 of its c children: enumerated when c <= K = 9, solved by the node MIQP when the node is wider.
Swaps (line 12) replace a line by the best other union at its own node. **E2 hooks:** arm XG sets `wide_greedy`
(a greedy union in place of the node MIQP); SB sets `wide_node_miqp=False` (wide nodes skipped); X0 sets
`node_gamma=0` (no wide-node price); X240 gives the node MIQP 240 s (S: 60 s, XC: 3600 s).


### Module-level lines ([search.py:1](../standalone/topo/method/search.py#L1))


- [search.py:21](../standalone/topo/method/search.py#L21) `PRICING_TOL = 1e-7     # absolute improvement in crit; H improves by N/2 times this amount`: a line must improve crit by more than this to count (H by N/2 times it).
- [search.py:22](../standalone/topo/method/search.py#L22) `THREADS = 1            # Gurobi threads per node MIQP (identify and main_cases.one set it from Settings.node_threads)`: one Gurobi thread per node MIQP, so evaluations run side by side.
- [search.py:23](../standalone/topo/method/search.py#L23) `SOLVES = []            # every node MIQP of this process: (children, seconds, status, relative gap), for the rows;`: every node MIQP's (children, seconds, status, gap), logged into the rows (E3: do they converge?).

### _record ([search.py:28](../standalone/topo/method/search.py#L28))


- [search.py:36](../standalone/topo/method/search.py#L36) `SOLVES.append((c, round(float(m.Runtime), 1), int(m.Status), None if gap is None else round(gap, 6)))`: status 2 is optimal within the configured solver tolerances for this node; status 9 indicates a time limit.

### _params ([search.py:39](../standalone/topo/method/search.py#L39))


- [search.py:41](../standalone/topo/method/search.py#L41) `for key, value in dict(Threads=THREADS, TimeLimit=max(.01, seconds), MIPGap=1e-4, Seed=seed).items():`: the node MIQP's limit, relative gap 1e-4 and a fixed seed (reproducible when solves finish).

### local_search ([search.py:48](../standalone/topo/method/search.py#L48))

Best-improvement search over trees built from a fixed set of lines (Algorithm 1, line 5). A move removes one line,
or adds one and removes the lines it crosses (so the tree stays laminar).

- [search.py:54](../standalone/topo/method/search.py#L54) `S = frozenset(C for C in start if C in crosses)`: start from the given tree's lines that are in the pool.
- [search.py:59](../standalone/topo/method/search.py#L59) `T = S-{C} if C in S else (S-crosses[C]) | {C}`: the move for line C.
- [search.py:62](../standalone/topo/method/search.py#L62) `if value < move_value:`: keep the best move of this sweep.
- [search.py:66](../standalone/topo/method/search.py#L66) `if move is None:`: no move lowers the score: converged.

### columns ([search.py:72](../standalone/topo/method/search.py#L72))


- [search.py:81](../standalone/topo/method/search.py#L81) `return np.column_stack(cols["p"]+cols["q"])/np.sqrt(model.sigma2)`: explicit data columns of supports (whitened, divided by sigma), for the node MIQP's own least squares.

### node_miqp ([search.py:84](../standalone/topo/method/search.py#L84))

Eq. (10) at one node: the best union of 2 to c-1 children as a new line, with every coefficient of the tree
refitted. Binary z_a says child a is in the new line. The new line's r enters the drops through products r z_a z_b
(meter rows of child a see the flow of child b), linearised by McCormick inequalities, so it is an exact MIQP.

- [search.py:99](../standalone/topo/method/search.py#L99) `pairs = [(a, b) for a in range(c) for b in range(a, c)]`: one product column per pair of children (a <= b).
- [search.py:105](../standalone/topo/method/search.py#L105) `X[:, meters[a]] += 2*model.flow(kids[b], which)[:, None]          # 2 P r, 2 Q x (as Model.gram)`: the column of u_ab: child a's meters see child b's flow (and child b's meters see child a's, below).
- [search.py:110](../standalone/topo/method/search.py#L110) `F = np.column_stack([columns(model, family), *new["p"], *new["q"]])`: the tree's columns plus the product columns.
- [search.py:121](../standalone/topo/method/search.py#L121) `m.addConstr(z.sum() >= 2)`: the new line joins at least 2 children ...
- [search.py:122](../standalone/topo/method/search.py#L122) `m.addConstr(z.sum() <= c-1)`: ... and not all of them (that would be the node itself).
- [search.py:125](../standalone/topo/method/search.py#L125) `m.addConstr(gp.quicksum(1-z[a] for a in E)+gp.quicksum(z[a] for a in range(c) if a not in E) >= 1)`: a no-good cut per excluded union (the certificate's flip test excludes the line under test).
- [search.py:127](../standalone/topo/method/search.py#L127) `z.Start = np.array([1. if a in set(start) else 0. for a in range(c)])`: a warm start from a candidate union; which incumbent is found can depend on the start under a time limit.
- [search.py:130](../standalone/topo/method/search.py#L130) `m.addConstr(w[k] <= s*coef)`: McCormick: w = r z_a z_b is at most r,
- [search.py:136](../standalone/topo/method/search.py#L136) `m.addConstr(w[k] >= s*coef-s*BOUND*(2-z[a]-z[b]))`: and at least r when both children are in (exact at binary z).
- [search.py:140](../standalone/topo/method/search.py#L140) `m.setObjective((res@res+const)/model.N+model.alpha*(lines+1))`: crit with one more line.
- [search.py:146](../standalone/topo/method/search.py#L146) `line = tuple(sorted(i for a in range(c) if z.X[a] > .5 for i in kids[a]))`: the union found (its leaves).
- [search.py:153](../standalone/topo/method/search.py#L153) `raw_bound = float(m.ObjBound)`: with return_bound, the proved lower bound (used to rule a node out).

### node_miqp_multi ([search.py:161](../standalone/topo/method/search.py#L161))

Up to two new sibling lines at one node in one solve (lines that pay only together). Kept by the trim because
`best_addition` can call it, but the proposed settings never do (`node_pairs` is off); it was the candidate SP.

- [search.py:202](../standalone/topo/method/search.py#L202) `m.addConstr(z[:, a].sum() <= 1)                                  # disjoint lines`: the new lines are disjoint.
- [search.py:209](../standalone/topo/method/search.py#L209) `m.addConstr(used[l] <= used[l-1])`: symmetry breaking: line 2 only if line 1.
- [search.py:233](../standalone/topo/method/search.py#L233) `m.setObjective((res@res+const)/model.N+model.alpha*(old+used.sum())+extra*used.sum())`: each used line pays its price.

### node_price ([search.py:253](../standalone/topo/method/search.py#L253))

The extra price of a line found at a wide node (c > K children): gamma ln(2^c - c - 2) in H units (extended BIC),
because the node MIQP chose it among that many unions. gamma = 0.5 in the proposed settings; arm X0 sets 0.

- [search.py:259](../standalone/topo/method/search.py#L259) `return gamma*math.log(2**c-c-2)/(model.N/2)`: converted to crit units.

### greedy_union ([search.py:262](../standalone/topo/method/search.py#L262))

A greedy union search at a wide node: the best pair, then one-child additions or removals while they help. In the
proposed method it is only the node MIQP's warm start (`node_warm`); arm XG uses it in place of the node MIQP (a
labelled ablation). It gives no bound.

- [search.py:281](../standalone/topo/method/search.py#L281) `S, value = best_of([frozenset(start)]) if start else best_of([frozenset(p) for p in combinations(range(d), 2)])`: start from the best pair (or the given union).
- [search.py:283](../standalone/topo/method/search.py#L283) `T, v = best_of([S ^ {a} for a in range(d)])`: every one-child change.
- [search.py:284](../standalone/topo/method/search.py#L284) `if T is None or v >= value-PRICING_TOL:`: stop when none improves.

### best_addition ([search.py:290](../standalone/topo/method/search.py#L290))

At each node with at least three children, scan for a profitable new line. The function returns the best addition found
and tracks any wide nodes whose time-limited solves leave a better line possible.

- [search.py:305](../standalone/topo/method/search.py#L305) `current = Fitter(model, family).crit(tree)`: the tree's score.
- [search.py:309](../standalone/topo/method/search.py#L309) `for node, kids in children(family, leaves).items():`: every node of the tree.
- [search.py:314](../standalone/topo/method/search.py#L314) `extra = node_price(model, len(kids), node_gamma) if len(kids) > max_children else 0.`: the wide-node price only at nodes wider than K.
- [search.py:315](../standalone/topo/method/search.py#L315) `if len(kids) > max_children and wide_greedy:       # the greedy baseline: no bound, never proved`: arm XG: the greedy union, never proved.
- [search.py:329](../standalone/topo/method/search.py#L329) `if not wide_node_miqp:`: arm SB: a wide node is skipped (left unproved).
- [search.py:335](../standalone/topo/method/search.py#L335) `if node_warm:`: the proposed method: the greedy union is the node MIQP's start ...
- [search.py:338](../standalone/topo/method/search.py#L338) `line, _, status, bound = node_miqp(model, tree, kids, node_seconds, return_bound=True, start=start)`: ... and the node MIQP gives the line and a bound (240 s in X240).
- [search.py:345](../standalone/topo/method/search.py#L345) `upper = min(upper, value)`: the line found gives an upper bound; it improves when it pays its price plus the wide-node price (`current-value-extra > PRICING_TOL`).
- [search.py:358](../standalone/topo/method/search.py#L358) `if bound is not None and bound > upper+PRICING_TOL:`: a bound above a feasible value is a numerical failure.
- [search.py:362](../standalone/topo/method/search.py#L362) `ruled_out = bound is not None and bound >= current-extra-PRICING_TOL and not improves`: the node is proved to have no paying line.
- [search.py:368](../standalone/topo/method/search.py#L368) `new = [U for U in unions(kids) if U not in set(family)]`: a narrow node: every union is fitted (in chunks of 200, one Fitter each).
- [search.py:377](../standalone/topo/method/search.py#L377) `info.update(gain=gain, pair=pair, certified=best is None and info["unproved"] == 0)`: certified when nothing pays and every node was settled.

### node_swap ([search.py:381](../standalone/topo/method/search.py#L381))

One sweep of swaps (Algorithm 1, line 12): each line, largest first, leaves the tree and the best union of its
parent's children takes its place if that lowers crit. The number of lines stays, so no price changes. Pricing only
adds lines; without swaps a line one lateral too wide or narrow would stay. **E2:** arm XW turns swaps off.

- [search.py:400](../standalone/topo/method/search.py#L400) `parent = min((v for v in family if set(L) < set(v)), key=len)`: L's parent node in the tree without L.
- [search.py:401](../standalone/topo/method/search.py#L401) `kids = children(family, leaves)[parent]`: the parent's children (L's children among them).
- [search.py:412](../standalone/topo/method/search.py#L412) `line, _, _ = node_miqp(model, rest, kids, node_seconds, start=start)`: a wide parent: the node MIQP, started at L.
- [search.py:417](../standalone/topo/method/search.py#L417) `candidates, by = unions(kids), "enumeration"`: a narrow parent: every union.
- [search.py:424](../standalone/topo/method/search.py#L424) `if v < value-PRICING_TOL:`: the best replacement that lowers crit.
- [search.py:428](../standalone/topo/method/search.py#L428) `info["swaps"].append(dict(old=list(L), new=list(best), gain=current-value, children=len(kids), by=by))`: logged.

## standalone/topo/method/identify.py


The study's Algorithm 1 module (in topo/, trimmed and folded to the revised Algorithm 1). `alg1.py` writes the same
steps out line by line and calls `solve`, `price`, `swaps`, `with_load`, `place_load` and `evidence` from here;
`identify` itself is what check 6 compares `alg1.py` with. The module docstring is the study's and still names files
the trim left out (anchored.py).


### Module-level lines ([identify.py:1](../standalone/topo/method/identify.py#L1))


- [identify.py:21](../standalone/topo/method/identify.py#L21) `os.environ.setdefault(_v, "1")`: one BLAS thread per process, so parallel workers do not compete.

### Settings ([identify.py:40](../standalone/topo/method/identify.py#L40))

Algorithm 1's settings. The proposed values (arm X240, `alg1.PROPOSED`) differ from these defaults:
`first_votes=3, first_seconds=900, rounds=8, until_stable=True, select_loop=True, labels=False, evidence=False,
node_gamma=0.5, node_swap=True, node_warm=True, node_seconds=240, short_seconds=long_seconds=60, flip_seconds=30,
start_seconds=5`. E2's ablations change one field each (main_cases.arm_settings): XG `wide_node_greedy=True`, X1
`first_votes=1`, XN `select=False`, XW `node_swap=False`, XE `end_steps=False`, XD `decided_step=False`, X0
`node_gamma=0`; SB `wide_node_miqp=False`. make_topo.py folds the on/off fields into the code, so topo/ has only the
proposed branches.

- [identify.py:44](../standalone/topo/method/identify.py#L44) `m: float = 4.6               # margin for labels and anchors in score units`: ordinary line and rival decision margin in H units. The unmetered load's place uses m + ln 50.
- [identify.py:45](../standalone/topo/method/identify.py#L45) `K: int = 9                   # nodes with at most K units (children in pricing) are searched by all their unions;`: nodes with at most 9 children are enumerated; wider ones go to the node MIQP.
- [identify.py:48](../standalone/topo/method/identify.py#L48) `large_n: int = 35            # beyond this many meters the time limits are doubled`: the size above which `long_seconds` applies (both are 60 s in the proposed settings).
- [identify.py:55](../standalone/topo/method/identify.py#L55) `repairs: int = 10            # lines added by pricing per round`: at most 10 lines added per pass by line generation.
- [identify.py:67](../standalone/topo/method/identify.py#L67) `swap_passes: int = 3         # swap passes per round at most (each pass visits every line once)`: at most 3 swap sweeps per pass.

### with_load ([identify.py:116](../standalone/topo/method/identify.py#L116))

With the load modelled, every meter grouping enters the pool twice (with and without the load, leaf n), plus the load
beside each meter and the all-meters line (the load at the PCC).

- [identify.py:121](../standalone/topo/method/identify.py#L121) `out += [tuple(M), (*M, n)]`: the grouping without and with the load.
- [identify.py:122](../standalone/topo/method/identify.py#L122) `out += [(i, n) for i in range(n)]`: the load sharing a service cable with meter i.

### load_options ([identify.py:126](../standalone/topo/method/identify.py#L126))


- [identify.py:131](../standalone/topo/method/identify.py#L131) `options.append((D, lines_of([(*C, n) if D is not None and set(D) <= set(C) else C for C in meter_tree], n+1)))`: the load under line D: it joins D and every line above D.
- [identify.py:132](../standalone/topo/method/identify.py#L132) `options.append(("pcc", lines_of([*meter_tree, tuple(range(n))], n+1)))`: the load at the PCC (beside the trunk).

### place_load ([identify.py:136](../standalone/topo/method/identify.py#L136))


- [identify.py:140](../standalone/topo/method/identify.py#L140) `return min(((o, fit.crit(o)) for _, o in options), key=lambda x: x[1])`: the best place by score.

### solve ([identify.py:144](../standalone/topo/method/identify.py#L144))

Algorithm 1, lines 5-6 (and every selection): local search from the empty tree and each start (5 s each), the best
start searched to convergence, then the tree MIQP warm-started from it and tightened at its score; the better tree is
kept. The MIQP's claims are checked against the local search.

- [identify.py:155](../standalone/topo/method/identify.py#L155) `per = st.start_seconds*(1 if model.n <= st.large_n else 2)`: the first sweep per start: 5 s (10 s above 35 meters).
- [identify.py:158](../standalone/topo/method/identify.py#L158) `chosen, value = local_search(fitter, crosses, min(tried, key=lambda x: x[1])[0], math.inf, require)`: the best start, searched until no move helps.
- [identify.py:160](../standalone/topo/method/identify.py#L160) `r = tree_miqp(model, lines, seconds, require=require, seed=st.seed, warm=chosen, known=value,`: the tree MIQP (900 s for the first tree, 60 s in a selection), started at the converged tree.
- [identify.py:168](../standalone/topo/method/identify.py#L168) `if found_value < value:`: the MIQP found a better tree: search it to convergence too.
- [identify.py:171](../standalone/topo/method/identify.py#L171) `status, bound = gp.GRB.NUMERIC, None       # the claimed optimum is improved by one move`: an "optimum" that one move improves is a solver failure.
- [identify.py:178](../standalone/topo/method/identify.py#L178) `closed = status in (gp.GRB.OPTIMAL, gp.GRB.TIME_LIMIT) and bound is not None and value-bound <= tolerance`: the feasible tree and lower bound meet the explicit tolerance for this candidate pool.

### price ([identify.py:186](../standalone/topo/method/identify.py#L186))

Algorithm 1, lines 9-11: line generation (add the best paying line, scan again, up to 10 lines), then the selection:
the tree MIQP over the pass's starting lines and the added ones, which may drop old lines that no longer pay beside
the new ones. **E2:** arm XN (`select=False`) skips the selection; in topo/ it is folded on.

- [identify.py:192](../standalone/topo/method/identify.py#L192) `scan = lambda T: best_addition(model, T, st.K, st.node_seconds, wide_node_miqp=st.wide_node_miqp,`: one scan with the settings' limits and switches.
- [identify.py:197](../standalone/topo/method/identify.py#L197) `while best is not None and len(added) < st.repairs:`: add lines while one pays (at most 10).
- [identify.py:205](../standalone/topo/method/identify.py#L205) `again, re_solve = solve(model, [*universe, *tree], [frozenset(tree)], seconds, st, require)`: the selection.
- [identify.py:208](../standalone/topo/method/identify.py#L208) `if fit.crit(again) < fit.crit(tree)-1e-12:`: keep the selection's tree only if it scores better.

### swaps ([identify.py:215](../standalone/topo/method/identify.py#L215))


- [identify.py:220](../standalone/topo/method/identify.py#L220) `for passes in range(1, st.swap_passes+1):`: up to 3 sweeps of node_swap, until a sweep swaps nothing.

### evidence ([identify.py:230](../standalone/topo/method/identify.py#L230))

The load's evidence (eq. 12) compares scores in the supplied candidate pools with the load enabled and disabled.
The two solver bounds, when available, bound this restricted comparison. alg1.py reports it when the load is
modelled. X240's study path disables this diagnostic; the standalone computes it with two additional solves.

- [identify.py:236](../standalone/topo/method/identify.py#L236) `off = model.without_load()`: the same data and sigma^2 with u = 0.
- [identify.py:239](../standalone/topo/method/identify.py#L239) `tree0, info0 = solve(off, meter_pool, [frozenset(meter_tree)], seconds, st)`: the no-load pool solve with the meter-only tree as a start.
- [identify.py:240](../standalone/topo/method/identify.py#L240) `_, info1 = solve(model, pool, [frozenset(tree)], seconds, st)`: the corresponding load-enabled pool solve.
- [identify.py:244](../standalone/topo/method/identify.py#L244) `return dict(estimate=half*(U0-U1), lower=None if L0 is None else half*(L0-U1),`: D in H units, with its bounds.

### identify ([identify.py:250](../standalone/topo/method/identify.py#L250))

The study's Algorithm 1 in one function (what main_cases.one runs for every arm of E1, E2, E3, E6). `alg1.py` is the
same steps written out; check 6 runs both and compares the trees.

- [identify.py:267](../standalone/topo/method/identify.py#L267) `if Ppcc is not None:                                                     # line 1: the gate`: with the PCC power, the balance and the gate.
- [identify.py:273](../standalone/topo/method/identify.py#L273) `model = Model(P, Q, Y, V0sq, u, st.lam, p_s=st.p_s)                     # line 2`: the model.
- [identify.py:279](../standalone/topo/method/identify.py#L279) `trees = builder_trees(P, Q, Y, V0sq, u)                                  # line 3`: the nine builder trees.
- [identify.py:282](../standalone/topo/method/identify.py#L282) `votes = Counter(C for t in trees for C in set(canonical(t)))`: line 4: each grouping's votes.
- [identify.py:283](../standalone/topo/method/identify.py#L283) `groupings = canonical(C for C in groupings if votes[C] >= st.first_votes)`: the pool: 3 votes or more (arm X1: 1 vote).
- [identify.py:286](../standalone/topo/method/identify.py#L286) `starts = [frozenset(place_load(model, t)[0]) for t in trees]`: with the load, each builder tree with the load at its best place.
- [identify.py:292](../standalone/topo/method/identify.py#L292) `tree, first = solve(model, pool, list(dict.fromkeys(starts)), st.first_seconds or seconds, st)   # lines 5-6`: the first tree (900 s).
- [identify.py:296](../standalone/topo/method/identify.py#L296) `tree, pool, rounds, stop = passes(model, tree, pool, st, say)            # lines 7-14`: the passes.
- [identify.py:304](../standalone/topo/method/identify.py#L304) `out["path"] = [list(tuple(i for i in C if i < n)) for C in sorted(tree, key=len, reverse=True) if n in C]`: with the load: the lines that hold it (its path to the transformer).

### passes ([identify.py:310](../standalone/topo/method/identify.py#L310))

Algorithm 1, lines 7-13: at most 8 passes of line generation + selection, then swaps; the first pass that leaves the
tree unchanged ends them.

- [identify.py:321](../standalone/topo/method/identify.py#L321) `tree, pinfo = price(model, tree, start_lines, [], seconds, st)       # generation, then the selection`: the selection's universe is the pass's starting lines (not the whole pool).
- [identify.py:326](../standalone/topo/method/identify.py#L326) `tree, record["swap"] = swaps(model, tree, [], st)`: the swaps.
- [identify.py:338](../standalone/topo/method/identify.py#L338) `if set(canonical(tree)) == round_start:`: unchanged: stable, stop.

### place_costs ([identify.py:345](../standalone/topo/method/identify.py#L345))


- [identify.py:350](../standalone/topo/method/identify.py#L350) `return [(model.N/2*(c-costs[0][0]), D, o) for c, D, o in costs]`: every place of the load with its gap to the best, in H units.

## standalone/topo/runs/node_study.py


The simulated world shared by every experiment: a feeder (its network, its customers' loads, its meters' errors), the
simulator that turns a feeder into hourly readings, and small helpers (the model of a data set, the score H, the
node flip tests). The main cases (main_cases.Case) reuse the Simulator with their own network and real load profiles.
Everything is deterministic in the feeder's seed, and each hour's meter noise has its own random stream, so two runs
that differ only in the probing orders see the same noise (paired comparisons).


### Module-level lines ([node_study.py:1](../standalone/topo/runs/node_study.py#L1))


- [node_study.py:30](../standalone/topo/runs/node_study.py#L30) `SEED = 20261128            # study key; every random stream starts from it`: the study's master seed.
- [node_study.py:31](../standalone/topo/runs/node_study.py#L31) `BASE_KV, BASE_MVA = .4, .2`: per-unit bases: 0.4 kV, 0.2 MVA.
- [node_study.py:32](../standalone/topo/runs/node_study.py#L32) `BASE_KW = BASE_MVA*1000.`: 200 kW per pu: orders are logged in kW (pu x BASE_KW).
- [node_study.py:34](../standalone/topo/runs/node_study.py#L34) `M = 4.6                    # margin of decisions, score units (as in Algorithm 1)`: the margin m.

### Feeder ([node_study.py:37](../standalone/topo/runs/node_study.py#L37))

The 12-meter check feeder of the standalone (alg2_smoke) and the development feeders: one wide junction feeding
`blocks` laterals of `per` meters, an optional hidden shared segment and optional root lines (cabinets).


### Feeder.n ([node_study.py:50](../standalone/topo/runs/node_study.py#L50))


- [node_study.py:52](../standalone/topo/runs/node_study.py#L52) `return self.blocks*self.per`: the number of meters.

### Feeder.name ([node_study.py:54](../standalone/topo/runs/node_study.py#L54))


- [node_study.py:57](../standalone/topo/runs/node_study.py#L57) `out = (f"d{self.blocks}_p{self.per}_r{self.r_shared:g}_e{self.excitation:g}_h{self.hours}_s{self.seed}"`: a name that encodes every parameter, used as the row key.

### LoadFeeder ([node_study.py:66](../standalone/topo/runs/node_study.py#L66))

A Feeder with one unmetered load at a lateral's bus (or at the LV board): the check feeder of the load path.


### LoadFeeder.name ([node_study.py:75](../standalone/topo/runs/node_study.py#L75))


- [node_study.py:77](../standalone/topo/runs/node_study.py#L77) `return super().name+(f"_L{self.hidden[0]}x{round(100*self.hidden[1])}" if self.hidden else "")`: the load's block and share in the name.

### LoadFeeder.hidden_load ([node_study.py:79](../standalone/topo/runs/node_study.py#L79))


- [node_study.py:84](../standalone/topo/runs/node_study.py#L84) `x = (1.+.8*np.sin(2*np.pi*(t/96-.55)))*np.clip(1+.04*rng.normal(size=t.size), .5, 1.5)`: an evening peak with 4% noise, from its own random stream.
- [node_study.py:85](../standalone/topo/runs/node_study.py#L85) `pl = share*float(p.sum(1).mean())*x/x.mean()`: scaled so its mean is `share` of the metered mean power.
- [node_study.py:86](../standalone/topo/runs/node_study.py#L86) `return (1 if block < 0 else 100+block), pl, pl*math.tan(math.acos(.95))`: its bus, P, and Q at power factor 0.95.

### LoadFeeder.source_lines ([node_study.py:88](../standalone/topo/runs/node_study.py#L88))


- [node_study.py:94](../standalone/topo/runs/node_study.py#L94) `return sorted((C for C in truth(self)[0] if block <= set(C)), key=len)`: the true lines above the load: the load's true path, used to score whether the method placed it right.

### LoadFeeder.truth_leaves ([node_study.py:96](../standalone/topo/runs/node_study.py#L96))


- [node_study.py:99](../standalone/topo/runs/node_study.py#L99) `return [(*C, self.n) if C in src else C for C in truth(self)[0]]`: the true tree over n + 1 leaves.

### block_meters ([node_study.py:102](../standalone/topo/runs/node_study.py#L102))


- [node_study.py:103](../standalone/topo/runs/node_study.py#L103) `return [tuple(range(j*f.per, (j+1)*f.per)) for j in range(f.blocks)]`: meters 0..per-1 on lateral 0, and so on.

### truth ([node_study.py:106](../standalone/topo/runs/node_study.py#L106))

The true meter groupings (lines) of a feeder: what every accuracy measure compares with.

- [node_study.py:109](../standalone/topo/runs/node_study.py#L109) `if hasattr(f, "truth"):                # a feeder of another layout (main_cases.Case) answers itself`: a main case knows its own truth.
- [node_study.py:114](../standalone/topo/runs/node_study.py#L114) `return canonical([*flat, *([target] if target else []), *root_lines(f)]), flat, target`: laterals, the shared segment's line and the root lines.

### root_lines ([node_study.py:117](../standalone/topo/runs/node_study.py#L117))

The cabinet lines (root lines) of a feeder: the lines the certificate is about.

- [node_study.py:122](../standalone/topo/runs/node_study.py#L122) `return [tuple(sorted(i for j in b for i in bm[j])) for b, _, _ in f.roots]`: each root line's meters.

### lateral_parent ([node_study.py:125](../standalone/topo/runs/node_study.py#L125))


- [node_study.py:131](../standalone/topo/runs/node_study.py#L131) `return 200+k`: a lateral hangs from the deepest root line holding it (bus 200 + k), else the trunk end.

### network ([node_study.py:134](../standalone/topo/runs/node_study.py#L134))

The circuit for the power flow: buses and branches with resistances (ohm).

- [node_study.py:145](../standalone/topo/runs/node_study.py#L145) `edge(0, 1, TRUNK[0])`: the transformer's bus 0 to the LV board, bus 1.
- [node_study.py:151](../standalone/topo/runs/node_study.py#L151) `edge(lateral_parent(f, j), 100+j, rng.uniform(.03, .05))`: each lateral's cable (random length from the seed).
- [node_study.py:153](../standalone/topo/runs/node_study.py#L153) `edge(100+j, labels[i], rng.uniform(.015, .025))`: each meter's service cable.

### loads ([node_study.py:159](../standalone/topo/runs/node_study.py#L159))

Quarter-hour loads of every meter for the history plus one extra day (the probing day).

- [node_study.py:161](../standalone/topo/runs/node_study.py#L161) `if getattr(f, "profiles", ()):         # a feeder with real customer profiles (main_cases.Case) answers itself`: main cases use real EDP profiles instead.
- [node_study.py:169](../standalone/topo/runs/node_study.py#L169) `p = mean*np.clip(1+.3*day[:, None]+f.excitation*own+.04*rng.normal(size=(4*H, f.n)), .1, 3.)`: a daily shape, each meter's own hourly variation (the excitation that identifies its cable) and quarter-hour noise.
- [node_study.py:171](../standalone/topo/runs/node_study.py#L171) `v0 = 1.02+.002*day+.001*rng.normal(size=H).repeat(4)`: the transformer voltage.

### Meters ([node_study.py:175](../standalone/topo/runs/node_study.py#L175))

The meters' errors: fixed gains per meter (physics.Meters) and per-hour noise.


### Meters.__init__ ([node_study.py:178](../standalone/topo/runs/node_study.py#L178))


- [node_study.py:180](../standalone/topo/runs/node_study.py#L180) `self.base = physics.Meters(f.n, [SEED, f.seed, f.blocks, f.per], v_noise=f.v_noise)`: gains drawn once per feeder; E6's noise settings change `v_noise`.

### Meters.read ([node_study.py:182](../standalone/topo/runs/node_study.py#L182))


- [node_study.py:185](../standalone/topo/runs/node_study.py#L185) `rng = np.random.default_rng([SEED, 4, self.f.seed, self.f.n, hour0+k])`: each hour's noise from its own stream: a probing order changes the loads, never the noise draw.
- [node_study.py:190](../standalone/topo/runs/node_study.py#L190) `out["V"].append(v[k]*(1+b.v_gain+e(n, b.v_noise)))`: voltage reading = true value x (1 + gain + noise).
- [node_study.py:192](../standalone/topo/runs/node_study.py#L192) `out["Ppcc"].append(s[k].real*(1+b.pcc_gain[0]+e((), b.pq_noise)))`: the PCC meter's power reading.
- [node_study.py:195](../standalone/topo/runs/node_study.py#L195) `return dict(P=out["P"], Q=out["Q"], Y=out["V0"][:, None]**2-out["V"]**2, V0sq=out["V0"]**2,`: the readings in the model's form: Y = V0^2 - V^2 from the measured voltages.

### Simulator ([node_study.py:199](../standalone/topo/runs/node_study.py#L199))

The world of every experiment: given a feeder, it returns readings for any hours, with or without probing orders.


### Simulator.__init__ ([node_study.py:202](../standalone/topo/runs/node_study.py#L202))


- [node_study.py:204](../standalone/topo/runs/node_study.py#L204) `self.net, self.labels = network(f)`: the circuit.
- [node_study.py:205](../standalone/topo/runs/node_study.py#L205) `self.p, self.q, self.v0 = loads(f)`: all quarter-hour loads, history and probing day.
- [node_study.py:207](../standalone/topo/runs/node_study.py#L207) `self.extra = f.hidden_load() if getattr(f, "hidden", ()) else None`: E5: the unmetered load, seen by the PCC meter only.

### Simulator.hours ([node_study.py:210](../standalone/topo/runs/node_study.py#L210))

The readings of `count` hours from hour `first`. A probing order is extra power at the meters during these hours (a
battery or EV behind the meter, so the meter measures it); the power flow then gives the voltages it causes.

- [node_study.py:217](../standalone/topo/runs/node_study.py#L217) `p += np.asarray(order, float)[None, :]`: the order's active power added to each meter's load.
- [node_study.py:221](../standalone/topo/runs/node_study.py#L221) `order, v, s, _ = physics.power_flow(self.net, self.labels, p, q, v0, extra)`: the AC power flow at every quarter hour.
- [node_study.py:224](../standalone/topo/runs/node_study.py#L224) `return self.meters.read(first, h(p), h(q), h(v), h(v0), h(s))`: hourly averages, then the meters' errors.

### Simulator.history ([node_study.py:226](../standalone/topo/runs/node_study.py#L226))


- [node_study.py:227](../standalone/topo/runs/node_study.py#L227) `return self.hours(0, self.f.hours)`: all history hours, no orders.

### join ([node_study.py:230](../standalone/topo/runs/node_study.py#L230))


- [node_study.py:231](../standalone/topo/runs/node_study.py#L231) `return {k: np.concatenate([a[k], b[k]]) for k in a}`: appends one hour's readings to the data (the probing day adds an hour at a time).

### code_version ([node_study.py:237](../standalone/topo/runs/node_study.py#L237))

The code a run executes, written into every row (F3, 2026-12-04): the git commit and whether tracked files under
the top folder differ from it.

- [node_study.py:246](../standalone/topo/runs/node_study.py#L246) `commit = subprocess.run(["git", "rev-parse", "HEAD"], cwd=here, capture_output=True, text=True,`: the commit (None without git, as in a copied standalone) ...
- [node_study.py:253](../standalone/topo/runs/node_study.py#L253) `_CODE = dict(commit=commit, dirty=dirty)`: ... read once per process.

### model_of ([node_study.py:257](../standalone/topo/runs/node_study.py#L257))


- [node_study.py:261](../standalone/topo/runs/node_study.py#L261) `u = balance(data["P"], data["Q"], data["Y"], data["V0sq"], data["Ppcc"], data["Qpcc"])`: the unmetered power.
- [node_study.py:263](../standalone/topo/runs/node_study.py#L263) `load = abs(load_share(data["P"], u)) >= GATE`: the gate, unless the caller fixes it (a probing day keeps its start's decision so every tree of the day has the same leaves).

### score ([node_study.py:267](../standalone/topo/runs/node_study.py#L267))


- [node_study.py:269](../standalone/topo/runs/node_study.py#L269) `return Fitter(model, lines).crit(lines)*model.N/2`: H of a tree, in half-BIC units. Every gap, margin and decision in Algorithm 2 is a difference of these.

### widest ([node_study.py:272](../standalone/topo/runs/node_study.py#L272))


- [node_study.py:274](../standalone/topo/runs/node_study.py#L274) `node, kids = max(children(fam, model.leaves).items(), key=lambda kv: len(kv[1]))`: the node with the most children.

### union_search ([node_study.py:278](../standalone/topo/runs/node_study.py#L278))

A quick local search over child unions supplies a feasible starting point for the node MIQP. The starting point can affect the incumbent returned under a time limit.

- [node_study.py:294](../standalone/topo/runs/node_study.py#L294) `S, value = (start, best_of([start])[1]) if start is not None else \`: start from the given union or the best pair.
- [node_study.py:297](../standalone/topo/runs/node_study.py#L297) `T, v = best_of([S ^ {a} for a in range(d)])`: one-child changes while they help.

### node_scan ([node_study.py:304](../standalone/topo/runs/node_study.py#L304))

The node MIQP at one node with its flip test: the best new line there, the most any union can gain (from the bound),
and the best other union. Used by node_probe2's questions (a new line at a wide node).

- [node_study.py:322](../standalone/topo/runs/node_study.py#L322) `line, value, status, bound = node_miqp(model, tree, kids, seconds, seed, return_bound=True, start=start)`: the best union S*.
- [node_study.py:332](../standalone/topo/runs/node_study.py#L332) `max_gain = (base-min(bound, upper))*half`: the most any union could gain, from the proved bound.
- [node_study.py:339](../standalone/topo/runs/node_study.py#L339) `line2, _, status2, bound2 = node_miqp(model, tree, kids, seconds, seed, return_bound=True, exclude=[chosen],`: the runner-up: S* excluded.
- [node_study.py:349](../standalone/topo/runs/node_study.py#L349) `out["decision"] = "present" if present else ("absent" if max_gain is not None and max_gain <= -M else "open")`: present when S* gains m and beats every other union by m; absent when no union can gain within m.

### node_label ([node_study.py:353](../standalone/topo/runs/node_study.py#L353))

The node flip test of a line of the tree (the certificate's first part): take the line out; compare the tree with
every tree that differs at that node by one line (no line there, or any other union of the node's children, from the
node MIQP with the line excluded and its proved bound). Decided when every alternative scores at least m worse.

- [node_study.py:366](../standalone/topo/runs/node_study.py#L366) `parent = min((C for C in fam if set(line) < set(C)), key=len)`: the line's parent node.
- [node_study.py:370](../standalone/topo/runs/node_study.py#L370) `gap_flat = (Fitter(model, rest).crit(rest)-h_tree)*half`: how much worse the tree is without the line.
- [node_study.py:373](../standalone/topo/runs/node_study.py#L373) `same = [chosen ^ {load}] if load is not None and 2 <= len(chosen ^ {load}) < len(kids) else []   # the load alone`: with the load, the union differing only by the load is the load's place question, not a rival: excluded too.
- [node_study.py:378](../standalone/topo/runs/node_study.py#L378) `other, _, status, bound = node_miqp(model, rest, kids, seconds, seed, return_bound=True,`: the best other union and the bound over all other unions.
- [node_study.py:384](../standalone/topo/runs/node_study.py#L384) `gap_other_low = ((min(bound, refit) if bound is not None and bound <= refit+1e-7 else -math.inf)`: the proved lower end of how much worse any other union is (no bound: minus infinity, never decided).
- [node_study.py:392](../standalone/topo/runs/node_study.py#L392) `out["decision"] = "decided" if out["gap_low"] >= M else "open"`: decided at margin m.

### grouping_f1 ([node_study.py:396](../standalone/topo/runs/node_study.py#L396))


- [node_study.py:400](../standalone/topo/runs/node_study.py#L400) `return 2*len(found & true)/(len(found)+len(true))`: F1 of the lines: shared lines over the average count.

## standalone/topo/runs/main_cases.py


The main case set: 8 layouts x seeds x 2 draws. A layout fixes the network (children of the LV board, cabinets and
their cables); each evaluation (seed, draw) draws its own customers (real EDP home profiles) and days. The A layouts
have plain homes; each M layout is the twin of an A layout (same network, customers, days and noise) with 60% of the
meters a microgrid's PCC (PV and a battery behind it). Every experiment runs on these cases (`make_main`), and every
accuracy table compares with `Case.truth()`. The module docstring is the study's (it names commands of the full
`ptid` module that the trim left out).


### Module-level lines ([main_cases.py:1](../standalone/topo/runs/main_cases.py#L1))


- [main_cases.py:70](../standalone/topo/runs/main_cases.py#L70) `LOAD_SCALE = 3.                      # real (EDP) home profiles times 3: houses, mean about 0.7 kW`: EDP home profiles are scaled by 3 (houses, mean about 0.7 kW).
- [main_cases.py:72](../standalone/topo/runs/main_cases.py#L72) `FUSE_KW = 14.5                        # a house's main fuse (63 A at 230 V): no hourly load above it`: no home draws more than its main fuse in an hour.
- [main_cases.py:92](../standalone/topo/runs/main_cases.py#L92) `"mg_balanced": dict(share=.6, kwp=(2., 4.), bat_kw=(3., 6.), hours=4., tou=0., room=1., import_kw=FUSE_KW,`: the M layouts' setting: 60% microgrids, 2-4 kWp PV, 3-6 kW batteries of 4 hours, self-balancing; the battery's full power is the room a probing order can use.
- [main_cases.py:99](../standalone/topo/runs/main_cases.py#L99) `PV_DIR = Path(__import__("os").environ.get("STANDALONE_DATA", Path(__file__).resolve().parents[2]/"data"))/"pvgis_oviedo_2019"   # standalone/data (setup_data.py)`: the PV data (the server's E5 runs point STANDALONE_DATA at ~/Topo's data).
- [main_cases.py:106](../standalone/topo/runs/main_cases.py#L106) `DATA_HOURS = 192+24`: every random draw covers 8 days plus the spare (probing) day and is cut to the case's length, so hour h is the same at any case length (x + 1 and (x + 1) + 0 compare on the same days).
- [main_cases.py:130](../standalone/topo/runs/main_cases.py#L130) `MIXES = {"base": (.15, .55, .30),     # shares of child kinds: home, lateral, split`: child kinds: a single home 15%, a lateral of 3-4 homes 55%, a split lateral (3 homes on a sub-lateral plus 1-2 homes) 30%.

### later_days ([main_cases.py:109](../standalone/topo/runs/main_cases.py#L109))


- [main_cases.py:111](../standalone/topo/runs/main_cases.py#L111) `return [np.random.default_rng([*key, 1, d]) for d in range(max(0, -(-(hours-DATA_HOURS)//24)))]`: days beyond DATA_HOURS each from their own stream (a longer case adds days without changing the first ones).

### pv_profiles ([main_cases.py:114](../standalone/topo/runs/main_cases.py#L114))


- [main_cases.py:126](../standalone/topo/runs/main_cases.py#L126) `local = k+1+(dst[0] <= k < dst[1])`: PVGIS hours are UTC; shifted to Spanish local time (CET/CEST).

### Case ([main_cases.py:135](../standalone/topo/runs/main_cases.py#L135))

One evaluation's feeder: children, cabinets (root lines), customers, days, DERs and an optional hidden load (E5).


### Case.n ([main_cases.py:160](../standalone/topo/runs/main_cases.py#L160))


- [main_cases.py:162](../standalone/topo/runs/main_cases.py#L162) `return sum(sum(k) for k in self.kids)`: meters: the homes of all children.

### Case.blocks ([main_cases.py:164](../standalone/topo/runs/main_cases.py#L164))


- [main_cases.py:166](../standalone/topo/runs/main_cases.py#L166) `return len(self.kids)`: for node_study.Meters' seed.

### Case.per ([main_cases.py:168](../standalone/topo/runs/main_cases.py#L168))


- [main_cases.py:170](../standalone/topo/runs/main_cases.py#L170) `return 0`: node_study's interface (no equal blocks here).

### Case.name ([main_cases.py:172](../standalone/topo/runs/main_cases.py#L172))


- [main_cases.py:175](../standalone/topo/runs/main_cases.py#L175) `return f"main_{self.label}{tag}_n{self.n}_s{self.seed}"`: e.g. main_edp_dev_A1_0_n52_s81; a hidden load adds its tag (_hcabinet10homes).

### Case.key ([main_cases.py:177](../standalone/topo/runs/main_cases.py#L177))


- [main_cases.py:180](../standalone/topo/runs/main_cases.py#L180) `return zlib.crc32(f"{self.twin or self.label}|{self.seed}".encode())`: the random key: an M case uses its A twin's key, so both have the same customers, days and noise.

### Case.mg ([main_cases.py:182](../standalone/topo/runs/main_cases.py#L182))


- [main_cases.py:187](../standalone/topo/runs/main_cases.py#L187) `is_mg = rng.random(n) < d["share"]`: which meters are microgrids, and their PV, roof, battery, from the case's stream.

### Case.mg_room ([main_cases.py:194](../standalone/topo/runs/main_cases.py#L194))


- [main_cases.py:196](../standalone/topo/runs/main_cases.py#L196) `return self.mg()[3]*DERS[self.der]["room"] if self.der else np.zeros(self.n)`: the kW each meter can move for an order: its battery's power (0 at plain homes in M; A homes get their room in probe_cert).

### Case.mg_net ([main_cases.py:198](../standalone/topo/runs/main_cases.py#L198))

The microgrid PCC's net power: load minus PV plus the battery's own schedule (self-consumption).

- [main_cases.py:212](../standalone/topo/runs/main_cases.py#L212) `day0 = int(rng.integers(PV_DAYS[0], PV_DAYS[1]-DATA_HOURS//24))`: the PV window's first day, drawn per case.
- [main_cases.py:214](../standalone/topo/runs/main_cases.py#L214) `net = p-sun*kwp[None, :]*np.clip(1+.05*rng.normal(size=p.shape), 0., None)`: load minus PV (5% noise).
- [main_cases.py:218](../standalone/topo/runs/main_cases.py#L218) `want = np.where(net[t] < 0, np.minimum(-net[t], bat), -np.minimum(np.clip(net[t], 0., None), bat))`: self-consumption: charge from surplus, discharge while importing.
- [main_cases.py:224](../standalone/topo/runs/main_cases.py#L224) `b = np.minimum(b, np.maximum(DERS[self.der]["import_kw"]-net[t], 0.))`: never import beyond the fuse.

### Case.loads ([main_cases.py:231](../standalone/topo/runs/main_cases.py#L231))


- [main_cases.py:238](../standalone/topo/runs/main_cases.py#L238) `return self.mg_net(p*BASE_KW)/BASE_KW, p*TAN_PF, v0`: M cases: the PCC's net P; Q from the loads at pf 0.95.

### Case.demand ([main_cases.py:241](../standalone/topo/runs/main_cases.py#L241))


- [main_cases.py:248](../standalone/topo/runs/main_cases.py#L248) `x = np.minimum(pool_profiles(self.pool)[np.array(self.profiles)][:, self.start:self.start+H].T*self.scale,`: each meter's EDP customer, from the case's start day, scaled, capped at the fuse.
- [main_cases.py:253](../standalone/topo/runs/main_cases.py#L253) `e, z = rng.normal(size=(4*DATA_HOURS, self.n)), rng.normal(size=DATA_HOURS)`: noises drawn for DATA_HOURS first (the same data at any length).
- [main_cases.py:256](../standalone/topo/runs/main_cases.py#L256) `p = np.repeat(x, 4, axis=0)*np.clip(1+.04*e[:4*H], .5, 1.5)/BASE_KW`: hourly values held over 4 quarter-hours with 4% noise, in pu.

### Case.source_host ([main_cases.py:261](../standalone/topo/runs/main_cases.py#L261))


- [main_cases.py:272](../standalone/topo/runs/main_cases.py#L272) `return 300+split[0] if split else 100+[j for j in inside if self.kids[j] != (1,)][0]`: E5's "end" place: the sub-lateral bus of the first split lateral behind the first cabinet ("board" is bus 1, "cabinet" bus 200).

### Case.hidden_load ([main_cases.py:274](../standalone/topo/runs/main_cases.py#L274))

E5's unmetered load at bus 900 (on its own 0.02 ohm cable from its host bus): homes, lights, a charger or
unregistered PV, scaled to `share` of the metered mean power.

- [main_cases.py:295](../standalone/topo/runs/main_cases.py#L295) `who = rng.choice(free, max(1, round(share*self.n)), replace=False)`: "homes": unmetered EDP customers of the same pool.
- [main_cases.py:298](../standalone/topo/runs/main_cases.py#L298) `p = (p*(target/p[:4*DATA_HOURS].mean()))[:4*H]    # their real shape, at the share's mean`: scaled to the share.
- [main_cases.py:309](../standalone/topo/runs/main_cases.py#L309) `return 900, (-target*x/x[:4*DATA_HOURS].mean())[:4*H], np.zeros(4*H)`: "pv": negative power (generation).

### Case.source_lines ([main_cases.py:320](../standalone/topo/runs/main_cases.py#L320))


- [main_cases.py:330](../standalone/topo/runs/main_cases.py#L330) `true, out, b = set(self.truth()[0]), [], self.source_host()`: walk up from the load's host bus ...
- [main_cases.py:333](../standalone/topo/runs/main_cases.py#L333) `if g in true and g not in out:`: ... collecting the true lines above it: the load's true path.

### Case.truth_leaves ([main_cases.py:338](../standalone/topo/runs/main_cases.py#L338))


- [main_cases.py:341](../standalone/topo/runs/main_cases.py#L341) `return [(*C, self.n) if C in src else C for C in self.truth()[0]]`: the true tree with the load as leaf n.

### Case.kid_meters ([main_cases.py:343](../standalone/topo/runs/main_cases.py#L343))


- [main_cases.py:346](../standalone/topo/runs/main_cases.py#L346) `out.append(tuple(range(i, i+sum(k))))`: meters numbered child by child.

### Case.singles ([main_cases.py:350](../standalone/topo/runs/main_cases.py#L350))


- [main_cases.py:352](../standalone/topo/runs/main_cases.py#L352) `return [m[0] for k, m in zip(self.kids, self.kid_meters()) if k == (1,)]`: the single homes.

### Case.root_lines ([main_cases.py:354](../standalone/topo/runs/main_cases.py#L354))


- [main_cases.py:356](../standalone/topo/runs/main_cases.py#L356) `return [tuple(sorted(i for j in kids for i in km[j])) for kids, _, _ in self.roots]`: each cabinet's meters: the cabinet lines that the certificate and "cabinet lines found / certified" are about.

### Case.truth ([main_cases.py:358](../standalone/topo/runs/main_cases.py#L358))

The true tree: every group of two or more meters behind one cable.

- [main_cases.py:362](../standalone/topo/runs/main_cases.py#L362) `laterals = [m for m in km if len(m) >= 2]`: laterals (a single home is a leaf).
- [main_cases.py:363](../standalone/topo/runs/main_cases.py#L363) `subs = [m[:k[0]] for k, m in zip(self.kids, km) if len(k) == 2 and k[0] >= 2]`: sub-laterals (the 3 homes at a split lateral's end).
- [main_cases.py:367](../standalone/topo/runs/main_cases.py#L367) `return canonical([*flat, *self.root_lines()]), flat, None`: plus the cabinet lines.

### Case.cabinets ([main_cases.py:369](../standalone/topo/runs/main_cases.py#L369))


- [main_cases.py:371](../standalone/topo/runs/main_cases.py#L371) `return max(self.cabinet)+1 if self.cabinet else 1`: the number of cabinets fed from the transformer (1 here).

### Case.cabinet_bus ([main_cases.py:373](../standalone/topo/runs/main_cases.py#L373))


- [main_cases.py:375](../standalone/topo/runs/main_cases.py#L375) `return 1 if self.cabinets == 1 else 10+self.cabinet[j]`: the LV board, bus 1.

### Case.parent ([main_cases.py:377](../standalone/topo/runs/main_cases.py#L377))


- [main_cases.py:380](../standalone/topo/runs/main_cases.py#L380) `return 200+min(inside, key=lambda k: len(self.roots[k][0])) if inside else self.cabinet_bus(j)`: a child hangs from the deepest cabinet holding it, else the LV board.

### Case.network ([main_cases.py:382](../standalone/topo/runs/main_cases.py#L382))


- [main_cases.py:385](../standalone/topo/runs/main_cases.py#L385) `rng = np.random.default_rng([SEED, 12, self.topo] if self.topo else [SEED, 12, self.key] if self.profiles`: the cable draws come from the layout's fixed topology: every evaluation of a layout has the same cables.
- [main_cases.py:398](../standalone/topo/runs/main_cases.py#L398) `edge(self.cabinet_bus(kids[0]) if parent < 0 else 200+parent, 200+k, r)`: each cabinet's short cable (0.0025 ohm): weak evidence, the hard part of the problem.
- [main_cases.py:405](../standalone/topo/runs/main_cases.py#L405) `edge(self.parent(j), 100+j, lat)`: a lateral cable (0.03-0.05 ohm) ...
- [main_cases.py:408](../standalone/topo/runs/main_cases.py#L408) `edge(100+j, 300+j, sub)`: ... and a sub-lateral (0.035-0.05 ohm).
- [main_cases.py:412](../standalone/topo/runs/main_cases.py#L412) `edge(self.source_host(), 900, .02)`: E5: the hidden load's cable, drawn last so the twins share the others.

### pool_profiles ([main_cases.py:418](../standalone/topo/runs/main_cases.py#L418))


- [main_cases.py:421](../standalone/topo/runs/main_cases.py#L421) `return load_pool(name)[0]`: the EDP profiles of the development or test pool (cached).

### draw_kids ([main_cases.py:424](../standalone/topo/runs/main_cases.py#L424))


- [main_cases.py:435](../standalone/topo/runs/main_cases.py#L435) `kids.append((3, int(rng.integers(1, 3))))`: a split lateral: 3 homes on the sub-lateral, 1-2 at the lateral's bus.

### make_main ([main_cases.py:482](../standalone/topo/runs/main_cases.py#L482))

One evaluation of a layout: the layout's fixed network, with customers and days drawn for (seed, draw).

- [main_cases.py:485](../standalone/topo/runs/main_cases.py#L485) `topo = zlib.crc32(f"main|{spec.get('topo', layout)}".encode())`: the topology key from the layout's name (M1 uses A1's).
- [main_cases.py:496](../standalone/topo/runs/main_cases.py#L496) `roots.append((tuple(sorted(free[:size])), float(spec["r"]), parent))`: each cabinet takes its share of the children (A1: 12 of 16; A2s2: 15 then 10 nested; A2p: 8 and 7 side by side; N0: none).
- [main_cases.py:502](../standalone/topo/runs/main_cases.py#L502) `profiles = tuple(int(i) for i in lr.choice(pool_profiles(pool).shape[0], n, replace=False))`: one EDP customer per meter, drawn per evaluation.
- [main_cases.py:504](../standalone/topo/runs/main_cases.py#L504) `return Case(kids=kids, roots=tuple(roots), label=label, seed=seed, profiles=profiles, pool=pool,`: the start day is drawn too.

### prune ([main_cases.py:508](../standalone/topo/runs/main_cases.py#L508))

Algorithm 1, line 15: drop lines that no longer pay: while removing some line raises H by less than its node's
extra price (gamma ln(2^c - c - 2) at wide nodes), remove the one with the smallest margin. Pricing only adds, so a
line added early can stop paying once a later line explains the same data. (E2's XE turns it off with the other end
steps.)

- [main_cases.py:525](../standalone/topo/runs/main_cases.py#L525) `price = gamma*math.log(2**c-c-2) if c > K else 0.`: the wide-node price of the line's parent node.
- [main_cases.py:526](../standalone/topo/runs/main_cases.py#L526) `margin = score(model, rest)-h-price`: what the line is worth beyond its price.
- [main_cases.py:527](../standalone/topo/runs/main_cases.py#L527) `if margin < 0 and (worst is None or margin < worst[0]):`: remove the worst non-paying line first, then repeat.

### right_paths ([main_cases.py:535](../standalone/topo/runs/main_cases.py#L535))


- [main_cases.py:540](../standalone/topo/runs/main_cases.py#L540) `ok = [{C for C in tree if i in C} == {C for C in true if i in C} for i in meters]`: a meter's path is right when the set of lines above it is exactly the true set. Reported second, after MAST accuracy.

### mast_metrics ([main_cases.py:544](../standalone/topo/runs/main_cases.py#L544))


- [main_cases.py:549](../standalone/topo/runs/main_cases.py#L549) `return mast.metrics(tree, f.truth()[0], f.n)`: the MAST accuracy: the accuracy measure of every table.

## standalone/topo/runs/node_probe2.py


The ladder's Algorithm 1 and certificate. `refit` is Algorithm 1 as the probing ladder runs it: at the rung's start
(on D − k passive days for a D-day case) and at the end of every probing day (on all data). It also holds the end steps (`finish`,
`decided`), the leaf moves (`move`, `polish`, `meter_moves`), the certificate (`certify`), the load's place
(`load_place`) and the outcome record of a tree against the truth (`outcome`). `alg2.configure` sets the module's
inputs (CAPS, ST = X240, KEEP_MARGIN = PREV_POLISH = m). The module docstring is the study's earlier N10 design.


### Module-level lines ([node_probe2.py:1](../standalone/topo/runs/node_probe2.py#L1))


- [node_probe2.py:60](../standalone/topo/runs/node_probe2.py#L60) `CAPS = {ARM: (150., 2000.)}`: the CNY caps per hour and per day; `alg2.configure` sets (2000, 30000).
- [node_probe2.py:61](../standalone/topo/runs/node_probe2.py#L61) `SPLITS, SECONDS = (1, 2, 3), 60.`: default limit for node scans and flip tests in the probing step. The root swap in X240's refit uses ST.node_seconds (240 s).
- [node_probe2.py:62](../standalone/topo/runs/node_probe2.py#L62) `ST = settings(SHORT)["D"]`: Algorithm 1's settings for refit; `alg2.configure` replaces them with X240.
- [node_probe2.py:224](../standalone/topo/runs/node_probe2.py#L224) `KEEP_MARGIN = 0.       # with KEEP_BETTER: the new tree must beat the day's starting tree by this much (m: a change made`: set to m by configure: the day's tree changes only on decided evidence.
- [node_probe2.py:227](../standalone/topo/runs/node_probe2.py#L227) `PREV_POLISH = 1e-3     # the end of a probing day polishes its leader with moves gaining more than this. main_cases sets m`: set to m by configure: the leader's polish moves a meter only for m.

### move ([node_probe2.py:66](../standalone/topo/runs/node_probe2.py#L66))

One leaf move: leaf i leaves every line and joins every line that holds `dest`. Used for meter moves (polish, the
one-meter check, questions) and for moving the load's place.

- [node_probe2.py:75](../standalone/topo/runs/node_probe2.py#L75) `target = None if dest is None else set(dest)-{i}`: the destination's other leaves.
- [node_probe2.py:79](../standalone/topo/runs/node_probe2.py#L79) `if target is not None and target <= s:`: a line that holds the destination gets i back.
- [node_probe2.py:81](../standalone/topo/runs/node_probe2.py#L81) `if 2 <= len(s) < leaves:`: lines left with fewer than 2 leaves (or all of them) drop out.

### meter_options ([node_probe2.py:86](../standalone/topo/runs/node_probe2.py#L86))


- [node_probe2.py:93](../standalone/topo/runs/node_probe2.py#L93) `moved = move(tree, i, dest, leaves)`: every destination: the root or under any line of the tree.
- [node_probe2.py:91](../standalone/topo/runs/node_probe2.py#L91) `if cross is not None and (i in cross) == (dest is not None and set(dest)-{i} <= set(cross)):`: with `cross`, only moves that take i into or out of that line (the one-meter check).
- [node_probe2.py:94](../standalone/topo/runs/node_probe2.py#L94) `if moved != tree and laminar(moved) and all(moved != T for _, T in out):    # (move keeps a tree laminar)`: distinct, laminar trees only (crossing trees abandoned).

### meter_moves ([node_probe2.py:99](../standalone/topo/runs/node_probe2.py#L99))


- [node_probe2.py:111](../standalone/topo/runs/node_probe2.py#L111) `best[i] = min(((fit.crit(T)*half-h0, dest, T) for dest, T in cands), key=lambda x: x[0])`: each leaf's best move and its gap H(moved) - H(tree); one Fitter over all candidate trees of that leaf.

### load_place ([node_probe2.py:124](../standalone/topo/runs/node_probe2.py#L124))

The unmetered load's path consists of the lines holding it. The place gap is the smallest score rise among its
alternative moves in this tree. The location is decided at m + ln 50. The simulation records whether the path
matches the truth in `outcome`.

- [node_probe2.py:132](../standalone/topo/runs/node_probe2.py#L132) `path = [list(i for i in C if i != s) for C in sorted(tree, key=len) if s in C]`: the lines holding leaf n, smallest first.
- [node_probe2.py:133](../standalone/topo/runs/node_probe2.py#L133) `move_ = meter_moves(model, tree, model.n, which=[s]).get(s)`: the load's best move.
- [node_probe2.py:135](../standalone/topo/runs/node_probe2.py#L135) `return dict(path=path, place=path[0] if path else "root", gap=gap, decided=gap >= PLACE_MARGIN,`: decided at PLACE_MARGIN = m + ln 50 ≈ 8.51, a fixed location margin; the code does not count rivals to set it.

### polish ([node_probe2.py:139](../standalone/topo/runs/node_probe2.py#L139))


- [node_probe2.py:144](../standalone/topo/runs/node_probe2.py#L144) `best = min(meter_moves(model, tree, n).items(), key=lambda kv: kv[1][0], default=None)`: the best single-leaf move over all leaves.
- [node_probe2.py:145](../standalone/topo/runs/node_probe2.py#L145) `if best is None or best[1][0] >= -margin:`: stop when no move lowers H by more than `margin` (1e-3 in Algorithm 1's end steps; m for a probing day's leader).

### certify ([node_probe2.py:152](../standalone/topo/runs/node_probe2.py#L152))

The certificate of a cabinet line (Algorithm 1, line 17): the node flip test (no other tree that differs at the
line's node by one line scores within m) and the one-meter check (no move of one meter into or out of the line scores
within m). Both must hold.

- [node_probe2.py:157](../standalone/topo/runs/node_probe2.py#L157) `lab = node_label(model, tree, line, seconds)`: the node flip test (node MIQP with the line excluded, 60 s).
- [node_probe2.py:158](../standalone/topo/runs/node_probe2.py#L158) `gap = min((g for g, _, _ in meter_moves(model, tree, n, cross=tuple(line), which=range(model.n)).values()),`: the least H rise over every one-meter move across the line's boundary.
- [node_probe2.py:161](../standalone/topo/runs/node_probe2.py#L161) `decided=lab["decision"] == "decided" and gap >= M)`: certified when both gaps are at least m.

### meter_lines ([node_probe2.py:164](../standalone/topo/runs/node_probe2.py#L164))


- [node_probe2.py:169](../standalone/topo/runs/node_probe2.py#L169) `g = tuple(i for i in C if i < n)`: each line's meter grouping (the load leaf dropped); used to compare a tree with the truth on meters only.

### outcome ([node_probe2.py:175](../standalone/topo/runs/node_probe2.py#L175))

A tree against the truth, as every ladder row records it: which true cabinet lines are found and certified, large
wrong lines and whether they are certified, missing laterals, F1, and the load's place.

- [node_probe2.py:179](../standalone/topo/runs/node_probe2.py#L179) `found = [rl in set(meter) for rl in roots]`: each true cabinet line: in the tree?
- [node_probe2.py:180](../standalone/topo/runs/node_probe2.py#L180) `cert = [certify(model, tree, line_of[rl], n, seconds) if ok else None for rl, ok in zip(roots, found)]`: the certificate of each found cabinet line.
- [node_probe2.py:181](../standalone/topo/runs/node_probe2.py#L181) `extra = [dict(line=list(C), **certify(model, tree, line_of[C], n, seconds)) for C in set(meter)-set(true)`: wrong lines over half the meters, each certified or not ...
- [node_probe2.py:187](../standalone/topo/runs/node_probe2.py#L187) `wrong=sum(x["decided"] for x in extra), wrong_node=sum(x["node"] == "decided" for x in extra),`: ... a certified wrong line of more than half the meters increments `wrong`. Smaller false lines fall outside this count.
- [node_probe2.py:195](../standalone/topo/runs/node_probe2.py#L195) `out["load"]["path_right"] = sorted(map(tuple, place["path"])) == sorted(f.source_lines())`: E5: the load's path against the truth.

### hour_fit ([node_probe2.py:199](../standalone/topo/runs/node_probe2.py#L199))


- [node_probe2.py:205](../standalone/topo/runs/node_probe2.py#L205) `return round((rss-model.n)/math.sqrt(2*model.n), 2)`: how well the tree explains the last hour (about N(0, 1) when the model holds); logged only.

### finish ([node_probe2.py:208](../standalone/topo/runs/node_probe2.py#L208))

Algorithm 1, line 14: the root swap, then the single-meter polish. Root swap: the largest line leaves when it holds
another line, and the node MIQP's best union at the root takes its place when it pays.

- [node_probe2.py:216](../standalone/topo/runs/node_probe2.py#L216) `raise ValueError("finish of a crossing tree")`: crossing trees are refused.
- [node_probe2.py:217](../standalone/topo/runs/node_probe2.py#L217) `flat, L = question(tree)`: the tree without its largest line (when that line holds another).
- [node_probe2.py:219](../standalone/topo/runs/node_probe2.py#L219) `scan = node_scan(model, flat, seconds, node=node, flip=False)`: the node MIQP at the root (time limit: `seconds`, 240 s from alg1.py, X240 in main_cases.one, and X240 in the ladder's refit).
- [node_probe2.py:221](../standalone/topo/runs/node_probe2.py#L221) `if score(model, swapped) >= score(model, tree):`: keep the old tree unless the swap lowers H.
- [node_probe2.py:223](../standalone/topo/runs/node_probe2.py#L223) `return polish(model, swapped, model.n, margin)`: then the polish.

### decided ([node_probe2.py:235](../standalone/topo/runs/node_probe2.py#L235))

Algorithm 1, line 16: remove the line with the smallest deletion score increase while that increase is below m.
Every retained line meets the deletion threshold in the final tree. E2's XD disables this step.

- [node_probe2.py:245](../standalone/topo/runs/node_probe2.py#L245) `rise = {C: score(model, canonical(D for D in tree if D != C))-h for C in tree}`: each line's worth.
- [node_probe2.py:247](../standalone/topo/runs/node_probe2.py#L247) `if rise[C] >= margin:`: every line is worth m or more: done.

### on_leaves ([node_probe2.py:254](../standalone/topo/runs/node_probe2.py#L254))


- [node_probe2.py:257](../standalone/topo/runs/node_probe2.py#L257) `return canonical(C for C in (tuple(i for i in C if i < model.leaves) for C in tree) if 2 <= len(C) < model.leaves)`: a tree restated on the model's leaves (the load leaf dropped when the model has none).

### refit ([node_probe2.py:260](../standalone/topo/runs/node_probe2.py#L260))

Algorithm 1 inside the ladder: identify (X240) on all data, the root swap and polish, prune, the decided step. At a
day's end it is weighed against the day's leader (`prev`): the leader is finished the same way and kept unless the
rerun beats it by more than m.

- [node_probe2.py:270](../standalone/topo/runs/node_probe2.py#L270) `out = identify(data["P"], data["Q"], data["Y"], data["V0sq"], data["Ppcc"], data["Qpcc"], ST)`: Algorithm 1 with the proposed settings (set by alg2.configure).
- [node_probe2.py:272](../standalone/topo/runs/node_probe2.py#L272) `start = out["lines"] if out["gate"]["load"] else out["tree"]`: with the load, the lines over n + 1 leaves (the load keeps its place).
- [node_probe2.py:273](../standalone/topo/runs/node_probe2.py#L273) `tree, moves = finish(model, [tuple(g) for g in start], ST.node_seconds)`: root swap and polish; the root swap's node MIQP gets Algorithm 1's limit (240 s), as in alg1 (60 s until 2026-12-04, F1 of EXPERIMENTS.md section 6).
- [node_probe2.py:278](../standalone/topo/runs/node_probe2.py#L278) `raise ValueError("refit made a crossing tree")      # a tree laminar: this would be a bug`: a guard.
- [node_probe2.py:280](../standalone/topo/runs/node_probe2.py#L280) `old, old_moves = finish(model, on_leaves(prev, model), ST.node_seconds, PREV_POLISH)`: the leader, with the same root swap, polished only by moves worth m.
- [node_probe2.py:283](../standalone/topo/runs/node_probe2.py#L283) `if score(model, old) <= score(model, tree)+KEEP_MARGIN:`: keep the leader unless the rerun is better by m.

## standalone/topo/runs/node_ladder.py


Three helpers of the root swap (from the study's N9 ladder; the docstring is that test's).


### Module-level lines ([node_ladder.py:1](../standalone/topo/runs/node_ladder.py#L1))


- [node_ladder.py:47](../standalone/topo/runs/node_ladder.py#L47) `GAMMA, SECONDS = .5, 60.`: the wide-node price's gamma.

### question ([node_ladder.py:50](../standalone/topo/runs/node_ladder.py#L50))


- [node_ladder.py:54](../standalone/topo/runs/node_ladder.py#L54) `L = max(tree, key=lambda C: (len(C), C)) if tree else None`: the tree's largest line.
- [node_ladder.py:55](../standalone/topo/runs/node_ladder.py#L55) `if L is None or not any(set(C) < set(L) for C in tree):`: a lateral (holds no line): nothing to take out.
- [node_ladder.py:57](../standalone/topo/runs/node_ladder.py#L57) `return canonical(C for C in tree if C != L), L`: flat (the tree without it) and the line.

### root_of ([node_ladder.py:60](../standalone/topo/runs/node_ladder.py#L60))


- [node_ladder.py:63](../standalone/topo/runs/node_ladder.py#L63) `node = max(kids, key=len)`: the root node (all leaves) and its children.

### final_tree ([node_ladder.py:67](../standalone/topo/runs/node_ladder.py#L67))


- [node_ladder.py:74](../standalone/topo/runs/node_ladder.py#L74) `need = 0. if replaces or c <= K else GAMMA*log(2**c-c-2)`: no price when the union replaces the line taken out; else the wide-node price.
- [node_ladder.py:75](../standalone/topo/runs/node_ladder.py#L75) `return canonical([*flat, tuple(scan["line"])]) if scan["gain"] > need else flat`: add the union when it pays.

## standalone/topo/runs/node_pipeline.py



### Module-level lines ([node_pipeline.py:1](../standalone/topo/runs/node_pipeline.py#L1))


- [node_pipeline.py:24](../standalone/topo/runs/node_pipeline.py#L24) `SHORT = Settings(rounds=2, repairs=10, short_seconds=20, long_seconds=20, flip_seconds=10, node_seconds=30,`: short limits of an early test; only node_probe2's default ST is built from them, and alg2.configure replaces it.

## standalone/topo/runs/node_roots_e2e.py



### settings ([node_roots_e2e.py:42](../standalone/topo/runs/node_roots_e2e.py#L42))


- [node_roots_e2e.py:43](../standalone/topo/runs/node_roots_e2e.py#L43) `return {"B": replace(st, wide_node_miqp=False, node_swap=True), "D": replace(st, node_gamma=.5, node_swap=True)}`: the early arms B and D; node_probe2's default ST is D, replaced by X240 in alg2.configure.

## standalone/topo/runs/probe_cert.py


Algorithm 2's probing day (the module docstring is its full description, steps 0-4). Information flow of one rung
(`split_rung`): Algorithm 1 on the D − k passive days of a D-day case (`node_probe2.refit`) → k × `probing_day`: `probe_day` (24
closed-loop hours: questions, calibration, the hour's order, the simulator's response) → `day_end` (the leader climbs,
then Algorithm 1 on all data may replace it by m) → `outcome` against the truth. alg2.py calls `split_rung` (through
`main_cases.probe_one` in the study). The switches folded by make_topo.py are fixed here: STEADY, NEW_LINES, END_CLIMB
on, ADDITIONS on (up passed), WEIGHTS = accuracy with a_R = 1, PI = decided, KAPPA = usefulness with p0 = 1/2
(KAPPA_HALF), PHI on, devices 0.


### Module-level lines ([probe_cert.py:1](../standalone/topo/runs/probe_cert.py#L1))


- [probe_cert.py:91](../standalone/topo/runs/probe_cert.py#L91) `AGG_SHARE = .25        # an hour's orders move at most this share of the feeder's mean absolute net power (order_cap;`: the hour's power cap: a quarter of the customers' mean demand (`order_cap`).
- [probe_cert.py:95](../standalone/topo/runs/probe_cert.py#L95) `SAMPLE_HOURS = (3, 9, 13, 19, 21)   # hours whose orders estimate a day's evidence (day_estimate)`: the clock hours at which the passive rate e_R(0) and the order rate (PHI) are estimated.
- [probe_cert.py:96](../standalone/topo/runs/probe_cert.py#L96) `Z_DAY = 0.             # dropped (the user, 2026-12-04, D3: "just drop Z and keep kappa_R"): a question is answered`: the required gap is fixed at m for ordinary questions and m + ln 50 for alternative unmetered-load locations.
- [probe_cert.py:103](../standalone/topo/runs/probe_cert.py#L103) `ORDER_TAN = float(np.tan(np.arccos(.95)))   # orders draw Q at the loads' power factor (the case's 0.95)`: an order of u kW draws 0.33 u kvar.
- [probe_cert.py:104](../standalone/topo/runs/probe_cert.py#L104) `ORDER_GAP = .01        # the certified MIQP stops within 1% of its bound ...`: sets a 1% relative gap target for each solver call; inspect the returned score and bound for the actual order.
- [probe_cert.py:105](../standalone/topo/runs/probe_cert.py#L105) `ORDER_SECONDS = 20.    # ... or after 20 s (seed 81: no hour reached a proof in 20-120 s; diagnostics/order_*_bench)`: sets the nominal 20 s solver budget. Shortlist enumeration and model construction take additional time.
- [probe_cert.py:106](../standalone/topo/runs/probe_cert.py#L106) `KAPPA_MIN = .25        # feedback (step 3b): a question's realised share of the predicted evidence, taken no lower ...`: kappa_R's floor.
- [probe_cert.py:107](../standalone/topo/runs/probe_cert.py#L107) `CLIMB = 10             # step 1 moves to a better one-edit rival and asks again, at most this many times`: at most 10 climbs to a better rival in `climb`.
- [probe_cert.py:108](../standalone/topo/runs/probe_cert.py#L108) `LEAD_MARGIN = M        # the hourly leader, which plans the orders and from which every gap is measured, changes only to`: the leader changes only by m (0: the best-scored tree every hour, until 2026-12-04).
- [probe_cert.py:114](../standalone/topo/runs/probe_cert.py#L114) `ROOT = 2.              # accuracy weights: a moved meter whose cabinet-scale path changes counts this much, any other 1`: recorded in `run_switches` only (a_R = 1 here).
- [probe_cert.py:115](../standalone/topo/runs/probe_cert.py#L115) `PASSIVE_HOURS = 168    # PI = "week": the passive hours of pi_R (a week)`: recorded only (PI = "week" is not the default).
- [probe_cert.py:116](../standalone/topo/runs/probe_cert.py#L116) ``NEW_LINE_KIDS = 5      # MIQP's best new line there (`new_lines`; 2026-12-01, the user: test it). Seed 81, M2p_1, 6 + 1: the``: nodes with 5 or more children get a "new line" question (`new_lines`).
- [probe_cert.py:119](../standalone/topo/runs/probe_cert.py#L119) `SECONDS = node_probe2.SECONDS`: 60 s: the limit of the day's node MIQPs and flip tests.

### cabinet_lines ([probe_cert.py:123](../standalone/topo/runs/probe_cert.py#L123))


- [probe_cert.py:126](../standalone/topo/runs/probe_cert.py#L126) `return [L for L in tree if sum(set(C) < set(L) for C in tree) >= 2]`: a cabinet line holds two or more lines. Algorithm 1 certifies these; the probing questions include their certificate's alternatives.

### alternatives ([probe_cert.py:129](../standalone/topo/runs/probe_cert.py#L129))

Local alternatives include single-leaf moves across L, removal, and changes to its child union. The cabinet certificate
tests metered-leaf moves and bounds the competing unions; probing may also move the unmetered load.

- [probe_cert.py:134](../standalone/topo/runs/probe_cert.py#L134) `out = {("load" if i == n else f"meter {i}"): T for i, (_, _, T) in meter_moves(model, tree, n, cross=L).items()}`: each leaf's best move into or out of L (the load's too, when modelled).
- [probe_cert.py:137](../standalone/topo/runs/probe_cert.py#L137) `parent = min((C for C in fam if set(L) < set(C)), key=len)`: L's node: the smallest line (or the root) above L.
- [probe_cert.py:138](../standalone/topo/runs/probe_cert.py#L138) `kids = list(children(fam, model.leaves)[parent])`: that node's children with L removed.
- [probe_cert.py:139](../standalone/topo/runs/probe_cert.py#L139) `chosen = {a for a, kid in enumerate(kids) if set(kid) <= set(L)}`: the children L is the union of.
- [probe_cert.py:140](../standalone/topo/runs/probe_cert.py#L140) `out["none"] = rest`: L removed.
- [probe_cert.py:142](../standalone/topo/runs/probe_cert.py#L142) `S = chosen ^ {a}`: one child added to or taken from L ...
- [probe_cert.py:143](../standalone/topo/runs/probe_cert.py#L143) `if 2 <= len(S) < len(kids):`: ... while it stays a proper union of 2 or more children.
- [probe_cert.py:145](../standalone/topo/runs/probe_cert.py#L145) `other = node_label(model, tree, L, seconds)["other"] if other else None`: for a cabinet candidate, include the other union found by the node solve within its time limit.

### additions ([probe_cert.py:151](../standalone/topo/runs/probe_cert.py#L151))


- [probe_cert.py:158](../standalone/topo/runs/probe_cert.py#L158) `singles = [k[0] for k in kids if len(k) == 1 and k[0] < model.n]`: the node's single-meter children.
- [probe_cert.py:161](../standalone/topo/runs/probe_cert.py#L161) `if len(combo) < len(kids) and any(up[i] > 0 for i in combo):`: a lateral of 2-4 of them that an order can test (a participant among them).

### new_lines ([probe_cert.py:166](../standalone/topo/runs/probe_cert.py#L166))


- [probe_cert.py:173](../standalone/topo/runs/probe_cert.py#L173) `if len(kids) < NEW_LINE_KIDS:`: only wide nodes (5 or more children).
- [probe_cert.py:175](../standalone/topo/runs/probe_cert.py#L175) `S = node_miqp(model, tree, kids, seconds, start=union_search(model, tree, kids))[0]`: search for a new child union; the start comes from the best child pair followed by local one-child moves.

### load_places ([probe_cert.py:181](../standalone/topo/runs/probe_cert.py#L181))


- [probe_cert.py:185](../standalone/topo/runs/probe_cert.py#L185) `if model.leaves == model.n:`: no load modelled: no place questions.
- [probe_cert.py:189](../standalone/topo/runs/probe_cert.py#L189) `for dest, T in node_probe2.meter_options(tree, model.n, model.leaves)}`: the load at the root or under any line.

### leaf_flows ([probe_cert.py:192](../standalone/topo/runs/probe_cert.py#L192))


- [probe_cert.py:198](../standalone/topo/runs/probe_cert.py#L198) `uP, uQ = balance(data["P"], data["Q"], data["Y"], data["V0sq"], data["Ppcc"], data["Qpcc"])`: the load's flow from the balance, as the score sees it.
- [probe_cert.py:199](../standalone/topo/runs/probe_cert.py#L199) `return np.column_stack([data["P"], uP]), np.column_stack([data["Q"], uQ])`: the forecast and eq. 13 use the same leaves as the model.

### questions ([probe_cert.py:202](../standalone/topo/runs/probe_cert.py#L202))

Collect distinct, laminar, one-edit rivals whose scores meet their question-specific gap thresholds.

- [probe_cert.py:212](../standalone/topo/runs/probe_cert.py#L212) `raise ValueError("questions from a crossing tree")`: crossing trees are refused.
- [probe_cert.py:216](../standalone/topo/runs/probe_cert.py#L216) `return T not in seen and laminar(T) and score(model, T)-h0 < within+more    # laminar; a crossing one dropped)`: keep a distinct, laminar candidate within the ordinary or extended placement threshold.
- [probe_cert.py:218](../standalone/topo/runs/probe_cert.py#L218) `for name, T in load_places(model, tree).items():`: the load's place questions.
- [probe_cert.py:224](../standalone/topo/runs/probe_cert.py#L224) `if not 2 <= len(L) < model.leaves:`: skip the root.
- [probe_cert.py:226](../standalone/topo/runs/probe_cert.py#L226) `for name, T in alternatives(model, tree, L, seconds, other=L in cabinets).items():`: every line's one-edit alternatives (the node MIQP's other union only at cabinet lines).
- [probe_cert.py:232](../standalone/topo/runs/probe_cert.py#L232) `meters[f"L{c} {name}"] = int(name.split()[1])`: one-meter questions also remember their meter.
- [probe_cert.py:234](../standalone/topo/runs/probe_cert.py#L234) `for name, T in additions(model, tree, up).items():`: missed laterals.
- [probe_cert.py:238](../standalone/topo/runs/probe_cert.py#L238) `for name, T in new_lines(model, tree, seconds).items():`: missed cabinet lines.

### order_cap ([probe_cert.py:245](../standalone/topo/runs/probe_cert.py#L245))


- [probe_cert.py:252](../standalone/topo/runs/probe_cert.py#L252) `return AGG_SHARE*float(f.demand(0)[0][:4*f.hours].sum(axis=1).mean())`: microgrid cases size the cap from one quarter of the pre-PV, pre-battery mean demand across the whole simulated case, including the probing days. An online installation needs this as an externally supplied reference.
- [probe_cert.py:253](../standalone/topo/runs/probe_cert.py#L253) `return AGG_SHARE*float(np.abs(data["P"]).mean(axis=0).sum())`: plain homes use one quarter of the sum of the per-meter mean absolute active powers in the available readings.

### target ([probe_cert.py:256](../standalone/topo/runs/probe_cert.py#L256))


- [probe_cert.py:259](../standalone/topo/runs/probe_cert.py#L259) `return PLACE_MARGIN if k.startswith("load") else M`: the gap at which a question is decided: m, and m + ln 50 = 8.5 for the unmetered load's place, as Algorithm 1 decides the place (the user, 2026-12-04).

### margin ([probe_cert.py:262](../standalone/topo/runs/probe_cert.py#L262))

The stop rule (step 0): the gap a question needs now, its target (m, or the place margin); until 2026-12-04 also enough
that it still had the target at the end of the day with 95% confidence if the hours left were passive (Z_DAY, dropped).

- [probe_cert.py:265](../standalone/topo/runs/probe_cert.py#L265) `E = max(rate, 0.)*hours_left`: the passive evidence expected over the hours left.
- [probe_cert.py:266](../standalone/topo/runs/probe_cert.py#L266) `return aim+max(0., Z_DAY*math.sqrt(2*E)-E)`: the aim (m; the place margin for the load's place) plus Z_DAY's downside of N(E, 2E): the aim itself with Z_DAY = 0.

### passive_rate ([probe_cert.py:269](../standalone/topo/runs/probe_cert.py#L269))


- [probe_cert.py:274](../standalone/topo/runs/probe_cert.py#L274) `fc = dict(probe.forecast(data, *leaf_flows(data, model), first_hour+h), tan=ORDER_TAN)`: the hour's forecast.
- [probe_cert.py:275](../standalone/topo/runs/probe_cert.py#L275) `pl = probe.prediction(model, trees[lead], fc)`: the leader's prediction of that hour.
- [probe_cert.py:277](../standalone/topo/runs/probe_cert.py#L277) `d, _, W = probe.separation(pl, probe.prediction(model, trees[k], fc), model.sigma2)`: eq. 13: the difference of predictions d and its weight W.
- [probe_cert.py:278](../standalone/topo/runs/probe_cert.py#L278) `rate[k] += float(d@W@d)/2/len(SAMPLE_HOURS)`: e_R(0) = q_R(0) / 2, averaged over the sample hours.

### day_estimate ([probe_cert.py:282](../standalone/topo/runs/probe_cert.py#L282))


- [probe_cert.py:290](../standalone/topo/runs/probe_cert.py#L290) `case = SimpleNamespace(model=model, lead=pred[lead], rivals={k: pred[k]}, forecast=fc, up=up, down=down,`: an order problem with question k alone.
- [probe_cert.py:292](../standalone/topo/runs/probe_cert.py#L292) `_, u, _ = shortlist_exact(case, budget)`: the best order for k over the 6 most valuable customers (exact).
- [probe_cert.py:294](../standalone/topo/runs/probe_cert.py#L294) `total += float((d+G@u)@W@(d+G@u))/2`: e_k(u) = q_k(u) / 2 with that order (G: the order's effect).
- [probe_cert.py:295](../standalone/topo/runs/probe_cert.py#L295) `return 24*total/len(SAMPLE_HOURS)`: a day's worth.

### order_rate ([probe_cert.py:298](../standalone/topo/runs/probe_cert.py#L298))


- [probe_cert.py:303](../standalone/topo/runs/probe_cert.py#L303) `return day_estimate(model, trees, lead, k, M-delta, data, first_hour, up, down, cap, budget)/24`: PHI's order rate of question k: evidence per hour when every hour orders for k alone.

### evidence ([probe_cert.py:307](../standalone/topo/runs/probe_cert.py#L307))


- [probe_cert.py:309](../standalone/topo/runs/probe_cert.py#L309) `return {k: float((d+G@u)@W@(d+G@u))/2 for k, (d, G, W) in seps.items()}`: eq. 13 for every rival under order u.

### settled_by_end ([probe_cert.py:312](../standalone/topo/runs/probe_cert.py#L312))

pi_R and phi_R (Lemma 4): the chance the gap is at least m at the end of the day.

- [probe_cert.py:318](../standalone/topo/runs/probe_cert.py#L318) `return float(gap >= aim)`: no evidence to come: the gap stays.
- [probe_cert.py:319](../standalone/topo/runs/probe_cert.py#L319) `return .5*(1+math.erf((gap+E-aim)/math.sqrt(4*E)))`: P(gap + N(E, 2E) >= aim), aim = m (the place margin for the load's place).

### odds ([probe_cert.py:322](../standalone/topo/runs/probe_cert.py#L322))


- [probe_cert.py:329](../standalone/topo/runs/probe_cert.py#L329) `g = H[k]-H[lead]`: the gap of question k.
- [probe_cert.py:333](../standalone/topo/runs/probe_cert.py#L333) `pi = settled_by_end(g, rate[k], hours, target(k))`: pi_R from the passive rate (times kappa_R, as the caller passes it), decided at the question's target.
- [probe_cert.py:334](../standalone/topo/runs/probe_cert.py#L334) `out[k] = 1./(1.+math.exp(min(50., g))), pi`: p_R = 1/(1 + exp(gap)), a two-tree weight derived from fitted scores. Its interpretation as a probability uses the model assumptions.

### probing_settles ([probe_cert.py:338](../standalone/topo/runs/probe_cert.py#L338))


- [probe_cert.py:344](../standalone/topo/runs/probe_cert.py#L344) `return {k: settled_by_end(H[k]-H[lead], reach[k], hours, target(k)) if k in reach else 1. for k in delta}`: phi_R: the same chance with the best order for R every hour left (the order rate times kappa_R).

### question_weights ([probe_cert.py:347](../standalone/topo/runs/probe_cert.py#L347))

Eq. 15's weights, recomputed every hour.

- [probe_cert.py:354](../standalone/topo/runs/probe_cert.py#L354) `phi = probing_settles(H, lead, delta, reach, hours)`: phi_R.
- [probe_cert.py:357](../standalone/topo/runs/probe_cert.py#L357) `a_r = 1.`: every question corrects one unit (a_R = one, folded).
- [probe_cert.py:358](../standalone/topo/runs/probe_cert.py#L358) `out[k] = a_r*2*p*max(0., phi[k]-pi)/n*M/max(delta[k], .1)`: w_R = 2 p_R max(0, phi_R - pi_R) m / (n max(delta_R, 0.1)): worth asking when the leader may be wrong, probing can settle it, and passivity would not.

### order ([probe_cert.py:362](../standalone/topo/runs/probe_cert.py#L362))

The hour's order (eq. 15).

- [probe_cert.py:368](../standalone/topo/runs/probe_cert.py#L368) `case = SimpleNamespace(model=model, lead=pred[lead], rivals={k: pred[k] for k in delta}, forecast=fc, up=up,`: every open question with its shortfall (now[k]["high"] = m - delta) and weight.
- [probe_cert.py:371](../standalone/topo/runs/probe_cert.py#L371) `J0, u0, _ = shortlist_exact(case, budget)`: the exact optimum over the 6 best customers (the warm start).
- [probe_cert.py:373](../standalone/topo/runs/probe_cert.py#L373) `J, u, _, bound, status = order_miqp(case, budget, seconds=ORDER_SECONDS, start=u0, gap=ORDER_GAP)`: the certified per-rival MIQP over all customers.
- [probe_cert.py:374](../standalone/topo/runs/probe_cert.py#L374) `if J0 >= J:`: keep the better of the two.
- [probe_cert.py:377](../standalone/topo/runs/probe_cert.py#L377) `return (u if J > 0 and np.any(u) else None), info`: order only when J > 0.

### cost_of ([probe_cert.py:380](../standalone/topo/runs/probe_cert.py#L380))


- [probe_cert.py:383](../standalone/topo/runs/probe_cert.py#L383) `return float(np.sum(np.where(u > 0, ps.price_up, ps.price_down)*np.abs(u)))*BASE_KW`: CNY: price_up per extra kWh, price_down per kWh of reduced consumption.

### kappa_of ([probe_cert.py:387](../standalone/topo/runs/probe_cert.py#L387))

kappa_R (step 3b): the share of the predicted evidence that arrives, either way. Inputs: S = sum of the hourly gap
changes, E = sum of the predictions, p0 = 1/2 (KAPPA_HALF) as `probe_day` starts the sums.

- [probe_cert.py:401](../standalone/topo/runs/probe_cert.py#L401) `K = np.linspace(0., 2., 401)`: the grid of kappa.
- [probe_cert.py:402](../standalone/topo/runs/probe_cert.py#L402) `base = -(K-1)**2/2-K**2*max(predicted, 0.)/4`: the prior N(1, 1) and the variance term of N(±kappa E, 2E).
- [probe_cert.py:403](../standalone/topo/runs/probe_cert.py#L403) `log_post = base+K*realised/2`: the leader is right: the gap grows by kappa E.
- [probe_cert.py:405](../standalone/topo/runs/probe_cert.py#L405) `log_post = np.logaddexp(math.log1p(-p0)+log_post, math.log(p0)+base-K*realised/2)`: mixed with "the rival is right" (the gap falls by kappa E) at weight p0.
- [probe_cert.py:407](../standalone/topo/runs/probe_cert.py#L407) `return min(1., max(KAPPA_MIN, float((w*K).sum()/w.sum())))`: the posterior mean within [0.25, 1].

### shrink ([probe_cert.py:410](../standalone/topo/runs/probe_cert.py#L410))


- [probe_cert.py:414](../standalone/topo/runs/probe_cert.py#L414) `return dict(rival, s=lead["s"]+a*(rival["s"]-lead["s"]), ds=lead["ds"]+a*(rival["ds"]-lead["ds"]))`: the rival's prediction moved toward the leader's by sqrt(kappa), so its evidence is kappa times eq. 13's.

### climb ([probe_cert.py:417](../standalone/topo/runs/probe_cert.py#L417))


- [probe_cert.py:424](../standalone/topo/runs/probe_cert.py#L424) `tree, _ = polish(model, tree, model.n, max(step, 1e-3))`: polish by moves of m or more (STEADY).
- [probe_cert.py:425](../standalone/topo/runs/probe_cert.py#L425) `trees, meters = questions(model, tree, seconds, within=M+Z_DAY**2/2, up=up)`: ordinary one-edit rivals within m, with the extended threshold for load placement; Z_DAY = 0.
- [probe_cert.py:428](../standalone/topo/runs/probe_cert.py#L428) `if best == "T" or H["T"]-H[best] < step:`: stop unless a rival is better by m ...
- [probe_cert.py:430](../standalone/topo/runs/probe_cert.py#L430) `tree = trees[best]`: use that rival as the next iteration's starting tree. At the iteration limit, the returned question set is the one built before this assignment.

### ask ([probe_cert.py:434](../standalone/topo/runs/probe_cert.py#L434))

Step 1 of the day.

- [probe_cert.py:439](../standalone/topo/runs/probe_cert.py#L439) `trees, meters, H = climb(model, tree, seconds, up)`: climb and build the questions.
- [probe_cert.py:443](../standalone/topo/runs/probe_cert.py#L443) `trees[f"led {j}"] = T`: trees that led earlier stay rivals.
- [probe_cert.py:445](../standalone/topo/runs/probe_cert.py#L445) `rate = passive_rate(model, trees, "T", [k for k in trees if k != "T"], data, first_hour)`: e_R(0) for each.
- [probe_cert.py:446](../standalone/topo/runs/probe_cert.py#L446) `trees = {k: T for k, T in trees.items() if k == "T" or H[k]-H["T"] < margin(rate[k], hours_left, target(k))}`: keep only questions not yet answered.

### probe_day ([probe_cert.py:450](../standalone/topo/runs/probe_cert.py#L450))

One probing day of 24 closed-loop hours (steps 1-3). In: the readings so far, the start tree. Out: the readings with
the day, the hourly log, the targets, the end leader.

- [probe_cert.py:457](../standalone/topo/runs/probe_cert.py#L457) `raise ValueError("crossing start tree: not a network, the day is abandoned")`: crossing start trees are refused.
- [probe_cert.py:458](../standalone/topo/runs/probe_cert.py#L458) `model, load = model_of(data)`: the gate decides whether the load is modelled ...
- [probe_cert.py:459](../standalone/topo/runs/probe_cert.py#L459) `if not load and any(max(C) >= model.n for C in tree):      # the start tree holds the load: keep it modelled`: ... and a start tree that holds it keeps it modelled all day.
- [probe_cert.py:462](../standalone/topo/runs/probe_cert.py#L462) `up, down = node_probe.participants(f)`: each meter's room up and down (kW, in pu).
- [probe_cert.py:463](../standalone/topo/runs/probe_cert.py#L463) `trees, meters, rate = ask(model, tree, data, first_hour, 24, seconds, up=up)`: step 1: the questions.
- [probe_cert.py:467](../standalone/topo/runs/probe_cert.py#L467) `cap_hour, cap_day = node_probe2.CAPS[node_probe2.ARM]      # CNY (main_cases' --budget)`: 2000 / 30000 CNY.
- [probe_cert.py:474](../standalone/topo/runs/probe_cert.py#L474) `fit = hour_fit(model, trees[lead]) if log else None             # logged only (the model check's z)`: step 3a: the model is refit every hour on all data (sigma^2 re-estimated); the last hour's fit z is logged only.
- [probe_cert.py:476](../standalone/topo/runs/probe_cert.py#L476) `prev, best = lead, min(H, key=H.get)`: the best-scored tree this hour.
- [probe_cert.py:477](../standalone/topo/runs/probe_cert.py#L477) `lead = best if H[best] < H[prev]-LEAD_MARGIN else prev          # a new leader only by LEAD_MARGIN (m)`: the leader changes only to a tree better than it by m (the user, 2026-12-04).
- [probe_cert.py:478](../standalone/topo/runs/probe_cert.py#L478) `asked = lead != "T" and H["T"]-H[lead] >= M`: the leader beats the questions' tree by m ...
- [probe_cert.py:481](../standalone/topo/runs/probe_cert.py#L481) `trees, _, rate = ask(model, trees[lead], data, first_hour, 24-h, seconds, up=up, led=led)   # were built`: ... so the questions are rebuilt from it; the sums restart.
- [probe_cert.py:486](../standalone/topo/runs/probe_cert.py#L486) `elif lead != prev:                              # a new leader within the same questions: the sums restart`: a new leader by less than m: only the sums restart (with LEAD_MARGIN below m only: the frozen day never comes here).
- [probe_cert.py:491](../standalone/topo/runs/probe_cert.py#L491) `a[0], a[1] = a[0]+H[k]-H[lead]-g, a[1]+e`: step 3b: add last hour's realised gap change and its prediction; the third entry, p0 = 0.5 (KAPPA_HALF).
- [probe_cert.py:495](../standalone/topo/runs/probe_cert.py#L495) `kappa = {k: kappa_of(*acc[k]) if k in acc else 1. for k in trees if k != lead}`: kappa_R of each question.
- [probe_cert.py:496](../standalone/topo/runs/probe_cert.py#L496) `need = {k: margin(kappa[k]*rates[lead][k], 24-h, target(k)) for k in trees if k != lead}`: step 0's margin with kappa_R: m, and the place margin for the load's place.
- [probe_cert.py:497](../standalone/topo/runs/probe_cert.py#L497) `delta = {k: need[k]-(H[k]-H[lead]) for k in need if H[k]-H[lead] < need[k]}`: the open questions and their shortfalls delta_R.
- [probe_cert.py:501](../standalone/topo/runs/probe_cert.py#L501) `u, budget = None, min(cap_hour, cap_day-spent)`: the hour's budget.
- [probe_cert.py:505](../standalone/topo/runs/probe_cert.py#L505) `felt = {lead: pred[lead], **{k: shrink(pred[lead], pred[k], kappa[k]) for k in delta}}`: predictions as the order sees them (kappa applied).
- [probe_cert.py:510](../standalone/topo/runs/probe_cert.py#L510) `have[k] = order_rate(model, trees, lead, k, delta[k], data, first_hour, up, down, cap, cap_hour)`: PHI's order rate, once per leader and question.
- [probe_cert.py:511](../standalone/topo/runs/probe_cert.py#L511) `reach = {k: kappa[k]*have[k] for k in delta}`: the order rate times kappa_R.
- [probe_cert.py:513](../standalone/topo/runs/probe_cert.py#L513) `weight = question_weights(trees, lead, H, delta, model.n, felt_rate, 24-h, reach)`: w_R this hour.
- [probe_cert.py:514](../standalone/topo/runs/probe_cert.py#L514) `u, info = order(model, felt, lead, delta, fc, up, down, cap, budget, weight)`: step 3c: the order.
- [probe_cert.py:522](../standalone/topo/runs/probe_cert.py#L522) `last = {k: (H[k]-H[lead], e[k]) for k in delta}`: remembered for next hour's calibration (eq. 13 unshrunk).
- [probe_cert.py:530](../standalone/topo/runs/probe_cert.py#L530) `data = join(data, sim.hours(first_hour+h, 1, u, None if u is None else ORDER_TAN*u))`: the simulator plays the hour with the order; the readings grow by one hour.
- [probe_cert.py:533](../standalone/topo/runs/probe_cert.py#L533) `top = min(H, key=H.get)`: the best-scored tree on all data at the day's end.
- [probe_cert.py:534](../standalone/topo/runs/probe_cert.py#L534) `lead = top if H[top] < H[lead]-LEAD_MARGIN else lead                # the day's leader changes by LEAD_MARGIN too`: the end-of-day leader: it too changes only by m.
- [probe_cert.py:539](../standalone/topo/runs/probe_cert.py#L539) `return data, log, targets, trees[lead]`: passed to `day_end`.

### run_switches ([probe_cert.py:542](../standalone/topo/runs/probe_cert.py#L542))


- [probe_cert.py:548](../standalone/topo/runs/probe_cert.py#L548) `return dict(code=code_version(), steady=True, lead_margin=LEAD_MARGIN, new_lines=True, end_climb=True, stakes=True, weights='accuracy', a_r='one', root=ROOT,`: record the code version, tracked-source dirty flag and fixed switches in the detailed rung record.
- [probe_cert.py:552](../standalone/topo/runs/probe_cert.py#L552) `refit=dict(labels=st.labels, first_votes=st.first_votes, first_seconds=st.first_seconds,`: ... with Algorithm 1's settings inside the ladder (X240 after alg2.configure).

### split_rung ([probe_cert.py:557](../standalone/topo/runs/probe_cert.py#L557))

One rung (D − k) + k on a case with D days.

- [probe_cert.py:562](../standalone/topo/runs/probe_cert.py#L562) `start = f.hours-24*k`: the passive hours.
- [probe_cert.py:563](../standalone/topo/runs/probe_cert.py#L563) `data = sim.hours(0, start)`: the simulated passive readings.
- [probe_cert.py:564](../standalone/topo/runs/probe_cert.py#L564) `tree, model, moves, _ = node_probe2.refit(data, seconds)`: Algorithm 1 on the passive readings produces the initial tree.
- [probe_cert.py:565](../standalone/topo/runs/probe_cert.py#L565) `split = dict(start=dict(**outcome(model, tree, f, seconds), moves=moves), days=[], switches=run_switches())`: the start's outcome against the truth.
- [probe_cert.py:567](../standalone/topo/runs/probe_cert.py#L567) `data, tree, day = probing_day(f, sim, data, tree, start+24*d, d+1, seconds)`: each probing day continues from the last day's tree and data.

### day_end ([probe_cert.py:573](../standalone/topo/runs/probe_cert.py#L573))

Step 4.

- [probe_cert.py:581](../standalone/topo/runs/probe_cert.py#L581) `climbed = climb(model, lead, seconds, node_probe.participants(f)[0])[0]["T"]`: the leader climbs on all data (END_CLIMB).
- [probe_cert.py:583](../standalone/topo/runs/probe_cert.py#L583) `tree, model, moves, kept = node_probe2.refit(data, seconds, prev=lead)`: run Algorithm 1 on all readings and replace the finished leader only for a score improvement strictly greater than m.

### probing_day ([probe_cert.py:587](../standalone/topo/runs/probe_cert.py#L587))


- [probe_cert.py:590](../standalone/topo/runs/probe_cert.py#L590) `data, log, targets, lead = probe_day(f, sim, data, tree, first_hour, seconds)`: the 24 hours.
- [probe_cert.py:591](../standalone/topo/runs/probe_cert.py#L591) `tree, model, moves, kept, targets["climbed"] = day_end(f, data, lead, seconds)`: the day's tree.
- [probe_cert.py:593](../standalone/topo/runs/probe_cert.py#L593) `return data, tree, dict(day=d, **outcome(model, tree, f, seconds), targets=targets, moves=moves, kept=kept,`: the day's row: the outcome, cost, order hours, homes, kWh and the hourly log.

## standalone/topo/runs/probe_order_exact.py


The hour's order (eq. 15) over the offer menu: exact enumeration (`exact`, `shortlist_exact`) and the certified
binary quadratic program (`order_miqp`). probe_cert.order calls `shortlist_exact` (6 customers) and starts
`order_miqp` (all customers) from its answer.


### Module-level lines ([probe_order_exact.py:1](../standalone/topo/runs/probe_order_exact.py#L1))


- [probe_order_exact.py:19](../standalone/topo/runs/probe_order_exact.py#L19) `HOMES = 12`: at most 12 homes in one hour's order.
- [probe_order_exact.py:20](../standalone/topo/runs/probe_order_exact.py#L20) `BATCH = 8192`: enumeration batch size.
- [probe_order_exact.py:132](../standalone/topo/runs/probe_order_exact.py#L132) `KAPPA_CONCAVE = .5    # kappa(delta, .) is concave on (0, inf) iff delta >= 1/2: kappa'' = phi(b)/(4 sqrt q) [1/q -`: kappa(delta, .) is concave in q when delta >= 1/2 (tangent cuts suffice).

### expected_gain ([probe_order_exact.py:23](../standalone/topo/runs/probe_order_exact.py#L23))

kappa(delta, q) = E min(delta, Z), Z ~ N(q/2, q), vectorised: the expected evidence of the hour counted up to the
shortfall delta (the closed form of the truncated normal mean).

- [probe_order_exact.py:27](../standalone/topo/runs/probe_order_exact.py#L27) `a = np.divide(q/2-delta, s, out=np.zeros_like(q), where=s > 0.)`: the standardised distance of the mean from delta.
- [probe_order_exact.py:28](../standalone/topo/runs/probe_order_exact.py#L28) `value = q/2-(q/2-delta)*ndtr(a)-s*np.exp(-a*a/2)/math.sqrt(2*math.pi)`: E min(delta, Z).
- [probe_order_exact.py:29](../standalone/topo/runs/probe_order_exact.py#L29) `return np.where(s > 0., value, min(delta, 0.))`: q = 0: no evidence.

### menu ([probe_order_exact.py:32](../standalone/topo/runs/probe_order_exact.py#L32))


- [probe_order_exact.py:35](../standalone/topo/runs/probe_order_exact.py#L35) `for i, a, c in probe.feasible_blocks(case.model, case.lead, case.rivals, case.forecast,`: each customer's offers (1/4 ... 4/4 of its room, up or down) that keep every tree's voltages in band, with their CNY cost ...
- [probe_order_exact.py:37](../standalone/topo/runs/probe_order_exact.py#L37) `groups[i].append((a, c))`: ... grouped by customer, with "no offer" (0, 0) first.

### predictions ([probe_order_exact.py:41](../standalone/topo/runs/probe_order_exact.py#L41))


- [probe_order_exact.py:45](../standalone/topo/runs/probe_order_exact.py#L45) `low, high = root-(ps.band[1]-ps.z*sv)**2, root-(ps.band[0]+ps.z*sv)**2`: the voltage band in y = V0^2 - V^2, tightened by z standard deviations.
- [probe_order_exact.py:47](../standalone/topo/runs/probe_order_exact.py#L47) `ys = np.concatenate([tree["y"] for tree in trees])`: every tree's predicted y for the hour ...
- [probe_order_exact.py:48](../standalone/topo/runs/probe_order_exact.py#L48) `dy = np.vstack([tree["dy"] for tree in trees])`: ... and its sensitivity to orders.

### weight ([probe_order_exact.py:52](../standalone/topo/runs/probe_order_exact.py#L52))


- [probe_order_exact.py:54](../standalone/topo/runs/probe_order_exact.py#L54) `return getattr(case, "weight", {}).get(k, 1.)`: w_R from probe_cert.question_weights (1 when none).

### exact ([probe_order_exact.py:57](../standalone/topo/runs/probe_order_exact.py#L57))

Enumerate every complete order of the menu in batches; keep the best J.

- [probe_order_exact.py:63](../standalone/topo/runs/probe_order_exact.py#L63) `total = math.prod(dims)`: the number of orders (one option per customer).
- [probe_order_exact.py:69](../standalone/topo/runs/probe_order_exact.py#L69) `terms = [(weight(case, k), M-case.now[k]["high"], *probe.separation(case.lead, rival, case.model.sigma2))`: per rival: w_R, delta_R, and eq. 13's d, G, W.
- [probe_order_exact.py:75](../standalone/topo/runs/probe_order_exact.py#L75) `allowed = ((c <= budget+1e-9)`: within the CNY budget ...
- [probe_order_exact.py:76](../standalone/topo/runs/probe_order_exact.py#L76) `& (np.abs(u).sum(1) <= case.max_total+1e-12)`: ... the power cap ...
- [probe_order_exact.py:77](../standalone/topo/runs/probe_order_exact.py#L77) `& (np.count_nonzero(u, axis=1) <= HOMES)`: ... at most 12 homes ...
- [probe_order_exact.py:78](../standalone/topo/runs/probe_order_exact.py#L78) `& (case.forecast["pcc"]+u.sum(1) <= ps.transformer))`: ... and the transformer limit.
- [probe_order_exact.py:81](../standalone/topo/runs/probe_order_exact.py#L81) `allowed = np.all((v >= low) & (v <= high), axis=1)`: every tree's voltages in band.
- [probe_order_exact.py:90](../standalone/topo/runs/probe_order_exact.py#L90) `value += ps.psi*w*(expected_gain(delta, q)-probe.kappa(delta, float(d@W@d)))`: J = psi sum_R w_R [kappa(delta_R, q_R(u)) - kappa(delta_R, q_R(0))] - cost(u).

### order_value ([probe_order_exact.py:99](../standalone/topo/runs/probe_order_exact.py#L99))


- [probe_order_exact.py:105](../standalone/topo/runs/probe_order_exact.py#L105) `gain += weight(case, k)*(probe.term(case.now[k], float(z@W@z), M, node_probe.PS.variant)`: the gross evidence value relative to no order. Used for ranking; subtract the purchase cost separately for net objective J.

### shortlist_exact ([probe_order_exact.py:110](../standalone/topo/runs/probe_order_exact.py#L110))


- [probe_order_exact.py:123](../standalone/topo/runs/probe_order_exact.py#L123) `best[i] = max(best.get(i, -math.inf), order_value(case, u))`: each customer's best single offer (before price).
- [probe_order_exact.py:124](../standalone/topo/runs/probe_order_exact.py#L124) `keep = sorted(best, key=best.get, reverse=True)[:K]`: the K = 6 most valuable customers ...
- [probe_order_exact.py:127](../standalone/topo/runs/probe_order_exact.py#L127) `case = SimpleNamespace(**{**vars(case), "up": case.up*mask, "down": case.down*mask})`: ... the others' room set to 0 ...
- [probe_order_exact.py:128](../standalone/topo/runs/probe_order_exact.py#L128) `j, u, c, *_ = exact(case, budget)`: ... and the exact optimum over them.

### kappa_slope ([probe_order_exact.py:136](../standalone/topo/runs/probe_order_exact.py#L136))


- [probe_order_exact.py:139](../standalone/topo/runs/probe_order_exact.py#L139) `return .5*ndtr(b)-math.exp(-b*b/2)/math.sqrt(2*math.pi)/(2*math.sqrt(q))`: d kappa / d q, for the tangent cuts.

### kappa_bends ([probe_order_exact.py:142](../standalone/topo/runs/probe_order_exact.py#L142))


- [probe_order_exact.py:147](../standalone/topo/runs/probe_order_exact.py#L147) `return max(1-r, 0.)**2, (1+r)**2`: for delta < 1/2: kappa is convex between these two q and concave outside.

### kappa_upper ([probe_order_exact.py:150](../standalone/topo/runs/probe_order_exact.py#L150))

A piecewise-linear upper bound of kappa(delta, .) for delta < 1/2, exact at the touch points: tangents on the concave
parts, chords on the convex part.

- [probe_order_exact.py:175](../standalone/topo/runs/probe_order_exact.py#L175) `pts = tangents(left)+[(t, f(t)) for t in mid[1:]]+tangents(right)[1:]`: the breakpoints.

### order_miqp ([probe_order_exact.py:179](../standalone/topo/runs/probe_order_exact.py#L179))

One binary per offer defines the order; the squared separation for each rival is quadratic in the binaries. Tangent or
piecewise-linear bounds on each rival's evidence give an upper bound on the net objective. Up to 12 refinement rounds
use the remaining solver time and the configured gap target.

- [probe_order_exact.py:208](../standalone/topo/runs/probe_order_exact.py#L208) `x = m.addMVar(N, vtype=gp.GRB.BINARY)`: one binary per offer.
- [probe_order_exact.py:211](../standalone/topo/runs/probe_order_exact.py#L211) `m.addConstr(gp.quicksum(x[k] for k, o in enumerate(offers) if o[0] == i) <= 1)`: at most one offer per customer.
- [probe_order_exact.py:212](../standalone/topo/runs/probe_order_exact.py#L212) `m.addConstr(x.sum() <= HOMES*buy[0])`: at most 12 homes; `buy` is 1 when anything is bought.
- [probe_order_exact.py:213](../standalone/topo/runs/probe_order_exact.py#L213) `m.addConstr(cost@x <= budget)`: the hour's CNY budget.
- [probe_order_exact.py:214](../standalone/topo/runs/probe_order_exact.py#L214) `m.addConstr(np.abs(P).sum(0)@x <= case.max_total)`: the power cap.
- [probe_order_exact.py:215](../standalone/topo/runs/probe_order_exact.py#L215) `m.addConstr(P.sum(0)@x <= ps.transformer-case.forecast["pcc"])`: the transformer.
- [probe_order_exact.py:220](../standalone/topo/runs/probe_order_exact.py#L220) `m.addConstr(D@x-B@buy >= low-y-big)        # the band binds only when something is bought`: the voltage band (big-M, so ordering nothing is always allowed).
- [probe_order_exact.py:227](../standalone/topo/runs/probe_order_exact.py#L227) `delta = M-case.now[k_name]["high"]`: the rival's shortfall delta_R.
- [probe_order_exact.py:234](../standalone/topo/runs/probe_order_exact.py#L234) `m.addConstr(t <= delta)`: evidence counts up to the shortfall.
- [probe_order_exact.py:238](../standalone/topo/runs/probe_order_exact.py#L238) `m.addConstr(q <= c0+lin@x+x@H@x)`: delta >= 1/2: q at most the quadratic (kappa increasing, so the solver sets it equal) ...
- [probe_order_exact.py:240](../standalone/topo/runs/probe_order_exact.py#L240) `m.addConstr(t <= probe.kappa(delta, qk)+kappa_slope(delta, qk)*(q-qk))`: ... and tangent cuts at 40 points.
- [probe_order_exact.py:246](../standalone/topo/runs/probe_order_exact.py#L246) `pwl = [grid, up, top, m.addGenConstrPWL(q, up, *kappa_upper(delta, grid, top))]`: delta < 1/2: the piecewise-linear bound.
- [probe_order_exact.py:248](../standalone/topo/runs/probe_order_exact.py#L248) `obj = obj+ps.psi*weight(case, k_name)*t`: psi w_R t_R ...
- [probe_order_exact.py:250](../standalone/topo/runs/probe_order_exact.py#L250) `m.setObjective(obj-base, gp.GRB.MAXIMIZE)`: ... minus cost and the no-order value: J's upper model.
- [probe_order_exact.py:256](../standalone/topo/runs/probe_order_exact.py#L256) `x.Start = x0`: the warm start (the shortlist's order).
- [probe_order_exact.py:260](../standalone/topo/runs/probe_order_exact.py#L260) `m.Params.TimeLimit = max(1., seconds-(time.perf_counter()-t0))`: allocate the remaining solver budget, with a one-second minimum per refinement. Shortlist enumeration and construction are timed separately from this loop.
- [probe_order_exact.py:268](../standalone/topo/runs/probe_order_exact.py#L268) `if t.X <= probe.kappa(delta, qs)+1e-6:`: the bound is already exact at this solution for this rival.
- [probe_order_exact.py:271](../standalone/topo/runs/probe_order_exact.py#L271) `m.addConstr(t <= probe.kappa(delta, qs)+kappa_slope(delta, qs)*(q-qs))`: else add a touch point there.
- [probe_order_exact.py:277](../standalone/topo/runs/probe_order_exact.py#L277) `if not added:`: the envelope agrees with this incumbent within the refinement tolerance. The difference between the final upper bound and rescored J determines the certified precision for the finite menu.
- [probe_order_exact.py:286](../standalone/topo/runs/probe_order_exact.py#L286) `J = order_value(case, u)-c if sel.any() else 0.`: the order rescored with the true kappa.
- [probe_order_exact.py:289](../standalone/topo/runs/probe_order_exact.py#L289) `return J, u, c, max(float(m.ObjBound), J), status`: J, the order, its cost, the bound, the status.

## standalone/topo/method/probe.py


The probing day's physics and evidence: the hour's forecast, each tree's prediction of that hour (and of an order's
effect), eq. 13's separation, kappa (Lemma 4), and the offer menu within the voltage band. The module docstring
describes the draft's earlier day (v16); probe_cert uses only the functions below and `ProbeSettings`.


### ProbeSettings ([probe.py:38](../standalone/topo/method/probe.py#L38))


- [probe.py:40](../standalone/topo/method/probe.py#L40) `psi: float = 5.              # CNY per half-BIC unit; PLACEHOLDER until the knee of the cost-coverage curve`: class default. The standalone's alg2.configure sets psi = 20000 / m CNY per unit of evidence.
- [probe.py:42](../standalone/topo/method/probe.py#L42) `price_up: float = 1.2        # CNY per kWh of extra consumption`: the price of an order up ...
- [probe.py:43](../standalone/topo/method/probe.py#L43) `price_down: float = 4.       # CNY per kWh of reduced consumption`: ... and down.
- [probe.py:46](../standalone/topo/method/probe.py#L46) `band: tuple = (.96, 1.035)   # pu, for the leader and every rival`: every tree's predicted voltages stay in this band ...
- [probe.py:47](../standalone/topo/method/probe.py#L47) `z: float = 2.33`: ... with z sigma_V of margin.
- [probe.py:48](../standalone/topo/method/probe.py#L48) `transformer: float = 1.      # rating, in base powers`: PCC power + order at most this.
- [probe.py:51](../standalone/topo/method/probe.py#L51) `sizes: int = 4`: each offer is 1/4 ... 4/4 of the feasible size.

### Module-level lines ([probe.py:1](../standalone/topo/method/probe.py#L1))


- [probe.py:55](../standalone/topo/method/probe.py#L55) `RB_MAX = .1     # pu (0.08 ohm at 0.4 kV, 200 kVA): the largest r + x tan(phi) an order's predicted effect may use. A`: cap each line's r + x tan(phi) at 0.1 pu when predicting the effect of an order. The impedance fit and tree score use the fitted coefficients.

### kappa ([probe.py:67](../standalone/topo/method/probe.py#L67))


- [probe.py:72](../standalone/topo/method/probe.py#L72) `a = (q/2-delta)/s`: Z ~ N(q/2, q) standardised at delta.
- [probe.py:74](../standalone/topo/method/probe.py#L74) `return q/2-(q/2-delta)*cdf-s*pdf`: E min(delta, Z): the expected evidence of the hour, counted up to the shortfall delta.

### forecast ([probe.py:77](../standalone/topo/method/probe.py#L77))


- [probe.py:79](../standalone/topo/method/probe.py#L79) `rows = slice(hour % 24, None, 24)`: the same clock hour on every day so far.
- [probe.py:80](../standalone/topo/method/probe.py#L80) `return dict(p=fp[rows].mean(0)-fp.mean(0), q=fq[rows].mean(0)-fq.mean(0), v0sq=data["V0sq"][rows].mean(),`: the hour's centred flows (as the model centres them), V0^2 and PCC power: their means at that clock hour.

### prediction ([probe.py:84](../standalone/topo/method/probe.py#L84))

A fitted tree's prediction of the forecast hour: the score's weighted prediction s and its change per pu of order
ds; the voltages y and their change dy (for the band); and s's covariance from the fitted parameters.

- [probe.py:91](../standalone/topo/method/probe.py#L91) `theta = fit.rss(fam)[1]`: the tree's fitted r and x (bounded least squares).
- [probe.py:97](../standalone/topo/method/probe.py#L97) `W = Zm-model.gamma*Zm.mean(1, keepdims=True)                  # the meters' weights after S, as in Model.gram`: the model's centring S.
- [probe.py:99](../standalone/topo/method/probe.py#L99) `Phi = 2*np.hstack([W.T*flow_p, W.T*flow_q])                    # n x 2k: 2 P r + 2 Q x, as in Model.gram`: the regressors of the hour.
- [probe.py:101](../standalone/topo/method/probe.py#L101) `free = np.flatnonzero((theta > 1e-9) & (theta < BOUND-1e-9))`: parameters at a bound are held fixed ...
- [probe.py:103](../standalone/topo/method/probe.py#L103) `cov[np.ix_(free, free)] = np.linalg.pinv(fit.G[np.ix_(free, free)])   # G = F'F / sigma2`: ... the others' covariance.
- [probe.py:104](../standalone/topo/method/probe.py#L104) `rb = r+fc.get("tan", 0.)*x          # a block's lines: r, plus x tan(phi) when the block draws Q at tan(phi) of its P`: an order's effect through each line ...
- [probe.py:105](../standalone/topo/method/probe.py#L105) `rb = np.minimum(rb, RB_MAX)         # an order's predicted response through a line at most RB_MAX (see RB_MAX)`: ... capped.
- [probe.py:106](../standalone/topo/method/probe.py#L106) `return dict(s=Phi@theta, ds=2*(W.T*rb)@Zm, y=fc["ybar"]+2*Zm.T@(r*flow_p+x*flow_q), dy=2*(Zm.T*rb)@Zm,`: s, ds, y, dy.

### separation ([probe.py:110](../standalone/topo/method/probe.py#L110))


- [probe.py:112](../standalone/topo/method/probe.py#L112) `Sigma = sigma2*np.eye(len(lead["s"]))+.5*lead["cov"]+.5*rival["cov"]`: the noise of the difference: the meters' sigma^2 plus half of each tree's parameter covariance.
- [probe.py:113](../standalone/topo/method/probe.py#L113) `return lead["s"]-rival["s"], lead["ds"]-rival["ds"], np.linalg.inv(Sigma)`: eq. 13: q(u) = (d + G u)' W (d + G u).

### term ([probe.py:116](../standalone/topo/method/probe.py#L116))


- [probe.py:121](../standalone/topo/method/probe.py#L121) `return kappa(m-e, q)`: one question's expected evidence towards m (T0), e = its "high" (m - delta).

### band_interval ([probe.py:124](../standalone/topo/method/probe.py#L124))


- [probe.py:128](../standalone/topo/method/probe.py#L128) `y_low, y_high = fc["v0sq"]-(ps.band[1]-ps.z*sv)**2, fc["v0sq"]-(ps.band[0]+ps.z*sv)**2`: the band in y.
- [probe.py:136](../standalone/topo/method/probe.py#L136) `if np.any((fixed < y_low) | (fixed > y_high)):`: a meter the order cannot move is already out of band: no offer.
- [probe.py:139](../standalone/topo/method/probe.py#L139) `low, high = max(low, np.minimum(a, b).max(initial=0.)), min(high, np.maximum(a, b).min(initial=math.inf))`: the sizes that keep every tree's every meter in band.

### feasible_ranges ([probe.py:143](../standalone/topo/method/probe.py#L143))


- [probe.py:148](../standalone/topo/method/probe.py#L148) `high = min(high, room, budget/(base_kw*price), ps.transformer-fc["pcc"] if sign > 0 else math.inf)`: also within the meter's room, the budget and the transformer.

### feasible_blocks ([probe.py:153](../standalone/topo/method/probe.py#L153))


- [probe.py:157](../standalone/topo/method/probe.py#L157) `a = low+(high-low)*k/ps.sizes`: the four offer sizes ...
- [probe.py:159](../standalone/topo/method/probe.py#L159) `yield i, sign*a, base_kw*price*a`: ... with their CNY cost.

## standalone/topo/runs/node_probe.py


The participants and the prices (from the study's N4 test; the docstring is that test's).


### Module-level lines ([node_probe.py:1](../standalone/topo/runs/node_probe.py#L1))


- [node_probe.py:36](../standalone/topo/runs/node_probe.py#L36) `VALUE = 2000.                       # CNY per resolved question (earlier study's locked value)`: value per resolved question in the earlier N4 experiment.
- [node_probe.py:37](../standalone/topo/runs/node_probe.py#L37) `PS = probe.ProbeSettings(psi=VALUE/M)`: the N4 module initializes psi = 2000 / m; alg2.configure replaces it with 20000 / m for the standalone run.
- [node_probe.py:38](../standalone/topo/runs/node_probe.py#L38) `SHARE, FLEX_KW = .4, 3.`: ordinary households are drawn independently with probability 0.4, each selected household offering 3 kW up or down.

### participants ([node_probe.py:41](../standalone/topo/runs/node_probe.py#L41))


- [node_probe.py:46](../standalone/topo/runs/node_probe.py#L46) `room = f.mg_room()/BASE_KW`: M-case headroom is a fixed share of rated battery power in each direction. Orders are added to precomputed net loads; their effects on state of charge do not propagate to later hours.
- [node_probe.py:48](../standalone/topo/runs/node_probe.py#L48) `rng = np.random.default_rng([20261128, 5, f.n, f.seed])`: A cases: a fixed draw per case ...
- [node_probe.py:49](../standalone/topo/runs/node_probe.py#L49) `room = np.where(rng.random(f.n) < SHARE, FLEX_KW/BASE_KW, 0.)`: each selected home receives 3 kW of headroom. The realized share varies by draw.
- [node_probe.py:51](../standalone/topo/runs/node_probe.py#L51) `room[f.singles()] = np.maximum(room[f.singles()], f.single_flex_kw/BASE_KW)`: with single_flex_kw, the single connections take part too.

### band_ok ([node_probe.py:55](../standalone/topo/runs/node_probe.py#L55))


- [node_probe.py:60](../standalone/topo/runs/node_probe.py#L60) `if fc["pcc"]+u.sum() > PS.transformer:`: the transformer.
- [node_probe.py:62](../standalone/topo/runs/node_probe.py#L62) `return all(np.all((t["y"]+t["dy"]@u >= lo) & (t["y"]+t["dy"]@u <= hi)) for t in preds)`: every tree's voltages in band under order u.

## standalone/topo/method/mast.py


MAST accuracy, the accuracy reported first in every table: the share of meters that a largest common induced
topology of the found and the true tree keeps (root-preserving maximum agreement subtree). cases.accuracy and the
study's main_cases.mast_metrics call `metrics`.


### clusters ([mast.py:34](../standalone/topo/method/mast.py#L34))


- [mast.py:41](../standalone/topo/method/mast.py#L41) `S = frozenset(i for i in C if 0 <= i < n)`: a line restricted to the meters (the load leaf n dropped).
- [mast.py:42](../standalone/topo/method/mast.py#L42) `if len(S) >= 2 and S != V:`: leaves and the root are implicit.
- [mast.py:47](../standalone/topo/method/mast.py#L47) `raise ValueError("not laminar: two downstream sets cross")`: only trees are compared.

### _tree ([mast.py:51](../standalone/topo/method/mast.py#L51))


- [mast.py:54](../standalone/topo/method/mast.py#L54) `s0 = n`: the auxiliary leaf that keeps the physical root ...
- [mast.py:55](../standalone/topo/method/mast.py#L55) `root = frozenset(range(n)) | {s0}`: ... under the root.
- [mast.py:62](../standalone/topo/method/mast.py#L62) `parent = next(C for C in inner if u < C)`: each node's parent: the smallest set above it.
- [mast.py:64](../standalone/topo/method/mast.py#L64) `order = sorted(nodes, key=lambda u: (len(u), sorted(u)))`: children before parents (for the dynamic programme).

### agreement ([mast.py:68](../standalone/topo/method/mast.py#L68))

Steel and Warnow's dynamic programme: F(u, v), the largest retained weight of an agreement subtree of the subtrees
at u and v.

- [mast.py:75](../standalone/topo/method/mast.py#L75) `w = lambda i: n+1 if i == s0 else 1`: meters weigh 1, s0 weighs n + 1, so every optimum keeps s0.
- [mast.py:82](../standalone/topo/method/mast.py#L82) `if not common:`: disjoint subtrees agree on nothing.
- [mast.py:87](../standalone/topo/method/mast.py#L87) `F[u, v], how[u, v] = w(i), ("leaf", i)`: two leaves with the same label.
- [mast.py:91](../standalone/topo/method/mast.py#L91) `if F[a, v] > best:`: u's subtree restricted to one child ...
- [mast.py:94](../standalone/topo/method/mast.py#L94) `if F[u, b] > best:`: ... or v's ...
- [mast.py:100](../standalone/topo/method/mast.py#L100) `rows, cols = linear_sum_assignment(W, maximize=True)`: ... or the exact maximum-weight matching of their children.
- [mast.py:121](../standalone/topo/method/mast.py#L121) `S = kept(r1, r2) - {s0}`: the kept meters, traced back.
- [mast.py:122](../standalone/topo/method/mast.py#L122) `distance = 2*n+1-F[r1, r2]`: D = the least number of meters to delete from both trees so they agree.

### metrics ([mast.py:128](../standalone/topo/method/mast.py#L128))


- [mast.py:134](../standalone/topo/method/mast.py#L134) `mast_accuracy=1-d/n if n else 1.)`: MAST accuracy = 1 - D / n.

## standalone/topo/cases/edp.py



### Module-level lines ([edp.py:1](../standalone/topo/cases/edp.py#L1))


- [edp.py:20](../standalone/topo/cases/edp.py#L20) `OUT = Path(__import__("os").environ.get("STANDALONE_DATA", Path(__file__).resolve().parents[2]/"data"))/"edp_profiles.npz"   # standalone/data (setup_data.py)`: the EDP load profiles (real Spanish homes, CC BY 4.0), written by setup_data.py.

### load_pool ([edp.py:23](../standalone/topo/cases/edp.py#L23))


- [edp.py:26](../standalone/topo/cases/edp.py#L26) `keep = z["pool"] == name`: the development or the test pool (split by transformer).
- [edp.py:27](../standalone/topo/cases/edp.py#L27) `return z["p_kw"][keep], z["transformer"][keep]`: customers x 481 hourly kW, and each one's transformer.

## standalone/topo/cases/physics.py


The simulator's physics: AC power flow of the radial feeder and the meters' errors. Every reading the identifiers see
comes from here; their linear model is never used to make data.


### radial_order ([physics.py:14](../standalone/topo/cases/physics.py#L14))


- [physics.py:19](../standalone/topo/cases/physics.py#L19) `if len(active) != len(buses)-1:`: radial: one line fewer than buses.
- [physics.py:27](../standalone/topo/cases/physics.py#L27) `for child, edge in sorted(adjacency[bus], key=lambda value: value[0]):`: breadth-first from the root ...
- [physics.py:32](../standalone/topo/cases/physics.py#L32) `parent[child], incoming[child] = bus, edge`: ... each bus's parent and the line into it.

### power_flow ([physics.py:39](../standalone/topo/cases/physics.py#L39))

Backward/forward sweep, constant-power loads, per unit.

- [physics.py:49](../standalone/topo/cases/physics.py#L49) `load[:, at[label]] += p[:, k]+1j*q[:, k]`: each meter's load at its bus.
- [physics.py:51](../standalone/topo/cases/physics.py#L51) `load[:, at[extra[0]]] += extra[1]+1j*extra[2]`: the unmetered load at its bus.
- [physics.py:55](../standalone/topo/cases/physics.py#L55) `current = np.conj(load/v)`: each bus's load current ...
- [physics.py:57](../standalone/topo/cases/physics.py#L57) `current[:, at[parent[b]]] += current[:, at[b]]`: ... summed upstream (backward sweep).
- [physics.py:60](../standalone/topo/cases/physics.py#L60) `new[:, at[b]] = new[:, at[parent[b]]]-z[b]*current[:, at[b]]`: voltage drops downstream (forward sweep).
- [physics.py:65](../standalone/topo/cases/physics.py#L65) `return order, np.abs(v), v[:, 0]*np.conj(current[:, 0]), np.abs(current)`: |V| at every bus and S at the PCC.

### Meters ([physics.py:69](../standalone/topo/cases/physics.py#L69))

Each case's meters: fixed gain errors drawn once, and noise on every reading. The simulator uses only the gains drawn here: node_study.Meters takes them (with the case's v_noise, which E6 changes) and adds each hour's noise from that hour's own stream, so runs of any length pair hour by hour. `read` is the case library's original, kept as copied.


### Meters.__init__ ([physics.py:74](../standalone/topo/cases/physics.py#L74))


- [physics.py:75](../standalone/topo/cases/physics.py#L75) `rng = np.random.default_rng(np.random.SeedSequence([20261125, 14, *seed_key]))`: one draw per case.
- [physics.py:77](../standalone/topo/cases/physics.py#L77) `self.v_gain, self.v0_gain = v_gain*rng.normal(size=n), v_gain*rng.normal()`: voltage gain errors (0.05%).
- [physics.py:78](../standalone/topo/cases/physics.py#L78) `self.p_gain, self.q_gain = pq_gain*rng.normal(size=n), pq_gain*rng.normal(size=n)`: P, Q gain errors (0.3%).

### Meters.read ([physics.py:82](../standalone/topo/cases/physics.py#L82))


- [physics.py:84](../standalone/topo/cases/physics.py#L84) `return dict(P=p*(1+self.p_gain+noise(p, self.pq_noise)), Q=q*(1+self.q_gain+noise(q, self.pq_noise)),`: readings = truth x (1 + gain + noise): P, Q (0.5% noise) ...
- [physics.py:85](../standalone/topo/cases/physics.py#L85) `V=v*(1+self.v_gain+noise(v, self.v_noise)), V0=v0*(1+self.v0_gain+noise(v0, self.v_noise)),`: ... V and V0 (0.05%) ...
- [physics.py:86](../standalone/topo/cases/physics.py#L86) `Ppcc=s_pcc.real*(1+self.pcc_gain[0]+noise(v0, self.pq_noise)),`: ... and the PCC power.

### hourly ([physics.py:90](../standalone/topo/cases/physics.py#L90))


- [physics.py:92](../standalone/topo/cases/physics.py#L92) `return a.reshape(len(a)//4, 4, *a.shape[1:]).mean(axis=1)`: 15-minute slots averaged to hours.

## standalone/alg1.py


Algorithm 1 as one function, each block one line of Algorithm 1 in algorithms.tex. Same flow as the study's
main_cases.one with arm X240 (check_equivalence.py, check 6, compares the trees). Flow: readings → gate → model →
builders → pool → first tree → passes (line generation, selection, swaps) → end steps (finish, prune, decided) →
certificate → the load's place.


### Module-level lines ([alg1.py:1](../standalone/alg1.py#L1))


- [alg1.py:31](../standalone/alg1.py#L31) `PROPOSED = dict(first_votes=3, first_seconds=900., rounds=8, until_stable=True, select_loop=True, labels=False,`: the proposed settings (= the study's arm X240; check 3 compares them field by field): pool lines with 3 or more builder votes, 900 s for the first tree MIQP, at most 8 passes until stable, selection inside each pass, no labels ...
- [alg1.py:32](../standalone/alg1.py#L32) `evidence=False, node_gamma=.5, node_swap=True, node_warm=True, node_seconds=240., short_seconds=60,`: ... the wide-node price gamma 0.5, swaps at nodes, warm starts, 240 s per node MIQP, 60 s per pass solve.

### settings ([alg1.py:36](../standalone/alg1.py#L36))


- [alg1.py:38](../standalone/alg1.py#L38) `return replace(Settings(), **PROPOSED)`: identify.Settings with the proposed values.

### algorithm1 ([alg1.py:41](../standalone/alg1.py#L41))


- [alg1.py:56](../standalone/alg1.py#L56) `u = balance(P, Q, Y, V0sq, data["Ppcc"], data["Qpcc"])`: line 1, the gate: u = PCC power - the meters' power - losses ...
- [alg1.py:58](../standalone/alg1.py#L58) `load = abs(share) >= st.gate`: ... the load is modelled (leaf n) when its mean is at least 1% of the metered mean.
- [alg1.py:63](../standalone/alg1.py#L63) `model = Model(P, Q, Y, V0sq, u, st.lam, p_s=st.p_s)`: line 2: the model and its score H(T), p_s = 2 on every feeder (folded).
- [alg1.py:67](../standalone/alg1.py#L67) `trees = builder_trees(P, Q, Y, V0sq, u)`: line 3: the nine builders' trees.
- [alg1.py:68](../standalone/alg1.py#L68) `votes = Counter(C for t in trees for C in set(canonical(t)))`: each line's votes.
- [alg1.py:72](../standalone/alg1.py#L72) `pool = canonical(C for C in canonical(C for t in trees for C in t) if votes[C] >= st.first_votes)`: line 4: the pool (3 or more votes).
- [alg1.py:75](../standalone/alg1.py#L75) `pool, starts = with_load(pool, n), [frozenset(place_load(model, t)[0]) for t in trees]`: with the load: each line with and without it; the builder trees with the load at its best place as starts.
- [alg1.py:78](../standalone/alg1.py#L78) `T, first = solve(model, pool, list(dict.fromkeys(starts)), st.first_seconds or seconds, st)`: lines 5-6: local search, then the tree MIQP over the pool (900 s).
- [alg1.py:81](../standalone/alg1.py#L81) `for k in range(st.rounds):                        # Alg. 1, line 7: at most R = 8 passes`: the passes.
- [alg1.py:87](../standalone/alg1.py#L87) `T, pinfo = price(model, T, start_lines, [], seconds, st)`: lines 9-11: line generation (node MIQPs, 240 s) and the selection (tree MIQP over the pass's lines, 60 s).
- [alg1.py:89](../standalone/alg1.py#L89) `T, sinfo = swaps(model, T, [], st)`: line 12: swaps at nodes.
- [alg1.py:95](../standalone/alg1.py#L95) `if set(canonical(T)) == Tk:                   # Alg. 1, line 13: a pass that changes nothing ends the loop`: stop when stable.
- [alg1.py:101](../standalone/alg1.py#L101) `T = [tuple(C) for C in finish(model, [tuple(C) for C in canonical(T)], st.node_seconds)[0]]`: line 14: root swap (node MIQP, 240 s since the 2026-12-04 fix) and polish.
- [alg1.py:102](../standalone/alg1.py#L102) `T = [tuple(C) for C in prune(model, T)[0]]`: line 15: prune.
- [alg1.py:103](../standalone/alg1.py#L103) `T = [tuple(C) for C in decided(model, T)[0]]`: line 16: the decided tree.
- [alg1.py:106](../standalone/alg1.py#L106) `certified = {str(list(L)): certify(model, T, L, n, certificate_seconds) for L in cabinet_lines(T)}`: line 17: the certificate of every cabinet line (60 s flip tests).
- [alg1.py:110](../standalone/alg1.py#L110) `place = None if not load else dict(share=share, **load_place(model, T),`: line 18: the load's place, its gap (decided at m + ln 50 = 8.5) and its evidence.
- [alg1.py:112](../standalone/alg1.py#L112) `return dict(tree=[list(C) for C in meter_lines(T, n)[0]], lines=[list(C) for C in canonical(T)],`: line 19: the tree on meters, the lines with the load, the certificates.

## standalone/alg2.py


Algorithm 2's driver: sets the day's inputs as the study's main_cases.probe_settings does, then runs probe_cert.


### Module-level lines ([alg2.py:1](../standalone/alg2.py#L1))


- [alg2.py:34](../standalone/alg2.py#L34) `BUDGET = (12, 2000., 30000., 20000.)   # homes per order, CNY per hour, CNY per day, CNY per decided question (psi =`: the study's --budget 12,2000,30000,20000.

### configure ([alg2.py:38](../standalone/alg2.py#L38))


- [alg2.py:46](../standalone/alg2.py#L46) `probe_order_exact.HOMES = int(homes)`: 12 homes per order.
- [alg2.py:47](../standalone/alg2.py#L47) `node_probe2.CAPS[node_probe2.ARM] = (float(hour), float(day))`: 2000 CNY per hour, 30000 per day.
- [alg2.py:48](../standalone/alg2.py#L48) `node_probe.PS = probe.ProbeSettings(psi=float(value)/node_probe.M)`: psi = 20000 / m.
- [alg2.py:49](../standalone/alg2.py#L49) `node_probe2.KEEP_MARGIN = node_probe2.PREV_POLISH = node_probe2.M`: the day's tree changes only by m.
- [alg2.py:50](../standalone/alg2.py#L50) `node_probe2.ST = settings()                 # Algorithm 1 at the ladder's start and each day's end (refit)`: X240 inside the ladder.

### day ([alg2.py:56](../standalone/alg2.py#L56))


- [alg2.py:60](../standalone/alg2.py#L60) `return probe_cert.probing_day(f, sim, data, tree, first_hour, 1)`: one probing day and its end.

### ladder ([alg2.py:63](../standalone/alg2.py#L63))


- [alg2.py:70](../standalone/alg2.py#L70) `return dict(probe_cert.split_rung(f, k), settings=info)`: the rung (D - k) + k on the case's D days (5 + 1 by default).

## standalone/cases.py


The case set and the measures. Rows from run_case/run_all are scored here; MAST accuracy first.


### Module-level lines ([cases.py:1](../standalone/cases.py#L1))


- [cases.py:24](../standalone/cases.py#L24) `DEV_SEEDS, CONFIRM_SEEDS = (81, 82, 83), (91, 92)`: development and confirmation seeds.

### case ([cases.py:27](../standalone/cases.py#L27))


- [cases.py:33](../standalone/cases.py#L33) `f = mc.make_main(layout, seed, draw, pool)`: the study's main case (layout, seed, draw).
- [cases.py:35](../standalone/cases.py#L35) `f = replace(f, hidden=tuple(hidden))`: E5: an unmetered load (place, share, kind).
- [cases.py:36](../standalone/cases.py#L36) `return f if 24*days == f.hours else replace(f, hours=24*days)`: a case of fewer days: the first days of the same data (6 for the 5 + 1 rung).

### case_set ([cases.py:39](../standalone/cases.py#L39))


- [cases.py:40](../standalone/cases.py#L40) `return [(layout, seed, draw) for seed in seeds for layout in layouts for draw in draws]`: every case.

### readings ([cases.py:43](../standalone/cases.py#L43))


- [cases.py:45](../standalone/cases.py#L45) `return Simulator(f).hours(0, 24*days)`: the first requested number of days of simulated readings (default 8).

### meters_only ([cases.py:48](../standalone/cases.py#L48))


- [cases.py:50](../standalone/cases.py#L50) `return [tuple(C) for C in canonical(g for g in (tuple(i for i in C if i < n) for C in lines) if len(g) >= 2)]`: lines restated on the meters.

### accuracy ([cases.py:53](../standalone/cases.py#L53))


- [cases.py:64](../standalone/cases.py#L64) `m = mc.mast_metrics([C for C in T if len(C) < f.n], f)`: MAST accuracy (the first measure).
- [cases.py:67](../standalone/cases.py#L67) `right=round(mc.right_paths(T, f)[0]/f.n, 4),`: right path: meters whose whole set of lines is right.
- [cases.py:68](../standalone/cases.py#L68) `behind=None if not behind else round(mc.right_paths(T, f, behind)[0]/len(behind), 4),`: the same behind true cabinet lines.
- [cases.py:69](../standalone/cases.py#L69) `cabinets=len(cabs), found=sum(L in set(T) for L in cabs), certified=sum(L in cert for L in cabs),`: cabinet lines found and certified.
- [cases.py:70](../standalone/cases.py#L70) `extra=len(set(T)-true), crossing=sum(any(cross(C, R) for R in true) for C in T),`: extra lines, crossing lines.
- [cases.py:71](../standalone/cases.py#L71) `certified_wrong=sum(1 for L in cert if L not in true))`: counts false lines in the supplied certificate list. For ladder summaries, ladder_record passes only certified true cabinet lines, making this field zero by construction; the separate wrong field covers false groups larger than n/2.

### load_accuracy ([cases.py:74](../standalone/cases.py#L74))


- [cases.py:81](../standalone/cases.py#L81) `return dict(true_path=[list(C) for C in true], path=[list(C) for C in found], path_right=found == true,`: E5: the load's path against the truth.

### pooled ([cases.py:85](../standalone/cases.py#L85))


- [cases.py:90](../standalone/cases.py#L90) `return dict(cases=len(rows), mast=round(sum(r["mast_kept"] for r in rows)/max(n, 1), 4),`: pooled MAST accuracy: meters kept over all meters.
- [cases.py:91](../standalone/cases.py#L91) `right=round(sum(r["right"]*r["n"] for r in rows)/max(n, 1), 4),`: right path over all meters.

### model_for ([cases.py:98](../standalone/cases.py#L98))


- [cases.py:99](../standalone/cases.py#L99) `return model_of(readings(f, days))[0]`: the model on the requested number of days (default 8).

## standalone/run_case.py


One case: 8 + 0 (Algorithm 1) and, with --probe, the rung x + k (5 + 1 by default, --passive) against (x + k) + 0;
prints the measures; writes results/CASE.json.


### run ([run_case.py:22](../standalone/run_case.py#L22))


- [run_case.py:30](../standalone/run_case.py#L30) `days = passive+k if probe else 8`: the case's days: 8, or x + k for the rung (6 for 5 + 1, the default).
- [run_case.py:35](../standalone/run_case.py#L35) `out = alg1.algorithm1(cases.readings(f, days))              # the case's days`: (x + k) + 0, or 8 + 0.
- [run_case.py:36](../standalone/run_case.py#L36) `cert = [json.loads(L) for L, c in out["certified"].items() if c["decided"]]`: the certified cabinet lines.
- [run_case.py:37](../standalone/run_case.py#L37) `row["alg1"] = dict(out, accuracy=cases.accuracy(f, out["tree"], cert),`: the measures.
- [run_case.py:40](../standalone/run_case.py#L40) `row["ladder"] = ladder_record(f, alg2.ladder(f, k), k)`: the rung's start and end.

### ladder_record ([run_case.py:45](../standalone/run_case.py#L45))


- [run_case.py:52](../standalone/run_case.py#L52) `cert = [L for L, c in zip(f.root_lines(), x["certified"]) if c]`: the true cabinet lines it certified.
- [run_case.py:55](../standalone/run_case.py#L55) `day = rung["days"][-1]`: select the last of k probing days; the detailed per-day records are available from alg2.ladder.
- [run_case.py:57](../standalone/run_case.py#L57) `end=side(day, cost=day["cost"], hours=day["hours"], kept=day["kept"]),`: the final day's expenditure, order hours and leader-retention flag. For k > 1, these fields exclude earlier days, and the compact record omits the hourly logs.

### show ([run_case.py:61](../standalone/run_case.py#L61))


- [run_case.py:65](../standalone/run_case.py#L65) `print(f"{row['case']} {row.get('days', 8)}+0: MAST accuracy {pct(a['mast'])}, right path {pct(a['right'])}, behind cabinets "`: Algorithm 1 on all the case's days.
- [run_case.py:77](../standalone/run_case.py#L77) `d = e["mast_kept"]-row["alg1"]["accuracy"]["mast_kept"]`: x + k against (x + k) + 0, by meters kept.

### main ([run_case.py:86](../standalone/run_case.py#L86))


- [run_case.py:100](../standalone/run_case.py#L100) `row = run(a.layout, a.seed, a.draw, a.probe, a.k, not (a.probe and a.only_ladder), hidden, a.passive)`: --passive picks the rung (5 by default); --only-ladder skips (x + k) + 0.

## standalone/run_all.py


All cases, one worker per case; the pooled table per family (A, M) and, with --probe, x + 1 against (x + 1) + 0 case
by case (5 + 1 against 6 + 0 by default).


### job ([run_all.py:24](../standalone/run_all.py#L24))


- [run_all.py:28](../standalone/run_all.py#L28) `return run_case.run(layout, seed, draw, probe, passive=passive)`: one case.
- [run_all.py:31](../standalone/run_all.py#L31) `return dict(case=f"{layout}_{draw}_s{seed}", error=repr(e), traceback=traceback.format_exc())`: a failure is a row.

### table ([run_all.py:34](../standalone/run_all.py#L34))


- [run_all.py:41](../standalone/run_all.py#L41) `for rung, acc in ((f"{x+k}+0", [r["alg1"]["accuracy"] for r in sel if "alg1" in r]),`: the three rungs: (x + k) + 0, x passive days, x + k (5 + 1 by default).
- [run_all.py:49](../standalone/run_all.py#L49) `d = [r["ladder"]["end"]["accuracy"]["mast_kept"]-r["alg1"]["accuracy"]["mast_kept"]`: case by case.

### main ([run_all.py:59](../standalone/run_all.py#L59))


- [run_all.py:85](../standalone/run_all.py#L85) `todo = [t for t in todo if t[:3] not in done]`: skip successful (layout, seed, draw) tuples in the output file. Use separate files when changing the code or settings; the resume key omits those fields.
- [run_all.py:88](../standalone/run_all.py#L88) `for j in as_completed([pool.submit(job, t) for t in todo]):`: the workers.
- [run_all.py:101](../standalone/run_all.py#L101) `print(table([r for r in rows if "error" not in r]))`: pool successful rows in the whole output file. Check logged error rows and the requested case list when reporting denominators.

## standalone/alg2_smoke.py


Check 7's fingerprint: one 2 + 1 rung on a 12-meter feeder, compared with the study's own day.


### Module-level lines ([alg2_smoke.py:1](../standalone/alg2_smoke.py#L1))


- [alg2_smoke.py:11](../standalone/alg2_smoke.py#L11) `FEEDER = dict(blocks=6, per=2, shared=(0, 2, 3), r_shared=.012, excitation=.32, hours=72, seed=3)`: 6 blocks of 2 meters, 3 days.
- [alg2_smoke.py:36](../standalone/alg2_smoke.py#L36) `f = LoadFeeder(**FEEDER, hidden=LOAD) if "--load" in sys.argv else Feeder(**FEEDER)`: with --load, a hidden load.

### fingerprint ([alg2_smoke.py:15](../standalone/alg2_smoke.py#L15))


- [alg2_smoke.py:17](../standalone/alg2_smoke.py#L17) `rung = probe_cert.split_rung(f, 1)`: 2 + 1 with the given probe_cert (topo's or the study's).
- [alg2_smoke.py:19](../standalone/alg2_smoke.py#L19) `out = dict(start=sorted(map(list, rung["start"]["tree"])), end=sorted(map(list, day["tree"])),`: what both runs must share: trees, cost, orders, kept, switches.

## ptid/runs/main_cases.py (selected functions)


The study's run harness: every experiment's rows come from here. `run` (E1, E2, E3, E5's identification, E6) runs
`one` per evaluation with a list of arms; `full` (E4) runs `one` and the probing ladder in parts (`part`). The method
code it calls is the study's ptid/ copy of topo/ (check 1 of check_equivalence.py: same code). Only the functions the
experiments pass through are annotated.


### Module-level lines ([main_cases.py:1](../ptid/runs/main_cases.py#L1))


- [main_cases.py:889](../ptid/runs/main_cases.py#L889) `BASELINES = ("B", "L", "SB")         # baselines: never the proposed arm that a probing ladder runs inside its days`: arms that are never the proposed arm.
- [main_cases.py:890](../ptid/runs/main_cases.py#L890) `ABLATION_BASE = "X240"               # E2's ablations take one part off this arm (EXPERIMENTS.md). "S" until`: E2's arms take one part off X240.
- [main_cases.py:1085](../ptid/runs/main_cases.py#L1085) `PRUNE = True        # development (seed 81): the proposed arm ends with prune(); rows record what it removed`: the proposed arms end with prune.
- [main_cases.py:1086](../ptid/runs/main_cases.py#L1086) `DECIDED = True      # Algorithm 1's last step for basic and proposed and inside probing (2026-11-30, night; decided by me`: and with the decided step.
- [main_cases.py:614](../ptid/runs/main_cases.py#L614) `HIDDEN_LAYOUTS = ("A1", "A2p")`: E5/E8's hidden-load twins: these layouts ...
- [main_cases.py:615](../ptid/runs/main_cases.py#L615) `HIDDEN_PLACES = ("cabinet", "end", "board")`: ... the load at the cabinet, a feeder end, or the LV board ...
- [main_cases.py:616](../ptid/runs/main_cases.py#L616) `HIDDEN_SHARES = (.05, .10)`: ... at 5% or 10% of the metered mean power.
- [main_cases.py:1519](../ptid/runs/main_cases.py#L1519) `PROBE_LIMITS = "mid"   # Algorithm 1 inside probing (start of the ladder, end of each day): the proposed arm's settings`: the ladder's Algorithm 1 uses the proposed arm with the "mid" limits (X240 sets its own node_seconds = 240).

### limits ([main_cases.py:879](../ptid/runs/main_cases.py#L879))


- [main_cases.py:885](../ptid/runs/main_cases.py#L885) `"mid": replace(SHORT, short_seconds=60, long_seconds=60, flip_seconds=30, node_seconds=60,`: "mid": 60 s tree and node solves, 30 s flip tests (every study run passes --limits mid).

### arm_settings ([main_cases.py:894](../ptid/runs/main_cases.py#L894))

Every arm as an identify.Settings. The arms the experiments name:

- [main_cases.py:899](../ptid/runs/main_cases.py#L899) `B = replace(st, wide_node_miqp=False, node_swap=True)`: B: the earlier basic (no node MIQP).
- [main_cases.py:900](../ptid/runs/main_cases.py#L900) `D = replace(st, node_gamma=.5, node_swap=True, node_warm=True)`: D: the earlier proposed (node MIQP, gamma 0.5).
- [main_cases.py:911](../ptid/runs/main_cases.py#L911) `"S": replace(D, labels=False, first_votes=3, first_seconds=900., rounds=8, until_stable=True,`: S: the revised Algorithm 1 (pool of 3 votes, 900 s first MIQP, passes until stable, selection inside each pass).
- [main_cases.py:921](../ptid/runs/main_cases.py#L921) `"SB": replace(D, labels=False, first_votes=3, first_seconds=900., rounds=8, until_stable=True,`: SB: S without the node MIQP (the fair basic of E1).
- [main_cases.py:929](../ptid/runs/main_cases.py#L929) `arms["X240"] = replace(arms["S"], node_seconds=240.)`: X240: S with 240 s per node MIQP: the proposed Algorithm 1 (= alg1.PROPOSED).
- [main_cases.py:933](../ptid/runs/main_cases.py#L933) `arms.update({"XG": replace(X, wide_node_greedy=True, node_pairs=False),   # a greedy union search at wide nodes`: E2: XG, a greedy union search in place of the node MIQP (labelled ablation).
- [main_cases.py:935](../ptid/runs/main_cases.py#L935) `"X1": replace(X, first_votes=1), "X4": replace(X, first_votes=4),     # the vote pool: 1 or 4 votes`: E2: X1, every builder line in the pool.
- [main_cases.py:937](../ptid/runs/main_cases.py#L937) `"XN": replace(X, select=False),               # no selection after line generation`: E2: XN.
- [main_cases.py:938](../ptid/runs/main_cases.py#L938) `"XW": replace(X, node_swap=False),            # no swaps`: E2: XW.
- [main_cases.py:939](../ptid/runs/main_cases.py#L939) `"XE": replace(X, end_steps=False),            # no end steps (root swap, polish, prune)`: E2: XE.
- [main_cases.py:940](../ptid/runs/main_cases.py#L940) `"XD": replace(X, decided_step=False),         # no decided step`: E2: XD.
- [main_cases.py:941](../ptid/runs/main_cases.py#L941) `"X0": replace(X, node_gamma=0.),              # no wide-node price`: E2: X0.
- [main_cases.py:947](../ptid/runs/main_cases.py#L947) `"XC": replace(X, node_seconds=3600., cert_seconds=3600.),`: XC: 1 h node and certificate limits (E3).

### own_first ([main_cases.py:954](../ptid/runs/main_cases.py#L954))


- [main_cases.py:956](../ptid/runs/main_cases.py#L956) `return bool(st.first_extra or st.first_votes > 1 or st.first_seconds)`: X240 and its ablations solve their own first tree (not shared with D's).

### one ([main_cases.py:959](../ptid/runs/main_cases.py#L959))

One evaluation, every arm in `arms` (E1, E2, E3, E5's identification, E6): the study's Algorithm 1 per arm. In: a Case.
Out: a row with the builders, each root line's evidence, and per arm the tree, measures, certificates and timing.

- [main_cases.py:970](../ptid/runs/main_cases.py#L970) `data = Simulator(f).history()`: the 8 passive days (with --days, E6: other lengths).
- [main_cases.py:973](../ptid/runs/main_cases.py#L973) `model, load = model_of(data)`: the model (the gate decides the load).
- [main_cases.py:974](../ptid/runs/main_cases.py#L974) `trees = builder_trees(data["P"], data["Q"], data["Y"], data["V0sq"], None)`: the nine builders (reported as baselines).
- [main_cases.py:980](../ptid/runs/main_cases.py#L980) `roots=[dict(line=list(rl), share=len(rl)/f.n, evidence=score(model, [C for C in true if C != rl])-h_true,`: each true cabinet line's evidence (how much H rises without it).
- [main_cases.py:992](../ptid/runs/main_cases.py#L992) `row["source"] = dict(true_path=[list(g) for g in src], true_place=str(src[0]) if src else "None")`: E5: the hidden load's true path.
- [main_cases.py:995](../ptid/runs/main_cases.py#L995) `for name, st in arm_settings(limits(limit)).items():`: each arm ...
- [main_cases.py:996](../ptid/runs/main_cases.py#L996) `if name not in arms:`: ... that the run names.
- [main_cases.py:1000](../ptid/runs/main_cases.py#L1000) `search.THREADS = st.node_threads`: threads per node MIQP (1 except XC4).
- [main_cases.py:1003](../ptid/runs/main_cases.py#L1003) `out = identify(data["P"], data["Q"], data["Y"], data["V0sq"], *((None, None) if blind else`: Algorithm 1's lines 1-13 (identify: gate, builders, pool, first tree, passes).
- [main_cases.py:1012](../ptid/runs/main_cases.py#L1012) `revised = st.select_loop               # the revised Algorithm 1 (S and its variants): its end steps`: S, X240 and the X arms are "revised" ...
- [main_cases.py:1013](../ptid/runs/main_cases.py#L1013) `ends = revised and st.end_steps        # (ALGORITHM1_REVISED.md 4.1), as probing's refit runs them: root swap,`: ... and run the end steps unless XE.
- [main_cases.py:1017](../ptid/runs/main_cases.py#L1017) `lines = [tuple(C) for C in finish(m, lines, st.node_seconds)[0]]    # the root swap's node MIQP limit`: line 14: root swap (240 s for X240) and polish.
- [main_cases.py:1020](../ptid/runs/main_cases.py#L1020) `lines = [tuple(C) for C in polish(m, canonical(lines), m.n)[0]]`: SB: the polish only (no node MIQP).
- [main_cases.py:1023](../ptid/runs/main_cases.py#L1023) `lines, pruned = prune(m, lines)`: line 15: prune.
- [main_cases.py:1027](../ptid/runs/main_cases.py#L1027) `lines, undecided = decided(m, lines)`: line 16: the decided tree (not with XD).
- [main_cases.py:1029](../ptid/runs/main_cases.py#L1029) `tree = canonical(g for g in (grouping(C, f.n) for C in lines) if g) if with_source else lines`: the tree on meters.
- [main_cases.py:1038](../ptid/runs/main_cases.py#L1038) `found = [rl in set(tree) for rl in roots]`: the true cabinet lines found.
- [main_cases.py:1049](../ptid/runs/main_cases.py#L1049) `arm["passes"] = [dict(added=[list(C) for C in x["price"].get("added", [])],`: the passes' trace (E2 reads the lines added).
- [main_cases.py:1057](../ptid/runs/main_cases.py#L1057) `cs = st.cert_seconds or label_seconds    # the node flip test's limit (Settings.cert_seconds)`: line 17's limit: 60 s (3600 s for XC).
- [main_cases.py:1058](../ptid/runs/main_cases.py#L1058) `cert = [certify(m, lines, support[rl], f.n, cs) if ok else None`: the certificate of each found true cabinet line.
- [main_cases.py:1064](../ptid/runs/main_cases.py#L1064) `arm["extra_decided"] = sum(certify(m, lines, support[C], f.n, cs)["decided"] for C in big)`: certified wrong large lines (must be 0).
- [main_cases.py:1067](../ptid/runs/main_cases.py#L1067) `src = source_report(m, lines, tree, out, revised)`: E5: where the method put the load ...
- [main_cases.py:1071](../ptid/runs/main_cases.py#L1071) `arm["source"].update(path_right=sorted(map(tuple, src["path"])) ==`: ... and whether its path is right.
- [main_cases.py:1076](../ptid/runs/main_cases.py#L1076) `arm["node_solves"] = [list(x) for x in search.SOLVES]   # (children, seconds, status, gap) of each node MIQP`: E3 reads these (how many node MIQPs reach optimality within the limit).

### main_instances ([main_cases.py:603](../ptid/runs/main_cases.py#L603))


- [main_cases.py:607](../ptid/runs/main_cases.py#L607) `yield make_main(layout, seed, i, pool)`: every layout x seed x draw.

### hidden_instances ([main_cases.py:621](../ptid/runs/main_cases.py#L621))


- [main_cases.py:633](../ptid/runs/main_cases.py#L633) `yield f`: the control (no hidden load) ...
- [main_cases.py:637](../ptid/runs/main_cases.py#L637) `yield replace(f, hidden=(place, share, what))`: ... and one twin per place and share (E5: --hidden-kind pv for generation).

### proposed_arm ([main_cases.py:1187](../ptid/runs/main_cases.py#L1187))


- [main_cases.py:1191](../ptid/runs/main_cases.py#L1191) `p = [a for a in arms if a not in BASELINES]`: the one non-baseline arm: the ladder starts from its tree and runs it inside the days.

### with_settings ([main_cases.py:1207](../ptid/runs/main_cases.py#L1207))

E6: other days of data, noisier voltage meters, other cabinet cables.

- [main_cases.py:1217](../ptid/runs/main_cases.py#L1217) `g = replace(f, **{k: v for k, v in (("hours", 24*args.days), ("v_noise", args.v_noise)) if v},`: --days and --v-noise ...
- [main_cases.py:1218](../ptid/runs/main_cases.py#L1218) `roots=tuple((c, r*args.cable_scale, p) for c, r, p in f.roots))`: ... and --cable-scale (the cabinet cables' resistance).
- [main_cases.py:1220](../ptid/runs/main_cases.py#L1220) `raise SystemExit(f"--days {args.days}: {f.name} starts at hour {f.start} and the profiles end at hour "`: a case must fit inside the 481 hours of EDP data.

### run ([main_cases.py:1226](../ptid/runs/main_cases.py#L1226))

`main_cases.py run`: E1, E2, E3, E5 (identification) and E6.

- [main_cases.py:1228](../ptid/runs/main_cases.py#L1228) `done = {r["feeder"]["name"] for r in read_rows(out)}`: resumable.
- [main_cases.py:1230](../ptid/runs/main_cases.py#L1230) `cases = hidden_instances(args.seeds, args.layouts or HIDDEN_LAYOUTS, args.per_seed, args.pool,`: --hidden: E5's twins.
- [main_cases.py:1233](../ptid/runs/main_cases.py#L1233) `cases = instances(args.seeds, args.widths or WIDTHS, args.r_levels or (MAIN_R if args.layouts else R_LEVELS),`: else the main cases (--loads edp --layouts ...).
- [main_cases.py:1236](../ptid/runs/main_cases.py#L1236) `cases = with_settings(cases, args)`: E6's settings.
- [main_cases.py:1241](../ptid/runs/main_cases.py#L1241) `jobs = {pool.submit(one, f, args.limits, 60., arms_of(f)): f for f in todo}`: one worker per evaluation.
- [main_cases.py:1246](../ptid/runs/main_cases.py#L1246) `write_row(out, row)`: one jsonl row per evaluation.

### probe_one ([main_cases.py:1497](../ptid/runs/main_cases.py#L1497))


- [main_cases.py:1503](../ptid/runs/main_cases.py#L1503) `probe_settings(budget, switches, arm)`: the day's settings in this worker ...
- [main_cases.py:1504](../ptid/runs/main_cases.py#L1504) `return stamp((node_probe2.one if "v1" in switches else probe_cert.one)(f, D_tree, splits), budget, switches, arm)`: ... then the ladder.

### stamp ([main_cases.py:1507](../ptid/runs/main_cases.py#L1507))


- [main_cases.py:1513](../ptid/runs/main_cases.py#L1513) `row["refit_arm"] = arm`: the ladder row records Algorithm 1's arm inside probing (X240 in E4).

### probe_settings ([main_cases.py:1525](../ptid/runs/main_cases.py#L1525))

The probing day's inputs in this worker (alg2.configure is the standalone's copy; check 4 compares).

- [main_cases.py:1536](../ptid/runs/main_cases.py#L1536) `probe_order_exact.HOMES = int(homes)    # the certificate-driven day's orders (before 2026-12-01 this stayed at the`: homes per order.
- [main_cases.py:1538](../ptid/runs/main_cases.py#L1538) `node_probe2.CAPS[node_probe2.ARM] = (float(hour), float(day))`: CNY caps.
- [main_cases.py:1539](../ptid/runs/main_cases.py#L1539) `node_probe.PS = P.ProbeSettings(psi=float(value)/node_probe.M)`: psi.
- [main_cases.py:1548](../ptid/runs/main_cases.py#L1548) `node_probe2.ST = arm_settings(limits(PROBE_LIMITS))[arm]`: Algorithm 1 inside the ladder: the proposed arm.
- [main_cases.py:1552](../ptid/runs/main_cases.py#L1552) `node_probe2.KEEP_MARGIN = node_probe2.M`: the day's tree is replaced only by m ...
- [main_cases.py:1553](../ptid/runs/main_cases.py#L1553) `node_probe2.PREV_POLISH = node_probe2.M         # the day's end moves a meter only on decided evidence`: ... and polished only by m.
- [main_cases.py:1554](../ptid/runs/main_cases.py#L1554) `probe_cert.WEIGHTS = ("stakes" if "stakes_weights" in switches else "context" if "context_weights" in switches`: the weights (accuracy by default).

### full_one ([main_cases.py:1564](../ptid/runs/main_cases.py#L1564))


- [main_cases.py:1567](../ptid/runs/main_cases.py#L1567) `row = one(f, limit, arms=arms)`: identification ...
- [main_cases.py:1569](../ptid/runs/main_cases.py#L1569) `return row, probe_one(f, row["arms"][a]["tree"], splits, budget, switches, a)`: ... then the ladder (switch v1 only).

### part ([main_cases.py:1572](../ptid/runs/main_cases.py#L1572))

One independent part of an E4 evaluation (they run side by side).

- [main_cases.py:1579](../ptid/runs/main_cases.py#L1579) `row = one(f, limit, arms=arms) if what == "base" else None`: "base": identification with every arm.
- [main_cases.py:1582](../ptid/runs/main_cases.py#L1582) `return row, probe_cert.head(f, row["arms"][a]["tree"] if row else D_tree)`: the ladder's 8 + 0 rows from the proposed tree ("head": from a logged tree).
- [main_cases.py:1583](../ptid/runs/main_cases.py#L1583) `return None, probe_cert.passive_rung(f) if what == "passive" else probe_cert.split_rung(f, k)`: the fair 8 + 0, or the rung (8 - k) + k.

### part_cost ([main_cases.py:1586](../ptid/runs/main_cases.py#L1586))


- [main_cases.py:1588](../ptid/runs/main_cases.py#L1588) `return f.n*{"split": 1+1.25*(k or 0), "base": .3+len(arms), "head": .3, "passive": 1.}[what]`: longest parts first.

### full ([main_cases.py:1591](../ptid/runs/main_cases.py#L1591))

`main_cases.py full`: E4 (and E5's probing day through day_replay rows).

- [main_cases.py:1598](../ptid/runs/main_cases.py#L1598) `base = {r["feeder"]["name"]: r for r in read_rows(out)}`: identification rows already written are reused ...
- [main_cases.py:1627](../ptid/runs/main_cases.py#L1627) `parts = [(f, w, k) for f in todo for w, k in [("head" if f.name in base else "base", None),`: ... ("head" instead of "base").
- [main_cases.py:1629](../ptid/runs/main_cases.py#L1629) `*(("split", k) for k in args.splits)]]`: one part per rung (--splits 1 = 7 + 1; E4's x+1 runs pass several).
- [main_cases.py:1631](../ptid/runs/main_cases.py#L1631) `jobs = {pool.submit(part, f, w, args.budget, sw, base[f.name]["arms"][a]["tree"] if w == "head" else None,`: the parts.
- [main_cases.py:1648](../ptid/runs/main_cases.py#L1648) `pr = stamp(probe_cert.assemble(g["head", None], g.get(("passive", None)),`: an evaluation's ladder row once all its parts are in.

### main ([main_cases.py:1656](../ptid/runs/main_cases.py#L1656))


- [main_cases.py:1669](../ptid/runs/main_cases.py#L1669) `p.add_argument("--budget", type=lambda s: tuple(float(x) for x in s.split(",")), default=(12, 150, 2000, 2000),`: the CLI default is (12,150,2000,2000). Specify 12,2000,30000,20000 for the proposed study configuration.
- [main_cases.py:1686](../ptid/runs/main_cases.py#L1686) `p.add_argument("--arms", type=lambda s: tuple(s.split(",")), default=("B", "D"),`: E1: SB,X240; E2: X240 and its X arms; E3: XC.
- [main_cases.py:1690](../ptid/runs/main_cases.py#L1690) `p.add_argument("--splits", type=lambda s: tuple(int(x) for x in s.split(",")), default=(1, 2, 3))`: the ladder's rungs.
- [main_cases.py:1696](../ptid/runs/main_cases.py#L1696) `p.add_argument("--days", type=int, default=0, help="run, full (E6, the trap test): days of data per evaluation (0: the case's 8)")`: E6.
- [main_cases.py:1697](../ptid/runs/main_cases.py#L1697) `p.add_argument("--v-noise", type=float, default=0.,`: E6.
- [main_cases.py:1699](../ptid/runs/main_cases.py#L1699) `p.add_argument("--cable-scale", type=float, default=1.,`: E6.

## ptid/runs/probe_cert.py (selected functions)


The study's copy of the probing day (the standalone's topo/runs/probe_cert.py with the switches unfolded). Only the
ladder's parts, which the standalone does not have, are annotated here.


### head ([probe_cert.py:895](../ptid/runs/probe_cert.py#L895))

The ladder's 8 + 0 row: the proposed tree from `one`, decided (`proposed`, which every comparison of x + 1 with
(x + 1) + 0 reads since 2026-12-04, F2), then root swap and polish, decided again (`proposed_finished`, a log only).

- [probe_cert.py:905](../ptid/runs/probe_cert.py#L905) `D_tree = node_probe2.decided(model, D_tree)[0]`: the decided step ...
- [probe_cert.py:906](../ptid/runs/probe_cert.py#L906) `ref, moves = node_probe2.finish(model, D_tree, node_probe2.ST.node_seconds)`: ... root swap (Algorithm 1's limit, F1) and polish ...
- [probe_cert.py:908](../ptid/runs/probe_cert.py#L908) `ref = node_probe2.decided(model, ref)[0]`: ... decided again.
- [probe_cert.py:910](../ptid/runs/probe_cert.py#L910) `proposed_finished=dict(**outcome(model, ref, f, seconds), moves=moves), splits={},`: logged; E4 compared it as 8 + 0 until 2026-12-04.

### passive_rung ([probe_cert.py:914](../ptid/runs/probe_cert.py#L914))


- [probe_cert.py:918](../ptid/runs/probe_cert.py#L918) `passive, model, passive_moves, _ = node_probe2.refit(data, seconds)   # its model (the gate as Algorithm 1 decided)`: the fair 8 + 0: the ladder's own Algorithm 1 on the 8 passive days.

### assemble ([probe_cert.py:985](../ptid/runs/probe_cert.py#L985))


- [probe_cert.py:987](../ptid/runs/probe_cert.py#L987) `row = dict(top, splits={str(k): s for k, s in splits.items()})`: head + passive + rungs: one ladder row.

### one ([probe_cert.py:994](../ptid/runs/probe_cert.py#L994))


- [probe_cert.py:997](../ptid/runs/probe_cert.py#L997) `return assemble(head(f, D_tree, seconds), passive_rung(f, seconds), {k: split_rung(f, k, seconds) for k in splits})`: the whole ladder in a row (one worker).

## experiments/node_miqp/diagnostics/day_replay.py


E4b and the stage-0 replays: rerun the first probing day of split K from the row's own logged start tree, with
today's probe_cert and switches (the same data and start: only the day differs).


### Module-level lines ([day_replay.py:1](../experiments/node_miqp/diagnostics/day_replay.py#L1))


- [day_replay.py:48](../experiments/node_miqp/diagnostics/day_replay.py#L48) `settings = [x.split("=") for x in sys.argv[6].split(",")] if len(sys.argv) > 6 else []`: NAME=VALUE switches (E4b's one-part-off arms, e.g. PHI=0).
- [day_replay.py:52](../experiments/node_miqp/diagnostics/day_replay.py#L52) `crossing = [r["feeder"] for r in rows if not laminar(r["splits"][str(k)]["start"]["tree"])]`: crossing start trees are abandoned.
- [day_replay.py:59](../experiments/node_miqp/diagnostics/day_replay.py#L59) `for job_ in as_completed([pool.submit(job, r, k, settings) for r in rows]):`: one worker per day.

### job ([day_replay.py:21](../experiments/node_miqp/diagnostics/day_replay.py#L21))


- [day_replay.py:24](../experiments/node_miqp/diagnostics/day_replay.py#L24) `setattr(mod, name, type(getattr(mod, name))(float(value)))`: this replay's switches (probe_cert's, or probe's as probe.NAME).
- [day_replay.py:26](../experiments/node_miqp/diagnostics/day_replay.py#L26) `mc.probe_settings((b["homes"], b["cap_hour"], b["cap_day"], b["value"]), row.get("switches") or (),`: the row's own budget ...
- [day_replay.py:27](../experiments/node_miqp/diagnostics/day_replay.py#L27) `row.get("refit_arm", "D"))     # Algorithm 1 inside the day as the row ran it (E4: X240; until`: ... and its Algorithm 1 arm (X240).
- [day_replay.py:35](../experiments/node_miqp/diagnostics/day_replay.py#L35) `_, _, day = P.probing_day(f, sim, sim.hours(0, start), row["splits"][str(k)]["start"]["tree"], start, 1)`: the day from the logged start.
- [day_replay.py:36](../experiments/node_miqp/diagnostics/day_replay.py#L36) `split = dict(row["splits"][str(k)], days=[day], seconds=time.perf_counter()-t0, switches=P.run_switches(),`: the replay's own switches recorded.

## experiments/node_miqp/diagnostics/ladder_accuracy.py


E4's table: every rung's tree against the truth, MAST accuracy first, and x + 1 against (x + 1) + 0 case by case.


### Module-level lines ([ladder_accuracy.py:1](../experiments/node_miqp/diagnostics/ladder_accuracy.py#L1))


- [ladder_accuracy.py:24](../experiments/node_miqp/diagnostics/ladder_accuracy.py#L24) `RUNGS = (("8+0", "8+0 (Algorithm 1's tree, as E1)"), ("8+0 refit", "8+0 (the ladder's Algorithm 1, fair)"),`: for eight-day input, the passive reference is `proposed`. The printed rung names are hard-coded for eight days, so use the recorded duration when reading shorter runs.

### path ([ladder_accuracy.py:29](../experiments/node_miqp/diagnostics/ladder_accuracy.py#L29))


- [ladder_accuracy.py:30](../experiments/node_miqp/diagnostics/ladder_accuracy.py#L30) `return frozenset(tuple(sorted(C)) for C in tree if i in C)`: meter i's path: the lines that hold it.

### feeder_of ([ladder_accuracy.py:33](../experiments/node_miqp/diagnostics/ladder_accuracy.py#L33))


- [ladder_accuracy.py:35](../experiments/node_miqp/diagnostics/ladder_accuracy.py#L35) `return mc.make_main(layout, int(seed[1:]), int(draw), pool)`: the Case from a row's name.

### score ([ladder_accuracy.py:38](../experiments/node_miqp/diagnostics/ladder_accuracy.py#L38))


- [ladder_accuracy.py:44](../experiments/node_miqp/diagnostics/ladder_accuracy.py#L44) `return dict(mast=f.n-mast.agreement([C for C in on_meters if 2 <= len(C) < f.n], T, f.n)[0],`: meters kept by the MAST (the accuracy) ...
- [ladder_accuracy.py:45](../experiments/node_miqp/diagnostics/ladder_accuracy.py#L45) `f1=d["f1"], right=sum(path(tree, i) == path(T, i) for i in range(f.n)), n=f.n,`: ... F1 and right paths ...
- [ladder_accuracy.py:47](../experiments/node_miqp/diagnostics/ladder_accuracy.py#L47) `verified=sum(path(tree, i) == path(T, i) for i in certified),`: ... meters behind certified cabinet lines with the right path.

### main ([ladder_accuracy.py:53](../experiments/node_miqp/diagnostics/ladder_accuracy.py#L53))


- [ladder_accuracy.py:65](../experiments/node_miqp/diagnostics/ladder_accuracy.py#L65) `rungs["8+0"] = r["proposed"]`: (x + 1) + 0 is Algorithm 1's own tree, E1's (F2; probe_cert.head's polished tree until 2026-12-04).
- [ladder_accuracy.py:73](../experiments/node_miqp/diagnostics/ladder_accuracy.py#L73) `rungs[k] = S["days"][-1]`: x + k: the last probing day of split k.
- [ladder_accuracy.py:83](../experiments/node_miqp/diagnostics/ladder_accuracy.py#L83) `bad = [name for name, d in rungs.items() if not laminar(d["tree"])]`: crossing trees: the evaluation is abandoned.
- [ladder_accuracy.py:92](../experiments/node_miqp/diagnostics/ladder_accuracy.py#L92) `pairs.setdefault(key, []).append((label, sc["8+0"]["mast"], sc["1"]["mast"]))`: compare the split-1 endpoint and the all-passive identification tree case by case; these represent 7 + 1 and 8 + 0 for eight-day input.
- [ladder_accuracy.py:112](../experiments/node_miqp/diagnostics/ladder_accuracy.py#L112) `p = sum(comb(w+l, k) for k in range(w, w+l+1))/2**(w+l) if w+l else 1.`: the one-sided sign test.

## experiments/node_miqp/diagnostics/arm_compare.py


E1 and E2's tables: arms side by side on the same cases (rows of main_cases run).


### Module-level lines ([arm_compare.py:1](../experiments/node_miqp/diagnostics/arm_compare.py#L1))


- [arm_compare.py:25](../experiments/node_miqp/diagnostics/arm_compare.py#L25) `arms_of[name].update({a+suffix: x for a, x in r["arms"].items()})`: arms merged by evaluation over files.
- [arm_compare.py:29](../experiments/node_miqp/diagnostics/arm_compare.py#L29) `for a in [a for a, x in A.items() if not laminar(x["tree"])]:`: crossing trees abandoned.
- [arm_compare.py:82](../experiments/node_miqp/diagnostics/arm_compare.py#L82) `print(f"| {a} | {100*t['kept']/t['n']:.1f}% | {100*t['right']/t['n']:.1f}% | {100*t['rb']/max(t['nb'], 1):.1f}% | {t['found']:.0f} / {cert} of "`: the pooled table, MAST accuracy first.
- [arm_compare.py:99](../experiments/node_miqp/diagnostics/arm_compare.py#L99) `added = {C for p in x["passes"] for C in canonical([tuple(C) for C in p.get("added", [])])}`: E2's step aims: lines the passes added ...
- [arm_compare.py:100](../experiments/node_miqp/diagnostics/arm_compare.py#L100) `dropped = set(canonical([tuple(u["line"]) for u in x.get("undecided", [])]))`: ... and lines the decided step dropped, true or false.
- [arm_compare.py:129](../experiments/node_miqp/diagnostics/arm_compare.py#L129) `cmp[k][0 if ma[k] > mb[k] else 1 if ma[k] < mb[k] else 2] += 1`: paired wins / losses / ties per measure.

### measures ([arm_compare.py:35](../experiments/node_miqp/diagnostics/arm_compare.py#L35))


- [arm_compare.py:39](../experiments/node_miqp/diagnostics/arm_compare.py#L39) `mast = mc.mast_metrics(x["tree"], f)["mast_distance"]`: MAST distance (kept = n - distance).
- [arm_compare.py:41](../experiments/node_miqp/diagnostics/arm_compare.py#L41) `return dict(right=right, n=n, rb=rb, nb=nb, kept=n-mast, mast=mast, found=sum(x["found"]), cabs=len(x["found"]),`: one arm's measures on one case.

## experiments/node_miqp/diagnostics/procedure_check.py


The 7 + 1 procedure checked against its own rules, on a fresh run or on logged rows (E4's --rows).


### Module-level lines ([procedure_check.py:1](../experiments/node_miqp/diagnostics/procedure_check.py#L1))


- [procedure_check.py:33](../experiments/node_miqp/diagnostics/procedure_check.py#L33) `DEFAULT = dict(phi=True, kappa_half=True, weights="accuracy", pi="decided", kappa="usefulness", a_r="one", steady=True,`: the default day every row must record.

### check ([procedure_check.py:39](../experiments/node_miqp/diagnostics/procedure_check.py#L39))


- [procedure_check.py:42](../experiments/node_miqp/diagnostics/procedure_check.py#L42) `fails[rule].append(what)`: a rule's failures, printed at the end.

### check_rung ([procedure_check.py:45](../experiments/node_miqp/diagnostics/procedure_check.py#L45))


- [procedure_check.py:52](../experiments/node_miqp/diagnostics/procedure_check.py#L52) `check("switches", sw.get(k) == v, f"{label}: {k}={sw.get(k)}")`: the recorded switches.
- [procedure_check.py:55](../experiments/node_miqp/diagnostics/procedure_check.py#L55) `check("trees", laminar(T), f"{label} {name}")`: every tree of the day is laminar.
- [procedure_check.py:64](../experiments/node_miqp/diagnostics/procedure_check.py#L64) `check("orders", len(u) <= probe_order_exact.HOMES, f"{label} hour {h}: {len(u)} homes")`: each hour's order: homes, ...
- [procedure_check.py:65](../experiments/node_miqp/diagnostics/procedure_check.py#L65) `check("orders", e["cost"] <= cap_hour+0.5, f"{label} hour {h}: {e['cost']} CNY")`: ... CNY, ...
- [procedure_check.py:67](../experiments/node_miqp/diagnostics/procedure_check.py#L67) `check("orders", sum(abs(a) for a in u.values()) <= cap+5e-4, f"{label} hour {h}: power cap")`: ... the power cap.
- [procedure_check.py:71](../experiments/node_miqp/diagnostics/procedure_check.py#L71) `check("questions", g < need+0.006 and need >= M-0.006, f"{label} hour {h} {k}: gap {g} need {need}")`: every open question is open by the stop rule.
- [procedure_check.py:77](../experiments/node_miqp/diagnostics/procedure_check.py#L77) `w, lw = 2*p*max(0., phi-pi)/n*M/max(delta, .1), e["weight"][k]`: the logged weight against the formula.
- [procedure_check.py:93](../experiments/node_miqp/diagnostics/procedure_check.py#L93) `acc[name] = 100*(n-mast.agreement(on, T, n)[0])/n if laminar(on) else float("nan")`: MAST accuracy at the start and the end.

### main ([procedure_check.py:100](../experiments/node_miqp/diagnostics/procedure_check.py#L100))


- [procedure_check.py:101](../experiments/node_miqp/diagnostics/procedure_check.py#L101) `mc.probe_settings((12, 2000, 30000, 20000), (), "X240")`: the study's settings.
- [procedure_check.py:102](../experiments/node_miqp/diagnostics/procedure_check.py#L102) `check("feedback", P.kappa_of(1., 2., .5) == P.kappa_of(-1., 2., .5), "kappa_of not direction-free at p0 = 1/2")`: KAPPA_HALF: direction-free.
- [procedure_check.py:116](../experiments/node_miqp/diagnostics/procedure_check.py#L116) `check_rung(f, S, label, replay_old="replay" in r and "start_switches" not in S)`: --rows: logged rows.
- [procedure_check.py:121](../experiments/node_miqp/diagnostics/procedure_check.py#L121) `rung = P.split_rung(f, 1)`: else a fresh 7 + 1 (or 2 + 1 on the check feeder).

## experiments/node_miqp/diagnostics/attention_check.py (selected functions)


E4b: where a probing day's attention goes, and whether each part does what it is meant to (the aims table, files side
by side: the proposed day first, then each one-part-off arm).


### kind_of ([attention_check.py:50](../experiments/node_miqp/diagnostics/attention_check.py#L50))


- [attention_check.py:62](../experiments/node_miqp/diagnostics/attention_check.py#L62) `return "cabinet line" if c < len(lines) and lines[c] in cabinets else "lateral line"`: a question's kind by the line it edits.

### attention ([attention_check.py:89](../experiments/node_miqp/diagnostics/attention_check.py#L89))


- [attention_check.py:102](../experiments/node_miqp/diagnostics/attention_check.py#L102) `short[kind(k)] += max(e["need"][k]-g, 0.)    # delta_R: its weight in eq. 15`: open question-hours and shortfalls by kind ...
- [attention_check.py:106](../experiments/node_miqp/diagnostics/attention_check.py#L106) `evid[kind(k)] += x`: ... and the orders' expected evidence by kind.

### day_aims ([attention_check.py:121](../experiments/node_miqp/diagnostics/attention_check.py#L121))

One day's aim measures, as sums.

- [attention_check.py:136](../experiments/node_miqp/diagnostics/attention_check.py#L136) `build.append(0 if i == 0 else build[-1]+bool(e.get("asked")))`: builds: hour 0 and each rebuild.
- [attention_check.py:172](../experiments/node_miqp/diagnostics/attention_check.py#L172) `added[k] = max(0., min(expect[k], need)-min(passive[k], need))`: added evidence: the order's expected evidence on R above the passive one, both up to its shortfall.
- [attention_check.py:176](../experiments/node_miqp/diagnostics/attention_check.py#L176) `share = e["cost"]*a/total if total > 0 else 0.`: the hour's CNY shared by added evidence.
- [attention_check.py:179](../experiments/node_miqp/diagnostics/attention_check.py#L179) `x["cny_not_arriving"] += share   # orders on R after its realised share fell below half`: A2-K.
- [attention_check.py:194](../experiments/node_miqp/diagnostics/attention_check.py#L194) `x["cal_ke"] += e["kappa"][k]*pred`: calibration: realised against predicted gap change (raw and times kappa_R).
- [attention_check.py:202](../experiments/node_miqp/diagnostics/attention_check.py#L202) `x["brier_pi"] += (pi-y)**2`: the Brier score of pi_R.
- [attention_check.py:209](../experiments/node_miqp/diagnostics/attention_check.py#L209) `decided = Q["led"] or k == end_lead or end.get(k, 2*M) >= M`: a question is decided ...
- [attention_check.py:220](../experiments/node_miqp/diagnostics/attention_check.py#L220) `x["useless"] += 1`: ... or left open while useless (phi_R - pi_R < 0.1): A2-PHI.
- [attention_check.py:229](../experiments/node_miqp/diagnostics/attention_check.py#L229) `x["settled_right"] += (tw[0] > 0 and Q["led"]) or (tw[0] < 0 and decided and not Q["led"])`: A2-W: settled toward the truth.
- [attention_check.py:157](../experiments/node_miqp/diagnostics/attention_check.py#L157) `x["false_leader_hours"] += 1`: E9: an hour whose leader is further from the truth than its build's tree (a false leader), and the CNY spent in it.
- [attention_check.py:233](../experiments/node_miqp/diagnostics/attention_check.py#L233) `x["false_add_led" if Q["led"] else "false_add_no" if decided else "false_add_open"] += 1`: E9: a false added line (an "add" or "new" question away from the truth) answered "no", led, or left open.
- [attention_check.py:239](../experiments/node_miqp/diagnostics/attention_check.py#L239) `x["cab_found"] = len(missing & end_tree)`: A2-N: missed cabinet lines found.
- [attention_check.py:247](../experiments/node_miqp/diagnostics/attention_check.py#L247) `x["laterals_true" if C in true_set else "laterals_false"] += 1`: A2-A: laterals added.
- [attention_check.py:251](../experiments/node_miqp/diagnostics/attention_check.py#L251) `x["climb_acted"] += 1`: A2-E: the end climb changed the leader.
- [attention_check.py:257](../experiments/node_miqp/diagnostics/attention_check.py#L257) `x["mast_end"] = n-mast.agreement(on_meters(end_tree, n), true, n)[0]`: MAST at the end, for context.

### aims ([attention_check.py:317](../experiments/node_miqp/diagnostics/attention_check.py#L317))


- [attention_check.py:332](../experiments/node_miqp/diagnostics/attention_check.py#L332) `print(f"| {part} | {measure} | " + " | ".join(get(s) for s in sums) + " |")`: one row per aim, the files side by side.

### crossing ([attention_check.py:335](../experiments/node_miqp/diagnostics/attention_check.py#L335))

- [attention_check.py:340](../experiments/node_miqp/diagnostics/attention_check.py#L340) `return not laminar(S["start"]["tree"]) or not laminar(d["tree"])`: crossing days are left out of every file.
