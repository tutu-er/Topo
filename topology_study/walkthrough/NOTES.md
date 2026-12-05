# Flows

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

1. [[standalone/topo/runs/main_cases.py::make_main]] (layout, seed, draw, pool) gives a `Case`: the layout's fixed
   cabinets, the EDP customers drawn for (seed, draw), the start day. With `--hidden`, `dataclasses.replace(f,
   hidden=(place, share, kind))` adds an unmetered load ([[ptid/runs/main_cases.py::hidden_instances]]). With E6's
   settings, [[ptid/runs/main_cases.py::with_settings]] changes `hours`, `v_noise` or the cabinet cables' r.
2. [[standalone/topo/runs/main_cases.py::Case.network]] builds the feeder's buses and cables.
   [[standalone/topo/runs/main_cases.py::Case.loads]] gives each meter's quarter-hour P, Q (M cases:
   [[standalone/topo/runs/main_cases.py::Case.mg_net]], load minus PV plus battery).
   [[standalone/topo/runs/main_cases.py::Case.hidden_load]] gives the unmetered load's flow when there is one.
3. [[standalone/topo/runs/node_study.py::Simulator.hours]] runs the AC power flow
   ([[standalone/topo/cases/physics.py::power_flow]]) every quarter hour and averages to hours
   ([[standalone/topo/cases/physics.py::hourly]]). The meters' errors are added by
   [[standalone/topo/runs/node_study.py::Meters.read]]. Out: `data` = dict(P, Q, Y = V0^2 - V^2 (hours x meters),
   V0sq, Ppcc, Qpcc). An order u (pu per meter) enters here as extra metered power.
   [[standalone/topo/runs/node_study.py::Simulator.history]] gives the 8 passive days.
4. The truth for scoring: [[standalone/topo/runs/main_cases.py::Case.truth]] (true lines) and
   [[standalone/topo/runs/main_cases.py::Case.root_lines]] (the true cabinet lines).

## Common 2: Algorithm 1 for one arm (the study's path)

[[ptid/runs/main_cases.py::one]] runs this for every arm the run names. `st` = [[ptid/runs/main_cases.py::arm_settings]]
(arm) on [[ptid/runs/main_cases.py::limits]]("mid"). The arm changes only fields of `st`; the lines that read each
field are named here.

1. [[standalone/topo/runs/node_study.py::model_of]](data) gives the model, with the gate deciding the load.
2. [[standalone/topo/method/identify.py::identify]](P, Q, Y, V0sq, Ppcc, Qpcc, st): Algorithm 1, lines 1-13.
   - Line 1, the gate: [[standalone/topo/method/model.py::balance]] and [[standalone/topo/method/model.py::load_share]].
     The load becomes leaf n when the absolute active-power share is at least 1%.
   - Line 2, the model: [[standalone/topo/method/model.py::Model.__init__]]. Its score H(T) = RSS / (2 sigma^2) +
     beta k(T) comes from [[standalone/topo/method/model.py::Fitter.crit]]; sigma^2 comes from
     [[standalone/topo/method/model.py::saturated_sigma2]].
   - Line 3: [[standalone/topo/method/builders.py::builder_trees]], the nine builders.
   - Line 4, the pool: lines with at least `st.first_votes` votes (X240: 3; **X1**: 1). With the load,
     [[standalone/topo/method/identify.py::with_load]] and [[standalone/topo/method/identify.py::place_load]].
   - Lines 5-6: [[standalone/topo/method/identify.py::solve]]. Local search
     ([[standalone/topo/method/search.py::local_search]]), then the tree MIQP
     ([[standalone/topo/method/miqp.py::tree_miqp]], `st.first_seconds` = 900 s).
   - Lines 7-13: [[standalone/topo/method/identify.py::passes]], at most 8 passes until stable. Each pass runs:
     - [[standalone/topo/method/identify.py::price]] and [[standalone/topo/method/search.py::best_addition]] scan for
       candidate child unions. Nodes with at most K children are enumerated. Wider nodes use
       [[standalone/topo/method/search.py::node_miqp]] with `st.node_seconds` (X240: 240 s, **XC**: 3600 s),
       warm-started by [[standalone/topo/method/search.py::greedy_union]]. **XG** uses greedy search at wide nodes.
       [[standalone/topo/method/search.py::node_price]] computes the extra union penalty using `st.node_gamma`
       (**X0**: 0). Selection then solves a tree MIQP over the pass's candidate lines (**XN** skips selection).
     - [[standalone/topo/method/identify.py::swaps]], with [[standalone/topo/method/search.py::node_swap]]
       (**XW**: `node_swap=False`, no swaps).
3. The end steps, back in [[ptid/runs/main_cases.py::one]] (**XE**: `end_steps=False` skips root swap, polish and
   prune):
   - Line 14: [[standalone/topo/runs/node_probe2.py::finish]](m, lines, st.node_seconds). The root swap
     ([[standalone/topo/runs/node_ladder.py::question]], then [[standalone/topo/runs/node_study.py::node_scan]] at the
     root, then [[standalone/topo/runs/node_ladder.py::final_tree]]), then
     [[standalone/topo/runs/node_probe2.py::polish]] (single-leaf moves,
     [[standalone/topo/runs/node_probe2.py::meter_moves]]). **SB** runs the polish alone.
   - Line 15: [[standalone/topo/runs/main_cases.py::prune]].
   - Line 16: [[standalone/topo/runs/node_probe2.py::decided]] (**XD**: `decided_step=False`).
4. Line 17, the certificate of each found true cabinet line: [[standalone/topo/runs/node_probe2.py::certify]]. It runs
   the node flip test ([[standalone/topo/runs/node_study.py::node_label]], `st.cert_seconds or 60` s; XC: 3600 s) and
   the one-meter check ([[standalone/topo/runs/node_probe2.py::meter_moves]] across the line). Large wrong lines are
   tested too (`extra_decided` counts which pass). These checks cover local alternatives to the fitted line.
5. The row, `row["arms"][arm]`: tree, found, certified, passes (lines added), undecided (lines the decided step
   dropped), node_solves (each node MIQP's children, seconds, status and gap), timing. With the load, also the source
   report and `path_right`.

The standalone's [[standalone/alg1.py::algorithm1]] is the same chain written out with X240's settings
([[standalone/alg1.py::settings]]). Check 6 compares its tree and pass trace with this path on three small feeders. A bound for one pool or node applies to that subproblem. The full procedure returns the tree found by its sequence of restricted searches.

## Common 3: one probing day (Algorithm 2)

[[standalone/topo/runs/probe_cert.py::probing_day]](f, sim, data, tree, first_hour) runs these steps:

1. [[standalone/topo/runs/probe_cert.py::probe_day]] runs 24 closed-loop hours from the start tree:
   - Questions: [[standalone/topo/runs/probe_cert.py::ask]], which calls
     [[standalone/topo/runs/probe_cert.py::climb]] and [[standalone/topo/runs/probe_cert.py::questions]]. The questions
     come from [[standalone/topo/runs/probe_cert.py::alternatives]] (local edits to each line, including a node-model alternative at cabinet lines),
     [[standalone/topo/runs/probe_cert.py::additions]] (missed laterals, **A2-A**),
     [[standalone/topo/runs/probe_cert.py::new_lines]] (missed cabinet lines, node MIQP, **A2-N**) and
     [[standalone/topo/runs/probe_cert.py::load_places]]. A question is kept while it is not answered by the stop rule
     [[standalone/topo/runs/probe_cert.py::margin]], with the passive rate from
     [[standalone/topo/runs/probe_cert.py::passive_rate]].
   - Every hour: refit on all data ([[standalone/topo/runs/node_study.py::model_of]],
     [[standalone/topo/runs/node_study.py::score]]). A challenger replaces the leader when its score is lower by more
     than m. The new working tree becomes the basis for the next question set (**A2-S**, STEADY).
   - Calibration: [[standalone/topo/runs/probe_cert.py::kappa_of]] (p0 = 1/2, KAPPA_HALF; **A2-K**) and
     [[standalone/topo/runs/probe_cert.py::shrink]].
   - Weights: [[standalone/topo/runs/probe_cert.py::question_weights]], from
     [[standalone/topo/runs/probe_cert.py::odds]] (p_R, pi_R), [[standalone/topo/runs/probe_cert.py::probing_settles]]
     (phi_R, **A2-PHI**) and [[standalone/topo/runs/probe_cert.py::order_rate]]. The formula is w_R = 2 p_R max(0,
     phi_R - pi_R) m / (n max(delta_R, 0.1)) (accuracy weights; **A2-W** turns them off).
   - The order: [[standalone/topo/runs/probe_cert.py::order]], over the offer menu
     ([[standalone/topo/method/probe.py::feasible_blocks]]). It runs
     [[standalone/topo/runs/probe_order_exact.py::shortlist_exact]] (6 customers, exact), then
     [[standalone/topo/runs/probe_order_exact.py::order_miqp]] (full finite menu, 20 s solver budget, 1% relative MIP-gap target). The order's
     value comes from eq. 13 ([[standalone/topo/method/probe.py::prediction]],
     [[standalone/topo/method/probe.py::separation]]) and kappa ([[standalone/topo/method/probe.py::kappa]]). The
     limits are the CNY caps, 12 homes, the power cap ([[standalone/topo/runs/probe_cert.py::order_cap]]), the
     transformer and the voltage band.
   - The hour is played: [[standalone/topo/runs/node_study.py::Simulator.hours]] with the order, then
     [[standalone/topo/runs/node_study.py::join]].
2. [[standalone/topo/runs/probe_cert.py::day_end]]: the leader climbs (**A2-E**, END_CLIMB). Then
   [[standalone/topo/runs/node_probe2.py::refit]] runs Algorithm 1 on all data with X240's settings (`node_probe2.ST`,
   set by [[ptid/runs/main_cases.py::probe_settings]] or [[standalone/alg2.py::configure]]). The leader is replaced
   only when the rerun beats the finished leader by more than m.
3. [[standalone/topo/runs/node_probe2.py::outcome]] compares the day's tree with the truth: found, certified
   (certify), wrong, F1, the load's path ([[standalone/topo/runs/node_probe2.py::load_place]]).

The day's switches are recorded in every rung ([[standalone/topo/runs/probe_cert.py::run_switches]]).
[[ptid/runs/main_cases.py::probe_settings]] sets the day's inputs: 12 homes, 2000 CNY an hour, 30000 a day, psi =
20000 / m, KEEP_MARGIN = PREV_POLISH = m, and Algorithm 1 = X240 inside the day.

## E1: do the cabinet lines get found?

Command: `main_cases.py run --seeds 81 --arms SB,X240` (then seeds 82-83; builders come with every row).

1. [[ptid/runs/main_cases.py::run]] builds the cases (Common 1, `instances` with `--layouts`) and runs one worker per
   evaluation: [[ptid/runs/main_cases.py::one]].
2. In `one`, the builders' trees are scored as they are (`builder_f1`, `builder_trees`). Each true cabinet line's
   evidence is recorded. Then Common 2 runs for SB (no node MIQP: wide nodes are skipped, polish only, no certificate)
   and for X240 (the proposed arm).
3. Read with `diagnostics/arm_compare.py`. Its [[experiments/node_miqp/diagnostics/arm_compare.py::measures]] uses
   [[standalone/topo/runs/main_cases.py::mast_metrics]] (MAST accuracy, through
   [[standalone/topo/method/mast.py::agreement]]) and [[standalone/topo/runs/main_cases.py::right_paths]]. The script
   prints the pooled table and paired sign tests.

## E2: is each part needed?

Command: `main_cases.py run --seeds 81 --arms XG,X1,XN,XW,XE,XD,X0`, against X240's rows.

1. The same chain as E1. Each arm is X240 with one field changed ([[ptid/runs/main_cases.py::arm_settings]]). Where
   the field acts in Common 2:
   - XG: `wide_node_greedy` in price (greedy union instead of node MIQP);
   - X1: `first_votes` in the pool;
   - XN: `select` after line generation;
   - XW: `node_swap` in swaps;
   - XE: `end_steps` in one (finish, polish, prune);
   - XD: `decided_step` in one (decided);
   - X0: `node_gamma` in the wide-node price.
2. Read with `arm_compare.py`. Its steps table reads `passes[].added` (lines the passes added) and `undecided` (lines
   the decided step dropped), each true or false against [[standalone/topo/runs/main_cases.py::Case.truth]].

## E3: does the node MIQP converge?

Command: `main_cases.py run --arms XC` (and S, X240) on the side-by-side cases.

1. The same chain. XC sets `node_seconds = cert_seconds = 3600`: [[standalone/topo/method/search.py::node_miqp]] and
   the certificate's [[standalone/topo/runs/node_study.py::node_label]] get one hour each.
2. Every node MIQP is recorded in `search.SOLVES` (children, seconds, status, gap), which `one` copies to
   `node_solves`. `diagnostics/run_stats.py` and `arm_compare.py` read them.

## E4: one probing day against one more passive day

Command: `main_cases.py full --seeds 81 --arms X240 --splits 1 --no-fair` (and `--days 6`, `--days 4` for 5 + 1 and
3 + 1).

1. [[ptid/runs/main_cases.py::full]] splits each evaluation into parts ([[ptid/runs/main_cases.py::part]]).
   - "base" runs [[ptid/runs/main_cases.py::one]] (Common 2 with X240; or "head" when the X240 row is already in
     `--out`). Then [[ptid/runs/probe_cert.py::head]] scores the identification tree (`proposed`). It also logs a second
     [[standalone/topo/runs/node_probe2.py::finish]] (X240 root scan: 240 s) and decided step as `proposed_finished`.
   - "split 1" runs [[standalone/topo/runs/probe_cert.py::split_rung]](f, 1). It runs
     [[standalone/topo/runs/node_probe2.py::refit]] (Algorithm 1 with X240) on the first 7 days, which gives the
     rung's start, scored by [[standalone/topo/runs/node_probe2.py::outcome]]. Then one
     [[standalone/topo/runs/probe_cert.py::probing_day]] (Common 3).
   - [[ptid/runs/main_cases.py::probe_settings]] runs first in each worker, so the day uses the budget and X240.
2. [[ptid/runs/probe_cert.py::assemble]] joins the parts into one ladder row, and
   [[ptid/runs/main_cases.py::stamp]] records the budget and `refit_arm`.
3. Read with `diagnostics/attention_check.py` (aims first), then `diagnostics/ladder_accuracy.py`. In ladder_accuracy,
   [[experiments/node_miqp/diagnostics/ladder_accuracy.py::main]] takes 8 + 0 from `proposed` and 7 + 1 from the
   split's last day for an eight-day case. [[experiments/node_miqp/diagnostics/ladder_accuracy.py::score]] computes MAST accuracy, right
   paths and the rest. The case-by-case pairs and the sign test compare 7 + 1 with 8 + 0. Last,
   `diagnostics/procedure_check.py --rows` ([[experiments/node_miqp/diagnostics/procedure_check.py::check_rung]])
   checks every hour against the day's rules.
4. Since 2026-12-03 the same seed gives the same data at any length
   ([[standalone/topo/runs/main_cases.py::later_days]]). So x + 1 and (x + 1) + 0 read the same days.

## E4b: does each part of the day do its job?

Command: `day_replay.py e4_x7P.jsonl e4b_<arm>.jsonl 14 1 all NAME=VALUE`, one part off per arm. The arms are A2-W
STAKES=0, A2-K KAPPA_MIN=1, A2-PHI PHI=0, A2-N NEW_LINES=0, A2-A ADDITIONS=0, A2-S STEADY=0 and A2-E END_CLIMB=0.

1. [[experiments/node_miqp/diagnostics/day_replay.py::job]] sets the switch on the study's probe_cert, then
   [[ptid/runs/main_cases.py::probe_settings]] with the row's own budget and `refit_arm` (X240). It rebuilds the case
   with [[standalone/topo/runs/main_cases.py::make_main]], replays [[standalone/topo/runs/probe_cert.py::probing_day]]
   from the row's logged 7-day start tree on the same days, and writes the row with the new day and its own switches.
2. Where each switch acts (Common 3):
   - STAKES: the weights in question_weights;
   - KAPPA_MIN = 1: kappa_of is pinned to 1, no calibration;
   - PHI: phi_R in probing_settles (1 when off);
   - NEW_LINES: new_lines;
   - ADDITIONS: additions;
   - STEADY: rebuilds and climbs by m;
   - END_CLIMB: day_end's climb.
3. Read with [[experiments/node_miqp/diagnostics/attention_check.py::aims]]. Per day,
   [[experiments/node_miqp/diagnostics/attention_check.py::day_aims]] measures each part's aim from the hourly log
   (added evidence, decided, useless, toward the truth, calibration, missed cabinet lines found, laterals, climbs).
   Then ladder_accuracy.py.

## E5: an unmetered load

Identification command: `main_cases.py run --hidden --hidden-arms X240 --no-controls --seeds 82 --layouts A1,M1,A2p`.
The probing day runs in the standalone:
`python run_case.py --layout A1 --draw 0 --seed 81 --hidden cabinet,0.10,homes --probe` from `topology_study/standalone/`.

1. Identification: [[ptid/runs/main_cases.py::hidden_instances]] makes the twins (place x share).
   [[standalone/topo/runs/main_cases.py::Case.hidden_load]] adds the load's flow to the power flow (the PCC meter sees
   it). When the gate opens, the load is leaf n; with_load and place_load give the pool and the
   starts; finish's polish moves it. `one` records `source.path_right` against
   [[standalone/topo/runs/main_cases.py::Case.source_lines]].
2. The probing day (standalone): [[standalone/run_case.py::run]] does two things.
   - 6 + 0: [[standalone/alg1.py::algorithm1]], scored by [[standalone/cases.py::accuracy]] and
     [[standalone/cases.py::load_accuracy]].
   - 5 + 1: [[standalone/alg2.py::ladder]], which calls [[standalone/alg2.py::configure]] (as probe_settings), then
     [[standalone/topo/runs/probe_cert.py::split_rung]] (Common 3; [[standalone/topo/runs/probe_cert.py::load_places]]
     asks about the load's place).
   - Then [[standalone/run_case.py::ladder_record]] scores the start and the end, and
     [[standalone/run_case.py::show]] prints 5 + 1 against 6 + 0 and the load's path at the start and the end. Add `--passive 7` for 7 + 1 against 8 + 0.

## E6: less data, more noise, weaker cables

Command: `main_cases.py run --seeds 81 --arms SB,X240 --days 4` (and `--days 3, 6`, `--v-noise`, `--cable-scale`).

1. [[ptid/runs/main_cases.py::with_settings]] changes the Case:
   - `hours` = 24 x days: [[standalone/topo/runs/node_study.py::Simulator.history]] reads that many hours, the same
     hours at any length;
   - `v_noise`: [[standalone/topo/runs/node_study.py::Meters.read]];
   - the cabinet cables' r: [[standalone/topo/runs/main_cases.py::Case.network]].
2. Then Common 2 runs for SB and X240, and arm_compare.py reads their results. For the 72-hour A2p and M2p
   cases (74 meters), inspect the residual degrees of freedom in [[standalone/topo/method/model.py::saturated_sigma2]].
   A nonpositive value prevents a usable variance estimate for this implementation.

## The standalone and its check

- [[standalone/run_all.py::main]] runs [[standalone/run_case.py::run]] per case:
  [[standalone/alg1.py::algorithm1]] uses 8 passive days by default. With --probe, it uses 6 passive days and
  [[standalone/alg2.py::ladder]] uses 5 passive days and one probing day. [[standalone/run_all.py::table]] prints the
  pooled MAST accuracy per family ([[standalone/cases.py::pooled]]) and compares paired cases with equal total days.
- check_equivalence.py defines seven checks. `--quick` selects 1–5; without the study source, 1, 3, 4 and 7 are skipped:
  1. topo/ is ptid/ folded (same code);
  2. names;
  3. alg1.PROPOSED = arm X240, field by field;
  4. alg2.configure = probe_settings;
  5. topo/ imports nothing outside;
  6. [[standalone/alg1.py::algorithm1]] against a rebuild of the study's path (Common 2) on three small feeders, comparing the tree and passes;
  7. [[standalone/alg2_smoke.py::fingerprint]] of the standalone and study days with and without an unmetered load, comparing the trees, orders and cost.

# Code

## file: standalone/topo/method/sets.py

Trees as sets of leaves. A **support** is a sorted tuple of leaf numbers: the meters are leaves 0 to n-1; when an
unmetered load is modelled it is leaf n. A **line** is a support with 2 to (leaves - 1) leaves: the set of leaves
downstream of one cable. A **tree** is a family of lines in which every two lines are nested or disjoint (laminar).
Every experiment passes trees around in this form.

### (module)
- `from itertools import combinations` -- only `combinations` is needed (pairs of lines, unions of blocks).

### canonical
The one normal form of a family: each support sorted, duplicates dropped, then ordered by size and content. Two
trees are equal exactly when their canonical forms are equal, so every comparison of trees in the code (did a pass
change the tree? is this rival new?) goes through this function.
- `return tuple(sorted({tuple(sorted(int(i) for i in C)) for C in family}, key=lambda C: (len(C), C)))` -- the set
  removes duplicates; `int(i)` turns numpy integers into plain ints so the tuples hash alike.

### basis
The supports every tree has implicitly: each leaf alone and the set of all leaves (the transformer's node). They are
added to every fit (each meter's own branch, and the trunk) but never counted as lines.
- `return canonical([*((i,) for i in range(leaves)), tuple(range(leaves))])` -- n singletons plus the full set.

### compatible
Two lines can be in one radial tree only if they are nested or disjoint.
- `return not a & b or a <= b or b <= a` -- disjoint, or one inside the other.

### laminar
The test that a family is a radial network. Since 2026-12-04 every candidate, leader, question and kept tree must
pass it (crossing trees are abandoned).
- `return all(compatible(a, b) for a, b in combinations(S, 2))` -- every pair of lines compatible.

### is_line
- `return 1 < len(C) < leaves` -- a single leaf or the whole feeder is not a line (they are in the basis).

### lines_of
- `return canonical(C for C in family if is_line(C, leaves))` -- the lines of a family, basis removed.

### children
For every node of a tree (each line and the basis), its children: the largest supports strictly inside it. The node
MIQP, line generation and swaps all work on one node and its children.
- `nodes = canonical([*family, *basis(leaves)])` -- the tree's lines plus the singletons and the root.
- `inside = [C for C in nodes if set(C) < set(v)]` -- every support strictly inside node v.
- `out[v] = canonical(C for C in inside if not any(set(C) < set(D) for D in inside))` -- keep the maximal ones: those
  not inside another support that is inside v. These are v's children.

### unions
The new lines a node can take: any union of 2 to k-1 of its k children (Lemma 2: a new line at a node must be such a
union, else it would cross a line already there).
- `return [tuple(sorted(i for b in c for i in b)) for size in range(2, k) for c in combinations(blocks, size)]` -- all
  unions of size 2 to k-1; for k children there are 2^k - k - 2 of them, so wide nodes need the node MIQP instead.

### crossing_map
- `return {C: frozenset(D for D in lines if not compatible(C, D)) for C in lines}` -- for each line, the lines it
  crosses; local search uses it to drop the crossing lines when it adds one.

## file: standalone/topo/method/labels.py

Only one helper is left after the trim: the meter grouping of a line. With the unmetered load as leaf n, the line M
and the line M + {n} group the same meters.

### grouping
- `M = tuple(i for i in C if i < n)` -- drop the load leaf.
- `return M if 1 < len(M) < n else None` -- a grouping needs 2 to n-1 meters.

## file: standalone/topo/method/model.py

The linear model relates active and reactive power at each meter to Y = V0² − V_i², the squared voltage drop
from the transformer to meter i. Each line C upstream of i contributes 2(r_C P_C + x_C Q_C), where P_C and Q_C
sum the downstream flows. Each fitted resistance r_C and reactance x_C lies in [0, 1] pu. The fit removes per-meter
time means and weights shared measurement error. With RSS the transformed residual sum of squares, the tree score is
H = RSS / (2σ²) + βk. Here k counts nontrivial lines and β = p_s ln(N)/2 − λ. The code minimizes crit = 2H / N
with N = hours × meters, so a decision margin of m in H corresponds to 2m/N in crit.

### (module)
- `BOUND = 1.` -- the upper bound of every fitted r_C and x_C (pu, 0.8 ohm); the fit is a box-constrained least squares.
- `GATE = .01` -- the unmetered load is modelled when its mean is at least 1% of the metered mean power (in size).
- `_ENV = None` -- one Gurobi environment per process, made on first use.

### env
- `_ENV = gp.Env(empty=True)` -- a quiet Gurobi environment (no log output), started once; every model in the
  process uses it.

### balance
Eq. (2): the power that no meter sees. The PCC (transformer) meter measures the total; subtract each meter's power,
corrected for the losses on the way. What is left (u) is the unmetered load, or noise when there is none.
- `v0 = np.sqrt(V0sq)[:, None]` -- the transformer's voltage magnitude per hour.
- `v = np.sqrt(V0sq[:, None]-Y)` -- each meter's voltage, from Y = V0^2 - V^2.
- `rise = (v0-v)/v` -- the relative drop, used as the loss factor: power drawn at a meter costs (1 + rise) at the
  transformer.
- `return Ppcc-(P*(1+rise)).sum(1), Qpcc-(Q*(1+rise)).sum(1)` -- u = (uP, uQ), one value per hour each.

### load_share
The gate's statistic: the unmetered mean power as a share of the metered mean power. alg1 models the load when its
size is at least GATE (1%). Negative values (unmetered generation, e.g. PV) are modelled the same way.
- `return float(np.mean(u[0])/np.mean(P.sum(1)))` -- mean uP over mean total metered P.

### gls_gamma
The PCC voltage is measured with an error shared by all meters (every Y_i uses the same V0). The weight gamma of the
whitening S = I - gamma 11'/n removes that shared part from the residuals.
- `rho = float(np.mean(V0sq**2)/np.mean((V0sq[:, None]-Y)**2))` -- the ratio of the shared error's size to a meter's
  own, from V0^4 / V^4 on average.
- `return 1.-1./math.sqrt(1.+n*rho)` -- the gamma that whitens the covariance I + rho 11'.

### parameters_per_line
The measured rule assigns p_s = 2 when most meters show reactive-power variation independent of active power, and 1
otherwise. The standalone default fixes p_s = 2 and bypasses this helper; the study can select the measured rule with `--p-s 0`.
- `coef = float(pd[:, i]@qd[:, i])/max(float(pd[:, i]@pd[:, i]), 1e-300)` -- regress meter i's Q on its P.
- `resid = float(np.linalg.norm(qd[:, i]-coef*pd[:, i]))` -- what of Q is not a multiple of P.
- `votes += level > 0 and resid > k*math.sqrt(2)*pq_sigma*level` -- a vote when that part is beyond twice the meter
  class error.
- `return 2 if votes > P.shape[1]/2 else 1` -- majority vote.

### time_basis
- `X = np.ones((T, 1)) if u is None else np.column_stack([np.ones(T), *u])` -- the time directions to project out:
  the constant (meter offsets), and with the load also its P and Q profiles.
- `U, s, _ = np.linalg.svd(X/np.linalg.norm(X, axis=0), full_matrices=False)` -- an orthonormal basis of them.

### saturated_sigma2
The noise variance sigma^2 that divides the RSS. It is estimated from the saturated model: every pair of meters gets
its own free r and x (no tree assumed), so the estimate does not depend on which tree is tried. With the load, its
terms are free as well. This is what makes H comparable across trees.
- `Pp, Qp, Yp = drop(P), drop(Q), drop(Y-gamma*Y.mean(1, keepdims=True))` -- remove the time directions; whiten Y.
- `ii, jj = np.triu_indices(n)` -- one free coefficient per unordered pair (i, j), i <= j (symmetric: meter i sees
  flow j through the shared path as meter j sees flow i).
- `theta, _, rank, _ = np.linalg.lstsq(F, Yp.ravel(), rcond=1e-10)` -- the saturated least-squares fit.
- `dof = (T-E.shape[1])*(n-int(gamma == 1.))-int(rank)` -- degrees of freedom: data points left after projections
  minus fitted parameters.
- `return sse/dof` -- divide by the residual degrees of freedom. This requires dof > 0; the function has no explicit guard for zero. The exact condition depends on rank and the projected directions.

### Model
The transformed data of one feeder, made once per data set and then shared by every fit.

### Model.__init__
- `self.leaves = n if u is None else n+1` -- with the load, one more leaf (n), with flow u and no voltage row.
- `self.gamma = gls_gamma(V0sq, Y)` -- the whitening weight.
- `self.sigma2 = saturated_sigma2(P, Q, Y, self.gamma, u)` -- the noise variance.
- `flows_p = P if u is None else np.column_stack([P, u[0]])` -- the load's flow joins the meters' flows as column n.
- `self.Pt, self.Qt = flows_p-flows_p.mean(0), flows_q-flows_q.mean(0)` -- offsets (time means) removed.
- `Yt = Y-self.gamma*Y.mean(1, keepdims=True)` -- whitening across meters (S).
- `self.Yt = Yt-Yt.mean(0)` -- then each meter's offset removed.
- `self.yy = float(np.sum(self.Yt**2))/self.sigma2` -- the RSS of the empty model, in sigma^2 units.
- `self.alpha = (self.p_s*math.log(self.N)-2*lam)/self.N` -- the price of one line in crit units: BIC's p_s ln N less
  a structural prior 2 lambda (lambda = 1.96), over N.

### Model.without_load
- `other.Pt[:, self.n] = 0.` -- the same model with the load's flow set to zero: the score of a tree if the load
  were not there (used for the load's evidence).

### Model.flow
- `return F[:, list(support)].sum(1)` -- the summed (offset-free) flow through a line: the flows of its leaves.

### Model.gram
The normal equations for a family of supports. Each support C contributes two columns, for r_C and x_C. At (t, i),
the r_C column equals twice C's centered active flow times its whitened membership weight W_Ci; the x_C column uses reactive flow.
- `Z[k, list(C)] = 1.` -- the membership matrix: support k holds leaf i.
- `W = Z[:, :self.n]-self.gamma*Z[:, :self.n].mean(1, keepdims=True)` -- membership over meters only (the load has
  no voltage row), whitened by S.
- `A, B = 2*(self.Pt@Z.T), 2*(self.Qt@Z.T)` -- twice each support's summed P and Q flow per hour (2 P r + 2 Q x).
- `G = np.block([[(A.T@A)*Wg, (A.T@B)*Wg], [(B.T@A)*Wg, (B.T@B)*Wg]])/self.sigma2` -- F'F factorises into a time
  part and a meter part, so the Gram matrix is cheap even for many supports.
- `b = np.r_[(A*V).sum(0), (B*V).sum(0)]/self.sigma2` -- F'Y.

### factor
Turns the least squares ||F theta - y||^2 into ||A theta - c||^2 + const with a small A (one row per parameter), via
the eigen-decomposition of G. Then the bounded fit works on A, not on the T x n data.
- `keep = w > max(float(w.max()), 0.)*1e-13` -- drop numerically null directions.
- `return A, c, yy-float(c@c)` -- the constant is the part of y no theta can explain.

### factor_scaled
factor() after scaling every column to unit norm, so the tree MIQP's coefficients stay within a few orders of
magnitude (Gurobi misjudged feasibility on 47-60 meter feeders without it).
- `d = np.sqrt(np.maximum(np.diag(G), 0.))` -- the column norms.
- `inv = np.where(live, 1./np.where(live, d, 1.), 0.)` -- zero columns (the load's own branch) stay zero.

### box_ls
The bounded fit: least squares with 0 <= theta <= BOUND. Most fits are inside the box, so plain least squares is
tried first; otherwise Gurobi solves the QP.
- `theta = np.linalg.lstsq(A, c, rcond=None)[0]` -- the unconstrained solution.
- `if theta is not None and theta.min() >= 0. and theta.max() <= ub:` -- inside the box: that is the answer.
- `x = m.addMVar(A.shape[1], lb=0., ub=ub)` -- otherwise the QP: theta in the box,
- `m.setObjective(res@res)` -- minimise the squared residual.

### Fitter
Bounded fits of any sub-family of a fixed universe of supports, from one Gram matrix. Search code makes one Fitter
per universe and asks it for many trees; each tree's fit is cached.

### Fitter.__init__
- `self.extra = extra or {}` -- an extra price per line on top of alpha (used by the first solve; empty otherwise).
- `self.supports = canonical([*universe, *self.base])` -- the universe plus the basis.
- `self.G, self.b = model.gram(self.supports)` -- one Gram matrix for all of them.

### Fitter.rss
- `family = canonical([*family, *self.base])` -- every fit includes the basis (each meter's own branch, the trunk).
- `cols = idx+[k+self.K for k in idx]` -- the family's r columns, then its x columns.
- `A, c, const = factor(self.G[np.ix_(cols, cols)], self.b[cols], self.model.yy)` -- the sub-problem from the cached
  Gram matrix.
- `self.cache[family] = (const+float(np.sum((A@theta-c)**2)), theta)` -- RSS / sigma^2 and the fitted parameters.

### Fitter.crit
The score in crit units: RSS / (sigma^2 N) + alpha x (number of lines) + extra prices. H = crit N / 2.
- `lines = sum(1 for C in family if is_line(C, self.model.leaves))` -- count only lines (not the basis).

## file: standalone/topo/method/builders.py

Algorithm 1, line 3: the nine builders. Each builds a hierarchy over the meters from the data by a classical method
(no tree score involved). Their lines are counted: a line that at least 3 of the nine trees hold enters the pool
(alg1.py, line 4). The builders only propose lines; the tree MIQP and the passes decide.

### (module)
- `NAMES = ("rnj", "nj", "rg", "volt", "volt_m", "resid", "rrows", "upgma", "ward")` -- the nine builders, in the
  order of their trees.

### builder_trees
- `gamma = gls_gamma(V0sq, Y)` -- the same whitening weight as the model's.
- `drop = d1(u)` -- removes the time mean (and with the load, its profiles) from any T x m array.
- `R = r_hat(Pm, Ym, gamma)` -- R-hat: a symmetric matrix of shared resistances, fitted without tree structure.
- `shared, depth = geometry(R)` -- shared path lengths between meters and each meter's depth from the root.
- `d = np.maximum(depth[:, None]+depth[None, :]-2*shared, 0.)[np.triu_indices(n, 1)]` -- path distance between
  meters i and j: depth_i + depth_j - 2 shared_ij (condensed for SciPy).
- `families = dict(rnj=rnj(shared, depth), nj=nj(shared, depth), rg=rg(shared, depth),` -- three tree-recovery
  methods on the path metric, and six hierarchical clusterings: voltage-drop correlation (raw and under M), the
  correlation of residuals of the star fit (each meter alone), R-hat's rows, average linkage and Ward linkage on the
  path distance.
- `return [lines_of(families[name], n) for name in NAMES]` -- each tree's lines, basis removed.

### d1
- `return lambda A: A-A.mean(0)` -- without a load: remove each column's time mean.
- `return lambda A: (A-A.mean(0))-U@(U.T@(A-A.mean(0)))` -- with a load: also project out the load's P and Q profiles,
  so the meters' data no longer carry the load's pattern.

### r_hat
Eq. (B1). Fit Ym = (Pm R) under S, with R symmetric, nonnegative and diagonally dominant (R_ii - R_ij >= margin): each
meter's own path is longer than any path it shares. A convex QP solved by Gurobi's barrier method.
- `F[:, jj, np.arange(k)] = Pm[:, ii]` -- the feature for the pair (i, j): meter j's drop sees meter i's flow ...
- `F[:, ii, np.arange(k)] = Pm[:, jj]` -- ... and meter i's drop sees meter j's flow (symmetry).
- `R0[ii, jj] = R0[jj, ii] = np.linalg.lstsq(feature, target, rcond=None)[0]` -- the unconstrained fit, used only to
  set the margin's scale.
- `margin = 1e-6*(float(np.median(diagonal[diagonal > 0])) if (diagonal > 0).any() else max(float(R0.max()), 1e-12))` -- a tiny margin relative to a typical self-resistance.
- `pairs = [(i, j) for i in range(n) for j in range(n) if i != j]` -- one constraint R_ii - R_ij >= margin per ordered
  pair.
- `m.setMObjective(.25*(H+H.T), -A.T@b, .5*float(b@b), sense=gp.GRB.MINIMIZE)` -- 0.5 ||A v - b||^2.
- `raise RuntimeError(f"R-hat QP ended with status {m.Status}")` -- a failed QP stops the run (never silently
  continues).
- `np.fill_diagonal(R, np.maximum(np.diag(R), off.max(1)+margin))` -- enforce the diagonal dominance exactly after
  rounding.

### geometry
- `shared = R/max(float(d[d > 0].mean()) if (d > 0).any() else 1., 1e-12)` -- normalise R by its mean path distance.
- `depth = np.maximum(0., np.diag(shared))` -- a meter's depth is its shared path with itself.
- `return np.minimum(shared, np.minimum(depth[:, None], depth[None, :])), depth` -- a shared path cannot be longer
  than either meter's depth.

### tree_family
Turns a tree given by weighted edges (root -1, meters 0..n-1, hidden nodes below -1) into supports.
- `support = {node} if 0 <= node < n else set()` -- the meters below each node, gathered bottom-up.
- `if node != -1 and support and (0 <= node < n or 0 <= parent < n or length > threshold):` -- keep a subtree when its
  edge to the parent is longer than the threshold (a zero-length edge is no cable).
- `raise RuntimeError("the tree does not reach every meter")` -- a broken builder tree stops the run.

### rnj
Recursive neighbour joining: repeatedly join the pair of active nodes with the longest shared path; nodes whose shared
path with the pair is as long join the same group; the new hidden node's shared path to each other node is the median
over its members.
- `a, b = max(combinations(active, 2), key=lambda pair: (get(*pair), tuple(-v for v in sorted(pair))))` -- the pair
  with the longest shared path (ties broken by index, deterministic).
- `if get(a, b) <= 0.:` -- no shared path left: everything remaining hangs from the root.
- `group = [a, b]+[x for x in active if x not in (a, b) and top-min(get(a, x), get(b, x)) <= 0.]` -- the others that
  share the whole path.
- `values[key(hidden, x)] = float(np.clip(np.median([get(g, x) for g in group]), 0., min(top, depths[x])))` -- the
  new node's shared path to x.

### nj
Classical neighbour joining (Saitou-Nei Q criterion) on the path distances, with the PCC as an observed leaf (-1),
so the tree is rooted at the transformer.
- `D[0, 1:] = D[1:, 0] = depth` -- the PCC's distance to each meter is its depth.
- `a, b = min(combinations(active, 2), key=lambda p: ((count-2)*dist(*p)-total[p[0]]-total[p[1]], key(*p)))` -- the
  Q criterion picks the pair to join.
- `limb = .5*gap+(total[a]-total[b])/(2*(count-2))` -- the branch lengths from the new node to a and b.
- `values[key(hidden, x)] = .5*(dist(a, x)+dist(b, x)-gap)` -- distance from the new node to the others.

### rg
Recursive grouping (Choi et al., 2011) on the path metric with the PCC observed: finds parent and sibling relations
from distance differences, groups related nodes, adds hidden parents where no observed parent fits, and repeats.
- `phi = D[:, None, :]-D[None, :, :]` -- phi[a, b, k] = d(a, k) - d(b, k).
- `spread = np.nanmax(phi, axis=2)-np.nanmin(phi, axis=2)` -- a and b are siblings when phi is constant over k.
- `is_parent = np.nanmax(np.abs(phi-D[:, :, None]), axis=2) <= eps` -- b is a's parent when phi_abk = d_ab for all k.
- `if not related.any():` -- nothing related: group the most sibling-like pair so the loop always progresses.
- `root[find(a)] = find(b)` -- union-find: related nodes form families.
- `parent = next((p for p in members if all(is_parent[i, p] for i in members if i != p)), None)` -- an observed
  parent of the whole family, if any.
- `limbs.append(.5*(D[i, j]+(float(np.mean(D[i, ks]-D[j, ks])) if ks else 0.)))` -- else a new hidden parent: each
  member's limb length estimated from the distances.
- `setd(h, x, max(0., float(value)))` -- distances from the new hidden node to the other active nodes.

### corr_distance
- `C[np.ix_(ok, ok)] = np.corrcoef(M[:, ok], rowvar=False)` -- correlation between meters' columns (constant columns
  get 0).
- `return np.clip(1.-C, 0., 2.)[np.triu_indices(M.shape[1], 1)]` -- distance 1 - correlation, condensed.

### hierarchy
- `Z = linkage(np.clip(np.nan_to_num(dist, nan=1.), 0., None), method=method)` -- SciPy's agglomerative clustering.
- `if 1 < len(merged) < n:` -- every cluster formed along the way is a candidate line.

### star_residual
The residual of the simplest model (each meter's own branch and the trunk), whose correlations hint at shared
cables: two meters behind one cable share the part the star model misses.
- `return (Ym.ravel()-F@box_ls(F, Ym.ravel())).reshape(T, n)` -- the bounded fit and its residual per meter.

## file: standalone/topo/method/miqp.py

The tree MIQP (eq. 9): the best tree whose lines are taken from a given pool. One binary b_C per pool line; the
line's r and x are free only when b_C = 1; crossing lines exclude each other; the objective is crit. Algorithm 1
calls it for the first tree (900 s), in each pass's selection (60 s) and, with a cutoff, in certificates.

### scaled_factor
- `return factor_scaled(*model.gram(supports), model.yy)` -- the fit's normal equations in scaled coefficients.

### response_bounds
Optional tightening: for a target score level, the largest possible path sum of r (and of x) at each meter among all
fits scoring under that level. Adding these as constraints shrinks the relaxation without cutting off any tree that
scores under the level.
- `rhs = model.N*level-const` -- the residual budget a tree under the level can have.
- `if rhs < -roundoff:` -- no fit can reach the level: return None (the level is infeasible).
- `m.addConstr(res@res <= rhs)` -- the convex constraint: residual within budget (binaries dropped).
- `m.setObjective(gp.quicksum(inv[k]*phi[k] for k in ks), gp.GRB.MAXIMIZE)` -- maximise meter i's path sum.
- `out[block, i] = min(out[block, i], 1.05*upper+1e-9)` -- the dual bound with a 5% safety margin.

### _pool_claim
Turns the solver's status and bound into a claim that is safe to use: a bound that contradicts a tree known to be
feasible marks the solve as numerically failed (its claims are dropped) instead of trusting a false optimum.
- `bound_conflict = raw_bound is not None and known_in_scope and raw_bound > known+1e-5*(1.+abs(known))` -- a lower
  bound above a known feasible score is impossible.
- `return gp.GRB.NUMERIC, None, False` -- so the result is reported as NUMERIC with no bound.
- `excluded = cutoff_limit is not None and bound is not None and bound >= cutoff_limit` -- a proof that no tree in the
  pool scores below the cutoff (used by certificates).

### tree_miqp
- `lines = list(lines_of(pool, leaves))` -- the candidate lines (one binary each).
- `A, c, const, d = scaled_factor(model, supports)` -- the RSS as ||A phi - c||^2 + const over all candidate columns.
- `chosen = set(lines_of(warm, leaves)) & set(lines)` -- a warm start: the given tree's lines that are in the pool, with their fitted parameters;
  its score also becomes a known feasible value for _pool_claim.
- `sums = response_bounds(model, supports, A, c, const, d, level, .25*seconds)` -- the optional per-meter bounds
  (at most a quarter of the time).
- `m.addConstr(phi[pos[C]] <= ub[pos[C]]*v)` -- a line has a resistance only when chosen (big-M with the box bound).
- `m.addConstr(on[C]+on[D] <= 1)` -- crossing lines exclude each other, so every solution is a laminar tree.
- `m.addConstr(gp.quicksum(inside) <= len(W)-2)` -- the count cut: a node with |W| leaves holds at most |W| - 2 lines
  inside it (valid for trees; tightens the relaxation).
- `m.addConstr(gp.quicksum(on[C] for C in group if C in on) >= 1)` -- required groups (anchors): at least one of the
  given lines must be chosen.
- `m.setObjective((res@res+const)/model.N+gp.quicksum((model.alpha+extra.get(C, 0.))*v for C, v in on.items()))` -- crit: RSS / N plus the price of each chosen line.
- `found, status = m.SolCount > 0, int(m.Status)` -- a time-limited solve may stop with a good tree and an open gap.
- `status, bound, excluded = _pool_claim(status, bound, known, protected, cutoff_limit)` -- only safe claims leave.
- `family=canonical([*basis(leaves), *(C for C in lines if on[C].X > .5)]) if found else None,` -- the chosen tree.

## file: standalone/topo/method/search.py

Local search and node pricing. Line generation (Algorithm 1, lines 9-10) asks at every node for the best new line, a
union of 2 to c-1 of its c children: enumerated when c <= K = 9, solved by the node MIQP when the node is wider.
Swaps (line 12) replace a line by the best other union at its own node. **E2 hooks:** arm XG sets `wide_greedy`
(a greedy union in place of the node MIQP); SB sets `wide_node_miqp=False` (wide nodes skipped); X0 sets
`node_gamma=0` (no wide-node price); X240 gives the node MIQP 240 s (S: 60 s, XC: 3600 s).

### (module)
- `PRICING_TOL = 1e-7` -- a line must improve crit by more than this to count (H by N/2 times it).
- `THREADS = 1` -- one Gurobi thread per node MIQP, so evaluations run side by side.
- `SOLVES = []` -- every node MIQP's (children, seconds, status, gap), logged into the rows (E3: do they converge?).

### _record
- `SOLVES.append((c, round(float(m.Runtime), 1), int(m.Status), None if gap is None else round(gap, 6)))` -- status 2 is optimal within the configured solver tolerances for this node; status 9 indicates a time limit.

### _params
- `for key, value in dict(Threads=THREADS, TimeLimit=max(.01, seconds), MIPGap=1e-4, Seed=seed).items():` -- the node
  MIQP's limit, relative gap 1e-4 and a fixed seed (reproducible when solves finish).

### local_search
Best-improvement search over trees built from a fixed set of lines (Algorithm 1, line 5). A move removes one line,
or adds one and removes the lines it crosses (so the tree stays laminar).
- `S = frozenset(C for C in start if C in crosses)` -- start from the given tree's lines that are in the pool.
- `T = S-{C} if C in S else (S-crosses[C]) | {C}` -- the move for line C.
- `if value < move_value:` -- keep the best move of this sweep.
- `if move is None:` -- no move lowers the score: converged.

### columns
- `return np.column_stack(cols["p"]+cols["q"])/np.sqrt(model.sigma2)` -- explicit data columns of supports (whitened,
  divided by sigma), for the node MIQP's own least squares.

### node_miqp
Eq. (10) at one node: the best union of 2 to c-1 children as a new line, with every coefficient of the tree
refitted. Binary z_a says child a is in the new line. The new line's r enters the drops through products r z_a z_b
(meter rows of child a see the flow of child b), linearised by McCormick inequalities, so it is an exact MIQP.
- `pairs = [(a, b) for a in range(c) for b in range(a, c)]` -- one product column per pair of children (a <= b).
- `X[:, meters[a]] += 2*model.flow(kids[b], which)[:, None]` -- the column of u_ab: child a's meters see child b's flow
  (and child b's meters see child a's, below).
- `F = np.column_stack([columns(model, family), *new["p"], *new["q"]])` -- the tree's columns plus the product columns.
- `m.addConstr(z.sum() >= 2)` -- the new line joins at least 2 children ...
- `m.addConstr(z.sum() <= c-1)` -- ... and not all of them (that would be the node itself).
- `m.addConstr(gp.quicksum(1-z[a] for a in E)+gp.quicksum(z[a] for a in range(c) if a not in E) >= 1)` -- a no-good
  cut per excluded union (the certificate's flip test excludes the line under test).
- `z.Start = np.array([1. if a in set(start) else 0. for a in range(c)])` -- a warm start from a candidate union; which incumbent is found can depend on the start under a time limit.
- `m.addConstr(w[k] <= s*coef)` -- McCormick: w = r z_a z_b is at most r,
- `m.addConstr(w[k] >= s*coef-s*BOUND*(2-z[a]-z[b]))` -- and at least r when both children are in (exact at binary z).
- `m.setObjective((res@res+const)/model.N+model.alpha*(lines+1))` -- crit with one more line.
- `line = tuple(sorted(i for a in range(c) if z.X[a] > .5 for i in kids[a]))` -- the union found (its leaves).
- `raw_bound = float(m.ObjBound)` -- with return_bound, the proved lower bound (used to rule a node out).

### node_miqp_multi
Up to two new sibling lines at one node in one solve (lines that pay only together). Kept by the trim because
`best_addition` can call it, but the proposed settings never do (`node_pairs` is off); it was the candidate SP.
- `m.addConstr(z[:, a].sum() <= 1)` -- the new lines are disjoint.
- `m.addConstr(used[l] <= used[l-1])` -- symmetry breaking: line 2 only if line 1.
- `m.setObjective((res@res+const)/model.N+model.alpha*(old+used.sum())+extra*used.sum())` -- each used line pays its
  price.

### node_price
The extra price of a line found at a wide node (c > K children): gamma ln(2^c - c - 2) in H units (extended BIC),
because the node MIQP chose it among that many unions. gamma = 0.5 in the proposed settings; arm X0 sets 0.
- `return gamma*math.log(2**c-c-2)/(model.N/2)` -- converted to crit units.

### greedy_union
A greedy union search at a wide node: the best pair, then one-child additions or removals while they help. In the
proposed method it is only the node MIQP's warm start (`node_warm`); arm XG uses it in place of the node MIQP (a
labelled ablation). It gives no bound.
- `S, value = best_of([frozenset(start)]) if start else best_of([frozenset(p) for p in combinations(range(d), 2)])` -- start from the best pair (or the given union).
- `T, v = best_of([S ^ {a} for a in range(d)])` -- every one-child change.
- `if T is None or v >= value-PRICING_TOL:` -- stop when none improves.

### best_addition
At each node with at least three children, scan for a profitable new line. The function returns the best addition found
and tracks any wide nodes whose time-limited solves leave a better line possible.
- `current = Fitter(model, family).crit(tree)` -- the tree's score.
- `for node, kids in children(family, leaves).items():` -- every node of the tree.
- `extra = node_price(model, len(kids), node_gamma) if len(kids) > max_children else 0.` -- the wide-node price only
  at nodes wider than K.
- `if len(kids) > max_children and wide_greedy:` -- arm XG: the greedy union, never proved.
- `if not wide_node_miqp:` -- arm SB: a wide node is skipped (left unproved).
- `if node_warm:` -- the proposed method: the greedy union is the node MIQP's start ...
- `line, _, status, bound = node_miqp(model, tree, kids, node_seconds, return_bound=True, start=start)` -- ... and the
  node MIQP gives the line and a bound (240 s in X240).
- `upper = min(upper, value)` -- the line found gives an upper bound; it improves when it pays its price plus the
  wide-node price (`current-value-extra > PRICING_TOL`).
- `if bound is not None and bound > upper+PRICING_TOL:` -- a bound above a feasible value is a numerical failure.
- `ruled_out = bound is not None and bound >= current-extra-PRICING_TOL and not improves` -- the node is proved to
  have no paying line.
- `new = [U for U in unions(kids) if U not in set(family)]` -- a narrow node: every union is fitted (in chunks of
  200, one Fitter each).
- `info.update(gain=gain, pair=pair, certified=best is None and info["unproved"] == 0)` -- certified when nothing
  pays and every node was settled.

### node_swap
One sweep of swaps (Algorithm 1, line 12): each line, largest first, leaves the tree and the best union of its
parent's children takes its place if that lowers crit. The number of lines stays, so no price changes. Pricing only
adds lines; without swaps a line one lateral too wide or narrow would stay. **E2:** arm XW turns swaps off.
- `parent = min((v for v in family if set(L) < set(v)), key=len)` -- L's parent node in the tree without L.
- `kids = children(family, leaves)[parent]` -- the parent's children (L's children among them).
- `line, _, _ = node_miqp(model, rest, kids, node_seconds, start=start)` -- a wide parent: the node MIQP, started at
  L.
- `candidates, by = unions(kids), "enumeration"` -- a narrow parent: every union.
- `if v < value-PRICING_TOL:` -- the best replacement that lowers crit.
- `info["swaps"].append(dict(old=list(L), new=list(best), gain=current-value, children=len(kids), by=by))` -- logged.

## file: standalone/topo/method/identify.py

The study's Algorithm 1 module (in topo/, trimmed and folded to the revised Algorithm 1). `alg1.py` writes the same
steps out line by line and calls `solve`, `price`, `swaps`, `with_load`, `place_load` and `evidence` from here;
`identify` itself is what check 6 compares `alg1.py` with. The module docstring is the study's and still names files
the trim left out (anchored.py).

### (module)
- `os.environ.setdefault(_v, "1")` -- one BLAS thread per process, so parallel workers do not compete.

### Settings
Algorithm 1's settings. The proposed values (arm X240, `alg1.PROPOSED`) differ from these defaults:
`first_votes=3, first_seconds=900, rounds=8, until_stable=True, select_loop=True, labels=False, evidence=False,
node_gamma=0.5, node_swap=True, node_warm=True, node_seconds=240, short_seconds=long_seconds=60, flip_seconds=30,
start_seconds=5`. E2's ablations change one field each (main_cases.arm_settings): XG `wide_node_greedy=True`, X1
`first_votes=1`, XN `select=False`, XW `node_swap=False`, XE `end_steps=False`, XD `decided_step=False`, X0
`node_gamma=0`; SB `wide_node_miqp=False`. make_topo.py folds the on/off fields into the code, so topo/ has only the
proposed branches.
- `m: float = 4.6` -- ordinary line and rival decision margin in H units. The unmetered load's place uses m + ln 50.
- `K: int = 9` -- nodes with at most 9 children are enumerated; wider ones go to the node MIQP.
- `large_n: int = 35` -- the size above which `long_seconds` applies (both are 60 s in the proposed settings).
- `repairs: int = 10` -- at most 10 lines added per pass by line generation.
- `swap_passes: int = 3` -- at most 3 swap sweeps per pass.

### with_load
With the load modelled, every meter grouping enters the pool twice (with and without the load, leaf n), plus the load
beside each meter and the all-meters line (the load at the PCC).
- `out += [tuple(M), (*M, n)]` -- the grouping without and with the load.
- `out += [(i, n) for i in range(n)]` -- the load sharing a service cable with meter i.

### load_options
- `options.append((D, lines_of([(*C, n) if D is not None and set(D) <= set(C) else C for C in meter_tree], n+1)))` -- the load under line D: it joins D and every line above D.
- `options.append(("pcc", lines_of([*meter_tree, tuple(range(n))], n+1)))` -- the load at the PCC (beside the trunk).

### place_load
- `return min(((o, fit.crit(o)) for _, o in options), key=lambda x: x[1])` -- the best place by score.

### solve
Algorithm 1, lines 5-6 (and every selection): local search from the empty tree and each start (5 s each), the best
start searched to convergence, then the tree MIQP warm-started from it and tightened at its score; the better tree is
kept. The MIQP's claims are checked against the local search.
- `per = st.start_seconds*(1 if model.n <= st.large_n else 2)` -- the first sweep per start: 5 s (10 s above 35
  meters).
- `chosen, value = local_search(fitter, crosses, min(tried, key=lambda x: x[1])[0], math.inf, require)` -- the best
  start, searched until no move helps.
- `r = tree_miqp(model, lines, seconds, require=require, seed=st.seed, warm=chosen, known=value,` -- the tree MIQP
  (900 s for the first tree, 60 s in a selection), started at the converged tree.
- `if found_value < value:` -- the MIQP found a better tree: search it to convergence too.
- `status, bound = gp.GRB.NUMERIC, None       # the claimed optimum is improved by one move` -- an "optimum" that one
  move improves is a solver failure.
- `closed = status in (gp.GRB.OPTIMAL, gp.GRB.TIME_LIMIT) and bound is not None and value-bound <= tolerance` -- the feasible tree and lower bound meet the explicit tolerance for this candidate pool.

### price
Algorithm 1, lines 9-11: line generation (add the best paying line, scan again, up to 10 lines), then the selection:
the tree MIQP over the pass's starting lines and the added ones, which may drop old lines that no longer pay beside
the new ones. **E2:** arm XN (`select=False`) skips the selection; in topo/ it is folded on.
- `scan = lambda T: best_addition(model, T, st.K, st.node_seconds, wide_node_miqp=st.wide_node_miqp,` -- one scan
  with the settings' limits and switches.
- `while best is not None and len(added) < st.repairs:` -- add lines while one pays (at most 10).
- `again, re_solve = solve(model, [*universe, *tree], [frozenset(tree)], seconds, st, require)` -- the selection.
- `if fit.crit(again) < fit.crit(tree)-1e-12:` -- keep the selection's tree only if it scores better.

### swaps
- `for passes in range(1, st.swap_passes+1):` -- up to 3 sweeps of node_swap, until a sweep swaps nothing.

### evidence
The load's evidence (eq. 12) compares scores in the supplied candidate pools with the load enabled and disabled.
The two solver bounds, when available, bound this restricted comparison. alg1.py reports it when the load is
modelled. X240's study path disables this diagnostic; the standalone computes it with two additional solves.
- `off = model.without_load()` -- the same data and sigma^2 with u = 0.
- `tree0, info0 = solve(off, meter_pool, [frozenset(meter_tree)], seconds, st)` -- the no-load pool solve with the meter-only tree as a start.
- `_, info1 = solve(model, pool, [frozenset(tree)], seconds, st)` -- the corresponding load-enabled pool solve.
- `return dict(estimate=half*(U0-U1), lower=None if L0 is None else half*(L0-U1),` -- D in H units, with its bounds.

### identify
The study's Algorithm 1 in one function (what main_cases.one runs for every arm of E1, E2, E3, E6). `alg1.py` is the
same steps written out; check 6 runs both and compares the trees.
- `if Ppcc is not None:                                                     # line 1: the gate` -- with the PCC
  power, the balance and the gate.
- `model = Model(P, Q, Y, V0sq, u, st.lam, p_s=st.p_s)                     # line 2` -- the model.
- `trees = builder_trees(P, Q, Y, V0sq, u)                                  # line 3` -- the nine builder trees.
- `votes = Counter(C for t in trees for C in set(canonical(t)))` -- line 4: each grouping's votes.
- `groupings = canonical(C for C in groupings if votes[C] >= st.first_votes)` -- the pool: 3 votes or more (arm X1:
  1 vote).
- `starts = [frozenset(place_load(model, t)[0]) for t in trees]` -- with the load, each builder tree with the load at
  its best place.
- `tree, first = solve(model, pool, list(dict.fromkeys(starts)), st.first_seconds or seconds, st)   # lines 5-6` -- the first tree (900 s).
- `tree, pool, rounds, stop = passes(model, tree, pool, st, say)            # lines 7-14` -- the passes.
- `out["path"] = [list(tuple(i for i in C if i < n)) for C in sorted(tree, key=len, reverse=True) if n in C]` -- with
  the load: the lines that hold it (its path to the transformer).

### passes
Algorithm 1, lines 7-13: at most 8 passes of line generation + selection, then swaps; the first pass that leaves the
tree unchanged ends them.
- `tree, pinfo = price(model, tree, start_lines, [], seconds, st)       # generation, then the selection` -- the
  selection's universe is the pass's starting lines (not the whole pool).
- `tree, record["swap"] = swaps(model, tree, [], st)` -- the swaps.
- `if set(canonical(tree)) == round_start:` -- unchanged: stable, stop.

### place_costs
- `return [(model.N/2*(c-costs[0][0]), D, o) for c, D, o in costs]` -- every place of the load with its gap to the
  best, in H units.

## file: standalone/topo/runs/node_study.py

The simulated world shared by every experiment: a feeder (its network, its customers' loads, its meters' errors), the
simulator that turns a feeder into hourly readings, and small helpers (the model of a data set, the score H, the
node flip tests). The main cases (main_cases.Case) reuse the Simulator with their own network and real load profiles.
Everything is deterministic in the feeder's seed, and each hour's meter noise has its own random stream, so two runs
that differ only in the probing orders see the same noise (paired comparisons).

### (module)
- `SEED = 20261128            # study key; every random stream starts from it` -- the study's master seed.
- `BASE_KV, BASE_MVA = .4, .2` -- per-unit bases: 0.4 kV, 0.2 MVA.
- `BASE_KW = BASE_MVA*1000.` -- 200 kW per pu: orders are logged in kW (pu x BASE_KW).
- `M = 4.6                    # margin of decisions, score units (as in Algorithm 1)` -- the margin m.

### Feeder
The 12-meter check feeder of the standalone (alg2_smoke) and the development feeders: one wide junction feeding
`blocks` laterals of `per` meters, an optional hidden shared segment and optional root lines (cabinets).

### Feeder.n
- `return self.blocks*self.per` -- the number of meters.

### Feeder.name
- `out = (f"d{self.blocks}_p{self.per}_r{self.r_shared:g}_e{self.excitation:g}_h{self.hours}_s{self.seed}"` -- a name
  that encodes every parameter, used as the row key.

### LoadFeeder
A Feeder with one unmetered load at a lateral's bus (or at the LV board): the check feeder of the load path.

### LoadFeeder.name
- `return super().name+(f"_L{self.hidden[0]}x{round(100*self.hidden[1])}" if self.hidden else "")` -- the load's
  block and share in the name.

### LoadFeeder.hidden_load
- `x = (1.+.8*np.sin(2*np.pi*(t/96-.55)))*np.clip(1+.04*rng.normal(size=t.size), .5, 1.5)` -- an evening peak with
  4% noise, from its own random stream.
- `pl = share*float(p.sum(1).mean())*x/x.mean()` -- scaled so its mean is `share` of the metered mean power.
- `return (1 if block < 0 else 100+block), pl, pl*math.tan(math.acos(.95))` -- its bus, P, and Q at power factor
  0.95.

### LoadFeeder.source_lines
- `return sorted((C for C in truth(self)[0] if block <= set(C)), key=len)` -- the true lines above the load: the
  load's true path, used to score whether the method placed it right.

### LoadFeeder.truth_leaves
- `return [(*C, self.n) if C in src else C for C in truth(self)[0]]` -- the true tree over n + 1 leaves.

### block_meters
- `return [tuple(range(j*f.per, (j+1)*f.per)) for j in range(f.blocks)]` -- meters 0..per-1 on lateral 0, and so on.

### truth
The true meter groupings (lines) of a feeder: what every accuracy measure compares with.
- `if hasattr(f, "truth"):                # a feeder of another layout (main_cases.Case) answers itself` -- a main
  case knows its own truth.
- `return canonical([*flat, *([target] if target else []), *root_lines(f)]), flat, target` -- laterals, the shared
  segment's line and the root lines.

### root_lines
The cabinet lines (root lines) of a feeder: the lines the certificate is about.
- `return [tuple(sorted(i for j in b for i in bm[j])) for b, _, _ in f.roots]` -- each root line's meters.

### lateral_parent
- `return 200+k` -- a lateral hangs from the deepest root line holding it (bus 200 + k), else the trunk end.

### network
The circuit for the power flow: buses and branches with resistances (ohm).
- `edge(0, 1, TRUNK[0])` -- the transformer's bus 0 to the LV board, bus 1.
- `edge(lateral_parent(f, j), 100+j, rng.uniform(.03, .05))` -- each lateral's cable (random length from the seed).
- `edge(100+j, labels[i], rng.uniform(.015, .025))` -- each meter's service cable.

### loads
Quarter-hour loads of every meter for the history plus one extra day (the probing day).
- `if getattr(f, "profiles", ()):         # a feeder with real customer profiles (main_cases.Case) answers itself` -- main cases use real EDP profiles instead.
- `p = mean*np.clip(1+.3*day[:, None]+f.excitation*own+.04*rng.normal(size=(4*H, f.n)), .1, 3.)` -- a daily shape,
  each meter's own hourly variation (the excitation that identifies its cable) and quarter-hour noise.
- `v0 = 1.02+.002*day+.001*rng.normal(size=H).repeat(4)` -- the transformer voltage.

### Meters
The meters' errors: fixed gains per meter (physics.Meters) and per-hour noise.

### Meters.__init__
- `self.base = physics.Meters(f.n, [SEED, f.seed, f.blocks, f.per], v_noise=f.v_noise)` -- gains drawn once per
  feeder; E6's noise settings change `v_noise`.

### Meters.read
- `rng = np.random.default_rng([SEED, 4, self.f.seed, self.f.n, hour0+k])` -- each hour's noise from its own stream:
  a probing order changes the loads, never the noise draw.
- `out["V"].append(v[k]*(1+b.v_gain+e(n, b.v_noise)))` -- voltage reading = true value x (1 + gain + noise).
- `out["Ppcc"].append(s[k].real*(1+b.pcc_gain[0]+e((), b.pq_noise)))` -- the PCC meter's power reading.
- `return dict(P=out["P"], Q=out["Q"], Y=out["V0"][:, None]**2-out["V"]**2, V0sq=out["V0"]**2,` -- the readings in
  the model's form: Y = V0^2 - V^2 from the measured voltages.

### Simulator
The world of every experiment: given a feeder, it returns readings for any hours, with or without probing orders.

### Simulator.__init__
- `self.net, self.labels = network(f)` -- the circuit.
- `self.p, self.q, self.v0 = loads(f)` -- all quarter-hour loads, history and probing day.
- `self.extra = f.hidden_load() if getattr(f, "hidden", ()) else None` -- E5: the unmetered load, seen by the PCC
  meter only.

### Simulator.hours
The readings of `count` hours from hour `first`. A probing order is extra power at the meters during these hours (a
battery or EV behind the meter, so the meter measures it); the power flow then gives the voltages it causes.
- `p += np.asarray(order, float)[None, :]` -- the order's active power added to each meter's load.
- `order, v, s, _ = physics.power_flow(self.net, self.labels, p, q, v0, extra)` -- the AC power flow at every quarter
  hour.
- `return self.meters.read(first, h(p), h(q), h(v), h(v0), h(s))` -- hourly averages, then the meters' errors.

### Simulator.history
- `return self.hours(0, self.f.hours)` -- all history hours, no orders.

### join
- `return {k: np.concatenate([a[k], b[k]]) for k in a}` -- appends one hour's readings to the data (the probing day
  adds an hour at a time).

### code_version
The code a run executes, written into every row (F3, 2026-12-04): the git commit and whether tracked files under
the top folder differ from it.
- `commit = subprocess.run(["git", "rev-parse", "HEAD"], cwd=here, capture_output=True, text=True,` -- the
  commit (None without git, as in a copied standalone) ...
- `_CODE = dict(commit=commit, dirty=dirty)` -- ... read once per process.

### model_of
- `u = balance(data["P"], data["Q"], data["Y"], data["V0sq"], data["Ppcc"], data["Qpcc"])` -- the unmetered power.
- `load = abs(load_share(data["P"], u)) >= GATE` -- the gate, unless the caller fixes it (a probing day keeps its
  start's decision so every tree of the day has the same leaves).

### score
- `return Fitter(model, lines).crit(lines)*model.N/2` -- H of a tree, in half-BIC units. Every gap, margin and
  decision in Algorithm 2 is a difference of these.

### widest
- `node, kids = max(children(fam, model.leaves).items(), key=lambda kv: len(kv[1]))` -- the node with the most
  children.

### union_search
A quick local search over child unions supplies a feasible starting point for the node MIQP. The starting point can affect the incumbent returned under a time limit.
- `S, value = (start, best_of([start])[1]) if start is not None else \` -- start from the given union or the best
  pair.
- `T, v = best_of([S ^ {a} for a in range(d)])` -- one-child changes while they help.

### node_scan
The node MIQP at one node with its flip test: the best new line there, the most any union can gain (from the bound),
and the best other union. Used by node_probe2's questions (a new line at a wide node).
- `line, value, status, bound = node_miqp(model, tree, kids, seconds, seed, return_bound=True, start=start)` -- the
  best union S*.
- `max_gain = (base-min(bound, upper))*half` -- the most any union could gain, from the proved bound.
- `line2, _, status2, bound2 = node_miqp(model, tree, kids, seconds, seed, return_bound=True, exclude=[chosen],` -- the
  runner-up: S* excluded.
- `out["decision"] = "present" if present else ("absent" if max_gain is not None and max_gain <= -M else "open")` -- present when S* gains m and beats every other union by m; absent when no union can gain within m.

### node_label
The node flip test of a line of the tree (the certificate's first part): take the line out; compare the tree with
every tree that differs at that node by one line (no line there, or any other union of the node's children, from the
node MIQP with the line excluded and its proved bound). Decided when every alternative scores at least m worse.
- `parent = min((C for C in fam if set(line) < set(C)), key=len)` -- the line's parent node.
- `gap_flat = (Fitter(model, rest).crit(rest)-h_tree)*half` -- how much worse the tree is without the line.
- `same = [chosen ^ {load}] if load is not None and 2 <= len(chosen ^ {load}) < len(kids) else []   # the load alone` -- with the load, the union differing only by the load is the load's place question, not a rival: excluded too.
- `other, _, status, bound = node_miqp(model, rest, kids, seconds, seed, return_bound=True,` -- the best other union
  and the bound over all other unions.
- `gap_other_low = ((min(bound, refit) if bound is not None and bound <= refit+1e-7 else -math.inf)` -- the proved
  lower end of how much worse any other union is (no bound: minus infinity, never decided).
- `out["decision"] = "decided" if out["gap_low"] >= M else "open"` -- decided at margin m.

### grouping_f1
- `return 2*len(found & true)/(len(found)+len(true))` -- F1 of the lines: shared lines over the average count.

## file: standalone/topo/runs/main_cases.py

The main case set: 8 layouts x seeds x 2 draws. A layout fixes the network (children of the LV board, cabinets and
their cables); each evaluation (seed, draw) draws its own customers (real EDP home profiles) and days. The A layouts
have plain homes; each M layout is the twin of an A layout (same network, customers, days and noise) with 60% of the
meters a microgrid's PCC (PV and a battery behind it). Every experiment runs on these cases (`make_main`), and every
accuracy table compares with `Case.truth()`. The module docstring is the study's (it names commands of the full
`ptid` module that the trim left out).

### (module)
- `LOAD_SCALE = 3.` -- EDP home profiles are scaled by 3 (houses, mean about 0.7 kW).
- `FUSE_KW = 14.5` -- no home draws more than its main fuse in an hour.
- `"mg_balanced": dict(share=.6, kwp=(2., 4.), bat_kw=(3., 6.), hours=4., tou=0., room=1., import_kw=FUSE_KW,` -- the
  M layouts' setting: 60% microgrids, 2-4 kWp PV, 3-6 kW batteries of 4 hours, self-balancing; the battery's full
  power is the room a probing order can use.
- `PV_DIR = Path(__import__("os").environ.get("STANDALONE_DATA", Path(__file__).resolve().parents[2]/"data"))/"pvgis_oviedo_2019"` -- the PV data (the server's E5 runs point STANDALONE_DATA at ~/Topo's data).
- `DATA_HOURS = 192+24` -- every random draw covers 8 days plus the spare (probing) day and is cut to the case's
  length, so hour h is the same at any case length (x + 1 and (x + 1) + 0 compare on the same days).
- `MIXES = {"base": (.15, .55, .30),     # shares of child kinds: home, lateral, split` -- child kinds: a single home
  15%, a lateral of 3-4 homes 55%, a split lateral (3 homes on a sub-lateral plus 1-2 homes) 30%.

### later_days
- `return [np.random.default_rng([*key, 1, d]) for d in range(max(0, -(-(hours-DATA_HOURS)//24)))]` -- days beyond
  DATA_HOURS each from their own stream (a longer case adds days without changing the first ones).

### pv_profiles
- `local = k+1+(dst[0] <= k < dst[1])` -- PVGIS hours are UTC; shifted to Spanish local time (CET/CEST).

### Case
One evaluation's feeder: children, cabinets (root lines), customers, days, DERs and an optional hidden load (E5).

### Case.n
- `return sum(sum(k) for k in self.kids)` -- meters: the homes of all children.

### Case.blocks
- `return len(self.kids)` -- for node_study.Meters' seed.

### Case.per
- `return 0` -- node_study's interface (no equal blocks here).

### Case.name
- `return f"main_{self.label}{tag}_n{self.n}_s{self.seed}"` -- e.g. main_edp_dev_A1_0_n52_s81; a hidden load adds
  its tag (_hcabinet10homes).

### Case.key
- `return zlib.crc32(f"{self.twin or self.label}|{self.seed}".encode())` -- the random key: an M case uses its A
  twin's key, so both have the same customers, days and noise.

### Case.mg
- `is_mg = rng.random(n) < d["share"]` -- which meters are microgrids, and their PV, roof, battery, from the case's
  stream.

### Case.mg_room
- `return self.mg()[3]*DERS[self.der]["room"] if self.der else np.zeros(self.n)` -- the kW each meter can move for an
  order: its battery's power (0 at plain homes in M; A homes get their room in probe_cert).

### Case.mg_net
The microgrid PCC's net power: load minus PV plus the battery's own schedule (self-consumption).
- `day0 = int(rng.integers(PV_DAYS[0], PV_DAYS[1]-DATA_HOURS//24))` -- the PV window's first day, drawn per case.
- `net = p-sun*kwp[None, :]*np.clip(1+.05*rng.normal(size=p.shape), 0., None)` -- load minus PV (5% noise).
- `want = np.where(net[t] < 0, np.minimum(-net[t], bat), -np.minimum(np.clip(net[t], 0., None), bat))` -- self-consumption: charge from surplus, discharge while importing.
- `b = np.minimum(b, np.maximum(DERS[self.der]["import_kw"]-net[t], 0.))` -- never import beyond the fuse.

### Case.loads
- `return self.mg_net(p*BASE_KW)/BASE_KW, p*TAN_PF, v0` -- M cases: the PCC's net P; Q from the loads at pf 0.95.

### Case.demand
- `x = np.minimum(pool_profiles(self.pool)[np.array(self.profiles)][:, self.start:self.start+H].T*self.scale,` -- each meter's EDP customer, from the case's start day, scaled, capped at the fuse.
- `e, z = rng.normal(size=(4*DATA_HOURS, self.n)), rng.normal(size=DATA_HOURS)` -- noises drawn for DATA_HOURS first
  (the same data at any length).
- `p = np.repeat(x, 4, axis=0)*np.clip(1+.04*e[:4*H], .5, 1.5)/BASE_KW` -- hourly values held over 4 quarter-hours
  with 4% noise, in pu.

### Case.source_host
- `return 300+split[0] if split else 100+[j for j in inside if self.kids[j] != (1,)][0]` -- E5's "end" place: the
  sub-lateral bus of the first split lateral behind the first cabinet ("board" is bus 1, "cabinet" bus 200).

### Case.hidden_load
E5's unmetered load at bus 900 (on its own 0.02 ohm cable from its host bus): homes, lights, a charger or
unregistered PV, scaled to `share` of the metered mean power.
- `who = rng.choice(free, max(1, round(share*self.n)), replace=False)` -- "homes": unmetered EDP customers of the
  same pool.
- `p = (p*(target/p[:4*DATA_HOURS].mean()))[:4*H]    # their real shape, at the share's mean` -- scaled to the share.
- `return 900, (-target*x/x[:4*DATA_HOURS].mean())[:4*H], np.zeros(4*H)` -- "pv": negative power (generation).

### Case.source_lines
- `true, out, b = set(self.truth()[0]), [], self.source_host()` -- walk up from the load's host bus ...
- `if g in true and g not in out:` -- ... collecting the true lines above it: the load's true path.

### Case.truth_leaves
- `return [(*C, self.n) if C in src else C for C in self.truth()[0]]` -- the true tree with the load as leaf n.

### Case.kid_meters
- `out.append(tuple(range(i, i+sum(k))))` -- meters numbered child by child.

### Case.singles
- `return [m[0] for k, m in zip(self.kids, self.kid_meters()) if k == (1,)]` -- the single homes.

### Case.root_lines
- `return [tuple(sorted(i for j in kids for i in km[j])) for kids, _, _ in self.roots]` -- each cabinet's meters: the
  cabinet lines that the certificate and "cabinet lines found / certified" are about.

### Case.truth
The true tree: every group of two or more meters behind one cable.
- `laterals = [m for m in km if len(m) >= 2]` -- laterals (a single home is a leaf).
- `subs = [m[:k[0]] for k, m in zip(self.kids, km) if len(k) == 2 and k[0] >= 2]` -- sub-laterals (the 3 homes at
  a split lateral's end).
- `return canonical([*flat, *self.root_lines()]), flat, None` -- plus the cabinet lines.

### Case.cabinets
- `return max(self.cabinet)+1 if self.cabinet else 1` -- the number of cabinets fed from the transformer (1 here).

### Case.cabinet_bus
- `return 1 if self.cabinets == 1 else 10+self.cabinet[j]` -- the LV board, bus 1.

### Case.parent
- `return 200+min(inside, key=lambda k: len(self.roots[k][0])) if inside else self.cabinet_bus(j)` -- a child hangs
  from the deepest cabinet holding it, else the LV board.

### Case.network
- `rng = np.random.default_rng([SEED, 12, self.topo] if self.topo else [SEED, 12, self.key] if self.profiles` -- the
  cable draws come from the layout's fixed topology: every evaluation of a layout has the same cables.
- `edge(self.cabinet_bus(kids[0]) if parent < 0 else 200+parent, 200+k, r)` -- each cabinet's short cable (0.0025
  ohm): weak evidence, the hard part of the problem.
- `edge(self.parent(j), 100+j, lat)` -- a lateral cable (0.03-0.05 ohm) ...
- `edge(100+j, 300+j, sub)` -- ... and a sub-lateral (0.035-0.05 ohm).
- `edge(self.source_host(), 900, .02)` -- E5: the hidden load's cable, drawn last so the twins share the others.

### pool_profiles
- `return load_pool(name)[0]` -- the EDP profiles of the development or test pool (cached).

### draw_kids
- `kids.append((3, int(rng.integers(1, 3))))` -- a split lateral: 3 homes on the sub-lateral, 1-2 at the lateral's
  bus.

### make_main
One evaluation of a layout: the layout's fixed network, with customers and days drawn for (seed, draw).
- `topo = zlib.crc32(f"main|{spec.get('topo', layout)}".encode())` -- the topology key from the layout's name (M1 uses
  A1's).
- `roots.append((tuple(sorted(free[:size])), float(spec["r"]), parent))` -- each cabinet takes its share of the
  children (A1: 12 of 16; A2s2: 15 then 10 nested; A2p: 8 and 7 side by side; N0: none).
- `profiles = tuple(int(i) for i in lr.choice(pool_profiles(pool).shape[0], n, replace=False))` -- one EDP customer
  per meter, drawn per evaluation.
- `return Case(kids=kids, roots=tuple(roots), label=label, seed=seed, profiles=profiles, pool=pool,` -- the start day
  is drawn too.

### prune
Algorithm 1, line 15: drop lines that no longer pay: while removing some line raises H by less than its node's
extra price (gamma ln(2^c - c - 2) at wide nodes), remove the one with the smallest margin. Pricing only adds, so a
line added early can stop paying once a later line explains the same data. (E2's XE turns it off with the other end
steps.)
- `price = gamma*math.log(2**c-c-2) if c > K else 0.` -- the wide-node price of the line's parent node.
- `margin = score(model, rest)-h-price` -- what the line is worth beyond its price.
- `if margin < 0 and (worst is None or margin < worst[0]):` -- remove the worst non-paying line first, then repeat.

### right_paths
- `ok = [{C for C in tree if i in C} == {C for C in true if i in C} for i in meters]` -- a meter's path is right when
  the set of lines above it is exactly the true set. Reported second, after MAST accuracy.

### mast_metrics
- `return mast.metrics(tree, f.truth()[0], f.n)` -- the MAST accuracy: the accuracy measure of every table.

## file: standalone/topo/runs/node_probe2.py

The ladder's Algorithm 1 and certificate. `refit` is Algorithm 1 as the probing ladder runs it: at the rung's start
(on D − k passive days for a D-day case) and at the end of every probing day (on all data). It also holds the end steps (`finish`,
`decided`), the leaf moves (`move`, `polish`, `meter_moves`), the certificate (`certify`), the load's place
(`load_place`) and the outcome record of a tree against the truth (`outcome`). `alg2.configure` sets the module's
inputs (CAPS, ST = X240, KEEP_MARGIN = PREV_POLISH = m). The module docstring is the study's earlier N10 design.

### (module)
- `CAPS = {ARM: (150., 2000.)}` -- the CNY caps per hour and per day; `alg2.configure` sets (2000, 30000).
- `SPLITS, SECONDS = (1, 2, 3), 60.` -- default limit for node scans and flip tests in the probing step. The root swap in X240's refit uses ST.node_seconds (240 s).
- `ST = settings(SHORT)["D"]` -- Algorithm 1's settings for refit; `alg2.configure` replaces them with X240.
- `KEEP_MARGIN = 0.       # with KEEP_BETTER: the new tree must beat the day's starting tree by this much (m: a change made` -- set to m by configure: the day's tree changes only on decided evidence.
- `PREV_POLISH = 1e-3     # the end of a probing day polishes its leader with moves gaining more than this. main_cases sets m` -- set to m by configure: the leader's polish moves a meter only for m.

### move
One leaf move: leaf i leaves every line and joins every line that holds `dest`. Used for meter moves (polish, the
one-meter check, questions) and for moving the load's place.
- `target = None if dest is None else set(dest)-{i}` -- the destination's other leaves.
- `if target is not None and target <= s:` -- a line that holds the destination gets i back.
- `if 2 <= len(s) < leaves:` -- lines left with fewer than 2 leaves (or all of them) drop out.

### meter_options
- `moved = move(tree, i, dest, leaves)` -- every destination: the root or under any line of the tree.
- `if cross is not None and (i in cross) == (dest is not None and set(dest)-{i} <= set(cross)):` -- with `cross`,
  only moves that take i into or out of that line (the one-meter check).
- `if moved != tree and laminar(moved) and all(moved != T for _, T in out):    # (move keeps a tree laminar)` -- distinct, laminar trees only (crossing trees abandoned).

### meter_moves
- `best[i] = min(((fit.crit(T)*half-h0, dest, T) for dest, T in cands), key=lambda x: x[0])` -- each leaf's best
  move and its gap H(moved) - H(tree); one Fitter over all candidate trees of that leaf.

### load_place
The unmetered load's path consists of the lines holding it. The place gap is the smallest score rise among its
alternative moves in this tree. The location is decided at m + ln 50. The simulation records whether the path
matches the truth in `outcome`.
- `path = [list(i for i in C if i != s) for C in sorted(tree, key=len) if s in C]` -- the lines holding leaf n,
  smallest first.
- `move_ = meter_moves(model, tree, model.n, which=[s]).get(s)` -- the load's best move.
- `return dict(path=path, place=path[0] if path else "root", gap=gap, decided=gap >= PLACE_MARGIN,` -- decided at
  PLACE_MARGIN = m + ln 50 ≈ 8.51, a fixed location margin; the code does not count rivals to set it.

### polish
- `best = min(meter_moves(model, tree, n).items(), key=lambda kv: kv[1][0], default=None)` -- the best single-leaf
  move over all leaves.
- `if best is None or best[1][0] >= -margin:` -- stop when no move lowers H by more than `margin` (1e-3 in Algorithm
  1's end steps; m for a probing day's leader).

### certify
The certificate of a cabinet line (Algorithm 1, line 17): the node flip test (no other tree that differs at the
line's node by one line scores within m) and the one-meter check (no move of one meter into or out of the line scores
within m). Both must hold.
- `lab = node_label(model, tree, line, seconds)` -- the node flip test (node MIQP with the line excluded, 60 s).
- `gap = min((g for g, _, _ in meter_moves(model, tree, n, cross=tuple(line), which=range(model.n)).values()),` -- the
  least H rise over every one-meter move across the line's boundary.
- `decided=lab["decision"] == "decided" and gap >= M)` -- certified when both gaps are at least m.

### meter_lines
- `g = tuple(i for i in C if i < n)` -- each line's meter grouping (the load leaf dropped); used to compare a tree
  with the truth on meters only.

### outcome
A tree against the truth, as every ladder row records it: which true cabinet lines are found and certified, large
wrong lines and whether they are certified, missing laterals, F1, and the load's place.
- `found = [rl in set(meter) for rl in roots]` -- each true cabinet line: in the tree?
- `cert = [certify(model, tree, line_of[rl], n, seconds) if ok else None for rl, ok in zip(roots, found)]` -- the
  certificate of each found cabinet line.
- `extra = [dict(line=list(C), **certify(model, tree, line_of[C], n, seconds)) for C in set(meter)-set(true)` -- wrong
  lines over half the meters, each certified or not ...
- `wrong=sum(x["decided"] for x in extra), wrong_node=sum(x["node"] == "decided" for x in extra),` -- ... a certified
  wrong line of more than half the meters increments `wrong`. Smaller false lines fall outside this count.
- `out["load"]["path_right"] = sorted(map(tuple, place["path"])) == sorted(f.source_lines())` -- E5: the load's path
  against the truth.

### hour_fit
- `return round((rss-model.n)/math.sqrt(2*model.n), 2)` -- how well the tree explains the last hour (about N(0, 1)
  when the model holds); logged only.

### finish
Algorithm 1, line 14: the root swap, then the single-meter polish. Root swap: the largest line leaves when it holds
another line, and the node MIQP's best union at the root takes its place when it pays.
- `raise ValueError("finish of a crossing tree")` -- crossing trees are refused.
- `flat, L = question(tree)` -- the tree without its largest line (when that line holds another).
- `scan = node_scan(model, flat, seconds, node=node, flip=False)` -- the node MIQP at the root (time limit:
  `seconds`, 240 s from alg1.py, X240 in main_cases.one, and X240 in the ladder's refit).
- `if score(model, swapped) >= score(model, tree):` -- keep the old tree unless the swap lowers H.
- `return polish(model, swapped, model.n, margin)` -- then the polish.

### decided
Algorithm 1, line 16: remove the line with the smallest deletion score increase while that increase is below m.
Every retained line meets the deletion threshold in the final tree. E2's XD disables this step.
- `rise = {C: score(model, canonical(D for D in tree if D != C))-h for C in tree}` -- each line's worth.
- `if rise[C] >= margin:` -- every line is worth m or more: done.

### on_leaves
- `return canonical(C for C in (tuple(i for i in C if i < model.leaves) for C in tree) if 2 <= len(C) < model.leaves)` -- a tree restated on the model's leaves (the load leaf dropped when the model has none).

### refit
Algorithm 1 inside the ladder: identify (X240) on all data, the root swap and polish, prune, the decided step. At a
day's end it is weighed against the day's leader (`prev`): the leader is finished the same way and kept unless the
rerun beats it by more than m.
- `out = identify(data["P"], data["Q"], data["Y"], data["V0sq"], data["Ppcc"], data["Qpcc"], ST)` -- Algorithm 1
  with the proposed settings (set by alg2.configure).
- `start = out["lines"] if out["gate"]["load"] else out["tree"]` -- with the load, the lines over n + 1 leaves (the
  load keeps its place).
- `tree, moves = finish(model, [tuple(g) for g in start], ST.node_seconds)` -- root swap and polish; the root swap's
  node MIQP gets Algorithm 1's limit (240 s), as in alg1 (60 s until 2026-12-04, F1 of EXPERIMENTS.md section 6).
- `raise ValueError("refit made a crossing tree")      # a tree laminar: this would be a bug` -- a guard.
- `old, old_moves = finish(model, on_leaves(prev, model), ST.node_seconds, PREV_POLISH)` -- the leader, with the same
  root swap, polished only by moves worth m.
- `if score(model, old) <= score(model, tree)+KEEP_MARGIN:` -- keep the leader unless the rerun is better by m.

## file: standalone/topo/runs/node_ladder.py

Three helpers of the root swap (from the study's N9 ladder; the docstring is that test's).

### (module)
- `GAMMA, SECONDS = .5, 60.` -- the wide-node price's gamma.

### question
- `L = max(tree, key=lambda C: (len(C), C)) if tree else None` -- the tree's largest line.
- `if L is None or not any(set(C) < set(L) for C in tree):` -- a lateral (holds no line): nothing to take out.
- `return canonical(C for C in tree if C != L), L` -- flat (the tree without it) and the line.

### root_of
- `node = max(kids, key=len)` -- the root node (all leaves) and its children.

### final_tree
- `need = 0. if replaces or c <= K else GAMMA*log(2**c-c-2)` -- no price when the union replaces the line taken out;
  else the wide-node price.
- `return canonical([*flat, tuple(scan["line"])]) if scan["gain"] > need else flat` -- add the union when it pays.

## file: standalone/topo/runs/node_pipeline.py

### (module)
- `SHORT = Settings(rounds=2, repairs=10, short_seconds=20, long_seconds=20, flip_seconds=10, node_seconds=30,` -- short limits of an early test; only node_probe2's default ST is built from them, and alg2.configure replaces it.

## file: standalone/topo/runs/node_roots_e2e.py

### settings
- `return {"B": replace(st, wide_node_miqp=False, node_swap=True), "D": replace(st, node_gamma=.5, node_swap=True)}` -- the early arms B and D; node_probe2's default ST is D, replaced by X240 in alg2.configure.

## file: standalone/topo/runs/probe_cert.py

Algorithm 2's probing day (the module docstring is its full description, steps 0-4). Information flow of one rung
(`split_rung`): Algorithm 1 on the D − k passive days of a D-day case (`node_probe2.refit`) → k × `probing_day`: `probe_day` (24
closed-loop hours: questions, calibration, the hour's order, the simulator's response) → `day_end` (the leader climbs,
then Algorithm 1 on all data may replace it by m) → `outcome` against the truth. alg2.py calls `split_rung` (through
`main_cases.probe_one` in the study). The switches folded by make_topo.py are fixed here: STEADY, NEW_LINES, END_CLIMB
on, ADDITIONS on (up passed), WEIGHTS = accuracy with a_R = 1, PI = decided, KAPPA = usefulness with p0 = 1/2
(KAPPA_HALF), PHI on, devices 0.

### (module)
- `AGG_SHARE = .25` -- the hour's power cap: a quarter of the customers' mean demand (`order_cap`).
- `SAMPLE_HOURS = (3, 9, 13, 19, 21)` -- the clock hours at which the passive rate e_R(0) and the order rate (PHI) are
  estimated.
- `Z_DAY = 0.             # dropped (the user, 2026-12-04, D3: "just drop Z and keep kappa_R"): a question is answered` -- the required gap is fixed at m for ordinary questions and m + ln 50 for alternative unmetered-load locations.
- `ORDER_TAN = float(np.tan(np.arccos(.95)))   # orders draw Q at the loads' power factor (the case's 0.95)` -- an
  order of u kW draws 0.33 u kvar.
- `ORDER_GAP = .01` -- sets a 1% relative gap target for each solver call; inspect the returned score and bound for the actual order.
- `ORDER_SECONDS = 20.` -- sets the nominal 20 s solver budget. Shortlist enumeration and model construction take additional time.
- `KAPPA_MIN = .25` -- kappa_R's floor.
- `CLIMB = 10` -- at most 10 climbs to a better rival in `climb`.
- `LEAD_MARGIN = M` -- the leader changes only by m (0: the best-scored tree every hour, until 2026-12-04).
- `ROOT = 2.` -- recorded in `run_switches` only (a_R = 1 here).
- `PASSIVE_HOURS = 168` -- recorded only (PI = "week" is not the default).
- `NEW_LINE_KIDS = 5` -- nodes with 5 or more children get a "new line" question (`new_lines`).
- `SECONDS = node_probe2.SECONDS` -- 60 s: the limit of the day's node MIQPs and flip tests.

### cabinet_lines
- `return [L for L in tree if sum(set(C) < set(L) for C in tree) >= 2]` -- a cabinet line holds two or more lines.
  Algorithm 1 certifies these; the probing questions include their certificate's alternatives.

### alternatives
Local alternatives include single-leaf moves across L, removal, and changes to its child union. The cabinet certificate
tests metered-leaf moves and bounds the competing unions; probing may also move the unmetered load.
- `out = {("load" if i == n else f"meter {i}"): T for i, (_, _, T) in meter_moves(model, tree, n, cross=L).items()}` -- each leaf's best move into or out of L (the load's too, when modelled).
- `parent = min((C for C in fam if set(L) < set(C)), key=len)` -- L's node: the smallest line (or the root) above L.
- `kids = list(children(fam, model.leaves)[parent])` -- that node's children with L removed.
- `chosen = {a for a, kid in enumerate(kids) if set(kid) <= set(L)}` -- the children L is the union of.
- `out["none"] = rest` -- L removed.
- `S = chosen ^ {a}` -- one child added to or taken from L ...
- `if 2 <= len(S) < len(kids):` -- ... while it stays a proper union of 2 or more children.
- `other = node_label(model, tree, L, seconds)["other"] if other else None` -- for a cabinet candidate, include the other union found by the node solve within its time limit.

### additions
- `singles = [k[0] for k in kids if len(k) == 1 and k[0] < model.n]` -- the node's single-meter children.
- `if len(combo) < len(kids) and any(up[i] > 0 for i in combo):` -- a lateral of 2-4 of them that an order can test (a
  participant among them).

### new_lines
- `if len(kids) < NEW_LINE_KIDS:` -- only wide nodes (5 or more children).
- `S = node_miqp(model, tree, kids, seconds, start=union_search(model, tree, kids))[0]` -- search for a new child union; the start comes from the best child pair followed by local one-child moves.

### load_places
- `if model.leaves == model.n:` -- no load modelled: no place questions.
- `for dest, T in node_probe2.meter_options(tree, model.n, model.leaves)}` -- the load at the root or under any line.

### leaf_flows
- `uP, uQ = balance(data["P"], data["Q"], data["Y"], data["V0sq"], data["Ppcc"], data["Qpcc"])` -- the load's flow
  from the balance, as the score sees it.
- `return np.column_stack([data["P"], uP]), np.column_stack([data["Q"], uQ])` -- the forecast and eq. 13 use the same
  leaves as the model.

### questions
Collect distinct, laminar, one-edit rivals whose scores meet their question-specific gap thresholds.
- `raise ValueError("questions from a crossing tree")` -- crossing trees are refused.
- `score(model, T)-h0 < within+more` -- keep a distinct, laminar candidate within the ordinary or extended placement threshold.
- `for name, T in load_places(model, tree).items():` -- the load's place questions.
- `if not 2 <= len(L) < model.leaves:` -- skip the root.
- `for name, T in alternatives(model, tree, L, seconds, other=L in cabinets).items():` -- every line's one-edit
  alternatives (the node MIQP's other union only at cabinet lines).
- `meters[f"L{c} {name}"] = int(name.split()[1])` -- one-meter questions also remember their meter.
- `for name, T in additions(model, tree, up).items():` -- missed laterals.
- `for name, T in new_lines(model, tree, seconds).items():` -- missed cabinet lines.

### order_cap
- `return AGG_SHARE*float(f.demand(0)[0][:4*f.hours].sum(axis=1).mean())` -- microgrid cases size the cap from one quarter of the pre-PV, pre-battery mean demand across the whole simulated case, including the probing days. An online installation needs this as an externally supplied reference.
- `return AGG_SHARE*float(np.abs(data["P"]).mean(axis=0).sum())` -- plain homes use one quarter of the sum of the per-meter mean absolute active powers in the available readings.

### target
- `return PLACE_MARGIN if k.startswith("load") else M` -- the gap at which a question is decided: m, and m + ln 50
  = 8.5 for the unmetered load's place, as Algorithm 1 decides the place (the user, 2026-12-04).

### margin
The stop rule (step 0): the gap a question needs now, its target (m, or the place margin); until 2026-12-04 also enough
that it still had the target at the end of the day with 95% confidence if the hours left were passive (Z_DAY, dropped).
- `E = max(rate, 0.)*hours_left` -- the passive evidence expected over the hours left.
- `return aim+max(0., Z_DAY*math.sqrt(2*E)-E)` -- the aim (m; the place margin for the load's place) plus Z_DAY's
  downside of N(E, 2E): the aim itself with Z_DAY = 0.

### passive_rate
- `fc = dict(probe.forecast(data, *leaf_flows(data, model), first_hour+h), tan=ORDER_TAN)` -- the hour's forecast.
- `pl = probe.prediction(model, trees[lead], fc)` -- the leader's prediction of that hour.
- `d, _, W = probe.separation(pl, probe.prediction(model, trees[k], fc), model.sigma2)` -- eq. 13: the difference of
  predictions d and its weight W.
- `rate[k] += float(d@W@d)/2/len(SAMPLE_HOURS)` -- e_R(0) = q_R(0) / 2, averaged over the sample hours.

### day_estimate
- `case = SimpleNamespace(model=model, lead=pred[lead], rivals={k: pred[k]}, forecast=fc, up=up, down=down,` -- an
  order problem with question k alone.
- `_, u, _ = shortlist_exact(case, budget)` -- the best order for k over the 6 most valuable customers (exact).
- `total += float((d+G@u)@W@(d+G@u))/2` -- e_k(u) = q_k(u) / 2 with that order (G: the order's effect).
- `return 24*total/len(SAMPLE_HOURS)` -- a day's worth.

### order_rate
- `return day_estimate(model, trees, lead, k, M-delta, data, first_hour, up, down, cap, budget)/24` -- PHI's order rate
  of question k: evidence per hour when every hour orders for k alone.

### evidence
- `return {k: float((d+G@u)@W@(d+G@u))/2 for k, (d, G, W) in seps.items()}` -- eq. 13 for every rival under order u.

### settled_by_end
pi_R and phi_R (Lemma 4): the chance the gap is at least m at the end of the day.
- `return float(gap >= aim)` -- no evidence to come: the gap stays.
- `return .5*(1+math.erf((gap+E-aim)/math.sqrt(4*E)))` -- P(gap + N(E, 2E) >= aim), aim = m (the place margin for
  the load's place).

### odds
- `g = H[k]-H[lead]` -- the gap of question k.
- `pi = settled_by_end(g, rate[k], hours, target(k))` -- pi_R from the passive rate (times kappa_R, as the caller
  passes it), decided at the question's target.
- `out[k] = 1./(1.+math.exp(min(50., g))), pi` -- p_R = 1/(1 + exp(gap)), a two-tree weight derived from fitted scores. Its interpretation as a probability uses the model assumptions.

### probing_settles
- `return {k: settled_by_end(H[k]-H[lead], reach[k], hours, target(k)) if k in reach else 1. for k in delta}` -- phi_R: the same
  chance with the best order for R every hour left (the order rate times kappa_R).

### question_weights
Eq. 15's weights, recomputed every hour.
- `phi = probing_settles(H, lead, delta, reach, hours)` -- phi_R.
- `a_r = 1.` -- every question corrects one unit (a_R = one, folded).
- `out[k] = a_r*2*p*max(0., phi[k]-pi)/n*M/max(delta[k], .1)` -- w_R = 2 p_R max(0, phi_R - pi_R) m / (n max(delta_R,
  0.1)): worth asking when the leader may be wrong, probing can settle it, and passivity would not.

### order
The hour's order (eq. 15).
- `case = SimpleNamespace(model=model, lead=pred[lead], rivals={k: pred[k] for k in delta}, forecast=fc, up=up,` -- every open question with its shortfall (now[k]["high"] = m - delta) and weight.
- `J0, u0, _ = shortlist_exact(case, budget)` -- the exact optimum over the 6 best customers (the warm start).
- `J, u, _, bound, status = order_miqp(case, budget, seconds=ORDER_SECONDS, start=u0, gap=ORDER_GAP)` -- the certified
  per-rival MIQP over all customers.
- `if J0 >= J:` -- keep the better of the two.
- `return (u if J > 0 and np.any(u) else None), info` -- order only when J > 0.

### cost_of
- `return float(np.sum(np.where(u > 0, ps.price_up, ps.price_down)*np.abs(u)))*BASE_KW` -- CNY: price_up per extra kWh,
  price_down per kWh of reduced consumption.

### kappa_of
kappa_R (step 3b): the share of the predicted evidence that arrives, either way. Inputs: S = sum of the hourly gap
changes, E = sum of the predictions, p0 = 1/2 (KAPPA_HALF) as `probe_day` starts the sums.
- `K = np.linspace(0., 2., 401)` -- the grid of kappa.
- `base = -(K-1)**2/2-K**2*max(predicted, 0.)/4` -- the prior N(1, 1) and the variance term of N(±kappa E, 2E).
- `log_post = base+K*realised/2` -- the leader is right: the gap grows by kappa E.
- `log_post = np.logaddexp(math.log1p(-p0)+log_post, math.log(p0)+base-K*realised/2)` -- mixed with "the rival is
  right" (the gap falls by kappa E) at weight p0.
- `return min(1., max(KAPPA_MIN, float((w*K).sum()/w.sum())))` -- the posterior mean within [0.25, 1].

### shrink
- `return dict(rival, s=lead["s"]+a*(rival["s"]-lead["s"]), ds=lead["ds"]+a*(rival["ds"]-lead["ds"]))` -- the rival's
  prediction moved toward the leader's by sqrt(kappa), so its evidence is kappa times eq. 13's.

### climb
- `tree, _ = polish(model, tree, model.n, max(step, 1e-3))` -- polish by moves of m or more (STEADY).
- `trees, meters = questions(model, tree, seconds, within=M+Z_DAY**2/2, up=up)` -- ordinary one-edit rivals within m, with the extended threshold for load placement; Z_DAY = 0.
- `if best == "T" or H["T"]-H[best] < step:` -- stop unless a rival is better by m ...
- `tree = trees[best]` -- use that rival as the next iteration's starting tree. At the iteration limit, the returned question set is the one built before this assignment.

### ask
Step 1 of the day.
- `trees, meters, H = climb(model, tree, seconds, up)` -- climb and build the questions.
- `trees[f"led {j}"] = T` -- trees that led earlier stay rivals.
- `rate = passive_rate(model, trees, "T", [k for k in trees if k != "T"], data, first_hour)` -- e_R(0) for each.
- `trees = {k: T for k, T in trees.items() if k == "T" or H[k]-H["T"] < margin(rate[k], hours_left, target(k))}` -- keep only
  questions not yet answered.

### probe_day
One probing day of 24 closed-loop hours (steps 1-3). In: the readings so far, the start tree. Out: the readings with
the day, the hourly log, the targets, the end leader.
- `raise ValueError("crossing start tree: not a network, the day is abandoned")` -- crossing start trees are refused.
- `model, load = model_of(data)` -- the gate decides whether the load is modelled ...
- `if not load and any(max(C) >= model.n for C in tree):      # the start tree holds the load: keep it modelled` -- ...
  and a start tree that holds it keeps it modelled all day.
- `up, down = node_probe.participants(f)` -- each meter's room up and down (kW, in pu).
- `trees, meters, rate = ask(model, tree, data, first_hour, 24, seconds, up=up)` -- step 1: the questions.
- `cap_hour, cap_day = node_probe2.CAPS[node_probe2.ARM]      # CNY (main_cases' --budget)` -- 2000 / 30000 CNY.
- `fit = hour_fit(model, trees[lead]) if log else None             # logged only (the model check's z)` -- step 3a: the model is refit every hour on all data (sigma^2 re-estimated); the last hour's fit z is logged only.
- `prev, best = lead, min(H, key=H.get)` -- the best-scored tree this hour.
- `lead = best if H[best] < H[prev]-LEAD_MARGIN else prev          # a new leader only by LEAD_MARGIN (m)` -- the leader changes only to a tree better than it by m (the user, 2026-12-04).
- `asked = lead != "T" and H["T"]-H[lead] >= M` -- the leader beats the questions' tree by m ...
- `trees, _, rate = ask(model, trees[lead], data, first_hour, 24-h, seconds, up=up, led=led)   # were built` -- ...
  so the questions are rebuilt from it; the sums restart.
- `elif lead != prev:                              # a new leader within the same questions: the sums restart` -- a new
  leader by less than m: only the sums restart (with LEAD_MARGIN below m only: the frozen day never comes here).
- `a[0], a[1] = a[0]+H[k]-H[lead]-g, a[1]+e` -- step 3b: add last hour's realised gap change and its prediction; the
  third entry, p0 = 0.5 (KAPPA_HALF).
- `kappa = {k: kappa_of(*acc[k]) if k in acc else 1. for k in trees if k != lead}` -- kappa_R of each question.
- `need = {k: margin(kappa[k]*rates[lead][k], 24-h, target(k)) for k in trees if k != lead}` -- step 0's margin with
  kappa_R: m, and the place margin for the load's place.
- `delta = {k: need[k]-(H[k]-H[lead]) for k in need if H[k]-H[lead] < need[k]}` -- the open questions and their
  shortfalls delta_R.
- `u, budget = None, min(cap_hour, cap_day-spent)` -- the hour's budget.
- `felt = {lead: pred[lead], **{k: shrink(pred[lead], pred[k], kappa[k]) for k in delta}}` -- predictions as the order
  sees them (kappa applied).
- `have[k] = order_rate(model, trees, lead, k, delta[k], data, first_hour, up, down, cap, cap_hour)` -- PHI's order
  rate, once per leader and question.
- `reach = {k: kappa[k]*have[k] for k in delta}` -- the order rate times kappa_R.
- `weight = question_weights(trees, lead, H, delta, model.n, felt_rate, 24-h, reach)` -- w_R this hour.
- `u, info = order(model, felt, lead, delta, fc, up, down, cap, budget, weight)` -- step 3c: the order.
- `last = {k: (H[k]-H[lead], e[k]) for k in delta}` -- remembered for next hour's calibration (eq. 13 unshrunk).
- `data = join(data, sim.hours(first_hour+h, 1, u, None if u is None else ORDER_TAN*u))` -- the simulator plays the
  hour with the order; the readings grow by one hour.
- `top = min(H, key=H.get)` -- the best-scored tree on all data at the day's end.
- `lead = top if H[top] < H[lead]-LEAD_MARGIN else lead                # the day's leader changes by LEAD_MARGIN too` -- the end-of-day leader: it too changes only by m.
- `return data, log, targets, trees[lead]` -- passed to `day_end`.

### run_switches
- `steady=True, lead_margin=LEAD_MARGIN, new_lines=True` -- record the code version, tracked-source dirty flag and fixed switches in the detailed rung record.
- `refit=dict(labels=st.labels, first_votes=st.first_votes, first_seconds=st.first_seconds,` -- ... with Algorithm 1's
  settings inside the ladder (X240 after alg2.configure).

### split_rung
One rung (D − k) + k on a case with D days.
- `start = f.hours-24*k` -- the passive hours.
- `data = sim.hours(0, start)` -- the simulated passive readings.
- `tree, model, moves, _ = node_probe2.refit(data, seconds)` -- Algorithm 1 on the passive readings produces the initial tree.
- `split = dict(start=dict(**outcome(model, tree, f, seconds), moves=moves), days=[], switches=run_switches())` -- the
  start's outcome against the truth.
- `data, tree, day = probing_day(f, sim, data, tree, start+24*d, d+1, seconds)` -- each probing day continues from the
  last day's tree and data.

### day_end
Step 4.
- `climbed = climb(model, lead, seconds, node_probe.participants(f)[0])[0]["T"]` -- the leader climbs on all data
  (END_CLIMB).
- `tree, model, moves, kept = node_probe2.refit(data, seconds, prev=lead)` -- run Algorithm 1 on all readings and replace the finished leader only for a score improvement strictly greater than m.

### probing_day
- `data, log, targets, lead = probe_day(f, sim, data, tree, first_hour, seconds)` -- the 24 hours.
- `tree, model, moves, kept, targets["climbed"] = day_end(f, data, lead, seconds)` -- the day's tree.
- `return data, tree, dict(day=d, **outcome(model, tree, f, seconds), targets=targets, moves=moves, kept=kept,` -- the
  day's row: the outcome, cost, order hours, homes, kWh and the hourly log.

## file: standalone/topo/runs/probe_order_exact.py

The hour's order (eq. 15) over the offer menu: exact enumeration (`exact`, `shortlist_exact`) and the certified
binary quadratic program (`order_miqp`). probe_cert.order calls `shortlist_exact` (6 customers) and starts
`order_miqp` (all customers) from its answer.

### (module)
- `HOMES = 12` -- at most 12 homes in one hour's order.
- `BATCH = 8192` -- enumeration batch size.
- `KAPPA_CONCAVE = .5` -- kappa(delta, .) is concave in q when delta >= 1/2 (tangent cuts suffice).

### expected_gain
kappa(delta, q) = E min(delta, Z), Z ~ N(q/2, q), vectorised: the expected evidence of the hour counted up to the
shortfall delta (the closed form of the truncated normal mean).
- `a = np.divide(q/2-delta, s, out=np.zeros_like(q), where=s > 0.)` -- the standardised distance of the mean from delta.
- `value = q/2-(q/2-delta)*ndtr(a)-s*np.exp(-a*a/2)/math.sqrt(2*math.pi)` -- E min(delta, Z).
- `return np.where(s > 0., value, min(delta, 0.))` -- q = 0: no evidence.

### menu
- `for i, a, c in probe.feasible_blocks(case.model, case.lead, case.rivals, case.forecast,` -- each customer's offers
  (1/4 ... 4/4 of its room, up or down) that keep every tree's voltages in band, with their CNY cost ...
- `groups[i].append((a, c))` -- ... grouped by customer, with "no offer" (0, 0) first.

### predictions
- `low, high = root-(ps.band[1]-ps.z*sv)**2, root-(ps.band[0]+ps.z*sv)**2` -- the voltage band in y = V0^2 - V^2,
  tightened by z standard deviations.
- `ys = np.concatenate([tree["y"] for tree in trees])` -- every tree's predicted y for the hour ...
- `dy = np.vstack([tree["dy"] for tree in trees])` -- ... and its sensitivity to orders.

### weight
- `return getattr(case, "weight", {}).get(k, 1.)` -- w_R from probe_cert.question_weights (1 when none).

### exact
Enumerate every complete order of the menu in batches; keep the best J.
- `total = math.prod(dims)` -- the number of orders (one option per customer).
- `terms = [(weight(case, k), M-case.now[k]["high"], *probe.separation(case.lead, rival, case.model.sigma2))` -- per
  rival: w_R, delta_R, and eq. 13's d, G, W.
- `allowed = ((c <= budget+1e-9)` -- within the CNY budget ...
- `& (np.abs(u).sum(1) <= case.max_total+1e-12)` -- ... the power cap ...
- `& (np.count_nonzero(u, axis=1) <= HOMES)` -- ... at most 12 homes ...
- `& (case.forecast["pcc"]+u.sum(1) <= ps.transformer))` -- ... and the transformer limit.
- `allowed = np.all((v >= low) & (v <= high), axis=1)` -- every tree's voltages in band.
- `value += ps.psi*w*(expected_gain(delta, q)-probe.kappa(delta, float(d@W@d)))` -- J = psi sum_R w_R [kappa(delta_R,
  q_R(u)) - kappa(delta_R, q_R(0))] - cost(u).

### order_value
- `gain += weight(case, k)*(probe.term(case.now[k], float(z@W@z), M, node_probe.PS.variant)` -- the gross evidence value relative to no order. Used for ranking; subtract the purchase cost separately for net objective J.

### shortlist_exact
- `best[i] = max(best.get(i, -math.inf), order_value(case, u))` -- each customer's best single offer (before price).
- `keep = sorted(best, key=best.get, reverse=True)[:K]` -- the K = 6 most valuable customers ...
- `case = SimpleNamespace(**{**vars(case), "up": case.up*mask, "down": case.down*mask})` -- ... the others' room set to 0 ...
- `j, u, c, *_ = exact(case, budget)` -- ... and the exact optimum over them.

### kappa_slope
- `return .5*ndtr(b)-math.exp(-b*b/2)/math.sqrt(2*math.pi)/(2*math.sqrt(q))` -- d kappa / d q, for the tangent cuts.

### kappa_bends
- `return max(1-r, 0.)**2, (1+r)**2` -- for delta < 1/2: kappa is convex between these two q and concave outside.

### kappa_upper
A piecewise-linear upper bound of kappa(delta, .) for delta < 1/2, exact at the touch points: tangents on the concave
parts, chords on the convex part.
- `pts = tangents(left)+[(t, f(t)) for t in mid[1:]]+tangents(right)[1:]` -- the breakpoints.

### order_miqp
One binary per offer defines the order; the squared separation for each rival is quadratic in the binaries. Tangent or
piecewise-linear bounds on each rival's evidence give an upper bound on the net objective. Up to 12 refinement rounds
use the remaining solver time and the configured gap target.
- `x = m.addMVar(N, vtype=gp.GRB.BINARY)` -- one binary per offer.
- `m.addConstr(gp.quicksum(x[k] for k, o in enumerate(offers) if o[0] == i) <= 1)` -- at most one offer per customer.
- `m.addConstr(x.sum() <= HOMES*buy[0])` -- at most 12 homes; `buy` is 1 when anything is bought.
- `m.addConstr(cost@x <= budget)` -- the hour's CNY budget.
- `m.addConstr(np.abs(P).sum(0)@x <= case.max_total)` -- the power cap.
- `m.addConstr(P.sum(0)@x <= ps.transformer-case.forecast["pcc"])` -- the transformer.
- `m.addConstr(D@x-B@buy >= low-y-big)        # the band binds only when something is bought` -- the voltage band
  (big-M, so ordering nothing is always allowed).
- `delta = M-case.now[k_name]["high"]` -- the rival's shortfall delta_R.
- `m.addConstr(t <= delta)` -- evidence counts up to the shortfall.
- `m.addConstr(q <= c0+lin@x+x@H@x)` -- delta >= 1/2: q at most the quadratic (kappa increasing, so the solver sets it
  equal) ...
- `m.addConstr(t <= probe.kappa(delta, qk)+kappa_slope(delta, qk)*(q-qk))` -- ... and tangent cuts at 40 points.
- `pwl = [grid, up, top, m.addGenConstrPWL(q, up, *kappa_upper(delta, grid, top))]` -- delta < 1/2: the
  piecewise-linear bound.
- `obj = obj+ps.psi*weight(case, k_name)*t` -- psi w_R t_R ...
- `m.setObjective(obj-base, gp.GRB.MAXIMIZE)` -- ... minus cost and the no-order value: J's upper model.
- `x.Start = x0` -- the warm start (the shortlist's order).
- `m.Params.TimeLimit = max(1., seconds-(time.perf_counter()-t0))` -- allocate the remaining solver budget, with a one-second minimum per refinement. Shortlist enumeration and construction are timed separately from this loop.
- `if t.X <= probe.kappa(delta, qs)+1e-6:` -- the bound is already exact at this solution for this rival.
- `m.addConstr(t <= probe.kappa(delta, qs)+kappa_slope(delta, qs)*(q-qs))` -- else add a touch point there.
- `if not added:` -- the envelope agrees with this incumbent within the refinement tolerance. The difference between the final upper bound and rescored J determines the certified precision for the finite menu.
- `J = order_value(case, u)-c if sel.any() else 0.` -- the order rescored with the true kappa.
- `return J, u, c, max(float(m.ObjBound), J), status` -- J, the order, its cost, the bound, the status.

## file: standalone/topo/method/probe.py

The probing day's physics and evidence: the hour's forecast, each tree's prediction of that hour (and of an order's
effect), eq. 13's separation, kappa (Lemma 4), and the offer menu within the voltage band. The module docstring
describes the draft's earlier day (v16); probe_cert uses only the functions below and `ProbeSettings`.

### ProbeSettings
- `psi: float = 5.              # CNY per half-BIC unit; PLACEHOLDER until the knee of the cost-coverage curve` -- class default. The standalone's alg2.configure sets psi = 20000 / m CNY per unit of evidence.
- `price_up: float = 1.2        # CNY per kWh of extra consumption` -- the price of an order up ...
- `price_down: float = 4.       # CNY per kWh of reduced consumption` -- ... and down.
- `band: tuple = (.96, 1.035)   # pu, for the leader and every rival` -- every tree's predicted voltages stay in this
  band ...
- `z: float = 2.33` -- ... with z sigma_V of margin.
- `transformer: float = 1.      # rating, in base powers` -- PCC power + order at most this.
- `sizes: int = 4` -- each offer is 1/4 ... 4/4 of the feasible size.

### (module)
- `RB_MAX = .1` -- cap each line's r + x tan(phi) at 0.1 pu when predicting the effect of an order. The impedance fit and tree score use the fitted coefficients.

### kappa
- `a = (q/2-delta)/s` -- Z ~ N(q/2, q) standardised at delta.
- `return q/2-(q/2-delta)*cdf-s*pdf` -- E min(delta, Z): the expected evidence of the hour, counted up to the
  shortfall delta.

### forecast
- `rows = slice(hour % 24, None, 24)` -- the same clock hour on every day so far.
- `return dict(p=fp[rows].mean(0)-fp.mean(0), q=fq[rows].mean(0)-fq.mean(0), v0sq=data["V0sq"][rows].mean(),` -- the
  hour's centred flows (as the model centres them), V0^2 and PCC power: their means at that clock hour.

### prediction
A fitted tree's prediction of the forecast hour: the score's weighted prediction s and its change per pu of order
ds; the voltages y and their change dy (for the band); and s's covariance from the fitted parameters.
- `theta = fit.rss(fam)[1]` -- the tree's fitted r and x (bounded least squares).
- `W = Zm-model.gamma*Zm.mean(1, keepdims=True)                  # the meters' weights after S, as in Model.gram` -- the
  model's centring S.
- `Phi = 2*np.hstack([W.T*flow_p, W.T*flow_q])                    # n x 2k: 2 P r + 2 Q x, as in Model.gram` -- the
  regressors of the hour.
- `free = np.flatnonzero((theta > 1e-9) & (theta < BOUND-1e-9))` -- parameters at a bound are held fixed ...
- `cov[np.ix_(free, free)] = np.linalg.pinv(fit.G[np.ix_(free, free)])   # G = F'F / sigma2` -- ... the others'
  covariance.
- `rb = r+fc.get("tan", 0.)*x          # a block's lines: r, plus x tan(phi) when the block draws Q at tan(phi) of its P` -- an order's effect through each line ...
- `rb = np.minimum(rb, RB_MAX)         # an order's predicted response through a line at most RB_MAX (see RB_MAX)` -- ... capped.
- `return dict(s=Phi@theta, ds=2*(W.T*rb)@Zm, y=fc["ybar"]+2*Zm.T@(r*flow_p+x*flow_q), dy=2*(Zm.T*rb)@Zm,` -- s, ds,
  y, dy.

### separation
- `Sigma = sigma2*np.eye(len(lead["s"]))+.5*lead["cov"]+.5*rival["cov"]` -- the noise of the difference: the meters'
  sigma^2 plus half of each tree's parameter covariance.
- `return lead["s"]-rival["s"], lead["ds"]-rival["ds"], np.linalg.inv(Sigma)` -- eq. 13: q(u) = (d + G u)' W (d + G u).

### term
- `return kappa(m-e, q)` -- one question's expected evidence towards m (T0), e = its "high" (m - delta).

### band_interval
- `y_low, y_high = fc["v0sq"]-(ps.band[1]-ps.z*sv)**2, fc["v0sq"]-(ps.band[0]+ps.z*sv)**2` -- the band in y.
- `if np.any((fixed < y_low) | (fixed > y_high)):` -- a meter the order cannot move is already out of band: no offer.
- `low, high = max(low, np.minimum(a, b).max(initial=0.)), min(high, np.maximum(a, b).min(initial=math.inf))` -- the
  sizes that keep every tree's every meter in band.

### feasible_ranges
- `high = min(high, room, budget/(base_kw*price), ps.transformer-fc["pcc"] if sign > 0 else math.inf)` -- also within
  the meter's room, the budget and the transformer.

### feasible_blocks
- `a = low+(high-low)*k/ps.sizes` -- the four offer sizes ...
- `yield i, sign*a, base_kw*price*a` -- ... with their CNY cost.

## file: standalone/topo/runs/node_probe.py

The participants and the prices (from the study's N4 test; the docstring is that test's).

### (module)
- `VALUE = 2000.                       # CNY per resolved question (earlier study's locked value)` -- value per resolved question in the earlier N4 experiment.
- `PS = probe.ProbeSettings(psi=VALUE/M)` -- the N4 module initializes psi = 2000 / m; alg2.configure replaces it with 20000 / m for the standalone run.
- `SHARE, FLEX_KW = .4, 3.` -- ordinary households are drawn independently with probability 0.4, each selected household offering 3 kW up or down.

### participants
- `room = f.mg_room()/BASE_KW` -- M-case headroom is a fixed share of rated battery power in each direction. Orders are added to precomputed net loads; their effects on state of charge do not propagate to later hours.
- `rng = np.random.default_rng([20261128, 5, f.n, f.seed])` -- A cases: a fixed draw per case ...
- `room = np.where(rng.random(f.n) < SHARE, FLEX_KW/BASE_KW, 0.)` -- each selected home receives 3 kW of headroom. The realized share varies by draw.
- `room[f.singles()] = np.maximum(room[f.singles()], f.single_flex_kw/BASE_KW)` -- with single_flex_kw, the single
  connections take part too.

### band_ok
- `if fc["pcc"]+u.sum() > PS.transformer:` -- the transformer.
- `return all(np.all((t["y"]+t["dy"]@u >= lo) & (t["y"]+t["dy"]@u <= hi)) for t in preds)` -- every tree's voltages
  in band under order u.

## file: standalone/topo/method/mast.py

MAST accuracy, the accuracy reported first in every table: the share of meters that a largest common induced
topology of the found and the true tree keeps (root-preserving maximum agreement subtree). cases.accuracy and the
study's main_cases.mast_metrics call `metrics`.

### clusters
- `S = frozenset(i for i in C if 0 <= i < n)` -- a line restricted to the meters (the load leaf n dropped).
- `if len(S) >= 2 and S != V:` -- leaves and the root are implicit.
- `raise ValueError("not laminar: two downstream sets cross")` -- only trees are compared.

### _tree
- `s0 = n` -- the auxiliary leaf that keeps the physical root ...
- `root = frozenset(range(n)) | {s0}` -- ... under the root.
- `parent = next(C for C in inner if u < C)` -- each node's parent: the smallest set above it.
- `order = sorted(nodes, key=lambda u: (len(u), sorted(u)))` -- children before parents (for the dynamic programme).

### agreement
Steel and Warnow's dynamic programme: F(u, v), the largest retained weight of an agreement subtree of the subtrees
at u and v.
- `w = lambda i: n+1 if i == s0 else 1` -- meters weigh 1, s0 weighs n + 1, so every optimum keeps s0.
- `if not common:` -- disjoint subtrees agree on nothing.
- `F[u, v], how[u, v] = w(i), ("leaf", i)` -- two leaves with the same label.
- `if F[a, v] > best:` -- u's subtree restricted to one child ...
- `if F[u, b] > best:` -- ... or v's ...
- `rows, cols = linear_sum_assignment(W, maximize=True)` -- ... or the exact maximum-weight matching of their children.
- `S = kept(r1, r2) - {s0}` -- the kept meters, traced back.
- `distance = 2*n+1-F[r1, r2]` -- D = the least number of meters to delete from both trees so they agree.

### metrics
- `mast_accuracy=1-d/n if n else 1.)` -- MAST accuracy = 1 - D / n.

## file: standalone/topo/cases/edp.py

### (module)
- `OUT = Path(__import__("os").environ.get("STANDALONE_DATA", Path(__file__).resolve().parents[2]/"data"))/"edp_profiles.npz"   # standalone/data (setup_data.py)` -- the EDP load profiles (real Spanish homes, CC BY 4.0), written by setup_data.py.

### load_pool
- `keep = z["pool"] == name` -- the development or the test pool (split by transformer).
- `return z["p_kw"][keep], z["transformer"][keep]` -- customers x 481 hourly kW, and each one's transformer.

## file: standalone/topo/cases/physics.py

The simulator's physics: AC power flow of the radial feeder and the meters' errors. Every reading the identifiers see
comes from here; their linear model is never used to make data.

### radial_order
- `if len(active) != len(buses)-1:` -- radial: one line fewer than buses.
- `for child, edge in sorted(adjacency[bus], key=lambda value: value[0]):` -- breadth-first from the root ...
- `parent[child], incoming[child] = bus, edge` -- ... each bus's parent and the line into it.

### power_flow
Backward/forward sweep, constant-power loads, per unit.
- `load[:, at[label]] += p[:, k]+1j*q[:, k]` -- each meter's load at its bus.
- `load[:, at[extra[0]]] += extra[1]+1j*extra[2]` -- the unmetered load at its bus.
- `current = np.conj(load/v)` -- each bus's load current ...
- `current[:, at[parent[b]]] += current[:, at[b]]` -- ... summed upstream (backward sweep).
- `new[:, at[b]] = new[:, at[parent[b]]]-z[b]*current[:, at[b]]` -- voltage drops downstream (forward sweep).
- `return order, np.abs(v), v[:, 0]*np.conj(current[:, 0]), np.abs(current)` -- |V| at every bus and S at the PCC.

### Meters
Each case's meters: fixed gain errors drawn once, and noise on every reading. The simulator uses only the gains drawn here: node_study.Meters takes them (with the case's v_noise, which E6 changes) and adds each hour's noise from that hour's own stream, so runs of any length pair hour by hour. `read` is the case library's original, kept as copied.

### Meters.__init__
- `rng = np.random.default_rng(np.random.SeedSequence([20261125, 14, *seed_key]))` -- one draw per case.
- `self.v_gain, self.v0_gain = v_gain*rng.normal(size=n), v_gain*rng.normal()` -- voltage gain errors (0.05%).
- `self.p_gain, self.q_gain = pq_gain*rng.normal(size=n), pq_gain*rng.normal(size=n)` -- P, Q gain errors (0.3%).

### Meters.read
- `return dict(P=p*(1+self.p_gain+noise(p, self.pq_noise)), Q=q*(1+self.q_gain+noise(q, self.pq_noise)),` -- readings
  = truth x (1 + gain + noise): P, Q (0.5% noise) ...
- `V=v*(1+self.v_gain+noise(v, self.v_noise)), V0=v0*(1+self.v0_gain+noise(v0, self.v_noise)),` -- ... V and V0 (0.05%) ...
- `Ppcc=s_pcc.real*(1+self.pcc_gain[0]+noise(v0, self.pq_noise)),` -- ... and the PCC power.

### hourly
- `return a.reshape(len(a)//4, 4, *a.shape[1:]).mean(axis=1)` -- 15-minute slots averaged to hours.

## file: standalone/alg1.py

Algorithm 1 as one function, each block one line of Algorithm 1 in algorithms.tex. Same flow as the study's
main_cases.one with arm X240 (check_equivalence.py, check 6, compares the trees). Flow: readings → gate → model →
builders → pool → first tree → passes (line generation, selection, swaps) → end steps (finish, prune, decided) →
certificate → the load's place.

### (module)
- `PROPOSED = dict(first_votes=3, first_seconds=900., rounds=8, until_stable=True, select_loop=True, labels=False,` -- the proposed settings (= the study's arm X240; check 3 compares them field by field): pool lines with 3 or more
  builder votes, 900 s for the first tree MIQP, at most 8 passes until stable, selection inside each pass, no labels ...
- `evidence=False, node_gamma=.5, node_swap=True, node_warm=True, node_seconds=240., short_seconds=60,` -- ... the
  wide-node price gamma 0.5, swaps at nodes, warm starts, 240 s per node MIQP, 60 s per pass solve.

### settings
- `return replace(Settings(), **PROPOSED)` -- identify.Settings with the proposed values.

### algorithm1
- `u = balance(P, Q, Y, V0sq, data["Ppcc"], data["Qpcc"])` -- line 1, the gate: u = PCC power - the meters' power -
  losses ...
- `load = abs(share) >= st.gate` -- ... the load is modelled (leaf n) when its mean is at least 1% of the metered mean.
- `model = Model(P, Q, Y, V0sq, u, st.lam, p_s=st.p_s)` -- line 2: the model and its score H(T), p_s = 2 on every
  feeder (folded).
- `trees = builder_trees(P, Q, Y, V0sq, u)` -- line 3: the nine builders' trees.
- `votes = Counter(C for t in trees for C in set(canonical(t)))` -- each line's votes.
- `pool = canonical(C for C in canonical(C for t in trees for C in t) if votes[C] >= st.first_votes)` -- line 4: the
  pool (3 or more votes).
- `pool, starts = with_load(pool, n), [frozenset(place_load(model, t)[0]) for t in trees]` -- with the load: each line
  with and without it; the builder trees with the load at its best place as starts.
- `T, first = solve(model, pool, list(dict.fromkeys(starts)), st.first_seconds or seconds, st)` -- lines 5-6: local
  search, then the tree MIQP over the pool (900 s).
- `for k in range(st.rounds):                        # Alg. 1, line 7: at most R = 8 passes` -- the passes.
- `T, pinfo = price(model, T, start_lines, [], seconds, st)` -- lines 9-11: line generation (node MIQPs, 240 s) and
  the selection (tree MIQP over the pass's lines, 60 s).
- `T, sinfo = swaps(model, T, [], st)` -- line 12: swaps at nodes.
- `if set(canonical(T)) == Tk:                   # Alg. 1, line 13: a pass that changes nothing ends the loop` -- stop
  when stable.
- `T = [tuple(C) for C in finish(model, [tuple(C) for C in canonical(T)], st.node_seconds)[0]]` -- line 14: root swap
  (node MIQP, 240 s since the 2026-12-04 fix) and polish.
- `T = [tuple(C) for C in prune(model, T)[0]]` -- line 15: prune.
- `T = [tuple(C) for C in decided(model, T)[0]]` -- line 16: the decided tree.
- `certified = {str(list(L)): certify(model, T, L, n, certificate_seconds) for L in cabinet_lines(T)}` -- line 17: the
  certificate of every cabinet line (60 s flip tests).
- `place = None if not load else dict(share=share, **load_place(model, T),` -- line 18: the load's place, its gap
  (decided at m + ln 50 = 8.5) and its evidence.
- `return dict(tree=[list(C) for C in meter_lines(T, n)[0]], lines=[list(C) for C in canonical(T)],` -- line 19: the
  tree on meters, the lines with the load, the certificates.

## file: standalone/alg2.py

Algorithm 2's driver: sets the day's inputs as the study's main_cases.probe_settings does, then runs probe_cert.

### (module)
- `BUDGET = (12, 2000., 30000., 20000.)   # homes per order, CNY per hour, CNY per day, CNY per decided question (psi =` -- the study's --budget 12,2000,30000,20000.

### configure
- `probe_order_exact.HOMES = int(homes)` -- 12 homes per order.
- `node_probe2.CAPS[node_probe2.ARM] = (float(hour), float(day))` -- 2000 CNY per hour, 30000 per day.
- `node_probe.PS = probe.ProbeSettings(psi=float(value)/node_probe.M)` -- psi = 20000 / m.
- `node_probe2.KEEP_MARGIN = node_probe2.PREV_POLISH = node_probe2.M` -- the day's tree changes only by m.
- `node_probe2.ST = settings()                 # Algorithm 1 at the ladder's start and each day's end (refit)` -- X240
  inside the ladder.

### day
- `return probe_cert.probing_day(f, sim, data, tree, first_hour, 1)` -- one probing day and its end.

### ladder
- `return dict(probe_cert.split_rung(f, k), settings=info)` -- the rung (D - k) + k on the case's D days (5 + 1 by
  default).

## file: standalone/cases.py

The case set and the measures. Rows from run_case/run_all are scored here; MAST accuracy first.

### (module)
- `DEV_SEEDS, CONFIRM_SEEDS = (81, 82, 83), (91, 92)` -- development and confirmation seeds.

### case
- `f = mc.make_main(layout, seed, draw, pool)` -- the study's main case (layout, seed, draw).
- `f = replace(f, hidden=tuple(hidden))` -- E5: an unmetered load (place, share, kind).
- `return f if 24*days == f.hours else replace(f, hours=24*days)` -- a case of fewer days: the first days of the same
  data (6 for the 5 + 1 rung).

### case_set
- `return [(layout, seed, draw) for seed in seeds for layout in layouts for draw in draws]` -- every case.

### readings
- `return Simulator(f).hours(0, 24*days)` -- the first requested number of days of simulated readings (default 8).

### meters_only
- `return [tuple(C) for C in canonical(g for g in (tuple(i for i in C if i < n) for C in lines) if len(g) >= 2)]` -- lines restated on the meters.

### accuracy
- `m = mc.mast_metrics([C for C in T if len(C) < f.n], f)` -- MAST accuracy (the first measure).
- `right=round(mc.right_paths(T, f)[0]/f.n, 4),` -- right path: meters whose whole set of lines is right.
- `behind=None if not behind else round(mc.right_paths(T, f, behind)[0]/len(behind), 4),` -- the same behind true
  cabinet lines.
- `cabinets=len(cabs), found=sum(L in set(T) for L in cabs), certified=sum(L in cert for L in cabs),` -- cabinet lines
  found and certified.
- `extra=len(set(T)-true), crossing=sum(any(cross(C, R) for R in true) for C in T),` -- extra lines, crossing lines.
- `certified_wrong=sum(1 for L in cert if L not in true))` -- counts false lines in the supplied certificate list. For ladder summaries, ladder_record passes only certified true cabinet lines, making this field zero by construction; the separate wrong field covers false groups larger than n/2.

### load_accuracy
- `return dict(true_path=[list(C) for C in true], path=[list(C) for C in found], path_right=found == true,` -- E5: the
  load's path against the truth.

### pooled
- `return dict(cases=len(rows), mast=round(sum(r["mast_kept"] for r in rows)/max(n, 1), 4),` -- pooled MAST accuracy:
  meters kept over all meters.
- `right=round(sum(r["right"]*r["n"] for r in rows)/max(n, 1), 4),` -- right path over all meters.

### model_for
- `return model_of(readings(f, days))[0]` -- the model on the requested number of days (default 8).

## file: standalone/run_case.py

One case: 8 + 0 (Algorithm 1) and, with --probe, the rung x + k (5 + 1 by default, --passive) against (x + k) + 0;
prints the measures; writes results/CASE.json.

### run
- `days = passive+k if probe else 8` -- the case's days: 8, or x + k for the rung (6 for 5 + 1, the default).
- `out = alg1.algorithm1(cases.readings(f, days))              # the case's days` -- (x + k) + 0, or 8 + 0.
- `cert = [json.loads(L) for L, c in out["certified"].items() if c["decided"]]` -- the certified cabinet lines.
- `row["alg1"] = dict(out, accuracy=cases.accuracy(f, out["tree"], cert),` -- the measures.
- `row["ladder"] = ladder_record(f, alg2.ladder(f, k), k)` -- the rung's start and end.

### ladder_record
- `cert = [L for L, c in zip(f.root_lines(), x["certified"]) if c]` -- the true cabinet lines it certified.
- `day = rung["days"][-1]` -- select the last of k probing days; the detailed per-day records are available from alg2.ladder.
- `end=side(day, cost=day["cost"], hours=day["hours"], kept=day["kept"]),` -- the final day's expenditure, order hours and leader-retention flag. For k > 1, these fields exclude earlier days, and the compact record omits the hourly logs.

### show
- `print(f"{row['case']} {row.get('days', 8)}+0: MAST accuracy {pct(a['mast'])}, right path {pct(a['right'])}, behind cabinets "` -- Algorithm 1 on all the case's days.
- `d = e["mast_kept"]-row["alg1"]["accuracy"]["mast_kept"]` -- x + k against (x + k) + 0, by meters kept.

### main
- `row = run(a.layout, a.seed, a.draw, a.probe, a.k, not (a.probe and a.only_ladder), hidden, a.passive)` -- --passive picks the rung (5 by default); --only-ladder skips (x + k) + 0.

## file: standalone/run_all.py

All cases, one worker per case; the pooled table per family (A, M) and, with --probe, x + 1 against (x + 1) + 0 case
by case (5 + 1 against 6 + 0 by default).

### job
- `return run_case.run(layout, seed, draw, probe, passive=passive)` -- one case.
- `return dict(case=f"{layout}_{draw}_s{seed}", error=repr(e), traceback=traceback.format_exc())` -- a failure is a
  row.

### table
- `for rung, acc in ((f"{x+k}+0", [r["alg1"]["accuracy"] for r in sel if "alg1" in r]),` -- the three rungs: (x + k)
  + 0, x passive days, x + k (5 + 1 by default).
- `d = [r["ladder"]["end"]["accuracy"]["mast_kept"]-r["alg1"]["accuracy"]["mast_kept"]` -- case by case.

### main
- `todo = [t for t in todo if t[:3] not in done]` -- skip successful (layout, seed, draw) tuples in the output file. Use separate files when changing the code or settings; the resume key omits those fields.
- `for j in as_completed([pool.submit(job, t) for t in todo]):` -- the workers.
- `print(table([r for r in rows if "error" not in r]))` -- pool successful rows in the whole output file. Check logged error rows and the requested case list when reporting denominators.

## file: standalone/alg2_smoke.py

Check 7's fingerprint: one 2 + 1 rung on a 12-meter feeder, compared with the study's own day.

### (module)
- `FEEDER = dict(blocks=6, per=2, shared=(0, 2, 3), r_shared=.012, excitation=.32, hours=72, seed=3)` -- 6 blocks of 2
  meters, 3 days.
- `f = LoadFeeder(**FEEDER, hidden=LOAD) if "--load" in sys.argv else Feeder(**FEEDER)` -- with --load, a hidden load.

### fingerprint
- `rung = probe_cert.split_rung(f, 1)` -- 2 + 1 with the given probe_cert (topo's or the study's).
- `out = dict(start=sorted(map(list, rung["start"]["tree"])), end=sorted(map(list, day["tree"])),` -- what both runs
  must share: trees, cost, orders, kept, switches.

## file: ptid/runs/main_cases.py (selected)

The study's run harness: every experiment's rows come from here. `run` (E1, E2, E3, E5's identification, E6) runs
`one` per evaluation with a list of arms; `full` (E4) runs `one` and the probing ladder in parts (`part`). The method
code it calls is the study's ptid/ copy of topo/ (check 1 of check_equivalence.py: same code). Only the functions the
experiments pass through are annotated.

### (module)
- `BASELINES = ("B", "L", "SB")         # baselines: never the proposed arm that a probing ladder runs inside its days` -- arms that are never the proposed arm.
- `ABLATION_BASE = "X240"               # E2's ablations take one part off this arm (EXPERIMENTS.md). "S" until` -- E2's
  arms take one part off X240.
- `PRUNE = True` -- the proposed arms end with prune.
- `DECIDED = True` -- and with the decided step.
- `HIDDEN_LAYOUTS = ("A1", "A2p")` -- E5/E8's hidden-load twins: these layouts ...
- `HIDDEN_PLACES = ("cabinet", "end", "board")` -- ... the load at the cabinet, a feeder end, or the LV board ...
- `HIDDEN_SHARES = (.05, .10)` -- ... at 5% or 10% of the metered mean power.
- `PROBE_LIMITS = "mid"   # Algorithm 1 inside probing (start of the ladder, end of each day): the proposed arm's settings` -- the ladder's Algorithm 1 uses the proposed arm with the "mid" limits (X240 sets its own node_seconds = 240).

### limits
- `"mid": replace(SHORT, short_seconds=60, long_seconds=60, flip_seconds=30, node_seconds=60,` -- "mid": 60 s tree and
  node solves, 30 s flip tests (every study run passes --limits mid).

### arm_settings
Every arm as an identify.Settings. The arms the experiments name:
- `B = replace(st, wide_node_miqp=False, node_swap=True)` -- B: the earlier basic (no node MIQP).
- `D = replace(st, node_gamma=.5, node_swap=True, node_warm=True)` -- D: the earlier proposed (node MIQP, gamma 0.5).
- `"S": replace(D, labels=False, first_votes=3, first_seconds=900., rounds=8, until_stable=True,` -- S: the revised
  Algorithm 1 (pool of 3 votes, 900 s first MIQP, passes until stable, selection inside each pass).
- `"SB": replace(D, labels=False, first_votes=3, first_seconds=900., rounds=8, until_stable=True,` -- SB: S without the
  node MIQP (the fair basic of E1).
- `arms["X240"] = replace(arms["S"], node_seconds=240.)` -- X240: S with 240 s per node MIQP: the proposed Algorithm 1
  (= alg1.PROPOSED).
- `arms.update({"XG": replace(X, wide_node_greedy=True, node_pairs=False),   # a greedy union search at wide nodes` -- E2: XG, a greedy union search in place of the node MIQP (labelled ablation).
- `"X1": replace(X, first_votes=1), "X4": replace(X, first_votes=4),     # the vote pool: 1 or 4 votes` -- E2: X1, every
  builder line in the pool.
- `"XN": replace(X, select=False),               # no selection after line generation` -- E2: XN.
- `"XW": replace(X, node_swap=False),            # no swaps` -- E2: XW.
- `"XE": replace(X, end_steps=False),            # no end steps (root swap, polish, prune)` -- E2: XE.
- `"XD": replace(X, decided_step=False),         # no decided step` -- E2: XD.
- `"X0": replace(X, node_gamma=0.),              # no wide-node price` -- E2: X0.
- `"XC": replace(X, node_seconds=3600., cert_seconds=3600.),` -- XC: 1 h node and certificate limits (E3).

### own_first
- `return bool(st.first_extra or st.first_votes > 1 or st.first_seconds)` -- X240 and its ablations solve their own
  first tree (not shared with D's).

### one
One evaluation, every arm in `arms` (E1, E2, E3, E5's identification, E6): the study's Algorithm 1 per arm. In: a Case.
Out: a row with the builders, each root line's evidence, and per arm the tree, measures, certificates and timing.
- `data = Simulator(f).history()` -- the 8 passive days (with --days, E6: other lengths).
- `model, load = model_of(data)` -- the model (the gate decides the load).
- `trees = builder_trees(data["P"], data["Q"], data["Y"], data["V0sq"], None)` -- the nine builders (reported as
  baselines).
- `roots=[dict(line=list(rl), share=len(rl)/f.n, evidence=score(model, [C for C in true if C != rl])-h_true,` -- each
  true cabinet line's evidence (how much H rises without it).
- `row["source"] = dict(true_path=[list(g) for g in src], true_place=str(src[0]) if src else "None")` -- E5: the
  hidden load's true path.
- `for name, st in arm_settings(limits(limit)).items():` -- each arm ...
- `if name not in arms:` -- ... that the run names.
- `search.THREADS = st.node_threads` -- threads per node MIQP (1 except XC4).
- `out = identify(data["P"], data["Q"], data["Y"], data["V0sq"], *((None, None) if blind else` -- Algorithm 1's lines
  1-13 (identify: gate, builders, pool, first tree, passes).
- `revised = st.select_loop               # the revised Algorithm 1 (S and its variants): its end steps` -- S, X240 and
  the X arms are "revised" ...
- `ends = revised and st.end_steps        # (ALGORITHM1_REVISED.md 4.1), as probing's refit runs them: root swap,` -- ... and run the end steps unless XE.
- `lines = [tuple(C) for C in finish(m, lines, st.node_seconds)[0]]    # the root swap's node MIQP limit` -- line 14:
  root swap (240 s for X240) and polish.
- `lines = [tuple(C) for C in polish(m, canonical(lines), m.n)[0]]` -- SB: the polish only (no node MIQP).
- `lines, pruned = prune(m, lines)` -- line 15: prune.
- `lines, undecided = decided(m, lines)` -- line 16: the decided tree (not with XD).
- `tree = canonical(g for g in (grouping(C, f.n) for C in lines) if g) if with_source else lines` -- the tree on meters.
- `found = [rl in set(tree) for rl in roots]` -- the true cabinet lines found.
- `arm["passes"] = [dict(added=[list(C) for C in x["price"].get("added", [])],` -- the passes' trace (E2 reads the
  lines added).
- `cs = st.cert_seconds or label_seconds    # the node flip test's limit (Settings.cert_seconds)` -- line 17's limit:
  60 s (3600 s for XC).
- `cert = [certify(m, lines, support[rl], f.n, cs) if ok else None` -- the certificate of each found true cabinet line.
- `arm["extra_decided"] = sum(certify(m, lines, support[C], f.n, cs)["decided"] for C in big)` -- certified wrong
  large lines (must be 0).
- `src = source_report(m, lines, tree, out, revised)` -- E5: where the method put the load ...
- `arm["source"].update(path_right=sorted(map(tuple, src["path"])) ==` -- ... and whether its path is right.
- `arm["node_solves"] = [list(x) for x in search.SOLVES]   # (children, seconds, status, gap) of each node MIQP` -- E3
  reads these (how many node MIQPs reach optimality within the limit).

### main_instances
- `yield make_main(layout, seed, i, pool)` -- every layout x seed x draw.

### hidden_instances
- `yield f` -- the control (no hidden load) ...
- `yield replace(f, hidden=(place, share, what))` -- ... and one twin per place and share (E5: --hidden-kind pv for
  generation).

### proposed_arm
- `p = [a for a in arms if a not in BASELINES]` -- the one non-baseline arm: the ladder starts from its tree and runs
  it inside the days.

### with_settings
E6: other days of data, noisier voltage meters, other cabinet cables.
- `g = replace(f, **{k: v for k, v in (("hours", 24*args.days), ("v_noise", args.v_noise)) if v},` -- --days and
  --v-noise ...
- `roots=tuple((c, r*args.cable_scale, p) for c, r, p in f.roots))` -- ... and --cable-scale (the cabinet cables'
  resistance).
- `raise SystemExit(f"--days {args.days}: {f.name} starts at hour {f.start} and the profiles end at hour "` -- a case
  must fit inside the 481 hours of EDP data.

### run
`main_cases.py run`: E1, E2, E3, E5 (identification) and E6.
- `done = {r["feeder"]["name"] for r in read_rows(out)}` -- resumable.
- `cases = hidden_instances(args.seeds, args.layouts or HIDDEN_LAYOUTS, args.per_seed, args.pool,` -- --hidden: E5's
  twins.
- `cases = instances(args.seeds, args.widths or WIDTHS, args.r_levels or (MAIN_R if args.layouts else R_LEVELS),` -- else the main cases (--loads edp --layouts ...).
- `cases = with_settings(cases, args)` -- E6's settings.
- `jobs = {pool.submit(one, f, args.limits, 60., arms_of(f)): f for f in todo}` -- one worker per evaluation.
- `write_row(out, row)` -- one jsonl row per evaluation.

### probe_one
- `probe_settings(budget, switches, arm)` -- the day's settings in this worker ...
- `return stamp((node_probe2.one if "v1" in switches else probe_cert.one)(f, D_tree, splits), budget, switches, arm)` -- ... then the ladder.

### stamp
- `row["refit_arm"] = arm` -- the ladder row records Algorithm 1's arm inside probing (X240 in E4).

### probe_settings
The probing day's inputs in this worker (alg2.configure is the standalone's copy; check 4 compares).
- `probe_order_exact.HOMES = int(homes)` -- homes per order.
- `node_probe2.CAPS[node_probe2.ARM] = (float(hour), float(day))` -- CNY caps.
- `node_probe.PS = P.ProbeSettings(psi=float(value)/node_probe.M)` -- psi.
- `node_probe2.ST = arm_settings(limits(PROBE_LIMITS))[arm]` -- Algorithm 1 inside the ladder: the proposed arm.
- `node_probe2.KEEP_MARGIN = node_probe2.M` -- the day's tree is replaced only by m ...
- `node_probe2.PREV_POLISH = node_probe2.M         # the day's end moves a meter only on decided evidence` -- ... and
  polished only by m.
- `probe_cert.WEIGHTS = ("stakes" if "stakes_weights" in switches else "context" if "context_weights" in switches` -- the weights (accuracy by default).

### full_one
- `row = one(f, limit, arms=arms)` -- identification ...
- `return row, probe_one(f, row["arms"][a]["tree"], splits, budget, switches, a)` -- ... then the ladder (switch v1
  only).

### part
One independent part of an E4 evaluation (they run side by side).
- `row = one(f, limit, arms=arms) if what == "base" else None` -- "base": identification with every arm.
- `return row, probe_cert.head(f, row["arms"][a]["tree"] if row else D_tree)` -- the ladder's 8 + 0 rows from the
  proposed tree ("head": from a logged tree).
- `return None, probe_cert.passive_rung(f) if what == "passive" else probe_cert.split_rung(f, k)` -- the fair 8 + 0, or
  the rung (8 - k) + k.

### part_cost
- `return f.n*{"split": 1+1.25*(k or 0), "base": .3+len(arms), "head": .3, "passive": 1.}[what]` -- longest parts
  first.

### full
`main_cases.py full`: E4 (and E5's probing day through day_replay rows).
- `base = {r["feeder"]["name"]: r for r in read_rows(out)}` -- identification rows already written are reused ...
- `parts = [(f, w, k) for f in todo for w, k in [("head" if f.name in base else "base", None),` -- ... ("head" instead
  of "base").
- `*(("split", k) for k in args.splits)]]` -- one part per rung (--splits 1 = 7 + 1; E4's x+1 runs pass several).
- `jobs = {pool.submit(part, f, w, args.budget, sw, base[f.name]["arms"][a]["tree"] if w == "head" else None,` -- the
  parts.
- `pr = stamp(probe_cert.assemble(g["head", None], g.get(("passive", None)),` -- an evaluation's ladder row once all
  its parts are in.

### main
- `p.add_argument("--budget", type=lambda s: tuple(float(x) for x in s.split(",")), default=(12, 150, 2000, 2000),` -- the CLI default is (12,150,2000,2000). Specify 12,2000,30000,20000 for the proposed study configuration.
- `p.add_argument("--arms", type=lambda s: tuple(s.split(",")), default=("B", "D"),` -- E1: SB,X240; E2: X240 and its
  X arms; E3: XC.
- `p.add_argument("--splits", type=lambda s: tuple(int(x) for x in s.split(",")), default=(1, 2, 3))` -- the ladder's
  rungs.
- `p.add_argument("--days", type=int, default=0, help="run, full (E6, the trap test): days of data per evaluation (0: the case's 8)")` -- E6.
- `p.add_argument("--v-noise", type=float, default=0.,` -- E6.
- `p.add_argument("--cable-scale", type=float, default=1.,` -- E6.

## file: ptid/runs/probe_cert.py (selected)

The study's copy of the probing day (the standalone's topo/runs/probe_cert.py with the switches unfolded). Only the
ladder's parts, which the standalone does not have, are annotated here.

### head
The ladder's 8 + 0 row: the proposed tree from `one`, decided (`proposed`, which every comparison of x + 1 with
(x + 1) + 0 reads since 2026-12-04, F2), then root swap and polish, decided again (`proposed_finished`, a log only).
- `D_tree = node_probe2.decided(model, D_tree)[0]` -- the decided step ...
- `ref, moves = node_probe2.finish(model, D_tree, node_probe2.ST.node_seconds)` -- ... root swap (Algorithm 1's
  limit, F1) and polish ...
- `ref = node_probe2.decided(model, ref)[0]` -- ... decided again.
- `proposed_finished=dict(**outcome(model, ref, f, seconds), moves=moves), splits={},` -- logged; E4 compared it as
  8 + 0 until 2026-12-04.

### passive_rung
- `passive, model, passive_moves, _ = node_probe2.refit(data, seconds)   # its model (the gate as Algorithm 1 decided)` -- the fair 8 + 0: the ladder's own Algorithm 1 on the 8 passive days.

### assemble
- `row = dict(top, splits={str(k): s for k, s in splits.items()})` -- head + passive + rungs: one ladder row.

### one
- `return assemble(head(f, D_tree, seconds), passive_rung(f, seconds), {k: split_rung(f, k, seconds) for k in splits})` -- the whole ladder in a row (one worker).

## file: experiments/node_miqp/diagnostics/day_replay.py

E4b and the stage-0 replays: rerun the first probing day of split K from the row's own logged start tree, with
today's probe_cert and switches (the same data and start: only the day differs).

### (module)
- `settings = [x.split("=") for x in sys.argv[6].split(",")] if len(sys.argv) > 6 else []` -- NAME=VALUE switches (E4b's
  one-part-off arms, e.g. PHI=0).
- `crossing = [r["feeder"] for r in rows if not laminar(r["splits"][str(k)]["start"]["tree"])]` -- crossing start trees
  are abandoned.
- `for job_ in as_completed([pool.submit(job, r, k, settings) for r in rows]):` -- one worker per day.

### job
- `setattr(mod, name, type(getattr(mod, name))(float(value)))` -- this replay's switches (probe_cert's, or probe's as
  probe.NAME).
- `mc.probe_settings((b["homes"], b["cap_hour"], b["cap_day"], b["value"]), row.get("switches") or (),` -- the row's
  own budget ...
- `row.get("refit_arm", "D"))     # Algorithm 1 inside the day as the row ran it (E4: X240; until` -- ... and its
  Algorithm 1 arm (X240).
- `_, _, day = P.probing_day(f, sim, sim.hours(0, start), row["splits"][str(k)]["start"]["tree"], start, 1)` -- the day
  from the logged start.
- `split = dict(row["splits"][str(k)], days=[day], seconds=time.perf_counter()-t0, switches=P.run_switches(),` -- the
  replay's own switches recorded.

## file: experiments/node_miqp/diagnostics/ladder_accuracy.py

E4's table: every rung's tree against the truth, MAST accuracy first, and x + 1 against (x + 1) + 0 case by case.

### (module)
- `RUNGS = (("8+0", "8+0 (Algorithm 1's tree, as E1)")` -- for eight-day input, the passive reference is `proposed`. The printed rung names are hard-coded for eight days, so use the recorded duration when reading shorter runs.

### path
- `return frozenset(tuple(sorted(C)) for C in tree if i in C)` -- meter i's path: the lines that hold it.

### feeder_of
- `return mc.make_main(layout, int(seed[1:]), int(draw), pool)` -- the Case from a row's name.

### score
- `return dict(mast=f.n-mast.agreement([C for C in on_meters if 2 <= len(C) < f.n], T, f.n)[0],` -- meters kept by the
  MAST (the accuracy) ...
- `f1=d["f1"], right=sum(path(tree, i) == path(T, i) for i in range(f.n)), n=f.n,` -- ... F1 and right paths ...
- `verified=sum(path(tree, i) == path(T, i) for i in certified),` -- ... meters behind certified cabinet lines with the
  right path.

### main
- `rungs["8+0"] = r["proposed"]` -- (x + 1) + 0 is Algorithm 1's own tree, E1's (F2; probe_cert.head's polished
  tree until 2026-12-04).
- `rungs[k] = S["days"][-1]` -- x + k: the last probing day of split k.
- `bad = [name for name, d in rungs.items() if not laminar(d["tree"])]` -- crossing trees: the evaluation is abandoned.
- `pairs.setdefault(key, []).append((label, sc["8+0"]["mast"], sc["1"]["mast"]))` -- compare the split-1 endpoint and the all-passive identification tree case by case; these represent 7 + 1 and 8 + 0 for eight-day input.
- `p = sum(comb(w+l, k) for k in range(w, w+l+1))/2**(w+l) if w+l else 1.` -- the one-sided sign test.

## file: experiments/node_miqp/diagnostics/arm_compare.py

E1 and E2's tables: arms side by side on the same cases (rows of main_cases run).

### (module)
- `arms_of[name].update({a+suffix: x for a, x in r["arms"].items()})` -- arms merged by evaluation over files.
- `for a in [a for a, x in A.items() if not laminar(x["tree"])]:` -- crossing trees abandoned.
- `print(f"| {a} | {100*t['kept']/t['n']:.1f}% | {100*t['right']/t['n']:.1f}% | {100*t['rb']/max(t['nb'], 1):.1f}% | {t['found']:.0f} / {cert} of "` -- the pooled table, MAST accuracy first.
- `added = {C for p in x["passes"] for C in canonical([tuple(C) for C in p.get("added", [])])}` -- E2's step aims: lines
  the passes added ...
- `dropped = set(canonical([tuple(u["line"]) for u in x.get("undecided", [])]))` -- ... and lines the decided step
  dropped, true or false.
- `cmp[k][0 if ma[k] > mb[k] else 1 if ma[k] < mb[k] else 2] += 1` -- paired wins / losses / ties per measure.

### measures
- `mast = mc.mast_metrics(x["tree"], f)["mast_distance"]` -- MAST distance (kept = n - distance).
- `return dict(right=right, n=n, rb=rb, nb=nb, kept=n-mast, mast=mast, found=sum(x["found"]), cabs=len(x["found"]),` -- one arm's measures on one case.

## file: experiments/node_miqp/diagnostics/procedure_check.py

The 7 + 1 procedure checked against its own rules, on a fresh run or on logged rows (E4's --rows).

### (module)
- `DEFAULT = dict(phi=True, kappa_half=True, weights="accuracy", pi="decided", kappa="usefulness", a_r="one", steady=True,` -- the default day every row must record.

### check
- `fails[rule].append(what)` -- a rule's failures, printed at the end.

### check_rung
- `check("switches", sw.get(k) == v, f"{label}: {k}={sw.get(k)}")` -- the recorded switches.
- `check("trees", laminar(T), f"{label} {name}")` -- every tree of the day is laminar.
- `check("orders", len(u) <= probe_order_exact.HOMES, f"{label} hour {h}: {len(u)} homes")` -- each hour's order: homes,
  ...
- `check("orders", e["cost"] <= cap_hour+0.5, f"{label} hour {h}: {e['cost']} CNY")` -- ... CNY, ...
- `check("orders", sum(abs(a) for a in u.values()) <= cap+5e-4, f"{label} hour {h}: power cap")` -- ... the power cap.
- `check("questions", g < need+0.006 and need >= M-0.006, f"{label} hour {h} {k}: gap {g} need {need}")` -- every open
  question is open by the stop rule.
- `w, lw = 2*p*max(0., phi-pi)/n*M/max(delta, .1), e["weight"][k]` -- the logged weight against the formula.
- `acc[name] = 100*(n-mast.agreement(on, T, n)[0])/n if laminar(on) else float("nan")` -- MAST accuracy at the start
  and the end.

### main
- `mc.probe_settings((12, 2000, 30000, 20000), (), "X240")` -- the study's settings.
- `check("feedback", P.kappa_of(1., 2., .5) == P.kappa_of(-1., 2., .5), "kappa_of not direction-free at p0 = 1/2")` -- KAPPA_HALF: direction-free.
- `check_rung(f, S, label, replay_old="replay" in r and "start_switches" not in S)` -- --rows: logged rows.
- `rung = P.split_rung(f, 1)` -- else a fresh 7 + 1 (or 2 + 1 on the check feeder).

## file: experiments/node_miqp/diagnostics/attention_check.py (selected)

E4b: where a probing day's attention goes, and whether each part does what it is meant to (the aims table, files side
by side: the proposed day first, then each one-part-off arm).

### kind_of
- `return "cabinet line" if c < len(lines) and lines[c] in cabinets else "lateral line"` -- a question's kind by the
  line it edits.

### attention
- `short[kind(k)] += max(e["need"][k]-g, 0.)    # delta_R: its weight in eq. 15` -- open question-hours and shortfalls
  by kind ...
- `evid[kind(k)] += x` -- ... and the orders' expected evidence by kind.

### day_aims
One day's aim measures, as sums.
- `build.append(0 if i == 0 else build[-1]+bool(e.get("asked")))` -- builds: hour 0 and each rebuild.
- `added[k] = max(0., min(expect[k], need)-min(passive[k], need))` -- added evidence: the order's expected evidence on
  R above the passive one, both up to its shortfall.
- `share = e["cost"]*a/total if total > 0 else 0.` -- the hour's CNY shared by added evidence.
- `x["cny_not_arriving"] += share   # orders on R after its realised share fell below half` -- A2-K.
- `x["cal_ke"] += e["kappa"][k]*pred` -- calibration: realised against predicted gap change (raw and times kappa_R).
- `x["brier_pi"] += (pi-y)**2` -- the Brier score of pi_R.
- `decided = Q["led"] or k == end_lead or end.get(k, 2*M) >= M` -- a question is decided ...
- `x["useless"] += 1` -- ... or left open while useless (phi_R - pi_R < 0.1): A2-PHI.
- `x["settled_right"] += (tw[0] > 0 and Q["led"]) or (tw[0] < 0 and decided and not Q["led"])` -- A2-W: settled toward
  the truth.
- `x["false_leader_hours"] += 1` -- E9: an hour whose leader is further from the truth than its build's tree (a false
  leader), and the CNY spent in it.
- `x["false_add_led" if Q["led"] else "false_add_no" if decided else "false_add_open"] += 1` -- E9: a false added line
  (an "add" or "new" question away from the truth) answered "no", led, or left open.
- `x["cab_found"] = len(missing & end_tree)` -- A2-N: missed cabinet lines found.
- `x["laterals_true" if C in true_set else "laterals_false"] += 1` -- A2-A: laterals added.
- `x["climb_acted"] += 1` -- A2-E: the end climb changed the leader.
- `x["mast_end"] = n-mast.agreement(on_meters(end_tree, n), true, n)[0]` -- MAST at the end, for context.

### aims
- `print(f"| {part} | {measure} | " + " | ".join(get(s) for s in sums) + " |")` -- one row per aim, the files side by
  side.

### crossing
- `return not laminar(S["start"]["tree"]) or not laminar(d["tree"])` -- crossing days are left out of every file.
