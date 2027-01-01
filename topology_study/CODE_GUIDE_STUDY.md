# Guide to the study's code (history)

> The guide to `ptid/method`, `ptid/runs` and the diagnostics, which made the stored results and replay them. For the
> production code, `ptid/prop`, read [CODE_GUIDE.md](CODE_GUIDE.md). The standalone that section 17 describes is in commit
> `31f71a17`; the present one is a generated copy of `ptid/prop`.

A map of the research code for a new researcher. It explains what the code does, where each part lives, how one
case goes from synthetic data to a reported tree, and how experiments are launched, checked and read.

- **Pinned code:** commit `fbe496d` (branch `exp/p1m_noord_reuse_20261220`). Every module, function and
  command-line flag named below was checked against that commit. Paths are relative to `topology_study/` unless
  they start with `topology_study/`.
- **Pinned notes:** branch `exp/node_miqp_20261128` at `f1f361d0` (the P1.3 result).
- **Out of scope:** the standalone copy of PROP (`standalone/`). It has its own guide in Chinese (section 17).
  This guide covers the research tree: `ptid/`, the diagnostics tools, the experiment scripts and how results
  flow from them.

> **Adopted on 2026-12-28 (the user: "Yes, adopt them"): new probing settings.** New probing runs of PROP use branch
> `exp/probing_cleanup_20261227` at `d10a7409`. The rest of this guide still describes the pinned commit, whose
> settings produced every probing result in the paper so far. What differs:
>
> | Setting | Pinned commit (stored results) | Adopted |
> |---|---|---|
> | Power cap (`order_cap`) | 25% of mean demand (`AGG_SHARE`, `CAP_VERSION` 2) | round(0.2 N) kW, at least 1 kW, N = metered customers (`KW_PER_CUSTOMER`, `CAP_VERSION` 3) |
> | Customers an hour | at most 12 | no limit (optional) |
> | CNY an hour, a day | 2000, 30000 | no limit (each optional; 0 a day still means no orders) |
> | kappa_R | in [0.25, 1] (`KAPPA_MIN`) | in (0, 1], no floor |
> | psi | 20000 / m CNY per unit of H | the same number, read as a tuning coefficient |
> | `--budget` | `12,2000,30000,20000` | leave it out (default `none,none,none,20000`) |
>
> The older scripts that pass `--budget 12,2000,30000,20000` repeat old runs only. `preflight.py` on the new branch
> refuses ordering days with an older cap or another budget. The cap is adopted for the synthetic cases; the cap of the
> real feeders is still open. Evidence: `experiments/node_miqp/cleanup/` (96 development cases, not worse). This is no
> freeze.

## Contents

1. What the project does, and PROP in one paragraph
2. Repository and branch layout
3. Read the code in this order
4. Where do I start? Which file do I change for X?
5. Directory map (live for PROP, or history)
6. The PROP pipeline end to end
7. Data flow and file formats
8. Worlds and the resource model
9. Baselines and where each lives
10. Glossary
11. Environment variables and switches
12. How experiments run: phase scripts, per-job runners and checks
13. How to run things
14. Tests
15. Pitfalls
16. Recorded results: where to read them
17. The standalone copy and its Chinese guide

---

## 1. What the project does, and PROP in one paragraph

The project identifies the topology of a low-voltage (LV) feeder from smart-meter data. A radial feeder induces a
*laminar family* of meter groups: each cable ("line") carries the power of the meters behind it. The aim is the
true family (the tree) from hourly active and reactive power and voltage at every meter and at the point of common
coupling (PCC). Data come in two kinds. *Passive* days are ordinary operation. A *probing* day adds one day in which
the operator buys small, hourly changes of consumption from flexible participants. These are home batteries and
deferrable loads in the A cases, and microgrids' battery offers in the M cases. The changes are chosen to separate
the leading tree from its rivals. The case families, worlds and budgets are synthetic but built on real household
load profiles (an EDP data set) and PV profiles.

**PROP** is the proposed method, named `WGT` in the code and in every row. It has two algorithms.

- *Algorithm 1* (`ptid/method/identify.py`, arm `WGT` of `ptid/runs/main_cases.arm_settings`) scores a tree by
  a half-BIC criterion H (LinDistFlow residuals plus a price per line) and searches for the lowest H. Nine tree
  builders vote a line pool; a tree MIQP picks the first tree; then passes repeat until the tree stops changing. A
  pass generates new lines (enumeration at nodes up to K = 9 children, a node MIQP beyond), re-selects the lines
  with a tree MIQP, swaps lines and polishes single meters. WGT gives Gurobi 3600 s per node MIQP and for the first
  tree.
- *Algorithm 2* (`ptid/runs/probe_cert.py`, `probe_day`) runs the probing day. Each hour it refits every
  candidate tree on all data so far. The leader changes only when a rival beats it by the margin m = 4.6. The
  questions are one-edit rivals of the leader. Each is weighted by its chance of being wrong (HG-W). An order MIQP
  buys the most useful changes within the budget, and the participants' world delivers them.
- At the end of the day, *DUAL* (`experiments/node_miqp/diagnostics/leader_fixed.py --dual`) runs Algorithm 1's
  loop on all the data twice: once from a new first tree and once from the day's leader. It keeps the tree with
  the lower H.

Results are judged by MAST accuracy first (`ptid/method/mast.py`). Certificates come second.

---

## 2. Repository and branch layout

The repository has two lines of history that must not be mixed. A third kind of branch carries the runners
for one experiment.

| Line | Branch | Head | What it holds |
|---|---|---|---|
| Code | `exp/wgt_20261219` | `b2ddc7d` (arm WGT), `a6f837c` (WGT readout) | WGT = WG with 3600 s limits |
| Code | `exp/prop_abl_20261219` | `a1672e9` | PROP's ablation arms W0T, W0NT, WGBT |
| Code | `exp/prop_standalone_20261219` | `71769df` | the standalone copy of PROP (`standalone/`) |
| Code | `exp/prop_offers_20261219`, `exp/prop_cap_20261219` | OF commits; `e9e5aec` (CAP) | battery world v2 (microgrids' own menus); M power cap from passive days only |
| Code | `exp/prop_ofcap_20261219` | `90e65e0` | combined head: battery 2 + cap 2 (merge `b6288b8`); 739 strict tests |
| Code | `exp/p1m_noord_reuse_20261220` (same commit as `exp/p13_20261220`) | **`fbe496d`** | `90e65e0` + `preflight.py rows --v1-noord-reuse`; 740 strict tests. P1.2M and P1.3 ran here |
| Code | `exp/review_fixes_20261222` | `47288963` | `fbe496d` + three fixes of the 2026-12-22 review (logging and refusals only; same solves, orders and trees): use it for new runs once a registration names it |
| Notes | `exp/node_miqp_20261128` | `f1f361d0` | registrations, plans, phase scripts, readouts, `EXPERIMENTS.md` |
| Runners | `origin/codex/p13-stage1-20261221` | `aa1f08f` | P1.3's per-job runners (`P1/stage1`, `P1/stage2`), on top of notes `1433414` |
| Guide | `origin/codex/prop-standalone-guide-20261221` | `40108fa` | `topology_study/prop_guide_zh/` (Chinese standalone guide), on top of `fbe496d` |

The rules that follow from this:

- **Run code only from the code line.** Use a detached checkout of `fbe496d` (or a later code commit that a new
  registration names). The notes branch also has a `ptid/`, but it is older code: its merge-base with the code
  line is `92f038f`, the commit of tag `freeze-20261206`. Never run it.
- **Read plans and results only from the notes branch.** The code line also carries copies of
  `experiments/node_miqp/EXPERIMENTS.md`, `README.md` and some phase folders, frozen when the lines split. They are
  stale.
- Most notes commits are titled `WIP (temporary): ...`. Each records a registration, a launch or a result. Rows
  and logs stay in the run folders on the server and in a local mirror; only readouts and result entries are
  committed.
- Freeze tags: `freeze-20261204` (arm X240), `freeze-20261206` (HG-W weights, households world), `freeze-20261213`
  (arm XD). A planned fourth freeze (VAL0) was never tagged. PROP (WGT) is the base method by decision, not by a
  freeze tag.
- `topology_study/README.md`, `METHOD.md` and `PROPOSED_METHOD.md` describe older method versions (up to VAL0). For
  PROP, trust the code at `fbe496d`, this guide and `EXPERIMENTS.md` on the notes branch.

---

## 3. Read the code in this order

Each step uses only what the steps before it define.

1. `ptid/method/sets.py`: what a line and a tree are (`canonical`, `laminar`, `is_line`, `lines_of`,
   `children`, `crossing_map`).
2. `ptid/method/model.py`: the score. `Model` (LinDistFlow on squared voltage), `Fitter`, `crit`, `line_price`,
   `information_ratio`, `saturated_sigma2`, and the module switches `PENALTY`, `ETA_HOURS`, `P_S`.
3. `ptid/method/builders.py`: the nine builders behind `builder_trees` (`rnj`, `nj`, `rg`, `hierarchy`,
   `star_residual`, ...).
4. `ptid/method/miqp.py` (`tree_miqp`, `response_bounds`), then `ptid/method/search.py` (`local_search`,
   `node_miqp`, `node_miqp_multi`, `node_price`, `node_swap`, `pair_swap`). These are the two MIQPs.
5. `ptid/method/identify.py`: Algorithm 1. Read `Settings` field by field, then `identify`, `first_tree`,
   `passes`, `price_select`, `price`, `parent_width`, `swaps`, `place_load`. `END_ONLY` lists the fields read only
   after the search.
6. `ptid/runs/main_cases.py`: the cases and the arms. `Case`, `MAIN`, `make_main`, `main_instances`, `limits`,
   `arm_settings` (the arm lineage, section 10), `one` (one x + 0 evaluation), `run`, `right_paths`,
   `mast_metrics`, `probe_settings`. Then `ptid/method/mast.py`.
7. `ptid/runs/node_study.py`: `Simulator`, `Meters`, `model_of`, `score`, `write_row`, `read_rows`,
   `feeder_dict`. This is how data are drawn and rows are stored.
8. `ptid/runs/node_probe2.py`: `refit` (Algorithm 1 inside a probing run), `certify`, `outcome`, `polish`,
   `decided`, `on_leaves`, `PLACE_MARGIN`, `KEEP_MARGIN`, and the module-level `ST` (the arm's settings).
9. `ptid/method/probe.py`: `ProbeSettings`, `prediction`, `separation`, `band_interval`, `feasible_blocks`,
   `RB_MAX`.
10. `ptid/runs/probe_cert.py`: Algorithm 2. Read the constants block (lines 96-220) first, then `questions` and
    its helpers, `target`, `open_questions`, `p_wrong`, `question_weights`, `order`, `kappa_of`, `shrink`, `ask`,
    `probe_day`, `day_end`, `probing_day`, `run_switches`.
11. `ptid/runs/probe_order_exact.py`: `menu`, `shortlist_exact`, `order_miqp`.
12. `ptid/runs/households.py`: `world`, `Households`, `Microgrids`, `battery_world`.
13. `experiments/node_miqp/diagnostics/day_replay.py`: how the study builds 5 + 0 starts and runs probing days,
    including the baselines.
14. `experiments/node_miqp/diagnostics/leader_fixed.py`: `job_dual` and `refine` (DUAL), `cert_reuse`,
    `full_check`, `node_h`.
15. The checks: `preflight.py`, `participants_check.py`, `of_check.py`, `baseline_ratio.py`,
    `wrong_cert_check.py`, then the readout `wgt_readout.py` (all in `experiments/node_miqp/diagnostics/`).
16. One phase script on the notes branch, `experiments/node_miqp/P1/phaseP1M.sh`, and the P1.3 runner
    `experiments/node_miqp/P1/stage1/stage1.py` on the runners branch (section 12).

The module docstrings are long and dated. They record why each switch exists. Read the first paragraph of each
docstring and skip the history unless you need it.

---

## 4. Where do I start? Which file do I change for X?

Any change to the method or the protocol is registered in `EXPERIMENTS.md` (notes branch) before the first row is
made. The checks in `preflight.py` assert the registered settings. A change they do not know about fails the
preflight on purpose.

| I want to ... | Start here | Also touch |
|---|---|---|
| understand the score H | `ptid/method/model.py`: `Model`, `crit`, `line_price` | `information_ratio` (the P2 price), `PENALTY`, `ETA_HOURS` |
| change the line price | `model.line_price`, `information_ratio` | `preflight.check_env` (asserts `p2`); `test_p2_penalty.py` |
| add or change an Algorithm 1 arm | `main_cases.arm_settings` (+ a field in `identify.Settings` if new) | `preflight.py` arm checks; a test such as `test_wgt.py` or `test_ablation_arms.py` |
| change line generation or the node MIQP | `search.node_miqp`, `identify.price_select`, `identify.passes` | `solvelog` steps if you add a solve kind |
| change the tree MIQP | `miqp.tree_miqp` | `test_method.py` (MIQP against enumeration) |
| change a tree builder | `builders.py` (`builder_trees`) | the RG-t / RNJ-t baselines (`diagnostics/builder_tol.py`) |
| add a case layout or family | `main_cases.MAIN`, `make_main`, `Case` | `preflight.check_layouts`, `check_names`; `test_case_length.py`, `test_mg_cases.py` |
| change the load or PV pool | `ptid/cases/edp.py` (`build`, `load_pool`), `main_cases.pool_profiles`, `pv_profiles` | `standalone/setup_data.py` copies the built files |
| change meter noise or the power flow | `node_study.Meters`, `node_study.Simulator`, `ptid/cases/physics.py` | `test_node_study.py`, `test_power_factor.py` |
| change the probing questions | `probe_cert.questions` (`alternatives`, `additions`, `new_lines`, `load_places`) | `test_attached_questions.py` |
| change the question weights | `probe_cert.p_wrong`, `question_weights` | `test_half_gap_weights.py`, `test_question_weights.py` |
| change the order or the budget | `probe_cert.order`, `order_limit`, `order_cap`; `probe_order_exact.menu`, `order_miqp` | `main_cases.probe_settings` (budget), `test_probe_order.py`, `test_order_cap.py` |
| change what participants can deliver | `ptid/runs/households.py` (`Households`, `Microgrids`, `BATTERY_VERSION`) | `of_check.py`; `test_households.py`, `test_battery_world.py`, `test_of_offers.py` |
| change the hourly leader or the question rebuild | `probe_cert.probe_day` (hour loop), `ask`, `LEAD_MARGIN`, `SWITCH_MARGIN`, `STEADY` | `run_switches` (recorded in every row) |
| change the end of the day | `leader_fixed.job_dual`, `refine` (DUAL, what the study reports) | `probe_cert.day_end` is the in-module end (VAL0's); see section 6.7 |
| add a probing baseline | `probe_cert.probe_day` (the `RANDOM` branch), `fill_order`, `exc_order`, `BASELINE_MODES` | `day_replay.BASELINES`, `baseline_arg`; `preflight.KINDS`; `baseline_ratio.py`; `test_p0_baselines.py` |
| add or change a measure | `main_cases.mast_metrics`, `right_paths`; `ptid/method/mast.py` | `wgt_readout.measures`, `arm_compare.measures` |
| add a passive baseline | `ptid/runs/passive_baselines.run_baseline`, `ptid/runs/flynn.py` | `diagnostics/passive_tol.py` |
| add a check to a run | a new `check_*` in `preflight.py`, or a stand-alone checker printing `... PASSED` | the step's CHECK field in the phase script |
| plan a new experiment | `EXPERIMENTS.md` and `INVENTORY.md` on the notes branch | a new folder with a phase script or per-job runner (section 12) |

---

## 5. Directory map (live for PROP, or history)

"Live" means that PROP's runs at `fbe496d` import or call it. "History" means earlier phases of the study. Such
code still runs and is still tested in places, but PROP does not use it. Do not delete history modules: old rows
are replayed with them, and some live modules import helpers from them.

```
topology_study/
├── ptid/                      the research package (run everything from topology_study/ with PYTHONPATH=.)
│   ├── method/                Algorithms 1 and 2: numpy, scipy and gurobipy only, no case code
│   ├── cases/                 load pools, power flow, the real EDP feeder, paths
│   ├── runs/                  cases, simulation, probing days, worlds, row writers, CLIs
│   └── tests/                 pytest files (52) and golden/
├── experiments/
│   ├── node_miqp/
│   │   ├── diagnostics/       the study's run and check tools (155 files; about 20 are live, the rest one-off history)
│   │   ├── P2/                the P2 price study (PROTOCOL.md, phaseP2.sh)
│   │   ├── phase*/, e5_day/   older phases' scripts and rows (a stale copy; the notes branch has the current one)
│   │   └── EXPERIMENTS.md ... stale copies of the notes (read the notes branch instead)
│   ├── run.py                 dispatcher for the oldest studies only (four_feeders, line_exchange, ...)
│   └── four_feeders/, line_exchange/, node_pairs/, pool_audit/, probe_order/, root_ablation/, wide_feeders/   history
├── standalone/                PROP alone, folded and trimmed (section 17)
├── paper/, walkthrough/       draft and an older walkthrough
└── README.md, METHOD.md, PROPOSED_METHOD.md, PROTOCOL.md, RESULTS.md, PLAN.md, PROPOSALS.md, CHANGES.md
                               older descriptions (up to VAL0); not PROP
```

### 5.1 `ptid/method/` (all live except where noted)

| Module | One line |
|---|---|
| `sets.py` | lines as frozensets of leaves; `canonical`, `basis`, `compatible`, `laminar`, `is_line`, `lines_of`, `children`, `unions`, `crossing_map` |
| `model.py` | the LinDistFlow model and the score: `Model`, `Fitter`, `box_ls`, `crit`, `line_price`, `information_ratio`, `balance`, `load_share`, `saturated_sigma2`; switches `P_S`, `PENALTY`, `ETA_HOURS`, `BOUND`, `GATE` |
| `builders.py` | `builder_trees`: the nine builders (`NAMES`); `rnj`, `nj`, `rg` (with `tol` for the RG-t / RNJ-t baselines), `hierarchy`, `star_residual`, `r_hat`, `geometry` |
| `miqp.py` | `tree_miqp` (pick a laminar subset of a pool, Gurobi) and `response_bounds` |
| `search.py` | `local_search`, `node_miqp` (best new line at one node: d binaries cover all 2^d − d − 2 unions), `node_miqp_multi`, `node_price`, `node_swap`, `pair_swap`, `greedy_union`, `best_addition`; global `SOLVES`, `THREADS` |
| `identify.py` | Algorithm 1: `Settings`, `identify`, `first_tree`, `passes`, `price`, `price_select`, `parent_width`, `swaps`, `place_load`, `place_costs`, `evidence`, `pass_log`; `END_ONLY` |
| `labels.py` | `grouping` (a line's meters, used everywhere); `flip_test`, `local_flips`, `label_groupings` serve the earlier anchored method. PROP's certificate uses `node_study.node_label` instead (via `node_probe2.certify`) |
| `mast.py` | root-preserving maximum agreement subtree: `clusters`, `agreement`, `restriction`, `exhaustive`, `metrics` |
| `probe.py` | probing primitives: `ProbeSettings` (prices, band, psi), `prediction`, `separation`, `band_interval`, `feasible_blocks`, `RB_MAX` |
| `solvelog.py` | per-solve log: `LOG`, `stage`, `set_pass`, `record`, `note`; each entry has step, pass, kind, size, seconds, status, incumbent, bound, gap |
| `anchored.py`, `anchors.py` | history: the earlier Algorithm 1 with labels and anchors (arms B, L, D, N, P). `identify.identify` hands any arm without `select_loop` to `anchored.identify_anchored`; `probe.py` still imports two helpers |

### 5.2 `ptid/cases/`

| Module | Status | One line |
|---|---|---|
| `paths.py` | live | `OUTPUTS` = `$PTID_OUTPUTS` or the repository's `outputs/` |
| `edp.py` | live | builds `outputs/topology_study/edp_profiles.npz` from the EDP household data under `data/` (`build`, `load_pool`) |
| `physics.py` | live | `power_flow`, `Meters`, `hourly`, `read`: the AC power flow behind every reading |
| `edp_feeder.py` | live (E15) | the real EDP feeder used by `ptid/runs/feeder_case.py` |
| `library.py`, `real.py`, `world.py`, `manifest_dev.json` | history | the development library of the first studies |

### 5.3 `ptid/runs/`

| Module | Status | One line |
|---|---|---|
| `main_cases.py` | live | the case families and arms; CLI `show/run/summary/probe/ladder/check/scan/plot/full/...`; `Case`, `MAIN`, `make_main`, `main_instances`, `limits`, `arm_settings`, `one`, `run`, `mast_metrics`, `right_paths`, `probe_settings`, `world_kind` |
| `node_study.py` | live | `Simulator` (hours, history), `Meters`, `model_of`, `score`, `join`, `code_version`, `write_row`, `read_rows`, `feeder_dict`; `SEED`, `M` = 4.6 |
| `node_probe2.py` | live | Algorithm 1 inside a probing run: `refit`, `certify`, `outcome`, `polish`, `decided`, `on_leaves`, `finish`, `end_margin`; module state `ST`, `HOMES`, `CAPS`, `LAST_REFIT`, `PLACE_MARGIN` |
| `probe_cert.py` | live | Algorithm 2 (the certificate-driven day): questions, weights, order, `probe_day`, `day_end`, `probing_day`, `run_switches`, the baselines' order rules |
| `probe_order_exact.py` | live | the hour's order: `menu`, `shortlist_exact`, `order_miqp`, `kappa_slope`; `HOMES` |
| `households.py` | live | the participants' worlds: `world`, `Flat`, `Rooms`, `Batteries`, `Microgrids`, `Households`, `battery_world` |
| `node_probe.py` | live | `PS` (the `ProbeSettings` in use), `participants`, `M` |
| `node_pipeline.py` | live | `SHORT`, `FULL` limits that `main_cases.limits` builds on |
| `feeder_case.py` | live (E15) | `FeederCase`, `make_feeder`: the real-feeder (F) layouts |
| `passive_baselines.py`, `flynn.py` | live (baselines) | `run_baseline(method, P, Q, Y, V0sq, params)`: Park and Flynn |
| `node_ladder.py`, `node_confirm.py`, `node_roots_e2e.py`, `node_roots.py` | history, imported | `node_probe2` imports `final_tree`, `question`, `root_of`, `node_confirm` and `node_roots_e2e.settings` from them |
| `four_*`, `exchange_*`, `line_exchange`, `identify_cases`, `probe_cases`, `checks`, `node_exact`, `node_mechanism`, `node_pairs`, `node_price`, `node_probe_roots`, `node_recovery`, `node_report`, `pool_audit`, `probe_order_bench`, `random_*`, `root_*`, `wide_feeders` | history | earlier studies (N1-N10, four feeders, line exchange, ...) |

### 5.4 `experiments/node_miqp/diagnostics/` (the live ones)

| Tool | Role in PROP's runs |
|---|---|
| `day_replay.py` | builds 5 + 0 starts (`starts` mode) and runs probing days from starts, for PROP and for every probing baseline |
| `leader_fixed.py` | DUAL at the day's end (`--dual --arms D`), certificates, solve audit |
| `preflight.py` | the common preflight: `settings` before a step, `rows` after it (`rows --end` for DUAL files), `noise` |
| `participants_check.py` | every order went to eligible participants within limits (`PARTICIPANTS CHECK PASSED`) |
| `of_check.py` | offers and delivery: each hour's orders against the world's own offers, caps and costs (`OF CHECK PASSED`) |
| `baseline_ratio.py` | spend of a baseline day against PROP's plan day (r_S settled, r_C committed; the 0.95 gate) |
| `wrong_cert_check.py` | the full false-certificate check of x + 0 rows or probing rows |
| `wgt_readout.py` | case-by-case readout at 8 + 0, 6 + 0, 5 + 0 and 5 + 1 (`--ref` / `--new`) |
| `arm_compare.py` | measures and the "Solver:" table (proved against stopped solves, gaps in H) between arms |
| `noord_starts.py`, `noord_check.py` | NOORD's starts (`cap_day` 0) and its check |
| `probed_baselines.py` | rebuilds a day's full data from its logged orders (`probed_data`); DUAL and `wrong_cert_check` use it |
| `edp_wg.py` | runs retained real EDP feeders through WG's pipeline by runtime registration (`preflight.install_edp` loads it) |
| `builder_tol.py`, `passive_tol.py`, `flynn_check.py` | the passive baselines with tolerances (RG-t, RNJ-t, Park, Flynn) |

Most other files there are one-off checks from earlier phases. Each says in its docstring which phase it served.

---

## 6. The PROP pipeline end to end

```mermaid
flowchart TD
    A["Case<br/>main_cases.make_main(layout, seed, draw)"] --> B["Passive data<br/>node_study.Simulator(f).hours / history"]
    B --> C["x + 0 rows (8+0, 6+0)<br/>main_cases.py run --arms WGT<br/>main_cases.one -> identify.identify"]
    B --> D["5 + 0 starts (120 passive hours)<br/>day_replay.py starts ... WGT<br/>start_job -> node_probe2.refit"]
    D --> E["Probing day (hours 120-143)<br/>day_replay.py STARTS X5 ... D3 --arm VAL0<br/>probe_cert.probing_day -> probe_day"]
    E --> F["Day end in the row: probe_cert.day_end (VAL0)<br/>kept in the row, not reported"]
    E --> G["DUAL day end (reported 5 + 1 tree)<br/>leader_fixed.py X5 --dual --arms D<br/>--loop-arm WG --dual-limits WGT"]
    C --> H["Readouts<br/>wgt_readout.py, arm_compare.py,<br/>phase READ_*.md"]
    D --> H
    G --> H
```

The four reading points of a case are 8 + 0 and 6 + 0 (eight or six passive days, Algorithm 1 only), 5 + 0 (the
start: five passive days) and 5 + 1 (five passive days and one probing day, then DUAL). Every point uses the same
case and the same noise streams, so the points can be compared case by case.

### 6.1 Cases

- `main_cases.make_main(layout, seed, index=0, pool="dev")` returns a `Case`. The layout fixes the network:
  `MAIN[layout]` gives the number of children of the LV board, the cabinets (lines that hold other lines) and the
  cable resistance. The seed and the draw index pick the load profiles from the pool and the first day.
- PROP's eight layouts (`L8` in the phase scripts): `A1` (16 children, one cabinet with 12), `A2s2` (20, two
  cabinets in series, 15 then 10), `A2p` (20, two cabinets side by side, 8 and 7), `N0` (16, no cabinet; a control),
  and their M twins `M1`, `M2s`, `M2p`, `M0`. An M twin has the same network, customers, days and noise as its A
  twin. Its PCC nodes are microgrids (`der="mg_balanced"`) with PV and batteries.
- `main_instances(seeds, layouts, per_seed, pool)` yields the cases. A layout name that starts with `F` is a real
  EDP feeder (`feeder_case.make_feeder`; experiment E15).
- Case names: `main_edp_dev_<layout>_<draw>_n<meters>_s<seed>`, for example `main_edp_dev_A2p_0_n74_s81`.
  Notes and runners shorten this to `A2p_0_s81`.
- Seeds: development seeds 81-92. The P1 studies use 81-86: 8 layouts x 2 draws x 6 seeds = 96 cases. Seeds 93
  and 94 are kept for a confirmation run that has not been launched; `preflight.py` refuses any seed above 92
  (`MAX_SEED`), and the reserved EDP hold-out feeders (`EDP_HOLDOUT`).
- Loads: real EDP household profiles (`--loads edp`; the CLI default is `synthetic`) times `LOAD_SCALE` = 3. Each
  meter has a power factor drawn per hour from `PF_RANGE` = (0.90, 0.99). No house exceeds `FUSE_KW` = 14.5 kW in
  any quarter hour. M cases add PV from `data_external/pvgis_oviedo_2019`. A case holds `DATA_HOURS` = 216 hours
  (8 days + 1); `--days X` makes a case of X days.

### 6.2 Passive data

- `node_study.Simulator(f)`: `hours(first, count, order=None, order_q=None)` returns the readings of `count`
  hours from hour `first`, with an optional order (active and reactive power changes per meter) applied. `history()` returns all of the
  case's hours. The readings come from `node_study.Meters`: fixed gains per case (`physics.Meters`, seeded by the
  case's seed and network, not by its loads) and the noise of each hour from its own stream. The same hour
  therefore reads the same noise in every run and every arm, and an A case and its M twin share gains and noise.
- `node_study.join(data, more)` appends hours. `node_study.model_of(data, load=...)` builds the `Model`. With
  the PCC meter the model can include an unmetered load (an extra leaf, index n, its flow from the power balance)
  when the gate finds a load share of at least `GATE` = 1% (`model_of` with `load=None`, and `identify.first_tree`
  in the same way). A probing day keeps its start's decision, so every tree of the day has the same leaves.
- `node_study.score(model, tree)` is H of a tree on the data. Every comparison of trees in the study uses it.

### 6.3 Algorithm 1: `identify.identify` with arm WGT

`identify(P, Q, Y, V0sq, Ppcc, Qpcc, st, log)` runs the revised Algorithm 1 when `st.select_loop` is true. Every
arm from S on has it. The steps, with the `Settings` fields that control them:

| Step | Code | Controlled by |
|---|---|---|
| gate: model the unmetered load? | `first_tree` (`balance`, `load_share`) | `gate` |
| model and price | `model.Model(..., lam, p_s)` | `PTID_PENALTY`, `PTID_ETA_HOURS`, `PTID_P_S` |
| nine builder trees, vote pool | `builders.builder_trees`; lines held by at least `first_votes` trees | `first_votes` = 3 |
| first tree | `solve` (local search from each builder tree, then `miqp.tree_miqp`) | `first_seconds` = 3600 (WGT) |
| pass: line generation | `price_select` / `price`: enumeration at nodes with at most `K` = 9 children, `search.node_miqp` beyond | `node_seconds` = 3600 (WGT), `node_price_from` = 3, `node_gamma` |
| pass: re-selection | tree MIQP over the pass's lines; WG prices a new line `0.5 ln(2^c - c - 2)`, c the parent's width when the line was generated | `select`, `select_price` = "gen", `reselect_every` |
| pass: swaps | `swaps` (`search.node_swap`) | `node_swap` |
| pass: polish | one-meter moves gaining more than 1e-3 | `loop_polish` |
| stop | the tree is unchanged by a pass, at most `rounds` = 8 passes | `until_stable` |
| outputs | meter tree, lines, pool, the load's path and places, evidence | `evidence` |

`passes(model, tree, pool, st)` is the loop alone. DUAL calls it from other start trees (section 6.7). For WG and
WGT, the end steps (root swap, prune, end polish) and the decided step are all off: `root_swap`, `end_prune`,
`end_polish`, `decided_step` and `prev_*` are False in the lineage. `END_ONLY` lists the fields that are read only
after the search. Arms that differ only in them can share one search (`day_replay` phase O mode).

Every Gurobi solve is logged by `solvelog.record` with its step (`first_tree`, `generation`, `reselect`, `swap`,
`pair_swap`, `root_swap`, ...). Readouts count proved solves (status 2) against stopped ones and report the gap
of each stopped solve in H.

### 6.4 x + 0 rows (Algorithm 1 alone)

```
python -B ptid/runs/main_cases.py run --loads edp --layouts A1,A2s2,A2p,N0,M1,M2s,M2p,M0 --per-seed 2 \
    --limits mid --budget 12,2000,30000,20000 --days 8 --seeds 81 --arms WGT --out d8_WGT_s81.jsonl --workers W
```

`run` builds the cases and calls `one(f, limit, label_seconds, arms)` per case. `one` reads `Simulator(f).history()`
(X days), runs `identify` for each arm, certifies the result (`node_probe2.certify`: the node flip test and the
one-meter check at m) and writes one row per case (`node_study.write_row`). Rows that are already in `--out` are
skipped, so a run can resume.

### 6.5 5 + 0 starts

```
PTID_ETA_HOURS=120 python -B experiments/node_miqp/diagnostics/day_replay.py starts \
    cases:dev:A1,A2s2,A2p,N0,M1,M2s,M2p,M0:81,82,83,84,85,86:2:WGT starts_WGT_s8186.jsonl W 1 all --days 6
```

`ROWS` = `cases:POOL:LAYOUTS:SEEDS:PER_SEED[:ARM]` builds the cases directly. `start_job` runs
`node_probe2.refit(data, seconds, undecided=...)` under the arm's settings on the first 120 hours (a 6-day case
less its probing day). It records the start tree, its `outcome` and its undecided lines (the attached questions).
It also records what each undecided line became at the day's start (`probe_cert.ask`: asked, held, crossing,
duplicate or out of reach). `PTID_ETA_HOURS=120` fixes the P2 price's η on the passive hours.

### 6.6 The probing day (Algorithm 2)

```
PTID_ETA_HOURS=120 python -B experiments/node_miqp/diagnostics/day_replay.py starts_WGT_s8186.jsonl \
    x5_WGT_M_s8186.jsonl W 1 <feeder names or all> START_CLIMB=0,SWITCH_CLIMB=0 --arm VAL0
```

`day_replay.job` sets the budget and the arm (`settings_of` calls `main_cases.probe_settings`; `NAME=VALUE`
sets `probe_cert` switches by `setattr`). It then calls `probe_cert.probing_day(f, sim, data, tree, first_hour, 1)`.
The overrides `START_CLIMB=0,SWITCH_CLIMB=0` are the registered "D3" form: the day's questions come from the
start tree and the leader as they are, not from a climbed tree.

`probe_day(f, sim, data, tree, first_hour, seconds, attached, world)` runs 24 hours. Before the first hour it builds
the world (`households.world`), the first questions (`ask`) and the power cap (`order_cap`). Each hour:

1. **Refit.** Score every tree (the leader `"T"` and each question's tree) on all data so far.
2. **Leader.** The leader changes only to a tree that beats it by `LEAD_MARGIN` (m). If the leader beats the
   questions' tree by `SWITCH_MARGIN` (m, with `STEADY`), the questions are rebuilt from the leader (`ask`),
   and the trees that led earlier stay as rivals.
3. **Open questions.** Each rival has a target gap (`target`: m, or `PLACE_MARGIN` = m + ln 50 for the
   unmetered load's place). `open_questions` keeps the rivals below their target, with their shortfalls.
4. **Feedback κ.** `kappa_of` is the share of the predicted evidence that a question has realised (posterior
   mean, prior N(1, 1), within [`KAPPA_MIN` = 0.25, 1]). `shrink` scales each rival's predicted separation by
   sqrt(κ) as the order sees it.
5. **Weights.** `question_weights` (HG-W): w_R = 2 p_R with p_R = 1 / (1 + e^(g_R/2)) (`p_wrong`), g_R the
   rival's gap.
6. **Order.** `order` builds the operator's menu once (`probe_order_exact.menu`: band, transformer and budget
   filters; offers are dropped, never resized), starts from the exact best order over the 6 most useful customers
   (`shortlist_exact`) and solves `order_miqp` to `ORDER_GAP` = 1% or `ORDER_SECONDS` = 20 s. The hour's budget is
   min(CNY per hour, CNY left in the day). Under a baseline, `RANDOM` is set and `fill_order` / `exc_order` /
   `random_order` replace this step.
7. **Delivery.** `world.deliver(h, u)` returns what the participants actually deliver on the real load (plus the
   rebound of earlier orders) and a delivery log (settled cost, kWh, fuse cuts). The meters read it:
   `data = join(data, sim.hours(first_hour + h, 1, dp, dq))`.

Each hour appends one log entry (section 7). After the hours, `probing_day` calls `day_end` (with `END_CLIMB`:
climb from the leader, then `node_probe2.refit` with `prev=lead` under the row's `refit_arm`, here VAL0) and
returns the day row: the tree and its `outcome`, targets, cost, settled, hours, homes, kWh and the hourly log.

### 6.7 DUAL: the reported end of the day

```
PTID_ETA_HOURS=120 python -B experiments/node_miqp/diagnostics/leader_fixed.py end_WGT_M_s8186.json \
    x5_WGT_M_s8186.jsonl --dual --arms D --loop-arm WG --dual-limits WGT --certs --whole-tree --audit --workers W
```

`job_dual(row, ...)` rebuilds the day's full data from the logged orders (`probed_baselines.probed_data`).
It forms T_N^0 (`identify.first_tree` on all the data) and T_L^0 (the day's leader). It runs both through the loop
(`refine` -> `identify.passes`) under WG's settings with WGT's limits, with re-selection in every pass (arm form
`D` of `DUAL_FORM`). It keeps the tree with the lower H; a tie within `DUAL_TIE` = 1e-9 keeps T_N. With `--certs
--whole-tree` the day's logged certificates are reused only when the whole tree equals the day's tree
(`cert_reuse`); otherwise the tree is certified here (`certs`) with the full false-certificate check
(`full_check`). `--audit` adds the solve log and `node_h` (proved and stopped node MIQPs with gaps in H). The
output is one JSON object keyed by feeder name; `trees["D"]` is the reported 5 + 1 tree.

The day row's own tree (from `day_end`, VAL0) stays in `x5_*.jsonl`. Readouts of PROP use DUAL's tree.

### 6.8 Measures

`main_cases.mast_metrics` and `right_paths` give, in this order (the order of every table):

1. **MAST accuracy**: the share of meters kept by the root-preserving maximum agreement subtree of the found and
   the true tree (`mast.metrics`).
2. **Right path %**: meters whose path of lines from the root is right.
3. **Behind cabinets %**: the same for meters behind a cabinet line.
4. **F1** of the meter groupings; **extra (false) lines**; **cabinet lines** found.
5. Certificates come second. Counting convention: `certified` (rows, DUAL records) counts certified **true** cabinet
   lines only; `full_wrong` counts certified **false** ones; all certified lines are the sum, and the false-certificate
   proportion is `full_wrong / (certified + full_wrong)`. Recall (found / true lines) and coverage (certified true /
   true lines) are separate numbers. Sources: certified cabinet lines and wrong certificates (`wrong_cert_check.py`, DUAL's
   `full_check`).
6. A solver check goes with every report: node MIQPs proved against stopped, and the stopped gaps in H against m.

`wgt_readout.measures` computes the same per case from x + 0 rows, starts or DUAL files.

---

## 7. Data flow and file formats

Rows are JSON Lines, one case per line, appended by `node_study.write_row` and read by `node_study.read_rows`.
DUAL outputs are a single JSON object. Every tree is a list of lines; a line is a sorted list of meter indices
(the unmetered load, when modelled, is leaf `n`).

### 7.1 File names used by the PROP runs

| File (run folder) | Made by | Holds |
|---|---|---|
| `d8_WGT_s<seeds>.jsonl`, `d6_WGT_s<seeds>.jsonl` | `main_cases.py run --days 8 / 6` | x + 0 rows |
| `starts_WGT_s8186.jsonl` | `day_replay.py starts` | 5 + 0 starts (the probing days read them) |
| `x5_WGT_<A\|M>_s<seeds>.jsonl` | `day_replay.py` (day mode) | PROP's 5 + 1 day rows |
| `x5_WGTnoord_*`, `x5_OPT_*` | `day_replay.py` | NOORD and OPT days (section 9) |
| `x5_<RULE><rep>_<case>.jsonl`, e.g. `x5_RAND-H1_A2p_0_s81.jsonl` | `day_replay.py --baseline RULE:PLAN:REP` | baseline days, one case per file |
| `end_WGT_<A\|M>_s<seeds>.json` | `leader_fixed.py --dual` | DUAL records keyed by feeder name |
| `logs/<step>.log`, `md5_<RUN>.txt`, `COPY_<RUN>.txt`, `READ_<RUN>.md` | phase script | step logs, output checksums, the copy list for the mirror, the readout |

`<seeds>` is written compactly: `s81`, `s8186` (seeds 81-86), `s8286`.

### 7.2 x + 0 row (`main_cases.one`)

| Key | Meaning |
|---|---|
| `feeder` | **a dict** (`node_study.feeder_dict`: the `Case` fields such as `kids`, `roots`, `label`, `seed`, `profiles`, plus `name` and `n`), not a name |
| `code` | `node_study.code_version()`: `{commit, dirty}` (dirty: tracked files differ from the commit) |
| `p_s`, `penalty` | the p_s setting and the value used; the price's kind, η, β, N and `eta_hours` |
| `arms` | `{ARM: {tree, f1, extra, certified, cert_gaps, passes, solve_log, timing, gate, ...}}`, one entry per `--arms` arm |
| `roots`, `source`, `roots_in_first` | the true cabinet (root) lines, the unmetered load's true path and place, whether each root line was in the first tree |
| `builder_trees`, `builder_f1`, `builder_extra` | the nine builders' trees and their scores (the builder baselines) |
| `seconds` | the case's wall time |

### 7.3 Start and day rows (`day_replay.py`)

Top level: `feeder` (**the name string**), `budget` (`homes`, `cap_hour`, `cap_day`, `value`), `refit_arm` (the
arm inside the day; VAL0 on PROP's days), `start_arm` (WGT), `switches`, `replay` (a sentence on how the row was
made), and `splits`. Only split `"1"` is used by PROP:

| `splits["1"]` key | Meaning |
|---|---|
| `start` | the start: `tree` and the `node_probe2.outcome` fields (`found`, `certified`, `node_certified`, `meter_gap`, `wrong`, `f1`, `load`, ...), `moves`, `undecided` (the attached questions with their fates), `hours` (120) |
| `days` | `[day]`: empty in a starts file, one day row in an x5 file |
| `switches` | `probe_cert.run_switches()`: code, steady, lead_margin, weights "HG-W", kappa "usefulness", rb_max, p_s, attach, cap {version, share}, world {kind, share, battery, prices, battery_world, ...}, order limits, refit {the arm's settings} |
| `start_switches` | the switches of the start's run |
| `hours`, `pf` | the case's length (144 for 5 + 1) and power-factor range |
| `penalty` | the P2 price's terms on the passive history (`penalty_of`) |
| `overrides` | the `NAME=VALUE` values of the run (D3: `START_CLIMB` 0, `SWITCH_CLIMB` 0) |
| `baseline` | baselines only: rule, rep, basis, fill, source, plan `{hour: CNY}`, plan_hours, plan_cny, proposed, seed, mode, exc |
| `random` | phase Q's random baseline only |
| `seconds` | the day's wall time |

The day row (`probe_cert.probing_day`) holds the day-end tree and its outcome, plus: `targets` (questions, lines,
attached, asks, lead, lead_tree, the end gaps, `baseline` for baselines), `moves`, `kept`, `end_trace` (the day
end's steps and `solve_log`; from `47288963` also `hourly_solves`, the hours' proved and stopped solves, and
`certificate_log`, the certificates' solves), `undecided`, `cost` (committed CNY), `settled` (CNY paid as delivered, the reported
spend), `hours` (hours with an order), `homes`, `kwh`, `kwh_delivered`, `fuse_cut`, `rivals` (open questions per
hour) and `hourly`.

Each `hourly` entry:

| Key | Meaning |
|---|---|
| `hour`, `lead`, `asked` | hour 0-23, the leader's name (`"T"` after a rebuild), whether the questions were rebuilt |
| `open`, `need`, `kappa` | each open question's gap, target and κ |
| `order`, `cost` | `{meter: kW}` (to 1e-6 kW) and committed CNY; `order` is null in an hour without one |
| `weight`, `p_R` | HG-W weights and chances |
| `solver`, `expect`, `passive` | the order MIQP's info (J, bound, status, seconds, offered, kept), the predicted evidence with and without the order |
| `delivery`, `fuse_cut` | the world's delivery log (settled CNY, kWh delivered, limits) |
| `baseline`, `random` | baselines only: target, carry in/out, spend, fill info |
| `toward`, `closed` | log only (`AIM_LOG`): questions against the truth, closed gaps |

### 7.4 DUAL record (`leader_fixed.py --dual`)

`{feeder name: rec}` with: `feeder`, `n`, `load`, `trees` (`A`-`D` for the four arm forms, `N0`, `L0`,
`logged`, `paths`), `meas` (the measures of each tree), `outcomes`, `deletions` (single-line deletions left),
`cert_source` (reused or certified here, and why; the full check), `loop_arm`, `dual_limits`, `p0`,
`solve_log`, `node_h`, `audit`, `seconds`. The reported tree is `trees["D"]`.

### 7.5 How results flow

```
case spec ──► x + 0 rows (d8_, d6_) ─────────────────────────────┐
         └──► starts_ ──► x5_ (PROP) ──► end_ (DUAL) ───────────┼──► readouts (wgt_readout.py, READ_*.md, REPORT.md)
                     │        └──► plan for baselines              │      ──► notes branch: EXPERIMENTS.md result entry
                     ├──► x5_<RULE><rep>_<case> ──► end (DUAL) ───┤
                     └──► x5_WGTnoord_, x5_OPT_ ──► end_ ─────────┘
```

Run folders live on the server under `~/runs/<RUN>`. A phase script writes an md5 manifest and a COPY list; the
folder is then copied to a local mirror and checked against the manifest. Rows and logs are never committed. Only
the readout and the result entry in `EXPERIMENTS.md` go to the notes branch.

---

## 8. Worlds and the resource model

The participants of a probing day come from `households.world(f, sim, first_hour, kind)`. `kind` defaults to
`households.WORLD` = `"battery"`, and `main_cases.probe_settings` can switch it (`+menus_world`, `+flat_world`).

| World | A cases | M cases | Status |
|---|---|---|---|
| `"battery"` | `Households` | `Microgrids` (battery world v2, `BATTERY_VERSION` = 2) | PROP's world (since D20, 2026-12-18; v2 since OF, 2026-12-19) |
| `"menus"` | `Households` | `Rooms` | 2026-12-06 to 2026-12-18; replays of those rows |
| `"flat"` | `Flat` | `Flat` | the first freeze's world; replays only |

Every world has the same interface, which `probe_day` uses:

| Method | Use |
|---|---|
| `rating()` | each meter's largest possible change (up, down); the questions use it |
| `menu(h)`, `offers_at(h)` | the participants' own offers for hour h (`k/SIZES` of the largest change, k = 1..4, none below `MIN_KW` = 0.01 kW) |
| `committed(u, offers)` | CNY committed by an order (the budgets use it) |
| `snap(u)` | a logged order snapped to the offers it was |
| `deliver(h, u)` | (dp, dq, delivery log): delivery on the actual load, quarter hour by quarter hour, with rebound; settled cost |

**A cases (`Households`).** `draw(f)` picks the participants from the case's own stream: `SHARE` = 40% of homes take
part. Of those, `BATTERY_SHARE` = 25% have a home battery (`BAT_KW` 3 kW, `BAT_KWH` 6 kWh, half full at the start;
`EXPORT_AUTH` = 1). The rest offer a deferrable load (`LOAD_KW` 2 kW, `LOAD_KWH` 2 kWh, at most `DEFER` = 25% of
current demand; `REBOUND` = 50% of a deviation returns within an hour). Offers respect each home's fuse. Each home
forecasts its demand from the same hour on its past days.

**M cases (`Microgrids`).** Each microgrid's battery carries its charge from the passive days through the probing
day. Its offers are the largest change it can hold in all four quarter hours under its own forecast. The menu is
cut the same way as the homes' menus (battery world v2: the microgrids' own menus). It delivers P only. Only one
probing day per passive history is allowed (`probe_cert.battery_days` refuses more).

**Money.** Flat prices from `probe.ProbeSettings`: `price_up` 1.2 CNY/kWh (more consumption), `price_down`
4.0 CNY/kWh (less consumption). *Committed* CNY (the accepted offers' price) drives the budgets. *Settled* CNY
(paid as delivered) is the reported spend and the basis of the baselines' plans.

**Budget** (`main_cases.probe_settings(budget)` from `--budget 12,2000,30000,20000`): at most 12 homes per order
(`node_probe2.HOMES`, `probe_order_exact.HOMES`), 2000 CNY per hour and 30000 CNY per day
(`node_probe2.CAPS`), and 20000 CNY per decided question, which sets `psi` = 20000 / m CNY per H unit
(`node_probe.PS`).

**Power cap.** `probe_cert.order_cap(data, f)`: an hour's orders move at most `AGG_SHARE` = 25% of the customers'
mean demand. For M cases the demand is the microgrids' consumption before PV and battery, over the passive hours
only (`CAP_VERSION` = 2; version 1 also counted the probing day's own demand).

**Network limits.** `probe_order_exact.menu` drops any offer that would push a tree's voltages out of the band
(`ProbeSettings.band` = 0.96-1.035 pu), overload the transformer or break the budget. Offers are dropped, never
resized. `probe.RB_MAX` = 0.1 pu caps the r + x tan φ that an order's predicted effect may use.

All of this is recorded in every day row (`splits["1"]["switches"]["world"]` and `["cap"]`). `of_check.py` and
`participants_check.py` check the rows against it (section 12.3).

---

## 9. Baselines and where each lives

| Name | What it is | Where | How it runs |
|---|---|---|---|
| builders | each of the nine builder trees alone (rnj, nj, rg, volt, volt_m, resid, rrows, upgma, ward) | `ptid/method/builders.py` | inside `main_cases.one` (x + 0 rows) |
| RG-t, RNJ-t | `builders.rg` / `rnj` with a tolerance | `builders.py`; `diagnostics/builder_tol.py` | passive x + 0 |
| Park, Flynn | published passive methods | `ptid/runs/passive_baselines.py` (`run_baseline`), `ptid/runs/flynn.py`; `diagnostics/passive_tol.py`, `flynn_check.py` | passive x + 0 |
| SB, SB-P2 | arm S without the wide-node MIQP; SB under the P2 price | `main_cases.arm_settings` | `main_cases.py run --arms SB` |
| NOORD | the same day with no order (`cap_day` 0): passive data in the probing hours | `diagnostics/noord_starts.py`, `noord_check.py` | `day_replay.py` on NOORD's copy of the starts |
| OPT | arm W2 (the node price charged at generation, the reference before WG) for the starts, the day and DUAL's loop | arm `W2` | `day_replay.py` on W2's starts, then `leader_fixed.py --dual --loop-arm W2` |
| RAND-H | random participants in PROP's order hours, spending PROP's settled CNY per hour (5 repetitions) | `probe_cert.fill_order` (fill "repair"), `BASELINE_MODES` | `day_replay.py --baseline RAND-H:PLAN:REP` |
| RAND-F | as RAND-H in as many hours drawn at random (2 repetitions) | `probe_cert.fill_order`, `day_replay.plan_f` | `--baseline RAND-F:PLAN:REP` |
| EXC | the most total kW change, then the most CNY, within the plan (1 repetition) | `probe_cert.exc_order` | `--baseline EXC:PLAN:1` |
| UW, FQ | ablations: every rival weight 1 (`STAKES=0`); questions frozen at hour 0 (`FREEZE_QUESTIONS=1`) | `probe_cert` switches | `NAME=VALUE` on `day_replay.py` |
| W0T, W0NT, WGBT | PROP's ablations: W0, W0N, WGB with WGT's limits | `main_cases.arm_settings` | `--arms` / `cases:...:ARM` |

`PLAN` for the probing baselines is PROP's own x5 file for the same cases. Each baseline day reads PROP's hours and
settled CNY per hour (`day_replay.plans_of`, `plan_of`), so the spend is matched. `baseline_ratio.py` checks the
match (r_S on settled, r_C on committed CNY, gate 0.95). Every baseline day then goes through the same DUAL day
end as PROP. `day_replay.BASELINES` = `{"RAND-H": 5, "RAND-F": 2, "EXC": 1}` sets the registered repetitions.

---

## 10. Glossary

**Arms of Algorithm 1** (all in `main_cases.arm_settings`; each is a `dataclasses.replace` of an earlier one):

```
D (anchored, 2026-11) ─► S (revised loop: select_loop, 3 votes, 8 passes) ─► X240 (node_seconds 240; freeze-20261204)
  ─► XD (decided_step off; freeze-20261213) ─► VA (root_swap, end_prune off) ─► VAL (prev_root_swap, prev_prune off)
  ─► VAL0 (prev_margin off: the day end's rule B, margin 0) ─► VLP (loop_polish on, end_polish off)
  ─► VLPE = W1 (reselect_every on) ─► W2 (node_price_from 3) ─► WG (select_price "gen") ─► WGT = PROP
```

| Term | Meaning |
|---|---|
| **PROP** | the proposed method. The Algorithm 1 arm is `WGT`; rows keep the label WGT. Ablations are named "PROP − x" |
| **WGT** | WG with `node_seconds` = 3600 and `first_seconds` = 3600 (Gurobi limits of the node MIQPs and the first tree) |
| **WG** | W2 with `select_price="gen"`: no node price in line generation; a newly selected line pays 0.5 ln(2^c − c − 2) in the re-selection, c = the parent's width when it was generated |
| **W2**, **OPT** | VLPE with the node price charged at generation for nodes of 3 or more children; the reference before WG. As a probing comparison it is called OPT |
| **W0**, **W1** | VLPE with no node price (`node_gamma` 0); W1 = VLPE |
| **WS** | W2 with c = the width in the pass-start tree (development arm) |
| **WGB**, **W0N** | ablations: WG without the wide-node MIQP and end steps; W0 without the re-selection |
| **W0T, W0NT, WGBT** | W0, W0N, WGB with WGT's two limits (PROP's ablations) |
| **VAL0** | the fourth-freeze candidate (never tagged). In PROP's runs it is only the `--arm` of the probing day, i.e. `node_probe2.ST` for the in-day Algorithm 1 and `day_end`; DUAL replaces its day end |
| **VAS**, **VA**, **VLP**, **VLPE** | intermediate arms of phases O-R (simplifications of XD) |
| **X240**, **XD**, **S**, **SB** | earlier references (section 9 for SB) |
| **D** | three meanings: main_cases arm `D` (the anchored 2026-11 method); leader_fixed's `--arms D` (the DUAL form: every-pass re-selection and both starts); and in older notes, VLPE |
| **DUAL** | the day end: T_N^0 (first tree on all data) and T_L^0 (the day's leader), both refined by the WG loop with WGT limits; the lower H wins, a tie keeps T_N |
| **D3** | the probing day's overrides `START_CLIMB=0,SWITCH_CLIMB=0`: questions from the start tree and the leader as they are |
| **NOORD**, **RAND-H**, **RAND-F**, **EXC**, **UW**, **FQ** | probing controls and baselines (section 9) |
| **HG-W** | half-gap weights: w_R = 2 p_R, p_R = 1 / (1 + e^(g_R/2)) |
| **κ (kappa)** | a question's realised share of its predicted evidence (`kappa_of`), in [0.25, 1]; it shrinks the rival as the order sees it |
| **m** | the decision margin 4.6 ≈ ln 100 in H units: leader changes, question closure, certificates (`node_study.M`, `identify.Settings.m`) |
| **H** | the half-BIC score: RSS / (2 σ̂²) + β k(F). The code scores in `crit` = 2H/N |
| **P2** | the line price β = ½ ln[N (1 + (N − 1) η_s)] (`PTID_PENALTY=p2`); η_s is the ratio of the weakest to the strongest direction of the (P, Q) information (`model.information_ratio`) |
| **p_s** | parameters per line in the price; 2 by default (`PTID_P_S`) |
| **line, cabinet line** | a line is a meter group fed by one cable; a cabinet line holds at least two lines of the tree |
| **question / rival** | a one-edit change of the leader (meter moved, line removed, resized, added, a new line at a wide node, the load's place, or an attached undecided line) |
| **leader** | the tree that plans the orders; `"T"` in the hourly log after each rebuild |
| **start** | the 5 + 0 tree a probing day begins from |
| **x + 0**, **x + 1** | x passive days only; x passive days then one probing day |
| **A set, M set, twins** | A: homes as participants; M: microgrids at the PCC nodes. An M case is the twin of an A case (same network, customers, days, noise) |
| **L8** | the eight layouts A1, A2s2, A2p, N0, M1, M2s, M2p, M0 |
| **MAST accuracy** | 1 − D/n, D the fewest meters to delete so that the found and true trees agree (root-preserving). The first column of every table |
| **committed, settled** | CNY of the accepted offers (budgets); CNY paid as delivered (reported spend, baseline plans) |
| **plan** | PROP's day rows that fix a baseline's hours and CNY |
| **OF, CAP** | the 2026-12-19 revisions: battery world v2 (microgrids' own menus) and cap version 2 (M cap from passive hours) |
| **G0, G1, G2** | P1.3's gates: G0 inputs, settings and strict tests; G2 the noise and replay gate; G1 the end-of-run checks |
| **must / info step** | a phase-script step that stops its chain on failure, or one that only records |

---

## 11. Environment variables and switches

### 11.1 Environment

| Variable | Read by | Value in PROP runs | Notes |
|---|---|---|---|
| `PTID_PENALTY` | `model.PENALTY` (once per process) | `p2` | **the default is `orig`**; `preflight.check_env` fails unless p2 |
| `PTID_ETA_HOURS` | `model.ETA_HOURS` | unset for x + 0; `120` (24 x 5 passive days) for starts, days and DUAL | η from the first hours only |
| `PTID_P_S` | `model.P_S` | unset (2) | `0` restores the measured rule; `main_cases --p-s` sets it |
| `PTID_OUTPUTS` | `ptid/cases/paths.OUTPUTS` | unset | where `edp_profiles.npz` and other outputs live |
| `PTID_P0_STRICT` | several tests | `1` in the strict suite | a test that needs a git commit or the preflight fails instead of skipping |
| `PYTHONPATH` | Python | `topology_study` (`.` when run from it) | needed for `import ptid` |
| `OMP_NUM_THREADS`, `MKL_NUM_THREADS`, `OPENBLAS_NUM_THREADS` | numpy | `1` | the scripts parallelise by process |
| `PYTHONIOENCODING` | Python | `utf-8` | logs contain non-ASCII |
| `STANDALONE_DATA`, `STANDALONE_RESULTS` | `standalone/` only | | |

A phase script's launch line unsets every variable the script itself reads (`DRYRUN`, `SCHEDTEST`, `PREONLY`,
...), so nothing leaks in from an earlier launch. The script exports `PTID_PENALTY=p2` and the thread variables
itself, and puts `PTID_ETA_HOURS=120` in front of each step that needs it.

### 11.2 Command-line flags

| Tool | Flags you will use |
|---|---|
| `ptid/runs/main_cases.py run` | `--loads edp --pool dev --layouts L --per-seed 2 --seeds S --days X --limits mid --budget 12,2000,30000,20000 --arms WGT --out F --workers W [--names N] [--p-s 2]` |
| `diagnostics/day_replay.py` | `ROWS OUT WORKERS [K [FEEDERS\|all [NAME=VALUE,...]]] [--days D] [--arm ARM] [--baseline RULE:PLAN:REP [--basis settled\|committed] [--fill repair\|largest]] [--random PLAN:REP]`; `starts ROWS OUT WORKERS ...` |
| `diagnostics/leader_fixed.py` | `OUT.json ROWS... --dual --arms D --loop-arm WG --dual-limits WGT --certs --whole-tree --audit --workers W [--only FEEDERS]` |
| `diagnostics/preflight.py` | `settings --step x0\|start\|day\|end\|transfer --passive-days X --kind proposed\|noord\|rand-h\|rand-f\|exc\|fq\|uw\|psi --start-arm WGT [--arms WG,WGT] [--overrides START_CLIMB=0,SWITCH_CLIMB=0] [--seeds S \| --input ROWS] [--commit SHA]`; `rows FILES --step ... --passive-days X --expect N --kind K --start-arm WGT --day-arm VAL0 [--end END.json --loop-arm WG --dual-limits WGT] [--commit SHA] [--v1-noord-reuse]` |
| `diagnostics/wgt_readout.py` | `--ref d8=F d6=F starts=F end=J --new ... [--json OUT]` (both required) |

### 11.3 Probing-day switches (`NAME=VALUE` on `day_replay.py`)

`day_replay.settings_of` sets each `NAME=VALUE` on `ptid.runs.probe_cert` (or on `ptid.method.probe` for
`probe.NAME=VALUE`), cast to the default's type. A `+SWITCH` adds a `main_cases` probing switch
(`+flat_world`, `+menus_world`, `+share20`, `+share60`, `+price05`, `+price2`: labelled sensitivities, never PROP).

| Switch (`probe_cert`) | Method value | Meaning |
|---|---|---|
| `START_CLIMB`, `SWITCH_CLIMB` | True in the module, **0 on every PROP day (D3)** | climb before building the questions |
| `LEAD_MARGIN`, `SWITCH_MARGIN` | m | leader change; question rebuild |
| `STEADY` | True | rebuild only when the leader beats the questions' tree by `SWITCH_MARGIN` |
| `STAKES` | True | HG-W weights (0 = UW) |
| `FREEZE_QUESTIONS` | False | 1 = FQ |
| `ATTACH`, `NEW_LINES`, `ADDITIONS`, `END_CLIMB` | True | question types; the in-day end's climb |
| `KAPPA_MIN`, `ORDER_GAP`, `ORDER_SECONDS` | 0.25, 0.01, 20 | feedback floor; the order MIQP's stop |
| `CAP_VERSION`, `AGG_SHARE` | 2, 0.25 | power cap |
| `RANDOM` | None | set by `--baseline` / `--random` only |
| `AIM_LOG` | True | log only |

`preflight.py settings --step day` accepts only D3 plus the kind's own override (`fq`: `FREEZE_QUESTIONS=1`,
`uw`: `STAKES=0`). Any other override fails the preflight.

---

## 12. How experiments run: phase scripts, per-job runners and checks

Every experiment follows the same discipline:

1. A plan is registered in `EXPERIMENTS.md` (notes branch) before any row: the question, the arms, the cases, the
   code commit, the inputs (with md5) and the decision rule.
2. A runner (a phase script or a per-job runner) runs on the study server from a **new detached checkout** of the
   registered commit, into a **new run folder**. It refuses an existing folder.
3. Gates run before any row: the environment, input checksums, the strict test list and `preflight.py settings`.
4. Each step's output is checked as soon as it is written (`preflight.py rows`, `participants_check.py`, ...).
5. A final chain merges, checks and reads out. The run ends with one line that says whether it is clean.
6. The folder is copied to a local mirror and verified (md5 or SHA256). The result is written into
   `EXPERIMENTS.md`.

Two runner patterns exist. Use the per-job pattern for new work: it is simpler to resume and to audit.

### 12.1 The phase-script pattern (`phase*.sh`, up to P1.2M)

Examples on the notes branch: `WGT/phaseWGT96.sh` (PROP's 96 starts and x + 0 rows), `P1/phaseP1M.sh` (P1.2M),
`P1/phaseP1R.sh`, `OF/phaseOFC.sh`, `P0/phaseP0.sh`. One bash file does everything:

- **Header = registration.** What is run and why, the code commit (full sha on the launch line), the inputs
  with their md5 (`inp NAME MD5 SOURCE`), the expected time in job-hours, the exact launch line, the logs.
- **Launch line.** `unset` every variable the script reads, refuse an existing run folder, copy the script into
  it, `nohup bash`. `SETUP=1` makes the new checkout (`git worktree add --detach`, links to `data/` and
  `outputs/`, PV CSVs copied, `standalone/setup_data.py`) and copies the inputs read-only.
- **Modes.** `DRYRUN=1` prints every step and the queue and writes nothing. `PREONLY=1` runs the preflight
  for real and stops. `SCHEDTEST=1` tests the scheduler with stand-in items in a temporary folder and ends with
  `SCHEDULER TEST PASSED`. `CHAINS="..."` runs a subset of items (only in a new run folder).
- **`step NAME SLOTS must|info 'COMMAND' ['CHECK'] ['OUTPUTS']`.** Takes `SLOTS` CPU slots, runs the
  command into `logs/NAME.log`, flags any `Traceback`, runs `CHECK` only if the command exited 0 and appends
  the check's output to the log, prints the md5 of each output, and ends with `end <UTC> [NAME] exit RC (mode)`.
  A failed `must` step stops its chain; an `info` step never does.
- **Slots and load.** `take N` / `give N` hold a `flock` gate: our slots stay within `SLOTS`, and the CPU-using
  Python processes on the machine (`busy`) plus N stay within `BOX` (62). The gate is held `HOLD` seconds after a
  start so the load can show.
- **Queue and lanes.** Items (for example `prop_M2p_8384`) form a queue in priority order. `LANES` lanes each
  claim the next item whose dependency marker exists (`claim_next`, with `mkdir` as the lock; `dep_of`) and run it as
  a chain with its own log `chain_<item>.log`, which ends `exit 0`, `exit 1` or `stopped`.
- **Preflight block.** `g_env` (Gurobi `(13, 0, 0)`, the `Topo311` env, the data paths), `g_inputs` (md5
  and row counts), `g_tests` (the strict pytest list, `PTID_P0_STRICT=1`, no skip allowed), then
  `preflight.py settings` for every step kind and `preflight.py rows` on the inputs. It must print
  `PREFLIGHT PASSED`, or nothing runs.
- **An item** (PROP's, for example): `pset` (settings) → `day_replay.py` day → `participants_check.py` →
  `preflight.py rows` → `pset end` → `leader_fixed.py --dual` → `preflight.py rows --end` →
  `wrong_cert_check.py`.
- **Final chain.** Merge per-item files, `rows --end` on the merged files, `of_check.py` (info),
  `baseline_ratio.py` (info), the readout `READ_<RUN>.md`, `md5_<RUN>.txt` and `COPY_<RUN>.txt`.
- **Pause and end.** `touch <run>/.stop_<run>` stops each lane before its next slot-taking step. The last line of
  the main log is `<RUN> ended <UTC>: every chain exit 0; ...` or `... NOT CLEAN: <chains>; ...`. A stopped or
  failed item is rerun only in a new run folder.

### 12.2 The per-job pattern (P1.3; branch `origin/codex/p13-stage1-20261221`)

P1.3 compared PROP with RAND-H (5 repetitions), RAND-F (2) and EXC (1) on all 96 development cases at 5 + 1. Its
runners are Python, not bash, and keep **one folder per job**. They live in
`topology_study/experiments/node_miqp/P1/` on that branch:

| File | Role |
|---|---|
| `stage1/stage1.py` | seed 81: 16 cases, 128 jobs (15 reused from earlier runs). Modes `schedtest`, `gates`, `run`, `all`; `--out`, `--slots` (default 56) |
| `stage1/launch.sh`, `finish.sh` | `launch.sh gates\|run\|all [RUN]` activates `Topo311`, verifies `scripts.sha256` and calls `stage1.py`. `finish.sh RUN INSTANCE` runs once after the gates: it checks that it is on the expected host, runs `launch.sh run`, writes `exit.status`, archives the run (`.tar.gz` with its SHA256), waits 20 minutes for collection, and shuts the host down only if `ARM_IDLE_STOP` is present and `HOLD` is not |
| `stage1/noise_gate.py` | G2: replays logged orders through the production simulator and checks the readings' streams, gains, exogenous series and initial states (it does not re-solve orders) |
| `stage1/audit_days.py` | design and money-trail audit of every day (`--reused` before any new day; `--of-json` with `of_check.py --json`) |
| `stage1/readout.py` | `REPORT.md` / `REPORT.json` from the final DUAL trees |
| `stage2/stage2.py`, `audit2.py`, `readout2.py`, `launch2.sh`, `finish2.sh` | seeds 82-86: 80 cases, 640 jobs; reads seed 81's run read-only and pools all 96 cases in the report |
| `stage1/Collect-Stage1.ps1`, `stage2/Collect-Stage2.ps1` | local (Windows) collectors: fetch the run's archive and verify SHA256; they never start or stop the server |
| `stage2/Watch-Stage2.ps1` | local monitor of the collector: `STATUS.md`, `alerts.log`, desktop notifications; `-SelfTest`; no chat, no LLM |

All policy code stays at `fbe496d`; the runners only call its tools (`day_replay.py`, `leader_fixed.py`,
`preflight.py`, `participants_check.py`, `wrong_cert_check.py`, `baseline_ratio.py`, `of_check.py`).

**Run-folder layout** (`~/runs/P13S81`, `~/runs/P13S82to86` on the server):

```
<run>/
├── inputs.json            md5 of every input that was read
├── plan.jsonl             PROP's own day rows for the cases (the baselines' plans)
├── prop_end.json          PROP's DUAL records for the same cases
├── tests.log, G2.log, settings_*.log, plan.log, starts.log, reused.log
├── gates.json             {pin, plan, inputs, g2, tests}: hashes of what the gates saw
├── launch.json            {pin, slots, jobs, reuse}: written once; a second launch is refused
├── jobs/<RULE><rep>_<case>/          e.g. jobs/RAND-H3_M2p_1_s81/
│   ├── day.jsonl          one baseline day row (day_replay --baseline RULE:plan.jsonl:REP)
│   ├── end.json           its DUAL record (leader_fixed --dual)
│   ├── done.json          {job, day sha256, dual sha256, commit}: written last
│   └── day.log, day_check.log, parts.log, dual.log, dual_check.log, wrong.log   (reuse.log for reused days)
├── ratio.log, of.log, of.json, audit.log, readout.log
├── REPORT.md, REPORT.json (stage 2 also STAGE2.md, STAGE2.json)
├── SHA256SUMS             every file's hash, written at the very end of a clean run
└── exit.status            written by finish.sh, also after a failure (the run is archived either way)
```

**How a run goes.** `gates` runs the scheduler self-test and copies and verifies the inputs (`inputs`). It
checks the starts and the plan with `preflight.py rows`, the settings of every kind with `preflight.py settings`,
and the reused days. Then it runs the strict tests (G0: the last line must be `740 passed`, nothing skipped) and
G2, and writes `gates.json`. `run` checks that `gates.json` still matches, writes `launch.json` and schedules the
jobs. `schedule(queue, slots, fn)` is a thread pool that fails closed: after the first failure it lets the running
jobs finish and starts no new one, and it never retries a partial job. A `PAUSE` file stops new jobs. Each
`worker` writes `done.json` only after every per-job check passed. `final` verifies every `done.json` against
the files' hashes, then runs `baseline_ratio.py`, `of_check.py`, the audit and the readout (G1), writes
`SHA256SUMS` and prints `G1 PASSED`.

**Why this pattern.** One folder per job makes a job's state obvious: `done.json` exists or not. It also lets a
finished job be checked alone and keeps the reused days next to the new ones. The hashes chain inputs → gates →
jobs → report.

### 12.3 The checks

| Check | Command | Passes with |
|---|---|---|
| settings before a step | `preflight.py settings --step S --passive-days 5 --kind K --start-arm WGT ...` | `PREFLIGHT PASSED settings step=... penalty=p2 eta_hours=120 world=battery v2 cap v2 kind=...` |
| rows after a step | `preflight.py rows FILE --step day --passive-days 5 --expect N --kind K --start-arm WGT --day-arm VAL0` | `PREFLIGHT PASSED rows ...` |
| rows after DUAL | the same with `--end END.json --loop-arm WG --dual-limits WGT` | `PREFLIGHT PASSED rows ... end=... loop=WG dual_limits=WGT` |
| noise defined at short data | `preflight.py noise --hours 72 (--names N,... \| --rows ROWS) [--build]` | `PREFLIGHT PASSED noise ...` (names the cases whose noise estimate would be undefined) |
| participants | `participants_check.py X5 --expect N [--no-orders]` | `PARTICIPANTS CHECK PASSED` |
| offers and delivery | `of_check.py X5... --expect N [--plan PLAN] [--json OUT]` | `OF CHECK PASSED` |
| matched spend | `baseline_ratio.py PLAN DAYS... --reps registered [--gate 0.95]` | `BASELINE CHECK PASSED` |
| certificates | `wrong_cert_check.py X5 --workers W` | `0 Algorithm 1 rows, N probing rows` and no `skipped:` line |
| NOORD | `noord_check.py ... [--live]` | `NOORD CHECK PASSED` |

`preflight.py` fails by printing `PREFLIGHT FAILED: <why>` and exiting 1. Among other things it checks: `PTID_PENALTY=p2`
and η; seeds at most 92 and no EDP hold-out feeder; the arms as registered; the probing day's module defaults; the
overrides (D3 and the kind's own); the world and its versions (battery 2, cap 2); the Gurobi version; and the
commit recorded in each row (`--commit`).

### 12.4 Deterministic mode

Gurobi stops on time limits, so two runs of the same case can differ when a solve is stopped. Comparisons that
must be exact use work limits instead of time limits. The standalone's `check_equivalence.py` has this built in:
`by_work(work)` replaces the time limits by Gurobi's `WorkLimit` (`AM_WORK` = 20 for check 8, `E2E_WORK` = 10 for
check 9), and `freeze(prefixes)` fixes the clock that the code reads. Gate checks for the study's own runs used the
same form ("work limit 10, frozen clock"). Read every difference that rests on a stopped solve as solver noise
until a deterministic rerun shows otherwise (the readouts' solver check).

---

## 13. How to run things

### 13.1 Environment

| Where | Conda env | Python | Notes |
|---|---|---|---|
| development PC | `Topo310` | 3.10 | run Python through `conda run -n Topo310 ...` or an activated shell |
| study server | `Topo311` | 3.11 | the phase scripts and P1.3 runners check for it |

- **Gurobi**: `gurobipy` **13.0.0** exactly, with a licence that allows models of the study's size. The preflight
  checks the version (`(13, 0, 0)`). Do not upgrade it: rows record the solver's results, and a new version
  changes stopped solves.
- **Data** (at the repository root, next to `topology_study/`):
  - `data/nonsynthetic_eu_lv_20261123/`: the EDP data set. `python -m ptid.cases.edp` builds
    `outputs/topology_study/edp_profiles.npz` (the dev and test pools) from it.
  - `data_external/pvgis_oviedo_2019/*.csv`: PV profiles for the M cases.
  - `standalone/setup_data.py` copies both into `standalone/data` (or `--from DIR`).
- **A new checkout** (for a run pinned to a commit):

  ```
  git -C <main checkout> worktree add --detach <new checkout> <full sha>
  ln -s <main checkout>/data <new checkout>/data
  ln -s <main checkout>/outputs <new checkout>/outputs
  mkdir -p <new checkout>/data_external/pvgis_oviedo_2019
  cp <main checkout>/data_external/pvgis_oviedo_2019/*.csv <new checkout>/data_external/pvgis_oviedo_2019/
  cd <new checkout>/topology_study/standalone && python setup_data.py
  ```

- **Every command** runs from `topology_study/` with:

  ```
  export PYTHONPATH=$PWD PTID_PENALTY=p2 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONIOENCODING=utf-8
  ```

  and `PTID_ETA_HOURS=120` in front of every start, day or DUAL command (not for x + 0 and not for pytest).

### 13.2 A quick check on one case (seed 81 first)

Test any change on development seed 81 alone before any multi-seed run. Use one or two cases on a PC:

```
# x + 0 on one layout and draw (8 passive days)
python -B ptid/runs/main_cases.py run --loads edp --layouts M2p --per-seed 1 --seeds 81 --limits mid \
    --budget 12,2000,30000,20000 --days 8 --arms WGT --out tmp/d8.jsonl --workers 1

# the 5 + 0 start, then the probing day, then DUAL
PTID_ETA_HOURS=120 python -B experiments/node_miqp/diagnostics/day_replay.py starts \
    cases:dev:M2p:81:1:WGT tmp/starts.jsonl 1 1 all --days 6
PTID_ETA_HOURS=120 python -B experiments/node_miqp/diagnostics/day_replay.py tmp/starts.jsonl tmp/x5.jsonl 1 1 all \
    START_CLIMB=0,SWITCH_CLIMB=0 --arm VAL0
PTID_ETA_HOURS=120 python -B experiments/node_miqp/diagnostics/leader_fixed.py tmp/end.json tmp/x5.jsonl \
    --dual --arms D --loop-arm WG --dual-limits WGT --certs --whole-tree --audit --workers 1

# check and read
python -B experiments/node_miqp/diagnostics/participants_check.py tmp/x5.jsonl --expect 1
python -B experiments/node_miqp/diagnostics/wgt_readout.py --ref d8=REF_d8.jsonl starts=REF_starts.jsonl end=REF_end.json \
    --new d8=tmp/d8.jsonl starts=tmp/starts.jsonl end=tmp/end.json
```

`wgt_readout.py` compares two sets of rows, so `--ref` is required: give it stored rows of the arm you compare
against (its column is always headed "WG", the other "WGT", whatever arms the files hold). These commands are put
together from the tools' own usage texts; this guide did not run them.

With WGT's 3600 s limits a wide case can take hours. To smoke-test the plumbing, use an arm with short limits
(for example `WG`) and say so in any note. Never report such rows as PROP.

### 13.3 A baseline day

```
PTID_ETA_HOURS=120 python -B experiments/node_miqp/diagnostics/day_replay.py tmp/starts.jsonl tmp/x5_RAND-H1.jsonl 1 1 \
    <feeder name> START_CLIMB=0,SWITCH_CLIMB=0 --arm VAL0 --baseline RAND-H:tmp/x5.jsonl:1
python -B experiments/node_miqp/diagnostics/baseline_ratio.py tmp/x5.jsonl tmp/x5_RAND-H1.jsonl --reps 1
```

The plan file (`tmp/x5.jsonl` here) must hold PROP's day of the same start, budget and world. `day_replay.py`
refuses a case without one, and a plan that is itself a baseline or NOORD day.

### 13.4 On the server

The study server is described in `CLOUD_SERVER.md`, which is kept outside this repository: how to start it, sign in
and copy files. Its rules for code:

- one session coordinates the server; requests go through its status board before a launch;
- run in the background with `nohup`, in a new run folder;
- stop a run only by its process IDs (never `pkill`: other runs share the machine);
- keep `gurobipy` at 13.0.0; never move the main checkout; each pinned run gets its own detached checkout.

---

## 14. Tests

`ptid/tests/` holds 52 pytest files. Run them from `topology_study/` with `PYTHONPATH=.` and `PTID_PENALTY=p2`, and
with `PTID_ETA_HOURS` **unset**.

**The strict list** (the gate before every run since P0; 32 files, **740 tests at `fbe496d`**, about 7 minutes):

```
PTID_P0_STRICT=1 python -B -m pytest -q -p no:cacheprovider -rs \
  ptid/tests/test_{ablation_arms,attached_questions,battery_world,builder_tol,case_length,edp_wg,half_gap_weights,households,leader_fixed,mg_cases,no_crossing_trees,of_check,of_cleanup,of_offers,order_cap,p0_baselines,p0_dual_short,p0_e2_arms,p0_integration,p0_preflight,passive_tol,phase_r,power_factor,probe_order,question_weights,random_probing,run_safety,w_node_price,wgs_select_price,wgt,xd_simplify_arms,xsf_arm}.py
```

The last line must read `740 passed` with no `skipped`, `failed`, `error`, `deselected`, `xfail` or `xpass`.
`PTID_P0_STRICT=1` turns a skip into a failure. Some tests load an older commit of a module from git (for example
`test_of_cleanup.py` and `test_of_offers.py` compare against a reference commit), so the checkout needs the full
history and the data.

| Group | Files | What they guard |
|---|---|---|
| arms | `test_wgt`, `test_wgs_select_price`, `test_w_node_price`, `test_ablation_arms`, `test_xd_simplify_arms`, `test_xsf_arm` | each arm's settings and its difference from its parent |
| Algorithm 2 | `test_attached_questions`, `test_half_gap_weights`, `test_question_weights`, `test_probe_order`, `test_order_cap`, `test_no_crossing_trees` | questions, weights, order, cap, no crossing trees |
| worlds | `test_households`, `test_battery_world`, `test_of_offers`, `test_of_cleanup`, `test_of_check`, `test_mg_cases`, `test_power_factor` | offers, delivery, money, the M cases |
| baselines and protocol | `test_p0_*`, `test_random_probing`, `test_builder_tol`, `test_passive_tol`, `test_edp_wg`, `test_run_safety`, `test_case_length` | the baselines, the preflight, DUAL on short data, refusals (seeds, hold-out) |
| day end | `test_leader_fixed`, `test_phase_r` | DUAL and the day-end rules |

The other 20 files (`test_mast`, `test_node_study`, `test_p2_penalty`, `test_solve_log`, `test_unmetered_load`,
`test_wide_search`, ...) test earlier phases or single parts. They are not part of the gate, and this guide did
not run them.
`python -m ptid.tests.test_method` (a script, not pytest) checks the set logic against brute force and the MIQPs
against enumeration (`--data` adds the development cases).

Add a test for every new arm, switch or check, and add the file to the strict list in the next registered runner.

---

## 15. Pitfalls

1. **`PTID_PENALTY` defaults to `orig`.** Without `PTID_PENALTY=p2` every price is different. The value is read
   once per process. `preflight.py` catches it; a bare `python` call does not.
2. **`PTID_ETA_HOURS`**: unset for x + 0, `120` for 5 + 0 / 5 + 1 / DUAL, unset for pytest.
3. **CRLF vs LF.** The repository mixes line endings (`core.autocrlf` false, no `.gitattributes` under
   `topology_study/`). About 140 files are CRLF, including `ptid/method/search.py`, `ptid/runs/node_study.py`,
   `node_probe.py`, `node_roots.py`, `ptid/cases/edp.py`, `diagnostics/leader_fixed.py`, `battery_replay.py`,
   `experiments/run.py` and `standalone/CORRESPONDENCE.md`. Git Bash's `sed -i` silently turns a CRLF file into
   LF and the diff then touches every line. Edit with a tool that keeps the endings (Python with `newline=""`),
   and check `git diff --numstat` before a commit. Shell scripts that run on the server must be LF.
4. **Data are not in git.** `data/`, `outputs/` and `data_external/` sit at the repository root. A new worktree
   needs the links, the PV CSVs and `standalone/setup_data.py` (section 13.1). The preflight's `g_env` fails
   without them.
5. **`feeder` is a dict in x + 0 rows and a string in start and day rows.** Readers that handle both use
   `row["feeder"]["name"]` or the string.
6. **Day rows say VAL0 but are PROP.** `refit_arm` is `VAL0` (`--arm VAL0`) and `start_arm` is `WGT`. VAL0 is
   read only by the in-day `day_end`; no hour reads it. The reported 5 + 1 tree is DUAL's `trees["D"]`, not the day
   row's tree.
7. **Stale copies.** The code line's `experiments/node_miqp/*.md` and the notes branch's `ptid/` are frozen
   copies. `README.md`, `METHOD.md` and `PROPOSED_METHOD.md` describe VAL0 or older.
8. **History modules are imported.** `node_probe2` imports from `node_ladder`, `node_confirm` and
   `node_roots_e2e`; `identify` hands old arms to `anchored`; replays of old rows need old switches. Do not
   delete them. `experiments/run.py` dispatches only the oldest studies.
9. **Solver noise.** Time limits make stopped solves depend on machine load. A difference that rests on a stopped
   solve is not a method effect until a deterministic rerun (section 12.4) shows it. Every readout carries the
   solver check.
10. **Reserved data.** Seeds 93-94 and the EDP hold-out feeders are for a confirmation that is not registered yet.
    The tools refuse them (`MAX_SEED` = 92, `EDP_HOLDOUT`); do not work around the refusal.
11. **One probing day per M passive history.** `probe_cert.battery_days` refuses a second day of an M case in
    the battery world.
12. **Old rows.** Rows made before OF (2026-12-19) may use switches that were removed then. `main_cases.probe_settings`
    refuses the `devices`, `stakes_weights` and `context_weights` switches, and `probe_cert` no longer has `KAPPA`.
    Replay such rows at `71769df` or earlier.
13. **Crossing trees** are not networks. `probe_day` refuses a crossing start tree (`ValueError`), and no
    rule may use one as a start, leader or rival.
14. **Partial clones.** History-wide searches (`git log -S ...`) fetch every blob and can hang. Search a
    checkout's files instead, or name the commit.
15. **Shared server.** Never `pkill`; stop your own processes by PID. Keep the thread variables at 1.

---

## 16. Recorded results: where to read them

All on the notes branch (`topology_study/experiments/node_miqp/`):

| File | What it holds |
|---|---|
| `EXPERIMENTS.md` | the single list of experiments. Section 1 terms, 2 method versions, 3 what is fixed for every experiment, 4 the experiments (registrations and results, dated), 5 open questions, 6 plan to the paper, 7 where things are |
| `INVENTORY.md` | one row per experiment of the paper plan (R0, P0-*, P1.1-P1.5, P2-P4) with its status |
| `PAPER_PLAN_2026-12-18.md` | the plan by contribution (E1-E7) and the arm and term glossary |
| `P1/READ_P1M.md`, `READ_P1M_supp.md` | the P1.2M readouts (PROP's M rows at battery 2, cap 2) |
| `P1/PLAN_P13.md` | the P1.3 plan |

**P1.3 RESULT** (notes `f1f361d0`; `EXPERIMENTS.md`, entry "P1.3 RESULT, stages 1 and 2"): 768 baseline days on
the 96 development cases, all gates passed. At matched spend, PROP's MAST accuracy on the M set is 99.60%, against
98.53% (RAND-H), 98.69% (EXC) and 98.78% (RAND-F). The paired differences are +0.82 to +1.06 points with intervals
above zero. On the A set no difference is shown. These are development seeds, not an independent confirmation.
Read the entry for the clustering, spend, solver and certificate checks.

---

## 17. The standalone copy and its Chinese guide

`standalone/` is PROP alone: the study's modules copied and folded by `make_topo.py` into `standalone/topo/`,
fixed to PROP's settings, with no import from `ptid/`. Entry points: `alg1.py` (Algorithm 1), `alg2.py`
(Algorithm 2 and DUAL), `run_case.py`, `run_all.py`. `check_equivalence.py` checks that the copy is the
study's code and behaves the same (checks 1-8 by default, `--quick`, `--hours N`, `--e2e STARTS`).
`FOLDS.md` and `CORRESPONDENCE.md` map the copy to the study's modules.

A detailed guide to the standalone, in Chinese, is on branch `origin/codex/prop-standalone-guide-20261221`
(`topology_study/prop_guide_zh/`). It is pinned to `fbe496d`. Build it from the repository root of a checkout
that has that commit:

```
python topology_study/prop_guide_zh/build.py
```

`build.py` reads the standalone's sources from git objects only (standard library and git; no project import,
no solver call) and writes a single offline page, `index.html`, next to it. The generated page is not version
controlled. `node topology_study/prop_guide_zh/check.cjs` tests the page if Node.js and Playwright are installed.

Read the standalone guide to see PROP's call chain and the hourly loop in one place. Read this guide to change
the method, run an experiment or trace a result back to its rows.
