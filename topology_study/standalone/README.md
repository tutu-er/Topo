# Topology identification with the node MIQP: standalone code

PROP, the proposed method: Algorithm 1 (identification) and Algorithm 2 (one probing day, ended by DUAL), with the
case studies and every component, in one directory that runs on its own. Nothing else in the repository is imported
(`check_equivalence.py` verifies it). In the study's code PROP is the arm `WGT` (`main_cases.arm_settings`); its
ablations are named "PROP - component". The earlier names (WG, W2, VAL0, X240 and so on) are history only.

| file | what it is |
| --- | --- |
| `algorithms.tex` | PROP's Algorithms 1 and 2 in paper form, with the components they call |
| `CORRESPONDENCE.md` | every line of both algorithms with the code statements that do it (built and checked by `correspondence.py`) |
| `UNMETERED_LOAD.md` | the unmetered load: the balance, the gate, the load as a leaf in the model, the pool, the node MIQP and the moves; its place certified in Algorithm 1 and asked in Algorithm 2; where each piece is in the code |
| `alg1.py` | Algorithm 1 written out line by line (tags `Alg. 1, line k`), with PROP's settings and the solver check |
| `alg2.py` | Algorithm 2: sets the probing day's inputs, runs the rung's start, the day and DUAL at its end |
| `cases.py` | the case studies: layouts A1, A2s2, A2p, N0 (homes) and M1, M2s, M2p, M0 (microgrid PCCs), seeds and draws; the accuracy measures |
| `run_case.py` | one case at one experiment point: x + 0 (8, 6 or 5 passive days), the 5 + 0 start, or the 5 + 1 rung against 6 + 0 |
| `run_all.py` | the case set at one point in parallel, with the pooled table |
| `check_equivalence.py` | eight checks that this is the study's code and method (below) |
| `alg2_smoke.py` | a short run of PROP's rung 2 + 1 (start, probing day, DUAL) on a 12-meter feeder, deterministic |
| `setup_data.py` | puts the two data sets into `data/` |
| `make_topo.py` | makes `topo/` from the study's `ptid/` |
| `FOLDS.md` | what `make_topo.py` fixed to PROP (generated) |
| `topo/` | the components: the study's `ptid` package, fixed to PROP and trimmed to what it runs (24 modules, about 5,100 of the study's 10,600 lines) |

## How `topo/` is made

The study's code tests many options; this directory runs one method. `make_topo.py` takes the study's code in three
steps:

1. Copy: imports renamed `ptid` to `topo`, data paths pointed to `data/` and `results/`.
2. Fold: PROP's values are written into the code: the probing day's options as the study runs PROP's day, the world
   and the line price, Algorithm 1's on/off settings, and the parameters that every call on PROP's path passes with
   one value (each call is checked). A branch they decide keeps only the side taken, a test they decide in part keeps
   the rest, a name is replaced by its value, and statements left after a return are dropped. `FOLDS.md` lists every
   fold.
3. Trim: keep the definitions that the drivers reach, directly or through other kept definitions, and nothing else.

Each kept statement is the study's text after the fold, comments included (a docstring may still describe an option
the fold removed). Every name a kept definition mentions is kept, in any branch that is left, so the code still holds
the unmetered-load branch that the main cases do not take. Not included: the earlier Algorithm 1 (labels and
anchors), the study's other arms and ablations (the greedy wide-node search, the root swap, prune, the decided step,
the pair searches), the price at line generation, the probing day's climbs, the random baselines and the study's
own day end (DUAL replaces it).

## Setup

Python 3.10 or 3.11 with `numpy`, `scipy` and `gurobipy==13.0.0`. Gurobi needs a licence (an academic licence
works); every solve uses one thread.

```
pip install -r requirements.txt
python setup_data.py          # copies the data from the repository, or: python setup_data.py --from DIR
python check_equivalence.py   # all eight checks; --quick: checks 1-5, about a minute
python alg2_smoke.py out.json # PROP's rung 2 + 1 on a 12-meter feeder
```

To remake `topo/` after a change in the study's code: `python make_topo.py` (with the repository's `ptid/` next to
this directory), then `python check_equivalence.py` and `python correspondence.py`.

Data in `data/` (not in Git):
- `edp_profiles.npz`: real customer load profiles. They come from the Non-Synthetic European LV Test System (EDP, Spain;
  Koirala et al., IJEPES 118 (2020) 105712; DOI 10.17632/685vgp64sm.1, CC BY 4.0). Only homes are kept, split by
  transformer into a development pool and a test pool.
- `pvgis_oviedo_2019/`: PVGIS hourly PV output for three roof orientations, used by the M cases.

`setup_data.py` checks every copied file's md5 against the study's (`datafp.EXPECTED`) and refuses other data unless
`--allow-other`; it writes `data/MANIFEST.json`. Every row records the data's fingerprint (`datafp.fingerprint()`:
a digest and whether the files are the study's). A missing CSV is always an error. Staged copies are checked before
replacing installed files. Setup always targets local `data/`. To run from another directory set `STANDALONE_DATA`
before launching Python. The readers and fingerprint then use that directory. Restart after changing the path.
The two arrays cached by the input readers are invalidated on a change of the files at a run boundary.

## Run

```
python run_case.py --layout A1 --draw 0 --seed 81                       # 8 + 0
python run_case.py --layout A1 --draw 0 --seed 81 --days 6              # 6 + 0 (--days 5: 5 + 0)
python run_case.py --layout A1 --draw 0 --seed 81 --start               # the 5 + 0 start of the 5 + 1 rung
python run_case.py --layout M2p --draw 0 --seed 81 --probe              # 5 + 1 (start, day, DUAL) against 6 + 0
python run_case.py --layout A1 --draw 0 --seed 81 --hidden cabinet,0.10,homes    # with an unmetered load
python run_all.py --seeds 81 --workers 16                               # the 16 seed-81 cases, 8 + 0
python run_all.py --seeds 81 --workers 16 --probe                       # the same cases, 5 + 1 against 6 + 0
```

The experiment points:
- x + 0: Algorithm 1 on the case's first x days (8, 6 or 5); the P2 price's eta_s from all of them.
- the 5 + 0 start: Algorithm 1 on the first 5 days of the 6-day case, as the rung starts (the study's
  `day_replay.py starts`), eta_s from those 120 hours.
- 5 + 1: that start, one probing day (Algorithm 2) and DUAL at its end, with eta_s from the 120 passive hours
  throughout; compared case by case on MAST accuracy with 6 + 0, Algorithm 1 on the same 6 days (both sides read the
  same days and run the same Algorithm 1). `--only-ladder` skips 6 + 0. `--passive x` picks another x.

A case of fewer days is the first days of the same data. Rows go to `results/`. The measures, in the order of the
study's tables:
- MAST accuracy: the share of meters kept by the largest topology that the found and true trees share (1 - D / n,
  D the fewest meters to delete from both so that the rest agree);
- right paths: the share of meters whose whole set of lines to the transformer is right;
- behind cabinets: the same for the meters behind true cabinet lines;
- cabinet lines found;
- false lines (found lines that are not true lines);
- F1 of the lines;
- the solver check: the topology search's MIQPs (the first tree, line generation, the Re-selection, the swaps)
  solver-optimal or stopped at their limit, the stopped ones' gaps in H and how many are at least m. "Solver-optimal"
  is Gurobi's status 2, optimal within its MIPGap, not a proof of gap 0; the rows also count how many of those end
  with a logged gap at most `alg1.VERIFIED_H` = 0.01 H (`verified`) and the largest known status-2 gap
  (`proved_gap_max_h`). Stopped solves with missing gaps (`gap_unknown`) are counted separately from those
  with known gap at least m. The solver log rounds absolute gaps to four decimal places.
- seconds;
- then the certificates, one definition for Algorithms 1 and 2 (`run_case.certificates`): the true cabinet lines
  certified (`certified_true`), and every false cabinet line of the output tree, of any size, that passes the
  certificate (`false_certified`; the full check). `wrong_big` counts only those over half the meters (the study's
  `outcome.wrong`);
- for 5 + 1, the day's money: committed (the accepted offers' prices, what the day budgets against)
  and settled (paid as delivered), reported separately.

With `--hidden`, the rows report the load's path (right or wrong, decided or open).

Limits are wall-clock: 3600 s for the first tree MIQP and for each node MIQP, 60 s for each Re-selection and for the
certificate's node MIQP, 20 s for the hour's order. Gurobi stops a solve when it proves the optimum, so the 3600 s
limits bind only on hard solves, but a hard case can take hours (the study's seed-81 rows at 8 + 0 and 6 + 0 took 5 to
87 minutes per case). A loaded or slower machine searches less in the same time, so run at most one worker per physical core.

## The method

Algorithm 1 (PROP):

| step | what it does |
| --- | --- |
| score | H(T) = RSS / (2 sigma^2) + beta k(T), beta = 1/2 ln[N (1 + (N - 1) eta_s)] (the P2 line price; eta_s the information ratio of the passive hours), r and x within [0, 1] pu |
| pool | the lines held by at least 3 of the 9 builders' trees |
| first tree | local search over the pool, then the tree MIQP (3600 s) |
| line generation | the best union that lowers H at all, without a price: every union up to 9 children, the node MIQP (3600 s) at wider nodes; at most 10 lines per pass, each with its parent's width c at generation |
| the Re-selection | in every pass: the tree MIQP (60 s) over the pass's starting tree T_k and the added lines, each added line it selects charged the node price 0.5 ln(2^c - c - 2) at c >= 3; its tree replaces T_k only when its penalised value is below H(T_k) |
| swaps, polish | the swaps, then the polish (leaf moves while one lowers H by more than 1e-3), inside the loop; until a pass changes nothing (at most 8) |
| end | no end step: no root swap, no polish after the loop, no prune, no decided tree. So Algorithm 1 leaves no undecided lines and Algorithm 2 gets no attached questions |
| certificate | each cabinet line: the node flip test and the one-meter check, both at m |
| unmetered load | when the PCC sees 1% or more beyond the meters: one more leaf; its place is decided at m + ln 50 = 8.5, as it is chosen among about 50 rivals (`UNMETERED_LOAD.md`) |

Algorithm 2, one probing day:
- The questions are the trees one edit from the leader itself (no climb first), a lateral added, the node MIQP's best
  new line at every node with 5 or more children, and with an unmetered load its place.
- The leader changes only on decided evidence: a rival must beat it by m (H(new) < H(leader) - m, every hour and at
  the day's end). The leader is thus the working tree; a rival better by less than m stays open. Questions are rebuilt
  from a new leader.
- A question is answered when its gap reaches m (the load's place: m + ln 50, as in Algorithm 1), checked every hour;
  the questions kept are the rivals within that gap.
- Feedback: kappa_R, the realised effectiveness of the predicted probing evidence: the share of the evidence the
  orders were predicted to give that arrives, either way. It absorbs the model's approximation, the parameters'
  refitting, the forecasts' errors and the participants' delivery errors. A posterior mean (prior N(1, 1), within
  [0.25, 1]; when a question's sums begin, it and the leader are taken as even, p0 = 1/2); the order sees each rival's
  predicted separation scaled by it, and only the order: the targets and the questions do not depend on it.
- The hour's order weighs each open question by HG-W, the half-gap weights: w_R = 2 p_R, p_R = 1 / (1 + e^(g_R / 2)),
  g_R = H(R) - H(leader), and nothing else. p_R is the chance the leader is wrong on R, calibrated against the truth;
  the day logs p_R and w_R every hour.
- The participants (the battery world v2): every participant forms its own discrete menu from its own state before any
  network limit or budget, the A homes four sizes a direction, the M set's microgrids k/4 of the largest change they
  can hold in all four quarter-hours from their exact charge (k = 1..4), at the flat prices, none below 0.01 kW. The
  operator drops an offer outside every tree's voltage band, the transformer or the hour's budget and never resizes
  one; the baselines (RAND-H, RAND-F, EXC) choose among the same kept offers. The 0.01 kW floor (households.MIN_KW)
  is the market's resolution, an assumption about the participants' market like the sizes and prices, separate from
  the identification algorithm, which reads only the offers kept. The A homes deliver on their actual load; the
  microgrids' batteries carry their charge through the day; both are paid as delivered. An M case runs one probing
  day per passive history. Every hour's log keeps the accepted offers (the order, kW per meter), the ordered and
  delivered energy, the committed CNY (the accepted offers' prices: the budgets use it), the settled CNY (paid as
  delivered: the reported expenditure) and the device limits the delivery reached (`at_limit`); both costs are kept
  at full precision and rounded only for presentation. The order's counts leave out every zero option: "offered",
  the offers in the participants' menus (which hold none), and "kept", the offers the operator keeps (each
  participant's group less the operator's zero option, no order).
- DUAL at the day's end: Algorithm 1's first tree on all the day's data, T_N^0, and the day's leader, T_L^0, each
  through Algorithm 1's loop with PROP's settings; the lower H is kept, a tie keeping T_N.
- Budget: 12 customers per order, 2000 CNY per hour, 30000 CNY per day, a value of 20000 CNY per decided question;
  an hour's orders move at most 25% of the customers' mean demand over the passive days (the probing day's own
  demand never enters it; probe_cert.CAP_VERSION 2, recorded in run_switches "cap").
- An order's predicted effect uses at most r + x tan(phi) = 0.1 pu per line, above every cable of the cases (a line
  the data cannot fix sits at the bound, 1 pu, and would predict far too much).

`algorithms.tex` states both algorithms and their components in full. `alg2.py`'s docstring lists where the study's
pipeline differs in form from this driver and why the day is the same (the study's day runs with VAL0's settings in a
field no hour reads, rebuilds the day's data from the logged orders for DUAL, and reuses a certificate when DUAL's
tree is the day end's).

## Checks

Run `python -m pytest -q` here for parameter, data selection, batch and replay interface tests.
Batch reuse requires the same clean tracked code, input fingerprint, settings, case and complete comparison sides.
Untracked copies and partial rows are rerun. Duplicate matching successes are an error. No cabinet meters gives
an undefined behind-cabinets rate (displayed as `-`). Rows store the hidden load and plain comparison choice.
The probe summary in `run_case.py` includes the passive ETA window. All 24 hourly logs remain available through
`alg2.ladder(...)["days"][0]["hourly"]` in memory. The end solver report covers DUAL and certificates only.

`python check_replay_inputs.py STARTS` checks both packages at the entrance to the probing day only.
For check 9 use a WGT start with no undecided lines. A missing historical field is treated as an empty list.
Both the stored horizon and the recorded hourly trace are checked. The budget is supplied by keyword.

The comparison entry points start both sides with one numerical library thread before importing NumPy.
Setting thread variables after the parent has loaded BLAS can leave a multithreaded parent and a single-threaded
child. The solver work limit alone does not prevent this difference. Launch the checks as scripts in fresh processes.

`check_equivalence.py` (the module docstring has the details):

1. same code: every statement of `topo/` is the study's, as folded;
2. every name resolves;
3. Algorithm 1's settings are the study's arm WGT in every field, and so are the folded settings;
4. Algorithm 2's inputs, its recorded switches and the folded switches are the study's for PROP's day (the study's
   `probe_settings` with the day's arm and day_replay's overrides), Algorithm 1 inside the rung is the study's
   start's (WGT), and DUAL's searches run `alg1.settings()` (the study's `--loop-arm WG --dual-limits WGT`);
5. nothing from the repository is imported;
6. `alg1.py` gives the study's tree on three test feeders, one with an unmetered load;
7. `alg2_smoke.py`'s rung is the study's own (its start, its day as `day_replay.py` runs it, and
   `leader_fixed.py --dual`), every hour's order and DUAL's choice included, with and without the load;
8. the first 3 hours of the probing day on seed 81's A1_0 (homes) and M2p_1 (microgrids) at 5 + 1, from the true
   tree, are the study's own exactly: the menus, the offers the operator keeps, the orders, the committed and settled
   CNY, the delivered energy, kappa_R, p_R and w_R, and the data (every Gurobi solve limited by work units in both runs,
   so both are deterministic; it needs the case data, `setup_data.py`);
9. alone, `--e2e STARTS` (hours of work): PROP's whole 5 + 1 day on A1_0 and M2p_1 from PROP's stored 5-day trees
   (the study's `starts_WGT_s8186.jsonl`), the 24 hours, DUAL and the certificates, is the study's own exactly
   (every hour's offers, orders, deliveries, devices' states, observations, kappa_R, p_R, w_R, the questions and the
   leader changes; DUAL's starts, both paths, its choice and scores; the end tree and every certificate field). Every
   timed solve stops by work units in place of its time limit (a stop by work read as one by time) and the code's
   wall-clock stops read a frozen clock in both runs: implementation equivalence, not production wall-clock
   performance.

Without the repository's `ptid/` next to this directory, checks 1, 3, 4, 7 and 8 cannot run: they print `[skip]`, the
last line counts passed, skipped and failed checks, and the exit code is 2.

`run_all.py` reuses a row only when it was made by the same commit (a clean checkout) at the same point from the same
data, and tables only the cases asked for, with the counts asked for, reused, run and failed. A batch with a failed or
missing case ends with `INCOMPLETE` and exit code 1.

`check_closed_loop.py` compares PROP's 5 + 1 day on a real case between the study's code and `alg2.py`, hour by hour
(menus, the order cap and budget, orders, delivery and settlement, battery charge, observations, leaders), then
DUAL and the full certificates; `--replay` feeds the study's orders to `alg2.py`'s day so that the deterministic part
must agree exactly and only the solver part may differ (the module docstring has the commands).
`test_parameters.py` (pytest) covers the budget (no silent reset, zero budgets, a custom psi, bad budgets refused,
consecutive runs), `model.ETA_HOURS` restored after every run, and the M set's order cap over different observation
lengths.

Budgets: `alg2.ladder(f, budget=...)` applies its budget for that rung (default `alg2.BUDGET`); `start()` and `day()`
without a budget keep the one applied last and never reset it. The P2 price's eta_s window is set only inside
`alg2.eta(hours)` blocks and restored afterwards.

Order cap (fixed 2026-12-19): an hour's orders move at most `probe_cert.AGG_SHARE` (25%) of the customers' mean demand
over the passive hours. Before the fix the M cases' cap averaged the case's whole span, the probing day's own realised
demand included (AUDIT_2026-12-19.md).

Last run: 2026-12-19 after OF (offer formation and cleanup), on the study's server, one process at a time.
`check_equivalence.py` at ef077a9: 8 of 8; check 8's first 3 hours were the study's exactly on A1_0 (293 offers in
the homes' menus, all kept by the operator, 3 orders at 25 meters, 102.6 CNY committed, 98.0 settled, 25.49 kWh
delivered) and M2p_1 (915 offers in the microgrids' menus, all kept, 3 orders at 9 meters, 104.0 CNY committed, 101.6
settled, 37.88 kWh delivered). `run_case.py` at 5eb05f2 against the study's stored PROP (WGT) rows of seed 81: A1_0 at
8 + 0 and N0_0 at 6 + 0 gave the stored tree (MAST accuracy 98.1% and 100%) and the same certificates (A1_0's cabinet
line: the same node and one-meter gaps, 6.3529), every topology MIQP proved, in 293 and 524 s (the stored rows: 311
and 640 s). Before OF (71769df, a 16 GB PC) A1_0 at 6 + 0 and A1_0's 5 + 0 start also gave their stored trees.

## Defaults that may change

- The rung: 5 + 1 by default (`run_case.PASSIVE`); `--passive x` runs x + 1 against (x + 1) + 0, with nothing else
  changed.
- PROP's settings, p_s = 2, the P2 price and the probing day's switches are folded into `topo/` (`FOLDS.md`); the
  margins m and m + ln 50 and RB_MAX are its constants (`node_study.M`, `node_probe2.PLACE_MARGIN`, `probe.RB_MAX`).
  To change one, change it in the study's `ptid/` and remake `topo/` (`python make_topo.py`, then the two checks), so
  that `topo/` stays the study's code.
