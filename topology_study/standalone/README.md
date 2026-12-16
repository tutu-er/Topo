# Topology identification with the node MIQP: standalone code

The proposed method: Algorithm 1 (identification) and Algorithm 2 (one probing day), with the case studies and every
component, in one directory that runs on its own. The version is VAL0, the fourth freeze (2026-12-16): Algorithm 1
ends with the polish alone, and a probing day's end keeps the lower-H tree of the polished leader and Algorithm 1's
new tree. Nothing else in the repository is imported (`check_equivalence.py`
verifies it).

| file | what it is |
| --- | --- |
| `algorithms.tex` | Algorithms 1 and 2 in paper form, with the components they call |
| `CORRESPONDENCE.md` | every line of both algorithms with the code statements that do it (built and checked by `correspondence.py`) |
| `UNMETERED_LOAD.md` | the unmetered load: the balance, the gate, the load as a leaf in the model, the pool, the node MIQP and the moves; its place certified in Algorithm 1 and asked in Algorithm 2; where each piece is in the code |
| `alg1.py` | Algorithm 1 written out line by line (tags `Alg. 1, line k`), with its settings |
| `alg2.py` | Algorithm 2: sets the probing day's inputs, then runs the day or the ladder rung x + k (5 + 1 by default) |
| `cases.py` | the case studies: layouts A1, A2s2, A2p, N0 (homes) and M1, M2s, M2p, M0 (microgrid PCCs), seeds and draws; the accuracy measures |
| `run_case.py` | one case: Algorithm 1 on 8 passive days; with `--probe` the 5 + 1 rung (5 passive days, Algorithm 1, one probing day, Algorithm 1 at its end) against Algorithm 1 on the same 6 days (6 + 0); `--passive 7` gives 7 + 1 against 8 + 0 |
| `run_all.py` | the case set in parallel, with the pooled table |
| `check_equivalence.py` | seven checks that this is the study's code and method (below) |
| `alg2_smoke.py` | a short run of Algorithm 2 (2 passive days, Algorithm 1, one probing day) on a 12-meter feeder, about 3 min, deterministic |
| `setup_data.py` | puts the two data sets into `data/` |
| `make_topo.py` | makes `topo/` from the study's `ptid/` |
| `FOLDS.md` | what `make_topo.py` fixed to the proposed method (generated) |
| `topo/` | the components: the study's `ptid` package, fixed to the proposed method and trimmed to what it runs (25 modules, about 5,000 of the study's 9,500 lines) |

## How `topo/` is made

The study's code tests many options; this directory runs one method. `make_topo.py` takes the study's code in three
steps:

1. Copy: imports renamed `ptid` to `topo`, data paths pointed to `data/` and `results/`.
2. Fold: the adopted values are written into the code. These are the probing day's options, the ladder's rules and
   Algorithm 1's on/off settings. A branch they decide keeps only the side taken, a test they decide in part keeps
   the rest, and a switch's name is replaced by its value. `FOLDS.md` lists every fold.
3. Trim: keep the definitions that the drivers reach, directly or through other kept definitions, and nothing else.

Each kept statement is the study's text after the fold, comments included. Every name a kept definition mentions is
kept, in any branch that is left, so the code still holds the unmetered-load branch that the main cases do not take.
Not included: the earlier Algorithm 1 (labels and anchors), the study's ablation arms, the options under test and
its log-only diagnostics.

## Setup

Python 3.10 or 3.11 with `numpy`, `scipy` and `gurobipy==13.0.0`. Gurobi needs a licence (an academic licence
works); every solve uses one thread.

```
pip install -r requirements.txt
python setup_data.py          # copies the data from the repository, or: python setup_data.py --from DIR
python check_equivalence.py   # about 20 min; --quick: checks 1-5, about a minute
python alg2_smoke.py out.json # Algorithm 2 on a 12-meter feeder, about 3 min
```

To remake `topo/` after a change in the study's code: `python make_topo.py` (with the repository's `ptid/` next to
this directory), then `python check_equivalence.py` and `python correspondence.py`.

Data in `data/` (not in Git):
- `edp_profiles.npz`: real customer load profiles. They come from the Non-Synthetic European LV Test System (EDP, Spain;
  Koirala et al., IJEPES 118 (2020) 105712; DOI 10.17632/685vgp64sm.1, CC BY 4.0). Only homes are kept, split by
  transformer into a development pool and a test pool.
- `pvgis_oviedo_2019/`: PVGIS hourly PV output for three roof orientations, used by the M cases.

## Run

```
python run_case.py --layout M2p --draw 0 --seed 81                      # Algorithm 1, 8 + 0
python run_case.py --layout M2p --draw 0 --seed 81 --probe              # 5 + 1 with Algorithm 2, against 6 + 0
python run_case.py --layout M2p --draw 0 --seed 81 --probe --passive 7  # 7 + 1 against 8 + 0
python run_case.py --layout A1 --draw 0 --seed 81 --hidden cabinet,0.10,homes    # with an unmetered load
python run_all.py --seeds 81 --workers 16                               # the 16 seed-81 cases, 8 + 0
python run_all.py --seeds 81 --workers 16 --probe                       # the same cases, 5 + 1 against 6 + 0
```

Rows go to `results/`. The measures are the study's, the accuracy first:
- MAST accuracy: the share of meters kept by the largest topology that the found and true trees share (1 - D / n,
  D the fewest meters to delete from both so that the rest agree);
- right path: the share of meters whose whole set of lines to the transformer is right;
- the same for the meters behind cabinet lines;
- cabinet lines found and certified;
- F1 of the lines;
- extra lines.

With `--probe`, the rung x + 1 (5 + 1 by default; `--passive x` picks x) is compared case by case on MAST accuracy
with Algorithm 1 on the same x + 1 days, (x + 1) + 0: both sides read the same days and run the same Algorithm 1. A
case of 6 days is the first 6 days of the 8-day case. `--only-ladder` skips (x + 1) + 0 and so the comparison. With
`--hidden`, both report the load's path (right or wrong, decided or open) at the start and the end of the rung.

Limits are wall-clock: 900 s for the first tree MIQP, 240 s for each node MIQP, 60 s for each pass solve and for the
certificate, 20 s for the hour's order. A loaded or slower machine searches less in the same time, so run at most one
worker per physical core.

## The method

Algorithm 1:

| step | what it does |
| --- | --- |
| score | H(T) = RSS / (2 sigma^2) + beta k(T), beta = p_s/2 ln N - lambda: each line priced as two parameters (p_s = 2, its r and x, on every feeder), r and x within [0, 1] pu |
| pool | the lines held by at least 3 of the 9 builders' trees |
| first tree | local search over the pool, then the tree MIQP (900 s) |
| passes | line generation (every union up to 9 children; the node MIQP, 240 s, at wider nodes), selection (the tree MIQP over the pass's lines and the added ones, 60 s), swaps; until a pass changes nothing (at most 8) |
| end | the polish alone: meter moves while one lowers H (no root swap, no prune, no decided tree since the fourth freeze, 2026-12-16; phases O and P: the root swap on a new tree changed no tree, prune cut small true lines, the decided step earned its place on two single cases). So Algorithm 1 leaves no undecided lines and Algorithm 2 gets no attached questions |
| certificate | each cabinet line: the node flip test and the one-meter check, both at m |
| unmetered load | when the PCC sees 1% or more beyond the meters: one more leaf; its place is decided at m + ln 50 = 8.5, as it is chosen among about 50 rivals (`UNMETERED_LOAD.md`) |

Algorithm 2, one probing day:
- The leader changes only on decided evidence: a rival must beat it by m (H(new) < H(leader) - m, every hour and at
  the day's end; the user, 2026-12-04). The leader is thus the working tree; a rival better by less than m stays open.
- The questions are the trees one edit from it, a lateral added, the node MIQP's best new line at every node with
  5 or more children, with an unmetered load its place, and T + L for each line L that Algorithm 1 left undecided,
  unless T holds L or T + L would cross (VAL0 has no decided step, so there are none; the code path stays).
- A question is answered when its gap reaches m (the load's place: m + ln 50, as in Algorithm 1), checked every hour;
  the questions kept are the rivals within that gap.
- Feedback: kappa_R, the share of the predicted evidence that arrives, either way (a posterior mean; when a
  question's sums begin, it and the leader are taken as even, p0 = 1/2).
- The hour's order weighs each open question by HG-W, the half-gap weights: w_R = 2 / (1 + e^(g_R / 2)), g_R = H(R) -
  H(leader), and nothing else. 1 / (1 + e^(g_R / 2)) is the chance the leader is wrong on R, calibrated against the
  truth (until the second freeze, 2026-12-06: 2 p_R max(0, phi_R - pi_R) m / (n max(delta_R, 0.1)), p_R = 1 / (1 +
  e^g_R)).
- At the day's end the leader climbs on all data and is polished at m (no root swap, no prune). Algorithm 1 on all
  data replaces it when its H is lower (margin 0; a tie keeps the leader). Until the fourth freeze it replaced the
  leader only when better by m; on seeds 81-86 margin 0 gained 14 meters and 11 cabinet lines over 96 day ends
  (`experiments/node_miqp/phaseP/DAY_END_RULES_s8186.md`). m keeps its other roles: the hourly leader change and the
  certificate.
- Budget: 12 customers per order, 2000 CNY per hour, 30000 CNY per day, a value of 20000 CNY per decided question;
  an hour's orders move at most 25% of the customers' mean demand.
- An order's predicted effect uses at most r + x tan(phi) = 0.1 pu per line, above every cable of the cases (a line
  the data cannot fix sits at the bound, 1 pu, and would predict far too much).

`algorithms.tex` states both algorithms and their components in full.

## Checks

`check_equivalence.py` (the module docstring has the details):

1. same code: every statement of `topo/` is the study's, as folded;
2. every name resolves;
3. Algorithm 1's settings are the study's (its arm VAL0; X240 until 2026-12-16), and so are the folded settings;
4. Algorithm 2's inputs and the folded switches are the study's for the proposed day;
5. nothing from the repository is imported;
6. `alg1.py` gives the study's tree on three test feeders, one with an unmetered load;
7. `alg2_smoke.py`'s day is the study's own day, every hour's order included, with and without the load.

Without the repository's `ptid/` next to this directory, checks 1, 3, 4 and 7 cannot run: they print `[skip]`, the
last line counts passed, skipped and failed checks, and the exit code is 2 (until 2026-12-05 a skipped check printed
`[ok]`).

Reports (a code review, 2026-12-05): `run_case.py` counts wrong certificates over every false cabinet line of the
rung's start and end trees (each one certified on the data that tree was made from; the rung's own `wrong` counts
only false lines over half the meters), and gives the cost and order hours of all k probing days, each day's beside
them; `run_all.py` reuses a row only when it was made by the same commit (a clean checkout) with the same days and
rung, and tables only the cases asked for, with the counts asked for, reused, run and failed.

Last run: 2026-12-04, after the defaults of that day (p_s = 2, z dropped, the load's place at m + ln 50, RB_MAX
0.1 pu): all seven passed. The output is kept in `results_check.log`, which Git does not track.

## Defaults that may change

- The rung: 5 + 1 by default (`run_case.PASSIVE`); `--passive 7` or `--passive 3` runs 7 + 1 or 3 + 1 against
  (x + 1) + 0, with nothing else changed.
- p_s = 2 and the probing day's switches are folded into `topo/` (`FOLDS.md`); the margins m and m + ln 50 and
  RB_MAX are its constants (`node_study.M`, `node_probe2.PLACE_MARGIN`, `probe.RB_MAX`). To change one, change it in
  the study's `ptid/` and remake `topo/` (`python make_topo.py`, then the two checks), so that `topo/` stays the
  study's code.
