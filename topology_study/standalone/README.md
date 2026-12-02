# Topology identification with the node MIQP: standalone code

Algorithm 1 (identification, variants **S** and **S2**), Algorithm 2 (one probing day), the case studies and every
component, in one directory that runs on its own: no other part of the repository is imported
(`check_equivalence.py` verifies it).

| file | what it is |
| --- | --- |
| `algorithms.tex` | Algorithms 1 and 2 in paper form, with the components they call |
| `UNMETERED_LOAD.md` | the unmetered load: the balance, the gate, the load as a leaf in the model, the pool, the node MIQP and the moves; its place certified in Algorithm 1 and asked in Algorithm 2; where each piece is in the code |
| `CORRESPONDENCE.md` | every line of both algorithms, with the code statements that do it (built and checked by `correspondence.py`) |
| `alg1.py` | Algorithm 1 written out line by line (tags `Alg. 1, line k`); variants S, S2 (and SL: S with 1200 s for the first tree MIQP) |
| `alg2.py` | Algorithm 2: sets the probing day's switches and Algorithm 1's variant inside it, then runs the day or the (8-k)+k ladder rung |
| `cases.py` | the case studies: layouts A1, A2s2, A2p, N0 (homes) and M1, M2s, M2p, M0 (microgrid PCCs), seeds and draws; the accuracy measures |
| `run_case.py` | one case: Algorithm 1 on 8 passive days, and with `--probe` the 7+1 rung (7 passive days, Algorithm 1, one probing day, Algorithm 1 at its end) |
| `run_all.py` | the case set in parallel, with the pooled table |
| `check_equivalence.py` | every statement of `topo/` is the study's own; every name resolves; the settings of both algorithms are those stated; alg1.py gives the study's tree; nothing outside is imported |
| `alg2_smoke.py` | a short run of Algorithm 2 (2 passive days, Algorithm 1, one probing day) on a 12-meter feeder, about 3 min, deterministic |
| `setup_data.py` | puts the two data sets into `data/` |
| `make_topo.py` | makes `topo/` from the study's `ptid/` |
| `topo/` | the components: the study's `ptid` package trimmed to what Algorithms 1 and 2 run. It has 22 modules, about 3,900 of the 7,600 lines, each kept definition verbatim. Imports are renamed `ptid` to `topo`, and data paths point to `data/` |

`topo/` keeps every top-level definition that the drivers reach, directly or through another kept definition, and
nothing else. A module nothing uses is left out. Each kept definition is the study's text: `check_equivalence.py`
compares them statement by statement. Every name a kept definition mentions is kept, in any branch, so the code still
holds the unmetered-load branch that the main cases do not take.

Arm D, the earlier Algorithm 1 with labels and anchors, is not included. The study's `identify` hands every setting
without `select_loop` over to `ptid/method/anchored.py`, and that module is left out here. Here `identify` runs only
the revised Algorithm 1 (S, S2), and asking it for arm D fails with a missing module.

## Setup

Python 3.10 or 3.11 with `numpy`, `scipy` and `gurobipy==13.0.0`. Gurobi needs a licence (an academic licence
works); every solve uses one thread.

```
pip install -r requirements.txt
python setup_data.py          # copies the data from the repository, or: python setup_data.py --from DIR
python check_equivalence.py   # about 15 min (12- and 28-meter test feeders, S and S2); --quick skips the Algorithm 1 runs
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
python run_case.py --layout M2p --draw 0 --seed 81 --variant S            # Algorithm 1, 8 + 0
python run_case.py --layout M2p --draw 0 --seed 81 --variant S2 --probe   # and the 7 + 1 rung with Algorithm 2
python run_case.py --layout A1 --draw 0 --seed 81 --hidden cabinet,0.10,homes    # with an unmetered load
python run_all.py --seeds 81 --variants S,S2 --workers 16                 # the 16 seed-81 cases, both variants
```

Rows go to `results/`. The measures are the paper's:
- right path: the share of meters whose whole set of lines to the transformer is right;
- the same for the meters behind cabinet lines;
- cabinet lines found and certified;
- F1 of the lines;
- extra lines.

Limits are wall-clock: 900 s for the first tree MIQP, 60 s for each node MIQP and pass solve, 20 s for the hour's
order. A loaded or slower machine searches less in the same time. Run at most one worker per physical core; the
study's server had 16 cores and ran 16 workers. On a shared machine, use SL (1200 s).

## Verification (2026-12-02, laptop, other jobs running)

`check_equivalence.py` passed all four checks. Two cases were then run from this directory with S and compared with
the study's rows. The study ran arm D: all builder lines in the pool, 2 rounds with the pool re-solve instead of the
selection, and the whole-tree flip test. The rows are in `experiments/node_miqp/standalone_check.jsonl`.

| case | run | right path | behind cabinets | cabinet lines found / certified | F1 | extra | the study's row |
| --- | --- | --- | --- | --- | --- | --- | --- |
| A1_1 s81 | 8 + 0 | 100% | 100% | 1/1, 0 | 1.000 | 0 | D: same tree accuracy, not certified |
| M1_0 s81 | 8 + 0 | 94.2% | 91.9% | 1/1, 0 | 0.971 | 0 | D: same F1, found, not certified |
| M1_0 s81 | 7 passive days | 23.1% | 0% | 0/1 | 0.914 | 1 | same start tree |
| M1_0 s81 | 7 + 1, end of the probing day | 100% | 100% | 1/1, 0 | 1.000 | 0 | same tree; 574 CNY here, 552 CNY in the study (stakes, end climb) |

The orders use wall-clock limits (20 s), so the spend differs a little from run to run.

## Settings

| | S | S2 |
| --- | --- | --- |
| pool | lines held by at least 3 of the 9 builders' trees | same |
| first tree MIQP | 900 s | 900 s |
| passes | line generation, selection, swaps; until a pass changes nothing (at most 8) | the same plus polish and prune in each pass |
| end | root swap and polish, prune, the decided tree at m | same |
| certificate | node flip test and one-meter check, both at m = 4.6 | same |
| whole-tree flip test, labels, anchors | not used | not used |

Algorithm 2's day is the version to freeze: combined (the working tree changes only on decided evidence), new lines
from the node MIQP among the questions, stakes-weighted orders, and the end climb. The budget is 12 customers per
order, 2000 CNY per hour, 30000 CNY per day, and a value of 20000 CNY per decided question. The order may move at most
25% of the customers' mean demand.
