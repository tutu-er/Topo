# PROP: standalone code

PROP identifies which lines a low-voltage feeder has, from hourly smart-meter readings: Algorithm 1 on ordinary days, and
Algorithm 2 on a probing day, when the operator buys small changes of consumption to settle what the readings leave open. This
directory runs on its own; nothing else of the repository is imported.

| file | what it is |
| --- | --- |
| `prop/` | the code: a generated copy of the repository's production package `ptid/prop` |
| `make_standalone.py` | makes `prop/`; its `CHANGES` lists every difference from the package (data paths, names in help texts) |
| `algorithms.tex`, `CORRESPONDENCE.md` | both algorithms in paper form, and where each of their lines is in `prop/` |
| `UNMETERED_LOAD.md` | the unmetered load: the mathematics and its code |
| `setup_data.py`, `datafp.py` | put the input data into `data/` and check them |
| `AUDIT_2026-12-19.md` | a record of the earlier form of this directory |

## Setup

Python 3.10 or 3.11 with `numpy`, `scipy` and `gurobipy==13.0.0`, and a Gurobi licence (an academic one works).

```
pip install -r requirements.txt
python setup_data.py                 # from the repository, or: python setup_data.py --from DIR
```

Data in `data/` (not in Git): `edp_profiles.npz`, real customer load profiles from the Non-Synthetic European LV Test System
(EDP, Spain; Koirala et al., IJEPES 118 (2020) 105712; DOI 10.17632/685vgp64sm.1, CC BY 4.0), and `pvgis_oviedo_2019/`, PVGIS
hourly PV output, used by the microgrid cases. `setup_data.py` checks each file's md5 against the study's.

## Run

```
python -m prop A1_0 --seed 81 --days 6                    # 5 ordinary days, then PROP's probing day (5 + 1)
python -m prop M2p_1 --seed 81 --days 6 --methods PROP NOORD RAND-H RAND-F EXC --out rows.jsonl
python -m prop A1_0 --seed 81 --days 8 --ordinary         # no probing: 8 + 0
```

`A1_0` is a layout and a draw. Evaluated layouts: A1, A2s2, A2p, N0 (homes) and M1, M2s, M2p, M0 (microgrids), draws 0 and 1,
seeds 81 to 86. Each row holds its settings, the hours, DUAL's two searches, the accuracy, the certificates and the costs, and
it is checked before it is written (`prop/evaluation/check.py`); a refused one goes to `rows.jsonl.refused` and ends the run.

Every solve uses one thread. Time limits are wall-clock (3600 s for the first tree and for a node, 60 s for the Re-selection
and for a line test, 20 s for an hour's order). Gurobi stops when it proves the optimum, so the long limits bind only on hard
cases, but those can take hours; and where a limit binds, a slower or busier machine may give another tree. Run at most one
process per core.

## Checks (in the repository)

- `python make_standalone.py --check`: `prop/` is the production package, apart from `CHANGES`.
- `ptid/tests/test_standalone.py`: that, nothing imported from outside, and `CORRESPONDENCE.md` against the code.
- `../equivalence/`: whole probing days with DUAL, from stored five-day trees, run by the study's original code, by the
  production package and by this copy, with deterministic solver limits, and compared at full precision.
