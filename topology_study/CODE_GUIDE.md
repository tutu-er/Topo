# Code guide

> Copy of the text on branch `exp/prop_consolidated_20270101`, where the code and the standalone that it names are. `ptid/` and `standalone/` on this branch are of November and December 2026: they run nothing any more.

Which code is authoritative, how it is built, and how to run and check it. The method itself is in
[PROPOSED_METHOD.md](PROPOSED_METHOD.md). Paths are relative to `topology_study/`.

## 1. The three authoritative versions

| What | Where | Use it for |
| --- | --- | --- |
| **Research code** | branch `exp/prop_consolidated_20270101`: `ptid/prop` | the method; every new run |
| **Standalone** | the same branch: `standalone/` | reading or running PROP without the repository; generated from `ptid/prop`, never edited |
| **Experiment records** | branch `exp/node_miqp_20261128`: `experiments/node_miqp/` | the stored results, their readers, checks, tables and reports |

`experiments/node_miqp/validation/VERSIONS.md` on the notes branch says which commit made which stored result. The adopted
probing settings were first run with commit `d10a7409` (branch `exp/probing_cleanup_20261227`); `ptid/prop` gives the same
results (section 6). `topology_study/ptid` on the notes branch is an old copy from November 2026: it runs nothing.

## 2. The production package, `ptid/prop`

About 3,300 lines, in five parts. No switch, no environment variable, no historical variant.

| Part | Module | What it does |
| --- | --- | --- |
| | `config.py` | every setting, decision margin, solver limit and numerical tolerance, each with its unit |
| | `run.py`, `__main__.py` | one case from its start tree to the evaluated row; the command line |
| **1. Identification** | `identification/sets.py` | lines as sets of customers: crossing, children, unions, junction lines |
| | `model.py` | the readings prepared, the noise, the bounded fit, the score H |
| | `builders.py` | the nine simple trees |
| | `tree_search.py` | local search and the tree MIQP over a given pool |
| | `node_search.py` | the node MIQP, the best new line, the swaps |
| | `moves.py` | one customer to another line; the polish |
| | `line_test.py`, `load.py` | the test of one line; an unmetered load as a leaf |
| | `solvelog.py` | the solver check: how every solve ended, in the search, the day, the day end and the certificates |
| | **`algorithm1.py`** | **Algorithm 1: `first_tree`, `search` (the one search loop), `identify`** |
| **2. Probing** | `probing/questions.py` | the rivals of a tree and their targets |
| | `prediction.py` | what a tree predicts for the hour; separation, expected evidence, the voltage band |
| | `weights.py` | the questions' weights; kappa and the one place where it acts (`trusted`) |
| | `orders.py` | the power cap, the offers that fit, the order MIQP |
| | **`algorithm2.py`** | **Algorithm 2: `probe_day`, the 24 hours, the same for every method** |
| | **`day_end.py`** | **DUAL: `dual`, the one end of every probing day** |
| **3. Resources** | `resources/cases.py` | the layouts A and M, customers, cables, PV and batteries |
| | `simulator.py` | power flow, meters, noise |
| | `participants.py` | offers and delivery of homes (A) and microgrids (M, EDP-M) |
| | `real_feeders.py` | EDP-M: an adapter to the study's reader of the real feeders |
| | `stored.py`, `units.py` | the input files; units and seeds |
| **4. Baselines** | `baselines/spending.py` | RAND-H, RAND-F, EXC: how each spends PROP's money |
| | `passive.py` | RNJ, NJ, RG, PARK, FLYNN, SB: an adapter to the study's code |
| **5. Evaluation** | `evaluation/accuracy.py` | MAST accuracy, right paths, lines |
| | `certificates.py` | the certificate of every eligible line, and the counts |
| | `economics.py` | committed and settled money, energy, hours at the cap, spend ratios |
| | `check.py` | a finished row against its own record: settings, DUAL's choice, counts, limits |

NOORD needs no module: it is `probe_day` with nothing bought.

**Read in this order:** `config.py`, `algorithm1.py`, `algorithm2.py`, `day_end.py`, `run.py`; then what they call.

## 3. One case, step by step

`run.start_tree` -> `run.run_day` -> `evaluation/check.problems`:

1. `cases.case_of(name, hours)` draws the feeder; `simulator.Simulator(case)` its ordinary days.
2. `algorithm1.identify` finds the start tree on all days but the last.
3. `algorithm2.probe_day` runs the 24 hours: `Standing.update` (scores, leader, questions, kappa), `buy` (the order),
   `participants.deliver`, and the new readings.
4. `day_end.dual` runs `algorithm1.search` from a new first tree and from the day's leader.
5. `accuracy`, `certificates` and `economics` evaluate the tree and the day; the row stores `config.record()` and
   `run.source()`, a digest of the package's source files that says which code made it.

## 4. Run it

Python 3.10 or 3.11, gurobipy 13.0.0, numpy, scipy. Data: `outputs/topology_study/edp_profiles.npz` and
`data_external/pvgis_oviedo_2019/` at the repository root (not in Git). From `topology_study/`, one thread per process
(`OMP_NUM_THREADS=1`, and the same for MKL and OPENBLAS):

```
python -B -m ptid.prop A1_0 --seed 81 --days 6
python -B -m ptid.prop M2p_1 --seed 81 --days 6 --methods PROP NOORD RAND-H RAND-F EXC --out rows.jsonl
python -B -m ptid.prop A1_0 --seed 81 --days 8 --ordinary
```

The command line takes the development seeds 81 to 86 only. Seeds 93 and 94 and the seven reserved real feeders are kept for a
confirmation that has not been registered.

**From rows to tables.** Each line of `rows.jsonl` is one evaluated tree with its whole record. A row that fails `check.py` goes to
`rows.jsonl.refused` and ends the run. The reader is on the reports' branch (`exp/node_miqp_20261128`,
`topology_study/experiments/node_miqp/evidence/rows.py`), with this checkout on the path:

```
PYTHONPATH=<this folder> python -B rows.py OUT.json rows.jsonl [more.jsonl ...]
```

It checks every row once more with its own copy of the settings, computes every number a second time with the study's functions,
and writes the records from which all tables are made. Rows of two codes, a missing repetition, or a spending rule that did not
follow PROP's own day are refused.

**Changing the method:** change `ptid/prop`, run the tests, then `python standalone/make_standalone.py`. A new setting goes into
`config.py`; rows made before it are then refused by `check.py`, as they should be.

## 5. What is history

Kept because stored rows were made by it and are replayed with it. `ptid/prop` imports none of it, apart from the two adapters
(a test checks this). Do not add to it.

| Where | What |
| --- | --- |
| `ptid/method/`, `ptid/runs/`, `ptid/cases/` | the earlier Algorithms 1 and 2 with every arm, switch and ablation. PROP is the arm `WGT`; a PROP day is `--arm VAL0` ended by `leader_fixed.py --dual` |
| `experiments/node_miqp/diagnostics/` | the runners of the stored results (`day_replay.py`, `leader_fixed.py`) and diagnostics of single questions |
| `CODE_GUIDE_STUDY.md` | the guide to that code: pipeline, file formats, flags, phase scripts, pitfalls |
| `PROPOSED_METHOD_2026-12-04.md`, `..._2026-12-16.md`, `METHOD.md` | the method at earlier freezes |
| the other documents here (`README.md`, `PROTOCOL.md`, `RESULTS.md`, `PLAN.md` ...) | the study's first weeks (November 2026) |
| `standalone/` before this branch | commit `31f71a17` |

Names in the stored rows and in the production code:

| Stored | Production |
| --- | --- |
| arm `WGT` (starts), `VAL0` + DUAL (days) | `PROP` |
| `shrink` | `weights.trusted` |
| `need`, `delta` | `questions.target`, `Hour.needs` |
| DUAL paths `N`, `L` | `new`, `leader` |
| cabinet line | junction line (eligible for a certificate); "cabinet line" only for a true cabinet of the feeder |
| `meter_gap` | `move_gap` |

## 6. Checks

| Check | What it shows | Time |
| --- | --- | --- |
| `pytest ptid/tests/test_prop_package.py` | one test for each fault of the review of 2027-01-01; the package's parts against the study's code; no unused code, no import of history | 0.5 min |
| `pytest ptid/tests/test_standalone.py` | the standalone is the package, needs nothing else, and its documents fit the code | seconds |
| `pytest ptid/tests` | the same and the study's own tests | about 5 min in 4 parts |
| `equivalence/trace.py`, `compare.py` | whole probing days with DUAL by three codes (the study's, the package, the standalone), compared at full precision | 20 min to 2 h a case |
| `equivalence/stored.py` | the package gives the money, the energy, the readings' model, the scores, DUAL's choice and the accuracy of the days the server stored | about 1 min a day; `--search` 5 to 40 |

`equivalence/trace.py` runs one code on a stored start tree and writes down every step; `equivalence/compare.py` compares two
traces. Both codes get deterministic limits: a timed solve stops after a fixed amount of solver work, and clocks stand still. In
production the limits are seconds, so where one binds, two computers can give different trees from the same code.

## 7. Settings that must not be mixed

Two versions of the probing settings exist in the stored results. `config.py` is the adopted one (2026-12-28).

| | Earlier | Adopted |
| --- | --- | --- |
| Power of an hour's orders | a quarter of the mean demand on ordinary days | max(1, round(0.2 n)) kW |
| Customers, CNY | 12 an hour; 2,000 an hour, 30,000 a day | no limit |
| kappa | 0.25 to 1 | 0 to 1 |
| psi | 20000 CNY / m | the same |

The notes branch's `validation/settings.py` holds the expected settings of every stored group and refuses a record with another.
