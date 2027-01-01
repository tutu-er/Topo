# Versions: which code made which result

Written 2027-01-01. Every commit below is on the remote. The exact settings of every group are in `settings.py`, which refuses a record with any other value (`python -B -m validation RUNS settings`, from `experiments/node_miqp`).

## The three authoritative versions

| What | Branch | Commit | State |
|---|---|---|---|
| Research code, adopted probing settings (as run) | `exp/probing_cleanup_20261227` | `d10a7409cd5679c260c2fcd639d175fdad5a73ac` | pinned; made CLN, BMK, PSN, LYN, TRN. The server's checkout for the running jobs has the same commit |
| Research code, consolidated | `exp/prop_consolidated_20270101` | `e07491f5` | d10a7409 + three reviewed side branches + the production package `ptid/prop`; same results |
| Standalone | the same branch, `topology_study/standalone` | `e07491f5` | generated from `ptid/prop` by `make_standalone.py`; a test refuses a copy that is not the package |
| Experiment records, readings, reports | `exp/node_miqp_20261128` | this folder's own commit | `topology_study/ptid` on this branch is OLD (November 2026). It runs nothing; never use or merge it |

The raw runs (day rows, day ends, logs) are not in the repository. They are in the local archive `runs_mirror` and on the server; checksums are in `../evidence/package.sha256`, `../screened_feeders/tables.sha256` and each group's `SHA256SUMS`.

## What the consolidated branch adds to d10a7409

| Commit | What | Changes a result? |
|---|---|---|
| `db72595f` | safety checks: refuses wrong inputs, more checks in the builders and the model | no |
| `47288963` | logs the certificates' and hourly solves; refuses a spending plan of another model version | no |
| `a6138612` | standalone: budget checks, one certificate report, data fingerprints, closed-loop check | no |
| `e9fe3414`, `31f71a17` | the merge of the three, and the correction of a fault that the merge made | no |
| `0f0bc792` | the production package `ptid/prop` with its tests, CODE_GUIDE.md, PROPOSED_METHOD.md | no (checked, see the audit) |
| `ae0e8317` | the standalone as a copy of the package; `equivalence/` | no |
| `e07491f5` | each row names its code; the row check allows the solver's tolerance at the cap; a refused row is kept | no |

A row of the package names its code by a digest of the source files: `ptid.prop` `b4a005bba5340b89` and `prop` (the standalone) `1d5eb938e7798a4b` are commit `e07491f5`.

## Which code made which group

Two versions of the probing settings exist. They are never in one comparison.

- **Adopted** (2026-12-28): cap max(1, round(0.2 N)) kW for N customers (10, 11, 14 or 15 kW in the main cases; `cap.version` 3 records 0.2 kW a customer, the rounding is in the code); no limit on customers or money; no floor under kappa.
- **Earlier**: cap a quarter of the mean passive demand (`cap.version` 2); 12 customers and 2,000 CNY an hour, 30,000 CNY a day; kappa at least 0.25, fixed in that code.

| Groups | Study | Settings | Day's code | Start's code |
|---|---|---|---|---|
| CLN81, CLN8286 | PROP 5+1, comparison of record | adopted | d10a7409 | a6f837cc |
| BMK81, BMK8286 | RAND-H, RAND-F, EXC | adopted | d10a7409 | a6f837cc |
| PSN81, PSN8286 | value of the evidence x 1/4 and x 4 | adopted | d10a7409 | a6f837cc |
| LYN81, LYN8286 | other layouts | adopted | d10a7409 | fbe496d0 |
| TRN81, TRN8286 | every method on the adopted days' readings | adopted | d10a7409 | - |
| CLO81 | seed 81 again, a repeat (superseded) | earlier | eb22a6ac | a6f837cc |
| P13S81, P13S82to86 | PROP and the three rules | earlier | homes' PROP a6f837cc; seed 81 90e65e09 or fbe496d0; others fbe496d0 | a6f837cc |
| P1_closedR | NOORD, the day without orders | no order possible | a6f837cc | a6f837cc |
| PSI81, PSI8286, LAY81, LAY8286b, TRA81, TRA8286 | value of the evidence, layouts, transfer | earlier | fbe496d0 | a6f837cc or fbe496d0 |
| EDP1-3, EDM1-2 | real feeders, customers without load kept | earlier | fbe496d0 | fbe496d0 |
| SFM1, SFM2, SFH6, SFML, SFP8, SFP20, SFX8, SFX20 | screened real feeders | earlier | 725ba0a0 | 725ba0a0 |
| SFM2b | the same, two cases with a day end without any line | earlier | b679d1ca | 725ba0a0 |
| X3MA, X3MB, LONGP, LONG5, LONG10, LONGS2, LONGS3 | load x 3, longer tests | earlier | eb22a6ac | eb22a6ac |
| X2M | load x 2 | earlier | 8bdf20d6 | 8bdf20d6 |
| ABL, GRD, NOI, UNM, RF2, RFR | runs on ordinary days | no probing | fbe496d0 | - |

The last two groups of the adopted settings, LYN8286 and PSN8286, finished on 2027-01-01 at 10:47 and 12:51 UTC and passed the validation.

## Older rows that are used again, and why this is right

- **NOORD** (96 days, a6f837cc). Its money limit is 0, so no order is possible and no setting that only shapes an order can act. Checked with deterministic solver limits on the 8 microgrid cases of seed 81: a6f837cc and 90e65e09 give the same hourly questions, trees and day end (`../EXPERIMENTS.md`, "P1.2M gate checks"). `same_world.py` compared every reading that no order can change.
- **P13's PROP days with homes only** (48 days, a6f837cc). The later versions changed only the microgrids. Their orders stay within the cap that the benchmarks of the same cases logged, in all 1,123 hours with an order.
- **Starts.** A start comes from ordinary days by Algorithm 1 alone. No probing setting acts on it.

## Environment

| | Server (all result runs) | This PC (checks) |
|---|---|---|
| Python | 3.11.18 | 3.10.22 |
| gurobipy | 13.0.0 | 13.0.0 |
| numpy, scipy | 2.2.6, 1.15.2 | the same |
| pandas, matplotlib, networkx, pytest | 2.3.3, 3.10.9, 3.4.2, 9.2.0 | the same |

Environment variables of a probing day: `PTID_PENALTY=p2`, `PTID_ETA_HOURS=120` (24 x the ordinary days), `PTID_P0_STRICT=1`; the thread counts are 1. For runs on ordinary days `PTID_ETA_HOURS` is unset.

Production solver limits: 3600 s a problem in the searches (5 + 0 start, both searches of the day end), 20 s and a gap of 1% for an hour's order, 60 s for a certificate. Two runs on different computers can therefore differ where a limit binds; the checks use deterministic work limits instead.
