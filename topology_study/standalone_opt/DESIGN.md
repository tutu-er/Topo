# DESIGN: standalone_opt, the optimal version (OPT) as a refined standalone with ablation switches

Branch `exp/opt_standalone_20261217` (git root `opt/`, package dir `topology_study/`). Study source pinned at **8190842** ("W0-W2: the node price on top of D"). All line numbers below are at 8190842 unless another revision is named. Paths are relative to `topology_study/`. The notes (`experiments/node_miqp/EXPERIMENTS.md`, `phaseW/phaseOPT.sh`, `phaseOPT2.sh`, `phaseW.sh`) are cited in the main repo on branch `exp/node_miqp_20261128` at b78c906, except S8's result on all 96 cases (6099c6b) and the OPT-W0 registration (ad5ae16, its time corrected in 83b3561, 2026-12-17 15:37 UTC; `EXPERIMENTS.md` at 83b3561, 4834-4851; `phaseW/phaseOPTW0.sh`).

---

## 1. Goal and scope

**Goal.** Build a new, small, standalone package, `topology_study/standalone_opt/`, that runs the optimal version (OPT) by default. The user's definition: "No climb(D3) + New penalty(P2) + General/No wide nodes penalty(W)", with D's loop and D's day end.

- **D (part 1).**
  - The loop is VLPE: `reselect_every=True`, `loop_polish=True`, `end_polish=False` (`ptid/runs/main_cases.py:1066-1069`).
  - D's day end runs **inside the probing day**. T_N^0 (Algorithm 1's first tree on all data) and T_L^0 (the day's leader after hour 24's update) each go through the same loop. The lower raw H is kept; a tie within `DUAL_TIE = 1e-9` keeps T_N (`experiments/node_miqp/diagnostics/leader_fixed.py:591, 697`).
  - Then the full certificate check runs (`leader_fixed.py:111-120`).
- **D3 (part 2).** No intraday Climb: `START_CLIMB = SWITCH_CLIMB = False` (`ptid/runs/probe_cert.py:822-823`; the study sets them per replay, `day_replay.py ... START_CLIMB=0,SWITCH_CLIMB=0`, `phaseOPT.sh:76`). S8's result on all 96 cases is open question Q7.
- **P2 (part 3).** The line price is "p2", with eta_s computed:
  - from the first 120 h (24x h) at the 5+0 start, during the day and at the day end;
  - from all hours at 8+0 and 6+0 (`ptid/method/model.py:35-44` the environment reads, `:168-176` the price block).
- **W (part 4).** The node price is "general": W2, `node_price_from=3` (`main_cases.py:1075`). Two switches remain:
  - "none": W0, `node_gamma=0` (`main_cases.py:1074`); OPT with "none" is OPT-W0, registered as its own run (4.4, 4.6);
  - "wide": W1, which is the current D (`main_cases.py:1073`).
  - K = 9 in all three.
  - Decided by the user (section 4.3).

Each of the four parts can be switched back to D or VAL0. The package also exposes one switch per ablation the user named:

- climbs
- penalty orig / bic / p2
- node price none / wide / general
- re-selection every pass vs conditional
- dual start on / off
- polish in the loop vs after it

Everything else is folded and trimmed.

**In scope:**
- a generated kernel (the study's own statements, folded to OPT's fixed values, with explicit seams for the switches);
- a thin hand-written driver layer;
- a CLI that a server queue can call;
- per-job records with the resolved configuration;
- an equivalence proof plan against the pinned study code and the registered OPT / D / VAL0 rows;
- tests.

**Out of scope:**
- No change to `ptid/` (the study code that the server chains run).
- No change to `standalone/`: the frozen VAL0 standalone stays byte for byte as it is. Check 0 never writes into it (section 9.2).
- No new method content. No adoption, freeze or 93-94 run: the OPT registration says "Not adopted, frozen or run on 93-94 without the user's word" (main repo `experiments/node_miqp/EXPERIMENTS.md:4774-4796`). Whether D3 is adopted is the user's call (Q7).

**Done means:**
1. Checks 0-4 pass on this PC.
2. Checks 5-7 pass ("exact" where every solve is proved, otherwise explained by stopped solves).
3. Check 8 on the server reproduces the OPT, D (W1 chain) and VAL0 rows of seed 81 where the solves are proved (and OPT-W0's, 8g, once its rows exist). The probing hours of the study's x5 rows cannot reach "exact": those rows keep no node-solve log for the hours (`probing_day` clears `solvelog.LOG` before the end, `probe_cert.py:1172`, and does not store `search.SOLVES`). Only the hourly order-MIQP status survives. So an hour difference there is "explained" (an order-MIQP stop, or a stopped solve on the opt side) or "inconclusive (study hours unlogged)", never a FAIL by itself (section 9.3).

These criteria come from the OPT registration: the standalone "has these as its defaults and must reproduce these rows where the solves are proved" (`EXPERIMENTS.md:4783-4784`, main repo).

---

## 2. Approach

The package is a hybrid:

- a **generated kernel** made by a parametrised copy of the frozen generator;
- a **hand-written orchestration layer**.

The generator stays the proof route that the frozen standalone already uses: statement identity plus byte-for-byte regeneration (`standalone/make_topo.py`, `standalone/check_equivalence.py:105-136`).

| Part | Generated or hand-written | Reason |
|---|---|---|
| `standalone_opt/kernel/` (about 4.5-5k lines; the frozen `standalone/topo/` is 5205 lines) | **Generated** from `ptid/` at 8190842 by `gen/engine.py` with the `KERNEL` profile: copy, rename `ptid.` to `kernel.`, counted exact-text FIXES, counted SEAMS, fold switches and settings, trim to what `opt/`, `checks/` and `tests/` reach (section 8). | The numerics (Model, first tree, passes, node MIQPs, probing hours, certificates) must be the study's statements. A hand copy of 5k lines would need a new proof. Generation keeps the proof mechanical: regenerate, compare bytes, compare statements, audit the seams. |
| `standalone_opt/gen/engine.py` | **Hand-copied** from `standalone/make_topo.py`: all of `make_topo.py:93-589`. The module globals (`HERE, SRC, DST, FILES, DRIVERS, PACKAGE_DOC, FIXES, SWITCHES, SETTINGS`, `make_topo.py:29-90`) become fields of a `Profile`. Three functions change: `copied()` (the package name in the rename at `:97`, a count check on FIXES, then SEAMS), `module_of()` (the package name at `:364`), `make()` (the drivers' root at `:498, :531`, the FOLDS path and header at `:581-589`, and the kernel's docs written after the tree). Everything else is unchanged. | `standalone/` is frozen, so make_topo.py cannot be refactored in place. Check 0 proves the copy is faithful: it regenerates `standalone/topo/` and `standalone/FOLDS.md` from the extracted 8190842 tree with the `TOPO` profile into a temp dir and compares them byte for byte with the 8190842 blobs. The new paths (rename, seams, subdirectory drivers, docs inside dst) are covered by unit tests and check 1's seam audit. |
| `standalone_opt/opt/` (target about 800-1000 lines) | **Hand-written** | Points, the rung, D's in-day end, certificates, records and the CLI are orchestration. In the study this logic lives in scripts with argparse and module state (`day_replay.py`, `leader_fixed.py`, `wrong_cert_check.py`, `participants_check.py`, `phaseOPT.sh`), not in package code. About 100 lines of their logic are re-expressed and checked against the scripts (checks 5-8). |
| `standalone_opt/checks/` | **Hand-written** | Equivalence checks 0-8 and the two gates. The study oracle runs in a subprocess on the pinned source. |
| `standalone_opt/tests/` | **Hand-written** | Fast pytest; slow tests are marked. |

Package name: the kernel is `kernel`, so it does not clash with the frozen `topo` and both can be imported side by side in the three-way VAL0 anchor. The only module that imports `kernel` is `opt/core.py`; checks and tests reach the kernel only through `core`.

---

## 3. Layout

```
topology_study/standalone_opt/
  DESIGN.md                 this document
  README.md                 how to set up, run, check; the options table (generated part by `opt show-config --all`)
  requirements.txt          numpy, gurobipy==13.0.0 (same as standalone/requirements.txt)
  setup_data.py             standalone/setup_data.py's steps with HERE = standalone_opt (writes standalone_opt/data;
                            --from DIR copies an existing standalone/data); about 40 lines
  make_kernel.py            CLI: `python make_kernel.py [--check]` regenerates kernel/ from STUDY_REV (gen.profiles)
  gen/
    __init__.py
    engine.py               Profile-parametrised copy of all of make_topo.py:93-589 (copied, folded, _OPS/_LOW/_ATOM,
                            grouped, switch_aliases, switch_sets, fold_edits with its nested fixed/partial/..., module_of,
                            Module, import_map, mentions, is_main_block, spans, spaced, make); counted FIXES; Seam with
                            scopes and expected counts, applied in copied() after the rename and FIXES, before the fold,
                            each replacement's span recorded (for check 1's inverse);
                            writes every file as LF bytes; after the tree writes FOLDS.md at folds_path and, when the
                            profile has docs on (KERNEL), SEAMS.md and KERNEL.json in dst; refuses any write outside
                            the profile's root (the output root that holds dst and folds_path)
    profiles.py             STUDY_REV = "8190842"; TOPO (FILES, DRIVERS, FIXES, SWITCHES, SETTINGS, PACKAGE_DOC imported
                            from the EXTRACTED 8190842 standalone/make_topo.py; src and here = the extracted tree;
                            root = a temp dir T, dst = T/topo, folds_path = T/FOLDS.md, docs off; for check 0);
                            KERNEL (this package's profile, section 8: root = dst = kernel/, folds_path =
                            kernel/FOLDS.md, docs on)
    source.py               extract(rev) -> Path: `git archive <rev> topology_study/ptid
                            topology_study/experiments/node_miqp/diagnostics topology_study/standalone | tar -x`
                            into a temp dir; read only on the repository
  kernel/                   GENERATED, committed (like standalone/topo); do not edit by hand
    __init__.py ... method/*.py runs/*.py cases/*.py
    FOLDS.md                every fold applied in kept code (as standalone/FOLDS.md), seamed text included
    SEAMS.md                every FIX and SEAM: file, scope, old/new text, expected and found count, why; states
                            that seams are applied before the fold
    KERNEL.json             {"study_rev", "profile_sha256", "files": {path: sha256}, "kept_files", "dropped_files",
                             "seams": [{id, file, scope, count}], "settings_read": [Settings fields the kept code reads]}
  opt/
    __init__.py             version, KERNEL.json read at import (hash shown in every record)
    __main__.py             `python -m opt ...` -> cli.main()
    core.py                 the only importer of kernel: imports the kernel modules and MENTIONS every kernel
                            attribute that opt, checks and tests use as `module.attr` (so the trim keeps it, 11.4);
                            reset(), Capture (solver logs), constants
    options.py              Options, PRESETS, BASE (VLPE's Settings fields), settings(), first_settings(), climbs(),
                            price(), key(), digest(), effective(), DEV_REFUSED, REGISTERED, registration()
    cases.py                CaseId, parse, case(cid, days), readings: standalone/cases.py's functions on kernel
    alg1.py                 Fit, search_of(last_search), algorithm1(data, o, *, price), loop_from(model, start, o)
    certify.py              certificate(model, tree, f) -> (o, summary): leader_fixed.certs' contract (6.5);
                            false_cabinets and certify_all copied statement for statement, their in-body ptid
                            imports replaced by core references
    day.py                  DUAL_TIE, tree_key(), End, climbs_of(), run_day(), end_dual(), end_val0(), choose(),
                            day_row()
    run.py                  Point, run_point(cid, point, o) -> row; 8+0, 6+0, 5+0, x+k
    records.py              head() (sets days = []), fit_record(), price_record(), penalty_of(), world(),
                            accuracy() (one tree convention, 5.4), final(), solver_summary(), write_row(), read_rows(),
                            key_of()
    cli.py                  run | plan | show-config | table | check
  checks/
    oracle.py               runs in a subprocess on the extracted 8190842 tree (PYTHONPATH = that tree, PTID_*
                            scrubbed then set by one function, child_env(), on check 2(c)'s allow-list): the study
                            side of checks 3-7; one subprocess per (kind, eta_hours)
    check_opt.py            checks 0-8; exit 0 pass, 1 fail, 2 skipped or inconclusive (as check_equivalence.py)
    gates.py                the participants check and the switch check on opt rows (ports of
                            participants_check.py and phaseOPT.sh:61-71)
    feeders.py              F12, F28, FL, SMOKE (section 9), shared by checks and slow tests
  tests/
    conftest.py, test_engine.py, test_options.py, test_settings_map.py, test_price.py, test_seams.py,
    test_certify.py, test_day_end.py, test_run.py, test_records.py, test_cli.py, test_slow.py (marked slow)
  data/                     made by setup_data.py (not committed)
  results/                  rows and check reports (not committed; .gitignore)
```

---

## 4. Options

### 4.1 The `Options` dataclass (`opt/options.py`)

```python
@dataclass(frozen=True)
class Options:
    node_price: str = "general"     # "general" | "wide" | "none"
    reselect: str = "every"         # "every" | "conditional"
    polish: str = "loop"            # "loop" | "after"
    day_end: str = "dual"           # "dual" | "single" | "val0"
    climb: str = "D3"               # "D3" | "D1" | "D0"
    penalty: str = "p2"             # "p2" | "orig" | "bic"
    settings: tuple = ()            # development only: (("field", value), ...) on identify.Settings
```

`__post_init__` checks every value against its enum.

**Climb.** `climb="D2"` (start Climb off, switch Climb on) is refused with `ValueError`. That combination was never registered: S8's arms are D0, D1 and D3 (main repo `EXPERIMENTS.md`, S8 table 4618-4622).

**`settings`, the development hook.**
- It may not touch these fields (`DEV_REFUSED`; `ValueError` naming the reason):
  - the fields owned by the six options and the constant K: `node_gamma`, `node_price_from`, `K`, `reselect_every`, `loop_polish`, `end_polish`;
  - every key of the KERNEL SETTINGS fold (the 21 booleans of section 8.1). The fold replaces `st.<name>` only inside a test (`fixed()`, `make_topo.py:192-193`), so in the folded tests a value would be recorded in `asdict(settings(o))` but would not run. Because seams are applied before the fold (section 7), this includes refit's `end_prune`, `decided_step`, `prev_prune` and `prev_margin`. Some keys are also read outside a test and stay live there: refit's `root_swap` and `prev_root_swap` (arguments of `off_root`, section 7) and identify's keyword arguments `wide_node_miqp`, `wide_node_greedy`, `node_warm`, `node_pairs` (`identify.py:240-242, 273-274`). A value would run there but not in the folded tests. Refusing all 21 keeps every row on the folded values, which are VAL0's and equal VLPE's and W0-W2's;
  - `node_threads`: it sets the process global `search.THREADS` (section 8.3); every registered arm uses 1;
  - any Settings field the generated kernel never reads (not in `KERNEL.json` `settings_read`, which the engine fills from the attribute names in the kept code).
- Any non-empty value marks the row `registered: false, dev: true`.
- Values are cast by the Settings field's annotation: `bool` (from 0/1/true/false), `int`, `float`; `int | None` (`p_s`, `identify.py:60`) also takes "none". `identify.py` has `from __future__ import annotations`, so the annotations are read as strings. (`day_replay.settings_of` casts probe_cert module attributes with `type(getattr(mod, name))(float(value))`, `day_replay.py:67`. It is not the model here: on a field whose default is None that rule raises TypeError.)
- The hook reaches the loop and first-tree Settings only. `end_val0` always runs VAL0's Settings (section 6.2).

### 4.2 Fields, values and what each reproduces

| field | value | maps to | study configuration it reproduces |
|---|---|---|---|
| `node_price` | **"general"** (default) | `node_price_from=3`, `node_gamma=0.5`, `K=9` | arm W2 (`main_cases.py:1075`): 0.5 ln(2^c - c - 2) at every node of 3 or more children (`ptid/method/search.py:321` `priced`, applied at `:343`) |
| | "wide" | `node_price_from=0`, `node_gamma=0.5`, `K=9` | arm W1 = VLPE = D (`main_cases.py:1073`); also VAL0's rule |
| | "none" | `node_gamma=0.0`, `node_price_from=0`, `K=9` | arm W0 (`main_cases.py:1074`) |
| `reselect` | **"every"** | `reselect_every=True` | VLPE / W*; S0's arms C and D (`leader_fixed.py:590`) |
| | "conditional" | `reselect_every=False` | VLP, VAL0; S0's arms A and B. The gate is `identify.py:253` `(added or st.reselect_every) and st.select` |
| `polish` | **"loop"** | `loop_polish=True, end_polish=False` | VLP / VLPE (`main_cases.py:1066`); the polish in the loop (`identify.py:438-446`) |
| | "after" | `loop_polish=False, end_polish=True` | VAL0: one polish at 1e-3 after the loop (`node_probe2.py:373-376` `end_margin`) |
| `day_end` | **"dual"** | T_N^0 and T_L^0 through the loop, lower raw H kept, tie to N | `leader_fixed.py --dual --arms D [--loop-arm W2]` (`leader_fixed.py:639-737`) |
| | "single" | T_N^0 alone through the loop (dual start off) | S0's end rule A (with "conditional") or C (with "every") on given data only (check 6). No Options value reproduces an S0 row: S0 ran on VAL0's fixed days (VAL0's starts and day, data rebuilt by `probed_data`), while here reselect and polish also set Algorithm 1's start and so the day. So "single" is never registered. |
| | "val0" | kernel `probe_cert.day_end` with **VAL0's Settings always** (whatever the other options): End Climb on all data, then refit with the leader kept by rule B (margin 0), leader polish at m, no root swap or prune | VAL0's day end (`probe_cert.py:1147-1160`, `node_probe2.py:463-539`). Every study x5 row ran it with ST = VAL0 (`day_replay.py ... --arm VAL0`, `phaseOPT.sh:76`, `phaseW.sh:88`; `day_replay.py:100-102`; `main_cases.py:1751`) |
| `climb` | **"D3"** | `start_climb=False, switch_climb=False` | S8 arm D3; OPT |
| | "D1" | `start_climb=True, switch_climb=False` | S8 arm D1 |
| | "D0" | `start_climb=True, switch_climb=True` | VAL0's day; D (the W1 chain) |
| `penalty` | **"p2"** | `price=("p2", eta_hours)` | `PTID_PENALTY=p2`, with `PTID_ETA_HOURS=24x` at the rung and unset at x+0 (P2 protocol; `phaseOPT.sh:26, 31`) |
| | "orig" | `price=("orig", None)` | the method's price p_s ln N / 2 - lam (`model.py:58-64`); the W1 chain ran it without an eta (`phaseW.sh:37`) |
| | "bic" | `price=("bic", None)` | arm BIC of the P2 study |

**Settings construction.** Every option-owned field is applied with `dataclasses.replace` on one base:

```python
BASE: dict  # VLPE's identify.Settings fields that differ from Settings() defaults, as a literal
def settings(o) -> Settings          # Settings(**BASE) + the option-owned fields + o.settings
def first_settings(o) -> Settings    # replace(settings(o), reselect_every=False)
                                     #   (job_dual's st[False] for first_tree, leader_fixed.py:664, 670-671)
def climbs(o) -> tuple[bool, bool]
def price(o, eta_hours) -> tuple[str, int | None]   # (o.penalty, eta_hours if o.penalty == "p2" else None)
```

- `BASE` is VLPE's non-default fields at 8190842 (`main_cases.arm_settings(limits("mid"))["VLPE"]`). Check 3 compares the full `asdict` with the study arms.
- VLPE is VAL0 plus three fields (`main_cases.py:1063-1069`). The options therefore switch back to VAL0's Settings exactly.
- Settings fields that only a dropped branch uses still exist as Settings fields, so `asdict` stays comparable.
- `price()` passes `eta_hours` only under p2. The Model ignores it under orig and bic (the guard and the eta are inside the p2 block, `model.py:170-174`), and the W1 chain's records hold `eta_hours` None.

### 4.3 Node price default (decided)

The default is **`node_price="general"`** (W2). **Decided by the user** in the OPT registration: "General price, but remember to leave a switcher for No node price" (main repo `EXPERIMENTS.md:4777-4778`). `phaseOPT.sh` runs W2.

- The switches `"none"` (W0) and `"wide"` (W1, D) are kept.
- The W pilot's W0 and W2 chains were stopped at 14:13 ("Stop W0 and W2"). Only W0's 8+0 rows (16 of 16) and W2's 8+0 rows (14 of 16) are kept, both under `PTID_PENALTY=orig` (`EXPERIMENTS.md:4729-4730`; `phaseW.sh:37`).
- OPT-W0 (OPT with W0 in place of W2) was registered at 15:37 UTC, before any OPT-W0 row, after OPT's 6+0 loss on M1_1 s81 (W2's node price turned away a true line); the user: "ok, remember to test W0" (`EXPERIMENTS.md` at 83b3561, 4834-4851; `phaseW/phaseOPTW0.sh`). Its rows enter the `REGISTERED` table (4.6) and check 8g once they exist.
- So there is no registered verdict between the three yet. The default does not wait for one.

### 4.4 Presets

| preset | node_price | reselect | polish | day_end | climb | penalty | study configuration |
|---|---|---|---|---|---|---|---|
| **OPT** (default) | general | every | loop | dual | D3 | p2 | OPT (`phaseW/phaseOPT.sh`, `phaseOPT2.sh` on 8190842) |
| OPT-W0 | none | every | loop | dual | D3 | p2 | OPT-W0 (registered 2026-12-17 15:37 UTC, before any row; `phaseW/phaseOPTW0.sh` on 8190842: arm W0, `PTID_PENALTY=p2`, `START_CLIMB=0,SWITCH_CLIMB=0`, `leader_fixed --dual --arms D --loop-arm W0`). The W pilot's W0 8+0 rows ran orig: they are D + `node_price=none` (4.6). |
| D | wide | every | loop | dual | D0 | orig | OPT's control: the W pilot's W1 chain (`EXPERIMENTS.md:4785-4787`) |
| D3 | wide | every | loop | dual | D3 | orig | the D + D3 pilot (branch `exp/dd3_pilot_20261217`) |
| P2 | wide | every | loop | dual | D0 | p2 | the P2 study's arm P2 (`P2/PROTOCOL.md`) |
| VAL0 | wide | conditional | after | val0 | D0 | orig | VAL0, the frozen `standalone/` |

A preset is only a starting point. Whether a run is registered is decided by the table in 4.6, not by the preset name.

### 4.5 Constants (folded, not options; recorded in every row)

| constant | value | source |
|---|---|---|
| `K` | 9 | `identify.py:45` |
| node price gamma | 0.5 | arm D, `main_cases.py:949` (`node_gamma=.5`), carried into VLPE (`:1069`); `identify.py:62` is the field (default 0) |
| `DUAL_TIE` | 1e-9 | `leader_fixed.py:591` |
| `M` (margin) | 4.6 | `node_study.py:36` |
| `p_s` | 2 | make_topo SWITCHES model P_S (`make_topo.py:78`) |
| `lam` | 1.96 | `identify.py:43` |
| budget (homes, cap_hour, cap_day, value) | (12, 2000., 30000., 20000.) | the OPT day's budget comes from `day_replay.case_rows`' fixed `budget=dict(homes=12., cap_hour=2000., cap_day=30000., value=20000.)` (`day_replay.py:190`), set by `settings_of` -> `main_cases.probe_settings` (`day_replay.py:58-61`; `main_cases.py:1738-1742`). `phaseOPT.sh`'s `--budget` goes only to `main_cases.py run`, which ignores it (`main_cases.py:1438`). The frozen standalone: `standalone/alg2.py:41` |
| psi | 20000 / M | `node_probe.py:43-44` (`PS = ProbeSettings(psi=VALUE/M)`) with the VALUE FIX; read by probe_cert's order MIQP (`probe_cert.py:703, 711`), probe_order_exact (`ps.psi`) and `node_probe.choose_order` |
| `HOMES` | 12 | `probe_order_exact.py:27` (the one the day reads, `probe_cert.py:739`); `node_probe2.HOMES` is read only by the dropped v1 day |
| `PREV_POLISH` | M | FIX on `node_probe2.py:427`; as `probe_settings` sets it (`main_cases.py:1756`) |
| certificate / day seconds | 60 | `node_probe2.py:73`, `probe_cert.py:258` |
| `ORDER_SECONDS` | 20 | `probe_cert.py:115` |
| `ORDER_GAP` | 0.01 | `probe_cert.py:114` |
| `LEAD_MARGIN = SWITCH_MARGIN` | M | `probe_cert.py:146, 138` |
| `CLIMB` | 10 | `probe_cert.py:131` |
| `END_CLIMB` | True | `probe_cert.py:222` (folded); val0 end only |
| `search.THREADS` | 1 | `search.py:23`; `core.reset()` sets it, `first_tree` sets it from `node_threads` (`identify.py:343`) |

Settings limits are taken from `BASE`: first tree 900 s, node MIQPs 240 s, and so on.

### 4.6 Registered rows (`opt/options.py` `REGISTERED`)

`registered()` of earlier drafts is replaced by a table. Its key is **(effective options digest, point)**; its value names the study rows.

- `effective(o, point)`: the resolved Options with `climb` and `day_end` set to None when k = 0 (they are not used at x + 0). So D and D3 at x + 0 share one entry; P2 at x + 0 differs from both in `penalty` and has its own.
- `digest()`: sha256 of the sorted JSON of `asdict(effective(...))`, first 12 hex digits. The output file name uses the digest of the full options (5.3), so distinct runs never share a file.
- `registration(o, point) -> {registered, study, files, rev, machine, reading, dev}`. Any non-empty `o.settings` gives `registered: false, dev: true`.
- The table is built in code from (Options, points) entries; the digests are computed at import. Seed 81, the 16 dev cases, unless said.

| options (effective) | points | study rows | revision, machine | reading |
|---|---|---|---|---|
| OPT | 8+0, 6+0 | `~/runs/W/d8_OPT_s81.jsonl`, `d6_OPT_s81.jsonl` (`arms.W2`) | 8190842, server | exact where proved |
| OPT | 5+0 | `~/runs/W/starts_OPT_s81.jsonl` (`splits['1'].start`) | 8190842, server | exact where proved |
| OPT | 5+1 | start: `starts_OPT_s81`; hours: `x5_OPT_s81` (`days[0]`, hours only: its end is VAL0's); end: `end_OPT_s81.json` | 8190842, server | hours: 9.3; end: exact where proved, tolerant on M cases |
| OPT + `day_end=val0` | 5+1 | `starts_OPT_s81` + the whole `x5_OPT_s81` day row (hours and VAL0's end) | 8190842, server | as above |
| OPT-W0 | 8+0, 6+0, 5+0, 5+1 | `~/runs/W/d8_OPTW0_s81.jsonl`, `d6_OPTW0_s81.jsonl` (`arms.W0`), `starts_OPTW0_s81`, `x5_OPTW0_s81` (hours), `end_OPTW0_s81.json`; wrong-cert output in `chain_OPTW0_s81.log` (registered at 83b3561, `phaseW/phaseOPTW0.sh`); pinned at step 6 when the rows exist | 8190842, server | as OPT |
| OPT-W0 + `day_end=val0` | 5+1 | `starts_OPTW0_s81` + the whole `x5_OPTW0_s81` day row; pinned at step 6 when the rows exist | 8190842, server | as OPT |
| D (also D3 at x+0, whose effective options equal D's there) | 8+0, 6+0, 5+0, 5+1 | the W1 chain: `~/runs/W/d8_W1_s81`, `d6_W1_s81`, `starts_W1_s81`, `x5_W1_s81` (hours), `end_W1_s81.json`; wrong-cert output in `chain_W1_s81.log` | 8190842, server | as OPT |
| D + `day_end=val0` | 5+1 | `starts_W1_s81` + the whole `x5_W1_s81` day row | 8190842, server | as OPT |
| D + `node_price=none` | 8+0 | `~/runs/W/d8_W0_s81.jsonl` (16 rows, `arms.W0`; orig) | 8190842, server | exact where proved |
| D + `node_price=general` | 8+0 | `~/runs/W/d8_W2_s81.jsonl` (14 of 16 rows, `arms.W2`; orig) | 8190842, server | exact where proved |
| VAL0 | 8+0, 6+0, 5+0 | VA's phase O rows (starts `starts_o_VA_*`), the same search and end steps (`EXPERIMENTS.md` at 6099c6b, 3791-3793) | phase O code, server | tolerant (cross-revision) |
| VAL0 | 5+1 | A days: `~/runs/R/r3_K100_s81` (A half only); M days: `P0/m_VAL0_s81.jsonl` (d4dcee6) | before 8190842 | tolerant (cross-revision) |
| VAL0 + `climb=D3` | 5+1 | S8's `phaseS/d3_s81.jsonl` (server `~/runs/S2`), from VAL0's starts, `--arm VAL0` | dc8faa7, server | tolerant (cross-revision) |
| VAL0 + `climb=D1` | 5+1 | S8's `phaseS/d1_s81.jsonl` | dc8faa7, server | tolerant (cross-revision) |
| D3 | 5+1 | the D + D3 pilot's rows (branch `exp/dd3_pilot_20261217`, PC); file names pinned at step 6 | PC | tolerant (cross-machine) |
| P2 | 8+0, 6+0, 5+0, 5+1 | the P2 study's arm P2 rows of seed 81 (PC; names as `P2/PROTOCOL.md` section 4: `p2_P2_8d_s81`, `starts_P2_s81`, `x5_P2_s81`, `end_P2_s81.json`); pinned at step 6 | cf9eb02, PC | tolerant (cross-machine) |

Not registered at any point: `day_end="single"`; `polish="after"` with the dual or single end; `climb="D1"` outside the VAL0 preset; any k >= 2 with D's in-day end (the study never ran D for k >= 2, 6.4); any `dev` row. These run, but their rows carry `registered: false`.

---

## 5. Data flow and entry points

### 5.1 Points

`Point(x, k)` parses `"x+k"`, with 1 <= x and 0 <= k and x + k <= 8.

- The case is always built with **days = x + k**.
- The passive part is the first `24x` hours.
- `eta_hours = 24*x if k > 0 else None`; `price()` passes it only under p2 (4.2).

| point | case days | Algorithm 1 data | price |
|---|---|---|---|
| 8+0 | 8 | all 192 h | (kind, None): eta from all hours |
| 6+0 | 6 | all 144 h | (kind, None) |
| 5+0 (alone) | 5 | all 120 h | (kind, None), equal to 120 because T = 120 |
| 5+k | 5+k | start on the first 120 h; then k probing days | ("p2", 120) for every Model of the rung: start, every hour, every day end, later days; (orig/bic, None) |

**Synthetic feeders** are not prefix-stable: `node_study.loads` draws `f.hours + 24` hours (`node_study.py:186-199`). So the start of a 5+1 run is computed on the 6-day case, never on a separate 5-day case. That is what `day_replay starts --days 6` does.

**Main cases** are prefix-stable (`main_cases.py:132` DATA_HOURS = 216), so "5+0 alone" equals the 5+1 start there. `table` takes 5+0 from the 5+k rows' `start`, as the study does.

### 5.2 `run_point` (`opt/run.py`)

```python
from . import alg1, cases, certify, core, options, records
from . import day as dayend        # NOT `day`: the loop below must not shadow the module

def run_point(cid: CaseId, point: Point, o: Options) -> dict:
    core.reset()                                   # per job: section 8.3
    f = cases.case(cid, days=point.x + point.k)
    sim = core.Simulator(f)
    data = sim.hours(0, 24*point.x)
    eta_hours = 24*point.x if point.k else None
    with core.Capture("start") as cap:
        fit = alg1.algorithm1(data, o, price=options.price(o, eta_hours))
        cert = certify.certificate(fit.model, fit.tree, f)     # (o, summary), 6.5
    row = records.head(cid, point, o, f, eta_hours)            # includes row["days"] = []
    row["start"] = records.fit_record(fit, cert, f, cap)
    tree = fit.tree
    for d in range(1, point.k + 1):
        data, tree, drow = dayend.run_day(f, sim, data, tree, 24*(point.x + d - 1), d, o, eta_hours=eta_hours)
        row["days"].append(drow)
    row["final"] = records.final(f, tree, row)      # MAST first, then paths, behind cabinets, F1, extra; certs
    row["solver"] = records.solver_summary(row)     # proved / stopped by stage; "inconclusive" flag
    return row
```

**`algorithm1`** (`opt/alg1.py`):

```python
@dataclass
class Fit:
    tree: list[tuple[int, ...]]     # refit's lines over the model's leaves (leaf n = the unmetered load)
    model: object
    H: float
    moves: int
    gate: dict                      # search_of(LAST_SEARCH)["gate"]
    stop: str                       # search_of(LAST_SEARCH)["stop"]
    passes: list                    # search_of(LAST_SEARCH)["passes"], whatever the polish option
    trace: dict                     # LAST_REFIT
    seconds: float

def search_of(last_search) -> dict:
    """refit's search as node_probe2.LAST_SEARCH holds it ([identify's output, its seconds, its solves], set by
    refit before its end steps): {gate, load: gate["load"], stop, passes: the per-pass summary of out["rounds"],
    seconds}. Read right after refit returns (algorithm1, end_val0), before any certificate."""

def algorithm1(data: dict, o: Options, *, price: tuple[str, int | None]) -> Fit:
    """kernel node_probe2.refit(data, st=settings(o), price=price), prev=None:
    identify (first tree + passes), model_of(gate), finish (polish 1e-3 when polish == "after",
    none when "loop"). This is exactly the study's start (day_replay start_job, day_replay.py:129-165).
    The study's 8+0 / 6+0 rows come from main_cases.one, which reaches the same tree by another path
    (model from model_of's gate before identify, builder trees first, finish gated by
    `ends and st.wide_node_miqp`, prune and decided off; main_cases.py:1095-1222). Check 5 runs both."""

def loop_from(model, start, o: Options) -> dict:
    """leader_fixed.refine (leader_fixed.py:616-636): identify.passes(model, list(start), [], st);
    X = canonical(X); H = float(core.score(model, X)); per-pass summary (pass_log); node solves
    (search.SOLVES slice); seconds.
    H is the raw score on the end's first_tree Model (node_study.score = crit * N / 2,
    node_study.py:299-301), unrounded. It includes the line price (p2's beta with eta from the first
    24x h under OPT; orig's under D). It never includes the W node price w(c): the node price enters
    line generation only (EXPERIMENTS.md W audit, 4679-4688).
    With polish == "after": then finish(..., margin 1e-3, root_swap=False), unregistered for the dual end."""
```

### 5.3 CLI (`opt/cli.py`; run as `python -m opt` with cwd `standalone_opt/`)

```
python -m opt run --case M2p:81:0 --point 5+1 [--preset OPT] [--set node_price=none ...]
                  [--set-setting field=value ...] [--out results/OPT] [--force]
python -m opt plan --preset OPT --seeds 81 [--layouts A1,...] [--draws 0,1] [--pool dev]
                   --points 8+0,6+0,5+1 [--ablate node_price,climb,...] [--out DIR]
python -m opt show-config [--preset OPT] [--set ...] [--point 5+1] [--all]
python -m opt table DIR [--against DIR2] [--points 8+0,6+0,5+0,5+1]
python -m opt check [--quick | --pc | --server --study-rows ~/runs/W] [--gates DIR --expect N]
```

**Case ids.** `CaseId(layout, seed, draw, pool="dev", hidden=())` is written `"M2p:81:0"`. With a hidden load it is `"M2p:81:0:board:0.10:homes"`. The default case set equals `phaseOPT.sh`'s dev set: LAYOUTS_A + LAYOUTS_M (8 layouts) x draws (0, 1) x seed 81 = 16 cases.

**`run`:**
- one job per process;
- sets `OMP_NUM_THREADS`, `MKL_NUM_THREADS`, `OPENBLAS_NUM_THREADS` to 1 before numpy is imported (as `standalone/run_case.py`); this is on check 2's allow-list;
- writes one file `DIR/<case>__<point>__<digest>.json` atomically (temp file then rename), with the digest of the full options;
- is idempotent: an existing file with the same `key` is skipped unless `--force`;
- needs no worker pool, so no environment inheritance;
- exit code 0 for done or skipped, 1 for an error (traceback written to `<file>.err`).

**`plan`:**
- prints one `run` command per line, so the server's slot scheduler can use it (flock with `SLOTS`, as `phaseOPT.sh`), or `xargs -P`;
- `--ablate a,b` emits, for each named option, every non-default value with all else at the preset (one at a time);
- no other grids are built in; explicit `--set` lists cover them;
- after every 5+k plan, the queue runs `check --gates DIR --expect N` (the participants and switch checks), as the registered chain does (`phaseOPT.sh:77-78`).

**`show-config`** prints the resolved options; the loop and first-tree Settings (asdict diff to `Settings()`); the end_val0 Settings when `day_end="val0"`; the price rule per stage for the point; the climbs; the end rule and tie; the constants; the registration (4.6); the kernel hash.

**`table`** (MAST first, as the accuracy tables rule requires):
1. per point and case: MAST, right path %, behind cabinets %, F1, extra lines, then certified, wrong (row) and full-check wrong;
2. the solver table: node MIQPs proved / stopped, stopped gaps in H vs m, order MIQPs stopped per day;
3. `x+k` vs `(x+k)+0` case by case (5+1 vs 6+0), better / worse / equal by MAST and net meters;
4. with `--against`: case by case vs another directory (for example the study rows converted, section 9).

Every accuracy number, on the opt side and on every study side, is computed from the trees with one function, `records.accuracy` (5.4). The table never reads a study row's own accuracy fields (for example `meas` of the end json, which uses another convention).

### 5.4 Record (one JSON per job)

```text
schema        "opt-row/1"
key           {case, point, options_digest}
case          {layout, seed, draw, pool, hidden, days, n, hours, pf, feeder: feeder_dict(f)}
point         "5+1", x, k, eta_hours
options       asdict(Options) resolved; preset name or null; options key string; digest; effective digest
registered    registration(o, point) (4.6): {registered, study, files, rev, reading, dev}
settings      {loop: asdict(settings(o)), first: asdict(first_settings(o)),
               end_val0: asdict(settings(PRESETS["VAL0"])) when day_end == "val0", else null}
climbs        {start_climb, switch_climb}
end_rule      {day_end, dual_tie: 1e-9, val0: {end_climb, prev_polish, margin: 0, settings: "VAL0"} | null}
world         the dict run_switches builds for `world` (probe_cert.py:1107-1111), read from the kernel's
              households and node_probe.PS: {kind: "menus" (the folded WORLD), share, battery_share, battery,
              export_auth, load, defer, rebound, sizes, prices}. households.kind_of reads it (households.py:130-133);
              without it the study's tools would assume "flat"
constants     section 4.5 values read back from the kernel modules at run time
                (CAPS, PS.psi, probe_order_exact.HOMES, PREV_POLISH, SECONDS, ORDER_SECONDS, ORDER_GAP,
                 LEAD_MARGIN, SWITCH_MARGIN, CLIMB, M, search.THREADS)
start         {tree, H, moves, load: model.leaves > f.n, gate, stop, passes, trace: LAST_REFIT,
               accuracy, certificate: summary (6.5), outcome: o, price: price_record(fit.model), solver, seconds}
days[]        day rows (section 6.3); head() creates the empty list
final         {tree, accuracy (MAST first), certificate summary}
solver        {by_stage: {stage: {proved, stopped, max_gap_H, stopped_gaps_H}}, orders: {optimal, time_limit},
               log_full: bool, inconclusive: bool}
seconds, host, python, gurobi, kernel {study_rev, sha256}, commit (git rev-parse HEAD of the checkout, read only)
```

**Price records.** `price_record(model) = {kind: model.penalty, eta_hours: model.eta_hours, eta, beta, alpha, N, T, leaves}`. Each stage's record is read from that stage's Model:
- the start: `fit.model`;
- each day's hours: the hour-24 Model of `probe_day` (`probe_cert.py:1036`), which seam S5b stores in the kernel global `probe_cert.DAY_MODEL` (section 7). It is outside `targets`, which checks 6 and 8 compare for identity;
- each day end: the end's Model (first_tree's for dual and single, refit's for val0).

**Tree convention.** `records.accuracy(f, tree)` converts a tree with `labels.grouping` (`labels.py:24-27`): leaf n taken out, then groupings of fewer than 2 or of all n meters dropped. This is `main_cases.one`'s convention (`main_cases.py:1184`). It differs from `standalone/cases.meters_only` (`standalone/cases.py:48-50`, which keeps an all-n grouping) and from `leader_fixed.meters` (`leader_fixed.py:87-89`, which keeps one-meter groupings). With the load modelled at the PCC (`lines_of([..., tuple(range(n))], n+1)`, `identify.py:172`) meters_only would give lower F1, 0 right paths and one extra line for the same tree; with a kept line {i, n}, leader_fixed.meters would count meter i's path wrong. The record names the convention (`accuracy.convention = "grouping"`). The truth is read through `node_study.truth(f)` and `node_study.root_lines(f)` (`node_study.py:133-149`), which answer for main cases (their methods) and synthetic feeders alike; right paths use `main_cases.right_paths`' formula (`main_cases.py:1458-1464`) and MAST uses `mast.metrics` (`:1467-1472`) on that truth, because main_cases' own two functions call `f.truth()` and fail on synthetic feeders. The certificate fields come from the kernel's `outcome`, whose `meter_lines` keeps groupings of 2 or more meters (`node_probe2.py:194-202`), as the study rows do.

---

## 6. D's day end inside the day (`opt/day.py`)

### 6.1 `run_day`

```python
def climbs_of(entries) -> dict:                    # probe_cert.py:1174-1175's formula
    return dict(n=len(entries), max_passes=max((p for p, _ in entries), default=0),
                limit_hit=sum(1 for p, mv in entries if p >= core.CLIMB and mv), passes=[p for p, _ in entries])

def run_day(f, sim, data, tree, first_hour, d, o, *, eta_hours) -> tuple[dict, list, dict]:
    price = options.price(o, eta_hours)
    start_climb, switch_climb = options.climbs(o)
    core.CLIMBS.clear()                            # probe_cert.CLIMBS, as probing_day does (probe_cert.py:1168)
    core.DAY_MODEL.clear()
    passive = {k: v[:first_hour - 24*(d - 1)] for k, v in data.items()}   # the rung's passive history
    with core.Capture(f"day{d}.hours") as hours:
        data, log, targets, lead = core.probe_day(
            f, sim, data, tree, first_hour, core.SECONDS, (), None,
            price=price, start_climb=start_climb, switch_climb=switch_climb)
    targets["climbs"] = climbs_of(list(core.CLIMBS))          # the hours' climbs only, read right here
    day_price = records.price_record(core.DAY_MODEL[0])
    with core.Capture(f"day{d}.end") as endcap:
        if o.day_end == "val0":
            end = end_val0(f, data, lead, price)
        else:
            end = end_dual(f, data, targets["lead_tree"], o, price, dual=(o.day_end == "dual"))
    switches = dict(start_climb=start_climb, switch_climb=switch_climb,       # what probe_day received
                    penalty=records.penalty_of(passive, price))                # as day_replay.penalty_of
    return data, end.tree, day_row(f, d, log, targets, end, hours, endcap, day_price, switches)
```

- `passive` is the first 24x hours of the rung (for day d, `first_hour - 24(d-1)` = 24x). `records.penalty_of(passive, price)` reproduces `day_replay.penalty_of` (`day_replay.py:70-75`): `{kind, eta_hours, eta = information_ratio(P[:h], Q[:h])}` with `h = eta_hours or len(P)`. It computes eta under every kind, as the study does.
- The study counts `targets.climbs` after its day end (`probe_cert.py:1173-1175`), so every study x5 row includes the VAL0 end's End Climb (`probe_cert.py:1157` -> `climb` -> `CLIMBS.append`, `:814`): a D3 day there has `climbs.n = 1`. The opt reads `CLIMBS` right after `probe_day` (hours only) and records the val0 end's climb under `end.climb` (6.2). The mapping to the study is stated in 9.3.
- The solvelog is never cleared between the hours and the end; each `Capture` keeps its own slice. This differs from `probing_day`, which clears `solvelog.LOG` before the end (`probe_cert.py:1172`) and so loses the hours' solves.

### 6.2 The day ends (`leader_fixed.job_dual`, `leader_fixed.py:639-737`, re-expressed)

```python
DUAL_TIE = 1e-9

def tree_key(tree) -> tuple:                       # leader_fixed.key (leader_fixed.py:82-84)
    return tuple(sorted(tuple(C) for C in core.canonical(tree)))

@dataclass
class End:
    tree: list[tuple[int, ...]]    # the kept tree, lines over the end model's leaves
    model: object                  # the end's Model: first_tree's (dual, single) or refit's (val0)
    certificate: tuple             # certify.certificate(model, tree, f) = (o, summary), computed once (6.5)
    record: dict                   # the `end` field of the day row

def choose(rn: dict, rl: dict | None, dual: bool) -> str:
    return "L" if dual and rl["H"] < rn["H"] - DUAL_TIE else "N"      # leader_fixed.py:697

def end_dual(f, data, lead_tree, o, price, *, dual: bool) -> End:
    t0 = time.perf_counter()
    model, gate, pool, N0, first, _ = core.first_tree(
        data["P"], data["Q"], data["Y"], data["V0sq"], data["Ppcc"], data["Qpcc"],
        options.first_settings(o), price=price)                              # leader_fixed.py:670-671
    first_s = time.perf_counter() - t0
    N0 = core.canonical(N0)
    L0 = core.canonical(core.on_leaves([tuple(C) for C in lead_tree], model))   # leader_fixed.py:686
    rn = alg1.loop_from(model, N0, o)
    rl = None                                                                # "single": L is not run
    if dual:
        rl = (dict(rn, shared=True) if tree_key(L0) == tree_key(N0)
              else dict(alg1.loop_from(model, L0, o), shared=False))         # leader_fixed.py:691-692
    path = choose(rn, rl, dual)
    kept = rl if path == "L" else rn
    cert = certify.certificate(model, kept["tree"], f)                       # leader_fixed.certs, full check
    inpool = set(core.canonical(pool))
    H = lambda X: float(core.score(model, X))
    st = options.settings(o)
    return End(tree=kept["tree"], model=model, certificate=cert, record=dict(
        rule=o.day_end, path=path, kept=(path == "L"), H=kept["H"], H_N=rn["H"], H_L=rl and rl["H"],
        identical=rl is not None and tree_key(rn["tree"]) == tree_key(rl["tree"]), shared=rl and rl["shared"],
        load=gate["load"], gate=gate,
        start=dict(identical=tree_key(L0) == tree_key(N0), L0_outside_pool=sum(C not in inpool for C in L0),
                   L0_lines=len(L0), N0_lines=len(N0), H_N0=H(N0), H_L0=H(L0)),
        first=dict(status=first.get("status"), seconds=first_s, pool=len(inpool)),
        runs=dict(N={k: v for k, v in rn.items() if k != "tree"},
                  L=rl and {k: v for k, v in rl.items() if k != "tree"}),
        trees=dict(N=rn["tree"], L=rl and rl["tree"], N0=N0, L0=L0),
        price=records.price_record(model), certificate=cert[1],
        loop_rule=dict(node_gamma=st.node_gamma, node_price_from=st.node_price_from, K=st.K),
        seconds=time.perf_counter() - t0))
```

**Which H.** Every H here is the raw, unrounded score `float(core.score(model, canonical(X)))` on the end's first_tree Model, as `refine` computes it (`leader_fixed.py:633`). The comparison never adds the W node price w(c) or the deletion refund: "the day end's lowest H" compares raw H (the W audit, `EXPERIMENTS.md:4679-4688`, at 4681-4683). The record keeps H unrounded; the study's `why` and `start` round to 3 decimals (`leader_fixed.py:700, 707-708`), its `runs` do not (`:709-710`).

**Order of steps.** The dual end is: first tree on all data, then T_N^0 and T_L^0, then each through the loop (N before L, as in the study), then the lower raw H (tie keeps N), then the full certificate check of the kept tree.

**`end_val0`:**

```python
def end_val0(f, data, lead, price) -> End:
    t0, n0 = time.perf_counter(), len(core.CLIMBS)
    st = options.settings(options.PRESETS["VAL0"])           # ALWAYS VAL0's Settings (dev hook not applied)
    tree, model, moves, kept, climbed = core.day_end(f, data, lead, core.SECONDS, [], st=st, price=price)
    search = alg1.search_of(core.LAST_SEARCH)                # refit's search, read before the certificate
    cert = certify.certificate(model, tree, f)
    return End(tree=tree, model=model, certificate=cert, record=dict(
        rule="val0", kept=kept, moves=moves, climbed=climbed, climb=climbs_of(list(core.CLIMBS)[n0:]),
        load=search["load"], gate=search["gate"], stop=search["stop"], passes=search["passes"],
        search_seconds=search["seconds"],
        trace=dict(core.LAST_REFIT), settings="VAL0", price=records.price_record(model),
        certificate=cert[1], seconds=time.perf_counter() - t0))
```

- Under VAL0 (`loop_polish` False) refit's `LAST_REFIT["new"]` holds no `stop` or `passes` (`node_probe2.py:496-502`); the search's stop reason ("round limit" or "stable", `identify.py:410, 468`) and passes are only in `LAST_SEARCH[0]` (`:489`), which `day_end` leaves as refit set it (nothing runs after refit there, `probe_cert.py:1159-1160`). So the val0 record reads them through `search_of`, and the search-stopped counts can be made for val0-end rows and for the OPT, OPT-W0 and D + `day_end=val0` anchors. The study's x5 rows store `end_trace` = LAST_REFIT plus the end's solve log (`probe_cert.py:1176`), not LAST_SEARCH, so their val0 ends have no stop reason or passes to compare; their stopped solves are counted from that solve log.
- Every study x5 row ran this end with ST = VAL0, whatever the start arm (`day_replay.py ... --arm VAL0`; `day_replay.py:100-102` sets `refit_arm`, then `settings_of` -> `main_cases.py:1751`). So OPT, OPT-W0 or D with `day_end="val0"` at 5+1 reproduce the registered x5 rows in full (hours and end), a second anchor for check 8 (4.6).
- The undecided list is always empty: the decided step is folded off (section 8.1).

### 6.3 Day row

`day_row` builds the fields of `probing_day`'s day dict (`probe_cert.py:1178-1191`). The key order is the study's except where `end` goes: the study has `end_trace` between `kept` and `undecided` (`:1179-1180`), while the opt writes `end`, `price`, `switches` and `solver` after `hourly`. Rows are compared by key, so the order changes no comparison. The fields:
- `day`; then the `outcome` fields of the kept tree on the end's model, taken from `End.certificate[0]` (the one `outcome` call, 6.5);
- `targets`: probe_day's targets with `climbs` of the hours only (6.1). `targets.climbed` is not set (the study sets it from its val0 end, `:1173`; the opt keeps the val0 end's climbed tree under `end.climbed`);
- `moves`, `kept`, `undecided`: for val0, refit's `moves` and `kept`; for dual and single, `moves = []` (no polish after the loop; the loops' polish moves are in `end.runs`), `kept = (path == "L")`; `undecided = []` always;
- `cost` (`DEVICE_CNY * len(devices)` included, `probe_cert.py:104, 1181`), `settled`, `hours`, `homes`, `kwh`, `kwh_delivered`, `fuse_cut`, `rivals`;
- `hourly` with the study's rounding (`probe_cert.py:1189-1191`): `[dict(e, cost=round(e["cost"], 1), order={i: round(a*BASE_KW, 6) for i, a in (e["order"] or {}).items()}) for e in log]`. So `order` is in kW to 1e-6, and an hour without an order has `order == {}`. The participants check and `rebuild_day` read this form;
- then `end` (6.2), `price` (the hour-24 model's record), `switches` (the climbs probe_day received and `penalty`, 6.1) and `solver` (hours and end captures, separately).

`end_trace` is replaced by `end`.

### 6.4 Differences from the after-day study chain, stated

1. **Data.** The study's end replays the day's logged orders (`probed_data` -> `rebuild_day`, `leader_fixed.py:668`; `probe_cert.py:1048-1064`). The opt uses the day's live data.
   - A set (`Households`): the replay is bit-identical. `Households.snap` restores the exact offer (`households.py:243-252`), and the live order is an exact offer.
   - M set (`Rooms`, 8 of the 16 dev cases; `main_cases.py:605-611`, `der="mg_balanced"`) and flat worlds (synthetic feeders such as SMOKE, `households.py:103-105, 139-140`): `Flat.snap` returns the order unchanged (`households.py:165-166`; Rooms inherits it). So the replay delivers the orders as logged, rounded to 1e-6 kW (`probe_cert.py:1189-1190`). P, and through it Y, V0sq and Ppcc, differ by up to about 5e-7 kW per ordered meter-hour. In Rooms the room clip is also off in the replay (`hold_room = False`, `probe_cert.py:1054`; `households.py:187, 197`); it acts only on an order above the room, which the participants check rules out.
   - Nothing else differs: pf, the households' state, the per-quarter-hour fuse and import cut and the meter noise are recomputed by the same `world.deliver` and `Simulator.hours`.
2. **No `logged` tree.** check (a), `deletions` and `H_logged` are dropped: they compare with a VAL0 end that the in-day run does not perform.
3. **Certificates.** The study certifies only arms whose meters differ from the x5 row's tree (`leader_fixed.py:729-735`; `meters()` drops leaf n). The opt always certifies the kept tree. Where they agree on meters, the study holds no certificate of D's tree (9.4, 8b).
4. **Chaining.** With k >= 2 the next day starts from the kept tree. Its T_L^0 is that day's own `lead_tree`. **The study never ran D for k >= 2** (job_dual reads `S["days"][0]` only, `leader_fixed.py:665`), so those rows are `registered: false` (Q4).
5. **Combinations the study never ran.** `polish="after"` with `day_end` dual or single applies the 1e-3 polish after each path's loop; this is unregistered.
6. **Climbs.** The study's `targets.climbs` includes the val0 end's End Climb; the opt's holds the hours only (6.1).
7. **Log-only hourly keys.** The study module has `AIM_LOG = True` (`probe_cert.py:247`), and neither `probe_settings` nor `day_replay` changes it. So every study hourly entry carries `toward` (hour 0 and after each rebuild) and `closed` (`probe_cert.py:967-970`). The kernel folds AIM_LOG off (as make_topo; `check_equivalence.py:35` LOG_ONLY), so the opt's entries do not. No decision reads them (`truth_direction`, `:864-888`, only logs). `phi_off` (`:1012-1020`) needs PHI off and never appears (PHI = True, `:189`).
8. **Processes.** The study's ends ran in `ProcessPoolExecutor` workers that can run several rows (`leader_fixed.py:766-768`). No numeric state persists across rows there, so this changes no row.

### 6.5 The certificate contract (`opt/certify.py`)

`certificate(model, tree, f)` follows `leader_fixed.certs` (`leader_fixed.py:111-120`) exactly:

```python
def certificate(model, tree, f) -> tuple[dict, dict]:
    o = core.outcome(model, tree, f, core.SECONDS)             # node_probe2.outcome, 60 s
    lines, false = false_cabinets(f, tree)
    full = certify_all(model, lines, false, f.n, core.SECONDS) if false else []
    return o, dict(certified=int(sum(o["certified"])), found=int(sum(o["found"])), wrong=int(o["wrong"]),
                   false_cabinets=len(false), full_wrong=sum(x["decided"] for x in full),
                   full=[x for x in full if x["decided"]])
```

- `false_cabinets` and `certify_all` are copied statement for statement from `wrong_cert_check.py:59-68, 80-87`, except their in-body imports (`from ptid.method.sets import canonical`, `from ptid.runs.probe_cert import cabinet_lines`, `from ptid.runs.node_study import truth`, `:62-64`; `from ptid.runs.node_probe2 import certify`, `:81`): these are dropped and the names become `core.canonical`, `core.cabinet_lines`, `core.truth` and `core.certify`, so `opt/core.py` stays the only kernel importer (section 2; check 2 (f)). `lines = canonical(tree)`; `false` maps each false cabinet line's **meter grouping** to its line (`probe_cert.cabinet_lines`, over the tree's leaves with leaf n when it holds it). So two cabinet lines with the same meters (with and without leaf n) collapse to one, and `false_cabinets` counts groupings.
- `certify(model, lines, L, f.n, 60)` gets the line L with leaf n. Each `full` entry is `{line: the grouping, size, decided, node, node_gap, meter_gap}`, with the gaps rounded to 2.
- `full` keeps decided entries only. False lines over n/2 meters are certified twice, in `outcome`'s `extra_big` (`node_probe2.py:211-217`) and in the full check; this is not deduplicated.
- `day_row` and `fit_record` reuse `o`. There is one `outcome` per tree, so a time-limited row never holds two different certificate results.

---

## 7. P2 plumbing (eta hours explicit)

`price = (kind, eta_hours)` is a plain tuple that the driver passes to every Model of a job. There is **no environment read**.

**Order of application.** The engine applies, in `copied()`: read the file, LF line ends, rename `ptid.` to `kernel.`, then the FIXES (exact text after the rename, each found exactly `count` times), then the SEAMS (exact text within their scope, each found exactly `count` times; the engine records the file offset and length of every replacement as it applies it, in application order, for check 1's inverse). Then the fold runs (to a fixed point), then the trim. So the fold sees seamed text and can rewrite parts of it. That is intended: after S4 turns refit's `ST` into `st`, `fixed()` (`make_topo.py:192`, `st.<name>` in a test) folds refit's tests on `st.end_prune`, `st.decided_step`, `st.prev_prune` and `st.prev_margin` (FOLDS.md lists them). `st.root_swap` and `st.prev_root_swap` stay live: they are call arguments, not tests. SEAMS.md states this order.

**Seam scopes.** `"module"` (top-level text of the file), `"func:<name>"` (a top-level def) and `"method:<Class>.<name>"`. A seam is `Seam(id, file, scope, old, new, count, why)`.

**Seams in the kernel** (exact text, expected counts, listed in `kernel/SEAMS.md`):

| # | file / scope | change |
|---|---|---|
| S1a | `method/model.py`, module | delete the `PENALTY` and `ETA_HOURS` environment reads with their comment lines and the validation (`model.py:35-44`); count 1; a pure deletion (empty new text), inverted by position in check 1 (b) |
| S1b | `method/model.py`, `Model.__init__` (`model.py:149`) | signature `..., pq_sigma=.005, *, p_s=None, price):`; first statement `PENALTY, ETA_HOURS = price`; then `if PENALTY not in ("orig", "bic", "p2"):` with `raise ValueError(f"price kind must be orig, bic or p2, not {PENALTY!r}")` (moved from `:43-44` and reworded: the old message holds `PTID_PENALTY`, which check 2 forbids); after `self.eta = None` (`:169`) add `self.eta_hours = ETA_HOURS` (logging only). Lines 168-176 then read the locals (`:168, 170-173, 175, 176`), unchanged in text. The study's guard stays: under p2, `T < ETA_HOURS` raises (`:171-172`). |
| S2 | `runs/node_study.py`, `func:model_of` (`node_study.py:289-296`) | `(data, lam=1.96, load=None, *, price)`; the `Model(...)` call (`:296`) gets `price=price` |
| S3 | `method/identify.py`, `func:first_tree` (`:338`) and `func:identify` (`:302`) | add keyword-only `price` to both; the `Model(...)` call at `:353` gets `price=price`; identify's `first_tree(...)` call (`:318`) gets `price=price` |
| S4 | `runs/node_probe2.py`, `func:refit` (`:463`) | signature `..., search=None, *, st, price):`. Then, inside the def: `ST.` -> `st.` (count 19, 5 of them in the docstring), `ST)` -> `st)` (count 2: `identify(..., ST)` at `:484` and `end_margin(ST)` at `:504`), `(ST:` -> `(st:` (count 1, the docstring at `:464`): every one of refit's 22 `\bST\b` tokens (16 in code, 6 in the docstring). Then `data["Qpcc"], st)` -> `data["Qpcc"], st, price=price)` (count 1, `:484`) and `model_of(data, load=out["gate"]["load"])` -> `model_of(data, load=out["gate"]["load"], price=price)` (count 1, `:491`). Without the `end_margin(ST)` change make() would not stop: `mentions()` records a bare name only when the file imports it or binds it at top level (`make_topo.py:429-430, 436-442`), and once the FIX deletes `ST = settings(SHORT)["D"]` (`:74`) a leftover `ST` is neither, so make() writes it silently and refit raises NameError at its first call. Only check 2 (b)'s AST audit (no `ST` Name node) catches it before a run. Without that FIX the module ST (SHORT's arm D, `end_polish` True) would silently polish at 1e-3 after the loop under `polish="loop"`. |
| S5 | `runs/probe_cert.py`, `func:probe_day` (`:891`) | signature `..., world=None, *, price, start_climb, switch_climb):`; the 4 `model_of` calls get `price=price` (`model_of(data)` count 1 at `:902`, `model_of(data, load=True)` count 1 at `:904`, `model_of(data, load=load)` count 2 at `:936, :1036`); `climb_it=START_CLIMB)` -> `climb_it=start_climb)` (count 1, `:911`); `climb_it=SWITCH_CLIMB)` -> `climb_it=switch_climb)` (count 1, `:945`) |
| S5 | `runs/probe_cert.py`, module | delete `:819-823` (the S8 comment and `START_CLIMB = True`, `SWITCH_CLIMB = True`); count 1; a pure deletion, inverted by position in check 1 (b). TOPO keeps them as live module globals (`standalone/topo/runs/probe_cert.py:423-424`, used at `:485, :504`); they were never make_topo switches. |
| S5b | `runs/probe_cert.py`, module and `func:probe_day` | add after `CLIMBS = []` (`:818`) the statement `DAY_MODEL = []      # opt (log only): the day's last Model (after hour 24), for its price record`; in probe_day, after the hour-24 statement (`:1036`) add `    DAY_MODEL[:] = [model]`. The anchor is the two-line text as S5 leaves it, `    model, _ = model_of(data, load=load, price=price)\n    H = {k: score(model, T) for k, T in trees.items()}\n` (4 spaces; the same call at `:936` has 8 spaces and another next line); count 1 each. Nothing in `targets` changes. |
| S6 | `runs/probe_cert.py`, `func:day_end` (`:1147`) | signature `..., undecided=None, *, st, price):`; `model_of(data)` (`:1153`) and `model_of(data, load=True)` (`:1155`) get `price=price`; the `refit(...)` call (`:1159`) gets `st=st, price=price` |

FIX and SEAM old texts are written as they stand after the rename: a text with a module path reads `kernel.`, not `ptid.` (for example `from kernel.runs.node_pipeline import SHORT`).

**Where eta_hours is set: only in `run_point`** (through `options.price`).
- Under p2, `24*x` for k > 0, for every stage: the start (T = 24x), each hour of each day (T = 24x ... 24(x+d)), each day end.
- `None` for k = 0, which means all hours of that model; and `None` under orig and bic.

**Recorded per stage:** `price_record(model)` (5.4): the start's Model, the hour-24 Model of each day (`probe_cert.DAY_MODEL`, S5b), the end's Model. Each day also records `switches.penalty` as `day_replay.penalty_of` does (6.1).

**Tested:** eta is identical across all stages of one rung under p2 (start, `DAY_MODEL`, end). It depends only on `P[:24x], Q[:24x]`, which no probing hour changes. Under orig and bic, `model.eta` is None and `eta_hours` None.

**Interface for later studies.** The tuple can carry any eta rule through the API, for example `eta_hours=24*(x+d-1)`, without a new option.

---

## 8. What is folded, dropped, or kept as logs

### 8.1 Folded (the KERNEL profile, `gen/profiles.py`)

**SWITCHES** are the same as `standalone/make_topo.py:66-80`, except:
- `runs/probe_cert.py` `ATTACH=False` (the frozen standalone has True). Attached lines come only from probe_day's `attached` argument (`probe_cert.py:908`), passed unchanged to every rebuild (`:944-945`); the opt passes `()`. The undecided lines that would feed it come only from refit's decided step, `decided(model, tree) if DECIDED and ST.decided_step else (tree, [])` (`node_probe2.py:511` for the new tree, `:528` for the previous leader), and `decided_step` is False in XD and in every later arm (`main_cases.py:989`). In the KERNEL both tests fold to `(tree, [])` because S4 makes them `st.decided_step` before the fold (section 7); TOPO keeps `if True and ST.decided_step` (`standalone/topo/runs/node_probe2.py:337`), live but False at run time. So the attached-question code is dead, and folding it changes no output: `targets["attached"]` (`:1041`) is `[]` and `attached_status` is `[]` with ATTACH on or off. Check 6 compares `targets.attached == []` on both sides.
- `START_CLIMB`/`SWITCH_CLIMB` were never make_topo switches. TOPO keeps them as module globals (True). KERNEL deletes them, and the two `climb_it` arguments come from S5's `start_climb` and `switch_climb`.

Unchanged and still folded: WEIGHTS, PI, KAPPA, A_R, PHI, STAKES, STEADY, NEW_LINES, END_CLIMB=True, ADDITIONS, KAPPA_HALF, DEVICES=0, AIM_LOG=False (log only, 6.4), HALF_GAP=True, RANDOM=None; node_probe2 DECIDED, KEEP_BETTER, PRUNE_DAYS, DEVICES, BACKOFF, MOVES_FIRST, ORDER_RULE; main_cases PRUNE/DECIDED; model P_S=2; households WORLD="menus".

**SETTINGS** are `make_topo.py:86-90` **minus `loop_polish` and `end_polish`**, which stay live (the polish option). `reselect_every` is not folded there either; it stays live. The other 21 booleans keep their VAL0 values, which equal VLPE's: no decided step, no root swap or prune for a new tree or the leader, `prev_margin=False`, `select_loop`, `until_stable`, `wide_node_miqp`, `node_swap`, `node_warm`, and so on. With seams before the fold they also fold in refit (unlike TOPO, where refit read them as `ST.<name>`, `make_topo.py:83-85`). The fold acts only inside tests, so the keys read as call arguments stay live attribute reads, in TOPO and KERNEL alike: refit's `root_swap` and `prev_root_swap` (`off_root`, `node_probe2.py:505, 522`) and identify's `wide_node_miqp`, `wide_node_greedy`, `node_warm`, `node_pairs` (`identify.py:240-242, 273-274`). The dev hook refuses all 21 (4.1).

**FIXES** (exact text after the rename, each found exactly once; the engine counts with `s.count(old) == 1` before replacing, where make_topo's `copied()` only tested `old in s` and replaced every occurrence, `make_topo.py:98-101`):
- `cases/paths.py` OUTPUTS: `standalone_opt/results`; `cases/edp.py` OUT: `standalone_opt/data/edp_profiles.npz`; `runs/main_cases.py` PV_DIR: `standalone_opt/data/pvgis_oviedo_2019`, and the `feeder_` branch removed (as `make_topo.py:52-59`; its old text reads `from kernel.runs.feeder_case import feeder_profiles`). No environment variable is used.
- `runs/node_probe2.py`: `CAPS = {ARM: (150., 2000.)}` becomes `(2000., 30000.)` (`:71`); `PREV_POLISH = 1e-3` becomes `M` (`:427`); delete `ST = settings(SHORT)["D"]` (`:74`) and the imports `from kernel.runs.node_pipeline import SHORT` (`:62`) and `from kernel.runs.node_roots_e2e import settings` (`:64`). Then `node_pipeline.py`/`node_roots_e2e.py` leave the kernel unless another kept definition imports them. KERNEL.json lists the kept and dropped files, and the list is pinned after the first review.
- No FIX on `KEEP_MARGIN`: after S4 and the fold, refit's `margin = KEEP_MARGIN if st.prev_margin else 0.` (`:529`) becomes `margin = 0.`, so KEEP_MARGIN has no reader and is trimmed (and not recorded).
- `runs/node_probe.py`: `VALUE = 2000.` becomes `20000.` (`:43`). `PS = probe.ProbeSettings(psi=VALUE/M)` (`:44`) then has psi = 20000/M at import, as `probe_settings` builds it (`main_cases.py:1742`; its price scale is 1 without switches, `:1769-1771`). `households.prices` reads only `node_probe.PS.price_up/price_down` (`households.py:60-63`), which do not depend on VALUE.

These budget FIXES replace `alg2.configure`'s and `main_cases.probe_settings`' runtime assignments (`standalone/alg2.py`; `main_cases.py:1725-1771`). Every other value `probe_settings` sets is covered: HOMES = 12 is the module default (`probe_order_exact.py:27`); WEIGHTS, DEVICES, WORLD, SHARE and the price scale equal the module defaults with no switches; KEEP_BETTER, PRUNE_DAYS, DECIDED and ORDER_RULE are folded (True, True, True, "shortlist"); `node_probe2.AGG_SHARE` is read only by the dropped v1 day. The kernel has no `configure`.

### 8.2 Dropped (not reached by `opt/`, `checks/` or `tests/`, trimmed)

- `main_cases.one`, `arm_settings`, `limits`, `probe_settings`, `own_first`, `prune`;
- `probe_cert.probing_day`, `split_rung`, `head`, `run_switches`, `rises`;
- `node_probe2.one`, v1 `probe_day`, `decided`, `KEEP_MARGIN`, `HOMES`;
- the ladder and E15 feeder code;
- the random baseline (RANDOM None);
- AIM_LOG branches; decided step; prune; attached questions.

Every run-time reader of `node_probe2.ST` (refit's, now `st`; `probe_cert.head`; `run_switches`) is gone. The audit requires zero `ST` Name nodes in the kernel (AST, so docstrings do not count; S4 rewrites refit's docstring anyway).

The study scripts (`day_replay.py`, `leader_fixed.py`, `wrong_cert_check.py`, `participants_check.py`, `phaseOPT.sh`) are not copied. About 100 lines of their logic are in `opt/day.py`, `opt/certify.py`, `opt/run.py`, `opt/records.py` and `checks/gates.py`.

### 8.3 Kept as logs (unchanged statements)

- `identify.pass_log` and W's node-gain log (`search.py:324-335` `note`, called at `:354, :383, :421`, stored as `info["node_gains"]` at `:422`): what each generation scan saw before the price;
- `node_probe2.LAST_REFIT`, `LAST_FINISH`, `LAST_SEARCH`;
- `probe_cert.CLIMBS` (`targets.climbs`, `end.climb`);
- `probe_cert.DAY_MODEL` (S5b);
- the hourly log entries, including `entry["solver"]`, the order MIQP status (`probe_cert.py:1024`);
- `solvelog.LOG` (tree, node, local, bounds; status 9 = stopped, `solvelog.py:50-69`);
- `search.SOLVES` (`search.py:24-37`).

**Process-global state and its handling:**
- `core.reset()` at the start of each job: clears `solvelog.LOG`, sets `solvelog.STAGE[:] = ["other", None]`, clears `search.SOLVES`, `probe_cert.CLIMBS`, `probe_cert.DAY_MODEL`, `node_probe2.LAST_REFIT/LAST_FINISH`, sets `node_probe2.LAST_SEARCH[:] = [None, 0., []]`, and sets `search.THREADS = 1`. `search.THREADS` (`search.py:23`, read by every node MIQP at `:42`, including the day's `node_label` at cabinet lines and new lines, `probe_cert.py:284, 314`) is set only by `identify.first_tree` (`identify.py:343`) and is otherwise never reset. It is harmless at `node_threads=1`, which every arm uses and the dev hook enforces (4.1); the reset also covers check processes that run several settings, or a `probe_day` with no `first_tree` before it.
- `Capture` records the log index at entry and slices at exit.
- `solvelog.MAX = 100000` truncates silently (`solvelog.py:22, 52-53, 66-67`). `Capture` sets `log_full=True` when `len(LOG) >= MAX`, and the row is then `inconclusive` for its solver claims.

---

## 9. Equivalence proof plan

### 9.1 Oracle

`checks/oracle.py` runs the study side in a subprocess:
- `PYTHONPATH` = the 8190842 tree extracted by `gen/source.extract`;
- the environment = `os.environ` **with every `PTID_*` removed**, then set explicitly (`PTID_PENALTY`, `PTID_ETA_HOURS`, `PTID_P_S=2`). This fixes the frozen checker's inheritance (`standalone/check_equivalence.py:80`). One function of `oracle.py`, `child_env(kind, eta_hours)`, builds it; it is the only code in `checks/` that touches `os.environ`, and it is on check 2 (c)'s allow-list.
- **One subprocess per (kind, eta_hours) pair.** `model.py` reads the environment once at import (`model.py:35-41`), and `Model.__init__` reads the module globals at call time (`:168-176`); checks 4 and 5 vary the price, so "per check" is not enough. Every oracle result carries `model.penalty` and `model.eta`, so a wrong price is visible.
- It sets the study's module state the way the study does: `main_cases.probe_settings(BUDGET, (), arm)` for budget, ST and caps; `probe_cert.START_CLIMB`/`SWITCH_CLIMB` as day_replay's `settings_of` does (`day_replay.py:63-67`).
- For check 6's dual and single ends, the oracle is fed the opt's own day data (the arrays P, Q, Y, V0sq, Ppcc, Qpcc, written to an .npz) and its `targets.lead_tree`, not `probed_data` (SMOKE is a flat world, whose replay differs by the order rounding, 6.4). There it runs `identify.first_tree(..., replace(arm, reselect_every=False))`, then `leader_fixed.refine` for N, then for L (or shares N when the keys are equal), then the rule text of `leader_fixed.py:697`. The hours of these cases run `probe_cert.probe_day`, which sets no `targets["climbs"]`; the oracle clears `CLIMBS` before it and applies `probing_day`'s formula (`probe_cert.py:1174-1175`) right after it, so its climbs hold the hours only, as the opt's do.
- On the server, the oracle is `~/Topo_W/topology_study`, verified clean at 8190842 (as `phaseOPT.sh`'s W_COMMIT check).

### 9.2 Checks

| check | what | switch settings covered | where; one process on this PC (estimates, to be measured at step 7) |
|---|---|---|---|
| 0 | Engine faithful. TOPO takes FILES, DRIVERS, FIXES, SWITCHES, SETTINGS and PACKAGE_DOC from the **extracted** 8190842 `standalone/make_topo.py`; src = the extracted `ptid/`, here (the drivers' root) = the extracted `standalone/`; root = a temp dir T, dst = T/topo, folds_path = T/FOLDS.md (beside the package, as make_topo's `HERE/"FOLDS.md"`, `:583`), docs off (no SEAMS.md or KERNEL.json). TOPO does not use make_topo's own `SRC`, `DST`, `HERE` (`make_topo.py:29-30`). Imported from the extracted copy they point into the extracted tree (`HERE = Path(__file__).resolve().parent`); only the working-tree copy's would point at the repository, where make()'s `shutil.rmtree(DST)` (`:536-537`) and `HERE/"FOLDS.md"` (`:583`) would delete and rewrite the frozen `standalone/topo` and turn the CRLF blob of `standalone/FOLDS.md` into LF. The engine asserts that every write lands under T. Compare the file set and bytes of T/topo/** and T/FOLDS.md, and nothing else, with the `git show 8190842:topology_study/standalone/...` blobs, LF-normalised (make_topo writes FOLDS.md with `Path.write_text`, CRLF on Windows: `make_topo.py:583-589`) | none | PC, under 1 min |
| 1 | Kernel regenerated byte for byte from 8190842 equals the committed `kernel/`. Statement identity (check_same_code logic, `check_equivalence.py:105-136`) between kernel and `fold(seam(fix(copied)))`. **Seam audit** (check_same_code alone compares against the same engine's output, so it would not see the seams), per file, with the replacement spans the engine records (section 7): (a) align the top-level statements of `fix(copied)` and `seam(fix(copied))` by `ast.dump` (difflib, order kept). Every statement without an equal partner must overlap a recorded span (the old text's on the unseamed side, the new text's on the seamed side), and every seam must have such a statement on one side. This needs no bound name, so it covers the deleted validation `if PENALTY not in ...: raise` (`model.py:43-44`) and the pure deletions (S1a, `model.py:35-44`; the S5 module seam, `probe_cert.py:819-823`), whose empty new span touches no seamed statement and whose old span covers the deleted ones. After the fold and trim, the aligned untouched statements are kept or dropped alike and fold to equal dumps. (b) The inverse is applied by position, not by text search: in reverse application order, replace each recorded span (checked to hold the seam's new text, empty for a deletion) with the seam's old text; the result must equal `fix(copied)` byte for byte. A text search would be undefined for an empty new text and ambiguous wherever the new text also occurs elsewhere in the scope | none | PC, under 1 min |
| 2 | Static audit (AST) of kernel, opt, checks and tests. (a) Every call of `Model` as a bare Name (not `gp.Model(env=env())`, of which the kept kernel has several: `builders.py:88`, `miqp.py:50, 160`, `model.py:245`, `search.py:116, 195`, `probe_order_exact.py:329`, `probe_cert.py:690`), and every call of `model_of`, `first_tree`, `identify`, `refit`, `probe_day`, `day_end`, passes `price=`. If the trim keeps a bare `Model(` call that no seam covers (the study has others, for example `main_cases.py:711, 1135` and `method/probe.py:86`), step 5 adds a seam for it or shows that its definition is dropped. (b) No module-level binding of `PENALTY`, `ETA_HOURS`, `START_CLIMB`, `SWITCH_CLIMB` or `ST` in any kernel module; no attribute access of these names (for example `model.PENALTY`); no global Load of them outside `Model.__init__`, where `PENALTY, ETA_HOURS = price` binds them as locals (allowed). No `ST` Name node anywhere. (c) No `.environ` attribute and no `getenv` call except the allow-list, identified by statement, not line number: identify's `setdefault` loop (`identify.py:19-20`), node_study's (`node_study.py:21-22`), probe_order_exact's forced "1" (`probe_order_exact.py:16`), opt/cli.py's thread setting, and `checks/oracle.py`'s `child_env()`, which copies `os.environ`, drops every `PTID_*` and sets the three it needs for the study subprocess (9.1). Tests change the environment only through pytest's `monkeypatch.setenv` (test_price), which (c) does not match. (d) No `PTID_` substring in any kernel or opt file. (e) Every kernel attribute that opt, checks and tests use exists in the generated kernel: every `core.<name>` and `core.<module>.<attr>` is mentioned in `core.py` and resolves (11.4). (f) No file of opt, checks or tests except `opt/core.py` imports `kernel`, at any depth (imports inside function bodies included) | all | PC, seconds |
| 3 | Settings equality: `asdict(settings(o))` == `asdict(arm)` in the oracle for OPT/W2, W0, W1=VLPE, VLP, VAL0, and `first_settings` == `replace(arm, reselect_every=False)`; `settings(PRESETS["VAL0"])` == the oracle's VAL0 (end_val0). Also, for every preset, the 21 KERNEL SETTINGS keys of `settings(o)`, `first_settings(o)` and the end_val0 Settings equal the folded values (check 1 already compares the fold with the arms VAL0, VLP, VLPE, W0, W1 and W2 at 8190842, and that no option-owned field is folded) | node_price x3, reselect x2, polish x2 | PC, under 1 min |
| 4 | Price equality: kernel `Model(..., price=(k, h))` vs the oracle's `Model` under `PTID_PENALTY=k, PTID_ETA_HOURS=h` (one oracle subprocess per pair), on F12 and F28 data; eta, beta, alpha, N compared with `==`. k in {orig, bic, p2}; h in {None, 48, 120}. Under p2, h > T (120 on F12's 72 h) raises ValueError on both sides. Under orig and bic, h > T does not raise, and eta is None on both sides: (orig, 120) and (bic, 120) on F12 are must-not-raise cases | penalty x3, eta rule | PC, under 1 min |
| 5 | Algorithm 1. (a) `algorithm1` vs the oracle's `node_probe2.refit` with ST = arm on **F12**, **FL**, **F28**; settings: OPT, then each single flip from OPT (node_price wide, none; reselect conditional; polish after; penalty orig, bic), plus D and VAL0: 9 settings x 3 feeders x 2 sides. (b) On F12 and FL, also the oracle's `main_cases.one(f, "mid", 60., arms=(arm,))`, the path of the registered d8/d6 rows (`main_cases.py:1095-1222`), for OPT (W2 under p2), D + none (W0), D (W1) and VAL0: the meter-grouping tree, H, found and certified compared with `algorithm1` + `certificate`. `main_cases.one` reads `f.truth()` and `f.root_lines()` as methods (`:1096-1097`), which the synthetic `Feeder` lacks (in `node_study` they are functions, `:133-149`), so the oracle wraps F12 and FL in a subclass whose two methods return `node_study.truth(f0)` and `node_study.root_lines(f0)`, computed once on the original, unwrapped `Feeder` or `LoadFeeder` instance f0 (built from the same arguments), never on the wrapper itself: both functions dispatch on `hasattr(f, "truth")` and `hasattr(f, "root_lines")` (`node_study.py:136, 146`), so a wrapper method that called them on itself would recurse forever | node_price, reselect, polish, penalty | PC for F12 and FL (est. 30-90 min); F28 on PC only if one F28 pair takes under 5 min, else server; est. 1-3 h in all |
| 6 | Probing day on **SMOKE** as 2+1 (eta_hours 48): hours and end vs the oracle. Hours: `probe_day` with the same climbs and price. Ends: dual and single (oracle fed the opt's day data and lead_tree, 9.1), val0 (oracle: `probing_day` with ST = VAL0). Cases: climb D3, D1, D0 x day_end dual; day_end single and val0 at D3; reselect conditional with dual. Hourly entries are compared without `toward`, `closed` and `phi_off`. `targets.climbs`: on the dual and single cases the oracle side is `probe_day` (no end climb; climbs computed right after it, 9.1), compared with the opt's exactly, nothing dropped; on the val0 case the oracle side is `probing_day`, mapped as in 9.3 | climb x3, day_end x3, reselect with the end | PC, est. 1-2 h |
| 7 | Rung k = 2 on SMOKE as 1+2: val0 vs the oracle's `split_rung(f, 2)` (exact; each day is a `probing_day`, so `targets.climbs` per day as in 9.3); dual: day 1 vs the oracle exactly, day 2 by self-consistency (its start tree is day 1's kept tree; its L0 is day 2's lead_tree; eta identical) | chaining, eta over days | PC, est. 30-60 min |
| 8 | Server, seed 81, the 16 dev cases (section 9.4) | all four parts against registered rows | server, est. 5-10 h wall on 48-62 slots (8g included) |

**Feeders** (`checks/feeders.py`):
- **F12** = `Feeder(**FEEDER)`: 12 meters, 72 h (`check_equivalence.py:214-248`).
- **F28** = `Feeder(blocks=14, per=2, shared=(0,3,5,9), r_shared=.012, excitation=.32, hours=192, seed=5)`: an 11-child root, so "wide" and "general" both charge there and differ at the narrow nodes.
- **FL** = `LoadFeeder(**FEEDER, hidden=LOAD)`: the unmetered load gate.
- **SMOKE** = `alg2_smoke.FEEDER` (`blocks=6, per=2, shared=(0,2,3), r_shared=.012, excitation=.32, hours=72, seed=3`; the same feeder as F12), `LOAD=(1, .10)`, budget (12, 2000, 30000, 20000).

### 9.3 Exact vs tolerant

**Exact** is required when all of these hold:
- both sides run on the same machine and Python environment (Topo310 on the PC, Topo311 on the server), with gurobipy 13.0.0 and the same Gurobi Threads;
- **every captured solve on both sides is proved**: tree/node/local/bounds status 2 in the LOG and SOLVES slices, order MIQP `"optimal"`, certificate node scans proved;
- both sides ran on the same data: not an M-set or synthetic end compared with a study end on replayed data (6.4: the 1e-6 kW order rounding).

Then the following must match, and **any difference is a FAIL**:
- identical canonical trees;
- |H difference| <= 1e-9 (on unrounded H; the study's rounded fields within 5e-4, 9.4);
- identical hourly leaders, orders (dict equality to 1e-9) and costs;
- identical certificate fields;
- identical `targets` (questions, lines, attached == []).

**Fields left out or mapped** before any comparison with study rows:
- hourly entries: drop `toward`, `closed` and `phi_off` (log only, AIM_LOG; 6.4);
- `targets.climbs`, on a `probing_day` side only (the study's x5 rows, check 6's val0 oracle, check 7's `split_rung` days): it counts the val0 End Climb as its last entry, and it stores only `n`, `max_passes`, `limit_hit` and `passes`, not each entry's moved flag (`probe_cert.py:1174-1175`; `limit_hit` counts entries with `p >= CLIMB` **and** a move). Against the opt's hours-only `targets.climbs`: `n - 1`, `passes[:-1]` and `max(passes[:-1], default=0)` are compared exactly; `limit_hit` exactly when `passes[-1] < CLIMB` (the end entry cannot count then), else the study's value or one less is accepted. For an opt val0 row the end climb's moved flag is known (`end.climb`), so the whole record is exact: the study's `n` = opt hours' `n` + 1, `passes` = hours' `passes` + `end.climb.passes`, `limit_hit` = hours' + `end.climb.limit_hit`, `max_passes` the larger of the two; the study's `targets.climbed` compares with `end.climbed`. A dual or single row has no counterpart for the end entry. A `probe_day` side (check 6's dual and single oracle) has no end climb and is compared exactly, nothing dropped;
- the starts' `questions` and `attached_status` (built on a separate Model, `day_replay.py:148-158`) are not reproduced.

**Tolerant** applies otherwise: time-limited solves (first tree 900 s, node 240 s, re-selection 60 s, local search 5 s doubled above 35 meters at `identify.py:195-201`, order MIQP 20 s, certificates 60 s), different machines or revisions, or replayed data. The report gives, per difference, the first stopped solve on either side in the same stage, with its gap in H and in units of m.
- A difference with no stopped solve before it in that stage is a FAIL, except as below.
- A difference with one is "explained by solver".
- **The study's x5 hours keep no node-solve log** (`probe_cert.py:1172, 1176`). An hour difference is "explained" by an order-MIQP stop (the hourly `solver` status) on either side, or a stopped solve on the opt side; otherwise it is "inconclusive (study hours unlogged)", not FAIL.
- An end difference on an M-set case with every solve proved is "data (replay rounding)", not FAIL.
- The verdict is 0 (pass), 1 (fail) or 2 (inconclusive: explained, unlogged or data differences only).

### 9.4 Server (check 8)

Before launching, go through the coordinator board (`SERVER_STATUS.md`, outside this repository). Use a new checkout `~/Topo_OPT` (with the 3 links and `setup_data.py`), and leave `~/Topo` and `~/Topo_W` untouched.

**8a. Case identity and prices** (solver-free, first).
- Feeder: at 8+0, `feeder_dict(f)` equals the d8 rows' `feeder` dict (`main_cases.py:1102`). At 6+0 and for the 5+1 case (days 6, 144 h), it equals the d6 rows' dicts. The starts and x5 rows hold only the name (`day_replay.py:190`; `wrong_cert_check.py:45-47` treats them so): compare the name, `splits['1']['hours']` (144) and `splits['1']['pf']`.
- Prices, exact float equality, by record type (the same rule under p2 and orig, so for OPT, OPT-W0 and D alike):
  - d8/d6 `penalty` `{kind, eta, beta, N, eta_hours}` (`main_cases.py:1104-1105`; `eta` is `model.eta`, None under orig and bic; `eta_hours` is the module's, None at x+0): all five fields equal the opt start Model's `price_record`.
  - starts' and x5 `penalty` `{kind, eta_hours, eta}` (`day_replay.py:114, 159`) come from `penalty_of` (`:70-75`), which computes eta under every kind. All three equal the opt day's `switches.penalty`, which `records.penalty_of` computes the same way on the same passive hours (the start's data are the day's passive history). Against the opt start's `price_record`, compare kind and eta_hours, and eta under p2 only (`model.eta` is None under orig and bic).
  - end json `penalty` `{kind, eta, beta, N}` (no eta_hours, `leader_fixed.py:705`): all four equal the opt end's `price_record` (eta None on both sides under orig); under p2 its eta also equals the starts' eta.

**8b. OPT preset** at 8+0, 6+0 and 5+1 (start = 5+0) on the 16 cases = 48 jobs; plus OPT with `day_end=val0` at 5+1 = 16 jobs. Sources in `~/runs/W` (8190842):
- 8+0/6+0: `d8_OPT_s81`, `d6_OPT_s81`, `arms.W2` (tree as groupings, found, certified, extra_decided, stop, passes, node_solves, load_modelled).
- 5+0: `starts_OPT_s81` `splits['1'].start` (outcome fields, moves, end_trace, penalty).
- 5+1 hours: `x5_OPT_s81` `days[0]` (hourly and the day fields), hours only for the dual row; the whole day row (hours, VAL0's end, outcome) for the val0 row.
- D's end: `end_OPT_s81.json`. For |H diff| <= 1e-9 read `runs['N:every']['H']` and `runs['L:every']['H']` (unrounded); `why[*]['H']` and `start['H_*']` are rounded to 3 decimals (`leader_fixed.py:700, 707-708`) and are compared within 5e-4. Path `why['D']['path']`; tree `trees['D']` (lines with leaf n). Accuracy is recomputed from `trees['D']` with `records.accuracy`, never read from `meas`.
- Certificates of D's tree: `outcomes['D']` of the end json where present. The study certifies an arm only when its meters differ from the x5 tree (`leader_fixed.py:729-735`). Elsewhere it holds no certificate of D's tree; then the x5 row's outcome fields (VAL0's tree on refit's model of the live day data) are compared only when the opt's kept line set (with leaf n) equals that row's `tree`. Otherwise the case is "not comparable", not FAIL.
- Wrong-certificate checks: the study's are step logs that print pooled tallies and WRONG lines, with no per-case file (`wrong_cert_check.py:188-201`): `opt2_wrong_d86.log` (d8 and d6) and `opt2_wrong_x5.log` (the x5 rows' VAL0-end trees, not D's). Compare pooled false / wrong per point and the WRONG lines only. The d8/d6 check certified the grouping tree on `model_for(data, lines, n, load_modelled)` (`wrong_cert_check.py:96-103`): where `load_modelled` is True that moves the load to the root, so those cases are "not comparable".

**8c. D preset** vs the W1 chain (`d8_W1_s81`, `d6_W1_s81`, `starts_W1_s81`, `x5_W1_s81`, `end_W1_s81.json`; its wrong-cert output in `chain_W1_s81.log`), 48 jobs; plus D with `day_end=val0` at 5+1 vs the whole `x5_W1_s81` day rows, 16 jobs. Same rules as 8b.

**8d. VAL0, three-way anchor.** The exact anchor is the frozen standalone (`standalone/run_all.py` at 8190842) and the opt VAL0 preset on the same machine and cases (48 + 48 jobs). The study's VAL0 rows are cross-revision and read tolerant: 8+0, 6+0 and 5+0 are VA's phase O rows; 5+1 is K100's A days (`~/runs/R/r3_K100_s81`, A half only: its M half predates the P0 fix, 333 of 728 orders at homes without a battery, `EXPERIMENTS.md` at 6099c6b, 4374) and P0's M days (`P0/m_VAL0_s81.jsonl`, d4dcee6). None of them was made at 8190842: `model.py` changed at 6a7e139 (the P2 arms) and `identify.py`/`search.py` at 8190842.

**8e.** D + `node_price=none` at 8+0 vs the 16 kept W0 rows (`d8_W0_s81`); D + `node_price=general` at 8+0 vs the 14 kept W2 rows (`d8_W2_s81`). Both ran orig (`phaseW.sh:37`); they are not OPT-W0's rows (that is 8g).

**8f.** VAL0 + `climb=D3` and VAL0 + `climb=D1` at 5+1 vs S8's seed-81 rows `phaseS/d3_s81.jsonl` and `d1_s81.jsonl` (server `~/runs/S2`, code dc8faa7, from VAL0's starts), 32 jobs: tolerant (cross-revision).

**8g. OPT-W0 preset** (registered 2026-12-17 15:37 UTC, `EXPERIMENTS.md` at 83b3561, 4834-4851; queue `phaseW/phaseOPTW0.sh`: arm W0, `PTID_PENALTY=p2`, `PTID_ETA_HOURS=120` on the rung, `START_CLIMB=0,SWITCH_CLIMB=0`, `leader_fixed --dual --arms D --loop-arm W0 --certs`) at 8+0, 6+0 and 5+1 (start = 5+0) vs `~/runs/W/d8_OPTW0_s81`, `d6_OPTW0_s81` (`arms.W0`), `starts_OPTW0_s81`, `x5_OPTW0_s81`, `end_OPTW0_s81.json` (wrong-cert output in `chain_OPTW0_s81.log`), 48 jobs; plus OPT-W0 with `day_end=val0` at 5+1 vs the whole `x5_OPTW0_s81` day rows, 16 jobs. Same rules as 8b. Run only once these rows exist; their names are pinned at step 6.

**Gates** (`checks/gates.py`, after every 5+k group, as the registered chain does):
- participants: a port of `participants_check.py` (`:26-52`) on opt rows: every order on a participant of the row's world (`world.kind`), within its room, no `room_cut`, and the expected number of rows;
- switch check: a port of `phaseOPT.sh:61-71`: every day row ran the climbs and price it claims, read from the row's `switches` (the climb arguments probe_day received, and `penalty` kind and eta_hours) and its `price` records.

**Reading.**
- The 5+1 hours are compared tolerantly. The order MIQP stops in most hours (S8 at seed 81: 182 of 192 M hours in D0; `EXPERIMENTS.md` at 6099c6b, 4648). On all 96 cases S8 found that on the 52 days where D1 = D0 by construction, D1 still differs from D0 in 3 trees, -4 certified and -4 cabinet lines, with identical tree, orders and cost on only 26 of the 52 days (`EXPERIMENTS.md` at 6099c6b, 4651-4667). So 5+1 differences within that spread are not read as effects; they are attributed through the hourly `solver` status, and "inconclusive (study hours unlogged)" where nothing explains them (9.3).
- There is no fixed bound for the in-day vs after-day end difference. S0's check (a) re-scored ONE fixed tree, the logged T_N, on the rebuilt model, and it agreed with its logged H to that log's 1e-3 rounding (`leader_fixed.py:677`; `node_probe2.py:514`; `EXPERIMENTS.md` at 6099c6b, 4563, on VAL0 days). It does not bound differences in the dual end's output trees or kept H: the search can branch differently on the replayed M data, and stopped node and local solves make the end non-reproducible. End trees and H are compared tolerantly, attributed through stopped solves (9.3).

Each check writes `results/checks/<n>.json`, and `check_opt.py` prints a summary.

**PC total**, run serially in ONE process (16 GB RAM, other sessions running): checks 0-4 under 5 min, checks 5 (F12, FL), 6 and 7 at an estimated 2-4 h. Move F28 and anything over 4 h to the server.

---

## 10. Tests (`standalone_opt/tests/`, pytest; fast unless marked `slow`)

- **test_engine.py** (the engine paths check 0 does not cover)
  - the package rename in `copied()` and `module_of()` (`kernel.` imports resolve, `topo.` ones do not);
  - FIX count: a FIX found 0 or 2 times raises;
  - Seam: each scope (module, func, method); a wrong count raises; seams run after the FIXES and before the fold (a seamed `st.<SETTING>` test is folded, an unseamed `ST.<SETTING>` is not);
  - drivers in a subdirectory (`opt/*.py`) with relative imports;
  - the docs are written after the tree: FOLDS.md at folds_path, SEAMS.md and KERNEL.json in dst only when docs are on; a write outside the profile's root raises; a TOPO-shaped profile (dst = root/topo, folds_path = root/FOLDS.md, docs off) writes nothing else under root;
  - the recorded seam spans: the positional inverse restores the pre-seam text for a replacement, a pure deletion (empty new text) and two seams in adjacent text (as S5 and S5b in probe_cert's module text).
- **test_options.py**
  - enums validated; D2 refused; the dev hook refuses every field in `DEV_REFUSED` (the six owned fields and K, the 21 SETTINGS keys, `node_threads`, fields not in `settings_read`); casting by annotation, `p_s=none` gives None;
  - presets resolve to the table in 4.4; `key()`/`digest()` are stable and order-independent; `effective()` drops climb and day_end at k = 0 only;
  - `registration()`: OPT at 8+0/6+0/5+0/5+1 registered, OPT at 5+2 not; OPT-W0 at 8+0/6+0/5+0/5+1 registered (its own rows, not the W pilot's W0 rows), at 5+2 not; D + none at 8+0 registered (W0 rows) and its digest differs from OPT-W0's (penalty); D3 at 8+0 has D's effective digest, P2 at 8+0 does not; VAL0 + D3 at 5+1 registered (S8); `day_end=single` never; any dev row never;
  - `show-config` round-trip.
- **test_settings_map.py**: each option value sets exactly its fields (diff of asdict vs BASE). VLPE to VAL0 needs only reselect "conditional" and polish "after".
- **test_price.py**
  - `Model` without `price` raises TypeError; an unknown kind raises ValueError, and its message holds no `PTID_`;
  - p2 with `eta_hours > T` raises; orig and bic with `eta_hours > T` do not;
  - eta from the first h hours equals `information_ratio(P[:h], Q[:h])`;
  - orig's alpha is bit for bit `(p_s ln N - 2 lam)/N`;
  - `options.price` passes eta_hours under p2 only;
  - setting `PTID_PENALTY=bic` in the environment changes nothing (no environment reads).
- **test_seams.py**: the check-2 static audit as a test. `kernel/KERNEL.json` file hashes match the files.
- **test_certify.py**: on a tiny fake model, a tree holding a cabinet line both with and without leaf n gives one `false` entry (keyed by grouping) and `false_cabinets` 1; `full` keeps decided entries only, gaps rounded to 2; a false line over n/2 is certified in both `outcome` and the full check.
- **test_day_end.py**: forced cases with `first_tree`, `on_leaves` and `loop_from` monkeypatched in `opt.day`:
  - **L wins**: H_L = H_N - 1e-6, so path L, `kept` True;
  - **tie**: H_L = H_N - 1e-10, so path N;
  - H_L > H_N gives N;
  - **raw, not priced**: H_L < H_N on raw H while H_L + w(c) > H_N (a stub record carrying a priced value too): path L, so `choose` reads raw H only;
  - **shared start**: `tree_key(L0) == tree_key(N0)`, so `loop_from` is called once, `shared=True`, path N; `tree_key` is day.py's, not `options.key`;
  - **single** (dual off): L is not run even when it would be lower;
  - **load leaf dropped**: a lead tree holding leaf n on a model without the load gives L0 without leaf n (real `kernel` `on_leaves` on a tiny fake model);
  - **val0 settings**: `end_val0` passes VAL0's Settings to `day_end` under the OPT and D presets and with a dev setting;
  - **climbs**: with a stubbed `probe_day` that appends 2 entries to CLIMBS and a stubbed `day_end` that appends 1, `targets.climbs.n == 2` and `end.climb.n == 1`;
  - **k = 2 chaining**: day 2 gets day 1's kept tree as `tree`, and its L0 comes from day 2's `targets["lead_tree"]` (stubbed `probe_day`).
- **test_run.py**: `run_point` with a stubbed `run_day` at k = 2 calls it twice and appends 2 day rows (no shadowing of the `day` module; `days` exists from `head()`); the eta rule per point under p2 (8+0 None, 6+0 None, 5+0 None, 5+1 and 5+2 120 for every stage) and None under orig; the climbs per enum, captured by stubbed kernel calls. Case days = x + k.
- **test_records.py**
  - a stub job writes a row with every schema field (`world`, `start.load/gate/stop/passes`, `final`, day `switches` and `price`);
  - `final()` is in records and validated;
  - options and Settings read back;
  - `hourly` rounding: cost to 0.1, order in kW to 1e-6, an hour without an order gives `{}`;
  - `accuracy`: a load-at-PCC tree (a line of all n meters without leaf n) and a kept {i, n} line give the grouping convention's numbers (no extra line, meter i's path right);
  - `solver_summary` counts proved and stopped from synthetic LOG, SOLVES and hourly entries;
  - `log_full` is set at MAX;
  - `core.reset()` clears every listed global and sets `search.THREADS = 1`.
- **test_cli.py**: `plan` lines parse and are unique; `--ablate` yields one change per line; `run` skips an existing key and `--force` reruns it; atomic write; `check --gates` on a stub row passes and fails as the ported checks do.
- **test_slow.py** (`-m slow`): OPT `run_point` on F12 at 2+0 and on SMOKE at 2+1, with the row schema validated. No study comparison here; that is checks 5-7.

---

## 11. Implementation steps (each small and checkable; commit after each on `exp/opt_standalone_20261217`)

1. **Scaffold.** Create `standalone_opt/README.md`, `requirements.txt`, `.gitignore` (results/, data/) and empty packages `gen/`, `opt/`, `checks/`, `tests/`.
   *Check:* `git diff --numstat` shows only new files.
2. **Engine copy.** Write `gen/engine.py`: all of make_topo.py:93-589 with the globals replaced by a `Profile` dataclass (`src, root` (every write lands under it), `dst` (the package dir, under root), `here` (the drivers' root), `package, files, drivers, package_doc, fixes, seams, switches, settings, folds_path` (under root), `folds_header, docs`; TOPO keeps make_topo's literal header and its `topo/:` print for check 0). `copied()` and `module_of()` take the package name; `make()` takes the drivers' root and the FOLDS path and header. Write files as LF bytes; refuse writes outside root. Write `gen/source.py` (`extract(rev)`) and `gen/profiles.py` (TOPO from the extracted tree's make_topo.py constants; importing it is side-effect free, make() runs only under `__main__`, make_topo.py:592-593).
   *Check 0 passes.*
3. **FIX count and seam mechanism.** Add the FIX count check and `Seam(id, file, scope, old, new, count, why)` with the module, func and method scopes, applied in `copied()` after the rename and FIXES, before the fold, each replacement's span recorded. Write SEAMS.md, then the docs after the tree.
   *Unit tests (test_engine.py):* a wrong count raises; seams precede the fold; the positional inverse restores the pre-seam text (deletions included); the rename and subdirectory drivers resolve.
4. **Kernel boundary first.** Write `opt/core.py`. It imports the kernel modules and mentions, as `module.attr`, every kernel name that opt, checks and tests use, because the trim follows only names imported from kernel modules and `alias.attr` on a module alias bound in the same file (`make_topo.py:436-446`), and a bare module import keeps nothing (`:503-505`). So `core.probe_cert.probe_day` in `opt/day.py` alone would be invisible. The list: `Settings`, `first_tree`, `passes`, `pass_log`, `canonical`, `solvelog.{LOG, STAGE, MAX, stage}`, `search.{SOLVES, THREADS}`, `Simulator`, `score`, `M`, `feeder_dict`, `Feeder`, `LoadFeeder`, `Model`, `information_ratio`, `line_price`, `model_of`, `labels.grouping`, `node_probe2.{refit, on_leaves, finish, outcome, certify, SECONDS, CAPS, ARM, PREV_POLISH, LAST_REFIT, LAST_FINISH, LAST_SEARCH}`, `probe_cert.{probe_day, day_end, cabinet_lines, CLIMBS, DAY_MODEL, CLIMB, DEVICE_CNY, ORDER_SECONDS, ORDER_GAP, LEAD_MARGIN, SWITCH_MARGIN}`, `node_probe.PS`, `probe_order_exact.HOMES`, `households.{SHARE, BATTERY_SHARE, BAT_KW, BAT_KWH, BAT_START, EXPORT_AUTH, LOAD_KW, LOAD_KWH, DEFER, REBOUND, SIZES, flat_rating, rating, flat_only, kind_of}`, `main_cases.{make_main, right_paths, mast_metrics}`, `mast.metrics`, `grouping_f1`, `truth`, `root_lines`, `BASE_KW`. These become the trim's reach (core.py is a driver; opt, checks and tests use only `core`).
5. **KERNEL profile.** FILES as TOPO's; drivers = `opt/*.py` (with core.py); FIXES and SEAMS S1-S6 with S5b; SWITCHES and SETTINGS per section 8. Run `python make_kernel.py` to produce `kernel/`, `FOLDS.md`, `SEAMS.md`, `KERNEL.json` (with `settings_read`).
   *Checks 1 and 2 pass.* Review the kept and dropped file list, then pin it in the profile.
6. **`opt/options.py`.** Write `BASE`, the presets, `DEV_REFUSED`, `effective()`, `REGISTERED` and `registration()` (4.6; pin the file names marked "pinned at step 6" from the server and the notes), plus `tests/test_options.py` and `test_settings_map.py`.
   *Check 3 passes* (oracle subprocess).
7. **`opt/alg1.py` and `opt/cases.py`.** Copy `standalone/cases.py`'s `case`, `readings` onto kernel; accuracy goes to records (5.4). Write `test_price.py`.
   *Check 4, then check 5 on F12* (time it; extrapolate before F28).
8. **`opt/certify.py`.** `certificate(model, tree, f) -> (o, summary)` per 6.5, with `false_cabinets` and `certify_all` copied statement for statement; `tests/test_certify.py`.
   *Check:* included in check 5 (oracle `leader_fixed.certs`).
9. **`opt/day.py`.** `DUAL_TIE`, `tree_key`, `End`, `climbs_of`, `run_day`, `end_dual`, `end_val0`, `choose`, `day_row`; `tests/test_day_end.py`.
   *Check 6.*
10. **`opt/run.py`.** `Point`, `run_point` (module imported as `dayend`); `tests/test_run.py`.
    *Check 7.*
11. **`opt/records.py`, `opt/cli.py` and `checks/gates.py`.** head (with `days = []`), fit_record, price_record, penalty_of, world, accuracy, final, solver_summary; run, plan, show-config, table, check; the two gates; `tests/test_records.py`, `test_cli.py`, `test_slow.py`.
    *Check:* `python -m opt run --case F12 --point 2+0` on the PC; the row validates.
12. **`checks/check_opt.py`.** Orchestrates checks 0-8 with `--quick` (0-4), `--pc` (0-7), `--server` (8, given `--study-rows`) and `--gates`.
    *Check:* `--quick` exits 0.
13. **Server.** After going through SERVER_STATUS.md: set up `~/Topo_OPT` and its data; preflight (pytest + `check --quick`); then check 8 on seed 81 (8a first, then 8b-8f, and 8g once the OPT-W0 rows exist; the gates after each 5+k group).
    *Check:* the check 8 report; then the case-by-case table with the solver table.
14. **Notes.** README (options table, how to reproduce OPT, D and VAL0). Registering standalone_opt runs in EXPERIMENTS.md waits for the user's word.

---

## 12. Risks and open questions for the user

**Open questions:**

- **Q1. Node price default. CLOSED (decided).** "general" (W2) is the default, with the switches "none" (W0) and "wide" (W1). The user's words: "General price, but remember to leave a switcher for No node price" (`EXPERIMENTS.md:4777-4778`). There is still no W verdict (W0 and W2 were stopped; only their 8+0 rows under orig are kept); the default does not wait for one. OPT with "none" (OPT-W0) was registered at 15:37 UTC on your "ok, remember to test W0" (`EXPERIMENTS.md` at 83b3561, 4834-4851); its rows enter 4.6 and check 8g once they exist, and its result does not change the default without your word.
- **Q2. Unregistered combinations.** These run, but their rows are flagged `registered: false` and are not read as results without your word:
  - `day_end="single"` (S0's end rule on given data only);
  - `polish="after"` with the dual or single end;
  - `climb="D1"` outside the VAL0 preset;
  - any k >= 2 with D's in-day end;
  - any row with a development setting.
  Is one-at-a-time ablation from OPT (`plan --ablate`) the first study you want, and on seed 81 only?
- **Q3. In-day vs after-day D.** The opt runs D's end inside the day. The registered OPT and D rows ran it after the day on replayed data. On the A set the replayed data are bit-identical; on the M set (8 of 16 cases) they differ by the 1e-6 kW rounding of the logged orders (6.4). No fixed bound on the end difference follows from S0 (its 0.0005 H was a re-score of one fixed tree). Check 8 compares tolerantly and attributes differences to stopped solves or to the replay rounding. Is that reading acceptable for Done 3?
- **Q4. eta for k >= 2.** The P2 protocol defines 5+1 only. The design keeps eta from the first 24x hours for all days (a fixed passive history). Confirm, or choose 24(x+d-1).
- **Q5. Frozen VAL0 reads PTID_*.** `standalone/topo/method/model.py:30-39` reads `PTID_PENALTY`/`PTID_ETA_HOURS` at import. A shell where `phaseOPT.sh` exported `PTID_PENALTY=p2` silently changes the frozen VAL0's price. The opt scrubs these in its oracle and has no environment reads. The frozen package is left as it is (it is frozen); unset `PTID_*` before running it, or say whether you want a fix there.
- **Q6. Baselines beside the proposed method.** The best builder is price-free and is in every d8/d6 row (`main_cases.py:1099`, the row's `builder_trees` and `builder_f1`), so its study rows serve OPT, D and VAL0 alike. SB is Algorithm 1 under the Model's line price (`main_cases.py:970`, `"SB": replace(D, ..., wide_node_miqp=False)`). `phaseOPT.sh` runs no SB step, and the existing SB rows are ORIG: they serve D and VAL0 only. For OPT (p2), SB beside it needs new runs under p2 at 8+0 and 6+0 (`main_cases.py run --arms SB` with `PTID_PENALTY=p2`, or an opt `--baselines` job type). Which do you want, and when?
- **Q7. Is D3 adopted? (new: S8's result on all 96 dev cases, notes 6099c6b, `EXPERIMENTS.md` 4651-4667.)** Removing the intraday Climb (D3) had no MAST effect against D0: -8 of 5976 meters, 2 better / 2 worse. R1's registered rule says "not comparable", on behind cabinets (-1.6 pt), cabinet lines (-2) and certified (-9). The same rows show repeat-run noise of this size: on the 52 days where D1 = D0 by construction, -4 certified and -4 cabinet lines. Whether D3 is adopted is your call. The design's default (`climb="D3"`) follows your definition of the optimal version ("No climb(D3) + New penalty(P2) + General/No wide nodes penalty(W)"); `climb="D0"` switches back in one option, and S8's D1/D3 rows are registered with the VAL0 preset (4.6, 8f).

**Risks:**

- **R1. Order MIQP noise.** The 20 s order solve stops in most hours on main cases, so probing days are not reproducible run to run (S8: identical tree, orders and cost on only 26 of 52 days where D1 = D0 by construction). 5+1 comparisons are tolerant and attributed to solver stops; the study's x5 hours are unlogged, so some differences stay "inconclusive".
- **R2. Cost.** D's end averages about 1027 s vs VAL0's 673 s per day (S0). The opt adds the full certificate check of the kept tree to every row (60 s node scans per false cabinet line), and check 8 adds 48 val0-end jobs (OPT, OPT-W0 and D), 32 S8 jobs and OPT-W0's 48 jobs (8g).
- **R3. Synthetic feeders are not prefix-stable** (`node_study.py:186-199`). The opt always builds the (x+k)-day case and starts on its first 24x hours; a separate x-day synthetic case would differ. Main cases are unaffected.
- **R4. Environment.** Exact checks hold only within one machine and environment (Topo310 on the PC, Topo311 on the server; gurobipy 13.0.0, which must stay). Across machines everything is tolerant.
- **R5. Kernel size.** The kernel stays about 5k generated lines; the simplification is in the folds, the trim and a small API. Folding further (for example dropping the val0 end or the climbs) would remove the VAL0 anchor and the ablation switches.
- **R6. Silent log cap.** `solvelog.MAX` truncates without notice. The opt resets the log per job and flags `log_full`.
- **R7. Source drift.** If `ptid/` moves past 8190842, the kernel stays pinned. Changing `STUDY_REV` means regenerating and rerunning checks 0-8.
- **R8. Line endings.** The repo has CRLF files (the `standalone/FOLDS.md` blob is CRLF), and `sed -i` breaks them. The engine writes LF bytes only under its profile's root, and checks 0 and 1 compare LF-normalised git blobs. Check `git diff --numstat` before each commit.
- **R9. Server.** The IP changes per start. Launch only through the coordinator board; kill only by PID; `stop_when_done.sh` stops the instance when no run is left.
- **R10. Time estimates are unmeasured.** Step 7 times check 5 on F12 first. If the PC part exceeds 4 h in one process, the rest moves to the server.
- **R11. Trim reach.** A kernel name used by opt, checks or tests but not mentioned in `core.py` is trimmed silently and fails only at run time. Check 2 (e) catches it statically.
