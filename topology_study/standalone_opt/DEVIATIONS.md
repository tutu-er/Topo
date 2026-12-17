# Deviations from DESIGN.md

Where the code needed something other than what DESIGN.md says, the code follows the code and keeps the design's
intent. One entry per deviation: file, what the design said, what the code needs, why.

## Phase 1 (section 11 steps 1-5)

1. **`requirements.txt`.** Design (section 3): "numpy, gurobipy==13.0.0 (same as standalone/requirements.txt)".
   Code: numpy, scipy, gurobipy==13.0.0, the frozen standalone's file as it is. The kept kernel imports scipy
   (`method/builders.py`, `method/mast.py`, `runs/probe_order_exact.py`), so "same as standalone" was followed.

2. **`checks/check_opt.py`, check 2 (a), the study side.** Design (9.2): price= on every call of `model_of`,
   `first_tree`, `identify`, `refit`, `probe_day`, `day_end` in kernel, opt, checks and tests. Code: `checks/oracle.py`
   is exempt (`STUDY_SIDE`). The oracle runs the pinned study's own API in its subprocess (9.1); those functions take
   no price there (the study reads it from `PTID_*`, set by `child_env()`), so the rule as written would flag every
   oracle call. The exemption is one named file; oracle.py is written at a later step.

3. **`checks/check_opt.py`, check 2 (d).** Design: "No `PTID_` substring in any kernel or opt file". Code: kernel and
   opt **Python** files. `kernel/SEAMS.md` must show every FIX's and seam's old text (section 3), and the old texts of
   S1a and of the `cases/paths.py` FIX hold `PTID_PENALTY`, `PTID_ETA_HOURS` and `PTID_OUTPUTS`.

4. **`checks/check_opt.py`, check 2 (c), opt/cli.py.** Design: "opt/cli.py's thread setting" on the allow-list,
   identified by statement. Code: the allowed statement is any inside the top-level function `set_threads` of
   `opt/cli.py` (and `child_env` of `checks/oracle.py`), since cli.py is written at step 11. The kernel's three
   allowed statements are identified by their AST (`ENV_KERNEL`), not by line.

5. **`checks/check_opt.py`, check 1 (a), "kept or dropped alike".** Design (9.2): after the fold and trim, the aligned
   untouched statements "are kept or dropped alike and fold to equal dumps". This does not hold literally: S4 and the
   fold remove refit's last readers of `decided` and `KEEP_MARGIN`, and the FIX on `ST` removes the last reader of
   `node_pipeline`/`node_roots_e2e`, so unchanged, aligned statements (`node_probe2.decided`, `KEEP_MARGIN`, two
   modules) are dropped by the trim; the design itself expects this for KEEP_MARGIN (8.1). Implemented: the alignment
   of fix(copied) and seam(fix(copied)) by `ast.dump`, every unpartnered statement under a recorded span, every seam
   over an unpartnered statement, the positional inverse, and check_same_code's statement identity of every kernel
   statement with fold(seam(fix(copied))) in order (which covers what the trim keeps).

6. **`gen/profiles.py`, seam ids.** Design (section 7): seams S1a, S1b, S2-S6, the S5 module seam and S5b. Code: one
   `Seam` per exact-text replacement, so S1b, S2, S3, S4, S5, S5b and S6 are split into numbered parts (S1b.1-2,
   S2.1-2, S3.1-4, S4.1-6, S5.1-6, S5b.1-2, S6.1-4), and the S5 module seam is `S5m`. Every count is the design's,
   checked against the 8190842 text (all equal): S4's `ST.` 19, `ST)` 2, `(ST:` 1; S5's `model_of(data, load=load)`
   2; every other part 1.

7. **`gen/profiles.py`, S5.1.** Design: probe_day's signature `..., world=None, *, price, start_climb, switch_climb):`
   on one line. Code: the same parameters over two lines (the one line would be 125 characters).

8. **`gen/profiles.py`, the PREV_POLISH and VALUE FIXES.** Design (8.1): `PREV_POLISH = 1e-3` becomes `M`; `VALUE =
   2000.` becomes `20000.`. Code: the exact old text is the line's start up to its comment's first words
   (`PREV_POLISH = 1e-3     # the end of a probing day`, `VALUE = 2000.                       # CNY per resolved
   question`), so the comments stay; each is found once.

9. **`gen/profiles.py`, drivers.** Design (11 step 5): "drivers = `opt/*.py` (with core.py)"; section 3 and the task:
   opt, checks and tests. Code: the globs `opt/*.py`, `checks/*.py`, `tests/*.py`. Only `opt/core.py` imports kernel
   (check 2 (f)), so the trim's reach is the same. `KERNEL.json`'s `profile_sha256` hashes the globs, not the expanded
   file list, so adding a test file does not change the kernel.

10. **`gen/engine.py`, errors.** make_topo.py stops with `SystemExit`. Code: a FIX or seam count mismatch or an
    unknown seam scope raises `CountError` (a `ValueError`), so tests can name it; every other engine stop is
    make_topo's `SystemExit`, which `check_opt.py` reports as a failure.

11. **`opt/core.py`, additions.** Design (11 step 4) lists the kernel names. Code adds `kernel_info()` (KERNEL.json)
    and `kernel_modules()` (imports every kept module by a computed name, for check 2's "the kernel imports cleanly";
    the trim does not see computed names), and exposes `mast.metrics` as `core.mast_of` (also `core.mast.metrics`).
    A kernel name read as `module.__file__` would make the trim look for a definition `__file__` and stop, so
    `kernel_info()` locates the package with `importlib`.

12. **`KERNEL.json`.** Design: `files: {path: sha256}`. Code: every generated file except KERNEL.json itself (FOLDS.md
    and SEAMS.md included); `kept_files` includes the package `__init__.py` files; `settings_read` is the Settings
    fields that occur as attribute names in the kept code.

## Phase 1 review fixes (step 5 fixes)

13. **`checks/oracle.py` at step 5, check 1 compares the fold with the study's arms.** Design: the oracle is written
    for check 3 (step 6), and check 1 compares the KERNEL SETTINGS with make_topo.py's only. Code: a minimal oracle now
    (`child_env()`, `study()`, the `arms` query; 9.1's subprocess on the extracted 8190842 tree, every `PTID_*` scrubbed
    then set, the answer checked to come from the extracted `ptid/` and the requested price). Check 1 asserts that each
    of the 21 folded keys has its folded value in the study's arms VAL0, VLP, VLPE, W0, W1 and W2
    (`main_cases.arm_settings(limits("mid"))`), as the frozen `check_equivalence.check_settings` does for VAL0, and that
    none of `node_gamma`, `node_price_from`, `K`, `reselect_every`, `loop_polish`, `end_polish` is a SETTINGS key or a
    SWITCHES name. Without it a folded literal that drifted from the arms (a STUDY_REV change, R7, or a profile edit)
    would pass check 3, which compares the live `asdict(settings(o))`. Check 3 (step 6) adds the same comparison for
    every preset's `settings(o)`, `first_settings(o)` and the end_val0 Settings (DESIGN.md 9.2 check 3).

14. **Check 1, the seam audit (c), and no-op FIXES and seams.** Design (9.2): alignment (a) and positional inverse
    (b). Code adds (c): the recorded replacements are replayed one at a time on the unseamed text, in application
    order, and each must change the module's `ast.dump`; a replacement that changes no code (a comment-only one, or
    one whose statement another seam also changes, which (a) accepts) fails. The engine also refuses a FIX or a seam
    whose new text equals its old text (`CountError`).

15. **Check 2 (c), the environment forms.** Design: "No `.environ` attribute and no `getenv` call". Code: also
    `environb`, `getenvb`, `putenv` and `unsetenv` as attributes (called or not) or called bare names, any import of
    these names (or `*`) from `os`, `posix` or `nt` under any alias, and these names as `getattr` or subscript strings.
    The allow-list is unchanged.

16. **Check 2 (e), the ways core is reached.** Design: every `core.<name>` and `core.<module>.<attr>`. Code: also core
    reached as `opt.core` (`import opt.core`, `import opt`), names imported from core (`from .core import x`), and a
    kernel module alias of core.py reached under another name (`from .core import probe_cert [as pc]`, `pc =
    core.probe_cert`): its `.attr` is checked against core.py's mentions like `core.probe_cert.attr` (R11).

17. **`standalone_opt/.gitattributes`.** Not in the layout (section 3). `* text=auto eol=lf`: every text file of the
    package is LF in every checkout, whatever `core.autocrlf` says (Git for Windows defaults it to true), so check 1's
    byte-for-byte regeneration and the KERNEL.json hashes hold on any clone (R8). `make_kernel.differences` names a
    file that differs only in its line ends.

## Phase 2a (section 11 steps 6-8, check 5 on F12)

18. **`opt/options.py`, `registration()`.** Design (4.6): `{registered, study, files, rev, machine, reading, dev}`.
    Code adds `rows` (whether the study rows existed when the names were pinned) and `why` (the reason a row is not
    registered: a development setting, one of the "never" rules, or no study rows at that point).

19. **`opt/options.py`, the "never" rules at x + 0.** Design (4.6): "Not registered at any point: `day_end="single"`;
    `polish="after"` with the dual or single end; `climb="D1"` outside the VAL0 preset; any k >= 2 with D's in-day end;
    any `dev` row", and `effective()` drops climb and day_end at k = 0. Code applies the list before the table lookup,
    at every point (`never()`), as the design's words say: so `day_end="single"` or `climb="D1"` at 8 + 0 is not
    registered although its run equals the registered preset's there (the day end and the climbs do not run at x + 0).

20. **`opt/options.py`, the names pinned at step 6.** Design (4.6): OPT-W0's names "pinned at step 6 when the rows
    exist"; the D + D3 pilot's "file names pinned at step 6"; P2's "names as `P2/PROTOCOL.md` section 4:
    `p2_P2_8d_s81`, `starts_P2_s81`, `x5_P2_s81`, `end_P2_s81.json`". Code:
    - OPT-W0: `~/runs/W/{d8,d6,starts,x5}_OPTW0_s81.jsonl`, `end_OPTW0_s81.json`, `chain_OPTW0_s81.log`, the names
      `phaseW/phaseOPTW0.sh` (83b3561) writes. The server was not reached in this phase, so the rows' existence is
      not verified (`rows`: "queued ... not verified at step 6"); the names are pinned now, before any row is read.
    - D + D3: `experiments/node_miqp/DD3/s81/starts_D.jsonl` (P2's ORIG starts, copied), `x5_DD3.jsonl`,
      `end_DD3.json`, the names `DD3/run_s81.sh` (4fe2b44) writes; only `run.log` existed at step 6. Replaced at the
      step 8 fixes by the server rows of `DD3/phaseDD3.sh` (33).
    - P2: the PC run's script `P2/run_local.sh` (cf9eb02) writes `P2/s81/{d8,d6,starts,x5}_p2.jsonl` and
      `end_p2.json`, not PROTOCOL.md's `p2_<arm>_8d_<g>` pattern; the code pins the script's names. Only
      `starts_p2.jsonl` existed at step 6.
    - VAL0 at 8 + 0, 6 + 0 and 5 + 0 keeps the design's description (VA's phase O rows, `starts_o_VA_*`); those rows
      are read tolerant (cross-revision) and were not marked "pinned at step 6".

21. **`opt/options.py`, `FOLDED`.** Design (4.1): the dev hook refuses "every key of the KERNEL SETTINGS fold". Code:
    the 21 keys are a literal tuple in options.py, so the runtime imports nothing from `gen/`; check 3 and
    test_options compare it with `gen.profiles.KERNEL_SETTINGS`.

22. **`opt/options.py`, helpers.** Design lists `Options, PRESETS, BASE, settings(), first_settings(), climbs(),
    price(), key(), digest(), effective(), DEV_REFUSED, REGISTERED, registration()`. Code adds `name()` (the preset
    of an Options, for the record's "preset name or null"), `resolve()` (a preset with `--set` / `--set-setting`
    strings, for the CLI of step 11), `from_key()` (the key's inverse, for the round trip), `xk()` (a point's x and k,
    until `run.Point` exists at step 10), `never()`, `cast()` and `dev_settings()`. `Options.settings` is stored cast
    and sorted by field, so two orders of the same development values are one Options (key and digest
    order-independent). The show-config round trip of test_options waits for the CLI (step 11).

23. **`opt/alg1.py`, `Fit`.** Design (5.2): `moves: int`. Code: the list of refit's polish moves (`{meter, dest,
    gain}`), as refit returns it and the study's start rows store it (`splits['1'].start.moves`); its length is the
    count. `Fit.tree` is canonical, as plain int tuples. The module adds `lines()`, `solves()` (`leader_fixed.solves`)
    and `pass_summary()` (`leader_fixed.refine`'s per-pass record), shared by `search_of` and `loop_from`; `loop_from`
    also returns `moves` (the 1e-3 polish after the loop under `polish="after"`, else `[]`).

24. **`opt/cases.py`, the accuracy.** Design (3, 5.4, 11 step 7): `records.accuracy`, written with records at step 11.
    Code: `cases.accuracy` now (the phase's task names cases.py), with `meters_only` (the labels.grouping convention)
    and `right_paths(tree, true, meters)` on a given truth; `records.accuracy` at step 11 is to be this function. It
    returns, besides the design's fields, `mast_distance`, `right_n`, `behind_n`, `lines`, `true_lines`, `exact` and
    `convention = "grouping"`. `CaseId` of another pool than "dev" is written with an `@pool` suffix; `readings(f,
    days=None)` reads all the case's hours by default (standalone/cases.py: 8 days).

25. **`checks/feeders.py`, SMOKE.** Design (9.2): "SMOKE = `alg2_smoke.FEEDER` (...), `LOAD=(1, .10)`, budget". Code:
    SMOKE is `Feeder(**alg2_smoke.FEEDER)` without the load, alg2_smoke's default run (its `--load` run is the
    feeder FL); `LOAD` and `BUDGET` are module constants. Whether checks 6 and 7 also run the loaded SMOKE is settled at
    step 9. `build(name, ns)` builds a feeder with either side's classes (`opt.core` or the study's `node_study`), and
    `data_digest()` shows that both sides ran on the same readings.

26. **Check 4, the study's Model.** Design (9.2): the kernel `Model(..., price=(k, h))` against the oracle's `Model`.
    Code: both sides build it through `model_of(data)` (the gate deciding the load, then `Model(...)`), on the same
    data (equal digests); besides eta, beta, alpha and N (==) the kind, eta hours, leaves and load gate are compared,
    and for p2 with h > T the two ValueError messages (equal: S1b keeps the guard's text).

27. **Check 5 (b) not written in this phase.** Design (9.2 check 5): (a) `algorithm1` vs the oracle's `refit`, and
    (b) on F12 and FL also the oracle's `main_cases.one` (the path of the registered d8/d6 rows) for OPT, D + none, D
    and VAL0. Code: (a) only, on F12 (the phase's task); (b) and the feeders FL and F28 are left for later
    (`--feeders` takes them for (a)).

28. **Check 5, the two sides.** Design (9.2): `algorithm1` + `certificate` vs `node_probe2.refit` with ST = the arm and
    `leader_fixed.certs`. Code: each side in its own subprocess, one after the other: the opt side is check_opt.py
    itself (`--opt-side`, after `core.reset()`), the study side `oracle.refit` (PTID_PENALTY = the option's penalty,
    PTID_ETA_HOURS "0", which the study's model.py reads as None: x + 0, eta from all hours). Both certify inside
    solvelog stage "certificate", as the study's start (`day_replay.start_job`); `certify.certificate` itself sets no
    stage (as `leader_fixed.certs`). Both subprocesses get their environment from `oracle.child_env` (35).

29. **Check 5, the verdicts.** Design (9.3): exact (every solve proved; then any difference is a FAIL) or tolerant
    (a difference with a stopped solve before it in its stage is explained, else FAIL). Code: verdicts "exact",
    "equal" (some solve stopped but nothing differs: nothing to explain), "explained" and "FAIL". Compared besides the
    tree, H and the certificate fields: refit's polish moves, the stop and the per-pass records (search stage). Always
    FAIL whatever the solvers did: a difference in a solver-free field (the data digest, the Settings, the Model's
    price, the load gate) and a different H of the same tree. A certificate difference of different trees is
    explained with the trees (the search stage). The solve sequences (step, pass, kind, size, status) are reported
    (`same_solves`), not judged. The check's status: pass when every verdict is exact or equal, inconclusive (exit 2)
    when some are explained, else fail.

## Phase 2a review fixes (step 8 fixes)

30. **`opt/options.py`, the wrong-certificate logs.** Design (4.6): OPT's rows name no log; OPT-W0's and D's name
    `chain_<T>_s81.log`; 9.4 8b names OPT's `opt2_wrong_d86.log` (d8 and d6) and `opt2_wrong_x5.log` (the x5 rows'
    VAL0-end trees, not D's). Step 6 pinned `~/runs/W/chain_OPT_s81.log` as OPT's 5 + 1 wrong-cert output, but
    `phaseW/phaseOPT2.sh` (9ea84af) replaced phaseOPT.sh's chain after its 8 + 0 step and writes its step logs to
    `~/runs/W/opt2_<step>.log` (steps `wrong_x5`, `wrong_d86`), so `chain_OPT_s81.log` holds no wrong-cert output.
    Code: OPT pins `~/runs/W/opt2_wrong_d86.log` at 8 + 0 and 6 + 0 and `~/runs/W/opt2_wrong_x5.log` at 5 + 1;
    OPT-W0 and D keep `chain_OPTW0_s81.log` and `chain_W1_s81.log`, now also at 8 + 0 and 6 + 0 (phaseOPTW0.sh and
    phaseW.sh run the d8 + d6 check inside the chain, so those logs hold it). The `day_end="val0"` entries (the x5 rows
    read whole) also name their chain's x5 wrong-cert log, which checks exactly their VAL0-end trees. The W pilot's W0
    and W2 8 + 0 rows name none (their chains were stopped before the check). `tests/test_options.py` compares every
    entry's files, record keys included, with literal names, and that no other entry exists.

31. **`opt/options.py`, the S8, R3 and P0 paths.** Design (4.6): S8's "`phaseS/d3_s81.jsonl` (server `~/runs/S2`)",
    VAL0's "`~/runs/R/r3_K100_s81`" and "`P0/m_VAL0_s81.jsonl`". Step 6 joined them into `~/runs/S2/phaseS/...`, which
    does not exist (phaseS.sh writes `$Q/${d}_s81.jsonl` with `Q=/home/ubuntu/runs/S2`; R3's rows are
    `$R/r3_K100_s81.jsonl`, P0's `$P0/m_VAL0_s81.jsonl`, `P0=/home/ubuntu/runs/P0`). Code: `~/runs/S2/d3_s81.jsonl`,
    `~/runs/S2/d1_s81.jsonl`, `~/runs/R/r3_K100_s81.jsonl` (A half only), `~/runs/P0/m_VAL0_s81.jsonl`, each with its
    repository copy (`experiments/node_miqp/phaseS/d{3,1}_s81.jsonl`, `phaseR/r3_K100_s81.jsonl`,
    `P0/m_VAL0_s81.jsonl`) named as the alternative.

32. **`opt/options.py`, `DEV_REFUSED`: `root_gamma`, `lam`, `p_s`.** Design (4.1): the hook refuses the owned fields
    and K, the 21 folded keys, `node_threads` and the fields the kernel never reads; `p_s`'s `int | None` cast takes
    "none". The kernel reads these three (`settings_read` counts attribute names), but a value would act on part of a
    run only: `root_gamma` reaches only `finish(..., gamma=st.root_gamma, **off_root(st.root_swap))`, and with
    `root_swap` folded False finish returns its polish before it reads gamma (`node_probe2.py` finish), so a dev row
    would run as without it; `lam` and `p_s` reach only identify's search Model (`Model(..., st.lam, p_s=st.p_s)` in
    first_tree), while refit's final Model, which gives H, the certificate and the price record, is
    `model_of(data, load=..., price=price)` with lam 1.96 and p_s 2 (a constant, 4.5), so a dev row would search under
    one price and report H under another. Code: the hook refuses all three, with these reasons; `cast` keeps the
    `int | None` rule (tested directly), which no allowed field now uses.

33. **`opt/options.py`, the D + D3 rows: the server pilot.** Design (4.6): "the D + D3 pilot's rows (branch
    `exp/dd3_pilot_20261217`, PC); file names pinned at step 6 | PC | tolerant (cross-machine)". After step 6 the
    pilot branch added `DD3/phaseDD3.sh` (6d635d9): the same pilot on the server, from the W1 chain's starts, VAL0's
    day with START_CLIMB=0,SWITCH_CLIMB=0, D's day end with `--loop-arm W1 --certs` and the wrong-cert check, on
    `~/Topo_W` at 8190842, paired with D's W1 chain (same machine and code); the coordinator launched it at
    2026-12-17 17:24 UTC. The PC run (`run_s81.sh`, 4fe2b44) was still waiting for P2's ORIG starts (10 of 16) with no
    row. Code: the D3 5 + 1 entry pins the server rows, `~/runs/W/starts_W1_s81.jsonl` (start),
    `x5_DD3_s81.jsonl` (hours), `end_DD3_s81.json` (D's end) and `phaseDD3.log` (wrong-cert output of the x5 rows'
    VAL0-end trees), revision 8190842, server, read as the W1 chain's 5 + 1 (hours tolerant, 9.3; start and end exact
    where proved, tolerant on M cases), `rows` "running ... not verified". The PC rows, if they are made, are a
    cross-machine repeat (as DD3/PLAN.md reads the PC's ORIG rows against the server's W1). Which of the two is the
    registered D + D3 row is the D + D3 session's and the user's call; if it is the PC run, this entry goes back to
    the step 6 names before check 8.

34. **`opt/alg1.py`, `Fit.settings` and `loop_from`'s `settings`.** Design (5.2): Fit has no Settings field; check 5's
    opt record took `asdict(options.settings(o))` recomputed in the subprocess, so a plumbing change between the
    options and refit (for example refit handed another option's Settings) would not show, and on F12, where
    node_price general, wide and none give the same tree, it would pass as exact. Code: `Fit.settings` is
    `asdict(st)` of the very object `algorithm1` passes to `core.refit`, and `loop_from` returns `settings`, asdict of
    the object it passes to `core.passes`; check 5 compares `fit.settings` with the study's `asdict(node_probe2.ST)`.
    `tests/test_alg1.py` (not in the design's test list) stubs `core.refit`, `core.passes`, `core.finish` and
    `core.score` and asserts, for every preset, every single flip of OPT and D over node_price, reselect, polish and
    penalty, and a dev setting, that refit and passes receive `settings(o)` and `price(o, h)` (h None and 120), that
    finish runs only under polish "after" (margin 1e-3, root_swap False), and that the records are the received
    objects.

35. **Check 5, the opt subprocess's environment.** Design (9.1): only the study subprocess's environment is built
    (`child_env`). Code: `oracle.child_env(tree, kind, eta_hours, *, study=True)` builds both: every PTID_* dropped,
    PYTHONPATH = tree, UTF-8, OMP/MKL/OPENBLAS_NUM_THREADS "1" (set before the child imports numpy); the study side
    then gets PTID_PENALTY, PTID_ETA_HOURS and PTID_P_S, the opt side (`study=False`, `opt_child`) no PTID_* at all.
    Before, the opt child inherited the parent's environment and imported numpy (`checks.feeders`) before the
    kernel's `setdefault`, so a check 5 started without the three exports would run the two sides with different
    BLAS threads. The function stays check 2 (c)'s one allowed environment function in `checks/`.

36. **Check 5, a truncated solver log.** Design (8.3, 9.3): a row with `log_full` is inconclusive for its solver
    claims. Before, `compare5` recorded the opt side's `log_full` only and left it out of the verdict, and
    `oracle.refit` did not report it. Code: `oracle.refit` returns `log_full = len(solvelog.LOG) >= solvelog.MAX`;
    `compare5` counts a row as all proved only when neither side's log is full, so a truncated log never gives
    "exact"; a difference with no recorded stopped solve on a truncated side is "explained" (inconclusive: "the
    solver log ... reached solvelog.MAX"), not FAIL; the row records `log_full` per side.

37. **Check 5, the evidence in `results/checks/5.json`.** Design (9.2): the verdicts. Code: each row also keeps
    `evidence = {opt, study: {tree, H, moves, passes, stop}}` (the canonical trees, refit's polish moves after the
    loop and the per-pass records with the in-loop polish counts), and the details count the rows where either polish
    moved a meter (`rows_with_moves`, `rows_with_loop_polish`). On F12 (the run of the step 8 fixes) refit's polish
    after the loop moved no meter on either side in any of the 9 rows, and the polish in the loop moved meters in one
    row (penalty bic) on both sides: F12 shows equal outputs on the polish paths, not the after-loop polish's moves.

## Phase 2b (section 11 steps 9-12)

38. **`opt/day.py`, the End records.** Design (6.2, 6.3): the dual end's record (rule, path, kept, H, H_N, H_L,
    identical, shared, trees, price, certificate) and VAL0's (kept, moves, climbed, end climb, price, certificate).
    Code adds what checks 6 and 8 need to read the two sides stage by stage: dual and single: `first.settings`
    (asdict of the Settings object first_tree received, `first_settings(o)`), `first.status/pool/seconds`, `start`
    (`identical`, `L0_outside_pool`, `L0_lines`, `N0_lines`, `H_N0`, `H_L0`), `runs` (loop_from's records less the
    trees), `loop_rule`, `load`, `gate`; val0: `H` (core.score of the kept tree on the end's Model, unrounded), `st`
    (asdict of the VAL0 Settings day_end received), `stop`, `passes`, `trace` (LAST_REFIT); both: `certificate_solver`
    `{log, solves}`, the number of solver log entries and node MIQPs the certificate made (counted with a nested
    Capture), so a difference is attributed to the end's search or to its certificate. `run_day` names its captures
    `day<d>.hours` and `day<d>.end`; neither sets a solvelog stage (as `leader_fixed.certs` and `probing_day`).

39. **`opt/cases.py`, check feeders as cases.** Design (5.3): a case id is a main case (`CaseId`). Code:
    `cases.parse` also takes a check feeder's name (F12, F28, FL, SMOKE) and returns `Synthetic(name)`; `case()`
    builds it from `checks/feeders.py` with hours = 24 (x + k) (synthetic feeders are not prefix-stable, so a rung's
    case is built once with all its days, as for main cases). test_slow (F12 at 2 + 0, SMOKE at 2 + 1) and check 7
    (`run_point` on SMOKE) need it. opt imports `checks.feeders` lazily, inside the two functions; that module is plain
    data and imports neither kernel nor ptid, so check 2 (f) holds. The row's case record holds `name` and
    `synthetic: true` for such a case.

40. **`opt/run.py`, `Point`.** Design (5.2): `Point`, `run_point`. Code: `Point(x, k)` is validated by `options.xk`
    and has `days` (x + k) and `eta_hours` (24 x when k > 0, else None; `options.price` passes it under p2 only);
    `Point.of("5+1")` parses. `run_point` takes the case id as text or object and certifies the start inside solvelog
    stage "certificate", within the start's Capture, as check 5 does.

41. **`opt/records.py`, the row's head and solver record.** Design (5.4). Code adds: `case.id` (and `pf` as [] where
    the case has none); `options.settings` as a list of pairs, `options.effective_digest` and `options.price` (the
    start's price argument); `constants` also holds K, node_gamma, the dual tie and HOMES; `kernel` is
    `{study_rev, profile_sha256, files_sha256}` (the design's `{study_rev, sha256}`: the profile's and the files'
    hashes apart); `commit` is `{head, dirty}` (git rev-parse HEAD and whether a tracked file under standalone_opt
    differs). `solver.by_stage` is keyed by Capture name (`start`, `day<d>.hours`, `day<d>.end`) and also counts node
    MIQPs (`node_proved`, `node_stopped`), the stopped gaps in units of m and the stopped entries' kinds; `orders`
    counts any further order status by name (for example "empty"). `start.load` is `model.leaves > f.n`, as the design.

42. **`opt/records.py`, `accuracy` and `final`.** Design (5.4, 11 step 11): accuracy, final. Code: `records.accuracy`
    is `opt.cases.accuracy` (entry 24) with the certified lines of a certificate: the true cabinet lines `outcome`
    certified, the false lines over n / 2 it certified (`extra_big`, decided) and the false cabinet lines the full
    check certified (`summary.full`). `final(f, tree, row)` raises ValueError when the tree is not the one the row's
    last stage recorded (the start's at x + 0, else the last day's), so the final record cannot drift from the rows.

43. **`opt/cli.py`.** Design (5.3). Code: the file name replaces ':' and '@' of the case id by '_' (Windows file
    names cannot hold ':'); a later success removes a stale `.err`. `plan` also takes `--cases` (explicit ids, check
    feeders included) and `--set`, and does not ablate `climb` or `day_end` at x + 0, where they do not run (those
    rows would repeat the preset's under another options digest). `table` prints the solver table per capture and,
    with `--against`, MAST and net meters case by case against another directory of opt rows (converted study rows
    are not written yet). `show-config --all` prints, per option value, the Settings fields it sets relative to OPT,
    the climbs, the day end and the penalty, and the presets (the README table's source, step 14). `check` passes its
    flags to `checks/check_opt.py`. `set_threads()` stays the only environment write (check 2 (c)).

44. **`checks/gates.py`.** Design (9.4): ports of `participants_check.py` and `phaseOPT.sh`'s switch check. Code: the
    world is the row's head `world` (the study reads its split's `switches.world`); `--expect` counts the x + k rows
    (one job each; the study counts jsonl lines, one feeder each); the case is rebuilt with `opt.cases.case`, so main
    cases need the data (setup_data.py). The switch check recomputes the climbs and the price from the row's options
    key (`options.climbs`, `options.price(o, 24 x)`) and compares them with each day's `switches` and with the hour-24
    Model's and the end Model's price records (phaseOPT.sh compares the launch's overrides).

45. **`tests/conftest.py`.** Design (10): test_slow.py is marked slow. Code: a conftest registers the marker and
    skips slow tests unless `-m slow` is given (there is no pytest.ini in the design's layout). `tests/test_day_end.py`
    resets the kernel's process globals after each test, because its stubs fill `DAY_MODEL`, which test_seams reads.
    `tests/test_check_reading.py` (not in the design's list) tests checks 6 and 7's reading on synthetic records: the
    verdicts of `judge`, the hourly normalisation, the val0 climbs mapping and the end capture's split.

46. **Check 5 (b).** Design (9.2 check 5 (b); entry 27 left it out). Code: `--part a|b|ab` (default a; `--pc` runs
    ab on F12 and FL). The oracle's `main_one` runs `main_cases.one(f, "mid", 60., arms=(arm,))` on the wrapped feeder
    (truth and root_lines as methods, computed on the unwrapped f0) and wraps `node_probe2.finish` (the call
    unchanged) to keep the arm's lines after its end steps; H is `score(model, lines)` on that Model, so H is compared
    only where one() ran finish (`finish_calls`). Compared: the meter-grouping tree (`cases.meters_only` of the opt
    tree), H, found, certified and stop; solver-free: the load gate and the price (kind, eta, beta, N, eta_hours).
    The solver attribution reads one()'s `solve_log` and `node_solves`.

47. **Check 6.** Design (9.2 check 6, 9.3). Code: SMOKE as 2 + 1 (p2, eta 48 h) for the forms D3, D1 and D0 with the
    dual end, D3 single, D3 val0 and D3 dual with reselect conditional; the study's arm W2 (OPT's Settings) with
    `reselect_every=False` for the last. The opt side runs in its own subprocess (`--opt-side ["6", ...]`), writes its
    day data to `results/checks/tmp/6_<case>.npz`, and the oracle's `day6` runs from the opt's start tree. Hourly
    entries are compared without `toward`, `closed`, `phi_off` and without any key holding "seconds" (the order
    MIQP's run time is a timing, not a result); orders within 1e-9 kW. Stages in order: hours (stopped: solver log
    entries, node MIQPs and order MIQPs not "optimal" or "empty"), end (search), end certificate. A val0 end
    difference after an hour difference is explained upstream (each side's end runs on its own day data); a
    certificate difference of different kept trees likewise. Solver-free FAILs: the passive history's penalty, the
    climbs, the end Model's price, the Settings (VAL0's, first_tree's, the loop's), the end's data digest and the
    load gate.

48. **Check 7.** Design (9.2 check 7). Code: val0 = VAL0's options with penalty p2 and climb D3 (split_rung runs
    ST = VAL0 at the start and at every end; D3 keeps the PC run short, check 6 covers D1 and D0) against
    `split_rung(f, 2)` with the oracle's ST = VAL0 and the climbs set from the options; the start, then each day as
    check 6's val0 day (split_rung runs no full check, so the end's summary is not compared). dual = OPT: day 1
    against the oracle's `day6` (from the opt's start tree, D's end on the opt's day-1 data), day 2 by
    `chain_checks` (each day starts from the last day's kept tree, each dual end's T_L^0 is its own lead_tree on the
    end's leaves, eta and eta_hours 24 x at the start, each day's hour-24 Model, each end and each day's
    `switches.penalty`). The opt side wraps `opt.day.run_day` and `opt.day.end_dual` (calls unchanged) to record the
    chain.

49. **Check 8 (server), a first version.** Design (9.4 8a-8g). Code: per registered opt row at x + 0, the d8 / d6
    study row of the same feeder name (`feeder.name`; the starts rows hold the name): 8a's feeder dict and penalty
    `{kind, eta, beta, N, eta_hours}` (solver-free), then the grouping tree, found, certified, stop and the load gate
    with 9.3's attribution; at 5 + 0 the starts' `splits['1'].start` outcome fields (tolerant); then the gates on the
    x + k rows. Not written yet, for step 13: the 5 + 1 hours against the x5 rows, D's end against the end json
    (`runs['N:every']['H']`, `why`, `trees['D']`, `outcomes['D']`), the pooled wrong-certificate logs, 8d's
    three-way anchor with the frozen standalone and 8f's S8 rows. Missing study files are reported, not failed.

50. **`checks/oracle.py`, the queries of checks 5 (b), 6 and 7.** Design (9.1): the oracle answers queries in a
    subprocess on the pinned tree. Code: `day6`, `rung7` and `main_one` wrap study functions (probe_day, day_end,
    node_probe2.refit, node_probe2.finish) with the calls unchanged, only to slice the solver logs per stage and keep
    the trees, inside the oracle's own process; the val0 day wraps probing_day's probe_day and day_end the same way.
    `check_opt.py`'s opt subprocesses go through one entry, `--opt-side [what, ...]` (`OPT_SIDES`).

## Phase 2b review fixes (step 12 fixes)

51. **The node price: no tree or H on the PC check feeders depends on it.** Design (4.2; 9.2 check 5, which picks F28
    because "wide" and "general" "differ at the narrow nodes"): check 5's node_price settings check the node-price
    switch (general = W2, `price_from` 3; wide = W1, c > 9; none = W0). Code and evidence: on F12, FL and F28 the
    three settings give the same tree, H and pass logs on the opt side, and OPT's passes hold no narrow-node scan
    entry (a node of 3 to 9 children whose best union lowers crit before the price: the only nodes where general
    charges w(c) and wide does not), so in Algorithm 1 the switch never acts there. Check 5's node_price verdicts
    therefore show that both sides run the same code where the switch is idle, not that the price is ported right,
    and F28 does not separate general and wide as 9.2 expected. Check 5 (a) now also compares each pass's polish gain
    and pass log (`identify.pass_log`: H at each stage and the scans' node entries with the price each paid; the
    oracle's refit returns them, `PASS_LOG_KEYS`); its details say per feeder which outputs the switch changed
    (`node_price_effect`) and how many narrow-node entries OPT priced and kept out (`narrow_scans`). Check 6 gets the
    form "D3 dual wide" (W1's loop rule with the dual end, against the study's arm W1), set side by side with "D3
    dual" (W2); its result on the PC feeders is in entry 58. The server's W pilot rows price narrow nodes (read on a
    copy of `~/runs/W`): d8 OPT's `arms.W2` hold 25 narrow-node scan entries, all priced, one kept out by the price
    (A2p_1); d6 OPT 30, five kept out (M1_1, M2p_0); `end_OPT_s81.json` 21, one kept out (A2p_1); W1's d8 rows and
    end json 25 and 27, none priced; at d8 (orig) the W2 and W1 trees agree in all 14 cases (W0 differs from W1 in
    2, M0_1 and M2p_1). So check 8b / 8c (OPT at 8 + 0 and 6 + 0 against the d8 / d6 rows) are the first comparisons
    on cases where the general price kept a line out; check 8 counts per side the narrow-node lines the price kept
    out at x + 0 (`node_price_kept_out`). README caveat.

52. **Check 5 on F28: node_price wide and none as a kept result.** Design (9.2 check 5: F28 on the server, or on the
    PC when one pair takes under 5 min). The earlier F28 verdicts for node_price=wide and none stood only in a log
    of a run made while `check_opt.py`'s opt-subprocess entry was being edited (its JSON held a failed run). They are
    rerun with OPT on the committed code of this step (entry 58), and the JSON is kept.

53. **Checks 5-8: proved counts per stage and side; a one-sided capture is never exact.** Design (8.3, 9.3): exact
    when every solve on both sides is proved. Code: each stage carries both sides' captured solves; a stage where
    one side captured solves and the other none (a wrapper that sliced nothing, a log that names other steps) cannot
    show "every solve on both sides proved": it is never exact (nothing differing reads "equal", a difference with no
    stopped solve to attribute it to still FAILs) and keeps the check inconclusive (`capture`, `one_sided_captures`).
    Check 6 and 7 rows keep per stage (hours, end, end certificate; check 7's val0 start) and side the proved,
    stopped and captured counts and the order MIQPs proved / stopped (`capture_counts`); they are printed per stage.
    A side's capture is its solver log plus its node MIQPs (`search.SOLVES`), as the d8 / d6 rows keep `solve_log`
    and `node_solves`; every node MIQP is also a log entry of kind "node", so both sides count each node MIQP twice
    alike. The starts rows keep only the solver log, so 5 + 0 reads both sides from the log alone (entry 54).

54. **Check 8: 5 + 0 exact where proved; registered rows or files not compared keep it inconclusive.** Design (4.6,
    9.4); amends entry 49. 5 + 0 (OPT, OPT-W0, D: "exact where proved") is judged by 9.3 (`check8_start`): the opt
    start's solver log against the starts row's `solve_log` less its entries of step "questions" (`START_ONLY`:
    `day_replay.start_job`'s `P.ask` on a separate Model, which the opt start does not run, 9.3; such a solve never
    explains a start difference), so a difference with every solve proved FAILs and one with a stopped solve is
    explained; entry 49's tolerant reading is withdrawn. Every registered row that got no comparison (VAL0's phase O
    rows, P2's PC rows, the x + k rows' files, any file outside `~/runs/W`) is listed under `not_compared` with its
    files and why, and every registered file a compared row did not read (the d8 / d6 rows' wrong-certificate logs,
    whose pooled comparison is step 13's) under `files_not_read`; check 8 is inconclusive (exit 2) while either list
    is not empty: it never passes on registered rows or files it did not read. M is the row's `constants.M` (no
    default). At x + 0 each row keeps both sides' capture counts and narrow-node scan counts (entry 51).

55. **`opt/cli.py`, `table`.** Design (5.3): the table per point and case, x + k against (x + k) + 0. Code: rows are
    keyed by (case, point, options digest), so an ablation directory (one `--out` for every form) keeps every form;
    each form is printed under its label (`label`: the preset's name, else the nearest preset and the changed
    options, and any development settings) and digest. x + k pairs with the (x + k) + 0 row of the same case whose
    effective options at (x + k) + 0 equal its own (climb and day_end do not run at x + 0), the same full digest
    first (`x0_partner`; another form's partner is named). `--against DIR2` pairs the same options first, else the
    single row of that case and point on each side (both labels printed) and counts the rows left unpaired. Two rows
    with one key (a copied file) raise ValueError.

56. **Checks 6 and 7 on FL; the forms side by side.** Design (9.2 checks 6, 7): SMOKE. Code: `--feeder SMOKE|FL`
    (`FEEDERS67`; FL holds 72 h) for both, the day data `results/checks/tmp/<n>_<feeder>_<case>.npz`. Each check-6
    row keeps the climbs (the hours' `targets.climbs`, the end's climb and the climbed flags on both sides), the end
    loops' narrow-node scan counts and an `opt_record` (start tree, hourly, climbs, kept tree, H, path, end pass
    logs); `separation` lists per pair of forms (`FORM_PAIRS6`) the outputs that differ on the opt side, an empty
    list meaning the feeder does not separate the pair. Check 7 rows keep each day's climbs (hours and end) and path.
    Results on SMOKE and FL: entry 58.

57. **Tests added in the existing files.** `test_alg1.py`: core.score stubbed with a tree-dependent value and the loop
    returning another tree than its start; `Fit.H` and `loop_from`'s H are the raw score of the returned tree for
    every form (node_gamma 0 and > 0). `test_records.py`: the file name ends in `options.digest(o)+".json"`; OPT and
    OPT with day_end val0 or climb D0, D and D3 at 8 + 0 share their effective digest and get distinct names.
    `test_cli.py`: three such runs keep three files; `table` keeps every form and pairs within one; `--against`;
    `label`; the `check --gates` test points `check_opt.HERE` at a temp dir (it wrote `results/checks/9.json` of the
    checkout before). `test_day_end.py`: run_day's forms add OPT and VAL0 with climb D1 (start Climb only, so a swap
    of the two climbs shows). `test_check_reading.py`: the one-sided capture rule, `capture_counts`, `narrow_scans`,
    `node_price_effect`, `forms_effect`, and check 8 on stub rows (not compared: inconclusive; 5 + 0 proved
    difference: FAIL, stopped: explained, equal: exact; a stopped "questions" solve of the starts row explains
    nothing; an 8 + 0 row compared exact with its wrong-certificate log unread: inconclusive). Planted faults, each
    on a scratch copy: a node-price term in `loop_from`'s H fails 24 test_alg1 tests (the new test, every form); the
    effective digest in `records.file_name` fails 2 (test_records, test_cli); the climbs swapped in run_day's
    unpacking or in probe_day's keywords fail 12 test_day_end tests (besides test_run's 3); `table` keyed without the
    digest fails 2.

58. **The solver checks of the step 12 fixes: results.** Design (9.2 checks 5-7). Run on commit 55a6364 unchanged (the
    runner recorded HEAD and no change under standalone_opt before and after), on the PC, one process at a time;
    results/ is not committed, so the lines are quoted here.
    - Check 5 (a) on F12 and FL (`check_opt.py 5 --feeders F12,FL`): 18 of 18 pairs exact (every captured solve
      proved, the pass logs equal on both sides), 398 s. Node price on both feeders: general against wide and against
      none, the same tree, H and pass logs; OPT's narrow-node scan entries 0.
    - Check 5 (a) on F28 (`check_opt.py 5 --feeders F28 --settings OPT,node_price=wide,node_price=none`): 3 of 3 exact
      (H 2728.335473 on both sides, 15 lines, 20 search and 2 certificate log entries proved per side and setting,
      none stopped), the same tree, H and pass logs under the three settings, OPT's narrow-node scan entries 0; 793 s
      (about 131 s per side and setting). Kept as `results/checks/5_F28_node_price.json`. This replaces the
      log-only node_price verdicts of entry 52; F28's six other settings stand from the step 12 run (before the
      pass-log comparison) and were not rerun.
    - Check 6 on SMOKE (`check_opt.py 6`): 7 of 7 exact, 566 s. Proved / stopped per stage, equal on both sides:
      hours 8 / 0 (orders 24 optimal), end 15 / 0 (single 9 / 0, val0 5 / 0, conditional 3 / 0), end certificate
      0 / 0 (empty on both sides). Separation on the opt side: D3, D1 and D0 differ in the climb records only (D1's
      start Climb and D0's four Climbs ran one pass each and moved nothing, so the hours, trees and H are the same);
      single, val0 and conditional differ from dual in the end loops' pass logs (val0 also has no path); "D3 dual
      wide" differs from "D3 dual" in the end loop's pass logs only: the general price keeps the line [4, 5] at a
      3-child node out of a scan (raw gain 0.4993 h, price 0.5493 h), wide accepts it (best [4, 5], price 0), and the
      kept tree and H (431.07962444605727) stay the same. Every dual end has H_L = H_N: path N, the L path never wins.
    - Check 6 on FL (`check_opt.py 6 --feeder FL`, one form timed first at 106 s, then all 7): 7 of 7 exact, 663 s;
      the same separation as SMOKE except "D3 dual wide" against "D3 dual": none (no narrow-node entry in any FL end
      loop); H_L = H_N and path N in every dual end.
    - Check 7 on SMOKE (`check_opt.py 7`): 2 of 2 exact, 973 s. val0: the start 5 / 0 on both sides; day 1 hours
      12 / 0, end 8 / 0, end certificate 4 / 0 (opt) against 2 / 0 (study): the opt's certificate capture also holds
      its full check, which split_rung does not run (entry 48); day 2 hours 10 / 0, end 5 / 0, certificate 0 / 0;
      chain ok, the final tree the same; each day's end climb one pass, no hourly climb (D3). dual: day 1 hours
      12 / 0, end 12 / 0, certificate 0 / 0; chain ok; paths N, N.
    So neither PC feeder separates the probing-day forms at the hours, the kept tree or H: the L path, the end
    choice, the climbs' effect on a day and the general price's effect on a tree stay guarded by the unit tests and
    by the stage-by-stage identity of the code paths, until the server's x + 1 rows (check 8: OPT, D and the D + D3
    pilot at 5 + 1; S8's D1 / D3 rows) compare them where they act. F28 cannot be check 6's 2 + 1 feeder (it has
    192 h; 7 + 1 on F28 would be a server item).
