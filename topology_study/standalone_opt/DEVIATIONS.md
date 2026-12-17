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
