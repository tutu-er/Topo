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
