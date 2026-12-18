"""P1.1 (D21; the user: "Park + Flynn"): Park et al. (2018) and Flynn et al. (2023) joined to the P1.1 builder runner
(builder_tol.py, which runs RNJ / RG and RNJ-t / RG-t), as the Flynn registration says (EXPERIMENTS.md, "Registration of
the Flynn et al. (2023) passive baseline"). The same case-points as builder_tol (main_cases' instances and with_settings,
as main_cases run builds them), the same data (builder_tol.data_of: node_study.Simulator(f).history(), as main_cases.one
reads them for WG and SB-P2; the 5-day case-points are the first 120 h, the data of WG's 5 + 0 starts), the same measures
(builder_tol.measure; a failed run counts as nothing found, flynn_check.measure) and builder_tol's refusals and
committed-file check. Only these baselines run here: no Algorithm 1, no probing, one process (Gurobi on one thread).

Methods: park (passive_baselines' Park, no tuning parameter: original rows only); flynn (the original row: the published
algorithm, its own transformer-voltage estimate, "eps_r unpublished, set to 0 (R)"); flynn_v0 (a labelled sensitivity,
never the original row: the measured PCC voltage). Beside each Flynn entry, its lambda reading (FT26 2.5.4's pair rule)
from the same fit, labelled, never an arm's row. The arms' pair rule stays GLOBAL (registered).

Modes (one per run):
  run      the original rows (--methods park,flynn,flynn_v0): Park as passive_baselines.run_baseline gives it; each
           Flynn arm at the published defaults (eps_r 0, alpha 0.01, beta (1, 0, 0, 0), GLOBAL; run_baseline's tree,
           checked in the tests) and its lambda reading. Park runs on any development case-point; the Flynn arms only on
           the tuning cases (seeds 81-83, layouts L8, pool dev) unless --tune-file names a committed registered tuning
           (the registration: Flynn's values are fixed and committed before any seed 84-86 row).
  grid     Flynn's calibration grid (the registration's protocol), on the tuning cases only: per case-point one fit per
           (arm, alpha) (flynn: alpha in GRID_ALPHA; flynn_v0: no alpha), then every eps_r in GRID_EPS (x the median
           fitted root depth) under both pair rules (GLOBAL: the arms'; LAMBDA: the labelled reading, so that a later
           decision on the pair rule needs no new fit), each with the original selection (argmin F_sen): the selected
           tree and its measures; every library's four features and every candidate's MAST meters kept go to
           --libs DIR/<case>_d<days>.npz (choose fits beta from them).
  choose   ROWS --libs DIR --out TUNE.json: per arm and per length (8, 6, 5 separately): (eps_r, alpha) by the
           registered criterion with the F_sen selection (1) most MAST meters kept pooled over the length's 48 tuning
           case-points (a failed case-point keeps 0), ties (exactly equal integers) by (2) the higher mean line F1
           (exact fractions), (3) fewer false lines, (4) the value nearest the original: the smaller eps_r, then the
           alpha nearer 0.01 (|alpha - 0.01|: 0.001 before 0.1; this session's reading of "nearer"); then beta by
           flynn.fit_beta (logistic regression by Newton / IRLS on the z-scored features, ridge 1e-6 only if it does not
           converge) on the 48 libraries at the chosen (eps_r, alpha), label 1 = a candidate with the library's maximum
           MAST meters kept. The same choice under LAMBDA is recorded as the lambda reading's, labelled, never applied.
           Refuses an --out that exists, rows that are not grid rows of the tuning cases, a case-point twice; a
           registration (partial false) needs the registered grids, the lengths exactly 8, 6, 5 and each length complete
           (L8 x 2 draws x 81-83); otherwise it stops unless --partial (a smoke).
  apply    --tune-file TUNE.json: the calibrated rows of each Flynn arm (eps_r, alpha, beta of the case-point's length,
           GLOBAL) and the lambda reading of the same fit at those values (labelled); --with-original adds the original
           rows (and their lambda readings) from the same fits where alpha agrees. Outside the tuning cases the file
           must be committed in this checkout, unmodified, and a registration (choose's JSON with partial false); its
           commit is recorded in every row. On the tuning cases the calibrated rows are in-sample (labelled).
  table    ROWS [--bt BT_ROWS --tol-file TOL] [--x0 MAIN_ROWS] [--starts START_ROWS] [--common]: per length and set
           (pooled, A, M, controls; --common: only the case-points every method has; --x0-builders: also the x + 0
           rows' stored builder trees, rnj, rg and the best of the nine): MAST accuracy first, then right
           paths, right paths behind the cabinet lines, exact cabinet lines, mean line F1, false lines, exact trees,
           failed; WG / SB-P2 from main_cases rows (--x0), WG's 5 + 0 starts
           (--starts), the builders (rnj, rg original; RNJ-t / RG-t calibrated; the best of the nine, truth-selected)
           from builder_tol rows (--bt), Park, Flynn (original, calibrated, labelled readings); then the Flynn programs'
           solver statuses and the candidate cap / wall-guard hits. RNJ-t / RG-t are one method per builder and length,
           labelled (cal_label) by the seeds and layouts of the case-points the table shows (after --common).
  samedata --a ROWS ... --b ROWS ... [--expect N] [--subset]: both sides hold the same data per (case, days): the
           information ratio eta (main_cases x + 0 rows, day_replay starts), the data md5 (builder_tol, passive_tol
           rows); exit 1 otherwise. The nine builder trees of two main_cases sides are counted (information).
  x0settings --a ROWS ... --b ROWS ... [--days D]: two sets of main_cases run rows recorded the same run settings
           (RUN_KEYS; e.g. the regime panel's rows against the 96-case rows of the same arm); exit 1 otherwise.
  x0trees  --a ROWS ... --b ROWS ... [--expect N]: two sets of main_cases rows give the same tree for every arm both
           record on the case-points in common (e.g. SB at this commit against stored SB-P2 rows); exit 1 otherwise.
Fits: --save-fits DIR keeps each fit (R, X, delta and its program record) as DIR/<case>_d<days>_<arm>_a<alpha>.npz;
--fits DIR [DIR ...] reads earlier fits (read only), each reused only for the same data (md5), arm and alpha. One fit
per (case-point, arm, alpha) serves every eps_r, beta and pair rule (flynn.library(..., fitted=...)).
--shard I/K: the I-th of K parts of the case-points (sorted by meters, largest first, dealt in a snake order).
Seeds above 92 are refused in every mode before any case is built; EDP layouts are not this runner's (P1.4).

Run from topology_study (PYTHONPATH=.):
    python -B experiments/node_miqp/diagnostics/passive_tol.py run --seeds 81,82,83 --days 8,6,5 --out OUT
        [--methods park,flynn,flynn_v0] [--save-fits DIR] [--fits DIR ...] [--shard I/K] [--names N,...]
    python -B experiments/node_miqp/diagnostics/passive_tol.py grid --seeds 81,82,83 --days 8,6,5 --libs DIR
        --save-fits DIR [--fits DIR ...] --out OUT [--shard I/K]
    python -B experiments/node_miqp/diagnostics/passive_tol.py choose OUT [OUT ...] --libs DIR --out TUNE.json
        [--partial]
    python -B experiments/node_miqp/diagnostics/passive_tol.py apply --seeds 84,85,86 --days 8,6,5 --tune-file TUNE.json
        --out OUT [--with-original] [--save-fits DIR] [--fits DIR ...] [--shard I/K]
    python -B experiments/node_miqp/diagnostics/passive_tol.py table OUT [OUT ...] [--bt BT_ROWS ...] [--tol-file TOL]
        [--x0 ROWS ...] [--starts ROWS ...] [--tune-file TUNE.json]
"""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
import time
from argparse import Namespace
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
import builder_tol as BT                                        # noqa: E402

GRID_EPS = (0., .01, .02, .04, .08, .16)       # eps_r, fractions of the median fitted root depth (the registration)
GRID_ALPHA = (.001, .01, .1)                   # alpha, flynn only (the registration)
ORIGINAL = dict(eps_r=0., alpha=.01, beta=(1., 0., 0., 0.))   # flynn.DEFAULTS' tuning parameters (the original row)
FLYNN = ("flynn", "flynn_v0")
METHODS = ("park", *FLYNN)
RULES = ("global", "lambda")                   # flynn.GLOBAL (the arms'), flynn.LAMBDA (the labelled reading)
TUNING_SEEDS, L8, LENGTHS, PER_SEED, MAX_SEED = BT.TUNING_SEEDS, BT.L8, BT.LENGTHS, BT.PER_SEED, BT.MAX_SEED
SETS = BT.SETS
KIND = "flynn_tune"
VERSION = 1
CRITERION = ("per arm and per length, with the original selection (argmin F_sen): (1) most MAST meters kept pooled over "
             "the length's tuning case-points (a failed case-point keeps 0); (2) higher mean line F1 (exact); (3) fewer "
             "false lines; (4) nearest the original: smaller eps_r, then alpha nearer 0.01 (|alpha - 0.01|); ties = "
             "equal integers; then beta by logistic IRLS (flynn.fit_beta) at the chosen values, label 1 = a candidate "
             "with the library's maximum MAST meters kept")
LAMBDA_NOTE = "labelled sensitivity: FT26 2.5.4's pair rule on the same fit; never an arm's row"


class Refused(SystemExit):
    def __init__(self, why):
        super().__init__(f"PASSIVE_TOL REFUSED: {why}")


key = BT.key


def akey(alpha):
    """An arm's alpha as rows and file names write it: '0.01'; '-' for flynn_v0 (no alpha)."""
    return "-" if alpha is None else key(alpha)


def alphas(arm):
    return GRID_ALPHA if arm == "flynn" else (None,)


def params_of(arm, eps_r=0., alpha=None, beta=None):
    """flynn.library's params for an arm: eps_r and beta always, alpha for flynn only."""
    p = dict(eps_r=float(eps_r), beta=tuple(float(x) for x in (beta or ORIGINAL["beta"])))
    if arm == "flynn":
        p["alpha"] = float(ORIGINAL["alpha"] if alpha is None else alpha)
    return p


def jsonable(x):
    import numpy as np
    if isinstance(x, np.generic):
        return x.item()
    if isinstance(x, np.ndarray):
        return x.tolist()
    return str(x)


def md5_file(p):
    return hashlib.md5(Path(p).read_bytes()).hexdigest()


# ------------------------------------------------------------------ the tuning file (choose's JSON)
def registered(meta):
    """The unmet conditions of a tuning file for use outside the tuning cases (empty: a registration): choose's kind and
    version, partial false, the registered grids, the three lengths, a choice for each arm and length."""
    meta = meta or {}
    if meta.get("kind") != KIND:
        return [f"not choose's JSON (kind {KIND})"]
    why = []
    if int(meta.get("version", 0)) < VERSION:
        why.append(f"version {meta.get('version')}, not {VERSION}")
    if meta.get("partial") is not False:
        why.append("partial (a smoke)")
    if meta.get("grid_eps") != list(GRID_EPS) or meta.get("grid_alpha") != list(GRID_ALPHA):
        why.append(f"grids eps {meta.get('grid_eps')} / alpha {meta.get('grid_alpha')}, not the registered "
                   f"{list(GRID_EPS)} / {list(GRID_ALPHA)}")
    if meta.get("lengths") != list(LENGTHS):
        why.append(f"lengths {meta.get('lengths')}, not {list(LENGTHS)}")
    if meta.get("pair_rule") != "global":
        why.append(f"pair rule {meta.get('pair_rule')!r}, not the registered 'global'")
    chosen = meta.get("chosen") or {}
    why += [f"no choice for {a} at {d} days" for a in FLYNN for d in LENGTHS if str(d) not in (chosen.get(a) or {})]
    return why


def tune_params(meta, arm, days):
    """The calibrated params of an arm at a length (choose's chosen values); Refused when absent."""
    c = ((meta or {}).get("chosen") or {}).get(arm, {}).get(str(days))
    if not c:
        raise Refused(f"the tuning file has no value for {arm} at {days} days")
    return params_of(arm, c["eps_r"], c.get("alpha"), c["beta"])


def read_tune(path):
    """(meta, commit, source label) of a tuning file; commit None when it is not tracked and unmodified here."""
    if not path:
        return None, None, None
    p = Path(path)
    if not p.is_file():
        raise Refused(f"--tune-file {path}: no such file")
    meta = json.loads(p.read_text(encoding="utf-8"))
    return meta, BT.committed(str(p)), f"{p.name} (md5 {md5_file(p)})"


# ------------------------------------------------------------------ case-points
def parse_names(spec):
    return frozenset(x for x in spec.split(",") if x) if spec else None


def shard_of(points, spec):
    """The I-th of K parts (spec 'I/K', I from 1): the case-points sorted by meters (largest first), then name and days,
    dealt in a snake order (1..K, K..1, ...), so that every part gets a like share of the large ones."""
    if not spec:
        return points
    i, k = (int(x) for x in spec.split("/"))
    if not 1 <= i <= k:
        raise Refused(f"--shard {spec}: I must lie in 1..K")
    order = sorted(points, key=lambda p: (-p[0].n, p[0].name, -p[1]))
    mine = []
    for j, p in enumerate(order):
        r, q = divmod(j, k)
        if (q if r % 2 == 0 else k-1-q) == i-1:
            mine.append(p)
    return mine


def case_points(args, flynn, mode):
    """[(case, days)] as main_cases run builds them; seeds, layouts, pool, mode and the tuning file checked before any
    case is built. flynn: whether a Flynn arm runs (the tuning-case rule applies)."""
    from ptid.runs import main_cases as mc
    seeds, layouts, pool = tuple(args.seeds), tuple(args.layouts), args.pool
    if any(s > MAX_SEED for s in seeds):
        raise Refused(f"seeds {seeds}: none above {MAX_SEED}")
    if any(x.startswith("F") or x not in mc.MAIN for x in layouts):
        raise Refused(f"layouts {layouts}: the main development layouts only (EDP feeders are P1.4's, through edp_wg)")
    tuning = set(seeds) <= set(TUNING_SEEDS) and set(layouts) <= set(L8) and pool == "dev"
    if mode == "grid" and not tuning:
        raise Refused(f"the grid (tuning) runs on seeds {TUNING_SEEDS}, layouts L8, pool dev only; not seeds {seeds}, "
                      f"layouts {layouts}, pool {pool}")
    if mode == "grid" and getattr(args, "tune_file", None):
        raise Refused("grid with a tuning file: one mode per run")
    if mode == "apply" and not args.tune_meta:
        raise Refused("apply needs --tune-file (choose's JSON)")
    if flynn and not tuning:
        if not args.tune_commit:
            raise Refused(f"seeds {seeds} / layouts {layouts} / pool {pool}: the Flynn arms run outside the tuning cases "
                          f"only with a committed tuning file (choose's JSON, tracked and unmodified), not "
                          f"{args.tune_source!r} (the registration: fixed and committed before any seed 84-86 row)")
        why = registered(args.tune_meta)
        if why:
            raise Refused(f"{args.tune_source!r} is not a registered tuning ({'; '.join(why)})")
    if mode == "apply":
        for arm in args.methods:
            for d in args.days:
                tune_params(args.tune_meta, arm, d)         # every arm has its length's value, before any case
    out = []
    for d in args.days:
        cases = mc.with_settings(mc.instances(seeds, loads="edp", pool=pool, layouts=layouts, per_seed=args.per_seed),
                                 Namespace(days=d, v_noise=0., cable_scale=1.))
        out += [(f, d) for f in mc.only_names(cases, args.names)]
    return shard_of(out, getattr(args, "shard", None))


# ------------------------------------------------------------------ fits
def fit_name(f, days, arm, alpha):
    return f"{f.name}_d{days}_{arm}_a{akey(alpha)}.npz"


def load_fit(dirs, f, days, arm, alpha, md5):
    """A saved fit of the same case-point, arm and alpha (fitted dict for flynn.library, its record) or None. A file of
    the same name with other data or settings stops the run (FIT MISMATCH)."""
    import numpy as np
    for d in dirs or ():
        p = Path(d)/fit_name(f, days, arm, alpha)
        if not p.is_file():
            continue
        with np.load(p, allow_pickle=False) as z:
            meta = json.loads(str(z["meta"]))
            R, X, delta = (np.array(z[k], float) for k in ("R", "X", "delta"))
        if meta.get("data_md5") != md5 or meta.get("arm") != arm or meta.get("alpha") != alpha:
            raise SystemExit(f"FIT MISMATCH: {p.name} holds {meta.get('arm')} alpha {meta.get('alpha')} on data "
                             f"{meta.get('data_md5')}, not {arm} alpha {alpha} on {md5}")
        fitted = dict(arm=arm, settings=dict(alpha=alpha), R=R, X=X, delta=delta)
        rec = dict(meta["record"], reused=True, source=f"{p.name} (md5 {md5_file(p)})")
        return fitted, rec
    return None


def solve_fit(data, f, days, arm, alpha, md5, write=None):
    """One Flynn program (flynn.library at the arm's defaults with alpha): (fitted or None, record). A failure (the
    identifiability guard, the solver, the data) gives (None, record with the error and its kind)."""
    import gurobipy as gp
    import numpy as np
    from ptid.runs import flynn
    import flynn_check
    diagnostics = {}
    t0 = time.perf_counter()
    try:
        out = flynn.library(data["P"], data["Q"], data["Y"], data["V0sq"], arm == "flynn_v0",
                            None if alpha is None else dict(alpha=alpha), diagnostics)
    except (ValueError, RuntimeError, gp.GurobiError, np.linalg.LinAlgError) as exc:
        return None, dict(status="failed", error=str(exc), failure=flynn_check.failure_kind(str(exc)),
                          seconds=round(time.perf_counter()-t0, 2), program=diagnostics.get("program"),
                          guard={k: diagnostics.get(k) for k in ("collinear_meters", "collinear_kinds",
                                                                 "unidentified_pairs") if k in diagnostics},
                          reused=False)
    rec = dict(status="ok", seconds=round(time.perf_counter()-t0, 2), program=diagnostics.get("program"),
               guard={k: diagnostics.get(k) for k in ("collinear_meters", "collinear_kinds", "collinear_ratios",
                                                      "unidentified_pairs") if k in diagnostics}, reused=False)
    rec = json.loads(json.dumps(rec, default=jsonable))
    fitted = dict(arm=arm, settings=dict(alpha=alpha), R=out["R"], X=out["X"], delta=out["delta"])
    if write:
        p = Path(write)/fit_name(f, days, arm, alpha)
        p.parent.mkdir(parents=True, exist_ok=True)
        if p.exists():
            raise SystemExit(f"FIT EXISTS: {p} (never overwritten)")
        meta = dict(case=f.name, days=days, arm=arm, alpha=alpha, data_md5=md5, record=rec,
                    code=__import__("ptid.runs.node_study", fromlist=["code_version"]).code_version())
        tmp = p.with_name(p.name+".part.npz")
        np.savez_compressed(tmp, R=out["R"], X=out["X"], delta=out["delta"], meta=np.array(json.dumps(meta)))
        tmp.replace(p)
        rec = dict(rec, saved=p.name)
    return fitted, rec


def get_fit(data, f, days, arm, alpha, md5, reads, write, cache):
    """The case-point's fit of (arm, alpha): from this run's cache, a saved file, or solved (and saved)."""
    k = (arm, alpha)
    if k not in cache:
        got = load_fit([*(reads or ()), *([write] if write else [])], f, days, arm, alpha, md5)
        cache[k] = got if got is not None else solve_fit(data, f, days, arm, alpha, md5, write)
    return cache[k]


# ------------------------------------------------------------------ one Flynn entry
def kept_of(tree, f):
    """MAST meters kept (builder_tol.measure's first figure)."""
    from ptid.runs import main_cases as mc
    return f.n-mc.mast_metrics([tuple(C) for C in tree], f)["mast_distance"]


def entry(data, f, arm, params, rule, fit, with_library=False):
    """One Flynn tree from a fit: dict(status, tree, metrics (builder_tol.measure; failed: nothing found), params, rule,
    library summary, grouping, program) and, with_library, (F, kept per candidate) for beta."""
    import gurobipy as gp
    import numpy as np
    from ptid.runs import flynn
    import flynn_check
    fitted, rec = fit
    base = dict(params={k: (list(v) if isinstance(v, tuple) else v) for k, v in params.items()}, rule=rule,
                program=rec)
    if rule != "global":
        base["note"] = LAMBDA_NOTE
    if fitted is None:
        e = dict(base, status="failed", error=rec["error"], failure=rec["failure"], tree=None, seconds=0.,
                 metrics=flynn_check.measure(None, f))
        return (e, None) if with_library else e
    diagnostics = {}
    t0 = time.perf_counter()
    try:
        out = flynn.library(data["P"], data["Q"], data["Y"], data["V0sq"], arm == "flynn_v0", params, diagnostics,
                            rule, fitted)
    except (ValueError, RuntimeError, gp.GurobiError, np.linalg.LinAlgError) as exc:
        e = dict(base, status="failed", error=str(exc), failure=flynn_check.failure_kind(str(exc)), tree=None,
                 seconds=round(time.perf_counter()-t0, 2), metrics=flynn_check.measure(None, f))
        return (e, None) if with_library else e
    trees, sel = out["trees"], out["selected"]
    distinct = list(dict.fromkeys(trees))
    kd = {t: kept_of(t, f) for t in distinct}
    kept = [kd[t] for t in trees]
    best = max(range(len(trees)), key=lambda c: (kept[c], -c))
    g = diagnostics.get("grouping") or {}
    e = dict(base, status="ok", error=None, tree=[list(C) for C in trees[sel]], metrics=BT.measure(trees[sel], f),
             seconds=round(time.perf_counter()-t0, 2),
             library=dict(size=len(trees), distinct=len(distinct), selected=sel, selected_kept=kept[sel],
                          first_kept=kept[0], truth_selected_best=dict(index=best, kept=kept[best],
                                                                        note="truth-selected: never deployable")),
             grouping={k: g.get(k) for k in ("library_size", "cap_hit", "wall_hit", "median_root_depth",
                                             "distinct_trees", "selected", "first_par_under_s", "first_decisions",
                                             "s_sibling") if k in g})
    e = json.loads(json.dumps(e, default=jsonable))
    if with_library:
        return e, (np.asarray(out["features"], float), np.asarray(kept, int))
    return e


def park_entry(data, f):
    """Park as passive_baselines.run_baseline gives it (a failed run counts as nothing found)."""
    from ptid.runs import passive_baselines as pb
    import flynn_check
    r = pb.run_baseline("park", data["P"], data["Q"], data["Y"], data["V0sq"])
    e = dict(status=r["status"], error=r.get("error"), seconds=round(r["seconds"], 2),
             tree=None if r["tree"] is None else [list(C) for C in r["tree"]],
             metrics=flynn_check.measure(r["tree"], f), diagnostics=r.get("diagnostics"))
    if r["status"] != "ok":
        e["failure"] = flynn_check.failure_kind(r.get("error"))
    return json.loads(json.dumps(e, default=jsonable))


# ------------------------------------------------------------------ the modes' rows
def point(args, f, days, mode):
    """One case-point's row in mode run, grid or apply."""
    import numpy as np
    t0 = time.perf_counter()
    data = BT.data_of(f)
    assert len(data["P"]) == f.hours == 24*days, (f.name, len(data["P"]), f.hours, days)
    md5 = BT.data_md5(data)
    row = dict(feeder=f.name, days=days, hours=f.hours, n=f.n, seed=f.seed, layout=f.name.split("_")[3],
               data="passive", data_md5=md5, mode=mode)
    cache, reads, write = {}, getattr(args, "fits", None), getattr(args, "save_fits", None)
    fit = lambda arm, alpha: get_fit(data, f, days, arm, alpha, md5, reads, write, cache)
    flynn_arms = [m for m in args.methods if m in FLYNN]
    if mode == "run":
        row["methods"] = {}
        if "park" in args.methods:
            row["methods"]["park"] = park_entry(data, f)
        for arm in flynn_arms:
            fa = fit(arm, None if arm == "flynn_v0" else ORIGINAL["alpha"])
            e = entry(data, f, arm, params_of(arm), "global", fa)
            e["label"] = "original (eps_r unpublished, set to 0 (R))" if arm == "flynn" else \
                "flynn_v0: labelled sensitivity (measured PCC voltage), never the original row"
            e["lambda_reading"] = entry(data, f, arm, params_of(arm), "lambda", fa)
            row["methods"][arm] = e
    elif mode == "grid":
        row.update(grid_eps=list(GRID_EPS), grid_alpha=list(GRID_ALPHA), grid={})
        libs = {}
        for arm in flynn_arms:
            row["grid"][arm] = {}
            for alpha in alphas(arm):
                fa = fit(arm, alpha)
                cell = row["grid"][arm][akey(alpha)] = dict(fit=fa[1])
                for rule in RULES:
                    cell[rule] = {}
                    for eps in GRID_EPS:
                        e, lib = entry(data, f, arm, params_of(arm, eps, alpha), rule, fa, with_library=True)
                        e.pop("program", None)                      # the cell's fit record holds it
                        cell[rule][key(eps)] = e
                        if lib is not None:
                            libs[f"{arm}__a{akey(alpha)}__e{key(eps)}__{rule}__F"] = lib[0]
                            libs[f"{arm}__a{akey(alpha)}__e{key(eps)}__{rule}__kept"] = lib[1]
        p = Path(args.libs)/f"{f.name}_d{days}.npz"
        p.parent.mkdir(parents=True, exist_ok=True)
        if p.exists():
            raise SystemExit(f"LIBS EXIST: {p} (never overwritten)")
        tmp = p.with_name(p.name+".part.npz")
        np.savez_compressed(tmp, **libs)
        tmp.replace(p)
        row["libs"] = dict(file=p.name, md5=md5_file(p), libraries=len(libs)//2)
    else:                                                   # apply
        row.update(calibrated={}, tune_source=args.tune_source, tune_commit=args.tune_commit,
                   label=label_of([f.seed], [row["layout"]], args.tune_meta))
        for arm in flynn_arms:
            p = tune_params(args.tune_meta, arm, days)
            fa = fit(arm, p.get("alpha"))
            e = entry(data, f, arm, p, "global", fa)
            e["lambda_reading"] = dict(entry(data, f, arm, p, "lambda", fa),
                                       note=LAMBDA_NOTE+" (at the arm's calibrated values)")
            row["calibrated"][arm] = e
        if args.with_original:
            row["methods"] = {}
            for arm in flynn_arms:
                fa = fit(arm, None if arm == "flynn_v0" else ORIGINAL["alpha"])
                e = entry(data, f, arm, params_of(arm), "global", fa)
                e["label"] = "original (eps_r unpublished, set to 0 (R))" if arm == "flynn" else \
                    "flynn_v0: labelled sensitivity (measured PCC voltage), never the original row"
                e["lambda_reading"] = entry(data, f, arm, params_of(arm), "lambda", fa)
                row["methods"][arm] = e
    row["fits"] = {f"{a}|{akey(al)}": dict(status=r["status"], reused=r.get("reused"), seconds=r.get("seconds"),
                                           source=r.get("source") or r.get("saved"))
                   for (a, al), (_, r) in cache.items()}
    row["seconds"] = round(time.perf_counter()-t0, 1)
    return row


def cal_label(seeds, layouts, probed=False):
    """A calibrated method's label by the seeds and the layouts of its case-points (D21: in-sample on the tuning cases,
    held out elsewhere): in-sample only on the tuning cases (seeds 81-83 and layouts L8); held-out dev on seeds 84-86
    (L8); held-out layouts on layouts the tuning never saw (the regime panel), whatever the seeds; EDP; mixed otherwise
    (P1 review F5: other layouts on 81-83 are not in-sample)."""
    s, lay = set(seeds), set(layouts)
    if any(x.startswith("F") for x in lay):
        out = "calibrated, EDP"
    elif lay <= set(L8):
        out = ("calibrated, tuning seeds (in-sample)" if s <= set(TUNING_SEEDS) else
               "calibrated, held-out dev" if not s & set(TUNING_SEEDS) else "calibrated, mixed seeds")
    elif not lay & set(L8):
        out = "calibrated, held-out layouts (not tuned)"
    else:
        out = "calibrated, mixed layouts (tuned and not tuned)"
    return out + (", probed data" if probed else "")


def label_of(seeds, layouts, meta=None):
    """The calibrated rows' label (cal_label), marked when the tuning file is partial (a smoke)."""
    part = " (a partial tuning: a smoke)" if meta is not None and meta.get("partial") is not False else ""
    return cal_label(seeds, layouts) + part


def run_mode(args, mode):
    from ptid.runs.node_study import code_version
    args.methods = tuple(args.methods)
    if any(m not in METHODS for m in args.methods):
        raise Refused(f"methods {args.methods}: of {METHODS}")
    if mode in ("grid", "apply") and "park" in args.methods:
        raise Refused(f"{mode}: the Flynn arms only (Park has no tuning parameter)")
    args.tune_meta, args.tune_commit, args.tune_source = read_tune(getattr(args, "tune_file", None))
    if mode == "grid" and not args.libs:
        raise Refused("grid needs --libs DIR (the libraries' features for beta)")
    if mode == "grid" and not args.save_fits:
        raise Refused("grid needs --save-fits DIR (one fit per (case-point, arm, alpha), reused by apply)")
    points = case_points(args, any(m in FLYNN for m in args.methods), mode)
    out = Path(args.out)
    done = set()
    if out.exists():
        with open(out, encoding="utf-8") as fh:
            done = {(r["feeder"], r["days"], r["mode"]) for r in map(json.loads, filter(str.strip, fh))}
    todo = [(f, d) for f, d in points if (f.name, d, mode) not in done][:args.limit or None]
    print(f"{len(todo)} case-points to run ({len(done)} done), mode {mode}, methods {','.join(args.methods)}"
          f"{f', shard {args.shard}' if args.shard else ''}{f', tuning {args.tune_source}' if args.tune_source else ''}"
          f" -> {out.name}", flush=True)
    code = code_version()
    for f, d in todo:
        row = point(args, f, d, mode)
        row["code"] = code
        out.parent.mkdir(parents=True, exist_ok=True)
        with open(out, "a", encoding="utf-8") as fh:
            fh.write(json.dumps(row, default=jsonable)+"\n")
        print(f"{f.name} {d} d: {summary(row)}; {row['seconds']:.0f} s{peak_rss()}", flush=True)
    print(f"PASSIVE_TOL {mode.upper()} DONE: {len(todo)} case-points, methods {','.join(args.methods)}{peak_rss()}")


def peak_rss():
    """The text "; peak RSS x.xx GB": this process's peak so far (Gurobi runs in it; Linux ru_maxrss in KiB); empty
    where the resource module is missing (Windows). Printed, never in a row (P1 review F8: the Flynn spec asks for the
    largest feeder's memory on the server)."""
    try:
        import resource
    except ImportError:
        return ""
    return f"; peak RSS {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/2**20:.2f} GB"


def summary(row):
    """One line per row: MAST meters kept of each entry."""
    k = lambda e: f"{e['metrics']['kept']}/{e['metrics']['n']}" + ("" if e["status"] == "ok" else f" {e['status']}")
    parts = []
    for m, e in (row.get("methods") or {}).items():
        parts.append(f"{m} {k(e)}" + (f" (lambda {k(e['lambda_reading'])})" if "lambda_reading" in e else ""))
    for m, e in (row.get("calibrated") or {}).items():
        parts.append(f"{m} calibrated {k(e)}")
    for arm, cells in (row.get("grid") or {}).items():
        for a, cell in cells.items():
            parts.append(f"{arm} a{a} fit {cell['fit']['status']}: " + " ".join(
                f"{eps}:{v['metrics']['kept']}" for eps, v in cell["global"].items()))
    return "; ".join(parts)


# ------------------------------------------------------------------ choose
def read(paths):
    rows = []
    for p in paths:
        with open(p, encoding="utf-8") as fh:
            rows += [json.loads(x) for x in fh if x.strip()]
    return rows


def pooled(ms):
    """(kept, n, F1 sum exact, false, right, rb, nb, cab, ncab, exact, failed, cases) over measures (failed: zeros)."""
    return dict(kept=sum(m["kept"] for m in ms), n=sum(m["n"] for m in ms), f1=sum(map(BT.f1_exact, ms), Fraction(0)),
                false=sum(m["false"] for m in ms), right=sum(m["right"] for m in ms), rb=sum(m["rb"] for m in ms),
                nb=sum(m["nb"] for m in ms), cab=sum(m["cab"] for m in ms), ncab=sum(m["ncab"] for m in ms),
                exact=sum(m["exact"] for m in ms), failed=sum(bool(m.get("failed")) for m in ms), cases=len(ms))


def cands(arm):
    return [(eps, a) for a in alphas(arm) for eps in GRID_EPS]


def ckey(c):
    return f"eps_r={key(c[0])}" + ("" if c[1] is None else f",alpha={key(c[1])}")


def pick(rows, arm, rule="global"):
    """The registered criterion's choice of (eps_r, alpha) for an arm over rows (one length)."""
    score = {c: pooled([r["grid"][arm][akey(c[1])][rule][key(c[0])]["metrics"] for r in rows]) for c in cands(arm)}
    near = lambda c: (c[0], 0. if c[1] is None else abs(c[1]-ORIGINAL["alpha"]))
    best = max(score, key=lambda c: (score[c]["kept"], score[c]["f1"], -score[c]["false"], tuple(-x for x in near(c))))
    return best, score


def grid_set(rows):
    """Checks one length's rows: grid rows of the tuning cases with the registered grids, each case-point once; returns
    the number of the length's tuning case-points missing."""
    if not rows or any(r.get("mode") != "grid" for r in rows):
        raise Refused(f"choose reads grid rows only, not modes {sorted({str(r.get('mode')) for r in rows})}")
    if any(r.get("data", "passive") != "passive" for r in rows):
        raise Refused("probed rows never enter the tuning (D21)")
    seen = [(r["layout"], int(r["feeder"].split("_")[4]), r["seed"]) for r in rows]
    if len(set(seen)) != len(seen):
        raise Refused("a case-point appears twice")
    if not {s for *_, s in seen} <= set(TUNING_SEEDS) or not {x for x, *_ in seen} <= set(L8) or \
            any(BT.parse_name(r["feeder"])[0] != "dev" for r in rows):
        raise Refused("choose reads the tuning cases only (seeds 81-83, L8, pool dev)")
    if any(r.get("grid_eps") != list(GRID_EPS) or r.get("grid_alpha") != list(GRID_ALPHA) for r in rows):
        raise Refused(f"rows with other grids than eps {list(GRID_EPS)} / alpha {list(GRID_ALPHA)}")
    if any(set(r["grid"]) != set(FLYNN) for r in rows):
        raise Refused("rows without both Flynn arms")
    want = {(x, i, s) for x in L8 for i in range(PER_SEED) for s in TUNING_SEEDS}
    return len(want-set(seen))


def libraries(rows, libs, arm, c, rule="global"):
    """[(F, labels, kept)] of the rows' libraries at (eps_r, alpha) c (failed case-points have none); each libs file's
    md5 checked against its row's."""
    import numpy as np
    out = []
    for r in rows:
        e = r["grid"][arm][akey(c[1])][rule][key(c[0])]
        if e["status"] != "ok":
            continue
        p = Path(libs)/r["libs"]["file"]
        if md5_file(p) != r["libs"]["md5"]:
            raise Refused(f"{p.name}: md5 differs from its row's")
        with np.load(p, allow_pickle=False) as z:
            F = np.array(z[f"{arm}__a{akey(c[1])}__e{key(c[0])}__{rule}__F"], float)
            kept = np.array(z[f"{arm}__a{akey(c[1])}__e{key(c[0])}__{rule}__kept"], int)
        if len(kept) != e["library"]["size"] or kept[e["library"]["selected"]] != e["library"]["selected_kept"]:
            raise Refused(f"{p.name}: the library of {arm} {ckey(c)} {rule} does not match its row")
        out.append((F, (kept == kept.max()).astype(float), kept))
    return out


def beta_of(libs):
    """flynn.fit_beta on the libraries and the in-sample selection's MAST meters kept (labelled)."""
    from ptid.runs import flynn
    if not libs:
        return dict(beta=list(ORIGINAL["beta"]), fit=None, note="no library: the original beta")
    fit = flynn.fit_beta([(F, lab) for F, lab, _ in libs])
    sel = [int(kept[flynn.select(F, fit["beta"])]) for F, _, kept in libs]
    sen = [int(kept[flynn.select(F, ORIGINAL["beta"])]) for F, _, kept in libs]
    return dict(beta=list(fit["beta"]), fit=dict(fit, beta=list(fit["beta"]), libraries=len(libs),
                                                  candidates=int(sum(len(k) for *_, k in libs)),
                                                  positives=int(sum(lab.sum() for _, lab, _ in libs))),
                in_sample=dict(kept_beta=sum(sel), kept_f_sen=sum(sen), best_possible=int(sum(k.max() for *_, k in libs)),
                               note="in-sample on the tuning libraries (truth used to fit; never a held-out figure)"))


def score_json(p):
    out = {k: v for k, v in p.items() if k != "f1"}
    return dict(out, f1_mean=float(p["f1"]/p["cases"]) if p["cases"] else None, f1_sum=str(p["f1"]))


HEAD = ("| arm | values | MAST accuracy | right paths | behind cabinets | exact cabinet lines | line F1 (mean) | "
        "false lines | exact trees | failed |\n| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |")


def fmt(p):
    pct = lambda a, b: f"{100*a/max(b, 1):.1f}%"
    return (f"{pct(p['kept'], p['n'])} ({p['kept']}/{p['n']}) | {pct(p['right'], p['n'])} | {pct(p['rb'], p['nb'])} | "
            f"{p['cab']}/{p['ncab']} | {float(p['f1'])/max(p['cases'], 1):.3f} | {p['false']} | {p['exact']} | "
            f"{p['failed']}")


def choose(args):
    from ptid.runs.node_study import code_version
    if Path(args.out).exists():
        raise Refused(f"--out {args.out} exists (choose never overwrites; give a new file)")
    rows = read(args.rows)
    if not rows:
        raise Refused("no rows")
    lengths = sorted({r["days"] for r in rows}, reverse=True)
    chosen, table, lam, missing = {a: {} for a in FLYNN}, {a: {} for a in FLYNN}, {a: {} for a in FLYNN}, {}
    for d in lengths:
        sel = [r for r in rows if r["days"] == d]
        missing[d] = grid_set(sel)
        print(f"\n### {d} passive days: {len(sel)} case-points (seeds {sorted({r['seed'] for r in sel})}), pair rule "
              f"GLOBAL (the arms'), selection argmin F_sen\n{HEAD}")
        for arm in FLYNN:
            best, score = pick(sel, arm)
            b = beta_of(libraries(sel, args.libs, arm, best))
            chosen[arm][str(d)] = dict(eps_r=best[0], **({} if best[1] is None else dict(alpha=best[1])),
                                       beta=b["beta"], beta_fit=b["fit"], in_sample=b.get("in_sample"))
            table[arm][str(d)] = {ckey(c): score_json(score[c]) for c in cands(arm)}
            for c in cands(arm):
                print(f"| {arm} | {ckey(c)}{' (chosen)' if c == best else ''}"
                      f"{' (original)' if c in ((0., None), (0., ORIGINAL['alpha'])) else ''} | {fmt(score[c])} |")
            if b.get("in_sample"):
                s = b["in_sample"]
                print(f"| {arm} | beta {[round(x, 4) for x in b['beta']]} (in-sample, truth-fitted) | MAST meters kept "
                      f"{s['kept_beta']} with beta, {s['kept_f_sen']} with F_sen, at most {s['best_possible']} | | | | | | |")
            for name, lay in SETS.items():
                part = [r for r in sel if r["layout"] in lay]
                if part:
                    p0 = pooled([r["grid"][arm][akey(alphas(arm)[0] if arm == "flynn_v0" else ORIGINAL["alpha"])]
                                 ["global"]["0"]["metrics"] for r in part])
                    pb = pooled([r["grid"][arm][akey(best[1])]["global"][key(best[0])]["metrics"] for r in part])
                    print(f"| {arm} set {name} ({len(part)}) | original {p0['kept']}/{p0['n']}; chosen "
                          f"{pb['kept']}/{pb['n']} | | | | | | | |")
            lb, ls = pick(sel, arm, "lambda")
            lbeta = beta_of(libraries(sel, args.libs, arm, lb, "lambda"))
            lam[arm][str(d)] = dict(eps_r=lb[0], **({} if lb[1] is None else dict(alpha=lb[1])), beta=lbeta["beta"],
                                    beta_fit=lbeta["fit"], in_sample=lbeta.get("in_sample"),
                                    table={ckey(c): score_json(ls[c]) for c in cands(arm)})
            print(f"| {arm}, lambda reading (labelled, never applied) | {ckey(lb)} | {fmt(ls[lb])} |")
    why = []
    if lengths != list(LENGTHS):
        why.append(f"lengths {lengths}, not {list(LENGTHS)}")
    why += [f"{d} days: {k} of the {len(L8)*PER_SEED*len(TUNING_SEEDS)} tuning case-points missing"
            for d, k in sorted(missing.items(), reverse=True) if k]
    if why and not args.partial:
        raise Refused("not a registration: " + "; ".join(why) + " (--partial for a smoke only)")
    out = dict(kind=KIND, version=VERSION, criterion=CRITERION, grid_eps=list(GRID_EPS), grid_alpha=list(GRID_ALPHA),
               seeds=list(TUNING_SEEDS), layouts=list(L8), per_seed=PER_SEED, lengths=lengths, pair_rule="global",
               original=dict(ORIGINAL, beta=list(ORIGINAL["beta"])), partial=bool(why), not_registered=why,
               chosen=chosen, table=table,
               lambda_reading=dict(note="the same choice under FT26 2.5.4's pair rule (LAMBDA), labelled; never "
                                        "applied (the arms' pair rule is GLOBAL, registered): a later decision",
                                   chosen=lam),
               inputs=[dict(file=Path(p).name, md5=md5_file(p)) for p in args.rows],
               libs=dict(files=len({r["libs"]["file"] for r in rows}),
                         md5=hashlib.md5("".join(sorted(r["libs"]["md5"] for r in rows)).encode()).hexdigest()),
               code=code_version(), written=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()))
    Path(args.out).write_text(json.dumps(out, indent=1, default=jsonable)+"\n", encoding="utf-8")
    brief = {a: {d: {k: v for k, v in c.items() if k in ("eps_r", "alpha", "beta")} for d, c in v.items()}
             for a, v in chosen.items()}
    print(f"\nchosen {brief}{' (PARTIAL: a smoke, not a registration: ' + '; '.join(why) + ')' if why else ''}"
          f" -> {args.out}")


# ------------------------------------------------------------------ the table
def case_of(name, hours):
    """The case of a name (main_cases' make_main), at `hours` (the truth and the measures do not read the data)."""
    from dataclasses import replace
    from ptid.runs import main_cases as mc
    pool, layout, draw, seed = BT.parse_name(name)
    return replace(mc.make_main(layout, seed, draw, pool), hours=hours)


def collect(args):
    """{(days, method label): {case name: measures}} and the Flynn solver records."""
    got, solver = {}, {}
    put = lambda d, label, name, m: got.setdefault((d, label), {}).__setitem__(name, m)
    tune = json.loads(Path(args.tune_file).read_text(encoding="utf-8")) if args.tune_file else None
    for r in read(args.rows):
        d, name = r["days"], r["feeder"]
        for m, e in (r.get("methods") or {}).items():
            lab = {"park": "park", "flynn": "flynn (original; eps_r unpublished, set to 0 (R))",
                   "flynn_v0": "flynn_v0 (labelled sensitivity)"}[m]
            put(d, lab, name, e["metrics"])
            if "lambda_reading" in e:
                put(d, f"{m}, lambda reading (labelled)", name, e["lambda_reading"]["metrics"])
            if m in FLYNN:
                solver.setdefault((d, lab), {})[name] = e
        for m, e in (r.get("calibrated") or {}).items():
            lab = f"{m} ({r.get('label')}){'' if m == 'flynn' else ', labelled sensitivity'}"
            put(d, lab, name, e["metrics"])
            put(d, f"{m}, lambda reading at its calibrated values (labelled)", name, e["lambda_reading"]["metrics"])
            solver.setdefault((d, lab), {})[name] = e
    tols = BT.parse_tol(args.tol_file) if args.tol_file else None
    for r in read(args.bt or ()):
        d, name = r["days"], r["feeder"]
        for b in BT.BUILDERS:
            put(d, b, name, r["metrics"][b]["0"])
            if tols:                                # labelled by the case-points the table shows (shown(); review F3)
                t = BT.tol_for(tols, b, d)
                if key(t) in r["metrics"][b]:
                    probed = ", probed data" if r.get("data") == "probed" else ""
                    put(d, f"{b.upper()}-t (tol {key(t)}{probed})", name, r["metrics"][b][key(t)])
        best = max(r["nine_metrics"].values(), key=lambda m: (m["kept"], BT.f1_exact(m)))
        put(d, "best of the nine builders (truth-selected, not deployable)", name, best)
    for r in read(args.x0 or ()):
        fd = r["feeder"]
        f = case_of(fd["name"], fd["hours"])
        for a, x in r["arms"].items():
            put(fd["hours"]//24, "SB-P2" if a == "SB" else a, fd["name"], BT.measure(x["tree"], f))
        if args.x0_builders and r.get("builder_trees"):     # the row's nine builder trees (tol 0, as builder_tol's)
            nine = {b: BT.measure([tuple(C) for C in t], f) for b, t in r["builder_trees"].items()}
            for b in BT.BUILDERS:
                put(fd["hours"]//24, b, fd["name"], nine[b])
            put(fd["hours"]//24, "best of the nine builders (truth-selected, not deployable)", fd["name"],
                max(nine.values(), key=lambda m: (m["kept"], BT.f1_exact(m))))
    for r in read(args.starts or ()):
        S = r["splits"]["1"]["start"]
        f = case_of(r["feeder"], S["hours"])
        put(S["hours"]//24, f"{r.get('refit_arm')} (5 + 0 start)" if S["hours"] == 120 else
            f"{r.get('refit_arm')} ({S['hours']//24} + 0 start)", r["feeder"], BT.measure(S["tree"], f))
    return got, solver, tune


ORDER = ("WG", "WG (5 + 0 start)", "SB-P2", "rnj", "rg", "RNJ-t", "RG-t", "park", "flynn (original", "flynn (calibrated",
         "flynn_v0 (labelled", "flynn_v0 (calibrated", "flynn, lambda", "flynn_v0, lambda", "best of the nine")


def order(label):
    return next((i for i, p in enumerate(ORDER) if label.startswith(p)), len(ORDER)), label


def shown(label, names):
    """A tolerance builder's label (collect: "RNJ-t (tol 0.04)") with cal_label of the case-points it is shown on
    ("RNJ-t (calibrated, held-out dev, tol 0.04)"): one method per builder and length whatever seeds its rows came
    from, so that --common keeps it (P1 review F3: labelled per row, the in-sample and held-out halves were two methods
    and the common case-points none); other labels unchanged."""
    head, sep, rest = label.partition(" (tol ")
    if not sep or head not in {f"{b.upper()}-t" for b in BT.BUILDERS}:
        return label
    parts = [BT.parse_name(n) for n in names]
    return f"{head} ({cal_label({x[3] for x in parts}, {x[1] for x in parts})}, tol {rest}"


def table(args):
    got, solver, tune = collect(args)
    for d in sorted({d for d, _ in got}, reverse=True):
        labels = sorted((lab for dd, lab in got if dd == d), key=order)
        names = {n for lab in labels for n in got[(d, lab)]}
        if args.common:                                     # only the case-points every method of this length has
            names = set.intersection(*(set(got[(d, lab)]) for lab in labels))
            for lab in labels:
                got[(d, lab)] = {n: m for n, m in got[(d, lab)].items() if n in names}
        print(f"\n### {d} passive days: {len(names)} case-points{' (common to every method)' if args.common else ''}, "
              f"seeds {sorted({BT.parse_name(n)[3] for n in names})}")
        for set_name, lay in (("pooled", None), *SETS.items()):
            print(f"\n{set_name}:\n| method | case-points | MAST accuracy | right paths | behind cabinets | exact cabinet "
                  f"lines | line F1 (mean) | false lines | exact trees | failed |\n| --- | ---: | ---: | ---: | ---: | "
                  f"---: | ---: | ---: | ---: | ---: |")
            for lab in labels:
                ms = [m for n, m in sorted(got[(d, lab)].items()) if lay is None or BT.parse_name(n)[1] in lay]
                if ms:
                    p = pooled(ms)
                    print(f"| {shown(lab, got[(d, lab)])} | {p['cases']} | {fmt(p)} |")
        rows = [(lab, [e for n, e in sorted(es.items()) if n in names]) for (dd, lab), es in solver.items() if dd == d]
        if rows:
            print("\nFlynn programs (solver check) and the grouping's search limits (not F23's own):\n| method | "
                  "case-points | program ok | Gurobi statuses | failed (guard / solver / data) | fits reused | cap hits | "
                  "wall hits |\n| --- | ---: | ---: | --- | --- | ---: | ---: | ---: |")
            for lab, es in sorted(rows, key=lambda x: order(x[0])):
                fails, stat = {}, {}
                for e in es:
                    if e["status"] != "ok":
                        fails[e.get("failure", "failed")] = fails.get(e.get("failure", "failed"), 0)+1
                    name = str(((e.get("program") or {}).get("program") or {}).get("status_name"))
                    stat[name] = stat.get(name, 0)+1
                print(f"| {lab} | {len(es)} | {sum(e['status'] == 'ok' for e in es)} | "
                      f"{', '.join(f'{v} {k}' for k, v in sorted(stat.items()))} | "
                      f"{', '.join(f'{v} {k}' for k, v in sorted(fails.items())) or '0'} | "
                      f"{sum(bool((e.get('program') or {}).get('reused')) for e in es)} | "
                      f"{sum(bool((e.get('grouping') or {}).get('cap_hit')) for e in es)} | "
                      f"{sum(bool((e.get('grouping') or {}).get('wall_hit')) for e in es)} |")
    if tune:
        print(f"\ntuning file: partial {tune.get('partial')}, chosen " + json.dumps(
            {a: {d: {k: v for k, v in c.items() if k in ('eps_r', 'alpha', 'beta')} for d, c in x.items()}
             for a, x in tune["chosen"].items()}))


# ------------------------------------------------------------------ the same data
def keyed(rows):
    """{(case name, days): what a row tells of its data}: main_cases rows (x + 0: the information ratio eta and the
    nine builder trees), day_replay start rows (the start's eta) and builder_tol / passive_tol rows (the data md5)."""
    out = {}
    for r in rows:
        if isinstance(r.get("feeder"), dict):
            k, v = (r["feeder"]["name"], r["feeder"]["hours"]//24), dict(eta=r["penalty"]["eta"],
                                                                         trees=r.get("builder_trees"))
        elif "splits" in r:
            S = r["splits"]["1"]["start"]
            k, v = (r["feeder"], S["hours"]//24), dict(eta=S["penalty"]["eta"])
        elif "data_md5" in r:
            k, v = (r["feeder"], r["days"]), dict(md5=r["data_md5"])
        else:
            raise SystemExit(f"SAMEDATA: a row of no known kind ({sorted(r)[:6]})")
        if k in out and {x: out[k].get(x) for x in ("eta", "md5")} != {x: v.get(x) for x in ("eta", "md5")}:
            raise SystemExit(f"SAMEDATA: {k} twice with other data on one side")
        out[k] = v
    return out


def samedata(args):
    """The two sides' case-points hold the same data: equal sets of (case, days) (--subset: A within B), the same
    information ratio (relative --rel) where both sides have it, the same data md5 where both have it; the nine builder
    trees where both are main_cases rows (information only: near-ties may differ off the server). Exit 1 otherwise."""
    from ptid.method.sets import canonical
    A, B = keyed(read(args.a)), keyed(read(args.b))
    common = sorted(set(A) & set(B))
    bad = []
    if args.expect and (len(A) != args.expect or len(common) != args.expect):
        bad.append(f"{len(A)} case-points on side A, {len(common)} in common, not {args.expect}")
    if set(A)-set(B) or (not args.subset and set(B)-set(A)):
        bad.append(f"{len(set(A)-set(B))} case-points only on side A, {len(set(B)-set(A))} only on side B")
    eta = md5 = same = trees = 0
    worst = 0.
    for k in common:
        a, b = A[k], B[k]
        if "eta" in a and "eta" in b:
            eta += 1
            rel = abs(a["eta"]-b["eta"])/max(abs(b["eta"]), 1e-300)
            worst = max(worst, rel)
            if rel > args.rel:
                bad.append(f"{k[0]} {k[1]} d: eta {a['eta']!r} vs {b['eta']!r}")
        if "md5" in a and "md5" in b:
            md5 += 1
            if a["md5"] != b["md5"]:
                bad.append(f"{k[0]} {k[1]} d: data md5 {a['md5']} vs {b['md5']}")
        if a.get("trees") and b.get("trees"):
            for x in a["trees"]:
                trees += 1
                same += canonical([tuple(C) for C in a["trees"][x]]) == canonical([tuple(C) for C in b["trees"][x]])
    if common and not eta+md5:
        bad.append("nothing to compare (no eta or data md5 on both sides)")
    text = (f"{len(common)} case-points in common (A {len(A)}, B {len(B)}); eta compared {eta} (largest relative "
            f"difference {worst:.1e}, limit {args.rel:g}); data md5 compared {md5}"
            + (f"; builder trees equal {same}/{trees} (information)" if trees else ""))
    if bad:
        print(f"SAMEDATA DIFFERS: {text}; " + "; ".join(bad[:20]) + (f"; ... {len(bad)-20} more" if len(bad) > 20 else ""))
        raise SystemExit(1)
    print(f"SAMEDATA OK: {text}")


RUN_KEYS = ("limits", "p_s.setting", "penalty.kind", "penalty.eta_hours", "feeder.v_noise",
            "feeder.excitation", "feeder.load_kw", "feeder.scale", "feeder.pf", "feeder.single_scale",
            "feeder.single_flex_kw", "feeder.r_shared", "feeder.pool", "arms")


def run_settings(r):
    """What a main_cases run row records of its run's settings (not of its case): RUN_KEYS, the arms by name."""
    out = {}
    for k in RUN_KEYS:
        v = r
        for part in k.split("."):
            v = v.get(part) if isinstance(v, dict) else None
        out[k] = sorted(v) if k == "arms" else v
    return json.dumps(out, sort_keys=True)


def x0settings(args):
    """Two sets of main_cases run rows recorded the same run settings (RUN_KEYS: limits, p_s, the penalty's kind and
    eta hours, the feeder's noise, excitation, load, scale, power factors, single-home settings, pool, the arms), and
    every row of side A the days --days; exit 1 otherwise. The load model (load_modelled: decided per case from its
    data, model_of) is counted, not compared."""
    A, B = read(args.a), read(args.b)
    sa, sb = {run_settings(r) for r in A}, {run_settings(r) for r in B}
    days = {r["feeder"]["hours"]//24 for r in A}
    bad = []
    if sa != sb or len(sa) != 1:
        bad.append(f"side A records {sorted(sa)}, side B {sorted(sb)}")
    if args.days and days != {args.days}:
        bad.append(f"side A's days {sorted(days)}, not {args.days}")
    if bad:
        print("X0SETTINGS DIFFER: " + "; ".join(bad))
        raise SystemExit(1)
    print(f"X0SETTINGS SAME: {len(A)} rows (A) and {len(B)} rows (B) record {sa.pop()}; the load modelled in "
          f"{sum(bool(r.get('load_modelled')) for r in A)} (A) and {sum(bool(r.get('load_modelled')) for r in B)} (B)")


def x0trees(args):
    """Side A's main_cases rows give the same trees as side B's for every arm both record, on the case-points (name,
    hours) in common (canonical lines): e.g. SB at this commit against the stored SB-P2 rows of an earlier commit (P1
    review F9; a difference may also be wall-clock solver noise, so the script runs it as information); --expect N:
    side A's case-points, all in common. Exit 1 otherwise."""
    from ptid.method.sets import canonical
    A = {(r["feeder"]["name"], r["feeder"]["hours"]): r for r in read(args.a)}
    B = {(r["feeder"]["name"], r["feeder"]["hours"]): r for r in read(args.b)}
    common = sorted(set(A) & set(B))
    n, same, diff = 0, 0, []
    for k in common:
        for arm in sorted(set(A[k]["arms"]) & set(B[k]["arms"])):
            n += 1
            ta, tb = (canonical([tuple(C) for C in X[k]["arms"][arm]["tree"]]) for X in (A, B))
            same += ta == tb
            if ta != tb:
                diff.append(f"{k[0]} {k[1]//24} d {arm}: {len(set(ta)-set(tb))} lines only in A, "
                            f"{len(set(tb)-set(ta))} only in B")
    text = f"{same} of {n} arm trees identical on {len(common)} case-points in common (A {len(A)}, B {len(B)})"
    bad = diff+([] if n else ["no arm tree on both sides"])
    if args.expect and (len(A) != args.expect or len(common) != args.expect):
        bad.append(f"{len(A)} case-points on side A, {len(common)} in common, not {args.expect}")
    if bad:
        print(f"X0TREES DIFFER: {text}; " + "; ".join(bad[:20]) + (f"; ... {len(bad)-20} more" if len(bad) > 20 else ""))
        raise SystemExit(1)
    print(f"X0TREES SAME: {text}")


# ------------------------------------------------------------------ main
def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="command", required=True)
    ints = lambda s: tuple(int(x) for x in s.split(","))
    for name in ("run", "grid", "apply"):
        r = sub.add_parser(name)
        r.add_argument("--seeds", type=ints, default=TUNING_SEEDS)
        r.add_argument("--days", type=ints, default=(8,))
        r.add_argument("--layouts", type=lambda s: tuple(s.split(",")), default=L8)
        r.add_argument("--per-seed", type=int, default=PER_SEED)
        r.add_argument("--pool", default="dev")
        r.add_argument("--names", type=parse_names, default=None)
        r.add_argument("--methods", type=lambda s: tuple(s.split(",")), default=METHODS if name == "run" else FLYNN)
        r.add_argument("--fits", nargs="*", default=(), help="read earlier fits from these directories (read only)")
        r.add_argument("--save-fits", default=None, help="keep each new fit in this directory")
        r.add_argument("--shard", default=None, help="I/K: the I-th of K parts of the case-points")
        r.add_argument("--limit", type=int, default=0)
        r.add_argument("--out", required=True)
        if name in ("run", "apply"):
            r.add_argument("--tune-file", default=None)
        if name == "grid":
            r.add_argument("--libs", default=None, help="the libraries' features and kept meters (for beta)")
        if name == "apply":
            r.add_argument("--with-original", action="store_true", help="also the original rows from the same fits")
    c = sub.add_parser("choose")
    c.add_argument("rows", nargs="+")
    c.add_argument("--libs", required=True)
    c.add_argument("--out", required=True)
    c.add_argument("--partial", action="store_true", help="a smoke: write the JSON (partial true) whatever is unmet")
    t = sub.add_parser("table")
    t.add_argument("rows", nargs="*")
    t.add_argument("--bt", nargs="*", default=())
    t.add_argument("--tol-file", default=None)
    t.add_argument("--x0", nargs="*", default=())
    t.add_argument("--starts", nargs="*", default=())
    t.add_argument("--tune-file", default=None)
    t.add_argument("--common", action="store_true", help="per length, only the case-points every method has")
    t.add_argument("--x0-builders", action="store_true", help="also the x + 0 rows' builder trees (rnj, rg, the nine)")
    q = sub.add_parser("samedata")
    q.add_argument("--a", nargs="+", required=True)
    q.add_argument("--b", nargs="+", required=True)
    q.add_argument("--expect", type=int, default=0)
    q.add_argument("--subset", action="store_true", help="side A's case-points within side B's")
    q.add_argument("--rel", type=float, default=1e-12)
    x = sub.add_parser("x0settings")
    x.add_argument("--a", nargs="+", required=True)
    x.add_argument("--b", nargs="+", required=True)
    x.add_argument("--days", type=int, default=0)
    y = sub.add_parser("x0trees")
    y.add_argument("--a", nargs="+", required=True)
    y.add_argument("--b", nargs="+", required=True)
    y.add_argument("--expect", type=int, default=0)
    a = p.parse_args(argv)
    if a.command in ("run", "grid", "apply"):
        run_mode(a, a.command)
    else:
        {"choose": choose, "table": table, "samedata": samedata, "x0settings": x0settings,
         "x0trees": x0trees}[a.command](a)


if __name__ == "__main__":
    main()
