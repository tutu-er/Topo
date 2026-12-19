"""P0 (D21, track C): RNJ-t and RG-t, the two distance builders with a tolerance (ptid.method.builders.rnj / rg, argument
tol: a fraction of the median root depth; 0 = the registered builders, the same code path, so every existing tree and
row is unchanged). Only the builders run here: no Algorithm 1, no probing, one process, no pool.

Per case-point (a case and an observation length of d passive days, main_cases run's --days d: the same start, 24 d
hours): the case's passive data (node_study.Simulator(f).history(), as main_cases.one reads them), the builders'
geometry once (R-hat, one Gurobi QP, then the shared paths and depths: `geometry`, builders.builder_trees' own steps in
its order), the nine builders at tol 0 (`nine`, = builder_trees, checked in the tests and against stored rows), and
RNJ / RG at each tolerance asked. Each tree is measured as the tables measure it: MAST meters kept (first), right
paths, right paths behind the cabinet lines, line F1 (node_study.grouping_f1, with its exact numerator and
denominator), false lines (main_cases' builder_extra), cabinet lines found, exact tree.

Modes (one per run):
  --grid           tuning (D21, decision 8): the registered grid GRID on the tuning cases only: seeds 81-83, the eight
                   development layouts L8, pool dev; refused anywhere else (no tuning on 84-86, EDP or test seeds).
                   --grid T,... runs another grid (mode "grid-custom", a diagnosis: choose never registers it).
                   GRID: 0, .01, .02, .04, .08, .16, .24, .32, .40, .48, .56, .64, .80, 1.00 of the median root depth,
                   since 2026-12-19 (EXPERIMENTS.md "Builder tolerance grid extended", a disclosed deviation: the first
                   P1 tune's grid stopped at .32, where RNJ-t's choice sat with its accuracy still rising); choose's
                   JSON version 3; a file of the 8-value grid (version 2) is no registration
  --tol-file F     apply: each builder at the tolerance of the case-point's length from F (choose's JSON, or inline
                   "rnj=0.04,rg=0.16" / "rnj@8=0.04,..."; the switch PTID_BUILDER_TOL gives it when --tol-file is
                   absent). Outside the tuning cases (seeds 84-86, the EDP feeders) and on probed data, F must be a
                   file committed in this checkout, unmodified, and a registration (choose's JSON of VERSION with
                   partial false: the registered grid GRID, all three lengths, every tol-0 tree reproduced;
                   `registered`); its commit is recorded in every row; every builder needs a tolerance for every
                   length asked (checked before any case)
  neither          the original builders only (tol 0), on the tuning cases or on probed data
--probed X5 [...] [--split K]: the builders on probed data (5 + 1, P1.5's transfer cells; never the grid: probed data
  never enter the tuning). Each row's rung K (its probing days logged) is rebuilt exactly as probed_baselines.py
  rebuilds it for SB and the nine builders (probed_baselines.case with the rung's hours and power factors,
  probed_baselines.probed_data: the passive hours, then each probing hour's logged order delivered by the world the row
  ran in); the case-point's length, and so its tolerance, is the rung's days of data, X + K (6 for 5 + 1): the
  builders read 24 (X + K) hours and cannot tell a probed hour from a passive one, and the comparison of X + K with
  (X + K) + 0 then differs in the data alone. --days is not used (the rung's hours are its length).
Seeds above 92 are refused in every mode before any case is built, and every case outside the tuning cases needs the
committed file whatever the mode; EDP layouts (F...) go through edp_wg.install() (the allowed list, no hold-out feeder,
seed 81, E15's feeder records).
--check ROWS: x + 0 rows (main_cases run, e.g. phaseW/d8_WG_s81.jsonl; with --probed: probed_baselines.py run rows,
which hold `rung`); every case-point with a row of the same name and hours must give the row's nine builder trees at
tol 0, else the run stops (REPRODUCTION FAILED); --require-check: every case-point must have such a row. Run the check
on the machine type that made the rows: RNJ's tests against 0 sit on near-ties in some cases (seed 81 M2s_0 at 8
days: a relative change of 1e-12 in R-hat moves one pair of meters), so another platform's arithmetic can change a
tree; --check-report records such a difference in the row (check.differ) and goes on (a diagnosis: choose registers
such a row only when it is named in --accept-differ).

choose ROWS --out TOL.json: the registered criterion, per builder and per length (decision 8): (1) the most MAST
meters kept, pooled over the length's 48 tuning case-points; ties (exactly equal integers) broken by (2) the higher
mean line F1 (exact fractions), (3) fewer false lines in total, (4) the smaller tolerance. Refuses an --out that
exists (never overwritten), rows that are not passive grid rows of the tuning cases, or a case-point twice. A
registration (partial false) also needs the registered protocol: mode "grid" with the grid GRID, the lengths exactly
8, 6 and 5, each length complete (every (layout, draw, seed) of L8 x 2 x 81-83 once), and every row checked at tol 0
against its stored builder trees with no difference (--check), or its difference accepted by name (--accept-differ
NAME@DAYS,...: recorded in the JSON); otherwise choose stops, unless --partial (a smoke: the JSON says partial and
why). Prints the table per length and per set (A, M, controls).
table ROWS [--tol-file F]: MAST first; original (tol 0), each grid value, the calibrated values of F, labelled by
the rows' seeds and data (tuning seeds in-sample / held-out dev / EDP; probed data), and the truth-selected rows (per
case the best tolerance, and the best of the nine builders; never deployable).

Run from topology_study (PYTHONPATH=.):
    python -B experiments/node_miqp/diagnostics/builder_tol.py run --seeds 81,82,83 --days 8 --grid --out OUT
        [--layouts L8] [--per-seed 2] [--names N,...] [--check ROWS ...] [--require-check] [--limit K]
    python -B experiments/node_miqp/diagnostics/builder_tol.py run --seeds 84,85,86 --days 8 --tol-file TOL.json --out OUT
    python -B experiments/node_miqp/diagnostics/builder_tol.py run --probed X5 [...] [--split 1] [--tol-file TOL.json]
        --out OUT [--names N,...] [--check PROBED_ROWS ...]
    python -B experiments/node_miqp/diagnostics/builder_tol.py choose OUT [OUT ...] --out TOL.json [--partial]
        [--accept-differ NAME@DAYS,...]
    python -B experiments/node_miqp/diagnostics/builder_tol.py table OUT [OUT ...] [--tol-file TOL.json]
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import subprocess
import sys
import time
from argparse import Namespace
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

GRID = (0., .01, .02, .04, .08, .16, .24, .32, .40, .48, .56, .64, .80, 1.00)   # fractions of the median depth
#        (ext_spec 2.3, holds .04 and .16; above .32 since 2026-12-19: EXPERIMENTS.md "Builder tolerance grid extended")
BUILDERS = ("rnj", "rg")
TUNING_SEEDS = (81, 82, 83)
L8 = ("A1", "A2s2", "A2p", "N0", "M1", "M2s", "M2p", "M0")
SETS = {"A": ("A1", "A2s2", "A2p"), "M": ("M1", "M2s", "M2p"), "controls": ("N0", "M0")}
LENGTHS = (8, 6, 5)
PER_SEED = 2
MAX_SEED = 92
ENV = "PTID_BUILDER_TOL"
CRITERION = ("per builder and per length: (1) most MAST meters kept pooled over the length's tuning case-points; "
             "(2) higher mean line F1 (exact); (3) fewer false lines; (4) smaller tolerance; ties = equal integers")
VERSION = 3                  # choose's JSON (registered needs it); the versions before it and why they are not
VERSIONS = {1: "made before choose checked the protocol (grid, lengths, reproduction)",
            2: "the 8-value grid to .32, superseded by the extended grid (2026-12-19)"}
PROBED_LENGTH = "the rung's days of data, X + K"        # the tolerance's length on probed data (--probed)


class Refused(SystemExit):
    def __init__(self, why):
        super().__init__(f"BUILDER_TOL REFUSED: {why}")


def key(t):
    """A tolerance as the rows' keys write it (0, 0.01, ..., 0.32, 0.4, ..., 0.8, 1)."""
    return f"{float(t):g}"


# ------------------------------------------------------------------ the builders
def geometry(P, Q, Y, V0sq, u=None):
    """builders.builder_trees' steps before the trees, in its order: (n, shared, depth, and what the other builders
    read: Y, Ym, Pm, Qm, gamma, R). One R-hat QP."""
    import numpy as np
    from ptid.method import builders as B
    P, Q, Y, V0sq = (np.asarray(a, float) for a in (P, Q, Y, V0sq))
    n = P.shape[1]
    gamma = B.gls_gamma(V0sq, Y)
    drop = B.d1(u)
    Pm, Qm, Ym = drop(P), drop(Q), drop(Y-gamma*Y.mean(1, keepdims=True))
    R = B.r_hat(Pm, Ym, gamma)
    shared, depth = B.geometry(R)
    return dict(n=n, shared=shared, depth=depth, Y=Y, Ym=Ym, Pm=Pm, Qm=Qm, gamma=gamma, R=R)


def nine(g):
    """The nine builders' lines in builders.NAMES' order, as builder_trees makes them from the same geometry."""
    import numpy as np
    from ptid.method import builders as B
    from ptid.method.sets import lines_of
    n, shared, depth = g["n"], g["shared"], g["depth"]
    d = np.maximum(depth[:, None]+depth[None, :]-2*shared, 0.)[np.triu_indices(n, 1)]
    families = dict(rnj=B.rnj(shared, depth), nj=B.nj(shared, depth), rg=B.rg(shared, depth),
                    volt=B.hierarchy(B.corr_distance(g["Y"]), n), volt_m=B.hierarchy(B.corr_distance(g["Ym"]), n),
                    resid=B.hierarchy(B.corr_distance(B.star_residual(g["Pm"], g["Qm"], g["Ym"], g["gamma"])), n),
                    rrows=B.hierarchy(B.corr_distance(g["R"].T), n),
                    upgma=B.hierarchy(d, n, "average"), ward=B.hierarchy(np.sqrt(d), n, "ward"))
    return [lines_of(families[name], n) for name in B.NAMES]


def tuned(g, builder, tol):
    """RNJ-t or RG-t's lines at `tol`."""
    from ptid.method import builders as B
    from ptid.method.sets import lines_of
    return lines_of({"rnj": B.rnj, "rg": B.rg}[builder](g["shared"], g["depth"], tol), g["n"])


def measure(tree, f):
    """A tree's measures (MAST first), as the tables and main_cases.one's builder fields compute them."""
    from ptid.method.sets import canonical
    from ptid.runs import main_cases as mc
    from ptid.runs.node_study import grouping_f1
    T = [tuple(C) for C in tree]
    true = f.truth()[0]
    found, truth = set(canonical(T)), set(canonical(true))
    behind = sorted({i for rl in f.root_lines() for i in rl})
    right, n = mc.right_paths(T, f)
    rb, nb = mc.right_paths(T, f, behind)
    dist = mc.mast_metrics(T, f)["mast_distance"]
    got = set(T)
    return dict(kept=n-dist, n=n, right=right, rb=rb, nb=nb, f1=grouping_f1(T, true), f1_num=2*len(found & truth),
                f1_den=len(found)+len(truth), false=len(set(T)-set(true)),
                cab=sum(tuple(rl) in got for rl in f.root_lines()), ncab=len(f.root_lines()), exact=int(found == truth))


def f1_exact(m):
    return Fraction(1) if not m["f1_den"] else Fraction(m["f1_num"], m["f1_den"])


# ------------------------------------------------------------------ the tolerances (the switch)
def parse_tol(spec):
    """{builder: {days or None: tol}} from choose's JSON file or inline "rnj=0.04,rg=0.16" / "rnj@8=0.04,...";
    None when spec is empty (the switch unset: the original builders)."""
    if not spec:
        return None
    if Path(spec).is_file():
        chosen = json.loads(Path(spec).read_text(encoding="utf-8"))["chosen"]
        return {b: {int(d): float(t) for d, t in v.items()} for b, v in chosen.items()}
    out = {}
    for item in spec.split(","):
        name, _, value = item.partition("=")
        b, _, d = name.partition("@")
        if b not in BUILDERS or not value:
            raise Refused(f"cannot read the tolerance {item!r} (rnj=T, rg=T or rnj@D=T)")
        out.setdefault(b, {})[int(d) if d else None] = float(value)
    return out


def tol_for(tols, builder, days):
    v = tols.get(builder, {})
    t = v.get(days, v.get(None))
    if t is None:
        raise Refused(f"no tolerance for {builder} at {days} days")
    return t


def committed(path):
    """The commit of a tolerance file tracked and unmodified in this checkout, else None."""
    p = Path(path).resolve()
    git = lambda *a: subprocess.run(["git", *a], cwd=p.parent, capture_output=True, text=True, timeout=60)
    try:
        if git("ls-files", "--error-unmatch", p.name).returncode or git("diff", "--quiet", "HEAD", "--",
                                                                         p.name).returncode:
            return None
        return git("log", "-1", "--format=%H", "--", p.name).stdout.strip() or None
    except (OSError, subprocess.SubprocessError):
        return None


def registered(meta):
    """The unmet conditions of a tolerance file (choose's JSON) for use outside the tuning cases or on probed data
    (empty: a registration): choose's kind and version (VERSION), partial false, the registered grid GRID, all three
    lengths, every tol-0 tree reproduced (or its difference accepted by name)."""
    meta = meta or {}
    why = []
    if meta.get("kind") != "builder_tol":
        return ["not choose's JSON (kind builder_tol)"]
    v = int(meta.get("version", 1))
    if v < VERSION:
        why.append(f"version {v}, {VERSIONS.get(v, 'older')} (version {VERSION} needed)")
    if meta.get("partial") is not False:
        why.append("partial (a smoke)")
    if meta.get("grid") != list(GRID):
        why.append(f"grid {meta.get('grid')}, not the registered {list(GRID)}")
    if meta.get("lengths") != list(LENGTHS):
        why.append(f"lengths {meta.get('lengths')}, not {list(LENGTHS)}")
    if meta.get("reproduced") is not True:
        why.append("the tol-0 reproduction of the stored builder trees not shown for every row")
    return why


def parse_name(name):
    """(pool, layout, draw, seed) of a case name (main_edp_<pool>_<layout>_<draw>_n<n>_s<seed>)."""
    pool, layout, draw, _, seed = name.replace("main_edp_", "").split("_")
    return pool, layout, int(draw), int(seed[1:])


def probe_rungs(args):
    """[(name, rung, file)] of the --probed rows' rung args.split that holds probing days (--names applied); refuses a
    rung without its hours (rows before 2026-12-06: no length, so no tolerance) and a case twice."""
    out = []
    for p in args.probed:
        with open(p, encoding="utf-8") as fh:
            for line in filter(str.strip, fh):
                r = json.loads(line)
                name = r["feeder"]["name"] if isinstance(r["feeder"], dict) else r["feeder"]
                S = (r.get("splits") or {}).get(str(args.split)) or {}
                if not S.get("days") or (args.names and name not in args.names):
                    continue
                if not S.get("hours"):
                    raise Refused(f"{name}: rung {args.split} has no hours (a row before 2026-12-06): its length, and "
                                  f"so its tolerance, is unknown")
                out.append((name, S, Path(p).name))
    names = [x for x, *_ in out]
    if len(set(names)) != len(names):
        raise Refused(f"--probed: a case twice ({sorted({x for x in names if names.count(x) > 1})[:3]})")
    return out


def case_points(args):
    """[(case, days, probe)] as main_cases run builds them (instances, with_settings, only_names; probe None) or, with
    --probed, as probed_baselines rebuilds each rung (probe: the rung, its K and file); seeds, modes and the tolerance
    file checked before any case is built."""
    from ptid.runs import main_cases as mc
    probed = bool(getattr(args, "probed", None))
    if probed:
        if args.grid is not None:
            raise Refused("--probed with --grid: probed data never enter the tuning (D21); they take the fixed values")
        rungs = probe_rungs(args)
        parsed = [parse_name(x) for x, *_ in rungs]
        seeds, layouts = tuple(sorted({s for *_, s in parsed})), tuple(sorted({x for _, x, _, _ in parsed}))
        pools, lengths = {p for p, *_ in parsed}, sorted({S["hours"]//24 for _, S, _ in rungs}, reverse=True)
    else:
        seeds, layouts, pools, lengths = tuple(args.seeds), tuple(args.layouts), {args.pool}, list(args.days)
    if any(s > MAX_SEED for s in seeds):
        raise Refused(f"seeds {seeds}: none above {MAX_SEED}")
    tuning_cases = set(seeds) <= set(TUNING_SEEDS) and set(layouts) <= set(L8) and pools <= {"dev"}
    if args.grid is not None and not tuning_cases:
        raise Refused(f"the grid (tuning) runs on seeds {TUNING_SEEDS}, layouts L8, pool dev only; not seeds {seeds}, "
                      f"layouts {layouts}, pool {sorted(pools)} (no tuning there: give a committed --tol-file)")
    if not tuning_cases and not args.tol_commit:
        raise Refused(f"seeds {seeds} / layouts {layouts}: outside the tuning cases only with a committed tolerance "
                      f"file (choose's JSON, tracked and unmodified), not {args.tol_source!r}")
    if probed and args.tols and not args.tol_commit:
        raise Refused(f"probed data take the fixed tolerances only: a committed tolerance file (choose's JSON, tracked "
                      f"and unmodified), not {args.tol_source!r}")
    why = registered(getattr(args, "tol_meta", None))
    if (not tuning_cases or (probed and args.tols)) and why:
        raise Refused(f"{args.tol_source!r} is not a registered tuning ({'; '.join(why)}): no other file applies "
                      f"outside the tuning cases or on probed data")
    for b in BUILDERS if args.tols else ():
        for d in lengths:
            tol_for(args.tols, b, d)                        # every builder has its length's tolerance, before any case
    if any(x.startswith("F") for x in layouts):
        import edp_wg
        edp_wg.install()
        edp_wg.edp_asserts([x for x, *_ in rungs] if probed else [], set(seeds), set(layouts), args.per_seed)
    out = []
    if probed:
        import probed_baselines as pb
        for name, S, src in rungs:                          # probed_baselines.job's case: the rung's hours and pf
            f = pb.case(name, S["hours"]//24, mc.pf_of(S))
            out.append((f, f.hours//24, dict(split=S, k=len(S["days"]), file=src)))
        return out
    for d in args.days:
        cases = mc.with_settings(mc.instances(seeds, loads="edp", pool=args.pool, layouts=layouts,
                                              per_seed=args.per_seed), Namespace(days=d, v_noise=0., cable_scale=1.))
        out += [(f, d, None) for f in mc.only_names(cases, args.names)]
    return out


def stored(paths, probed=False):
    """{(name, hours): (row, file)} of the rows' nine builder trees: x + 0 rows (main_cases run), or with probed the
    probed_baselines.py rows (they hold `rung`); a row of the other kind is not read."""
    out = {}
    for p in paths or ():
        with open(p, encoding="utf-8") as fh:
            for line in fh:
                if line.strip():
                    r = json.loads(line)
                    if "builder_trees" in r and ("rung" in r) == probed:
                        out[(r["feeder"]["name"], r["feeder"]["hours"])] = (r, Path(p).name)
    return out


def data_of(f, probe=None):
    """The case-point's data: the passive history (node_study.Simulator(f).history(), as main_cases.one reads it), or
    the rung rebuilt as probed_baselines.job rebuilds it (probed_baselines.probed_data)."""
    if probe is None:
        from ptid.runs.node_study import Simulator
        return Simulator(f).history()
    import probed_baselines as pb
    return pb.probed_data(f, probe["split"])


def data_md5(data):
    import numpy as np
    return hashlib.md5(b"".join(np.ascontiguousarray(data[k], float).tobytes()
                                for k in ("P", "Q", "Y", "V0sq"))).hexdigest()


def point(f, days, grid, tols, check, report=False, probe=None):
    """One case-point's row (days: its length, the days of data; the tolerance's length too). check: (stored row, its
    file); a builder tree that differs stops the run, or with report is recorded in the row (check.differ) and the run
    goes on. probe: the rung (case_points' --probed), whose data are rebuilt as probed_baselines rebuilds them."""
    from ptid.method.builders import NAMES
    from ptid.method.sets import canonical
    t0 = time.perf_counter()
    data = data_of(f, probe)
    assert len(data["P"]) == f.hours == 24*days, (f.name, len(data["P"]), f.hours, days)
    g = geometry(data["P"], data["Q"], data["Y"], data["V0sq"], None)
    base = dict(zip(NAMES, nine(g)))
    row = dict(feeder=f.name, days=days, hours=f.hours, n=f.n, seed=f.seed, layout=f.name.split("_")[3],
               data="probed" if probe else "passive", tol_days=days,
               data_md5=data_md5(data), nine={b: [list(C) for C in t] for b, t in base.items()},
               nine_metrics={b: measure(t, f) for b, t in base.items()})
    if probe:
        from ptid.runs import households
        S = probe["split"]
        row["probed"] = dict(file=probe["file"], k=probe["k"], x=days-probe["k"], world=households.kind_of(
            S.get("switches")), probe_hours=sum(len(d["hourly"]) for d in S["days"]))
    if check is not None:
        r, src = check
        want = {b: canonical([tuple(C) for C in t]) for b, t in r["builder_trees"].items()}
        bad = [b for b in NAMES if canonical(base[b]) != want.get(b)]
        if bad and not report:
            raise SystemExit(f"REPRODUCTION FAILED: {f.name} ({days} days): {bad} differ from {src}'s builder_trees")
        row["check"] = dict(file=src, equal=[b for b in NAMES if b not in bad], differ=bad,
                            stored_only={b: sorted(set(want[b])-set(canonical(base[b])), key=len) for b in bad},
                            here_only={b: sorted(set(canonical(base[b]))-set(want[b]), key=len) for b in bad})
    values = {b: [0., *(grid or ())] if grid else [0., tol_for(tols, b, days)] if tols else [0.] for b in BUILDERS}
    row["trees"], row["metrics"] = {}, {}
    for b in BUILDERS:
        row["trees"][b], row["metrics"][b] = {}, {}
        for t in dict.fromkeys(values[b]):
            T = base[b] if t == 0. else tuned(g, b, t)
            if t == 0.:
                assert tuned(g, b, 0.) == base[b], (f.name, b)      # tol 0 is the registered builder
            row["trees"][b][key(t)] = [list(C) for C in T]
            row["metrics"][b][key(t)] = measure(T, f)
        if tols:
            row.setdefault("tol", {})[b] = tol_for(tols, b, days)
    row["seconds"] = round(time.perf_counter()-t0, 1)
    return row


def run(args):
    from ptid.runs.node_study import code_version
    if args.grid is not None and (args.tol_file or os.environ.get(ENV)):
        raise Refused("--grid with a tolerance (--tol-file or PTID_BUILDER_TOL): one mode per run")
    args.tol_source = args.tol_file or os.environ.get(ENV) or None
    args.tols = parse_tol(args.tol_source)
    is_file = bool(args.tol_source) and Path(args.tol_source).is_file()
    args.tol_commit = committed(args.tol_source) if is_file else None
    args.tol_meta = json.loads(Path(args.tol_source).read_text(encoding="utf-8")) if is_file else None
    grid = None if args.grid is None else tuple(sorted({0., *args.grid}))
    points = case_points(args)
    probed = bool(getattr(args, "probed", None))
    rows = stored(args.check, probed)
    out = Path(args.out)
    done = set()
    if out.exists():
        with open(out, encoding="utf-8") as fh:
            done = {(r["feeder"], r["days"], r.get("data", "passive")) for r in map(json.loads, filter(str.strip, fh))}
    kind = "probed" if probed else "passive"
    todo = [(f, d, p) for f, d, p in points if (f.name, d, kind) not in done][:args.limit or None]
    missing = [f.name for f, d, p in todo if (f.name, f.hours) not in rows]
    if args.require_check and missing:
        raise Refused(f"--require-check: no stored row for {len(missing)} case-points, e.g. {missing[:3]}")
    mode = ("grid" if grid == GRID else "grid-custom") if grid else "apply" if args.tols else "original"
    print(f"{len(todo)} case-points to run ({len(done)} done), mode {mode}, {kind} data"
          f"{f' grid {list(grid)}' if grid else ''}{f' tolerances {args.tol_source}' if args.tols else ''}, "
          f"{len(todo)-len(missing)} with a stored row to reproduce -> {out}", flush=True)
    code = code_version()
    source = args.tol_source
    if source and Path(source).is_file():                  # the file's name and md5 only (no local path in rows)
        source = f"{Path(source).name} (md5 {hashlib.md5(Path(source).read_bytes()).hexdigest()})"
    differ = []
    for f, d, p in todo:
        row = point(f, d, grid, args.tols, rows.get((f.name, f.hours)), args.check_report, p)
        row.update(mode=mode, grid=list(grid) if grid else None, tol_source=source, tol_commit=args.tol_commit,
                   code=code)
        out.parent.mkdir(parents=True, exist_ok=True)
        with open(out, "a", encoding="utf-8") as fh:
            fh.write(json.dumps(row)+"\n")
        m, c = row["metrics"], row.get("check")
        differ += [(f.name, d, c["differ"])] if c and c["differ"] else []
        print(f"{f.name} {d} d: " + "; ".join(f"{b} " + " ".join(f"{t}:{v['kept']}/{v['n']}" for t, v in m[b].items())
                                               for b in BUILDERS)
              + ("" if not c else f" (reproduced: {len(c['equal'])} of 9" + (f", DIFFER {c['differ']} {c['stored_only']}"
                                                                           f" stored vs {c['here_only']} here" if
                                                                           c["differ"] else "") + ")")
              + f"; {row['seconds']:.0f} s", flush=True)
    print(f"BUILDER_TOL RUN DONE: {len(todo)} case-points, mode {mode}, {kind} data"
          + (f"; reproduction differs at {len(differ)}: {differ}" if differ else
             f"; {sum((f.name, f.hours) in rows for f, _, _ in todo)} reproduced"))


# ------------------------------------------------------------------ the criterion and the tables
def read(paths):
    rows = []
    for p in paths:
        with open(p, encoding="utf-8") as fh:
            rows += [json.loads(x) for x in fh if x.strip()]
    return rows


def pooled(rows, builder, t):
    """(MAST kept, n, F1 sum exact, false lines, right, rb, nb, cabinet lines, of, exact) over rows at tolerance t."""
    ms = [r["metrics"][builder][key(t)] for r in rows]
    return dict(kept=sum(m["kept"] for m in ms), n=sum(m["n"] for m in ms), f1=sum(map(f1_exact, ms), Fraction(0)),
                false=sum(m["false"] for m in ms), right=sum(m["right"] for m in ms), rb=sum(m["rb"] for m in ms),
                nb=sum(m["nb"] for m in ms), cab=sum(m["cab"] for m in ms), ncab=sum(m["ncab"] for m in ms),
                exact=sum(m["exact"] for m in ms), cases=len(ms))


def pick(rows, builder, grid):
    """The registered criterion's choice among the grid (max kept, then F1, then fewest false lines, then smallest)."""
    score = {t: pooled(rows, builder, t) for t in grid}
    best = max(grid, key=lambda t: (score[t]["kept"], score[t]["f1"], -score[t]["false"], -t))
    return best, score


def tuning_set(rows):
    """Checks one length's rows are passive grid rows (one grid) of the tuning cases, each case-point once; returns
    (the grid, the number of the length's tuning case-points missing)."""
    grids = {tuple(r["grid"] or ()) for r in rows}
    if len(grids) != 1 or not rows or any(r.get("mode") not in ("grid", "grid-custom") for r in rows):
        raise Refused(f"choose reads grid rows with one grid, not {sorted(grids)} "
                      f"(modes {sorted({str(r.get('mode')) for r in rows})})")
    if any(r.get("data", "passive") != "passive" for r in rows):
        raise Refused("probed rows: probed data never enter the tuning (D21)")
    seen = [(r["layout"], int(r["feeder"].split("_")[4]), r["seed"]) for r in rows]
    if len(set(seen)) != len(seen):
        raise Refused("a case-point appears twice")
    if not {s for *_, s in seen} <= set(TUNING_SEEDS) or not {x for x, *_ in seen} <= set(L8):
        raise Refused("choose reads the tuning cases only (seeds 81-83, L8)")
    want = {(x, i, s) for x in L8 for i in range(PER_SEED) for s in TUNING_SEEDS}
    return grids.pop(), len(want-set(seen))


def accepted(spec):
    """{(name, days)} of --accept-differ NAME@DAYS,..."""
    out = set()
    for item in (x for x in (spec or "").split(",") if x):
        name, _, d = item.rpartition("@")
        if not name or not d.isdigit():
            raise Refused(f"--accept-differ: cannot read {item!r} (NAME@DAYS)")
        out.add((name, int(d)))
    return out


def protocol(rows, grid, missing, accept):
    """The registered protocol's unmet conditions on choose's rows (empty: a registration), the rows whose tol-0
    trees differ from the stored ones {(name, days): builders}, and whether every row reproduced them (or is accepted)."""
    why = []
    if {r.get("mode") for r in rows} != {"grid"} or tuple(grid) != GRID:
        why.append(f"grid {list(grid)} (mode {sorted({str(r.get('mode')) for r in rows})}), not the registered "
                   f"{list(GRID)} (run --grid without values)")
    lengths = sorted({r["days"] for r in rows}, reverse=True)
    if lengths != list(LENGTHS):
        why.append(f"lengths {lengths}, not {list(LENGTHS)}")
    why += [f"{d} days: {k} of the {len(L8)*PER_SEED*len(TUNING_SEEDS)} tuning case-points missing"
            for d, k in sorted(missing.items(), reverse=True) if k]
    unchecked = [(r["feeder"], r["days"]) for r in rows if not r.get("check")]
    differ = {(r["feeder"], r["days"]): r["check"]["differ"] for r in rows if r.get("check") and r["check"]["differ"]}
    unknown = sorted(accept-set(differ))
    if unknown:
        raise Refused(f"--accept-differ names case-points whose tol-0 trees do not differ: {unknown[:3]}")
    if unchecked:
        why.append(f"{len(unchecked)} rows without the tol-0 check against stored builder trees (run --check ... "
                   f"--require-check), e.g. {unchecked[:2]}")
    left = sorted(set(differ)-accept)
    if left:
        why.append(f"{len(left)} rows whose tol-0 trees differ from the stored ones, not accepted (--accept-differ), "
                   f"e.g. {[(x, d, differ[(x, d)]) for x, d in left[:2]]}")
    return why, differ, not unchecked and not left


def fmt(p):
    pct = lambda a, b: f"{100*a/max(b, 1):.1f}%"
    return (f"{pct(p['kept'], p['n'])} ({p['kept']}/{p['n']}) | {pct(p['right'], p['n'])} | {pct(p['rb'], p['nb'])} | "
            f"{float(p['f1'])/max(p['cases'], 1):.3f} | {p['false']} | {p['cab']}/{p['ncab']} | {p['exact']}")


HEAD = ("| builder | tolerance | MAST accuracy | right paths | behind cabinets | line F1 (mean) | false lines | "
        "cabinet lines | exact trees |\n| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |")


def score_json(p):
    """A pooled score as the JSON records it: line F1 as its mean over the case-points (f1_mean, the printed table's)
    and its exact sum (f1_sum, a fraction), never the bare sum."""
    out = {k: v for k, v in p.items() if k != "f1"}
    return dict(out, f1_mean=float(p["f1"]/p["cases"]) if p["cases"] else None, f1_sum=str(p["f1"]))


def choose(args):
    from ptid.runs.node_study import code_version
    if Path(args.out).exists():                 # never overwritten (the merge critic): a registration is a new file
        raise Refused(f"--out {args.out} exists (choose never overwrites; give a new file)")
    rows = read(args.rows)
    accept = accepted(getattr(args, "accept_differ", ""))
    chosen, table, grids, missing = {b: {} for b in BUILDERS}, {b: {} for b in BUILDERS}, set(), {}
    for d in sorted({r["days"] for r in rows}, reverse=True):
        sel = [r for r in rows if r["days"] == d]
        grid, missing[d] = tuning_set(sel)
        grids.add(grid)
        if len(grids) > 1:
            raise Refused(f"the lengths' grids differ: {sorted(grids)}")
        print(f"\n### {d} passive days: {len(sel)} case-points (seeds {sorted({r['seed'] for r in sel})})\n{HEAD}")
        for b in BUILDERS:
            best, score = pick(sel, b, grid)
            chosen[b][str(d)] = best
            table[b][str(d)] = {key(t): score_json(score[t]) for t in grid}
            for t in grid:
                print(f"| {b} | {key(t)}{' (chosen)' if t == best else ''} | {fmt(score[t])} |")
        for name, lay in SETS.items():                     # beside the pooled choice; the choice does not use them
            part = [r for r in sel if r["layout"] in lay]
            if part:
                print(f"| set {name} ({len(part)}): " + "; ".join(
                    f"{b} {key(t)} {pooled(part, b, t)['kept']}/{pooled(part, b, t)['n']}" for b in BUILDERS
                    for t in (0., chosen[b][str(d)])) + " |")
    if not rows:
        raise Refused("no rows")
    why, differ, reproduced = protocol(rows, grid, missing, accept)
    if why and not args.partial:
        raise Refused("not a registration: " + "; ".join(why) + " (--partial for a smoke only)")
    md5 = lambda p: hashlib.md5(Path(p).read_bytes()).hexdigest()
    out = dict(kind="builder_tol", version=VERSION, criterion=CRITERION, grid=list(grid), seeds=list(TUNING_SEEDS),
               layouts=list(L8), per_seed=PER_SEED, lengths=sorted({r["days"] for r in rows}, reverse=True),
               partial=bool(why), not_registered=why, reproduced=reproduced,
               accepted_differ=[dict(feeder=x, days=d, differ=differ[(x, d)]) for x, d in sorted(accept)],
               probed_length=PROBED_LENGTH, chosen=chosen, table=table,
               inputs=[dict(file=Path(p).name, md5=md5(p)) for p in args.rows], code=code_version(),
               written=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()))
    Path(args.out).write_text(json.dumps(out, indent=1)+"\n", encoding="utf-8")
    print(f"\nchosen {chosen}{' (PARTIAL: a smoke, not a registration: ' + '; '.join(why) + ')' if why else ''}"
          f"{f'; accepted tol-0 differences {sorted(accept)}' if accept else ''} -> {args.out}")


def label(rows):
    seeds = {r["seed"] for r in rows}
    data = ", probed data" if any(r.get("data") == "probed" for r in rows) else ""
    if any(r["layout"].startswith("F") for r in rows):
        return "calibrated, EDP" + data
    return ("calibrated, tuning seeds (in-sample)" if seeds <= set(TUNING_SEEDS) else
            "calibrated, held-out dev" if not seeds & set(TUNING_SEEDS) else "calibrated, mixed seeds") + data


def table(args):
    rows = read(args.rows)
    tols = parse_tol(args.tol_file)
    for d, kind in sorted({(r["days"], r.get("data", "passive")) for r in rows}, reverse=True):
        sel = [r for r in rows if r["days"] == d and r.get("data", "passive") == kind]
        print(f"\n### {d} days of {kind} data: {len(sel)} case-points, seeds {sorted({r['seed'] for r in sel})}\n{HEAD}")
        for b in BUILDERS:
            have = sorted({float(t) for r in sel for t in r["metrics"][b]} if sel else ())
            have = [t for t in have if all(key(t) in r["metrics"][b] for r in sel)]
            for t in have:
                print(f"| {b} | {key(t)}{' original' if t == 0. else ''} | {fmt(pooled(sel, b, t))} |")
            if tols:
                t = tol_for(tols, b, d)
                if all(key(t) in r["metrics"][b] for r in sel):
                    print(f"| {b} ({label(sel)}) | {key(t)} | {fmt(pooled(sel, b, t))} |")
            best = [max(r["metrics"][b].values(), key=lambda m: (m["kept"], f1_exact(m))) for r in sel]
            print(f"| {b} (truth-selected per case, not deployable) | best | {fmt(merge(best))} |")
        best9 = [max(r["nine_metrics"].values(), key=lambda m: (m["kept"], f1_exact(m))) for r in sel]
        print(f"| best of the nine per case (truth-selected, not deployable) | 0 | {fmt(merge(best9))} |")


def merge(ms):
    return dict(kept=sum(m["kept"] for m in ms), n=sum(m["n"] for m in ms), f1=sum(map(f1_exact, ms), Fraction(0)),
                false=sum(m["false"] for m in ms), right=sum(m["right"] for m in ms), rb=sum(m["rb"] for m in ms),
                nb=sum(m["nb"] for m in ms), cab=sum(m["cab"] for m in ms), ncab=sum(m["ncab"] for m in ms),
                exact=sum(m["exact"] for m in ms), cases=len(ms))


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="command", required=True)
    r = sub.add_parser("run")
    ints = lambda s: tuple(int(x) for x in s.split(","))
    r.add_argument("--seeds", type=ints, default=TUNING_SEEDS)
    r.add_argument("--days", type=ints, default=(8,))
    r.add_argument("--layouts", type=lambda s: tuple(s.split(",")), default=L8)
    r.add_argument("--per-seed", type=int, default=PER_SEED)
    r.add_argument("--pool", default="dev")
    r.add_argument("--names", type=lambda s: frozenset(x for x in s.split(",") if x), default=None)
    r.add_argument("--grid", nargs="?", const=GRID, default=None, type=lambda s: tuple(float(x) for x in s.split(",")),
                   help="without values: the registered GRID (mode grid); with values: mode grid-custom (a diagnosis)")
    r.add_argument("--probed", nargs="+", default=None, help="probing rows (x5): the builders on each rung's data")
    r.add_argument("--split", type=int, default=1, help="with --probed: the rung K")
    r.add_argument("--tol-file", default=None)
    r.add_argument("--check", nargs="*", default=())
    r.add_argument("--require-check", action="store_true")
    r.add_argument("--check-report", action="store_true",
                   help="record a differing builder tree in the row and go on (another machine than the rows')")
    r.add_argument("--limit", type=int, default=0)
    r.add_argument("--out", required=True)
    c = sub.add_parser("choose")
    c.add_argument("rows", nargs="+")
    c.add_argument("--out", required=True)
    c.add_argument("--partial", action="store_true", help="a smoke: write the JSON (partial true) whatever is unmet")
    c.add_argument("--accept-differ", default="", help="NAME@DAYS,...: tol-0 differences accepted by name (recorded)")
    t = sub.add_parser("table")
    t.add_argument("rows", nargs="+")
    t.add_argument("--tol-file", default=None)
    a = p.parse_args(argv)
    {"run": run, "choose": choose, "table": table}[a.command](a)


if __name__ == "__main__":
    main()
