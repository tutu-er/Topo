"""P0 (D21): the Flynn baseline beside the other passive baselines on development cases (a builder check, not a
registered run). For each case-point (a case and d passive days: main_cases' instances and with_settings, as
builder_tol.py builds them; the data node_study.Simulator(f).history(), as main_cases.one reads them) it runs
passive_baselines.run_baseline for flynn, flynn_v0 (labelled sensitivity: the measured PCC voltage), park, rg and
rnj at their published or registered defaults, and measures each tree as the tables do: MAST meters kept (first),
right paths, right paths behind the cabinet lines, line F1, false lines, cabinet lines found, exact tree; seconds.
For the Flynn arms it also records the candidate library: its size, distinct trees, the selected candidate, the first
candidate (the grouping before any backtracking) and, labelled truth-selected (never deployable), the library's best
candidate by MAST meters kept.

Seeds above 92 are refused before any case is built. Rows append to --out (one per case-point; a case-point already
there is skipped), so a long list can be split over several runs.

Run from topology_study (PYTHONPATH=.):
    python -B experiments/node_miqp/diagnostics/flynn_check.py run --seeds 81 --days 8 --names N,... --out OUT
    python -B experiments/node_miqp/diagnostics/flynn_check.py table OUT [OUT ...]
"""
from __future__ import annotations

import argparse
import json
import time
from argparse import Namespace
from pathlib import Path

L8 = ("A1", "A2s2", "A2p", "N0", "M1", "M2s", "M2p", "M0")
METHODS = ("flynn", "flynn_v0", "park", "rg", "rnj")
MAX_SEED = 92


def measure(tree, f):
    """A tree's measures (MAST first), computed as builder_tol.measure computes them (main_cases.right_paths and
    mast_metrics, node_study.grouping_f1); None for a failed run."""
    from ptid.method.sets import canonical
    from ptid.runs import main_cases as mc
    from ptid.runs.node_study import grouping_f1
    if tree is None:
        return None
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


def cases(args):
    from ptid.runs import main_cases as mc
    if any(s > MAX_SEED for s in args.seeds):
        raise SystemExit(f"FLYNN_CHECK REFUSED: seeds {args.seeds}: none above {MAX_SEED}")
    out = []
    for d in args.days:
        found = mc.with_settings(mc.instances(tuple(args.seeds), loads="edp", pool="dev", layouts=args.layouts,
                                              per_seed=args.per_seed), Namespace(days=d, v_noise=0., cable_scale=1.))
        out += [(f, d) for f in mc.only_names(found, args.names)]
    return out


def flynn_library(keep, f):
    """The library's summary; the best candidate by MAST meters kept is truth-selected (never deployable)."""
    trees = keep["trees"]
    distinct = list(dict.fromkeys(trees))
    kept = {t: measure(t, f)["kept"] for t in distinct}
    best = max(range(len(trees)), key=lambda c: (kept[trees[c]], -c))
    return dict(size=len(trees), distinct=len(distinct), selected=keep["selected"],
                selected_kept=kept[trees[keep["selected"]]], first_kept=kept[trees[0]],
                truth_selected_best=dict(index=best, kept=kept[trees[best]], tree=[list(C) for C in trees[best]],
                                         note="truth-selected: never deployable"))


def run(args):
    import numpy as np
    from ptid.runs import passive_baselines as pb
    from ptid.runs.node_study import Simulator, code_version
    points = cases(args)
    out = Path(args.out)
    done = set()
    if out.exists():
        with open(out, encoding="utf-8") as fh:
            done = {(r["feeder"], r["days"]) for r in map(json.loads, filter(str.strip, fh))}
    todo = [(f, d) for f, d in points if (f.name, d) not in done]
    print(f"{len(todo)} case-points to run ({len(done)} done) -> {out.name}", flush=True)
    code = code_version()
    for f, d in todo:
        t0 = time.perf_counter()
        data = Simulator(f).history()
        assert len(data["P"]) == f.hours == 24*d, (f.name, len(data["P"]), f.hours, d)
        row = dict(feeder=f.name, days=d, hours=f.hours, n=f.n, seed=f.seed, layout=f.name.split("_")[3],
                   data_seconds=round(time.perf_counter()-t0, 1), code=code, methods={})
        for method in args.methods:
            keep = {}
            if method.startswith("flynn"):                  # run_baseline's flynn branch, keeping the library
                import gurobipy as gp
                from ptid.method.sets import lines_of
                from ptid.runs import flynn
                t1 = time.perf_counter()
                diagnostics = {}
                try:
                    family = flynn.run(data["P"], data["Q"], data["Y"], data["V0sq"], known_v0=method == "flynn_v0",
                                       params=None, diagnostics=diagnostics, keep=keep)
                    r = dict(method=method, status="ok", tree=list(lines_of(family, f.n)), diagnostics=diagnostics)
                except (ValueError, RuntimeError, gp.GurobiError, np.linalg.LinAlgError) as exc:   # as run_baseline
                    r = dict(method=method, status="failed", tree=None, error=str(exc), diagnostics=diagnostics)
                r["seconds"] = time.perf_counter()-t1
                check = pb.run_baseline(method, data["P"], data["Q"], data["Y"], data["V0sq"]) if args.via_baseline \
                    else None
                if check is not None:
                    assert check["status"] == r["status"] and check["tree"] == r["tree"], (f.name, method)
            else:
                r = pb.run_baseline(method, data["P"], data["Q"], data["Y"], data["V0sq"])
            entry = dict(status=r["status"], error=r.get("error"), seconds=round(r["seconds"], 2),
                         tree=None if r["tree"] is None else [list(C) for C in r["tree"]], metrics=measure(r["tree"], f))
            if method.startswith("flynn"):
                entry["diagnostics"] = r["diagnostics"]
                if keep:
                    entry["library"] = flynn_library(keep, f)
            row["methods"][method] = entry
            m = entry["metrics"] or {}
            print(f"  {f.name} {method}: {r['status']} kept {m.get('kept')}/{m.get('n')} F1 {m.get('f1', float('nan')):.3f}"
                  f" false {m.get('false')} {entry['seconds']} s", flush=True)
        row["seconds"] = round(time.perf_counter()-t0, 1)
        out.parent.mkdir(parents=True, exist_ok=True)
        with open(out, "a", encoding="utf-8") as fh:
            fh.write(json.dumps(row, default=lambda x: x.item() if isinstance(x, np.generic) else str(x))+"\n")


def table(args):
    rows = []
    for p in args.rows:
        with open(p, encoding="utf-8") as fh:
            rows += [json.loads(x) for x in fh if x.strip()]
    rows.sort(key=lambda r: (r["days"], L8.index(r["layout"]) if r["layout"] in L8 else 99, r["feeder"]))
    methods = [m for m in METHODS if any(m in r["methods"] for r in rows)]
    print("| case | n | method | MAST meters kept | right paths | right paths behind cabinet lines | line F1 | "
          "false lines | cabinet lines found | exact tree | seconds |")
    print("|---|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|")
    total = {m: dict(kept=0, n=0, right=0, rb=0, nb=0, f1=0., false=0, cab=0, ncab=0, exact=0, seconds=0., cases=0,
                     failed=0) for m in methods}
    for r in rows:
        for m in methods:
            e = r["methods"].get(m)
            if e is None:
                continue
            x, t = e["metrics"], total[m]
            t["seconds"] += e["seconds"]
            t["cases"] += 1
            if x is None:
                t["failed"] += 1
                print(f"| {r['feeder']} | {r['n']} | {m} | failed | | | | | | | {e['seconds']:.1f} |")
                continue
            for key in ("kept", "n", "right", "rb", "nb", "false", "cab", "ncab", "exact"):
                t[key] += x[key]
            t["f1"] += x["f1"]
            print(f"| {r['feeder']} | {r['n']} | {m} | {x['kept']}/{x['n']} | {x['right']}/{x['n']} | {x['rb']}/{x['nb']} | "
                  f"{x['f1']:.3f} | {x['false']} | {x['cab']}/{x['ncab']} | {x['exact']} | {e['seconds']:.1f} |")
    print("\n| method | cases | MAST meters kept | MAST accuracy | right paths | right paths behind cabinet lines | "
          "mean line F1 | false lines | cabinet lines found | exact trees | failed | seconds |")
    print("|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|")
    for m in methods:
        t = total[m]
        ok = t["cases"]-t["failed"]
        print(f"| {m} | {t['cases']} | {t['kept']}/{t['n']} | {t['kept']/max(t['n'], 1):.3f} | {t['right']}/{t['n']} | "
              f"{t['rb']}/{t['nb']} | {t['f1']/max(ok, 1):.3f} | {t['false']} | {t['cab']}/{t['ncab']} | "
              f"{t['exact']} | {t['failed']} | {t['seconds']:.0f} |")
    flynn_rows = [(r["feeder"], m, r["methods"][m]["library"]) for r in rows for m in ("flynn", "flynn_v0")
                  if m in r["methods"] and r["methods"][m].get("library")]
    if flynn_rows:
        print("\n| case | arm | library size | distinct trees | selected | selected kept | first candidate kept | "
              "library best kept (truth-selected, not deployable) |")
        print("|---|---|---:|---:|---:|---:|---:|---:|")
        for name, m, lib in flynn_rows:
            print(f"| {name} | {m} | {lib['size']} | {lib['distinct']} | {lib['selected']} | {lib['selected_kept']} | "
                  f"{lib['first_kept']} | {lib['truth_selected_best']['kept']} |")


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="command", required=True)
    r = sub.add_parser("run")
    ints = lambda s: tuple(int(x) for x in s.split(","))
    r.add_argument("--seeds", type=ints, default=(81,))
    r.add_argument("--days", type=ints, default=(8,))
    r.add_argument("--layouts", type=lambda s: tuple(s.split(",")), default=L8)
    r.add_argument("--per-seed", type=int, default=2)
    r.add_argument("--names", type=lambda s: frozenset(x for x in s.split(",") if x), default=None)
    r.add_argument("--methods", type=lambda s: tuple(s.split(",")), default=METHODS)
    r.add_argument("--via-baseline", action="store_true",
                   help="also run the Flynn arms through run_baseline and check the same status and tree (doubles "
                        "their time)")
    r.add_argument("--out", required=True)
    t = sub.add_parser("table")
    t.add_argument("rows", nargs="+")
    a = p.parse_args(argv)
    {"run": run, "table": table}[a.command](a)


if __name__ == "__main__":
    main()
