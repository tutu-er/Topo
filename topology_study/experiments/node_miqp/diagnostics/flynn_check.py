"""P0 (D21): the Flynn baseline beside the other passive baselines on development cases (a builder check, not a
registered run). For each case-point (a case and d passive days: main_cases' instances and with_settings, as
builder_tol.py builds them; the data node_study.Simulator(f).history(), as main_cases.one reads them) it runs
passive_baselines.run_baseline for flynn, flynn_v0 (labelled sensitivity: the measured PCC voltage), park, rg and
rnj at their published or registered defaults, and measures each tree as the tables do: MAST meters kept (first),
right paths, right paths behind the cabinet lines, line F1, false lines, cabinet lines found, exact tree; seconds.
For the Flynn arms it also records the candidate library: its size, distinct trees, the selected candidate, the first
candidate (the grouping before any backtracking), cap and wall-guard hits and, labelled truth-selected (never
deployable), the library's best candidate by MAST meters kept; and the pair-rule sensitivity "lambda reading" (FT26
2.5.4's wording of the pair rule, flynn.LAMBDA) from the same fitted sensitivities (no second program), never an arm's
row. --save-fits keeps each Flynn fit (R, X, delta) in a git-ignored .npz for offline regrouping.

Only the tuning cases are allowed (seeds 81-83, layouts L8, pool dev): D21 fixes Flynn's calibration on them before
any seed 84-86 row, and EDP layouts need edp_wg's guards (builder_tol.py). Rows append to --out (one per
case-point; a case-point already there is skipped), so a long list can be split over several runs.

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
TUNING_SEEDS = (81, 82, 83)
LAMBDA_ROWS = {"flynn": "flynn, lambda reading", "flynn_v0": "flynn_v0, lambda reading"}


def measure(tree, f):
    """A tree's measures (MAST first), computed as builder_tol.measure computes them (main_cases.right_paths and
    mast_metrics, node_study.grouping_f1). A failed run (tree None) counts as nothing found: 0 meters kept, 0 right
    paths, F1 0, no cabinet line, over the same denominators (failed=True)."""
    from ptid.method.sets import canonical
    from ptid.runs import main_cases as mc
    from ptid.runs.node_study import grouping_f1
    true = f.truth()[0]
    behind = sorted({i for rl in f.root_lines() for i in rl})
    truth = set(canonical(true))
    if tree is None:
        return dict(kept=0, n=f.n, right=0, rb=0, nb=len(behind), f1=0., f1_num=0, f1_den=len(truth), false=0, cab=0,
                    ncab=len(f.root_lines()), exact=0, failed=True)
    T = [tuple(C) for C in tree]
    found = set(canonical(T))
    right, n = mc.right_paths(T, f)
    rb, nb = mc.right_paths(T, f, behind)
    dist = mc.mast_metrics(T, f)["mast_distance"]
    got = set(T)
    return dict(kept=n-dist, n=n, right=right, rb=rb, nb=nb, f1=grouping_f1(T, true), f1_num=2*len(found & truth),
                f1_den=len(found)+len(truth), false=len(set(T)-set(true)),
                cab=sum(tuple(rl) in got for rl in f.root_lines()), ncab=len(f.root_lines()), exact=int(found == truth))


def cases(args):
    from ptid.runs import main_cases as mc
    if not set(args.seeds) <= set(TUNING_SEEDS) or not set(args.layouts) <= set(L8):
        raise SystemExit(f"FLYNN_CHECK REFUSED: seeds {args.seeds}, layouts {args.layouts}: the tuning cases only "
                         f"(seeds {TUNING_SEEDS}, layouts L8, pool dev) until Flynn's calibration is committed (D21)")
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


def flynn_arm(method, data, f, rule="global", fitted=None):
    """run_baseline's flynn branch (flynn.run's steps, the same caught exceptions), keeping the library: (row entry
    fields, keep). rule and fitted: flynn.library's (the lambda reading reuses the arm's fit)."""
    import gurobipy as gp
    import numpy as np
    from ptid.method.builders import tree_family
    from ptid.method.sets import lines_of
    from ptid.runs import flynn
    keep, diagnostics = {}, {}
    t1 = time.perf_counter()
    try:
        out = flynn.library(data["P"], data["Q"], data["Y"], data["V0sq"], method == "flynn_v0", None, diagnostics,
                            rule, fitted)
        keep.update(out)
        edges = out["library"][out["selected"]]["edges"]
        family = tree_family([e[:3] for e in edges], f.n, -np.inf)
        r = dict(status="ok", tree=list(lines_of(family, f.n)), error=None)
    except (ValueError, RuntimeError, gp.GurobiError, np.linalg.LinAlgError) as exc:    # as run_baseline
        r = dict(status="failed", tree=None, error=str(exc))
    r.update(seconds=time.perf_counter()-t1, diagnostics=diagnostics)
    return r, keep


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
            if method.startswith("flynn"):
                r, keep = flynn_arm(method, data, f)
                if args.via_baseline:
                    check = pb.run_baseline(method, data["P"], data["Q"], data["Y"], data["V0sq"])
                    assert check["status"] == r["status"] and check["tree"] == r["tree"], (f.name, method)
            else:
                r = pb.run_baseline(method, data["P"], data["Q"], data["Y"], data["V0sq"])
            entry = dict(status=r["status"], error=r.get("error"), seconds=round(r["seconds"], 2),
                         tree=None if r["tree"] is None else [list(C) for C in r["tree"]], metrics=measure(r["tree"], f))
            if method.startswith("flynn"):
                entry["diagnostics"] = r["diagnostics"]
                if keep:
                    entry["library"] = flynn_library(keep, f)
                    if args.save_fits:
                        fits = Path(args.save_fits)
                        fits.mkdir(parents=True, exist_ok=True)
                        np.savez_compressed(fits/f"{f.name}_d{d}_{method}.npz", R=keep["R"], X=keep["X"],
                                            delta=keep["delta"])
                    lr, lkeep = flynn_arm(method, data, f, "lambda", keep)       # the same fit, FT26 2.5.4's rule
                    entry["lambda_reading"] = dict(
                        note="labelled sensitivity: FT26 2.5.4's pair rule on the same fit; never an arm's row",
                        status=lr["status"], error=lr["error"], seconds=round(lr["seconds"], 2),
                        tree=None if lr["tree"] is None else [list(C) for C in lr["tree"]],
                        metrics=measure(lr["tree"], f), grouping=lr["diagnostics"].get("grouping"),
                        library=flynn_library(lkeep, f) if lkeep else None)
            row["methods"][method] = entry
            m = entry["metrics"]
            print(f"  {f.name} {method}: {r['status']} kept {m['kept']}/{m['n']} F1 {m['f1']:.3f} false {m['false']} "
                  f"{entry['seconds']} s", flush=True)
            if "lambda_reading" in entry:
                m = entry["lambda_reading"]["metrics"]
                print(f"  {f.name} {LAMBDA_ROWS[method]}: kept {m['kept']}/{m['n']} F1 {m['f1']:.3f} false "
                      f"{m['false']}", flush=True)
        row["seconds"] = round(time.perf_counter()-t0, 1)
        out.parent.mkdir(parents=True, exist_ok=True)
        with open(out, "a", encoding="utf-8") as fh:
            fh.write(json.dumps(row, default=lambda x: x.item() if isinstance(x, np.generic) else str(x))+"\n")


def failure_kind(error):
    """failed (guard): our identifiability guard (not a failure of the published method); failed (solver): the
    program did not reach optimality; failed: anything else (bad data)."""
    from ptid.runs.flynn import GUARD
    error = error or ""
    return "failed (guard)" if error.startswith(GUARD) else \
        "failed (solver)" if "ended with status" in error or "Gurobi" in error else "failed"


def table(args):
    """The tables of the rows in the given files, merged per case-point (feeder, days): a method in a later file
    replaces the same method of an earlier one (e.g. a rerun of the Flynn arms beside the earlier park, rg, rnj)."""
    merged = {}
    for p in args.rows:
        with open(p, encoding="utf-8") as fh:
            for r in (json.loads(x) for x in fh if x.strip()):
                for e in r["methods"].values():
                    e["code"] = (r.get("code") or {}).get("commit", "?")[:7]+("+dirty" if (r.get("code") or {}).get(
                        "dirty") else "")
                key = (r["feeder"], r["days"])
                if key in merged:
                    merged[key]["methods"].update(r["methods"])
                else:
                    merged[key] = r
    rows = sorted(merged.values(), key=lambda r: (r["days"], L8.index(r["layout"]) if r["layout"] in L8 else 99,
                                                   r["feeder"]))
    codes = {}
    for r in rows:
        for m, e in r["methods"].items():
            codes.setdefault(m, set()).add(e["code"])
    print("code of the rows: "+"; ".join(f"{m} {', '.join(sorted(c))}" for m, c in codes.items())+"\n")
    for r in rows:                      # the Flynn arms' lambda readings as rows of their own (labelled sensitivity)
        for m, name in LAMBDA_ROWS.items():
            if r["methods"].get(m, {}).get("lambda_reading"):
                r["methods"][name] = r["methods"][m]["lambda_reading"]
    methods = [m for m in (*METHODS, *LAMBDA_ROWS.values()) if any(m in r["methods"] for r in rows)]
    keys = ("kept", "n", "right", "rb", "nb", "false", "cab", "ncab", "exact")
    print("| case | n | method | MAST meters kept | right paths | right paths behind cabinet lines | line F1 | "
          "false lines | cabinet lines found | exact tree | seconds |")
    print("|---|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|")
    total = {m: dict(all={k: 0 for k in keys}, ok={k: 0 for k in keys}, f1=0., seconds=0., cases=0, failed={},
                     cap=0, wall=0) for m in methods}
    for r in rows:
        solved = [e["metrics"] for e in r["methods"].values() if e.get("metrics") and not e["metrics"].get("failed")]
        for m in methods:
            e = r["methods"].get(m)
            if e is None:
                continue
            t, x = total[m], e["metrics"]
            t["seconds"] += e["seconds"]
            t["cases"] += 1
            g = (e.get("diagnostics") or {}).get("grouping") or e.get("grouping") or {}
            t["cap"] += bool(g.get("cap_hit"))                # Flynn's search limits (not F23's own): counted apart
            t["wall"] += bool(g.get("wall_hit"))
            if x is None or x.get("failed"):           # rows before the fix stored None: the feeder's denominators
                ref = solved[0] if solved else dict(nb=0, ncab=0)
                x = dict(kept=0, n=r["n"], right=0, rb=0, nb=ref["nb"], false=0, cab=0, ncab=ref["ncab"], exact=0,
                         f1=0.)
                kind = failure_kind(e.get("error"))
                t["failed"][kind] = t["failed"].get(kind, 0)+1
                print(f"| {r['feeder']} | {r['n']} | {m} | {kind} (0/{r['n']}) | | | | | | | {e['seconds']:.1f} |")
            else:
                for key in keys:
                    t["ok"][key] += x[key]
                print(f"| {r['feeder']} | {r['n']} | {m} | {x['kept']}/{x['n']} | {x['right']}/{x['n']} | "
                      f"{x['rb']}/{x['nb']} | {x['f1']:.3f} | {x['false']} | {x['cab']}/{x['ncab']} | {x['exact']} | "
                      f"{e['seconds']:.1f} |")
            for key in keys:
                t["all"][key] += x[key]
            t["f1"] += x["f1"]
    print("\nPooled over every case-point (a failed case-point counts as nothing found: 0 meters kept, F1 0); then the "
          "solved case-points only. The lambda readings are a labelled sensitivity (FT26 2.5.4's pair rule on the "
          "same fit), never an arm's row. Cap / wall hits: Flynn case-points whose library stopped at the candidate "
          "cap or the wall guard (search limits that are not F23's own).\n")
    print("| method | case-points | MAST meters kept | MAST accuracy | right paths | right paths behind cabinet lines | "
          "mean line F1 | false lines | cabinet lines found | exact trees | failed | cap / wall hits | seconds |")
    print("|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|---:|---:|")
    for m in methods:
        t = total[m]
        nf = sum(t["failed"].values())
        failed = ", ".join(f"{v} {k}" for k, v in sorted(t["failed"].items())) or "0"
        hits = f"{t['cap']} / {t['wall']}" if m.startswith("flynn") else ""
        for label, s, count in (("all", t["all"], t["cases"]), ("solved only", t["ok"], t["cases"]-nf)):
            if label == "solved only" and not nf:
                continue
            f1 = t["f1"]/max(count, 1)                 # the failed ones add F1 0 to the sum
            print(f"| {m}{'' if label == 'all' else ' (solved only)'} | {count} | {s['kept']}/{s['n']} | "
                  f"{s['kept']/max(s['n'], 1):.3f} | {s['right']}/{s['n']} | {s['rb']}/{s['nb']} | {f1:.3f} | "
                  f"{s['false']} | {s['cab']}/{s['ncab']} | {s['exact']} | {failed if label == 'all' else ''} | "
                  f"{hits if label == 'all' else ''} | {t['seconds']:.0f} |")
    flynn_rows = [(r["feeder"], m, r["methods"][m]) for r in rows for m in (*LAMBDA_ROWS, *LAMBDA_ROWS.values())
                  if m in r["methods"] and r["methods"][m].get("library")]
    if flynn_rows:
        print("\n| case | arm | library size | distinct trees | cap hit | wall hit | selected | selected kept | "
              "first candidate kept | library best kept (truth-selected, not deployable) |")
        print("|---|---|---:|---:|---|---|---:|---:|---:|---:|")
        for name, m, e in flynn_rows:
            lib, g = e["library"], (e.get("diagnostics") or {}).get("grouping") or e.get("grouping") or {}
            print(f"| {name} | {m} | {lib['size']} | {lib['distinct']} | {g.get('cap_hit')} | {g.get('wall_hit')} | "
                  f"{lib['selected']} | {lib['selected_kept']} | {lib['first_kept']} | "
                  f"{lib['truth_selected_best']['kept']} |")
    solver = [(r["feeder"], m, r["methods"][m]) for r in rows for m in LAMBDA_ROWS if m in r["methods"]]
    if solver:
        print("\n| case | arm | program | status | barrier iterations | max violation | fit check | null dimension | "
              "min R / median depth | first candidate: decisions under s / all | collinear meters | unfixed R pairs |")
        print("|---|---|---|---|---:|---:|---:|---:|---:|---:|---|---|")
        for name, m, e in solver:
            d = e.get("diagnostics") or {}
            p, g = d.get("program") or {}, d.get("grouping") or {}
            fmt = lambda v, spec: "" if v is None else format(v, spec)
            print(f"| {name} | {m} | {p.get('kind')} | {p.get('status_name')} | {p.get('bar_iterations')} | "
                  f"{fmt(p.get('max_violation'), '.1e')} | {fmt(p.get('fit_check'), '.1e')} | "
                  f"{(p.get('factor') or {}).get('null_dimension', '')} | {fmt(p.get('min_R_over_median_depth'), '.1e')} | "
                  f"{g.get('first_par_under_s', '')}/{g.get('first_decisions', '')} | {d.get('collinear_meters')} | "
                  f"{d.get('unidentified_pairs', '')} |")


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
    r.add_argument("--save-fits", default=None, metavar="DIR",
                   help="keep each Flynn fit (R, X, delta) as DIR/<case>_d<days>_<arm>.npz (git-ignored outputs only)")
    r.add_argument("--out", required=True)
    t = sub.add_parser("table")
    t.add_argument("rows", nargs="+")
    a = p.parse_args(argv)
    {"run": run, "table": table}[a.command](a)


if __name__ == "__main__":
    main()
