"""Run PROP on a set of cases at one experiment point, one worker per case, and print the pooled table per layout
family (A, M) in the order of the study's tables (MAST accuracy first); with --probe also the rung x + 1 against
(x + 1) + 0 case by case (the same Algorithm 1 on both sides): 5 + 1 against 6 + 0 by default.

    python run_all.py --seeds 81 --workers 16                       # 8 + 0 on the 16 cases of seed 81
    python run_all.py --seeds 81 --workers 16 --days 6              # 6 + 0 (--days 5: 5 + 0)
    python run_all.py --seeds 81 --workers 16 --start               # the 5 + 0 starts of the rung
    python run_all.py --seeds 81 --workers 16 --probe               # 5 + 1 against 6 + 0

Rows go to results/run_all_<seeds>_<point>.jsonl. A case already there is reused only when its row was made by this
commit (a clean checkout) at the same point, with the same data, settings and all requested sides. The run ends
with how many were asked for, reused, run and failed. Algorithm 1's limits are 3600 s per node MIQP and for the first
tree MIQP (Gurobi stops a solve when it proves the optimum, so they bind only on hard solves): a hard case can take
hours. Limits are wall-clock, so run at most one worker per physical core.
"""
import argparse
import json
import math
import os
import traceback
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

for key in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(key, "1")

HERE = Path(__file__).resolve().parent


def request(args):
    layout, seed, draw, point, days, passive = args
    return dict(case=f"{layout}_{draw}_s{seed}", layout=layout, seed=seed, draw=draw, point=point,
                days=days, passive=None if point == "x0" else passive, hidden=[], plain=True)


def key(r):
    """Match settings in their stored form (JSON arrays include Python tuples)."""
    code = r.get("code") or {}
    return (r["layout"], r["seed"], r["draw"], r["point"], r["days"], r["passive"],
            None if code.get("dirty") is not False else code.get("commit"), r["data"]["digest"], r["data"]["study"],
            json.dumps(r["config"], sort_keys=True, default=str))


def sides(r):
    if r["point"] == "x0":
        return [(f"{r['days']}+0", r["alg1"])]
    start = f"{r['passive']}+0 start"
    if r["point"] == "start":
        return [(start, r["start"])]
    if r["point"] == "probe" and r["ladder"]["passive"] == r["passive"] and r["ladder"]["k"] == 1:
        return [(f"{r['days']}+0", r["alg1"]), (start, r["ladder"]["start"]),
                (f"{r['passive']}+1", r["ladder"]["end"])]
    raise ValueError("inconsistent experiment point")


def complete(r):
    """A batch requests plain cases and both arms of every comparison. Check each side before counting it."""
    if not isinstance(r, dict) or "error" in r or r.get("hidden") != [] or r.get("plain") is not True:
        return False
    try:
        if r["point"] == "probe":
            ladder = r["ladder"]
            if any(ladder["settings"][k] != r["config"][k] for k in ("budget", "order_gap", "order_seconds")):
                return False
            end = ladder["end"]
            if (end["dual"]["path"] not in ("N", "L") or not 0 <= end["hours"] <= 24 or
                    any(not math.isfinite(end[k]) for k in ("cost", "settled"))):
                return False
        for _, x in sides(r):
            a = x["accuracy"]
            if not all(math.isfinite(a[k]) for k in ("n", "mast_kept", "right", "n_behind", "found", "cabinets",
                                                      "extra", "f1", "certified", "certified_wrong")):
                return False
            if (a["n_behind"] and not math.isfinite(a["behind"])) or (not a["n_behind"] and a["behind"] is not None):
                return False
            if not math.isfinite(x["seconds"]) or not isinstance(x["tree"], list):
                return False
            for part in ("topology_tree", "topology_node"):
                s = x["solver"][part]
                if not 0 <= s["gap_unknown"] + s["gap_at_least_m"] <= s["n"] - s["proved"]:
                    return False
    except (KeyError, TypeError, ValueError, OverflowError):
        return False
    return True


def cached(path, want):
    have = {}
    with path.open("rb") as fh:
        for number, line in enumerate(fh, 1):
            try:
                r = json.loads(line)
                if not complete(r):
                    continue
                k = key(r)
                if k not in want:
                    continue
            except (KeyError, TypeError, ValueError, AttributeError):
                print(f"skipping invalid row {path}:{number}", flush=True)
                continue
            if k in have:
                raise SystemExit(f"duplicate matching result at {path}:{number} for {want[k]}")
            have[k] = r
    return have


def results(pool, todo, metadata):
    """Retain the request even if a worker exits before it can return its row."""
    import run_case
    pending = {}
    for k, args in todo.items():
        try:
            pending[pool.submit(run_case.run, *args)] = k, args
        except (Exception, SystemExit) as exc:
            yield dict(request(args), **metadata, error=repr(exc), traceback=traceback.format_exc())
    for future in as_completed(pending):
        k, args = pending[future]
        try:
            row = future.result()
            if not complete(row) or key(row) != k:
                raise ValueError("incomplete result or different case, code, data or settings")
        except (Exception, SystemExit) as exc:
            row = dict(request(args), **metadata, error=repr(exc), traceback=traceback.format_exc())
        yield row


def solver_cell(sides):
    """Topology MIQPs by status, with large and unknown gaps among stopped solves reported separately."""
    n = proved = big = unknown = 0
    for s in sides:
        for part in ("topology_tree", "topology_node"):
            n, proved, big = n+s[part]["n"], proved+s[part]["proved"], big+s[part]["gap_at_least_m"]
            unknown += s[part]["gap_unknown"]
    return f"{proved}/{n} | {n-proved} | {big} | {unknown}"


def table(rows):
    import cases
    out, pairs = [], []
    for fam, layouts in (("A", cases.LAYOUTS_A), ("M", cases.LAYOUTS_M), ("Other", cases.LAYOUTS_OTHER)):
        sel = [r for r in rows if r.get("layout") in layouts]
        parts = [part for r in sel for part in sides(r)]
        for point in dict.fromkeys(p for p, _ in parts):
            xs = [x for p, x in parts if p == point]
            p = cases.pooled([x["accuracy"] for x in xs])
            behind = "-" if p["behind"] is None else f"{100*p['behind']:.1f}%"
            out.append(f"| {fam} | {point} | {p['cases']} | {100*p['mast']:.1f}% | {100*p['right']:.1f}% | "
                       f"{behind} | {p['found']}/{p['cabinets']} | {p['extra']} | {p['f1']:.3f} | "
                       f"{solver_cell([x['solver'] for x in xs])} | {sum(x['seconds'] for x in xs)/len(xs):.0f} | "
                       f"{p['certified']} | {p['certified_wrong']} |")
        d = [r["ladder"]["end"]["accuracy"]["mast_kept"]-r["alg1"]["accuracy"]["mast_kept"]
             for r in sel if r["point"] == "probe"]
        if d:                                    # case by case, the same Algorithm 1 on both sides
            x = next(r["passive"] for r in sel if "ladder" in r)
            pairs.append(f"{fam}: {x}+1 against {x+1}+0 by MAST accuracy, case by case: {sum(v > 0 for v in d)} better, "
                         f"{sum(v < 0 for v in d)} worse, {sum(v == 0 for v in d)} equal")
    head = ["| set | point | cases | MAST accuracy | right paths | behind cabinets | cabinet lines found | false lines "
            "| F1 | MIQPs status 2 | stopped | stopped, gap >= m | stopped, unknown gap | seconds (mean) | certified | false certified |",
            "| --- | --- |"+" ---: |"*14]
    return "\n".join(head+out+([""]+pairs if pairs else []))


def main():
    import cases
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--seeds", default="81")
    p.add_argument("--layouts", default=",".join(cases.LAYOUTS_A+cases.LAYOUTS_M))
    p.add_argument("--draws", default="0,1")
    p.add_argument("--workers", type=int, default=4)
    p.add_argument("--days", type=int, default=8, help="x of x + 0 (8, 6 or 5; default 8)")
    mode = p.add_mutually_exclusive_group()
    mode.add_argument("--start", action="store_true", help="the rung's starts (--passive + 0)")
    mode.add_argument("--probe", action="store_true", help="the rung --passive + 1 against (--passive + 1) + 0")
    p.add_argument("--passive", type=int, default=None, help="with --start or --probe: the passive days (default "
                   "run_case.PASSIVE, 5)")
    p.add_argument("--out", default=None)
    a = p.parse_args()
    import run_case
    try:
        seeds, draws = (tuple(map(int, x.split(","))) for x in (a.seeds, a.draws))
    except ValueError:
        p.error("seeds and draws must be comma-separated integers")
    point = "probe" if a.probe else "start" if a.start else "x0"
    passive = run_case.PASSIVE if a.passive is None else a.passive
    days = a.days if point == "x0" else passive+1
    if a.workers < 1 or days < 1 or (point != "x0" and passive < 1):
        p.error("workers and the number of passive days must be positive")
    layouts = [l.strip() for l in a.layouts.split(",")]
    supported = cases.LAYOUTS_A + cases.LAYOUTS_M + cases.LAYOUTS_OTHER
    if any(l not in supported for l in layouts):
        p.error("choose layouts from " + ", ".join(supported))
    asked = [(l, s, d, point, days, passive) for (l, s, d) in cases.case_set(layouts, seeds, draws)]
    if len(set(asked)) != len(asked):
        p.error("duplicate cases in layouts, seeds or draws")
    name = {"x0": f"{days}p0", "start": f"start{passive}p0", "probe": f"probe{passive}p1"}[point]
    out = Path(a.out) if a.out else HERE/"results"/f"run_all_{a.seeds.replace(',', '')}_{name}.jsonl"
    out.parent.mkdir(parents=True, exist_ok=True)
    code = run_case.code_version() or {}
    reuse = code.get("dirty") is False and bool(code.get("commit"))
    if not reuse:
        print("the checkout differs from its commit (or has no git): no row in the file is reused", flush=True)
    import datafp
    try:
        data = datafp.runtime_fingerprint()
    except (OSError, RuntimeError) as exc:
        raise SystemExit(str(exc)) from exc
    if not data["study"]:
        print(f"the inputs in {datafp.data_root()} differ from the study's files. Rows record the fingerprint.", flush=True)
    metadata = dict(code=code, data=data, config=run_case.config())
    want = {key(dict(request(t), **metadata)): t for t in asked}
    have = cached(out, want) if reuse and out.exists() else {}
    todo = {k: t for k, t in want.items() if k not in have}
    print(f"{len(asked)} cases asked for: {len(have)} reused from {out}, {len(todo)} to run", flush=True)
    new, failed = [], []
    with ProcessPoolExecutor(a.workers) as pool:
        for r in results(pool, todo, metadata):
            (failed if "error" in r else new).append(r)
            with out.open("ab+") as fh:
                if fh.tell():                     # isolate a final line interrupted on an earlier run
                    fh.seek(-1, os.SEEK_END)
                    if fh.read(1) != b"\n":
                        fh.write(b"\n")
                fh.write((json.dumps(r, default=str)+"\n").encode("utf-8"))
            try:                                 # the row is written: a failed log line must not end the loop
                if "error" in r:
                    print(f"FAILED {r['case']}: {r['error']}", flush=True)
                else:
                    run_case.show(r)
            except Exception as e:
                print(f"(log line failed, the row is written: {e!r})", flush=True)
    rows = list(have.values())+new             # the cases asked for only, made by this code with these settings
    print(table(rows))
    print(f"{len(asked)} cases asked for: {len(rows)} in the table ({len(have)} reused, {len(new)} run now), "
          f"{len(failed)} failed" + "".join(f"\n  FAILED {r['case']}: {r['error']}" for r in failed))
    if failed or len(rows) < len(asked):         # an incomplete batch is a failure (2026-12-19 audit)
        print(f"INCOMPLETE: {len(asked)-len(rows)} of {len(asked)} cases have no row", flush=True)
        raise SystemExit(1)


if __name__ == "__main__":
    main()
