"""Run PROP on a set of cases at one experiment point, one worker per case, and print the pooled table per layout
family (A, M) in the order of the study's tables (MAST accuracy first); with --probe also the rung x + 1 against
(x + 1) + 0 case by case (the same Algorithm 1 on both sides): 5 + 1 against 6 + 0 by default.

    python run_all.py --seeds 81 --workers 16                       # 8 + 0 on the 16 cases of seed 81
    python run_all.py --seeds 81 --workers 16 --days 6              # 6 + 0 (--days 5: 5 + 0)
    python run_all.py --seeds 81 --workers 16 --start               # the 5 + 0 starts of the rung
    python run_all.py --seeds 81 --workers 16 --probe               # 5 + 1 against 6 + 0

Rows go to results/run_all_<seeds>_<point>.jsonl. A case already there is reused only when its row was made by this
commit (a clean checkout) at the same point; the table holds only the cases asked for in this run, and the run ends
with how many were asked for, reused, run and failed. Algorithm 1's limits are 3600 s per node MIQP and for the first
tree MIQP (Gurobi stops a solve when it proves the optimum, so they bind only on hard solves): a hard case can take
hours. Limits are wall-clock, so run at most one worker per physical core.
"""
import argparse
import json
import os
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

for key in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(key, "1")

HERE = Path(__file__).resolve().parent


def job(args):
    import run_case
    from topo.runs.node_study import code_version
    layout, seed, draw, point, days, passive = args
    try:
        return run_case.run(layout, seed, draw, point, days, passive)
    except Exception as e:                       # a failed case is recorded and reported, the others go on
        import traceback
        return dict(case=f"{layout}_{draw}_s{seed}", layout=layout, seed=seed, draw=draw, point=point,
                    days=days if point == "x0" else passive+1, passive=None if point == "x0" else passive,
                    code=code_version(), error=repr(e), traceback=traceback.format_exc())


def key(r):
    """What a row was made by: the case, its point, days and passive days, and the commit (None when the checkout
    differed from it, or without git: such a row is never reused)."""
    code = r.get("code") or {}
    return (r.get("layout"), r.get("seed"), r.get("draw"), r.get("point"), r.get("days"), r.get("passive"),
            None if code.get("dirty") is not False else code.get("commit"), (r.get("data") or {}).get("digest"))


def solver_cell(sides):
    """The topology search's MIQPs over the cases: proved / all, stopped, and stopped with a gap of at least m."""
    n = proved = big = 0
    for s in sides:
        for part in ("topology_tree", "topology_node"):
            n, proved, big = n+s[part]["n"], proved+s[part]["proved"], big+s[part]["gap_at_least_m"]
    return f"{proved}/{n} | {n-proved} | {big}"


def table(rows):
    import cases
    out, pairs = [], []
    for fam, layouts in (("A", cases.LAYOUTS_A), ("M", cases.LAYOUTS_M)):
        sel = [r for r in rows if r.get("layout") in layouts]
        parts = []
        for r in sel:
            if "alg1" in r:
                parts.append((f"{r['days']}+0", r["alg1"]))
            if "start" in r:
                parts.append((f"{r['passive']}+0 start", r["start"]))
            if "ladder" in r:
                parts.append((f"{r['passive']}+0 start", r["ladder"]["start"]))
                parts.append((f"{r['passive']}+1", r["ladder"]["end"]))
        for point in dict.fromkeys(p for p, _ in parts):
            xs = [x for p, x in parts if p == point]
            p = cases.pooled([x["accuracy"] for x in xs])
            out.append(f"| {fam} | {point} | {p['cases']} | {100*p['mast']:.1f}% | {100*p['right']:.1f}% | "
                       f"{100*p['behind']:.1f}% | {p['found']}/{p['cabinets']} | {p['extra']} | {p['f1']:.3f} | "
                       f"{solver_cell([x['solver'] for x in xs])} | {sum(x['seconds'] for x in xs)/len(xs):.0f} | "
                       f"{p['certified']} | {p['certified_wrong']} |")
        d = [r["ladder"]["end"]["accuracy"]["mast_kept"]-r["alg1"]["accuracy"]["mast_kept"]
             for r in sel if "alg1" in r and "ladder" in r]
        if d:                                    # case by case, the same Algorithm 1 on both sides
            x = next(r["passive"] for r in sel if "ladder" in r)
            pairs.append(f"{fam}: {x}+1 against {x+1}+0 by MAST accuracy, case by case: {sum(v > 0 for v in d)} better, "
                         f"{sum(v < 0 for v in d)} worse, {sum(v == 0 for v in d)} equal")
    head = ["| set | point | cases | MAST accuracy | right paths | behind cabinets | cabinet lines found | false lines "
            "| F1 | MIQPs proved | stopped | stopped, gap >= m | seconds (mean) | certified | false certified |",
            "| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |"]
    return "\n".join(head+out+([""]+pairs if pairs else []))


def main():
    import cases
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--seeds", default="81")
    p.add_argument("--layouts", default=",".join(cases.LAYOUTS_A+cases.LAYOUTS_M))
    p.add_argument("--draws", default="0,1")
    p.add_argument("--workers", type=int, default=4)
    p.add_argument("--days", type=int, default=8, help="x of x + 0 (8, 6 or 5; default 8)")
    p.add_argument("--start", action="store_true", help="the rung's starts (--passive + 0)")
    p.add_argument("--probe", action="store_true", help="the rung --passive + 1 against (--passive + 1) + 0")
    p.add_argument("--passive", type=int, default=None, help="with --start or --probe: the passive days (default "
                   "run_case.PASSIVE, 5)")
    p.add_argument("--out", default=None)
    a = p.parse_args()
    import run_case
    from topo.runs.node_study import code_version
    seeds = tuple(map(int, a.seeds.split(",")))
    point = "probe" if a.probe else "start" if a.start else "x0"
    passive = run_case.PASSIVE if a.passive is None else a.passive
    days = a.days if point == "x0" else passive+1
    asked = [(l, s, d, point, days, passive)
             for (l, s, d) in cases.case_set(a.layouts.split(","), seeds, tuple(map(int, a.draws.split(","))))]
    name = {"x0": f"{days}p0", "start": f"start{passive}p0", "probe": f"probe{passive}p1"}[point]
    out = Path(a.out) if a.out else HERE/"results"/f"run_all_{a.seeds.replace(',', '')}_{name}.jsonl"
    out.parent.mkdir(parents=True, exist_ok=True)
    code = code_version() or {}
    commit = None if code.get("dirty") is not False else code.get("commit")
    if commit is None:
        print("the checkout differs from its commit (or has no git): no row in the file is reused", flush=True)
    import datafp
    data = datafp.fingerprint()
    if data is None:
        raise SystemExit("data missing: run setup_data.py")
    if not data["study"]:
        print("the data are NOT the study's files (data/MANIFEST.json): rows are marked with their fingerprint", flush=True)
    want = {(l, s, d, pt, dy, None if pt == "x0" else ps, commit, data["digest"]): (l, s, d, pt, dy, ps)
            for l, s, d, pt, dy, ps in asked}
    have = {}
    if out.exists() and commit is not None:
        for line in out.read_text(encoding="utf-8").splitlines():
            r = json.loads(line)
            if "error" not in r and key(r) in want:
                have[key(r)] = r
    todo = [t for k, t in want.items() if k not in have]
    print(f"{len(asked)} cases asked for: {len(have)} reused from {out}, {len(todo)} to run", flush=True)
    new, failed = [], []
    with ProcessPoolExecutor(a.workers) as pool:
        for j in as_completed([pool.submit(job, t) for t in todo]):
            r = j.result()
            (failed if "error" in r else new).append(r)
            with open(out, "a", encoding="utf-8") as fh:
                fh.write(json.dumps(r, default=str)+"\n")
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
