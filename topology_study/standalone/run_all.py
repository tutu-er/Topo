"""Run the case study: Algorithm 1 (and with --probe, the ladder rung with Algorithm 2) on a set of cases, one
worker per case, and print the pooled table per layout family (A, M), MAST accuracy first; with --probe also
the rung x + 1 against (x + 1) + 0 case by case (the same Algorithm 1 on both sides): 5 + 1 against 6 + 0 by default.

    python run_all.py --seeds 81 --workers 16                       # the 16 cases of seed 81, 8 days
    python run_all.py --seeds 81 --workers 16 --probe               # 5 + 1 against 6 + 0
    python run_all.py --seeds 81 --workers 16 --probe --passive 7   # 7 + 1 against 8 + 0

Rows go to results/run_all_<seeds>.jsonl. A case already there is reused only when its row was made by this commit
(a clean checkout) with the same days and rung; the table holds only the cases asked for in this run, and the run
ends with how many were asked for, reused, run and failed (a code review, 2026-12-05: until then any row of the same
case was reused and every row in the file was tabled, whatever its code, rung or layout). Use one output file per
configuration all the same. Limits are wall-clock, so run at most one worker per physical core.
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
    layout, seed, draw, probe, passive = args
    try:
        return run_case.run(layout, seed, draw, probe, passive=passive)
    except Exception as e:                       # a failed case is recorded and reported, the others go on
        import traceback
        return dict(case=f"{layout}_{draw}_s{seed}", layout=layout, seed=seed, draw=draw,
                    days=passive+1 if probe else 8, passive=passive if probe else None, code=code_version(),
                    error=repr(e), traceback=traceback.format_exc())


def key(r):
    """What a row was made by: the case, its days, the rung's passive days (None without a rung) and the commit (None
    when the checkout differed from it, or without git: such a row is never reused)."""
    code = r.get("code") or {}
    passive = r["ladder"].get("passive") if "ladder" in r else r.get("passive")
    return (r.get("layout"), r.get("seed"), r.get("draw"), r.get("days", 8), passive,
            None if code.get("dirty") is not False else code.get("commit"))


def table(rows):
    import cases
    out, pairs = [], []
    for fam, layouts in (("A", cases.LAYOUTS_A), ("M", cases.LAYOUTS_M)):
        sel = [r for r in rows if r.get("layout") in layouts]
        L = next((r["ladder"] for r in sel if "ladder" in r), None)
        x, k = (L.get("passive", 8-L["k"]), L["k"]) if L else (8, 0)
        for rung, acc in ((f"{x+k}+0", [r["alg1"]["accuracy"] for r in sel if "alg1" in r]),
                          (f"{x} passive", [r["ladder"]["start"]["accuracy"] for r in sel if "ladder" in r]),
                          (f"{x}+{k}", [r["ladder"]["end"]["accuracy"] for r in sel if "ladder" in r])):
            if acc:
                p = cases.pooled(acc)
                out.append(f"| {fam} | {rung} | {p['cases']} | {100*p['mast']:.1f}% | {100*p['right']:.1f}% | "
                           f"{100*p['behind']:.1f}% | {p['found']}/{p['cabinets']} | {p['certified']} | "
                           f"{p['certified_wrong']} | {p['f1']:.3f} | {p['extra']} |")
        d = [r["ladder"]["end"]["accuracy"]["mast_kept"]-r["alg1"]["accuracy"]["mast_kept"]
             for r in sel if "alg1" in r and "ladder" in r]
        if d:                                    # case by case, the same Algorithm 1 on both sides
            pairs.append(f"{fam}: {x}+{k} against {x+k}+0 by MAST accuracy, case by case: {sum(x > 0 for x in d)} better, "
                         f"{sum(x < 0 for x in d)} worse, {sum(x == 0 for x in d)} equal")
    head = ["| set | rung | cases | MAST accuracy | right path | behind cabinets | cabinet lines found | certified | "
            "wrong certificates | F1 | extra lines |",
            "| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |"]
    return "\n".join(head+out+([""]+pairs if pairs else []))


def main():
    import cases
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--seeds", default="81")
    p.add_argument("--layouts", default=",".join(cases.LAYOUTS_A+cases.LAYOUTS_M))
    p.add_argument("--draws", default="0,1")
    p.add_argument("--workers", type=int, default=4)
    p.add_argument("--probe", action="store_true")
    p.add_argument("--passive", type=int, default=None, help="with --probe: the passive days x of x + 1 (default "
                   "run_case.PASSIVE, 5)")
    p.add_argument("--out", default=None)
    a = p.parse_args()
    import run_case
    from topo.runs.node_study import code_version
    seeds = tuple(map(int, a.seeds.split(",")))
    passive = run_case.PASSIVE if a.passive is None else a.passive
    asked = [(l, s, d, a.probe, passive)
             for (l, s, d) in cases.case_set(a.layouts.split(","), seeds, tuple(map(int, a.draws.split(","))))]
    rung = f"_probe{passive}p1" if a.probe else ""
    out = Path(a.out) if a.out else HERE/"results"/f"run_all_{a.seeds.replace(',', '')}{rung}.jsonl"
    out.parent.mkdir(parents=True, exist_ok=True)
    code = code_version() or {}
    commit = None if code.get("dirty") is not False else code.get("commit")
    if commit is None:
        print("the checkout differs from its commit (or has no git): no row in the file is reused", flush=True)
    want = {(l, s, d, passive+1 if p else 8, passive if p else None, commit): (l, s, d, p, passive)
            for l, s, d, p, passive in asked}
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
                    import run_case
                    run_case.show(r)
            except Exception as e:
                print(f"(log line failed, the row is written: {e!r})", flush=True)
    rows = list(have.values())+new             # the cases asked for only, made by this code with these settings
    print(table(rows))
    print(f"{len(asked)} cases asked for: {len(rows)} in the table ({len(have)} reused, {len(new)} run now), "
          f"{len(failed)} failed" + "".join(f"\n  FAILED {r['case']}: {r['error']}" for r in failed))


if __name__ == "__main__":
    main()
