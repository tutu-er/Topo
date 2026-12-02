"""Run the case study: Algorithm 1 (and with --probe, the ladder rung with Algorithm 2) on a set of cases, one
worker per case, and print the pooled table per layout family (A, M).

    python run_all.py --seeds 81 --variants S,S2 --workers 16                # 16 cases x 2 variants
    python run_all.py --seeds 81 --variants S --workers 16 --probe           # with the 7 + 1 rung

Rows go to results/run_all_<variants>_<seeds>.jsonl (a case already there is skipped); limits are wall-clock, so
run at most one worker per physical core (the study's server: 16 cores, 16 workers).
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
    layout, seed, draw, variant, probe, stakes = args
    try:
        return run_case.run(layout, seed, draw, variant, probe, stakes)
    except Exception as e:                       # a failed case is recorded and reported, the others go on
        import traceback
        return dict(case=f"{layout}_{draw}_s{seed}", variant=variant, error=repr(e), traceback=traceback.format_exc())


def table(rows):
    import cases
    out = []
    for fam, layouts in (("A", cases.LAYOUTS_A), ("M", cases.LAYOUTS_M)):
        for variant in sorted({r["variant"] for r in rows}):
            sel = [r for r in rows if r.get("layout") in layouts and r["variant"] == variant and "alg1" in r]
            if not sel:
                continue
            p = cases.pooled([r["alg1"]["accuracy"] for r in sel])
            out.append(f"| {fam} | {variant} | 8+0 | {p['cases']} | {100*p['right']:.1f}% | {100*p['behind']:.1f}% | "
                       f"{p['found']}/{p['cabinets']} | {p['certified']} | {p['f1']:.3f} | {p['extra']} |")
            lad = [r for r in sel if "ladder" in r]
            if lad:
                p = cases.pooled([r["ladder"]["end"]["accuracy"] for r in lad])
                out.append(f"| {fam} | {variant} | 7+1 | {p['cases']} | {100*p['right']:.1f}% | {100*p['behind']:.1f}% | "
                           f"{p['found']}/{p['cabinets']} | {p['certified']} | {p['f1']:.3f} | {p['extra']} |")
    head = ["| set | variant | rung | cases | right path | behind cabinets | cabinet lines found | certified | F1 | "
            "extra lines |", "| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |"]
    return "\n".join(head+out)


def main():
    import cases
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--seeds", default="81")
    p.add_argument("--layouts", default=",".join(cases.LAYOUTS_A+cases.LAYOUTS_M))
    p.add_argument("--draws", default="0,1")
    p.add_argument("--variants", default="S")
    p.add_argument("--workers", type=int, default=4)
    p.add_argument("--probe", action="store_true")
    p.add_argument("--no-stakes", action="store_true")
    p.add_argument("--out", default=None)
    a = p.parse_args()
    seeds = tuple(map(int, a.seeds.split(",")))
    todo = [(l, s, d, v, a.probe, not a.no_stakes)
            for (l, s, d) in cases.case_set(a.layouts.split(","), seeds, tuple(map(int, a.draws.split(","))))
            for v in a.variants.split(",")]
    out = Path(a.out) if a.out else HERE/"results"/f"run_all_{a.variants.replace(',', '')}_{a.seeds.replace(',', '')}" \
                                                   f"{'_probe' if a.probe else ''}.jsonl"
    out.parent.mkdir(parents=True, exist_ok=True)
    done = set()
    if out.exists():
        for line in out.read_text(encoding="utf-8").splitlines():
            r = json.loads(line)
            if "error" not in r:
                done.add((r["layout"], r["seed"], r["draw"], r["variant"]))
    todo = [t for t in todo if t[:4] not in done]
    print(f"{len(todo)} runs -> {out}", flush=True)
    with ProcessPoolExecutor(a.workers) as pool:
        for j in as_completed([pool.submit(job, t) for t in todo]):
            r = j.result()
            with open(out, "a", encoding="utf-8") as fh:
                fh.write(json.dumps(r, default=str)+"\n")
            try:                                 # the row is written: a failed log line must not end the loop
                if "error" in r:
                    print(f"FAILED {r['case']} [{r['variant']}]: {r['error']}", flush=True)
                else:
                    import run_case
                    run_case.show(r)
            except Exception as e:
                print(f"(log line failed, the row is written: {e!r})", flush=True)
    rows = [json.loads(x) for x in out.read_text(encoding="utf-8").splitlines()]
    print(table([r for r in rows if "error" not in r]))


if __name__ == "__main__":
    main()
