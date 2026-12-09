"""E15: could a better question set find the missing true lines, and can the data see them at all? (2026-12-09; the
user: "Yes, run them", the two offline checks proposed after "Can we improve the probing strategy?"). No method change.

Each case's start data (the 5 passive days before the probing day) are rebuilt, and every true line missing from the
logged 5 + 0 start tree is looked at:
  where    the start's node at which the line is a union of 2 to c-1 of its children (the smallest line of the start
           holding it, or the root), so that one node MIQP could ask it; "not a union" when a start line cuts across it
           (then no single new-line question can be the true line).
  rank     check 1, the solution pool: the node MIQP at that node is solved K times, each with the unions found before
           excluded (no-good cuts, search.node_miqp's exclude; each solve exact up to its time limit), giving the K best
           unions there in order. The true line's place among them, or "> K". Today's "new at" question is rank 1.
  dH       check 2, visibility: H(start + line) - H(start) on the start data (negative: the data favour the true line;
           below -m it would be accepted), and the same on the same case with less voltage noise (v_noise 2e-4, 1e-4,
           1e-5 and 1e-7 against the case's 5e-4; the meters' gains and the loads' own noise kept). A line favoured with
           less noise but not with the case's is hidden by the voltage noise; one not favoured even without noise is a
           misfit of the model (H), which no question set and no more days fix. (H's scale grows as the noise falls, so
           only the sign and the size against m compare across levels.)
Run from topology_study:
    python -B experiments/node_miqp/diagnostics/e15_missing_lines.py OUT.jsonl WORKERS K PROBE_ROWS... --base BASE_ROWS...
"""
from concurrent.futures import ProcessPoolExecutor, as_completed
import json
import sys
import time

sys.path.insert(0, "experiments/node_miqp/diagnostics")

LEVELS = (2e-4, 1e-4, 1e-5, 1e-7)     # voltage noise levels below the case's 5e-4 (check 2)


def job(p, base, K):
    from dataclasses import replace
    from day_replay import settings_of
    from ptid.method.search import node_miqp
    from ptid.method.sets import basis, canonical, children, laminar
    from ptid.runs import main_cases as mc, probe_cert as P
    from ptid.runs.node_study import M, Simulator, model_of, score
    t0 = time.perf_counter()
    settings_of(p)
    f = mc.case_of(base["feeder"])
    start = canonical([tuple(C) for C in p["splits"]["1"]["start"]["tree"]])
    models = {}
    for key, g in (("noisy", f), *((f"{v:g}", replace(f, v_noise=v)) for v in LEVELS)):
        models[key] = model_of(Simulator(g).hours(0, g.hours-24))[0]
    model = models["noisy"]
    S0 = {tuple(sorted(C)) for C in start}
    missing = [tuple(sorted(C)) for C in f.truth()[0] if 1 < len(C) < f.n and tuple(sorted(C)) not in S0]
    nodes = children(canonical([*basis(model.leaves), *start]), model.leaves)
    h0 = {k: float(score(m, start)) for k, m in models.items()}
    pools, out = {}, []
    for T in missing:
        r = dict(size=len(T))
        hit = [(v, kids) for v, kids in nodes.items() if set(T) <= set(v) and len(T) < len(v)]
        v, kids = min(hit, key=lambda vk: len(vk[0]))
        kids = [tuple(k) for k in kids]
        union = [a for a, k in enumerate(kids) if set(k) <= set(T)]
        r["node"] = "root" if len(v) >= model.leaves else f"L{start.index(tuple(v))}"
        r["kids"] = len(kids)
        r["union"] = sorted(i for a in union for i in kids[a]) == list(T) and 2 <= len(union) <= len(kids)-1
        tree = canonical([*start, T])
        for k, m in models.items():
            r["dH_"+k] = float(score(m, tree))-h0[k] if laminar(tree) else None
        if r["union"]:
            if r["node"] not in pools:          # the K best unions at the node, best first
                found, seen = [], []
                for _ in range(K):
                    S, val, status = node_miqp(model, start, kids, P.SECONDS, exclude=seen)
                    if S is None:
                        break
                    found.append(dict(line=list(S), dH=float(score(model, canonical([*start, S])))-h0["noisy"],
                                      optimal=status == 2))
                    seen.append({a for a, k in enumerate(kids) if set(k) <= set(S)})
                pools[r["node"]] = found
            ranks = [i+1 for i, s in enumerate(pools[r["node"]]) if tuple(s["line"]) == T]
            r["rank"] = ranks[0] if ranks else None
            r["best_dH"] = pools[r["node"]][0]["dH"] if pools[r["node"]] else None
        out.append(r)
    return dict(case="_".join(p["feeder"].split("_")[3:5]), n=f.n, m=M, K=K, missing=out,
                pools={k: v for k, v in pools.items()}, seconds=time.perf_counter()-t0)


def main():
    from ptid.runs.node_study import read_rows
    args = sys.argv[1:]
    out, workers, K = args[0], int(args[1]), int(args[2])
    cut = args.index("--base")
    probes = [json.loads(line) for path in args[3:cut] for line in open(path)]
    base = {r["feeder"]["name"]: r for path in args[cut+1:] for r in read_rows(path)}
    done = set()
    try:
        done = {json.loads(line)["case"] for line in open(out)}
    except FileNotFoundError:
        pass
    todo = [p for p in probes if "_".join(p["feeder"].split("_")[3:5]) not in done and p["feeder"] in base]
    print(f"{len(todo)} cases ({len(done)} done), K {K} -> {out}", flush=True)
    with ProcessPoolExecutor(workers) as ex:
        jobs = {ex.submit(job, p, base[p["feeder"]], K): p["feeder"] for p in todo}
        for j in as_completed(jobs):
            try:
                r = j.result()
            except Exception as e:                  # noqa: BLE001 (a failed case is reported, the rest go on)
                print(f"FAILED {jobs[j]}: {e!r}", flush=True)
                continue
            with open(out, "a") as fh:
                fh.write(json.dumps(r)+"\n")
            for x in r["missing"]:
                q = lambda v: "-" if v is None else f"{v:+.2f}"
                lv = " ".join(f"{k[3:]} {q(v)}" for k, v in x.items() if k.startswith("dH_"))
                print(f"{r['case']}: {x['size']}-meter line at {x['node']} ({x['kids']} kids) union {x['union']} "
                      f"rank {x.get('rank', '-')} of {r['K']}; dH {lv} (best union {q(x.get('best_dH'))}, m {r['m']})",
                      flush=True)
            print(f"{r['case']} done, {r['seconds']/60:.0f} min", flush=True)


if __name__ == "__main__":
    main()
