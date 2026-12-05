"""Is an "add a line" question costless at x passive days? The per-line price in H units is alpha N / 2 =
(p_s ln N - 2 lam) / 2, N = T n (T hours, n meters), lam = 1.96. With every true line present (T = the truth, on the
model's leaves), each "add" candidate (probe_cert.additions: 2-4 single-meter children of one node, one flexible) is a
spurious line: its gap to the truth is the price minus what fitting the extra line buys from noise. Count those within
m = 4.6 at 3, 5 and 7 passive days, with p_s = 2 (frozen) and p_s = 1 (the measured rule's usual value before
2026-12-04). Offline; the frozen method is untouched. Run from topology_study (PYTHONPATH set):
    python -B experiments/node_miqp/diagnostics/add_price_check.py OUT     (2026-12-05: phaseB/check_add_price.jsonl)
then experiments/node_miqp/diagnostics/add_price_check.py --summary OUT."""
import json
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import replace

M = 4.6


def job(layout, draw, days, p_s):
    import os
    os.environ["PTID_P_S"] = str(p_s)
    import importlib
    from ptid.method import model as mm
    mm.P_S = p_s
    from ptid.method.sets import canonical
    from ptid.runs import main_cases as mc, node_probe, node_probe2, probe_cert as P
    from ptid.runs.node_study import Simulator, model_of, score, truth
    f = mc.make_main(layout, 81, draw, "dev")
    f = replace(f, hours=24*days)
    data = Simulator(f).hours(0, 24*days)
    model, load = model_of(data)
    T = canonical(node_probe2.on_leaves(canonical(truth(f)[0]), model))
    up = node_probe.participants(f)[0]
    H0 = score(model, T)
    price = model.alpha*model.N/2
    gaps = sorted(round(score(model, t)-H0, 2) for t in P.additions(model, T, up).values())
    return dict(case=f"{layout}_{draw}", n=f.n, days=days, p_s=p_s, price=round(price, 2), candidates=len(gaps),
                within=sum(g < M for g in gaps), at_price=sum(abs(g-price) < 1e-3 for g in gaps), lowest=gaps[:5])


def summary(path):
    from collections import defaultdict
    rows = [json.loads(x) for x in open(path) if "failed" not in x]
    g = defaultdict(list)
    for r in rows:
        g[(r["p_s"], r["days"], "M" if r["case"].startswith("M") else "A")].append(r)
    for (p_s, days, s), R in sorted(g.items()):
        cand, w = sum(r["candidates"] for r in R), sum(r["within"] for r in R)
        print(f"p_s {p_s}, {days} days, set {s}: {len(R)} cases, price {min(r['price'] for r in R):.2f}-"
              f"{max(r['price'] for r in R):.2f}, add candidates {cand}, within m {w} ({100*w/cand:.0f}%), per case "
              f"{min(r['within'] for r in R)}-{max(r['within'] for r in R)}")


if __name__ == "__main__" and sys.argv[1] == "--summary":
    summary(sys.argv[2])
elif __name__ == "__main__":
    layouts = ["N0", "A1", "A2s2", "A2p", "M0", "M1", "M2s", "M2p"]
    todo = [(l, d, x, p) for l in layouts for d in (0, 1) for x in (3, 5, 7) for p in (2, 1)]
    with ProcessPoolExecutor(10) as pool, open(sys.argv[1], "w") as out:
        jobs = {pool.submit(job, *t): t for t in todo}
        for j in as_completed(jobs):
            try:
                r = j.result()
            except Exception as e:
                r = dict(job=jobs[j], failed=f"{type(e).__name__}: {e}")
            out.write(json.dumps(r)+"\n"); out.flush()
            print(r, flush=True)
