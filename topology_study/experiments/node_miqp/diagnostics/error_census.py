"""What keeps the proposed method below 100%? (the user, 2026-12-07: "Investigate the current remain error in the
proposed method, what makes our method not to achieve 100%?") A census of every remaining error, offline: the method
and the rows are unchanged. Every tree of the proposed method that is not exactly right (a missing or extra line) is
scored on the data it was made from:
  main_cases run rows (x + 0): the proposed arm (mc.proposed_arm), on the case's passive hours;
  day_replay rows (x + 1): the start, on its passive hours, and each day's end, on those hours and the probing days
      rebuilt from the logged orders (probe_cert.rebuild_day, as wrong_cert_check.py rebuilds them).
Per tree X against the true tree T (both on the model's leaves):
  dH = H(X) - H(T): at most 0, the score prefers the found tree (or ties): no search and no margin recovers the truth
       on these data; above 0, the truth scores better and the method did not reach it;
  per missing true line L: its kind (cabinet line, lateral, sub-lateral, cabinet group), its meters, its cable's r
       (ohm; network(): laterals 0.03-0.05, sub-laterals 0.035-0.05, services 0.015-0.025), its own evidence
       e(L) = H(T - L) - H(T) (the data's support for L inside the true tree: below 0 the line does not pay its price,
       below m = 4.6 it cannot be decided), the found tree's gain from adding it g(L) = H(X) - H(X + L) ("crosses" when
       X + L is not laminar), and whether the decided step dropped it (the tree's `undecided`) or prune removed it;
  per extra line C: its removal cost H(X - C) - H(X) and the nearest true line (meters added, meters missing);
  the MAST deletion set (the meters to delete before X and T agree), each with its connection (single home, lateral).
Class of a tree: "data" (dH <= 0: the data prefer X), "margin" (dH > 0, and every missing true line with g(L) > 0 was
dropped by the decided step or prune), "search" (dH > 0 otherwise: a better tree, the truth, was not reached).
What makes the data prefer X: dH again on the same case and hours read by the meters without their noise (the gains
kept) and by ideal meters (no noise, no gains; the same loads, orders and AC power flow): "data: noise" when the
truth wins without the noise, "data: gains" when it wins only with ideal meters, "data: model" when the identification
model prefers X even on ideal readings (its linearised, hourly view of the AC quarter-hours). e(L) is given on ideal
readings too (evidence_ideal).
Run from topology_study (PYTHONPATH set):
    python -B experiments/node_miqp/diagnostics/error_census.py OUT WORKERS ROWS [ROWS ...]
    python -B experiments/node_miqp/diagnostics/error_census.py --summary OUT
"""
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import replace
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

M = 4.6


def name_of(r):
    return r["feeder"]["name"] if isinstance(r["feeder"], dict) else r["feeder"]


def short(name):
    return name.replace("main_edp_dev_", "").replace("main_edp_test_", "")


def true_lines(f):
    """{true line (meters): (kind, cable r ohm)} from the case's children, root lines and cabinets."""
    net, _ = f.network()
    r_of = {e["to_bus"]: e["r_ohm"] for e in net["branches"]}
    km = f.kid_meters()
    out = {}
    for j, (k, m) in enumerate(zip(f.kids, km)):
        if len(m) >= 2:
            out[tuple(m)] = ("lateral", r_of.get(100+j))
        if len(k) == 2 and k[0] >= 2:
            out[tuple(m[:k[0]])] = ("sub-lateral", r_of.get(300+j))
    for k, L in enumerate(f.root_lines()):
        out[tuple(L)] = ("cabinet line", r_of.get(200+k))
    if f.cabinets > 1:
        for c in range(f.cabinets):
            L = tuple(i for j, m in enumerate(km) if f.cabinet[j] == c for i in m)
            if len(L) >= 2:
                out.setdefault(L, ("cabinet group", r_of.get(10+c)))
    return out


def connection(f, i):
    for k, m in zip(f.kids, f.kid_meters()):
        if i in m:
            return "single home" if k == (1,) else f"lateral of {len(m)}"
    return "?"


READINGS = ("real", "no noise", "ideal")    # the meters as run; their noise off (gains kept); ideal (no noise, no gains)


def sims_of(f):
    """{reading: Simulator}: the case's meters as run, without their noise, and ideal meters (physics.Meters: gains
    0.05% V, 0.3% P and Q, 0.2% PCC; noise 0.05% V, 0.5% P and Q)."""
    import numpy as np
    from ptid.runs.node_study import Simulator
    out = {}
    for k in READINGS:
        s = Simulator(f)
        b = s.meters.base
        if k != "real":
            b.v_noise = b.pq_noise = 0.
        if k == "ideal":
            b.v_gain, b.v0_gain = np.zeros_like(b.v_gain), 0.
            b.p_gain, b.q_gain, b.pcc_gain = np.zeros_like(b.p_gain), np.zeros_like(b.q_gain), np.zeros(2)
        out[k] = s
    return out


def exact(f, X):
    from ptid.method.sets import canonical
    n = f.n
    on = lambda tree: {C for C in (tuple(sorted(i for i in D if i < n)) for D in tree) if 2 <= len(C) < n}
    return on(X) == on(canonical(f.truth()[0]))


def census(f, models, X, dropped, label):
    """One tree's errors (see the docstring), models = {reading: model}; None when the tree is exactly right."""
    from ptid.method import mast
    from ptid.method.sets import canonical, laminar
    from ptid.runs.node_probe2 import on_leaves
    from ptid.runs.node_study import score
    n, model = f.n, models["real"]
    meters = lambda tree: {tuple(sorted(i for i in C if i < n)) for C in tree} - {()}
    Tm = {C for C in canonical(f.truth()[0]) if 2 <= len(C) < n}
    X = on_leaves(canonical(tuple(C) for C in X), model)
    Xm = {C for C in meters(X) if 2 <= len(C) < n}
    missing, extra = sorted(Tm-Xm, key=len), sorted(Xm-Tm, key=len)
    if not missing and not extra:
        return None
    T = on_leaves(sorted(Tm), model)
    hX, hT = score(model, X), score(model, T)
    dH = {k: round(score(m, X)-score(m, T), 2) for k, m in models.items()}
    h0 = score(models["ideal"], T)
    kinds = true_lines(f)
    dropped = {tuple(sorted(i for i in C if i < n)) for C in dropped}
    miss = []
    for L in missing:
        rest = [C for C in T if C != L]
        e = score(model, rest)-hT
        XL = canonical([*X, L])
        g = hX-score(model, XL) if laminar(XL) else None
        kind, r = kinds.get(L, ("?", None))
        miss.append(dict(line=list(L), size=len(L), kind=kind, r_ohm=r, evidence=round(e, 2),
                         evidence_ideal=round(score(models["ideal"], rest)-h0, 2),
                         gain=None if g is None else round(g, 2), dropped=L in dropped))
    ext = []
    for C in extra:
        cost = score(model, [D for D in X if tuple(sorted(i for i in D if i < n)) != C])-hX
        near = min(Tm, key=lambda L: (len(set(L) ^ set(C)), len(L)))
        ext.append(dict(line=list(C), size=len(C), removal_cost=round(cost, 2), near=list(near),
                        added=sorted(set(C)-set(near)), missing=sorted(set(near)-set(C))))
    d, deleted, _ = mast.agreement(sorted(Xm), sorted(Tm), n)
    need = [x for x in miss if x["gain"] is not None and x["gain"] > 0]
    cls = "data" if hX-hT <= 0 else "margin" if need and all(x["dropped"] for x in need) else "search"
    if cls == "data":                           # what makes the data prefer X: noise, the gains, or the model
        cls = "data: noise" if dH["no noise"] > 0 else "data: gains" if dH["ideal"] > 0 else "data: model"
    return dict(tree=label, n=n, mast=d, deleted=[[int(i), connection(f, int(i))] for i in sorted(deleted)],
                dH=dH["real"], dH_readings=dH, cls=cls, missing=miss, extra=ext, load=model.leaves > n)


def job(path, r):
    from ptid.runs import households, main_cases as mc, probe_cert as P
    from wrong_cert_check import feeder, model_for
    name, out = name_of(r), []
    if "arms" in r:                                     # x + 0: the proposed arm on the case's passive hours
        f = feeder(r, 8)
        a = mc.proposed_arm(r["arms"])
        x = r["arms"][a]
        if not exact(f, x["tree"]):
            load = r.get("load_modelled")
            models = {k: model_for(s.history(), x["tree"], f.n, load) for k, s in sims_of(f).items()}
            dropped = [u["line"] for u in x.get("undecided", [])]+[list(C) for C in x.get("pruned", [])]
            out.append(census(f, models, x["tree"], dropped, f"{f.hours//24}+0 {a}"))
    for k, S in sorted((r.get("splits") or {}).items()):
        if not S or not S.get("days"):
            continue
        k = int(k)
        pool, layout, draw, _, seed = name.replace("main_edp_", "").split("_")
        f = mc.make_main(layout, int(seed[1:]), int(draw), pool)
        f = replace(f, hours=S.get("hours") or f.hours, pf=mc.pf_of(S))
        if all(exact(f, x["tree"]) for x in [S["start"], *S["days"]]):
            continue
        start = f.hours-24*k
        D = start//24
        kind = households.kind_of(S.get("switches"))
        sides = [(f"{D} days, start", S["start"]), *((f"{D}+{d+1} end", day) for d, day in enumerate(S["days"]))]
        datas = {}
        for rd, sim in sims_of(f).items():          # each reading: the passive hours, then the rebuilt days
            data = sim.hours(0, start)
            datas[rd] = [data]
            for d, day in enumerate(S["days"]):
                data = P.rebuild_day(f, sim, data, start+24*d, day["hourly"], kind)
                datas[rd].append(data)
        for j, (label, x) in enumerate(sides):
            if exact(f, x["tree"]):
                continue
            load = x.get("load") is not None
            models = {rd: model_for(datas[rd][j], x["tree"], f.n, load) for rd in READINGS}
            dropped = [u["line"] if isinstance(u, dict) else u for u in x.get("undecided") or []]
            out.append(census(f, models, x["tree"], dropped, label))
    return [dict(file=Path(path).name, feeder=name, **c) for c in out if c]


def summary(path):
    rows = [c for c in map(json.loads, open(path)) if "tree" in c]
    print(f"{len(rows)} trees with an error\n")
    print("| file | case | tree | MAST deleted | dH: real / no noise / ideal | class | missing true lines: kind size, "
          "r ohm, e(L) real / ideal, g(L), dropped | extra lines: size, removal cost, vs nearest true line |")
    print("| --- | --- | --- | ---: | ---: | --- | --- | --- |")
    for c in sorted(rows, key=lambda c: (c["file"], c["feeder"], c["tree"])):
        miss = "; ".join(f"{x['kind']} {x['size']}, {x['r_ohm'] or 0:.3f}, e {x['evidence']:+.1f} / "
                         f"{x['evidence_ideal']:+.1f}, g {'cross' if x['gain'] is None else format(x['gain'], '+.1f')}"
                         + (", dropped" if x["dropped"] else "") for x in c["missing"]) or "-"
        ext = "; ".join(f"{x['size']}, cost {x['removal_cost']:+.1f}, +{x['added']} -{x['missing']}"
                        for x in c["extra"]) or "-"
        dele = ", ".join(f"{i} ({k})" for i, k in c["deleted"]) or "0"
        dh = " / ".join(f"{c['dH_readings'][k]:+.1f}" for k in READINGS)
        print(f"| {c['file'].removesuffix('.jsonl')} | {short(c['feeder'])} | {c['tree']} | {dele} | {dh} | "
              f"{c['cls']} | {miss} | {ext} |")
    from collections import Counter
    classes = sorted({c["cls"] for c in rows})
    print("\nMeters to delete (MAST distance) by tree and class, per set (A: homes, M: microgrid PCCs):")
    print("| set | tree | trees with an error | " + " | ".join(classes) + " |")
    print("| --- | --- | ---: |" + " ---: |"*len(classes))
    for s in ("A", "M"):
        for t in sorted({c["tree"] for c in rows}):
            cs = [c for c in rows if c["tree"] == t and (short(c["feeder"])[0] == "M") == (s == "M")]
            if cs:
                print(f"| {s} | {t} | {len(cs)} | " + " | ".join(
                    f"{sum(c['mast'] for c in cs if c['cls'] == k)} ({sum(c['cls'] == k for c in cs)})"
                    for k in classes) + " |")
    print("\nTrees by class:", dict(Counter(c["cls"] for c in rows)))
    print("Meters to delete (MAST) by class:", {k: sum(c["mast"] for c in rows if c["cls"] == k)
                                                for k in sorted({c["cls"] for c in rows})})
    ml = [x for c in rows for x in c["missing"]]
    print(f"Missing true lines: {len(ml)}; by kind {dict(Counter(x['kind'] for x in ml))}; own evidence e(L) < 0: "
          f"{sum(x['evidence'] < 0 for x in ml)}, 0 to m: {sum(0 <= x['evidence'] < M for x in ml)}, "
          f"at least m: {sum(x['evidence'] >= M for x in ml)}; on ideal readings e(L) < 0: "
          f"{sum(x['evidence_ideal'] < 0 for x in ml)}; dropped by the decided step or prune: "
          f"{sum(x['dropped'] for x in ml)}; adding it to the found tree helps (g > 0): "
          f"{sum((x['gain'] or 0) > 0 for x in ml)}, crosses: {sum(x['gain'] is None for x in ml)}")
    el = [x for c in rows for x in c["extra"]]
    print(f"Extra lines: {len(el)}; removal cost < 0: {sum(x['removal_cost'] < 0 for x in el)}, 0 to m: "
          f"{sum(0 <= x['removal_cost'] < M for x in el)}, at least m: {sum(x['removal_cost'] >= M for x in el)}")


def main():
    if sys.argv[1] == "--summary":
        return summary(sys.argv[2])
    out, workers, files = sys.argv[1], int(sys.argv[2]), sys.argv[3:]
    done = set()
    if Path(out).exists():
        done = {(c["file"], c["feeder"]) for c in map(json.loads, open(out)) if c.get("feeder")}
    jobs = [(p, json.loads(x)) for p in files for x in open(p) if x.strip()]
    jobs = [(p, r) for p, r in jobs if (Path(p).name, name_of(r)) not in done]
    with ProcessPoolExecutor(workers) as pool, open(out, "a") as fo:
        futs = {pool.submit(job, p, r): (p, name_of(r)) for p, r in jobs}
        for fu in as_completed(futs):
            p, name = futs[fu]
            try:
                res = fu.result()
            except Exception as e:
                print(f"{Path(p).name} {short(name)}: {e!r}", flush=True)
                continue
            for c in res:
                fo.write(json.dumps(c)+"\n")
            if not res:                             # exact: a marker, so a rerun skips the case
                fo.write(json.dumps(dict(file=Path(p).name, feeder=name, done=True))+"\n")
            fo.flush()
            print(f"{Path(p).name} {short(name)}: " + (", ".join(f"{c['tree']} {c['cls']} dH {c['dH']:+.1f}"
                                                         for c in res) or "exact"), flush=True)


if __name__ == "__main__":
    main()
