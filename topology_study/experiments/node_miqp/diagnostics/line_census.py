"""Line census (phaseH/search_analysis.md, the analysis experiments; development seeds only). For every true line of
every case and delivered tree of the given rows (x + 0 rows: the proposed arm's tree; rung rows: the 5-day start and
the day-end tree, on the data each was found on), in the true tree on the same data:
  dH       H(truth without the line) - H(truth): what the line is worth to the score (> 0: the data want it);
  dP       dH minus the node's extended-BIC price (prune's rule: gamma ln(2^c - c - 2) at parents wider than 9);
  energy   the line's own signal in the true fit, |a_r r + a_x x|^2 / sigma^2 (the fitted r, x);
  unique   RSS(truth without the line) - RSS(truth), in sigma^2 units: the part no other line can take over;
  shared   1 - unique / energy: the share of the line's signal the other lines can imitate (collinearity);
and its shape: size, kind (cabinet: 10+ meters with 2+ true lines inside; terminal: none inside; middle), depth, the
parent's size and children, the whitening weight |C|(1 - (2 gamma - gamma^2)|C|/n), the line's share of its parent's
flow variance, the correlation of its flow with the rest of its parent's flow; and whether the delivered tree holds it.
One JSON line per (tree, true line).
usage: python -B line_census.py OUT ROWS... [--workers 2]"""
import argparse
import json
import math
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import replace
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))


def trees_of(path):
    """(file, row index, label) of every delivered tree in a rows file."""
    out = []
    for k, x in enumerate(open(path)):
        r = json.loads(x)
        if "arms" in r:
            out.append((path, k, "%d+0" % round(r["feeder"]["hours"]/24)))
        else:
            out += [(path, k, "start"), (path, k, "end")]
    return out


def case_model(path, k, label):
    """(feeder, model, delivered arm or day record, case name) of a delivered tree: the data it was found on (x + 0:
    the passive history; rung rows: the 5-day start's data, or the start's data with every probing day rebuilt)."""
    from ptid.runs import households, main_cases as mc, probe_cert as P
    from ptid.runs.node_study import Simulator
    from wrong_cert_check import feeder, model_for, name_of
    r = json.loads(open(path).readlines()[k])
    name = name_of(r)
    if "arms" in r:
        f = feeder(r, round(r["feeder"]["hours"]/24))
        data = Simulator(f).history()
        x = r["arms"][mc.proposed_arm(r["arms"])]
        model = model_for(data, [], f.n, r.get("load_modelled"))
    else:
        S = r["splits"]["1"]
        pool, layout, draw, _, seed = name.replace("main_edp_", "").split("_")
        f = mc.make_main(layout, int(seed[1:]), int(draw), pool)
        f = replace(f, hours=S.get("hours") or f.hours, pf=mc.pf_of(S))
        start = f.hours-24*len(S["days"])
        sim = Simulator(f)
        data = sim.hours(0, start)
        if label == "start":
            x = S["start"]
        else:
            for d, day in enumerate(S["days"]):
                data = P.rebuild_day(f, sim, data, start+24*d, day["hourly"], households.kind_of(S.get("switches")))
            x = S["days"][-1]
        model = model_for(data, [], f.n, x.get("load") is not None or None)
    return f, model, x, name


def census(path, k, label):
    import numpy as np
    from ptid.method.identify import place_load
    from ptid.method.model import Fitter
    from ptid.method.sets import basis, canonical, children, lines_of
    from ptid.runs.node_study import score
    from end_strategies import on_meters
    f, model, x, name = case_model(path, k, label)
    n, leaves = f.n, model.leaves
    kappa = model.alpha*model.N/2

    def placed(groupings):
        M = canonical(on_meters(groupings, n))
        return lines_of(place_load(model, M)[0] if leaves > n else M, leaves)

    Tm = sorted(on_meters(canonical(f.truth()[0]), n), key=len)
    X = on_meters(x["tree"], n)
    T = placed(Tm)
    hT = score(model, T)
    fit = Fitter(model, T)
    rss_T, theta = fit.rss(T)
    fam = canonical([*T, *fit.base])
    pos = {C: j for j, C in enumerate(fam)}
    meter_of = {tuple(i for i in C if i < n): C for C in T}
    Pt = model.Pt[:, :n]
    out = []
    for C in Tm:
        if not 2 <= len(C) < n:
            continue
        rest = [D for D in Tm if D != C]
        Tr = placed(rest)
        dH = score(model, Tr)-hT
        famr = canonical([*basis(n), *rest])
        parent = min((v for v in famr if set(C) < set(v)), key=len)
        c = len(children(famr, n)[parent])
        price = .5*math.log(2**c-c-2) if c > 9 else 0.
        L = meter_of.get(C)
        energy = None
        if L is not None:
            j, K = fit.index[L], fit.K
            tr, tx = theta[pos[L]], theta[len(fam)+pos[L]]
            G = fit.G
            energy = float(tr*tr*G[j, j]+2*tr*tx*G[j, j+K]+tx*tx*G[j+K, j+K])
        unique = 2*(dH+kappa)
        flow = Pt[:, list(C)].sum(1)
        par = Pt[:, list(parent)].sum(1)
        restf = par-flow
        corr = float(np.corrcoef(flow, restf)[0, 1]) if len(parent) > len(C) and restf.std() > 0 else None
        inside = sum(set(D) < set(C) for D in Tm)
        out.append(dict(
            file=Path(path).name, feeder=name, tree=label, n=n, N=model.N, kappa=round(kappa, 3), size=len(C),
            line=list(C), kind="cabinet" if len(C) >= 10 and inside >= 2 else "terminal" if inside == 0 else "middle",
            depth=sum(set(C) < set(D) for D in Tm), parent=len(parent), children=c,
            weight=round(len(C)*(1-(2*model.gamma-model.gamma**2)*len(C)/n), 2),
            flow_share=round(float(flow.var()/par.var()), 4) if par.var() > 0 else None,
            rest_corr=None if corr is None else round(corr, 4),
            r=round(float(tr), 5) if L is not None else None, x=round(float(tx), 5) if L is not None else None,
            dH=round(dH, 3), dP=round(dH-price, 3), energy=None if energy is None else round(energy, 2),
            unique=round(unique, 2), shared=None if not energy else round(1-unique/energy, 4),
            held=C in X))
    return out


def delivered_trees(rows_files):
    """{(file name, feeder, tree label): the delivered tree's lines on meters} for the rows files given."""
    from ptid.runs import main_cases as mc
    from wrong_cert_check import name_of
    from end_strategies import on_meters
    out = {}
    for path in rows_files:
        for x in open(path):
            r = json.loads(x)
            name = name_of(r)
            n = int(name.split("_n")[1].split("_")[0])
            if "arms" in r:
                out[(Path(path).name, name, "%d+0" % round(r["feeder"]["hours"]/24))] = \
                    on_meters(r["arms"][mc.proposed_arm(r["arms"])]["tree"], n)
            else:
                S = r["splits"]["1"]
                out[(Path(path).name, name, "start")] = on_meters(S["start"]["tree"], n)
                out[(Path(path).name, name, "end")] = on_meters(S["days"][-1]["tree"], n)
    return out


def summary(path, m=4.6, rows_files=()):
    """The census read (usage: line_census.py --summary OUT [ROWS...]; with the rows files, each missing line also gets
    its nearest delivered line: the fewest meters to move, |C - D| + |D - C|, so a near miss (a line held but for a
    meter or two) is told from an absent line). Each true line's worth is dH = unique / 2 - kappa with
    unique = energy (1 - shared), so a line the data do not want (dH <= 0) has either too little signal (energy <=
    2 kappa: even alone it cannot pay its price) or a signal the other lines imitate (energy > 2 kappa, unique <=
    2 kappa). Per tree kind: the missing lines by class (dP <= 0, 0 < dP < m, dP >= m) and cause; the held lines'
    classes for comparison; and by line kind."""
    import collections
    rows = [json.loads(x) for x in open(path)]
    X = delivered_trees(rows_files) if rows_files else {}

    def near(r):
        D = X.get((r["file"], r["feeder"], r["tree"]))
        return None if D is None else min(len(set(r["line"]) ^ set(L)) for L in D)
    kinds = sorted({r["tree"] for r in rows}, key=lambda t: (t not in ("start", "end"), t))
    for tk in kinds:
        R = [r for r in rows if r["tree"] == tk]
        miss = [r for r in R if not r["held"]]
        cls = lambda r: "not wanted" if r["dP"] <= 0 else "weak" if r["dP"] < m else "wanted by m"
        cause = lambda r: ("too little signal" if (r["energy"] or 0) <= 2*r["kappa"] else "imitated") \
            if r["dH"] <= 0 else "the wide-node price" if r["dP"] <= 0 else "-"
        print("%s trees: %d true lines in %d trees, %d missing (%d meters in missing lines)" % (
            tk, len(R), len({(r["file"], r["feeder"]) for r in R}), len(miss), sum(r["size"] for r in miss)))
        if X:
            d = [near(r) for r in miss]
            print("   missing lines by their nearest delivered line: 1 meter away %d, 2 meters %d, 3 or more %d, "
                  "unknown %d" % (sum(v == 1 for v in d), sum(v == 2 for v in d),
                                  sum(v is not None and v >= 3 for v in d), sum(v is None for v in d)))
        c = collections.Counter((cls(r), cause(r)) for r in miss)
        for (k, why), v in sorted(c.items()):
            print("   missing, %s%s: %d" % (k, "" if why == "-" else " (%s)" % why, v))
        held = collections.Counter(cls(r) for r in R if r["held"])
        print("   held: " + ", ".join("%s %d" % kv for kv in sorted(held.items())))
        for lk in ("terminal", "middle", "cabinet"):
            L = [r for r in R if r["kind"] == lk]
            if L:
                lm = [r for r in L if not r["held"]]
                print("   %s lines: %d, missing %d; of the missing: not wanted %d, weak %d, wanted by m %d; median "
                      "shared %.2f (held %.2f)" % (
                          lk, len(L), len(lm), sum(cls(r) == "not wanted" for r in lm), sum(cls(r) == "weak" for r in lm),
                          sum(cls(r) == "wanted by m" for r in lm),
                          sorted(r["shared"] for r in lm if r["shared"] is not None)[len(lm)//2] if lm else float("nan"),
                          sorted(r["shared"] for r in L if r["held"] and r["shared"] is not None)[
                              len([r for r in L if r["held"]])//2] if len(lm) < len(L) else float("nan")))
        for r in sorted(miss, key=lambda r: -r["dP"]):
            if cls(r) == "wanted by m":
                print("   wanted by m, missing: %s %s, %d meters (%s), dP %.1f, parent %d meters with %d children, "
                      "flow correlation with the rest of the parent %s; nearest delivered line %s meters away" % (
                          r["file"], r["feeder"].replace("main_edp_dev_", ""), r["size"], r["kind"], r["dP"],
                          r["parent"], r["children"], r["rest_corr"], near(r)))


def main():
    if sys.argv[1:2] == ["--summary"]:
        return summary(sys.argv[2], rows_files=sys.argv[3:])
    p = argparse.ArgumentParser()
    p.add_argument("out")
    p.add_argument("rows", nargs="+")
    p.add_argument("--workers", type=int, default=2)
    a = p.parse_args()
    done = set()
    if Path(a.out).exists():
        done = {(r["file"], r["feeder"], r["tree"]) for r in map(json.loads, open(a.out))}
    jobs = [j for path in a.rows for j in trees_of(path)]
    with ProcessPoolExecutor(a.workers) as pool:
        futs = {pool.submit(census, *j): j for j in jobs}
        for fut in as_completed(futs):
            try:
                rows = fut.result()
            except Exception as e:                       # one tree's failure is reported, the rest go on
                print("failed", futs[fut], repr(e), flush=True)
                continue
            if rows and (rows[0]["file"], rows[0]["feeder"], rows[0]["tree"]) in done:
                continue
            with open(a.out, "a") as fh:
                for row in rows:
                    fh.write(json.dumps(row)+"\n")
            if rows:
                miss = [(q["size"], q["dH"]) for q in rows if not q["held"]]
                print("%s %s %s: %d true lines, missing (size, dH) %s" % (
                    rows[0]["file"], rows[0]["feeder"].replace("main_edp_dev_", ""), rows[0]["tree"], len(rows), miss),
                    flush=True)


if __name__ == "__main__":
    main()
