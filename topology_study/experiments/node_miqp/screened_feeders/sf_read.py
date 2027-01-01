"""Reading of the screened real feeders (PLAN_SF.md, sections 3, 5 to 7). Written before any result of these runs.

  measure PIPE OUT.json [GROUP ...]   every finished tree of the groups measured (needs the case code; no search). Jobs without done.json are listed as missing
  show OUT.json [FILE.md]             the registered tables and pairs; the feeder is the unit

Measures. MAST accuracy: customers kept by the largest common tree. Complete path: customers whose whole path of shared lines is right; behind: the same for the
customers behind junction lines. A line is exact when its customers are. "There": a found line shares at least half of the joint customers with it.
Files, certificates and solver problems are read by stored.py, the same way for every table of this folder."""

import collections
import json
import random
import sys
from pathlib import Path

import stored

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from validation.tolerances import CAP_KW  # noqa: E402

ORDER, PROBE = ("F83", "F101", "F100", "F397", "F34", "F95", "F36"), ("F101", "F34", "F397", "F95")
GROUPS = ("SFM1", "SFP20", "SFM2", "SFM2b", "SFH6", "SFML", "SFP8", "SFX20", "SFX8")
mean = lambda v: sum(v)/len(v) if len(v) else float("nan")


# ------------------------------------------------------------------ measuring
def tree_of(f, tree):
    from ptid.method.mast import metrics
    from ptid.method.sets import canonical
    from ptid.runs import main_cases as mc
    from rf5_case import pair
    n, truth = f.n, canonical(f.truth()[0])
    tree = canonical(tuple(t) for t in tree if 2 <= len(t) < n)
    T0, got = [set(t) for t in truth], set(tree)
    junction = [any(s < t for s in T0) for t in T0]
    behind = sorted({i for t, j in zip(truth, junction) if j for i in t})
    hit, near = [t in got for t in truth], [g is not None for g in pair(truth, tree)[0]]
    right, rb = mc.right_paths(tree, f)[0], mc.right_paths(tree, f, behind)
    count = lambda V, j: sum(v for v, k in zip(V, junction) if k == j)
    return dict(n=n, kept=metrics(tree, truth, n)["mast_size"], right=int(right), rb=int(rb[0]), nb=int(rb[1]), true=len(truth), lines=len(tree), found=sum(hit), false=len(tree)-sum(hit),
                there=sum(near), exact=got == set(truth), junction=[count(hit, True), count(near, True), sum(junction)], end=[count(hit, False), count(near, False), len(truth)-sum(junction)],
                missing=[list(t) for t, h in zip(truth, hit) if not h], wrong_lines=[list(t) for t in tree if t not in set(truth)], tree=[list(t) for t in tree])


def economics(day, cap):
    """The day's orders. cap: the hour's cap (kW), computed again with the method's own function. At the cap: within 1 W of it, as in every other table (until 2026-12-31: 99.9% of it, which counted more hours)."""
    H = day["hourly"]
    with_order = [h for h in H if h.get("order")]
    D = [h["delivery"] for h in H if h.get("delivery")]
    total = lambda q: sum(d.get(q) or 0. for d in D)
    kw = [sum(map(abs, h["order"].values())) for h in with_order]
    opened = [set(h["open"]) for h in H]
    offered = [[max(d["offered_up"].values(), default=0.), max(d["offered_down"].values(), default=0.)] if "offered_up" in d else None for d in D]
    return dict(committed=day["cost"], settled=day["settled"], hours=len(with_order), orders=sum(len(h["order"]) for h in with_order), participants=len({i for h in with_order for i in h["order"]}),
                kwh_accepted=total("kwh_accepted"), kwh_delivered=total("kwh_delivered"), kwh_short=total("kwh_short"), kwh_reverse=total("kwh_reverse"), cap=cap,
                share=[round(k/cap, 4) for k in kw], at_cap=sum(k >= cap-CAP_KW for k in kw), at_twelve=sum(len(h["order"]) >= 12 for h in with_order),
                limits=dict(sum((collections.Counter(d.get("at_limit") or {}) for d in D), collections.Counter())), offered_max=offered,
                offered_kw=[[sum(d["offered_up"].values()), sum(d["offered_down"].values())] if "offered_up" in d else None for d in D], hourly_cost=[h["cost"] or 0. for h in H],
                hourly_kw=[[sum(v for v in (h.get("order") or {}).values() if v > 0), -sum(v for v in (h.get("order") or {}).values() if v < 0)] for h in H],
                soc=[sum(d["soc"].values()) if "soc" in d else None for d in D], opened=len(set().union(*opened)), closed=len(set().union(*(set(h["closed"]) for h in H))), left=len(opened[-1]),
                leaders=sum(bool(h["asked"]) for h in H), status=dict(collections.Counter((h.get("solver") or {}).get("status", "none") for h in H)), violations=[sum(d["violations"][i] for d in D if d.get("violations")) for i in range(3)])


def records(job, G, days):
    """The records of one finished job of the group G. days: the groups that may hold the probing days of a start."""
    import sf_job as J
    from ptid.runs import probe_cert as P, screened_case as SC
    from ptid.runs.node_study import BASE_KW, Simulator
    what = job["cmd"][3]
    if what == "run":
        x, k, d, arm = J.split(job["cmd"][5])
        f, r = J.make(x, k, d), G.json(job["id"], "row.json")
        a = r["arms"][dict(PROP="WGT", SB="SB")[arm]]
        base = dict(layout=x, feeder=x.split("S")[0], kind=x[len(x.split("S")[0]):], case=k, point=f"{d}+0")
        out = [dict(base, method=arm, **tree_of(f, a["tree"]), hours=r["wall"]/3600, H=r["H"]["found"]-r["H"]["true"], shortened=sum(r["budget"]["shortened"].values()),
                    **stored.passive_certificates(f, a, r["false_cabinets"]), **stored.solver(a["solve_log"]))]
        if arm == "SB":
            out += [dict(base, method=b.upper(), **tree_of(f, T)) for b, T in (r.get("tuned_builders") or {}).items()]
            B = [dict(base, builder=b, method="best builder", **tree_of(f, T)) for b, T in r["builder_trees"].items()]
            out.append(max(B, key=lambda q: (q["kept"], q["found"])))
        return out
    _, _, _, x, k, _, _ = job["cmd"][5].split("_")
    f, k = SC.make(x, 81, int(k)), int(k)
    base = dict(layout=x, feeder=x[:-2], kind="SM", case=k)
    if what == "start":
        s = G.row(job["id"], "start.jsonl")["splits"]["1"]
        c = s["start"]
        return [dict(base, point="5+0", method="PROP", **tree_of(f, c["tree"]), hours=s["seconds"]/3600, **stored.solver(c["solve_log"]),
                     **stored.start_certificates(f, c, [(g, f"{q}_{x}_{k}") for g in days for q in ("noord", "proposed")]))]
    r = G.row(job["id"], "day.jsonl")
    e, day = G.json(job["id"], "end.json")[r["feeder"]], r["splits"]["1"]["days"][0]
    q = dict(base, point="5+1", method=dict(noord="NOORD", proposed="PROP")[job["cmd"][7]], **tree_of(f, e["trees"]["D"]), hours=e["seconds"]/3600,
             path=e["why"]["D"]["path"], kept_TN=tree_of(f, e["trees"]["N:every"])["kept"], kept_TL=tree_of(f, e["trees"]["L:every"])["kept"],
             **stored.day_certificates(f, e, day), **stored.solver(e["solve_log"]))
    if q["method"] == "PROP":
        from dataclasses import replace
        g = replace(f, hours=120)
        q["economics"] = economics(day, P.order_cap(Simulator(g).history(), g)*BASE_KW)
    return [q]


def measure(pipe, out, *groups):
    import sf_tool
    sf_tool.install()
    R, gone, bad, G = [], [], [], {g: stored.Group(pipe, g) for g in {*(groups or GROUPS), "SFM1", "SFM2", "SFM2b"}}
    for g in groups or GROUPS:
        p = Path(pipe)/"plan"/f"{g}.json"
        bad += G[g].problems()
        for j in json.loads(p.read_text())["jobs"] if p.exists() else ():
            if G[g].done(j["id"]):
                R += [dict(q, group=g, job=j["id"]) for q in records(j, G[g], [G[q] for q in ("SFM1", "SFM2", "SFM2b")])]
            else:
                gone.append(f"{g}/{j['id']}")
    assert not bad, bad[:5]
    Path(out).write_text(json.dumps(dict(records=R, missing=gone)))
    print(len(R), "records;", len(gone), "jobs not finished", *gone[:10])


# ------------------------------------------------------------------ tables
acc = lambda q: 100*q["kept"]/q["n"]
MEASURES = (("MAST %", acc), ("complete paths %", lambda q: 100*q["right"]/q["n"]), ("behind junctions %", lambda q: 100*q["rb"]/max(q["nb"], 1)), ("F1 %", lambda q: 200*q["found"]/(q["true"]+q["lines"])),
            ("precision %", lambda q: 100*q["found"]/max(q["lines"], 1)), ("recall %", lambda q: 100*q["found"]/q["true"]), ("missing lines", lambda q: q["true"]-q["found"]), ("false lines", lambda q: q["false"]))


def boot(V, inner, n=20000):
    """V: a list of values for each feeder. Mean of the feeder means and its interval; inner: scenarios drawn within the feeder too."""
    g, M = random.Random(20261226), [mean(v) for v in V]
    s = sorted(mean([mean([g.choice(v) for _ in v]) if inner else mean(v) for v in (g.choice(V) for _ in V)]) for _ in range(n))
    return mean(M), s[int(.025*n)], s[int(.975*n)-1], M


def pairs(name, X, Y, feeders, inner, half=False):
    """X, Y: {(feeder, case): record}; half: Y holds physical draws only (the household cases), which the case k shares as k % 2."""
    of = lambda x, k: (x, k % 2 if half else k)
    D = {x: [acc(q)-acc(Y[of(*c)]) for c, q in sorted(X.items()) if c[0] == x and of(*c) in Y] for x in feeders}
    D = {x: v for x, v in D.items() if v}
    if not D:
        return f"| {name} | not run | | | |", None
    d, lo, hi, M = boot(list(D.values()), inner)
    every = [v for w in D.values() for v in w]
    sign = sum(m*d >= -1e-9 for m in M)
    shown = "part" if len(M) < len(feeders) else "yes" if (lo > 0 or hi < 0) and sign >= .75*len(M) else "no"
    w = [sum(v > 1e-9 for v in every), sum(v < -1e-9 for v in every)]
    return (f"| {name} | {d:+.1f} [{lo:+.1f}, {hi:+.1f}] | {w[0]} / {w[1]} / {len(every)-sum(w)} | "+", ".join(f"{x} {mean(v):+.1f}" for x, v in D.items())+f" | {shown} |"), d


def show(path, out=None):
    Z = json.load(open(path))
    R = [q for q in Z["records"]]
    at = lambda kind, point, method: {(q["feeder"], q["case"]): q for q in R if (q["kind"], q["point"], q["method"]) == (kind, point, method)}
    L = ["# SF: accuracy", "", "Written by `sf_read.py show`. Means over a feeder's draws or scenarios first, then over the feeders. MAST accuracy comes first.", ""]
    done = {q["job"] for q in R}
    again, gone = [m for m in Z["missing"] if m.split("/")[1] in done], [m for m in Z["missing"] if m.split("/")[1] not in done]
    if again:
        L += [f"{len(again)} days ran in another group, because two of them failed in the first one ({', '.join(again)}); see the report.", ""]
    if gone:
        L += [f"**Not finished: {len(gone)} jobs** ({', '.join(gone[:12])}{' ...' if len(gone) > 12 else ''}).", ""]

    def by_feeder(title, rows, feeders):
        L.extend([f"## {title}", "", "| | "+" | ".join(feeders)+" | mean |", "|---|"+"---:|"*(len(feeders)+1)])
        for name, X in rows:
            V = [[acc(q) for (x, _), q in X.items() if x == y] for y in feeders]
            if any(V):
                L.append(f"| {name} | "+" | ".join(f"{mean(v):.1f}" if v else "-" for v in V)+f" | {mean([mean(v) for v in V if v]):.1f}{'' if all(V) else ' (part)'} |")
        L.append("")

    def all_measures(rows, feeders):
        L.extend(["| | "+" | ".join(n for n, _ in MEASURES)+" | exact trees | certified junction lines: correct / wrong (full check) | hours a run | tree searches stopped / all, largest gap | other problems stopped / all |", "|---|"+"---:|"*len(MEASURES)+"---|---|---:|---|---|"])
        for name, X in rows:
            V = [[q for (x, _), q in X.items() if x == y] for y in feeders]
            V = [v for v in V if v]
            if V:
                Q = [q for v in V for q in v]
                known = "solves" in Q[0]
                L.append(f"| {name} | "+" | ".join(f"{mean([mean([g(q) for q in v]) for v in V]):.1f}" for _, g in MEASURES)+f" | {sum(q['exact'] for q in Q)} of {len(Q)} | "
                         + (f"{stored.certificate_sum(Q)} | {mean([q['hours'] for q in Q]):.2f} | {sum(q['stopped'] for q in Q)} / {sum(q['solves'] for q in Q)}, {max(q['gap'] for q in Q):.1f} | {stored.add_other(Q)} |" if known else "- | - | - | - |"))
        L.append("")

    head = ["| MAST accuracy, points | mean [95% interval] | cases better / worse / equal | feeders | shown |", "|---|---|---|---|---|"]
    P2 = [(f"{m}, x {s}, {d} days", at(k, f"{d}+0", m)) for k, s in (("S", 1), ("S3", 3)) for d in (8, 20) for m in ("PROP", "SB", "RNJ", "RG", "best builder")]
    by_feeder("Passive days without resources: MAST accuracy, %", P2, ORDER)
    all_measures(P2, ORDER)
    L += head
    p = {}
    for name, a, b in (("PROP x 1, 20 less 8 days", ("S", "20+0", "PROP"), ("S", "8+0", "PROP")), ("PROP less SB, x 1, 20 days", ("S", "20+0", "PROP"), ("S", "20+0", "SB")),
                       ("PROP less SB, x 1, 8 days", ("S", "8+0", "PROP"), ("S", "8+0", "SB")), ("PROP, x 3 less x 1, 20 days", ("S3", "20+0", "PROP"), ("S", "20+0", "PROP")),
                       ("PROP, x 3 less x 1, 8 days", ("S3", "8+0", "PROP"), ("S", "8+0", "PROP")), ("PROP less SB, x 3, 20 days", ("S3", "20+0", "PROP"), ("S3", "20+0", "SB"))):
        line, p[name] = pairs(name, at(*a), at(*b), ORDER, False)
        L.append(line)
    P3 = [("PROP 5 + 0", at("SM", "5+0", "PROP")), ("PROP 6 + 0", at("SM", "6+0", "PROP")), ("NOORD 5 + 1", at("SM", "5+1", "NOORD")), ("**PROP 5 + 1**", at("SM", "5+1", "PROP")), ("PROP 8 + 0", at("SM", "8+0", "PROP")),
          ("PROP 20 + 0", at("SM", "20+0", "PROP")), ("SB 6 + 0", at("SM", "6+0", "SB")), ("household, PROP 6 + 0", at("S", "6+0", "PROP")), ("household, SB 6 + 0", at("S", "6+0", "SB"))]
    L.append("")
    by_feeder("With M-Adaptive resources, load x 1: MAST accuracy, %", P3, PROBE)
    all_measures(P3, PROBE)
    X = dict(P3)
    L += head
    for name, a, b, half in (("framework: PROP 5 + 1 less PROP 6 + 0", "**PROP 5 + 1**", "PROP 6 + 0", False), ("procurement: PROP 5 + 1 less NOORD 5 + 1", "**PROP 5 + 1**", "NOORD 5 + 1", False),
                             ("microgrids: M less household, PROP 6 + 0", "PROP 6 + 0", "household, PROP 6 + 0", True), ("one probing day: PROP 5 + 1 less PROP 5 + 0", "**PROP 5 + 1**", "PROP 5 + 0", False),
                             ("time saved: PROP 5 + 1 less PROP 8 + 0", "**PROP 5 + 1**", "PROP 8 + 0", False), ("time saved: PROP 5 + 1 less PROP 20 + 0", "**PROP 5 + 1**", "PROP 20 + 0", False),
                             ("PROP 6 + 0 less SB 6 + 0", "PROP 6 + 0", "SB 6 + 0", False)):
        line, p[name] = pairs(name, X[a], X[b], PROBE, True, half)
        L.append(line)
    E = [q for q in X["**PROP 5 + 1**"].values()]
    if E:
        L += ["", "Customers kept by scenario (0, 1: resource configuration 0 with physical draws 0, 1; 2, 3: configuration 1):", "",
              "| feeder | scenario | customers | PROP 5 + 0 | 6 + 0 | NOORD | PROP 5 + 1 | 8 + 0 | 20 + 0 | day end kept |", "|---|---:|---:|---:|---:|---:|---:|---:|---:|---|"]
        for c, q in sorted(X["**PROP 5 + 1**"].items(), key=lambda z: (PROBE.index(z[0][0]), z[0][1])):
            g = lambda n: str(X[n][c]["kept"]) if c in X[n] else "-"
            L.append(f"| {c[0]} | {c[1]} | {q['n']} | {g('PROP 5 + 0')} | {g('PROP 6 + 0')} | {g('NOORD 5 + 1')} | {q['kept']} | {g('PROP 8 + 0')} | {g('PROP 20 + 0')} | {q['path']} |")
        L += ["", "## The probing day (PROP 5 + 1)", "",
              "| feeder | scenario | cap kW | hours with orders | orders | participants | kWh accepted / delivered / short | CNY committed / settled | share of the cap, mean | hours at the cap | battery limits bind | questions opened / closed / left | leaders |",
              "|---|---:|---:|---:|---:|---:|---|---|---:|---:|---:|---|---:|"]
        for q in sorted(E, key=lambda q: (PROBE.index(q["feeder"]), q["case"])):
            e = q["economics"]
            L.append(f"| {q['feeder']} | {q['case']} | {e['cap']:.1f} | {e['hours']} | {e['orders']} | {e['participants']} | {e['kwh_accepted']:.0f} / {e['kwh_delivered']:.0f} / {e['kwh_short']:.1f} | {e['committed']:.0f} / {e['settled']:.0f} "
                     f"| {100*mean(e['share']):.0f}% | {e['at_cap']} | {sum(e['limits'].values())} | {e['opened']} / {e['closed']} / {e['left']} | {e['leaders']} |")
    text = "\n".join(L)+"\n"
    if out:
        Path(out).write_text(text, encoding="utf-8", newline="\n")
    print(text)


if __name__ == "__main__":
    a = sys.argv[1:]
    dict(measure=measure, show=show)[a[0]](*a[1:])
