"""P4: why lines are missed on the screened feeders (PLAN_SF.md, section 8). Written before any result of the runs. No search and no MIQP.

  causes PIPE OUT.json [GROUP ...]    RF3's cause of every wrong line of PROP's passive runs (real_feeders/rf3_events.py, same rules)
  lines PIPE OUT.json                 every true line that PROP misses at 5 + 0 on the M cases: the six questions, and dH = H(wrong) - H(true) of a fixed
                                      pair of trees after 5 days, 6 days, 5 + 1 and 20 days, each refitted
  ends PIPE OUT.json                  both searches of every day end (DUAL: N starts anew, L from the day's leading tree): H less H(true) on the day's own readings
  show CAUSES.json[,...] LINES.json FILE.md [ENDS.json]
  evidence OUT.json I/N               every passive case: dH of every true line (the true tree without it), no run needed
  evidence-show FILE.md OUT.json ...

The pair of trees of a line: the true tree, and the true tree with the one error that PROP's 5 + 0 tree makes there (the lines that belong together,
rf3_events.events). dH > 0: the data prefer the truth. dH = residual part + beta (false - missing lines). The width price is not part of H: it is what the
Re-selection asks of the true line when it is new, from the number of branches at its node. True trees and error-free readings are offline references only."""

import collections
import json
import sys
from dataclasses import replace
from pathlib import Path

import stored

PROBE = ("F101", "F34", "F397", "F95")
lines = lambda X: sorted((tuple(sorted(t)) for t in X), key=lambda c: (len(c), c))


def adapt():
    """rf_model's and rf3_events' tools on the screened cases: their case, their meters."""
    import rf_cases as C
    import rf_model as M
    import sf_job as J
    from ptid.method.model import Fitter
    from ptid.method.sets import canonical
    from ptid.runs.node_study import Simulator
    if getattr(C, "_screened", False):
        return

    def meter_noise(S, *, random=1., fixed=True, stream=None):
        """rf_cases.meter_noise; another stream replaces the noise stream of the meters the customers have (KeptMeters.f), not the case's."""
        import numpy as np
        b = S.meters.base
        b.v_noise, b.pq_noise = b.v_noise*random, b.pq_noise*random
        if not fixed:
            for a in ("v_gain", "v0_gain", "p_gain", "q_gain", "pcc_gain"):
                setattr(b, a, 0.*np.asarray(getattr(b, a)))
        if stream is not None:
            S.meters.f = replace(S.meters.f, seed=stream)
        return S

    def of_row(row):
        x, k, d, _ = row["key"].split("|")
        f = J.make(x, int(k), int(d))
        data = Simulator(f).history()
        tree, truth = canonical(tuple(c) for c in row["arms"]["WGT"]["tree"]), canonical(f.truth()[0])
        m = M.model(data, M.stored_sigma2(M._unit(data), tree, row["H"]["found"]))
        assert abs(Fitter(m, truth).crit(truth)*m.N/2-row["H"]["true"]) < 1e-3 and abs(m.beta-row["penalty"]["beta"]) < 1e-9, "not the run's data"
        return f, data, m
    C.meter_noise, M.of_row, C._screened = meter_noise, of_row, True


def evidence(out, part="0/1"):
    """What the readings hold for every true line, whatever a search finds: dH = H(true tree without the line) - H(true tree), on the case's own readings."""
    adapt()
    import rf_model as M
    import sf_job as J
    from ptid.method.model import Fitter
    from ptid.method.sets import canonical
    from ptid.runs.node_study import Simulator
    i, n = map(int, part.split("/"))
    res = []
    for x, k, d in sorted({c[:3] for Q in J.cases().values() for c in Q}, key=lambda c: (c[2], c))[i::n]:
        f = J.make(x, k, d)
        m, truth = M.model(Simulator(f).history()), canonical(f.truth()[0])
        fit = Fitter(m, truth)
        base = fit.rss(truth)[0]
        res.append(dict(case=f"{x}|{k}|{d}", n=f.n, beta=m.beta, lines=[dict(customers=len(t), junction=any(set(s) < set(t) for s in truth), dH=(fit.rss([s for s in truth if s != t])[0]-base)/2-m.beta) for t in truth]))
        Path(out).write_text(json.dumps(res))
        print(res[-1]["case"], " ".join(f"{q['customers']}:{q['dH']:+.1f}" for q in res[-1]["lines"]), flush=True)


def evidence_show(out, *files):
    R = {r["case"]: r for f in files for r in json.load(open(f))}
    G = collections.defaultdict(list)
    for c, r in R.items():
        x, k, d = c.split("|")
        G[x.split("S")[0], x[len(x.split("S")[0]):], int(d)].append(r)
    L = ["# SF: the evidence for every true line, before any run", "", "Written by `sf_lines.py evidence-show`. No search: dH = H(true tree without the line) - H(true tree) on the case's own readings. dH <= 0: the score prefers the tree",
         "without the line, so PROP is not expected to keep it. Means over a feeder's draws or scenarios; a line can still be found in another form, or lost when dH > 0.", "",
         "| feeder | true lines | "+" | ".join(f"{n}, {d} days" for n, _, d in KINDS)+" |", "|---|---:|"+"---|"*len(KINDS)]
    share = lambda Q: (sum(q["dH"] > 0 for r in Q for q in r["lines"])/len(Q), len(Q[0]["lines"]))
    total = collections.defaultdict(list)
    for x in ("F83", "F101", "F100", "F397", "F34", "F95", "F36"):
        cells = []
        for n, kind, d in KINDS:
            Q = G.get((x, kind, d))
            if Q:
                a, b = share(Q)
                total[n, d].append((a, b))
            cells.append(f"{a:.1f}" if Q else "-")
        L.append(f"| {x} | {share(next(iter(v for g, v in G.items() if g[0] == x)))[1]} | "+" | ".join(cells)+" |")
    L.append("| share of the lines | | "+" | ".join(f"{100*sum(a for a, _ in total[n, d])/sum(b for _, b in total[n, d]):.0f}% ({len(total[n, d])} feeders)" if total[n, d] else "-" for n, _, d in KINDS)+" |")
    Path(out).write_text("\n".join(L)+"\n", encoding="utf-8", newline="\n")
    print("\n".join(L))


KINDS = (("x 1", "S", 8), ("x 1", "S", 20), ("x 3", "S3", 8), ("x 3", "S3", 20), ("x 1, M-Adaptive", "SM", 8), ("x 1, M-Adaptive", "SM", 20))


def jobs_of(pipe, groups):
    """Every finished job and its folder, after all its files have met their checksums."""
    for g in groups:
        p, G = Path(pipe)/"plan"/f"{g}.json", stored.Group(pipe, g)
        for j in json.loads(p.read_text())["jobs"] if p.exists() else ():
            if G.done(j["id"]):
                assert not G.problems([j["id"]]), G.problems([j["id"]])[:5]
                yield j, G.dir/"jobs"/j["id"]


def causes(pipe, out, *groups):
    adapt()
    import rf3_events as V
    res = []
    for j, D in jobs_of(pipe, groups or ("SFP20", "SFP8", "SFX20", "SFX8", "SFML")):
        if j["cmd"][3] == "run" and j["cmd"][5].endswith("|PROP"):
            q = V.diagnose(json.loads((D/"row.json").read_text()))
            res.append(q)
            print(q["key"], f"kept {q['kept']}/{q['n']}", "; ".join(f"{e['shape']} {e['cause']} (S {e['S']:.1f}, seen {e['seen']:+.1f})" for e in q["events"]), flush=True)
            Path(out).write_text(json.dumps(res))


def seen(arm, T, builders=None):
    """Where a run met the line T: votes of the builders, generated in a pass, brought by an exchange, refused by the Re-selection's price."""
    T, P = tuple(T), arm["passes"]
    L = [p["log"] for p in P]
    price = [dict(width=x["charged_h"], branches=x["c_gen"], gain=x["raw_h"], kept=T in lines(l["priced"].get("selection_new") or [])) for l in L for x in (l.get("priced") or {}).get("lines", []) if tuple(sorted(x["line"])) == T]
    return dict(votes=None if builders is None else sum(T in lines(t) for t in builders.values()), generated=sum(T in lines(l["added"]) for l in L), exchanged=sum(tuple(sorted(s["new"])) == T for l in L for s in l["swaps"]), priced=price)


def one(x, k, D):
    """Every missed true line of one M case."""
    import numpy as np
    import probed_baselines as PB
    import rf3_events as V
    import rf_cases as C
    import rf_model as M
    from ptid.method import identify as I
    from ptid.method.model import Fitter
    from ptid.method.search import node_price
    from ptid.method.sets import canonical
    from ptid.runs import probe_cert as P, screened_case as SC
    from ptid.runs.node_study import BASE_KW, Simulator
    f = SC.make(x+"SM", 81, k)
    first = lambda p: json.loads(open(p, encoding="utf-8").readline())
    start = first(D["start"]/"start.jsonl")["splits"]["1"]["start"]
    truth, at5 = canonical(f.truth()[0]), canonical(tuple(t) for t in start["tree"])
    ev = [e for e in V.events(truth, at5) if e[0]]
    data = {"5 days": Simulator(replace(f, hours=120)).history(), "6 days": Simulator(replace(f, hours=144)).history(), "20 days": Simulator(replace(f, hours=480)).history()}
    day = {}
    for kind, name in (("noord", "NOORD 5 + 1"), ("proposed", "PROP 5 + 1")):
        if kind in D:
            row = first(D[kind]/"day.jsonl")
            day[kind] = row["splits"]["1"]
            data[name] = PB.probed_data(replace(f, hours=144), day[kind])
    trees = {"6 days": D.get("PROP6"), "20 days": D.get("PROP20")}
    arms = {n: json.loads((p/"row.json").read_text()) for n, p in trees.items() if p}
    end = {n: json.loads((D[kind]/"end.json").read_text())[f.name] for kind, n in (("noord", "NOORD 5 + 1"), ("proposed", "PROP 5 + 1")) if kind in D}
    found = {n: lines(r["arms"]["WGT"]["tree"]) for n, r in arms.items()}
    found.update({n: lines(e["trees"]["D"]) for n, e in end.items()})
    model = {n: M.model(d) for n, d in data.items()}
    every = canonical([*truth, *at5])
    fit = {n: Fitter(m, every) for n, m in model.items()}
    clean = {}
    for n in ("5 days", "6 days", "20 days"):
        g = replace(f, hours=len(data[n]["P"]))
        clean[n] = Fitter(M.on(model[n], C.meter_noise(Simulator(g), random=0., fixed=False).history()), every)
    if "PROP 5 + 1" in data:
        keep = Simulator.__init__

        def quiet(self, *a, **kw):
            keep(self, *a, **kw)
            C.meter_noise(self, random=0., fixed=False)
        Simulator.__init__ = quiet
        try:
            clean["PROP 5 + 1"] = Fitter(M.on(model["PROP 5 + 1"], PB.probed_data(replace(f, hours=144), day["proposed"])), every)
        finally:
            Simulator.__init__ = keep
    H = day["proposed"]["days"][0]["hourly"] if "proposed" in day else []
    is_mg, out = f.mg()[0], []
    for miss, false in ev:
        W = V.swapped(truth, miss, false)
        lead = {n: (F.rss(W)[0]-F.rss(truth)[0])/2 for n, F in fit.items()}
        price = {n: m.beta*(len(false)-len(miss)) for n, m in model.items()}
        true = {n: (F.rss(W)[0]-F.rss(truth)[0])/2 for n, F in clean.items()}
        for T in miss:
            rest = [t for t in truth if t != T]
            base = [t for t in W if not V.crosses(t, T) and t != T]
            w = I.parent_width(model["5 days"], base, T)
            near = max(false, key=lambda b: V.like(T, b), default=())
            ask = lambda c: "add "+" ".join(map(str, c))
            asked = [h for h in H if ask(T) in h["open"]]
            part = lambda q: q.startswith("add ") and set(map(int, q.split()[1:])) < set(T)          # a question adds 2 to 4 customers: a longer line can only be asked in part
            off = sorted(set(T) ^ set(near)) if near else []
            meter = lambda i, q: q.split()[-1] == str(i) and " meter " in q
            offq = [h for h in H if any(meter(i, q) for q in h["open"] for i in off)]
            ordered = collections.Counter(int(i) for h in H for i in (h.get("order") or {}))
            q = dict(feeder=x, case=k, line=list(T), customers=len(T), like=list(near), junction=any(set(s) < set(T) for s in truth), missing=len(miss), false=len(false), branches=w,
                     width={n: node_price(m, w, .5)*m.N/2 if w >= 3 else 0. for n, m in model.items()}, residual=lead, price=price, clean=true, alone={n: (F.rss(rest)[0]-F.rss(truth)[0])/2-model[n].beta for n, F in fit.items()},
                     found={n: T in t for n, t in found.items()}, asked=len(asked), asked_ordered=sum(bool(h.get("order")) for h in asked), off_asked=len(offq),
                     parts=len({c for h in H for c in h["open"] if part(c)}), parts_hours=sum(any(map(part, h["open"])) for h in H), parts_closed=len({c for h in H for c in h["closed"] if part(c)}),
                     new_at=sum(any(c.startswith("new at") for c in h["open"]) for h in H),
                     closed=[h["hour"] for h in H if any(ask(T) == c for c in h["closed"])], microgrids=[int(is_mg[list(T)].sum()), int(is_mg.sum())], differing=[len(off), int(is_mg[off].sum()) if off else 0],
                     orders_inside=sum(v for i, v in ordered.items() if i in set(T)), orders=sum(ordered.values()))
            q["search"] = {n: seen(r["arms"]["WGT"], T, r["builder_trees"]) for n, r in arms.items()}
            q["search"].update({n: {s: seen(e["runs"][s], T) for s in ("N:every", "L:every")} for n, e in end.items()})
            stop = {**{n: stored.solver(r["arms"]["WGT"]["solve_log"]) for n, r in arms.items()}, **{n: stored.solver(e["solve_log"]) for n, e in end.items()}}
            q["stopped"] = {n: [s["stopped"], s["solves"], s["gap"]] for n, s in stop.items()}
            out.append(q)
    cap = P.order_cap(data["5 days"], replace(f, hours=120))*BASE_KW
    return dict(feeder=x, case=k, cap=cap, missed=out, true=len(truth))


def all_lines(pipe, out):
    adapt()
    import sf_tool
    sf_tool.install()
    at = collections.defaultdict(dict)
    for j, D in jobs_of(pipe, ("SFM1", "SFM2", "SFM2b", "SFML")):
        what = j["cmd"][3]
        if what == "run":
            x, k, d, a = j["cmd"][5].split("|")
            if x.endswith("SM") and a == "PROP":
                at[x[:-2], int(k)][f"PROP{d}"] = D
        else:
            _, _, _, x, k, _, _ = j["cmd"][5].split("_")
            at[x[:-2], int(k)]["start" if what == "start" else j["cmd"][7]] = D
    res = []
    for (x, k), D in sorted(at.items(), key=lambda z: (PROBE.index(z[0][0]), z[0][1])):
        if "start" in D:
            res.append(one(x, k, D))
            Path(out).write_text(json.dumps(res))
            print(x, k, len(res[-1]["missed"]), "of", res[-1]["true"], "true lines missed at 5 + 0", flush=True)


def ends(pipe, out):
    """The two searches of each day end. Added after the results, to see what the second search and what the orders bring; not a registered comparison."""
    adapt()
    import probed_baselines as PB
    import rf_model as M
    import sf_tool
    from ptid.method.mast import metrics
    from ptid.method.model import Fitter
    from ptid.method.sets import canonical
    from ptid.runs import screened_case as SC
    sf_tool.install()
    first, res = (lambda p: json.loads(open(p, encoding="utf-8").readline())), []
    for j, D in jobs_of(pipe, ("SFM1", "SFM2", "SFM2b")):
        if j["cmd"][3] in ("run", "start"):
            continue
        _, _, _, x, k, _, _ = j["cmd"][5].split("_")
        f = SC.make(x, 81, int(k))
        e, truth = json.loads((D/"end.json").read_text())[f.name], canonical(f.truth()[0])
        trees = {n: canonical(tuple(t) for t in e["trees"][n]) for n in ("N:every", "L:every", "D")}
        m = M.model(PB.probed_data(replace(f, hours=144), first(D/"day.jsonl")["splits"]["1"]))
        fit = Fitter(m, canonical([*truth, *(t for T in trees.values() for t in T)]))
        H = lambda T: fit.rss(T)[0]/2+m.beta*len(T)
        res.append(dict(feeder=x[:-2], case=int(k), kind=j["cmd"][7], path=e["why"]["D"]["path"], n=f.n, H={n: H(T)-H(truth) for n, T in trees.items()}, kept={n: metrics(T, truth, f.n)["mast_size"] for n, T in trees.items()},
                        logged=e["why"]["D"]["H_N"]-e["why"]["D"]["H_L"]))
        print(x, k, res[-1]["kind"], res[-1]["path"], {n: round(v, 2) for n, v in res[-1]["H"].items()}, res[-1]["kept"], round(res[-1]["logged"]-res[-1]["H"]["N:every"]+res[-1]["H"]["L:every"], 4), flush=True)
        Path(out).write_text(json.dumps(res))


def representative(R):
    """The registered choice: on each feeder, scenario 0, the missed true line with most customers and the one with fewest."""
    out = []
    for r in R:
        if r["case"] == 0 and r["missed"]:
            L = sorted(r["missed"], key=lambda q: (q["customers"], q["line"]))
            out += [L[-1]]+([L[0]] if len(L) > 1 else [])
    return out


def show(causes_file, lines_file, out, ends_file=None):
    C, R = [q for c in causes_file.split(",") for q in json.load(open(c))], json.load(open(lines_file))
    L = ["# SF: why lines are missed", "", "Written by `sf_lines.py show`; rules of PLAN_SF.md, section 8. dH = H(true tree with this one error) - H(true tree): above 0 the data prefer the truth.", "",
         "## Causes of PROP's wrong lines, passive runs", "", "An event is a group of missing and false lines that belong together.", ""]
    names = ("search", "limited excitation", "structural price", "random noise", "fixed meter errors", "model mismatch")
    L += ["| cases | runs | events | "+" | ".join(names)+" |", "|---|---:|---:|"+"---:|"*len(names)]
    group = collections.defaultdict(list)
    for q in C:
        x, k, d, _ = q["key"].split("|")
        kind = "x 3" if x.endswith("S3") else "x 1, M-Adaptive" if x.endswith("SM") else "x 1"
        group[kind, int(d)].append(q)
        group[kind, int(d), x.split("S")[0]].append(q)
    for g, Q in sorted(group.items(), key=lambda z: (z[0][0], -z[0][1], len(z[0]), z[0])):
        n = collections.Counter(e["cause"] for q in Q for e in q["events"])
        L.append(f"| {g[0]}, {g[1]} days{', '+g[2] if len(g) > 2 else ', all'} | {len(Q)} | {sum(n.values())} | "+" | ".join(str(n[c]) for c in names)+" |")
    P = ("5 days", "6 days", "NOORD 5 + 1", "PROP 5 + 1", "20 days")
    f = lambda q, n: f"{q['residual'][n]+q['price'][n]:+.1f}" if n in q["residual"] else "-"
    L += ["", "## Every true line missed at 5 + 0 on the M cases: dH", "",
          "| feeder | scenario | customers | error at 5 + 0 | "+" | ".join(P)+" | line price part | width price | added by the orders | found: 6 + 0 / NOORD / PROP 5 + 1 / 20 + 0 |", "|---|---:|---:|---|"+"---:|"*(len(P)+3)+"---|"]
    for r in R:
        for q in r["missed"]:
            add = q["residual"]["PROP 5 + 1"]-q["residual"]["NOORD 5 + 1"] if "PROP 5 + 1" in q["residual"] and "NOORD 5 + 1" in q["residual"] else None
            L.append(f"| {q['feeder']} | {q['case']} | {q['customers']} | "+(f"{len(q['like'])} customers instead" if q["like"] else "no line there")+" | "+" | ".join(f(q, n) for n in P)+f" | {q['price']['5 days']:+.1f} | {q['width']['5 days']:.1f} | "
                     + ("-" if add is None else f"{add:+.1f}")+" | "+" / ".join({True: "yes", False: "no", None: "-"}[q["found"].get(n)] for n in ("6 days", "NOORD 5 + 1", "PROP 5 + 1", "20 days"))+" |")
    of = {n: (lambda q, n=n: q["residual"][n]+q["price"][n]) for n in P}
    L += ["", "Summary. Lines that belong to one error have one dH, so dH is counted by error. dH > 0: the data prefer the truth.", "",
          "| feeder | missed lines | errors | dH > 0: "+" | ".join(P)+" | added by the orders, mean | by 14 more passive days, mean | lines found: 6 + 0 | NOORD 5 + 1 | PROP 5 + 1 | 20 + 0 |", "|---|"+"---:|"*(len(P)+8)]
    for x in (*PROBE, "all"):
        Q = [q for r in R for q in r["missed"] if x in (q["feeder"], "all")]
        E = list({(q["feeder"], q["case"], *(round(of[n](q), 6) for n in P)): q for q in Q}.values())
        add = lambda a, b: f"{sum(q['residual'][a]-q['residual'][b] for q in E)/len(E):+.1f}"
        L.append(f"| {x} | {len(Q)} | {len(E)} | "+" | ".join(str(sum(of[n](q) > 0 for q in E)) for n in P)+f" | {add('PROP 5 + 1', 'NOORD 5 + 1')} | {add('20 days', '6 days')} | "
                 + " | ".join(str(sum(q["found"].get(n) is True for q in Q)) for n in ("6 days", "NOORD 5 + 1", "PROP 5 + 1", "20 days"))+" |")
    if ends_file:
        E = {(e["feeder"], e["case"], e["kind"]): e for e in json.load(open(ends_file))}
        L += ["", "## The two searches of the day end (read after the results; not a registered comparison)", "",
              "The day end searches twice on the same readings: once from new builder trees (N, what PROP 6 + 0 does) and once from the tree that led during the day (L), and keeps the lower H. Each cell: H less H(true tree) / customers kept.", "",
              "| feeder | scenario | without orders: N | without orders: L | kept | with orders: N | with orders: L | kept |", "|---|---:|---:|---:|---|---:|---:|---|"]
        for x in PROBE:
            for k in range(4):
                c = lambda e, s: f"{e['H'][s]:+.1f} / {e['kept'][s]}"
                a, b = E[x, k, "noord"], E[x, k, "proposed"]
                L.append(f"| {x} | {k} | {c(a, 'N:every')} | {c(a, 'L:every')} | {a['path']} | {c(b, 'N:every')} | {c(b, 'L:every')} | {b['path']} |")
    L += ["", "## Representative lines: the six questions", ""]
    for q in representative(R):
        n = "PROP 5 + 1"
        s = q["search"].get(n, {})
        met = lambda z: z["generated"] or z["exchanged"]
        L += [f"**{q['feeder']}, scenario 0, true line of {q['customers']} customers** ({'junction' if q['junction'] else 'end'} line; "+(f"the 5 + 0 tree has a line of {len(q['like'])} customers there" if q["like"] else "the 5 + 0 tree has no line there")+")", "",
              f"1. In the candidate pool: 6 + 0 "+("; ".join(f"{a}: {z['votes']} builders, generated {z['generated']}, exchanged {z['exchanged']}" for a, z in q["search"].items() if "votes" in z) or "-")+f"; day end {'yes' if any(met(z) for z in s.values()) else 'no'}.",
              f"2. As a probing question: the line itself in {q['asked']} hours (a question adds 2 to 4 customers, so a longer line is never one); {q['parts']} questions on a part of it, open in {q['parts_hours']} hours, {q['parts_closed']} of them closed; "
              f"questions on its differing customers in {q['off_asked']} hours; a question 'best new line at a node' in {q['new_at']} hours (the log does not name that line).",
              f"3. Resources: {q['microgrids'][0]} of its {q['customers']} customers have a microgrid; {q['differing'][1]} of the {q['differing'][0]} differing ones; {q['orders_inside']} of {q['orders']} orders inside the line.",
              "4. Separation: residual part "+", ".join(f"{a} {q['residual'][a]:+.1f}" for a in P if a in q["residual"])+"; without meter errors "+", ".join(f"{a} {v:+.1f}" for a, v in q["clean"].items())+".",
              f"5. Prices: lines {q['price']['5 days']:+.1f}; width price {q['width']['5 days']:.1f} at a node of {q['branches']} branches.",
              "6. Tree searches stopped at their limit / all, largest gap: "+"; ".join(f"{a} {v[0]} / {v[1]}, {v[2]:.1f}" for a, v in q["stopped"].items())+".", ""]
    Path(out).write_text("\n".join(L)+"\n", encoding="utf-8", newline="\n")


if __name__ == "__main__":
    a = sys.argv[1:]
    dict(causes=causes, lines=all_lines, ends=ends, show=show, evidence=evidence, **{"evidence-show": evidence_show})[a[0]](*a[1:])
