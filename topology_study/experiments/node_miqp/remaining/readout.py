"""The registered readings of the remaining experiments (PLAN_REMAINING.md), from the groups copied from the server.

    PTID_PENALTY=p2 PYTHONPATH=<fbe496d>:<its diagnostics>:paper/scripts:remaining python -B readout.py LAY|TRA|PSI|NOI|ABL|UNM|EDP RUNS PAPER [--seeds 81]

RUNS: the folder of copied runs (RUNS/PIPE/<group>/jobs/<job>); PAPER: the paper's data (paper_data.json, written by
collect.py) with PROP's stored results. Written before any of the results. Accuracy is measured from the trees with the
paper's functions (collect.measures); EDP needs PTID_ETA_HOURS=120 (it scores the true lines on the 5 + 1 data); pairs and intervals are the paper's (lib.pair: bootstrap over the groups of cases
that share a seed and a size). Writes RUNS/PIPE/read_<name>.json (records and readings) and prints the tables."""
import argparse
import json
import os
import sys
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from statistics import median

import collect as C
import lib as L
import plan

sys.path.append(str(Path(__file__).resolve().parents[1]/"screened_feeders"))
import stored  # noqa: E402

K = stored.K                           # ../certificates/certificates.py: the one definition of a certificate count

OTHER_POINT = "8+0 other"
PLAN = {"EDP2": "EDP2_five.json"}      # F34 and F95 ran in EDP3, with the repaired R-hat (../P3/NOTE_RHAT.md)
FOLDER = {"NOI81": "NOI81b", "LAY8286": "LAY8286b"}      # the groups that replaced them (two checks of jobs.py were too strict; the same jobs)
load = lambda p: json.loads(Path(p).read_text(encoding="utf-8"))
rows = lambda p: [json.loads(x) for x in open(p, encoding="utf-8") if x.strip()]
opt = lambda j, k, d=None: j["cmd"][j["cmd"].index(k)+1] if k in j["cmd"] else d


# ------------------------------------------------------------------ one job -> its records
def source(r, a):
    """The unmetered load as PROP reports it: modelled at all, and at the true place (the same lines hold it)."""
    if not r["hidden"]:
        return None
    path = lambda x: sorted(tuple(sorted(T)) for T in x or [])
    return dict(modelled=bool(r["load_modelled"]), right=path((a["source"] or {}).get("path")) == path(r["source"]["true_path"]))


def x0_records(j, D):
    """An x + 0 run: PROP, SB or an ablation; the tuned builders and the best of nine once a case (with SB's row)."""
    r = load(D/"row.json")
    arm, = r["arms"]
    a, name = r["arms"][arm], r["case"]
    point = f"{r['days']}+0"+(f" n{r['noise']:g}" if r["noise"] != 1 else "")
    H = r["H"]
    log = a.get("solve_log", [])
    kw = dict(seconds=a["seconds"], solver=C.solves(log), **C.certs(name, a["tree"], a.get("certified"), K.row_check(r["false_cabinets"])), H=H, evidence=r["evidence"],
              cut=sum((r["budget"]["shortened"] or {}).values()),
              hidden=r["hidden"], start=r["start"], data_md5=r["data_md5"])
    if arm != "SB":
        first = next((s for s in log if s["kind"] == "tree"), {})
        kw.update(first={k: first.get(k) for k in ("size", "seconds", "status", "gap")}, load=source(r, a), passes=len(a.get("passes", [])))
    out = [C.rec(name, point, r["arm"], a["tree"], **kw)]
    if arm == "SB":
        nine = [C.rec(name, point, "best builder", T) for T in r["builder_trees"].values()]
        out.append(max(nine, key=lambda x: (x["kept"], x["f1"])))
        out += [C.rec(name, point, b.upper()+"-t", T) for b, T in r["tuned_builders"].items()]
    return out


def cap_version(S):
    """The version of the power cap that a day's record says it ran with: 2 (earlier settings) or 3 (adopted). No default: a record without it is refused."""
    return S["switches"]["cap"]["version"]


def cap_kw(name, version):
    """The hour's aggregate power cap (kW) of a case at 5 + 1, from its passive history, as the day computed it. version: `cap_version` of the day's record."""
    from dataclasses import replace

    from of_check import cap_of
    from ptid.runs import node_study as ns
    f = replace(C.case(name), hours=144)
    return cap_of(f, ns.Simulator(f).hours(0, 120), version)*ns.BASE_KW


def missing_lines(name, S, end):
    """The true lines missing from the 5 + 0 tree: asked about as a question of their own ("add" + the meters), the hours
    with an order while the question was open, and whether the day's end tree holds them."""
    truth = {tuple(sorted(T)) for T in C.case(name).truth()[0]}
    have, got = ({tuple(sorted(T)) for T in X} for X in (S["start"]["tree"], end))
    out = []
    for T in sorted(truth-have, key=len):
        q = "add "+" ".join(map(str, T))
        H = [h for h in S["days"][0]["hourly"] if q in h["open"]]
        # added after the first real feeder was read (description only): a line can be there but for a few meters, and is then asked
        # about meter by meter; the start's closest line, the meters in which it differs, those asked about, the hours one had an order
        near = min(have, key=lambda L: len(set(L) ^ set(T)), default=())
        off = sorted(set(near) ^ set(T))
        asked = [i for i in off if any(k.endswith(f"meter {i}") for h in S["days"][0]["hourly"] for k in h["open"])]
        hours = sum(any((h.get("order") or {}).get(str(i)) for i in asked) for h in S["days"][0]["hourly"])
        out.append(dict(line=T, asked=bool(H), order_hours=sum(bool(h.get("order")) for h in H), found=T in got,
                        near=len(near), off=off, off_asked=asked, off_hours=hours, first=H[0]["open"][q] if H else None, last=H[-1]["open"][q] if H else None))
    return out


def day_records(j, D):
    r, = rows(D/"day.jsonl")
    e = load(D/"end.json")[r["feeder"]]
    kind = opt(j, "--kind")
    method = dict(noord="NOORD", proposed="PROP").get(kind, kind)
    x = C.dual(e, r["feeder"], "5+1", method, day=r["splits"]["1"]["days"][0])
    x["missing_at_start"] = missing_lines(r["feeder"], r["splits"]["1"], e["trees"]["D"])
    if kind != "noord":
        x.update(C.economics(r, cap_kw(r["feeder"], cap_version(r["splits"]["1"]))))
    return [x]


def start_records(j, D):
    """A start row has no full check of its own (corrected 2026-12-28): that of its tree is in the log of the probing days that begin from it. Without one, a tree with false junction lines is "not verified" (None)."""
    r, = rows(D/"start.jsonl")
    s = r["splits"]["1"]["start"]
    days = [d for d in (D.parent/D.name.replace("start_", k+"_", 1) for k in ("noord", "proposed")) if (d/"wrong.log").exists()]
    assert all(stored.same_tree(rows(d/"day.jsonl")[0]["splits"]["1"]["start"]["tree"], s["tree"]) for d in days), D
    full = [K.start_check((d/"wrong.log").read_text(encoding="utf-8")) for d in days]
    assert all(q == full[0] for q in full), D
    return [C.rec(r["feeder"], "5+0", "PROP", s["tree"], **C.certs(r["feeder"], s["tree"], s["certified"], full[0] if full else None), solver=C.solves(s["solve_log"]),
                  seconds=r["splits"]["1"]["seconds"])]


def transfer_records(j, D):
    r = load(D/"row.json")
    rule, rep = (r["baseline"]["rule"], r["baseline"]["rep"]) if r["baseline"] else (j["id"].split("_")[0], 1)
    point, name = f"5+1 {rule}", r["case"]
    nine = [C.rec(name, point, "builder "+b, T, rep) for b, T in r["builders"].items()]
    out = nine+[dict(max(nine, key=lambda x: (x["kept"], x["f1"])), method="best builder")]
    out += [C.rec(name, point, b.upper()+"-t", T, rep) for b, T in r["tuned_builders"].items()]
    if r.get("sb"):
        out.append(C.rec(name, point, "SB", r["sb"]["tree"], rep, seconds=r["sb"]["seconds"], solver=C.solves(r["sb"]["solve_log"])))
    return out


def end_records(x):
    """A stored day end: Algorithm 1 alone (from its own start) and the day end with both starts."""
    name, rule, rep, trees = x
    return [C.rec(name, f"5+1 {rule}", m, trees[k], rep) for m, k in (("Algorithm 1", "N:every"), ("both starts", "D"))]


# ------------------------------------------------------------------ the real feeders (P1.1)
def feeders():
    """The real feeders with real_feeders.py's start days, in this process."""
    import edp_span16
    from ptid.runs import main_cases as mc
    if C.case.__name__ != "real_case":
        edp_span16.install()

        def real_case(name, seen={}):
            _, _, pool, layout, draw, _, s = name.split("_")
            if pool != "feeder" or s != "s81":
                raise SystemExit(f"refused: {name}")
            return seen.setdefault(name, seen.get(name) or mc.make_main(layout, 81, int(draw), pool))
        C.case = real_case


def feeder_day(j, D):
    """A probing day on a real feeder, with each true line's evidence (H without the line less H of the truth) before
    the day (120 hours) and after it (144). collect.dual's split of the cabinet lines does not hold here: a true
    junction line can hold fewer than two lines."""
    import probed_baselines as PB
    from ptid.method.sets import canonical
    from ptid.runs import main_cases as mc
    from ptid.runs.node_study import model_of, score
    r, = rows(D/"day.jsonl")
    name, S = r["feeder"], r["splits"]["1"]
    e, kind = load(D/"end.json")[name], opt(j, "--kind")
    log = [x for k, v in e["solve_log"].items() if k != "certificate" for x in v]
    x = C.rec(name, "5+1", dict(noord="NOORD", proposed="PROP")[kind], e["trees"]["D"], **C.certs(name, e["trees"]["D"], *K.day_answers(e, S["days"][-1])),
              solver=C.solves(log), seconds=e["seconds"], kept_TN=C.measures(name, e["trees"]["N:every"])["kept"])
    x["missing_at_start"] = missing_lines(name, S, e["trees"]["D"])
    if kind != "noord":
        x.update(C.economics(r, cap_kw(name, cap_version(S))))
    data, truth = PB.probed_data(PB.case(name, 6, mc.pf_of(S)), S), canonical(C.case(name).truth()[0])
    x["evidence"] = {}
    for h in (120, 144):
        m, _ = model_of({k: v[:h] for k, v in data.items()}, load=False)
        base = score(m, truth)
        x["evidence"][h] = [[list(T), float(score(m, [B for B in truth if B != T])-base)] for T in truth]
        x[f"lead{h}"] = float(score(m, canonical(tuple(T) for T in (S["start"]["tree"] if h == 120 else e["trees"]["D"])))-base)
    return [x]


def job_records(x):
    j, D = x
    what = j["cmd"][3]
    if "--span16" in j["cmd"]:
        feeders()
        if what == "day":
            return feeder_day(j, Path(D))
    return dict(x0=x0_records, day=day_records, start=start_records, transfer=transfer_records)[what](j, Path(D))


# ------------------------------------------------------------------ the groups
def collected(base, seeds, workers, runs, extra=(), only=None):
    """Every record of the experiment's groups; a group that has not passed is named, never read in part."""
    J, whole = [], True
    for g in plan.GROUPS:
        if only and g not in only.split(",") or not g.startswith(base) or (seeds == [81] and g.endswith("8286")):
            continue
        D = Path(runs)/"PIPE"/FOLDER.get(g, g)
        if not (D/"PASSED").exists():
            print(f"NOT READY: {g}")
            whole = False
            continue
        jobs = plan.GROUPS[g]()["jobs"]
        if g in PLAN:                      # the plan in force on the server, where jobs of the registered one are held
            ran = {j["id"] for j in load(Path(runs)/"PIPE/plan"/PLAN[g])["jobs"]}
            print(f"{g}: not in this group: {', '.join(sorted(j['id'] for j in jobs if j['id'] not in ran)) or 'none'}")
            jobs = [j for j in jobs if j["id"] in ran]
        J += [(j, str(D/"jobs"/j["id"])) for j in jobs]
    with ProcessPoolExecutor(workers) as pool:
        R = [r for rs in pool.map(job_records, J, chunksize=4) for r in rs]
        R += [r for rs in pool.map(end_records, extra, chunksize=8) for r in rs]
    return R, whole


def table(title, X):
    """X: [(label, {case: record})]."""
    print(f"\n{title}\n| | cases | MAST % | 95% interval | right path % | behind cabinets % | F1 | cabinet lines | false lines | exact | "
          "certified | wrong cert. | min | MIQPs stopped | > m |\n|---|"+"---|"*14)
    for k, Y in X:
        if not Y:
            continue
        t, (_, lo, hi) = L.total(Y), L.interval(Y)
        over = sum(y["max_gap"] > 4.6 for y in Y.values())
        print(f"| {k} | {t['N']} | {t['mast']:.2f} | {lo:.2f}-{hi:.2f} | {t['path']:.2f} | {t['behind']:.2f} | {t['F1']:.3f} | "
              f"{t['cab']:.1f}/{t['cabs']:.0f} | {t['false']:.1f} | {t['exact']:.1f} | {L.count(t, 'certified', '.1f')} | {L.count(t, 'false_cert', '.1f')} | "
              f"{t['minutes']:.1f} | {t['stopped']:.0f}/{t['miqps']:.0f} | {over} |")


def pairs(title, P):
    """P: [(label, X, Y)]; MAST of X less Y in points, over their common cases."""
    out = {}
    print(f"\n{title}")
    for k, X, Y in P:
        if set(X) & set(Y):
            out[k] = p = L.pair(X, Y)
            print(f"- {k}: {L.show(p)}")
    return out


above = lambda p: p["lo"] > 0
below = lambda p: p["hi"] < 0


# ------------------------------------------------------------------ the experiments
def LAY(R, S, seeds):
    at = lambda q, m: L.pick(R, q, m, seeds=seeds)
    prop8 = L.pick(S, OTHER_POINT, "PROP", seeds=seeds)
    T = [("PROP 5+0", at("5+0", "PROP")), ("PROP 6+0", at("6+0", "PROP")), ("NOORD 5+1", at("5+1", "NOORD")), ("PROP 5+1", at("5+1", "PROP")),
         ("PROP 8+0 (stored)", prop8), ("SB 6+0", at("6+0", "SB")), ("SB 8+0", at("8+0", "SB")), ("RNJ-t 6+0", at("6+0", "RNJ-t")),
         ("RG-t 6+0", at("6+0", "RG-t")), ("best builder 6+0", at("6+0", "best builder"))]
    table("Four other layouts", T)
    X = dict(T)
    P, N, V = X["PROP 5+1"], X["NOORD 5+1"], X["PROP 6+0"]
    p = pairs("MAST, pairs", [("PROP 5+1 less NOORD 5+1", P, N), ("PROP 5+1 less PROP 6+0", P, V), ("PROP 5+1 less PROP 8+0", P, prop8),
                              ("NOORD 5+1 less PROP 6+0", N, V), ("PROP 6+0 less SB 6+0", V, X["SB 6+0"]), ("PROP 8+0 less SB 8+0", prop8, X["SB 8+0"])])
    print("\nBy layout: PROP 6+0, NOORD, PROP 5+1 (MAST %)")
    lay = {}
    for x in plan.OTHER:
        Z = [{c: r for c, r in Y.items() if r["layout"] == x} for Y in (V, N, P)]
        lay[x] = [L.total(z)["mast"] for z in Z]
        print(f"- {x}: "+", ".join(f"{v:.2f}" for v in lay[x]))
    d = p["PROP 5+1 less NOORD 5+1"]
    if above(d) and all(v[2] >= v[1]-1e-9 for v in lay.values()):
        word = "generalises: PROP beats NOORD, interval above 0, no layout worse on average"
    elif L.total(N)["mast"] > 99 and d["diff"] >= -.5:
        word = "no loss: NOORD is already above 99%, PROP not lower by more than 0.5 points"
    else:
        word = "a gain from the orders is not shown"
    lines(P)
    money(P)
    return dict(pairs=p, layouts=lay, reading=word)


def lines(P):
    M = [m for r in P.values() for m in r["all"][0]["missing_at_start"]]
    n = lambda *q: sum(all(m[k] if isinstance(k, str) else k(m) for k in q) for m in M)
    has = lambda m: m["order_hours"] > 0
    print(f"\nTrue lines missing at 5 + 0: {len(M)}; asked about as such {n('asked')}, of these with an order while open {n('asked', has)}, "
          f"found at the end {n('asked', has, 'found')}; never asked about {len(M)-n('asked')}, found anyway {n(lambda m: not m['asked'], 'found')}")


def money(P):
    n = len(P)
    s = {k: sum(r[k] for r in P.values())/n for k in ("settled", "committed", "kwh_delivered", "hours", "orders", "users", "at_cap", "at_twelve", "short")}
    print("Per day: "+", ".join(f"{k} {v:.2f}" for k, v in s.items()))
    return s


def PSI(R, S, seeds):
    X = {"NOORD (stored)": L.pick(S, "5+1", "NOORD", "M", seeds), "x 1/4": L.pick(R, "5+1", "psi5000", seeds=seeds),
         "x 1 (stored)": L.pick(S, "5+1", "PROP", "M", seeds), "x 4": L.pick(R, "5+1", "psi80000", seeds=seeds)}
    for k in ("x 1/4", "x 4"):                                        # the cap comes from the passive days only
        for c, r in X[k].items():
            assert abs(r["all"][0]["cap_kw"]-X["x 1 (stored)"][c]["all"][0]["cap_kw"]) < 1e-6, (k, c)
    table("Value of evidence, 48 M cases", list(X.items()))
    lo, mid, hi, no = X["x 1/4"], X["x 1 (stored)"], X["x 4"], X["NOORD (stored)"]
    p = pairs("MAST, pairs", [("x 1/4 less x 1", lo, mid), ("x 4 less x 1", hi, mid), ("x 4 less x 1/4", hi, lo), ("x 1/4 less NOORD", lo, no),
                              ("x 1 less NOORD", mid, no), ("x 4 less NOORD", hi, no)])
    out = {}
    base = sum(r["kept"] for r in no.values())
    print("\nSpending and what it buys")
    for k, Y in list(X.items())[1:]:
        print(f"- {k}")
        s = money(Y)
        s["meters over NOORD per 1000 CNY"] = 1000*(sum(r["kept"] for r in Y.values())-base)/sum(r["settled"] for r in Y.values())
        s["order hours (all days)"] = {h: sum(r["all"][0]["hourly_cost"][h] > 0 for r in Y.values()) for h in range(24)}
        U = [u for r in Y.values() for u in r["all"][0]["util"]]
        s["cap use"] = sum(U)/len(U)
        print(f"  meters gained over NOORD per 1000 CNY {s['meters over NOORD per 1000 CNY']:.2f}, mean use of the cap in an hour with orders {100*s['cap use']:.0f}%")
        out[k] = s
    for a, b in (("x 1/4", "x 1 (stored)"), ("x 1 (stored)", "x 4")):
        dk, dc = (sum(X[b][c][q]-X[a][c][q] for c in X[a]) for q in ("kept", "settled"))
        print(f"- from {a} to {b}: {dk:+.0f} meters for {dc:+.0f} CNY over {len(X[a])} days")
    flat = all(abs(p[k]["diff"]) <= .5 for k in ("x 1/4 less x 1", "x 4 less x 1"))
    return dict(pairs=p, spending=out, reading="accuracy insensitive (both means within 0.5 points)" if flat else "accuracy moves with the value of evidence")


RULES = ("NOORD", "RAND-H", "RAND-F", "EXC", "PROP")
METHODS = ("RNJ-t", "RG-t", "best builder", "SB", "Algorithm 1", "both starts")


def TRA(R, S, seeds):
    X = {(m, d): L.pick(R, f"5+1 {d}", m, seeds=seeds) for m in METHODS+tuple("builder "+b for b in ("rnj", "nj", "rg", "volt", "volt_m", "resid", "rrows", "upgma", "ward")) for d in RULES}
    out = {}
    for part in ("A+M", "A", "M"):
        of = lambda Y: {c: r for c, r in Y.items() if part == "A+M" or r["set"] == part}
        print(f"\n{part}: MAST % by method (rows) and data (columns)\n| | "+" | ".join(RULES)+" |\n|---|"+"---|"*len(RULES))
        for m in dict.fromkeys(m for m, _ in X):
            v = [L.total(of(X[m, d]))["mast"] if of(X[m, d]) else None for d in RULES]
            out[f"{part} {m}"] = v
            print(f"| {m} | "+" | ".join("-" if q is None else f"{q:.2f}" for q in v)+" |")
    for d in ("NOORD", "PROP"):
        table(f"On {d}'s data", [(m, X[m, d]) for m in METHODS])
    p = pairs("Data effect: PROP's data less the day without orders", [(m, X[m, "PROP"], X[m, "NOORD"]) for m in METHODS])
    p.update({f"on random data, {k}": v for k, v in pairs("PROP's data less RAND-H's", [(m, X[m, "PROP"], X[m, "RAND-H"]) for m in METHODS]).items()})
    q = pairs("Method effect: the day end with both starts less SB, same data", [(d, X["both starts", d], X["SB", d]) for d in RULES])
    q.update({f"start {k}": v for k, v in pairs("Second start: both starts less Algorithm 1, same data", [(d, X["both starts", d], X["Algorithm 1", d]) for d in RULES]).items()})
    if len(seeds) > 3:
        late = lambda Y: {c: r for c, r in Y.items() if r["seed"] >= 84}
        pairs("Seeds 84-86 only (outside the tolerances' tuning): data effect", [(m, late(X[m, "PROP"]), late(X[m, "NOORD"])) for m in ("RNJ-t", "RG-t")])
    return dict(mast=out, data=p, method=q, reading=dict(data={m: above(p[m]) for m in METHODS if m in p}, method={d: above(q[d]) for d in RULES if d in q}))


def NOI(R, S, seeds):
    names = {plan.name(x, s, k): moved for x, s, k, moved in plan.noise_cases() if s in seeds}
    old = lambda q, m: {c: r for c, r in L.pick(S, q, m, seeds=seeds).items() if c in names and not names[c]}
    X = {}
    for m in ("PROP", "SB"):
        X[m, "8 n1"] = {**L.pick(R, "8+0", m, seeds=seeds), **old("8+0", m)}
        X[m, "8 n1.5"] = {**L.pick(R, "8+0 n1.5", m, seeds=seeds), **old("8+0 noise x1.5", m)}
        for d in (12, 18):
            X[m, f"{d} n1.5"] = L.pick(R, f"{d}+0 n1.5", m, seeds=seeds)
    assert all(set(Y) == set(names) for Y in X.values()), {k: len(Y) for k, Y in X.items()}
    table("More days under 1.5 times the voltage noise", [(f"{m}, {k}", Y) for (m, k), Y in X.items()])
    P = lambda k: X["PROP", k]
    p = pairs("MAST, pairs", [("8 days, x 1.5 less normal", P("8 n1.5"), P("8 n1")), ("12 less 8 days at x 1.5", P("12 n1.5"), P("8 n1.5")),
                              ("18 less 12 days at x 1.5", P("18 n1.5"), P("12 n1.5")), ("18 less 8 days at x 1.5", P("18 n1.5"), P("8 n1.5")),
                              ("18 days at x 1.5 less 8 days normal", P("18 n1.5"), P("8 n1")),
                              *((f"PROP less SB, {k}", P(k), X["SB", k]) for k in ("8 n1", "8 n1.5", "12 n1.5", "18 n1.5"))])
    # the evidence of each true line, 18 days at x 1.5 over 8 days at the normal noise; the ten stored cases' rows are ROB's and
    # E2P's: ROB's hold H only for the whole tree, so the ratio is taken over the cases run here
    q = []
    for c, r in P("18 n1.5").items():
        b = P("8 n1")[c]["all"][0].get("evidence")
        if b:
            E = {tuple(T): e for T, e in b}
            q += [e/E[tuple(T)] for T, e in r["all"][0]["evidence"] if E[tuple(T)] > 4.6]
    mid = median(q) if q else None
    d = p["18 days at x 1.5 less 8 days normal"]
    fixed = d["diff"] >= -1 and d["lo"] <= 0 <= d["hi"] or d["lo"] > 0
    scale = bool(fixed and q and .8 <= mid <= 1.25)
    print(f"\nEvidence of the true lines, 18 days at x 1.5 over 8 days at normal noise: median {mid if mid is None else round(mid, 3)} over {len(q)} lines")
    return dict(pairs=p, ratio=mid, lines=len(q), reading=("18 days repair the loss" if fixed else "18 days do not repair the loss")
                + ("; the T / sigma^2 scaling is supported" if scale else "; the T / sigma^2 scaling is not supported"))


def ABL(R, S, seeds):
    out = {}
    for d in (8, 6):
        q = f"{d}+0"
        P, V, W = L.pick(S, q, "PROP", seeds=seeds), L.pick(R, q, "PROP-votes", seeds=seeds), L.pick(R, q, "PROP-swaps", seeds=seeds)
        table(f"Vote pool and swaps removed, {d} + 0", [("PROP (stored)", P), ("PROP - votes", V), ("PROP - swaps", W)])
        out.update(pairs(f"MAST, {d} + 0", [(f"without votes less PROP, {d}", V, P), (f"without swaps less PROP, {d}", W, P)]))
        for part in ("A", "M"):
            f = lambda Y: {c: r for c, r in Y.items() if r["set"] == part}
            pairs(f"MAST, {part}, {d} + 0", [("without votes", f(V), f(P)), ("without swaps", f(W), f(P))])
        F = [r["all"][0]["first"] for r in V.values()]
        print(f"First tree problem without the pool ({d} days): median {median(x['size'] for x in F)} lines, {median(x['seconds'] for x in F):.0f} s, "
              f"stopped {sum(x['status'] != 2 for x in F)} of {len(F)}")
    word = {k: "needed: accuracy is lost without it" if any(below(out[f"without {k} less PROP, {d}"]) for d in (8, 6)) else
            "no loss of accuracy shown without it; see time and solver status" for k in ("votes", "swaps")}
    return dict(pairs=out, reading=word)


def EDP(R, S, seeds):
    at = lambda q, m: L.pick(R, q, m, seeds=seeds)
    X = {"PROP 5+0": at("5+0", "PROP"), "PROP 6+0": at("6+0", "PROP"), "NOORD 5+1": at("5+1", "NOORD"), "PROP 5+1": at("5+1", "PROP"),
         "SB 6+0": at("6+0", "SB"), "RNJ-t 6+0": at("6+0", "RNJ-t"), "RG-t 6+0": at("6+0", "RG-t"), "best builder 6+0": at("6+0", "best builder")}
    n = len(X["PROP 5+1"])
    table(f"Real feeders, one probing day ({n} cases of {len({c.split('_')[3] for c in X['PROP 5+1']})} feeders{'' if n == 14 else '; INTERIM'})", list(X.items()))
    P, N, V = X["PROP 5+1"], X["NOORD 5+1"], X["PROP 6+0"]
    p = pairs("MAST, pairs (groups are the feeders)", [("PROP 5+1 less NOORD 5+1", P, N), ("PROP 5+1 less PROP 6+0", P, V),
                                                       ("NOORD 5+1 less PROP 6+0", N, V), ("PROP 6+0 less SB 6+0", V, X["SB 6+0"])])
    print("\nMeters kept: PROP 5+0 / 6+0 / NOORD / PROP 5+1")
    for c in sorted(P):
        print(f"- {P[c]['layout']}, draw {P[c]['draw']} ({P[c]['n']}): "+" / ".join(f"{Y[c]['kept']:.0f}" for Y in (X["PROP 5+0"], V, N, P)))
    d, M = p["PROP 5+1 less NOORD 5+1"], []
    print("\nTrue lines missing at 5 + 0, on PROP's day (evidence in H units: before the day, after the day without orders, after PROP's day)")
    for c in sorted(P):
        a, b = P[c]["all"][0], N[c]["all"][0]
        E = [{tuple(T): v for T, v in e} for e in (a["evidence"][120], b["evidence"][144], a["evidence"][144])]
        got = {tuple(m["line"]) for m in b["missing_at_start"] if m["found"]}
        for m in a["missing_at_start"]:
            T = tuple(m["line"])
            M.append(dict(m, case=c, before=E[0][T], passive=E[1][T], after=E[2][T], noord=T in got))
            print(f"- {a['layout']} {a['draw']}, {len(T)} meters: {E[0][T]:.1f}, {E[1][T]:.1f}, {E[2][T]:.1f}; asked {'yes' if m['asked'] else 'no'}, "
                  f"hours with an order {m['order_hours']}; found: NOORD {'yes' if T in got else 'no'}, PROP {'yes' if m['found'] else 'no'}; "
                  f"closest line at the start has {m['near']} meters, {len(m['off'])} differ, {len(m['off_asked'])} of them asked about, {m['off_hours']} hours with an order to one")
    n = lambda f: sum(map(bool, map(f, M)))
    print(f"In all {len(M)}: asked about {n(lambda m: m['asked'])}, with an order {n(lambda m: m['order_hours'])}, evidence turned positive on PROP's day "
          f"{n(lambda m: m['before'] <= 0 < m['after'])} (without orders {n(lambda m: m['before'] <= 0 < m['passive'])}), found by PROP {n(lambda m: m['found'])}, by "
          f"NOORD {n(lambda m: m['noord'])}")
    money(P)
    return dict(pairs=p, missing=M, reading="probing helps on the real feeders" if above(d) and d["gbetter"] > d["gworse"] else
                "a gain from the orders is not shown on the real feeders")


def UNM(R, S, seeds):
    out = {}
    for m in ("PROP", "SB"):
        by, base = defaultdict(dict), L.pick(S, "8+0", m, seeds=seeds)
        for r in R:
            if r["method"] == m:
                place, share, _ = r["hidden"].split(":")
                X = L.pick([r], r["point"], m)
                by[f"{place}, {100*float(share):g}%"].update(X)
        cases = {c for Y in by.values() for c in Y}
        by["no unmetered load (stored)"] = {c: r for c, r in base.items() if c in cases}
        table(f"One unmetered load, {m}, 8 + 0", list(by.items()))
        A = {f"{k}|{c}": dict(r, f1=r["f1"]) for k, Y in by.items() if "stored" not in k for c, r in Y.items()}
        B = {k: base[k.split("|")[1]] for k in A}
        out[m] = pairs(f"MAST, {m}, all placements", [("with less without the load", A, B)])
        if m == "PROP":
            for k, Y in by.items():
                q = [r["all"][0]["load"] for r in Y.values() if "stored" not in k]
                if q:
                    print(f"- {k}: load modelled in {sum(x['modelled'] for x in q)} of {len(q)}, at the true place in {sum(x['right'] for x in q)}")
    return dict(pairs=out, reading="secondary: no pass or fail")


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("what", choices=("LAY", "TRA", "PSI", "NOI", "ABL", "UNM", "EDP"))
    p.add_argument("runs")
    p.add_argument("paper")
    p.add_argument("--seeds", type=int, nargs="*", default=list(range(81, 87)))
    p.add_argument("--workers", type=int, default=4)
    p.add_argument("--only", help="some groups alone (A or A,B): a part read first (interim)")
    a = p.parse_args()
    C.RUNS = a.runs
    if os.environ.get("PTID_PENALTY") != "p2":
        raise SystemExit("PTID_PENALTY must be p2")
    if (os.environ.get("PTID_ETA_HOURS") == "120") != (a.what == "EDP"):
        raise SystemExit("PTID_ETA_HOURS must be 120 for EDP and unset for the others")
    extra = []
    if a.what == "TRA":
        for n, e in load(f"{a.runs}/P1_closedR/end_WGTnoord_s8186.json").items():
            extra.append((n, "NOORD", 1, e["trees"]))
        for part in ("P13S81", "P13S82to86"):
            for n, e in load(f"{a.runs}/P13/{part}/prop_end.json").items():
                extra.append((n, "PROP", 1, e["trees"]))
            for D in sorted((Path(a.runs)/"P13"/part/"jobs").iterdir()):
                (n, e), = load(D/"end.json").items()
                rule = D.name.split("_")[0]
                extra.append((n, rule[:-1], int(rule[-1]), e["trees"]))
        extra = [x for x in extra if int(x[0].rsplit("_s", 1)[1]) in a.seeds]
    R, whole = collected(a.what, a.seeds, a.workers, a.runs, extra, a.only)
    if not whole:
        print("INCOMPLETE: no reading")
        return 1
    out = globals()[a.what](R, L.load(a.paper), a.seeds)
    print("\nREADING:", json.dumps(out["reading"]))
    name = f"read_{(a.only or a.what).replace(',', '_')}"+("" if len(a.seeds) == 6 else "_"+"".join(map(str, a.seeds)))
    with open(f"{a.runs}/PIPE/{name}.json", "w", encoding="utf-8") as g:
        json.dump(dict(out, records=R), g)
    return 0


if __name__ == "__main__":
    sys.exit(main())
