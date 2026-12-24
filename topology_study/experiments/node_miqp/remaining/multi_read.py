"""The registered reading of P1.1b (PLAN_REMAINING.md): PROP with one, two and three probing days on the real feeders.

    PTID_PENALTY=p2 PTID_ETA_HOURS=120 PYTHONPATH=<as readout.py> python -B multi_read.py RUNS [--cases F100_0,...] [--days 3] [--workers 1]

RUNS holds PIPE/EDP1, EDP2, EDP3 (one day), PIPE/EDM1, EDM2 (days 2 and 3, 7 + 0) and RF_repaired/rows.jsonl (8 + 0). Written
before any of the results. --cases, --days: an interim table of finished cases, without a reading. Writes RUNS/PIPE/read_EDM.json."""
import argparse
import json
import os
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import collect as C
import lib as L
import plan
import readout as Q

KINDS = dict(noord="NOORD", proposed="PROP")
lines = lambda X: {tuple(sorted(T)) for T in X}


def home(run, x, k, d=1):
    if d > 1 or run in ("PROP7", "SB7"):
        return "EDM1" if (x, k) == ("F100", 0) or run in ("PROP7", "SB7") else "EDM2"
    return "EDP1" if (x, k) == ("F100", 0) else "EDP3" if x in ("F34", "F95") else "EDP2"


def folder(runs, run, x, k, d=1):
    return Path(runs)/"PIPE"/home(run, x, k, d)/"jobs"/f"{run}{d if d > 1 else ''}_{x}_{k}_s81"


def finished(runs, x, k, days):
    want = [folder(runs, kind, x, k, d) for kind in KINDS for d in range(1, days+1)]
    want += [folder(runs, f"{a}{n}", x, k) for a in ("PROP", "SB") for n in range(6, 5+min(days, 2)+1)]+[folder(runs, "start", x, k)]
    return [p for p in want if not (p/"done.json").exists()]


def chain(runs, x, k, kind, days):
    """One chain: a record for every day, each with the evidence of every true line on the data up to that day (H without the
    line less H of the truth) and what the day asked about the lines missing at 5 + 0."""
    import probed_baselines as PB
    from ptid.method.sets import canonical
    from ptid.runs import main_cases as mc, probe_cert as P
    from ptid.runs.node_study import BASE_KW, model_of, score
    D = [folder(runs, kind, x, k, d) for d in range(1, days+1)]
    R = [Q.rows(p/"day.jsonl")[0] for p in D]
    E = [Q.load(p/"end.json")[r["feeder"]] for p, r in zip(D, R)]
    name, S = R[0]["feeder"], [r["splits"]["1"] for r in R]
    for d in range(1, days):
        assert lines(S[d]["start"]["tree"]) == lines(E[d-1]["trees"]["D"]) and S[d]["hours"] == 144+24*d, f"{D[d]}: not the next day"
    data = PB.probed_data(PB.case(name, 5+days, mc.pf_of(S[0])), dict(S[0], days=[s["days"][0] for s in S]))
    cut = lambda h: {q: v[:h] for q, v in data.items()}
    truth = canonical(C.case(name).truth()[0])
    gone, out, before = sorted(lines(truth)-lines(S[0]["start"]["tree"]), key=len), [], {}
    for d in range(days+1):
        m, _ = model_of(cut(120+24*d), load=False)
        base = score(m, truth)
        ev = [[list(T), float(score(m, [B for B in truth if B != T])-base)] for T in truth]
        if not d:
            before = ev
            continue
        e, s, H = E[d-1], S[d-1], S[d-1]["days"][0]["hourly"]
        src = e["cert_source"]["D"]
        c = dict(e["logged_certs"], **src["full"]) if src["logged"] else e["outcomes"]["D"][1]
        rec = C.rec(name, f"5+{d}", KINDS[kind], e["trees"]["D"], certified=c["certified"], false_cert=c["full_wrong"],
                    solver=C.solves([z for q, v in e["solve_log"].items() if q != "certificate" for z in v]), seconds=e["seconds"],
                    kept_TN=C.measures(name, e["trees"]["N:every"])["kept"], evidence=ev, evidence_before=before,
                    lead=float(score(m, canonical(tuple(T) for T in e["trees"]["D"]))-base))
        ask = lambda T: "add "+" ".join(map(str, T))
        rec["gone"] = [dict(line=T, found=T in lines(e["trees"]["D"]), asked=sum(ask(T) in h["open"] for h in H),
                            ordered=sum(ask(T) in h["open"] and bool(h.get("order")) for h in H)) for T in gone]
        if kind != "noord":
            rec.update(C.economics(R[d-1], P.order_cap(cut(96+24*d))*BASE_KW))
        out.append(rec)
    return out


def stored(runs, cases):
    """PROP and SB on 8 passive days (../P3/READ_REAL_FEEDERS.md, with the repeated runs)."""
    out = []
    for r in Q.rows(Path(runs)/"RF_repaired/rows.jsonl"):
        key = r["key"].split("|")
        if len(key) == 4 and key[2] == "8" and (key[0], int(key[1])) in cases:
            a, = r["arms"].values()
            out.append(C.rec(r["feeder"]["name"], "8+0", key[3], a["tree"], certified=sum(a.get("certified") or []), solver=C.solves(a["solve_log"]),
                             seconds=a["seconds"], false_cert=sum(z["decided"] for z in r["false_cabinets"])))
    return out


def job(z):
    Q.feeders()
    what, *a = z
    if what == "chain":
        return chain(*a)
    if what == "stored":
        return stored(*a)
    runs, run, x, k = a
    D = folder(runs, run, x, k)
    if run == "start":
        return Q.start_records(None, D)
    return Q.x0_records(None, D)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("runs")
    p.add_argument("--cases")
    p.add_argument("--days", type=int, default=3)
    p.add_argument("--workers", type=int, default=1)
    a = p.parse_args()
    C.RUNS = a.runs
    if os.environ.get("PTID_PENALTY") != "p2" or os.environ.get("PTID_ETA_HOURS") != "120":
        raise SystemExit("PTID_PENALTY=p2 and PTID_ETA_HOURS=120")
    every = [(x, k) for x in plan.EDP for k in (0, 1)]
    cases = [(x, int(k)) for x, k in (c.split("_") for c in a.cases.split(","))] if a.cases else every
    whole = cases == every and a.days == 3
    left = [str(q) for x, k in cases for q in finished(a.runs, x, k, a.days)]
    if left or whole and not all((Path(a.runs)/"PIPE"/g/"PASSED").exists() for g in ("EDP1", "EDP2", "EDP3", "EDM1", "EDM2")):
        raise SystemExit("INCOMPLETE: no reading\n"+"\n".join(left))
    todo = [("chain", a.runs, x, k, kind, a.days) for x, k in cases for kind in KINDS]
    todo += [("x0", a.runs, f"{m}{n}", x, k) for x, k in cases for m in ("PROP", "SB") for n in range(6, 5+min(a.days, 2)+1)]
    todo += [("x0", a.runs, "start", x, k) for x, k in cases]+[("stored", a.runs, cases)]
    with ProcessPoolExecutor(a.workers) as pool:
        R = [r for rs in pool.map(job, todo) for r in rs]
    Q.feeders()
    at = lambda q, m: L.pick(R, q, m, seeds=[81])
    T = [(m, q) for m, Z in (("PROP", ["5+0", "6+0", "7+0", "8+0"]), ("NOORD", ["5+1", "5+2", "5+3"]), ("PROP", ["5+1", "5+2", "5+3"]),
                             ("SB", ["6+0", "7+0", "8+0"])) for q in Z]
    X = {f"{m} {q}": Y for m, q in T if (Y := at(q, m))}
    Q.table(f"Real feeders, up to {a.days} probing days ({len(cases)} cases{'' if whole else '; INTERIM'})", list(X.items()))
    want = [("PROP 5+3", "PROP 8+0"), ("PROP 5+3", "NOORD 5+3"), ("PROP 5+2", "PROP 7+0"), ("PROP 5+2", "NOORD 5+2"), ("PROP 5+1", "PROP 6+0"),
            ("PROP 5+1", "NOORD 5+1"), ("NOORD 5+3", "PROP 8+0"), ("NOORD 5+2", "PROP 7+0"), ("PROP 5+3", "PROP 5+1"), ("NOORD 5+3", "NOORD 5+1"),
            ("PROP 5+3", "SB 8+0"), ("PROP 8+0", "SB 8+0")]
    P = Q.pairs("MAST, pairs (groups are the feeders)", [(f"{b} less {c}", X[b], X[c]) for b, c in want if b in X and c in X])
    cols = [q for q in ("PROP 5+0", "PROP 6+0", "PROP 7+0", "PROP 8+0", "NOORD 5+1", "NOORD 5+2", "NOORD 5+3", "PROP 5+1", "PROP 5+2", "PROP 5+3") if q in X]
    print("\nMeters kept: "+" / ".join(cols))
    last = X[f"PROP 5+{a.days}"]
    for c in sorted(last):
        print(f"- {last[c]['layout']}, draw {last[c]['draw']} ({last[c]['n']}): "+" / ".join(f"{X[q][c]['kept']:.0f}" for q in cols))
    print(f"\nTrue lines missing at 5 + 0: evidence before, then after every day (without orders | with PROP's orders); hours asked; found after every day")
    n = [0, [0]*a.days, [0]*a.days, [0]*a.days, [0]*a.days]
    for c in sorted(last):
        o, v = ([X[f"{m} 5+{d}"][c]["all"][0] for d in range(1, a.days+1)] for m in ("NOORD", "PROP"))
        for i, g in enumerate(v[0]["gone"]):
            t = list(g["line"])
            ev = lambda z, q="evidence": next(e for T, e in z[q] if sorted(T) == t)
            n[0] += 1
            for d in range(a.days):
                for j, z in ((1, o), (3, v)):
                    n[j][d] += ev(z[d]) > 0
                    n[j+1][d] += z[d]["gone"][i]["found"]
            show = lambda z: ", ".join(f"{ev(y):.1f}" for y in z)
            word = lambda z: "".join("+" if y["gone"][i]["found"] else "-" for y in z)
            print(f"- {v[0]['layout']} {v[0]['draw']}, {len(t)} meters: {ev(v[0], 'evidence_before'):.1f} -> {show(o)} | {show(v)}; asked "
                  f"{'/'.join(str(y['gone'][i]['asked']) for y in v)} h, with an order {'/'.join(str(y['gone'][i]['ordered']) for y in v)}; found {word(o)} | {word(v)}")
    print(f"In all {n[0]}: evidence above 0 after each day {n[1]} | {n[3]}; found {n[2]} | {n[4]}")
    print("\nWrong trees that fit better than the truth, by day: "+"; ".join(
        f"{q} {sum(y['all'][0]['lead'] < 0 and not y['exact'] for y in X[q].values())} of {sum(not y['exact'] for y in X[q].values())}" for q in cols if "+0" not in q))
    for d in range(1, a.days+1):
        print(f"\nDay {d}:", end="")
        Q.money(X[f"PROP 5+{d}"])
    out = dict(pairs=P, cases=[f"{x}_{k}" for x, k in cases])
    if whole:
        good = lambda q: Q.above(q) and q["gbetter"] > q["gworse"]
        A, B = good(P["PROP 5+3 less PROP 8+0"]), good(P["PROP 5+3 less NOORD 5+3"])
        out["reading"] = [("more probing days help on the real feeders" if A else "a gain from more probing days is not shown on the real feeders"),
                          ("the orders are the cause" if A and B else "with orders better than without" if B else "better than without orders is not shown")]
        print("\nREADING:", json.dumps(out["reading"]))
    with open(f"{a.runs}/PIPE/read_EDM{'' if whole else '_interim'}.json", "w", encoding="utf-8") as g:
        json.dump(dict(out, records=R), g)


if __name__ == "__main__":
    sys.exit(main())
