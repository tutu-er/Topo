"""OPT vs D at 5 + 0 and 5 + 1 on seed 81 (EXPERIMENTS.md, "OPT"; scratchpad). The 5 + 0 start (the x5 row's start),
the 5 + 1 day's own end (VAL0's, a diagnostic: the registered 5 + 1 result is D's day end) and D's day end
(leader_fixed --dual --arms D --loop-arm <arm> --certs). MAST first; then right paths, behind cabinets, exact trees,
cabinet lines, false lines, certificates; probing cost, runtime; the solver check. Run from a topology_study at 8190842:
    python -B opt_report.py --arm OPT X5 [END] --arm D X5 [END] [--ref D] [--wrong LABEL=LOG ...] > report.md"""
import argparse
import json
import math
from collections import Counter, defaultdict
from pathlib import Path

from ptid.method.sets import laminar
from ptid.runs import main_cases as mc

M = 4.6
TOPO = ("first_tree", "generation", "reselect", "swap", "pair_swap", "root_swap")
ap = argparse.ArgumentParser()
ap.add_argument("--arm", nargs="+", action="append", required=True, help="LABEL X5_ROWS [END_JSON]")
ap.add_argument("--ref", default="D")
A = ap.parse_args()

CASES = {}


def case(name):
    if name not in CASES:
        _, _, _, layout, draw, _, seed = name.split("_")
        CASES[name] = mc.make_main(layout, int(seed[1:]), int(draw), "dev")
    return CASES[name]


def log_of(x):
    return (x.get("end_trace") or {}).get("solve_log") or x.get("solve_log") or []


def stopped(x):
    return any(e["status"] == 9 and e["step"] in TOPO and e["kind"] in ("tree", "node") for e in log_of(x))


def tset(T):
    return {tuple(C) for C in T}


def measures(name, tree, cert=None, wrong=0, x=None):
    f = case(name)
    if not laminar(tree):
        return None
    behind = sorted({i for rl in f.root_lines() for i in rl})
    right, n = mc.right_paths(tree, f)
    rb, nb = mc.right_paths(tree, f, behind)
    mast = mc.mast_metrics(tree, f)["mast_distance"]
    true = tset(f.truth()[0])
    got = tset(tree)
    x = x or {}
    hourly = x.get("hourly") or []
    return dict(group="M" if f.der else "A", right=right, n=n, rb=rb, nb=nb, kept=n-mast,
                found=sum(tuple(rl) in got for rl in f.root_lines()), cabs=len(f.root_lines()),
                cert=cert, extra=len(got-true), exact=int(got == true), wrong=wrong, tree=got,
                stopped=stopped(x) if x else False, minutes=x.get("seconds", 0)/60,
                cny=float(x.get("cost") or 0.), homes=int(x.get("homes") or 0),
                kwh=float(x.get("kwh_delivered", x.get("kwh")) or 0.),
                ohours=sum(1 for e in hourly if e.get("order")), switches=sum(1 for e in hourly if e.get("asked")))


def rows(path):
    return [json.loads(l) for l in open(path, encoding="utf-8") if l.strip()]


ARMS, ENDS, RAW = {}, {}, {}
for spec in A.arm:
    lab, x5 = spec[0], spec[1]
    RAW[lab] = {r["feeder"]: r for r in rows(x5)}
    ENDS[lab] = json.load(open(spec[2])) if len(spec) > 2 and Path(spec[2]).exists() else None
LABS = list(RAW)

POINTS = {}           # point -> label -> case -> measures
for lab in LABS:
    st, dy, en = {}, {}, {}
    for c, r in RAW[lab].items():
        S = r["splits"]["1"]
        s = S["start"]
        st[c] = measures(c, s["tree"], sum(map(bool, s.get("certified") or [])), s.get("wrong") or 0,
                         dict(s, seconds=0))
        d = S["days"][0]
        dy[c] = measures(c, d["tree"], sum(map(bool, d.get("certified") or [])), d.get("wrong") or 0,
                         dict(d, seconds=S["seconds"]))
        E = (ENDS[lab] or {}).get(c)
        if E:
            o = (E.get("outcomes") or {}).get("D")
            lc = E.get("logged_certs") or {}
            cert = o[1]["certified"] if o else lc.get("certified")
            wrong = o[1]["full_wrong"] if o else None          # None: the logged tree's (the day's full check)
            m = measures(c, E["trees"]["D"], cert, wrong or 0)
            m.update(minutes=E["seconds"]/60, path=E["why"]["D"]["path"], first=E["first"]["status"],
                     same_as_day=tset(E["trees"]["D"]) == tset(d["tree"]), full_wrong=wrong,
                     agrees=E["meas"]["D"]["kept"] == m["kept"])
            en[c] = m
    POINTS.setdefault("5 + 0 start", {})[lab] = st
    POINTS.setdefault("5 + 1, the day's own end (VAL0's; diagnostic)", {})[lab] = dy
    if en:
        POINTS.setdefault("5 + 1, D's day end (registered)", {})[lab] = en

SUMK = ("right", "n", "rb", "nb", "kept", "found", "cabs", "extra", "exact", "cny", "kwh", "homes", "ohours", "switches")


def summary(ms):
    t = defaultdict(float)
    for m in ms.values():
        for k in SUMK:
            t[k] += m[k]
            t[m["group"]+k] += m[k]
    certs = [m["cert"] for m in ms.values() if m["cert"] is not None]
    t["cert"] = sum(certs) if certs else None
    t["wrong"] = sum(m["wrong"] for m in ms.values())
    t["stopped"] = sum(m["stopped"] for m in ms.values())
    mins = [m["minutes"] for m in ms.values()]
    t["mmean"], t["mmax"] = (sum(mins)/len(mins), max(mins)) if mins else (0, 0)
    t["cases"] = len(ms)
    return t


def sign_p(k, n):
    return sum(math.comb(n, j) for j in range(k, n+1))/2**n if n else 1.


def pct(a, b):
    return f"{100*a/b:.1f}" if b else "-"


def short(c):
    p = c.split("_")
    return f"{p[3]}_{p[4]}"


def paired(A_, R_):
    both = [c for c in R_ if c in A_]
    w = sum(A_[c]["kept"] > R_[c]["kept"] for c in both)
    l = sum(A_[c]["kept"] < R_[c]["kept"] for c in both)
    return w, l, len(both)-w-l, sum(A_[c]["kept"]-R_[c]["kept"] for c in both), both


def criteria(A_, R_, ncase=16):
    w, l, e, net, both = paired(A_, R_)
    ta, tr = summary({c: A_[c] for c in both}), summary({c: R_[c] for c in both})
    n = sum(R_[c]["n"] for c in both)
    d = lambda k: 100*(ta[k[0]]/ta[k[1]]-tr[k[0]]/tr[k[1]]) if ta[k[1]] and tr[k[1]] else 0.
    out = [("MAST", net >= -0.005*n and l <= w+2, f"{net:+d} of {n}, better {w} / worse {l}"),
           ("right paths", d(("right", "n")) >= -1.0, f"{d(('right', 'n')):+.1f} pt"),
           ("behind cabinets", d(("rb", "nb")) >= -1.0, f"{d(('rb', 'nb')):+.1f} pt"),
           ("exact trees", ta["exact"] >= tr["exact"]-2, f"{int(ta['exact']-tr['exact']):+d}"),
           ("false lines", ta["extra"] <= tr["extra"]+3, f"{int(ta['extra']-tr['extra']):+d}"),
           ("cabinet lines", ta["found"] >= tr["found"]-1, f"{int(ta['found']-tr['found']):+d}"),
           ("certified", (ta["cert"] or 0) >= (tr["cert"] or 0)-1, f"{int((ta['cert'] or 0)-(tr['cert'] or 0)):+d}"),
           ("wrong cert. (rows)", ta["wrong"] <= tr["wrong"], f"{int(ta['wrong'])} against {int(tr['wrong'])}"),
           ("search-stopped", ta["stopped"] <= tr["stopped"]+2, f"{int(ta['stopped'])} against {int(tr['stopped'])}"),
           ("complete", len(A_) == len(R_) == ncase, f"{len(A_)} and {len(R_)} of {ncase}")]
    return out, all(p for _, p, _ in out) and net > 0 and w > l


print(f"# OPT vs D, seed 81 (16 cases): 5 + 0 and 5 + 1\n")
print("Arms: " + "; ".join(f"{lab}: {len(RAW[lab])} day rows, day end {'yes' if ENDS[lab] else 'not yet'}"
                           for lab in LABS) + "\n")
for pt, by in POINTS.items():
    print(f"## {pt}\n")
    ref = by.get(A.ref)
    print("| arm | cases | MAST A / M / all % | net kept meters vs D | better / worse / equal | p (worse) | exact trees "
          "| right paths % | behind cabinets % | cabinet lines found / all | false lines | certified | wrong cert. "
          "| search-stopped |")
    print("| --- | ---: | --- | ---: | --- | ---: | ---: | ---: | ---: | --- | ---: | ---: | ---: | ---: |")
    for lab, ms in by.items():
        t = summary(ms)
        isr = lab == A.ref or ref is None
        w, l, e, net, _ = paired(ms, ref) if not isr else (0, 0, 0, 0, [])
        print(f"| {lab} | {t['cases']} | {pct(t['Akept'], t['An'])} / {pct(t['Mkept'], t['Mn'])} / "
              f"{pct(t['kept'], t['n'])} ({int(t['kept'])}/{int(t['n'])}) | {'-' if isr else f'{net:+d}'} | "
              f"{'-' if isr else f'{w} / {l} / {e}'} | {'-' if isr else f'{sign_p(l, w+l):.3g}'} | {int(t['exact'])} | "
              f"{pct(t['right'], t['n'])} | {pct(t['rb'], t['nb'])} | {int(t['found'])} / {int(t['cabs'])} | "
              f"{int(t['extra'])} | {'N/A' if t['cert'] is None else int(t['cert'])} | {int(t['wrong'])} | "
              f"{int(t['stopped'])} |")
    if ref is not None and len(by) > 1:
        print("\nR1's criteria against D:\n")
        for lab, ms in by.items():
            if lab == A.ref:
                continue
            out, better = criteria(ms, ref)
            print(f"- {lab}: comparable **{'yes' if all(p for _, p, _ in out) else 'no'}**, better "
                  f"{'yes' if better else 'no'}; " + "; ".join(f"{n_} {'pass' if p else '**FAIL**'} ({s})"
                                                              for n_, p, s in out))
        diff = [c for c in ref if any(by[l].get(c) and by[l][c]["kept"] != ref[c]["kept"] for l in by if l != A.ref)]
        same = sum(all(by[l].get(c) and by[l][c]["tree"] == ref[c]["tree"] for l in by) for c in ref)
        print(f"\nIdentical trees in every arm: {same} of {len(ref)}. Cases whose MAST differs: "
              + (", ".join(f"{short(c)} ({' / '.join(str(by[l][c]['kept']) if c in by[l] else '-' for l in by)} of "
                           f"{ref[c]['n']})" for c in diff) or "none") + "\n")
    else:
        print()

day = "5 + 1, the day's own end (VAL0's; diagnostic)"
print("## Probing cost and runtime (the 5 + 1 day)\n")
print("| arm | CNY a day: mean / total | order hours | kWh delivered | homes | leader switches | minutes a day: mean / max |")
print("| --- | --- | ---: | ---: | ---: | ---: | --- |")
for lab, ms in POINTS[day].items():
    t = summary(ms)
    k = t["cases"] or 1
    print(f"| {lab} | {t['cny']/k:.0f} / {t['cny']:.0f} | {int(t['ohours'])} | {t['kwh']:.0f} | {int(t['homes'])} | "
          f"{int(t['switches'])} | {t['mmean']:.1f} / {t['mmax']:.1f} |")
end = "5 + 1, D's day end (registered)"
if end in POINTS:
    print("\n## D's day end: path, runtime, agreement with the logged measures\n")
    print("| arm | kept path N / L | same tree as the day's own end | first tree proved | minutes: mean / max | "
          "full check: certified wrong (trees other than the day's) | my MAST = the end file's |")
    print("| --- | --- | ---: | ---: | --- | --- | ---: |")
    for lab, ms in POINTS[end].items():
        t = summary(ms)
        pc = Counter(m["path"] for m in ms.values())
        fw = [m["full_wrong"] for m in ms.values() if m["full_wrong"] is not None]
        print(f"| {lab} | {pc['N']} / {pc['L']} | {sum(m['same_as_day'] for m in ms.values())} | "
              f"{sum(m['first'] == 2 for m in ms.values())} of {len(ms)} | {t['mmean']:.1f} / {t['mmax']:.1f} | "
              f"{sum(fw)} on {len(fw)} trees | {sum(m['agrees'] for m in ms.values())} of {len(ms)} |")

print("\n## Case by case (MAST kept meters: start / day's own end / D's day end)\n")
refd = POINTS[day][A.ref] if A.ref in POINTS[day] else POINTS[day][LABS[0]]
print("| case | n | " + " | ".join(LABS) + " |")
print("| --- | ---: |" + " --- |"*len(LABS))
for c in sorted(refd, key=lambda c: (refd[c]["group"], c)):
    cells = []
    for lab in LABS:
        v = [str(POINTS[p][lab][c]["kept"]) if lab in POINTS[p] and c in POINTS[p][lab] else "-" for p in POINTS]
        cells.append(" / ".join(v))
    print(f"| {short(c)} | {refd[c]['n']} | " + " | ".join(cells) + " |")

print("\n## Solver check (the probing day's logged solves: start and day end traces)\n")
print("| arm | where | step | kind | solves | proved | stopped | stopped gap in H: max | stopped with gap >= m |")
print("| --- | --- | --- | --- | ---: | ---: | ---: | --- | ---: |")
for lab in LABS:
    for where in ("start", "day"):
        agg = defaultdict(list)
        for c, r in RAW[lab].items():
            S = r["splits"]["1"]
            x = S["start"] if where == "start" else S["days"][0]
            for e in log_of(x):
                agg[(e["step"], e["kind"])].append(e)
        for (step, kind), es in sorted(agg.items(), key=lambda kv: (kv[0][0] not in TOPO, kv[0])):
            st = Counter(e["status"] for e in es)
            gaps = sorted(e["gap"] for e in es if e["status"] == 9 and e.get("gap") is not None)
            if step in TOPO or st[9]:
                print(f"| {lab} | {where} | {step} | {kind} | {len(es)} | {st[2]} | {st[9]} | "
                      + (f"{gaps[-1]:.2f}" if gaps else "-") + f" | {sum(g >= M for g in gaps)} |")
