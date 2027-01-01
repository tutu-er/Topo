"""The probing days with the settings adopted on 2026-12-28 (hour's cap 0.2 kW a customer, rounded to whole kW, at least 1; no customer limit, no budgets; code d10a7409), measured like the paper's records. No search.

    python -B adopted.py RUNS OUT.json      groups CLN81, CLN8286 (PROP) and BMK81, BMK8286 (RAND-H 5, RAND-F 2, EXC 1); a group that has not passed is left out and named

Needs the case code fbe496d, remaining/, paper/scripts and .. (validation/) on the path. One record a day: collect.dual (accuracy, lines, certificates of the DUAL tree) and collect.economics. Every recorded setting, the day end's choice
and the cap of every day are checked first (validation/); the benchmarks logged their cap, PROP's days did not: theirs is the same function of the same case."""

import json
import sys
from pathlib import Path

import collect as C
import plan
import readout as R
from validation import dual, economics, settings

RULES = {"RAND-H": 5, "RAND-F": 2, "EXC": 1}
plain = C.measures


def measures(name, tree):
    """collect.measures. A true line that is no junction line of the truth may hold two lines when a false line lies inside it; collect's identity (junction lines of the tree = found + false) then does not hold although every
    count is right, and it is excused."""
    m = plain(name, tree)
    if not m["split"]:
        f = C.case(name)
        got, truth, roots = {frozenset(L) for L in tree}, {frozenset(L) for L in f.truth()[0]}, {frozenset(r) for r in f.root_lines()}
        J = C.cabinet_lines(got)
        more = (J & truth)-roots
        if more and all(any(L < T for L in got-truth) for T in more) and roots & got <= J and len(J) == m["cab"]+m["false_cab"]+len(more):
            m["split"] = True
    return m


def day(D, job, name, method, rep):
    """The record of one day. D: the group's folder."""
    r, = R.rows(D/"jobs"/job/"day.jsonl")
    S, end = r["splits"]["1"], R.load(D/"jobs"/job/"end.json")[name]
    H = S["days"][0]["hourly"]
    assert r["feeder"] == name and len(H) == 24
    assert settings.check_day(r, D.name, method, name, rep)["settings"] == "adopted", job
    settings.check_end(end, r, job)
    dual.check(end, job)
    cap = economics.adopted_cap(C.case(name).n)
    assert economics.logged_cap(H) in (None, cap) and (method == "PROP" or economics.logged_cap(H) == cap), f"{job}: another cap"
    assert not economics.problems(S["days"][0], cap), f"{job}: {economics.problems(S['days'][0], cap)}"
    q = C.dual(end, name, "5+1", method, rep, day=S["days"][0])
    q.update(C.economics(r, cap), most=max((len(h["order"]) for h in H if h.get("order")), default=0))
    if method != "PROP":
        q["spend_ratio"] = S["days"][0]["settled"]/S["baseline"]["plan_cny"]
    return q


def main(runs, out):
    C.RUNS, C.measures = runs, measures
    Z, waiting = [], []
    for g, seeds in (("CLN81", [81]), ("CLN8286", range(82, 87)), ("BMK81", [81]), ("BMK8286", range(82, 87))):
        D = Path(runs)/"PIPE"/g
        if not (D/"PASSED").exists():
            waiting.append(g)
            continue
        for x in plan.MAIN:
            for s in seeds:
                for k in (0, 1):
                    c = plan.name(x, s, k)
                    for m, n in ({"PROP": 1} if g[0] == "C" else RULES).items():
                        Z += [dict(day(D, f"{'new' if m == 'PROP' else m+str(i)}_{plan.short(c)}", c, m, i), group=g) for i in range(1, n+1)]
        print(g, len(Z), flush=True)
    Path(out).write_text(json.dumps(dict(records=Z, waiting=waiting)), encoding="utf-8", newline="\n")
    print(len(Z), "days; not finished:", *waiting or ["none"])


if __name__ == "__main__":
    main(*sys.argv[1:3])
