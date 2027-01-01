"""The probing days with the settings adopted on 2026-12-28 (hour's cap 0.2 kW a customer, rounded to whole kW, at least 1; no customer limit, no budgets; code d10a7409), measured like the paper's records. No search.

    python -B adopted.py RUNS OUT.json      groups CLN81, CLN8286 (PROP), BMK81, BMK8286 (RAND-H 5, RAND-F 2, EXC 1), LYN81, LYN8286 (PROP on four other layouts)
                                        and PSN81, PSN8286 (PROP with a quarter and four times its value); a group that has not passed is left out and named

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
VALUES = {"psi5000": "5+1 value x1/4", "psi80000": "5+1 value x4"}
DAY = ("settled", "committed", "kwh", "kwh_delivered", "hours", "orders", "users", "up", "down", "cap_kw", "at_cap", "util", "at_twelve", "short", "over", "accepted", "violations", "at_limit", "stop", "exc_status", "order_status",
       "order_gaps", "leader_changes", "spent_after", "open_start", "open_last", "hourly_cost", "day_seconds")          # what is kept of collect.economics: named, so a field added there does not change this package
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


def day(D, job, name, method, rep, point="5+1", psi=None):
    """The record of one day. D: the group's folder; psi: a key of VALUES for another money value of the evidence."""
    r, = R.rows(D/"jobs"/job/"day.jsonl")
    S, end = r["splits"]["1"], R.load(D/"jobs"/job/"end.json")[name]
    H = S["days"][0]["hourly"]
    assert r["feeder"] == name and len(H) == 24
    assert settings.check_day(r, D.name, method, name, rep, psi)["settings"] == "adopted", job
    settings.check_end(end, r, job)
    dual.check(end, job)
    cap = economics.adopted_cap(C.case(name).n)
    assert economics.logged_cap(H) in (None, cap) and (method == "PROP" or economics.logged_cap(H) == cap), f"{job}: another cap"
    assert not economics.problems(S["days"][0], cap), f"{job}: {economics.problems(S['days'][0], cap)}"
    q = C.dual(end, name, point, method, rep, day=S["days"][0])
    e = C.economics(r, cap)
    q.update({k: e[k] for k in DAY}, most=max((len(h["order"]) for h in H if h.get("order")), default=0))
    if method != "PROP":
        q["spend_ratio"] = S["days"][0]["settled"]/S["baseline"]["plan_cny"]
    return q


def main(runs, out):
    C.RUNS, C.measures = runs, measures
    Z, waiting = [], []
    for g, seeds in ((k+p, s) for k in ("CLN", "BMK", "LYN", "PSN") for p, s in (("81", [81]), ("8286", range(82, 87)))):
        D = Path(runs)/"PIPE"/g
        if not (D/"PASSED").exists():
            waiting.append(g)
            continue
        for x in plan.OTHER if g[:3] == "LYN" else plan.MAIN:
            for s in seeds:
                for k in (0, 1):
                    c = plan.name(x, s, k)
                    if g[:3] == "LYN":
                        Z.append(dict(day(D, f"proposed_{plan.short(c)}", c, "PROP", 1, "5+1 other"), group=g))
                    elif g[:3] == "PSN":
                        Z += [dict(day(D, f"{v}_{plan.short(c)}", c, "PROP", 1, p, v), group=g) for v, p in VALUES.items()]
                    else:
                        for m, n in ({"PROP": 1} if g[:3] == "CLN" else RULES).items():
                            Z += [dict(day(D, f"{'new' if m == 'PROP' else m+str(i)}_{plan.short(c)}", c, m, i), group=g) for i in range(1, n+1)]
        print(g, len(Z), flush=True)
    Path(out).write_text(json.dumps(dict(records=Z, waiting=waiting)), encoding="utf-8", newline="\n")
    print(len(Z), "days; not finished:", *waiting or ["none"])


if __name__ == "__main__":
    main(*sys.argv[1:3])
