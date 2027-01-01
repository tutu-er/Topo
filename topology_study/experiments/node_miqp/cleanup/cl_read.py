"""CL81's reading (PLAN_CL81.md), written before any result.
    PTID_PENALTY=p2 PYTHONPATH=<d10a7409>:<its diagnostics>:paper/scripts:remaining:cleanup python -B cl_read.py RUNS PAPER OUT.json"""
import json
import sys
from pathlib import Path

import collect as C
import lib as L
import plan
import readout as R

SLACK = 5                      # meters: 0.5 points of 996


def tolerant(name, tree, base=C.measures):
    """collect.measures, but a TRUE line that is no cabinet line may hold two lines because a false line lies inside it.
    collect.dual's identity (cabinet lines of the tree = found + false) then fails, although every count is right."""
    m = base(name, tree)
    if not m["split"]:
        f = C.case(name)
        got = {frozenset(L) for L in tree}
        truth, roots = {frozenset(L) for L in f.truth()[0]}, {frozenset(r) for r in f.root_lines()}
        cab = C.cabinet_lines(got)
        more = (cab & truth)-roots
        if more and all(any(L < T for L in got-truth) for T in more) and roots & got <= cab and len(cab) == m["cab"]+m["false_cab"]+len(more):
            m["split"] = True
            print("note:", name, "true line holding a false line, not a cabinet line:", [sorted(T) for T in more])
    return m


def days(runs, group, tag, version, seeds=(81,)):
    D, out = Path(runs)/"PIPE"/group, []
    if not (D/"PASSED").exists():
        raise SystemExit(f"NOT READY: {group} has not passed")
    for s, x in ((s, x) for s in seeds for x in plan.MAIN):
        for k in (0, 1):
            c = plan.name(x, s, k)
            J = D/"jobs"/f"{tag}_{plan.short(c)}"
            r, = R.rows(J/"day.jsonl")
            assert r["feeder"] == c, c
            q = C.dual(R.load(J/"end.json")[c], c, "5+1", tag, day=r["splits"]["1"]["days"][0])
            assert R.cap_version(r["splits"]["1"]) == version, (c, "cap version")
            q.update(C.economics(r, R.cap_kw(c, version)))
            q["most"] = max((len(h["order"]) for h in r["splits"]["1"]["days"][0]["hourly"] if h.get("order")), default=0)
            out.append(q)
    return L.pick(out, "5+1", tag)


def reading(new, runs, slack=SLACK):
    """The registered rule. new, runs: (meters misplaced, false certificates) of the new days and of the two current runs."""
    worst = max(r[0] for r in runs), max(r[1] for r in runs)
    return "not worse" if new[0] <= worst[0]+slack and new[1] <= worst[1] else "worse"


def main(runs, paper, out):
    C.RUNS, C.measures = runs, tolerant
    X = {"stored": L.pick(L.load(paper), "5+1", "PROP", seeds=[81]), "current, again": days(runs, "CLO81", "old", 2), "new": days(runs, "CLN81", "new", 3)}
    assert all(sorted(Y) == sorted(X["stored"]) and len(Y) == 16 for Y in X.values())
    lost = lambda r: round(r["n"]-r["kept"])
    for part in L.SETS:
        Z = {k: {c: r for c, r in Y.items() if part == "A+M" or r["set"] == part} for k, Y in X.items()}
        print(f"\n{part}: | | MAST % | misplaced | right path % | behind cabinets % | F1 | cabinet lines | false lines | certified | false cert. | settled CNY | at power limit, h | solves stopped |")
        for k, Y in Z.items():
            t = L.total(Y)
            print(f"| {k} | {t['mast']:.2f} | {t['n']-t['kept']:.0f}/{t['n']:.0f} | {t['path']:.2f} | {t['behind']:.2f} | {t['F1']:.3f} | {t['cab']:.0f}/{t['cabs']:.0f} | {t['false']:.0f} | "
                  f"{t['certified']:.0f} | {t['false_cert']:.0f} | {t['settled']:.0f} | {t['at_cap']:.0f}/{t['hours']:.0f} | {t['stopped']:.0f}/{t['miqps']:.0f} |")
    print("\ncase | misplaced: stored, again, new | settled: stored, again, new | power limit: old, new | most customers in an hour: again, new")
    look = []
    for c in sorted(X["new"]):
        a, b, n = (X[k][c] for k in ("stored", "current, again", "new"))
        print(plan.short(c), "|", lost(a), lost(b), lost(n), "|", *(f"{r['settled']:.0f}" for r in (a, b, n)), "|", f"{b['all'][0]['cap_kw']:.2f} {n['all'][0]['cap_kw']:.2f}", "|",
              b["all"][0]["most"], n["all"][0]["most"])
        if lost(n) > max(lost(a), lost(b)):
            look.append(plan.short(c))
    s = lambda k: (sum(map(lost, X[k].values())), round(sum(r["false_cert"] or 0 for r in X[k].values())))
    word = reading(s("new"), (s("stored"), s("current, again")))
    print("\nlook at:", ", ".join(look) or "none")
    for k in ("stored", "current, again"):
        print(f"new less {k}: {L.show(L.pair(X['new'], X[k]))}")
    print("READING:", word)
    Path(out).write_text(json.dumps(dict(reading=word, look=look, records=X)))


def rest(runs, paper, out):
    """CL8286 (PLAN_CL8286.md): the new days of seeds 82-86 against the stored ones; then all 96 cases."""
    C.RUNS, C.measures = runs, tolerant
    new, old = days(runs, "CLN8286", "new", 3, range(82, 87)), L.pick(L.load(paper), "5+1", "PROP", seeds=range(82, 87))
    assert sorted(new) == sorted(old) and len(new) == 80
    lost = lambda r: round(r["n"]-r["kept"])
    s = lambda Y: (sum(map(lost, Y.values())), round(sum(r["false_cert"] or 0 for r in Y.values())))
    new96, old96 = {**new, **days(runs, "CLN81", "new", 3)}, {**old, **L.pick(L.load(paper), "5+1", "PROP", seeds=[81])}
    for title, N, O in (("seeds 82-86", new, old), ("seeds 81-86", new96, old96)):
        print(f"\n== {title}: | MAST % | misplaced | right path % | behind cabinets % | F1 | cabinet lines | false lines | certified | false cert. | settled CNY | at power limit, h | most customers | solves stopped |")
        for part in L.SETS:
            Z = [{c: r for c, r in Y.items() if part == "A+M" or r["set"] == part} for Y in (O, N)]
            for k, Y in zip(("stored", "new"), Z):
                t = L.total(Y)
                print(f"| {part} {k} | {t['mast']:.2f} | {t['n']-t['kept']:.0f}/{t['n']:.0f} | {t['path']:.2f} | {t['behind']:.2f} | {t['F1']:.3f} | {t['cab']:.0f}/{t['cabs']:.0f} | {t['false']:.0f} | "
                      f"{t['certified']:.0f} | {t['false_cert']:.0f} | {t['settled']:.0f} | {t['at_cap']:.0f}/{t['hours']:.0f} | {max(r['all'][0].get('most', 0) for r in Y.values())} | {t['stopped']:.0f}/{t['miqps']:.0f} |")
            print(f"  {part} new less stored: {L.show(L.pair(Z[1], Z[0]))}")
    diff = {plan.short(c): (lost(old[c]), lost(new[c])) for c in sorted(new) if lost(new[c]) != lost(old[c])}
    print("\nmisplaced, stored -> new, where they differ:", diff)
    print("look at (3 or more worse):", [c for c, (a, b) in diff.items() if b >= a+3] or "none")
    word = reading(s(new), (s(old),), 25)
    print("READING:", word)
    Path(out).write_text(json.dumps(dict(reading=word, diff=diff, new=new, stored=old)))


if __name__ == "__main__":
    rest(*sys.argv[2:]) if sys.argv[1] == "rest" else main(*sys.argv[1:])
