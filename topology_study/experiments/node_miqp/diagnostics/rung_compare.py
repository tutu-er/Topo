"""Arms side by side on a probing rung (2026-12-11, phase L: XSF against X240 at 5 + 0 and 5 + 1; arm_compare.py does
the same for Algorithm 1's rows). For each arm, its rung rows (day_replay: split 1's start and day) and optionally its
starts rows (the start's minutes) and its (x + 1) + 0 rows (main_cases run). Per case and pooled by set (A: homes, M:
microgrid PCCs) at each side (start = x + 0, day = x + 1): MAST accuracy first (ladder_accuracy.score), meters with the
right path, the same behind cabinet lines, cabinet lines found / certified, wrong certificates, extra lines, minutes
(start: the starts rows' seconds; day: the rung rows' seconds; together for the rung); at the day also CNY committed,
hours with an order and questions asked. Then paired sign tests between the arms (MAST, cabinet lines found) at each
side, and each arm's x + 1 against its own (x + 1) + 0 (the user, 2026-12-04: a probing day is judged against the
passive day it replaces).
Run from topology_study:
    python -B experiments/node_miqp/diagnostics/rung_compare.py ARM=ROWS[,ROWS...] ARM=ROWS[,...]
        [--starts ARM=ROWS[,...] ...] [--passive ARM=ROWS[,...] ...] [--cases]
--cases prints every case where the arms differ at a side."""
import json
import sys
from collections import defaultdict
from math import comb

sys.path.insert(0, __file__.rsplit("/", 1)[0].rsplit("\\", 1)[0])
from ladder_accuracy import feeder_of, score  # noqa: E402
from ptid.method.sets import laminar  # noqa: E402
from ptid.runs import main_cases as mc  # noqa: E402


def spec(arg):
    arm, paths = arg.split("=", 1)
    return arm, paths.split(",")


def rows(paths):
    for p in paths:
        for line in open(p):
            yield json.loads(line)


args = sys.argv[1:]
show_cases = "--cases" in args
args = [a for a in args if a != "--cases"]
rung, starts, passive, mode = {}, defaultdict(dict), defaultdict(dict), "rung"
for a in args:
    if a in ("--starts", "--passive"):
        mode = a[2:]
        continue
    arm, paths = spec(a)
    if mode == "rung":
        rung[arm] = {r["feeder"]: r for r in rows(paths) if "splits" in r}
    elif mode == "starts":
        starts[arm] = {r["feeder"]: r["splits"]["1"].get("seconds", 0) for r in rows(paths) if "splits" in r}
    else:
        passive[arm] = {r["feeder"]["name"]: r["arms"][mc.proposed_arm(r["arms"])] for r in rows(paths) if "arms" in r}
arms = list(rung)
cases = sorted(set.intersection(*(set(v) for v in rung.values())))
only = sorted(set.union(*(set(v) for v in rung.values())) - set(cases))
sign_p = lambda w, l: sum(comb(w+l, k) for k in range(w, w+l+1))/2**(w+l) if w+l else 1.

per = defaultdict(dict)        # (case, arm) -> side -> measures
abandoned = []
for name in cases:
    f = feeder_of(name)
    for arm in arms:
        S = rung[arm][name]["splits"]["1"]
        sides = {"start": S["start"], "day": S["days"][0] if S["days"] else None}
        if any(d is not None and not laminar(d["tree"]) for d in sides.values()):
            abandoned.append(f"{name} {arm}")
            continue
        for side, d in sides.items():
            if d is None:
                continue
            m = score(f, d)
            m["minutes"] = (starts[arm].get(name, 0) if side == "start" else S.get("seconds", 0))/60
            if side == "day":
                m.update(cny=d.get("cost", 0), hours=d.get("hours", 0), asks=(d.get("targets") or {}).get("asks", 0) or 0)
            per[name, arm][side] = m
        if name in passive.get(arm, {}):
            x = passive[arm][name]
            per[name, arm]["passive"] = dict(mast=f.n-mc.mast_metrics(x["tree"], f)["mast_distance"], n=f.n)

print(f"cases on every arm: {len(cases)}; on some arms only: {len(only)}; abandoned (crossing): {', '.join(abandoned) or 'none'}")
for side, title in (("start", "x + 0, the rung's start"), ("day", "x + 1, after the probing day")):
    for group in ("A", "M", "all"):
        names = [n for n in cases if group == "all" or ("M" if feeder_of(n).der else "A") == group]
        print(f"\n{title}, {group}: | arm | cases | MAST accuracy | right path | behind cabinets | cabinet lines found / "
              "certified | wrong certificates | extra lines | mean minutes" + (" (start + day)" if side == "day" else "")
              + (" | CNY a day | hours ordered | questions asked |" if side == "day" else " |"))
        print("| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |" + (" ---: | ---: | ---: |" if side == "day" else ""))
        for arm in arms:
            M = [per[n, arm][side] for n in names if side in per[n, arm]]
            if not M:
                continue
            t = lambda k: sum(m[k] or 0 for m in M)
            mins = t("minutes") + (sum(per[n, arm]["start"]["minutes"] for n in names if side in per[n, arm]) if side == "day" else 0)
            line = (f"| {arm} | {len(M)} | {100*t('mast')/t('n'):.1f}% | {100*t('right')/t('n'):.1f}% | "
                    f"{100*t('right_b')/max(t('nb'), 1):.1f}% | {t('found')} / {t('cert')} of {t('lines')} | {t('wrong')} | "
                    f"{t('extra')} | {mins/len(M):.1f} |")
            if side == "day":
                line += f" {t('cny')/len(M):.0f} | {t('hours')/len(M):.1f} | {t('asks')/len(M):.1f} |"
            print(line)

print("\nPaired sign tests (wins / losses / ties of the first arm over the cases both ran; one-sided p for the first arm):")
print("| side | first arm | second arm | MAST accuracy | p | cabinet lines found | p |")
print("| --- | --- | --- | ---: | ---: | ---: | ---: |")
for side in ("start", "day"):
    for i, a in enumerate(arms):
        for b in arms[i+1:]:
            c = {"mast": [0, 0, 0], "found": [0, 0, 0]}
            for n in cases:
                if side in per[n, a] and side in per[n, b]:
                    for k in c:
                        x, y = per[n, b][side][k], per[n, a][side][k]
                        c[k][0 if x > y else 1 if x < y else 2] += 1
            print(f"| {side} | {b} | {a} | " + " | ".join(f"{'/'.join(map(str, c[k]))} | {sign_p(*c[k][:2]):.3g}"
                                                      for k in ("mast", "found")) + " |")

if passive:
    print("\nx + 1 against the arm's own (x + 1) + 0, MAST accuracy (better / worse / equal for x + 1):")
    print("| arm | cases | (x + 1) + 0 | x + 1 | better / worse / equal | p |")
    print("| --- | ---: | ---: | ---: | --- | ---: |")
    for arm in arms:
        P = [(per[n, arm]["passive"], per[n, arm]["day"]) for n in cases if "passive" in per[n, arm] and "day" in per[n, arm]]
        if not P:
            continue
        c = [sum(d["mast"] > p["mast"] for p, d in P), sum(d["mast"] < p["mast"] for p, d in P),
             sum(d["mast"] == p["mast"] for p, d in P)]
        n_ = sum(p["n"] for p, _ in P)
        print(f"| {arm} | {len(P)} | {100*sum(p['mast'] for p, _ in P)/n_:.1f}% | {100*sum(d['mast'] for _, d in P)/n_:.1f}% | "
              f"{c[0]} / {c[1]} / {c[2]} | {sign_p(c[0], c[1]):.3g} |")

if show_cases:
    print("\nCases where the arms differ (MAST kept of n, cabinet lines found, wrong certificates, extra lines):")
    for side in ("start", "day"):
        for n in cases:
            M = {a: per[n, a].get(side) for a in arms}
            if None in M.values():
                continue
            keys = lambda m: (m["mast"], m["found"], m["wrong"], m["extra"])
            if len({keys(m) for m in M.values()}) > 1:
                short = n.replace("main_edp_dev_", "")
                print(f"  {side} {short}: " + "; ".join(f"{a} MAST {m['mast']}/{m['n']}, cab {m['found']}, wrong {m['wrong']}, "
                                                       f"x{m['extra']}" for a, m in M.items()))
