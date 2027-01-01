"""Is every reported 5+1 and later result the DUAL tree of a day that ran with its study's settings? Every probing day of the run archive. No search.

    python -B check_ends.py RUNS FACTS OUT.json [KEPT]      RUNS: the run archive; FACTS: ../certificates/facts.py's files; KEPT: the folder with adopted.json
                                                            needs ptid/method/mast.py on the path (the accuracy measure), and .. for validation/; no case code

The day end DUAL (leader_fixed.py --dual): two last searches with PROP's settings (arm WGT, 3600 s a problem), one from new trees (N), one from the day's final Leader (L); the tree with the lower score H is the result D.
A tree without any shared line is a tree. For every day:
  1 every recorded setting is exactly the one of its group (../validation/settings.py): battery model, cap, offers, weights, kappa, limits, penalty, solver limits, switches, code; adopted and earlier settings are never in one study
  2 both searches are there with a tree, the limits are PROP's, and the end repeats the day's own (`ok_a`)
  3 D is the tree of the search with the lower full-precision H, by the rule of the method itself (a tie within 1e-9: N; ../validation/dual.py), and neither the final Leader nor the day's own end stands in its place
  4 its sums of money and energy agree, and no order is above the cap it logged (../validation/economics.py)
  5 the accuracy of D, measured here again, is the one in the table's record
A record without a day, a day without a record (but for the groups in UNREPORTED, which no table of the package uses yet), or any difference is an error."""

import json
import re
import sys
from collections import defaultdict
from pathlib import Path

from ptid.method.mast import metrics
from ptid.method.sets import canonical

from validation import dual, economics, settings

UNREPORTED = {"CLO": "seed 81 again, earlier settings: a repeat, superseded"}          # checked like the others; TRN has no day of its own
VALUE = {"5+1 value x1/4": "PROP psi5000", "5+1 value x4": "PROP psi80000"}
load = lambda p: json.loads(Path(p).read_text(encoding="utf-8"))
tree = lambda T: canonical(tuple(C) for C in T)


def ends(runs):
    """{(study, case, days before + probing days, rule, repetition): the day's end}, {study: its settings}, and what is wrong with the days' settings, results or sums"""
    E, V, bad = {}, defaultdict(set), []
    for g, job, method, rep, psi, case, row, e in settings.days(runs):
        study, (S, day) = settings.STUDY[g], (row["splits"]["1"], row["splits"]["1"]["days"][0])
        chain = re.search(r"_(\d+)p(\d+)$", job)
        m = re.match(r"[a-z]+(\d+)_", job) if g[:3] == "EDM" else None
        k = (study, case, "+".join(chain.groups()) if chain else f"5+{m[1]}" if m else "5+1", method if psi is None else f"PROP {psi}", rep)
        if k in E:
            bad.append(f"{' '.join(map(str, k))}: two days ({g} {job})")
            continue
        E[k] = e
        before, probing = map(int, k[2].split("+"))
        if S["hours"] != 24*(before+probing):
            bad.append(f"{' '.join(map(str, k))}: {S['hours']} hours")
        try:
            V[study].add(settings.check_day(row, g, method, case, rep, psi)["settings"])
            settings.check_end(e, row, f"{g} {job}")
            dual.check(e, f"{g} {job}")
            cap = economics.adopted_cap(economics.customers(case)) if settings.GROUPS[g]["settings"] == "adopted" else economics.logged_cap(day["hourly"])
            bad += [f"{g} {job} {case}: {x}" for x in economics.problems(day, cap)]
        except (settings.Refused, dual.Wrong, ValueError) as x:
            bad.append(str(x))
    return E, V, bad


def records(runs, kept):
    """Every accuracy that a table reports for a day: (key of `ends`, customers kept, what holds it)."""
    for r in load(runs/"PAPER/paper_data.json"):
        p, m = r["point"], r["method"]
        if not re.match(r"5\+[1-9]", p) or "data" in p:                     # "data": other methods on a day's readings (P2.1), no day end
            continue
        g = dict(other="LAY", real="EDM" if p[2] in "23" else "EDP", value="PSI").get(p.split(" ")[1] if " " in p else "", "P13")
        if g == "PSI":
            m = {"x1/4": "PROP psi5000", "x4": "PROP psi80000"}[p.split(" ")[2]]
        yield (g, r["case"], p.split(" ")[0], m, r["rep"]), r["kept"], "paper_data.json"
    for r in load(kept/"adopted.json")["records"]:
        m = {"PSN81": VALUE, "PSN8286": VALUE}.get(r["group"], {}).get(r["point"], r["method"])
        yield (settings.STUDY[r["group"]], r["case"], r["point"].split(" ")[0], m, r["rep"]), r["kept"], "adopted.json"
    for r in load(runs/"SF/read_all.json")["records"]:
        if r["point"] == "5+1":
            yield ("SFM", f"main_edp_feeder_{r['layout']}_{r['case']}_n{r['n']}_s81", "5+1", r["method"], 1), r["kept"], "SF/read_all.json"
    for s, kind in (("X2M", "S2M"), ("X3M", "S3M")):
        for c in load(runs/s/"read.json"):
            for m in ("NOORD 5+1", "PROP 5+1"):
                yield (s, f"main_edp_feeder_{c['feeder']}{kind}_{c['case']}_n{c[m]['n']}_s81", "5+1", m.split(" ")[0], 1), c[m]["kept"], f"{s}/read.json"
    for s in ("LONG", "LONGS"):
        p = runs/s/"read.json"
        for r in load(p)["records"] if p.exists() else ():
            if r["k"]:
                yield ("X3M" if (r["X"], r["k"]) == (5, 1) else "LONG" if r.get("scenario") == 0 else s, f"main_edp_feeder_{r['feeder']}S3M_{r.get('scenario', 0)}_n{r['n']}_s81", f"{r['X']}+{r['k']}", r["method"], 1), r["kept"], f"{s}/read.json"


def main(runs, facts, out, kept=None):
    runs = Path(runs)
    F = {k: v for n in ("main", "real", "screened") for k, v in load(Path(facts)/f"{n}.json").items()}
    (E, V, bad), T, seen, size = ends(runs), defaultdict(lambda: defaultdict(int)), set(), {}
    bad += [f"{g}: {sorted(v)} settings in one study" for g, v in V.items() if len(v) != 1]
    for k, e in E.items():
        t, w = T[k[0]], e["why"]["D"]
        t["days"] += 1
        D, N, L, own, leader = (tree(e["trees"][q]) for q in ("D", "N:every", "L:every", "logged", "L0"))
        path = w["path"]                                                   # checked in `ends`
        for q, v in (("N", path == "N" and N != L), ("L", path == "L" and N != L), ("same", N == L), ("other than the final Leader", D != leader), ("other than the day's own end", D != own)):
            t[q] += bool(v)
        f = F[k[1]]
        size[k] = metrics(D, canonical(tuple(C) for C in f["truth"]), f["n"])["mast_size"]
    R = 0
    for k, v, source in records(runs, Path(kept) if kept else runs/"EVID"):
        R += 1
        if k not in size:
            bad.append(f"{' '.join(map(str, k))}: in {source}, but no day end")
        elif size[k] != v:
            bad.append(f"{' '.join(map(str, k))}: {v} customers in {source}, {size[k]} in the DUAL tree")
        seen.add(k)
        T[k[0]]["records"] += 1
    bad += [f"{' '.join(map(str, k))}: a day that no record reports" for k in size if k not in seen and k[0] not in UNREPORTED]
    q = ("days", "records", "same", "N", "L", "other than the final Leader", "other than the day's own end")
    print("| study | days | records checked | both searches the same tree | kept: from new trees | kept: from the Leader | result other than the final Leader | other than the day's own end | probing settings |\n|---|"+"---:|"*7+"---|")
    for g, t in T.items():
        print(f"| {g} | "+" | ".join(str(t[z]) for z in q)+f" | {' and '.join(sorted(V[g]))}{'; not reported yet: '+UNREPORTED[g] if g in UNREPORTED else ''} |")
    print(f"| **all** | "+" | ".join(str(sum(t[z] for t in T.values())) for z in q)+" | |")
    Path(out).write_text(json.dumps(dict(studies={g: dict({z: t[z] for z in q}, settings=" and ".join(sorted(V[g])), reported=g not in UNREPORTED) for g, t in T.items()}, days=len(E), records=R, errors=bad), indent=1)+"\n", encoding="utf-8", newline="\n")
    print("DAY ENDS PASSED" if not bad else f"{len(bad)} ERRORS", len(E), "days", R, "records")
    print("\n".join(bad[:20]))
    return bool(bad)


if __name__ == "__main__":
    sys.exit(main(*sys.argv[1:]))
