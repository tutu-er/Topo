"""Does every reported 5+1 and later result come from the DUAL day end? Every probing day of the run archive that a table reports. No search.

    python -B check_ends.py RUNS FACTS OUT.json [KEPT]      RUNS: the run archive; FACTS: ../certificates/facts.py's files; KEPT: the folder with adopted.json
                                                            needs ptid/method/mast.py on the path (the accuracy measure), no case code

The day end DUAL (leader_fixed.py --dual): two last searches with PROP's settings (arm WGT, 3600 s a problem), one from new trees (N), one from the day's final Leader (L); the tree with the lower score H is the result D.
A tree without any shared line is a tree. For every day:
  1 both searches are there with a tree, the limits are PROP's, and the end repeats the day's own (`ok_a`)
  2 D is the tree of the search with the lower H (a tie within 0.001: N), and neither the final Leader nor the day's own end stands in its place
  3 the probing settings are those of its study: the adopted ones (cap version 3) or the earlier ones, never both in one study
  4 the accuracy of D, measured here again, is the one in the table's record
A record without a day, a day without a record, or any difference is an error."""

import json
import re
import sys
from collections import defaultdict
from pathlib import Path

from ptid.method.mast import metrics
from ptid.method.sets import canonical

LIMITS = dict(arm="WGT", node_seconds=3600., first_seconds=3600.)
GROUPS = dict(LAY81="LAY", LAY8286b="LAY", PSI81="PSI", PSI8286="PSI", CLN81="CLN", CLN8286="CLN", BMK81="BMK", BMK8286="BMK", EDP1="EDP", EDP2="EDP", EDP3="EDP", EDM1="EDM", EDM2="EDM",
              SFM1="SFM", SFM2="SFM", SFM2b="SFM", X2M="X2M", X3MA="X3M", X3MB="X3M", LONG5="LONG", LONG10="LONG", LONGS2="LONGS", LONGS3="LONGS")          # group: study
ADOPTED = ("CLN", "BMK")                                                  # the studies with the probing settings of 2026-12-28 (cap version 3); all others have the earlier ones
LATER = ("BMK8286", "LONGS2", "LONGS3")                                   # read as soon as they have passed
NAMES = dict(noord="NOORD", proposed="PROP", new="PROP")
load = lambda p: json.loads(Path(p).read_text(encoding="utf-8"))
tree = lambda T: canonical(tuple(C) for C in T)


def ends(runs):
    """{(study, case, days before + probing days, rule, repetition): the day's end}, and the settings of the studies' days"""
    E, V = {}, defaultdict(set)

    def settings(study, path):
        V[study] |= set(re.findall(r'"cap": {"version": (\d)', path.read_text(encoding="utf-8")))

    def put(k, e):
        assert k not in E, k
        E[k] = e
    for part in ("P13S81", "P13S82to86"):
        settings("P13", runs/f"P13/{part}/plan.jsonl")
        for c, e in load(runs/f"P13/{part}/prop_end.json").items():
            put(("P13", c, "5+1", "PROP", 1), e)
        for p in sorted((runs/f"P13/{part}/jobs").glob("*/end.json")):
            (c, e), = load(p).items()
            settings("P13", p.parent/"day.jsonl")
            rule, rep = re.match(r"(RAND-H|RAND-F|EXC)(\d+)_", p.parent.name).groups()
            put(("P13", c, "5+1", rule, int(rep)), e)
    for c, e in load(runs/"P1_closedR/end_WGTnoord_s8186.json").items():
        put(("P13", c, "5+1", "NOORD", 1), e)
    for g in GROUPS:
        if g in LATER and not (runs/"PIPE"/g/"PASSED").exists():
            continue
        for p in sorted((runs/"PIPE"/g/"jobs").glob("*/end.json")):
            if not (p.parent/"done.json").exists():                        # a job that failed and ran again in another group (SFM2b)
                continue
            (c, e), = load(p).items()
            settings(GROUPS[g], p.parent/"day.jsonl")
            j = p.parent.name
            rule, rep = re.match(r"(RAND-H|RAND-F|EXC|noord|proposed|new|psi)(\d*)_?", j).groups()
            chain = re.search(r"_(\d+)p(\d+)$", j)
            point = "+".join(chain.groups()) if chain else f"5+{rep}" if g[:3] == "EDM" else "5+1"
            if rule == "psi":
                rule, rep = "PROP psi"+rep, 1
            put((GROUPS[g], c, point, NAMES.get(rule, rule), int(rep) if rule[0] in "RE" else 1), e)
    return E, V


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
        yield ("CLN" if r["method"] == "PROP" else "BMK", r["case"], r["point"], r["method"], r["rep"]), r["kept"], "adopted.json"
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
    (E, V), bad, T, seen, size = ends(runs), [], defaultdict(lambda: defaultdict(int)), set(), {}
    bad += [f"{g}: cap versions {sorted(v)}" for g, v in V.items() if v != {"3"} and (g in ADOPTED or not v <= {"1", "2"})]
    for k, e in E.items():
        t, w = T[k[0]], e["why"]["D"]
        t["days"] += 1
        say = lambda x: bad.append(f"{' '.join(map(str, k))}: {x}")
        if not all(e["trees"].get(q) is not None for q in ("D", "N:every", "L:every")) or e["ok_a"] is not True or {q: e["dual_limits"].get(q) for q in LIMITS} != LIMITS:
            say("not a complete DUAL end with PROP's limits")
            continue
        D, N, L, own, leader = (tree(e["trees"][q]) for q in ("D", "N:every", "L:every", "logged", "L0"))
        path = "N" if w["H_N"] <= w["H_L"]+1e-3 else "L"
        if w["path"] != path or D != dict(N=N, L=L)[path] or abs(w["H"]-min(w["H_N"], w["H_L"])) > 1e-3 or w["identical"] != (N == L):
            say(f"the result is not the better search's tree: {w}")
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
    bad += [f"{' '.join(map(str, k))}: a day that no record reports" for k in size if k not in seen]
    q = ("days", "records", "same", "N", "L", "other than the final Leader", "other than the day's own end")
    print("| study | days | records checked | both searches the same tree | kept: from new trees | kept: from the Leader | result other than the final Leader | other than the day's own end | probing settings |\n|---|"+"---:|"*7+"---|")
    for g, t in T.items():
        print(f"| {g} | "+" | ".join(str(t[z]) for z in q)+f" | {'adopted' if g in ADOPTED else 'earlier'} |")
    print(f"| **all** | "+" | ".join(str(sum(t[z] for t in T.values())) for z in q)+" | |")
    Path(out).write_text(json.dumps(dict(studies={g: {z: t[z] for z in q} for g, t in T.items()}, days=len(E), records=R, errors=bad), indent=1)+"\n", encoding="utf-8", newline="\n")
    print("DAY ENDS PASSED" if not bad else f"{len(bad)} ERRORS", len(E), "days", R, "records")
    print("\n".join(bad[:20]))
    return bool(bad)


if __name__ == "__main__":
    sys.exit(main(*sys.argv[1:]))
