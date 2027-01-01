"""The readings of PLAN_AB.md, written before any result.
    python -B ab_read.py PSN|LYN|TRN RUNS PAPER OUT.json [--seeds 81|all] [--rehearse]
--rehearse: the stored days with the old settings in place of the new ones; it must give the published numbers."""
import json
import sys
from pathlib import Path

import ab_job
import cl_read
import collect as C
import lib as L
import plan
import readout as R

NEAR = .5                                    # points: the registered limit of the old psi study
CAP = R.cap_kw


def passed(runs, g):
    D = Path(runs)/"PIPE"/g
    if not (D/"PASSED").exists():
        raise SystemExit(f"NOT READY: {g} has not passed")
    return D


def records(runs, kind, old, seeds, want=lambda j: True):
    """The jobs' records. The power limit is the one of the settings the days ran with (version 3 new, 2 old)."""
    R.cap_kw = lambda name, version=2: CAP(name, 2 if old else 3)
    out = []
    for part in ("81", "8286") if len(seeds) > 1 else ("81",):
        g = kind+part
        if old:
            g = dict(PSN="PSI", LYN="LAY", TRN="TRA")[kind]+part
            g = R.FOLDER.get(g, g)
        D = passed(runs, g)
        for j in getattr(ab_job, kind.lower())(part, "", ""):
            c = j["cmd"][5]
            if want(j) and (D/"jobs"/j["id"]).exists():
                assert int(c.rsplit("_s", 1)[1]) in seeds
                out += R.job_records((j, str(D/"jobs"/j["id"])))
    return out


def prop_days(runs, seeds):
    return {**cl_read.days(runs, "CLN81", "new", 3), **(cl_read.days(runs, "CLN8286", "new", 3, range(82, 87)) if len(seeds) > 1 else {})}


def psn(runs, S, old, seeds):
    raw = records(runs, "PSN", old, seeds)
    X = {"NOORD": L.pick(S, "5+1", "NOORD", seeds=seeds), "x 1/4": L.pick(raw, "5+1", "psi5000", seeds=seeds),
         "x 1": L.pick(S, "5+1", "PROP", seeds=seeds) if old else prop_days(runs, seeds), "x 4": L.pick(raw, "5+1", "psi80000", seeds=seeds)}
    out = {}
    for part in ("M",) if old else L.SETS:
        Z = {k: {c: r for c, r in Y.items() if part == "A+M" or r["set"] == part} for k, Y in X.items()}
        assert len({tuple(sorted(Y)) for Y in Z.values()}) == 1 and len(Z["x 1"]) == len(seeds)*(16 if part == "A+M" else 8), {k: len(Y) for k, Y in Z.items()}
        R.table(f"{part}: value of evidence", list(Z.items()))
        p = R.pairs("MAST, pairs", [(f"{a} less {b}", Z[a], Z[b]) for a, b in (("x 1/4", "x 1"), ("x 4", "x 1"), ("x 1/4", "NOORD"), ("x 1", "NOORD"), ("x 4", "NOORD"))])
        money = {k: sum(r["settled"] for r in Y.values()) for k, Y in Z.items() if k != "NOORD"}
        print("Settled CNY: "+", ".join(f"{k} {v:.0f} ({100*(v/money['x 1']-1):+.1f}%)" for k, v in money.items()))
        d = [p["x 1/4 less x 1"], p["x 4 less x 1"]]
        word = ("insensitive" if all(-NEAR <= q["lo"] and q["hi"] <= NEAR for q in d) else "sensitive" if any(q["lo"] > 0 or q["hi"] < 0 or abs(q["diff"]) > NEAR for q in d)
                else "no difference shown, but the intervals leave more than 0.5 points open")
        print(f"READING {part}: {word}")
        out[part] = dict(pairs=p, settled=money, reading=word)
    lost = lambda r: r["n"]-r["kept"]
    print("\ncase | meters misplaced: "+", ".join(X)+" (cases that differ)")
    for c in sorted(X["x 4"]):
        v = [lost(X[k][c]) for k in ("x 1/4", "x 1", "x 4")]
        if len(set(v)) > 1:
            print(plan.short(c), "|", *(f"{lost(Y[c]):.0f}" for Y in X.values()))
    return out


def lyn(runs, S, old, seeds):
    R.cap_kw = lambda name, version=2: CAP(name, 2)
    base = []                                # the start, 6 + 0, SB and the day without orders place no order: stored
    for g in ("LAY81", "LAY8286b") if len(seeds) > 1 else ("LAY81",):
        D = passed(runs, g)
        for j in plan.layouts([s for s in seeds if (s == 81) == (g == "LAY81")]):
            if (D/"jobs"/j["id"]).exists():
                base += R.job_records((j, str(D/"jobs"/j["id"])))
    before = L.pick(base, "5+1", "PROP", seeds=seeds)
    new = before if old else L.pick(records(runs, "LYN", False, seeds), "5+1", "PROP", seeds=seeds)
    assert sorted(new) == sorted(before) and len(new) == 8*len(seeds)
    rest = [r for r in base if (r["point"], r["method"]) != ("5+1", "PROP")]
    out = R.LAY(rest+[r for Y in new.values() for r in Y["all"]], S, seeds)
    print("READING:", out["reading"])
    if not old:
        R.pairs("New settings less old", [("PROP 5+1", new, before)])
    return out


def trn(runs, S, old, seeds):
    raw = records(runs, "TRN", old, seeds)
    ends = []
    for part in ("81", "8286") if len(seeds) > 1 else ("81",):
        none = R.FOLDER.get("TRA"+part, "TRA"+part)
        for j in plan.transfer([s for s in seeds if (s == 81) == (part == "81")]):
            if j["id"].startswith("NOORD"):
                raw += R.job_records((j, str(passed(runs, none)/"jobs"/j["id"])))
        if not old:
            for j in ab_job.trn(part, "", ""):
                c, tag = j["cmd"][5], j["id"].split("_")[0]
                rule, rep = next(((r, int(tag[len(r):])) for r, _ in ab_job.RULES if tag.startswith(r)), ("PROP", 1))
                D = passed(runs, ("CLN" if tag == "PROP" else "BMK")+part)/"jobs"/(f"new_{plan.short(c)}" if tag == "PROP" else j["id"])
                ends.append((c, rule, rep, R.load(D/"end.json")[c]["trees"]))
    ends += stored_ends(runs, old, seeds)
    for x in ends:
        raw += R.end_records(x)
    return R.TRA(raw, S, seeds)


def stored_ends(runs, old, seeds):
    """The stored day ends: the day without orders; with old, also the days of every rule with the old settings (readout.py's list)."""
    out = [(n, "NOORD", 1, e["trees"]) for n, e in R.load(f"{runs}/P1_closedR/end_WGTnoord_s8186.json").items()]
    for part in ("P13S81", "P13S82to86") if old else ():
        out += [(n, "PROP", 1, e["trees"]) for n, e in R.load(f"{runs}/P13/{part}/prop_end.json").items()]
        for D in sorted((Path(runs)/"P13"/part/"jobs").iterdir()):
            (n, e), = R.load(D/"end.json").items()
            rule = D.name.split("_")[0]
            out.append((n, rule[:-1], int(rule[-1]), e["trees"]))
    return [x for x in out if int(x[0].rsplit("_s", 1)[1]) in seeds]


if __name__ == "__main__":
    what, runs, paper, out, *flags = sys.argv[1:]
    C.RUNS, C.measures = runs, cl_read.tolerant
    which = flags[flags.index("--seeds")+1] if "--seeds" in flags else "all"
    res = globals()[what.lower()](runs, L.load(paper), "--rehearse" in flags, [81] if which == "81" else [*range(81, 87)])
    Path(out).write_text(json.dumps(res))
