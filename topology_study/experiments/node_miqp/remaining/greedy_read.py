"""The registered reading of P4.3 (PLAN_REMAINING.md): PROP with a greedy union search in place of the node MIQP.

    PTID_PENALTY=p2 PYTHONPATH=<as readout.py> python -B greedy_read.py RUNS PAPER [--seeds 81] [--no-H]

RUNS/PIPE/GRD81 and GRD8286 hold the greedy runs; PROP's rows are the stored ones (8 and 6 days: E2P; 5 days: the starts of the
probing days). Written before any result. A greedy row is compared with PROP's only when the builders' trees (8 and 6 days) and
the penalty (eta, N) are equal; the first tree of both arms is compared too (both build it in the same way, under time limits).
Where the final trees differ, H of both is computed on the case's data. Writes RUNS/PIPE/read_GRD[_81].json."""
import argparse
import json
import os
from collections import Counter
from pathlib import Path

import collect as C
import lib as L
import plan
import readout as O

DAYS = (8, 6, 5)
key = lambda T: frozenset(tuple(sorted(c)) for c in T)


def prop_rows(runs):
    """{(case, days): PROP's stored row in one shape}"""
    out = {}
    for d in (8, 6):
        for r in O.rows(f"{runs}/E2P/d{d}_E2P_s8186.jsonl"):
            a = r["arms"]["WGT"]
            out[r["feeder"]["name"], d] = dict(tree=a["tree"], log=a["solve_log"], seconds=a["seconds"], certified=a["certified"], penalty=r["penalty"],
                                               builders=r["builder_trees"], first=a["passes"][0]["log"]["trees"]["start"], passes=len(a["passes"]))
    for q in ("8182", "8384", "8586"):
        for r in O.rows(f"{runs}/WGT_full/parts/starts_WGT_s{q}.jsonl"):
            s = r["splits"]["1"]["start"]
            out[r["feeder"], 5] = dict(tree=s["tree"], log=s["solve_log"], seconds=r["splits"]["1"]["seconds"], certified=s["certified"],
                                       penalty=s["penalty"], builders=None, first=None, passes=None)
    return out


def node_hours(log):
    """Hours of the search's node MIQPs (not the certificate's)."""
    return sum(s["seconds"] for s in log if s["kind"] == "node" and s["step"] != "certificate")/3600


def H_of(name, days, trees):
    from dataclasses import replace

    from ptid.method.sets import canonical
    from ptid.runs.node_study import Simulator, model_of, score
    f = replace(C.case(name), hours=24*days)
    m, _ = model_of(Simulator(f).history())
    return [float(score(m, canonical(tuple(c) for c in T))) for T in trees]


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("runs")
    p.add_argument("paper")
    p.add_argument("--seeds", type=int, nargs="*", default=list(range(81, 87)))
    p.add_argument("--no-H", action="store_true")
    a = p.parse_args()
    C.RUNS = a.runs
    if os.environ.get("PTID_PENALTY") != "p2" or os.environ.get("PTID_ETA_HOURS"):
        raise SystemExit("PTID_PENALTY must be p2 and PTID_ETA_HOURS unset")
    P0, S = prop_rows(a.runs), L.load(a.paper)
    R, G = [], {}
    for g in ("GRD81", "GRD8286"):
        if g == "GRD8286" and a.seeds == [81]:
            continue
        D = Path(a.runs)/"PIPE"/g
        if not (D/"PASSED").exists():
            raise SystemExit(f"NOT READY: {g}")
        for j in plan.GROUPS[g]()["jobs"]:
            r = O.load(D/"jobs"/j["id"]/"row.json")
            if int(r["case"].rsplit("_s", 1)[1]) in a.seeds:
                G[r["case"], r["days"]] = r
                R += O.x0_records(j, D/"jobs"/j["id"])
    n = Counter()
    for (c, d), r in G.items():                            # the same data and penalty as PROP's stored row
        q = P0[c, d]
        for k in ("eta", "N"):
            x, y = r["penalty"][k], q["penalty"].get(k)
            if y is None:
                n["penalty not stored"] += 1
            elif abs(x-y) > 1e-9*max(1, abs(y)):
                raise SystemExit(f"{c}, {d} days: {k} {x} against {y}")
        if q["builders"]:
            if any(key(r["builder_trees"][b]) != key(T) for b, T in q["builders"].items()):
                raise SystemExit(f"{c}, {d} days: other builders' trees")
            n["builders equal"] += 1
            n["first tree equal"] += key(r["arms"]["WGTG"]["passes"][0]["log"]["trees"]["start"]) == key(q["first"])
    print("Checks:", dict(n), f"of {len(G)} rows")

    X, both, out = {}, ({}, {}), {}
    for d in DAYS:
        V, W = L.pick(R, f"{d}+0", "PROP-greedy", seeds=a.seeds), L.pick(S, f"{d}+0", "PROP", seeds=a.seeds)
        B = L.pick(S, f"{d}+0", "SB", seeds=a.seeds)
        assert set(V) == set(W), (d, len(V), len(W))
        X[d] = V, W
        both[0].update({f"{d}|{c}": r for c, r in V.items()})
        both[1].update({f"{d}|{c}": r for c, r in W.items()})
        O.table(f"{d} + 0", [("PROP (stored)", W), ("PROP - greedy", V), ("SB (stored)", B)])
        out[str(d)] = O.pairs(f"MAST, PROP less greedy, {d} + 0", [(q, {c: r for c, r in W.items() if q == "all" or r["set"] == q}, V) for q in ("all", "A", "M")])
        for k, w in (("cab", "cabinet lines"), ("false", "false lines"), ("certified", "certified cabinet lines")):
            y = L.pair(W, V, k)
            print(f"- {w}: PROP {sum(r[k] for r in W.values()):.0f}, greedy {sum(r[k] for r in V.values()):.0f}; cases {y['better']} more / {y['worse']} fewer / {y['tied']}")
        same = sum(key(G[c, d]["arms"]["WGTG"]["tree"]) == key(P0[c, d]["tree"]) for c in V)
        t = [sum(node_hours(P0[c, d]["log"]) for c in V), sum(P0[c, d]["seconds"] for c in V)/3600, sum(G[c, d]["arms"]["WGTG"]["seconds"] for c in V)/3600]
        print(f"- the same tree in {same} of {len(V)} cases; hours in all: PROP {t[1]:.1f} (its search's node MIQPs {t[0]:.1f}), greedy {t[2]:.1f}")
        out[str(d)].update(same=same, hours=t)
    m = O.pairs("MAIN: MAST, PROP less greedy, the three record lengths together", [("8, 6 and 5 days", both[1], both[0])])["8, 6 and 5 days"]
    for q in ("A", "M"):
        O.pairs(f"The three lengths, {q}", [(q, *({k: r for k, r in Y.items() if r["set"] == q} for Y in (both[1], both[0])))])

    print("\nCases whose final trees differ (H in H units; lower is better)\n| case | days | meters kept PROP / greedy | exact PROP / greedy | H PROP less greedy | "
          "H PROP less truth | first tree | PROP's MIQPs stopped |\n|---|---|---|---|---|---|---|---|")
    diff = []
    for (c, d), r in sorted(G.items(), key=lambda x: (-x[0][1], x[0][0])):
        q, t = P0[c, d], r["arms"]["WGTG"]["tree"]
        if key(t) == key(q["tree"]):
            continue
        V, W = X[d][0][c], X[d][1][c]
        h = None if a.no_H else H_of(c, d, [q["tree"], t])
        if h and abs(h[1]-r["H"]["found"]) > 1e-4:
            raise SystemExit(f"{c}, {d} days: H of the greedy tree {h[1]} against {r['H']['found']} in its row")
        first = None if q["first"] is None else key(r["arms"]["WGTG"]["passes"][0]["log"]["trees"]["start"]) == key(q["first"])
        x = dict(case=c, days=d, kept=[W["kept"], V["kept"]], exact=[W["exact"], V["exact"]], dH=h and h[0]-h[1], dtrue=h and h[0]-r["H"]["true"], first=first,
                 stopped=W["stopped"])
        diff.append(x)
        print(f"| {c[14:]} | {d} | {W['kept']:.0f} / {V['kept']:.0f} | {W['exact']:.0f} / {V['exact']:.0f} | {'-' if h is None else format(x['dH'], '+.2f')} | "
              f"{'-' if h is None else format(x['dtrue'], '+.2f')} | {dict([(None, 'not stored'), (True, 'same'), (False, 'other')])[first]} | {W['stopped']:.0f} |")
    if diff and not a.no_H:
        low = [x for x in diff if x["dH"] < -1e-6]
        print(f"PROP's tree has the lower H in {len(low)} of {len(diff)}; of these it keeps more meters in {sum(x['kept'][0] > x['kept'][1] for x in low)}, fewer in "
              f"{sum(x['kept'][0] < x['kept'][1] for x in low)}")
    within = all(-1 < out[str(d)]["all"]["lo"] and out[str(d)]["all"]["hi"] < 1 for d in DAYS)
    word = ("the exact search improves the accuracy" if O.above(m) and m["better"] > m["worse"] else
            "the greedy search is more accurate" if O.below(m) else
            "no difference shown; within one point at every record length" if within else "no difference shown; not within one point at every record length")
    print("\nREADING:", word)
    f = f"{a.runs}/PIPE/read_GRD{'' if len(a.seeds) == 6 else '_'+'_'.join(map(str, a.seeds))}.json"
    json.dump(dict(main=m, days=out, differ=diff, reading=word, checks=dict(n), records=R), open(f, "w", encoding="utf-8"))


if __name__ == "__main__":
    main()
