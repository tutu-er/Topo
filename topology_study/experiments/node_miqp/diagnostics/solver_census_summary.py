"""CF1: the solver census read. Per solve kind (tree MIQP, one-line node MIQP, two-line node MIQP) and width (binaries:
children for node solves, pool columns for the tree MIQP): solves, share stopped by the limit (status 9 time, 16 work), gap in H units of the
stopped ones (median, max, share above m = 4.6), seconds; and which callers the stopped wide solves came from.
usage: solver_census_summary.py census.jsonl ..."""
import collections, json, statistics as st, sys

M = 4.6
for p in sys.argv[1:]:
    R = [json.loads(x) for x in open(p)]
    print("%s: %d solves, %d cases, objective median %.3f (min %.3f, max %.3f), work per second median %.2f" % (
        p.replace("\\", "/").split("/")[-1], len(R), len({r["case"] for r in R}), st.median(r["obj"] for r in R if r["obj"]),
        min(r["obj"] for r in R if r["obj"]), max(r["obj"] for r in R if r["obj"]),
        st.median(r["work"]/r["runtime"] for r in R if r["runtime"] > 1)))
    bins = {"tree_miqp": [(0, 99), (100, 199), (200, 9999)], "node_miqp": [(0, 9), (10, 14), (15, 19), (20, 99)],
            "node_miqp_multi": [(0, 9), (10, 14), (15, 19), (20, 199)]}
    for kind, B in bins.items():
        K = [r for r in R if r["kind"] == kind]
        if not K:
            continue
        for lo, hi in B:
            S = [r for r in K if lo <= r["binaries"] <= hi]
            if not S:
                continue
            stop = [r for r in S if r["status"] in (9, 16)]
            g = [r["gapH"] for r in stop if r["gapH"] is not None]
            proved = [r["gapH"] for r in S if r["status"] == 2 and r["gapH"] is not None]
            print("   %-16s width %3d-%-4d: %4d solves, %3d stopped (%.0f%%)%s; proved gaps max %.2f H; seconds %.0f" % (
                kind, lo, hi, len(S), len(stop), 100*len(stop)/len(S),
                "; stopped gap H median %.1f, max %.0f, above m %d" % (st.median(g), max(g), sum(x > M for x in g))
                if g else "", max(proved) if proved else 0, sum(r["runtime"] for r in S)))
    c = collections.Counter((r["kind"], r["caller"]) for r in R if r["status"] in (9, 16))
    print("   stopped by caller: " + "; ".join("%s from %s %d" % (k, cl, v) for (k, cl), v in c.most_common()))
    w = collections.defaultdict(list)
    for r in R:
        if r["status"] in (9, 16) and r["gapH"] is not None:
            w[r["case"]].append(r["gapH"])
    print("   cases with stopped solves: " + "; ".join("%s %d (max %.0f H)" % (k.replace("main_edp_dev_", ""), len(v),
                                                                            max(v)) for k, v in sorted(w.items())))
