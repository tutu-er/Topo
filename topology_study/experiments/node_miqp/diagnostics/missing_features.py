"""Which true lines go missing, and can a search see them coming? (phaseH/search_analysis.md, section 8.6; the user,
2026-12-08: "We may identify what features do the true but missing lines have, and adjust our search skills to lay
emphasis on them"; development seeds only.)
From the line census (line_census.py OUT) and the rows files it read: the share of true lines missing, by each feature,
over the passive trees (5 + 0, 6 + 0, 8 + 0) and over the day ends (5 + 1); for all true lines, and for the lines the
data want by m (dP >= m: the ones a search should find).
Features from the truth: kind, size, depth, the true parent's children, the flow correlation with the rest of the true
parent, the imitable share, the worth dP. Features a search sees in its own tree (no truth): the width of the node of
the delivered tree where the line sits or should sit (host: for a held line its parent there, for a missing line the
smallest delivered line holding it, or the root; its number of children), and whether a delivered line crosses it.
usage: python -B missing_features.py CENSUS ROWS..."""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
M = 4.6


def observed(rows, X):
    """Adds host_children and crossed (the delivered tree's view) to each census row."""
    from ptid.method.sets import canonical, children
    kids = {}
    for r in rows:
        key = (r["file"], r["feeder"], r["tree"])
        D = X.get(key)
        if D is None:
            r["host_children"] = r["crossed"] = None
            continue
        n = r["n"]
        if key not in kids:
            kids[key] = children(canonical(D), n)
        C = set(r["line"])
        root = tuple(range(n))
        holders = [L for L in [*D, root] if C <= set(L) and (not r["held"] or set(L) != C)]
        host = min(holders, key=len)
        r["host_children"] = len(kids[key][tuple(host)])
        r["crossed"] = any(C & set(L) and not C <= set(L) and not set(L) <= C for L in D)


BINS = {
    "kind": [("terminal", "terminal"), ("middle", "middle"), ("cabinet", "cabinet")],
    "size": [("3", (3, 3)), ("4-5", (4, 5)), ("6-9", (6, 9)), ("10-29", (10, 29)), ("30+", (30, 999))],
    "depth (true lines above it)": [("0", (0, 0)), ("1", (1, 1)), ("2+", (2, 99))],
    "true parent's children": [("2-5", (2, 5)), ("6-9", (6, 9)), ("10-13", (10, 13)), ("14+", (14, 999))],
    "flow correlation with the rest of the parent": [("< 0.2", (-9, .2)), ("0.2-0.4", (.2, .4)), ("0.4-0.6", (.4, .6)),
                                                     (">= 0.6", (.6, 9))],
    "imitable share (shared)": [("< 0.3", (-9, .3)), ("0.3-0.5", (.3, .5)), ("0.5-0.7", (.5, .7)), (">= 0.7", (.7, 9))],
    "worth dP (H units)": [("<= 0", (-1e9, 0)), ("0-m", (0, M)), ("m-20", (M, 20)), (">= 20", (20, 1e9))],
    "host node's children (delivered tree)": [("2-5", (2, 5)), ("6-9", (6, 9)), ("10-13", (10, 13)),
                                               ("14-19", (14, 19)), ("20+", (20, 999))],
    "crossed by a delivered line": [("no", False), ("yes", True)],
}
FIELD = {"kind": "kind", "size": "size", "depth (true lines above it)": "depth", "true parent's children": "children",
         "flow correlation with the rest of the parent": "rest_corr", "imitable share (shared)": "shared",
         "worth dP (H units)": "dP", "host node's children (delivered tree)": "host_children",
         "crossed by a delivered line": "crossed"}


def inbin(v, b, closed_hi):
    if v is None:
        return False
    if isinstance(b, (str, bool)):
        return v == b
    lo, hi = b
    return lo <= v <= hi if closed_hi else lo <= v < hi


def table(rows, title):
    print("\n%s: %d true lines, %d missing (%.1f%%)" % (title, len(rows), sum(not r["held"] for r in rows),
                                                      100*sum(not r["held"] for r in rows)/max(1, len(rows))))
    want = [r for r in rows if r["dP"] >= M]
    print("| feature | bin | lines | missing | missing % | wanted by m: lines | missing | missing % |")
    print("|---|---|---:|---:|---:|---:|---:|---:|")
    for feat, bins in BINS.items():
        f = FIELD[feat]
        closed = f in ("size", "depth", "children", "host_children")
        for label, b in bins:
            S = [r for r in rows if inbin(r.get(f), b, closed)]
            W = [r for r in want if inbin(r.get(f), b, closed)]
            if not S:
                continue
            ms, mw = sum(not r["held"] for r in S), sum(not r["held"] for r in W)
            print("| %s | %s | %d | %d | %.1f | %d | %d | %s |" % (
                feat, label, len(S), ms, 100*ms/len(S), len(W), mw, "%.1f" % (100*mw/len(W)) if W else "-"))


def delivered_lines(X, kinds):
    """The search's side: every line of the delivered trees (kinds: tree labels), true or false, by what the search can
    see in its own tree: the line's size, its parent's children there, its own children there, its depth there. A
    false line is a *near miss* (one meter from a true line), a *crossing* line (it crosses a true line: a compromise),
    or *other* (nested in the truth but not a true line)."""
    from ptid.method.sets import canonical, children
    from ptid.runs import main_cases as mc
    from end_strategies import on_meters
    out, truth = [], {}
    for (file, name, label), D in X.items():
        if label not in kinds:
            continue
        if name not in truth:
            pool, layout, draw, _, seed = name.replace("main_edp_", "").split("_")
            f = mc.make_main(layout, int(seed[1:]), int(draw), pool)
            truth[name] = (f.n, {tuple(sorted(T)) for T in on_meters(canonical(f.truth()[0]), f.n)})
        n, Tm = truth[name]
        kids = children(canonical(D), n)
        root = tuple(range(n))
        for L in D:
            L = tuple(sorted(L))
            s = set(L)
            parent = min([P for P in [*D, root] if s < set(P)], key=len)
            if L in Tm:
                kind = "true"
            elif any(s & set(T) and not s <= set(T) and not set(T) <= s for T in Tm):
                kind = "crossing"
            elif min(len(s ^ set(T)) for T in Tm) == 1:
                kind = "near miss"
            else:
                kind = "other false"
            out.append(dict(size=len(L), parent_children=len(kids[tuple(parent)]), own_children=len(kids[L]),
                            depth=sum(s < set(P) for P in D), kind=kind))
    return out


def line_table(lines, title):
    print("\n%s: %d delivered lines, %d false (%d crossing a true line, %d near misses, %d other)" % (
        title, len(lines), sum(r["kind"] != "true" for r in lines), sum(r["kind"] == "crossing" for r in lines),
        sum(r["kind"] == "near miss" for r in lines), sum(r["kind"] == "other false" for r in lines)))
    print("| what the search sees | bin | lines | false | false % | crossing | near miss | other |")
    print("|---|---|---:|---:|---:|---:|---:|---:|")
    bins = {"size": [("2-3", (2, 3)), ("4-5", (4, 5)), ("6-9", (6, 9)), ("10-29", (10, 29)), ("30+", (30, 999))],
            "parent's children": [("2-5", (2, 5)), ("6-9", (6, 9)), ("10-13", (10, 13)), ("14+", (14, 999))],
            "own children": [("2-3", (2, 3)), ("4-9", (4, 9)), ("10+", (10, 999))],
            "depth": [("0", (0, 0)), ("1", (1, 1)), ("2+", (2, 99))]}
    field = {"size": "size", "parent's children": "parent_children", "own children": "own_children", "depth": "depth"}
    for feat, B in bins.items():
        for label, (lo, hi) in B:
            S = [r for r in lines if lo <= r[field[feat]] <= hi]
            if S:
                k = lambda kind: sum(r["kind"] == kind for r in S)
                fs = len(S)-k("true")
                print("| %s | %s | %d | %d | %.1f | %d | %d | %d |" % (feat, label, len(S), fs, 100*fs/len(S),
                                                                      k("crossing"), k("near miss"), k("other false")))
    S = [r for r in lines if r["size"] >= 10 and r["depth"] == 0]
    if S:
        fs = sum(r["kind"] != "true" for r in S)
        print("| size 10+ and depth 0 (a large line at the root) | - | %d | %d | %.1f | %d | %d | %d |" % (
            len(S), fs, 100*fs/len(S), sum(r["kind"] == "crossing" for r in S), sum(r["kind"] == "near miss" for r in S),
            sum(r["kind"] == "other false" for r in S)))


def main():
    from line_census import delivered_trees
    rows = [json.loads(x) for x in open(sys.argv[1])]
    rows = [r for r in rows if r["tree"] != "start"]           # the 5-day start is the 5 + 0 tree (the same rows)
    X = delivered_trees(sys.argv[2:])
    observed(rows, X)
    table([r for r in rows if r["tree"] in ("5+0", "6+0", "8+0")], "Passive trees (5 + 0, 6 + 0, 8 + 0)")
    table([r for r in rows if r["tree"] == "end"], "Day ends (5 + 1)")
    line_table(delivered_lines(X, ("5+0", "6+0", "8+0")), "Delivered lines of the passive trees")
    line_table(delivered_lines(X, ("end",)), "Delivered lines of the day ends")


if __name__ == "__main__":
    main()
