"""The numbers the text of Section V quotes beside the tables (E3 to E6), from the collected records. Prints only.

    PYTHONPATH=<this folder> python -B quoted.py DATA
"""
import statistics as st
import sys
from collections import Counter

from lib import SETS, load, pair, pick, show, total


def main(data):
    R = load(data)
    P = lambda *a, **k: pick(R, *a, **k)
    al = lambda X: [r for x in X.values() for r in x["all"]]
    print("== E3")
    for s in SETS:
        X = P("5+1", "PROP", s)
        print(s, "6+0 less 5+0", show(pair(P("6+0", "PROP", s), P("5+0", "PROP", s))), "| NOORD less 6+0", show(pair(P("5+1", "NOORD", s), P("6+0", "PROP", s))))
        print(s, "orders", show(pair(X, P("5+1", "NOORD", s))), "| less 8+0", show(pair(X, P("8+0", "PROP", s))))
        n = sum(r["n"] for r in al(X))
        print(s, "last leader %.2f, final %.2f, T_L chosen %d, both equal in meters %d" % (100*sum(r["kept_leader"] for r in al(X))/n, total(X)["mast"], sum(r["path"] != "N" for r in al(X)), sum(r["kept_TN"] == r["kept_TL"] for r in al(X))),
              Counter(r["path"] for r in al(X)))
        print(s, "new less earlier limits", show(pair(X, P("5+1 earlier limits", "PROP", s))), "earlier %.2f" % total(P("5+1 earlier limits", "PROP", s))["mast"])
    print("== E4")
    for s in SETS:
        X = P("5+1", "PROP", s)
        for m in ("RAND-H", "EXC", "RAND-F"):
            Y = P("5+1", m, s)
            a, b = total(X), total(Y)
            print(s, m, show(pair(X, Y)), "| cabinet lines", show(pair(X, Y, "cab")), "mean %.1f against %.1f, diff in lines" % (a["cab"], b["cab"]), "| spend %.3f energy %.3f" % (b["settled"]/a["settled"], b["kwh_delivered"]/a["kwh_delivered"]))
        print(s, "hours with orders %.1f%%" % (100*total(X)["hours"]/24/len(X)))
    lines(P)
    D = ("NOORD", "RAND-H", "RAND-F", "EXC", "PROP")
    for m in ("PROP, both starts", "SB", "RNJ-t", "RG-t", "best builder"):
        print("data", m, *(f"{d} {show(pair(P('5+1 data PROP', m), P(f'5+1 data {d}', m)))} |" for d in D[:-1]))
    print("== E5")
    for s in SETS:
        X = P("5+1", "PROP", s)
        x = al(X)
        print(s, "settled %.0f to %.0f, mean %.0f; largest hour %.0f" % (min(r["settled"] for r in x), max(r["settled"] for r in x), total(X)["settled"]/len(x), max(max(r["hourly_cost"]) for r in x)))
        print(s, "customers in an order: mean %.1f, most %d, hours above 12: %d of %d" % (sum(r["orders"] for r in x)/sum(r["hours"] for r in x), max(r["most"] for r in x), sum(r["over_twelve"] for r in x), sum(r["hours"] for r in x)))
        for m in ("PROP", "EXC", "RAND-H", "RAND-F"):
            z = al(P("5+1", m, s))
            print(s, m, "at the cap %d of %d hours; stop" % (sum(r["at_cap"] for r in z), sum(r["hours"] for r in z)), dict(sum((Counter(r["stop"]) for r in z), Counter())), "violations", [sum(r["violations"][i] for r in z) for i in range(3)],
                  "short %.1f%%" % (100*sum(r["short"] for r in z)/sum(r["accepted"] for r in z)), "limits", dict(sum((Counter(r["at_limit"]) for r in z), Counter())), "day MIQPs %d stopped %d" % (sum(r["solver"]["miqps"] for r in z), sum(r["solver"]["stopped"] for r in z)))
        g = [v for r in x for v in r["order_gaps"]]
        print(s, "order MIQPs", dict(sum((Counter(r["order_status"]) for r in x), Counter())), "median gap of the stopped %.2f" % st.median(g))
        c = [r for r in x if r["leader_changes"]]
        print(s, "leader changed on %d of %d days; median hour of the last change %.1f; spent after it %.0f%%" % (len(c), len(x), st.median(r["leader_changes"][-1] for r in c), 100*sum(r["spent_after"] for r in c)/sum(r["committed"] for r in c)))
    for s in SETS:
        for q in ("5+1 value x1/4", "5+1", "5+1 value x4"):
            x = al(P(q, "PROP", s))
            h = [100*sum(r["hourly_cost"][i] > 0 for r in x)/len(x) for i in range(24)]
            print(s, q, show(pair(P(q, "PROP", s), P("5+1", "PROP", s))) if q != "5+1" else "", "spend %.3f" % (sum(r["settled"] for r in x)/sum(r["settled"] for r in al(P("5+1", "PROP", s)))), "buying: hours 0-1 %.0f-%.0f%%, 12-23 %.0f-%.0f%%" % (min(h[:2]), max(h[:2]), min(h[12:]), max(h[12:])),
                  "cap use %.0f%%" % (100*st.mean(u for r in x for u in r["util"])), "trees that differ in meters", sum(a["kept"] != b["kept"] for a, b in zip(x, al(P("5+1", "PROP", s)))))
    print("== certificates")
    for q, m in (("5+1", "PROP"), ("5+1", "NOORD"), ("5+1", "RAND-H"), ("5+1", "RAND-F"), ("5+1", "EXC"), ("5+1 value x1/4", "PROP"), ("5+1 value x4", "PROP"), ("5+1 earlier limits", "PROP")):
        for r in al(P(q, m)):
            if r["false_cert"]:
                print(q, m, r["case"], "rep", r["rep"], "false", r["false_cert"], str(r["false_cert_lines"])[:400])
    print("== other layouts")
    X = P("5+1 other", "PROP")
    for k, Y in (("no orders", P("5+1 other", "NOORD")), ("6 + 0", P("6+0 other", "PROP")), ("8 + 0", P("8+0 other", "PROP")), ("earlier limits", P("5+1 other, earlier limits", "PROP"))):
        print("PROP less", k, show(pair(X, Y)))
    O, N = P("5+1 other, earlier limits", "PROP"), P("5+1 other", "NOORD")
    print("earlier limits less no orders", show(pair(O, N)))
    for c in sorted(X):
        if abs(X[c]["kept"]-N[c]["kept"]) >= 4:
            print(c, {k: c_["kept"] for k, c_ in (("no orders", N[c]), ("earlier", O[c]), ("now", X[c]))}, "of", X[c]["n"])
    w = min(X, key=lambda c: X[c]["kept"]-X[c]["n"])
    print("without", w, show(pair({c: r for c, r in X.items() if c != w}, {c: r for c, r in N.items() if c != w})), "| settled a day %.0f" % (total(X)["settled"]/len(X)))


def lines(P):
    """Interval of the difference in cabinet lines found, in lines (not in points of the meters)."""
    for s in ("M", "A", "A+M"):
        X = P("5+1", "PROP", s)
        for m in ("RAND-H", "EXC", "RAND-F"):
            q, n = pair(X, P("5+1", m, s), "cab"), sum(r["n"] for r in X.values())/100
            print("lines", s, m, "%.1f [%.1f, %.1f]" % (q["diff"]*n, q["lo"]*n, q["hi"]*n))


if __name__ == "__main__":
    main(sys.argv[1])
