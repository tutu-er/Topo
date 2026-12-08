"""Where the lost meters are, and how many a better search could win at most (phaseH/search_analysis.md, section 8.7;
development seeds only; nothing here is a method). Lost meters: n - MAST against the truth.

1. Global class of each imperfect tree, from the end-strategy rows (end_strategies.py OUT; their "before" is the
   delivered tree): dP = P(delivered) - P(the truth after the decided step), P the search's own objective (H with each
   wide-node line's price), and dH the same in H. dP >= m: the search failed (an exact search of the method's own
   score would not deliver this tree); |dP| < m: a tie within the margin; dP <= -m: the data prefer the delivered tree.
   The floor: the meters the truth itself loses after the decided step (a perfect search under the method's rules).
2. Oracle repairs of the delivered tree, with the truth (bounds, not methods):
     big:    every delivered line of 10+ meters out, every true line of 10+ in (smaller delivered lines kept where
             they stay laminar): a perfect search for cabinets and root lines;
     small:  every missing true line of 2-9 meters in where it stays laminar, every false one of 2-9 out: a perfect
             lateral rule;
     both:   the truth;
     wanted: the missing true lines the data want by m (the census's dP >= m) put in first, the delivered lines kept
             where they stay laminar; also for the 10+ ones alone, and the 2-9 ones alone added where they fit.
3. The trees where the big oracle wins: what their big-line errors are (near miss: 1 meter from a true line; crossing a
   true line; the union of two true lines; other), with the tree's dP.
4. Per layout family (passive trees): the missing true lines by class, and the meters lost as delivered and after the
   big and small oracles.
usage: python -B loss_bounds.py CENSUS --es ES_ROWS... --rows ROWS..."""
import argparse
import collections
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
M = 4.6
BIG = 10
KIND = {"5 days, start": "5+0", "5+1 end": "end"}       # end-strategy labels -> the census's
ORDER = ("5+0", "6+0", "8+0", "end")


def global_classes(es_files):
    """{(case, tree kind): (dP, dH, lost, floor)} from the end-strategy rows, and the class table."""
    G = {}
    for p in es_files:
        for x in open(p):
            r = json.loads(x)
            t = KIND.get(r["tree"], r["tree"])
            if t in ORDER:
                G.setdefault((r["feeder"], t), (r["before"]["dP_benchmark"], r["before"]["dH_benchmark"],
                                               r["n"]-r["before"]["mast"], r["n"]-r["benchmark"]))
    print("1. Global class of each imperfect tree (by dP, the search's own objective; by dH in brackets)\n")
    print("| Trees | Lost | Floor (the truth after the decided step) | Search failures, dP >= m | Ties, |dP| < m | "
          "Data, dP <= -m |")
    print("|---|---:|---:|---|---|---|")
    for t in ORDER:
        c = collections.Counter()
        for (case, tk), (dP, dH, lost, floor) in G.items():
            if tk != t or lost == 0:
                continue
            c["lost"] += lost
            c["floor"] += floor
            for v, s in ((dP, ""), (dH, "h")):
                k = "search" if v >= M else "data" if v <= -M else "tie"
                c[k+s] += lost
                c[k+s+"#"] += 1
        print("| %s | %d | %d | %s |" % (t, c["lost"], c["floor"], " | ".join(
            "%d in %d trees (%d in %d)" % (c[k], c[k+"#"], c[k+"h"], c[k+"h#"]) for k in ("search", "tie", "data"))))
    print("\nTrees with dP >= m:")
    for (case, t), (dP, dH, lost, floor) in sorted(G.items(), key=lambda kv: (ORDER.index(kv[0][1]), kv[0][0])):
        if lost and dP >= M:
            print("  %s %s: lost %d, dP %+.1f, dH %+.1f" % (t, case.replace("main_edp_dev_", ""), lost, dP, dH))
    return G


def oracles(census, rows_files, G):
    from ptid.method import mast
    from ptid.method.sets import canonical, laminar
    from ptid.runs import main_cases as mc
    from end_strategies import on_meters
    from line_census import delivered_trees
    wanted = collections.defaultdict(list)
    for x in open(census):
        r = json.loads(x)
        if not r["held"] and r["dP"] >= M:
            wanted[(r["file"], r["feeder"], r["tree"])].append(frozenset(r["line"]))
    truths, res, errs, lay = {}, collections.defaultdict(collections.Counter), [], collections.defaultdict(
        collections.Counter)

    def add(Y, extra):
        Y = list(Y)
        for C in sorted(extra, key=len, reverse=True):
            if C not in Y and laminar(Y+[C]):
                Y.append(C)
        return Y
    for (fname, name, label), D in sorted(delivered_trees(rows_files).items()):
        if label == "start":                    # a rung's 5-day start is the 5 + 0 tree again
            continue
        layout, draw, nn, seed = name.replace("main_edp_dev_", "").split("_")
        n = int(nn[1:])
        if name not in truths:
            f = mc.make_main(layout, int(seed[1:]), int(draw), "dev")
            truths[name] = [frozenset(C) for C in on_meters(canonical(f.truth()[0]), n) if 2 <= len(C) < n]
        T = truths[name]
        D = [frozenset(C) for C in D if 2 <= len(C) < n]
        key = lambda Y: sorted(tuple(sorted(C)) for C in set(Y))
        lost = lambda Y: mast.agreement(key(Y), key(T), n)[0]
        W = wanted.get((fname, name, label), [])
        v = dict(delivered=lost(D),
                 big=lost(add([C for C in T if len(C) >= BIG], [C for C in D if len(C) < BIG])),
                 small=lost(add([C for C in D if len(C) >= BIG or C in T], [C for C in T if len(C) < BIG])),
                 wanted=lost(add(W, D)),
                 wanted_big=lost(add([C for C in W if len(C) >= BIG], D)),
                 wanted_small=lost(add(D, [C for C in W if len(C) < BIG])), meters=n)
        res[label].update(v)
        if label != "end":
            lay[layout].update(v)
        if v["big"] < v["delivered"]:
            fb = [C for C in D if len(C) >= BIG and C not in T]
            mb = [C for C in T if len(C) >= BIG and C not in D]
            near = lambda C, F: min(len(C ^ E) for E in F) if F else None
            kinds = ["near miss" if near(C, T) == 1 else "crossing" if not laminar(T+[C]) else
                     "union" if any(C == a | b for a in T for b in T if a != b and not a & b) else "other"
                     for C in fb]
            errs.append((label, name.replace("main_edp_dev_", ""), v["delivered"], v["big"],
                         ", ".join("%d (%s, %d away)" % (len(C), k, near(C, T)) for C, k in zip(fb, kinds)) or "-",
                         ", ".join("%d (%s away)" % (len(C), near(C, D)) for C in mb) or "-",
                         G.get((name, label), (None,))[0]))
    print("\n2. Oracle repairs: meters lost (of %d per tree kind)\n" % res["5+0"]["meters"])
    print("| Trees | Delivered | Big oracle | Small oracle | Wanted by m | Wanted, 10+ | Wanted, 2-9 where "
          "they fit |")
    print("|---|---:|---:|---:|---:|---:|---:|")
    for t in ORDER:
        c = res[t]
        print("| %s | %d | %d | %d | %d | %d | %d |" % (t, c["delivered"], c["big"], c["small"], c["wanted"],
                                                          c["wanted_big"], c["wanted_small"]))
    print("\n3. Trees where the big oracle wins: lost delivered -> big oracle | false big lines | missing big lines | dP\n")
    for e in errs:
        print("  %s %-14s %3d -> %3d | %s | %s | %s" % (*e[:6], "-" if e[6] is None else "%+.1f" % e[6]))
    return lay


def layouts(census, lay):
    rows = [json.loads(x) for x in open(census)]
    c = collections.defaultdict(collections.Counter)
    for r in rows:
        if r["tree"] not in ("5+0", "6+0", "8+0"):
            continue
        k = r["feeder"].replace("main_edp_dev_", "").split("_")[0]
        c[k]["lines"] += 1
        c[k]["cabinets"] += r["kind"] == "cabinet"
        if not r["held"]:
            c[k]["missing"] += 1
            w = "not wanted" if r["dP"] <= 0 else "weak" if r["dP"] < M else "wanted"
            c[k][w] += 1
            c[k]["wanted cabinets"] += w == "wanted" and r["kind"] == "cabinet"
    print("\n4. Per layout, passive trees (5 + 0, 6 + 0, 8 + 0)\n")
    print("| Layout | True lines | Cabinets | Missing | Not wanted | Weak | Wanted by m | of them cabinets | "
          "Meters lost | after the big oracle | after the small oracle |")
    print("|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|")
    for k in sorted(c):
        print("| %s | %d | %d | %d | %d | %d | %d | %d | %d | %d | %d |" % (
            k, c[k]["lines"], c[k]["cabinets"], c[k]["missing"], c[k]["not wanted"], c[k]["weak"], c[k]["wanted"],
            c[k]["wanted cabinets"], lay[k]["delivered"], lay[k]["big"], lay[k]["small"]))


def main():
    p = argparse.ArgumentParser()
    p.add_argument("census")
    p.add_argument("--es", nargs="+", required=True)
    p.add_argument("--rows", nargs="+", required=True)
    a = p.parse_args()
    G = global_classes(a.es)
    layouts(a.census, oracles(a.census, a.rows, G))


if __name__ == "__main__":
    main()
