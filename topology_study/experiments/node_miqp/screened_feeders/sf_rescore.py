"""P0.4 (PLAN_SF.md): the stored RF2 trees measured on the kept customers only. An offline evaluation sensitivity: no new run; the measurements behind these
trees still held every customer.

  python sf_rescore.py RF2_ROWS.jsonl OUT.json OUT.md

A tree and its truth are reduced alike: every line to its kept customers, equal lines joined, lines with fewer than two or with all kept customers dropped. The reduced truth must be the screened
network's own. PROP and SB, 0.5 milliohm, 8 / 12 / 16 / 20 days."""

import collections
import json
import random
import sys

ORDER, DAYS = ("F83", "F101", "F100", "F397", "F34", "F95", "F36"), (8, 12, 16, 20)
mean = lambda v: sum(v)/len(v)


def reduced(tree, at):
    new = {i: j for j, i in enumerate(at)}
    out = {tuple(sorted(new[i] for i in C if i in new)) for C in tree}
    return tuple(sorted(C for C in out if 2 <= len(C) < len(at)))


def interval(D):
    g = random.Random(20261226)
    s = sorted(mean([g.choice(D) for _ in D]) for _ in range(20000))
    return f"{mean(D):+.1f} [{s[500]:+.1f}, {s[19499]:+.1f}]"


def main(path, js, md):
    import edp_wg
    edp_wg.install()
    from ptid.method.mast import metrics
    from ptid.method.sets import canonical
    from ptid.runs import main_cases as mc, screened_case as SC
    res = []
    for r in map(json.loads, open(path, encoding="utf-8")):
        x, k, d, arm, ohm = r["key"].split("|")
        if x not in ORDER or float(ohm) != .5:
            continue
        at, new = SC.kept(x), SC.make(x+"S", 81, int(k))
        truth = canonical(tuple(t) for t in r["truth"])
        n = r["feeder"]["n"]
        tree = canonical(tuple(t) for t in r["arms"][dict(PROP="WGT", SB="SB")[arm]]["tree"] if 2 <= len(t) < n)
        T0, T1 = canonical(reduced(truth, at)), canonical(reduced(tree, at))
        assert set(T0) == set(canonical(new.truth()[0])), x
        q = dict(feeder=x, draw=int(k), days=int(d), method=arm)
        for w, t, g, m in (("all", tree, truth, n), ("kept", T1, T0, len(at))):
            hit = len(set(t) & set(g))
            if w == "kept":
                right = mc.right_paths(t, new)[0]
            else:                                                    # the whole path of a customer: every line above it, no other
                up = lambda S, i: {C for C in S if i in C}
                right = sum(up(t, i) == up(g, i) for i in range(m))
            q[w] = dict(mast=100*metrics(t, g, m)["mast_size"]/m, path=100*right/m, f1=200*hit/(len(t)+len(g)), found=hit, true=len(g), false=len(t)-hit, exact=set(t) == set(g), n=m)
        gone = set(range(n))-set(at)
        m = metrics(tree, truth, n)
        q["lost"] = round(n-m["mast_size"])
        q["both"] = 100*mean([sum(1 for t in tree if i in t) == sum(1 for t in truth if i in t) for i in gone])
        res.append(q)
    json.dump(res, open(js, "w"))
    pick = lambda a, d, x=None: [q for q in res if q["method"] == a and q["days"] == d and x in (None, q["feeder"])]
    by = lambda a, d, f: [mean([f(q) for q in pick(a, d, x)]) for x in ORDER]
    L = ["# P0.4: the RF2 trees measured on the kept customers only", "",
         "Offline evaluation sensitivity, written by `sf_rescore.py`. Same stored trees, same measurements (load x 3, all customers present); only the customers counted differ. Mean of the two draws.", "",
         "## MAST accuracy, %: all customers -> kept customers", "", "| feeder | "+" | ".join(f"PROP {d} days" for d in DAYS)+" | "+" | ".join(f"SB {d} days" for d in DAYS)+" |", "|---|"+"---|"*8]
    for x in ORDER:
        L.append(f"| {x} | "+" | ".join(f"{mean([q['all']['mast'] for q in pick(a, d, x)]):.1f} -> {mean([q['kept']['mast'] for q in pick(a, d, x)]):.1f}" for a in ("PROP", "SB") for d in DAYS)+" |")
    L.append("| **seven** | "+" | ".join(f"**{mean(by(a, d, lambda q: q['all']['mast'])):.1f} -> {mean(by(a, d, lambda q: q['kept']['mast'])):.1f}**" for a in ("PROP", "SB") for d in DAYS)+" |")
    L += ["", "## All measures, mean of the seven feeders", "", "| method | days | change of MAST, points [interval over feeders] | complete paths % | line F1 % | exact lines of true | false lines a tree | exact trees of 14 |", "|---|---:|---|---|---|---|---|---|"]
    for a in ("PROP", "SB"):
        for d in DAYS:
            f = lambda w, z: mean(by(a, d, lambda q: q[w][z]))
            s = lambda w, z: sum(q[w][z] for q in pick(a, d))
            D = [u-v for u, v in zip(by(a, d, lambda q: q["kept"]["mast"]), by(a, d, lambda q: q["all"]["mast"]))]
            L.append(f"| {a} | {d} | {interval(D)} | {f('all', 'path'):.1f} -> {f('kept', 'path'):.1f} | {f('all', 'f1'):.1f} -> {f('kept', 'f1'):.1f} | {s('all', 'found')} of {s('all', 'true')} -> {s('kept', 'found')} of {s('kept', 'true')} "
                     f"| {f('all', 'false'):.2f} -> {f('kept', 'false'):.2f} | {s('all', 'exact')} -> {s('kept', 'exact')} |")
    open(md, "w", encoding="utf-8", newline="\n").write("\n".join(L)+"\n")
    print("\n".join(L))


if __name__ == "__main__":
    main(*sys.argv[1:])
