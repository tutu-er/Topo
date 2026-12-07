"""Where do the delivered trees' false lines come from? (2026-12-07, for the branch audit, branch_audit.py.) For every
x + 0 row of the proposed arm: each false line of the delivered tree (meter groupings not in the truth), its builder
votes (how many of the builders' trees hold it) and where it entered: the first tree (the tree MIQP over the vote pool;
neither added by a pass nor swapped in), "pass k" (line generation added it in pass k), or "swapped in" (a pass's line
swap). With the branch audit's rows (OUT of branch_audit.py), each false line is marked when a "joint pays" move of
that tree takes it out (matched by size within the tree).
Run from topology_study (PYTHONPATH set):
    python -B experiments/node_miqp/diagnostics/false_origin.py AUDIT ROWS [ROWS ...]
"""
from collections import Counter
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))


def main():
    from ptid.method.sets import canonical
    from ptid.runs import main_cases as mc
    from wrong_cert_check import feeder, name_of
    audit, paths = sys.argv[1], sys.argv[2:]
    joint, arows = {}, {}
    for x in open(audit):
        a = json.loads(x)
        arows[(a["file"], a["feeder"], a["tree"])] = a
        out = Counter()
        for m in a["missing"]:
            if m["cls"] == "joint pays":
                for s in set(m["joint_out"]):
                    out[s] = max(out[s], m["joint_out"].count(s))
        joint[(a["file"], a["feeder"], a["tree"])] = out
    table, lines, trees = Counter(), [], Counter()
    from ptid.method import mast
    for path in paths:
        for x in open(path):
            r = json.loads(x)
            if "arms" not in r:
                continue
            f = feeder(r, 8)
            n, name = f.n, name_of(r)
            on = lambda T: {C for C in (tuple(sorted(i for i in D if i < n)) for D in T) if 2 <= len(C) < n}
            Tm = {C for C in canonical(f.truth()[0]) if 2 <= len(C) < n}
            xa = r["arms"][mc.proposed_arm(r["arms"])]
            bt = r.get("builder_trees") or {}
            votes = Counter(C for T in (bt.values() if isinstance(bt, dict) else bt) for C in on(T))
            added = {}
            for k, p in enumerate(xa["passes"]):
                for C in on(p["added"]):
                    added.setdefault(C, k)
            swapped = on([s["new"] for s in xa.get("swaps") or []])
            key = (Path(path).name, name, "%d+0" % (f.hours//24))
            left = Counter(joint.get(key, {}))
            if key in arows:                    # the tree's meters lost (n - MAST meters) by the worst class in it
                Xm = on(xa["tree"])
                lost = mast.agreement(sorted(Xm), sorted(Tm), n)[0]
                cls = {e["cls"] for e in arows[key]["missing"]}
                kind = "search (missed or joint pays, >= m)" if cls & {"missed", "joint pays"} else \
                    "margin (< m)" if cls & {"missed, < m", "joint pays, < m"} else \
                    "data or price only" if cls else "no line missing"
                srcs = "E7" if "_test_" in name else "s" + name[-2:]
                trees[(srcs, key[2], kind, "trees")] += 1
                trees[(srcs, key[2], kind, "lost")] += lost
            pool = {C for C, v in votes.items() if v >= 3}
            near = [(C, "pass %d" % k) for C, k in added.items()]+[(C, "swapped in") for C in swapped] + \
                [(C, "vote pool") for C in pool]
            for W in sorted(on(xa["tree"])-Tm, key=len, reverse=True):
                if W in added:
                    origin = "pass %d" % added[W]
                elif W in swapped:
                    origin = "swapped in"
                elif W in pool:
                    origin = "first tree"
                else:       # not a line the search made: the end steps' one-meter polish or root swap changed one
                    C, o = min(near, key=lambda c: (len(set(c[0]) ^ set(W)), c[1])) if near else ((), "?")
                    origin = "end steps (%d meters from a %s line)" % (len(set(C) ^ set(W)), o)
                j = left[len(W)] > 0
                left[len(W)] -= j
                src = "E7" if "_test_" in name else "s" + name[-2:]
                lines.append(dict(file=key[0], case=name.replace("main_edp_", ""), tree=key[2], size=len(W),
                                  votes=votes[W], origin=origin, joint=j))
                table[(src, key[2], "first tree" if origin == "first tree" else "pass 0" if origin == "pass 0"
                       else "later pass" if origin.startswith("pass") else "swapped in" if origin == "swapped in"
                       else "end steps", j)] += 1
    print("| rows | tree | origin | false lines | of them taken out by a joint move that pays |")
    print("| --- | --- | --- | ---: | ---: |")
    for src, tree, origin in sorted({k[:3] for k in table}):
        a, b = table[(src, tree, origin, False)], table[(src, tree, origin, True)]
        print(f"| {src} | {tree} | {origin} | {a+b} | {b} |")
    print()
    print("Meters lost (n - MAST meters) by the worst class of the tree's missing lines:\n")
    print("| rows | tree | class | trees | meters lost |")
    print("| --- | --- | --- | ---: | ---: |")
    for src, tree, kind in sorted({k[:3] for k in trees}):
        print(f"| {src} | {tree} | {kind} | {trees[(src, tree, kind, 'trees')]} | {trees[(src, tree, kind, 'lost')]} |")
    print()
    print("| rows | case | tree | size | builder votes | origin | joint pays |")
    print("| --- | --- | --- | ---: | ---: | --- | --- |")
    for d in lines:
        if d["joint"] or d["size"] >= 10:
            print(f"| {d['file']} | {d['case']} | {d['tree']} | {d['size']} | {d['votes']} | {d['origin']} | "
                  f"{'yes' if d['joint'] else '-'} |")


if __name__ == "__main__":
    main()
