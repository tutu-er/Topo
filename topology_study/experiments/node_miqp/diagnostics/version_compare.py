"""Two versions of the method on the same development cases, case by case (EXPERIMENTS.md phase I: X240S against
X240; development seeds only). Each tree kind pairs the old and the new rows of one kind:
    5+0, 6+0, 8+0   main_cases run rows (the proposed arm's tree, the one arm that is not a baseline)
    start, 5+1      the rung rows of day_replay.py (split 1's start tree, and its day's end tree)
Per kind: every case whose tree differs, with MAST accuracy first (meters kept in the agreement with the truth), then
meters with the right path, those behind the cabinets, F1, extra lines, cabinet lines certified and wrong certificates,
and the new version's root split step (`root_split`: each large root line tried, the pair's meters, dH, kept); then the
totals, the cases better / equal / worse on MAST, and per layout. A tree that differs where no split was kept is the
time-limited solves' run-to-run variation (CF1, CF2), not the step. The gate of phase I: no tree where a split was kept
loses MAST meters, no wrong certificate. Last, x + 1 against (x + 1) + 0 (5+1 against 6+0) case by case in each
version, when both kinds are given.
Run from topology_study:
    python -B experiments/node_miqp/diagnostics/version_compare.py --old KIND=ROWS[,ROWS...] ... --new KIND=ROWS... ...
"""
import argparse
import collections
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
KINDS = ("5+0", "6+0", "8+0", "start", "5+1")


def trees(spec):
    """{kind: {case: (tree record, split record or None)}} from KIND=ROWS[,ROWS...] arguments."""
    from ptid.runs import main_cases as mc
    out = collections.defaultdict(dict)
    for s in spec:
        kind, files = s.split("=", 1)
        assert kind in KINDS, kind
        for p in files.split(","):
            for x in open(p):
                r = json.loads(x)
                name = r["feeder"]["name"] if isinstance(r["feeder"], dict) else r["feeder"]
                if kind.endswith("+0"):
                    d = r["arms"][mc.proposed_arm(r["arms"])]
                    out[kind][name] = (d, d.get("root_split"))
                else:
                    S = r["splits"]["1"]
                    d = S["start"] if kind == "start" else (S["days"] or [None])[-1]
                    if d is not None:
                        out[kind][name] = (d, d.get("root_split"))
    return out


def split_text(sp):
    if sp is None:
        return "-"
    return "; ".join("%d (%d kids, %s%s)%s" % (
        x["meters"], x["children"], "status %d" % x["status"],
        ", pair %s dH %+.1f" % ("+".join(map(str, x["pair"])), x["dH"]) if "pair" in x else "",
        " KEPT" if x["kept"] else "") for x in sp) or "none tried"


def main():
    from ladder_accuracy import feeder_of, score
    p = argparse.ArgumentParser()
    p.add_argument("--old", nargs="+", required=True)
    p.add_argument("--new", nargs="+", required=True)
    a = p.parse_args()
    old, new = trees(a.old), trees(a.new)
    feeders, gate, lay = {}, [], collections.Counter()
    S = {}
    for kind in KINDS:
        cases = sorted(set(old.get(kind, {})) & set(new.get(kind, {})))
        if not cases:
            continue
        tot = collections.Counter()
        print("\n## %s: %d cases in both\n" % (kind, len(cases)))
        print("| case | MAST kept old -> new | right paths | behind cabinets | F1 | extra lines | certified | wrong |"
              " new version's split step |")
        print("|---|---|---|---|---|---|---|---|---|")
        for c in cases:
            f = feeders.setdefault(c, feeder_of(c))
            (do, _), (dn, sp) = old[kind][c], new[kind][c]
            so, sn = score(f, do), score(f, dn)
            S[kind, "old", c], S[kind, "new", c] = so["mast"], sn["mast"]
            kept = any(x["kept"] for x in sp or [])
            layout = c.replace("main_edp_dev_", "").split("_")[0]
            for k in ("mast", "right", "right_b", "nb", "n", "extra", "cert", "lines"):
                tot["old " + k] += so[k] or 0
                tot["new " + k] += sn[k] or 0
            tot["old wrong"] += so["wrong"] or 0
            tot["new wrong"] += sn["wrong"] or 0
            d = sn["mast"]-so["mast"]
            tot["better" if d > 0 else "worse" if d < 0 else "equal"] += 1
            tot["kept"] += kept
            lay[layout, kind, "old"] += so["mast"]
            lay[layout, kind, "new"] += sn["mast"]
            lay[layout, kind, "n"] += so["n"]
            if kept and d < 0:
                gate.append((kind, c, so["mast"], sn["mast"]))
            same = sorted(map(tuple, do["tree"])) == sorted(map(tuple, dn["tree"]))
            if not same or sp:
                print("| %s | %d -> %d%s | %d -> %d | %d -> %d | %.3f -> %.3f | %d -> %d | %d -> %d | %s -> %s | %s |"
                      % (c.replace("main_edp_dev_", ""), so["mast"], sn["mast"], "" if same else " (tree differs)",
                         so["right"], sn["right"], so["right_b"], sn["right_b"], so["f1"], sn["f1"], so["extra"],
                         sn["extra"], so["cert"], sn["cert"], so["wrong"], sn["wrong"], split_text(sp)))
        n = tot["old n"]
        print("\n%s totals: MAST %d -> %d of %d (%.1f%% -> %.1f%%); right paths %d -> %d; behind cabinets %d -> %d of %d;"
              " extra lines %d -> %d; certified %d -> %d of %d; wrong %d -> %d; cases better %d, equal %d, worse %d;"
              " split kept on %d" % (kind, tot["old mast"], tot["new mast"], n, 100*tot["old mast"]/n,
                                     100*tot["new mast"]/n, tot["old right"], tot["new right"], tot["old right_b"],
                                     tot["new right_b"], tot["old nb"], tot["old extra"], tot["new extra"],
                                     tot["old cert"], tot["new cert"], tot["old lines"], tot["old wrong"],
                                     tot["new wrong"], tot["better"], tot["equal"], tot["worse"], tot["kept"]))
    print("\n## Per layout: MAST kept, old -> new\n")
    kinds = [k for k in KINDS if any(key[1] == k for key in lay)]
    print("| layout | " + " | ".join(kinds) + " |")
    print("|---|" + "---|"*len(kinds))
    for L in sorted({key[0] for key in lay}):
        print("| %s | %s |" % (L, " | ".join("%d -> %d of %d" % (lay[L, k, "old"], lay[L, k, "new"], lay[L, k, "n"])
                                             if lay[L, k, "n"] else "-" for k in kinds)))
    print("\n## The gate: trees where a split was kept and MAST fell: %s" % (
        "none" if not gate else ", ".join("%s %s %d -> %d" % g for g in gate)))
    if any(k[0] == "5+1" for k in S) and any(k[0] == "6+0" for k in S):
        print("\n## x + 1 against (x + 1) + 0: 5+1 against 6+0, case by case on MAST\n")
        for v in ("old", "new"):
            cases = sorted({c for (k, w, c) in S if k == "5+1" and w == v} & {c for (k, w, c) in S
                                                                               if k == "6+0" and w == v})
            c = collections.Counter("better" if S["5+1", v, x] > S["6+0", v, x] else "worse"
                                    if S["5+1", v, x] < S["6+0", v, x] else "equal" for x in cases)
            print("- %s version, %d cases: 5+1 better on %d, equal on %d, worse on %d; worse: %s" % (
                v, len(cases), c["better"], c["equal"], c["worse"],
                ", ".join("%s (%d < %d)" % (x.replace("main_edp_dev_", ""), S["5+1", v, x], S["6+0", v, x])
                          for x in cases if S["5+1", v, x] < S["6+0", v, x]) or "none"))


if __name__ == "__main__":
    main()
