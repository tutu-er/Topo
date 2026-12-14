"""Phase O's stage picker (EXPERIMENTS.md, "Phase O"; the rule recorded there before any row). The user (2026-12-14):
"Start with seed 81 at 8+0 and 5+0. Extend promising variants to seeds 82-83, then evaluate 6+0 and 5+1."

The SCREEN of a variant V against XD at one point (8 + 0: main_cases rows; 5 + 0: the rung starts), on the cases both
have: kept = meters in the root-preserving MAST with the truth; V passes when
  (1) its net kept meters are at least -0.5% of all meters at the point, and its worse cases are at most its better
      cases + 1 (seed 81) or + 2 (seeds 81-83);
  (2) it finds at most 1 cabinet line fewer than XD;
  (3) it has no more wrong certificates than XD;
  (4) it has every case XD has (no failed run).
V is PROMISING when it passes at both points.

pick1 (seed 81): "RUN|W" when VB, VC or VWR is promising (XDW's search and its branches run on seeds 82-83), "RUN|N"
when VNR is (XDN's search). XD's search (XD, VR, VP, VA) and XDG run on 82-83 in every case.
pick2 (seeds 81-83, where a variant ran on them; one not extended fails): the 6 + 0 searches ("RUN|6d|W", "RUN|6d|N"
as above; XD's and XDG's run in every case) and the 5 + 1 days: XD and XDG in every case; the promising variants,
simplest first (more steps removed, then the shorter mean 5 + 0 time), at most 5, each as V (its steps removed where
a new tree is finished, the previous leader refined as in XD): "RUN|x5|V"; and for at most 2 of them that are maximal
(no other promising variant removes a superset of their steps), simplest first, the form VL (also removed where a
probing day's end refines the previous leader): "RUN|x5|VL". Usage, from topology_study:
    python -B experiments/node_miqp/phaseO/phaseO_pick.py pick1|pick2 O_DIR"""
import json
import sys
from pathlib import Path

from ptid.method.sets import laminar
from ptid.runs import main_cases as mc

STEPS = dict(VR={"root swap"}, VP={"prune"}, VA={"root swap", "prune"}, VB={"pass swaps", "prune"},
             VC={"pass swaps", "root swap", "prune"}, VWR={"pass swaps", "root swap"}, VNR={"selection", "root swap"})
GROUP = dict(VR="XD", VP="XD", VA="XD", VB="W", VC="W", VWR="W", VNR="N")
REF = dict(XD="XD", W="XDW", N="XDN", G="XDG")      # the search group's file label -> its searching arm
CASES = {}


def rows(path):
    out = []
    if Path(path).exists():
        for line in open(path, encoding="utf-8"):
            try:
                out.append(json.loads(line))
            except json.JSONDecodeError:
                pass
    return out


def case(name):
    if name not in CASES:
        _, _, _, layout, draw, _, seed = name.split("_")
        CASES[name] = mc.make_main(layout, int(seed[1:]), int(draw), "dev")
    return CASES[name]


def measure(name, x):
    tree = x["tree"]
    if not laminar(tree):
        return None
    f = case(name)
    return dict(kept=f.n-mc.mast_metrics(tree, f)["mast_distance"], n=f.n, found=sum(x["found"]),
                wrong=x.get("extra_decided", x.get("wrong", 0)) or 0)


def point(O, seeds, arm, where):
    """{case: measures} of `arm` at 8 + 0 (main_cases rows of its search group) or 5 + 0 (its starts file)."""
    out = {}
    for s in seeds:
        if where == "8d":
            g = GROUP.get(arm, {"XD": "XD", "XDW": "W", "XDN": "N", "XDG": "G"}.get(arm))
            for r in rows(Path(O)/f"o_8d_{g}_{s}.jsonl"):
                if arm in r.get("arms", {}):
                    out[r["feeder"]["name"]] = measure(r["feeder"]["name"], r["arms"][arm])
        else:
            for r in rows(Path(O)/f"starts_o_{arm}_{s}.jsonl"):
                x = r["splits"]["1"]
                out[r["feeder"]] = dict(measure(r["feeder"], x["start"]) or {}, minutes=x.get("seconds", 0)/60)
    return out


def screen(O, seeds, v, slack):
    """(passes at both points, the report lines, mean 5 + 0 minutes)."""
    ok, lines, minutes = True, [], None
    for where in ("8d", "x5"):
        ref, got = point(O, seeds, "XD", where), point(O, seeds, v, where)
        both = [c for c in ref if c in got and ref[c] and got[c]]
        total = sum(ref[c]["n"] for c in both)
        d = [got[c]["kept"]-ref[c]["kept"] for c in both]
        better, worse = sum(x > 0 for x in d), sum(x < 0 for x in d)
        cab = sum(got[c]["found"]-ref[c]["found"] for c in both)
        wrong = sum(got[c]["wrong"] for c in both)-sum(ref[c]["wrong"] for c in both)
        missing = [c for c in ref if c not in got or not got[c]]
        tests = dict(mast=bool(both) and sum(d) >= -.005*total and worse <= better+slack, cabinets=cab >= -1,
                     certificates=wrong <= 0, complete=bool(ref) and not missing)
        ok = ok and all(tests.values())
        if where == "x5" and both:
            minutes = sum(got[c]["minutes"] for c in both)/len(both)
        lines.append(f"{v} {where}: cases {len(both)}, net {sum(d):+d} of {total} meters, better / worse {better} / "
                     f"{worse}, cabinet lines {cab:+d}, wrong certificates {wrong:+d}, missing {len(missing)}: "
                     + ", ".join(f"{k} {'pass' if t else 'FAIL'}" for k, t in tests.items()))
    return ok, lines, minutes


def main(mode, O):
    seeds, slack = (["s81"], 1) if mode == "pick1" else (["s81", "s8283"], 2)
    res = {}
    for v in STEPS:
        ok, lines, minutes = screen(O, seeds, v, slack)
        res[v] = (ok, minutes)
        print("\n".join(lines))
        print(f"{v}: {'PROMISING' if ok else 'not promising'}")
    good = [v for v in STEPS if res[v][0]]
    if mode == "pick1":
        for g in ("W", "N"):
            if any(GROUP[v] == g for v in good):
                print(f"RUN|{g}")
        return
    for g in ("W", "N"):
        if any(GROUP[v] == g for v in good):
            print(f"RUN|6d|{g}")
    order = sorted(good, key=lambda v: (-len(STEPS[v]), res[v][1] if res[v][1] is not None else 1e9))
    for v in order[:5]:
        print(f"RUN|x5|{v}")
    maximal = [v for v in order[:5] if not any(STEPS[v] < STEPS[w] for w in good)]
    for v in maximal[:2]:
        print(f"RUN|x5|{v}L")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
