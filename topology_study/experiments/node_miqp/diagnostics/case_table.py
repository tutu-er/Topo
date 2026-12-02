"""One case's results on every rung (2026-12-02, the user: "give me the now results on m2p"): the nine builders and
the proposed method on 8 days (base rows), the proposed tree polished (8 + 0), the passive starts of 7 + 1 and 6 + 1,
and each probing-day version's tree at 7 + 1 and 6 + 1 (replay rows; a version missing for a rung is left out). Per
row: meters with the right path, those behind cabinets, F1, extra and missing lines, cabinet lines found / certified,
the day's cost. Run from topology_study:
    python -B experiments/node_miqp/diagnostics/case_table.py FEEDER [FEEDER ...]
"""
import json
import sys

from ptid.method.sets import canonical
from ptid.runs import main_cases as mc
from ptid.runs.node_study import grouping_f1, root_lines, truth

E = "experiments/node_miqp/"
BASE, LADDER = "mg_bal81_base.jsonl", "mg_bal81_probe.jsonl"
VERSIONS = {"1": [("old day (as run)", LADDER), ("simplified", "mg_bal81_simple.jsonl"),
                  ("combined", "mg_bal81_7p1_combined.jsonl"), ("combined + end climb", "mg_bal81_7p1_combined_end.jsonl"),
                  ("combined + stakes", "mg_bal81_7p1_stakes.jsonl"),
                  ("combined + stakes + end climb", "mg_bal81_7p1_stakes_end.jsonl")],
            "2": [("simplified", "mg_bal81_6p1.jsonl"), ("combined", "mg_bal81_6p1_combined.jsonl"),
                  ("combined + end climb", "mg_bal81_6p1_combined_end.jsonl"),
                  ("combined + stakes", "mg_bal81_6p1_stakes.jsonl"),
                  ("combined + stakes + end climb", "mg_bal81_6p1_stakes_end.jsonl")]}


def path(tree, i):
    return frozenset(C for C in tree if i in C)


def find(fn, name):
    out = None
    for x in open(E+fn):
        r = json.loads(x)
        label = r["feeder"]["label"] if isinstance(r["feeder"], dict) else r["feeder"]
        if name in label:
            out = r
    return out


def line(f, label, tree, certified=None, cost=None):
    T = canonical(truth(f)[0])
    tree = canonical(tree)
    roots = [tuple(sorted(L)) for L in root_lines(f)]
    behind = sorted({i for L in roots for i in L})
    right = sum(path(tree, i) == path(T, i) for i in range(f.n))
    rb = sum(path(tree, i) == path(T, i) for i in behind)
    found = sum(L in set(tree) for L in roots)
    cert = "—" if certified is None else sum(map(bool, certified))
    return (f"| {label} | {right}/{f.n} ({100*right/f.n:.0f}%) | {rb}/{len(behind)} | {grouping_f1(tree, T):.3f} | "
            f"{len(set(tree)-set(T))} / {len(set(T)-set(tree))} | {found} / {cert} of {len(roots)} | "
            f"{'—' if cost is None else f'{cost:.0f}'} |")


for name in sys.argv[1:]:
    ladder = find(LADDER, name)
    pool, layout, draw, _, seed = ladder["feeder"].replace("main_edp_", "").split("_")
    f = mc.make_main(layout, int(seed[1:]), int(draw), pool)
    base = find(BASE, name)
    print(f"\n### {ladder['feeder']} ({f.n} meters, cabinet lines of {[len(L) for L in root_lines(f)]} meters)\n")
    print("| rung / method | right path | behind cabinets | F1 | extra / missing lines | cabinet lines found / "
          "certified | day's cost (CNY) |")
    print("| --- | ---: | ---: | ---: | ---: | ---: | ---: |")
    for b, t in base["builder_trees"].items():
        print(line(f, f"builder {b}, 8 days", t))
    print(line(f, "proposed (Algorithm 1), 8 days", base["arms"]["D"]["tree"], base["arms"]["D"].get("certified")))
    print(line(f, "proposed + root swap and polish (8 + 0)", ladder["proposed_finished"]["tree"],
               ladder["proposed_finished"]["certified"]))
    for k, days in (("1", 7), ("2", 6)):
        src = ladder if k in ladder["splits"] else find("mg_bal81_6p1.jsonl", name)
        print(line(f, f"{days} passive days", src["splits"][k]["start"]["tree"], src["splits"][k]["start"]["certified"]))
        for label, fn in VERSIONS[k]:
            r = find(fn, name)
            if r is None or k not in r["splits"] or not r["splits"][k]["days"]:
                continue
            d = r["splits"][k]["days"][0]
            print(line(f, f"{days} + 1, {label}", d["tree"], d["certified"], d["cost"]))
