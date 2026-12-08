"""CF1, CF1b, CF2 (phaseH/search_analysis.md; development seeds only): the proposed arm's trees of several runs of the
same cases, case by case: meters lost (n - MAST) against the truth per run, and which runs delivered the same tree.
usage: cf_compare.py A=rows.jsonl B1=rows.jsonl ..."""
import json, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from ptid.method import mast
from ptid.method.sets import canonical
from ptid.runs import main_cases as mc
from end_strategies import on_meters

runs = [a.split("=", 1) for a in sys.argv[1:]]
trees = {}
for label, p in runs:
    for x in open(p):
        r = json.loads(x)
        a = r["arms"][mc.proposed_arm(r["arms"])]
        trees.setdefault(r["feeder"]["name"], {})[label] = a["tree"]
labels = [l for l, _ in runs]
print("| case | " + " | ".join("lost %s" % l for l in labels) + " | same trees |")
print("|---|" + "---:|"*len(labels) + "---|")
tot = {l: 0 for l in labels}
differ = 0
for name in sorted(trees):
    T = trees[name]
    if len(T) < len(labels):
        continue
    pool, layout, draw, _, seed = name.replace("main_edp_", "").split("_")
    f = mc.make_main(layout, int(seed[1:]), int(draw), pool)
    n = f.n
    Tm = sorted(on_meters(canonical(f.truth()[0]), n))
    m = {l: mast.agreement(sorted(on_meters(T[l], n)), Tm, n)[0] for l in labels}
    for l in labels:
        tot[l] += m[l]
    keys = {l: frozenset(on_meters(canonical(T[l]), n)) for l in labels}
    groups = []
    for l in labels:
        for g in groups:
            if keys[g[0]] == keys[l]:
                g.append(l)
                break
        else:
            groups.append([l])
    differ += len(groups) > 1
    print("| %s (n %d) | %s | %s |" % (name.replace("main_edp_dev_", ""), n, " | ".join(str(m[l]) for l in labels),
                                       " / ".join("=".join(g) for g in groups)))
print("| total | %s | %d cases differ |" % (" | ".join(str(tot[l]) for l in labels), differ))
