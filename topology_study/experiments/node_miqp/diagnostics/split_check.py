"""identify before and after a refactor: run every arm's settings on the small check feeders and save what identify
returns (tree, lines, stop, passes, labels and anchors, first tree), so two versions of the code can be compared
(2026-12-02: identify split into the revised Algorithm 1 and anchored.py). Run from topology_study:
    python -B experiments/node_miqp/diagnostics/split_check.py OUT.json          # then, after the change:
    python -B experiments/node_miqp/diagnostics/split_check.py NEW.json --compare OUT.json
"""
import json
import sys
from concurrent.futures import ProcessPoolExecutor

JOBS = [(0, a) for a in ("B", "L", "D", "N", "P", "S", "S2")] + [(1, a) for a in ("D", "S", "S2")]


def job(args):
    which, arm = args
    from ptid.method.identify import identify
    from ptid.runs import main_cases as mc
    from ptid.runs.node_study import Feeder, Simulator
    f = (Feeder(blocks=6, per=2, shared=(0, 2, 3), r_shared=.012, excitation=.32, hours=72, seed=3),
         Feeder(blocks=14, per=2, shared=(0, 3, 5, 9), r_shared=.012, excitation=.32, hours=192, seed=5))[which]
    data = Simulator(f).history()
    st = mc.arm_settings(mc.limits("mid"))[arm]
    r = identify(data["P"], data["Q"], data["Y"], data["V0sq"], data["Ppcc"], data["Qpcc"], st)
    key = lambda T: sorted(map(list, T))
    return f"{f.n} meters, {arm}", dict(
        tree=key(r["tree"]), lines=key(r["lines"]), stop=r["stop"], passes=len([x for x in r["rounds"] if "price" in x]),
        labels=sorted((x["grouping"], x["label"]) for x in r["labels"]), anchors=key(r["anchors"]),
        first=key(r["first"]["tree"]), first_status=r["first"]["status"], gate=r["gate"]["load"])


if __name__ == "__main__":
    out = {}
    with ProcessPoolExecutor(4) as pool:
        for name, res in pool.map(job, JOBS):
            out[name] = res
            print(name, res["stop"], len(res["tree"]), "lines", flush=True)
    json.dump(out, open(sys.argv[1], "w"), indent=1)
    out = json.load(open(sys.argv[1]))     # compared as saved (tuples become lists), as the earlier run's file is
    if "--compare" in sys.argv:
        old = json.load(open(sys.argv[sys.argv.index("--compare")+1]))
        diff = {k: [f for f in old[k] if old[k][f] != out[k][f]] for k in old if old[k] != out.get(k)}
        print("SAME for every arm" if not diff else f"DIFFERENT: {diff}")
