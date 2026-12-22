"""The full false-certificate check (experiments/node_miqp/diagnostics/wrong_cert_check.py) on PROP's stored passive
trees (8 + 0 and 6 + 0). The rows of the ablation batch hold only the restricted count (false lines over half the
meters). Offline: the trees are the stored ones; nothing is searched again. For every row with a false cabinet line the
feeder and its data are rebuilt from the row, the rebuilt model's eta, beta and N must equal the row's, and every false
cabinet line is certified as the method certifies (node flip test and one-meter check at m, 60 s per node MIQP).

PTID_PENALTY=p2, PYTHONPATH = a topology_study checkout at fbe496d, run from it:
    python -B .../passive_full_check.py OUT.json ROWS.jsonl [ROWS.jsonl ...] [--arm WGT]
"""
import argparse
import json
import os
import sys
import time


def main():
    p = argparse.ArgumentParser()
    p.add_argument("out")
    p.add_argument("rows", nargs="+")
    p.add_argument("--arm", default="WGT")
    a = p.parse_args()
    sys.path.insert(0, os.path.join("experiments", "node_miqp", "diagnostics"))
    from wrong_cert_check import certify_all, false_cabinets, feeder, model_for, name_of
    from ptid.runs.node_study import Simulator
    out = {}
    for fn in a.rows:
        key, t0, trees = os.path.basename(fn), time.time(), 0
        res = out[key] = dict(arm=a.arm, trees=0, false_cabinets=0, certified_true=0, found=0, full_wrong=0, cases=[])
        for r in (json.loads(x) for x in open(fn, encoding="utf-8") if x.strip()):
            x = r["arms"][a.arm]
            f = feeder(r, 8)
            res["trees"] += 1
            res["found"] += sum(x["found"])
            res["certified_true"] += sum(x["certified"])
            lines, false = false_cabinets(f, x["tree"])
            res["false_cabinets"] += len(false)
            if not false:
                continue
            model = model_for(Simulator(f).history(), lines, f.n, r.get("load_modelled"))
            q = r["penalty"]
            same = [abs(model.eta-q["eta"]), abs(model.beta-q["beta"]), abs(model.N-q["N"])]
            if max(same) > 1e-9:
                raise SystemExit(f"{name_of(r)}: the rebuilt model differs from the row's: {same}")
            got = certify_all(model, lines, false, f.n, 60.)
            res["full_wrong"] += sum(c["decided"] for c in got)
            res["cases"].append(dict(case=name_of(r), lines=got))
            print(key, name_of(r), [(c["size"], c["node"], c["node_gap"], c["meter_gap"]) for c in got], flush=True)
        res["seconds"] = round(time.time()-t0, 1)
        print(key, {k: v for k, v in res.items() if k != "cases"}, flush=True)
        with open(a.out, "w", encoding="utf-8", newline="\n") as g:
            json.dump(out, g, indent=1)


if __name__ == "__main__":
    main()
