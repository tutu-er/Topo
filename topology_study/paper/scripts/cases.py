"""The 96 development cases (seeds 81-86): networks, meters, participants and measured quantities, for Table I and the
feeder figure. Writes OUT/cases.json. Nothing is identified or solved.

    PYTHONPATH=<topology_study at fbe496d> python -B cases.py OUT
"""
import json
import os
import sys

import numpy as np

from ptid.runs import households, main_cases as mc

LAYOUTS = ("A1", "A2s2", "A2p", "N0", "M1", "M2s", "M2p", "M0")


def main(out):
    R = {}
    for f in mc.main_instances(range(81, 87), LAYOUTS, 2, "dev"):
        p, v0 = f.demand()
        net, labels = f.network()
        z = {(e["from_bus"], e["to_bus"]): e["r_ohm"] for e in net["branches"]}
        d = dict(n=f.n, layout=f.label.split("_")[2], seed=f.seed, kids=[list(map(int, k)) for k in f.kids],
                 meters=[list(map(int, m)) for m in f.kid_meters()],
                 cabinets=[dict(children=list(map(int, c)), r_ohm=float(r), parent=int(q)) for c, r, q in f.roots],
                 lines=[list(map(int, C)) for C in f.truth()[0]], cabinet_lines=[list(map(int, C)) for C in f.root_lines()],
                 hidden_nodes=len(net["buses"])-1-f.n, branches=len(net["branches"]),
                 r_ohm=[min(z.values()), max(z.values())], demand_kw=float(p[:4*144].mean()*mc.BASE_KW))
        if f.der:
            is_mg, kwp, _, bat, kwh, tou = f.mg()
            net_p = f.loads()[0][:4*144]*mc.BASE_KW
            d.update(microgrids=np.flatnonzero(is_mg).tolist(), kwp=float(kwp.sum()), bat_kw=float(bat.sum()),
                     bat_kwh=float(kwh.sum()), net_abs_kw=float(np.abs(net_p).mean()))
        else:
            kind, _ = households.draw(f)
            d.update(batteries=np.flatnonzero(kind == households.BATTERY).tolist(),
                     deferrable=np.flatnonzero(kind == households.LOAD).tolist())
        R[f.name] = d
    with open(os.path.join(out, "cases.json"), "w", encoding="utf-8", newline="\n") as g:
        json.dump(R, g)
    print(len(R), "cases")


if __name__ == "__main__":
    main(sys.argv[1])
