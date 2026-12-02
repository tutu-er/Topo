"""Cabinet certificates with an unmetered load, two ways, on a run_case.py row of a hidden-load case: as the row has
them (when the run counted the load's moves and the same-meters union against the line), and as Algorithm 1 decides
now (node_probe2.certify: the one-meter check over meters, node_label without the same-meters union). Run from
topology_study (the case is rebuilt from the row's layout, seed, draw and hidden load):
    python -B experiments/node_miqp/diagnostics/load_cert_compare.py ROW.json PLACE,SHARE,KIND
"""
import json
import os
import sys

sys.path.insert(0, os.path.join(os.getcwd(), "standalone"))
import cases  # noqa: E402
from topo.runs.node_probe2 import certify  # noqa: E402
from topo.runs.node_study import model_of  # noqa: E402

row = json.load(open(sys.argv[1]))
place, share, kind = sys.argv[2].split(",")
f = cases.case(row["layout"], row["seed"], row["draw"], hidden=(place, float(share), kind))
model, load = model_of(cases.readings(f, 8))
lines = [tuple(C) for C in row["alg1"]["lines"]]
print(f"{f.name}: load modelled {load}; the load's path {row['alg1']['load']['path']} (true "
      f"{[list(C) for C in f.source_lines()]}); place gap {row['alg1']['load']['gap']:.2f}")
for L, old in row["alg1"]["certified"].items():
    new = certify(model, lines, tuple(json.loads(L)), f.n, 60.)
    meters = [i for i in json.loads(L) if i < f.n]
    print(f"  cabinet line of {len(meters)} meters{' + the load' if f.n in json.loads(L) else ''}: before node "
          f"{old['node']}, meter gap {old['meter_gap']:.2f}, certified {old['decided']}; now node {new['node']}, "
          f"meter gap {new['meter_gap']:.2f}, certified {new['decided']}", flush=True)
