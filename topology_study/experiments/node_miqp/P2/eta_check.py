import sys, json, math, numpy as np
from types import SimpleNamespace
from ptid.runs.main_cases import instances, with_settings
from ptid.runs.node_study import Simulator, model_of
days = int(sys.argv[1]); seeds = [int(s) for s in sys.argv[2].split(",")]
L = ["A1","A2s2","A2p","N0","M1","M2s","M2p","M0"]
args = SimpleNamespace(days=days, v_noise=0, cable_scale=1.)
cases = with_settings(instances(seeds, layouts=L, per_seed=2), args)
def eta_of(P, Q):
    Pc, Qc = P-P.mean(0), Q-Q.mean(0)
    G = np.array([[np.sum(Pc*Pc), np.sum(Pc*Qc)], [np.sum(Pc*Qc), np.sum(Qc*Qc)]])
    w = np.linalg.eigvalsh(G); return w[0]/w[1]
for f in cases:
    d = Simulator(f).history()
    m, load = model_of(d)
    T, n = d["P"].shape; N = T*n
    e_meter = eta_of(d["P"], d["Q"])            # sum over meters of own centred P,Q
    e_flow = eta_of(m.Pt, m.Qt)                 # model leaves (incl. load leaf if modelled)
    print(json.dumps(dict(name=f.name, seed=f.seed if hasattr(f,"seed") else None, n=n, T=T, N=N, load=load,
                          eta_meter=e_meter, eta_leaves=e_flow)), flush=True)
