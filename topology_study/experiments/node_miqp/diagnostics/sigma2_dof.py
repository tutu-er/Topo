"""Degrees of freedom of the saturated noise estimate (ptid/method/model.py, saturated_sigma2) per feeder and day
count (2026-12-06: the 3-day runs on the 74-meter feeders stop with ZeroDivisionError there). T hourly readings per
meter; k removed time directions (the constant, and the load's two profiles when the gate models it); observations
(T - k)(n - [gamma == 1]); the saturated columns (every R_ij, X_ij free, symmetric: n(n + 1)) and their rank;
dof = observations - rank (0: the saturated model fits the data exactly, so sigma2 = 0 / 0); sigma2 = sse / dof
against the meter class's value 4 sigma_v^2 1.02^4 (probe.py's trust gate; sigma_v = 5e-4). The same arithmetic as
saturated_sigma2, which is not changed.

Run from topology_study (PYTHONPATH set; Topo310):
    python -B experiments/node_miqp/diagnostics/sigma2_dof.py DAYS[,DAYS] FEEDER[,FEEDER]
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import battery_replay as R                                  # noqa: E402  (case(): a feeder at a day count)
from ptid.method.model import balance, gls_gamma, load_share, time_basis   # noqa: E402
from ptid.runs.node_probe2 import ST                        # noqa: E402
from ptid.runs.node_study import Simulator                  # noqa: E402

CLASS = 4*5e-4**2*1.02**4


def parts(P, Q, Y, gamma, u):
    """saturated_sigma2's steps, returning its counts as well as its residual."""
    T, n = P.shape
    E = time_basis(T, u)
    drop = lambda A: A-E@(E.T@A)
    Pp, Qp, Yp = drop(P), drop(Q), drop(Y-gamma*Y.mean(1, keepdims=True))
    ii, jj = np.triu_indices(n)
    k = np.arange(len(ii))
    cols = []
    for F0 in (Pp, Qp):
        F = np.zeros((T, n, len(ii)))
        F[:, jj, k] = F0[:, ii]
        F[:, ii, k] = F0[:, jj]
        cols.append((F-gamma*F.mean(1, keepdims=True)).reshape(T*n, len(ii)))
    F = np.hstack(cols)
    theta, _, rank, _ = np.linalg.lstsq(F, Yp.ravel(), rcond=1e-10)
    sse = float(np.sum((Yp.ravel()-F@theta)**2))
    obs = (T-E.shape[1])*(n-int(gamma == 1.))
    return T, E.shape[1], obs, int(rank), obs-int(rank), sse


if __name__ == "__main__":
    names = sys.argv[2].split(",")
    for days in map(int, sys.argv[1].split(",")):
        for name in names:
            f = R.case(name, days)
            d = Simulator(f).history()
            P, Q, Y, V0sq = (np.asarray(d[k], float) for k in ("P", "Q", "Y", "V0sq"))
            u = balance(P, Q, Y, V0sq, np.asarray(d["Ppcc"], float), np.asarray(d["Qpcc"], float))
            share = load_share(P, u)
            if abs(share) < ST.gate:
                u = None
            gamma = gls_gamma(V0sq, Y)
            T, k, obs, rank, dof, sse = parts(P, Q, Y, gamma, u)
            s2 = sse/dof if dof > 0 else float("nan")
            print(f"{days} days {name.replace('main_edp_dev_', '')}: n {P.shape[1]}, T {T}, k {k} (load modelled "
                  f"{u is not None}), observations {obs}, rank {rank} of {P.shape[1]*(P.shape[1]+1)} columns, dof {dof}, "
                  f"sigma2 {s2:.3e} ({s2/CLASS:.2f} of the meter class's {CLASS:.3e})", flush=True)
