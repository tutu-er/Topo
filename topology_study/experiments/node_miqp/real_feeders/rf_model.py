"""PROP's own model and score (ptid.method.model) on the real-feeder cases, on a small computer (PLAN_RF.md, section 3).

The only heavy step of a Model is its noise variance sigma2, the residual of the saturated model. `sigma2_blocks` computes the same
number from blocks of hours (a QR of one block after the other), with about a tenth of the memory. Where a stored run has the case,
sigma2 follows from its stored H instead, and the two ways are compared (`rf_model.py check`). Values are kept in runs_mirror/RFX/sigma.json."""

from __future__ import annotations

import json
import os
import sys
import time
from pathlib import Path

import numpy as np

import rf_cases as C

MIRROR = Path(os.environ.get("RF_MIRROR", "C:/0-workspace/Topo/runs_mirror"))
STORE = MIRROR/"RFX"/"sigma.json"


def sigma2_blocks(P, Q, Y, gamma, u=None, rows=None):
    """saturated_sigma2 (model.py) in blocks. Columns that are zero in every hour (two meters without load) or that
    repeat others are left out, as lstsq's rank does. Only for the case without an unmetered load."""
    assert u is None
    T, n = P.shape
    c = lambda A: A-A.mean(0)
    Pp, Qp, Yp = c(P), c(Q), c(Y-gamma*Y.mean(1, keepdims=True))
    ii, jj = np.triu_indices(n)
    live = [np.flatnonzero((np.abs(F).sum(0)[ii] > 0) | (np.abs(F).sum(0)[jj] > 0)) for F in (Pp, Qp)]
    m = sum(map(len, live))
    block = max(1, (rows or int(1.2*m))//n)
    R = np.zeros((0, m+1))
    for a in range(0, T, block):
        t = slice(a, min(a+block, T))
        h = t.stop-t.start
        X = np.zeros((h*n, m+1))
        at = 0
        for F0, k in zip((Pp, Qp), live):
            F = np.zeros((h, n, len(k)))
            j = np.arange(len(k))
            F[:, jj[k], j] = F0[t][:, ii[k]]
            F[:, ii[k], j] = F0[t][:, jj[k]]
            F -= gamma*F.mean(1, keepdims=True)
            X[:, at:at+len(k)] = F.reshape(h*n, len(k))
            at += len(k)
        X[:, m] = Yp[t].ravel()
        R = np.linalg.qr(np.vstack([R, X]), mode="r")
        del X
    d = np.abs(np.diag(R)[:m])
    free = d > 1e-10*d.max()                             # a customer with load in a single hour: its P and Q columns are one direction
    if not free.all():
        R = np.linalg.qr(R[:, np.r_[np.flatnonzero(free), m]], mode="r")
        m = int(free.sum())
    return float(R[m, m]**2)/((T-1)*n-m)


def _store():
    return json.loads(STORE.read_text()) if STORE.exists() else {}


def model(data, sigma2=None):
    """node_study.model_of(data) without the memory: sigma2 given, from the store, or by blocks. Returns the Model."""
    from ptid.method import model as M
    key = C.digest(data)
    kept = _store()
    sigma2 = sigma2 or (kept[key]["sigma2"] if key in kept else None)
    u = M.balance(*(data[k] for k in ("P", "Q", "Y", "V0sq", "Ppcc", "Qpcc")))
    assert abs(M.load_share(data["P"], u)) < M.GATE, "the unmetered load would be modelled"
    old = M.saturated_sigma2
    t0 = time.time()
    M.saturated_sigma2 = (lambda *a: sigma2) if sigma2 else sigma2_blocks
    try:
        m = M.Model(data["P"], data["Q"], data["Y"], data["V0sq"])
    finally:
        M.saturated_sigma2 = old
    assert m.penalty == "p2" and m.p_s == 2
    if key not in kept:
        kept = _store()
        kept[key] = dict(sigma2=m.sigma2, seconds=round(time.time()-t0, 1), T=m.T, n=m.n)
        t = STORE.with_suffix(".part")
        t.write_text(json.dumps(kept, indent=0))
        os.replace(t, STORE)
    return m


def on(m, data):
    """The model's normalisation, noise scale and price on other readings of the same hours (PLAN_RF.md, section 3)."""
    import copy
    k = copy.copy(m)
    k.Pt, k.Qt = data["P"]-data["P"].mean(0), data["Q"]-data["Q"].mean(0)
    Y = data["Y"]-m.gamma*data["Y"].mean(1, keepdims=True)
    k.Yt = Y-Y.mean(0)
    k.yy = float(np.sum(k.Yt**2))/m.sigma2
    return k


def stored_sigma2(m1, tree, H):
    """sigma2 of a stored run from its H, its tree and a model whose sigma2 is 1: H = RSS / (2 sigma2) + beta |tree|."""
    from ptid.method.model import Fitter
    return Fitter(m1, tree).rss(tree)[0]/2/(H-m1.beta*len(tree))


def of_row(row):
    """(case, readings, model) of a PROP row, old (1 milliohm, E15's start) or of RF2 (its own threshold, start and noise stream). sigma2 comes from the
    row's own H, and the row's H of the true tree and its price are the checks."""
    from ptid.method.model import Fitter
    from ptid.method.sets import canonical
    f = C.make(row["layout"], row["draw"], row["days"], row["feeder"]["start"], row.get("ohm", 1.)*1e-3)
    from ptid.runs.node_study import Simulator
    data = C.meter_noise(Simulator(f), stream=row.get("stream")).history()
    tree, truth = canonical(tuple(c) for c in row["arms"]["WGT"]["tree"]), canonical(f.truth()[0])
    m = model(data, stored_sigma2(_unit(data), tree, row["H"]["found"]))
    assert abs(Fitter(m, truth).crit(truth)*m.N/2-row["H"]["true"]) < 1e-3 and abs(m.beta-row["penalty"]["beta"]) < 1e-9, "not the run's data"
    return f, data, m


def rows():
    """The 98 valid rows of the test of 2026-12-23 (18 of them the repaired ones), by key."""
    out = {}
    for x in open(MIRROR/"RF_repaired"/"rows.jsonl", encoding="utf-8"):
        r = json.loads(x)
        out[r["key"]] = r
    return out


def learn():
    """sigma2 of the 48 old cases from their stored PROP rows; the stored H of the true tree is the check."""
    from ptid.method.model import Fitter
    from ptid.method.sets import canonical
    R, worst = rows(), 0.
    for x in C.FEEDERS+C.APART:
        for k in C.DRAWS:
            for d in (8, 12, 16):
                r = R[f"{x}|{k}|{d}|PROP"]
                f = C.make(x, k, d, None, C.OLD)
                data = C.history(f)
                m1 = _unit(data)
                tree, truth = canonical(tuple(c) for c in r["arms"]["WGT"]["tree"]), canonical(f.truth()[0])
                s = stored_sigma2(m1, tree, r["H"]["found"])
                m = model(data, s)
                off = abs(Fitter(m, truth).crit(truth)*m.N/2-r["H"]["true"])
                worst = max(worst, off)
                assert off < 1e-4 and abs(m.beta-r["penalty"]["beta"]) < 1e-9, (x, k, d, off)
    print(f"sigma2 of 48 old cases from the stored H; the stored H of the true trees is met within {worst:.1e}")


def _unit(data):
    from ptid.method import model as M
    old, M.saturated_sigma2 = M.saturated_sigma2, lambda *a: 1.
    try:
        return M.Model(data["P"], data["Q"], data["Y"], data["V0sq"])
    finally:
        M.saturated_sigma2 = old


def check(names):
    """The block computation against the stored value."""
    from ptid.method import model as M
    kept = _store()
    for name in names:
        x, k, d = name.split(",")
        data = C.history(C.make(x, int(k), int(d), None, C.OLD))
        t0 = time.time()
        s = sigma2_blocks(data["P"], data["Q"], data["Y"], M.gls_gamma(data["V0sq"], data["Y"]))
        want = kept[C.digest(data)]["sigma2"]
        print(f"{name}: {s:.12e} stored {want:.12e} relative difference {s/want-1:+.1e}, {time.time()-t0:.0f} s", flush=True)


if __name__ == "__main__":
    dict(learn=learn, check=lambda: check(sys.argv[2:]))[sys.argv[1]]()
