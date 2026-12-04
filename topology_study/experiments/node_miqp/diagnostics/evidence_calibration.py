"""Does an hour's order deliver the evidence the probing day predicts? (2026-11-30)

On the seed-81 certificate-driven days (main_cab_probe_cert_*.jsonl) the gaps of the open questions grew by 0.43-0.51
of the evidence predicted for the orders (A2p_0: -2.8 against 15.7). This replays logged days hour by hour, with the
logged orders, and compares three numbers per open question and hour:
  pred     the day's prediction, e_R(u) = q_R(u) / 2 (probe.prediction + separation, eq. 13): the order's effect from
           the fitted r and x (capped at probe.RB_MAX), the parameter covariance at the passive flows, parameters at a
           bound held fixed, half the leader's and half the rival's covariance
  refit    the rival's refit: after the hour the rival re-estimates its parameters on all data, so the hour adds
           (1/2) r' Sigma_R(u)^-1 r to its H, r = the hour's residual under the rival, Sigma_R(u) = sigma^2 I + Phi_R(u)
           C_R Phi_R(u)' with Phi_R(u) the rival's design at the ORDERED flows and C_R = G_R^+ over ALL its parameters
           (the exact increase of a linear least-squares fit's RSS when one block of rows is added). With the leader
           true, the expected gap change is about d(u)' Sigma_R(u)^-1 d(u) / 2.
  real     the gap's change over the hour (both trees refitted on all data, sigma^2 re-estimated)
and whether the leader or the rival is closer to the true tree (lines in the symmetric difference).
Run from topology_study (one process per day replayed):
    python -B experiments/node_miqp/diagnostics/evidence_calibration.py ROWS FEEDER SPLIT > OUT.jsonl
"""
import json
import sys

import numpy as np

from ptid.method import probe
from ptid.method.model import Fitter
from ptid.method.sets import basis, canonical
from ptid.runs import main_cases as mc, probe_cert as P
from ptid.runs.node_probe2 import polish
from ptid.runs.node_study import BASE_KW, Simulator, join, model_of, score


def design(model, family, fc, u, tan):
    """The fitted tree's S-weighted prediction for the hour with the order u (pu at the meters), its design Phi(u)
    (n x 2k) and the covariance of all its parameters, G^+."""
    fam = canonical([*family, *basis(model.leaves)])
    fit = Fitter(model, fam)
    theta = fit.rss(fam)[1]
    n = model.n
    Z = np.zeros((len(fam), model.leaves))
    for j, C in enumerate(fam):
        Z[j, list(C)] = 1.
    Zm = Z[:, :n]
    W = Zm-model.gamma*Zm.mean(1, keepdims=True)
    du = np.zeros(len(fc["p"]))
    du[:n] = u
    Phi = 2*np.hstack([W.T*(Z@(fc["p"]+du)), W.T*(Z@(fc["q"]+tan*du))])   # 2 P r + 2 Q x, as Model.gram
    return Phi@theta, Phi, np.linalg.pinv(fit.G, rcond=1e-12, hermitian=True)


def refit_evidence(lead, rival, sigma2):
    """d' Sigma_R^-1 d / 2 with Sigma_R = sigma^2 I + Phi_R C_R Phi_R' (the rival's refit absorbs the rest)."""
    (sl, _, _), (sr, Phi, C) = lead, rival
    d = sl-sr
    S = sigma2*np.eye(len(d))+Phi@C@Phi.T
    return float(d@np.linalg.solve(S, d))/2


def dist(T, truth):
    return len(set(canonical(T)) ^ set(truth))


def replay(rows_file, feeder, split):
    rows = [json.loads(line) for line in open(rows_file)]
    row = next(r for r in rows if feeder in r["feeder"])
    mc.probe_settings((12, 2000, 30000, 20000), row.get("switches") or ())
    _, label, draw, _, seed = row["feeder"].replace("main_edp_", "").split("_")
    layout = label
    f = mc.make_main(layout, int(seed[1:]), int(draw), row["feeder"].split("_")[2])
    truth = canonical(f.truth()[0])
    sim = Simulator(f)
    k = int(split)
    start = f.hours-24*k
    data = sim.hours(0, start)
    S = row["splits"][split]
    tree = S["start"]["tree"]
    for d, day in enumerate(S["days"]):
        first = start+24*d
        model, _ = model_of(data)
        tree, _ = polish(model, tree, f.n)
        trees, _ = P.questions(model, tree, P.SECONDS)
        for h, entry in enumerate(day["hourly"]):
            model, _ = model_of(data)
            H = {q: score(model, T) for q, T in trees.items()}
            lead = min(H, key=H.get)
            u = np.zeros(f.n)
            for i, kw in (entry["order"] or {}).items():
                u[int(i)] = kw/BASE_KW
            open_ = {q: H[q]-H[lead] for q in H if q != lead and H[q]-H[lead] < P.M}
            out = {}
            if open_:
                fc = dict(probe.forecast(data, data["P"], data["Q"], first+h), tan=P.ORDER_TAN)
                pred = {q: probe.prediction(model, trees[q], fc) for q in [lead, *open_]}
                des = {q: design(model, trees[q], fc, u, P.ORDER_TAN) for q in [lead, *open_]}
                des0 = {q: design(model, trees[q], fc, 0*u, P.ORDER_TAN) for q in [lead, *open_]}
                for q in open_:
                    sep = probe.separation(pred[lead], pred[q], model.sigma2)
                    out[q] = dict(pred=P.evidence({q: sep}, u)[q], pred0=P.evidence({q: sep}, 0*u)[q],
                                  refit=refit_evidence(des[lead], des[q], model.sigma2),
                                  refit0=refit_evidence(des0[lead], des0[q], model.sigma2))
            data = join(data, sim.hours(first+h, 1, u if u.any() else None, P.ORDER_TAN*u if u.any() else None))
            if out:
                model, _ = model_of(data)
                H2 = {q: score(model, trees[q]) for q in [lead, *out]}
                for q, o in out.items():
                    print(json.dumps(dict(feeder=row["feeder"], switches=row.get("switches"), split=k, day=d+1, hour=h,
                                          lead=lead, logged_lead=entry["lead"], question=q, gap=H[q]-H[lead],
                                          real=(H2[q]-H2[lead])-(H[q]-H[lead]), ordered=bool(u.any()),
                                          kw=float(np.abs(u).sum()*BASE_KW),
                                          lead_dist=dist(trees[lead], truth), rival_dist=dist(trees[q], truth),
                                          **{a: round(b, 4) for a, b in o.items()})), flush=True)
        tree = day["tree"]


if __name__ == "__main__":
    replay(*sys.argv[1:4])
