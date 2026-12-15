"""Check the score and single-insertion claims of procedure.tex on fixed development trees.

From topology_study, using the study environment and the original input archive:
  python -B paper/check_fixed_scores.py --data-root ROOT --output new.json

Optional cross-check against 77 original dense regressions (can take over an hour):
  python -B paper/check_fixed_scores.py --data-root ROOT --write-scales new.jsonl
  python -B paper/check_fixed_scores.py --data-root ROOT --scales new.jsonl --output checked.json

The main check always uses the matrix-free variance calculation. A single BLAS thread is
enough. No identification, order design, MIQP or held-out cases.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import platform
import time
from itertools import combinations, islice
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import scipy
from scipy.linalg import eigh
from scipy.optimize import lsq_linear

from check_cabinet_derivations import (
    STUDY, THETA, cabinets, children, coefficients, completion, delivered, feeder, initialise_inputs, kept, ns,
    old_scores, ordered, physics, power, rows, scans, separation, singles, tree, valid,
)
from ptid.method.model import BOUND, Model, gls_gamma


def instances():
    """Predetermine the support comparisons, using only the archived development cases."""
    six = rows("phaseO/o_6d_XD")
    vas = rows("phaseO/o_x5_VAS")
    greedy = rows("phaseO/o_6d_G")
    for name, record in sorted(vas.items()):
        f = feeder(six[name])
        split = record["splits"]["1"]
        day = split["days"][0]
        tr = day["end_trace"]
        v = frozenset(range(f.n))
        arms = six[name]["arms"]
        xdg = greedy[name]["arms"]["XDG"]
        candidates = dict(Y=tree(f.truth()[0]), S=tree(split["start"]["tree"]),
                          P=tree(arms["VA"]["tree"]), A=tree(day["tree"]),
                          L=tree(tr["prev"]["before"]), R=tree(tr["prev"]["final"]),
                          N=tree(tr["new"]["final"]), X=tree(arms["XD"]["tree"]),
                          G=tree(xdg["tree"]), F=tree(xdg["trace"]["passes"][-1]["start"]))
        assert six[name]["feeder"] == greedy[name]["feeder"]
        y = candidates["Y"]
        comparison = candidates["P"] != candidates["A"]
        leader = candidates["L"] != candidates["N"]
        loss = kept(candidates["X"], y, v) > kept(candidates["G"], y, v)
        yield f, split, six[name], xdg, candidates, comparison, leader, loss


def eight_day_cases():
    main = rows("phaseO/o_8d_XD")
    greedy = rows("phaseO/o_8d_G")
    for name, record in sorted(main.items()):
        f = feeder(record)
        xdg = greedy[name]["arms"]["XDG"]
        xd = record["arms"]["XD"]
        assert record["feeder"] == greedy[name]["feeder"]
        yield f, record, xdg, dict(Y=tree(f.truth()[0]), X=tree(xd["tree"]), G=tree(xdg["tree"]),
                                   F=tree(xdg["trace"]["passes"][-1]["start"]))


def dense_modes(t, comparison, leader, loss):
    # All stopped passive trees. For ordered readings, include every pre-day error,
    # every difference between the two ends, and every leader/fresh discrepancy.
    yield "passive"
    if t["Y"] != t["S"] or comparison or leader or loss:
        yield "ordered"


def voltage_data(f, split):
    """Match Simulator.hours. Also retain the noiseless input and AC drop for accounting."""
    assert not f.hidden and f.hours in (144, 192) and f.pool == "dev" and 81 <= f.seed <= 83
    sim = ns.Simulator(f)
    p, q = sim.p, sim.q
    chunks = [(0, f.hours)]
    if split is not None:
        p, q = delivered(f, p, q, split)
        # Preserve the original time blocks for the load flow stopping criterion.
        chunks = [(0, 120)] + [(t, 1) for t in range(120, f.hours)]
    voltages, substation = [], []
    for start, count in chunks:
        k = slice(4 * start, 4 * (start + count))
        order, v, s, _ = physics.power_flow(sim.net, sim.labels, p[k], q[k], sim.v0[k])
        voltages.append(v[:, [order.index(b) for b in sim.labels]])
        substation.append(s)
    h = physics.hourly
    p0, q0, v0 = (h(a[:4 * f.hours]) for a in (p, q, sim.v0))
    v = h(np.concatenate(voltages))
    obs = sim.meters.read(0, p0, q0, v, v0, h(np.concatenate(substation)))
    check = power(f, split)
    assert all(np.array_equal(obs[key], chk) for key, chk in zip(("P", "Q"), check))
    ac = v0[:, None] ** 2 - v ** 2
    base = sim.meters.base
    gain_only = (v0[:, None] * (1 + base.v0_gain)) ** 2 - (v * (1 + base.v_gain)) ** 2
    read0 = np.sqrt(obs["V0sq"])[:, None]
    read = np.sqrt(obs["V0sq"][:, None] - obs["Y"])
    jacobian = (2 * base.v_noise * v0[:, None] * read0, -2 * base.v_noise * v * read)
    return obs, (p0, q0), ac, gain_only, jacobian


def lin_drop(pq, coef):
    n = pq[0].shape[1]
    z = np.zeros((len(coef), n))
    for j, g in enumerate(coef):
        z[j, list(g)] = 1.
    return 2 * sum(((a @ z.T) * b) @ z for a, b in zip(pq, np.array(list(coef.values())).T))


def obs_hash(obs):
    digest = hashlib.sha256()
    for k in sorted(obs):
        digest.update(k.encode())
        digest.update(np.ascontiguousarray(obs[k], dtype="<f8").tobytes())
    return digest.hexdigest()


def prepare(path):
    """Cache only the scale and a digest. Recompute the original saturated variance, with no log calibration."""
    started = time.perf_counter()
    total = 0
    with path.open("x", encoding="utf8") as stream:
        for f, split, _, _, *flags in instances():
            for mode in dense_modes(*flags):
                start = time.perf_counter()
                obs = voltage_data(f, split if mode == "ordered" else None)[0]
                model, latent = ns.model_of(obs, load=False)
                assert not latent and math.isfinite(model.sigma2) and model.sigma2 > 0
                row = dict(name=f.name, mode=mode, obs_sha256=obs_hash(obs), gamma=model.gamma,
                           sigma2=model.sigma2, numpy=np.__version__, python=platform.python_version())
                stream.write(json.dumps(row, allow_nan=False) + "\n")
                stream.flush()
                total += 1
                elapsed = time.perf_counter() - start
                print(total, f.name, mode, model.sigma2, round(elapsed, 3), flush=True)
    assert total == 77
    print("original scales", total, "elapsed (s)", round(time.perf_counter() - started, 3))


def observed_design(obs, sigma2):
    """Rebuild Model statistics from a checked saturated scale."""
    p, q, y = (obs[j] for j in ("P", "Q", "Y"))
    gamma = gls_gamma(obs["V0sq"], y)
    yw = y - gamma * y.mean(1, keepdims=True)
    yw -= yw.mean(0)
    return SimpleNamespace(n=y.shape[1], N=y.size, p_s=2, leaves=y.shape[1], gamma=gamma,
                           Pt=p - p.mean(0), Qt=q - q.mean(0), Yt=yw, yy=float(np.sum(yw ** 2) / sigma2),
                           alpha=2 * (math.log(y.size) - 1.96) / y.size, sigma2=sigma2)


def long_scale(obs):
    """Saturated variance with a rank and residual check from the flow null space.

    Do not form the hourly-by-parameter matrix. Retain only directions that have
    a nonzero power at one end. The last check uses a lower singular-value bound.
    """
    from scipy.sparse.linalg import LinearOperator, lsmr

    t, n = obs["P"].shape
    gamma = gls_gamma(obs["V0sq"], obs["Y"])

    def centre(b):
        return b - b.mean(0)

    def weight(b):
        return b - gamma * b.mean(1, keepdims=True)

    z = centre(np.hstack([obs["P"], obs["Q"]]))
    y = centre(weight(obs["Y"])).ravel()
    norm = np.linalg.norm(z, axis=0)
    active = norm > 0.
    assert np.all(z[:, ~active] == 0.)
    # The centred flow map can have fewer independent time directions than columns.
    normalized = z[:, active] / norm[active]
    _, sv, vt = np.linalg.svd(normalized, full_matrices=True)
    nz = min(t - 1, int(active.sum()))
    assert sv[nz - 1] > 1e-6 and np.max(sv[nz:], initial=0) < 1e-12
    null = np.zeros((2 * n, len(vt) - nz))
    null[active] = vt[nz:].T
    i, j = np.triu_indices(n)
    i, j = np.tile(i, 2), np.tile(j, 2)
    a = np.repeat([0, n], len(i)//2)
    d = np.sqrt(norm[i+a] ** 2 + (i != j) * norm[j+a] ** 2)
    keep = d > 0
    i, j, a, d = (x[keep] for x in (i, j, a, d))
    rank = len(d)
    assert rank == n * (n + 1) - sum(k*(k + 1)//2 for k in (~active).reshape(2, n).sum(1))
    r0 = null.shape[1]
    cosine2 = 0.
    if r0:
        # Project each isometric coefficient column onto the time null space at each meter.
        table = np.zeros((n, r0, rank))
        idx = np.arange(rank)
        table[j, :, idx] = null[i+a] * (norm[i+a] / d)[:, None]
        table[i, :, idx] += null[j+a] * ((i != j) * norm[j+a] / d)[:, None]
        table = table.reshape(n * r0, rank)
        cosine2 = float(eigh(table @ table.T, subset_by_index=(n*r0-1, n*r0-1), eigvals_only=True)[0])
        assert cosine2 < 1. - 1e-9
    floor = sv[nz - 1] * (1. - gamma) * math.sqrt(1. - cosine2)
    ratio = floor * d.min() / (sv[0] * d.max())
    assert ratio > 1e-10
    dof = (t - 1) * n - rank
    assert dof > 0

    def apply(b):
        x = np.zeros((2*n, n))
        x[i+a, j] = x[j+a, i] = b/d
        return weight(z @ x).ravel()

    def adjoint(b):
        r = z.T @ weight(b.reshape(t, n))
        return (r[i+a, j] + (i != j) * r[j+a, i]) / d

    design = LinearOperator((len(y), rank), matvec=apply, rmatvec=adjoint, dtype=float)
    test = np.cos(np.arange(rank))
    assert abs(y @ apply(test) - adjoint(y) @ test) < 1e-10
    theta, status, steps, *_ = lsmr(design, y, atol=2e-14, btol=2e-14, maxiter=7000)
    r = y - apply(theta)
    sse = r @ r
    relative = (np.linalg.norm(adjoint(r)) / floor) ** 2 / sse
    assert relative < 1e-10, (status, steps, relative)
    return dict(sigma2=sse/dof, gamma=gamma, relative=relative, ratio=ratio, rank=rank,
                steps=steps, status=status, nullity=r0, cosine2=cosine2, zero_flows=int(sum(~active)))


def measured(f, split, mode, cache):
    obs, pq0, ac, gain_only, jacobian = voltage_data(f, split if mode == "ordered" else None)
    stats = long_scale(obs)
    stats["obs_sha256"] = obs_hash(obs)
    if cache is not None and (f.name, mode) in cache:
        dense = cache.pop((f.name, mode))
        assert dense["obs_sha256"] == stats["obs_sha256"]
        assert abs(dense["gamma"] - stats["gamma"]) < 1e-14
        stats["dense_difference"] = abs(dense["sigma2"] / stats["sigma2"] - 1.)
        assert stats["dense_difference"] < 1e-9
    model = observed_design(obs, stats["sigma2"])
    assert np.isfinite(model.sigma2) and model.sigma2 > 0 and model.p_s == 2
    coef = coefficients(f)
    pq = obs["P"], obs["Q"]
    signal = residuals(model, obs, pq0, ac, gain_only, coef)
    return (model, signal, pq, tree(f.truth()[0]), coef), stats, jacobian, obs


def residuals(model, obs, true_pq, ac, gain_only, coef):
    """Return the linear signal and three discrepancies in the fitted observation space."""
    def scale(u):
        su = u - model.gamma * u.mean(1, keepdims=True)
        return ((su - su.mean(0)) / math.sqrt(model.sigma2)).ravel()

    ideal = lin_drop(true_pq, coef)
    measured = lin_drop((obs["P"], obs["Q"]), coef)
    mu = scale(measured)
    errors = np.stack([scale(ideal - measured), scale(ac - ideal), scale(obs["Y"] - ac)])
    y = scale(obs["Y"])
    assert np.max(abs(mu + errors.sum(0) - y)) < 1e-9
    assert abs(y @ y - model.yy) < 1e-6
    # Hold weights and variance fixed. Remove just the hourly voltage noise on each block.
    noise = obs["Y"] - gain_only
    history = noise.copy()
    history[120:] = 0.
    return y, mu, errors, scale(history), scale(noise - history)


def fit(model, signal, pq, target, coef, groups, *, blocks=False):
    """One pre-specified support only. Bound the exact box minimum from the original gradient."""
    y, mu, errors, history, day = signal
    assert valid(groups) and model.p_s == 2 and model.leaves == model.n and BOUND == 1.
    v = frozenset(range(model.n))
    family = ordered(groups | singles(v) | {v})
    assert len(family) == len(groups) + model.n + 1
    # Build physical columns independently of the archived solver's normal-equation factorisation.
    z = np.zeros((len(family), model.n))
    for i, g in enumerate(family):
        z[i, list(g)] = 1.
    w = z - model.gamma * z.mean(1, keepdims=True)
    x = np.column_stack([(2 * (power0 @ z.T)[:, None, :] * w.T[None, :, :]).reshape(model.N, -1)
                         for power0 in (model.Pt, model.Qt)]) / math.sqrt(model.sigma2)
    size = np.linalg.norm(x, axis=0)
    live = size > 0
    design = x[:, live] / size[live]
    k = design.T @ design
    ev, u = eigh(k)
    take = ev > 1e-11 * ev[-1]
    assert np.all(take)
    values, vectors = ev[take], u[:, take]
    # Project both the measured and idealised responses on this same unrestricted design.
    q = (design.T @ np.column_stack((y, mu)))
    free = design @ (vectors @ ((vectors.T @ q) / values[:, None]))
    ry = y - free[:, 0]
    rm = mu - free[:, 1]
    # Solve the box problem in the scaled coordinates, then check in the original ones.
    a = np.sqrt(values[:, None]) * vectors.T
    beta = model.N * model.alpha / 2
    charge = beta * len(groups)

    def solve(response):
        b = (vectors.T @ (design.T @ response)) / np.sqrt(values)
        result = lsq_linear(a, b, bounds=(0., size[live] * BOUND), method="bvls", tol=1e-13)
        assert result.success and np.isfinite(result.x).all()
        theta = np.zeros(len(size))
        theta[live] = np.clip(result.x / size[live], 0., BOUND)
        residual = response - x @ theta
        gradient = -x.T @ residual
        gap = float(gradient @ theta - np.minimum(gradient, 0).sum() * BOUND)
        assert 0 <= theta.min() and theta.max() <= BOUND and -1e-8 < gap < 1e-5, gap
        return SimpleNamespace(theta=theta, r=residual, status=int(result.status),
                               score=0.5 * (residual @ residual) + charge, gap=max(0., gap))

    base = solve(y)
    theta, residual, gap, upper = base.theta, base.r, base.gap, base.score
    # Independent physical-column objective check using the model's compact Gram.
    k0, b0 = Model.gram(model, family)
    same = 0.5 * (model.yy - 2 * b0 @ theta + theta @ k0 @ theta) + beta * len(groups)
    assert abs(upper - same) < 1e-6, upper - same
    # Symmetric allocation of all quadratic cross-terms to the participating errors.
    assigned = 0.5 * errors @ (ry + rm)
    box = 0.5 * (residual @ residual - ry @ ry)
    scaled = 0.5 * rm @ rm
    nominal = separation(pq, target, groups, coef)
    parts = dict(nominal=nominal, weight=scaled - nominal, power=assigned[0], ac=assigned[1],
                 voltage=assigned[2], box=box, charge=beta * len(groups))
    assert abs(upper - sum(parts.values())) < 1e-6
    assert box >= -1e-6
    extra = {}
    if blocks:
        for label, response in (("clean", y - history - day), ("history", y - day), ("day", y - history)):
            test = solve(response)
            extra[label] = test.score
            extra[label + "_gap"] = test.gap
    record = dict(score=upper, gap=gap, rank=int(take.sum()), status=base.status, parts=parts,
                  lower_active=int(sum(theta == 0)), upper_active=int(sum(theta == BOUND)), **extra)
    frame = SimpleNamespace(family=family, x=x, r=residual, theta=theta, live=live, gap=gap,
                            l=size[live], v=vectors, d=values)
    return record, frame


def diff(a, b):
    values = dict(score=a["score"] - b["score"], gap=a["gap"] + b["gap"],
                  **{key: x - b["parts"][key] for key, x in a["parts"].items()})
    for label in ("clean", "history", "day"):
        if label in a and label in b:
            values[label] = a[label] - b[label]
            values[label + "_gap"] = a[label + "_gap"] + b[label + "_gap"]
    return values


def rectangle(k, c):
    """Maximise c'b-b'Kb/2 in two coordinates. Check edges even for a zero column."""
    n = len(k)
    diag = k.diagonal(axis1=1, axis2=2)
    assert np.min(diag) >= -1e-9
    live = np.linalg.det(k) > 1e-12 * diag.prod(1)
    b = np.zeros((n, 2))
    b[live] = np.linalg.solve(k[live], c[live, :, None])[:, :, 0]
    np.clip(b, 0., BOUND, out=b)

    def obj(t):
        return (c * t).sum(1) - 0.5 * np.einsum("ij,ijk,ik->i", t, k, t)

    value = obj(b)
    for j in (0, 1):
        for edge in (0., BOUND):
            a = np.full_like(b, edge)
            slope = c[:, j] - k[:, j, 1 - j] * edge
            a[:, j] = np.clip(slope / np.maximum(diag[:, j], 1e-200), 0., BOUND)
            q = obj(a)
            improve = q > value
            value[improve] = q[improve]
            b[improve] = a[improve]
    grad = c - np.einsum("ijk,ik->ij", k, b)
    gap = (np.maximum(grad, 0) * BOUND - b * grad).sum(1)
    return b, value, np.maximum(gap, 0.)


def tighten(fr, fp, pp, g, h0, b, lower, upper):
    """For close comparisons use three projections on box faces.
    Any trial gives valid bounds, even if the projections fail to identify an optimal face.
    """
    k = fr.x.T @ fr.x
    keep = np.flatnonzero(fr.live)
    base = np.r_[fr.theta[keep], np.zeros(2)]
    old = (fr.x.T @ fr.r)[keep]
    for j in range(len(g)):
        h = np.r_[h0[keep, j], b[j]]
        gram = np.block([[k[np.ix_(keep, keep)], fp[keep, j]], [fp[keep, j].T, pp[j]]])
        grad = np.r_[old, g[j]]
        x = np.clip(base + h, 0., BOUND)
        for _ in range(3):
            r = grad - gram @ (x - base)
            active = ((x == 0.) & (r <= 0.)) | ((x == BOUND) & (r >= 0.))
            free = ~active
            if free.any():
                sub = gram[np.ix_(free, free)]
                x[free] += np.linalg.lstsq(sub, r[free], rcond=1e-13)[0]
            x = np.clip(x, 0., BOUND)
            h = x - base
            r = grad - gram @ h
            val = grad @ h - 0.5 * h @ (gram @ h)
            top = val + np.maximum(r, 0.).sum() * BOUND - x @ r
            lower[j] = max(val, lower[j])
            upper[j] = min(top, upper[j])


def interval(model, fr, proposals, refine=False):
    """Raw gain intervals from a single stopped tree. All columns include 1/sigma."""
    groups = fr.family + proposals
    z = np.zeros((len(groups), model.n))
    for i, group in enumerate(groups):
        z[i, list(group)] = 1.
    d = len(fr.family)
    w = z - model.gamma * z.mean(1, keepdims=True)
    x = 2 * np.stack([u @ z.T for u in (model.Pt, model.Qt)], axis=2) / math.sqrt(model.sigma2)
    w0, w1 = w[:d], w[d:]
    x0, x1 = x[:, :d], x[:, d:]
    pp = np.sum(w1 * w1, axis=1)[:, None, None] * np.einsum("tij,tik->ijk", x1, x1)
    prod = x0.transpose(0, 2, 1).reshape(len(x), -1).T @ x1.reshape(len(x), -1)
    fp = prod.reshape(2, d, len(proposals), 2) * (w0 @ w1.T)[None, :, :, None]
    fp = fp.reshape(2 * d, len(proposals), 2)
    g = np.einsum("ti,tij->ij", fr.r.reshape(model.Yt.shape) @ w1.T, x1)
    a = fp[fr.live].reshape(len(fr.l), -1) / fr.l[:, None]
    assert len(fr.l) == len(fr.d)
    mapped = ((fr.v.T @ a) / np.sqrt(fr.d[:, None])).reshape(len(fr.d), -1, 2)
    proj = pp - np.einsum("ijk,ijl->jkl", mapped, mapped)
    _, fixed, _ = rectangle(pp, g)
    _, upper, dual_gap = rectangle(proj, g)
    upper += dual_gap
    # Feasible improvement after changing just the interior old coefficients and clipping.
    k = fr.x.T @ fr.x
    free = (fr.theta > 1e-10) & (fr.theta < BOUND - 1e-10)
    corr = fp[free].reshape(int(free.sum()), -1)
    delta = np.zeros_like(fp)
    delta[free] = -np.linalg.solve(k[np.ix_(free, free)], corr).reshape(int(free.sum()), -1, 2)
    face = pp + np.einsum("ijr,ijs->jrs", fp, delta)
    step, _, _ = rectangle(face, g)
    h = np.einsum("ijk,jk->ij", delta, step)
    move = np.clip(fr.theta[:, None] + h, 0., BOUND) - fr.theta[:, None]
    kp = np.einsum("ijk,jk->ij", fp, step)
    trial = (g * step).sum(1) + (fr.x.T @ fr.r) @ move - 0.5 * np.einsum("ji,jik,jk->j", step, pp, step)
    trial -= ((0.5 * (k @ move) + kp) * move).sum(0)
    lower = np.maximum(fixed, trial)
    if refine:
        tighten(fr, fp, pp, g, move, step, lower, upper)
    assert min(upper - lower) > -1e-6
    return lower - fr.gap, upper + fr.gap, fixed - fr.gap


# Each child is indexed by its smallest meter. Paths are hypotheses checked by the
# inequalities below, not extra input to the stopping test. The final tuple is the best
# remaining neighbour (which must be worse). log["gain"] is used only after verification.
PATHS = {
    "eight M2p_1 s83": [(71, 72), (45, 71, 72)],
    "A1_0 s81": [(28, 37), (3, 28, 37), (3, 6, 28, 37)],
    "M1_0 s81": [(28, 37), (3, 28, 37), (3, 6, 28, 37)],
    "A2p_0 s83": [(32, 35), (24, 32, 35)],
    "M2p_0 s81": [(67, 70), (24, 67, 70)],
    "M2s_1 s81": [(30, 33), (30, 33, 63)],
    "M2p_1 s83": [(19, 29), (19, 29, 58), (19, 29, 58, 72), (19, 29, 58, 72, 73),
                  (19, 28, 29, 58, 72, 73), (19, 29, 58, 72, 73)],
}


# The toggles specify paths to the largest groups of the structural witnesses.
# Two cuts need more than the terminal union. The verification uses no assumed scores.
TOGGLES = {
    "A1_0 s81": [6, 17, 34, 46, 23, 49, 27, 20, 32],
    "A2p_0 s83": [53, 49, 3, 12, 36, 0, 62, 32, 61, 35],
    "M1_0 s81": [6, 34, 17, 23, 46, 20, 49, 31, 27],
    "M2p_0 s81": [24, 36, 3, 53, 24, 12, 62, 0, 49, 67, 61, 70],
    "M2p_1 s83": [3, 36, 12, 49, 61, 53, 0, 62, 29, 58, 19, 72, 28, 73],
    "M2s_1 s81": [63, 7, 53, 0, 48, 4, 24, 54, 43],
    "eight M2p_1 s83": [45, 28, 29, 19, 58, 16],
}
CUTS = {
    "A2p_0 s83": [(24, 28, 32, 35), (24, 32, 35), (32, 35)],
    "M2p_1 s83": [(19, 28, 29, 58, 61, 72), (19, 28, 29, 58, 61, 72, 73), (19, 28, 29, 58, 72),
                  (19, 28, 29, 58, 72, 73), (19, 29, 58, 61, 72, 73), (19, 29, 58, 72),
                  (19, 29, 58, 72, 73)],
}


def escape(model, fr, case, kids, witness, price):
    """Enclose the exact drop to ANY paying union, using a path to the specified witness."""
    by_id = {min(a): a for a in kids}
    start = frozenset(PATHS[case][-2])
    route = [start]
    for i in TOGGLES[case]:
        route.append(route[-1] ^ {i})
    assert route[-1] == frozenset(witness)
    cut = {frozenset(p) for p in CUTS.get(case, [start])}
    assert start in cut
    edge = {p ^ {i} for p in cut for i in by_id if 2 <= len(p ^ {i}) < len(kids)} - cut
    labels = ordered(cut | edge | set(route))
    assert all(s <= by_id.keys() and 2 <= len(s) < len(kids) for s in labels)
    groups = [frozenset.union(*(by_id[j] for j in s)) for s in labels]
    lo, hi, _ = interval(model, fr, groups, refine=True)
    lower, upper = dict(zip(labels, lo)), dict(zip(labels, hi))
    assert max(upper[s] for s in cut) < price < lower[route[-1]]
    low = lower[start] - max(upper[s] for s in edge)
    high = upper[start] - min(lower[s] for s in route)
    assert low > 0 and -1e-6 < high - low < 1e-6, (case, low, high)
    return dict(drop_lower=low, drop_upper=high, cut_size=len(cut), boundary_size=len(edge),
                cut_upper=max(upper[s] for s in cut), boundary_upper=max(upper[s] for s in edge),
                path_bounds=[[lower[s], upper[s]] for s in route])


def path_proof(model, fr, case, kids, log, target, fixed):
    """Certify each strict choice against all allowed competitors, and the exit loss."""
    by_id = {min(k): k for k in kids}
    beta = math.log(model.N) - 1.96
    tol = 5e-8 * model.N
    path = PATHS[case]
    trace = []
    for step, chosen in enumerate(path):
        if step == 0:
            options = list(combinations(by_id, 2))
        else:
            names = [set(path[step-1]) ^ {k} for k in by_id]
            options = [choice for choice in names if 2 <= len(choice) < len(kids)]
        options = [tuple(sorted(a)) for a in options]
        sets = [frozenset.union(*(by_id[j] for j in q)) for q in options]
        where = options.index(chosen)
        low, high, _ = interval(model, fr, sets)
        # The trial at the stated choice only needs to defeat other upper bounds.
        ambiguous = np.flatnonzero(high >= low[where] - 1e-6)
        ll, uu, _ = interval(model, fr, [sets[j] for j in ambiguous], refine=True)
        low[ambiguous] = np.maximum(ll, low[ambiguous])
        high[ambiguous] = np.minimum(uu, high[ambiguous])
        other = float(np.delete(high, where).max())
        assert low[where] > other + 1e-6
        support = sets[where]
        trace.append(dict(children=chosen, n=len(support), lower=low[where], upper=high[where],
                          competing_upper=other, options=len(options),
                          common=[len(g & support) for g in ordered(cabinets(target))]))
    assert all(b["lower"] > a["upper"] + tol for a, b in zip(trace, trace[1:-1]))
    end, neighbour = trace[-2:]
    assert end["lower"] > neighbour["upper"] + 1e-6
    recorded = log["gain"] + beta
    assert max(abs(end[k] - recorded) for k in ("lower", "upper")) <= 0.00051
    assert end["upper"] < beta + log["price"] - 0.00051
    terminal = frozenset.union(*(by_id[j] for j in path[-2]))
    return dict(steps=trace, logged=recorded, first_step_loss=end["lower"] - neighbour["upper"],
                terminal_true=terminal in target, with_terminal=kept(fixed | {terminal}, target,
                                                                    frozenset(range(model.n))))


def count_children(groups, kids):
    return [min(k) for k in kids if k <= groups]


def entry_cost(model, n):
    return math.log(model.N) - 1.96 + 5e-8 * model.N + (0.5 * math.log(2**n - n - 2) if n > 9 else 0.)


def joint_bound(model, fr, lines):
    """One feasible four-coefficient witness, with both impedances set to their nominal values."""
    assert len(lines) == 2
    z = np.zeros((2, model.n))
    for i, line in enumerate(lines):
        z[i, list(line)] = 1.
    flow = 2 * (model.Pt @ z.T * THETA[0] + model.Qt @ z.T * THETA[1])
    b = (flow @ (z - model.gamma * z.mean(1, keepdims=True))).ravel() / math.sqrt(model.sigma2)
    use = (fr.theta > 1e-10) & (fr.theta < BOUND - 1e-10)
    x = fr.x[:, use]
    step = -np.linalg.solve(x.T @ x, x.T @ b)
    delta = np.clip(fr.theta[use] + step, 0., BOUND) - fr.theta[use]
    q = b + x @ delta
    return float((fr.r - 0.5 * q) @ q) - fr.gap


def lift_proof(model, fr, fixed, target, kids, price):
    """After the blind test, check a reference-informed way to repair the structure."""
    v = frozenset(range(model.n))
    retain, added = completion(fixed, target, v)
    lines = ordered(g for g in added if len(g) > 5)[::-1]
    assert 1 <= len(lines) <= 2
    assert all(g == frozenset.union(*(k for k in kids if k <= g)) for g in lines)
    assert valid(fixed | set(lines))
    _, hi, lo = interval(model, fr, lines)
    assert lo[0] > price
    out = dict(best=len(retain), before=kept(fixed, target, v),
               after=kept(fixed | set(lines), target, v),
               lines=[dict(n=len(g), true=g in target, frozen=a, upper=b, ids=count_children(g, kids))
                      for g, a, b in zip(lines, lo, hi)])
    if len(lines) == 2:
        assert not lines[0] & lines[1] and lines[0] in target and lines[1] in target
        both = joint_bound(model, fr, lines)
        new = children(fixed | {lines[0]}, v)
        j = len(new[min((g for g in new if lines[1] < g), key=len)])
        threshold = entry_cost(model, j)
        out.update(joint_lower=both, interaction_lower=both-sum(hi), second_lower=both-hi[0],
                   next_d=j, next_price=threshold)
        assert both - sum(hi) > 0 and both - hi[0] > threshold
    return out


def check_node(model, fr, kids):
    """Find the first cardinality with an above-price witness, or rule out every union."""
    n = len(kids)
    price = entry_cost(model, n)
    tiers = []
    for k in range(2, n):
        sets = combinations(kids, k)
        count = 0
        lo = hi = -math.inf
        witness = None
        while batch := list(islice(sets, 1200)):
            proposals = [frozenset.union(*g) for g in batch]
            lower, upper, _ = interval(model, fr, proposals)
            count += len(batch)
            hi = max(hi, float(upper.max()))
            if lower.max() > lo:
                a = int(lower.argmax())
                lo = float(lower[a])
                witness = proposals[a]
        assert count == math.comb(n, k)
        assert hi < price - 1e-6 or lo > price + 1e-6, (n, k, price, lo, hi)
        tiers.append(dict(size=k, count=count, lower=lo, upper=hi))
        if lo > price:
            return dict(d=n, price=price, first=k, tiers=tiers, child_ids=count_children(witness, kids))
    assert sum(s["count"] for s in tiers) == 2**n - n - 2
    return dict(d=n, price=price, first=None, tiers=tiers)


def check_last(arm, v):
    fixed, proposed, logs, nodes = list(scans(arm, v))[-1]
    assert not proposed and len(logs) <= 1
    assert not arm["passes"][-1]["added"] and not arm["passes"][-1]["swaps"]
    assert arm["stop"].startswith("stable")
    return fixed, logs, nodes


def last_scan(model, fr, case, xdg, trees):
    """Use the last unchanged pass, before root exchange or polish."""
    v = frozenset(range(model.n))
    fixed, logs, nodes = check_last(xdg, v)
    assert fixed == trees["F"]
    report = node_bounds(model, fr, nodes, logs)
    wide = report["wide"]
    if wide and wide["first"]:
        assert logs[0]["status"] == "greedy"
        kids = next(x for x in nodes.values() if len(x) > 9)
        report["path"] = path_proof(model, fr, case, kids, logs[0], trees["Y"], fixed)
        report["lift"] = lift_proof(model, fr, fixed, trees["Y"], kids, wide["price"])
        ids = report["lift"]["lines"][0]["ids"]
        report["escape"] = escape(model, fr, case, kids, ids, wide["price"])
    return report


def node_bounds(model, fr, nodes, logs):
    narrow_count = 0
    slack = math.inf
    ratio = 0.
    wide = None
    for kids in nodes.values():
        if len(kids) < 3:
            continue
        node = check_node(model, fr, kids)
        if len(kids) > 9:
            assert wide is None and logs[0]["children"] == len(kids)
            wide = node
        else:
            assert not node["first"]
            narrow_count += sum(t["count"] for t in node["tiers"])
            top = max(t["upper"] for t in node["tiers"])
            slack = min(slack, node["price"] - top)
            ratio = max(ratio, top / node["price"])
    return dict(narrow_count=narrow_count, narrow_slack=slack, narrow_ratio=ratio, wide=wide)


def other_stop(inputs, xdg_result, trees, row):
    model = inputs[0]
    fixed, logs, nodes = check_last(row["arms"]["XD"], frozenset(range(model.n)))
    same = fixed == trees["F"]
    if same:
        report = {k: xdg_result[k] for k in ("wide", "narrow_count", "narrow_slack", "narrow_ratio")}
    else:
        record, fr = fit(*inputs, fixed)
        report = node_bounds(model, fr, nodes, logs)
        report["gap"] = record["gap"]
    report.update(same=same, timeout=bool(logs and logs[0]["status"] == 9))
    return report


def sensitivity(model, frame, jacobian):
    """Gradient with respect to the underlying standardised voltage innovations."""
    r = frame.r.reshape(model.Yt.shape)
    r = r - r.mean(0)
    raw = (r - model.gamma * r.mean(1, keepdims=True)) / math.sqrt(model.sigma2)
    source, meters = jacobian
    grad = np.column_stack((source * raw.sum(1, keepdims=True), meters * raw))
    # Frobenius norm of each independent hourly block bounds its operator norm.
    scale = np.sqrt((model.n * source ** 2 + (meters ** 2).sum(1, keepdims=True)).max() / model.sigma2)
    return grad, scale * math.sqrt(2 * frame.gap)


def paired_response(passive, ordered):
    g, gp = passive
    h, hp = ordered
    out = {}
    for label, rows0 in (("history", slice(0, 120)), ("day", slice(120, 144))):
        a, b = g[rows0], h[rows0]
        first, second = np.linalg.norm(a), np.linalg.norm(b)
        paired = np.linalg.norm(a - b)
        assert first > gp and second > hp
        out[label] = dict(passive=first, ordered=second, paired=paired,
                          ratio2=paired**2 / (first**2 + second**2),
                          upper2=(paired + gp + hp)**2 / ((first-gp)**2 + (second-hp)**2),
                          lower2=max(0., paired - gp - hp)**2 / ((first+gp)**2 + (second+hp)**2))
    return out


def audit(f, split, row, xdg, ts, pa, ln, loss, cache, previous):
    case = f.name.split("_dev_")[1].split("_n")[0] + f" s{f.seed}"
    y = ts["Y"]
    v = frozenset(range(f.n))
    tr = split["days"][0]["end_trace"]
    hl = previous[case][0] if tr["prev"]["root_swap"]["changed"] else tr["prev"]["H"]
    out = dict(name=f.name, case=case, seed=f.seed, n=f.n, pa=pa, ln=ln, loss=loss, wrong=y != ts["S"],
               kept={k: kept(t, y, v) for k, t in ts.items()})
    directions = {}
    prefix = None
    for mode in ("passive", "ordered"):
        inputs, stats, derivative, obs = measured(f, split, mode, cache)
        if prefix is None:
            prefix = {k: a[:120] for k, a in obs.items()}
        else:
            out["prefix_error"] = float(max(np.max(abs(obs[k][:120] - a)) for k, a in prefix.items()))
            assert out["prefix_error"] < 1e-8
        model = inputs[0]
        fits, gradients = {}, {}
        block_set = set()
        for use, pair in ((pa, "PA"), (ln, "LN"), (ts["S"] != y, "SY")):
            if use:
                block_set.update(ts[k] for k in pair)

        def score(t):
            if t not in fits:
                fits[t], extra = fit(*inputs, t, blocks=t in block_set)
                if t in block_set:
                    gradients[t] = sensitivity(model, extra, derivative)
            return fits[t]

        def compare(ka, kb):
            ta, tb = ts[ka], ts[kb]
            delta = diff(score(ta), score(tb))
            if ta in gradients and tb in gradients and ka + kb in ("PA", "LN", "SY"):
                ga, ea = gradients[ta]
                gb, eb = gradients[tb]
                cur = ga - gb, ea + eb
                if mode == "passive":
                    directions[ka + kb] = cur
                else:
                    delta["sensitivity"] = paired_response(directions[ka + kb], cur)
            return delta

        checks = {}
        if mode == "passive":
            trace = row["arms"]["VA"]["trace"]["first"]
            checks["first"] = score(tree(trace["tree"]))["score"] - trace["crit"]
            for i, r in enumerate(row["roots"]):
                c = frozenset(r["line"])
                checks[f"delete{i}"] = score(y - {c})["score"] - score(y)["score"] - r["evidence"]
            fits[ts["F"]], frame = fit(*inputs, ts["F"], blocks=ts["F"] in block_set)
            if ts["F"] in block_set:
                gradients[ts["F"]] = sensitivity(model, frame, derivative)
            stop = last_scan(model, frame, case, xdg, ts)
            out["stop"] = stop
            out["xd_stop"] = other_stop(inputs, stop, ts, row)
            del frame
        else:
            checks["leader"] = score(ts["L"])["score"] - hl
            checks["root"] = score(ts["R"])["score"] - tr["prev"]["H"]
            checks["new"] = score(ts["N"])["score"] - tr["new"]["H"]
        assert max(map(abs, checks.values())) < 0.001, (case, checks)
        data = dict(checks=checks, scale=stats)
        if pa:
            data["pa"] = compare("P", "A")
        if ln:
            data["ln"] = compare("L", "N")
        if y != ts["S"]:
            data["sy"] = compare("S", "Y")
        if loss and mode == "passive":
            data["gx"] = compare("G", "X")
        if case == "M2p_1 s83":
            data["ny"] = compare("N", "Y")
        data.update(scores={k: fits[t] for k, t in ts.items() if t in fits}, fit_count=len(fits),
                    max_gap=max(g for r in fits.values() for k, g in r.items() if k.endswith("gap")))
        out[mode] = data
    return out


def audit_eight(f, row, xdg, ts):
    case = f.name.split("_dev_")[1].split("_n")[0] + f" s{f.seed}"
    inputs, stats, _, _ = measured(f, None, "eight", None)
    first = row["arms"]["XD"]["trace"]["first"]
    fixed, fr = fit(*inputs, ts["F"])
    stop = last_scan(inputs[0], fr, "eight " + case, xdg, ts)
    second = other_stop(inputs, stop, ts, row)
    fits = {ts["F"]: fixed}

    def score(t):
        if t not in fits:
            fits[t] = fit(*inputs, t)[0]
        return fits[t]

    checks = dict(first=score(tree(first["tree"]))["score"] - first["crit"])
    for j, record in enumerate(row["roots"]):
        root = frozenset(record["line"])
        checks[f"delete{j}"] = score(ts["Y"] - {root})["score"] - score(ts["Y"])["score"] - record["evidence"]
    assert max(map(abs, checks.values())) < 0.001, (case, checks)
    v = frozenset(range(f.n))
    counts = {k: kept(t, ts["Y"], v) for k, t in ts.items()}
    gx = diff(score(ts["G"]), score(ts["X"]))
    return dict(name=f.name, case=case, seed=f.seed, n=f.n, scale=stats, checks=checks, kept=counts, stop=stop, xd_stop=second,
                gx=gx, max_gap=max(b["gap"] for b in fits.values()), fit_count=len(fits))


def matched_results(cases, eight):
    """Check equalities at the level of cases before reporting any sums."""
    traps = []
    below, above = [], []
    for r in cases + eight:
        assert (r["kept"]["X"] > r["kept"]["G"]) == ("lift" in r["stop"])
        for key in ("stop", "xd_stop"):
            scan = r[key]
            below.append(scan["narrow_ratio"])
            w = scan["wide"]
            if w and not w["first"]:
                below.append(max(t["upper"] for t in w["tiers"]) / w["price"])
            if not w or not w["first"]:
                continue
            assert key == "stop"
            traps.append(scan)
            proof, lift = scan["path"], scan["lift"]
            below.append(proof["steps"][-2]["upper"] / w["price"])
            above.append(lift["lines"][0]["frozen"] / w["price"])
            if "joint_lower" in lift:
                above.append(lift["second_lower"] / lift["next_price"])
    assert len(traps) == 7
    six = [r for r in cases if "lift" in r["stop"]]
    kept6 = [sum(a) for a in zip(*[(r["stop"]["lift"]["before"], r["stop"]["path"]["with_terminal"],
                                   r["stop"]["lift"]["after"], r["kept"]["X"]) for r in six])]
    assert kept6 == [183, 203, 383, 382]
    plans = [r for r in cases if r["pa"]]
    changed = [r for r in plans if r["passive"]["pa"]["score"] < 0.]
    same = [r for r in plans if r["passive"]["pa"]["score"] > 0.]
    assert all(r["ordered"]["pa"]["score"] > max(0., r["passive"]["pa"]["score"]) for r in plans)

    def meters(rs):
        return sum(r["kept"]["A"] - r["kept"]["P"] for r in rs)

    assert (len(changed), len(same), meters(changed), meters(same)) == (11, 4, 18, 10)
    labels = ("clean", "history", "day", "score")
    day_end = [r["ordered"]["ln"] for r in cases if r["ln"]]
    bands = {s: [sum(r[s] <= 0. for r in day_end), sum(0. < r[s] <= 4.6 for r in day_end),
                 sum(r[s] > 4.6 for r in day_end)] for s in labels}
    wrong = [r for r in cases if r["wrong"]]
    x = np.array([[r[k]["sy"][j] for k in ("passive", "ordered")] for j in labels for r in wrong])
    x = x.reshape(len(labels), len(wrong), 2)
    diff = x[:, :, 1] - x[:, :, 0]
    prediction = np.array([r["ordered"]["sy"]["nominal"] - r["passive"]["sy"]["nominal"] for r in wrong])
    assert len(wrong) == 27 and diff[-1].min() > 0.
    assert all(len(day_end) == sum(c) == 13 for c in bands.values())
    return dict(stops_six=kept6, fixed_scale_range=[max(below), min(above)], bands=bands,
                switched=[len(changed), meters(changed)], already_preferred=[len(same), meters(same)],
                predicted_sum=prediction.sum(), observed_sum=diff[-1].sum(),
                mean_absolute_error=abs(prediction - diff[-1]).mean(),
                block_mae={j: abs(diff[k] - diff[-1]).mean() for k, j in enumerate(labels)})


def summaries(cases, eight):
    def bounds(rs, field):
        stops = [r[field] for r in rs]
        wide = [s["wide"] for s in stops if s["wide"]]
        misses = [s for s in wide if s["first"]]
        gaps = [s["price"] - max(t["upper"] for t in s["tiers"]) for s in wide if not s["first"]]
        return dict(wide=len(wide), positive=len(misses), narrow_checks=sum(s["narrow_count"] for s in stops),
                    wide_checks=sum(t["count"] for s in wide for t in s["tiers"]),
                    narrow_slack=min(s["narrow_slack"] for s in stops), closed_wide_slack=min(gaps),
                    timeouts=sum(s.get("timeout", False) for s in stops))

    all_inputs = [r[k] for r in cases for k in ("passive", "ordered")] + eight
    scales = [r["scale"] for r in all_inputs]
    pairs = [s["dense_difference"] for s in scales if "dense_difference" in s]
    summary = dict(inputs=len(all_inputs), dense_count=len(pairs), dense_max=max(pairs, default=None),
                   variance_relative=max(s["relative"] for s in scales),
                   min_singular_ratio=min(s["ratio"] for s in scales),
                   max_projection=max(s["cosine2"] for s in scales),
                   max_score_error=max(abs(x) for r in all_inputs for x in r["checks"].values()),
                   max_fit_gap=max([r["max_gap"] for r in all_inputs]
                                   + [r["xd_stop"].get("gap", 0.) for r in cases + eight]))
    for label, panel in (("six", cases), ("eight", eight)):
        summary[label] = dict(xdg=bounds(panel, "stop"), xd=bounds(panel, "xd_stop"))
    summary["comparisons"] = matched_results(cases, eight)
    print("Checks", summary)
    for r in cases + eight:
        if "lift" in r["stop"]:
            p = r["stop"]["path"]
            w = r["stop"]["wide"]
            lr = r["stop"]["lift"]
            print(r["case"], "first size, raw price, pair, end, drop, MAST before/after",
                  w["first"], w["price"], p["steps"][0]["lower"], p["steps"][-2]["lower"],
                  r["stop"]["escape"]["drop_lower"], lr["before"], lr["after"])
    return summary


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-root", type=Path, default=STUDY.parent)
    parser.add_argument("--output", type=Path)
    source = parser.add_mutually_exclusive_group()
    source.add_argument("--write-scales", type=Path)
    source.add_argument("--scales", type=Path)
    args = parser.parse_args()
    if args.write_scales and args.output:
        parser.error("--write-scales is a separate, optional check")
    if args.output and args.output.exists():
        parser.error("choose a new path for --output")
    initialise_inputs(args.data_root)
    if args.write_scales:
        prepare(args.write_scales)
        return
    cache = None
    if args.scales:
        entries = [json.loads(s) for s in args.scales.read_text(encoding="utf8").splitlines()]
        cache = {(a["name"], a["mode"]): a for a in entries}
        assert len(cache) == len(entries) == 77
    previous = old_scores()
    cases, eight = [], []
    for record in instances():
        row = audit(*record, cache, previous)
        cases.append(row)
        print("six", len(cases), row["case"], flush=True)
    if cache is not None:
        assert not cache
    for record in eight_day_cases():
        row = audit_eight(*record)
        eight.append(row)
        print("eight", len(eight), row["case"], flush=True)
    assert len(cases) == len(eight) == 48
    assert {r["name"] for r in cases} == {r["name"] for r in eight}
    summary = summaries(cases, eight)
    if args.output:
        result = dict(python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__,
                      summary=summary, cases=cases, eight=eight,
                      script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
        with args.output.open("x", encoding="utf-8") as stream:
            json.dump(result, stream, allow_nan=False, indent=1, default=lambda s: s.item())
            stream.write("\n")


if __name__ == "__main__":
    main()
