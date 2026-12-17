"""Common history gate, safe offers, and separate out-of-design AC replay."""
from dataclasses import replace
from time import perf_counter

import numpy as np

from multi.algebra import mask, members, proper, require
from multi.feeders import (FLOOR, UNIT, controls, devices, envelopes, lead_group,
                           subset)
from probe.model import (BASE, CFG, K, PS, ZBASE, boxfit, build, coefficients,
                         fit_tree, vector)
from probe.replay import physical, truth_audit
from .design import six, twelve
from .proof import check_lift, check_one, menu, signatures
from .risk import DELTA, FAST, SIGMA, SLOW, assess


def history(h, exhaustive=False, stored=None):
    """Verify feasible parameter points. No lower bound on a fit is required.

    Fix the new branch at 4 milliohm, zero reactance. Fit the other lines
    in their boxes by projecting onto the original columns. Recompute each
    score in the full space, including the orthogonal part of the residual.
    """
    start = perf_counter()
    cap, pair = h.gate("broad")
    require(pair is not None, "No eligible initial pair")
    m, flat, inp = h.model, h.trees[0], h.inputs
    d = len(inp.laterals)
    base = [s for s in proper(d) if s.bit_count() in (0, 2, 3, d-1)]
    extra = [mask(i for i in range(d) if (i % 3 == 0) == z) for z in (True, False)] if d == 12 else []
    groups = proper(d) if exhaustive else sorted(set(base+extra))
    z, k = flat.Z, len(flat.family)
    sd = np.sqrt(m.sigma2)
    W = z-m.gamma*z.mean(1, keepdims=True)
    A = np.hstack([((flows@z.T)[:, None, :]*W.T).reshape(-1, k)
                   for flows in (m.Pt, m.Qt)])/sd
    y = (m.Yt/sd).ravel()
    if stored is None:
        Q, R = np.linalg.qr(A)
        param = np.empty((len(groups), 2*k))
    else:
        param = np.asarray(stored)
        require(param.shape == (len(groups), 2*k), "Stored witness dimensions")
    scores, frozen = np.empty(len(groups)), np.empty(len(groups))
    for start_row in range(0, len(groups), 128):
        idx = slice(start_row, start_row+128)
        current = groups[idx]
        u = np.stack([vector(m.n, subset(inp, s)) for s in current])
        add = UNIT/sd*(m.Pt@u.T).T[:, :, None]*(u-m.gamma*u.mean(1, keepdims=True))[:, None, :]
        rhs = y-add.reshape(len(current), -1)
        penalty = flat.penalty+h.beta*(np.array(current) != 0)
        if stored is None:
            param[idx] = [boxfit(R, target, flat.lo, flat.hi)[0] for target in rhs@Q]
        frozen[idx] = .5*np.sum((rhs-A@flat.fit)**2, axis=1)+penalty
        scores[idx] = .5*np.sum((rhs-param[idx]@A.T)**2, axis=1)+penalty
    require(FLOOR == CFG["r_min_mohm"] <= CFG["segment_r_max_mohm"]
            and 0 <= CFG["segment_x_max_mohm"] and np.all(param >= flat.lo)
            and np.all(param <= flat.hi), "Out-of-box witness")
    require(np.max(scores) < cap-1.e-6, "Unverified floor point")
    direct = []
    for j in sorted({1, len(groups)-1, int(scores.argmax()), int(frozen.argmax())}):
        down = subset(inp, groups[j])
        tree = fit_tree(m, inp.laterals, down, floor=FLOOR)
        p = param[j].reshape(2, -1)
        point = np.array([[UNIT, 0.] if group == down else p[:, flat.family.index(group)]
                          for group in tree.family]).T.ravel()
        diff = abs(tree.score(point)-scores[j])
        require(diff < 1.e-7 and np.all(tree.lo <= point) and np.all(point <= tree.hi),
                "Explicit fixed-tree score mismatch")
        direct.append(dict(mask=groups[j], score=tree.score(point), difference=diff))
    core = np.isin(groups, base)
    margins = cap-scores
    wrong = [s for s, x in zip(groups, frozen, strict=True) if s in base and x > cap]
    summary = dict(hours=len(m.Pt), homes=m.n, beta=h.beta, cap=cap, allowance=h.allowance("broad"),
                   initial=[t.score(t.fit) for t in h.trees], floor=FLOOR, total=len(groups),
                   core=len(base), margin=float(min(margins)), core_margin=float(min(margins[core])),
                   two_hit_core=sum(s.bit_count() != 3 or d == 4 for s in base),
                   almost_failed=sum(s.bit_count() == d-1 for s in wrong),
                   fixed_fails=int(sum(frozen > cap)), core_fixed_misses=wrong,
                   alias_margin=min([cap-scores[groups.index(s)] for s in extra], default=None),
                   independent=direct)
    return dict(summary=summary, seconds=perf_counter()-start, groups=groups,
                parameters=param, scores=scores, frozen=frozen)


def prepare(inputs):
    """Only accessible history, proposal and headroom enter the plan."""
    h = build(inputs, FLOOR)
    d = len(inputs.laterals)
    flex = devices(inputs)
    bids, u = controls(inputs, flex)
    band = envelopes(h, bids, u)
    require(len(h.model.Pt) == CFG["history_hours"] == 192, "History window mismatch")
    np.testing.assert_allclose([K, BASE, ZBASE, K/BASE*UNIT, 2*1.02**2*PS.sigma_v],
                               [3, 200, .8, float(DELTA), float(SIGMA)], rtol=1.e-13, atol=0)
    readers = [b[0] for b in inputs.laterals]
    commands = list(menu(d, flex))
    meta = dict(d=d, active=flex, proposal=members(lead_group(inputs), d),
                readers=readers, forecast_hour=inputs.hour, menu_size=len(commands),
                screen=band, min_margin=min(x["margin"] for x in band["controls"]))
    # Show that the nuisance contribution cancels for every offer, for
    # arbitrary old coefficients, before any fitted parameter is used.
    flat = h.trees[0]
    drop = [coefficients(flat.Z, a, np.zeros_like(a)) for a in u]
    worst = max(float(np.max(np.abs(drop[bids.index((i, j))][readers[k]]
                                       -drop[bids.index((i, j))][readers[l]])))
                for i, j, k, l in commands)
    require(worst == 0., "Nuisance path leaks into a contrast")
    meta["nuisance"] = worst
    if len(flex) < d-1:
        blind = sorted(set(range(d))-set(flex))[:2]
        g = signatures(d, commands, [0, mask(blind)])
        require(not np.any(g), "Blind-pair counterexample failed")
        return h, None, dict(**meta, status="blind", blind=blind)
    rows = six(flex) if d == 3 else twelve(CFG["trials"], flex)
    record = check_lift(d, rows, flex)
    g = signatures(d, rows)
    risk = assess(g)
    erase = int(np.argmax(risk["flat_by_erasure"]))
    seq = [bids.index((i, j)) for i, j, k, l in rows]
    # Reconstruct the signs independently in physical terminal coordinates.
    positions = np.array([(readers[k], readers[l]) for _, _, k, l in rows])
    groups = proper(d)
    w = np.stack([vector(h.model.n, subset(inputs, s)) for s in groups])
    factor = UNIT*(w@u[seq].T)
    pred = factor*(w[:, positions[:, 0]]-w[:, positions[:, 1]])
    residual = float(np.max(abs(pred-float(DELTA)*g)))
    require(residual < 2.e-16, "Wrong sign, units or coefficient")
    meta.update(status="ready", plan=record, no_loss=check_one(d, flex),
                physical_difference=residual, risk=risk,
                erase=erase, seq=seq, positions=positions)
    return h, u, meta


def classify(observations, words):
    """Nearest floor word, including the absent-line word. Ties go to the first."""
    levels = words.astype(float)*float(DELTA)
    require(np.isfinite(observations).all(), "Invalid readings")
    return (observations@levels.T-.5*np.sum(levels**2, axis=1)).argmax(1)


def replay(case, h, u, meta, cap):
    """Only validation accesses the simulated membership and AC impedances."""
    sim = case.simulator
    actual = tuple(sim.f.shared)
    label = mask(actual)
    groups = proper(meta["d"])
    require(label in groups, "Out of scope replay")
    if label:
        inp = replace(case.inputs, group=subset(case.inputs, label))
        audit = truth_audit(replace(case, inputs=inp), build(inp, FLOOR), cap)
    else:
        audit = truth_audit(case, h, cap)
    ac = physical(case, h, u)
    require(all(x["ok"] for x in ac.checks), "AC operating violation")
    rows = meta["plan"]["rows"]
    idx = np.delete(np.arange(len(rows)), meta["erase"])
    words = signatures(meta["d"], rows)[:, idx]
    seq = np.array(meta["seq"])[idx]
    readers = meta["positions"][idx].T
    meter = sim.meters.base
    gain = meter.v_gain[readers]
    pre, post = ac.voltages[0, readers+1], ac.voltages[seq, readers+1]
    levels = np.stack([pre, post])
    data = {}
    for m in (SLOW, FAST):
        seed = [20261217, sim.f.seed, sim.f.n, round(sim.f.r_shared*1000), m]
        rng = np.random.default_rng(seed)
        size = (CFG["repeats"], *levels.shape)
        # Average of m independent squared noisy magnitudes. Each window,
        # trial and meter has fresh noise, with fixed hardware gains.
        amp = 1+gain+meter.v_noise*rng.standard_normal(size)/np.sqrt(m)
        sq = levels**2*(amp**2+(meter.v_noise**2/m)*rng.chisquare(m-1, size=size))
        y = (sq[:, 1, 1]-sq[:, 1, 0])-(sq[:, 0, 1]-sq[:, 0, 0])
        pick = classify(y, words)
        correct = int(sum(pick == groups.index(label)))
        values, counts = np.unique(np.array(groups)[pick], return_counts=True)
        data[str(m)] = dict(seed=seed, correct=correct, total=len(y), undecided=0, wrong=len(y)-correct,
                            picks={int(k): int(v) for k, v in zip(values, counts, strict=True)},
                            mean=y.mean(0), std=y.std(0, ddof=1))
    return dict(actual=actual, truth=audit, ac=ac.checks, rates=data)
