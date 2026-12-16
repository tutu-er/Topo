"""Validation after the action menus and allocations have been frozen."""
from dataclasses import replace
import math

import numpy as np
from scipy.special import ndtr

from probe.model import CFG, PS
from probe.replay import physical, truth_audit

from .algebra import G, mask, require
from .feeders import subset
from .records import REPLAYS, POLICIES
from .solve import expand


def truth(case, net):
    h = net.h
    # Validate the actual impedance vector even if the shortlist misses it.
    from probe.model import fit_tree
    s = mask(case.simulator.f.shared)
    group = subset(h.inputs, s)
    t = net.trees.get(s)
    if t is None:
        t = fit_tree(h.model, h.inputs.laterals, group, 4)
    audited = replace(case, inputs=replace(case.inputs, group=group))
    info = truth_audit(audited, replace(h, trees=(h.trees[0], t)), net.cap)
    require(info["label"] == int(s != 0), "Topology mapping")
    return dict(mask=s, in_family=s in net.trees, in_binary=s in net.game.groups[:2],
                impedance=info["truth_in_set"], score=info["truth_score"],
                violation=info["box_violation"], target=info["target"])


def factors(case, reporters, K, repeats=1000):
    """Exact average of K noisy squared magnitudes via the normal/chi-square split."""
    sim = case.simulator
    meter = sim.meters.base
    seed = [20261216, 9602, sim.f.n, sim.f.seed, round(1000*sim.f.r_shared), K]
    rng = np.random.default_rng(seed)
    gain = np.r_[meter.v0_gain, meter.v_gain[reporters]]
    size = (2, repeats, 48, len(gain))
    x = (1 + gain + meter.v_noise * rng.standard_normal(size) / math.sqrt(K))**2
    if K > 1:
        x += (meter.v_noise**2 / K)*rng.chisquare(K-1, size=size)
    require(meter.v_noise == PS.sigma_v, "Mismatched design noise parameter")
    return x, seed


def measurements(net, ac, usage, errors):
    """Pre/post changes in squared voltage drop in units of u times the floor."""
    ids = [net.control(net.game.actions[i]) for i in usage]
    cols = [0]+[i+1 for i in net.reporters]
    v2 = ac.voltages[:, cols]**2
    change = errors[1]*v2[ids] - errors[0]*v2[0]
    delta = change[:, :, :1] - change[:, :, 1:]
    observed = np.zeros((len(delta), len(ids), 2))
    for i, j in enumerate(usage):
        read = net.game.actions[j].read
        if read:
            observed[:, i, :len(read)] = delta[:, i, list(read)]
    return observed/.00015


def contrasts(game, counts, K):
    """Pair normals and offsets. Orientation is the first group minus the second."""
    usage = np.repeat(np.arange(len(counts)), counts)
    dist, shift = game.distance(counts)
    d = len(usage)*G(K)*dist
    # Use an exact test for a structural tie. The integer calculation
    # here has at most 48 trials, not the grid denominator of the LP.
    a, b, c = game.statistics(counts)
    zero = a*max(1, c) == b**2
    d[zero] = 0.
    single = np.array([game.actions[i].single for i in usage])
    m = game.meters[usage]
    trunk = single[:, None]*(np.arange(2) < m[:, None])
    l, r = (game.bits[g][:, usage].astype(float) for g in game.pairs.T)
    # Feasible trunk levels 4+shift/2 and 4-shift/2 in units of 4 mOhm.
    diff = l-r+shift[:, None, None]*trunk
    mid = .5*(l+r)+4*trunk
    col = np.arange(2)[None, :] < m[:, None]
    normal = 4*G(K)*(diff - (diff.sum(2)/(m+1))[:, :, None]*col)
    normal[zero] = 0.
    np.testing.assert_allclose(.5*(normal*diff).sum((1, 2)), d, rtol=3e-12, atol=2e-12)
    return usage, normal, (normal*mid).sum((1, 2)), d


def wins(scores, pairs, number):
    """The lowest signed score against any rival, for every class and path."""
    out = np.full((len(scores), number), np.inf)
    for j, (s, t) in enumerate(pairs):
        out[:, s] = np.minimum(out[:, s], scores[:, j])
        out[:, t] = np.minimum(out[:, t], -scores[:, j])
    return out


def judge(game, margins, D, threshold, label):
    selected = (margins > threshold)
    require(np.max(selected.sum(1)) <= 1, "Conflicting declarations")
    counts = selected.sum(axis=0)
    unresolved = len(margins)-sum(counts)
    covered = label in game.groups
    if covered:
        idx = game.groups.index(label)
        right = int(counts[idx])
        wrong = int(sum(counts)-right)
        location = float(margins[:, idx].mean())
    else:
        right, wrong, location = None, None, None
    # Conditional ideal-Gaussian guarantee. Keep separate from AC observations.
    Dmin = min(D)
    lb = max(0., 1-(len(game.groups)-1)*ndtr((threshold-Dmin)/math.sqrt(2*Dmin))) if Dmin else 0.
    return dict(tau=threshold, n=len(margins), right=right, wrong=wrong, abstain=unresolved,
                declarations=counts, mean_margin=location, distance=Dmin, zero_pairs=sum(D == 0),
                ideal_lower=lb)


def decisions(net, ac, n, K, errors, label):
    g = net.game
    usage, normal, offset, D = contrasts(g, n, K)
    obs = measurements(net, ac, usage, errors)
    score = obs.reshape(len(obs), -1) @ normal.reshape(len(normal), -1).T - offset
    require(np.isfinite(score).all(), "Score overflow")
    margins = wins(score, g.pairs, len(g.groups))
    return [judge(g, margins, D, t, label) for t in (CFG["decision_threshold"], 0.)]


def validate(case, net, solutions):
    actual = truth(case, net)
    ac = physical(case, net.h, net.u)
    require(all(r["ok"] for r in ac.checks), "AC operating violation")
    trials, seeds = [], []
    for K in (60, 1, 600):
        errors, seed = factors(case, net.reporters, K)
        seeds.append(seed)
        for row in solutions:
            if (row["b"], row["k"]) not in REPLAYS:
                continue
            for policy in POLICIES:
                n = expand(net.game, row["plans"][policy]["counts"])
                results = decisions(net, ac, n, K, errors, actual["mask"])
                for result in results:
                    trials.append(dict(b=row["b"], k=row["k"], policy=policy, samples=K, **result))
    return dict(truth=actual, seeds=seeds, ac=ac.checks, voltages=ac.voltages, replay=trials)
