"""Fresh nonlinear AC paths and a separate matched Gaussian validation.

The AC decision uses the same voltage boundary at any precision K.
Thus a fixed-design log offset is rescaled by K/K_design. For the
secondary guarded decision, the additional log margin stays at 4.6.
"""
from argparse import ArgumentParser
from dataclasses import dataclass
import math
from pathlib import Path

import numpy as np
from threadpoolctl import threadpool_limits

from probe.model import CFG, PS
from probe.replay import physical
from multi.algebra import G, proper, require
from multi.feeders import network
from multi.records import inputs, read, run
from multi.replay import truth, measurements, contrasts
from multi.solve import expand
from .balance import Q, SCALE
from .horizon import PROGRAM
from .packing import FILES, METHODS
from .sharp import assignment, LOG, LEVEL

REPLAY = PROGRAM+FILES+["../joint/replay.py"]
AC_N = 1000
IDEAL_N = 20000


def noise(case, reporters, k, repeats=AC_N):
    """Squared-magnitude averages, with one shared source reading per window."""
    sim = case.simulator
    m = sim.meters.base
    seed = [20261216, 960203, sim.f.n, sim.f.seed, round(1000*sim.f.r_shared), int(k)]
    rng = np.random.default_rng(seed)
    gain = np.r_[m.v0_gain, m.v_gain[reporters]]
    size = (2, repeats, 48, len(gain))
    z = (1+gain+m.v_noise*rng.standard_normal(size)/np.sqrt(k))**2
    z += (m.v_noise**2/k)*rng.chisquare(k-1, size=size)
    require(m.v_noise == PS.sigma_v, "Unexpected AC noise")
    return z, seed


@dataclass
class Rule:
    labels: list
    usage: np.ndarray
    basis: np.ndarray     # centered means in the original meter basis
    dual: np.ndarray      # basis times normalized precision
    white: np.ndarray     # row coordinates, precision square root applied
    norms: np.ndarray
    offsets: np.ndarray   # additive log biases at K=1

    def score(self, y, k):
        return 2*G(k)*(y.reshape(len(y), -1)@self.dual.T-.5*self.norms)

    def matched(self, ids, k, seed):
        """Noise reused across labels in one design. Counts are conditional."""
        rng = np.random.default_rng(seed)
        result = []
        c = 2*G(k)
        shift = k*self.offsets
        for i in ids:
            d2 = c*np.sum((self.white-self.white[i])**2, axis=1)
            active = np.arange(len(d2)) != i
            require(min(d2[active]) > 0, "Blind pair in matched check")
            t = .5*d2+shift[i]-shift
            p = Q(t[active]/np.sqrt(d2[active])).sum()
            result.append(dict(index=int(i), group=self.labels[i], failed=0, union=p, threshold=t))
        for start in range(0, IDEAL_N, 500):
            z = rng.standard_normal((min(500, IDEAL_N-start), self.white.shape[1]))
            errors = (np.sqrt(c)*z)@self.white.T
            for r in result:
                i = r["index"]
                v = errors-r["threshold"]
                v[:, i] = -np.inf
                r["failed"] += int(np.sum(v.max(axis=1) >= errors[:, i]))
        for r in result:
            del r["threshold"]
        return dict(n=IDEAL_N, k=int(k), seed=seed, labels=result)


def build(labels, usage, orders, offsets):
    """Compute every score from the same projected means.

    Padding a trial with unused coordinates has no effect. Exact
    pre-division integer arithmetic keeps identical rows identical.
    """
    require(len(usage) == len(orders) == 48, "AC duration")
    h = len(labels)
    bits = np.zeros((h, 48, 2), np.int64)
    trunk = np.zeros((48, 2), np.int64)
    w = np.zeros((48, 2, 2), np.int64)
    for j, a in enumerate(orders):
        m = len(a.read)
        if m:
            bits[:, j, :m] = [a.code(s) for s in labels]
            trunk[j, :m] = a.single
            w[j, :m, :m] = 6*np.eye(m, dtype=np.int64)-6//(m+1)
    u = np.einsum("tij,tj->ti", w, trunk)
    b = np.einsum("hti,ti->h", bits, u)
    c = max(1, int((trunk*u).sum()))
    require(min(b) >= 0 and max(b) <= c, "Trunk projection")
    raw = (bits*c-b[:, None, None]*trunk)/c
    dual = np.einsum("tij,htj->hti", w/3, raw)
    require(np.max(np.abs((dual*trunk).sum(axis=(1, 2)))) < 1e-10, "Residual common component")
    root = np.linalg.cholesky(w/3+np.eye(2)[None, :, :]*(np.diagonal(w, axis1=1, axis2=2) == 0)[:, None])
    white = np.einsum("hti,tij->htj", raw, root).reshape(h, 96)
    norms = (raw*dual).sum(axis=(1, 2))
    np.testing.assert_allclose(norms, (white*white).sum(1), atol=1e-13)
    return Rule(list(labels), np.asarray(usage), raw.reshape(h, 96), dual.reshape(h, 96),
                white, norms, offsets)


def local_rule(g, item):
    n = expand(g, item["counts"])
    use = np.repeat(np.arange(len(n)), n)
    bias = np.asarray(item["potential"])*SCALE if item["separated"] else None
    r = build(g.groups, use, [g.actions[j] for j in use], bias)
    # Verify all score coefficients and midpoint terms using the former
    # pairwise implementation, which retains an uncentered trunk.
    ids, normals, offset, d = contrasts(g, n, 60)
    l, h = g.pairs.T
    np.testing.assert_array_equal(ids, use)
    np.testing.assert_allclose((r.dual[l]-r.dual[h])*2*G(), normals.reshape(len(l), -1), atol=1e-12)
    np.testing.assert_allclose((r.norms[l]-r.norms[h])*G(), offset, atol=1e-12)
    np.testing.assert_allclose(G()*np.sum((r.white[l]-r.white[h])**2, 1), d, atol=1e-12)
    return r


def full_rule(net):
    ops = assignment(net.flex)
    ids = [net.game.actions.index(a) for a in ops]
    h = proper(12)
    r = build(h, ids, ops, None)
    groups = np.array([0 if not s else 3 if s.bit_count() > 2 else
                       1 if r.norms[i] < 2 else 2 for i, s in enumerate(h)])
    require(np.bincount(groups).tolist() == [1, 36, 30, 4016], "Full decision")
    r.offsets = np.array(LOG, dtype=float)[groups]/LEVEL
    return r, [int(np.flatnonzero(groups == v)[0]) for v in range(4)]


def classify(rule, scores, actual, k):
    """A tie with any rival leads to no declaration."""
    require(np.isfinite(scores).all(), "Invalid logits")
    for adjusted in ([False, True] if rule.offsets is not None else [False]):
        s = scores+k*rule.offsets if adjusted else scores
        chosen = np.argmax(s, 1)
        best = np.take_along_axis(s, chosen[:, None], axis=1).ravel()
        # Avoid any arbitrary tie-breaking at unidentifiable parameters.
        delta = best-np.partition(s, -2, axis=1)[:, -2]
        for guard in (0., CFG["decision_threshold"]):
            declared = delta > guard
            counts = np.bincount(chosen[declared], minlength=len(rule.labels))
            right = int(counts[rule.labels.index(actual)]) if actual in rule.labels else 0
            abstain = int((~declared).sum())
            wrong = len(s)-right-abstain
            outcomes = np.where(declared, np.where(np.asarray(rule.labels)[chosen] == actual, 1, -1), 0)
            yield dict(adjusted=adjusted, guard=guard, k=k, correct=right, wrong=wrong, abstain=abstain,
                       declarations=[[int(j), int(counts[j])] for j in np.flatnonzero(counts)],
                       outcomes=outcomes)


def evaluate(case, path, full):
    # Schedules come only from archived designs. All simulator labels
    # appear here, after the planning stage.
    net = network(case.inputs)
    archive = read(path)
    ac = physical(case, net.h, net.u)
    require(all(a["ok"] for a in ac.checks), "AC safety")
    audit = truth(case, net)
    label = audit["mask"]
    rules, metrics = [], []
    sim = case.simulator.f
    stem = [20261216, 960204, sim.n, sim.seed, round(1000*sim.r_shared)]
    for row in archive["rows"]:
        for method in METHODS:
            item = row["plans"][method]
            r = local_rule(net.game, item)
            rules.append((row["k"], method, r))
            if method == "joint":
                prec = math.ceil(item["joint"]["k_high"])
                z = r.matched(range(len(r.labels)), prec, stem+[row["k"]])
                require(max(v["union"] for v in z["labels"]) <= .05, "Recovered coherent offsets")
                metrics.append(dict(slots=row["k"], **z))
    dense = []
    if full:
        r, ids = full_rule(net)
        rules.append((2, "full", r))
        if case.name == "n6-66-0":
            dense.append(r.matched(ids, 3136, stem+[3]))
            r.offsets = np.zeros_like(r.offsets)
            dense.append(r.matched(ids, 5176, stem+[4]))
            rules[-1] = (2, "full", full_rule(net)[0])
    trials, seeds = [], []
    for k in ([60, 600, 3136, 5176] if full else [60, 600]):
        errors, seed = noise(case, net.reporters, k)
        seeds.append(seed)
        for slots, method, r in rules:
            if k > 600 and method != "full":
                continue
            y = measurements(net, ac, r.usage, errors)
            scores = r.score(y, k)
            for res in classify(r, scores, label, k):
                trials.append(dict(slots=slots, method=method, **res))
    return dict(truth=audit, ac=ac.checks, voltages=ac.voltages, seeds=seeds, ideal=metrics,
                dense=dense, trials=trials), f'{len(trials)} replay settings, included {audit["in_family"]}'


def run_replay(base):
    require(read(base/"plans"/"environment.json")["software"] == inputs(FILES) and
            not read(base/"plans"/"status.json")["failures"], "Missing plans")
    results = read(base/"horizon.json.gz")
    require(results["software"] == inputs(PROGRAM) and results["any_rule"] == LEVEL, "Integer proof")
    dense = {row["case"] for row in results["covered"]}
    with threadpool_limits(limits=1):
        run(base/"replay", REPLAY,
            lambda c: evaluate(c, base/"plans"/(c.name+".json.gz"), c.name in dense))


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("base", type=Path)
    run_replay(parser.parse_args().base)
