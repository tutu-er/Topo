"""Out-of-design validation only. No simulator parameters are used by solve()."""
from dataclasses import dataclass

import numpy as np

from .model import CFG, PS, ZBASE, covariance, physics
from .screen import equipment


def truth_audit(case, h, cap):
    """Map AC branches back to their downstream supports to test coverage."""
    label = case.validation_label()
    if label == -1:
        return dict(label=label, truth_in_set=False, truth_score=None, box_violation=None,
                    target=case.simulator.f.shared)
    sim = case.simulator
    order, parent, incoming = physics.radial_order(sim.net)
    groups = {i: set() for i in order}
    for i, node in enumerate(sim.labels):
        groups[node].add(i)
    tree = h.trees[label]
    x = np.zeros_like(tree.fit)
    for node in reversed(order[1:]):
        index = tree.family.index(tuple(sorted(groups[node])))
        edge = incoming[node]
        x[index] += 2 * edge["r_ohm"] / ZBASE
        x[index + len(tree.family)] += 2 * edge["x_ohm"] / ZBASE
        groups[parent[node]].update(groups[node])
    score = tree.score(x)
    # The same value expressed in ohms and milliohms can differ by one ulp.
    violation = float(max(0., max(tree.lo-x), max(x-tree.hi)))
    return dict(label=label, truth_in_set=bool(violation < 1e-12 and score <= cap),
                truth_score=score, box_violation=violation, target=sim.f.shared)


@dataclass(frozen=True)
class Physical:
    voltages: np.ndarray
    checks: list


def physical(case, h, menu):
    """One AC evaluation per distinct action under the fixed operating point."""
    sim = case.simulator
    rows = len(menu)
    order, v, power, _ = physics.power_flow(
        sim.net, sim.labels, h.p[None, :] + menu, np.tile(h.q, (rows, 1)),
        np.full(rows, np.sqrt(h.v0sq)), tolerance=1e-11, max_iterations=300)
    checks = []
    for j, (u, y, s) in enumerate(zip(menu, v, power)):
        e = equipment(h, u)
        ok = (e["room"] and e["capacity"] and abs(s) <= PS.transformer and
              y.min() >= PS.band[0] and y.max() <= PS.band[1])
        checks.append(dict(action=j, min_pu=y.min(), max_pu=y.max(),
                           ac_kva_pu=abs(s), ok=bool(ok)))
    bus = [order.index(i) for i in [sim.net["root_bus"], *sim.labels]]
    return Physical(v[:, bus], checks)


def draw_factors(case, roles, samples, repeats=CFG["repeats"], n=CFG["trials"]):
    """Exact distribution of averages of K squared noisy magnitudes.

    For K independent N(0,1) samples, split the sum of squares into K times
    the squared sample mean plus an independent chi-square with K-1 d.f.
    Use distinct streams per data-generating case. Index 0/1 denotes
    pre/post. The source is one channel shared across meters. Paths are
    paired across policies and shared across layouts/budgets for a feeder.
    """
    sim = case.simulator
    meter = sim.meters.base
    seed = [CFG["replay_seed"], sim.f.n, sim.f.seed, round(1000*sim.f.r_shared), samples]
    rng = np.random.default_rng(seed)
    gain = np.r_[meter.v0_gain, meter.v_gain[list(roles)]]
    size = (2, repeats, n, len(gain))
    out = (1 + gain + meter.v_noise * rng.standard_normal(size) / np.sqrt(samples))**2
    if samples > 1:
        out += (meter.v_noise**2 / samples) * rng.chisquare(samples-1, size=size)
    return out


def detector(h, menu, sensors, counts, samples, witness):
    """Closest-pair affine score on the rounded schedule, in raw drop units."""
    split = len(h.trees[0].fit)
    X = ((witness.x[:split], witness.x[split:]) if witness is not None
         else tuple(tree.fit for tree in h.trees))
    means = [np.array([(tree.response(u) @ x)[list(sensors)] for u in menu])
             for tree, x in zip(h.trees, X)]
    delta = means[1] - means[0]
    normal = np.linalg.solve(covariance(sensors, samples), delta.T).T
    midpoint = (means[0] + means[1]) / 2
    distance = float(.5 * counts @ np.sum(delta * normal, axis=1))
    if witness is not None and abs(distance - witness.hi * counts.sum()) > 1e-8:
        raise ArithmeticError("Mismatch between schedule and raw likelihood contrast")
    return normal, midpoint, distance


def replay(h, ac, menu, roles, sensors, counts, samples, factors, witness, label):
    """Count the two declarations and abstentions with the pre-fixed threshold."""
    usage = np.repeat(np.arange(len(menu)), counts)
    if len(usage) != factors.shape[2] or not all(ac.checks[i]["ok"] for i in set(usage) | {0}):
        raise ArithmeticError("Unsafe AC state or schedule length mismatch")
    cols = [0] + [i+1 for i in sensors]
    indices = [0] + [roles.index(i)+1 for i in sensors]
    before = ac.voltages[0, cols]**2 * factors[0][:, :, indices]
    after = ac.voltages[usage][:, cols]**2 * factors[1][:, :, indices]
    change = after - before
    observed = change[:, :, :1] - change[:, :, 1:]
    normal, midpoint, distance = detector(h, menu, sensors, counts, samples, witness)
    scores = np.sum((observed - midpoint[usage]) * normal[usage], axis=(1, 2))
    if not np.isfinite(scores).all():
        raise ArithmeticError("Non-finite likelihood contrast")
    threshold = CFG["decision_threshold"]
    pick = np.where(scores > threshold, 1, np.where(scores < -threshold, 0, -1))
    if distance < 1e-8:
        pick.fill(-1)
    h0, h1, abstain = (int((pick == x).sum()) for x in (0, 1, -1))
    right = (h0, h1)[label] if label >= 0 else None
    wrong = (h1, h0)[label] if label >= 0 else None
    return (dict(h0=h0, h1=h1, abstain=abstain, right=right, wrong=wrong,
                 repeats=len(scores), mean=float(scores.mean()), sd=float(scores.std(ddof=1)),
                 distance=distance), scores)
