"""Locked Topo histories, path witnesses and paired out-of-model AC trials."""

from dataclasses import replace
from fractions import Fraction
from math import sqrt

import numpy as np
from box_check import bounds, noon
from probe.certificates import CheckedDomain, fixed
from probe.model import (
    BASE,
    CFG,
    EFF,
    K,
    PS,
    ZBASE,
    Case,
    Inputs,
    boxfit,
    build,
    fit_tree,
    make_case,
    node_probe_roots,
    topo,
    vector,
)
from probe.replay import physical, truth_audit
from probe.screen import equipment, voltage_limits
from .reference import groups


READINGS = 1800
TRIALS = 2000
HIST_SEED = 21
NOISE = 20261217
UNIT = 4
DELTA = K / BASE * EFF * UNIT
SIGMA = 2 * 1.02**2 * PS.sigma_v
SCALE = READINGS * (DELTA / SIGMA) ** 2


def check(ok, msg):
    if not ok:
        raise ArithmeticError(msg)


def setup(m):
    if m == 2:
        case = make_case("small", HIST_SEED, 0)
        return case, (0, 2), 1
    f = topo.Feeder(
        blocks=m + 1,
        per=2,
        seed=HIST_SEED,
        hours=CFG["history_hours"],
        **node_probe_roots.SETTINGS["base"],
    )
    sim = topo.Simulator(f)
    laterals = tuple(topo.block_meters(f))
    room = vector(f.n, [group[0] for group in laterals[:-1]]) * K / BASE
    inp = Inputs(
        sim.history(),
        laterals,
        laterals[0] + laterals[-1],
        room,
        room,
        CFG["forecast_hour"],
    )
    return Case(f"anchor-{m}", inp, sim, None), tuple(range(m)), m


def sites(case, players, reader):
    def members(mask):
        if mask == 0:
            return ()
        return tuple(
            sorted(
                [reader] + [node for j, node in enumerate(players) if (mask >> j) & 1]
            )
        )

    def group(mask):
        return tuple(a for b in members(mask) for a in case.inputs.laterals[b])

    controls = [case.inputs.laterals[i][0] for i in players]
    meter = case.inputs.laterals[reader][0]
    return members, group, controls, meter


def history(m):
    """All candidate families use the same measured history and score cap."""
    case, players, reader = setup(m)
    members, group, controls, meter = sites(case, players, reader)
    h = build(case.inputs, UNIT)
    trees = [h.trees[0]] + [
        fit_tree(h.model, h.inputs.laterals, group(s), UNIT)
        for s in range(1, (1 << m) - 1)
    ]
    scores = [t.score(t.fit) for t in trees]
    cap = min(scores) + h.allowance("broad")
    all_users = tuple(range(h.model.n))
    a0 = trees[0].fit[trees[0].family.index(all_users)] / EFF
    base = min(56.0, UNIT * np.floor(a0 / UNIT))
    records = []
    fits = []
    np.testing.assert_allclose(
        [BASE, K, ZBASE, DELTA, SIGMA],
        [200, 3, 0.8, 0.00015, 0.0010404],
        rtol=0,
        atol=1.0e-14,
    )
    for mask, t in enumerate(trees):
        idx = [t.family.index(all_users)] + (
            [t.family.index(group(mask))] if mask else []
        )
        free = np.setdiff1d(np.arange(len(t.lo)), idx)
        fits.append(
            [
                t.fit[idx[0]] / (UNIT * EFF),
                t.fit[idx[1]] / (UNIT * EFF) if mask else 0.0,
            ]
        )
        domain = CheckedDomain(t.domain(cap))
        domain.require(fixed(t.fit))
        expected = np.zeros((m, len(t.lo)))
        expected[:, idx[0]] = 1
        if mask:
            expected[:, idx[1]] = groups(m)[mask]
        direct = np.vstack([t.response(u)[meter] for u in np.eye(h.model.n)[controls]])
        np.testing.assert_array_equal(direct, expected)
        evidence = []
        for trunk in [base] if mask else [base, base + UNIT / 2]:
            x = t.fit.copy()
            x[idx] = np.array([trunk] + ([UNIT] if mask else [])) * EFF
            x[free], _ = boxfit(
                t.A[:, free], t.c - t.A[:, idx] @ x[idx], t.lo[free], t.hi[free]
            )
            domain.require(fixed(x))
            r, q = x.reshape(2, -1)
            pred = ((h.model.Pt @ t.Z.T) * r + (h.model.Qt @ t.Z.T) * q) @ t.Z
            residual = (
                pred - h.model.gamma * pred.mean(axis=1, keepdims=True) - h.model.Yt
            )
            score = 0.5 * np.sum(residual**2) / h.model.sigma2 + t.penalty
            check(
                abs(t.score(x) - score) < 1.0e-7 and cap - score > 1.0e-5,
                "Historical support",
            )
            evidence.append(
                dict(trunk=trunk, parameters=x, score=score, slack=cap - score)
            )
        records.append(
            dict(
                mask=mask,
                group=group(mask),
                family=t.family,
                fit=t.fit,
                score=scores[mask],
                witnesses=evidence,
            )
        )
    return (case, h, trees, members, group, controls, meter), dict(
        m=m,
        fit=fits,
        records=records,
        cap=cap,
        base=base,
        min_slack=min(v["slack"] for row in records for v in row["witnesses"]),
        historical_hours=len(h.model.Pt),
        beta=h.beta,
        allowance=h.allowance("broad"),
        worst_fit=max(scores),
        source=case.name,
        controls=controls,
        meter=meter,
    )


def screen(context, menu):
    """Use +/-3 kW per active endpoint as an outer box on every slot."""
    case, h, trees, _, group, controls, meter = context
    p, q, v = noon(h.inputs)
    np.testing.assert_allclose(
        [*map(float, p), *map(float, q), float(v)],
        [*h.p, *h.q, h.v0sq],
        rtol=1.0e-13,
        atol=1.0e-14,
    )
    band = voltage_limits(h)
    lo, hi = [Fraction(float(z)) ** 2 for z in band]
    check(lo < v < hi, "Source out of limits")
    check(PS.transformer == 1.0, "Unexpected transformer rating")
    results = []
    for direction in (-1, 1):
        for slot in menu.profiles():
            change = [0] * len(p)
            for i, z in zip(controls, slot, strict=True):
                change[i] = direction * 3 * int(np.sign(z))
            power = [x + Fraction(y, 200) for x, y in zip(p, change)]
            eq = equipment(h, np.array(change) / BASE)
            check(
                eq["room"] and eq["capacity"] and sum(power) ** 2 + sum(q) ** 2 < 1,
                "Actuator screen",
            )
            for mask in range(len(trees)):
                data = replace(h.inputs, group=group(mask))
                corners = bounds(data, UNIT, power, q, v, bool(mask))
                check(all(lo <= a <= b <= hi for a, b in corners), "Voltage envelope")
                results.append(
                    dict(
                        slot=change,
                        tree=mask,
                        **eq,
                        extrema=np.sqrt(np.asarray(corners, dtype=float)),
                    )
                )
    return dict(
        band=band,
        minimum=min(r["extrema"].min() for r in results),
        maximum=max(r["extrema"].max() for r in results),
        rows=results,
    )


def currents(menu, x, controls, count):
    """q in kW, positive for demand. Reserve common slots, including idle."""
    q = K * menu.profiles() * np.sqrt(np.asarray(x, float))[:, None]
    q *= 1.0 - 2.0e-14
    check(sum(Fraction(float(v)) ** 2 for v in q.ravel()) <= 9, "Budget violation")
    full = np.zeros((len(q), count))
    full[:, controls] = q
    return q, full / BASE


def decide(y, power, labels=None):
    """Profile least squares with unknown common shift and r in [1,4]."""
    u = power / K
    q = u.sum(axis=1)
    labels = groups(u.shape[1]) if labels is None else np.asarray(labels)
    g = labels @ u.T
    if q @ q > 0:
        g = g - (g @ q)[:, None] * q / (q @ q)
    length = np.einsum("ij,ij->i", g, g)
    z = y @ g.T
    r = np.clip(z / np.where(length > 0, length, 1), 1, 4)
    gain = 2 * r * z - r * r * length
    pair = np.partition(gain, -2, axis=1)[:, -2:]
    winner = np.argmax(gain, axis=1)
    winner[pair[:, 1] - pair[:, 0] <= 1.0e-11] = -1
    return winner


def hidden_line(context):
    """The original AC pair that does not contain B is invisible here."""
    case, h, trees, _, group, controls, meter = context
    other = tuple(sorted(i for g in h.inputs.laterals if g[0] in controls for i in g))
    t = fit_tree(h.model, h.inputs.laterals, other, UNIT)
    a = t.family.index(tuple(range(h.model.n)))
    row = np.vstack([t.response(u)[meter] for u in np.eye(h.model.n)[controls]])
    expected = np.zeros_like(row)
    expected[:, a] = 1.0
    np.testing.assert_array_equal(row, expected)
    # Demonstrate a common historical response as well as the row identity.
    cap = min(t.score(t.fit), *(v.score(v.fit) for v in trees)) + h.allowance("broad")
    matches = []
    for tr in (trees[0], t):
        ids = [tr.family.index(tuple(range(h.model.n)))] + (
            [tr.family.index(other)] if tr is t else []
        )
        free = np.setdiff1d(np.arange(len(tr.lo)), ids)
        x = tr.fit.copy()
        x[ids] = np.array([16, UNIT][: len(ids)]) * EFF
        x[free], _ = boxfit(
            tr.A[:, free], tr.c - tr.A[:, ids] @ x[ids], tr.lo[free], tr.hi[free]
        )
        CheckedDomain(tr.domain(cap)).require(fixed(x))
        matches.append(dict(x=x, score=tr.score(x)))
    return dict(
        group=other,
        response_error=np.max(np.abs(row - expected)),
        cap=cap,
        matches=matches,
    )


def replay(context, cap, menu, plans):
    case, h, trees, members, group, controls, meter = context
    full = {name: currents(menu, x, controls, h.model.n) for name, x in plans.items()}
    cards = []
    for mask, t in enumerate(trees):
        sim = topo.Simulator(
            replace(
                case.simulator.f, shared=members(mask), r_shared=0.004 if mask else 0.0
            )
        )
        inputs = replace(h.inputs, group=group(mask)) if mask else h.inputs
        trial_case = replace(case, inputs=inputs, simulator=sim)
        test = replace(h, inputs=inputs, trees=(trees[0], t if mask else trees[1]))
        truth = truth_audit(trial_case, test, cap)
        check(truth["label"] == int(mask > 0), "Wrong replay wiring")
        hardware = sim.meters.base
        check(hardware.v_noise == PS.sigma_v, "Unexpected instrument noise")
        gain = np.r_[hardware.v0_gain, hardware.v_gain[meter]]
        rng = np.random.default_rng([NOISE, 31, menu.n, mask])
        shape = (TRIALS, 2, menu.size, 2)
        noise = rng.standard_normal(shape) / sqrt(READINGS)
        chi = rng.chisquare(READINGS - 1, shape) / READINGS
        factors = (1 + gain + hardware.v_noise * noise) ** 2 + hardware.v_noise**2 * chi
        outputs = {}
        for name, (q, u) in full.items():
            ac = physical(trial_case, test, np.vstack((u, -u)))
            check(all(v["ok"] for v in ac.checks), "AC replay operating limits")
            v2 = ac.voltages[:, [0, meter + 1]].reshape(2, menu.size, 2) ** 2
            values = factors * v2
            drops = values[..., 0] - values[..., 1]
            y = (drops[:, 0] - drops[:, 1]) / (2 * DELTA)
            winners = decide(y, q)
            hits = int(np.sum(winners == mask))
            undecided = int(np.sum(winners < 0))
            outputs[name] = dict(
                right=hits,
                wrong=TRIALS - hits - undecided,
                undecided=undecided,
                counts=np.bincount(winners + 1, minlength=len(trees) + 1),
                voltage2=v2,
                checks=ac.checks,
            )
        cards.append(dict(mask=mask, truth=truth, methods=outputs))
    return dict(
        cases=cards,
        repeats=TRIALS,
        readings=READINGS,
        seed=[NOISE, 31, menu.n],
        truth_in_history=sum(int(row["truth"]["truth_in_set"]) for row in cards),
        commands={k: q for k, (q, u) in full.items()},
    )
