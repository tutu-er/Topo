"""Two calendars for applying the overlap game to locked Topo examples.

The game player order is (early, other players). Output columns are in
the original household order. All policy decisions use only the forecast,
the availability calendar and the known scale. See OVERLAP.md.
"""

from dataclasses import replace
from fractions import Fraction as Q
from itertools import combinations

import numpy as np

from probe.model import topo
from probe.replay import physical, truth_audit

from .device_study import count_rows, errors
from .dispatch import ReusedSlots
from .feeder import BASE, DELTA, K, NOISE, PS, READINGS, TRIALS, decide
from .overlap import Point, equal_energy, frame, inward_root
from .overlap_check import exact_game, require
from .reference import all_pairs


def calendar(m):
    if m == 2:
        return 0, 3, 100
    if m == 4:
        return 2, 10, 60
    raise ValueError("Only the two illustrative calendars are specified")


def headroom(context):
    _, h, _, _, _, controls, _ = context
    _, _, percent = calendar(len(controls))
    return tuple(
        Q(BASE)
        * min(
            Q(float(h.p[i])) * Q(percent, 100),
            Q(float(h.inputs.room_up[i])),
            Q(float(h.inputs.room_down[i])),
        )
        for i in controls
    )


def orders(m, q, optimum):
    """Construct comparison schedules with the same horizon and energy ceiling."""
    early, length, _ = calendar(m)
    order = [early] + [i for i in range(m) if i != early]
    n = m - 1
    eye = Q(1, m)

    def pad(a):
        out = np.zeros((length, m))
        out[: len(a), order] = a
        return out

    def pairs(z):
        return frame(m, Point(z, z, z, z), pairs=True, repeats=2)

    # Best balanced probes. This plan is also available without the private round.
    balanced = pairs(q)

    # Keep the common round balanced and spend the rest on solos.
    mixed = np.zeros((length, m))
    mixed[1] = balanced[1]
    if m == 2:
        mixed[0, 0], mixed[2, 1] = inward_root(q), inward_root(1 - 3 * q)
    else:
        a = inward_root(eye - q)
        mixed[0, 0] = a
        for j in range(1, 4):
            mixed[j + 1, j] = a
        k = 5
        for i, j in combinations(range(1, 4), 2):
            # The weak device (2 in original coordinates) needs two pulses.
            r = 2 if 1 in (order[i], order[j]) else 1
            a = inward_root(m * q / (n * n * r))
            mixed[k : k + r, [i, j]] = (a, -a)
            k += r
        require(k == length, "Wrong mixed horizon")

    # Equal energies in the early column and the sum of the late columns.
    # If the first player cannot supply 1/m, move the shortfall to the other.
    equal = pairs(eye)
    x = min(eye, 2 * q)
    y = eye + n * (eye - x)
    equal[0, 0] = inward_root(x - q)
    equal[1, 0], equal[1, 1:] = inward_root(q), -inward_root(y / (n * n))
    out = dict(balanced=pad(balanced), mixed=pad(mixed))
    if m == 4:
        # The chord bound for designs with a balanced joint round is
        # attained when one extra late aggregate probe is available.
        root = np.sqrt(n)
        z = (1 + 2 * float(q) / root) / (m + 2 / root)
        gap = z - float(q)
        split = np.zeros((length, m))
        split[0, 0] = inward_root((1 + 1 / root) * gap)
        split[1] = balanced[1]
        split[2, 1:] = -inward_root((1 + root) * gap / n**2)
        split[3:9] = pairs(z)[2:]
        out["separate"] = pad(split)
    out["equal"] = pad(equal)
    if m == 4:
        # Keep the individual column energies exactly equal in the ideal frame.
        # Round the shared amplitude directly from the rational input cap.
        fair = frame(m, equal_energy(m, q), pairs=True, repeats=2)
        fair[1, 0] = inward_root(q)
        out["fair"] = pad(fair)
    out["optimum"] = pad(frame(m, optimum, pairs=True, repeats=2))
    return out


def score(u, kw):
    """Exact feasibility, a cut, every free-trunk pair and independent box fits."""
    m = len(kw)
    early, length, _ = calendar(m)
    require(u.shape == (length, m), "Calendar shape")
    require(not np.any(np.delete(u[0], early)) and not np.any(u[2:, early]), "Calendar")
    for row in u:
        for x, limit in zip(row, kw, strict=True):
            require(Q(K) * abs(Q(float(x))) <= limit, "Demand cap")
        # The linear screen covers the convex hull of ±e_i, e_i-e_j, and 0.
        for sign in (1, -1):
            require(sum(max(0, sign * Q(float(x))) for x in row) <= 1, "Envelope hull")
    game = exact_game(u)
    require(game["budget"] <= 1 and game["min_edge"] >= 0, "Effort or edge")
    require(game["cut"] == game["phi"] and 0 <= game["shift"] <= Q(1, 2), "Witness")
    box = all_pairs(ReusedSlots(u), np.ones(length))
    require(
        box["count"] == game["count"]
        and abs(box["value"] - float(game["phi"])) < 1e-10,
        "Direct pair fit disagreement",
    )
    return dict(
        exact={k: str(v) if isinstance(v, Q) else v for k, v in game.items()},
        box=box,
        phi=float(game["phi"]),
        budget=float(game["budget"]),
    )


def ac(context, cap, plans, scores):
    """Same simulator, paired noise and decision rule as the previous work.

    Feed the exact commanded rows to the simulator without a second scaling.
    Nonlinear output is never used to choose a design.
    """
    case, h, trees, members, group, controls, meter = context
    m = len(controls)
    _, length, pct = calendar(m)
    commands = {name: K * u for name, u in plans.items()}
    cards = []
    for mask, t in enumerate(trees):
        sim = topo.Simulator(
            replace(
                case.simulator.f, shared=members(mask), r_shared=0.004 if mask else 0.0
            )
        )
        inp = replace(h.inputs, group=group(mask)) if mask else h.inputs
        trial_case = replace(case, inputs=inp, simulator=sim)
        test = replace(h, inputs=inp, trees=(trees[0], t if mask else trees[1]))
        truth = truth_audit(trial_case, test, cap)
        require(
            truth["label"] == int(mask > 0) and truth["truth_in_set"], "History truth"
        )
        hw = sim.meters.base
        require(hw.v_noise == PS.sigma_v, "Noise level")
        gain = np.r_[hw.v0_gain, hw.v_gain[meter]]
        rng = np.random.default_rng([NOISE, 31, m, mask])
        shape = (TRIALS, 2, length, 2)
        g = rng.standard_normal(shape) / np.sqrt(READINGS)
        chi = rng.chisquare(READINGS - 1, shape) / READINGS
        factors = (1 + gain + hw.v_noise * g) ** 2 + hw.v_noise**2 * chi
        outputs = {}
        for name, kw in commands.items():
            full = np.zeros((length, h.model.n))
            full[:, controls] = kw / BASE
            trial = physical(trial_case, test, np.vstack([full, -full]))
            require(all(w["ok"] for w in trial.checks), "AC operating point")
            v2 = trial.voltages[:, [0, 1 + meter]].reshape(2, length, 2) ** 2
            v = v2 * factors
            drops = v[..., 0] - v[..., 1]
            y = (drops[:, 0] - drops[:, 1]) / (2 * DELTA)
            pred = decide(y, kw)
            outputs[name] = dict(
                counts=np.bincount(pred + 1, minlength=len(trees) + 1),
                voltage2=v2,
                checks=trial.checks,
            )
        cards.append(dict(mask=mask, truth=truth, methods=outputs))
    raw = dict(
        commands=commands,
        cases=cards,
        repeats=TRIALS,
        readings=READINGS,
        seed=[NOISE, 31, m],
    )
    counts = list(count_rows(context, pct, raw))
    totals = list(errors(counts, plans, scores))
    return raw, counts, totals
