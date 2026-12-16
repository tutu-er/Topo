"""Voltage screens are computed on the same domains used by the game."""
import math

import numpy as np

from .certificates import Checker, down, up
from .model import PS, actions, coefficients, costs, make_design, roles
from .oracle import LinearOracle


def equipment(h, u):
    inputs = h.inputs
    room_ok = (np.all(u <= inputs.room_up + 1e-14)
               and np.all(-u <= inputs.room_down + 1e-14))
    apparent = math.hypot((h.p + u).sum(), h.q.sum())
    return dict(room=bool(room_ok), kva_pu=apparent, capacity=apparent <= PS.transformer)


def voltage_limits(h):
    margin = PS.z * math.sqrt(h.model.sigma2) / 2
    return PS.band[0] + margin, PS.band[1] - margin


def screen(h, domains):
    """Certify all endpoints with a lower bound on min drop and on min -drop.

    The stored interval is an outer bound for each voltage extremum.
    max_gap_v2 bounds the difference from its feasible witness in V^2.
    """
    menu = actions(h.inputs)
    if menu is None:
        return None, []
    vmin, vmax = voltage_limits(h)
    oracles = list(map(LinearOracle, domains))
    records = []
    for i, u in enumerate(menu):
        item = dict(action=i, cost=costs(menu)[i], order=u, **equipment(h, u), voltage=[])
        accepted = item["room"] and item["capacity"] and vmin**2 <= h.v0sq <= vmax**2
        for tree, oracle in zip(h.trees, oracles):
            extrema = []
            for g in coefficients(tree.Z, h.p + u, h.q):
                l0, u0, sm = oracle(g)
                l1, u1, sp = oracle(-g)
                lo = down(h.v0sq + l1)
                hi = up(h.v0sq - l0)
                accepted &= lo >= vmin**2 and hi <= vmax**2
                extrema.append(dict(lo=lo, hi=hi, max_gap_v2=max(u0-l0, u1-l1),
                                    min_drop_status=sm, max_drop_status=sp))
            item["voltage"].append(extrema)
        item["accepted"] = bool(accepted)
        records.append(item)
    if not records[0]["accepted"]:
        return None, records
    return menu[[r["accepted"] for r in records]], records


def structural_test(h, domains, menu, samples, budget):
    """Check the row identity for all impedances, not just a fitted pair."""
    a, b, c = roles(h.inputs)
    pure = actions(h.inputs)[1]
    records = {}
    for i, tree in enumerate(h.trees):
        R = tree.response(pure)
        expected = np.zeros_like(tree.lo)
        if i:
            expected[tree.family.index(h.inputs.group)] = pure[a]
        err = R[b] - R[c] - expected
        if np.max(abs(err)) > 1e-14:
            raise AssertionError("Old path did not cancel")
        records[f"tree{i}_max_row_error"] = np.max(abs(err))
    # If the additional segment can collapse, exhibit the *same* pair
    # for all actions and all terminal voltage channels.
    t0, t1 = h.trees
    if h.floor == 0:
        x = np.zeros_like(t1.lo)
        for j, group in enumerate(t0.family):
            k = t1.family.index(group)
            x[k] = t0.fit[j]
            x[k + len(t1.family)] = t0.fit[j + len(t0.family)]
        records["common_violation"] = domains[1].violation(x)
        if records["common_violation"] == 0.:
            design = make_design(h.trees, domains, menu, range(h.model.n), budget, samples)
            pair = np.r_[t0.fit, x]
            cut, _, _ = Checker(design).values(pair)
            records["common_witness"] = pair
            records["max_common_q"] = cut.max()
            if cut.max() > 1e-20:
                raise AssertionError("Expected overlapping response sets")
    return records
