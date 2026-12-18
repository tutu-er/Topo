"""Feasible and enclosing sets for the two Topo histories, in exact arithmetic."""

from fractions import Fraction as Q
from itertools import product
import json
from pathlib import Path

import numpy as np

from .proof import rational


def data(homes):
    path = Path(__file__).with_name("data") / f"homes{homes}.json"
    return json.loads(path.read_text(encoding="utf8"))


def require(cond, msg):
    if not cond:
        raise ArithmeticError(msg)


def local_centers(case):
    """Sum of lateral and private resistance, in mOhm, from the H0 fit."""
    a = case["trees"][0]
    k = len(case["inside"])
    x = np.asarray(a["fit"])
    unit = case["unit_coeff"]
    return [case["unit_mohm"] * (x[i] + x[j]) / unit for i, j in a["local"][:k]]


def widths(case, percent):
    """The optional calibration uses rounded total *difference* bounds."""
    if percent is None:
        return np.full(len(case["inside"]), 30.0)
    b = np.round(
        2 * np.array(local_centers(case)) * (percent / 100) / case["unit_mohm"], 3
    )
    if (b > 4).any() or (b < 0).any():
        raise ValueError("Outside the verified inner box")
    return b


def read_tree(raw, case):
    tree = raw.copy()
    for key in ("lo", "hi", "A", "c", "fit"):
        tree[key] = rational(raw[key])
    for key in ("constant", "penalty"):
        tree[key] = Q(raw[key])
    m = len(case["meters"])
    homes = case["homes"]
    family = raw["family"]
    require(family[tree["root"]] == list(range(homes)), "Root")
    ordered = [
        next(row for row in case["laterals"] if j in row) for j in case["meters"]
    ]
    for (i, j), lateral in zip(tree["local"], ordered, strict=True):
        require(family[i] == lateral and family[j] == [lateral[0]], "Local identity")
    if tree["disputed"] is not None:
        require(
            family[tree["disputed"]]
            == sorted(j for i in case["inside"] for j in case["laterals"][i]),
            "Shared line",
        )
    # Independently reconstruct and check every input-output path.
    z = np.array([[int(j in group) for group in family] for j in case["meters"]])
    for i in range(m):
        for j in range(m):
            expected = [tree["root"]]
            if i == j:
                expected += tree["local"][i]
            if tree["disputed"] is not None and max(i, j) < len(case["inside"]):
                expected.append(tree["disputed"])
            require(
                list(np.flatnonzero(z[i] * z[j])) == sorted(expected), "Path mismatch"
            )
    tree["path"] = z
    return tree


def slack(tree, x, cap):
    require((tree["lo"] <= x).all() and (x <= tree["hi"]).all(), "Box violation")
    residual = tree["A"] @ x - tree["c"]
    score = tree["penalty"] + (tree["constant"] + residual @ residual) / 2
    require(score <= cap, "Historical score exceeds cap")
    return cap - score


def lift(a, b, x):
    """Retain common R and X, insert zero R and X for the new edge."""
    y = np.full_like(b["fit"], Q(0))
    for j, item in enumerate(a["family"]):
        i = b["family"].index(item)
        y.reshape(2, -1)[:, i] = x.reshape(2, -1)[:, j]
    return y


def response(tree, x):
    z = tree["path"]
    return (z * x[: z.shape[1]]) @ z.T


def audit(case):
    a, b = [read_tree(t, case) for t in case["trees"]]
    k, m = len(case["inside"]), len(case["meters"])
    cap, unit = Q(case["cap"]), Q(case["unit_coeff"])
    line = b["disputed"]
    require(b["lo"][line] == unit and b["hi"][line] == 4 * unit, "Disputed gain")
    for tree in (a, b):
        headroom = slack(tree, tree["fit"], cap)
        require(abs(float(cap - headroom) - tree["raw_score"]) < 1e-8, "Raw score")
        for i, j in tree["local"][:k]:
            require(tree["lo"][i] == tree["lo"][j] == 0, "Lower bound")
            require(tree["hi"][i] + tree["hi"][j] <= 30 * unit, "Outer box")

    x = a["fit"]
    y = lift(a, b, x)
    # What if the line could have zero impedance?
    relaxed = dict(b, lo=b["lo"].copy())
    relaxed["lo"][line] = Q(0)
    zero = slack(relaxed, y, cap)
    require(np.array_equal(response(a, x), response(b, y)), "Zero floor overlap")

    y[line] = unit
    minima = []
    for tree, center in ((a, x), (b, y)):
        vals = []
        for signs in product((-1, 1), repeat=k):
            z = center.copy()
            for (i, _), sign in zip(tree["local"][:k], signs, strict=True):
                z[i] += sign * 2 * unit  # +/-8 mOhm
            vals.append(slack(tree, z, cap))
        minima.append(float(min(vals)))

    # Also a matching upper witness if reference actuation is allowed and
    # the common offset is observed. Both endpoints imply the entire segment.
    v = np.r_[np.ones(k, dtype=int), np.zeros(m - k, dtype=int)]
    raw_slacks = []
    for d in (0, k):
        z = y.copy()
        z[b["root"]] -= Q(k - d, m) * unit
        for i, _ in b["local"][:k]:
            z[i] -= d * unit
        raw_slacks.append(float(slack(b, z, cap)))
        diff = (response(b, z) - response(a, x)) / unit
        proof = np.outer(v, v) - d * np.diag(v) - Q(k - d, m)
        require(np.array_equal(diff, proof), "Uncentered witness")
    return dict(
        homes=case["homes"],
        cap=float(cap),
        fit_scores=[a["raw_score"], b["raw_score"]],
        centers_mohm=local_centers(case),
        corners_per_tree=2**k,
        minimum_slacks=minima,
        zero_floor_slack=float(zero),
        common_offset_known_slacks=raw_slacks,
    )
