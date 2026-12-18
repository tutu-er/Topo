"""Certify when optimizing just the peak and total suffices for every norm.

The optional shortcut runs independently: it never reads the complete
benchmark table. A failed or inconclusive test triggers full optimization.
"""

from argparse import ArgumentParser
from dataclasses import dataclass
from fractions import Fraction as Q
import json
from math import sqrt
from pathlib import Path

import numpy as np

from .design import costs, prefix, probes, solve
from .proof import certify, endpoints, qarray, require, support
from .study import GAP, TOL, decode, inputs, pack, save


@dataclass
class Formula:
    """An exact benchmark or simultaneous value at X = 2 (I - 11'/m)."""

    charge: np.ndarray
    lower: Q
    gap = Q(0)

    @property
    def upper(self):
        return self.lower


def equal_tests(c):
    """Which optima does the uniform-energy design attain? Use exact prices."""
    x = sorted(qarray(costs(c)))
    return x[1] == x[-1], len(x) * (x[0] + x[1]) >= sum(x)


def signals(answer):
    """Return a floating factor of the certified design."""
    if isinstance(answer, Formula):
        m = len(answer.charge)
        return probes(2 * (np.eye(m - 1) - 1 / m))
    return probes(answer.plan.gram * float(answer.scale))


def exceeds(lhs, u, v):
    """Exact strict inequality sqrt(lhs) > sqrt(u) + sqrt(v)."""
    diff = lhs - u - v
    return diff > 0 and diff * diff > 4 * u * v


def check_rank(rank, paid, radius2, ends):
    """Check strict slack or violation for every optimal two-score design."""
    if exceeds(ends.lower * rank.lower, paid, radius2):
        return "slack"
    if exceeds(paid, ends.upper * rank.upper, radius2):
        return "violated"
    return "undecided"


def screen(c, tol=TOL, *, replay=None, use_equal=True):
    c = costs(c)
    m = len(c)
    used = {}
    all_scores, total_equal = equal_tests(c)
    charge = qarray(c) * Q(2 * (m - 1), m)
    if use_equal and all_scores:
        return Formula(charge, Q(1)), used, {}, Q(0)

    def run(name, rule, low=None, target=None):
        arg = rule if isinstance(rule, int) else np.asarray(rule, dtype=float)
        a = (
            solve(c, arg, tol=tol, target=target)
            if replay is None
            else decode(replay["runs"][name])
        )
        require(
            a.status == "tolerance" or (target is not None and a.status == "target"),
            f"Invalid exit at {name}",
        )
        cert = certify(c, a, rule, low)
        used[name] = cert
        return cert

    first = run("k1", 1)
    last = (
        Formula(charge, sum(charge)) if use_equal and total_equal else run(f"k{m}", m)
    )
    hi = endpoints([first.upper] * (m - 1) + [last.upper])
    lo = endpoints([first.lower] * (m - 1) + [last.lower])
    ends = run("ends", hi, lo)
    p = qarray(ends.plan.price)
    p = p / support(p, hi)
    # The geometric mean of any two feasible Grams is feasible. Its
    # charges are bounded by their componentwise geometric means.
    radius2 = 2 * (ends.upper - ends.lower) / min(p)
    paid = prefix(ends.charge)
    flags = {}
    for k in range(2, m):
        # Floating targets only decide when to attempt the rational test.
        def decisive(lb, ub):
            a, r = sqrt(float(paid[k - 1])), sqrt(float(radius2))
            return a + r < sqrt(float(ends.lower) * lb) or a > r + sqrt(
                float(ends.upper) * ub
            )

        rank = run(f"probe{k}", k, target=decisive)
        flags[k] = check_rank(rank, paid[k - 1], radius2, ends)

    if all(flag == "slack" for flag in flags.values()):
        chosen = ends
    else:
        # Reuse the two endpoint calibrations. Count the tests and the
        # endpoint run even when these extra steps have not paid off.
        ranks = [first] + [run(f"k{k}", k) for k in range(2, m)] + [last]
        high = np.min([prefix(t.charge) for t in ranks], axis=0)
        low = np.array([t.lower for t in ranks])
        chosen = run("joint", high, low)
    return chosen, used, flags, radius2


def report(c, replay=None):
    ans, used, flags, radius2 = screen(c, replay=replay)
    require(ans.gap <= GAP, "Final gap too large")
    return {
        "returned": (
            "formula" if not used else "ends" if ans is used["ends"] else "joint"
        ),
        "interval": [str(ans.lower), str(ans.upper)],
        "equal_total": bool(equal_tests(c)[1]),
        "steps": sum(row.plan.steps for row in used.values()),
        "screen": {str(k): v for k, v in flags.items()},
        "radius_squared": str(radius2),
        "runs": {label: pack(row) for label, row in used.items()},
    }


def verify_screen(path):
    saved = json.loads(path.read_text(encoding="utf8"))
    for name, c in inputs():
        require(report(c, saved[name]) == saved[name], f"Failed replay on {name}")
    return saved


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("output", type=Path)
    ap.add_argument("--check", action="store_true")
    args = ap.parse_args()
    if args.check:
        data = verify_screen(args.output)
    else:
        data = {name: report(c) for name, c in inputs()}
        args.output.parent.mkdir(parents=True, exist_ok=True)
        save(args.output, data)
    for name, result in data.items():
        print(
            name,
            result["returned"],
            result["steps"],
            result["screen"],
            {k: v["plan"]["steps"] for k, v in result["runs"].items()},
        )
