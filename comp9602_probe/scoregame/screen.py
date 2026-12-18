"""Certify when optimizing just the peak and total suffices for every norm.

The optional shortcut runs independently: it never reads the complete
benchmark table. A failed or inconclusive test triggers full optimization.
"""

from argparse import ArgumentParser
import json
from math import sqrt
from pathlib import Path

import numpy as np

from .design import costs, prefix, solve
from .proof import certify, endpoints, qarray, require, support
from .study import GAP, TOL, decode, inputs, pack, save


def exceeds(lhs, u, v):
    """Exact strict inequality sqrt(lhs) > sqrt(u) + sqrt(v)."""
    diff = lhs - u - v
    return diff > 0 and diff * diff > 4 * u * v


def check_rank(rank, paid, radius2, ends):
    """True means every endpoint optimum has strict slack in this rank."""
    if exceeds(ends.lower * rank.lower, paid, radius2):
        return "slack"
    if exceeds(paid, ends.upper * rank.upper, radius2):
        return "violated"
    return "undecided"


def screen(c, tol=TOL, *, replay=None):
    c = costs(c)
    m = len(c)
    used = {}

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

    first, last = run("k1", 1), run(f"k{m}", m)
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
        "returned": "ends" if ans is used["ends"] else "joint",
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
