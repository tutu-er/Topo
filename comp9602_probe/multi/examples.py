"""Small falsification examples, including both legacy toys and the full-family curve."""
from fractions import Fraction
from pathlib import Path
import argparse
import json

import numpy as np

from probe.domain import toy
from probe.model import build, common_pair, make_case
from probe.certificates import CheckedDomain, fixed
from probe.oracle import Separator

from .algebra import construct, menu, proper, require, symmetric_value
from .records import BUDGETS, CHANNELS
from .schedules import cat
from .solve import EPS, solve


def examples():
    old = []
    for combined in (False, True):
        model = toy(combined)
        bounds = []
        for n in ([2, 0], [0, 2], [1, 1]):
            sol = Separator(model)(np.array(n))
            target = .25 if n[0] == 1 and not combined else 0
            require(sol.lo-1e-10 <= target <= sol.hi+1e-10 and sol.hi-sol.lo < EPS, "Toy")
            bounds.append([sol.lo, sol.hi])
        old.append(dict(coincident=combined, endpoint1=bounds[0], endpoint2=bounds[1], split=bounds[2]))
    h = build(make_case("small", 21, 0).inputs, 0)
    _, domains = h.gate("broad")
    common = common_pair(h.trees, domains)
    require(common is not None, "Collapse not demonstrated")
    pair = np.split(common, [len(h.trees[0].fit)])
    for dom, x in zip(domains, pair):
        CheckedDomain(dom).require(fixed(x))
    diff = max(np.max(abs(h.trees[0].response(a)@pair[0]-h.trees[1].response(a)@pair[1]))
               for a in np.eye(h.model.n))
    require(diff < 1e-13, "Coincidence")
    g = construct(proper(3), menu(3, range(3), 1, False))
    t = solve(g, 36, 1)
    require(t["lower"] <= 2/9 <= t["upper"], "Three-edge example")
    opt = [solve(construct((g.groups[i], g.groups[j]), g.actions), 36, 1) for i, j in g.pairs]
    require(abs(min(r["lower"] for r in opt)-.25) < EPS, "Minimax order")
    miss = solve(construct(proper(5), menu(5, range(3))), 156, 2)
    require(miss["upper"] == 0, "Missing pair")
    exact = []
    # The d=4 transfer-only case falsifies use below the stated dimension.
    g4 = construct(proper(4), menu(4, range(4)))
    n = np.zeros(len(g4.actions), dtype=np.int64)
    n[cat(g4)[-1]] = 1
    require(g4.minimum(n)[0] == Fraction(2, 3), "Four-node counterexample")
    for d in (5, 6):
        graph = construct(proper(d), menu(d, range(d)))
        for b in BUDGETS:
            for k in CHANNELS:
                imp = solve(graph, b, k)
                expected, pulse, transfer = symmetric_value(d, b, k)
                require(imp["lower"] <= float(expected) <= imp["upper"] and imp["gap"] <= EPS,
                        "Full family formula")
                exact.append(dict(d=d, hypotheses=len(graph.groups), pairs=len(graph.pairs), b=b/10, k=k,
                                  expected=str(expected), pulse=str(pulse), transfer=str(transfer),
                                  lower=imp["lower"], upper=imp["upper"], iterations=imp["iterations"]))
    return dict(binary=old, zero_floor_max_difference=float(diff), absent_pair_upper=miss["upper"],
                three_edge=[t["lower"], t["upper"]], pure_rivals=[v["lower"] for v in opt],
                four_transfer_only=str(g4.minimum(n)[0]), exhaustive=exact)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    dest = parser.parse_args().output
    data = examples()
    dest.write_text(json.dumps(data, indent=2)+"\n", encoding="utf8", newline="\n")
    print("Toy, collapse, nonexchangeability and", len(data["exhaustive"]), "full designs verified")
