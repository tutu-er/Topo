"""Complete factorial local experiment. Run from the root of comp9602_probe."""
import argparse
import math
from time import perf_counter

import numpy as np

from probe.domain import Design
from probe.model import covariance
from probe.oracle import Separator

from .algebra import G, construct, require
from .feeders import network
from .records import BUDGETS, CHANNELS, POLICIES, run
from .reference import reference
from .replay import validate
from .schedules import balanced, nearest
from .solve import compact, expand, point, solve


def direct(net, counts, pair, budget):
    """Full historical QCQP at a selected pair, with actual path coefficients.

    Keep all resistance and reactance variables. The only preprocessing of
    experimental rows is to remove unused actions and whiten both meters.
    """
    g = net.game
    trees = [net.trees[g.groups[i]] for i in g.pairs[pair]]
    domains = tuple(t.domain(net.cap) for t in trees)
    ids = np.flatnonzero(counts)
    f = np.zeros((len(ids), 2, sum(len(t.lo) for t in trees)))
    for ix, j in enumerate(ids):
        act = g.actions[j]
        if not act.read:
            continue
        u = net.u[net.control(act)]
        cols = [net.reporters[l] for l in act.read]
        a, b = (t.response(u)[cols] for t in trees)
        C = np.linalg.cholesky(covariance(cols, 60))
        f[ix, :len(cols)] = np.linalg.solve(C, np.column_stack((a, -b)))/math.sqrt(G())
    model = Design(domains, f, np.zeros(f.shape[:2]), g.price[ids], budget)
    witness = Separator(model)(counts[ids])
    distance = float(g.distance(counts)[0][pair])
    return dict(pair=int(pair), status=witness.status, projected=distance, lo=witness.lo,
                hi=witness.hi, seconds=witness.seconds, repair=witness.repair, x=witness.x,
                vectors=witness.vectors)


def plan(game, x, b, k):
    t0 = perf_counter()
    game.feasible(x, b, k)
    v, p = game.minimum(x)
    n = nearest(game, x, b, k)
    val, pair = game.minimum(n)
    return dict(design=compact(x), worst=p, value=float(v), counts=compact(n), pair=pair,
                money=(n@game.price)/10, reads=n@game.meters, idle=n[0],
                rounded=float(val), exact=str(val), map_s=perf_counter()-t0)


def allocate(net, b, k, check_reference=True):
    g = net.game
    robust = solve(g, b, k)
    require(robust["reason"] == "absolute_gap", f"LP stopped ({b},{k}): {robust['reason']}")
    ref = reference(g, b, k) if check_reference else {}
    nominal = point(g, b, k, net.fit)
    binary = solve(construct(g.groups[:2], g.actions), b, k)
    require(binary["reason"] == "absolute_gap", "Lead-only LP")
    x = [expand(g, a["design"]) for a in (robust, nominal, binary)] + [balanced(g, b, k)]
    plans = {s: plan(g, n, b, k) for s, n in zip(POLICIES, x, strict=True)}
    return dict(b=b, k=k, robust=robust, reference=ref, point=nominal, lead=binary, plans=plans)


def experiment(case):
    net = network(case.inputs)
    sols = [allocate(net, b, k) for b in BUDGETS for k in CHANNELS]
    checks = []
    # One common budget. Check the worst rounded pair under each policy
    # and an alternative involving two non-flat trees under the robust plan.
    row = next(x for x in sols if x["b"] == 36 and x["k"] == 2)
    g = net.game
    for policy in POLICIES:
        rec = row["plans"][policy]
        n = expand(g, rec["counts"])
        checks.append(dict(policy=policy, role="worst", **direct(net, n, rec["pair"], 36)))
        if policy == "robust":
            alt = np.flatnonzero(g.pairs[:, 0] > 0)
            q = g.distance(n)[0]
            pair = alt[np.argmin(q[alt])]
            checks.append(dict(policy=policy, role="two_lines", **direct(net, n, pair, 36)))
    replay = validate(case, net, sols)
    stats = (max(x["robust"]["gap"] for x in sols),
             max(abs(x["reference"]["value"]-x["robust"]["lower"]) for x in sols))
    return dict(model=net.evidence, solutions=sols, checks=checks, **replay), (
        f"{len(g.actions)} actions, gap {stats[0]:.3g}, reference {stats[1]:.3g}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder")
    run(parser.parse_args().folder, ["experiment.py", "replay.py"], experiment)
