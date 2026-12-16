"""Round orbit designs to whole trials and improve by screened single exchanges.

Both criteria get the same starting pool. Candidate ranking for the joint
criterion uses an upper bound from the current decision prices. All
retained sampling requirements are certified anew for the fixed counts.
No local search status is used as a global integer bound.
"""
from argparse import ArgumentParser
from pathlib import Path
from time import perf_counter

import numpy as np
from threadpoolctl import threadpool_limits

from multi.algebra import require
from multi.experiment import direct
from multi.feeders import network
from multi.records import inputs, read, run
from multi.schedules import nearest
from multi.solve import compact, expand, solve, point
from .balance import Decisions
from .grid import CORE, representatives
from .panel import local, explicit
from .proof import fixed

FILES = CORE+["experiment.py", "replay.py", "../joint/packing.py"]
N = 48
B = 36
LIMIT = 2500         # cap even with repeated cut filtering in one pass
PASSES = 24
METHODS = ("point", "legacy", "distance", "joint")


def separate(game, p, nums, k):
    """Match whole-trial sums of pair contrasts to their orbit targets."""
    m = nearest(p, np.asarray(nums, dtype=np.int64), B, k)
    n = np.zeros(len(p.cols), dtype=np.int64)
    a = np.vstack([game.A, 2*game.B]).astype(float)
    delta = np.zeros(len(a))
    for c in np.flatnonzero(m):
        ids = np.flatnonzero(p.cols == c)
        z = a[:, ids]
        if len(ids) == 1:
            n[ids] = m[c]
            continue
        loss = z-z.mean(1, keepdims=True)
        norm = (loss*loss).sum(0)
        for _ in range(m[c]):
            j = np.argmin(norm+2*delta@loss)
            delta += loss[:, j]
            n[ids[j]] += 1
    require(n.sum() == N and np.array_equal(p.aggregate(n), m), "Lost a trial")
    game.feasible(n, B, k)
    return n


def columns(g):
    """Identical sufficient statistics give identical effects in this search."""
    q = np.column_stack((g.A.T, g.B.T, g.C, g.price, g.meters)).astype(np.int16)
    return np.sort(np.unique(q, axis=0, return_index=True)[1])


def distance_values(g, n, j, ids):
    """F values on removing j and inserting each candidate in ids."""
    a, b, c = g.statistics(n)
    a = a[:, None]-g.A[:, j:j+1]+g.A[:, ids]
    b = b[:, None]-g.B[:, j:j+1]+g.B[:, ids]
    c = np.maximum(c-g.C[j]+g.C[ids], 1)
    return (a*c-b*b)/(3.*c*N)


def price(v, f):
    # Before the Cauchy-Schwarz step the upper bound on sqrt(R)
    # is linear in the pair lengths. Retain this tighter bound here.
    return v.support*np.sqrt(f)/np.sqrt(v.support@f)


def selection(g, n, k, ids, current, cuts):
    """Keep every potentially improving replacement under all existing prices."""
    slack, reads = N*B-int(n@g.price), N*k-int(n@g.meters)
    pool, lengths, predictions = [], [], []
    examined = 0
    m = np.asarray(cuts)
    for j in np.flatnonzero(n):
        keep = ((g.price[ids] <= slack+g.price[j]) &
                (g.meters[ids] <= reads+g.meters[j]) & (ids != j))
        allowed = ids[keep]
        if not len(allowed):
            continue
        examined += len(allowed)
        vals = distance_values(g, n, j, allowed)
        score = vals.min(axis=0)
        if cuts:
            score = np.minimum(score, (m@np.sqrt(vals)).min(axis=0)**2)
        top = np.flatnonzero(score > current+1e-10)
        if len(top):
            pool.extend((int(j), int(allowed[i])) for i in top)
            lengths.append(np.sqrt(vals[:, top]))
            predictions.append(score[top])
    if not pool:
        return [], None, None, examined
    return pool, np.column_stack(lengths), np.concatenate(predictions), examined


def search(g, starts, k, mode):
    begin = perf_counter()
    ids = columns(g)
    d = Decisions(explicit(g.groups, g.actions[:1]).graph)
    use = mode == "joint"
    cuts = []

    def evaluate(f):
        if min(f) <= 0 or not use:
            return min(f)
        t = d.optimize(f)
        cuts.append(price(t, f))
        return t.rate

    initial = {key: evaluate(g.distance(n)[0]) for key, n in starts.items()}
    key = max(initial, key=initial.get)
    current = initial[key]
    require(current > 0., "All starting schedules are blind")
    n = starts[key].copy()
    trace = []
    status = "pass_limit"
    for step in range(PASSES):
        pool, lengths, score, examined = selection(g, n, k, ids, current, cuts[-20:])
        best = current
        choice = None
        tried = 0
        prediction = max(score) if pool else current
        while pool and tried < LIMIT:
            l = np.argmax(score)
            if score[l] <= best+1e-10:
                break
            j, i = pool[l]
            q = n.copy()
            q[j] -= 1
            q[i] += 1
            val = evaluate(g.distance(q)[0])
            tried += 1
            require(val <= score[l]+1e-8, "Swap exceeded its predicted bound")
            if val > best+1e-10:
                choice = q
                best = val
            score[l] = 0.
            if use:
                score = np.minimum(score, (cuts[-1]@lengths)**2)
            if not use or (tried >= 12 and choice is not None):
                break
        trace.append(dict(value=current, best=best, candidates=examined, eligible=len(pool),
                          evaluated=tried, prediction=prediction))
        if choice is None:
            status = "candidate_limit" if use and tried == LIMIT else "no_improvement"
            break
        n = choice
        current = best
        g.feasible(n, B, k)
    return n, dict(source=key, starts=initial, value=current, trace=trace, reason=status,
                   seconds=perf_counter()-begin)


def describe(game, n, k):
    game.feasible(n, B, k)
    require(n.sum() == N, "Horizon")
    value, pair = game.minimum(n)
    report = dict(counts=compact(n), score=str(value), pair=pair, money=int(n@game.price)/10,
                  slots=int(n@game.meters), idle=int(n[0]), pulses=int(n[game.price == 36].sum()),
                  moves=int(n[game.price == 156].sum()), simultaneous=representatives(game, n))
    if value == 0:
        return dict(**report, separated=False)
    ids = np.flatnonzero(n)
    p = explicit(game.groups, tuple(game.actions[j] for j in ids))
    np.testing.assert_allclose(p.project(n[ids]/N)[0], game.distance(n)[0], atol=1.e-13)
    robust, t = fixed(p, n[ids])
    plain, _ = fixed(p, n[ids], mode="plain")
    require(robust["k_low"] <= plain["k_high"], "Threshold ordering")
    return dict(**report, separated=True, joint=robust, plain=plain, potential=t.potential,
                mass=t.mass, max_row=max(t.risk), residual=t.max_residual)


def build(net, p, row):
    g = net.game
    k = row["k"]
    require(row["b"] == B, "Mismatched budget")
    original = solve(g, B, k)
    nominal = point(g, B, k, net.fit)
    a = row["distance"]
    require(original["reason"] == "absolute_gap" and original["lower"] <= a["upper"]
            and a["lower"] <= original["upper"], "All-action baseline")
    usual = nearest(g, expand(g, original["design"]), B, k)
    estimated = nearest(g, expand(g, nominal["design"]), B, k)
    j = row["targets"][0]["joint"]
    pool = dict(legacy=usual,
                by_distance=separate(g, p, a["certificate"]["n"], k),
                by_accuracy=separate(g, p, j["certificate"]["n"], k))
    counts, logs = {"point": estimated, "legacy": usual}, {}
    for which in ("distance", "joint"):
        counts[which], logs[which] = search(g, pool, k, which)
    plans = {m: describe(g, counts[m], k) for m in METHODS}
    require(plans["joint"]["joint"]["k_high"] >= j["k_low"], "Beats convex lower bound")
    # Original historical domains, no oracle projection in the conic solver.
    controls = []
    for key in ("point", "joint"):
        v = direct(net, counts[key], plans[key]["pair"], B)
        controls.append(dict(policy=key, test="minimum", **v))
    alt = np.flatnonzero(g.pairs[:, 0] > 0)
    pair = alt[np.argmin(g.distance(counts["joint"])[0][alt])]
    controls.append(dict(policy="joint", test="both", **direct(net, counts["joint"], pair, B)))
    for v in controls:
        require(v["lo"]-1e-12 <= v["projected"] <= v["hi"]+1e-12 and v["hi"]-v["lo"] < 2e-6,
                "Independent full-domain QCQP")
    return dict(k=k, b=B, original=original, fit=nominal, plans=plans, searches=logs,
                controls=controls)


def make_plans(case, base):
    net = network(case.inputs)
    h = net.evidence
    old = read(base/"grid"/"local"/(case.name+".json.gz"))
    require(net.cap == old["model"]["cap"] and h["lead"] == old["model"]["lead"] and
            list(net.flex) == list(map(int, old["model"]["devices"])), "Different history")
    p = local(h["d"], h["lead"], list(net.flex))
    rows = [build(net, p, row) for row in old["rows"] if row["b"] == B]
    label = " ".join(f'{r["plans"]["joint"]["joint"]["k_high"]:.2f}' for r in rows)
    return dict(rows=rows), "K "+label


def run_plans(base):
    require(read(base/"grid"/"status.json")["software"] == inputs(CORE), "Continuous source")
    with threadpool_limits(limits=1):
        run(base/"plans", FILES, lambda case: make_plans(case, base))


if __name__ == "__main__":
    a = ArgumentParser(description=__doc__)
    a.add_argument("base", type=Path)
    run_plans(a.parse_args().base)
