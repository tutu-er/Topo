"""Post-run checks. Reconstruct histories, rational bounds and all AC decisions."""
import argparse
from fractions import Fraction
from itertools import combinations, product
import json
from pathlib import Path
from time import perf_counter

import numpy as np

from probe.certificates import Checker, CheckedDomain, fixed
from probe.domain import Design
from probe.model import (CFG, EFF, basis, canonical, covariance, is_line,
                         make_case, to_json, vector)
from probe.replay import physical

from .algebra import G, IDLE, Action, construct, mask, menu, require, symmetric_value
from .feeders import UNIT, network, subset
from .orbits import reduce_design
from .perspective import stress_digest
from .records import BUDGETS, CHANNELS, POLICIES, REPLAYS, inputs, read, save
from .replay import factors, truth
from .schedules import nearest, signature_check
from .solve import EPS, WEIGHT, as_lower, as_upper, expand, upper


def close(x, y, tol=1e-10):
    require(abs(x-y) <= tol, f"Disagreement {x} vs {y}")


def stage(folder, files):
    stat = read(folder/"status.json")
    env = read(folder/"environment.json")
    require(env["software"] == inputs(files) and not stat["failures"], "Stale environment")
    expected = [f"{fam}-{s}-{r}" for fam, rr in [("small", (0, 6)), ("n6", (0, 4))]
                for s in CFG[fam+"_seeds"] for r in rr]
    require(stat["completed"] == expected and len(expected) == 24, "Incomplete study")
    return expected


def checked_trace(g, z, b, k, reduced=False):
    low, high = Fraction(-1), Fraction(1000)
    require(z["reason"] == "absolute_gap" and len(z["trace"]) == z["iterations"], "Incomplete LP")
    for it, t in enumerate(z["trace"], 1):
        x = expand(g, t["design"])
        g.feasible(x, b, k)
        require(t["it"] == it and x.sum() == WEIGHT, "Sequence or grid error")
        if reduced:
            v, p = g.lower(x)[:2]
            u = g.upper(b, k, t["witness"])
        else:
            v, p = g.minimum(x)
            u = upper(g, b, k, t["witness"])
            require(as_lower(v) == t["candidate"] and as_upper(u) == t["lp_upper"], "Invalid step")
        low, high = max(low, v), min(high, u)
        require(p == t["worst"] and v <= u and low <= high, "Invalid pair or bound")
        require(t["lower"] == as_lower(low) and t["upper"] == as_upper(high)
                and t["gap"] == as_upper(high-low), "Running interval mismatch")
        require((high-low <= Fraction(str(EPS))) == (it == len(z["trace"])), "Stop at first gap")
    best = expand(g, z["design"])
    g.feasible(best, b, k)
    require(low == (g.lower(best)[0] if reduced else g.minimum(best)[0])
            and high == (g.upper(b, k, z["witness"]) if reduced else upper(g, b, k, z["witness"])),
            "Final witnesses")
    require((z["lower"], z["upper"], z["gap"]) ==
            (as_lower(low), as_upper(high), as_upper(high-low)), "Incorrect final gap")
    return len(z["trace"])


def raw_history(h, s, rec, cap):
    """Uncompressed weighted residuals from the original time rows at both endpoints."""
    n = h.model.n
    group = subset(h.inputs, s)
    fs = canonical((*basis(n), *h.inputs.laterals, *((group,) if s else ())))
    trunk = fs.index(tuple(range(n)))
    added = fs.index(group) if s else None
    m = len(fs)
    Z = np.array([vector(n, f) for f in fs])
    model = h.model
    weight = Z-model.gamma*Z.mean(axis=1, keepdims=True)
    p, q = model.Pt@Z.T, model.Qt@Z.T
    penalty = h.beta*sum(is_line(f, n) for f in fs)
    close(rec["penalty"], penalty)
    require(rec["status"] == "covered" and rec["trunk"] == trunk and rec["extra"] == added
            and len(rec["points"]) == 2, "Missing endpoint or wrong order")
    err = 0.
    for i, pt in enumerate([*rec["points"], dict(x=rec["fit"], score=rec["score"])]):
        x = np.array(pt["x"])
        R, X = x[:m], x[m:]
        require(R.min() >= 0 and X.min() >= 0 and R.max() <= EFF*60 and X.max() <= EFF*30,
                "Box mismatch")
        if s:
            require(UNIT <= R[added] <= EFF*16 and X[added] <= EFF*8, "Added line box")
        if i < 2:
            a = Fraction(float(R[trunk]))/Fraction(float(UNIT))
            require((a <= Fraction(7, 2) if i == 0 else a >= Fraction(9, 2))
                    and (not s or R[added] == UNIT), "Invalid floor or span")
        residual = (p*R+q*X)@weight-model.Yt
        val = penalty+.5*(residual*residual).sum()/model.sigma2
        err = max(err, abs(float(val)-pt["score"]))
        require(val < cap and err < 1e-7, "Raw history discrepancy")
    return err


def verify_full(net, f):
    d = len(net.reporters)
    req = {0} | {mask(g) for m in (2, 3) if m < d for g in combinations(range(d), m)}
    require(f["d"] == d and list(net.flex) == f["active"] and f["cap"] == net.cap and not f["issues"]
            and set(map(int, f["witnesses"])) == req, "Wrong extremal family")
    err = max(raw_history(net.h, int(s), rec, f["cap"]) for s, rec in f["witnesses"].items())
    if d == 12:
        require(f["ideal"] == [[b, k, *map(str, symmetric_value(d, b, k))]
                               for b, k in product(BUDGETS, CHANNELS)], "Ideal values")
        missing = sorted(set(range(d))-set(net.flex))
        if len(missing) > 1:
            require(f["blind"] == [mask(p) for p in combinations(missing, 2)] and
                    "actual_plans" not in f, "False claim of availability")
        else:
            require(len(f["actual_plans"]) == 2 and "blind" not in f, "Missing designs")
        for source, avail in [("ideal_plans", range(d)), ("actual_plans", net.flex)]:
            if source not in f:
                continue
            for j, row in enumerate(f[source]):
                orders = [Action(a["up"], a["down"], tuple(a["read"])) for a in row["orders"]]
                require(set(orders) <= set(menu(d, avail)) and len(orders) == 48
                        and sum(x.price for x in orders) == (1716, 1728)[j]
                        and sum(len(x.read) for x in orders) == (61, 96)[j], "Integer plan")
                test = signature_check(d, orders)
                require(test["positive"] == 8333403 == row["positive"] and
                        test["distinct"] == 4083 == row["distinct"] and
                        test["fraction"] == row["fraction"] == ("25/1236", "191/6912")[j], "Sharpness")
    return err


def check_qcqp(net, rec, n):
    """Apply the independent integer checker with raw path response coefficients."""
    g = net.game
    pair = rec["pair"]
    ids = np.flatnonzero(n)
    trees = [net.trees[g.groups[i]] for i in g.pairs[pair]]
    dom = tuple(t.domain(net.cap) for t in trees)
    F = np.zeros((len(ids), 2, sum(len(t.lo) for t in dom)))
    for j, i in enumerate(ids):
        a = g.actions[i]
        if a == IDLE:
            continue
        cols = [net.reporters[q] for q in a.read]
        u = net.u[net.control(a)]
        left, right = (t.response(u)[cols] for t in trees)
        raw = np.column_stack((left, -right))
        L = np.linalg.cholesky(covariance(cols, 60))
        F[j, :len(cols)] = np.linalg.solve(L, raw)/np.sqrt(G())
    m = Design(dom, F, np.zeros((len(ids), 2)), g.price[ids], 36)
    low, high, _ = Checker(m).interval(n[ids], rec["x"], rec["vectors"])
    require(low == rec["lo"] and high == rec["hi"], "Full QCQP witness")
    x = g.distance(n)[0][pair]
    close(x, rec["projected"])
    require(low-1e-10 <= x <= high+1e-10 and high-low < 2e-7, "Projection mismatch")


def raw_detector(net, n, K):
    """Directly synthesize feasible closest vectors and normals in physical units."""
    g = net.game
    usage = np.repeat(np.arange(len(n)), n)
    a, b, c = g.statistics(n)
    shifts = -b/max(1, c)
    ties = a*max(1, c) == b*b
    weights = np.zeros((len(g.pairs), 48, 1+len(net.reporters)))
    bias = np.zeros(len(g.pairs))
    check = np.zeros(len(g.pairs))
    # Rows of L and U are the means generated by two complete historical
    # vectors, without bit masks or a reduced trunk-only voltage model.
    rows = net.evidence["trees"]
    for i in np.flatnonzero(n):
        act = g.actions[i]
        if not act.read:
            continue
        idx = np.flatnonzero(usage == i)
        cols = [net.reporters[q] for q in act.read]
        u = net.u[net.control(act)]
        result = []
        for s, tree in net.trees.items():
            pts = np.array([p["x"] for p in rows[s]["points"]])
            result.append(pts@tree.response(u)[cols].T)
        L, U = np.array(result).transpose(1, 0, 2)
        # The outward ULP in the stored endpoints changes a mean by <1e-15.
        center, half = (L+U)/2, (U-L)/2
        i0, i1 = g.pairs.T
        x = center[i0]+shifts[:, None]*half[i0]
        y = center[i1]-shifts[:, None]*half[i1]
        inv = np.linalg.solve(covariance(cols, K), (x-y).T).T
        inv[ties] = 0
        bias += len(idx)*(.5*inv*(x+y)).sum(axis=1)
        check += len(idx)*(.5*inv*(x-y)).sum(axis=1)
        weights[:, idx, 0] = inv.sum(1)[:, None]
        for j, m in enumerate(act.read):
            weights[:, idx, m+1] = -inv[:, j, None]
    np.testing.assert_allclose(check, 48*G(K)*g.distance(n)[0], rtol=1e-10, atol=1e-10)
    return usage, weights, bias, check, int(sum(ties))


def check_replay(case, net, row):
    g = net.game
    actual = truth(case, net)
    require(all(v == row["truth"][k] for k, v in actual.items() if k != "target"), "Coverage")
    ac = physical(case, net.h, net.u)
    np.testing.assert_allclose(ac.voltages, row["voltages"], atol=1e-13, rtol=0)
    require(all(x["ok"] for x in ac.checks) and ac.checks == row["ac"], "AC limits")
    cols = [0]+[i+1 for i in net.reporters]
    volts = ac.voltages[:, cols]**2
    count = 0
    for j, K in enumerate((60, 1, 600)):
        samples, seed = factors(case, net.reporters, K)
        require(seed == row["seeds"][j], "Replay stream")
        for b, k in REPLAYS:
            rec = next(x for x in row["solutions"] if (x["b"], x["k"]) == (b, k))
            for policy in POLICIES:
                n = expand(g, rec["plans"][policy]["counts"])
                use, normal, bias, D, ties = raw_detector(net, n, K)
                idx = [net.control(g.actions[i]) for i in use]
                observed = (samples[1]*volts[idx]-samples[0]*volts[0]).reshape(1000, -1)
                score = observed@normal.reshape(len(bias), -1).T-bias
                i, l = g.pairs.T
                for tau in (4.6, 0.):
                    z = next(x for x in row["replay"] if
                             (x["b"], x["k"], x["policy"], x["samples"], x["tau"]) ==
                             (b, k, policy, K, tau))
                    dec = [int((np.all(score[:, i == m] > tau, axis=1) &
                                np.all(score[:, l == m] < -tau, axis=1)).sum())
                           for m in range(len(g.groups))]
                    require(z["n"] == 1000 and z["declarations"] == dec and
                            z["abstain"] == 1000-sum(dec) and z["zero_pairs"] == ties, "Decision mismatch")
                    close(min(D), z["distance"], 1e-9)
                    if actual["in_family"]:
                        right = dec[g.groups.index(actual["mask"])]
                        require(z["right"] == right and z["wrong"] == sum(dec)-right, "Scoring")
                    else:
                        require(z["right"] is None and z["wrong"] is None, "Invalid classification")
                    count += 1
    require(count == len(row["replay"]) == 72, "Incomplete replay")
    return count


def audit_case(case, row, bench, full):
    net = network(case.inputs)
    g, data = net.game, row["model"]
    require(row["case"] == full["case"] == bench["case"] == case.name, "Crossed cases")
    require(net.cap == data["cap"] and list(map(int, data["trees"])) == list(g.groups) and
            json.loads(json.dumps(net.evidence["screen"], default=to_json)) == data["screen"], "Screen or candidates")
    raw = verify_full(net, full)
    for s, t in net.trees.items():
        v = data["trees"][str(s)]
        raw = max(raw, raw_history(net.h, s, v, net.cap))
        dom = CheckedDomain(t.domain(net.cap))
        dom.require(fixed(v["fit"]))
        for p in v["points"]:
            dom.require(fixed(p["x"]))
    table = reduce_design(data["d"], data["lead"], net.flex)
    table.verify(g)
    binary = construct(g.groups[:2], g.actions)
    require(len(row["solutions"]) == len(bench["results"]) == 8 and
            len(row["checks"]) == 5, "Grid size")
    counts = np.zeros(3, int)
    for (b, k), sol, sec in zip(product(BUDGETS, CHANNELS), row["solutions"], bench["results"]):
        require((b, k) == (sol["b"], sol["k"]) == (sec["b"], sec["k"]), "Grid order")
        counts += [checked_trace(g, sol["robust"], b, k), checked_trace(binary, sol["lead"], b, k),
                   checked_trace(table, sec["exchange"], b, k, True)]
        ref = sec["conic"]
        x = expand(table, ref["design"])
        table.feasible(x, b, k)
        lo, hi = table.lower(x)[0], table.upper(b, k, ref["witness"])
        require(ref["lower"] == as_lower(lo) and ref["upper"] == as_upper(hi)
                and ref["gap"] == as_upper(hi-lo), "Conic certificates")
        methods = [ref, sec["exchange"], sol["robust"]]
        require(max(v["lower"] for v in methods) <= min(v["upper"] for v in methods), "Empty interval")
        require(abs(sol["reference"]["value"]-sol["robust"]["lower"]) < 5e-7, "SOCP mismatch")
        for policy in POLICIES:
            plan = sol["plans"][policy]
            x = expand(g, plan["design"])
            n = expand(g, plan["counts"])
            g.feasible(x, b, k)
            g.feasible(n, b, k)
            v, p = g.minimum(x)
            z, q = g.minimum(n)
            require(float(v) == plan["value"] <= sol["robust"]["upper"] and
                    str(z) == plan["exact"] and float(z) == plan["rounded"] and
                    (p, q) == (plan["worst"], plan["pair"]), "Robust evaluation")
            require(np.array_equal(nearest(g, x, b, k), n) and n.sum() == 48 and
                    n@g.price/10 == plan["money"] and n@g.meters == plan["reads"], "Discretization")
            if policy != "balanced":
                require(plan["design"] == sol[policy]["design"], "Wrong policy")
            if policy == "point":
                close(min(g.fit_scores(net.fit)@(x/x.sum())), sol[policy]["nominal"])
                close(sol[policy]["nominal"], sol[policy]["upper"], 1e-6)
            if (b, k) == (36, 2):
                for r in row["checks"]:
                    if r["policy"] == policy:
                        check_qcqp(net, r, n)
    return dict(case=case.name, traces=counts, raw_error=raw, decisions=check_replay(case, net, row))


def audit(root, out):
    start = perf_counter()
    names = stage(root/"local", ["experiment.py", "replay.py"])
    require(names == stage(root/"full", ["full.py"]), "Different full grid")
    b = read(root/"benchmark"/"status.json")
    require(b["software"] == inputs(["orbits.py", "benchmark.py", "FOLLOWUP.md"]) and
            b["completed"] == names and b["trials"] == 3, "Benchmark records")
    p = read(root/"perspective.json.gz")
    require(p["software"] == inputs(["perspective.py", "FOLLOWUP.md"]) and
            p["stress_sha256"] == stress_digest() and len(p["jobs"]) == 16, "General cone files")
    for job in p["jobs"]:
        f = job["full"]
        require(f["lower"] <= f["upper"] and f["gap"] < 1e-7, "Perspective certificate")
        if "3072" in job["name"]:
            require(f["lower"] > .46 and job["projection"]["upper"] < .251 and
                    job["truth"]["truth_in_set"] == job["name"].startswith("linear"), "Stress outcome")
        else:
            require(f["lower"]-1e-7 <= job["projection"]["lower"] <= f["upper"]+1e-7, "Reference")
    results = []
    for name in names:
        kind, seed, r = name.split("-")
        x = [read(root/f/(name+".json.gz")) for f in ("local", "benchmark", "full")]
        res = audit_case(make_case(kind, int(seed), int(r)), *x)
        results.append(res)
        print(name, res["traces"], res["decisions"], flush=True)
    save(out, dict(software=inputs(["audit.py"]), cases=results, seconds=perf_counter()-start,
                   full_cases=len(names), raw_max=max(x["raw_error"] for x in results),
                   traces=sum(x["traces"] for x in results), decisions=sum(x["decisions"] for x in results)))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("root", type=Path)
    ap.add_argument("out", type=Path)
    args = ap.parse_args()
    audit(args.root, args.out)
