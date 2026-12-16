"""Continuous factorial study with a frozen family, price list and error targets."""
from argparse import ArgumentParser
from pathlib import Path
from time import perf_counter

import numpy as np
from scipy.special import ndtri
from threadpoolctl import threadpool_limits

from multi.algebra import family, require
from multi.feeders import network
from multi.records import BUDGETS, CHANNELS, inputs, run, save
from multi.solve import WEIGHT
from .balance import SCALE
from .design import optimize
from .face import bound
from .panel import local, full, independent_check
from .proof import verify, witness, fixed
from .reference import lifted

CORE = ["orbits.py", "frontier.py", "reliability.py", "reliability_check.py"] + [
    "../joint/"+p for p in ("__init__.py", "PROTOCOL.md", "panel.py", "balance.py",
                            "design.py", "proof.py", "face.py", "reference.py", "grid.py")]
ERRORS = (.05, .01, .10)
MODES = ("plain", "stars", "joint")


def record(p, b, k, eps, v):
    started = perf_counter()
    rec = witness(v)
    a = verify(p, b, k, eps, v["mode"], rec)
    proved = perf_counter()-started
    t = v["decision"]
    more = (dict(masses=t.mass, potential=t.potential, risk=t.risk,
                 margin=t.margin, scale=t.s) if t else {})
    return dict(**a, certificate=rec, it=v["it"], trace=v["trace"],
                reason=v["reason"], seconds=v["seconds"], audit_s=proved,
                numeric=[v["rate"], v["upper"]], **more)


def row(p, b, k, check_reference=True):
    a = optimize(p, b, k, mode="distance", tol=2e-7)
    base = record(p, b, k, .05, a)
    data = []
    for eps in ERRORS:
        r = {"eps": eps}
        for mode in MODES:
            v = optimize(p, b, k, eps, mode, 5e-5, initial=a)
            r[mode] = record(p, b, k, eps, v)
        for mode in ("plain", "joint"):
            r["old_"+mode] = fixed(p, base["certificate"]["n"], eps, mode)[0]
        r["simple"] = 4*ndtri(eps/(p.graph.H-1))**2/(SCALE*base["lower"])
        if eps == .05:
            t0 = perf_counter()
            proof, values, hist = bound(p, b, k, eps, a, v)
            r["face"] = dict(**values, certificate=proof, trace=hist, seconds=perf_counter()-t0)
            if check_reference:
                r["ref"] = lifted(p, b, k)
        data.append(r)
    return dict(b=b, k=k, distance=base, targets=data)


def table(p, reference):
    return dict(H=p.graph.H, nodes=p.graph.n, pairs=p.graph.p, offers=len(p.actions),
                cols=p.m, multiplicity=p.mult, price=p.price, meters=p.meters,
                rows=[row(p, b, k, reference) for b in BUDGETS for k in CHANNELS])


def representatives(g, n):
    """Check the single simultaneous choice against every projected pair."""
    weights = n/n.sum()
    w = g.C @ weights
    p = (6//(1+g.meters))*np.array([a.single for a in g.actions])
    center = g.bits.sum(2) @ (p*weights)/w if w else np.zeros(len(g.groups))
    require(min(center) >= -1e-12 and max(center) <= 1+1e-12, "Incompatible common trunk")
    t = 4.5-center
    mu = g.fit_scores(np.column_stack((t, [int(s != 0) for s in g.groups])))
    f, delta = g.distance(n)
    np.testing.assert_allclose(t[g.pairs[:, 0]]-t[g.pairs[:, 1]], delta, atol=1e-12)
    err = abs(mu @ weights-f)
    require(max(err) < 2e-12, "Simultaneous representatives did not attain every minimum")
    return dict(trunk=t, max_error=max(err), compared=len(f))


def experiment(case):
    net = network(case.inputs)
    h, g = net.evidence, net.game
    args = h["d"], h["lead"], list(net.flex)
    p = local(*args)
    require(list(g.groups) == family(*args[:2]), "Shortlist changed")
    independent_check(p, *args)
    t = table(p, True)
    for r in t["rows"]:
        v = r["targets"][0]["joint"]
        # A common integer denominator is not necessary for the
        # verification of F. Use independent whole-action coefficients
        # here and clear the orbit multiplicities with an LCM.
        import math
        q = math.lcm(*map(int, p.mult))
        n = np.array(v["certificate"]["n"], dtype=np.int64)
        n = (n*(q//p.mult))[p.cols]
        require(n.sum() == WEIGHT*q and (WEIGHT*q*48 < 2**63), "Coefficient range")
        u = representatives(g, n)
        v["simultaneous"] = u
    # Two unreduced controls at the same resources. Keep every rival and action.
    if case.name in ("small-21-0", "n6-61-0"):
        pp = local(*args, compressed=False)
        independent_check(pp, *args)
        t["unreduced"] = lifted(pp, 36, 2)
    widths = [target[m]["relative"] for r in t["rows"] for target in r["targets"] for m in MODES]
    return dict(model=h, **t), f'{t["H"]} candidates, {p.m} columns, width {max(widths):.3g}'


def run_grid(root):
    root = Path(root)
    root.mkdir(parents=True, exist_ok=False)
    with threadpool_limits(limits=1):
        # Common startup outside every solver timing.
        p0 = local(3, 3, [0, 1, 2])
        row(p0, 36, 2)
        run(root/"local", CORE, experiment)
        before = inputs(CORE)
        for size in (11, 12):
            start = perf_counter()
            p = full(12, range(size))
            t = table(p, False)
            save(root/f"all{size}.json.gz", dict(**t, seconds=perf_counter()-start))
            print(f"full {size} {perf_counter()-start:.2f}s", flush=True)
        require(inputs(CORE) == before, "Changed grid software")
        save(root/"status.json", dict(software=before, sizes=[11, 12]))


if __name__ == "__main__":
    arg = ArgumentParser(description=__doc__)
    arg.add_argument("out", type=Path)
    run_grid(arg.parse_args().out)
