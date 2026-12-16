"""Additional AC replication at the two sharp precision levels.

The original 1,000-path results are retained, including all failures.
Use a disjoint random stream on all four eligible histories. Freeze the
two plans/decisions first and share each noise tensor between decisions.
"""
from argparse import ArgumentParser
from math import sqrt
from pathlib import Path
from time import perf_counter

import numpy as np
from threadpoolctl import threadpool_limits

from probe.model import make_case, PS
from probe.replay import physical
from multi.algebra import require
from multi.feeders import network
from multi.records import inputs, read, save
from multi.replay import truth, measurements
from .replay import REPLAY, full_rule

FILES = REPLAY+["../joint/focus.py"]
PATHS = 20000


def wilson(hits, n):
    """Two-sided nominal 95% interval conditional on this one simulator."""
    z = 1.959963984540054
    p = hits/n
    m = (p+z*z/(2*n))/(1+z*z/n)
    d = z*sqrt((p*(1-p)+z*z/(4*n))/n)/(1+z*z/n)
    return max(0., m-d), min(1., m+d)


def run_one(case, net, rule, act, ac, k):
    f = case.simulator.f
    seed = [20261216, 960205, f.n, f.seed, round(1000*f.r_shared), k]
    rng = np.random.default_rng(seed)
    m = case.simulator.meters.base
    gain = np.r_[m.v0_gain, m.v_gain[net.reporters]]
    pos = rule.labels.index(act)
    # k Gaussian noisy magnitudes averaged in squared units.
    sigma = PS.sigma_v
    require(sigma == m.v_noise, "AC meter model")
    z = np.zeros(4, np.int64)
    acc = 0
    for j in range(0, PATHS, 500):
        n = min(500, PATHS-j)
        shape = (2, n, 48, len(gain))
        noise = (1+gain+sigma/sqrt(k)*rng.standard_normal(shape))**2
        noise += sigma*sigma/k*rng.chisquare(k-1, size=shape)
        y = measurements(net, ac, rule.usage, noise)
        raw = rule.score(y, k)
        # Directly compare the true score to every competing score.
        difference = raw-raw[:, pos, None]
        difference[:, pos] = -np.inf
        acc += int((np.max(difference, 1) == 0).sum())
        plain = np.max(difference, 1) < 0
        difference += k*(rule.offsets-rule.offsets[pos])
        acc += int((np.max(difference, 1) == 0).sum())
        shifted = np.max(difference, 1) < 0
        z += np.bincount(2*shifted.astype(int)+plain, minlength=4)
    require(z.sum() == PATHS and acc == 0, "Ties or path count")
    p = int(z[1]+z[3])
    s = int(z[2]+z[3])
    return dict(case=case.name, seed=seed, group=act, k=k, paired=z, n=PATHS, plain=p, shifted=s,
                interval_plain=wilson(p, PATHS), interval_shifted=wilson(s, PATHS))


def focus(base):
    start = perf_counter()
    results = read(base/"horizon.json.gz")
    before = inputs(FILES)
    rows = []
    for row in results["covered"]:
        name = row["case"]
        family, s, r = name.split("-")
        case = make_case(family, int(s), int(r))
        net = network(case.inputs)
        rule = full_rule(net)[0]
        act = truth(case, net)["mask"]
        ac = physical(case, net.h, net.u)
        require(all(q["ok"] for q in ac.checks) and list(net.flex) == row["active"],
                "AC or schedule inputs")
        for k in (results["any_rule"], results["equal"]):
            z = run_one(case, net, rule, act, ac, k)
            print(name, k, z["plain"], z["shifted"], flush=True)
            rows.append(z)
    require(len(rows) == 8 and before == inputs(FILES), "AC source or coverage")
    save(base/"focus.json", dict(rows=rows, seconds=perf_counter()-start, software=before))


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("base", type=Path)
    with threadpool_limits(limits=1):
        focus(ap.parse_args().base)
