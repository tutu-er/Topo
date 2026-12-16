"""Check every possible additional group on the N6 histories with sufficient access."""
from argparse import ArgumentParser
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from time import perf_counter

import numpy as np

from probe.certificates import CheckedDomain, fixed
from probe.model import boxfit, fit_tree, make_case
from .algebra import proper, require
from .feeders import ENDS, FLOOR, UNIT, network, subset
from .records import inputs, read, save

FILES = ["sweep.py", "FRONTIER.md"]


def check(tree, group, cap, model):
    """Record both endpoint fits, including unsuccessful ones. Hash all vectors."""
    trunk = tree.family.index(tuple(range(model.n)))
    extra = tree.family.index(group) if group else None
    idx = [trunk] + ([extra] if group else [])
    free = np.setdiff1d(np.arange(len(tree.lo)), idx)
    score = tree.score(tree.fit)
    require(abs(tree.check["raw_score"]-score) < 1e-7, "Full vs compressed history")
    ok = score < cap
    require(ok or score-tree.fit_gap > cap, "Unresolved membership")
    if ok:
        test = CheckedDomain(tree.domain(cap))
        test.require(fixed(tree.fit))
    witness = sha256(np.array(tree.fit, dtype="<f8").tobytes())
    slack, gaps, differences = [], [], []
    z = tree.Z
    k = len(z)
    for t in ENDS:
        x = tree.lo.copy()
        x[trunk] = t
        rhs = tree.c-tree.A[:, idx]@x[idx]
        x[free], gap = boxfit(tree.A[:, free], rhs, tree.lo[free], tree.hi[free])
        value = tree.score(x)
        predicted = ((model.Pt@z.T)*x[:k] + (model.Qt@z.T)*x[k:])@z
        res = predicted-model.gamma*predicted.mean(axis=1, keepdims=True)-model.Yt
        delta = abs(.5*np.sum(res**2)/model.sigma2+tree.penalty-value)
        require(delta < 1e-7, "Endpoint score in original coordinates")
        if value <= cap:
            require(ok, "Endpoint improved a rejected optimum")
            test.require(fixed(x))
        else:
            require(value-gap > cap, "Unresolved endpoint")
        witness.update(np.array(x, dtype="<f8").tobytes())
        slack.append(cap-value)
        gaps.append(gap)
        differences.append(delta)
    status = "covered" if min(slack) >= 0 else ("missed" if ok else "eliminated")
    return dict(status=status, margin=cap-score, slack=slack, error=max(differences),
                gap=max(tree.fit_gap, *gaps), witness_sha256=witness.hexdigest())


def sweep(job):
    name, prior, out = job
    start = perf_counter()
    _, seed, level = name.split("-")
    case = make_case("n6", int(seed), int(level))
    net = network(case.inputs)
    require(case.name == name and list(net.flex) == prior["active"] and net.cap == prior["cap"],
            "Inconsistent input")
    require(Fraction(ENDS[0]) <= Fraction(UNIT)*7/2 and Fraction(ENDS[1]) >= Fraction(UNIT)*9/2,
            "Endpoint scales")
    rows = {}
    for idx, s in enumerate(proper(12)):
        group = subset(case.inputs, s) if s else None
        tree = (fit_tree(net.h.model, case.inputs.laterals, group, FLOOR)
                if s else net.h.trees[0])
        row = check(tree, group, net.cap, net.h.model)
        if s.bit_count() <= 3:
            require(row["status"] == "covered", "Earlier gate changed")
        rows[s] = row
        if (idx+1) % 1000 == 0:
            print(name, idx+1, dict(Counter(v["status"] for v in rows.values())), flush=True)
    require(len(rows) == 4083, "Incomplete history sweep")
    totals = dict(Counter(v["status"] for v in rows.values()))
    summary = dict(case=name, active=prior["active"], cap=net.cap, counts=totals,
                   margin4=min(min(v["slack"]) for s, v in rows.items() if s.bit_count() <= 4),
                   min_gap=min(abs(v["margin"]) for v in rows.values()),
                   min_endpoint_gap=min(abs(x) for v in rows.values() for x in v["slack"]),
                   max_fit_error=max(v["gap"] for v in rows.values()),
                   max_raw_error=max(v["error"] for v in rows.values()))
    save(out/(name+".json.gz"), dict(**summary, rows=rows))
    print(name, totals, f'{perf_counter()-start:.1f}s', flush=True)
    return summary


def run(first, out, workers):
    require(1 <= workers <= 4, "Use between one and four workers")
    out.mkdir(exist_ok=False, parents=True)
    before = inputs(FILES)
    full = first/"full"
    status = read(full/"status.json")
    require(len(status["completed"]) == 24 and not status["failures"] and
            read(full/"environment.json")["software"] == inputs(["full.py"]), "Source run")
    jobs = []
    for name in status["completed"]:
        if name.startswith("n6-"):
            rec = read(full/(name+".json.gz"))
            if len(rec["active"]) >= 11:
                jobs.append((name, {"active": rec["active"], "cap": rec["cap"]}, out))
    require(len(jobs) == 4, "Expected four eligible histories")
    start = perf_counter()
    if workers == 1:
        rows = list(map(sweep, jobs))
    else:
        with ProcessPoolExecutor(max_workers=workers) as pool:
            rows = list(pool.map(sweep, jobs))
    require(inputs(FILES) == before, "Sweep inputs changed")
    save(out/"sweep.json", dict(software=before, cases=rows, seconds=perf_counter()-start,
                                workers=workers))
    require(min(r["margin4"] for r in rows) > 0, "Four-lateral witnesses not validated")


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("first", type=Path)
    ap.add_argument("out", type=Path)
    ap.add_argument("--workers", type=int, default=1)
    a = ap.parse_args()
    run(a.first, a.out, a.workers)
