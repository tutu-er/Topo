"""Matched-accuracy comparison of first-order cuts and two QP steps.

All include a newly solved maximin initializer. Only local 5% cases
are timed in triplicate. Secondary levels and the full-list designs
test the method once. Accuracy is independently assessed outside the
stopwatch on every distinct method, allocation and target.
"""
from argparse import ArgumentParser
from collections import Counter
from pathlib import Path
from time import perf_counter

import numpy as np
from threadpoolctl import threadpool_limits

from multi.algebra import require
from multi.records import inputs, read, save
from .design import optimize
from .grid import CORE, record
from .grid_check import all_inputs, compare
from .newton import accelerate
from .proof import verify

CODE = CORE+["../joint/grid_check.py", "../joint/newton.py", "../joint/benchmark.py"]
TOL = 2e-6
CAP = 250
METHODS = ("cuts", "physical", "newton")


def first_order(p, b, k, eps):
    t0 = perf_counter()
    first = optimize(p, b, k, eps, mode="distance", tol=1e-6)
    # Convert the original (upper-lower)/upper test to a common
    # (upper-lower)/lower target. Both start from the same design.
    v = optimize(p, b, k, eps, tol=TOL/(1+TOL), cap=CAP, initial=first)
    v["init_lp"] = first["it"]
    v["init_s"] = first["seconds"]
    v["moves"] = []
    v["calls"] = 1+sum(x[3] > 0 for x in v["trace"])
    v["seconds"] = perf_counter()-t0
    return v


def run_one(method, p, b, k, eps):
    start = perf_counter()
    if method == "cuts":
        v = first_order(p, b, k, eps)
    else:
        v = accelerate(p, b, k, eps, TOL, CAP, physical_only=method == "physical")
    return v, perf_counter()-start


def sample(p, b, k, eps, benchmark, order):
    modes = list(METHODS) if benchmark else ["newton"]
    reps = len(modes)
    logs = {m: [] for m in modes}
    representative = {}
    for j in range(reps):
        for h in range(len(modes)):
            name = modes[(order+j+h) % len(modes)]
            v, duration = run_one(name, p, b, k, eps)
            logs[name].append([duration, v["it"], v["calls"], v["rate"], v["upper"]])
            if j == 0:
                representative[name] = v
            else:
                r = representative[name]
                require(r["it"] == v["it"] and r["calls"] == v["calls"] and
                        np.allclose(v["w"], r["w"], atol=1e-10, rtol=1e-10),
                        "Repeated decision changed")
    result = {}
    for m in modes:
        v = representative[m]
        z = record(p, b, k, eps, v)
        result[m] = dict(**z, moves=v["moves"], calls=v["calls"], init_lp=v["init_lp"],
                         init_s=v["init_s"], repeats=logs[m],
                         median_seconds=float(np.median([t[0] for t in logs[m]])))
    return result


def run(base):
    start = perf_counter()
    here = base/"timing"
    here.mkdir(exist_ok=False)
    before = inputs(CODE)
    data = list(all_inputs(base/"grid"))
    warm = next(p for name, p, _ in data if name == "n6-61-0")
    for mode in METHODS:
        run_one(mode, warm, 36, 2, .05)
    names = []
    for i, (name, p, g) in enumerate(data):
        t0 = perf_counter()
        rows = []
        for h, item in enumerate(g["rows"]):
            b, k = item["b"], item["k"]
            for t in item["targets"]:
                eps = t["eps"]
                benchmark = eps == .05 and not name.startswith("all")
                v = sample(p, b, k, eps, benchmark, i+h)
                rows.append(dict(b=b, k=k, eps=eps, values=v))
        save(here/(name+".json.gz"), dict(name=name, rows=rows))
        names.append(name)
        stats = Counter(x["reason"] for r in rows for x in r["values"].values())
        print(name, dict(stats), round(perf_counter()-t0, 3), flush=True)
    require(inputs(CODE) == before, "Source drift")
    save(here/"status.json", dict(software=before, names=names, seconds=perf_counter()-start,
                                  tolerance=TOL, cap=CAP))


def audit(base):
    folder = base/"timing"
    status = read(folder/"status.json")
    require(status["software"] == inputs(CODE), "Version mismatch")
    qps, arms, ends, samples = Counter(), Counter(), Counter(), Counter()
    widths, names = [], []
    for name, p, g in all_inputs(base/"grid"):
        names.append(name)
        new = read(folder/(name+".json.gz"))
        old = [(r["b"], r["k"], t) for r in g["rows"] for t in r["targets"]]
        for r, (b, k, t) in zip(new["rows"], old, strict=True):
            e = t["eps"]
            require((r["b"], r["k"], r["eps"]) == (b, k, e), "Benchmark grid")
            glob = [t["joint"]]
            for mode, v in r["values"].items():
                compare(v, verify(p, b, k, e, "joint", v["certificate"]))
                glob.append(v)
                require(np.median([z[0] for z in v["repeats"]]) == v["median_seconds"] and
                        len(v["repeats"]) == len(r["values"]), "Invalid timing")
                hist = np.asarray(v["trace"])
                require(len(hist) == v["it"] and np.min(np.diff(hist[:, 0]), initial=0) >= 0
                        and np.max(np.diff(hist[:, 1]), initial=0) <= 0 and
                        hist[-1, :2].tolist() == v["numeric"], "Newton trace")
                samples[mode] += 1
                ends[mode+"_"+v["reason"]] += 1
                if mode == "newton":
                    widths.append(v["relative"])
                    for move in v["moves"]:
                        qps[str(move["qp"])] += 1
                        arms[move["move"]] += 1
                        arms["exceptions"] += int("failure" in move)
                        arms["frozen"] += int(move.get("frozen", False))
            require(max(u["k_low"] for u in glob) <= min(u["k_high"] for u in glob),
                    "Empty intersection of intervals")
    require(names == status["names"] and samples == dict(cuts=192, physical=192, newton=624)
            and max(widths) <= 3e-6, "Coverage or Newton width")
    return dict(ends=ends, samples=samples, widths=max(widths), qp=qps, moves=arms)


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("runs", type=Path)
    cli.add_argument("--audit", action="store_true")
    a = cli.parse_args()
    with threadpool_limits(limits=1):
        if not a.audit:
            run(a.runs)
        summary = audit(a.runs)
        print(summary)
        if not a.audit:
            save(a.runs/"timing"/"check.json", summary)
