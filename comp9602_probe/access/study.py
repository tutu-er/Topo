"""Short run and independent recheck for the general-access course study."""
from argparse import ArgumentParser
from importlib.metadata import version
import json
from pathlib import Path
import platform
import sys
from time import perf_counter

import numpy as np
from scipy.special import ndtr
from threadpoolctl import threadpool_limits

from prepare import HERE, check_vendor
from probe.model import make_case, to_json
from multi.algebra import require
from multi.feeders import network
from multi.records import inputs, read, save
from multi.reference import rebuild
from multi.solve import WEIGHT
from joint.course import FILES, CASES, SETTINGS
from joint.proof import E, Q, fixed
from joint.reproduce import science
from .problem import design, aliases, check_expansion
from .bounds import verify
from .examples import factors, original_sets, schedule, six, visible_checks
from .lp import solve

EXTRA = FILES+["experiment.py", "../joint/policy.py"]+["../access/"+file for file in
               ("__init__.py", "SCOPE.md", "lp.py", "bounds.py", "problem.py", "examples.py", "study.py")]
CAPS = (1, 2, 4, 8, 16)


def as_data(data):
    return json.loads(json.dumps(data, default=to_json, allow_nan=False))


def audit(task, game, r, mid):
    """Expand to every label, rival and individual action, then recheck."""
    proof, g = r["proof"], task.panel.graph
    bounds = verify(task, proof, midpoint=mid)
    require(bounds == r["bounds"] and bounds["gap"] <= 3.e-6, "Unverified gap")
    require(r["rounds"] == len(r["trace"]) <= 70 and r["reason"] == "nominal gap", "LP limit")
    n = np.asarray(proof["plan"]["counts"])
    a = task.margins(proof["plan"]["margins"])/Q
    p = task.panel
    w = p.expand(n/WEIGHT)
    f = np.einsum("ij,j->i", game.A, w)
    c = game.C@w
    if c > 0:
        f -= (game.B@w)**2/c
    d = np.sqrt(float(E)*bounds["upper"]*f/3)
    v = len(game.pairs)
    risks = np.bincount(game.pairs.T.ravel(), weights=ndtr(-a), minlength=g.H)
    require(min(d-a[:v]-a[v:]) > -1.e-9 and max(risks) <= .05+1.e-12, "Expanded risks")
    if mid:
        require(np.array_equal(a[:v], a[v:]), "Midpoint mismatch")
    used = sum(x*len(set(ac.read) & set(task.limited)) for ac, x in zip(p.actions, w))
    cny, slots = float(game.price@w/10), float(game.meters@w)
    require(abs(w.sum()-1.) < 1.e-10 and max(task.resources@n) <= 0, "Plan feasibility")
    return dict(**bounds, rounds=r["rounds"], retries=len(r["retries"]), actions=len(w),
                cols=p.m, pairs=v, edges=g.p, cost=cny, slots=slots*48, limited=48*used,
                transfer=sum(x for x, act in zip(w, p.actions) if act.down >= 0), rows=risks)


def run(path, baseline, check):
    t0 = perf_counter()
    files = inputs(EXTRA)
    prev = read(baseline/"calculations.json.gz")
    require(prev["files"] == inputs(FILES), "Baseline version mismatch")
    saved = read(path/"records.json.gz") if check else None
    if not check:
        path.mkdir(exist_ok=False, parents=True)
    data, rows, blocked, plans, qcqp = {}, [], [], [], []
    limits, small = factors(), six()
    for ncase, key in enumerate(CASES):
        case = make_case(*key)
        net = network(case.inputs)
        rebuild(net.game)
        h = net.evidence
        require(as_data(h) == prev["data"][ncase]["history"], "History drift")
        args = (h["d"], h["lead"], list(net.flex))
        cases = [(b, k, (), None) for b, k in SETTINGS]
        if ncase == 1:
            coverage = visible_checks(net)
            outside = [j for j in range(h["d"]) if j not in net.flex and not (h["lead"] >> j & 1)]
            require(outside[:2] == [4, 5], "N6 rare reporters")
            for count in (1, 2):
                lim = tuple(outside[:count])
                task = design(*args, limited=lim, cap=0)
                blind = aliases(task.groups, task.panel.actions)
                require(blind == [[h["lead"]]+[h["lead"] ^ (1 << j) for j in lim]], "Access class")
                blocked.append(dict(limited=lim, blind=blind, actions=len(task.panel.actions)))
                cases.extend((80, 1, lim, cap) for cap in CAPS)
        for b, k, lim, cap in cases:
            task = design(*args, b=b, k=k, limited=lim, cap=cap)
            require(tuple(net.trees) == task.groups and task.panel.actions == net.game.actions,
                    "The orbit table must preserve the screened family and actions")
            game = check_expansion(task)
            row = dict(feeder=case.name, b=b/10, k=k, limited=lim, cap=cap)
            for mid in (False, True):
                tag = "mid" if mid else "joint"
                name = f"{case.name}-{b}-{k}-{len(lim)}-{cap}-{tag}"
                item = saved["data"][name] if check else solve(task, midpoint=mid)
                data[name] = item
                row[tag] = audit(task, game, item, mid)
                if cap is not None:
                    coeff = limits["single" if len(lim) == 1 else "double_mid" if mid else "double"]
                    require(row[tag]["upper"]*cap/48+1.e-7 >= coeff, "Violated access floor")
                else:
                    ref = prev["data"][ncase]["runs"][SETTINGS.index((b, k))]
                    prior = ref["plain"] if mid else ref["methods"]["newton"]
                    require(prior["k_low"] <= row[tag]["upper"] and prior["k_high"] >= row[tag]["lower"],
                            "Old and new certified intervals disagree")
                    if mid:
                        row["mid_retuned"] = fixed(task.panel, item["proof"]["plan"]["counts"])[0]
                        row["dist_retuned"] = fixed(task.panel, ref["distance"]["certificate"]["n"])[0]
                    if ncase == 0 and b == 80:
                        v = small["midpoint"]["mid"] if mid else small["joint"]["k"]
                        require(v["k_low"] <= row[tag]["upper"] and v["k_high"] >= row[tag]["lower"],
                                "Scalar reference")
            require(row["joint"]["lower"] < row["mid"]["upper"], "Nested programs")
            if cap is not None and cap == len(lim):
                plans.append(schedule(args, lim, row["joint"]["lower"]))
                qcqp.extend(original_sets(net, lim, plans[-1]))
            rows.append(row)
            print(case.name, b/10, k, lim, cap, *(round(row[z]["upper"], 5) for z in ("mid", "joint")),
                  flush=True)
    require(len(data) == 28 and len(rows) == 14 and len(plans) == 2, "Study coverage")
    require(inputs(EXTRA) == files, "Source changes during study")
    require(len(qcqp) == 6, "Full-history comparisons")
    record = as_data(dict(files=files, data=data, visibility=coverage, original_sets=qcqp))
    runs = [r for x in rows for r in (x["mid"], x["joint"])]
    summary = as_data(dict(rows=rows, plans=plans, blocked=blocked, six=small, limits=limits,
                           statuses=[w["status"] for w in qcqp], width=max(w["hi"]-w["lo"] for w in qcqp),
                           checks=coverage["checks"], hidden=len(coverage["additional"]), slack=coverage["slack"],
                           solves=len(data), gap=max(z["gap"] for z in runs), retries=sum(z["retries"] for z in runs)))
    if check:
        require(record == saved and read(path/"summary.json") == summary, "Changed experiments")
    else:
        save(path/"records.json.gz", record)
        save(path/"summary.json", summary)
        packages = [line.split("==")[0] for line in (HERE/"requirements.txt").read_text().splitlines() if line]
        env = dict(python=sys.version, os=platform.platform(), packages={p:version(p) for p in packages},
                   runtime_s=perf_counter()-t0, threads=1, lock=check_vendor()["commit"],
                   retried=[k for k, v in data.items() if v["retries"]], unresolved=[])
        save(path/"environment.json", env)
    print("All 28 plans checked.", summary["gap"], "Retries", summary["retries"])


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("directory", type=Path)
    ap.add_argument("--baseline", required=True, type=Path)
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--compare", type=Path)
    args = ap.parse_args()
    with threadpool_limits(limits=1):
        run(args.directory, args.baseline, args.check)
        if args.compare:
            for name in ("records.json.gz", "summary.json"):
                require(science(read(args.directory/name)) == science(read(args.compare/name)), f"Mismatch in {name}")
            print("All calculations identical after removing elapsed times.")
