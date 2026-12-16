"""Post-grid resource questions. Charges refer to the whole 48-trial horizon.

Question 1 concerns the continuous row-sum guarantee. Start with CNY
384 and 48 paired readings. Find how much cash alone could match one
additional slot. Question 2 compares *any* rule with 48 slots against
a feasible 96-slot plan using the universal converse on the first side.
"""
from argparse import ArgumentParser
from dataclasses import replace
from fractions import Fraction as F
import math
from pathlib import Path

import numpy as np
from threadpoolctl import threadpool_limits

from multi.records import read, save, inputs
from multi.algebra import require
from .benchmark import CODE
from .grid import record
from .grid_check import all_inputs, compare
from .newton import accelerate
from .proof import W, verify, dual, quantile, E
from multi.solve import as_lower

FILES = CODE+["../joint/resources.py"]
BASE, LIMIT = 3840, 7488     # prices in tenths
SHARED = 48


def wide(p):
    return replace(p, price=48*p.price, meters=48*p.meters)


def frontier(panel):
    p = wide(panel)
    trials = []

    def result(c, k, tol=8e-7):
        z = accelerate(p, c, k, tol=tol)
        out = record(p, c, k, .05, z)
        trials.append(dict(cost10=c, slots=k, **out))
        return out

    baseline = result(BASE, SHARED)
    more = result(BASE, SHARED+1)
    require(more["k_high"] < baseline["k_low"], "Cannot price another reading")
    at_most = result(LIMIT, SHARED)
    left, right = BASE, LIMIT
    if at_most["k_low"] > more["k_high"]:
        left, right = LIMIT, None
    elif at_most["k_high"] < more["k_low"]:
        while right-left > 1:
            c = (right+left)//2
            z = result(c, SHARED)
            if z["k_low"] <= more["k_high"] and z["k_high"] >= more["k_low"]:
                z = result(c, SHARED, 1.e-7)
            if z["k_low"] > more["k_high"]:
                left = c
            elif z["k_high"] < more["k_low"]:
                right = c
            else:
                break
    else:
        right = -1
    return dict(lower10=left, upper10=right, runs=trials)


def pricing(panel, v):
    p = wide(panel)
    for row in v["runs"]:
        compare(row, verify(p, row["cost10"], row["slots"], .05, "joint", row["certificate"]))
    first, extra, rich = v["runs"][:3]
    low, high = v["lower10"], v["upper10"]
    require([(t["cost10"], t["slots"]) for t in (first, extra, rich)] ==
            [(BASE, SHARED), (BASE, SHARED+1), (LIMIT, SHARED)], "Resource sweep")
    require(any(t["cost10"] == low and t["slots"] == SHARED and t["k_low"] > extra["k_high"]
                for t in v["runs"]), "Unverified inferior cash-only design")
    if high is not None and high != -1:
        require(any(t["cost10"] == high and t["slots"] == SHARED and t["k_high"] < extra["k_low"]
                    for t in v["runs"]), "Unverified superior cash-only design")
    elif high is None:
        require(low == LIMIT, "Not at maximum possible spend")
    cut = first["certificate"]["dual"]
    price, slots = cut["prices"]
    up = dual(p, BASE, SHARED+1, .05, "joint", cut)
    limit = as_lower(4*quantile(.05)[0]**2/(E*up))
    require(limit <= extra["k_high"], "Support at nearby resource")
    return dict(start_low=first["k_low"], start_high=first["k_high"], cash_low=rich["k_low"],
                cash_high=rich["k_high"], extra_low=extra["k_low"], extra_high=extra["k_high"],
                price_floor=limit, cash_slope=price*10/W, slot_slope=slots/W,
                ratio=(slots/(10*price) if price else None), lower10=low, upper10=high,
                maximum_width=max(t["relative"] for t in v["runs"]))


def compare_integer(base, name, grid):
    arm = read(base/"plans"/(name+".json.gz"))["rows"][1]
    v = arm["plans"]["joint"]
    any_rule = grid["rows"][6]
    require(any_rule["b"] == 156 and any_rule["k"] == 1 and v["slots"] <= 96 and v["money"] <= 172.8,
            "Cash or slot controls")
    floor = any_rule["targets"][0]["stars"]["k_low"]
    ceiling = v["joint"]["k_high"]
    require(floor > ceiling, "Overlapping resource intervals")
    return dict(necessary48=floor, sufficient96=ceiling, paid=v["money"],
                saved_samples=math.ceil(floor)-math.ceil(ceiling))


def resource_study(base, check=False):
    before = inputs(FILES)
    target = base/"resources.json.gz"
    study = {} if not check else read(target)["data"]
    results = []
    for name, p, g in all_inputs(base/"grid"):
        if name.startswith("all") or (name.startswith("small") and name != "small-21-0"):
            continue
        if not check:
            study[name] = frontier(p)
        row = pricing(p, study[name])
        diag = compare_integer(base, name, g)
        results.append(dict(case=name, **row, **diag))
        print(name, row["lower10"], row["upper10"], round(row["extra_high"], 4), flush=True)
    require(len(results) == 17 and inputs(FILES) == before, "Coverage or software drift")
    obj = dict(software=before, rows=results, data=study)
    if not check:
        save(target, obj)
    else:
        require(read(target) == obj, "Resource records")


if __name__ == "__main__":
    cmd = ArgumentParser(description=__doc__)
    cmd.add_argument("base", type=Path)
    cmd.add_argument("--verify", action="store_true")
    args = cmd.parse_args()
    with threadpool_limits(limits=1):
        resource_study(args.base, args.verify)
