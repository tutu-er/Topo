"""Check the hidden-line witnesses and exact integer thresholds for the full family."""
import argparse
from dataclasses import asdict
from itertools import combinations
import math

from probe.replay import physical

from .algebra import mask, menu, require, symmetric_value
from .feeders import network, universal
from .records import BUDGETS, CHANNELS, run
from .schedules import impossible_by_count, schedule61, schedule96, signature_check


def verify_plan(plan, active):
    observed = signature_check(12, plan)
    require(set(plan) <= set(menu(12, active)), "Action outside menu")
    require(len(plan) == 48 and observed["distinct"] == 4083 and
            observed["positive"] == 8333403, "Invalid schedule")
    slots = sum(len(a.read) for a in plan)
    cost = sum(a.price for a in plan)
    require((slots, cost, observed["fraction"]) in
            [(61, 1716, "25/1236"), (96, 1728, "191/6912")], "Count/upper mismatch")
    return dict(slots=slots, cost=cost/10, orders=list(map(asdict, plan)), **observed)


def explore(case):
    net = network(case.inputs)
    evidence = universal(net)
    d = len(net.reporters)
    require(len(evidence) == (4 if d == 3 else 287), "Incomplete extremal family")
    issues = [(s, v["status"]) for s, v in evidence.items() if v["status"] != "covered"]
    out = dict(d=d, active=list(net.flex), cap=net.cap, issues=issues, witnesses=evidence,
               smallest_slack=min(x["slack"] for v in evidence.values() for x in v["points"]))
    if issues or d != 12:
        return out, f"{len(evidence)} candidates, exceptions={len(issues)}"
    # Ideal access is a combinatorial benchmark, with all menus assumed
    # feasible. It is never treated as the actual actuator layout.
    all_active = list(range(d))
    out["ideal"] = [[b, k, *map(str, symmetric_value(d, b, k))] for b in BUDGETS for k in CHANNELS]
    out["ideal_plans"] = [verify_plan(f(all_active), all_active) for f in (schedule61, schedule96)]
    require(all(impossible_by_count(d, j, 1728) for j in range(61)), "Cost lower bound")
    inactive = set(range(d))-set(net.flex)
    ac = physical(case, net.h, net.u)
    require(all(p["ok"] for p in ac.checks), "Actual AC screen")
    out["ac"] = ac.checks
    if len(inactive) > 1:
        out["blind"] = [mask(s) for s in combinations(sorted(inactive), 2)]
        status = "blind"
    else:
        actual = [verify_plan(f(net.flex), net.flex) for f in (schedule61, schedule96)]
        require(len(net.bids) == 1+len(net.flex)+math.comb(len(net.flex), 2), "Missing bid")
        out["actual_plans"] = actual
        status = "sharp"
    return out, f"{len(evidence)} witnesses, min slack={out['smallest_slack']:.3f}, {status}"


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder")
    run(parser.parse_args().folder, ["full.py"], explore)
