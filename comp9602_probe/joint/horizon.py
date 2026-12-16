"""Fixed-horizon optimality, with and without optimizing decision offsets."""
from argparse import ArgumentParser
from dataclasses import asdict
from pathlib import Path
from time import perf_counter

from threadpoolctl import threadpool_limits

from multi.algebra import menu, proper, require
from multi.records import inputs, read, save
from multi.sweep import FILES
from .converse import converse
from .grid import CORE
from .sharp import upper, assignment
from .sharp_check import audit_lower, audit_upper

PROGRAM = CORE+FILES+["full.py", "../joint/converse.py", "../joint/sharp.py",
                      "../joint/sharp_check.py", "../joint/horizon.py"]


def histories(base):
    src = base/"full"
    require(inputs(["full.py"]) == read(src/"environment.json")["software"], "Full version")
    names = read(src/"status.json")
    require(len(names["completed"]) == 24 and not names["failures"], "Full exposure evidence")
    sweep = read(base/"sweep"/"sweep.json")
    require(sweep["software"] == inputs(FILES), "Historical sweep version")
    ok, blind = [], []
    for name in names["completed"]:
        if name.startswith("small"):
            continue
        row = read(src/(name+".json.gz"))
        active = row["active"]
        require(row["case"] == name and not row["issues"] and all(o["ok"] for o in row["ac"]),
                "Original physical screen or witness")
        if len(active) < 11:
            s = row["blind"][0]
            on = list(menu(12, active))
            require(row["witnesses"][str(s)]["status"] == row["witnesses"]["0"]["status"] ==
                    "covered" and all(op.code(s) == op.code(0) for op in on), "Invisible tree")
            blind.append(dict(case=name, active=active, mask=s))
            continue
        prior = read(base/"sweep"/(name+".json.gz"))
        require(prior["case"] == name and prior["active"] == active and prior["cap"] == row["cap"]
                and prior["counts"] == {"covered": 4083} and len(prior["rows"]) == 4083 and
                all(prior["rows"][str(s)]["status"] == "covered" and
                    min(prior["rows"][str(s)]["slack"]) >= 0 for s in proper(12)),
                "Full family lacks historical endpoints")
        orders = assignment(active)
        perm = sorted(active)[:11]
        perm += sorted(set(range(12))-set(perm))
        reference = assignment(range(11))
        require(all(op.up == perm[t.up] and op.read == tuple(sorted(perm[j] for j in t.read))
                    for op, t in zip(orders, reference, strict=True)), "Lateral relabeling")
        ok.append(dict(case=name, active=active, permutation=perm, margin=prior["min_endpoint_gap"],
                       orders=list(map(asdict, orders))))
    require(len(blind) == 12 and len(ok) == 4, "N6 coverage")
    return dict(covered=ok, blind=blind)


def solve():
    start = perf_counter()
    lower = converse()
    seconds = perf_counter()-start
    comparison = audit_lower(lower)
    plans = []
    for clustered in (False, True):
        orders = assignment(range(11), clustered)
        tick = perf_counter()
        choice = upper(orders, clustered)
        done = perf_counter()
        check = audit_upper(orders, choice)
        plans.append(dict(clustered=clustered, certificate=choice, independent=check,
                          seconds=done-tick, check_seconds=perf_counter()-done))
        print("clustered" if clustered else "primary", choice["minimum"], choice["final"],
              choice.get("equal", {}), flush=True)
    k1, k2 = lower["excluded_K"]+1, lower["equal"]["at"]+1
    require(plans[0]["certificate"]["equal"]["k"] == k2 and
            all(plan["certificate"]["k"] == k1 for plan in plans), "Unclosed interval")
    return dict(lower=lower, comparison=comparison, lower_seconds=seconds, schedules=plans,
                any_rule=k1, equal=k2, seconds=perf_counter()-start)


def run_horizon(base):
    before = inputs(PROGRAM)
    design = histories(base)
    proof = solve()
    require(inputs(PROGRAM) == before, "Source drift")
    save(base/"horizon.json.gz", dict(software=before, **design, **proof))


def verify_horizon(base):
    record = read(base/"horizon.json.gz")
    require(record["software"] == inputs(PROGRAM), "Horizon program version")
    for key, value in histories(base).items():
        for entry in value:
            if "orders" in entry:
                for order in entry["orders"]:
                    order["read"] = list(order["read"])
        require(record[key] == value, "Physical records changed")
    result = solve()

    def clean(d):
        if isinstance(d, dict):
            return {k: clean(v) for k, v in d.items() if not k.endswith("seconds")}
        if isinstance(d, (list, tuple)):
            return list(map(clean, d))
        if hasattr(d, "tolist"):
            return d.tolist()
        return d
    require(clean(result) == clean({k: record[k] for k in result}), "Changed proof")


if __name__ == "__main__":
    args = ArgumentParser(description=__doc__)
    args.add_argument("runs", type=Path)
    args.add_argument("--verify", action="store_true")
    a = args.parse_args()
    with threadpool_limits(limits=1):
        (verify_horizon if a.verify else run_horizon)(a.runs)
