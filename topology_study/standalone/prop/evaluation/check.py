"""The check of a finished row (run.py): it must carry these settings, and its numbers must follow from its own record.
An empty list means that it passed. Nothing is solved and the simulator is not run."""
from __future__ import annotations

from .. import config
from ..identification.model import BOUND_PU
from ..identification.sets import canonical, laminar
from ..probing.day_end import choose
from ..probing.orders import cap_kw
from ..resources.cases import case_of
from .accuracy import accuracy
from .certificates import count, eligible
from .economics import economics, power_kw


def problems(row):
    """What is wrong with a row, in words."""
    return of_tree(row)+of_solver(row)+(of_day(row) if "day" in row else [])


def of_tree(row):
    """The settings, and the final tree against its evaluation."""
    bad = [f"setting {d}" for d in config.differences(row.get("settings", {}))]
    if row.get("units") != dict(bound_pu=BOUND_PU):
        bad.append("another unit of r and x")
    case, tree = case_of(row["case"], 24*row["days"]), canonical(row["tree"])
    if not laminar(tree):
        bad.append("the tree's lines cross")
    if row["accuracy"] != accuracy(tree, case):
        bad.append("accuracy")
    tested = [tuple(t["line"]) for t in row["certificates"]]
    if sorted(tested) != sorted(eligible(tree, case.n)):
        bad.append("the certificates are not those of the tree's junction lines")
    if any(t["certified"] != (min(t["node_gap"], t["move_gap"]) >= config.M) for t in row["certificates"]):
        bad.append("a certificate against its gaps")
    if row["certificate_count"] != count(row["certificates"], case):
        bad.append("certificate count")
    return bad


def of_solver(row):
    """Every solver summary of the row: its counts add up, and no stopped solve is without a word on its gap."""
    bad = []
    for where, s in (("the search", (row.get("search") or {}).get("solver")), ("the start", (row.get("start") or {}).get("solver")),
                     ("the day", (row.get("day") or {}).get("solver")), ("the day end", (row.get("end") or {}).get("solver")),
                     ("the certificates", row.get("certificate_solver"))):
        for name in ("search_tree", "search_node", "test_node") if s else ():
            x = s[name]
            if lack := {"solves", "proved", "stopped", "status", "gaps_h", "unknown", "open_by_margin"}-set(x):
                bad.append(f"the solver check of {where}, {name}: {', '.join(sorted(lack))} missing")
                continue
            gaps = x["gaps_h"]                      # status "2" is Gurobi's OPTIMAL: such a solve is proved, never stopped
            if (x["proved"]+x["stopped"] != x["solves"] or len(gaps) != x["stopped"] or sum(x["status"].values()) != x["stopped"]
                    or x["unknown"] != sum(g is None for g in gaps) or "2" in x["status"]
                    or x["open_by_margin"] != sum(g is not None and g >= config.M for g in gaps)):
                bad.append(f"the solver check of {where}, {name}")
    return bad


def of_day(row):
    """DUAL's choice, and the 24 hours against their limits."""
    bad, end, day, n = [], row["end"], row["day"], case_of(row["case"], 24*row["days"]).n
    path = choose(end["H_new"], end["H_leader"])
    if (end["path"] != path or canonical(end["runs"][path]["tree"]) != canonical(row["tree"])
            or end["H"] != end["runs"][path]["H"]):
        bad.append("the tree is not DUAL's choice")
    if row["economics"] != economics(day):
        bad.append("economics")
    if day["cap_kw"] != cap_kw(n):
        bad.append(f"cap {day['cap_kw']} kW, {cap_kw(n)} expected")
    if [h["hour"] for h in day["hours"]] != list(range(24)):
        bad.append("not the hours 0 to 23")
    for h in day["hours"]:
        d = h["delivery"]
        if power_kw(h) > day["cap_kw"]+config.AT_CAP_KW:          # the solver keeps the cap within 1e-6 pu = 2e-4 kW
            bad.append(f"hour {h['hour']}: {power_kw(h)} kW, over the cap")
        if d["settled"] > h["cost"]*(1+1e-9)+config.COST_TOL or d["kwh_delivered"] > d["kwh_accepted"]*(1+1e-9)+1e-9:
            bad.append(f"hour {h['hour']}: more settled or delivered than accepted")
        if d["outside"]:
            bad.append(f"hour {h['hour']}: a device outside its limits")
        if d.get("over_import"):                    # quarter-hours in which an order made a microgrid import above its contract
            bad.append(f"hour {h['hour']}: {d['over_import']} imports above the contract")
        if "target" in h and h["cost"] > h["target"]+config.COST_TOL:
            bad.append(f"hour {h['hour']}: {h['cost']} CNY, over its target {h['target']}")
    return bad
