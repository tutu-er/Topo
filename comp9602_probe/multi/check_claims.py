"""Verify original-set primal/dual witnesses and the specific quantitative claims used in print."""
from argparse import ArgumentParser
from fractions import Fraction
from pathlib import Path
from statistics import median

import numpy as np
from scipy.special import ndtr

from probe.model import build, make_case
from probe.certificates import Checker
from stress import stress_case

from .algebra import Action, G, IDLE, construct, require
from .feeders import network
from .paper import rows, get, only
from .perspective import build_pairs
from .records import read, save
from .solve import as_upper, expand


def perspective(row):
    typ, arg, resistance = row["name"].split("-")
    r = int(resistance)
    if typ == "small":
        n = network(make_case("small", int(arg), r).inputs)
        h, g, trees = n.h, n.game, n.trees
    else:
        c = stress_case(int(arg), r, typ == "linear")
        h = build(c.inputs, 4)
        trees = {0: h.trees[0], 3: h.trees[1]}
        g = construct(trees, (IDLE, Action(0, -1, (1,)), Action(2, -1, (1,)), Action(0, 2, (1,))))
    b, k, rec = row["b"], row["k"], row["full"]
    require(h.gate("broad")[0] == row["cap"], "Historical cap")
    models = build_pairs(h, trees, row["cap"], g, b)
    n = expand(g, rec["counts"])
    g.feasible(n, b, k)
    weights = list(map(Fraction, rec["mix"]))
    lam, mu = map(Fraction, rec["prices"])
    require(sum(weights) == 1 and min(*weights, lam, mu) >= 0, "Dual sign or normalization")
    ub = [lam*(b-int(c))+mu*(k-int(m)) for c, m in zip(g.price, g.meters)]
    low = []
    for item, a, v, w in zip(models, weights, rec["x"], rec["tests"], strict=True):
        chk = Checker(item)
        cut, _, _ = chk.values(v)
        ub = [x+a*Fraction(float(y)) for x, y in zip(ub, cut)]
        l, u, _ = chk.interval(n, w["x"], w["vectors"])
        require(w["lo"] == l and w["hi"] == u, "Separator certificate")
        low.append(l)
    require(min(low) == rec["lower"] and as_upper(max(ub)) == rec["upper"] and
            Fraction(min(low)) <= max(ub), "Full mixed reference certificate")
    return len(low)


def check_frontier(frontier, tables):
    from .frontier import upper_curve
    from .frontier_check import SOURCES
    from .records import inputs
    raw = read(frontier/"curve.json.gz")
    require(raw["software"] == inputs(SOURCES), "Frontier source")
    for key in ("curve", "histories"):
        require([{k: str(v) for k, v in r.items()} for r in raw[key]] == rows(tables/(key+".csv")),
                "Frontier table "+key)
    n = sum(r["candidates"] for r in raw["histories"])
    require(n == 16332 == sum(r["covered"] for r in raw["histories"]) and
            min(r["min_endpoint_slack"] for r in raw["histories"]) > 14.5, "Full history claims")
    curve = raw["curve"]
    require(len(curve) == 97 and sum(r["count_patterns"] for r in curve) == 1763, "Integer counts")
    for s, ((bound, _), z) in enumerate(zip(upper_curve(), curve, strict=True)):
        require(z["slots"] == s and Fraction(z["total"]) == bound.total == 48*Fraction(z["per_trial"]),
                "Integer upper curve")
        if s < 61:
            require(bound.total == 0, "Threshold")
        else:
            exam = raw["rows"][s]["exhaustive"]
            require(exam["positive"] == 8333403 and exam["fraction"] == z["per_trial"], "Integer witness")
    a, b, c = [Fraction(curve[k]["per_trial"]) for k in (61, 62, 96)]
    require((a, b, c) == (Fraction(25, 1236), Fraction(13, 486), Fraction(191, 6912)), "Integers")
    require([round(float(100*(v-1)), 1) for v in (b/a, c/b)] == [32.2, 3.3] and
            (curve[62]["transfer2"], curve[62]["pulse2"], curve[62]["cost"]) == (4, 27, 159.6),
            "Reading gains")
    return dict(**check_sampling(tables), upper_limits=len(curve),
                all_history_sets=n, pair_comparisons=36*8333403,
                erasure_checks=sum(z["checks"] for z in curve))


def check_sampling(tables):
    from .records import inputs
    from .reliability import SOURCES
    info, proof = [read(tables/name) for name in ("reliability.json", "reliability_check.json")]
    require(info["software"] == inputs(SOURCES) and
            proof["software"] == inputs(SOURCES+["reliability_check.py"]), "Finite-sample source")
    require([z["target"] for z in proof["all_schedules"]] == [".0452", ".0439", ".95", ".95"] and
            [z["K"] for z in proof["all_schedules"]] == [60, 60, 2319, 3118] and
            all(Fraction(z["total_lower"]) > 1 for z in proof["all_schedules"]), "Universal limits")
    require(1.00209 < proof["all_schedules"][0]["minimum"] < 1.0021 and
            info["integer"]["necessary_K95"] == 3119 and info["relaxed"]["necessary_K95"] == 2320,
            "Universal sample counts")
    sweep = rows(tables/"sampling.csv")
    primary = rows(tables/"sampling_primary.csv")
    require((len(sweep), len(primary)) == (36, 8) and len(proof["specific"]) == 11, "Sampling coverage")
    require(proof["computed_roots"] == 176 and info["checks"] == 44*8333403, "Bound coverage")
    for r in sweep+primary:
        s = int(r["slots"])
        if s not in (61, 62, 96):
            continue
        primary_plan = "case" in r
        name = ("primary-"+r["case"] if primary_plan else "sweep")+"-"+str(s)
        v = proof["specific"][name]
        upper, left, right = {61: (".027", 3393, 8345), 62: (".0268", 3351, 8249),
                              96: (".0422", 3119, 7630) if primary_plan else (".041", 3182, 7798)}[s]
        require(v["ceiling"]["target"] == upper and Fraction(v["ceiling"]["total_lower"]) > 1 and
                float(r["upper_60"]) < float(upper) and int(r["necessary_K95"]) == left and
                int(r["sufficient_K95"]) == right, "Sampling values")
        require(v["necessary"]["K"] == left-1 and Fraction(v["necessary"]["total_lower"]) > 1 and
                v["sufficient"]["K"] == right and Fraction(v["sufficient"]["maximum_upper"]) < Fraction(1, 20)
                and v["sufficient"]["pairs"] == 8333403, "Integer CDF check")
    return dict(sample_rows=len(primary)+len(sweep), sample_roots=proof["computed_roots"],
                integral_necessary=info["integer"]["necessary_K95"], verified_endpoints=11)


def verify(root, output, tables, frontier):
    p = read(root/"perspective.json.gz")["jobs"]
    count = sum(perspective(j) for j in p)
    require(count == 56 and all(j["full"]["status"] == "optimal" for j in p), "Perspective coverage")
    checks = read(tables/"summary.json")
    a = checks["all"]
    require((a["histories"], a["settings"], a["states"], a["candidates"], a["covered"],
             a["binary"], a["estimated"]) == (24, 192, 830, 255, 21, 19, 24), "Case totals")
    require(a["min_box_pu"][0] > .975 and a["max_box_pu"][2] < 1.024 and
            a["min_ac_pu"][0] >= 1.007 and a["max_ac_pu"][2] <= 1.024
            and round(a["max_ac_kva"][2], 2) == 77.23, "Voltage and power ranges")
    require(a["gap"][2] <= 2e-7 and a["orbit_gap"][2] <= 2e-7 and a["ref_diff"][2] < 1.75e-7 and
            a["dual_gap"][2] < 5.92e-9 and a["status"]["optimal_inaccurate"] == 41 and
            a["dual_status"]["optimal_inaccurate"] == 1, "Numerical statements")
    certs = rows(tables/"certificates.csv")
    require(sum(int(x["iterations"]) == 16 for x in certs) == 3 and
            max(int(x["iterations"]) for x in certs) == 16 and
            max(int(x["orbit_steps"]) for x in certs) == 11, "Iteration ranges")
    s = checks["n6"]
    require(s["actions"][::2] == [1618, 4423] and s["columns"][::2] == [17, 70]
            and s["pairs"][2] == 91 and s["rows"][2] == 19 and s["all_group_checks"] == 4592,
            "Dimensions")
    ratio = median(float(x["full_ms"])/float(x["reduced_ms"]) for x in get(certs, family="n6"))
    require(round(ratio, 1) == 40.8 and checks["small"]["speedup"][1] < 1, "Timing statement")
    for x in rows(tables/"qcqp.csv"):
        y = float(x["projected"])
        require(max(abs(float(x[p])-y) for p in ("lo", "hi")) <= 1e-10, "Quadratic check")
    vals = rows(tables/"policies.csv")
    for cash, k, expected in [(3.6, 1, .169), (3.6, 2, .295), (15.6, 1, .222)]:
        z = only(vals, family="n6", policy="robust", cash=cash, meters=k)
        require(round(float(z["value"]), 3) == expected, "Reading tradeoff")
    trials = rows(tables/"grouped.csv")
    def rate(family, K, policy, field):
        return int(only(trials, family=family, cash=3.6, meters=2, tau=4.6, K=K, policy=policy)[field])
    for fam, diff, wrong in [("small", 1007, 2), ("n6", -18, 4)]:
        for field, value in [("right", diff), ("wrong", wrong)]:
            require(rate(fam, 60, "robust", field)-rate(fam, 60, "point", field) == value, "Counts")
        for policy in ("robust", "point"):
            require(rate(fam, 1, policy, "abstain") == rate(fam, 1, policy, "replays"), "K=1")
    require(rate("n6", 60, "robust", "false_declarations") == 52 and
            rate("n6", 600, "robust", "false_declarations") == 1789, "Omission effects")
    led = get(rows(tables/"decisions.csv"), family="small", cash=3.6, meters=2, K=60, tau=4.6, policy="lead")
    require(len(led) == 8 and sum(int(z["right"]) for z in led if z["case"].endswith("-6")) == 3986
            and all(z["right"] == "0" for z in led if z["case"].endswith("-0")), "Concentration of calls")
    expected = {("n6", "robust"): (997, 6, 11997), ("n6", "point"): (1015, 2, 11983),
                ("small", "robust"): (3868, 11, 4121), ("small", "point"): (2861, 9, 5130)}
    for (fam, policy), values in expected.items():
        require(tuple(rate(fam, 60, policy, fld) for fld in ["right", "wrong", "abstain"]) == values,
                "Decision table")
    designs = rows(tables/"cases.csv")
    n6 = get(designs, family="n6")
    require(len(n6) == 16 and sum(x["binary"] == "True" for x in n6) == 11 and
            sum(x["covered"] == "True" for x in n6) == 13 and sum(int(x["active"]) >= 11 for x in n6) == 4,
            "N6 coverage")
    h = only(n6, case="n6-67-0")
    require([int(h[k]) for k in ("actions", "columns", "pairs", "rows")] == [4423, 25, 91, 8],
            "Compression example")
    for case in read(root/"local/status.json")["completed"]:
        records = read(root/"local"/(case+".json.gz"))
        for row in records["solutions"]:
            if row["b"] != 36:
                continue
            test = row["plans"]
            if case.startswith("small"):
                require(round(test["robust"]["rounded"], 4) == (.3697 if row["k"] == 1 else .5833),
                        "Rounded scores")
                if row["k"] == 2:
                    require(test["robust"]["counts"] == [[3, 24], [6, 24]] and
                            test["lead"]["counts"] == [[3, 48]], "Six-home allocation")
                else:
                    require(test["robust"]["counts"] == [[0, 21], [3, 10], [6, 11], [7, 6]],
                            "Single-slot plan")
            elif row["k"] == 2:
                require(all(test[t]["money"] == 172.8 and test[t]["reads"] == 96
                            for t in ("robust", "point")), "Actual resource use")
    for q in rows(tables/"control.csv"):
        hours = int(q["name"].split("-")[1])
        require((q["inside"] == "False") == q["name"].startswith("outside-3072"), "Control coverage")
        require(round(float(q["actual"]), 3) == (.25 if hours == 192 else .463)
                and round(float(q["projected"]), 3) == .25, "History counterexample")
    full = rows(tables/"sharp.csv")
    require(len(full) == 8 and len(set(z["case"] for z in full)) == 4, "Sharp cases")
    for z in full:
        slots = int(z["slots"])
        expected = Fraction(25, 1236) if slots == 61 else Fraction(191, 6912)
        D = float(expected)*48*G()
        accuracy = ndtr(np.sqrt(D/2))
        require(Fraction(z["fraction"]) == expected and round(100*accuracy, 1) ==
                (60.8 if slots == 61 else 62.6), "Exhaustive comparison")
    extension = check_frontier(frontier, tables) if frontier else {}
    save(output, dict(full_dual_jobs=len(p), full_minimizations=count, **extension,
                      settings=len(certs), candidates=a["candidates"], simulated_states=a["states"],
                      same_grid=True, speedup=ratio, claims="passed"))


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--tables", type=Path, default=Path(__file__).resolve().parent/"results")
    parser.add_argument("--frontier", type=Path, help="Include the integer follow-up")
    args = parser.parse_args()
    verify(args.root, args.output, args.tables, args.frontier)
