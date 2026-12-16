"""Rebuild histories and replay the saved primal/dual certificates and AC paths."""
import argparse
from collections import Counter
import gzip
import json
from pathlib import Path

import probe  # Set native threading before imports.
import numpy as np
from threadpoolctl import threadpool_limits

from prepare import CONFIG as CFG, check_vendor
from probe.certificates import Checker, check_counts, master_upper
from probe.geometry import lower_formula, scale
from probe.model import actions, build, costs, make_case, make_design, roles
from probe.oracle import Witness
from probe.replay import draw_factors, physical, replay, truth_audit
from probe.run import array_digest, cases, design_specs, gate_specs, source_files, stamp, validate_design, write_json
from probe.screen import equipment, voltage_limits
from probe.solve import round_plan


def require(test, message):
    if not test:
        raise AssertionError(message)


def read(path):
    return json.loads(path.read_text(encoding="utf8"))


def lines(path):
    op = gzip.open if path.suffix == ".gz" else open
    with op(path, "rt", encoding="utf8") as f:
        for line in f:
            yield json.loads(line)


def close(a, b, atol=1e-10):
    np.testing.assert_allclose(a, b, atol=atol, rtol=0.)


def intervals(oracle, counts, row, trace):
    x = np.array(row["x"])
    v = [np.array(t) for t in row["cone_duals" if trace else "vectors"]]
    lo, hi, cut = oracle.interval(counts, x, v)
    prefix = "oracle_" if trace else ""
    require(lo == row[prefix + ("lower" if trace else "lo")] and
            hi == row[prefix + ("upper" if trace else "hi")], "Invalid separation certificate")
    return cut


def verify_trace(d, row):
    """No solver: independently recompute every bound from the stored witnesses."""
    oracle = Checker(d)
    cuts = [oracle.values(d.anchor)[0]]
    lower, upper = -np.inf, np.inf
    for k, t in enumerate(row["trace"], 1):
        require(t["k"] == k and t["lp_status"] == 0, "Unexpected LP record")
        u = master_upper(cuts, d.costs, d.budget, t["dual"])
        require(u == t["lp_upper"], "Invalid LP dual upper bound")
        counts = np.array(t["counts"])
        cuts.append(intervals(oracle, counts, t, True))
        lower = max(lower, t["oracle_lower"])
        upper = min(upper, u)
        require(lower == t["lower"] and upper == t["upper"] and upper >= lower, "Trace inconsistency")
        if k < row["iterations"]:
            require(upper-lower > CFG["absolute_tolerance"], "Did not stop at tolerance")
    require(row["iterations"] == len(row["trace"]), "Trace length")
    require(row["lower"] == lower and row["upper"] == upper, "Wrong returned interval")
    best = row["trace"][row["best_iteration"]-1]
    require(np.array_equal(best["counts"], row["robust"]["numerators"]) and best["oracle_lower"] == lower,
            "Wrong incumbent")
    ref = row["reference"]
    cut = oracle.values(np.array(ref["x"]))[0]
    upper = master_upper([cut], d.costs, d.budget, [-ref["lam"], -1.])
    require(ref["upper"] == upper and upper >= lower, "Invalid reference witness")
    close(ref["value"], ref["nu"] + d.budget*ref["lam"])
    close(row["q_fit"], d.q(d.anchor))
    validate_design(row)
    for name in ("point", "robust"):
        p = row[name]
        nums, n = np.array(p["numerators"]), np.array(p["counts"])
        check_counts(nums, d.costs, d.budget)
        check_counts(n, d.costs, d.budget)
        require(sum(n) == CFG["trials"], "Wrong number of trials")
        close(p["weights"], nums / nums.sum())
        close(p["continuous_cost"], CFG["trials"] * d.costs @ p["weights"])
        close(p["cost"], d.costs @ n)
        require(np.array_equal(round_plan(d, nums, sum(n)), n), "Rounding mismatch")
        for tag, vector in (("integer", n), ("continuous", nums)):
            wit = p[tag + "_witness"]
            intervals(oracle, vector, wit, False)
            require(wit["lo"] == p[tag + "_lo"] and wit["hi"] == p[tag + "_hi"],
                    "Reported interval does not match witness")
        close(p["loss_lo"], p["continuous_lo"] - p["integer_hi"])
        close(p["loss_hi"], p["continuous_hi"] - p["integer_lo"])
    close(row["point_fitted_value"], d.q(d.anchor) @ row["point"]["weights"], atol=1e-8)
    # Independent enumeration of budget-simplex vertices for the point policy.
    q, c, b = d.q(d.anchor), d.costs, d.budget
    values = [q[i] for i in range(len(c)) if c[i] <= b]
    for i, ci in enumerate(c):
        for j, cj in enumerate(c):
            if ci < b < cj:
                values.append(((cj-b)*q[i] + (b-ci)*q[j]) / (cj-ci))
    close(row["point_fitted_value"], max(values), atol=1e-8)


def verify_gate(case, h, g, tally):
    ids = roles(case.inputs)
    cap, ds = h.gate(g["mode"])
    close(cap, g["cap"])
    close([t.score(t.fit) for t in h.trees], g["scores"])
    require(g["compatible"] == (ds is not None), "Eligibility mismatch")
    require(g["available"] == (None not in ids), "Missing device")
    actual = truth_audit(case, h, cap)
    for k in ("label", "truth_in_set", "box_violation", "truth_score"):
        require(actual[k] == g["truth"][k], f"Truth check {g['id']}")
    if ds is None:
        require(g["status"] == "score_excluded", "Expected excluded history")
        require(any(v-gap > cap for v, gap in zip(g["scores"], g["score_gaps"])), "No proof of exclusion")
        return None
    if None in ids:
        require(g["status"] == "missing_actuator", "Expected missing device")
        return None
    vmin, vmax = voltage_limits(h)
    close(g["v_band"], (vmin, vmax))
    require(g["domain_sha"] == array_digest(a for d in ds for a in
            (d.A, d.c, d.lo, d.hi, d.radius, d.anchor)), "Different historical cone")
    menu = actions(case.inputs)
    valid = []
    for j, (u, rec) in enumerate(zip(menu, g["screen"], strict=True)):
        eq = equipment(h, u)
        close(rec["order"], u)
        close(rec["cost"], costs(menu)[j])
        ok = eq["room"] and eq["capacity"] and vmin**2 <= h.v0sq <= vmax**2
        require(len(rec["voltage"]) == 2, "Missing candidate")
        for tree in rec["voltage"]:
            require(len(tree) == h.model.n, "Skipped a terminal")
            for v in tree:
                require(v["lo"] <= v["hi"] and 0 <= v["max_gap_v2"] < 1e-6, "Voltage interval")
                ok &= v["lo"] >= vmin**2 and v["hi"] <= vmax**2
                tally["voltage_extrema"] += 2
        require(ok == rec["accepted"], "Voltage screen mismatch")
        if ok:
            valid.append(u)
    if g["status"] != "ready":
        require(not g["screen"][0]["accepted"], "Unexpectedly missing gate")
        return None
    menu = np.array(valid)
    ac = physical(case, h, menu)
    for item, saved in zip(ac.checks, g["ac"], strict=True):
        for k in ("min_pu", "max_pu", "ac_kva_pu"):
            close(item[k], saved[k])
        require(item["ok"] and saved["ok"], "AC safety check")
        tally["ac_states"] += 1
    return ds, menu, ac


def rebuild(path):
    manifest = read(path / "manifest.json")
    require(manifest["status"] == "completed" and not list(lines(path / "failures.jsonl")), "Incomplete run")
    require(manifest["vendor"] == check_vendor() and manifest["config"] == CFG, "Input provenance")
    require(manifest["sha256_lf"] == source_files(), "Experiment source changed since run")
    for row, value in zip(read(path / "toy.json"), (.25, 0.), strict=True):
        require(row["lo"]-1e-12 <= value <= row["hi"]+1e-12 and
                row["hi"]-row["lo"] <= CFG["absolute_tolerance"], "Toy bounds")
        close(row["reference"]["value"], value, atol=1e-7)
        require(max(row["pure"]) < 1e-7, "Pure-action control")
    histories = list(lines(path / "history.jsonl"))
    gates = list(lines(path / "gates.jsonl"))
    designs = iter(lines(path / "designs.jsonl.gz"))
    paths = iter(lines(path / "paths.jsonl.gz"))
    tally = Counter()
    suite = manifest["command"].split("--suite ")[1].split()[0]
    gate_iter = iter(gates)
    for key, hist in zip(cases(suite), histories, strict=True):
        case = make_case(*key)
        data, model = case.inputs, None
        require(case.name == hist["name"], "Missing history")
        require(array_digest([data.history[k] for k in sorted(data.history)]) == hist["source_sha"], "Input hash")
        cache, noise = {}, {}
        for floor, mode in gate_specs(*key[:2], suite):
            g = next(gate_iter)
            require(g["id"] == f"{case.name}-{floor}-{mode}", "Gate order")
            if floor not in cache:
                cache[floor] = build(data, floor, model=model)
                model = cache[floor].model
            h = cache[floor]
            ready = verify_gate(case, h, g, tally)
            tally[g["status"]] += 1
            if not ready:
                continue
            ds, menu, ac = ready
            ids = roles(data)
            for layout, b, samples in design_specs(key[0], floor, mode, suite):
                row, saved = next(designs), next(paths)
                require(row["id"] == saved["id"] == f"{g['id']}-{layout}-{b:g}-{samples}", "Run order")
                require(row["status"] == "completed", "Unfinished design")
                sensors = tuple(ids["ABC".index(i)] for i in layout)
                d = make_design(h.trees, ds, menu, sensors, b, samples)
                require(row["design_sha"] == array_digest([d.F, d.shift, d.costs, d.budget]), "Design hash")
                verify_trace(d, row)
                if row["analytic_exact"]:
                    pair = np.array(g["geometry"]["pair"])
                    cut = Checker(d).values(pair)[0]
                    gamma = scale(floor, samples)
                    close(cut, gamma * np.array([0., .25, .25, 1.] if layout == "B" else [0., 1., 1., 1.]))
                    close(row["analytic_lower"], lower_formula(layout, gamma, b))
                    tally["geometry"] += 1
                tally["iterations"] += row["iterations"]
                tally["designs"] += 1
                if samples not in noise:
                    noise[samples] = draw_factors(case, ids, samples)
                for name in ("robust", "point"):
                    p = row[name]
                    wit = p["integer_witness"]
                    z = Witness(np.array(wit["x"]), (), wit["lo"], wit["hi"], None, wit["status"], 0., 0.)
                    for tag, decoder in (("closest", z), ("fitted", None)):
                        result, scores = replay(h, ac, menu, ids, sensors, np.array(p["counts"]),
                                                samples, noise[samples], decoder, g["truth"]["label"])
                        close(scores, saved[f"{name}_{tag}"], atol=1e-9)
                        for field, val in result.items():
                            require(val == p[tag][field], f"Decision counts {row['id']}")
                        tally["scored_paths"] += len(scores)
        tally["histories"] += 1
        print(case.name, "verified", tally["designs"], "designs", flush=True)
    for it in (gate_iter, designs, paths):
        require(next(it, None) is None, "Extra record")
    require(tally["designs"] == manifest["counts"].get("designs", 0), "Incomplete grid")
    return dict(verified=stamp(), tally=dict(tally), command=manifest["command"])


def compare(first, other):
    """Match all cases, results and AC decision counts, excluding timing."""
    meta1, meta2 = [read(p / "manifest.json") for p in (first, other)]
    for key in ("config", "vendor", "sha256_lf", "status", "counts"):
        require(meta1[key] == meta2[key], f"Run metadata mismatch: {key}")
    for x, y in zip(lines(first/"gates.jsonl"), lines(other/"gates.jsonl"), strict=True):
        for key in ("status", "id", "truth", "scores", "screen"):
            require(x.get(key) == y.get(key), f"Gate difference {key}")
    maxerr = 0.
    total = 0
    for x, y in zip(lines(first/"designs.jsonl.gz"), lines(other/"designs.jsonl.gz"), strict=True):
        for key in ("id", "design_sha", "status", "reason", "iterations"):
            require(x[key] == y[key], f"Design difference {key}")
        for key in ("lower", "upper", "gap"):
            maxerr = max(maxerr, abs(x[key]-y[key]))
        maxerr = max(maxerr, abs(x["reference"]["value"]-y["reference"]["value"]))
        for policy in ("robust", "point"):
            for key in ("counts", "weights", "cost", "integer_lo", "integer_hi", "continuous_lo",
                        "continuous_hi", "closest", "fitted"):
                require(x[policy][key] == y[policy][key], f"Difference {x['id']} {policy} {key}")
        total += 1
    require(maxerr <= 1e-9, "Different optimization bounds")
    return dict(designs=total, max_bound_or_reference_delta=maxerr, plans_and_counts_equal=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("run", type=Path)
    ap.add_argument("--compare", type=Path)
    args = ap.parse_args()
    with threadpool_limits(limits=1):
        result = rebuild(args.run)
        if args.compare:
            result["comparison"] = compare(args.run, args.compare)
    write_json(args.run / "verification.json", result)
    print(result)


if __name__ == "__main__":
    main()
