"""Audit physical plans against the previous release and regenerate raw-path decisions."""
from argparse import ArgumentParser
from collections import Counter
import csv
import json
from pathlib import Path
from time import perf_counter

import numpy as np
from threadpoolctl import threadpool_limits

from prepare import HERE
from multi.algebra import G, proper, require
from multi.audit import (checked_trace, check_qcqp, close, raw_detector, raw_history, stage,
                         verify_full)
from multi.feeders import network
from multi.records import cases, inputs, read, save
from multi.reliability_check import raw
from multi.replay import truth, wins
from multi.schedules import nearest
from multi.solve import expand
from probe.model import to_json
from probe.replay import physical
from .balance import SCALE
from .focus import FILES as FOCUS, PATHS
from .packing import B, FILES, METHODS, describe
from .replay import REPLAY, AC_N, noise
from .sharp import LOG, LEVEL, assignment


def saved_plans():
    with (HERE/"multi/results/plans.csv").open(encoding="utf8") as f:
        return {(r["case"], int(r["meters"]), r["policy"]): r for r in csv.DictReader(f)
                if float(r["cash"]) == 3.6 and r["policy"] in ("robust", "point")}


def verify_plans(case, g, rows, old, stats):
    require([r["k"] for r in rows] == [1, 2], "Schedule coverage")
    for item in rows:
        k = item["k"]
        checked_trace(g, item["original"], B, k)
        for pol in METHODS:
            plan = item["plans"][pol]
            n = expand(g, plan["counts"])
            z = describe(g, n, k)
            for j in ("score", "money", "slots", "idle", "pulses", "moves", "pair", "separated"):
                require(plan[j] == z[j], "Schedule discrepancy")
            if pol in ("legacy", "point"):
                x = item["original" if pol == "legacy" else "fit"]
                a = expand(g, x["design"])
                prior = old[case.name, k, "robust" if pol == "legacy" else "point"]
                require(np.array_equal(n, nearest(g, a, B, k)) and prior["exact"] == plan["score"]
                        and float(prior["paid"]) == plan["money"]
                        and int(prior["used"]) == plan["slots"], "Reproduction of previous schedules")
                stats["baseline_controls"] += 1
            if plan["separated"]:
                for t in ("joint", "plain"):
                    require(plan[t] == z[t], "Fixed precision bound")
                np.testing.assert_allclose(z["potential"], plan["potential"], rtol=1e-12, atol=1e-13)
                stats["fixed_bounds"] += 2
            else:
                stats["blind"] += 1
            stats["plans"] += 1
        for mode in ("distance", "joint"):
            trial = item["searches"][mode]
            require(trial["reason"] == "no_improvement", "Unfinished search")
            v = max(trial["starts"].values())
            for h in trial["trace"]:
                close(v, h["value"])
                require(h["best"] >= v, "Worse exchange")
                v = h["best"]
            close(trial["value"], v)
            stats["finished_searches"] += 1


def results(labels, value, tau, actual, rec):
    y = value > tau
    require(np.all(y.sum(axis=1) <= 1), "Ambiguous decision")
    counts = y.sum(0)
    observed = np.where(np.any(y, axis=1), -1, 0)
    if actual in labels:
        observed[y[:, labels.index(actual)]] = 1
    require(rec["declarations"] == [[int(i), int(counts[i])] for i in np.flatnonzero(counts)]
            and np.array_equal(rec["outcomes"], observed) and rec["correct"] == sum(observed == 1)
            and rec["abstain"] == sum(observed == 0) and rec["wrong"] == sum(observed == -1),
            "Raw path decisions disagree")


def full_scores(net, volts, samples, k):
    """Directly reconstruct unscaled directional tests from the pulse codes."""
    orders = assignment(net.flex)
    ids = [net.bids.index((a.up, -1)) for a in orders]
    delta = samples[1]*volts[ids]-samples[0]*volts[0]
    data = np.column_stack([delta[:, j, 0]-delta[:, j, h+1]
                            for j, a in enumerate(orders) for h in a.read])/.00015
    codes, dual, shares, c, diag = raw(orders)
    w = dual-2*shares[:, None]/c
    labels = proper(12)
    score = G(k)*(2*(data@w.T)-diag/c)/3
    bias = np.array([float(LOG[0 if s == 0 else 3 if s.bit_count() > 2 else
                               1 if sum(line) == 1 else 2]) for s, line in zip(labels, codes)])
    return labels, score, bias*k/LEVEL


def physical_check(case, net, rows, evidence, stats):
    g = net.game
    ac = physical(case, net.h, net.u)
    label = truth(case, net)
    np.testing.assert_allclose(ac.voltages, evidence["voltages"], atol=1e-13, rtol=0)
    require(evidence["ac"] == ac.checks and all(z["ok"] for z in ac.checks) and
            all(label[key] == evidence["truth"][key] for key in label if key != "target"),
            "AC simulator and target")
    volts = ac.voltages[:, [0]+[i+1 for i in net.reporters]]**2
    tests = {(z["k"], z["slots"], z["method"], z["adjusted"], z["guard"]): z
             for z in evidence["trials"]}
    total = len(tests)
    large = len(net.reporters) == 12 and len(net.flex) >= 11
    for j, prec in enumerate([60, 600]+([3136, 5176] if large else [])):
        pressure, seed = noise(case, net.reporters, prec)
        require(seed == evidence["seeds"][j], "Random stream")
        if large:
            labels, raw_score, bias = full_scores(net, volts, pressure, prec)
            for offset in (False, True):
                score = raw_score+bias if offset else raw_score
                # Explicitly compute the best alternative to every declared class.
                first = np.argmax(score, axis=1)
                competitor = score.copy()
                competitor[np.arange(AC_N), first] = -np.inf
                margins = np.full_like(score, -np.inf)
                margins[np.arange(AC_N), first] = score.max(1)-competitor.max(1)
                for tau in (0., 4.6):
                    results(labels, margins, tau, label["mask"], tests.pop((prec, 2, "full", offset, tau)))
        if prec > 600:
            continue
        a, b = g.pairs.T
        for z in rows:
            for name in METHODS:
                v = z["plans"][name]
                n = expand(g, v["counts"])
                used, normal, mid, _, ties = raw_detector(net, n, prec)
                require(v["separated"] == (ties == 0), "Inconsistent zero distance")
                pos = [net.control(g.actions[i]) for i in used]
                data = (pressure[1]*volts[pos]-pressure[0]*volts[0]).reshape(AC_N, -1)
                base = data@normal.reshape(len(mid), -1).T-mid
                for offset in ([False, True] if ties == 0 else [False]):
                    score = base.copy()
                    if offset:
                        bias = np.asarray(v["potential"])*SCALE*prec
                        score += bias[a]-bias[b]
                    margins = wins(score, g.pairs, len(g.groups))
                    for tau in (0., 4.6):
                        key = (prec, z["k"], name, offset, tau)
                        results(g.groups, margins, tau, label["mask"], tests.pop(key))
    require(total == len(evidence["trials"]) and not tests, "Incomplete paired replay")
    stats["ac_settings"] += total
    stats["ac_paths_shared"] += len(evidence["seeds"])*AC_N
    for y in evidence["ideal"]:
        require(len(y["labels"]) == len(g.groups) and max(z["union"] for z in y["labels"]) <= .05,
                "Shifted design guarantee")
        stats["gaussian_rows"] += len(y["labels"])


def audit(base):
    start = perf_counter()
    a = stage(base/"plans", FILES)
    require(stage(base/"replay", REPLAY) == a and stage(base/"full", ["full.py"]) == a, "Inputs")
    stats = Counter()
    worst = 0.
    rawdiff = 0.
    old = saved_plans()
    for case, path in cases(base/"plans"):
        net = network(case.inputs)
        rows = read(path)["rows"]
        verify_plans(case, net.game, rows, old, stats)
        for item in rows:
            for v in item["controls"]:
                check_qcqp(net, v, expand(net.game, item["plans"][v["policy"]]["counts"]))
                worst = max(worst, v["hi"]-v["lo"])
                stats["qcqp"] += 1
        e = read(base/"grid/local"/path.name)["model"]
        require(json.loads(json.dumps(net.evidence, default=to_json)) == e, "Historical screen")
        for s, rec in e["trees"].items():
            rawdiff = max(rawdiff, raw_history(net.h, int(s), rec, net.cap))
            stats["history"] += 1
        rawdiff = max(rawdiff, verify_full(net, read(base/"full"/path.name)))
        physical_check(case, net, rows, read(base/"replay"/path.name), stats)
        print(case.name, stats["qcqp"], stats["ac_settings"], flush=True)
    extra = read(base/"focus.json")
    require(extra["software"] == inputs(FOCUS) and len(extra["rows"]) == 8, "AC extension")
    for z in extra["rows"]:
        n, p, s, both = z["paired"]
        require(n+p+s+both == PATHS == z["n"] and p+both == z["plain"]
                and s+both == z["shifted"], "Additional AC paths")
        stats["more_paths_shared"] += PATHS
    require(stats["plans"] == 192 and stats["qcqp"] == 144 and stats["baseline_controls"] == 96,
            "Plan coverage")
    return dict(counts=stats, seconds=perf_counter()-start, qcqp_width=worst, raw_error=rawdiff)


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("base", type=Path)
    p.add_argument("out", type=Path)
    args = p.parse_args()
    with threadpool_limits(limits=1):
        answer = audit(args.base)
        print(answer)
        save(args.out, answer)
