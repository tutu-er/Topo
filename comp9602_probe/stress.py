"""Four additional histories probing when the equal allocation stops being optimal."""
import argparse
from dataclasses import replace
from pathlib import Path
from time import perf_counter

import probe
import numpy as np
from threadpoolctl import threadpool_limits

from prepare import HERE, CONFIG as CFG, digest
from probe.model import BASE, EFF, ZBASE, Case, build, make_case, make_design, physics, roles, topo
from probe.geometry import matching_witness
from probe.oracle import LinearOracle, Separator
from probe.replay import draw_factors, physical, truth_audit
from probe.run import (array_digest, design_run, plan, replay_both, source_files, stamp,
                       validate_design, write_json)
from probe.screen import screen
from verify import read, require, verify_trace


def linear_history(sim):
    """Lossless backward/forward pass. Only the historical simulator changes."""
    end = 4 * sim.f.hours
    p, q, source = sim.p[:end], sim.q[:end], sim.v0[:end]
    order, parent, incoming = physics.radial_order(sim.net)
    flows = {b: np.zeros(end, complex) for b in order}
    for i, leaf in enumerate(sim.labels):
        flows[leaf] = p[:, i] + 1j*q[:, i]
    for bus in reversed(order[1:]):
        flows[parent[bus]] += flows[bus]
    voltage2 = {order[0]: source**2}
    for b in order[1:]:
        z = complex(incoming[b]["r_ohm"], incoming[b]["x_ohm"]) / ZBASE
        voltage2[b] = voltage2[parent[b]] - 2 * (z.conjugate() * flows[b]).real
    v = np.sqrt(np.column_stack([voltage2[b] for b in sim.labels]))
    avg = physics.hourly
    return sim.meters.read(0, avg(p), avg(q), avg(v), avg(source), avg(flows[order[0]]))


def stress_case(hours, r, linear=False):
    base = make_case("small", 21, r)
    f = replace(base.simulator.f, hours=hours)
    sim = topo.Simulator(f)
    rng = np.random.default_rng([20261216, 81, 21])
    state = rng.integers(0, 2, size=hours).repeat(4)
    sim.p[:4*hours] = 1.5 / BASE
    sim.p[:4*hours, 4:] = (1 + 16*state[:, None]) / BASE
    sim.q[:4*hours] = .45 / BASE
    sim.v0[:4*hours] = 1.02
    obs = sim.history()
    if linear:
        other = linear_history(sim)
        for key in ("P", "Q", "V0sq"):
            np.testing.assert_array_equal(obs[key], other[key])
        obs = other
    data = replace(base.inputs, history=obs)
    name = "linear" if linear else "outside"
    return Case(f"{name}-{hours}-{r}", data, sim, None)


def difference_range(h, domains):
    """Enclose min and max of r1,trunk - r0,trunk, in milliohms."""
    lower, upper, error = 0., 0., 0.
    records = []
    for sign, t, dom in zip((-1, 1), h.trees, domains):
        direction = np.zeros_like(t.lo)
        direction[t.family.index(tuple(range(h.model.n)))] = sign / EFF
        lin = LinearOracle(dom)
        l, u, s = lin(direction)
        a, b, v = lin(-direction)
        lower, upper = lower + l, upper - a
        error += max(u-l, b-a)
        records.append(dict(minimum=(l, u, s), negative_maximum=(a, b, v)))
    return dict(lo_mohm=lower, hi_mohm=upper, gap=error, records=records)


def study(hours, r, linear=False):
    case = stress_case(hours, r, linear)
    h = build(case.inputs, CFG["r_min_mohm"])
    cap, ds = h.gate("broad")
    inp = case.inputs
    row = dict(case=case.name, hours=hours, r=r, scores=[t.score(t.fit) for t in h.trees],
               cap=cap, beta=h.beta, m=h.allowance("broad"), sigma2=h.model.sigma2,
               inputs_sha=array_digest([inp.history[k] for k in sorted(inp.history)]),
               prefix_sha=array_digest([inp.history[k][:192] for k in sorted(inp.history)]),
               eligible=ds is not None, designs=[])
    if ds is None:
        row["truth"] = truth_audit(case, h, cap)
        return row
    menu, logs = screen(h, ds)
    row["screen"] = logs
    if menu is None or len(menu) < 4:
        row["truth"] = truth_audit(case, h, cap)
        return row
    b, k = CFG["comparison_budget"], CFG["readings"]
    geo = matching_witness(h, ds, menu, k)
    diff = difference_range(h, ds)
    row.update(difference=diff, witness=geo)
    ids, batch = roles(inp), []
    for layout in ("B", "BC"):
        result, sols = design_run(h, ds, menu, (layout, b, k), geo)
        result.update(id=f"{case.name}-{layout}")
        validate_design(result)
        d = make_design(h.trees, ds, menu, result["sensors"], b, k)
        verify_trace(d, result)
        eq, _ = plan(d, np.array([0, 1, 1, 0]), Separator(d))
        result["equal"] = eq
        batch.append((result, sols))
    ac = physical(case, h, menu)
    row.update(ac=ac.checks, truth=truth_audit(case, h, cap))
    factors = draw_factors(case, ids, k)
    for result, sols in batch:
        result["path_scores"] = replay_both(case, h, ac, menu, result, sols, factors)
        row["designs"].append(result)
        print(row["case"], result["layout"], "trunk", round(diff["lo_mohm"], 4),
              round(diff["hi_mohm"], 4), "bounds", result["lower"], result["upper"],
              "n", result["robust"]["counts"], "equal", result["equal"]["integer_lo"],
              "truth in set:", row["truth"]["truth_in_set"])
    return row


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--compare", type=Path)
    parser.add_argument("--linear", action="store_true",
                        help="matched control with linear historical power flow and AC replay")
    args = parser.parse_args()
    args.out.parent.mkdir(exist_ok=True, parents=True)
    if args.out.exists():
        parser.error("The output file already exists")
    t0 = perf_counter()
    hashes = source_files()
    for name in ("stress.py", "HISTORY_STRESS.md", "HISTORY_CONTROL.md", "verify.py"):
        hashes[name] = digest((HERE / name).read_bytes().replace(b"\r\n", b"\n"))
    results = dict(start=stamp(), hashes=hashes, linear=args.linear, rows=[], status="partial")
    with threadpool_limits(limits=1):
        for r in (0, 6):
            for hours in (192, 3072):
                results["rows"].append(study(hours, r, args.linear))
                write_json(args.out, results)
            require(results["rows"][-2]["inputs_sha"] == results["rows"][-1]["prefix_sha"],
                    "The long series does not contain the short history")
    if args.compare:
        old = read(args.compare)
        require(hashes == old["hashes"], "Code changed")
        require(args.linear == old["linear"], "Different simulation types")
        for a, b in zip(results["rows"], old["rows"], strict=True):
            require(a["inputs_sha"] == b["inputs_sha"], "Different histories")
            for x, y in zip(a["designs"], b["designs"], strict=True):
                for key in ("lower", "upper", "iterations"):
                    require(x[key] == y[key], "Bounds changed")
                for name in ("point", "robust"):
                    require(np.array_equal(x[name]["counts"], y[name]["counts"]), "Schedule changed")
                    require(x[name]["closest"] == y[name]["closest"], "Different AC outcome")
        results["matched_previous"] = True
    results.update(wall_s=perf_counter()-t0, status="completed")
    write_json(args.out, results)


if __name__ == "__main__":
    main()
