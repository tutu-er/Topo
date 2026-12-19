"""Repository-only check of the optional AC replay against Topo's radial sweep."""

import json
import sys
from copy import deepcopy
from itertools import product
from pathlib import Path

import numpy as np

from cases import benchmark
from replay import HERE, commands, flow


def collect(name, record, base, physics):
    net = benchmark(name)
    meters = record["controls"] + [4 if name == "six" else 6]
    sim = base.simulator
    order, parent, incoming = physics.radial_order(sim.net)
    desc = {b: [] for b in order}
    for i, b in enumerate(sim.labels):
        desc[b].append(i)
    edges = []
    for b in order[:0:-1]:
        desc[parent[b]].extend(desc[b])
        e = incoming[b]
        edges.append([sorted(desc[b]), e["r_ohm"], e["x_ohm"]])
    assert record["hour"] == 12 and record["revision"].startswith("65a72617")
    assert abs(sim.net["base_kv"] ** 2 / sim.net["base_mva"] - 0.8) < 1e-14
    gain = sim.meters.base.v_gain[meters]
    np.testing.assert_allclose(gain, record["rows"][0]["gain"], rtol=0, atol=1e-15)
    case = dict(
        **record["op"], meters=meters, gain=gain.tolist(), sd=sim.meters.base.v_noise, edges=edges
    )
    for row in record["rows"]:
        h = [row["label"]] + [0] * (net.m - 1)
        for old in row["methods"].values():
            v, *_ = flow(case, net, h, np.array(old["probe"]))
            np.testing.assert_allclose(v, old["voltages"], rtol=0, atol=2e-11)
    return case


def compare(case, net, h, U, sim, physics):
    # Insert the optional segments between the original trunk and the laterals.
    model = deepcopy(sim.net)
    source = model["root_bus"]
    root = next(e["to_bus"] for e in model["branches"] if e["from_bus"] == source)
    for j, (g, x) in enumerate(zip(net.groups, h)):
        if not x:
            continue
        via = 8000 + j
        ends = {100 + case["meters"][i] // 2 for i in g}
        links = [e for e in model["branches"] if e["to_bus"] in ends]
        assert len(links) == len(ends) and len({e["from_bus"] for e in links}) == 1
        parent = links[0]["from_bus"]
        model["buses"].append(dict(bus_id=via))
        model["branches"].append(
            dict(from_bus=parent, to_bus=via, status=True, r_ohm=0.004 * x, x_ohm=0.0016 * x)
        )
        for e in links:
            e["from_bus"] = via
    assert root == 1
    p = np.tile(case["p"], (2 * net.k, 1))
    p[:, case["meters"][:-1]] += np.vstack([U.T, -U.T]) * (3 / 200)
    order, v, pcc, _ = physics.power_flow(
        model,
        sim.labels,
        p,
        np.tile(case["q"], (2 * net.k, 1)),
        np.full(2 * net.k, np.sqrt(case["v0sq"])),
        tolerance=1e-12,
    )
    selected = v[:, [order.index(sim.labels[i]) for i in case["meters"]]]
    V, low, high, peak = flow(case, net, h, U)
    error = max(
        np.max(abs(V - selected.reshape(V.shape))),
        abs(low - v.min()),
        abs(high - v.max()),
        abs(peak - abs(pcc).max()),
    )
    if error > 2e-11:
        raise ArithmeticError(error)
    return error


def main():
    parent = Path(__file__).resolve().parents[2]
    sys.path.append(str(parent))
    from cutprobe.feeder import setup
    from probe.model import physics

    samples = json.loads((parent / "quality/ac_inputs.json").read_text("utf8"))
    cases = {}
    for name, k in (("six", 2), ("ten", 4)):
        base = setup(k)[0]
        case = cases[name] = collect(name, samples[str(2 * k + 2)], base, physics)
        net = benchmark(name)
        plans = commands(name)
        errors = [
            compare(case, net, h, U, base.simulator, physics)
            for h in product((0, 1, 4), repeat=net.m)
            for U in plans.values()
        ]
        print(name, len(errors), "comparisons, maximum error", max(errors))
    text = json.dumps(cases, ensure_ascii=False, indent=2) + "\n"
    path = HERE / "operating.json"
    if "--export" in sys.argv:
        path.write_text(text, encoding="utf8", newline="\n")
    else:
        assert text == path.read_text("utf8")


if __name__ == "__main__":
    main()
