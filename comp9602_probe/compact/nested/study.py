"""Regenerate the matched comparisons. No history, power-flow program or external data needed."""

import csv
import json
from pathlib import Path

import numpy as np
from numpy.testing import assert_allclose

from cases import CASES, benchmark
from checks import physical_check
from design import solve
from reference import reference

OUT = Path(__file__).parent / "results"
FOCUS = ("ten", "depth3")
TOL = 1e-7


def write(file, rows):
    OUT.mkdir(exist_ok=True)
    with (OUT / file).open("w", encoding="utf8", newline="") as stream:
        w = csv.DictWriter(stream, list(rows[0]), lineterminator="\n")
        w.writeheader()
        for r in rows:
            w.writerow({k: f"{x:.12g}" if isinstance(x, float) else x for k, x in r.items()})


def save(file, data):
    (OUT / file).write_text(
        json.dumps(data, separators=(",", ":"), allow_nan=False) + "\n",
        encoding="utf8",
        newline="\n",
    )


def witness(res, plan=True):
    record = dict(Z=res.Z.tolist(), weights=res.weights.tolist(), lower=res.lower, upper=res.upper)
    if plan:
        record["X"] = res.X.tolist()
    return record


def experiment(name, tables, snapshots):
    net = benchmark(name)
    methods = dict(full={}, solo={"solo": True}, average={"average": True})
    own, refs, values = {}, {}, {}
    for mode, kwargs in methods.items():
        r = own[mode] = solve(net, tol=TOL, **kwargs)
        assert r.converged and -1e-8 <= r.gap <= TOL
        v, error = physical_check(net, r)
        assert_allclose(v.mean() if mode == "average" else v.max(), r.upper, rtol=2e-7)
        values[mode] = v
        for h in r.history:
            tables["trace"].append(dict(case=name, mode=mode, **h))
        tables["newton"].append(
            dict(
                case=name,
                mode=mode,
                steps=r.steps,
                lower=r.lower,
                upper=r.upper,
                gap=r.gap,
                unbiased_residual=error,
                min_eig=np.linalg.eigvalsh(r.X)[0],
            )
        )
    modes = ("solo", "two", "hybrid", "average", "full")
    for mode in modes + (("dnn",) if name in FOCUS else ()):
        s = refs[mode] = reference(net, mode)
        assert -1e-7 <= s.gap < 2e-5, (name, mode, s.gap)
        if mode == "two":
            assert max(np.count_nonzero(s.pulses, axis=0)) <= 2
        if mode in own:
            z = own[mode]
            assert max(z.lower, s.lower) <= min(z.upper, s.upper) * (1 + 1e-9)
        tables["block"].append(
            dict(
                case=name,
                mode=mode,
                status=s.status,
                steps=s.iterations,
                lower=s.lower,
                upper=s.upper,
                gap=s.gap,
                cross_rel=abs(s.upper / own[mode].upper - 1) if mode in own else "",
            )
        )
    opt, avg, solo = (own[mode] for mode in ("full", "average", "solo"))
    equal = net.variances(np.eye(net.k) / net.k).max()
    two, hybrid = refs["two"], refs["hybrid"]
    assert opt.lower <= hybrid.upper * (1 + 1e-7)
    assert hybrid.lower <= two.upper * (1 + 1e-7) and two.lower <= solo.upper * (1 + 1e-7)
    assert solo.lower <= equal * (1 + 1e-7)
    mean_max, robust_mean = values["average"].max(), values["full"].mean()
    costs = dict(equal=equal, solo=solo.upper, two=two.upper, hybrid=hybrid.upper, average=mean_max)
    savings = {f"vs_{key}": 100 * (1 - opt.upper / val) for key, val in costs.items()}
    tables["summary"].append(
        dict(
            case=name,
            k=net.k,
            m=net.m,
            trees=2**net.m,
            **costs,
            full=opt.upper,
            mean_min=avg.upper,
            mean_full=robust_mean,
            **savings,
            mean_premium=100 * (robust_mean / avg.upper - 1),
            steps=opt.steps,
            gap=opt.gap,
        )
    )
    for j, g in enumerate(net.groups):
        tables["lines"].append(
            dict(
                case=name,
                line=j + 1,
                size=len(g),
                members=" ".join(str(i + 1) for i in sorted(g)),
                solo=values["solo"][j],
                average=values["average"][j],
                full=values["full"][j],
                dual_mass=opt.weights[j],
            )
        )
    if name in FOCUS:
        snapshots[name] = {
            **{mode: witness(r) for mode, r in own.items()},
            **{mode: witness(refs[mode], False) for mode in ("two", "hybrid")},
        }
        relaxed = refs["dnn"]
        snapshots[name]["dnn"] = dict(**witness(relaxed, False), shift=relaxed.shift.tolist())
        assert relaxed.lower > opt.upper
        for i, pulse in enumerate(net.inputs(opt.X)):
            tables["probes"].append(
                dict(
                    case=name,
                    meter=i + 1,
                    price=net.price[i],
                    variance=net.C[i, i] - net.C[0, 1],
                    **{f"u{j + 1}": x for j, x in enumerate(np.pad(pulse, (0, 32 - net.k)))},
                )
            )
    print(
        f"{name:7s} m={net.m:2d}   solo {solo.upper:.6f}   two {two.upper:.6f}"
        f"   hybrid {hybrid.upper:.6f}   full {opt.upper:.6f}   gap {opt.gap:.2g}",
        flush=True,
    )


def main():
    tables = {k: [] for k in ("trace", "newton", "block", "summary", "lines", "probes")}
    snapshots = {}
    for name in CASES:
        experiment(name, tables, snapshots)
    for table, rows in tables.items():
        write(table + ".csv", rows)
    save("witness.json", snapshots)


if __name__ == "__main__":
    main()
