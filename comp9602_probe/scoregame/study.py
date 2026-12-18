"""Reproduce three examples, verify binary witnesses, and export the paper tables."""

import argparse
import csv
from fractions import Fraction as Q
from hashlib import sha256
from importlib.metadata import version
import json
from pathlib import Path
import platform
from time import perf_counter

import numpy as np
from threadpoolctl import threadpool_limits

from cutprobe.range_check import raw_score
from .controls import comparisons
from .design import Answer, full, prefix, probes
from .proof import Game, certify, endpoints, game, qarray, require
from .reference import boxes, single


HERE = Path(__file__).parent
NAMES = ("homes6", "homes10", "stress")
GAP = Q(1, 10**7)
MAX_ERROR = 1e-6
TOL = 1e-8


def inputs(topo=False):
    """The compact bundle includes frozen values, no simulator dependency."""
    with (HERE / "inputs.csv").open(encoding="utf8") as f:
        rows = list(csv.DictReader(f))
    if topo:
        from cutprobe.range_study import feeders

        sources = feeders()
    for name in NAMES:
        rs = [r for r in rows if r["case"] == name]
        c = np.array([float(r["cost"]) for r in rs])
        if name != "stress":
            kw = np.array([float(r["noon_kw"]) for r in rs])
            np.testing.assert_array_equal(c, (kw.max() / kw) ** 2)
            if topo:
                np.testing.assert_array_equal(kw, sources[name]["kw"])
                np.testing.assert_array_equal(c, sources[name]["prices"])
        else:
            np.testing.assert_array_equal(c, [1, 1, 5, 6])
        yield name, c


def write_csv(path, rows):
    with path.open("w", encoding="utf8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def save(path, value):
    path.write_text(
        json.dumps(value, indent=2, allow_nan=False) + "\n",
        encoding="utf8",
        newline="\n",
    )


def pack(rec):
    # Decimals from JSON round trip to the exact input floats. Recheck both
    # bounds after loading, including their full rational numerators.
    state = {
        k: v.tolist() if isinstance(v, np.ndarray) else v
        for k, v in vars(rec.plan).items()
    }
    return dict(plan=state, interval=[str(rec.lower), str(rec.upper)])


def items(data):
    return {
        **{f"k{k}": v for k, v in enumerate(data.ranks, 1)},
        "joint": data.joint,
        "ends": data.ends,
    }


def unpack(c, rows):
    def check(key, rule, low=None):
        src = rows[key]
        plan = Answer(
            **{
                k: np.array(v) if isinstance(v, list) else v
                for k, v in src["plan"].items()
            }
        )
        result = certify(c, plan, rule, low)
        require(
            [str(result.lower), str(result.upper)] == src["interval"],
            f"Changed {key} certificate",
        )
        return result

    ranks = [check(f"k{k}", k) for k in range(1, len(c) + 1)]
    low = np.array([v.lower for v in ranks])
    high = np.min([prefix(v.charge) for v in ranks], axis=0)
    return Game(
        qarray(c),
        ranks,
        low,
        high,
        check("joint", high, low),
        check("ends", endpoints(high), endpoints(low)),
    )


def experiment(name, c):
    trace = []

    def record(label, step, lower, upper):
        trace.append(
            dict(
                case=name,
                rule=label,
                step=step,
                lower=lower,
                upper=upper,
                gap=upper / lower - 1,
            )
        )

    start = perf_counter()
    data = game(c, tol=TOL, trace=record)
    times = dict(search_and_proof=perf_counter() - start)
    ref = {**boxes(c), "single": single(c)}
    for key, value in ref.items():
        times[key] = value.pop("seconds")
    cert = {key: pack(v) for key, v in items(data).items()}
    return dict(cert=cert, reference=ref), trace, times


def tables(records, topo=False):
    results, scores, measurements = [], [], []
    for name, c in inputs(topo):
        case = records[name]
        m = len(c)
        data = unpack(c, case["cert"])
        for label, z in items(data).items():
            ans = z.plan
            require(
                ans.status == "tolerance" and z.gap <= GAP,
                f"Uncertified {name} {label}",
            )
            u = probes(ans.gram * float(z.scale))
            vals = raw_score(u, 1.0)
            np.testing.assert_allclose(
                c * (u * u).sum(axis=0), z.charge.astype(float), atol=2e-12, rtol=0
            )
            require(
                len(vals) == (2**m - 1) * (2**m - 2) // 2 and abs(min(vals) - 1) < 1e-9,
                "Inconsistent direct gain fit",
            )
            if label == "joint":
                for j, col in enumerate(u.T):
                    for row, value in enumerate(col):
                        measurements.append(
                            dict(
                                case=name,
                                row=row + 1,
                                player=j + 1,
                                signal=float(value),
                            )
                        )
                np.testing.assert_allclose(
                    u.T @ u, full(ans.gram) * float(z.scale), atol=2e-12, rtol=0
                )
            ref = case["reference"][label]
            err = abs(float(z.upper) / ref["value"] - 1)
            require(
                ref["status"] == "optimal" and err <= MAX_ERROR,
                f"Inconsistent box reference {label}",
            )
            results.append(
                dict(
                    case=name,
                    rule=label,
                    m=m,
                    comparisons=len(vals),
                    steps=ans.steps,
                    lower=float(z.lower),
                    upper=float(z.upper),
                    gap=float(z.gap),
                    box=ref["value"],
                    error=err,
                    raw_min=float(min(vals)),
                    box_steps=ref["steps"],
                )
            )
        ref = case["reference"]["single"]
        require(
            ref["status"] == "optimal"
            and abs(float(data.joint.upper) / ref["value"] - 1) < MAX_ERROR,
            f"Single SDP mismatch for {name}",
        )
        compar = comparisons(data)
        require(compar["formula"]["lo"] <= Q(3 * (m - 1), 2 * m - 1), "Two-price bound")
        if name == "stress":
            require(
                data.ends.upper < data.joint.lower
                and compar["ends"]["low"][1] > data.joint.upper,
                "Counterexample not strict",
            )
        for method, info in compar.items():
            for k, (lo, hi) in enumerate(
                zip(info["low"], info["high"], strict=True), 1
            ):
                scores.append(
                    dict(
                        case=name,
                        method=method,
                        k=k,
                        prefix_low=float(lo),
                        prefix_high=float(hi),
                        worst_low=float(info["lo"]),
                        worst_high=float(info["hi"]),
                        distinguished=float(info["x"]) if "x" in info else "",
                    )
                )
    return dict(summary=results, performance=scores, signals=measurements)


def compute(out, topo):
    records, path, times = {}, [], {}
    for name, c in inputs(topo):
        rec, rows, seconds = experiment(name, c)
        records[name] = rec
        path.extend(rows)
        times[name] = seconds
    out.mkdir(parents=True, exist_ok=True)
    save(out / "witnesses.json", records)
    write_csv(out / "trace.csv", path)
    for title, rows in tables(records).items():
        write_csv(out / f"{title}.csv", rows)
    apps = ["numpy", "scipy", "cvxpy", "clarabel", "matplotlib", "threadpoolctl"]
    save(
        out / "environment.json",
        dict(
            python=platform.python_version(),
            packages={k: version(k) for k in apps},
            iterations=dict(tolerance=TOL, limit=50000),
            seed=21,
            blas_threads=1,
            topo_checked=topo,
            wall_seconds=times,
            hash_lf={
                f.name: sha256(f.read_bytes().replace(b"\r\n", b"\n")).hexdigest()
                for f in [
                    HERE / "inputs.csv",
                    *sorted(HERE.glob("*.py")),
                    HERE.parent / "cutprobe" / "range_check.py",
                ]
            },
        ),
    )


def verify_tables(out, topo=False):
    records = json.loads((out / "witnesses.json").read_text(encoding="utf8"))
    rows = tables(records, topo)
    for key, expected in rows.items():
        with (out / f"{key}.csv").open(encoding="utf8") as f:
            actual = list(csv.DictReader(f))
        require(len(actual) == len(expected), "Changed row count")
        for a, b in zip(actual, expected, strict=True):
            for col, v in b.items():
                if isinstance(v, float):
                    require(abs(float(a[col]) - v) < 1e-11, f"Changed {col}")
                else:
                    require(a[col] == str(v), f"Changed {col}")
    return records, rows


def verify(out, topo=False):
    records, rows = verify_tables(out, topo)
    with (out / "trace.csv").open(encoding="utf8") as f:
        path = list(csv.DictReader(f))
    for item in rows["summary"]:
        name, label = item["case"], item["rule"]
        t = [r for r in path if (r["case"], r["rule"]) == (name, label)]
        require(
            [int(r["step"]) for r in t] == list(range(1, item["steps"] + 1)),
            "Incomplete trace",
        )
        lo, hi = -np.inf, np.inf
        for r in t:
            a, b = float(r["lower"]), float(r["upper"])
            require(
                0 < a
                and lo <= a <= b * (1 + 1e-12)
                and b <= hi
                and abs(float(r["gap"]) - (b / a - 1)) < 1e-12,
                "Trace mismatch",
            )
            lo, hi = a, b
        plan = records[name]["cert"][label]["plan"]
        require(
            lo == plan["lower"] and hi == plan["upper"] and hi / lo <= 1 + TOL,
            "Wrong stopping rule",
        )
        if label == "joint":
            print(
                f"{name}: [{item['lower']:.11g}, {item['upper']:.11g}], "
                f"{item['steps']} steps"
            )
    results = rows["summary"]
    print(
        "Certified runs:",
        len(results),
        "Maximum rational gap:",
        max(z["gap"] for z in results),
        "Maximum box difference:",
        max(z["error"] for z in results),
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument(
        "--verify", action="store_true", help="Read existing output only"
    )
    parser.add_argument(
        "--topo", action="store_true", help="Also rebuild pinned inputs"
    )
    args = parser.parse_args()
    with threadpool_limits(limits=1):
        if not args.verify:
            compute(args.out, args.topo)
        verify(args.out, args.topo and args.verify)


if __name__ == "__main__":
    main()
