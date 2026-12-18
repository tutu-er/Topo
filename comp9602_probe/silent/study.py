"""Reproduce the two histories, eight designs, bounds and decision checks."""

from argparse import ArgumentParser
from dataclasses import asdict, replace
import csv
from hashlib import sha256
from importlib.metadata import version
import json
from math import ceil, log2
from pathlib import Path
import platform
from time import perf_counter

import numpy as np
from threadpoolctl import threadpool_limits

from .decision_check import adversarial_pair, benchmarks, check_rules
from .design import initial, mode, recover, solve
from .history import audit, data, local_centers, require, widths
from .proof import certify, enclose, rounded
from .reference import historical, nominal_gap, nuclear, refit
from .risk import energy_bounds, policy
from .single import compare

HERE = Path(__file__).resolve().parent
SEARCH = 1e-10
ALPHA = 0.1
SETTINGS = (2.5, 5, 7.5, None)
CHECK = 1e-8


def serial(x):
    if isinstance(x, np.ndarray):
        return x.tolist()
    if isinstance(x, np.generic):
        return x.item()
    raise TypeError(type(x))


def save(path, obj):
    text = json.dumps(
        obj, ensure_ascii=False, allow_nan=False, indent=2, default=serial
    )
    path.write_text(text + "\n", encoding="utf8", newline="\n")


def write_table(path, rows):
    with path.open("w", newline="", encoding="utf8") as f:
        w = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def trajectory(b, n, run, key):
    """Replay supports and certify each step, outside the timed design."""
    low, high = None, None
    for row in run.trace:
        if row["step"] == 0:
            left, right = initial(b, n)
        else:
            left = mode(b, n, row["left"])
            right = left if row["right"] == row["left"] else mode(b, n, row["right"])
        best = min((left, right), key=lambda x: x.value)
        u, v, kind = recover(left, right)
        v = np.vstack((v[:-1], np.tile(v[-1] / np.sqrt(n), (n, 1))))
        cand = replace(
            run, probe=u, decoder=v, fit=np.minimum(best.t, b), upper=best.value
        )
        require(cand.fit.max() <= 4, "Fitted point outside the inner history box")
        lo, hi, _ = enclose(b, n, cand)
        require(lo > 0 and hi - lo <= row["width"] + 2e-12, "Invalid search trace")
        require(
            kind == row["construction"] and abs(float(lo) - row["lower"]) < 1e-12,
            "Mismatch replaying the trial",
        )
        low = lo if low is None else max(lo, low)
        high = hi if high is None else min(hi, high)
        require(low <= high, "Crossed running bounds")
        yield dict(
            case=key,
            step=row["step"],
            left=row["left"],
            right=row["right"],
            kind=kind,
            lower=rounded(lo, False),
            upper=rounded(hi, True),
            lower_best=rounded(low, False),
            upper_best=rounded(high, True),
            energy_lower=rounded(16 / high**2, False, 10),
            energy_upper=rounded(16 / low**2, True, 10),
            width=row["width"],
        )


def evaluate(case, percent, ref_tolerance):
    b = widths(case, percent)
    k, n = len(b), len(case["meters"]) - len(b)
    label = f"h{case['homes']}-" + ("wide" if percent is None else str(percent))
    start = perf_counter()
    x = solve(b, n, SEARCH)
    timer = perf_counter() - start
    limit = max(0, ceil(log2(b.max() / SEARCH)))
    steps = len(x.trace) - 1
    require(steps <= limit and x.reason != "floating-point resolution", "Search failed")
    proof = certify(b, n, x)
    require(float(proof["gap_at_most"]) <= SEARCH + 1e-12, "Separation certificate")
    test = policy(b, n, x, ALPHA)
    budget = energy_bounds(b, n, x, ALPHA)
    det = energy_bounds(b, n, x, ALPHA, False)
    base = (
        np.zeros(k) if percent is not None else np.array(local_centers(case)) / 4 - 15
    )
    laws = adversarial_pair(test, x.fit, base)
    cal = None if percent is None else b
    checks = dict(
        nuclear=nuclear(b, n, ref_tolerance),
        history_upper=historical(case, cal, tol=ref_tolerance),
        history_test=historical(case, cal, x.probe, tol=ref_tolerance),
        raw_refit=refit(b, n, x.probe),
    )
    difference = max(abs(z["value"] - x.lower) for z in checks.values())
    require(difference < 5e-7, "Reference value mismatch")
    one = compare(b, n, x, ALPHA)
    one["raw_refit"] = refit(b, n, one["probe"])["value"]
    one_energy = float(one["energy"][0])
    require(
        abs(16 / one["raw_refit"] ** 2 - one_energy) < 2e-9
        and one_energy >= float(budget[0]) - 2e-9,
        "Independent one-trial check",
    )
    baseline = nominal_gap(b, n)
    reference = benchmarks(k, n)
    require(k % 2 == 0, "Closed-form comparator expects an even group")
    beta = np.sqrt(n / (k + n))
    # Same real, balanced pair for every calibration. Optimize its detector anew.
    fixed_pair = np.column_stack(
        (np.ones(k), np.tile([1.0, -1.0], k // 2) * np.sqrt(beta))
    )
    fixed_pair /= np.sqrt(k * (1 + beta))
    fixed_gap = refit(b, n, fixed_pair)["value"]
    require(
        fixed_gap <= x.upper + 1e-9 and baseline <= x.upper + 1e-9,
        "Baseline exceeds upper bound",
    )
    if percent is None:
        require(baseline < 1e-11, "Nominal overlap")
        require(
            float(budget[0]) <= reference["optimal_energy"] <= float(budget[1]),
            "Wide formula",
        )
    eq_energy = "inf" if percent is None else f"{16 / baseline**2:.6f}"
    share = float(np.sum(x.probe[:, 1:] ** 2))
    drift = np.sqrt(sum(refit(b, n, col[:, None])["value"] ** 2 for col in x.probe.T))
    row = dict(
        case=label,
        homes=case["homes"],
        percent=percent or "wide",
        gap=f"{x.lower:.9f}",
        energy=f"{16 / x.lower**2:.6f}",
        equal=eq_energy,
        fixed=f"{16 / fixed_gap**2:.6f}",
        single=f"{one_energy:.6f}",
        saved_vs_single_pct=f"{max(0, 100 * (1 - 16 / (x.lower**2 * one_energy))):.6f}",
        saving_pct=f"{round(100 * (1 - (max(baseline, fixed_gap) / x.lower) ** 2), 6) + 0.0:.6f}",
        hard=f"{36 / x.lower**2:.6f}",
        silent_pct=f"{100 * share:.6f}",
        bisections=steps,
        recovery=x.construction,
        bound=limit,
        energy_lb=budget[0],
        energy_ub=budget[1],
        distance_width=proof["gap_at_most"],
        max_check_error=f"{difference:.5g}",
    )
    detail = dict(
        b=b,
        k=k,
        n=n,
        fit=x.fit,
        decision=asdict(test),
        unit_probe=x.probe,
        unit_decoder=x.decoder,
        alpha=ALPHA,
        stop=x.reason,
        steps=steps,
        certificate=proof,
        energy=budget,
        deterministic_energy=det,
        checks=checks,
        nominal_gap=baseline,
        one_trial=one,
        fixed_pair_gap=fixed_gap,
        fixed_pair=fixed_pair,
        per_trial_refit_gap=drift,
        adversary=laws,
        analytic_wide=reference,
    )
    return row, detail, list(trajectory(b, n, x, label)), timer


def run(out, ref_tolerance=CHECK):
    out.mkdir(parents=True, exist_ok=True)
    rows, details, traces, times, history = [], {}, [], [], []
    with threadpool_limits(1):
        rules = check_rules()
        for homes in (6, 10):
            case = data(homes)
            history.append(audit(case))
            for percent in SETTINGS:
                row, detail, trace, sec = evaluate(case, percent, ref_tolerance)
                rows.append(row)
                details[row["case"]] = detail
                traces.extend(trace)
                times.append(dict(case=row["case"], solver_seconds=f"{sec:.8f}"))
                marks = [
                    f"{tag}={state['status']}"
                    for tag, state in detail["checks"].items()
                    if state.get("status", "optimal") != "optimal"
                ]
                print(
                    row["case"],
                    "energy",
                    row["energy"],
                    "halvings",
                    row["bisections"],
                    "max ref. error",
                    row["max_check_error"],
                    *marks,
                )
    write_table(out / "summary.csv", rows)
    write_table(out / "trace.csv", traces)
    write_table(out / "time.csv", times)
    save(out / "designs.json", details)
    save(out / "decision.json", rules)
    save(out / "history.json", history)
    save(
        out / "environment.json",
        dict(
            python=platform.python_version(),
            system=platform.system(),
            arch=platform.machine(),
            versions={
                k: version(k)
                for k in (
                    "numpy",
                    "scipy",
                    "cvxpy",
                    "clarabel",
                    "threadpoolctl",
                    "matplotlib",
                )
            },
            threads=1,
            search=SEARCH,
            conic=ref_tolerance,
            alpha=ALPHA,
            revision=case["revision"],
            history_seed=case["seed"],
            hours=case["hours"],
            hashes={
                p.name: sha256(p.read_bytes().replace(b"\r\n", b"\n")).hexdigest()
                for p in sorted((HERE / "data").glob("*.json"))
            },
        ),
    )


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("out", type=Path, help="output directory")
    p.add_argument(
        "--strict",
        action="store_true",
        help="also inspect tighter conic tolerances in a separate run",
    )
    args = p.parse_args()
    run(args.out, 1e-9 if args.strict else CHECK)
