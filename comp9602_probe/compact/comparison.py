"""Compare feasible half, prefix, unrestricted single, two and joint plans per input.

Run many.py before this file to regenerate the separate generic SOCP reference.
Rates in the CSV are percentages of the named baseline. Fees are fractions of
the effort needed by the optimal one-trial plan at the same target variance.
"""

import csv
from pathlib import Path

import numpy as np

from allocation import optimize
from many import instance, verify, write
from roles import design, direct_two, two_trials
from screen import prefixes
from single import half, single

OUT = Path(__file__).parent / "results"


def decision(fee, low, high, extra):
    """A sufficient decision, allowing a residual interval for unknown R2*."""
    if fee >= high:
        return "one"
    if extra <= fee < low:
        return "two"
    return "open"


def comparison(case, ref, trace):
    named = case.extra is not None
    if named:
        joint, info = design(case)
        for lower, upper in info["trace"]:
            trace.append((lower, upper, upper / lower - 1))
    else:
        joint, info = optimize(case)
    simple = half(case)
    prefix, _ = prefixes(case)
    one, diag = single(case)
    folded = two_trials(joint, case)
    plans = dict(half=simple, prefix=prefix, one=one, folded=folded, joint=joint)
    residual = max(verify(case, x) for x in plans.values())
    R = {label: case.risk(plan.W) for label, plan in plans.items()}
    A = {label: case.risk(plan.W, True) for label, plan in plans.items()}
    L1, U1, L, U = one.lower, R["one"], joint.lower, R["joint"]
    U2 = min(R["folded"], U1)
    # Compare bounds in the correct direction, including when the single
    # solver has not closed its gap. R* <= R2* <= R1*.
    assert L <= U * (1 + 1e-12) and L1 <= U1 * (1 + 1e-12), (L, U, L1, U1)
    assert U <= U2 * (1 + 1e-7), (ref["family"], U, U2, L)
    # Keep raw signed gaps for diagnostics. Widen by 1e-12 for comparisons
    # across numerically equal values. Only the 32-meter audit uses intervals.
    raw_gap = U / L - 1
    L = min(L, U, U2) * (1 - 1e-12)
    L1 = min(L1, U1) * (1 - 1e-12)
    assert U1 <= min(R["prefix"], R["half"]) * (1 + 1e-8)
    assert abs(float(ref["one_prefix"]) / R["prefix"] - 1) < 1e-9
    cone_lower = info["cone_lower"]
    assert abs(float(ref["cone_value"]) / cone_lower - 1) < 1e-6
    error = abs(U / float(ref["risk"]) - 1)
    assert error < 1e-6
    assert one.W.shape[1] == prefix.W.shape[1] == simple.W.shape[1] == 1
    assert folded.W.shape[1] <= 2
    low, high = 1 - U2 / L1, 1 - L / U1
    extra = max(0.0, (U2 - L) / L1)
    power = (joint.W**2).sum(axis=1)
    act = (joint.U**2).sum(axis=1)
    uses = power > 1e-10 * power.max()
    moves = act > 1e-10 * act.max()
    alpha = [max(0.0, g) for _, _, g in trace] if named else []
    fold_error = ""
    if named and info["closed"] and joint.method == "thresholds":
        # For a common set of row lengths the sign loss is quadratic in
        # the residual. Undo the common scale using the norm of all rows.
        W, V = joint.W, folded.W
        if W.shape[1] == 3:
            delta = V.sum(axis=0)[1] * np.linalg.norm(W) / np.linalg.norm(V)
            p = 1 / case.price
            B = p[info["c"] == 0].sum() + p.sum() - info["H"] - 2 * info["rho"] * info["D"]
            analytic = (U + case.g * delta**2) / (1 + B * delta**2)
            fold_error = abs(R["folded"] / analytic - 1)
            assert fold_error < 1e-8
    result = dict(
        **R,
        **{"A_" + label: x for label, x in A.items()},
        one_readers=np.count_nonzero(one.W),
        prefix_readers=np.count_nonzero(prefix.W),
        one_lower=L1,
        one_gap=diag["gap"],
        one_nodes=diag["nodes"],
        one_masks=diag["masks"],
        one_complete=diag["complete"],
        lower=L,
        gap=U / L - 1,
        raw_gap=raw_gap,
        residual=residual,
        vs_reference=error,
        cone_lower=cone_lower,
        method=joint.method,
        trials=joint.W.shape[1],
        sdp=info["sdp_status"],
        sdp_steps=info["sdp_iterations"],
        move_only=np.count_nonzero(moves & ~uses),
        read_only=np.count_nonzero(uses & ~moves),
        mixed=np.count_nonzero(moves & uses),
        iterations=len(trace) if named else ref["iterations"],
        first_1e8=next((j + 1 for j, g in enumerate(alpha) if g <= 1e-8), 0),
        cone_gap=alpha[-1] if named else "",
        rho=info["rho"] if named else "",
        sigma=info["sigma"] if named else "",
        vs_half=100 * (1 - U / R["half"]),
        vs_prefix=100 * (1 - U / R["prefix"]),
        vs_single_low=100 * (1 - U / L1),
        vs_single_high=100 * high,
        vs_prefix_partition=100 * (1 - U1 / R["prefix"]),
        premium_low=100 * (A["joint"] / min(float(ref["A_upper"]), A["joint"]) - 1),
        premium_high=100 * (A["joint"] / float(ref["A_lower"]) - 1),
        fold_formula_error=fold_error,
        third_upper=100 * max(0.0, 1 - L / U2),
        two_saving=100 * low,
        fee_two_from=100 * extra,
        fee_two_until=100 * low,
        fee_one_from=100 * high,
        **{f"fee{j}": decision(j / 100, low, high, extra) for j in (1, 2, 5)},
    )
    return result, plans, info


def records32(case, plans, info):
    """Return matrix rows in original order. Only joint has cone multipliers."""
    assert info["closed"] and plans["joint"].method == "thresholds"
    for method, plan in plans.items():
        for i, (u, w) in enumerate(zip(plan.U, plan.W)):
            row = dict(
                method=method,
                meter=i + 1,
                price=case.price[i],
                base=case.base[i],
                extra=case.extra[i],
                charge=case.price[i] * (u @ u),
                power=w @ w,
                exposure=case.extra[i] * (w @ w),
            )
            for key in ("theta", "q", "c"):
                row[key] = info[key][i] if method == "joint" else ""
            for j in range(3):
                row[f"u{j + 1}"] = u[j] if j < len(u) else 0.0
                row[f"w{j + 1}"] = w[j] if j < len(w) else 0.0
            yield row


def summary(rows):
    for family in ("list", "aligned", "shuffled"):
        subset = [r for r in rows if r["family"] == family]
        stats = {
            name: np.median([r[name] for r in subset])
            for name in (
                "vs_half",
                "vs_prefix",
                "vs_single_low",
                "vs_single_high",
                "premium_low",
                "premium_high",
                "two_saving",
                "one_nodes",
            )
        }
        fees = {
            f"fee{j}_{action}": sum(x[f"fee{j}"] == action for x in subset)
            for j in (1, 2, 5)
            for action in ("one", "two", "open")
        }
        yield dict(
            family=family,
            cases=len(subset),
            **stats,
            beyond5=sum(x["vs_single_low"] > 5 for x in subset),
            peak=max(x["vs_single_high"] for x in subset),
            max_third=max(x["third_upper"] for x in subset),
            max_one_gap=max(x["one_gap"] for x in subset),
            max_joint_gap=max(abs(x["gap"]) for x in subset),
            sdp=sum(x["sdp"] != "unused" for x in subset),
            **fees,
        )


def run():
    rows, history, focus = [], [], []
    with (OUT / "many.csv").open(encoding="utf8") as f:
        for ref in csv.DictReader(f):
            key = dict(
                k=int(ref["k"]), n=int(ref["n"]), seed=int(ref["seed"]), family=ref["family"]
            )
            case = instance(**key)
            trace = []
            data, plans, info = comparison(case, ref, trace)
            rows.append(dict(**key, **data))
            if tuple(key.values()) == (32, 8, 96020, "shuffled"):
                plans["greedy"], _ = direct_two(case, info)
                focus = list(records32(case, plans, info))
            if trace:
                history.append([item[-1] for item in trace])
    assert len(rows) == 240 and len(focus) == 192 and len(history) == 160
    curves = []
    for k in (16, 32, 64, 128):
        block = [
            x for x, r in zip(history, [r for r in rows if r["family"] != "list"]) if r["k"] == k
        ]
        assert len(block) == 40
        for j in range(max(map(len, block))):
            vals = [x[min(j, len(x) - 1)] for x in block]
            curves.append(dict(k=k, iteration=j + 1, median=np.median(vals), worst=max(vals)))
    stats = list(summary(rows))
    write(OUT / "comparison.csv", rows)
    write(OUT / "comparison_summary.csv", stats)
    write(OUT / "roles32.csv", focus)
    write(OUT / "thresholds.csv", curves)
    print(
        "240 matched inputs. One-trial gaps within tolerance:", sum(x["one_complete"] for x in rows)
    )
    for summary_row in stats:
        print(
            summary_row["family"],
            *(
                round(summary_row[s], 6)
                for s in (
                    "vs_half",
                    "vs_prefix",
                    "vs_single_low",
                    "vs_single_high",
                    "peak",
                    "max_third",
                )
            ),
        )


if __name__ == "__main__":
    run()
