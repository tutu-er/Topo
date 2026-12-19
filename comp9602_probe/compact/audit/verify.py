"""Independent full Gram SDP. Run python -m audit.verify in the project folder."""

import csv
from itertools import permutations
from pathlib import Path

import cvxpy as cp
import numpy as np

from checks import check
from examples import capped, case
from robust import design, sorted_bound

OUT = Path(__file__).resolve().parent


def reference(sd, price, n, mode):
    """Minimize the variance directly. No sorting, projections or rank conditions."""
    k = len(sd)
    G = cp.Variable((2 * k, 2 * k), symmetric=True)
    X, Z, R = G[:k, :k], G[k:, :k], G[k:, k:]
    constraints = [G >> 0, cp.diag(X) @ price == 1, cp.diag(Z) == 0, cp.sum(Z) == 1]
    labels = [sd] if mode == "known" else sorted(set(permutations(sd)))
    C = [np.diag(np.asarray(order) ** 2) + 1 / n for order in labels]
    if mode == "capped":
        constraints.append(cp.trace(np.mean(C, axis=0) @ R) <= 2)
    if mode == "mean":
        C = [np.mean(C, axis=0)]
    t = cp.Variable()
    constraints.extend(cp.trace(A @ R) <= t for A in C)
    model = cp.Problem(cp.Minimize(t), constraints)
    model.solve(solver="CLARABEL", tol_gap_abs=2e-9, tol_gap_rel=2e-9, tol_feas=2e-9)
    residual = max(np.max(c.violation()) for c in constraints)
    result = model.value, model.status, model.solver_stats.num_iters, residual
    model.solve(solver="SCS", eps=1e-9, max_iters=100000)
    return (
        *result,
        model.value,
        model.status,
        model.solver_stats.num_iters,
        max(np.max(c.violation()) for c in constraints),
    )


def cases():
    yield (*case(4), 1, "capped")
    # Matched price and stress tests, plus known unequal costs and precision.
    for k in (2, 4):
        for price in (1, 1.1, 2, 3, 4):
            for tau in (1.25, 3):
                for mode in ("known", "mean", "robust"):
                    yield np.repeat([1.0, tau], k // 2), np.repeat([price, 1.0], k // 2), 1, mode
    for v, price, n in [
        ([1, 1, 9, 9, 9], [1] * 5, 1),
        ([1, 1, 1, 1], [1] * 4, 2),
        ([1, 2, 2], [1, 2, 2], 1),
        ([1, 1.44, 4, 9], [1] * 4, 1),
        ([1, 1.01, 4, 9], [1] * 4, 1),
        ([1, 1.2, 1.3, 1.4], [1, 1.3, 1.2, 2], 1),
        ([0.7, 1.3, 3.1], [2.5, 0.8, 1.7], 2),
        ([1, 1, 4, 9], [1, 1, 2, 1], 3),
        ([1, 9, 2, 9, 2, 9, 1], [1.5, 1, 3, 1, 3, 1, 3], 1),
        ([1, 2, 3, 4, 5, 6], [1, 2, 3, 4, 5, 6], 2),
    ]:
        yield np.sqrt(v), np.asarray(price), n, "known"
    r = 1 + np.sqrt(2)
    for mode in ("mean", "robust"):
        yield np.sqrt([1, 1, 4 * r - 1, 4 * r - 1]), np.asarray([r, r, 1, 1]), 1, mode
    for v, price, n in [
        ([1, 1, 9, 9], [2, 2, 2, 1], 1),
        ([1, 1, 9, 9], [1, 2, 3, 4], 1),
        ([1, 9, 9], [2, 1, 23], 1),
        ([1, 1.13, 1.21, 1.41], [2, 1.99, 1.1, 1], 2),
        ([1, 1.44, 1.5625, 1.69], [2, 2, 1, 1], 1),
        ([1, 2, 3, 6, 9], [1, 1.3, 1, 1.5, 1.2], 3),
        ([1, 1, 9, 9, 9], [1] * 5, 2),
        ([1, 2, 4, 8], [1, 2, 1, 2], 2),
    ]:
        yield np.sqrt(v), np.asarray(price), n, "robust"


def run():
    known, other = [], []

    def vec(x):
        return " ".join(f"{z:.12g}" for z in x)

    for sd, price, n, mode in cases():
        if mode == "capped":
            plan = capped()
            value = check(plan, sd, price, n, "robust", tol=5e-6)
        else:
            plan = design(sd, price, n, mode)
            value = check(plan, sd, price, n, mode, tol=5e-6)
        ref, status, steps, res, scs, status2, steps2, res2 = reference(sd, price, n, mode)
        row = dict(
            mode=mode,
            v=vec(sd**2),
            prices=vec(price),
            n=n,
            method=plan.method,
            trials=plan.U.shape[1],
            achieved=value,
            lower=plan.lower,
            gap=value / plan.lower - 1,
            reference=ref,
            error=abs(value - ref),
            status=status,
            iterations=steps,
            residual=res,
            scs=scs,
            scs_status=status2,
            scs_iterations=steps2,
            scs_residual=res2,
            scs_error=abs(value - scs),
        )
        if mode == "known":
            floor, _ = sorted_bound(sd**2, price, 1 / n)
            known.append(dict(**row, scalar_floor=floor))
        else:
            other.append(row)
    for name, rows in [("early", known), ("reference", other)]:
        with (OUT / f"{name}.csv").open("w", encoding="utf8", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
            w.writeheader()
            w.writerows(rows)
    rows = known + other
    print(len(rows), "full SDPs", len(known), "known,", len(other), "with hidden labels")
    print("Clarabel optimal_inaccurate:", sum(t["status"] == "optimal_inaccurate" for t in rows))
    for field in (
        "error",
        "residual",
        "gap",
        "iterations",
        "scs_error",
        "scs_residual",
        "scs_iterations",
    ):
        print("max", field, max(abs(t[field]) for t in rows))
    for t in rows:
        if (
            t["status"] not in ("optimal", "optimal_inaccurate")
            or t["scs_status"] != "optimal"
            or max(t["error"], t["residual"], t["scs_error"], t["scs_residual"]) >= 1e-6
        ):
            raise ArithmeticError(t)


if __name__ == "__main__":
    run()
