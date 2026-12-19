"""Can the same meter budgets support efficient solo and coordinated trials?"""

import csv
import json
from pathlib import Path

import cvxpy as cp
import numpy as np

from cases import benchmark
from certify import Audit, down, posdef, rat, require, up

OUT = Path(__file__).parent / "results"


def diagonal(X):
    return np.diag(X.diagonal())


def common(net, full_cost, solo_cost):
    """One SDP. The diagonal of X records the common spending proportions."""
    X = cp.Variable((net.k, net.k), symmetric=True)
    t = cp.Variable()
    constraints = [X >> 0, cp.trace(X) == 1]
    d = 1 / np.sqrt(net.info(np.eye(net.k) / net.k).diagonal())
    E = d[:, None] * net.E

    def test(Y, cost):
        F = cp.multiply(net.M * np.outer(d, d), net.B.T @ Y @ net.B)
        S = cp.Variable((net.m, net.m), symmetric=True)
        block = cp.bmat([[F, E], [E.T, S]]) >> 0
        constraints.extend([block, cp.diag(S) <= t * cost])
        return block

    full = test(X, full_cost)
    solo = test(cp.diag(cp.diag(X)), solo_cost)
    prob = cp.Problem(cp.Minimize(t), constraints)
    prob.solve(
        solver="CLARABEL",
        max_threads=1,
        max_iter=200,
        tol_gap_abs=1e-9,
        tol_gap_rel=1e-9,
        tol_feas=1e-9,
    )
    if prob.status not in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE):
        raise ArithmeticError(prob.status)

    def witness(cone):
        Y, m = cone.dual_value, net.m
        w = np.maximum(Y[-m:, -m:].diagonal(), 1e-12)
        return -d[:, None] * Y[:-m, -m:] / np.sqrt(w)

    s, V = np.linalg.eigh(X.value)
    plan = (V * np.maximum(s, 1e-9 / net.k)) @ V.T
    return plan / np.trace(plan), witness(full), witness(solo)


def evaluate(name, data, proof):
    full, solo = data["full"], data["solo"]
    net = benchmark(name)
    X, Z, W = (np.array(proof[key]) for key in ("X", "Z", "W"))
    audit = Audit(name)

    def upper(plan):
        F = audit.info(plan)
        bound = up(np.linalg.solve(F.astype(float), net.E).diagonal().max() * (1 + 1e-8))
        for e in audit.E.T:
            posdef(bound * F - np.outer(e, e))
        return bound

    require(np.array_equal(np.array(solo["X"]), diagonal(np.array(solo["X"]))), "solo spending")
    # Work in physical coordinates. The two rational proposals use exactly
    # the same diagonals and normalization in Audit.info, including rounding.
    rf = upper(full["X"])
    rs = upper(solo["X"])
    lf = audit.restricted_lower(full, "full")
    ls = audit.restricted_lower(solo, "solo")
    cf, cs = upper(X), upper(diagonal(X))
    hi = up(max(cf / lf, cs / ls))

    # Rank-one directions give a bound for every possible common allocation.
    H = net.adjoint(Z @ Z.T) + diagonal(net.adjoint(W @ W.T))
    rho = up(np.linalg.eigvalsh(H)[-1] * (1 + 1e-9))
    z, w = rat(Z), rat(W)
    G = audit.adjoint(z @ z.T) + diagonal(audit.adjoint(w @ w.T))
    posdef(rho * audit.K - G)
    lo = down((sum(z.diagonal() ** 2) / rf + sum(w.diagonal() ** 2) / rs) / rho)
    require(1 <= lo <= hi <= lo + 0.000002, "common spending bounds")
    return dict(
        case=name,
        full_hi=rf,
        solo_hi=rs,
        shared_full_hi=cf,
        shared_solo_hi=cs,
        ratio_lo=lo,
        ratio_hi=hi,
    )


def main():
    saved = json.loads((OUT / "witness.json").read_text("utf8"))
    proposals = {}
    for name, data in saved.items():
        X, Z, W = common(benchmark(name), data["full"]["upper"], data["solo"]["upper"])
        proposals[name] = dict(X=X.tolist(), Z=Z.tolist(), W=W.tolist())
    path = OUT / "shares.json"
    path.write_text(json.dumps(proposals, separators=(",", ":")) + "\n", "utf8", newline="\n")
    rows = [evaluate(n, saved[n], p) for n, p in json.loads(path.read_text("utf8")).items()]
    with (OUT / "shares.csv").open("w", encoding="utf8", newline="") as f:
        writer = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
        writer.writeheader()
        for row in rows:
            printed = {k: v if k == "case" else f"{float(v):.9f}" for k, v in row.items()}
            writer.writerow(printed)
            print(printed)


if __name__ == "__main__":
    main()
