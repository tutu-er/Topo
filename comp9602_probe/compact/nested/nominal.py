"""How much can a near-optimal fixed-gain design protect against gain refits?"""

from itertools import product

import cvxpy as cp
import numpy as np

from cases import benchmark
from design import solve
from study import FOCUS, write, save


def codes(m):
    """One sign representative of every nonzero ternary vector."""
    if m > 8:
        raise ValueError("Only the small nominal control enumerates sign codes")
    return np.array(
        [[0] * i + [1] + list(t) for i in range(m) for t in product((-1, 0, 1), repeat=m - i - 1)],
        dtype=float,
    )


def effective(net, X):
    m = net.m
    F = net.info(X)
    return F[:m, :m] - F[:m, m:] @ np.linalg.solve(F[m:, m:], F[m:, :m])


def costs(net, X, D):
    T = effective(net, X)
    return 1 / np.min((D * (D @ T)).sum(axis=1)), np.linalg.inv(T).diagonal().max()


def support(net, floor=None, *, all_codes=False):
    """Test all nominal contrasts or use single toggles to form an outer bound.

    Without floor maximize nominal separation. With floor maximize robust
    separation subject to the requested nominal separation. The dual provides
    columns witnessing a common bound on the two separations.
    """
    k, m = net.k, net.m
    X = cp.Variable((k, k), symmetric=True)
    S = cp.Variable((m, m), symmetric=True)
    t = cp.Variable()
    base = net.info(np.eye(k) / k)
    scale = np.linalg.solve(base, net.E).diagonal().max() / 2
    d = 1 / np.sqrt(base.diagonal())
    F = cp.multiply(net.M * np.outer(d, d), net.B.T @ X @ net.B)
    E = d[:, None] * net.E / np.sqrt(scale)
    big = F - E @ S @ E.T >> 0
    D = codes(m) if all_codes else np.eye(m)
    contrasts = cp.hstack([z @ S @ z for z in D]) if all_codes else cp.diag(S)
    fixed = contrasts >= (t if floor is None else floor * scale)
    targets = [] if floor is None else [S >> t * np.outer(e, e) for e in np.eye(m)]
    prog = cp.Problem(cp.Maximize(t), [X >> 0, cp.trace(X) == 1, big, fixed, *targets])
    prog.solve(
        solver="CLARABEL",
        max_threads=1,
        max_iter=250,
        tol_gap_abs=1e-8,
        tol_gap_rel=1e-8,
        tol_feas=1e-8,
    )
    if prog.status not in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE):
        raise ArithmeticError(prog.status)
    v, P = np.linalg.eigh(X.value)
    Y = (P * np.maximum(v, 0)) @ P.T + (1e-9 / k) * np.eye(k)
    Y /= np.trace(Y)
    # The solver only suggests witnesses. The following spectral test works
    # for any private refits L, nonnegative b and shared directions Q.
    H = big.dual_value * np.outer(d, d)
    L = H[m:, :m] @ np.linalg.pinv(H[:m, :m], rcond=1e-6)
    V = np.vstack([np.eye(m), L])
    b = np.maximum(0, fixed.dual_value)
    Q = np.zeros((m, m))
    for j, con in enumerate(targets):
        Z = con.dual_value
        if Z[j, j] > 1e-12:
            Q[:, j] = Z[:, j] / np.sqrt(Z[j, j])
    W = (D.T * b) @ D
    G = net.adjoint(V @ (W + Q @ Q.T) @ V.T)
    rho = np.linalg.eigvalsh(G)[-1]
    a = Q.diagonal() @ Q.diagonal()
    lower = b.sum() / rho if not targets else a / (rho - b.sum() * floor)
    witness = dict(L=L.tolist(), b=b.tolist(), Q=Q.tolist(), rho=rho)
    if all_codes:
        witness["codes"] = D.tolist()
    return Y, lower, prog.status, witness


def main():
    records, proofs = [], {}
    for name in (*FOCUS, "mixed", "ragged"):
        net = benchmark(name)
        D = codes(net.m)
        X, low, status, cert = support(net)
        nom, worst = costs(net, X, D)
        assert -1e-7 <= nom / low - 1 < 2e-5
        robust = solve(net, tol=1e-7)
        assert robust.converged
        nR, rR = costs(net, robust.X, D)
        common = dict(
            case=name,
            codes=len(D),
            lower_N=low,
            N0=nom,
            R0=worst,
            N_rob=nR,
            R_rob=rR,
            saving_pct=100 * (1 - rR / worst),
            premium_pct=100 * (nR / nom - 1),
        )
        records.append(
            dict(**common, allow_pct=0, N=nom, R=worst, R_bound="", guarantee_pct="", status=status)
        )
        if name in FOCUS:
            proofs[name] = dict(X=X.tolist(), nominal=cert)
        for pct in (0.1, 0.5, 1, 2, 3):
            if pct > 100 * (nR / nom - 1):
                continue
            floor = 1 / (nom * (1 + pct / 100))
            Y, bound, status, dual = support(net, floor)
            n, r = costs(net, Y, D)
            # Enforce the tighter nominal cap using the lower bound on N*.
            target = 1 / (low * (1 + pct / 100))
            if 1 / n < target:
                f = min(1.0, (target - 1 / n) / (1 / nom - 1 / n) + 1e-7)
                Y = (1 - f) * Y + f * X
                n, r = costs(net, Y, D)
            assert 1 / n >= target - 1e-10 and -2e-7 <= r / bound - 1 < 2e-4, (
                name,
                pct,
                n,
                r,
                bound,
            )
            records.append(
                dict(
                    **common,
                    allow_pct=pct,
                    N=n,
                    R=r,
                    R_bound=bound,
                    guarantee_pct=100 * (1 - rR / bound),
                    status=status,
                )
            )
            if pct == 0.1 and name in FOCUS:
                proofs[name]["near"] = dual
                proofs[name]["near_plan"] = Y.tolist()
        print(name, "nominal / robust costs", nom, worst, nR, rR, flush=True)
    write("nominal.csv", records)
    save("support.json", proofs)


if __name__ == "__main__":
    main()
