"""Optional early labels with any number of precision levels. Needs CVXPY.

Run 'python -m audit.general' from the project root. The direct two-level
solver in robust.py never calls this slower numerical reference.
"""

import cvxpy as cp
import numpy as np

from robust import _variances


def known(sd, n=1):
    """Return unit-energy probes, readout, and numerical lower/upper bounds on V."""
    v = _variances(sd, n)
    k = len(v)
    L = np.linalg.cholesky(np.diag(v) + 1 / n).T
    Z = cp.Variable((k, k))
    diagonal, total = cp.diag(Z) == 0, cp.sum(Z) == 1
    model = cp.Problem(cp.Minimize(cp.normNuc(L @ Z)), [diagonal, total])
    model.solve(solver="CLARABEL", tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
    if model.status != "optimal":
        raise ArithmeticError(f"Inspect the nuclear-norm problem: {model.status}.")

    # Restore the affine constraints before constructing a feasible experiment.
    z = Z.value.copy()
    np.fill_diagonal(z, 0)
    z /= z.sum()
    H, s, Kt = np.linalg.svd(L @ z)
    U = Kt.T * np.sqrt(s / s.sum())
    W = np.linalg.solve(L, H) * np.sqrt(s * s.sum())

    # Every diagonal shift of J has inner product one with every feasible Z.
    # Rescaling a shift by its spectral norm gives a dual feasible point.
    shift = np.diag(diagonal.dual_value / total.dual_value)
    norm = np.linalg.norm(np.linalg.solve(L.T, 1 + shift), ord=2)
    return U, W, 1 / norm**2, s.sum() ** 2


if __name__ == "__main__":
    from audit.verify import reference
    from robust import early

    examples = [([1, 3], 1), ([1, 1, 3, 3], 1), ([1, 1.7, 2.3], 2), ([1, 1.2, 2, 3], 1)]
    for sd, n in examples:
        U, W, lower, upper = known(sd, n)
        status, ref, violation = reference(sd, "early", n)
        assert status == "optimal" and violation < 1e-6 and abs(ref - upper) < 1e-6
        assert -1e-12 <= upper - lower < 1e-6
        assert np.isclose(np.sum(U**2), 1)
        assert np.max(abs(np.sum(U * W, axis=1))) < 1e-12
        assert abs(np.sum(W.sum(axis=0) * U.sum(axis=0)) - 1) < 1e-12
        if len(set(sd)) == 2:
            assert abs(upper - early(sd, n)[2]) < 1e-6
        print(sd, "n =", n, "numerical variance bounds", lower, upper)

    # The sorted scalar bound is strict with these four different caps.
    # Integer arithmetic checks the dual witness for the exact optimum 2/3.
    import sympy as sp

    v = [1, sp.Rational(36, 25), 4, 9]
    C = sp.diag(*v) + sp.ones(4)
    M = sp.ones(4) - sp.diag(1, *([sp.Rational(3, 2)] * 3))
    residual = 100 * (sp.Rational(3, 2) * C - M * M.T)
    assert residual[0, :] == sp.zeros(1, 4)
    assert all(residual[1:i, 1:i].det() > 0 for i in (2, 3, 4))
    # Matching feasible trial: read meter 1 and split the input among 2, 3, 4.
    u = sp.Matrix([0, 1, 1, 1]) / sp.sqrt(3)
    w = sp.Matrix([1, 0, 0, 0]) / sp.sqrt(3)
    assert u.dot(u) == 1 and u.multiply_elementwise(w).is_zero_matrix
    assert sum(u) * sum(w) == 1 and w.dot(C * w) == sp.Rational(2, 3)
    # Maximizing the sorted bound uses only the first two precision levels.
    D = sp.sqrt(2 + 3 / v[1]) - 1
    d = 1 + v[1] * (D - 1)
    assert 1 < d < 2 and 1 / (v[1] * D**2) < sp.Rational(2, 3)
    print(
        "Distinct-cap example: exact spectral lower bound 2/3, attained in one trial."
    )
