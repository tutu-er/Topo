"""Ten homes. This file alone implements the SDP in equation (6)."""

import cvxpy as cp
import numpy as np

# Rows are A, B, C, E. One more meter reads the common reference.
price = np.array([2, 2, 1, 1])
C = np.eye(4) + np.ones((4, 4))
groups = np.array([[1, 1, 1, 1], [1, 1, 0, 0], [0, 0, 1, 1]])
A = np.column_stack([groups.T, np.eye(4)])
B = A / np.sqrt(price[:, None])
M = A.T @ np.linalg.solve(C, A)

X = cp.Variable((4, 4), PSD=True)
F = cp.multiply(M, B.T @ X @ B)
tests = [F >> np.outer(e, e) for e in np.eye(7)[:3]]
problem = cp.Problem(cp.Minimize(cp.trace(X)), tests)
problem.solve(solver="CLARABEL")
if problem.status != cp.OPTIMAL:
    raise ArithmeticError(problem.status)

# Recover the probes. Independently build the seven response columns.
U = np.linalg.cholesky(X.value) / np.sqrt(price[:, None])
L = np.linalg.cholesky(C)
D = np.column_stack([np.linalg.solve(L, np.outer(a, a) @ U).ravel() for a in A.T])
v = np.linalg.inv(D.T @ D).diagonal()[:3]
U *= np.sqrt(max(v))  # rescale the numerical solution to unit distance
cost = np.sum(price[:, None] * U**2)
print("Cost", round(cost, 6))
print("Probes by column\n", U.round(5))
assert np.isclose(cost, problem.value, rtol=2e-7)
