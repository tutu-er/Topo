"""The R-hat QP's check and retry (ptid.method.builders.r_hat): when Gurobi's first solve does not end optimal, or its
answer does not fit as well as it reports, the same QP is solved again by dual simplex (until 2026-12-27: with
NumericFocus 3, on status NUMERIC only); a first solve that ends optimal and sound is
never re-solved, so the builders' trees stay the same wherever the earlier code did not stop with an error."""
import gurobipy as gp
import numpy as np
import pytest

from ptid.method import builders


def data(seed=3, T=60, n=4):
    rng = np.random.default_rng(seed)
    P = rng.uniform(.2, 1., (T, n))
    R = np.array([[4., 1., 1., 0.], [1., 4., 1., 0.], [1., 1., 4., 0.], [0., 0., 0., 3.]])
    return P, P@R+.01*rng.normal(size=(T, n))


class Flaky:
    """A real Gurobi model whose first `bad` optimize calls report NUMERIC; it records resets and Method."""
    made = []

    def __init__(self, *args, bad=1, **kw):
        self.model, self.calls, self.resets, self.bad, self.focus = REAL(*args, **kw), 0, 0, bad, []
        Flaky.made.append(self)

    def __enter__(self):
        self.model.__enter__()
        return self

    def __exit__(self, *exc):
        return self.model.__exit__(*exc)

    def __getattr__(self, name):
        return getattr(self.model, name)

    def optimize(self):
        self.calls += 1
        self.focus.append(self.model.Params.Method)
        self.model.optimize()

    def reset(self):
        self.resets += 1
        self.model.reset()

    @property
    def Status(self):
        return gp.GRB.NUMERIC if self.calls <= self.bad else self.model.Status


REAL = gp.Model


def test_numeric_first_solve_is_solved_again_by_dual_simplex(monkeypatch):
    P, Y = data()
    reference = builders.r_hat(P, Y, 1.)
    Flaky.made = []
    monkeypatch.setattr(builders.gp, "Model", Flaky)
    R = builders.r_hat(P, Y, 1.)
    m = Flaky.made[-1]
    assert (m.calls, m.resets, m.focus) == (2, 1, [-1, 1])
    assert np.allclose(R, reference, atol=1e-6*np.abs(reference).max())


def test_optimal_first_solve_is_not_solved_again(monkeypatch):
    P, Y = data()
    Flaky.made = []
    monkeypatch.setattr(builders.gp, "Model", lambda *a, **k: Flaky(*a, bad=0, **k))
    builders.r_hat(P, Y, 1.)
    m = Flaky.made[-1]
    assert (m.calls, m.resets, m.focus) == (1, 0, [-1])


def test_numeric_twice_is_still_an_error(monkeypatch):
    P, Y = data()
    monkeypatch.setattr(builders.gp, "Model", lambda *a, **k: Flaky(*a, bad=2, **k))
    with pytest.raises(RuntimeError, match="status 12"):
        builders.r_hat(P, Y, 1.)
