"""The safety checks of 2026-12-27: noise estimate, bounded fit, R-hat, unresolved swaps, PROP's default line price.
Each one acts or reports only on a failure; a sound run keeps its result (compared with stored runs apart from here)."""
import math
import os

import numpy as np
import pytest

from ptid.method import builders, identify, model as M, search, solvelog
from ptid.runs import main_cases as mc


@pytest.fixture(autouse=True)
def log():
    solvelog.LOG.clear()
    yield
    solvelog.LOG.clear()


def checks(what=None):
    return [e for e in solvelog.LOG if e["kind"] == "check" and what in (None, e["what"])]


def noise(T, n, seed=1):
    rng = np.random.default_rng(seed)
    return M.saturated_sigma2(*(rng.normal(size=(T, n)) for _ in range(3)), .5)


def test_noise_without_degrees_of_freedom_is_a_clear_error():
    with pytest.raises(M.NoiseEstimateError, match="use more hours"):
        noise(6, 5)
    assert issubclass(M.NoiseEstimateError, ZeroDivisionError)      # callers that catch the old error still do


def test_weak_noise_is_reported_and_a_sound_one_is_silent(recwarn):
    assert noise(120, 4) > 0 and not checks() and not recwarn.list
    with pytest.warns(RuntimeWarning, match="weak noise estimate: 5 degrees"):
        assert noise(8, 5) > 0
    assert len(checks("noise")) == 1


def box_data(seed=0):
    rng = np.random.default_rng(seed)
    A = rng.normal(size=(30, 4))
    return A, A@np.array([.5, -.4, .3, 1.5])+.01*rng.normal(size=30)


def test_box_ls_agrees_with_scipy_and_logs_nothing():
    from scipy.optimize import lsq_linear
    for seed in range(5):
        A, c = box_data(seed)
        assert np.allclose(M.box_ls(A, c), lsq_linear(A, c, (0., 1.), tol=1e-13).x, atol=1e-6)
    assert not checks()


def test_box_ls_replaces_a_wrong_answer(monkeypatch):
    A, c = box_data()
    good, real = M.box_ls(A, c), M._box_qp
    monkeypatch.setattr(M, "_box_qp", lambda A, c, ub, method=None: real(A, c, ub, method) if method else
                        (np.ones(4), 1e9, "status 13, residual 1e9, reported 1", 13))
    assert np.allclose(M.box_ls(A, c), good, atol=1e-6)
    assert "dual simplex: sound" in checks("box_ls")[0]["detail"]


def test_box_ls_keeps_an_early_stop_at_the_optimum(monkeypatch):
    A, c = box_data()
    good, real = M.box_ls(A, c), M._box_qp
    first = good+1e-9
    monkeypatch.setattr(M, "_box_qp", lambda A, c, ub, method=None: real(A, c, ub, method) if method else
                        (first, float(((A@first-c)**2).sum()), "status 13, residual 1, reported 1", 13))
    assert M.box_ls(A, c) is first
    assert "first kept" in checks("box_ls")[0]["detail"]


def test_box_ls_without_any_answer_is_a_numerical_error(monkeypatch):
    A, c = box_data()
    monkeypatch.setattr(M, "_box_qp", lambda *a, **k: (None, math.inf, "status 12, no solution", 12))
    with pytest.raises(M.NumericalError, match="status 12"):
        M.box_ls(A, c)
    with pytest.raises(M.NumericalError, match="not finite"):
        M.box_ls(A*np.nan, c)


def test_r_hat_with_a_wrong_reported_objective_is_solved_again(monkeypatch):
    rng = np.random.default_rng(3)
    P = rng.uniform(.2, 1., (60, 4))
    Y = P@(np.eye(4)*3+1)+.01*rng.normal(size=(60, 4))
    reference, real = builders.r_hat(P, Y, 1.), builders.gp.Model
    assert not checks()

    class Lying:                                # reports half of the objective on the first solve
        def __init__(self, *a, **k):
            self.m, self.calls = real(*a, **k), 0

        def __enter__(self):
            self.m.__enter__()
            return self

        def __exit__(self, *e):
            return self.m.__exit__(*e)

        def __getattr__(self, k):
            return getattr(self.m, k)

        def optimize(self):
            self.calls += 1
            self.m.optimize()

        @property
        def ObjVal(self):
            return self.m.ObjVal*(.5 if self.calls == 1 else 1.)
    monkeypatch.setattr(builders.gp, "Model", Lying)
    R = builders.r_hat(P, Y, 1.)
    assert np.allclose(R, reference, atol=1e-5*np.abs(reference).max()) and len(checks("r_hat")) == 1


def small_model(n=6, T=80):
    rng = np.random.default_rng(5)
    P, Q = rng.uniform(.001, .01, (T, n)), rng.uniform(.0005, .003, (T, n))
    A = np.zeros((n, n))
    A[:3, :3], A[3:5, 3:5] = .05, .04
    A += .02*np.eye(n)
    return M.Model(P, Q, 2*P@A+.5*Q@A+1e-6*rng.normal(size=(T, n)), np.ones(T))


@pytest.mark.parametrize("bound, count", [(0., 0), (.01, 1), (None, 1)])
def test_a_swap_is_unresolved_only_when_its_bound_leaves_room(monkeypatch, bound, count):
    model, tree = small_model(), [(0, 1, 2)]
    value = M.Fitter(model, tree).crit(tree)
    monkeypatch.setattr(search, "node_miqp", lambda *a, return_bound, **k:
                        ((0, 1, 2), value, 2, None if bound is None else value-bound))
    T, info = search.node_swap(model, tree, max_children=3)
    assert T == [(0, 1, 2)] or tuple(T) == ((0, 1, 2),)
    assert len(info["unresolved"]) == count and not info["swaps"]
    if bound:
        assert info["unresolved"][0]["left"] == pytest.approx(bound)


def test_pass_log_has_the_unresolved_swaps():
    u = [dict(line=[0, 1], children=12, status=2, left=1e-5)]
    assert identify.pass_log(dict(swap=dict(swaps=[], unresolved=u)))["swaps_unresolved"] == u
    assert identify.pass_log({})["swaps_unresolved"] == []


@pytest.mark.parametrize("env, arms, want", [(None, ("WGT",), "p2"), (None, ("B", "D"), "orig"), ("orig", ("WGT",), "orig"),
                                             (None, ("WGT", "W0T"), "p2")])
def test_prop_takes_p2_unless_told_otherwise(monkeypatch, env, arms, want):
    monkeypatch.setenv("PTID_PENALTY", "x")     # so that teardown restores the variable whatever the call does
    monkeypatch.delenv("PTID_PENALTY")
    if env:
        monkeypatch.setenv("PTID_PENALTY", env)
    monkeypatch.setattr(M, "PENALTY", "orig")
    mc.prop_penalty(arms)
    assert M.PENALTY == want and os.environ.get("PTID_PENALTY", "orig") == want


def test_a_mixture_without_a_named_price_is_refused(monkeypatch):
    monkeypatch.delenv("PTID_PENALTY", raising=False)
    with pytest.raises(SystemExit, match="PTID_PENALTY"):
        mc.prop_penalty(("B", "WGT"))
