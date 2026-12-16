from math import sqrt

import numpy as np
import pytest

from joint.balance import Decisions
from joint.design import optimize
from joint.newton import curvature, accelerate
from joint.panel import local, full
from joint.proof import witness, verify


def state(p, x, d):
    f, rows, shift = p.project(x)
    t = d.optimize(f)
    g = (t.support@rows)/(2*(t.support@f))
    return sqrt(t.rate), g*sqrt(t.rate), curvature(p, x, f, rows, shift, t, d)


@pytest.mark.parametrize("compressed", [False, True])
def test_profiled_curvature(compressed):
    a = np.random.default_rng(8716)
    p = local(6, 7, [0, 1, 2, 4], compressed)
    d = Decisions(p.graph)
    w = a.dirichlet(np.ones(p.m))
    z, g, model = state(p, w, d)
    assert model.tangent_error < 1e-9 and not model.frozen
    h = model.physical+model.decision
    np.testing.assert_allclose(h@w, .5*model.gradient, atol=1.e-9)
    assert np.linalg.eigvalsh(h).min() > -1e-9
    assert np.linalg.eigvalsh(h-np.outer(model.gradient, model.gradient)).min() > -1e-9
    for _ in range(6):
        delta = w*a.uniform(-1., 1., p.m)
        step = 2.e-4
        vp, gp, _ = state(p, w+step*delta, d)
        vm, gm, _ = state(p, w-step*delta, d)
        assert abs((vp-vm)/(2*step)-g@delta) < 1.e-8
        np.testing.assert_allclose((gm-gp)/(2*step), z*h@delta, rtol=2.e-5, atol=3.e-8)


def test_global_loss_decomposition():
    rng = np.random.default_rng(9102)
    p = local(5, 7, [0, 2, 3, 4])
    dec = Decisions(p.graph)
    a = rng.dirichlet(np.ones(p.m))
    f, rows, shift = p.project(a)
    t = dec.optimize(f)
    weight = t.support/(t.support@f)
    for _ in range(10):
        v = rng.dirichlet(np.ones(p.m))
        y, _, u = p.project(v)
        deficit = weight@((np.sqrt(y)-np.sqrt(f))**2 + (p.C@v)*(shift-u)**2)
        priced = weight@rows@v
        bound = (priced+1-deficit)/2
        assert abs(bound-weight@np.sqrt(f*y)) < 1e-12
        assert sqrt(dec.optimize(y).rate/t.rate) <= bound+1e-8


def test_accelerated_proof_matches_original_and_handles_no_pulses():
    for p, b, k in [(local(6, 7, range(6)), 36, 2), (full(12, range(11)), 156, 1)]:
        first = optimize(p, b, k, mode="distance", tol=1e-6)
        a = optimize(p, b, k, initial=first)
        v = accelerate(p, b, k)
        r1, r2 = [verify(p, b, k, .05, "joint", witness(x)) for x in (a, v)]
        assert r1["lower"] <= r2["upper"] and r2["lower"] <= r1["upper"]
        assert v["reason"] == "gap" and r2["relative"] < 2.2e-6
        assert len(v["trace"]) == len(v["moves"])+1


def test_packing_fallback_and_iteration_limit():
    p = local(6, 11, [0, 2, 3, 4])
    a = accelerate(p, 36, 1, cap=1)
    assert a["reason"] == "cap" and a["upper"] > a["rate"]
    b = accelerate(p, 36, 1, period=1, tol=1.e-4)
    assert all(step["move"] == "LP" for step in b["moves"])
    assert b["reason"] == "gap" and b["upper"] >= b["rate"]
