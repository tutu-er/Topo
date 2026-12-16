from fractions import Fraction as F

import numpy as np
from scipy.optimize import linprog

from joint.balance import Decisions, phi, Q, SCALE
from joint.example import PANEL, RISK, KL, example
from joint.newton import accelerate
from joint.panel import local
from joint.proof import exact_values


def test_classroom_counterexample():
    ans = example()
    for key, k in (("risk", 134), ("distance", 139), ("fractional", 138)):
        r = ans[key]
        assert r["excluded"]+1 == r["samples"] == k
        assert max(r["upper"]) < .05 < r["lower"]
    assert min(exact_values(PANEL, RISK)) == F(3, 8)
    assert min(exact_values(PANEL, KL)) == F(59, 144)
    assert sum(RISK) == sum(KL) == 48
    assert PANEL.price@RISK == 2520 and PANEL.price@KL == 1968
    assert PANEL.meters@RISK == PANEL.meters@KL == 48


def test_price_bound_conjugate_dual_and_loss_identity():
    # Use the original graph throughout, so no multiplicities are hidden.
    p = local(4, 3, [0, 1, 2, 3], compressed=False)
    d = Decisions(p.graph)
    rng = np.random.default_rng(701)
    m, ij = p.graph.p, d.i
    results = accelerate(p, 80, 1)
    for w in [results["w"], rng.dirichlet(np.ones(p.m))]:
        f, rows, da = p.project(w)
        r = np.sqrt(f)
        t = d.optimize(f)
        prob = t.mass.copy()
        mu = prob[ij]*phi(t.margin)
        prob /= mu[:m]@r
        mu /= mu[:m]@r
        np.testing.assert_allclose(mu[:m], mu[m:], atol=1.e-11)
        mu = mu[:m]
        price = mu/r@rows
        cash, meters = p.price/10-8, p.meters-1
        lp = linprog(-price, A_ub=[cash, meters], b_ub=[0, 0],
                     A_eq=[np.ones(p.m)], b_eq=[1], method="highs")
        scale = -lp.fun
        lam, nu = -lp.ineqlin.marginals/scale
        assert scale >= 1-1.e-7 or w is not results["w"]
        if w is results["w"]:
            assert scale < 1+1.e-3
        # Construct the dual of exposure minimization from the risk subproblem.
        z = 1/t.s
        alpha = mu/(r*scale)
        beta = alpha*da
        arc = (2*z/SCALE/scale)*mu
        vertex = (2*z/SCALE/scale)*prob
        charge = alpha@p.A+2*beta@p.B+np.sum(beta**2/alpha)*p.C
        assert np.max(charge-1-lam*cash-nu*meters) < 1.e-7
        a = np.sqrt(np.maximum(0., 2*np.log(vertex[ij]*phi(0.)/np.tile(arc, 2))))
        np.testing.assert_allclose(a, t.margin, atol=1.e-10)
        dual = (vertex@(d.sum(Q(a))-.05)+np.tile(arc, 2)@a-SCALE/4*(arc**2/alpha).sum())
        np.testing.assert_allclose(dual, z*z/SCALE/scale, rtol=2.e-9)
        for _ in range(3):
            v = rng.dirichlet(np.ones(p.m))
            y, _, db = p.project(v)
            u = d.optimize(y)
            physical = (mu/r)@((np.sqrt(y)-r)**2+(p.C@v)*(da-db)**2)
            risk = prob[ij]@(Q(u.margin)-Q(t.margin)+phi(t.margin)*(u.margin-t.margin))
            assert min(physical, risk) >= -1.e-12
            actual = 2*(1-u.s/t.s)
            assert abs(actual-(1-price@v+physical+2*u.s*risk)) < 2.e-8
            assert (u.s/t.s)**2 <= price@v+2.e-8
