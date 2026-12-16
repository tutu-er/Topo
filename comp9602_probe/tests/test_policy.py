from dataclasses import replace
import numpy as np
import pytest

from joint.balance import Decisions, units
from joint.newton import accelerate
from joint.policy import p, mix, policy, results, stationary
from joint.proof import verify, witness


def test_both_scalar_roots_and_old_slopes():
    v = results()
    slot, time = v["faces"]
    for a, root, slope in [(slot, .3727, -319/216), (time, .7254, 17/216)]:
        assert round(a["root"], 4) == root and abs(a["derivative"]-slope) < 1.e-12
        assert all(t["upper_rate"] < t["lower_rate"] for t in a["bracket"])
    np.testing.assert_allclose(slot["price"], [0, 2/3, 5/12, 2, 5/12, 2/3, 2, 1], atol=1.e-9)
    np.testing.assert_allclose(time["price"], [0, 5/12, 1/6, 1, 1/6, 5/12, 1, 1], atol=1.e-9)
    assert abs(v["points"][1]["K"]*48/49-v["points"][3]["K"]) < 1.e-10


def test_pricing_crossover_and_cash_clipping():
    for e in (.01, .05, .1):
        a, b = stationary(2, e), stationary(1, e)
        assert 1/(1-a) < 29/17 < 1+b
        for k in (.75, 1., 1.65, 29/17, 1.72, 2.):
            h, t = policy(15.6, k, a, b)
            old = min(12*k/29, 12/17)
            old_t = min(1-old, k-2*old)
            if k == 29/17:
                np.testing.assert_allclose([h, t], [12/17, 5/17])
            else:
                assert (t-old_t)*(29/17-k) > 0
    # Compare the formula to original eight-action certificates on both
    # resource faces, the corner and a budget-limited allocation.
    a, b = stationary(2), stationary(1)
    for cap, slots in [(7.9, 1.), (8., 1.68), (8., 2.), (3.6, 1.), (1.8, 2.)]:
        h, t = policy(cap, slots, a, b)
        w = np.asarray(mix(h, t), dtype=float)
        v = Decisions(p.graph).optimize(p.project(w)[0])
        k_min = units(.05)/v.rate
        # Charge a total number of slots to keep the checks rational.
        scale = 100
        m = replace(p, meters=p.meters*scale)
        price, limit = round(10*cap), round(scale*slots)
        z = accelerate(m, price, limit)
        gap = verify(m, price, limit, .05, "joint", witness(z))
        assert gap["k_low"] - 1.e-7 <= k_min <= gap["k_high"]+1.e-7
    with pytest.raises(ValueError):
        policy(0., 1., a, b)
