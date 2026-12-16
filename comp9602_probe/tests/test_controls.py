from fractions import Fraction
from math import exp, log

import pytest
from multi.reliability_check import S
from joint.exponential import decay, ln_low, make_proof, evaluate
from joint.panel import local
from joint.resources import frontier, pricing


def test_directed_exponent_and_log():
    for z in (Fraction(0), Fraction(1, 7), Fraction(7, 2), Fraction(61), Fraction(150)):
        lo, hi = decay(z)
        assert 0 <= lo <= hi and hi-lo < 100000
        assert (lo/S)*(1-1.e-14) <= exp(-float(z)) <= (hi/S)*(1+1.e-14)
    for z in (Fraction(1), Fraction(32, 3), Fraction(10**18)):
        assert log(float(z))-4e-10 <= float(ln_low(z)) <= log(float(z))+1.e-15


def test_flow_price_and_exponential_design():
    p = local(3, 3, [0, 2])
    witness, ctl = make_proof(p, 36, 2)
    result = evaluate(p, 36, 2, witness)
    assert (result["tuned"]["k_high"] < result["same_low"] < result["same_high"] <
            result["lower"] <= result["upper"])
    assert abs(result["lower"]/ctl["estimate"]-1.) < 1.e-5
    witness["flow"]["mass"][0] += 1
    with pytest.raises(ValueError, match="flow"):
        evaluate(p, 36, 2, witness)


def test_resource_sensitivity():
    p = local(3, 3, [0, 2])
    table = frontier(p)
    v = pricing(p, table)
    assert v["upper10"] is None
    assert v["price_floor"] <= v["extra_high"] < v["cash_low"]
