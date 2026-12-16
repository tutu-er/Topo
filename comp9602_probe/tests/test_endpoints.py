"""Hand checks for the independent engineering-box voltage calculation."""
from fractions import Fraction as F
from types import SimpleNamespace

from box_check import bounds, noon


def test_branch_endpoints_with_reverse_flow():
    # C exports 2 units and the trunk exports 1. Only A consumes.
    # A and B together still draw 1 through the added line.
    inputs = SimpleNamespace(laterals=((0, 1), (2, 3), (4, 5)), group=(0, 1, 2, 3))
    p = [F(i) for i in (1, 0, 0, 0, -2, 0)]
    q = [F(0)]*6
    v = bounds(inputs, 4, p, q, F(1), True)
    assert v[0] == (1-F(2*60+16, 400), 1+F(60-4, 400))
    assert v[2] == (1-F(16, 400), 1+F(60-4, 400))
    assert v[4] == (F(1), 1+F(5*60, 400))
    assert bounds(inputs, 4, p, q, F(1), False)[2] == (F(1), 1+F(60, 400))


def test_noon_and_reactive_flow():
    import numpy as np
    history = {"P": np.zeros((48, 6)), "Q": np.zeros((48, 6)), "V0sq": np.zeros(48)}
    history["Q"][[12, 36], 1] = [-.25, .75]
    history["V0sq"][[12, 36]] = [.875, 1.125]
    inputs = SimpleNamespace(history=history, laterals=((0, 1), (2, 3), (4, 5)), group=(0, 1, 2, 3))
    p, q, v0 = noon(inputs)
    assert v0 == 1 and sum(q) == q[1] == F(1, 4)
    v = bounds(inputs, 4, p, q, v0, True)
    assert v[1] == (1-F(3*30+8, 1600), F(1))
    assert v[2] == (1-F(30+8, 1600), F(1))
    assert v[5] == (1-F(30, 1600), F(1))
