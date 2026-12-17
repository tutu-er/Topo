"""Check the new comparison against preassigned recovery at every target."""
from itertools import product

import numpy as np
from scipy.special import ndtr

from reserve.model import Problem
from reserve.sampling import sampling_check
from reserve.feeder import schedule


def test_fixed_credits_are_committed_to_one_target():
    # With 3 total preassigned credits, arbitrary quotas and divisions of
    # either resource cannot beat uniform counts in this divisible example.
    p = Problem((1.,)*3, 5, 3, 4)
    losses = np.array([a for a in product(range(6), repeat=3) if sum(a) <= 5])
    best = 0.
    for x in product(range(5, 9), repeat=3):
        if sum(x) != 18:
            continue
        for fixed in product(range(4), repeat=3):
            if sum(fixed) != 3:
                continue
            remaining = np.array(x)-np.maximum(losses-fixed, 0)
            full = ndtr(np.sqrt(p.c*remaining)).prod(1).min()
            vertices = np.array(x)-(p.loss-np.array(fixed))*np.eye(p.n)
            assert abs(full-ndtr(np.sqrt(p.c*vertices)).prod(1).min()) < 1.e-15
            best = max(best, full)
    assert abs(best-p.probability([6, 6, 6, 1])) < 1.e-15
    assert best < p.probability([6, 6, 6, 3])


def test_equal_meter_sampling_limits():
    p = Problem((1.,)*10, 4000, 2000, 4)
    data = sampling_check(p)
    for key, k in (("none", 1363), ("fixed", 1334), ("pool", 1142)):
        row = data["limits"][key]
        assert row["min_slots"] == k
        assert row["previous_upper"] < .95 <= row["whole_lower"]
        plan = [row["whole_quota"]]*p.n+[row["recoveries_on_hit"]]
        assert schedule(plan, data["trials"]).sum(0).max() == k
        assert p.probability(plan) >= row["whole_lower"]
    assert data["limits"]["fixed"]["at_slots_upper"] < .919
    assert data["min_pool"] == 1308 and data["quota"] == 5760
    for s in (1307, 1308):
        assert (p.probability([5760]*10+[s]) >= .95) == (s == 1308)
    assert data["previous_upper"] < .95 <= data["whole_lower"]
