"""Fast checks for the price threshold, exposure cutoff and physical recovery."""

import numpy as np
from numpy.testing import assert_allclose

from allocation import Experiment, optimize
from many import instance, verify
from roles import design, thresholds, two_trials


def check_scalar():
    rng = np.random.default_rng(59)
    for j in range(128):
        k = int(rng.integers(2, 48))
        price, b, d = np.exp(rng.uniform(-4, 4, (3, k))) if j % 2 else rng.integers(1, 5, (3, k))
        case = Experiment(price, b, 1 + j % 5, d, j % (k + 1))
        a = thresholds(case)
        t = a["trace"]
        assert (np.diff(t[:, 0]) >= 0).all() and (t[1:, 1] <= t[:-1, 1]).all()
        assert (t[:, 0] <= t[:, 1] * (1 + 1e-10)).all()
        assert_allclose(a["cone_lower"], a["cone_upper"], rtol=1e-9, atol=0)
        assert a["theta"].sum() <= case.count + 1e-9
        assert np.all((a["c"] >= 0) & (a["c"] <= 1))
        if j < 12:
            _, ref = optimize(case, exact_fallback=False)
            assert_allclose(a["cone_lower"], ref["cone_value"], rtol=3e-6, atol=0)


def check_examples():
    for price, risk, trials in [
        ([2, 1], 7.944053188733, 2),
        ([2, 2, 1, 1], 2.095114722377, 2),
        ([2, 2, 2, 1], (4 + np.sqrt(30)) ** 2 / 35, 3),
    ]:
        k = len(price)
        case = Experiment(price, np.ones(k), 1, np.full(k, 8.0), k // 2)
        p, a = design(case)
        assert_allclose(a["risk"], risk, rtol=1e-7)
        assert a["closed"] == (k == 4)
        verify(case, p)
        if k == 4:
            assert p.W.shape[1] == trials
            assert_allclose(a["q"], np.array(price) * 20 / sum(price), atol=1e-10)
            assert_allclose(a["q"], a["sigma"] * np.sqrt(8 * a["c"]), atol=1e-9)
        else:
            assert a["sdp_status"] == "optimal" and a["cone_upper"] < 7.2
    c = instance(32, 8, 96020, "shuffled")
    plan, a = design(c)
    assert a["closed"] and plan.W.shape[1] == 3
    check = two_trials(plan, c)
    verify(c, plan)
    verify(c, check)
    assert check.W.shape[1] == 2
    assert_allclose(
        [a["rho"], a["sigma"], a["risk"]],
        [1.62799143749, 2.12292628205, 0.0460616128133],
        rtol=1e-10,
    )
    assert 0 < 1 - plan.lower / c.risk(check.W) < 5e-8
    role, theta = a["c"], a["theta"]
    assert np.count_nonzero((role > 0) & (role < 1)) == 9
    assert np.count_nonzero(role == 0) == 11
    assert (plan.W[role == 0] == 0).all()
    assert_allclose(theta.sum(), 8, atol=1e-11)
    tie = (theta > 1e-8) & (theta < 1 - 1e-8)
    expense = c.extra * np.sum(plan.W**2, axis=1)
    assert tie.sum() == 20 and expense[~tie].max() < expense[tie].min()
    assert_allclose(expense[tie], 0.0019215988305, rtol=1e-9, atol=0)
    case = instance(16, 4, 96023, "shuffled")
    plan, info = design(case)
    assert not info["closed"] and info["sdp_status"] == "optimal"
    assert plan.W.shape[1] == 2 and abs(info["gap"]) < 1e-7
    verify(case, plan)


if __name__ == "__main__":
    check_scalar()
    check_examples()
    print("Passed 128 threshold brackets, 12 cone comparisons and five physical examples.")
