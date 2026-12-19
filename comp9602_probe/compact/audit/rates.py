"""Independent checks on two trials from the cone, including failed closure.

Run after comparison.py. No SDP needed. Rates in the CSV are percentages.
"""

from pathlib import Path

import numpy as np
from numpy.testing import assert_allclose

from allocation import Experiment
from evidence import records
from many import instance, verify, write
from roles import direct_two, thresholds


def check(case):
    a = thresholds(case)
    plan, delta = direct_two(case, a)
    assert plan.W.shape[1] <= 2
    verify(case, plan)
    p = 1 / case.price
    H, D, c, q, rho = (a[x] for x in ("H", "D", "c", "q", "rho"))
    K = H - p[c == 0].sum() + rho * D - p @ c
    L, V = plan.lower, case.risk(plan.W)
    gap = 1 - L / V
    loss = K * delta**2 / (1 + case.g * rho * (D * delta) ** 2)
    err = abs(gap - loss)
    assert K >= -1e-9 * H and K <= 2 * H * (1 + 1e-9)
    assert_allclose(L * rho * D**2, 1, rtol=1e-9)
    assert err < 1e-9 and gap >= -1e-10
    # The smallest q in the cone gives a sharper numerical bound.
    a_priori = case.k / np.max(case.base + case.extra)
    d0 = a_priori / (1 + np.sqrt(1 + case.g * a_priori))
    assert D >= d0 * (1 - 1e-10)
    ell = np.sqrt(c * (1 - c) / H) / (D * q)
    assert abs(delta) <= ell.max() + 1e-12
    rates = [
        gap,
        2 * H * ell.max() ** 2,
        0.5 / (D * q.min()) ** 2,
        0.5 / (d0 * case.base.min()) ** 2,
    ]
    assert np.all(np.diff(rates) >= -1e-9)
    return dict(
        lower=L,
        greedy=V,
        greedy_mean=case.risk(plan.W, True),
        delta=delta,
        formula_error=err,
        greedy_gap=100 * gap,
        longest_bound=100 * rates[1],
        precision_bound=100 * rates[2],
        prior_bound=100 * rates[3],
    )


def family():
    for k in (4, 8, 16, 32, 64, 128, 512, 4096):
        v = np.ones(k)
        for n in {1, k // 4}:
            # Symmetry makes one reader count sufficient for each subset size.
            j = np.arange(1, k)
            V = (1 / n + (j + 4 * np.minimum(j, k // 4)) / j**2) / (k - j)
            case = Experiment(v, v, n, v * 4, k // 4)
            row = check(case)
            exact = (np.sqrt(2) + np.sqrt(2 + k / n)) ** 2
            assert_allclose(row["lower"] * k**2, exact, rtol=1e-10)
            assert_allclose(row["greedy"] * k**2, exact, rtol=1e-10)
            if n == k // 4:
                assert V.argmin() + 1 == k // 2
                assert_allclose(V.min() * k**2, 20)
                assert_allclose(1 - row["lower"] / V.min(), (3 - np.sqrt(3)) / 5)
            # A one-trial estimate from the m most expensive readers.
            assert np.all(1 - row["lower"] / V.min() <= j / k + n * 5 / j)
    c = Experiment([2, 1], [1, 1], 1, [8, 8], 1)
    assert 15.7 < check(c)["greedy_gap"] < 15.8


def main():
    family()
    rows = []
    for ref in records("comparison"):
        if ref["family"] == "list":
            continue
        labels = dict(k=int(ref["k"]), n=int(ref["n"]), seed=int(ref["seed"]), family=ref["family"])
        case = instance(**labels)
        row = check(case)
        L, V = row["lower"], row["greedy"]
        L1, U1 = float(ref["one_lower"]), float(ref["one"])
        lo, hi = (V - L) / L1, 1 - V / L1
        for j in (1, 2, 5):
            if ref["fee" + str(j)] == "two":
                assert lo <= j / 100 <= hi
            else:
                assert j / 100 >= 1 - L / U1
        assert 100 * lo < 0.2
        rows.append(
            dict(
                **labels,
                **row,
                fee_two_from=100 * lo,
                fee_two_until=100 * hi,
                fee2=ref["fee2"],
                sdp=ref["sdp"],
            )
        )
    assert len(rows) == 160
    assert max(r["greedy_gap"] for r in rows) < 0.189
    write(Path(__file__).parents[1] / "results" / "rates.csv", rows)
    for label, sample in (("all", rows), ("fallback", [r for r in rows if r["sdp"] != "unused"])):
        print(
            label,
            len(sample),
            "largest greedy bound (%)",
            max(r["greedy_gap"] for r in sample),
            "largest loss error",
            max(r["formula_error"] for r in sample),
        )


if __name__ == "__main__":
    main()
