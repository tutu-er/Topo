"""Recreate the two analytical examples and one many-meter allocation."""

import csv
from pathlib import Path

import numpy as np

from examples import case
from many import instance, optimize, screen, verify, write
from robust import design, risk
from strategies import _group_risk, patterns, two_group_bound, two_trial_witness

OUT = Path(__file__).resolve().parent / "results"


def switch():
    rc, _ = two_group_bound([1, 1, 9, 9])
    for ratio in np.unique(np.r_[np.linspace(1, 3, 201), rc, 4.0]):
        sd, price = case(4, ratio)
        ans = design(sd, price)
        B, C = (risk(p.W, sd) for p in patterns(price, 5.0))
        uniform = design(np.full(4, np.sqrt(5.0)), price, mode="mean")
        narrow = _group_risk(np.array([4.7, 4.9, 5.1, 5.3]), 1.0, 2, 1 / ratio)
        assert abs(_group_risk(sd**2, 1.0, 2, 1 / ratio) - ans.lower) < 1e-11
        assert uniform.lower - 1e-11 <= narrow <= ans.lower + 1e-11
        yield dict(
            price=ratio,
            B=B,
            C=C,
            optimum=risk(ans.W, sd),
            gain=100 * (1 - risk(ans.W, sd) / min(B, C)),
            narrow_gain=100 * (1 - narrow / min(B, C)),
            uniform_gain=100 * (1 - uniform.lower / min(B, C)),
        )


def exposure():
    """Rows are in increasing price order. No fitted or selected seed."""
    problem = instance(32, 8, 96020, "shuffled")
    joint, meta = optimize(problem)
    pair, prefix, menu, mean = screen(problem)
    assert menu.method == prefix.method and meta["gap"] < 1e-7
    assert abs(problem.risk(mean.W, True) - mean.lower) < 1e-9
    for plan, method in zip([mean, pair, prefix, joint], ["mean", "pair", "prefix", "joint"]):
        verify(problem, plan)
        for i, (u, w) in enumerate(zip(plan.U, plan.W)):
            data = dict(
                method=method,
                meter=i + 1,
                price=problem.price[i],
                base=problem.base[i],
                extra=problem.extra[i],
                charge=problem.price[i] * (u @ u),
                power=w @ w,
                exposure=problem.extra[i] * (w @ w),
                A=problem.risk(plan.W, True),
                R=problem.risk(plan.W),
            )
            for j in range(3):
                data[f"u{j + 1}"] = u[j] if j < len(u) else 0.0
                data[f"w{j + 1}"] = w[j] if j < len(w) else 0.0
            yield data


def small_checks():
    """Independent of the sampled plotting grid."""
    r, peak = two_group_bound([1, 1, 9, 9])
    three = design([1, 1, 3, 3], [2, 2, 2, 1])
    bound = 1 - three.lower / risk(two_trial_witness().W, [1, 1, 3, 3])
    return r, peak, bound


def records(name):
    with (OUT / f"{name}.csv").open(encoding="utf8") as f:
        return list(csv.DictReader(f))


def generate():
    write(OUT / "patterns.csv", list(switch()))
    write(OUT / "exposure.csv", list(exposure()))


if __name__ == "__main__":
    generate()
    print("Crossover, maximum two-pattern saving, third-trial limit:", small_checks())
