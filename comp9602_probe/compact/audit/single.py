"""Cross-check the one-trial search by exhaustive enumeration, without its bounds."""

from itertools import product
from pathlib import Path

import numpy as np

from allocation import Experiment
from many import instance, verify, write
from single import single


def enumerate_sets(case):
    """All nontrivial masks. Solve each continuous subproblem using common breakpoints."""
    k, b, d, h = case.k, case.base, case.extra, case.count
    if k > 16:
        raise ValueError("Exhaustion is reserved for k<=16.")
    masks = np.asarray(list(product([False, True], repeat=k)), bool)[1:-1]
    if d is None:
        j = masks.sum(axis=1)
        D = j**2 / np.cumsum(np.sort(b)[::-1])[j - 1]
    else:
        # Interpolate the budget on the common list of all 2k breakpoints.
        # The resulting variance depends on the selected subset in each row.
        grid = np.unique(np.r_[b, b + d] / np.tile(np.sqrt(d), 2))
        fractions = np.clip((grid[:, None] * np.sqrt(d) - b) / d, 0.0, 1.0)
        used = masks @ fractions.T
        crossed = used >= h - 1e-12
        right = np.where(crossed.any(axis=1), crossed.argmax(axis=1), len(grid) - 1)
        left = np.maximum(right - 1, 0)
        row = np.arange(len(masks))
        gap = used[row, right] - used[row, left]
        amount = np.clip((h - used[row, left]) / np.maximum(gap, 1e-15), 0.0, 1.0)
        q = np.clip(
            (grid[left] + amount * (grid[right] - grid[left]))[:, None] * np.sqrt(d), b, b + d
        )
        q[masks.sum(axis=1) <= h] = b + d
        if h == 0:
            q[:] = b
        D = (masks / q).sum(axis=1)
    values = (case.g + 1 / D) / ((~masks) @ (1 / case.price))
    return values.min(), len(values)


def compare(case):
    exact, size = enumerate_sets(case)
    plan, info = single(case)
    verify(case, plan)
    actual = case.risk(plan.W)
    assert plan.lower <= exact * (1 + 1e-10) and exact <= actual * (1 + 1e-10)
    assert info["complete"] and info["gap"] < 1.01e-8
    short, stats = single(case, limit=3)
    assert short.lower <= exact * (1 + 1e-10)
    assert not stats["complete"] or stats["gap"] <= 1.01e-8
    return dict(
        sets=size,
        exact=exact,
        lower=plan.lower,
        upper=actual,
        error=abs(actual / exact - 1),
        short_lower=short.lower,
        **info,
    )


def run():
    rng = np.random.default_rng(923)
    for k in range(2, 11):
        for i in range(17):
            p, b, d = rng.integers(1, 10, (3, k)) if i % 2 else np.exp(rng.uniform(-2, 2, (3, k)))
            compare(Experiment(p, b, k // 2, d if i else None, i % (k + 1)))
    print("153 small exhaustive comparisons passed, including tied and fixed caps.")
    for n in (1, 4):
        for seed in range(96020, 96030):
            for family in ("aligned", "shuffled"):
                result = compare(instance(16, n, seed, family))
                yield dict(k=16, n=n, seed=seed, family=family, **result)


if __name__ == "__main__":
    rows = list(run())
    write(Path(__file__).with_suffix(".csv"), rows)
    print(
        len(rows),
        "full 16-meter enumerations. Largest relative error",
        max(x["error"] for x in rows),
    )
