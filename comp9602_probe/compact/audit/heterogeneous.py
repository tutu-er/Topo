"""Independent small Gram problems plus checks on the heterogeneous grid."""

import csv
from itertools import combinations, permutations
from pathlib import Path

import cvxpy as cp
import numpy as np

from allocation import Experiment, optimize
from many import instance, verify, write
from robust import design
from screen import screen
from strategies import _group_risk, fold, patterns, two_group_bound

HERE = Path(__file__).parent


def gram(case):
    """Independent unscaled Gram SDP, no projection or assumed reader ordering."""
    k = case.k
    Q = cp.Variable((2 * k, 2 * k), symmetric=True)
    X, Z, G = Q[:k, :k], Q[k:, :k], Q[k:, k:]
    constraints = [Q >> 0, cp.diag(X) @ case.price == 1, cp.diag(Z) == 0, cp.sum(Z) == 1]
    z = cp.diag(G)
    if k <= 6:
        if case.extra is None:
            caps = np.array(sorted(set(permutations(case.base))))
        else:
            caps = []
            for idx in combinations(range(k), case.count):
                q = case.base.copy()
                q[list(idx)] += case.extra[list(idx)]
                caps.append(q)
            caps = np.asarray(caps)
        cost = cp.max(caps @ z)
        source = "enumerated"
    elif case.extra is None:
        # LP dual of assignment, independent of the price ordering.
        x, y = cp.Variable(k), cp.Variable(k)
        constraints += [x[:, None] + y[None, :] >= z[:, None] @ case.base[None, :]]
        cost = cp.sum(x + y)
        source = "assignment"
    else:
        cost = case.base @ z + cp.sum_largest(cp.multiply(case.extra, z), case.count)
        source = "largest"
    model = cp.Problem(cp.Minimize(cost + case.g * cp.sum(G)), constraints)
    model.solve(solver="SCS", eps=2e-8, max_iters=100000)
    residual = max(float(np.max(c.violation())) for c in constraints)
    return source, model.value, model.status, model.solver_stats.num_iters, residual


def examples():
    for price in ([2, 1], [2, 2, 1, 1], [2, 2, 2, 1]):
        k = len(price)
        yield "old-list", Experiment(price, np.repeat([1, 9], k // 2))
        yield "old-budget", Experiment(price, np.ones(k), 1, np.full(k, 8.0), k // 2)
    rng = np.random.default_rng(9602)
    for k in (3, 4, 5, 6):
        for h in (-1, 0, 1, k // 2, k):
            price, v, extra = rng.uniform(1, 9, (3, k))
            yield "small", Experiment(price, v, 2, extra if h >= 0 else None, max(0, h))
    for seed in (96020, 96023):
        for n in (1, 4):
            for f in ("list", "aligned", "shuffled"):
                yield f"{f}-{seed}", instance(16, n, seed, f)


def independent():
    for name, case in examples():
        q, meta = optimize(case)
        verify(case, q)
        raw = np.vstack([q.W, np.tile(-q.W.sum(axis=0) / case.n, (case.n, 1))])
        response = np.vstack(
            [(2.3 + np.diag(np.arange(case.k))) @ q.U, np.zeros((case.n, q.U.shape[1]))]
        )
        response += np.arange(q.U.shape[1]) + 0.31
        np.testing.assert_allclose((raw * response).sum(), 2.3, atol=1e-10, rtol=0)
        source, ref, status, steps, res = gram(case)
        reread = case.risk(q.W)
        err = abs(reread - ref)
        assert meta["lower"] <= ref + 2e-6 and reread >= ref - 2e-6
        assert status == "optimal" and max(res, err) < 2e-6, (name, status, err, res)
        yield dict(
            case=name,
            k=case.k,
            n=case.n,
            count=case.count,
            path=meta["method"],
            trial_count=meta["trials"],
            achieved=reread,
            lower=meta["lower"],
            reference=ref,
            reference_model=source,
            scs_status=status,
            iterations=steps,
            residual=res,
            error=err,
        )


def cross_checks():
    for k in (4, 8, 16, 32, 64, 128, 256):
        v = np.linspace(1, 9, k)
        price = np.repeat([4.0, 1.0], k // 2)
        c = Experiment(price, v, k // 4)
        plan = design(np.sqrt(v), price, k // 4)
        verify(c, plan)
        assert abs(c.risk(plan.W) / plan.lower - 1) < 1e-6
    rng = np.random.default_rng(421)
    for k in (2, 3, 4, 5, 7, 10, 12, 20):
        for count in (-1, 0, 1, k // 2, k):
            price, b, extra = rng.uniform(1, 9, (3, k))
            c = Experiment(price, b, 1, None if count < 0 else extra, max(count, 0))
            plan, meta = optimize(c)
            check = screen(c)
            compressed = fold(plan, c.price)
            assert compressed.W.shape[1] <= 2
            for p in [plan, compressed, *check]:
                verify(c, p)
                assert c.risk(p.W) >= plan.lower * (1 - 1e-7)
            # Known caps at the two endpoints of the uncertainty budget.
            if count in (0, k):
                np.testing.assert_allclose(c.risk(plan.W), c.risk(plan.W, True), rtol=1e-10)
    # A non-closing two-meter cone must not pass as the optimum.
    six = Experiment([2, 1], [1, 9])
    cheap, stats = optimize(six, exact_fallback=False)
    assert stats["polygon_excess"] > 0 and stats["gap"] > 0.01
    assert cheap.lower < 7.2 and six.risk(cheap.W) >= 7.94
    full, stats = optimize(six)
    assert stats["sdp_status"] == "optimal" and abs(six.risk(full.W) - 7.94405319) < 1e-7
    # With a known clean row, both equal-length patterns can be arbitrarily poor.
    for m in (100, 1000, 10000):
        c = Experiment([1, 2, 3, 4], [1, m + 2, m + 3, m + 4], 1, [1, 2, 3, 4], 1)
        pair, _, _, _ = screen(c)
        assert c.risk(pair.W) >= 3 * m / (16 * np.sum(1 / c.price))
    print(
        "Large non-majorized lists, 40 general inputs, failed closure and clean-row bound passed."
    )


def two_groups():
    """Check the peak formula against the unsymmetrized solver."""
    rng = np.random.default_rng(1203)
    count = 0
    for k in (4, 6, 12):
        for chi in (0.8, 4, 35, 120):
            for spread in (0.0, 0.25, 0.95):
                v = 1 + rng.uniform(-spread, spread, k)
                v *= (k / chi) / v.mean()
                rc, peak = two_group_bound(v)
                ratios = sorted(set([1.23, min(rc, 1e7), 4.0]))
                for r in ratios:
                    price = np.repeat([r, 1.0], k // 2)
                    c = Experiment(price, v)
                    plan, _ = optimize(c)
                    value = _group_risk(v, 1.0, k // 2, 1 / r)
                    assert abs(c.risk(plan.W) / value - 1) < 1e-6
                    pair = min(c.risk(p.W) for p in patterns(price, v.mean()))
                    assert 1 - value / pair <= peak + 1e-10
                    if r == min(rc, 1e7):
                        assert abs(1 - value / pair - peak) < 2e-7
                    count += 1
    print(count, "two-group comparisons, including small spreads and infinite-ratio limits.")


def records():
    with (HERE.parent / "results" / "many.csv").open(encoding="utf8") as f:
        rows = list(csv.DictReader(f))
    assert len(rows) == len(set((r["family"], r["k"], r["n"], r["seed"]) for r in rows)) == 240
    for r in rows:
        c = instance(int(r["k"]), int(r["n"]), int(r["seed"]), r["family"])
        assert np.unique(c.price).size == np.unique(c.base).size == c.k
        if c.extra is not None:
            assert np.unique(c.extra).size == c.k
        assert abs(c.mean.mean() - 1.5 * c.price.mean()) < 1e-12
        assert r["cone_status"] == "optimal" and r["sdp_status"] in ("optimal", "unused")
        assert float(r["physical_residual"]) < 1e-10 and abs(float(r["relative_gap"])) < 1e-6
        assert float(r["menu"]) <= min(float(r["pair"]), float(r["one_prefix"])) + 1e-11
        assert float(r["saved_menu_upper"]) >= float(r["saved_menu"]) - 1e-7
        limit = 100 * (1 - float(r["lower"]) / float(r["folded"]))
        assert abs(limit - float(r["third_upper"])) < 1e-8 and -1e-6 < limit < 0.189
        assert float(r["folded_vs_menu"]) <= float(r["saved_menu_upper"]) + 1e-7
    print(len(rows), "price/cap alignments, objective brackets and record keys passed.")


if __name__ == "__main__":
    cross_checks()
    two_groups()
    rows = list(independent())
    write(HERE / "heterogeneous.csv", rows)
    print(
        len(rows),
        "Gram checks, max absolute error",
        max(r["error"] for r in rows),
        "max residual",
        max(r["residual"] for r in rows),
    )
    records()
