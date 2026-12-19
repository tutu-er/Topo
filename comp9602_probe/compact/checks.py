"""NumPy checks using actual trials. Run with python checks.py."""

from itertools import combinations, permutations

import numpy as np
from numpy.testing import assert_allclose

from examples import BREAK, capped, case, compare, face, frontier
from robust import _chain, design, risk, sorted_bound
from strategies import BETA, patterns, two_group_bound, two_trial_witness


def one_trial(sd, price, n=1, known=False):
    """Small-case enumeration. Unused meters can always join the movers."""
    v, p = np.asarray(sd) ** 2, 1 / np.asarray(price)
    best = np.inf
    for j in range(1, len(p)):
        for idx in combinations(range(len(p)), j):
            read = list(idx)
            noise = 1 / (1 / v[read]).sum() if known else np.sort(v)[-j:].sum() / j**2
            best = min(best, (1 / n + noise) / (p.sum() - p[read].sum()))
    return best


def check(plan, sd, price, n, mode, tol=3e-10):
    U, W, method, lower = plan
    k, T = U.shape
    # For a mean tie with odd k the balanced minimizer can need a third trial.
    assert W.shape == (k, T) and T <= (2 if mode == "known" else 3)
    assert_allclose((U**2).sum(axis=1) @ price, 1, atol=1e-11, rtol=0)
    assert_allclose(np.diag(W @ U.T), 0, atol=1e-11)
    assert_allclose((W @ U.T).sum(), 1, atol=1e-11, rtol=0)
    # Include the upstream shift and all n raw reference channels explicitly.
    raw = np.vstack((W, np.tile(-W.sum(axis=0) / n, (n, 1))))
    for h in (0, 1, 4):
        signal = np.zeros_like(raw)
        signal[:k] = (h + np.diag(np.arange(k) * 0.71 - 2.3)) @ U
        signal += np.arange(1, T + 1) * 3.14
        assert_allclose((raw * signal).sum(), h, atol=1e-11, rtol=0)
    scenarios = [sd] if mode == "known" else set(permutations(sd))
    values = [np.r_[np.asarray(s) ** 2, np.ones(n)] @ (raw**2).sum(axis=1) for s in scenarios]
    val = np.mean(values) if mode == "mean" else max(values)
    assert_allclose(val, risk(W, sd, n, mode), rtol=1e-11)
    assert_allclose(val, lower, rtol=tol, err_msg=method)
    return val


def pattern_checks():
    # Same sharp constant for several sizes, even with all caps distinct.
    for k in (4, 8, 16, 32, 64, 128):
        v = np.linspace(1, 9, k)
        n = k // 4
        rc, peak = two_group_bound(v, n)
        assert_allclose([rc, peak], [1.606887406189019, 0.040432783003944], atol=1e-13)
        # Past the crossing monotonicity suffices. Large non-closing or
        # non-majorized cases are checked with the scalable cone program.
        for r in (1, 1.1, rc, 2):
            price = np.repeat([r, 1.0], k // 2)
            B, C = [risk(x.W, np.sqrt(v), n) for x in patterns(price, v.mean(), n)]
            best = design(np.sqrt(v), price, n)
            saving = 1 - risk(best.W, np.sqrt(v), n) / min(B, C)
            assert -1e-11 <= saving <= peak + 1e-11
            if r == rc:
                assert_allclose(B, C, atol=1e-12)
                assert_allclose(saving, peak, atol=1e-12)
    # Ten homes, same average, nearly homogeneous but distinct caps.
    v = np.array([4.7, 4.9, 5.1, 5.3])
    _, narrow = two_group_bound(v)
    assert_allclose(narrow, 0.14790352883249, atol=1e-13)
    assert_allclose(two_group_bound(np.full(4, 5.0))[1], BETA**2, atol=1e-13)
    assert np.isinf(two_group_bound(np.full(4, 0.02))[0])
    price = np.array([2.0, 2.0, 1.0, 1.0])
    pair = min(risk(p.W, np.sqrt(v)) for p in patterns(price, v.mean()))
    assert 1 - one_trial(np.sqrt(v), price) / pair > 0.147
    # A sequence approaching the sharp general factor from below.
    for k in (4, 5, 8, 11, 64, 256):
        price = np.r_[1.0, np.full(k - 1, k**3)]
        candidates = list(patterns(price, float(k**2)))
        simple = min(risk(p.W, np.full(k, k)) for p in candidates)
        assert simple / (1 + k**2 / (k - 1)) <= 1 + np.sqrt(2)
        if k == 256:
            assert simple / (1 + k**2 / (k - 1)) > 2.39
        for plan in candidates:
            assert_allclose(np.sum(plan.U**2 * price[:, None]), 1, atol=1e-11)
            assert_allclose((plan.W * plan.U).sum(axis=1), 0, atol=1e-11)
    witness = two_trial_witness()
    val = risk(witness.W, [1, 1, 3, 3])
    check(witness._replace(lower=val), [1, 1, 3, 3], [2, 2, 2, 1], 1, "robust")
    r3 = design([1, 1, 3, 3], [2, 2, 2, 1]).lower
    assert 0.00712881 < 1 - r3 / val < 0.00712882
    refined = two_trial_witness(refined=True)
    val = risk(refined.W, [1, 1, 3, 3])
    check(refined._replace(lower=val), [1, 1, 3, 3], [2, 2, 2, 1], 1, "robust")
    assert 0.00626856 < 1 - r3 / val < 0.00626857
    triple = design(np.sqrt([1 / 3, 1 / 3, 7 / 3]))
    assert_allclose(triple.lower, 1.0, atol=1e-13)
    assert triple.W.shape == (3, 3)
    varied = design(np.sqrt([1 / 6, 1 / 2, 7 / 3]), [1, 1.001, 1.002])
    assert varied.lower <= 1.002 and 1 - 1.002 / 1.01 > 0.00792
    assert_allclose(BETA, np.sqrt(2) - 1)
    print("Two-pattern bound, exclusions, size limit and both two-trial witnesses passed.")


def main():
    pattern_checks()
    count = 0
    for k in (2, 4):
        for price_ratio in (1, 1.1, 2, 3, 4, 6):
            price = np.repeat([price_ratio, 1.0], k // 2)
            for tau in (1, 2, 3, 4):
                sd = np.repeat([1.0, tau], k // 2)
                for mode in ("known", "mean", "robust"):
                    plan = design(sd, price, mode=mode)
                    value = check(plan, sd, price, 1, mode)
                    ref = np.full(k, np.sqrt(np.mean(sd**2))) if mode == "mean" else sd
                    assert value <= one_trial(ref, price, known=(mode == "known")) + 1e-9
                    count += 1

    # The sharp 4.81% ceiling and three counterexamples outside its assumptions.
    sharp = (2 * np.sqrt(2) + np.sqrt(3)) ** -2
    for v, price, n, saving in [
        ([1, 1, 9, 9, 9], [1] * 5, 1, sharp),
        ([1, 2, 2], [1, 2, 2], 1, (2 - np.sqrt(3)) / 4),
        ([1, 1, 1, 1], [1] * 4, 2, (2 - np.sqrt(3)) / 4),
        ([1, 1], [1, 1], 1, (2 - np.sqrt(3)) / 4),
    ]:
        sd = np.sqrt(v)
        opt = check(design(sd, price, n, "known"), sd, price, n, "known")
        assert_allclose(1 - opt / one_trial(sd, price, n, True), saving, atol=1e-12)

    v = np.array([1, 1.44, 4, 9])
    floor, plan = sorted_bound(v, np.ones(4), 1)
    assert plan is None and floor < 2 / 3
    odd = design([1, 1, 3, 3], [2, 2, 2, 1])
    assert odd.U.shape[1] == 3
    check(odd, [1, 1, 3, 3], [2, 2, 2, 1], 1, "robust")
    tie = design([1, 2, 3], mode="mean")
    check(tie, [1, 2, 3], [1, 1, 1], 1, "mean")
    assert_allclose(risk(tie.W, [1, 2, 3]), tie.lower, rtol=1e-12)
    assert_allclose(design(np.full(3, np.sqrt(14 / 3)), mode="known").lower, tie.lower)
    sd, price = case(4)
    q = capped()
    assert_allclose(risk(q.W, sd, mode="mean"), 2, atol=1e-12)
    check(q, sd, price, 1, "robust")
    assert_allclose((1 - BREAK) * 2 + BREAK * q.lower, design(sd, price).lower, atol=1e-12)
    assert_allclose(risk(face(1.0).W, sd), 2.296420284889888, atol=1e-12)
    for k in (2, 4):
        pts = list(frontier(k))
        assert np.all(np.diff([p["avg"] for p in pts]) >= -1e-12)
        assert np.all(np.diff([p["worst"] for p in pts]) <= 1e-12)
    r = 1 + np.sqrt(2)
    data = compare(4, r, np.sqrt(4 * r - 1))
    assert_allclose(data["robust_worst"] / data["mean_avg"], r / 2, atol=1e-12)
    data = compare(4, 2, np.sqrt(15))
    assert_allclose(data["robust_worst"] / data["mean_avg"], 1.2, atol=1e-12)

    # Check the actual segment lengths at both endpoints and in the interior.
    rng = np.random.default_rng(21)
    for k in (1, 2, 3, 5, 8, 13, 50):
        p = rng.uniform(0.3, 2.0, k)
        m, M = max(2 * p.max() - p.sum(), 0), p.sum()
        assert _chain(p, M + 0.01) is None
        for target in (-M, m, (m + M) / 2, M):
            y = _chain(p, target)
            assert_allclose(np.linalg.norm(y, axis=1), p, atol=1e-10, rtol=1e-10)
            assert_allclose(y.sum(axis=0), [target, 0], atol=1e-12)

    for args in [([1],), ([1, -1],), ([1, 2], [0, 1]), ([1, 2], [1, 1], 0), ([1, 2], [1])]:
        try:
            design(*args)
        except ValueError:
            continue
        raise AssertionError(args)
    print(f"{count} direct plans, raw readings, sharp ceiling, exclusions and geometry passed.")


if __name__ == "__main__":
    main()
