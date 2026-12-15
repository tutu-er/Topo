"""Check the joint recovery law against direct fits on small analytic designs.

Run with Python, NumPy and SciPy. No feeder inputs, solver or saved estimates.
The direct check builds the voltage columns, removes the old lines by SVD,
and fits the proposed groups by nonnegative least squares. The second
calculation uses only masses of groups and the formula for the common shift.
"""

from __future__ import annotations

from itertools import combinations
import math

import numpy as np
from scipy.linalg import helmert
from scipy.optimize import nnls


def families(d, k):
    """Every unordered family of k nontrivial, proper disjoint unions."""
    whole = (1 << d) - 1

    def visit(last, free, prefix):
        left = k - len(prefix)
        if not left:
            yield prefix
            return
        if free.bit_count() < 2*left:
            return
        s = free
        while s > last:
            if s != whole and s.bit_count() >= 2:
                yield from visit(s, free ^ s, prefix+(s,))
            s = (s-1) & free
    yield from visit(0, whole, ())


def inner_projection(x, gram):
    """Return the two-dimensional nonnegative projection in the profile metric."""
    if np.linalg.det(gram) < 1e-12:
        return np.array([max(float(gram[0] @ x)/gram[0, 0], 0.), 0.])
    if x.min() >= 0.:
        return x
    t = np.maximum(0., gram@x / np.diag(gram))
    return np.eye(2)[np.argmax(t*t*np.diag(gram))] * t


def check(sizes, groups, gram, impedance, common, power):
    d, n = len(sizes), sum(sizes)
    whole = (1 << d) - 1
    masks = np.arange(1 << d)
    meters = np.repeat(np.arange(d), sizes)
    sets = ((masks[:, None] >> meters) & 1).astype(float)
    truth = [sum(1 << j for j in indices) for indices in groups]
    r = len(truth)
    assert all(not a & b for a, b in combinations(truth, 2))
    assert np.all(gram >= 0) and 0. <= power <= common < 1./n
    # The columns of flow have zero mean and the specified Gram.
    sigma = np.kron(np.eye(n)+power, gram)
    val, vec = np.linalg.eigh(sigma)
    use = val > 1e-11
    flow = helmert(use.sum()+1).T @ (np.sqrt(val[use])[:, None]*vec[:, use].T)
    assert np.max(abs(flow.T@flow - sigma)) < 1e-10
    flow = flow.reshape(len(flow), n, 2)
    weight = np.linalg.cholesky(np.eye(n) - common).T

    def response(z):
        p = np.einsum("tik,i->tk", flow, z)
        return (2*p[:, None, :] * (weight@z)[None, :, None]).reshape(-1, 2)

    # Old tree contains the whole junction, stems and individual meters.
    initial = np.vstack([sets[whole], sets[1 << np.arange(d)], np.eye(n)])
    old = np.hstack([response(z) for z in initial])
    basis, s, _ = np.linalg.svd(old, full_matrices=False)
    basis = basis[:, s > 1e-10]
    all_columns = np.hstack([response(z) for z in sets])
    cols = all_columns - basis @ (basis.T @ all_columns)
    b = cols.reshape(len(cols), -1, 2)[:, truth, :].reshape(len(cols), -1) @ impedance.ravel()
    before = .5*float(b@b)
    delta = common-power
    length = sets.sum(1)
    ell = 1.-delta*length
    w = np.array(sizes, dtype=float)
    t = length**2/ell - ((masks[:, None] >> np.arange(d)) & 1) @ (w**2/(1.-delta*w))
    p = np.maximum(t/t[whole], 0.)
    p[np.bitwise_count(masks) < 2] = 0.
    mass = p[truth]
    a = impedance*ell[truth, None]
    mean = mass @ a
    wrong = [s for s in masks if 2 <= int(s).bit_count() < d and s not in truth]
    u = p[np.array(wrong)[:, None] & truth]
    eps = 1.-((u/mass) * np.sqrt(u/p[wrong, None])).sum(1).max()
    assert 0. < eps <= 1.
    equal = np.max(abs(a-a[0])) < 1e-10
    split = int(np.linalg.det(gram) < 1e-12)
    previous, count = 0., 0
    values = []
    tight = math.inf
    for k in range(1, r+1):
        best, false = 0., previous
        for family in families(d, k):
            x = np.hstack([cols[:, 2*s:2*s+2-split] for s in family])
            sol, norm = nnls(x, b)
            grad = x.T@(x@sol-b)
            assert grad.min() > -2e-8 and abs(grad@sol) < 2e-8
            gain = before - .5*norm**2
            count += 1
            if any(s not in truth for s in family):
                false = max(false, gain)
                continue
            true_ids = [truth.index(s) for s in family]
            beta = sol.reshape(k, 2-split)*ell[list(family), None]
            beta = np.pad(beta, ((0, 0), (0, split)))
            z = mass[true_ids] @ beta
            h = np.array([inner_projection(v-mean+z, gram) for v in a])
            weights = mass * ((h@gram)*h).sum(1)
            val = 2.*t[whole]*(weights[true_ids].sum() - z@gram@z)
            assert abs(val-gain) < 1e-7
            if gain > best:
                best, chosen, chosen_ids = gain, weights, true_ids
        # The common shift of an optimal true family must select top-k weights.
        assert abs(np.sort(chosen)[-k:].sum()-chosen[chosen_ids].sum()) < 1e-8
        assert best > previous + 1e-8
        assert best-false >= eps*(best-previous) - 1e-8
        tight = min(tight, (best-false)/(best-previous))
        if equal:
            pk = np.sort(mass)[-k:].sum()
            predicted = 2.*t[whole]*(a[0]@gram@a[0])*(1.-mass.sum())**2*pk/(1.-pk)
            assert abs(predicted-best) < 1e-7
        values.append(best)
        previous = best
    assert abs(previous-before) < 1e-7
    if equal and np.ptp(mass) < 1e-10:
        assert np.all(np.diff(np.diff([0.]+values)) > 0.)
    print("sizes", sizes, "families", count, "best", np.round(values, 6),
          "row deficit", round(eps, 6), "smallest loss ratio", round(tight, 6))
    return count


def main():
    if not __debug__:
        raise RuntimeError("Use the default interpreter with checks enabled")
    pairs = [(0, 1), (2, 3), (4, 5)]
    variant = [(0, 1, 2), (3, 4), (5, 6)]
    gram = np.array([[1., .4], [.4, .7]])
    collinear = np.array([[1., .5], [.5, .25]])
    same = np.tile([.7, .3], (3, 1))
    diff = np.array([[.005, 2.], [1.5, .001], [.11, .15]])
    sizes = [1, 3, 2, 1, 4, 2, 1, 2]
    levels = np.array([sum(sizes[i] for i in g) for g in variant])
    result = [
        check([1]*7, pairs, gram, same, 0., 0.),
        check([2]*7, pairs, collinear, diff, .04, .01),
        check(sizes, variant, gram, diff, .057, .014),
        check(sizes, variant, gram, same/(1.-.03*levels[:, None]), .04, .01),
        check(sizes, variant, np.eye(2), diff, .03, .03),
    ]
    print("All checks passed for", sum(result), "families across", len(result), "designs")


if __name__ == "__main__":
    main()
