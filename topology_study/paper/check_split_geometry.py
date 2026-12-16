"""Algebraic checks for the signed-pair and split results in procedure.tex.

Run after check_residual_split.py from topology_study:
  python -B paper/check_split_geometry.py --data-root ROOT --spectral FILE --output new.json

The ideal calculations form the normal equations independently of the
closed formulas. The measured comparison reuses one archived fixed node.
"""

from __future__ import annotations

import argparse
from collections import Counter
import hashlib
from itertools import combinations, product
import json
from pathlib import Path

import numpy as np

from check_cabinet_derivations import children, initialise_inputs, tree
import check_fixed_scores as scores
from check_stopped_pairs import records
import check_residual_split as spectral


def model(w, c, omega, sides):
    """Work in the space of responses between children with sizes w."""
    n = len(w)
    z = np.ones(n)
    a = np.diag(w)-c*np.outer(w, w)
    b = np.diag(w)+omega*np.outer(w, w)
    x = sum(h*np.outer(mask, mask) for h, mask in sides)
    # Columns of current child supports are diagonal units. The parent is
    # the all-ones matrix. Eliminate them by their own normal equations.
    v = (a@z)*(b@z)
    k = np.block([[a*b, v[:, None]], [v[None, :], np.array([[(z@a@z)*(z@b@z)]])]])
    target = a@x@b
    coeff = np.linalg.solve(k, np.r_[np.diag(target), target.sum()])
    residual = a@(x-np.diag(coeff[:-1])-coeff[-1])@b
    assert np.max(np.abs(np.diag(residual))) < 1.e-6
    assert abs(residual.sum()) < 1.e-5
    observed = (residual+residual.T)/(2*np.outer(w, w))
    np.fill_diagonal(observed, 0.)
    t = observed@w
    slope = (c-omega)/(2.-(c-omega)*w.sum())
    adjusted = observed+slope*(t[:, None]+t[None, :])
    edge = np.triu_indices(n, 1)
    error = np.ptp((adjusted-x)[edge])
    assert error < 1.e-7
    return observed, x, error


def recover(a, start, second=0):
    """Two opposite pairs from three similarities. Return None for a conflict."""
    n = len(a)
    def value(i, j, k):
        return a[i, j]+a[i, k]-a[j, k]

    def far(i):
        return min(combinations([j for j in range(n) if j != i], 2), key=lambda p:value(i, *p))

    p, q = far(start)
    j, k = far((p, q)[second])
    if {p, q} & {j, k}:
        return None
    group = {p, q}
    for i in set(range(n))-{p, q, j, k}:
        if value(i, p, q)>value(i, j, k):
            group.add(i)
    if 0 in group:
        group = set(range(n))-group
    return tuple(sorted(group))


def block_checks():
    largest = 0.
    count = switches = 0
    for d in range(3, 23):
        for k in range(2, d):
            l = d-k
            flag = np.arange(d) < k
            for width in (1., 3.):
                w = np.full(d, width)
                c = 1./(w.sum()+1.)
                for omega in (0., c, .1/width+c, .5/width+c, 4./width+c):
                    s = (omega-c)*width
                    q = s/(1.+s)
                    for f, g in ((1., 0.), (1., 1.), (1., 9.), (2., .125)):
                        if l == 1 and g:
                            continue
                        a, _, err = model(w, c, omega, [(f, flag), (g, ~flag)])
                        t = ((k*(k-1)*f+l*(l-1)*g)*(1.+(d-1)*q))/(d*(d-1))
                        u = f*(1.+(k-1)*q)-t
                        v = g*(1.+(l-1)*q)-t
                        between = .5*(u+v-f-g)
                        prediction = np.full((d, d), between)
                        prediction[:k, :k] = u
                        prediction[k:, k:] = v
                        np.fill_diagonal(prediction, 0.)
                        err = max(err, np.max(np.abs(a-prediction)))
                        assert err < 1.e-7
                        largest = max(largest, err)
                        lam, vec = np.linalg.eigh(a)
                        assert lam[-1] > 0. and lam[-1]-lam[-2] > 1.e-7
                        x = vec[:, -1]
                        assert max(np.ptp(x[:k]), np.ptp(x[k:])) < 1.e-7
                        assert abs(x[0]-x[k]) > 1.e-6
                        if abs(between) > 1.e-7:
                            assert (x[0]*x[k] < 0.) == (between < 0.)
                        switches += int(between > 1.e-7)
                        count += 1
    return dict(blocks=count, same_sign=switches, largest=largest)


def exact_bounds():
    """Extremal perturbations for five children and the exact borderline collision."""
    truth = np.array([0, 0, 1, 1, 1], dtype=int)
    rival = np.array([0, 0, 0, 1, 1], dtype=int)
    def table(z):
        return -(z[:, None] != z[None, :]).astype(float)
    t = table(truth)
    r = table(rival)
    offset = np.array([-1., -1., 0., 1., 1.])/3.
    r += offset[:, None]+offset[None, :]
    i, j = np.triu_indices(5, 1)
    assert np.max(abs((t-r)[i, j])) < 2./3.+1.e-12
    halfway = .5*(t+r)
    assert all(abs(np.max(abs((a-halfway)[i, j]))-1./3.)<1.e-12 for a in (t, r))
    bias = np.array([-1.3, .8, 3., 1., -.1])
    samples = 0
    for signs in product((-1., 1.), repeat=10):
        a = t+bias[:, None]+bias[None, :]
        a[i, j] += np.array(signs)*(.999/3.)
        a[j, i] = a[i, j]
        for start in range(5):
            for second in (0, 1):
                assert recover(a, start, second) == (2, 3, 4)
                samples += 1
    return samples

def uneven():
    pos = 0
    worst = 0.
    for d in range(4, 25):
        for seq in (np.arange(d)%5+1, np.arange(d)[::-1]%7+1, 1+np.arange(d)):
            w = seq.astype(float)
            sides = [(1., np.arange(d)<2), (.7, np.arange(d)<d//2),
                     (1.2, np.arange(d)>=d//2)]
            c = 1./(w.sum()+1.)
            for om in (0., c*.5, c, 1., 5.):
                a, x, error = model(w, c, om, sides)
                pos += 1
                worst = max(worst, error)
    return pos, worst


def measured(f, xd, expected):
    inp, info, *_ = scores.measured(f, None, "passive", None)
    assert info["obs_sha256"] == expected["digest"]
    m = inp[0]
    v = frozenset(range(f.n))
    fixed = scores.check_last(xd, v)[0]
    parent = frozenset(xd["trace"]["root_swap"]["taken_out"])
    kids = children(fixed, v)[parent]
    d = len(kids)
    assert d == 16
    _, fr = scores.fit(*inp, fixed)
    z = np.array([[float(i in g) for i in range(m.n)] for g in kids])
    w = z-m.gamma*z.mean(1, keepdims=True)
    th = fr.theta.reshape(2, -1)[:, fr.family.index(parent)]
    flow = (m.Pt*th[0]+m.Qt*th[1])@z.T*(2./np.sqrt(m.sigma2))
    right = (fr.r.reshape(m.Yt.shape)@w.T).T@flow
    h = right+right.T
    np.fill_diagonal(h, 0.)
    size = z.sum(1)
    a = h/np.outer(size, size)
    lam, vec = np.linalg.eigh(h/np.sqrt(np.outer(size, size)))
    s = np.sign(vec[:, -1])
    s *= s[0]
    owner = tuple(np.flatnonzero(s < 0.))
    row = expected["tests"][expected["arms"]["XD"]]
    split, = [r for r in row["nodes"] if r["d"] == d]
    sides = frozenset(frozenset.union(*(g for g, b in zip(kids, s) if b == level))
                      for level in (-1., 1.))
    assert sides == tree(split["sides"])
    trials = [recover(a, i) for i in range(d)]
    hit = sum(t == owner for t in trials)
    other = sum(recover(a, i, 1) == owner for i in range(d))
    largest = Counter(trials).most_common(1)[0]
    # A single violated four-point ordering excludes every two-side
    # additive model at relative error strictly below one half.
    pside = list(np.flatnonzero(s > 0.))
    bad = min((a[i, j]+a[k, l]-max(a[i, k]+a[j, l], a[i, l]+a[j, k]), (i, j, k, l))
              for i, j in combinations(pside, 2) for k, l in combinations(owner, 2))
    assert bad[0] < 0.
    # Independent check of the signed quadratic certificate. Try every
    # distinct sign pattern up to reversal, including the trivial split.
    dual = np.diag(s*(h@s))-h
    gap = np.linalg.eigvalsh(dual)[1]
    alt = np.arange(1 << (d-1))
    signs = 1.-2*((alt[:, None] & (1 << np.arange(d))) > 0.)
    cut = .25*((signs@h*signs).sum(1)-h.sum())
    best = int(np.argmax(cut))
    assert np.array_equal(signs[best]*signs[best, 0], s)
    assert abs(cut[best]-split["cut"]) < 1.e-7
    changed = signs*s < 0.
    num = changed.sum(1)
    weight = changed@size
    loss = cut[best]-cut
    assert np.min(loss-gap*num*(d-num)/d)>-1.e-7
    ok = (num > 0) & (num < d)
    assert int(ok.sum()) == 32767
    radius = float(np.min(loss[ok]/(num[ok]*(d-num[ok]))))
    wr = float(np.min(loss[ok]/(weight[ok]*(len(parent)-weight[ok]))))
    return dict(gap=gap, raw=cut[best], next=float(np.partition(cut, -2)[-2]),
                paired_differences=int(np.sum(np.triu(h*np.outer(s, s), 1) < 0)),
                eta=radius, weighted_eta=wr, anchors=hit, other_anchor=other,
                most=largest[1], largest_size=sum(len(kids[i]) for i in largest[0]),
                violation=bad[0], representatives=[min(kids[i]) for i in bad[1]],
                entries=[min(g) for g in kids], signs=s.tolist(),
                amplitudes=(vec[:, -1]*np.sign(vec[0, -1])).tolist(), eigenvalues=lam.tolist(),
                sizes=size.tolist(), direct=h.tolist(), old=th.tolist(), gain=split["twice"])


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("data-root", "spectral", "output"):
        parser.add_argument("--"+key, type=Path, required=True)
    args = parser.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    initialise_inputs(args.data_root)
    prior = json.loads(args.spectral.read_bytes())
    assert prior["script_sha256"] == hashlib.sha256(Path(spectral.__file__).read_bytes()).hexdigest()
    (f, xd, _, _), = [row for row in records()
                     if row[0].hours == 192 and "M2p_1" in row[0].name and row[0].seed == 81]
    rec, = [r for r in prior["cases"] if r["case"] == "eight M2p_1 s81"]
    result = dict(equal=block_checks(), unequal=uneven(), sharp=exact_bounds(),
                  measured=measured(f, xd, rec), script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                  spectral_sha256=hashlib.sha256(args.spectral.read_bytes()).hexdigest())
    print(result["equal"], result["unequal"], result["sharp"])
    print({k:v for k, v in result["measured"].items() if k not in ("direct", "amplitudes", "eigenvalues")})
    with args.output.open("x", encoding="utf8") as out:
        json.dump(result, out, default=lambda v:v.item(), allow_nan=False)


if __name__ == "__main__":
    main()
