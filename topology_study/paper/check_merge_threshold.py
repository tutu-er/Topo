"""Check the merger threshold and the strict 11-meter example in procedure.tex.

From topology_study:
  python -B paper/check_merge_threshold.py

No files, identification run or optimisation service. The rational check
enumerates union compositions. The second check constructs a centred
linear data set, estimates the scale with the study Model, and computes
bounded scores from both physical columns and the model's Gram matrix.
"""

from fractions import Fraction as Q
import itertools
import math

import numpy as np
from scipy.linalg import helmert
from scipy.optimize import lsq_linear

from check_cabinet_derivations import ordered, singles, kept
from ptid.method.model import BOUND, Model


def fractions(d, k, r, eta):
    def ell(s):
        return 1+eta*s

    def t(s):
        return Q(s*(s-1), ell(s)*ell(1))

    def p(s):
        return t(s)/t(d)

    def gram(s, b, j):
        return (p(j) - p(s)*p(b)
                + eta*j*(s-j)*(b-j)/(t(d)*ell(s)*ell(b)*ell(j)))

    def gain(part, after=False):
        s = sum(part)
        xy = sum(gram(s, k, j) for j in part[:-1])
        xx = gram(s, s, s)
        if after:
            cross = gram(s, r*k, sum(part[:-1]))
            yy = gram(r*k, r*k, r*k)
            xx -= cross**2/yy
            xy -= cross*r*gram(r*k, k, k)/yy
        assert xx > 0
        return max(xy, 0)**2/xx

    cap = d-k*r
    parts = itertools.product(*([range(k+1)]*r), range(cap+1))
    raw = {z: gain(z) for z in parts if 2 <= sum(z) < d}
    best = max(raw.values())
    winners = [z for z, g in raw.items() if g == best]
    assert all(z[-1] == 0 and all(x in (0, k) for x in z[:-1]) for z in winners)
    score = lambda j: (p(k)**2 * (j-r*p(j*k))**2)/(p(j*k)*(1-p(j*k)))
    for z in winners:
        assert best == score(sum(z)//k)
    if r == 2 and d > 2*k:
        match = 4*p(k)*(1-p(k))-p(2*k)
        assert (2*k in {sum(z) for z in winners}) == (match >= 0)
        assert (k in {sum(z) for z in winners}) == (match <= 0)
        a = eta*k
        a0 = Q(k*(k-1), d*(d-1))
        a1 = Q(2*k-1, 2*(k-1))
        poly = (1+a-a0*(1+eta*d))*(1+2*a)-a1*(1+a)**2
        assert match == 4*p(k)*poly / ((1+a)*(1+2*a))
    if (d, k, r, eta) != (11, 4, 2, Q(1, 4)):
        return len(raw)
    after = {z: gain(z, True) for z in raw if z != (4, 4, 0)
             and (z[-1] == 0 or sum(z[:2]) in (0, 8))}
    joint = 2*p(k)*(1-2*p(k))
    assert p(k) == Q(9,44) and p(2*k) == Q(7,11)
    assert winners == [(4, 4, 0)] and best == Q(81,847)
    assert sorted(raw.values())[-2] == Q(1521,16940)
    assert max(after.values()) == Q(225,5852)
    assert joint == Q(117,484) and joint-best == Q(45,308)
    assert joint > 2*best and joint-best > Q(2,20) > 2*max(after.values())
    print("Rational gains by size, before and after the merger")
    for s in range(2, d):
        print(s, *(max((x for z, x in tab.items() if sum(z) == s), default=None) for tab in (raw, after)))
    return len(raw)


def heterogeneous(kids, outside, eta, theta, coupling):
    """Exhaust arbitrary cabinet sizes, 2D impedances and a rank-one direction."""
    d = sum(kids)+outside

    def ell(s):
        return 1+eta*s

    def t(s):
        return Q(s*(s-1), ell(1)*ell(s))

    mass = [t(u)/t(d) for u in range(d+1)]

    def dot(x, y):
        return x[0]*y[0]+x[1]*y[1]+coupling*(x[0]*y[1]+x[1]*y[0])

    def score(part):
        s = sum(part)
        x = [Q(0), Q(0)]
        for w, k, a in zip(part[:-1], kids, theta):
            h = mass[w]+eta*w*(s-w)*(k-w)/(t(d)*ell(s)*ell(k)*ell(w))
            f = (w*(w-1)+eta*w*(s-1)*(k-1)/ell(1))/(t(d)*ell(s)*ell(k))
            assert f == h
            z = (f-mass[k]*mass[s])*ell(k)
            for j in (0, 1):
                x[j] += z*a[j]
        # Interior if feasible. The nonnegative axes also cover rank one.
        val = max(dot(x, [1, 0]), dot(x, [0, 1]), 0)**2
        if min(x) >= 0:
            val = max(val, dot(x, x))
        return val/(mass[s]*(1-mass[s]))

    rows = itertools.product(*(range(k+1) for k in (*kids, outside)))
    raw = {z:score(z) for z in rows if 2 <= sum(z) < d}
    best = max(raw.values())
    winners = [z for z,g in raw.items() if g == best]
    assert best > 0 and all(z[-1]==0 for z in winners)
    assert all(u in (0,k) for z in winners for u,k in zip(z,kids))
    return len(raw)


def measured_check():
    n, hours = 11, 192
    v = frozenset(range(n))
    a, b = frozenset(range(4)), frozenset(range(4, 8))
    x = a | b
    base = ordered(singles(v) | {v})
    beta = math.log(n*hours)-1.96
    unit = 20.*beta
    gram = np.kron(np.eye(n) + 1./3., np.eye(2))
    # An orthonormal time basis perpendicular to the constant.
    directions = helmert(hours).T
    u = directions[:, :2*n] @ np.linalg.cholesky(gram).T
    assert np.max(abs(u.T@u-gram)) < 1e-10
    p, q = u[:, ::2], u[:, 1::2]
    theta = 1.e-5
    t = n*(n-1)/((1+n/4.)*(1+1/4.))
    sigma2 = 2*t*2*(2*theta)**2/unit
    dof = (hours-1)*n - n*(n+1)
    contrast = np.eye(n)[0]-np.eye(n)[1]
    e = np.outer(directions[:, 2*n], contrast) * math.sqrt(dof*sigma2/2.)
    raw = e.copy()
    for g in base+[a,b]:
        meters = sorted(g)
        imp = theta if g in (a,b) else 10.*theta
        raw[:, meters] += 2.*imp*(p[:, meters]+q[:, meters]).sum(1, keepdims=True)
    # Offsets do not change the centred drop. Force the measured fourth
    # moment at each customer to equal the substation fourth moment.
    vsq = np.sqrt(1.-(raw**2).mean(0))[None, :]-raw
    assert (vsq > 0.).all() and max(abs((vsq**2).mean(0)-1.)) < 1e-12
    model = Model(p, q, 1.-vsq, np.ones(hours))
    assert model.p_s == 2 and abs(model.gamma-(1.-1./math.sqrt(12))) < 1e-12
    assert abs(model.sigma2/sigma2-1.) < 1e-9
    y = model.Yt.ravel()/math.sqrt(sigma2)
    worst_gap = worst_gram = 0.

    def fitted(groups):
        nonlocal worst_gap, worst_gram
        family = base+list(groups)
        z = np.zeros((len(family), n))
        for j, g in enumerate(family):
            z[j, list(g)] = 1.
        w = z-model.gamma*z.mean(1, keepdims=True)
        design = np.column_stack([
            (2*(f@z.T)[:,None,:] * w.T[None,:,:]).reshape(hours*n, -1)
            for f in (p,q)])/math.sqrt(sigma2)
        size = np.linalg.norm(design, axis=0)
        fit = lsq_linear(design/size, y, bounds=(0., BOUND*size), method="bvls", tol=1e-13)
        assert fit.success
        coeff = np.clip(fit.x/size, 0., BOUND)
        res = y-design@coeff
        gain = design.T@res
        gap = np.maximum(0., gain).sum()*BOUND - coeff@gain
        score = .5*(res@res)
        g, b0 = model.gram(family)
        second = .5*(model.yy - 2.*b0@coeff + coeff@g@coeff)
        worst_gap = max(worst_gap, gap)
        worst_gram = max(worst_gram, abs(score-second))
        return score

    singles_raw, inside_raw = {}, {}
    r0 = fitted([])
    merged = fitted([x])
    for s in range(2,n):
        for members in itertools.combinations(range(n),s):
            g = frozenset(members)
            singles_raw[g] = (r0-fitted([g]))/unit
            if g < x or x < g or not x & g:
                inside_raw[g] = (merged-fitted([x,g]))/unit
    assert len(singles_raw) == 2035 and len(inside_raw) == 256
    assert max(singles_raw, key=singles_raw.get) == x
    assert abs(singles_raw[x]-81/847) < 1e-8
    assert abs(sorted(singles_raw.values())[-2]-1521/16940) < 1e-8
    assert abs(max(inside_raw.values())-225/5852) < 1e-8
    paid = beta+.5*math.log(2035) + 5e-8*n*hours
    assert unit*singles_raw[x] > paid and unit*max(inside_raw.values()) < beta
    both = fitted([a,b])
    three = fitted([x,a,b])
    assert abs(both-three) < 1e-7 and abs(both-.5*dof) < 1e-7
    assert abs((merged-three)/unit-45/308) < 1e-8
    assert abs((r0-both)/unit-117/484) < 1e-8
    assert worst_gap < 1.e-4 and worst_gram < 1.e-5
    truth = frozenset({a,b})
    assert kept({x},truth,v) == kept({x,a,b},truth,v) == 7
    print("Direct bounded fits", len(singles_raw), len(inside_raw), "scale", model.sigma2,
          "largest gradient gap", worst_gap, "largest objective difference", worst_gram)
    print("Observed gain units", unit, "first price", paid, "first gain", r0-merged,
          "best next", unit*max(inside_raw.values()), "short price", beta,
          "pair gain", r0-both, "after merger", merged-three)


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    checks = [fractions(d,k,r,eta)
              for r in (2,3,4) for k in (2,3,4) for d in (k*r, k*r+1, k*r+3, k*r+7)
              for eta in (Q(0), Q(1,10), Q(1,4), Q(1), Q(3))]
    print(len(checks), "designs", sum(checks), "composition classes")
    varied = [heterogeneous(kids, outside, eta, theta, coupling)
              for kids in [(2,3), (2,4,3), (4,2,3,2)] for outside in (0, 2, 5)
              for eta in (Q(0), Q(1,7), Q(2))
              for theta in ([(1,0),(0,1),(1,2),(0,3)], [(2,1),(4,3),(1,0),(1,1)])
              for coupling in (Q(0), Q(2,5), Q(1))]
    print(len(varied), "heterogeneous designs", sum(varied), "composition classes")
    measured_check()


if __name__ == "__main__":
    main()
