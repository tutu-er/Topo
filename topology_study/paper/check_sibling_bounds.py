"""Verify bounds on two disjoint line insertions at a fixed junction.

From topology_study with the same input files as check_fixed_scores.py:
  python -B paper/check_sibling_bounds.py --data-root ROOT --output new.json

This is a check of the recorded M2p_1 (81) eight-day comparisons. No
identification run, MIQP or new observations. Membership in the reference
is used for the synthetic starting trees and the structural diagnostics,
never to screen competitors. The cutoffs below need only be lower than
the eventual runner-up, which is checked against all excluded bounds.
"""

from __future__ import annotations

import argparse
from dataclasses import replace
import hashlib
import json
import math
from pathlib import Path
import platform
import time
from types import SimpleNamespace

import numpy as np
from scipy.linalg import eigh

from check_cabinet_derivations import (
    cabinets, children, completion, initialise_inputs, kept, ordered, scans, valid,
)
from check_fixed_scores import BOUND, entry_cost, fit, interval, measured
from check_insertion_envelopes import (
    GUARD, MARGIN, adverse_input, all_next, screen, sets_of, tighten_top,
)


def moments(model, fr, kids):
    """A local fit inside each child, then a weighted fit to the old tree.

    Raw columns R have disjoint meter rows for disjoint unions. The
    projection need not be exact. Explicitly pay for non-orthogonality.
    """
    d = len(kids)
    assert BOUND == 1. and 0 <= model.gamma < 1.
    assert all(k in fr.family for k in kids)
    n, t = model.n, len(model.Yt)
    z = np.zeros((d, n))
    for j, a in enumerate(kids):
        z[j, list(a)] = 1.
    assert np.all(z.sum(0) <= 1.)
    f = np.stack([p @ z.T for p in (model.Pt, model.Qt)], 2) * (2./math.sqrt(model.sigma2))
    w = z - model.gamma * z.mean(1, keepdims=True)
    diag = np.einsum("ti,tij->ij", fr.r.reshape(t, n) @ w.T, f)
    i, j = np.triu_indices(d, 1)
    sizes = 1 << np.arange(d)
    edges = sizes[i] + sizes[j]
    q = 2 * len(edges)
    raw = np.empty((t, n, q))
    for k in range(0, len(i), 16):
        r = slice(k, k+16)
        raw[:, :, 2*k:2*(k+16)] = (
            np.einsum("tij,ih->thij", f[:, i[r]], z[j[r]])
            + np.einsum("tij,ih->thij", f[:, j[r]], z[i[r]])).reshape(t, n, -1)

    # h in the old coefficient box is shifted by the child stems and the
    # local regression Z. Each unordered edge occurs in at most one union.
    fam = fr.family
    coef = np.zeros((2 * len(fam), q))
    r0 = fr.r.reshape(t, n)
    linear = (r0 - model.gamma*r0.mean(1, keepdims=True)).ravel() @ raw.reshape(t*n, q)
    for k, a in enumerate(kids):
        meters = sorted(a)
        sub = [j0 for j0, g in enumerate(fam) if g <= a]
        indices = np.r_[sub, np.array(sub)+len(fam)]
        active = np.flatnonzero(np.repeat((i == k) | (j == k), 2))
        z0 = np.array([[float(m in fam[s]) for m in meters] for s in sub])
        x = np.column_stack([
            (2*(p[:, meters] @ z0.T)[:, None, :] * z0.T[None, :, :]).reshape(t*len(a), -1)
            for p in (model.Pt, model.Qt)]) / math.sqrt(model.sigma2)
        subix = np.ix_(np.arange(t), meters, active)
        y = raw[subix].reshape(t*len(a), -1)
        c = np.linalg.lstsq(x, y, rcond=1e-12)[0]
        coef[np.ix_(indices, active)] = c
        raw[subix] = (y-x@c).reshape(t, len(a), -1)

    u = raw.reshape(t*n, q).T @ raw.reshape(t*n, q)
    basis, _ = np.linalg.qr(fr.x[:, fr.live] / fr.l, mode="reduced")
    common = raw.sum(1)
    raw -= (model.gamma / n) * common[:, None, :]
    weighted = raw.reshape(t*n, q)
    projection = basis.T @ weighted
    dual = weighted - basis @ projection
    cross = fr.x.T @ dual
    slack = (fr.theta @ cross - 2.*np.minimum(cross, 0.).sum(0)
             + np.abs(coef).sum(1) @ np.abs(cross))
    g = (linear + np.maximum(0., slack)).reshape(-1, 2)
    # K = U - L, with L the Gram of the two removed components.
    loss_columns = np.vstack([math.sqrt(model.gamma*(2.-model.gamma)/n)*common, projection])
    loss = loss_columns.T @ loss_columns
    gram = u - loss
    alt = dual.T @ weighted
    assert abs(gram - (alt + alt.T - dual.T@dual)).max() < 2e-7
    assert np.allclose(u.reshape(len(i), 2, len(i), 2).transpose(0, 2, 1, 3)[
        (edges[:, None]&edges[None, :]) == 0], 0., atol=1e-10)
    # A pair may have an identically zero response in just one channel
    # (here P at meters 2 and 50). Remove that coordinate when the two
    # children are the entire union, not when they lie in a larger one.
    flat = np.flatnonzero(np.diag(u) == 0.)
    for column in flat:
        e, axis = divmod(int(column), 2)
        assert (f[:, [i[e], j[e]], axis] == 0.).all()
        assert g[e, axis] == 0. and (diag[[i[e], j[e]], axis] == 0.).all()
    return SimpleNamespace(d=d, sizes=sizes, edges=edges, diag=diag, g=g, gram=gram, u=u,
                           loss=loss, maps=loss_columns, slack=float(np.sum(np.maximum(0., slack))))


def coefficients(m):
    """Eight subset sums give g_S and the symmetric diagonal blocks K_S, U_S."""
    keys, inverse = np.unique((m.edges[:, None] | m.edges[None, :]).ravel(), return_inverse=True)
    coef = np.zeros((len(keys), 8))
    coef[np.searchsorted(keys, m.edges), :2] = m.g
    for col, (i, j) in enumerate(((0, 0), (0, 1), (1, 1))):
        for start, matrix in ((2, m.gram), (5, m.u)):
            coef[:, col + start] = np.bincount(inverse, weights=matrix[i::2, j::2].ravel(), minlength=len(keys))
    return np.r_[m.sizes, keys], np.vstack([np.pad(m.diag, ((0, 0), (0, 6))), coef])


def blocks(m, keys, coef):
    bits = min(m.d, 17)
    width = 1 << bits
    for prefix in range(0, 1 << m.d, width):
        ok = (keys & ~(prefix+width-1)) == 0
        a = np.zeros((width, coef.shape[1]))
        np.add.at(a, keys[ok] & (width-1), coef[ok])
        for j in range(bits):
            x = a.reshape(-1, 2, 1 << j, coef.shape[1])
            x[:, 1] += x[:, 0]
        # Replacing an absent axis by a private unit column with zero
        # correlation does not change the maximum, since its optimum is zero.
        for col, other, axis in [(2, 5, 0), (4, 7, 1)]:
            zero = np.flatnonzero(a[:, other] == 0.)
            assert np.all(np.bitwise_count(prefix+zero) <= 2)
            zero = zero[np.bitwise_count(prefix+zero) == 2]
            assert np.all(a[zero][:, [axis, col, 3, 6]] == 0.)
            a[zero, col] = a[zero, other] = 1.
        yield prefix, a


def ratio(y, h):
    """Bound the largest ratio in the nonnegative quadrant.

    Start on the two axes. The first contact in the interior must have
    zero determinant. Check the actual inequalities after the calculation.
    """
    g0, g1, a, b, c, u, v, w = y.T
    t = np.maximum(g0, 0.)/math.sqrt(2*h)
    z = np.maximum(g1, 0.)/math.sqrt(2*h)
    p, q, r = u-a+t*t, v-b+t*z, w-c+z*z
    det = u*w-v*v
    assert (u > 0.).all() and (w > 0.).all() and (det > 1e-10*u*w).all()
    bound = np.maximum(p/u, r/w)
    interior = bound*v < q
    l = p*w + r*u - 2*q*v
    root = (l + np.sqrt(np.maximum(l*l - 4.*det*(p*r-q*q), 0.)))/(2.*det)
    bound = np.where(interior, root, bound) + 1e-8
    x, z = bound*u-p, bound*w-r
    assert (x > 0.).all() and (z > 0.).all()
    assert (bound*v-q + np.sqrt(x*z) > 0.).all()
    return bound


def first_cut(m, h, keys, coef):
    rate = np.zeros(1 << m.d)
    for prefix, a in blocks(m, keys, coef):
        s = prefix + np.arange(len(a))
        ok = (np.bitwise_count(s) >= 2) & (np.bitwise_count(s) <= m.d-2)
        rate[s[ok]] = ratio(a[ok], h)
    assert 0. <= rate.min() and rate.max() < 1.
    top = rate.copy()
    for j in range(m.d):
        r = top.reshape(-1, 2, 1 << j)
        np.maximum(r[:, 1], r[:, 0], out=r[:, 1])
    active = np.flatnonzero(rate + top[::-1] >= 1.)
    return rate, top, active


def partners(active, rate, top, d, stats):
    """Start from a complement. Delete bits in increasing order.

    A branch can stop if no subset of the current mask reaches the bound
    or if every descendant would be greater than the first mask.
    """
    batch = 10000
    for k in range(0, len(active), batch):
        s = active[k:k+batch]
        t = (1 << d)-1-s
        for j in range(d):
            v = t ^ (1 << j)
            ok = (v < t) & (s >= (t & ((1 << j)-1))) & (rate[s]+top[v] >= 1.)
            if np.any(ok):
                s, t = np.r_[s, s[ok]], np.r_[t, v[ok]]
        stats["visited"] += len(s)
        take = (t < s) & (rate[s]+rate[t] >= 1.)
        s, t = s[take], t[take]
        assert np.all((s & t) == 0) and (np.bitwise_count(t) >= 2).all()
        stats["after_ratio"] += len(s)
        for i in range(0, len(s), 65536):
            yield s[i:i+65536], t[i:i+65536]


def axis_bound(m):
    """If M is positive on nonnegative rays, x'Mx >= (p'x)^2 for x >= 0."""
    diag = m.diagonal(axis1=1, axis2=2)
    assert (diag > 0.).all()
    p = np.sqrt(diag)
    f = .5*(1. + np.minimum(1., m[:, 0, 1]/p.prod(1)))
    assert (f > 1e-8).all()
    return p * np.sqrt(f[:, None])


def short_vectors(m, active, h, keys, coef, rank=6):
    """Retain selected loss directions and bound the rest by their lengths."""
    k = len(m.loss)
    vals, vec = eigh(m.loss, subset_by_index=(k-rank, k-1))
    assert np.all(vals > 0.)
    # Use actual orthogonal projections of the loss vectors. Any subspace
    # is valid, so nearly equal eigenvalues are harmless.
    basis, _ = np.linalg.qr(m.maps@vec, mode="reduced")
    low = (basis.T@m.maps).T.reshape(len(m.edges), 2*rank)
    idx = np.full(1 << m.d, -1, dtype=np.int32)
    idx[active] = np.arange(len(active))
    out = np.empty((len(active), 2, rank+2))
    for offset, values in blocks(m, keys, coef):
        loc = idx[offset:offset+len(values)]
        mask = np.flatnonzero(loc >= 0)
        if not len(mask):
            continue
        y = values[mask]
        k0 = y[:, [2, 3, 3, 4]].reshape(-1, 2, 2)
        r = np.maximum(y[:, :2], 0.)/math.sqrt(2*h)
        denom = axis_bound(k0-r[:, None, :]*r[:, :, None])
        e = (((mask+offset)[:, None] & m.edges) == m.edges).astype(float)
        proj = (e @ low).reshape(len(e), 2, rank)
        tail = y[:, [5, 7]] - y[:, [2, 4]] - (proj*proj).sum(2)
        assert np.all(tail >= -1e-6)
        cols = np.concatenate([r[:, :, None], proj, np.sqrt(np.maximum(tail, 0.))[:, :, None]], axis=2)
        out[loc[mask]] = cols / denom[:, :, None]
    assert np.isfinite(out).all()
    return idx, out


def short_cut(s, t, idx, cols):
    a, b = idx[s], idx[t]
    assert (a >= 0).all() and (b >= 0).all()
    keep = np.zeros(len(a), dtype=bool)
    for i in range(2):
        u = cols[a, i]
        for j in range(2):
            keep |= np.einsum("ij,ij->i", u, cols[b, j]) >= 1.-1e-7
    return s[keep], t[keep]


def joint_matrices(m, s, t):
    """The nonseparable part of the four-column upper bound."""
    assert np.all(s & t == 0)
    groups, inverse = np.unique(np.r_[s, t], return_inverse=True)
    e = ((groups[:, None] & m.edges) == m.edges).astype(float)
    q = ((groups[:, None] & m.sizes) != 0).astype(float)
    c = e @ m.g + q @ m.diag
    ew = (e @ m.gram.reshape(len(m.edges), -1)).reshape(len(e), 2, len(m.edges), 2)
    ss = np.einsum("ia,ipaq->ipq", e, ew)
    for j0 in range(2):
        missing = ss[:, j0, j0] == 0.
        assert np.all(ew[missing, j0] == 0.) and np.all(c[missing, j0] == 0.)
        ss[missing, j0, j0] = 1.
    i, j = inverse.reshape(2, -1)
    cross = np.einsum("ia,ipaq->ipq", e[j], ew[i])
    k = np.empty((len(i), 4, 4))
    k[:, :2, :2], k[:, 2:, 2:] = ss[i], ss[j]
    k[:, :2, 2:], k[:, 2:, :2] = cross, cross.transpose(0, 2, 1)
    return np.hstack([c[i], c[j]]), k


def joint_cut(c, k, h):
    r = np.maximum(c, 0.) / math.sqrt(2*h)
    m = k - r[:, None, :]*r[:, :, None]
    x = axis_bound(m[:, :2, :2])
    y = axis_bound(m[:, 2:, 2:])
    w = m[:, :2, 2:] / (x[:, :, None]*y[:, None, :])
    return w.min((1, 2)) <= -1.+1e-7


def four_box(c, k):
    """Every trial gives an upper bound by concavity and the gradient box gap."""
    assert np.linalg.eigvalsh(k)[:, 0].min() > 1e-6
    upper = np.full(len(c), np.inf)
    for mask in range(1, 16):
        j = np.flatnonzero((mask >> np.arange(4)) & 1)
        theta = np.zeros_like(c)
        theta[:, j] = np.linalg.solve(k[:, j][:, :, j], c[:, j, None])[:, :, 0]
        np.clip(theta, 0., BOUND, out=theta)
        grad = c - np.einsum("ijk,ik->ij", k, theta)
        value = ((c+grad)*theta).sum(1)/2.
        gap = (np.maximum(grad, 0.)*BOUND-theta*grad).sum(1)
        upper = np.minimum(upper, value + np.maximum(0., gap))
    return upper


def prove(m, h, rank):
    keys, coef = coefficients(m)
    rate, top, active = first_cut(m, h, keys, coef)
    idx, cols = short_vectors(m, active, h, keys, coef, rank)
    d = m.d
    total = (3**d - 2*(2**d + d*2**(d-1)) + 1 + d + d*d)//2
    assert total == sum(math.comb(d, j) * sum(math.comb(d-j, k) for k in range(2, d-j+1))
                        for j in range(2, d-1))//2
    stats = dict(cut=h, rank=rank, d=d, pairs=total, active=len(active), visited=0, after_ratio=0,
                 after_short=0, after_joint=0, slack=m.slack, largest_rate=rate.max())
    remain = []
    for s, t in partners(active, rate, top, d, stats):
        a, b = short_cut(s, t, idx, cols)
        stats["after_short"] += len(a)
        for j in range(0, len(a), 2048):
            u, v = a[j:j+2048], b[j:j+2048]
            c, k = joint_matrices(m, u, v)
            hit = joint_cut(c, k, h)
            stats["after_joint"] += int(hit.sum())
            if not np.any(hit):
                continue
            upper = four_box(c[hit], k[hit])
            use = upper > h-GUARD
            remain.extend(zip(u[hit][use], v[hit][use], upper[use]))
    assert len(remain) == len({(s, t) for s, t, _ in remain})
    stats["refits"] = len(remain)
    return stats, remain


def small_check(m, h):
    """Exhaustively compare all stages on a restriction to ten actual children."""
    d = 10
    ix = np.flatnonzero(m.edges < 1 << d)
    sub = np.ravel(np.stack([2*ix, 2*ix+1], axis=1))
    sel = np.ix_(sub, sub)
    design = SimpleNamespace(d=d, sizes=m.sizes[:d], edges=m.edges[ix], diag=m.diag[:d], g=m.g[ix],
                             gram=m.gram[sel], u=m.u[sel], loss=m.loss[sel], maps=m.maps[:, sub], slack=m.slack)
    keys, coef = coefficients(design)
    all_masks = np.arange(1 << d)
    masks = all_masks[(np.bitwise_count(all_masks) >= 2) & (np.bitwise_count(all_masks) <= d-2)]
    i, j = np.nonzero((masks[:, None] > masks[None, :]) & ((masks[:, None] & masks) == 0))
    s, t = masks[i], masks[j]
    c, k = joint_matrices(design, s, t)
    upper = four_box(c, k)
    # Use a lower test level when the restricted losses are small. Never let
    # it get so low that a single union can exceed the level on its own.
    rate0 = None
    for scale in (.25, .50, .75, 1.):
        level = h*scale
        y = next(blocks(design, keys, coef))[1][masks]
        rate0 = ratio(y, level)
        if rate0.max() < .998:
            break
    assert rate0.max() < 1.
    rate, top, active = first_cut(design, level, keys, coef)
    stats = dict(visited=0, after_ratio=0)
    pairs = [(x, y) for a, b in partners(active, rate, top, d, stats) for x, y in zip(a, b)]
    good = rate[s]+rate[t] >= 1.
    assert len(pairs) == int(good.sum()) and set(pairs) == set(zip(s[good], t[good]))
    # Compare all masks with direct matrices, including the disjoint cross block.
    first = y[np.searchsorted(masks, s)]
    assert abs(first[:, :2]-c[:, :2]).max() < 1e-6
    assert abs(first[:, [2, 3, 3, 4]]-k[:, :2, :2].reshape(-1, 4)).max() < 1e-6
    check, possible = prove(design, level, 6)
    assert check["pairs"] == len(s) and np.isfinite(upper).all()
    # Compare against the maximum feasible values on the nonnegative faces.
    lower = np.zeros(len(s))
    for mask in range(1, 16):
        j = np.flatnonzero((mask >> np.arange(4)) & 1)
        v = np.linalg.solve(k[:, j][:, :, j], c[:, j, None])[:, :, 0]
        ok = (v >= 0.).all(1) & (v <= BOUND).all(1)
        lower[ok] = np.maximum(lower[ok], .5*(c[ok][:, j]*v[ok]).sum(1))
    assert (upper + GUARD > lower).all()
    main = lower >= level+GUARD
    assert set(zip(s[main], t[main])) <= {(x, y) for x, y, _ in possible}
    return dict(pairs=len(s), level=level, after_ratio=len(pairs), above=int(main.sum()), refits=len(possible))


def contrast(inp, fixed, left, right):
    """Explain the nonadditive gain with and without a clipped feasible start."""
    model = inp[0]
    old, fr = fit(*inp, fixed)
    beta = math.log(model.N)-1.96
    fits = [fit(*inp, fixed | a) for a in [{left}, {right}, {left, right}]]
    g = [old["score"] - rec["score"] + beta*(1+(i == 2)) for i, (rec, _) in enumerate(fits)]
    a, b, both = [fr.r - alt.r for _, alt in fits]
    joint = fits[2][1]
    change = both-a-b
    cross = -float(a@b)
    readjust = .5 * float(change@change)
    face = float(joint.r@change)
    assert abs(g[2]-g[0]-g[1]-cross-readjust-face) < GUARD

    def extend(fs):
        c = np.zeros((2, len(joint.family)))
        c[:, [joint.family.index(group) for group in fs.family]] = fs.theta.reshape(2, -1)
        return c.ravel()
    z = extend(fits[0][1])+extend(fits[1][1])-extend(fr)
    trial = np.clip(z, 0., BOUND)
    diff = joint.x @ (z-trial)
    assert abs(joint.x @ (z-extend(fr))-a-b).max() < GUARD
    loss = float((fr.r-a-b) @ diff + .5*(diff@diff))
    feasible = g[0]+g[1]+cross-loss
    assert feasible <= g[2]+GUARD
    return dict(gains=g, interaction=g[2]-g[0]-g[1], cross=cross, readjust=readjust, face=face,
                clipped=int(np.count_nonzero(z != trial)), clip_loss=loss, feasible=feasible)


def after_two(inp, fixed, pair, reference):
    """Which additions can actually give a third agreement increase?"""
    model = inp[0]
    v = frozenset(range(model.n))
    old = fixed | pair
    score, fr = fit(*inp, old)
    beta = math.log(model.N)-1.96
    before = kept(old, reference, v)
    numbers = []
    for node, kids in children(old, v).items():
        d = len(kids)
        if d < 3:
            continue
        masks = np.arange(1, (1 << d)-1)
        masks = masks[np.bitwise_count(masks) >= 2]
        groups = sets_of(kids, masks)
        # To keep 69, the surviving part of {49,50,51,52} needs
        # a representative. Three deletions elsewhere are unavoidable.
        missed = frozenset(range(49, 53))
        assert not any(line & missed and len(line) < 6 for line in old)
        test = [g for g in groups if len(g & missed) >= 2 and len(g-missed) <= 5]
        if not test:
            continue
        lo, hi, _ = interval(model, fr, test, refine=True)
        for j, group in enumerate(test):
            size = kept(old | {group}, reference, v)
            if size > before:
                numbers.append(dict(group=sorted(group), kept=size, lower=lo[j], upper=hi[j],
                                    price=entry_cost(model, d), d=d))
    # Check all exclusions independently with the tree agreement implementation.
    tested = {frozenset(a["group"]) for a in numbers}
    total = 0
    for kids in children(old, v).values():
        if len(kids) < 3:
            continue
        masks = np.arange(1, (1 << len(kids))-1)
        valid_masks = masks[np.bitwise_count(masks) >= 2]
        total += len(valid_masks)
        for g in sets_of(kids, valid_masks):
            assert (kept(old | {g}, reference, v) > before) == (g in tested)
    numbers.sort(key=lambda x: -x["lower"])
    assert numbers and numbers[0]["lower"] > max(q["upper"] for q in numbers[1:]) + GUARD
    rec = fit(*inp, old | {frozenset(numbers[0]["group"])})[0]
    val = score["score"]+beta-rec["score"]
    assert abs(val - numbers[0]["lower"]) < GUARD
    return dict(total=total, improving=len(numbers), best=numbers[0],
                slack=min(x["price"]-x["upper"] for x in numbers))


def structural(inp, fixed, target, joint, base, details=False):
    model = inp[0]
    v = frozenset(range(model.n))
    beta = math.log(model.N)-1.96
    ext = completion(fixed | joint, target, v)
    assert ext is not None
    keep, future = ext
    item = dict(kept=kept(fixed | joint, target, v), ceiling=len(keep), dropped=sorted(v-keep),
                witness=list(map(sorted, ordered(future))))
    if not details:
        return item
    a, b = ordered(cabinets(target))
    x, y = ordered(joint)
    item.update(disagreements=[sorted(x^a), sorted(y^b)], omitted=sorted(list(map(sorted, target-fixed))),
                incompatible=[sorted(line) for line in ordered(fixed) if not valid({a, b, line})])
    if len(item["incompatible"]):
        # This one old line crosses both true cabinets. The two corrections
        # lead to the same one-meter disagreement in both of them.
        assert item["incompatible"] == [[48, 53, 54, 55, 56, 57]]
        assert x == a-{48} and y == b|{48}
        assert item["dropped"] == [2, 48, 60]
        assert item["witness"] == [[49, 50, 51, 52]]
        assert max(map(len, fixed)) == 6
        assert max(len(a & line) for line in fixed) == 5
        assert not any(set(range(49, 53)) & line for line in fixed)
        for c, f in [(0, 2), (58, 60), (45, 48)]:
            assert frozenset(range(c, f)) in fixed
            assert frozenset(range(c, f+1)) in target
        outcome = []
        for plan in (set(), {y}, joint, joint | future):
            record = fit(*inp, fixed | plan)[0]
            value = base["score"]-record["score"]+len(plan)*beta
            outcome.append(dict(add=list(map(sorted, ordered(plan))), gain=value,
                                kept=kept(fixed | plan, target, v)))
        assert [p["kept"] for p in outcome] == [31, 53, 68, 71]
        item["budget"] = outcome
        item["agreement_third"] = after_two(inp, fixed, joint, target)
        item["third"] = all_next(inp, fixed|joint, target)
        assert item["third"]["selected"] == [58, 59, 60] and item["third"]["kept"] == 68
        item["further"] = all_next(inp, fixed|joint|{frozenset(item["third"]["selected"])}, target)
    return item


def one_case(label, f, fixed, target, h, rank=6):
    inp, stats, *_ = measured(f, None, "passive", None)
    model = inp[0]
    v = frozenset(range(model.n))
    kids = children(fixed, v)[v]
    beta = math.log(model.N)-1.96
    base, fr = fit(*inp, fixed)
    t0 = time.perf_counter()
    m = moments(model, fr, kids)
    test = small_check(m, h)
    print(label, "restriction check", test, flush=True)
    t1 = time.perf_counter()
    proof, admit = prove(m, h, rank)
    print(label, "screen", proof, "seconds", round(time.perf_counter()-t1, 3), flush=True)
    survivors = []
    for a, b, cap in admit:
        pair = frozenset(sets_of(kids, [a, b]))
        assert len(pair) == 2 and valid(fixed | pair)
        record = fit(*inp, fixed | pair)[0]
        value = base["score"]-record["score"]+2*beta
        assert value-fr.gap <= cap + GUARD
        survivors.append(dict(groups=list(map(sorted, ordered(pair))), bound=cap + fr.gap,
                              lower=value-fr.gap, upper=value+record["gap"]))
    checked = time.perf_counter()-t1
    survivors.sort(key=lambda x: -x["lower"])
    out = survivors[:2]
    discarded = max([h+fr.gap]+[s["upper"] for s in survivors[2:]])
    assert len(out) == 2
    assert out[0]["lower"] > out[1]["upper"]+GUARD
    assert out[1]["lower"] > discarded+GUARD
    for j, entry in enumerate(out):
        pair = frozenset(map(frozenset, entry["groups"]))
        entry["match"] = structural(inp, fixed, target, pair, base, j == 0)
    # Compare all pairs inside the fixed 4.6 score band with the one-line result.
    assert out[0]["lower"] - h > MARGIN + fr.gap + GUARD
    near = []
    for item in survivors:
        if item["lower"] > out[0]["upper"]-MARGIN+GUARD:
            near.append(item)
            if "match" not in item:
                sets = frozenset(map(frozenset, item["groups"]))
                item["match"] = structural(inp, fixed, target, sets, base)
        else:
            assert item["upper"] < out[0]["lower"]-MARGIN-GUARD
    bands = dict(count=len(near), worst=min(x["match"]["kept"] for x in near),
                 best=max(x["match"]["kept"] for x in near),
                 ceiling_min=min(x["match"]["ceiling"] for x in near),
                 ceiling_max=max(x["match"]["ceiling"] for x in near))
    if len(kids) == 25:
        for field in ("ceiling", "kept"):
            rival = next((s for s in near if s["match"][field] < 65), None)
            if rival is not None:
                bands[field+"_gap"] = out[0]["lower"]-rival["upper"]
    pair = frozenset(map(frozenset, out[0]["groups"]))
    print(label, "joint", [s["lower"] for s in out], "symmetric differences",
          out[0]["match"]["disagreements"], flush=True)
    joint = contrast(inp, fixed, *ordered(pair))
    lead, _, info = screen(model, fr, kids)
    top, _, _ = tighten_top(inp, fixed, fr, kids, lead, info["count"], margin=0.)
    cut1 = out[0]["lower"]-top["lower"]
    cut0 = out[0]["lower"]/2.
    price = entry_cost(model, len(kids))
    assert cut1 > price + GUARD and cut0 > price + GUARD
    if len(kids) == 20:
        assert fixed | pair == target and cut1 > cut0 + GUARD
    else:
        assert len(kids) == 25 and cut0 > cut1 + GUARD
    return dict(case=label, digest=stats["obs_sha256"], children=list(map(sorted, kids)), beta=beta, single=top,
                fixed=list(map(sorted, ordered(fixed))), check=test, proof=proof, second_cut=discarded,
                contrast=joint, near=bands, surviving=survivors, start_gap=fr.gap, switch_to_single=cut1,
                switch_to_none=cut0, pair_seconds=checked, compute_seconds=time.perf_counter()-t0)


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--data-root", type=Path, required=True)
    ap.add_argument("--output", type=Path)
    args = ap.parse_args()
    if args.output and args.output.exists():
        ap.error("choose a new path for --output")
    initialise_inputs(args.data_root)
    f, row, xdg, t = adverse_input()
    v = frozenset(range(f.n))
    y = t["Y"]
    actual = next(scans(row["arms"]["XD"], v))[0]
    assert actual == next(scans(xdg, v))[0]
    old = y-cabinets(y)
    runs = [one_case("constant", replace(f, pf=()), old, y, 59.25),
            one_case("varying", f, old, y, 63.25),
            one_case("actual", f, actual, y, 69.25)]
    if args.output:
        result = dict(python=platform.python_version(), numpy=np.__version__, cases=runs,
                      script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
        with args.output.open("x", encoding="utf8") as stream:
            json.dump(result, stream, indent=1, allow_nan=False, default=lambda x: x.item())
            stream.write("\n")


if __name__ == "__main__":
    main()
