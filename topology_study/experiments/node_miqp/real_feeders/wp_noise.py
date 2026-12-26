"""What noise alone can gain at a node: the largest drop of RSS/2 over ALL unions of its branches, on readings that hold no further line
(PLAN_WP.md). It depends on the tree, the node and the loads, not on the readings' voltages, and it uses no truth.

For a union S of the node's c branches (s in {0,1}^c) every quantity is a quadratic form in s: the new line's columns are P_S(t) W_S(i) and Q_S(t) W_S(i),
both factors linear in s. The tree's coefficients that are zero in its fit stay zero, the others are fitted again (projection); the new line's r and x are
bounded below by zero. Up to ENUM branches all unions are enumerated; above, the best of many single-branch ascents counts (checked against enumeration)."""

from __future__ import annotations

import sys
import time

import numpy as np

ENUM = 17


class Node:
    def __init__(self, m, tree, kids):
        from ptid.method.model import Fitter
        from ptid.method.sets import basis, canonical
        fam = canonical([*tree, *basis(m.leaves)])
        th = Fitter(m, fam).rss(fam)[1]
        k = len(fam)
        ind = lambda sets: np.array([[1. if i in s else 0. for i in range(m.n)] for s in map(set, sets)])
        W = lambda Z: Z-m.gamma*Z.mean(1, keepdims=True)
        ZT, ZK = ind(fam), ind(kids)
        self.m, self.c = m, len(kids)
        self.WT, self.WK = W(ZT), W(ZK)
        fl = lambda Z: (2*m.Pt@Z.T, 2*m.Qt@Z.T)
        self.FT, self.FK = fl(ZT), fl(ZK)                                    # hours x columns, for r and for x
        self.free = [np.flatnonzero(th[:k] > 1e-12), np.flatnonzero(th[k:] > 1e-12)]
        X = lambda a, b, wa, wb: (a.T@b)*(wa@wb.T)/m.sigma2
        i, j = self.free
        G = np.block([[X(self.FT[0][:, i], self.FT[0][:, i], self.WT[i], self.WT[i]), X(self.FT[0][:, i], self.FT[1][:, j], self.WT[i], self.WT[j])],
                      [X(self.FT[1][:, j], self.FT[0][:, i], self.WT[j], self.WT[i]), X(self.FT[1][:, j], self.FT[1][:, j], self.WT[j], self.WT[j])]])
        w, V = np.linalg.eigh(G)
        keep = w > w.max()*1e-12
        self.half = V[:, keep]/np.sqrt(w[keep])                                # G^-1 = half half'
        # cross products of the new line with the tree's free columns: (s . a_j)(s . w_j), one pair of matrices for r and one for x
        self.wj = np.hstack([self.WK@self.WT[i].T, self.WK@self.WT[j].T])       # c x columns
        self.aj = [np.hstack([self.FK[q].T@self.FT[0][:, i], self.FK[q].T@self.FT[1][:, j]])/m.sigma2 for q in (0, 1)]
        self.KK = [[self.FK[a].T@self.FK[b]/m.sigma2 for b in (0, 1)] for a in (0, 1)]
        self.OO = self.WK@self.WK.T

    def shape(self, S):
        """The 2 x 2 information of each union (rows of S) after the tree's own columns."""
        cross = [(S@self.aj[q])*(S@self.wj)@self.half for q in (0, 1)]
        o = ((S@self.OO)*S).sum(1)
        A = [[((S@self.KK[a][b])*S).sum(1)*o-(cross[a]*cross[b]).sum(1) for b in (0, 1)] for a in (0, 1)]
        return A[0][0], A[1][1], A[0][1]

    def forms(self, rng, draws):
        """Per draw two c x c matrices M: the new line's score after the tree's own columns is s'Ms."""
        m, out = self.m, np.zeros((draws, 2, self.c, self.c))
        i, j = self.free
        for d in range(draws):
            y = rng.normal(size=(m.T, m.n))*np.sqrt(m.sigma2)
            y -= y.mean(0)
            V = y@self.WT.T/m.sigma2
            b = np.r_[(self.FT[0][:, i]*V[:, i]).sum(0), (self.FT[1][:, j]*V[:, j]).sum(0)]
            h = self.half@(self.half.T@b)
            Vk = y@self.WK.T/m.sigma2
            for q in (0, 1):
                M = self.FK[q].T@Vk-(self.aj[q]*h)@self.wj.T
                out[d, q] = (M+M.T)/2
        return out


def gain(g1, g2, A):
    """The drop of RSS/2 from r, x >= 0 with score (g1, g2) and information A."""
    a, b, c = (np.maximum(v, 0.) if k < 2 else v for k, v in enumerate(A))
    tiny = 1e-9*(a.max()+b.max()+1e-300)
    one = np.maximum(np.where(a > tiny, np.maximum(g1, 0)**2/np.where(a > tiny, a, 1.), 0.), np.where(b > tiny, np.maximum(g2, 0)**2/np.where(b > tiny, b, 1.), 0.))
    det = a*b-c*c
    ok = det > 1e-6*a*b
    det = np.where(ok, det, 1.)
    r, x = (b*g1-c*g2)/det, (a*g2-c*g1)/det
    both = np.where(ok & (r >= 0) & (x >= 0), g1*r+g2*x, 0.)
    return np.maximum(one, both)/2


def subsets(c, lo, hi):
    k = np.arange(lo, hi, dtype=np.int64)
    return ((k[:, None] >> np.arange(c)) & 1).astype(float)


def largest(m, tree, kids, draws=None, seed=1, how=None, starts=20):
    """The largest noise gain over the node's unions (2 to c-1 branches), one value a draw."""
    N, c = Node(m, tree, kids), len(kids)
    draws = draws or (400 if c <= 25 else 100)
    M = N.forms(np.random.default_rng([20261226, seed]), draws)
    best = np.zeros(draws)
    how = how or ("all" if c <= ENUM else "ascent")
    if how == "all":
        iu = np.triu_indices(c)
        w = np.where(iu[0] == iu[1], 1., 2.)
        co = [(M[:, q][:, iu[0], iu[1]]*w).T for q in (0, 1)]                     # monomials x draws
        for lo in range(0, 2**c, 2**14):
            S = subsets(c, lo, min(lo+2**14, 2**c))
            k = S.sum(1)
            S = S[(k >= 2) & (k <= c-1)]
            if len(S):
                A = N.shape(S)
                mono = S[:, iu[0]]*S[:, iu[1]]
                v = gain(mono@co[0], mono@co[1], [a[:, None] for a in A])
                best = np.maximum(best, v.max(0))
        return best
    rng = np.random.default_rng([20261226, seed, 2])
    E = np.eye(c)
    for d in range(draws):
        S = (rng.random((starts, c)) < rng.uniform(.1, .9, (starts, 1))).astype(float)
        now = np.full(starts, -1.)
        live = np.arange(starts)
        while len(live):
            T = np.abs(S[live][:, None, :]-E[None])                                # every single branch in or out
            T = T.reshape(-1, c)
            k = T.sum(1)
            g = [((T@M[d, q])*T).sum(1) for q in (0, 1)]
            v = np.where((k >= 2) & (k <= c-1), gain(g[0], g[1], N.shape(T)), -1.).reshape(len(live), c)
            j = v.argmax(1)
            up = v[np.arange(len(live)), j] > now[live]+1e-9
            S[live[up]] = T.reshape(len(live), c, c)[up, j[up]]
            now[live[up]] = v[up, j[up]]
            live = live[up]
        best[d] = now.max()
    return best


def test():
    """Enumeration against the method's own bounded fit for the best unions and random ones; the ascents against enumeration."""
    import copy
    import rf_cases as C
    import rf_model as M
    from ptid.method.model import Fitter
    from ptid.method.sets import children, canonical, basis
    f = C.make("F36", 0, 8)
    m = M.model(C.history(f))
    truth = canonical(f.truth()[0])
    for drop in truth:
        T = [t for t in truth if t != drop]
        ch = children(canonical([*T, *basis(m.leaves)]), m.leaves)
        node = min((v for v in ch if set(drop) < set(v)), key=len)
        kids = ch[node]
        t0 = time.time()
        a = largest(m, T, kids, 60, how="all") if len(kids) <= ENUM else None
        t1 = time.time()
        b = largest(m, T, kids, 60, how="ascent")
        t2 = time.time()
        line = f"node of {len(kids)}: ascent mean {b.mean():.2f} q95 {np.quantile(b, .95):.2f} ({t2-t1:.1f} s)"
        if a is not None:
            line += f"; all unions {a.mean():.2f} {np.quantile(a, .95):.2f} ({t1-t0:.1f} s), equal in {np.mean(np.abs(a-b) < 1e-6):.2f}"
        print(line, flush=True)
    # one draw by the method's own fit: fitted tree + noise, every union of a small node
    T = [t for t in truth if t != truth[0]]
    fam = canonical([*T, *basis(m.leaves)])
    ch = children(fam, m.leaves)
    node = min((v for v in ch if 5 <= len(ch[v]) <= 13), key=lambda v: len(ch[v]))
    kids = ch[node]
    N = Node(m, T, kids)
    rng = np.random.default_rng([20261226, 1])
    Mf = N.forms(np.random.default_rng([20261226, 1]), 3)
    th = Fitter(m, fam).rss(fam)[1]
    k = len(fam)
    signal = sum(np.outer(N.FT[0][:, j]*th[j]+N.FT[1][:, j]*th[k+j], N.WT[j]) for j in range(k))
    for d in range(3):
        y = rng.normal(size=(m.T, m.n))*np.sqrt(m.sigma2)
        q = copy.copy(m)
        q.Yt = signal+y-y.mean(0)
        q.yy = float((q.Yt**2).sum())/m.sigma2
        S = subsets(len(kids), 0, 2**len(kids))
        S = S[(S.sum(1) >= 2) & (S.sum(1) < len(kids))]
        g = [((S@Mf[d, a])*S).sum(1) for a in (0, 1)]
        v = gain(g[0], g[1], N.shape(S))
        order = np.argsort(-v)[:4]
        base = Fitter(q, fam).rss(fam)[0]
        for o in [*order, len(S)//3]:
            U = tuple(sorted(i for a in np.flatnonzero(S[o]) for i in kids[a]))
            print(f"  node of {len(kids)}, draw {d}, union of {int(S[o].sum())}: quadratic form {v[o]:.3f}, the method's fit {(base-Fitter(q, [*fam, U]).rss([*fam, U])[0])/2:.3f}")


def careful(keys, draws=40, top=12):
    """How careful is the fast calculation? For the last nodes of stored runs: of every noise record the `top` best unions by the quadratic form are fitted
    again by the method's own bounded fit, on the fitted tree plus that noise. The largest of them is a lower estimate of the true largest gain."""
    import copy
    import json
    import rf_model as M
    from ptid.method.model import Fitter
    from ptid.method.sets import basis, canonical, children
    R = {r["key"]: r for r in map(json.loads, open("C:/0-workspace/Topo/runs_mirror/RFX/rf2_rows.jsonl", encoding="utf-8"))}
    for key in keys:
        _, _, m = M.of_row(R[key])
        T = canonical(tuple(c) for c in R[key]["arms"]["WGT"]["tree"])
        fam = canonical([*T, *basis(m.leaves)])
        ch = children(fam, m.leaves)
        for v in sorted((v for v in ch if 9 <= len(ch[v]) <= ENUM), key=lambda v: -len(ch[v]))[:2]:
            t0, kids = time.time(), ch[v]
            c, N = len(kids), Node(m, T, kids)
            F = N.forms(np.random.default_rng([20261226, 1]), draws)
            rng, th, k = np.random.default_rng([20261226, 1]), Fitter(m, fam).rss(fam)[1], len(fam)
            signal = sum(np.outer(N.FT[0][:, j]*th[j]+N.FT[1][:, j]*th[k+j], N.WT[j]) for j in range(k))
            S = subsets(c, 0, 2**c)
            S = S[(S.sum(1) >= 2) & (S.sum(1) < c)]
            A = N.shape(S)
            fast, own = [], []
            for d in range(draws):
                y = rng.normal(size=(m.T, m.n))*np.sqrt(m.sigma2)
                q = copy.copy(m)
                q.Yt = signal+y-y.mean(0)
                q.yy = float((q.Yt**2).sum())/m.sigma2
                g = gain(((S@F[d, 0])*S).sum(1), ((S@F[d, 1])*S).sum(1), A)
                o = np.argsort(-g)[:top]
                U = [tuple(sorted(i for a in np.flatnonzero(S[j]) for i in kids[a])) for j in o]
                fit = Fitter(q, [*fam, *U])
                base = fit.rss(fam)[0]
                fast.append(g[o[0]])
                own.append(max(base-fit.rss([*fam, u])[0] for u in U)/2)
            print(f"{key}, node of {c}: fast mean {np.mean(fast):.2f} q95 {np.quantile(fast, .95):.2f}; the method's bounded fit {np.mean(own):.2f} {np.quantile(own, .95):.2f}; beta {m.beta:.2f}; {time.time()-t0:.0f} s", flush=True)


if __name__ == "__main__":
    careful(sys.argv[2:]) if sys.argv[1:2] == ["careful"] else test()
