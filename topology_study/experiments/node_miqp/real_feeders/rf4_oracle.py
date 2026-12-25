"""RF4: oracles (PLAN_RF.md, section 4). Diagnosis only: they use the truth, so they are no method and no bound on what is possible.

  o1 ROWS.jsonl OUT.json [FEEDERS]      every true line put into the pool of a finished run, the run's own selection step again
  o23 FEEDERS DAYS OUT.json [OHM|stored|rf2 ROWS]  O2 (one true line at a time), O3 (customers of the true structure) and O4 (both without
                                        meter errors) from the first hour of the record; `stored`: on the data of the stored
                                        runs (own start days, 1 milliohm); no MIQP
  subsets OUT.json [ROWS]               O4 for the lines: which true lines pay the price, with and without meter errors
  width ROWS EV.json ...                the width price that refused the new lines of the "search" errors
  test                                  the fast score against the method's own on random trees

A customer move takes one customer from its place in the true structure to another place. Its separation S is the rise of RSS/2 that
error-free readings show for the move; under fresh random noise the wrong place then wins with probability Phi(-sqrt(S/2))."""

from __future__ import annotations

import itertools
import json
import math
import sys
from pathlib import Path

import numpy as np

import rf_cases as C
import rf_model as M


# ------------------------------------------------------------------ a fast score for many trees of one structure
class Fast:
    """RSS/2 of many families at once. The single meters' coefficients that are at zero in a reference fit stay at zero, the others are
    free; lines' coefficients below zero are set to zero one by one. Close to the method's bounded fit, not equal: used to rank moves, and
    every accepted move is checked with the method's own Fitter."""

    def __init__(self, m):
        self.m, self.n = m, m.n
        s = 4/m.sigma2
        self.PP, self.PQ, self.QQ = s*(m.Pt.T@m.Pt), s*(m.Pt.T@m.Qt), s*(m.Qt.T@m.Qt)
        self.PY, self.QY = s/2*(m.Pt.T@m.Yt), s/2*(m.Qt.T@m.Yt)
        self.g = m.gamma*(2-m.gamma)/m.n

    def anchor(self, family):
        """Which single-meter coefficients are free: from the exact fit of this family."""
        from ptid.method.model import Fitter
        from ptid.method.sets import canonical
        fit = Fitter(self.m, family)
        rss, theta = fit.rss(family)
        fam, n = canonical([*family, *fit.base]), self.n
        k = [fam.index((i,)) for i in range(n)]
        t = np.r_[theta[k], theta[np.array(k)+len(fam)]]
        d = np.r_[np.diag(self.PP), np.diag(self.QQ)]
        self.free = np.flatnonzero((t > 1e-12) & (d > 1e-12*d.max()))
        I = np.eye(n)-self.g
        G = np.block([[self.PP*I, self.PQ*I], [(self.PQ*I).T, self.QQ*I]])[np.ix_(self.free, self.free)]
        self.L = np.linalg.cholesky(G+1e-13*np.trace(G)/len(G)*np.eye(len(G)))
        W = lambda A: np.diag(A)-self.m.gamma*A.mean(1)         # sum_i W_si A[s, i] for the single meter s
        b = np.r_[W(self.PY), W(self.QY)][self.free]
        self.bs = np.linalg.solve(self.L, b)
        self.const = self.m.yy-float(self.bs@self.bs)
        return rss/2

    def rss(self, Z):
        """Z: families x lines x meters (0/1). RSS/2 of each. The trunk (all meters) is always there, as in the method's basis."""
        Z = np.concatenate([Z.astype(float), np.ones((len(Z), 1, self.n))], 1)
        B, K, n = Z.shape
        size = Z.sum(2)
        ZP, ZX, ZT, ZQ = Z@self.PP, Z@self.PQ, Z@self.PQ.T, Z@self.QQ      # line's P flow against meters' P, Q; its Q flow against P, Q
        w = Z-self.g*size[:, :, None]                                       # W_s . W_C
        S = np.concatenate([np.concatenate([ZP*w, ZX*w], 2), np.concatenate([ZT*w, ZQ*w], 2)], 1)[:, :, self.free]     # B x 2K x free
        U = np.linalg.solve(self.L, S.reshape(-1, len(self.free)).T).T.reshape(S.shape)
        Zt = Z.transpose(0, 2, 1)
        w = Z@Zt-self.g*size[:, :, None]*size[:, None, :]
        G = np.concatenate([np.concatenate([(ZP@Zt)*w, (ZX@Zt)*w], 2), np.concatenate([(ZT@Zt)*w, (ZQ@Zt)*w], 2)], 1)-U@U.transpose(0, 2, 1)
        W = Z-self.m.gamma*(size/n)[:, :, None]
        b = np.concatenate([((Z@self.PY)*W).sum(2), ((Z@self.QY)*W).sum(2)], 1)-U@self.bs
        d = np.sqrt(np.maximum(np.einsum("bii->bi", G), 1e-300))
        G, b = G/d[:, :, None]/d[:, None, :], b/d
        on = np.ones(b.shape, bool)
        out = np.empty(B)
        todo = np.arange(B)
        for _ in range(2*K+1):
            H = G[todo]*(on[todo][:, :, None] & on[todo][:, None, :])
            H[:, np.arange(2*K), np.arange(2*K)] += ~on[todo]+1e-11
            t = np.linalg.solve(H, (b[todo]*on[todo])[:, :, None])[:, :, 0]
            out[todo] = (self.const-(t*b[todo]*on[todo]).sum(1))/2
            low = np.where(on[todo], t, 0.)
            bad = low.min(1) < -1e-12
            on[todo[bad], low[bad].argmin(1)] = False
            todo = todo[bad]
            if not len(todo):
                break
        return out


# ------------------------------------------------------------------ a structure and its customers
class Shape:
    """The true lines as nodes; every customer has a place: the board (0) or a line (its deepest one)."""

    def __init__(self, truth, n):
        self.lines, self.n = sorted(truth, key=lambda c: (-len(c), c)), n
        up = [[j for j, t in enumerate(self.lines) if set(t) >= set(q)] for q in self.lines]         # with itself
        self.above = np.zeros((len(self.lines)+1, len(self.lines)), bool)                      # place x line: which lines hold the place
        for j, u in enumerate(up):
            self.above[j+1, u] = True
        self.place = np.array([max((j+1 for j, t in enumerate(self.lines) if i in t), key=lambda p: self.above[p].sum(), default=0) for i in range(n)])

    def Z(self, places):
        """families x lines x meters from families x meters of places."""
        return self.above[places].transpose(0, 2, 1)

    def family(self, place):
        z = self.above[place].T
        return [tuple(np.flatnonzero(r).tolist()) for r in z]

    def moves(self, place):
        out = [(i, p) for i in range(self.n) for p in range(len(self.lines)+1) if p != place[i]]
        q = np.repeat(place[None], len(out), 0)
        for k, (i, p) in enumerate(out):
            q[k, i] = p
        return out, q

    def exchanges(self, place):
        out = [(i, j) for i, j in itertools.combinations(range(self.n), 2) if place[i] != place[j]]
        q = np.repeat(place[None], len(out), 0)
        a = np.array(out).reshape(-1, 2)
        k = np.arange(len(out))
        q[k, a[:, 0]], q[k, a[:, 1]] = place[a[:, 1]], place[a[:, 0]]
        return out, q

    def ok(self, q):
        """Every line keeps two customers and no two lines are the same."""
        z = self.above[q].sum(1)
        good = (z >= 2).all(1)
        for a in range(len(self.lines)):
            for b in range(a):
                if self.above[a+1, b] or self.above[b+1, a]:
                    good &= z[:, a] != z[:, b]
        return good


def exact(m, family):
    """RSS/2 of a family by the method's own bounded fit (a repeated or full line counts once)."""
    from ptid.method.model import Fitter
    from ptid.method.sets import canonical
    fam = canonical(family)
    return Fitter(m, fam).rss(fam)[0]/2


def descend(m, F, sh, place, cap=200):
    """Best single move, then best exchange, until neither lowers the exact RSS/2. Returns (place, RSS/2, steps)."""
    F.anchor(sh.family(place))
    here, steps = exact(m, sh.family(place)), 0
    while steps < cap:
        for kind in (sh.moves, sh.exchanges):
            _, q = kind(place)
            q = q[sh.ok(q)]
            v = F.rss(sh.Z(q))
            better = None
            for k in np.argsort(v)[:6]:
                e = exact(m, sh.family(q[k]))
                if e < here-1e-6:
                    better = (q[k], e)
                    break
            if better:
                break
        if not better:
            return place, here, steps
        place, here = better
        steps += 1
        F.anchor(sh.family(place))
    return place, here, steps


def mast(tree, truth, n):
    from ptid.method.mast import metrics
    from ptid.method.sets import canonical
    return metrics(canonical([t for t in tree if 2 <= len(t) < n]), canonical(truth), n)["mast_size"]


def phi(x):
    return .5*math.erfc(-x/math.sqrt(2))


def replace_line(m, F, truth, k, n):
    """O2: the best line in place of true line k found by adding, removing and exchanging branches of its node, the others true."""
    line, rest = truth[k], [t for i, t in enumerate(truth) if i != k]
    hold = [t for t in rest if set(line) < set(t)]
    node = min(hold, key=len) if hold else tuple(range(n))
    inner = [t for t in rest if set(t) < set(node)]
    top = [t for t in inner if not any(set(t) < set(s) for s in inner)]
    kids = [set(t) for t in top]+[{i} for i in node if not any(i in t for t in top)]
    state = np.array([kid <= set(line) for kid in kids])
    Zr = np.zeros((len(rest), n), bool)
    for a, t in enumerate(rest):
        Zr[a, list(t)] = True
    K = np.zeros((len(kids), n), bool)
    for a, kid in enumerate(kids):
        K[a, list(kid)] = True
    join = lambda s: tuple(np.flatnonzero(K[s].any(0)).tolist())
    F.anchor(truth)
    start = here = exact(m, truth)
    toggles, steps = None, 0
    while steps < 100:
        d = len(kids)
        A = np.repeat(state[None], d, 0) ^ np.eye(d, dtype=bool)
        i, j = np.array([(a, b) for a in np.flatnonzero(state) for b in np.flatnonzero(~state)]).reshape(-1, 2).T
        E = np.repeat(state[None], len(i), 0)
        E[np.arange(len(i)), i], E[np.arange(len(i)), j] = False, True
        q = np.vstack([A, E])
        s = q.sum(1)
        fine = (s >= 2) & (s <= d-1)
        L = (q@K.astype(int)) > 0
        v = np.full(len(q), np.inf)
        idx = np.flatnonzero(fine)
        for a in range(0, len(idx), 1500):
            t = idx[a:a+1500]
            v[t] = F.rss(np.concatenate([np.repeat(Zr[None], len(t), 0), L[t][:, None, :]], 1))
        if toggles is None:
            near = [t for t in np.argsort(v)[:4] if np.isfinite(v[t])]                  # one branch in or out, or two exchanged
            toggles = min((exact(m, [*rest, join(q[t])]) for t in near), default=math.nan)-start
        better = None
        for t in np.argsort(v)[:6]:
            if np.isfinite(v[t]):
                e = exact(m, [*rest, join(q[t])])
                if e < here-1e-6:
                    better = (q[t], e)
                    break
        if not better:
            break
        state, here = better
        steps += 1
        F.anchor([*rest, join(state)])
    best = join(state)
    return dict(best=list(best), gain=start-here, left_out=len(set(line)-set(best)), put_in=len(set(best)-set(line)), toggle=toggles, branches=len(kids))


def o23(feeders, days, out, ohm=C.NEW, start=0, rf2=None):
    """start None: E15's own start day, for a direct comparison with the stored runs (with ohm = 1 milliohm). rf2: RF2's rows, whose readings are used."""
    from rf3_events import readings
    res = []
    for x in feeders:
        for k in C.DRAWS:
            for d in days:
                if rf2:
                    f, data, m = M.of_row(rf2[x, k, d])
                else:
                    f = C.make(x, k, d, start, ohm)
                    data = C.history(f)
                    m = M.model(data)
                c = M.on(m, readings(f, random=0., fixed=False))
                truth, n = sorted(f.truth()[0], key=lambda t: (-len(t), t)), f.n
                F, Fc, sh = Fast(m), Fast(c), Shape(truth, n)
                r = dict(feeder=x, draw=k, days=d, ohm=ohm, start=f.start, n=n, beta=m.beta, lines=[], customers=[])
                base, basec = exact(m, truth), exact(c, truth)
                # O2 and its clean part
                for a, t in enumerate(truth):
                    rest = [s for s in truth if s != t]
                    q = replace_line(m, F, truth, a, n)
                    qc = replace_line(c, Fc, truth, a, n)
                    r["lines"].append(dict(line=list(t), D=exact(m, rest)-base, D_clean=exact(c, rest)-basec, best=q, toggle_clean=qc["toggle"], gain_clean=qc["gain"]))
                # O3's single moves: how far apart is a customer's true place from every other one
                Fc.anchor(truth)
                F.anchor(truth)
                mv, q = sh.moves(sh.place)
                good = sh.ok(q)
                Sc, Sn = Fc.rss(sh.Z(q))-basec, F.rss(sh.Z(q))-base
                for i in range(n):
                    at = [j for j, (a, _) in enumerate(mv) if a == i and good[j]]
                    lone = not at                                  # it alone tells two lines apart: without it they are one line
                    at = at or [j for j, (a, _) in enumerate(mv) if a == i and sh.above[q[j]].sum(0).min() >= 2]
                    for j in sorted(at, key=lambda j: Sc[j])[:2]:                # the closest places by the method's own fit
                        Sc[j] = exact(c, sh.family(q[j]))-basec
                    b = min(at, key=lambda j: Sc[j])
                    r["customers"].append(dict(place=int(sh.place[i]), to=int(mv[b][1]), S=float(Sc[b]), seen=float(min(Sn[j] for j in at)), lone=lone,
                                               p=min(1., sum(phi(-math.sqrt(max(Sc[j], 0.)/2)) for j in at))))
                # O3: assignment from the truth and from five disturbed starts
                rng = np.random.default_rng([20261225, k, d, n])
                got = [descend(m, F, sh, sh.place.copy())]
                for _ in range(5):
                    p = sh.place.copy()
                    who = rng.choice(n, n//5, replace=False)
                    p[who] = rng.integers(0, len(truth)+1, len(who))
                    if sh.ok(p[None])[0]:
                        got.append(descend(m, F, sh, p))
                p, v, _ = min(got, key=lambda t: t[1])
                r["o3"] = dict(kept=mast(sh.family(p), truth, n), wrong=int((p != sh.place).sum()), gain=base-v, starts=len(got),
                               same=sum(abs(g[1]-v) < 1e-4 for g in got), wrong_from_truth=int((got[0][0] != sh.place).sum()),
                               kept_from_truth=mast(sh.family(got[0][0]), truth, n), moved=[(int(i), int(sh.place[i]), int(p[i])) for i in np.flatnonzero(p != sh.place)])
                res.append(r)
                e = sum(q["p"] for q in r["customers"])
                print(f"{x} draw {k}, {d} days, beta {m.beta:.1f}: O3 keeps {r['o3']['kept']}/{n}, {r['o3']['wrong']} customers wrong (gain {r['o3']['gain']:.1f}; from the truth "
                      f"{r['o3']['wrong_from_truth']}; {r['o3']['same']} of {len(got)} starts agree); expected from the separations {e:.1f}; customers with S < 3: "
                      f"{sum(q['S'] < 3 for q in r['customers'])}", flush=True)
                for q in r["lines"]:
                    print(f"    line of {len(q['line']):2d}: D {q['D']:7.1f} (error-free {q['D_clean']:7.1f}){'' if q['D'] > m.beta else ' below the price'}; best replacement -{q['best']['left_out']} +{q['best']['put_in']} "
                          f"customers gains {q['best']['gain']:.1f}; nearest variant error-free {q['toggle_clean']:.1f}", flush=True)
                Path(out).write_text(json.dumps(res))


def subsets(out, rf2=None):
    """O4, the lines' part: which of the true lines pay the price together, on the readings and on error-free readings, for the stored runs' data
    (own start, 1 milliohm; 8, 12, 16 days) and from the first hour (0.5 milliohm; 8 to 20 days). MAST of the best subset."""
    from ptid.method.model import Fitter
    from ptid.method.sets import canonical
    from rf3_events import readings
    res = []
    for stored in ((True, False) if rf2 is None else (False,)):
        for x in C.FEEDERS:
            for k in C.DRAWS:
                for d in ((8, 12, 16) if stored else C.DAYS):
                    if rf2:
                        f, _, m = M.of_row(rf2[x, k, d])
                    else:
                        f = C.make(x, k, d, None if stored else 0, C.OLD if stored else C.NEW)
                        m = M.model(C.history(f))
                    truth, n = canonical(f.truth()[0]), f.n
                    r = dict(feeder=x, draw=k, days=d, stored=stored, n=n, beta=m.beta, true=len(truth))
                    for name, mm in (("seen", m), ("clean", M.on(m, readings(f, random=0., fixed=False)))):
                        fit = Fitter(mm, truth)
                        sure = [t for t in truth if fit.rss([s for s in truth if s != t])[0]-fit.rss(truth)[0] > 60*m.beta]      # never worth dropping
                        rest = [t for t in truth if t not in sure]
                        best = min(((fit.rss([*sure, *s])[0]/2+m.beta*(len(sure)+len(s)), sorted([*sure, *s])) for a in range(len(rest)+1)
                                    for s in itertools.combinations(rest, a)), key=lambda t: t[0])
                        r[name] = dict(lines=len(best[1]), kept=mast(best[1], truth, n), dropped=[len(t) for t in truth if t not in best[1]])
                    res.append(r)
            print(x, "stored" if stored else "from hour 0", [(r["draw"], r["days"], r["seen"]["kept"], r["seen"]["dropped"], r["clean"]["kept"], r["clean"]["dropped"])
                                                             for r in res if r["feeder"] == x and r["stored"] == stored], flush=True)
    Path(out).write_text(json.dumps(res))


# ------------------------------------------------------------------ O1
def o1(rows, out, only=None):
    from ptid.method import identify as I
    from ptid.method.model import Fitter
    from ptid.method.search import node_price
    from ptid.method.sets import canonical
    from ptid.runs import main_cases as mc
    st = mc.arm_settings(mc.limits("mid"))["WGT"]
    priced = (lambda c: c >= st.node_price_from) if st.node_price_from else (lambda c: c > st.K)         # price_select's rule
    res = []
    for x in open(rows, encoding="utf-8"):
        r = json.loads(x)
        if r["key"].startswith("same") or r["arm"] != "PROP" or r["layout"] not in (only or C.FEEDERS) or r["key"].endswith("|1"):   # F36 at 1 milliohm apart
            continue
        f, _, m = M.of_row(r)
        a = r["arms"]["WGT"]
        n, tup = f.n, lambda L: [tuple(c) for c in L]
        truth, found = canonical(f.truth()[0]), canonical(tup(a["tree"]))
        votes = {}
        for T in r["builder_trees"].values():
            for c in canonical(tup(T)):
                votes[c] = votes.get(c, 0)+1
        pool = {c for c, v in votes.items() if v >= st.first_votes}
        for p in a["passes"]:
            pool |= {c for T in p["log"]["trees"].values() for c in tup(T)} | set(tup(p["added"]))
        pool = canonical(pool | set(found))
        half = m.N/2
        q = dict(key=r["key"], n=n, pool=len(pool), true_in_pool=len(set(truth) & set(pool)), true=len(truth), H_found=r["H"]["found"], kept=mast(found, truth, n))
        for name in ("a", "b"):
            extra = None
            if name == "b":
                w = lambda c: I.parent_width(m, found, c)
                new = [c for c in canonical([*pool, *truth]) if c not in found]
                extra = {c: node_price(m, w(c), st.node_gamma) if priced(w(c)) else 0. for c in new}
            T, info = I.solve(m, canonical([*pool, *truth]), [frozenset(found)], 300., st, extra=extra)
            T = canonical(T)
            value = Fitter(m, T, extra).crit(T)*half
            if name == "b" and value >= q["H_found"]-1e-9:                       # as the Re-selection: the start stays unless the priced score falls
                T = found
            q[name] = dict(H=Fitter(m, T).crit(T)*half, kept=mast(T, truth, n), new_true=len(set(truth) & set(T))-len(set(truth) & set(found)),
                           changed=T != found, status=info["status"], gap=None if info["bound"] is None else (info["crit"]-info["bound"])*half)
        res.append(q)
        print(q["key"], f"pool {q['pool']} (true {q['true_in_pool']} of {q['true']}); kept {q['kept']}/{n}; (a) {q['a']['kept']}, H {q['a']['H']-q['H_found']:+.2f}, true lines "
              f"{q['a']['new_true']:+d}; (b) {q['b']['kept']}, H {q['b']['H']-q['H_found']:+.2f}, true lines {q['b']['new_true']:+d}; gap (a) {q['a']['gap']:.2f}", flush=True)
    Path(out).write_text(json.dumps(res))


def width(ev, rows):
    """The width price that the Re-selection would charge the new lines of the "search" errors (rf3_events.py), beside their gain in H."""
    from ptid.method import identify as I
    from ptid.method.search import node_price
    from ptid.method.sets import canonical
    from ptid.runs import main_cases as mc
    st = mc.arm_settings(mc.limits("mid"))["WGT"]
    E = {r["key"]: r for p in ev for r in json.load(open(p)) if r["best_events"]}
    for x in open(rows, encoding="utf-8"):
        r = json.loads(x)
        if r["key"] in E and r["arm"] == "PROP":
            m, e = M.of_row(r)[2], E[r["key"]]
            found = canonical(tuple(c) for c in r["arms"]["WGT"]["tree"])
            for c in (tuple(c) for i in e["best_events"] for c in e["events"][i]["missing"]):
                w = I.parent_width(m, found, c)
                print(r["key"], f"gain {e['best_gain']:.2f}, line of {len(c)}, {w} branches at its node, width price {node_price(m, w, st.node_gamma)*m.N/2 if w >= st.node_price_from else 0.:.2f}")


def test():
    """The fast score against the method's, on random members of the structure; and the true tree of error-free readings fits to zero."""
    from rf3_events import readings
    for x, d in (("F83", 8), ("F100", 12), ("F36", 8)):
        f = C.make(x, 0, d)
        data = C.history(f)
        m = M.model(data)
        sh, F = Shape(sorted(f.truth()[0]), f.n), Fast(m)
        assert sorted(sh.family(sh.place)) == sorted(f.truth()[0])
        F.anchor(sh.family(sh.place))
        mv, q = sh.moves(sh.place)
        q = q[sh.ok(q)][::7]
        v, e = F.rss(sh.Z(q)), np.array([exact(m, sh.family(p)) for p in q])
        c = M.on(m, readings(f, random=0., fixed=False))
        print(f"{x}: {len(q)} moves, fast less exact: median {np.median(v-e):+.3f}, largest {np.abs(v-e).max():.3f}; rank correlation "
              f"{np.corrcoef(np.argsort(np.argsort(v)), np.argsort(np.argsort(e)))[0, 1]:.5f}; error-free RSS/2 of the truth {exact(c, f.truth()[0]):.2e}")


if __name__ == "__main__":
    a = sys.argv[1:]
    if a[0] == "o1":
        o1(a[1], a[2], a[3].split(",") if len(a) > 3 else None)
    elif a[0] == "o23":
        if a[4:5] == ["rf2"]:
            R = [json.loads(z) for z in open(a[5], encoding="utf-8")]
            o23(a[1].split(","), [int(d) for d in a[2].split(",")], a[3], C.NEW, 0, {(r["layout"], r["draw"], r["days"]): r for r in R if r["arm"] == "PROP" and r["ohm"] == .5})
        elif a[4:] == ["stored"]:
            o23(a[1].split(","), [int(d) for d in a[2].split(",")], a[3], C.OLD, None)
        else:
            o23(a[1].split(","), [int(d) for d in a[2].split(",")], a[3], float(a[4])*1e-3 if len(a) > 4 else C.NEW)
    elif a[0] == "width":
        width(a[2:], a[1])
    elif a[0] == "subsets":
        R = [json.loads(z) for z in open(a[2], encoding="utf-8")] if len(a) > 2 else None
        subsets(a[1], R and {(r["layout"], r["draw"], r["days"]): r for r in R if r["arm"] == "PROP" and r["ohm"] == .5})
    else:
        test()
