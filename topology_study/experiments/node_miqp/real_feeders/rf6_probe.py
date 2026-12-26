"""RF6, step 1 (PLAN_RF6.md): what the best placed orders could show about the weak lines. A calculation with the true network, no search.

  run CASES OUT.json [PLANS]     CASES F34|0,F95|1,...; PLANS of none, all, one, every, cap (default none,all): 8 passive days, then 3 days
  own CASES RUNS OUT.json        F34 and F95 on P1.1b's days (5 passive days from E15's start, 3 days): PROP's logged orders, none, all
  passive CASES OUT.json         the same measures at 8, 12, 16 and 20 passive days
  pick CASES FOLDER OUT.json     (added later) PROP's own selection step on the readings of the plans, from its tree of the 8 passive days
  redo CASES FOLDER OUT.json     (added 2026-12-26) measure 3 again with RF2's own noise of draw 1, which run() and passive() had left out
  noise CASES FOLDER OUT.json    (added later) the plans' days read with 20 other noise streams: how often the weak lines pay; measure 5 on 5 of them
  bound CASES FOLDER OUT.json    (added later) a generous estimate of D over other plans for one line
  replay FILE.json ...           the logged orders again through the study's own replay, the limits, and D from a plain fit without the method's code
  test                           checks: nested data, hours joined one by one, the order's limits; one day with and without orders

The planner is PROP's own prediction (probe.prediction), menu and limits (probe_order_exact.menu, predictions), its participants and their
delivery (households.world); only the leader is the true tree and the questions are taken from it."""

from __future__ import annotations

import json
import sys
import time
from pathlib import Path
from types import SimpleNamespace

import numpy as np

import rf_cases as C
import rf_model as M
import rf4_oracle as O

FIRST, DAYS, MARGIN, NEAR = 192, 3, 4.6, 3.
GAP, SECONDS = .01, 20.
STREAM = {0: None, 1: 9101}                     # rf2_job.py: draw 1 has its own random meter noise


# ------------------------------------------------------------------ one hour's order
def best_order(case, budget, groups, gap=GAP, seconds=SECONDS):
    """max sum_k w_k |d_k + G_k u|^2 / 2 sigma2 over the offers (one a customer), PROP's limits: customers, power, money, transformer, band."""
    import gurobipy as gp
    from ptid.method.model import env
    from ptid.runs import node_probe, probe_order_exact as X
    ps, n = node_probe.PS, case.model.n
    who = [i for i in groups if len(groups[i]) > 1]
    if not who or not case.rivals:
        return None, dict(status="none")
    Q, c = np.zeros((n, n)), np.zeros(n)
    for k, r in case.rivals.items():
        d, G = case.lead["s"]-r["s"], case.lead["ds"]-r["ds"]
        Q += case.weight[k]*(G.T@G)/2/case.model.sigma2
        c += case.weight[k]*(G.T@d)/case.model.sigma2
    c = c+getattr(case, "toll", 0.)                                             # bound(): the price of a load's energy
    at = [(i, a, cost) for i in who for a, cost in groups[i][1:]]
    U = np.zeros((n, len(at)))
    for j, (i, a, _) in enumerate(at):
        U[i, j] = a
    size, cost = np.array([abs(a) for _, a, _ in at]), np.array([z for _, _, z in at])
    low, high, y, dy = X.predictions(case)
    scale = max(np.abs(Q[np.ix_(who, who)]).max(), 1e-300)*max(size)**2
    with gp.Model(env=env()) as g:
        for key, value in dict(Threads=4, MIPGap=gap, TimeLimit=seconds, NonConvex=2, Seed=1).items():
            g.setParam(key, value)
        z = g.addMVar(len(at), vtype="B")
        v = g.addMVar(len(who), lb=-1., ub=1.)                                   # orders in units of the largest offer
        top = max(size)
        g.addConstr(v*top == U[who]@z)
        for i in who:
            j = [k for k, t in enumerate(at) if t[0] == i]
            g.addConstr(z[j].sum() <= 1)
        g.addConstr(size/top@z <= case.max_total/top)
        g.addConstr(z.sum() <= X.HOMES)
        g.addConstr(cost@z <= budget)
        g.addConstr(U.sum(0)@z <= ps.transformer-case.forecast["pcc"])
        S = dy@U
        keep = (y+np.maximum(S, 0).sum(1) > high) | (y+np.minimum(S, 0).sum(1) < low)       # only rows that can bind
        if keep.any():
            g.addConstr(S[keep]@z <= high-y[keep])
            g.addConstr(S[keep]@z >= low-y[keep])
        W = Q[np.ix_(who, who)]*top**2/scale
        g.setObjective(v@W@v+(c[who]*top/scale)@v, gp.GRB.MAXIMIZE)
        g.optimize()
        if g.SolCount == 0:
            return None, dict(status=int(g.Status))
        u = U@np.round(z.X)
        info = dict(status=int(g.Status), value=float(g.ObjVal*scale), bound=float(g.ObjBound*scale), seconds=round(g.Runtime, 2))
    return (u if np.any(u) and info["value"] > 0 else None), info


# ------------------------------------------------------------------ the questions, from the true tree
class Truth:
    def __init__(self, f):
        self.lines, self.n = sorted(f.truth()[0], key=lambda t: (-len(t), t)), f.n
        self.sh = O.Shape(self.lines, self.n)
        self.mv, self.q = self.sh.moves(self.sh.place)
        self.good = self.sh.ok(self.q)
        self.Z = self.sh.Z(self.q)
        above = [min(self.sh.above[p].sum(0)) for p in self.q]
        self.at = []
        for i in range(self.n):
            a = [j for j, (w, _) in enumerate(self.mv) if w == i and self.good[j]] or [j for j, (w, _) in enumerate(self.mv) if w == i and above[j] >= 2]
            self.at.append(np.array(a, int))

    def D(self, c):
        """The rise of RSS/2 on error-free readings without each line."""
        base = O.exact(c, self.lines)
        return [O.exact(c, [s for s in self.lines if s != t])-base for t in self.lines]

    def near(self, c, F=None, sharp=True):
        """(S, move) of every customer: its closest wrong place on error-free readings."""
        F = F or O.Fast(c)
        base = F.anchor(self.lines)
        v = F.rss(self.Z)-base
        out = []
        for a in self.at:
            if not len(a):
                out.append((np.inf, -1))
                continue
            j = a[np.argsort(v[a])[:2 if sharp else 1]]
            s = [O.exact(c, self.sh.family(self.q[t]))-base for t in j] if sharp else v[j]
            out.append((float(min(s)), int(j[int(np.argmin(s))])))
        return out


def from_truth(m, lines, n):
    """Measure 3: from the true tree, move and exchange customers and drop lines while H falls; lines first or customers first, the lower H."""
    ends = []
    for first in ("lines", "customers"):
        fam, turn = [tuple(t) for t in lines], first
        idle = 0
        while idle < 2 and fam:
            if turn == "lines":
                here = O.exact(m, fam)
                worth = [(O.exact(m, [s for s in fam if s != t])-here-m.beta, t) for t in fam]
                d, t = min(worth)
                if d < -1e-9:
                    fam, idle = [s for s in fam if s != t], 0
                    continue
            else:
                sh = O.Shape(fam, n)
                place, _, steps = O.descend(m, O.Fast(m), sh, sh.place.copy())
                if steps:
                    fam, idle = sh.family(place), -1
            idle, turn = idle+1, "customers" if turn == "lines" else "lines"
        H = O.exact(m, fam)+m.beta*len(fam)
        ends.append((H, fam))
    H, fam = min(ends, key=lambda t: t[0])
    return dict(kept=O.mast(fam, lines, n), lines=len(fam), H=H-O.exact(m, lines)-m.beta*len(lines), exact=len({tuple(sorted(t)) for t in fam} & {tuple(sorted(t)) for t in lines}))


def measure(T, m, clean, data=None):
    """Measures 1 and 2 on the error-free readings (noise scale of m); measure 3 on the noisy readings with their own model."""
    c = M.on(m, clean)
    S = [s for s, _ in T.near(c)]
    out = dict(D=T.D(c), beta=m.beta, S=[min(s, 1e6) for s in S], close=int(sum(s < NEAR for s in S)))
    if data is not None:
        out["end"] = from_truth(m, T.lines, T.n)
    return out


# ------------------------------------------------------------------ probing days
def sims(f, k=0):
    """The feeder's readings with the random noise of draw k in RF2, and without any meter error. run(), passive() and replay() of 2026-12-25 used draw 0's
    noise for both draws; it does not touch D (error-free readings), and redo() repeats measure 3 with the right noise."""
    from ptid.runs.node_study import Simulator
    return C.meter_noise(Simulator(f), stream=STREAM[k]), C.meter_noise(Simulator(f), random=0., fixed=False)


def rebuilt(f, S, plan):
    """The readings of a logged plan: 8 passive days, then its days with its orders."""
    from ptid.runs import probe_cert as P
    if plan["plan"] == "none":
        return S.hours(0, FIRST+24*DAYS)
    data = S.hours(0, FIRST)
    for d in range(DAYS):
        data = P.rebuild_day(f, S, data, FIRST+24*d, [dict(hour=e["hour"], order=e["kw"]) for e in plan["log"] if e["day"] == d], "battery")
    return data


def redo(cases, folder, out):
    from ptid.runs import households, probe_cert as P
    folder, res = Path(folder), []
    R = {r["key"]: r for r in map(json.loads, open(folder/"rf2_rows.jsonl", encoding="utf-8"))}
    plans = [r for n in ("main", "other", "sens") if (folder/f"rf6_{n}.json").exists() for r in json.loads((folder/f"rf6_{n}.json").read_text())]
    share, cap = households.SHARE, P.AGG_SHARE
    for x, k in cases:
        for r in [r for r in plans if (r["feeder"], r["draw"]) == (x, k)]+list(C.DAYS):
            if isinstance(r, int):
                f, data, m = M.of_row(R[f"{x}|{k}|{r}|PROP|0.5"])
                name = str(r)
            else:
                f, name = C.make(x, k, (FIRST+24*DAYS)//24+1), r["plan"]
                households.SHARE, P.AGG_SHARE = 1. if name == "every" else share, 2*cap if name == "cap" else cap
                try:
                    data = rebuilt(f, sims(f, k)[0], r)
                finally:
                    households.SHARE, P.AGG_SHARE = share, cap
                m = M.model(data)
            T = Truth(f)
            res.append(dict(feeder=x, draw=k, plan=name, n=f.n, beta=m.beta, end=from_truth(m, T.lines, f.n)))
            save(out, res)
            print(f"{x}|{k} {name}: from the truth {res[-1]['end']['kept']}/{f.n}, H {res[-1]['end']['H']:+.1f}", flush=True)


def grow(f, plan, first=FIRST, days=DAYS, line=None, own=None, say=""):
    """The days of one plan. Returns (the noisy and the error-free readings after every day, the log)."""
    from ptid.method import probe
    from ptid.runs import households, probe_cert as P, probe_order_exact as X
    from ptid.runs.node_study import BASE_KW, join
    Sn, Sc = sims(f)
    data, clean = Sn.hours(0, first), Sc.hours(0, first)
    if plan == "none":
        return [(Sn.hours(0, first+24*d), Sc.hours(0, first+24*d)) for d in range(1, days+1)], []
    if own:
        out = []
        for d in range(days):
            data, clean = (P.rebuild_day(f, s, x, first+24*d, own[d], "battery") for s, x in ((Sn, data), (Sc, clean)))
            out.append((data, clean))
        return out, [dict(day=d, hour=e["hour"], kw=e.get("order") or {}, cost=e["cost"], delivery=e.get("delivery", {})) for d in range(days) for e in own[d]]
    T, m = Truth(f), M.model(data)
    truth, beta = T.lines, m.beta
    share, cap_share = households.SHARE, P.AGG_SHARE
    households.SHARE = 1. if plan == "every" else share
    P.AGG_SHARE = 2*cap_share if plan == "cap" else cap_share
    out, log, t0 = [], [], time.time()
    try:
        for d in range(days):
            start = first+24*d
            world, cap = households.world(f, Sn, start), P.order_cap(data, f)
            for h in range(24):
                c = M.on(m, clean)
                ask, weight = {}, {}
                D = T.D(c)
                for k, t in enumerate(truth):
                    if k == line or (line is None and D[k] < beta+MARGIN):
                        ask["line", k], weight["line", k] = [s for s in truth if s != t], 1. if line is not None else len(t)/(beta+MARGIN)
                if line is None:
                    for i, (s, j) in enumerate(T.near(c, sharp=False)):
                        if s < MARGIN and j >= 0:
                            ask["customer", i], weight["customer", i] = T.sh.family(T.q[j]), 1./MARGIN
                offers = world.menu(h)
                u, info = None, dict(status="no question")
                if ask:
                    fc = dict(probe.forecast(clean, clean["P"], clean["Q"], start+h), tan=world.tan)
                    case = SimpleNamespace(model=c, lead=probe.prediction(c, truth, fc), rivals={k: probe.prediction(c, F, fc) for k, F in ask.items()}, weight=weight,
                                           forecast=fc, max_total=cap, offers=offers)
                    u, info = best_order(case, 2000., X.menu(case, 2000.))
                dp, dq, delivery = world.deliver(h, u)
                log.append(dict(day=d, hour=h, asked=[sum(k[0] == q for k in ask) for q in ("line", "customer")], solver=info, cap=cap*BASE_KW,
                                kw={} if u is None else {int(i): float(u[i]*BASE_KW) for i in np.flatnonzero(u)}, cost=0. if u is None else world.committed(u, offers),
                                delivery=delivery))
                data, clean = join(data, Sn.hours(start+h, 1, dp, dq)), join(clean, Sc.hours(start+h, 1, dp, dq))
            out.append((data, clean))
            print(f"{say} day {d+1}: {time.time()-t0:.0f} s, questions {log[-1]['asked']}, weak D {[round(x, 1) for x in T.D(M.on(m, clean)) if x < 2*(beta+MARGIN)]}", flush=True)
    finally:
        households.SHARE, P.AGG_SHARE = share, cap_share
    return out, log


def spend(log):
    kw = [e["kw"] for e in log]
    s = [e.get("solver", {}).get("status") for e in log]
    return dict(cny=sum(e["cost"] for e in log), settled=sum((e["delivery"] or {}).get("settled", 0.) for e in log), kwh=sum((e["delivery"] or {}).get("kwh_delivered", 0.) for e in log),
                hours=sum(bool(k) for k in kw), customers=sorted({int(i) for k in kw for i in k}), kw_hour=float(np.mean([sum(map(abs, k.values())) for k in kw])) if kw else 0.,
                cap=log[0].get("cap") if log else None, proved=s.count(2), stopped=s.count(9))


def save(out, res):
    from ptid.runs.node_study import _plain
    Path(out).write_text(json.dumps(res, default=_plain))


def report(r):
    b = r["at"][-1]
    return (f"{r['feeder']}|{r['draw']} {r['plan']}{'' if r['line'] is None else ' line of '+str(r['line'])}: D "+"; ".join(f"{len(t)}: "+" ".join(f"{a['D'][k]:.1f}" for a in r["at"]) for k, t in enumerate(r["lines"])
            if r["line"] is None and b["D"][k] < 40 or r["line"] == k)+f"; beta {b['beta']:.1f}; close {[a['close'] for a in r['at']]}"
            + (f"; from the truth {[a['end']['kept'] for a in r['at'] if 'end' in a]}/{r['n']}" if "end" in b else "")+f"; {r['spend']['cny']:.0f} CNY, {r['spend']['kwh']:.0f} kWh")


def run(cases, out, plans=("none", "all")):
    res = json.loads(Path(out).read_text()) if Path(out).exists() else []
    done = {(r["feeder"], r["draw"], r["plan"], r["line"]) for r in res}
    for x, k in cases:
        f = C.make(x, k, (FIRST+24*DAYS)//24+1)                 # one more day than asked: E15's own case class, equal readings
        T = Truth(f)
        m0 = M.model(sims(f)[0].hours(0, FIRST))
        D0 = T.D(M.on(m0, sims(f)[1].hours(0, FIRST)))
        weak = [a for a, d in enumerate(D0) if d < m0.beta+MARGIN]
        for plan in plans:
            for line in (weak if plan == "one" else [None]):
                if (x, k, plan, line) in done:
                    continue
                days, log = grow(f, plan, line=line, say=f"{x}|{k} {plan} {'' if line is None else len(T.lines[line])}")
                at = []
                for d, (data, clean) in enumerate(days):
                    last = d == DAYS-1 and plan != "one"
                    at.append(measure(T, M.model(data) if last else m0, clean, data if last else None))
                res.append(dict(feeder=x, draw=k, plan=plan, line=line, n=f.n, lines=T.lines, weak=weak, D0=D0, beta0=m0.beta, at=at, spend=spend(log), log=log))
                save(out, res)
                print(report(res[-1]), flush=True)


def passive(cases, out):
    res = json.loads(Path(out).read_text()) if Path(out).exists() else []
    done = {(r["feeder"], r["draw"], r["days"]) for r in res}
    for x, k in cases:
        for d in C.DAYS:
            if (x, k, d) not in done:
                f = C.make(x, k, d)
                T, (Sn, Sc) = Truth(f), sims(f)
                data = Sn.history()
                res.append(dict(feeder=x, draw=k, days=d, n=f.n, lines=T.lines, **measure(T, M.model(data), Sc.history(), data)))
                save(out, res)
                r = res[-1]
                print(f"{x}|{k} {d} days: from the truth {r['end']['kept']}/{f.n}, H {r['end']['H']:+.1f}, lines {r['end']['lines']} ({r['end']['exact']} exact); close {r['close']}; "
                      f"D {[(len(t), round(v, 1)) for t, v in zip(T.lines, r['D']) if v < 30]}", flush=True)


def own(cases, runs, out):
    """P1.1b's three days with PROP's logged orders, without orders, and with the plan "all", on the same passive days."""
    res = []
    for x, k in cases:
        f = C.make(x, k, 9, None, C.OLD)
        T = Truth(f)
        m0 = M.model(sims(f)[0].hours(0, 120))
        days = []
        for d in (1, 2, 3):
            p = [q for q in Path(runs).glob(f"PIPE/ED*/jobs/proposed{'' if d == 1 else d}_{x}_{k}_s81/day.jsonl")]
            assert len(p) == 1, p
            days.append(json.loads(p[0].read_text(encoding="utf-8").splitlines()[0])["splits"]["1"])
        for plan, logged in (("none", None), ("PROP", [s["days"][0]["hourly"] for s in days]), ("all", None)):
            got, log = grow(f, plan, first=120, own=logged, say=f"{x}|{k} {plan}")
            at = [measure(T, m0, clean) for _, clean in got]
            res.append(dict(feeder=x, draw=k, plan=plan, line=None, n=f.n, lines=T.lines, D0=T.D(M.on(m0, sims(f)[1].hours(0, 120))), beta0=m0.beta, at=at, spend=spend(log), log=log if plan == "all" else []))
            save(out, res)
            print(report(res[-1]), flush=True)


def candidates(rows, truth, st):
    """The 8-day run's candidates (rf4_oracle.o1's pool), the lines of PROP's trees at any length, and the true lines."""
    from ptid.method.sets import canonical
    tup = lambda L: [tuple(c) for c in L]
    votes = {}
    for t in rows[8]["builder_trees"].values():
        for c in canonical(tup(t)):
            votes[c] = votes.get(c, 0)+1
    pool = {c for c, v in votes.items() if v >= st.first_votes} | set(truth) | {c for r in rows.values() for c in canonical(tup(r["arms"]["WGT"]["tree"]))}
    for p in rows[8]["arms"]["WGT"]["passes"]:
        pool |= {c for t in p["log"]["trees"].values() for c in tup(t)} | set(tup(p["added"]))
    return canonical(pool)


def pick(cases, folder, out):
    """Added after measure 3 was seen: does PROP's score take the lines that the orders made visible? From PROP's own tree of the 8 passive days, its
    selection step with its prices (rf4_oracle.o1, step b) on the readings of a plan, over the 8-day run's candidates, the lines of PROP's trees at any
    length and the true lines; then customers are moved and exchanged as in measure 3. No new wrong line is searched, so it is still optimistic. On 12, 16
    and 20 passive days it stands beside PROP's real accuracy."""
    from ptid.method import identify as I
    from ptid.method.model import Fitter
    from ptid.method.search import node_price
    from ptid.method.sets import canonical
    from ptid.runs import main_cases as mc
    st = mc.arm_settings(mc.limits("mid"))["WGT"]
    tup, folder = lambda L: [tuple(c) for c in L], Path(folder)
    R = {r["key"]: r for r in map(json.loads, open(folder/"rf2_rows.jsonl", encoding="utf-8"))}
    plans = {(r["feeder"], r["draw"], r["plan"]): r for n in ("main", "other") if (folder/f"rf6_{n}.json").exists() for r in json.loads((folder/f"rf6_{n}.json").read_text())}
    res = []
    for x, k in cases:
        f = C.make(x, k, (FIRST+24*DAYS)//24+1)
        T, truth, n = Truth(f), canonical(f.truth()[0]), f.n
        rows = {d: R[f"{x}|{k}|{d}|PROP|0.5"] for d in C.DAYS}
        found = {d: canonical(tup(r["arms"]["WGT"]["tree"])) for d, r in rows.items()}
        pool, start = candidates(rows, truth, st), found[8]
        for name in ("none", "all", 12, 16, 20):
            if name in C.DAYS:
                m = M.of_row(rows[name])[2]                              # the run's own readings
            else:
                m = M.model(rebuilt(f, sims(f, k)[0], plans[x, k, name]))
            new = [c for c in pool if c not in start]
            w = {c: I.parent_width(m, start, c) for c in new}
            extra = {c: node_price(m, w[c], st.node_gamma) if w[c] >= st.node_price_from else 0. for c in new}
            t0 = time.time()
            S, info = I.solve(m, pool, [frozenset(start)], 60., st, extra=extra)
            S = canonical(S)
            if Fitter(m, S, extra).crit(S) >= Fitter(m, start).crit(start)-1e-12:
                S = start
            sh = O.Shape([t for t in S if 2 <= len(t) < n], n)
            place, _, steps = O.descend(m, O.Fast(m), sh, sh.place.copy(), cap=60)
            end = sh.family(place)
            H = lambda t: O.exact(m, t)+m.beta*len(t)
            weak = [t for t in T.lines if any(set(t) == set(T.lines[a]) for a in plans[x, k, "none"]["weak"])]
            there = lambda t: max(len(set(t) & set(c))/len(set(t) | set(c)) for c in end)
            res.append(dict(feeder=x, draw=k, plan=str(name), n=n, picked=O.mast(S, truth, n), kept=O.mast(end, truth, n), prop=None if name not in C.DAYS else O.mast(found[name], truth, n), prop8=O.mast(start, truth, n),
                            true_lines=len(set(truth) & set(S)), weak=[[len(t), round(there(t), 2)] for t in weak], H=H(end)-H(T.lines), status=info["status"],
                            gap=None if info["bound"] is None else (info["crit"]-info["bound"])*m.N/2, pool=len(pool), steps=steps, seconds=round(time.time()-t0)))
            save(out, res)
            r = res[-1]
            print(f"{x}|{k} {name}: PROP at 8 days {r['prop8']}/{n}; picked {r['picked']}, customers moved {r['kept']}{'' if r['prop'] is None else ' (PROP really '+str(r['prop'])+')'}; true lines {r['true_lines']} of {len(truth)}; weak lines "
                  f"{r['weak']}; H less the truth's {r['H']:+.1f}; gap {-1 if r['gap'] is None else r['gap']:.1f}, {r['seconds']} s", flush=True)


def noise(cases, folder, out, picks=5, lots=range(9000, 9020)):
    """Added with measure 5: one noise record says little. So the plans'
    days are read again with other noise streams: how often each weak line pays its price, alone and with the width price it would have to pay (the other true
    lines there), over 20 streams; and measure 5's selection over the first 5 of them."""
    from ptid.method import identify as I
    from ptid.method.model import Fitter
    from ptid.method.search import node_price
    from ptid.method.sets import canonical
    from ptid.runs import main_cases as mc, probe_cert as P
    st = mc.arm_settings(mc.limits("mid"))["WGT"]
    folder = Path(folder)
    R = {r["key"]: r for r in map(json.loads, open(folder/"rf2_rows.jsonl", encoding="utf-8"))}
    plans = {(r["feeder"], r["draw"], r["plan"]): r for n in ("main", "other") if (folder/f"rf6_{n}.json").exists() for r in json.loads((folder/f"rf6_{n}.json").read_text())}
    res = []
    for x, k in cases:
        f = C.make(x, k, (FIRST+24*DAYS)//24+1)
        T, truth, n = Truth(f), canonical(f.truth()[0]), f.n
        rows = {d: R[f"{x}|{k}|{d}|PROP|0.5"] for d in C.DAYS}
        pool, start = candidates(rows, truth, st), canonical(tuple(c) for c in rows[8]["arms"]["WGT"]["tree"])
        weak = plans[x, k, "none"]["weak"]
        for name in ("none", "all", 20):
            Sn, Sc = sims(f)
            if name == 20:
                Sn, Sc = sims(C.make(x, k, 20))
                data, clean = Sn.history(), Sc.history()
            elif name == "none":
                data, clean = (s.hours(0, FIRST+24*DAYS) for s in (Sn, Sc))
            else:
                data, clean = (s.hours(0, FIRST) for s in (Sn, Sc))
                for d in range(DAYS):
                    log = [dict(hour=e["hour"], order=e["kw"]) for e in plans[x, k, name]["log"] if e["day"] == d]
                    data, clean = (P.rebuild_day(f, s, a, FIRST+24*d, log, "battery") for s, a in ((Sn, data), (Sc, clean)))
            m = M.model(data)
            v0 = np.sqrt(clean["V0sq"])
            true = (clean["P"], clean["Q"], np.sqrt(clean["V0sq"][:, None]-clean["Y"]), v0, clean["Ppcc"]+1j*clean["Qpcc"])
            assert C.digest(Sn.meters.read(0, *true)) == C.digest(data) or np.abs(Sn.meters.read(0, *true)["Y"]-data["Y"]).max() < 1e-12, "not the plan's readings"
            price = []
            for a in weak:
                w = I.parent_width(m, [s for s in T.lines if s != T.lines[a]], T.lines[a])
                price.append(node_price(m, w, st.node_gamma)*m.N/2 if w >= st.node_price_from else 0.)
            t0 = time.time()
            r = dict(feeder=x, draw=k, plan=str(name), n=n, weak=[len(T.lines[a]) for a in weak], beta=m.beta, width=price, D=[], kept=[], there=[], prop8=O.mast(start, truth, n))
            for q, s in enumerate(lots):
                C.meter_noise(Sn, stream=s)
                b = M.on(m, Sn.meters.read(0, *true))
                base = O.exact(b, T.lines)
                r["D"].append([O.exact(b, [t for t in T.lines if t != T.lines[a]])-base for a in weak])
                if q < picks:
                    new = [c for c in pool if c not in start]
                    w = {c: I.parent_width(b, start, c) for c in new}
                    extra = {c: node_price(b, w[c], st.node_gamma) if w[c] >= st.node_price_from else 0. for c in new}
                    S, info = I.solve(b, pool, [frozenset(start)], 30., st, extra=extra)
                    S = canonical(S)
                    S = start if Fitter(b, S, extra).crit(S) >= Fitter(b, start).crit(start)-1e-12 else S
                    sh = O.Shape([t for t in S if 2 <= len(t) < n], n)
                    end = sh.family(O.descend(b, O.Fast(b), sh, sh.place.copy(), cap=60)[0])
                    r["kept"].append(O.mast(end, truth, n))
                    r["there"].append([round(max(len(set(T.lines[a]) & set(c))/len(set(T.lines[a]) | set(c)) for c in end), 2) for a in weak])
            res.append(r)
            save(out, res)
            r["seconds"] = round(time.time()-t0)
            D = np.array(r["D"])
            print(f"{x}|{k} {name}: "+"; ".join(f"line of {len(T.lines[a])}: pays {np.mean(D[:, j] > m.beta):.2f}, with the width price ({price[j]:.1f}) {np.mean(D[:, j] > m.beta+price[j]):.2f}" for j, a in enumerate(weak))
                  + f"; selection keeps {np.mean(r['kept']):.1f}/{n} {r['kept']}; {r['seconds']} s", flush=True)


def bound(cases, folder, out, small=8., tolls=(0., .01, .02, .04, .08, .16)):
    """A generous estimate of what other plans for one line could show, because run() plans hour by hour. D is a minimum over the fits of the tree without
    the line, so for one fixed fit (the one at the end of the line's own plan) the evidence is at least D, whatever the readings. With a fixed fit the hours
    separate: the best order of every hour is taken with every participant fresh every hour (full battery range and load range), the hour's real loads known,
    the offers of the largest size, and no voltage band. A shiftable load cannot run up all day: its net energy is kept below LOAD_KWH a day by a price a kWh
    (a Lagrange multiplier, the same for all loads; the lowest total over the prices counts).
    NOT a strict upper limit: the rebound of a load in later hours is left out, and the study's hourly power limit does not count it."""
    from ptid.method import probe
    from ptid.method.model import Fitter
    from ptid.method.sets import basis, canonical
    from ptid.runs import households as Hh, probe_cert as P
    from ptid.runs.node_study import BASE_KW
    res = []
    plans = {(r["feeder"], r["draw"], r["line"]): r for r in json.loads((Path(folder)/"rf6_one.json").read_text())}
    for x, k in cases:
        f = C.make(x, k, (FIRST+24*DAYS)//24+1)
        T, (Sn, Sc) = Truth(f), sims(f)
        m, base = M.model(Sn.hours(0, FIRST)), Sc.hours(0, FIRST+24*DAYS)
        kind = Hh.draw(f)[0]
        for (xx, kk, line), r in plans.items():
            if (xx, kk) != (x, k) or r["at"][-1]["D"][line] > small:                     # only the lines that stay near or below their price
                continue
            clean = Sc.hours(0, FIRST)
            for d in range(DAYS):
                clean = P.rebuild_day(f, Sc, clean, FIRST+24*d, [dict(hour=e["hour"], order=e["kw"]) for e in r["log"] if e["day"] == d], "battery")
            c, rest = M.on(m, clean), [s for s in T.lines if s != T.lines[line]]
            Pm, Qm = clean["P"].mean(0), clean["Q"].mean(0)
            passive, best = 0., []
            cap = P.order_cap(Sn.hours(0, FIRST), f)
            fc = dict(p=base["P"][0]-Pm, q=base["Q"][0]-Qm, v0sq=base["V0sq"][0], pcc=base["Ppcc"][0], ybar=clean["Y"].mean(0), tan=Hh.order_tan(f))
            L, W = probe.prediction(c, T.lines, fc), probe.prediction(c, rest, fc)                 # ds does not depend on the hour
            S, own = [], []
            for fam in (T.lines, rest):
                fam = canonical([*fam, *basis(c.leaves)])
                th = Fitter(c, fam).rss(fam)[1]
                Z = np.zeros((len(fam), f.n))
                for j, t in enumerate(fam):
                    Z[j, list(t)] = 1.
                w = Z-c.gamma*Z.mean(1, keepdims=True)
                for to, data in ((S, base), (own, clean)):
                    to.append(2*(((data["P"]-Pm)@Z.T)*th[:len(fam)]@w+((data["Q"]-Qm)@Z.T)*th[len(fam):]@w))
            miss = S[0]-S[1]                                                                             # hours x customers, without orders
            each = (miss**2).sum(1)/2/m.sigma2
            same = float(((own[0]-own[1])**2).sum()/2/m.sigma2)                                          # on the plan's own readings: must be D
            passive, loads = float(each.sum()), kind == Hh.LOAD
            def limit(toll):
                total, stopped = passive+toll*Hh.LOAD_KWH*DAYS*int(loads.sum()), 0
                for h in range(FIRST, len(miss)):
                    offers = {}
                    for i in np.flatnonzero(kind != Hh.NONE):
                        up, down = (Hh.BAT_KW/BASE_KW,)*2 if kind[i] == Hh.BATTERY else (Hh.LOAD_KW/BASE_KW, Hh.DEFER*base["P"][h, i])
                        offers[int(i)] = [(0., 0.)]+[(sign*q/4*top, 0.) for q in range(1, 5) for sign, top in ((1., up), (-1., down)) if top > 1e-9]
                    # the voltage band is not asked here (dy = 0): a limit from above
                    lead = dict(L, s=miss[h], y=np.full(f.n, fc["v0sq"]-1.), dy=np.zeros((f.n, f.n)))
                    case = SimpleNamespace(model=c, lead=lead, rivals={0: dict(W, s=np.zeros(f.n))}, weight={0: 1.}, forecast=dict(fc, pcc=0.), max_total=cap, toll=-toll*BASE_KW*loads)
                    _, info = best_order(case, 1e9, offers, .05, 2.)      # the solver's bound is used, so a stopped problem is not underrated
                    total, stopped = total+max(info.get("bound", 0.), 0.), stopped+(info["status"] == 9)
                return total, toll, stopped

            for toll in tolls:
                best.append(limit(toll))
                if len(best) > 1 and best[-1][0] > best[-2][0]:             # convex in the price: past the lowest
                    break
            total, toll, stopped = min(best)
            res.append(dict(feeder=x, draw=k, line=line, size=len(T.lines[line]), reached=T.D(c)[line], limit=total, same=same, free=best[0][0], toll=toll, passive=passive, stopped=stopped))
            save(out, res)
            print(f"{x}|{k} line of {len(T.lines[line])}: reached {res[-1]['reached']:.1f}, the fixed fit gives {same:.1f}; generous estimate {total:.1f} (without the energy limit {best[0][0]:.1f}; the same fixed fit without orders {passive:.1f}); price {toll}; {stopped} stopped", flush=True)


def replay(paths):
    """A plan's logged orders through the study's own replay (probe_cert.rebuild_day): the same D; no order at a customer who takes no part; every
    limit kept; and D again from a plain least-squares fit of the hourly readings, without the method's code."""
    from scipy.optimize import lsq_linear
    from ptid.runs import households, probe_cert as P
    from ptid.runs.node_study import BASE_KW
    for p in paths:
        for r in json.loads(Path(p).read_text()):
            if r["plan"] not in ("all", "one"):
                continue
            f = C.make(r["feeder"], r["draw"], (FIRST+24*DAYS)//24+1)
            Sc, T = sims(f)[1], Truth(f)
            clean = Sc.hours(0, FIRST)
            for d in range(DAYS):
                clean = P.rebuild_day(f, Sc, clean, FIRST+24*d, [dict(hour=e["hour"], order=e["kw"]) for e in r["log"] if e["day"] == d], "battery")
            m = M.model(sims(f)[0].hours(0, FIRST))
            again = T.D(M.on(m, clean))
            kind = households.draw(f)[0]
            used = {int(i) for e in r["log"] for i in e["kw"]}
            assert all(kind[i] != households.NONE for i in used), "a customer who takes no part"
            assert all(len(e["kw"]) <= 12 and sum(map(abs, e["kw"].values())) <= e["cap"]+1e-4 and e["cost"] <= 2000 for e in r["log"]), "a limit"
            v = np.sqrt(clean["V0sq"][:, None]-clean["Y"])
            band = [float(v[:FIRST].min()), float(v[:FIRST].max()), float(v[FIRST:].min()), float(v[FIRST:].max())]
            # the plain fit: 2 P_C r + 2 Q_C x of every line, the service of every customer and the main cable, centred, gamma as the model
            a = r["line"] if r["line"] is not None else r["weak"][0]
            fam = [t for k, t in enumerate(T.lines) if k != a]+[(i,) for i in range(f.n)]+[tuple(range(f.n))]
            Pc, Qc = clean["P"]-clean["P"].mean(0), clean["Q"]-clean["Q"].mean(0)
            Y = clean["Y"]-m.gamma*clean["Y"].mean(1, keepdims=True)
            Y = Y-Y.mean(0)
            cols = []
            for F in (Pc, Qc):
                for t in fam:
                    z = np.zeros(f.n)
                    z[list(t)] = 1.
                    cols.append(np.outer(2*F[:, list(t)].sum(1), z-m.gamma*z.mean()).ravel())
            A = np.column_stack(cols)
            s = np.linalg.norm(A, axis=0)
            s[s == 0] = 1.
            q = lsq_linear(A/s, Y.ravel(), bounds=(0., np.inf), tol=1e-12, max_iter=500)
            plain = 2*q.cost/m.sigma2/2
            stored = [x["D"] for x in r["at"]][-1]
            print(f"{r['feeder']}|{r['draw']} {r['plan']} {r['line']}: largest change of D in the replay {max(abs(x-y)/max(1., abs(y)) for x, y in zip(again, stored)):.1e}; weak line {a}: stored {stored[a]:.2f} "
                  f"(noise scale of {'the longer data' if r['plan'] == 'all' else 'the 8 days'}), replay {again[a]:.2f}, plain fit {plain:.2f}; voltage {band[2]:.3f}-{band[3]:.3f} (days before {band[0]:.3f}-{band[1]:.3f}); used {len(used)}", flush=True)


def test():
    from ptid.runs.node_study import join
    f = C.make("F34", 0, 12)
    Sn, Sc = sims(f)
    a = Sn.hours(0, 192)
    assert C.digest(a) == C.digest(C.history(C.make("F34", 0, 8))), "not nested"
    b = Sn.hours(0, 190)
    for h in (190, 191):
        b = join(b, Sn.hours(h, 1))
    assert C.digest(a) == C.digest(b), "hours joined one by one differ"
    t0 = time.time()
    got, log = grow(f, "all", days=1, say="test")
    print(f"one day {time.time()-t0:.0f} s; {spend(log)}")
    print("solver", [(e["solver"].get("status"), round(e["solver"].get("value", 0.), 3), e["solver"].get("seconds")) for e in log])
    for e in log:
        kw = e["kw"]
        assert len(kw) <= 12 and sum(map(abs, kw.values())) <= e["cap"]+1e-6
    T, m = Truth(f), M.model(a)
    lines = T.lines
    c0, c1 = M.on(m, Sc.hours(0, 192)), M.on(m, got[0][1])
    cn = M.on(m, Sc.hours(0, 216))
    print("true tree on error-free readings", O.exact(c1, lines), "\nD before", np.round(T.D(c0), 2), "\nno orders", np.round(T.D(cn), 2), "\nwith orders", np.round(T.D(c1), 2))
    t0 = time.time()
    print(from_truth(m, lines, f.n), f"{time.time()-t0:.0f} s")


if __name__ == "__main__":
    a = sys.argv[1:]
    cases = [(s.split("|")[0], int(s.split("|")[1])) for s in a[1].split(",")] if a[0] in ("run", "own", "passive", "pick", "redo", "noise", "bound") else []
    if a[0] == "run":
        run(cases, a[2], a[3].split(",") if len(a) > 3 else ("none", "all"))
    elif a[0] == "own":
        own(cases, a[2], a[3])
    elif a[0] == "passive":
        passive(cases, a[2])
    elif a[0] == "pick":
        pick(cases, a[2], a[3])
    elif a[0] == "redo":
        redo(cases, a[2], a[3])
    elif a[0] == "noise":
        noise(cases, a[2], a[3])
    elif a[0] == "bound":
        bound(cases, a[2], a[3])
    elif a[0] == "replay":
        replay(a[1:])
    else:
        test()
