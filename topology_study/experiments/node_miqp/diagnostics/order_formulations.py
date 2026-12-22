"""PROP's order MIQP against the second formulation of the order quality check, under the same 20 s limit
(experiments/node_miqp/P1/PLAN_FORMULATION_COMPARISON.md, 2026-12-22). Offline and development evidence only: PROP is not
changed, no probing day is run.

  check DAY.pkl.gz N SEED                   both against full enumeration on N reduced menus, at the comparison's settings
  same DAY.pkl.gz                           both models accept and refuse the same orders (their limits against the exact ones)
  solve DAY.pkl.gz HOUR [--seed S]          one problem with both
  run DAYSDIR QUALITY.jsonl SAMPLE OUT --workers N [--extra 1,2]   seed 81, its checks, then 82-86
  read QUALITY.jsonl SAMPLE OUT             the registered measures

"product": PROP's formulation, `probe_order_exact.order_miqp`, untouched, as PROP calls it (20 s, 1%, 40 tangents,
12 rounds). "square": the second formulation, `order_quality.second_run`, with the same settings. Both get the same
rebuilt problem, menu, start (`shortlist_exact`), one thread, Gurobi's defaults and seed. gurobipy.Model is replaced in
the process by a subclass that sets the seed and records incumbents, bounds and times for both alike."""

import argparse
import gzip
import json
import math
import pickle
import random
import sys
import time
from collections import Counter
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
from types import SimpleNamespace

import order_quality as Q
import numpy as np

SECONDS, GAP, ROUNDS, CUTS, TOL = 20., .01, 12, 40, 1e-6          # PROP's settings, for both
NAMES = ("product", "square")
MARKS = (1., 2., 5., 10., 20.)                                    # seconds of the profile
BOUND_TOL = (.02, 1e-5)                                           # a bound may lie below the best order by this (CNY, share)


def load(day):
    from ptid.runs import main_cases as mc
    mc.probe_settings((12., 2000., 30000., 20000.), (), "VAL0")
    with gzip.open(day, "rb") as fh:
        return pickle.load(fh)


def problem(c):
    """The menu, its offers in both models' order, and the common start of one saved order problem."""
    from ptid.runs import probe_order_exact as poe
    case, budget = c["case"], c["budget"]
    groups = poe.menu(case, budget)
    offers = [(i, a, k) for i, opts in groups.items() for a, k in opts[1:]]
    t0 = time.perf_counter()
    J0, u0, _ = poe.shortlist_exact(case, budget, groups=groups)
    return case, budget, groups, offers, float(J0), u0, time.perf_counter()-t0


def scored(case, budget, offers, chosen):
    """(J of the original objective, how far the order passes its limits, u) of the binaries at 1."""
    from ptid.runs import probe_order_exact as poe
    u, cost = np.zeros(case.model.n), 0.
    for k in chosen:
        u[offers[k][0]] = offers[k][1]
        cost += offers[k][2]
    if not len(chosen):
        return 0., 0., u
    return float(poe.order_value(case, u)-cost), Q.excess(case, u, cost, budget), u


def traced(call, N, seed):
    """call() with every integer model's seed set and its solves recorded: [(seconds since the call began, the binaries
    at 1)] of the incumbents, and per solve (status, bound, the final incumbent, solver seconds)."""
    import gurobipy as gp
    plain, found, solves, t0 = gp.Model, [], [], time.perf_counter()

    class Traced(plain):
        def optimize(self, callback=None):
            self.update()
            if not self.IsMIP:
                return super().optimize()
            self.Params.Seed = seed
            xs = self.getVars()[:N]

            def keep(model, where):
                if where == gp.GRB.Callback.MIPSOL:
                    found.append((time.perf_counter()-t0, tuple(k for k, v in enumerate(model.cbGetSolution(xs)) if v > .5)))
                if callback is not None:
                    callback(model, where)
            super().optimize(keep)
            last = tuple(k for k, v in enumerate(self.getAttr("X", xs)) if v > .5) if self.SolCount else None
            solves.append((self.Status, float(self.ObjBound), last, float(self.Runtime)))
    gp.Model = Traced
    try:
        call()
    finally:
        gp.Model = plain
    return found, solves, time.perf_counter()-t0


def run_one(name, case, budget, groups, offers, J0, u0, seed, seconds=SECONDS):
    """One formulation on one problem, read by one rule: the order returned is the last solve's incumbent or the start,
    whichever is worth more by the original objective (PROP's own rule, probe_cert.order), and none if both are worth
    less than nothing; the bound is the least of its solves' bounds."""
    from ptid.runs import probe_order_exact as poe
    start = u0 if np.any(u0) else None
    call = ((lambda: poe.order_miqp(case, budget, seconds=seconds, cuts=CUTS, start=start, rounds=ROUNDS, gap=GAP,
                                    groups=groups)) if name == "product" else
            (lambda: Q.second_run(case, budget, start, groups, seconds, gap=GAP, rounds=ROUNDS, cuts=CUTS, tol=TOL)))
    if not offers:
        return dict(V=0., V_seen=0., U=0., status="empty", rounds=0, wall=0., solver=0., over=0., profile=[0.]*len(MARKS),
                    first=0.), np.zeros(case.model.n)
    found, solves, wall = traced(call, len(offers), seed)
    bound = min([b for s, b, _, _ in solves if s in (2, 9)], default=math.inf)
    V, u, over = max(J0, 0.), u0 if J0 > 0 else np.zeros(case.model.n), 0.
    if solves and solves[-1][2] is not None:
        J, over, w = scored(case, budget, offers, solves[-1][2])
        if J > V and over <= Q.LIMIT_TOL:
            V, u = J, w
    known, prof, best, first = {}, [], max(J0, 0.), 0.
    for t, s in found:
        if s not in known:
            J, o, _ = scored(case, budget, offers, s)
            known[s] = J if o <= Q.LIMIT_TOL else -math.inf
    for mark in MARKS:
        prof.append(max([best, *(known[s] for t, s in found if t <= mark)]))
    seen = max([V, *known.values()])
    first = min((t for t, s in found if known[s] >= seen-.01), default=0.) if seen > max(J0, 0.)+.01 else 0.
    return dict(V=V, V_seen=seen, U=bound if math.isfinite(bound) else None,
                status={2: "optimal", 9: "time limit"}.get(solves[-1][0], str(solves[-1][0])), rounds=len(solves),
                wall=round(wall, 3), solver=round(sum(s[3] for s in solves), 3), over=over,
                profile=[round(p, 4) for p in prof], first=round(first, 2)), u


def solve(day, name, hour, seed=0, seconds=SECONDS):
    from ptid.runs.node_study import BASE_KW
    c = load(day)[hour]
    case, budget, groups, offers, J0, u0, t = problem(c)
    order = list(NAMES) if random.Random(f"{name}|{hour}|{seed}").random() < .5 else list(NAMES)[::-1]
    row, us = dict(feeder=name, hour=hour, seed=seed, J0=J0, start_seconds=round(t, 3), offers=len(offers),
                   questions=len(case.rivals), logged=c["J"], logged_status=c["solver"]["status"],
                   logged_bound=c["solver"]["bound"], first_run=order[0]), {}
    for f in order:
        row[f], us[f] = run_one(f, case, budget, groups, offers, J0, u0, seed, seconds)
        row[f]["order"] = Q.describe(us[f], groups, BASE_KW)
    row["same_order"] = bool(np.array_equal(us["product"], us["square"]))
    return row


# ------------------------------------------------------------------ checks on small and full problems
def check(day, n, seed):
    """Both at the comparison's settings against `probe_order_exact.exact` on n reduced menus (order_quality.check's
    draws): the returned order is worth the optimum less at most the 1% stop, and no bound lies below the optimum."""
    from ptid.runs import probe_order_exact as poe
    D, rng, bad, low = load(day), random.Random(seed), 0, 0
    for _ in range(n):
        c = D[rng.choice(sorted(D))]
        case, scale = c["case"], rng.choice([1., 1., 5., 20.])
        some = {i: rng.sample(case.offers[i], min(5, len(case.offers[i])))
                for i in rng.sample(sorted(case.offers), min(6, len(case.offers)))}
        rivals = {k: dict(t, ds=case.lead["ds"]+scale*(t["ds"]-case.lead["ds"])) for k, t in case.rivals.items()}
        case = SimpleNamespace(**{**vars(case), "offers": some, "rivals": rivals})
        if rng.random() < .5:
            case.now = {k: dict(high=case.margin-rng.uniform(.01, .6), kind="inside") for k in case.now}
        budget = rng.choice([c["budget"], 20., 3.])
        groups = poe.menu(case, budget)
        J = poe.exact(case, budget, groups)[0]
        offers = [(i, a, k) for i, opts in groups.items() for a, k in opts[1:]]
        low += any(case.margin-s["high"] < .5 for s in case.now.values())
        for f in NAMES:                                       # without a start, so that each has to find its order
            r, _ = run_one(f, case, budget, groups, offers, 0., np.zeros(case.model.n), 0)
            if r["status"] not in ("optimal", "empty") or r["V"] < J-.0101*abs(J)-.05 or r["V"] > J+.01 or r["U"] < J-.02:
                bad += 1
                print(f"FAILED {f}: optimum {J:.3f}, order {r['V']:.3f}, bound {r['U']}, {r['status']}")
    print(f"{n} reduced menus, {low} with a delta below 1/2: {bad} failures")
    return bad == 0


def same(day, n=40, seed=1):
    """The limits: on n random orders of every hour, near them on purpose, each model (its binaries fixed) is feasible
    exactly where the order keeps the exact limits. Orders within 1e-5 of a limit are left out."""
    import gurobipy as gp
    from ptid.runs import probe_order_exact as poe
    D, rng, bad, tried, inside = load(day), random.Random(seed), 0, 0, 0
    for h in sorted(D)[::4]:
        case, budget, groups, offers, _, _, _ = problem(D[h])
        if not offers:
            continue
        kept, plain = {}, gp.Model

        class Caught(plain):
            def optimize(self, callback=None):
                self.update()
                if self.IsMIP:
                    kept[f] = self
                    raise Q.Done("built")
                super().optimize()
        for f in NAMES:
            gp.Model = Caught
            try:
                (poe.order_miqp(case, budget, groups=groups, gap=GAP) if f == "product" else
                 Q.second_run(case, budget, None, groups, 20., gap=GAP))
            except Q.Done:
                pass
            finally:
                gp.Model = plain
        for _ in range(n):
            who = rng.sample(sorted(groups), min(len(groups), rng.randint(1, 14)))
            chosen = [k for k, o in enumerate(offers) if o[0] in who]
            pick = [rng.choice([k for k in chosen if offers[k][0] == i]) for i in who if any(offers[k][0] == i for k in chosen)]
            u, cost = np.zeros(case.model.n), sum(offers[k][2] for k in pick)
            for k in pick:
                u[offers[k][0]] = offers[k][1]
            low, high, y, dy = poe.predictions(case)
            v = y+dy@u
            worst = max(cost-budget, np.abs(u).sum()-case.max_total, len(pick)-poe.HOMES, (low-v).max(), (v-high).max(),
                        case.forecast["pcc"]+u.sum()-poe.node_probe.PS.transformer)
            if abs(worst) < 1e-5:
                continue
            tried, inside = tried+1, inside+(worst < 0)
            for f in NAMES:
                m = kept[f]
                xs = m.getVars()[:len(offers)]
                for k, x in enumerate(xs):
                    x.LB = x.UB = 1. if k in pick else 0.
                m.Params.TimeLimit = 20.
                plain.optimize(m)
                if (m.SolCount > 0) != (worst < 0):
                    bad += 1
                    print(f"FAILED {f} hour {h}: largest excess {worst:.2e}, status {m.Status}, solutions {m.SolCount}")
        for m in kept.values():
            m.dispose()
    print(f"{tried} random orders, {inside} within every limit: {bad} disagreements")
    return bad == 0


# ------------------------------------------------------------------ the run
def checks(rows, best):
    """The implementation checks on finished rows: [each one broken]."""
    out = []
    for r in rows:
        b, tag = best[r["feeder"], r["hour"]], f"{r['feeder']} {r['hour']}"
        for f in NAMES:
            x = r[f]
            if x["U"] is None or x["U"] < b["B"]-max(BOUND_TOL[0], BOUND_TOL[1]*abs(b["B"])):
                out.append(f"{tag} {f}: bound {x['U']} below the best known order {b['B']:.3f}")
            if x["V"] < r["J0"]-1e-9:
                out.append(f"{tag} {f}: order {x['V']:.3f} below the start {r['J0']:.3f}")
            if x["status"] not in ("optimal", "time limit", "empty"):
                out.append(f"{tag} {f}: status {x['status']}")
            if x["wall"] > 2*SECONDS:
                out.append(f"{tag} {f}: {x['wall']} s")
            if x["over"] > Q.LIMIT_TOL:
                out.append(f"{tag} {f}: last incumbent {x['over']:.1e} past a limit")
            if x["V"] > b["U"]+max(BOUND_TOL[0], BOUND_TOL[1]*abs(b["U"])):
                out.append(f"{tag} {f}: order {x['V']:.3f} above the proved bound {b['U']:.3f}")
        if r["logged_status"] == r["product"]["status"] == "optimal" and r["product"]["V"] < r["logged"]-.0101*abs(r["logged_bound"])-.02:
            out.append(f"{tag}: the product form returns {r['product']['V']:.3f}, PROP had proved {r['logged']:.3f}")
    return out


def run(days, quality, sample, out, workers, extra=()):
    """Every problem of the order quality check once with each formulation: seed 81, its checks, then seeds 82-86; the
    sample's hours again with the extra solver seeds. An error or a broken check in seed 81 ends the run."""
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    best = {(r["feeder"], r["hour"]): r for r in Q.rows_of([quality])}
    where = {k[0]: next(p for d in days if (p := Path(d)/f"{k[0]}.pkl.gz").exists()) for k in best}
    drawn = [(h["feeder"], h["hour"]) for h in json.load(open(sample, encoding="utf-8"))["hours"]]
    assert {Q.seed_of(n) for n, _ in best} <= set(range(81, 87))
    f = out/"rows.jsonl"
    done = {(r["feeder"], r["hour"], r["seed"]) for r in Q.rows_of([f])} if f.exists() else set()
    say = lambda *a: print(time.strftime("%H:%M:%S", time.gmtime()), *a, flush=True)
    blocks = [("seed 81", [(n, h, 0) for n, h in best if Q.seed_of(n) == 81]),
              ("seeds 82-86", [(n, h, 0) for n, h in best if Q.seed_of(n) != 81]),
              ("repeats", [(n, h, s) for s in extra for n, h in drawn if (n, h) in best])]
    errors = 0
    with ProcessPoolExecutor(workers) as pool:
        for title, jobs in blocks:
            todo = [j for j in jobs if j not in done]
            random.Random(Q.SEED).shuffle(todo)
            say(f"{title}: {len(todo)} of {len(jobs)} solves of both formulations to do, {workers} workers")
            fs = {pool.submit(solve, str(where[n]), n, h, s): (n, h, s) for n, h, s in todo}
            for k, j in enumerate(as_completed(fs), 1):
                try:
                    Q.write(f, j.result())
                except Exception as x:
                    errors += 1
                    say(f"ERROR {fs[j]}: {type(x).__name__}: {x}")
                if k % 200 == 0:
                    say(f"{title}: {k} done")
            rows = [r for r in Q.rows_of([f]) if (r["feeder"], r["hour"], r["seed"]) in set(jobs)]
            bad = checks(rows, best)
            for b in bad[:40]:
                say("CHECK", b)
            say(f"CHECKS {title}: {len(rows)} of {len(jobs)} rows, {errors} errors, {len(bad)} broken")
            if title == "seed 81" and (bad or errors or len(rows) < len(jobs)):
                say("STOP: seed 81's checks did not pass; no further problem is solved")
                Q.halt(pool)
                return False
    say("ALL DONE" if not errors else f"ENDED WITH {errors} ERRORS: start it again for the missing rows")
    return not errors


# ------------------------------------------------------------------ the readout
def sign_p(a, b):
    """The exact two-sided sign test of a wins against b."""
    n, k = a+b, min(a, b)
    return min(1., 2*sum(math.comb(n, i) for i in range(k+1))/2**n) if n else 1.


def compared(X, best, draws=10000):
    """The registered measures on the rows X (every problem one count). Best known = the most valuable order of the order
    quality check and of these solves."""
    b = np.array([max(best[r["feeder"], r["hour"]]["B"], r["product"]["V_seen"], r["square"]["V_seen"]) for r in X])
    top = np.array([min(best[r["feeder"], r["hour"]]["U"], r["product"]["U"], r["square"]["U"]) for r in X])
    g = lambda f, k: np.array([r[f][k] for r in X], float)
    groups = sorted({Q.group_of(r["feeder"]) for r in X})
    G = np.array([groups.index(Q.group_of(r["feeder"])) for r in X])
    pick = np.random.default_rng(Q.SEED).integers(0, len(groups), (draws, len(groups)))
    N = np.stack([np.bincount(p, minlength=len(groups)) for p in pick]).astype(float)
    by = lambda a: N@np.bincount(G, np.asarray(a, float), len(groups))
    ci = lambda a: [round(float(q), 4) for q in np.nanpercentile(a, [2.5, 97.5])]
    one, share = np.ones(len(X)), lambda a: round(float(np.mean(a)), 4)
    loss = {f: np.where(b > .01, 1-g(f, "V")/np.where(b > .01, b, 1.), 0.).clip(0.) for f in NAMES}
    out = dict(problems=len(X), new_best=sum(max(r["product"]["V_seen"], r["square"]["V_seen"]) >
                                             best[r["feeder"], r["hour"]]["B"]+.01 for r in X))
    for f in NAMES:
        V, U, w = g(f, "V"), g(f, "U"), g(f, "wall")
        gap = np.where(U-V > .01, (U-V)/np.maximum(np.abs(U), 1e-9), 0.)
        out[f] = dict(pooled_loss=round(float(1-V.sum()/b.sum()), 5), pooled_loss_ci=ci(1-by(V)/by(b)), mean_loss=share(loss[f]),
                      pooled_proved_loss=round(float(1-V.sum()/top.sum()), 5),
                      median_loss=round(float(np.median(loss[f])), 5), over_1=share(loss[f] > .01), over_5=share(loss[f] > .05),
                      best_known=share(V >= b-np.maximum(.01, 1e-4*b)), timeout=share([r[f]["status"] == "time limit" for r in X]),
                      proved_1pct=share(U-V <= .01*np.abs(U)+.01), gap_median=round(float(np.median(gap)), 5),
                      gap_p90=round(float(np.percentile(gap, 90)), 4), gap_pooled=round(float(1-V.sum()/U.sum()), 4),
                      bound_over_best=round(float(U.sum()/b.sum()), 4),
                      wall=[round(float(q), 2) for q in np.percentile(w, [25, 50, 75, 90])], wall_mean=round(float(w.mean()), 2),
                      wall_geo=round(float(np.exp(np.log(w+1).mean())-1), 2), wall_total_h=round(float(w.sum()/3600), 3),
                      over_25s=sum(r[f]["wall"] > SECONDS+5. for r in X), solver_mean=round(float(g(f, "solver").mean()), 2), rounds=round(float(g(f, "rounds").mean()), 2),
                      profile={str(int(t)): round(float(1-sum(r[f]["profile"][k] for r in X)/b.sum()), 5)
                               for k, t in enumerate(MARKS)},
                      seen_gain=round(float((g(f, "V_seen")-V).sum()/b.sum()), 6),
                      past_limit=sum(r[f]["over"] > 1e-9 for r in X))
    d, tiny, ref = g("square", "V")-g("product", "V"), np.maximum(.01, 1e-4*b), np.maximum(b, 1e-9)
    big = lambda s, q: (s*d > .01) & (s*d/ref > q)
    net = np.bincount(G, big(1, .01).astype(float)-big(-1, .01), len(groups))
    to = np.array([(r["product"]["status"] == "time limit")-(r["square"]["status"] == "time limit")+0. for r in X])
    out["square against product"] = dict(
        better=int((d > tiny).sum()), worse=int((d < -tiny).sum()), equal=int((np.abs(d) <= tiny).sum()),
        better_1=int(big(1, .01).sum()), worse_1=int(big(-1, .01).sum()), better_5=int(big(1, .05).sum()),
        worse_5=int(big(-1, .05).sum()), same_order=sum(r["same_order"] for r in X),
        groups_better=int((net > 0).sum()), groups_worse=int((net < 0).sum()),
        groups_p=round(sign_p(int((net > 0).sum()), int((net < 0).sum())), 5),
        loss_saved=round(float(d.sum()/b.sum()), 5), loss_saved_ci=ci(by(d)/by(b)),
        mean_saved=round(float((loss["product"]-loss["square"]).mean()), 5), mean_saved_ci=ci(by(loss["product"]-loss["square"])/by(one)),
        over_5_saved_ci=ci(by((loss["product"] > .05)*1.-(loss["square"] > .05))/by(one)),
        timeout_saved=share(to), timeout_saved_ci=ci(by(to)/by(one)),
        bound_lower=share(g("square", "U") < g("product", "U")-tiny), bound_higher=share(g("square", "U") > g("product", "U")+tiny),
        wall_ratio_geo=round(float(np.exp((np.log(g("square", "wall")+1)-np.log(g("product", "wall")+1)).mean())), 3),
        solved_only_by={f: sum(r[f]["status"] == "optimal" and r[o]["status"] == "time limit" for r in X)
                        for f, o in (("product", "square"), ("square", "product"))})
    c = out["square against product"]
    fav = lambda s: (s*c["loss_saved"] > 0 and min(s*q for q in c["loss_saved_ci"]) > 0
                     and s*(out["product"]["over_5"]-out["square"]["over_5"]) >= 0 and s*(c["better_1"]-c["worse_1"]) > 0
                     and c["groups_p"] < .05 and s*(c["groups_better"]-c["groups_worse"]) > 0
                     and min(s*q for q in c["timeout_saved_ci"]) > 0)
    out["reading"] = "square better" if fav(1) else "product better" if fav(-1) else "mixed"
    return out


def read(quality, sample, out):
    best = {(r["feeder"], r["hour"]): r for r in Q.rows_of([quality])}
    rows = Q.rows_of([Path(out)/"rows.jsonl"])
    drawn = {(h["feeder"], h["hour"]) for h in json.load(open(sample, encoding="utf-8"))["hours"]}
    main, res = [r for r in rows if r["seed"] == 0], {}
    for s in "AM":
        S = [r for r in main if Q.set_of(r["feeder"]) == s]
        parts = {"all": S, "stopped": [r for r in S if r["logged_status"] != "optimal"],
                 "proved": [r for r in S if r["logged_status"] == "optimal"],
                 "seed 81": [r for r in S if Q.seed_of(r["feeder"]) == 81],
                 "drawn": [r for r in S if (r["feeder"], r["hour"]) in drawn]}
        for sd in sorted({r["seed"] for r in rows}-{0}):
            parts[f"drawn, solver seed {sd}"] = [r for r in rows if r["seed"] == sd and Q.set_of(r["feeder"]) == s]
        for p, X in parts.items():
            if X:
                res[f"{s} {p}"] = compared(X, best)
    bad = checks(rows, best)
    a = [r for r in main if r["logged_status"] != "optimal"]
    res["checks"] = dict(rows=len(rows), broken=bad, product_first=sum(r["first_run"] == "product" for r in main),
                         product_equals_logged=sum(abs(r["product"]["V"]-r["logged"]) <= .01 for r in main),
                         product_over_logged_stopped=round(sum(r["product"]["V"] for r in a)/max(sum(r["logged"] for r in a), 1e-9), 5),
                         timed_out_where_prop_proved=sum(r["logged_status"] == "optimal" and
                                                         r["product"]["status"] == "time limit" for r in main),
                         statuses={f: dict(Counter(r[f]["status"] for r in main)) for f in NAMES})
    return res


def main():
    a = argparse.ArgumentParser()
    b = a.add_subparsers(dest="what", required=True)
    p = b.add_parser("check")
    for x in ("day", "n", "seed"):
        p.add_argument(x)
    b.add_parser("same").add_argument("day")
    p = b.add_parser("solve")
    p.add_argument("day")
    p.add_argument("hour", type=int)
    p.add_argument("--seed", type=int, default=0)
    p = b.add_parser("run")
    p.add_argument("days", help="folders with the rebuilt days, with commas")
    for x in ("quality", "sample", "out"):
        p.add_argument(x)
    p.add_argument("--workers", type=int, required=True)
    p.add_argument("--extra", default="")
    p = b.add_parser("read")
    for x in ("quality", "sample", "out"):
        p.add_argument(x)
    a = a.parse_args()
    if a.what == "check":
        sys.exit(0 if check(a.day, int(a.n), int(a.seed)) else 1)
    if a.what == "same":
        sys.exit(0 if same(a.day) else 1)
    if a.what == "solve":
        print(json.dumps(solve(a.day, Path(a.day).name.split(".")[0], a.hour, a.seed)))
    elif a.what == "run":
        extra = [int(s) for s in a.extra.split(",") if s]
        sys.exit(0 if run(a.days.split(","), a.quality, a.sample, a.out, a.workers, extra) else 1)
    else:
        print(json.dumps(read(a.quality, a.sample, a.out), indent=1))


if __name__ == "__main__":
    main()
