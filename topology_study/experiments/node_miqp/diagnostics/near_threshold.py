"""F4 of phase F (EXPERIMENTS.md section 6): near-threshold valuation of the hourly order, open loop (the user's
protocol, 2026-12-05: "Test whether near-threshold questions receive too little probing because of the rival
probability p_R, the cap on credited evidence, or their interaction"). Offline: the frozen method is not changed.

The frozen order maximises J = psi sum_R w_R [kappa(c_R, q_R(u)) - kappa(c_R, q_R(0))] - cost(u) with
w_R = mu_R (phi_R - pi_R) / n * nu_R (probe_cert.question_weights, order, probe_order_exact.order_miqp). Arms:
    arm  multiplier mu_R  cap c_R            normalisation nu_R
    A    2 p_R            delta_R            m / max(delta_R, 0.1)     (frozen)
    B    1                delta_R            m / max(delta_R, 0.1)
    C    2 p_R            max(delta_R, m)    m / max(delta_R, 0.1)
    D    1                max(delta_R, m)    m / max(delta_R, 0.1)
    C'   2 p_R            max(delta_R, m)    m / max(delta_R, m)
    D'   1                max(delta_R, m)    m / max(delta_R, m)
g_R = H_R - H_leader, delta_R = need_R - g_R (need_R = m = 4.6), p_R = 1 / (1 + e^g_R). The cap acts on the order and
the passive terms alike; phi_R - pi_R, kappa_R, the leader rule and the certificate threshold stay as frozen; the
load-placement questions ("load to ...", decided at m + ln 50) keep arm A's weight and cap in every arm.

How (one job per archived 5 + 1 day, development seeds 81-83, sets A and M): the day is replayed in the frozen world
(node_study.Simulator) from its logged start tree with probe_cert.probe_day (the day-end Algorithm 1 is not needed and
not run). Wrappers on probe_cert's `question_weights`, `shrink` and `order` capture each hour's exact inputs; arm A's
order is the frozen policy's own solve and is placed, so the replay follows the frozen trajectory and every arm is
judged at the same state. At each hour with an order problem, arms B, C, D, C', D' are solved with the same solver
(shortlist start, order MIQP, ORDER_SECONDS each, ORDER_GAP); the candidates (the zero order, the logged order of the
archive snapped to the hour's menu, each arm's order) are rescored under all six objectives with the production
scorer (order_value minus cost, after the menu's limits: budget, 12 homes, the power cap, the transformer, the band).
Logged per hour: each arm's J, bound, status and order; the rescoring matrix; per open question g, delta, kappa, p,
pi, phi and each candidate's predicted extra evidence over passive (the kappa-shrunk eq. 13 the order sees; divide by
kappa for eq. 13 as it is). The baseline check: at every hour whose state equals the archive's (the same leader,
questions and gaps to 0.01, every earlier order the same to 0.01 kW), the logged order rescored under arm A must give
the logged J.

Run from topology_study (PYTHONPATH set):
    python -B experiments/node_miqp/diagnostics/near_threshold.py run OUT WORKERS [FEEDER,...|all] [--hours H]
    python -B experiments/node_miqp/diagnostics/near_threshold.py summary OUT [OUT ...]
FEEDER: substrings of the case names (e.g. _s81 for seed 81); --hours: stop after H hours (smoke tests).
Runs at commit 71769df or earlier: it reads probe_cert.odds, probing_settles, A_R and the hourly "terms", removed from
the probing day at OF (2026-12-19).
"""
import os
for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
import math
import platform
import sys
import time
import traceback
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
from types import SimpleNamespace

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import battery_replay as BR                                          # noqa: E402  (case, settings, rows)
from ptid.method import probe                                         # noqa: E402
from ptid.runs import node_probe, probe_cert as P                     # noqa: E402
from ptid.runs import probe_order_exact as X                          # noqa: E402
from ptid.runs.node_study import BASE_KW, M, Simulator, read_rows, write_row   # noqa: E402

ARMS = {"A": ("2p", "delta", .1), "B": ("1", "delta", .1), "C": ("2p", "max", .1), "D": ("1", "max", .1),
        "C'": ("2p", "max", M), "D'": ("1", "max", M)}
ORIGINAL = P.question_weights, P.shrink, P.order


def all_rows(seeds=(81, 82, 83)):
    """The 48 archived 5 + 1 development days (sets A and M)."""
    return [r for s in seeds for r in read_rows(BR.ROWS/f"e4_x5_s{s}.jsonl")
            if (r.get("splits") or {}).get("1", {}).get("days")]


class Stop(Exception):
    pass


class HourSim(Simulator):
    """The frozen world, counting the probing day's hours (probe_day calls hours(start + h, 1, ...) at each hour's end)."""

    def __init__(self, f, start, limit=None):
        super().__init__(f)
        self.start, self.h, self.limit = start, 0, limit

    def hours(self, first, count, order=None, order_q=None):
        out = super().hours(first, count, order, order_q)
        if first >= self.start:
            self.h += 1
            if self.limit is not None and self.h >= self.limit:
                raise Stop
        return out


def arm_inputs(arm, delta, terms, n, load):
    """(weight, cap) of an arm from the hour's frozen terms {k: (a_r, p, pi, phi)}."""
    mu, cap, nu = ARMS[arm]
    w, c = {}, {}
    for k, d in delta.items():
        a_r, p, pi, phi = terms[k]
        if k in load:                                   # load placement: arm A's rule in every arm
            mu_k, c_k, nu_k = 2*p, d, M/max(d, .1)
        else:
            mu_k = 2*p if mu == "2p" else 1.
            c_k = d if cap == "delta" else max(d, M)
            nu_k = M/max(d, nu)
        w[k], c[k] = a_r*mu_k*max(0., phi-pi)/n*nu_k, c_k
    return w, c


def case_of(model, felt, lead, cap_c, fc, up, down, max_total, weight):
    return SimpleNamespace(model=model, lead=felt[lead], rivals={k: felt[k] for k in cap_c}, forecast=fc, up=up,
                           down=down, max_total=max_total,
                           now={k: dict(high=M-c, kind="inside") for k, c in cap_c.items()}, weight=weight)


def rescore(case, groups, u, budget):
    """The production J of order u (order_value minus cost), or None when the menu's limits exclude it."""
    nz = np.flatnonzero(u)
    if not len(nz):
        return 0.
    cost = 0.
    for i in nz:
        c = next((c for a, c in groups.get(int(i), [])[1:] if abs(a-u[i]) < 1e-12), None)
        if c is None:
            return None
        cost += c
    if (cost > budget+1e-9 or np.abs(u).sum() > case.max_total+1e-12 or len(nz) > X.HOMES
            or not node_probe.band_ok([case.lead, *case.rivals.values()], u, case.forecast, case.model.sigma2)):
        return None
    return X.order_value(case, u)-cost


def snap(order_kw, groups, n):
    """The archive's order (kW to 0.01) as the hour's menu offers: each meter's offer within 0.006 kW, or None."""
    u = np.zeros(n)
    for i, a in (order_kw or {}).items():
        i = int(i)
        hit = [b for b, _ in groups.get(i, [])[1:] if abs(b*BASE_KW-a) <= .006]
        if len(hit) != 1:
            return None
        u[i] = hit[0]
    return u


def kw(u):
    return {int(i): round(float(u[i])*BASE_KW, 4) for i in np.flatnonzero(u)}


def install(ctx):
    """probe_cert's question_weights, shrink and order wrapped for one replay (ctx: the job's state)."""
    qw, sh, order = ORIGINAL

    def question_weights(trees, lead, H, delta, n, rate=None, hours=24, reach=None):
        w = qw(trees, lead, H, delta, n, rate, hours, reach)
        phi = P.probing_settles(H, lead, delta, reach, hours)
        terms = {}
        for k, (p, pi) in P.odds(H, lead, delta, rate, hours).items():
            a_r = 1. if P.A_R == "one" else (P.corrected if P.A_R == "mast" else P.moved)(trees[lead], trees[k], n, P.ROOT)
            terms[k] = (a_r, p, pi, phi[k])
        ctx["now"] = dict(terms=terms, gaps={k: H[k]-H[lead] for k in delta}, lead=lead, w=w)
        return w

    def shrink(lead, rival, kappa):
        out = sh(lead, rival, kappa)
        ctx["kappa"][id(out)] = kappa
        return out

    def order_arms(model, felt, lead, delta, fc, up, down, cap, budget, weight=None):
        uA, infoA = order(model, felt, lead, delta, fc, up, down, cap, budget, weight)
        now, h = ctx.pop("now", None), ctx["sim"].h
        if now is None or weight is None:
            return uA, infoA
        try:
            ctx["records"].append(arms_hour(ctx, h, now, model, felt, lead, delta, fc, up, down, cap, budget,
                                            uA, infoA))
        except Exception:                               # an arm's failure must not change the frozen replay
            ctx["records"].append(dict(hour=h, error=traceback.format_exc()[-2000:]))
        ctx["kappa"].clear()
        return uA, infoA

    P.question_weights, P.shrink, P.order = question_weights, shrink, order_arms


def restore():
    P.question_weights, P.shrink, P.order = ORIGINAL


def arms_hour(ctx, h, now, model, felt, lead, delta, fc, up, down, cap, budget, uA, infoA):
    """One hour's six arms at the frozen state (see the module's docstring)."""
    order = ORIGINAL[2]
    n, terms = model.n, now["terms"]
    load = {k for k in delta if P.target(k) != M}
    zero = np.zeros(n)
    res, cands = {}, {"zero": zero, "A": zero if uA is None else uA}
    inputs = {a: arm_inputs(a, delta, terms, n, load) for a in ARMS}
    wA = inputs["A"][0]
    worst = max((abs(wA[k]-now["w"][k]) for k in delta), default=0.)
    res["A"] = dict(infoA, order=kw(cands["A"]))
    for a in ARMS:
        if a == "A":
            continue
        w, c = inputs[a]
        u, info = order(model, felt, lead, c, fc, up, down, cap, budget, w)
        cands[a] = zero if u is None else u
        res[a] = dict(info, order=kw(cands[a]))
    cases = {a: case_of(model, felt, lead, inputs[a][1], fc, up, down, cap, inputs[a][0]) for a in ARMS}
    groups = X.menu(cases["A"], budget)
    arch = ctx["archive"][h] if h < len(ctx["archive"]) else {}
    logged = snap(arch.get("order"), groups, n)
    if logged is not None:
        cands["logged"] = logged
    names, seen = [], []                                # distinct candidates, in order
    for k, u in cands.items():
        dup = next((j for j, v in seen if np.array_equal(u, v)), None)
        names.append((k, dup))
        if dup is None:
            seen.append((k, u))
    score = {a: {k: (None if (v := rescore(cases[a], groups, u, budget)) is None else round(v, 4)) for k, u in seen}
             for a in ARMS}
    seps = {k: probe.separation(felt[lead], felt[k], model.sigma2) for k in delta}
    e0 = P.evidence(seps, zero)
    evid = {k: {q: round(e-e0[q], 4) for q, e in P.evidence(seps, u).items()} for k, u in seen}
    for a in ARMS:
        r = res[a]
        r["cost"] = round(P.cost_of(cands[a]), 3) if np.any(cands[a]) else 0.
    # the state against the archive: the same leader, questions, gaps to 0.01 and every earlier order to 0.01 kW
    same = (arch.get("lead") == lead and set(arch.get("open") or {}) == set(delta)
            and all(abs(arch["open"][k]-round(now["gaps"][k], 2)) <= .011 for k in delta)
            and ctx["same_orders"])
    kap = {k: ctx["kappa"].get(id(felt[k]), 1.) for k in delta}
    return dict(hour=h, lead=lead, budget=round(budget, 3), same_state=bool(same), weight_check=worst,
                logged=None if logged is None else kw(logged), logged_J=(arch.get("solver") or {}).get("J"),
                q={k: [round(now["gaps"][k], 3), round(delta[k], 3), round(kap[k], 3), round(terms[k][1], 4),
                       round(terms[k][2], 4), round(terms[k][3], 4), int(k in load)] for k in delta},
                arms=res, alias={k: d for k, d in names if d is not None}, score=score, evid=evid)


def job(row, limit=24):
    BR.settings(row)
    f = BR.case(row["feeder"])
    start = f.hours-24
    S = row["splits"]["1"]
    archive = S["days"][-1]["hourly"]
    sim = HourSim(f, start, limit if limit < 24 else None)
    ctx = dict(sim=sim, archive=archive, records=[], kappa={}, same_orders=True)
    t0 = time.perf_counter()
    install(ctx)
    trace = []
    orig_hours = sim.hours

    def hours(first, count, order=None, order_q=None):        # follow the placed orders against the archive's
        if first >= start:
            h = first-start
            o = {} if order is None else {int(i): float(order[i])*BASE_KW for i in np.flatnonzero(order)}
            a = {int(i): v for i, v in ((archive[h].get("order") or {}).items() if h < len(archive) else [])}
            if set(o) != set(a) or any(abs(o[i]-a[i]) > .006 for i in o):
                ctx["same_orders"] = False
            trace.append(dict(hour=h, order={i: round(v, 4) for i, v in o.items()}))
        return orig_hours(first, count, order, order_q)
    sim.hours = hours
    stopped = False
    try:
        _, log, targets, _ = P.probe_day(f, sim, sim.hours(0, start), S["start"]["tree"], start)
    except Stop:
        stopped, log = True, None
    finally:
        restore()
    return dict(feeder=row["feeder"], set="M" if "_M" in row["feeder"] else "A", hours=ctx["records"],
                trace=trace if log is None else [dict(hour=e["hour"], lead=e["lead"], open=e["open"],
                                                      order=e.get("order"), solver=e.get("solver"))
                                                 for e in log],
                stopped_after=limit if stopped else None, seconds=round(time.perf_counter()-t0, 1),
                host=platform.node(), switches=P.run_switches(), arms=ARMS, f4_version=1)


# ------------------------------------------------------------------ summary
def summary(paths):
    rows = [r for p in paths for r in read_rows(p)]
    print(f"{len(rows)} days")
    hrs = [h for r in rows for h in r["hours"] if "error" not in h]
    err = [(r["feeder"], h["hour"]) for r in rows for h in r["hours"] if "error" in h]
    print(f"order hours with all arms: {len(hrs)}; errors: {err[:10]}{' ...' if len(err) > 10 else ''}")
    print(f"weight check (recomputed arm A weight against the frozen): largest difference "
          f"{max((h['weight_check'] for h in hrs), default=0.):.2e}")
    # the archive's own terms (p, pi, delta, phi; logged to 3, 3, 2, 3 decimals): a replay on another machine can
    # reach the same leader, gaps and orders with a different order rate (phi) or passive rate (pi), so the baseline
    # is read on the hours whose terms match too (2026-12-05: the PC's hour 0 of M2p_1 s81 had phi 1.0 for
    # "L25 meter 61" against the archive's 0.613, its order rate 0.025 on the server)
    seeds = sorted({int(r["feeder"].rsplit("_s", 1)[1]) for r in rows})
    arch = {r["feeder"]: r["splits"]["1"]["days"][-1]["hourly"] for r in all_rows(seeds)}

    def terms_match(feeder, h):
        a = arch.get(feeder, [])
        t = (a[h["hour"]].get("terms") or {}) if h["hour"] < len(a) else {}
        return set(t) == set(h["q"]) and all(
            abs(t[k][0]-v[3]) <= .0011 and abs(t[k][1]-v[4]) <= .0011 and abs(t[k][2]-v[1]) <= .011
            and abs(t[k][3]-v[5]) <= .0011 for k, v in h["q"].items())
    for r in rows:
        for h in r["hours"]:
            if "error" not in h:
                h["strict"] = h["same_state"] and terms_match(r["feeder"], h)
    same = [h for h in hrs if h["same_state"]]
    for label, part in (("terms match too", [h for h in same if h["strict"]]),
                        ("terms differ", [h for h in same if not h["strict"]])):
        chk = [(h["score"]["A"].get(h["alias"].get("logged", "logged")), h["logged_J"]) for h in part
               if h["logged"] is not None and h["logged_J"] is not None]
        diffs = [abs(a-b) for a, b in chk if a is not None]
        print(f"baseline, {label}: {len(part)} of the {len(same)} hours at the archive's state (leader, gaps, earlier "
              f"orders); logged order rescored under A vs the logged J on {len(diffs)}: largest |difference| "
              f"{max(diffs, default=float('nan')):.2e}, median {np.median(diffs) if diffs else float('nan'):.2e}; "
              f"logged order not in the menu or infeasible on "
              f"{sum(1 for a, _ in chk if a is None)+sum(1 for h in part if h['logged'] is None and h.get('logged_J'))}")
    ok = [h for h in hrs if h["arms"]["A"].get("J") is not None]
    name = lambda h, k: h["alias"].get(k, k)                  # a candidate's entry (duplicates share the first's)
    print("\n## Each arm's own order (all order hours; zero orders split into proved and time-limited)")
    print("| arm | hours bought | CNY | zero, proved | zero, time limit | J own (sum) | its order under A (sum) | "
          "pooled best under its objective found by another arm |")
    print("| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |")
    for a in ARMS:
        bought = sum(bool(h["arms"][a]["order"]) for h in ok)
        cny = sum(h["arms"][a]["cost"] for h in ok)
        z_opt = sum(not h["arms"][a]["order"] and h["arms"][a].get("status") == "optimal" for h in ok)
        z_tl = sum(not h["arms"][a]["order"] and h["arms"][a].get("status") == "time limit" for h in ok)
        own = sum(h["arms"][a]["J"] for h in ok)
        under_a = sum(h["score"]["A"].get(name(h, a)) or 0. for h in ok)
        better = sum(max((v for v in h["score"][a].values() if v is not None), default=0.)
                     > (h["score"][a].get(name(h, a)) or 0.)+1e-6 for h in ok)
        print(f"| {a} | {bought} | {cny:.0f} | {z_opt} | {z_tl} | {own:.1f} | {under_a:.1f} | {better} hours |")

    # step 2 of the protocol: by six-hour block and distance to m, bought, cost and predicted extra evidence
    bins = ((0., .5), (.5, 1.), (1., 2.), (2., M), (M, math.inf))
    lab = lambda d: next(f"{lo:g}-{hi:g}" for lo, hi in bins if lo < d <= hi) if d > 0 else "<=0"
    keys = [f"{lo:g}-{hi:g}" for lo, hi in bins]
    agg = {}                                    # (arm, block, bin) -> [question-hours, extra evidence]
    hour_agg = {}                               # (arm, block) -> [hours, bought, CNY]
    for h in ok:
        b = h["hour"]//6
        for a in ARMS:
            x = hour_agg.setdefault((a, b), [0, 0, 0.])
            x[0] += 1
            x[1] += bool(h["arms"][a]["order"])
            x[2] += h["arms"][a]["cost"]
            ev = h["evid"][name(h, a)]
            for k, (g, d, kap, p, pi, phi, load) in h["q"].items():
                if load:
                    continue
                y = agg.setdefault((a, b, lab(d)), [0, 0.])
                y[0] += 1
                y[1] += ev.get(k, 0.)
    contrasts = (("A", lambda v: v["A"]), ("B-A", lambda v: v["B"]-v["A"]), ("C-A", lambda v: v["C"]-v["A"]),
                 ("D-B-C+A", lambda v: v["D"]-v["B"]-v["C"]+v["A"]), ("C'-A", lambda v: v["C'"]-v["A"]),
                 ("D'-A", lambda v: v["D'"]-v["A"]))
    print("\n## Bought hours and CNY by six-hour block: arm A, then the contrasts")
    print("| block | hours | " + " | ".join(f"bought {c}" for c, _ in contrasts) + " | "
          + " | ".join(f"CNY {c}" for c, _ in contrasts) + " |")
    print("| --- | ---: | " + " | ".join("---:" for _ in range(2*len(contrasts))) + " |")
    for b in range(4):
        v = {a: hour_agg.get((a, b), [0, 0, 0.]) for a in ARMS}
        bo = {a: v[a][1] for a in ARMS}
        cn = {a: v[a][2] for a in ARMS}
        print(f"| {6*b:02d}-{6*b+5:02d} | {v['A'][0]} | " + " | ".join(f"{fn(bo):+d}" if c != "A" else f"{fn(bo)}"
                                                                      for c, fn in contrasts) + " | "
              + " | ".join(f"{fn(cn):+.0f}" if c != "A" else f"{fn(cn):.0f}" for c, fn in contrasts) + " |")
    print("\n## Predicted extra evidence over passive (kappa-shrunk eq. 13, summed over question-hours), by block and "
          "delta_R = m - g_R (the distance to m); load-placement questions left out")
    print("| block | delta_R | question-hours | " + " | ".join(c for c, _ in contrasts) + " |")
    print("| --- | --- | ---: | " + " | ".join("---:" for _ in contrasts) + " |")
    for b in range(4):
        for key in ["<=0", *keys]:
            v = {a: agg.get((a, b, key), [0, 0.]) for a in ARMS}
            if not v["A"][0]:
                continue
            e = {a: v[a][1] for a in ARMS}
            print(f"| {6*b:02d}-{6*b+5:02d} | {key} | {v['A'][0]} | " + " | ".join(
                f"{fn(e):+.2f}" if c != "A" else f"{fn(e):.2f}" for c, fn in contrasts) + " |")


def main():
    cmd, args = sys.argv[1], sys.argv[2:]
    if cmd == "summary":
        return summary(args)
    limit = 24
    if "--hours" in args:
        i = args.index("--hours")
        limit = int(args[i+1])
        del args[i:i+2]
    out, workers = Path(args[0]), int(args[1])
    only = args[2].split(",") if len(args) > 2 and args[2] != "all" else None
    done = {r["feeder"] for r in read_rows(out)}
    rows = [r for r in all_rows() if r["feeder"] not in done and (only is None or any(x in r["feeder"] for x in only))]
    rows.sort(key=lambda r: -r["splits"]["1"].get("seconds", 0))
    print(f"{len(rows)} days -> {out} (hours {limit})", flush=True)
    with ProcessPoolExecutor(workers) as pool:
        jobs = {pool.submit(job, r, limit): r["feeder"] for r in rows}
        for j in as_completed(jobs):
            try:
                r = j.result()
            except Exception:
                print(f"{jobs[j]}: FAILED\n{traceback.format_exc()}", flush=True)
                continue
            write_row(out, r)
            hs = [h for h in r["hours"] if "error" not in h]
            print(f"{r['feeder']}: {len(hs)} order hours ({sum(h['same_state'] for h in hs)} at the archive's state), "
                  f"errors {len(r['hours'])-len(hs)}; bought A/B/C/D/C'/D' "
                  f"{'/'.join(str(sum(bool(h['arms'][a]['order']) for h in hs)) for a in ARMS)}; {r['seconds']:.0f} s",
                  flush=True)


if __name__ == "__main__":
    main()
