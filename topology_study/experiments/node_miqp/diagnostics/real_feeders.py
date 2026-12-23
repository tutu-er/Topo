"""PROP and SB on real feeders with their own loads, 8, 12 and 16 passive days (experiments/node_miqp/P3/PLAN_REAL_FEEDERS.md).
Offline and development evidence only: no probing day, no change to PROP. The reserved feeders are refused (edp_wg).

  base E15_DIR ROB_BASE.jsonl OUT.jsonl   what the runs are checked against: each case's start and data fingerprint, E15's
                                          feeder record (seven feeders), and two stored PROP trees of the main cases
  check BASE.jsonl [--workers N]          rebuild every case and compare its data with the fingerprint (no solver)
  list                                    the runs
  run BASE.jsonl OUT --workers N          two stored PROP trees again (the gate) and all runs, PROP first; restartable
  tuned OUT                               RNJ's and RG's trees again with TOL (see there), before `read`
  read BASE.jsonl OUT                     the registered measures (needs paper/scripts on PYTHONPATH)
  why OUT                                 not registered: why the data prefer PROP's wrong trees (no solver; OUT/why.jsonl)

Cases. Seven feeders of the Non-Synthetic European LV Test System (E15's: F397, F34, F95, F83, F36, F100, F101; 49-78
customers with their own hourly profiles) and, apart, the IEEE European LV Test Feeder (FIEEE; loads drawn from the pool).
Seed 81, two draws. A start day is drawn so that 16 days and a spare day fit in the 20 days of data (E15's --span 16), so
the 8 and 12 days are the first days of the 16. Loads on three phases, linear three-phase power flow, as in E15.

Arms: PROP = main_cases arm WGT, with robustness.py's run budget (3600 s for a node MIQP until the run is 2 h old, 240 s
until 3 h, then 60 s; every row counts the solves it shortened); SB; and, in the SB runs, RNJ and RG with the paper's
8-day tolerances (tuned on seeds 81-83 of the main cases, never on these feeders)."""

import argparse
import copy
import json
import os
import sys
import time
import traceback
import zlib
from collections import Counter, defaultdict
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait
from dataclasses import replace
from pathlib import Path

import robustness as R

FEEDERS, APART = ("F397", "F34", "F95", "F83", "F36", "F100", "F101"), ("FIEEE",)
DAYS, SPAN, SEED81, DRAWS = (8, 12, 16), 16, 81, (0, 1)
ARMS = R.ARMS
TOL = dict(rnj=.40, rg=.32)                          # P1tune/builder_tol_P1.json (903f182), chosen at 8 days on seeds 81-83
# the runs of 2026-12-23 were launched with rnj=.24 (the first grid's choice): `tuned` computes these trees again, the reader uses them
GATE = tuple(("same", x, 81, 0, "PROP") for x in ("A1", "M1"))
SIZE = dict(F34=78, F95=74, F397=68, FIEEE=10)       # for the order of the runs only (others 50; FIEEE is quick)
KEYS = ("P", "Q", "Y", "V0sq", "Ppcc", "Qpcc")


def start_of(layout, draw):
    """E15's start with --span 16 (feeder_case.make_feeder with SPAN_DAYS = 16), which the code at fbe496d lacks."""
    import numpy as np
    from ptid.runs import main_cases as mc
    from ptid.runs.node_study import SEED
    rng = np.random.default_rng([SEED, 15, zlib.crc32(f"edp_feeder_{layout}_{draw}|{SEED81}".encode())])
    if layout == "FIEEE":                            # its profiles are drawn first, from the same stream
        rng.choice(mc.pool_profiles("dev").shape[0], 55, replace=False)
    hours = mc.pool_profiles("dev").shape[1]
    return 24*int(rng.integers(0, (hours-1-24*(SPAN+1))//24+1))


def make(layout, draw, days):
    import edp_wg
    from ptid.runs import feeder_case as FC
    if layout not in FEEDERS+APART or days not in DAYS or draw not in DRAWS:
        raise SystemExit(f"refused: {layout}, draw {draw}, {days} days")
    edp_wg.check_case(layout, SEED81)                # never a reserved feeder
    edp_wg.register()
    f = replace(FC.make_feeder(layout, SEED81, draw), start=start_of(layout, draw), hours=24*days)
    if f.start+f.hours+24 >= 481:
        raise SystemExit(f"{f.name}: {days} days from hour {f.start} do not fit")
    return f


def jobs():
    return [(x, k, d, a) for d in DAYS for x in FEEDERS+APART for k in DRAWS for a in ARMS]


def key(j):
    return "|".join(map(str, j))


def order(j):
    """PROP first, the largest feeder first; then SB, the smallest first. A run's peak memory is about 6 T n^2 (n + 1) / 2
    numbers of 8 bytes (0.6 GB for 51 meters and 8 days, 4.4 GB for 78 meters and 16 days), so the large SB runs
    must not start beside every PROP run: with 50 workers the PROP runs together need at most about 80 GB."""
    size = SIZE.get(j[0], 50)*j[2]
    return (1, size) if j[3] == "SB" else (0, -size)


def fingerprint(data):
    """Random projections of the readings: equal data give equal numbers to rounding, on any machine."""
    import numpy as np
    rng, out = np.random.default_rng(20261223), {}
    for k in KEYS:
        a = np.asarray(data[k], float)
        out[k] = [float((a*rng.normal(size=a.shape)).sum()), float(np.sqrt((a*a).sum()))]
    return out


def same_data(a, b):
    return all(abs(a[k][0]-b[k][0]) < 1e-9*b[k][1] and abs(a[k][1]-b[k][1]) < 1e-9*b[k][1] for k in KEYS)


def case_id(layout, draw, days):
    return f"{layout}_{draw}@{days}"


def solve(j, want, stub=None):
    """One run: main_cases.one, and what the reading needs beside it."""
    import edp_wg                                    # noqa: F401  (registers the feeders in this process, via make)
    from ptid.method import search
    from ptid.method.sets import canonical
    from ptid.runs import main_cases as mc
    from ptid.runs.node_study import Simulator, model_of, score
    layout, draw, days, arm = j
    f = make(layout, draw, days)
    data = Simulator(f).history()
    print_ = fingerprint(data)
    assert same_data(print_, want), "the data differ from the prepared case"
    if stub:
        return stub(j, f)
    old = search._params
    search._params = B = R.Budget(old, R.STEPS)
    try:
        row = mc.one(f, "mid", 60., (ARMS[arm],))
    finally:
        search._params = old
    model, _ = model_of(data)
    tree, truth = canonical(tuple(C) for C in row["arms"][ARMS[arm]]["tree"]), canonical(f.truth()[0])
    h, false, tuned = float(score(model, truth)), [], {}
    if arm == "PROP":                                # every false cabinet line, certified as the method certifies its lines
        import wrong_cert_check as W
        found, bad = W.false_cabinets(f, tree)
        false = W.certify_all(model, found, bad, f.n, 60.)
    else:
        import builder_tol as BT
        g = BT.geometry(data["P"], data["Q"], data["Y"], data["V0sq"])
        tuned = {b: [list(C) for C in BT.tuned(g, b, t)] for b, t in TOL.items()}
    row.update(key=key(j), layout=layout, draw=draw, days=days, arm=arm, fingerprint=print_, false_cabinets=false,
               tuned_builders=tuned, H=dict(found=float(score(model, tree)), true=h),
               evidence=[[list(C), float(score(model, [D for D in truth if D != C]))-h] for C in truth],
               budget=dict(shortened=dict(B.cut), steps=[list(s) for s in R.STEPS[:2]]))
    return row


def guarded(j, want, stub=None):
    t0 = time.time()
    try:
        if j[0] == "same":
            return dict(R.solve((1, *j), stub), wall=time.time()-t0)
        return dict(solve(j, want, stub), wall=time.time()-t0)
    except BaseException:
        return dict(key=key(j), failed=traceback.format_exc(), wall=time.time()-t0)


# ------------------------------------------------------------------ what the runs are checked against
def base(e15, rob, out):
    from ptid.runs.node_study import Simulator, feeder_dict
    stored = {}
    for d in DAYS:
        for r in R.rows(Path(e15)/f"e15_span16_d{d}_81.jsonl"):
            _, _, _, x, k, _, _ = r["feeder"]["name"].split("_")
            stored[x, int(k), d] = r
    n = Counter()
    with open(out, "w", encoding="utf-8", newline="\n") as fh:
        for x in FEEDERS+APART:
            for k in DRAWS:
                for d in DAYS:
                    f, r = make(x, k, d), stored.get((x, k, d))
                    now = json.loads(json.dumps(feeder_dict(f), default=list))
                    if x in FEEDERS:
                        bad = [q for q, v in r["feeder"].items() if now.get(q) != v]
                        if bad:
                            raise SystemExit(f"{case_id(x, k, d)}: {bad} differ from E15's record")
                        n["records equal to E15's"] += 1
                    fh.write(json.dumps(dict(case=case_id(x, k, d), name=f.name, start=f.start, n=f.n,
                                             fingerprint=fingerprint(Simulator(f).history()),
                                             builders=r and r["builder_trees"],
                                             X240=r and r["arms"]["X240"]["tree"]))+"\n")
                    n["cases"] += 1
        for r in R.rows(rob):
            if r["arm"] == "PROP" and r["case"] in R.SAME:
                fh.write(json.dumps(r)+"\n")
                n["stored PROP trees"] += 1
    print(dict(n))
    if n["cases"] != 48 or n["records equal to E15's"] != 42 or n["stored PROP trees"] != 2:
        raise SystemExit("incomplete")


def load_base(path):
    B = {r["case"]: r for r in R.rows(path)}
    return {c: r for c, r in B.items() if "fingerprint" in r}, {(c, "PROP"): r for c, r in B.items() if "fingerprint" not in r}


def check_one(a):
    (x, k, d), want = a
    from ptid.runs.node_study import Simulator
    return case_id(x, k, d), same_data(fingerprint(Simulator(make(x, k, d)).history()), want)


def check(path, workers):
    B, _ = load_base(path)
    J = [((x, k, d), B[case_id(x, k, d)]["fingerprint"]) for x in FEEDERS+APART for k in DRAWS for d in DAYS]
    with ProcessPoolExecutor(workers) as pool:
        out = dict(pool.map(check_one, J))
    bad = sorted(c for c, ok in out.items() if not ok)
    print(f"{len(out)} cases rebuilt, {len(bad)} differ {bad}")
    return 1 if bad or len(out) != 48 else 0


def problems(rows, B, S):
    """What is wrong with the finished runs. Results are not looked at, except the gate's two stored trees."""
    gate = [r for r in rows if r["key"].startswith("same|")]
    bad = R.problems(gate, S)
    for r in rows:
        if r["key"].startswith("same|"):
            continue
        if r.get("failed"):
            bad.append(f"{r['key']}: failed")
            continue
        f, a = r["feeder"], r["arms"][ARMS[r["arm"]]]
        want = [("hours", f["hours"], 24*r["days"]), ("start", f["start"], B[case_id(r["layout"], r["draw"], r["days"])]["start"]),
                ("penalty", r["penalty"]["kind"], "p2"), ("eta hours", r["penalty"]["eta_hours"], None),
                ("N", r["penalty"]["N"], f["n"]*24*r["days"]), ("changed files", r["code"]["dirty"], False),
                ("three phases", f["three_phase"], True), ("tree", isinstance(a["tree"], list), True)]
        bad += [f"{r['key']}: {k} is {x}, not {y}" for k, x, y in want if x != y]
    return bad


def run(basefile, out, workers, stub=None, poll=60., hours=12.):
    """Everything at once, the gate first, then `order`. A problem stops new runs; a gate run that does
    not return its stored tree also ends this script's own workers."""
    B, S = load_base(basefile)
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    path, J = out/"rows.jsonl", [*GATE, *jobs()]
    say = lambda *x: print(time.strftime("%FT%TZ", time.gmtime()), *x, flush=True)
    have = {r["key"] for r in R.rows(path) if not r.get("failed")}
    todo = [j for j in J if key(j) not in have]
    todo.sort(key=lambda j: (-1, 0) if j[0] == "same" else order(j))
    say(f"{len(J)} runs, {len(have)} done, {len(todo)} to run; {workers} workers")
    want = lambda j: None if j[0] == "same" else B[case_id(*j[:3])]["fingerprint"]
    gate, stop, t0 = {key(j) for j in GATE} <= have, False, time.time()
    pool = ProcessPoolExecutor(workers)
    live = {pool.submit(guarded, j, want(j), stub): j for j in todo}
    while live:
        done, _ = wait(live, timeout=poll, return_when=FIRST_COMPLETED)
        for fu in done:
            j, r = live.pop(fu), fu.result()
            R.write(path, r)
            say(key(j), "FAILED" if r.get("failed") else "", f"{r['wall']/60:.1f} min")
        if done and not stop:
            rows = list({r["key"]: r for r in R.rows(path)}.values())
            bad = problems(rows, B, S)
            if bad:
                stop = True
                say("PROBLEMS, no new run starts:", *bad[:10])
                if any(x.startswith("same|") for x in bad):
                    say("the gate failed: this script and its workers end now")
                    for p in list(pool._processes.values()):
                        p.terminate()
                    os._exit(1)                      # the pool's own thread cannot end cleanly after this
                live = {fu: j for fu, j in live.items() if not fu.cancel()}
            elif not gate and {key(j) for j in GATE} <= {r["key"] for r in rows}:
                gate = True
                say("GATE PASSED: both stored PROP trees returned")
        if not stop and time.time()-t0 > hours*3600:
            stop = True
            live = {fu: j for fu, j in live.items() if not fu.cancel()}
            say(f"{hours} h: no new run starts, {len(live)} still run")
    pool.shutdown()
    rows = {r["key"]: r for r in R.rows(path)}
    bad, missing = problems(rows.values(), B, S), [key(j) for j in J if key(j) not in rows]
    say(f"ENDED: {len(rows)} of {len(J)} runs, {len(bad)} problems, {len(missing)} missing")
    return 0 if gate and not bad and not missing else 1


# ------------------------------------------------------------------ why the data prefer a wrong tree (not registered)
FRESH = 10                                           # noise draws other than the run's


def _why(x):
    """How far the truth beats PROP's tree, H(PROP's) - H(truth), on four versions of the run's readings: without any meter error;
    with the meters' fixed gain errors only; as the run had them; and (mean and wins) with FRESH other noise draws. The loads, the
    network and the model's noise scale (sigma2, gamma) and line price are the run's own in all four."""
    import numpy as np
    from ptid.method.model import Fitter
    from ptid.method.sets import canonical
    from ptid.runs.node_study import Simulator, model_of
    k, layout, draw, days, want, found, others = x
    f = make(layout, draw, days)
    S = Simulator(f)
    data, noisy = S.history(), dict(vars(S.meters.base))
    if not same_data(fingerprint(data), want):
        raise SystemExit(f"{k}: the data differ from the run's")
    run, load = model_of(data)
    assert not load, "the unmetered load is modelled"
    truth, found = canonical(f.truth()[0]), canonical(tuple(C) for C in found)
    others = {a: canonical(tuple(C) for C in T) for a, T in others.items()}
    all_lines = {*truth, *found, *(C for T in others.values() for C in T)}

    def H(d, trees):
        m = copy.copy(run)                           # Model.__init__'s data on the run's gamma, sigma2 and line price
        m.Pt, m.Qt = d["P"]-d["P"].mean(0), d["Q"]-d["Q"].mean(0)
        Y = d["Y"]-m.gamma*d["Y"].mean(1, keepdims=True)
        m.Yt = Y-Y.mean(0)
        m.yy = float(np.sum(m.Yt**2))/m.sigma2
        fit = Fitter(m, all_lines)
        return [fit.crit(T)*m.N/2 for T in trees]
    lead = lambda d: (lambda a, b: b-a)(*H(d, (truth, found)))
    out = dict(key=k, n=f.n, price=run.beta*(len(found)-len(truth)), seen=lead(data),
               others={a: H(data, (T,))[0]-H(data, (found,))[0] for a, T in others.items()})
    fresh = []
    for i in range(FRESH):
        S.meters.f = replace(f, seed=9000+i)         # Meters.read takes only the noise stream and n from its case
        fresh.append(lead(S.history()))
    S.meters.f = f
    S.meters.base.v_noise = S.meters.base.pq_noise = 0.
    out["fixed"] = lead(S.history())
    for a in ("v_gain", "v0_gain", "p_gain", "q_gain", "pcc_gain"):
        setattr(S.meters.base, a, 0.*np.asarray(noisy[a]))
    out["clean"] = lead(S.history())
    return dict(out, fresh=float(np.mean(fresh)), fresh_wins=sum(v > 0 for v in fresh))


def cause(w, m=4.6):
    """One word for a wrong tree. m = ln 100, the margin PROP asks for before it certifies a line."""
    if w["seen"] > 1e-6:
        return "search"                              # the truth scores better and was not found
    if w["clean"] < m:
        return "information"                         # even error-free readings favour the truth by less than m
    return "fixed meter errors" if w["fixed"] < m else "noise"


def why(out, workers):
    R_ = {r["key"]: r for r in R.rows(Path(out)/"rows.jsonl") if not r["key"].startswith("same|") and not r.get("failed")}
    J = []
    for k, r in R_.items():
        if r["arm"] == "PROP" and abs(r["H"]["found"]-r["H"]["true"]) > 1e-6:
            see = [C for C, e in r["evidence"] if e > 0]
            J.append((k, r["layout"], r["draw"], r["days"], r["fingerprint"], r["arms"]["WGT"]["tree"],
                      {"SB": R_[k[:-4]+"SB"]["arms"]["SB"]["tree"], "visible lines": see}))
    J.sort(key=lambda x: -SIZE.get(x[1], 50)*x[3])
    with ProcessPoolExecutor(workers) as pool:
        got = list(pool.map(_why, J))
    with open(Path(out)/"why.jsonl", "w", encoding="utf-8") as o:
        o.writelines(json.dumps(dict(g, cause=cause(g)))+"\n" for g in got)
    for g in sorted(got, key=lambda g: g["key"]):
        print(f"{g['key']:18s} lead of the truth: clean {g['clean']:7.1f}  fixed errors {g['fixed']:7.1f}  as run {g['seen']:7.1f}  fresh noise "
              f"{g['fresh']:7.1f} ({g['fresh_wins']}/{FRESH})  price {g['price']:6.1f}  {cause(g)}; H above PROP's: "
              + ", ".join(f"{a} {v:.1f}" for a, v in g["others"].items()))


# ------------------------------------------------------------------ the reading
CASE = {}


def _tuned(x):
    """RG's and RNJ's trees of one case with TOL, on the run's own data (its fingerprint is checked)."""
    import builder_tol as BT
    from ptid.runs.node_study import Simulator
    k, layout, draw, days, want = x
    data = Simulator(make(layout, draw, days)).history()
    if not same_data(fingerprint(data), want):
        raise SystemExit(f"{k}: the data differ from the run's")
    g = BT.geometry(data["P"], data["Q"], data["Y"], data["V0sq"])
    return dict(key=k, tol=TOL, tuned_builders={b: [list(C) for C in BT.tuned(g, b, t)] for b, t in TOL.items()})


def retune(out, workers):
    """OUT/tuned.jsonl: _tuned for every SB run of OUT/rows.jsonl; RG (whose tolerance did not change) must come out as stored."""
    J = [r for r in {r["key"]: r for r in R.rows(Path(out)/"rows.jsonl")}.values()
         if r["key"].endswith("|SB") and not r["key"].startswith("same|") and not r.get("failed")]
    L = lambda T: sorted(tuple(sorted(C)) for C in T)
    with ProcessPoolExecutor(workers) as pool:
        got = list(pool.map(_tuned, [(r["key"], r["layout"], r["draw"], r["days"], r["fingerprint"]) for r in J]))
    bad = [r["key"] for r, t in zip(J, got) if L(r["tuned_builders"]["rg"]) != L(t["tuned_builders"]["rg"])]
    with open(Path(out)/"tuned.jsonl", "w", encoding="utf-8") as o:
        o.writelines(json.dumps(t)+"\n" for t in got)
    print(f"{len(got)} cases, RG differs from the stored tree in {len(bad)} {bad}")
    return 1 if bad else 0


def _measure(x):
    import collect as C
    (layout, draw, days), tree = x
    f = make(layout, draw, days)
    C.case = lambda name: f
    return C.measures(f.name, tree)


def records(basefile, out, workers):
    """{(days, method): {case name: record}}. 'best builder': the best of the nine, chosen for each case with the truth;
    'X240': the earlier version's stored trees of E15 (other solver limits and penalty), shown only; 'visible lines': the
    true lines with evidence above 0 (H rises when the line is taken out of the truth), a guide to what the data show."""
    import collect as C
    B, _ = load_base(basefile)
    todo, runs = [], {}
    tuned = {t["key"]: t for t in R.rows(Path(out)/"tuned.jsonl")}
    if any(t["tol"] != TOL for t in tuned.values()):
        raise SystemExit("tuned.jsonl holds other tolerances: run `tuned` again")
    for r in {r["key"]: r for r in R.rows(Path(out)/"rows.jsonl")}.values():
        if r["key"].startswith("same|"):
            continue
        x, k, d, arm = r["key"].split("|")
        runs[x, int(k), int(d), arm] = r
    for (x, k, d, arm), r in runs.items():
        if r.get("failed"):
            continue
        todo.append(((x, k, d), arm, r["arms"][ARMS[arm]]["tree"]))
        if arm == "PROP":
            todo.append(((x, k, d), "visible lines", [C_ for C_, e in r["evidence"] if e > 0]))
        if arm == "SB":
            todo += [((x, k, d), "builder "+b, T) for b, T in r["builder_trees"].items()]
            todo += [((x, k, d), b.upper(), T) for b, T in tuned[r["key"]]["tuned_builders"].items()]
            old = B[case_id(x, k, d)]["X240"]
            todo += [((x, k, d), "X240", old)] if old else []
    with ProcessPoolExecutor(workers) as pool:
        got = list(pool.map(_measure, [(c, T) for c, _, T in todo], chunksize=4))
    X = defaultdict(dict)
    for ((x, k, d), method, tree), m in zip(todo, got):
        f = CASE.setdefault((x, k, d), make(x, k, d))
        C.case, C.measures = (lambda name, f=f: f), (lambda name, tree, m=m: dict(m))
        kw = dict(lines=R.lines(tree), certified=0, seconds=0., miqps=0, stopped=0, max_gap=0.)
        if method in ARMS:
            r = runs[x, k, d, method]
            # certified lines are counted where a false one could be certified too: lines that hold two or more other lines
            # of the tree (false_cabinets' rule); on these feeders a true junction line can hold fewer, so both are printed
            a, cab = r["arms"][ARMS[method]], C.cabinet_lines(tree)
            sure = [frozenset(rl) for rl, ok in zip(f.root_lines(), a.get("certified") or []) if ok]
            kw.update(R.solver(a["solve_log"]), seconds=a["seconds"], H=r["H"], load=r["load_modelled"],
                      certified=sum(L in cab for L in sure), certified_any=len(sure), false_certified=sum(z["decided"] for z in r["false_cabinets"]),
                      shortened=sum(r["budget"]["shortened"].values()), evidence=r["evidence"], wall=r["wall"])
        q = C.rec(f.name, f"{d}+0", method, tree, **kw)
        if method.startswith("builder "):
            old = X[d, "best builder"].get(f.name)
            if old is None or (q["kept"], q["f1"]) > (old["kept"], old["f1"]):
                X[d, "best builder"][f.name] = q
        else:
            X[d, method][f.name] = q
    for (x, k, d, arm), r in runs.items():           # it failed again after a restart: no tree, zero meters
        if r.get("failed"):
            f = make(x, k, d)
            C.case = lambda name, f=f: f
            X[d, arm][f.name] = C.rec(f.name, f"{d}+0", arm, None, certified=0, seconds=0., miqps=0, stopped=0, max_gap=0.,
                                      H=dict(found=0., true=0.), load=False, false_certified=0, shortened=0, lines=[],
                                      evidence=[], wall=r["wall"])
            print("FAILED, counted as zero:", r["key"])
    return X


def reading(mast):
    """The registered words, from PROP's pooled MAST by days."""
    ok = [d for d in DAYS if mast[d] >= 80.]
    return "works at 8 days" if 8 in ok else f"works from {ok[0]} days" if ok else "does not reach 80% in 16 days"


def read(basefile, out, workers=4):
    import lib as L
    X, res = records(basefile, out, workers), {}
    of = lambda Y, names: {c: r for c, r in Y.items() if c.split("_")[3] in names}
    show = ("PROP", "SB", "RG", "RNJ", "best builder", "X240", "visible lines")
    for part, names in (("seven feeders", FEEDERS), ("FIEEE", APART)):
        whole = all(len(of(X[d, a], names)) == 2*len(names) for d in DAYS for a in ARMS)
        print(f"\n== {part}"+("" if whole else ": INCOMPLETE, no reading"))
        for d in DAYS:
            for m in show:
                Z = of(X[d, m], names)
                if Z:
                    t, (_, lo, hi) = L.total(Z), L.interval(Z)
                    print(f"  {d:2d} days {m:13s} MAST {t['mast']:5.1f}% [{lo:.1f}, {hi:.1f}], path {t['path']:.1f}%, behind "
                          f"{t['behind']:.1f}%, F1 {t['F1']:.3f}, junction lines {t['cab']:.0f}/{t['cabs']:.0f}, false {t['false']:.0f}, "
                          f"certified {t['certified']:.0f}, {t['minutes']:.0f} min ({len(Z)} cases)")
        mast = {}
        for d in DAYS:
            P, S = of(X[d, "PROP"], names), of(X[d, "SB"], names)
            if not P or not S:
                continue
            t = L.total(P)
            mast[d] = t["mast"]
            wrong = {c: r for c, r in P.items() if not r["exact"]}
            line = Counter()
            for c, r in P.items():
                got = set(r["lines"])
                for C_, e in r["evidence"]:
                    line["above m" if e > 4.6 else "0 to m" if e > 0 else "below 0", tuple(sorted(C_)) in got] += 1
            s = dict(mast=t["mast"], against_SB=L.pair(P, S), against_RG=L.pair(P, of(X[d, "RG"], names)),
                     against_best=L.pair(P, of(X[d, "best builder"], names)), wrong=len(wrong),
                     search=sum(r["H"]["true"] < r["H"]["found"]-1e-6 for r in wrong.values()),
                     certified=t["certified"], false_certified=sum(r["false_certified"] for r in P.values()),
                     certified_any=sum(r.get("certified_any", 0) for r in P.values()),
                     load=sum(bool(r["load"]) for r in P.values()), shortened=sum(r["shortened"] > 0 for r in P.values()),
                     miqps=sum(r["miqps"] for r in P.values()), stopped=sum(r["stopped"] for r in P.values()),
                     evidence={k: [line[k, True], line[k, True]+line[k, False]] for k in ("above m", "0 to m", "below 0")},
                     longest=max(r["wall"] for r in P.values())/3600)
            s["SB"] = R.better(s["against_SB"])
            res[f"{part} {d}"] = s
            print(f"  {d} days: against SB {L.show(s['against_SB'])}: {s['SB']}\n    against RG {L.show(s['against_RG'])}\n    against the "
                  f"best builder {L.show(s['against_best'])}\n    {s['wrong']} of {len(P)} trees not exact; in {s['search']} the true tree "
                  f"scores better (the search missed it), in the others the data prefer the tree found\n    true lines found, by "
                  f"their evidence in the data: {s['evidence']}\n    certified: {s['certified']:.0f} true, {s['false_certified']} "
                  f"false (true junction lines of any kind: {s['certified_any']}); unmetered load modelled in {s['load']}; MIQPs {s['miqps']}, stopped {s['stopped']}; runs with "
                  f"shortened limits {s['shortened']}; longest run {s['longest']:.1f} h")
        for a, b in ((12, 8), (16, 8), (16, 12)):
            if a in mast and b in mast:
                p = res[f"{part} {a}"][f"against {b} days"] = L.pair(of(X[a, "PROP"], names), of(X[b, "PROP"], names))
                print(f"  {a} days against {b}: {L.show(p)}")
        if whole:
            res[f"{part} reading"] = reading(mast) if part != "FIEEE" else "shown apart, no reading"
            print(f"  READING: {res[f'{part} reading']}")
        print("  meters kept (PROP / SB / best builder) at 8, 12, 16 days:")
        for c in sorted(of(X[8, "PROP"], names)):
            print("   ", "_".join(c.split("_")[3:5]), X[8, "PROP"][c]["n"], " | ".join(
                " / ".join(str(X[d, m][c]["kept"]) if c in X[d, m] else "-" for m in ("PROP", "SB", "best builder")) for d in DAYS))
    json.dump(res, open(Path(out)/"read.json", "w", encoding="utf-8"), indent=1)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("command", choices=("base", "check", "list", "run", "tuned", "read", "why"))
    p.add_argument("paths", nargs="*")
    p.add_argument("--workers", type=int, default=4)
    p.add_argument("--hours", type=float, default=12.)
    a = p.parse_args()
    if os.environ.get("PTID_PENALTY") != "p2" or os.environ.get("PTID_ETA_HOURS"):
        raise SystemExit("PTID_PENALTY must be p2 and PTID_ETA_HOURS unset")
    if a.command == "base":
        base(*a.paths)
    elif a.command == "check":
        sys.exit(check(a.paths[0], a.workers))
    elif a.command == "list":
        for (d, m), k in sorted(Counter((j[2], j[3]) for j in jobs()).items()):
            print(f"{d:2d} days {m:5s} {k}")
        print(len(jobs()), "runs and", len(GATE), "gate runs")
    elif a.command == "run":
        sys.exit(run(a.paths[0], a.paths[1], a.workers, hours=a.hours))
    elif a.command == "tuned":
        sys.exit(retune(a.paths[0], a.workers))
    elif a.command == "why":
        why(a.paths[0], a.workers)
    else:
        read(*a.paths, min(a.workers, 8))


if __name__ == "__main__":
    main()
