"""Algorithm 2 of PROP: one probing day from Algorithm 1's start tree, ended by DUAL.

The hours of the day are topo.runs.probe_cert.probe_day (Alg. 2, lines 1-14 in algorithms.tex); its end is DUAL (Alg.
2, lines 15-18), written here as the study runs it (experiments/node_miqp/diagnostics/leader_fixed.py job_dual with
--dual --arms D --loop-arm WG --dual-limits WGT): Algorithm 1's first tree on all the day's data (passive hours and
probed hours), T_N^0, and the leader after the day's last update, T_L^0, each through Algorithm 1's loop with PROP's
settings (alg1.refine); the lower H is kept, a tie (within 1e-9) keeping T_N. CORRESPONDENCE.md maps every line to its
code. The day's options are folded into topo/ by make_topo.py (FOLDS.md lists the folds), so there is nothing to
switch:

    questions       the day's questions are the leader's one-edit rivals within reach (D3: built from the leader
                    itself, at the day's start and after a leader change, with no climb first)
    steady          questions are rebuilt only when the leader beats the tree they came from by m
    leader margin   the hourly leader changes only to a tree better than it by m (LEAD_MARGIN; not folded: a
                    constant in topo/runs/probe_cert.py)
    new lines       the one-edit questions include the node MIQP's best new line at every node with >= 5 children
    answered        a question is answered when its gap reaches m (4.6), checked every hour; a question about the
                    unmetered load's place when it reaches m + ln 50 (8.5)
    weights         HG-W, the half-gap weights: the hour's order weighs each open question by w_R = 2 p_R, p_R =
                    1 / (1 + e^(g_R / 2)) the chance the leader is wrong on R, g_R = H(R) - H(leader) (both logged
                    every hour: "weight", "p_R")
    feedback        kappa_R, the realised effectiveness of the predicted probing evidence: the share of the evidence
                    the orders were predicted to give that arrives, either way (it absorbs the model's approximation,
                    the parameters' refitting, the forecasts' errors and the participants' delivery errors); a
                    posterior mean, prior N(1, 1), within [0.25, 1]; the order sees each rival's predicted
                    separation scaled by it (probe_cert.shrink), and only the order: the targets and the questions
                    do not depend on it
    world           the battery world v2 (D20, 2026-12-18; OF, 2026-12-19): every participant forms its own discrete
                    menu from its state before any network limit or budget (the A homes as before; the M set's
                    microgrids k/4 of the largest change they can hold from their exact charge, k = 1..4, at the flat
                    prices, none below 0.01 kW), and the operator drops an offer outside every tree's voltage band,
                    the transformer or the hour's budget, never resizing one (probe_order_exact.menu); the A homes
                    deliver on their actual load, the microgrids' batteries with their charge carried through the day
                    (households.Microgrids), paid as delivered
    line price      P2: beta = 1/2 ln[N (1 + (N - 1) eta_s)], eta_s from the passive hours only (model.ETA_HOURS =
                    the passive hours for the start, every hour of the day and DUAL)
    attached        none: PROP has no decided step, so no undecided line becomes a question of the day (start()
                    refuses a start that leaves any; the study passes its empty list)

Where the study differs from this driver, and why it does not change the day:
  - The study's day (day_replay.py with --arm VAL0) sets node_probe2.ST to VAL0's settings for the hours. No hour reads
    ST: it is read only by node_probe2.refit (the start, made with PROP's settings in the study too: day_replay
    starts ...:WGT) and by VAL0's day end (probe_cert.day_end, an end climb and a refit against the leader at margin
    0), which the study runs and DUAL then replaces. The study's row records VAL0's fields in run_switches()["refit"];
    this driver records PROP's. Here ST is PROP's settings throughout.
  - The study's DUAL rebuilds the day's data from the logged orders (probe_cert.rebuild_day: the A homes' orders
    snapped to the offers they were, the M batteries run again with the accepted kW); this driver keeps the data the
    day made. check_equivalence.py (check 7) shows that the two are the same arrays on its smoke feeders.
  - The study certifies DUAL's tree again unless it is the day end's logged tree on the same load decision (then it
    reuses that certificate); this driver always certifies it (node_probe2.outcome), which gives the same values.

An order's predicted effect uses at most r + x tan(phi) = 0.1 pu per line (probe.RB_MAX). Run one 5 + 1 rung (5
passive days, one probing day):  python run_case.py --layout M2p --probe
"""
from __future__ import annotations

import time
from contextlib import contextmanager

import alg1
from alg1 import settings

BUDGET = (12, 2000., 30000., 20000.)   # homes per order, CNY per hour, CNY per day, CNY per decided question (psi =
                                       # value / m); the budget every study run used (main_cases --budget)
DUAL_TIE = 1e-9                        # T_L replaces T_N only when its H is lower by more than this (leader_fixed)


_CURRENT = [tuple(BUDGET)]             # the budget configure() last applied (configure(None) re-applies it)


def check_budget(budget):
    """The budget as (homes, CNY per hour, CNY per day, CNY per decided question), each finite and >= 0 (0 is a real
    value: no homes, no spend or psi = 0, never replaced by a default)."""
    import math
    b = tuple(budget)
    if len(b) != 4 or any(not isinstance(x, (int, float)) or isinstance(x, bool) or not math.isfinite(x) or x < 0
                          for x in b) or int(b[0]) != b[0]:
        raise ValueError(f"budget {budget!r}: give (homes, CNY/hour, CNY/day, CNY/decided question), finite, >= 0, "
                         "homes a whole number")
    return (int(b[0]), float(b[1]), float(b[2]), float(b[3]))


@contextmanager
def eta(hours):
    """model.ETA_HOURS (the P2 price's eta_s from the first `hours` hours; None: all) inside the block only, the value
    before it restored afterwards, also on an error (2026-12-19 audit: start() left it set for later runs)."""
    from topo.method import model as model_module
    before = model_module.ETA_HOURS
    model_module.ETA_HOURS = hours
    try:
        yield
    finally:
        model_module.ETA_HOURS = before


def configure(budget=None):
    """Alg. 2, inputs, as the study's main_cases.probe_settings sets them for PROP's day (check_equivalence.py, check
    4, compares): the homes per order, the CNY caps, psi, and Algorithm 1's settings for the start (node_probe2.ST,
    read by refit). The order's power cap is probe_cert.AGG_SHARE (25% of the customers' mean demand over the passive
    days only, probe_cert.CAP_VERSION 2; run_switches records it)."""
    from topo.method import probe
    from topo.runs import node_probe, node_probe2, probe_cert, probe_order_exact
    budget = _CURRENT[0] if budget is None else check_budget(budget)   # None: the budget applied last (no silent reset)
    _CURRENT[0] = budget
    homes, hour, day, value = budget
    probe_order_exact.HOMES = int(homes)
    node_probe2.CAPS[node_probe2.ARM] = (float(hour), float(day))
    node_probe.PS = probe.ProbeSettings(psi=float(value)/node_probe.M)
    node_probe2.ST = settings()                 # Algorithm 1 at the rung's start (refit); make_topo folds it as PROP
    return dict(budget=list(budget), order_seconds=probe_cert.ORDER_SECONDS, order_gap=probe_cert.ORDER_GAP,
                agg_share=probe_cert.AGG_SHARE)


def key(tree):
    from topo.method.sets import canonical
    return tuple(sorted(tuple(C) for C in canonical(tree)))


def false_certified(f, model, tree):
    """The full false-certificate check of a tree (an evaluation against the truth, as the study's DUAL records it:
    leader_fixed.full_check with wrong_cert_check): every cabinet line of the tree (probe_cert.cabinet_lines) whose
    meters are not a true line, certified on `model` (node_probe2.certify, 60 s). Returns the meter groupings of those
    that pass. node_probe2.outcome's `wrong` counts only false lines over half the meters."""
    from topo.method.sets import canonical
    from topo.runs.node_probe2 import SECONDS, certify
    from topo.runs.node_study import truth
    from topo.runs.probe_cert import cabinet_lines
    true = {tuple(sorted(C)) for C in truth(f)[0]}
    lines = canonical(tuple(C) for C in tree)
    meters = {L: tuple(sorted(i for i in L if i < f.n)) for L in cabinet_lines(lines)}
    return [list(g) for L, g in meters.items() if g not in true and certify(model, lines, L, f.n, SECONDS)["decided"]]


def dual(data, lead_tree):
    """DUAL, Alg. 2, lines 15-18 (leader_fixed.job_dual's arm D with PROP's settings): Algorithm 1's first tree T_N^0 on
    all data (alg1.first_tree), the leader T_L^0 on the model's leaves (node_probe2.on_leaves), each through
    Algorithm 1's loop (alg1.refine; one run when T_L^0 is T_N^0), the lower H kept (T_L only when lower by more than
    DUAL_TIE). Returns dict(tree, model, path, H, H_N, H_L, identical, shared, N0, L0, passes and seconds)."""
    from topo.method.sets import canonical
    from topo.runs import node_probe2
    st = settings()
    t0 = time.perf_counter()
    one = alg1.first_tree(data, st)                         # Alg. 2, line 15: T_N^0 on all data
    model = one["model"]
    N0 = canonical(one["tree"])
    L0 = canonical(node_probe2.on_leaves([tuple(int(i) for i in C) for C in lead_tree], model))   # line 16: T_L^0
    first_s = time.perf_counter()-t0
    H = lambda X: float(node_probe2.score(model, X))

    def run(T0):                                            # Alg. 2, line 17: Algorithm 1's loop from T0
        t1 = time.perf_counter()
        X, passes, stop = alg1.refine(model, T0, st)
        X = canonical(X)
        return dict(tree=X, H=H(X), passes=passes, stop=stop, seconds=time.perf_counter()-t1)
    rn = run(N0)
    shared = key(L0) == key(N0)
    rl = dict(rn) if shared else run(L0)
    path = "L" if rl["H"] < rn["H"]-DUAL_TIE else "N"      # Alg. 2, line 18: the lower H; a tie keeps T_N
    r = rl if path == "L" else rn
    return dict(tree=r["tree"], model=model, load=one["load"], path=path, H=r["H"], H_N=rn["H"], H_L=rl["H"],
                identical=key(rn["tree"]) == key(rl["tree"]), shared=shared,
                N0=[list(C) for C in N0], L0=[list(C) for C in L0], H_N0=H(N0), H_L0=H(L0),
                passes=dict(N=rn["passes"], L=rl["passes"]), stop=dict(N=rn["stop"], L=rl["stop"]),
                seconds=first_s+rn["seconds"]+(0. if shared else rl["seconds"]),
                first=dict(status=one["first"]["status"], pool=len(one["pool"]), seconds=first_s))


def day(f, sim, data, tree, first_hour, budget=None):
    """One probing day from `tree` (Alg. 2, lines 1-18): the hours (probe_cert.probe_day), then DUAL. Returns (data
    with the day, the day's tree, the day's row, as probe_cert.probing_day's with DUAL's tree, outcome and record in place of the study's day end)."""
    from topo.method import solvelog
    from topo.runs import probe_cert
    from topo.runs.node_probe2 import outcome
    info = configure(budget)                                # budget None: the one applied last, never a reset
    with eta(first_hour):                                   # the day's models and DUAL's: eta_s of the passive hours
        data, log, targets, lead = probe_cert.probe_day(f, sim, data, tree, first_hour, probe_cert.SECONDS, ())
        solvelog.LOG.clear()                                # DUAL's solves (the solver check of the day's end)
        solvelog.STAGE[:] = ["other", None]
        end = dual(data, targets["lead_tree"])
        model, tree = end.pop("model"), end["tree"]
        with solvelog.stage("certificate"):
            out = dict(outcome(model, tree, f, probe_cert.SECONDS), false_certified=false_certified(f, model, tree))
    solver = alg1.solver_check(solvelog.LOG)
    orders = [e for e in log if e["order"] is not None]
    kw = probe_cert.BASE_KW
    return data, tree, dict(day=1, **out, targets=targets, dual=end, solver=solver, settings=info,
                            eta_hours=first_hour,   # PROP: no decided step
                            cost=sum(e["cost"] for e in log),
                            settled=sum(e.get("delivery", {}).get("settled", e["cost"]) for e in log),
                            hours=len(orders), homes=sum(len(e["order"]) for e in orders),
                            kwh=sum(abs(a) for e in orders for a in e["order"].values())*kw,
                            kwh_delivered=sum(e.get("delivery", {}).get("kwh_delivered", sum(
                                abs(a) for a in (e["order"] or {}).values())*kw) for e in log),
                            fuse_cut=sum(e.get("fuse_cut", 0.) for e in log),
                            rivals=[len(e["open"]) for e in log],
                            hourly=[dict(e,     # cost and settled at full precision (OF's point 7, as the study's)
                                         order={i: round(a*kw, 6) for i, a in (e["order"] or {}).items()})
                                    for e in log])


def start(f, k=1, budget=None):
    """The rung's start (the study's day_replay starts with PROP's settings): Algorithm 1 on the passive hours before
    the k probing days (node_probe2.refit: identify, then the end steps, none in PROP but finish's canonical order),
    with the P2 price's eta_s from those hours. Returns (sim, data, tree, the start's row)."""
    from topo.method import solvelog
    from topo.runs import node_probe2, probe_cert
    from topo.runs.node_study import Simulator
    configure(budget)
    sim = Simulator(f)
    hours = f.hours-24*k
    data = sim.hours(0, hours)
    t0 = time.perf_counter()
    solvelog.LOG.clear()
    solvelog.STAGE[:] = ["other", None]
    undecided = []
    with eta(hours):                                        # PTID_ETA_HOURS = the passive hours (the study's)
        tree, model, moves, _ = node_probe2.refit(data, probe_cert.SECONDS, undecided=undecided)
        t1 = time.perf_counter()
        if undecided:                                       # PROP has no decided step: refit never leaves any
            raise AssertionError(f"PROP's start left {len(undecided)} undecided lines (no decided step in PROP)")
        with solvelog.stage("certificate"):
            S = dict(**node_probe2.outcome(model, tree, f, probe_cert.SECONDS), moves=moves, hours=hours,
                     eta_hours=hours, false_certified=false_certified(f, model, tree))
    S.update(solver=alg1.solver_check(solvelog.LOG), seconds=time.perf_counter()-t0, seconds_search=t1-t0)
    return sim, data, tree, S


def ladder(f, k=1, budget=BUDGET):
    """The equal-data rung (D - k) + k on the case's D days (f.hours; cases.case(..., days=D)): Algorithm 1 on the
    first D - k days (start), then the probing day (Algorithm 2) ended by DUAL. PROP's day is registered for one
    probing day (k = 1; the battery world's M cases run one day per passive history, probe_cert.battery_days). The
    default rung is 5 + 1 (D = 6). Returns the rung: start and day, each with its tree and the outcome against the
    truth."""
    from topo.runs import probe_cert
    if k != 1:
        raise ValueError("PROP's probing day is one day after the passive history (k = 1)")
    probe_cert.battery_days(f, k)
    info = configure(budget)                                # every rung sets its own budget: runs are independent
    t0 = time.perf_counter()
    sim, data, tree, S = start(f, k)
    passive = f.hours-24*k
    t1 = time.perf_counter()
    data, tree, d = day(f, sim, data, S["tree"], passive)               # from the start's row, as the study's day
    d["seconds"] = time.perf_counter()-t1
    return dict(start=S, days=[d], switches=probe_cert.run_switches(), hours=f.hours,
                pf=list(getattr(f, "pf", ())), settings=info, seconds=time.perf_counter()-t0)
