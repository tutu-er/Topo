"""One probing day with its day end inside it (DESIGN.md section 6).

    DUAL_TIE                  1e-9 (leader_fixed.py:591): an L path must be lower than N's by more than this
    tree_key(tree)            leader_fixed.key (leader_fixed.py:82-84): the canonical lines, sorted
    End                       a day end: the kept tree, its Model, its certificate (computed once) and its record
    climbs_of(entries)        probing_day's climbs formula (probe_cert.py:1174-1175) on probe_cert.CLIMBS entries
    run_day(f, sim, data, tree, first_hour, d, o, *, eta_hours)
                              the kernel's probe_day with the price and the climbs as explicit arguments, the hour-24
                              Model's price (probe_cert.DAY_MODEL, read right after the hours), then the day end of
                              o.day_end; returns (data with the day, the day's tree, the day row)
    end_dual(f, data, lead_tree, o, price, *, dual)
                              D's day end (leader_fixed.job_dual --dual --arms D --loop-arm, leader_fixed.py:639-737,
                              re-expressed): first_tree on all data (T_N^0) and the day's leader after hour 24's update
                              (T_L^0), each through Algorithm 1's loop (N before L; an L start equal to N's shares N's
                              loop), the lower raw H kept (a tie within DUAL_TIE keeps N), then the full certificate of
                              the kept tree. dual=False ("single"): T_N^0 alone
    end_val0(f, data, lead, price)
                              the kernel's probe_cert.day_end with VAL0's Settings ALWAYS (whatever the options and the
                              development hook): End Climb on all data, refit with the leader kept by rule B (margin 0)
    choose(rn, rl, dual)      "L" when dual and H_L < H_N - DUAL_TIE, else "N" (leader_fixed.py:697): raw H only
    day_row(...)              probing_day's day dict (probe_cert.py:1178-1191) with `end`, `price`, `switches`, `solver`

Every H here is the raw, unrounded score float(core.score(model, canonical(X))) on the end's Model; it includes the
Model's line price (p2's beta under OPT) and never the W node price w(c), which enters line generation only (the W
audit, EXPERIMENTS.md 4679-4688).
"""
from __future__ import annotations

import time
from dataclasses import asdict, dataclass

from . import alg1, certify, core, options, records

DUAL_TIE = 1e-9


def tree_key(tree) -> tuple:
    """leader_fixed.key: the canonical lines as plain int tuples, sorted."""
    return tuple(sorted(tuple(int(i) for i in C) for C in core.canonical(tuple(C) for C in tree)))


@dataclass
class End:
    tree: list            # the kept tree, lines over the end model's leaves (canonical int tuples)
    model: object         # the end's Model: first_tree's (dual, single) or refit's (val0)
    certificate: tuple    # certify.certificate(model, tree, f) = (outcome, summary), computed once (6.5)
    record: dict          # the day row's `end`


def climbs_of(entries) -> dict:
    """probing_day's formula (probe_cert.py:1174-1175) on (passes, the last pass moved) entries of probe_cert.CLIMBS."""
    return dict(n=len(entries), max_passes=max((p for p, _ in entries), default=0),
                limit_hit=sum(1 for p, mv in entries if p >= core.CLIMB and mv), passes=[p for p, _ in entries])


def choose(rn: dict, rl, dual: bool) -> str:
    """The path kept (leader_fixed.py:697): L only when the dual end runs and L's raw H is lower by more than
    DUAL_TIE; a tie keeps N. Reads the records' raw "H" and nothing else."""
    return "L" if dual and rl is not None and rl["H"] < rn["H"]-DUAL_TIE else "N"


def end_dual(f, data, lead_tree, o, price, *, dual: bool) -> End:
    """D's day end on the day's data (6.2): T_N^0 = first_tree on all data with first_settings(o) (job_dual's
    st[False], leader_fixed.py:664, 670-671); T_L^0 = the leader tree on that Model's leaves (leader_fixed.py:686);
    each through alg1.loop_from (leader_fixed.refine) with settings(o), N before L; the lower raw H kept, a tie within
    DUAL_TIE keeping N; then the full certificate of the kept tree (leader_fixed.certs)."""
    t0 = time.perf_counter()
    fst = options.first_settings(o)
    model, gate, pool, N0, first, _ = core.first_tree(
        data["P"], data["Q"], data["Y"], data["V0sq"], data["Ppcc"], data["Qpcc"], fst, price=price)
    first_s = time.perf_counter()-t0
    N0 = alg1.lines(N0)
    L0 = alg1.lines(core.on_leaves([tuple(int(i) for i in C) for C in lead_tree], model))
    rn = alg1.loop_from(model, N0, o)
    rl = None                                                       # "single": L is not run
    if dual:
        rl = (dict(rn, shared=True) if tree_key(L0) == tree_key(N0)
              else dict(alg1.loop_from(model, L0, o), shared=False))
    path = choose(rn, rl, dual)
    kept = rl if path == "L" else rn
    with core.Capture("certificate") as cc:
        cert = certify.certificate(model, kept["tree"], f)
    inpool = {tuple(int(i) for i in C) for C in core.canonical(pool)}
    H = lambda X: float(core.score(model, X))
    st = options.settings(o)
    strip = lambda r: None if r is None else {k: v for k, v in r.items() if k != "tree"}
    return End(tree=kept["tree"], model=model, certificate=cert, record=dict(
        rule=o.day_end, path=path, kept=path == "L", H=kept["H"], H_N=rn["H"], H_L=None if rl is None else rl["H"],
        identical=rl is not None and tree_key(rn["tree"]) == tree_key(rl["tree"]),
        shared=None if rl is None else rl["shared"], load=bool(gate["load"]), gate=dict(gate),
        start=dict(identical=tree_key(L0) == tree_key(N0), L0_outside_pool=sum(C not in inpool for C in L0),
                   L0_lines=len(L0), N0_lines=len(N0), H_N0=H(N0), H_L0=H(L0)),
        first=dict(status=first.get("status"), seconds=first_s, pool=len(inpool), settings=asdict(fst)),
        runs=dict(N=strip(rn), L=strip(rl)),
        trees=dict(N=rn["tree"], L=None if rl is None else rl["tree"], N0=N0, L0=L0),
        price=records.price_record(model), certificate=cert[1],
        loop_rule=dict(node_gamma=st.node_gamma, node_price_from=st.node_price_from, K=st.K),
        certificate_solver=dict(log=len(cc.log), solves=len(cc.solves)),
        seconds=time.perf_counter()-t0))


def end_val0(f, data, lead, price) -> End:
    """VAL0's day end (probe_cert.day_end with VAL0's Settings, ALWAYS: the options and the development hook do not
    reach it): End Climb on all data, then refit with the leader kept by rule B (margin 0), leader polish at m, no root
    swap or prune. refit's search (LAST_SEARCH) is read right after day_end, before the certificate; the end's own
    climb is recorded apart (end.climb), as the hours' climbs are in targets.climbs."""
    t0, n0 = time.perf_counter(), len(core.CLIMBS)
    st = options.settings(options.PRESETS["VAL0"])
    tree, model, moves, kept, climbed = core.day_end(f, data, lead, core.SECONDS, [], st=st, price=price)
    search = alg1.search_of(core.LAST_SEARCH)
    trace = records.plain(dict(core.LAST_REFIT))
    tree = alg1.lines(tree)
    with core.Capture("certificate") as cc:
        cert = certify.certificate(model, tree, f)
    return End(tree=tree, model=model, certificate=cert, record=dict(
        rule="val0", kept=bool(kept), H=float(core.score(model, tree)), moves=list(moves), climbed=climbed,
        climb=climbs_of(list(core.CLIMBS)[n0:]), load=search["load"], gate=search["gate"], stop=search["stop"],
        passes=search["passes"], search_seconds=search["seconds"], trace=trace, settings="VAL0",
        st=asdict(st), price=records.price_record(model), certificate=cert[1],
        certificate_solver=dict(log=len(cc.log), solves=len(cc.solves)), seconds=time.perf_counter()-t0))


def hourly_of(log) -> list:
    """probing_day's hourly entries (probe_cert.py:1189-1191): cost to 0.1 CNY, the order in kW to 1e-6 ({} without
    an order)."""
    return [dict(e, cost=round(e["cost"], 1), order={i: round(a*core.BASE_KW, 6) for i, a in (e["order"] or {}).items()})
            for e in log]


def day_row(f, d, log, targets, end: End, hours, endcap, day_price, switches) -> dict:
    """probing_day's day dict (probe_cert.py:1178-1191): day; the kept tree's outcome fields (End.certificate[0], the
    one outcome call); targets (climbs of the hours only); moves, kept and undecided (val0: refit's moves and kept;
    dual and single: [] and path == "L"; undecided [] always); the day's cost, settlement, order hours, homes, kWh,
    fuse cut, rivals and the hourly log; then end, price (the hour-24 Model's), switches and solver (the hours' and
    the end's captures apart)."""
    o = end.certificate[0]
    val0 = end.record["rule"] == "val0"
    orders = [e for e in log if e["order"] is not None]
    row = dict(day=d, **o, targets=targets, moves=end.record["moves"] if val0 else [],
               kept=end.record["kept"], undecided=[],
               cost=sum(e["cost"] for e in log)+core.DEVICE_CNY*len(targets["devices"]),
               settled=sum(e.get("delivery", {}).get("settled", e["cost"]) for e in log),
               hours=len(orders), homes=sum(len(e["order"]) for e in orders),
               kwh=sum(abs(a) for e in orders for a in e["order"].values())*core.BASE_KW,
               kwh_delivered=sum(e.get("delivery", {}).get("kwh_delivered", sum(
                   abs(a) for a in (e["order"] or {}).values())*core.BASE_KW) for e in log),
               fuse_cut=sum(e.get("fuse_cut", 0.) for e in log),
               rivals=[len(e["open"]) for e in log],
               hourly=hourly_of(log))
    row.update(end=end.record, price=day_price, switches=switches,
               solver=dict(hours=hours.record(), end=endcap.record()))
    return records.plain(row)


def run_day(f, sim, data, tree, first_hour, d, o, *, eta_hours):
    """Day d of a rung from `tree` (6.1): probe_day with the options' price and climbs as arguments (the hours), the
    hours' climbs read right after them, the hour-24 Model's price record (probe_cert.DAY_MODEL), then the day end of
    o.day_end on the day's live data. The solver log is never cleared; each Capture keeps its own slice. Returns
    (data with the day, the day's tree, the day row)."""
    price = options.price(o, eta_hours)
    start_climb, switch_climb = options.climbs(o)
    core.CLIMBS.clear()                                 # as probing_day does (probe_cert.py:1168)
    core.DAY_MODEL.clear()
    passive = {k: v[:first_hour-24*(d-1)] for k, v in data.items()}     # the rung's passive history (24 x hours)
    with core.Capture(f"day{d}.hours") as hours:
        data, log, targets, lead = core.probe_day(f, sim, data, tree, first_hour, core.SECONDS, (), None,
                                                  price=price, start_climb=start_climb, switch_climb=switch_climb)
    targets["climbs"] = climbs_of(list(core.CLIMBS))   # the hours' climbs only
    day_price = records.price_record(core.DAY_MODEL[0])
    with core.Capture(f"day{d}.end") as endcap:
        if o.day_end == "val0":
            end = end_val0(f, data, lead, price)
        else:
            end = end_dual(f, data, targets["lead_tree"], o, price, dual=o.day_end == "dual")
    switches = dict(start_climb=start_climb, switch_climb=switch_climb, penalty=records.penalty_of(passive, price))
    return data, end.tree, day_row(f, d, log, targets, end, hours, endcap, day_price, switches)
