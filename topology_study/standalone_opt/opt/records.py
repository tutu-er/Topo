"""The job record (DESIGN.md 5.4): one JSON per job, made from the kernel's own objects.

    plain(x)                  x as JSON holds it (numpy scalars as numbers, arrays as lists, tuples as lists, int keys
                              as strings): the form every comparison reads, on the opt side and the study's alike
    head(cid, point, o, f, eta_hours)
                              the row's head: schema, key, case, point, options, registration, Settings, climbs, end
                              rule, world, constants, days = [], host, versions, kernel, commit
    fit_record(fit, cert, f, cap)
                              the start: tree, H, moves, load, gate, stop, passes, trace, accuracy, certificate,
                              outcome, price, solver, seconds, settings
    price_record(model)       {kind, eta_hours, eta, beta, alpha, N, T, leaves}: the line price of one Model
    penalty_of(passive, price)
                              day_replay.penalty_of (day_replay.py:70-75) with the price explicit: {kind, eta_hours,
                              eta = information_ratio(P[:h], Q[:h])}, h = eta_hours or all the passive hours; eta under
                              every kind, as the study computes it
    world()                   the participants' world as probe_cert.run_switches records it (probe_cert.py:1107-1111)
    accuracy(f, tree, cert)   opt.cases.accuracy (one convention for every tree: labels.grouping, MAST first), with the
                              certified lines of a certificate (outcome's true cabinet lines certified, and every false
                              line certified by outcome's extra_big or the full check)
    final(f, tree, row)       the final tree (the start's at x + 0, the last day's kept tree otherwise; checked against the
                              row), its accuracy and certificate
    solver_summary(row)       node MIQPs and solver log entries proved / stopped per capture, stopped gaps in H and in m,
                              the order MIQPs' statuses, log_full and inconclusive
    file_name, write_row, read_rows, key_of
"""
from __future__ import annotations

import json
import os
import platform
import socket
from collections import Counter
from dataclasses import asdict
from pathlib import Path

from . import cases, core, options

SCHEMA = "opt-row/1"
HERE = Path(__file__).resolve().parents[1]          # standalone_opt/


def _default(x):
    if hasattr(x, "tolist"):                    # numpy arrays and scalars
        return x.tolist()
    if isinstance(x, (set, frozenset)):
        return sorted(x)
    return str(x)


def plain(x):
    """x through JSON: numpy scalars as Python numbers, arrays and tuples as lists, dict keys as strings."""
    return json.loads(json.dumps(x, default=_default))


# ------------------------------------------------------------------ prices
def price_record(model) -> dict:
    """The line price of one Model (5.4): kind (model.penalty), eta_hours (the Model's record of it, S1b), eta (None
    under orig and bic), beta, alpha, N, T, leaves."""
    return plain(dict(kind=model.penalty, eta_hours=model.eta_hours, eta=model.eta, beta=model.beta,
                      alpha=model.alpha, N=model.N, T=model.T, leaves=model.leaves))


def penalty_of(passive, price) -> dict:
    """day_replay.penalty_of on the rung's passive history with the price explicit (no environment): the kind, its
    eta hours and eta_s of the first h hours, h = eta_hours or all of them."""
    kind, eta_hours = price
    h = eta_hours or len(passive["P"])
    return dict(kind=kind, eta_hours=eta_hours,
                eta=float(core.information_ratio(passive["P"][:h], passive["Q"][:h])))


# ------------------------------------------------------------------ the head
def world() -> dict:
    """The world probe_cert.run_switches records (probe_cert.py:1107-1111), read from the kernel; kind "menus": the
    folded households.WORLD (kernel/FOLDS.md). households.kind_of reads it (households.py:130-133)."""
    return plain(dict(kind="menus", share=core.SHARE, battery_share=core.BATTERY_SHARE,
                      battery=[core.BAT_KW, core.BAT_KWH, core.BAT_START], export_auth=core.EXPORT_AUTH,
                      load=[core.LOAD_KW, core.LOAD_KWH], defer=core.DEFER, rebound=core.REBOUND, sizes=core.SIZES,
                      prices=[core.PS.price_up, core.PS.price_down]))


def constants() -> dict:
    """Section 4.5's constants read back from the kernel modules at run time."""
    from . import day
    return plain(dict(K=options.K, node_gamma=options.NODE_PRICE["general"]["node_gamma"], dual_tie=day.DUAL_TIE,
                      M=core.M, caps=core.CAPS[core.ARM], psi=core.PS.psi, homes=core.HOMES,
                      prev_polish=core.PREV_POLISH, seconds=core.SECONDS, order_seconds=core.ORDER_SECONDS,
                      order_gap=core.ORDER_GAP, lead_margin=core.LEAD_MARGIN, switch_margin=core.SWITCH_MARGIN,
                      climb=core.CLIMB, threads=core.search.THREADS))


def case_record(cid, f, point) -> dict:
    """The case: its id fields, days, n, hours, power factors and feeder_dict(f)."""
    ids = (dict(name=cid.name, synthetic=True) if isinstance(cid, cases.Synthetic) else
           dict(layout=cid.layout, seed=cid.seed, draw=cid.draw, pool=cid.pool, hidden=list(cid.hidden)))
    pf = getattr(f, "pf", ())                   # main cases: (low, high) or (); synthetic feeders: none
    return plain(dict(id=str(cid), **ids, days=point.days, n=f.n, hours=f.hours, pf=list(pf) if len(pf) else [],
                      feeder=core.feeder_dict(f)))


def key_of(cid, point, o) -> dict:
    return dict(case=str(cid), point=str(point), options_digest=options.digest(o))


def file_name(cid, point, o) -> str:
    """<case>__<point>__<digest of the full options>.json; ':' and '@' of the case id become '_' (Windows names)."""
    return f"{str(cid).replace(':', '_').replace('@', '_')}__{point}__{options.digest(o)}.json"


def _commit():
    import subprocess
    try:
        r = subprocess.run(["git", "-C", str(HERE), "rev-parse", "HEAD"], capture_output=True, text=True, timeout=30)
        d = subprocess.run(["git", "-C", str(HERE), "status", "--porcelain", "--untracked-files=no", "--", "."],
                           capture_output=True, text=True, timeout=30)
        return dict(head=r.stdout.strip() or None, dirty=bool(d.stdout.strip()))
    except (OSError, subprocess.SubprocessError):
        return dict(head=None, dirty=None)


def _gurobi():
    try:
        import gurobipy
        return ".".join(map(str, gurobipy.gurobi.version()))
    except Exception:                           # noqa: BLE001 (a record field only)
        return None


def head(cid, point, o, f, eta_hours) -> dict:
    """The row's head (5.4); `days` is created empty here."""
    from . import day
    val0 = o.day_end == "val0"
    info = core.kernel_info()
    sc, wc = options.climbs(o)
    return dict(
        schema=SCHEMA, key=key_of(cid, point, o), case=case_record(cid, f, point), point=str(point), x=point.x,
        k=point.k, eta_hours=eta_hours,
        options=dict(asdict(o), settings=[list(x) for x in o.settings], preset=options.name(o), key=options.key(o),
                     digest=options.digest(o), effective_digest=options.digest(options.effective(o, point)),
                     price=list(options.price(o, eta_hours))),
        registered=options.registration(o, point),
        settings=plain(dict(loop=asdict(options.settings(o)), first=asdict(options.first_settings(o)),
                            end_val0=asdict(options.settings(options.PRESETS["VAL0"])) if val0 else None)),
        climbs=dict(start_climb=sc, switch_climb=wc),
        end_rule=dict(day_end=o.day_end, dual_tie=day.DUAL_TIE,
                      val0=dict(end_climb=True, prev_polish=core.PREV_POLISH, margin=0., settings="VAL0") if val0
                      else None),
        world=world(), constants=constants(), days=[],
        host=socket.gethostname(), python=platform.python_version(), gurobi=_gurobi(),
        kernel=dict(study_rev=info["study_rev"], profile_sha256=info["profile_sha256"],
                    files_sha256=_sha(json.dumps(info["files"], sort_keys=True))),
        commit=_commit())


def _sha(text):
    import hashlib
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


# ------------------------------------------------------------------ trees, accuracy, the start, the final tree
def certified_lines(f, outcome, summary) -> list:
    """The lines a certificate certified, as meter groupings: the true cabinet lines outcome certified (its
    `certified` follows root_lines(f)), the false lines over n / 2 it certified (extra_big) and the false cabinet lines
    the full check certified (summary["full"])."""
    roots = [tuple(L) for L in core.root_lines(f)]
    out = [roots[i] for i, c in enumerate(outcome.get("certified", [])) if c]
    out += [tuple(x["line"]) for x in outcome.get("extra_big", []) if x.get("decided")]
    out += [tuple(x["line"]) for x in (summary or {}).get("full", []) if x.get("decided")]
    return out


def accuracy(f, tree, outcome=None, summary=None) -> dict:
    """opt.cases.accuracy (MAST first; the labels.grouping convention) with the certificate's certified lines."""
    return cases.accuracy(f, [tuple(C) for C in tree], certified_lines(f, outcome or {}, summary))


def fit_record(fit, cert, f, cap) -> dict:
    """The start (5.4): Algorithm 1's Fit, its certificate (outcome and summary) and the start's solver capture."""
    o, summary = cert
    return plain(dict(tree=fit.tree, H=fit.H, moves=fit.moves, load=fit.model.leaves > f.n, gate=fit.gate,
                      stop=fit.stop, passes=fit.passes, trace=fit.trace, accuracy=accuracy(f, fit.tree, o, summary),
                      certificate=summary, outcome=o, price=price_record(fit.model), solver=cap.record(),
                      seconds=fit.seconds, settings=fit.settings))


def _key(tree):
    return sorted(tuple(int(i) for i in C) for C in tree)


def final(f, tree, row) -> dict:
    """The final tree: the start's at x + 0, else the last day's kept tree; it must be the tree the row's last stage
    recorded (ValueError otherwise). Its accuracy (MAST first) and certificate summary."""
    if row["days"]:
        last = row["days"][-1]
        recorded, outcome, summary, src = last["tree"], last, last["end"]["certificate"], f"day {last['day']}"
    else:
        recorded, outcome, summary, src = row["start"]["tree"], row["start"]["outcome"], row["start"]["certificate"], \
            "start"
    if _key(tree) != _key(core.canonical(tuple(C) for C in recorded)):
        raise ValueError(f"final(): the tree is not the {src}'s recorded tree")
    return plain(dict(tree=[list(C) for C in tree], source=src, accuracy=accuracy(f, tree, outcome, summary),
                      certificate=summary))


# ------------------------------------------------------------------ solvers
def capture_summary(cap, M) -> dict:
    """One Capture.record(): solver log entries and node MIQPs proved (status 2) and stopped, the stopped entries'
    gaps in H and in units of m."""
    log, solves = cap["log"], cap["solves"]
    stopped = [e for e in log if e["status"] != 2]
    gaps = [e["gap"] for e in stopped if e.get("gap") is not None]
    return dict(proved=len(log)-len(stopped), stopped=len(stopped), node_proved=sum(s[2] == 2 for s in solves),
                node_stopped=sum(s[2] != 2 for s in solves), max_gap_H=max(gaps, default=None),
                stopped_gaps_H=gaps[:20], stopped_gaps_m=[round(g/M, 4) for g in gaps[:20]],
                stopped_kinds=dict(Counter(e["kind"] for e in stopped)), log_full=bool(cap["log_full"]))


def solver_summary(row) -> dict:
    """Per capture (start, day d hours, day d end): proved / stopped; the order MIQPs' statuses over the days;
    log_full (a capture's solver log reached solvelog.MAX: its solver claims are inconclusive)."""
    caps = [row["start"]["solver"]]+[c for d in row["days"] for c in (d["solver"]["hours"], d["solver"]["end"])]
    by_stage = {c["name"]: capture_summary(c, core.M) for c in caps}
    orders = Counter(e["solver"].get("status") for d in row["days"] for e in d["hourly"]
                     if isinstance(e.get("solver"), dict))
    log_full = any(c["log_full"] for c in caps)
    return dict(by_stage=by_stage, orders=dict(optimal=orders.pop("optimal", 0), time_limit=orders.pop("time limit", 0),
                                               **{str(k): v for k, v in orders.items()}),
                log_full=log_full, inconclusive=log_full)


# ------------------------------------------------------------------ files
def write_row(path, row):
    """The row as JSON, written atomically (a temp file, then os.replace)."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name+".tmp")
    tmp.write_bytes((json.dumps(plain(row), indent=1)+"\n").encode("utf-8"))
    os.replace(tmp, path)


def read_rows(directory) -> list:
    """Every row (*.json with the schema) under a directory, sorted by file name."""
    out = []
    for p in sorted(Path(directory).glob("*.json")):
        r = json.loads(p.read_text(encoding="utf-8"))
        if isinstance(r, dict) and r.get("schema") == SCHEMA:
            out.append(r)
    return out
