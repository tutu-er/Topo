"""One probing day, written down step by step at full precision, by the study's code or by a copy of the production package.

    python -B trace.py study      ROW.jsonl CASE OUT.json [--method PROP ...] [--plan DAY.json] [--work 10] [--start]
    python -B trace.py ptid.prop  ROW.jsonl CASE OUT.json [...]
    python -B trace.py prop       ROW.jsonl CASE OUT.json [...]        (the standalone copy; PYTHONPATH is its directory)

ROW: the stored start rows of the adopted runs (from.jsonl of a job); CASE: main_edp_dev_A1_0_n52_s81. The day starts from the
row's own five-day tree. `study` runs the code of the stored runs as they ran it (ptid/runs, ptid/method, leader_fixed.py).

Deterministic: a solve with a time limit stops after --work Gurobi work units instead, and is read as stopped by time; every
clock of the code stands still. So the same code gives the same trace on any day, and two codes that differ nowhere give
the same trace. --start: Algorithm 1 on the five days too. compare.py compares two traces field by field."""
import argparse
import hashlib
import importlib
import json
import math
import os
import pkgutil
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
os.environ.update(PTID_PENALTY="p2", PTID_P0_STRICT="1")       # the adopted runs' environment; the package reads none of it


class Clock:
    """The time module with perf_counter standing at 0."""
    def __getattr__(self, name):
        return getattr(time, name)

    @staticmethod
    def perf_counter():
        return 0.


def deterministic(work, tops):
    """Time limits by work, and the clocks of every loaded module of the packages `tops` stopped."""
    import gurobipy as gp
    base = gp.Model

    class ByWork(base):
        def optimize(self, *a, **k):
            if self.Params.TimeLimit < gp.GRB.INFINITY:
                self.Params.TimeLimit = gp.GRB.INFINITY
                self.Params.WorkLimit = work
            return base.optimize(self, *a, **k)

        @property
        def Status(self):
            s = base.getAttr(self, "Status")
            return gp.GRB.TIME_LIMIT if s == gp.GRB.WORK_LIMIT else s
    gp.Model, clock = ByWork, Clock()
    for name, mod in list(sys.modules.items()):
        if name.split(".")[0] in tops and getattr(mod, "time", None) is time:
            mod.time = clock


def load_all(package):
    """Import every module of a package, so that none keeps the real clock."""
    for m in pkgutil.walk_packages(importlib.import_module(package).__path__, package+"."):
        if not m.name.endswith("__main__"):
            importlib.import_module(m.name)


def say(*x, t0=time.time()):
    print(f"{time.time()-t0:6.0f} s ", *x, flush=True)


def code_digest(*folders):
    """Of the source files that a trace was made by (line endings apart)."""
    h = hashlib.sha256()
    for folder in folders:
        for p in sorted(Path(folder).rglob("*.py")):
            h.update(p.relative_to(folder).as_posix().encode()+p.read_bytes().replace(b"\r\n", b"\n"))
    return h.hexdigest()[:16]


def plain(x):
    import numpy as np
    if isinstance(x, dict):
        return {str(k): plain(v) for k, v in x.items()}
    if isinstance(x, (list, tuple, set, frozenset)):
        return [plain(v) for v in (sorted(x) if isinstance(x, (set, frozenset)) else x)]
    if isinstance(x, np.ndarray):
        return plain(x.tolist())
    if isinstance(x, np.generic):
        return x.item()
    if isinstance(x, float) and not math.isfinite(x):
        return str(x)
    return x


def digest(x):
    """Of arrays: their bytes, so that two digests agree only when every bit does."""
    import numpy as np
    h = hashlib.sha256()
    for k in sorted(x):
        a = np.ascontiguousarray(np.asarray(x[k], float))
        h.update(f"{k}{a.shape}".encode()+(a+0.).tobytes())
    return h.hexdigest()[:16]


def lines(tree):
    return sorted((sorted(int(i) for i in C) for C in tree), key=lambda C: (len(C), C))


def of_model(m):
    return dict(hours=m.T, leaves=m.leaves, sigma2=m.sigma2, gamma=m.gamma, eta=m.eta, line_price=m.alpha*m.N/2)


def of_order(u):
    import numpy as np
    return {} if u is None else {int(i): float(u[i]) for i in np.flatnonzero(u)}


def stored(path, case):
    row, = [r for r in map(json.loads, Path(path).read_text(encoding="utf-8").splitlines()) if r["feeder"] == case]
    return row


# ------------------------------------------------------------------ the production package
def package(name, a, row):
    P = lambda m: importlib.import_module(f"{name}.{m}")
    load_all(name)
    deterministic(a.work, {name.split(".")[0]})
    config, alg2, day_end, resources = P("config"), P("probing.algorithm2"), P("probing.day_end"), P("resources.cases")
    config.ORDER_SECONDS = 1e6
    S = row["splits"]["1"]
    case = resources.case_of(a.case, S["hours"])
    sim = P("resources.simulator").Simulator(case)
    first = case.hours-24
    data = sim.hours(0, first)
    out = dict(readings=digest(data), start=lines(S["start"]["tree"]), hours=[],
               source=code_digest(Path(importlib.import_module(name).__file__).parent))
    if a.start:
        model, tree, info = P("identification.algorithm1").identify(data, first)
        out["algorithm1"] = dict(model=of_model(model), first=lines(info["first"]["tree"]), pool=info["first"]["pool_lines"],
                                 passes=[package_pass(p) for p in info["passes"]], stop=info["stop"], tree=lines(tree),
                                 H=info["H"])
        return out
    hours = out["hours"]
    update, menu_of, people = alg2.Standing.update, P("probing.orders").menu, {}

    def updated(self, model, h):
        update(self, model, h)
        say("hour", h, len(self.open), "open")
        hours.append(dict(hour=h, model=of_model(model), lead="T", H=dict(self.H), kappa=dict(self.kappa),
                          trees={k: lines(T) for k, T in self.trees.items()}, asked=len(self.asked),
                          target={k: alg2.target(k) for k in self.open}))

    def watched(*args):
        w = people["w"] = P("resources.participants").participants(*args)
        menu, deliver = w.menu, w.deliver

        def offers(h):
            got = menu(h)
            hours[-1]["offers"] = {i: [list(o) for o in v] for i, v in got.items()}
            return got

        def delivered(h, u):
            dp, dq, log = deliver(h, u)
            hours[-1].update(change=digest(dict(dp=dp, dq=dq)), settled=log["settled"], kwh=log["kwh_delivered"],
                             devices=digest({k: getattr(w, k) for k in ("charge", "moved") if hasattr(w, k)}))
            return dp, dq, log
        w.menu, w.deliver = offers, delivered
        return w

    def kept(hour):
        got = menu_of(hour)
        hours[-1]["kept"] = {i: [list(o) for o in v] for i, v in got.items()}
        return got
    alg2.Standing.update, alg2.participants = updated, watched
    P("probing.orders").menu = P("baselines.spending").menu = kept
    rule = a.method
    if a.method not in ("PROP", "NOORD"):
        rule = P("baselines.spending").Spending(a.method, {int(h): c for h, c in json.loads(Path(a.plan).read_text()).items()},
                                                case.name, a.repetition)
    after, day = alg2.probe_day(case, sim, data, P("identification.sets").canonical(S["start"]["tree"]), first, rule, first)
    for h, e in zip(hours, day["hours"]):
        b = e.get("buyer", {})
        h.update(order=e["order"], cost=e["cost"], weight=e.get("weight", {}), expected=e.get("expected", {}),
                 solver=[b.get("J"), b.get("bound"), b.get("status")] if a.method == "PROP" else
                 [b.get("stop"), b.get("draws"), b.get("repairs")] if b else [])
    out.update(after=digest(after), cap_kw=day["cap_kw"], leader=lines(day["leader"]), leader_name=day["leader_name"],
               end_gaps=day["end_gaps"])
    out["plan"] = P("baselines.spending").spent_by(day)
    say("the day is done")
    model, tree, end = day_end.dual(after, day["leader"], first)
    say("DUAL is done")
    both = {k: end["runs"][k] for k in ("new", "leader")}
    accuracy = P("evaluation.accuracy").accuracy(tree, case)
    tests = P("evaluation.certificates").certificates(model, tree)
    out["dual"] = dict(model=of_model(model), path=end["path"], H_new=end["H_new"], H_leader=end["H_leader"], tree=lines(tree),
                       **{k: dict(start=lines(r["start"]), tree=lines(r["tree"]), passes=[package_pass(p) for p in r["passes"]],
                                  stop=r["stop"]) for k, r in both.items()})
    out["accuracy"] = {k: accuracy[k] for k in ("n", "kept", "right", "behind_right", "found", "false", "missed",
                                                "cabinets_found", "false_junctions", "f1")}
    true = {tuple(C) for C in case.true_lines}
    out["certificates"] = {" ".join(map(str, t["line"])): dict(certified=t["certified"], true=tuple(t["line"]) in true)
                           for t in tests}
    return out


def package_pass(p):
    return dict(new=lines(x["line"] for x in p["new"]), reselect=p["reselect"]["status"], swaps=len(p["swaps"]),
                polish=len(p["polish"]))


# ------------------------------------------------------------------ the study's code
def study(a, row):
    sys.path.insert(0, str(HERE.parent/"experiments"/"node_miqp"/"diagnostics"))
    os.environ["PTID_ETA_HOURS"] = str(row["splits"]["1"]["hours"]-24)
    import day_replay
    import leader_fixed
    for p in ("ptid.method", "ptid.cases"):
        load_all(p)
    from ptid.method import model as mm
    from ptid.runs import households as hh, main_cases as mc, node_probe2, probe_cert as P
    tops = {"ptid", "day_replay", "leader_fixed", "probed_baselines", "wrong_cert_check"}
    deterministic(a.work, tops)
    P.ORDER_SECONDS = 1e6
    S = row["splits"]["1"]
    first = S["hours"]-24
    of_old = lambda m: of_model(m) if hasattr(m, "eta") else dict(hours=m.T, leaves=m.leaves, sigma2=m.sigma2, gamma=m.gamma,
                                                                  eta=None, line_price=m.alpha*m.N/2)
    here = HERE.parent
    out = dict(start=lines(S["start"]["tree"]), hours=[],
               source=code_digest(here/"ptid"/"method", here/"ptid"/"runs", Path(day_replay.__file__).parent))
    arm = mc.arm_settings(mc.limits(mc.PROBE_LIMITS))
    if a.start:
        from ptid.method.identify import identify
        f = day_replay.case(row, S["hours"], mc.pf_of(S))
        data = P.Simulator(f).hours(0, first)
        got = identify(data["P"], data["Q"], data["Y"], data["V0sq"], data["Ppcc"], data["Qpcc"],
                       mc.arm_settings(mc.limits("mid"))["WGT"])
        out["readings"] = digest(data)
        out["raw"] = plain({k: v for k, v in got.items() if k not in ("model",)})
        model, _ = P.model_of(data, load=got["gate"]["load"])
        tree = got["lines"] if got["gate"]["load"] else got["tree"]
        out["algorithm1"] = dict(model=of_old(model), first=lines(got["first"]["tree"]), pool=got["first"]["pool"],
                                 stop="stable" if got["stop"].startswith("stable") else "pass limit",
                                 passes=[study_pass(p) for p in got["rounds"]], tree=lines(tree),
                                 H=float(node_probe2.score(model, tree)))
        return out
    hours, real = out["hours"], {k: getattr(P, k) for k in ("open_questions", "kappa_of", "offer_menu", "question_weights",
                                                            "evidence", "order", "model_of", "ask")}
    state, world, day = dict(model=None, trees=None, asked=0), hh.world, P.probe_day

    def model_of(data, *x, **k):
        m, load = real["model_of"](data, *x, **k)
        state["model"] = m
        return m, load

    def ask(*x, **k):
        state["trees"], state["asked"] = real["ask"](*x, **k), state["asked"]+1
        return state["trees"]

    def open_questions(H, lead, need):
        delta = real["open_questions"](H, lead, need)
        frame = sys._getframe(1).f_locals
        say("hour", frame["h"], "leader", lead, len(delta), "open")
        hours.append(dict(hour=frame["h"], model=of_old(state["model"]), lead=lead, H=dict(H), asked=state["asked"],
                          kappa={k: float(frame["kappa"][k]) for k in delta}, target={k: float(need[k]) for k in delta},
                          trees={k: lines(T) for k, T in frame["trees"].items()}, weight={}, expected={}, solver=[]))
        return delta

    def order(*x, **k):
        u, info = real["order"](*x, **k)
        hours[-1]["solver"] = [info["J"], info["bound"], info["status"]]
        return u, info

    def question_weights(*x):
        hours[-1]["weight"] = real["question_weights"](*x)
        return hours[-1]["weight"]

    def evidence(seps, u):
        e = real["evidence"](seps, u)
        hours[-1].setdefault("first_evidence", e)           # the day asks for the order's first, then for no order's
        return e

    def menu_kept(*x):
        got = real["offer_menu"](*x)
        hours[-1]["kept"] = {i: [list(o) for o in v] for i, v in got.items()}
        return got

    class Watched:
        def __init__(self, w):
            self.w = w

        def __getattr__(self, name):
            return getattr(self.w, name)

        def menu(self, h):
            got = self.w.menu(h)
            hours[-1]["offers"] = {i: [list(o) for o in v] for i, v in got.items()}
            return got

        def deliver(self, h, u):
            e = sys._getframe(1).f_locals["entry"]
            dp, dq, log = self.w.deliver(h, u)
            charge = {"charge": self.w.soc} if hasattr(self.w, "soc") else {"charge": self.w.S, "moved": self.w.e}
            hours[-1].update(change=digest(dict(dp=dp, dq=dq)), settled=log["settled"], kwh=log["kwh_delivered"],
                             devices=digest(charge), order=of_order(u), cost=e["cost"])
            return dp, dq, log

    def probe_day(f, sim, data, *x, **k):
        out["readings"] = digest(data)
        try:
            after, log, targets, lead = got = day(f, sim, data, *x, **k)
        finally:
            for name, value in real.items():
                setattr(P, name, value)
            hh.world = world
        out.update(after=digest(after), leader=lines(lead), leader_name=targets["lead"],
                   cap_kw=float(P.order_cap(after, f))*P.BASE_KW, end_gaps=targets["end"])
        for h, e in zip(hours, log):
            b = e.get("baseline")
            if b is not None:
                h["solver"] = [b.get("stop"), b.get("draws"), b.get("repairs")] if "draws" in b or "stop" in b else []
        return got
    for name, value in dict(open_questions=open_questions, order=order, question_weights=question_weights, evidence=evidence,
                            offer_menu=menu_kept, model_of=model_of, ask=ask).items():
        setattr(P, name, value)
    hh.world, P.probe_day = (lambda *x, **k: Watched(world(*x, **k))), probe_day
    overrides = [["START_CLIMB", "0"], ["SWITCH_CLIMB", "0"]]
    node_probe2.ST = arm["VAL0"]
    baseline = None
    if a.method == "NOORD":
        row = dict(row, noord=True, budget=dict(homes=None, cap_hour=None, cap_day=0., value=20000.))
    elif a.method != "PROP":
        plan = {int(h): c for h, c in json.loads(Path(a.plan).read_text()).items()}
        if a.method == "RAND-F":
            plan = day_replay.plan_f(plan, row["feeder"], a.repetition)
        baseline = dict(rule=a.method, plan=plan, rep=a.repetition, basis="settled", source="equivalence", proposed={},
                        **({} if a.method == "EXC" else dict(fill="repair")))
    day_replay.settings_of(row, overrides)
    x5 = day_replay.job(row, 1, S["hours"], overrides, "VAL0", None, baseline)
    for h in hours:
        h["expected"] = h.pop("first_evidence", {})
    say("the day is done")
    out["plan"] = day_replay.plan_of(x5, 1, "settled")
    rec = leader_fixed.job_dual(x5, True, ("D",), "WG", True, False, "WGT")
    say("DUAL is done")
    out["dual_raw"] = plain({k: rec[k] for k in ("why", "start", "runs", "trees") if k in rec})
    w, runs, trees = rec["why"]["D"], rec["runs"], rec["trees"]
    side = lambda p: dict(start=lines(trees[f"{p}0"]), tree=lines(trees[f"{p}:every"]),
                          passes=[study_pass(x) for x in runs[f"{p}:every"]["passes"]], stop=runs[f"{p}:every"]["stop"])
    out["dual"] = dict(path=dict(N="new", L="leader")[w["path"]], H_new=runs["N:every"]["H"], H_leader=runs["L:every"]["H"],
                       tree=lines(trees["D"]), new=side("N"), leader=side("L"))
    f = mc.make_main(*day_case(a.case))
    got, full = rec["outcomes"]["D"] if not rec["cert_source"]["D"]["logged"] else (x5["splits"]["1"]["days"][0],
                                                                                    rec["cert_source"]["D"]["full"])
    flags = dict(zip((tuple(r) for r in f.root_lines()), got["certified"]))
    junctions = [tuple(L) for L in P.cabinet_lines(trees["D"])]
    wrong = {tuple(q["line"]) for q in full["full"]}
    out["certificates"] = {" ".join(map(str, L)): dict(certified=bool(flags.get(L, L in wrong)), true=L in set(f.truth()[0]))
                           for L in junctions}
    out["tested_false"] = full["false_cabinets"]
    T = [tuple(C) for C in trees["D"]]
    true, roots = set(f.truth()[0]), [tuple(r) for r in f.root_lines()]
    behind = sorted({i for r in roots for i in r})
    out["accuracy"] = dict(n=f.n, kept=f.n-mc.mast_metrics(T, f)["mast_distance"], right=mc.right_paths(T, f)[0],
                           behind_right=mc.right_paths(T, f, behind)[0], found=len(set(T) & true), false=len(set(T)-true),
                           missed=len(true-set(T)), cabinets_found=sum(r in set(T) for r in roots),
                           false_junctions=sum(L not in true for L in junctions), f1=2*len(set(T) & true)/(len(T)+len(true)))
    return out


def day_case(name):
    _, _, pool, layout, draw, _, s = name.split("_")
    return layout, int(s[1:]), int(draw), pool


def study_pass(p):
    added = p.get("added", (p.get("price") or {}).get("added", []))
    status = p["reselect"] if "reselect" in p else ((p.get("price") or p).get("re_solve") or p.get("selection") or {})
    polish = p.get("polish")
    return dict(new=lines(added) if not isinstance(added, int) else added,
                reselect=status.get("status") if isinstance(status, dict) else status,
                swaps=p["swaps"] if "swaps" in p else len((p.get("swap") or {}).get("swaps", [])),
                polish=polish if isinstance(polish, int) else len(polish or ()))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("code")
    ap.add_argument("rows")
    ap.add_argument("case")
    ap.add_argument("out")
    ap.add_argument("--method", default="PROP", choices=("PROP", "NOORD", "RAND-H", "RAND-F", "EXC"))
    ap.add_argument("--plan", help="the JSON {hour: CNY} of PROP's day, for a spending rule")
    ap.add_argument("--repetition", type=int, default=1)
    ap.add_argument("--work", type=float, default=10.)
    ap.add_argument("--start", action="store_true")
    args = ap.parse_args()
    t0 = time.time()
    r = stored(args.rows, args.case)
    result = study(args, r) if args.code == "study" else package(args.code, args, r)
    result = plain(dict(result, code=args.code, case=args.case, method=args.method, work=args.work))
    Path(args.out).write_text(json.dumps(result), encoding="utf-8")
    print(args.code, args.case, args.method, "start" if args.start else "day", f"{time.time()-t0:.0f} s")
