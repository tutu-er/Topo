"""Closed-loop equivalence on real development cases (2026-12-19 audit, P0.2): PROP's 5 + 1 rung run by the study's
code (as phaseP1closed.sh runs it: day_replay's start with WGT, the day with VAL0 and the D3 overrides, then
leader_fixed's DUAL with arms D, loop arm WG, limits WGT) and by this directory's alg2, on the same case, with the same
instrumentation on both sides. Per hour it records the leader, the open questions, the participants' menus (a digest),
the order cap and CNY budget handed to the order, the order, the committed cost, the delivery (settlement, fuse cut),
each battery's state of charge and the observations (a digest of the joined data); then the leader changes, DUAL's
path, H values and tree, and the full certificates (node_probe2.outcome and the full false-certificate check).

Two modes, so implementation differences are told apart from solver variability:
  closed   both sides choose their own orders (the order MIQPs and DUAL's MIQPs may stop at time limits);
  replay   this directory's day takes the study's logged orders hour by hour (probe_cert.order returns them), so the
           world, the delivery, the settlement, the batteries, the observations and the leaders must agree exactly; a
           difference there is an implementation difference, not the solver.

    python check_closed_loop.py run --side study      --case M2s 81 0 --out OUT_study.json
    python check_closed_loop.py run --side standalone --case M2s 81 0 --out OUT_sa.json
    python check_closed_loop.py run --side standalone --case M2s 81 0 --replay OUT_study.json --out OUT_replay.json
    python check_closed_loop.py compare OUT_study.json OUT_replay.json [--strict]

The study's side imports ptid in a separate process (as check_equivalence.py does). Nothing here is a result row.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
DIAG = HERE.parent/"experiments"/"node_miqp"/"diagnostics"
BUDGET = (12, 2000., 30000., 20000.)


def digest(x):
    import numpy as np
    if isinstance(x, dict):
        return hashlib.md5(json.dumps({str(k): digest(v) for k, v in sorted(x.items(), key=lambda kv: str(kv[0]))},
                                      sort_keys=True).encode()).hexdigest()[:16]
    if isinstance(x, (list, tuple)):
        return hashlib.md5(json.dumps([digest(v) for v in x]).encode()).hexdigest()[:16]
    a = np.ascontiguousarray(np.asarray(x, float).round(9))
    return hashlib.md5(a.tobytes()+str(a.shape).encode()).hexdigest()[:16]


def js(x):
    import numpy as np
    if isinstance(x, dict):
        return {str(k): js(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [js(v) for v in x]
    if isinstance(x, np.ndarray):
        return js(x.tolist())
    if isinstance(x, (np.integer,)):
        return int(x)
    if isinstance(x, (np.floating,)):
        return float(x)
    return x


def instrument(pc, hh, replay=None):
    """Wrap probe_cert.order (record the cap, the budget, the menus' digest and the order; with `replay`, return the
    logged order of that hour instead of solving) and households.world (record each hour's delivery, settlement and
    the batteries' state of charge). Returns the record list (one dict per hour)."""
    import numpy as np
    class Rec(list):
        pass
    rec = Rec()
    order0, world0 = pc.order, hh.world

    def order(model, pred, lead, delta, fc, up, down, cap, budget, weight=None, offers=None):
        h = len(rec)-1
        e = rec[h]
        e.update(cap=float(cap), budget=float(budget), offers=digest(offers) if offers is not None else None)
        if replay is None:
            u, info = order0(model, pred, lead, delta, fc, up, down, cap, budget, weight, offers)
        else:
            want = replay[h]["order"] or {}
            u = None
            if want:
                u = np.zeros(model.n)
                for i, kw in want.items():
                    u[int(i)] = kw/pc.BASE_KW
            info = dict(replayed=True)
        e["order"] = None if u is None else {int(i): float(u[i])*pc.BASE_KW for i in np.flatnonzero(u)}
        return u, info

    def world(f, sim, first_hour, *more, **kw):
        w = world0(f, sim, first_hour, *more, **kw)
        menu0, deliver0 = w.menu, w.deliver

        def menu(h):
            rec.append(dict(hour=h))
            m = menu0(h)
            rec[-1]["menu"] = digest(m) if m is not None else None
            return m

        def deliver(h, u):
            if not rec or rec[-1]["hour"] != h:
                rec.append(dict(hour=h))
            out = deliver0(h, u)
            soc = getattr(w, "soc", None)
            rec[-1].update(delivery=js(out[2]), soc=None if soc is None else [round(float(s), 9) for s in soc],
                           dp=digest(out[0]), dq=digest(out[1]))
            return out
        w.menu, w.deliver = menu, deliver
        return w
    pc.order, hh.world = order, world

    def restore():                  # after the day: DUAL's rebuild of the day's data is not recorded
        pc.order, hh.world = order0, world0
    rec.restore = restore
    return rec


def summary(log, targets, data, dual, outcome, false_cert, rec, start_tree, seconds):
    from_log = [dict(hour=e["hour"], lead=e["lead"], open=sorted(map(str, e["open"])), cost=round(e["cost"], 6))
                for e in log]
    for a, b in zip(from_log, rec):
        a.update({k: b.get(k) for k in ("menu", "cap", "budget", "offers", "order", "delivery", "soc", "dp", "dq")})
    leads = [e["lead"] for e in log]
    return js(dict(start_tree=sorted(sorted(C) for C in start_tree), hourly=from_log,
                   leader_changes=sum(1 for a, b in zip(leads, leads[1:]) if a != b),
                   lead_tree=sorted(sorted(C) for C in targets["lead_tree"]),
                   observations={k: digest(v) for k, v in sorted(data.items())},
                   dual=dual, outcome=outcome, false_certified=sorted(sorted(g) for g in false_cert),
                   seconds=seconds))


def run_standalone(layout, seed, draw, replay=None, old_cap=False):
    import alg2
    import cases
    from topo.runs import households, probe_cert
    f = cases.case(layout, seed, draw, days=6)
    if old_cap:                     # the cap before the 2026-12-19 fix (f.hours: the probing day's demand included)
        def order_cap(data, f=None):
            if f is not None and getattr(f, "der", ""):
                return probe_cert.AGG_SHARE*float(f.demand(0)[0][:4*f.hours].sum(axis=1).mean())
            return probe_cert.AGG_SHARE*float(abs(data["P"]).mean(axis=0).sum())
        probe_cert.order_cap = order_cap
    t0 = time.perf_counter()
    sim, data, tree, S = alg2.start(f, 1, budget=BUDGET)
    rec = instrument(probe_cert, households, replay)
    captured = {}
    day0 = probe_cert.probe_day

    def probe_day(*a, **k):
        out = day0(*a, **k)
        rec.restore()
        captured.update(log=out[1], targets=out[2], data=out[0])
        return out
    probe_cert.probe_day = probe_day
    data, tree, d = alg2.day(f, sim, data, S["tree"], f.hours-24, budget=BUDGET)
    dual = {k: d["dual"][k] for k in ("path", "H", "H_N", "H_L", "tree", "N0", "L0")}
    outcome = {k: d[k] for k in ("found", "certified", "wrong") if k in d}
    return summary(captured["log"], captured["targets"], captured["data"], dual, outcome, d["false_certified"], rec,
                   S["tree"], time.perf_counter()-t0)


def run_study(layout, seed, draw, replay=None):
    """The study's rung as phaseP1closed.sh runs it (check_equivalence.study_smoke on a real case)."""
    import check_equivalence as ce
    import leader_fixed
    import probed_baselines
    from dataclasses import replace
    from ptid.method import model as model_module
    from ptid.runs import households, main_cases as mc, node_probe2, probe_cert as P
    from ptid.runs.node_study import Simulator
    f = mc.make_main(layout, seed, draw, "dev")
    f = replace(f, hours=24*6)
    hours = f.hours-24
    t0 = time.perf_counter()
    model_module.ETA_HOURS = hours
    mc.probe_settings(BUDGET, (), ce.STUDY_ARM)
    sim = Simulator(f)
    undecided = []
    tree, model, _, _ = node_probe2.refit(sim.hours(0, hours), P.SECONDS, undecided=undecided)
    S0 = dict(**P.outcome(model, tree, f, P.SECONDS), undecided=P.rises(undecided))
    mc.probe_settings(BUDGET, (), ce.DAY_ARM)
    for name, value in ce.DAY_OVERRIDES:
        setattr(P, name, value)
    rec = instrument(P, households, replay)
    captured = {}
    day0 = P.probe_day

    def probe_day(*a, **k):
        out = day0(*a, **k)
        rec.restore()
        captured.update(log=out[1], targets=out[2], data=out[0])
        return out
    P.probe_day = probe_day
    sim = Simulator(f)
    data, _, day = P.probing_day(f, sim, sim.hours(0, hours), S0["tree"], hours, 1,
                                 attached=[u["line"] for u in S0["undecided"]])
    S = dict(start=S0, days=[day], switches=P.run_switches(), hours=f.hours, pf=list(getattr(f, "pf", ())))
    row = dict(feeder=f.name, budget=dict(homes=BUDGET[0], cap_hour=BUDGET[1], cap_day=BUDGET[2], value=BUDGET[3]),
               refit_arm=ce.DAY_ARM, switches=[], splits={"1": S})
    probed_baselines.case = lambda *a, **k: f
    leader_fixed.meas = lambda name, tree: None
    leader_fixed.deletions = lambda *a, **k: {}
    rec_d = leader_fixed.job_dual(row, True, ("D",), ce.LOOP_ARM, True, False, ce.DUAL_LIMITS)
    o = rec_d["outcomes"]["D"][0] if "D" in rec_d["outcomes"] else day
    w = rec_d["why"]["D"]
    dual = dict(path=w["path"], H=w["H"], H_N=w["H_N"], H_L=w["H_L"], tree=rec_d["trees"]["D"],
                N0=rec_d["trees"]["N0"], L0=rec_d["trees"]["L0"])
    outcome = {k: o[k] for k in ("found", "certified", "wrong") if k in o}
    false_cert = o.get("false_certified") or rec_d.get("false_certified", {}).get("D", []) or []
    return summary(captured["log"], captured["targets"], captured["data"], dual, outcome, false_cert, rec,
                   S0["tree"], time.perf_counter()-t0)


def compare(a, b, strict=False):
    """Differences between two records, grouped: the deterministic part (world, delivery, batteries, observations,
    leaders: must agree under replay) and the solver part (orders, DUAL, certificates)."""
    det, sol = [], []
    for x, y in zip(a["hourly"], b["hourly"]):
        h = x["hour"]
        for k in ("menu", "cap", "budget", "delivery", "soc", "dp", "dq", "lead", "open", "cost"):
            vx, vy = x.get(k), y.get(k)
            same = (abs(vx-vy) <= 1e-9*max(1., abs(vx))) if isinstance(vx, float) and isinstance(vy, float) else vx == vy
            if not same:
                det.append(f"hour {h} {k}: {str(vx)[:80]} vs {str(vy)[:80]}")
        if x.get("order") != y.get("order"):
            sol.append(f"hour {h} order differs")
    if len(a["hourly"]) != len(b["hourly"]):
        det.append(f"hours {len(a['hourly'])} vs {len(b['hourly'])}")
    for k in ("start_tree", "lead_tree", "leader_changes", "observations"):
        if a[k] != b[k]:
            det.append(f"{k} differs")
    for k in ("dual", "outcome", "false_certified"):
        if json.dumps(a[k], sort_keys=True) != json.dumps(b[k], sort_keys=True):
            sol.append(f"{k}: {json.dumps(a[k], sort_keys=True)[:160]} vs {json.dumps(b[k], sort_keys=True)[:160]}")
    return det, sol


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run")
    r.add_argument("--side", choices=("study", "standalone"), required=True)
    r.add_argument("--case", nargs=3, required=True, metavar=("LAYOUT", "SEED", "DRAW"))
    r.add_argument("--replay")
    r.add_argument("--old-cap", action="store_true")
    r.add_argument("--out", required=True)
    c = sub.add_parser("compare")
    c.add_argument("a")
    c.add_argument("b")
    c.add_argument("--strict", action="store_true")
    args = ap.parse_args()
    if args.cmd == "compare":
        a, b = (json.load(open(p, encoding="utf-8")) for p in (args.a, args.b))
        det, sol = compare(a, b)
        print(f"deterministic part: {len(det)} differences" + "".join(f"\n  {d}" for d in det[:30]))
        print(f"solver part: {len(sol)} differences" + "".join(f"\n  {d}" for d in sol[:30]))
        sys.exit(1 if det or (args.strict and sol) else 0)
    layout, seed, draw = args.case[0], int(args.case[1]), int(args.case[2])
    replay = json.load(open(args.replay, encoding="utf-8"))["hourly"] if args.replay else None
    if args.side == "study":
        if os.environ.get("_CLOSED_LOOP_STUDY") != "1":       # re-exec with ptid importable, the study's environment
            env = dict(os.environ, PYTHONPATH=os.pathsep.join([str(HERE.parent), str(HERE), str(DIAG)]),
                       PTID_PENALTY="p2", _CLOSED_LOOP_STUDY="1")
            for k in ("PTID_ETA_HOURS", "PTID_P_S"):
                env.pop(k, None)
            sys.exit(subprocess.run([sys.executable, "-B", str(Path(__file__).resolve()), *sys.argv[1:]], cwd=HERE,
                                    env=env).returncode)
        out = run_study(layout, seed, draw, replay)
    else:
        out = run_standalone(layout, seed, draw, replay, args.old_cap)
    Path(args.out).write_text(json.dumps(out), encoding="utf-8")
    print(f"wrote {args.out}: {len(out['hourly'])} hours, {sum(1 for e in out['hourly'] if e.get('order'))} order "
          f"hours, DUAL path {out['dual'].get('path')}, {out['seconds']:.0f} s")


if __name__ == "__main__":
    sys.path.insert(0, str(HERE))
    main()
