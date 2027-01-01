"""OF's cleanup (EXPERIMENTS.md, "Offer formation and cleanup (OF)", finding 2): the probing day lost what no longer
decided anything under HG-W (the first freeze's weight rules and their pi_R, phi_R, order rates and switches, the
temporary devices, KAPPA_HALF folded to p0 = 1/2), and the hourly log's "terms" became HG-W's "p_R"; OF C1b removed
the passive rate, its margin, Z_DAY and SAMPLE_HOURS (with Z_DAY = 0 a question's need was its target whatever the
rate) and the KAPPA switch with kappa_of's "leader" rule. It changes no decision: against probe_cert as of REF (the
commit before OF, loaded from git), the same weights, needs and kappa_R to the bit on fixed inputs, the same order, and
the same probing day on alg2_smoke's 12-meter check feeder (check 7's) with the real order: the same data, hourly log
(but "terms" / "p_R"; its "need" and "kappa" compared), targets (but the devices' fields), costs and trees.
PTID_P0_STRICT=1: a test that needs git's REF fails instead of being skipped. Run from topology_study:
    python -m pytest -q ptid/tests/test_of_cleanup.py"""
import json
import math
import os
from pathlib import Path
import subprocess
from types import ModuleType

import numpy as np
import pytest

from ptid.runs import probe_cert as P
from ptid.runs.node_study import _plain

REF = "71769df"                                   # the branch's base: the day before OF
STRICT = os.environ.get("PTID_P0_STRICT") == "1"


def reference_module():
    """probe_cert as of REF, loaded from git under its own name; skipped without git (failed under PTID_P0_STRICT=1)."""
    root = Path(__file__).resolve().parents[3]
    try:
        src = subprocess.run(["git", "show", f"{REF}:topology_study/ptid/runs/probe_cert.py"], cwd=root,
                             capture_output=True, text=True, check=True, encoding="utf-8").stdout
    except (OSError, subprocess.CalledProcessError):
        if STRICT:
            pytest.fail(f"git or commit {REF} not available (PTID_P0_STRICT=1: no skip)")
        pytest.skip(f"git or commit {REF} not available")
    mod = ModuleType("probe_cert_of_ref")
    mod.__file__ = P.__file__
    exec(compile(src, f"probe_cert@{REF}", "exec"), mod.__dict__)
    return mod


def as_before(log, targets):
    """A day's log and targets without what OF changed in the record only: the hourly "terms" (REF) and "p_R" (now),
    REF's "fit" (the last hour's fit z, log only, removed at OF's point 6), the solver's menu counts "offered" and
    "kept" (now), and the targets' "devices" and "estimate" (REF's, always empty with DEVICES 0); the hour's cost to
    REF's 0.1 CNY (unrounded since OF's point 7); and without the order solver's wall-clock seconds."""
    drop = ("seconds", "offered", "kept")
    log = [{k: ({a: b for a, b in v.items() if a not in drop} if k == "solver" else round(v, 1) if k == "cost" else v)
            for k, v in e.items() if k not in ("terms", "p_R", "fit")} for e in json.loads(json.dumps(log,
                                                                                                    default=_plain))]
    targets = {k: v for k, v in json.loads(json.dumps(targets, default=_plain)).items()
               if k not in ("devices", "estimate")}
    return log, targets


def test_ref_is_the_method_of_the_second_freeze():
    """REF's defaults are the ones the cleanup folds: HG-W on (HALF_GAP with the accuracy weights), p0 = 1/2, no
    devices, Z_DAY 0, so its other weight rules, order rates and devices never ran in PROP's day; with PHI on, AIM_LOG's
    log-only phi_off branch (which found order rates) never ran either (AIM_LOG is on in the study: a log only)."""
    ref = reference_module()
    assert ref.HALF_GAP is True and ref.WEIGHTS == "accuracy" and ref.KAPPA_HALF is True and ref.DEVICES == 0
    assert ref.STAKES is True and ref.Z_DAY == 0. and ref.PHI is True and ref.PI == "decided"
    assert ref.KAPPA == "usefulness" and ref.KAPPA_MIN == .25


def test_needs_and_kappa_as_before():
    """OF C1b: REF's need, margin(kappa_R x passive rate, hours left, target), is today's target to the bit for any
    rate, kappa_R and hour (Z_DAY = 0), and REF's kappa_of with KAPPA "usefulness" is today's to the bit."""
    ref = reference_module()
    rng = np.random.default_rng(12191)
    keys = ("L3 meter 4", "load to root", "load to L2", "undecided 0", "led 1", "add 0 1", "new at root", "L1 removed")
    for _ in range(2000):
        k, h = keys[int(rng.integers(len(keys)))], int(rng.integers(0, 25))
        rate, kappa = float(rng.uniform(0., 2.))*(rng.random() < .9), float(rng.uniform(.25, 1.))
        assert ref.margin(kappa*rate, 24-h, ref.target(k)) == P.target(k) == ref.target(k)
    for _ in range(300):
        S, E, p0 = float(rng.normal(0., 4.)), float(rng.uniform(0., 12.)), (0., .5, float(rng.uniform(0., 1.)))[
            int(rng.integers(3))]
        assert ref.kappa_of(S, E, p0) == max(.25, P.kappa_of(S, E, p0))      # the floor was dropped on 2026-12-27


def test_weights_and_order_as_before():
    """On fixed inputs (random scores, shortfalls, passive and order rates, hours, n) today's weights are REF's to the
    bit, and the hour's order with them is REF's (the same u, J and cost)."""
    ref = reference_module()
    rng = np.random.default_rng(1219)
    for _ in range(300):
        H = {"T": float(rng.normal(0., 3.)), **{f"R{i}": float(rng.normal(0., 8.)) for i in range(7)}}
        delta = {k: float(rng.uniform(.01, 9.)) for k in H if k != "T" and rng.random() < .8}
        trees = {k: [(0, 1)] for k in H}
        rate = {k: float(rng.uniform(0., .3)) for k in delta}
        reach = {k: float(rng.uniform(0., 1.)) for k in delta}
        old = ref.question_weights(trees, "T", H, delta, int(rng.integers(5, 80)), rate, int(rng.integers(1, 25)),
                                   reach if rng.random() < .5 else None)
        new = P.question_weights(H, "T", delta)
        assert list(old) == list(new) and all(old[k] == new[k] for k in old)          # == on floats: to the bit
        p = P.p_wrong(H, "T", delta)
        assert all(new[k] == 2*p[k] for k in new)
    from ptid.runs import main_cases as mc
    from ptid.tests.test_probe_order import oa_case
    mc.probe_settings((12, 2000, 30000, 20000))
    for seed in range(3):
        c = oa_case(seed)
        H = {"T": 0., **{k: 4.6-d for k, d in c.delta.items()}}
        w_old = ref.question_weights({k: [] for k in H}, "T", H, c.delta, c.model.n, None, 24, None)
        w_new = P.question_weights(H, "T", c.delta)
        a = ref.order(c.model, {"T": c.lead, **c.pred}, "T", c.delta, c.fc, c.up, c.down, c.cap, 150., w_old)
        b = P.order(c.model, {"T": c.lead, **c.pred}, "T", c.delta, c.fc, c.up, c.down, c.cap, 150., w_new)
        assert (a[0] is None) == (b[0] is None) and (a[0] is None or np.array_equal(a[0], b[0]))
        assert a[1]["J"] == b[1]["J"]


def test_order_builds_the_menu_once(monkeypatch):
    """OF's point 6: the hour's order builds the operator's menu once (probe_order_exact.menu, read by the shortlist
    and the MIQP) and counts from it: "kept" = sum over participants of (group size - 1), the operator's zero option
    left out; "offered" = every offer of the participants' menus (no zero option in them); the order as before."""
    from ptid.runs import main_cases as mc, probe_order_exact as poe
    from ptid.tests.test_probe_order import oa_case
    mc.probe_settings((12, 2000, 30000, 20000))
    calls = []
    real = P.offer_menu

    def counted(case, budget):
        out = real(case, budget)
        calls.append(sum(len(g)-1 for g in out.values()))
        return out
    monkeypatch.setattr(P, "offer_menu", counted)
    monkeypatch.setattr(poe, "menu", lambda *a, **k: pytest.fail("a second menu"))   # the solvers read the order's
    for seed in range(3):
        c = oa_case(seed)
        H = {"T": 0., **{k: 4.6-d for k, d in c.delta.items()}}
        u, info = P.order(c.model, {"T": c.lead, **c.pred}, "T", c.delta, c.fc, c.up, c.down, c.cap, 150.,
                          P.question_weights(H, "T", c.delta))
        assert len(calls) == seed+1 and info["kept"] == calls[-1] and info["offered"] is None    # room-based blocks
    offers = {0: [(.01, 1.), (-.01, .5)], 2: [(.02, 2.)]}
    c = oa_case(0)
    monkeypatch.setattr(poe, "menu", real)
    u, info = P.order(c.model, {"T": c.lead, **c.pred}, "T", c.delta, c.fc, c.up, c.down, c.cap, 150., None, offers)
    assert info["offered"] == 3 and info["kept"] == calls[-1] <= 3


def test_smoke_day_as_before(monkeypatch):
    """alg2_smoke's 12-meter check feeder (check 7's): 2 passive days, then the study's probing day (probe_settings
    with VAL0 and D3's START_CLIMB=0, SWITCH_CLIMB=0, as day_replay runs PROP's day; probing_day with its day end) from
    the true tree less its largest inner line, with the real hourly order: today's day is REF's (the data, every
    hour's order and cost, the log but "terms" / "p_R", the targets but the devices' fields, the day's leader and end
    trees, the outcome). REF gets today's power cap and no floor on kappa: the cleanup of 2026-12-27 changed nothing
    else in the day (the limits on customers and CNY are the row's budget, here the old one for both)."""
    import sys
    from ptid.method import model as model_module
    from ptid.runs import main_cases as mc
    from ptid.runs.node_study import Feeder, Simulator, truth
    ref = reference_module()
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]/"standalone"))
    import alg2_smoke
    monkeypatch.setattr(ref, "order_cap", P.order_cap)
    monkeypatch.setattr(ref, "KAPPA_MIN", 0.)
    f = Feeder(**alg2_smoke.FEEDER)
    hours = f.hours-24
    true = [tuple(C) for C in truth(f)[0]]
    inner = max((C for C in true if 2 <= len(C) < f.n), key=len)
    start = [C for C in true if C != inner]
    old_eta = model_module.ETA_HOURS
    out = []
    try:
        model_module.ETA_HOURS = hours
        for m in (P, ref):
            mc.probe_settings((12, 2000, 30000, 20000), (), "VAL0")
            m.START_CLIMB, m.SWITCH_CLIMB = False, False
            sim = Simulator(f)
            data, tree, day = m.probing_day(f, sim, sim.hours(0, hours), start, hours, 1)
            out.append((data, tree, day))
    finally:
        model_module.ETA_HOURS = old_eta
        for m in (P, ref):
            m.START_CLIMB, m.SWITCH_CLIMB = True, True
        mc.probe_settings((12, 2000, 30000, 20000))
    (da, ta, a), (db, tb, b) = out
    assert sorted(da) == sorted(db) and all(np.array_equal(da[k], db[k]) for k in da)
    assert [list(C) for C in ta] == [list(C) for C in tb]
    la, tga = as_before(a["hourly"], a["targets"])
    lb, tgb = as_before(b["hourly"], b["targets"])
    assert la == lb and tga == tgb
    assert all("need" in e and "kappa" in e for e in la) and any(e["need"] for e in la) and any(e["kappa"] for e in la)
    assert any(e["order"] for e in la) and any("p_R" in e for e in a["hourly"])        # the order branch ran
    assert all(math.isclose(sum(e["p_R"].values())*2, sum(e["weight"].values()),
                            abs_tol=1.5e-4*len(e["p_R"])+1e-9)        # both logged to 4 decimals
               for e in a["hourly"] if "p_R" in e)
    rest = lambda d: json.loads(json.dumps({k: v for k, v in d.items() if k not in ("hourly", "targets", "end_trace")},
                                           default=_plain))
    assert rest(a) == rest(b)
    trace = json.loads(json.dumps(a["end_trace"], default=_plain))      # the 2026-12-22 review: the hours' solves and
    assert trace["hourly_solves"] and all(set(c) == {"proved", "stopped", "stopped_gaps_h"}     # the certificates' are
                                          for c in trace["hourly_solves"].values())             # logged with the day
    assert all(x["step"] == "certificate" for x in trace["certificate_log"])
    assert not any(x["step"] == "certificate" for x in trace["solve_log"])
