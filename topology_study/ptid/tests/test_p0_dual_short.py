"""P0, track B: DUAL's certificate reuse (leader_fixed.job_dual, the orchestrator's decision 9: --whole-tree) and its
logging (--audit), both off by default with the record as before (compared with c37c1b0's job_dual on the same stubs);
and alg2_spec item 7: the 4 + 1 (eta 96 h) and 3 + 1 (eta 72 h) paths of day_replay, leader_fixed and wrong_cert_check
take the start from the rung's own length (no 6 days anywhere), with the noise estimate's limit at 72 h. Stubs only:
no case file, no Gurobi solve."""
import importlib.util
import io
import subprocess
import sys
import tokenize
from dataclasses import dataclass, field
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

from ptid.method import identify, solvelog
from ptid.method.sets import canonical
from ptid.runs import main_cases as mc, node_probe2, node_study

DIAG = Path(__file__).resolve().parents[2]/"experiments"/"node_miqp"/"diagnostics"


def load(name, path=None):
    spec = importlib.util.spec_from_file_location(name, path or DIAG/f"{name}.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


lf = load("leader_fixed")           # puts the diagnostics folder on sys.path (day_replay, probed_baselines, ...)
import day_replay as dr             # noqa: E402
import probed_baselines as pb       # noqa: E402
import wrong_cert_check as wcc      # noqa: E402


# ------------------------------------------------------------------ cert_reuse (decision 9)
DAY = dict(tree=[[0, 1], [2, 3, 4]], load={"line": [2, 3, 4]})     # n = 4, the day's model with the load (leaf 4)


def test_cert_reuse_whole_tree():
    n = 4
    same = [(0, 1), (2, 3, 4)]
    load_moved = [(0, 1, 4), (2, 3)]                 # the same meter groupings, the load elsewhere
    other = [(0, 2)]
    assert lf.cert_reuse(same, DAY, True, n, whole=True) == (True, "whole tree")
    assert lf.cert_reuse(load_moved, DAY, True, n, whole=True) == (False, "unmetered-load leaf differs")
    assert lf.cert_reuse(same, DAY, False, n, whole=True) == (False, "load decision differs")
    assert lf.cert_reuse(other, DAY, True, n, whole=True) == (False, "meter groupings differ")
    no_load = dict(tree=[[0, 1], [2, 3]])
    assert lf.cert_reuse([(0, 1), (2, 3)], no_load, False, n, whole=True) == (True, "whole tree")
    assert lf.cert_reuse([(0, 1), (2, 3)], no_load, True, n, whole=True) == (False, "load decision differs")
    # off (the default): the meter groupings alone, as before P0
    for tree, load_ in ((same, True), (load_moved, True), (same, False), (other, True)):
        old = lf.meters(tree, n) == lf.meters(lf.T(DAY["tree"]), n)
        assert lf.cert_reuse(tree, DAY, load_, n)[0] is old
    assert lf.cert_reuse(load_moved, DAY, True, n)[0] is True


# ------------------------------------------------------------------ job_dual on stubs
N = 4
N0 = [(0, 1)]
L0 = [(0, 1), (2, 3)]
DAY_TREE = [[0, 1], [2, 3]]


def H_of(X):
    X = canonical(X)
    return round(10.-.3*sum(len(C) for C in X)+.1*len(X), 6)


def row_of(hours=144):
    S = dict(hours=hours, overrides=dict(START_CLIMB=0., SWITCH_CLIMB=0., added=[]),
             days=[dict(tree=DAY_TREE, load={"line": [2, 3]}, certified=[True], found=[True], wrong=0,
                        targets=dict(lead_tree=[list(C) for C in L0]),
                        end_trace=dict(prev=dict(before=DAY_TREE, seconds=1.), new=dict(final=DAY_TREE,
                                                                                         H=H_of(DAY_TREE))))])
    return dict(feeder="main_edp_dev_A1_0_n4_s81", splits={"1": S})


@pytest.fixture
def dual_stubs(monkeypatch):
    calls = dict(case=[], certs=[], stages=[], full=[])
    model = SimpleNamespace(n=N, leaves=N+1, N=100, penalty="p2", eta=.25, beta=2., T=25)
    monkeypatch.setattr(node_probe2, "ST", mc.arm_settings(mc.limits("mid"))["VAL0"])
    for name, mod in (("day_replay", dr), ("probed_baselines", pb), ("wrong_cert_check", wcc)):
        monkeypatch.setitem(sys.modules, name, mod)     # leader_fixed imports them from sys.modules at call time
    monkeypatch.setattr(dr, "settings_of", lambda row, settings=(): None)

    def case(name, days=None, pf=None):
        calls["case"].append(days)
        return SimpleNamespace(n=N, hours=24*days, name=name)
    monkeypatch.setattr(pb, "case", case)
    monkeypatch.setattr(pb, "probed_data", lambda f, S: dict(P=0, Q=0, Y=0, V0sq=0, Ppcc=0, Qpcc=0))

    def first_tree(P, Q, Y, V0sq, Ppcc, Qpcc, st):
        solvelog.LOG.append(dict(step="first_tree", kind="tree", status=2, gap=0.))
        solvelog.LOG.append(dict(step="first_tree", kind="node", status=9, gap=1.25))
        return model, {"load": True}, [(0, 1), (2, 3), (0, 1, 2, 3)], list(N0), dict(status=2), None
    monkeypatch.setattr(identify, "first_tree", first_tree)
    monkeypatch.setattr(node_probe2, "score", lambda m, X: H_of(X))
    monkeypatch.setattr(node_probe2, "on_leaves", lambda X, m: [tuple(C) for C in X])
    monkeypatch.setattr(node_probe2, "polish", lambda m, X, n, margin: (list(X), []))

    def refine(m, tree, st):
        solvelog.LOG.append(dict(step="swap", kind="node", status=2, gap=0.))
        start = canonical(tree)
        if start == canonical(N0):
            X = list(N0)
            passes = []
        else:                       # the leader path: (2, 3) gains the load (every pass) or stays (conditional); pass 0's
            # Re-selection rejects (0, 1, 2, 3), laminar with its selected tree, crossing (2, 3, 4) of the final tree
            X = [(0, 1), (2, 3, 4)] if st.reselect_every else list(L0)
            passes = [dict(added=1, log=dict(trees={"price": [[0, 1], [2, 3]]},
                                             priced=dict(lines=[dict(line=[0, 1, 2, 3], charged_h=.6)],
                                                         rejected_new=[[0, 1, 2, 3]]))),
                      dict(added=1, log=dict(trees={"price": [[0, 1], [2, 3, 4]]}, priced=dict(lines=[],
                                                                                              rejected_new=[])))]
        X = canonical(X)
        return dict(tree=X, H=H_of(X), passes=passes, stop="stable", node={}, seconds=0., redundant=0, removed=0)
    monkeypatch.setattr(lf, "refine", refine)
    monkeypatch.setattr(lf, "meas", lambda name, tree: dict(kept=len(tree)))
    monkeypatch.setattr(lf, "deletions", lambda m, X, K3=None: dict(lines=len(X)))

    def certs(m, tree, f):
        calls["certs"].append(canonical(tree))
        calls["stages"].append(solvelog.STAGE[0])
        solvelog.LOG.append(dict(step=solvelog.STAGE[0], kind="node", status=9, gap=3.5))
        return dict(certified=[True]), dict(certified=1)
    monkeypatch.setattr(lf, "certs", certs)

    def full_check(m, tree, f):
        calls["full"].append(canonical(tree))
        calls["stages"].append(solvelog.STAGE[0])
        solvelog.LOG.append(dict(step=solvelog.STAGE[0], kind="node", status=2, gap=0.))
        return dict(false_cabinets=1, full_wrong=0, full=[])
    monkeypatch.setattr(lf, "full_check", full_check)
    return calls


def strip(x):
    """The record without its timings (perf_counter)."""
    if isinstance(x, dict):
        return {k: strip(v) for k, v in x.items() if k not in ("seconds",)}
    if isinstance(x, list):
        return [strip(v) for v in x]
    return x


P0_KEYS = {"p0", "cert_source", "solve_log", "node_h", "audit"}


def test_job_dual_switches_off_is_the_record_as_before(dual_stubs, tmp_path):
    rec = lf.job_dual(row_of(), True)
    assert not P0_KEYS & set(rec)
    assert set(rec["outcomes"]) == {"A", "C"}                          # B, D: the day's meter groupings, reused
    assert dual_stubs["case"] == [6] and dual_stubs["full"] == []        # no full check of a reused tree when off
    assert rec["why"]["D"]["path"] == "L" and rec["why"]["B"]["path"] == "L" and rec["why"]["A"]["path"] == "N"
    # the same record as c37c1b0's job_dual (git): the switches off leave job_dual's output bit for bit
    try:
        src = subprocess.run(["git", "show", "c37c1b0:topology_study/experiments/node_miqp/diagnostics/leader_fixed.py"],
                             cwd=DIAG, capture_output=True, timeout=60, check=True).stdout
    except (OSError, subprocess.SubprocessError):
        pytest.skip("no git history here")
    path, saved = tmp_path/"lf_c37c1b0.py", list(sys.path)
    try:
        path.write_bytes(src)
        old = load("lf_c37c1b0", path)
    finally:
        sys.path[:] = saved
    for name in ("refine", "meas", "deletions", "certs"):
        setattr(old, name, getattr(lf, name))
    rec_old = old.job_dual(row_of(), True)
    assert strip(rec_old) == strip(rec)
    rec_d = lf.job_dual(row_of(), True, arms=("D",), loop_arm="WG")
    assert strip(old.job_dual(row_of(), True, arms=("D",), loop_arm="WG")) == strip(rec_d)
    assert rec_d["loop_rule"]["select_price"] == "gen"


def test_job_dual_takes_a_tree_without_lines(dual_stubs):
    """The day's new tree without any line (first seen on F397SM_1, screened real feeders): the check of its meters holds, DUAL goes on."""
    row = row_of()
    row["splits"]["1"]["days"][0]["end_trace"]["new"] = dict(final=[], H=H_of([]))
    rec = lf.job_dual(row, True, arms=("D",), loop_arm="WG")
    assert rec["err_new"] == 0. and rec["ok_a"] and rec["why"]["D"]["path"] == "L"


def test_certs_is_as_before_and_full_check_is_its_full_part(monkeypatch, tmp_path):
    """certs (the record's outcome and full check) after full_check was split out: c37c1b0's output, field for field
    and in order; full_check is its full-check part (what a reused tree gets under --whole-tree)."""
    try:
        src = subprocess.run(["git", "show", "c37c1b0:topology_study/experiments/node_miqp/diagnostics/leader_fixed.py"],
                             cwd=DIAG, capture_output=True, timeout=60, check=True).stdout
    except (OSError, subprocess.SubprocessError):
        pytest.skip("no git history here")
    path, saved = tmp_path/"lf_c37c1b0_certs.py", list(sys.path)
    try:
        path.write_bytes(src)
        old = load("lf_c37c1b0_certs", path)
    finally:
        sys.path[:] = saved
    seen = []
    monkeypatch.setattr(node_probe2, "outcome", lambda m, tree, f, s: dict(certified=[True, False], found=[True, True],
                                                                           wrong=1, tree=list(tree)))
    monkeypatch.setattr(wcc, "false_cabinets", lambda f, tree: (list(tree), {(0, 1): (0, 1), (2, 3): (2, 3, 4)}))

    def certify_all(m, lines, false, n, seconds):
        seen.append((tuple(false), n, seconds))
        return [dict(line=list(g), decided=g == (0, 1), node="decided") for g in false]
    monkeypatch.setattr(wcc, "certify_all", certify_all)
    f = SimpleNamespace(n=4)
    tree = [(0, 1), (2, 3, 4)]
    new, was = lf.certs(None, tree, f), old.certs(None, tree, f)
    assert new == was and list(new[1]) == list(was[1])                    # the same fields in the same order
    assert lf.full_check(None, tree, f) == dict(false_cabinets=2, full_wrong=1, full=[dict(line=[0, 1], decided=True,
                                                                                           node="decided")])
    assert seen[0] == seen[1] == seen[2] and seen[0][2] == node_probe2.SECONDS


def test_job_dual_whole_tree_recertifies_a_moved_load(dual_stubs):
    off = lf.job_dual(row_of(), True)
    rec = lf.job_dual(row_of(), True, whole_tree=True)
    assert rec["p0"] == dict(whole_tree=True, audit=False)
    full = dict(false_cabinets=1, full_wrong=0, full=[])               # the reused tree's full check (D4), made here
    assert rec["cert_source"] == {"A": dict(logged=False, reason="meter groupings differ"),
                                  "B": dict(logged=True, reason="whole tree", full=full),
                                  "C": dict(logged=False, reason="meter groupings differ"),
                                  "D": dict(logged=False, reason="unmetered-load leaf differs")}
    assert set(rec["outcomes"]) == {"A", "C", "D"}
    assert canonical([(0, 1), (2, 3, 4)]) in dual_stubs["certs"]
    assert dual_stubs["full"] == [canonical(L0)]                         # B's tree (the day's), checked once
    same = {k: v for k, v in rec.items() if k not in P0_KEYS | {"outcomes"}}
    assert strip(same) == strip({k: v for k, v in off.items() if k != "outcomes"})   # trees and choices unchanged
    assert {k: rec["outcomes"][k] for k in off["outcomes"]} == off["outcomes"]


def test_job_dual_audit_logs_only(dual_stubs):
    off = lf.job_dual(row_of(), True, whole_tree=True)
    rec = lf.job_dual(row_of(), True, whole_tree=True, audit=True)
    assert rec["p0"] == dict(whole_tree=True, audit=True)
    assert strip({k: v for k, v in rec.items() if k not in P0_KEYS}) == \
        strip({k: v for k, v in off.items() if k not in P0_KEYS})
    assert rec["cert_source"] == off["cert_source"]
    assert set(rec["solve_log"]) == {"first", "N:cond", "L:cond", "N:every", "L:every", "certificate"}
    assert rec["node_h"]["first"] == dict(proved=0, stopped=1, stopped_gaps_h=[1.25])
    assert rec["node_h"]["certificate"] == dict(proved=1, stopped=2, stopped_gaps_h=[3.5]*2)  # A (= C), B's full
    assert dual_stubs["stages"][-3:] == ["certificate"]*3               # check, D: the stage labels them (audit only)
    assert set(dual_stubs["stages"][:3]) == {"other"}                   # (the run without --audit: no stage label)
    a = rec["audit"]
    assert a["rule"] == dict(node_gamma=.5, node_price_from=3, K=9)
    (e,) = a["entering"]                                                # (2, 3): in T_L^0, not in T_N^0
    assert e["at_N0"]["line"] == [2, 3] and e["at_N0"]["laminar"] and e["at_N0"]["c"] == 4
    assert e["at_N0"]["price_h"] == pytest.approx(.5*np.log(2**4-4-2), abs=1e-4)
    assert e["at_N0"]["gain_h"] == pytest.approx(H_of(N0)-H_of(L0), abs=1e-4)
    assert e["paths"] == {"N:cond": False, "N:every": False, "L:cond": True, "L:every": False}
    assert e["arms"] == {"A": False, "B": True, "C": False, "D": False}
    assert [(x["line"], x["origin"]) for x in a["dual_not_N"]["D"]] == [([2, 3, 4], "generation")]   # the price stage
    assert [(x["line"], x["origin"]) for x in a["dual_not_N"]["B"]] == [([2, 3], "start")]    # T_L^0's own
    assert a["dual_not_N"]["A"] == [] and a["dual_not_N"]["C"] == []
    assert a["dual_not_N"]["D"][0]["c"] == 4 and a["dual_not_N"]["D"][0]["laminar"]
    (rj,) = a["rejected"]["L:every"]                                    # rejected in pass 0, at its selected tree
    assert rj["line"] == [0, 1, 2, 3] and rj["charged_h"] == .6 and rj["passes"] == [0]
    sel = rj["at_selected"]                                             # pass 0's selection: (0, 1), (2, 3); c = 3
    assert sel["laminar"] and sel["c"] == 3 and not sel["in_tree"]
    assert sel["price_h"] == pytest.approx(.5*np.log(2**3-3-2), abs=1e-4)
    assert sel["gain_h"] == pytest.approx(H_of(L0)-H_of([*L0, (0, 1, 2, 3)]), abs=1e-4)
    assert sel["admit"] is (sel["gain_h"] > sel["price_h"])
    assert rj["at_final"]["laminar"] is False and rj["at_final"]["crosses"] == [[2, 3, 4]]   # the final tree: crossed
    assert rj["arms"] == {"A": False, "B": False, "C": False, "D": False}
    assert a["rejected"]["L:cond"][0]["at_final"]["laminar"]            # the conditional path ends at (0, 1), (2, 3)
    assert set(a["priced"]) == {"B", "D"} and a["priced"]["D"]["plain"] == "L"
    assert a["priced"]["D"]["choice"] in ("N", "L")
    assert solvelog.STAGE[0] == "other"


def test_job_dual_passive_days_from_the_rung(dual_stubs):
    for hours, days in ((120, 5), (96, 4), (72, 3)):
        lf.job_dual(row_of(hours), False, arms=("D",))
        assert dual_stubs["case"][-1] == days


def test_job_dual_cli_flags_need_dual(tmp_path):
    for flags in (["--whole-tree", "--certs"], ["--audit"], ["--dual", "--whole-tree"]):   # --whole-tree: --certs too
        with pytest.raises(AssertionError):
            lf.main([str(tmp_path/"o.json"), str(tmp_path/"rows.jsonl"), *flags])


# ------------------------------------------------------------------ 4 + 1 and 3 + 1 (alg2_spec item 7)
class Sim:
    def __init__(self, hours, n=3):
        rng = np.random.default_rng(1)
        self.P, self.Q = rng.normal(size=(hours, n)), rng.normal(size=(hours, n))

    def hours(self, a, b):
        return dict(P=self.P[a:b], Q=self.Q[a:b])


@pytest.mark.parametrize("X", [5, 4, 3])
def test_day_replay_starts_and_days_at_x_plus_1(monkeypatch, X):
    from ptid.method import model as model_module
    from ptid.runs import households, probe_cert as P
    seen = {}
    monkeypatch.setattr(model_module, "ETA_HOURS", 24*X)
    monkeypatch.setattr(model_module, "PENALTY", "p2")
    monkeypatch.setattr(dr, "settings_of", lambda row, settings=(): None)
    monkeypatch.setattr(dr, "case", lambda row, hours, pf=None: SimpleNamespace(hours=hours, pf=(), name=row["feeder"]))
    monkeypatch.setattr(dr, "Simulator", lambda f: Sim(f.hours))
    monkeypatch.setattr(P, "run_switches", lambda: {})

    def probing_day(f, sim, data, tree, start, seconds, attached=()):
        seen["day"] = (start, len(data["P"]))
        return None, None, dict(hourly=[])
    monkeypatch.setattr(P, "probing_day", probing_day)
    assert dr.hours_of(dict(splits={"1": dict(hours=24*(X+1))}), 1, 9) == 24*(X+1)
    assert dr.hours_of(dict(splits={"1": {}}), 1, X+1) == 24*(X+1)
    row = dict(feeder="main_edp_dev_A1_0_n3_s81", budget={}, splits={"1": dict(start=dict(tree=[], undecided=[]))})
    out = dr.job(row, 1, 24*(X+1))
    assert seen["day"] == (24*X, 24*X)
    assert out["splits"]["1"]["penalty"]["eta_hours"] == 24*X
    # the start (start_job): its refit on the first 24 X hours
    monkeypatch.setattr(node_probe2, "refit", lambda data, seconds, undecided=None, search=None:
                        seen.__setitem__("refit", len(data["P"])) or ([], SimpleNamespace(), [], None))
    monkeypatch.setattr(P, "outcome", lambda model, tree, f, seconds: dict(tree=[]))
    monkeypatch.setattr(dr, "model_of", lambda data, load=None: (SimpleNamespace(n=3, leaves=3), False))
    monkeypatch.setattr(households, "world", lambda f, sim, first: seen.__setitem__("world", first) or
                        SimpleNamespace(rating=lambda: (np.zeros(3), np.zeros(3))))
    monkeypatch.setattr(P, "ask", lambda *a, **k: {"T": None})
    out = dr.start_job(row, 1, 24*(X+1))
    assert seen["refit"] == 24*X and seen["world"] == 24*X and out["splits"]["1"]["start"]["hours"] == 24*X
    assert out["splits"]["1"]["start"]["penalty"] == dict(kind="p2", eta_hours=24*X,
                                                          eta=out["splits"]["1"]["start"]["penalty"]["eta"])


@dataclass
class Case:
    hours: int
    pf: tuple = ()
    n: int = 3
    name: str = "main_edp_dev_A1_0_n3_s81"
    extra: list = field(default_factory=list)

    def root_lines(self):
        return []


@pytest.mark.parametrize("X", [5, 4, 3])
def test_rebuilt_days_start_at_24x(monkeypatch, X):
    from ptid.runs import probe_cert as P
    firsts = []
    monkeypatch.setattr(P, "battery_days", lambda f, k, kind=None: None)

    def rebuild_day(f, sim, data, first, hourly, kind):
        firsts.append((first, len(data["P"])))
        return dict(P=np.vstack([data["P"], sim.P[first:first+24]]), Q=np.vstack([data["Q"], sim.Q[first:first+24]]))
    monkeypatch.setattr(P, "rebuild_day", rebuild_day)
    monkeypatch.setattr(node_study, "Simulator", lambda f: Sim(f.hours))
    S = dict(hours=24*(X+1), start=dict(tree=[], certified=[]), days=[dict(tree=[], certified=[], hourly=[])])
    # probed_baselines.probed_data (DUAL's and the baselines' data)
    data = pb.probed_data(Case(24*(X+1)), S)
    assert firsts[-1] == (24*X, 24*X) and len(data["P"]) == 24*(X+1)
    # wrong_cert_check.rung_job (the certificate audit of probing rows)
    monkeypatch.setattr(wcc, "feeder", lambda r, days: Case(24*days))
    monkeypatch.setattr(wcc, "false_cabinets", lambda f, tree: ([], []))
    name, n, res = wcc.rung_job(dict(feeder="main_edp_dev_A1_0_n3_s81", splits={"1": S}), 9, False)
    assert firsts[-1] == (24*X, 24*X) and [x[0] for x in res] == ["1: start", "1: day 1"]


@pytest.mark.parametrize("X", [5, 4, 3])
def test_eta_is_the_passive_history(monkeypatch, X):
    from ptid.method import model as model_module
    monkeypatch.setattr(model_module, "PENALTY", "p2")
    monkeypatch.setattr(model_module, "ETA_HOURS", 24*X)
    rng = np.random.default_rng(2)
    n, T = 3, 24*(X+1)
    P, Q = rng.normal(size=(T, n)), rng.normal(size=(T, n))
    Y, V0 = 1+.01*rng.normal(size=(T, n)), 1+.001*rng.normal(size=T)
    m = model_module.Model(P, Q, Y, V0)
    assert m.eta == pytest.approx(model_module.information_ratio(P[:24*X], Q[:24*X]), abs=1e-15)
    assert model_module.Model(P[:24*X], Q[:24*X], Y[:24*X], V0[:24*X]).eta == m.eta      # the start's eta, held
    with pytest.raises(ValueError):
        model_module.Model(P[:24*X-1], Q[:24*X-1], Y[:24*X-1], V0[:24*X-1])


def code_numbers(path):
    """The NUMBER tokens of a file's code (comments and strings dropped)."""
    toks = tokenize.generate_tokens(io.StringIO(path.read_text(encoding="utf-8")).readline)
    return [(t.start[0], t.string) for t in toks if t.type == tokenize.NUMBER]


def test_no_six_days_in_the_short_paths():
    for name in ("day_replay", "leader_fixed", "wrong_cert_check", "probed_baselines"):
        nums = code_numbers(DIAG/f"{name}.py")
        assert not [x for x in nums if x[1] in ("144", "120", "96", "72", "168")], name
        text = (DIAG/f"{name}.py").read_text(encoding="utf-8")
        for bad in ("24*6", "6*24", "24 * 6", "6 * 24", "days=6", "days = 6"):
            assert bad not in text, (name, bad)
