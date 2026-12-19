"""WGT (2026-12-19, the user: "Just use WG, but give solver more time"): main_cases arm WGT is WG with 3600 s per node
MIQP and for the first tree's MIQP, nothing else; leader_fixed --dual-limits WGT gives the DUAL's searches (the first
tree and every loop) those two limits and nothing else, recorded in rec["dual_limits"], and without it the DUAL record
is the base commit's (9bdb0ab, git) on the same stubs; preflight knows WGT as a start and x + 0 arm and checks the
DUAL's limits (rows --end --dual-limits). Stubs only: no case file, no Gurobi solve."""
import json
import subprocess
import sys
from concurrent.futures import Future
from dataclasses import fields

import pytest

from ptid.method import identify
from ptid.runs import main_cases as mc
from ptid.tests.test_p0_dual_short import dual_stubs, lf, load, row_of, strip     # noqa: F401 (dual_stubs: a fixture)
from ptid.tests.test_p0_preflight import A, M, day_row, edit, pf, start_row

BASE = "9bdb0ab"                    # exp/p1_20261218, the commit WGT's branch starts from
LIMITS = ("node_seconds", "first_seconds")
WGT_LIMITS = dict(node_seconds=3600., first_seconds=3600.)


def diff(a, b):
    return {f.name for f in fields(a) if getattr(a, f.name) != getattr(b, f.name)}


# ------------------------------------------------------------------ the arm
def test_wgt_is_wg_with_the_two_limits_alone():
    for lim in ("short", "mid", "full"):
        a = mc.arm_settings(mc.limits(lim))
        assert diff(a["WG"], a["WGT"]) == set(LIMITS), lim
        assert (a["WGT"].node_seconds, a["WGT"].first_seconds) == (3600., 3600.), lim
        assert (a["WG"].node_seconds, a["WG"].first_seconds) == (240., 900.), lim
    wgt = mc.arm_settings(mc.limits("mid"))["WGT"]
    # kept from WG under the runs' limits (mid): the Re-selection's tree MIQP limit, the flip test's, the certificate's
    # (main_cases.one: label_seconds), one thread per solve, the priced Re-selection
    assert (wgt.short_seconds, wgt.long_seconds, wgt.flip_seconds, wgt.cert_seconds, wgt.node_threads) == (60, 60, 30, 0., 1)
    assert wgt.select_price == "gen" and mc.certified_arm("WGT", wgt)
    assert mc.proposed_arm(("WGT",)) == "WGT" and "WGT" not in mc.BASELINES
    assert not set(LIMITS) & set(identify.END_ONLY)        # the limits are part of the search: never WG's shared search



def test_prop_ablations_are_e2_removals_with_prop_limits():
    """PROP = WGT (the user's name, 2026-12-19). Its ablations W0T, W0NT, WGBT are E2's W0, W0N, WGB with WGT's two
    limits: each differs from its E2 arm in the limits alone, and from PROP in E2's removal alone."""
    for lim in ("short", "mid", "full"):
        a = mc.arm_settings(mc.limits(lim))
        for k in ("W0", "W0N", "WGB"):
            assert diff(a[k], a[k+"T"]) == set(LIMITS), (lim, k)
            assert (a[k+"T"].node_seconds, a[k+"T"].first_seconds) == (3600., 3600.), (lim, k)
            assert diff(a["WGT"], a[k+"T"]) == diff(a["WG"], a[k]), (lim, k)     # E2's removal, nothing else
            assert mc.certified_arm(k+"T", a[k+"T"]) and k+"T" not in mc.BASELINES
    assert pf.check_registry(["WGT", "W0T", "W0NT", "WGBT"]) == []

def test_preflight_knows_wgt_as_a_start_and_x0_arm():
    assert pf.check_registry(["WG", "WGT"]) == []
    wg, wgt = pf.refit_of("WG"), pf.refit_of("WGT")
    assert {k: v for k, v in wgt.items() if v != wg[k]} == WGT_LIMITS
    s = start_row()
    s.update(refit_arm="WGT")
    s["splits"]["1"]["switches"]["refit"] = pf.refit_of("WGT")
    assert pf.check_rows([s], "start", 5, start_arm="WGT") == []
    assert any("not WGT's" in m for m in pf.check_rows([start_row()], "start", 5, start_arm="WGT"))   # WG's limits
    assert any("not 'WGT'" in m for m in pf.check_rows([start_row()], "start", 5, start_arm="WGT"))   # WG's arm


def test_preflight_checks_the_dual_limits():
    rows = [day_row(A), day_row(M)]
    rec = lambda: dict(penalty=dict(kind="p2", eta=.25), loop_arm="WG",
                       loop_rule=dict(node_gamma=.5, node_price_from=3, K=9, select_price="gen"),
                       p0=dict(whole_tree=True, audit=True), ok_a=True, err_new=0., why={"D": {}},
                       cert_source={"D": dict(logged=False, reason="unmetered-load leaf differs")},
                       outcomes={"D": [{}, {}]}, solve_log={}, node_h={}, audit={})
    lim = lambda: edit(rec(), ("dual_limits",), dict(arm="WGT", **WGT_LIMITS))
    assert pf.check_end({A: rec(), M: rec()}, rows, "WG") == []                         # as before: no limits
    assert pf.check_end({A: lim(), M: lim()}, rows, "WG", dual_limits="WGT") == []
    assert any("search limits" in m for m in pf.check_end({A: lim(), M: rec()}, rows, "WG"))
    assert any("search limits" in m for m in pf.check_end({A: lim(), M: rec()}, rows, "WG", dual_limits="WGT"))
    wg = edit(rec(), ("dual_limits",), dict(arm="WG", node_seconds=240., first_seconds=900.))
    assert any("search limits" in m for m in pf.check_end({A: lim(), M: wg}, rows, "WG", dual_limits="WGT"))
    assert any("unknown --dual-limits arm" in m for m in pf.check_end({A: lim(), M: lim()}, rows, "WG",
                                                                      dual_limits="WGX"))


# ------------------------------------------------------------------ DUAL (leader_fixed.job_dual) on stubs
@pytest.fixture
def seen(dual_stubs, monkeypatch):
    """test_p0_dual_short's stubs, with the settings each search is given recorded (first: identify.first_tree's;
    refine: each loop's)."""
    got = dict(first=[], refine=[])
    first, refine = identify.first_tree, lf.refine

    def first_tree(*args):
        got["first"].append(args[-1])
        return first(*args)

    def refine_seen(m, tree, st):
        got["refine"].append(st)
        return refine(m, tree, st)
    monkeypatch.setattr(identify, "first_tree", first_tree)
    monkeypatch.setattr(lf, "refine", refine_seen)
    return got


FLAGS = (dict(), dict(arms=("D",), loop_arm="WG"), dict(arms=("D",), loop_arm="WG", whole_tree=True, audit=True))


def test_dual_limits_change_the_two_limits_of_every_search_alone(seen):
    for kw in FLAGS:
        for k in seen:
            seen[k].clear()
        rec0 = lf.job_dual(row_of(), True, **kw)
        old = {k: list(v) for k, v in seen.items()}
        for k in seen:
            seen[k].clear()
        rec = lf.job_dual(row_of(), True, dual_limits="WGT", **kw)
        assert [len(v) for v in seen.values()] == [len(v) for v in old.values()] and old["first"] and old["refine"]
        for k in seen:
            for s0, s in zip(old[k], seen[k]):
                assert diff(s0, s) == set(LIMITS), (kw, k)
                assert (s.node_seconds, s.first_seconds) == (3600., 3600.)
                assert (s0.node_seconds, s0.first_seconds) == (240., 900.)     # the loop's own (VAL0's and WG's)
        assert rec["dual_limits"] == dict(arm="WGT", **WGT_LIMITS) and "dual_limits" not in rec0
        assert strip({k: v for k, v in rec.items() if k != "dual_limits"}) == strip(rec0), kw
        assert rec["loop_same_as_D"] == rec0["loop_same_as_D"]                  # D's loop compared at the same limits


def test_default_dual_is_the_base_commits(dual_stubs, tmp_path):
    """Without --dual-limits job_dual's record is 9bdb0ab's, bit for bit on the stubs, for every flag set P0 uses."""
    try:
        src = subprocess.run(["git", "show", f"{BASE}:topology_study/experiments/node_miqp/diagnostics/leader_fixed.py"],
                             cwd=lf.__file__.rsplit("leader_fixed.py", 1)[0], capture_output=True, timeout=60,
                             check=True).stdout
    except (OSError, subprocess.SubprocessError):
        pytest.skip("no git history here")
    path, saved = tmp_path/"lf_base.py", list(sys.path)
    try:
        path.write_bytes(src)
        old = load("lf_base", path)
    finally:
        sys.path[:] = saved
    for name in ("refine", "meas", "deletions", "certs", "full_check"):
        setattr(old, name, getattr(lf, name))
    for kw in FLAGS:
        assert strip(old.job_dual(row_of(), True, **kw)) == strip(lf.job_dual(row_of(), True, **kw)), kw


def test_the_dual_limits_flag(monkeypatch, tmp_path):
    with pytest.raises(AssertionError, match="--dual-limits is --dual's"):
        lf.main([str(tmp_path/"o.json"), str(tmp_path/"none.jsonl"), "--dual-limits", "WGT"])
    with pytest.raises(AssertionError, match="unknown arm 'WGX'"):
        lf.main([str(tmp_path/"o.json"), str(tmp_path/"none.jsonl"), "--dual", "--dual-limits", "WGX"])
    calls = []

    class Pool:                                     # the jobs in this process, in order
        def __init__(self, workers):
            pass

        def __enter__(self):
            return self

        def __exit__(self, *exc):
            return False

        def submit(self, fn, *args, **kw):
            fut = Future()
            fut.set_result(fn(*args, **kw))
            return fut

    def job_dual(row, with_certs, arms, loop_arm, whole_tree, audit, dual_limits=None):
        calls.append((arms, loop_arm, whole_tree, audit, dual_limits))
        return dict(feeder=row["feeder"], ok_a=True, err_new=0., same_search=True, start={}, why={}, seconds=0.)
    monkeypatch.setattr(lf, "ProcessPoolExecutor", Pool)
    monkeypatch.setattr(lf, "as_completed", lambda futs: futs)
    monkeypatch.setattr(lf, "job_dual", job_dual)
    rows = tmp_path/"x5.jsonl"
    rows.write_text(json.dumps(dict(feeder=A))+"\n", encoding="utf-8")
    base = [str(tmp_path/"e.json"), str(rows), "--dual", "--arms", "D", "--loop-arm", "WG", "--certs", "--whole-tree",
            "--audit"]
    lf.main(base)
    lf.main(base+["--dual-limits", "WGT"])
    assert calls == [(("D",), "WG", True, True, None), (("D",), "WG", True, True, "WGT")]


# ------------------------------------------------------------------ the pilot's readout (wgt_readout.py)
def test_readout_matches_each_stopped_solve_to_its_place():
    ro = load("wgt_readout")
    node = lambda step, size, status, seconds, gap=0., pass_=0: dict(step=step, kind="node", size=size, status=status,
                                                                    seconds=seconds, gap=gap, **{"pass": pass_})
    tree = dict(step="first_tree", kind="tree", size=40, status=2, seconds=3., gap=0., **{"pass": None})
    cert = dict(step="certificate", kind="node", size=5, status=9, seconds=60., gap=2., **{"pass": None})
    local = dict(step="first_tree", kind="local", size=3, status=9, seconds=2., **{"pass": None})
    old = [tree, local, node("generation", 12, 2, 5.), node("generation", 14, 9, 240., 38.5), cert,
           node("swap", 12, 9, 240., 1.5, 1)]
    new = [tree, local, node("generation", 12, 2, 5.), node("generation", 14, 2, 900.), cert,
           node("generation", 9, 2, 1., 0., 1), node("swap", 12, 9, 3600., .4, 1)]
    assert ro.topo(old) == [tree, old[2], old[3], old[5]]                  # local searches and certificates out
    assert ro.topo({"first": [tree], "N:every": [old[3]], "certificate": [cert]}) == [tree, old[3]]   # DUAL's groups
    s = ro.stopped(ro.topo(old))
    assert (s["n"], s["solves"], s["max_gap"], s["by_step"]) == (2, 4, 38.5, {"generation": 1, "swap": 1})
    got = ro.matched(ro.topo(old), ro.topo(new))
    assert [(x["step"], x["new_status"], x["new_seconds"], x["same_path"]) for x in got] == \
        [("generation", 2, 900., True), ("swap", 9, 3600., False)]          # the swap: a new solve came before it
    assert ro.matched(ro.topo(old), ro.topo(new[:3]))[0]["new_status"] is None    # no solve in its place
