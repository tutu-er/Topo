"""Phase N's logging (2026-12-13; the user: "record the status, incumbent, bound and absolute gap of the initial tree
MIQP, subsequent tree re-selection MIQPs and node MIQPs separately. Separate certificate-only solves from
topology-search solves"): ptid/method/solvelog.py, the steps identify tags, the root swap's and prune's records, and the
run's case filter for the repeats. Logging only: no result changes. Run from topology_study:
    python -m pytest -q ptid/tests/test_solve_log.py"""
from dataclasses import replace
from types import SimpleNamespace

import gurobipy as gp
import pytest

from ptid.method import solvelog
from ptid.method.identify import identify
from ptid.method.model import env
from ptid.runs import main_cases as mc
from ptid.runs import node_ladder
from ptid.tests.test_node_study import small
from ptid.tests.test_start_arm import FAST


def tiny_miqp():
    """min (x - 0.3)^2 + 0.1 y with y binary, x <= y: optimum 0.09 at y = 0 (0.1 at y = 1, x = 0.3)."""
    m = gp.Model(env=env())
    m.setParam("Threads", 1)
    x, y = m.addVar(lb=0., ub=1.), m.addVar(vtype=gp.GRB.BINARY)
    m.addConstr(x <= y)
    m.setObjective((x-.3)*(x-.3)+.1*y)
    m.optimize()
    return m


def test_record_in_h_units_with_its_step():
    solvelog.LOG.clear()
    m = tiny_miqp()
    with solvelog.stage("generation", 2):
        solvelog.record("node", m, 5, 100.)
        with solvelog.stage("certificate"):
            solvelog.note("local", 9, 3, 1.5, stopped=1)
    solvelog.record("tree", m, 7, 100.)
    m.dispose()
    a, b, c = solvelog.LOG
    assert (a["step"], a["pass"], a["kind"], a["size"], a["status"]) == ("generation", 2, "node", 5, 2)
    assert a["incumbent"] == pytest.approx(9., abs=1e-3) and a["bound"] <= a["incumbent"]+1e-6
    assert a["gap"] == pytest.approx(a["incumbent"]-a["bound"], abs=1e-3) and a["gap"] >= -1e-6
    assert (b["step"], b["pass"], b["kind"], b["status"], b["stopped"]) == ("certificate", 2, "local", 9, 1)
    assert (c["step"], c["pass"]) == ("other", None)          # the stages are left as they were
    solvelog.LOG.clear()


def test_record_without_incumbent_and_the_cap(monkeypatch):
    solvelog.LOG.clear()
    m = gp.Model(env=env())
    x = m.addVar(lb=0., ub=1., vtype=gp.GRB.BINARY)
    m.addConstr(x >= 2.)
    m.optimize()                                               # infeasible: no incumbent, no bound
    solvelog.record("node", m, 2, 10.)
    m.dispose()
    e = solvelog.LOG[0]
    assert e["incumbent"] is None and e["gap"] is None and e["status"] == gp.GRB.INFEASIBLE
    monkeypatch.setattr(solvelog, "MAX", 1)
    solvelog.note("local", 2, 1, 0.)
    assert len(solvelog.LOG) == 1
    solvelog.LOG.clear()


def test_identify_tags_every_solve_with_its_step():
    """The revised Algorithm 1 on a small feeder with K = 3, so its wide nodes go to the node MIQP: the first tree's
    local searches and tree MIQP come first, generation's node MIQPs and the re-selection's tree MIQPs carry their
    pass, and nothing is logged outside a step."""
    f, data, model = small()
    st = replace(FAST, K=3, labels=False, select_loop=True, until_stable=True, rounds=3, first_votes=1)
    solvelog.LOG.clear()
    out = identify(data["P"], data["Q"], data["Y"], data["V0sq"], st=st)
    log = list(solvelog.LOG)
    solvelog.LOG.clear()
    steps = {e["step"] for e in log}
    assert steps <= {"first_tree", "generation", "reselect", "swap", "pair_swap"}
    first = [e for e in log if e["step"] == "first_tree"]
    assert first and first[0]["kind"] == "local" and any(e["kind"] == "tree" for e in first)
    assert all(e["pass"] is None for e in first)
    assert any(e["step"] == "generation" and e["kind"] == "node" for e in log)
    assert all(isinstance(e["pass"], int) for e in log if e["step"] != "first_tree")
    passes = [x for x in out["rounds"] if "trees" in x]
    assert all("start" in x["trees"] for x in passes)          # each pass's start tree, for the rows' trace
    if any(x["price"]["added"] for x in passes):
        assert any(e["step"] == "reselect" and e["kind"] == "tree" for e in log)
    assert solvelog.STAGE == ["other", None]


def test_root_swap_and_prune_records(monkeypatch):
    model = SimpleNamespace(leaves=12)
    info = {}
    assert node_ladder.final_tree(model, [], dict(line=(0, 1, 2), gain=1.), False, info=info) == []
    assert info["children"] == 12 and not info["added"] and info["need"] == pytest.approx(.5*__import__("math").log(4082))
    gain = {(0, 1): 5., (2, 3): -1.}
    monkeypatch.setattr("ptid.runs.node_study.score", lambda model, tree: 100.-sum(gain[tuple(C)] for C in tree))
    trace = []
    tree, removed = mc.prune(SimpleNamespace(leaves=6), [(0, 1), (2, 3)], trace=trace)
    assert removed == [(2, 3)] and tree == [(0, 1)]
    assert trace == [dict(line=[2, 3], rise=-1., price=0., children=trace[0]["children"])]


def test_only_names():
    cases = [SimpleNamespace(name=x) for x in ("a", "b", "c")]
    assert [f.name for f in mc.only_names(cases, None)] == ["a", "b", "c"]
    assert [f.name for f in mc.only_names(cases, frozenset({"c", "a"}))] == ["a", "c"]
    with pytest.raises(SystemExit):
        mc.only_names(cases, frozenset({"a", "z"}))


def test_solve_counts():
    """probe_cert.solve_counts (the 2026-12-22 review): MIQPs by step and kind; other kinds are left out."""
    from ptid.runs.probe_cert import solve_counts
    e = lambda step, kind, status, gap: dict(step=step, kind=kind, status=status, gap=gap)
    log = [e("other", "node", 2, 0.), e("other", "node", 9, 7.5), e("other", "node", 9, None),
           e("generation", "tree", 2, 0.), e("other", "local", 9, None), e("other", "bounds", 2, None)]
    assert solve_counts(log) == {"other/node": dict(proved=1, stopped=2, stopped_gaps_h=[7.5, None]),
                                 "generation/tree": dict(proved=1, stopped=0, stopped_gaps_h=[])}
    assert solve_counts([]) == {}
