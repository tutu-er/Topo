"""E2's ablations of P0 (EXPERIMENTS.md, "Decisions on the consolidated plan and phase P0", D5; the orchestrator's decision
3): WGB = WG without the wide-node MIQP and end_steps, certified as WG; W0N = W0 without the Re-selection. Each changes
only its own components, dependent end steps included, and every earlier arm's settings and certificate are as before
(the digests below were taken at c37c1b0, before WGB and W0N). The one() tests stub the solves: no Gurobi, no case file."""
import hashlib
import json
import math
from dataclasses import asdict, fields, replace
from types import SimpleNamespace

import pytest

from ptid.method import builders, identify, solvelog
from ptid.runs import main_cases as mc, node_probe2, node_study

ARMS = mc.arm_settings(mc.limits("mid"))
NEW = ("WGB", "W0N")
LATER = ("WGT", "W0T", "W0NT", "WGBT")   # arms registered after E2 (2026-12-19: WGT = WG with longer limits; W0T, W0NT, WGBT: PROP's ablations; test_wgt.py)
# c37c1b0: sha256 of json.dumps({arm: asdict(settings)}, sort_keys=True) over every arm, per limits; the arms the gate
# certified (main_cases.one's `name.startswith("D") or (revised and st.wide_node_miqp)`)
DIGEST = {"short": "80fd5e84d2a57ebda39ba032564fb8696c265561fea30aa0dc67c5b7bbc91e8a",
          "mid": "b4f7b9d21b1650540239e42a049364498515c4a51d1dc07242b4a8dcf10641b3",
          "full": "c8f7af754c2b5419646c84637371acb4771b148d74e9c7d09d1f62a060fb6f40"}
CERTIFIED = "3b07354a9ea055f52db696e0bb8e1a6a98cfe2168a3294008015b1ff5d039e07"


def diff(a, b):
    return {f.name for f in fields(a) if getattr(a, f.name) != getattr(b, f.name)}


def test_wgb_and_w0n_change_only_their_own_components():
    assert diff(ARMS["WG"], ARMS["WGB"]) == {"wide_node_miqp", "end_steps"}
    assert ARMS["WGB"].wide_node_miqp is False and ARMS["WGB"].end_steps is False
    assert diff(ARMS["W0"], ARMS["W0N"]) == {"select"} and ARMS["W0N"].select is False
    assert diff(ARMS["W0"], ARMS["WG"]) == {"node_gamma", "node_price_from", "select_price"}   # W0 vs WG: the price
    assert ARMS["WGB"].select_price == "gen" and ARMS["W0N"].select_price == ""
    # the WGB settings pass price_select's guard (it needs select_loop, select and node_refinement)
    st = ARMS["WGB"]
    assert st.select_loop and st.select and st.node_refinement
    # end_steps is read by main_cases.one alone; for WG's family it is inert (no root swap, polish at margin inf, no
    # prune, no decided step), so WGB ends as WG does
    wg = ARMS["WG"]
    assert not (wg.root_swap or wg.end_polish or wg.end_prune or wg.decided_step) and node_probe2.end_margin(wg) == math.inf


def test_every_earlier_arm_is_unchanged():
    for lim, want in DIGEST.items():
        a = mc.arm_settings(mc.limits(lim))
        blob = json.dumps({k: asdict(v) for k, v in sorted(a.items()) if k not in NEW+LATER}, sort_keys=True)
        assert hashlib.sha256(blob.encode()).hexdigest() == want, lim
        assert set(NEW) <= set(a)


def test_the_certificate_gate_is_unchanged_for_every_earlier_arm_and_certifies_wgb():
    old = lambda name, st: name.startswith("D") or (st.select_loop and st.wide_node_miqp)
    for lim in DIGEST:
        for name, st in mc.arm_settings(mc.limits(lim)).items():
            if name not in ("WGB", "WGBT"):         # WGBT: WGB with PROP's limits (2026-12-19), certified as WGB
                assert mc.certified_arm(name, st) == old(name, st), (lim, name)
    assert mc.certified_arm("WGB", ARMS["WGB"]) and not old("WGB", ARMS["WGB"])
    assert mc.certified_arm("WGBT", ARMS["WGBT"]) and not old("WGBT", ARMS["WGBT"])
    assert mc.certified_arm("W0N", ARMS["W0N"]) and mc.certified_arm("WG", ARMS["WG"])
    assert not mc.certified_arm("SB", ARMS["SB"])
    cert = sorted(k for k, st in ARMS.items() if k not in NEW+LATER and mc.certified_arm(k, st))
    assert hashlib.sha256(json.dumps(cert).encode()).hexdigest() == CERTIFIED
    # the gate reads the settings, not the name: a copy of WGB under another name (a repeated control, D23) is
    # certified as WGB; the same settings without the priced Re-selection (and without the wide-node MIQP) are not
    assert mc.certified_arm("WGB-r2", ARMS["WGB"]) and mc.certified_arm("XWG", ARMS["WG"])
    assert not mc.certified_arm("XWGB", replace(ARMS["WGB"], select_price=""))
    assert not mc.certified_arm("XWGB", replace(ARMS["WGB"], select_loop=False))
    assert not hasattr(mc, "CERT_ALSO")


# ------------------------------------------------------------------ one(): each arm's dependent steps (stubs)
TRUE = [(0, 1, 2)]


@pytest.fixture
def one_stubs(monkeypatch):
    seen = []
    model = SimpleNamespace(n=6, leaves=6, N=600, p_s=2, penalty="p2", eta=.1, beta=1.)
    f = SimpleNamespace(n=6, name="stub", truth=lambda: (TRUE, [], None), root_lines=lambda: [(0, 1, 2)])
    data = dict(P=0, Q=0, Y=0, V0sq=0, Ppcc=0, Qpcc=0)
    monkeypatch.setattr(node_study, "Simulator", lambda f: SimpleNamespace(history=lambda: data))
    monkeypatch.setattr(node_study, "model_of", lambda data, load=None: (model, False))
    monkeypatch.setattr(node_study, "score", lambda model, tree: 0.)
    monkeypatch.setattr(node_study, "grouping_f1", lambda tree, true: 1.)
    monkeypatch.setattr(node_study, "feeder_dict", lambda f: {"name": f.name})
    monkeypatch.setattr(node_study, "code_version", lambda: {"commit": "x", "dirty": False})
    monkeypatch.setattr(builders, "NAMES", ("b",))
    monkeypatch.setattr(builders, "builder_trees", lambda *a: [list(TRUE)])

    def ident(*a, st=None, **k):
        seen.append(("identify", st))
        first = dict(status=2, crit=1., bound=1., gap_closed=True, pool=1, seconds=1., tree=list(TRUE),
                     domain=dict(lines=list(TRUE)))
        return dict(gate={"load": False}, tree=tuple(TRUE), lines=tuple(TRUE), first=first, labels=[], rounds=[],
                    stop="stable", timing={})
    monkeypatch.setattr(identify, "identify", lambda P, Q, Y, V0sq, Ppcc, Qpcc, st, **k: ident(st=st))

    def finish(m, lines, seconds, margin=1e-3, gamma=None, root_swap=True):
        seen.append(("finish", margin, root_swap))
        node_probe2.LAST_FINISH.clear()
        return list(lines), []
    monkeypatch.setattr(node_probe2, "finish", finish)
    monkeypatch.setattr(node_probe2, "polish", lambda m, lines, n, margin=1e-3: seen.append(("polish", margin)) or
                        (list(lines), []))
    monkeypatch.setattr(mc, "prune", lambda m, lines, gamma=.5, trace=None: seen.append(("prune", gamma)) or
                        (list(lines), []))
    monkeypatch.setattr(node_probe2, "decided", lambda m, lines: seen.append(("decided",)) or (list(lines), []))
    monkeypatch.setattr(node_probe2, "certify", lambda m, lines, line, n, seconds: seen.append(("certify", seconds)) or
                        dict(node="decided", decided=True, node_gap=5., meter_gap=5.))
    return f, seen


@pytest.mark.parametrize("arm, steps, certified", [
    ("WG", [("finish", math.inf, False)], True),       # finish: no root swap, the polish at margin inf (no move)
    ("W0", [("finish", math.inf, False)], True),
    ("W0N", [("finish", math.inf, False)], True),
    ("WGB", [], True),                                  # end_steps off: no end step at all, WG's certificate
    ("SB", [("polish", 1e-3), ("prune", .5), ("decided",)], False),     # the fair basic, for contrast
])
def test_one_runs_each_arms_dependent_steps(one_stubs, arm, steps, certified):
    f, seen = one_stubs
    row = mc.one(f, "mid", arms=(arm,))
    st = ARMS[arm]
    assert [x for x in seen if x[0] == "identify"] == [("identify", st)]       # the arm's own search settings
    assert [x for x in seen if x[0] not in ("identify", "certify")] == steps, arm
    A = row["arms"][arm]
    assert ("certified" in A) is certified and A.get("certified", [True]) == [True]
    assert any(x[0] == "certify" for x in seen) is certified
    if certified:                                       # the certificate's limit is the arm's (WGB: WG's)
        assert {x[1] for x in seen if x[0] == "certify"} == {ARMS[arm].cert_seconds or 60.}
    assert A["trace"]["first"]["status"] == 2           # the first tree's MIQP status in the row (per arm)
    if arm == "WGB":
        assert set(A["trace"]) - {"pool", "true_lines", "true_in_pool", "roots_in_pool", "first", "passes"} == \
            {"before_end"}                              # no root swap, polish or prune entry
    if arm in ("WG", "W0", "W0N"):
        assert A["trace"]["root_swap"] == {} and A["trace"]["polish"] == []


def test_one_with_wg_and_wgb_in_one_row_does_not_share_a_search(one_stubs):
    f, seen = one_stubs
    row = mc.one(f, "mid", arms=("WG", "WGB", "W0", "W0N"))
    assert [x[1] for x in seen if x[0] == "identify"] == [ARMS[a] for a in ("W0", "WG", "WGB", "W0N")]   # registry order
    assert all(row["arms"][a]["search_shared"] is None for a in ("WG", "WGB", "W0", "W0N"))
    assert solvelog.STAGE[0] == "other"
