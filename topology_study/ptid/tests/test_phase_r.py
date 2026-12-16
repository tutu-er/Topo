"""Phase R (2026-12-16, the user): three development variants of VAL0, each apart, VAL0 unchanged.
R1: the polish inside Algorithm 1's loop (after the swaps, before the stability check) and none after it (arm VLP).
R2: the day's end polishes the previous leader at 1e-3, the new tree's tolerance (leader_fixed's T_L3 and rule B3).
R3: m's roles apart: probe_cert.SWITCH_MARGIN (with LEAD_MARGIN: leader switching) and probe_cert.M (question
closure); certification (node_probe2.certify) keeps node_study.M."""
import importlib.util
import math
from dataclasses import fields
from pathlib import Path

from ptid.method import identify
from ptid.method.identify import END_ONLY, Settings
from ptid.runs import main_cases as mc, node_probe2, node_study, probe_cert as P

ARMS = mc.arm_settings(mc.limits("mid"))


def diff(a, b):
    return {f.name for f in fields(a) if getattr(a, f.name) != getattr(b, f.name)}


def test_vlp_is_val0_with_the_polish_in_the_loop():
    assert diff(ARMS["VAL0"], ARMS["VLP"]) == {"loop_polish", "end_polish"}
    assert ARMS["VLP"].loop_polish is True and ARMS["VLP"].end_polish is False
    assert all(st.loop_polish is False and st.end_polish is True for name, st in ARMS.items() if name != "VLP")
    assert Settings().loop_polish is False and Settings().end_polish is True
    assert "end_polish" in END_ONLY and "loop_polish" not in END_ONLY      # the loop changes the search


def test_end_margin_skips_the_polish_only_without_end_polish(monkeypatch):
    assert node_probe2.end_margin(ARMS["VAL0"]) == 1e-3 and node_probe2.end_margin(ARMS["VLP"]) == math.inf
    model = type("M", (), {"n": 3, "leaves": 3})()
    monkeypatch.setattr(node_probe2, "meter_moves", lambda model, tree, n: {0: (-50., (1, 2), ((0, 1, 2),))})
    assert node_probe2.finish(model, [(0, 1)], 1., node_probe2.end_margin(ARMS["VLP"]), root_swap=False)[1] == []
    T, moves = node_probe2.finish(model, [(0, 1)], 1., node_probe2.end_margin(ARMS["VAL0"]), root_swap=False)
    assert len(moves) >= 1


def run_passes(monkeypatch, st):
    """identify.passes on a stub: line generation and the swaps leave the tree alone; the polish moves meter 2 into
    the line (0, 1) once, then nothing. Returns (the calls in order, the passes' records, the stop, the tree)."""
    calls, moved = [], []
    model = type("M", (), {"n": 4, "leaves": 4})()      # 4 leaves: (0, 1, 2) is a line, not the root
    monkeypatch.setattr(identify, "price", lambda model, tree, start, ext, seconds, st:
                        calls.append("price") or (tree, {"added": [], "re_solve": None}))
    monkeypatch.setattr(identify, "swaps", lambda model, tree, require, st:
                        calls.append("swap") or (tree, {"swaps": []}))

    def polish(model, tree, n, margin=1e-3):
        calls.append("polish")
        if moved:
            return list(tree), []
        moved.append(1)
        return [(0, 1, 2)], [dict(meter=2, dest=[0, 1], gain=7.)]
    monkeypatch.setattr(node_probe2, "polish", polish)
    monkeypatch.setattr(node_probe2, "score", lambda model, tree: 100. if list(tree) == [(0, 1)] else 93.)
    tree, pool, rounds, stop = identify.passes(model, [(0, 1)], [], st)
    return calls, rounds, stop, tree


def test_the_loop_polish_runs_after_the_swaps_and_before_the_stability_check(monkeypatch):
    st = ARMS["VLP"]
    calls, rounds, stop, tree = run_passes(monkeypatch, st)
    assert calls == ["price", "swap", "polish", "price", "swap", "polish"]  # the moved pass is not stable: one more
    assert rounds[0]["polish"] == 1 and rounds[0]["polish_gain"] == 7. and rounds[1]["polish"] == 0
    assert stop.startswith("stable") and [tuple(C) for C in tree] == [(0, 1, 2)]
    calls, rounds, stop, tree = run_passes(monkeypatch, ARMS["VAL0"])       # VAL0: no polish in the loop
    assert calls == ["price", "swap"] and "polish" not in rounds[0] and stop.startswith("stable")


def test_switching_and_closure_margins_default_to_m():
    assert P.SWITCH_MARGIN == P.M == node_study.M == 4.6 and P.LEAD_MARGIN == 4.6
    assert abs(P.PLACE_MARGIN-(4.6+math.log(50))) < 1e-9


def test_climb_switches_by_the_switching_margin_alone(monkeypatch):
    """climb's polish margin and its move to a better rival follow SWITCH_MARGIN; the rivals' window follows M."""
    seen = []
    monkeypatch.setattr(P, "polish", lambda model, tree, n, margin: seen.append(("polish", margin)) or (tree, []))

    def questions(model, tree, seconds, within, up=None):
        seen.append(("within", within))
        return {"T": tree, "R": ("r",) if tree != ("r",) else ("s",)}, {}
    monkeypatch.setattr(P, "questions", questions)
    monkeypatch.setattr(P, "score", lambda model, T: {("t",): 100., ("r",): 97., ("s",): 99.}[T])
    model = type("M", (), {"n": 3})()
    trees, _, H = P.climb(model, ("t",))
    assert trees["T"] == ("t",) and seen == [("polish", 4.6), ("within", 4.6)]     # 3 below: not a switch at m
    seen.clear()
    monkeypatch.setattr(P, "SWITCH_MARGIN", 2.302585)
    monkeypatch.setattr(P, "M", 6.907755)
    trees, _, H = P.climb(model, ("t",))
    assert trees["T"] == ("r",)                                             # 3 below: a switch at ln 10
    assert seen[:2] == [("polish", 2.302585), ("within", 6.907755)]


def test_rule_b3_weighs_the_leader_polished_at_the_new_trees_tolerance():
    spec = importlib.util.spec_from_file_location(
        "leader_fixed", Path(__file__).resolve().parents[2]/"experiments/node_miqp/diagnostics/leader_fixed.py")
    lf = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(lf)
    assert "B3" in lf.RULES
    H = {"L0": 100., "L": 100., "L3": 99., "N": 99.5, "R": 100.}
    pick = lf.pick(H, 4.6, False)
    assert pick["B"] == "N" and pick["B3"] == "L3"           # the leader's small moves now count
    H["N"] = 98.
    assert lf.pick(H, 4.6, False)["B3"] == "N"
    H["N"] = 99.
    assert lf.pick(H, 4.6, False)["B3"] == "L3"              # a tie keeps the leader


# ---------------------------------------------------------------- phase R's second part: R4 / R5a (leader_fixed --r4)
def _lf():
    spec = importlib.util.spec_from_file_location(
        "leader_fixed", Path(__file__).resolve().parents[2]/"experiments/node_miqp/diagnostics/leader_fixed.py")
    lf = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(lf)
    return lf


def test_r4_arms_are_the_registered_table():
    """EXPERIMENTS.md, phase R second part: (1) final leader check, (2) end climb, (3) the leader's polish."""
    s = _lf().r4_steps(4.6)
    assert s == {"B": (4.6, 4.6, 4.6), "B3": (4.6, 4.6, 1e-3), "R4A": (0., 4.6, 1e-3), "R4B": (4.6, 1e-3, 1e-3),
                 "R4C": (0., 1e-3, 1e-3)}
    assert _lf().R4_ARMS == ("B", "B3", "R4A", "R4B", "R4C")


def test_the_last_question_set_is_the_last_rebuild():
    lf = _lf()
    assert lf.last_build([{"hour": h, "asked": h in (3, 10)} for h in range(24)]) == 10
    assert lf.last_build([{"hour": h, "asked": False} for h in range(24)]) == 0


def test_the_final_check_at_zero_takes_any_rival_below_the_leader():
    lf = _lf()
    assert lf.below({"a": -.5, "b": 1., "c": -2.}) == {"a": -.5, "c": -2.} and lf.below(None) == {}
    H = {"T": 100., "a": 99.5, "c": 98.}
    assert lf.choose(H, list(H), 0., ref="T") == "c"            # (1) at 0: the lowest
    assert lf.choose(H, list(H), 4.6, ref="T") == "T"           # (1) at m: VAL0's leader stays
    assert lf.choose({"T": 100., "a": 100.}, ["T", "a"], 0., ref="T") == "T"     # a tie keeps the leader


def test_own_settings_restore_a_replays_overrides():
    S = {"overrides": {"LEAD_MARGIN": 2.302585, "SWITCH_MARGIN": 2.302585, "added": ["share20"]}}
    assert _lf().own_settings(S) == (("LEAD_MARGIN", 2.302585), ("SWITCH_MARGIN", 2.302585), ("+share20",))
    assert _lf().own_settings({}) == ()


def test_climb_at_sets_the_step_and_window_then_restores(monkeypatch):
    lf, seen = _lf(), []
    monkeypatch.setattr(P, "climb", lambda model, tree, seconds, up: seen.append(
        (P.SWITCH_MARGIN, P.M, round(P.PLACE_MARGIN, 6))) or ({"T": tree}, {}, {}))
    before = (P.SWITCH_MARGIN, P.M, P.PLACE_MARGIN)
    assert list(lf.climb_at(None, [(0, 1)], 1e-3, 1., None, 4.6)) == [(0, 1)]
    assert seen == [(1e-3, 4.6, round(4.6+math.log(50), 6))]
    assert (P.SWITCH_MARGIN, P.M, P.PLACE_MARGIN) == before


def test_a_steps_node_miqps_are_counted_proved_and_stopped():
    s = _lf().solves([(5, 1.0, 2, 0.0), (9, 30.0, 9, 0.12), (7, 2.0, 2, None)])
    assert s == dict(proved=2, stopped=1, stopped_gaps=[0.12])
