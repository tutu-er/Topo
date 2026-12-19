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
    assert all(st.loop_polish is False and st.end_polish is True for name, st in ARMS.items() if name not in ("VLP", "VLPE", "W0", "W1", "W2", "WG", "WS", "WGB", "W0N", "WGT", "W0T", "W0NT", "WGBT"))   # VLPE: the P2 study's D at x + 0; W0-W2, WG, WS: its node-price arms; WGB, W0N: E2's ablations of WG and W0 (P0); WGT: WG with longer limits; W0T, W0NT, WGBT: PROP's ablations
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
    rec = {"B": (4.6, 4.6, 4.6), "B3": (4.6, 4.6, 1e-3), "R4A": (0., 4.6, 1e-3), "R4B": (4.6, 1e-3, 1e-3),
           "R4C": (0., 1e-3, 1e-3), "R4W": (0., 1e-3, 1e-3)}             # R4W: amended 2026-12-16
    assert {k: s[k] for k in rec} == rec                                   # phase S (2026-12-17) adds two arms
    assert set(s) == {*rec, "SIMPLE", "R4WN"} and s["SIMPLE"] == (4.6, None, 1e-3) and s["R4WN"] == (0., None, 1e-3)
    assert _lf().R4_ARMS == ("B", "B3", "R4A", "R4B", "R4C")
    assert _lf().R4_PRICE == {"R4W": .5} and _lf().K_WIDE == 9                # VAL0's node_gamma and K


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
    monkeypatch.setattr(lf, "climb_priced", lambda model, tree, seconds, up, gamma: seen.append(   # phase S: every
        (P.SWITCH_MARGIN, P.M, round(P.PLACE_MARGIN, 6))) or ({"T": tree}, []))     # climb goes through climb_priced
    before = (P.SWITCH_MARGIN, P.M, P.PLACE_MARGIN)
    assert list(lf.climb_at(None, [(0, 1)], 1e-3, 1., None, 4.6)) == [(0, 1)]
    assert seen == [(1e-3, 4.6, round(4.6+math.log(50), 6))]
    assert (P.SWITCH_MARGIN, P.M, P.PLACE_MARGIN) == before


def test_a_steps_node_miqps_are_counted_proved_and_stopped():
    s = _lf().solves([(5, 1.0, 2, 0.0), (9, 30.0, 9, 0.12), (7, 2.0, 2, None)])
    assert s == dict(proved=2, stopped=1, stopped_gaps=[0.12])


# ---- R4-W and R5a's common endings (EXPERIMENTS.md, phase R second part, amended 2026-12-16)
def _wide(leaves=14):
    from types import SimpleNamespace
    return SimpleNamespace(leaves=leaves, n=leaves)


def test_line_price_is_algorithm_1s_counted_as_prune_counts():
    lf = _lf()
    # (0, 1) alone: the root has 14 children without it (c > K = 9)
    assert abs(lf.line_price(_wide(), [(0, 1)], (0, 1), .5)-.5*math.log(2**14-14-2)) < 1e-12
    # with (2, 3) beside it: 13 (the line (2, 3) and the 12 other meters... without (0, 1): (2,3) + 0, 1, 4..13)
    assert abs(lf.line_price(_wide(), [(0, 1), (2, 3)], (0, 1), .5)-.5*math.log(2**13-13-2)) < 1e-12
    assert lf.line_price(_wide(6), [(0, 1)], (0, 1), .5) == 0.                 # 6 children: a narrow node, no price
    eleven = tuple(range(11))                                                   # (0, 1) inside a line of 11 meters:
    assert abs(lf.line_price(_wide(), [eleven, (0, 1)], (0, 1), .5)-.5*math.log(2**11-11-2)) < 1e-12   # 11 children
    assert lf.line_price(_wide(), [tuple(range(9)), (0, 1)], (0, 1), .5) == 0.   # inside a line of 9: 9 children, narrow


def test_edit_price_charges_added_lines_credits_removed_and_leaves_changes_free():
    lf, w = _lf(), _wide()
    T = [(0, 1), (2, 3)]
    add = lf.edit_price(w, T, [(0, 1), (2, 3), (4, 5)], .5)
    assert abs(add-.5*math.log(2**12-12-2)) < 1e-12                           # (4, 5): 2 lines + 10 meters at the root
    rm = lf.edit_price(w, T, [(0, 1)], .5)
    assert abs(rm+.5*math.log(2**13-13-2)) < 1e-12                            # (2, 3) removed: credited its price
    assert lf.edit_price(w, T, [(0, 1, 4), (2, 3)], .5) == 0.                 # a meter moved: as many lines, unpriced
    assert lf.edit_price(w, T, [(0, 1), (2, 3), (4, 5)], 0.) == 0.            # gamma 0: no price


def _fake_climb(monkeypatch, scores, rivals):
    """probe_cert's polish, questions and score faked: `rivals[tree]` = {name: rival}, `scores[tree]` = H."""
    k = lambda X: tuple(sorted(map(tuple, X)))
    monkeypatch.setattr(P, "polish", lambda model, tree, n, step: (tree, []))
    monkeypatch.setattr(P, "questions", lambda model, tree, seconds, within=0., up=None: (
        {"T": tree, **rivals.get(k(tree), {})}, {}))
    monkeypatch.setattr(P, "score", lambda model, X: scores[k(X)])
    monkeypatch.setattr(P, "SWITCH_MARGIN", 1e-3)
    monkeypatch.setattr(P, "STEADY", True)


def test_the_priced_climb_without_a_price_is_probe_certs_climb(monkeypatch):
    lf, w = _lf(), _wide()
    t0, t1, t2 = [(0, 1)], [(0, 1), (2, 3)], [(0, 1, 4), (2, 3)]
    _fake_climb(monkeypatch, {(( 0, 1),): 10., ((0, 1), (2, 3)): 7., ((0, 1, 4), (2, 3)): 6.5},
                {((0, 1),): {"new": t1}, ((0, 1), (2, 3)): {"move": t2}})
    plain, _, _ = P.climb(w, t0, 1., None)
    priced, log = lf.climb_priced(w, t0, 1., None, 0.)
    assert plain["T"] == priced["T"] == t2 and [x["best"] for x in log] == ["new", "move", "T"]


def test_the_price_keeps_a_cheap_wide_line_out_and_credits_a_removal(monkeypatch):
    lf, w = _lf(), _wide()
    price = .5*math.log(2**13-13-2)                                            # (2, 3) beside (0, 1) at the root
    t0, new, move = [(0, 1)], [(0, 1), (2, 3)], [(0, 1, 4)]
    _fake_climb(monkeypatch, {((0, 1),): 10., ((0, 1), (2, 3)): 7., ((0, 1, 4),): 9.5, (): 20.},
                {((0, 1),): {"new": new, "move": move}})
    trees, log = lf.climb_priced(w, t0, 1., None, .5)
    assert trees["T"] == move and log[0]["plain"] == "new" and log[0]["best"] == "move"     # 3 < its price 4.5
    assert abs(log[0]["plain_price"]-round(price, 3)) < 1e-9
    # a removal is credited: (2, 3) raises H by 2 when removed, less than its price, so the priced climb drops it
    _fake_climb(monkeypatch, {((0, 1), (2, 3)): 10., ((0, 1),): 12., ((2, 3),): 13., (): 20.},   # phase S: the
                {((0, 1), (2, 3)): {"L1 removed": [(0, 1)]}})                   # removals left out are scored too
    trees, log = lf.climb_priced(w, [(0, 1), (2, 3)], 1., None, .5)
    assert trees["T"] == [(0, 1)] and log[0]["best"] == "L1 removed"


def test_climb_at_with_a_price_uses_the_priced_climb_and_logs_it(monkeypatch):
    lf, seen = _lf(), []
    monkeypatch.setattr(lf, "climb_priced", lambda model, tree, seconds, up, gamma: (
        seen.append((gamma, P.SWITCH_MARGIN)) or ({"T": tree}, [dict(best="T")])))
    log = []
    assert list(lf.climb_at(None, [(0, 1)], 1e-3, 1., None, 4.6, gamma=.5, log=log)) == [(0, 1)]
    assert seen == [(.5, 1e-3)] and log == [dict(best="T")]


def test_the_check_at_m_on_an_s_arms_rows_and_check_d():
    lf = _lf()
    H = {"T": 10., "a": 4.}                                                   # a rival 6 below the logged leader
    assert lf.check_at(H, 4.6, 6.9, False, None) == "a"                       # S1000 kept T at 6.9; at m it switches
    assert lf.check_at({"T": 10., "a": 7.}, 4.6, 2.3, False, None) == "T"     # 3 below: no switch at m
    assert lf.check_at({"T": 10.}, 4.6, 6.9, True, 7.5) == "T"                # switched by 7.5 > 6.9: holds at m
    assert lf.check_at({"T": 10.}, 4.6, .001, True, None) == "T"              # switched by more than 2m: holds
    assert lf.check_at({"T": 10.}, 4.6, .001, True, 5.0) == "T"               # S0 switched by 5 > m: holds
    assert lf.check_at({"T": 10.}, 4.6, .001, True, 3.0) is None              # S0 switched by 3 <= m: (d) fails


# ---------------------------------------------------------------- phase S (2026-12-17): unconditional re-selection
def _price_stub(monkeypatch, removable=True):
    """price() on a stub: line generation finds nothing; the tree MIQP over the given lines drops (2, 3) when allowed;
    crit = the number of lines. Returns the pools the re-selection was asked to solve over."""
    from dataclasses import replace  # noqa: F401  (kept for the callers' replace)
    asked = []
    monkeypatch.setattr(identify, "best_addition", lambda *a, **k: (None, dict(certified=True)))

    def solve(model, pool, starts, seconds, st, require=(), extra=None):
        asked.append(sorted(set(pool)))
        return ([(0, 1)] if removable else list(starts[0])), dict(status=2)
    monkeypatch.setattr(identify, "solve", solve)

    class Fit:
        def __init__(self, model, family):
            pass

        def crit(self, lines):
            return float(len(list(lines)))
    monkeypatch.setattr(identify, "Fitter", Fit)
    return asked


def test_reselection_in_every_pass_runs_without_new_lines(monkeypatch):
    from dataclasses import replace
    model = type("M", (), {"n": 4, "leaves": 4})()
    tree0 = [(0, 1), (2, 3)]
    asked = _price_stub(monkeypatch)
    tree, info = identify.price(model, tree0, tree0, [], 1., ARMS["VLP"])         # conditional: nothing added, no
    assert asked == [] and tree == tree0 and info["reselect_removed"] == []      # re-selection
    tree, info = identify.price(model, tree0, tree0, [], 1., replace(ARMS["VLP"], reselect_every=True))
    assert asked == [[(0, 1), (2, 3)]]                  # over the pass's own lines alone
    assert tree == [(0, 1)] and info["reselect_removed"] == [[2, 3]] and info["certified"] is False
    assert Settings().reselect_every is False and "reselect_every" not in END_ONLY      # it changes the search


def test_reselection_keeps_the_tree_when_no_subset_is_lower(monkeypatch):
    from dataclasses import replace
    model = type("M", (), {"n": 4, "leaves": 4})()
    tree0 = [(0, 1), (2, 3)]
    _price_stub(monkeypatch, removable=False)
    tree, info = identify.price(model, tree0, tree0, [], 1., replace(ARMS["VLP"], reselect_every=True))
    assert tree == tree0 and info["reselect_removed"] == []



# ---------------------------------------------------------------- phase S (2026-12-17): the intraday Climb (D0, D1, D3)
def test_ask_builds_from_the_tree_itself_without_the_climb(monkeypatch):
    seen = []
    monkeypatch.setattr(P, "climb", lambda model, tree, seconds, up: seen.append("climb") or ({"T": ("c",)}, {}, {"T": 1.}))
    monkeypatch.setattr(P, "questions", lambda model, tree, seconds, within=0., up=None: seen.append(("questions", tree, within))
                        or ({"T": tree}, {}))
    monkeypatch.setattr(P, "polish", lambda *a, **k: seen.append("polish") or (a[1], []))
    monkeypatch.setattr(P, "score", lambda model, T: 1.)
    monkeypatch.setattr(P, "passive_rate", lambda model, trees, lead, ks, data, h: {})
    model = type("M", (), {"n": 3})()
    trees, _, _ = P.ask(model, ("t",), None, 0, 24, 1.)
    assert trees["T"] == ("c",) and seen == ["climb"]                                # D0: the climbed tree's questions
    seen.clear()
    trees, _, _ = P.ask(model, ("t",), None, 0, 24, 1., climb_it=False)
    assert trees["T"] == ("t",) and seen == [("questions", ("t",), P.M)]             # D1 / D3: no polish, no climb
    assert P.START_CLIMB is True and P.SWITCH_CLIMB is True                          # VAL0's day (D0)
