"""The day-end rules of leader_fixed.py (phase P, 2026-12-15): which candidate each rule picks from the candidates' H."""
import importlib.util
from pathlib import Path

_PATH = Path(__file__).resolve().parents[2]/"experiments"/"node_miqp"/"diagnostics"/"leader_fixed.py"
_SPEC = importlib.util.spec_from_file_location("leader_fixed", _PATH)
lf = importlib.util.module_from_spec(_SPEC)
_SPEC.loader.exec_module(lf)
M = 4.6


def test_m1_1_s83_the_swap_below_m():
    """The case the user named: the swap's tree is the new tree, 0.323 below the leader."""
    H = dict(L0=3826.572, L=3826.572, N=3826.249, R=3826.249)
    assert lf.pick(H, M, True) == {"VAL": "L", "VAS": "R", "VAS-M": "L", "A": "L", "B": "N", "C": "L", "D": "N"}
    assert lf.breakpoints(H, M) == [0.323]


def test_new_tree_lower_than_the_swap():
    """M2p_0 s83: the new tree lies below the swapped leader, both less than m below the leader."""
    H = dict(L0=5365.614, L=5365.614, N=5361.592, R=5362.093)
    assert lf.pick(H, M, True) == {"VAL": "L", "VAS": "R", "VAS-M": "L", "A": "L", "B": "N", "C": "L", "D": "N"}
    assert lf.breakpoints(H, M) == [4.022]


def test_a_swap_beyond_m_and_a_tie():
    H = dict(L0=10., L=10., N=9., R=4.)
    assert lf.pick(H, M, True) == {"VAL": "L", "VAS": "R", "VAS-M": "R", "A": "L", "B": "N", "C": "R", "D": "R"}
    assert lf.breakpoints(H, M) == [1.]                # the family with T_R falls by 6 > m: no breakpoint
    H = dict(L0=7., L=7., N=7., R=7.)                  # a tie keeps the leader
    assert set(lf.pick(H, M, False).values()) == {"L", "R"} and lf.choose(H, ("L", "N"), 0.) == "L"


def test_a_switch_needs_more_than_the_margin():
    H = dict(L0=9.6, L=9.6, N=5., R=9.6)
    assert lf.choose(H, ("L", "N"), 4.6) == "L"        # a fall of exactly m keeps the leader, as refit's keep rule
    assert lf.choose(H, ("L", "N"), 4.59) == "N"
    assert lf.pick(H, M, False)["VAL"] == lf.pick(H, M, False)["A"] == "L"


# phase S (2026-12-17): the End Climb ablation's arms and the two implementation checks
def test_phase_s_arms_turn_only_the_climb_off():
    s = lf.r4_steps(4.6)
    assert s["SIMPLE"] == (4.6, None, lf.TOL) and s["B3"] == (4.6, 4.6, lf.TOL)
    assert s["R4WN"] == (0., None, lf.TOL) and s["R4W"] == (0., lf.TOL, lf.TOL)
    assert {k: s[k] for k in ("B", "B3", "R4A", "R4B", "R4C", "R4W")} == {
        "B": (4.6, 4.6, 4.6), "B3": (4.6, 4.6, lf.TOL), "R4A": (0., 4.6, lf.TOL), "R4B": (4.6, lf.TOL, lf.TOL),
        "R4C": (0., lf.TOL, lf.TOL), "R4W": (0., lf.TOL, lf.TOL)}       # the recorded arms unchanged


def test_a_removal_beyond_the_window_that_its_refund_pays():
    rem = {(1, 2): (105.0, -5.2),      # gap 5.0 >= 4.6, refund 5.2: priced gain 0.2, left out
           (3, 4): (104.0, -6.0),      # gap 4.0 < 4.6: inside the window, a rival already
           (5, 6): (106.0, -5.0),      # gap 6.0, refund 5.0: no gain
           (7, 8): (104.6, -4.6005)}   # gap 4.6 (= the window), priced gain 5e-4 < the step 1e-3
    assert lf.excluded_removals(100., rem, 4.6, 1e-3) == [((1, 2), 5.0, 5.2, 0.2)]


def test_the_iteration_limit_with_a_move_in_the_last_pass():
    moved = [dict(moved=True)]*10
    assert lf.limit_hit(moved, 10)
    assert not lf.limit_hit([*moved[:9], dict(moved=False)], 10)
    assert not lf.limit_hit(moved[:3], 10) and not lf.limit_hit([], 10)


# ---- phase S (2026-12-17): the 2 x 2 dual initialisation
def test_the_dual_arms_are_the_registered_2x2():
    assert lf.DUAL_ARMS == ("A", "B", "C", "D")
    assert lf.DUAL_FORM == {"A": (False, False), "B": (False, True), "C": (True, False), "D": (True, True)}


def test_single_line_deletions_plain_and_priced(monkeypatch):
    from types import SimpleNamespace
    from ptid.runs import node_probe2
    w = SimpleNamespace(leaves=14, n=14)
    k = lambda X: tuple(sorted(map(tuple, X)))
    H = {((0, 1), (2, 3)): 10., ((2, 3),): 9., ((0, 1),): 12.}             # removing (0, 1) lowers H by 1
    monkeypatch.setattr(node_probe2, "score", lambda model, X: H[k(X)])
    out = lf.deletions(w, [(0, 1), (2, 3)])
    assert out["lines"] == 2 and out["plain"] == 1 and out["best_plain"] == -1.
    assert out["profitable"][0][0] == [0, 1]
