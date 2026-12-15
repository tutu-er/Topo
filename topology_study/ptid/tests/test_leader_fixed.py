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
