"""Phase R's R6 (place_criteria.py): the load's paths, the candidate sets' merging and the four criteria."""
import importlib.util
import math
from pathlib import Path

_PATH = Path(__file__).resolve().parents[2]/"experiments"/"node_miqp"/"diagnostics"/"place_criteria.py"
_SPEC = importlib.util.spec_from_file_location("place_criteria", _PATH)
pc = importlib.util.module_from_spec(_SPEC)
_SPEC.loader.exec_module(pc)

N = 4                                   # meters 0-3, the load is leaf 4
TREE = [(0, 1, 2, 4), (0, 1, 4)]        # the load under line (0, 1) and its parent (0, 1, 2)


def test_the_path_is_the_meter_groupings_that_hold_the_load():
    assert pc.path_of(TREE, N) == frozenset({(0, 1, 2), (0, 1)})
    assert pc.path_of([(0, 1, 2), (0, 1)], N) == frozenset()


def test_a_copy_has_its_lines_own_path_and_the_pcc_the_trunks():
    S = pc.s2(TREE, N)
    paths = {k: pc.path_of(T, N) for k, T in S.items()}
    assert paths["copy [0, 1]"] == paths["plain [0, 1]"] == pc.path_of(TREE, N)
    assert paths["plain pcc"] == paths["plain None"] == frozenset()
    P = pc.places({k: float(i) for i, k in enumerate(S)}, S, N)
    assert len(P) == 3                  # under (0, 1), under (0, 1, 2), at the root/PCC
    assert all(P[p][0] == min(float(list(S).index(k)) for k in P[p][1]) for p in P)    # the lowest H of each place


def test_s1_moves_the_load_alone():
    S = pc.s1(TREE, N, N+1)
    assert "tree" in S and all(pc.meter_tree_of(T, N) == pc.meter_tree_of(TREE, N) for T in S.values())
    assert {pc.path_of(T, N) for T in S.values()} == {frozenset({(0, 1, 2), (0, 1)}), frozenset({(0, 1, 2)}),
                                                      frozenset()}


def test_the_four_criteria():
    m = 4.6
    dec, st = pc.decide([5.5, 30.], m)                  # m + ln 2 = 5.29
    assert st["J"] == 2 and dec == {"i": True, "ii": False, "iii": True, "iv": True}
    dec, st = pc.decide([5.] * 3, m)
    assert abs(st["agg"]-(5.-math.log(3))) < 1e-3 and dec["iv"] is False and dec["iii"] is False
    dec, st = pc.decide([8.6] * 60, m)                  # m + ln 50 = 8.51, m + ln 60 = 8.69
    assert dec["ii"] and dec["i"] and not dec["iii"] and not dec["iv"]
    assert pc.decide([], m)[0] == {c: True for c in pc.CRITERIA}


def test_an_arms_lines_come_back_from_its_tree_and_path():
    arm = dict(tree=[[0, 1, 2], [0, 1]], source=dict(path=[[0, 1, 2], [3]]))
    assert sorted(pc.lines_of_arm(arm, N)) == sorted([(0, 1, 2, 4), (0, 1), (3, 4)])
    assert pc.lines_of_arm(dict(tree=[[0, 1]]), N) is None
