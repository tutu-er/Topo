"""Case ids and the accuracy convention (DESIGN.md 5.3 and 5.4): the labels.grouping convention on a synthetic feeder
(no data, no solver)."""
from __future__ import annotations

import pytest

from checks import feeders
from opt import cases, core


@pytest.fixture
def f12():
    return feeders.build("F12", core)


def test_case_ids_round_trip():
    for text in ("M2p:81:0", "A1:91:1", "M2p:81:0:board:0.10:homes", "N0:82:1@test"):
        assert str(cases.parse(text)) == text
    c = cases.parse("M2p:81:0:board:0.10:homes")
    assert c.hidden == ("board", .1, "homes") and c.pool == "dev"
    assert len(cases.case_set()) == 16 and str(cases.case_set()[0]) == "A1:81:0"
    for bad in ("M2p:81", "M2p:81:0:board"):
        with pytest.raises(ValueError):
            cases.parse(bad)


def test_true_tree_is_exact(f12):
    true = [tuple(C) for C in core.truth(f12)[0]]
    a = cases.accuracy(f12, true, certified=true)
    assert list(a)[0] == "mast"                          # MAST first
    assert (a["mast"], a["right"], a["f1"], a["extra"], a["exact"], a["crossing"]) == (1., 1., 1., 0, 1, 0)
    assert a["behind"] is None and a["cabinets"] == 0 and a["convention"] == "grouping"


def test_grouping_convention(f12):
    n = f12.n
    true = [tuple(C) for C in core.truth(f12)[0]]
    i = 9                                                # meter 9 is in block 4, outside the shared segment
    with_load = [*true, tuple(range(n)), (i, n)]         # the load at the PCC and a kept {i, n} line
    assert cases.meters_only(with_load, n) == list(core.canonical(true))
    a = cases.accuracy(f12, with_load)
    assert (a["mast"], a["right"], a["f1"], a["extra"], a["exact"]) == (1., 1., 1., 0, 1)
    wrong = [C for C in true if len(C) != 6]+[(0, 1, 2, 3)]   # the shared segment's line replaced by a wrong one
    b = cases.accuracy(f12, wrong)
    assert b["extra"] == 1 and b["right"] < 1 and b["mast"] < 1 and b["crossing"] == 1   # crosses the true segment
    assert b["right_n"] == cases.right_paths(cases.meters_only(wrong, n), true, range(n))[0]
