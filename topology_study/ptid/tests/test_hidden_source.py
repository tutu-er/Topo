"""E8 checks without a power flow: the twins, the source's place and true lines, its profile's share."""
from dataclasses import replace

import numpy as np

from ptid.runs.main_cases import HIDDEN_KINDS, HIDDEN_PLACES, hidden_instances, make_main


def test_twins():
    """Seven twins per evaluation with distinct names, the same customers, days, loads and cables."""
    twins = list(hidden_instances((81,), ("A1",), per_seed=1))
    assert len(twins) == 7 and len({f.name for f in twins}) == 7
    base = twins[0]
    p0 = base.loads()[0]
    lines0 = base.network()[0]["branches"]
    for f in twins[1:]:
        assert f.profiles == base.profiles and f.start == base.start
        assert np.array_equal(f.loads()[0], p0)
        assert f.network()[0]["branches"][:-1] == lines0              # one more cable: the source's, last
        assert f.network()[0]["branches"][-1]["to_bus"] == 900


def test_places():
    """The source's true lines: none on the LV board; the cabinet line behind the cabinet; at the end of a
    sub-lateral, the sub-lateral, its lateral and the cabinet line (smallest first)."""
    f = make_main("A1", 81)
    cab = f.root_lines()[0]
    lines = {p: replace(f, hidden=(p, .05, "homes")).source_lines() for p in HIDDEN_PLACES}
    assert lines["board"] == []
    assert lines["cabinet"] == [cab]
    end = lines["end"]
    assert end[-1] == cab and len(end) == 3 and set(end[0]) < set(end[1]) < set(cab)
    leaves = replace(f, hidden=("end", .05, "homes")).truth_leaves()
    assert sum(f.n in C for C in leaves) == 3


def test_shares():
    """Every kind carries the share of the metered mean power (the charger within its whole quarter-hours)."""
    f = make_main("A1", 81)
    metered = f.loads()[0].sum(1).mean()
    for kind in HIDDEN_KINDS:
        for share in (.05, .10):
            bus, p, q = replace(f, hidden=("cabinet", share, kind)).hidden_load()
            assert bus == 900 and len(p) == len(f.loads()[0]) and np.all(p >= 0)
            got = p.mean()/metered
            assert abs(got-share) < (.10 if kind == "charger" else .05)*share, (kind, got)


if __name__ == "__main__":
    test_twins()
    test_places()
    test_shares()
    print("ok")
