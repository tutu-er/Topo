"""The production code's cases and participants against the study's, to the last bit: every layout A and M, and two of the real
feeders (EDP-M, where their data are present): the network, the readings, each hour's offers, and a day of deliveries."""
from dataclasses import replace

import numpy as np
import pytest

from ptid.prop.resources import cases, participants, simulator
from ptid.runs import households, main_cases, node_study


def same(a, b):
    return np.array_equal(np.asarray(a), np.asarray(b))


def offers(menu):
    return {int(i): [(float(a), float(c)) for a, c in v] for i, v in menu.items()}


def compare_day(f, case, hours=24):
    """The ordinary days' readings; then hour by hour the offers, the delivery of random offers, and what the meters read."""
    old, new = node_study.Simulator(f), simulator.Simulator(case)
    assert same(old.p, new.p) and same(old.q, new.q)
    a, b = old.hours(0, 120), new.hours(0, 120)
    assert set(a) == set(b) and all(same(a[k], b[k]) for k in a)
    was, now = households.world(f, old, 120), participants.participants(case, new, 120)
    assert same(was.rating()[0] > 0, now.sells) and same(was.tan, now.tan)
    rng = np.random.default_rng(5)
    for h in range(hours):
        m, k = was.menu(h), now.menu(h)
        assert offers(m) == offers(k), h
        u = None
        if h % 3 and k:
            u = np.zeros(case.n)
            for i in rng.choice(sorted(k), min(4, len(k)), replace=False):
                u[i] = k[int(i)][int(rng.integers(len(k[int(i)])))][0]
            assert was.committed(u, m) == now.committed(u)
        d, e = was.deliver(h, u), now.deliver(h, u)
        assert same(0 if d[0] is None else d[0], e[0]) and same(d[1], e[1]), h
        assert d[2]["settled"] == pytest.approx(e[2]["settled"], abs=1e-12)
        x, y = old.hours(120+h, 1, d[0], d[1]), new.hours(120+h, 1, e[0], e[1])
        assert all(same(x[c], y[c]) for c in x), h


@pytest.mark.parametrize("layout", cases.LAYOUTS)
@pytest.mark.parametrize("seed,draw", [(81, 0), (84, 1)])
def test_cases_a_and_m(layout, seed, draw):
    f, case = replace(main_cases.make_main(layout, seed, draw, "dev"), hours=144), cases.Case(layout, seed, draw, 144)
    assert (f.name, f.n, [tuple(r) for r in f.root_lines()]) == (case.name, case.n, case.cabinet_lines)
    assert list(f.truth()[0]) == list(case.true_lines)
    assert [(e["from_bus"], e["to_bus"], e["r_ohm"], e["x_ohm"]) for e in f.network()[0]["branches"]] == case.edges
    compare_day(f, case)


@pytest.mark.parametrize("layout", ["F34S3M", "F101S3M"])
def test_real_feeders(layout):
    feeder_case = pytest.importorskip("ptid.runs.feeder_case")
    try:
        f = replace(feeder_case.make_feeder(layout, 81, 0), hours=144)
    except FileNotFoundError:
        pytest.skip("the real feeders' data are not here")
    case = cases.case_of(f.name, 144)
    assert case.true_lines == cases.canonical(f.truth()[0]) and case.has_microgrids
    compare_day(f, case)


@pytest.mark.parametrize("seed", cases.RESERVED_SEEDS)
def test_reserved_seeds_are_refused(seed):
    with pytest.raises(ValueError, match="reserved"):
        cases.Case("A1", seed)


def test_only_the_screened_real_feeders():
    with pytest.raises(ValueError, match="no screened"):
        cases.case_of("main_edp_feeder_F48S3M_0_n50_s81", 144)
