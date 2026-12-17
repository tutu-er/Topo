"""Each option value sets exactly its Settings fields (DESIGN.md section 10, test_settings_map.py): the diff of asdict
against BASE (VLPE's Settings). VLPE to VAL0 needs only reselect "conditional" and polish "after"."""
from __future__ import annotations

from dataclasses import asdict, replace

import pytest

from opt import core, options
from opt.options import PRESETS

VLPE = replace(PRESETS["D"])            # wide, every, loop: Settings(**BASE) exactly


def diff(a, b):
    a, b = asdict(a), asdict(b)
    return {k for k in a if a[k] != b[k] or type(a[k]) is not type(b[k])}


def test_base_is_vlpe_and_d():
    base = core.Settings(**options.BASE)
    assert asdict(options.settings(VLPE)) == asdict(base) and diff(options.settings(VLPE), base) == set()
    assert diff(base, core.Settings()) == set(options.BASE)       # BASE holds only non-default fields
    assert base.K == options.K == 9 and base.node_threads == 1


@pytest.mark.parametrize("field,value,fields", [
    ("node_price", "general", {"node_price_from"}),
    ("node_price", "none", {"node_gamma"}),
    ("reselect", "conditional", {"reselect_every"}),
    ("polish", "after", {"loop_polish", "end_polish"}),
    ("day_end", "single", set()), ("day_end", "val0", set()),
    ("climb", "D3", set()), ("climb", "D1", set()),
    ("penalty", "p2", set()), ("penalty", "bic", set()),
])
def test_each_value_sets_exactly_its_fields(field, value, fields):
    o = replace(VLPE, **{field: value})
    assert diff(options.settings(o), options.settings(VLPE)) == fields
    assert diff(options.first_settings(o), options.first_settings(VLPE)) == fields-{"reselect_every"}


def test_values():
    g, n = options.settings(replace(VLPE, node_price="general")), options.settings(replace(VLPE, node_price="none"))
    assert (g.node_gamma, g.node_price_from, g.K) == (.5, 3, 9) and (n.node_gamma, n.node_price_from, n.K) == (0., 0, 9)
    a = options.settings(replace(VLPE, polish="after"))
    assert (a.loop_polish, a.end_polish) == (False, True) and not options.settings(replace(VLPE, reselect="conditional"
                                                                                           )).reselect_every


def test_vlpe_to_val0():
    v = replace(VLPE, reselect="conditional", polish="after")
    assert asdict(options.settings(v)) == asdict(options.settings(PRESETS["VAL0"]))
    assert diff(options.settings(PRESETS["VAL0"]), options.settings(VLPE)) == {"reselect_every", "loop_polish",
                                                                               "end_polish"}


def test_first_settings_only_turn_reselect_off():
    for o in PRESETS.values():
        st, first = options.settings(o), options.first_settings(o)
        assert not first.reselect_every and asdict(first) == asdict(replace(st, reselect_every=False))


def test_dev_values_apply_after_the_options():
    o = replace(PRESETS["OPT"], settings=(("node_seconds", 30), ("rounds", 3)))
    st = options.settings(o)
    assert (st.node_seconds, st.rounds, st.node_price_from) == (30., 3, 3)
    assert diff(st, options.settings(PRESETS["OPT"])) == {"node_seconds", "rounds"}


def test_climbs_and_price():
    assert [options.climbs(replace(VLPE, climb=c)) for c in ("D3", "D1", "D0")] == [(False, False), (True, False),
                                                                                   (True, True)]
    assert options.price(PRESETS["OPT"], 120) == ("p2", 120) and options.price(PRESETS["OPT"], None) == ("p2", None)
    assert options.price(PRESETS["D"], 120) == ("orig", None)
    assert options.price(replace(PRESETS["OPT"], penalty="bic"), 48) == ("bic", None)
