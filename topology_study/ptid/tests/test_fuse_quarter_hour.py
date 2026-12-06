"""The main fuse caps each home's consumption per quarter-hour, after the 4% noise (FLEX_MODEL.md section 6; until
2026-12-06 it capped the hourly kW before the noise, and a quarter-hour could exceed it)."""
from dataclasses import replace

import numpy as np

from ptid.runs import main_cases as mc
from ptid.runs.node_study import BASE_KW


def case():
    return replace(mc.make_main("A2s2", 81, 1, "dev"), hours=144)     # its homes reach the fuse (fuse_check.txt)


def test_no_quarter_hour_above_the_fuse():
    p = case().demand(0)[0]*BASE_KW
    assert p.max() <= mc.FUSE_KW+1e-12
    assert np.isclose(p.max(), mc.FUSE_KW)                              # the case does reach it


def test_the_cap_is_the_last_step(monkeypatch):
    f = case()
    capped = f.demand(0)[0]
    monkeypatch.setattr(mc.Case, "fuse_kw", lambda self: np.inf)
    free = f.demand(0)[0]
    assert np.array_equal(capped, np.minimum(free, mc.FUSE_KW/BASE_KW))
    assert (free > mc.FUSE_KW/BASE_KW).any()


def test_m_twin_nets_stay_within_the_contracted_import():
    f = replace(mc.make_main("M2s", 81, 1, "dev"), hours=144)
    net = f.loads(0)[0]*BASE_KW
    assert net.max() <= mc.FUSE_KW+1e-9
