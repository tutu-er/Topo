"""Phase M (2026-12-11): the 2 x 2 ablation of the wide-node price and the decided step. X240 has both, X0F has only
the decided step (the price off in line generation, pair swap and prune), XD has only the price, XSF has neither. Each
one-part arm differs from X240 in its own part alone, and the probing day follows the arm."""
from dataclasses import fields

from ptid.runs import main_cases as mc, node_probe2


def diff(a, b):
    return {f.name: (getattr(a, f.name), getattr(b, f.name)) for f in fields(a) if getattr(a, f.name) != getattr(b, f.name)}


def test_the_four_cells_differ_only_in_their_parts():
    arms = mc.arm_settings(mc.limits("mid"))
    X = arms["X240"]
    assert diff(X, arms["X0F"]) == {"node_gamma": (.5, 0.), "prune_gamma": (.5, 0.)}
    assert diff(X, arms["XD"]) == {"decided_step": (True, False)}
    assert diff(X, arms["XSF"]) == {"node_gamma": (.5, 0.), "prune_gamma": (.5, 0.), "decided_step": (True, False)}
    assert diff(arms["X0F"], arms["XSF"]) == {"decided_step": (True, False)}
    assert diff(arms["XD"], arms["XSF"]) == {"node_gamma": (.5, 0.), "prune_gamma": (.5, 0.)}


def test_probing_day_follows_the_one_part_arms():
    mc.probe_settings((12, 2000, 30000, 20000), (), "X0F")
    assert node_probe2.DECIDED and node_probe2.ST.decided_step and node_probe2.ST.prune_gamma == 0.
    assert node_probe2.ST.node_gamma == 0.
    mc.probe_settings((12, 2000, 30000, 20000), (), "XD")
    assert node_probe2.DECIDED and not node_probe2.ST.decided_step and node_probe2.ST.prune_gamma == .5
    assert node_probe2.ST.node_gamma == .5
    mc.probe_settings((12, 2000, 30000, 20000), (), "X240")
    assert node_probe2.ST.decided_step and node_probe2.ST.prune_gamma == .5 and node_probe2.ST.node_gamma == .5
