"""Phase N (2026-12-13): Table IV of the third freeze, E2's parts off from XD. Each XD arm differs from XD in its own
part alone, and from E2's arm of the same part in the decided step alone; XD itself is unchanged (X240 without the
decided step). XDP turns the wide-node price off everywhere, the root swap's added line included (XSF kept that
price); SBD is SB without the decided step, the development-only control for the node MIQP."""
from dataclasses import fields
from types import SimpleNamespace

from ptid.runs import main_cases as mc
from ptid.runs import node_ladder


def diff(a, b):
    return {f.name for f in fields(a) if getattr(a, f.name) != getattr(b, f.name)}


def test_xd_arms_turn_off_one_part_of_xd():
    arms = mc.arm_settings(mc.limits("mid"))
    assert diff(arms["X240"], arms["XD"]) == {"decided_step"} and arms["XD"].decided_step is False
    for name, e2, part in (("XDG", "XG", {"wide_node_greedy", "node_pairs"}), ("XD1", "X1", {"first_votes"}),
                           ("XDN", "XN", {"select"}), ("XDW", "XW", {"node_swap"}), ("XDE", "XE", {"end_steps"})):
        assert diff(arms["XD"], arms[name]) <= part and diff(arms["XD"], arms[name]), name
        assert diff(arms[e2], arms[name]) == {"decided_step"}, name
        assert mc.proposed_arm(("SB", name)) == name
    assert arms["XD"].node_pairs is False      # so XDG's node_pairs=False changes nothing: XDG is the greedy search alone


def test_xdp_is_the_price_off_everywhere():
    arms = mc.arm_settings(mc.limits("mid"))
    assert diff(arms["XD"], arms["XDP"]) == {"node_gamma", "prune_gamma", "root_gamma"}
    assert arms["XDP"].node_gamma == arms["XDP"].prune_gamma == arms["XDP"].root_gamma == 0.
    assert diff(arms["XSF"], arms["XDP"]) == {"root_gamma"}      # XSF kept the root swap's price
    for name in ("X240", "XD", "XDG", "XD1", "XDN", "XDW", "XDE", "XSF", "X0F", "SB", "SBD"):
        assert arms[name].root_gamma == node_ladder.GAMMA == .5, name      # every other arm as before


def test_sbd_is_sb_without_the_decided_step():
    arms = mc.arm_settings(mc.limits("mid"))
    assert diff(arms["SB"], arms["SBD"]) == {"decided_step"}
    # against XD: the node MIQP and its time limit; the limit is read only by node MIQPs (pair_swap is off in both)
    assert diff(arms["XD"], arms["SBD"]) == {"wide_node_miqp", "node_seconds"}
    assert arms["SBD"].wide_node_miqp is False and arms["SBD"].pair_swap is False and arms["XD"].pair_swap is False


def test_root_price_follows_gamma():
    """final_tree: a root line gaining 1 at a 12-child root pays 0.5 ln(2^12 - 14) = 4.16 by default (refused), 0
    with gamma = 0 (taken); with replaces=True it never pays."""
    leaves = 12
    model = SimpleNamespace(leaves=leaves)
    flat = []                                   # every meter at the root: 12 children
    scan = dict(line=(0, 1, 2), gain=1.)
    assert node_ladder.final_tree(model, flat, scan, False) == flat
    assert node_ladder.final_tree(model, flat, scan, False, gamma=.5) == flat
    assert list(node_ladder.final_tree(model, flat, scan, False, gamma=0.)) == [(0, 1, 2)]
    assert list(node_ladder.final_tree(model, flat, scan, True)) == [(0, 1, 2)]
