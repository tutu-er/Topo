"""Phase N (2026-12-13): Table IV of the third freeze, E2's parts off from XD. Each XD arm differs from XD in its own
part alone, and from E2's arm of the same part in the decided step alone; XD itself is unchanged (X240 without the
decided step)."""
from dataclasses import fields

from ptid.runs import main_cases as mc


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
