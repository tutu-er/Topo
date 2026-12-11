"""XSF (phase L, 2026-12-11): X240 with neither the wide-node price nor the decided step anywhere. It differs from
X240 only in node_gamma, prune_gamma and decided_step; X240 (and SB, XS, X0 as phases J and K ran them) keep prune's
price 0.5; the probing day's Algorithm 1 follows the arm's decided step and prune price."""
from dataclasses import fields
import inspect

from ptid.runs import main_cases as mc, node_probe2, probe_cert


def test_xsf_differs_from_x240_only_in_the_two_parts():
    arms = mc.arm_settings(mc.limits("mid"))
    X, S = arms["X240"], arms["XSF"]
    diff = {f.name: (getattr(X, f.name), getattr(S, f.name)) for f in fields(X) if getattr(X, f.name) != getattr(S, f.name)}
    assert diff == {"node_gamma": (.5, 0.), "prune_gamma": (.5, 0.), "decided_step": (True, False)}
    assert inspect.signature(mc.prune).parameters["gamma"].default == .5
    for name in ("SB", "X240", "XS", "X0"):
        assert arms[name].prune_gamma == .5


def test_probing_day_follows_the_arm():
    mc.probe_settings((12, 2000, 30000, 20000), (), "XSF")
    assert node_probe2.DECIDED and not node_probe2.ST.decided_step and node_probe2.ST.prune_gamma == 0.
    mc.probe_settings((12, 2000, 30000, 20000), (), "X240")
    assert node_probe2.ST.decided_step and node_probe2.ST.prune_gamma == .5
    src = inspect.getsource(node_probe2.refit)
    assert src.count("gamma=ST.prune_gamma") == 2 and src.count("DECIDED and ST.decided_step") == 2
    assert "node_probe2.DECIDED and node_probe2.ST.decided_step" in inspect.getsource(probe_cert.head)
