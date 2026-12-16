"""Physical, statistical and counterexample tests using pinned Topo histories."""
from dataclasses import replace
from fractions import Fraction

import numpy as np
import pytest

from box_check import bounds, noon
from multi.algebra import G, proper
from multi.experiment import allocate, direct
from multi.feeders import network, subset
from multi.replay import contrasts, factors, measurements, truth, wins
from multi.solve import expand
from probe.model import covariance, make_case
from probe.replay import physical


@pytest.fixture(scope="module")
def sample():
    case = make_case("small", 21, 6)
    return case, network(case.inputs)


def test_screen_by_enumeration(sample):
    case, net = sample
    p, q, v = noon(case.inputs)
    rows = net.evidence["screen"]["controls"]
    for row, u in zip(rows, net.u):
        after = [x+Fraction(int(np.sign(y))*3, 200) for x, y in zip(p, u)]
        all_boxes = [bounds(case.inputs, 4, after, q, v, False)]
        for s in proper(3)[1:]:
            other = replace(case.inputs, group=subset(case.inputs, s))
            all_boxes.append(bounds(other, 4, after, q, v, True))
        expected = np.array([[float(min(z[i][0] for z in all_boxes)),
                              float(max(z[i][1] for z in all_boxes))] for i in range(len(p))])
        np.testing.assert_array_equal(expected, row["v2"])


def test_full_history_cones(sample):
    _, net = sample
    row = allocate(net, 36, 1)
    counts = expand(net.game, row["plans"]["robust"]["counts"])
    for j in range(len(net.game.pairs)):
        rec = direct(net, counts, j, 36)
        assert rec["lo"]-1e-10 <= rec["projected"] <= rec["hi"]+1e-10
        assert rec["hi"]-rec["lo"] < 1e-7


def test_detector_matches_voltage_units(sample):
    case, net = sample
    g = net.game
    K = 60
    counts = np.full(len(g.actions), 6, dtype=np.int64)
    ac = physical(case, net.h, net.u)
    errors, _ = factors(case, net.reporters, K, 20)
    use, normal, offset, D = contrasts(g, counts, K)
    obs = measurements(net, ac, use, errors)
    actual = obs.reshape(20, -1)@normal.reshape(len(normal), -1).T - offset
    values, shift = g.distance(counts)
    expect = np.zeros_like(actual)
    for p, (s, t) in enumerate(g.pairs):
        for i, j in enumerate(use):
            a = g.actions[j]
            if not a.read:
                continue
            means = []
            for label, side in [(g.groups[s], 1), (g.groups[t], -1)]:
                tree = net.trees[label]
                q = net.evidence["trees"][label]
                f = .5+side*.5*shift[p]
                x = (1-f)*q["points"][0]["x"]+f*q["points"][1]["x"]
                cols = [net.reporters[k] for k in a.read]
                means.append(tree.response(net.u[net.control(a)])[cols]@x)
            sigma = covariance(cols, K)
            inv = np.linalg.solve(sigma, means[0]-means[1])
            z = obs[:, i, :len(cols)]*.00015
            expect[:, p] += (z-.5*(means[0]+means[1]))@inv
    np.testing.assert_allclose(D, values*G()*48, atol=1e-12)
    np.testing.assert_allclose(actual, expect, atol=1e-10)
    margins = wins(actual, g.pairs, len(g.groups))
    assert np.max((margins > 0).sum(axis=1)) <= 1
    assert truth(case, net)["impedance"]


def test_outside_shortlist_is_retained():
    case = make_case("n6", 61, 4)
    net = network(case.inputs)
    status = truth(case, net)
    assert not status["in_family"] and status["impedance"]
    assert len(net.flex) == 7 and len(net.game.groups) == 14
    assert len(net.game.actions) == 1618
