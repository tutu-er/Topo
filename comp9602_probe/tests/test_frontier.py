"""Integer upper and lower certificates for the full family."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations

import pytest

from multi.algebra import Action, IDLE, menu, proper
from multi.frontier import N, candidates, plan, upper_curve
from multi.frontier_check import erasure
from multi.schedules import signature_check
from multi.sweep import check
from multi.feeders import network
from probe.model import make_case


def test_aggregate_counts_independently():
    # Alternative enumeration by one-meter trials within each action type.
    shapes = set()
    for p in range(49):
        for q in range(49-p):
            if 36*p+156*q > 1728:
                continue
            for h in range(p+1):
                for j in range(q+1):
                    s, t = 2*p-h+2*q-j, 2*q-j
                    for f in range(t//2+1):
                        if f+s >= 66:
                            shapes.add((s, t, f, p, q))
    scan = {(z.slots, z.transfers, z.free, z.pulses, z.moves)
            for s in range(97) for z in candidates(s)}
    assert len(scan) == 1763 and scan == shapes
    assert min(v[0] for v in scan) == 61
    assert all(v[0].total == 0 for v in upper_curve()[:61])
    assert upper_curve()[61][0].total == F(100, 103)
    assert upper_curve()[62][0].total == F(104, 81)
    assert upper_curve()[-1][0].total == F(191, 144)


def split_graph(moves):
    g = {}
    for a in moves:
        for j in a.read:
            x, y = (frozenset((k, j)) for k in (a.up, a.down))
            g.setdefault(x, set()).add(y)
            g.setdefault(y, set()).add(x)
    parts = []
    while g:
        part, todo = set(), {next(iter(g))}
        while todo:
            edge = todo.pop()
            part.add(edge)
            todo.update(g.pop(edge)-part)
        parts.append(part)
    return parts


def path3(part):
    return len(part) == 3 and sorted(Counter(k for e in part for k in e).values()) == [1, 1, 2, 2]


def test_two_double_transfers_cannot_build_two_disjoint_paths():
    # Up to relabeling two transfers use at most eight distinct laterals.
    first = Action(0, 1, (2, 3))
    count = 0
    for second in menu(8, range(8)):
        if second.price == 156 and len(second.read) == 2:
            parts = split_graph([first, second])
            assert len(parts) != 2 or not all(map(path3, parts))
            count += 1
    assert count == 420


def test_connected_triples_and_small_components():
    # A connected three-edge subgraph uses at most four endpoints.
    # A size-four clique with one isolated vertex outside is permitted.
    e = list(map(frozenset, combinations(range(5), 2)))
    cliques = [{p for p in e if all((s >> i) & 1 for i in p)} for s in proper(5)]
    cuts = {frozenset(a-b) for a in cliques for b in cliques if b < a}
    for k in (1, 2, 3):
        for part in combinations(e, k):
            if k > 1 and any(not any(a & b for a in part if b != a) for b in part):
                continue
            assert (frozenset(part) in cuts) == (not path3(part))


def test_resource_caps_every_actuator_layout():
    for lost in range(13):
        active = sorted(set(range(12))-{lost})
        allowed = set(menu(12, active))
        for s in range(97):
            actions = plan(s, active)
            assert len(actions) == N and set(actions) <= allowed
            assert sum(a.price for a in actions) <= 1728
            assert sum(len(a.read) for a in actions) == (s if s >= 61 else 0)
    with pytest.raises(ValueError):
        plan(96, range(10))


def test_checksum_of_each_construction():
    prev = F(0)
    for s in range(61, 97):
        bound = upper_curve()[s][0]
        low, check = erasure(plan(s))
        assert prev < low == bound.total
        assert (check["single"] != 0) == (s == 61)
        assert (check["double"] == 0) == (s >= 86)
        prev = low
    with pytest.raises(ValueError):
        erasure([Action(0, -1, (1, 2))]*48)


def test_second_jump_numerically():
    orders = plan(86)
    assert orders.count(IDLE) == 5
    value = signature_check(12, orders)
    assert F(value["fraction"])*48 == F(167, 126)
    assert value["positive"] == 8333403


def test_endpoint_raw_and_compressed():
    net = network(make_case("small", 21, 0).inputs)
    for j, tree in enumerate(net.h.trees):
        group = net.h.inputs.group if j else None
        row = check(tree, group, net.cap, net.h.model)
        assert row["status"] == "covered" and row["error"] < 1e-8
        past = net.evidence["trees"][net.evidence["lead"] if j else 0]
        assert row["slack"] == [p["slack"] for p in past["points"]]
