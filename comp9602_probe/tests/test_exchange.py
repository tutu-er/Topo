import numpy as np

from joint.balance import Decisions
from joint.focus import wilson
from joint.packing import describe, distance_values, price, search, separate
from joint.panel import local
from joint.replay import build, classify, local_rule
from multi.algebra import construct, family
from multi.solve import WEIGHT


def test_trial_mapping_and_direct_contrasts():
    p = local(4, 3, range(4))
    g = construct(family(4, 3), p.actions)
    mass = np.zeros(p.m, dtype=np.int64)
    j = np.flatnonzero((p.price == 36) & (p.meters == 2))
    mass[j] = WEIGHT//len(j)
    mass[j[0]] += WEIGHT-int(mass.sum())
    n = separate(g, p, mass, 2)
    g.feasible(n, 36, 2)
    ids = np.flatnonzero(g.price <= 36)
    t = np.flatnonzero(n)[0]
    candidate = distance_values(g, n, t, ids)
    for ix, a in enumerate(ids):
        x = n.copy()
        x[t] -= 1
        x[a] += 1
        np.testing.assert_allclose(candidate[:, ix], g.distance(x)[0], atol=1e-13)
    q, log = search(g, {"test": n}, 2, "joint")
    assert log["value"] >= log["starts"]["test"]
    r = local_rule(g, describe(g, q, 2))
    assert len(r.labels) == len(g.groups)
    assert np.max(abs(r.dual@r.basis.T-r.white@r.white.T)) < 1e-12


def test_length_cut_across_designs():
    p = local(5, 3, range(5))
    opt = Decisions(p.graph)
    gen = np.random.default_rng(905)
    a = p.project(gen.dirichlet(np.ones(p.m)))[0]
    v = opt.optimize(a)
    w = price(v, a)
    for _ in range(12):
        q = p.project(gen.dirichlet(np.ones(p.m)))[0]
        rate = opt.optimize(q).rate
        assert rate-1.e-12 <= (w@np.sqrt(q))**2 <= v.support@q+1.e-12


def test_exact_ties_and_out_of_family_labels():
    p = local(3, 3, (0, 1))
    rule = build([0, 3], [0]*48, [p.actions[0]]*48, None)
    scores = rule.score(np.zeros((2, 96)), 60)
    assert all(a["abstain"] == 2 for a in classify(rule, scores, 3, 60))
    scores[:, 1] += 1
    z = list(classify(rule, scores, 5, 60))
    assert z[0]["wrong"] == 2 and z[1]["abstain"] == 2
    assert wilson(1000, 1000)[0] < 1 and wilson(0, 1000)[1] > 0
