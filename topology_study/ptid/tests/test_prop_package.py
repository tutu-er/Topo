"""The production package ptid.prop: one test for each fault of the review of 2027-01-01 and for each rule the cleanup relies
on, then the package against the study's code on small random problems. The full day is compared by equivalence/trace.py."""
import ast
import json
import math
import os
import sys
from pathlib import Path
from types import SimpleNamespace

import gurobipy as gp
import numpy as np
import pytest

from ptid.prop import config
from ptid.prop.baselines import spending
from ptid.prop.evaluation import accuracy as acc, certificates as certs, economics as eco
from ptid.prop.evaluation.check import problems
from ptid.prop.identification import algorithm1, builders, load, model as model_module, moves, sets, solvelog, tree_search
from ptid.prop.identification.line_test import line_test
from ptid.prop.identification.node_search import best_new_line, node_miqp, quick_union, swap_lines
from ptid.prop.probing import algorithm2, day_end, orders, questions, weights
from ptid.prop.resources.cases import EVALUATED, LAYOUTS, Case, case_of
from ptid.prop.resources.simulator import Simulator
from ptid.prop.resources.units import BASE_KW

ROOT = Path(config.__file__).resolve().parent
ADAPTERS = {"baselines/passive.py", "resources/real_feeders.py"}


# ------------------------------------------------------------------ the package stands alone, with one place for its numbers
def modules():
    return {p.relative_to(ROOT).as_posix(): ast.parse(p.read_text(encoding="utf-8")) for p in ROOT.rglob("*.py")}


def test_only_the_adapters_import_the_older_code():
    for name, tree in modules().items():
        for node in ast.walk(tree):
            names = [a.name for a in node.names] if isinstance(node, ast.Import) else \
                [node.module or ""] if isinstance(node, ast.ImportFrom) and not node.level else []
            old = [x for x in names if x.split(".")[0] == "ptid"]
            assert not old or name in ADAPTERS, (name, old)


def test_no_switch_from_outside():
    for name, tree in modules().items():
        for node in ast.walk(tree):
            assert not (isinstance(node, ast.Attribute) and node.attr in ("environ", "getenv")), name
            assert not isinstance(node, ast.Global) or name == "identification/model.py", name      # the Gurobi environment


def test_every_setting_is_used():
    text = "\n".join(p.read_text(encoding="utf-8") for p in ROOT.rglob("*.py") if p.name != "config.py")
    assert [k for k in config.NAMES if f"config.{k}" not in text] == ["CAP_VERSION"]                # only recorded


def test_nothing_is_imported_or_defined_in_vain():
    used = {}
    for name, tree in modules().items():
        words = {n.id for n in ast.walk(tree) if isinstance(n, ast.Name)} | {
            n.attr for n in ast.walk(tree) if isinstance(n, ast.Attribute)} | {
            a.name for n in ast.walk(tree) if isinstance(n, ast.ImportFrom) for a in n.names}
        used[name] = words
        text = (ROOT/name).read_text(encoding="utf-8")
        for node in ast.walk(tree):
            if isinstance(node, (ast.Import, ast.ImportFrom)) and getattr(node, "module", "") != "__future__":
                for a in node.names:
                    here = (a.asname or a.name).split(".")[0]
                    own = {n.id for n in ast.walk(tree) if isinstance(n, ast.Name)}
                    assert here in own or f"import {a.name}" in text and "noqa: F401" in text, (name, here)
    everywhere = set().union(*used.values())
    for name, tree in modules().items():
        for node in tree.body:
            if isinstance(node, (ast.FunctionDef, ast.ClassDef)):
                known = {"main", "passive_tree", "spend_ratio"}     # entry points for a user or a report
                assert node.name in everywhere | known, (name, node.name)


# ------------------------------------------------------------------ 2.1 settings and versions
def test_a_row_with_other_missing_or_unknown_settings_is_refused():
    mine = json.loads(json.dumps(config.record()))
    assert config.differences(mine) == []
    assert config.differences(dict(mine, CAP_VERSION=2)) == ["CAP_VERSION: 2, here 3"]
    assert config.differences({k: v for k, v in mine.items() if k != "VALUE_CNY"}) == ["VALUE_CNY: missing, here 20000.0"]
    assert config.differences(dict(mine, KAPPA_MIN=.25)) == ["KAPPA_MIN: 0.25, here unknown"]


def test_the_adopted_settings():
    assert (config.CAP_KW_PER_CUSTOMER, config.VALUE_CNY, config.HOURLY_BUDGET_CNY, config.DAILY_BUDGET_CNY) == (
        .2, 20000., math.inf, math.inf)
    assert (config.M, config.PLACE_MARGIN, config.NODE_SECONDS, config.FIRST_SECONDS) == (4.6, 4.6+math.log(50), 3600., 3600.)
    assert orders.psi() == 20000./4.6


# ------------------------------------------------------------------ 2.2 the power cap
def test_the_cap_is_rounded_to_whole_kw_and_the_same_for_every_method():
    assert [orders.cap_kw(n) for n in (2, 52, 55, 68, 74)] == [1, 10, 11, 14, 15]
    from ptid.runs import probe_cert as P
    for n in (2, 39, 52, 55, 61, 68, 74):
        assert orders.cap_kw(n)/P.BASE_KW == P.order_cap(dict(P=np.zeros((1, n))))
    text = (ROOT/"baselines"/"spending.py").read_text(encoding="utf-8")+(ROOT/"probing"/"orders.py").read_text(encoding="utf-8")
    assert text.count("def cap_kw") == 1 and "CAP_KW_PER_CUSTOMER" in text      # one rule; the rules get `hour.cap`


def hour_of(offers, cap=10., budget=math.inf, n=6, drop=0.):
    """An hour on a feeder without voltage limits in reach, for the buyers."""
    view = dict(y=np.full(n, .02), dy=np.full((n, n), drop), s=np.zeros(n), ds=np.zeros((n, n)), cov=np.zeros((n, n)))
    return orders.Hour(SimpleNamespace(n=n, sigma2=1e-8), view, {}, dict(v0sq=1.02**2, pcc=.1), offers, cap/200., budget)


def offers_of(rng, n=6, sizes=4):
    return {i: [(s*k*.5/200., (1.2 if s > 0 else 4.)*k*.5*(1+.1*i)) for s in (-1, 1) for k in range(1, sizes+1)]
            for i in range(n) if rng.random() < .9}


@pytest.mark.parametrize("seed", range(6))
def test_no_rule_passes_the_cap_or_its_money(seed):
    rng = np.random.default_rng(seed)
    hour, money = hour_of(offers_of(rng), cap=5.), float(rng.uniform(5, 40))
    for name in spending.SPENDING:
        rule = spending.Spending(name, {h: money for h in range(24)}, "case", 1)
        u, info = rule.order(hour, money, 3)
        price = {(i, a): c for i, o in hour.offers.items() for a, c in o}
        assert np.abs(u).sum()*200. <= 5.+1e-9 and sum(price[i, u[i]] for i in np.flatnonzero(u)) <= money+1e-9
        assert info["stop"] in ("no offer", "target", "cap")


# ------------------------------------------------------------------ 2.3 DUAL
def test_dual_breaks_ties_at_1e_9_on_full_scores():
    assert day_end.choose(100., 100.-2e-9) == "leader"          # 1e-3 or a rounded score would call this a tie
    assert day_end.choose(100., 100.-5e-10) == day_end.choose(100., 100.) == day_end.choose(100., 101.) == "new"
    assert day_end.choose(100.0004, 99.9996) == "leader" and round(100.0004, 3) == round(99.9996, 3)
    assert config.DUAL_TIE == 1e-9 < config.POLISH_MARGIN < config.M


@pytest.mark.parametrize("H_leader, path", ((99., "leader"), (100.-5e-10, "new"), (101., "new")))
def test_dual_returns_the_tree_of_the_path_it_reports(monkeypatch, H_leader, path):
    """Both searches stand still here, so each keeps its own start; the two trees and their scores are given."""
    canonical = sets.canonical
    new, leader = canonical([(0, 1), (2, 3)]), canonical([(0, 1, 2), (3, 4)])
    H, asked = {new: 100., leader: H_leader}, []
    monkeypatch.setattr(day_end, "first_tree", lambda data, eta_hours: (SimpleNamespace(leaves=5), new, dict(pool_lines=[])))
    monkeypatch.setattr(day_end, "search", lambda model, start: (asked.append(canonical(start)), (start, 1, "no change"))[1])
    monkeypatch.setattr(day_end, "score", lambda model, tree: H[canonical(tree)])
    _, tree, info = day_end.dual({}, leader)
    assert asked == [new, leader] and info["path"] == path and canonical(tree) == (leader if path == "leader" else new)
    assert info["H"] == H[canonical(tree)] and (info["H_new"], info["H_leader"]) == (100., H_leader) and not info["same_tree"]
    _, tree, info = day_end.dual({}, new)                          # the leader is the new first tree: one search, path "new"
    assert asked[2:] == [new] and info["same_start"] and info["path"] == "new" and canonical(tree) == new


# ------------------------------------------------------------------ 2.4 money
def test_the_spend_ratio_is_the_median_of_case_means():
    days, prop = {"a": [1., 3.], "b": [5.], "c": [9.], "d": [1.]}, {"a": 2., "b": 10., "c": 10., "d": 10.}
    assert eco.spend_ratio(days, prop)["median"] == pytest.approx((.5+.9)/2)                # an even number: the two in the middle
    got = eco.spend_ratio(dict(days, e=[0.]), dict(prop, e=0.))
    assert got == dict(median=pytest.approx(.7), cases=4, without_spending=1)
    with pytest.raises(ValueError):
        eco.spend_ratio(days, {"a": 1.})


def test_the_carry_follows_the_settled_money():
    rule = spending.Spending("EXC", {2: 10., 5: 4.}, "case")
    assert [rule.target(h, math.inf) for h in (1, 2, 5)] == [0., 10., 4.]
    rule.close(1, 0.), rule.close(2, 7.)
    assert rule.target(5, math.inf) == 7. and rule.target(5, 6.) == 6.
    rule.close(5, 9.)
    assert rule.carry == 0. and rule.record()["unspent"] == 0.


def test_rand_f_moves_the_plan_and_keeps_its_amounts():
    plan = {h: float(h+1) for h in range(0, 20, 3)}
    a, b = (spending.Spending("RAND-F", plan, "case", r).plan for r in (1, 2))
    assert sorted(a.values()) == sorted(b.values()) == sorted(plan.values()) and a != b and set(a) <= set(range(24))
    assert spending.Spending("RAND-H", plan, "case", 2).plan == plan and spending.Spending("RAND-F", {}, "case").plan == {}


# ------------------------------------------------------------------ 2.5 certificates and accuracy
def notes_certificates():
    """The counting of the stored runs (branch exp/node_miqp_20261128); TOPO_NOTES: that checkout's topology_study."""
    notes = os.environ.get("TOPO_NOTES")
    if notes is None:
        return None
    sys.path.insert(0, str(Path(notes)/"experiments/node_miqp/certificates"))
    import certificates
    return certificates


def random_tree(rng, n, leaves=None):
    """A random set of lines that do not cross."""
    leaves, parts, out = leaves or n, [[i] for i in range(leaves or n)], []
    while len(parts) > 3:
        k = int(rng.integers(2, min(4, len(parts)-1)+1))
        pick = sorted(rng.choice(len(parts), k, replace=False).tolist(), reverse=True)
        new = sorted(i for j in pick for i in parts.pop(j))
        parts.append(new)
        if rng.random() < .8:
            out.append(new)
    return sets.canonical(out)


def test_eligible_lines_and_counts():
    tree = [(0, 1), (2, 3), (0, 1, 2, 3), (4, 5), (4, 5, 6)]
    assert sets.junction_lines(tree) == [(0, 1, 2, 3)]
    case = SimpleNamespace(n=8, true_lines=sets.canonical([(0, 1), (2, 3)]))
    tests = [dict(line=[0, 1, 2, 3], certified=True)]
    assert certs.count(tests, case) == dict(eligible=1, eligible_true=0, certified=1, correct=0, wrong=1)
    K = notes_certificates()
    if K is None:
        pytest.skip("the counting of the stored runs is on the notes branch")
    for seed in range(40):
        T = random_tree(np.random.default_rng(seed), 14)
        assert set(sets.junction_lines(T)) == K.junction_lines(T, 14)


@pytest.mark.parametrize("seed", range(12))
def test_accuracy_is_the_studys(seed):
    from ptid.method import mast
    rng, n = np.random.default_rng(seed), 13
    a, b = random_tree(rng, n), random_tree(rng, n)
    assert acc.agreement(a, b, n) == n-mast.metrics(a, b, n)["mast_distance"]
    case = SimpleNamespace(n=n, true_lines=b, cabinet_lines=[max(b, key=len)])
    got = acc.accuracy(a, case)
    assert got["found"]+got["missed"] == len(b) and got["found"]+got["false"] == len(a) and got["behind"] == len(max(b, key=len))
    assert acc.accuracy(b, case)["exact"] and acc.accuracy(b, case)["kept"] == n


# ------------------------------------------------------------------ kappa
def test_kappa_scales_the_orders_view_of_a_separation_and_nothing_else():
    rng = np.random.default_rng(3)
    lead, rival = (dict(s=rng.normal(size=4), ds=rng.normal(size=(4, 4)), y=rng.normal(size=4), dy=rng.normal(size=(4, 4)),
                        cov=np.eye(4)*1e-3) for _ in range(2))
    from ptid.prop.probing.prediction import separation
    u, k = rng.normal(size=4), .3
    q = lambda r: (lambda d, G, W: float((d+G@u)@W@(d+G@u)))(*separation(lead, r, .1))
    felt = weights.trusted(lead, rival, k)
    assert q(felt) == pytest.approx(k*q(rival)) and felt["y"] is rival["y"] and felt["dy"] is rival["dy"]
    assert weights.trusted(lead, rival, 1.)["s"] == pytest.approx(rival["s"])
    assert weights.kappa(0., 0.) == pytest.approx(1.) and weights.kappa(0., 8.) < weights.kappa(4., 8.) <= 1.
    assert weights.kappa(-6., 8.) == pytest.approx(weights.kappa(6., 8.), abs=.05)      # evidence for the rival is evidence too
    text = (ROOT/"probing"/"algorithm2.py").read_text(encoding="utf-8")
    assert text.count("now.kappa") == 2                         # the hour's record, and the view the order gets


def test_kappa_and_weights_are_the_studys():
    from ptid.runs import probe_cert as P
    for r, e in ((0., 0.), (3., 2.), (-3., 2.), (.1, 9.), (40., 30.)):
        assert weights.kappa(r, e) == P.kappa_of(r, e, .5)
    H = dict(T=10., a=12., b=10.5, c=300.)
    assert weights.weights(H, "T", ["a", "b", "c"]) == P.question_weights(H, "T", dict(a=1., b=1., c=1.))


# ------------------------------------------------------------------ the pieces against the study's, on small problems
def readings(seed, n=9, T=72, load_kw=0.):
    """A random radial feeder in the model's own equations, with noise and, on request, an unmetered load."""
    rng = np.random.default_rng(seed)
    tree = random_tree(rng, n)
    P = rng.gamma(2., .002, (T, n))*(1+.5*np.sin(np.arange(T)/24*2*np.pi)[:, None])
    Q = P*rng.uniform(.15, .45, (T, n))
    V0sq = 1.03**2+.002*rng.normal(size=T)
    Y = .0004*rng.normal(size=(T, n))*.5
    extra = np.full(T, load_kw/200.)*(1+.3*rng.normal(size=T))
    for C in [*tree, *((i,) for i in range(n)), tuple(range(n))]:
        r, C = rng.uniform(.02, .08), list(C)
        flow = P[:, C].sum(1)+(extra if len(C) in (n, max(map(len, tree), default=n)) else 0.)
        Y[:, C] += (2*(r*flow+.3*r*Q[:, C].sum(1)))[:, None]
    return dict(P=P, Q=Q, Y=Y, V0sq=V0sq, Ppcc=P.sum(1)*1.01+extra, Qpcc=Q.sum(1)*1.01), tree


@pytest.fixture
def p2(monkeypatch):
    """The study's code with PROP's line price."""
    from ptid.method import model as mm
    monkeypatch.setattr(mm, "PENALTY", "p2")
    monkeypatch.setattr(mm, "ETA_HOURS", None)
    return mm


@pytest.mark.parametrize("seed,load_kw", [(1, 0.), (2, 0.), (3, 1.5), (4, 1.5)])
def test_algorithm1_is_the_studys(seed, load_kw, p2, monkeypatch):
    from ptid.method.identify import identify
    from ptid.runs import main_cases as mc, node_probe2
    data, _ = readings(seed, load_kw=load_kw)
    monkeypatch.setattr(config, "ENUMERATE_UP_TO", 4)           # so that the node MIQP is used here too
    from dataclasses import replace
    st = replace(mc.arm_settings(mc.limits("mid"))["WGT"], K=4)
    old = identify(*(data[k] for k in ("P", "Q", "Y", "V0sq", "Ppcc", "Qpcc")), st)
    new_model, tree, info = algorithm1.identify(data)
    assert (new_model.leaves > new_model.n) == old["gate"]["load"] == (load_kw > 0)
    assert tree == sets.canonical(old["lines"] if old["gate"]["load"] else old["tree"])
    study = node_probe2.model_of(data, load=old["gate"]["load"])[0]
    assert (new_model.sigma2, new_model.gamma, new_model.alpha) == (study.sigma2, study.gamma, study.alpha)
    assert info["H"] == node_probe2.score(study, tree)
    assert builders.builder_trees(data["P"], data["Q"], data["Y"], data["V0sq"], None) == [
        sets.canonical(t) for t in __import__("ptid.method.builders", fromlist=["x"]).builder_trees(
            data["P"], data["Q"], data["Y"], data["V0sq"], None)]


@pytest.mark.parametrize("seed,load_kw", [(5, 0.), (6, 1.5), (7, 0.)])
def test_questions_and_line_tests_are_the_studys(seed, load_kw, p2):
    from ptid.runs import node_probe2, probe_cert as P
    data, _ = readings(seed, load_kw=load_kw)
    mine, has = model_module.model_of(data)
    study, load_there = node_probe2.model_of(data)
    assert has == load_there
    tree = sets.canonical(moves.polish(mine, random_tree(np.random.default_rng(seed), mine.leaves, mine.leaves))[0])
    sells = np.arange(mine.n) % 2 == 0
    led = [random_tree(np.random.default_rng(seed+50), mine.leaves, mine.leaves)]
    a = questions.ask(mine, tree, sells, led)
    b = P.ask(study, tree, 60., up=sells.astype(float), led=led, climb_it=False)
    assert list(a.items()) == list(b.items()) and len(a) > 3
    for L in sets.junction_lines(tree):
        lab, got = node_probe2.certify(study, tree, L, study.n), certs.certify(mine, tree, L)
        assert (got["node_gap"], got["move_gap"], got["certified"]) == (lab["node_gap"], lab["meter_gap"], lab["decided"])
    if has:
        old = node_probe2.load_place(study, tree)
        new = load.place(mine, tree)
        assert (new["path"], new["gap"], new["decided"]) == (old["path"], old["gap"], old["decided"])


@pytest.mark.parametrize("seed", range(4))
def test_the_order_is_the_best_of_all(seed, monkeypatch):
    """The MIQP against every combination of the offers."""
    rng, n = np.random.default_rng(seed), 5
    view = lambda: dict(s=rng.normal(size=n)*2e-4, ds=rng.normal(size=(n, n))*.02, y=np.full(n, .03), dy=np.full((n, n), .1),
                        cov=np.eye(n)*1e-9)
    hour = orders.Hour(SimpleNamespace(n=n, sigma2=4e-8), view(), {"a": view(), "b": view()}, dict(v0sq=1.02**2, pcc=.1),
                       offers_of(rng, n, 2), 3./200., math.inf, gaps=dict(a=.3, b=4.4), weights=dict(a=.9, b=.2))
    monkeypatch.setattr(config, "ORDER_GAP", 1e-6)
    groups = orders.menu(hour)
    J, u, bound, status = orders.order_miqp(hour, groups, np.zeros(n))
    best, _ = orders.enumerate_orders(hour, groups)
    assert status == gp.GRB.OPTIMAL and J == pytest.approx(best, rel=1e-4, abs=1e-3) and bound >= best-1e-3
    assert np.abs(u).sum() <= hour.cap+1e-9


def test_a_price_keeps_a_line_out_and_a_stopped_solve_is_said(p2):
    data, _ = readings(11)
    m, _ = model_module.model_of(data)
    tree, width = algorithm1.generate(m, ())
    assert width and set(tree) == set(width)
    huge = {C: 1e6 for C in width}
    kept, info = tree_search.solve(m, tree, [frozenset(tree)], 10., huge)
    assert kept == () and info["status"] == gp.GRB.OPTIMAL
    assert algorithm1.node_price(m, 2) == 0. and algorithm1.node_price(m, 9) == pytest.approx(.5*math.log(2**9-11)*2/m.N)
    solvelog.clear()
    assert solvelog.summary(config.M)["search_node"]["solves"] == 0


@pytest.mark.parametrize("method", ["RNJ", "NJ", "RG", "PARK", "SB"])
def test_the_passive_methods_run_through_the_adapter(method):
    from ptid.method import model as mm
    from ptid.prop.baselines.passive import passive_tree
    before, (data, _) = (mm.PENALTY, mm.ETA_HOURS), readings(12)
    tree = passive_tree(method, data)
    assert (mm.PENALTY, mm.ETA_HOURS) == before
    assert tree is not None and all(1 < len(C) < 9 for C in tree)
    with pytest.raises(ValueError):
        passive_tree("PROP", data)


# ------------------------------------------------------------------ cases and rows
def test_case_names_round_trip_and_only_known_layouts():
    assert set(EVALUATED) <= set(LAYOUTS) and len(EVALUATED) == 8
    case = Case("M2s", 82, 1, 144)
    assert case_of(case.name, 144).name == case.name and case.has_microgrids
    with pytest.raises(ValueError):
        case_of(case.name.replace("_n68_", "_n67_"), 144)


def test_a_crossing_start_tree_is_refused():
    case = SimpleNamespace(n=4)
    with pytest.raises(ValueError, match="cross"):
        algorithm2.probe_day(case, None, {}, [(0, 1), (1, 2)], 24)


def finished_row(layout="A1", cap=10.):
    """A consistent row without any solve: the true tree, no orders."""
    case = Case(layout, 81, 0, 144)
    tree = [list(C) for C in case.true_lines]
    hour = lambda h: dict(hour=h, order={}, cost=0., delivery=dict(settled=0., kwh_delivered=0., kwh_accepted=0., outside=0))
    day = dict(hours=[hour(h) for h in range(24)], cap_kw=cap)
    day["hours"][3].update(order={"4": .01}, cost=3., delivery=dict(settled=2., kwh_delivered=1.5, kwh_accepted=2., outside=0))
    run = dict(tree=tree, H=10.)
    tests = [dict(line=list(L), node_gap=9., move_gap=8., certified=True) for L in sets.junction_lines(tree)]
    none = dict(solves=0, proved=0, stopped=0, gaps_h=[], status={}, unknown=0, open_by_margin=0)
    solver = dict(search_tree=none, search_node=dict(solves=3, proved=1, stopped=2, gaps_h=[5., None], status={"9": 2}, unknown=1,
                                                     open_by_margin=1), test_node=dict(none, solves=1, stopped=1, gaps_h=[None], status={"9": 1}, unknown=1))
    day["solver"] = solver
    return json.loads(json.dumps(dict(
        case=case.name, days=6, settings=config.record(), certificate_solver=solver, units=dict(bound_pu=1.), tree=tree,
        accuracy=acc.accuracy(case.true_lines, case), certificates=tests, certificate_count=certs.count(tests, case),
        economics=eco.economics(day), day=day,
        end=dict(solver=solver, path="new", H=10., H_new=10., H_leader=10., runs=dict(new=run, leader=run)))))


@pytest.mark.parametrize("layout", EVALUATED)
def test_the_cap_that_a_day_records_passes_its_check(layout, monkeypatch):
    """14 kW / 200 kVA * 200 kVA is not 14: a day must record the rule's own number (68 customers)."""
    case, sim = Case(layout, 81, 0, 48), SimpleNamespace(hours=lambda *x: {})
    people = SimpleNamespace(sells=[], menu=lambda h: {}, deliver=lambda h, u: (0, 0, {}))
    model = SimpleNamespace(n=case.n, leaves=case.n)
    for name, value in dict(model_of=lambda *x, **k: (model, False), participants=lambda *x: people, join=lambda *x: {},
                            ask=lambda m, tree, *x: {"T": tree}, score=lambda *x: 0.).items():
        monkeypatch.setattr(algorithm2, name, value)
    _, day = algorithm2.probe_day(case, sim, {}, case.true_lines, 24, "NOORD")
    assert problems(finished_row(layout, day["cap_kw"])) == []
    assert any("cap" in p for p in problems(finished_row(layout, day["cap_kw"]+1.)))


def test_lines_are_told_apart_by_their_meters_when_a_load_is_modelled():
    """Six meters and the load (6): a line with and without the load is one, and the line of all meters is none."""
    assert certs.eligible([(0, 1), (2, 3), (0, 1, 2, 3), (0, 1, 2, 3, 6)], 6) == [(0, 1, 2, 3, 6)]
    assert certs.eligible([(0, 1), (2, 3), (0, 1, 2, 3, 4, 5)], 6) == []
    assert certs.eligible([(0, 1), (2, 3), (0, 1, 2, 3)], 6) == sets.junction_lines([(0, 1), (2, 3), (0, 1, 2, 3)])


def test_an_order_may_not_push_a_microgrid_over_its_contract(monkeypatch):
    """The battery's own rule keeps an order within the contracted import, and what a customer imports above its contract without any order is
    its own. A battery without that rule is caught: each quarter-hour is logged, and the row is refused for it (`over_import`)."""
    from ptid.prop.resources.participants import MicrogridPCC
    case = Case("M1", 81, 0, 144)
    people = MicrogridPCC(case, Simulator(case), 120)
    mg, i, right = people.mg, int(np.argmax(people.mg.kw)), people.mg.ordered
    people.charge[:] = mg.kwh/2
    charge, u = people.charge.copy(), np.zeros(case.n)
    u[i] = 1./BASE_KW

    def careless(net, with_order, without, order):              # adds the order whatever the contract says
        (_, _, _), (off, b) = right(net, with_order, without, np.zeros(case.n))
        return (off+order, with_order+(off-net+order)/4, off-net+order), (off, b)
    for contract, battery, order, over in ((mg.import_kw, right, u, 0), (mg.import_kw-1e3, right, u, 0), (mg.import_kw-1e3, right, None, 0),
                                           (mg.import_kw, careless, u, 0), (mg.import_kw-1e3, careless, u, 4)):
        people.hour, people.charge = 0, charge.copy()
        with monkeypatch.context() as m:
            m.setattr(mg, "import_kw", contract)
            m.setattr(mg, "ordered", battery)
            got = people.deliver(0, order)[2]
        assert got["over_import"] == over and (order is None or got["kwh_accepted"] == pytest.approx(1.))


@pytest.mark.parametrize("seed", range(6))
def test_certificates_agree_with_themselves_and_the_studys_count_when_a_load_is_modelled(seed):
    """Certificates, their count, the row's check and the study's count use the same lines, also with the load as one more leaf: a line with
    and without the load is one line, a customer with the load is none, and neither is the line of all customers."""
    data, _ = readings(seed, load_kw=1.5)
    model, has = model_module.model_of(data)
    assert has and model.leaves == model.n+1
    n, rng = model.n, np.random.default_rng(seed)
    tree = random_tree(rng, model.leaves, model.leaves)
    lines = set(tree)
    with_load = next((L for L in tree if n in L), None)
    if with_load and len(with_load) > 2:                        # the same line without the load, and the whole side of the load
        lines.add(tuple(i for i in with_load if i != n))
    lines.add(tuple(range(n)))
    tree = sets.canonical(lines)
    tests = certs.certificates(model, tree)
    by_meters = [tuple(i for i in t["line"] if i < n) for t in tests]
    assert len(set(by_meters)) == len(by_meters) and tuple(range(n)) not in by_meters and all(len(L) > 1 for L in by_meters)
    case = SimpleNamespace(n=n, true_lines=sets.canonical(by_meters[:1]+[(0, 1)]))
    count = certs.count(tests, case)
    assert count["eligible"] == len(certs.eligible(tree, n)) == len(tests) and count["certified"] == count["correct"]+count["wrong"]
    K = notes_certificates()
    if K is None:
        pytest.skip("the counting of the stored runs is on the notes branch")
    assert set(by_meters) == K.junction_lines(tree, n)
    flags = {L: t["certified"] for L, t in zip(by_meters, tests)}
    true = {L: c for L, c in flags.items() if L in case.true_lines}
    false = {L: c for L, c in flags.items() if L not in case.true_lines}
    q = K.count(tree, n, case.true_lines, true, dict(tested=len(false), wrong=sum(false.values()), lines=list(false),
                                                     wrong_lines=[L for L, c in false.items() if c]))
    assert (q["eligible_true"], q["certified"], q["false_cert"], q["untested"], q["outside"]) == (
        count["eligible_true"], count["correct"], count["wrong"], 0, 0)


def test_a_leader_change_rebuilds_and_the_old_leader_is_no_question_yet(monkeypatch):
    H = {"a": 10., "b": 11., "c": 30.}
    monkeypatch.setattr(algorithm2, "score", lambda m, T: H[T])
    monkeypatch.setattr(algorithm2, "ask", lambda m, tree, sellers, led: {"T": tree, **{
        f"led {j}" if t in led else f"L0 {t}": t for j, t in enumerate("abc") if t != tree and H[t]-H[tree] < config.M}})
    now = algorithm2.Standing(None, "a", [])
    assert set(now.trees) == {"T", "L0 b"}
    H["b"] = 10.-config.M                                       # not by more than M: no change
    now.last = {"L0 b": (1., 2.)}
    now.update(None, 1)
    assert now.trees["T"] == "a" and len(now.asked) == 1 and now.sums["L0 b"] == (-config.M-1., 2.)
    H["b"] = 5.
    now.update(None, 2)
    assert now.trees == {"T": "b"} and now.led == ["a"] and now.sums == {} and now.open == [] and len(now.asked) == 2
    H["c"], H["a"] = 0., 1.                                      # "c" was no question, so it is not followed
    now.update(None, 3)
    assert now.trees["T"] == "b"


def test_sb_is_the_reported_sb():
    """SB through the adapter gives the tree of its reported run (six ordinary days, A1_0 with seed 81)."""
    path = Path(os.environ.get("TOPO_RUNS", "none"))/"P1_apply"/"ref"/"d6_SBP2_s8186.jsonl"
    if not path.exists():
        pytest.skip("TOPO_RUNS: the run archive is not in the repository")
    from ptid.prop.baselines.passive import passive_tree
    row = next(r for r in map(json.loads, path.open(encoding="utf-8")) if r["feeder"]["label"] == "edp_dev_A1_0" and
               r["feeder"]["seed"] == 81)
    got = passive_tree("SB", Simulator(Case("A1", 81, 0, 144)).hours(0, 144))
    assert sets.canonical(got) == sets.canonical(row["arms"]["SB"]["tree"])


def test_the_certificates_solves_are_recorded(monkeypatch):
    from ptid.prop import run
    monkeypatch.setattr(run, "certificates", lambda m, T: solvelog.note("node", 9, 3) or [])
    monkeypatch.setattr(run, "place", lambda *x: None)
    case = Case("A1", 81, 0, 144)
    solvelog.note("node", 2, 3)                                 # of an earlier step: not the certificates'
    row = run.evaluated(case, None, sets.canonical(case.true_lines))
    assert row["certificate_solver"]["test_node"] == dict(solves=1, proved=0, stopped=1, gaps_h=[None], status={"9": 1}, unknown=1,
                                                          open_by_margin=0)


def test_the_solver_check_reports_every_end_and_unknown_gaps_apart():
    solvelog.clear()
    with solvelog.stage("generation"):
        solvelog.note("node", 2, 5, gap=0.)
        solvelog.note("node", 9, 5, gap=.5)
        solvelog.note("node", 9, 5, gap=config.M)
        solvelog.note("node", 9, 5)                             # no incumbent: nothing is known. It is no gap of 0, and no gap over M
        solvelog.note("node", 11, 5, gap=0.)                    # interrupted: another end than time keeps its number
        solvelog.note("local", 9, 5)
        solvelog.note("local", 2, 5)
    got = solvelog.summary(config.M)
    assert got["search_node"] == dict(solves=5, proved=1, stopped=4, gaps_h=[.5, config.M, None, 0.], status={"9": 3, "11": 1}, unknown=1,
                                      open_by_margin=1)
    assert got["starts"] == dict(solves=2, stopped=1) and got["search_tree"] == dict(
        solves=0, proved=0, stopped=0, gaps_h=[], status={}, unknown=0, open_by_margin=0)


def test_a_finished_row_is_checked_against_its_own_record():
    assert problems(finished_row()) == []
    spoil = {
        "setting": lambda r: r["settings"].update(KAPPA_MIN=.25),
        "DUAL": lambda r: r["end"].update(H_leader=9.9999),
        "certificates are not": lambda r: r["certificates"].pop(),
        "against its gaps": lambda r: r["certificates"][0].update(move_gap=1.),
        "economics": lambda r: r["economics"].update(settled=3.),
        "over the cap": lambda r: r["day"]["hours"][3]["order"].update({"5": .05}),
        "more settled": lambda r: r["day"]["hours"][3]["delivery"].update(settled=5.),
        "accuracy": lambda r: r["accuracy"].update(kept=1),
        "hours 0 to 23": lambda r: r["day"]["hours"].pop(),
        "a device outside": lambda r: r["day"]["hours"][3]["delivery"].update(outside=1),
        "above the contract": lambda r: r["day"]["hours"][3]["delivery"].update(over_import=1),
        "the solver check of the certificates": lambda r: r["certificate_solver"]["test_node"].update(unknown=0),
        "the solver check of the day end": lambda r: r["end"]["solver"]["search_node"].update(stopped=0, proved=3),
        "status missing": lambda r: r["day"]["solver"]["search_tree"].pop("status")}
    for word, change in spoil.items():
        row = finished_row()
        change(row)
        assert any(word in p for p in problems(row)), (word, problems(row))


def test_an_order_over_the_cap_by_the_solvers_tolerance_is_allowed():
    """The order MIQP keeps the cap within 1e-6 pu (2e-4 kW); the largest excess of a stored day is 1.9e-4 kW."""
    row = finished_row()
    for kw, bad in ((10.00019, False), (10.01, True)):
        row["day"]["hours"][3]["order"] = {"4": kw/BASE_KW}
        row["economics"] = eco.economics(row["day"])
        assert any("over the cap" in p for p in problems(row)) == bad


def test_a_row_names_its_code():
    from ptid.prop import run
    got = run.source()
    assert got["package"] == "ptid.prop" and len(got["sha256"]) == 16 and int(got["sha256"], 16) and got == run.source()


@pytest.mark.parametrize("bad", ([], ["a fault"]))
def test_the_command_writes_a_row_and_keeps_a_refused_one_apart(bad, monkeypatch, tmp_path):
    from ptid.prop import __main__ as command
    row, out = dict(finished_row(), method="ordinary days"), tmp_path/"rows.jsonl"
    for name, value in dict(Simulator=lambda case: None, run_ordinary=lambda *x: row, problems=lambda r: bad).items():
        monkeypatch.setattr(command, name, value)
    monkeypatch.setattr("sys.argv", ["prop", "A1_0", "--ordinary", "--out", str(out)])
    if bad:
        with pytest.raises(SystemExit, match="a fault"):
            command.main()
    else:
        command.main()
    written = Path(f"{out}.refused" if bad else out)
    assert [p.name for p in tmp_path.iterdir()] == [written.name] and json.loads(written.read_text(encoding="utf-8")) == row
