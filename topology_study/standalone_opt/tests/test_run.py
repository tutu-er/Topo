"""opt.run (DESIGN.md 5.1, 5.2, 6.4; 10 test_run): Point; run_point with the case, Algorithm 1, the certificate and the
day module stubbed: the case has x + k days, Algorithm 1 sees the first 24 x hours, run_day runs k times from the last
day's tree and appends one row each (the module is `dayend`, `days` comes from head()), the eta rule per point (p2:
None at x + 0, 24 x at every stage of an x + k rung; orig: None), and the climbs per enum as the stubbed kernel
probe_day receives them. No solver, no data."""
from __future__ import annotations

from dataclasses import replace
from types import SimpleNamespace

import numpy as np
import pytest

from opt import alg1, cases, certify, core, day, options, records, run
from opt.options import PRESETS

OPT = PRESETS["OPT"]


@pytest.fixture(autouse=True)
def clean_globals():
    yield
    core.reset()


# ------------------------------------------------------------------ Point
def test_point_parse_days_eta():
    p = run.Point.of("5+1")
    assert (p.x, p.k, p.days, p.eta_hours, str(p)) == (5, 1, 6, 120, "5+1")
    assert run.Point.of((8, 0)).eta_hours is None and run.Point.of("8+0").days == 8
    assert run.Point.of(p) is p and run.Point(5, 2).eta_hours == 120 and run.Point(5, 2).days == 7
    for bad in ("0+1", "5+4", "8+1", "5"):
        with pytest.raises(ValueError):
            run.Point.of(bad)


def test_day_module_not_shadowed():
    """run.py binds the day module as `dayend` and no name `day` (5.2: a loop variable could shadow it)."""
    import ast
    import inspect
    src = inspect.getsource(run)
    assert run.dayend is day and not hasattr(run, "day")
    names = {n.id for n in ast.walk(ast.parse(src)) if isinstance(n, ast.Name)}
    assert "day" not in names


# ------------------------------------------------------------------ run_point with stubs
class FakeFeeder(SimpleNamespace):
    pass


class FakeSim:
    def __init__(self, f):
        self.f = f

    def hours(self, a, b):
        t = np.arange(a, b, dtype=float)
        return dict(P=np.c_[t, t], Q=np.c_[t, -t], Y=np.c_[t, t], V0sq=t, Ppcc=t, Qpcc=t)


@pytest.fixture
def job(monkeypatch):
    calls = dict(case=[], alg1=[], cert=[], days=[], head=[], final=[])

    def case(cid, days=8):
        calls["case"].append(dict(cid=cid, days=days))
        return FakeFeeder(n=2, hours=24*days, name="fake")

    def algorithm1(data, o, *, price):
        calls["alg1"].append(dict(hours=len(data["P"]), o=o, price=price))
        return SimpleNamespace(tree=[(0, 1)], model="start-model", H=1.)

    def certificate(model, tree, f):
        calls["cert"].append(dict(model=model, tree=tree, step=core.STAGE[0]))
        return dict(found=[]), dict(certified=0)

    def run_day(f, sim, data, tree, first_hour, d, o, *, eta_hours):
        calls["days"].append(dict(tree=[tuple(C) for C in tree], first_hour=first_hour, d=d, o=o,
                                  eta_hours=eta_hours, hours=len(data["P"])))
        data = {k: np.concatenate([v, v[:24]]) for k, v in data.items()}
        return data, [(0, 1), (d, d+1)], dict(day=d)

    def head(cid, point, o, f, eta_hours):
        calls["head"].append(dict(cid=cid, point=str(point), eta_hours=eta_hours))
        return dict(key="k", days=[], k=point.k)

    def final(f, tree, row):
        calls["final"].append(dict(tree=tree, days=len(row["days"])))
        return dict(tree=tree)

    monkeypatch.setattr(cases, "case", case)
    monkeypatch.setattr(core, "Simulator", FakeSim)
    monkeypatch.setattr(alg1, "algorithm1", algorithm1)
    monkeypatch.setattr(certify, "certificate", certificate)
    monkeypatch.setattr(day, "run_day", run_day)
    monkeypatch.setattr(records, "head", head)
    monkeypatch.setattr(records, "fit_record", lambda fit, cert, f, cap: dict(tree=fit.tree, solver=cap.record()))
    monkeypatch.setattr(records, "final", final)
    monkeypatch.setattr(records, "solver_summary", lambda row: dict(stub=True))
    return calls


def test_run_point_k2_two_days(job):
    row = run.run_point(cases.CaseId("A1", 81, 0), "5+2", OPT)
    assert [c["days"] for c in job["case"]] == [7]                       # the (x + k)-day case, built once
    assert job["alg1"][0]["hours"] == 120                                # the first 24 x hours
    assert [d["d"] for d in job["days"]] == [1, 2] and [d["first_hour"] for d in job["days"]] == [120, 144]
    assert job["days"][0]["tree"] == [(0, 1)] and job["days"][1]["tree"] == [(0, 1), (1, 2)]   # the last day's tree
    assert [d["hours"] for d in job["days"]] == [120, 144]
    assert row["days"] == [dict(day=1), dict(day=2)]                     # appended to head()'s list
    assert job["final"] == [dict(tree=[(0, 1), (2, 3)], days=2)]
    assert job["cert"][0]["step"] == "certificate" and job["cert"][0]["model"] == "start-model"
    assert row["solver"] == dict(stub=True) and row["seconds"] >= 0


@pytest.mark.parametrize("point, want", [("8+0", None), ("6+0", None), ("5+0", None), ("5+1", 120), ("5+2", 120),
                                         ("1+2", 24)])
def test_eta_rule_per_point_p2(job, point, want):
    run.run_point(cases.CaseId("A1", 81, 0), point, OPT)
    assert job["alg1"][0]["price"] == ("p2", want)
    assert job["head"][0]["eta_hours"] == want
    assert all(d["eta_hours"] == want for d in job["days"])
    p = run.Point.of(point)
    assert len(job["days"]) == p.k and [c["days"] for c in job["case"]] == [p.x+p.k]


@pytest.mark.parametrize("kind", ["orig", "bic"])
def test_eta_none_under_orig_and_bic(job, kind):
    run.run_point(cases.CaseId("A1", 81, 0), "5+1", replace(OPT, penalty=kind))
    assert job["alg1"][0]["price"] == (kind, None)


def test_synthetic_case_days(monkeypatch):
    """A check feeder as a case: rebuilt with hours = 24 (x + k) (synthetic feeders are not prefix-stable)."""
    f = cases.case(cases.parse("SMOKE"), days=3)
    assert isinstance(cases.parse("SMOKE"), cases.Synthetic) and f.hours == 72
    assert cases.case(cases.parse("F12"), days=2).hours == 48


# ------------------------------------------------------------------ the climbs per enum through the real run_day
@pytest.fixture
def kernel_day(monkeypatch, job):
    """The real opt.day.run_day with the kernel's probe_day, the day ends and the day row stubbed."""
    monkeypatch.setattr(day, "run_day", _real_run_day)          # job() stubbed it
    probes = []

    def probe_day(f, sim, data, tree, first_hour, seconds, attached, world, *, price, start_climb, switch_climb):
        probes.append(dict(price=price, start_climb=start_climb, switch_climb=switch_climb, first_hour=first_hour))
        core.CLIMBS.append((2, False))
        core.DAY_MODEL[:] = [SimpleNamespace(penalty=price[0], eta_hours=price[1], eta=None, beta=1., alpha=0., N=10,
                                             T=first_hour+24, leaves=2)]
        data = {k: np.concatenate([v, v[:24]]) for k, v in data.items()}
        return data, [], dict(lead_tree=[[0, 1]]), [(0, 1)]

    ends = []

    def end(name):
        def f(*a, **k):
            ends.append(dict(rule=name, price=a[-1] if name == "val0" else a[4]))
            return day.End(tree=[(0, 1)], model=None, certificate={}, record={})
        return f

    monkeypatch.setattr(core, "probe_day", probe_day)
    monkeypatch.setattr(core, "information_ratio", lambda P, Q: .5)
    monkeypatch.setattr(day, "end_dual", end("dual"))
    monkeypatch.setattr(day, "end_val0", end("val0"))
    monkeypatch.setattr(day, "day_row", lambda f, d, log, targets, end, hours, endcap, day_price, switches:
                        dict(day=d, switches=switches, price=day_price))
    return SimpleNamespace(probes=probes, ends=ends)


_real_run_day = day.run_day


@pytest.mark.parametrize("climb, want", [("D3", (False, False)), ("D1", (True, False)), ("D0", (True, True))])
@pytest.mark.parametrize("day_end", ["dual", "single", "val0"])
def test_climbs_per_enum(kernel_day, climb, want, day_end):
    o = replace(OPT, climb=climb, day_end=day_end)
    row = run.run_point(cases.CaseId("A1", 81, 0), "5+2", o)
    assert [(p["start_climb"], p["switch_climb"]) for p in kernel_day.probes] == [want, want]
    assert [p["price"] for p in kernel_day.probes] == [("p2", 120)]*2
    assert [e["price"] for e in kernel_day.ends] == [("p2", 120)]*2 and \
        {e["rule"] for e in kernel_day.ends} == {"val0" if day_end == "val0" else "dual"}
    assert [d["switches"]["start_climb"] for d in row["days"]] == [want[0]]*2
    assert [d["switches"]["penalty"] for d in row["days"]] == [dict(kind="p2", eta_hours=120, eta=.5)]*2
    assert [d["price"]["eta_hours"] for d in row["days"]] == [120, 120]
