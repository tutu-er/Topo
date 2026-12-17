"""The reading of checks 6 and 7 (DESIGN.md 9.3) on synthetic records: the verdicts of `judge` (exact, equal,
explained by a stopped solve, by an upstream difference or by a truncated log, FAIL), the hourly normalisation (log-only
keys and durations dropped, orders within 1e-9 kW), the val0 climbs mapping and the end capture's split. No solver."""
from __future__ import annotations

from checks import check_opt as C


def stage(name, diff=(), opt=(), study=(), upstream=None):
    return dict(name=name, diff=list(diff), stopped=dict(opt=list(opt), study=list(study)), upstream=upstream)


NOFULL = {"opt": False, "study": False}
STOP = dict(kind="node", status=9, gap_H=1.)


def test_judge_verdicts():
    assert C.judge([stage("hours"), stage("end")], [], [], NOFULL)["verdict"] == "exact"
    assert C.judge([stage("hours", opt=[STOP]), stage("end")], [], [], NOFULL)["verdict"] == "equal"
    j = C.judge([stage("hours", diff=["x"], study=[STOP])], [], [], NOFULL)
    assert j["verdict"] == "explained" and j["explained"][0]["first_stopped"][0]["side"] == "study"
    assert C.judge([stage("hours", diff=["x"])], [], [], NOFULL)["verdict"] == "FAIL"           # all proved
    j = C.judge([stage("hours", opt=[STOP]), stage("end", diff=["tree"])], [], [], NOFULL)
    assert j["verdict"] == "FAIL"                       # a stop in another stage does not explain the end
    j = C.judge([stage("hours", diff=["h"], opt=[STOP]), stage("end", diff=["tree"], upstream="hours differ")],
                [], [], NOFULL)
    assert j["verdict"] == "explained" and j["explained"][1]["because"] == "hours differ"
    assert C.judge([stage("end", diff=["tree"])], [], [], {"opt": True, "study": False})["verdict"] == "explained"
    assert C.judge([stage("end", opt=[STOP])], ["price"], [], NOFULL)["verdict"] == "FAIL"     # solver-free
    assert C.judge([stage("end", opt=[STOP])], [], ["same tree, other H"], NOFULL)["verdict"] == "FAIL"


def test_hourly_normalised():
    a = [dict(hour=0, toward=1, closed=2, phi_off=3, order={"1": .5}, solver=dict(status="optimal", seconds=1.2))]
    b = [dict(hour=0, order={"1": .5+1e-10}, solver=dict(status="optimal", seconds=9.9))]
    assert C.first_hour_diff(C.norm_hourly(a), C.norm_hourly(b)) is None
    b[0]["order"]["1"] = .5+1e-8
    assert C.first_hour_diff(C.norm_hourly(a), C.norm_hourly(b)) == 0
    assert C.first_hour_diff(C.norm_hourly(a), C.norm_hourly(a+a)) == 1
    assert C.first_hour_diff(C.norm_hourly(a), [dict(hour=0, order={"2": .5}, solver=dict(status="optimal"))]) == 0


def test_climbs_val0_mapping():
    hours = dict(n=2, max_passes=3, limit_hit=0, passes=[3, 1])
    end = dict(n=1, max_passes=9, limit_hit=1, passes=[9])
    assert C.climbs_val0(hours, end) == dict(n=3, max_passes=9, limit_hit=1, passes=[3, 1, 9])


def test_split_end_and_stopped_orders():
    cap = dict(log=[1, 2, 3], solves=[4, 5])
    search, cert = C.split_end(cap, dict(log=1, solves=2))
    assert search == dict(log=[1, 2], solves=[]) and cert == dict(log=[3], solves=[4, 5])
    hourly = [dict(hour=0, solver=dict(status="optimal")), dict(hour=1, solver=dict(status="time limit", J=1.,
                                                                                      bound=2.)),
              dict(hour=2, solver=dict(status="empty")), dict(hour=3, order=None)]
    got = C.hours_stopped([], [], hourly, 4.6)
    assert [x["hour"] for x in got] == [1] and C.order_counts(hourly) == {"optimal": 1, "time limit": 1, "empty": 1}


def test_no_seconds_and_pass_keys():
    assert C.no_seconds(dict(a=1, seconds=2, search_seconds=3, b=[dict(seconds=1, c=2)])) == dict(a=1, b=[dict(c=2)])
    p = [dict(added=1, reselect=None, removed=[], swaps=0, polish=0, polish_gain=None, seconds=3., log={})]
    assert C.pass_keys(p) == [dict(added=1, reselect=None, removed=[], swaps=0, polish=0, polish_gain=None, log={})]
