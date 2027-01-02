"""Every fault that the checks of 2027-01-01 are there for, made on purpose: each must be refused. No archive is needed.   python -B -m pytest validation   (or python -B -m validation.test_validation)"""

import copy
import json

from validation import certs, dual, economics, rows, settings as S, tolerances

CASE = {"CLN81": "main_edp_dev_M1_0_n68_s81", "P13S81": "main_edp_dev_M1_0_n68_s81", "BMK81": "main_edp_dev_M1_0_n68_s81", "P1_closedR": "main_edp_dev_M1_0_n68_s81", "PSN81": "main_edp_dev_M1_0_n68_s81"}


def refused(f, *a, **k):
    try:
        f(*a, **k)
    except (S.Refused, dual.Wrong, ValueError) as x:
        return str(x)
    raise AssertionError("not refused")


def day(group="CLN81", method="PROP", psi=None):
    """A record exactly as the group's runs must have it."""
    g, row = S.expected(group, method, CASE[group], psi)
    commit = (g["commit"](method, CASE[group]) if callable(g["commit"]) else g["commit"])[0]
    H = [dict(hour=h, order=None, cost=0.) for h in range(24)]
    s = dict(switches=S.switches(commit, g["settings"]), start_switches=S.switches(g["start"][0], "earlier", True), overrides=dict(START_CLIMB=0., SWITCH_CLIMB=0., added=[]), penalty=dict(kind="p2", eta_hours=g["eta"], eta=1., beta=0.),
             hours=g["hours"][0], days=[dict(hourly=H)])
    if method in S.BASE:
        s["baseline"] = dict(S.BASE[method], rep=1, source="x", plan="x", plan_hours=1, plan_cny=1., proposed="x")
    return copy.deepcopy(dict(row, feeder=CASE[group], replay="probing day of split 1 (one-eta fix)", splits={"1": s}))


def test_a_right_record_passes():
    assert S.check_day(day(), "CLN81", "PROP", CASE["CLN81"])["settings"] == "adopted"
    assert S.check_day(day("P13S81"), "P13S81", "PROP", CASE["P13S81"])["settings"] == "earlier"
    assert S.check_day(day("P1_closedR", "NOORD"), "P1_closedR", "NOORD", CASE["P1_closedR"])["cap"] == 1
    for m in S.BASE:
        assert S.check_day(day("BMK81", m), "BMK81", m, CASE["BMK81"])["cap"] == 3
    assert S.check_day(day("PSN81", psi="psi5000"), "PSN81", "PROP", CASE["PSN81"], psi="psi5000")["settings"] == "adopted"


def test_every_wrong_missing_or_extra_setting_is_refused():
    """Each recorded setting in turn: another value, missing, and a new one beside it. The old check read only the cap's version."""
    def leaves(x, at=()):
        for k, v in x.items():
            if isinstance(v, dict) and v:
                yield from leaves(v, (*at, k))
            else:
                yield (*at, k)
    good = day()
    n = 0
    for part in ("switches", "start_switches"):
        for path in leaves(good["splits"]["1"][part]):
            for how in ("other", "missing", "extra"):
                r = copy.deepcopy(good)
                d = r["splits"]["1"][part]
                for k in path[:-1]:
                    d = d[k]
                if how == "other":
                    d[path[-1]] = "something else"
                elif how == "missing":
                    del d[path[-1]]
                else:
                    d["a new switch"] = 1
                refused(S.check_day, r, "CLN81", "PROP", CASE["CLN81"])
                n += 1
    assert n > 200
    for k, v in (("homes", 12.), ("cap_hour", 2000.), ("cap_day", 30000.), ("value", 5000.)):
        r = day()
        r["budget"][k] = v
        assert k in refused(S.check_day, r, "CLN81", "PROP", CASE["CLN81"])


def test_earlier_and_adopted_settings_never_pass_for_each_other():
    refused(S.check_day, day("P13S81"), "CLN81", "PROP", CASE["CLN81"])
    refused(S.check_day, day("CLN81"), "P13S81", "PROP", CASE["P13S81"])
    r = day("CLN81")                                                       # only the cap's rule is the earlier one
    r["splits"]["1"]["switches"]["cap"] = dict(S.CAP["earlier"])
    assert "cap" in refused(S.check_day, r, "CLN81", "PROP", CASE["CLN81"])


def test_types_case_group_and_method():
    r = day()
    r["splits"]["1"]["switches"]["attach"] = 1                             # 1 is not true
    refused(S.check_day, r, "CLN81", "PROP", CASE["CLN81"])
    refused(S.check_day, day(), "CLN81", "PROP", "main_edp_dev_M1_1_n68_s81")
    refused(S.check_day, day(), "CLN81", "RAND-H", CASE["CLN81"])
    refused(S.check_day, day("BMK81", "RAND-H"), "BMK81", "RAND-F", CASE["BMK81"])
    refused(S.check_day, day("BMK81", "RAND-H"), "BMK81", "RAND-H", CASE["BMK81"], 2)
    refused(S.check_day, day("PSN81", psi="psi5000"), "PSN81", "PROP", CASE["PSN81"], psi="psi80000")
    r = day("P1_closedR", "NOORD")
    r["splits"]["1"]["days"][0]["hourly"][3]["order"] = {"4": 1.}
    assert "has an order" in refused(S.check_day, r, "P1_closedR", "NOORD", CASE["P1_closedR"])


def test_an_ambiguous_record_is_refused():
    assert "twice" in refused(S.read, '{"cap": {"version": 2}, "cap": {"version": 3}}')
    assert S.read('{"a": 1}\n\n{"a": 2}\n') == [dict(a=1), dict(a=2)]


def end(H_N, H_L, path, N=((1, 2),), L=((1, 3),)):
    r = lambda h: f"{h:.3f}"
    h = H_L if path == "L" else H_N
    return dict(trees={"D": L if path == "L" else N, "N:every": N, "L:every": L}, runs={"N:every": dict(H=H_N), "L:every": dict(H=H_L)}, why=dict(D=dict(path=path, H=float(r(h)), H_N=float(r(H_N)), H_L=float(r(H_L)), identical=N == L)))


def test_dual_uses_the_full_scores_and_the_methods_tie():
    assert dual.check(end(10., 9., "L")) == "L" and dual.check(end(9., 10., "N")) == "N"
    assert dual.check(end(10.0004, 10., "L")) == "L"                       # both print as 10.000: the old check (0.001) called this N
    refused(dual.check, end(10.0004, 10., "N"))
    assert dual.choose(10., 10.-5e-10) == "N" and dual.choose(10., 10.-2e-9) == "L" and dual.choose(10., 10.) == "N"
    bad = end(10., 9., "L")
    bad["trees"]["D"] = bad["trees"]["N:every"]
    assert "not the tree of search L" in refused(dual.check, bad)
    bad = end(10., 9., "L")
    bad["why"]["D"]["H_N"] = 10.002
    refused(dual.check, bad)
    bad = end(10., 9., "L")
    bad["why"]["D"]["identical"] = True
    refused(dual.check, bad)


def test_median_of_an_even_number_of_cases():
    ref = {c: [100.] for c in "abcd"}
    q = economics.spend(dict(a=[90.], b=[94.], c=[96.], d=[100.]), ref)
    assert abs(q["median"]-.95) < 1e-12 and q["cases"] == 4 and q["least"] == .9             # the upper median would be 0.96
    assert abs(economics.spend(dict(a=[80., 100.], b=[90.], c=[90.], d=[90.]), ref)["median"]-.9) < 1e-12     # repetitions are averaged in their case


def test_days_without_spending_are_named_and_cases_must_match():
    q = economics.spend(dict(a=[50.], b=[50.]), dict(a=[0.], b=[100.]))
    assert q["zero"] == ["a"] and q["cases"] == 1 and q["median"] == .5
    refused(economics.spend, dict(a=[1.]), dict(a=[1.], b=[1.]))


def test_the_adopted_cap_is_the_rounded_one():
    assert [economics.adopted_cap(n) for n in (1, 52, 55, 68, 74)] == [1., 10., 11., 14., 15.]          # 0.2 N would be 0.2, 10.4, 11.0, 13.6, 14.8
    assert economics.at_cap(13.9995, 14.) and not economics.at_cap(13.99, 14.)
    assert economics.customers("main_edp_dev_M1_0_n68_s81") == 68


def a_day(**k):
    H = [dict(hour=h, order=None, cost=0.) for h in range(24)]
    H[5] = dict(hour=5, order={"1": 6., "2": -4.}, cost=12., delivery=dict(settled=10., kwh_accepted=10., kwh_short=1.))
    return dict(dict(hourly=H, cost=12., settled=10., kwh=10., kwh_delivered=9., hours=1, homes=2), **k)


def test_the_sums_of_a_day_and_its_cap():
    assert economics.problems(a_day(), 10.) == [] and "above the cap" in economics.problems(a_day(), 9.)[0]             # both directions count
    for k, v in dict(cost=14., settled=11., kwh=11., kwh_delivered=10., hours=2, homes=3).items():
        assert economics.problems(a_day(**{k: v})), k
    assert economics.problems(a_day(settled=13.))
    refused(economics.logged_cap, [dict(baseline=dict(cap_kw=10.)), dict(baseline=dict(cap_kw=11.))])
    assert economics.logged_cap(a_day()["hourly"]) is None


def test_tolerances_are_far_below_what_matters():
    assert tolerances.DUAL_TIE < tolerances.STORED < 1e-3*tolerances.DECISIONS["m"][0]
    assert not set(tolerances.NUMERICAL) & set(tolerances.DECISIONS)
    assert certs.K.junction_lines([(1, 2), (3, 4), (1, 2, 3, 4)], 9) == {(1, 2, 3, 4)}


def test_shared_readers_drop_nothing():
    """paper/scripts/lib.py: what was skipped or taken for 0 is an error now."""
    import sys
    from pathlib import Path
    try:
        import numpy  # noqa: F401
    except ImportError:
        print("lib.py needs numpy: not tested here")
        return
    sys.path.insert(0, str(Path(__file__).resolve().parents[3]/"paper/scripts"))
    import lib as L
    r = lambda c, rep=1, **k: dict(dict(case=c, set="A", seed=81, n=10, rep=rep, point="5+1", method="X", kept=9, settled=1.), **k)
    assert len(L.pick([r("a"), r("b")], "5+1", "X")) == 2
    refused(L.pick, [r("a"), r("a")], "5+1", "X")                          # the same repetition twice
    refused(L.pick, [r("a"), r("a", 2), r("b")], "5+1", "X")               # a repetition is missing
    refused(L.pick, [r("a"), r("a", 2, settled=None)], "5+1", "X")         # was averaged as 0
    refused(L.pair, L.pick([r("a"), r("b")], "5+1", "X"), L.pick([r("a")], "5+1", "X"))


def test_the_packages_settings_are_those_of_the_stored_runs():
    """rows.SETTINGS (what a row of ptid/prop must record) against what the runs with the adopted settings recorded, name by name where both have one."""
    P, W, B, E, R = rows.SETTINGS, S.WORLD, S.BATTERY[2], S.BASE["EXC"]["exc"], S.switches(S.A6, "earlier", True)["refit"]
    pairs = dict(HOMES_TAKE_PART=W["share"], HOMES_WITH_BATTERY=W["battery_share"], HOME_BATTERY_KW=W["battery"][0], HOME_BATTERY_KWH=W["battery"][1], HOME_BATTERY_START=W["battery"][2], HOME_LOAD_KW=W["load"][0],
                 HOME_LOAD_KWH=W["load"][1], HOME_LOAD_SHARE=W["defer"], HOME_LOAD_RETURN=W["rebound"], OFFER_SIZES=W["sizes"], PRICE_UP=W["prices"][0], PRICE_DOWN=W["prices"][1], HOLD_TOL_KW=B["hold_tol"],
                 HOLD_BISECTIONS=B["bisect"], LIMIT_TOL=B["limit_tol"], CAP_VERSION=S.CAP["adopted"]["version"], CAP_KW_PER_CUSTOMER=S.CAP["adopted"]["kw_per_customer"], HOURLY_BUDGET_CNY=S.LIMITS["adopted"]["cap_hour"],
                 DAILY_BUDGET_CNY=S.LIMITS["adopted"]["cap_day"], VALUE_CNY=S.GROUPS["CLN81"]["value"], FIRST_VOTES=R["first_votes"], MAX_PASSES=R["rounds"], FIRST_SECONDS=S.DUAL["first_seconds"], NODE_SECONDS=S.DUAL["node_seconds"],
                 NODE_GAMMA=S.LOOP["node_gamma"], PRICED_FROM=S.LOOP["node_price_from"], ENUMERATE_UP_TO=S.LOOP["K"], M=S.SWITCHES["lead_margin"], MAX_RESPONSE_PU=S.SWITCHES["rb_max"], ORDER_SECONDS=S.SWITCHES["order_seconds"],
                 ORDER_GAP=S.SWITCHES["order_gap"], EXC_POWER_TOL_KW=E["tol_kw"], EXC_COST_TOL_CNY=E["gap_cny"], EXC_SOLVER_TOL=E["solver_tol"], EXC_CUTS=E["cuts"], DUAL_TIE=tolerances.DUAL_TIE, AT_CAP_KW=tolerances.CAP_KW)
    assert R["first_seconds"] == R["node_seconds"] == 3600. and E["seconds"] == P["ORDER_SECONDS"]
    assert S.differences(pairs, {k: P[k] for k in pairs}) == []


def test_an_order_problem_that_ends_strangely_is_named():
    day = lambda *q: dict(splits={"1": dict(days=[dict(hourly=[dict(hour=h, solver=dict(status=a) if a else None, baseline=dict(status=b) if b else None) for h, a, b in q])])})
    good = day((0, "optimal", None), (1, "time limit", None), (2, None, ["optimal", "time limit"]), (18, None, None))
    assert S.check_solver(good, "EFVb8286", "PROP_psi78_M1_1_s84") == []
    (g, j, h), = S.EXAMINED
    assert S.check_solver(day((h, "5", None)), g, j) == [(g, j, h)]                                          # the one hour that was examined, and only that hour of that day
    for row, a, b in ((day((h-1, "5", None)), g, j), (day((h, "5", None)), g, j+"x"), (day((h, "5", None)), "EFV81", j), (day((3, None, ["optimal", "12"])), g, j), (day((3, "unbounded", None)), g, j)):
        try:
            S.check_solver(row, a, b)
        except S.Refused as x:
            assert "examine the hour first" in str(x)
        else:
            raise AssertionError((a, b))


if __name__ == "__main__":
    for k, f in list(globals().items()):
        if k.startswith("test_"):
            f()
            print("passed", k)
