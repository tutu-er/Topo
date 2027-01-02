"""Every fault that the checks of 2027-01-02 are there for, made on purpose: each must be refused. Made-up days, no archive; only the last test needs numpy.

    python -B -m pytest effectiveness/test_effectiveness.py        (from node_miqp; or python -B effectiveness/test_effectiveness.py)

The 4 + 1 window has its own test, which needs the code of the runs: test_window.py."""
import copy
import json
import re
import shutil
import sys
import tempfile
from pathlib import Path
from unittest.mock import patch

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent), str(HERE.parents[2]/"paper/scripts")]
import eff_job  # noqa: E402
import eff_read as E  # noqa: E402
import hours as H  # noqa: E402
import matched as M  # noqa: E402
from validation import rows, settings as S, values as V  # noqa: E402

CASE = "main_edp_dev_M1_0_n52_s81"


def refused(f, *a, **k):
    try:
        f(*a, **k)
    except (S.Refused, V.Unregistered, M.Unmatched) as x:
        return str(x)
    raise AssertionError("not refused")


# ------------------------------------------------------------------ the values of the evidence
def test_a_tag_is_one_value_and_nothing_is_guessed():
    assert V.value("psi312") == 312.5 and V.tag(312.5) == "psi312" and V.value("psi19") == 19.53125
    for bad in (312, 312.0, 313., 19.5312, 4.6, 0., True, "psi312", None):
        refused(V.tag, bad)
    for bad in ("psi313", "psi3125", "psi", "312.5", None):
        refused(V.value, bad)
    assert [V.text(x) for x in (19.53125, 312.5, 20000.)] == ["19.53125", "312.5", "20000"], "in full, never cut"
    assert len({V.point(5, x) for x in V.VALUES.values()}) == len(V.VALUES)


def test_every_reader_has_the_same_values():
    """The plan of the runs, the settings check, the tables and the matching check: one list."""
    assert all(V.VALUES[t] == x for x, t in eff_job.TAG.items())
    assert set(E.GRID)-{0.} == set(V.VALUES.values()) and M.VALUES is V.VALUES
    for g, (X, v, source, prefix) in M.PLAN.items():
        if g.startswith("EF"):
            assert set(S.EFFECT[g]["value"].values()) == {v} and S.EFFECT[g]["eta"] == 24*X and S.EFFECT[g]["hours"] == (24*(X+1),), g
            p = S.group_of(source)["value"]
            assert p[prefix.replace("PROP_", "")] == v, g
    assert {x for g in S.EFFECT.values() for x in g["value"].values()} == set(eff_job.TAG), "every value of the plan is checked, and no other"
    planned = {g+p for g in ("EFV", "EFVb", "EFMa", "EFMb", "EFMc", "EFDa", "EFDb") for p in ("81", "8286")}
    assert set(S.EFFECT) == planned and not planned & set(S.GROUPS), "the study of V is never read as the method's own runs"


def test_names_hold_the_value():
    assert S.of_job("PROP_psi312_M1_0_s81") == ("PROP", 1, "psi312") and S.of_job("RAND-H3_psi1250_M2p_1_s84") == ("RAND-H", 3, "psi1250")
    assert S.of_job("NOORD_M0_0_s81") == ("NOORD", 1, None) and S.of_job("EXC1_M0_0_s81") == ("EXC", 1, None) and S.of_job("psi5000_M0_0_s81") == ("PROP", 1, "psi5000")
    assert S.of_job("new_M0_0_s81") == ("PROP", 1, None) and S.of_job("noord7_F101_0") == ("NOORD", 1, None)
    for bad in ("PROP_psi313_M1_0_s81", "RAND-H1_psi312x_M1_0_s81", "what_M1_0_s81"):
        refused(S.of_job, bad)
    assert "must be one of" in refused(S.value_in, "EFV81", "PROP", "psi5000") and "value None" in refused(S.value_in, "EFMb81", "EXC", None), "a day of the study must name its value"
    assert "one value" in refused(S.value_in, "CLN81", "PROP", "psi312") and "no value" in refused(S.value_in, "EFDa81", "NOORD", "psi20000")


def test_an_experiments_name_is_unique_over_the_plan():
    """Every planned day and every stored day of the eight microgrid cases of seed 81: no two with one name, and V is what tells many of them apart."""
    seen, without = {}, set()

    def add(g, *k):
        assert k not in seen, (g, k, seen[k])
        seen[k] = g
    for g, x in S.EFFECT.items():
        if g.endswith("8286"):
            continue
        for m in x["methods"]:
            for t in ([None] if m == "NOORD" else x["value"]):
                for k in range(1, eff_job.REPS.get(m, 1)+1):
                    add(g, *V.experiment(x["eta"]//24, m, k, S.value_in(g, m, t), CASE))
                    without.add((x["eta"]//24, m, k))
    for g, m, t in (("CLN81", "PROP", None), ("PSN81", "PROP", "psi5000"), ("PSN81", "PROP", "psi80000"), ("P1_closedR", "NOORD", None), ("BMK81", "RAND-H", None), ("BMK81", "EXC", None)):
        add(g, *V.experiment(5, m, 1, S.value_in(g, m, t), CASE))
    assert len(seen) == (4+2)+(6+6+6)+(8+7)+6 and len(without) == 15, (len(seen), len(without))            # EFV, EFVb; EFMa, EFMb, EFMc; EFDa, EFDb; stored. Without V, 45 experiments would share 15 names


# ------------------------------------------------------------------ the recorded settings of one day
def record(group="EFV81", method="PROP", psi="psi312"):
    """A day's settings exactly as the group must have them."""
    g, row = S.expected(group, method, CASE, psi)
    s = dict(switches=S.switches(g["commit"][0], g["settings"]), start_switches=S.switches(g["start"][0], g.get("start_settings", "earlier"), True), overrides=dict(START_CLIMB=0., SWITCH_CLIMB=0., added=[]),
             penalty=dict(kind="p2", eta_hours=g["eta"], eta=.06, beta=5.), hours=g["hours"][0], days=[dict(hourly=[dict(hour=h, order=None, cost=0.) for h in range(24)])])
    if method in S.BASE:
        s["baseline"] = dict(S.BASE[method], rep=1, source="x", plan="x", plan_hours=1, plan_cny=1., proposed="x")
    return copy.deepcopy(dict(row, feeder=CASE, replay="probing day of split 1 (one-eta fix)", splits={"1": s}))


def test_each_registered_value_passes_only_under_its_own_name():
    for g, x in S.EFFECT.items():
        for t in x["value"]:
            m = [m for m in x["methods"] if m != "NOORD"][0]
            r = record(g, m, t)
            assert S.check_day(r, g, m, CASE, psi=t)["settings"] == "adopted"
            for other in V.VALUES:
                if other != t:
                    q = copy.deepcopy(r)
                    q["budget"]["value"] = V.VALUES[other]
                    assert "value" in refused(S.check_day, q, g, m, CASE, psi=t), (g, t, other)
    r = record()
    for near in (312, 312., 312.50001):                                                                   # the digits of the tag are not the value
        r["budget"]["value"] = near
        assert "budget.value" in refused(S.check_day, r, "EFV81", "PROP", CASE, psi="psi312")
    refused(S.check_day, record(), "EFV81", "PROP", CASE)                                                 # a day that does not say its value
    refused(S.check_day, record(), "EFV81", "PROP", CASE, psi="psi625")


def test_the_default_stays_strict():
    """V = 312.5 never passes for the method's own setting: neither as a stored day of the paper nor as a row of the production package."""
    for g in ("CLN81", "BMK81"):
        m = S.GROUPS[g]["methods"][0]
        r = record("EFV81" if m == "PROP" else "EFMb81", m, "psi312" if m == "PROP" else "psi1250")
        assert "budget.value" in refused(S.check_day, r, g, m, CASE)
        r["budget"]["value"] = 20000.
        assert S.check_day(r, g, m, CASE)["settings"] == "adopted"
    assert rows.SETTINGS["VALUE_CNY"] == V.DEFAULT == 20000. and all(x["value"] == 20000. or g in ("PSN81", "PSN8286", "PSI81", "PSI8286") for g, x in S.GROUPS.items())
    assert S.differences(rows.SETTINGS, dict(rows.SETTINGS, VALUE_CNY=312.5), "settings") == ["settings.VALUE_CNY = 312.5, must be 20000.0"]


def test_a_4_plus_1_day_must_record_its_own_window():
    for m, t in (("PROP", "psi20000"), ("NOORD", None), ("RAND-H", "psi20000"), ("EXC", "psi20000")):
        r = record("EFDa81", m, t)
        S.check_day(r, "EFDa81", m, CASE, psi=t)
        for change, word in ((lambda s: s["penalty"].update(eta_hours=120), "eta_hours"), (lambda s: s.update(hours=144), "hours"), (lambda s: s["start_switches"].update(cap=dict(version=2, share=.25)), "cap"),
                             (lambda s: s["start_switches"]["code"].update(commit=S.A6), "commit")):
            q = copy.deepcopy(r)
            change(q["splits"]["1"])
            assert word in refused(S.check_day, q, "EFDa81", m, CASE, psi=t), (m, word)
    q = record("EFV81", "PROP", "psi312")
    q["splits"]["1"]["penalty"]["eta_hours"] = 96
    assert "eta_hours" in refused(S.check_day, q, "EFV81", "PROP", CASE, psi="psi312")


# ------------------------------------------------------------------ matched spending
def hour(h, order=(), share=1., base=None):
    """An hour with these orders (kW), each delivered at `share`; base: the rule's own numbers."""
    o = {str(i): x for i, x in order}
    got = {i: [x*share]*4 for i, x in o.items()}
    pay = lambda q: sum(1.2*x if x > 0 else -4.*x for x in q)
    d = dict(accepted=dict(o), delivered=got, settled=pay(x*share for x in o.values()), offered_up={str(i): 3. for i in range(4)}, offered_down={str(i): 2. for i in range(4)})
    return dict(hour=h, order=dict(o) or None, cost=pay(o.values()), delivery=d, **({} if base is None else {"baseline": base}))


def a_day(hours, value, baseline=None, X=5):
    H = [hours.get(h) or hour(h) for h in range(24)]
    s = dict(hours=24*(X+1), switches=dict(code=dict(commit="d1", dirty=False)), penalty=dict(kind="p2", eta_hours=24*X, eta=.06), start=dict(hours=24*X, tree=[[0, 1], [2, 3]], certified=[], solve_log=[]),
             days=[dict(hourly=H, cost=sum(h["cost"] for h in H), settled=sum(h["delivery"]["settled"] for h in H), targets={} if baseline is None else dict(baseline=dict(unspent=baseline.pop("unspent"))))])
    return copy.deepcopy(dict(feeder=CASE, budget=dict(homes=None, cap_hour=None, cap_day=None, value=value), splits={"1": dict(s, **({} if baseline is None else dict(baseline=baseline)))}))


def prop_day(value=1250., X=5, more=1.):
    return a_day({3: hour(3, [(0, 2.*more), (1, 1.)], .9), 7: hour(7, [(2, -1.5)], .8), 20: hour(20, [(3, 3.)])}, value, X=X)


def rule_day(rule="RAND-H", rep=1, value=1250., X=5, p=None, like=None, shares=(.95, .95, .95)):
    """A day that follows the rules exactly: PROP's settled money of each of its hours and what earlier hours left over."""
    paid = {h["hour"]: h["delivery"]["settled"] for h in (p or prop_day(value, X))["splits"]["1"]["days"][0]["hourly"] if h["order"]}
    carry, H = 0., {}
    for k, (h, t) in enumerate(paid.items()):
        who, target, a = k % 3, t+carry, (like or rep)/10                                           # each repetition shares the same money out in another way
        z = hour(h, [(who, (1-a)*(target-.1*k)/1.2), (who+1, a*(target-.1*k)/1.2)] if k != 1 else [(who, -target/4.)], shares[k])
        left = max(0., target-z["delivery"]["settled"])
        H[h] = dict(z, baseline=dict(plan=t, carry_in=carry, target=target, settled=z["delivery"]["settled"], carry_out=left, cap_kw=10.))
        carry = left
    return a_day(H, value, dict(rule=rule, rep=rep, basis="settled", plan={str(h): t for h, t in paid.items()}, unspent=carry), X)


def test_a_right_pair_passes_and_its_sums_are_recomputed():
    p, r = prop_day(), rule_day()
    z = M.pair(r, p, "RAND-H", 1, 1250., 5)
    assert abs(z["prop"]-(1.2*3*.9+4*1.5*.8+3.6)) < 1e-9 and abs(z["settled"]+z["unspent"]-z["prop"]) < 1e-9 and .9 < z["ratio"] < 1. and z["hours"] == z["prop_hours"] == 3


def test_every_difference_of_a_pair_is_refused():
    D = lambda r: r["splits"]["1"]["days"][0]
    spoil = {                                                                                             # fault: (which day, how, a word of the refusal)
        "start tree": ("r", lambda r: r["splits"]["1"]["start"]["tree"].append([4, 5]), "start tree"),
        "search of the start": ("r", lambda r: r["splits"]["1"]["start"].update(certified=[True]), "another start"),
        "hours of the start": ("r", lambda r: r["splits"]["1"]["start"].update(hours=96), "other days"),
        "eta": ("r", lambda r: r["splits"]["1"]["penalty"].update(eta=.0600001), "penalties"),
        "eta of other hours in both": ("rp", lambda r: r["splits"]["1"]["penalty"].update(eta_hours=96), "penalties"),
        "code": ("r", lambda r: r["splits"]["1"]["switches"]["code"].update(commit="d2"), "another code"),
        "V of the rule": ("r", lambda r: r["budget"].update(value=5000.), "budgets"),
        "V of both": ("rp", lambda r: r["budget"].update(value=5000.), "budgets"),
        "a daily budget": ("rp", lambda r: r["budget"].update(cap_day=30000.), "budgets"),
        "offers before any order": ("r", lambda r: D(r)["hourly"][0]["delivery"]["offered_up"].update({"2": 1.}), "hour 0"),
        "repetition": ("r", lambda r: r["splits"]["1"]["baseline"].update(rep=2), "RAND-H 2"),
        "committed money as basis": ("r", lambda r: r["splits"]["1"]["baseline"].update(basis="committed"), "planned on"),
        "a target": ("r", lambda r: r["splits"]["1"]["baseline"]["plan"].update({"7": 4.9}), "targets"),
        "a target of another hour": ("r", lambda r: r["splits"]["1"]["baseline"]["plan"].update({"8": r["splits"]["1"]["baseline"]["plan"].pop("7")}), "targets"),
        "PROP's settled money": ("p", lambda p: D(p)["hourly"][20]["delivery"].update(settled=3.5), "settled"),
        "the rule's settled money": ("r", lambda r: D(r)["hourly"][7]["delivery"].update(settled=D(r)["hourly"][7]["delivery"]["settled"]+.01), "settled"),
        "the rule's committed money": ("r", lambda r: D(r)["hourly"][7].update(cost=D(r)["hourly"][7]["cost"]+.01), "committed"),
        "the day's sum": ("r", lambda r: D(r).update(settled=D(r)["settled"]+.01), "the day's settled"),
        "carry into an hour": ("r", lambda r: D(r)["hourly"][7]["baseline"].update(carry_in=0.), "target"),
        "carry out of an hour": ("r", lambda r: D(r)["hourly"][3]["baseline"].update(carry_out=0.), "carry"),
        "the target of an hour": ("r", lambda r: D(r)["hourly"][20]["baseline"].update(target=9.), "target"),
        "the cap": ("r", lambda r: D(r)["hourly"][3]["baseline"].update(cap_kw=12.), "cap"),
        "left unspent": ("r", lambda r: D(r)["targets"]["baseline"].update(unspent=0.), "unspent"),
        "an hour outside PROP's": ("r", lambda r: (D(r)["hourly"].__setitem__(9, hour(9, [(1, .1)], 0.)), D(r).update(cost=D(r)["cost"]+.12)), "outside PROP's hours"),
        "a missing hour": ("r", lambda r: D(r)["hourly"].pop(), "hours 0 to 23"),
        "an order that is not the accepted one": ("r", lambda r: D(r)["hourly"][3]["order"].update({"3": 1.}), "accepted is not the order")}
    for name, (who, change, word) in spoil.items():
        p, r = prop_day(), rule_day()
        for k, d in (("r", r), ("p", p)):
            if k in who:
                change(d)
        got = refused(M.pair, r, p, "RAND-H", 1, 1250., 5)
        assert word in got, (name, got)


def test_more_bought_than_allowed_is_refused():
    r = rule_day()
    d = r["splits"]["1"]["days"][0]["hourly"]
    b = d[3]["baseline"]
    d[3] = dict(hour(3, [(1, 4.)], .1), baseline=b)
    r["splits"]["1"]["days"][0].update(cost=sum(h["cost"] for h in d), settled=sum(h["delivery"]["settled"] for h in d))
    assert "over the target" in refused(M.pair, r, prop_day(), "RAND-H", 1, 1250., 5)
    big = {3: hour(3, [(0, 6.), (1, 6.)])}                                                               # 12 kW, the cap of 52 customers is 10
    p = a_day(big, 1250.)
    t = p["splits"]["1"]["days"][0]["settled"]
    z = dict(hour(3, [(2, 2.5)], 1.), baseline=dict(plan=t, carry_in=0., target=t, settled=3., carry_out=t-3., cap_kw=10.))
    q = a_day({3: z}, 1250., dict(rule="RAND-H", rep=1, basis="settled", plan={"3": t}, unspent=t-3.))
    assert "over the cap" in refused(M.pair, q, p, "RAND-H", 1, 1250., 5)


def test_an_hour_may_settle_more_than_prop_out_of_the_carry_but_the_day_never_runs_ahead():
    p, r = prop_day(), rule_day(shares=(.5, .95, 1.))
    z, own, mine = M.pair(r, p, "RAND-H", 1, 1250., 5), *([h["delivery"]["settled"] for h in d["splits"]["1"]["days"][0]["hourly"]] for d in (p, r))
    assert z["above"] == sum(a > b+.01 for a, b in zip(mine, own)) > 0, "the old words (at most what PROP settled in that hour) would refuse this right day"
    assert all(sum(mine[:k+1]) <= sum(own[:k+1])+1e-9 for k in range(24))


def test_excs_own_problems_are_counted_and_an_unknown_gap_apart():
    p, r = prop_day(), rule_day("EXC", 1)
    log = [h["baseline"] for h in r["splits"]["1"]["days"][0]["hourly"] if h.get("baseline")]
    for b, (status, bound) in zip(log, ((["optimal", "optimal"], [3., 4.]), (["optimal", "time limit"], [3., 4.1]), (["time limit", "time limit"], [None, 5.]))):
        b.update(status=status, obj=[3., 4.], bound=bound)
    z = M.pair(r, p, "EXC", 1, 1250., 5)
    assert (z["problems"], z["stopped"], z["unknown"]) == (6, 3, 1)


def test_an_unknown_gap_is_never_a_number():
    log = lambda status, J, bound: H.hour(dict(open={}, order=None, cost=0., asked=False, solver=dict(status=status, J=J, bound=bound)), None)
    day = [log("optimal", 2., 2.01), log("time limit", 1., 4.), log("time limit", 0., 4.), log("time limit", 0., float("inf")), log("time limit", 1., None), log("5", 0., float("inf"))]
    assert [h["gap"] for h in day] == [.005, .75, 1., None, None, None] and [h["nobound"] for h in day] == [False]*3+[True]*3
    assert H.solver(day) == dict(problems=6, proved=1, known=[.75, 1.], unknown=3, other=1)
    old = [dict(h, gap=1.) if h["nobound"] else h for h in day]                                           # the files made before 2027-01-02
    assert H.solver(old) == H.solver(day), "a 1 that only stood for an unknown gap is not read as 100%"


def archive(root, change=None, cases=("M1_0_s81",)):
    """A small archive: one case, PROP at 1,250 and 5,000 (groups EFV81, PSN81), the two rules of EFMb81. change(folder) spoils it."""
    J = Path(root)/"PIPE"
    world = dict(case=CASE, fields=456, sha256="a")
    put = lambda g, j, r: ((J/g/"jobs"/j).mkdir(parents=True), (J/g/"jobs"/j/"day.jsonl").write_text(json.dumps(r)), (J/g/"jobs"/j/"done.json").write_text("{}"), (J/g/"jobs"/j/"world.json").write_text(json.dumps(world)), (J/g/"PASSED").write_text(""))
    put("EFV81", "PROP_psi1250_M1_0_s81", prop_day())
    put("PSN81", "psi5000_M1_0_s81", prop_day(5000., more=1.5))
    for m, n in (("RAND-H", 5), ("EXC", 1)):
        for k in range(1, n+1):
            put("EFMb81", f"{m}{k}_psi1250_M1_0_s81", rule_day(m, k))
    if change:
        change(J)
    with patch.object(M, "cases", lambda g: set(cases)):                                                    # the small archive's own register
        return M.check(root, ["EFMb81"])


def test_the_groups_check():
    def rewrite(p, f):
        r = json.loads(p.read_text())
        f(r)
        p.write_text(json.dumps(r))
    faults = {
        "no fault": (None, None),
        "a repetition is missing": (lambda J: shutil.rmtree(J/"EFMb81/jobs/RAND-H4_psi1250_M1_0_s81"), "repetitions [1, 2, 3, 5]"),
        "two repetitions are one": (lambda J: rewrite(J/"EFMb81/jobs/RAND-H4_psi1250_M1_0_s81/day.jsonl", lambda r: (r.clear(), r.update(rule_day("RAND-H", 4, like=3)))), "same orders"),
        "other noise": (lambda J: rewrite(J/"EFMb81/jobs/EXC1_psi1250_M1_0_s81/world.json", lambda w: w.update(sha256="b")), "other data or noise"),
        "other noise in PROP's day at another value": (lambda J: rewrite(J/"PSN81/jobs/psi5000_M1_0_s81/world.json", lambda w: w.update(sha256="b")), "other data or noise"),
        "planned from PROP at another value": (lambda J: rewrite(J/"EFMb81/jobs/EXC1_psi1250_M1_0_s81/day.jsonl", lambda r: (r.clear(), r.update(rule_day("EXC", 1, 1250., p=prop_day(5000., more=1.5))))), "targets"),
        "the value of the name": (lambda J: (J/"EFMb81/jobs/EXC1_psi1250_M1_0_s81").rename(J/"EFMb81/jobs/EXC1_psi5000_M1_0_s81"), "its name says"),
        "a value that is not registered": (lambda J: (J/"EFMb81/jobs/EXC1_psi1250_M1_0_s81").rename(J/"EFMb81/jobs/EXC1_psi1251_M1_0_s81"), "not registered"),
        "PROP's row holds another value than its name": (lambda J: rewrite(J/"EFV81/jobs/PROP_psi1250_M1_0_s81/day.jsonl", lambda r: r["budget"].update(value=312.5)), "in the row"),
        "the group has not passed": (lambda J: (J/"EFMb81/PASSED").unlink(), "has not passed")}
    for name, (change, word) in faults.items():
        with tempfile.TemporaryDirectory() as d:
            if word is None:
                out, worlds, used = archive(d)
                assert len(out) == 6 and sum(worlds.values()) == 8 and used == 0
            else:
                got = refused(archive, d, change)
                assert word in got, (name, got)
    with tempfile.TemporaryDirectory() as d:                                                                 # a registered case that is missing everywhere, in PROP's days and in the rules'
        assert "must be ['M1_0_s81', 'M1_1_s81']" in refused(archive, d, None, ("M1_0_s81", "M1_1_s81"))


def test_a_case_or_a_day_that_is_missing_everywhere_is_noticed():
    """The register comes from the protocol, and the validation package compares a group with it."""
    for g in S.EFFECT:
        R = S.registered(g)
        days = [j for j in R if not j.startswith("start")]
        assert len(R) == len(set(R)) and {"_".join(j.split("_")[-3:]) for j in R} == M.cases(g)
        assert len(days) == len(M.cases(g))*sum({"PROP": len(S.EFFECT[g]["value"]), "NOORD": 1, "RAND-H": 5, "EXC": 1}[m] for m in S.EFFECT[g]["methods"]), g
    refused(S.registered, "BMK81")
    all_ = [("EFV81", j, *S.of_job(j), "_".join(j.split("_")[-3:]), dict(splits={"1": dict(hours=144, days=[])}), None) for j in S.registered("EFV81")]
    for there, missing in ((all_, 0), (all_[:-1], 1), ([x for x in all_ if not x[1].endswith("M0_0_s81")], 4)):
        said = []
        with patch.multiple(S, days=lambda runs, groups: iter(there), check_day=lambda *a: dict(settings="adopted", commit="d" * 8, cap=3), check_end=lambda *a: None), patch("builtins.print", lambda *a: said.append(" ".join(map(str, a)))):
            assert S.main("no archive", "EFV81") == bool(missing)
        assert sum(x.count("is missing") for x in said) == missing, said[-1][:300]


def test_the_summary_refuses_a_gap():
    """summary.py, `complete`: a registered day without a record, a record twice, a wrong tree without its score, and a passed group whose records are not given are all refused; a group that has not passed is only named."""
    import summary
    from types import SimpleNamespace
    jobs = S.registered("EFV81")
    def go(change=None):
        with tempfile.TemporaryDirectory() as d:
            D = Path(d)/"PIPE/EFV81"
            for j in jobs:
                (D/"jobs"/j).mkdir(parents=True)
                (D/"jobs"/j/"done.json").write_text("{}")
            (D/"PASSED").write_text("")
            R = [dict(case=f"main_edp_dev_{'_'.join(j.split('_')[2:4])}_n52_s81", method="PROP", point=summary.point(5, S.EFFECT["EFV81"]["value"][j.split("_")[1]]), exact=i > 2) for i, j in enumerate(jobs)]
            less = {(5, r["case"], j): .1 for r, j in zip(R, jobs) if not r["exact"]}
            files = [str(Path(d)/"rec_EFV81.json")]
            if change:
                change(D, R, less, files)
            (Path(d)/"rec_EFV81.json").write_text(json.dumps(dict(records=R, hours=[])))
            with patch.object(S, "EFFECT", {g: S.EFFECT[g] for g in ("EFV81", "EFMc81")}):
                return summary.complete(d, files, SimpleNamespace(less=less))
    assert go() == [["EFV81", 32, 32, 32, 3, 3, "complete"], ["EFMc81", 48, "-", "-", "-", "-", "not finished"]]
    for change in (lambda D, R, less, f: R.pop(), lambda D, R, less, f: R.append(R[0]), lambda D, R, less, f: R.__setitem__(5, R[6]), lambda D, R, less, f: less.pop(next(iter(less))), lambda D, R, less, f: f.clear(),
                   lambda D, R, less, f: f.append(f[0]), lambda D, R, less, f: (D/"jobs"/jobs[4]/"done.json").unlink()):
        refused(go, change)


# ------------------------------------------------------------------ the tables
def reader(R):
    import lib
    r = E.Read.__new__(E.Read)
    r.L, r.seeds, r.R = lib, [81], R
    return r


def records(V0=1250., plan=None, reps=5):
    base = dict(set="M", seed=81, n=52, kept=52, right=52, settled=10., solver={})
    out = []
    for k in range(8):
        c = dict(base, case=f"main_edp_dev_M{k}_0_n52_s81", draw=0, layout=f"M{k}")
        out.append(dict(c, method="PROP", point=V.point(5, V0), settled=10.+k))
        out += [dict(c, method="RAND-H", rep=i, point=V.point(5, V0), settled=9.9+k, plan_cny=10.+k if plan is None else plan) for i in range(1, reps+1)]
    return out


def test_the_tables_pair_a_rule_only_with_the_prop_day_it_was_planned_from():
    assert len(reader(records()).paired(1250., 5, "RAND-H")) == 8
    assert "planned from" in refused(reader(records(plan=12.)).paired, 1250., 5, "RAND-H")
    assert "repetitions" in refused(reader(records(reps=4)).paired, 1250., 5, "RAND-H")
    assert "0 cases" in refused(reader(records(V0=312.5)).paired, 1250., 5, "RAND-H"), "another value's days are not used in its place"
    stored = [dict({k: v for k, v in r.items() if k != "plan_cny"}, **({"spend_ratio": r["settled"]/(r["settled"]+.1)} if r["method"] == "RAND-H" else {})) for r in records()]
    assert len(reader(stored).paired(1250., 5, "RAND-H")) == 8
    stored[1]["spend_ratio"] *= 1.001
    assert "planned from" in refused(reader(stored).paired, 1250., 5, "RAND-H")


def test_the_ratio_of_a_day_is_not_the_ratio_of_a_case():
    P, B = ({"a": dict(settled=10.), "b": dict(settled=20.), "c": dict(settled=0.)}, {"a": dict(all=[dict(settled=s) for s in (9., 10., 10., 10., 10.)]), "b": dict(all=[dict(settled=20.)]*5), "c": dict(all=[dict(settled=0.)]*5)})
    days, case = E.ratios(P, B)
    assert days == {"a": [.9, 1., 1., 1., 1.], "b": [1.]*5} and {c: round(v, 12) for c, v in case.items()} == {"a": .98, "b": 1.}, "one day is below 0.95, no case is; no ratio where PROP spent nothing"


def test_the_gain_after_four_days_is_compared_with_that_after_five_at_the_same_value():
    def days(x, V, none, prop, rule, money):
        out = []
        for k in range(8):
            c = dict(set="M", seed=81, n=52, right=50, solver={}, case=f"main_edp_dev_M{k}_0_n52_s81", draw=0, layout=f"M{k}", exact=True)
            out += [dict(c, method="NOORD", point=f"{x}+1", kept=none, settled=0.), dict(c, method="PROP", point=f"{x}+0", kept=none-1, settled=0.), dict(c, method="PROP", point=V_(x, V), kept=prop, settled=money)]
            out += [dict(c, method=m, rep=i, point=V_(x, V), kept=rule, settled=money, plan_cny=money) for m, n in E.REPS.items() for i in n]
        return out
    V_ = V.point
    r = reader(days(4, 5000., 46, 52, 50, 300.)+days(5, 5000., 49, 51, 50, 200.)+[q for q in days(5, 20000., 0, 52, 50, 500.) if q["method"] != "NOORD" and "+0" not in q["point"]])
    r.text, r.csv, r.own = [], {}, lambda *a: {}
    r.gains((5000.,))
    gain = {t[0].split(": ")[1].split(" less ")[1].split(" x")[0].split(":")[0]: t for t in r.csv["p3_gain"][1:] if "the same" not in t[0]}
    say = lambda t: [float(q.split(" ")[0]) for q in t[1:4]]
    assert say(gain["NOORD"]) == [11.54, 3.85, 7.69] and "larger after four" in gain["NOORD"][4], gain["NOORD"]
    assert say(gain["the start"]) == [13.46, 5.77, 7.69] and say(gain["RAND-H"]) == [3.85, 1.92, 1.92] and say(gain["EXC"]) == [3.85, 1.92, 1.92], gain
    four, five = r.csv["p3_room"][1:]
    assert four[1:4] == ["56", "48", "0"] and five[1:4] == ["32", "24", "8"] and four[5:] == ["300", "50 [50, 50]"] and five[6] == "100 [100, 100]", (four, five)
    assert "planned from" in refused(reader([dict(q, plan_cny=301.) if q["method"] == "EXC" else q for q in r.R]).paired, 5000., 4, "EXC")


def test_the_stored_rule_days_get_their_plan_from_the_same_day_only():
    day = dict(case="c", method="EXC", point="5+1", rep=1, settled=9., kwh_delivered=3., kept=52)
    given = [day, dict(day, method="PROP")]
    assert E.plans(given, [dict(day, spend_ratio=.9)]) == [dict(day, spend_ratio=.9), given[1]]
    for other in ({"settled": 9.1}, {"kept": 51}, {"rep": 2}, {"case": "d"}):
        assert "another one" in refused(E.plans, given, [dict(day, spend_ratio=.9, **other)])


if __name__ == "__main__":
    for name, f in list(globals().items()):
        if re.match("test_", name):
            f()
            print("ok", name)
