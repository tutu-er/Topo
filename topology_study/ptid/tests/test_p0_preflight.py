"""P0's common preflight (experiments/node_miqp/diagnostics/preflight.py; D10, the orchestrator's decision 10): a good
synthetic row passes, and each wrong field fails with its own message; the settings checks on this process's modules;
the noise screen's degrees of freedom against model.saturated_sigma2 on a small synthetic case. No case files."""
import copy
import importlib.util
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

from ptid.runs import main_cases as mc

_PATH = Path(__file__).resolve().parents[2]/"experiments"/"node_miqp"/"diagnostics"/"preflight.py"
_SPEC = importlib.util.spec_from_file_location("preflight", _PATH)
pf = importlib.util.module_from_spec(_SPEC)
_SPEC.loader.exec_module(pf)

A = "main_edp_dev_A1_0_n52_s81"
M = "main_edp_dev_M1_0_n52_s81"
CODE = {"commit": "abc1234def", "dirty": False}


def pf_arms():
    return mc.arm_settings(mc.limits("mid"))


def world(version=1, kind="battery"):
    return {"kind": kind, "battery_world": {"version": version}}


def refit(arm):
    return pf.refit_of(arm)


WG_PASS = dict(log=dict(priced=dict(rule="gen"), reselect=2))       # a pass of WG's search (identify.pass_log)


def start_row(name=A, X=5):
    return dict(feeder=name, refit_arm="WG", switches=[],
                budget=dict(homes=12., cap_hour=2000., cap_day=30000., value=20000.),
                splits={"1": dict(start=dict(hours=24*X, penalty=dict(kind="p2", eta_hours=24*X, eta=.25),
                                             end_trace=dict(new=dict(passes=[WG_PASS, WG_PASS]))), days=[],
                                  switches=dict(code=CODE, world=world(), refit=refit("WG")), hours=24*(X+1))})


def day_row(name=A, X=5, kind="proposed"):
    r = start_row(name, X)
    r.update(refit_arm="VAL0", start_arm="WG")
    S = r["splits"]["1"]
    S["switches"] = dict(code=CODE, world=world(), refit=refit("VAL0"))
    S["penalty"] = dict(kind="p2", eta_hours=24*X, eta=.25)
    S["overrides"] = dict(START_CLIMB=0., SWITCH_CLIMB=0., added=[])
    m = name.split("_")[3].startswith("M")
    hourly = [dict(hour=h, order=None, cost=0., **({"delivery": {"soc": {}}} if m else {})) for h in range(24)]
    hourly[3].update(order={"5": .01}, cost=12.5)
    S["days"] = [dict(hourly=hourly, cost=12.5, settled=12.0, targets=dict(asks=1))]
    return r


def x0_arm(arm):
    """An arm's record as main_cases.one writes it (the fields the preflight reads)."""
    st = pf_arms()[arm]
    log = dict(reselect=2 if st.select and st.reselect_every else None,
               **({"priced": dict(rule=st.select_price)} if st.select_price else {}))
    return dict(trace=dict(first=dict(status=2)), passes=[dict(log=log), dict(log=log)],
                wide_searches=dict(miqp=4 if st.wide_node_miqp else 0, greedy=0, skipped=0 if st.wide_node_miqp else 4),
                **({"certified": [True]} if mc.certified_arm(arm, st) else {}))


def x0_row(name=A, X=8, arms=("WG", "WGB")):
    return dict(feeder=dict(name=name, hours=24*X), code=CODE, limits="mid",
                penalty=dict(kind="p2", eta=.2, beta=1., N=1, eta_hours=None),
                arms={a: x0_arm(a) for a in arms})


# ------------------------------------------------------------------ rows mode
def test_good_rows_pass():
    assert pf.check_rows([start_row(A), start_row(M)], "start", 5, expect=2, start_arm="WG", commit="abc1234") == []
    assert pf.check_rows([day_row(A), day_row(M)], "day", 5, expect=2, start_arm="WG") == []
    assert pf.check_rows([x0_row()], "x0", 8, expect=1, arms=["WG", "WGB"]) == []
    assert pf.check_rows([day_row(A, X=4)], "day", 4, start_arm="WG") == []          # 4 + 1: eta 96
    assert pf.check_rows([day_row(A, X=3)], "day", 3, start_arm="WG") == []          # 3 + 1: eta 72


def edit(row, path, value):
    r = copy.deepcopy(row)
    *keys, last = path
    x = r
    for k in keys:
        x = x[k]
    if value is KeyError:
        del x[last]
    else:
        x[last] = value
    return r


S1 = ("splits", "1")
BAD_DAY = [
    ("penalty kind", S1+("penalty", "kind"), "orig", "the day's penalty"),
    ("eta hours (6 + 0 convention)", S1+("penalty", "eta_hours"), 144, "the day's penalty"),
    ("eta not held", S1+("penalty", "eta"), .26, "the day's eta"),
    ("start eta hours", S1+("start", "penalty", "eta_hours"), None, "the start's penalty"),
    ("case hours", S1+("hours",), 168, "the case's"),
    ("start hours", S1+("start", "hours"), 144, "the case's"),
    ("day arm", ("refit_arm",), "VAL", "the day's arm"),
    ("start arm", ("start_arm",), "W2", "the day's arm"),
    ("D3 missing", S1+("overrides",), dict(START_CLIMB=0., added=[]), "overrides"),
    ("an extra override", S1+("overrides",), dict(START_CLIMB=0., SWITCH_CLIMB=0., STAKES=0., added=[]), "overrides"),
    ("an added switch", S1+("overrides",), dict(START_CLIMB=0., SWITCH_CLIMB=0., added=["menus_world"]), "overrides"),
    ("row switches", ("switches",), ["menus_world"], "main_cases switches"),
    ("world kind", S1+("switches", "world"), world(kind="menus"), "world"),
    ("battery version", S1+("switches", "world"), world(version=0), "world"),
    ("budget", ("budget", "value"), 5000., "budget"),
    ("dirty code", S1+("switches", "code"), {"commit": "abc1234def", "dirty": True}, "clean checkout"),
    ("refit settings", S1+("switches", "refit"), refit("X240"), "Algorithm 1's settings"),   # (WG's record = VAL0's)
    ("two days", S1+("days",), [], "probing days"),
]


@pytest.mark.parametrize("what, path, value, msg", BAD_DAY, ids=[x[0] for x in BAD_DAY])
def test_each_wrong_field_of_a_day_row_fails(what, path, value, msg):
    out = pf.check_rows([edit(day_row(A), path, value)], "day", 5, start_arm="WG")
    assert out and any(msg in m for m in out), (what, out)


def test_the_world_of_each_day():
    r = day_row(M)
    for e in r["splits"]["1"]["days"][0]["hourly"][:2]:
        e.pop("delivery")
    assert any("Microgrids" in m for m in pf.check_rows([r], "day", 5, start_arm="WG"))
    r = day_row(A)
    r["splits"]["1"]["days"][0]["hourly"][0]["delivery"] = {"soc": {}}
    assert any("A day delivered by Microgrids" in m for m in pf.check_rows([r], "day", 5, start_arm="WG"))


def test_seeds_holdout_and_counts_are_refused():
    assert any("seed 93" in m for m in pf.check_rows([day_row(A.replace("s81", "s93"))], "day", 5, start_arm="WG"))
    assert any("not 3" in m for m in pf.check_rows([day_row(A), day_row(M)], "day", 5, expect=3, start_arm="WG"))
    assert any("repeated" in m for m in pf.check_rows([day_row(A), day_row(A)], "day", 5, start_arm="WG"))
    held = "main_edp_feeder_FX_0_n52_s81"
    assert pf.check_names([held], layouts={"FX": "37_3"})                      # feeder35's head
    assert not pf.check_names([held], layouts={"FX": "37_4"})                  # F36: retained
    r = x0_row()
    r["feeder"]["feeder"] = "45_8"                                             # feeder88 in a row's feeder record
    assert any("hold-out" in m for m in pf.check_rows([r], "x0", 8))
    assert pf.check_edp_registry({"F36": "37_4"}, {"37_4": dict(head="37_4")}) == []
    assert pf.check_edp_registry({"F48": "39_1"}, {}) and pf.check_edp_registry({}, {"51_4": dict(head="51_4")})
    assert pf.check_edp_registry() == []                                       # this checkout's registries
    assert pf.check_layouts(["F36"], {"F36": "37_4"}) == []
    assert pf.check_layouts(["F35"], {"F35": "37_3"}) and pf.check_layouts(["F99"], {"F36": "37_4"})
    assert pf.check_layouts(["F34", "F95"]) == [] and pf.check_layouts([]) == []
    assert pf.is_m(M) is True and pf.is_m(A) is False and pf.is_m("main_edp_feeder_F34_0_n78_s81") is None


def test_x0_rows():
    good = x0_row()
    assert any("eta_hours None" in m for m in pf.check_rows([edit(good, ("penalty", "eta_hours"), 192)], "x0", 8))
    assert any("not p2" in m for m in pf.check_rows([edit(good, ("penalty", "kind"), "orig")], "x0", 8))
    assert any("hours" in m for m in pf.check_rows([edit(good, ("feeder", "hours"), 144)], "x0", 8))
    assert any("arms" in m for m in pf.check_rows([good], "x0", 8, arms=["WG", "WGB", "W0"]))
    assert any("certificate missing" in m for m in
               pf.check_rows([edit(good, ("arms", "WGB", "certified"), KeyError)], "x0", 8))
    assert any("not registered" in m for m in
               pf.check_rows([edit(x0_row(arms=("SB",)), ("arms", "SB", "certified"), [False])], "x0", 8))
    assert any("first tree" in m for m in pf.check_rows([edit(good, ("arms", "WG", "trace"), {})], "x0", 8))
    assert any("not abc9" in m for m in pf.check_rows([good], "x0", 8, commit="abc9"))


def test_x0_rows_show_each_arms_own_search():
    e2 = x0_row(arms=("WG", "WGB", "W0", "W0N", "SB"))
    assert pf.check_rows([e2], "x0", 8, arms=["WG", "WGB", "W0", "W0N", "SB"]) == []
    W0 = x0_arm("W0")                                       # an arm's record under another arm's name
    for arm, rec, msg in (("WG", W0, "priced Re-selection (select_price 'gen')"),
                          ("WGB", x0_arm("WG"), "node MIQPs at wide nodes"),
                          ("W0", x0_arm("WG"), "which has none"),
                          ("W0N", W0, "select False"),
                          ("W0", x0_arm("W0N"), "reselect_every"),
                          ("WG", dict(x0_arm("WG"), passes=[]), "no pass logged")):
        out = pf.check_rows([edit(e2, ("arms", arm), rec)], "x0", 8)
        assert any(msg in m for m in out), (arm, msg, out)


def test_the_starts_and_day_ends_search():
    W2_PASS = dict(log=dict(reselect=2))                    # W2's (or W0's) pass: no priced record
    r = edit(start_row(), S1+("start", "end_trace", "new", "passes"), [WG_PASS, W2_PASS])
    assert any("the start's search" in m for m in pf.check_rows([r], "start", 5, start_arm="WG"))
    assert pf.check_rows([edit(start_row(), S1+("start", "end_trace"), {})], "start", 5, start_arm="WG")
    assert any("does not (no loop_polish)" in m for m in pf.check_rows([edit(day_row(), S1+("days", 0, "end_trace"),
        dict(new=dict(passes=[WG_PASS])))], "day", 5, start_arm="WG"))     # VAL0's day end logs no pass
    assert pf.check_rows([day_row()], "day", 5, start_arm="WG") == []


def test_kinds():
    r = day_row(A)
    S = r["splits"]["1"]
    assert pf.check_day(A, S, S["days"][0], "proposed") == []
    assert any("NOORD day" in m for m in pf.check_day(A, S, S["days"][0], "noord"))
    no = copy.deepcopy(r)
    d = no["splits"]["1"]["days"][0]
    for e in d["hourly"]:
        e.update(order=None, cost=0.)
    d.update(cost=0., settled=0.)
    no["budget"]["cap_day"] = 0.
    assert pf.check_rows([no], "day", 5, kind="noord", start_arm="WG") == []
    assert any("budget" in m for m in pf.check_rows([no], "day", 5, kind="proposed", start_arm="WG"))
    rand = copy.deepcopy(r)
    rand["splits"]["1"]["baseline"] = dict(rule="RAND-H", rep=2)
    rand["splits"]["1"]["days"][0]["hourly"][3]["baseline"] = dict(target=12.5)
    assert pf.check_rows([rand], "day", 5, kind="rand-h", start_arm="WG") == []
    assert any("rule" in m for m in pf.check_rows([rand], "day", 5, kind="rand-f", start_arm="WG"))
    assert any("repetition" in m for m in pf.check_rows([edit(rand, S1+("baseline", "rule"), "EXC")], "day", 5,
                                                         kind="exc", start_arm="WG"))
    over = edit(rand, S1+("days", 0, "hourly", 3, "baseline", "target"), 12.)
    assert any("above the hour's target" in m for m in pf.check_rows([over], "day", 5, kind="rand-h", start_arm="WG"))
    out_plan = edit(rand, S1+("days", 0, "hourly", 3, "baseline"), KeyError)
    assert any("outside the plan" in m for m in pf.check_rows([out_plan], "day", 5, kind="rand-h", start_arm="WG"))
    assert any("baseline or random" in m for m in pf.check_rows([rand], "day", 5, start_arm="WG"))
    fq = edit(r, S1+("overrides",), dict(START_CLIMB=0., SWITCH_CLIMB=0., FREEZE_QUESTIONS=1., added=[]))
    assert any("rebuilt its questions" in m for m in pf.check_rows([fq], "day", 5, kind="fq", start_arm="WG"))
    assert pf.check_rows([edit(fq, S1+("days", 0, "targets", "asks"), 0)], "day", 5, kind="fq", start_arm="WG") == []
    assert any("overrides" in m for m in pf.check_rows([fq], "day", 5, kind="proposed", start_arm="WG"))
    uw = edit(r, S1+("overrides",), dict(START_CLIMB=0., SWITCH_CLIMB=0., STAKES=0., added=[]))
    assert pf.check_rows([uw], "day", 5, kind="uw", start_arm="WG") == []
    uw["splits"]["1"]["days"][0]["hourly"][3]["weight"] = {"R1": 1.}
    assert any("weighed" in m for m in pf.check_rows([uw], "day", 5, kind="uw", start_arm="WG"))
    psi = edit(r, ("budget", "value"), 80000.)
    assert pf.check_rows([psi], "day", 5, kind="psi", start_arm="WG") == []
    assert pf.check_rows([edit(r, ("budget", "value"), 40000.)], "day", 5, kind="psi", start_arm="WG")


def test_the_dual_end():
    rows = [day_row(A), day_row(M)]
    rec = lambda: dict(penalty=dict(kind="p2", eta=.25), loop_arm="WG",
                       loop_rule=dict(node_gamma=.5, node_price_from=3, K=9, select_price="gen"),
                       p0=dict(whole_tree=True, audit=True), ok_a=True, err_new=0., why={"D": {}},
                       cert_source={"D": dict(logged=False, reason="unmetered-load leaf differs")},
                       outcomes={"D": [{}, {}]}, solve_log={}, node_h={}, audit={})
    end = {A: rec(), M: rec()}
    assert pf.check_end(end, rows, "WG") == []
    for path, value, msg in ((("penalty", "eta"), .25+1e-9, "eta"), (("penalty", "kind"), "orig", "penalty"),
                             (("loop_arm",), "W2", "loop"), (("loop_rule", "select_price"), "", "loop rule"),
                             (("p0", "whole_tree"), False, "whole-tree"), (("ok_a",), False, "check (a)"),
                             (("loop_rule", "node_price_from"), 0, "loop rule"), (("outcomes",), {}, "certificates"),
                             (("cert_source",), {}, "certificates"), (("p0", "audit"), False, "--audit"),
                             (("node_h",), KeyError, "--audit")):
        bad = dict(end, **{M: edit(rec(), path, value)})
        assert any(msg in m for m in pf.check_end(bad, rows, "WG")), path
    assert pf.check_end({A: edit(rec(), ("p0",), KeyError), M: rec()}, rows, "WG", whole_tree=False) == []
    reused = edit(edit(rec(), ("outcomes",), {}), ("cert_source", "D"), dict(logged=True, reason="whole tree"))
    assert pf.check_end({A: reused, M: rec()}, rows, "WG") == []           # the day's certificates, reused
    w0 = edit(edit(rec(), ("loop_arm",), "W0"), ("loop_rule",), dict(node_gamma=0., node_price_from=0, K=9))
    assert pf.check_end({A: w0, M: w0}, rows, "W0") == []                  # no select_price key: ""
    assert any("no DUAL record" in m for m in pf.check_end({A: rec()}, rows, "WG"))
    assert any("not in the rows" in m for m in pf.check_end(dict(end, x=rec()), rows, "WG"))


# ------------------------------------------------------------------ settings mode
def test_env():
    assert pf.check_env("x0", 8, "p2", "p2", None) == []
    assert pf.check_env("day", 5, "p2", "p2", 120) == [] and pf.check_env("end", 4, "p2", "p2", 96) == []
    assert pf.check_env("start", 3, "p2", "p2", 72) == []
    assert pf.check_env("x0", 8, "p2", "p2", 192)                          # x + 0 with eta held: refused
    assert pf.check_env("day", 5, "p2", "p2", None)                        # a probing day without eta: refused
    assert pf.check_env("day", 5, "p2", "p2", 144)
    assert pf.check_env("day", 5, None, "p2", 120) and pf.check_env("day", 5, "p2", "orig", 120)
    assert pf.check_env("dual", 5, "p2", "p2", 120)
    assert pf.check_seeds([81, 92]) == [] and pf.check_seeds([93]) and pf.check_seeds([94]) and pf.check_seeds([100])


def test_registry_and_defaults_of_this_checkout():
    assert pf.check_registry(["WG", "WGB", "W0", "W0N", "SB", "VAL0"]) == []
    assert pf.check_registry(["WGX"]) == ["unknown arm 'WGX'"]
    assert pf.check_day_defaults() == []
    P = SimpleNamespace(START_CLIMB=False, SWITCH_CLIMB=True, SWITCH_MARGIN=4.6, LEAD_MARGIN=4.6, M=4.6, STAKES=True,
                        HALF_GAP=True, ATTACH=True, END_CLIMB=True, STEADY=True, PHI=True, KAPPA_HALF=True,
                        NEW_LINES=True, WEIGHTS="accuracy", PI="decided", DEVICES=0, Z_DAY=0., RANDOM=None)
    assert [m for m in pf.check_day_defaults(P) if "START_CLIMB" in m]
    P.START_CLIMB, P.FREEZE_QUESTIONS = True, True
    assert [m for m in pf.check_day_defaults(P) if "FREEZE_QUESTIONS" in m]
    P.FREEZE_QUESTIONS, P.RANDOM = False, {}
    assert [m for m in pf.check_day_defaults(P) if "RANDOM" in m]


def test_overrides_and_budget():
    P = SimpleNamespace(START_CLIMB=True, SWITCH_CLIMB=True, STAKES=True, FREEZE_QUESTIONS=False)
    d3 = pf.parse_overrides("START_CLIMB=0,SWITCH_CLIMB=0")
    assert pf.check_overrides("day", d3, "proposed", P) == []
    assert pf.check_overrides("day", {"START_CLIMB": 0.}, "proposed", P)
    assert pf.check_overrides("day", dict(d3, STAKES=0.), "uw", P) == []
    assert pf.check_overrides("day", dict(d3, STAKES=0.), "proposed", P)
    assert pf.check_overrides("day", dict(d3, FREEZE_QUESTIONS=1.), "fq", P) == []
    assert pf.check_overrides("day", dict(d3, SWITCH_MARGIN=1e9), "fq", P)      # decision 2: not SWITCH_MARGIN
    assert pf.check_overrides("day", dict(d3, FREEZE_QUESTIONS=1.), "fq", SimpleNamespace(**d3))   # no such switch
    assert pf.check_overrides("start", d3, "proposed", P) and pf.check_overrides("x0", {}, "proposed", P) == []
    assert pf.check_budget((12, 2000, 30000, 20000), "proposed") == []
    assert pf.check_budget((12, 2000, 0, 20000), "noord") == [] and pf.check_budget((12, 2000, 30000, 20000), "noord")
    assert pf.check_budget((12, 2000, 30000, 5000), "psi") == [] and pf.check_budget((12, 2000, 30000, 5000), "exc")


def test_world_after_probe_settings():
    from ptid.runs import households, main_cases as mc, node_probe, node_probe2, probe_cert, probe_order_exact
    saved = (households.WORLD, households.SHARE, node_probe2.ST, node_probe2.CAPS.copy(), node_probe.PS,
             probe_order_exact.HOMES, node_probe2.HOMES)
    try:
        assert pf.check_world((12, 2000, 30000, 20000)) == []
        mc.probe_settings((12, 2000, 30000, 20000), ("menus_world",), "WG")
        assert households.WORLD == "menus"
        assert pf.check_world((12, 2000, 30000, 20000)) == []                 # probe_settings sets the world again
        orig = households.BATTERY_VERSION
        households.BATTERY_VERSION = 2
        try:
            assert any("version" in m for m in pf.check_world((12, 2000, 30000, 20000)))
        finally:
            households.BATTERY_VERSION = orig
    finally:
        (households.WORLD, households.SHARE, node_probe2.ST, caps, node_probe.PS, probe_order_exact.HOMES,
         node_probe2.HOMES) = saved
        node_probe2.CAPS.clear()
        node_probe2.CAPS.update(caps)
    assert probe_cert.RANDOM is None


def test_code_record():
    assert pf.check_code({"commit": "abc1234def", "dirty": False}, "abc1234") == []
    assert pf.check_code({"commit": "abc1234def", "dirty": True})
    assert pf.check_code({"commit": "abc1234def", "dirty": None})
    assert pf.check_code({"commit": "abc1234def", "dirty": False}, "abd")


def test_cli_exit_status(tmp_path, capsys):
    p = tmp_path/"x5.jsonl"
    import json
    p.write_text("\n".join(json.dumps(r) for r in (day_row(A), day_row(M)))+"\n", encoding="utf-8")
    assert pf.main(["rows", str(p), "--step", "day", "--passive-days", "5", "--expect", "2", "--start-arm", "WG"]) == 0
    assert "PREFLIGHT PASSED rows" in capsys.readouterr().out
    assert pf.main(["rows", str(p), "--step", "day", "--passive-days", "4", "--start-arm", "WG"]) == 1
    out = capsys.readouterr().out
    assert "PREFLIGHT FAILED" in out and "PREFLIGHT PASSED" not in out
    assert pf.main(["rows", str(p), "--step", "day", "--passive-days", "5", "--expect", "1", "--only", "M1_0"]) == 0
    assert pf.main(["rows", str(p), "--step", "x0", "--passive-days", "5"]) == 1         # a day row read as x + 0
    assert pf.main(["noise", "--hours", "72", "--names", "main_edp_dev_A2p_0_n74_s81"]) == 0
    assert "undefined at 72 h without the load: 1 of 1" in capsys.readouterr().out
    assert pf.main(["noise", "--hours", "72", "--names", "main_edp_dev_A2p_0_n74_s93"]) == 1     # refused, not built


# ------------------------------------------------------------------ noise (D7)
def test_noise_dof_formula_and_the_dev_sizes():
    assert pf.noise_dof(74, 72) == 0 and pf.first_defined(74) == 77           # A2p, M2p at 3 + 1: undefined to 76 h
    assert pf.noise_dof(74, 96) > 0 and pf.noise_dof(74, 96, load=True) > 0    # 4 + 1: defined
    assert pf.noise_dof(68, 72) == 136 and pf.noise_dof(68, 72, load=True) == 0   # A2s2, M2s: thin, 0 with the load
    assert pf.noise_dof(52, 72) > 0 and pf.noise_dof(55, 72) > 0
    assert pf.n_of("main_edp_dev_A2p_0_n74_s81") == 74


@pytest.mark.parametrize("T, n, defined", [(7, 5, False), (8, 5, True), (6, 5, False)])
def test_noise_dof_matches_the_saturated_fit(T, n, defined):
    from ptid.method.model import saturated_sigma2
    rng = np.random.default_rng(3)
    P, Q, Y = rng.normal(size=(T, n)), rng.normal(size=(T, n)), rng.normal(size=(T, n))
    assert (pf.noise_dof(n, T) > 0) is defined
    if defined:
        assert np.isfinite(saturated_sigma2(P, Q, Y, .5)) and saturated_sigma2(P, Q, Y, .5) > 0
    else:
        with pytest.raises(ZeroDivisionError):
            saturated_sigma2(P, Q, Y, .5)
