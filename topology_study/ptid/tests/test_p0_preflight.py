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


@pytest.fixture(autouse=True)
def no_edp_wrapper(monkeypatch, tmp_path_factory):
    """The tests read the static registries: a checkout's EDP wrapper (track C's edp_wg.py, once merged) is not
    installed into the test process by pf.main (its install() reroutes main_cases.make_main for the whole session);
    test_the_real_edp_wrapper_when_merged installs it on its own, restoring everything."""
    monkeypatch.setattr(pf, "DIAG", str(tmp_path_factory.mktemp("no_edp_wrapper")))


def pf_arms():
    return mc.arm_settings(mc.limits("mid"))


def world(version=2, kind="battery"):
    return {"kind": kind, "battery_world": {"version": version}}


def refit(arm):
    return pf.refit_of(arm)


def cap(version=pf.CAP_VERSION):
    """run_switches' power cap record (probe_cert.CAP_VERSION; rows before CAP have none and ran 1)."""
    return {"version": version, "share": .25}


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
    S["switches"] = dict(code=CODE, world=world(), cap=cap(), refit=refit("VAL0"))
    S["penalty"] = dict(kind="p2", eta_hours=24*X, eta=.25)
    S["overrides"] = dict(START_CLIMB=0., SWITCH_CLIMB=0., added=[])
    m = name.split("_")[3].startswith("M")
    hourly = [dict(hour=h, order=None, cost=0., **({"delivery": {"soc": {}}} if m else {})) for h in range(24)]
    hourly[3].update(order={"5": .01}, cost=12.5)
    S["days"] = [dict(hourly=hourly, cost=12.5, settled=12.0, targets=dict(asks=1))]
    return r


def x0_arm(arm):
    """An arm's record as main_cases.one writes it (the fields the preflight reads), its end steps as one() runs them:
    WG's family finish (no root swap: LAST_FINISH skipped; no polish move at margin inf), WGB none, SB the basic end
    (polish without a root swap, prune, the decided step)."""
    st = pf_arms()[arm]
    log = dict(reselect=2 if st.select and st.reselect_every else None,
               **({"priced": dict(rule=st.select_price)} if st.select_price else {}))
    trace = dict(first=dict(status=2), before_end=[])
    if st.select_loop and st.end_steps:
        trace.update(root_swap=dict(skipped=True, changed=False) if st.wide_node_miqp else None, polish=[],
                     after_end=[])
        if st.end_prune:
            trace.update(prune=[], after_prune=[])
    return dict(trace=trace, passes=[dict(log=log), dict(log=log)], pruned=[], undecided=[],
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
    ("eta not recorded", S1+("penalty", "eta"), None, "eta not recorded"),          # named, not a TypeError
    ("start eta not recorded", S1+("start", "penalty", "eta"), None, "eta not recorded"),
    ("start eta hours", S1+("start", "penalty", "eta_hours"), None, "the start's penalty"),
    ("case hours", S1+("hours",), 168, "the case's"),
    ("start hours", S1+("start", "hours"), 144, "the case's"),
    ("day arm", ("refit_arm",), "VAL", "the day's arm"),
    ("start arm", ("start_arm",), "W2", "the day's arm"),
    ("D3 missing", S1+("overrides",), dict(START_CLIMB=0., added=[]), "overrides"),
    ("an extra override", S1+("overrides",), dict(START_CLIMB=0., SWITCH_CLIMB=0., STAKES=0., added=[]), "overrides"),
    ("an added switch", S1+("overrides",), dict(START_CLIMB=0., SWITCH_CLIMB=0., added=["menus_world"]), "overrides"),
    ("row switches", ("switches",), ["menus_world"], "main_cases switches"),
    ("world kind", S1+("switches", "world"), world(kind="flat"), "world"),       # the first freeze's: refused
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


def test_the_world_kind_of_each_row():
    """D20, decision 10 and OF: "battery" v2 (OF, 2026-12-19: the microgrids' own menus) on M probing days; the reused
    passive starts (and NOORD's copies of them) and A days of the old kind "menus" or of "battery" v1 (D20) stay valid
    (the same homes; a start delivers nothing); an M day of v1, "flat" and a "battery" row of another version never."""
    menus = {"kind": "menus"}
    for name in (A, M):                                         # the reused 5 + 0 starts, both sets
        assert pf.check_rows([edit(start_row(name), S1+("switches", "world"), menus)], "start", 5,
                             start_arm="WG") == [], name
        no = edit(edit(start_row(name), S1+("switches", "world"), menus), ("budget", "cap_day"), 0.)
        assert pf.check_rows([no], "start", 5, kind="noord", start_arm="WG") == [], name    # NOORD's copies
    assert pf.check_rows([edit(day_row(A), S1+("switches", "world"), menus)], "day", 5, start_arm="WG") == []
    out = pf.check_rows([edit(day_row(M), S1+("switches", "world"), menus)], "day", 5, start_arm="WG")
    assert out and all("an M probing day" in m for m in out)
    for bad in (world(kind="flat"), world(version=0), {}):     # {}: no world record, the first freeze's
        for row, step in ((start_row(A), "start"), (start_row(M), "start"), (day_row(A), "day"), (day_row(M), "day")):
            assert any("world" in m for m in pf.check_rows([edit(row, S1+("switches", "world"), bad)], step, 5,
                                                           start_arm="WG")), (bad, step)
    assert pf.check_world_kind("battery", world(), True) == [] and pf.check_world_kind("menus", menus, False) == []
    assert pf.check_world_kind("menus", menus, True)
    for name in (A, M):                                         # D20's battery world v1: starts and A days only
        assert pf.check_rows([edit(start_row(name), S1+("switches", "world"), world(1))], "start", 5,
                             start_arm="WG") == [], name
    assert pf.check_rows([edit(day_row(A), S1+("switches", "world"), world(1))], "day", 5, start_arm="WG") == []
    out = pf.check_rows([edit(day_row(M), S1+("switches", "world"), world(1))], "day", 5, start_arm="WG")
    assert out and all("an M probing day, OF" in m for m in out), out
    assert pf.check_world_kind("battery", world(1), False) == [] and pf.check_world_kind("battery", world(1), True)
    rows = [day_row(A), edit(day_row(A.replace("A1_0", "A1_1")), S1+("switches", "world"), menus), day_row(M)]
    assert pf.world_counts(rows) == "battery:2,menus:1"
    # EDP feeder cases: the own-load layouts and FIEEE have Households, the M twins (F...M) Microgrids
    assert pf.is_m("main_edp_feeder_F34_0_n78_s81") is False and pf.is_m("main_edp_feeder_FIEEE_0_n55_s81") is False
    assert pf.is_m("main_edp_feeder_F397M_0_n68_s81") is True and pf.is_m("other_s81") is None


def test_the_cap_version_of_each_row():
    """CAP (2026-12-19): an M probing day needs the power cap from the passive days (version 2), a NOORD day's too (OF +
    CAP: M days are (battery 2, cap 2)); the reused passive starts and A days (their cap is the passive data's in both
    versions) may be of version 1 (no record). The PASSED line counts the (battery, cap) versions."""
    old = lambda r: edit(r, S1+("switches",), {k: v for k, v in r["splits"]["1"]["switches"].items() if k != "cap"})
    assert pf.check_rows([day_row(M)], "day", 5, start_arm="WG") == []
    out = pf.check_rows([old(day_row(M))], "day", 5, start_arm="WG")
    assert out and all("power cap version 1, not 2 (an M probing day, CAP)" in m for m in out)
    assert any("power cap version 3" in m for m in pf.check_rows([edit(day_row(M), S1+("switches", "cap"), cap(3))],
                                                                  "day", 5, start_arm="WG"))
    assert pf.check_rows([old(day_row(A))], "day", 5, start_arm="WG") == []
    for name in (A, M):
        assert pf.check_rows([old(start_row(name))], "start", 5, start_arm="WG") == [], name
    no = old(day_row(M))
    d = no["splits"]["1"]["days"][0]
    for e in d["hourly"]:
        e.update(order=None, cost=0.)
    d.update(cost=0., settled=0.)
    no["budget"]["cap_day"] = 0.
    out = pf.check_rows([no], "day", 5, kind="noord", start_arm="WG")
    assert out and all("power cap version 1, not 2 (an M probing day, CAP)" in m for m in out), out
    no["splits"]["1"]["switches"]["cap"] = cap()
    assert pf.check_rows([no], "day", 5, kind="noord", start_arm="WG") == []
    assert pf.version_counts([day_row(M), old(day_row(A)), old(start_row(M))]) == "b2/c1:2,b2/c2:1"
    v1 = edit(old(start_row(M)), S1+("switches", "world"), world(1))
    assert pf.version_counts([v1, day_row(A)]) == "b1/c1:1,b2/c2:1"
    assert pf.cap_version({}) == 1 and pf.cap_version({"cap": cap()}) == pf.CAP_VERSION == 2


def v1_noord_row(name=M, version=1, cap_v=1, code=pf.V1_NOORD_COMMIT):
    """A NOORD day of P1.2R's kind: battery world `version`, power cap `cap_v` (1: no cap record), at `code`."""
    r = day_row(name)
    S = r["splits"]["1"]
    d = S["days"][0]
    for e in d["hourly"]:
        e.update(order=None, cost=0.)
    d.update(cost=0., settled=0.)
    r["budget"]["cap_day"] = 0.
    S["switches"]["world"] = world(version)
    S["switches"]["code"] = dict(commit=code, dirty=False)
    if cap_v == 1:
        del S["switches"]["cap"]
    else:
        S["switches"]["cap"] = cap(cap_v)
    return r


def noord_end(rows):
    """DUAL's records for the rows (leader_fixed --dual --loop-arm WG --whole-tree --audit, no --dual-limits)."""
    return {pf.name_of(r): dict(penalty=dict(kind="p2", eta=.25), loop_arm="WG",
                                loop_rule=dict(node_gamma=.5, node_price_from=3, K=9, select_price="gen"),
                                p0=dict(whole_tree=True, audit=True), ok_a=True, err_new=0., why={"D": {}},
                                cert_source={"D": dict(logged=False, reason="meter groupings differ")},
                                outcomes={"D": [{}, {}]}, solve_log={}, node_h={}, audit={}) for r in rows}


def test_the_v1_noord_reuse_exception(tmp_path, capsys, monkeypatch):
    """P1.2M (2026-12-20): the one named exception to the M days' (battery 2, cap 2): rows --v1-noord-reuse reads only
    P1.2R's NOORD M files listed by md5 and name (V1_NOORD_REUSE), and accepts their M days' battery 1 and cap 1 at
    P1.2R's code a6f837c; any other file, kind, world, cap or code is refused, and without the flag the same rows fail
    as before."""
    import json
    # the registry: P1.2R's 12 NOORD M items (4 layouts x 3 seed groups), each day file and its DUAL end, by md5
    assert len(pf.V1_NOORD_REUSE) == 24 and all(len(k) == 32 and int(k, 16) >= 0 for k in pf.V1_NOORD_REUSE)
    assert sorted(pf.V1_NOORD_REUSE.values()) == sorted(f"{p}WGTnoord_{x}_s{g}.{e}" for p, e in (("x5_", "jsonl"),
                                                                                              ("end_", "json"))
                                                        for x in ("M2p", "M2s", "M0", "M1")
                                                        for g in (8182, 8384, 8586))
    assert pf.V1_NOORD_COMMIT.startswith("a6f837c") and len(pf.V1_NOORD_COMMIT) == 40
    # check_rows: the exception's day (battery 1, cap 1) passes only under v1; v2 or a mixed one never does under v1
    v1 = v1_noord_row()
    assert pf.check_rows([v1], "day", 5, kind="noord", start_arm="WG", commit=pf.V1_NOORD_COMMIT, v1=True) == []
    out = pf.check_rows([v1], "day", 5, kind="noord", start_arm="WG")
    assert any("an M probing day, OF" in m for m in out) and any("an M probing day, CAP" in m for m in out)
    for bad in (v1_noord_row(version=2, cap_v=2), v1_noord_row(version=2), v1_noord_row(cap_v=2),
                edit(v1, S1+("switches", "world"), {"kind": "menus"})):
        out = pf.check_rows([bad], "day", 5, kind="noord", start_arm="WG", v1=True)
        assert out and all("--v1-noord-reuse reads P1.2R's NOORD M days" in m for m in out), out
    prop = edit(edit(day_row(M), S1+("switches", "world"), world(1)), S1+("switches", "cap"), KeyError)
    assert any("not kind proposed" in m for m in pf.check_rows([prop], "day", 5, start_arm="WG", v1=True))
    assert any("not 'a6f837cc" in m or "not a6f837c" in m for m in
               pf.check_rows([v1_noord_row(code="abc1234def")], "day", 5, kind="noord", start_arm="WG",
                             commit=pf.V1_NOORD_COMMIT, v1=True))
    assert any("NOORD day" in m for m in pf.check_rows([edit(v1, S1+("days", 0, "settled"), 1.)], "day", 5,
                                                         kind="noord", start_arm="WG", v1=True))   # others stay
    assert pf.check_rows([v1_noord_row(A)], "day", 5, kind="noord", start_arm="WG", v1=True) == []  # A: as ever
    # the command line: only the listed files (md5 and name), with --kind noord --step day --end
    rows = [v1_noord_row(M), v1_noord_row(M.replace("M1_0", "M1_1"))]
    x, e = tmp_path/"x5_WGTnoord_M1_s8182.jsonl", tmp_path/"end_WGTnoord_M1_s8182.json"
    x.write_text("".join(json.dumps(r)+"\n" for r in rows), encoding="utf-8")
    e.write_text(json.dumps(noord_end(rows)), encoding="utf-8")
    base = ["rows", str(x), "--step", "day", "--passive-days", "5", "--expect", "2", "--kind", "noord", "--start-arm",
            "WG", "--end", str(e), "--loop-arm", "WG"]
    assert pf.main(base) == 1 and "an M probing day, OF" in capsys.readouterr().out          # strict without it
    assert pf.main(base+["--v1-noord-reuse"]) == 1
    assert "is not one of P1.2R's NOORD M files listed for P1.2M" in capsys.readouterr().out   # not listed
    md5 = lambda p: __import__("hashlib").md5(p.read_bytes()).hexdigest()
    monkeypatch.setattr(pf, "V1_NOORD_REUSE", {md5(x): x.name, md5(e): e.name})
    assert pf.main(base+["--v1-noord-reuse"]) == 0
    out = capsys.readouterr().out
    assert ("PREFLIGHT PASSED rows x5_WGTnoord_M1_s8182.jsonl step=day passive_days=5 n=2 kind=noord worlds=battery:2 "
            "versions=b1/c1:2 end=end_WGTnoord_M1_s8182.json loop=WG v1_noord_reuse=P1.2M (2 listed files, code "
            "a6f837c)") in out
    assert pf.main(base+["--v1-noord-reuse", "--commit", "a6f837c"]) == 0
    assert pf.main(base+["--v1-noord-reuse", "--commit", "90e65e0"]) == 1
    assert "not --commit 90e65e0" in capsys.readouterr().out
    assert pf.main([b for b in base if b not in ("--end", str(e))]+["--v1-noord-reuse"]) == 1
    assert "--kind noord --step day --end END" in capsys.readouterr().out
    assert pf.main([("proposed" if b == "noord" else b) for b in base]+["--v1-noord-reuse"]) == 1
    capsys.readouterr()
    renamed = tmp_path/"x5_WGTnoord_M1_s8384.jsonl"                                          # the md5, another name
    renamed.write_bytes(x.read_bytes())
    assert pf.main([str(renamed) if b == str(x) else b for b in base]+["--v1-noord-reuse"]) == 1
    assert "x5_WGTnoord_M1_s8384.jsonl (md5" in capsys.readouterr().out
    x.write_text("".join(json.dumps(r)+"\n" for r in rows[:1]), encoding="utf-8")         # an edited file
    assert pf.main([("1" if b == "2" else b) for b in base]+["--v1-noord-reuse"]) == 1
    assert "is not one of P1.2R's NOORD M files" in capsys.readouterr().out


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
    assert pf.is_m(M) is True and pf.is_m(A) is False
    # an EDP layout this process has not registered: its head cannot be read, so the name fails
    out = pf.check_names(["main_edp_feeder_F35_0_n52_s81"])
    assert out and "unknown layout F35" in out[0]
    assert pf.check_names(["main_edp_feeder_F34_0_n78_s81"]) == []
    assert pf.check_step_seeds("x0", []) and pf.check_step_seeds("start", []) and pf.check_step_seeds("x0", [93])
    assert pf.check_step_seeds("x0", [81, 92]) == [] and pf.check_step_seeds("day", []) == []
    assert pf.check_step_seeds("end", []) == [] and pf.check_step_seeds("end", [94])


def test_the_edp_wrapper_registration_is_seen(tmp_path, monkeypatch):
    """A hold-out feeder registered at run time (ext_spec 1.4 (b)) is caught once the preflight has the wrapper
    install its registration: a wrapper that installs at import (ext_spec 1.5) and one that installs only when its
    install() is called (track C's edp_wg: importing changes nothing; once per process); no wrapper: nothing to
    install; a wrapper that fails to import, or refuses in install() (a SystemExit): a failure."""
    import sys
    from ptid.runs import feeder_case
    monkeypatch.setattr(feeder_case, "LAYOUTS", dict(feeder_case.LAYOUTS))
    assert pf.install_edp(str(tmp_path/"none.py"), "none") == []
    name, name2 = "main_edp_feeder_F999_0_n52_s81", "main_edp_feeder_F998_0_n52_s81"
    assert "unknown layout" in pf.check_names([name])[0]
    (tmp_path/"edp_stub_ok.py").write_text("from ptid.runs import feeder_case\nfeeder_case.LAYOUTS['F999'] = '45_8'\n",
                                           encoding="utf-8")
    (tmp_path/"edp_stub_call.py").write_text(
        "CALLS = []\n\ndef install():\n    from ptid.runs import feeder_case\n    if CALLS:\n        return\n"
        "    CALLS.append(1)\n    feeder_case.LAYOUTS['F998'] = '49_8'\n", encoding="utf-8")
    (tmp_path/"edp_stub_bad.py").write_text("raise RuntimeError('no data')\n", encoding="utf-8")
    (tmp_path/"edp_stub_refuses.py").write_text("def install():\n    raise SystemExit('EDP WRAPPER REFUSED: x')\n",
                                                encoding="utf-8")
    try:
        assert pf.install_edp(str(tmp_path/"edp_stub_ok.py"), "edp_stub_ok") == []
        assert any("hold-out" in m for m in pf.check_names([name]))           # feeder88's head, registered at run time
        assert any("F999" in m for m in pf.check_edp_registry())
        assert pf.install_edp(str(tmp_path/"edp_stub_ok.py"), "edp_stub_ok") == []      # imported once
        assert "unknown layout" in pf.check_names([name2])[0]
        assert pf.install_edp(str(tmp_path/"edp_stub_call.py"), "edp_stub_call") == []  # install() called
        assert any("hold-out" in m for m in pf.check_names([name2]))         # feeder108's head
        assert pf.install_edp(str(tmp_path/"edp_stub_call.py"), "edp_stub_call") == []  # installs once per process
        assert sys.modules["edp_stub_call"].CALLS == [1]
        out = pf.install_edp(str(tmp_path/"edp_stub_bad.py"), "edp_stub_bad")
        assert out and "did not install" in out[0] and "no data" in out[0]
        out = pf.install_edp(str(tmp_path/"edp_stub_refuses.py"), "edp_stub_refuses")
        assert out and "did not install" in out[0] and "REFUSED" in out[0]
    finally:
        for k in ("edp_stub_ok", "edp_stub_call", "edp_stub_bad", "edp_stub_refuses"):
            sys.modules.pop(k, None)
        while str(tmp_path) in sys.path:
            sys.path.remove(str(tmp_path))


def test_the_real_edp_wrapper_when_merged(monkeypatch):
    """Once track C's diagnostics/edp_wg.py is in the checkout: the preflight installs its runtime layouts (F36, F100,
    F101), none a hold-out feeder, and their case names pass; skipped without it. The registries, make_main and
    make_feeder are restored afterwards."""
    import sys
    path = _PATH.parent/"edp_wg.py"
    if not path.exists():
        pytest.skip("no EDP wrapper in this checkout (track C's edp_wg.py)")
    from ptid.cases import edp_feeder
    from ptid.runs import feeder_case
    monkeypatch.setattr(feeder_case, "LAYOUTS", dict(feeder_case.LAYOUTS))
    monkeypatch.setattr(edp_feeder, "FEEDERS", copy.deepcopy(edp_feeder.FEEDERS))
    monkeypatch.setattr(mc, "make_main", mc.make_main)
    monkeypatch.setattr(feeder_case, "make_feeder", feeder_case.make_feeder)
    monkeypatch.setattr(mc, "_edp_wg", None, raising=False)
    had = "edp_wg" in sys.modules
    try:
        before = pf.check_names(["main_edp_feeder_F36_0_n0_s81"])  # F36 stays registered after an earlier
        assert "F36" in feeder_case.LAYOUTS or "unknown layout" in before[0]  # test's install (edp_wg.uninstall)
        assert pf.install_edp(str(path), "edp_wg") == []
        assert {"F36", "F100", "F101"} <= set(feeder_case.LAYOUTS)
        assert pf.check_edp_registry() == []
        assert pf.check_names([f"main_edp_feeder_{x}_0_n0_s81" for x in ("F36", "F100", "F101", "F397")]) == []
    finally:
        if not had:
            sys.modules.pop("edp_wg", None)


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


def test_x0_rows_show_each_arms_own_end_steps():
    """D5's dependent end steps, every row: WGB logs none, WG's family skips the root swap and moves no meter at margin
    inf, prune and the decided step only where one() runs them (SB: the basic end)."""
    e2 = x0_row(arms=("WG", "WGB", "W0", "W0N", "SB"))
    assert pf.check_rows([e2], "x0", 8, arms=["WG", "WGB", "W0", "W0N", "SB"]) == []
    T = ("arms",)
    for arm, path, value, msg in (
            ("WGB", ("trace", "root_swap"), dict(skipped=False), "end steps logged"),
            ("WGB", ("trace", "polish"), [dict(meter=3)], "end steps logged"),
            ("WG", ("trace", "root_swap"), dict(skipped=False, changed=True), "a root swap ran"),
            ("W0N", ("trace", "polish"), [dict(meter=3)], "end polish moves at margin inf"),
            ("W0", ("trace", "root_swap"), KeyError, "no end-step record"),
            ("WG", ("trace", "prune"), [], "prune ran"),
            ("WGB", ("pruned",), [[1, 2]], "prune ran"),
            ("W0", ("undecided",), [dict(line=[1, 2], rise=1.)], "the decided step ran"),
            ("SB", ("trace", "root_swap"), dict(skipped=True), "the basic end")):
        out = pf.check_rows([edit(e2, T+(arm,)+path, value)], "x0", 8)
        assert any(msg in m and f" {arm}: " in m for m in out), (arm, path, out)
    sb = edit(e2, T+("SB", "undecided"), [dict(line=[1, 2], rise=1.)])      # SB runs the decided step and prune
    assert pf.check_rows([edit(sb, T+("SB", "pruned"), [[1, 2]])], "x0", 8) == []
    # every arm's tree laminar (WGB skips finish, whose check refuses a crossing tree): nested or disjoint lines pass
    assert pf.check_rows([edit(e2, T+("WGB", "tree"), [[0, 1], [0, 1, 2], [3, 4]])], "x0", 8) == []
    out = pf.check_rows([edit(e2, T+("WGB", "tree"), [[0, 1], [1, 2]])], "x0", 8)
    assert len(out) == 1 and "WGB: a crossing tree" in out[0]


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
    rand["splits"]["1"]["baseline"] = dict(rule="RAND-H", rep=2, fill="repair")       # the registered fill (A2)
    rand["splits"]["1"]["days"][0]["hourly"][3]["baseline"] = dict(target=12.5)
    assert pf.check_rows([rand], "day", 5, kind="rand-h", start_arm="WG") == []
    largest = edit(rand, S1+("baseline", "fill"), "largest")                           # the labelled comparison:
    assert any("give --fill largest" in m for m in pf.check_rows([largest], "day", 5, kind="rand-h", start_arm="WG"))
    assert pf.check_rows([largest], "day", 5, kind="rand-h", start_arm="WG", fill="largest") == []    # only if flagged
    assert any("not 'largest'" in m for m in pf.check_rows([rand], "day", 5, kind="rand-h", start_arm="WG",
                                                              fill="largest"))
    assert any("fill None" in m for m in pf.check_rows([edit(rand, S1+("baseline", "fill"), KeyError)], "day", 5,
                                                         kind="rand-h", start_arm="WG"))
    logged = edit(rand, S1+("days", 0, "targets", "baseline"), dict(fill="largest"))
    assert any("targets record the fill" in m for m in pf.check_rows([logged], "day", 5, kind="rand-h", start_arm="WG"))
    assert any("EXC has none" in m for m in pf.check_rows([edit(rand, S1+("baseline",), dict(rule="EXC", rep=1,
                                                                                            fill="repair"))],
                                                           "day", 5, kind="exc", start_arm="WG"))
    assert any("rule" in m for m in pf.check_rows([rand], "day", 5, kind="rand-f", start_arm="WG"))
    assert any("repetition" in m for m in pf.check_rows([edit(edit(rand, S1+("baseline", "rule"), "EXC"),
                                                              S1+("baseline", "fill"), KeyError)], "day", 5,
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
    assert pf.check_end(end, rows, "WG") == [] and pf.check_end(end, rows) == []      # WG: the default loop
    # B1: VAL0's loop (leader_fixed without --loop-arm: loop_arm None, VAL0's rule) fails unless asked for
    val0 = mc.arm_settings(mc.limits("mid"))["VAL0"]
    v = edit(edit(rec(), ("loop_arm",), None), ("loop_rule",),
             dict(node_gamma=val0.node_gamma, node_price_from=val0.node_price_from, K=val0.K))
    out = pf.check_end({A: v, M: v}, rows)
    assert out and any("VAL0's loop" in m for m in out)
    assert pf.check_end({A: v, M: v}, rows, None) == []                     # --allow-val0-loop (ends before P0)
    assert any("loop" in m for m in pf.check_end(end, rows, None))          # ... and then a WG loop fails
    assert pf.check_end(end, rows, "WGX")[0] == "unknown loop arm 'WGX'"
    for path, value, msg in ((("penalty", "eta"), .25+1e-9, "eta"), (("penalty", "kind"), "orig", "penalty"),
                             (("loop_arm",), "W2", "loop"), (("loop_rule", "select_price"), "", "loop rule"),
                             (("p0", "whole_tree"), False, "whole-tree"), (("ok_a",), False, "check (a)"),
                             (("loop_rule", "node_price_from"), 0, "loop rule"), (("outcomes",), {}, "certificates"),
                             (("cert_source",), {}, "certificates"), (("p0", "audit"), False, "--audit"),
                             (("node_h",), KeyError, "--audit")):
        bad = dict(end, **{M: edit(rec(), path, value)})
        assert any(msg in m for m in pf.check_end(bad, rows, "WG")), path
    assert pf.check_end({A: edit(rec(), ("p0",), KeyError), M: rec()}, rows, "WG", whole_tree=False) == []
    full = dict(false_cabinets=1, full_wrong=0, full=[])
    reused = edit(edit(rec(), ("outcomes",), {}), ("cert_source", "D"), dict(logged=True, reason="whole tree",
                                                                               full=full))
    assert pf.check_end({A: reused, M: rec()}, rows, "WG") == []           # the day's certificates, reused
    unchecked = edit(reused, ("cert_source", "D", "full"), KeyError)       # B7: no full check of the reused tree
    assert any("full false-certificate check" in m for m in pf.check_end({A: unchecked, M: rec()}, rows, "WG"))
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
    from ptid.runs import probe_cert
    P = SimpleNamespace(START_CLIMB=False, SWITCH_CLIMB=True, SWITCH_MARGIN=4.6, LEAD_MARGIN=4.6, M=4.6, STAKES=True,
                        ATTACH=True, END_CLIMB=True, STEADY=True, NEW_LINES=True, RANDOM=None,
                        question_weights=probe_cert.question_weights, target=probe_cert.target,
                        PLACE_MARGIN=probe_cert.PLACE_MARGIN)
    assert [m for m in pf.check_day_defaults(P) if "START_CLIMB" in m] == pf.check_day_defaults(P)
    P.START_CLIMB = True
    assert pf.check_day_defaults(P) == []
    stale = SimpleNamespace(**vars(P), HALF_GAP=True)                   # a checkout before OF (2026-12-19)
    assert [m for m in pf.check_day_defaults(stale) if "are gone" in m] == pf.check_day_defaults(stale) != []
    for name in ("Z_DAY", "KAPPA", "passive_rate", "margin", "SAMPLE_HOURS"):     # a checkout before OF C1b
        rate = SimpleNamespace(**vars(P), **{name: 0.})
        assert [m for m in pf.check_day_defaults(rate) if "passive rate" in m] == pf.check_day_defaults(rate) != []
    first = SimpleNamespace(**dict(vars(P), question_weights=lambda H, lead, delta: dict.fromkeys(delta, 1.)))
    assert [m for m in pf.check_day_defaults(first) if "HG-W" in m] == pf.check_day_defaults(first) != []
    P.FREEZE_QUESTIONS = True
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
        households.BATTERY_VERSION = 1                                     # D20's, before OF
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
    import json
    p = tmp_path/"x5.jsonl"
    p.write_text("\n".join(json.dumps(r) for r in (day_row(A), day_row(M)))+"\n", encoding="utf-8")
    assert pf.main(["rows", str(p), "--step", "day", "--passive-days", "5", "--expect", "2", "--start-arm", "WG"]) == 0
    out = capsys.readouterr().out
    assert "PREFLIGHT PASSED rows" in out and "worlds=battery:2" in out
    assert pf.main(["rows", str(p), "--step", "day", "--passive-days", "4", "--expect", "2", "--start-arm", "WG"]) == 1
    out = capsys.readouterr().out
    assert "PREFLIGHT FAILED" in out and "PREFLIGHT PASSED" not in out
    assert pf.main(["rows", str(p), "--step", "day", "--passive-days", "5", "--expect", "1", "--only", "M1_0"]) == 0
    assert pf.main(["rows", str(p), "--step", "x0", "--passive-days", "5", "--expect", "2",
                    "--arms", "WG"]) == 1                                                  # a day row read as x + 0
    with pytest.raises(SystemExit):                                                       # --expect is required
        pf.main(["rows", str(p), "--step", "day", "--passive-days", "5", "--start-arm", "WG"])
    capsys.readouterr()
    q = tmp_path/"x0.jsonl"
    q.write_text(json.dumps(x0_row())+"\n", encoding="utf-8")
    assert pf.main(["rows", str(q), "--step", "x0", "--passive-days", "8", "--expect", "1", "--arms", "WG,WGB"]) == 0
    assert pf.main(["rows", str(q), "--step", "x0", "--passive-days", "8", "--expect", "1"]) == 1     # no --arms
    assert "give --arms" in capsys.readouterr().out
    assert pf.main(["rows", str(p), "--step", "day", "--passive-days", "5", "--expect", "2",
                    "--allow-val0-loop"]) == 1                                             # without --end
    e = tmp_path/"end.json"
    v = mc.arm_settings(mc.limits("mid"))["VAL0"]
    rec = dict(penalty=dict(kind="p2", eta=.25), loop_arm=None,
               loop_rule=dict(node_gamma=v.node_gamma, node_price_from=v.node_price_from, K=v.K),
               p0=dict(whole_tree=True, audit=True), ok_a=True, why={"D": {}}, outcomes={"D": [{}, {}]},
               cert_source={"D": dict(logged=False, reason="meter groupings differ")}, solve_log={}, node_h={},
               audit={})
    e.write_text(json.dumps({A: rec, M: rec}), encoding="utf-8")
    capsys.readouterr()
    assert pf.main(["rows", str(p), "--step", "day", "--passive-days", "5", "--expect", "2", "--end", str(e)]) == 1
    assert "VAL0's loop" in capsys.readouterr().out                                       # B1: WG by default
    assert pf.main(["rows", str(p), "--step", "day", "--passive-days", "5", "--expect", "2", "--end", str(e),
                    "--allow-val0-loop"]) == 0
    assert "loop=VAL0" in capsys.readouterr().out
    assert pf.main(["noise", "--hours", "72", "--names", "main_edp_dev_A2p_0_n74_s81"]) == 0
    assert "undefined at 72 h without the load: 1 of 1" in capsys.readouterr().out
    assert pf.main(["noise", "--hours", "72", "--names", "main_edp_dev_A2p_0_n74_s93"]) == 1     # refused, not built


def test_rand_fill_on_the_command_line(tmp_path, capsys):
    """A2 (the main session, before any row): rows --kind rand-h / rand-f require the registered fill "repair"; a
    "largest" row (the labelled spend comparison) passes only with --fill largest, which names it in the PASSED line;
    --fill largest reads RAND rows only."""
    import json
    p = tmp_path/"x5_rand.jsonl"

    def write(fill, kind="rand-h"):
        r = day_row(A)
        if kind != "proposed":
            r["splits"]["1"]["baseline"] = dict(rule=pf.BASELINE_RULE[kind], rep=1, fill=fill)
            r["splits"]["1"]["days"][0]["hourly"][3]["baseline"] = dict(target=12.5)
        p.write_text(json.dumps(r)+"\n", encoding="utf-8")
    base = ["rows", str(p), "--step", "day", "--passive-days", "5", "--expect", "1", "--start-arm", "WG"]
    assert pf.FILL == "repair" and pf.FILLS == ("repair", "largest")
    write("largest")
    assert pf.main(base+["--kind", "rand-h"]) == 1 and "give --fill largest" in capsys.readouterr().out
    assert pf.main(base+["--kind", "rand-h", "--fill", "largest"]) == 0
    assert "kind=rand-h worlds=battery:1 versions=b2/c2:1 fill=largest (the labelled spend comparison)" in \
        capsys.readouterr().out
    write("repair", "rand-f")
    assert pf.main(base+["--kind", "rand-f"]) == 0
    out = capsys.readouterr().out
    assert "kind=rand-f worlds=battery:1 versions=b2/c2:1 fill=repair" in out and "labelled" not in out
    assert pf.main(base+["--kind", "rand-f", "--fill", "largest"]) == 1 and "not 'largest'" in capsys.readouterr().out
    write(None, "proposed")
    assert pf.main(base) == 0 and "fill=" not in capsys.readouterr().out
    assert pf.main(base+["--fill", "largest"]) == 1 and "reads RAND-H / RAND-F rows" in capsys.readouterr().out
    with pytest.raises(SystemExit):
        pf.main(base+["--kind", "rand-h", "--fill", "biggest"])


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
