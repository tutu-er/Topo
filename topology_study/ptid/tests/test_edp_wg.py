"""P0 track C (D14): the EDP wrapper experiments/node_miqp/diagnostics/edp_wg.py. Importing it changes nothing; the
factory gives make_main's case for every development name and E15's feeder for every EDP name; the registration
refuses hold-out feeders and other values under the new keys; the guard refuses hold-out layouts and seeds above 92
before a case is built; every script's case lookup reaches the factory (spawned workers too); the steps' derivations
and D3's parse; the DUAL check; the command lines as the scripts read them (main_cases run and summary only, x + 0's
registered settings, argparse flags in full and once, day_replay's tokens); the rows' stage and arms; main() refuses
before any script runs, and --no-preflight is the internal preflight call only."""
import json
import subprocess
import sys
from pathlib import Path

import pytest

DIAG = Path(__file__).resolve().parents[2]/"experiments"/"node_miqp"/"diagnostics"
if str(DIAG) not in sys.path:
    sys.path.insert(0, str(DIAG))
import edp_wg as W                                         # noqa: E402
from ptid.cases import edp, edp_feeder as E                # noqa: E402
from ptid.runs import feeder_case as FC, main_cases as mc  # noqa: E402

L8 = ("A1", "A2s2", "A2p", "N0", "M1", "M2s", "M2p", "M0")
HAVE_POOL = Path(edp.OUT).exists()
HAVE_EDP = E.RUN.exists() and E.IEEE.exists()
needs_pool = pytest.mark.skipif(not HAVE_POOL, reason="no EDP dev pool (outputs/) here")
needs_edp = pytest.mark.skipif(not (HAVE_POOL and HAVE_EDP), reason="no EDP feeder data (data/) here")


@pytest.fixture
def installed():
    W.install()
    yield
    W.uninstall()


def test_import_changes_nothing():
    """A fresh process that imports the wrapper has the code branch's make_main, make_feeder and layouts."""
    code = ("import sys; sys.path.insert(0, sys.argv[1]); import edp_wg; "
            "from ptid.runs import main_cases as mc, feeder_case as FC; from ptid.cases import edp_feeder as E; "
            "assert not hasattr(mc.make_main, '__wrapped__') and not hasattr(FC.make_feeder, '__wrapped__'); "
            "assert 'F36' not in FC.LAYOUTS and '37_4' not in E.FEEDERS; print('ok')")
    res = subprocess.run([sys.executable, "-B", "-c", code, str(DIAG)], capture_output=True, text=True, timeout=300)
    assert res.returncode == 0 and res.stdout.strip() == "ok", res.stderr


def test_install_and_uninstall(installed):
    assert mc.make_main.__wrapped__ is mc._edp_wg["make_main"]
    assert FC.LAYOUTS["F36"] == "37_4" and E.FEEDERS["48_4"] == dict(pcc="48", head="48_4")
    W.install()                                             # idempotent
    W.uninstall()
    assert not hasattr(mc.make_main, "__wrapped__") and not hasattr(FC.make_feeder, "__wrapped__")
    W.install()


@needs_pool
def test_the_route_leaves_the_96_development_names_to_make_main(installed, monkeypatch):
    """What the route adds for a development name: the name's parse (pool, layout, draw, seed) round-trips through
    edp_case to the same case, the guard passes it, and make_feeder is never reached (a non-F layout goes to the saved
    make_main, the code branch's function: the equality itself is by construction)."""
    from dataclasses import replace
    original = mc._edp_wg["make_main"]
    assert original.__module__ == mc.__name__ and not hasattr(original, "__wrapped__")   # main_cases' own function
    monkeypatch.setattr(FC, "make_feeder", lambda *a, **k: pytest.fail(f"make_feeder reached for {a}"))
    for seed in range(81, 87):
        for layout in L8:
            for i in range(2):
                f = original(layout, seed, i)
                assert W.parse(f.name) == ("dev", layout, i, seed)
                assert W.edp_case(f.name) == f
                assert mc.make_main(layout, seed, i) == f              # the route, as every script calls it
                assert W.edp_case(f.name, hours=144) == replace(f, hours=144)
                assert W.edp_case(f.name, pf=()) == replace(f, pf=())


@needs_edp
def test_edp_names_rebuild_to_e15_records(installed):
    names = W.edp_names()
    assert len(names) == 16 and set(names) == set(W.RECORDS)
    got = W.check_records()
    assert all(got[x] == W.RECORDS[x][2] for x in names)
    for x in names:
        f = W.edp_case(x)
        assert (f.n, f.start) == W.RECORDS[x][:2] and f.three_phase and f.feeder == W.EDP_LAYOUTS[x.split("_")[3]]
        assert list(mc.main_instances((81,), (x.split("_")[3],), 2, "dev"))[int(x.split("_")[4])] == f


def test_the_registration_refuses_hold_out_feeders_and_other_values(monkeypatch):
    W.uninstall()
    monkeypatch.setattr(E, "FEEDERS", dict(E.FEEDERS))
    monkeypatch.setattr(FC, "LAYOUTS", dict(FC.LAYOUTS))
    E.FEEDERS["37_3"] = dict(pcc="37", head="37_3")          # feeder35, a hold-out feeder
    with pytest.raises(W.Refused, match="hold-out"):
        W.register()
    del E.FEEDERS["37_3"]
    FC.LAYOUTS["F120"] = "51_4"                              # feeder120 under a layout name
    with pytest.raises(W.Refused, match="hold-out"):
        W.register()
    del FC.LAYOUTS["F120"]
    E.FEEDERS["48_3"] = dict(pcc="48", head="48_2")          # a key that exists with another value
    with pytest.raises(W.Refused, match="another value"):
        W.register()
    E.FEEDERS["48_3"] = dict(pcc="48", head="48_3")          # the same value (an E15 sync): accepted
    FC.LAYOUTS["F100"] = "48_3"
    W.register()
    assert all(FC.LAYOUTS[k] == v for k, v in W.EDP_LAYOUTS.items())


@pytest.mark.parametrize("layout,seed,why", [("F35", 81, "hold-out"), ("F130", 81, "hold-out"),
                                             ("F999", 81, "allowed"), ("F397", 93, "above 92"),
                                             ("A1", 94, "above 92"), ("F36", 100, "above 92")])
def test_the_guard_refuses_before_a_case_is_built(installed, monkeypatch, layout, seed, why):
    built = []
    monkeypatch.setattr(mc, "_edp_wg", dict(mc._edp_wg, make_main=lambda *a, **k: built.append(a)))
    with pytest.raises(W.Refused, match=why):
        mc.make_main(layout, seed, 0, "feeder" if layout.startswith("F") else "dev")
    with pytest.raises(W.Refused, match=why):
        W.edp_case(f"main_edp_{'feeder' if layout.startswith('F') else 'dev'}_{layout}_0_n50_s{seed}")
    if layout.startswith("F"):
        with pytest.raises(W.Refused, match=why):
            FC.make_feeder(layout, seed, 0)
    assert not built


@needs_edp
def test_every_case_lookup_reaches_the_factory(installed):
    """day_replay.case, probed_baselines.case (participants_check's), wrong_cert_check.feeder, battery_replay.case and
    leader_fixed's meas build the F case, each with its own lengths and checks."""
    import day_replay
    import leader_fixed
    import participants_check
    import probed_baselines
    import wrong_cert_check
    name = "main_edp_feeder_F36_1_n52_s81"
    f8 = W.edp_case(name)
    assert day_replay.case(dict(feeder=name), 144).hours == 144 and day_replay.case(dict(feeder=name), 144).feeder == "37_4"
    assert probed_baselines.case(name) == f8 and probed_baselines.case(name, 6).hours == 144
    assert participants_check.case(name) == f8
    assert wrong_cert_check.feeder(dict(feeder=name), 6).hours == 144
    from ptid.runs.node_study import feeder_dict
    row = dict(feeder=json.loads(json.dumps(feeder_dict(W.edp_case(name, hours=144)), default=str)))
    assert wrong_cert_check.feeder(row, 8).hours == 144                         # its record check passes
    truth = [list(C) for C in f8.truth()[0]]
    m = leader_fixed.meas(name, truth)
    assert m["kept"] == m["n"] == 52 and m["exact"] == 1
    import battery_replay
    assert battery_replay.case(name).hours == 144


@needs_edp
def test_spawned_workers_get_the_factory(installed):
    from concurrent.futures import ProcessPoolExecutor
    from multiprocessing import get_context
    expr = "__import__('ptid.runs.main_cases', fromlist=['x']).make_main('F101', 81, 1, 'feeder').name"
    with ProcessPoolExecutor(1, mp_context=get_context("spawn"), initializer=W.initializer()) as pool:
        assert pool.submit(eval, expr).result() == "main_edp_feeder_F101_1_n50_s81"
    with ProcessPoolExecutor(1, mp_context=get_context("spawn")) as pool:        # without it: no F101
        with pytest.raises(KeyError):
            pool.submit(eval, expr).result()


def test_pools_get_the_initializer():
    import types
    from concurrent.futures import ProcessPoolExecutor
    m = types.SimpleNamespace(ProcessPoolExecutor=ProcessPoolExecutor)
    W.pools(m)
    assert m.ProcessPoolExecutor.func is ProcessPoolExecutor
    assert m.ProcessPoolExecutor.keywords["initializer"].__module__ == "edp_wg"
    assert m.ProcessPoolExecutor.keywords["initializer"].__name__ == "install"


@pytest.mark.parametrize("text,ok", [("START_CLIMB=0,SWITCH_CLIMB=0", True), ("SWITCH_CLIMB=0,START_CLIMB=0", True),
                                     ("START_CLIMB=0.0,SWITCH_CLIMB=0", True), ("START_CLIMB=0", False),
                                     ("START_CLIMB=0,SWITCH_CLIMB=0,STAKES=0", False),
                                     ("START_CLIMB=1,SWITCH_CLIMB=0", False), ("", False),
                                     ("START_CLIMB=0,START_CLIMB=0,SWITCH_CLIMB=0", False),
                                     ("START_CLIMB,SWITCH_CLIMB=0", False)])
def test_d3_is_exactly_the_two_climbs_off(text, ok):
    if ok:
        assert W.check_d3(text) == {"START_CLIMB": 0., "SWITCH_CLIMB": 0.}
    else:
        with pytest.raises(W.Refused):
            W.check_d3(text)


def rows_file(tmp_path, name, rows):
    p = tmp_path/name
    p.write_text("".join(json.dumps(r)+"\n" for r in rows), encoding="utf-8")
    return str(p)


@pytest.fixture
def track_b_flags(monkeypatch):
    """leader_fixed with track B's decision-9 flags (--whole-tree, --audit), as after the merge, whichever branch."""
    real = W.script_flags
    monkeypatch.setattr(W, "script_flags", lambda cmd: real(cmd) | ({"--whole-tree", "--audit"} if cmd == "dual"
                                                                      else set()))


def test_the_steps_and_their_passive_days(tmp_path, track_b_flags):
    s = "main_edp_feeder_F83_0_n51_s81"
    starts = rows_file(tmp_path, "starts.jsonl", [start_row(s)])
    x5 = rows_file(tmp_path, "x5.jsonl", [x5_row(s)])
    x0 = rows_file(tmp_path, "d6.jsonl", [dict(feeder=dict(name=s, hours=144), arms={})])
    step, X, names, seeds, layouts, extra = W.step_of("mc", ["run", "--loads", "edp", "--layouts", "F397,F83",
                                                             "--days", "6", "--seeds", "81", "--arms", "WG,SB",
                                                             "--limits", "mid"])
    assert (step, X, seeds, layouts, extra["arms"]) == ("x0", 6, {81}, {"F397", "F83"}, "WG,SB")
    assert {k: extra[k] for k in W.X0_SETTINGS} == W.X0_SETTINGS
    step, X, _, seeds, layouts, extra = W.step_of("day", ["starts", "cases:dev:F83,F36:81:2:WG", "o.jsonl", "4", "1",
                                                          "all", "--days", "6"])
    assert (step, X, seeds, layouts, extra["arm"], extra["per_seed"]) == ("start", 5, {81}, {"F83", "F36"}, "WG", 2)
    step, X, names, _, _, extra = W.step_of("day", [starts, "x5.jsonl", "4", "--arm", "VAL0", "1", "all",
                                                    "START_CLIMB=0,SWITCH_CLIMB=0"])
    assert (step, X, names, extra["overrides"], extra["arm"]) == ("day", 5, [s], "START_CLIMB=0,SWITCH_CLIMB=0",
                                                                  "VAL0")
    assert (extra["stage"], extra["refit_arms"], extra["kind"], extra["start_arm"]) == ("start", {"WG"}, "proposed",
                                                                                         "WG")
    step, X, _, _, _, extra = W.step_of("dual", ["end.json", x5, "--dual", "--arms", "D", "--loop-arm", "WG",
                                                 "--certs", "--whole-tree"])
    assert (step, X, extra) == ("end", 5, dict(dual=True, arms="D", loop_arm="WG", certs=True, whole_tree=True,
                                               audit=False, kind="proposed", start_arm="WG", stage="day",
                                               refit_arms={"VAL0"}, start_arms={"WG"}))
    assert W.step_of("wrong", [x0, "--workers", "2"])[:2] == ("x0", 6)
    assert W.step_of("wrong", [x5])[:2] == ("end", 5)
    with pytest.raises(W.Refused):
        W.step_of("wrong", [x0, x5])
    with pytest.raises(W.Refused, match="start rows and probing-day rows"):
        W.step_of("wrong", [starts, x5])
    assert W.step_of("participants", [x5, "--expect", "1"])[:2] == (None, None)
    with pytest.raises(W.Refused, match="hold-out"):
        W.step_of("mc", ["run", "--layouts", "F397,F48", "--days", "8"])
    with pytest.raises(W.Refused):
        W.step_of("mc", ["run", "--layouts", "F397"])                           # no --days
    with pytest.raises(W.Refused, match="--layouts"):
        W.step_of("mc", ["run", "--days", "8", "--limits", "mid"])              # no --layouts


@pytest.mark.parametrize("sub", ["full", "probe", "ladder", "check", "scan", "show", "plot", "hidden-check"])
def test_mc_runs_run_and_summary_only(sub):
    """main_cases' own probing routes (full, probe, ladder) cannot give D3 or D10's eta (ext_spec 1.2(4)): through
    the wrapper only run (x + 0) and summary (reading rows)."""
    with pytest.raises(W.Refused, match="run and summary only"):
        W.step_of("mc", [sub, "--loads", "edp", "--layouts", "F83", "--days", "6"])
    with pytest.raises(W.Refused):
        W.step_of("mc", [])
    assert W.step_of("mc", ["summary", "--out", "rows.jsonl"])[0] is None


@pytest.mark.parametrize("args,why", [
    ([], "registered"),                                                       # --limits absent: main_cases' "short"
    (["--limits", "short"], "registered"), (["--limits", "mid", "--v-noise", "0.5"], "registered"),
    (["--limits", "mid", "--cable-scale", "2"], "registered"), (["--limits", "mid", "--hidden"], "registered"),
    (["--limits", "mid", "--p-s", "0"], "registered"),
    (["--lim", "mid"], "in full"), (["--limits", "mid", "--limits", "short"], "more than once"),
    (["--limits", "mid", "--day", "6"], "in full"), (["--limits", "mid", "--no-such-flag"], "in full")])
def test_x0_takes_main_cases_run_settings_as_registered(args, why):
    base = ["run", "--loads", "edp", "--layouts", "F83", "--per-seed", "2", "--days", "8", "--arms", "WG,SB"]
    with pytest.raises(W.Refused, match=why):
        step, X, _, _, _, extra = W.step_of("mc", base+args)
        W.command_checks(step, extra)


def test_x0_settings_pass_as_registered():
    for limits in (["--limits", "mid"], ["--limits=mid", "--v-noise", "0", "--cable-scale", "1"]):
        step, X, _, _, _, extra = W.step_of("mc", ["run", "--layouts", "F83", "--days", "8", *limits])
        W.command_checks(step, extra)
        assert extra["limits"] == "mid"


def test_the_scripts_flags_are_read_from_their_source():
    assert {"--limits", "--limit", "--days", "--layouts", "--v-noise", "--cable-scale", "--hidden", "--p-s",
            "--per-seed", "--arms", "--out", "--workers"} <= W.script_flags("mc")
    assert {"--dual", "--arms", "--loop-arm", "--certs", "--rows-out", "--workers"} <= W.script_flags("dual")
    assert {"--days", "--arms", "--workers", "--verify"} <= W.script_flags("wrong")
    assert {"--days", "--split", "--out", "--workers"} <= W.script_flags("probed")
    with pytest.raises(W.Refused, match="in full"):
        W.exact_flags("dual", ["end.json", "x5.jsonl", "--loop", "WG"])         # argparse would read --loop-arm


@pytest.mark.parametrize("extra_args,why", [
    (["--arm=VAL0"], "two tokens"), (["--arm", "VAL0", "--days=6"], "two tokens"),
    (["--arm", "VAL0", "--arm", "VAL0"], "once"), (["--arm"], "once"), (["--arm", "--days", "6"], "once"),
    (["--arm", "VAL0", "--random", "plan.jsonl:0"], "no baseline day"),
    (["--arm", "VAL0", "--seeds", "81"], "not a flag")]
    + [(["--arm", "VAL0", "--fill", "repair"], "no baseline day")] * ('"--fill"' in (DIAG/"day_replay.py").read_text(
        encoding="utf-8")))                                     # track A's RAND fill, once merged
def test_the_day_reads_its_flags_as_day_replay_does(tmp_path, extra_args, why):
    """day_replay parses by hand (`"--arm" in argv`): `--arm=VAL0` would pass a parse that reads --x=V, and the day
    would run the start's own arm; the wrapper refuses every token day_replay would not read as the wrapper does."""
    starts = rows_file(tmp_path, "starts.jsonl", [start_row("main_edp_feeder_F83_0_n51_s81")])
    with pytest.raises(W.Refused, match=why):
        W.step_of("day", [starts, "x5.jsonl", "1", "1", "all", "START_CLIMB=0,SWITCH_CLIMB=0", *extra_args])


def test_the_day_flags_known_here():
    src = (DIAG/"day_replay.py").read_text(encoding="utf-8")
    assert set(W.day_flags()) == {x for x in W.DAY_FLAGS if f'"{x}"' in src} >= {"--random", "--days", "--arm"}
    assert {"--baseline", "--basis", "--fill"} <= set(W.DAY_FLAGS)        # track A's (P0), refused on the EDP days
    assert W.positional(["s.jsonl", "o.jsonl", "--fill", "repair", "1", "--basis", "settled", "1", "all"]) == \
        ["s.jsonl", "o.jsonl", "1", "1", "all"]


def test_the_rows_stage_and_arms(tmp_path):
    """Starts are rebuilt under each row's refit_arm and a day replays start rows: x5 rows (refit_arm VAL0, start_arm
    WG) are no WG starts; DUAL, wrong and the transfer cells read VAL0's days on WG's starts."""
    a = "main_edp_feeder_F83_0_n51_s81"
    x5 = rows_file(tmp_path, "x5.jsonl", [x5_row(a)])
    starts = rows_file(tmp_path, "starts.jsonl", [start_row(a)])
    x240 = rows_file(tmp_path, "starts_x240.jsonl", [start_row(a, arm="X240")])
    day = [x5, "o.jsonl", "1", "1", "all", "START_CLIMB=0,SWITCH_CLIMB=0", "--arm", "VAL0"]
    for args, why in ((["starts", x5, "o.jsonl", "1", "1", "all", "--days", "6"], "refit_arm"),
                      (["starts", x240, "o.jsonl", "1", "1", "all", "--days", "6"], "refit_arm"),
                      (day, "start rows"), ([x240, *day[1:]], "start rows")):
        step, X, _, _, _, extra = W.step_of("day", args)
        with pytest.raises(W.Refused, match=why):
            W.command_checks(step, extra)
    step, X, _, _, _, extra = W.step_of("day", ["starts", starts, "o.jsonl", "1", "1", "all", "--days", "6"])
    W.command_checks(step, extra)
    assert (step, X, extra["arm"]) == ("start", 5, "WG")
    W.command_checks(*W.step_of("day", [starts, *day[1:]])[::5])
    step, _, _, _, _, extra = W.step_of("wrong", [starts])
    with pytest.raises(W.Refused, match="probing days' rows"):
        W.command_checks(step, extra)
    for rows in ([x5_row(a, refit_arm="WG")], [x5_row(a, start_arm="X240")]):
        step, _, _, _, _, extra = W.step_of("wrong", [rows_file(tmp_path, "bad.jsonl", rows)])
        with pytest.raises(W.Refused, match="probing days' rows"):
            W.command_checks(step, extra)
    W.command_checks(*W.step_of("wrong", [x5])[::5])
    W.command_checks(*W.step_of("probed", ["run", x5, "--days", "6", "--out", "o.jsonl"])[::5])


def test_edp_seeds_and_layouts(installed):
    with pytest.raises(W.Refused, match="81"):
        W.edp_asserts([], {82}, {"F397"})
    with pytest.raises(W.Refused, match="above"):
        W.edp_asserts([], {93}, {"A1"})
    with pytest.raises(W.Refused, match="hold-out"):
        W.edp_asserts([], {81}, {"F88"})
    with pytest.raises(W.Refused, match="draws"):
        W.edp_asserts([], {81}, {"F397"}, 4)                                    # main_cases' default --per-seed 4
    assert W.edp_asserts([], {81, 82}, {"A1", "M1"}, 4) == []


def test_own_settings(monkeypatch):
    from ptid.method import model
    monkeypatch.setenv("PTID_PENALTY", "p2")
    monkeypatch.setattr(model, "PENALTY", "p2")
    monkeypatch.setattr(model, "ETA_HOURS", None)
    W.own_settings("x0", 8, {})
    with pytest.raises(AssertionError):
        W.own_settings("start", 5, {"arm": "WG"})                               # eta unset on a probing step
    monkeypatch.setattr(model, "ETA_HOURS", 120)
    with pytest.raises(AssertionError):
        W.own_settings("x0", 8, {})
    W.own_settings("start", 5, {"arm": "WG"})
    W.own_settings("day", 5, {"overrides": "START_CLIMB=0,SWITCH_CLIMB=0", "arm": "VAL0", "start_arm": "WG"})
    monkeypatch.setattr(W, "dual_flags", lambda: ())
    W.own_settings("end", 5, {"dual": True, "arms": "D", "loop_arm": "WG", "certs": True})
    with pytest.raises(AssertionError):
        W.own_settings("end", 5, {"dual": True, "arms": "D", "loop_arm": "WG"})                 # no --certs
    with pytest.raises(AssertionError):
        W.own_settings("day", 5, {"overrides": "START_CLIMB=0,SWITCH_CLIMB=0", "arm": "VAL0", "start_arm": "X240"})
    with pytest.raises(AssertionError):
        W.own_settings("start", 5, {"arm": "WG"}, seeds={81, 93})                              # never above 92
    with pytest.raises(W.Refused):
        W.own_settings("day", 5, {"overrides": "START_CLIMB=0", "arm": "VAL0"})
    with pytest.raises(AssertionError):
        W.own_settings("day", 5, {"overrides": "START_CLIMB=0,SWITCH_CLIMB=0", "arm": "VAL"})
    with pytest.raises(AssertionError):
        W.own_settings("day", 4, {"overrides": "START_CLIMB=0,SWITCH_CLIMB=0", "arm": "VAL0"})    # 96 h, not 120
    monkeypatch.setattr(model, "PENALTY", "orig")
    with pytest.raises(AssertionError):
        W.own_settings("start", 5, {"arm": "WG"})


def test_the_dual_check(tmp_path):
    good = dict(a=dict(ok_a=True, err_new=0.004), b=dict(ok_a=True, err_new=0.01))
    p = tmp_path/"end.json"
    p.write_text(json.dumps(good))
    assert W.dual_check([str(p), "--expect", "2"]) == 0
    assert W.dual_check([str(p), "--expect", "3"]) == 1
    p.write_text(json.dumps(dict(good, c=dict(ok_a=False, err_new=0.))))
    assert W.dual_check([str(p)]) == 1
    p.write_text(json.dumps(dict(good, c=dict(ok_a=True, err_new=None))))
    assert W.dual_check([str(p)]) == 1


def test_day_replay_positional_arguments():
    assert W.positional(["r.jsonl", "o.jsonl", "4", "--arm", "VAL0", "1", "all", "X=0", "--days", "6"]) == \
        ["r.jsonl", "o.jsonl", "4", "1", "all", "X=0"]
    assert W.positional(["s.jsonl", "o.jsonl", "4", "--baseline", "EXC:x5.jsonl:0", "--basis", "settled", "1", "all",
                         "START_CLIMB=0,SWITCH_CLIMB=0"]) == ["s.jsonl", "o.jsonl", "4", "1", "all",
                                                             "START_CLIMB=0,SWITCH_CLIMB=0"]   # track A's flags


def start_row(name, noord=False, cap_day=30000., arm="WG"):
    row = dict(feeder=name, refit_arm=arm, budget=dict(homes=12., cap_hour=2000., cap_day=cap_day, value=20000.),
               splits={"1": dict(hours=144, start={})})
    return dict(row, noord=True) if noord else row


def x5_row(name, noord=False, cap_day=30000., refit_arm="VAL0", start_arm="WG"):
    """A probing day's row as day_replay writes it under --arm VAL0 (refit_arm the day's arm, start_arm the start's)."""
    row = dict(start_row(name, noord, cap_day), refit_arm=refit_arm, start_arm=start_arm)
    return dict(row, splits={"1": dict(hours=144, start={}, days=[dict(hourly=[])])})


def test_the_rows_kind_proposed_or_noord():
    a, b = "main_edp_feeder_F83_0_n51_s81", "main_edp_feeder_F36_1_n52_s81"
    assert W.kind_of_rows([start_row(a), start_row(b)]) == ("proposed", "WG")
    assert W.kind_of_rows([start_row(a, True, 0.), start_row(b, True, 0.)]) == ("noord", "WG")
    x5 = dict(start_row(a, True, 0.), refit_arm="VAL0", start_arm="WG")          # a day under --arm VAL0
    assert W.kind_of_rows([x5]) == ("noord", "WG")
    for rows in ([start_row(a), start_row(b, True, 0.)],                         # a mix
                 [start_row(a, True, 30000.)],                                   # NOORD flag, budget not 0
                 [start_row(a, False, 0.)]):                                     # budget 0, not a NOORD copy
        with pytest.raises(W.Refused):
            W.kind_of_rows(rows)


def test_a_step_reads_its_inputs_never_its_output(tmp_path):
    """A resumed step's output exists: the step's rows are its inputs alone (NOORD starts in, proposed rows out)."""
    a = "main_edp_feeder_F83_0_n51_s81"
    starts = rows_file(tmp_path, "starts_noord.jsonl", [start_row(a, True, 0.)])
    out = rows_file(tmp_path, "x5_other.jsonl", [start_row("main_edp_feeder_F34_0_n78_s81")])
    step, X, names, _, layouts, extra = W.step_of("day", [starts, out, "4", "1", "all", "START_CLIMB=0,SWITCH_CLIMB=0",
                                                          "--arm", "VAL0"])
    assert (step, X, names, layouts, extra["kind"], extra["start_arm"]) == ("day", 5, [a], {"F83"}, "noord", "WG")
    step, _, names, _, layouts, _ = W.step_of("mc", ["run", "--layouts", "F83", "--days", "8", "--out", out])
    assert (step, names, layouts) == ("x0", [], {"F83"})
    end_rows = rows_file(tmp_path, "x5.jsonl", [x5_row(a)])
    _, _, names, _, _, extra = W.step_of("dual", ["end.json", end_rows, "--dual", "--rows-out", out])
    assert names == [a] and extra["kind"] == "proposed" and extra["start_arm"] == "WG" and extra["stage"] == "day"
    x5_noord = rows_file(tmp_path, "x5_noord.jsonl", [x5_row(a, True, 0.)])
    step, X, _, _, _, extra = W.step_of("wrong", [x5_noord, "--workers", "1"])
    assert (step, X, extra["kind"], extra["start_arm"]) == ("end", 5, "noord", "WG")
    W.command_checks(step, extra)
    cmd = W.preflight_command(step, X, extra, {81}, {"F83"})
    assert cmd[cmd.index("--kind")+1] == "noord" and cmd[cmd.index("--start-arm")+1] == "WG"


def test_dual_needs_decision_9s_flags_where_leader_fixed_has_them(monkeypatch):
    ok = dict(dual=True, arms="D", loop_arm="WG", certs=True, whole_tree=True, audit=True, start_arm="WG")
    monkeypatch.setattr(W, "dual_flags", lambda: ("whole_tree", "audit"))
    W.command_checks("end", ok)
    for x in ("whole_tree", "audit", "certs"):
        with pytest.raises(AssertionError):
            W.command_checks("end", dict(ok, **{x: False}))
    monkeypatch.setattr(W, "dual_flags", lambda: ())
    W.command_checks("end", dict(ok, whole_tree=False, audit=False))
    src = (DIAG/"leader_fixed.py").read_text(encoding="utf-8")
    monkeypatch.undo()
    assert set(W.dual_flags()) == {x for x in ("whole_tree", "audit") if f'"--{x.replace("_", "-")}"' in src}


def test_the_settings_preflight_command():
    cmd = W.preflight_command("day", 5, dict(overrides="START_CLIMB=0,SWITCH_CLIMB=0", kind="noord", start_arm="WG",
                                             arm="VAL0"), {81}, {"F83", "F36"}, "abc123")
    i = cmd.index("run")
    assert cmd[1:3] == ["-B", str(Path(W.__file__).resolve())] and cmd[3:5] == ["--no-preflight", "run"]
    assert cmd[i+1] == str(W.PREFLIGHT) and cmd[i+2:] == [
        "settings", "--step", "day", "--passive-days", "5", "--seeds", "81", "--layouts", "F36,F83",
        "--overrides", "START_CLIMB=0,SWITCH_CLIMB=0", "--kind", "noord", "--start-arm", "WG", "--commit", "abc123"]
    cmd = W.preflight_command("x0", 8, dict(arms="WG,SB"), {81}, {"F100", "A1"})
    assert cmd[i+2:] == ["settings", "--step", "x0", "--passive-days", "8", "--seeds", "81", "--layouts", "F100",
                         "--arms", "WG,SB"]


@pytest.fixture
def recorder(installed, monkeypatch, tmp_path):
    """main() with its scripts replaced by a recorder, the own settings preflight (track B's file absent), p2 and the
    eta unset: what reaches a script is recorded, a refusal must come before it."""
    from ptid.method import model
    called = []
    monkeypatch.setattr(W, "run_script", lambda cmd, args: called.append((cmd, list(args))) or 0)
    monkeypatch.setattr(W, "run_path", lambda script, args: called.append((script, list(args))) or 0)
    monkeypatch.setattr(W, "PREFLIGHT", tmp_path/"absent_preflight.py")
    monkeypatch.setenv("PTID_PENALTY", "p2")
    monkeypatch.delenv("PTID_ETA_HOURS", raising=False)
    monkeypatch.setattr(model, "PENALTY", "p2")
    monkeypatch.setattr(model, "ETA_HOURS", None)
    return called


def test_main_refuses_before_the_script(recorder, monkeypatch, tmp_path):
    from ptid.method import model
    dev = "main_edp_dev_A1_0_n52_s81"
    starts = rows_file(tmp_path, "starts.jsonl", [start_row(dev)])
    day = ["day", starts, str(tmp_path/"x5.jsonl"), "1", "1", "all", "START_CLIMB=0,SWITCH_CLIMB=0", "--arm", "VAL0"]
    mc_run = ["mc", "run", "--loads", "edp", "--layouts", "A1", "--per-seed", "2", "--days", "8", "--limits", "mid",
              "--arms", "WG,SB", "--out", str(tmp_path/"d8.jsonl")]
    for argv, exc in (
            (["mc", "run", "--loads", "edp", "--layouts", "F35", "--days", "8", "--limits", "mid"], W.Refused),
            ([*mc_run, "--seeds", "93"], W.Refused),                            # never above 92
            ([x for x in mc_run if x not in ("--limits", "mid")], W.Refused),   # main_cases' default limits
            (["mc", "full", "--loads", "edp", "--layouts", "F83", "--days", "6"], W.Refused),
            ([*day[:6], "START_CLIMB=0", *day[7:]], W.Refused),                 # not D3
            ([*day[:7], "--arm=VAL0"], W.Refused),                              # day_replay would not see it
            (day, AssertionError),                                              # eta unset on a probing day
            (["--no-preflight", *mc_run], W.Refused),
            (["--no-preflight", "run", "participants_check.py", starts], W.Refused),
            (["--no-preflight", "run", "--step", "day", str(W.PREFLIGHT), "settings"], W.Refused)):
        with pytest.raises(exc):
            W.main(list(argv))
    assert recorder == []
    monkeypatch.setattr(model, "ETA_HOURS", 120)
    assert W.main(list(day)) == 0 and recorder == [("day", day[1:])]
    monkeypatch.setattr(model, "ETA_HOURS", None)
    assert W.main(list(mc_run)) == 0 and recorder[-1] == ("mc", mc_run[1:])


def test_main_checks_the_commit_before_any_command(recorder, monkeypatch, tmp_path):
    """--commit C: the checkout must be a clean C before anything runs (participants and `run` included, which have
    no settings step)."""
    from ptid.runs import node_study
    head = "0123456789abcdef0123456789abcdef01234567"
    starts = rows_file(tmp_path, "starts.jsonl", [start_row("main_edp_dev_A1_0_n52_s81")])
    for state, commit, ok in ((dict(commit=head, dirty=False), "0123456", True),
                              (dict(commit=head, dirty=True), "0123456", False),
                              (dict(commit=head, dirty=False), "fedcba9", False),
                              (dict(commit=None, dirty=None), "0123456", False)):
        monkeypatch.setattr(node_study, "code_version", lambda state=state: dict(state))
        for argv in (["participants", starts, "--expect", "1"], ["run", "noord_check.py", starts]):
            recorder.clear()
            if ok:
                assert W.main(["--commit", commit, *argv]) == 0 and len(recorder) == 1
            else:
                with pytest.raises(W.Refused, match="--commit"):
                    W.main(["--commit", commit, *argv])
                assert recorder == []


def test_starts_from_rows_without_splits_are_refused(tmp_path):
    """A rows file without probing splits (x + 0 rows) is no start: the starts' arm is read from the rows and must be
    WG, before day_replay would fail on it."""
    x0 = rows_file(tmp_path, "d8.jsonl", [dict(feeder=dict(name="main_edp_dev_A1_0_n52_s81", hours=192),
                                               refit_arm="W2")])
    step, X, _, _, _, extra = W.step_of("day", ["starts", x0, "o.jsonl", "1", "1", "all", "--days", "6"])
    assert (step, X, extra["arm"]) == ("start", 5, "W2")
    with pytest.raises(W.Refused, match="refit_arm"):
        W.command_checks(step, extra)


def test_no_preflight_is_the_preflight_call_only(recorder, monkeypatch, tmp_path):
    fake = tmp_path/"preflight.py"
    fake.write_text("raise SystemExit(0)\n", encoding="utf-8")
    monkeypatch.setattr(W, "PREFLIGHT", fake)
    cmd = W.preflight_command("x0", 8, dict(arms="WG,SB"), {81}, {"F83"})
    assert W.main(cmd[cmd.index("--no-preflight"):]) == 0
    assert recorder == [(str(fake), ["settings", "--step", "x0", "--passive-days", "8", "--seeds", "81", "--layouts",
                                     "F83", "--arms", "WG,SB"])]


@needs_edp
def test_main_checks_the_edp_records_before_the_script(recorder, monkeypatch):
    run = ["mc", "run", "--loads", "edp", "--layouts", "F83", "--per-seed", "2", "--days", "8", "--limits", "mid",
           "--arms", "WG,SB"]
    records = W.RECORDS
    monkeypatch.setattr(W, "RECORDS", dict(records, main_edp_feeder_F83_1_n51_s81=(51, 48, "0"*32)))
    with pytest.raises(W.Refused, match="differ from E15's records"):
        W.main(list(run))
    monkeypatch.setattr(W, "RECORDS", records)
    assert run[6:8] == ["--per-seed", "2"]
    with pytest.raises(W.Refused, match="draws"):
        W.main([*run[:7], "4", *run[8:]])                                      # main_cases' default --per-seed 4
    assert recorder == []
    assert W.main(list(run)) == 0 and recorder == [("mc", run[1:])]
