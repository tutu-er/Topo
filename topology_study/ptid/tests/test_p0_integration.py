"""P0's tracks where they meet (the merge of tracks A, B and C, 2026-12-18): track A's baselines and controls
(day_replay --baseline, noord_starts.py, FREEZE_QUESTIONS) pass track B's common preflight (diagnostics/preflight.py)
in both its modes, settings for every P0 kind and rows for NOORD's start copies; track C's EDP wrapper (edp_wg.py)
reads track A's NOORD copies as NOORD rows, demands track B's DUAL flags and runs track B's settings preflight with
the arguments that preflight accepts; the names the three tracks share agree (rules, repetitions, kinds, flags).
No case is built and nothing is solved; the EDP wrapper is never installed into this process."""
import argparse
import copy
import importlib.util
import inspect
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest

from ptid.method import model
from ptid.runs import households, main_cases as mc, node_probe, node_probe2, probe_cert as P, probe_order_exact

DIAG = Path(__file__).resolve().parents[2]/"experiments"/"node_miqp"/"diagnostics"
D3 = "START_CLIMB=0,SWITCH_CLIMB=0"
A = "main_edp_dev_A1_0_n52_s81"
M = "main_edp_dev_M1_0_n52_s81"
CODE = {"commit": "abc1234def", "dirty": False}


def diagnostic(name):
    """A diagnostics module under a name of its own (the folder on the path, as the scripts run); not registered as
    the script's own name, so other tests' copies stay as they are."""
    if str(DIAG) not in sys.path:
        sys.path.insert(0, str(DIAG))
    spec = importlib.util.spec_from_file_location(f"p0_integration_{name}", DIAG/f"{name}.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


pf = diagnostic("preflight")
dr = diagnostic("day_replay")
ns = diagnostic("noord_starts")
W = diagnostic("edp_wg")


@pytest.fixture
def held(monkeypatch, tmp_path):
    """The settings preflight sets this process's probing switches (main_cases.probe_settings): every plain module
    value of the probing modules is restored afterwards; the EDP wrapper is not installed (pf.DIAG without it)."""
    monkeypatch.setattr(pf, "DIAG", str(tmp_path))
    mods = (households, node_probe, node_probe2, P, probe_order_exact)
    saved = [(m, {k: copy.copy(v) if isinstance(v, (dict, list, set)) else v for k, v in vars(m).items()
                  if not k.startswith("__") and not callable(v) and not inspect.ismodule(v)}) for m in mods]
    yield
    for m, values in saved:
        for k, v in values.items():
            now = getattr(m, k, None)
            if isinstance(v, dict) and isinstance(now, dict) and now is not v:
                now.clear()
                now.update(v)
            else:
                setattr(m, k, v)


def eta(monkeypatch, hours):
    """The day's environment as the steps run it: PTID_PENALTY p2, PTID_ETA_HOURS (None: unset)."""
    monkeypatch.setenv("PTID_PENALTY", "p2")
    monkeypatch.setattr(model, "PENALTY", "p2")
    monkeypatch.setattr(model, "ETA_HOURS", hours)


# ------------------------------------------------------------------ the shared names
def test_the_names_the_tracks_share_agree():
    assert set(pf.BASELINE_RULE.values()) == set(dr.BASELINES)            # RAND-H, RAND-F, EXC
    assert [dr.reps_of(r) for r in ("RAND-H", "RAND-F", "EXC")] == [[1, 2, 3, 4, 5], [1, 2], [1]]   # preflight: EXC 1
    assert {k for k, v in pf.KIND_OVERRIDES.items()} <= set(pf.KINDS)
    assert all(hasattr(P, name) for over in pf.KIND_OVERRIDES.values() for name in over)    # FQ: FREEZE_QUESTIONS
    assert P.FREEZE_QUESTIONS is False and P.RANDOM is None
    assert pf.FILLS == P.FILLS and pf.FILL == P.FILLS[0] == "repair"        # A2: the registered fill, in both tracks
    assert W.day_flags() == W.DAY_FLAGS                                    # every valued flag day_replay reads
    assert W.dual_flags() == ("whole_tree", "audit")                       # decision 9: the EDP DUAL must give both
    assert W.D3 == pf.D3 and W.MAX_SEED == pf.MAX_SEED == ns.MAX_SEED == 92
    assert set(W.HOLD_OUT.values()) == pf.holdout_heads() and set(W.HOLD_OUT) == set(pf.EDP_HOLDOUT)
    assert W.PREFLIGHT.resolve() == (DIAG/"preflight.py").resolve()        # the wrapper finds track B's preflight
    a = mc.arm_settings(mc.limits("mid"))
    assert {"WG", "WGB", "W0", "W0N", "VAL0", "SB"} <= set(a) and pf.check_registry(["WG", "WGB", "W0", "W0N"]) == []


# ------------------------------------------------------------------ settings mode for every P0 kind
OVERRIDES = {"proposed": D3, "noord": D3, "rand-h": D3, "rand-f": D3, "exc": D3, "fq": D3+",FREEZE_QUESTIONS=1",
             "uw": D3+",STAKES=0"}


@pytest.mark.parametrize("kind", sorted(OVERRIDES))
def test_every_kinds_day_passes_the_settings_preflight(held, monkeypatch, capsys, kind):
    """Track A's day of each kind, with the overrides its smoke and P1 give (D3 and the kind's own), passes track B's
    settings preflight at 5 + 1 (eta 120); its overrides fail every other kind's that differs."""
    eta(monkeypatch, 120)
    argv = ["settings", "--step", "day", "--passive-days", "5", "--seeds", "81", "--overrides", OVERRIDES[kind],
            "--kind", kind]
    assert pf.main(argv) == 0, capsys.readouterr().out
    assert (f"PREFLIGHT PASSED settings step=day passive_days=5 penalty=p2 eta_hours=120 world=battery v2 cap v2 "
            f"kind={kind}") in capsys.readouterr().out
    other = "proposed" if kind in ("fq", "uw") else "fq"
    assert pf.main(argv[:-1]+[other]) == 1
    assert "overrides" in capsys.readouterr().out


def test_the_dual_end_and_the_starts_pass_the_settings_preflight(held, monkeypatch, capsys):
    eta(monkeypatch, 120)
    for argv in (["--step", "end", "--kind", "noord"], ["--step", "end", "--kind", "rand-h"],
                 ["--step", "start", "--seeds", "81"]):
        assert pf.main(["settings", "--passive-days", "5", *argv]) == 0, capsys.readouterr().out
    eta(monkeypatch, None)
    assert pf.main(["settings", "--step", "x0", "--passive-days", "8", "--seeds", "81", "--arms", "WG,WGB,W0,W0N"]) == 0
    assert "arms=WG,WGB,W0,W0N" in capsys.readouterr().out


# ------------------------------------------------------------------ NOORD's copies: preflight rows and the wrapper
def start_row(name):
    """A WG start row as day_replay writes it (the fields the preflight's start check reads)."""
    passes = [dict(log=dict(priced=dict(rule="gen"), reselect=2))]*2
    return dict(feeder=name, refit_arm="WG", switches=[],
                budget=dict(homes=12., cap_hour=2000., cap_day=30000., value=20000.),
                splits={"1": dict(start=dict(hours=120, penalty=dict(kind="p2", eta_hours=120, eta=.25),
                                             end_trace=dict(new=dict(passes=passes))), days=[], hours=144,
                                  switches=dict(code=CODE, world={"kind": "menus"}, refit=pf.refit_of("WG")))})


def test_noord_copies_pass_the_rows_preflight_and_the_wrapper_reads_them():
    rows = [start_row(A), start_row(M)]
    assert pf.check_rows(rows, "start", 5, expect=2, start_arm="WG") == []
    noord = [ns.noord(r) for r in rows]
    assert pf.check_rows(noord, "start", 5, expect=2, kind="noord", start_arm="WG") == []
    assert any("budget" in m for m in pf.check_rows(noord, "start", 5, expect=2, start_arm="WG"))   # not proposed
    assert W.kind_of_rows(noord) == ("noord", "WG") and W.kind_of_rows(rows) == ("proposed", "WG")
    assert W.stage_of_rows(noord)[0] == "start"
    with pytest.raises(W.Refused):
        W.kind_of_rows(rows[:1]+noord[1:])                                 # a mix: two steps
    assert dr.plan_row_problem(noord[0], 1) == "the plan row is a NOORD day"   # never a baseline's plan
    with pytest.raises(SystemExit):
        ns.noord(start_row("main_edp_dev_A1_0_n52_s93"))                   # never a confirmation seed


# ------------------------------------------------------------------ the wrapper runs track B's settings preflight
def preflight_args(cmd):
    """The preflight.py arguments of edp_wg.preflight_command's subprocess (after the script's path)."""
    i = cmd.index(str(W.PREFLIGHT))
    return cmd[i+1:]


@pytest.mark.parametrize("step, X, extra, hours", [
    ("x0", 8, dict(arms="WG,SB", per_seed=2, **W.X0_SETTINGS), None),
    ("start", 5, dict(arm="WG", start_arm="WG", per_seed=2), 120),
    ("day", 5, dict(overrides=D3, arm="VAL0", kind="proposed", start_arm="WG", stage="start", refit_arms={"WG"}), 120),
    ("day", 5, dict(overrides=D3, arm="VAL0", kind="noord", start_arm="WG", stage="start", refit_arms={"WG"}), 120),
    ("end", 5, dict(dual=True, arms="D", loop_arm="WG", certs=True, whole_tree=True, audit=True, kind="noord",
                    start_arm="WG", stage="day", refit_arms={"VAL0"}, start_arms={"WG"}), 120)],
    ids=["x0", "start", "day", "day-noord", "end-noord"])
def test_the_wrappers_settings_step_is_accepted_by_the_common_preflight(held, monkeypatch, capsys, step, X, extra,
                                                                         hours):
    """edp_wg.preflight_command's arguments (an EDP layout of the static registry, F83: the wrapper is not installed
    here) are track B's preflight's own and pass it; the wrapper's command checks pass the same step first."""
    eta(monkeypatch, hours)
    W.command_checks(step, extra)
    args = preflight_args(W.preflight_command(step, X, extra, {81}, {"F83", "A1"}))
    assert args[:5] == ["settings", "--step", step, "--passive-days", str(X)] and "--layouts" in args
    assert pf.main(args) == 0, capsys.readouterr().out
    out = capsys.readouterr().out
    assert f"PREFLIGHT PASSED settings step={step}" in out
    if step in ("day", "end"):
        assert f"kind={extra['kind']}" in out


def test_the_wrappers_dual_needs_track_bs_flags():
    base = dict(dual=True, arms="D", loop_arm="WG", certs=True, kind="proposed", start_arm="WG")
    W.command_checks("end", dict(base, whole_tree=True, audit=True))
    for missing in ("whole_tree", "audit"):
        with pytest.raises(AssertionError):
            W.command_checks("end", dict(base, **{k: k != missing for k in ("whole_tree", "audit")}))


def test_day_replay_and_the_wrapper_read_the_baseline_flags_alike():
    """Track A's day_replay flags (--baseline RULE:PLAN:REP, --basis, --fill) are taken out of the positional
    arguments by the wrapper as by day_replay, and refused on the EDP days (decision 7: no baseline day there)."""
    argv = ["s.jsonl", "o.jsonl", "3", "1", "all", D3, "--arm", "VAL0", "--baseline", "RAND-H:C:/x/p.jsonl:1",
            "--fill", "repair"]
    assert W.positional(argv) == ["s.jsonl", "o.jsonl", "3", "1", "all", D3]
    assert dr.baseline_arg("RAND-H:C:/x/p.jsonl:1") == ("RAND-H", "C:/x/p.jsonl", 1)
    with pytest.raises(W.Refused):
        W.day_tokens(argv)
    W.day_tokens(argv[:8])


def test_the_preflights_parser_takes_the_smokes_flags(monkeypatch):
    """The flags the P0 smoke gives the preflight (track A's and track C's commands) are the parser's own (parsed only:
    the checks do not run)."""
    sub = {}

    class Capture(argparse.ArgumentParser):
        def parse_args(self, args=None, namespace=None):
            sub["ns"] = super().parse_args(args, namespace)
            raise SystemExit(0)
    raw = argparse.RawDescriptionHelpFormatter
    monkeypatch.setattr(pf, "argparse", SimpleNamespace(ArgumentParser=Capture, RawDescriptionHelpFormatter=raw))
    for argv in (["rows", "x.jsonl", "--step", "day", "--passive-days", "5", "--expect", "4", "--kind", "rand-f",
                  "--start-arm", "WG", "--day-arm", "VAL0", "--end", "e.json", "--loop-arm", "WG", "--commit", "c"],
                 ["settings", "--step", "day", "--passive-days", "5", "--seeds", "81", "--overrides", D3, "--kind",
                  "exc", "--input", "a.jsonl", "b.jsonl", "--layouts", "F83", "--commit", "c"]):
        sub.clear()
        with pytest.raises(SystemExit) as e:
            pf.main(argv)
        assert e.value.code == 0 and sub["ns"].mode == argv[0]
