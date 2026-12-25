"""Check 9's stored-start interface, without case data, a licence or a numerical run."""
import json
import os
import subprocess
import sys
from types import SimpleNamespace
from unittest.mock import Mock

import pytest

import alg2
import check_equivalence as checks
from topo.method import model
from topo.runs import main_cases, node_study, probe_cert


@pytest.mark.parametrize("entry", ["check_equivalence.py", "check_replay_inputs.py"])
def test_cli_sets_threads_before_blas(entry):
    # Observe the environment at the first numerical import. Stop before any data reads or solves.
    code = """
import os, runpy, sys
class StopAtImport:
    def find_spec(self, fullname, *args):
        if fullname in ('gurobipy', 'numpy', 'scipy'):
            print([os.environ[k] for k in ('OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'OPENBLAS_NUM_THREADS')])
            raise SystemExit(0)
sys.meta_path.insert(0, StopAtImport())
script = sys.argv[1]
sys.argv = [script, '--hours', '3'] if script == 'check_equivalence.py' else [script, 'unused', '--side', 'topo']
runpy.run_path(script, run_name='__main__')
raise AssertionError('expected numerical import')
"""
    env = dict(os.environ, OMP_NUM_THREADS="3", MKL_NUM_THREADS="4", OPENBLAS_NUM_THREADS="5")
    result = subprocess.check_output([sys.executable, "-B", "-c", code, entry],
                                     cwd=checks.HERE, env=env, text=True)
    assert result.strip() == "['1', '1', '1']"


@pytest.fixture
def starts(tmp_path):
    def write(*, hours=144, passive=120, homes=12, start=None, **metadata):
        row = dict(feeder="main_edp_dev_A1_0_n3_s81", refit_arm="WGT",
                   budget=dict(homes=homes, cap_hour=2000, cap_day=30000, value=20000),
                   splits={"1": dict(start=dict(tree=[[0, 1]], hours=passive, **(start or {})), hours=hours)})
        row.update(metadata)
        path = tmp_path/"starts.jsonl"
        path.write_text(json.dumps(row), encoding="utf-8")
        return path
    return write


@pytest.mark.parametrize("fields", [{}, {"undecided": []}])
def test_stored_start_reaches_probe_day(starts, fields, monkeypatch):
    """Exercise e2e_mine -> alg2.day -> configure, stopping just before the first numerical step."""
    class ReachedProbeDay(Exception):
        pass

    path = starts(start=fields)
    original = path.read_bytes()
    f = main_cases.Case(kids=((3,),), label="edp_dev_A1_0", seed=81)
    monkeypatch.setattr(main_cases, "make_main", lambda *args: f)
    monkeypatch.setattr(node_study, "Simulator", lambda f: SimpleNamespace(hours=lambda i, n: {}))
    monkeypatch.setattr(checks, "freeze", lambda prefixes: None)
    monkeypatch.setattr(model, "ETA_HOURS", 96)
    before = alg2._CURRENT[0]

    def stop(f, sim, data, tree, first_hour, seconds, attached):
        assert first_hour == model.ETA_HOURS == 120
        assert tree == [(0, 1)] and attached == ()
        assert alg2._CURRENT[0] == alg2.BUDGET
        raise ReachedProbeDay

    monkeypatch.setattr(probe_cert, "probe_day", stop)
    day = Mock(wraps=alg2.day)
    monkeypatch.setattr(alg2, "day", day)
    try:
        alg2.configure((1, 2, 3, 4))
        with pytest.raises(ReachedProbeDay):
            checks.e2e_mine(path, "A1_0")
        assert day.call_args.kwargs == {"budget": alg2.BUDGET}
        assert model.ETA_HOURS == 96
        assert checks.e2e_row(path, "A1_0")["splits"]["1"]["start"]["undecided"] == []
        assert path.read_bytes() == original
    finally:
        alg2.configure(before)


@pytest.mark.parametrize("bad", [[{"line": [0, 1]}], None, 0, False, {}, ""])
def test_bad_undecided_is_rejected_before_loading_data(starts, bad):
    with pytest.raises(AssertionError, match="undecided"):
        checks.e2e_row(starts(start={"undecided": bad}), "A1_0")


@pytest.mark.parametrize("fields,reason", [({"refit_arm": "X240"}, "WGT"), ({"hours": 192}, "passive"),
                                           ({"passive": 96}, "passive"), ({"homes": 10}, "budget")])
def test_wrong_start_is_not_reported_as_prop_5_plus_1(starts, fields, reason):
    with pytest.raises(AssertionError, match=reason):
        checks.e2e_mine(starts(**fields), "A1_0")


def test_replay_records_the_start_and_day_arms_separately(starts):
    path = starts(start_arm="WGT", refit_arm="VAL0")
    assert checks.e2e_row(path, "A1_0")["refit_arm"] == "VAL0"


def test_empty_trace_cannot_pass_as_a_full_day(monkeypatch):
    monkeypatch.setattr(probe_cert, "probe_day", lambda: ({}, [], {}, []))

    def run(P):
        P.probe_day()
        return {}, {}, [], {}

    with pytest.raises(AssertionError, match="0 menus"):
        checks.e2e("topo", run)
