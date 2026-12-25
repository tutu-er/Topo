"""Regression checks for input selection, provenance, and run boundaries. No optimizer calls."""
import json
import subprocess
import sys

import pytest

import alg1
import cases
import datafp
import run_case
import setup_data
from topo.method import model
from topo.runs import main_cases


def sample(root):
    for name in datafp.EXPECTED:
        path = root / name
        path.parent.mkdir(exist_ok=True, parents=True)
        path.write_bytes(name.encode())
    return root


def test_external_data_readers(tmp_path):
    sample(tmp_path)
    import os
    code = """import datafp
from topo.cases import edp
from topo.runs import main_cases
assert edp.OUT.is_file() and main_cases.PV_DIR.is_dir()
assert datafp.runtime_fingerprint() == datafp.fingerprint()
print(datafp.fingerprint()["digest"])
"""
    result = subprocess.check_output([sys.executable, "-B", "-c", code], cwd=run_case.HERE,
                                     env=dict(os.environ, STANDALONE_DATA=str(tmp_path)), text=True)
    assert result.strip() == datafp.fingerprint(tmp_path)["digest"]


def test_change_after_import_is_refused(tmp_path, monkeypatch):
    monkeypatch.setenv("STANDALONE_DATA", str(sample(tmp_path)))
    with pytest.raises(RuntimeError, match="restart"):
        datafp.runtime_fingerprint()


def test_replacement_clears_cached_arrays(tmp_path, monkeypatch):
    from topo.cases import edp
    monkeypatch.setenv("STANDALONE_DATA", str(sample(tmp_path)))
    monkeypatch.setattr(edp, "OUT", tmp_path / "edp_profiles.npz")
    monkeypatch.setattr(main_cases, "PV_DIR", tmp_path / "pvgis_oviedo_2019")
    monkeypatch.setattr(datafp, "_loaded", None)
    from unittest.mock import Mock
    for field in ("pool_profiles", "pv_profiles"):
        monkeypatch.setattr(main_cases, field, Mock())
    first = datafp.runtime_fingerprint()
    assert first == datafp.runtime_fingerprint()
    edp.OUT.write_bytes(b"different")
    assert first != datafp.runtime_fingerprint()
    for reader in (main_cases.pool_profiles, main_cases.pv_profiles):
        assert reader.cache_clear.call_count == 2
    edp.OUT.unlink()
    with pytest.raises(FileNotFoundError, match="edp_profiles.npz"):
        datafp.runtime_fingerprint()


def test_setup_rejected_inputs_leave_previous_data_alone(tmp_path, monkeypatch):
    monkeypatch.setattr(setup_data, "HERE", tmp_path)
    incoming = sample(tmp_path / "new")
    installed = sample(tmp_path / "data")
    (installed / "MANIFEST.json").write_text("old")
    (incoming / "edp_profiles.npz").write_bytes(b"alternative")
    monkeypatch.setattr(sys, "argv", ["setup_data.py", "--from", str(incoming)])
    with pytest.raises(SystemExit, match="differ"):
        setup_data.main()
    sys.argv.append("--allow-other")
    (incoming / "pvgis_oviedo_2019/east.csv").unlink()
    with pytest.raises(SystemExit, match="missing"):
        setup_data.main()
    assert (installed / "MANIFEST.json").read_text() == "old"
    assert (installed / "edp_profiles.npz").read_bytes() == b"edp_profiles.npz"
    sample(incoming)
    setup_data.main()
    assert json.loads((installed / "MANIFEST.json").read_text()) == dict(files=datafp.files(incoming), study=False)


def test_copy_inside_unrelated_repo_has_no_git_identity(tmp_path, monkeypatch):
    import shutil
    if not shutil.which("git"):
        pytest.skip("git unavailable")
    subprocess.run(["git", "init", "-q", str(tmp_path)], check=True)
    subprocess.run(["git", "-c", "user.email=test@example.invalid", "-c", "user.name=test",
                    "commit", "--allow-empty", "-q", "-m", "empty"], cwd=tmp_path, check=True)
    monkeypatch.setattr(run_case, "HERE", tmp_path)
    assert run_case.code_version() == dict(commit=None, dirty=None)


@pytest.mark.parametrize("fail", [False, True])
def test_x0_restores_eta(monkeypatch, fail):
    monkeypatch.setattr(model, "ETA_HOURS", 120)
    monkeypatch.setattr(cases, "readings", lambda f, days: "input")
    monkeypatch.setattr(cases, "load_accuracy", lambda *args: None)
    monkeypatch.setattr(run_case, "certificates", lambda *args: {})

    def algorithm(data):
        assert model.ETA_HOURS is None
        if fail:
            raise RuntimeError("trigger")
        return dict(tree=[], load=None, certified={})

    monkeypatch.setattr(alg1, "algorithm1", algorithm)
    if fail:
        with pytest.raises(RuntimeError, match="trigger"):
            run_case.x0(None, 5)
    else:
        run_case.x0(None, 5)
    assert model.ETA_HOURS == 120


@pytest.mark.parametrize("hidden", [("wrong", .1, "homes"), ("board", .1, "typo"), ("end", float("nan"), "pv")])
def test_reject_silent_hidden_fallback(hidden):
    with pytest.raises(ValueError, match="hidden"):
        run_case.run("M2p", 81, 1, hidden=hidden)


def test_solver_counts_unknown_separately():
    log = [dict(step="first_tree", kind="tree", status=status, gap=gap)
           for status, gap in [(2, None), (2, .01), (9, None), (9, alg1.M), (9, .1)]]
    result = alg1.solver_check(log)
    t = result["topology_tree"]
    assert (t["proved"], t["verified"], t["gap_unknown"], t["gap_at_least_m"]) == (2, 1, 1, 1)
    assert "1 at least m, 1 unknown" in run_case.solver_text(result)
    assert alg1.solver_check(log[:1])["topology_tree"]["proved_gap_max_h"] is None
