"""Two failure paths found on 2026-12-02 (the seed 82-83 M ladder stopped after 4 h on one LAPACK error):
box_ls falls back to Gurobi's bounded fit when LAPACK's SVD fails, and a failed evaluation is logged and recorded
without stopping the others. Run from topology_study:  python -m pytest -q ptid/tests/test_run_safety.py"""
from concurrent.futures import Future

import numpy as np

from ptid.method import model as md
from ptid.runs import main_cases as mc
from ptid.runs.node_study import read_rows


def _fail(*args, **kwargs):
    raise np.linalg.LinAlgError("SVD did not converge in Linear Least Squares")


def test_box_ls_survives_a_failed_svd(monkeypatch):
    rng = np.random.default_rng(3)
    A = rng.normal(size=(8, 5))
    for c in (A@np.array([.2, .5, .1, .3, .4]), A@np.array([-.3, .5, 2.5, .3, .4])):   # inside, outside the box
        want = md.box_ls(A, c)
        monkeypatch.setattr(md.np.linalg, "lstsq", _fail)
        got = md.box_ls(A, c)
        monkeypatch.undo()
        assert np.allclose(got, want, atol=1e-6), (got, want)
        assert got.min() >= 0. and got.max() <= md.BOUND


class _F:
    name = "case_x"


def test_failed_evaluation_is_recorded_and_skipped(tmp_path):
    out = tmp_path/"rows.jsonl"
    ok, bad = Future(), Future()
    ok.set_result({"feeder": "case_x"})
    bad.set_exception(np.linalg.LinAlgError("SVD did not converge"))
    assert mc.finished(ok, _F(), "split 1", out) == {"feeder": "case_x"}
    assert mc.finished(bad, _F(), "split 1", out) is None
    rows = read_rows(str(out)+".failed.jsonl")
    assert len(rows) == 1 and rows[0]["feeder"] == "case_x" and rows[0]["part"] == "split 1"
    assert "LinAlgError" in rows[0]["error"] and "Traceback" in rows[0]["traceback"]
