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


def test_log_line_reads_only_the_arms_a_row_has():
    """A row of arm S has no arm D. On 2026-12-02 the log line read arm D's certificates, so the arm S run stopped
    writing rows after the first; the other workers finished and their rows were lost."""
    arm = dict(found=[True], f1=1., extra=[], certified=[False])
    row = dict(feeder=dict(name="case_x"), roots=[dict(evidence=12.34)], arms=dict(S=arm))
    line = mc.arm_summary(row)
    assert line.startswith("case_x: evidence [12.3]; ") and line.endswith("S [True] F1 1.000 extra 0 certified [False]")
    del arm["certified"]
    assert "certified" not in mc.arm_summary(row)


def test_a_failing_log_line_does_not_end_the_run(capsys):
    mc.log_line(lambda: {}["D"])                       # the arm S failure: the line raises after the row is written
    assert "log line failed" in capsys.readouterr().out


def test_the_proposed_arm_is_the_runs_own():
    """The probing ladder starts from the proposed arm's tree and runs its settings inside the day (until 2026-12-02
    always arm D, whatever the run's arms were)."""
    assert mc.proposed_arm(("B", "D")) == "D" and mc.proposed_arm(("D",)) == "D"
    assert mc.proposed_arm(("B", "S")) == "S" and mc.proposed_arm(("B", "L", "S2")) == "S2"
    assert mc.proposed_arm(("SB", "S")) == "S"                # the fair basic is a baseline


def test_the_fair_basic_is_s_without_the_node_miqp():
    """SB (2026-12-02) differs from S only in the node MIQP: wide nodes skipped (and, in `one`, no root swap and no
    certificate, both node MIQPs)."""
    from dataclasses import asdict
    arms = mc.arm_settings(mc.limits("mid"))
    S, SB = asdict(arms["S"]), asdict(arms["SB"])
    assert {k for k in S if S[k] != SB[k]} == {"wide_node_miqp"} and SB["wide_node_miqp"] is False
    assert arms["SB"].select_loop and "SB" in mc.BASELINES


def test_each_ablation_turns_off_one_part():
    """E2 (EXPERIMENTS.md): every X arm differs from the ablation base in the settings of one part only."""
    from dataclasses import asdict
    arms = mc.arm_settings(mc.limits("mid"))
    base = asdict(arms[mc.ABLATION_BASE])
    parts = {"XG": {"wide_node_greedy", "node_pairs"}, "XP": {"node_pairs"}, "X1": {"first_votes"},
             "X4": {"first_votes"}, "XF": {"first_seconds"}, "XN": {"select"}, "XW": {"node_swap"},
             "XE": {"end_steps"}, "XD": {"decided_step"}, "X0": {"node_gamma"}, "X15": {"node_seconds"},
             "X240": {"node_seconds"}, "X2": {"loop_prune"}, "XC": {"node_seconds", "cert_seconds"},
             "XC4": {"node_seconds", "cert_seconds", "node_threads"},
             "XCP": {"node_seconds", "cert_seconds", "pair_swap"}}
    for name, keys in parts.items():
        x = asdict(arms[name])
        assert {k for k in base if base[k] != x[k]} <= keys and arms[name].select_loop, name
    for arms in (("B",), ("B", "D", "S")):
        try:
            mc.proposed_arm(arms)
        except ValueError:
            continue
        raise AssertionError(arms)


def test_only_b0_and_d0_ignore_the_pcc():
    """E8's blind arms are B0 and D0. Ablation arms whose names end in 0 (X0, X240) see the PCC like every other arm
    (2026-12-03: the rule was any name ending in 0)."""
    import inspect
    src = inspect.getsource(mc.one)
    assert 'name in ("B0", "D0")' in src


def test_node_miqp_solves_are_recorded():
    """search.SOLVES gets (children, seconds, status, gap) for every node MIQP, and THREADS sets its threads."""
    from ptid.method import search
    from ptid.method.sets import basis, canonical, children
    from ptid.runs.node_study import model_of, Simulator, root_feeder, truth
    f = root_feeder(2, 3, 1, 2, .006, hours=72, seed=4)
    model, _ = model_of(Simulator(f).history())
    _, flat, _ = truth(f)
    kids = children(canonical([*basis(model.leaves), *flat]), model.leaves)[tuple(range(model.leaves))]
    search.SOLVES.clear()
    search.THREADS = 2
    try:
        search.node_miqp(model, flat, kids, 30.)
    finally:
        search.THREADS = 1
    assert len(search.SOLVES) == 1
    c, seconds, status, gap = search.SOLVES[0]
    assert c == len(kids) and seconds >= 0 and status in (2, 9)
