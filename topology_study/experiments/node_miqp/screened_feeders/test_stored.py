"""Tests of stored.py on small made-up archives; no case code, no data: python test_stored.py"""

import json
import tempfile
from pathlib import Path

import stored as S


def archive(root, complete=True, extra=()):
    d = Path(root)/"G"/"jobs"/"a"
    d.mkdir(parents=True)
    files = {"row.json": '{"x": 1}\n', "wrong.log": "log\n"}
    for n, t in files.items():
        (d/n).write_text(t, newline="\n")
    (d/"done.json").write_text(json.dumps(dict(outputs={n: S.sha(t.encode()) for n, t in files.items()})))
    for n in ("job.log", "row.ok", *extra):
        (d/n).write_text("")
    if complete:
        names = [*files, "done.json"]
        (Path(root)/"G"/"SHA256SUMS").write_text("".join(f"{S.sha((d/n).read_bytes())}  jobs/a/{n}\n" for n in names), newline="\n")
    return d


def refused(call):
    try:
        call()
    except (ValueError, AssertionError, FileNotFoundError):
        return True
    return False


def test_files():
    for complete in (True, False):
        with tempfile.TemporaryDirectory() as t:
            d = archive(t, complete)
            G = S.Group(t, "G")
            assert G.problems() == [] and G.problems(["a"]) == [] and G.json("a", "row.json") == dict(x=1) and list(G.used) == ["jobs/a/row.json"]
            assert G.problems(["b"]), "a job without any checksum passes"
            assert refused(lambda: G.text("a", "job.log")), "a file without a checksum is read"
            (d/"row.json").write_text('{"x": 2}\n', newline="\n")
            assert refused(lambda: S.Group(t, "G").json("a", "row.json")) and any("changed" in z for z in S.Group(t, "G").problems())
            (d/"row.json").unlink()
            assert any("missing" in z for z in S.Group(t, "G").problems())
    with tempfile.TemporaryDirectory() as t:
        archive(t, True, ["other.json"])
        assert any("no checksum" in z for z in S.Group(t, "G").problems()), "an unlisted file passes"


def test_solver():
    s = lambda kind, step, status, gap=None: dict(kind=kind, step=step, status=status, gap=gap, seconds=1.)
    log = [s("node", "generation", 2, 0.), s("node", "swap", 9, 5.), s("tree", "first_tree", 2, 0.), s("node", "questions", 9, 50.), s("node", "certificate", 9, 70.), s("local", "first_tree", 9), s("bounds", "first_tree", 2)]
    q = S.solver(log)
    assert (q["stopped"], q["solves"], q["gap"]) == (1, 3, 5.) and q["other"] == dict(questions=[1, 1], certificates=[1, 1], fits=[1, 2])
    assert S.solver({"N:every": log[:3], "certificate": log[4:5]})["at"] == [dict(search="N", step="swap", seconds=1, gap=5.)]
    assert refused(lambda: S.solver([s("node", "new step", 2, 0.)])) and refused(lambda: S.solver([s("node", "swap", 11, 1.)]))
    assert S.add_other([q, q]) == "questions 2 / 2, certificates 2 / 2, fits 2 / 4"


def test_orders():
    h = lambda J, bound, status="time limit": dict(solver=dict(J=J, bound=bound, status=status))
    o = S.orders([h(1, 2), h(1, 3), h(1, 5), h(1, 1, "optimal"), dict(solver=None)])
    assert (o["solves"], o["stopped"], o["median_gap_percent"], o["largest_gap_percent"]) == (4, 3, 150., 400.)          # 0, 100, 200, 400


def test_orders_without_a_finite_gap():
    h = lambda J, bound, status="time limit": dict(solver=dict(J=J, bound=bound, status=status))
    o = S.orders([h(0., 0., "optimal"), h(0., -0., "optimal"), h(0., 18.5), h(0., float("inf")), h(10., 20.)])            # all but the last stopped the reading with an error, or gave NaN
    assert (o["solves"], o["stopped"], o["median_gap_percent"], o["largest_gap_percent"], o["without_finite_gap"]) == (5, 3, 100., 100., 2)
    assert refused(lambda: S.orders([h(0., 1., "error")])) and refused(lambda: S.orders([h(None, 1.)]))


def test_leader_log():
    h = lambda hour, lead="T", asked=False: dict(hour=hour, lead=lead, asked=asked, open={"add 1 2": 1.}, closed={"L0 out": 9.})
    A, B = [[1, 2]], [[1, 3]]
    q = S.leader_log(dict(hourly=[h(0), h(1)]), A, A)
    assert q["start_tree_in_every_hour"] is True and q["asked"] == ["L0 out", "add 1 2"] and q["questions_built_again"] == []
    assert S.leader_log(dict(hourly=[h(0), h(1, asked=True)]), A, B)["start_tree_in_every_hour"] is None, "after new questions the log does not say which tree led"
    assert S.leader_log(dict(hourly=[h(0), h(1, "add 1 2")]), A, B)["start_tree_in_every_hour"] is None
    assert refused(lambda: S.leader_log(dict(hourly=[h(0)]), A, B)), "log and final Leader disagree"


def test_cells():
    assert S.certificate_cell(dict(certified=3, false_cert=1)) == "3 / 1", "correct is what it is: a wrong certificate is not taken off it"
    assert S.certificate_cell(dict(certified=3, false_cert=None)) == "3 / not verified" and S.certificate_cell({}) == "none made"
    assert S.certificate_sum([dict(certified=3, false_cert=1), dict(certified=2, false_cert=None)]) == "5 / 1 (1 of 2 not verified)"


def test_trees():
    e = dict(trees=dict(L0=[[1, 2]], logged=[[1, 3]], D=[[2, 3]]), start=dict(H_L0=3.), H_logged=1., why=dict(D=dict(H=2.)))
    assert S.day_trees(e) == dict(leader=([[1, 2]], 3.), own_end=([[1, 3]], 1.), result=([[2, 3]], 2.))
    assert S.same_tree([[2, 1], [3, 4, 5]], [(4, 3, 5), (1, 2)]) and not S.same_tree([[1, 2]], [[1, 3]])


def test_differences():
    with tempfile.TemporaryDirectory() as t:
        a, b = Path(t)/"new.md", Path(t)/"old.md"
        a.write_text("x\ny\n", newline="\n")
        assert S.differences(a, b)[-2:] == ["+x", "+y"], "a reference that is not there yet"
        b.write_text("x\nz\n", newline="\n")
        assert S.differences(a, b)[-2:] == ["-z", "+y"] and S.differences(a, a) == []


if __name__ == "__main__":
    for k, f in list(globals().items()):
        if k.startswith("test_"):
            f()
            print("ok", k)
