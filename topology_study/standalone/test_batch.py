"""Batch integrity with synthetic results. No data, licence or solves needed."""
import json
import sys
from concurrent.futures import ThreadPoolExecutor

import pytest

import cases
import datafp
import run_all
import run_case


SETTINGS = dict(budget=[12, 2000., 30000., 20000.], order_gap=.01, order_seconds=20)
META = dict(code=dict(commit="abc", dirty=False), data=dict(digest="123", study=True),
            config=dict(gurobi="13", options=(1, 2), **SETTINGS))


def row(layout="A1", seed=81, draw=0, point="probe", days=6, passive=5):
    def side():
        a = dict(n=3, mast_kept=3, right=1., behind=None, n_behind=0, cabinets=0, found=0, certified=0,
                 extra=0, certified_wrong=0, f1=1.)
        solver = dict(topology_tree=dict(n=2, proved=1, gap_at_least_m=1, gap_unknown=0),
                      topology_node=dict(n=1, proved=0, gap_at_least_m=0, gap_unknown=1))
        return dict(tree=[], seconds=1, accuracy=a, solver=solver)
    r = dict(run_all.request((layout, seed, draw, point, days, passive)), **META)
    if point == "start":
        return dict(r, start=side())
    if point == "probe":
        end = dict(side(), dual=dict(path="N"), hours=2, cost=30., settled=20.)
        r["ladder"] = dict(k=1, passive=passive, start=side(), end=end, settings=SETTINGS.copy())
    return dict(r, alg1=side())


def test_cache_requires_complete_plain_matching_comparison(tmp_path):
    path = tmp_path/"rows.jsonl"
    r = row()
    want = {run_all.key(r): "A1"}
    incomplete = row()
    del incomplete["alg1"]
    wrong_budget = row()
    wrong_budget["ladder"]["settings"]["budget"] = [0, 0, 0, 0]
    no_cost = row()
    del no_cost["ladder"]["end"]["cost"]
    bad = [incomplete, wrong_budget, no_cost, dict(r, ladder={"start": {}}), dict(r, hidden=["board", .1, "homes"]),
           dict(r, plain=False), dict(r, code={"dirty": True, "commit": "abc"}),
           dict(r, code={"dirty": False, "commit": "xyz"}), dict(r, data={"digest": "456"}),
           dict(r, config=dict(META["config"], gurobi="12")), dict(r, error="failed")]
    path.write_text("truncated\n"+"".join(json.dumps(x)+"\n" for x in bad), encoding="utf-8")
    assert not run_all.cached(path, want)
    path.write_text(json.dumps(r)+"\n", encoding="utf-8")
    assert run_all.cached(path, want).keys() == want.keys()    # options tuple stored as a list
    path.write_text((json.dumps(r)+"\n")*2, encoding="utf-8")
    with pytest.raises(SystemExit, match="duplicate"):
        run_all.cached(path, want)


def test_families_denominators_and_unknown_gaps():
    assert set(cases.LAYOUTS_A + cases.LAYOUTS_M + cases.LAYOUTS_OTHER) == set(cases.mc.MAIN)
    rows = [row("N0", point="x0"), row("M0", point="start"), row("A2s")]
    assert all(map(run_all.complete, rows))
    text = run_all.table(rows)
    assert "| A | 6+0 | 1 | 100.0% | 100.0% | - |" in text
    assert "| M | 5+0 start | 1 | 100.0% | 100.0% | - |" in text
    assert "| Other | 5+1 | 1 |" in text and "0 better, 0 worse, 1 equal" in text
    assert "| 1/3 | 2 | 1 | 1 |" in text
    assert len({s.count("|") for s in text.splitlines() if s.startswith("|")}) == 1


def test_repeated_requests_refused(monkeypatch):
    monkeypatch.setattr(sys, "argv", ["run_all.py", "--seeds", "81,81"])
    with pytest.raises(SystemExit) as exc:
        run_all.main()
    assert exc.value.code == 2


def test_submit_failure_and_incomplete_or_mismatched_worker_rows():
    from concurrent.futures import Future

    class Pool:
        def submit(self, fn, *args):
            if args[2] == 0:
                raise RuntimeError("broken pool")
            result = row(*args)
            if args[2] == 1:
                del result["ladder"]["end"]["solver"]
            else:
                result["data"] = dict(digest="changed")
            future = Future()
            future.set_result(result)
            return future

    tasks = [("A1", 81, d, "probe", 6, 5) for d in range(3)]
    todo = {run_all.key(row(*t)): t for t in tasks}
    rows = list(run_all.results(Pool(), todo, META))
    assert {r["draw"] for r in rows if "error" in r and "traceback" in r} == {0, 1, 2}


def test_worker_failures_persist_and_resume(monkeypatch, tmp_path):
    out = tmp_path/"batch.jsonl"
    out.write_bytes(b"{")
    monkeypatch.setattr(sys, "argv", ["run_all.py", "--layouts", "A1", "--draws", "0,1,2", "--out", str(out)])
    monkeypatch.setattr(run_all, "ProcessPoolExecutor", ThreadPoolExecutor)
    monkeypatch.setattr(run_case, "code_version", lambda: META["code"])
    monkeypatch.setattr(run_case, "config", lambda: META["config"])
    monkeypatch.setattr(datafp, "runtime_fingerprint", lambda: META["data"])
    monkeypatch.setattr(run_case, "show", lambda _: None)

    def failing(*args):
        if args[2] == 1:
            raise SystemExit("data missing")
        if args[2] == 2:
            raise RuntimeError("worker failed")
        return row(*args)

    monkeypatch.setattr(run_case, "run", failing)
    with pytest.raises(SystemExit) as exc:
        run_all.main()
    assert exc.value.code == 1
    lines = out.read_text(encoding="utf-8").splitlines()
    assert lines[0] == "{" and len(lines) == 4
    assert {r["draw"] for r in map(json.loads, lines[1:]) if "error" in r} == {1, 2}
    monkeypatch.setattr(run_case, "run", row)
    run_all.main()
    assert {json.loads(s)["draw"] for s in out.read_text(encoding="utf-8").splitlines()[4:]} == {1, 2}
