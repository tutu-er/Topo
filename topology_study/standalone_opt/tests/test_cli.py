"""opt.cli and checks.gates (DESIGN.md 5.3, 9.4; 10 test_cli): plan lines parse and are unique, --ablate makes one
change per line (climb and day_end not at x + 0); run writes atomically, skips an existing key, reruns with --force and
writes a traceback on an error; show-config round-trips; set_threads is the one environment setter; the gates pass and
fail on stub rows as the ported checks do (participants_check.py, phaseOPT.sh's switch check). run_point is stubbed:
no solver."""
from __future__ import annotations

import json
import shlex
from dataclasses import replace

import numpy as np
import pytest

from opt import cases, cli, core, options, records, run
from opt.options import PRESETS

OPT = PRESETS["OPT"]


def parse_line(line):
    argv = shlex.split(line)
    assert argv[:4] == ["python", "-B", "-m", "opt"]
    return cli.parser().parse_args(argv[4:])


def test_plan_lines_parse_and_are_unique():
    lines = cli.plan_lines("OPT", cases.case_set(), ["8+0", "6+0", "5+1"])
    assert len(lines) == 48 == len(set(lines))
    for line in lines:
        a = parse_line(line)
        assert a.command == "run" and a.preset == "OPT" and a.set is None and a.out == cli.DEFAULT_OUT
        cases.parse(a.case)
        run.Point.of(a.point)


def test_plan_ablate_one_change_per_line():
    ids = cases.case_set(layouts=("A1",), draws=(0,))
    lines = cli.plan_lines("OPT", ids, ["8+0", "5+1"], ablate=("node_price", "climb", "day_end"))
    sets = [parse_line(x).set or [] for x in lines]
    assert all(len(s) <= 1 for s in sets)
    changes = sorted((s[0], parse_line(x).point) for s, x in zip(sets, lines) if s)
    assert changes == sorted([("node_price=wide", "8+0"), ("node_price=wide", "5+1"), ("node_price=none", "8+0"),
                              ("node_price=none", "5+1"), ("climb=D1", "5+1"), ("climb=D0", "5+1"),
                              ("day_end=single", "5+1"), ("day_end=val0", "5+1")])
    assert len(lines) == len(set(lines)) == 2+len(changes)
    with pytest.raises(ValueError):
        cli.plan_lines("OPT", ids, ["8+0"], ablate=("nonsense",))


def test_plan_command_prints_the_lines(capsys):
    assert cli.main(["plan", "--cases", "A1:81:0,SMOKE", "--points", "8+0,5+1", "--ablate", "penalty"]) == 0
    out = capsys.readouterr().out.strip().splitlines()
    assert len(out) == 2*2*3 and all(parse_line(x).case in ("A1:81:0", "SMOKE") for x in out)


def test_show_config_round_trip(capsys):
    for preset, sets in (("OPT", ()), ("D", ("node_price=none",)), ("VAL0", ())):
        argv = ["show-config", "--preset", preset, "--point", "5+1"]+[x for s in sets for x in ("--set", s)]
        assert cli.main(argv) == 0
        cfg = json.loads(capsys.readouterr().out)
        o = options.resolve(preset, sets)
        assert options.from_key(cfg["key"]) == o and cfg["digest"] == options.digest(o)
        assert options.Options(**{k: v for k, v in cfg["options"].items() if k != "settings"}) == o
        assert cfg["price"]["start"] == list(options.price(o, 120)) and cfg["case_days"] == 6
        assert cfg["climbs"] == dict(zip(("start_climb", "switch_climb"), options.climbs(o)))
        assert (cfg["end_val0"] is None) == (o.day_end != "val0")
    assert cli.main(["show-config", "--all"]) == 0
    table = json.loads(capsys.readouterr().out)
    assert set(table["options"]) == set(options.ENUMS) and set(table["presets"]) == set(PRESETS)


def test_set_threads_is_the_setter():
    """set_threads sets the three thread counts to "1" (tests read no environment: check 2 (c)); main calls it before
    any command."""
    import inspect
    src = inspect.getsource(cli.set_threads)
    assert all(k in src for k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS")) and '"1"' in src
    assert inspect.getsource(cli.main).index("set_threads()") < inspect.getsource(cli.main).index("parse_args")


# ------------------------------------------------------------------ run
@pytest.fixture
def stub_run(monkeypatch):
    calls = []

    def run_point(cid, point, o):
        calls.append((str(cid), str(point), options.key(o)))
        if str(cid) == "A1:81:1":
            raise RuntimeError("boom")
        return dict(schema=records.SCHEMA, key=records.key_of(cid, point, o), point=str(point), x=point.x, k=point.k,
                    final=dict(accuracy=dict(mast=1.)), seconds=1., n=len(calls))

    monkeypatch.setattr(run, "run_point", run_point)
    return calls


def test_run_writes_skips_and_forces(stub_run, tmp_path, capsys):
    argv = ["run", "--case", "A1:81:0", "--point", "8+0", "--out", str(tmp_path)]
    assert cli.main(argv) == 0
    files = list(tmp_path.glob("*.json"))
    assert len(files) == 1 and files[0].name == records.file_name(cases.parse("A1:81:0"), run.Point(8, 0), OPT)
    assert not list(tmp_path.glob("*.tmp")) and json.loads(files[0].read_text())["n"] == 1
    assert cli.main(argv) == 0 and len(stub_run) == 1 and "skipped" in capsys.readouterr().out
    assert cli.main(argv+["--force"]) == 0 and len(stub_run) == 2
    assert json.loads(files[0].read_text())["n"] == 2
    assert cli.main(argv+["--set", "node_price=none"]) == 0 and len(list(tmp_path.glob("*.json"))) == 2


def test_run_error_writes_traceback(stub_run, tmp_path):
    assert cli.main(["run", "--case", "A1:81:1", "--point", "8+0", "--out", str(tmp_path)]) == 1
    err = list(tmp_path.glob("*.err"))
    assert len(err) == 1 and "RuntimeError: boom" in err[0].read_text() and not list(tmp_path.glob("*.json"))


def test_run_keeps_forms_with_one_effective_digest_apart(stub_run, tmp_path):
    """OPT, OPT + day_end=val0 and OPT + climb=D0 at 8 + 0 share their effective options but are three files: the
    second run does not overwrite (nor skip) the first."""
    for sets in ((), ("day_end=val0",), ("climb=D0",)):
        argv = ["run", "--case", "A1:81:0", "--point", "8+0", "--out", str(tmp_path)]
        assert cli.main(argv+[x for s in sets for x in ("--set", s)]) == 0
    assert len(stub_run) == 3 and len(list(tmp_path.glob("*.json"))) == 3


# ------------------------------------------------------------------ table
def table_row(o, point, kept, case="A1:81:0", n=10):
    p = run.Point.of(point)
    cid = cases.parse(case)
    return dict(schema=records.SCHEMA, key=records.key_of(cid, p, o), point=str(p), x=p.x, k=p.k,
                options=dict(key=options.key(o), digest=options.digest(o), preset=options.name(o)),
                final=dict(accuracy=dict(mast=round(kept/n, 4), mast_kept=kept, right=1., behind=None, f1=1., extra=0),
                           certificate=None),
                solver=dict(by_stage={}, orders=dict(optimal=0, time_limit=0), log_full=False))


def put(d, o, point, kept, case="A1:81:0"):
    records.write_row(d/records.file_name(cases.parse(case), run.Point.of(point), o), table_row(o, point, kept, case))


def test_table_keeps_every_options_form_and_pairs_within_one(tmp_path, capsys):
    """An ablation directory (one --out for every form): each form is printed under its own name, and x + k pairs with
    the (x + k) + 0 row of the same options (climb and day_end apart), never with another form's."""
    W, D0 = replace(OPT, node_price="wide"), replace(OPT, climb="D0")
    for o, point, kept in ((OPT, "6+0", 6), (OPT, "5+1", 5), (W, "6+0", 9), (W, "5+1", 4), (D0, "5+1", 8)):
        put(tmp_path, o, point, kept)
    assert cli.main(["table", str(tmp_path)]) == 0
    out = capsys.readouterr().out
    for name in ("OPT", "OPT + node_price=wide", "OPT + climb=D0"):
        assert f"options: {name} [" in out
    assert sum(" 0.9 " in x for x in out.splitlines() if x.startswith("6+0")) == 1       # wide's 6 + 0 row is shown
    pairs = [x for x in out.splitlines() if " vs 6+0 " in x]
    assert len(pairs) == 3
    assert any(x.startswith("OPT | 5+1 vs 6+0") and "0.5 vs 0.6: worse (-1 meters)" in x for x in pairs)
    assert any(x.startswith("OPT + node_price=wide | 5+1 vs 6+0") and "0.4 vs 0.9: worse (-5 meters)" in x
               for x in pairs)
    assert any(x.startswith("OPT + climb=D0 | 5+1 vs 6+0") and "0.8 vs 0.6: better (+2 meters)" in x
               and "(against OPT)" in x for x in pairs)


def test_table_against_pairs_same_options_then_single_rows(tmp_path, capsys):
    here, there = tmp_path/"here", tmp_path/"there"
    W = replace(OPT, node_price="wide")
    put(here, OPT, "6+0", 6)
    put(here, W, "6+0", 9)
    put(there, OPT, "6+0", 7)
    put(here, OPT, "8+0", 5, case="A1:81:1")
    put(there, PRESETS["D"], "8+0", 3, case="A1:81:1")
    assert cli.main(["table", str(here), "--against", str(there)]) == 0
    out = capsys.readouterr().out.split("\nagainst ")[1]
    assert "6+0    A1:81:0              OPT vs OPT: 0.6 vs 0.7: worse (-1 meters)" in out
    assert "8+0    A1:81:1              OPT vs D: 0.5 vs 0.3: better (+2 meters)" in out
    assert "OPT + node_price=wide vs" not in out and "not paired: 1 rows here, 0 there" in out


def test_table_refuses_two_rows_with_one_key(tmp_path):
    put(tmp_path, OPT, "6+0", 6)
    row = table_row(OPT, "6+0", 6)
    records.write_row(tmp_path/"copy.json", row)
    with pytest.raises(ValueError):
        cli.main(["table", str(tmp_path)])


def test_label():
    assert cli.label(OPT) == "OPT" and cli.label(replace(OPT, node_price="wide")) == "OPT + node_price=wide"
    assert cli.label(replace(PRESETS["D"], node_price="none")) == "D + node_price=none"
    assert cli.label(replace(OPT, settings=(("rounds", 4),))) == "OPT + settings rounds=4"


# ------------------------------------------------------------------ the gates on stub rows
def gate_row(order_kw, o=OPT, eta_hours=48, climbs=None, end_eta_hours=None):
    f = cases.case(cases.Synthetic("SMOKE"), days=3)
    sc, wc = climbs or options.climbs(o)
    price = dict(kind=o.penalty, eta_hours=eta_hours if o.penalty == "p2" else None)
    end_price = dict(price, eta_hours=end_eta_hours if end_eta_hours is not None else price["eta_hours"])
    return records.plain(dict(
        schema=records.SCHEMA, key=dict(case="SMOKE", point="2+1", options_digest=options.digest(o)), point="2+1",
        x=2, k=1, options=dict(key=options.key(o)), world=records.world(),
        days=[dict(day=1, hourly=[dict(hour=0, order=order_kw), dict(hour=1, order={})],
                   switches=dict(start_climb=sc, switch_climb=wc, penalty=dict(price, eta=.3)), price=price,
                   end=dict(price=end_price))]))


def smoke_room():
    f = cases.case(cases.Synthetic("SMOKE"), days=3)
    room = core.flat_rating(f)[0]*core.BASE_KW
    i = int(np.argmax(room))
    zero = [j for j in range(f.n) if room[j] <= 0.]
    return i, float(room[i]), zero


def write(tmp_path, *rows):
    for j, r in enumerate(rows):
        (tmp_path/f"r{j}.json").write_text(json.dumps(r), encoding="utf-8")


def test_gates_pass_on_orders_within_room(tmp_path):
    from checks import gates
    i, room, _ = smoke_room()
    write(tmp_path, gate_row({str(i): -room/2}), gate_row({str(i): room}))
    ok, lines = gates.run(tmp_path, expect=2)
    assert ok, lines
    assert gates.run(tmp_path, expect=3)[0] is False                    # the row count is checked


def test_gates_fail_over_room_no_room_and_no_orders(tmp_path):
    from checks import gates
    i, room, zero = smoke_room()
    write(tmp_path, gate_row({str(i): room*1.01}))
    assert gates.run(tmp_path)[0] is False
    if zero:
        (tmp_path/"r0.json").write_text(json.dumps(gate_row({str(zero[0]): .1})), encoding="utf-8")
        assert gates.participants(records.read_rows(tmp_path))[1]["A no room"] == 1
    write(tmp_path, gate_row({}))
    ok, c = gates.participants(records.read_rows(tmp_path))
    assert ok is False and c["orders"] == 0                             # nothing ordered fails, as the study's check


def test_switch_gate(tmp_path):
    from checks import gates
    i, room, _ = smoke_room()
    good = gate_row({str(i): room/2})
    assert gates.switches([good]) == (True, [])
    assert gates.switches([gate_row({str(i): room/2}, climbs=(True, True))])[0] is False
    assert gates.switches([gate_row({str(i): room/2}, eta_hours=None)])[0] is False
    assert gates.switches([gate_row({str(i): room/2}, end_eta_hours=72)])[0] is False
    o = replace(OPT, penalty="orig")
    assert gates.switches([gate_row({str(i): room/2}, o=o)]) == (True, [])


def test_check_gates_command(tmp_path, monkeypatch):
    """check_opt.run writes results/checks/9.json under its HERE: pointed at tmp_path, so the test never overwrites a
    real check result."""
    from checks import check_opt
    monkeypatch.setattr(check_opt, "HERE", tmp_path/"here")
    rows = tmp_path/"rows"
    rows.mkdir()
    i, room, _ = smoke_room()
    write(rows, gate_row({str(i): room/2}))
    assert cli.main(["check", "--gates", str(rows), "--expect", "1"]) == 0
    write(rows, gate_row({str(i): room*2}))
    assert cli.main(["check", "--gates", str(rows), "--expect", "1"]) == 1
    assert json.loads((tmp_path/"here"/"results"/"checks"/"9.json").read_text(encoding="utf-8"))["status"] == "fail"
