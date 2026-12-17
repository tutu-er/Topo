"""The reading of checks 6 and 7 (DESIGN.md 9.3) on synthetic records: the verdicts of `judge` (exact, equal,
explained by a stopped solve, by an upstream difference or by a truncated log, FAIL), the hourly normalisation (log-only
keys and durations dropped, orders within 1e-9 kW), the val0 climbs mapping and the end capture's split. No solver."""
from __future__ import annotations

from checks import check_opt as C


def stage(name, diff=(), opt=(), study=(), upstream=None):
    return dict(name=name, diff=list(diff), stopped=dict(opt=list(opt), study=list(study)), upstream=upstream)


NOFULL = {"opt": False, "study": False}
STOP = dict(kind="node", status=9, gap_H=1.)


def test_judge_verdicts():
    assert C.judge([stage("hours"), stage("end")], [], [], NOFULL)["verdict"] == "exact"
    assert C.judge([stage("hours", opt=[STOP]), stage("end")], [], [], NOFULL)["verdict"] == "equal"
    j = C.judge([stage("hours", diff=["x"], study=[STOP])], [], [], NOFULL)
    assert j["verdict"] == "explained" and j["explained"][0]["first_stopped"][0]["side"] == "study"
    assert C.judge([stage("hours", diff=["x"])], [], [], NOFULL)["verdict"] == "FAIL"           # all proved
    j = C.judge([stage("hours", opt=[STOP]), stage("end", diff=["tree"])], [], [], NOFULL)
    assert j["verdict"] == "FAIL"                       # a stop in another stage does not explain the end
    j = C.judge([stage("hours", diff=["h"], opt=[STOP]), stage("end", diff=["tree"], upstream="hours differ")],
                [], [], NOFULL)
    assert j["verdict"] == "explained" and j["explained"][1]["because"] == "hours differ"
    assert C.judge([stage("end", diff=["tree"])], [], [], {"opt": True, "study": False})["verdict"] == "explained"
    assert C.judge([stage("end", opt=[STOP])], ["price"], [], NOFULL)["verdict"] == "FAIL"     # solver-free
    assert C.judge([stage("end", opt=[STOP])], [], ["same tree, other H"], NOFULL)["verdict"] == "FAIL"


def test_hourly_normalised():
    a = [dict(hour=0, toward=1, closed=2, phi_off=3, order={"1": .5}, solver=dict(status="optimal", seconds=1.2))]
    b = [dict(hour=0, order={"1": .5+1e-10}, solver=dict(status="optimal", seconds=9.9))]
    assert C.first_hour_diff(C.norm_hourly(a), C.norm_hourly(b)) is None
    b[0]["order"]["1"] = .5+1e-8
    assert C.first_hour_diff(C.norm_hourly(a), C.norm_hourly(b)) == 0
    assert C.first_hour_diff(C.norm_hourly(a), C.norm_hourly(a+a)) == 1
    assert C.first_hour_diff(C.norm_hourly(a), [dict(hour=0, order={"2": .5}, solver=dict(status="optimal"))]) == 0


def test_climbs_val0_mapping():
    hours = dict(n=2, max_passes=3, limit_hit=0, passes=[3, 1])
    end = dict(n=1, max_passes=9, limit_hit=1, passes=[9])
    assert C.climbs_val0(hours, end) == dict(n=3, max_passes=9, limit_hit=1, passes=[3, 1, 9])


def test_split_end_and_stopped_orders():
    cap = dict(log=[1, 2, 3], solves=[4, 5])
    search, cert = C.split_end(cap, dict(log=1, solves=2))
    assert search == dict(log=[1, 2], solves=[]) and cert == dict(log=[3], solves=[4, 5])
    hourly = [dict(hour=0, solver=dict(status="optimal")), dict(hour=1, solver=dict(status="time limit", J=1.,
                                                                                      bound=2.)),
              dict(hour=2, solver=dict(status="empty")), dict(hour=3, order=None)]
    got = C.hours_stopped([], [], hourly, 4.6)
    assert [x["hour"] for x in got] == [1] and C.order_counts(hourly) == {"optimal": 1, "time limit": 1, "empty": 1}


def test_no_seconds_and_pass_keys():
    assert C.no_seconds(dict(a=1, seconds=2, search_seconds=3, b=[dict(seconds=1, c=2)])) == dict(a=1, b=[dict(c=2)])
    p = [dict(added=1, reselect=None, removed=[], swaps=0, polish=0, polish_gain=None, seconds=3., log={})]
    assert C.pass_keys(p) == [dict(added=1, reselect=None, removed=[], swaps=0, polish=0, polish_gain=None, log={})]


def test_one_sided_capture_is_never_exact():
    """A stage captured on one side only cannot show every solve proved on both sides (9.3): never exact; nothing
    differing reads "equal", a difference with no stopped solve FAILs; `capture` names the stage."""
    one = dict(stage("end"), captured=dict(opt=3, study=0))
    j = C.judge([stage("hours"), one], [], [], NOFULL)
    assert j["verdict"] == "equal" and j["all_proved"] is False and j["capture"] == ["end: opt captured 3 solves, "
                                                                                     "study 0"]
    assert C.judge([dict(one, diff=["tree"])], [], [], NOFULL)["verdict"] == "FAIL"
    both = dict(stage("end"), captured=dict(opt=0, study=0))
    assert C.judge([both], [], [], NOFULL)["verdict"] == "exact"
    assert C.judge([dict(stage("end"), captured=dict(opt=2, study=5))], [], [], NOFULL)["verdict"] == "exact"
    assert C.one_sided(dict(opt=0, study=1)) and not C.one_sided(dict(opt=0, study=0))


def test_capture_counts():
    log = [dict(kind="node", step="s", **{"pass": 1}, size=3, status=2, gap=None) for _ in range(25)]
    log += [dict(kind="node", step="s", **{"pass": 1}, size=3, status=9, gap=1.) for _ in range(22)]
    hourly = [dict(solver=dict(status="optimal")), dict(solver=dict(status="time limit")), dict(order=None)]
    c = C.capture_counts(log, [[3, 1., 2, 0.], [4, 1., 9, .1]], 4.6, hourly)
    assert c == dict(proved=26, stopped=23, captured=49, orders_proved=1, orders_stopped=1)      # all, not 20


def scan_pass(nodes, best=None, price_h=None):
    return dict(added=0, reselect=None, removed=[], swaps=0, polish=0, polish_gain=None,
                log=dict(scans=[dict(best=best, raw_h=None, price_h=price_h, raw_best=None, nodes=nodes)]))


def test_narrow_scans_and_node_price_effect():
    narrow = dict(children=4, wide=False, gain_h=.9, price_h=1.15, w_h=1.15, priced_out=True, line=[1, 2, 3])
    wide = dict(children=12, wide=True, gain_h=9., price_h=4., w_h=4., priced_out=False)
    general = [scan_pass([narrow, wide], best=[0, 1, 2, 3, 4, 5, 6, 7, 8, 9], price_h=4.)]
    assert C.narrow_scans(general) == dict(scans=1, narrow=1, narrow_priced=1, narrow_kept_out=1, accepted=1,
                                           accepted_priced=1)
    w1 = [scan_pass([dict(narrow, price_h=0., priced_out=False), wide], best=[1, 2, 3], price_h=0.)]
    ev = lambda tree, H, passes: dict(tree=tree, H=H, moves=[], passes=passes, stop="stable")
    rows = [dict(feeder="F", setting="OPT", evidence=dict(opt=ev([[0, 1]], 10., general))),
            dict(feeder="F", setting="node_price=wide", evidence=dict(opt=ev([[0, 1], [1, 2, 3]], 9.5, w1))),
            dict(feeder="F", setting="node_price=none", evidence=dict(opt=ev([[0, 1]], 10., general)))]
    e = C.node_price_effect(rows)["F"]
    assert e["general vs wide"] == ["tree", "H", "pass logs"] and e["general vs none"] == []
    assert "differ in tree, H, pass logs" in C.node_price_text({"F": e})
    assert "same tree, H and pass logs" in C.node_price_text({"F": e})


# ------------------------------------------------------------------ check 8 on stub rows (no solver, no server)
def opt_row(o, point, feeder, outcome=None, log=(), solves=()):
    from opt import options, records
    x, k = options.xk(point)
    return records.plain(dict(
        schema=records.SCHEMA, key=dict(case=feeder, point=point, options_digest=options.digest(o)), point=point, x=x,
        k=k, options=dict(key=options.key(o)), registered=options.registration(o, point), constants=dict(M=4.6),
        case=dict(feeder=dict(name=feeder), n=4),
        start=dict(outcome=outcome or dict(found=[True], certified=[True]), passes=[],
                   solver=dict(log=list(log), solves=list(solves), log_full=False))))


def write_rows(d, rows):
    import json
    d.mkdir(parents=True, exist_ok=True)
    for i, r in enumerate(rows):
        (d/f"r{i}.json").write_text(json.dumps(r), encoding="utf-8")


def test_check8_lists_registered_rows_it_did_not_compare(tmp_path):
    """Registered rows whose study files this version does not read (VAL0's phase O rows, P2's PC rows) are listed as
    not compared and keep check 8 inconclusive (exit 2), never a pass."""
    from opt import options
    from opt.options import PRESETS
    rows_dir, study = tmp_path/"rows", tmp_path/"study"
    study.mkdir()
    write_rows(rows_dir, [opt_row(PRESETS["VAL0"], "8+0", "f1"), opt_row(PRESETS["P2"], "8+0", "f1")])
    got = C.check8(rows_dir, study)
    assert got["status"] == "inconclusive" and len(got["details"]["not_compared"]) == 2
    assert "registered rows not compared 2" in got["message"]
    assert {x["options"] for x in got["details"]["not_compared"]} == {options.key(PRESETS["VAL0"]),
                                                                       options.key(PRESETS["P2"])}


def test_check8_reads_5_plus_0_exact_where_proved(tmp_path):
    """5 + 0 (OPT: "exact where proved", DESIGN.md 4.6): a difference in the start outcome with every solve proved on
    both sides FAILs; with a stopped solve in the starts row's solve_log it is explained (inconclusive)."""
    import json
    import pytest
    from opt.options import PRESETS
    proved = dict(kind="node", step="s", **{"pass": 1}, size=3, status=2, gap=None)
    rows_dir, study = tmp_path/"rows", tmp_path/"study"
    write_rows(rows_dir, [opt_row(PRESETS["OPT"], "5+0", "f1", dict(found=[True], certified=[True]), [proved])])
    study.mkdir()

    def starts(log):
        S = dict(found=[False], certified=[True], solve_log=log)
        (study/"starts_OPT_s81.jsonl").write_text(json.dumps(dict(feeder="f1", splits={"1": dict(start=S)}))+"\n",
                                                  encoding="utf-8")
    starts([proved])
    with pytest.raises(C.CheckFailed) as e:
        C.check8(rows_dir, study)
    assert "every solve proved" in str(e.value.details["rows"][0]["fail"])
    starts([proved, dict(proved, status=9, gap=2.3)])
    got = C.check8(rows_dir, study)
    assert got["status"] == "inconclusive" and got["details"]["rows"][0]["verdict"] == "explained"
    starts([proved])
    (study/"starts_OPT_s81.jsonl").write_text(json.dumps(dict(feeder="f1", splits={"1": dict(start=dict(
        found=[True], certified=[True], solve_log=[proved]))}))+"\n", encoding="utf-8")
    got = C.check8(rows_dir, study)
    assert got["details"]["rows"][0]["verdict"] == "exact" and got["status"] == "pass"


def test_forms_effect_names_the_outputs_two_forms_changed():
    rec = dict(start_tree=[[0, 1]], hourly=[dict(order=1)], climbs=dict(start=0), tree=[[0, 1]], H=1., path="N",
               end_logs=[None])
    rows = [dict(case="D3 dual", opt_record=rec),
            dict(case="D1 dual", opt_record=dict(rec, climbs=dict(start=2), tree=[[0, 1], [1, 2, 3]], H=.5)),
            dict(case="D3 dual wide", opt_record=dict(rec))]
    assert C.forms_effect(rows, "D3 dual", "D1 dual") == ["climbs", "kept tree", "H"]
    assert C.forms_effect(rows, "D3 dual", "D3 dual wide") == []
    assert C.forms_effect(rows, "D3 dual", "D0 dual") is None
    assert ("D3 dual", "D3 dual wide") in C.FORM_PAIRS6


def test_check8_5_plus_0_leaves_out_the_starts_questions(tmp_path):
    """The starts row's solves of step "questions" (P.ask, which the opt start does not run) never explain a 5 + 0
    difference: with every other solve proved on both sides the difference FAILs; the opt side is read from its
    solver log alone (each node MIQP is a log entry there, as in the starts row's solve_log)."""
    import json
    import pytest
    from opt.options import PRESETS
    proved = dict(kind="node", step="generation", **{"pass": 1}, size=3, status=2, gap=None)
    asked = dict(proved, step="questions", status=9, gap=2.3)
    rows_dir, study = tmp_path/"rows", tmp_path/"study"
    write_rows(rows_dir, [opt_row(PRESETS["OPT"], "5+0", "f1", dict(found=[True], certified=[True]), [proved],
                                  solves=[[3, 1., 2, 0.]])])                # the same node MIQP, once more
    study.mkdir()
    S = dict(found=[False], certified=[True], solve_log=[proved, asked])
    (study/"starts_OPT_s81.jsonl").write_text(json.dumps(dict(feeder="f1", splits={"1": dict(start=S)}))+"\n",
                                              encoding="utf-8")
    with pytest.raises(C.CheckFailed) as e:
        C.check8(rows_dir, study)
    row = e.value.details["rows"][0]
    assert row["verdict"] == "FAIL" and row["solver"]["study_left_out"] == 1
    assert row["solver"]["start"] == dict(opt=dict(proved=1, stopped=0, captured=1),
                                          study=dict(proved=1, stopped=0, captured=1))


def d8_pair(tmp_path, wrong_log=True):
    """An OPT 8 + 0 opt row and its d8 study row that agree in every compared field, all solves proved."""
    import json
    from opt import options
    from opt.options import PRESETS
    o = PRESETS["OPT"]
    proved = dict(kind="node", step="generation", **{"pass": 1}, size=3, status=2, gap=None)
    price = dict(kind="p2", eta=.3, beta=1., N=40, eta_hours=None)
    r = opt_row(o, "8+0", "f1", dict(found=[True], certified=[True]), [proved], [[3, 1., 2, 0.]])
    r["case"]["feeder"] = dict(name="f1", n=4)
    r["start"].update(tree=[[0, 1], [2, 3]], stop="stable", load=False, price=dict(price, alpha=.1, T=192, leaves=4))
    reg = options.registration(o, "8+0")
    assert any(f.endswith(".log (wrong-cert output: the d8 and d6 rows)") for f in reg["files"])
    if not wrong_log:
        r["registered"] = dict(reg, files=[f for f in reg["files"] if ".jsonl" in f])
    s = dict(feeder=dict(name="f1", n=4), penalty=price, load_modelled=False,
             arms=dict(W2=dict(tree=[[0, 1], [2, 3]], found=[True], certified=[True], stop="stable", solve_log=[proved],
                               node_solves=[[3, 1., 2, 0.]], passes=[])))
    study = tmp_path/"study"
    study.mkdir(parents=True, exist_ok=True)
    (study/"d8_OPT_s81.jsonl").write_text(json.dumps(s)+"\n", encoding="utf-8")
    write_rows(tmp_path/"rows", [r])
    return tmp_path/"rows", study


def test_check8_x0_with_an_unread_registered_file_is_inconclusive(tmp_path):
    """An 8 + 0 row compared exact on its d8 row still leaves its registered wrong-certificate log unread (step 13):
    listed under files_not_read and the check is inconclusive, not a pass; with only the d8 file registered it passes."""
    rows_dir, study = d8_pair(tmp_path)
    got = C.check8(rows_dir, study)
    assert got["details"]["rows"][0]["verdict"] == "exact" and got["status"] == "inconclusive"
    assert len(got["details"]["files_not_read"]) == 1 and not got["details"]["not_compared"]
    assert "compared rows with files not read 1" in got["message"]
    rows_dir, study = d8_pair(tmp_path/"b", wrong_log=False)
    assert C.check8(rows_dir, study)["status"] == "pass"
