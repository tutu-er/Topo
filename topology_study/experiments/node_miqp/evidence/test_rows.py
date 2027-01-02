"""The reader of the production package's rows (rows.py, ../validation/rows.py).

    python -B test_rows.py                       every fault that the checks are there for, made on purpose: each must be refused. No archive is needed
    python -B test_rows.py RUNS [WORKERS]        also every stored probing day with the adopted settings (CLN, BMK, LYN), written in the package's form and read back: the records must be those of RUNS/EVID/adopted.json, and
                                                 the printed tables of CLN and BMK must be tables/q4_matched_adopted.csv

The path is that of rows.py. The stored days were made by the study's code, so the second test compares two ways from the same runs to the same tables: adopted.py and rows.py."""

import copy
import csv
import json
import math
import re
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import rows as W
from ptid.prop.evaluation.accuracy import accuracy
from ptid.prop.evaluation.certificates import count, eligible
from ptid.prop.evaluation.economics import economics
from ptid.prop.identification.sets import canonical
from ptid.prop.probing.orders import cap_kw
from ptid.prop.resources.cases import case_of
from validation import rows as V
from validation.settings import Refused

CODE = dict(package="ptid.prop", sha256="0123456789abcdef")
NONE = dict(solves=0, proved=0, stopped=0, gaps_h=[], status={}, unknown=0, open_by_margin=0)
plain = lambda x: json.loads(json.dumps(x))


def solves(log):
    """A stored solve log as the package's summary: the search's MIQPs only."""
    out = {}
    for name, kind in (("search_tree", "tree"), ("search_node", "node")):
        xs = [x for x in log if x["kind"] == kind and x.get("step") != "certificate"]
        ends = [x for x in xs if x["status"] != 2]
        gaps = [x["gap"] for x in ends]
        out[name] = dict(solves=len(xs), proved=len(xs)-len(gaps), stopped=len(gaps), gaps_h=gaps, status={str(s): sum(x["status"] == s for x in ends) for s in sorted({x["status"] for x in ends})},
                         unknown=sum(g is None for g in gaps), open_by_margin=sum(g is not None and g >= 4.6 for g in gaps))
    return dict(out, test_node=NONE, repaired=0)


def evaluated(name, days, tree, certified, **about):
    """The package's evaluation of a tree. certified: the lines that passed the test."""
    case = case_of(name, 24*days)
    tests = [dict(line=list(C), node_gap=9. if tuple(C) in certified else 1., move_gap=9., certified=tuple(C) in certified) for C in eligible(tree, case.n)]
    return dict(case=name, days=days, **about, code=CODE, settings=copy.deepcopy(V.SETTINGS), units=dict(bound_pu=1.), tree=[list(C) for C in canonical(tree)], unmetered_load=None, accuracy=accuracy(tree, case),
                certificates=tests, certificate_count=count(tests, case), certificate_solver=dict(search_tree=NONE, search_node=NONE, test_node=NONE, repaired=0))


def rewritten(day_row, end, method, rep, paid=None):
    """A stored probing day (day.jsonl, end.json) in the package's form. paid: {hour: CNY settled} of PROP's day, for a spending rule."""
    name, S = day_row["feeder"], day_row["splits"]["1"]
    n, day, T, Z = case_of(name, S["hours"]).n, S["days"][0], end["trees"], end["cert_source"]["D"]
    hours = []
    for h in day["hourly"]:
        d, b = dict(h.get("delivery") or dict(settled=0., kwh_accepted=0., kwh_delivered=0., kwh_short=0.)), {}
        d.update(outside=0, kwh_accepted=sum(map(abs, h["order"].values())))                    # an offer's kW is its kWh
        for k, most, rounding in (("kwh_delivered", d["kwh_accepted"], 1e-3), ("settled", h["cost"], 1e-3)):               # the old log's rounding can put a fully delivered order above what was accepted
            assert d[k] <= most+rounding, (name, h["hour"], k, d[k], most)
            d[k] = min(d[k], most)
        if h.get("solver"):
            b = dict(h["solver"], status={"optimal": 2, "time limit": 9}[h["solver"]["status"]])
        elif h.get("baseline"):
            b = {k: h["baseline"][k] for k in ("stop", "status") if k in h["baseline"]}
        hours.append(dict(hour=h["hour"], rebuilt=h["asked"], gaps=h["open"], kappa={}, order={i: kw/V.BASE_KW for i, kw in h["order"].items()}, cost=h["cost"], delivery=d, **(dict(buyer=b) if b else {})))
    rule = method if paid is None else dict(rule=method, repetition=rep, plan={str(h): c for h, c in paid.items()}, unspent=0.)
    record = dict(hours=hours, leader=T["L0"], leader_name="T", asked=[], end_gaps={}, start_junctions=0, cap_kw=cap_kw(n), rule=rule, solver={}, seconds=S["seconds"])
    runs = {k: dict(start=T[f"{q}0"], tree=T[f"{q}:every"], H=end["runs"][f"{q}:every"]["H"], passes=[], stop="stable") for k, q in (("new", "N"), ("leader", "L"))}
    path = {"N": "new", "L": "leader"}[end["why"]["D"]["path"]]
    log = [x for k, v in end["solve_log"].items() if k != "certificate" for x in v]
    roots = [tuple(sorted(r)) for r in W.C.case(name).root_lines()]
    flags, full = W.K.day_answers(end, day)
    good = {r for r, c in zip(roots, flags) if c} | {tuple(sorted(x)) for x in full["wrong_lines"]}
    return plain(dict(evaluated(name, S["hours"]//24, T["D"], good, method=method, repetition=rep), eta_hours=S["penalty"]["eta_hours"], economics=economics(record), day=record,
                      end=dict(path=path, H=runs[path]["H"], H_new=runs["new"]["H"], H_leader=runs["leader"]["H"], runs=runs, solver=solves(log), seconds=end["seconds"])))


# ------------------------------------------------------------------ faults made on purpose
def made():
    """Two rows of one case, made without a solve: PROP's day and a RAND-H day that follows it; and an ordinary-days row."""
    name = "main_edp_dev_A1_0_n52_s81"
    tree = W.C.case(name).truth()[0]
    roots = {tuple(sorted(r)) for r in W.C.case(name).root_lines()}
    hour = lambda h: dict(hour=h, rebuilt=False, gaps={}, kappa={}, order={}, cost=0., delivery=dict(settled=0., kwh_accepted=0., kwh_delivered=0., kwh_short=0., outside=0))

    def day(method, rule):
        H = [hour(h) for h in range(24)]
        H[3].update(order={"4": .01}, cost=3., gaps={"L0 none": 1.}, delivery=dict(settled=2., kwh_accepted=2., kwh_delivered=1.5, kwh_short=.5, outside=0),
                    buyer=dict(J=5., bound=5., status=2) if method == "PROP" else dict(stop="target"))
        d, one = dict(hours=H, leader=tree, cap_kw=10., rule=rule, seconds=1.), dict(start=tree, tree=tree, H=10.)
        return dict(evaluated(name, 6, tree, roots, method=method, repetition=1), eta_hours=120, economics=economics(d), day=d,
                    end=dict(path="new", H=10., H_new=10., H_leader=10., runs=dict(new=one, leader=one), solver=solves([]), seconds=1.), start=dict(tree=tree, seconds=1., solver=solves([])))
    return plain([day("PROP", "PROP"), day("RAND-H", dict(rule="RAND-H", repetition=1, plan={"3": 2.}, unspent=0.)),
                  dict(evaluated(name, 6, tree, roots, method="ordinary days"), search=dict(solver=solves([]), seconds=1., stop="stable", passes=[{}]))])


def read(rows, folder):
    p = Path(folder)/"rows.jsonl"
    p.write_text("".join(json.dumps(r)+"\n" for r in rows), encoding="utf-8")
    return W.records([p])


def refused(rows, folder):
    try:
        read(rows, folder)
    except Refused as x:
        return str(x)
    return None


def test_right_rows_pass(tmp):
    R, files, code = read(made(), tmp)
    assert code == CODE and files["rows.jsonl"]["rows"] == 3
    got = {(r["point"], r["method"]): r for r in R}
    assert set(got) == {("5+1", "PROP"), ("5+1", "RAND-H"), ("6+0", "PROP"), ("5+0", "PROP")}
    p = got["5+1", "PROP"]
    assert (p["kept"], p["exact"], p["certified"], p["false_cert"], p["settled"], p["orders"], p["util"], p["order_status"]) == (52, 1, 1, 0, 2., 1, [.2], {"optimal": 1})
    assert got["5+1", "RAND-H"]["spend_ratio"] == 1. and "certified" not in got["5+0", "PROP"]
    text = W.tables(R)
    assert "| homes: PROP | 1 | 100.00 |" in text and "## 5+1" in text


def test_every_fault_is_refused(tmp):
    P, D, O = 0, 1, 2
    change = {
        "a setting": lambda r: r[P]["settings"].update(ORDER_SECONDS=30.), "a missing setting": lambda r: r[P]["settings"].pop("M"), "a new setting": lambda r: r[P]["settings"].update(KAPPA_MIN=.25),
        "a setting of ordinary days": lambda r: r[O]["settings"].update(NODE_SECONDS=240.), "the unit": lambda r: r[P]["units"].update(bound_pu=2.), "no code": lambda r: r[P].pop("code"),
        "another code": lambda r: r[D]["code"].update(sha256="f"*16), "a reserved seed": lambda r: r[P].update(case="main_edp_dev_A1_0_n52_s93"), "a method": lambda r: r[D].update(method="EXCH"),
        "the cap": lambda r: r[P]["day"].update(cap_kw=11.), "above the cap": lambda r: r[P]["day"]["hours"][3]["order"].update({"5": .05}), "DUAL's rule": lambda r: r[P]["end"].update(H_leader=9.),
        "a score": lambda r: r[P]["end"]["runs"]["leader"].update(H=9.), "DUAL's start": lambda r: r[P]["end"]["runs"]["leader"].update(start=r[P]["tree"][1:]), "the tree": lambda r: r[P].update(tree=r[P]["tree"][1:]),
        "the accuracy": lambda r: r[P]["accuracy"].update(kept=51), "a certificate": lambda r: r[P]["certificates"][0].update(certified=False), "a certificate left out": lambda r: r[P]["certificates"].pop(),
        "the certificates' count": lambda r: r[O]["certificate_count"].update(correct=0), "the money": lambda r: r[P]["economics"].update(settled=3.), "an hour's money": lambda r: r[P]["day"]["hours"][3]["delivery"].update(settled=5.),
        "an hour": lambda r: r[P]["day"]["hours"].pop(), "eta": lambda r: r[P].update(eta_hours=144), "a second row": lambda r: r.append(copy.deepcopy(r[P])), "another plan": lambda r: r[D]["day"]["rule"].update(plan={"3": 4.}),
        "without PROP": lambda r: r.pop(P), "another start": lambda r: r[D]["start"].update(tree=r[P]["tree"][1:]), "a repetition left out": lambda r: (r[D].update(repetition=2), r[D]["day"]["rule"].update(repetition=2)),
        "a device outside its limits": lambda r: r[P]["day"]["hours"][3]["delivery"].update(outside=1), "a field": lambda r: r[P].update(note="x")}
    for what, f in change.items():
        r = made()
        f(r)
        assert refused(r, tmp), f"not refused: {what}"
    for name, text in (("broken.jsonl", json.dumps(made()[0])[:-40]), ("empty.jsonl", ""), ("x.jsonl.refused", json.dumps(made()[0]))):
        (Path(tmp)/name).write_text(text, encoding="utf-8")
        try:
            V.read([Path(tmp)/name])
        except Refused:
            continue
        raise AssertionError(f"not refused: {name}")


# ------------------------------------------------------------------ the stored days
def near(a, b, tol):
    return a == b if not (isinstance(a, float) or isinstance(b, float)) else a is not None and b is not None and math.isclose(a, b, rel_tol=1e-9, abs_tol=tol)


TOL = dict(short=.013, accepted=.013, hourly_cost=.0051, util=1.01e-4)                          # the stored hours hold kWh with three decimals
UNKNOWN = ("group", "beta", "violations", "at_limit", "over", "false_cert_lines", "cert_reused")
ONE_MORE = ("cert_untested", "certified", "cert_outside")                                       # a true line that is a junction line only of the found tree: the package tests it, the study's runs did not


def one(job):
    """(the record of one stored day, read through the package's form; its differences from adopted.json's)."""
    folder, method, rep, paid_by, want = job
    load = lambda p: json.loads(Path(p).read_text(encoding="utf-8").splitlines()[0])
    r, (end,) = load(Path(folder)/"day.jsonl"), json.loads((Path(folder)/"end.json").read_text(encoding="utf-8")).values()
    paid = None
    if paid_by:
        paid = {h["hour"]: h["delivery"]["settled"] for h in load(Path(paid_by)/"day.jsonl")["splits"]["1"]["days"][0]["hourly"] if h["order"]}
    row = rewritten(r, end, method, rep, paid)
    try:
        V.check(row)
        got = plain(W.record(row, None if paid is None else sum(paid.values())))
    except Refused as x:
        return None, [str(x)]
    lost = [k for k in want if k not in got and k not in UNKNOWN]
    return got, [f"{k} is not in the new record" for k in lost]+[f"{k}: {got[k]}, adopted.json has {want[k]}" for k in want if k in got and k not in UNKNOWN and not (k in ONE_MORE and want["cert_untested"]) and not (
        all(near(a, b, TOL[k]) for a, b in zip(got[k], want[k])) and len(got[k]) == len(want[k]) if k in ("hourly_cost", "util") else
        all(near(a, b, 2e-3) for a, b in zip(got[k], want[k])) and len(got[k]) == len(want[k]) if k == "order_gaps" else near(got[k], want[k], TOL.get(k, 2e-3)))]


def printed(R):
    """What differs between the tables that the reader prints and the evidence package's table of matched spending (its rows but NOORD's, which ran once with the older code)."""
    cells = lambda line: [z.strip() for z in line.strip("| ").split(" | ")]
    text = W.tables([r for r in R if r["point"] == "5+1"]).splitlines()+[""]
    acc, _, cash = ([cells(z) for z in text[i+2:text.index("", i)]] for i in [k for k, z in enumerate(text) if z.startswith("| data and method")])
    with open(W.HERE/"tables/q4_matched_adopted.csv", encoding="utf-8", newline="") as g:
        want = [r for r in list(csv.reader(g))[1:] if "NOORD" not in r[0]]
    plain_ = lambda z: re.sub(r" \(\d+ true lines not tested\)", "", z)                              # ONE_MORE
    bad = [] if len(acc) == len(cash) == len(want) == 12 else [f"{len(acc)}, {len(cash)} rows, the package has {len(want)}"]
    for a, m, w in zip(acc, cash, want):
        mine = [*a, m[3], m[4] if "PROP" not in a[0] else "1"]
        bad += [f"{w[0]}: {x!r}, the package has {y!r}" for x, y in zip(mine, map(plain_, w)) if x != y]
    print(f"tables: {sum(map(len, want))} cells, {len(bad)} differ")
    return bad


def stored(runs, workers=4):
    """Every stored day of CLN, BMK and LYN. PSN has another value of the evidence, so it is no row of the adopted settings."""
    A = [r for r in json.loads((Path(runs)/"EVID/adopted.json").read_text(encoding="utf-8"))["records"] if r["group"][:3] in ("CLN", "BMK", "LYN")]
    jobs = []
    for r in A:
        g, short = Path(runs)/"PIPE"/r["group"]/"jobs", f"{r['layout']}_{r['draw']}_s{r['seed']}"
        tag = f"proposed_{short}" if r["group"][:3] == "LYN" else f"new_{short}" if r["method"] == "PROP" else f"{r['method']}{r['rep']}_{short}"
        jobs.append((str(g/tag), r["method"], r["rep"], str(Path(runs)/"PIPE"/r["group"].replace("BMK", "CLN")/"jobs"/f"new_{short}") if r["method"] != "PROP" else None, r))
    with ProcessPoolExecutor(workers) as pool:
        out = list(pool.map(one, jobs, chunksize=8))
    bad = [f"{r['group']} {r['method']} {r['rep']} {r['case']}: {'; '.join(x)[:400]}" for r, (_, x) in zip(A, out) if x]
    print(f"stored days read through the package's form: {len(A)}, {len(A)-len(bad)} give the record of adopted.json")
    if not bad:
        bad = printed([q for q, _ in out])
    print("\n".join(bad[:25]))
    return bool(bad)


if __name__ == "__main__":
    import tempfile
    for name, f in list(globals().items()):
        if name.startswith("test_"):
            with tempfile.TemporaryDirectory() as tmp:
                f(tmp)
            print("passed", name)
    sys.exit(stored(sys.argv[1], int(sys.argv[2]) if sys.argv[2:] else 4) if sys.argv[1:] else 0)
