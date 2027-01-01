"""equivalence/compare.py must see every difference: the last bit of a number, an order, a question, a missing field."""
import copy
import importlib.util
import math
from pathlib import Path

import pytest

HERE = Path(__file__).resolve().parents[2]/"equivalence"


def module(name):
    spec = importlib.util.spec_from_file_location("equivalence_"+name, HERE/f"{name}.py")
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


TRACE = dict(code="a", case="c", method="PROP", work=10., readings="r", end_gaps={"x": 1.234},
             hours=[dict(hour=0, H={"T": 3125.0921322081967, "x": 3127.}, kappa={"x": .5}, order={"3": .01}, cost=1.2,
                         solver=[10., 12., 2], expected={"x": .3}, trees={"T": [[0, 1]], "x": [[0, 2]]})],
             dual=dict(path="new", H_new=3125.0921322081967, tree=[[0, 1], [2, 3]]))


def change(**at):
    t = copy.deepcopy(TRACE)
    for path, value in at.items():
        *way, last = path.split("__")
        x = t
        for k in way:
            x = x[int(k)] if isinstance(x, list) else x[k]
        if value is None:
            del x[last]
        else:
            x[last] = value
    return t


@pytest.mark.parametrize("other,word", [
    (change(dual__H_new=math.nextafter(3125.0921322081967, 9999.)), "/dual/H_new"),
    (change(hours__0__H__T=3125.092132208197), "/hours/0/H/T"),
    (change(hours__0__order={"3": .01, "4": .01}), "/hours/0/order/4"),
    (change(hours__0__trees__x=[[0, 3]]), "/hours/0/trees/x"),
    (change(hours__0__kappa=None), "/hours/0/kappa"),
    (change(hours__0__solver=[10., 12., 9]), "/hours/0/solver/2"),
    (change(dual__path="leader"), "/dual/path"),
    (change(dual__tree=[[0, 1]]), "/dual/tree"),
    (change(end_gaps={"x": 1.245}), "/end_gaps/x"),
    (change(hours=[]), "/hours")])
def test_a_difference_is_seen(other, word):
    bad, only = module("compare").compare(copy.deepcopy(TRACE), other)
    assert any(p.startswith(word) for p, *_ in bad), (bad, only)


def test_the_coarser_fields_still_count():
    """What the study logs in less detail: a difference beyond that detail is seen, one within it is not."""
    C = module("compare")
    full = copy.deepcopy(TRACE)
    full["hours"][0]["kwh"] = 9.738170635831642
    full["dual"].update(model=dict(sigma2=1.), new=dict(passes=[dict(new=[[3, 4], [5, 6]], swaps=0)], stop="stable"))
    short = copy.deepcopy(TRACE)
    short["hours"][0]["kwh"] = 9.7382
    short["dual"]["new"] = dict(passes=[dict(new=2, swaps=0)], stop="stable: a pass left the tree unchanged")
    assert C.compare(short, full) == ([], [])
    for spoil, word in ((lambda t: t["hours"][0].update(kwh=9.7383), "/hours/0/kwh"),
                        (lambda t: t["dual"]["new"]["passes"][0].update(new=3), "/dual/new/passes/0/new"),
                        (lambda t: t["dual"]["new"].update(stop="pass limit"), "/dual/new/stop"),
                        (lambda t: t["hours"][0].update(solver=[]), "/hours/0/solver")):
        other = copy.deepcopy(short)
        spoil(other)
        assert word in [p for p, *_ in C.compare(other, full)[0]]


def test_the_weights_count_for_prop_and_not_for_a_spending_rule():
    C = module("compare")
    for method, seen in (("PROP", True), ("NOORD", True), ("RAND-H", False), ("RAND-F", False), ("EXC", False)):
        a = copy.deepcopy(dict(TRACE, method=method))
        b = copy.deepcopy(a)
        a["hours"][0].update(weight={"q": 1.}, kept={"1": [[0., 0.]]})
        b["hours"][0].update(weight={"q": 2.}, kept={})
        assert bool(C.compare(a, b)[0]) is seen, method


def test_equal_traces_pass_and_only_named_notes_are_left_out():
    C = module("compare")
    bad, only = C.compare(copy.deepcopy(TRACE), change(code="b", source="s", hours__0__solver=[10., 12., "optimal"],
                                                       end_gaps={"x": 1.23}))
    assert bad == [] and only == []
    bad, only = C.compare(copy.deepcopy(TRACE), change(readings=None))
    assert only == ["readings"]
