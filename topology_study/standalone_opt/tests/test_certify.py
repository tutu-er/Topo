"""The certificate contract (DESIGN.md 6.5 and 10, test_certify.py): opt/certify.py is leader_fixed.certs and
wrong_cert_check's false_cabinets and certify_all statement for statement (their in-body imports dropped, the names
read through core); on a tiny fake model and feeder, a cabinet line with and without leaf n is one false entry, `full`
keeps the decided entries with gaps rounded to 2, and a false line over n/2 is certified in both outcome and the full
check. No solver: node_probe2.certify (and core's binding of it) is replaced by a stub."""
from __future__ import annotations

import ast

import pytest

from gen import profiles, source
from opt import certify, core

STUDY = "topology_study/experiments/node_miqp/diagnostics/"
CORE_NAMES = {"canonical", "cabinet_lines", "truth", "certify", "outcome", "SECONDS"}   # read as core.<name> here


class Core(ast.NodeTransformer):
    """The study's body with its imports dropped and the kernel names read as core.<name>."""

    def visit_ImportFrom(self, node):
        return None

    def visit_Name(self, node):
        if node.id in CORE_NAMES and isinstance(node.ctx, ast.Load):
            return ast.copy_location(ast.Attribute(value=ast.Name(id="core", ctx=ast.Load()), attr=node.id,
                                                   ctx=ast.Load()), node)
        return node


def body(fn):
    """ast.dump of a function's statements, without its docstring."""
    stmts = [s for s in fn.body if not (isinstance(s, ast.Expr) and isinstance(s.value, ast.Constant)
                                        and isinstance(s.value.value, str))]
    return [ast.dump(s) for s in stmts]


def study_function(path, name):
    tree = ast.parse(source.blob(profiles.STUDY_REV, STUDY+path).decode("utf-8"))
    fn = next(x for x in tree.body if isinstance(x, ast.FunctionDef) and x.name == name)
    fn = ast.fix_missing_locations(Core().visit(fn))
    return fn


def opt_function(name):
    tree = ast.parse(open(certify.__file__, encoding="utf-8").read())
    return next(x for x in tree.body if isinstance(x, ast.FunctionDef) and x.name == name)


@pytest.mark.parametrize("path, study, mine", [("wrong_cert_check.py", "false_cabinets", "false_cabinets"),
                                               ("wrong_cert_check.py", "certify_all", "certify_all"),
                                               ("leader_fixed.py", "certs", "certificate")])
def test_statement_for_statement(path, study, mine):
    theirs, ours = study_function(path, study), opt_function(mine)
    assert [a.arg for a in theirs.args.args] == [a.arg for a in ours.args.args]
    assert body(theirs) == body(ours)


class F:
    """A fake feeder of 8 meters: laterals (0, 1), (2, 3), (4, 5), (6, 7) and one true cabinet line (4, 5, 6, 7)."""
    n = 8
    flat = [(0, 1), (2, 3), (4, 5), (6, 7)]

    def truth(self):
        return core.canonical([*self.flat, (4, 5, 6, 7)]), self.flat, None

    def root_lines(self):
        return [(4, 5, 6, 7)]


class FakeModel:
    def __init__(self, n=8):
        self.n, self.leaves, self.N = n, n, 100


def stub(decided_lines, calls):
    """A certify stub: decided for the lines in decided_lines; records each call's line."""
    def fake(model, tree, line, n, seconds=60.):
        calls.append(tuple(line))
        ok = tuple(line) in decided_lines
        return dict(node="decided" if ok else "open", node_gap=5.123456 if ok else 1.987654, meter_gap=7.004999,
                    decided=ok)
    return fake


def no_outcome(model, tree, f, seconds):
    return dict(certified=[], found=[], wrong=0)


def test_one_false_entry_per_grouping():
    n = F.n
    tree = [(0, 1), (2, 3), (0, 1, 2, 3), (0, 1, 2, 3, n)]     # the cabinet line with and without leaf n
    lines, false = certify.false_cabinets(F(), tree)
    assert lines == core.canonical(tree)
    assert list(false) == [(0, 1, 2, 3)]                       # keyed by the meter grouping: one entry
    assert false[(0, 1, 2, 3)] in ((0, 1, 2, 3), (0, 1, 2, 3, n))


def test_full_keeps_decided_entries_rounded(monkeypatch):
    calls = []
    tree = [(0, 1), (2, 3), (4, 5), (0, 1, 2, 3), (0, 1, 2, 3, 4, 5)]     # two false cabinet lines
    monkeypatch.setattr(core, "certify", stub({(0, 1, 2, 3)}, calls))
    monkeypatch.setattr(core, "outcome", no_outcome)
    _, s = certify.certificate(FakeModel(), tree, F())
    assert calls == [(0, 1, 2, 3), (0, 1, 2, 3, 4, 5)]
    assert (s["false_cabinets"], s["full_wrong"]) == (2, 1)
    assert s["full"] == [dict(line=[0, 1, 2, 3], size=4, decided=True, node="decided", node_gap=5.12, meter_gap=7.0)]


def test_no_false_cabinet_no_full_check(monkeypatch):
    calls = []
    fake = stub({(4, 5, 6, 7)}, calls)
    monkeypatch.setattr(core.node_probe2, "certify", fake)     # outcome's own reference
    monkeypatch.setattr(core, "certify", fake)                  # certify_all's (through core)
    tree = [(0, 1), (2, 3), (4, 5), (6, 7), (4, 5, 6, 7)]
    o, s = certify.certificate(FakeModel(), tree, F())
    assert calls == [(4, 5, 6, 7)]                              # outcome's certificate of the true cabinet only
    assert o["found"] == [True] and o["certified"] == [True]
    assert s == dict(certified=1, found=1, wrong=0, false_cabinets=0, full_wrong=0, full=[])


def test_big_false_line_certified_twice(monkeypatch):
    """A false line over n/2 meters: in outcome's extra_big (the kernel's own outcome, with node_probe2.certify
    stubbed) and in the full check; not deduplicated (as the study)."""
    calls = []
    fake = stub({(0, 1, 2, 3, 4, 5)}, calls)
    monkeypatch.setattr(core.node_probe2, "certify", fake)
    monkeypatch.setattr(core, "certify", fake)
    tree = [(0, 1), (2, 3), (4, 5), (0, 1, 2, 3, 4, 5)]
    o, s = certify.certificate(FakeModel(), tree, F())
    assert [x["line"] for x in o["extra_big"]] == [[0, 1, 2, 3, 4, 5]] and o["wrong"] == 1
    assert calls == [(0, 1, 2, 3, 4, 5), (0, 1, 2, 3, 4, 5)]
    assert (s["wrong"], s["full_wrong"], s["false_cabinets"], s["found"], s["certified"]) == (1, 1, 1, 0, 0)
