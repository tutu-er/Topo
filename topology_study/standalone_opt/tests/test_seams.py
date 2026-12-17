"""Check 2's static audit as a test (DESIGN.md section 10, test_seams.py), the KERNEL.json hashes, and the price
seams at the kernel boundary (no solver: tiny arrays)."""
from __future__ import annotations

import ast
import hashlib
import json

import pytest

from checks import check_opt
from gen import profiles
from opt import core

KERNEL = profiles.KERNEL_DIR


def test_static_audit_clean():
    bad, info = check_opt.audit()
    assert bad == []
    assert info["files"]["kernel"] > 20 and info["core_mentions"] > 50


def test_kernel_json_hashes_match_the_files():
    info = json.loads((KERNEL/"KERNEL.json").read_text(encoding="utf-8"))
    assert info["study_rev"] == profiles.STUDY_REV
    for rel, sha in info["files"].items():
        assert hashlib.sha256((KERNEL/rel).read_bytes()).hexdigest() == sha, rel
    py = {x.relative_to(KERNEL).as_posix() for x in KERNEL.rglob("*.py") if "__pycache__" not in x.parts}
    assert py <= set(info["files"])                      # no kernel module outside the record
    assert tuple(info["dropped_files"]) == profiles.KERNEL_DROPPED
    assert [s["id"] for s in info["seams"]] == [s.id for s in profiles.KERNEL_SEAMS]


def test_kernel_files_are_lf():
    for x in KERNEL.rglob("*"):
        if x.is_file() and "__pycache__" not in x.parts:
            assert b"\r" not in x.read_bytes(), x


def test_kernel_imports_cleanly():
    mods = core.kernel_modules()
    assert "method/model.py" in mods and "runs/probe_cert.py" in mods and "runs/node_probe2.py" in mods


def test_seamed_signatures():
    """The price (and st, and the climbs) are required keywords of the seamed definitions."""
    import inspect
    kw = lambda f: {n for n, p in inspect.signature(f).parameters.items()
                    if p.kind is p.KEYWORD_ONLY and p.default is p.empty}
    assert kw(core.Model.__init__) == {"price"}
    assert kw(core.model_of) == {"price"} and kw(core.first_tree) == {"price"}
    assert kw(core.refit.__globals__["identify"]) == {"price"}            # identify, as refit calls it
    assert kw(core.refit) == {"st", "price"} and kw(core.day_end) == {"st", "price"}
    assert kw(core.probe_day) == {"price", "start_climb", "switch_climb"}
    assert core.DAY_MODEL == [] and not hasattr(core.probe_cert, "START_CLIMB")
    assert not hasattr(core.node_probe2, "ST") and not hasattr(core.model_mod, "PENALTY")


def test_folded_values():
    """The FIXES' values and the folded switches (section 8.1) as the kernel holds them."""
    assert core.CAPS[core.ARM] == (2000., 30000.)
    assert core.PREV_POLISH == core.M == 4.6
    assert core.PS.psi == 20000./core.M
    assert core.HOMES == 12 and core.CLIMB == 10 and core.SECONDS == 60.
    tree = ast.parse((KERNEL/"runs"/"probe_cert.py").read_text(encoding="utf-8"))
    names = {n.id for n in ast.walk(tree) if isinstance(n, ast.Name)}
    assert not names & {"ATTACH", "AIM_LOG", "RANDOM", "DEVICES"}          # folded switches: no name left


def _arrays(T=48, n=4):
    import numpy as np
    rng = np.random.default_rng(0)
    P = rng.normal(.5, .2, (T, n))
    return P, .3*P+rng.normal(0., .05, (T, n)), rng.normal(.01, .002, (T, n)), 1.+rng.normal(0., .001, T)


def test_model_needs_its_price():
    make = core.Model                                    # attribute call: audit (a) checks bare Model( calls only
    with pytest.raises(TypeError):
        make(*_arrays())
    m = make(*_arrays(), price=("p2", None))
    assert m.penalty == "p2" and m.eta_hours is None and m.eta is not None and m.beta > 0


def test_model_price_kinds():
    make = core.Model
    with pytest.raises(ValueError) as e:
        make(*_arrays(), price=("x", None))
    assert "PTID_" not in str(e.value)
    with pytest.raises(ValueError):
        make(*_arrays(T=48), price=("p2", 49))
    m = make(*_arrays(T=48), price=("p2", 24))
    assert m.eta_hours == 24
    o = make(*_arrays(T=48), price=("orig", 49))          # orig ignores eta_hours > T
    assert o.eta is None


def test_seam_audit_parts():
    """span_sides maps a replacement, a deletion and an insertion next to it."""
    spans = [dict(seam="D", offset=5, old="xyz", new=""), dict(seam="A", offset=0, old="abcde", new="abcdeQQ")]
    sides = check_opt.span_sides(spans)
    assert sides[0] == ((5, 8), (7, 7))                  # the deletion: its old text in the unseamed text
    assert sides[1] == ((0, 5), (0, 7))


@pytest.mark.parametrize("rel, code, n", [
    ("opt/x.py", "core.model_of(data)\n", 1),
    ("opt/x.py", "core.model_of(data, price=p)\n", 0),
    ("kernel/runs/x.py", "m = Model(P, Q, Y, V0sq)\n", 1),
    ("kernel/runs/x.py", "with gp.Model(env=env()) as m:\n    pass\n", 0),       # Gurobi's Model: not ours
    ("opt/x.py", "node_probe2.refit(data, 60.)\nprobe_day(f, sim)\nday_end(f)\nidentify(P)\nfirst_tree(P)\n", 5),
])
def test_audit_priced_finds_a_missing_price(rel, code, n):
    assert len(check_opt.audit_priced(rel, ast.parse(code))) == n


@pytest.mark.parametrize("code, n", [
    ("ST = 1\n", 2),                                     # a module binding, and an ST name
    ("def f():\n    return node_probe2.ST.loop_polish\n", 1),
    ("def f():\n    return START_CLIMB\n", 1),
    ("class Model:\n    def __init__(self, price):\n        PENALTY, ETA_HOURS = price\n        self.k = PENALTY\n", 0),
    ("class Model:\n    def other(self):\n        return PENALTY\n", 1),
    ("def f():\n    global SWITCH_CLIMB\n", 1),
])
def test_audit_gone_finds_the_old_globals(code, n):
    assert len(check_opt.audit_gone("kernel/method/model.py", ast.parse(code))) == n


@pytest.mark.parametrize("rel, code, n", [
    ("kernel/method/identify.py", check_opt.ENV_KERNEL["method/identify.py"], 0),
    ("kernel/method/model.py", check_opt.ENV_KERNEL["method/identify.py"], 1),      # allowed in identify only
    ("kernel/method/model.py", 'import os\nX = os.environ.get("A", "b")\n', 1),
    ("opt/x.py", "import os\ndef f():\n    return os.getenv('A')\n", 1),
    ("checks/oracle.py", "import os\ndef child_env():\n    return dict(os.environ)\n", 0),
    ("checks/oracle.py", "import os\ndef other():\n    return dict(os.environ)\n", 1),
])
def test_audit_environ_allow_list(rel, code, n):
    assert len(check_opt.audit_environ(rel, ast.parse(code))) == n


@pytest.mark.parametrize("code, n", [
    ("from kernel.runs import probe_cert\n", 1),
    ("def f():\n    import kernel.method.model as m\n", 1),
    ("import importlib\nimportlib.import_module('kernel.runs.probe_cert')\n", 1),
    ("from opt import core\nfrom . import core as c\n", 0),
])
def test_audit_imports_finds_kernel_imports(code, n):
    assert len(check_opt.audit_imports("opt/x.py", ast.parse(code))) == n


def test_core_uses_reads_both_forms(tmp_path, monkeypatch):
    (tmp_path/"opt").mkdir()
    (tmp_path/"opt"/"x.py").write_text("from . import core\na = core.CLIMBS\nb = core.probe_cert.CLIMB\n")
    monkeypatch.setattr(check_opt, "HERE", tmp_path)
    assert check_opt.core_uses(["opt/x.py"]) == {("CLIMBS", None), ("probe_cert", None), ("probe_cert", "CLIMB")}


def test_check_opt_has_no_kernel_import():
    tree = ast.parse((check_opt.HERE/"checks"/"check_opt.py").read_text(encoding="utf-8"))
    assert check_opt.audit_imports("checks/check_opt.py", tree) == []
