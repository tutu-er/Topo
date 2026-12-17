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
    # imported names, the write functions, environb, getattr and vars() strings (the import itself is the hit)
    ("kernel/method/model.py", 'from os import environ\nX_ENV = environ.get("FOO", "")\n', 1),
    ("opt/x.py", 'from os import environ as E\ndef f():\n    return E["OMP_NUM_THREADS"]\n', 1),
    ("opt/x.py", "from os import getenv\ndef f():\n    return getenv('A')\n", 2),          # the import and the call
    ("opt/x.py", "from posix import environ\n", 1),
    ("opt/x.py", "from os import *\n", 1),
    ("opt/x.py", 'import os\ndef f():\n    os.putenv("A", "1")\n', 1),
    ("opt/x.py", 'import os\ndef f():\n    os.unsetenv("A")\n', 1),
    ("opt/x.py", "import os\nX = os.environb\n", 1),
    ("opt/x.py", "import os\nG = os.getenv\n", 1),                                    # not called: still a hit
    ("opt/x.py", 'import os\nX = getattr(os, "environ")\n', 1),
    ("opt/x.py", 'import os\nX = vars(os)["environ"]\n', 1),
    ("checks/oracle.py", "def child_env():\n    from os import environ\n    return dict(environ)\n", 0),
    ("checks/oracle.py", "from os import environ\ndef child_env():\n    return dict(environ)\n", 1),
    ("opt/x.py", "from os import path\nimport os\nX = os.path.join('a', 'b')\n", 0),     # os itself is fine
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


@pytest.mark.parametrize("code, want", [
    # a trimmed kernel name (probe_cert.probing_day) reached in every form core can be reached
    ("from .core import probe_cert\ndef day(*a):\n    return probe_cert.probing_day(*a)\n", "probe_cert.probing_day"),
    ("from opt.core import probe_cert as pc\ndef day(*a):\n    return pc.probing_day(*a)\n", "probe_cert.probing_day"),
    ("import opt.core\ndef day(*a):\n    return opt.core.probe_cert.probing_day(*a)\n", "probe_cert.probing_day"),
    ("import opt.core as c\ndef day(*a):\n    return c.probe_cert.probing_day(*a)\n", "probe_cert.probing_day"),
    ("from . import core\npc = core.probe_cert\ndef day(*a):\n    return pc.probing_day(*a)\n", "probe_cert.probing_day"),
    ("from . import core\ndef day(*a):\n    return core.probe_cert.probing_day(*a)\n", "probe_cert.probing_day"),
    ("import opt.core\nX = opt.core.NOPE\n", "NOPE"),
    # mentioned in core.py: clean
    ("from .core import probe_cert\nX = probe_cert.CLIMBS\n", None),
    ("import opt.core\nX = opt.core.CLIMBS, opt.core.probe_cert.CLIMB\n", None),
    ("from opt.core import CLIMBS, probe_cert as pc\nX = CLIMBS, pc.CLIMB\n", None),
])
def test_audit_core_sees_every_form(tmp_path, monkeypatch, code, want):
    (tmp_path/"opt").mkdir()
    (tmp_path/"opt"/"core.py").write_bytes((check_opt.HERE/"opt"/"core.py").read_bytes())
    (tmp_path/"opt"/"x.py").write_text(code, encoding="utf-8")
    monkeypatch.setattr(check_opt, "HERE", tmp_path)
    bad, *_ = check_opt.audit_core(["opt/x.py"])
    assert len(bad) == (want is not None) and all(f"core.{want}:" in x for x in bad), bad


def test_day_model_is_filled_after_the_hour_24_model():
    """S5b: probe_day stores the hour-24 Model in DAY_MODEL right after it builds it (a seam that silently did nothing
    would leave DAY_MODEL empty, and the day's price record, core.DAY_MODEL[0], would raise)."""
    tree = ast.parse((KERNEL/"runs"/"probe_cert.py").read_text(encoding="utf-8"))
    stmt = lambda text: ast.dump(ast.parse(text).body[0])
    assert stmt("DAY_MODEL = []") in [ast.dump(n) for n in tree.body]
    day = next(n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name == "probe_day")
    body = [ast.dump(s) for s in day.body]
    k = body.index(stmt("model, _ = model_of(data, load=load, price=price)"))   # the hour-24 model (top level)
    assert body[k+1] == stmt("DAY_MODEL[:] = [model]")
    assert body[k+2] == stmt("H = {k: score(model, T) for k, T in trees.items()}")
    assert sum("DAY_MODEL" in ast.unparse(n) for n in ast.walk(day) if isinstance(n, ast.Assign)) == 1


def test_folded_settings_against_the_arms():
    """Check 1's comparison of the SETTINGS fold with the study's arms (the arms themselves come from the oracle
    subprocess in check 1; here, stand-ins), and the profile folds no option-owned field."""
    S, W = profiles.KERNEL_SETTINGS, profiles.KERNEL_SWITCHES
    assert len(S) == 21 and all(v is True or v is False for v in S.values())
    assert not set(check_opt.OWNED) & (set(S) | {k for sw in W.values() for k in sw})
    arm = dict(S, node_gamma=.5, node_price_from=0, K=9, reselect_every=True, loop_polish=True, end_polish=False)
    arms = {a: dict(arm) for a in check_opt.STUDY_ARMS}
    assert check_opt.folded_vs_arms(S, W, arms) == []
    assert check_opt.folded_vs_arms(S, W, dict(arms, W2=dict(arm, prev_margin=True))) == [
        "folded prev_margin: False, the study's W2 has True"]
    assert check_opt.folded_vs_arms(S, W, {a: v for a, v in arms.items() if a != "VLP"}) == [
        "the study's arm VLP is missing"]
    assert check_opt.folded_vs_arms(dict(S, K=9), W, arms) == ["option-owned fields folded: ['K']"]
    assert check_opt.folded_vs_arms(S, dict(W, x={"loop_polish": True}), arms) == [
        "option-owned fields folded: ['loop_polish']"]


def test_oracle_child_env_scrubs_ptid(tmp_path, monkeypatch):
    from checks import oracle
    monkeypatch.setenv("PTID_PENALTY", "bogus")
    monkeypatch.setenv("PTID_OUTPUTS", "elsewhere")
    env = oracle.child_env(tmp_path, "p2", 120)
    assert (env["PTID_PENALTY"], env["PTID_ETA_HOURS"], env["PTID_P_S"]) == ("p2", "120", "2")
    assert "PTID_OUTPUTS" not in env and env["PYTHONPATH"] == str(tmp_path) and env["OMP_NUM_THREADS"] == "1"
    assert oracle.child_env(tmp_path)["PTID_PENALTY"] == "orig" and oracle.child_env(tmp_path)["PTID_ETA_HOURS"] == "0"
    with pytest.raises(ValueError):
        oracle.study(tmp_path, "arms", [], kind="x")


def test_kernel_is_lf_on_every_checkout():
    """standalone_opt/.gitattributes sets eol=lf, so a checkout with core.autocrlf=true keeps kernel/ (and its
    KERNEL.json hashes) byte for byte."""
    import subprocess
    out = subprocess.run(["git", "-C", str(KERNEL), "check-attr", "eol", "--", "KERNEL.json", "FOLDS.md",
                          "runs/probe_cert.py"], capture_output=True, text=True, check=True).stdout
    assert out.count(": eol: lf") == 3, out


def test_kernel_differences_name_line_ends():
    import make_kernel
    assert make_kernel.differences({"a": b"x\n"}, {"a": b"x\n"}) == []
    assert "line ends" in make_kernel.differences({"a": b"x\n"}, {"a": b"x\r\n"})[0]
    assert make_kernel.differences({"a": b"x\n"}, {"a": b"y\n"}) == ["a: differs"]


def test_check_opt_has_no_kernel_import():
    tree = ast.parse((check_opt.HERE/"checks"/"check_opt.py").read_text(encoding="utf-8"))
    assert check_opt.audit_imports("checks/check_opt.py", tree) == []
