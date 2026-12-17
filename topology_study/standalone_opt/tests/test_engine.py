"""The engine paths check 0 does not cover (DESIGN.md section 10, test_engine.py): the package rename, the FIX count,
seams (scopes, counts, order before the fold, the positional inverse), subdirectory drivers, the docs and the root
guard. Each test builds a tiny study tree in a temp dir; nothing here reads the repository."""
from __future__ import annotations

import hashlib
import json
from dataclasses import replace
from pathlib import Path

import pytest

from gen import engine
from gen.engine import CountError, OutsideRoot, Profile, Seam

CORE = '''"""A tiny study module."""
import os
from ptid.method import helper

PENALTY = os.environ.get("X_PENALTY", "orig")   # a module-level read
LEVEL = 1


class Model:
    def __init__(self, a, p_s=None):
        self.a = a
        self.kind = PENALTY

    def other(self):
        return 1


def refit(data, ST):
    if ST.flag:
        return helper.f(data)
    return data


def g(st):
    if st.flag:
        return 1
    return 2


def unused():
    return 0
'''
HELPER = "def f(x):\n    return x\n"
RUNS_B = "from ptid.method.core import g\n\n\ndef h():\n    return g(None)\n"
DRV_CORE = "from kernel.method import core as mc\nfrom kernel.runs import b\n\nG = mc.g\nH = b.h\nM = mc.Model\n"
DRV_RUN = "from . import core\nfrom .core import G\n\n\ndef run():\n    return core.G, G\n"
FILES = ("method/__init__.py", "method/core.py", "method/helper.py", "runs/__init__.py", "runs/b.py")


@pytest.fixture
def study(tmp_path):
    src = tmp_path/"study"/"ptid"
    for rel, text in zip(FILES, ("", CORE, HELPER, "", RUNS_B)):
        (src/rel).parent.mkdir(parents=True, exist_ok=True)
        (src/rel).write_bytes(text.replace("\n", "\r\n").encode())     # CRLF source: the copy makes it LF
    here = tmp_path/"pkg"
    (here/"opt").mkdir(parents=True)
    (here/"opt"/"core.py").write_bytes(DRV_CORE.encode())
    (here/"opt"/"run.py").write_bytes(DRV_RUN.encode())
    root = tmp_path/"pkg"/"kernel"
    return Profile(name="TEST", src=src, root=root, dst=root, here=here, package="kernel", files=FILES,
                   drivers=("opt/core.py", "opt/run.py"), package_doc='"""tiny"""\n', fixes={}, switches={},
                   settings={"flag": True}, folds_path=root/"FOLDS.md", folds_header="# folds\n", docs=False,
                   seams=(), rev="test")


def seam(**kw):
    base = dict(id="S", file="method/core.py", scope="module", old="", new="", count=1, why="test")
    return Seam(**{**base, **kw})


# --- the rename and module_of ---------------------------------------------------------------------------------------

def test_rename_to_the_package(study):
    s = engine.copied(study, "method/core.py")
    assert "from kernel.method import helper" in s and "ptid." not in s and "\r" not in s
    assert engine.module_of(study, "kernel.method.core") == "method/core.py"
    assert engine.module_of(study, "kernel.method") == "method/__init__.py"
    assert engine.module_of(study, "topo.method.core") is None
    assert engine.module_of(study, "ptid.method.core") is None


# --- FIX count ------------------------------------------------------------------------------------------------------

def test_fix_found_once_applies(study):
    p = replace(study, fixes={"method/core.py": [("LEVEL = 1\n", "LEVEL = 2\n")]})
    assert "LEVEL = 2\n" in engine.copied(p, "method/core.py")


@pytest.mark.parametrize("old", ["LEVEL = 3\n", "return"])           # found 0 times; found 6 times
def test_fix_wrong_count_raises(study, old):
    p = replace(study, fixes={"method/core.py": [(old, "x")]})
    with pytest.raises(CountError):
        engine.copied(p, "method/core.py")


def test_fix_that_changes_nothing_raises(study):
    p = replace(study, fixes={"method/core.py": [("LEVEL = 1\n", "LEVEL = 1\n")]})
    with pytest.raises(CountError):
        engine.copied(p, "method/core.py")


def test_fix_with_its_count(study):
    p = replace(study, fixes={"method/core.py": [("        return 1\n", "        return 3\n", 2, "why")]})
    assert engine.copied(p, "method/core.py").count("return 3") == 2


# --- seams: scopes and counts ---------------------------------------------------------------------------------------

@pytest.mark.parametrize("scope, old, count", [
    ("module", "PENALTY =", 1),               # the module-level read only, not Model.__init__'s
    ("method:Model.__init__", "PENALTY", 1),
    ("func:g", "return 1", 1),                # not Model.other's
    ("method:Model.other", "return 1", 1),
    ("func:refit", "ST", 2),
    ("module", "PENALTY", 2),                 # the module text holds PENALTY and X_PENALTY
])
def test_seam_scopes(study, scope, old, count):
    s, spans = engine.apply_seam(engine.fixed_text(study, "method/core.py"),
                                 seam(scope=scope, old=old, new="ZZ", count=count))
    assert len(spans) == count and s.count("ZZ") == count


@pytest.mark.parametrize("count", [0, 2])
def test_seam_wrong_count_raises(study, count):
    p = replace(study, seams=(seam(scope="func:g", old="return 1", new="return 5", count=count),))
    with pytest.raises(CountError):
        engine.copied(p, "method/core.py")
    with pytest.raises(CountError):
        engine.make(p)


def test_seam_that_changes_nothing_raises(study):
    """A seam whose new text equals its old text would be reported as applied while doing nothing."""
    p = replace(study, seams=(seam(scope="func:g", old="return 1", new="return 1"),))
    with pytest.raises(CountError):
        engine.copied(p, "method/core.py")
    with pytest.raises(CountError):
        engine.make(p)


def test_module_scope_leaves_the_defs_out(study):
    """`return` is only inside defs: the module scope finds it 0 times."""
    with pytest.raises(CountError):
        engine.apply_seam(engine.fixed_text(study, "method/core.py"), seam(scope="module", old="return", new="x"))


def test_seam_unknown_scope_raises(study):
    with pytest.raises(CountError):
        engine.apply_seam(engine.fixed_text(study, "method/core.py"), seam(scope="func:nothing", old="x", new="y"))


def test_seams_after_fixes(study):
    """A seam's old text is the text after the FIXES."""
    p = replace(study, fixes={"method/core.py": [("LEVEL = 1\n", "LEVEL = 2\n")]},
                seams=(seam(old="LEVEL = 2\n", new="LEVEL = 3\n"),))
    assert "LEVEL = 3\n" in engine.copied(p, "method/core.py")


# --- seams precede the fold -----------------------------------------------------------------------------------------

def test_seams_precede_the_fold(study):
    plain = engine.folded(study, "method/core.py")
    assert "if ST.flag:" in plain                          # ST.<setting> is not folded
    assert "if st.flag:" not in plain                      # g's st.flag is
    p = replace(study, seams=(seam(id="S1", scope="func:refit", old="def refit(data, ST):", new="def refit(data, st):"),
                              seam(id="S2", scope="func:refit", old="ST.flag", new="st.flag")))
    report = []
    s = engine.folded(p, "method/core.py", report)
    assert "ST" not in s.split("def refit")[1].split("def g")[0]
    assert "if st.flag:" not in s and "        return helper.f(data)" not in s   # the seamed test is folded
    assert any(where == frozenset({"refit"}) for _, where, _ in report)


# --- the positional inverse -----------------------------------------------------------------------------------------

@pytest.mark.parametrize("seams", [
    (seam(id="R", scope="func:refit", old="ST", new="st_longer", count=2),),                   # a replacement
    (seam(id="D", old='PENALTY = os.environ.get("X_PENALTY", "orig")   # a module-level read\n', new=""),),  # deletion
    (seam(id="D", old='PENALTY = os.environ.get("X_PENALTY", "orig")   # a module-level read\n', new=""),  # adjacent
     seam(id="A", old="import os\nfrom kernel.method import helper\n\n",
          new="import os\nfrom kernel.method import helper\nDAY = []\n\n")),
    (seam(id="A", old="LEVEL = 1\n", new="LEVEL = 1\nEXTRA = 2\n"),                          # new text holds old
     seam(id="B", scope="method:Model.__init__", old="self.kind = PENALTY", new="self.kind = 'p2'")),
])
def test_positional_inverse(study, seams):
    p = replace(study, seams=seams)
    s, spans = engine.seamed(p, "method/core.py")
    before = engine.fixed_text(p, "method/core.py")
    assert s != before
    assert engine.unseamed(s, spans) == before
    assert [sp["seam"] for sp in spans] == [x.id for x in seams for _ in range(x.count)]


def test_seam_audit_passes_declared_seams(study):
    from checks import check_opt
    p = replace(study, seams=(seam(id="D", old='PENALTY = os.environ.get("X_PENALTY", "orig")   # a module-level read\n',
                                   new=""),
                              seam(id="R", scope="func:refit", old="ST", new="st", count=2),
                              seam(id="A", old="LEVEL = 1\n", new="LEVEL = 1\nEXTRA = 2\n")))
    bad, n, lone_u, lone_s = check_opt.seam_audit(p, "method/core.py")
    assert bad == [] and n == 4 and lone_u == 2 and lone_s == 2      # PENALTY and refit; refit and EXTRA


def test_seam_audit_finds_an_undeclared_change(study, monkeypatch):
    from checks import check_opt
    p = replace(study, seams=(seam(id="R", scope="func:refit", old="ST", new="st", count=2),))
    real = engine.seamed

    def tampered(p_, rel):                               # a change in unused() that no seam declares
        s, spans = real(p_, rel)
        return s.replace("    return 0\n", "    return 1\n"), spans
    monkeypatch.setattr(engine, "seamed", tampered)
    bad, *_ = check_opt.seam_audit(p, "method/core.py")
    assert any("no seam over it" in x for x in bad)


def test_seam_audit_finds_a_seam_that_changes_no_statement(study):
    from checks import check_opt
    p = replace(study, seams=(seam(id="C", old="   # a module-level read\n", new="   # a comment changed\n"),))
    bad, *_ = check_opt.seam_audit(p, "method/core.py")
    assert any("changes no statement" in x for x in bad)


def test_seam_audit_finds_a_replacement_that_changes_no_code(study):
    """A comment-only replacement inside a statement another seam changes (refit, by R) passes the alignment (a), since
    refit is changed on both sides; the replay of each replacement alone (c) finds it."""
    from checks import check_opt
    p = replace(study, seams=(seam(id="R", scope="func:refit", old="ST", new="st", count=2),
                              seam(id="N", scope="func:refit", old="    return data\n", new="    return data  # same\n")))
    bad, n, *_ = check_opt.seam_audit(p, "method/core.py")
    assert n == 3 and len(bad) == 1 and "seam N" in bad[0] and "changes no statement where it is applied" in bad[0]


def test_inverse_checks_the_span(study):
    p = replace(study, seams=(seam(old="LEVEL = 1\n", new="LEVEL = 9\n"),))
    s, spans = engine.seamed(p, "method/core.py")
    with pytest.raises(CountError):
        engine.unseamed(s.replace("LEVEL = 9", "LEVEL = 8"), spans)


# --- make(): subdirectory drivers, docs, the root guard -------------------------------------------------------------

def test_subdirectory_drivers_and_trim(study, capsys):
    out = engine.make(study)
    core = (study.dst/"method"/"core.py").read_text(encoding="utf-8")
    assert "def g(" in core and "class Model" in core and "def unused" not in core and "def refit" not in core
    assert (study.dst/"runs"/"b.py").exists()
    assert out["dropped_files"] == ["method/helper.py"]    # only the dropped refit used it
    assert not (study.dst/"method"/"helper.py").exists()
    assert "kernel/:" in capsys.readouterr().out


def test_docs_on(study):
    p = replace(study, docs=True, seams=(seam(old="LEVEL = 1\n", new="LEVEL = 2\n"),), seams_header="# seams\n")
    engine.make(p)
    names = sorted(x.name for x in p.dst.iterdir() if x.is_file())
    assert names == ["FOLDS.md", "KERNEL.json", "SEAMS.md", "__init__.py"]
    doc = json.loads((p.dst/"KERNEL.json").read_text(encoding="utf-8"))
    assert doc["study_rev"] == "test" and doc["seams"] == [dict(id="S", file="method/core.py", scope="module", count=1)]
    for rel, sha in doc["files"].items():
        assert hashlib.sha256((p.dst/rel).read_bytes()).hexdigest() == sha
    assert "KERNEL.json" not in doc["files"] and "SEAMS.md" in doc["files"] and "FOLDS.md" in doc["files"]
    md = (p.dst/"SEAMS.md").read_text(encoding="utf-8")
    assert md.startswith("# seams\n") and "expected 1, found 1" in md
    assert doc["profile_sha256"] == engine.profile_digest(p)
    for x in p.dst.rglob("*"):
        assert b"\r" not in x.read_bytes() if x.is_file() else True


def test_docs_off_writes_no_kernel_docs(study):
    engine.make(study)
    assert not (study.dst/"SEAMS.md").exists() and not (study.dst/"KERNEL.json").exists()
    assert (study.folds_path).read_text(encoding="utf-8").startswith("# folds\n")


def test_topo_shaped_profile_writes_nothing_else(study, tmp_path):
    root = tmp_path/"T"
    p = replace(study, root=root, dst=root/"topo", folds_path=root/"FOLDS.md", package="topo",
                drivers=())
    root.mkdir()
    engine.make(p)
    assert sorted(x.name for x in root.iterdir()) == ["FOLDS.md", "topo"]


@pytest.mark.parametrize("where", ["folds", "dst"])
def test_write_outside_root_raises(study, tmp_path, where):
    out = tmp_path/"elsewhere"
    p = replace(study, folds_path=out/"FOLDS.md") if where == "folds" else replace(study, dst=out)
    with pytest.raises(OutsideRoot):
        engine.make(p)
    assert not out.exists()


def test_profile_digest_ignores_paths(study, tmp_path):
    moved = replace(study, src=tmp_path/"x", here=tmp_path/"y", root=tmp_path/"z", dst=tmp_path/"z",
                    folds_path=tmp_path/"z"/"FOLDS.md")
    assert engine.profile_digest(moved) == engine.profile_digest(study)
    assert engine.profile_digest(replace(study, settings={"flag": False})) != engine.profile_digest(study)
