"""The standalone copy: it is the production package, needs nothing outside its directory, and its documents fit the code."""
import ast
import os
import re
import subprocess
import sys
from pathlib import Path

import pytest

from ptid.prop import config

HERE = Path(__file__).resolve().parents[2]/"standalone"
COPY = HERE/"prop"


def run(*args, cwd=HERE, **env):
    return subprocess.run([sys.executable, "-B", *args], cwd=cwd, capture_output=True, text=True,
                          env={**{k: v for k, v in os.environ.items() if k != "PYTHONPATH"}, **env})


def test_the_copy_is_the_package():
    r = run("make_standalone.py", "--check")
    assert r.returncode == 0, r.stdout+r.stderr


def test_it_imports_nothing_from_outside():
    allowed = set(sys.stdlib_module_names) | {"numpy", "scipy", "gurobipy"}
    for p in COPY.rglob("*.py"):
        for node in ast.walk(ast.parse(p.read_text(encoding="utf-8"))):
            names = [a.name for a in node.names] if isinstance(node, ast.Import) else \
                [node.module] if isinstance(node, ast.ImportFrom) and not node.level else []
            assert {x.split(".")[0] for x in names} <= allowed, (p.name, names)
    r = run("-c", "import pkgutil, importlib, sys, prop\n"
                  "[importlib.import_module(m.name) for m in pkgutil.walk_packages(prop.__path__, 'prop.') if 'main' not in m.name]\n"
                  "assert not [m for m in sys.modules if m.split('.')[0] == 'ptid']")
    assert r.returncode == 0, r.stderr


def test_every_named_function_exists():
    text, seen = (HERE/"CORRESPONDENCE.md").read_text(encoding="utf-8"), 0
    text += (HERE/"UNMETERED_LOAD.md").read_text(encoding="utf-8").split("## 6. Code")[1].split("## 7.")[0]
    for name, functions in re.findall(r"`([a-z_0-9/]+\.py)`: ((?:`[^`]+`(?:, )?)+)", text):
        tree = ast.parse((COPY/name).read_text(encoding="utf-8"))
        there = {n.name for n in tree.body if isinstance(n, (ast.FunctionDef, ast.ClassDef))} | {
            f"{c.name}.{n.name}" for c in tree.body if isinstance(c, ast.ClassDef) for n in c.body if isinstance(n, ast.FunctionDef)}
        for f in re.findall(r"`([^`]+)`", functions):
            assert f.split("(")[0] in there, (name, f)
            seen += 1
    assert seen > 40


def test_the_constants_as_documented():
    rows = re.findall(r"^\| `([A-Z_]+)` \| (.+?) \|$", (HERE/"CORRESPONDENCE.md").read_text(encoding="utf-8"), re.M)
    assert len(rows) > 20 and {n: v for n, v in rows} == {n: repr(getattr(config, n)) for n, _ in rows}


def test_its_cases_are_the_packages():
    if not (HERE/"data"/"edp_profiles.npz").exists():
        pytest.skip("run standalone/setup_data.py first")
    code = ("import hashlib, numpy as np\nfrom {0}.resources.cases import Case\nfrom {0}.resources.simulator import Simulator\n"
            "for l in ('A1', 'M2p'):\n  s = Simulator(Case(l, 81, 1, 72)).hours(0, 72)\n"
            "  print(hashlib.sha256(b''.join(np.ascontiguousarray(s[k]).tobytes() for k in sorted(s))).hexdigest())")
    a, b = run("-c", code.format("prop")), run("-c", code.format("ptid.prop"), cwd=HERE.parent)
    assert a.returncode == b.returncode == 0, a.stderr+b.stderr
    assert a.stdout == b.stdout and len(a.stdout.split()) == 2
