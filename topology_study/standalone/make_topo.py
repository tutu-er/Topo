"""Make topo/: the study's code that Algorithms 1 and 2 run, copied from ptid/ and trimmed to what they use.

    python make_topo.py          # from the standalone directory, with the repository's ptid/ next to it

1. Copy: each module of FILES from ../ptid, imports renamed ptid -> topo, line ends LF, and three data paths pointed at
   this directory's data/ and results/ (FIXES).
2. Trim: keep the top-level definitions (functions, classes, assignments) that the drivers (DRIVERS) reach, directly
   or through other kept definitions. Every name a kept definition mentions is kept, in any branch, so a path the tests
   do not run still finds its names. Imports left unused are dropped, and so are the modules' command-line mains.
   Every kept definition is the study's text, comments included.
check_equivalence.py checks the result: each kept definition equals the study's, every name resolves, and the runs give
the study's results.
"""
from __future__ import annotations

import ast
import re
import shutil
from pathlib import Path

HERE = Path(__file__).resolve().parent
SRC, DST = HERE.parent/"ptid", HERE/"topo"
FILES = """cases/__init__.py cases/edp.py cases/paths.py cases/physics.py
method/__init__.py method/anchors.py method/builders.py method/identify.py method/labels.py method/miqp.py
method/model.py method/probe.py method/search.py method/sets.py
runs/__init__.py runs/main_cases.py runs/node_confirm.py runs/node_ladder.py runs/node_pipeline.py runs/node_probe.py
runs/node_probe2.py runs/node_probe_roots.py runs/node_roots.py runs/node_roots_e2e.py runs/node_study.py
runs/probe_cert.py runs/probe_order_exact.py""".split()
DRIVERS = ("alg1.py", "alg2.py", "cases.py", "run_case.py", "run_all.py", "check_equivalence.py", "alg2_smoke.py")
PACKAGE_DOC = ('"""The study\'s code that Algorithms 1 and 2 run: topology_study/ptid trimmed by ../make_topo.py (imports\n'
               'renamed ptid -> topo, data paths pointing to standalone/data). ../alg1.py and ../alg2.py drive it."""\n')
FIXES = {                                          # data and result paths: this directory's data/ and results/
    "cases/paths.py": [(
        'STUDY = Path(__file__).resolve().parents[2]                       # topology_study/\n'
        'OUTPUTS = Path(os.environ.get("PTID_OUTPUTS", STUDY.parent/"outputs"))\n',
        'STUDY = Path(__file__).resolve().parents[2]                       # standalone/\n'
        'OUTPUTS = Path(os.environ.get("STANDALONE_RESULTS", STUDY/"results"))   # run files (not data)\n')],
    "cases/edp.py": [(
        'OUT = ROOT/"outputs"/"topology_study"/"edp_profiles.npz"\n',
        'OUT = Path(__import__("os").environ.get("STANDALONE_DATA", Path(__file__).resolve().parents[2]/"data"))'
        '/"edp_profiles.npz"   # standalone/data (setup_data.py)\n')],
    "runs/main_cases.py": [(
        'PV_DIR = Path(__file__).resolve().parents[3]/"data_external"/"pvgis_oviedo_2019"\n',
        'PV_DIR = Path(__import__("os").environ.get("STANDALONE_DATA", Path(__file__).resolve().parents[2]/"data"))'
        '/"pvgis_oviedo_2019"   # standalone/data (setup_data.py)\n')],
}


def copied(rel):
    """The module's text as copied: module names ptid.x renamed topo.x, LF line ends, the data-path fixes. (Text such
    as "ptid/" stays: in probe_order_exact's benchmark it is a variable, and renaming it there left a name undefined.)"""
    s = (SRC/rel).read_bytes().decode("utf-8").replace("\r\n", "\n")
    s = re.sub(r"\bptid\.", "topo.", s)
    for old, new in FIXES.get(rel, ()):
        if old not in s:
            raise SystemExit(f"{rel}: the data-path line changed in ptid; update FIXES")
        s = s.replace(old, new)
    return s


def module_of(dotted, here=None, level=0):
    """The file (relative to topo/) of a module named in an import, or None when it is not a topo module."""
    if level:                                           # from .x import y, inside topo/<pkg>/<file>
        base = here.split("/")[:-1][:len(here.split("/"))-level]
        parts = base+(dotted.split(".") if dotted else [])
    elif dotted == "topo" or dotted.startswith("topo."):
        parts = dotted.split(".")[1:]
    else:
        return None
    rel = "/".join(parts)
    if f"{rel}.py" in FILES:
        return f"{rel}.py"
    if f"{rel}/__init__.py" in FILES:
        return f"{rel}/__init__.py"
    return None


class Module:
    """A copied module: its top-level statements and what each one binds and mentions."""

    def __init__(self, rel, text):
        self.rel, self.text = rel, text
        self.lines = text.splitlines(keepends=True)
        self.tree = ast.parse(text)
        self.body = self.tree.body
        self.binds = [self.bound(node) for node in self.body]

    @staticmethod
    def bound(node):
        if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)):
            return {node.name}
        if isinstance(node, (ast.Assign, ast.AnnAssign, ast.AugAssign)):
            targets = node.targets if isinstance(node, ast.Assign) else [node.target]
            return {n.id for t in targets for n in ast.walk(t) if isinstance(n, ast.Name)}
        if isinstance(node, (ast.Import, ast.ImportFrom)):
            return {(a.asname or a.name).split(".")[0] for a in node.names}
        return set()

    def imports(self):
        """{bound name: (module file, name or None for the module itself)} of the module-level imports."""
        out = {}
        for node in self.body:
            out.update(import_map(node, self.rel))
        return out


def import_map(node, rel):
    """{bound name: (module file, name)} of one import; name None when the import binds a module (a submodule)."""
    out = {}
    if isinstance(node, ast.ImportFrom):
        src = module_of(node.module or "", rel, node.level)
        for a in node.names:
            if src is not None:
                sub = module_of(".".join(filter(None, [node.module, a.name])), rel, node.level)
                out[a.asname or a.name] = (sub, None) if sub is not None else (src, a.name)
    elif isinstance(node, ast.Import):
        for a in node.names:
            src = module_of(a.name)
            if src is not None and a.asname:
                out[a.asname] = (src, None)
    return out


def mentions(node, mod, imports):
    """(module file, name) of the topo definitions that `node` mentions."""
    local = dict(imports)
    for sub in ast.walk(node):                          # imports inside functions bind names there
        if isinstance(sub, (ast.Import, ast.ImportFrom)) and sub is not node:
            local.update(import_map(sub, mod.rel))
    out = set()
    top = {name for node, b in zip(mod.body, mod.binds) if not isinstance(node, (ast.Import, ast.ImportFrom))
           for name in b}                               # the module's own definitions (imports are handled above)
    for sub in ast.walk(node):
        if isinstance(sub, (ast.Import, ast.ImportFrom)):
            for name, (src, attr) in import_map(sub, mod.rel).items():
                if attr is not None:
                    out.add((src, attr))
        elif isinstance(sub, ast.Name):
            if sub.id in local:
                src, attr = local[sub.id]
                if attr is not None:
                    out.add((src, attr))
            elif sub.id in top:
                out.add((mod.rel, sub.id))
        elif isinstance(sub, ast.Attribute) and isinstance(sub.value, ast.Name) and sub.value.id in local:
            src, attr = local[sub.value.id]
            if attr is None:                            # module.name
                out.add((src, sub.attr))
    return out


def is_main_block(node):
    return (isinstance(node, ast.If) and isinstance(node.test, ast.Compare)
            and isinstance(node.test.left, ast.Name) and node.test.left.id == "__name__")


def spans(mod):
    """Each top-level statement's lines: its own, the indented comment lines after it (a trailing comment that goes on
    below an assignment), and the blank and column-0 comment lines before it (a section heading)."""
    starts = [min([n.lineno for n in getattr(node, "decorator_list", [])] + [node.lineno])-1 for node in mod.body]
    ends = [node.end_lineno for node in mod.body]
    out = []
    for k, node in enumerate(mod.body):
        lo, hi = starts[k], ends[k]
        nxt = starts[k+1] if k+1 < len(mod.body) else len(mod.lines)
        while hi < nxt and mod.lines[hi].strip().startswith("#") and mod.lines[hi][:1].isspace():
            hi += 1                                     # indented comment lines continue this statement's comment
        prev = out[-1][1] if out else 0
        while lo > prev and (not mod.lines[lo-1].strip() or mod.lines[lo-1].startswith("#")):
            lo -= 1                                     # blank lines and headings before it
        out.append((lo, hi))
    return out


def spaced(text, chunk, node, last):
    """chunk with the blank lines before it that PEP 8 asks for (two before a function or class, one after the
    imports), when the statement they came with was dropped. Adds blank lines only."""
    if not text or last is None:
        return chunk
    want = 2 if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)) else \
        (1 if isinstance(last, (ast.Import, ast.ImportFrom)) else 0)
    so_far = "".join(text)
    have = len(so_far)-len(so_far.rstrip("\n"))-1+len(chunk)-len(chunk.lstrip("\n"))
    return "\n"*max(0, want-have)+chunk


def make():
    mods = {rel: Module(rel, copied(rel)) for rel in FILES}
    want, queue = set(), []
    reexport = {rel: set() for rel in FILES}           # names another module takes from this module's imports

    def need(item):
        if item[0] in mods and item[1] is not None and item not in want:
            want.add(item)
            queue.append(item)

    for d in DRIVERS:                                   # the drivers keep everything they mention
        drv = Module(d, (HERE/d).read_text(encoding="utf-8"))
        drv_imports = drv.imports()
        for node in drv.body:
            for item in mentions(node, drv, drv_imports):
                need(item)
        for name, (src, attr) in drv_imports.items():
            if attr is not None:
                need((src, attr))
    keep = {rel: set() for rel in FILES}
    for rel, mod in mods.items():                       # statements that bind nothing run on import: always kept
        for k, (node, binds) in enumerate(zip(mod.body, mod.binds)):
            if not binds and not is_main_block(node) and not isinstance(node, (ast.Import, ast.ImportFrom)):
                keep[rel].add(k)
                for item in mentions(node, mod, mod.imports()):
                    need(item)
    while queue:
        rel, name = queue.pop()
        mod = mods[rel]
        imports = mod.imports()
        if name in imports:                             # re-exported: keep the import here and follow it
            reexport[rel].add(name)
            need(imports[name])
            continue
        hit = False
        for k, (node, binds) in enumerate(zip(mod.body, mod.binds)):
            if name in binds and not isinstance(node, (ast.Import, ast.ImportFrom)):
                hit = True
                if k not in keep[rel]:
                    keep[rel].add(k)
                    for item in mentions(node, mod, imports):
                        need(item)
        if not hit and not rel.endswith("__init__.py"):
            raise SystemExit(f"{rel}: '{name}' is used but not defined there")
    if DST.exists():
        shutil.rmtree(DST)
    DST.mkdir()
    (DST/"__init__.py").write_bytes(PACKAGE_DOC.encode("utf-8"))
    total, dropped = (0, 0), []
    for rel, mod in mods.items():
        out = DST/rel
        out.parent.mkdir(parents=True, exist_ok=True)
        if rel.endswith("__init__.py"):
            out.write_bytes(mod.text.encode("utf-8"))
            continue
        if not any(mod.binds[k] for k in keep[rel]):    # nothing of it is used (arm D's anchors.py, for one)
            dropped.append(rel)
            total = (total[0]+len(mod.lines), total[1])
            continue
        used = set(reexport[rel])                       # names the kept statements use (for the imports)
        for k in keep[rel]:
            used |= {n.id for n in ast.walk(mod.body[k]) if isinstance(n, ast.Name)}
            used |= {n.value.id for n in ast.walk(mod.body[k])
                     if isinstance(n, ast.Attribute) and isinstance(n.value, ast.Name)}
        text, sp, last = [], spans(mod), None
        for k, node in enumerate(mod.body):
            lo, hi = sp[k]
            if isinstance(node, (ast.Import, ast.ImportFrom)):
                names = [a for a in node.names if a.name == "annotations" or (a.asname or a.name).split(".")[0] in used]
                if not names:
                    continue
                if len(names) < len(node.names):        # the import with only the names still used
                    node2 = ast.ImportFrom(module=node.module, names=names, level=node.level) \
                        if isinstance(node, ast.ImportFrom) else ast.Import(names=names)
                    head, tail = "".join(mod.lines[lo:node.lineno-1]), "".join(mod.lines[node.end_lineno:hi])
                    text.append(head+ast.unparse(node2)+"\n"+tail)
                else:
                    text.append("".join(mod.lines[lo:hi]))
            elif k in keep[rel]:
                text.append(spaced(text, "".join(mod.lines[lo:hi]), node, last))
            else:
                continue
            last = node
        body = "".join(text).rstrip("\n")+"\n"
        out.write_bytes(body.encode("utf-8"))
        total = (total[0]+len(mod.lines), total[1]+len(body.splitlines()))
    print(f"topo/: {len(FILES)-len(dropped)} of {len(FILES)} modules, {total[1]} of {total[0]} lines kept; "
          f"not used: {', '.join(dropped) or 'none'}")


if __name__ == "__main__":
    make()
