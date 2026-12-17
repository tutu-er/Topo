"""The generator: a Profile-parametrised copy of standalone/make_topo.py:93-589 at the pinned study revision
(DESIGN.md sections 2, 3 and 11 step 2).

make_topo.py's module globals (HERE, SRC, DST, FILES, DRIVERS, PACKAGE_DOC, FIXES, SWITCHES, SETTINGS,
make_topo.py:29-90) are the fields of a Profile. Every function body is make_topo's, with these changes only:
- every function takes the profile (Module holds it), and reads the globals from it;
- copied(): the package name in the rename (make_topo.py:97); each FIX found exactly its count of times (make_topo
  only tested `old in s`); then the SEAMS (section 7: exact text within a scope, each found exactly its count of
  times, every replacement's span recorded for check 1's positional inverse), before the fold;
- module_of(): the package name (make_topo.py:364);
- make(): the drivers' root (make_topo.py:498, 531), the FOLDS path and header (make_topo.py:581-589); every file is
  written as LF bytes, and a write outside the profile's root raises; with the profile's docs on, SEAMS.md and
  KERNEL.json are written in dst after the tree and FOLDS.md.
Check 0 (checks/check_opt.py) proves the copy faithful: it regenerates standalone/topo/ and standalone/FOLDS.md from
the pinned tree with the TOPO profile and compares them byte for byte with the pinned blobs.
"""
from __future__ import annotations

import ast
import re
import shutil
from dataclasses import dataclass, field
from pathlib import Path


@dataclass(frozen=True)
class Profile:
    """What make_topo.py's module globals held, for one generated package."""
    name: str                   # "TOPO" (check 0) or "KERNEL"
    src: Path                   # the study's ptid/ (make_topo's SRC), in the extracted pinned tree
    root: Path                  # every write lands under it (the output root that holds dst and folds_path)
    dst: Path                   # the package directory (make_topo's DST), under root (may equal root)
    here: Path                  # the drivers' root (make_topo's HERE for the drivers)
    package: str                # the package name: imports ptid.x are renamed <package>.x
    files: tuple                # FILES: the modules copied, relative to src
    drivers: tuple              # DRIVERS: files relative to here whose mentions the trim keeps
    package_doc: str            # PACKAGE_DOC: the package's __init__.py
    fixes: dict                 # FIXES: {rel: [(old, new), ...]}, exact text after the rename
    switches: dict              # SWITCHES: {rel: {name: value}}
    settings: dict              # SETTINGS: {field: value}, folded where a test reads st.<field>
    folds_path: Path            # where FOLDS.md is written (make_topo's HERE/"FOLDS.md"), under root
    folds_header: str           # FOLDS.md's text before its rows
    docs: bool = False          # write the kernel's own docs (SEAMS.md, KERNEL.json) in dst
    seams: tuple = field(default=())   # SEAMS (section 7); none in TOPO
    rev: str = ""               # the study revision src was extracted at (recorded in the docs)
    driver_globs: tuple = ()    # how `drivers` was found (hashed in place of the driver list, which grows)
    seams_header: str = ""      # SEAMS.md's text before its entries


@dataclass(frozen=True)
class Seam:
    """An exact-text change of the study's code for a switch (DESIGN.md section 7): `old` replaced by `new` within
    `scope` of `file`, found exactly `count` times there (non-overlapping). Scopes: "module" (the file's text outside
    its top-level defs and classes), "func:<name>" (a top-level def), "method:<Class>.<name>"."""
    id: str
    file: str
    scope: str
    old: str
    new: str
    count: int
    why: str


class OutsideRoot(Exception):
    """A write the profile's root does not hold."""


class CountError(ValueError):
    """A FIX or SEAM whose text is not found exactly its count of times, or whose new text equals its old text."""


def fix_parts(fix):
    """(old, new, count, why) of a FIXES entry: (old, new), (old, new, count) or (old, new, count, why)."""
    old, new, *rest = fix
    return old, new, (rest[0] if rest else 1), (rest[1] if len(rest) > 1 else "")


def _inside(p, path):
    """path, resolved, after checking that it is under the profile's root (or the root itself)."""
    root, path = Path(p.root).resolve(), Path(path).resolve()
    if path != root and root not in path.parents:
        raise OutsideRoot(f"{path} is not under the profile's root {root}")
    return path


def _write(p, path, data):
    _inside(p, path).write_bytes(data)


def _mkdir(p, path, **kw):
    _inside(p, path).mkdir(**kw)


def fixed_text(p, rel):
    """The module's text before the seams: module names ptid.x renamed <package>.x, LF line ends, the FIXES (each
    found exactly its count of times, make_topo's copied() only tested `old in s`). (Text such as "ptid/" stays: in
    probe_order_exact's benchmark it is a variable, and renaming it there left a name undefined.)"""
    s = (p.src/rel).read_bytes().decode("utf-8").replace("\r\n", "\n")
    s = re.sub(r"\bptid\.", f"{p.package}.", s)
    for fix in p.fixes.get(rel, ()):
        old, new, count, _ = fix_parts(fix)
        if old == new:
            raise CountError(f"{rel}: a FIX whose new text equals its old text changes nothing: {old[:60]!r}")
        found = s.count(old)
        if found != count:
            raise CountError(f"{rel}: a FIX's text is found {found} times, not {count}; update FIXES: {old[:60]!r}")
        s = s.replace(old, new)
    return s


def scope_regions(s, scope):
    """[(start, end)] of the text a seam's scope covers in the module text s."""
    tree = ast.parse(s)
    lines = s.splitlines(keepends=True)
    starts = [0]
    for line in lines:
        starts.append(starts[-1]+len(line))

    def whole(node):                                     # decorators and the def's lines, whole lines
        first = min([d.lineno for d in getattr(node, "decorator_list", [])]+[node.lineno])
        return starts[first-1], starts[node.end_lineno]

    defs = (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)
    if scope == "module":
        out, at = [], 0
        for node in tree.body:
            if isinstance(node, defs):
                a, b = whole(node)
                out.append((at, a))
                at = b
        return out+[(at, len(s))]
    kind, _, name = scope.partition(":")
    if kind == "func":
        hits = [n for n in tree.body if isinstance(n, (ast.FunctionDef, ast.AsyncFunctionDef)) and n.name == name]
    elif kind == "method":
        cls, _, meth = name.partition(".")
        hits = [m for n in tree.body if isinstance(n, ast.ClassDef) and n.name == cls
                for m in n.body if isinstance(m, (ast.FunctionDef, ast.AsyncFunctionDef)) and m.name == meth]
    else:
        raise ValueError(f"unknown seam scope {scope!r}")
    if len(hits) != 1:
        raise CountError(f"seam scope {scope!r}: {len(hits)} definitions")
    return [whole(hits[0])]


def apply_seam(s, seam, rel=None):
    """(s with the seam applied, its spans): every replacement's {seam, offset, old, new}, in application order,
    offset in the text right after that replacement (so undoing them in reverse order is positional). A seam whose new
    text equals its old text (a no-op that would be reported as applied) raises CountError."""
    if seam.old == seam.new:
        raise CountError(f"{rel or seam.file}: seam {seam.id} ({seam.scope}) changes nothing: its new text equals its "
                         f"old text {seam.old[:60]!r}")
    found = []
    for a, b in scope_regions(s, seam.scope):
        k = s.find(seam.old, a)
        while 0 <= k and k+len(seam.old) <= b:
            found.append(k)
            k = s.find(seam.old, k+max(1, len(seam.old)))
    if not seam.old or len(found) != seam.count:
        raise CountError(f"{rel or seam.file}: seam {seam.id} ({seam.scope}) found {len(found)} times, "
                         f"not {seam.count}: {seam.old[:60]!r}")
    spans, shift = [], 0
    for k in found:
        at = k+shift
        s = s[:at]+seam.new+s[at+len(seam.old):]
        spans.append(dict(seam=seam.id, offset=at, old=seam.old, new=seam.new))
        shift += len(seam.new)-len(seam.old)
    return s, spans


def seamed(p, rel):
    """(fixed_text with the profile's seams of rel applied in profile order, the spans of every replacement)."""
    s, spans = fixed_text(p, rel), []
    for seam in p.seams:
        if seam.file == rel:
            s, got = apply_seam(s, seam, rel)
            spans += got
    return s, spans


def unseamed(s, spans):
    """The positional inverse: in reverse application order, each recorded span (checked to hold the seam's new text)
    replaced by the seam's old text. On seamed(p, rel) it gives fixed_text(p, rel) back."""
    for sp in reversed(spans):
        a, b = sp["offset"], sp["offset"]+len(sp["new"])
        if s[a:b] != sp["new"]:
            raise CountError(f"seam {sp['seam']}: the span at {a} does not hold its new text")
        s = s[:a]+sp["old"]+s[b:]
    return s


def copied(p, rel):
    """The module's text as copied (make_topo's copied()): the rename, LF line ends and the FIXES (fixed_text), then
    the SEAMS (seamed). The fold runs on this text, so it sees seamed text."""
    return seamed(p, rel)[0]


def folded(p, rel, report=None):
    """copied(rel) with the adopted method folded in (step 2), repeated until nothing more folds."""
    s = copied(p, rel)
    for _ in range(200):
        edits = fold_edits(p, rel, s)
        if not edits:
            return s
        for a, b, new, what, where in sorted(edits, key=lambda e: e[0], reverse=True):
            if report is not None:
                report.append((rel, where, what))
            s = s[:a]+new+s[b:]
    raise SystemExit(f"{rel}: the fold does not settle")


_OPS = {ast.Eq: lambda a, b: a == b, ast.NotEq: lambda a, b: a != b, ast.Is: lambda a, b: a is b,
        ast.IsNot: lambda a, b: a is not b, ast.In: lambda a, b: a in b, ast.NotIn: lambda a, b: a not in b,
        ast.Lt: lambda a, b: a < b, ast.LtE: lambda a, b: a <= b, ast.Gt: lambda a, b: a > b,
        ast.GtE: lambda a, b: a >= b}
_LOW = (ast.Lambda, ast.NamedExpr, ast.IfExp)            # an expression put where a lower one stood needs parentheses
_ATOM = (ast.Name, ast.Constant, ast.Attribute, ast.Call, ast.Subscript, ast.List, ast.Dict, ast.Set)   # need none


def grouped(text):
    """text as an operand of and, or, not: in parentheses when it is itself one of them or lower."""
    return f"({text})" if isinstance(ast.parse(f"({text})", mode="eval").body, (ast.BoolOp, *_LOW)) else text


def switch_aliases(p, rel, tree):
    """{local name: module file} of the imported modules that have folded switches (for module.SWITCH)."""
    return {name: mod for node in ast.walk(tree) if isinstance(node, (ast.Import, ast.ImportFrom))
            for name, (mod, attr) in import_map(p, node, rel).items() if attr is None and mod in p.switches}


def switch_sets(p, rel, tree):
    """Where a module sets a folded switch: {index of the top-level statement: where and what}. A folded value must
    never change while the code runs, so make() refuses it in a kept statement or a driver (the study's own setters,
    main_cases.probe_settings for one, are dropped with the code that only they serve)."""
    own, aliases, out = p.switches.get(rel, {}), switch_aliases(p, rel, tree), {}
    for k, top in enumerate(tree.body):
        for node in ast.walk(top):
            targets = node.targets if isinstance(node, ast.Assign) else \
                [node.target] if isinstance(node, (ast.AugAssign, ast.AnnAssign)) else []
            for t in targets:
                if isinstance(t, ast.Attribute) and isinstance(t.value, ast.Name) and t.value.id in aliases \
                        and t.attr in p.switches[aliases[t.value.id]]:
                    out[k] = f"{rel}:{node.lineno}: sets the folded switch {t.value.id}.{t.attr}"
            if isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and node.func.id == "setattr" \
                    and node.args and isinstance(node.args[0], ast.Name) and node.args[0].id in aliases:
                out[k] = f"{rel}:{node.lineno}: setattr on {node.args[0].id}, which has folded switches"
            if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef, ast.Lambda)):
                for sub in ast.walk(node):
                    if isinstance(sub, ast.Name) and isinstance(sub.ctx, ast.Store) and sub.id in own:
                        out[k] = f"{rel}:{sub.lineno}: a local name shadows the folded switch {sub.id}"
                    if isinstance(sub, ast.Global) and set(sub.names) & set(own):
                        out[k] = f"{rel}:{sub.lineno}: sets the folded switch {sorted(set(sub.names) & set(own))}"
    return out


def fold_edits(p, rel, s):
    """One round of the fold on the module text s: [(start, end, new text, what, the names of the top-level statement
    it is in)] that do not overlap."""
    tree = ast.parse(s)
    lines = s.splitlines(keepends=True)
    starts = [0]
    for line in lines:
        starts.append(starts[-1]+len(line))

    def at(lineno, col):                                 # ast columns count UTF-8 bytes
        return starts[lineno-1]+len(lines[lineno-1].encode("utf-8")[:col].decode("utf-8"))

    def span(node):
        return at(node.lineno, node.col_offset), at(node.end_lineno, node.end_col_offset)

    def src(node):
        a, b = span(node)
        return s[a:b]

    own = p.switches.get(rel, {})
    aliases = switch_aliases(p, rel, tree)

    def fixed(node, test):
        """(True, value) when the adopted method fixes node's value; st.<name> only inside a branch's test."""
        if isinstance(node, ast.Constant):
            return True, node.value
        if isinstance(node, ast.Name) and isinstance(node.ctx, ast.Load) and node.id in own:
            return True, own[node.id]
        if isinstance(node, ast.Attribute) and isinstance(node.value, ast.Name) and isinstance(node.ctx, ast.Load):
            if test and node.value.id == "st" and node.attr in p.settings:
                return True, p.settings[node.attr]
            mod = aliases.get(node.value.id)
            if mod is not None and node.attr in p.switches[mod]:
                return True, p.switches[mod][node.attr]
        if isinstance(node, ast.UnaryOp) and isinstance(node.op, ast.Not):
            ok, v = fixed(node.operand, test)
            return (True, not v) if ok else (False, None)
        if isinstance(node, ast.BoolOp):
            vals = [fixed(v, test) for v in node.values]
            if all(ok for ok, _ in vals):
                out = None
                for _, v in vals:
                    out = v
                    if (not v) if isinstance(node.op, ast.And) else v:
                        break
                return True, out
            is_and = isinstance(node.op, ast.And)
            for k, (ok, v) in enumerate(vals):           # in a test: False in an and (True in an or) decides it, when
                if test and ok and bool(v) != is_and:    # nothing before it calls anything (so nothing is skipped)
                    if not any(isinstance(x, ast.Call) for u in node.values[:k] for x in ast.walk(u)):
                        return True, v
        if isinstance(node, ast.Compare) and all(type(o) in _OPS for o in node.ops):
            vals = [fixed(v, test) for v in [node.left, *node.comparators]]
            if all(ok for ok, _ in vals):
                xs = [v for _, v in vals]
                return True, all(_OPS[type(o)](a, b) for o, a, b in zip(node.ops, xs, xs[1:]))
        return False, None

    def partial(node):
        """A test the method decides only in part: the source of what is left, or None (nothing to drop)."""
        if not isinstance(node, ast.BoolOp):
            if isinstance(node, ast.UnaryOp) and isinstance(node.op, ast.Not):
                inner = partial(node.operand)
                return None if inner is None else f"not {grouped(inner)}"
            return None
        keep, dropped, is_and = [], False, isinstance(node.op, ast.And)
        for v in node.values:
            ok, val = fixed(v, True)
            if ok and bool(val) == is_and:               # True in an and, False in an or: drop it
                dropped = True
                continue
            inner = partial(v)
            dropped = dropped or inner is not None
            keep.append(src(v) if inner is None else inner)
        if not (dropped and keep):
            return None
        return keep[0] if len(keep) == 1 else (" and " if is_and else " or ").join(map(grouped, keep))

    parents = {}
    for node in ast.walk(tree):
        for child in ast.iter_child_nodes(node):
            parents[child] = node

    def block(first, last, cut):
        """Lines first..last (1-based, whole lines), `cut` spaces less indented (a line indented less loses all)."""
        chunk = lines[first-1:last]
        for node in ast.walk(tree):                      # a multi-line string would change with the indent
            if cut and isinstance(node, ast.Constant) and isinstance(node.value, str) and node.lineno >= first \
                    and node.end_lineno <= last and node.end_lineno > node.lineno:
                raise SystemExit(f"{rel}:{node.lineno}: a multi-line string in a folded branch")
        return "".join(x[min(cut, len(x)-len(x.lstrip(" "))):] if x.strip() else x for x in chunk)

    def else_line(node):
        """The line of an if statement's `else:` (its orelse is a block)."""
        indent = node.col_offset
        for k in range(node.orelse[0].lineno-1, node.body[-1].end_lineno, -1):
            x = lines[k-1]
            if x.strip().startswith("else") and len(x)-len(x.lstrip(" ")) == indent:
                return k
        raise SystemExit(f"{rel}:{node.lineno}: no else line")

    def is_elif(node):
        return lines[node.lineno-1][node.col_offset:].startswith("elif")

    def whole(node):                                     # the statement's lines, from its line start
        return starts[node.lineno-1], starts[node.end_lineno]

    edits, taken = [], []
    tops = [(starts[n.lineno-1], starts[n.end_lineno], frozenset(Module.bound(n))) for n in tree.body]

    def where(a):                                        # the names the top-level statement at a binds
        return next((names for lo, hi, names in tops if lo <= a < hi), frozenset())

    def free(a, b):
        return all(b <= x or a >= y for x, y in taken)

    def add(a, b, new, what):
        if free(a, b):
            edits.append((a, b, new, what, where(a)))
            taken.append((a, b))

    def inline(a, b, new, what):
        """add() for a part of a line: a comment later on the line keeps its column (two spaces at least)."""
        end = s.find("\n", b)
        rest = s[b:end if end >= 0 else len(s)]
        m = re.search(r"( +)#", rest)
        if m and not re.search(r"[#'\"]", rest[:m.start()]) and "\n" not in s[a:b]:
            room = len(m.group(1))+(b-a)-len(new)
            new, b = new+rest[:m.start()]+" "*max(2 if len(m.group(1)) >= 2 else 1, room), b+m.end(1)
        add(a, b, new, what)

    for node in ast.walk(tree):                          # outer nodes first; inner ones fold in the next round
        if isinstance(node, ast.If):
            ok, val = fixed(node.test, True)
            indent = node.col_offset
            pad = " "*indent
            a, b = whole(node)
            if not ok:
                rest = partial(node.test)
                if rest is not None:
                    ta, tb = span(node.test)
                    inline(ta, tb, rest, f"test {src(node.test)!r} -> {rest!r}")
                continue
            if node.body[0].lineno == node.lineno or (node.orelse and node.orelse[0].lineno == node.lineno):
                raise SystemExit(f"{rel}:{node.lineno}: a one-line if")
            chain = len(node.orelse) == 1 and isinstance(node.orelse[0], ast.If) and is_elif(node.orelse[0])
            if val:                                      # keep the body
                last = (node.orelse[0].lineno-1 if chain else else_line(node)-1 if node.orelse else node.end_lineno)
                if is_elif(node):                        # elif X (X holds): the chain's else
                    text = pad+"else:\n"+block(node.lineno+1, last, 0)
                else:
                    text = block(node.lineno+1, last, node.body[0].col_offset-indent)
                add(a, b, text, f"if {src(node.test)!r}: kept")
            else:                                        # keep the else side
                if not node.orelse:
                    siblings = [x for f in ("body", "orelse", "finalbody") for x in [getattr(parents[node], f, [])]
                                if node in x]
                    alone = bool(siblings) and len(siblings[0]) == 1 and not is_elif(node)
                    add(a, b, pad+"pass\n" if alone else "", f"if {src(node.test)!r}: dropped")
                elif chain:
                    nxt = node.orelse[0]
                    text = "".join(lines[nxt.lineno-1:node.end_lineno])
                    if not is_elif(node):                # its first elif becomes the if
                        text = text.replace("elif", "if", 1)
                    add(a, b, text, f"if {src(node.test)!r}: its elif kept")
                else:
                    k = else_line(node)
                    if is_elif(node):                    # elif ... else: the else stays the chain's else
                        text = "".join(lines[k-1:node.end_lineno])
                    else:
                        text = block(k+1, node.end_lineno, node.orelse[0].col_offset-indent)
                    add(a, b, text, f"if {src(node.test)!r}: else kept")
        elif isinstance(node, ast.IfExp):
            ok, val = fixed(node.test, True)
            if ok:
                pick = node.body if val else node.orelse
                text = src(pick)
                if isinstance(pick, _LOW):
                    text = f"({text})"
                a, b = span(node)
                par = parents.get(node)
                own_parens = isinstance(par, ast.ClassDef) or isinstance(par, ast.Call) and node in par.args
                if isinstance(pick, _ATOM) and s[a-1:a] == "(" and s[b:b+1] == ")" and not own_parens:
                    a, b = a-1, b+1                     # (x if c else y) -> x, not (x); f(x if c else y) -> f(x)
                inline(a, b, text, f"{src(node.test)!r} ? -> {text[:40]!r}")
        elif isinstance(node, (ast.Name, ast.Attribute)) and isinstance(node.ctx, ast.Load) \
                and not isinstance(parents.get(node), ast.Attribute):
            if isinstance(node, ast.Attribute) and not isinstance(node.value, ast.Name):
                continue
            ok, val = fixed(node, False)
            if ok and not isinstance(node, ast.Constant):
                a, b = span(node)
                inline(a, b, repr(val), f"{src(node)} -> {val!r}")
    return edits


def module_of(p, dotted, here=None, level=0):
    """The file (relative to the package) of a module named in an import, or None when it is not a module of the
    package."""
    if level:                                           # from .x import y, inside <package>/<pkg>/<file>
        base = here.split("/")[:-1][:len(here.split("/"))-level]
        parts = base+(dotted.split(".") if dotted else [])
    elif dotted == p.package or dotted.startswith(p.package+"."):
        parts = dotted.split(".")[1:]
    else:
        return None
    rel = "/".join(parts)
    if f"{rel}.py" in p.files:
        return f"{rel}.py"
    if f"{rel}/__init__.py" in p.files:
        return f"{rel}/__init__.py"
    return None


class Module:
    """A copied module: its top-level statements and what each one binds and mentions."""

    def __init__(self, p, rel, text):
        self.p, self.rel, self.text = p, rel, text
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
            out.update(import_map(self.p, node, self.rel))
        return out


def import_map(p, node, rel):
    """{bound name: (module file, name)} of one import; name None when the import binds a module (a submodule)."""
    out = {}
    if isinstance(node, ast.ImportFrom):
        src = module_of(p, node.module or "", rel, node.level)
        for a in node.names:
            if src is not None:
                sub = module_of(p, ".".join(filter(None, [node.module, a.name])), rel, node.level)
                out[a.asname or a.name] = (sub, None) if sub is not None else (src, a.name)
    elif isinstance(node, ast.Import):
        for a in node.names:
            src = module_of(p, a.name)
            if src is not None and a.asname:
                out[a.asname] = (src, None)
    return out


def mentions(node, mod, imports):
    """(module file, name) of the package's definitions that `node` mentions."""
    local = dict(imports)
    for sub in ast.walk(node):                          # imports inside functions bind names there
        if isinstance(sub, (ast.Import, ast.ImportFrom)) and sub is not node:
            local.update(import_map(mod.p, sub, mod.rel))
    out = set()
    top = {name for node, b in zip(mod.body, mod.binds) if not isinstance(node, (ast.Import, ast.ImportFrom))
           for name in b}                               # the module's own definitions (imports are handled above)
    for sub in ast.walk(node):
        if isinstance(sub, (ast.Import, ast.ImportFrom)):
            for name, (src, attr) in import_map(mod.p, sub, mod.rel).items():
                if attr is not None:
                    out.add((src, attr))
        elif isinstance(sub, ast.Name) and not isinstance(sub.ctx, ast.Store):   # a class field, a local: binds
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


def make(p):
    """Generate the package: p.dst (the trimmed, folded copy) and FOLDS.md at p.folds_path. Returns a summary
    (kept and dropped modules, the folds shown, the kept names) for the profile's docs."""
    report = []
    mods = {rel: Module(p, rel, folded(p, rel, report)) for rel in p.files}
    study_lines = sum(len(copied(p, rel).splitlines()) for rel in p.files)
    want, queue = set(), []
    reexport = {rel: set() for rel in p.files}         # names another module takes from this module's imports

    def need(item):
        if item[0] in mods and item[1] is not None and item not in want:
            want.add(item)
            queue.append(item)

    for d in p.drivers:                                 # the drivers keep everything they mention
        drv = Module(p, d, (p.here/d).read_text(encoding="utf-8"))
        drv_imports = drv.imports()
        for node in drv.body:
            for item in mentions(node, drv, drv_imports):
                need(item)
        for name, (src, attr) in drv_imports.items():
            if attr is not None:
                need((src, attr))
    keep = {rel: set() for rel in p.files}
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
    for rel, mod in [*mods.items(), *((d, Module(p, d, (p.here/d).read_text(encoding="utf-8"))) for d in p.drivers)]:
        sets = switch_sets(p, rel, mod.tree)
        bad = [sets[k] for k in sorted(sets) if rel not in mods or k in keep[rel]]
        if bad:
            raise SystemExit("\n".join(bad))
    if p.dst.exists():
        shutil.rmtree(_inside(p, p.dst))
    _mkdir(p, p.dst)
    _write(p, p.dst/"__init__.py", p.package_doc.encode("utf-8"))
    total, dropped = (0, 0), []
    for rel, mod in mods.items():
        out = p.dst/rel
        _mkdir(p, out.parent, parents=True, exist_ok=True)
        if rel.endswith("__init__.py"):
            _write(p, out, mod.text.encode("utf-8"))
            continue
        if not any(mod.binds[k] for k in keep[rel]):    # nothing of it is used (arm D's anchors.py, for one)
            dropped.append(rel)
            total = (total[0]+len(mod.lines), total[1])
            continue
        used = set(reexport[rel])                       # names the kept statements use (for the imports)
        for k in keep[rel]:
            used |= {n.id for n in ast.walk(mod.body[k]) if isinstance(n, ast.Name) and not isinstance(n.ctx, ast.Store)}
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
        _write(p, out, body.encode("utf-8"))
        total = (total[0]+len(mod.lines), total[1]+len(body.splitlines()))
    kept = {rel: set().union(*(mods[rel].binds[k] for k in keep[rel])) for rel in p.files}
    shown = [(rel, sorted(names), what) for rel, names, what in report        # folds in what the package keeps
             if rel.endswith("__init__.py") or (rel not in dropped and (not names or names & kept[rel]))]
    print(f"{p.package}/: {len(p.files)-len(dropped)} of {len(p.files)} modules, {total[1]} of the study's "
          f"{study_lines} lines kept; {len(shown)} folds in the kept code ({len(report)} in all); not used: "
          f"{', '.join(dropped) or 'none'}")
    _write(p, p.folds_path, (
        p.folds_header
        + "".join(f"| {rel} | {', '.join(names) or '(module)'} | `{' '.join(what.split()).replace('|', '/')}` |\n"
                  for rel, names, what in shown)).encode("utf-8"))
    summary = dict(kept_files=[rel for rel in p.files if rel not in dropped], dropped_files=dropped, kept=kept,
                   shown=shown, report=report, lines=total[1], study_lines=study_lines)
    if p.docs:                                          # the kernel's own docs, after the tree and FOLDS.md
        write_docs(p, summary)
    return summary


# --- the kernel's docs (DESIGN.md section 3): SEAMS.md and KERNEL.json in dst, written after the tree ---------------

def _jsonable(x):
    if isinstance(x, Path):
        return x.as_posix()
    if isinstance(x, Seam):
        return {k: getattr(x, k) for k in ("id", "file", "scope", "old", "new", "count", "why")}
    if isinstance(x, dict):
        return {str(k): _jsonable(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [_jsonable(v) for v in x]
    return x


def profile_digest(p):
    """sha256 of the profile's declarative content: what it copies, fixes, seams and folds (not its paths, and the
    driver globs in place of the driver list when they are given)."""
    import hashlib
    import json
    dst = Path(p.dst).resolve().relative_to(Path(p.root).resolve()).as_posix()
    folds = Path(p.folds_path).resolve().relative_to(Path(p.root).resolve()).as_posix()
    content = dict(name=p.name, rev=p.rev, package=p.package, files=p.files,
                   drivers=p.driver_globs or p.drivers, package_doc=p.package_doc, fixes=p.fixes, seams=p.seams,
                   switches=p.switches, settings=p.settings, dst=dst, folds_path=folds, folds_header=p.folds_header,
                   seams_header=p.seams_header, docs=p.docs)
    text = json.dumps(_jsonable(content), sort_keys=True, separators=(",", ":"), default=repr)
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def found_counts(p, rel):
    """[(kind, index or seam id, expected, found)] of the FIXES and SEAMS of rel, found on the text they apply to."""
    s = (p.src/rel).read_bytes().decode("utf-8").replace("\r\n", "\n")
    s = re.sub(r"\bptid\.", f"{p.package}.", s)
    out = []
    for k, fix in enumerate(p.fixes.get(rel, ())):
        old, new, count, _ = fix_parts(fix)
        out.append(("FIX", k, count, s.count(old)))
        s = s.replace(old, new)
    for seam in p.seams:
        if seam.file == rel:
            s, spans = apply_seam(s, seam, rel)
            out.append(("SEAM", seam.id, seam.count, len(spans)))
    return out


def _block(text):
    fence = "````" if "```" in text else "```"
    return f"{fence}python\n{text}{'' if text.endswith(chr(10)) or not text else chr(10)}{fence}\n" if text \
        else "(empty: a pure deletion)\n"


def seams_md(p):
    out = [p.seams_header]
    counts = {(rel, kind, key): found for rel in p.files for kind, key, _, found in found_counts(p, rel)}
    out.append("\n## FIXES\n")
    n = 0
    for rel in p.files:
        for k, fix in enumerate(p.fixes.get(rel, ())):
            old, new, count, why = fix_parts(fix)
            n += 1
            out.append(f"\n### F{n}: `{rel}`, scope module (exact text), expected {count}, found "
                       f"{counts[(rel, 'FIX', k)]}\n\n{why or '(no reason given)'}\n\nold:\n\n{_block(old)}\nnew:\n\n"
                       f"{_block(new)}")
    out.append("\n## SEAMS\n")
    for seam in p.seams:
        out.append(f"\n### {seam.id}: `{seam.file}`, scope `{seam.scope}`, expected {seam.count}, found "
                   f"{counts[(seam.file, 'SEAM', seam.id)]}\n\n{seam.why}\n\nold:\n\n{_block(seam.old)}\nnew:\n\n"
                   f"{_block(seam.new)}")
    return "".join(out)


def settings_read(p):
    """The Settings fields (method/identify.py's class Settings, as kept) that the kept code reads as attributes."""
    ident = Path(p.dst)/"method"/"identify.py"
    if not ident.exists():
        return []
    tree = ast.parse(ident.read_text(encoding="utf-8"))
    fields = [t.target.id for n in tree.body if isinstance(n, ast.ClassDef) and n.name == "Settings"
              for t in n.body if isinstance(t, ast.AnnAssign) and isinstance(t.target, ast.Name)]
    attrs = set()
    for f in sorted(Path(p.dst).rglob("*.py")):
        attrs |= {n.attr for n in ast.walk(ast.parse(f.read_text(encoding="utf-8"))) if isinstance(n, ast.Attribute)}
    return [x for x in fields if x in attrs]


def write_docs(p, summary):
    import hashlib
    import json
    _write(p, Path(p.dst)/"SEAMS.md", seams_md(p).encode("utf-8"))
    dst = Path(p.dst)
    files = {x.relative_to(dst).as_posix(): hashlib.sha256(x.read_bytes()).hexdigest()
             for x in sorted(dst.rglob("*"), key=lambda x: x.relative_to(dst).as_posix())
             if x.is_file() and x.name != "KERNEL.json" and "__pycache__" not in x.parts}
    doc = dict(study_rev=p.rev, profile_sha256=profile_digest(p), files=files, kept_files=summary["kept_files"],
               dropped_files=summary["dropped_files"],
               seams=[dict(id=s.id, file=s.file, scope=s.scope, count=s.count) for s in p.seams],
               settings_read=settings_read(p))
    _write(p, dst/"KERNEL.json", (json.dumps(doc, indent=1)+"\n").encode("utf-8"))
