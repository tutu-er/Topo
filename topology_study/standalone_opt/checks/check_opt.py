"""The equivalence checks of DESIGN.md section 9.2.

    python checks/check_opt.py --quick       # checks 0-4
    python checks/check_opt.py 0 2           # the named checks only
    python checks/check_opt.py 5 [--feeders F12[,FL,F28]] [--settings OPT,D,...]

Exit code 0 when every check passes, 1 on any failure, 2 when a check is skipped or inconclusive (as the frozen
standalone/check_equivalence.py). Each check writes results/checks/<n>.json.

0. Engine faithful: the TOPO profile (the extracted pinned make_topo.py's constants) regenerates standalone/topo/ and
   standalone/FOLDS.md into a temp root; their file set and bytes equal the pinned blobs (LF-normalised).
1. Kernel: regenerated from the pinned revision, byte for byte equal to the committed kernel/; every kernel statement
   is a statement of fold(seam(fix(copied))) in order (check_equivalence's check_same_code logic); the seam audit
   (every statement the seams change lies under a recorded seam span, every seam changes a statement, every
   replacement replayed alone changes the module's AST, the positional inverse restores fix(copied) exactly); the
   profile's FILES, SWITCHES and SETTINGS are make_topo.py's except the declared differences; the folded SETTINGS have
   the values of the study's arms VAL0, VLP, VLPE, W0, W1 and W2 (checks/oracle.py, a subprocess on the pinned tree)
   and no option-owned field is folded; the dropped modules are the pinned ones.
2. Static audit (AST) of kernel, opt, checks and tests: (a) price= on every Model (bare name) and model_of,
   first_tree, identify, refit, probe_day, day_end call; (b) no PENALTY, ETA_HOURS, START_CLIMB, SWITCH_CLIMB or ST in
   the kernel (Model.__init__'s two price locals apart); (c) environment access (os.environ/environb, getenv, putenv,
   unsetenv, as attributes, imported names or getattr strings) only on the allow-list; (d) no PTID_ in kernel or opt
   Python files; (e) every core.<name> / core.<module>.<attr> used is in opt/core.py and resolves (core reached as an
   alias, as opt.core, or through names imported from it, kernel modules included); (f) only opt/core.py imports
   kernel. Then the kernel's kept modules import, and Model needs its price.
3. Settings: asdict(settings(o)) equals asdict of the study's arm (W2, W0, W1 = VLPE, VLP, VAL0 and the reselect,
   polish and node_price flips; oracle subprocess) field for field and type for type, first_settings(o) equals
   replace(arm, reselect_every=False), settings(VAL0) is end_val0's VAL0; the folded keys hold the fold's values.
4. Price: the kernel Model(..., price=(kind, eta_hours)) against the study's Model under PTID_PENALTY / PTID_ETA_HOURS
   (one oracle subprocess per pair) on F12's and F28's data: kind, eta hours, eta, beta, alpha, N (==), leaves, load;
   p2 with eta hours above T raises ValueError on both sides, orig and bic do not.
5. Algorithm 1: alg1.algorithm1 + certify.certificate against the study's start (node_probe2.refit with ST = the
   arm, then leader_fixed.certs; oracle subprocess under PTID_PENALTY) for OPT, its single flips (node_price wide and
   none, reselect conditional, polish after, penalty orig and bic), D and VAL0, each side in its own subprocess, one
   at a time (--feeders, default F12), both with one thread (oracle.child_env). Exact where every captured solve on
   both sides is proved and neither solver log is truncated (canonical tree, |dH| <= 1e-9, moves, stop, passes,
   certificate fields; the Settings refit received, the price and the data are solver-free), else 9.3's attribution
   to stopped solves. Each row keeps both sides' trees, moves and per-pass records.
"""
from __future__ import annotations

import argparse
import ast
import difflib
import json
import math
import subprocess
import sys
import tempfile
import time
import traceback
from pathlib import Path

HERE = Path(__file__).resolve().parents[1]               # standalone_opt/
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

from gen import engine, profiles, source                 # noqa: E402

STUDY_REV = profiles.STUDY_REV
STANDALONE = "topology_study/standalone"
KERNEL_DIR = profiles.KERNEL_DIR


def lf(b: bytes) -> bytes:
    return b.replace(b"\r\n", b"\n")


def compare_trees(made: dict, want: dict, what: str) -> list:
    """Differences between two {name: bytes} maps, LF-normalised."""
    bad = [f"{what}: {name} only in the pinned blobs" for name in sorted(set(want)-set(made))]
    bad += [f"{what}: {name} only in the generated tree" for name in sorted(set(made)-set(want))]
    bad += [f"{what}: {name} differs" for name in sorted(set(made) & set(want)) if lf(made[name]) != lf(want[name])]
    return bad


def files_under(root: Path) -> dict:
    return {x.relative_to(root).as_posix(): x.read_bytes() for x in sorted(root.rglob("*")) if x.is_file()}


def check0():
    """Engine faithful (section 9.2 check 0)."""
    with source.source(STUDY_REV) as tree, tempfile.TemporaryDirectory(prefix="opt_check0_") as tmp:
        root = Path(tmp)
        p = profiles.TOPO(tree, root)
        engine.make(p)
        top = sorted(x.name for x in root.iterdir())
        bad = [] if top == ["FOLDS.md", "topo"] else [f"the TOPO profile wrote {top} under its root"]
        made = files_under(root/"topo")
        want = source.blobs(STUDY_REV, f"{STANDALONE}/topo")
        bad += compare_trees(made, want, "topo")
        bad += compare_trees({"FOLDS.md": (root/"FOLDS.md").read_bytes()},
                             {"FOLDS.md": source.blob(STUDY_REV, f"{STANDALONE}/FOLDS.md")}, "FOLDS")
    if bad:
        raise AssertionError("; ".join(bad[:8]))
    return (f"standalone/topo ({len(made)} files) and FOLDS.md regenerated from {STUDY_REV} with TOPO equal the "
            f"pinned blobs byte for byte (LF-normalised)")


# ======================================================================================================================
# check 1: the kernel regenerated, statement identity, the seam audit
# ======================================================================================================================

def statement_ranges(text):
    """[(start, end, ast.dump)] of the module's top-level statements: whole lines, decorators included."""
    tree = ast.parse(text)
    lines = text.splitlines(keepends=True)
    starts = [0]
    for line in lines:
        starts.append(starts[-1]+len(line))
    out = []
    for node in tree.body:
        first = min([d.lineno for d in getattr(node, "decorator_list", [])]+[node.lineno])
        out.append((starts[first-1], starts[node.end_lineno], ast.dump(node)))
    return out


def _fwd(x, o, lo, ln, end):
    """Position x before an edit ([o, o+lo) replaced by ln characters) -> after it."""
    if x < o or (end and x == o):
        return x
    if x >= o+lo:
        return x+ln-lo
    return o+ln if end else o


def _back(x, o, lo, ln, end):
    """Position x after an edit -> before it."""
    if x < o or (end and x == o):
        return x
    if x >= o+ln:
        return x-ln+lo
    return o+lo if end else o


def span_sides(spans):
    """Each recorded replacement's range in the unseamed text (its old text) and in the seamed text (its new text)."""
    edits = [(sp["offset"], len(sp["old"]), len(sp["new"])) for sp in spans]
    out = []
    for i, (o, lo, ln) in enumerate(edits):
        a, b = o, o+ln
        for o2, lo2, ln2 in edits[i+1:]:
            a, b = _fwd(a, o2, lo2, ln2, False), _fwd(b, o2, lo2, ln2, True)
        c, d = o, o+lo
        for o2, lo2, ln2 in reversed(edits[:i]):
            c, d = _back(c, o2, lo2, ln2, False), _back(d, o2, lo2, ln2, True)
        out.append(((c, d), (a, b)))
    return out


def _dump(text):
    """ast.dump of the module text, None when it does not parse (an intermediate text of a multi-part seam)."""
    try:
        return ast.dump(ast.parse(text))
    except SyntaxError:
        return None


def replay_audit(unseamed, seamed, spans, rel):
    """Every replacement changes the module's code where it is applied: the recorded spans replayed one at a time on
    the unseamed text, in application order; each must change the module's ast.dump (a no-op or a comment-only
    replacement would otherwise pass the alignment whenever another seam changes the same statement), and the replay
    must end on the seamed text."""
    bad, s, before = [], unseamed, _dump(unseamed)
    for sp in spans:
        a, old, new = sp["offset"], sp["old"], sp["new"]
        if s[a:a+len(old)] != old:
            return bad+[f"{rel}: seam {sp['seam']}: the replay does not find its old text at offset {a}"]
        s = s[:a]+new+s[a+len(old):]
        after = _dump(s)
        if after is not None and after == before:
            bad.append(f"{rel}: seam {sp['seam']} at offset {a} changes no statement where it is applied (the "
                       f"module's AST is the same before and after it)")
        before = after
    if s != seamed:
        bad.append(f"{rel}: the replay of the recorded spans does not give the seamed text")
    return bad


def seam_audit(p, rel):
    """Check 1's seam audit of one module (DESIGN.md 9.2): (a) the top-level statements of fix(copied) and
    seam(fix(copied)) aligned by ast.dump; every statement without an equal partner overlaps a recorded span (old text
    on the unseamed side, new text on the seamed side), and every replacement has such a statement on one side; (b) the
    positional inverse of the recorded spans gives fix(copied) back byte for byte; (c) every replacement, replayed
    alone in application order, changes the module's AST (replay_audit)."""
    unseamed = engine.fixed_text(p, rel)
    seamed, spans = engine.seamed(p, rel)
    bad = []
    if engine.unseamed(seamed, spans) != unseamed:
        bad.append(f"{rel}: the positional inverse does not restore the unseamed text")
    bad += replay_audit(unseamed, seamed, spans, rel)
    su, ss = statement_ranges(unseamed), statement_ranges(seamed)
    sm = difflib.SequenceMatcher(None, [d for *_, d in su], [d for *_, d in ss], autojunk=False)
    pu, ps = set(), set()
    for tag, i1, i2, j1, j2 in sm.get_opcodes():
        if tag == "equal":
            pu |= set(range(i1, i2))
            ps |= set(range(j1, j2))
    sides = span_sides(spans)
    hit = lambda r, a, b: r[1] > r[0] and r[0] < b and a < r[1]
    lone_u = [(a, b) for i, (a, b, _) in enumerate(su) if i not in pu]
    lone_s = [(a, b) for j, (a, b, _) in enumerate(ss) if j not in ps]
    for a, b in lone_u:
        if not any(hit(old, a, b) for old, _ in sides):
            bad.append(f"{rel}: a statement at offset {a} of the unseamed text changed with no seam over it")
    for a, b in lone_s:
        if not any(hit(new, a, b) for _, new in sides):
            bad.append(f"{rel}: a statement at offset {a} of the seamed text changed with no seam over it")
    for sp, (old, new) in zip(spans, sides):
        if not (any(hit(old, a, b) for a, b in lone_u) or any(hit(new, a, b) for a, b in lone_s)):
            bad.append(f"{rel}: seam {sp['seam']} at offset {sp['offset']} changes no statement")
    return bad, len(spans), len(lone_u), len(lone_s)


def same_code(p, kernel_dir):
    """check_equivalence.check_same_code's logic (standalone/check_equivalence.py:105-136 at the pinned revision):
    every top-level statement of each kernel module is a statement of the folded, seamed module, in the same order
    (an import may keep only some of its names)."""
    bad, kept, total = [], 0, 0
    same_import = lambda a, b: (type(a) is type(b) and getattr(a, "module", None) == getattr(b, "module", None)
                                and getattr(a, "level", 0) == getattr(b, "level", 0)
                                and {(x.name, x.asname) for x in a.names} <= {(x.name, x.asname) for x in b.names})
    for rel in p.files:
        if not (kernel_dir/rel).exists():
            continue
        mine = ast.parse((kernel_dir/rel).read_text(encoding="utf-8")).body
        theirs = ast.parse(engine.folded(p, rel)).body
        total += len(theirs)
        j = 0
        for node in mine:
            if isinstance(node, (ast.Import, ast.ImportFrom)):
                if not any(same_import(node, t) for t in theirs):
                    bad.append(f"{rel}: an import not in the study's module, line {node.lineno}")
                kept += 1
                continue
            while j < len(theirs) and ast.dump(theirs[j]) != ast.dump(node):
                j += 1
            if j == len(theirs):
                bad.append(f"{rel}: line {node.lineno} is not the study's statement (or is out of order)")
            else:
                j, kept = j+1, kept+1
    return bad, kept, total


STUDY_ARMS = ("VAL0", "VLP", "VLPE", "W0", "W1", "W2")   # the arms whose values the SETTINGS fold holds (8.1)
OWNED = ("node_gamma", "node_price_from", "K", "reselect_every", "loop_polish", "end_polish")   # the options' (4.1)


def folded_vs_arms(settings, switches, arms) -> list:
    """The KERNEL SETTINGS fold against the study's arms (as the frozen check_equivalence.check_settings compares its
    fold with VAL0): every folded key is a Settings field of each arm, with the folded value; and no field the options
    own (or the constant K) is folded, as a SETTINGS key or a SWITCHES name. `arms`: {arm: asdict(arm)}."""
    bad = [f"the study's arm {a} is missing" for a in STUDY_ARMS if a not in arms]
    for a in (a for a in STUDY_ARMS if a in arms):
        for k, v in settings.items():
            if k not in arms[a]:
                bad.append(f"folded {k}: not a Settings field of the study's {a}")
            elif arms[a][k] != v:
                bad.append(f"folded {k}: {v!r}, the study's {a} has {arms[a][k]!r}")
    owned = set(OWNED) & (set(settings) | {k for sw in switches.values() for k in sw})
    if owned:
        bad.append(f"option-owned fields folded: {sorted(owned)}")
    return bad


def check1():
    """Kernel regenerated byte for byte; statement identity modulo FIXES, SEAMS and FOLDS; the seam audit; the folded
    SETTINGS equal the study arms' values (oracle subprocess on the pinned tree)."""
    import make_kernel
    from checks import oracle
    bad = [f"regenerated: {x}" for x in make_kernel.check()]
    info = json.loads((KERNEL_DIR/"KERNEL.json").read_text(encoding="utf-8"))
    if tuple(info["dropped_files"]) != profiles.KERNEL_DROPPED:
        bad.append(f"dropped files {info['dropped_files']} are not the pinned {list(profiles.KERNEL_DROPPED)}")
    if info["study_rev"] != STUDY_REV:
        bad.append(f"KERNEL.json's study_rev {info['study_rev']} is not {STUDY_REV}")
    with source.source(STUDY_REV) as tree:
        p = profiles.KERNEL(tree, KERNEL_DIR)            # read only here: folded() and seamed() write nothing
        mt = profiles.make_topo(tree)
        if tuple(mt.FILES) != p.files:
            bad.append("the KERNEL profile's FILES are not make_topo.py's")
        for rel, sw in mt.SWITCHES.items():
            for k, v in sw.items():
                want = profiles.SWITCH_CHANGES.get((rel, k), v)
                if p.switches.get(rel, {}).get(k, "missing") != want:
                    bad.append(f"SWITCHES {rel} {k}: {p.switches.get(rel, {}).get(k, 'missing')!r} != {want!r}")
        if sum(map(len, p.switches.values())) != sum(map(len, mt.SWITCHES.values())):
            bad.append("the KERNEL SWITCHES have keys make_topo.py's do not")
        want_settings = {k: v for k, v in mt.SETTINGS.items() if k not in profiles.SETTINGS_LIVE}
        if p.settings != want_settings:
            bad.append("the KERNEL SETTINGS are not make_topo.py's minus loop_polish and end_polish")
        bad += folded_vs_arms(p.settings, p.switches, oracle.study(tree, "arms", list(STUDY_ARMS)))
        code_bad, kept, total = same_code(p, KERNEL_DIR)
        bad += code_bad
        n_spans = n_u = n_s = 0
        for rel in sorted({s.file for s in p.seams}):
            b, k, u, s = seam_audit(p, rel)
            bad += b
            n_spans, n_u, n_s = n_spans+k, n_u+u, n_s+s
        counts = {(s.file, s.id): s.count for s in p.seams}
        for rel in p.files:
            for kind, key, expected, found in engine.found_counts(p, rel):
                if expected != found:
                    bad.append(f"{rel}: {kind} {key} found {found} times, expected {expected}")
        n_seams = sum(counts.values())
    if bad:
        raise AssertionError("; ".join(bad[:8]))
    return (f"kernel/ regenerated from {STUDY_REV} equals the committed kernel/ byte for byte; {kept} of the {total} "
            f"top-level statements of fold(seam(fix(copied))) kept, every kernel statement the study's own; seam audit: "
            f"{len(p.seams)} seams, {n_seams} replacements in {len({s.file for s in p.seams})} modules, the changed "
            f"statements ({n_u} unseamed, {n_s} seamed) all under a seam, each replacement changes the code, positional "
            f"inverse exact; dropped files as pinned ({len(profiles.KERNEL_DROPPED)}); the {len(p.settings)} folded "
            f"SETTINGS have the study's values in {', '.join(STUDY_ARMS)} (oracle) and no option-owned field is folded")


# ======================================================================================================================
# check 2: the static audit (AST) of kernel, opt, checks and tests
# ======================================================================================================================

PRICED = ("model_of", "first_tree", "identify", "refit", "probe_day", "day_end")   # + Model as a bare name
STUDY_SIDE = ("checks/oracle.py",)      # runs the pinned study's own API (no price argument; its price from PTID_*)
GONE = ("PENALTY", "ETA_HOURS", "START_CLIMB", "SWITCH_CLIMB", "ST")
LOCAL_PRICE = ("method/model.py", "Model", "__init__", ("PENALTY", "ETA_HOURS"))   # `PENALTY, ETA_HOURS = price`
ENV_KERNEL = {                          # the allowed environment statements of the kernel, by statement (not line)
    "method/identify.py": 'for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):\n'
                          '    os.environ.setdefault(_v, "1")\n',
    "runs/node_study.py": 'for _key in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):\n'
                          '    os.environ.setdefault(_key, "1")\n',
    "runs/probe_order_exact.py": 'for key in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):\n'
                                 '    os.environ[key] = "1"\n',
}
ENV_FUNCS = {"opt/cli.py": "set_threads", "checks/oracle.py": "child_env"}   # the allowed functions of opt and checks


def package_files():
    """{"kernel": [...], "opt": [...], "checks": [...], "tests": [...]}: the .py files, relative to standalone_opt/."""
    return {d: sorted(x.relative_to(HERE).as_posix() for x in (HERE/d).rglob("*.py") if "__pycache__" not in x.parts)
            for d in ("kernel", "opt", "checks", "tests")}


def _parse(rel):
    return ast.parse((HERE/rel).read_text(encoding="utf-8"), filename=rel)


def _top_of(tree):
    """{id(node): the top-level statement holding it}."""
    out = {}
    for top in tree.body:
        for node in ast.walk(top):
            out[id(node)] = top
    return out


def audit_priced(rel, tree):
    """(a) every call of Model (a bare name) and of PRICED (a name or an attribute) passes price=."""
    bad = []
    for node in ast.walk(tree):
        if not isinstance(node, ast.Call):
            continue
        f = node.func
        name = f.id if isinstance(f, ast.Name) else f.attr if isinstance(f, ast.Attribute) else None
        if (isinstance(f, ast.Name) and name == "Model") or name in PRICED:
            if not any(k.arg == "price" for k in node.keywords):
                bad.append(f"{rel}:{node.lineno}: {name}(...) without price=")
    return bad


def audit_gone(rel, tree):
    """(b) no module-level binding, attribute or global load of PENALTY, ETA_HOURS, START_CLIMB, SWITCH_CLIMB, ST in
    the kernel; PENALTY and ETA_HOURS only as Model.__init__'s locals; no ST name at all."""
    bad = []
    for top in tree.body:
        if isinstance(top, (ast.Assign, ast.AnnAssign, ast.AugAssign, ast.Import, ast.ImportFrom,
                            ast.FunctionDef, ast.ClassDef)):
            names = engine.Module.bound(top)
            if set(names) & set(GONE):
                bad.append(f"{rel}:{top.lineno}: binds {sorted(set(names) & set(GONE))} at module level")
    allowed = set()
    file, cls, meth, names = LOCAL_PRICE
    if rel == f"kernel/{file}":
        for c in tree.body:
            if isinstance(c, ast.ClassDef) and c.name == cls:
                for m in c.body:
                    if isinstance(m, ast.FunctionDef) and m.name == meth:
                        local = {n.id for n in ast.walk(m) if isinstance(n, ast.Name) and isinstance(n.ctx, ast.Store)}
                        if set(names) <= local:
                            allowed = {id(n) for n in ast.walk(m) if isinstance(n, ast.Name) and n.id in names}
    for node in ast.walk(tree):
        if isinstance(node, ast.Attribute) and node.attr in GONE:
            bad.append(f"{rel}:{node.lineno}: attribute .{node.attr}")
        elif isinstance(node, ast.Name) and node.id in GONE and id(node) not in allowed:
            bad.append(f"{rel}:{node.lineno}: name {node.id}")
        elif isinstance(node, (ast.Global, ast.Nonlocal)) and set(node.names) & set(GONE):
            bad.append(f"{rel}:{node.lineno}: global {sorted(set(node.names) & set(GONE))}")
    return bad


ENV_NAMES = ("environ", "environb", "getenv", "getenvb", "putenv", "unsetenv")   # os's environment API
ENV_MODULES = ("os", "posix", "nt")


def env_access(node) -> bool:
    """Whether the node touches the process environment: an attribute named in ENV_NAMES (os.environ, os.putenv, ...,
    called or not), a call of such a bare name, an import of such a name (or *) from os/posix/nt under any alias, or a
    getattr / subscript with such a name as a string."""
    if isinstance(node, ast.Attribute):
        return node.attr in ENV_NAMES
    if isinstance(node, ast.Call):
        if isinstance(node.func, ast.Name) and node.func.id in ENV_NAMES:
            return True
        return (isinstance(node.func, ast.Name) and node.func.id == "getattr" and len(node.args) >= 2
                and isinstance(node.args[1], ast.Constant) and node.args[1].value in ENV_NAMES)
    if isinstance(node, ast.ImportFrom):
        return node.level == 0 and (node.module or "") in ENV_MODULES and any(
            a.name in ENV_NAMES or a.name == "*" for a in node.names)
    if isinstance(node, ast.Subscript):
        return isinstance(node.slice, ast.Constant) and node.slice.value in ENV_NAMES
    return False


def audit_environ(rel, tree):
    """(c) no environment access (env_access) except the allow-list, identified by statement."""
    bad, tops = [], _top_of(tree)
    kernel_ok = ENV_KERNEL.get(rel.removeprefix("kernel/")) if rel.startswith("kernel/") else None
    ok_dump = ast.dump(ast.parse(kernel_ok).body[0]) if kernel_ok else None
    for node in ast.walk(tree):
        if not env_access(node):
            continue
        top = tops[id(node)]
        if ok_dump is not None and ast.dump(top) == ok_dump:
            continue
        if isinstance(top, ast.FunctionDef) and ENV_FUNCS.get(rel) == top.name:
            continue
        bad.append(f"{rel}:{node.lineno}: an environment access outside the allow-list")
    return bad


def audit_ptid(rel):
    """(d) no PTID_ substring in a kernel or opt Python file (comments and docstrings included)."""
    return [f"{rel}: holds 'PTID_'"] if b"PTID_" in (HERE/rel).read_bytes() else []


def core_aliases(rel, tree):
    """(the names bound to opt.core in this file, {local name: core name} of the names imported from opt.core, the
    names bound to the opt package itself, through which core is reached as opt.core)."""
    alias, direct, roots = set(), {}, set()
    in_opt = rel.startswith("opt/")
    for node in ast.walk(tree):
        if isinstance(node, ast.ImportFrom):
            mod = node.module or ""
            if (node.level == 0 and mod == "opt") or (in_opt and node.level == 1 and mod == ""):
                alias |= {a.asname or a.name for a in node.names if a.name == "core"}
            if (node.level == 0 and mod == "opt.core") or (in_opt and node.level == 1 and mod == "core"):
                direct.update({a.asname or a.name: a.name for a in node.names})
        elif isinstance(node, ast.Import):
            for a in node.names:
                if a.name == "opt.core" and a.asname:
                    alias.add(a.asname)
                elif a.name == "opt.core" or (a.name.startswith("opt.") and not a.asname):
                    roots.add("opt")                    # `import opt.core` / `import opt.x` bind opt
                elif a.name == "opt":
                    roots.add(a.asname or "opt")
    return alias, direct, roots


def core_uses(files, modules=frozenset()):
    """{(name, attr or None)} of every core.<name> and core.<module>.<attr> in the files. Core is reached through an
    alias (`from opt import core [as c]`, `from . import core`, `import opt.core as c`), as `opt.core` (`import
    opt.core`, `import opt`), or through names imported from it (`from opt.core import x`, `from .core import x`). A
    name of `modules` (core.py's kernel module aliases) imported so, or assigned from `core.<module>`, is itself a
    module alias: its `.attr` is recorded as (module, attr), so the trim's reach is checked for it too."""
    uses = set()
    for rel in files:
        tree = _parse(rel)
        alias, direct, roots = core_aliases(rel, tree)
        uses |= {(n, None) for n in direct.values()}
        is_core = lambda x: (isinstance(x, ast.Name) and x.id in alias) or (
            isinstance(x, ast.Attribute) and x.attr == "core" and isinstance(x.value, ast.Name) and x.value.id in roots)
        mod_alias = {local: name for local, name in direct.items() if name in modules}
        for node in ast.walk(tree):                      # `pc = core.probe_cert`: pc is a module alias too
            if isinstance(node, (ast.Assign, ast.AnnAssign)) and isinstance(node.value, ast.Attribute) \
                    and is_core(node.value.value) and node.value.attr in modules:
                for t in (node.targets if isinstance(node, ast.Assign) else [node.target]):
                    if isinstance(t, ast.Name):
                        mod_alias[t.id] = node.value.attr
        for node in ast.walk(tree):
            if not isinstance(node, ast.Attribute):
                continue
            if is_core(node.value):
                uses.add((node.attr, None))
            elif isinstance(node.value, ast.Attribute) and is_core(node.value.value):
                uses.add((node.value.attr, node.attr))
            elif isinstance(node.value, ast.Name) and node.value.id in mod_alias:
                uses.add((mod_alias[node.value.id], node.attr))
    return uses


def core_surface():
    """(the names opt/core.py binds, its kernel module aliases, its {(module, attr)} mentions)."""
    tree = _parse("opt/core.py")
    binds = set().union(*(engine.Module.bound(n) for n in tree.body))
    modules = {a.asname or a.name for n in tree.body if isinstance(n, ast.ImportFrom) and (n.module or "")
               .startswith("kernel") for a in n.names}
    mentioned = {(n.value.id, n.attr) for n in ast.walk(tree)
                 if isinstance(n, ast.Attribute) and isinstance(n.value, ast.Name) and n.value.id in modules}
    return binds, modules, mentioned


def audit_core(files):
    """(e) every core.<name> and core.<module>.<attr> that opt, checks and tests use is bound or mentioned in core.py
    and resolves in the generated kernel (opt.core imported)."""
    from opt import core
    binds, modules, mentioned = core_surface()
    bad, uses = [], core_uses(files, modules)
    for name, attr in sorted(uses, key=str):
        if name not in binds or not hasattr(core, name):
            bad.append(f"core.{name}: not bound in opt/core.py")
        elif attr is not None and name in modules:
            if (name, attr) not in mentioned:
                bad.append(f"core.{name}.{attr}: not mentioned in opt/core.py (the trim would not keep it)")
            elif not hasattr(getattr(core, name), attr):
                bad.append(f"core.{name}.{attr}: not in the generated kernel")
    for name, attr in sorted(mentioned):                # core.py's own mentions resolve too
        if not hasattr(getattr(core, name), attr):
            bad.append(f"opt/core.py: {name}.{attr} is not in the generated kernel")
    return bad, len(uses), len(mentioned)


def audit_imports(rel, tree):
    """(f) no import of kernel (at any depth) outside opt/core.py, including import_module / __import__ by a string."""
    bad = []
    for node in ast.walk(tree):
        mods = []
        if isinstance(node, ast.Import):
            mods = [a.name for a in node.names]
        elif isinstance(node, ast.ImportFrom) and node.level == 0:
            mods = [node.module or ""]
        elif isinstance(node, ast.Call) and node.args and isinstance(node.args[0], ast.Constant) \
                and isinstance(node.args[0].value, str) and (
                    (isinstance(node.func, ast.Attribute) and node.func.attr == "import_module")
                    or (isinstance(node.func, ast.Name) and node.func.id in ("__import__", "import_module"))):
            mods = [node.args[0].value]
        if any(m == "kernel" or m.startswith("kernel.") for m in mods):
            bad.append(f"{rel}:{node.lineno}: imports kernel")
    return bad


def audit():
    """Check 2's static audit: (problems, a summary dict)."""
    files = package_files()
    bad = []
    for group in ("kernel", "opt", "checks", "tests"):
        for rel in files[group]:
            tree = _parse(rel)
            if rel not in STUDY_SIDE:
                bad += audit_priced(rel, tree)
            if group == "kernel":
                bad += audit_gone(rel, tree)
            bad += audit_environ(rel, tree)
            if group in ("kernel", "opt"):
                bad += audit_ptid(rel)
            if group != "kernel" and rel != "opt/core.py":
                bad += audit_imports(rel, tree)
    users = [rel for g in ("opt", "checks", "tests") for rel in files[g] if rel != "opt/core.py"]
    core_bad, n_uses, n_mentions = audit_core(users)
    bad += core_bad
    return bad, dict(files={g: len(v) for g, v in files.items()}, core_uses=n_uses, core_mentions=n_mentions)


def model_probe():
    """The kernel imports cleanly; Model without price raises TypeError; with a price it builds (tiny arrays, no
    solver); an unknown kind raises ValueError without PTID_; p2 with more eta hours than the model's raises."""
    import numpy as np
    from opt import core
    mods = core.kernel_modules()
    rng = np.random.default_rng(0)
    T, n = 48, 4
    P = rng.normal(.5, .2, (T, n))
    Q = .3*P+rng.normal(0., .05, (T, n))
    Y = rng.normal(.01, .002, (T, n))
    V0sq = 1.+rng.normal(0., .001, T)
    bad = []
    make = core.Model                                   # an attribute call: audit (a) covers bare Model( calls
    try:
        make(P, Q, Y, V0sq)
        bad.append("Model(...) without price did not raise")
    except TypeError:
        pass
    m = make(P, Q, Y, V0sq, price=("p2", None))
    if not (m.penalty == "p2" and m.eta_hours is None and m.eta is not None and m.beta > 0 and m.N == T*n):
        bad.append(f"Model(..., price=('p2', None)): penalty {m.penalty}, eta {m.eta}, eta_hours {m.eta_hours}")
    o = make(P, Q, Y, V0sq, price=("orig", None))
    if o.eta is not None or o.alpha != (o.p_s*math.log(o.N)-2*o.lam)/o.N:
        bad.append("Model(..., price=('orig', None)): eta or alpha is not the method's")
    try:
        make(P, Q, Y, V0sq, price=("x", None))
        bad.append("an unknown price kind did not raise")
    except ValueError as e:
        if "PTID_" in str(e):
            bad.append("the price kind's message names PTID_")
    try:
        make(P, Q, Y, V0sq, price=("p2", T+1))
        bad.append("p2 with eta hours > T did not raise")
    except ValueError:
        pass
    return bad, len(mods)


def check2():
    """The static audit (a)-(f), plus: the kernel imports cleanly and Model needs its price."""
    bad, info = audit()
    probe_bad, n_mods = model_probe()
    bad += probe_bad
    if bad:
        raise AssertionError("; ".join(bad[:8]))
    f = info["files"]
    return (f"audit (a)-(f) clean on {f['kernel']} kernel, {f['opt']} opt, {f['checks']} checks and {f['tests']} "
            f"tests files ({info['core_uses']} core uses, {info['core_mentions']} module.attr mentions in core.py); "
            f"{n_mods} kept kernel modules import; Model needs price= (TypeError without), p2/orig build, unknown kind "
            f"and p2 eta_hours > T raise ValueError")


# ======================================================================================================================
# check 3: the options' Settings against the study's arms
# ======================================================================================================================

def option_forms():
    """[(name, Options, the study's arm, the changes that make the study's form of it)] (DESIGN.md 9.2 check 3): the
    presets, VLPE, VLP and VAL0, and the node_price, reselect and polish flips."""
    from dataclasses import replace
    from opt.options import PRESETS
    O, D = PRESETS["OPT"], PRESETS["D"]
    off, after = {"reselect_every": False}, {"loop_polish": False, "end_polish": True}
    return [("OPT", O, "W2", {}), ("OPT-W0", PRESETS["OPT-W0"], "W0", {}), ("D", D, "W1", {}),
            ("D (VLPE)", D, "VLPE", {}), ("D3", PRESETS["D3"], "W1", {}), ("P2", PRESETS["P2"], "W1", {}),
            ("VAL0 (also end_val0)", PRESETS["VAL0"], "VAL0", {}),
            ("D reselect=conditional (VLP)", replace(D, reselect="conditional"), "VLP", {}),
            ("D reselect=conditional polish=after (VAL0)", replace(D, reselect="conditional", polish="after"), "VAL0",
             {}),
            ("OPT node_price=wide", replace(O, node_price="wide"), "W1", {}),
            ("OPT node_price=none", replace(O, node_price="none"), "W0", {}),
            ("OPT reselect=conditional", replace(O, reselect="conditional"), "W2", off),
            ("OPT polish=after", replace(O, polish="after"), "W2", after),
            ("OPT reselect=conditional polish=after", replace(O, reselect="conditional", polish="after"), "W2",
             {**off, **after}),
            ("D node_price=none", replace(D, node_price="none"), "W0", {}),
            ("D node_price=general", replace(D, node_price="general"), "W2", {}),
            ("D polish=after", replace(D, polish="after"), "W1", after)]


def same_settings(mine: dict, theirs: dict) -> bool:
    """Field for field and type for type: equal dicts and equal sorted JSON (60 and 60.0 differ there)."""
    text = lambda d: json.dumps(d, sort_keys=True)
    return mine == theirs and text(mine) == text(theirs)


def check3():
    """asdict(settings(o)) == asdict(study arm) and first_settings(o) == replace(arm, reselect_every=False) for every
    option form (oracle subprocess on the pinned tree); the folded keys hold the fold's values in every preset."""
    from dataclasses import asdict
    from checks import oracle
    from opt import options
    forms = option_forms()
    specs = [s for _, _, arm, ch in forms for s in ([arm, ch], [arm, {**ch, "reselect_every": False}])]
    plain = lambda st: json.loads(json.dumps(asdict(st)))
    with source.source(STUDY_REV) as tree:
        theirs = oracle.study(tree, "forms", specs)
    bad = []
    for i, (name, o, arm, ch) in enumerate(forms):
        loop, first = theirs[2*i], theirs[2*i+1]
        if not same_settings(plain(options.settings(o)), loop):
            d = {k for k in loop if plain(options.settings(o)).get(k, "missing") != loop[k]}
            bad.append(f"{name}: settings(o) is not the study's {arm}{ch or ''} (fields {sorted(d) or 'types'})")
        if not same_settings(plain(options.first_settings(o)), first):
            bad.append(f"{name}: first_settings(o) is not replace({arm}, reselect_every=False)")
    if options.FOLDED != tuple(profiles.KERNEL_SETTINGS):
        bad.append("options.FOLDED is not the KERNEL profile's SETTINGS keys")
    end_val0 = plain(options.settings(options.PRESETS["VAL0"]))
    for name, o in options.PRESETS.items():
        for what, st in (("loop", plain(options.settings(o))), ("first", plain(options.first_settings(o))),
                         ("end_val0", end_val0)):
            got = {k: st[k] for k in profiles.KERNEL_SETTINGS}
            if got != profiles.KERNEL_SETTINGS:
                bad.append(f"{name} {what}: folded keys {sorted(k for k in got if got[k] != profiles.KERNEL_SETTINGS[k])}"
                           f" differ from the fold")
    if set(options.OWNED) & set(profiles.KERNEL_SETTINGS):
        bad.append("an option-owned field is folded")
    if bad:
        raise AssertionError("; ".join(bad[:8]))
    return (f"{len(forms)} option forms: asdict(settings(o)) and asdict(first_settings(o)) equal the study's "
            f"{', '.join(sorted({a for _, _, a, _ in forms}))} forms (presets, VLP, the node_price, reselect and polish "
            f"flips) field for field and type for type (oracle); end_val0 = VAL0; the "
            f"{len(profiles.KERNEL_SETTINGS)} folded keys hold the fold's values in the loop, first and end_val0 "
            f"Settings of all {len(options.PRESETS)} presets")


# ======================================================================================================================
# check 4: the line price, kernel Model(..., price=(kind, eta_hours)) against the study's Model under PTID_*
# ======================================================================================================================

PRICE_FEEDERS = ("F12", "F28")
ETA_HOURS = (None, 48, 120)
PRICE_FIELDS = ("eta", "beta", "alpha", "N")             # compared with == (DESIGN.md 9.2 check 4)


def price_record(data, price):
    """The record oracle.prices makes, on the kernel's side: the Model of core.model_of(data, price=price) (the gate
    deciding the load), or the exception it raises; eta_hours: the Model's own record of it (S1b, logging only)."""
    from checks import feeders
    from opt import core
    rec = dict(data=feeders.data_digest(data), T=int(len(data["P"])), raises=None)
    try:
        m, load = core.model_of(data, price=price)
        rec.update(kind=m.penalty, eta_hours=m.eta_hours, eta=m.eta, beta=m.beta, alpha=m.alpha, N=m.N,
                   leaves=m.leaves, load=bool(load))
    except ValueError as e:
        rec.update(raises=type(e).__name__, message=str(e))
    return json.loads(json.dumps(rec, default=str))      # as the oracle's answer (through JSON)


def check4():
    """For each price kind (orig, bic, p2) and eta hours (None, 48, 120), one oracle subprocess (PTID_PENALTY,
    PTID_ETA_HOURS set, every other PTID_* scrubbed) builds the study's Model on F12's and F28's data; the kernel's
    Model(..., price=(kind, eta_hours)) on the same data (same digest) has the same kind, eta hours, eta, beta, alpha
    and N (==), leaves and load gate. p2 with eta hours above T (120 on F12's 72 h) raises ValueError on both sides;
    orig and bic with 120 on F12 raise on neither and have eta None. Data building only, no solver."""
    from checks import feeders, oracle
    from opt import core
    datas = {name: core.Simulator(feeders.build(name, core)).history() for name in PRICE_FEEDERS}
    bad, rows = [], []
    with source.source(STUDY_REV) as tree:
        for kind in oracle.PRICE_KINDS:
            for h in ETA_HOURS:
                theirs = oracle.study(tree, "prices", list(PRICE_FEEDERS), kind=kind, eta_hours=h)
                for name in PRICE_FEEDERS:
                    mine = price_record(datas[name], (kind, h))
                    s = theirs[name]
                    what = f"{name} ({kind}, {h})"
                    if mine["data"] != s["data"]:
                        bad.append(f"{what}: the data differ (digest {mine['data']} vs {s['data']})")
                        continue
                    expect_raise = kind == "p2" and h is not None and h > mine["T"]
                    for side, r in (("kernel", mine), ("study", s)):
                        if bool(r["raises"]) != expect_raise:
                            bad.append(f"{what}: the {side} side {'raised ' + r['raises'] if r['raises'] else 'did not raise'}"
                                       f" ({'p2 with eta hours > T must raise' if expect_raise else 'must not raise'})")
                    if expect_raise:
                        if mine["raises"] != s["raises"]:
                            bad.append(f"{what}: raised {mine['raises']} vs the study's {s['raises']}")
                        rows.append(dict(feeder=name, kind=kind, eta_hours=h, T=mine["T"], raises=mine["raises"],
                                         same_message=mine.get("message") == s.get("message")))
                        continue
                    diff = [k for k in ("kind", "eta_hours", *PRICE_FIELDS, "leaves", "load")
                            if mine.get(k, "missing") != s.get(k, "missing")]
                    if diff:
                        bad.append(f"{what}: {', '.join(f'{k} {mine.get(k)!r} vs {s.get(k)!r}' for k in diff)}")
                    if kind != "p2" and (mine.get("eta") is not None or s.get("eta") is not None):
                        bad.append(f"{what}: eta is not None under {kind}")
                    rows.append(dict(feeder=name, kind=kind, eta_hours=h, T=mine["T"], raises=None,
                                     **{k: mine.get(k) for k in (*PRICE_FIELDS, "load")}))
    if bad:
        raise AssertionError("; ".join(bad[:8]))
    raised = [f"{r['feeder']} ({r['kind']}, {r['eta_hours']})" for r in rows if r["raises"]]
    return dict(message=(
        f"{len(rows)} (feeder, kind, eta hours) cases on {', '.join(PRICE_FEEDERS)} ({len(oracle.PRICE_KINDS)*len(ETA_HOURS)}"
        f" oracle subprocesses): the kernel Model's kind, eta hours, eta, beta, alpha, N, leaves and load gate equal the "
        f"study's (==, same data digests); ValueError on both sides for {', '.join(raised)} "
        f"(same message: {all(r['same_message'] for r in rows if r['raises'])}); orig and bic with 120 h on F12 raise "
        f"on neither side, eta None"), details=dict(rows=rows))


# ======================================================================================================================
# check 5: Algorithm 1 and the certificate against the study's start (node_probe2.refit with ST = the arm, then
# leader_fixed.certs), each side in its own subprocess, one at a time
# ======================================================================================================================

FEEDERS5 = ("F12", "FL", "F28")
PASS_KEYS = ("added", "reselect", "removed", "swaps", "polish")     # the oracle's per-pass record
STAGES = ("search", "certificate")
H_TOL = 1e-9                                                        # |H difference| (DESIGN.md 9.3)


def check5_forms():
    """[(name, Options, the study's arm, the changes that make its form)]: OPT, its single flips (node_price wide and
    none, reselect conditional, polish after, penalty orig and bic), D and VAL0 (DESIGN.md 9.2 check 5 (a)). The study
    side runs under PTID_PENALTY = the options' penalty and PTID_ETA_HOURS "0", which the study's model.py reads as None
    (x + 0: eta from all hours)."""
    from dataclasses import replace
    from opt.options import PRESETS
    O = PRESETS["OPT"]
    off, after = {"reselect_every": False}, {"loop_polish": False, "end_polish": True}
    return [("OPT", O, "W2", {}), ("node_price=wide", replace(O, node_price="wide"), "W1", {}),
            ("node_price=none", replace(O, node_price="none"), "W0", {}),
            ("reselect=conditional", replace(O, reselect="conditional"), "W2", off),
            ("polish=after", replace(O, polish="after"), "W2", after),
            ("penalty=orig", replace(O, penalty="orig"), "W2", {}), ("penalty=bic", replace(O, penalty="bic"), "W2", {}),
            ("D", PRESETS["D"], "W1", {}), ("VAL0", PRESETS["VAL0"], "VAL0", {})]


def opt_side(feeder, key):
    """The opt side of check 5 (in its own subprocess): core.reset(); the feeder's readings; alg1.algorithm1 with
    the options' Settings and price (kind, None); certify.certificate of its tree (in solvelog stage "certificate",
    as the study's start_job); the record oracle.refit makes, from opt and core only. `settings` is the Fit's: asdict of
    the Settings object algorithm1 passed to core.refit, not options.settings(o) recomputed here."""
    from checks import feeders
    from opt import alg1, certify, core, options
    o = options.from_key(key)
    core.reset()
    f = feeders.build(feeder, core)
    data = core.Simulator(f).history()
    with core.Capture("search") as cs:
        fit = alg1.algorithm1(data, o, price=options.price(o, None))
    with core.Capture("certificate") as cc, core.stage("certificate"):
        o_cert, summary = certify.certificate(fit.model, fit.tree, f)
    m = fit.model
    return dict(side="opt", settings=fit.settings, data=feeders.data_digest(data),
                tree=[list(C) for C in fit.tree], H=fit.H, moves=fit.moves, load=bool(fit.gate["load"]),
                stop=fit.stop, passes=[{k: p[k] for k in PASS_KEYS} for p in fit.passes],
                price=dict(kind=m.penalty, eta_hours=m.eta_hours, eta=m.eta, beta=m.beta, alpha=m.alpha, N=m.N, T=m.T,
                           leaves=m.leaves),
                outcome=o_cert, summary=summary, log=dict(search=cs.log, certificate=cc.log),
                solves=dict(search=[list(x) for x in cs.solves], certificate=[list(x) for x in cc.solves]),
                seconds=dict(search=cs.seconds, certificate=cc.seconds), log_full=cs.log_full or cc.log_full,
                M=core.M)


def opt_child(feeder, key):
    """opt_side in a subprocess of this script, in oracle.child_env(standalone_opt/, study=False): this process's
    environment without any PTID_* and with one thread for OpenMP, MKL and OpenBLAS, as the study side's, set before
    the child imports numpy whatever this process has."""
    from checks import oracle
    r = subprocess.run([sys.executable, "-B", str(Path(__file__).resolve()), "--opt-side", json.dumps([feeder, key])],
                       cwd=str(HERE), env=oracle.child_env(HERE, study=False), capture_output=True, text=True,
                       encoding="utf-8")
    if r.returncode:
        raise AssertionError("the opt side's subprocess failed: "+(r.stderr.strip().splitlines() or ["?"])[-1])
    return json.loads(r.stdout.strip().splitlines()[-1])


def solver_status(rec, M):
    """Per stage: the solver log's entries proved (status 2) and not, by kind; the node MIQPs (search.SOLVES) proved
    and not; the stopped entries with their gap in H and in units of m, in log order."""
    out = {}
    for stage in STAGES:
        log, solves = rec["log"][stage], rec["solves"][stage]
        kinds = {}
        for e in log:
            k = kinds.setdefault(e["kind"], [0, 0])
            k[e["status"] != 2] += 1
        stopped = [dict(step=e["step"], pass_=e["pass"], kind=e["kind"], size=e["size"], status=e["status"],
                        seconds=e["seconds"], gap_H=e["gap"], gap_m=None if e["gap"] is None else round(e["gap"]/M, 4))
                   for e in log if e["status"] != 2]
        out[stage] = dict(log=len(log), proved=sum(k[0] for k in kinds.values()),
                          stopped=sum(k[1] for k in kinds.values()), by_kind={k: dict(proved=a, stopped=b)
                                                                              for k, (a, b) in sorted(kinds.items())},
                          node_miqps=len(solves), node_stopped=sum(s[2] != 2 for s in solves), first_stopped=stopped[:1],
                          stopped_entries=stopped[:20])
    return out


def polish_moves(rec) -> int:
    """The meters the polish in Algorithm 1's loop moved, summed over the passes (the per-pass record's `polish`)."""
    return sum(int(p.get("polish") or 0) for p in rec["passes"])


def solve_sequence(rec, stage):
    """The stage's solves as (step, pass, kind, size, status): equal on both sides when they took the same path."""
    return [(e["step"], e["pass"], e["kind"], e["size"], e["status"]) for e in rec["log"][stage]]


def compare5(mine, theirs):
    """The verdict of one (feeder, setting) by DESIGN.md 9.3: "exact" when every captured solve on both sides is
    proved, neither side's solver log is truncated (log_full, 8.3) and the canonical trees, H (within 1e-9), the polish
    moves, stop, passes and certificate fields are equal (any difference: FAIL); otherwise "equal" (nothing differs),
    "explained" (each difference has a stopped solve in its stage on either side, or a truncated log leaves the
    solver claims inconclusive; a certificate difference of different trees is explained with the trees) or FAIL. The
    solver-free fields (data, the Settings refit received, price, load gate) and H of equal trees must be equal in
    every case. `evidence` keeps both sides' trees, H, moves, per-pass records and stop."""
    M = mine["M"]
    status = {"opt": solver_status(mine, M), "study": solver_status(theirs, M)}
    full = {"opt": bool(mine["log_full"]), "study": bool(theirs["log_full"])}
    truncated = [side for side, f in full.items() if f]
    proved = not truncated and all(s[st]["stopped"] == 0 and s[st]["node_stopped"] == 0 for s in status.values()
                                   for st in STAGES)
    unlogged = lambda fields, st: dict(fields=fields, stage=st, because=f"the solver log of {truncated} reached "
                                       f"solvelog.MAX (truncated): its solver claims are inconclusive")
    fixed = [k for k in ("data", "settings", "price", "load") if mine[k] != theirs[k]]
    same_tree = sorted(map(tuple, mine["tree"])) == sorted(map(tuple, theirs["tree"]))
    dH = abs(mine["H"]-theirs["H"])
    search = [k for k in ("moves", "stop", "passes") if mine[k] != theirs[k]]
    search = (["tree"] if not same_tree else [])+(["H"] if dH > H_TOL else [])+search
    cert = [k for k in ("outcome", "summary") if mine[k] != theirs[k]]
    fail, explained = [], []
    if fixed:
        fail.append(f"solver-free fields differ: {fixed}")
    if same_tree and dH > H_TOL:
        fail.append(f"the same tree has H {mine['H']!r} vs {theirs['H']!r} (no solver explains it)")
    stopped_in = lambda st: [dict(side=side, **status[side][st]["first_stopped"][0]) for side in status
                             if status[side][st]["first_stopped"]] or [dict(side=side, node_miqp_stopped=True)
                                                                         for side in status
                                                                         if status[side][st]["node_stopped"]]
    if search:
        if proved:
            fail.append(f"every solve proved, but {search} differ")
        elif stopped_in("search"):
            explained.append(dict(fields=search, stage="search", first_stopped=stopped_in("search")))
        elif truncated:
            explained.append(unlogged(search, "search"))
        else:
            fail.append(f"{search} differ with no stopped solve in the search on either side")
    if cert:
        if proved:
            fail.append(f"every solve proved, but the certificate's {cert} differ")
        elif not same_tree:
            explained.append(dict(fields=cert, stage="certificate", because="the trees differ (search, above)"))
        elif stopped_in("certificate"):
            explained.append(dict(fields=cert, stage="certificate", first_stopped=stopped_in("certificate")))
        elif truncated:
            explained.append(unlogged(cert, "certificate"))
        else:
            fail.append(f"the certificate's {cert} differ on the same tree with no stopped certificate solve")
    verdict = "FAIL" if fail else "exact" if proved else "explained" if explained else "equal"
    return dict(verdict=verdict, all_proved=proved, H_opt=mine["H"], H_study=theirs["H"], dH=dH, same_tree=same_tree,
                lines=len(mine["tree"]), lines_study=len(theirs["tree"]), differ=dict(fixed=fixed, search=search,
                                                                                         certificate=cert),
                fail=fail, explained=explained, solver=status,
                same_solves={st: solve_sequence(mine, st) == solve_sequence(theirs, st) for st in STAGES},
                certificate=dict(opt=mine["summary"], study=theirs["summary"]),
                passes=dict(opt=len(mine["passes"]), study=len(theirs["passes"])), stop=mine["stop"],
                price=mine["price"], log_full=full,
                evidence={side: {k: rec[k] for k in ("tree", "H", "moves", "passes", "stop")}
                          for side, rec in (("opt", mine), ("study", theirs))})


def check5(feeders=("F12",), only=None):
    """Algorithm 1 + the certificate against the oracle for the 9 settings of check5_forms on each feeder: per
    (feeder, setting) the opt side (opt_side) and the study side (oracle.refit under PTID_PENALTY = the penalty) each in
    its own subprocess, one after the other; compare5's verdict. Pass when every verdict is exact or equal;
    inconclusive (exit 2) when some are explained by stopped solves; FAIL otherwise."""
    from checks import oracle
    from opt import options
    forms = [x for x in check5_forms() if only is None or x[0] in only]
    if only is not None and len(forms) != len(only):
        raise AssertionError(f"unknown settings {sorted(set(only)-{x[0] for x in forms})}")
    rows, wall = [], 0.
    with source.source(STUDY_REV) as tree:
        for feeder in feeders:
            for name, o, arm, changes in forms:
                t0 = time.perf_counter()
                mine = opt_child(feeder, options.key(o))
                t1 = time.perf_counter()
                theirs = oracle.study(tree, "refit", feeder, arm, changes, kind=o.penalty, eta_hours=None)
                t2 = time.perf_counter()
                v = compare5(mine, theirs)
                v.update(feeder=feeder, setting=name, options=options.key(o), arm=arm, changes=changes,
                         wall=dict(opt=round(t1-t0, 1), study=round(t2-t1, 1)),
                         inner=dict(opt={k: round(x, 1) for k, x in mine["seconds"].items()},
                                    study={k: round(x, 1) for k, x in theirs["seconds"].items()}))
                wall += t2-t0
                rows.append(v)
                s = v["solver"]
                print(f"  check 5 {feeder} {name:22s} {v['verdict']:9s} H opt {v['H_opt']:.6f} study "
                      f"{v['H_study']:.6f} (dH {v['dH']:.1e}), lines {v['lines']}/{v['lines_study']}, solves "
                      f"proved/stopped opt {s['opt']['search']['proved']}/{s['opt']['search']['stopped']}+"
                      f"{s['opt']['certificate']['proved']}/{s['opt']['certificate']['stopped']} study "
                      f"{s['study']['search']['proved']}/{s['study']['search']['stopped']}+"
                      f"{s['study']['certificate']['proved']}/{s['study']['certificate']['stopped']}; polish moves "
                      f"{len(mine['moves'])}/{len(theirs['moves'])}, in-loop polish moves "
                      f"{polish_moves(mine)}/{polish_moves(theirs)}; wall opt {t1-t0:.1f} s, study {t2-t1:.1f} s",
                      flush=True)
    count = {k: sum(r["verdict"] == k for r in rows) for k in ("exact", "equal", "explained", "FAIL")}
    moved = {side: sum(bool(r["evidence"][side]["moves"]) for r in rows) for side in ("opt", "study")}
    looped = {side: sum(polish_moves(r["evidence"][side]) > 0 for r in rows) for side in ("opt", "study")}
    details = dict(feeders=list(feeders), settings=[x[0] for x in forms], wall_seconds=round(wall, 1), counts=count,
                   rows_with_moves=moved, rows_with_loop_polish=looped, rows=rows)
    msg = (f"{len(rows)} (feeder, setting) pairs on {', '.join(feeders)}: {count['exact']} exact, {count['equal']} "
           f"equal with stopped solves, {count['explained']} explained by stopped solves or a truncated log, "
           f"{count['FAIL']} FAIL; refit's polish after the loop moved a meter in {moved['opt']} rows (opt) and "
           f"{moved['study']} (study), the polish in the loop in {looped['opt']} and {looped['study']}; {wall:.0f} s "
           f"wall in all (both sides)")
    if count["FAIL"]:
        bad = [f"{r['feeder']} {r['setting']}: {'; '.join(r['fail'])}" for r in rows if r["verdict"] == "FAIL"]
        raise CheckFailed(msg+"; "+" | ".join(bad[:4]), details)
    return dict(message=msg, details=details, status="inconclusive" if count["explained"] else "pass")


CHECKS = {0: check0, 1: check1, 2: check2, 3: check3, 4: check4, 5: check5}
QUICK = (0, 1, 2, 3, 4)


class CheckFailed(AssertionError):
    """A failed check that still has details to write (check 5's per-setting verdicts)."""

    def __init__(self, message, details):
        super().__init__(message)
        self.details = details


def run(numbers, kwargs=None):
    """Run the checks; each writes results/checks/<n>.json. A check returns its message, or a dict with message,
    details and status ("pass", or "inconclusive": differences explained by stopped solves only, 9.3); it raises
    AssertionError (CheckFailed with details) on a failure."""
    out_dir = HERE/"results"/"checks"
    out_dir.mkdir(parents=True, exist_ok=True)
    codes = []
    for n in numbers:
        t0 = time.perf_counter()
        details = None
        try:
            got = CHECKS[n](**(kwargs or {}).get(n, {}))
            if isinstance(got, dict):
                msg, details, status = got["message"], got.get("details"), got.get("status", "pass")
            else:
                msg, status = got, "skip" if got.startswith("skipped") else "pass"
        except AssertionError as e:
            msg, status, details = str(e), "fail", getattr(e, "details", None)
        except (Exception, SystemExit):                  # an error is a failure, with its traceback (the engine
                                                         # stops with SystemExit, as make_topo.py does)
            msg, status = traceback.format_exc().strip().splitlines()[-1], "fail"
            traceback.print_exc()
        secs = time.perf_counter()-t0
        rec = dict(check=n, status=status, message=msg, seconds=round(secs, 1), study_rev=STUDY_REV)
        if details is not None:
            rec["details"] = details
        (out_dir/f"{n}.json").write_bytes(json.dumps(rec, indent=1, default=str).encode("utf-8")+b"\n")
        print(f"[{status}] check {n} ({secs:.1f} s): {msg}", flush=True)
        codes.append(status)
    passed, skipped, unsure, failed = (codes.count(x) for x in ("pass", "skip", "inconclusive", "fail"))
    print(f"{passed} passed, {skipped} skipped, {unsure} inconclusive, {failed} failed")
    return 1 if failed else 2 if skipped or unsure else 0


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("numbers", nargs="*", type=int, help="the checks to run (default: --quick)")
    ap.add_argument("--quick", action="store_true", help=f"checks {', '.join(map(str, QUICK))}")
    ap.add_argument("--feeders", default="F12", help=f"check 5's feeders, of {', '.join(FEEDERS5)} (default F12)")
    ap.add_argument("--settings", default=None, help="check 5's settings (default all 9: OPT, node_price=wide, ...)")
    ap.add_argument("--opt-side", default=None, help=argparse.SUPPRESS)     # check 5's opt subprocess
    a = ap.parse_args(argv)
    if a.opt_side is not None:
        print(json.dumps(opt_side(*json.loads(a.opt_side)), default=str), flush=True)
        return 0
    numbers = a.numbers or list(QUICK)
    unknown = [n for n in numbers if n not in CHECKS]
    if unknown:
        ap.error(f"no check {unknown} (written so far: {sorted(CHECKS)})")
    feeders = tuple(a.feeders.split(","))
    if set(feeders)-set(FEEDERS5):
        ap.error(f"--feeders: of {', '.join(FEEDERS5)}")
    only = None if a.settings is None else tuple(a.settings.split(","))
    return run(numbers, {5: dict(feeders=feeders, only=only)})


if __name__ == "__main__":
    sys.exit(main())
