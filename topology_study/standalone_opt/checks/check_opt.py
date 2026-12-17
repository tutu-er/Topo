"""The equivalence checks of DESIGN.md section 9.2.

    python checks/check_opt.py --quick       # checks 0-4
    python checks/check_opt.py --pc          # checks 0-7 (5 on F12 and FL, part a and b)
    python checks/check_opt.py --server --rows DIR --study-rows DIR [--expect N]     # check 8 (and the gates)
    python checks/check_opt.py --gates DIR [--expect N]                              # the gates alone
    python checks/check_opt.py 0 2           # the named checks only
    python checks/check_opt.py 5 [--feeders F12[,FL,F28]] [--settings OPT,D,...] [--part a|b|ab]
    python checks/check_opt.py 6 [--cases "D3 dual,D3 val0"] [--feeder SMOKE|FL]     # 7 [--cases val0,dual]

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
   both sides is proved and neither solver log is truncated (canonical tree, |dH| <= 1e-9, moves, stop, passes, pass
   logs with the node price each scan paid, certificate fields; the Settings refit received, the price and the data
   are solver-free), else 9.3's attribution to stopped solves. Each row keeps both sides' trees, moves and per-pass
   records; the details say per feeder which outputs the node-price switch changed (OPT against node_price wide and
   none: tree, H, pass logs) and how many narrow-node scan entries OPT priced. Part (b) (--part b): the same opt
   side against main_cases.one (the path of the registered d8 / d6 rows) for OPT, D + none, D and VAL0 on F12 and FL:
   the meter-grouping tree, H, found, certified, stop, load and price.
6. The probing day: SMOKE (or FL, --feeder) as 2 + 1 (p2, eta 48 h) for climb D3 / D1 / D0 with the dual end, the
   single and val0 ends, reselect conditional and the node price "wide" with the dual end: opt.day.run_day against
   the study's probe_day and D's end (dual, single; on the opt's day data) or probing_day with ST = VAL0 (val0), from
   the opt's start tree; hourly entries (less the log-only keys and durations), targets, day fields, climbs (val0: the
   hours' and the end climb's together), the end's trees, H, path and runs, the certificate; stage by stage (hours,
   end, end certificate) with 9.3's attribution, proved and stopped counts per stage and side (a stage captured on
   one side only is never exact); the forms set side by side (which outputs each switch changed on the feeder).
7. The rung k = 2: SMOKE (or FL) as 1 + 2 (p2, eta 24 h at every stage). val0 (VAL0's Settings, p2, D3) against
   split_rung(f, 2) with ST = VAL0: the start and each day; dual (OPT): day 1 against the oracle as check 6, day 2 by
   self-consistency (its start tree is day 1's kept tree, its T_L^0 its own lead_tree, eta identical at every stage).
8. (server) The opt rows against the registered study rows (9.4): x + 0 tree, found, certified, stop, load, price;
   5 + 0 start outcome (exact where proved); the gates on the x + k rows (checks/gates.py); every registered row or
   registered file not compared is listed and keeps the check inconclusive. 9: the gates alone (--gates DIR).
"""
from __future__ import annotations

import argparse
import ast
import difflib
import json
import math
import re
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
PASS_LOG_KEYS = ("polish_gain", "log")             # and refine's polish gain and identify.pass_log (W's scan log)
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
    the Settings object algorithm1 passed to core.refit, not options.settings(o) recomputed here. `passes` holds each
    pass's PASS_KEYS, polish gain and pass log (identify.pass_log: H at each stage, the scans' node entries with the
    node price they paid), as plain JSON."""
    from checks import feeders
    from opt import alg1, certify, core, options, records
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
                stop=fit.stop, passes=records.plain([{k: p.get(k) for k in (*PASS_KEYS, *PASS_LOG_KEYS)}
                                                     for p in fit.passes]),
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
    return opt_call("5", feeder, key)


def opt_call(what, *args):
    """OPT_SIDES[what](*args) in a subprocess of this script (oracle.child_env(standalone_opt/, study=False)); its JSON
    answer (the last line of its output)."""
    from checks import oracle
    r = subprocess.run([sys.executable, "-B", str(Path(__file__).resolve()), "--opt-side", json.dumps([what, *args])],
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


def one_sided(counts: dict) -> bool:
    """A stage whose capture is empty on one side and not on the other ({opt: n, study: n} solves captured): its
    solves cannot all be shown proved on both sides, so the stage is never "exact" (DESIGN.md 9.3)."""
    return (counts["opt"] == 0) != (counts["study"] == 0)


def pass_parts(rec):
    """The per-pass records as compared: PASS_KEYS ("passes") and the polish gain with identify.pass_log ("pass logs",
    which hold the node price each scan's node entries paid)."""
    return ([{k: p.get(k) for k in PASS_KEYS} for p in rec["passes"]],
            [{k: p.get(k) for k in PASS_LOG_KEYS} for p in rec["passes"]])


def narrow_scans(passes, K=9) -> dict:
    """The node price's evidence in Algorithm 1's pass logs: the generation scans' node entries (nodes of 3 or more
    children whose best union lowers crit before the price, search.best_addition's node_gains) at narrow nodes (3 to K
    children: where "general" charges w(c) and "wide" and "none" charge nothing), how many paid a price (price_h > 0)
    and how many the price kept out (priced_out); the accepted lines and how many paid a node price."""
    scans = [s for p in passes for s in ((p.get("log") or {}).get("scans") or [])]
    nodes = [e for s in scans for e in s.get("nodes") or [] if not e.get("wide") and e.get("children", 0) <= K]
    accepted = [s for s in scans if s.get("best") is not None]
    return dict(scans=len(scans), narrow=len(nodes), narrow_priced=sum((e.get("price_h") or 0) > 0 for e in nodes),
                narrow_kept_out=sum(bool(e.get("priced_out")) for e in nodes), accepted=len(accepted),
                accepted_priced=sum((s.get("price_h") or 0) > 0 for s in accepted))


def node_price_effect(rows) -> dict:
    """Per feeder, from the opt side of check 5 (a) (each matched by the study in its own row): whether the node-price
    switch changed any output: OPT (general, W2) against node_price=wide (W1) and node_price=none (W0) in the tree, H
    (beyond 1e-9) and the pass logs (the node prices the scans paid), and each run's narrow-node scan entries
    (narrow_scans). An empty difference list means the switch left every output of that feeder unchanged."""
    out = {}
    for feeder in sorted({r["feeder"] for r in rows}):
        ev = {r["setting"]: r["evidence"]["opt"] for r in rows if r["feeder"] == feeder}
        if "OPT" not in ev:
            continue
        g = ev["OPT"]
        rec = dict(scans={s: narrow_scans(ev[s]["passes"]) for s in ("OPT", "node_price=wide", "node_price=none")
                          if s in ev})
        for other in ("node_price=wide", "node_price=none"):
            if other in ev:
                b = ev[other]
                rec["general vs "+other.split("=")[1]] = [
                    k for k, same in (("tree", sorted(map(tuple, g["tree"])) == sorted(map(tuple, b["tree"]))),
                                      ("H", abs(g["H"]-b["H"]) <= H_TOL),
                                      ("pass logs", pass_parts(g)[1] == pass_parts(b)[1])) if not same]
        out[feeder] = rec
    return out


def compare5(mine, theirs):
    """The verdict of one (feeder, setting) by DESIGN.md 9.3: "exact" when every captured solve on both sides is
    proved, neither side's solver log is truncated (log_full, 8.3), no stage's capture is empty on one side only, and
    the canonical trees, H (within 1e-9), the polish moves, stop, passes, pass logs and certificate fields are equal
    (any difference: FAIL); otherwise "equal" (nothing differs), "explained" (each difference has a stopped solve in its
    stage on either side, or a truncated log leaves the solver claims inconclusive; a certificate difference of
    different trees is explained with the trees) or FAIL. The solver-free fields (data, the Settings refit received,
    price, load gate) and H of equal trees must be equal in every case. `evidence` keeps both sides' trees, H, moves,
    per-pass records (with the pass logs) and stop."""
    M = mine["M"]
    status = {"opt": solver_status(mine, M), "study": solver_status(theirs, M)}
    full = {"opt": bool(mine["log_full"]), "study": bool(theirs["log_full"])}
    truncated = [side for side, f in full.items() if f]
    captured = {st: {side: s[st]["log"]+s[st]["node_miqps"] for side, s in status.items()} for st in STAGES}
    lopsided = [f"{st}: opt captured {c['opt']} solves, study {c['study']}" for st, c in captured.items()
                if one_sided(c)]
    proved = not truncated and not lopsided and all(s[st]["stopped"] == 0 and s[st]["node_stopped"] == 0
                                                    for s in status.values() for st in STAGES)
    unlogged = lambda fields, st: dict(fields=fields, stage=st, because=f"the solver log of {truncated} reached "
                                       f"solvelog.MAX (truncated): its solver claims are inconclusive")
    fixed = [k for k in ("data", "settings", "price", "load") if mine[k] != theirs[k]]
    same_tree = sorted(map(tuple, mine["tree"])) == sorted(map(tuple, theirs["tree"]))
    dH = abs(mine["H"]-theirs["H"])
    search = [k for k in ("moves", "stop") if mine[k] != theirs[k]]
    search += [k for k, a, b in zip(("passes", "pass logs"), pass_parts(mine), pass_parts(theirs)) if a != b]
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
                price=mine["price"], log_full=full, captured=captured, capture=lopsided,
                node_price=dict(opt=narrow_scans(mine["passes"]), study=narrow_scans(theirs["passes"])),
                evidence={side: {k: rec[k] for k in ("tree", "H", "moves", "passes", "stop")}
                          for side, rec in (("opt", mine), ("study", theirs))})


def check5(feeders=("F12",), only=None, parts="a"):
    """Check 5. Part (a): Algorithm 1 + the certificate against the oracle for the 9 settings of check5_forms on each
    feeder: per (feeder, setting) the opt side (opt_side) and the study side (oracle.refit under PTID_PENALTY = the
    penalty) each in its own subprocess, one after the other; compare5's verdict. Part (b) (check5b): the same opt side
    against main_cases.one, the path of the d8 / d6 rows, on F12 and FL. Pass when every verdict is exact or equal;
    inconclusive (exit 2) when some are explained by stopped solves; FAIL otherwise."""
    if parts == "b":
        return check5b(feeders, only)
    got = check5a(feeders, only)
    if "b" not in parts:
        return got
    b = check5b(feeders, only)
    status = "fail" if "fail" in (got.get("status"), b.get("status")) else \
        "inconclusive" if "inconclusive" in (got.get("status"), b.get("status")) else "pass"
    return dict(message=got["message"]+" | (b) "+b["message"], details=dict(a=got["details"], b=b["details"]),
                status=status)


def check5a(feeders=("F12",), only=None):
    """Check 5 (a) (see check5)."""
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
    effect = node_price_effect(rows)
    one = [f"{r['feeder']} {r['setting']}: {x}" for r in rows for x in r["capture"]]
    details = dict(feeders=list(feeders), settings=[x[0] for x in forms], wall_seconds=round(wall, 1), counts=count,
                   rows_with_moves=moved, rows_with_loop_polish=looped, node_price=effect, one_sided_captures=one,
                   rows=rows)
    msg = (f"{len(rows)} (feeder, setting) pairs on {', '.join(feeders)}: {count['exact']} exact, {count['equal']} "
           f"equal (a stopped solve or a one-sided capture, nothing differs), {count['explained']} explained by "
           f"stopped solves or a truncated log, {count['FAIL']} FAIL; refit's polish after the loop moved a meter in "
           f"{moved['opt']} rows (opt) and {moved['study']} (study), the polish in the loop in {looped['opt']} and "
           f"{looped['study']}; node price: {node_price_text(effect)}; {wall:.0f} s wall in all (both sides)")
    if one:
        msg += f"; one-sided captures: {one[:4]}"
    if count["FAIL"]:
        bad = [f"{r['feeder']} {r['setting']}: {'; '.join(r['fail'])}" for r in rows if r["verdict"] == "FAIL"]
        raise CheckFailed(msg+"; "+" | ".join(bad[:4]), details)
    return dict(message=msg, details=details, status="inconclusive" if count["explained"] or one else "pass")


def node_price_text(effect) -> str:
    """node_price_effect in one line: per feeder, what general (W2) changed against wide (W1) and none (W0), and
    OPT's narrow-node scan entries (priced / kept out by the price)."""
    if not effect:
        return "not compared (OPT with node_price wide or none not run)"
    parts = []
    for feeder, rec in effect.items():
        s = rec["scans"]["OPT"]
        vs = "; ".join(f"{k}: {'differ in ' + ', '.join(v) if v else 'same tree, H and pass logs'}"
                       for k, v in rec.items() if k.startswith("general vs"))
        parts.append(f"{feeder} {vs or 'no flip run'} (OPT's narrow-node scan entries {s['narrow']}, priced "
                     f"{s['narrow_priced']}, kept out {s['narrow_kept_out']})")
    return " | ".join(parts)


# ----------------------------------------------------------------------------------------------------------------------
# check 5 (b): the opt's start against main_cases.one (the path of the registered d8 / d6 rows)
# ----------------------------------------------------------------------------------------------------------------------

FEEDERS5B = ("F12", "FL")


def check5b_forms():
    """[(name, Options, the study's arm)]: OPT (W2 under p2), D + none (W0, orig), D (W1, orig) and VAL0 (DESIGN.md 9.2
    check 5 (b))."""
    from dataclasses import replace
    from opt.options import PRESETS
    return [("OPT", PRESETS["OPT"], "W2"), ("D node_price=none", replace(PRESETS["D"], node_price="none"), "W0"),
            ("D", PRESETS["D"], "W1"), ("VAL0", PRESETS["VAL0"], "VAL0")]


def log_status(log, solves, M):
    """Solver log entries and node MIQPs: proved and stopped counts, the stopped entries with their gaps in H and m."""
    stopped = [dict(kind=e["kind"], step=e["step"], pass_=e["pass"], size=e["size"], status=e["status"],
                    gap_H=e.get("gap"), gap_m=None if e.get("gap") is None else round(e["gap"]/M, 4))
               for e in log if e["status"] != 2]
    stopped += [dict(kind="node_miqp", children=s[0], status=s[2], rel_gap=s[3]) for s in solves if s[2] != 2]
    return dict(proved=sum(e["status"] == 2 for e in log)+sum(s[2] == 2 for s in solves), stopped=len(stopped),
                first_stopped=stopped[:1], stopped_entries=stopped[:20])


def compare5b(mine, theirs, n):
    """The opt's start (algorithm1 + certificate) against main_cases.one's arm: the meter-grouping tree (labels.grouping
    convention, main_cases.py:1184), H (one()'s lines after its end steps on its model), found and certified, the load
    gate, the stop, the price (kind, eta, beta, N; eta_hours None at x + 0). Verdicts as compare5."""
    from opt import cases
    M = mine["M"]
    st = {"opt": log_status(mine["log"]["search"]+mine["log"]["certificate"],
                            mine["solves"]["search"]+mine["solves"]["certificate"], M),
          "study": log_status(theirs["solve_log"], theirs["node_solves"], M)}
    full = {"opt": bool(mine["log_full"]), "study": False}
    proved = all(s["stopped"] == 0 for s in st.values()) and not any(full.values())
    groupings = sorted(map(list, cases.meters_only([tuple(C) for C in mine["tree"]], n)))
    theirs_tree = sorted(map(list, theirs["tree"]))
    p = theirs["penalty"]
    fixed = [k for k, a, b in (("load", mine["load"], theirs["load_modelled"]),
                               ("price", [mine["price"][x] for x in ("kind", "eta", "beta", "N")],
                                [p[x] for x in ("kind", "eta", "beta", "N")]),
                               ("eta_hours", mine["price"]["eta_hours"], p.get("eta_hours"))) if a != b]
    same_tree = groupings == theirs_tree
    dH = None if theirs["H"] is None else abs(mine["H"]-theirs["H"])
    diff = (["tree"] if not same_tree else [])+(["H"] if dH is not None and dH > H_TOL else [])
    diff += [k for k, a, b in (("found", mine["outcome"]["found"], theirs["found"]),
                               ("certified", mine["outcome"]["certified"], theirs["certified"]),
                               ("stop", mine["stop"], theirs["stop"])) if a != b]
    fail, explained = [], []
    if fixed:
        fail.append(f"solver-free fields differ: {fixed}")
    if same_tree and dH is not None and dH > H_TOL and sorted(map(tuple, mine["tree"])) == \
            sorted(map(tuple, theirs["lines"] or [])):
        fail.append(f"the same lines have H {mine['H']!r} vs {theirs['H']!r}")
    if diff:
        first = [dict(side=s, **st[s]["first_stopped"][0]) for s in st if st[s]["first_stopped"]]
        if proved:
            fail.append(f"every solve proved, but {diff} differ")
        elif first:
            explained.append(dict(fields=diff, first_stopped=first))
        else:
            fail.append(f"{diff} differ with no stopped solve on either side")
    verdict = "FAIL" if fail else "exact" if proved else "explained" if explained else "equal"
    return dict(verdict=verdict, all_proved=proved, H_opt=mine["H"], H_study=theirs["H"], dH=dH, same_tree=same_tree,
                differ=dict(fixed=fixed, fields=diff), fail=fail, explained=explained, solver=st,
                evidence=dict(opt=dict(tree=groupings, lines=mine["tree"], H=mine["H"]),
                              study=dict(tree=theirs_tree, lines=theirs["lines"], H=theirs["H"],
                                         finish_calls=theirs["finish_calls"])))


def check5b(feeders=FEEDERS5B, only=None):
    """Check 5 (b) on F12 and FL (DESIGN.md 9.2): for OPT, D + none, D and VAL0 the opt side (opt_side: algorithm1 +
    certificate) against the oracle's main_cases.one(f, "mid", 60., arms=(arm,)) under the options' penalty (eta from
    all hours), each in its own subprocess."""
    from checks import feeders as fd, oracle
    from opt import core, options
    forms = [x for x in check5b_forms() if only is None or x[0] in only]
    feeders = [x for x in feeders if x in FEEDERS5B]
    rows, wall = [], 0.
    with source.source(STUDY_REV) as tree:
        for feeder in feeders:
            n = fd.build(feeder, core).n
            for name, o, arm in forms:
                t0 = time.perf_counter()
                mine = opt_child(feeder, options.key(o))
                t1 = time.perf_counter()
                theirs = oracle.study(tree, "main_one", feeder, arm, kind=o.penalty, eta_hours=None)
                t2 = time.perf_counter()
                v = compare5b(mine, theirs, n)
                v.update(feeder=feeder, setting=name, arm=arm, options=options.key(o),
                         wall=dict(opt=round(t1-t0, 1), study=round(t2-t1, 1)))
                wall += t2-t0
                rows.append(v)
                s = v["solver"]
                print(f"  check 5b {feeder} {name:20s} {v['verdict']:9s} H opt {v['H_opt']:.6f} study "
                      f"{v['H_study'] if v['H_study'] is None else round(v['H_study'], 6)} (dH {v['dH']}), tree "
                      f"{'same' if v['same_tree'] else 'DIFFERENT'}; solves proved/stopped opt "
                      f"{s['opt']['proved']}/{s['opt']['stopped']} study {s['study']['proved']}/{s['study']['stopped']};"
                      f" wall opt {t1-t0:.1f} s, study {t2-t1:.1f} s", flush=True)
    count = {k: sum(r["verdict"] == k for r in rows) for k in ("exact", "equal", "explained", "FAIL")}
    msg = (f"{len(rows)} (feeder, setting) pairs against main_cases.one on {', '.join(feeders)}: {count['exact']} exact,"
           f" {count['equal']} equal, {count['explained']} explained, {count['FAIL']} FAIL; {wall:.0f} s wall")
    details = dict(feeders=feeders, settings=[x[0] for x in forms], counts=count, rows=rows, wall_seconds=round(wall, 1))
    if count["FAIL"]:
        raise CheckFailed(msg, details)
    return dict(message=msg, details=details, status="inconclusive" if count["explained"] else "pass")


# ----------------------------------------------------------------------------------------------------------------------
# checks 6 and 7: the probing day and the rung on SMOKE
# ----------------------------------------------------------------------------------------------------------------------

FEEDER6, X6 = "SMOKE", 2
HOURLY_DROP = ("toward", "closed", "phi_off")          # log-only hourly keys of the study (6.4, 9.3)
TARGET_KEYS = ("questions", "lines", "devices", "attached", "attached_status", "estimate", "asks", "led", "lead",
               "lead_tree", "end")
DAY_KEYS = ("cost", "settled", "hours", "homes", "kwh", "kwh_delivered", "fuse_cut", "rivals")
OUTCOME_KEYS = ("tree", "found", "certified", "node_certified", "meter_gap", "extra_big", "wrong", "wrong_node",
                "missing_laterals", "split", "f1", "load")
ORDER_TOL = 1e-9                                        # kW (DESIGN.md 9.3: orders by dict equality to 1e-9)
PROVED_ORDERS = ("optimal", "empty")


def check6_forms():
    """[(name, Options, the study's arm, its changes)]: climb D3, D1, D0 with the dual end; the single and val0 ends at
    D3; reselect conditional with the dual end (DESIGN.md 9.2 check 6); the dual end with the node price "wide" (W1, D's
    loop rule), so the end loop's node price is compared under both rules. All OPT otherwise (p2, eta 48 h)."""
    from dataclasses import replace
    from opt.options import PRESETS
    O = PRESETS["OPT"]
    return [("D3 dual", O, "W2", {}), ("D1 dual", replace(O, climb="D1"), "W2", {}),
            ("D0 dual", replace(O, climb="D0"), "W2", {}), ("D3 single", replace(O, day_end="single"), "W2", {}),
            ("D3 val0", replace(O, day_end="val0"), "W2", {}),
            ("D3 dual conditional", replace(O, reselect="conditional"), "W2", {"reselect_every": False}),
            ("D3 dual wide", replace(O, node_price="wide"), "W1", {})]


FEEDERS67 = ("SMOKE", "FL")                             # checks 6 and 7: 72 h feeders (2 + 1, 1 + 2)


def end_loop_scans(row) -> dict:
    """The narrow-node scan entries (narrow_scans) of a dual or single end's loops (runs N and L) and of the start, from
    an opt day row and its start record; for val0 the end refit's passes."""
    e = row["end"]
    if e["rule"] == "val0":
        return dict(end=narrow_scans(e.get("passes") or []))
    runs = [r for r in (e["runs"]["N"], e["runs"]["L"]) if r]
    return dict(end=narrow_scans([p for r in runs for p in r.get("passes") or []]))


def forms_effect(rows, a, b) -> list | None:
    """Whether two check-6 forms (by name) gave different outputs on the opt side (each matched by the study in its
    own row): the start tree, the day's orders and leaders (hourly), the kept tree, its H, the path, and the end loops'
    pass logs; None when either form was not run."""
    ev = {r["case"]: r for r in rows}
    if a not in ev or b not in ev:
        return None
    x, y = ev[a]["opt_record"], ev[b]["opt_record"]
    return [k for k, u, v in (("start tree", x["start_tree"], y["start_tree"]), ("hourly", x["hourly"], y["hourly"]),
                              ("climbs", x["climbs"], y["climbs"]), ("kept tree", x["tree"], y["tree"]),
                              ("H", x["H"], y["H"]), ("path", x["path"], y["path"]),
                              ("end pass logs", x["end_logs"], y["end_logs"])) if u != v]


def opt_record6(mine) -> dict:
    """The opt side's outputs a check-6 form is read by when forms are set side by side (forms_effect)."""
    d = mine["day"]
    e = d["end"]
    runs = [] if e["rule"] == "val0" else [r for r in (e["runs"]["N"], e["runs"]["L"]) if r]
    return dict(start_tree=_trees(mine["start"]["tree"]), hourly=norm_hourly(d["hourly"]),
                climbs=d["targets"].get("climbs"), tree=_trees(d["tree"]), H=e.get("H"), path=e.get("path"),
                end_logs=[p.get("log") for r in runs for p in r.get("passes") or []] if runs else
                [p.get("log") for p in e.get("passes") or []])


def no_seconds(x):
    """x without any key that holds a duration (a key with "seconds" in it): timings are not results."""
    if isinstance(x, dict):
        return {k: no_seconds(v) for k, v in x.items() if "seconds" not in str(k)}
    if isinstance(x, list):
        return [no_seconds(v) for v in x]
    return x


def no_log(trace):
    """A refit trace without its solver log and durations (the solves are compared as the stage's solver status)."""
    return no_seconds({k: v for k, v in (trace or {}).items() if k != "solve_log"})


def pass_keys(passes):
    """The per-pass records as both sides keep them: PASS_KEYS, the polish gain and identify.pass_log."""
    return [{k: p.get(k) for k in (*PASS_KEYS, "polish_gain", "log")} for p in passes or []]


def norm_hourly(entries):
    """The hourly entries as compared: the log-only keys dropped, durations dropped."""
    return [no_seconds({k: v for k, v in e.items() if k not in HOURLY_DROP}) for e in entries]


def first_hour_diff(a, b):
    """The first hour whose normalised entries differ (orders within ORDER_TOL kW), or None."""
    for i in range(max(len(a), len(b))):
        if i >= len(a) or i >= len(b):
            return i
        x, y = dict(a[i]), dict(b[i])
        ox, oy = x.pop("order", None) or {}, y.pop("order", None) or {}
        if x != y or set(ox) != set(oy) or any(abs(float(ox[k])-float(oy[k])) > ORDER_TOL for k in ox):
            return i
    return None


def hours_stopped(log, solves, hourly, M):
    """Stopped solves of a day's hours: solver log entries and node MIQPs not proved, and order MIQPs not "optimal"."""
    st = log_status(log, solves, M)
    orders = [dict(kind="order_miqp", hour=e["hour"], status=e["solver"].get("status"), J=e["solver"].get("J"),
                   bound=e["solver"].get("bound")) for e in hourly
              if isinstance(e.get("solver"), dict) and e["solver"].get("status") not in PROVED_ORDERS]
    return st["stopped_entries"]+orders


def order_counts(hourly):
    from collections import Counter
    return dict(Counter(e["solver"].get("status") for e in hourly if isinstance(e.get("solver"), dict)))


def capture_counts(log, solves, M, hourly=None) -> dict:
    """One side's capture of one stage: solver log entries and node MIQPs proved and stopped (all of them, not the
    first 20), `captured` = entries + node MIQPs (0: an empty capture); with `hourly`, the order MIQPs proved
    ("optimal", "empty") and not."""
    s = log_status(log, solves, M)
    out = dict(proved=s["proved"], stopped=s["stopped"], captured=len(log)+len(solves))
    if hourly is not None:
        st = [e["solver"].get("status") for e in hourly if isinstance(e.get("solver"), dict)]
        out.update(orders_proved=sum(x in PROVED_ORDERS for x in st), orders_stopped=sum(x not in PROVED_ORDERS
                                                                                         for x in st))
    return out


def climbs_val0(hours, end):
    """The study's probing_day climbs record of an opt val0 day (9.3): the hours' climbs and the end climb's together."""
    return dict(n=hours["n"]+end["n"], max_passes=max(hours["max_passes"], end["max_passes"]),
                limit_hit=hours["limit_hit"]+end["limit_hit"], passes=hours["passes"]+end["passes"])


def split_end(cap, counts):
    """An opt end capture split into its search part and its certificate part (the certificate is the end's last step;
    counts: the end record's certificate_solver)."""
    nl, ns = counts["log"], counts["solves"]
    log, solves = cap["log"], cap["solves"]
    return (dict(log=log[:len(log)-nl], solves=solves[:len(solves)-ns]),
            dict(log=log[len(log)-nl:], solves=solves[len(solves)-ns:]))


def judge(stages, fixed, extra_fail, log_full):
    """9.3's reading of ordered stages [{name, diff, stopped: {opt, study}, upstream, captured: {opt, study}}]: FAIL
    for a solver-free difference or `extra_fail`; with every solve proved, no truncated log and no stage captured on
    one side only (`captured`: the solves each side's capture of that stage holds; one empty and the other not means
    the stage's solves cannot be shown proved on both sides), any difference is a FAIL; otherwise a stage's difference
    is explained by an upstream difference (`upstream`), by the first stopped solve of that stage on either side, or by
    a truncated log, else FAIL. Verdict exact / equal / explained / FAIL; `capture` lists the one-sided stages."""
    lopsided = [f"{s['name']}: opt captured {s['captured']['opt']} solves, study {s['captured']['study']}"
                for s in stages if s.get("captured") and one_sided(s["captured"])]
    proved = not lopsided and not any(log_full.values()) and \
        all(not s["stopped"]["opt"] and not s["stopped"]["study"] for s in stages)
    fail = ([f"solver-free fields differ: {fixed}"] if fixed else [])+list(extra_fail)
    explained = []
    for s in stages:
        if not s["diff"]:
            continue
        first = [dict(side=side, **e[0]) for side, e in s["stopped"].items() if e]
        if proved:
            fail.append(f"every solve proved, but {s['name']}: {s['diff']} differ")
        elif s.get("upstream"):
            explained.append(dict(stage=s["name"], fields=s["diff"], because=s["upstream"]))
        elif first:
            explained.append(dict(stage=s["name"], fields=s["diff"], first_stopped=first))
        elif any(log_full.values()):
            explained.append(dict(stage=s["name"], fields=s["diff"], because="a solver log reached solvelog.MAX"))
        else:
            fail.append(f"{s['name']}: {s['diff']} differ with no stopped solve in that stage on either side")
    verdict = "FAIL" if fail else "exact" if proved else "explained" if explained else "equal"
    return dict(verdict=verdict, all_proved=proved, fail=fail, explained=explained, capture=lopsided)


def _trees(x):
    return None if x is None else sorted(tuple(int(i) for i in C) for C in x)


def _close(a, b):
    return (a is None and b is None) or (a is not None and b is not None and abs(a-b) <= H_TOL)


def compare_day(row, theirs, mine_data, M, day_end, log_full=False):
    """One opt day row against the oracle's day (day6's answer): the hours (hourly entries, targets, day fields, the day
    data, the climbs), then the end (dual / single: D's end on the opt's own day data; val0: probing_day's end on the
    study's own day data). Returns the judged record with the evidence: H on both sides and the solver status."""
    val0 = day_end == "val0"
    fixed, extra_fail = [], []
    if row["switches"]["penalty"] != theirs["penalty"]:
        fixed.append("switches.penalty (eta of the passive hours)")
    if [row["switches"]["start_climb"], row["switches"]["switch_climb"]] != theirs["climbs"]:
        fixed.append("climbs")
    th = theirs["hours"]
    if val0:
        td = theirs["day"]
        hourly_t, targets_t, dayf_t, data_t = td["hourly"], td["targets"], {k: td[k] for k in DAY_KEYS}, th["data"]
    else:
        hourly_t, targets_t, dayf_t, data_t = th["hourly"], th["targets"], th["day"], th["data"]
    hours_diff = []
    i = first_hour_diff(norm_hourly(row["hourly"]), norm_hourly(hourly_t))
    if i is not None:
        hours_diff.append(f"hourly (first at hour {i})")
    hours_diff += [f"targets.{k}" for k in TARGET_KEYS if row["targets"].get(k) != targets_t.get(k)]
    if val0:
        if climbs_val0(row["targets"]["climbs"], row["end"]["climb"]) != targets_t.get("climbs"):
            hours_diff.append("targets.climbs (hours + the end climb, 9.3)")
    elif row["targets"]["climbs"] != targets_t.get("climbs"):
        hours_diff.append("targets.climbs")
    hours_diff += [f"day.{k}" for k in DAY_KEYS if row[k] != dayf_t[k]]
    if mine_data != data_t:
        hours_diff.append("the day data (digest)")
    hcap = row["solver"]["hours"]
    stop_h = {"opt": hours_stopped(hcap["log"], hcap["solves"], row["hourly"], M),
              "study": hours_stopped(th["log"], th["solves"], hourly_t, M)}
    me, te = row["end"], theirs["end"]
    s_opt, c_opt = split_end(row["solver"]["end"], me["certificate_solver"])
    stop_e = {"opt": log_status(s_opt["log"], s_opt["solves"], M)["stopped_entries"],
              "study": log_status(te["search"]["log"], te["search"]["solves"], M)["stopped_entries"]}
    stop_c = {"opt": log_status(c_opt["log"], c_opt["solves"], M)["stopped_entries"],
              "study": log_status(te["certificate"]["log"], te["certificate"]["solves"], M)["stopped_entries"]}
    counts = dict(hours=dict(opt=capture_counts(hcap["log"], hcap["solves"], M, row["hourly"]),
                             study=capture_counts(th["log"], th["solves"], M, hourly_t)),
                  end=dict(opt=capture_counts(s_opt["log"], s_opt["solves"], M),
                           study=capture_counts(te["search"]["log"], te["search"]["solves"], M)),
                  certificate=dict(opt=capture_counts(c_opt["log"], c_opt["solves"], M),
                                   study=capture_counts(te["certificate"]["log"], te["certificate"]["solves"], M)))
    captured = {k: {side: c["captured"] for side, c in v.items()} for k, v in counts.items()}
    if me["price"] != te["price"]:
        fixed.append("the end Model's price")
    end_diff, cert_diff = [], []
    if val0:
        if me["st"] != theirs["st"]:
            fixed.append("the end's Settings (VAL0)")
        mine_tree, their_tree = _trees(row["tree"]), _trees(td["tree"])
        H_opt, H_study = me["H"], te["H"]
        for k, a, b in (("tree", mine_tree, their_tree), ("kept", row["kept"], td["kept"]),
                        ("undecided", row["undecided"], td.get("undecided", [])),
                        ("moves", row["moves"], td["moves"]), ("climbed", me["climbed"], td["targets"].get("climbed")),
                        ("stop", me["stop"], te["stop"]), ("passes", pass_keys(me["passes"]), pass_keys(te["passes"])),
                        ("trace", no_log(me["trace"]), no_log(td.get("end_trace", me["trace"])))):
            if a != b:
                end_diff.append(k)
        if not _close(H_opt, H_study):
            end_diff.append("H")
        outcome_t, summary_t = td, te["summary"]
    else:
        if te["data"] != mine_data:
            fixed.append("the end's data (the oracle did not read the opt's day data)")
        if me["first"]["settings"] != te["first_settings"]:
            fixed.append("first_tree's Settings")
        if me["runs"]["N"]["settings"] != te["loop_settings"]:
            fixed.append("the loop's Settings")
        if me["load"] != te["load"]:
            fixed.append("the end's load gate")
        mine_tree, their_tree = _trees(row["tree"]), _trees(te["tree"])
        H_opt, H_study = me["H"], te["H"]
        for k in ("path", "kept", "identical", "shared"):
            if me[k] != te[k]:
                end_diff.append(k)
        for k in ("N0", "L0", "N", "L"):
            if _trees(me["trees"][k]) != _trees(te["trees"][k]):
                end_diff.append(f"trees.{k}")
        for k in ("H", "H_N", "H_L"):
            if not _close(me[k], te[k]):
                end_diff.append(k)
        for k in ("identical", "L0_outside_pool", "L0_lines", "N0_lines"):
            if me["start"][k] != te["start"][k]:
                end_diff.append(f"start.{k}")
        for k in ("H_N0", "H_L0"):
            if not _close(me["start"][k], te["start"][k]):
                if _trees(me["trees"]["N0" if k == "H_N0" else "L0"]) == _trees(te["trees"]["N0" if k == "H_N0"
                                                                                       else "L0"]):
                    extra_fail.append(f"the same tree has {k} {me['start'][k]!r} vs {te['start'][k]!r}")
                end_diff.append(f"start.{k}")
        for k in ("status", "pool"):
            if me["first"][k] != te["first"][k]:
                end_diff.append(f"first.{k}")
        for p in ("N", "L"):
            a, b = me["runs"][p], te["runs"][p]
            if (a is None) != (b is None):
                end_diff.append(f"runs.{p}")
            elif a is not None:
                end_diff += [f"runs.{p}.{k}" for k in ("passes", "stop", "redundant", "removed")
                             if no_seconds(a.get(k)) != no_seconds(b.get(k))]
        outcome_t, summary_t = te["outcome"], te["summary"]
    if mine_tree == their_tree and not _close(H_opt, H_study):
        extra_fail.append(f"the same kept tree has H {H_opt!r} vs {H_study!r}")
    cert_diff = [k for k in OUTCOME_KEYS if row.get(k, "absent") != outcome_t.get(k, "absent")]
    if me["certificate"] != summary_t:
        cert_diff.append("summary (full check)")
    stages = [dict(name="hours", diff=hours_diff, stopped=stop_h, captured=captured["hours"]),
              dict(name="end", diff=end_diff, stopped=stop_e, captured=captured["end"],
                   upstream="the day data differ (the hours, above)" if val0 and hours_diff else None),
              dict(name="end certificate", diff=cert_diff, stopped=stop_c, captured=captured["certificate"],
                   upstream="the kept trees differ (the end, above)" if mine_tree != their_tree else None)]
    j = judge(stages, fixed, extra_fail, {"opt": bool(log_full), "study": bool(theirs.get("log_full"))})
    j.update(H_opt=H_opt, H_study=H_study, dH=None if H_opt is None or H_study is None else abs(H_opt-H_study),
             same_tree=mine_tree == their_tree, differ=dict(fixed=fixed, hours=hours_diff, end=end_diff,
                                                            certificate=cert_diff),
             solver=dict(counts, orders=dict(opt=order_counts(row["hourly"]), study=order_counts(hourly_t)),
                         first_stopped={st["name"]: {s: v[:1] for s, v in st["stopped"].items()} for st in stages}),
             climbs=dict(opt=dict(hours=row["targets"].get("climbs"), end=me.get("climb")),
                         study=targets_t.get("climbs"), climbed=dict(opt=me.get("climbed"),
                                                                     study=targets_t.get("climbed"))),
             path=None if val0 else dict(opt=me["path"], study=te["path"]),
             evidence=dict(opt=dict(tree=mine_tree, H=H_opt, H_N=me.get("H_N"), H_L=me.get("H_L")),
                           study=dict(tree=their_tree, H=H_study, H_N=te.get("H_N"), H_L=te.get("H_L"))))
    return j


def opt_side6(feeder, key, x, npz):
    """Check 6's opt side (in its own subprocess): core.reset(); the check feeder (its own 24 (x + 1) hours, built once);
    Algorithm 1 on the first 24 x hours under price(o, 24 x); opt.day.run_day for day 1; the day's data to npz for the
    oracle's dual and single ends (9.1)."""
    import numpy as np
    from checks import feeders
    from opt import alg1, core, day, options, records
    o = options.from_key(key)
    core.reset()
    f = feeders.build(feeder, core)
    if f.hours != 24*(x+1):
        raise AssertionError(f"{feeder} has {f.hours} h, not 24 ({x} + 1)")
    sim = core.Simulator(f)
    data = sim.hours(0, 24*x)
    t0 = time.perf_counter()
    with core.Capture("start") as cs:
        fit = alg1.algorithm1(data, o, price=options.price(o, 24*x))
    t1 = time.perf_counter()
    data1, tree, row = day.run_day(f, sim, data, fit.tree, 24*x, 1, o, eta_hours=24*x)
    np.savez(npz, **data1)
    return records.plain(dict(side="opt", data0=feeders.data_digest(data), data=feeders.data_digest(data1),
                              start=dict(tree=fit.tree, H=fit.H, price=records.price_record(fit.model),
                                         solver=records.capture_summary(cs.record(), core.M), passes=fit.passes),
                              day=row, M=core.M, seconds=dict(start=t1-t0, day=time.perf_counter()-t1),
                              log_full=row["solver"]["hours"]["log_full"] or row["solver"]["end"]["log_full"]))


def _pc(c) -> str:
    """One side's capture counts as proved/stopped (solver log entries and node MIQPs together)."""
    return f"{c['proved']}/{c['stopped']}"


def _print_day(tag, name, v, wall):
    s, cl = v["solver"], v["climbs"]
    print(f"  {tag} {name:22s} {v['verdict']:9s} end H opt {v['H_opt']!r} study {v['H_study']!r} (dH {v['dH']}), "
          f"tree {'same' if v['same_tree'] else 'DIFFERENT'}"
          f"{'' if v['path'] is None else ', path ' + v['path']['opt'] + '/' + v['path']['study']}; proved/stopped "
          f"opt|study: hours {_pc(s['hours']['opt'])}|{_pc(s['hours']['study'])}, end {_pc(s['end']['opt'])}|"
          f"{_pc(s['end']['study'])}, cert {_pc(s['certificate']['opt'])}|{_pc(s['certificate']['study'])}; orders opt "
          f"{s['orders']['opt']} study {s['orders']['study']}; climbs opt hours "
          f"{(cl['opt']['hours'] or {}).get('passes')} end {(cl['opt']['end'] or {}).get('passes')} study "
          f"{(cl['study'] or {}).get('passes')}; differ {[k for k, x in v['differ'].items() if x]}"
          f"{'; ONE-SIDED ' + str(v['capture']) if v['capture'] else ''}; wall {wall}", flush=True)


FORM_PAIRS6 = (("D3 dual", "D1 dual"), ("D3 dual", "D0 dual"), ("D1 dual", "D0 dual"), ("D3 dual", "D3 single"),
                ("D3 dual", "D3 val0"), ("D3 dual", "D3 dual conditional"), ("D3 dual", "D3 dual wide"))


def check6(only=None, feeder=FEEDER6):
    """Check 6 (DESIGN.md 9.2): a probing day on a 72 h check feeder (SMOKE, or FL) as 2 + 1 (eta 48 h under p2) for
    each check6_forms entry: the opt side (opt_side6: start, opt.day.run_day) in its own subprocess, then the oracle's
    day6 (one subprocess under PTID_PENALTY=p2, PTID_ETA_HOURS=48) from the opt's start tree: probe_day and D's end on
    the opt's day data (dual, single), or probing_day with ST = VAL0 (val0); compare_day's verdict (9.3). `separation`
    sets the forms side by side (FORM_PAIRS6, forms_effect): which outputs each switch changed on this feeder; an empty
    list means the feeder does not separate the two forms."""
    from checks import oracle
    from opt import options
    if feeder not in FEEDERS67:
        raise AssertionError(f"check 6 runs on {', '.join(FEEDERS67)}, not {feeder}")
    forms = [x for x in check6_forms() if only is None or x[0] in only]
    if only is not None and len(forms) != len(only):
        raise AssertionError(f"unknown cases {sorted(set(only)-{x[0] for x in forms})}")
    tmp = HERE/"results"/"checks"/"tmp"
    tmp.mkdir(parents=True, exist_ok=True)
    rows, wall = [], 0.
    with source.source(STUDY_REV) as tree:
        for name, o, arm, changes in forms:
            npz = tmp/f"6_{feeder}_{name.replace(' ', '_')}.npz"
            t0 = time.perf_counter()
            mine = opt_call("6", feeder, options.key(o), X6, str(npz))
            t1 = time.perf_counter()
            spec = dict(feeder=feeder, first_hour=24*X6, start_tree=mine["start"]["tree"],
                        climbs=list(options.climbs(o)), end=o.day_end, arm=arm, changes=changes, npz=str(npz),
                        lead_tree=mine["day"]["targets"]["lead_tree"])
            theirs = oracle.study(tree, "day6", spec, kind=o.penalty, eta_hours=24*X6)
            t2 = time.perf_counter()
            if mine["data0"] != theirs["data0"]:
                raise AssertionError(f"{name}: the start data differ ({mine['data0']} vs {theirs['data0']})")
            v = compare_day(mine["day"], theirs, mine["data"], mine["M"], o.day_end, mine["log_full"])
            v.update(case=name, feeder=feeder, options=options.key(o), arm=arm, changes=changes,
                     wall=dict(opt=round(t1-t0, 1), study=round(t2-t1, 1)),
                     inner=dict(opt={k: round(x, 1) for k, x in mine["seconds"].items()}),
                     start=dict(H=mine["start"]["H"], lines=len(mine["start"]["tree"]), solver=mine["start"]["solver"],
                                node_price=narrow_scans(mine["start"].get("passes") or [])),
                     node_price=end_loop_scans(mine["day"]), opt_record=opt_record6(mine))
            wall += t2-t0
            rows.append(v)
            _print_day("check 6", name, v, v["wall"])
    sep = {f"{a} vs {b}": forms_effect(rows, a, b) for a, b in FORM_PAIRS6}
    sep = {k: v for k, v in sep.items() if v is not None}
    out = _report(6, rows, wall, f"cases on {feeder} 2 + 1", extra=dict(separation=sep))
    print("  check 6 separation (opt side; outputs that differ between the forms): " +
          "; ".join(f"{k}: {v or 'none'}" for k, v in sep.items()), flush=True)
    out["message"] += "; separation: " + ("; ".join(f"{k}: {v or 'none'}" for k, v in sep.items()) or "not run")
    return out


def _report(n, rows, wall, what, extra=None):
    count = {k: sum(r["verdict"] == k for r in rows) for k in ("exact", "equal", "explained", "FAIL")}
    one = [f"{r.get('case')} {p.get('stage', '')}: {x}".replace("  ", " ") for r in rows
           for p in (r.get("parts") or [r]) for x in p.get("capture") or []]
    msg = (f"{len(rows)} {what}: {count['exact']} exact, {count['equal']} equal (a stopped solve or a one-sided capture,"
           f" nothing differs), {count['explained']} explained by stopped solves, upstream differences or a truncated "
           f"log, {count['FAIL']} FAIL; {wall:.0f} s wall in all (both sides)")
    if one:
        msg += f"; one-sided captures: {one[:4]}"
    details = dict(counts=count, rows=rows, wall_seconds=round(wall, 1), one_sided_captures=one, **(extra or {}))
    if count["FAIL"]:
        bad = [f"{r.get('case')}: {'; '.join(r['fail'])}" for r in rows if r["verdict"] == "FAIL"]
        raise CheckFailed(msg+"; "+" | ".join(bad[:4]), details)
    return dict(message=msg, details=details, status="inconclusive" if count["explained"] or one else "pass")


def check7_forms():
    """[(name, Options, the study's arm)]: val0 = VAL0's Settings at the start and every end (the only form split_rung
    reproduces: it runs ST at both), with p2 and the intraday Climb off; dual = OPT (DESIGN.md 9.2 check 7)."""
    from dataclasses import replace
    from opt.options import PRESETS
    return [("val0", replace(PRESETS["VAL0"], penalty="p2", climb="D3"), "VAL0"), ("dual", PRESETS["OPT"], "W2")]


def opt_side7(feeder, key, x, k, npz):
    """Check 7's opt side: opt.run.run_point on the check feeder at x + k, with opt.day.run_day and opt.day.end_dual
    wrapped (the calls unchanged) to keep, per day, the tree it started from, its data digests and, for the dual end,
    the lead tree and T_L^0 rebuilt on the end's Model; day 1's data to npz (the oracle's dual end)."""
    import numpy as np
    from checks import feeders
    from opt import alg1, cases, core, day, options, records, run
    o = options.from_key(key)
    chain = dict(days=[], ends=[])
    rd, ed = day.run_day, day.end_dual

    def run_day(f, sim, data, tree, first_hour, d, o, *, eta_hours):
        rec = dict(d=d, first_hour=first_hour, eta_hours=eta_hours, tree=alg1.lines(tree),
                   data0=feeders.data_digest(data))
        out = rd(f, sim, data, tree, first_hour, d, o, eta_hours=eta_hours)
        if d == 1 and npz:
            np.savez(npz, **out[0])
        rec.update(data=feeders.data_digest(out[0]), tree_out=out[1])
        chain["days"].append(rec)
        return out

    def end_dual(f, data, lead_tree, o, price, *, dual):
        end = ed(f, data, lead_tree, o, price, dual=dual)
        chain["ends"].append(dict(lead_tree=[list(C) for C in lead_tree], price=list(price),
                                  L0=alg1.lines(core.on_leaves([tuple(int(i) for i in C) for C in lead_tree],
                                                               end.model))))
        return end

    day.run_day, day.end_dual = run_day, end_dual
    try:
        row = run.run_point(cases.parse(feeder), run.Point(x, k), o)
    finally:
        day.run_day, day.end_dual = rd, ed
    return records.plain(dict(side="opt", row=row, chain=chain, M=core.M))


def chain_checks(row, chain, x) -> list:
    """Self-consistency of a k-day opt rung (9.2 check 7, dual): each day starts from the last day's kept tree (the
    start's for day 1); each dual end's T_L^0 is its own day's lead_tree on the end's leaves; every stage's eta is the
    first 24 x hours' (eta_hours 24 x at the start, each day's hour-24 Model, each end; each day's switches.penalty)."""
    bad = []
    prev = row["start"]["tree"]
    for d, (c, drow) in enumerate(zip(chain["days"], row["days"]), 1):
        if _trees(c["tree"]) != _trees(prev):
            bad.append(f"day {d} did not start from the {'start' if d == 1 else f'day {d-1}'}'s tree")
        if c["first_hour"] != 24*(x+d-1):
            bad.append(f"day {d} began at hour {c['first_hour']}")
        prev = drow["end"]["trees"]["L" if drow["end"]["path"] == "L" else "N"] if drow["end"]["rule"] != "val0" \
            else drow["tree"]
    for d, (e, drow) in enumerate(zip(chain["ends"], row["days"]), 1):
        if e["lead_tree"] != drow["targets"]["lead_tree"]:
            bad.append(f"day {d}: the end's lead tree is not the day's targets.lead_tree")
        if _trees(e["L0"]) != _trees(drow["end"]["trees"]["L0"]):
            bad.append(f"day {d}: T_L^0 is not the day's lead tree on the end's leaves")
    etas = [("start", row["start"]["price"])]+[(f"day {d['day']} hours", d["price"]) for d in row["days"]] + \
        [(f"day {d['day']} end", d["end"]["price"]) for d in row["days"]]
    if row["options"]["penalty"] == "p2":
        want = etas[0][1]["eta"]
        bad += [f"{w}: eta {p['eta']!r}, eta_hours {p['eta_hours']} (the start's {want!r}, {24*x})" for w, p in etas
                if p["eta"] != want or p["eta_hours"] != 24*x]
        pens = {json.dumps(d["switches"]["penalty"], sort_keys=True) for d in row["days"]}
        if len(pens) != 1 or json.loads(pens.pop())["eta"] != want:
            bad.append("the days' switches.penalty differ or are not the start's eta")
    return bad


def compare_rung_val0(mine, theirs, x):
    """The opt's val0 rung against split_rung: the start (tree, H, price, stop, passes, moves, outcome), then each day as
    check 6's val0 day (hours, end on the study's own data, the end's outcome; split_rung runs no full check, so the
    summary is not compared), the chain (each day from the last end's tree) and the final tree."""
    row, cap, split = mine["row"], theirs["cap"], theirs["split"]
    M = mine["M"]
    out = []
    st, rf = row["start"], cap["refits"][0]
    fixed = [k for k, a, b in (("price", st["price"], rf["price"]), ("settings", st["settings"], theirs["st"]))
             if a != b]
    sdiff = [k for k, a, b in (("tree", _trees(st["tree"]), _trees(rf["tree"])), ("stop", st["stop"],
                                                                               rf["search"]["stop"]),
                               ("passes", pass_keys(st["passes"]), pass_keys(rf["search"]["passes"])),
                               ("moves", st["moves"], split["start"]["moves"])) if a != b]
    if not _close(st["H"], rf["H"]):
        sdiff.append("H")
    cdiff = [k for k in OUTCOME_KEYS if st["outcome"].get(k, "absent") != split["start"].get(k, "absent")]
    s0 = cap["hours"][0]["s0"] if cap["hours"] else len(theirs["solves_all"])
    pre = cap["hours"][0]["pre"] if cap["hours"] else theirs["log_tail"]
    stop_s = {"opt": log_status(st["solver"]["log"], st["solver"]["solves"], M)["stopped_entries"],
              "study": log_status(pre, theirs["solves_all"][:s0], M)["stopped_entries"]}
    counts = {"opt": capture_counts(st["solver"]["log"], st["solver"]["solves"], M),
              "study": capture_counts(pre, theirs["solves_all"][:s0], M)}
    j = judge([dict(name="start", diff=sdiff+cdiff, stopped=stop_s,
                    captured={s: c["captured"] for s, c in counts.items()})], fixed,
              [f"the same start tree has H {st['H']!r} vs {rf['H']!r}"] if _trees(st["tree"]) == _trees(rf["tree"])
              and not _close(st["H"], rf["H"]) else [], {"opt": st["solver"]["log_full"], "study": theirs["log_full"]})
    j.update(stage="start", H_opt=st["H"], H_study=rf["H"], same_tree=_trees(st["tree"]) == _trees(rf["tree"]),
             differ=dict(fixed=fixed, fields=sdiff+cdiff), solver=dict(start=counts))
    out.append(j)
    upstream = bool(sdiff)
    for d, drow in enumerate(row["days"], 1):
        h, e = cap["hours"][d-1], cap["ends"][d-1]
        td = split["days"][d-1]
        nxt = cap["hours"][d]["s0"] if d < len(cap["hours"]) else len(theirs["solves_all"])
        n_end = len(e["log"])
        cert_log = (cap["hours"][d]["pre"] if d < len(cap["hours"]) else theirs["log_tail"])[n_end:]
        te = dict(price=e["price"], H=e["H"], stop=cap["refits"][d]["search"]["stop"],
                  passes=cap["refits"][d]["search"]["passes"], summary=drow["end"]["certificate"],
                  search=dict(log=e["log"], solves=e["solves"]),
                  certificate=dict(log=cert_log, solves=theirs["solves_all"][e["s_after"]:nxt]))
        their_day = dict(penalty=theirs["penalty"], climbs=theirs["climbs"], st=theirs["st"],
                         hours=dict(log=h["log"], solves=h["solves"], data=h["data"]), day=td, end=te,
                         log_full=theirs["log_full"])
        mine_data = (mine["chain"]["days"][d-1]["data"] if d-1 < len(mine["chain"]["days"]) else None)
        j = compare_day(drow, their_day, mine_data, M, "val0", drow["solver"]["hours"]["log_full"])
        if _trees(h["tree"]) != _trees(mine["chain"]["days"][d-1]["tree"]):
            j.setdefault("start_tree_differs", True)
            if not upstream:
                j["fail"].append(f"day {d} started from another tree with no difference before it")
                j["verdict"] = "FAIL"
            elif j["verdict"] in ("exact", "equal"):
                j["verdict"] = "explained"
                j["explained"].append(dict(stage=f"day {d}", because="it started from another tree (above)"))
        j.update(stage=f"day {d}")
        out.append(j)
        upstream = upstream or bool(j["differ"]["hours"] or j["differ"]["end"])
    final_same = _trees(row["final"]["tree"]) == _trees(split["days"][-1]["tree"]) if split["days"] else None
    return out, final_same


def check7(only=None, feeder=FEEDER6):
    """Check 7 (DESIGN.md 9.2): the rung k = 2 on a 72 h check feeder (SMOKE, or FL) as 1 + 2 (eta 24 h under p2 at
    every stage). val0: the opt's run_point against the oracle's split_rung(f, 2) with ST = VAL0 (each day a
    probing_day): the start and each day (9.3's climbs mapping). dual: run_point with OPT; day 1 against the oracle (as
    check 6, from the opt's start tree, D's end on the opt's day-1 data); day 2 by self-consistency (chain_checks: its
    start tree is day 1's kept tree, its T_L^0 is its own lead_tree, eta identical at every stage). Each row keeps
    every day's climbs (the hours' and the end's) and each part's proved and stopped counts per stage and side."""
    from checks import oracle
    from opt import options
    if feeder not in FEEDERS67:
        raise AssertionError(f"check 7 runs on {', '.join(FEEDERS67)}, not {feeder}")
    X, K = 1, 2
    forms = [x for x in check7_forms() if only is None or x[0] in only]
    tmp = HERE/"results"/"checks"/"tmp"
    tmp.mkdir(parents=True, exist_ok=True)
    rows, wall = [], 0.
    with source.source(STUDY_REV) as tree:
        for name, o, arm in forms:
            npz = tmp/f"7_{feeder}_{name}.npz"
            t0 = time.perf_counter()
            mine = opt_call("7", feeder, options.key(o), X, K, str(npz))
            t1 = time.perf_counter()
            row = mine["row"]
            bad_chain = chain_checks(row, mine["chain"], X)
            if name == "val0":
                theirs = oracle.study(tree, "rung7", dict(feeder=feeder, k=K, arm=arm,
                                                          climbs=list(options.climbs(o))),
                                      kind=o.penalty, eta_hours=24*X)
                t2 = time.perf_counter()
                if mine["chain"]["days"][0]["data0"] != theirs["data0"]:
                    raise AssertionError(f"{name}: the start data differ")
                parts, final_same = compare_rung_val0(mine, theirs, X)
            else:
                spec = dict(feeder=feeder, first_hour=24*X, start_tree=row["start"]["tree"],
                            climbs=list(options.climbs(o)), end="dual", arm=arm, changes={}, npz=str(npz),
                            lead_tree=row["days"][0]["targets"]["lead_tree"])
                theirs = oracle.study(tree, "day6", spec, kind=o.penalty, eta_hours=24*X)
                t2 = time.perf_counter()
                if mine["chain"]["days"][0]["data0"] != theirs["data0"]:
                    raise AssertionError(f"{name}: the start data differ")
                j = compare_day(row["days"][0], theirs, mine["chain"]["days"][0]["data"], mine["M"], "dual",
                                row["days"][0]["solver"]["hours"]["log_full"])
                j.update(stage="day 1")
                parts, final_same = [j], None
            verdicts = [p["verdict"] for p in parts]
            fail = [f"{p['stage']}: {x}" for p in parts for x in p["fail"]]+[f"chain: {x}" for x in bad_chain]
            v = dict(case=name, feeder=feeder, options=options.key(o), arm=arm, parts=parts, chain=bad_chain,
                     final_same=final_same,
                     verdict="FAIL" if fail else "explained" if "explained" in verdicts else
                     "equal" if "equal" in verdicts else "exact", fail=fail,
                     wall=dict(opt=round(t1-t0, 1), study=round(t2-t1, 1)),
                     final=dict(tree=row["final"]["tree"], accuracy=row["final"]["accuracy"]),
                     solver=row["solver"], climbs=[dict(day=d["day"], hours=d["targets"].get("climbs"),
                                                        end=d["end"].get("climb")) for d in row["days"]],
                     paths=[d["end"].get("path") for d in row["days"]])
            wall += t2-t0
            rows.append(v)
            for p in parts:
                print(f"  check 7 {name:5s} {p['stage']:6s} {p['verdict']:9s} H opt {p.get('H_opt')!r} study "
                      f"{p.get('H_study')!r}, tree {'same' if p.get('same_tree') else 'DIFFERENT'}; differ "
                      f"{[k for k, x in p['differ'].items() if x]}; proved/stopped opt|study "
                      f"{_solver_line(p.get('solver') or {})}"
                      f"{'; ONE-SIDED ' + str(p['capture']) if p.get('capture') else ''}", flush=True)
            print(f"  check 7 {name:5s} {v['verdict']}: chain {'ok' if not bad_chain else bad_chain}, final tree "
                  f"{'same' if final_same else 'not compared' if final_same is None else 'DIFFERENT'}; climbs "
                  f"{[(c['day'], (c['hours'] or {}).get('passes'), (c['end'] or {}).get('passes')) for c in v['climbs']]}"
                  f"; paths {v['paths']}; wall {v['wall']}", flush=True)
    return _report(7, rows, wall, f"rungs on {feeder} 1 + 2")


def _solver_line(s) -> str:
    """A part's per-stage capture counts (capture_counts) as "stage proved/stopped|proved/stopped" (opt|study)."""
    return ", ".join(f"{k} {_pc(v['opt'])}|{_pc(v['study'])}" for k, v in s.items()
                     if isinstance(v, dict) and set(v) == {"opt", "study"} and isinstance(v["opt"], dict)
                     and "proved" in v["opt"])


OPT_SIDES = {"5": opt_side, "6": opt_side6, "7": opt_side7}


# ----------------------------------------------------------------------------------------------------------------------
# check 8: the server rows (DESIGN.md 9.4), and the gates
# ----------------------------------------------------------------------------------------------------------------------

def read_jsonl(path):
    p = Path(path).expanduser()
    if not p.exists():
        return None
    return [json.loads(line) for line in p.read_text(encoding="utf-8").splitlines() if line.strip()]


def check8_x0(row, s, arm):
    """8a + 8b at x + 0 for one opt row against its d8 / d6 study row s (arms.<arm>): the feeder dict and the price
    (solver-free, ==), then the meter-grouping tree, found, certified, stop and the load gate (exact where every solve
    on both sides is proved; else attributed to the first stopped solve, 9.3). `node_price` keeps both sides'
    narrow-node scan entries (narrow_scans of the opt start's passes and the arm's passes): where the general price
    kept a narrow-node line out on a case whose tree matches, the row is output-level evidence of the node price."""
    from opt import cases
    st = row["start"]
    a = s["arms"][arm]
    M = row["constants"]["M"]
    fixed = []
    if json.loads(json.dumps(row["case"]["feeder"])) != json.loads(json.dumps(s["feeder"])):
        fixed.append("feeder")
    p = s["penalty"]
    pr = st["price"]
    if [pr["kind"], pr["eta"], pr["beta"], pr["N"], pr["eta_hours"]] != [p["kind"], p["eta"], p["beta"], p["N"],
                                                                         p.get("eta_hours")]:
        fixed.append("penalty")
    n = row["case"]["n"]
    mine_tree = sorted(map(list, cases.meters_only([tuple(C) for C in st["tree"]], n)))
    diff = [k for k, x, y in (("tree", mine_tree, sorted(map(list, a["tree"]))), ("found", st["outcome"]["found"],
                                                                                 a["found"]),
                              ("certified", st["outcome"]["certified"], a.get("certified")),
                              ("stop", st["stop"], a["stop"]), ("load", st["load"], s["load_modelled"])) if x != y]
    study_log, study_solves = a.get("solve_log", []), a.get("node_solves", [])
    stopped = {"opt": log_status(st["solver"]["log"], st["solver"]["solves"], M)["stopped_entries"],
               "study": log_status(study_log, study_solves, M)["stopped_entries"]}
    counts = {"opt": capture_counts(st["solver"]["log"], st["solver"]["solves"], M),
              "study": capture_counts(study_log, study_solves, M)}
    j = judge([dict(name="start", diff=diff, stopped=stopped, captured={k: c["captured"] for k, c in counts.items()})],
              fixed, [], {"opt": st["solver"]["log_full"], "study": False})
    j.update(differ=dict(fixed=fixed, fields=diff), solver=dict(start=counts),
             node_price=dict(opt=narrow_scans(st.get("passes") or []), study=narrow_scans(a.get("passes") or [])))
    return j


START_ONLY = ("questions",)          # solvelog steps of a starts row that the opt start never runs (9.3: not reproduced)


def check8_start(row, S):
    """5 + 0 for one opt row against its starts row's start (splits['1'].start): the outcome fields, read as DESIGN.md
    4.6 registers 5 + 0 for OPT, OPT-W0 and D ("exact where proved"): judged by 9.3 with the opt start's solver log and
    the starts row's solve_log, both as solvelog entries (every node MIQP is a log entry of kind "node" on both sides;
    the opt's search.SOLVES copies are not added, so the counts compare like with like). The starts row's entries of
    step "questions" (day_replay.start_job's P.ask on a separate Model, which the opt start does not run; 9.3) are left
    out: they cannot explain a start difference. A difference with every solve proved FAILs, one with a stopped solve
    on either side is explained by it. M is the row's constants.M."""
    st = row["start"]
    M = row["constants"]["M"]
    diff = [k for k in OUTCOME_KEYS if st["outcome"].get(k, "absent") != S.get(k, "absent")]
    every = S.get("solve_log") or []
    study_log = [e for e in every if e.get("step") not in START_ONLY]
    stopped = {"opt": log_status(st["solver"]["log"], [], M)["stopped_entries"],
               "study": log_status(study_log, [], M)["stopped_entries"]}
    counts = {"opt": capture_counts(st["solver"]["log"], [], M), "study": capture_counts(study_log, [], M)}
    j = judge([dict(name="start", diff=diff, stopped=stopped, captured={k: c["captured"] for k, c in counts.items()})],
              [], [], {"opt": st["solver"]["log_full"], "study": False})
    j.update(differ=dict(fixed=[], fields=diff), solver=dict(start=counts, study_left_out=len(every)-len(study_log)))
    return j


def check8(rows_dir=None, study_rows=None, expect=None):
    """Check 8 on the server (DESIGN.md 9.4): the opt rows of `rows_dir` against the registered study rows under
    `study_rows` (~/runs/W). Written here: 8a (feeder and price, solver-free) and 8b / 8c / 8e at x + 0 (d8 / d6 rows:
    tree as groupings, found, certified, stop, load), 5 + 0 against the starts' outcome fields (exact where proved,
    as 4.6 registers it), and the x + k rows' gates. Not written yet (step 13): the 5 + 1 hours and D's end, the end
    json, the wrong-certificate logs, 8d's and 8f's rows and every study file outside ~/runs/W. Every registered row
    that got no comparison is listed under `not_compared` with its files, and the registered files a compared row did
    not read (for example the d8 / d6 rows' wrong-certificate log) under `files_not_read`; while either list is not
    empty, the check is inconclusive (exit 2), never a pass: it does not pass on registered rows or files it did not
    read. Rows whose study files are missing are reported, not failed."""
    from checks import gates
    from opt import records
    if not rows_dir or not study_rows:
        return "skipped: check 8 needs --rows DIR (the opt rows) and --study-rows DIR (the study rows, ~/runs/W)"
    rows = records.read_rows(rows_dir)
    out, missing, not_compared, unread = [], [], [], []
    cache = {}
    registered = 0
    for r in rows:
        reg = r["registered"]
        if not reg.get("registered"):
            continue
        registered += 1
        name = r["case"]["feeder"]["name"]
        head = dict(case=r["key"]["case"], point=r["point"], options=r["options"]["key"])
        before, skipped = len(out)+len(missing), []
        for spec in reg["files"]:
            path = spec.split(" ")[0]
            if not path.startswith("~/runs/W/"):
                skipped.append(dict(file=spec, why="outside ~/runs/W (not read by this version)"))
                continue
            local = Path(study_rows)/path[len("~/runs/W/"):]
            if local.suffix != ".jsonl" or r["k"]:
                skipped.append(dict(file=spec, why="an x + k row (5 + 1 hours, end json: step 13)" if r["k"] else
                                    "not a jsonl row file (a log or the end json: step 13)"))
                continue
            if local not in cache:
                cache[local] = read_jsonl(local)
            got = cache[local]
            if got is None:
                missing.append(str(local))
                continue
            s = next((x for x in got if (x["feeder"]["name"] if isinstance(x["feeder"], dict) else x["feeder"]) ==
                      r["case"]["feeder"]["name"]), None)
            if s is None:
                missing.append(f"{local}: {name}")
                continue
            m = re.search(r"arms\.(\w+)", spec)
            arm = m.group(1) if m else None
            if arm is None:                           # a starts row (5 + 0): its split's start outcome
                j = check8_start(r, s["splits"]["1"]["start"])
                j.update(head, file=str(local), arm=None)
                out.append(j)
                continue
            j = check8_x0(r, s, arm)
            j.update(head, file=str(local), arm=arm)
            out.append(j)
        if len(out)+len(missing) == before:
            not_compared.append(dict(head, files=reg["files"], why=[x["why"] for x in skipped]))
        elif skipped:
            unread.append(dict(head, files=skipped))
    k_rows = [r for r in rows if r["k"]]
    gate_ok, gate_lines = (gates.run(rows_dir, expect) if k_rows else (True, ["no x + k rows"]))
    count = {}
    for x in out:
        count[x["verdict"]] = count.get(x["verdict"], 0)+1
    one = [f"{x['case']} {x['point']}: {c}" for x in out for c in x.get("capture") or []]
    kept_out = {side: sum(x["node_price"][side]["narrow_kept_out"] for x in out if x.get("node_price"))
                for side in ("opt", "study")}
    msg = (f"{len(out)} registered comparisons of {registered} registered opt rows ({len(rows)} rows): {count}; "
           f"registered rows not compared {len(not_compared)}; compared rows with files not read {len(unread)}; "
           f"missing study rows {len(missing)}; narrow-node lines the node price kept out (x + 0 starts) opt "
           f"{kept_out['opt']}, study {kept_out['study']}; gates {'passed' if gate_ok else 'FAILED'}")
    if one:
        msg += f"; one-sided captures: {one[:4]}"
    details = dict(rows=out, missing=missing, not_compared=not_compared, files_not_read=unread, gates=gate_lines,
                   counts=count, one_sided_captures=one, node_price_kept_out=kept_out)
    if count.get("FAIL") or not gate_ok:
        raise CheckFailed(msg, details)
    return dict(message=msg, details=details, status="inconclusive" if count.get("explained") or missing or
                not_compared or unread or one else "pass")


def check_gates(rows_dir=None, expect=None):
    """The participants and switch gates on the rows of a directory (checks/gates.py)."""
    from checks import gates
    ok, lines = gates.run(rows_dir, expect)
    for line in lines:
        print("  "+line)
    if not ok:
        raise CheckFailed("; ".join(lines[-3:]), dict(lines=lines))
    return dict(message="; ".join(x for x in lines if "PASSED" in x or "passed" in x), details=dict(lines=lines))


CHECKS = {0: check0, 1: check1, 2: check2, 3: check3, 4: check4, 5: check5, 6: check6, 7: check7, 8: check8,
          9: check_gates}
QUICK = (0, 1, 2, 3, 4)
PC = (0, 1, 2, 3, 4, 5, 6, 7)
SERVER = (8,)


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
    ap.add_argument("--pc", action="store_true", help=f"checks {', '.join(map(str, PC))} (5 on F12 and FL, parts a, b)")
    ap.add_argument("--server", action="store_true", help="check 8 (needs --rows and --study-rows)")
    ap.add_argument("--gates", default=None, help="the participants and switch gates on the rows of this directory")
    ap.add_argument("--rows", default=None, help="check 8: the opt rows' directory")
    ap.add_argument("--study-rows", default=None, help="check 8: the study rows' directory (~/runs/W)")
    ap.add_argument("--expect", type=int, default=None, help="the gates: the number of x + k rows expected")
    ap.add_argument("--feeders", default=None, help=f"check 5's feeders, of {', '.join(FEEDERS5)} (default F12; "
                                                    "--pc: F12,FL)")
    ap.add_argument("--settings", default=None, help="check 5's settings (default all 9: OPT, node_price=wide, ...)")
    ap.add_argument("--part", default=None, choices=("a", "b", "ab"), help="check 5's parts (default a; --pc: ab)")
    ap.add_argument("--cases", default=None, help="checks 6 and 7: the cases to run (comma-separated names)")
    ap.add_argument("--feeder", default=FEEDER6, choices=FEEDERS67, help="checks 6 and 7: the 72 h check feeder")
    ap.add_argument("--opt-side", default=None, help=argparse.SUPPRESS)     # the checks' opt subprocesses
    a = ap.parse_args(argv)
    if a.opt_side is not None:
        what, *args = json.loads(a.opt_side)
        print(json.dumps(OPT_SIDES[what](*args), default=str), flush=True)
        return 0
    if a.gates is not None:
        return run([9], {9: dict(rows_dir=a.gates, expect=a.expect)})
    numbers = list(a.numbers)
    if a.quick:
        numbers += QUICK
    if a.pc:
        numbers += PC
    if a.server:
        numbers += SERVER
    numbers = sorted(set(numbers)) or list(QUICK)
    unknown = [n for n in numbers if n not in CHECKS]
    if unknown:
        ap.error(f"no check {unknown} (checks: {sorted(CHECKS)})")
    feeders = tuple((a.feeders or ("F12,FL" if a.pc else "F12")).split(","))
    if set(feeders)-set(FEEDERS5):
        ap.error(f"--feeders: of {', '.join(FEEDERS5)}")
    only = None if a.settings is None else tuple(a.settings.split(","))
    cases = None if a.cases is None else tuple(x.strip() for x in a.cases.split(","))
    return run(numbers, {5: dict(feeders=feeders, only=only, parts=a.part or ("ab" if a.pc else "a")),
                         6: dict(only=cases, feeder=a.feeder), 7: dict(only=cases, feeder=a.feeder),
                         8: dict(rows_dir=a.rows, study_rows=a.study_rows, expect=a.expect)})


if __name__ == "__main__":
    sys.exit(main())
