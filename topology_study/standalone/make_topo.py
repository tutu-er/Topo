"""Make topo/: the study's code that Algorithms 1 and 2 run, copied from ptid/, fixed to PROP (the proposed method)
and trimmed to what it uses.

    python make_topo.py          # from the standalone directory, with the repository's ptid/ next to it

1. Copy: each module of FILES from ../ptid, imports renamed ptid -> topo, line ends LF, and three data paths pointed at
   this directory's data/ and results/ (FIXES).
2. Fold (2026-12-03, the user: simplify the standalone and sweep out what it does not use; 2026-12-19: PROP's alone):
   the standalone runs one method, PROP: Algorithm 1 with PROP's settings (alg1.PROPOSED, the study's arm WGT) and the
   probing day as the study runs PROP's day. Their values (SWITCHES; SETTINGS for the branches on Algorithm 1's
   settings `st.<name>`; PARAMS for the parameters that every call on PROP's path passes with one value, each call
   checked) are folded into the copied text: a branch they decide keeps only the side they take, a test they decide in
   part keeps the rest, a switch's or parameter's name is replaced by its value, and the statements after a return or
   raise that a fold left in the same block (they never run) are dropped. The study's other options, its other arms'
   branches and its log-only switches are thus left out (step 3 drops what only they used). Text the fold keeps is the
   study's, comments included; a comment on a decided `if` line or in a dropped branch goes with it.
3. Trim: keep the top-level definitions (functions, classes, assignments) that the drivers (DRIVERS) reach, directly
   or through other kept definitions. Every name a kept definition mentions is kept, in any branch that is left, so a
   path the tests do not run still finds its names. Imports left unused are dropped, and so are the modules'
   command-line mains.
check_equivalence.py checks the result: each kept definition equals the study's folded one, every name resolves, the
settings are the study's, and Algorithms 1 and 2 give the study's results.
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
method/mast.py method/model.py method/probe.py method/search.py method/sets.py method/solvelog.py
runs/__init__.py runs/households.py runs/main_cases.py runs/node_confirm.py runs/node_ladder.py runs/node_pipeline.py
runs/node_probe.py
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
        '/"pvgis_oviedo_2019"   # standalone/data (setup_data.py)\n'), (
        # E15's real EDP feeders (33dd485, layouts F...; ptid/runs/feeder_case.py, not copied): the standalone runs the
        # study's main layouts only
        '    if name.startswith("feeder_"):              # a real feeder\'s own customers (topo.runs.feeder_case, E15)\n'
        '        from topo.runs.feeder_case import feeder_profiles\n'
        '        return feeder_profiles(name)\n', '')],
}


# PROP, the proposed method (the user, 2026-12-19; in the study the arm WGT of main_cases.arm_settings). Module
# switches, by the module that defines them: the probing day's options as the study's PROP day runs them
# (main_cases.probe_settings at the registered budget, then day_replay's overrides START_CLIMB=0,SWITCH_CLIMB=0: D3 of
# the P0 decisions, the intraday climb off; preflight.py settings checks every one of them before each study step).
SWITCHES = {
    "runs/probe_cert.py": dict(STAKES=True,                       # STAKES: HG-W, w_R = 2 p_R, p_R = 1 / (1 +
                               STEADY=True, NEW_LINES=True,       # e^(g_R / 2)) (the second freeze, 2026-12-06; the
                               END_CLIMB=True, ADDITIONS=True,    # only weight rule since OF, 2026-12-19, which removed
                               AIM_LOG=False, ATTACH=True,        # the other rules, pi_R, phi_R, the devices, the
                               RANDOM=None,                       # passive rate, its margin, Z_DAY and the KAPPA
                                                                  # switch: kappa_of has one rule, a question is
                                                                  # answered at its target);
                                                                  # ATTACH: Algorithm 1's undecided lines are
                               START_CLIMB=False, SWITCH_CLIMB=False,     # questions of the next day (2026-12-06);
                               FREEZE_QUESTIONS=False),                   # RANDOM: the random baselines, off in the
                                                                          # method; START_CLIMB, SWITCH_CLIMB: D3, the
                                                                          # questions from the leader itself (no climb);
                                                                          # FREEZE_QUESTIONS: FQ, a labelled ablation.
                                                                          # END_CLIMB is read only by the study's day
                                                                          # end, which PROP replaces by DUAL (alg2.py);
                                                                          # its value is the study's (run_switches)
    "runs/node_probe2.py": dict(DECIDED=True, KEEP_BETTER=True, PRUNE_DAYS=True, DEVICES=0, BACKOFF=False,
                                MOVES_FIRST=False, ORDER_RULE="shortlist"),
    "runs/main_cases.py": dict(PRUNE=True, DECIDED=True),
    "method/model.py": dict(P_S=2,               # p_s = 2 on every feeder (the default since 2026-12-04, the user)
                            PENALTY="p2"),       # the P2 line price (2026-12-17): beta = 1/2 ln[N (1 + (N - 1) eta_s)]
    "runs/households.py": dict(WORLD="battery"),  # the battery world v2 (D20, 2026-12-18; OF, 2026-12-19): the A
}                                                 # homes' and the M set's microgrids' own menus (the microgrids'
                                                  # batteries' charge carried), filtered by the operator
# Algorithm 1's settings that PROP fixes, folded where a branch tests st.<name> (every kept `st` is identify.Settings,
# and the drivers run PROP's settings only, alg1.settings()). PROP = WGT = WG with 3600 s per node MIQP and for the
# first tree's MIQP; WG = W2 + select_price "gen"; W2 = VLPE + node_price_from 3; VLPE = VLP + reselect_every; VLP =
# VAL0 + loop_polish, no end polish. So: line generation without a price, the Re-selection in every pass charging
# each newly selected line the node price at its parent's width at generation (c >= 3), the polish inside the loop, and
# no end step (no root swap, no polish after the loop, no prune, no decided step). The prev_* settings belong to the
# study's VAL0 day end (node_probe2.refit with a previous leader), which PROP's day does not run (its day end is DUAL)
SETTINGS = dict(tighten=True, evidence=False, node_refinement=True, wide_node_miqp=True, node_swap=True, labels=False,
                until_stable=True, select_loop=True, loop_prune=False, wide_node_greedy=False, node_warm=True,
                pair_swap=False, select=True, end_steps=True, node_pairs=False, decided_step=False, root_swap=False,
                end_prune=False, prev_root_swap=False, prev_prune=False, prev_margin=False,
                loop_polish=True, end_polish=False,     # the polish in the loop, none after it (VLP)
                reselect_every=True,                    # the Re-selection in every pass (VLPE)
                select_price="gen", node_price_from=3,  # the node price in the Re-selection, at c >= 3 (WG)
                first_votes=3, first_extra=0.)          # the vote pool; no first-solve price
# Parameters that every call on PROP's path passes with one value, folded inside the function (make() checks every
# call in the kept code and the drivers): the wide-node search is the node MIQP, warm-started, one line at a time (not
# the greedy union of the ablation XG, not skipped as in SB / WGB, no pair search of SP); no root swap at the end
# (finish's polish alone, off_root of PROP's root_swap); the day's questions from the leader itself (D3: ask without
# the climb); identify without a shared first solve; refit (PROP's start) without a previous leader (the study's VAL0
# day end refits with one; PROP's day ends with DUAL, alg2.py); the line price of the P2 penalty
PARAMS = {("method/search.py", "best_addition"): dict(wide_node_miqp=True, wide_greedy=False, node_warm=True,
                                                      node_pairs=False),
          ("method/search.py", "node_swap"): dict(wide_node_miqp=True, wide_greedy=False),
          ("runs/node_probe2.py", "finish"): dict(root_swap=False),
          ("runs/probe_cert.py", "ask"): dict(climb_it=False),
          ("method/identify.py", "identify"): dict(paired_first=None),
          ("runs/node_probe2.py", "off_root"): dict(on=False),
          ("runs/node_probe2.py", "refit"): dict(prev=None),
          ("method/model.py", "line_price"): dict(kind="p2")}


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


def folded(rel, report=None):
    """copied(rel) with PROP folded in (step 2), repeated until nothing more folds."""
    s = copied(rel)
    for _ in range(200):
        edits = fold_edits(rel, s)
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
_PURE = ("len", "isinstance")                            # calls a decided test may skip: they change nothing
_LOW = (ast.Lambda, ast.NamedExpr, ast.IfExp)            # an expression put where a lower one stood needs parentheses
_ATOM = (ast.Name, ast.Constant, ast.Attribute, ast.Call, ast.Subscript, ast.List, ast.Dict, ast.Set)   # need none


def grouped(text):
    """text as an operand of and, or, not: in parentheses when it is itself one of them or lower."""
    return f"({text})" if isinstance(ast.parse(f"({text})", mode="eval").body, (ast.BoolOp, *_LOW)) else text


def switch_aliases(rel, tree):
    """{local name: module file} of the imported modules that have folded switches (for module.SWITCH)."""
    return {name: mod for node in ast.walk(tree) if isinstance(node, (ast.Import, ast.ImportFrom))
            for name, (mod, attr) in import_map(node, rel).items() if attr is None and mod in SWITCHES}


def switch_sets(rel, tree):
    """Where a module sets a folded switch: {index of the top-level statement: where and what}. A folded value must
    never change while the code runs, so make() refuses it in a kept statement or a driver (the study's own setters,
    main_cases.probe_settings for one, are dropped with the code that only they serve)."""
    own, aliases, out = SWITCHES.get(rel, {}), switch_aliases(rel, tree), {}
    for k, top in enumerate(tree.body):
        for node in ast.walk(top):
            targets = node.targets if isinstance(node, ast.Assign) else \
                [node.target] if isinstance(node, (ast.AugAssign, ast.AnnAssign)) else []
            for t in targets:
                if isinstance(t, ast.Attribute) and isinstance(t.value, ast.Name) and t.value.id in aliases \
                        and t.attr in SWITCHES[aliases[t.value.id]]:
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


def arg_names(fn):
    return [a.arg for a in [*fn.args.posonlyargs, *fn.args.args, *fn.args.kwonlyargs]]


def param_names(rel, tree):
    """{Name node: value} of the PARAMS parameters read inside their own functions in module `rel`. A folded parameter
    must never be assigned there, nor rebound by an inner function or lambda."""
    out = {}
    for top in tree.body:
        fixed_args = PARAMS.get((rel, getattr(top, "name", None)))
        if not fixed_args or not isinstance(top, (ast.FunctionDef, ast.AsyncFunctionDef)):
            continue
        missing = set(fixed_args)-set(arg_names(top))
        if missing:
            raise SystemExit(f"{rel}: {top.name} has no parameter {sorted(missing)} (PARAMS)")
        for sub in ast.walk(top):
            if sub is not top and isinstance(sub, (ast.FunctionDef, ast.AsyncFunctionDef, ast.Lambda)) \
                    and set(arg_names(sub)) & set(fixed_args):
                raise SystemExit(f"{rel}:{sub.lineno}: an inner function rebinds a folded parameter of {top.name}")
            if isinstance(sub, ast.Name) and sub.id in fixed_args:
                if not isinstance(sub.ctx, ast.Load):
                    raise SystemExit(f"{rel}:{sub.lineno}: {top.name} assigns its folded parameter {sub.id}")
                out[sub] = fixed_args[sub.id]
    return out


def param_calls(where, node, signatures):
    """Every call in `node` of a PARAMS function (by its name) that does not pass each folded parameter with its folded
    value: ['where:line: why', ...]. A value is a constant, a folded setting st.<name> or a folded switch; a
    **off_root(x) splat passes root_swap=False when x is False and nothing when x is True (node_probe2.off_root)."""
    def value(e):
        if isinstance(e, ast.Constant):
            return True, e.value
        if isinstance(e, ast.Attribute) and isinstance(e.value, ast.Name) and e.value.id in ("st", "ST") \
                and e.attr in SETTINGS:
            return True, SETTINGS[e.attr]
        if isinstance(e, ast.Name):
            for sw in SWITCHES.values():
                if e.id in sw:
                    return True, sw[e.id]
        return False, None
    bad = []
    for sub in ast.walk(node):
        if not isinstance(sub, ast.Call):
            continue
        name = sub.func.id if isinstance(sub.func, ast.Name) else sub.func.attr if isinstance(sub.func, ast.Attribute) \
            else None
        for (rel, fn), fixed_args in PARAMS.items():
            if fn != name:
                continue
            positional, defaults = signatures[(rel, fn)]
            passed = {}
            for k, a in enumerate(sub.args):
                if isinstance(a, ast.Starred) or k >= len(positional):
                    bad.append(f"{where}:{sub.lineno}: {fn}(...) with *args (PARAMS cannot check it)")
                    break
                passed[positional[k]] = a
            for kw in sub.keywords:
                if kw.arg is not None:
                    passed[kw.arg] = kw.value
                    continue
                call = kw.value
                is_off_root = isinstance(call, ast.Call) and len(call.args) == 1 and not call.keywords and \
                    (getattr(call.func, "id", None) or getattr(call.func, "attr", None)) == "off_root"
                ok, on = value(call.args[0]) if is_off_root else (False, None)
                if not ok:
                    bad.append(f"{where}:{sub.lineno}: {fn}(...) with a **splat PARAMS cannot check")
                    continue
                if not on:
                    passed["root_swap"] = ast.Constant(False)
            for p, want in fixed_args.items():
                ok, got = value(passed[p]) if p in passed else (True, defaults.get(p, "(no default)"))
                if not ok or got != want or type(got) is not type(want):
                    bad.append(f"{where}:{sub.lineno}: {fn}(...) passes {p}="
                               f"{ast.unparse(passed[p]) if p in passed else repr(got)}, folded as {want!r}")
    return bad


def fold_edits(rel, s):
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

    own = SWITCHES.get(rel, {})
    aliases = switch_aliases(rel, tree)
    params = param_names(rel, tree)

    def fixed(node, test):
        """(True, value) when PROP fixes node's value; st.<name> only inside a branch's test."""
        if isinstance(node, ast.Constant):
            return True, node.value
        if isinstance(node, ast.Name) and node in params:   # a folded parameter inside its function (PARAMS)
            return True, params[node]
        if isinstance(node, ast.Name) and isinstance(node.ctx, ast.Load) and node.id in own:
            return True, own[node.id]
        if isinstance(node, ast.Attribute) and isinstance(node.value, ast.Name) and isinstance(node.ctx, ast.Load):
            if test and (node.value.id == "st" or node.value.id == "ST" and rel == "runs/node_probe2.py") \
                    and node.attr in SETTINGS:      # ST: node_probe2's arm, PROP's settings (alg2.configure sets it)
                return True, SETTINGS[node.attr]
            mod = aliases.get(node.value.id)
            if mod is not None and node.attr in SWITCHES[mod]:
                return True, SWITCHES[mod][node.attr]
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
                if test and ok and bool(v) != is_and:    # nothing before it calls anything but len or isinstance (so
                    if not any(isinstance(x, ast.Call) and not (isinstance(x.func, ast.Name) and x.func.id in _PURE)
                               for u in node.values[:k] for x in ast.walk(u)):     # nothing that acts is skipped)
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
        for field in ("body", "orelse", "finalbody"):    # statements after a return or raise (in the same block) never
            stmts = getattr(node, field, None)           # run: a fold that kept a returning branch leaves them behind
            if not isinstance(stmts, list) or isinstance(node, ast.Module):
                continue
            for k, x in enumerate(stmts[:-1]):
                if isinstance(x, (ast.Return, ast.Raise)):
                    add(starts[x.end_lineno], starts[stmts[-1].end_lineno], "",
                        f"unreachable after the {type(x).__name__.lower()} of line {x.lineno}: {len(stmts)-k-1} "
                        f"statements dropped")
                    break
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
        elif isinstance(node, ast.BoolOp) and not fixed(node, False)[0]:
            is_and = isinstance(node.op, ast.And)           # anywhere: a true operand of an and (a false one of an or)
            keep = [v for v in node.values[:-1]             # that is not the last one: `a and b` is b when a is true,
                    if not (fixed(v, False)[0] and bool(fixed(v, False)[1]) == is_and)]+[node.values[-1]]
            if len(keep) < len(node.values):                # so dropping it keeps the value
                text = " and ".join(map(grouped, map(src, keep))) if is_and else " or ".join(map(grouped, map(src, keep)))
                if len(keep) == 1 and isinstance(keep[0], _LOW):
                    text = f"({text})"
                a, b = span(node)
                inline(a, b, text, f"{src(node)!r} -> {text!r}")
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


def make():
    report = []
    mods = {rel: Module(rel, folded(rel, report)) for rel in FILES}
    study_lines = sum(len(copied(rel).splitlines()) for rel in FILES)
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
    signatures = {}                                     # PARAMS functions: (positional names, {name: default})
    for (rel, fn) in PARAMS:
        top = next(n for n in mods[rel].body if isinstance(n, ast.FunctionDef) and n.name == fn)
        a = top.args
        pos = [x.arg for x in [*a.posonlyargs, *a.args]]
        lit = lambda d: d.value if isinstance(d, ast.Constant) else "(not a constant)"
        defaults = dict(zip(pos[len(pos)-len(a.defaults):], [lit(d) for d in a.defaults]))
        defaults.update({x.arg: lit(d) for x, d in zip(a.kwonlyargs, a.kw_defaults) if d is not None})
        signatures[(rel, fn)] = (pos, defaults)
    bad_calls = []
    for rel, mod in [*mods.items(), *((d, Module(d, (HERE/d).read_text(encoding="utf-8"))) for d in DRIVERS)]:
        sets = switch_sets(rel, mod.tree)
        bad = [sets[k] for k in sorted(sets) if rel not in mods or k in keep[rel]]
        if bad:
            raise SystemExit("\n".join(bad))
        for k, node in enumerate(mod.body):             # every call of a PARAMS function passes the folded values
            if rel not in mods or k in keep[rel]:
                bad_calls += param_calls(rel, node, signatures)
    if bad_calls:
        raise SystemExit("\n".join(bad_calls))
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
        out.write_bytes(body.encode("utf-8"))
        total = (total[0]+len(mod.lines), total[1]+len(body.splitlines()))
    kept = {rel: set().union(*(mods[rel].binds[k] for k in keep[rel])) for rel in FILES}
    shown = [(rel, sorted(names), what) for rel, names, what in report        # folds in what topo/ keeps
             if rel.endswith("__init__.py") or (rel not in dropped and (not names or names & kept[rel]))]
    print(f"topo/: {len(FILES)-len(dropped)} of {len(FILES)} modules, {total[1]} of the study's {study_lines} lines "
          f"kept; {len(shown)} folds in the kept code ({len(report)} in all); not used: {', '.join(dropped) or 'none'}")
    (HERE/"FOLDS.md").write_text(
        "# What make_topo.py folded (generated)\n\nPROP's values folded into the study's text "
        "(make_topo.py step 2), in the definitions topo/ keeps, in the order they were applied. Definitions that only "
        "a dropped branch used are left out of topo/ afterwards.\n\n| module | definition | fold |\n| --- | --- | --- |\n"
        + "".join(f"| {rel} | {', '.join(names) or '(module)'} | `{' '.join(what.split()).replace('|', '/')}` |\n"
                  for rel, names, what in shown),
        encoding="utf-8")


if __name__ == "__main__":
    make()
