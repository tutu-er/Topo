"""Check the PROP sequence diagram against Python source without importing it."""

import ast
from pathlib import PurePosixPath


PROBE = "topo/runs/probe_cert.py"
RUNS = "topo.runs."
# The selected scenario is M with the battery world. These receivers are
# objects, not imported modules. Resolve them explicitly, including self calls.
RECEIVERS = {
    "world": RUNS + "households.Microgrids",
    "sim": RUNS + "node_study.Simulator",
    "self.meters": RUNS + "node_study.Meters",
    "self.B": RUNS + "households.Batteries",
}
# Two different calls share line 477. Fix their identities as well as the
# dynamic dispatch and the aliased menu import, without closing the call list.
REQUIRED = {
    "day": "alg2.day",
    "probe": RUNS + "probe_cert.probe_day",
    "world": RUNS + "households.world",
    "menu": RECEIVERS["world"] + ".menu",
    "filter": RUNS + "probe_order_exact.menu",
    "order": RUNS + "probe_cert.order",
    "weight": RUNS + "probe_cert.question_weights",
    "commit": RECEIVERS["world"] + ".committed",
    "deliver": RECEIVERS["world"] + ".deliver",
    "hours": RECEIVERS["sim"] + ".hours",
    "read": RECEIVERS["self.meters"] + ".read",
    "join": RUNS + "node_study.join",
}
GUARDS = {
    "hour": (426, "loop", "for h in range(24)"),
    "rebuild": (432, "opt", "if asked"),
    "eligible": (453, "alt", "if delta and budget > 1e-6"),
    "buy": (468, "opt", "if u is not None"),
}
PROBE_LINES = {
    "loop": 426,
    "check": 453,
    "weight": 457,
    "skip": 453,
    "purchase": 468,
    "commit": 469,
    "deliver": 471,
    "hours": 477,
    "join": 477,
}


def require(test, reason):
    if not test:
        raise ValueError(reason)


def module(path):
    return path.removesuffix(".py").replace("/", ".")


def imports(path, nodes):
    """Direct imports visible in a module or function, including aliases."""
    names = {}
    for node in nodes:
        if isinstance(node, ast.Import):
            for item in node.names:
                root = item.name.split(".")[0]
                names[item.asname or root] = item.name if item.asname else root
        elif isinstance(node, ast.ImportFrom):
            base = module(path).split(".")[: -node.level] if node.level else []
            if node.module:
                base.append(node.module)
            for item in node.names:
                names[item.asname or item.name] = ".".join([*base, item.name])
    return names


class Source:
    def __init__(self, path, lines):
        self.path = path
        tree = ast.parse("\n".join(lines), filename=path)
        self.defs, self.calls, self.returns, self.controls = {}, {}, set(), {}
        self.index(tree, module(path), {})

    def index(self, node, scope, names):
        if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)):
            scope += "." + node.name
            self.defs[node.lineno] = (scope, node)
        if isinstance(node, (ast.Module, ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)):
            names = {**names, **imports(self.path, node.body)}
            for child in node.body:
                if isinstance(child, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)):
                    names[child.name] = scope + "." + child.name
        if isinstance(node, ast.Call):
            name = ast.unparse(node.func)
            receiver, _, method = name.rpartition(".")
            root, dot, rest = name.partition(".")
            if receiver in RECEIVERS:
                target = RECEIVERS[receiver] + "." + method
            elif receiver == "self":
                target = scope.rsplit(".", 1)[0] + "." + method
            else:
                target = names.get(root, module(self.path) + "." + root) + dot + rest
            self.calls.setdefault(node.lineno, set()).add(target)
        if isinstance(node, ast.Return):
            self.returns.add(node.lineno)
        if isinstance(node, (ast.If, ast.For)):
            self.controls[node.lineno] = node
        for child in ast.iter_child_nodes(node):
            self.index(child, scope, names)


def probe_paths(source):
    """Compare the real loop/if bodies with diagram branches at each step."""
    guards = {}
    for key, (line, _, text) in GUARDS.items():
        node = source.controls.get(line)
        expected = ast.parse(text + ": pass").body[0]
        require(type(node) is type(expected), f"{key}: missing control at {PROBE}:{line}")
        fields = ("test",) if isinstance(node, ast.If) else ("target", "iter")
        for field in fields:
            require(
                ast.dump(getattr(node, field)) == ast.dump(getattr(expected, field)),
                f"{key}: expected {text} at {PROBE}:{line}",
            )
        guards[key] = node

    def path_at(line):
        result = []
        for key, node in guards.items():
            if any(s.lineno <= line <= s.end_lineno for s in node.body):
                result.append((key, 0))
            elif any(s.lineno <= line <= s.end_lineno for s in node.orelse):
                result.append((key, 1))
        return tuple(result)

    require(path_at(468) == (("hour", 0), ("eligible", 0)), "commit guard outside procurement")
    for line in (471, 477):
        require(path_at(line) == (("hour", 0),), f"line {line} must run on both procurement paths")
    return path_at


def verify(src, diagram, bookmarks):
    """Return validation counts or raise ValueError identifying a broken link."""
    try:
        return _verify(src, diagram, bookmarks)
    except (KeyError, TypeError, AttributeError, IndexError, SyntaxError) as exc:
        raise ValueError(f"Invalid source or diagram data: {exc}") from exc


def _verify(src, diagram, bookmarks):
    sources = {p: Source(p, rows) for p, rows in src.items()}
    path_at = probe_paths(sources[PROBE])
    stats = dict(
        files=len(sources), participants=0, messages=0, calls=0, replies=0, blocks=0, bookmarks=0, anchors=0
    )
    parts, calls, blocks, paths = {}, {}, {}, {}
    seen = set()

    def anchor(loc, label, participant=None):
        path, line = loc["filePath"], loc["line"]
        require(
            path in src and type(line) is int and 1 <= line <= len(src[path]),
            f"{label}: invalid location {path}:{line}",
        )
        require(
            src[path][line - 1] == loc["expectedLineText"] and src[path][line - 1].strip(),
            f"{label}: stale or empty anchor at {path}:{line}",
        )
        if participant is not None:
            require(parts[participant] == path, f"{label}: wrong participant for {path}:{line}")
        stats["anchors"] += 1
        return sources[path], line

    for p in diagram["participants"]:
        key = p["key"]
        require(key not in parts, f"{key}: duplicate participant")
        if p["kind"] == "external":
            require("location" not in p, f"{key}: external participant with source location")
            parts[key] = None
        else:
            file, _ = anchor(p["location"], key)
            require(p["name"] == PurePosixPath(file.path).name, f"{key}: incorrect participant file")
            require(p["location"]["line"] in file.defs, f"{key}: expected class or function anchor")
            parts[key] = file.path
    stats["participants"] = len(parts)
    for item in bookmarks["items"]:
        anchor(item, item["title"])
        stats["bookmarks"] += 1
    require(stats["bookmarks"], "missing bookmarks")

    def message(m, path):
        key, sender, target = m["key"], m["from"], m["to"]
        require(sender in parts and target in parts, f"{key}: unknown participant")
        reply = m["style"] == "reply"
        kind = "reply" if reply else m["kind"]
        require(kind in ("entry", "call", "inline", "reply"), f"{key}: unknown message kind")
        if kind == "entry":
            require(
                parts[sender] is None and "callerKey" not in m and "callLocation" not in m,
                f"{key}: invalid entry",
            )
        else:
            parent = m["callerKey"]
            require(parent in calls, f"{key}: unknown or later caller {parent}")
            caller, owner, (parent_name, function) = calls[parent]
            require(sender == owner, f"{key}: sender differs from {parent}'s component")
            file, line = anchor(m["callLocation"], key, sender)
            require(
                function.lineno < line <= function.end_lineno, f"{key}: line {line} outside {parent_name}"
            )
            if key in PROBE_LINES:
                require(parent == "probe" and line == PROBE_LINES[key], f"{key}: wrong probe step")
            if parent == "probe":
                expected = path_at(line)
                # The displayed hour starts with the loop header itself.
                if key == "loop":
                    expected += (("hour", 0),)
                # The false path is implicit in Python, so skip links to the if itself.
                if key == "skip":
                    expected += (("eligible", 1),)
            else:
                expected = paths[parent]
            require(path == expected, f"{key}: expected branch {expected}, got {path}")
            if reply:
                require(target == caller and line in file.returns, f"{key}: invalid return to {caller}")
                stats["replies"] += 1
            if kind == "inline":
                require(target == sender, f"{key}: inline step crosses participants")
        if kind in ("entry", "call"):
            dest, n = anchor(m["defLocation"], key, target)
            require(n in dest.defs, f"{key}: definition does not start at {dest.path}:{n}")
            name, node = dest.defs[n]
            if kind == "call":
                require(name in file.calls.get(line, ()), f"{key}: no call to {name} at {file.path}:{line}")
                stats["calls"] += 1
            calls[key] = sender, target, (name, node)
        else:
            require("defLocation" not in m, f"{key}: unexpected definition")
        paths[key] = path
        stats["messages"] += 1

    def walk(steps, path=()):
        for step in steps:
            key = step["key"]
            require(key not in seen, f"{key}: duplicate step")
            seen.add(key)
            if step["type"] == "message":
                message(step, path)
                continue
            require(step["type"] == "block", f"{key}: expected a block or message")
            branches = step["branches"]
            blocks[key] = step["blockType"]
            if key in GUARDS:
                line, kind, _ = GUARDS[key]
                require(blocks[key] == kind and path == path_at(line), f"{key}: wrong block or nesting")
                require(len(branches) == (2 if kind == "alt" else 1), f"{key}: wrong branch count")
            elif key == "exits":
                exits = [
                    [
                        m["callLocation"]["line"]
                        for m in branch["steps"]
                        if m.get("callerKey") == "solve" and m.get("style") == "reply"
                    ]
                    for branch in branches
                ]
                require(
                    blocks[key] == "alt" and exits == [[232], [316], [323]],
                    "exits: expected empty, no-incumbent and normal solver returns",
                )
            elif key == "quarters":
                loop = sources[parts["h"]].controls.get(460)
                require(
                    blocks[key] == "loop"
                    and isinstance(loop, ast.For)
                    and ast.unparse(loop.iter) == "range(4)"
                    and any(
                        m.get("key") == "control"
                        and m["callerKey"] == "deliver"
                        and loop.lineno < m["callLocation"]["line"] <= loop.end_lineno
                        for m in branches[0]["steps"]
                    ),
                    "quarters: incorrect battery loop",
                )
            for i, branch in enumerate(branches):
                require(branch["steps"], f"{key}: empty branch")
                walk(branch["steps"], path + ((key, i),) if key in GUARDS else path)

    walk(diagram["steps"])
    for key, name in REQUIRED.items():
        require(key in calls and calls[key][2][0] == name, f"{key}: expected {name}")
    require(GUARDS.keys() <= blocks.keys() and "skip" in paths, "missing probe control flow")
    stats["blocks"] = len(blocks)
    return stats
