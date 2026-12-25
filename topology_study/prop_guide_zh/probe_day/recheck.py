"""Suggest bookmark locations in a standalone copy. Never import the copy or write to it."""

import sys

if __name__ == "__main__":
    sys.dont_write_bytecode = True

import argparse
import ast
from collections import Counter, defaultdict
from copy import copy
from pathlib import Path

from build import scenario, sources


PROBE = "topo/runs/probe_cert.py"
HOMES = "topo/runs/households.py"
DEFS = (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)


def fingerprint(node):
    """Match the header of a block and the whole expression of a single statement."""
    if isinstance(node, (*DEFS, ast.If, ast.For)):
        node = copy(node)
        node.body = []
        if hasattr(node, "orelse"):
            node.orelse = []
    return ast.dump(node)


class Index:
    def __init__(self, lines):
        self.lines = lines
        self.definitions = defaultdict(list)
        self.nodes = defaultdict(list)
        self.walk(ast.parse("\n".join(lines)), ())

    def walk(self, node, scope):
        if isinstance(node, DEFS):
            scope += (node.name,)
            self.definitions[scope].append(node)
        if isinstance(node, (ast.stmt, ast.keyword)):
            self.nodes[scope].append(node)
        for child in ast.iter_child_nodes(node):
            self.walk(child, scope)

    def unique(self, scope):
        return all(len(self.definitions.get(scope[:i], ())) == 1 for i in range(1, len(scope) + 1))

    def at(self, line):
        # A call's keyword arguments may start on the same line as its assignment.
        return next((s, n) for s, nodes in self.nodes.items() for n in nodes if n.lineno == line)


def statement(text):
    return fingerprint(ast.parse(text).body[0])


def delivery_signature(index):
    scope = ("Microgrids", "deliver")
    if not index or not index.unique(scope):
        return False
    method = index.definitions[scope][0]
    return fingerprint(method) == statement("def deliver(self, h, u): pass")


def suggest(before, after, anchors):
    """Return one read-only suggestion per anchor. No nearest-line fallback."""
    paths = {a["filePath"] for a in anchors}
    original = {path: Index(before[path]) for path in paths}
    current = {}
    for path in paths & after.keys():
        try:
            current[path] = Index(after[path])
        except (SyntaxError, ValueError):
            continue
    rows = []
    for anchor in anchors:
        path, line = anchor["filePath"], anchor["line"]
        scope, node = original[path].at(line)
        row = dict(
            filePath=path,
            line=line,
            title=anchor["title"],
            scope=".".join(scope),
            suggestedLine=None,
            status="需人工检查",
        )
        rows.append(row)
        index = current.get(path)
        if not index:
            row["reason"] = "文件缺失、不可读或语法错误"
            continue
        if not index.unique(scope):
            row["reason"] = "完整作用域缺失或重名"
            continue
        shape = fingerprint(node)
        matches = [n for n in index.nodes[scope] if type(n) is type(node) and fingerprint(n) == shape]
        if path == PROBE and line == 471:
            # Only this one rewrite is supported. Compare the entire assignment,
            # including receiver, result targets, argument expressions and order.
            if shape != statement("dp, dq, delivery = world.deliver(h, u)") or not delivery_signature(
                current.get(HOMES)
            ):
                row["reason"] = "无法确认 Microgrids.deliver(self, h, u) 的签名"
                continue
            keyword = statement("dp, dq, delivery = world.deliver(h, u=u)")
            matches.extend(
                n for n in index.nodes[scope] if isinstance(n, ast.Assign) and fingerprint(n) == keyword
            )
        if len(matches) != 1:
            row["reason"] = "同一作用域内有多处匹配" if matches else "未找到相同语句"
            continue
        hit = matches[0]
        row["suggestedLine"] = hit.lineno
        if fingerprint(hit) != shape:
            row.update(status="参数等价候选", reason="M 场景下 h、u 的绑定不变，第二个参数改为 u=u，需复核")
        elif index.lines[hit.lineno - 1].strip() == anchor["expectedLineText"].strip():
            row.update(status="文本匹配", reason="同作用域内语句唯一")
        else:
            row.update(status="语法匹配", reason="同作用域内语法树唯一")
    return rows


def recheck(workspace):
    baseline = sources()
    anchors = scenario(baseline)[1]["items"]
    current = {}
    for path in {a["filePath"] for a in anchors}:
        try:
            current[path] = (Path(workspace) / path).read_text(encoding="utf-8-sig").splitlines()
        except (OSError, UnicodeError):
            continue
    return suggest(baseline, current, anchors)


def main():
    parser = argparse.ArgumentParser(description="只读复核 PROP 书签，输出建议行号。")
    parser.add_argument("workspace", type=Path, help="包含 alg2.py 和 topo/ 的 standalone 目录")
    rows = recheck(parser.parse_args().workspace)
    for row in rows:
        print(
            f"[{row['status']}] {row['filePath']}:{row['line']} → {row['suggestedLine'] or '—'} "
            f"{row['scope']} | {row['title']} | {row['reason']}"
        )
    print(" · ".join(f"{k} {v}" for k, v in Counter(r["status"] for r in rows).items()))
    return int(any(r["suggestedLine"] is None for r in rows))


if __name__ == "__main__":
    raise SystemExit(main())
