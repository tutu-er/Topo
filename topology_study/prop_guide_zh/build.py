"""Build one local HTML guide, using Git blobs only. No project imports or solver calls."""
from __future__ import annotations

import argparse
import ast
import io
import json
from pathlib import Path
import re
import subprocess
import tarfile

HERE = Path(__file__).resolve().parent
REV = "fbe496d0fef33a2b5684904307fad48b3c538ddb"
TREE = "c9adb9f753e9abab51912c171eb29df832daf00a"
BASE = "topology_study/standalone"
REF = re.compile(r"\[\[([\w/]+):(\d+)(?:-(\d+))?(?:\|([^\]]+))?\]\]")


def snapshot(repo):
    def git(*args):
        return subprocess.check_output(["git", "-C", str(repo), *args])

    repo = Path(git("rev-parse", "--show-toplevel").decode().strip())
    if git("rev-parse", f"{REV}:{BASE}").decode().strip() != TREE:
        raise ValueError("Unexpected standalone source tree")
    src = {}
    with tarfile.open(fileobj=io.BytesIO(git("archive", "--format=tar", f"{REV}:{BASE}"))) as tar:
        for item in tar:
            if item.isfile() and item.name.endswith(".py"):
                src[item.name] = tar.extractfile(item).read().decode("utf-8").splitlines()
    if len(src) != 35:
        raise ValueError("Incomplete snapshot")
    return src


def analyse(src):
    symbols = []
    imports = 0
    paths = {path[:-3].replace("/", ".").removesuffix(".__init__") for path in src}
    for path, lines in src.items():
        tree = ast.parse("\n".join(lines), path)
        names = (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)
        for node in tree.body:
            if isinstance(node, names):
                symbols.append([node.name, path, node.lineno, node.end_lineno])
                if isinstance(node, ast.ClassDef):
                    for m in node.body:
                        if isinstance(m, names):
                            symbols.append([node.name+"."+m.name, path, m.lineno, m.end_lineno])
        for node in ast.walk(tree):
            if isinstance(node, ast.Import):
                targets = [alias.name for alias in node.names]
            elif isinstance(node, ast.ImportFrom):
                prefix = path[:-3].split("/")[:-node.level] if node.level else []
                full = prefix + ([node.module] if node.module else [])
                targets = [".".join(full)]
                if targets[0] in ("topo", "topo.cases", "topo.method", "topo.runs"):
                    targets += [targets[0]+"."+n.name for n in node.names]
            else:
                continue
            for mod in targets:
                if mod == "topo" or mod.startswith("topo."):
                    if mod not in paths:
                        raise ValueError(f"Missing local import {path}:{node.lineno} {mod}")
                    imports += 1
    return symbols, imports


def render(repo, out):
    sources = snapshot(repo)
    symbols, imports = analyse(sources)
    page, css, js = [(HERE/p).read_text(encoding="utf-8") for p in ("guide.html", "guide.css", "guide.js")]
    keys = {p.split("/")[-1][:-3]: p for p in sources if not p.endswith("__init__.py")}
    refs = list(REF.finditer(page + js))
    for ref in refs:
        key, start, end, _ = ref.groups()
        if not 1 <= int(start) <= int(end or start) <= len(sources[keys[key]]):
            raise ValueError(ref.group())
    payload = dict(src=sources, symbols=symbols, keys=keys, rev=REV, imports=imports)
    encoded = json.dumps(payload, ensure_ascii=False, separators=(",", ":")).replace("<", r"\u003c")
    result = page.replace("/*STYLE*/", css).replace("/*SCRIPT*/", js).replace("/*SNAPSHOT*/", encoded)
    if result.count('id="snapshot"') != 1 or encoded not in result:
        raise ValueError("Missing source data")
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_bytes((result.rstrip()+"\n").encode("utf-8"))
    print(f"{len(sources)} Python files, {len(symbols)} definitions, {imports} local import targets, "
          f"{len(refs)} source references. Wrote {out}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--repo", type=Path, default=HERE, help="Git checkout containing the pinned PROP commit")
    ap.add_argument("--out", type=Path, default=HERE/"index.html")
    args = ap.parse_args()
    render(args.repo, args.out)
