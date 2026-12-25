"""Generate the portable reading page. Optional BookmarkAI operations require an isolated copy."""

import argparse
import ast
import io
import json
from pathlib import Path
import subprocess
import tempfile
import zipfile

from audit import verify
from chapters import chapters
from scenario import scenario

HERE = Path(__file__).resolve().parent
PIN = "a87b832a8267d59ad7cb84af254bd976a8c81930:topology_study/standalone"
TREE = "fde8c70e6547b1d18b2ff9f4080df81b62f0684c"
BATCH = "prop-m2p-day-v3"


def git(*args):
    return subprocess.check_output(["git", "-C", str(HERE), *args])


def sources():
    root = git("rev-parse", "--show-toplevel").decode().strip()
    if git("rev-parse", PIN).decode().strip() != TREE:
        raise ValueError("The release tree is not the one reviewed")
    blob = subprocess.check_output(["git", "-C", root, "archive", "--format=zip", PIN])
    with zipfile.ZipFile(io.BytesIO(blob)) as z:
        return {p: z.read(p).decode("utf-8").splitlines() for p in z.namelist() if p.endswith(".py")}


def flatten(steps):
    for m in steps:
        if m["type"] == "message":
            yield m
        else:
            for branch in m["branches"]:
                yield from flatten(branch["steps"])


def check_copy(work, src):
    for path, lines in src.items():
        if (work / path).read_text(encoding="utf-8").splitlines() != lines:
            raise ValueError(f"Different source: {path}")


def send(work, diagram, book, promote):
    """Use a workspace already initialized by the official extension."""
    md = work / ".bookmarkai"
    jobs = [("diagram", "diagrams-inbox", diagram), ("import", "inbox", book)]
    paths = [md / "drop-zone" / name / (BATCH + ".tmp") for _, name, _ in jobs]
    if promote:
        for f in paths:
            if f.exists() or f.with_suffix(".json").exists() or not f.parent.is_dir():
                raise ValueError(f"Missing inbox or conflicting batch in {f.parent}")
        if any((md / "branches").glob("*/diagrams/" + BATCH + "_*.json")):
            raise ValueError("The diagram is already present")
        for f in (md / "branches").glob("*/bookmarks/grp*.json"):
            if json.loads(f.read_text("utf-8")).get("name") == book["targetGroupName"]:
                raise ValueError("The group is already present")
    with tempfile.TemporaryDirectory() as scratch:
        commands = []
        for (kind, folder, data), f in zip(jobs, paths):
            js = md / "ai" / "scripts" / f"validate-{kind}-batch.js"
            check = Path(scratch) / f"{kind}.check"
            body = json.dumps(data, ensure_ascii=False, indent=2)
            check.write_text(body, encoding="utf-8")
            cmd = ["node", str(js), "--root", str(work)]
            subprocess.run(cmd + [str(check)], cwd=work, check=True)
            commands.append((cmd, body, f))
        if promote:
            for cmd, body, f in commands:
                with f.open("x", encoding="utf-8") as stream:
                    stream.write(body)
                subprocess.run(cmd + ["--promote", str(f)], cwd=work, check=True)


def receipt(work, diagram, book):
    """Compare plugin-written data to the source map including branch scope and reply targets."""
    root = work / ".bookmarkai" / "branches" / "workspace"

    def match(pattern, key, value):
        records = [json.loads(f.read_text(encoding="utf-8")) for f in root.glob(pattern)]
        selected = [record for record in records if record.get(key) == value]
        if len(selected) != 1:
            raise ValueError(f"Expected one imported {value}, got {len(selected)}")
        return selected[0]

    g = match("diagrams/" + BATCH + "_*.json", "title", diagram["title"])["content"]
    group = match("bookmarks/grp*.json", "name", book["targetGroupName"])

    def eq(x, y):
        if x != y:
            raise ValueError(f"Readback differs: {x} vs {y}")

    def check(a, b):
        eq(
            (a["filePath"], a["line"], a["anchor"]["text"]),
            (b["filePath"], b["line"], b["expectedLineText"].strip()),
        )

    for a, b in zip(g["participants"], diagram["participants"], strict=True):
        eq(a["id"], b["key"])
        if "location" in b:
            check(a["location"], b["location"])

    def compare(aa, bb):
        for a, b in zip(aa, bb, strict=True):
            eq(a["id"], b["key"])
            if b["type"] == "block":
                eq(a["blockType"], b["blockType"])
                for x, y in zip(a["branches"], b["branches"], strict=True):
                    eq(x["condition"], y["condition"])
                    compare(x["steps"], y["steps"])
            else:
                for field in ["style", "from", "to", "label"]:
                    eq(a[field], b[field])
                eq(a.get("callerStepId"), b.get("callerKey"))
                for key in ("callLocation", "defLocation"):
                    if key in b:
                        check(a[key], b[key])

    compare(g["steps"], diagram["steps"])
    for a, b in zip(group["bookmarks"], book["items"], strict=True):
        eq(a["title"], b["title"])
        check(a, b)
    state = json.loads(
        subprocess.check_output(
            ["node", ".bookmarkai/ai/scripts/analyze-bookmark-context.js", "--mode=summary"], cwd=work
        )
    )
    statuses = [s["status"] for s in state["bookmarkStates"] if s["groupId"] == group["id"]]
    eq(statuses, ["stable"] * len(book["items"]))
    print("Imported diagram, bookmark group, anchors and current bookmark states match.")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path, default=HERE / "index.html")
    parser.add_argument("--workspace", type=Path, help="Isolated non-Git copy initialized with BookmarkAI")
    ops = parser.add_mutually_exclusive_group()
    for action in ("validate", "promote", "readback"):
        ops.add_argument("--" + action, action="store_true")
    args = parser.parse_args()
    src = sources()
    diagram, book, stages = scenario(src)
    stats = verify(src, diagram, book)
    print(stats)
    if args.validate or args.promote or args.readback:
        if not args.workspace:
            parser.error("Specify --workspace for the selected BookmarkAI operation.")
        w = args.workspace.resolve()
        if any((p / ".git").exists() for p in [w, *w.parents]):
            parser.error("Use a separate non-Git workspace for this demo.")
        check_copy(w, src)
        if args.readback:
            receipt(w, diagram, book)
        else:
            send(w, diagram, book, args.promote)
            return
    defs = {}
    for f, lines in src.items():
        tree = ast.parse("\n".join(lines))
        defs[f] = sorted(
            (n.lineno, n.end_lineno, n.name)
            for n in ast.walk(tree)
            if isinstance(n, (ast.ClassDef, ast.FunctionDef))
        )
    data = dict(
        guide=chapters(src),
        paired=json.loads((HERE / "check8.json").read_text("utf-8")),
        revision=PIN.split(":")[0],
        tree=TREE,
        src=src,
        defs=defs,
        stats=stats,
        verified=args.readback,
        parts=diagram["participants"],
        marks=book["items"],
        stages=[[m["key"] for m in flatten(st)] for st in stages],
        steps=list(flatten(diagram["steps"])),
    )
    payload = json.dumps(data, ensure_ascii=False, separators=(",", ":")).replace("<", "\\u003c")
    html = (HERE / "index.tpl").read_text("utf-8")
    for tag, file in [("/*STYLE*/", "view.css"), ("/*CHAPTERS*/", "chapters.js"), ("/*SCRIPT*/", "view.js")]:
        html = html.replace(tag, (HERE / file).read_text("utf-8"))
    args.out.parent.mkdir(exist_ok=True, parents=True)
    args.out.write_text(html.replace("/*DATA*/", payload), encoding="utf-8")
    print(args.out)


if __name__ == "__main__":
    main()
