"""Builds the code walkthrough from NOTES.md: walkthrough.html (every line of the code, the notes beside the lines they
explain, the experiments' information flows on top) and WALKTHROUGH.md (the same notes with line links).

    python walkthrough/build.py            # from topology_study/; exit code 1 if a note does not match the code

NOTES.md holds two parts. "# Flows" is free Markdown: each experiment's path through the code; [[path::name]] links to
a function's card (path relative to topology_study/, name as below). "# Code" has one section per file:

    ## file: standalone/topo/method/model.py            every top-level function and method gets a card; the cards
    ## file: ptid/runs/main_cases.py (selected)          ... or only the functions that have notes
    Module notes (free Markdown).
    ### (module)                                         notes on module-level lines (imports, constants)
    ### balance                                          a function (Class.method for a method, Class for a class)
    What it does, in free Markdown, up to the first bullet.
    - `v = np.sqrt(V0sq[:, None]-Y)` -- the note       an anchor (a piece of one source line, found exactly once in
                                                         the function's lines) and its note

A note whose anchor is not found exactly once, or a section that names no function, is an error: the walkthrough
cannot drift from the code without the build failing. Functions without a section are listed (coverage).
"""
from __future__ import annotations

import ast
import html
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent                                   # topology_study/
NOTE = re.compile(r"^- `(.+?)` -- (.*)$")


def parse_notes(text):
    """(flows markdown, [file dict(path, selected, intro, sections={name: dict(text, notes=[(anchor, note)])})])."""
    flows, files, cur, sec, part = [], [], None, None, None
    for line in text.splitlines():
        if line.startswith("# "):
            part = line[2:].strip().lower()
            continue
        if part == "flows":
            flows.append(line)
            continue
        m = re.match(r"^## file: (\S+)( \(selected\))?\s*$", line)
        if m:
            cur = dict(path=m.group(1), selected=bool(m.group(2)), intro=[], sections={}, order=[])
            files.append(cur)
            sec = None
            continue
        if cur is None:
            continue
        m = re.match(r"^### (.+?)\s*$", line)
        if m:
            sec = dict(text=[], notes=[])
            if m.group(1) in cur["sections"]:
                raise SystemExit(f"{cur['path']}: two sections named {m.group(1)}")
            cur["sections"][m.group(1)] = sec
            cur["order"].append(m.group(1))
            continue
        target = cur["intro"] if sec is None else sec
        n = NOTE.match(line)
        if sec is not None and n:
            sec["notes"].append([n.group(1), n.group(2)])
        elif sec is not None and line.startswith("  ") and sec["notes"]:
            sec["notes"][-1][1] += " "+line.strip()          # a note continued on the next lines
        elif sec is None:
            target.append(line)
        else:
            sec["text"].append(line)
    return "\n".join(flows), files


def definitions(path):
    """{name: (first line, last line)} for top-level functions and classes and the methods of classes (1-based)."""
    tree = ast.parse(path.read_text(encoding="utf-8"))
    out = {}
    for node in tree.body:
        if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)):
            first = min([node.lineno, *(d.lineno for d in node.decorator_list)])
            out[node.name] = (first, node.end_lineno)
            if isinstance(node, ast.ClassDef):
                for sub in node.body:
                    if isinstance(sub, (ast.FunctionDef, ast.AsyncFunctionDef)):
                        f = min([sub.lineno, *(d.lineno for d in sub.decorator_list)])
                        out[f"{node.name}.{sub.name}"] = (f, sub.end_lineno)
    return out


def module_lines(defs, n):
    """Lines outside every top-level definition."""
    inside = set()
    for name, (a, b) in defs.items():
        if "." not in name:
            inside.update(range(a, b+1))
    return [i for i in range(1, n+1) if i not in inside]


def resolve(files):
    """Each note's line; errors for anchors not found exactly once and sections naming no function."""
    errors, missing = [], []
    for f in files:
        src = (ROOT/f["path"]).read_text(encoding="utf-8").splitlines()
        f["src"] = src
        defs = definitions(ROOT/f["path"])
        f["defs"] = defs
        for name, sec in f["sections"].items():
            if name == "(module)":
                span = module_lines(defs, len(src))
            elif name in defs:
                a, b = defs[name]
                inner = [x for x in defs if x.startswith(name+".")]       # a class's lines without its methods'
                own = set().union(*(range(defs[x][0], defs[x][1]+1) for x in inner)) if inner else set()
                span = [i for i in range(a, b+1) if i not in own]
            else:
                errors.append(f"{f['path']}: no function or class named {name}")
                continue
            sec["span"] = span
            for note in sec["notes"]:
                hits = [i for i in span if note[0] in src[i-1]]
                if len(hits) != 1:
                    errors.append(f"{f['path']} {name}: anchor `{note[0]}` found {len(hits)} times")
                    note.append(None)
                else:
                    note.append(hits[0])
        if not f["selected"]:
            missing += [f"{f['path']}::{x}" for x in defs if x not in f["sections"]]
    return errors, missing


def card_id(path, name):
    return re.sub(r"[^A-Za-z0-9]+", "-", f"{path}-{name}").strip("-")


def md_inline(text):
    """A little Markdown for the HTML: `code`, **bold**, [[path::name]] links, [text](url)."""
    t = html.escape(text)
    t = re.sub(r"\[\[([^\]]+?)::([^\]]+?)\]\]", lambda m: f'<a href="#{card_id(m.group(1), m.group(2))}"><code>'
               f'{m.group(2)}</code></a>', t)
    t = re.sub(r"`([^`]+)`", r"<code>\1</code>", t)
    t = re.sub(r"\*\*([^*]+)\*\*", r"<b>\1</b>", t)
    t = re.sub(r"\[([^\]]+)\]\(([^)]+)\)", r'<a href="\2">\1</a>', t)
    return t


def md_block(lines):
    """Paragraphs, bullet lists, numbered lists, headings and tables from Markdown lines, for the HTML."""
    out, para, items, kind, table = [], [], [], None, []

    def flush():
        nonlocal para, items, kind, table
        if para:
            out.append("<p>"+md_inline(" ".join(para))+"</p>")
        if items:
            tag = "ol" if kind == "ol" else "ul"
            out.append(f"<{tag}>"+"".join(f"<li>{md_inline(x)}</li>" for x in items)+f"</{tag}>")
        if table:
            rows = [r for r in table if not re.match(r"^\|[\s\-:|]+\|$", r)]
            cells = [[c.strip() for c in r.strip().strip("|").split("|")] for r in rows]
            body = "".join("<tr>"+"".join(f"<{'th' if k == 0 else 'td'}>{md_inline(c)}</{'th' if k == 0 else 'td'}>"
                                          for c in r)+"</tr>" for k, r in enumerate(cells))
            out.append(f"<table class='md'>{body}</table>")
        para, items, kind, table = [], [], None, []
    for line in lines:
        s = line.rstrip()
        if not s:
            flush()
        elif s.startswith("|"):
            if para or items:
                flush()
            table.append(s)
        elif re.match(r"^#{2,4} ", s):
            flush()
            level = len(s.split(" ")[0])
            text = s[level+1:]
            out.append(f"<h{level} id='{card_id('flow', text)}'>{md_inline(text)}</h{level}>")
        elif re.match(r"^\s*- ", s):
            if para or table:
                flush()
            kind = kind or "ul"
            items.append(s.split("- ", 1)[1])
        elif re.match(r"^\s*\d+\. ", s):
            if para or table:
                flush()
            kind = kind or "ol"
            items.append(s.split(". ", 1)[1])
        elif items and line.startswith("  "):
            items[-1] += " "+s.strip()
        else:
            if items or table:
                flush()
            para.append(s)
    flush()
    return "\n".join(out)


CSS = """
body{font-family:system-ui,-apple-system,Segoe UI,sans-serif;margin:0;display:flex;color:#1d1d1f;background:#fafafa}
nav{width:300px;height:100vh;overflow:auto;position:sticky;top:0;border-right:1px solid #ddd;padding:12px;
 font-size:13px;background:#fff;box-sizing:border-box;flex-shrink:0}
nav a{color:#1d1d1f;text-decoration:none;display:block;padding:1px 0}
nav a:hover{text-decoration:underline}
nav .file{font-weight:600;margin-top:10px}
nav .fn{padding-left:12px;color:#444}
nav .todo{color:#b00}
main{flex:1;padding:16px 28px;max-width:1500px;min-width:0}
h1{font-size:22px} h2{font-size:18px;margin-top:28px;border-bottom:1px solid #ddd;padding-bottom:4px}
h3{font-size:15px}
.card{background:#fff;border:1px solid #ddd;border-radius:6px;margin:14px 0;padding:10px 14px}
.card h4{margin:0 0 6px 0;font-size:15px;font-family:ui-monospace,Consolas,monospace}
.card .where{color:#666;font-size:12px;font-weight:normal}
.purpose{font-size:14px;line-height:1.45}
table.code{border-collapse:collapse;width:100%;font-size:12.5px;table-layout:fixed}
table.code td{vertical-align:top;padding:0 6px}
td.ln{width:42px;color:#999;text-align:right;user-select:none;font-family:ui-monospace,Consolas,monospace}
td.src{width:58%;font-family:ui-monospace,Consolas,monospace;white-space:pre-wrap;word-break:break-word}
td.note{font-size:13px;line-height:1.35;color:#0b3d91;border-left:3px solid transparent}
tr.has td.note{border-left-color:#4a7bd0;background:#f2f6fd}
tr.has td.src{background:#fffbea}
table.md{border-collapse:collapse;font-size:13px;margin:8px 0}
table.md td,table.md th{border:1px solid #ccc;padding:3px 6px;vertical-align:top;text-align:left}
code{font-family:ui-monospace,Consolas,monospace;font-size:12.5px;background:#f0f0f0;padding:0 3px;border-radius:3px}
.todo-card{border-color:#e0a0a0}
details summary{cursor:pointer;color:#555;font-size:13px}
"""


def render_html(flows, files, missing):
    nav, body = [], []
    nav.append("<a href='#flows'><b>Experiment flows</b></a>")
    for line in flows.splitlines():
        if line.startswith("## "):
            nav.append(f"<a class='fn' href='#{card_id('flow', line[3:])}'>{html.escape(line[3:])}</a>")
    body.append("<h1>Code walkthrough: the information flow of every experiment, function by function</h1>")
    body.append("<p>Built by <code>walkthrough/build.py</code> from <code>walkthrough/NOTES.md</code>. Every line of "
                "the code is shown; the notes sit beside the lines they explain (yellow lines). The build fails if a "
                "note's line is no longer in the code.</p>")
    body.append("<section id='flows'>"+md_block(flows.splitlines())+"</section>")
    body.append("<h2 id='code'>The code, file by file</h2>")
    for f in files:
        fid = card_id(f["path"], "")
        nav.append(f"<a class='file' href='#{fid}'>{html.escape(f['path'])}</a>")
        body.append(f"<h2 id='{fid}'>{html.escape(f['path'])}{' (selected functions)' if f['selected'] else ''}</h2>")
        body.append(md_block(f["intro"]))
        names = list(f["defs"]) if not f["selected"] else [x for x in f["defs"] if x in f["sections"]]
        cards = (["(module)"] if not f["selected"] or "(module)" in f["sections"] else [])+names
        for name in cards:
            sec = f["sections"].get(name)
            if name == "(module)":
                span = sec["span"] if sec else module_lines(f["defs"], len(f["src"]))
                span = [i for i in span if f["src"][i-1].strip() or (sec and any(n[2] == i for n in sec["notes"]))]
            else:
                a, b = f["defs"][name]
                inner = [x for x in f["defs"] if x.startswith(name+".")]
                own = set().union(*(range(f["defs"][x][0], f["defs"][x][1]+1) for x in inner)) if inner else set()
                span = [i for i in range(a, b+1) if i not in own]
            cid = card_id(f["path"], name)
            todo = sec is None
            nav.append(f"<a class='fn{' todo' if todo else ''}' href='#{cid}'>{html.escape(name)}</a>")
            notes = {} if sec is None else {}
            if sec:
                for anchor, text, line in sec["notes"]:
                    if line is not None:
                        notes.setdefault(line, []).append(text)
            where = f"{f['path']}:{span[0]}" if span else f["path"]
            rows = []
            for i in span:
                note = notes.get(i)
                rows.append(f"<tr class='{'has' if note else ''}'><td class='ln'>{i}</td><td class='src'>"
                            f"{html.escape(f['src'][i-1])}</td><td class='note'>"
                            f"{'<br>'.join(md_inline(x) for x in note) if note else ''}</td></tr>")
            purpose = md_block(sec["text"]) if sec else "<p><i>No notes yet.</i></p>"
            code = f"<table class='code'>{''.join(rows)}</table>"
            if name == "(module)":
                code = f"<details{' open' if sec else ''}><summary>module-level lines</summary>{code}</details>"
            body.append(f"<div class='card{' todo-card' if todo else ''}' id='{cid}'><h4>{html.escape(name)} "
                        f"<span class='where'>{html.escape(where)}</span></h4><div class='purpose'>{purpose}</div>"
                        f"{code}</div>")
    if missing:
        body.append("<h2>Functions without notes</h2><ul>"+"".join(f"<li>{html.escape(x)}</li>" for x in missing)
                    + "</ul>")
    return (f"<!DOCTYPE html><html><head><meta charset='utf-8'><title>Code walkthrough</title><style>{CSS}</style>"
            f"</head><body><nav>{''.join(nav)}</nav><main>{''.join(body)}</main></body></html>")


def render_md(flows, files, missing):
    out = ["# Code walkthrough", "",
           "Built by `walkthrough/build.py` from `walkthrough/NOTES.md` (do not edit this file). Each note links to its "
           "line; `walkthrough.html` shows every line of the code with the notes beside it.", ""]
    link = lambda path, line: f"[{Path(path).name}:{line}](../{path}#L{line})"
    flows_md = re.sub(r"\[\[([^\]]+?)::([^\]]+?)\]\]", lambda m: f"`{m.group(2)}` ({Path(m.group(1)).name})", flows)
    out += [flows_md, "", "# The code, file by file", ""]
    for f in files:
        out += [f"## {f['path']}{' (selected functions)' if f['selected'] else ''}", ""]
        out += [re.sub(r"\[\[([^\]]+?)::([^\]]+?)\]\]", lambda m: f"`{m.group(2)}`", x) for x in f["intro"]]
        for name in f["order"]:
            sec = f["sections"][name]
            if "span" not in sec:
                continue
            first = sec["span"][0] if sec["span"] else 1
            out += ["", f"### {name} ({link(f['path'], first)})", ""]
            out += [re.sub(r"\[\[([^\]]+?)::([^\]]+?)\]\]", lambda m: f"`{m.group(2)}`", x) for x in sec["text"]]
            for anchor, text, line in sec["notes"]:
                if line is not None:
                    out.append(f"- {link(f['path'], line)} `{f['src'][line-1].strip()}`: "
                               + re.sub(r"\[\[([^\]]+?)::([^\]]+?)\]\]", lambda m: f"`{m.group(2)}`", text))
        out.append("")
    if missing:
        out += ["## Functions without notes", ""]+[f"- {x}" for x in missing]
    return "\n".join(out)+"\n"


def main():
    flows, files = parse_notes((HERE/"NOTES.md").read_text(encoding="utf-8"))
    errors, missing = resolve(files)
    (HERE/"walkthrough.html").write_text(render_html(flows, files, missing), encoding="utf-8", newline="\n")
    (HERE/"WALKTHROUGH.md").write_text(render_md(flows, files, missing), encoding="utf-8", newline="\n")
    notes = sum(len(s["notes"]) for f in files for s in f["sections"].values())
    funcs = sum(len(f["sections"]) for f in files)
    print(f"{len(files)} files, {funcs} sections, {notes} line notes; {len(missing)} functions without notes")
    for e in errors:
        print("ERROR", e)
    sys.exit(1 if errors else 0)


if __name__ == "__main__":
    main()
