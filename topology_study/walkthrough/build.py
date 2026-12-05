"""Build both editions from NOTES.md and NOTES.zh-CN.md. Each produces HTML with notes next to the source lines,
and Markdown with links to the sources. The outputs are replaced only after both editions pass validation.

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
fails if a line, section or cross-reference cannot be resolved.
"""
from __future__ import annotations

import ast
import html
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent                                   # topology_study/
NOTE = re.compile(r"^- `(.+?)` -- (\S.*)$")
REF = re.compile(r"\[\[([^\]]+?)::([^\]]+?)\]\]")
FENCE = re.compile(r"^\s*```[\w+-]*\s*$")
EDITIONS = {
    "en": dict(suffix="", title="Code walkthrough", flows="Experiment flows", code="The code, file by file",
               selected=" (selected functions)", module="Module-level lines", missing="Functions without notes",
               empty="No notes yet.", other="简体中文", other_suffix=".zh-CN",
               menu="Contents", overview="File overview", index="Source index",
               source="Edit the notes in", html="View source and notes side by side"),
    "zh-CN": dict(suffix=".zh-CN", title="拓扑识别代码解读", flows="实验流程", code="按文件阅读源码",
                  selected="（节选函数）", module="模块级代码", missing="缺少解读的函数",
                  empty="暂无注释。", other="English", other_suffix="",
                  menu="目录", overview="文件概览", index="源码索引",
                  source="编辑本页请修改", html="查看逐行源码与中文注释"),
}


def parse_notes(text):
    """(flows markdown, [file dict(path, selected, intro, sections={name: dict(text, notes=[(anchor, note)])})])."""
    flows, files, cur, sec, part = [], [], None, None, None
    fenced = False
    for lineno, line in enumerate(text.splitlines(), 1):
        if part == "flows" and FENCE.fullmatch(line):
            fenced = not fenced
            flows.append(line)
            continue
        if fenced:
            flows.append(line)
            continue
        if line.startswith("# "):
            part = line[2:].strip().lower()
            continue
        if part == "flows":
            flows.append(line)
            continue
        m = re.match(r"^## file: (\S+)( \(selected\))?\s*$", line)
        if m:
            if any(f["path"] == m.group(1) for f in files):
                raise ValueError(f"line {lineno}: repeated file {m.group(1)}")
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
                raise ValueError(f"{cur['path']}: two sections named {m.group(1)}")
            cur["sections"][m.group(1)] = sec
            cur["order"].append(m.group(1))
            continue
        target = cur["intro"] if sec is None else sec
        n = NOTE.match(line)
        if sec is not None and n:
            sec["notes"].append([n.group(1), n.group(2)])
        elif line.lstrip().startswith("- `"):
            raise ValueError(f"{cur['path']}, line {lineno}: expected - `source fragment` -- explanation on one line in a section")
        elif sec is not None and line.startswith("  ") and sec["notes"]:
            sec["notes"][-1][1] += " "+line.strip()          # a note continued on the next lines
        elif sec is None:
            target.append(line)
        else:
            sec["text"].append(line)
    if fenced:
        raise ValueError("unclosed fenced code block in # Flows")
    if not files or not flows:
        raise ValueError("expected # Flows and # Code with file sections")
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
    return re.sub(r"[\W_]+", "-", f"{path}-{name}").strip("-")


def md_inline(text):
    """A little Markdown for the HTML: `code`, **bold**, [[path::name]] links, [text](url)."""
    t = html.escape(text)
    t = REF.sub(lambda m: f'<a href="#{card_id(m.group(1), m.group(2))}"><code>{m.group(2)}</code></a>', t)
    t = re.sub(r"`([^`]+)`", r"<code>\1</code>", t)
    t = re.sub(r"\*\*([^*]+)\*\*", r"<b>\1</b>", t)
    t = re.sub(r"\[([^\]]+)\]\(([^)]+)\)", r'<a href="\2">\1</a>', t)
    return t


LIST_ITEM = re.compile(r"^( *)(-|\d+\.)\s+(.*)$")
STEP_TITLE = re.compile(r"^\*\*(.+?)\*\*\s+")
TRAILING_REFS = re.compile(r"(?<=[。！？.!?])\s*("+REF.pattern+r"(?:(?:\s*·\s*|\s+)"+REF.pattern+r")*)$")


def md_prose(text):
    """Group source references following a complete sentence; keep inline citations in the sentence."""
    refs = TRAILING_REFS.search(text)
    if refs:
        return md_inline(text[:refs.start()])+' <span class="references">'+md_inline(refs.group(1))+'</span>'
    return md_inline(text)


def md_list(items):
    """Keep each nested list inside the item that introduced it."""
    out, levels = [], []
    for indent, marker, text in items:
        tag = "ul" if marker == "-" else "ol"
        title = STEP_TITLE.match(text) if tag == "ol" else None
        while levels and (levels[-1][0] > indent or
                          (levels[-1][0] == indent and levels[-1][1] != tag)):
            out.append(f"</li></{levels.pop()[1]}>")
        if levels and levels[-1][0] == indent:
            out.append("</li>")
        else:
            attrs = ' class="steps"' if title else ""
            if tag == "ol" and marker != "1.":
                attrs += f' start="{int(marker[:-1])}"'
            out.append(f"<{tag}{attrs}>")
            levels.append((indent, tag))
        if title:
            out.append('<li class="step"><strong class="step-title">'+md_inline(title.group(1))+'</strong> '+
                       md_prose(text[title.end():]))
        else:
            out.append("<li>"+md_prose(text))
    for _, tag in reversed(levels):
        out.append(f"</li></{tag}>")
    return "".join(out)


def md_block(lines, navigation=None):
    """Render the supported Markdown and record the flow headings as they are rendered."""
    out, para, items, table = [], [], [], []
    fenced = None
    heading_ids = set()

    def flush():
        nonlocal para, items, table
        if para:
            out.append("<p>"+md_prose(" ".join(para))+"</p>")
        if items:
            out.append(md_list(items))
        if table:
            rows = [r for r in table if not re.match(r"^\|[\s\-:|]+\|$", r)]
            cells = [[c.strip() for c in r.strip().strip("|").split("|")] for r in rows]
            body = "".join("<tr>"+"".join(f"<{'th' if k == 0 else 'td'}>{md_inline(c)}</{'th' if k == 0 else 'td'}>"
                                          for c in r)+"</tr>" for k, r in enumerate(cells))
            out.append(f"<div class='table-scroll'><table class='md'>{body}</table></div>")
        para, items, table = [], [], []
    for line in lines:
        s = line.rstrip()
        if FENCE.fullmatch(s):
            if fenced is None:
                flush()
                fenced = []
            else:
                out.append("<pre><code>"+html.escape("\n".join(fenced))+"</code></pre>")
                fenced = None
        elif fenced is not None:
            fenced.append(line)
        elif not s:
            flush()
        elif s.startswith("|"):
            if para or items:
                flush()
            table.append(s)
        elif re.match(r"^#{2,4} ", s):
            flush()
            level = len(s.split(" ")[0])
            text = s[level+1:]
            anchor = ""
            if navigation is not None:
                base = ident = card_id("flow", text)
                occurrence = 1
                while ident in heading_ids:
                    occurrence += 1
                    ident = f"{base}-{occurrence}"
                heading_ids.add(ident)
                anchor = f" id='{ident}'"
                if level == 2:
                    navigation.append(f"<a class='fn' href='#{ident}'>{html.escape(text)}</a>")
            out.append(f"<h{level}{anchor}>{md_inline(text)}</h{level}>")
        elif item := LIST_ITEM.match(s):
            if para or table:
                flush()
            items.append([len(item.group(1)), item.group(2), item.group(3)])
        elif items and line.startswith("  "):
            items[-1][2] += " "+s.strip()
        else:
            if items or table:
                flush()
            para.append(s)
    if fenced is not None:
        raise ValueError("unclosed fenced code block")
    flush()
    return "\n".join(out)


def render_html(flows, files, missing, language="en"):
    ui = EDITIONS[language]
    flow_links, directories = [], {}
    flow_content = md_block(flows.splitlines(), flow_links)
    body = [f"<section class='prose' id='flows'><h1>{ui['title']}</h1>{flow_content}</section>",
            f"<h2 class='index-title' id='code'>{ui['code']}</h2>"]
    for f in files:
        fid = card_id(f["path"], "")
        folder, filename = map(html.escape, f["path"].rsplit("/", 1))
        file_links = [f"<a class='file-overview' href='#{fid}'>{ui['overview']}</a>"]
        selected = f"<span>{ui['selected']}</span>" if f["selected"] else ""
        body.append(f"<section class='file-section'><h3 id='{fid}'><small>{folder}/</small>{filename}{selected}</h3>")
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
            display_name = ui["module"] if name == "(module)" else html.escape(name)
            file_links.append(f"<a href='#{cid}'>{display_name}</a>")
            notes = {}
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
            purpose = md_block(sec["text"]) if sec else f"<p><i>{ui['empty']}</i></p>"
            code = f"<table class='code'>{''.join(rows)}</table>"
            if name == "(module)":
                code = f"<details{' open' if sec else ''}><summary>{ui['module']}</summary>{code}</details>"
            body.append(f"<section class='card{' todo-card' if todo else ''}' id='{cid}'>"
                        f"<header class='card-header'><h4>{display_name}</h4><span class='where'>{html.escape(where)}</span></header>"
                        f"<div class='purpose'>{purpose}</div>{code}</section>")
        body.append("</section>")
        directories.setdefault(folder, []).append(
            f"<details class='file-group'><summary>{filename}</summary><div class='file-links'>{''.join(file_links)}</div></details>")
    if missing:
        body.append(f"<h2>{ui['missing']}</h2><ul>"+"".join(f"<li>{html.escape(x)}</li>" for x in missing)
                    + "</ul>")
    nav = [f"<a class='nav-group' href='#flows'>{ui['flows']}</a><div class='flow-links'>{''.join(flow_links)}</div>",
           f"<a class='nav-group index-heading' href='#code'>{ui['index']}</a>"]
    for folder, groups in directories.items():
        nav.append(f"<p class='nav-path'>{folder}/</p>{''.join(groups)}")
    css = (HERE/"walkthrough.css").read_text(encoding="utf-8")
    script = (HERE/"walkthrough.js").read_text(encoding="utf-8")
    return (f"<!DOCTYPE html><html lang='{language}'><head><meta charset='utf-8'><meta name='viewport' "
            f"content='width=device-width, initial-scale=1'><title>{ui['title']}</title><style>{css}</style></head><body>"
            "<header class='mast'><div class='mast-inner'><a class='home' href='#flows'><span class='symbol' "
            "aria-hidden='true'></span>Topo</a><span class='crumb'>standalone</span>"
            f"<a class='language' href='walkthrough{ui['other_suffix']}.html'>{ui['other']}</a>"
            f"<button type='button' class='menu-toggle' aria-controls='catalog' aria-expanded='false'>{ui['menu']}</button>"
            f"</div></header><div class='layout'><aside class='sidebar' id='catalog'><nav aria-label='{ui['menu']}'>"
            f"{''.join(nav)}</nav></aside><main>{''.join(body)}</main></div><script>{script}</script></body></html>")


def render_md(flows, files, missing, language="en"):
    ui = EDITIONS[language]
    targets = {(f["path"], name): (sec["span"] or [1])[0] for f in files
               for name, sec in f["sections"].items() if "span" in sec}

    def reference(match):
        path, name = match.groups()
        if (path, name) not in targets:
            raise ValueError(f"unknown walkthrough reference [[{path}::{name}]]")
        return f"[`{name}`](../{path}#L{targets[path, name]})"

    def links(lines):
        fenced = False
        for line in lines:
            if FENCE.fullmatch(line):
                fenced = not fenced
            yield line if fenced else REF.sub(reference, line)

    suffix = ui["suffix"]
    out = [f"# {ui['title']}", "",
           f"[{ui['other']}](WALKTHROUGH{ui['other_suffix']}.md) · [{ui['html']}](walkthrough{suffix}.html)",
           "", f"{ui['source']} [NOTES{suffix}.md](NOTES{suffix}.md).", ""]
    link = lambda path, line: f"[{Path(path).name}:{line}](../{path}#L{line})"
    out += [*links(flows.splitlines()), "", f"# {ui['code']}", ""]
    for f in files:
        out += [f"## {f['path']}{ui['selected'] if f['selected'] else ''}", ""]
        out.extend(links(f["intro"]))
        for name in f["order"]:
            sec = f["sections"][name]
            if "span" not in sec:
                continue
            first = sec["span"][0] if sec["span"] else 1
            display_name = ui["module"] if name == "(module)" else name
            out += ["", f"### {display_name} ({link(f['path'], first)})", ""]
            out.extend(links(sec["text"]))
            for anchor, text, line in sec["notes"]:
                if line is not None:
                    excerpt = f["src"][line-1].strip()
                    longest_tick = max((len(run) for run in re.findall(r"`+", excerpt)), default=0)
                    fence = "`" * (longest_tick + 1)
                    out.append(f"- {link(f['path'], line)} {fence}{excerpt}{fence}: "+REF.sub(reference, text))
        out.append("")
    if missing:
        out += [f"## {ui['missing']}", ""]+[f"- {x}" for x in missing]
    return "\n".join(out).rstrip("\n")+"\n"


def main():
    outputs, summary = {}, []
    for language, ui in EDITIONS.items():
        suffix = ui["suffix"]
        source = HERE/f"NOTES{suffix}.md"
        try:
            flows, files = parse_notes(source.read_text(encoding="utf-8"))
            errors, missing = resolve(files)
            if errors or missing:
                raise ValueError("\n".join(errors+[f"missing section: {name}" for name in missing]))
            outputs[HERE/f"WALKTHROUGH{suffix}.md"] = render_md(flows, files, missing, language)
            outputs[HERE/f"walkthrough{suffix}.html"] = render_html(flows, files, missing, language)
            sections = sum(len(f["sections"]) for f in files)
            notes = sum(len(sec["notes"]) for f in files for sec in f["sections"].values())
            summary.append(f"{language}: {len(files)} files, {sections} sections, {notes} line notes")
        except (OSError, SyntaxError, ValueError) as exc:
            print(f"{source.name}: {exc}", file=sys.stderr)
            return 1
    for path, data in outputs.items():
        path.write_text(data, encoding="utf-8", newline="\n")
    print("\n".join(summary))
    return 0


if __name__ == "__main__":
    sys.exit(main())
