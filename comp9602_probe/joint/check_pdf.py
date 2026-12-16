"""Check the two course documents and compare rebuilt page renders at 144 dpi.

Run from the project root with python -B -m joint.check_pdf joint/report
or replace joint/report with joint/notes. Only PyMuPDF is required.
"""
from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
import re

import fitz


def require(ok, issue):
    if not ok:
        raise ValueError(issue)


def read(path):
    return path.read_text(encoding="utf8", errors="replace")


def compact(text):
    return re.sub(r"\s+", "", text)


def check_build(folder, notes):
    log = read(folder/"main.log")
    errors = re.findall(r"^.*(?:Overfull|Underfull|Warning:|Missing character|LaTeX Error|"
                        r"undefined references|multiply defined|Rerun to get|^! ).*$", log, re.M)
    require(not errors, f"Build diagnostics: {errors}")
    if notes:
        require("XeTeX" in log and "ctexart" in log, "Expected XeLaTeX and ctexart")
        return
    for s in ("Document Class: IEEEtran", "This is a 10 point document.", "Conference Paper"):
        require(s in log, s)
    require(not re.search(r"Warning--|error message|I couldn't open", read(folder/"main.blg")), "BibTeX")
    aux = read(folder/"main.aux")
    keys = re.findall(r"@\w+\{([^,]+),", read(folder/"references.bib"))
    citations = [k for group in re.findall(r"\\citation\{([^}]+)\}", aux) for k in group.split(",")]
    refs = re.findall(r"\\bibcite\{([^}]+)\}\{(\d+)\}", aux)
    require(len(keys) == len(set(keys)) == 11 and set(keys) == set(citations), "Cited papers")
    require(refs == [(k, str(i)) for i, k in enumerate(dict.fromkeys(citations), 1)], "Citation order")
    labels = re.findall(r"\\newlabel\{([^}]+)\}\{\{([^}]+)\}", aux)
    require(len(set(k for k, v in labels)) == len(labels), "Duplicate reference labels")
    for kind, seq in (("eq", range(1, 24)), ("fig", range(1, 4)), ("tab", ["I"])):
        ids = [v for k, v in labels if k.startswith(kind+":")]
        require(ids == list(map(str, seq)), f"Check {kind} sequence")


def english(folder, doc, texts):
    for k in ("title", "author"):
        require(doc.metadata[k] and doc.metadata[k] in " ".join(texts[0].split()), f"Missing {k}")
    sections = [s[1] for s in doc.get_toc() if s[0] == 1]
    require(sections == ["Introduction", "Related Work", "Model", "Algorithm and Optimality",
                         "When Should a Utility Buy Transfers?", "Evaluation", "Conclusion", "References"],
            "Report sections")
    raw = "\n".join(texts)
    require("Abstract" in texts[0] and "AI assistance" in texts[-1], "Abstract or end matter")
    require(re.findall(r"^Fig\. (\d+)\.", raw, re.M) == ["1", "2", "3"], "Figure captions")
    require(re.findall(r"\[(\d+)\]", texts[-1].split("REFERENCES")[-1]) == list(map(str, range(1, 12))),
            "Numbered references")
    macros = read(folder/"generated.tex")
    tex = macros.split(r"\DesignRows}{", 1)[1].split("}", 1)[0]
    rows = [compact(s).replace("$", "") for s in tex.split(r"\\") if s.strip()]
    require(len(rows) == 4 and "TABLE I" in texts[-1], "Table identification")
    cell = [compact(s) for s in texts[-1].splitlines()]
    for row in rows:
        fields = row.split("&")
        require(len(fields) == 8 and any(cell[i:i+8] == fields for i in range(len(cell))), f"Missing {row}")
    values = dict(re.findall(r"\\newcommand\{\\(\w+)\}\{([^{}$]+)\}", macros))
    for name in ("TimeRoot", "SlotRoot", "OldTransfer", "NewTransfer", "SixK", "ExtraK",
                 "OldCash", "NewCash", "OldLower", "RobRight", "RobOpen", "FitRight", "FitOpen",
                 "RoundedK", "BoundK", "OldFail", "BinaryKL"):
        require(values[name] in compact("".join(texts[3:])), f"Missing {name}")
    for j, tokens in [(1, ("29/17", "74to4", "Flat", "AB", "AC", "BC")),
                      (3, ("Farkas", "Optimalitytest", "quadratic")),
                      (4, ("17/216", "319/216", "Joint(5%risk)", "Maximindistance")),
                      (5, ("2.05·10", "1.37·10", "Twoof21", "Relativegap", "LPcuts"))]:
        require(all(t in compact(texts[j-1]) for t in tokens), f"Report details p.{j}")


def chinese(folder, doc, texts):
    sources = [s for s in re.findall(r"\\input\{([^}]+)\}", read(folder/"main.tex")) if s != "generated"]
    toc = doc.get_toc()
    require(len(toc) == len(sources) == 9, "One bookmark per topic")
    for j, (s, t, line) in enumerate(zip(sources, texts, toc, strict=True), 1):
        title = re.search(r"\\parttitle\{(\d+)\}\{([^}]+)\}", read(folder/(s+".tex")))
        value = " ".join(title.groups())
        require(line == [1, value, j] and j == int(title.group(1)), f"Bookmark {j}")
        require(compact(value) in compact(t) and compact(t).endswith(f"课程提交文件为英文五页报告{j}"),
                f"Title or footer p.{j}")
    for j, tokens in [(1, ("Farkas", "95%", "KKT")), (3, ("Farkas", "全局最优")),
                      (4, ("Slater", "下确界")), (5, ("二次收敛", "平稳分布")),
                      (6, ("74、32、4", "全局界")), (7, ("17/216", "319/216")),
                      (8, ("29/17", "134.56", "131.81", "17.24%", "25.46%")),
                      (9, ("0.04990", "0.05088", "0.05139", "139", "134", "135"))]:
        require(all(s in compact(texts[j-1]) for s in tokens), f"Notes details p.{j}")


def rgb(p):
    return p.get_pixmap(dpi=144, alpha=False, colorspace=fitz.csRGB)


def inspect(folder, compare=None, render=None):
    notes = "ctexart" in read(folder/"main.tex")
    check_build(folder, notes)
    if render:
        render.mkdir(parents=True, exist_ok=True)
    path = folder/"main.pdf"
    hashes, tags, fonts, links = [], [], set(), 0
    with fitz.open(path) as doc:
        require(len(doc) == (9 if notes else 5) and not doc.needs_pass, "Page count or encryption")
        texts = [p.get_text() for p in doc]
        for j, t in enumerate(texts, 1):
            require(len(compact(t)) >= 600 and not re.search(r"\?\?|\ufffd|(?:TODO|FIXME)\b", t),
                    f"Text integrity p.{j}")
        (chinese if notes else english)(folder, doc, texts)
        for p in doc:
            x, y = (595.28, 841.89) if notes else (612, 792)
            require(abs(p.rect.width-x) < .2 and abs(p.rect.height-y) < .2, "Page size")
            require(not p.get_images() and not list(p.widgets()), "Raster object or form field")
            targets = p.get_links()
            for link in targets:
                require(link.get("page") in range(len(doc)), f"Broken link {link}")
                links += 1
            for ref, _, kind, *_ in p.get_fonts():
                require(kind != "Type3" and doc.extract_font(ref)[3], f"Missing or bitmap font {ref}")
                fonts.add(ref)
            body = Counter()
            spans = [s for b in p.get_text("dict")["blocks"] for line in b.get("lines", [])
                     for s in line["spans"]]
            for s in spans:
                left, top, right, bottom = s["bbox"]
                if notes:
                    inside = left >= 58 and top >= 26 and right <= 544 and bottom <= 811
                    if 58 < top < 785:
                        inside &= bottom <= 778
                else:
                    inside = left >= 45 and top >= 43 and right <= 567 and bottom <= 728
                    if 9.7 < s["size"] < 10.2 and len(s["text"]) > 15:
                        body[left > 306] += 1
                    tag = re.fullmatch(r"\((\d+)\)", s["text"].strip())
                    if tag and min(abs(right-x) for x in (300.7, 563.7)) < .5:
                        pt = fitz.Point(right-4, (top+bottom)/2)
                        if not any(pt in link["from"] for link in targets):
                            tags.append(int(tag.group(1)))
                require(inside, f"Outside margins on p.{p.number+1}: {s['text']}")
            if not notes:
                require(min(body[True], body[False]) >= 5, f"Expected two columns on p.{p.number+1}")
            pix = rgb(p)
            hashes.append(sha256(pix.samples).hexdigest())
            if render:
                pix.save(render/f"page-{p.number+1:02}.png")
        if not notes:
            require(sorted(tags) == list(range(1, 24)) and links, f"Equation tags {tags}")
        if compare:
            with fitz.open(compare) as other:
                require(hashes == [sha256(rgb(p).samples).hexdigest() for p in other], "Changed page images")
        receipt = dict(pages=len(doc), pdf_sha256=sha256(path.read_bytes()).hexdigest(),
                       page_sha256_rgb_144dpi=hashes, bookmarks=len(doc.get_toc()),
                       embedded_fonts=len(fonts), links=links, pymupdf=fitz.VersionBind,
                       comparison="all pages match" if compare else None)
        if not notes:
            receipt.update(equations=len(tags), figures=3, tables=1, checked_rows=4, references=11)
        return receipt


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("--compare", type=Path)
    parser.add_argument("--render", type=Path)
    parser.add_argument("--save", type=Path)
    a = parser.parse_args()
    report = json.dumps(inspect(a.folder, a.compare, a.render), indent=2)
    if a.save:
        a.save.write_text(report+"\n", encoding="utf8")
    print(report)
