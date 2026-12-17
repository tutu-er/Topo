"""Audit the two shared-line documents, with optional rendered-page comparison."""
from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
import re

import fitz

from joint.check_pdf import read, compact, require, rgb


def build(folder, notes):
    log = read(folder/"main.log")
    diagnostics = re.findall(r"^.*(?:Overfull|Underfull|Warning:|Missing character|LaTeX Error|"
                             r"undefined references|multiply defined|Rerun to get|^! ).*$", log, re.M)
    require(not diagnostics, f"Build diagnostics: {diagnostics}")
    if notes:
        require("XeTeX" in log and "ctexart" in log, "XeLaTeX and ctexart")
        return
    for s in ("Document Class: IEEEtran", "This is a 10 point document.", "Conference Paper"):
        require(s in log, s)
    require(not re.search(r"Warning--|error message|I couldn't open", read(folder/"main.blg")), "BibTeX")
    aux = read(folder/"main.aux")
    keys = re.findall(r"@\w+\{([^,]+),", read(folder/"references.bib"))
    cites = [k for group in re.findall(r"\\citation\{([^}]+)\}", aux) for k in group.split(",")]
    refs = re.findall(r"\\bibcite\{([^}]+)\}\{(\d+)\}", aux)
    require(len(keys) == len(set(keys)) == 10 and set(keys) == set(cites), "Cited works")
    require(refs == [(k, str(i)) for i, k in enumerate(dict.fromkeys(cites), 1)], "Citation order")
    labels = re.findall(r"\\newlabel\{([^}]+)\}\{\{([^}]+)\}", aux)
    require(len(set(k for k, v in labels)) == len(labels), "Duplicate reference labels")
    for kind, seq in (("eq", range(1, 15)), ("fig", range(1, 5)), ("tab", ["I"])):
        ids = [v for k, v in labels if k.startswith(kind+":")]
        require(ids == list(map(str, seq)), f"Check {kind} sequence")


def content(folder, doc, notes, texts):
    macro = read(folder/"generated.tex")
    text = "\n".join(texts)
    raw = compact(text)
    tables = [("Replays", 6)]
    if notes:
        sources = [s for s in re.findall(r"\\input\{([^}]+)\}", read(folder/"main.tex")) if s != "generated"]
        toc = doc.get_toc()
        require(len(sources) == len(toc) == 11, "One bookmark per topic")
        for i, (s, t, line) in enumerate(zip(sources, texts, toc, strict=True), 1):
            title = re.search(r"\\parttitle\{(\d+)\}\{([^}]+)\}", read(folder/(s+".tex")))
            value = " ".join(title.groups()).replace(r"\%", "%")
            require(line == [1, value, i] and i == int(title.group(1)), f"Bookmark {i}")
            require(compact(value) in compact(t) and compact(t).endswith(f"配套英文报告共五页{i}"),
                    f"Title or footer p.{i}")
        tables.append(("Plans", 5))
        markers = [("六户", "14.4", "158.4", "230.4", "388.8"), ("0.00015", "4,083"),
                   ("线性松弛", "整数", "KL"), ("39.6", "三侧支", "118.8", "158.4"),
                   ("HiGHS", "24个", "3个不可行"), ("时间的影子价格", "380.4", "151.2"),
                   ("4,083", "4,080", "补集"), ("4.961%", "3.994%", "7,017", "2,083"),
                   ("2,507", "16.25", "299", "1,769", "770"), ("455,732", "8,709", "7,200"),
                   ("13/12", "29/17", "17.24%", "25.46%", "29.41%", "27.46%")]
    else:
        for k in ("title", "author"):
            require(doc.metadata[k] and doc.metadata[k] in " ".join(texts[0].split()), f"Missing {k}")
        sections = [(s[1], s[2]) for s in doc.get_toc() if s[0] == 1]
        require(sections == [("Introduction", 1), ("Related Work", 1), ("Model", 2),
                             ("Algorithm", 3), ("Evaluation", 4), ("Conclusion", 5), ("References", 5)],
                f"Report structure {sections}")
        require(re.findall(r"^Fig\. (\d+)\.", text, re.M) == ["1", "2", "3", "4"], "Figure captions")
        require(re.findall(r"^TABLE ([IV]+)$", text, re.M) == ["I"], "Tables")
        require(re.findall(r"\[(\d+)\]", texts[-1].split("REFERENCES")[-1]) == list(map(str, range(1, 11))),
                "Numbered references")
        markers = [("Abstract", "4,083", "118.8", "158.4", "388.8", "230.4"),
                   ("0.00015", "192", "15.6", "Gaussian", "Kullback"),
                   ("private", "two-variable", "sensitivity", "8.4"),
                   ("8,709", "7,200", "3.994%", "4.961%", "384", "8,333,403", "4,080"),
                   ("TABLEI", "Simplex", "2,507", "3,582.21", "16.25", "6.31%",
                    "1,769", "770", "AIassistance")]
    for page, (items, t) in enumerate(zip(markers, texts, strict=True), 1):
        for w in items:
            require(compact(w) in compact(t), f"Missing on page {page}: {w}")
    macro = macro.replace("{,}", ",")
    for name, size in tables:
        rows = macro.split("\\"+name+"}{", 1)[1].split("}", 1)[0].split(r"\\")
        cells = [compact(r).replace("&", "").replace("$", "") for r in rows if r.strip()]
        require(len(cells) == size and all(row in raw for row in cells), f"Data table {name}")
    values = dict(re.findall(r"\\newcommand\{\\(\w+)\}\{([^{}$]+)\}", macro))
    names = ["Cost", "Cheap", "Extra", "Basic", "FastCap", "CycleRate", "OneErr", "ZeroErr",
             "FailCount", "MinSlack", "SlowErr", "RobustN", "PointN"]
    names += ["Sufficient", "BinaryMin", "CycleChecks"] if notes else ["ScoreCap"]
    require(all(values[k].replace(r"\%", "%") in raw for k in names), "Generated values missing")
    pdfs = [f for f in re.findall(r"\\includegraphics(?:\[[^\]]*\])?\{([^}]+)\}",
             "\n".join(read(p) for p in folder.glob("*.tex")))]
    require(len(pdfs) == len(set(pdfs)) == (5 if notes else 4), "Wrong number of figure inputs")
    for fig in pdfs:
        require((folder/(fig+".pdf")).is_file(), f"Missing figure {fig}")


def inspect(folder, compare=None, render=None):
    notes = "ctexart" in read(folder/"main.tex")
    build(folder, notes)
    if render:
        render.mkdir(parents=True, exist_ok=True)
    path = folder/"main.pdf"
    hashes, tags, fonts, links = [], [], set(), 0
    with fitz.open(path) as doc:
        require(len(doc) == (11 if notes else 5) and not doc.needs_pass, "Page count or encryption")
        texts = [p.get_text() for p in doc]
        for j, t in enumerate(texts, 1):
            require(len(compact(t)) >= 600 and not re.search(r"\?\?|\ufffd|(?:TODO|FIXME)\b", t),
                    f"Text integrity p.{j}")
        content(folder, doc, notes, texts)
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
            require(sorted(tags) == list(range(1, 15)) and links, f"Equation tags {tags}")
        if compare:
            with fitz.open(compare) as other:
                require(hashes == [sha256(rgb(p).samples).hexdigest() for p in other], "Changed page images")
        receipt = dict(pages=len(doc), pdf_sha256=sha256(path.read_bytes()).hexdigest(),
                       page_sha256_rgb_144dpi=hashes, bookmarks=len(doc.get_toc()),
                       embedded_fonts=len(fonts), links=links, pymupdf=fitz.VersionBind,
                       comparison="all pages match" if compare else None)
        if not notes:
            receipt.update(equations=len(tags), figures=4, tables=1, checked_rows=6, references=10)
        else:
            receipt.update(figures=5, checked_rows=11)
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
