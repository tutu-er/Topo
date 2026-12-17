"""Audit the two shared-line documents, with optional rendered-page comparison."""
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


def rgb(p):
    return p.get_pixmap(dpi=144, alpha=False, colorspace=fitz.csRGB)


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
    require(len(keys) == len(set(keys)) == 9 and set(keys) == set(cites), "Cited works")
    require(refs == [(k, str(i)) for i, k in enumerate(dict.fromkeys(cites), 1)], "Citation order")
    labels = re.findall(r"\\newlabel\{([^}]+)\}\{\{([^}]+)\}", aux)
    require(len(set(k for k, v in labels)) == len(labels), "Duplicate reference labels")
    for kind, seq in (("eq", range(1, 20)), ("fig", range(1, 5)), ("tab", ["I"])):
        ids = [v for k, v in labels if k.startswith(kind+":")]
        require(ids == list(map(str, seq)), f"Check {kind} sequence")


def content(folder, doc, notes, texts):
    macro = read(folder/"generated.tex")
    text = "\n".join(texts)
    raw = compact(text)
    if notes:
        sources = [s for s in re.findall(r"\\input\{([^}]+)\}", read(folder/"main.tex")) if s != "generated"]
        toc = doc.get_toc()
        require(len(sources) == len(toc) == 6, "One bookmark per topic")
        for i, (s, t, line) in enumerate(zip(sources, texts, toc, strict=True), 1):
            title = re.search(r"\\parttitle\{(\d+)\}\{([^}]+)\}", read(folder/(s+".tex")))
            value = " ".join(title.groups()).replace(r"\%", "%")
            require(line == [1, value, i] and i == int(title.group(1)), f"Bookmark {i}")
            require(compact(value) in compact(t) and compact(t).endswith(f"配套英文报告共五页{i}"),
                    f"Title or footer p.{i}")
        markers = [("正交", "功率平方", "3.599", "阈值", "3.425"),
                   ("0.00015", "主干", "固定比例", "完全相同"),
                   ("判别", "标准差", "概率", "半正定", "无需整数排程"),
                   ("2.447", "3.091", "0.052586", "0.143585", "3.766", "0.167"),
                   ("最小二乘", "3.27", "14", "0.035987832384", "0.035987837930"),
                   ("192", "28", "5,000", "3.70%", "5.639", "3.667")]
    else:
        for k in ("title", "author"):
            require(doc.metadata[k] and doc.metadata[k] in " ".join(texts[0].split()), f"Missing {k}")
        sections = [(s[1], s[2]) for s in doc.get_toc() if s[0] == 1]
        require(sections == [("Introduction", 1), ("Related Work", 1), ("Model", 2),
                             ("Algorithm", 3), ("Evaluation", 4), ("Conclusion", 5), ("References", 5)],
                f"Report structure {sections}")
        require(re.findall(r"^Fig\. (\d+)\.", text, re.M) == ["1", "2", "3", "4"], "Figure captions")
        require(re.findall(r"^TABLE ([IV]+)$", text, re.M) == ["I"], "Tables")
        require(re.findall(r"\[(\d+)\]", texts[-1].split("REFERENCES")[-1]) == list(map(str, range(1, 10))),
                "Numbered references")
        markers = [("Abstract", "3.599%", "6.901%", "7.14%", "3.70%", "RELATEDWORK"),
                   ("0.00015", "200kVA", "Frobenius", "threshold"),
                   ("KKT", "disk", "handcheck", "LP", "eigenvalue", "residuals"),
                   ("TABLEI", "192", "4.399", "4.818", "1.00771", "1.02196",
                    "3.091", "1.803", "0.052586", "0.143585", "3.766%", "0.167"),
                   ("HiGHS", "0.035987832384", "0.035987837930", "Clarabel",
                    "1,800", "5,000", "5.639", "3.667", "OpenAICodex")]
    for page, (items, t) in enumerate(zip(markers, texts, strict=True), 1):
        for w in items:
            require(compact(w) in compact(t), f"Missing on page {page}: {w}")
    table = macro.split(r"\ResultRows}{",1)[1].split("\n}",1)[0]
    table = re.sub(r"\\textbf\{([^}]+)\}",r"\1",table)
    cells = [compact(t).replace("&","").replace("$","") for t in table.split(r"\\") if t.strip()]
    require(len(cells)==4 and all(t in raw.replace("−","-") for t in cells),"Result rows")
    values = dict(re.findall(r"\\newcommand\{\\(\w+)\}\{([^{}$]+)\}",macro))
    fields = ("BaseRisk","JointRisk","MidRisk","ShiftRisk","BaseMean","JointMean",
              "LargeLo","LargeHi","BaseWorst","JointWorst","LowerVal","UpperVal",
              "BaseCounts","JointCounts","AngleBase","AngleSlope","VLow","VHigh",
              "FlatMargin","BackMargin","BestTerms","FrozenRisk","ExtraGain")
    for k in fields:
        require(compact(values[k]) in raw,f"Missing generated field {k}")
    names = re.findall(r"\\includegraphics(?:\[[^\]]*\])?\{([^}]+)\}",
                       "\n".join(read(p) for p in folder.glob("*.tex")))
    require(len(names)==len(set(names))==(5 if notes else 4),"Wrong number of figures")
    for name in names:
        require((folder/name).is_file(),f"Missing {name}")


def inspect(folder, compare=None, render=None):
    notes = "ctexart" in read(folder/"main.tex")
    build(folder, notes)
    if render:
        render.mkdir(parents=True, exist_ok=True)
    path = folder/"main.pdf"
    hashes, tags, fonts, links = [], [], set(), 0
    with fitz.open(path) as doc:
        require(len(doc) == (6 if notes else 5) and not doc.needs_pass, "Page count or encryption")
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
            require(sorted(tags) == list(range(1, 20)) and links, f"Equation tags {tags}")
        if compare:
            with fitz.open(compare) as other:
                require(hashes == [sha256(rgb(p).samples).hexdigest() for p in other], "Changed page images")
        receipt = dict(pages=len(doc), pdf_sha256=sha256(path.read_bytes()).hexdigest(),
                       page_sha256_rgb_144dpi=hashes, bookmarks=len(doc.get_toc()),
                       embedded_fonts=len(fonts), links=links, pymupdf=fitz.VersionBind,
                       comparison="all pages match" if compare else None)
        if not notes:
            receipt.update(equations=len(tags), figures=4, tables=1, checked_rows=4, references=9)
        else:
            receipt.update(figures=5, tables=1, checked_rows=4)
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
