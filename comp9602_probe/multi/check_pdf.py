"""Inspect this report's final LaTeX records and compiled PDF with PyMuPDF."""
import argparse
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
import re

import fitz


def require(test, msg):
    if not test:
        raise ValueError(msg)


def read(path):
    return path.read_text(encoding="utf8", errors="replace")


def check_tex(directory):
    log = read(directory / "main.log")
    aux = read(directory / "main.aux")
    bib = read(directory / "references.bib")
    blg = read(directory / "main.blg")
    for pattern in ("Document Class: IEEEtran", "This is a 10 point document.", "Conference Paper"):
        require(pattern in log, "Missing class information " + pattern)
    issues = re.findall(r"^.*(?:Overfull|Underfull|Warning:|Missing character|LaTeX Error|"
                        r"undefined references|multiply defined|Rerun to get).*$", log, re.M)
    require(not issues, f"LaTeX warnings or errors: {issues}")
    require(not re.search(r"Warning--|error message|I couldn't open", blg), "BibTeX issue")
    entries = re.findall(r"@\w+\{([^,]+),", bib)
    citations = re.findall(r"\\citation\{([^}]+)\}", aux)
    refs = re.findall(r"\\bibcite\{([^}]+)\}\{(\d+)\}", aux)
    require(len(entries) == len(set(entries)) == 11 and set(entries) == set(citations), "Bibliography keys")
    require(refs == [(k, str(i)) for i, k in enumerate(dict.fromkeys(citations), 1)], "Citation order")
    labels = re.findall(r"\\newlabel\{([^}]+)\}\{\{([^}]+)\}", aux)
    require(len(set(k for k, v in labels)) == len(labels), "Duplicate labels")
    for kind, numbers in (("eq", range(1, 11)), ("fig", range(1, 5)), ("tab", ["I", "II"])):
        require([v for k, v in labels if k.startswith(kind + ":")] == list(map(str, numbers)),
                f"Check {kind} numbering")


def check_tables(directory, texts):
    macros = read(directory / "generated.tex")
    total = 0
    for name, page, n in (("Timing", 4, 4), ("Replay", 5, 8)):
        source = macros.split("\\" + name + "Rows}{", 1)[1].split("}", 1)[0]
        rows = [x.strip() for x in source.split(r"\\") if x.strip()]
        require(len(rows) == n, "Unexpected table length")
        lines = texts[page - 1].splitlines()
        for row in rows:
            fields = [x.strip() for x in row.split("&") if x.strip()]
            require(any(lines[i:i+len(fields)] == fields for i in range(len(lines))),
                    f"Table row missing from page {page}: {fields}")
            total += 1
    return total


def page_hash(p):
    """Determine visual equivalence without assuming identical build timestamps."""
    return sha256(p.get_pixmap(matrix=fitz.Matrix(2, 2), alpha=False).samples).hexdigest()


def inspect(directory, compare=None, render=None):
    check_tex(directory)
    if render:
        render.mkdir(parents=True, exist_ok=True)
    path = directory / "main.pdf"
    with fitz.open(path) as doc:
        require(len(doc) == 5 and not doc.needs_pass, "Expected five accessible pages")
        texts = [p.get_text() for p in doc]
        text = "\n".join(texts)
        require(not re.search(r"\?\?|\ufffd|(?:TODO|FIXME)\b", text), "Broken text or unresolved references")
        for field in ("title", "author"):
            require(doc.metadata[field] and doc.metadata[field] in " ".join(texts[0].split()),
                    f"Invalid PDF {field}")
        require("AI assistance" in texts[-1] and "REFERENCES" in texts[-1], "Missing end matter")
        require(re.findall(r"\[(\d+)\]", texts[-1].split("REFERENCES")[-1]) == list(map(str, range(1, 12))),
                "Unnumbered or incomplete references")
        require(re.findall(r"^Fig\. (\d+)\.", text, re.M) == ["1", "2", "3", "4"], "Missing figure captions")
        require("4.52%" in texts[0] and all(k in texts[-1] for k in ("2.70%", "4.52%", "1.00209", "3,393", "8,345")),
                "Finite-sample statements absent")
        nrows = check_tables(directory, texts)
        fonts, tags, links = set(), [], 0
        hashes = []
        for page in doc:
            require((page.rect.width, page.rect.height) == (612, 792), "Page size")
            require(not page.get_images(), "Expected vector figures throughout")
            require(not list(page.widgets()), "Unexpected form content")
            destinations = page.get_links()
            for item in destinations:
                require(item.get("page") in range(5), f"Unresolved destination: {item}")
                links += 1
            for ref, _, typ, *_ in page.get_fonts():
                require(typ != "Type3" and doc.extract_font(ref)[3], "Missing or bitmap font")
                fonts.add(ref)
            spans = [s for b in page.get_text("dict")["blocks"]
                     for l in b.get("lines", []) for s in l["spans"]]
            body = Counter()
            for s in spans:
                left, top, right, bottom = s["bbox"]
                require(left >= 45 and top >= 43 and right <= 567 and bottom <= 728,
                        f"Text outside expected margins on page {page.number + 1}: {s['text']}")
                if 9.7 < s["size"] < 10.2 and len(s["text"]) > 15:
                    body[left > 306] += 1
                if min(abs(right - x) for x in (300.7, 563.7)) < .5:
                    tag = re.fullmatch(r"\((\d+)\)", s["text"].strip())
                    # A linked inline reference can be the final word
                    # of a line flush with the equation-number margin.
                    centre = fitz.Point(right-4., (top+bottom)*.5)
                    if tag and not any(centre in link["from"] for link in destinations):
                        tags.append(int(tag.group(1)))
            require(min(body[False], body[True]) >= 5, f"Check columns on page {page.number+1}")
            hashes.append(page_hash(page))
            if render:
                page.get_pixmap(dpi=144, alpha=False).save(render / f"page-{page.number+1}.png")
        require(sorted(tags) == list(range(1, 11)), f"Display numbers {tags}")
        require(links > 0, "No internal links")
        if compare:
            with fitz.open(compare) as other:
                require(hashes == [page_hash(p) for p in other], "Page images differ from supplied PDF")
        return dict(pages=len(doc), pdf_sha256=sha256(path.read_bytes()).hexdigest(),
                    page_sha256_rgb_144dpi=hashes, equations=len(tags), figures=4, tables=2,
                    checked_rows=nrows, references=11, embedded_fonts=len(fonts), links=links,
                    comparison="all pages match" if compare else None, pymupdf=fitz.VersionBind)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("report", nargs="?", type=Path, default=Path(__file__).resolve().parent / "report")
    ap.add_argument("--compare", type=Path, help="test render equivalence to this PDF")
    ap.add_argument("--render", type=Path, help="also save all pages as PNG for visual inspection")
    args = ap.parse_args()
    print(json.dumps(inspect(args.report, args.compare, args.render), indent=2))
