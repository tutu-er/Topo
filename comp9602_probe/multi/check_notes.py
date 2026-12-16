"""Audit the Chinese mathematical companion and optionally compare a fresh XeLaTeX build."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import re

import fitz

from check_pdf import page_hash, read, require


def compact(text):
    return re.sub(r"\s+", "", text)


def inspect(directory, compare=None, render=None):
    issues = re.findall(r"^.*(?:Overfull|Underfull|Warning:|Missing character|LaTeX Error|"
                        r"undefined references|multiply defined|Rerun to get).*$",
                        read(directory/"main.log"), re.M)
    require(not issues, f"Compilation issues: {issues}")
    tex = read(directory/"main.tex")
    sections = re.findall(r"\\input\{([^}]+)\}", tex)
    require(len(sections) == 15, "Incorrect document structure")
    if render:
        render.mkdir(parents=True, exist_ok=True)
    path = directory/"main.pdf"
    with fitz.open(path) as doc:
        require(len(doc) == len(sections) and not doc.needs_pass, "Expected 15 readable pages")
        toc = doc.get_toc()
        require(len(toc) == len(sections), "Expected 15 bookmarks")
        hashes, fonts, texts = [], set(), []
        for j, (p, item, name) in enumerate(zip(doc, toc, sections, strict=True), 1):
            source = read(directory/(name+".tex"))
            title = re.search(r"\\parttitle\{(\d+)\}\{([^}]+)\}", source)
            expected = " ".join(title.groups())
            require(item == [1, expected, j] and int(title.group(1)) == j, f"Bookmark {j}")
            require(abs(p.rect.width-595.28) < .2 and abs(p.rect.height-841.89) < .2, "A4 geometry")
            require(not p.get_images() and not list(p.widgets()), "Nonvector figure or form content")
            for ref, _, kind, *_ in p.get_fonts():
                require(kind != "Type3" and doc.extract_font(ref)[3], "Unembedded font")
                fonts.add(ref)
            t = compact(p.get_text())
            require(compact(expected) in t and t.endswith(f"课程提交文件为英文五页报告{j}"),
                    f"Wrong page title or incomplete footer on page {j}")
            require(not re.search(r"\?\?|\ufffd|TODO|FIXME", t) and len(t) >= 590, "Damaged page")
            texts.append(t)
            for block in p.get_text("dict")["blocks"]:
                for line in block.get("lines", []):
                    for span in line["spans"]:
                        l, top, r, bottom = span["bbox"]
                        require(l > 58 and top > 26 and r < 544 and bottom < 811,
                                f"Outside margins: {j} {span['text']}")
                        if top > 58 and top < 785:
                            require(bottom < 781, f"Body and footer too close on page {j}")
            hashes.append(page_hash(p))
            if render:
                p.get_pixmap(dpi=144, alpha=False).save(render/f"page-{j:02}.png")
        for page, checks in [(2, ["1101162148169.2", "224240096172.8", "0.3697", "0.5833"]),
                             (11, ["32.2%", "3.3%", "171.6", "159.6"]),
                             (12, ["60.8%", "62.6%", "2,146"]),
                             (13, ["4.52%", "1.00209", "18+4", "48G"]),
                             (14, ["4.39%", "1.00013", "1.00005", "3119", "3393", "8345",
                                   "3351", "8249", "3182", "7798", "7630", "4.22%"]),
                             (15, ["3,868114,121", "2,86195,130", "997611,997", "1,015211,983",
                                   "12,885", "12,806", "1,789", "40.8"])]:
            require(all(x in texts[page-1] for x in checks), f"Check figures on page {page}")
        if compare:
            with fitz.open(compare) as other:
                require(hashes == [page_hash(p) for p in other], "Pages differ from the delivery")
        return dict(pages=len(doc), pdf_sha256=sha256(path.read_bytes()).hexdigest(),
                    page_sha256_rgb_144dpi=hashes, bookmarks=len(toc), embedded_fonts=len(fonts),
                    comparison="all pages match" if compare else None, pymupdf=fitz.VersionBind)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("notes", nargs="?", type=Path, default=Path(__file__).resolve().parent/"notes")
    ap.add_argument("--compare", type=Path, help="test render equivalence to this PDF")
    ap.add_argument("--render", type=Path, help="also save all pages as PNG for visual inspection")
    args = ap.parse_args()
    print(json.dumps(inspect(args.notes, args.compare, args.render), indent=2))
