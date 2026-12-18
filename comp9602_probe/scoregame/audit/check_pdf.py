"""Audit the submitted numbers, compiled pages and cross-references.

Run after compiling report and notes with latexmk. Only PyMuPDF is needed.
Use --tex for another clean build, --compare for a second set of PDFs.
"""

from argparse import ArgumentParser
import csv
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path
import re

import fitz


HOME = Path(__file__).resolve().parents[1]
KEYS = (
    "cavraro bhela dai harman skanda gm cs ghosh tang ghazi course yu pav topo".split()
)
WARN = re.compile(
    r"^!|Overfull \\[hv]box|Underfull \\[hv]box|Missing character|"
    r"Warning[:\s-]|undefined (references|citations)|^Error|There (?:was|were) \d+ error",
    re.M,
)


def require(ok, note):
    if not ok:
        raise ValueError(note)


def read(path):
    return path.read_text(encoding="utf8", errors="replace")


def table(path):
    with path.open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f))


def check_sources(tex):
    for kind in ("report", "notes"):
        folder = tex / kind
        for ext in ("log", "blg") if kind == "report" else ("log",):
            log = read(folder / ("main." + ext))
            require("Output written" in log or ext == "blg", "Incomplete TeX log")
            require(not WARN.search(log), f"Check {kind}/main.{ext}")
    require(
        read(tex / "report" / "numbers.tex") == read(tex / "notes" / "numbers.tex"),
        "Data macros differ",
    )
    main = read(tex / "report" / "main.tex")
    require(
        r"\documentclass[conference,10pt,letterpaper]{IEEEtran}" in main,
        "IEEE format not found",
    )
    aux = read(tex / "report" / "main.aux")
    labels = re.findall(r"\\newlabel\{(eq|fig|tab):[^}]+\}\{\{([^}]+)\}", aux)
    for label, names in (
        ("eq", list(map(str, range(1, 18)))),
        ("fig", ["1", "2"]),
        ("tab", ["I"]),
    ):
        require(
            sorted(a for k, a in labels if k == label) == sorted(names),
            f"{label} labels",
        )
    require(
        re.findall(r"\\bibcite\{([^}]+)\}\{(\d+)\}", aux)
        == [(a, str(i)) for i, a in enumerate(KEYS, 1)],
        "Bibliography ordering",
    )
    require(
        {
            key
            for group in re.findall(r"\\citation\{([^}]+)\}", aux)
            for key in group.split(",")
        }
        == set(KEYS),
        "Citation keys",
    )
    require(
        re.findall(r"\\bibitem\{([^}]+)\}", read(tex / "report" / "main.bbl")) == KEYS,
        "BibTeX item order",
    )


def render_hash(page):
    return sha256(page.get_pixmap(dpi=144, alpha=False).samples).hexdigest()


def pages(kind, pdf, compare=None):
    en = kind == "report"
    texts, shapes, fonts, hashes, equations = [], [], {}, [], []
    links = 0
    with fitz.open(pdf) as doc:
        require(not doc.is_repaired and not doc.needs_pass, f"{kind} load")
        require(len(doc) == (5 if en else 16), f"{kind} page count")
        sections = [row for row in doc.get_toc() if row[0] == 1]
        if en:
            require(
                [row[1] for row in sections]
                == [
                    "Introduction",
                    "Related Work",
                    "A Design for an Unknown Cost Rule",
                    "A Sharp Guarantee from Two Prices",
                    "Computing the Best Instance-Specific Factor",
                    "Evaluation",
                    "Conclusion",
                    "References",
                ],
                "Paper sections",
            )
        else:
            require(
                len(sections) == len(doc)
                and all(
                    title.startswith(f"{i:02d} ") and page == i
                    for i, (_, title, page) in enumerate(sections, 1)
                ),
                "Chinese bookmarks",
            )
        for i, p in enumerate(doc, 1):
            text = p.get_text()
            require(len(text) > (2400 if en else 600), f"{kind} p{i} nearly empty")
            require(
                "??" not in text and "\ufffd" not in text and "TODO" not in text,
                f"{kind} p{i} unresolved content",
            )
            texts.append(text)
            margin = 38 if en else 26
            rect = p.rect
            box = fitz.Rect(margin, margin, rect.width - margin, rect.height - margin)
            require(
                all(box.contains(fitz.Rect(b[:4])) for b in p.get_text("blocks")),
                f"{kind} p{i} text margin",
            )
            for link in p.get_links():
                require(0 <= link.get("page", -1) < len(doc), f"{kind} link target")
                links += 1
            if any(x[2] == 0 for x in p.get_xobjects()):
                shapes.append(i)
            for ref, ext, tp, name, *_ in p.get_fonts(full=True):
                if ref not in fonts:
                    require(
                        tp != "Type3"
                        and ext != "n/a"
                        and bool(doc.extract_font(ref)[-1]),
                        f"{kind} p{i} font {name}",
                    )
                    fonts[ref] = tp
            if en:
                for word in p.get_text("words"):
                    if min(abs(word[2] - x) for x in (301, 564)) < 1.1 and re.fullmatch(
                        r"\(\d+\)", word[4]
                    ):
                        equations.append(word[4])
            hashes.append(render_hash(p))
        if en:
            body = sum(
                len(s["text"])
                for pg in doc
                for b in pg.get_text("dict")["blocks"]
                for row in b.get("lines", [])
                for s in row["spans"]
                if 9.70 < s["size"] < 10.3 and "Rom" in s["font"]
            )
            require(body > 8500, "Unexpected body text size")
            require(links >= 20, "Paper links")
            require(
                {f"({i})" for i in range(1, 18)} <= set(equations),
                "Equation tags on pages",
            )
            require(
                re.findall(r"(?m)^\[(\d+)\] ", texts[-1])
                == list(map(str, range(1, len(KEYS) + 1))),
                "Printed bibliography",
            )
        require(shapes == ([1, 5] if en else [1, 12, 13]), f"{kind} figure pages")
        if compare:
            with fitz.open(compare) as other:
                require(
                    len(other) == len(doc)
                    and all(
                        render_hash(page) == hashes[i] for i, page in enumerate(other)
                    ),
                    f"{kind} differs at 144 dpi",
                )
    return texts, dict(
        pages=len(texts),
        file_sha256=sha256(pdf.read_bytes()).hexdigest(),
        figures_on=shapes,
        embedded_fonts=len(fonts),
        links=links,
        page_sha256_at_144dpi=hashes,
    )


def check_numbers(en, zh, src):
    rows = table(src / "summary.csv")
    scores = table(src / "performance.csv")
    w = json.loads(read(src / "witnesses.json"))
    quick = json.loads(read(src / "screen.json"))
    runs = {(r["case"], r["rule"]): r for r in rows}
    worst = {(r["case"], r["method"]): r["worst_high"] for r in scores}
    require(len(runs) == len(rows) == 16 and len(scores) == 70, "Missing rows")
    gap = max(float(r["gap"]) for r in rows)
    error = max(float(r["error"]) for r in rows)
    require(
        gap < 2e-8
        and error < 5e-8
        and all(abs(float(r["raw_min"]) - 1) < 1e-9 for r in rows),
        "Recheck accuracy claims",
    )
    require(
        "Assistance." in en[-1] and "OpenAI Codex" in en[-1], "Assistance statement"
    )
    for method in ("equal", "total", "peak", "formula", "tuned", "ends", "joint"):
        pair = "\n".join(
            f"{float(worst[n, method]):.5f}" for n in ("homes10", "stress")
        )
        require(pair in en[-1] and pair in zh[11], f"Cost table {method}")
    for key in ("equal", "joint", "peak"):
        extra = f"{100 * (float(worst['homes10', key]) - 1):.2f}%"
        require(extra in en[0], f"Introduction {extra}")
    for k in range(1, 5):
        entries = [runs[name, f"k{k}"] for name in ("homes10", "stress")]
        fields = [str(k)] + [
            t for row in entries for t in (f"{float(row['upper']):.5f}", row["steps"])
        ]
        require("\n".join(fields) in zh[12], f"Calibration table row {k}")
        require(fields[1] in en[3], f"Paper benchmark {k}")
    for r in scores:
        if r["method"] == "joint" and r["case"] == "homes10":
            require(f"{float(r['prefix_high']):.5f}" in en[3], "Joint prefix")
    for line in table(src / "signals.csv"):
        x = float(line["signal"])
        if line["case"] == "homes10" and x:
            require(f"{abs(x):.5f}" in zh[11], "Ten-home signal matrix")
    counts = {}
    for name, checks in zip(
        ("homes6", "homes10", "stress"), (3, 105, 105), strict=True
    ):
        sample = [r for r in rows if r["case"] == name]
        require(all(int(r["comparisons"]) == checks for r in sample), "Box count")
        full = sum(int(r["steps"]) for r in sample if r["rule"] != "ends")
        steps = quick[name]["steps"]
        low, high = map(Q, quick[name]["interval"])
        require(0 < low <= high and high / low - 1 < Q(2, 10**8), "Shortcut gap")
        require(str(full) in en[-1] and str(full) in zh[15], f"Full steps {name}")
        if name != "homes6":
            require(
                str(steps) in en[-1] and str(steps) in zh[15], f"Screen steps {name}"
            )
        counts[name] = [full, steps, w[name]["reference"]["single"]["steps"]]
    require(
        counts
        == {"homes6": [87, 0, 6], "homes10": [5396, 241, 12], "stress": [595, 734, 11]},
        "Update paper counts",
    )
    require(
        "405" in en[-1] and "405" in zh[15] and "5232" in zh[15],
        "Direct total comparison",
    )
    return dict(
        calls=len(rows),
        worst_interval_gap=gap,
        largest_box_discrepancy=error,
        steps_full_screen_single=counts,
    )


def audit(tex, src, compare):
    check_sources(tex)
    pdfs, txt = {}, {}
    for kind in ("report", "notes"):
        pdf = Path(kind) / "main.pdf"
        txt[kind], pdfs[kind] = pages(
            kind, tex / pdf, compare / pdf if compare else None
        )
    return dict(
        checked=check_numbers(txt["report"], txt["notes"], src),
        same_render=bool(compare) if compare else None,
        documents=pdfs,
    )


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("--tex", type=Path, default=HOME)
    ap.add_argument("--results", type=Path, default=HOME / "results")
    ap.add_argument("--compare", type=Path)
    ap.add_argument("--json", type=Path)
    args = ap.parse_args()
    ans = audit(args.tex, args.results, args.compare)
    if args.json:
        args.json.write_text(
            json.dumps(ans, indent=2) + "\n", encoding="utf8", newline="\n"
        )
    print(ans["checked"])
    for kind, entry in ans["documents"].items():
        print(
            kind,
            entry["pages"],
            "pages",
            entry["embedded_fonts"],
            "embedded fonts",
            "figures on",
            entry["figures_on"],
        )
