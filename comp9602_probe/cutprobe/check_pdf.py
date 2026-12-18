"""Audit both robust subset identification documents, with optional rendered-page comparison."""

from argparse import ArgumentParser
from collections import Counter
from csv import DictReader
from fractions import Fraction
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
    log = read(folder / "main.log")
    diagnostics = re.findall(
        r"^.*(?:Overfull|Underfull|Warning:|Missing character|LaTeX Error|"
        r"undefined references|multiply defined|Rerun to get|^! ).*$",
        log,
        re.M,
    )
    require(not diagnostics, f"Build diagnostics: {diagnostics}")
    if notes:
        require("XeTeX" in log and "ctexart" in log, "XeLaTeX and ctexart")
        return
    for s in (
        "Document Class: IEEEtran",
        "This is a 10 point document.",
        "Conference Paper",
    ):
        require(s in log, s)
    require(
        not re.search(
            r"Warning--|error message|I couldn't open", read(folder / "main.blg")
        ),
        "BibTeX",
    )
    aux = read(folder / "main.aux")
    keys = re.findall(r"@\w+\{([^,]+),", read(folder / "references.bib"))
    cites = [
        k
        for group in re.findall(r"\\citation\{([^}]+)\}", aux)
        for k in group.split(",")
    ]
    refs = re.findall(r"\\bibcite\{([^}]+)\}\{(\d+)\}", aux)
    require(
        len(keys) == len(set(keys)) == 13 and set(keys) == set(cites), "Cited works"
    )
    require(
        refs == [(k, str(i)) for i, k in enumerate(dict.fromkeys(cites), 1)],
        "Citation order",
    )
    labels = re.findall(r"\\newlabel\{([^}]+)\}\{\{([^}]+)\}", aux)
    require(len(set(k for k, v in labels)) == len(labels), "Duplicate reference labels")
    for kind, seq in (("eq", range(1, 17)), ("fig", range(1, 4)), ("tab", ["I"])):
        ids = [v for k, v in labels if k.startswith(kind + ":")]
        require(ids == list(map(str, seq)), f"Check {kind} sequence")


def csv_rows(name):
    path = Path(__file__).parent / "results" / f"range_{name}.csv"
    with path.open(encoding="utf8") as f:
        return list(DictReader(f))


def table_values(folder, notes, page, raw):
    """Check the rendered costs, steps and study totals against independent input files."""
    macro = read(folder / "rangedata.tex")
    scenarios = [
        "homes6",
        "homes10",
        "two",
        "triple",
        "flat",
        "below",
        "boundary",
        "above",
        "premium",
        "costly",
        "mixed",
        "split",
        "powers",
        "uneven",
        "large",
    ]
    if not notes:
        scenarios = [
            k for k in scenarios if k not in ("two", "triple", "flat", "below", "above")
        ]
    command = "RangeRows" + ("Zh" if notes else "En")
    block = macro.split("\\newcommand{\\" + command + "}{%", 1)[1].split("}", 1)[0]
    rows = [
        [cell.strip() for cell in r.split("&")] for r in block.split(r"\\") if r.strip()
    ]
    names = {
        "homes6": ("Six homes", "六户"),
        "homes10": ("Ten homes", "十户"),
        "powers": ("Powers (6)", "等比（6）"),
        "uneven": ("Uneven (8)", "混合（8）"),
        "large": ("Nine 1s, 70", "九个 1 和 70"),
    }
    source = csv_rows("inputs")
    data = {(t["case"], t["start"]): t for t in csv_rows("wide")}
    require(len(data) == 30 and len(source) == 67, "Wide study")
    remaining = compact(page)
    for key, row in zip(scenarios, rows, strict=True):
        prices = [float(r["cost"]) for r in source if r["case"] == key]
        m = len(prices)
        name = (
            names[key][notes] if key in names else ", ".join(f"{v:g}" for v in prices)
        )
        t, orig = data[key, "price"], data[key, "uniform"]
        require(
            int(t["m"]) == m and float(t["gap"]) <= 1e-6 and float(orig["gap"]) <= 1e-6,
            "Rational gap",
        )
        eq = 2 * (m - 1) * sum(prices) / m
        cells = [
            name,
            f"{eq:.3f}",
            f"{float(t['upper']):.4f}",
            f"{float(t['sdp']):.4f}",
            orig["steps"],
            t["steps"],
        ]
        require(cells == row, "Changed table input " + key)
        value = compact("".join(cells))
        require(value in remaining, "Missing rendered row " + value)
        remaining = remaining.split(value, 1)[1]
    for key in ("homes6", "homes10"):
        for col in ("cost", "noon_kw") if notes else ("cost",):
            value = ",".join(f"{float(r[col]):.3f}" for r in source if r["case"] == key)
            require(value in raw, "No feeder value " + value)
    for init in ("price", "uniform"):
        its = [int(t["steps"]) for (k, s), t in data.items() if s == init]
        require(f"{sum(its):,}" in raw and str(its.count(1)) in raw, "Run accounting")
    require(f"{sum(int(t['count'] or 0) for t in data.values()):,}" in raw, "Raw fits")
    widths = csv_rows("widths")
    require(
        len(widths) == 8 and max(float(t["difference"]) for t in widths) < 7.2e-8,
        "Width check",
    )
    require(len(csv_rows("pairs")) == 147, "Design edges")
    sat = json.loads(read(Path(__file__).parent / "results" / "range_saturation.json"))
    lo, hi = map(Fraction, sat["width_interval"])
    require(
        sat["prices"] == [1, 2, 3, 16]
        and Fraction("0.45702") < lo <= hi < Fraction("0.45703")
        and sat["iterations"] == 78,
        "Certified critical width",
    )
    for target in ("0.45702", "0.45703", "78"):
        require(target in raw, "Missing width result " + target)
    for w in ("0.45", "0.46"):
        val = sat["all_label_references"][w]
        require(
            val["status"] == "optimal" and w in raw and f"{val['value']:.5f}" in raw,
            "Full model near the transition",
        )
    u = Fraction("0.45")
    eq = 3 * sum(sat["prices"]) / (1 + 2 * (u**2 + (1 - u) ** 2))
    require(f"{float(eq):.5f}" in raw, "Equal cost before saturation")


def content(folder, doc, notes, texts):
    raw = compact("\n".join(texts))
    sources = [
        s
        for s in re.findall(r"\\input\{([^}]+)\}", read(folder / "main.tex"))
        if s not in ("author", "rangedata")
    ]
    toc = doc.get_toc()
    if notes:
        require(len(sources) == len(toc) == 17, "One bookmark per topic")
        for i, (s, t, line) in enumerate(zip(sources, texts, toc, strict=True), 1):
            title = re.search(
                r"\\parttitle\{(\d+)\}\{([^}]+)\}", read(folder / (s + ".tex"))
            )
            value = " ".join(title.groups())
            require(line == [1, value, i] and i == int(title.group(1)), f"Bookmark {i}")
            require(
                compact(value) in compact(t)
                and compact(t).endswith(f"从六户到十户最小割、有效电阻与对偶证书{i}"),
                f"Title or footer p.{i}",
            )
        markers = [
            ("六户", "十户", "105", "主干"),
            ("数学游戏", "增益", "背景", "不凸"),
            ("单位振幅", "半正定", "522,753"),
            ("最小割", "电阻", "1/3"),
            ("柯西", "平均值", "乘法"),
            ("调和平均", "几何平均", "121/6"),
            ("矩阵平方根", "对手", "正权路径"),
            ("均分", "Farkas", "分离定理"),
            ("一个人", "最优成本", "临界"),
            ("15/7", "9/7", "3/7", "102"),
            ("2.786", "12.2693", "5.26%", "16.74"),
            ("一半宽度", "正权边", "加权平均", "不必枚举"),
            ("第二高", "0.45702", "0.45703", "3/8", "0.28479"),
            ("均匀起点", "4,498", "2,099", "1,677"),
            ("CVXPY", "Clarabel", "34", "1,944"),
            ("排序", "均分失效后", "非对角元"),
            ("22/19", "38.3475", "19/243", "最大流最小割"),
        ]
    else:
        for k in ("title", "author"):
            require(
                doc.metadata[k] and doc.metadata[k] in " ".join(texts[0].split()),
                f"Missing {k}",
            )
        sections = [(s[1], s[2]) for s in toc if s[0] == 1]
        require(
            sections
            == [
                ("Introduction", 1),
                ("Related Work", 1),
                ("Robust Measurement Design", 1),
                ("An Algorithm That Reweights Pairs", 2),
                ("Prices and the Critical Width", 3),
                ("Evaluation", 4),
                ("Conclusion", 5),
                ("References", 5),
            ],
            f"Section bookmarks {sections}",
        )
        markers = [
            ("Abstract", "Fig. 1.", "Individual", "1,677", "gain"),
            ("Cauchy", "semidefinite", "effective resistance", "multiplicative"),
            (
                "Price order",
                "One half",
                "second and third",
                "tight profiles",
                "equal energies",
            ),
            ("Fig. 2.", "TABLE I", "5.26%", "Clarabel", "19/27", "1,944"),
            ("Fig. 3.", "Frobenius", "2,099", "4,498", "Assistance", "OpenAI"),
        ]
        require(
            all(f"[{i}]" in compact(texts[-1]) for i in range(1, 14)),
            "Rendered bibliography",
        )
    for i, (words, page) in enumerate(zip(markers, texts, strict=True), 1):
        for s in words:
            require(compact(s) in compact(page), f"Missing p.{i}: {s}")
    table_values(folder, notes, texts[13 if notes else 3], raw)
    names = re.findall(
        r"\\includegraphics(?:\[[^\]]*\])?\{([^}]+)\}",
        "\n".join(read(folder / f"{s}.tex") for s in sources),
    )
    expected = {"figures/" + p + ".pdf" for p in ("ramp", "opponents", "rangeplot")}
    if notes:
        expected.update({"figures/feeder.pdf", "figures/width.pdf"})
    require(
        len(names) == len(expected) and set(names) == expected, "Unexpected plot list"
    )
    for name in names:
        require((folder / name).is_file(), f"Missing {name}")
    for label in ("1/3", "2/3", "3/7", "6/7"):
        require(label in raw, f"Missing diagram text {label}")


def inspect(folder, compare=None, render=None):
    notes = "ctexart" in read(folder / "main.tex")
    build(folder, notes)
    if render:
        render.mkdir(parents=True, exist_ok=True)
    path = folder / "main.pdf"
    hashes, tags, fonts, links = [], [], set(), 0
    with fitz.open(path) as doc:
        require(
            len(doc) == (17 if notes else 5) and not doc.needs_pass,
            "Page count or encryption",
        )
        texts = [p.get_text() for p in doc]
        for j, t in enumerate(texts, 1):
            require(
                len(compact(t)) >= 600
                and not re.search(r"\?\?|\ufffd|(?:TODO|FIXME)\b", t),
                f"Text integrity p.{j}",
            )
        content(folder, doc, notes, texts)
        for p in doc:
            x, y = (595.28, 841.89) if notes else (612, 792)
            require(
                abs(p.rect.width - x) < 0.2 and abs(p.rect.height - y) < 0.2,
                "Page size",
            )
            require(
                not p.get_images() and not list(p.widgets()),
                "Raster object or form field",
            )
            targets = p.get_links()
            for link in targets:
                require(link.get("page") in range(len(doc)), f"Broken link {link}")
                links += 1
            for ref, _, kind, *_ in p.get_fonts():
                require(
                    kind != "Type3" and doc.extract_font(ref)[3],
                    f"Missing or bitmap font {ref}",
                )
                fonts.add(ref)
            body = Counter()
            spans = [
                s
                for b in p.get_text("dict")["blocks"]
                for line in b.get("lines", [])
                for s in line["spans"]
            ]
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
                    if tag and min(abs(right - x) for x in (300.7, 563.7)) < 0.5:
                        pt = fitz.Point(right - 4, (top + bottom) / 2)
                        if not any(pt in link["from"] for link in targets):
                            tags.append(int(tag.group(1)))
                require(inside, f"Outside margins on p.{p.number + 1}: {s['text']}")
            if not notes:
                require(
                    min(body[True], body[False]) >= 5,
                    f"Expected two columns on p.{p.number + 1}",
                )
            pix = rgb(p)
            hashes.append(sha256(pix.samples).hexdigest())
            if render:
                pix.save(render / f"page-{p.number + 1:02}.png")
        if not notes:
            require(
                sorted(tags) == list(range(1, 17)) and links, f"Equation tags {tags}"
            )
        if compare:
            with fitz.open(compare) as other:
                require(
                    hashes == [sha256(rgb(p).samples).hexdigest() for p in other],
                    "Changed page images",
                )
        receipt = dict(
            pages=len(doc),
            pdf_sha256=sha256(path.read_bytes()).hexdigest(),
            page_sha256_rgb_144dpi=hashes,
            bookmarks=len(doc.get_toc()),
            embedded_fonts=len(fonts),
            historical_demand_cases=2,
            checked_threshold_cases=1,
            checked_nearby_references=2,
            links=links,
            pymupdf=fitz.VersionBind,
            comparison="all pages match" if compare else None,
        )
        if not notes:
            receipt.update(
                equations=len(tags),
                figures=3,
                numbered_tables=1,
                checked_rows=10,
                references=13,
            )
        else:
            receipt.update(figures=5, checked_rows=15, numbered_equations=0)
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
        a.save.parent.mkdir(exist_ok=True, parents=True)
        a.save.write_text(report + "\n", encoding="utf8")
    print(report)
