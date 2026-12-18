"""Audit both robust subset identification documents, with optional rendered-page comparison."""

from argparse import ArgumentParser
from collections import Counter
from csv import DictReader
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
        len(keys) == len(set(keys)) == 11 and set(keys) == set(cites), "Cited works"
    )
    require(
        refs == [(k, str(i)) for i, k in enumerate(dict.fromkeys(cites), 1)],
        "Citation order",
    )
    labels = re.findall(r"\\newlabel\{([^}]+)\}\{\{([^}]+)\}", aux)
    require(len(set(k for k, v in labels)) == len(labels), "Duplicate reference labels")
    for kind, seq in (("eq", range(1, 15)), ("fig", range(1, 4)), ("tab", ["I"])):
        ids = [v for k, v in labels if k.startswith(kind + ":")]
        require(ids == list(map(str, seq)), f"Check {kind} sequence")


def csv_rows(name):
    path = Path(__file__).parent / "results" / f"overlap_{name}.csv"
    with path.open(encoding="utf8") as f:
        return list(DictReader(f))


def table_values(folder, notes, last):
    """Compare all cells in both rendered tables with the checked CSV files."""
    commands = read(folder / "overlapdata.tex")
    errors = {
        (int(r["m"]), r["plan"], float(r["sigma"])): r for r in csv_rows("errors")
    }
    experiments = csv_rows("examples")
    require(len(experiments) == 10 and len(errors) == 20, "Study size")
    names = {
        "balanced": ("Zero net", "全程平衡"),
        "mixed": ("With solos", "平衡加单户"),
        "separate": ("Joint balanced", "共同轮平衡"),
        "equal": ("Simple split", "直接均分"),
        "fair": ("Best equal", "最优等能量"),
        "optimum": ("Optimal", "最优设计"),
    }
    remaining = compact(last)
    for m, prefix in ((2, "Six"), (4, "Ten")):
        command = prefix + ("RowsZh" if notes else "RowsEn")
        block = commands.split("\\newcommand{\\" + command + "}{%", 1)[1].split("}", 1)[
            0
        ]
        table = [
            [v.strip() for v in r.split("&")] for r in block.split(r"\\") if r.strip()
        ]
        choices = [d for d in experiments if int(d["m"]) == m]
        require(len(choices) == (4 if m == 2 else 6), "Calendar count")
        for row, obs in zip(choices, table, strict=True):
            plan = row["plan"]
            normal, half = [errors[m, plan, x] for x in (0.0005, 0.00025)]
            for entry in (normal, half):
                require(
                    int(entry["draws"]) == (2**m - 1) * 2000
                    and entry["ties"] == "0"
                    and entry["phi"] == row["phi"]
                    and int(entry["right"]) + int(entry["wrong"])
                    == int(entry["draws"]),
                    f"Outcome accounting for {plan}",
                )
            vals = [
                names[plan][int(notes)],
                f"{100 * float(row['used']):.1f}",
                f"{float(row['phi']):.5f}",
                f"{int(normal['wrong']):,}",
                f"{100 * int(normal['wrong']) / int(normal['draws']):.2f}",
                f"{int(half['wrong']):,}",
            ]
            require(vals == obs, f"Table source disagrees with CSV for {plan}")
            cell = compact("".join(vals))
            require(cell in remaining, f"Missing or changed row {cell}")
            remaining = remaining.split(cell, 1)[1]


def content(folder, doc, notes, texts):
    raw = compact("\n".join(texts))
    sources = [
        s
        for s in re.findall(r"\\input\{([^}]+)\}", read(folder / "main.tex"))
        if s not in ("author", "overlapdata")
    ]
    toc = doc.get_toc()
    if notes:
        require(len(sources) == len(toc) == 12, "One bookmark per topic")
        for i, (s, t, line) in enumerate(zip(sources, texts, toc, strict=True), 1):
            title = re.search(
                r"\\parttitle\{(\d+)\}\{([^}]+)\}", read(folder / (s + ".tex"))
            )
            value = " ".join(title.groups()).replace(r"\%", "%")
            require(line == [1, value, i] and i == int(title.group(1)), f"Bookmark {i}")
            require(
                compact(value) in compact(t)
                and compact(t).endswith(f"从六户到十户鲁棒优化、两个二阶锥与最小割{i}"),
                f"Title or footer p.{i}",
            )
        markers = [
            ("六户", "1.490", "正交方向", "0.47654"),
            ("正交投影", "坐标轴", "其余列", "鲁棒性"),
            ("背景差", "交叉项", "柯西"),
            ("旋转二阶锥", "辅助量", "16/15"),
            ("最小割", "负边权", "可行点"),
            ("支撑直线", "配方", "上界可达"),
            ("二分", "单调性", "量化"),
            ("1.456", "1.198", "共同轮", "0.19672"),
            ("等能量", "0.246208", "0.0048%"),
            ("0.00015", "192", "主干", "补集"),
            ("1.438", "2.171", "0.702", "0.733"),
            ("30,000", "1,800", "6,000", "0.025%", "105", "Clarabel"),
        ]
        require(all(f"({i})" in raw for i in range(1, 8)), "Notes equation tags")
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
                ("A Robust Subset Game", 1),
                ("Why the Upper Bound Is Attainable", 2),
                ("Solving the Two Cones by Bisection", 2),
                ("Evaluation", 3),
                ("Conclusion", 5),
                ("References", 5),
            ],
            f"Section bookmarks {sections}",
        )
        markers = [
            ("Abstract", "projection", "0.42774", "Fig. 1."),
            ("Theorem 1", "Cauchy", "quadratic", "singleton"),
            ("Clarabel", "bisection", "private", "62 inputs"),
            ("Fig. 2.", "Fig. 3.", "1.490", "2.171", "0.702"),
            ("TABLE I", "0.246208", "0.0048%", "30,000", "Assistance", "OpenAI"),
        ]
        require(
            all(f"[{i}]" in compact(texts[-1]) for i in range(1, 12)),
            "Rendered bibliography",
        )
    for i, (words, page) in enumerate(zip(markers, texts, strict=True), 1):
        for s in words:
            require(compact(s) in compact(page), f"Missing p.{i}: {s}")

    table_values(folder, notes, texts[-1])
    macro = read(folder / "overlapdata.tex")
    values = dict(re.findall(r"\\newcommand\{\\(\w+)\}\{([^{}$]+)\}", macro))
    fields = [
        p + k
        for p in ("Six", "Ten")
        for k in ("Q", "T", "X", "Y", "C", "Slack", "Phi", "Restricted", "Equal")
    ]
    fields += ["TenFair", "TenFairY", "TenFairGain", "SixRestrictedGain"]
    if not notes:
        fields.extend(["TenExact", "TenRestrictedGain", "SixEqualGain", "TenEqualGain"])
    for k in fields:
        require(compact(values[k]) in raw, f"Missing field {k}")
    names = re.findall(
        r"\\includegraphics(?:\[[^\]]*\])?\{([^}]+)\}",
        "\n".join(read(folder / f"{s}.tex") for s in sources),
    )
    require(
        len(names) == len(set(names)) == (5 if notes else 3), "Wrong number of figures"
    )
    for name in names:
        require((folder / name).is_file(), f"Missing {name}")
    # Signed commands in the two drawings are checked independently of table values.
    glyphs = raw.replace("−", "-")
    for rec in csv_rows("commands"):
        if rec["plan"] != "optimum":
            continue
        m = int(rec["m"])
        digits = 2 if m == 2 else 3
        for j in range(1, m + 1):
            kw = float(rec[f"kw{j}"])
            cmd = f"{kw:+.{digits}f}"
            require(not kw or cmd in glyphs, f"Missing plotted command {cmd}")


def inspect(folder, compare=None, render=None):
    notes = "ctexart" in read(folder / "main.tex")
    build(folder, notes)
    if render:
        render.mkdir(parents=True, exist_ok=True)
    path = folder / "main.pdf"
    hashes, tags, fonts, links = [], [], set(), 0
    with fitz.open(path) as doc:
        require(
            len(doc) == (12 if notes else 5) and not doc.needs_pass,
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
                sorted(tags) == list(range(1, 15)) and links, f"Equation tags {tags}"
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
                references=11,
            )
        else:
            receipt.update(figures=5, checked_rows=10, equations=7)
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
