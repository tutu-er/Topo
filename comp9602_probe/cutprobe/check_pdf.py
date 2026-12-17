"""Audit the two shared-line documents, with optional rendered-page comparison."""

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
    for kind, seq in (("eq", range(1, 17)), ("fig", range(1, 4)), ("tab", ["I"])):
        ids = [v for k, v in labels if k.startswith(kind + ":")]
        require(ids == list(map(str, seq)), f"Check {kind} sequence")


def content(folder, doc, notes, texts):
    macro = read(folder / "generated.tex")
    text = "\n".join(texts)
    raw = compact(text)
    if notes:
        sources = [
            s
            for s in re.findall(r"\\input\{([^}]+)\}", read(folder / "main.tex"))
            if s != "generated"
        ]
        toc = doc.get_toc()
        require(len(sources) == len(toc) == 10, "One bookmark per topic")
        for i, (s, t, line) in enumerate(zip(sources, texts, toc, strict=True), 1):
            title = re.search(
                r"\\parttitle\{(\d+)\}\{([^}]+)\}", read(folder / (s + ".tex"))
            )
            value = " ".join(title.groups()).replace(r"\%", "%")
            require(line == [1, value, i] and i == int(title.group(1)), f"Bookmark {i}")
            require(
                compact(value) in compact(t)
                and compact(t).endswith(f"从六户到十户模型、推导和证据{i}"),
                f"Title or footer p.{i}",
            )
        markers = [
            ("六户", "单户", "五条侧支", "105", "1.490"),
            ("0.00015", "200kVA", "工程范围", "半空间", "预算"),
            ("主干", "最小割", "非空", "跨边", "取等"),
            ("2.121", "192", "1.529", "全局最优", "0.24676"),
            ("单点割", "0.866", "混合", "树形", "上界"),
            ("0.07607", "0.690", "最弱割", "0.30428", "柯西"),
            ("二阶锥", "有理数", "整数", "Clarabel", "10"),
            ("30,000", "1,800", "6,000", "0.39", "复用"),
            ("均分", "0.225", "90%", "75%", "鲁棒约束", "0.26%"),
            ("105", "竞争接法", "105对", "0.05%", "0.025%", "方向"),
        ]
    else:
        for k in ("title", "author"):
            require(
                doc.metadata[k] and doc.metadata[k] in " ".join(texts[0].split()),
                f"Missing {k}",
            )
        sections = [(s[1], s[2]) for s in doc.get_toc() if s[0] == 1]
        require(
            sections
            == [
                ("Introduction", 1),
                ("Related Work", 1),
                ("Robust Model", 1),
                ("From a Common Refit to a Minimum Cut", 2),
                ("When Equal Effort Suffices", 3),
                ("Algorithm and Optimality Check", 3),
                ("Evaluation", 3),
                ("Conclusion", 5),
                ("References", 5),
            ],
            f"Report structure {sections}",
        )
        require(
            re.findall(r"^Fig\. (\d+)\.", text, re.M) == ["1", "2", "3"],
            "Figure captions",
        )
        require(re.findall(r"^TABLE ([IV]+)$", text, re.M) == ["I"], "Numbered tables")
        require(
            re.findall(r"\[(\d+)\]", texts[-1].split("REFERENCES")[-1])
            == list(map(str, range(1, 12))),
            "Numbered references",
        )
        markers = [
            ("Abstract", "RELATEDWORK", "105", "9.38%", "Kron"),
            ("200kVA", "Claim1.", "least-squares", "affine", "mean"),
            ("singleton", "Claim2.", "90%", "budget", "solver"),
            ("3.92752", "70.9%", "0.07607", "0.690", "0.04917"),
            ("TABLEI", "1,800", "30,000", "6,000", "7,544", "7,050", "OpenAICodex"),
        ]
    for page, (items, t) in enumerate(zip(markers, texts, strict=True), 1):
        for w in items:
            require(compact(w) in compact(t), f"Missing on page {page}: {w}")
    lang = "Zh" if notes else "En"
    table = compact(texts[7] if notes else texts[4])
    # Compare all 12 rendered rows with their macros and the two noise levels.
    with (Path(__file__).parent / "results" / "device_errors.csv").open(
        encoding="utf8"
    ) as f:
        errors = {
            (r["m"], r["percent"], r["plan"], float(r["sigma"])): r
            for r in DictReader(f)
        }
    plans = ("solos", "transfers", "equal", "fitted", "robust", "reuse")
    for base, m, pct in [("Six", "2", "100"), ("Ten", "4", "60")]:
        command = base + "Rows" + lang
        data = (
            macro.split("\\" + command + "}{", 1)[1]
            .split("}", 1)[0]
            .replace(r"\midrule", "")
            .replace("%", "")
        )
        rows = [s.strip() for s in data.split(r"\\") if s.strip()]
        for row, plan in zip(rows, plans, strict=True):
            cell = compact(row).replace("&", "")
            require(cell in table, f"Missing result row: {cell}")
            table = table.split(cell, 1)[1]
            normal = errors[m, pct, plan, 0.0005]
            half = errors[m, pct, plan, 0.00025]
            observed = [s.strip() for s in row.split("&")][2:]
            expected = [
                f"{float(normal['phi']):.5f}",
                f"{int(normal['wrong']):,}",
                f"{100 * float(normal['rate']):.2f}",
                f"{int(half['wrong']):,}",
            ]
            require(
                observed == expected and normal["ties"] == half["ties"] == "0",
                f"{command}, {plan}",
            )
    values = dict(re.findall(r"\\newcommand\{\\(\w+)\}\{([^{}$]+)\}", macro))
    fields = [
        "SixPhi",
        "TenPhi",
        "TenEq",
        "TenPredict",
        "TenNom",
        "TenGain",
        "TenRad",
        "SixSlack",
        "TenSlack",
        "AllFit",
        "CapacitySwitch",
        "TotalCap",
        "MiddleDelta",
        "SixGuard",
        "TenGuard",
        "TenGuardEq",
        "TenGuardGain",
    ]
    if notes:
        fields.extend(
            [
                "SixHist",
                "TenHist",
                "OldBaseEq",
                "OldHalfEq",
                "OldBaseRob",
                "OldHalfRob",
                "GeoBaseEq",
                "GeoBaseRob",
                "GeoHalfEq",
                "GeoHalfRob",
                "GeoMeanEq",
                "GeoMeanRob",
            ]
        )
    else:
        fields.extend(["LowPhi", "LowEff", "MiddleMapsImproved", "HighFlatDelta"])
    with (Path(__file__).parent / "results" / "device_headroom.csv").open(
        encoding="utf8"
    ) as f:
        for row, tag in zip(DictReader(f), ["Six", "Ten"], strict=True):
            require(
                values[tag + "Guard"] == f"{float(row['guard']):.5f}"
                and values[tag + "GuardEq"] == f"{float(row['guard_equal']):.5f}"
                and values[tag + "FailedDays"] == row["violations"],
                "Demand-cap check",
            )
    for k in fields:
        require(compact(values[k]) in raw, f"Missing generated field {k}")
    names = re.findall(
        r"\\includegraphics(?:\[[^\]]*\])?\{([^}]+)\}",
        "\n".join(read(p) for p in folder.glob("*.tex")),
    )
    require(
        len(names) == len(set(names)) == (4 if notes else 3), "Wrong number of figures"
    )
    for name in names:
        require((folder / name).is_file(), f"Missing {name}")


def inspect(folder, compare=None, render=None):
    notes = "ctexart" in read(folder / "main.tex")
    build(folder, notes)
    if render:
        render.mkdir(parents=True, exist_ok=True)
    path = folder / "main.pdf"
    hashes, tags, fonts, links = [], [], set(), 0
    with fitz.open(path) as doc:
        require(
            len(doc) == (10 if notes else 5) and not doc.needs_pass,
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
            links=links,
            pymupdf=fitz.VersionBind,
            comparison="all pages match" if compare else None,
        )
        if not notes:
            receipt.update(
                equations=len(tags),
                figures=3,
                numbered_tables=1,
                checked_rows=12,
                references=11,
            )
        else:
            receipt.update(figures=4, checked_rows=12)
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
