"""Audit the submitted numbers, compiled pages and cross-references.

Run after compiling report and notes with latexmk. Only PyMuPDF is needed.
Use --tex for another clean build, --compare for a second set of PDFs.
"""

from argparse import ArgumentParser
import csv
from fractions import Fraction as Q
from decimal import Decimal as D, ROUND_HALF_UP
from hashlib import sha256
import json
from math import sqrt
from pathlib import Path
import re

import fitz


HOME = Path(__file__).resolve().parents[1]
KEYS = "cavraro bhela harman skanda cheong white mpm tv mrc course sym topo".split()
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
        ("eq", list(map(str, range(1, 19)))),
        ("fig", ["1", "2", "3"]),
        ("tab", ["I", "II"]),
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
        require(len(doc) == (5 if en else 20), f"{kind} page count")
        sections = [row for row in doc.get_toc() if row[0] == 1]
        if en:
            require(
                [row[1] for row in sections]
                == [
                    "Introduction",
                    "Related Work",
                    "Probes, Quality Flags and Decisions",
                    "An Exact Convex Design",
                    "Two Fits Certify the Optimum",
                    "What Is a Quality Flag Worth?",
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
                {f"({i})" for i in range(1, 19)} <= set(equations),
                "Equation tags on pages",
            )
            require(
                re.findall(r"(?m)^\[(\d+)\] ", texts[-1])
                == list(map(str, range(1, len(KEYS) + 1))),
                "Printed bibliography",
            )
        require(shapes == ([1, 3, 4] if en else [1, 14, 17]), f"{kind} figure pages")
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


def compact(s):
    return re.sub(r"\s+", "", s)


def fmt(v, digits=2):
    return str(D(str(v)).quantize(D(1).scaleb(-digits), rounding=ROUND_HALF_UP))


def check_numbers(en, zh, src):
    papers = [compact("".join(p)) for p in (en, zh)]
    e, z = papers
    rows = table(src / "summary.csv")
    lookup = {r["case"]: r for r in rows}
    history = json.loads(read(src / "history.json"))
    trace = table(src / "trace.csv")
    designs = json.loads(read(src / "designs.json"))
    require(len(rows) == len(lookup) == len(designs) == 10, "Study grid")
    require("OpenAICodex" in e and "Abstract" in e, "Disclosure or abstract missing")
    require("HowMuchEnergyCanMeterQualityFlagsSave?" in e, "Title mismatch")
    require(sum(2 * r["corners_per_tree"] for r in history) == 40, "History vertices")
    for h in history:
        for val in [h["cap"], min(h["minimum_slacks"])]:
            require(all(fmt(val, 3) in s for s in papers), "Historical margin or cap")
        require(h["zero_floor_slack"] > 0, "Zero-line example")
    flagged = []
    checks = []
    for name, row in lookup.items():
        record = designs[name]
        cert = record["certificate"]
        limit = Q(1, 10**12)
        values = [r for r in trace if r["case"] == name]
        require(
            len(values) == int(row["steps"]) + 1 and float(values[-2]["gap"]) > 1.0e-12,
            "Wrong termination iteration",
        )
        p, q = cert["left"], cert["right"]
        t = Q(cert["adversarial_mix"])
        require(0 <= t <= 1, "Dual mixture weight")
        for tag in ("a", "c"):
            require(
                t * Q(p[tag]) + (1 - t) * Q(q[tag]) == Q(cert["upper"]),
                "Adverse dual matrix",
            )
        require(max(Q(p["gain"]), Q(q["gain"])) == Q(cert["lower"]), "Primal endpoint")
        require(0 <= Q(cert["upper"]) - Q(cert["lower"]) <= limit, "Final bracket")
        lo, hi = map(Q, cert["energy"])
        require(
            lo <= 16 / Q(cert["upper"]) <= 16 / Q(cert["lower"]) <= hi
            and hi - lo < Q(9, 10**11),
            "Energy enclosure",
        )
        for method, item in record["methods"].items():
            require(
                max(abs(x - item["gain"]) for x in item["refits"]) < 1e-13,
                "Refit discrepancy",
            )
            if method == "equal":
                require(item["energy"] is None and item["gain"] == 0, "Equal case")
                continue
            require(abs(16 / item["gain"] - float(row[method])) < 1.0e-7, method)
            if method != "tagged":
                require(
                    abs(
                        100 * (1 - item["gain"] / float(Q(cert["lower"])))
                        - float(row["save_" + method])
                    )
                    < 1.0e-6,
                    "Control denominator",
                )
        for mode, group in record["checks"].items():
            for block, f in group.items():
                checks.append(f["abs_error"])
                if f["status"] != "optimal":
                    require(
                        f["scs"]["status"] == "optimal"
                        and f["scs"]["abs_error"] < 1.2e-9,
                        "Secondary check",
                    )
                    flagged.append(f"{name}/{mode}/{block}")
        comparison = record["scores"]
        require(
            abs(comparison["fixed_energy"] - float(row["blind"])) <= 1e-8, "Fixed score"
        )
        expected = 1 if row["cap"] == "1" else {6: 2, 10: 6}[int(row["homes"])]
        require(comparison["score_rank"] == expected, "Score dimension")
        fixed = comparison["witness"]
        require(
            abs(fixed["risk_lower"] - 0.1) < 1e-12
            and all(abs(p["error"] - 0.1) < 1e-12 for p in fixed["laws"]),
            "Fixed score laws",
        )
        for mode in ("tagged", "blind"):
            for law in record["laws"][mode]["laws"]:
                require(abs(law["error"] - 0.1) < 1.0e-12, "Class risk")
    require(len(checks) == 60 and max(checks) < 3.4e-8, "Conic comparison")
    require(
        flagged == ["h10-c4/tagged/inner_sdp"],
        "Document any different reference statuses",
    )
    require(
        min(int(r["steps"]) for r in rows) == 18
        and max(int(r["steps"]) for r in rows) == 21,
        "Iteration range",
    )
    for cap in ("1", "1.5", "2", "3", "4"):
        grid = cap
        for h in (6, 10):
            r = lookup[f"h{h}-c{cap}"]
            grid += (
                fmt(r["blind"])
                + fmt(r["tagged"])
                + fmt(r["save_blind"], 1)
                + "%"
                + r["steps"]
            )
            if cap == "3":
                for number in (
                    fmt(r["rho"], 4),
                    fmt(r["gain"], 6),
                    fmt(r["tagged"]),
                    fmt(r["blind"]),
                ):
                    require(number in e or number in z, number)
                held = fmt(D(100) * (1 - D(r["same_input"]) / D(r["blind"]))) + "%"
                require(
                    all(held in t for t in papers),
                    "Reweighting at fixed input proportions",
                )
                require(
                    fmt(r["same_input"], 4) in e and fmt(r["same_input"], 4) in z,
                    "Held input",
                )
        require(grid in z, "Chinese cap grid " + grid)
    sensitivity = table(src / "budgets.csv")
    require(len(sensitivity) == 18, "Budget sensitivity")
    for row in sensitivity:
        if row["k"] == "4":
            if 0 < int(row["bad"]) < 4:
                require(
                    all(fmt(row["save_fixed"]) + "%" in t for t in papers),
                    "Other quality budgets",
                )
            else:
                require(D(row["save_fixed"]) == 0, "Homogeneous case")
    tags = [
        "blind",
        "same_input",
        "single",
        "diagonal",
        "old_pair",
        "retuned_pair",
        "old_dense",
        "tagged",
    ]
    for tag in tags:
        display = ""
        for h in (6, 10):
            r = lookup[f"h{h}-c3"]
            display += fmt(r[tag])
            if tag == "tagged":
                display += "—"
            else:
                x = D(r["save_" + tag])
                display += ("<0.01" if 0 < x < D(".005") else fmt(x)) + "%"
        require(
            all(display in t for t in papers), "Energy table " + tag + " " + display
        )
    ac = table(src / "ac.csv")
    require(len(ac) == 24 and sum(int(r["passed"]) for r in ac) == 144, "AC checks")
    for tag in ("point", "single", "blind", "old_pair", "old_dense", "tagged"):
        display = ""
        zh_display = ""
        for h in (6, 10):
            subset = [r for r in ac if r["method"] == tag and int(r["homes"]) == h]
            require({r["label"] for r in subset} == {"0", "1"}, "AC coverage")

            def total(key):
                return sum(D(s[key]) for s in subset)

            num = total("n")
            require(
                num == (8000 if h == 6 else 24000) and total("undecided") == 0,
                "Draw count",
            )
            require(total("wrong") + total("right") == num, "Binary accounting")
            shown = str(total("wrong")) + fmt(100 * total("wrong") / num) + "%"
            difference = fmt(100 * (total("method_only") - total("tagged_only")) / num)
            se = fmt(100 * sqrt(float(total("paired_count_variance"))) / float(num))
            display += shown
            zh_display += shown + difference + se
            if tag == "blind":
                require(difference in e and se in e, "Paired Monte Carlo comparison")
        require(
            display in e and zh_display in z,
            "AC table " + tag + " " + display + " " + zh_display,
        )
    return dict(
        cases=len(rows),
        trace_rows=len(trace),
        conic_checks=len(checks),
        reduced=flagged,
        max_check_error=max(checks),
        energy_controls=len(tags),
        fixed_score_checks=len(rows),
        quality_budgets=len(sensitivity),
        ac_rows=len(ac),
        command_checks=144,
        references=len(KEYS),
        equations=18,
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
