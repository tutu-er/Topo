"""Audit the submitted numbers, compiled pages and cross-references.

Run after compiling report and notes with latexmk. Only PyMuPDF is needed.
Use --tex for another clean build, --compare for a second set of PDFs.
"""

from argparse import ArgumentParser
import csv
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import sqrt
from pathlib import Path
import re

import fitz


HOME = Path(__file__).resolve().parents[1]
KEYS = "cavraro bhela harman skanda cheong mpm tv mrc recht grover ordower levene course topo".split()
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
        ("eq", list(map(str, range(1, 21)))),
        ("fig", ["1", "2", "3"]),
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
        require(len(doc) == (5 if en else 18), f"{kind} page count")
        sections = [row for row in doc.get_toc() if row[0] == 1]
        if en:
            require(
                [row[1] for row in sections]
                == [
                    "Introduction",
                    "Related Work",
                    "A Test Against Unknown Noise Laws",
                    "An Exact Convex Program",
                    "One Scalar Search and Two Real Probes",
                    "When Does the Second Trial Matter?",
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
                {f"({i})" for i in range(1, 21)} <= set(equations),
                "Equation tags on pages",
            )
            require(
                re.findall(r"(?m)^\[(\d+)\] ", texts[-1])
                == list(map(str, range(1, len(KEYS) + 1))),
                "Printed bibliography",
            )
        require(shapes == ([1, 2, 5] if en else [1, 3, 11, 17]), f"{kind} figure pages")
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


def check_numbers(en, zh, src):
    rows = table(src / "summary.csv")
    details = json.loads(read(src / "designs.json"))
    hist = json.loads(read(src / "history.json"))
    risk = json.loads(read(src / "decision.json"))
    trace = table(src / "trace.csv")
    steps = [int(r["bisections"]) for r in rows]
    require(steps == [34, 0, 0, 0, 0, 35, 35, 0], "Bisection counts")
    require(len(trace) == sum(steps) + 8, "Missing iteration")
    require(len(rows) == len(details) == 8, "Study size")
    max_energy_span = max(Q(r["energy_ub"]) - Q(r["energy_lb"]) for r in rows)
    max_gap_span = max(Q(r["distance_width"]) for r in rows)
    require(max_energy_span < Q("3e-10"), "Energy precision")
    require(max_gap_span < Q("2e-12"), "Gap precision")
    require("Assistance." in en[-1] and "OpenAI Codex" in en[-1], "Assistance")
    joined = ""
    for i, row in enumerate(rows):
        d = details[row["case"]]
        require(int(row["bisections"]) == d["steps"], "Step mismatch")
        if i in (0, 4):
            joined += row["homes"]
        joined += row["percent"].replace("wide", "Wide")
        joined += f"{float(row['gap']):.4f}"
        joined += "∞" if row["equal"] == "inf" else f"{float(row['equal']):.2f}"
        joined += f"{float(row['fixed']):.2f}{float(row['single']):.2f}{float(row['energy']):.2f}"
        one = d["one_trial"]
        a, b = map(Q, one["energy"])
        require(
            a <= b
            and b - a < Q("3e-10")
            and abs(float(row["single"]) - 16 / one["raw_refit"] ** 2) < 1e-6,
            "One-trial cost",
        )
        require(
            a >= Q(row["energy_lb"]) - Q("1e-10")
            and b <= Q(9, 8) * Q(row["energy_lb"]),
            "One-trial theorem",
        )
        joined += f"{float(row['silent_pct']):.1f}{d['steps']}"
        require(
            max(abs(p - 0.1) for p in d["adversary"]["conditional_errors"]) < 1e-10,
            "Error witness",
        )
        require(max(d["fit"]) <= 4, "History witness")
    require(
        joined in compact(en[4]) and joined in compact(zh[16]), "Printed tables differ"
    )
    status = [
        z["status"]
        for x in details.values()
        for z in x["checks"].values()
        if "status" in z
    ]
    require(status == ["optimal"] * 24, "Check reference statuses")
    err = max(
        abs(z["value"] - float(d["certificate"]["distance"][0]))
        for d in details.values()
        for z in d["checks"].values()
    )
    require(err < 5e-9, "Reported discrepancy")
    corners = sum(2 * x["corners_per_tree"] for x in hist)
    require(corners == 40, "Historical vertices")
    for x in hist:
        for val in [x["cap"], min(x["minimum_slacks"])]:
            require(f"{val:.2f}" in en[3] and f"{val:.2f}" in zh[15], "History number")
        d = details[f"h{x['homes']}-wide"]["analytic_wide"]
        saving = f"{100 * (1 - d['optimal_energy'] / d['one_energy']):.2f}%"
        require(
            saving in compact(en[0]) and saving in compact(zh[9]), "One probe saving"
        )
        require(f"{d['one_energy']:.2f}" in en[4], "Single trial energy")
    for rule in ["hard", "private"]:
        p = f"{100 * risk['gaussian'][rule]:.2f}%"
        require(p in compact(en[-1]) and p in compact(zh[17]), "Gaussian cost")
        want = 0.2 if rule == "hard" else 0.1
        require(abs(max(z["error"] for z in risk[rule]) - want) < 1e-10, "Grid LP")
    # Verify the analytic six-home cap and the exact ten-home rank obstruction.
    six = details["h6-2.5"]
    c = six["b"][1]
    require(abs(six["fit"][0] - (1 - c * c / 2)) < 1e-9, "Six-home closed form")
    gap = sqrt((1 + (1 - c) ** 2) / 2)
    require(
        abs(six["checks"]["raw_refit"]["value"] - gap) < 1e-10,
        "Six-home hand calculation",
    )
    require(
        f"{gap:.5f}" in zh[8]
        and f"{abs(1 - c * (1 - c * c / 2)) / (sqrt(3) * gap):.5f}" in zh[8],
        "Static singular values",
    )
    ten = details["h10-7.5"]
    lo, hi = Q("1.27948"), Q("1.27950")
    for cap in [Q(".860"), Q(ten["b"][1])]:

        def root(t):
            return 2 + t - 3 / t - 2 / (t + cap)

        require(
            root(lo) < 0 < root(hi) and 1 < lo**2 < hi**2 < 2, "Rank proof interval"
        )
        lower, upper = map(Q, ten["certificate"]["distance"])
        require(root(lower) < 0 < root(upper), "Certified root consistency")
    require(
        "1.27948" in zh[11] and "1.27950" in zh[11] and "1.6371" in zh[11],
        "Printed interval",
    )
    require(
        "5.12%" in compact(en[-1]) and "5.12%" in compact(zh[16]), "Pair comparison"
    )
    # Independent comparison at ten homes. The exact root is for the
    # printed decimal cap, the stored candidate also passes a dyadic check.
    gamma = (3 - float(upper) ** 2) / 2
    x = (5651 - sqrt(24090601)) / 2451
    gap2 = (7199 + sqrt(24090601)) / 7500
    one = ten["one_trial"]
    lower1, upper1 = map(float, one["square_gap"])
    require(
        lower1 <= gap2 <= upper1 and abs(x - 0.303053) < 5e-7, "Single-trial quadratic"
    )
    B, B1 = float(ten["energy"][0]), 16 / gap2
    saving = f"{100 * (1 - B / B1):.2f}%"
    fee = f"{B1 - B:.3f}"
    require(
        all(saving in compact(p) and fee in compact(p) for p in (zh[12], en[-1])),
        "Printed one-trial cost difference",
    )
    require(
        all("9/8" in compact(p) for p in (zh[13], zh[14], en[0], en[3]))
        and f"{gamma:.4f}" in zh[13],
        "Rounding theorem",
    )
    return dict(
        cases=len(rows),
        one_trial_intervals=len(rows),
        ten_one_saving=saving,
        ten_switch_cost=fee,
        history_corners=corners,
        steps=steps,
        conic_count=len(status),
        max_conic_or_refit_discrepancy=err,
        max_gap_interval=float(max_gap_span),
        max_energy_interval=float(max_energy_span),
        events=len(trace),
        citations=len(KEYS),
        equations=20,
        tables_compared=2,
        scalar_error_lp=True,
        rank_example_rational_interval=True,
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
