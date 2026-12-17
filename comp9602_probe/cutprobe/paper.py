"""Regenerate both papers' figures and LaTeX values from a verified device run."""

from argparse import ArgumentParser
from csv import DictReader
from fractions import Fraction as Q
from io import BytesIO
from math import sqrt, erfc
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.font_manager import fontManager
import numpy as np
from .alternatives import centered
from .design import path
from .device_study import audit
from .limited import complete
from .headroom import across_noons
from .reference import groups
from .study import csv_text

HERE = Path(__file__).resolve().parent
INK, SEA, RUST, DIM, GRID = "#19364B", "#006D6A", "#AF491D", "#486579", "#CDD9DF"
STYLE = {
    "font.family": "DejaVu Sans",
    "font.size": 8,
    "text.color": INK,
    "axes.labelcolor": INK,
    "axes.edgecolor": DIM,
    "axes.linewidth": 0.6,
    "xtick.color": INK,
    "ytick.color": INK,
    "xtick.major.size": 2.5,
    "ytick.major.size": 2.5,
    "xtick.major.width": 0.6,
    "ytick.major.width": 0.6,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "mathtext.fontset": "dejavusans",
    "pdf.fonttype": 42,
    "pdf.compression": 7,
}

NAMES = {
    "solos": ("Solos", "只做单户"),
    "transfers": ("Equal pairs", "双户均分"),
    "equal": ("Equal, capped", "限额均分"),
    "fitted": ("Point fit", "拟合点设计"),
    "robust": ("Robust", "鲁棒设计"),
    "reuse": ("Reused slots", "允许复用"),
}


def save(fig, name, section):
    directory = HERE / section / "figures"
    directory.mkdir(exist_ok=True)
    buf = BytesIO()
    fig.savefig(buf, format="pdf", metadata={"CreationDate": None, "ModDate": None})
    out = directory / (name + ".pdf")
    if not out.exists() or out.read_bytes() != buf.getvalue():
        out.write_bytes(buf.getvalue())
    plt.close(fig)


def feeder(section, zh):
    fig, ax = plt.subplots(figsize=(3.46, 1.45))
    fig.subplots_adjust(0, 0, 1, 1)
    ax.set(xlim=(0, 10.3), ylim=(0, 4.32))
    ax.set_axis_off()

    def link(pts, color=DIM, lw=1):
        ax.plot(
            *zip(*pts, strict=True),
            lw=lw,
            color=color,
            solid_capstyle="round",
            zorder=1,
        )

    for index, (offset, names, levels, bar, shared) in enumerate(
        [
            (0, ["B", "A", "C"], [3.03, 1.83, 0.51], 1.82, 2),
            (5.2, ["B", "1", "2", "3", "4"], [3.26, 2.53, 1.8, 1.07, 0.34], 1.49, 3),
        ]
    ):
        x = offset + 0.37
        mid = x + 1.55
        branch = x + 3.06
        end = x + 4.12
        high = (levels[0] + levels[shared - 1]) / 2
        ax.text(
            offset + 2.52,
            4.04,
            (["六户", "十户"] if zh else ["Six homes", "Ten homes"])[index],
            ha="center",
            va="center",
            fontsize=8.6,
            fontweight="bold",
        )
        link([(x, bar), (mid, bar)])
        ax.text(
            (x + mid) / 2, bar + 0.31, r"$\tau$", ha="center", va="center", fontsize=9
        )
        ax.scatter(
            [x],
            [bar],
            s=78,
            edgecolors=INK,
            facecolors="white",
            linewidths=0.95,
            zorder=3,
        )
        ax.text(x, bar, "0", ha="center", va="center", fontsize=6.4, zorder=4)
        link([(mid, levels[-1]), (mid, high)])
        link([(mid, high), (branch, high)], RUST, 2.25)
        ax.text(
            (mid + branch) / 2,
            high + 0.32,
            r"$r$",
            color=RUST,
            ha="center",
            va="center",
            fontsize=9,
        )
        link([(branch, levels[0]), (branch, levels[shared - 1])])
        ax.scatter([mid, mid, branch], [bar, high, high], s=8, color=INK, zorder=3)
        for i, (name, h) in enumerate(zip(names, levels, strict=True)):
            link([(branch if i < shared else mid, h), (end, h)])
            ax.scatter(
                end,
                h,
                s=33 if i == 0 else 27,
                marker="s" if i == 0 else "o",
                facecolors=SEA if i == 0 else "white",
                edgecolors=SEA if i == 0 else INK,
                zorder=3,
                linewidths=1,
            )
            ax.text(
                end + 0.29,
                h,
                name,
                color=SEA if i == 0 else INK,
                ha="left",
                va="center",
                fontsize=8.3,
                fontweight="bold",
            )
    ax.axvline(5.2, ymin=0.06, ymax=0.98, lw=0.68, color=GRID)
    save(fig, "feeder", section)


def performance(data, section, zh):
    fig, (ax, bx) = plt.subplots(
        1, 2, figsize=(7.07, 1.93), gridspec_kw={"width_ratios": [1.35, 1]}
    )
    fig.subplots_adjust(left=0.065, bottom=0.235, right=0.982, top=0.83, wspace=0.22)
    table = [s for s in data["tables"]["designs"] if s["m"] == 4]
    eta = [s["percent"] for s in table]
    threshold = 300 / (sqrt(12) * table[-1]["weak_kw"])
    for a in (ax, bx):
        a.set_axisbelow(True)
        a.grid(axis="y", color=GRID, lw=0.55)
        a.set_xlabel("可调比例（%）" if zh else "Curtailable fraction (%)", labelpad=2)
        a.set_xticks(eta[::2])
        a.set_xlim(47, 103)
    ax.set_ylim(0.11, 0.266)
    ax.set_yticks([0.12, 0.16, 0.20, 0.24])
    ax.axvline(threshold, ls=":", lw=0.95, color=DIM)
    ax.text(
        threshold + 1.55,
        0.128,
        f"{threshold:.1f}%",
        color=DIM,
        va="baseline",
        fontsize=7.4,
    )
    ax.text(
        -0.1,
        1.1,
        "最坏平方距离" if zh else "Worst squared distance",
        fontweight="bold",
        transform=ax.transAxes,
        fontsize=8.7,
    )
    for col, label, color, fmt, ms in [
        ("phi", "鲁棒设计" if zh else "Robust", SEA, "-o", 4.6),
        ("equal", "限额均分" if zh else "Capped equal", RUST, "--s", 3.1),
        ("transfers", "双户均分" if zh else "Equal pairs", INK, ":^", 3.4),
    ]:
        ax.plot(
            eta,
            [s[col] for s in table],
            fmt,
            ms=ms,
            color=color,
            lw=1.5 if col == "phi" else 1.05,
            mfc=color if col == "phi" else "white",
            mew=0.8,
            label=label,
        )
    ax.legend(
        loc="lower right",
        frameon=False,
        fontsize=7.45,
        handlelength=2.3,
        handletextpad=0.55,
        labelspacing=0.15,
        borderaxespad=0.1,
    )
    it = [s["iterations"] for s in table]
    bx.bar(eta, it, color=[SEA if v < threshold else DIM for v in eta], width=3.3)
    bx.set_ylim(0, 17)
    bx.set_yticks([0, 4, 8, 12, 16])
    bx.text(
        -0.05,
        1.1,
        "锥规划求解器迭代次数" if zh else "Conic solver iterations",
        fontweight="bold",
        transform=bx.transAxes,
        fontsize=8.7,
    )
    for h, v in zip(eta, it, strict=True):
        bx.text(h, v + 0.35, str(v), ha="center", va="bottom", fontsize=7.1)
    save(fig, "performance", section)


def projected_costs(menu, x):
    mat = centered(menu.profiles() * np.sqrt(x)[:, None])
    signals = groups(menu.n) @ mat.T
    sq = ((signals[:, None, :] - signals[None, :, :]) ** 2).sum(axis=2)
    return sq[0], np.sort(sq[np.triu_indices(len(signals), 1)])


def balance(data, section, zh):
    fig, ax = plt.subplots(figsize=(3.46, 1.6))
    fig.subplots_adjust(left=0.137, bottom=0.18, right=0.983, top=0.78)
    design = data["cases"]["4"]["designs"]["60"]
    labels = ["1", "2", "3", "4", "12", "13", "14"]
    pos = np.arange(7)
    ax.set_xlim(-0.46, 6.46)
    ax.set_ylim(0.19, 0.321)
    ax.set_yticks([0.20, 0.23, 0.26, 0.29, 0.32])
    ax.set_axisbelow(True)
    ax.grid(axis="y", color=GRID, lw=0.5)
    ax.axvline(3.5, color=GRID, lw=0.8)
    for name, style, clr, delta in [
        ("equal", "s", RUST, -0.095),
        ("robust", "o", SEA, 0.095),
    ]:
        x = np.array([float(Q(q)) for q in design["plans"][name]])
        cuts, _ = projected_costs(complete(4), x)
        vals = cuts[[1, 2, 4, 8, 3, 5, 9]]
        ax.plot(
            pos + delta,
            vals,
            style,
            ms=4.2,
            mew=1,
            mfc="white" if name == "equal" else clr,
            color=clr,
            label=NAMES[name][int(zh)],
        )
        ax.hlines(min(vals), -0.4, 3.35, color=clr, lw=0.7, linestyle=":")
    ax.set_xticks(pos, labels)
    ax.legend(
        ncols=2,
        frameon=False,
        fontsize=7.8,
        handlelength=0.85,
        handletextpad=0.5,
        loc="lower center",
        bbox_to_anchor=(0.5, 1),
        columnspacing=1.3,
        borderaxespad=0.35,
    )
    save(fig, "balance", section)


def old_plans():
    # The old path menu is used only to explain a frequency reversal.
    h = (sqrt(2) - 1) / 2
    P = 1 - 2 * h
    q = 1 / sqrt(8)
    c, d = 2 * P * q * q, 2 * P * (q - 0.25)
    opt = np.array([h, P / 2 - h, P / 2 - h, h, c, d, c])
    return {"equal": np.ones(7) / 7, "robust": opt}


def geometry_check(data):
    """Auxiliary linear illustration. A pairwise exceedance count, not AC error."""
    rows = []
    for pct in (None, 60, 100):
        if pct is None:
            designs = old_plans()
            menu = path(4)
        else:
            case = data["cases"]["4"]["designs"][str(pct)]
            designs = {
                plan: np.array([float(Q(v)) for v in case["plans"][plan]])
                for plan in ("equal", "robust", "fitted")
            }
            menu = complete(4)
        for plan, x in designs.items():
            flat, sq = projected_costs(menu, x)
            assert len(sq) == 105 and abs(sum(x) - 1) < 1e-8
            if pct is None:
                assert abs(sq[0] - data["path_geometry"][plan]["minimum"]) < 1e-12
            else:
                assert abs(sq[0] - case["scores"][plan]["phi"]) < 1e-8
            row = dict(
                menu="seven" if pct is None else "ten",
                percent=pct,
                plan=plan,
                minimum=float(sq[0]),
                mean=float(sq.mean()),
                pairs=len(sq),
                at_min=int(np.sum(sq <= sq[0] + 1e-8)),
                near_flat=int(np.sum(flat[1:] <= sq[0] + 1e-8)),
            )
            for name, noise in [("base", 0.0005), ("half", 0.00025)]:
                sigma = 2 * 1.02**2 * noise / (0.00015 * sqrt(1800))
                # Sum ordered comparisons averaged over 15 possible truths.
                row[name] = sum(erfc(sqrt(d) / (2 * sqrt(2) * sigma)) for d in sq) / 15
            rows.append(row)
    return rows


def rivals(data, section, zh):
    fig, ax = plt.subplots(figsize=(5.93, 1.31))
    fig.subplots_adjust(left=0.094, bottom=0.249, right=0.974, top=0.948)
    ax.grid(axis="y", color=GRID, lw=0.55)
    ax.set_axisbelow(True)
    ax.set_ylim(0.162, 0.269)
    ax.set_yticks([0.18, 0.21, 0.24])
    ax.set_xlim(0.4, 38.7)
    ax.set_xticks([1, 8, 16, 22, 30, 38])
    for name, clr, ls in [
        ("equal", RUST, "-"),
        ("robust", SEA, "--"),
    ]:
        x = old_plans()[name]
        _, scores = projected_costs(path(4), x)
        ref = data["path_geometry"][name]
        assert abs(ref["mean"] - np.mean(scores)) < 1e-10
        assert np.sum(scores <= scores[0] + 1e-11) == ref["tight"]
        ax.step(range(1, 39), scores[:38], where="mid", color=clr, lw=1.6, ls=ls)
    ax.text(
        6, 0.234, "鲁棒设计" if zh else "Robust", ha="center", color=SEA, fontsize=9
    )
    ax.plot([6, 6], [0.229, 0.209], lw=0.75, color=SEA)
    ax.text(
        30,
        0.229,
        "七个动作均分" if zh else "Equal over seven actions",
        ha="center",
        color=RUST,
        fontsize=9,
    )
    ax.plot([30, 30], [0.242, 0.248], lw=0.75, color=RUST)
    save(fig, "rivals", section)


def tables(data, geometry, availability):
    out = {}
    tbl = data["tables"]
    row = {(s["m"], s["percent"]): s for s in tbl["designs"]}
    err = {(s["m"], s["percent"], s["plan"], s["sigma"]): s for s in tbl["errors"]}

    def num(key, v, dp=3):
        out[key] = f"{v:.{dp}f}"

    for m, p, key in [(2, 100, "Six"), (4, 60, "Ten")]:
        case = data["cases"][str(m)]
        d = row[m, p]
        for kind, field, h in [("Hist", "cap", 3), ("Slack", "min_slack", 3)]:
            num(key + kind, case["history"][field], h)
        num(key + "VLo", case["screen"]["minimum"], 5)
        num(key + "VHi", case["screen"]["maximum"], 5)
        for field, n in [
            ("Phi", "phi"),
            ("Eq", "equal"),
            ("Nom", "fitted"),
            ("Predict", "prediction"),
            ("Pair", "transfers"),
        ]:
            num(key + field, d[n], 5)
        num(key + "Gain", 100 * (d["phi"] / d["equal"] - 1), 2)
        num(key + "Rad", 100 * (sqrt(d["phi"] / d["equal"]) - 1), 2)
        num(key + "Limit", d["weak_kw"], 3)
        num(key + "P", d["solos"], 6)
        num(key + "A", (d["weak_kw"] / 3) ** 2, 6)
        for lang in ("En", "Zh"):
            lines = []
            for plan, labels in NAMES.items():
                v = err[m, p, plan, 0.0005]
                half = err[m, p, plan, 0.00025]
                assert not (v["ties"] or half["ties"])
                used = (
                    1
                    if plan == "reuse"
                    else case["designs"][str(p)]["scores"][plan]["used"]
                )
                if plan == "reuse":
                    lines.append(r"\midrule")
                fmt = rf"{labels[int(lang == 'Zh')]} & {100 * used:.1f} & {v['phi']:.5f} & {v['wrong']:,} & {v['rate'] * 100:.2f} & {half['wrong']:,}"
                lines.append(fmt + r"\\")
            out[key + "Rows" + lang] = "%\n" + "\n".join(lines)
    d = row[4, 100]
    num("CapacitySwitch", 300 / (sqrt(12) * d["weak_kw"]), 1)
    num("AllFit", 100 / sqrt(d["total_limits"]), 2)
    num("TotalCap", d["total_limits"], 5)
    num("LowPhi", row[4, 50]["phi"], 5)
    num("LowEff", 100 * row[4, 50]["budget"], 2)
    out["NSettings"] = str(len(row))
    counts = [r["iterations"] for r in row.values()]
    out["MinIt"] = str(min(counts))
    out["MaxIt"] = str(max(counts))
    assert max(r["gap"] for r in row.values()) < 1.11e-10
    assert max(abs(r["reference"] - r["phi"]) for r in row.values()) < 6e-10
    # Independently check the two formulae used to discuss uniform designs.
    for (m, p), v in row.items():
        a = (v["weak_kw"] / 3) ** 2
        x = [
            float(Q(k))
            for k in data["cases"][str(m)]["designs"][str(p)]["plans"]["equal"]
        ]
        q, t = min(a, max(x)), min(a, max(x) / 2)
        assert abs((m - 1) * t + q * (1 - q / sum(x[:m])) - v["equal"]) < 1.0e-11
        assert abs(min(1 / m, (m - 1) * a) - v["transfers"]) < 1.0e-11
    with (HERE / "results" / "paired.csv").open(encoding="utf8") as f:
        for rec in DictReader(f):
            if (rec["first"], rec["second"]) != ("robust", "equal"):
                continue
            tag = {0.00025: "Half", 0.0005: "Base"}.get(float(rec["sigma_v"]))
            if (
                tag
                and rec["controls"] == "4"
                and rec["r_mohm"] == "4"
                and rec["decoder"] == "profile"
            ):
                for k, col in [("Rob", "second_only"), ("Eq", "first_only")]:
                    out["Old" + tag + k] = (
                        f"{int(rec[col]) + int(rec['both_failed']):,}"
                    )
    for key in ["OldBaseRob", "OldBaseEq", "OldHalfRob", "OldHalfEq"]:
        assert key in out
    for r in geometry:
        if r["menu"] == "seven":
            code = "Eq" if r["plan"] == "equal" else "Rob"
            for field in ("base", "half", "mean"):
                num("Geo" + field.title() + code, r[field], 5)
    for acl in ("equal", "robust", "fitted"):
        for p in (60, 100):
            v = next(z for z in geometry if z["percent"] == p and z["plan"] == acl)
            assert abs(v["minimum"] - err[4, p, acl, 0.0005]["phi"]) < 1e-8
    for pct, tag in [(60, "Middle"), (100, "High")]:
        other = "equal" if pct == 60 else "fitted"
        rows = [
            r
            for r in tbl["counts"]
            if r["m"] == 4 and r["percent"] == pct and r["sigma"] == 0.0005
        ]
        diff = [
            next(r["wrong"] for r in rows if r["mask"] == i and r["plan"] == other)
            - next(r["wrong"] for r in rows if r["mask"] == i and r["plan"] == "robust")
            for i in range(15)
        ]
        out[tag + "MapsImproved"] = str(sum(v > 0 for v in diff))
        out[tag + "Delta"] = str(sum(diff))
        out[tag + "FlatDelta"] = str(abs(diff[0]))
    for check, tag in zip(availability, ["Six", "Ten"], strict=True):
        num(tag + "Guard", check["guard"], 5)
        num(tag + "GuardEq", check["guard_equal"], 5)
        num(tag + "GuardCost", 100 * (1 - check["guard"] / check["nominal"]), 1)
        num(tag + "GuardGain", 100 * (check["upper"] / check["guard_equal"] - 1), 2)
        out[tag + "FailedDays"] = str(check["violations"])
    content = "% Produced by cutprobe.paper from the checked device run.\n"
    for name, value in out.items():
        content += rf"\newcommand{{\{name}}}{{{value}}}" + "\n"
    return content


def main():
    cmd = ArgumentParser(description=__doc__)
    cmd.add_argument("folder", type=Path)
    cmd.add_argument(
        "--geometry",
        type=Path,
        help="optional CSV of the unit-resistance geometry diagnostic",
    )
    cmd.add_argument(
        "--headroom", type=Path, help="optional eight-noon demand-cap check"
    )
    args = cmd.parse_args()
    data = audit(args.folder)
    geometry = geometry_check(data)
    if args.geometry:
        args.geometry.write_text(csv_text(geometry), encoding="utf8", newline="\n")
    availability = across_noons(data)
    if args.headroom:
        args.headroom.write_text(csv_text(availability), encoding="utf8", newline="\n")
    macros = tables(data, geometry, availability)
    fonts = {f.name for f in fontManager.ttflist}
    local = next(
        (
            k
            for k in ("DengXian", "Noto Sans CJK SC", "Source Han Sans CN", "SimHei")
            if k in fonts
        ),
        None,
    )
    for section in ["report", "notes"]:
        zh = bool(section == "notes" and local)
        with plt.rc_context(STYLE):
            if zh:
                plt.rcParams["font.family"] = [local, "DejaVu Sans"]
            feeder(section, zh)
            performance(data, section, zh)
            balance(data, section, zh)
            if section == "notes":
                rivals(data, section, zh)
        f = HERE / section / "generated.tex"
        if not f.exists() or f.read_text(encoding="utf8") != macros:
            f.write_text(macros, encoding="utf8", newline="\n")
    print(
        "Rebuilt English and Chinese tables and figures. Chinese labels:",
        local or "English fallback",
    )


if __name__ == "__main__":
    main()
