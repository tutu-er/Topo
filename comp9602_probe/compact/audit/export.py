"""Rebuild the report tables and numerical curves. No files from the Topo project."""

import csv
from pathlib import Path

import numpy as np

from checks import one_trial
from evidence import generate, records, small_checks
from examples import bounds, capped, case, compare, frontier, price_curve
from robust import design

OUT = Path(__file__).resolve().parents[1] / "results"


def write(name, rows):
    rows = list(rows)
    with (OUT / f"{name}.csv").open("w", encoding="utf8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print(name, len(rows))


def matrices(q, sd, price, mode, names):
    for j, (u, w) in enumerate(zip(q.U, q.W)):
        for t, (a, b) in enumerate(zip(u, w), start=1):
            yield dict(
                k=len(sd),
                mode=mode,
                method=q.method,
                price=price[j],
                sd_if_known=sd[j] if mode == "known" else "",
                lateral=names[j],
                trial=t,
                u=float(a),
                w=float(b),
                cost=price[j] * a * a,
                power=b * b,
            )


def plans(known):
    for k, names in ((2, "AB"), (4, "ABCE")):
        sd, price = case(k)
        if known:
            for caps, prices in [(sd, price), (sd[::-1], price), (sd, np.ones(k))]:
                q = design(caps, prices, mode="known")
                yield from matrices(q, caps, prices, "known", names)
        else:
            for rule in ("mean", "robust"):
                yield from matrices(design(sd, price, mode=rule), sd, price, rule, names)
            if k == 4:
                yield from matrices(capped(), sd, price, "avg<=2", names)
                prices = np.array([2, 2, 2, 1])
                yield from matrices(design(sd, prices), sd, prices, "robust", names)


def ceiling():
    for k in range(3, 13):
        v = np.ones(k)
        price = np.ones(k)
        opt = design(v, price, mode="known").lower
        single = min((1 + 1 / j) / (k - j) for j in range(1, k))
        yield dict(
            case="unit",
            k=k,
            n=1,
            single=single,
            unlimited=opt,
            saving_pct=100 * (1 - opt / single),
        )
    for label, v, price, n in [
        ("five_two_clean", [1, 1, 9, 9, 9], [1] * 5, 1),
        ("costs", [1, 2, 2], [1, 2, 2], 1),
        ("extra_reference", [1] * 4, [1] * 4, 2),
        ("two_laterals", [1] * 2, [1] * 2, 1),
    ]:
        sd = np.sqrt(v)
        opt = design(sd, price, n, "known").lower
        single = one_trial(sd, price, n, True)
        yield dict(
            case=label,
            k=len(sd),
            n=n,
            single=single,
            unlimited=opt,
            saving_pct=100 * (1 - opt / single),
        )


def main():
    OUT.mkdir(exist_ok=True)
    main_rows, macros = [], []
    for k, word in [(2, "Six"), (4, "Ten")]:
        for ratio in (1.0, 1.1, 2.0, 3.0, 4.0):
            sd, price = case(k, ratio)
            r = compare(k, ratio)
            r.update(
                single_worst=one_trial(sd, price),
                budget_mean_worst=16 * r["mean_worst"],
                budget_robust=16 * r["robust_worst"],
            )
            main_rows.append(r)
            if ratio in (1.1, 2.0, 4.0):
                tag = {1.1: "Small", 2.0: "Base", 4.0: "Large"}[ratio]
                for key, name in [
                    ("mean_avg", "Avg"),
                    ("mean_worst", "Exposed"),
                    ("robust_worst", "Risk"),
                    ("robust_avg", "Paid"),
                    ("reuse_worst", "Reuse"),
                    ("saving_pct", "Save"),
                    ("premium_pct", "Premium"),
                    ("redesign_pct", "Extra"),
                ]:
                    z = 0.0 if abs(r[key]) < 1e-10 else r[key]
                    digits = 2 if key.endswith("pct") else 5
                    macros.append(f"\\newcommand{{\\{name}{tag}{word}}}{{{z:.{digits}f}}}")
    macros.append(f"\\newcommand{{\\CappedRisk}}{{{capped().lower:.6f}}}")
    macros.append(f"\\newcommand{{\\CappedSave}}{{{100 * (1 - capped().lower / 2.75):.2f}}}")
    write("energy", main_rows)
    write("matrices", plans(False))
    write("early_plans", plans(True))
    write("threshold", ceiling())
    write("sensitivity", (r for k in (2, 4) for r in price_curve(k)))
    write(
        "stress", (compare(k, 2.0, tau) for k in (2, 4) for tau in (1.0, 1.25, 1.5, 2.0, 3.0, 4.0))
    )
    write("iterations", (r for ratio in (3.0, 4.0, 6.0) for r in bounds(ratio)))
    write("frontier", (r for k in (2, 4) for r in frontier(k)))
    generate()
    rc, peak, third = small_checks()

    def macro(name, value, digits=2):
        macros.append(f"\\newcommand{{\\{name}}}{{{value:.{digits}f}}}")

    macro("CrossPrice", rc, 6)
    macro("PairLimit", 100 * peak, 6)
    macro("ThirdLimit", 100 * third, 6)
    study = records("many")
    assert len(study) == 240
    macro("FoldMax", max(float(r["third_upper"]) for r in study), 4)
    for family, code in (("list", "List"), ("aligned", "Aligned"), ("shuffled", "Shuffled")):
        data = [r for r in study if r["family"] == family]
        assert len(data) == 80
        for key, prefix in (
            ("saved_pair", "Pair"),
            ("saved_menu", "Menu"),
            ("folded_vs_menu", "Folded"),
            ("paid_min", "PaidLo"),
            ("paid_max", "PaidHi"),
            ("protected_min", "PriceLo"),
            ("protected_max", "PriceHi"),
        ):
            macro(prefix + code, np.median([float(r[key]) for r in data]))
        for eps, word in [(0.01, "One"), (0.05, "Five")]:
            macro(
                word + code,
                sum(1 - float(r["cone_lower"]) / float(r["menu"]) <= eps for r in data),
                0,
            )
    trials = records("comparison")
    assert len(trials) == 240
    for family, code in (("aligned", "Aligned"), ("shuffled", "Shuffled")):
        rows = [r for r in trials if r["family"] == family]
        assert len(rows) == 80
        for key, prefix in (
            ("vs_half", "RuleHalf"),
            ("vs_prefix", "RulePrefix"),
            ("vs_single_low", "RuleSingle"),
            ("premium_low", "MeanFrom"),
            ("premium_high", "MeanTo"),
        ):
            macro(prefix + code, np.median([float(r[key]) for r in rows]))
        macro("TrialPeak" + code, max(float(r["vs_single_high"]) for r in rows))
        macro("FeeTwo" + code, sum(r["fee2"] == "two" for r in rows), 0)
    (OUT / "values.tex").write_text("\n".join(macros) + "\n", encoding="ascii", newline="\n")


if __name__ == "__main__":
    main()
