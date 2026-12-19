"""Reproduce the heterogeneous stress test: python many.py (no Topo data required)."""

import csv
from pathlib import Path

import numpy as np

from allocation import Experiment, optimize
from screen import screen
from strategies import fold

SIZES = (16, 32, 64, 128)
SEEDS = range(96020, 96030)
FAMILIES = ("list", "aligned", "shuffled")


def instance(k, n, seed, family):
    """Paired cases. The only randomness is two independent, reproducible permutations."""
    if family not in FAMILIES or k < 4 or k % 4:
        raise ValueError("Choose a positive multiple of four and a documented family.")
    rng = np.random.default_rng(seed)
    price = np.geomspace(1.0, 9.0, k)
    base = rng.permutation(price)
    other = rng.permutation(base)
    if family == "list":
        return Experiment(price, base + other / 2, n)
    extra = 2 * (base if family == "aligned" else other)
    return Experiment(price, base, n, extra, k // 4)


def verify(case, plan):
    """Original constraints, global risk, and the cost of one common upstream signal."""
    U, W = plan.U, plan.W
    assert U.shape == W.shape and U.shape[0] == case.k and U.shape[1] <= 3
    error = max(
        abs((U**2).sum(axis=1) @ case.price - 1),
        np.max(np.abs((U * W).sum(axis=1))),
        abs(W.sum(axis=0) @ U.sum(axis=0) - 1),
    )
    if error > 1e-8:
        raise ArithmeticError(f"Primal residual {error}")
    return error


def evaluate(k, n, seed, family, fallback=True):
    case = instance(k, n, seed, family)
    plan, meta = optimize(case, exact_fallback=fallback)
    pair, single, menu, mean = screen(case)
    err = max(verify(case, q) for q in (plan, pair, single, menu, mean))
    r1, rp, rs, rm = (case.risk(q.W) for q in (single, pair, menu, mean))
    if case.risk(menu.W) < case.risk(plan.W):
        plan = menu
    U, L = case.risk(plan.W), meta["lower"]
    two = fold(plan, case.price)
    err = max(err, verify(case, two))
    V2 = case.risk(two.W)
    if two.U.shape[1] > 2 or V2 < L * (1 - 1e-7):
        raise ArithmeticError("Check the two-trial reconstruction.")
    if L > U * (1 + 1e-7):
        raise ArithmeticError("Lower bound exceeds feasible risk")
    avg = case.risk(plan.W, True)
    AL, AU = mean.lower, min(case.risk(mean.W, True), avg)
    if not 0 < AL <= AU * (1 + 1e-8):
        raise ArithmeticError("Inconsistent mean bracket")
    return dict(
        k=k,
        n=n,
        seed=seed,
        family=family,
        **meta,
        physical_residual=err,
        selected=plan.method,
        selected_trials=plan.U.shape[1],
        risk=U,
        relative_gap=U / L - 1,
        folded=V2,
        third_upper=100 * (1 - L / V2),
        folded_vs_menu=100 * (1 - V2 / rs),
        average=avg,
        A_lower=AL,
        A_upper=AU,
        mean_rule=mean.method,
        mean_worst=rm,
        pair=rp,
        one_prefix=r1,
        menu=rs,
        menu_rule=menu.method,
        saved_pair=100 * (1 - U / rp),
        saved_menu=100 * (1 - U / rs),
        saved_menu_upper=100 * (1 - L / rs),
        saved_mean=100 * (1 - U / rm),
        paid_min=100 * (avg / AU - 1),
        paid_max=100 * (avg / AL - 1),
        protected_min=100 * (L / AU - 1),
        protected_max=100 * (U / AL - 1),
    )


def trials():
    for k in SIZES:
        for n in (1, k // 4):
            for seed in SEEDS:
                for family in FAMILIES:
                    yield evaluate(k, n, seed, family)


def write(path, rows):
    path = Path(path)
    path.parent.mkdir(exist_ok=True, parents=True)
    with path.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        for r in rows:
            writer.writerow(
                {
                    q: format(x, ".12g") if isinstance(x, (float, np.floating)) else x
                    for q, x in r.items()
                }
            )


def summary(rows):
    for k in SIZES:
        for n in (1, k // 4):
            for family in FAMILIES:
                group = [r for r in rows if (r["k"], r["n"], r["family"]) == (k, n, family)]
                stats = {
                    s: np.median([r[s] for r in group])
                    for s in (
                        "saved_pair",
                        "saved_menu",
                        "saved_mean",
                        "paid_min",
                        "paid_max",
                        "protected_min",
                        "protected_max",
                        "iterations",
                    )
                }
                gains = [r["saved_menu"] for r in group]
                yield dict(
                    k=k,
                    n=n,
                    family=family,
                    N=len(group),
                    **stats,
                    low=min(gains),
                    high=max(gains),
                    max_gap=max(abs(r["relative_gap"]) for r in group),
                    max_third=max(r["third_upper"] for r in group),
                )


if __name__ == "__main__":
    out = Path(__file__).resolve().parent / "results"
    rows = list(trials())
    write(out / "many.csv", rows)
    write(out / "summary.csv", list(summary(rows)))
    print(
        len(rows), "matched problems. Max recovered gap", max(abs(r["relative_gap"]) for r in rows)
    )
    print("Full SDP calls", sum(r["sdp_status"] != "unused" for r in rows))
    print("Largest third-trial saving bound (%)", max(r["third_upper"] for r in rows))
    for family in FAMILIES:
        group = [r for r in rows if r["family"] == family]
        print(
            family,
            "median reduction vs two patterns and enhanced menu (%)",
            *(round(np.median([r[key] for r in group]), 3) for key in ("saved_pair", "saved_menu")),
        )
