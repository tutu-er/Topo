"""Reproduce the small design comparison with independent checks. Run from the parent."""

import argparse
import csv
from fractions import Fraction as Q
from hashlib import sha256
from importlib.metadata import version
import json
from pathlib import Path
import platform
from time import perf_counter

import numpy as np
from threadpoolctl import threadpool_limits

from silent.history import audit, data
from silent.decision_check import check_rules

from .comparisons import controls
from .evidence import certify, unequal
from .model import Game, solve, evaluate, uniform_bounds, outward
from .policy import Plan
from .scores import confirm_scores
from .reference import full_sdp, history_refit, worst, masks, pairs


CAPS = ("1", "1.5", "2", "3", "4")
TOL = Q(1, 10**12)
CONIC = 1e-8
TARGET = 16
HERE = Path(__file__).resolve().parent


def as_json(x):
    if isinstance(x, Q):
        return str(x)
    if isinstance(x, np.ndarray):
        return x.tolist()
    if isinstance(x, np.generic):
        return x.item()
    raise TypeError(type(x))


def write_json(path, x):
    text = json.dumps(x, default=as_json, ensure_ascii=True, allow_nan=False, indent=2)
    path.write_text(text + "\n", encoding="utf8", newline="\n")


def write_csv(path, items):
    with path.open("w", encoding="utf8", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=items[0], lineterminator="\n")
        wr.writeheader()
        wr.writerows(items)


def inputs(homes):
    case = data(homes)
    path = HERE.parent / "silent" / "data" / f"homes{homes}.json"
    digest = sha256(path.read_bytes().replace(b"\r\n", b"\n")).hexdigest()
    return case, dict(
        sha256_lf=digest,
        revision=case["revision"],
        seed=case["seed"],
        meters=case["meters"],
        inside=case["inside"],
        **audit(case),
    )


def trace(name, run):
    return [
        dict(
            case=name,
            step=i,
            rho_lo=b.left.rho,
            rho_hi=b.right.rho,
            mix=float(b.mix),
            lower=f"{float(b.lower):.16g}",
            upper=f"{float(b.upper):.16g}",
            gap=f"{float(b.gap):.12g}",
        )
        for i, b in enumerate(run.trace)
    ]


def sdp_and_history(case, game, w, u, blind, gain, tol):
    variants = pairs(w) if blind else w
    target = np.full(game.k, 1 / float(game.variance())) if blind else w[0]
    checks = {
        "inner_sdp": full_sdp(variants, game.n, limit=4, tol=tol),
        "outer_sdp": full_sdp(variants, game.n, limit=30, tol=tol),
        "history": history_refit(case, u, target, tol=tol),
    }
    for label, row in checks.items():
        row["abs_error"] = abs(gain - row["value"])
        if "scs" in row:
            row["scs"]["abs_error"] = abs(gain - row["scs"]["value"])
            if row["scs"]["abs_error"] > 2e-7:
                raise ArithmeticError(("Secondary check", label, row))
        if row["abs_error"] > 2e-7:
            raise ArithmeticError((label, row))
    return checks


def example(case, cap, tol):
    homes = case["homes"]
    name = f"h{homes}-c{cap}"
    k = len(case["inside"])
    g = Game.with_cap(k, cap, n=len(case["meters"]) - k)
    masks_all = masks(g)
    start = perf_counter()
    run = solve(g, TOL)
    solver = perf_counter() - start
    b = run.last
    plan = Plan.tagged(run)
    blind = Plan.untagged(g)
    opt = float(b.lower)
    fblind = TARGET / blind.energy
    inv = uniform_bounds(g)
    np.testing.assert_allclose(float(inv[0]), 1 / fblind, atol=1e-14, rtol=2e-14)
    checks = {}
    all_plans = controls(g)
    all_plans["tagged"] = dict(probe=plan.inputs / np.sqrt(plan.energy), gain=opt)
    all_plans["blind"] = dict(probe=blind.inputs / np.sqrt(blind.energy), gain=fblind)
    for tag, item in all_plans.items():
        f = item["gain"]
        u = item["probe"]
        np.testing.assert_allclose(np.sum(u * u), 1, atol=1e-13, rtol=0)
        sweep = pairs(masks_all) if tag == "blind" else masks_all
        refits = [worst(u, sweep, g.n, L) for L in (4, 30)]
        np.testing.assert_allclose(refits, f, atol=3e-11, rtol=0)
        if item["gain"] > float(b.upper) + 1e-11:
            raise ArithmeticError("Control exceeds upper bound")
        item.update(
            refits=refits,
            energy=TARGET / f if f else None,
            risk_at_tagged_budget=1 / (2 + plan.energy * f / 2),
            saving_pct=100 * (1 - f / opt),
        )
        if tag in ("tagged", "blind"):
            checks[tag] = sdp_and_history(case, g, masks_all, u, tag == "blind", f, tol)
    np.testing.assert_allclose(
        all_plans["blind"]["probe"],
        all_plans["same_input"]["probe"],
        atol=1e-14,
        rtol=0,
    )
    flags = masks_all[0]
    laws = {}
    for i, w in enumerate(masks_all):
        tagged_pair = certify(plan, w, w)
        blind_pair = certify(blind, w, np.where(w == 1, float(g.eta), 1.0))
        if i == 0:
            laws.update(
                tagged=tagged_pair,
                blind=blind_pair,
                concentrated=unequal(g, blind, flags),
            )
    check_values = [r for sub in checks.values() for r in sub.values()]

    def show(what):
        return f"{all_plans[what]['energy']:.8f}"

    def save(what):
        return f"{max(0.0, all_plans[what]['saving_pct']):.6f}"

    row = dict(
        case=name,
        homes=homes,
        k=k,
        n=g.n,
        bad=g.bad,
        cap=cap,
        eta=g.eta,
        masks=len(masks_all),
        share=f"{plan.share:.9f}",
        rho=f"{float(b.best.rho):.9f}",
        gain=f"{opt:.12f}",
        tagged=show("tagged"),
        blind=show("blind"),
        single=show("single"),
        senders=all_plans["single"]["senders"],
        diagonal=show("diagonal"),
        old_pair=show("old_pair"),
        retuned_pair=show("retuned_pair"),
        old_dense=show("old_dense"),
        same_input=show("same_input"),
        save_blind=save("blind"),
        save_single=save("single"),
        save_diagonal=save("diagonal"),
        save_old_pair=save("old_pair"),
        save_retuned_pair=save("retuned_pair"),
        save_old_dense=save("old_dense"),
        save_same_input=save("same_input"),
        blind_error_pct=f"{100 * all_plans['blind']['risk_at_tagged_budget']:.6f}",
        steps=run.steps,
        gap=f"{float(b.gap):.7g}",
        max_abs_error=f"{max(x['abs_error'] for x in check_values):.7g}",
        reduced=sum(x["status"] != "optimal" for x in check_values),
    )
    cert = dict(
        left=vars(b.left),
        right=vars(b.right),
        adversarial_mix=b.mix,
        lower=b.lower,
        upper=b.upper,
        energy=outward(run.energy(), 13),
        blind_energy=outward([TARGET * y for y in inv], 13),
    )
    scores = confirm_scores(plan, masks_all)
    np.testing.assert_allclose(scores["fixed_energy"], blind.energy, atol=1e-12, rtol=0)
    result = dict(
        certificate=cert, methods=all_plans, checks=checks, laws=laws, scores=scores
    )
    runtime = dict(
        case=name,
        bisection_seconds=f"{solver:.6f}",
        total_seconds=f"{perf_counter() - start:.6f}",
    )
    return row, result, trace(name, run), runtime


def other_budgets():
    """Avoid attributing the special blind result to general budgets."""
    rows = []
    for k in (2, 3, 4, 5):
        for bad in range(k + 1):
            g = Game.with_cap(k, 3, bad=bad)
            s = solve(g, TOL)
            y = evaluate(g, s.last.best.rho)
            best_one, p = g.single()
            fixed = confirm_scores(Plan.tagged(s), masks(g))
            rows.append(
                dict(
                    k=k,
                    n=1,
                    bad=bad,
                    cap=3,
                    share=f"{float(y.share):.8f}",
                    tagged=f"{float(s.energy()[1]):.8f}",
                    single=f"{float(16 / best_one):.8f}",
                    senders=p,
                    fixed_score=f"{fixed['fixed_energy']:.8f}",
                    save_fixed=f"{max(0.0, 100 * (1 - float(s.energy()[1]) / fixed['fixed_energy'])):.6f}",
                    score_rank=fixed["score_rank"],
                    save_single=f"{100 * float(1 - best_one / y.gain):.6f}",
                    steps=s.steps,
                )
            )
    return rows


def main():
    cmd = argparse.ArgumentParser(description=__doc__)
    cmd.add_argument("directory", type=Path)
    cmd.add_argument(
        "--strict", action="store_true", help="run conic diagnostics at 1e-9"
    )
    args = cmd.parse_args()
    tol = 1e-9 if args.strict else CONIC
    out = args.directory
    out.mkdir(exist_ok=True, parents=True)
    versions = {
        x: version(x)
        for x in (
            "numpy",
            "scipy",
            "clarabel",
            "scs",
            "cvxpy",
            "matplotlib",
            "threadpoolctl",
            "pytest",
        )
    }
    versions["python"] = platform.python_version()
    env = dict(
        packages=versions,
        precision="exact Fraction for all design bounds",
        alpha=0.10,
        target_gap=TOL,
        conic_tolerance=tol,
        independent_abs_tolerance=2e-7,
        nominal_std=1,
        sd_cap_grid=CAPS,
    )
    write_json(out / "environment.json", env)
    all_cases = {}
    audits = []
    summary = []
    steps = []
    times = []
    with threadpool_limits(limits=1):
        write_json(out / "decision.json", check_rules())
        for size in (6, 10):
            case, checks = inputs(size)
            audits.append(checks)
            for c in CAPS:
                row, values, trace_rows, elapsed = example(case, c, tol)
                all_cases[row["case"]] = values
                summary.append(row)
                steps.extend(trace_rows)
                times.append(elapsed)
                print(
                    row["case"],
                    row["tagged"],
                    row["blind"],
                    row["save_blind"],
                    "steps",
                    row["steps"],
                    "reduced",
                    row["reduced"],
                    flush=True,
                )
    write_json(out / "history.json", audits)
    write_json(out / "designs.json", all_cases)
    write_csv(out / "summary.csv", summary)
    write_csv(out / "budgets.csv", other_budgets())
    write_csv(out / "trace.csv", steps)
    write_csv(out / "time.csv", times)


if __name__ == "__main__":
    main()
