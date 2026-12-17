"""Supplementary checks, kept separate from the original files and tables.

Run from comp9602_probe with the existing locked inputs and a verified
cutprobe.study result. The follow-up reuses the same AC draws and policies.
"""

from argparse import ArgumentParser
from dataclasses import replace
from fractions import Fraction
from itertools import combinations
from math import sqrt
from pathlib import Path

import numpy as np
from threadpoolctl import threadpool_limits

from probe.replay import physical, truth_audit
from .alternatives import (
    all_cuts,
    centered,
    controller_groups,
    cut_label,
    grouped_plan,
    uniform_profile,
)
from .design import Menu, path, simplex, solve, worst
from .feeder import (
    DELTA,
    K,
    NOISE,
    PS,
    READINGS,
    TRIALS,
    check,
    currents,
    decide,
    history,
    topo,
)
from .reference import groups
from .study import audit, csv_text

# Only the random fast-reading error is rescaled. The history is unchanged.
FACTORS = (0, 0.5, 1, 2)
RESISTANCES = (4, 8, 16)


def controller_menu(sizes):
    """The command graph has a clique for each independent controller."""
    edges = []
    n = 0
    for size in sizes:
        edges.extend(combinations(range(n, n + size), 2))
        n += size
    return Menu(n, tuple(range(n)), tuple(edges))


def alternatives():
    cases = {
        "six": path(2),
        "path": path(4),
        "ring": path(4, close=True),
        "star": Menu(4, tuple(range(4)), ((0, 1), (0, 2), (0, 3))),
        "cycle_leaf": Menu(4, tuple(range(4)), ((0, 1), (1, 2), (0, 2), (2, 3))),
        "bow_tie": Menu(
            5, tuple(range(5)), ((0, 1), (0, 2), (1, 2), (2, 3), (2, 4), (3, 4))
        ),
        "two_by_three": Menu(
            5, tuple(range(5)), tuple((i, j) for i in range(2) for j in range(2, 5))
        ),
        "groups_1_2": controller_menu((1, 2)),
        "groups_2_2": controller_menu((2, 2)),
        "groups_1_3": controller_menu((1, 3)),
        "groups_2_3": controller_menu((2, 3)),
        "groups_2_2_3": controller_menu((2, 2, 3)),
        "path8": path(8),
    }
    rows = []
    for key, menu in cases.items():
        lp = solve(menu)
        val, x = all_cuts(menu)
        recomputed = float(worst(menu, simplex(x))[0])
        pure = solve(Menu(menu.n, (), menu.edges))
        vals = [val, recomputed]
        small = scalar = ""
        if key.startswith("groups_"):
            sizes = [int(t) for t in key.split("_")[1:]]
            small = controller_groups(sizes)[0]
            scalar = grouped_plan(sizes)[0]
            vals.extend([small, scalar])
        for v in vals:
            check(
                float(lp.lower) - 1e-8 <= v <= float(lp.upper) + 1e-8,
                "Direct conic mismatch",
            )
        rows.append(
            dict(
                graph=key,
                controls=menu.n,
                edges=len(menu.edges),
                cones=2 ** (menu.n - 1) - 1,
                lp_rounds=len(lp.trace),
                lower=float(lp.lower),
                upper=float(lp.upper),
                all_cuts=val,
                rechecked=recomputed,
                group_value=small,
                group_bisection=scalar,
                solo_only=(menu.n - 1) / menu.n**2,
                transfers_lower=float(pure.lower),
                transfers_upper=float(pure.upper),
                solo_share=float(sum(x[: menu.n])),
            )
        )
    return rows


def signatures(y, u):
    """Small exact baseline for the graph decision, with explicit tie counts."""
    a = centered(u)
    g = groups(a.shape[1]) @ a.T
    scores = 2 * (y @ g.T) - np.sum(g**2, axis=1)
    wins = scores.argmax(axis=1)
    best = np.partition(scores, -2, axis=1)[:, -2:]
    wins[best[:, 1] - best[:, 0] <= 1.0e-11] = -1
    # Check an actual graph cut for one observation per configuration.
    winner = cut_label(a, y[0])
    check(scores[0].max() - scores[0, winner] < 1e-10, "Graph decision differs")
    return wins


def policy_book(m, old):
    plans = {k: tuple(map(Fraction, v)) for k, v in old["plans"].items()}
    if m == 4:
        # Order is (1,2,3,4,12,23,34,14). Keep the other two slots idle.
        plans["groups_equal"] = simplex([1, 1, 1, 1, 1, 0, 1, 0])
        plans["groups_opt"] = simplex([2, 2, 2, 2, 1, 0, 1, 0])
    return plans


def paired_summary(first, second, f, trials):
    """Count opposing outcomes for the same map and standardized draws."""
    a, b = trials[first, f], trials[second, f]
    both = int((a & b).sum())
    return np.array([both, a.sum() - both, b.sum() - both, (~(a | b)).sum()], dtype=int)


def probe_scores(m, old, pairs):
    ctx, hist = history(m)
    case, h, trees, members, group, controls, meter = ctx
    menu = path(m, close=True)
    plans = policy_book(m, old)
    commands = {k: currents(menu, x, controls, h.model.n) for k, x in plans.items()}
    rows = []
    for mask, tree in enumerate(trees):
        rng = np.random.default_rng([NOISE, 31, m, mask])
        size = (TRIALS, 2, menu.size, 2)
        normal = rng.standard_normal(size) / sqrt(READINGS)
        chi = rng.chisquare(READINGS - 1, size) / READINGS
        for r in RESISTANCES if mask else [0]:
            sim = topo.Simulator(
                replace(case.simulator.f, shared=members(mask), r_shared=r / 1000)
            )
            args = replace(h.inputs, group=group(mask)) if mask else h.inputs
            trial = replace(case, inputs=args, simulator=sim)
            test = replace(h, inputs=args, trees=(trees[0], tree if mask else trees[1]))
            truth = truth_audit(trial, test, hist["cap"])
            hardware = sim.meters.base
            gain = np.r_[hardware.v0_gain, hardware.v_gain[meter]]
            check(hardware.v_noise == PS.sigma_v == 0.0005, "Unexpected baseline noise")
            correct = {}
            for name, (q, u) in commands.items():
                ac = physical(trial, test, np.vstack((u, -u)))
                check(all(a["ok"] for a in ac.checks), "Out of operating limits")
                v2 = ac.voltages[:, [0, meter + 1]].reshape(2, menu.size, 2) ** 2
                if r in (0, 4) and name in old["plans"]:
                    orig = old["replay"]["cases"][mask]["methods"][name]
                    np.testing.assert_allclose(v2, orig["voltage2"], atol=2e-13, rtol=0)
                for f in FACTORS:
                    k = TRIALS if f else 1
                    sigma = PS.sigma_v * f
                    factors = (1 + gain + sigma * normal[:k]) ** 2 + sigma**2 * chi[:k]
                    v = factors * v2
                    drops = v[..., 0] - v[..., 1]
                    y = (drops[:, 0] - drops[:, 1]) / (2 * DELTA)
                    profile = decide(y, q)
                    if m == 4 and r in (0, 4) and f:
                        correct[name, f] = profile == mask
                    fixed = signatures(y, q / K)
                    if name == "solo":
                        # Remove the roundoff safety factor applied by currents().
                        rel = q[0, 0] * sqrt(m) / K
                        subset = uniform_profile(y[0, :m] / rel)
                        label = (
                            -1
                            if subset is None
                            else sum(1 << i for i in np.flatnonzero(subset))
                        )
                        check(label == profile[0], "Sorted profile differs")
                    if r in (0, 4) and f == 1 and name in old["plans"]:
                        check(
                            np.array_equal(
                                np.bincount(profile + 1, minlength=len(trees) + 1),
                                orig["counts"],
                            ),
                            "Original predictions changed",
                        )
                    for decoder, pred in [("profile", profile), ("floor", fixed)]:
                        hits = int(np.sum(pred == mask))
                        tied = int(np.sum(pred < 0))
                        rows.append(
                            dict(
                                controls=m,
                                mask=mask,
                                r_mohm=r,
                                true_in_history=int(truth["truth_in_set"]),
                                sigma_v=sigma,
                                plan=name,
                                decoder=decoder,
                                draws=k,
                                right=hits,
                                wrong=k - hits - tied,
                                undecided=tied,
                            )
                        )
            if correct:
                for first, second in [
                    ("robust", "equal"),
                    ("robust", "fitted"),
                    ("ring", "robust"),
                    ("groups_opt", "groups_equal"),
                ]:
                    for f in FACTORS[1:]:
                        key = first, second, f
                        pair = paired_summary(first, second, f, correct)
                        pairs[key] = pairs.get(key, 0) + pair
    return rows


def paired_table(pairs, summary):
    for (first, second, f), (both, win, loss, neither) in pairs.items():
        names = {
            row["plan"]: row
            for row in summary
            if row["controls"] == 4
            and row["r_mohm"] == 4
            and row["sigma_v"] == f * PS.sigma_v
            and row["decoder"] == "profile"
        }
        total = both + win + loss + neither
        check(
            names[first]["right"] == both + win
            and names[second]["right"] == both + loss
            and total == 15 * TRIALS,
            "Pairing mismatch",
        )
        yield dict(
            controls=4,
            r_mohm=4,
            decoder="profile",
            sigma_v=f * PS.sigma_v,
            first=first,
            second=second,
            draws=total,
            both_right=both,
            first_only=win,
            second_only=loss,
            both_failed=neither,
        )


def aggregate(rows, m, old):
    for name, x in policy_book(m, old).items():
        phi = float(worst(path(m, close=True), x)[0])
        for r in RESISTANCES:
            for f in FACTORS:
                for decoder in ["profile", "floor"]:
                    data = [
                        t
                        for t in rows
                        if t["plan"] == name
                        and t["r_mohm"] in [0, r]
                        and t["decoder"] == decoder
                        and t["sigma_v"] == f * PS.sigma_v
                    ]

                    def total(k):
                        return sum(a[k] for a in data)

                    count = total("draws")
                    check(
                        len(data) == 2**m - 1
                        and total("right") + total("wrong") + total("undecided")
                        == count,
                        "Incomplete count",
                    )
                    yield dict(
                        controls=m,
                        r_mohm=r,
                        sigma_v=f * PS.sigma_v,
                        plan=name,
                        decoder=decoder,
                        phi=phi,
                        maps=len(data),
                        true_in_history=total("true_in_history"),
                        draws=count,
                        right=total("right"),
                        wrong=total("wrong"),
                        undecided=total("undecided"),
                        error=1 - total("right") / count,
                        worst=max(1 - a["right"] / a["draws"] for a in data),
                    )


def run(original, folder):
    data = audit(original)
    folder.mkdir(parents=True, exist_ok=False)
    checks = alternatives()
    full, summary, pairs = [], [], {}
    for m in (2, 4):
        old = data["feeders"][str(m)]
        rows = probe_scores(m, old, pairs)
        full.extend(rows)
        summary.extend(aggregate(rows, m, old))
    for key, rows in (
        ("alternative_graphs", checks),
        ("noise", summary),
        ("noise_by_map", full),
        ("paired", list(paired_table(pairs, summary))),
    ):
        (folder / (key + ".csv")).write_text(
            csv_text(rows), encoding="utf8", newline="\n"
        )
        print(key, len(rows))
    print("s-t cuts matched the best enumerated scores in", len(full) // 2, "samples")
    print("Original AC predictions matched per policy and map.")


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("original", type=Path)
    p.add_argument("folder", type=Path)
    args = p.parse_args()
    with threadpool_limits(limits=1):
        run(args.original, args.folder)
