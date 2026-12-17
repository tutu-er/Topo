"""Check nonnegative net demand at the simulated noon forecast.

This secondary check reuses the original AC replay, gains, operating
point, noise (0.05%), historical screen and windows. It does not change
the archived experiment or imply actual export contracts.
"""

from argparse import ArgumentParser
from dataclasses import dataclass
from math import ceil, inf
from pathlib import Path

import numpy as np
from threadpoolctl import threadpool_limits

from .alternatives import all_cuts, centered
from .design import path
from .feeder import BASE, K, PS, TRIALS, check, history, replay
from .reference import groups
from .review import policy_book
from .study import audit, csv_text


@dataclass
class ReusedSlots:
    """Explicit action rows after reassignment of idle windows."""

    rows: np.ndarray

    @property
    def n(self):
        return self.rows.shape[1]

    @property
    def size(self):
        return len(self.rows)

    def profiles(self):
        return self.rows


def split_slots(menu, spending, caps):
    """Minimum slots for this fixed allocation. No search over designs.

    Keep each original action in its slot and add copies to the earliest
    idle slots. A positive cost with zero capacity cannot be scheduled.
    """
    x = np.asarray(spending, float).copy()
    caps = np.asarray(caps, float)
    if (
        x.shape != (menu.size,)
        or x.shape != caps.shape
        or min(x) < 0
        or min(caps) < 0
        or not np.isfinite([x, caps]).all()
    ):
        raise ValueError("Missing or invalid cost or slot capacity")
    if np.any((x > 0) & (caps == 0)):
        return inf, None
    copies = [ceil(v / c) if v else 0 for v, c in zip(x, caps, strict=True)]
    needed = sum(copies)
    if needed > menu.size:
        return needed, None
    rows = menu.profiles()
    spare = iter(np.flatnonzero(x == 0))
    for i, k in enumerate(copies):
        if k > 1:
            x[i] /= k
            for _ in range(k - 1):
                j = next(spare)
                x[j] = x[i]
                rows[j] = rows[i]
    return needed, (ReusedSlots(rows), x)


def limits(menu, kw):
    """Slot spending caps from symmetric per-customer kW headroom."""
    kw = np.asarray(kw, float)
    if kw.shape != (menu.n,) or not np.all(np.isfinite(kw)) or min(kw) < 0:
        raise ValueError("Require finite nonnegative headroom for each control")
    a = (kw / K) ** 2
    return np.array(
        [a[i] for i in menu.solos] + [2 * min(a[i], a[j]) for i, j in menu.edges]
    )


def six_fixed(kw):
    """Analytic solution on the six-home forecast's active face."""
    a, c = (np.asarray(kw, float) / K) ** 2
    if not (0 < a <= 0.25 and 1 - 3 * a <= c):
        raise ValueError("Different binding caps: solve the small conic program")
    return np.array([a, 1 - 3 * a, 2 * a])


def command_value(kw):
    """Evaluate all cuts in the actual slots, including idle or repeated ones."""
    a = centered(kw / K)
    return np.sum((groups(a.shape[1])[1:] @ a.T) ** 2, axis=1).min()


def check_cone(menu, cap, expected=None):
    """An upper tolerance on a conic solve is not a feasibility certificate."""
    v, x = all_cuts(menu, cap)
    # Keep roundoff from crossing a physical cap or the total budget.
    x = np.clip(x, 0, cap)
    x = x / max(1.0, x.sum())
    q = K * np.sqrt(x)[:, None] * menu.profiles()
    check(abs(v - command_value(q)) < 2e-8, "Capped solution value")
    if expected is not None:
        check(abs(v - expected) < 2e-8, "Capped solution disagrees with reference")
    return x


def dispatch(m, old):
    ctx, hist = history(m)
    _, h, trees, _, _, controls, _ = ctx
    base = h.p[controls] * BASE
    kw = BASE * np.minimum.reduce(
        [h.p[controls], h.inputs.room_down[controls], h.inputs.room_up[controls]]
    )
    menu = path(m, close=True)
    caps = limits(menu, kw)
    plans = policy_book(m, old)
    if m == 2:
        a = (kw[0] / K) ** 2
        plans["fixed_capped"] = six_fixed(kw)
        plans["single_capped"] = np.array([0.0, 0.0, 2 * a])
        check_cone(menu, caps, 2 * a - a * a / (1 - 2 * a))
    else:
        # Slot order: four solos then 12, 23, 34, 14. Idle slots are preserved.
        chain = caps.copy()
        chain[-1] = 0
        check_cone(menu, chain, (np.sqrt(2) - 1) / 2)
        check_cone(menu, caps, 0.25)
        pairs = chain.copy()
        pairs[5] = 0
        plans["groups_capped"] = check_cone(menu, pairs)

    batches = [replay(ctx, hist["cap"], menu, plans)]
    required = {}
    original = batches[0]["commands"]
    for name, x in plans.items():
        need, schedule = split_slots(menu, x, caps)
        required[name] = need
        if schedule is None or need <= np.count_nonzero(x):
            continue
        if m == 2 and name in {"transfers", "fitted"}:
            # Identical to the robust plan.
            continue
        slots, cost = schedule
        key = name + "_split"
        required[key] = need
        simulated = replay(ctx, hist["cap"], slots, {key: cost})
        first, after = original[name], simulated["commands"][key]
        np.testing.assert_allclose(first.T @ first, after.T @ after, atol=1e-12, rtol=0)
        check(
            abs(command_value(first) - command_value(after)) < 1e-12,
            "Distance changed after splitting",
        )
        batches.append(simulated)

    for data in batches:
        check(data["truth_in_history"] == len(trees), "Truth failed history check")
        for plan, q in data["commands"].items():
            methods = [row["methods"][plan] for row in data["cases"]]
            if plan in old["plans"]:
                for method, card in zip(methods, old["replay"]["cases"], strict=True):
                    np.testing.assert_array_equal(
                        method["counts"], card["methods"][plan]["counts"]
                    )
            width = np.max(np.abs(q), axis=0)
            net = base - width
            if plan.endswith(("_capped", "_split")):
                check(np.all(width <= kw) and np.all(net >= 0), "Negative net demand")
            wrong = sum(d["wrong"] for d in methods)
            undecided = sum(d["undecided"] for d in methods)
            yield dict(
                controls=m,
                plan=plan,
                slots=len(q),
                active_slots=int(np.count_nonzero(np.max(np.abs(q), axis=1))),
                required_slots=required[plan],
                kw2=np.sum(q**2),
                phi=command_value(q),
                sigma_v=PS.sigma_v,
                draws=TRIALS * len(trees),
                wrong=wrong,
                undecided=undecided,
                min_net_kw=min(net),
                no_export=int(min(net) >= 0),
                **{f"base_{i + 1}_kw": base[i] if i < m else "" for i in range(4)},
                **{f"peak_{i + 1}_kw": width[i] if i < m else "" for i in range(4)},
                # Keep full round-trip precision on binding zero-export limits.
                commands_kw=" | ".join(
                    " ".join(str(float(v)) if v else "0" for v in row) for row in q
                ),
            )


def run(original, dest):
    record = audit(original)
    rows = [row for m in (2, 4) for row in dispatch(m, record["feeders"][str(m)])]
    with dest.open("x", encoding="utf8", newline="") as f:
        f.write(csv_text(rows))
    print(
        "Checked both signs, operating limits, nominal counts and capped solutions on",
        len(rows),
        "plans",
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("original", type=Path)
    parser.add_argument("dest", type=Path)
    args = parser.parse_args()
    with threadpool_limits(limits=1):
        run(args.original, args.dest)
