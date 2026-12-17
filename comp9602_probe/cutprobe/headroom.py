"""Post-study sensitivity to demand caps at the same eight historical noons.

Keep the history, noise, labels, total effort and slot counts unchanged.
Only the right-hand sides of the amplitude limits are varied. No new
AC measurements or claims about unseen days follow from this check.
"""

from fractions import Fraction as Q
from math import ceil

from .limited import complete, cost_limits, solve, benchmark, equal, value
from .reference import all_pairs


def across_noons(data):
    out = []
    for m, pct in [(2, 100), (4, 60)]:
        case = data["cases"][str(m)]
        nominal = case["designs"][str(pct)]
        menu = complete(m)
        # Both directions of the equipment allowance are 3 kW in these cases.
        days = [
            [min(Q(3), Q(float(v)) * Q(pct, 100)) for v in day] for day in case["noon"]
        ]
        assert len(days) == 8 and all(len(d) == m for d in days)
        daily = [cost_limits(menu, d) for d in days]
        kw = [min(column) for column in zip(*days, strict=True)]
        cap = cost_limits(menu, kw)
        assert cap == tuple(map(min, zip(*daily, strict=True)))

        def failed(x):
            return [
                i + 1
                for i, lim in enumerate(daily)
                if any(v > u for v, u in zip(x, lim, strict=True))
            ]

        old = tuple(map(Q, nominal["plans"]["robust"]))
        bad = failed(old)
        sol = solve(menu, cap)
        ref = benchmark(menu, cap)
        eq = value(menu, equal(cap))[0]
        assert not failed(sol.x) and not failed(equal(cap))
        assert eq <= sol.upper and abs(float(sol.lower) - ref) < 2.0e-8
        assert abs(all_pairs(menu, sol.x)["value"] - float(sol.lower)) < 5.0e-11

        # Reuse the same 3 or 9 occupied pair slots as in the original split.
        # The explicit ten-home weights make every singleton sum to 1/4.
        unit = Q(1, len(menu.edges))
        old_cap = tuple(map(Q, nominal["caps"]))
        copies = [ceil(unit / u) for u in old_cap[m:]]
        spend = (Q(0),) * m + tuple(
            Q(1) if m == 2 else Q(18 if ij in ((0, 2), (1, 3)) else 16, 100)
            for ij in menu.edges
        )
        once = (Q(0),) * m + tuple(
            v / k for v, k in zip(spend[m:], copies, strict=True)
        )
        assert sum(copies) <= menu.size and sum(spend) == 1 and not failed(once)
        assert value(menu, spend)[0] == Q(1, m)
        assert abs(all_pairs(menu, spend)["value"] - 1 / m) < 1.0e-11
        out.append(
            dict(
                m=m,
                percent=pct,
                days=len(days),
                violations=len(bad),
                day_ids=" ".join(map(str, bad)),
                weak_kw=float(min(kw)),
                nominal=float(Q(nominal["lower"])),
                guard=float(sol.lower),
                upper=float(sol.upper),
                reference=ref,
                guard_equal=float(eq),
                guard_violations=len(failed(sol.x)),
                uniform_slots=sum(ceil(unit / u) for u in cap[m:]),
                fixed_pair_copies=" ".join(map(str, copies)),
                aggregate_pair_w=" ".join(str(v / 2) for v in spend[m:]),
                reweighted_slots=sum(copies),
                reweighted_phi=float(value(menu, spend)[0]),
                reweighted_violations=len(failed(once)),
                guard_costs=" ".join(f"{float(v):.13g}" for v in sol.x),
            )
        )
    return out
