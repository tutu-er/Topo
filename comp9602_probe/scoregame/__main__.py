"""Solve the game at the given prices, e.g. python -m scoregame 1 1 5 6."""

from argparse import ArgumentParser
import json
from math import inf, nextafter

from .screen import equal_tests, screen, signals
from .study import GAP, inputs


def allocation(c):
    ans, runs, flags, _ = screen(c)
    if ans.gap > GAP:
        raise ArithmeticError("Final rational gap exceeds the requested accuracy")
    low = max(1.0, nextafter(float(ans.lower), -inf))
    high = nextafter(float(ans.upper), inf) if ans.upper != 1 else 1.0
    return {
        "prices": list(c),
        "uniform_energy_optimal_for_total": bool(equal_tests(c)[1]),
        "method": (
            "closed form"
            if not runs
            else "peak and total"
            if ans is runs["ends"]
            else "all ranks"
        ),
        "factor_interval": [low, high],
        "steps": sum(v.plan.steps for v in runs.values()),
        "rank_checks": flags,
        "costs_approx": ans.charge.astype(float).tolist(),
        "signals_approx": signals(ans).tolist(),
    }


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("prices", nargs="*", type=float, help="Two or more positive prices")
    ap.add_argument("--case", choices=("homes6", "homes10", "stress"))
    args = ap.parse_args()
    if args.case and args.prices:
        ap.error("Supply a case or a list of prices")
    if not args.case and len(args.prices) < 2:
        ap.error("Give at least two prices, or use --case")
    prices = dict(inputs())[args.case] if args.case else args.prices
    try:
        print(json.dumps(allocation(prices), indent=2, allow_nan=False))
    except (ValueError, ArithmeticError) as exc:
        ap.error(str(exc))
