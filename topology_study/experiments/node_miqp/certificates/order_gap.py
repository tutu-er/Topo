"""The gap of an hourly order problem between its best orders (J) and its bound, for every table of the study (corrected 2026-12-28). Plain Python.

J is maximised and J = 0 is "no orders", so J is never below 0. The runs store J and the bound with three decimals, so a value can be 0 in the archive and a little above 0 in the run. Cases that a plain division gets wrong:
  J = 0, bound = 0           closed: the gap is 0 (the division gave 0/0)
  J = 0, bound above 0       no finite gap over J (the division gave an error); over the bound it is the whole bound, 1
  bound infinite             the solver had no bound when it stopped: no finite gap over J; over the bound it is 1 (the division gave NaN)
A gap that is not finite is None, and is counted; it is never left out in silence and never 0."""
import math
from statistics import median

ROUNDED = 1.0005e-3          # two values with three decimals: a difference of one in the last place can be rounding


def _checked(J, bound):
    if J is None or bound is None or J != J or bound != bound:
        raise ValueError("an order problem without its value or its bound")
    if J < -ROUNDED or bound < J-ROUNDED:
        raise ValueError(f"a bound below the value, or a value below 0: {J}, {bound}")
    return max(J, 0.), bound


def over_value(J, bound):
    """bound / J - 1; None where it is not finite."""
    J, bound = _checked(J, bound)
    return 0. if bound-J <= ROUNDED else None if J < ROUNDED or math.isinf(bound) else bound/J-1


def over_bound(J, bound):
    """(bound - J) / bound, from 0 (closed) to 1 (no orders, or no bound)."""
    J, bound = _checked(J, bound)
    return 0. if bound-J <= ROUNDED else 1. if math.isinf(bound) else (bound-J)/bound


def summary(S):
    """S: [(J, bound, stopped)]. The gaps over J, in per cent: the true median (None if it is not finite), the largest finite one, and how many are not finite."""
    g = [over_value(J, b) for J, b, _ in S]
    finite = [100*v for v in g if v is not None]
    mid = median([math.inf if v is None else 100*v for v in g]) if g else 0.
    return dict(solves=len(S), stopped=sum(bool(s) for _, _, s in S), median_gap_percent=None if math.isinf(mid) else mid, largest_gap_percent=max(finite, default=None if g else 0.), without_finite_gap=len(g)-len(finite))


def text(o):
    """'median | largest' for a table; what is not finite is said."""
    p = lambda v: "not finite" if v is None else f"{v:.0f}%"
    return f"{p(o['median_gap_percent'])} | {p(o['largest_gap_percent'])}"+(f" ({o['without_finite_gap']} not finite)" if o["without_finite_gap"] and o["largest_gap_percent"] is not None else "")
