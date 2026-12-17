"""The case studies (DESIGN.md 5.3 and 5.4): case ids, the cases, their readings and the accuracy of a tree.

    CaseId, parse(text)       "M2p:81:0" (layout:seed:draw), "M2p:81:0:board:0.10:homes" with one unmetered load
    case(cid, days)           standalone/cases.py's case() on the kernel: main_cases.make_main, the hidden load, days
    readings(f, days)         the first `days` days of hourly readings (Simulator.hours)
    meters_only(lines, n)     lines over the meters by the labels.grouping convention (main_cases.one's,
                              main_cases.py:1184): leaf n taken out, groupings of fewer than 2 or of all n meters dropped
    accuracy(f, tree, cert)   MAST first, then right paths, behind cabinets, F1, extra lines, ... (one convention for
                              every tree, opt and study rows alike; records.accuracy at step 11 is this function)

The truth comes from node_study.truth(f) and node_study.root_lines(f) (node_study.py:133-149), which answer for main
cases (their own methods) and synthetic feeders alike; right paths use main_cases.right_paths' formula
(main_cases.py:1458-1464) and MAST mast.metrics (main_cases.py:1467-1472) on that truth, because main_cases' own two
functions call f.truth() and fail on synthetic feeders. Differs from standalone/cases.meters_only (which keeps a
grouping of all n meters) and from leader_fixed.meters (which keeps one-meter groupings): DESIGN.md 5.4.
"""
from __future__ import annotations

from dataclasses import dataclass, replace

from . import core

LAYOUTS_A = ("A1", "A2s2", "A2p", "N0")
LAYOUTS_M = ("M1", "M2s", "M2p", "M0")
DEV_SEEDS, CONFIRM_SEEDS = (81, 82, 83), (91, 92)
CONVENTION = "grouping"


@dataclass(frozen=True)
class CaseId:
    layout: str
    seed: int
    draw: int = 0
    pool: str = "dev"
    hidden: tuple = ()           # () or (place, share, kind): "board" | "cabinet" | "end", 0.05 | 0.10, "homes" | ...

    def __str__(self):
        out = f"{self.layout}:{self.seed}:{self.draw}"
        if self.hidden:
            place, share, kind = self.hidden
            out += f":{place}:{share:.2f}:{kind}"
        return out+("" if self.pool == "dev" else f"@{self.pool}")


@dataclass(frozen=True)
class Synthetic:
    """A check feeder of checks/feeders.py (F12, F28, FL, SMOKE) as a case: node_study's synthetic Feeder or
    LoadFeeder with hours = 24 days (not prefix-stable: node_study.loads draws f.hours + 24 hours, so a rung's case is
    built once with all its days)."""
    name: str

    def __str__(self):
        return self.name


def synthetic_names() -> tuple:
    from checks import feeders                  # plain data: imports neither kernel nor ptid
    return tuple(feeders.FEEDERS)


def parse(text: str):
    """A case id from its text: "M2p:81:0", "M2p:81:0:board:0.10:homes", "...@test" for another pool; a check
    feeder's name ("F12", "SMOKE", ...) gives a Synthetic case."""
    if text in synthetic_names():
        return Synthetic(text)
    body, _, pool = text.partition("@")
    parts = body.split(":")
    if len(parts) not in (3, 6):
        raise ValueError(f"a case id is layout:seed:draw[:place:share:kind][@pool], not {text!r}")
    hidden = (parts[3], float(parts[4]), parts[5]) if len(parts) == 6 else ()
    return CaseId(parts[0], int(parts[1]), int(parts[2]), pool or "dev", hidden)


def case_set(layouts=LAYOUTS_A+LAYOUTS_M, seeds=(81,), draws=(0, 1), pool="dev"):
    """phaseOPT.sh's dev set by default: 8 layouts x draws (0, 1) x seed 81 = 16 cases."""
    return [CaseId(layout, seed, draw, pool) for seed in seeds for layout in layouts for draw in draws]


def case(cid, days=8):
    """One evaluation of a main-case layout (main_cases.make_main) with `days` days of data (the first days of the same
    data: main cases are prefix-stable, main_cases.py:132), and its hidden load when the id has one; a Synthetic case:
    the check feeder with hours = 24 days."""
    if isinstance(cid, Synthetic):
        from checks import feeders
        kind, params = feeders.FEEDERS[cid.name]
        return getattr(core, kind)(**dict(params, hours=24*days))
    f = core.make_main(cid.layout, cid.seed, cid.draw, cid.pool)
    if cid.hidden:
        f = replace(f, hidden=tuple(cid.hidden))
    return f if 24*days == f.hours else replace(f, hours=24*days)


def readings(f, days=None):
    """The first `days` days of hourly readings (P, Q, Y = V0^2 - V^2, V0sq, PCC power); all the case's hours when
    None."""
    return core.Simulator(f).hours(0, f.hours if days is None else 24*days)


def meters_only(lines, n):
    """The tree's meter groupings by labels.grouping: leaf n taken out, groupings of fewer than 2 or of all n meters
    dropped (main_cases.py:1184)."""
    return list(core.canonical(g for g in (core.grouping(tuple(C), n) for C in lines) if g))


def right_paths(tree, true, meters):
    """main_cases.right_paths' formula (main_cases.py:1458-1464) on a given truth: meters whose set of lines is the
    true one, (right, of how many)."""
    true = set(map(tuple, true))
    tree = set(map(tuple, core.canonical([tuple(C) for C in tree])))
    ok = [{C for C in tree if i in C} == {C for C in true if i in C} for i in meters]
    return sum(ok), len(ok)


def accuracy(f, tree, certified=()) -> dict:
    """The measures of `tree` on case f, MAST first (the accuracy tables rule), by the grouping convention: MAST
    accuracy and meters kept, right paths (all meters; behind true cabinet lines), F1 of the groupings, extra lines,
    crossing lines, cabinet lines found and certified (certified: the lines whose certificate passed), certified
    wrong."""
    n = f.n
    T = meters_only(tree, n)
    true = [tuple(C) for C in core.truth(f)[0]]
    cabs = [tuple(L) for L in core.root_lines(f)]
    behind = sorted({i for L in cabs for i in L})
    cert = set(meters_only(certified, n))
    m = core.mast_of(T, true, n)
    right, _ = right_paths(T, true, range(n))
    rb, nb = right_paths(T, true, behind)
    cross = lambda C, R: set(C) & set(R) and not set(C) <= set(R) and not set(R) <= set(C)
    got, want = set(T), set(true)
    return dict(mast=round(m["mast_accuracy"], 4), mast_kept=m["mast_size"], mast_distance=m["mast_distance"], n=n,
                right=round(right/n, 4), right_n=right,
                behind=None if not behind else round(rb/nb, 4), behind_n=rb, n_behind=len(behind),
                f1=round(core.grouping_f1(T, true), 4), extra=len(got-want), lines=len(T), true_lines=len(want),
                crossing=sum(any(cross(C, R) for R in true) for C in T), exact=int(got == want),
                cabinets=len(cabs), found=sum(L in got for L in cabs), certified=sum(L in cert for L in cabs),
                certified_wrong=sum(1 for L in cert if L not in want), convention=CONVENTION)
