"""The case studies: the main case set and its accuracy measures.

Layouts (topo.runs.main_cases.MAIN), each a fixed feeder topology with customers and days drawn per seed and draw:
    A1, A2s2, A2p, N0     plain homes (52-74 meters; one cabinet line, two nested, two parallel, none)
    M1, M2s, M2p, M0      the same networks, every meter a microgrid's PCC (PV and batteries behind it)
Seeds: 81-83 development, 91-92 confirmation (registered before it runs); draws 0 and 1; customers from the
development pool. 8 days of hourly readings (AC power flow at quarter hours, meter errors of topo.cases.physics); a
case of fewer days holds the first days of the same data (topo.runs.main_cases.DATA_HOURS).

Measures (as in the study's tables, the accuracy first): MAST accuracy, the share of meters kept by the largest
topology that the found and true trees share (1 - D / n, D the fewest meters to delete from both so that the rest
agree; topo.method.mast); right path, the share of meters whose whole set of lines to the transformer is right;
behind cabinets, the same for the meters behind true cabinet lines; cabinet lines found and certified; F1 of the
lines; extra lines; lines crossing a true line.
"""
from __future__ import annotations

from topo.method.sets import canonical
from topo.runs import main_cases as mc
from topo.runs.node_study import Simulator, grouping_f1, model_of

LAYOUTS_A = ("A1", "A2s2", "A2p", "N0")
LAYOUTS_M = ("M1", "M2s", "M2p", "M0")
# Explicit requests may include earlier variants. Keep those out of the two study sets.
LAYOUTS_OTHER = tuple(k for k in mc.MAIN if k not in LAYOUTS_A+LAYOUTS_M)
DEV_SEEDS, CONFIRM_SEEDS = (81, 82, 83), (91, 92)


def case(layout, seed, draw, pool="dev", hidden=(), days=8):
    """One evaluation of a main-case layout (topo.runs.main_cases.make_main). hidden: () or (place, share, kind), one
    unmetered load (the study's E8 twins): place "board", "cabinet" or "end", share of the metered mean power (0.05 or
    0.10), kind "homes", "lights", "charger" or "pv" (topo.runs.main_cases.Case.hidden_load); the PCC sees it. days:
    the case's days of data (8; 6 for the 5 + 1 rung), the first days of the same data (the study's --days)."""
    from dataclasses import replace
    f = mc.make_main(layout, seed, draw, pool)
    if hidden:
        f = replace(f, hidden=tuple(hidden))
    return f if 24*days == f.hours else replace(f, hours=24*days)


def case_set(layouts=LAYOUTS_A+LAYOUTS_M, seeds=(81,), draws=(0, 1)):
    return [(layout, seed, draw) for seed in seeds for layout in layouts for draw in draws]


def readings(f, days=8):
    """The first `days` days of hourly readings (P, Q, Y = V0^2 - V^2, V0sq, PCC power)."""
    return Simulator(f).hours(0, 24*days)


def meters_only(lines, n):
    """Lines over the meters: the unmetered load (leaf n) taken out, lines of fewer than 2 meters dropped."""
    return [tuple(C) for C in canonical(g for g in (tuple(i for i in C if i < n) for C in lines) if len(g) >= 2)]


def accuracy(f, tree, certified=()):
    """The paper's measures for `tree` on case f; certified: the cabinet lines that passed the certificate. Lines that
    hold the unmetered load (leaf n) count by their meters. mast: the MAST accuracy, mast_kept of n meters kept (the
    study's main_cases.mast_metrics, as diagnostics/arm_compare.py and ladder_accuracy.py count it)."""
    T = meters_only(tree, f.n)
    certified = meters_only(certified, f.n)
    true = set(map(tuple, f.truth()[0]))
    cabs = [tuple(L) for L in f.root_lines()]
    behind = sorted({i for L in cabs for i in L})
    cross = lambda C, R: set(C) & set(R) and not set(C) <= set(R) and not set(R) <= set(C)
    cert = {tuple(L) for L in certified}
    m = mc.mast_metrics([C for C in T if len(C) < f.n], f)
    return dict(n=f.n, mast=round(m["mast_accuracy"], 4), mast_kept=m["mast_size"], n_behind=len(behind),
                f1=round(grouping_f1(T, list(true)), 4),
                right=round(mc.right_paths(T, f)[0]/f.n, 4),
                behind=None if not behind else round(mc.right_paths(T, f, behind)[0]/len(behind), 4),
                cabinets=len(cabs), found=sum(L in set(T) for L in cabs), certified=sum(L in cert for L in cabs),
                extra=len(set(T)-true), crossing=sum(any(cross(C, R) for R in true) for C in T),
                certified_wrong=sum(1 for L in cert if L not in true))


def load_accuracy(f, place):
    """The unmetered load's place against the truth (case f with a hidden load): path_right when the lines found to
    hold it are the true lines above it (Case.source_lines); place: Algorithm 1's load record (alg1.algorithm1)."""
    if not getattr(f, "hidden", ()) or place is None:
        return None
    true = sorted(f.source_lines())
    found = sorted(tuple(C) for C in place["path"])
    return dict(true_path=[list(C) for C in true], path=[list(C) for C in found], path_right=found == true,
                place_decided=bool(place["decided"]), place_gap=round(place["gap"], 3))


def pooled(rows):
    """Pooled measures over cases: MAST accuracy, right path and behind cabinets over all meters, sums of lines, mean
    F1."""
    n = sum(r["n"] for r in rows)
    nb = [(r["behind"], r["n_behind"]) for r in rows if r.get("behind") is not None]
    n_behind = sum(k for _, k in nb)
    return dict(cases=len(rows), mast=round(sum(r["mast_kept"] for r in rows)/max(n, 1), 4),
                right=round(sum(r["right"]*r["n"] for r in rows)/max(n, 1), 4),
                behind=round(sum(b*k for b, k in nb)/n_behind, 4) if n_behind else None,
                found=sum(r["found"] for r in rows), certified=sum(r["certified"] for r in rows),
                cabinets=sum(r["cabinets"] for r in rows), extra=sum(r["extra"] for r in rows),
                certified_wrong=sum(r.get("certified_wrong", 0) for r in rows),
                f1=round(sum(r["f1"] for r in rows)/max(len(rows), 1), 4))


def model_for(f, days=8):
    return model_of(readings(f, days))[0]
