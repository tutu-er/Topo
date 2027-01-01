"""The passive methods PROP's ordinary-day search is compared with. An adapter: the methods are the study's older code, which
keeps them as they were run; nothing of the production path imports this module.

  RNJ, NJ, RG      the distance methods at their registered tolerances; PARK, FLYNN: two published methods (ptid/runs).
                   The tables' "tuned" RNJ and RG have other tolerances: experiments/node_miqp/diagnostics/builder_tol.py
  SB               the same model and score with unions enumerated up to 9 children and no node MIQP beyond; after the loop it
                   removes the lines that a node of their size explains by chance and those not decided at M (ptid/runs)
The best of the nine builder trees, a further reference, is in identification.builders."""
from __future__ import annotations

from ..identification.sets import canonical

PASSIVE = ("RNJ", "NJ", "RG", "PARK", "FLYNN", "SB")


def passive_tree(method, data):
    """The lines that a passive method finds on the readings `data`, or None when it fails."""
    if method not in PASSIVE:
        raise ValueError(f"no such passive method: {method}")
    if method == "SB":
        from ptid.method import model
        from ptid.method.identify import identify
        from ptid.method.labels import grouping
        from ptid.runs import main_cases as mc
        from ptid.runs.node_probe2 import decided, polish
        from ptid.runs.node_study import model_of
        before = model.PENALTY, model.ETA_HOURS
        model.PENALTY, model.ETA_HOURS = "p2", None                     # PROP's price of a line, as SB's reported runs had
        try:
            settings, (m, _) = mc.arm_settings(mc.limits("mid"))["SB"], model_of(data)
            out = identify(*(data[k] for k in ("P", "Q", "Y", "V0sq", "Ppcc", "Qpcc")), settings)
            lines = canonical(out["lines"] if m.leaves > m.n else out["tree"])
            lines, _ = decided(m, mc.prune(m, polish(m, lines, m.n)[0], gamma=settings.prune_gamma)[0])
        finally:
            model.PENALTY, model.ETA_HOURS = before
        return list(canonical(g for g in (grouping(tuple(C), m.n) for C in lines) if g))
    from ptid.runs.passive_baselines import run_baseline
    return run_baseline(method, *(data[k] for k in ("P", "Q", "Y", "V0sq")))["tree"]
