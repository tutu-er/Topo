"""The certificate contract (DESIGN.md 6.5): leader_fixed.certs (leader_fixed.py:111-120 at 8190842) through opt.core.

    certificate(model, tree, f) -> (o, summary)
        o        node_probe2.outcome(model, tree, f, 60 s): the rows' certificate fields (found, certified cabinet
                 lines, extra_big, wrong, f1, ...), computed once per tree
        summary  {certified, found, wrong, false_cabinets, full_wrong, full}: the full check of every false cabinet
                 line (wrong_cert_check), `full` keeping the decided entries only
    false_cabinets(f, tree), certify_all(model, lines, false, n, seconds)
        copied statement for statement from wrong_cert_check.py:59-68 and 80-87, except their in-body imports
        (`from ptid.method.sets import canonical`, `from ptid.runs.probe_cert import cabinet_lines`,
        `from ptid.runs.node_study import truth`; `from ptid.runs.node_probe2 import certify`): dropped, the names read
        as core.canonical, core.cabinet_lines, core.truth and core.certify (test_certify compares the ASTs)

`false` maps each false cabinet line's meter grouping to its line, so two cabinet lines with the same meters (with and
without leaf n) count once. False lines over n/2 meters are certified twice, in outcome's extra_big and in the full
check; this is not deduplicated (as the study).
"""
from __future__ import annotations

from . import core


def false_cabinets(f, tree):
    """(the tree's lines, {false cabinet line's meters: the line}): the tree's cabinet lines (probe_cert.cabinet_lines,
    over its leaves, with the unmetered load when it holds it) whose meters are not a true line."""
    true = {tuple(sorted(C)) for C in core.truth(f)[0]}
    lines = core.canonical(tuple(C) for C in tree)
    meters = {L: tuple(sorted(i for i in L if i < f.n)) for L in core.cabinet_lines(lines)}
    return lines, {g: L for L, g in meters.items() if g not in true}


def certify_all(model, lines, false, n, seconds):
    out = []
    for g, C in false.items():
        c = core.certify(model, lines, C, n, seconds)
        out.append(dict(line=list(g), size=len(g), decided=bool(c["decided"]), node=c["node"],
                        node_gap=round(c["node_gap"], 2), meter_gap=round(c["meter_gap"], 2)))
    return out


def certificate(model, tree, f):
    """node_probe2.outcome's certificate fields (as the rows) and the full check's certified false cabinet lines."""
    o = core.outcome(model, tree, f, core.SECONDS)
    lines, false = false_cabinets(f, tree)
    full = certify_all(model, lines, false, f.n, core.SECONDS) if false else []
    return o, dict(certified=int(sum(o["certified"])), found=int(sum(o["found"])), wrong=int(o["wrong"]),
                   false_cabinets=len(false), full_wrong=sum(x["decided"] for x in full),
                   full=[x for x in full if x["decided"]])
