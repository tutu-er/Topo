"""Algorithm 2: one probing day, the version to freeze ("combined + stakes + end climb"), with Algorithm 1 (variant S
or S2) at the ladder's start and at the end of each day.

The day itself is topo.runs.probe_cert (probe_day for lines 1-14, day_end and node_probe2.refit for lines 15-17 of
Algorithm 2 in algorithms.tex); CORRESPONDENCE.md maps every line to its code lines. This driver only sets the switches
and runs it, so the day that runs here is the day that was tested:

    combined (STEADY)   the working tree changes only on decided evidence: questions are rebuilt only when the
                        leader beats the tree they came from by m, the climb takes only a rival better by m, the
                        rebuild's polish moves a meter only for m
    NEW_LINES           the one-edit questions include the node MIQP's best new line at every node with >= 5 children
    stakes (STAKES)     the hour's order weighs each open question by the share of meters whose path it decides
    end climb           at the end of the day the leader climbs on all data before Algorithm 1's rerun is weighed
                        against it (kept unless the rerun scores better by m)

Run one 7 + 1 ladder rung:  python run_case.py --layout M2p --draw 0 --seed 81 --variant S --probe
"""
from __future__ import annotations

from alg1 import settings

BUDGET = (12, 2000., 30000., 20000.)   # homes per order, CNY per hour, CNY per day, CNY per decided question (psi =
                                       # value / m); the budget every study run used (main_cases --budget)


def configure(variant="S", stakes=True, budget=BUDGET):
    """Alg. 2, inputs: the ladder's settings (main_cases.probe_settings: caps, the order's power cap of 25% of the
    customers' demand, the decided tree at Algorithm 1's end, keep-better by m, the day's end polish by m), then
    Algorithm 1's variant inside the day and the day's switches."""
    from topo.runs import main_cases as mc, node_probe2, probe_cert
    mc.probe_settings(budget, ())
    node_probe2.ST = settings(variant)          # Algorithm 1 at the ladder's start and each day's end (refit)
    probe_cert.STEADY = True
    probe_cert.NEW_LINES = True
    probe_cert.END_CLIMB = True
    probe_cert.STAKES = bool(stakes)
    probe_cert.DEVICES = 0                      # temporary devices: a labelled sensitivity, off
    return dict(variant=variant, stakes=bool(stakes), budget=list(budget), steady=True, new_lines=True,
                end_climb=True, order_seconds=probe_cert.ORDER_SECONDS, order_gap=probe_cert.ORDER_GAP,
                agg_share=node_probe2.AGG_SHARE, keep_margin=node_probe2.KEEP_MARGIN,
                prev_polish=node_probe2.PREV_POLISH)


def day(f, sim, data, tree, first_hour, variant="S", stakes=True):
    """One probing day from `tree` (Alg. 2, lines 1-17). Returns (data with the day, the day's tree, the day's row)."""
    from topo.runs import probe_cert
    configure(variant, stakes)
    return probe_cert.probing_day(f, sim, data, tree, first_hour, 1)


def ladder(f, k=1, variant="S", stakes=True):
    """The equal-data rung (8 - k) + k: Algorithm 1 on the first 8 - k days, then k probing days (Algorithm 2), each
    ended by Algorithm 1 (topo.runs.probe_cert.split_rung). Returns the rung: start and days, each with its tree and
    the outcome against the truth."""
    from topo.runs import probe_cert
    info = configure(variant, stakes)
    return dict(probe_cert.split_rung(f, k), settings=info)
