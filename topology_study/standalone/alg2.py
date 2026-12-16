"""Algorithm 2: one probing day, as proposed, with Algorithm 1 (alg1.settings) at the ladder's start and at the end of
each day.

The day itself is topo.runs.probe_cert (probe_day for lines 1-14, day_end and node_probe2.refit for lines 15-17 of
Algorithm 2 in algorithms.tex); CORRESPONDENCE.md maps every line to its code lines. Its options are folded into topo/
by make_topo.py (FOLDS.md lists the folds), so there is nothing to switch:

    steady          the working tree changes only on decided evidence: questions are rebuilt only when the leader beats
                    the tree they came from by m, the climb takes only a rival better by m, the rebuild's polish moves
                    a meter only for m
    leader margin   the hourly leader (and the day's) changes only to a tree better than it by m (LEAD_MARGIN, the
                    user, 2026-12-04), so it is the working tree; not folded: a constant in topo/runs/probe_cert.py
    new lines       the one-edit questions include the node MIQP's best new line at every node with >= 5 children
    answered        a question is answered when its gap reaches m (4.6), checked every hour; a question about the
                    unmetered load's place when it reaches m + ln 50 (8.5), as Algorithm 1 decides the place
                    (probe_cert.target); the questions are the rivals within that reach
    weights         HG-W, the half-gap weights (the second freeze, 2026-12-06): the hour's order weighs each open
                    question by w_R = 2 / (1 + e^(g_R / 2)), g_R = H(R) - H(leader), twice the chance the leader is
                    wrong on R as calibrated against the truth, and nothing else
    feedback        kappa_R, the share of the predicted evidence that arrives, either way (posterior mean, prior N(1, 1),
                    the rival and the leader taken as even when its sums begin, p0 = 1/2,
                    within [0.25, 1])
    end climb       at the end of the day the leader climbs on all data and is polished at m (no root swap, no prune)
                    before Algorithm 1's rerun is weighed against it: the lower H is kept, a tie keeping the leader
                    (VAL0, the fourth freeze, 2026-12-16: margin 0; until then the rerun had to be better by m)
    attached        Algorithm 1's undecided lines (the lines its decided step dropped, each removal costing less than m)
                    are questions of the day: T + L at every build, unless T holds L or T + L would cross. VAL0 has no
                    decided step, so there are none (the code path stays as the study's). Algorithm 1
                    at the rung's start passes its lines to day 1, each day's end to the next day (2026-12-06, the
                    user: "when the probing day receiving a topo, we can attach questions; and when use ALG1 to
                    generate topo, we can pass the questions")

An order's predicted effect uses at most r + x tan(phi) = 0.1 pu per line (probe.RB_MAX: above every cable of the
cases; a line the data cannot fix sits at the fit's bound, 1 pu). This driver sets the day's inputs and runs it. Run
one 5 + 1 ladder rung (5 passive days, one probing day):  python run_case.py --layout M2p --probe
"""
from __future__ import annotations

from alg1 import settings

BUDGET = (12, 2000., 30000., 20000.)   # homes per order, CNY per hour, CNY per day, CNY per decided question (psi =
                                       # value / m); the budget every study run used (main_cases --budget)


def configure(budget=BUDGET):
    """Alg. 2, inputs, as the study's main_cases.probe_settings sets them for the proposed day (check_equivalence.py
    compares): the homes per order, the CNY caps, psi, KEEP_MARGIN = m (read only by arms with prev_margin, which
    VAL0 turns off: its day end keeps the lower H), the day's end polish by m, and Algorithm 1 with the proposed
    settings inside the day. The order's power cap is probe_cert.AGG_SHARE
    (25% of the customers' mean demand)."""
    from topo.method import probe
    from topo.runs import node_probe, node_probe2, probe_cert, probe_order_exact
    homes, hour, day, value = budget
    probe_order_exact.HOMES = int(homes)
    node_probe2.CAPS[node_probe2.ARM] = (float(hour), float(day))
    node_probe.PS = probe.ProbeSettings(psi=float(value)/node_probe.M)
    node_probe2.KEEP_MARGIN = node_probe2.PREV_POLISH = node_probe2.M
    node_probe2.ST = settings()                 # Algorithm 1 at the ladder's start and each day's end (refit)
    return dict(budget=list(budget), order_seconds=probe_cert.ORDER_SECONDS, order_gap=probe_cert.ORDER_GAP,
                agg_share=probe_cert.AGG_SHARE, keep_margin=node_probe2.KEEP_MARGIN,
                prev_polish=node_probe2.PREV_POLISH)


def day(f, sim, data, tree, first_hour, attached=()):
    """One probing day from `tree` with the questions `attached` to it (lines: Algorithm 1's undecided lines, alg1's
    "undecided"; Alg. 2, lines 1-17). Returns (data with the day, the day's tree, the day's row; the row's "undecided"
    are the lines the day's end left open, the next day's attached questions)."""
    from topo.runs import probe_cert
    configure()
    return probe_cert.probing_day(f, sim, data, tree, first_hour, 1, attached=attached)


def ladder(f, k=1):
    """The equal-data rung (D - k) + k on the case's D days (f.hours; cases.case(..., days=D)): Algorithm 1 on the
    first D - k days, then k probing days (Algorithm 2), each ended by Algorithm 1 (topo.runs.probe_cert.split_rung).
    The default rung is 5 + 1 (D = 6; run_case.PASSIVE). Returns the rung: start and days, each with its tree and the
    outcome against the truth."""
    from topo.runs import probe_cert
    info = configure()
    return dict(probe_cert.split_rung(f, k), settings=info)
