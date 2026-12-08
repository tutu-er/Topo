"""The split pair as a probing question (2026-12-07, the user: "Yes, test it"; development seeds only, a new version
if adopted; the frozen probe_cert is not edited). The probing day's questions are the leader's one-edit rivals within
reach (probe_cert.ask: climb's `questions`, the trees that led earlier, the attached lines). A compromise line across
two cabinets is three edits from the truth (one line out, two in), so the truth is never a question: on the 15 dev
rungs whose start misses a true cabinet line the leader never changed during the day (EXPERIMENTS.md, branch audit).
Here every `ask` (the day's start and each new leader) also gets the rival "split": the leader with its largest root
line L replaced by the split proposal's best pair (root_split_probe.split_miqp: two disjoint new lines, both used,
their union within SPLIT_D children of L; SPLIT_SECONDS, SPLIT_THREADS). It is kept, weighed and answered like any
other question (the same margin rule); when it leads by m the day's leader changes to it, as for any rival, and the
end of the day climbs from the leader and runs Algorithm 1 as before. With SPLIT_Q=0 the replay is the frozen day
(the control: day_replay.py as it is). AIM_LOG's `toward` reads the split question against the truth.
Run from topology_study (PYTHONPATH set), arguments as day_replay.py:
    SPLIT_Q=1 SPLIT_D=2 SPLIT_SECONDS=960 SPLIT_THREADS=4 python -B
        experiments/node_miqp/diagnostics/split_question_replay.py ROWS OUT WORKERS [K [FEEDER,...|all]]
"""
import os
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import day_replay as D                                  # noqa: E402
import root_split_probe as R                            # noqa: E402
from ptid.method.sets import basis, canonical, children, laminar        # noqa: E402
from ptid.runs import node_probe2, probe_cert as P       # noqa: E402
from ptid.runs.node_study import score                  # noqa: E402

SPLIT_Q = os.environ.get("SPLIT_Q", "1") == "1"
_climb, _ask, _in_ask = P.climb, P.ask, [False]


def split_rival(model, tree):
    """The leader with its largest root line replaced by the split proposal's best pair, or None."""
    st = node_probe2.ST
    tree = canonical(tree)
    top = [C for C in tree if not any(set(C) < set(E) for E in tree)]
    if not top:
        return None
    L = max(top, key=len)
    rest = [C for C in tree if C != L]
    leaves = model.leaves
    kids = children(canonical([*basis(leaves), *rest]), leaves)[tuple(range(leaves))]
    own = {a for a, kid in enumerate(kids) if set(kid) <= set(L)}
    if len(own) < 4:                                    # two lines of two or more children each
        return None
    gamma = st.node_gamma if len(kids) > st.K else 0.
    pair, value, status, bound = R.split_miqp(model, rest, kids, R.SECONDS, own, R.DISTANCES[0], gamma,
                                              threads=R.THREADS)
    if not pair:
        return None
    T = canonical([*rest, *pair])
    print("  split question: L %d -> %s, dH %+.2f (status %d)" % (
        sum(i < model.n for i in L), [sum(i < model.n for i in C) for C in pair], score(model, T)-score(model, tree),
        status), flush=True)
    return T if laminar(T) else None


def climb(model, tree, seconds=P.SECONDS, up=None):
    trees, meters, H = _climb(model, tree, seconds, up)
    if _in_ask[0]:                                      # only for the day's questions (not the end of the day's climb)
        T = split_rival(model, trees["T"])
        if T is not None and T not in trees.values():
            trees["split"] = T
            H["split"] = score(model, T)
    return trees, meters, H


def ask(*args, **kwargs):
    _in_ask[0] = True
    try:
        return _ask(*args, **kwargs)
    finally:
        _in_ask[0] = False


if SPLIT_Q:                                             # at import, so spawned workers run the same day
    P.climb, P.ask = climb, ask

if __name__ == "__main__":
    print("split question %s (d = %s, %d s, %d threads)" % ("on" if SPLIT_Q else "off (control)", R.DISTANCES,
                                                             R.SECONDS, R.THREADS), flush=True)
    D.main(sys.argv[1:])
