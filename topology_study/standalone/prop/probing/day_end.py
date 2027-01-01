"""DUAL: the tree of a probing day, the same for PROP, NOORD and every spending rule.

Algorithm 1's search runs twice on all readings: from a new first tree and from the day's leader. The lower H is the answer;
the leader's tree wins only when it is lower by more than config.DUAL_TIE (rounding, not evidence)."""
from __future__ import annotations

from .. import config
from ..identification.algorithm1 import first_tree, search
from ..identification.model import score
from ..identification.sets import canonical, on_leaves


def choose(H_new, H_leader):
    """'new' or 'leader': which search's tree DUAL takes, from their full-precision scores."""
    return "leader" if H_leader < H_new-config.DUAL_TIE else "new"


def dual(data, leader, eta_hours=None):
    """Returns (model, tree, dict(path, H of both, both trees with their passes, whether they are the same)). When both
    searches would start from the same tree, one runs."""
    model, first, info = first_tree(data, eta_hours)
    starts = dict(new=canonical(first), leader=on_leaves(leader, model.leaves))
    runs = {}
    for name, start in starts.items():
        if name == "leader" and start == starts["new"]:
            runs[name] = runs["new"]
            continue
        tree, passes, stop = search(model, start)
        runs[name] = dict(start=[list(C) for C in start], tree=[list(C) for C in tree], H=score(model, tree), passes=passes,
                          stop=stop)
    path = choose(runs["new"]["H"], runs["leader"]["H"])
    return model, canonical(runs[path]["tree"]), dict(
        path=path, H=runs[path]["H"], H_new=runs["new"]["H"], H_leader=runs["leader"]["H"],
        same_start=runs["new"] is runs["leader"], same_tree=runs["new"]["tree"] == runs["leader"]["tree"], runs=runs,
        first=dict(info, pool_lines=len(info["pool_lines"])))
