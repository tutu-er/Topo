"""One extra, loss-independent allowance when the reference may be inside."""
from math import ceil

import numpy as np
from scipy.special import ndtr

from multi.algebra import require
from multi.feeders import FLOOR
from probe.model import boxfit, fit_tree
from .model import SIGNAL
from .proof import F, GOAL, minuslog, rates, success


def extra(p):
    """Integer records to add before erasures. Use a rational upper log 2."""
    log2 = minuslog(F(1, 2), upper=True)
    return [ceil(log2/c) for c in rates(p)]


def signed(p, plan):
    """A low-cost *sufficient* rule. Mixed signs can be rejected.

    If T is the delivered volume, read z from T-extra. The threshold on
    the standardized observed contrast is sqrt(z^2+2 log 2).
    The inequality holds at every erasure pattern, not just a vertex.
    """
    add = extra(p)
    new = [x+d for x, d in zip(plan[:-1], add, strict=True)]+[plan[-1]]
    t = p.exposures(plan)
    z = np.sqrt(p.c*t)
    threshold = np.sqrt(z*z+2*np.log(2))
    separation = 2*np.sqrt(p.c*(t+add))
    quiet = 2*ndtr(threshold)-1
    active = ndtr(separation-threshold)
    require(np.min(np.minimum(quiet, active)-ndtr(z)) >= -1.e-13, "Signed risk check")
    lower = success(p, plan)
    require(lower >= GOAL, "Starting plan")
    return dict(labels=2**(p.n+1)-1, extra=add, plan=new, cost=int(p.cost@new),
                transfer_bound=float(lower), threshold=threshold,
                raw_threshold=threshold*SIGNAL/separation,
                min_vertex_check=float(np.min(np.minimum(quiet, active).prod(axis=1))))


def blind(h, menu, info):
    """Two groups with the same observation law if A can be outside.

    Add the segment to two other laterals at the admissible resistance
    and check the original history constraint. A pulse there has zero
    flow on the disputed segment when the actuator is upstream of it.
    """
    cap = h.gate("broad")[0]
    members = [info["targets"][0], info["reference"]]
    grp = tuple(sorted(k for i in members for k in h.inputs.laterals[i]))
    tree = fit_tree(h.model, h.inputs.laterals, grp, FLOOR)
    j = tree.family.index(grp)
    free = np.setdiff1d(np.arange(len(tree.fit)), [j, j+len(tree.family)])
    x = tree.lo.copy()
    x[free], _ = boxfit(tree.A[:, free], tree.c-tree.A@x,
                        tree.lo[free], tree.hi[free])
    score = tree.score(x)
    t = tree.response(menu[1])[info["readers"]]@x
    require(score < cap and max(abs(t-t[-1])) < 1.e-15, "Missing blind pair")
    return dict(laterals=sorted(members), score=score, cap=cap, x=x, flat_score=h.trees[0].score(h.trees[0].fit),
                max_residual=float(max(abs(t-t[-1]))), upper=.5)
