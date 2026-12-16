"""Analytical bounds for the three sibling laterals and the four fixed bids."""
import numpy as np

from .certificates import Checker
from .model import BASE, EFF, K, covariance, make_design, roles


def scale(floor, samples):
    """Score for a balanced A-minus-C transfer observed at B."""
    return (K/BASE * floor * EFF)**2 / (2 * covariance([0], samples)[0, 0])


def lower_formula(layout, g, budget):
    """Lower bounds, exact when a matching adversarial pair exists."""
    if layout == "B":
        return g * np.interp(budget, [0., 3.6, 15.6], [0., .25, 1.])
    return g * min(1., budget/3.6)


def matching_witness(h, domains, menu, samples):
    """A single candidate upper bound for ALL budgets and three layouts.

    Match all old parameters except the trunk and the two actuator service
    lines. Give each of those three lines half a floor more under H0 than
    under H1. The displaced older paths can offset the new segment. Check
    compatibility rather than assuming it.
    """
    if len(menu) != 4:
        return None
    a, b, c = roles(h.inputs)
    t0, t1 = h.trees
    n0, n1 = len(t0.family), len(t1.family)
    x0 = t0.fit.copy()
    x1 = np.zeros_like(t1.fit)
    r = h.floor * EFF
    x1[t1.family.index(h.inputs.group)] = r
    for j, group in enumerate(t0.family):
        k = t1.family.index(group)
        shift = .5*r if group in [(a,), (c,), tuple(range(h.model.n))] else 0.
        x0[j] = max(x0[j], shift)
        x1[k], x1[n1+k] = x0[j] - shift, x0[j+n0]
    violations = [dom.violation(x) for dom, x in zip(domains, (x0, x1))]
    if max(violations) > 0:
        return dict(compatible=False, violations=violations)
    x = np.r_[x0, x1]
    g = scale(h.floor, samples)
    errors = []
    for obs, target in [([b], [.25, .25, 1.]), ([b, c], [1., 1., 1.]),
                        ([a, b, c], [1., 1., 1.])]:
        d = make_design(h.trees, domains, menu, obs, 3.6, samples)
        q = Checker(d).values(x)[0]
        errors.append(np.max(abs(q - g*np.array([0., *target]))))
    if max(errors) > 1e-11:
        raise AssertionError("Analytical upper witness disagrees with game")
    return dict(compatible=True, pair=x, max_abs_q_error=max(errors))
