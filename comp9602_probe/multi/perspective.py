"""General mixed-rival cone dual on complete historical sets, including a negative control."""
import argparse
from fractions import Fraction
import math
from pathlib import Path
from time import perf_counter
import warnings

import cvxpy as cp
import numpy as np

from probe.certificates import Checker
from probe.domain import Design
from probe.model import build, covariance, fit_tree, make_case
from probe.oracle import Separator
from probe.replay import physical, truth_audit
from stress import stress_case, difference_range

from .algebra import Action, IDLE, G, construct, require
from .feeders import UNIT, controls, devices, envelopes, network, subset
from .records import inputs, save
from .solve import as_upper, compact, design_grid, solve


def build_pairs(h, trees, cap, game, b):
    """Use raw path sensitivities, including all service and lateral coefficients."""
    bids, u = controls(h.inputs, devices(h.inputs))
    out = []
    for i, j in game.pairs:
        t = [trees[game.groups[p]] for p in (i, j)]
        domains = tuple(x.domain(cap) for x in t)
        F = np.zeros((len(game.actions), 2, sum(len(x.lo) for x in domains)))
        for k, a in enumerate(game.actions[1:], 1):
            delta = u[bids.index((a.up, a.down))]
            obs = [h.inputs.laterals[p][0] for p in a.read]
            d, e = (x.response(delta)[obs] for x in t)
            C = covariance(obs, 60)
            F[k, :len(obs)] = np.linalg.solve(np.linalg.cholesky(C*G()), np.hstack([d, -e]))
        out.append(Design(domains, F, np.zeros(F.shape[:2]), game.price, b))
    return out


def direct_dual(game, pairs, b, k):
    """Finite conic dual through perspective scaling of both parameter vectors."""
    start = perf_counter()
    P, M = len(pairs), len(game.actions)
    alpha = cp.Variable(P, nonneg=True)
    y = [cp.Variable(m.F.shape[2]) for m in pairs]
    q = cp.Variable((P, M), nonneg=True)
    price = cp.Variable(2, nonneg=True)
    nu = cp.Variable()
    arc = cp.sum(q, axis=0) <= nu+price[0]*(game.price/36.)+price[1]*game.meters
    cons = [cp.sum(alpha) == 1, arc]
    for i, model in enumerate(pairs):
        for sl, dom in zip(model.slices, model.domains):
            # y is pi times the physical parameter, divided by the floor.
            x = UNIT*y[i][sl]
            cons.extend([y[i][sl] >= alpha[i]*(dom.lo/UNIT), y[i][sl] <= alpha[i]*(dom.hi/UNIT),
                         cp.norm(dom.A@x-alpha[i]*dom.c) <= alpha[i]*dom.radius])
        mat = (UNIT*model.F.reshape(-1, model.F.shape[2]))@y[i]
        # ||F y||^2 <= 2*pi*q. There is no affine offset in these instances.
        for j in range(M):
            v = mat[2*j:2*j+2]
            cons.append(cp.SOC(q[i, j]+alpha[i],
                               cp.hstack([math.sqrt(2)*v, q[i, j]-alpha[i]])))
    problem = cp.Problem(cp.Minimize(nu+price[0]*(b/36.)+price[1]*k), cons)
    with warnings.catch_warnings(record=True) as msg:
        obj = problem.solve(solver="CLARABEL", max_threads=1, max_iter=350, time_limit=30.,
                            tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
    require(problem.status in ("optimal", "optimal_inaccurate") and np.isfinite(obj),
            f"Perspective dual {problem.status}")
    # Lift the dual estimates into a full feasible mixture. Regenerate the
    # intercept from all actions and exact feasibility-checked squared norms.
    mix = [Fraction(float(p)) for p in alpha.value]
    alpha_q = [p/sum(mix) for p in mix]
    lam, mu = Fraction(float(price.value[0]))/36, Fraction(float(price.value[1]))
    cuts, supports = [], []
    tests, n = [], design_grid(game, arc.dual_value, b, k)
    require(n.sum() == 1 << 40, "Grid")
    for i, model in enumerate(pairs):
        p = alpha.value[i]
        x = model.repair(UNIT*y[i].value/p) if p > 1e-11 else model.anchor
        cuts.append(Checker(model).values(x)[0])
        supports.append(x)
        w = Separator(model)(n)
        tests.append(dict(lo=w.lo, hi=w.hi, status=w.status, x=w.x, vectors=w.vectors))
    lo = min(t["lo"] for t in tests)
    hi = max(sum(a*Fraction(float(t[j])) for a, t in zip(alpha_q, cuts)) +
             lam*(b-int(c))+mu*(k-int(m)) for j, (c, m) in enumerate(zip(game.price, game.meters)))
    require(Fraction(lo) <= hi, "Reversed perspective bounds")
    return dict(value=float(obj), status=problem.status, warnings=[str(x.message) for x in msg],
                lower=lo, upper=as_upper(hi), gap=as_upper(hi-Fraction(lo)), x=supports,
                mix=list(map(str, alpha_q)), prices=[str(lam), str(mu)], counts=compact(n),
                tests=tests, seconds=perf_counter()-start)


def challenge(case, special):
    b, k = 36, (1 if special else 2)
    if special:
        h = build(case.inputs, 4)
        cap, domains = h.gate("broad")
        bids, u = controls(case.inputs, devices(case.inputs))
        screen = envelopes(h, bids, u)
        ac = physical(case, h, u)
        require(all(x["ok"] for x in ac.checks), "Physical control")
        # Only B reports. H1 joins A,B. A and C can be perturbed.
        actions = [IDLE, Action(0, -1, (1,)), Action(2, -1, (1,)), Action(0, 2, (1,))]
        trees = dict(zip([0, 3], h.trees))
        other = {}
        for s in [5, 6]:
            t = fit_tree(h.model, h.inputs.laterals, subset(h.inputs, s))
            other[s] = t.score(t.fit)-t.fit_gap-cap
        require(min(other.values()) > 0, "Unexpected surviving group")
        game = construct(trees, actions)
        info = dict(other_margin=other, trunk=difference_range(h, domains), ac=ac.checks,
                    truth=truth_audit(case, h, cap), screen=screen)
    else:
        net = network(case.inputs)
        h, trees, cap, game = net.h, net.trees, net.cap, net.game
        info = dict(truth=truth_audit(case, h, cap))
    z = solve(game, b, k)
    pairs = build_pairs(h, trees, cap, game, b)
    full = direct_dual(game, pairs, b, k)
    return dict(name=case.name, cap=cap, b=b, k=k, projection=z, full=full,
                low_KL=G()*full["lower"], high_KL=G()*full["upper"], **info)


def main(out):
    jobs = [challenge(make_case("small", seed, r), False) for seed in range(21, 25) for r in (0, 6)]
    jobs += [challenge(stress_case(t, r, linear), True)
             for linear in (False, True) for t in (192, 3072) for r in (0, 6)]
    for q in jobs:
        f = q["full"]
        print(q["name"], f["status"], f["lower"], f["gap"], q["projection"]["lower"])
    save(out, dict(software=inputs(["perspective.py", "FOLLOWUP.md"]),
                   stress_sha256=stress_digest(), jobs=jobs))


def stress_digest():
    from .records import digest
    return digest(Path(__file__).resolve().parents[1]/"stress.py")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("out", type=Path)
    main(ap.parse_args().out)
